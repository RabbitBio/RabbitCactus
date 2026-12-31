#!/usr/bin/env bash
# setup_numa_duplication.sh — Production ARMv9 multi-NUMA binary & shared-library duplication packager.
#
# Creates physically independent per-NUMA-die copies of executables and ALL transitive .so
# dependencies under <out_dir>/numa_{0..N-1}/{bin,lib}, rewriting every DT_NEEDED entry and
# DT_RPATH via patchelf so each compute NUMA die faults its own local DDR code pages with zero
# cross-die page-cache contention.
#
# Handles all critical ARMv9/Kylin/BiSheng pitfalls:
#   1. Validates runtime module/LD_LIBRARY_PATH closure before packaging (zero 'not found').
#   2. Maps DT_NEEDED ($1), ldd link basename ($3), canonical filename, and DT_SONAME to the
#      canonical real .so filename, skipping linux-vdso.so.1 and ld-linux-aarch64.so.1.
#   3. Applies chmod u+w before patchelf and sets --force-rpath --set-rpath "$numa_lib_path"
#      plus local SONAME symlinks inside numa_$i/lib/ so dlopen() stays NUMA-local too.
#   4. Supports single binaries, multiple binaries, and whole bin/ directories sharing one
#      deduplicated numa_$i/lib/ per NUMA die, preserving intra-directory multicall symlinks.

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  setup_numa_duplication.sh [options] <bin_or_dir> [bin_or_dir ...]

Options:
  --out-dir <dir>      Output root directory (default: ./noshared_libraries)
  --num-numa <N>       Number of compute NUMA replicas 0..N-1 (default: 16)
  --patchelf <path>    Path to patchelf binary (auto-detected if omitted)
  --jobs <J>           Parallel jobs for replica creation (default: 16)
  --env-script <path>  Optional environment/module script to source before ldd
  -h, --help           Show this help
EOF
}

OUT_DIR="./noshared_libraries"
NUM_NUMA=16
PATCHELF_BIN=""
JOBS=16
ENV_SCRIPT=""
INPUTS=()

while [ $# -gt 0 ]; do
    case "$1" in
        --out-dir)    OUT_DIR="$2"; shift 2 ;;
        --num-numa)   NUM_NUMA="$2"; shift 2 ;;
        --patchelf)   PATCHELF_BIN="$2"; shift 2 ;;
        --jobs)       JOBS="$2"; shift 2 ;;
        --env-script) ENV_SCRIPT="$2"; shift 2 ;;
        -h|--help)    usage; exit 0 ;;
        --)           shift; while [ $# -gt 0 ]; do INPUTS+=("$1"); shift; done ;;
        -*)           echo "Error: Unknown option '$1'" >&2; usage >&2; exit 2 ;;
        *)            INPUTS+=("$1"); shift ;;
    esac
done

if [ "${#INPUTS[@]}" -eq 0 ]; then
    echo "Error: Provide at least one executable file or binary directory." >&2
    usage >&2
    exit 2
fi

# 1. Load environment/modules BEFORE resolving dependencies
if [ -n "${ENV_SCRIPT}" ]; then
    # shellcheck disable=SC1090
    source "${ENV_SCRIPT}"
fi

# Locate patchelf
if [ -z "${PATCHELF_BIN}" ]; then
    for cand in \
        "$(command -v patchelf 2>/dev/null || true)" \
        "/work_ssd/software/spack-test/spack/opt/spack/linux-aarch64/patchelf-0.17.2-ny7jhh5iczuybkmgpcpizyukmkn6bb2c/bin/patchelf" \
        "${HOME}/yzk/tools/usr/bin/patchelf" \
        "/work_ssd/software/eapp/earthquake/backup-0416/bin/patchelf"; do
        if [ -n "${cand}" ] && [ -x "${cand}" ]; then
            PATCHELF_BIN="${cand}"
            break
        fi
    done
fi
if [ -z "${PATCHELF_BIN}" ] || [ ! -x "${PATCHELF_BIN}" ]; then
    echo "Error: patchelf not found. Pass --patchelf <path> or add patchelf to PATH." >&2
    exit 1
fi

is_elf_file() {
    local f="$1"
    [ -f "$f" ] || return 1
    local magic=""
    magic="$(od -An -tx1 -N4 "$f" 2>/dev/null | tr -d ' \n' || true)"
    [ "${magic}" = "7f454c46" ]
}

is_skip_lib() {
    local name="$1"
    local base
    base="$(basename "$name")"
    case "${base}" in
        linux-vdso.so*|ld-linux-*.so*|ld-musl-*.so*) return 0 ;;
        *) return 1 ;;
    esac
}

# Collect executables and intra-directory relative symlinks
declare -a BIN_SRC_PATHS=()
declare -a BIN_DST_NAMES=()
declare -a SYMLINK_NAMES=()
declare -a SYMLINK_TARGETS=()
declare -A SEEN_BIN_NAMES=()

add_single_input() {
    local item="$1"
    if [ -d "$item" ]; then
        local dir_abs
        dir_abs="$(readlink -f "$item")"
        local entry
        for entry in "${dir_abs}"/*; do
            [ -e "$entry" ] || [ -L "$entry" ] || continue
            local name
            name="$(basename "$entry")"
            if [ -L "$entry" ]; then
                local raw_target resolved_target
                raw_target="$(readlink "$entry")"
                resolved_target="$(readlink -f "$entry" 2>/dev/null || true)"
                if [ -n "${resolved_target}" ] && [ "$(dirname "${resolved_target}")" = "${dir_abs}" ] && is_elf_file "${resolved_target}"; then
                    if [ -z "${SEEN_BIN_NAMES[$name]+x}" ]; then
                        SYMLINK_NAMES+=("$name")
                        SYMLINK_TARGETS+=("$(basename "${resolved_target}")")
                        SEEN_BIN_NAMES["$name"]=1
                    fi
                elif [ -n "${resolved_target}" ] && is_elf_file "${resolved_target}" && [ -x "${resolved_target}" ]; then
                    if [ -z "${SEEN_BIN_NAMES[$name]+x}" ]; then
                        BIN_SRC_PATHS+=("${resolved_target}")
                        BIN_DST_NAMES+=("$name")
                        SEEN_BIN_NAMES["$name"]=1
                    fi
                fi
            elif is_elf_file "$entry" && [ -x "$entry" ]; then
                if [ -z "${SEEN_BIN_NAMES[$name]+x}" ]; then
                    BIN_SRC_PATHS+=("$entry")
                    BIN_DST_NAMES+=("$name")
                    SEEN_BIN_NAMES["$name"]=1
                fi
            fi
        done
    else
        local path="$item"
        if [ ! -e "$path" ]; then
            path="$(command -v "$item" 2>/dev/null || true)"
        fi
        if [ -z "$path" ] || [ ! -e "$path" ]; then
            echo "Error: Input executable not found: $item" >&2
            exit 1
        fi
        local name resolved
        name="$(basename "$path")"
        resolved="$(readlink -f "$path")"
        if ! is_elf_file "${resolved}"; then
            echo "Error: Not an ELF executable: $item ($resolved)" >&2
            exit 1
        fi
        if [ -z "${SEEN_BIN_NAMES[$name]+x}" ]; then
            BIN_SRC_PATHS+=("${resolved}")
            BIN_DST_NAMES+=("$name")
            SEEN_BIN_NAMES["$name"]=1
        fi
    fi
}

for inp in "${INPUTS[@]}"; do
    add_single_input "$inp"
done

if [ "${#BIN_SRC_PATHS[@]}" -eq 0 ]; then
    echo "Error: No ELF executables found in inputs." >&2
    exit 1
fi

# 2. Recursively gather ALL transitive .so dependencies and complete alias -> real_base map
declare -A VISITED_RESOLVED=()
declare -A DEP_REAL_PATH_BY_BASE=()   # real_base -> canonical full path
declare -A DEP_HASH=()                # needed_name / link_base / soname / real_base -> real_base
declare -A ALIAS_TO_REAL=()           # alias_name (!= real_base) -> real_base
declare -a DEP_REAL_PATHS=()

register_alias() {
    local alias_name="$1"
    local real_base="$2"
    [ -n "${alias_name}" ] || return 0
    is_skip_lib "${alias_name}" && return 0
    DEP_HASH["${alias_name}"]="${real_base}"
    local bname
    bname="$(basename "${alias_name}")"
    DEP_HASH["${bname}"]="${real_base}"
    if [ "${bname}" != "${real_base}" ]; then
        ALIAS_TO_REAL["${bname}"]="${real_base}"
    fi
}

scan_dependencies() {
    local elf="$1"
    local ldd_out=""
    if ! ldd_out="$(ldd "$elf" 2>&1)"; then
        echo "Error: ldd failed on $elf:" >&2
        echo "$ldd_out" >&2
        exit 1
    fi
    if grep -q '=> not found' <<< "$ldd_out"; then
        echo "Error: Unresolved shared library detected in $elf (did you load bisheng/MPI modules first?):" >&2
        grep '=> not found' <<< "$ldd_out" >&2
        exit 1
    fi

    local line
    while IFS= read -r line; do
        # Strip leading/trailing whitespace
        line="${line#"${line%%[![:space:]]*}"}"
        [ -n "$line" ] || continue
        case "$line" in
            *"not a dynamic executable"*|*"statically linked"*) continue ;;
        esac

        local tok1 tok2 tok3 dep_path=""
        read -r tok1 tok2 tok3 _ <<< "$line" || true
        if [ "${tok2:-}" = "=>" ] && [ -n "${tok3:-}" ] && [ -f "${tok3}" ]; then
            dep_path="${tok3}"
        elif [ -f "${tok1:-}" ]; then
            dep_path="${tok1}"
        else
            continue
        fi

        if is_skip_lib "${tok1}" || is_skip_lib "${dep_path}"; then
            continue
        fi

        local resolved real_base
        resolved="$(readlink -f "${dep_path}")"
        real_base="$(basename "${resolved}")"
        if is_skip_lib "${real_base}"; then
            continue
        fi

        if [ -n "${DEP_REAL_PATH_BY_BASE[$real_base]+x}" ] && [ "${DEP_REAL_PATH_BY_BASE[$real_base]}" != "${resolved}" ]; then
            echo "Error: Basename collision for ${real_base}: ${DEP_REAL_PATH_BY_BASE[$real_base]} vs ${resolved}" >&2
            exit 1
        fi
        DEP_REAL_PATH_BY_BASE["${real_base}"]="${resolved}"

        register_alias "${tok1}" "${real_base}"
        register_alias "$(basename "${dep_path}")" "${real_base}"
        register_alias "${real_base}" "${real_base}"

        if [ -z "${VISITED_RESOLVED[$resolved]+x}" ]; then
            VISITED_RESOLVED["${resolved}"]=1
            DEP_REAL_PATHS+=("${resolved}")

            local soname=""
            soname="$("${PATCHELF_BIN}" --print-soname "${resolved}" 2>/dev/null || true)"
            if [ -n "${soname}" ]; then
                register_alias "${soname}" "${real_base}"
            fi

            scan_dependencies "${resolved}"
        fi
    done <<< "$ldd_out"
}

for bpath in "${BIN_SRC_PATHS[@]}"; do
    scan_dependencies "${bpath}"
done

mkdir -p "${OUT_DIR}"
ABS_OUT_DIR="$(readlink -f "${OUT_DIR}")"

echo "[numa-dup] patchelf   : ${PATCHELF_BIN} ($("${PATCHELF_BIN}" --version))"
echo "[numa-dup] output dir : ${ABS_OUT_DIR}"
echo "[numa-dup] replicas   : ${NUM_NUMA} (numa_0 .. numa_$((NUM_NUMA - 1)))"
echo "[numa-dup] binaries   : ${#BIN_SRC_PATHS[@]} ELF(s) + ${#SYMLINK_NAMES[@]} symlink(s)"
echo "[numa-dup] unique .so : ${#DEP_REAL_PATHS[@]} library file(s) (+ ${#ALIAS_TO_REAL[@]} SONAME alias symlink(s))"

patch_one_elf() {
    local elf_path="$1"
    local numa_lib_path="$2"
    chmod u+w "${elf_path}"

    local needed_raw=""
    needed_raw="$("${PATCHELF_BIN}" --print-needed "${elf_path}" 2>/dev/null || true)"

    local -a args=()
    local dep
    while IFS= read -r dep; do
        [ -n "${dep}" ] || continue
        if is_skip_lib "${dep}"; then
            continue
        fi
        local real_base=""
        if [ -n "${DEP_HASH[$dep]+x}" ]; then
            real_base="${DEP_HASH[$dep]}"
        else
            local dep_base
            dep_base="$(basename "${dep}")"
            if [ -n "${DEP_HASH[$dep_base]+x}" ]; then
                real_base="${DEP_HASH[$dep_base]}"
            fi
        fi
        if [ -z "${real_base}" ]; then
            echo "Error: Dependency '${dep}' not found in mapping for ${elf_path}" >&2
            return 1
        fi
        local target_so="${numa_lib_path}/${real_base}"
        if [ "${dep}" != "${target_so}" ]; then
            args+=(--replace-needed "${dep}" "${target_so}")
        fi
    done <<< "${needed_raw}"

    args+=(--force-rpath --set-rpath "${numa_lib_path}")
    "${PATCHELF_BIN}" "${args[@]}" "${elf_path}"
}

build_one_numa() {
    local idx="$1"
    local numa_dir="${ABS_OUT_DIR}/numa_${idx}"
    local numa_bin="${numa_dir}/bin"
    local numa_lib="${numa_dir}/lib"

    rm -rf "${numa_dir}"
    mkdir -p "${numa_bin}" "${numa_lib}"

    # Copy & patch all unique .so files
    local so_src so_base so_dst
    for so_src in "${DEP_REAL_PATHS[@]}"; do
        so_base="$(basename "${so_src}")"
        so_dst="${numa_lib}/${so_base}"
        cp -fL "${so_src}" "${so_dst}"
        patch_one_elf "${so_dst}" "${numa_lib}"
    done

    # Create local SONAME/alias symlinks inside numa_$i/lib/ so dlopen() stays strictly NUMA-local
    local alias_name
    for alias_name in "${!ALIAS_TO_REAL[@]}"; do
        local real_base="${ALIAS_TO_REAL[$alias_name]}"
        if [ ! -e "${numa_lib}/${alias_name}" ]; then
            ln -s "${real_base}" "${numa_lib}/${alias_name}"
        fi
    done

    # Copy & patch all executables
    local k
    for ((k = 0; k < ${#BIN_SRC_PATHS[@]}; k++)); do
        local bsrc="${BIN_SRC_PATHS[$k]}"
        local bname="${BIN_DST_NAMES[$k]}"
        local bdst="${numa_bin}/${bname}"
        cp -fL "${bsrc}" "${bdst}"
        chmod u+wx "${bdst}"
        patch_one_elf "${bdst}" "${numa_lib}"
    done

    # Preserve intra-directory multicall symlinks
    for ((k = 0; k < ${#SYMLINK_NAMES[@]}; k++)); do
        ln -sf "${SYMLINK_TARGETS[$k]}" "${numa_bin}/${SYMLINK_NAMES[$k]}"
    done
}

# Build all NUMA replicas in parallel
declare -a PIDS=()
active=0
fail=0
for ((i = 0; i < NUM_NUMA; i++)); do
    build_one_numa "${i}" &
    PIDS+=("$!")
    active=$((active + 1))
    if [ "${active}" -ge "${JOBS}" ]; then
        if ! wait "${PIDS[0]}"; then fail=1; fi
        PIDS=("${PIDS[@]:1}")
        active=$((active - 1))
    fi
done
for pid in "${PIDS[@]}"; do
    if ! wait "${pid}"; then fail=1; fi
done

if [ "${fail}" -ne 0 ]; then
    echo "Error: One or more NUMA replica builds failed." >&2
    exit 1
fi

echo "[numa-dup] SUCCESS: Created ${NUM_NUMA} isolated replicas under ${ABS_OUT_DIR}/numa_{0..$((NUM_NUMA - 1))}/{bin,lib}"
