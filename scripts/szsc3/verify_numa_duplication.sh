#!/usr/bin/env bash
# verify_numa_duplication.sh — Static ELF dependency closure & inode isolation verifier.
#
# Verifies for noshared_libraries/numa_{0..N-1}/{bin,lib}:
#   1. ldd on every binary shows 0 'not found' and 100% of libraries (except linux-vdso.so.1
#      and ld-linux-aarch64.so.1) resolve strictly inside numa_$i/lib/.
#   2. readelf -d on every binary & .so confirms every DT_NEEDED (except ld-linux-aarch64.so.1)
#      points strictly inside numa_$i/lib/, and RPATH/RUNPATH equals numa_$i/lib.
#   3. Physical inode uniqueness across numa_0..numa_{N-1} (no shared hardlinks/inodes).

set -euo pipefail

DUP_ROOT="${1:-./noshared_libraries}"
NUM_NUMA="${2:-16}"
ABS_ROOT="$(readlink -f "${DUP_ROOT}")"

is_skip_lib() {
    local base
    base="$(basename "$1")"
    case "${base}" in
        linux-vdso.so*|ld-linux-*.so*|ld-musl-*.so*) return 0 ;;
        *) return 1 ;;
    esac
}

TOTAL_BINS=0
TOTAL_LIBS=0
ERRORS=0

echo "=== [NUMA-Duplication Static Closure Verification] ==="
echo "Root     : ${ABS_ROOT}"
echo "Replicas : 0..$((NUM_NUMA - 1))"

for ((i = 0; i < NUM_NUMA; i++)); do
    NUMA_BIN="${ABS_ROOT}/numa_${i}/bin"
    NUMA_LIB="${ABS_ROOT}/numa_${i}/lib"
    if [ ! -d "${NUMA_BIN}" ] || [ ! -d "${NUMA_LIB}" ]; then
        echo "FAIL: Missing directory ${NUMA_BIN} or ${NUMA_LIB}" >&2
        ERRORS=$((ERRORS + 1))
        continue
    fi

    # Clear LD_LIBRARY_PATH during ldd check so resolution relies ONLY on DT_NEEDED + DT_RPATH!
    for b in "${NUMA_BIN}"/*; do
        [ -f "$b" ] && [ ! -L "$b" ] || continue
        TOTAL_BINS=$((TOTAL_BINS + 1))
        ldd_out="$(env -u LD_LIBRARY_PATH ldd "$b" 2>&1)" || {
            echo "FAIL: ldd failed on $b" >&2
            ERRORS=$((ERRORS + 1))
            continue
        }
        if grep -q 'not found' <<< "${ldd_out}"; then
            echo "FAIL: unresolved dep in $b:" >&2
            grep 'not found' <<< "${ldd_out}" >&2
            ERRORS=$((ERRORS + 1))
        fi
        while IFS= read -r line; do
            line="${line#"${line%%[![:space:]]*}"}"
            [ -n "$line" ] || continue
            read -r t1 t2 t3 _ <<< "$line" || true
            if [ "${t2:-}" = "=>" ] && [ -n "${t3:-}" ]; then
                is_skip_lib "${t1}" && continue
                if [[ "${t3}" != "${NUMA_LIB}/"* ]]; then
                    echo "FAIL: ldd leak in $b: ${t1} => ${t3} (expected ${NUMA_LIB}/*)" >&2
                    ERRORS=$((ERRORS + 1))
                fi
            elif [[ "${t1:-}" == /* ]]; then
                is_skip_lib "${t1}" && continue
                if [[ "${t1}" != "${NUMA_LIB}/"* ]]; then
                    echo "FAIL: direct ldd leak in $b: ${t1} (expected ${NUMA_LIB}/*)" >&2
                    ERRORS=$((ERRORS + 1))
                fi
            fi
        done <<< "${ldd_out}"

        # readelf -d check (NEEDED + RPATH/RUNPATH)
        re_out="$(readelf -d "$b")"
        while IFS= read -r dep; do
            [ -n "$dep" ] || continue
            is_skip_lib "$dep" && continue
            if [[ "$dep" != "${NUMA_LIB}/"* ]]; then
                echo "FAIL: readelf NEEDED leak in $b: $dep" >&2
                ERRORS=$((ERRORS + 1))
            fi
        done < <(awk '/\(NEEDED\)/{gsub(/[\[\]]/,"",$5); print $5}' <<< "${re_out}")

        rpath_val="$(awk '/\((RPATH|RUNPATH)\)/{gsub(/[\[\]]/,"",$5); print $5}' <<< "${re_out}" | head -n 1)"
        if [ "${rpath_val}" != "${NUMA_LIB}" ]; then
            echo "FAIL: RPATH mismatch in $b: '${rpath_val}' != '${NUMA_LIB}'" >&2
            ERRORS=$((ERRORS + 1))
        fi
    done

    # Check every real .so in numa_$i/lib via readelf -d
    for so in "${NUMA_LIB}"/*; do
        [ -f "$so" ] && [ ! -L "$so" ] || continue
        TOTAL_LIBS=$((TOTAL_LIBS + 1))
        re_out="$(readelf -d "$so")"
        while IFS= read -r dep; do
            [ -n "$dep" ] || continue
            is_skip_lib "$dep" && continue
            if [[ "$dep" != "${NUMA_LIB}/"* ]]; then
                echo "FAIL: readelf NEEDED leak in $so: $dep" >&2
                ERRORS=$((ERRORS + 1))
            fi
        done < <(awk '/\(NEEDED\)/{gsub(/[\[\]]/,"",$5); print $5}' <<< "${re_out}")

        rpath_val="$(awk '/\((RPATH|RUNPATH)\)/{gsub(/[\[\]]/,"",$5); print $5}' <<< "${re_out}" | head -n 1)"
        if [ "${rpath_val}" != "${NUMA_LIB}" ]; then
            echo "FAIL: RPATH mismatch in $so: '${rpath_val}' != '${NUMA_LIB}'" >&2
            ERRORS=$((ERRORS + 1))
        fi
    done
done

# Verify inode uniqueness across all replicas for first binary and first .so
SAMPLE_BIN="$(find "${ABS_ROOT}/numa_0/bin" -maxdepth 1 -type f | head -n 1)"
SAMPLE_BIN_NAME="$(basename "${SAMPLE_BIN}")"
UNIQ_BIN_INODES="$(for ((i = 0; i < NUM_NUMA; i++)); do stat -c '%i' "${ABS_ROOT}/numa_${i}/bin/${SAMPLE_BIN_NAME}"; done | sort -u | wc -l)"
if [ "${UNIQ_BIN_INODES}" -ne "${NUM_NUMA}" ]; then
    echo "FAIL: Expected ${NUM_NUMA} distinct inodes for ${SAMPLE_BIN_NAME}, got ${UNIQ_BIN_INODES}" >&2
    ERRORS=$((ERRORS + 1))
fi

SAMPLE_SO="$(find "${ABS_ROOT}/numa_0/lib" -maxdepth 1 -type f | head -n 1)"
SAMPLE_SO_NAME="$(basename "${SAMPLE_SO}")"
UNIQ_SO_INODES="$(for ((i = 0; i < NUM_NUMA; i++)); do stat -c '%i' "${ABS_ROOT}/numa_${i}/lib/${SAMPLE_SO_NAME}"; done | sort -u | wc -l)"
if [ "${UNIQ_SO_INODES}" -ne "${NUM_NUMA}" ]; then
    echo "FAIL: Expected ${NUM_NUMA} distinct inodes for ${SAMPLE_SO_NAME}, got ${UNIQ_SO_INODES}" >&2
    ERRORS=$((ERRORS + 1))
fi

# Print representative numa_0 and numa_{N-1} ldd + readelf -d report
LAST_IDX=$((NUM_NUMA - 1))
for idx in 0 "${LAST_IDX}"; do
    echo ""
    echo "--- Representative ldd (env -u LD_LIBRARY_PATH): numa_${idx}/bin/${SAMPLE_BIN_NAME} ---"
    env -u LD_LIBRARY_PATH ldd "${ABS_ROOT}/numa_${idx}/bin/${SAMPLE_BIN_NAME}"
    echo "--- Representative readelf -d (NEEDED/RPATH): numa_${idx}/bin/${SAMPLE_BIN_NAME} ---"
    readelf -d "${ABS_ROOT}/numa_${idx}/bin/${SAMPLE_BIN_NAME}" | grep -E '\((NEEDED|RPATH|RUNPATH)\)'
done

echo ""
echo "Checked ${TOTAL_BINS} replica binaries + ${TOTAL_LIBS} replica .so files across ${NUM_NUMA} NUMA dirs."
echo "Distinct inodes: bin(${SAMPLE_BIN_NAME})=${UNIQ_BIN_INODES}/${NUM_NUMA}, lib(${SAMPLE_SO_NAME})=${UNIQ_SO_INODES}/${NUM_NUMA}"

if [ "${ERRORS}" -ne 0 ]; then
    echo "VERIFICATION FAILED with ${ERRORS} error(s)." >&2
    exit 1
fi
echo "VERIFICATION PASSED: 100% hermetic per-NUMA ELF closure (0 leaks)."
