#ifndef RC_CORE_MEM_H_
#define RC_CORE_MEM_H_

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__linux__)
  #include <sys/mman.h>
  #include <sys/syscall.h>
  #include <unistd.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Memory tier placement hints:
 *   - RC_MEM_DDR_DEFAULT : Standard 64B-aligned heap memory
 *   - RC_MEM_HBM_HOT     : Latency/bandwidth-critical random-access tables
 *                          (Transparent HugePages on x86; Dual-Mode paired HBM
 *                           HugeTLB -> THP MPOL_PREFERRED -> DDR on ARMv9)
 *   - RC_MEM_NODE_SHARED : Intra-node read-only shared segment (mmap / MPI_Win)
 */
typedef enum RcMemTier {
    RC_MEM_DDR_DEFAULT = 0,
    RC_MEM_HBM_HOT     = 1,
    RC_MEM_NODE_SHARED = 2
} RcMemTier;

#define RC_MEM_MAGIC_MMAP 0x52434D4D41504842ULL /* "RCMMAPHB" */
#define RC_MEM_MAGIC_HEAP 0x5243484541503634ULL /* "RCHEAP64" */

typedef struct RcMemHeader {
    uint64_t magic;
    void    *base;
    size_t   total_bytes;
    uint64_t flags; /* bit 0: zero-initialized by kernel mmap */
} RcMemHeader;

#if defined(__linux__) && defined(__aarch64__) && defined(SYS_getcpu) && defined(SYS_set_mempolicy)

#ifndef RC_MPOL_DEFAULT
#define RC_MPOL_DEFAULT   0
#endif
#ifndef RC_MPOL_PREFERRED
#define RC_MPOL_PREFERRED 1
#endif
#ifndef RC_MPOL_BIND
#define RC_MPOL_BIND      2
#endif

/* Single-allocation HBM cap (2.5 GiB out of 4.0 GiB per-die HBM). */
#define RC_HBM_MAX_SINGLE_BYTES (2560ULL << 20)

static inline int rc_mem_detect_arm_hbm_(int *out_has_hp, int *out_has_reg) {
    static int checked = 0;
    static int hbm_node = -1;
    static int has_hp = 0;
    static int has_reg = 0;
    if (__builtin_expect(!checked, 0)) {
        const char *m = getenv("RC_HBM_MODE");
        int enabled = 1;
        if (m && m[0] && (strcmp(m, "0") == 0 || strcmp(m, "off") == 0 || strcmp(m, "none") == 0)) {
            enabled = 0;
        }
        if (enabled) {
            int node_cand = -1;
            if (m && m[0] >= '0' && m[0] <= '9') {
                int v = atoi(m);
                if (v >= 0 && v < 64) node_cand = v;
            } else {
                unsigned cpu = 0, node = 0;
                if (syscall(SYS_getcpu, &cpu, &node, NULL) == 0 && node < 16u) {
                    node_cand = (int)(node + 16u);
                }
            }
            if (node_cand >= 0 && node_cand < 64) {
                char path[128];
                snprintf(path, sizeof(path), "/sys/devices/system/node/node%d/meminfo", node_cand);
                FILE *fp = fopen(path, "r");
                if (fp) {
                    char line[256];
                    long hp_total = 0, mem_free_kb = 0;
                    while (fgets(line, sizeof(line), fp)) {
                        long val = 0;
                        if (strstr(line, "HugePages_Total:")) {
                            if (sscanf(line, "Node %*d HugePages_Total: %ld", &val) == 1) hp_total = val;
                        } else if (strstr(line, "MemFree:")) {
                            if (sscanf(line, "Node %*d MemFree: %ld", &val) == 1) mem_free_kb = val;
                        }
                    }
                    fclose(fp);
                    if (hp_total > 0) has_hp = 1;
                    if (mem_free_kb >= (256L * 1024L)) has_reg = 1;
                    if (has_hp || has_reg) hbm_node = node_cand;
                }
            }
        }
        checked = 1;
    }
    *out_has_hp = has_hp;
    *out_has_reg = has_reg;
    return hbm_node;
}

static inline void *rc_mem_try_arm_hbm_alloc_(size_t size) {
    if (size < (2u << 20) || size > RC_HBM_MAX_SINGLE_BYTES) return NULL;
    int has_hp = 0, has_reg = 0;
    int hbm_node = rc_mem_detect_arm_hbm_(&has_hp, &has_reg);
    if (hbm_node < 0) return NULL;

    const size_t kHuge = 2ULL << 20;
    const size_t need = 64u + size;
    const size_t hsz = (need + kHuge - 1ULL) & ~(kHuge - 1ULL);
    if (hsz > RC_HBM_MAX_SINGLE_BYTES + kHuge) return NULL;

    unsigned long mask = 1UL << (unsigned)hbm_node;
    int old_mode = RC_MPOL_DEFAULT;
    unsigned long old_mask = 0UL;
    int have_old = 0;
#if defined(SYS_get_mempolicy)
    if (syscall(SYS_get_mempolicy, &old_mode, &old_mask, 64UL, NULL, 0UL) == 0) {
        have_old = 1;
    }
#endif

    void *base = MAP_FAILED;
#if defined(MAP_HUGETLB)
    if (has_hp && syscall(SYS_set_mempolicy, RC_MPOL_BIND, &mask, 64UL) == 0) {
        base = mmap(NULL, hsz, PROT_READ | PROT_WRITE,
                    MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB, -1, 0);
#if defined(SYS_mbind)
        if (base != MAP_FAILED) {
            (void)syscall(SYS_mbind, base, hsz, RC_MPOL_BIND, &mask, 64UL, 0UL);
        }
#endif
    }
#endif
    if (base == MAP_FAILED && has_reg) {
        if (syscall(SYS_set_mempolicy, RC_MPOL_PREFERRED, &mask, 64UL) == 0) {
            base = mmap(NULL, hsz, PROT_READ | PROT_WRITE,
                        MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (base != MAP_FAILED) {
#if defined(SYS_mbind)
                (void)syscall(SYS_mbind, base, hsz, RC_MPOL_PREFERRED, &mask, 64UL, 0UL);
#endif
#if defined(MADV_HUGEPAGE)
                (void)madvise(base, hsz, MADV_HUGEPAGE);
#endif
            }
        }
    }

    if (have_old && old_mode != RC_MPOL_DEFAULT) {
        (void)syscall(SYS_set_mempolicy, old_mode, &old_mask, 64UL);
    } else {
        (void)syscall(SYS_set_mempolicy, RC_MPOL_DEFAULT, NULL, 0UL);
    }

    if (base == MAP_FAILED) return NULL;
    char *user = (char *)base + 64u;
    RcMemHeader *hdr = ((RcMemHeader *)user) - 1;
    hdr->magic = RC_MEM_MAGIC_MMAP;
    hdr->base = base;
    hdr->total_bytes = hsz;
    hdr->flags = 1u; /* kernel anonymous mmap is zero-filled */
    return user;
}
#endif

static inline void *rc_aligned_alloc(size_t size, RcMemTier tier) {
    const size_t req = (size == 0) ? 64u : size;
#if defined(__linux__) && defined(__aarch64__) && defined(SYS_getcpu) && defined(SYS_set_mempolicy)
    if (tier == RC_MEM_HBM_HOT && req >= (2u << 20)) {
        void *hbm_ptr = rc_mem_try_arm_hbm_alloc_(req);
        if (hbm_ptr) return hbm_ptr;
    }
#endif
    const size_t align = (tier == RC_MEM_HBM_HOT && req >= (2u << 20)) ? (2u << 20) : 64u;
    const size_t need = 64u + req;
    const size_t padded = (need + align - 1u) & ~(align - 1u);
    void *base = NULL;
    if (posix_memalign(&base, align, padded) != 0 || !base) {
        return NULL;
    }
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (tier == RC_MEM_HBM_HOT && padded >= (2u << 20)) {
        (void)madvise(base, padded, MADV_HUGEPAGE);
    }
#endif
    char *user = (char *)base + 64u;
    RcMemHeader *hdr = ((RcMemHeader *)user) - 1;
    hdr->magic = RC_MEM_MAGIC_HEAP;
    hdr->base = base;
    hdr->total_bytes = padded;
    hdr->flags = 0u;
    return user;
}

static inline void *rc_aligned_calloc(size_t count, size_t elem_size, RcMemTier tier) {
    if (elem_size != 0 && count > SIZE_MAX / elem_size) {
        return NULL;
    }
    const size_t total = count * elem_size;
    void *ptr = rc_aligned_alloc(total, tier);
    if (ptr && total > 0) {
        const RcMemHeader *hdr = ((const RcMemHeader *)ptr) - 1;
        if ((hdr->flags & 1u) == 0u) {
            memset(ptr, 0, total);
        }
    }
    return ptr;
}

static inline void rc_aligned_free(void *ptr) {
    if (!ptr) return;
    RcMemHeader *hdr = ((RcMemHeader *)ptr) - 1;
    if (hdr->magic == RC_MEM_MAGIC_MMAP) {
        void *base = hdr->base;
        size_t sz = hdr->total_bytes;
        hdr->magic = 0;
#if defined(__linux__)
        munmap(base, sz);
#else
        (void)sz;
        free(base);
#endif
    } else if (hdr->magic == RC_MEM_MAGIC_HEAP) {
        void *base = hdr->base;
        hdr->magic = 0;
        free(base);
    }
}

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_MEM_H_ */
