# RabbitCactus (`v12`)

**面向百/千/万物种比较基因组学的高性能无损全基因组渐进式比对引擎、分片列式 `CHAL` 存储格式与有界内存流式进化分析套件**

`RabbitCactus` 是针对上游官方 **`Progressive Cactus v4.0.0`**（commit `94b1d5b6`）构建的原生 C++20 / OpenMP / MPI 高性能重构系统。在不修改任何比对种子模板、打分矩阵或图构建算法语义、**保证输出结果与原版 `Progressive Cactus v4.0.0` 逐字节 `SHA-256` 100% 一致**的前提下，`RabbitCactus` 消除了 Python/Toil 进程调度开销、跨染色体巨型连通分量单核瓶颈、单文件 HDF5 `.hal` 并发读写墙以及大规模物种下游分析的内存爆炸问题。

在 **B10K（万种鸟类基因组计划）Phase II 363 种鸟类全基因组（`399.80 Gbp`，`725` 个现存与祖先基因组）** 实测中：
- **全基因组渐进式比对**：`4` 台双路 256 核节点（共 `1,024` 物理核）仅耗时 **`8 小时 27 分 45 秒`（`8,666` 核时）**，单节点比对峰值内存仅 **`86.5 GiB`**，产出 `422 GB` 分布式压缩分片 `CHAL`；
- **下游分析有界内存突破**：通过 **Cgroup 感知的支系分批有界内存流式引擎**，将 363 鸟全树展开所需的 **`1,145.2 GiB`** 内存压降至单机 **`190.9–254.1 GiB`（降低 `6.0×`）**，单节点 **4 分 45 秒**直接提取全基因组 `17,874` 个基因共 **`385.9 万`个 4D 位点**，**4 分 28 秒**完成微染色体 `chr28` 全长单碱基 `PhyloP` 保守性评分，无需导出数 TB 中间 `MAF` 文件。

---

## 目录

1. [核心特性概览](#1-核心特性概览)
2. [编译与安装](#2-编译与安装)
3. [快速上手与完整使用指南](#3-快速上手与完整使用指南)
   - [3.1 输入序列清单 (`seqFile`) 格式](#31-输入序列清单-seqfile-格式)
   - [3.2 单节点全基因组比对 (`rabbit-cactus`)](#32-单节点全基因组比对-rabbit-cactus)
   - [3.3 多节点集群 MPI 分布式比对 (`rabbit-cactus-mpi`)](#33-多节点集群-mpi-分布式比对-rabbit-cactus-mpi)
   - [3.4 现有 Toil / Cactus 流程零代码替换 (`dropin/`)](#34-现有-toil--cactus-流程零代码替换-dropin)
4. [`CHAL` 格式设计原理与有界内存流式使用方法](#4-chal-格式设计原理与有界内存流式使用方法)
   - [4.1 为什么要设计 `CHAL`？（HDF5 `.hal` 的三大扩展性瓶颈）](#41-为什么要设计-chalhdf5-hal-的三大扩展性瓶颈)
   - [4.2 `CHAL` 列式压缩与分布式分片架构设计](#42-chal-列式压缩与分布式分片架构设计)
   - [4.3 支系分批有界内存流式引擎（解决千/万物种内存墙）](#43-支系分批有界内存流式引擎解决千万物种内存墙)
   - [4.4 `CHAL` 下游分析工具链使用详解](#44-chal-下游分析工具链使用详解)
5. [实测性能与 B10K 363 鸟科学验证](#5-实测性能与-b10k-363-鸟科学验证)

---

## 1. 核心特性概览

- **100% 无损算子等价**：完整保留 `12of19+transition`（`--step=1`）种子搜索、X-drop / gapped DP、`Red` 重复序列屏蔽、`CAF` 仙人掌图简化、`abPOA` 偏序图 `BAR` 与参考基因组坐标构建算法；在标准测试集与 10 鸟全基因组（`11.19 Gbp`）上与原版 `Progressive Cactus v4.0.0` 输出的 `.hal` / `.maf.gz` 逐字节 `SHA-256` 一致。
- **跨架构硬件加速**：单套主干代码原生支持 **`x86_64`（`AVX-512` / `AVX2`）**、**`ARMv9`（`SVE2` / `NEON`）** 与可选 **`NVIDIA CUDA` 混合异构加速**（CPU + GPU 协同执行 `LASTZ`）。
- **全内存流水线与扁平化图结构**：以内存二进制 `BPAF` 流与 OpenMP 并行扫描线 `paffy` 消除中间 PAF/FASTA 临时文件；用连续紧凑数组（CSR）重构 `CAF` 指针链表，并引入跨节点分布式 `abPOA` `BAR`（`RC_MPI_DIST_BAR=1`），彻底消除深层重祖先的长尾阻塞。
- **零 HDF5 依赖的 `CHAL` 存储与原生进化发现闭环**：支持单文件 `.chal` 与分布式子树分片目录（`--shardSubtrees`），内置 `halStats`、`hal2fasta`、`cactus-hal2maf[-mpi]`、`hal4dExtract`（单遍直出 PHAST `.ss`）、`halPhyloP` / `rabbit-cactus-phylop-mpi`（单遍多支系保守性打分）及无损转回官方 HDF5 `.hal` 的 `chal2hal`。

---

## 2. 编译与安装

### 环境依赖
- **操作系统**：Linux（`x86_64` 或 `aarch64`）
- **编译器**：支持 C11 / C++20 与 OpenMP 的 `GCC >= 11`（推荐 `GCC 14.2` 以获得最佳 `AVX-512` / `SVE2` 向量化代码生成）
- **可选依赖**：
  - 多节点分布式引擎：`MPI`（OpenMPI >= 4.0 或 MPICH，推荐启用 UCX InfiniBand 支持）
  - GPU 异构加速（可选）：CUDA Toolkit >= 11.8（纯 CPU 集群无需安装 CUDA，构建脚本会自动检测或通过 `ENABLE_CUDA=0` 关闭）
  - 与官方 HDF5 `.hal` 互转（`chal2hal`）：系统环境中若安装有上游 `hal` HDF5 库即可使用（所有原生 `CHAL` 比对与下游分析均**不依赖** HDF5）

### 编译命令

```bash
# 1. 编译单节点主引擎、CHAL 全套下游工具及 dropin/ 兼容套件（自动检测当前 CPU 指令集）
make -j

# 2. 编译多节点 MPI 分布式套件（生成 rabbit-cactus-mpi, rabbit-cactus-hal2maf-mpi, rabbit-cactus-phylop-mpi）
make mpi -j

# 3. （可选）强制纯 CPU 编译（在装有 CUDA 的机器上禁用 GPU 路径）
make ENABLE_CUDA=0 -j && make mpi ENABLE_CUDA=0 -j

# 4. （可选）Profile-Guided Optimization (PGO) 极致单机吞吐构建
make pgo -j

# 5. 运行完整算子等价性、CHAL 流式分批与 MPI 回归测试套件
make test
```

编译完成后，所有可执行程序位于 `bin/` 目录，同名无缝替换软链接位于 `dropin/` 目录。

---

## 3. 快速上手与完整使用指南

### 3.1 输入序列清单 (`seqFile`) 格式

`RabbitCactus` 直接使用与原版 Progressive Cactus 完全一致的 `seqFile` 文本格式：第 1 行为 Newick 进化引导树，后续每行指定 `<物种名> <FASTA路径>`（原生支持 `.fa`、`.fna` 及 `.fa.gz` 压缩文件）：

```text
(((galGal6:0.0408,cotJap2:0.0750):0.0068,melGal5:0.0461):0.1851,(taeGut2:0.0447,geoFor1:0.0552):0.1899);
galGal6 /path/to/genomes/galGal6.fa.gz
cotJap2 /path/to/genomes/cotJap2.fa.gz
melGal5 /path/to/genomes/melGal5.fa.gz
taeGut2 /path/to/genomes/taeGut2.fa.gz
geoFor1 /path/to/genomes/geoFor1.fa.gz
```

> **提示**：
> - 若引导树未显式命名内部节点，引擎会按与原版 Cactus 完全相同的后序规则自动命名为 `Anc0, Anc1, ...`；若引导树已命名祖先节点则原样保留。
> - 输入 FASTA 的序列头（`>seqName` 第一个空格前的标识符）请避免包含 `,`、`=`、`/` 等 HAL 元数据分隔符（可在预处理时替换为 `_`）。

---

### 3.2 单节点全基因组比对 (`rabbit-cactus`)

在单台多核服务器上（无需安装 Python / Toil），一条命令即可完成从原始 FASTA 到 `.chal`（命令行兼容传入 `.hal` 或 `.chal` 后缀）的全基因组渐进式比对：

```bash
./bin/rabbit-cactus \
    ./work/js-align \
    ./birds10.txt \
    ./outputs/birds10.chal \
    --workDir /dev/shm/rc_work \
    --maxCores 256 \
    --consCores 256 \
    --validate \
    --logFile ./outputs/01_align.log
```

**常用参数说明：**
- `<jobStore>`（第 1 位置参数）：兼容原版 Cactus CLI 的作业目录占位路径。
- `<seqFile>`（第 2 位置参数）：输入物种树与 FASTA 路径清单。
- `<outputHal>`（第 3 位置参数）：输出 `.chal` 归档路径（即使文件名写为 `output.hal`，引擎也会写出高性能 `CHAL0001` 格式，并被所有 `rabbit-hal*` 工具自动识别；如需标准 HDF5 `.hal` 可随后运行 `./bin/chal2hal` 转换）。
- `--maxCores <N>`：节点使用的总物理核数（**推荐关闭超线程 / 使用物理核数**）。
- `--consCores <N>`：单个祖先组装（`CAF + BAR + Reference`）最大可用线程数，默认等于 `--maxCores`（引擎内置两阶段弹性核租约，在多祖先并行时按 NUMA 插槽隔离，关键路径单祖先自动扩核至全节点）。
- `--workDir <dir>`：中间工作目录。若节点 `/dev/shm` 容量充裕（如 `>= 256 GiB`），指向 `/dev/shm/...` 可获得纯内存盘性能；内存受限时指向本地 NVMe 或高性能共享存储即可（引擎内置引用计数 GC，自动清理消费完毕的祖先中间数据，零 `/dev/shm` 残留）。
- `--validate`：比对完成后自动校验所有现存叶节点序列完整性。

---

### 3.3 多节点集群 MPI 分布式比对 (`rabbit-cactus-mpi`)

针对百物种至万物种（如 B10K 363 鸟 / 10,000 鸟）规模，`rabbit-cactus-mpi` 采用 **无全局屏障 P2P 异步 DAG 调度**。

#### 推荐进程拓扑：`1 CPU Socket (NUMA) = 1 MPI Rank`
- 例如在 **4 台双路 AMD EPYC（每节点 2 颗 CPU × 128 核 = 256 核）** 集群上：
  - 总进程数 `-np 8`（每节点启动 **2 个 MPI Rank**，每个插槽 1 个 Rank）；
  - 每个节点配置 `--maxCores 256 --consCores 128`，配合 `RC_MPI_DIST_BAR=1` 开启跨 Rank 分布式 `abPOA` `BAR` 协同加速。

#### 生产级集群运行示例（B10K 363 鸟实测同款配置）

```bash
# 4 节点 x 256 核 (共 1,024 核, 8 MPI Ranks, 1 Socket = 1 Rank)
export RC_MPI_DIST_BAR=1

mpirun -np 8 --map-by socket --bind-to none \
    ./bin/rabbit-cactus-mpi \
    ./work/js-birds363 \
    ./birds363.txt \
    ./runs/birds363/birds363.chal \
    --workDir ./runs/birds363/work \
    --shardSubtrees ./runs/birds363/shards \
    --noMonolithicHal \
    --maxCores 256 \
    --consCores 128 \
    --validate \
    --logFile ./runs/birds363/01_align_mpi.log
```

**大规模集群关键特性与参数：**
- `--shardSubtrees <dir>` + `--noMonolithicHal`（**百/千/万物种强烈推荐**）：
  - 每个祖先子问题完成重建后，由负责该祖先的节点直接在 `<dir>/` 下并行写出独立的 `<Ancestor>.chal` 压缩分片，并在收尾时由 Rank 0 汇总写出轻量级 `manifest.json` 与压缩二进制目录表 `manifest.toc.zst`；
  - 加上 `--noMonolithicHal` 可跳过将数百 GB / 数 TB 分片重新拷贝拼接为单个巨型文件的冗余 I/O——**所有下游工具（`halStats`、`cactus-hal2maf[-mpi]`、`hal4dExtract`、`halPhyloP` 等）均支持直接传入 `shards/` 目录或 `shards/manifest.json` 作为输入！**
- `--resume`：**祖先级与预处理级断点续跑**。若超算长作业因时限或节点硬件故障中断，保持相同 `--workDir` 与 `--shardSubtrees` 追加 `--resume` 重提作业，引擎会自动校验并跳过已落盘的叶节点屏蔽结果与已完成祖先，仅从断点继续执行。
- `--dedicatedCoord`：在超大规模并发（如 `>= 256` 个 MPI Ranks）下将 Rank 0 专职用于轻量级 DAG 控制面调度。

---

### 3.4 现有 Toil / Cactus 流程零代码替换 (`dropin/`)

如果你已有基于上游 `cactus` CLI 或脚本的自动化管线，只需将 `dropin/` 置于 `PATH` 最前面，所有底层组件会自动透明路由到 `RabbitCactus` 原生实现（若输入为旧版纯 HDF5 `.hal`，下游包装器也会自动回退调用系统中的原版 `hal*` 二进制）：

```bash
export PATH="/path/to/rabbit-cactus/dropin:$PATH"
```

---

## 4. `CHAL` 格式设计原理与有界内存流式使用方法

### 4.1 为什么要设计 `CHAL`？（HDF5 `.hal` 的三大扩展性瓶颈）

上游 Progressive Cactus 默认使用基于 HDF5 的单文件 `.hal` 存储全基因组比对图。当物种规模从十几个扩展到 **363 鸟乃至 10,000 鸟** 时，传统 HDF5 `.hal` 会遇到三道系统级瓶颈：

1. **单写者串行合并墙**：HDF5 `halAppendCactusSubtree` 为单线程串行追加（仅 10 鸟 `10.1 GB` 数据转写 HDF5 `.hal` 就需 `37.4 分钟`），在千/万物种下会演变为数天的单核 I/O 瓶颈且极易导致汇集节点内存溢出。
2. **细粒度随机读 I/O 墙**：跨数百物种做同源列投影时，沿着进化树上下跳转会在 HDF5 分块 B-tree 上触发海量细粒度随机读请求。
3. **全树工作集内存爆炸墙**：
   以实测 **B10K 363 鸟（共 `725` 个基因组 = `363` 叶 + `362` 祖先）** 为例，全树在内存中的紧凑无压缩结构总大小高达 **`1,145.2 GiB`**：
   - `TopSegments`（`204.2 亿`条 × `33 B`）：**`627.7 GiB`**
   - `BottomSegments`（`104.6 亿`条 × `34 B`）：**`331.3 GiB`**
   - 4-bit 压缩叶节点 DNA（`399.80 Gbp` × `0.5 B/bp`）：**`186.2 GiB`**
   
   在常规 `256–512 GiB`（或受 Slurm Cgroup 限制的 `675 GiB`）计算节点上一次性展开全树会直接触发 OOM；到了 **10,000 种鸟类**，全树内存工作集更将超过 **`15 TiB`**。

---

### 4.2 `CHAL` 列式压缩与分布式分片架构设计

`CHAL`（**Columnar HAL**，文件魔数 `CHAL0001`，兼容 HAL v2.2 数据模型）在不丢失任何拓扑、序列或旁系同源信息的前提下，采用三层架构彻底解决上述问题：

```text
                ┌──────────────────────────────────────────────────────────┐
                │   Sharded CHAL Directory (--shardSubtrees ./shards/)     │
                │  ├── manifest.json         (人类可读分片拓扑与路由清单)  │
                │  ├── manifest.toc.zst      (CHMFT001 统一压缩二进制目录) │
                │  ├── Anc0.chal             (CHAL0001 子树分片)           │
                │  ├── Anc1.chal             (CHAL0001 子树分片)           │
                │  └── ... (362 个祖先分片，各节点无锁独立并行落盘)        │
                └──────────────────────────────────────────────────────────┘
                                             │
                       单个 .chal 文件内部布局 (Columnar SoA + 4 MiB ZSTD)
                ┌──────────────────────────────────────────────────────────┐
                │ [Header: "CHAL0001" + TOC Offset]                        │
                │ [Genome 0..K Payloads]:                                  │
                │   • dnaBlob : 4-bit Nibble 编码序列 (2 bp/byte, 4M ZSTD) │
                │   • topBlob : SoA 连续列 (topStart[N+1], topParent,      │
                │               topParentRev, topNextParalogy) (4M ZSTD)   │
                │   • botBlob : SoA 连续列 (botStart[M+1], botChildIdx,    │
                │               botChildRev) (4M ZSTD)                     │
                │ [Compressed TOC: 物种树拓扑、序列区间、各列 Blob 偏移]   │
                └──────────────────────────────────────────────────────────┘
```

1. **列式连续数组（SoA）替代结构体数组（AoS）**：
   - 将基因组片段起止坐标存为单调递增的哨兵数组 `topStart[0..N]` / `botStart[0..M]`（省去显式 `length` 字段：`len(i) = start[i+1] - start[i]`），使坐标定位 `findTopSegAtSite(pos)` 退化为纯连续 `int64_t` 数组上的高缓存命中二分查找；
   - `topBottomParse` 与 `botTopParse` 上下穿插索引无需落盘，加载分片时在内存按双单调区间线性并行重建（`updateGenomeParseInfo`），大幅减小磁盘体积（363 鸟 725 基因组总体积仅 **`422 GB`**）。
2. **4 MiB 独立块并行 ZSTD 与零拷贝散射读取**：
   - 每个列 Blob 按 `4 MiB` 未压缩块独立压缩并记录块偏移表；读取时多线程通过 `pread` 直接将各压缩块并行解压到目标 `std::vector` 对应的内存切片偏移处，**零额外内存拷贝、零单线程解压瓶颈**。
3. **统一二进制目录广播（`manifest.toc.zst`）与 LRU 文件句柄池**：
   - 打开万级分片目录时，仅需毫秒级读取单个 `manifest.toc.zst`（MPI 模式下由 Rank 0 读取一次并 `MPI_Bcast` 广播给所有进程），结合有界 LRU 文件描述符池按需读取对应分片 Blob，避免并行文件系统元数据风暴。

---

### 4.3 支系分批有界内存流式引擎（解决千/万物种内存墙）

所有 `CHAL` 全树投影工具（`rabbit-hal4dExtract`、`rabbit-halPhyloP`、`rabbit-cactus-hal2maf` 及其 MPI 版本）均内置了 **Cgroup 感知的支系分批有界内存流式引擎（`buildCladeBatches`）**：

1. **自动内存预算探测（`detectEffectiveCacheBudgetBytes`）**：
   - 启动时自动检查 Linux Cgroup v2（`memory.max`）、Cgroup v1（`memory.limit_in_bytes`）、Slurm 环境变量（`SLURM_MEM_PER_NODE` / `SLURM_MEM_PER_CPU`）及 `/proc/meminfo` 可用物理内存，自动预留运行栈与输出缓冲余量（也可通过环境变量 `RC_CHAL_CACHE_GIB=<GiB>` 显式指定预算）。
2. **主干常驻 + 互斥支系流式投影（100% 数学无损等价）**：
   - 当全树工作集超出当前内存预算时，引擎将 **`refGenome → root` 主干路径（spine）** 设为常驻内存集合（严格保证参考基因组自身及主干祖先上的旁系同源循环环路 `topNextParalogy` 在任意批次中完整闭合）；
   - 将所有待投影目标物种按进化树 DFS 前序划分为 $B$ 个互不相交的进化支批次（`CladeBatch`），保证每个批次对应的**最小连通生成子树**（`SegSoA + 所需 4-bit DNA`）严格小于单批内存预算；
   - 逐批并行解压并完成参考区间向该批支系物种的列映射，批结束立即调用 `evictGenomeData` 释放该支系全部 `SegSoA` 与 `DNA` 内存，最终无损归并全部目标物种列（与全树一次性加载 `SHA-256` / `IEEE-754` 100% 逐位一致）。

---

### 4.4 `CHAL` 下游分析工具链使用详解

> **通用输入路径规则**：以下所有工具的 `<chalPath>` 参数均**无缝支持三种输入形态**：
> 1. 单文件归档：`./outputs/birds10.chal`（或 `.hal` 命名的 CHAL 文件）
> 2. 分片目录路径：`./runs/birds363/shards`
> 3. 分片清单文件：`./runs/birds363/shards/manifest.json`

#### (1) 查看全树组装与比对统计 (`rabbit-halStats`)

```bash
# 秒级输出物种树、725 个基因组的序列数、总碱基长、Top/Bottom 片段数（仅读 TOC，内存 < 2 GiB）
./bin/rabbit-halStats ./runs/birds363/shards > halStats.txt

# 查看特定基因组的染色体/Scaffold 列表或树拓扑
./bin/rabbit-halStats --tree ./runs/birds363/shards
./bin/rabbit-halStats --chromSizes Gallus_gallus ./runs/birds363/shards
```

#### (2) 提取任一现存或重建祖先基因组序列 (`rabbit-hal2fasta`)

```bash
# 导出重建的鸟类共同祖先 Anc0 基因组 FASTA
./bin/rabbit-hal2fasta ./runs/birds363/shards Anc0 > Anc0.fa
```

#### (3) 高吞吐多序列比对 MAF 导出 (`rabbit-cactus-hal2maf` / `rabbit-cactus-hal2maf-mpi`)

内置区间流式投影 + 内存级 `taffy norm/sort` 块归并 + 多线程 `libdeflate` `BGZF` `.maf.gz` 压缩输出（100% 兼容原版 `cactus-hal2maf` 参数）：

```bash
# A. 单节点 OpenMP 导出（自动启用支系分批有界内存流式，可导出全基因组或指定染色体/BED 区间）
./bin/rabbit-cactus-hal2maf \
    ./work/js-maf \
    ./runs/birds363/shards \
    ./outputs/chr28.maf.gz \
    --refGenome Gallus_gallus \
    --refSequence chr28 \
    --noAncestors \
    --outType norm \
    --chunkSize 1000000 \
    --maxCores 256

# B. 多节点 MPI 集体并行导出（无锁 MPI_Exscan + MPI_File_write_at_all 直写单个 .maf.gz，或按参考染色体分文件写出）
mpirun -np 8 --map-by socket --bind-to none \
    ./bin/rabbit-cactus-hal2maf-mpi \
    ./work/js-maf-mpi \
    ./runs/birds363/shards \
    ./outputs/birds363_per_chrom_maf \
    --refGenome Gallus_gallus \
    --noAncestors \
    --outType norm \
    --chunkSize 1000000 \
    --perChromOutDir ./outputs/birds363_per_chrom_maf \
    --maxCores 256
```
- 实用子集过滤参数：`--subtree <AncestorName>`（仅导出指定进化支子树）、`--targetGenomes <g1,g2,...>`、`--bedRanges <regions.bed>`、`--onlyOrthologs`。

#### (4) 全基因组四倍简并位点（4D Sites）提取与中性演化树拟合 (`rabbit-hal4dExtract`)

兼容官方 `hal4dExtract`（支持正负链剪接 `BED12` 基因注释），并新增 **`--outSS` 单遍直出 PHAST Sufficient Statistics (`.ss`) 格式**，彻底省去传统 `hal4dExtract → hal2maf → msa_view → phyloFit` 中耗时巨大的中间 MAF 导出环节：

```bash
# 1. 单节点单遍提取全基因组 4D 位点 BED12 + PHAST .ss + 剪枝叶节点树（363 鸟 17,874 基因仅需 4m 45s，峰值内存 191 GiB）
./bin/rabbit-hal4dExtract \
    ./runs/birds363/shards \
    Gallus_gallus \
    Gallus_gallus.genes.bed12 \
    birds363_4d.bed \
    --outSS birds363_4d.ss \
    --outTree birds363_leaves.nh \
    --threads 256

# （可选）仅提取在全部目标物种中均严格满足四倍简并密码子的保守 4D 位点：追加 --conserved

# 2. 直接将 .ss 送入 PHAST phyloFit 拟合 REV 中性演化模型
phyloFit --tree birds363_leaves.nh --subst-mod REV --EM --msa-format SS \
    birds363_4d.ss --out-root birds363_neutral
```

#### (5) 单碱基演化保守性 / 加速进化评分 (`rabbit-halPhyloP` / `rabbit-cactus-phylop-mpi`)

直接基于 `CHAL` 与 `phyloFit` `.mod` 中性模型并行计算单碱基 `CONACC`（正分代表保守约束，负分代表加速演化），原生支持 `.wig` 或并行 `BGZF` 压缩 `.wig.gz` 输出，并支持 **`--subtrees` 单遍扫描同时计算全树 + 多个特定支系的加速/保守轨道**：

```bash
# A. 单节点 OpenMP 计算单碱基 PhyloP（自动支系流式限流，支持全基因组、--refSequence 或 --refBed）
./bin/rabbit-halPhyloP \
    ./runs/birds363/shards \
    Gallus_gallus \
    birds363_neutral.mod \
    chr28_phylop.wig.gz \
    --refSequence chr28 \
    --threads 256

# B. 多节点 MPI 分布式全基因组 PhyloP + 单遍多支系同步发现（--subtrees）
mpirun -np 8 --map-by socket --bind-to none \
    ./bin/rabbit-cactus-phylop-mpi \
    ./runs/birds363/shards \
    Gallus_gallus \
    birds363_neutral.mod \
    whole_genome_phylop.wig.gz \
    --subtrees Anc10,Anc45,Anc120 \
    --outSubtreeDir ./clade_phylop_tracks \
    --chunkSize 1000000 \
    --threads 128
```

#### (6) 与官方 HDF5 `.hal` 无损转换 (`chal2hal`)

当外部第三方工具强制要求读取传统 HDF5 `.hal` 文件时，可离线无损转换：

```bash
./bin/chal2hal ./outputs/birds10.chal ./outputs/birds10.hdf5.hal
```

#### (7) 运行时调优环境变量速查

| 环境变量 | 作用说明 | 默认行为 |
| :--- | :--- | :--- |
| `RC_MPI_DIST_BAR=1` | 在 `rabbit-cactus-mpi` 中开启跨 Rank 分布式 `abPOA` `BAR` 协同加速 | 推荐多节点开启（`1`） |
| `RC_CHAL_CACHE_GIB=<float>` | 显式设置 `CHAL` 下游流式工具的单进程内存预算上限（单位 `GiB`） | 自动探测 Cgroup / Slurm / 可用物理内存 |
| `RABBIT_CHAL_THREADS=<int>` | 指定 `rabbit-hal*` 工具默认 OpenMP 线程数（亦可传 `--threads <N>`） | 自动读取 `--threads` 或 `OMP_NUM_THREADS` / 全部可用核 |
| `RC_ENABLE_SMT=1` | 在单机 `rabbit-cactus` 中允许使用 SMT 超线程逻辑核 | 默认关闭（`0`，默认仅绑定物理核） |

---

## 5. 实测性能与 B10K 363 鸟科学验证

### 5.1 不同硬件平台全基因组比对实测（全部满足 `Progressive Cactus v4.0.0` `SHA-256` 逐字节一致）

| 硬件平台 | 数据集规模 | 资源配置 | 端到端实测耗时 | 峰值内存 / 说明 |
| :--- | :--- | :--- | :---: | :--- |
| **双路 Intel Xeon Platinum 8373C**<br>(`72` 物理核 / `144T`, x86 AVX-512) | 10 鸟全基因组<br>(`11.19 Gbp`, 9 祖先) | 原版 Cactus `v4.0.0` (72C)<br>优化版 Toil `v4` (72C)<br>**RabbitCactus 纯 CPU (72C)**<br>**RabbitCactus 纯 CPU (144T)**<br>**RabbitCactus CPU+GPU 异构** | `17h 18m` (`62,308 s`)<br>`14h 09m` (`50,932 s`)<br>**`3h 40m` (`13,211 s`, `4.72×`)**<br>**`3h 18m` (`11,883 s`, `5.24×`)**<br>**`1h 45m` (`6,324 s`, `9.85×`)** | 同硬件平台严格对照；`.hal` (`04bc9363...`) 与 `.maf.gz` (`c6719ae1...`) `SHA-256` 完全一致 |
| **ARMv9 多核集群 (`szsc3`)**<br>(ARMv9 `SVE2` 原生后端) | 10 鸟全基因组<br>(`11.19 Gbp`, 9 祖先) | 1 节点 (`592C`)<br>4 节点 (`2,368C` MPI) | **`2h 13m` (`7,983 s`)**<br>**`1h 09m` (`4,140 s`)** | 跨架构 x86 vs ARMv9 输出 `SHA-256` 100% 逐字节一致 |
| **双路 AMD EPYC 9Y25 (`bscc-m8`)**<br>(`256` 物理核/节点, Zen 5, 100G IB) | 10 鸟全基因组<br>(`11.19 Gbp`, 9 祖先) | 1 节点 (`256C`)<br>2 节点 (`512C`, 4 Ranks) | **`1h 13m` (`4,375 s` align)**<br>**`43m 11s` (`2,591 s` align)** | `1N → 2N` 强扩展并行效率 **`84.4%`**，单机峰值 `90.8 GiB` |
| **双路 AMD EPYC 9Y25 (`bscc-m8`)**<br>(`256` 物理核/节点, Zen 5, 100G IB) | **B10K 363 鸟全基因组**<br>(**`399.80 Gbp`**, 725 基因组) | **4 节点 (`1,024C`, 8 Ranks)** | **`8h 27m 45s` (`30,465 s`)**<br>(总计 **`8,666` 核时**) | 单节点峰值 **`86.5 GiB`**；产出 **`422 GB`** (`362` 个 `.chal` 分片) |

### 5.2 B10K 363 鸟四层科学验证摘要（对标 *Nature 2020* `363-avian-2020` 官方基准）

完整实验配置、内存剖析与四层对标 JSON 报告归档于 [`results/m83_birds363_v12_4n1024c/`](results/m83_birds363_v12_4n1024c/README.md)：

1. **L1 全树组装完整性（`rabbit-halStats`，耗时 `9 s`）**：`725/725` 个基因组完整无损；`362` 个重建祖先基因组中位长度 **`1.050 Gbp`**（`P05–P95: 0.990–1.173 Gbp`，树根 `1.081 Gbp`），与现存 363 鸟中位长度（`1.074 Gbp`）高度一致，`0` 坍缩或异常膨胀节点。
2. **L2 同源序列覆盖度（`chr28` `4.74 Mbp` 725-way MAF，耗时 `8m 35s`，峰值 `254.1 GiB`）**：编码区（CDS）平均比对深度 **`321.7` 个物种**（官方 `chicken.bigMaf` 为 `322.2` 个物种，**`99.84%` 一致**），跨 7 个代表目原有同源坐标召回率达 **`91.6%–98.8%`**。
3. **L3 全基因组 4D 位点零先验盲拟合中性树（`17,874` 基因，耗时 `4m 45s`，峰值 `191.1 GiB`）**：提取 **`3,859,106` 个 4D 位点**，**`363/363` 物种零缺失**（中位覆盖度 `78.49%`）；剥离全部初始枝长做纯拓扑 `phyloFit` 盲拟合，`723` 条演化枝与 *Nature 2020* 官方中性树相关性达 **`r = 0.9757`（叶枝秩相关 `ρ = 0.9813`，内枝对官方 4D 树 `r = 0.9858`）**。
4. **L4 单碱基 `PhyloP` 保守性评分（`chr28` `4.44 Mbp` 共有有效位点，耗时 `4m 28s`，峰值 `190.9 GiB`）**：对 *Nature 2020* 官方保守元件（`687.5 Kbp`）的单碱基识别 **`AUROC = 0.9654`**；保守位点（`PhyloP ≥ 2.0`）占比 **`15.31%`**（官方 **`15.30%`**），准确重现 `CDS pos 1+2 (+4.59) >> CDS pos 3 (+0.01) > 非编码区 (-0.09 ~ -0.25)` 的自然选择约束梯度。

---

## 更多架构与基准文档

- [`results/m83_birds363_v12_4n1024c/README.md`](results/m83_birds363_v12_4n1024c/README.md)：B10K 363 鸟 4 节点生产运行、有界内存流式性能与四层科学验证详单
- [`docs/scalability_10k_1m_assessment.md`](docs/scalability_10k_1m_assessment.md)：从十鸟到 B10K 万鸟（`10,000`）及百万基因组规模的系统架构扩展性定量评估
- [`docs/ROADMAP.md`](docs/ROADMAP.md) & [`docs/benchmark_v9.md`](docs/benchmark_v9.md)：底层微架构向量化、`CAF` 连续数组扁平化与无损等价优化演进记录
