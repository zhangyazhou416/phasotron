# Phasotron v2 设计：dspsr 兼容 CLI、统一数据源与可插拔计算后端

> **状态**：设计稿（2026-12-13）。本文取代 v1 中关于 **CUDA/加速器、DADA 环形缓冲区、CLI 解析、算法可插拔** 的决策；
> v1 原文保留为 [DESIGN_V1.md](DESIGN_V1.md)。其余未变更的架构与数值细节仍见 [DETAILED_DESIGN.md](DETAILED_DESIGN.md)。
>
> **一句话**：保持 dspsr 的命令行与数据语义；处理流程是数据（`Flow` → `Plan` → `Runtime`），
> 「输入源」「计算后端」「算法」是三个正交扩展点；文件与 DADA 环形缓冲共用同一条处理路径，输出是 PSRFITS FOLD。
>
> **处理流程模型（`Signal`/`Node`/`Flow`/`Plan`/`Runtime`）以 [PROCESSING_FLOW.md](PROCESSING_FLOW.md) 为准**；
> 本文写架构落点、输入/输出、后端与算法细节。

---

## 0. 决策变更摘要

| 项 | v1 | v2 |
|---|---|---|
| CUDA/GPU | 移除 | **可选计算后端**；CPU 为基线，CUDA 可运行时选择 |
| 未来加速卡 | — | 通过 `BackendProvider` 注册/插件接入，核心与公共头不出现厂商 API |
| DADA 环形缓冲 | PSRDADA 可选后端 | **普通输入之一**：`RingSource` 对接 DADA 环（上游由 [jue](../../../mygit/jue) 写入），与文件只差一个能力位 |
| DADA 基带文件 | 保留 | 保留，与环形缓冲共享 ASCII 头解析 |
| CLI | CLI11 / 自研轻量解析 | **`getopt_long_only` 兼容层**，与 dspsr 的单横线长选项、缩写、`-D123` 行为一致 |
| 算法选择 | 固定实现 | **实现注册表**：响应可相乘；独立卷积可换 FFT/时域 FIR；可融合进滤波器组（即 `-F N:D`）；相位模型 exact/taylor |
| 处理流程 | 代码里手工搭 Operation 链 | **流程即数据**：dspsr 选项或 `--flow` → `Flow` → `Plan` → `Runtime`，规划期做类型检查与窗口几何 |
| 线程模型 | 单线程参考 + 块并行 | 并行纯前缀 + 有序串行归约：作业窗口并行、`fold` 按 seq 累加，`--threads` 不改变结果 |
| 数据内存 | 仅主机 | `MemorySpace{Host, HostPinned, Device}` + `Buffer`/`TensorView` |
| 输出 | PSRFITS FOLD | 不变；新增流式行写入、后端/算法元数据 |
| 非目标 | PSRCHIVE/CUDA/SWIG/定标/MPI/PGPLOT | PSRCHIVE/SWIG/定标/MPI/PGPLOT 仍为非目标；CUDA 转为目标 |

**不变的目标**：无 PSRCHIVE 依赖、无 SWIG、C++17、CMake、CPU 为功能与数值基线、PSRFITS 输出可与
PSRCHIVE/Phasar 互操作、数值结果对标旧 dspsr。

---

## 1. 目标与验收

### 1.1 功能目标

1. **CLI 兼容**：dspsr 的常用脚本命令（单横线长选项、短选项、逗号列表、负参数）不经修改即可运行；
   不支持的选项给出明确错误，而不是静默忽略。
2. **输入**：PSRFITS search、SIGPROC filterbank、DADA 基带文件、**DADA 环形缓冲**（上游由 jue 写入）、dummy/合成源。
3. **输出**：PSRFITS FOLD；可选 SIGPROC filterbank（`psrfil`）。
4. **计算**：CPU 单线程/多线程；CUDA 单卡/多卡；未来其他计算卡通过后端插件接入。
5. **算法**：相干消色散拆成响应、算法、施加位置三件独立的事——独立卷积可换实现（FFT overlap-save、时域 FIR），
   响应可融合进滤波器组（`-F N:D`），相位模型至少两种（exact、taylor）；FFT 库可切换（PocketFFT/FFTW3f/cuFFT）。
6. **实时**：DADA 环形缓冲支持持续流、EOD、SIGINT、背压、可选丢块策略、头更新与设备内存环。
7. **流程**：由命令行定义。dspsr 选项是生成 `Flow` 的兼容前端；`--print-plan` 在启动时给出完整处理流程。

### 1.2 验收标准

| 项 | 标准 |
|---|---|
| CLI | dspsr 选项矩阵中标记 `Exact` 的项逐项通过兼容测试；`Removed` 项返回可读错误 |
| 数值（CPU） | 与旧 dspsr 同配置输出逐 bin 相对误差 < 1e-6（float32 路径） |
| 数值（CUDA） | 与 CPU 基线逐 bin 相对误差 < 1e-5；hits 完全一致；权重/时间/头部一致 |
| 算法等价 | FFT/FIR/PFB 三种相干消色散在同一数据上互相验证（FFT/FIR 是独立卷积的两种算法，PFB 是融合进滤波器组的施加位置；FIR 为参考，其余在容差内） |
| 确定性 | 同一输入下 `--threads 1/4/16` 的输出逐位一致；`--print-plan` 的输出可作为复现依据 |
| 实时 | 环形缓冲端到端吞吐 ≥ 输入带宽；背压下不丢数据；SIGINT 在 500 ms 内退出并写出已完成子积分 |
| 扩展性 | 新增一个计算后端只需新增独立 target + 注册函数；新增格式只需实现 `Format`；新增算法只需注册 engine |
| 构建 | 无 CUDA 环境可完整构建/测试；有 CUDA 时 `-DPHASOTRON_WITH_CUDA=ON` 构建后端 |

---

## 2. 需求矩阵

### 2.1 输入格式

| 格式 | 探测方式 | Reader | 原生内存 | 可 seek | 流式 | 备注 |
|---|---|---|---|---|---|---|
| PSRFITS search | FITS `FITSTYPE=PSRFITS` | CFITSIO 直读 | Host | 是 | 否 | 支持 1/2/4/8/16-bit、DAT_SCL/OFFS/WTS |
| SIGPROC | 二进制头 `HEADER_START` | 自研头解析 | Host | 是 | 否 | nbits 1/2/4/8/16/32 |
| DADA 文件 | ASCII 头 `HDR_VERSION`/`INSTRUMENT` | 自研 | Host | 是 | 否 | 4096 字节头或 `.hdr` |
| DADA 环 | 描述文件 `DADA INFO:` 或十六进制 key | `RingSource`（`jue::DataBlockRead`） | Host 或 Device | 否 | 是 | 单写多读；viewer 可选 |
| UWB | machine `UWB/Medusa/Apollo` | 自研 | Host | 是 | 否 | 16-bit offset-binary；2/4/8-bit 变体 |
| dummy | `--format dummy` | 合成 | Host | 是 | 否 | 测试信号源 |

### 2.2 计算后端能力矩阵（v2 目标）

| 操作 | CPU | CUDA | 说明 |
|---|---|---|---|
| Unpack（位→float） | ✅ | ✅ | 2-bit/4-bit 直方图校正可后置 |
| Convolution / Dedispersion | ✅ | ✅ | cuFFT + 相位乘 kernel |
| Filterbank / InverseFilterbank | ✅ | ✅ | batched FFT |
| Detection / FourthMoment | ✅ | ✅ | 平方律、极化合成 |
| PScrunch/TScrunch/FScrunch | ✅ | ✅ | 通道/时间压缩 |
| Rescale | ✅ | ✅ | 每区间统计 |
| SpectralKurtosis / SKFilterbank | ✅ | ✅（Phase 3） | 可先 CPU |
| Fold | ✅ | ✅ | 设备端累加，子积分结束 D2H |
| PSRFITS Writer | ✅ | —（主机） | 结果 D2H 后写 |
| 环读取（`RingSource`） | ✅ | ✅ | 设备环零拷贝；主机环 pinned + H2D |

### 2.3 运行时选择

```text
--compute-backend cpu|cuda|<plugin>     # 默认 cpu
--cuda 0,1                              # dspsr 兼容；隐含 compute-backend=cuda
--threads 8                             # dspsr 兼容；CPU worker 数
--cpu 0-7,16-23                         # dspsr 兼容；CPU 亲和性
--dedisp-method fft|fir|pfb             # 新；相干消色散应用方法
--dedisp-phase exact|taylor             # 新；相位模型
-Z pocketfft|fftw3f|cufft|help          # dspsr 兼容；FFT 库
--require-backend                       # 新；禁止静默回退
```

优先级：显式 `--compute-backend` > `--cuda`（隐含 cuda）> 默认 cpu。
`--compute-backend cpu` 与 `--cuda` 同时出现视为配置冲突（报错），避免“以为在用 GPU”的静默回退。
`--threads` 在 CUDA 模式下仍追加 CPU worker（与 dspsr 的 `nthread + ndevice` 语义一致）。

---

## 3. 架构

### 3.1 分层与 CMake target

```text
L5 apps/             psrfold, psrfil
        │
L4 pipeline/         Flow 前端（兼容模板 / --flow）、Planner、Runtime（作业池、有序归约）
        │
L3 backends/         phasotron_backend_cpu, phasotron_backend_cuda(可选),
        │            <future backend plugins>
L3 ops/              Node：Stream（unpack/filterbank/convolve/detect/sk…）、Reduce（fold）、Response
        │
L2 compute/          MemorySpace, Buffer, ExecutionContext, Stream,
        │            BackendRegistry
L2 predict/          Polyco, T2PREDICT
        │
L1 io/               Source（FileSource / RingSource）、FormatRegistry、Sink、
        │            PSRFITS/SIGPROC/DADA 文件/dummy
        │
L0 core/             MJD, Observation, BitSeries, TimeSeries, PhaseSeries,
                     Error, Log, AlignedBuffer
```

| Target | 依赖 | 说明 |
|---|---|---|
| `phasotron_core` | STL, spdlog（私有） | 数据模型、MJD、错误、日志 |
| `phasotron_predict` | core | Polyco/T2PREDICT |
| `phasotron_compute` | core | 内存空间、Buffer、ExecutionContext、Stream |
| `phasotron_io` | core, compute, CFITSIO, jue（可选） | 文件与环形缓冲输入、PSRFITS/SIGPROC 写出（当前只有 `Source` 接口头文件） |
| `phasotron_ops` | core, predict, compute | `Node` 接口与各类 Stream/Reduce 节点、`Response`、实现接口、NodeRegistry（当前只有接口头文件） |
| `phasotron_backend_cpu` | ops, OpenMP（可选） | CPU 实现（algorithm × backend） |
| `phasotron_backend_cuda` | ops, CUDAToolkit, cuFFT | CUDA 实现（可选） |
| `phasotron_pipeline` | io, ops, backend_cpu, [backend_cuda] | Flow 前端、Planner、Runtime（作业池、有序归约）、写出。**已实现**：`Flow`、`Planner`（类型检查、自动补全、窗口几何）、单线程 `Runtime` |
| `phasotron_cli` | core | `getopt_long_only` 兼容菜单、dspsr 选项 → Flow 模板、`--flow` 解析 |
| `psrfold` / `psrfil` | pipeline, cli | 可执行程序；安装 `dspsr`/`digifil` 兼容软链 |

**铁律**：

1. 公共头文件（`include/phasotron/`）不出现 `cuda*.h`、`fitsio.h`、`jue/*.h`；
2. 后端只通过 `phasotron_compute`/`phasotron_ops` 的抽象接口接触核心；
3. 后端注册必须显式（`register_builtin_backends()` 或 `dlopen` 插件），禁止静态构造顺序依赖；
4. 业务状态不放在全局变量；唯一的进程级单例是日志注册表。

### 3.2 运行时拓扑

```text
psrfold
 ├── cli::Menu (getopt_long_only) ──→ dspsr 选项 → Flow 模板 ─┐
 ├── --flow 解析器 ────────────────────────────────────────────┼──→ Flow
 ├── SourceRegistry ──→ Source（文件 / DADA 环 / dummy）        │
 ├── NodeRegistry ────→ (algorithm, backend) 实现               ▼
 ├── Planner ──→ Plan（类型检查、融合、窗口几何、后端绑定、子积分表）
 └── Runtime ──→ 作业池（CPU 线程 / GPU stream）+ 有序归约 + Sink（PSRFITS）
```

### 3.3 关键抽象

```cpp
namespace phasotron {

enum class MemorySpace { Host, HostPinned, Device };

struct DeviceSpec {
  std::string backend;   // "cpu", "cuda", "hip", ...
  int device = -1;       // CPU: -1；CUDA: 设备号
};

class Buffer {                       // 连续、对齐、可跨 Host/Device
 public:
  static std::shared_ptr<Buffer> alloc(size_t bytes, MemorySpace, int device = -1);
  static std::shared_ptr<Buffer> wrap(void* ptr, size_t bytes, MemorySpace,
                                      std::function<void()> release = {});
  void*  data();
  size_t bytes() const;
  MemorySpace space() const;
  int    device() const;
};

class Stream {                       // CUDA stream / CPU 线程上下文 / 未来队列
 public:
  virtual void synchronize() = 0;
  virtual void* native_handle() = 0;
};

class ExecutionContext {
 public:
  virtual DeviceSpec device() const = 0;
  virtual std::shared_ptr<Stream> create_stream() = 0;
  virtual std::shared_ptr<Buffer> alloc(size_t bytes, MemorySpace) = 0;
  virtual void copy(Buffer& dst, const Buffer& src, size_t bytes, Stream&) = 0;
  virtual void synchronize() = 0;
};

} // namespace phasotron
```

**节点的定义与实现分离**（契约与窗口语义见 [PROCESSING_FLOW.md §4](PROCESSING_FLOW.md)）：

```cpp
class Node {                         // 节点种类：契约只写一次，与设备无关
 public:
  virtual Contract contract(const SignalType& in, const Meta&) const = 0;
  virtual void     prepare(const Plan&, Context&) {}
  virtual void     process(const Signal& in, Signal& out, Context&) = 0;
};

class ConvolveImpl {                 // (algorithm, backend) 实现，定义在 ops，由 BackendProvider 创建
 public:
  virtual void prepare(const ConvolveConfig&, Context&) = 0;
  virtual void process(const Signal& in, Signal& out, Context&) = 0;
};
```

- `Node` 接口、`NodeRegistry`、`BackendProvider`/`BackendRegistry` 都在 `phasotron_ops`；
  `phasotron_compute` 只提供内存/上下文；backend 实现依赖 ops，ops 不依赖 backend；
  pipeline 依赖 ops + 具体 backend，形成无环 DAG。
- 新增**操作**：实现一个 `Node` 子类并注册；无需改核心/CLI。
- 新增**算法**：为已有节点注册一个新的 `(algorithm, backend)` 实现。
- 新增**后端**：实现 `BackendProvider`，返回该后端支持的实现；缺实现的节点由规划器回退 CPU。
- 新增**文件格式**：实现 `Format`（探测 + `Reader` + `unpack` 参数），注册到 `FormatRegistry`；
  只有新的传输方式（如另一种环协议）才需要实现 `Source`。

### 3.4 算法/后端注册表

```cpp
enum class NodeKind { Unpack, Convolve, Filterbank, InverseFilterbank, SampleDelay,
                      Detection, Fold, Scrunch, Rescale, SpectralKurtosis };

struct AlgorithmInfo {
  NodeKind   kind;
  std::string name;          // "ols-fft", "fir", ...
  std::string description;
  std::string backend_mask;  // "cpu,cuda" 或能力位
};

class BackendProvider {
 public:
  virtual std::string name() const = 0;
  virtual bool available() const = 0;
  virtual std::unique_ptr<ExecutionContext> create_context(const DeviceSpec&) = 0;
  virtual bool has(NodeKind kind, const std::string& algorithm) const = 0;
  virtual std::unique_ptr<NodeImpl> create(NodeKind kind, const std::string& algorithm,
                                           const EngineOptions&) = 0;
  // 未实现的 (kind, algorithm) 返回 nullptr；新增节点种类不需要改这个接口
};

class BackendRegistry {
 public:
  void add(std::unique_ptr<BackendProvider>);
  BackendProvider* find(const std::string& name);
  std::vector<AlgorithmInfo> algorithms(NodeKind) const;
};

// apps 显式调用；CUDA 版本由 phasotron_backend_cuda 提供
void register_builtin_backends(BackendRegistry&);

} // namespace phasotron
```

选择与回退：

1. `--require-backend`：请求的后端缺少某操作 engine → 立即报错。
2. 默认：逐操作回退到 CPU，日志 `warn`，`HISTORY` 记录 `backend_fallback`。
3. 后端可用性在**运行时**检查（CUDA 设备数、驱动版本、jue 设备环设备号）；
   构建时缺失则 `--cuda` 报 "not built with CUDA"。
4. `auto` 策略：CPU 基线；若 `--cuda` 给出则优先 CUDA；未来可加 `--backend-priority`。

---

## 4. CLI 兼容性

### 4.1 解析器：`getopt_long_only`

dspsr 使用 PSRCHIVE `CommandLine::Menu`，底层是 `getopt_long_only`（见
[CommandLine.C](../../source/psrchive/Util/genutil/CommandLine.C)）。因此它支持：

- `-D 123.4`、`-D123.4`；
- `-cuda 0,1`、`--cuda 0,1`（单/双横线均可）；
- `-skz`、`-turns 10`、`-Lmin 5` 等**单横线长选项**；
- 唯一前缀缩写（如 `-thre 4` 匹配 `-threads`，若有歧义则报错）；
- 短选项捆绑（如 `-qV`）；
- `--` 终止选项；负参数作为 option argument 正常消费；
- 数字短选项（如 `-2 0x01`）。

注意 dspsr 的注册方式：`menu.add(value, 'B', "bandwidth")` 只注册**短选项** `-B`
（第三参是 metavar）；`menu.add(value, "cuda", "devices")` 只注册**长选项** `-cuda`
（getopt_long_only 也接受 `--cuda`）。Phasotron 完整接受这两类拼写，并额外提供
`--bandwidth` 等长别名（Alias，不属于 dspsr 原始接口）。逐项真实拼写见
[CLI_COMPAT.md](CLI_COMPAT.md) §0。

Phasotron 的 `phasotron_cli` 直接基于 `getopt_long_only` 实现一个轻量 `Menu`
（重写 PSRCHIVE 的 `CommandLine`，不引入其依赖）：

```cpp
cli::Menu menu;
menu.add(fold_config.dm, 'D', "dm", "dispersion measure");
menu.add(fold_config.sk_zap, ' ', "skz", "apply spectral kurtosis");
menu.add(callback, ' ', "cuda", "devices");
menu.parse(argc, argv);
```

- `short_name == ' '` 表示仅长选项；
- `long_name` 可含 `:` 后缀表示必需参数；无冒号为布尔开关；
- 支持 `Option<T>`/lambda 绑定、默认值、帮助分组；
- 错误信息包含 `unrecognized option '...'`、`ambiguous option '...'`、`missing argument`；
- `-h/--help` 按 dspsr 的分组顺序输出（Source / Clock / RFI / Dispersion / Detection /
  Folding / Time division / Output / Memory & processing）。

**不引入 CLI11 到核心路径**（CLI11 可作为未来子命令工具的选配依赖，`psrfold` 不使用）。

平台说明：`getopt_long_only` 在 GNU libc 与 macOS libc 均可用；若未来移植到不提供的平台，
在 `phasotron_cli` 内提供等价的短选项 + 长选项分派 shim，行为契约不变。

### 4.2 兼容等级

| 等级 | 行为 | 示例 |
|---|---|---|
| `Exact` | 语义与 dspsr 一致 | `-D`、`-F`、`-K`、`-b`、`-L`、`-A`、`-O`、`-E`、`-P`、`-skz`、`--threads`、`--cuda` |
| `Alias` | 新名称，语义一致 | `--compute-backend` ↔ `--cuda`；`--list-compute-backends` |
| `AcceptedNoOp` | 解析但忽略，日志 warn | `-Y`（pdmp）、部分 PSRCHIVE 扩展 |
| `RemovedError` | 解析后明确报错 | `-j/-J`（psrsh）、`-a` 非 PSRFITS 值 |
| `New` | Phasotron 扩展 | `--dedisp-method`、`--dedisp-phase`、`--ring-drop-policy`、`--require-backend` |
| `Planned` | 接受但提示未实现 | `-G/--cyclic`、`--pac`、`-R` 的部分模式 |

完整逐项矩阵见 [CLI_COMPAT.md](CLI_COMPAT.md)。关键兼容点：

- `-K` = **去除通道间色散延迟（非相干）**；相干消色散由 `-D` + `coherent_dedispersion` 决定；
- `--threads N`（无 `-t` 短选项；避免与 digifil 的 `-t` 混淆）；
- `--cuda 0,1`（不是 `-t`）；`--cpu 0-7`；
- `-U 256` / `-U minX2`；`--minram MB`；
- `-Z help` 列出 FFT 库；
- `-S/-T` 在环形缓冲上退化为「丢弃到目标时刻 / 处理指定时长」；
- `-a` 只接受 `PSRFITS`（或 `FITS`），其他 archive class 报错；
- `-Y` 接受并忽略；`-j/-J` 报错；
- `--skz_config` 接受，支持的键集合在 CLI_COMPAT 中列明；未知键 warn；
- `-2 code` 支持数字短选项与 `0x` 十六进制；
- `-b -512` 这类负参数按 option argument 消费。

### 4.3 新增选项

| 选项 | 说明 |
|---|---|
| `--compute-backend cpu\|cuda\|<plugin>` | 选择计算后端 |
| `--cuda dev[,dev...]` | dspsr 兼容；等价于 `--compute-backend cuda --device ...` |
| `--threads N`、`--cpu cores` | dspsr 兼容；CPU 并行 |
| `--dedisp-method fft\|fir\|pfb` | 相干消色散应用方法 |
| `--dedisp-phase exact\|taylor` | 相位模型 |
| `--flow "<expr>"` | 显式声明处理流程（[PROCESSING_FLOW.md §5](PROCESSING_FLOW.md)）；与描述处理步骤的 dspsr 选项（`-D/-F/-K/-skz…`）互斥，输入/输出/资源选项照常生效 |
| `--print-plan[=json]` | 打印规划结果（流程、窗口几何、实现绑定）后退出 |
| `--strict-flow` / `--no-fuse` | 关闭自动补全 / 关闭融合 |
| `--list-nodes` | 列出可用节点、参数与契约 |
| `--job-seconds S` | 作业跨度；默认自动 |
| `-Z lib` / `--fft-backend lib` | FFT 库；`help` 列出 |
| `--require-backend` | 禁止回退 |
| `--list-compute-backends`、`--list-algorithms` | 列出后端/算法 |
| `--ring-drop-policy never\|lagging` | jue 写者落后策略（需在创建环时由写者设置；读侧只读） |
| `--ring-timeout sec` | 连接超时 |
| `--ring-transfers first\|all\|N` | 处理一个/连续/指定数量 transfer |
| `--asynch-fold` | dspsr 兼容；GPU 处理时 CPU 异步折叠 |
| `--float32` | 输出 float32 DATA（默认 int16） |
| `--overwrite` | 允许覆盖已有输出 |

> 注：`--ring-drop-policy` 的真正设置者是写者；读侧只能通过 `was_dropped()` 感知。
> Phasotron 作为读端时，该选项用于记录/监控策略期望，不改变环本身。

### 4.4 安装兼容软链

```bash
cmake --install build/release
# 安装后：
psrfold ...        # 主程序
dspsr -> psrfold   # 兼容软链（可选，CMake 选项 PHASOTRON_INSTALL_DSPSR_ALIAS=ON）
psrfil ...         # SIGPROC 输出
digifil -> psrfil
```

`argv[0]` 为 `dspsr` 时，帮助头与默认输出命名保持 dspsr 风格。

---

## 5. 输入层

### 5.1 统一 `Source`

```cpp
struct SourceCaps {
  bool seekable = false;          // 任意线程可读任意区间（文件）
  bool sequential_only = false;   // 只能由一个线程按序读（环）
  uint64_t resolution = 1;        // 最小寻读粒度（样本）
};

class Source {
 public:
  virtual const SignalType& info() const = 0;   // 产出信号的类型；rate 恒为 1
  virtual SourceCaps caps() const = 0;
  virtual uint64_t total_samples() const = 0;   // 0 = 长度未知（流式）
  // 读 [sample, sample + count) 到 out，其中的视图保持有效直到下一次调用。false = 数据结束
  virtual bool read(uint64_t sample, uint64_t count, Signal& out) = 0;
};
```

接口已实现：`include/phasotron/io/source.hpp`。随 `RingSource` 再补两项：原生内存空间与设备号（设备环零拷贝）、
`set_interrupt`。

- **文件与环产出 Raw 域的 `Signal`**：`data` 指向原始字节，`type` 描述位布局；行级 `scl/offs` 等格式细节随
  第一个 `Reader` 落地。合成源可以直接给出浮点域。流程里的第一个节点 `unpack` 把 Raw 转成浮点数据
  （Host 或 Device），文件与环形缓冲共用同一套解包/反量化/设备搬运路径。
- **文件与环的唯一区别是能力位**：`seekable` 的源由各 worker 自己读作业窗口；`sequential_only` 的源
  由一个读线程按序填有界队列。节点、`fold`、writer 对此无感知
  （[PROCESSING_FLOW.md §7.3、§8](PROCESSING_FLOW.md)）。
- 文件源：`FileSource` 把 `Reader` 适配成 `Source`；文件格式的探测与 `Reader` 仍是插件
  （`Format`/`FormatRegistry`，见 [DETAILED_DESIGN.md §4.1](DETAILED_DESIGN.md)）；`unpack` 节点负责位序/反量化。
- 环形源：`RingSource` 产出 Raw `Signal` 视图（Host 或 Device），跨块半帧在其内部对齐。
- `RingSource` 的槽位归还回调是唯一的生命周期出口；调度器保证在依赖该块的所有作业（含异步 kernel）完成后
  **正好调用一次**。

### 5.2 环形缓冲源 `RingSource`（DADA 环，由 jue 写入）

环形缓冲是上游的输出，读它与读 DADA 基带文件原则上相同；本节是实现 `RingSource` 时需要遵守的协议细节，
整个系统里只有这一个类知道 jue 的存在。

jue 的模型（见 [jue API](../../../mygit/jue/docs/api.md)）：

- 环对：`key` = 数据环，`key+1` = 头环（8 个 ASCII 头槽）；
- 角色：`DataBlockWrite` / `DataBlockRead` / `DataBlockView`；
- `DataBlockRead::lock()` 等 SOD；`read_header()` 读头；`open_block()` 拿满块；
  `get_buf_bytes()` 有效字节；`get_block_meta(seq,user0,user1,flags)`；`close_block(n)` 归还；
  一个 reader 对象对应一个进程/线程角色；`close()/unlock()` 结束当前 transfer；
- 阻塞可被 `set_interrupt()` + `volatile int*` 在 ~200 ms 内打断；`was_interrupted()` 区分中断/EOD；
- 环满时默认背压（`DropPolicy::NEVER`）；写者可设 `LAGGING` 跳过慢读者；
- 环可创建在 **GPU 设备内存**（`create(..., device_id)`）或主机内存；主机环可用
  `DataBlock::register_cuda()` 固定为 pinned 内存。

#### 5.2.1 描述符

`psrfold` 接受：

```text
dada                    # 十六进制 key（0xdada）
0xdada                  # 带前缀
ring.info               # 内容：
                        #   DADA INFO:
                        #   key dada
                        #   [viewer]
jue://dada              # 可选 URI
```

判定顺序（避免“文件名叫 dada”与 ring key 冲突）：

1. `jue://<key>` → ring；
2. 路径存在且前 10 字节为 `DADA INFO:` → ring 描述文件；
3. 路径存在 → 按普通文件走 FormatRegistry（文件格式探测，含 DADA 文件）；
4. 路径不存在且匹配 `^0?x?[0-9a-fA-F]{1,8}$` → ring key；
5. 否则报 `FileNotFound`。

#### 5.2.2 读取状态机

```text
connect(timeout) → set_interrupt(stop) → lock()
  loop transfers:
    read_header() → parse Observation
    loop blocks:
      open_block() → block ptr, bytes, meta
      frame-align / split / dispatch
      pipeline consumes block; release callback → close_block(consumed)
    end (open_block null): EOD or interrupt
    close()/unlock() → 若 --ring-transfers all 且写者继续，重新 lock
```

- **头解析**：复用 DADA 文件的 `AsciiHeader`/`Observation` 映射；必需键
  `UTC_START`、`FREQ`、`BW`、`NPOL`、`NBIT`、`TSAMP`（`NCHAN`/`NDIM` 默认 1），
  `SOURCE`/`OBS_NAME`、`TELESCOPE`、`INSTRUMENT` 作为元数据；缺必需键报
  `InvalidState` 并列出缺失键。测试/采集端若只写 `UTC_START` 等少量键，必须显式补全。
- **头更新**：每个 transfer 的 SOD 可带新头；`--ring-transfers all` 时逐个 transfer 处理，
  每个 transfer 重新解析 Observation。头不变时也允许重复读。
- **中途接入**：读者可能晚于 transfer 起点加入；若头环中已无可用头，必须用 `-m MJD`
  显式给出起始时刻，或用块元数据 `user0/user1` 的样本偏移重建时间轴；两者都没有则报错，
  禁止把“当前块”误当成观测起点。
- **帧对齐**：`frame_bytes = nchan*npol*ndim*nbit/8`；若 `get_buf_bytes()` 不是整数帧，
  把尾部 `< frame_bytes` 字节复制到内部 carry 缓冲，下一块前置。`RESOLUTION`（字节）
  用于写者对齐提示，不能假定读者块一定对齐。
- **块与作业窗口**：jue 块可能 64 MiB，也可能小于一个作业窗口（跨度 `J` + `lookback`）。
  读线程把帧对齐后的块拼接成作业窗口：大块切成多个窗口，小块合并。一个环块可能被多个窗口引用，
  所有引用的作业完成后才 `close_block`。
- **元数据约定**（建议采集端遵守，非强制）：
  | 字段 | 含义 |
  |---|---|
  | `seq` | 全局块序号；用于检测跳块/丢块 |
  | `user0` | 块首样本相对 transfer 起点的 `sample_offset` |
  | `user1` | 块首样本的 Unix 纳秒时间戳 |
  | `flags` | bit0 = 坏块；bit1 = `user0` 有效；bit2 = `user1` 有效 |
  
  字段无效/为 0 时，用头 `UTC_START + OBS_OFFSET` 与累计字节数推导；
  `flags & 0x1` 的块跳过并计入 `HISTORY`/sidecar。
- **EOD/中断**：`open_block()` 返回 null；`was_interrupted()` 为真则按 SIGINT 处理
  （写出已完成子积分/部分积分），否则按正常 EOD。`set_interrupt` 同时作用于头环与数据环。
- **seek**：环不可 seek。`-S/--seek seconds` 丢弃到目标时刻；`--seek MJD` 与头 `UTC_START`
  比较后丢弃；`-T/--total` 处理指定时长后主动 `unlock()` 退出（不是 EOD）。
- **多进程/多读者**：jue 的每个 reader 独立消费整条流，不是负载均衡。Phasotron
  单进程内只创建一个 reader，由调度器把作业分发给 worker；多个 phasotron 进程会**重复处理**
  同一流。文档与启动日志必须明确这一点。
- **丢块**：默认 `NEVER`（背压、不丢）。若写者使用 `LAGGING`，读侧 `was_dropped()`
  为真时记录 gap、在 `HISTORY` 写 `RING_DROPS`，并让受影响的子积分权重/完整性可见。
- **设备环**：`DataBlock::get_device() >= 0` 表示数据在 GPU 内存。
  - 计算后端设备相同：`Block` 直接包装设备指针，零拷贝；
  - 计算后端为 CPU：拷贝 D2H 到 host 缓冲后再分发；
  - 计算后端设备不同：默认报错；`--allow-peer-copy` 时用 `cudaMemcpyPeerAsync`。
- **主机环 + CUDA**：可选 `register_cuda()` 将环缓冲 pin 住；`Block` 是 pinned host 视图，
  由 `ExecutionContext::copy` 异步 H2D。若不 pin，则每次 H2D 使用普通页锁暂存。
- **槽位释放**：`Block::release` 必须在该块的所有消费者（包括异步 H2D/kernel）完成后调用；
  CUDA 路径用 `cudaEventRecord` + 回调/事件查询后 `close_block`，避免写者背压死锁。

#### 5.2.3 连接与错误

| 情况 | 处理 |
|---|---|
| key 不存在 / 超时 | `--ring-timeout` 内重试；超时报 `IoError`，提示 `dada_db`/`dada_cleanup`。jue 的 `DataBlockRead` 构造函数内部即 `connect()`，适配层通过“重试构造 + 退避”实现超时；`lock()` 等 SOD 则由 watchdog/中断标志限时 |
| 环布局版本不兼容 | jue 抛 `RuntimeError`；Phasotron 转 `UnsupportedFormat`，提示 `dada_cleanup` |
| 头缺少必要键 | 报 `InvalidState`，列出缺失键（FREQ/BW/NPOL/NBIT/TSAMP/UTC_START 等） |
| 中断 | 正常收尾，退出码 130 |
| 写者崩溃/EOD | `open_block()` null；按 EOD 处理，写 `HISTORY` |

### 5.3 DADA 基带文件

- 4096 字节 ASCII 头；`HDR_SIZE` 可扩展；无头时尝试同名 `.hdr`。
- 必需键：`HDR_VERSION`、`INSTRUMENT`、`TELESCOPE`、`SOURCE`、`FREQ`、`BW`、`NPOL`、`NBIT`、
  `NDIM`、`TSAMP`、`UTC_START`、`OBS_OFFSET`；`NCHAN` 默认 1。
- 兼容键：`MODE`（PSR/CAL）、`STATE`、`BASIS`、`RESOLUTION`（字节）、`PICOSECONDS`、
  `OBS_OFFSET`、`BINARY_FORMAT`、`PFB_NCHAN`、`DERIPPLE`、`OVERSAMPLING`。
- 与 dspsr `ASCIIObservation` 的语义一致；`OBS_OFFSET` 字节数换算为起始时间偏移。
- 多文件连续观测按 `telescope/source/freq/bw/nchan/npol/nbit/state/rate` 校验连续性。

### 5.4 PSRFITS / SIGPROC

沿用 [DETAILED_DESIGN.md](DETAILED_DESIGN.md) §4.3/§4.4 的读取器设计；v2 只增加：
- `FileSource`：把现有 Reader 适配为产出 `Block` 的 `Source`；
- 对 2-bit 非线性/线性反量化、`DAT_WTS=0`、`SIGNINT/ZERO_OFF` 的语义不变；
- 多文件 seek 支持（离线并行必需）。

---

## 6. 处理流程

> 流程模型（`Signal`/`Node`/`Flow`/`Plan`/`Runtime`）的定义与推导见 [PROCESSING_FLOW.md](PROCESSING_FLOW.md)。
> 本节只给出架构层面的结论。

### 6.1 一条流程，几种执行方式

| 由什么决定 | 取值 |
|---|---|
| 源的能力位 | `seekable`（文件）：worker 自己读作业窗口；`sequential_only`（环）：读线程 + 有界队列 |
| `--threads N` / `--cuda …` | 作业池的 worker 数与类型（主机线程 / GPU stream） |
| `--job-seconds S` | 作业跨度 `J`；默认按「重叠开销 ≤ 5% 且作业数 ≥ 4×worker 数」自动选取 |

节点、`fold`、writer 都不知道自己在哪种组合下运行。**没有「离线管线」和「流式管线」两套代码。**

### 6.2 调度：并行纯前缀 + 有序串行归约

```text
            ┌───────────── 可并行、乱序完成、纯函数 ─────────────┐   ┌──── 串行、按 seq 有序 ────┐
Source ─►   job 0 ─► 快流节点（按拓扑序依次执行）─► 结果 0 ─┐
            job 1 ─► …                                ─► 结果 1 ─┤► 重排 ─► fold ─► 慢流节点 ─► Sink
            …  由 N 个 worker 抢占，每个 worker 一套缓冲 ──────┘  缓冲
```

- 一个作业 = 源采样率下跨度 `J` 的窗口，外加各节点的 `lookback`（规划器算好）；
- 一个作业全程在同一个 worker 里跑完，节点之间不跨线程、不加锁；
- 结果经容量等于 worker 数的重排缓冲，按 `seq` 顺序交给 `fold`；
- `结果 = f(输入, 源元数据, Flow, J, 相位模型, 后端)`：线程数、设备数、调度顺序不在其中，
  `--threads 1` 与 `--threads N` 逐位一致。

这套模型取代 dspsr 的「克隆 Source + `InputBufferingShare` + `UnloaderShare` + `OperationThread`」。

### 6.3 线程与设备

| 配置 | worker | 折叠位置 |
|---|---|---|
| `--threads N` | N 个主机线程 | 主线程，单一累加器 |
| `--cuda 0` | 设备 0 上的若干 stream | 该设备一条专用有序 stream；子积分结束时 D2H profile/hits |
| `--cuda 0,1` | 每设备若干 stream，作业按 `seq` 轮转分片 | 每设备一个累加器，子积分结束时按设备序合并 |
| `--cuda 0,0,1,1` | 设备 0/1 各 2 条 stream | 同上 |
| `--threads 4 --cuda 0` | 4 主机线程 + GPU stream（与 dspsr 的 `nthread + ndevice` 语义一致） | 设备结果 D2H 后交给主线程的同一累加器 |
| `--cpu 0-3` | CPU 亲和性 | 同 |

- **确定性**：单设备或纯 CPU 时与 worker 数无关；多设备时结果与设备数固定时逐位可重复，
  1 台与 2 台在浮点末位可能有差异（求和顺序不同）。
- **`--asynch-fold`**（dspsr 兼容）：折叠在该设备的专用有序 stream 上异步进行，GPU 可以继续处理后续作业；
  关闭时每个作业结束时先同步再折叠。
- **线程嵌套**：节点内部默认单线程，避免 `N × OpenMP` 超订；需要节点内并行时用 `--inner-threads M`，
  满足 `N × M ≤ 物理核数`。
- **内存预算**：`-U/--max-ram` 限制主机 RAM，`--max-device-mem` 限制每设备显存；
  规划器按「每 worker 的窗口总字节数 × worker 数」预估，缓冲区按活跃区间复用。
- **输出写入**：`Sink` 串行、单 writer；`-A` 单档案按行号顺序追加，多档案时每个子积分一个文件；
  关闭时统一写 `HISTORY` 并原子 rename。

### 6.4 窗口、重叠与有效区

- 节点只声明 `lookback / ratio / alignment / min_window`；规划器把它们合成为作业跨度 `J` 与各节点的窗口大小
  （公式见 [PROCESSING_FLOW.md §6.2](PROCESSING_FLOW.md)）。
- 运行时保证交给节点 `i` 的窗口是 `[seq·J·r_i − L_i, (seq+1)·J·r_i)`，其中只有
  `[seq·J·r_i, (seq+1)·J·r_i)` 有效；`fold` 只累加有效区，权重 0 的样本不计入 `hits`。
- FFT 内部的分块重叠与跨作业的历史是同一个机制；`-overlap` 恒为开启，接受该选项只为兼容脚本。
- 流的起点：第一个作业的历史区补零并置权重 0；流结束：最后一个作业允许短窗口。

### 6.5 环形输入的专有行为

以下行为只存在于 `RingSource` 与调度器的读取路径，不进入节点：

1. **单读线程**：一个 reader 对象对应一个进程；读线程只做 `open_block`、帧对齐、拼作业窗口、入队，
   不参与 DSP。
2. **有界队列**：默认深度 4–8 个作业窗口；队列满则读线程阻塞 → 写者阻塞。`--ring-queue-depth` 可调。
3. **槽位释放**：一个环块可能被多个作业的窗口引用；所有引用的作业（含异步 kernel）完成后才 `close_block`。
4. **EOD/SIGINT**：停止入队，跑完在途作业，`fold` 输出最后一个部分积分（`-y` 或 `finish`），writer 正常关闭。
5. **丢块**：`was_dropped()` 为真时调用整条链的 `reset()`，记入指标与 `HISTORY` 的 `RING_DROPS`；
   受影响的子积分按实际 `hits` 归一化。
6. **头更新**：新 transfer 的 SOD 到达时重新读头；`Observation` 变化（freq/bw/nchan/npol/state）则重新规划，
   不变则沿用当前 `Plan`。
7. **预测器有效期**：T2PREDICT/Polyco 只在有限时间窗内有效。流式长观测必须在启动时检查覆盖范围；
   `--ring-transfers all` 跨窗口时：若有 `-w` 预测器列表则按时间选择下一段，否则在窗口结束前写部分积分并报
   `OutOfRange`（或 `--allow-extrapolate` 显式外推，日志/HISTORY 标记）。禁止静默外推。

---

## 7. 计算后端与算法

### 7.1 后端接口与插件

- `BackendProvider` 是计算后端的唯一扩展点；CPU/CUDA 各实现一个。
- 扩展边界：新增后端、算法、操作都**不需要改核心**——provider 以 `(kind, algorithm)` 工厂创建实现，
  新节点种类只是往 `NodeRegistry` 多注册一项。
- 编译期注册：
  ```cpp
  void register_builtin_backends(BackendRegistry& reg) {
    register_cpu_backend(reg);
  #ifdef PHASOTRON_WITH_CUDA
    register_cuda_backend(reg);
  #endif
  }
  ```
- 动态插件（Phase 4）：
  - `PHASOTRON_BACKEND_PLUGIN_ABI_VERSION = 1`；
  - `dlopen` 加载，导出 `phasotron_backend_plugin_v1*`（name、available、create_context、
    create_engine、destroy）；
  - 所有句柄为 opaque `void*`；不跨 ABI 传 C++ 类型/STL 容器；
  - 宿主侧 `PluginEngineAdapter` 把 C vtable 的 `configure/apply/destroy` 包装成
    `NodeImpl`；数据用 POD 描述符传递：
    ```c
    typedef struct {
      void*  data;
      uint64_t bytes;
      int32_t space;      /* 0=host, 1=pinned, 2=device */
      int32_t device;
      uint32_t ndim;
      uint64_t shape[4];  /* nchan, npol, ndat, ndim */
      uint64_t stride[4];
    } phasotron_buffer_desc_v1;
    ```
  - 插件返回的 buffer 由宿主 `Buffer::wrap` 接管，释放回调走 C vtable；
  - CLI `--backend-plugin path` 或 `--compute-backend <plugin>`；
  - 插件失败只影响该后端，不崩溃主进程；版本不匹配拒绝加载。
- 公共头不含厂商 API；CUDA 实现放在 `src/backends/cuda/`，`phasotron_backend_cuda` 链接
  `CUDA::cudart`、`CUDA::cufft`。

### 7.2 相干消色散：响应、算法、施加位置

在流程模型里（[PROCESSING_FLOW.md §5.5](PROCESSING_FLOW.md)），消色散被拆成三件互相独立的事。

**A. 响应（乘什么）**——相位模型

| 名称 | 内容 | 适用 |
|---|---|---|
| `taylor` | dspsr `Dedispersion::build_compute` 的逐通道展开；默认，数值对齐旧 dspsr | 常规 |
| `exact` | 每个 FFT bin 直接由冷等离子体色散关系计算相位；分数带宽大时更准 | 宽带/高 DM |

**B. 算法（独立的 `convolve` 怎么算）**

| 名称 | 原理 | 优点 | 约束 |
|---|---|---|---|
| `fft`（默认） | overlap-save：前向 FFT → 乘 `exp(iφ(ν))` → 逆 FFT → 丢弃边缘 | 快、通用、与 dspsr 一致 | 需要 nfft/overlap |
| `fir` | 采样色散冲激响应 `h(t)`，时域卷积 | 可直接验证；适合参考实现 | O(L·N) 或额外 FFT；长 DM 时 L 大 |

**C. 施加位置（在哪里乘）**——由 `Flow` 里的顺序决定，不是参数

| dspsr 写法 | Flow | 含义 |
|---|---|---|
| `-D dm` | `dedisperse(dm)` | 独立的 `convolve`，算法 A/B 二选一 |
| `-D dm -F N` | `filterbank \| dedisperse(dm)` | After（默认）：通道化后逐通道短核卷积 |
| `-D dm -F N:B` | `dedisperse(dm) \| filterbank` | Before：全带宽长核卷积 |
| `-D dm -F N:D` | `filterbank(n, dm)` | During：响应乘在滤波器组的 FFT 里，每通道若干个 bin |

- 默认：`fft` + `taylor`；`-F N:D` 即「把响应交给滤波器组」（记作 `pfb`）。
- `--dedisp-method fft|fir` 只作用于独立的 `convolve`；`--dedisp-method pfb` 必须同时有 `-F N:D`，
  否则报 `InvalidArgument`，不静默改流程。
- `-F N:D` 配 `--dedisp-method fft`：保持 `-F N:D` 的图，只是不融合，日志说明。
- `-F N`（after）与 `-F N:B`（before）仍允许 `fft`/`fir`。
- `-x` 指定 nfft；`-Z` 指定 FFT 库；`--fft-bench` 用基准表选 nfft/库。
- `-K` 是独立的非相干通道间延迟去除，不参与上述选择。
- `HISTORY` 的 `DDS_MTHD` 写 `"FFT-OLS/taylor"`、`"FIR/exact"`、`"PFB/taylor"` 等；
  `PROC_CMD` 保留完整命令行。

```cpp
struct DedispersionConfig {          // 响应参数：乘什么
  double dm = 0.0;
  double reference_freq_mhz = 0.0;
  std::string phase_model = "taylor";      // taylor | exact
};

struct ConvolveConfig {              // 节点参数：独立卷积怎么算
  Response response;                        // dedispersion * derotation * …
  std::string method = "fft";               // fft | fir
  unsigned nfft = 0;                        // 0 = auto
  Rational oversampling{1,1};
};
```

### 7.3 FFT 后端

| 名称 | 构建 | 适用 |
|---|---|---|
| `pocketfft` | 内置 | 默认 CPU；零外部依赖 |
| `fftw3f` | `PHASOTRON_WITH_FFTW3=ON` | CPU 高性能 |
| `cufft` | `PHASOTRON_WITH_CUDA=ON` | CUDA |
| future | 插件 | 其他加速卡 |

- `FftBackend` 接口：R2C/C2R、C2C、批量、原地/非原地、计划缓存；
- CPU 批处理按 `(nchan, npol)`；CUDA 用 batched cuFFT + 自定义相位 kernel；
- 归一化统一放在逆变换后，避免后端差异；
- 计划缓存键 `(nfft, batch, type, device)`，线程安全。

### 7.4 CUDA engine 设计要点

```cpp
namespace phasotron::cuda {

class Backend : public BackendProvider {
 public:
  std::string name() const override { return "cuda"; }
  bool available() const override;                  // cudaGetDeviceCount
  std::unique_ptr<ExecutionContext> create_context(const DeviceSpec&) override;
  bool has(NodeKind kind, const std::string& algorithm) const override;
  std::unique_ptr<NodeImpl> create(NodeKind kind, const std::string& algorithm,
                                   const EngineOptions&) override;
};

class ConvolveEngineImpl : public NodeImpl {        // NodeKind::Convolve, algorithm "ols"
  int device_ = 0;
  cudaStream_t stream_ = nullptr;
  DeviceBuffer phase_;          // [nchan][nfft][2]
  DeviceBuffer work_;           // input/output/scratch
  cufftHandle plan_fwd_ = 0;    // batched R2C or C2C
  cufftHandle plan_inv_ = 0;
  unsigned nfft_ = 0, batch_ = 0;
 public:
  void prepare(const ConvolveConfig&) override;
  void process(const Signal& in, Signal& out, Context&) override;
};

} // namespace phasotron::cuda
```

- `Backend`/engine 头文件只在 `src/backends/cuda/` 内部；公共头只看到 `BackendProvider`。
- 计划缓存：按 `(device, nfft, batch, type)` 复用 `cufftHandle`；同一 device 的多个 worker
  各自持有一组 plan（或共享只读 plan + 每 worker 独立 work buffer）。
- **Convolution/Dedispersion**：每个 `(ichan, ipol)` 一个 batch；前向 R2C/C2C → 相位乘 kernel
  （每 bin 线程计算 `cos/sin` 或查表）→ 逆变换；overlap 边界按 CPU 相同规则丢弃。
- **Filterbank/InverseFilterbank**：batched FFT + 通道加权/重排 kernel；带响应（融合后的
  `-F N:D`）时在前向 FFT 的频谱上直接叠乘。
- **Detection/Scrunch**：逐元素 kernel；输出 `TimeSeries` 保持相同布局（FPT/TFP）。
- **Fold**（在该设备的专用有序 stream 上执行，按 seq 等待作业事件）：每个 bin 一个累加器；用 per-block/per-channel 的私有 profile 避免全局原子冲突，
  block 结束再 reduce；`hits` 用 `atomicAdd<unsigned>`。子积分结束时 D2H 拷贝 profile/hits。
- **SK**：先 CPU 实现；CUDA 版在 Phase 3 评估。
- **错误处理**：所有 CUDA 调用检查返回值；错误信息含 kernel 名/设备号；
  `--engine_time` 记录每个 kernel 时间（会串行化 stream，仅诊断用）。
- **显存**：`--max-device-mem`；planner 预留 input/output/scratch/FFT plan；
  大 `nfft` 按通道分块生成响应，避免一次性分配。

### 7.5 回退与能力查询

```bash
psrfold --list-compute-backends
# cpu     available  nodes: unpack,convolve,filterbank,detect,fold,...
# cuda:0  available  nodes: unpack,convolve,filterbank,detect,fold
```

- 请求的操作在目标后端不存在时：
  - 默认：该 op 回退 CPU，`warn` 一次，`HISTORY` 记录；
  - `--require-backend`：`NotImplemented` 错误。
- `--compute-backend auto`：CPU 基线；有 `--cuda` 时设备优先。
- 构建时未启用 CUDA：`--cuda` 报 "Phasotron was built without CUDA"；`--list-compute-backends`
  只列 cpu。

---

## 8. 数据模型与内存

### 8.1 保留 dspsr 形状，增加内存空间

- `Observation`、`BitSeries`、`TimeSeries`、`PhaseSeries` 的字段/布局与 v1 一致；
- `TimeSeries` 的数据由 `Buffer` 支撑：

```cpp
class TimeSeries : public Observation {
 public:
  std::shared_ptr<Buffer> data;     // [nchan][npol][ndat][ndim] 或 TFP
  std::shared_ptr<Buffer> weights;  // 可选
  MemorySpace space() const;
  float* host_data();               // 仅 Host 空间；否则抛 InvalidState
  void*  device_data();             // 仅 Device 空间；否则抛 InvalidState
  void   to(MemorySpace, int device, ExecutionContext&); // 显式迁移
  Order order = Order::FPT;
};
```

- `get_datptr()` 保留为 Host 便捷接口（仅 Host 数据可调用，**不触发隐式 D2H**）；
  CUDA engine 用 `device_data()` + span；迁移只由 pipeline 的显式 `Transfer` 完成。
- `PhaseSeries::hits` 与 profile 可驻留设备；`sync_to_host()` 在写档案前调用。
- `BitSeries`/raw 数据支持 `wrap()` 外部 ring 内存，带 release 回调。

### 8.2 驻留规划

- 每个 `Operation` 声明 `preferred_space` 与 `supported_spaces`；
- `PipelinePlanner` 在相邻操作空间不一致时插入 `Transfer`；
- 目标：把连续 CUDA 操作放在一起，避免 H2D/D2H 往返；
- 统计每次 transfer 的字节数与耗时，写入 `--time` 报告；
- 流式环：优先让所有 CUDA ops 在设备环上完成，减少拷贝；CPU-only ops 只在必要时拉回。

### 8.3 对齐与所有权

- 所有 `Buffer` 64B 对齐；设备分配用 `cudaMalloc`/`cudaMallocAsync`（可选）；
- `Buffer::wrap` 不拥有内存，`release` 负责归还 ring 槽/释放暂存；
- 禁止裸指针跨 pipeline 传递；`Block`/`TimeSeries` 用 `shared_ptr` + RAII。

---

## 9. 输出：PSRFITS FOLD

沿用 [DETAILED_DESIGN.md](DETAILED_DESIGN.md) §4.8 的 HDU/列/量化设计，v2 增加：

1. **流式行写入**：`NAXIS2` 未知时 `fits_create_tbl(nrows=0)`，每个子积分完成时
   `fits_insert_rows` + 写行；writer 互斥；行号由子积分序号决定。
2. **多 worker 并发**：单文件多子积分时按 `row_index` 写；多文件时每个子积分独立 writer。
3. **设备结果**：writer 前 `PhaseSeries::sync_to_host()`；D2H 计入 `--time`。
4. **部分积分**：EOD/SIGINT/`-y` 写部分积分；`TSUBINT/OFFS_SUB` 用实际折叠时长。
5. **HISTORY 扩展**：
   - 只写 PSRFITS 标准列：`DDS_MTHD`（相干消色散方法/相位模型）、`PROC_CMD`（完整命令行，
     含 `--compute-backend`/`--dedisp-method`）、`RFI_MTHD`（SK/掩码）、`DEDISP`；
   - 后端/ring 统计（transfer、首末 `seq`、丢块数、中断、回退）写入：
     - `PROC_CMD` 末尾的注释片段（人类可读）；以及
     - 可选 sidecar `<archive>.ring.json`（机器可读，不属于 PSRFITS）；
   - **不新增非标准 HISTORY 列**，避免下游严格读取器失败。
6. **输出命名**：
   - 默认 `m<YYYY-MM-DD-HH:MM:SS>.ar`，取子积分起始 UTC；
   - 环输入使用头 `UTC_START + OBS_OFFSET + 累计样本`；
   - `-O`、`-e`、`--fname` 与 dspsr 语义一致；
   - 流式单文件 `-A` 时固定文件名；多子积分追加序号。
7. **原子性**：写 `.tmp`，关闭后 rename；中断时保留临时文件并提示。

---

## 10. 构建与打包

| 选项 | 默认 | 说明 |
|---|---|---|
| `PHASOTRON_BUILD_TESTS` | ON | Catch2/CTest |
| `PHASOTRON_ENABLE_SANITIZERS` | OFF | ASan/UBSan（CPU） |
| `PHASOTRON_WITH_OPENMP` | ON | CPU engine 内部并行 |
| `PHASOTRON_WITH_FFTW3` | OFF | CPU FFT 后端 |
| `PHASOTRON_WITH_CUDA` | OFF | CUDA 后端（自动探测 CUDAToolkit） |
| `PHASOTRON_WITH_JUE` | ON（找到时） | DADA 环形缓冲输入（`RingSource`，依赖 jue）；`JUE_ROOT` 指定源码/安装 |
| `PHASOTRON_ENABLE_BACKEND_PLUGINS` | OFF | 动态后端插件（Phase 4） |
| `PHASOTRON_INSTALL_DSPSR_ALIAS` | ON | 安装 `dspsr`→`psrfold`、`digifil`→`psrfil` 软链 |
| `BUILD_SHARED_LIBS` | OFF | 静态库默认 |

CUDA 构建约定：

- `PHASOTRON_WITH_CUDA=ON` 时 `enable_language(CUDA)`，默认 `CMAKE_CUDA_ARCHITECTURES=native`，
  可用 `PHASOTRON_CUDA_ARCH=80;90` 覆盖；
- `phasotron_backend_cuda` 使用 `CUDA::cudart`、`CUDA::cufft`；如需多文件 kernel，
  开启 `CMAKE_CUDA_SEPARABLE_COMPILATION`；
- CUDA 源文件只在 `src/backends/cuda/`；`phasotron_core/io/ops` 的设备无关代码不包含
  `cuda_runtime.h`；
- 无 CUDA 环境：`PHASOTRON_WITH_CUDA=OFF` 时完全不调用 `find_package(CUDAToolkit)`，
  构建产物与 CPU 版本一致。

依赖：

- 必选：CFITSIO、Threads；
- 内置：spdlog、PocketFFT、Catch2（后续）、nlohmann/json（SK 配置可选）；
- 可选：CUDAToolkit（cudart、cufft）、FFTW3f、OpenMP、jue（`find_package(jue)`，
  target `jue::jueclients`/`jue::juebuffer`）；
- **不再使用 CLI11 作为 psrfold 解析器**；
- 公共头零厂商依赖；CUDA target 单独安装/链接，无 CUDA 环境不受影响。

jue 集成：

```cmake
find_package(jue QUIET)
if(jue_FOUND)
  target_link_libraries(phasotron_io PRIVATE jue::jueclients)
  target_compile_definitions(phasotron_io PRIVATE PHASOTRON_HAVE_JUE=1)
endif()
```

若 jue 仅以源码存在，可用 `JUE_ROOT=/path/to/jue` + `add_subdirectory` 或 `FetchContent`
（离线构建优先 `find_package`）。

jue 与 Phasotron 同为作者项目：建议把 jue 的 **共享内存 `layout_version`** 与
`DataBlockRead/Write` 公开 API 作为双方的联合契约；Phasotron CI 固定 jue commit
（submodule/artifact），升级时先跑环集成测试再更新。两边可以协同调整接口，
不需要第三方许可隔离。

既然可以协同修改 jue，建议顺手补两个小接口（不破坏现有 API）：

1. `DataBlockRead` 的延迟连接/超时：当前构造函数内部 `connect()`（timeout=0），
   适配层只能“重试构造”。增加 `DataBlockRead(NoConnect)` + `connect(timeout)`
   或 `set_connect_timeout()`，让 `--ring-timeout` 干净落地；
2. 显式暴露 `native_space()/device()` 与“本块已消费字节数”查询，减少 Phasotron
   适配层对 jue 内部状态的推断。

这两项属于双方联合契约的一部分，优先级低于 Phase 0/1 主路径，可随集成测试一起做。

---

## 11. 测试与验证

### 11.1 CLI 兼容测试

- 对 [CLI_COMPAT.md](CLI_COMPAT.md) 中每个 `Exact` 选项构造 argv，断言解析结果；
- `-D123.4`、`-cuda 0,1`、`-threads 4`、`-skz`、`-2 0x01`、`-b -512`、`-qV`、`--`；
- 唯一前缀/歧义/缺参/未知选项的错误文本；
- `--help` 快照（分组/顺序）；
- `-Z help`、`--list-compute-backends`、`--list-algorithms`。

### 11.2 数值验证

| 对比 | 容差 |
|---|---|
| CPU vs 旧 dspsr（默认 `fft` + `taylor`） | 逐 bin 相对误差 < 1e-6 |
| CPU vs 旧 dspsr（`exact` 相位） | 不要求逐位一致；以 FIR 参考验证，差异记录在案 |
| CUDA vs CPU（同算法） | 逐 bin 相对误差 < 1e-5；hits 完全一致 |
| FFT vs FIR（同相位模型） | 相对误差 < 1e-5（参考 FIR） |
| PFB vs FFT | 相对误差 < 1e-4（通道化近似） |
| int16 输出 | dequantize 后 0.5 LSB 内 |

黄金数据：PSRFITS search、SIGPROC、DADA 文件、DADA 环（测试 writer）各至少 1 组。

### 11.3 环形缓冲集成测试

- `test_ring_source`：写者按 1/2/4/8 MiB 块写，读者帧对齐、seq 校验、EOD；
- 头更新：多 transfer，`--ring-transfers all`；
- 背压：慢消费者，写者阻塞但不丢；
- 丢块：写者 `LAGGING`，读者 `was_dropped()` 与 gap 记录；
- 中断：SIGINT 后 500 ms 内退出，输出部分积分；
- 设备环（有 CUDA）：设备 0 创建，设备 0 直接处理；主机环 + pinned 的 H2D 路径。

### 11.4 后端测试

- 无 CUDA 构建：全部 CPU 测试通过；
- CUDA 构建：`--compute-backend cuda` 跑同一组测试；`--require-backend` 覆盖每个 op；
- 能力查询/回退：构造不支持某 op 的模拟后端，验证回退与 `--require-backend`；
- 插件 ABI（Phase 4）：示例插件加载/卸载/版本不匹配。

### 11.5 性能基准

- CPU：单线程/多线程吞吐、FFT 后端对比、内存峰值；
- CUDA：单卡/多卡、H2D/D2H 占比、kernel 时间；
- 环：端到端延迟（块到达→子积分写出）、背压恢复、丢块策略；
- 与 dspsr 同机对比，记录 CPU/GPU 型号、驱动、编译选项。

---

## 12. 风险与开放问题

| 风险 | 影响 | 缓解 |
|---|---|---|
| `getopt_long_only` 细节差异（前缀、捆绑、负参数） | 脚本兼容性 | 直接依赖 getopt_long_only；用 dspsr 选项矩阵做回归；输出错误与 dspsr 对齐 |
| CUDA 数值与 CPU 不同 | 验证失败 | 统一相位/折叠用 double 累加可选；容差分级；HISTORY 记录后端 |
| jue 设备环与计算卡不匹配 | 无法零拷贝 | 启动时校验 `get_device()`；默认报错，`--allow-peer-copy` 可选 |
| jue ABI/版本 | 升级导致接口或共享内存布局不兼容 | jue 与 Phasotron 同为作者项目，接口可协同演进；冻结 `layout_version` 与公开 C++ API，Phasotron 通过 `find_package(jue)` 记录版本，CI 固定 commit |
| 实时调度/背压 | 丢数据或卡死 | 有界队列 + 单读者 + 槽位引用计数；SIGINT 路径测试 |
| 多设备折叠确定性 | 各设备分别累加后再合并 | 作业按 seq 轮转分片；每设备单一有序累加器；子积分结束时按设备序合并。设备数固定时逐位可重复 |
| PSRFITS 流式写入并发 | 文件损坏 | writer 单锁/单线程；行号预分配；原子 rename |
| 算法/后端组合爆炸 | 维护成本 | 前端/engine 分离；只注册实际支持组合；能力矩阵测试 |
| 插件 ABI 不稳定 | 第三方后端 | 版本化 C ABI，opaque 句柄，主版本不兼容即拒绝 |
| 性能回退 | 用户不接受 | CPU 基线先达标；CUDA 仅加速热点；基准门槛 |

开放问题：

1. 动态后端插件是否进入 v2.0，还是 Phase 4？（建议 Phase 4）
2. 多 GPU 流式是否在 v2.0 支持，还是先单 GPU？（建议 v2.0 单 GPU，多 GPU 离线优先）
3. `-G/--cyclic`、`--pac`、`-R` 的 v2 支持范围；
4. `--skz_config` 的 YAML/JSON 子集；
5. jue 的集成方式：独立安装 + `find_package(jue)`，还是作为 git submodule/vendored 快照？
   建议独立安装 + CI submodule 固定 commit（同作者项目，ABI 可协同冻结）；
6. `digifits`/DADA 输出是否恢复；
7. CPU 上是否用 double 累加折叠以缩小与 CUDA 的差异（会影响与 dspsr 的逐位对齐）。

---

## 13. 路线图

### Phase 0：CLI 骨架与核心（1–2 周）

- `phasotron_cli`：`getopt_long_only` 菜单、选项表、帮助分组、兼容测试；
- `core`：`Signal`/`SignalType`/`Rational`/`Buffer` **已完成**；MJD/Observation/BitSeries/TimeSeries/PhaseSeries
  待实现（已有日志/错误）；
- `compute`：MemorySpace/Buffer/ExecutionContext/Registry 接口；
- **已完成** `Node` 接口、手工搭的 `Flow` + 规划器最小集（类型检查、自动补全、窗口几何）+ 单线程 `Runtime`；
- CMake 选项：`PHASOTRON_WITH_CUDA`/`WITH_JUE` 占位；
- 验收：dspsr 常用命令行解析通过；无代码路径回归。

### Phase 1：I/O 与输出（3–4 周）

- PSRFITS/SIGPROC/DADA 文件 Reader + Unpacker；
- `RingSource`（DADA 环）：`jue::DataBlockRead` 适配，key/描述符、头解析、帧对齐、EOD/中断、元数据；
- PSRFITS FOLD writer（int16/float32、流式行、HISTORY）；
- 验收：4 种输入 → TimeSeries；环写入/读出往返；PSRFITS 可被 PSRCHIVE/Phasar 读取。

### Phase 2：DSP、折叠、CPU 并行（3–5 周）

- Convolution/Response/Dedispersion/Filterbank/InverseFilterbank/Apodization；
- Detection/FourthMoment/Scrunch/Rescale/SK；
- `fold` 节点（Fold/TimeDivide/Subint 语义）+ 作业池 + `--threads`；
- 两个前端：dspsr 选项 → `Flow` 模板、`--flow` 解析器、`--print-plan`；
- 节点注册表 + `fft`/`fir`、`exact`/`taylor`（CPU）+ 相连卷积的融合（`convolve(R1) | convolve(R2)`）；
- 验收：真实数据折叠；与旧 dspsr 逐 bin 对比；算法互相验证。

### Phase 3：CUDA 与流式（3–5 周）

- `phasotron_backend_cuda`：Unpack/Convolution/Dedispersion/Filterbank/Detection/Fold；
- cuFFT 后端、pinned/H2D 流水、`--asynch-fold`；
- 环形输入路径：`RingSource` 读线程 + 有界队列 + 设备环零拷贝；
- 验收：CUDA vs CPU 容差内；环端到端不丢数据；SIGINT 干净退出。

### Phase 4：多 GPU、插件与收尾（2–3 周）

- 多 GPU 离线/流式；`--require-backend` 全矩阵；
- 后端插件 ABI + 示例插件；
- 性能基准、文档、打包（`.deb`/`.rpm`/Homebrew 可选）；
- 验收：新后端只需新增 target/插件；dspsr 兼容矩阵全绿。

---

## 14. 附录

### 14.1 选项映射摘要

完整矩阵见 [CLI_COMPAT.md](CLI_COMPAT.md)。高频项：

| dspsr | Phasotron | 等级 |
|---|---|---|
| `-D dm` | 同 | Exact |
| `-F N[:D\|:B]` | 同 | Exact |
| `-K` | 同（仅通道间延迟） | Exact |
| `-IF N` | 同 | Exact |
| `-x nfft\|minX` | 同 | Exact |
| `-Z lib\|help` | 同 | Exact |
| `-threads N` | 同 | Exact |
| `-cuda 0,1` | 同 | Exact |
| `-cpu 0-7` | 同 | Exact |
| `-U 256\|minX2` | 同 | Exact |
| `-minram MB` | 同 | Exact |
| `-S/-T` | 文件 seek；环丢弃/限时 | Alias |
| `-seek MJD` | 文件 seek；环丢弃 | Alias |
| `-b/-c/-p/-X` | 同 | Exact |
| `-E` | `.par` 走外部 tempo2/PINT | Partial |
| `-P` | 同（Polyco/T2PREDICT） | Exact |
| `-w` | 预测器列表 | Partial |
| `-A/-nsub/-s/-turns/-L/-Lepoch/-Lmin/-y` | 同 | Exact |
| `-d/-4` | 同 | Exact |
| `-n` | 实验性 | Partial |
| `-skz*` | 同（YAML 子集） | Exact/Partial |
| `-O/-e/-fname/-no_dyn` | 同 | Exact |
| `-a` | 仅 PSRFITS | Partial |
| `-j/-J` | 报错 | RemovedError |
| `-Y` | 忽略 | AcceptedNoOp |
| `-G/-cyclic/-cyclicoversample` | 预留 | Planned |
| `-R` | RFI filter 子集 | Partial |

### 14.2 后端能力矩阵

见 §2.2；实现按 Phase 3/4 逐步补齐，未实现项默认 CPU 回退。

### 14.3 `RingSource` ↔ jue API

| Phasotron | jue API |
|---|---|
| 打开 key | `DataBlockRead(key)` / `connect()` |
| 等待 SOD | `lock()` |
| 读头 | `read_header()` |
| 拿数据块 | `open_block()` + `get_buf_bytes()` |
| 元数据 | `get_block_meta(seq,user0,user1,flags)` |
| 归还槽位 | `close_block(n)` |
| 中断 | `set_interrupt(&flag)` / `was_interrupted()` |
| 丢块检测 | `was_dropped()` / `lag_blocks()` |
| EOD | `open_block()==nullptr` + 非中断 |
| 设备环 | `get_device() >= 0`；`register_cuda()` 用于主机环 |
| viewer（监控） | `DataBlockView`（可选，未来 `psrringstat`） |

### 14.4 术语

| 术语 | 含义 |
|---|---|
| `Flow` | 用户声明的处理流程：节点与连线，纯数据 |
| `Plan` | 规划器编译 `Flow` 的结果：实例、窗口几何、实现绑定、子积分表 |
| 节点 / `Node` | 一步处理；分 Source / Stream / Reduce / Sink 四类 |
| 契约 / `Contract` | 节点声明的 `lookback / ratio / alignment / delay / space …` |
| 作业 / job | 源采样率下跨度 `J` 的一个窗口，并行与调度的单位 |
| 响应 / `Response` | 频域函数（`dedispersion` 等），可相乘，由 `convolve`/`filterbank` 施加 |
| 后端 / backend | 执行计算的设备/运行时（cpu、cuda、未来插件） |
| 实现 / impl | 某个节点在某个 `(algorithm, backend)` 下的具体实现 |
| 算法 / algorithm | 数值方法（fft/fir；相位模型 exact/taylor） |
| transfer | 环的一次连续数据流（SOD→EOD） |
| 驻留规划 | 规划器在图里插入 `transfer`（H2D/D2H），避免隐式拷贝 |
