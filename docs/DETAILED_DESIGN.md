# Phasotron 详细设计（v2：源码对齐）

> **定位**：本文是 [DESIGN.md](DESIGN.md) 的工程化展开，面向可以开始写代码的粒度。
> 设计输入：`../../source/dspsr`（2026-12-13 快照）与本仓库 v1 文档。
>
> **v2 更新（2026-12-13）**：本文中「无 CUDA」、PSRDADA 可选、CLI `-t/--threads` 等描述
> 已被 [DESIGN.md](DESIGN.md) v2 取代。计算后端、DADA 环形缓冲（`RingSource`）、CLI 兼容矩阵与相干消色散
> 多算法选择，以 [DESIGN.md](DESIGN.md) 与 [CLI_COMPAT.md](CLI_COMPAT.md) 为准；本文其余
> DSP/格式/折叠实现细节继续有效。凡与 dspsr 源码不一致处，以源码为准并在 §1.4 列出。
>
> **流程模型更新**：管线如何搭建、如何并行，以 [PROCESSING_FLOW.md](PROCESSING_FLOW.md) 为准
> （`Signal`/`Node`/`Flow`/`Plan`/`Runtime`；并行纯前缀 + 有序串行归约）。本文 §8 只保留数值与资源细节。
>
> 与 **Phasar** 的关系不变：Phasotron 负责「原始基带/电压 → 折叠 PSRFITS 档案」，Phasar 负责「折叠档案 → 科学产品」。
> 两者不共享二进制代码，但共享 **MJD 表示、PSRFITS 兼容约定、Polyco/T2PREDICT 文本格式**。

---

## 0. 设计摘要

```text
输入                    处理                                    输出
─────────────────────────────────────────────────────────────────────────────
PSRFITS search    ┐
SIGPROC .fil      ├─→ Reader ─→ Unpacker ─→ TimeSeries ─→ 算子链 ─→ Fold ─→ PSRFITS FOLD
DADA / UWB        │      │         │                        │        │
dummy/合成源      ┘      └─ 原始字节 + 行级 scl/offs          └─ Subint/TimeDivide
```

核心设计选择：

| 编号 | 决策 | 理由 |
|---|---|---|
| D1 | 保留 dspsr 的 **Observation / BitSeries / TimeSeries / PhaseSeries** 形状，`TimeSeries` 支持 FPT/TFP 两种视图 | 数值算子可逐行移植，降低重写引入的数值风险 |
| D2 | `MJD` 改为 **三段式** `{int_day, int_sec, frac_sec}` | 与 Phasar、PSRFITS `STT_IMJD/STT_SMJD/STT_OFFS` 对齐；避免长观测中的双精度截断 |
| D3 | I/O 分为 **Reader（字节/头） + Unpacker（位/布局） + Writer** 三层 | 格式插件不触碰核心；同一份解包代码可服务多种读取器 |
| D4 | 删除全局可变静态状态与 `Reference::To`，改用 `std::unique_ptr/shared_ptr` + 显式注入的 `FormatRegistry` | 支持库内多实例并发与单元测试 |
| D5 | PSRFITS 读写全部走 **CFITSIO C API**，不读 `psrheader.fits` 模板 | 彻底切断 PSRCHIVE；输出仍与 PSRCHIVE/Phasar 互操作 |
| D6 | FFT 后端可替换：内置 **PocketFFT**，可选 FFTW3f | 零外部必选依赖；保留性能升级路径 |
| D7 | 并行 = **并行纯前缀 + 有序串行归约**：作业窗口并行，`fold` 按 seq 累加 | 每个窗口的输出只取决于窗口内容，结果与线程数无关（取代 v1 的「子积分所有权」，见 [PROCESSING_FLOW.md](PROCESSING_FLOW.md) §7） |
| D8 | 相位预测 v1 原生支持 **Polyco** 与 **T2PREDICT 文本**；`-E par` 走外部 tempo2/PINT | 避免半成品的地心/太阳系质心改正导致相位错误 |
| D9 | 移植文件保留 **AFL-2.1** 头与许可；新代码按项目 LICENSE 发布，禁止引入 GPL/LGPL | DSPSR 保留格式与内核均为 AFL-2.1 |

---

## 1. 设计输入与改造边界

### 1.1 dspsr 源码事实（本快照实测）

| 模块 | 规模（C/C++/头文件） | 说明 |
|---|---:|---|
| `Kernel/Classes` | 约 16.6k 行 | 数据模型、File/Input/Unpacker、缓冲、位校正基础 |
| `Kernel/Formats/{fits,sigproc,dada,uwb,dummy}` | 约 5.0k 行 | 本设计保留的 5 个格式 |
| `Signal/General` | 约 27.5k 行 | FFT 卷积、PFB、检测、压缩、SK、重标度等 |
| `Signal/Pulsar` | 约 9.2k 行 | Fold、PhaseSeries、TimeDivide、Archiver、管线 |
| CUDA (`*.cu`) | 约 14.3k 行 | 不直接移植；按 v2 后端接口重写为可选 `phasotron_backend_cuda` |

关键事实（决定设计）：

1. dspsr 的输入侧是 `File → Input/IOManager → Unpacker → TimeSeries`，其中 `FITSFile` 读取头部仍调用 PSRCHIVE 的 `Pulsar::Archive::load`，但原始数据字节用 CFITSIO 直读（`fits_read_col_byt`）。
2. 输出侧 `Archiver` 依赖 `Pulsar::Archive` / `Pulsar::Integration` / `Pulsar::Profile`；输出 PSRFITS 的量化由 `ProfileColumn` 完成。
3. `Fold` 的相位推进是 **块内一阶线性近似**：以块首样本中点求相位与周期，之后每样本固定加 `phase_per_sample`。
4. `PhaseSeries::hits` 是 **`[nchan][nbin]`** 的计数数组，而不是单通道 `[nbin]`。
5. `-K` 是 **去除通道间色散延迟（非相干）**，不是相干消色散；相干消色散由 `-D` 触发（`DedispersionPipe::Config::coherent_dedispersion` 默认 true，DM=0 时关闭）。
6. `Filterbank::Config` 支持 `During/Before/After` 三种卷积时机，对应 `-F N:D`、`-F N:B`、`-F N`。
7. 输出档案的起始 MJD 会 **对齐到相位零点**；子积分 epoch 取积分中点；未命中 bin 用已命中 bin 的均值填充。
8. PSRFITS int16 量化使用 PSRCHIVE 的安全范围 `[-32751, 32750]`（bug #440），不是 `[-32768, 32767]`。

### 1.2 保留 / 重写 / 删除

| dspsr 路径 | 处置 | Phasotron 落点 |
|---|---|---|
| [Kernel/Classes/Observation.C](../../source/dspsr/Kernel/Classes/Observation.C)、`TimeSeries.C`、`BitSeries.C` | **重写基础设施，保留字段语义** | `core/` |
| [Signal/Pulsar/PhaseSeries.C](../../source/dspsr/Signal/Pulsar/PhaseSeries.C) | 重写，保留 hits/integration 语义 | `core/phase_series.*` |
| [Kernel/Classes/Unpacker.C](../../source/dspsr/Kernel/Classes/Unpacker.C)、各 `*Unpacker` | 保留解包算法，改为 Reader+Unpacker | `io/unpackers/` |
| [Kernel/Formats/fits/FITSFile.C](../../source/dspsr/Kernel/Formats/fits/FITSFile.C) | **重写**：去掉 `Pulsar::Archive::load` | `io/psrfits/` |
| [Kernel/Formats/sigproc](../../source/dspsr/Kernel/Formats/sigproc/) | 移植 C 头解析语义，去全局变量 | `io/sigproc/` |
| [Kernel/Formats/dada](../../source/dspsr/Kernel/Formats/dada/) | 保留文件型；实时 DADA 可选 | `io/dada/` |
| [Kernel/Formats/uwb](../../source/dspsr/Kernel/Formats/uwb/) | 移植 2/4/8/16-bit 变体；CUDA 由 v2 后端重写 | `io/uwb/` |
| [Signal/General/Convolution.C](../../source/dspsr/Signal/General/Convolution.C)、`Response.C`、`Filterbank*`、`InverseFilterbank*` | **原样移植 CPU 数值内核**；GPU engine 由 v2 后端实现 | `ops/` |
| [Signal/General/Dedispersion.C](../../source/dspsr/Signal/General/Dedispersion.C)、`SampleDelay.C`、`Apodization.C` | 原样移植 | `ops/` |
| [Signal/General/Detection.C](../../source/dspsr/Signal/General/Detection.C)、`FourthMoment.C` | 原样移植 | `ops/` |
| `PScrunch/TScrunch/FScrunch/FZoom/Resize/Rescale` | 原样移植 | `ops/` |
| `SpectralKurtosis/SKDetector/SKFilterbank/SKMasker/RFIFilter` | 移植 CPU 实现；CUDA 版本 Phase 3 评估；删除 YAML 依赖 | `ops/sk/` |
| [Signal/Pulsar/Fold.C](../../source/dspsr/Signal/Pulsar/Fold.C)、`TimeDivide.C`、`Subint.h` | 移植算法，替换 Predictor 与回调 | `ops/fold/` |
| [Signal/Pulsar/Archiver.C](../../source/dspsr/Signal/Pulsar/Archiver.C)、`ArchiverExtensions.C` | **重写**为 PSRFITS Writer | `io/psrfits/` |
| `Signal/Pulsar/LoadToFold1.C`、`LoadToFoldN.C`、`DedispersionPipe.C` | **重写**为显式 Pipeline | `pipeline/` |
| `PolnCalibration.C`、`DynamicFilter.C`、`More/`、`python/` | v1 删除/后移 | — |
| 其余 30+ 格式（含 GPL/LGPL 格式） | 删除或后续插件 | — |

### 1.3 与 Phasar 的接口边界

- Phasotron 只写 **PSRFITS FOLD**（`OBS_MODE=FOLD`，`DATA` 为 `[NPOL][NCHAN][NBIN]`）与 **SIGPROC filterbank**（search）。
- 不链接 Phasar；不共享 `.ar` 对象模型。互操作靠文件格式与以下共享约定：
  1. `MJD` 三段式；
  2. PSRFITS `SUBINT` 列名/类型/单位；
  3. int16 量化范围与 `DAT_SCL/DAT_OFFS` 公式；
  4. Polyco/T2PREDICT 原文透传。
- 黄金回归中，Phasotron 输出必须能被 Phasar 的 `psrinspect` / `psrstat` 与 PSRCHIVE `vap` 读取。

### 1.4 对 v1 文档的修订（源码为准）

| v1 表述 | 修正 |
|---|---|
| `-K（相干消色散）` | `-K` = 去除通道间色散延迟（`interchan_dedispersion`）；相干消色散由 `-D` + `coherent_dedispersion` 决定 |
| `PhaseSeries::hits // [nbin]` | `hits` 为 `[nchan][nbin]`，类型 `uint32_t`/`unsigned` |
| SUBINT 列 `INDEX`(J) | PSRFITS 模板列为 `INDEXVAL`(1D)，且 `INT_TYPE=TIME` 时可省略 |
| `MJD { int64 day; double sec; }` | 改为 `{int64 day; int32 sec; double frac}`，三段归一化 |
| PSRFITS `DATA` 单位直接为 Jy | 写 `TUNIT='Jy'`，但数值是未定标计数；`SCALE=FluxDen` 仅表示流量密度约定 |
| `-E` 直接由 `.par` 生成预测器 | v1 只原生支持 Polyco/T2PREDICT；`.par` 通过外部 `tempo2`/`PINT` 生成后传入 |
| `Archiver` 直接保存累加和 | 输出前按 `hits` 归一化为每 bin 均值；空 bin 用均值填充 |
| `Filterbank` 的卷积时机 | 明确 `-F N:D` = during、`-F N:B` = before、`-F N` = after |
| `UWB` 为带头的通用格式 | UWB 是 machine-id 驱动的原始 16-bit offset-binary 格式；2/4/8-bit 为独立 unpacker |

---

## 2. 总体架构

### 2.1 分层 DAG（链接期强制）

```text
L4  apps/            psrfold, psrfil
        │
L3  pipeline/        BlockPipeline, SubintScheduler, WriterQueue, 资源预算
        │
L2  ops/             Convolution, Filterbank, InverseFilterbank, Dedispersion,
        │            SampleDelay, Detection, FourthMoment, Scrunch, Rescale, SK
        │
L2  predict/         PolycoPredictor, Chebyshev2DPredictor, PhasePredictor
        │
L1  io/              FormatRegistry, Reader, Unpacker, Writer,
        │            PSRFITS/SIGPROC/DADA/UWB/dummy
        │
L0  core/            MJD, Observation, BitSeries, TimeSeries, PhaseSeries,
                     Error, Log, AlignedBuffer
```

| Target | 公开依赖 | 私有依赖 | 职责 |
|---|---|---|---|
| `phasotron_core` | C++17 STL | spdlog（仅 `.cpp`） | 数据模型、MJD、错误、日志门面、连续内存 |
| `phasotron_predict` | core | 无 | 相位预测接口与 Polyco/T2PREDICT |
| `phasotron_compute` | core | 无 | MemorySpace/Buffer/ExecutionContext/Stream（v2） |
| `phasotron_io` | core, compute | CFITSIO、jue（可选） | 格式探测、Reader/Unpacker/Writer、环形缓冲适配（v2） |
| `phasotron_ops` | core, predict, compute | PocketFFT（内置）/ FFTW3f（可选）、OpenMP（可选） | DSP 前端、engine 接口、后端/算法注册表（v2） |
| `phasotron_backend_cpu` | ops | OpenMP（可选） | CPU engine（v2） |
| `phasotron_backend_cuda` | ops | CUDAToolkit/cuFFT（可选） | CUDA engine（v2） |
| `phasotron_pipeline` | io, ops, predict, backend_cpu, [backend_cuda] | Threads | Flow 前端、Planner、Runtime（作业池、有序归约） |
| `phasotron_cli` | core | getopt（系统） | `getopt_long_only` 兼容菜单（v2） |
| `psrfold` / `psrfil` | pipeline, cli | — | 命令行 |

依赖方向只能向下；`core` 不包含 `fitsio.h`，`io` 不包含 PSRCHIVE 头。

### 2.2 目录布局

```text
phasotron/
├── CMakeLists.txt
├── CMakePresets.json
├── VERSION
├── cmake/
│   ├── CompilerOptions.cmake
│   ├── Dependencies.cmake
│   ├── FindCFITSIO.cmake
│   ├── phasotronConfig.cmake.in
│   └── phasotron.pc.in
├── third_party/                 # 内置：spdlog, pocketfft, catch2, nlohmann_json
├── include/phasotron/
│   ├── core/                    # mjd.hpp observation.hpp bit_series.hpp time_series.hpp
│   │                            # phase_series.hpp signal.hpp error.hpp log.hpp aligned_buffer.hpp
│   ├── compute/                 # buffer.hpp memory_space.hpp execution_context.hpp
│   │                            # backend_registry.hpp algorithm.hpp（v2）
│   ├── predict/                 # predictor.hpp polyco.hpp chebyshev.hpp
│   ├── io/                      # format.hpp reader.hpp unpacker.hpp writer.hpp
│   │                            # block_source.hpp ring_source.hpp（v2）
│   ├── ops/                     # convolution.hpp filterbank.hpp inverse_filterbank.hpp
│   │                            # dedispersion.hpp sample_delay.hpp detection.hpp scrunch.hpp
│   │                            # rescale.hpp sk.hpp apodization.hpp response.hpp engine.hpp
│   └── pipeline/                # block_pipeline.hpp subint_scheduler.hpp source.hpp
│                                # streaming_pipeline.hpp subint_router.hpp（v2）
├── src/                         # 与 include 镜像的 .cpp；格式实现放 src/io/<format>/
│   ├── backends/cpu/            # CPU engine 注册（v2）
│   ├── backends/cuda/           # CUDA engine 注册（v2，隐藏 CUDA 头）
│   └── cli/                     # getopt_long_only 菜单（v2）
├── apps/psrfold.cpp psrfil.cpp
├── tests/unit/ tests/golden/ tests/benchmarks/
└── docs/
```

命名约定：文件 `snake_case`，类型 `PascalCase`，函数 `snake_case`，成员 `snake_case_`；
命名空间 `phasotron`，内部细节 `phasotron::detail`；对外提供 `namespace pht = phasotron;`。

### 2.3 构建与依赖

| 依赖 | 必选 | 说明 |
|---|---|---|
| CMake ≥ 3.18、C++17 编译器 | 是 | GCC 9+/Clang 10+/Apple Clang |
| CFITSIO | 是 | 唯一系统级必选依赖 |
| spdlog、PocketFFT、Catch2、nlohmann_json | 内置 | `third_party/`，离线构建 |
| getopt（系统 libc） | 是 | `psrfold` CLI 兼容层；Linux/macOS |
| OpenMP | 否 | 缺失时自动单线程 |
| FFTW3f | 否 | `-DPHASOTRON_WITH_FFTW3=ON` |
| jue | 否（强烈建议） | `-DPHASOTRON_WITH_JUE=ON`；`find_package(jue)` 或 `JUE_ROOT` |
| CUDAToolkit / cuFFT | 否 | `-DPHASOTRON_WITH_CUDA=ON`，仅 `phasotron_backend_cuda` |

CMake 选项：`PHASOTRON_BUILD_TESTS`（默认 ON）、`PHASOTRON_ENABLE_SANITIZERS`、`PHASOTRON_WITH_OPENMP`、
`PHASOTRON_WITH_FFTW3`、`PHASOTRON_WITH_JUE`、`PHASOTRON_WITH_CUDA`、
`PHASOTRON_ENABLE_BACKEND_PLUGINS`、`BUILD_SHARED_LIBS`。
`cmake --preset release && cmake --build --preset release -j && ctest --preset release`。

**禁止**：PSRHOME 环境变量、Autotools、Fortran、SWIG、PGPLOT、PSRCHIVE 头/库；
**公共头文件禁止** CUDA/jue/CFITSIO 厂商头；CUDA 只在 `phasotron_backend_cuda` 内出现。

---

## 3. 核心数据模型（L0）

### 3.1 MJD：三段式高精度时刻

```cpp
namespace phasotron {

struct Mjd {
  std::int64_t  day = 0;    // 整数 MJD（UT 日）
  std::int32_t  sec = 0;    // 当日整数秒 [0, 86400)
  double  frac = 0.0;  // 秒内小数 [0, 1)

  void normalize() noexcept;                 // 处理负值/溢出，保持 sec∈[0,86400), frac∈[0,1)
  double seconds_since(const Mjd&) const noexcept;   // (this - other).in_seconds()
  Mjd    add_seconds(double) const noexcept; // this + 秒
  double in_days() const noexcept;           // 仅显示/粗计算，禁止用于折叠相位
  double in_seconds() const noexcept;
  static Mjd from_days(double);              // 已有的 double 天数：6 万天处只有约 1 µs
  static Mjd parse(const std::string&);       // "58000.123456789012"：按书写的数字读，误差不到 1 ps
  static Mjd from_datetime(const DateTime&) noexcept;
  DateTime to_datetime() const noexcept;     // 公历日期与时刻
  bool operator<(const Mjd&) const noexcept; // 容差 2e-12 s，与 PSRCHIVE 一致
  bool operator==(const Mjd&) const noexcept;
};

} // namespace phasotron
```

实现（`include/phasotron/core/time.hpp`）：三部分的加减、`add_seconds`、`in_seconds()` 的求值顺序、
比较容差都与 PSRCHIVE 的 `MJD` 类相同，所以与 dspsr 的对照里时间轴不是差异来源；`operator*` 用于取子积分中点。
`in_seconds()` 在 6 万天处只有约 1 µs 的分辨率——dspsr 默认 `-c` 折叠正是用它取 `fmod` 的，
这个误差（约 3e-4 个 bin）属于 dspsr 本身，见 §7.1。`Mjd::parse` 读命令行上的 MJD：小数部分的前 8 位用整数运算化成
整秒与微秒，其后的 10 位单独化成秒相加，误差不到 1 ps；PSRCHIVE 读字符串时把小数日的全部位数先压成一个 double，
只能到 10 ps 左右。

规则：

1. 所有时间差、子积分边界、帧起点用 `seconds_since / add_seconds` 计算。
2. 禁止把 MJD 存成单个 `double` 再参与相位计算。
3. 归一化后 `frac` 始终为非负小数；`sec == 86400` 进位到 `day+1`。
4. PSRFITS 的 `STT_IMJD`/`STT_SMJD`/`STT_OFFS` 与此结构一一对应；`OFFS_SUB` 用秒差写入。
5. 时标：v1 只做 **UTC 顶心** 处理；不实现 TT/TDB/太阳系质心改正（v1 非目标）。

### 3.2 Observation

```cpp
namespace phasotron {

namespace Signal {
  enum State {
    Nyquist,        // 实值、Nyquist 采样
    Analytic,       // 复值（I/Q）
    Intensity,      // 检测后的总强度
    PP_State, QQ_State,
    Stokes,         // Stokes I,Q,U,V
    Coherence,      // 相干场（A,B）
   FourthMoment
  };
}

namespace Convention { enum Basis { Linear, Circular }; }

struct Observation {
  // 维度
  uint64_t ndat = 0;
  unsigned nchan = 1;
  unsigned npol  = 1;
  unsigned ndim  = 1;      // Nyquist=1, Analytic=2, 检测后按极化数
  unsigned nbit  = 0;

  // 物理状态
  Signal::State state = Signal::Intensity;
  Convention::Basis basis = Convention::Linear;
  bool swap = false;       // 通道频率顺序反转
  bool dc_centred = false; // FFT 频点以 DC 为中心排列
  bool dual_sideband = false;

  // 元数据
  std::string telescope, receiver, source, identifier, mode, machine, format;
  double centre_frequency_mhz = 0.0;
  double bandwidth_mhz = 0.0;     // 允许为负（频率递减）
  double rate_hz = 0.0;
  Mjd start_time;
  double dispersion_measure = 0.0; // pc cm^-3
  double rotation_measure = 0.0;   // rad m^-2
  double scale = 1.0;

  std::vector<double> frequencies_mhz; // 每通道中心频率；空则按 centre/bandwidth 推导
  std::vector<double> deripple;        // PFB 去涟漪系数
  unsigned pfb_nchan = 0;
  bool pfb_dc_chan = true;

  unsigned get_nchan() const;
  double get_centre_frequency(unsigned ichan = 0) const;
  double get_bandwidth() const;
  bool get_detected() const;           // state ∈ {Intensity, PP, QQ, Stokes, FourthMoment}
  bool get_order_supported(...) const;
};

} // namespace phasotron
```

不变量：

- `rate_hz > 0`；`centre_frequency_mhz > 0`；`nchan,npol,ndim ≥ 1`（构造后）。
- `frequencies_mhz.size()` 要么为 0（等间隔推导），要么等于 `nchan`。
- 等间隔推导：`f_ichan = centre + (ichan - (nchan-1)/2.0) * (bandwidth/nchan)`；
  `swap=true` 时按相反顺序访问。输出 `DAT_FREQ` 永远以实际存储顺序为准。
- 单位统一：频率 MHz、带宽 MHz、采样率 Hz、时间 s、DM pc cm^-3、RM rad m^-2、数据幅度为未定标计数。

### 3.3 BitSeries 与原始布局

```cpp
namespace phasotron {

struct RowScaleOffset {
  std::vector<float> scl;  // [npol*nchan]
  std::vector<float> offs; // [npol*nchan]
  uint64_t nsamp = 0;      // 本行覆盖的样本数
};

struct RawLayout {
  enum class Packing { FPT, TFP };
  enum class BitOrder { LSB, MSB };
  enum class ByteOrder { Little, Big };
  enum class Encoding { Unsigned, Signed, OffsetBinary, Float32 };

  unsigned nbit = 0, nchan = 1, npol = 1, ndim = 1;
  Packing packing = Packing::TFP;
  BitOrder bit_order = BitOrder::LSB;
  ByteOrder byte_order = ByteOrder::Little;
  Encoding encoding = Encoding::Unsigned;
  bool apply_scale_offset = false; // PSRFITS DAT_SCL/DAT_OFFS
};

class BitSeries : public Observation {
 public:
  AlignedBuffer<uint8_t> raw;   // 连续、64B 对齐
  uint64_t nbytes = 0;
  RawLayout layout;
  std::vector<RowScaleOffset> rows;
  int64_t input_sample = 0;     // 相对数据源起点的样本偏移
  unsigned request_offset = 0;  // 解析分辨率造成的偏移
  uint64_t request_ndat = 0;    // 请求的样本数
};

} // namespace phasotron
```

设计要点：

- `BitSeries` 只描述“如何解释字节”，不做解包；`input_sample` 用于全文件 seek 与输入重叠。
- 行级 `scl/offs` 支持一个读块跨多个 PSRFITS SUBINT 行；Unpacker 按 `nsamp` 切换。
- `resolution`（每个格式一次可解出的最小样本数）由 Reader 提供，例如 PSRFITS 的 `NSBLK`、SIGPROC 的 1、UWB 的 2048。

### 3.4 TimeSeries 与内存布局

```cpp
namespace phasotron {

class TimeSeries : public Observation {
 public:
  enum class Order { FPT, TFP };

  AlignedBuffer<float> data;      // 连续、64B 对齐
  std::vector<float> weights;     // 可选；[nchan][nweight]
  uint64_t ndat_per_weight = 0;   // 每个 weight 覆盖的样本数
  uint64_t weight_idat = 0;       // 第一个 weight 对应的全局样本
  bool zeroed_data = false;       // 单样本被 RFI 置零
  Order order = Order::FPT;

  void resize(uint64_t ndat);
  void set_order(Order);
  float* get_datptr(unsigned ichan = 0, unsigned ipol = 0);
  float* get_dattfp();
  uint64_t get_nfloat_span() const;
  uint64_t get_stride() const;
  bool mixable(const Observation&, unsigned nbin, uint64_t istart = 0,
               uint64_t nfold = 0) const;
};

} // namespace phasotron
```

布局（`ndim` 个分量连续存放）：

```text
FPT:  index = ((ichan * npol + ipol) * ndat + idat) * ndim + idim
TFP:  index = ((idat * nchan + ichan) * npol + ipol) * ndim + idim
```

- 默认 `FPT`：与 dspsr 一致，折叠时对每个通道/极化连续累加。
- 检测后的数据（filterbank/Intensity）优先 `TFP`：检测、SK、PFB 访存更友好。
- `get_nfloat_span()`：FPT 下为 `ndat*ndim`；TFP 下为 `nchan*npol*ndim`。
- 两种视图共享同一块 `data`；`order` 只改变索引公式，不做转置。
- 所有权：`TimeSeries` 拥有自己的 `AlignedBuffer`；跨管线传递用 `std::unique_ptr<TimeSeries>` 或 `shared_ptr` + `span` 视图，禁止裸指针生命周期不清。

### 3.5 权重语义

时间权重用于 RFI 屏蔽，必须与折叠的命中计数一致：

- `weights` 按 `[ichan][iweight]` 存放，每个 weight 覆盖 `ndat_per_weight` 个时间样本；
- `weights[ichan][iweight] == 0` 表示该块样本在该通道全部丢弃；
- `zeroed_data == true` 表示单样本已被置零（如 SK mask），Fold 在累加时跳过零值并只对非零样本计 hit；
- 输出 `DAT_WTS[ichan]`：若 `zeroed_data`，等于该通道有效样本比例 `hits_sum/ndat_total`；否则为 1。完全无有效样本的通道必须为 0（下游 zap）。

### 3.6 PhaseSeries 与子积分

```cpp
namespace phasotron {

class PhaseSeries : public TimeSeries {
 public:
  std::vector<uint32_t> hits;       // [nchan][nbin]
  unsigned hits_nchan = 0;
  double integration_length = 0.0;  // 秒
  uint64_t ndat_total = 0;
  uint64_t ndat_expected = 0;
  double reference_phase = 0.0;
  double folding_period = 0.0;
  Mjd end_time;
  std::shared_ptr<const PhasePredictor> predictor;
  std::shared_ptr<const Parameters> ephemeris;

  unsigned get_nbin() const;
  unsigned* get_hits(unsigned ichan = 0);
  MJD get_mid_time(bool phased = true) const;
  void zero();
  void combine(const PhaseSeries&);  // 跨块/跨线程累加
};

} // namespace phasotron
```

- `nbin` 来自 `TimeSeries::ndat`；`npol`/`ndim` 与输入一致。
- `combine` 逐通道、逐 bin 相加 `data` 与 `hits`，并累加 `integration_length/ndat_total`；
  仅在 **同一子积分、同一参考相位、同一折叠周期** 下允许。
- `get_mid_time`：`start_time + integration_length/2`，再按参考相位对齐（见 §7.5）。

### 3.7 错误、日志、配置

- 错误：`phasotron::Error : std::runtime_error`，携带 `ErrorCode {InvalidArgument, OutOfRange, FileNotFound, UnsupportedFormat, IoError, FitsError, InvalidState, NumericalError, NotImplemented}`；I/O 边界统一抛/捕获。该错误系统与日志系统一并移植自 Phasar。
- 日志：`phasotron::log` 门面（spdlog 私有实现，`third_party/spdlog` 编译进 `phasotron_core`），模块名 `core/io.psrfits/io.sigproc/ops/fold/pipeline/cli`；全部写 `stderr`；`stdout` 只用于 `--json`/表格/版本。`PHASOTRON_LOG_*` 宏带 `[file:function@line]` 位置前缀，`PHASOTRON_THROW` 统一「记录一次、抛出一次」；环境变量 `PHASOTRON_LOG_LEVEL` 与 `configure_levels("module:level,...")` 支持模块级控制。
- 配置：强类型 `Config` 结构体（由 `phasotron_cli` 的 `getopt_long_only` 菜单填充），显式传入 Pipeline；禁止全局 `verbose` 静态变量。
- 线程上下文：`PipelineContext { verbosity, timers, scratch, cancel_token }`，由 Pipeline 持有并传给算子。

---

## 4. I/O 层

### 4.1 接口

```cpp
namespace phasotron::io {

struct ProbeResult { bool valid = false; int confidence = 0; std::string reason; };

struct OpenOptions {
  std::string force_format;       // --format
  bool apply_scale_offset = false; // PSRFITS: 用 DAT_SCL/OFFS 反量化
  uint64_t max_block_bytes = 0;    // 0 = 由 Source 决定
};

class Reader {
 public:
  virtual ~Reader() = default;
  virtual const Observation& info() const = 0;
  virtual uint64_t total_samples() const = 0;     // 0 = 未知
  virtual uint64_t current_sample() const = 0;
  virtual uint64_t resolution() const = 0;        // 每次读的最小样本粒度
  virtual bool seek_sample(uint64_t sample) = 0;  // 绝对样本
  virtual uint64_t read_bytes(uint8_t* dst, uint64_t nbytes) = 0;
  virtual bool eod() const = 0;
  virtual void close() = 0;
};

class Unpacker {
 public:
  virtual ~Unpacker() = default;
  virtual void configure(const Observation&, TimeSeries::Order) = 0;
  virtual void unpack(const BitSeries&, TimeSeries&) = 0;
  virtual unsigned resolution() const { return 1; }
  virtual bool supports_order(TimeSeries::Order) const = 0;
};

class Format {
 public:
  virtual ~Format() = default;
  virtual std::string_view name() const = 0;
  virtual ProbeResult probe(const std::filesystem::path&) const = 0;
  virtual std::unique_ptr<Reader> open(const std::filesystem::path&,
                                       const OpenOptions&) = 0;
  virtual std::unique_ptr<Unpacker> make_unpacker() const = 0;
};

class FormatRegistry {
 public:
  void add(std::unique_ptr<Format>);
  const Format* select(const std::filesystem::path&, const std::string& force) const;
  std::vector<std::string> names() const;
};

// apps 在 main 中显式调用；无静态构造函数副作用
void register_builtin_formats(FormatRegistry&);

} // namespace phasotron::io
```

`select` 规则：若 `force` 非空，只试该格式；否则按 `confidence` 降序，`confidence` 相同按注册顺序；
无法判定时抛 `UnsupportedFormat` 并列出各格式的 `reason`。这样避免 dspsr 中“注册顺序决定格式”的隐患。

### 4.2 文件序列与连续观测

```cpp
class FileSeries {
 public:
  void add(const std::filesystem::path&);
  void open(const OpenOptions&);
  const Observation& info() const;
  uint64_t read(BitSeries&, uint64_t max_bytes);
  bool seek(uint64_t sample);
  bool eod() const;
 private:
  std::vector<std::filesystem::path> paths;
  std::unique_ptr<Reader> active;
  size_t index = 0;
  uint64_t sample_base = 0;
};
```

连续性校验（打开下一个文件时）：`telescope/source/centre_frequency/bandwidth/nchan/npol/nbit/state/rate`
一致，且上一文件结束时刻与下一文件起始时刻之差 < 0.5 个采样；否则报错，`--force-contiguity`
可放宽为“按时间拼接并记录 gap”。多文件输入用于长观测与并行读取。

### 4.3 PSRFITS search 读取

不经过 PSRCHIVE。步骤：

1. `fits_open_file(READONLY)`；读 PRIMARY 的 `FITSTYPE`、`OBS_MODE`、`TELESCOP`、`SRC_NAME`、`RA/DEC`、
   `OBSFREQ`、`OBSBW`、`OBSNCHAN`、`STT_IMJD/STT_SMJD/STT_OFFS`、`FD_POLN`、`FD_HAND`、`FD_SANG`、`FD_XYPH`、
   `BACKEND`、`BE_PHASE`、`BE_DCC`、`BE_DELAY`、`DATE-OBS`。
2. 用 `fits_movnam_hdu(..., "SUBINT")` 定位 SUBINT；读 `NAXIS2`、`NCHAN`、`NPOL`、`NBITS`、`TBIN`、
   `NSBLK`、`SIGNINT`、`ZERO_OFF`、`NSUBOFFS`、`CHAN_BW`、`DM`、`RM`。
3. 记录列号：`DATA`、`DAT_SCL`、`DAT_OFFS`、`DAT_FREQ`、`DAT_WTS`；读 `TDIM` 校验 `(NBIN,NCHAN,NPOL)`。
4. `Reader::read_bytes` 按 SUBINT 行顺序读取原始 `DATA` 字节（`fits_read_col_byt`），
   每行的 `DAT_SCL/DAT_OFFS` 存入 `BitSeries::rows`；`nsamp = bytes*8/(nchan*npol*nbit)`。
5. `Unpacker` 按 TFP 顺序解包到 `TimeSeries` 的 FPT 或 TFP 视图：
   - 1/2/4-bit：按 `BitOrder` 取位；有 `DAT_SCL/OFFS` 时用线性 `lookup[i]=i-zero_off`，
     无 `DAT_SCL/OFFS` 且 2-bit 时保留 dspsr 的非线性 `{-2,-0.5,0.5,2}`；
   - 8/16-bit：`value = raw - zero_off`（无符号时）；`fmaf(value, scl, offs)`；
   - 32-bit：仅作为 FLOAT32 search 扩展支持；
   - 每行切换 scl/offs 的下标为 `ipol*nchan+ichan`。
6. `DAT_WTS` 全零的通道：`Observation` 记录通道权重 0；Fold 输出 `DAT_WTS=0`；不丢弃数据。
7. `seek_sample`：换算到 SUBINT 行与行内字节偏移；多行/跨行读由 `read_bytes` 循环处理。
8. 结束条件：`NAXIS2` 行耗尽或 `current_sample >= total_samples`。

实现（`src/io/psrfits_search.cpp`，`PsrfitsSearchSource : Source`）：源不解释字节，只交出 Raw 信号——
`data` 指向窗口覆盖的那段 `DATA` 字节，`RawPacking` 给出 `ZERO_OFF`、`SIGNINT`、每行的样本数与
`DAT_SCL`/`DAT_OFFS`（按 `ipol*nchan+ichan` 排列）。任意窗口一次 `fits_read_col_byt` 读出所跨的整行，
再切出窗口；`resolution` 取「一个字节边界多少个样本」（`8 / gcd(8, NCHAN·NPOL·NBITS)`），不再要求整行对齐。
`DAT_FREQ` 取第一行，通道中心频率与 `OBSFREQ` 用其平均；`DM < 0` 视为未消色散，记 0。
1/2/4-bit 字节内高位在前（与 dspsr 的 `FITSUnpacker` 一致），16-bit 按 FITS 大端。

### 4.4 SIGPROC filterbank 读取

- 解析二进制头：`HEADER_START` / 键值 / `HEADER_END`；字符串为 `int32` 长度 + 字节。
- 必要键：`telescope_id`、`machine_id`、`source_name`、`nchans`、`nbits`、`tstart`、
  `tsamp`、`fch1`、`foff`、`nifs`；可选 `src_raj/src_dej`、`refdm`、`signed`、`fchannel` 表。
- 数据布局：TFP（每样本 `nchan*npol`，`npch` 分量交错）；`nbits ∈ {1,2,4,8,16,32}`。
- `foff < 0` 表示频率递减；`frequencies_mhz` 按 `fch1 + i*foff` 生成（若存在 `fchannel` 表则用表）。
- dspsr 写出的 8/16-bit 文件对 `ipol>1` 有偏移（8-bit: `-127.5`，16-bit: `-32768`）；
  读取时按 `machine_id/nifs` 兼容处理，并在 `--format sigproc` 时显式说明。
- 8-bit 默认无符号；16-bit 默认有符号；`signed` 头可覆盖。
- 头解析器去全局变量，改为 `SigProcHeader` 值结构。

### 4.5 DADA 文件读取

- 头：固定 4096 字节 ASCII；`HDR_SIZE` 可扩展；无头时尝试同名 `.hdr` 邻接文件。
- 必需键：`HDR_VERSION`、`INSTRUMENT`、`TELESCOPE`、`SOURCE`、`FREQ`、`BW`、`NPOL`、`NBIT`、
  `NDIM`、`TSAMP`、`UTC_START`、`OBS_OFFSET`；`NCHAN` 默认 1。
- 映射：`MODE`（`PSR`/`CAL`）→ `Signal::Source`；`OBS_OFFSET` 字节数 → 起始时间偏移；
  `RESOLUTION` → 读块粒度；`PICOSECONDS` → 亚秒偏移；`BINARY_FORMAT` → 位/字节序。
- **DADA 环形缓冲区**：实现 `RingSource`（`Source`，`sequential_only`），直接使用 `jue::DataBlockRead`，
  不再依赖 PSRDADA `dada_hdu_t`。消费 `DataBlockRead::open_block()/get_buf_bytes()/close_block()`，
  解析头环、随块元数据 `seq/user0/user1/flags`，处理帧对齐、EOD、中断、`was_dropped()`；
  主机环可选 `register_cuda()` 固定内存，设备环可零拷贝。详见
  [DESIGN.md](DESIGN.md) §5.2。
- 环形缓冲不可 seek：`-S/-T/--seek` 退化为丢弃/限时；单进程单 reader + 内部 dispatcher；
  多进程会各自消费整条流，不是负载均衡。
- v1 不写 DADA。

实现（`include/phasotron/io/dada_file.hpp`，`DadaFileSource : Source`；`open_file_source(path)` 依次试探 PSRFITS search 与 DADA）：

- 头由 `src/internal/ascii_header.hpp` 的 `AsciiHeader` 读：一次 4096 字节，`HDR_SIZE` 更大时接着读。`HDR_VERSION` 与
  `INSTRUMENT` 都有值才算 DADA 文件，dspsr 的 `DADAHeader::valid` 也这样判。这个读取器将与 `RingSource` 共用。
- 必需键同 dspsr 的 `ASCIIObservation`：`TELESCOPE SOURCE FREQ BW NPOL NBIT TSAMP UTC_START OBS_OFFSET`；`NDIM` 不是必需的，
  缺省为 1，`NCHAN` 缺省为 1。`TSAMP` 的单位是 µs。`UTC_START` 是 `YYYY-MM-DD-HH:MM:SS`，或 `TBD`：那时起始时刻留在 MJD 0。
  起始时刻是 `UTC_START`，加 `PICOSECONDS`，加 `OBS_OFFSET` 的字节所含的样本数。dspsr 只认 `PICOSECONDS`，DADA 的惯例却把
  这个键拼作 `PICSECONDS`；两种都读，前者优先。
- `NDIM` 为 1 是 Nyquist 信号，为 2 是 Analytic 信号；`STATE` 可以把它改写成检测后的形态（Intensity、PPQQ、PP、QQ、Stokes）。
- 原始值以 `RawPacking` 交给 `unpack`：TFP 顺序，`levels` 给出每个原始值的 float，算法同 dspsr 的
  `BitTable::generate_unique_values`：电平等间距、以 0 为中心，按最优阈值下应有的噪声方差归一。头里没有 `BINARY_*` 键时按
  二进制补码读，dspsr 的通用解包器也是；给了 `BINARY_ENCODING` 就照它。4-bit 时一个字节两个值，前一个在高半字节。
- 现支持 4-bit 与 8-bit 的 Nyquist、Analytic、Intensity、PPQQ、PP、QQ、Stokes。`STATE=Coherence`（NDIM 4）、1-bit、2-bit
  （要走 `TwoBitCorrection`）、16-bit、`BINARY_PACKING Serial`、`BINARY_BIT_ORDER LSBFirst` 报 `NotImplemented`。

### 4.6 UWB 读取

- 匹配 machine：`UWB`、`Medusa`、`Apollo`；`nchan==1`、`ndim==2`、`npol∈{1,2}`、`nbit==16`。
- 16-bit offset-binary：`int16_t v = raw ^ 0x8000`（0 保持不变的特例由源实现保留）。
- 数据按 2048 样本块、FPT 顺序存储；每块内 re/im 交错；块间按极化交错。
- `UWBFloatUnpacker`、`UWBTwoBit/FourBit/EightBit` 共享 `UWBUnpacker` 的块/极化映射；
  2/4/8-bit 使用 `TwoBitTable`/`HistUnpacker` 的直方图与量化表逻辑（AFL-2.1 移植）。
- CPU 路径；CUDA 版本由 v2 `phasotron_backend_cuda` 实现。

### 4.7 dummy 与合成源

- `dummy` 格式：无文件内容或固定模式，按 CLI 生成 `ImpulseTrain`、`PureTones`、`Superposition`；
  用于无数据单元测试与 CI。
- 新增 **合成 PSRFITS 生成器**（测试专用）：生成 search 模式小文件，覆盖 1/2/4/8/16-bit、
  正/负带宽、多行、`DAT_SCL/OFFS`、`DAT_WTS=0`，供 Reader/Unpacker 往返测试。
- 不把测试生成器编译进发布库（`tests/` 或 `PHASOTRON_BUILD_TESTS` 内）。

### 4.8 PSRFITS FOLD 写出（核心交付）

直接使用 CFITSIO `fits_create_file` + `fits_create_tbl`，**不读模板**。HDU 结构：

#### PRIMARY

| 键 | 类型 | 值/说明 |
|---|---|---|
| `SIMPLE/BITPIX/NAXIS/EXTEND` | — | 标准 FITS |
| `HDRVER` | A | `7.1` |
| `FITSTYPE` | A | `PSRFITS` |
| `OBS_MODE` | A | `FOLD` |
| `DATE` / `DATE-OBS` | A | UTC，`YYYY-MM-DDThh:mm:ss` |
| `TELESCOP`、`OBSERVER`、`PROJID`、`SRC_NAME` | A | 观测元数据 |
| `RA`、`DEC` | A | `hh:mm:ss.sss` / `±dd:mm:ss.sss`（J2000） |
| `OBSFREQ`、`OBSBW`、`OBSNCHAN` | D/D/J | 中心频率、带宽、原始通道数 |
| `NPOL`、`NBIN`、`TBIN` | J/J/D | 输出维度与 bin 宽 |
| `STT_IMJD`、`STT_SMJD`、`STT_OFFS` | J/J/D | 观测起始（相位零点对齐后） |
| `STT_LST` | D | 起始 LST（无则 0） |
| `FD_POLN`、`FD_HAND`、`FD_SANG`、`FD_XYPH` | A/J/D/D | 接收机约定 |
| `BACKEND`、`BECONFIG`、`BE_PHASE`、`BE_DCC`、`BE_DELAY` | A/A/J/J/D | 后端信息 |
| `CAL_MODE`、`CAL_FREQ`、`CAL_DCYC`、`CAL_PHS`、`CAL_NPHS` | A/D/D/D/J | 默认 OFF/0 |

#### SUBINT（binary table，每子积分一行）

列顺序按下表；`nbin`/`nchan`/`npol` 来自 `PhaseSeries`：

| 列 | TFORM | 单位 | 说明 |
|---|---|---|---|
| `INDEXVAL` | `1D` | — | 可选；`INT_TYPE=TIME` 时可省略 |
| `TSUBINT` | `1D` | s | 子积分时长 |
| `OFFS_SUB` | `1D` | s | 子积分 epoch 相对起始 MJD 的秒差 |
| `LST_SUB` | `1D` | s | 子积分中点 LST |
| `RA_SUB`、`DEC_SUB` | `1D` | deg | 中点坐标（J2000） |
| `GLON_SUB`、`GLAT_SUB` | `1D` | deg | 银道坐标（可选） |
| `FD_ANG`、`POS_ANG`、`PAR_ANG` | `1E` | deg | 馈源/位置/视差角（可选） |
| `TEL_AZ`、`TEL_ZEN` | `1E` | deg | 望远镜方位/天顶角（可选） |
| `AUX_DM`、`AUX_RM` | `1D` | — | 附加 DM/RM（可选） |
| `PERIOD` | `1D` | s | 无预测器时写折叠周期 |
| `DAT_FREQ` | `nchan D` | MHz | 每通道中心频率 |
| `DAT_WTS` | `nchan E` | — | 通道权重；0 表示 zap |
| `DAT_OFFS` | `npol*nchan E` | — | int16 时的偏移 |
| `DAT_SCL` | `npol*nchan E` | — | int16 时的缩放 |
| `DATA` | `nbin*nchan*npol I` 或 `E` | Jy | int16 或 float32 |

`TDIM(DATA) = (NBIN, NCHAN, NPOL)`，Fortran 序；C 行主序下即 `[npol][nchan][nbin]`。
`INT_TYPE=TIME`、`INT_UNIT=SEC`、`EPOCHS=VALID`（或 `MIDTIME`）。
`SCALE=FluxDen`（未定标计数也如此约定）、`POL_TYPE` 由 `npol/state` 推导（如 `I`、`AABBCRCI`、`IQUV`）。

#### HISTORY（binary table，每处理步骤一行）

列：`DATE_PRO`(24A)、`PROC_CMD`(256A)、`SCALE`(8A)、`POL_TYPE`(8A)、`NSUB`(1J)、`NPOL`(1I)、
`NBIN`(1I)、`NBIN_PRD`(1I)、`TBIN`(1D)、`CTR_FREQ`(1D)、`NCHAN`(1J)、`CHAN_BW`(1D)、
`REF_FREQ`(1D)、`DM`(1D)、`RM`(1D)、`PR_CORR`/`FD_CORR`/`BE_CORR`/`RM_CORR`/`DEDISP`(1I)、
`DDS_MTHD`/`SC_MTHD`/`CAL_MTHD`/`RFI_MTHD`/`RM_MODEL`/`DM_MODEL`(32A)、`CAL_FILE`(256A)、
`AUX_RM_C`/`AUX_DM_C`(1I)。至少写第一行：`DATE_PRO`、`PROC_CMD`（完整命令行）、`DM`、`RM`、`DEDISP`。

#### PSRPARAM / POLYCO / T2PREDICT

- `PSRPARAM`：二进制表，单列 `PARAM`(128A)，逐行写 `.par` 原文（若有）。
- `POLYCO`：按模板列写 Polyco 原文/结构化列；至少保留 `PREDICT`/`COEFF` 的兼容写法。
- `T2PREDICT`：二进制表，单列 `PREDICT`(128A)，逐行写 T2PREDICT 原文。
- 预测器原文从 `PhaseSeries::predictor` 的 `raw_text()` 取得；解析器与写出器共享同一文本。

#### int16 量化

对每个 `(npol, nchan)` 的 `nbin` 个值，独立计算：

```text
the_min = 1 - 2^15 + 16 = -32751
the_max = 2^15 - 2 - 16 = 32750
min, max = 该 profile 的最小/最大值

if (max - min) > 100*FLT_MIN:
    offs = (min*the_max - max*the_min) / (the_max - the_min)
    scl  = (max - min) / (the_max - the_min)
else:
    offs = min
    scl  = 1.0

q[i] = round((value[i] - offs) / scl)
q[i] = clamp(q[i], -32768, 32767)   // 与 PSRCHIVE 一致，保留安全边界
```

写出 `DAT_OFFS/DAT_SCL`（float32，长度 `npol*nchan`），`DATA` 为 int16。
`--float32` 时删去 `DAT_SCL/DAT_OFFS` 列，`DATA` 用 `E` 直接写 float32；两种模式都必须能被 PSRCHIVE/Phasar 读取。

#### 输出前归一化与时间

- 折叠累加的是 **和**；写档案前按 bin 除以 `hits`，得到每 bin 均值。
- `hits[ibin]==0` 的 bin：先置 0，再用所有命中 bin 的均值填充（与 dspsr 一致）。
- `TSUBINT = integration_length`；`epoch = mid_time`；`OFFS_SUB = epoch - start_time`。
- 主头起始 MJD 对齐相位零点：若有预测器，`initial -= fracturns(predictor.phase(initial))*period`。
- 通道权重：`zeroed_data` 时 `hits_sum/ndat_total`，否则 1.0；完全无命中为 0。

#### 流式写与并发

- `FoldWriter::open(observation, options)` 先写 PRIMARY 与 HISTORY/PSRPARAM 占位；
- `write_subint(row_index, phase_series)` 在互斥锁内写一行；行数可在打开时预计算或后续 `fits_insert_rows`；
- 所有 worker 共享 writer；每行完整写入后才允许下一行；文件写临时名，`close()` 时 `fits_close_file` + `rename` 原子替换；
- `--single-archive` 时所有子积分写同一文件；否则按子积分文件名分开。

实现（`include/phasotron/io/psrfits_archive.hpp` 的 `PsrfitsArchiveWriter`；`write` 节点 `WriteArchive : SinkNode`
在 `src/ops/write.cpp`）与上文的差别：

- 不占位、不插行：表头在第一个子积分到来时写（`nchan`、`npol`、`nbin` 那时才定），之后每完成一个子积分追加一行，
  `NSUB` 在 `close()` 时回填。文件始终以 `<name>.tmp` 写，`close()` 时改名到位；一个子积分都没有时临时文件被删掉。
  已有的文件不覆盖，除非给了 `overwrite`。
- 写的是 `Folded` 信号：float32、FPT 的 bin 和，带 `FoldMeta`（`hits`、`start_time`、`samples`、`duration`、`epoch`、
  `archive_start`）。第一个子积分定下形状，之后形状不同的被拒绝。
- 归一化与 16-bit 量化照搬 dspsr `Archiver::set` 和 PSRCHIVE `Profile::scale` 的算式，同一份折叠结果写出逐值相同的档案：
  `hits == 0` 的 bin 取其余 bin 的均值；有非有限值时整个 profile 置 0、该通道权重 0；
  `DAT_WTS[ichan] = hits_sum(pol 0) / samples`，`samples` 是子积分里有效与否都算的样本数（dspsr 的 `ndat_total`）。
- `OFFS_SUB = epoch − archive_start`。`epoch` 是子积分有效部分的中点退到 bin 零点起点（§7.1）；
  `archive_start` 是第一个子积分的起点，用预测器折叠时退到整周（dspsr 的 `Archiver::set(Pulsar::Archive*)`）。
  不带 `-cepoch` 时与 dspsr 逐值相同到 3e-7 s；带 `-cepoch` 时 dspsr 仍按 MJD 0 的相位取整，差一个周期（§7.1）。
- 头里与 dspsr 写出的有意不同：`NBITS`、`TBIN`、`NSBLK`、`ZERO_OFF`、`NBIN_PRD` 按 FOLD 数据写
  （dspsr 把输入 SEARCH 文件的 `NBITS=8`、`TBIN`、`NSBLK`、`ZERO_OFF` 原样抄了过来，`NBIN_PRD` 写 `*`）；
  `NRCVR = npol`（dspsr 的档案里是 0）；`OBSBW` 取绝对值，方向由 `CHAN_BW` 表达；`DATE-OBS` 由起始时刻算出
  （dspsr 照抄输入的 `UNSET`）；`PROC_CMD` 记完整命令行（dspsr 写 `UNKNOWN`）；`DAT_FREQ` 原样抄输入，
  dspsr 经 float 转一次，差 6e-14 MHz；没有的量写 0，dspsr 写 `*`。
- 尚未实现：`LST_SUB`、`RA_SUB` 等可选列，`PSRPARAM`/`POLYCO`/`T2PREDICT` 扩展（polyco 折叠时 `PERIOD` 列记子积分中点处的周期），
  §9.3 的输出命名约定。

### 4.9 SIGPROC 写出（`psrfil`）

- 头：`HEADER_START`、`source_name`、`telescope_id`（按望远镜映射）、`machine_id`、
  `data_type=1`、`fch1`、`foff`、`nchans`、`nbits`、`tstart`、`tsamp`、`nifs`、`signed`、`HEADER_END`；
- 数据：TFP、8/16/32-bit；默认 8-bit 无符号、16-bit 有符号；
- 输出前按检测后的 `TimeSeries` 写；不写 fold；
- `--format sigproc` 与 `psrfil` 共享同一 writer。

### 4.10 原子性、错误恢复

- 所有输出先写 `<name>.tmp`，成功后 rename；失败保留 `.tmp` 供诊断，不覆盖已有档案。
- 读端遇到截断/损坏：抛 `OutOfRange`，报告文件、行号、字节偏移；`--ignore-truncated` 可读到 EOF。
- 不静默跳过数据；所有跳过的样本/通道计入日志与 `HISTORY`。

---

## 5. DSP 算子层

### 5.1 算子契约

```cpp
namespace phasotron::ops {

class Operation {
 public:
  virtual ~Operation() = default;
  virtual const char* name() const = 0;

  // 用输入 Observation 配置内部几何；只调用一次
  virtual void configure(const Observation&) = 0;

  // 处理一个块；可原地修改 input 并返回 input，或返回内部输出
  virtual TimeSeries* apply(TimeSeries* input) = 0;

  // 多线程/多块累加（仅 Fold 等有状态算子）
  virtual void combine(const Operation&) {}

  // 管线所需的样本粒度/重叠（见 §8.2）
  virtual uint64_t minimum_samples() const { return 0; }
  virtual uint64_t input_overlap() const { return 0; }

  // 可选：处理完所有块后的收尾
  virtual void finish() {}
};

} // namespace phasotron::ops
```

- 算子不持有全局配置；`configure` 的参数全部来自 `Observation` 与显式 `Options`。
- 输出为“内部缓冲 + 视图”时，`TimeSeries*` 的生命周期由 `Pipeline` 的 `BlockContext` 管理。
- 所有算子在 `apply` 返回前保证输出 `ndat/order` 与输入一致（维度变化算子除外，如 Filterbank/Detection）。

### 5.2 FFT 后端

```cpp
class FftBackend {
 public:
  virtual ~FftBackend() = default;
  virtual void rfft(const float* in, float* out, size_t n) = 0;
  virtual void irfft(const float* in, float* out, size_t n) = 0;
  virtual void cfft(const float* in, float* out, size_t n) = 0;  // interleaved complex
  virtual void icfft(const float* in, float* out, size_t n) = 0;
  virtual const char* name() const = 0;
};
```

- 默认 PocketFFT（header-only，BSD-3），批处理按 `nchan*npol` 循环；
- 可选 FFTW3f：`PHASOTRON_WITH_FFTW3=ON` 时用 `fftwf_plan_many_dft_r2c`，计划缓存按 `(n, batch, flags)`；
- 归一化统一放在逆变换后，避免不同后端差异；
- 输入/输出 `float` 连续、64B 对齐；复数以 `(re,im)` 交错存放。

实现（`src/internal/fft.hpp`，`src/ops/fft.cpp`）与上文的差别：

- 没有带虚函数的 `FftBackend` 类，是 `phasotron::fft` 里的四个自由函数：`real_to_complex`、`complex_to_real`、
  `complex_to_complex`、`inverse_complex_to_complex`。哪个库来算在构建期决定：默认 PocketFFT，`PHASOTRON_WITH_FFTW3=ON`
  时是 FFTW3f。所以没有虚调用，也不需要运行期切换；它是 ops 层的私有细节，不单独成一个库。
- 约定只有一套：正变换是直接求和，逆变换乘 1/n，哪个库来算都一样。复数是交错的两个 float，`in` 与 `out` 不重叠，
  不要求对齐。dspsr 的 `FTransform` 两个方向的变换都不归一。
- PocketFFT 取自上游 `cpp` 分支的 `2b80f5e8`，放在 `third_party/pocketfft/`，只被 `src/ops/fft.cpp` 包含，以
  `POCKETFFT_NO_MULTITHREADING` 编译：并行放在作业一级，不在一次变换的内部。
- FFTW3f 的 plan 按变换种类和长度缓存，加锁创建，可以在多个线程里同时执行。

### 5.3 Convolution / Response / PlasmaResponse

`Convolution` 是所有频域处理的基类，参数：

- `nfft`（前向/后向 FFT 长度）、`nstride`（相邻 FFT 的样本步进）、`impulse_pos/neg`（丢弃边缘）；
- `response`：`[npol][nchan][ndat][2]` 复数频率响应；
- `temporal_apodization`/`spectral_apodization`；
- `passband`（可选，用于定标/权重）；
- `zero_DM_output`（SK 估计用）。

算法（逐块）：

```text
for each valid block:
   保留前一块的 input_overlap 个样本，组成 [overlap + block] 输入
   对每个 (ipol, ichan):
       temporal window (if any)
       rfft/cfft length nfft
       multiply by response[ipol][ichan][...]
       spectral window (if any)
       irfft/icfft
       丢弃 impulse_pos 个前导样本 + impulse_neg 个尾部样本
       写入 output 的有效区
```

- 实值 Nyquist（`ndim=1`）用 R2C/C2R；复值 Analytic（`ndim=2`）用 C2C；
- `dc_centred` 时按 FFTW 的 DC 中心排列处理频点；
- `oversampling_factor`（`Rational`）参与 `nfft/nstride/impulse_*` 计算，遵循 dspsr 的 oversampling 约定；
- `nfft` 取满足 impulse 与 block 约束的 2 的幂（或 3/5 平滑数），由 `OptimalFFT` 选择；
- 响应归一化：逆 FFT 后除以 `nfft`；实值时乘 2 的频点处理与 dspsr 保持一致。

`Response` 提供 `operate(float* spectrum, poln, ichan)`；`PlasmaResponse` 负责按 `centre_frequency/bandwidth/Doppler_shift` 生成每通道频率网格。

实现（`include/phasotron/ops/{convolve,response}.hpp`、`src/ops/{convolve,response}.cpp`）与上文的差别：

- 几何：信号按 `nfft` 个样本切成段，段的起点在流里固定，相隔 `step = nfft − before − after`；每段留下中间的 `step` 个输出，
  前 `before` 个、后 `after` 个被段的回卷污染。输出 `j` 是 `back·step − after` 个样本之前的卷积；`after` 不超过一个 `step` 时
  `back = 1`，更长时段的起点再往前挪整数个 `step`。契约：`alignment` = step，`lookback` = back·step，`ratio` = 1，
  `delay` = (back·step − after)/rate。窗口从 step 的倍数处开始，段就落在与 dspsr 相同的地方：结果与作业跨度无关，
  也与 dspsr 逐样本相同。若按上表「lookback = nfft − step」做，每个窗口还要向前多读 step − 1 个样本，运行时没有这个机制，
  所以改为把输出延迟，代价是流的末尾有 back·step − after 个样本得不到输出。
- 权重：`Recompute`。FFT 把一段的样本混在一起，所以一个输出依赖它那一段的全部样本：段里有无效样本，或段伸到流的尽头之外，
  整块输出的权重为 0；流开头 back 个段的段首都是补出来的零，前 back·step 个输出因此无效。有效范围与 dspsr 的输出范围相同：
  从 `after` 个样本处起，到最后一个完整的段为止。
- 增益：单位。dspsr 的两个变换都不归一，它只把响应除以 √nfft，电压因此大了 √nfft 倍（实测 nfft = 256 时 16 倍，1024 时 32 倍）；
  Phasotron 的逆变换乘 1/nfft。
- `nfft`：dspsr 的 `optimal_fft_length`（`optimize_fft.c`）。先取大于 before + after 的最短 2 的幂，再逐次加倍，直到
  `n·ln n/(n − before − after)` 不再下降；`nfft` 参数可以直接指定，响应也可以只对某个长度有定义（`Response::nfft()`）。
- `Response` 说的是「每个通道、每个 FFT bin 乘什么」。`build(input, channel, nfft, values)` 把它的因子乘进 `values`；bin `k` 对应
  偏离通道中心 `k·chanwidth/nfft` MHz，从 `k = nfft/2` 起为负，即复数信号的 FFT 出来的次序（dspsr 靠 `swap_as_needed` 换成这个次序）。
  `impulse()` 给出冲激响应在中心时刻前后各伸多远（dspsr 的 impulse_neg、impulse_pos），`rewrite()` 改写元数据。
  几个响应相乘就是各自的因子相乘；`dedisperse(dm, [nfft])` 就是带一个 `Dedispersion` 的 `convolve`。
- 只收复数电压（`ndim = 2`）。Nyquist 输入（`frc1d`/`bcc1d`，每段 `2·nfft` 个实样本）、时域/频域加窗、`passband`、`zero_DM` 待实现。
- `process()` 每次调用自己开一段暂存（两个长 `nfft` 的复数数组），可以在多个线程里同时跑；核在 `contract()` 里按输入建好。

### 5.4 Filterbank

- 输入：单通道（或已通道化的多通道）基带；输出 `nchan_out` 个通道。
- 参数：`nchan_out`、`freq_res`（每通道滤波器阶数/重叠因子）、`nchan_subband`、`overlap_ratio`、`Rational rate_scale`。
- 算法：临界采样/过采样 PFB（多相滤波器组），前向 FFT 长度 `nfft = freq_res * nchan_subband`；
  输出速率 `rate_out = rate_in * freq_res / nfft`（按 dspsr 的 `get_rate_scale`）。
- 支持 `During/Before/After` 三种卷积时机：
  - `During`（`-F N:D`）：在 PFB 的频域输出上直接乘色散响应，省一次 FFT；
  - `Before`（`-F N:B`）：先 `Convolution` 再 PFB；
  - `After`（默认 `-F N`）：先 PFB 再 `Convolution`。
- 去涟漪：`deripple` 参数按通道应用；`pfb_dc_chan` 控制 DC 通道位置。
- 输出 `Observation`：`nchan/npol/ndim/rate/bandwidth/centre_frequency` 更新；`frequencies_mhz` 逐通道填。
- CPU Engine 可并行到通道；CUDA 版本由 v2 `phasotron_backend_cuda` 实现。

实现（`include/phasotron/ops/filterbank.hpp`、`src/ops/filterbank.cpp`）先做了 dspsr `-F N` 这一种：`freq_res` = 1、不带响应。

- 几何：每个输入通道分成 `nfft = n/nchan_in` 个通道，信号每 `nfft` 个样本为一块，块的起点在流里固定。一块的 FFT 给出每个通道的
  一个样本，所以 `ratio` = 1/nfft、`alignment` = nfft（窗口只能从 nfft 的倍数处开始）、`lookback` = 0，输出样本的时间戳取块的开头。
  一个输出依赖它那一块的全部样本，权重是 `Recompute`：块完整地落在流里且样本都有效才有效，流末尾不满一块的样本不出输出
  （dspsr 的流只有整块，是一样的）。
- 通道次序：FFT 的第 b 个 bin 是高于输入通道中心 b/nfft 个循环每样本的频率，从 nfft/2 起为负。输出通道 s 取第
  (s + ⌈nfft/2⌉) mod nfft 个 bin，于是通道沿频带排列，第 0 个在频带起始的边缘上；它的频率是
  `c − ⌊nfft/2⌋·w/nfft + s·w/nfft`（c、w 是输入通道的中心和带符号的宽度），nfft 为偶数时即 `c − w/2 + s·w/nfft`。
  `Observation::frequencies_mhz` 逐通道给出（第 0 个通道在边缘上，不是「均匀排列」的半个通道宽之内），`centre_frequency_mhz`
  与 `bandwidth_mhz` 不变。dspsr 的流按 bin 的次序排通道，靠 `swap`/`nsub_swap` 记着这件事，`Archiver` 写档案时才换成
  `get_unswapped_ichan` 的次序；Phasotron 直接按频率出，`DAT_FREQ` 与它的逐位相同。
- 增益：每个样本是块的 FFT 除以 √nfft。dspsr 两个变换都不归一，把响应除以 √(nsamp_fft·freq_res)，`freq_res` = 1 时就是这个。
- 窗（`taper`）：块的样本先乘窗再做 FFT，形状同 dspsr 的 `Apodization`（`Hanning` 用 double 算，`Welch`、`Bartlett` 用 float 算，
  这里照做）；`none`、`top_hat` 是不乘。dspsr 的 `Tukey` 窗要卷积的 `impulse_pos/neg` 定过渡带，随卷积的窗一起实现。
- 把响应乘在同一块 FFT 上（`-F N:D`，`filterbank(n, dm)`）：`Filterbank` 收一组 `Response`，每通道 `nfft` 个 bin，块长
  S·nfft。核对每个输出通道在它自己的频带里求值，从一条边到另一条、按频率的次序（`Channel::centred = false`），正是 dspsr
  `PlasmaResponse::build` 在输入不以 DC 为中心时的算法（`chan_cfreq = centre − bw/2 + (ichan + ½)·chanwidth`，`freq = ipt·binwidth −
  chanwidth/2`）：`dspsr -F 8:D -D 10 -dump Detection` 与这个模型逐块相同。冲激响应按输出通道的采样率算（dspsr
  `PlasmaResponse::configure` 之后的 `get_sampling_rate()`）。FFT 长度的规则是 dspsr `OptimalFFT::get_nfft` 的 `simultaneous` 情形
  （`optimal_resolution`）：代价 [c(S·R) + S·c(R)]/((R − nfilt)·S)，新长度严格更小才取，64 通道、DM 400 时 8 与 16 的代价相等、留 8。
  dspsr 的输出 m 对应 Phasotron 的第 m + back·(nfft − nfilt) 个输出。它的增益是 1/√(N·R)，这里是逆变换之后再乘 √(nfft/N)，相同。
- `Convolution` 与 `Filterbank` 共用 FFT 长度和段回退步数的规则（`src/internal/fft_length.hpp`）：单流的 `optimize_fft.c`、同时做的
  `OptimalFFT`，以及段回退几步：冲激响应前后共多少样本就回退多少步（⌈nfilt/step⌉，至少一步），段于是不晚于它对应的输入结束，
  任何输出都不需要自己之后的样本。
- 滤波器组之后再卷积（`-F N` 加 `-D`）时核的次序：一个 bin 一个通道的滤波器组，输出通道 k 的样本就是输入乘上
  e^(−2πikn/nfft) 再每 nfft 个取一个，频谱以通道频率为中心，是双带的：它的第 j 个 FFT bin 对应偏离通道中心
  j·chanwidth/nfft（从 nfft/2 起为负），`Dedispersion::build` 用的正是这个次序。这台机器上装的 dspsr 不是这样：
  `Response::swap_as_needed` 对多通道、以 DC 为中心的输入先把核转 −nfft/2，再对双带输入把每个通道的两半交换，两步互相抵消，
  核留在 `ipt·binwidth − chanwidth/2` 的次序（`dspsr -F 8 -D 10 -dump Detection` 与按这个次序卷积的模型相差 6e-5，
  与按数据次序的相差 0.2–0.3）。差别是每个通道的两半各差半个通道内的展宽，小于一个样本。
- 只收复数电压。不带响应的 `freq_res`（节点能算，但这台 dspsr 在这种配置下写进档案的通道频率与数据的位置不符，`psrfold` 不给）、
  Nyquist 输入、`passband`、`zero_DM`、`deripple` 待实现。

### 5.5 InverseFilterbank

- 输入：`nchan_in` 个通道；输出 `nchan_out`（通常 `nchan_out > nchan_in`，提高时间分辨率）。
- 逆 PFB：频域拼接 + 反向 FFT；`oversampling_factor`、`input/output_discard_pos/neg`、`pfb_all_chan`、`deripple`。
- 支持在逆 PFB 内乘 `Response`（相干消色散/去旋转/定标）；
- 输出速率与 `nchan_in/nchan_out` 满足 `input_to_output/output_to_input` 的整数约束；
- 输出 `Order` 默认 FPT；与 `Filterbank` 共用 `Convolution` 基类的响应/窗口逻辑。

### 5.6 Dedispersion / SampleDelay / Derotation

- `Dedispersion : PlasmaResponse`：`delay_time(nu) = (DM/2.41e-4) * nu^-2`（nu 为 MHz，结果秒；保留 dspsr 常量以保持数值一致）。
- 响应相位：逐通道按 dspsr `build_compute` 的表达式生成，含通道间分数样本延迟修正；不重新推导公式。
- `SampleDelay`：非相干去除通道间延迟；整数样本 `floor(delay+0.5)` 移位，残差分数延迟在相干路径由 `Dedispersion` 响应处理；检测数据路径只做整数移位并记录残余 smearing。
- `Derotation`：相位相干 Faraday 去旋转，v1 可选（`--derotate --rm`），默认关闭；依赖 `Analytic` 输入。
- `-K` 与 `-D` 的关系：`-D` 设 DM；若输入是基带且 DM≠0，`coherent_dedispersion=true`；若输入已检测，相干路径关闭；`-K` 额外插入 `SampleDelay`。

实现：`Dedispersion : Response`（`include/phasotron/ops/response.hpp`）。相位照搬 `build_compute`：`coeff·f²/(c + f)`，
`coeff = −sign·2π·(1e6·DM/2.41e-4)/c²`，`sign` 取带宽的符号，`c` 是通道中心频率，`f` 是偏离它的频率（MHz）。dspsr 先把相位舍成 float
再取 `polar`，这里全程用 double。冲激响应的长度照搬 `PlasmaResponse::smearing_samples`：最低的那个通道在半个通道宽度上的色散时延，
在中心时刻前后各算一次，加 10% 向上取整；超过 dspsr 的上限（16M 个样本按通道数均摊）时报错。输出以通道中心的到达时刻为时间轴，
通道之间的延迟没有动：`SampleDelay`（`-K`）与 `Derotation` 待实现。

### 5.7 Apodization

- 支持 `hanning`、`welch`、`bartlett`、`tukey`、`top_hat`；`temporal` 在 FFT 前，`spectral` 在乘响应后。
- 归一化保持总功率；窗长度由 `nfft/block` 决定；`analytic` 复值输入需对称窗。
- `Shape::operate` 与 dspsr 一致，避免引入额外缩放。

### 5.8 Detection / FourthMoment

- `Detection`：平方律检测/极化合成；`-d` 语义：
  - `0`：P,Q（两路正交电压的功率）；
  - `1`：PP+QQ（总强度）；
  - `2`：PP,QQ（两个 Stokes I 分量）；
  - `3`：(PP+QQ)^2（平方律平方）；
  - `4`：PP,QQ,PQ,QP（全 Stokes）。
- 输入必须是相干/未检测；输出 `state`、`npol`、`ndim` 按模式设置；非有限值置 0 并计数。
- `FourthMoment`：对检测后数据计算四阶矩，输出额外 profile；`-4` 时启用；仅用于诊断/扩展，不参与主折叠。
- 所有检测算子保留 dspsr 的平方/归一化顺序。

### 5.9 Scrunch / Rescale / FZoom / Resize

| 算子 | 行为 | 关键语义 |
|---|---|---|
| `PScrunch` | 极化压缩 | 按 `output_npol` 合成 Stokes；权重按通道合并 |
| `TScrunch` | 时间压缩 | 每 `factor` 个样本求和；`weights`/`hits` 同步压缩 |
| `FScrunch` | 频率压缩 | 相邻 `factor` 通道求和；`DAT_FREQ` 取加权中心 |
| `Rescale` | 每区间重标度 | 均值/标准差或中值/MAD；`exact`、`constant`、`decay` 参数；回调供 SK 使用 |
| `FZoom` | 频率放大 | 仅保留指定频率区间；更新 `frequencies/bandwidth` |
| `Resize` | 维度重排 | 为 SK/通道选择准备视图 |

- 压缩后的 `hits` 必须是压缩前 hits 的和；输出权重为有效样本比例。
- `Rescale` 的 offset/scale 记录写入 `HISTORY`（可选扩展）。

### 5.10 SK / RFI

保留 dspsr 的链路：

```text
SpectralKurtosis (SK estimator) → SKDetector (阈值/despeckle)
        → SKMasker (生成 mask/zeroed samples) / SKFilterbank (SK 频谱)
        → RFIFilter (在 Convolution 响应上做窄带滤波，可选)
```

- 参数：`M`（积分样本数）、`noverlap`、`std_devs`、`chan_start/end`、`detect_time/freq/time_freq`。
- `M`/`noverlap`/`std_devs` 支持向量（多尺度），但 v1 只实现单值 + 顺序执行；向量留接口。
- 输出：
  - `SpectralKurtosis` 产生每通道 SK 统计与 mask；
  - `SKMasker` 将坏样本置零（`zeroed_data=true`）或设权重 0；
  - `SKFilterbank` 可折叠输出 `.sk` 附加档案；
  - `RFIFilter` 作为 `Response` 乘子，仅在相干路径启用。
- 删除 YAML 配置依赖；配置通过 CLI/结构体传入；v2 再考虑 `--skz-config`。
- CPU 实现优先；CUDA 版本与动态后端插件在 v2 Phase 3/4 实现，接口见 [DESIGN.md](DESIGN.md) §7。

### 5.11 数值移植规则

1. 逐行保留 dspsr 的循环顺序、累加顺序、`float`/`double` 使用点；
2. 相位、时间、DM 延迟用 `double`（或 `long double` 仅在 dspsr 使用处）；
3. 数据幅度用 `float`；FFT 内部可用 `float`，响应生成用 `double` 再转 `float`；
4. `fmaf`、`polar`、`sqrt` 等特殊函数调用保持一致；
5. 每个算子移植后立即加单元测试：固定输入 → 与 dspsr 输出逐样本对比（相对误差 < 1e-6）；
6. 不在算子内部打日志热循环；统计信息在 `finish/report` 汇总。

---

## 6. 相位预测层

### 6.1 接口

```cpp
namespace phasotron {

//! 脉冲相位：整数圈 + 小数圈，小数圈不因圈数大而丢精度（与 PSRCHIVE `Pulsar::Phase` 相同）。
struct Phase { std::int64_t turns; double frac; ... };

class PhasePredictor {
 public:
  virtual ~PhasePredictor() = default;
  virtual Phase       phase(const Mjd& epoch) const = 0;           // 绝对相位（圈）
  virtual long double frequency(const Mjd& epoch) const = 0;       // 瞬时自转频率（Hz）
  virtual bool        covers(const Mjd& epoch) const = 0;          // 覆盖该时刻；不覆盖时 phase()/frequency() 抛 OutOfRange
  virtual Mjd         iphase(const Phase& p) const = 0;            // 相位 p 对应的时刻（自转单调，唯一）
  virtual std::string format() const = 0;                          // "polyco"
};

//! fold 使用的相位模型：恒定周期，或预测器。三个函数对应 dspsr 的 `Fold::get_phi`、
//! `Fold::get_pfold`、`PhaseSeries::get_mid_time(phased)`；差别见 §7.1。
class PhaseModel {
 public:
  static PhaseModel fixed_period(double seconds, Mjd epoch = Mjd(), double reference_phase = 0.0);
  static PhaseModel from_predictor(std::shared_ptr<const PhasePredictor>, double reference_phase = 0.0);
  double phi(const Mjd&) const;             // 相对 bin 0 起点的相位（圈），不折回 [0,1)
  double period(const Mjd&) const;          // 秒
  Mjd   align_to_bin_zero(const Mjd&) const;  // `time` 所在的 bin 零点起点；离下一个起点不到 1 ns 时是下一个
};

} // namespace phasotron
```

`phase()` 返回**绝对相位（turns）**，折叠时再减 `reference_phase` 并取小数；`frequency_hz()` 为瞬时自转频率。

### 6.2 Polyco（Tempo1）

解析标准 polyco 文件：

```text
PULSENAME  <name>
DATE       <date>
UTC        <utc>
TMID       <mjd>
DM         <dm>
DOCTYPE    <...>
NSPAN      <minutes>
NCOEF      <n>
REF_FREQ   <MHz>
B          <binary flag>
<coeff rows>
```

求值（与 PSRCHIVE `Util/tempo/polyco.C` 一致，已实现于 `src/predict/polyco.cpp`）：

```text
tm = (t - TMID) / 60            // 分钟
phase = REF_PHASE + sum_i c_i * tm^i + tm * REF_FREQ * 60
frequency = REF_FREQ + (1/60) * sum_{i>=1} i*c_i*tm^(i-1)
```

- 求值逐步与 PSRCHIVE 相同：`tm` 取自三段式 MJD 差的 `in_minutes()`，幂次用 long double 递推，
  每一项先舍入到 double 再按「整数圈 + 小数圈」累加进 `Phase`；用 PSRCHIVE 自带的测试 polyco 核对，
  相位小数圈 15 位、频率 12 位完全一致。
- 支持多个 polyco 块；按 `|TMID - t|` 最小选块（与 PSRCHIVE 的 `i_nearest` 相同），范围为本块
  `NSPAN` 的 ±(1 + 10%)/2；不覆盖时抛 `OutOfRange`，不外推。
- `iphase` 用牛顿迭代从参考历元出发，停机精度 0.1 ns（PSRCHIVE 相同）。
- `REF_PHASE` 为整数+小数圈数；负相位时符号只在整数部分（TEMPO 的写法）。
- 每个折叠分段在段首重新选块、重新求值；见 §7.1。

### 6.3 T2PREDICT（Tempo2 Chebyshev）

解析 `ChebyModelSet` 文本（与 Phasar `Chebyshev2DPredictor` 相同的格式）：

```text
ChebyModelSet <N> segments
ChebyModel BEGIN
  PSRNAME ...
  SITENAME ...
  TIME_RANGE <mjd_start> <mjd_end>
  FREQ_RANGE <f_start_mhz> <f_end_mhz>
  DISPERSION_CONSTANT <K>
  NCOEFF_TIME <nt>
  NCOEFF_FREQ <nf>
  COEFFS <nf 个值>          # 每个时间索引一行，可跨行
  ...
ChebyModel END
```

求值：

```text
u_t = -1 + 2*(mjd - t0)/(t1 - t0)
u_f = -1 + 2*(nu  - f0)/(f1 - f0)
phase = sum_{i,j} c[i,j] * T_i(u_t) * T_j(u_f) + K/nu^2
frequency = (2/(t1-t0)) * sum c[i,j] * T_i'(u_t) * T_j(u_f) / 86400
```

- `T_i`/`T_i'` 用前向递推；系数矩阵布局 `c[ifreq*ncoeff_time + itime]`；
- 选择覆盖时刻的 segment；频率超出 `FREQ_RANGE` 时 `covers=false`；
- 文本解析与 Phasar 对齐，便于两边互相读取；
- 超出范围时 Fold 报错，不做外推。

### 6.4 `-E` 星历策略

| 输入 | v1 行为 |
|---|---|
| `-P polyco` | 原生解析并折叠 |
| `-P t2predict` | 原生解析并折叠 |
| `-E par` | 若配置了 `tempo2`/`PINT` 可执行文件，则调用生成 T2PREDICT 临时文件后按 `-P` 处理；否则报错并提示 |
| `-E par` + 无外部工具 | 不支持；不实现半成品 TT/TDB/质心改正 |

- `-E` 与 `-P` 同时给出时以 `-P` 为准（与 dspsr 的优先级一致）；
- 生成临时文件在 `TMPDIR`，退出时删除；命令与版本写入 `HISTORY` 的 `PROC_CMD`。

### 6.5 多脉冲星

- `Config.predictors` 为向量；第 0 个为主脉冲星，`-X` 追加；
- 每个 `Fold` 持有自己的 `PhasePredictor` 与 `PhaseSeries`，输出文件名加 `_<source>` 后缀；
- 共享同一份 `TimeSeries` 输入（只读），不复制数据；
- 每个脉冲星独立子积分划分；写档案时独立 writer。

---

## 7. 折叠与子积分

### 7.1 Fold 算法

状态：`requested_nbin`、`folding_nbin`、`reference_phase`、`folding_period`（或 predictor）、
`idat_start`、`ndat_fold`、`output PhaseSeries`。

```text
Fold::apply(input):
  if folding_nbin == 0: folding_nbin = choose_nbin()
  set_limits(input)                       // 默认 idat_start=0, ndat_fold=input.ndat
  if folding_prediction:
      t0 = input.start_time + (idat_start + 0.5)/input.rate
      phi = fract(predictor.phase(t0)) - reference_phase
      pfold = 1/predictor.frequency_hz(t0)
  else:
      pfold = folding_period
      phi = fract((t0 - reference_epoch)/pfold) - reference_phase

  phase_per_sample = (1/input.rate) / pfold
  binplan[idat] = floor(fract(phi + idat*phase_per_sample) * nbin)

  for each (ichan, ipol, idat) in valid region:
      skip if weight==0 or (zeroed_data && sample==0)
      out[ichan][ipol][bin] += in[ichan][ipol][idat]
      hits[ichan][bin]++
  integration_length += n_folded / rate
  ndat_total += ndat_fold
```

关键点：

- 相位推进使用 **块首中点** 求 `phi/pfold`，块内固定 `phase_per_sample`；这是 dspsr 的行为。
- 为控制近似误差，Pipeline 将块长限制为 `phase_drift < 0.1 bin`；若用户强制大块，Fold 内部按 `M` 样本切段并在段首重算（默认 `M` 由周期与采样率推导）。
- `pfold` 与 `phase_per_sample` 用 `double`；`phi` 每样本 `phi -= floor(phi)` 防漂移。
- 权重粒度为 `ndat_per_weight`；权重 0 的样本不累加、不计 hit；`zeroed_data` 时零值样本跳过并计 `ndat_not_folded`。
- 输出 `PhaseSeries::rate = 1/(pfold/nbin)`，用于下游 bin 宽度。
- `combine()`：跨块/跨子积分累加 `data/hits/integration_length/ndat_total`；只在同一子积分内使用。

实现（`include/phasotron/ops/fold.hpp`，`Fold : ReduceNode`）与上文的差别：

- 每段样本的相位从流的起点算，不从窗口的起点算；每隔 2^k 个样本（不超过半秒的样本数）重算一次，按绝对样本序号对齐，
  所以结果与窗口、作业怎样划分无关，逐位相同。
- 相位不把两个时刻之差压成一个 double：整秒与秒的小数部分各自对周期取模。dspsr 以 MJD 0 为参考时刻时只有约 1 µs 的分辨力，
  对 1.4 ms 的脉冲星是 3e-4 周。基带数据上这 1 µs 就是一两个采样：dspsr 的 bin 边界整体偏移约一个采样，
  `tests/data/dada` 上（1 MHz，周期 2.048 ms）两边默认配置的 profile 相差 1%–8%。与 dspsr 逐值对比要以数据起点为相位零点。
- 样本中点恰好落在两个 bin 的边界上时（相差不到 1 ns 或 1e-11 周），归入相位增大方向的 bin，一圈的末尾归 bin 0。
  留给舍入去决定的话，同一样本会随窗口划分落进不同的 bin；dspsr 的归属随舍入而定。
- 累加用 float32、按流的先后顺序逐个相加；子积分完成后作为 `Folded` 信号交给下游的 `SinkNode`，没有汇时留在 `results()`。
- 子积分的 `epoch` 是其中有效样本所跨时间的中点退到 bin 零点起点（`PhaseModel::align_to_bin_zero`）。dspsr 取整段跨度的中点，
  边缘上样本无效时两者不同：档案只记有效部分的长度，取其中点，读者才能把首尾都对上。常周期折叠时 dspsr 按自 MJD 0 的秒数
  取整并把参考相位加回去（符号反了），这里按折叠所用的参考相位。中点离下一个起点不到 1 ns 或 1e-11 周时记在下一个起点上。

### 7.2 nbin 选择

- `-b N` 显式指定；
- 未指定：`sensible_nbin = floor(period / (1.2/rate))`，取小于该值的最大 2 的幂，上限 1024；
- `-b -N`：`force_sensible_nbin=true`，请求值超过 sensible 时回退到 sensible；
- `-b N` 超过 sensible 时打印警告（默认），`--quiet` 可关闭。

### 7.3 TimeDivide

```cpp
class TimeDivide {
 public:
  void set_start_time(const Mjd&);
  void set_seconds(double);
  void set_turns(double);
  void set_reference_epoch(const Mjd&);
  void set_predictor(std::shared_ptr<const PhasePredictor>);
  void set_reference_phase(double);
  void set_fractional_pulses(bool);

  void set_bounds(const Observation&); // 计算 idat_start/ndat/是否跨 division
  bool is_valid() const;
  bool in_next() const;
  bool end_reached() const;
  bool new_division() const;
  uint64_t idat_start() const;
  uint64_t ndat() const;
  uint64_t division() const;
};
```

- 秒划分：若 `division_seconds` 为整数且无 `reference_epoch`，起始时间向下取整到当日的整数倍（dspsr 行为），保证跨文件可复现；
- `-turns N`：按预测器相位划分；`N<1` 时按相位 bin 划分；
- 边界按 `rint(offset_seconds * rate)` 对齐到样本；
- `-y` 保留首尾未完成的积分；
- `-Lmin` 小于该时长的尾积分丢弃（默认 10% 的 `-L`）。

### 7.4 Subint 与 unloader

```cpp
class SubintFold {
 public:
  void set_division(const TimeDivide&);
  void set_unloader(FoldWriter*);
  void finish();                  // 输出最后一个部分积分
  void on_complete(PhaseSeries&); // 完整子积分
  void on_partial(PhaseSeries&);  // 部分子积分（-y）
};
```

- 完整子积分：交给 writer；`zero()` 后继续下一个；
- 部分子积分：仅在 `-y`/`finish` 时写出；
- 子积分跨越多个输入块时，`TimeDivide` 返回 `in_next=true`，Fold 只折叠当前 division 的样本；
- 多线程下每个子积分只属于一个 worker（见 §8.4）。

### 7.5 输出时间与相位对齐

- `PhaseSeries::end_time = start_time + ndat_total/rate`；
- `mid_time = 0.5 * (start_time + end_time)`；
- dspsr 的 `get_mid_time(phased=true)` 把中点**向下取整**到 bin 零点起点，不是四舍五入：用预测器时取 `phase.Floor() + reference_phase`
  对应的时刻，常周期时按自 MJD 0 的秒数取模。实现取有效部分的中点，并按折叠所用的参考相位取整（见 §7.1）；
- 主头 `STT_*` 是第一个子积分的起点，用预测器折叠时退到整周的时刻（dspsr 的 `Archiver::set(Pulsar::Archive*)`，见 §4.8）；
- `TSUBINT` 用实际折叠时长，不用名义 division 长度（部分积分时尤其重要）。

### 7.6 CyclicFold（可选）

- v1 不实现；保留 `Operation` 接口与 `-G/--cyclic` 解析占位；
- Phase 4 再移植 `CyclicFold`；CUDA 引擎由 v2 backend 实现；
- 与主 Fold 共享 `TimeDivide`/`PhaseSeries`。

---

## 8. 管线与并行

### 8.1 管线构建矩阵

> 下表是 dspsr 选项 → `Flow` 模板的数值视角；接线规则以 [PROCESSING_FLOW.md §5.3](PROCESSING_FLOW.md) 为准。

| 输入/选项 | 处理链 |
|---|---|
| 基带 + `-D DM`（默认） | Source → [overlap] → Convolution(Dedispersion) → [SampleDelay if -K] → Detection → Fold |
| 基带 + `-D DM` + `-F N` | Source → Filterbank → Convolution → … → Detection → Fold |
| 基带 + `-D DM` + `-F N:D` | Source → ConvolvingFilterbank（响应在 PFB 内乘）→ … → Fold |
| 基带 + `-D DM` + `-F N:B` | Source → Convolution → Filterbank → … → Fold |
| 基带 + `--IF N` | Source → InverseFilterbank（可含响应）→ Convolution → … → Fold |
| 基带 + DM=0 | Source → [Filterbank/IF] → Detection → Fold（无色散） |
| 检测输入 + `-K` | Source → SampleDelay → [SK] → [Detection] → Fold |
| 检测输入 + 无 `-K` | Source → [SK] → [Detection] → Fold |
| `-skz` | 在 Detection 前插入 SK 链；`-skz_fold` 追加一条 `.sk` 输出 |
| `-4` | Detection 后插入 FourthMoment（额外输出） |

### 8.2 块尺寸、重叠与有效区

> 几何计算以 [PROCESSING_FLOW.md §6.2](PROCESSING_FLOW.md) 为准：节点声明 `lookback / ratio / alignment`，
> 规划器合成作业跨度与各节点的窗口。下面保留块元数据的字段定义。

```cpp
struct BlockMeta {
  uint64_t start_sample;   // 相对数据源
  uint64_t ndat;           // 有效样本数（不含 overlap）
  uint64_t overlap_before; // 前置重叠样本数
  uint64_t overlap_after;  // 后置重叠样本数
};
```

- `minimum_samples = max(op.minimum_samples())`；`alignment = lcm(source.resolution(), op alignments)`；
- `overlap = max(op.input_overlap())`；
- `block_size = max(minimum_samples, alignment)` 向上取整到 alignment，再按 `--max-ram` 限制；
- Source 返回 `[start-overlap, start+ndat+overlap)`；Pipeline 标记有效区 `[start, start+ndat)`；
- 每个算子按自己的 `input_overlap` 读取前置样本，输出有效区仍为 `[start, start+ndat)`；
- Fold 只折叠有效区，避免重叠样本重复计数。

实现说明：上表的 `overlap_after` 没有实现，`overlap_before` 就是节点契约里的 `lookback`（PROCESSING_FLOW §6.2）。dspsr 的卷积输出要读到
输出之后 before 个样本；Phasotron 把输出延迟 step − after 个样本，只靠 `lookback` 就够，流的末尾因此少 step − after 个样本的输出（§5.3）。

### 8.3 单线程参考实现

```cpp
class Runtime {
 public:
  void run(const Plan&, Source&, WorkerPool&);   // 单线程：WorkerPool 只有主线程
};
```

- `run()`：按 `seq` 取作业窗口 → 快流节点按拓扑序 `process` → 结果按序交给 `fold` →
  子积分完成时 `Sink` 写出；
- 节点实例与缓冲区由各 worker 持有，`prepare` 一次；
- `SignalHandler` 设置 `cancel_token`；SIGINT 时停止读入、按 `-y` 输出已完成的子积分。

### 8.4 多线程：并行纯前缀 + 有序串行归约

> 取代 v1 的「子积分所有权」。完整推导见 [PROCESSING_FLOW.md §7](PROCESSING_FLOW.md)。

1. 规划器把时间轴切成固定跨度的作业窗口，每个窗口带上各节点的 `lookback`；
2. worker（主机线程或 GPU stream）从作业池取窗口，在各自的缓冲上跑完整条快流节点链——窗口之间互不依赖；
3. 结果进入容量等于 worker 数的重排缓冲，`fold` 在单一上下文里按 `seq` 顺序累加；
4. 子积分完成时把 `PhaseSeries` 交给串行的 `Sink`：`-A` 时行索引已知，否则每个子积分一个文件；
5. worker 数量 `--threads N`；`--cuda` 追加 GPU worker。

为什么这样能保证确定性：

- 每个窗口的输出只取决于窗口内容和它的绝对位置；
- 累加顺序固定为 `seq`，与哪个 worker 处理、何时完成无关；
- 没有跨 worker 的浮点归约（多设备折叠除外：各设备分别累加，子积分结束时按设备序合并）。

环形输入（不可 seek）同样并行：一个读线程按序提供窗口，其余机制不变。

### 8.5 资源预算与取消

- `--max-ram`（默认 256 MiB/worker）参与块大小计算：
  `bytes_per_sample = nchan*npol*ndim*sizeof(float) + weights + response/FFT scratch`；
- 若 `minimum_samples` 已超过预算，报 `InvalidArgument` 并建议提高 `--max-ram` 或降低 `-F`；
- 大 FFT 响应（`nchan*nfft*2*4`）按通道分块生成，避免一次性分配；
- 取消：`cancel_token` 由原子 bool + condition_variable 实现；worker 在块边界检查；
- 异常：worker 捕获后存入 `std::exception_ptr`，主线程 `rethrow`；writer 关闭临时文件。

### 8.6 输出归档与排序

- 单文件多子积分：writer 打开时确定 `NAXIS2`（预计算）或动态 `fits_insert_rows`；
- 多文件：每个子积分独立 writer，文件名冲突时加 `_001` 后缀；
- `--nsub N`：每 N 个子积分一个文件；
- 所有文件写完后统一写 `HISTORY`（逐子积分一行）；
- 输出目录不存在时创建；已存在同名文件时默认报错，`--overwrite` 覆盖。

---

## 9. CLI、配置、日志与错误

### 9.1 `psrfold` 选项（与 dspsr 兼容面）

> dspsr 的真实拼写、单/双横线与 `Exact/Partial/Planned` 状态见
> [CLI_COMPAT.md](CLI_COMPAT.md)；下表是分层摘要，`-B/--bandwidth` 这类写法表示
> Phasotron 同时提供短选项与长别名。

| 类别 | 选项 | 语义 |
|---|---|---|
| 通用 | `-h/--help`、`--version`、`-v/--verbose`、`--time` | 帮助/版本/详细日志/计时 |
| 输入 | `-B/--bandwidth`、`-f/--frequency`、`-k/--telescope`、`-N/--name`、`-m/--MJD`、`-C/--offset` | 覆盖头信息 |
| 输入 | `--format`、`--list-formats`、`--force-contiguity` | 强制格式/列出格式/多文件拼接 |
| 消色散 | `-D/--dm` | 色散量；基带且 DM≠0 时默认相干消色散 |
| 消色散 | `-K/--interchan` | 去除通道间色散延迟（非相干） |
| 消色散 | `-F N[:D\|:B]` | 通道化；`D`=during，`B`=before，默认 after |
| 消色散 | `--IF N` | 逆滤波器组，提高时间分辨率 |
| 消色散 | `-x/--nfft` | 覆盖 FFT 长度（`N`/`min`/`minXk`） |
| 消色散 | `--t-taper`、`--f-taper`、`--dr` | 时域/频域窗、去涟漪 |
| 折叠 | `-b/--nbin`、`-c/--period`、`--cepoch`、`-p/--phase` | bin 数/恒周期/参考历元/参考相位 |
| 折叠 | `-E/--eph`、`-P/--predictor`、`-X/--extra` | 星历/预测器/额外脉冲星 |
| 划分 | `-A/--single`、`--nsub N`、`-s/--single-pulse`、`--turns N`、`-L/--length`、`--Lepoch`、`--Lmin`、`-y/--fractional` | 子积分策略 |
| 检测 | `-d/--npol`、`-4/--fourth`、`-n/--ndim` | 输出极化/四阶矩/维度 |
| SK | `-skz`、`-skzm`、`-skzover`、`-skzs`、`-skz_start`、`-skz_end`、`-skz_no_fscr`、`-skz_no_tscr`、`-skz_no_ft`、`-skz_fold`、`--noskz_too` | SK/RFI |
| 输出 | `-O/--output`、`-e/--ext`、`--fname`、`--no_dyn`、`--float32`、`--overwrite` | 输出命名/格式 |
| 性能 | `--threads N`、`--cpu cores`、`--cuda devices`、`-U`、`-Z`、`--max-ram`、`--quiet` | 并行/内存/FFT/日志（dspsr 兼容） |
| 后端/算法 | `--compute-backend`、`--dedisp-method`、`--dedisp-phase`、`--require-backend`、`--list-compute-backends`、`--list-algorithms` | v2 扩展，见 CLI_COMPAT |

**删除/限制**：`-a` 仅接受 PSRFITS；`-j/-J` 报错；`-Y` 接受并忽略；`--skz_config` 支持文档化子集。

实现（`apps/psrfold.cpp`）：最薄的前端，只说「分通道、消色散、折叠，然后写出」，其余交给规划器，由它按输入补上缺的节点（PSRFITS search
输入会被补上 `unpack`；DADA 基带文件再补上默认形态的 `detect`）。已实现 `-b`、`-c`、`-D`、`-E`、`-F`、`-t-taper`、`-cepoch`、`-L`、`-Lepoch`、
`-Lmin`、`-o`、`-O`、`--float32`、`--print-plan`、`-v`；`-L` 默认 60 s，`-Lmin` 默认 `-L` 的十分之一，与 dspsr 相同。`-cepoch` 与
`-Lepoch` 接受 MJD（`Mjd::parse` 按书写的数字读）或 `start`（数据的起点），同 dspsr 的拼法。`-D DM` 在折叠前放一个
`dedisperse(dm=DM)`，规划器补上解包和检测；`-D 0` 什么都不放；检测后的数据没有相位可去，报错并说明 `-K` 未实现。dspsr 对
基带输入默认就做相干消色散，不带 `-D` 时报 DM unknown；Phasotron 只在给了 `-D` 时才做。`-F N` 在检测前放一个 `filterbank(n=N)`，
同 dspsr 的默认（`After`）放在消色散之后；`-F N:B` 放在消色散之前；`-F N:D` 写成 `filterbank(n, dm)`，消色散在它的 FFT 里
（三个位置是三种运算，PROCESSING_FLOW §5.5）；`-F N:R`（频率分辨率）报「未实现」；
`-t-taper NAME` 是它的 `taper`。检测后的数据没有电压可分，`-F` 报错。用 `getopt_long_only`，
`-cepoch`、`-Lepoch`、`-t-taper` 这类拼在一起的长选项照 dspsr 的拼写接受。其余选项随卷积族和 `--flow` 解析器来。

### 9.2 `psrfil`

- 输入同 `psrfold`；不折叠，输出 SIGPROC search；
- 关键选项：`-D`、`-K`、`-F N`、`-d`、`-O`、`--format`、`-t`；
- 输出 `source.fil`；支持 `-O -` 写 stdout（仅当 `--format sigproc`）。

### 9.3 输出命名

- 默认：`m<YYYY-MM-DD-HH:MM:SS>.ar`，时间取子积分起始 MJD（UTC，相位零点对齐前）；
- `-O name`：固定文件名；多子积分时附加 `_0001` 递增；
- `-e ext`：替换扩展名（默认 `.ar`）；
- `--fname <convention>`：支持 `%Y%m%d_%H%M%S`、`%s`（源名）、`%i`（序号）；v1 只实现常用两种；
- 文件已存在：默认报错；`--overwrite` 覆盖。

### 9.4 配置对象

```cpp
struct FoldConfig {
  SourceOptions source;
  DedispersionOptions dedisp;
  FoldingOptions folding;
  DivisionOptions division;
  DetectionOptions detection;
  SkOptions sk;
  OutputOptions output;
  PerformanceOptions perf;
};
```

- `phasotron_cli` 只负责解析到 `FoldConfig`；Pipeline 只读 `FoldConfig`；
- 不在库内读环境变量/配置文件；TOML/YAML 作为 v2 可选。

### 9.5 日志与错误

- 日志级别：`error/warn/info/debug/trace`；默认 `warn`，`-v` 升 `info`，`-vv` 升 `debug`；
- 模块前缀：`phasotron[io.psrfits]`；
- 每个 warning 都带文件/行/通道等上下文；
- 不把异常消息重复打印；边界捕获一次；
- `--json`（v2）输出机器可读摘要到 stdout；v1 只写 stderr。

### 9.6 退出码

| 码 | 含义 |
|---:|---|
| 0 | 成功 |
| 2 | 命令行/配置错误 |
| 3 | 输入/输出错误 |
| 4 | 数据状态/数值错误（相位越界、维度不匹配） |
| 130 | SIGINT 中断（已完成子积分已写出） |

---

## 10. 验证与测试

### 10.1 单元测试（Catch2）

| 模块 | 测试 |
|---|---|
| core | MJD 归一化/秒差/进位、Observation 频率推导、FPT/TFP 索引、AlignedBuffer 对齐 |
| io | PSRFITS 头/列解析、1/2/4/8/16-bit 解包、SIGNINT/ZERO_OFF、DAT_SCL/OFFS、DAT_WTS=0、SIGPROC 头、DADA 头、UWB offset-binary |
| predict | Polyco 求值 vs PSRCHIVE；T2PREDICT 求值 vs Phasar；越界报错 |
| ops | Convolution 脉冲响应、PFB 通道化/重构、Dedispersion 相位、Detection 各模式、Scrunch hits、Rescale、SK mask |
| fold | 相位 binplan、权重/零样本、TimeDivide 边界、hits 计数、mid-time 对齐 |
| writer | PSRFITS 往返（int16/float32）、列/TDIM、int16 量化边界、空 bin 填充、权重 |

### 10.2 黄金回归

至少 3 组真实观测：

1. PSRFITS search（FAST/Parkes/GBT）；
2. SIGPROC `.fil`；
3. DADA 或 UWB 基带。

参考命令：

```bash
dspsr -b 512 -L 10 -K -D <DM> <input>
```

对比项：

- 维度 `nsub/npol/nchan/nbin`；
- 逐 bin 相对误差 < 1e-6（float32 路径）；
- `DAT_WTS`、`DAT_FREQ`、`DAT_SCL/OFFS`、`TSUBINT/OFFS_SUB`、DM/RM、相位对齐；
- 主头 `TELESCOP/SRC_NAME/OBSFREQ/OBSBW/STT_*`；
- int16 路径在 0.5 LSB 量化极限内（用 dequantized 值比较）。

### 10.3 互操作

- PSRFITS 输出：PSRCHIVE `vap`/`psrstat`；Phasar `psrinspect`/`psrstat`；
- 预测器：`tempo2`/PINT 读 `POLYCO/T2PREDICT` 做 TOA；
- SIGPROC 输出：`sigproc`/`presto` 读取；
- 反向：Phasotron 读 Phasar/PSRCHIVE 写出的 search 文件。

### 10.4 性能基准

- 单线程：基带 → `-D` → `-F 512` → fold 的吞吐（MB/s、样本/s）；
- 多线程：1/2/4/8/16 线程的加速比与内存峰值；
- FFT 后端：PocketFFT vs FFTW3f；
- 与 dspsr 同机对比（记录 CPU 型号、编译选项、输入数据）；
- 回归门槛：不劣于 dspsr 的 1.2 倍（v1 目标，允许后续优化）。

### 10.5 CI

- Linux（GCC 12+/Clang 16+）、macOS（Apple Clang）；
- Debug/Release、ASan+UBSan、`-Wall -Wextra`；
- 单元测试 + 小黄金数据（真实大文件不入库，用下载脚本/CI artifact）；
- `clang-format`/`clang-tidy` 可选检查。

---

## 11. 风险与开放问题

| 风险 | 影响 | 缓解 |
|---|---|---|
| PSRFITS writer 与 PSRCHIVE/Phasar 不完全兼容 | 下游无法读取 | 以 PSRCHIVE 输出为黄金样本，逐 HDU/列对比；Phasar 往返 |
| 2-bit/4-bit 解包细节（SIGNINT/ZERO_OFF/非线性映射） | UWB/PSRFITS 数据错误 | 保留原 `FITSUnpacker`/`HistUnpacker` 逻辑，逐样本对比 |
| `-E par` 无内建生成 | 用户无法直接从 `.par` 折叠 | v1 明确提示；外部 tempo2/PINT；Phase 3 再评估 |
| 多线程确定性 | 结果随线程数变化 | 并行纯前缀 + 有序归约；线程数只影响速度 |
| 相位精度/长观测漂移 | 折叠轮廓模糊 | 三段式 MJD；块首重算相位；块长约束；黄金对比 |
| PFB 过采样/去涟漪差异 | 通带形状不同 | 原样移植几何与响应；对比 passband |
| UWB 头/机器识别错误 | 元数据错误 | 保留原 `UWBUnpacker` 映射；真实样本测试 |
| AFL-2.1 与 MIT 混用 | 许可不合规 | 移植文件保留 AFL-2.1 头；项目整体 AFL-2.1；不引入 GPL/LGPL |
| 性能回退 | 用户不接受 | FFTW3f 可选、OpenMP、块并行；基准门槛 |

开放问题（需 v2 决策）：

1. 是否把 `psrfil` 的 search 输出扩展为 PSRFITS search writer（`digifits`）？
2. `-E par` 是否直接集成 PINT（Python）或 tempo2 库？
3. 是否恢复 PGPLOT/More 的诊断图？
4. 极化定标（`PolnCalibration`）是否作为独立插件回归？
5. 是否支持 DADA 输出（`the_decimator`）？
6. `-w`（预测器列表文件）与 `-X` 多脉冲星的输出命名细节。

---

## 12. 分阶段实施

### Phase 0：骨架与基线（1–2 周）

交付：

- CMake 工程、四个 target、`third_party` 内置依赖；
- `core` 的 MJD/Observation/BitSeries/TimeSeries/PhaseSeries/Error/Log/AlignedBuffer；
- `FormatRegistry` 与 `dummy` 格式；
- 单元测试框架 + CI；
- 用旧 dspsr 生成 3 组黄金数据与参考档案（脚本入库，数据不入库）。

验收：`cmake --preset release && cmake --build` 通过；核心单元测试绿；默认 CPU 构建不链接 CUDA/Python/PSRCHIVE（CUDA 为可选 target）。

### Phase 1：I/O（3–4 周）

交付：

- PSRFITS search Reader + Unpacker（1/2/4/8/16-bit，DAT_SCL/OFFS，DAT_WTS）；
- SIGPROC Reader/Unpacker；
- DADA 文件 Reader；UWB Reader；
- PSRFITS FOLD Writer（int16 + float32）+ SIGPROC Writer；
- `psrinspect` 式 `--list-formats`/头信息输出。

验收：4 种格式 → TimeSeries 与旧实现逐样本一致；PSRFITS 输出可被 PSRCHIVE/Phasar 读取；往返测试通过。

### Phase 2：算子、预测器、折叠（3–5 周）

交付：

- Convolution/Response/Dedispersion/Filterbank/InverseFilterbank/Apodization；
- Detection/FourthMoment/PScrunch/TScrunch/FScrunch/Rescale/SK；
- Polyco/T2PREDICT；
- Fold/TimeDivide/Subint + 单线程 Pipeline；
- `psrfold` 核心选项。

验收：真实数据完成「相干消色散 + 通道化 + 折叠」；与旧 dspsr 输出逐 bin 对比通过。

### Phase 3：CLI、并行、验证（2–3 周）

交付：

- 完整 CLI/输出命名/日志/错误码；
- 作业池多线程实现（并行纯前缀 + 有序归约）；
- 黄金回归、互操作、性能基准；
- 文档与安装（pkg-config/CMake config）。

验收：新环境一条命令构建；`--threads N` 结果与单线程一致；通过黄金回归；默认构建无 PSRCHIVE/Python 依赖，CUDA 为可选后端。

---

## 13. 附录

### 13.1 PSRFITS 列速查

```text
PRIMARY:
  HDRVER FITSTYPE OBS_MODE DATE DATE-OBS TELESCOP OBSERVER PROJID SRC_NAME
  RA DEC OBSFREQ OBSBW OBSNCHAN NPOL NBIN TBIN STT_IMJD STT_SMJD STT_OFFS STT_LST
  FD_POLN FD_HAND FD_SANG FD_XYPH BACKEND BECONFIG BE_PHASE BE_DCC BE_DELAY
  CAL_MODE CAL_FREQ CAL_DCYC CAL_PHS CAL_NPHS

SUBINT:
  INDEXVAL(1D,opt) TSUBINT(1D) OFFS_SUB(1D) LST_SUB(1D) RA_SUB(1D) DEC_SUB(1D)
  GLON_SUB(1D) GLAT_SUB(1D) FD_ANG(1E) POS_ANG(1E) PAR_ANG(1E) TEL_AZ(1E) TEL_ZEN(1E)
  AUX_DM(1D) AUX_RM(1D) PERIOD(1D,opt) DAT_FREQ(nchan D) DAT_WTS(nchan E)
  DAT_OFFS(npol*nchan E,opt) DAT_SCL(npol*nchan E,opt) DATA(nbin*nchan*npol I/E)
  TDIM(DATA)=(NBIN,NCHAN,NPOL)

HISTORY:
  DATE_PRO PROC_CMD SCALE POL_TYPE NSUB NPOL NBIN NBIN_PRD TBIN CTR_FREQ
  NCHAN CHAN_BW REF_FREQ DM RM PR_CORR FD_CORR BE_CORR RM_CORR DEDISP
  DDS_MTHD SC_MTHD CAL_MTHD RFI_MTHD RM_MODEL AUX_RM_C DM_MODEL AUX_DM_C

PSRPARAM: PARAM(128A)
POLYCO:   DATE_PRO POLYVER NSPAN NCOEF NPBLK NSITE REF_FREQ PRED_PHS REF_MJD
          REF_PHS REF_F0 LGFITERR COEFF(15D)
T2PREDICT: PREDICT(128A)
```

### 13.2 选项对照（dspsr → phasotron）

| dspsr | phasotron | 备注 |
|---|---|---|
| `-D` | `-D/--dm` | 相干消色散（基带） |
| `-K` | `-K/--interchan` | 仅去通道间延迟 |
| `-F N` | `-F N` | after |
| `-F N:D` | `-F N:D` | during |
| `-F N:B` | `-F N:B` | before |
| `--IF N` | `--IF N` | 逆滤波器组 |
| `-b` | `-b/--nbin` | 相同 |
| `-L` | `-L/--length` | 相同 |
| `--turns` | `--turns` | 相同 |
| `-A` | `-A/--single` | 相同 |
| `--nsub` | `--nsub` | 相同 |
| `-s` | `-s/--single-pulse` | 相同 |
| `-y` | `-y/--fractional` | 相同 |
| `-d` | `-d/--npol` | 相同 |
| `-4` | `-4/--fourth` | 相同 |
| `-skz*` | `-skz*` | 相同（无 YAML） |
| `-O/-e/--fname` | 相同 | 输出命名 |
| `-a/-j/-J/-Y` | 删除 | PSRCHIVE 相关 |

### 13.3 源码映射

| Phasotron | dspsr 参考 |
|---|---|
| `core/mjd.hpp` | `MJD`（PSRCHIVE），本设计三段式 |
| `core/observation.hpp` | [Kernel/Classes/dsp/Observation.h](../../source/dspsr/Kernel/Classes/dsp/Observation.h) |
| `core/time_series.hpp` | [Kernel/Classes/dsp/TimeSeries.h](../../source/dspsr/Kernel/Classes/dsp/TimeSeries.h) |
| `core/bit_series.hpp` | [Kernel/Classes/dsp/BitSeries.h](../../source/dspsr/Kernel/Classes/dsp/BitSeries.h) |
| `core/phase_series.hpp` | [Signal/Pulsar/dsp/PhaseSeries.h](../../source/dspsr/Signal/Pulsar/dsp/PhaseSeries.h) |
| `io/psrfits/reader.cpp` | [Kernel/Formats/fits/FITSFile.C](../../source/dspsr/Kernel/Formats/fits/FITSFile.C) |
| `io/psrfits/unpacker.cpp` | [Kernel/Formats/fits/FITSUnpacker.C](../../source/dspsr/Kernel/Formats/fits/FITSUnpacker.C) |
| `io/sigproc/*` | [Kernel/Formats/sigproc](../../source/dspsr/Kernel/Formats/sigproc/) |
| `io/dada/*` | [Kernel/Classes/DADAFile.C](../../source/dspsr/Kernel/Classes/DADAFile.C)、[ASCIIObservation.C](../../source/dspsr/Kernel/Classes/ASCIIObservation.C) |
| `io/uwb/*` | [Kernel/Formats/uwb](../../source/dspsr/Kernel/Formats/uwb/) |
| `ops/convolution.cpp` | [Signal/General/Convolution.C](../../source/dspsr/Signal/General/Convolution.C) |
| `ops/filterbank.cpp` | [Signal/General/Filterbank.C](../../source/dspsr/Signal/General/Filterbank.C)、`FilterbankEngineCPU.C` |
| `ops/inverse_filterbank.cpp` | [Signal/General/InverseFilterbank.C](../../source/dspsr/Signal/General/InverseFilterbank.C)、`InverseFilterbankEngineCPU.C` |
| `ops/dedispersion.cpp` | [Signal/General/Dedispersion.C](../../source/dspsr/Signal/General/Dedispersion.C) |
| `ops/detection.cpp` | [Signal/General/Detection.C](../../source/dspsr/Signal/General/Detection.C) |
| `ops/sk/*` | [Signal/General/SpectralKurtosis.C](../../source/dspsr/Signal/General/SpectralKurtosis.C)、`SK*.C` |
| `ops/fold/fold.cpp` | [Signal/Pulsar/Fold.C](../../source/dspsr/Signal/Pulsar/Fold.C) |
| `ops/fold/time_divide.cpp` | [Signal/Pulsar/TimeDivide.C](../../source/dspsr/Signal/Pulsar/TimeDivide.C) |
| `io/psrfits/writer.cpp` | [Signal/Pulsar/Archiver.C](../../source/dspsr/Signal/Pulsar/Archiver.C)、PSRCHIVE `ProfileColumn.C` |
| `pipeline/block_pipeline.cpp` | [Signal/Pulsar/LoadToFold1.C](../../source/dspsr/Signal/Pulsar/LoadToFold1.C)、[Signal/General/DedispersionPipe.C](../../source/dspsr/Signal/General/DedispersionPipe.C) |
| `predict/polyco.cpp` | PSRCHIVE `Util/tempo/polyco.C` |
| `predict/chebyshev.cpp` | PSRCHIVE `Util/tempo2/T2Predictor.C`；Phasar `src/timing/chebyshev.cpp` |

### 13.4 术语

| 术语 | 含义 |
|---|---|
| FPT / TFP | Frequency-Polarization-Time / Time-Frequency-Polarization 数据布局 |
| PFB | Polyphase Filter Bank，多相滤波器组 |
| PSRFITS FOLD | `OBS_MODE=FOLD` 的折叠档案 |
| hits | 每个 `(chan, bin)` 实际累加的样本数 |
| DAT_WTS | PSRFITS 通道权重；0 表示 zap |
| coherent dedispersion | 频域相位校正的相干消色散 |
| inter-channel dedispersion | 通道间整数样本移位（`-K`） |
| T2PREDICT | Tempo2 Chebyshev 相位预测器文本格式 |
</content>
