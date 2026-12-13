# Phasotron：DSPSR 精简重构设计（v1，历史）

> **历史版本**：CUDA、jue 环形缓冲区、CLI 兼容与算法可插拔已由 [DESIGN.md](DESIGN.md) v2 取代。
> 本文保留用于追溯 v1 决策；实现请以 v2 与 [DETAILED_DESIGN.md](DETAILED_DESIGN.md) 为准。

> **项目名：Phasotron**（Phase + `-tron`，意为"相位处理机"；与折叠档案框架 **Phasar** 成对）。
> 本文档基于对 DSPSR 源码的静态与架构分析，以及已确认的重构边界编写。
> 文中源码链接指向 `../../source/dspsr`（2026-12-13 上游快照），便于在 Phasotron 目录中直接查阅参考实现。
> 目标：保留经科学验证的 DSP 数值内核，重写 I/O 与管线，形成一个 **无 PSRCHIVE、无 CUDA、无 SWIG、可独立构建** 的现代 C++17 脉冲星基带处理引擎。
>
> 已确认的决策（2026-12-13）：
>
> | 决策项 | 结论 |
> |---|---|
> | 项目命名 | **Phasotron**；命名空间 `phasotron::`；CLI 主程序 `psrfold`，保留 `dspsr` 兼容别名 |
> | 保留输入格式 | PSRFITS (`fits`)、SIGPROC filterbank (`sigproc`)、DADA (`dada`)、UWB，以及可插拔的其他基带格式 |
> | 重构路线 | 抽取内核 + 重写 I/O 与管线（方案 B） |
> | 折叠输出 | 自带 PSRFITS writer，**彻底移除 PSRCHIVE** |
> | 移除能力 | CUDA/GPU 加速、Python/SWIG 绑定 |
> | 未明确移除 | PGPLOT/More、MPI、极化定标（见 §10 冲突说明） |

## 0. 命名与品牌

| 项 | 约定 |
|---|---|
| 项目/仓库 | **Phasotron** |
| 命名空间 | `phasotron::`（长命名空间可提供 `pht::` 别名） |
| CMake 工程 | `project(phasotron VERSION 0.1.0 LANGUAGES C CXX)` |
| CMake 目标 | `phasotron_core`、`phasotron_io`、`phasotron_ops`、`phasotron_pipeline` |
| CLI 主程序 | `psrfold`（折叠引擎）；安装时创建 `dspsr` 兼容软链 |
| filterbank 输出 | `psrfil`（兼容 `digifil` 别名） |
| 与 Phasar 的关系 | **Phasar** 处理折叠后的相位档案；**Phasotron** 把原始电压/基带数据加工成这些档案 |

命名可用性（2026-12-13 检索）：PyPI 未占用；GitHub 仅 1 个无关同名仓库；脉冲星软件生态内无冲突。
备选名：Pulsaron、Samplar、Pulsamp。避免使用 Phasor（与 Phasar 仅差一字母）、Nyquist（同名音频编程语言）、Chirp（同名仓库过多）。

---

## 1. 现状回顾与改造边界

### 1.1 体量

当前约 **15.3 万行** C/C++/CUDA/Fortran（不含 2.5 万行测试），1104 个源文件：

| 模块 | 行数 | 处置 |
|---|---:|---|
| `Kernel/Classes` | 32,529 | **保留并重写基础设施**（Reference/Error/Registry 等来自 PSRCHIVE 的部分需替换） |
| `Kernel/Formats` | 49,447 | **只保留 5 个格式**（fits/sigproc/dada/uwb/dummy），其余删除，约减 4 万行 |
| `Signal/General` | 52,093 | **保留 DSP 算子**，删除 CUDA 分支、绘图应用、PSRCHIVE 定标 |
| `Signal/Pulsar` | 13,532 | **保留 Fold/CyclicFold/PhaseSeries**，重写 Archiver/predictor |
| `Signal/Statistics`、`Generators` | 3,128 | 保留 |
| `More/` | 1,352 | 暂留（见 §10 冲突） |
| `python/` | 195 | 删除 |
| CUDA (`*.cu`) | 14,300 | 删除 |

### 1.2 PSRCHIVE 耦合点（必须逐一切断）

| 位置 | 用途 | 替代方案 |
|---|---|---|
| [FITSFile.C:134](../../source/dspsr/Kernel/Formats/fits/FITSFile.C#L134) `Pulsar::Archive::load` | PSRFITS 原始输入 | 自研 CFITSIO 读取器 |
| [Archiver.C](../../source/dspsr/Signal/Pulsar/Archiver.C)（985 行） | 折叠输出 | 自研 PSRFITS writer |
| [ArchiverExtensions.C](../../source/dspsr/Signal/Pulsar/ArchiverExtensions.C)（503 行） | 元数据扩展 | 自研最小扩展集 |
| [Fold.C:15](../../source/dspsr/Signal/Pulsar/Fold.C#L15) `Pulsar::ParametersLookup` | 相位预测 | 自研 `PhasePredictor`（Polyco/T2PREDICT） |
| [PhaseSeries.C:12](../../source/dspsr/Signal/Pulsar/PhaseSeries.C#L12) `Pulsar::Predictor` | 折叠模型 | 同上 |
| [PolnCalibration.C:18](../../source/dspsr/Signal/General/PolnCalibration.C#L18) `Pulsar::Database` | 极化定标 | v1 删除（§10） |
| `Reference::To`、`Error`、`CommandLine`、`Registry` | 基础设施 | `std::shared_ptr/unique_ptr`、`std::exception`、CLI11、自研注册表 |

### 1.3 保留格式的许可证

`fits`、`sigproc`、`dada`、`uwb`、`dummy` 均为 **AFL-2.1**，不引入 GPL/LGPL 文件。
（当前 `vdif`/`mark5`/`emerlin` 含 GPL，`guppi` 含 LGPL；如后续作为插件加入，需单独隔离。）

---

## 2. 目标与非目标

### 2.1 目标

1. 一个独立 C++17 库 + CLI，读取选定原始格式，完成**相干消色散、通道化、SK/RFI、检测、折叠**，写出标准 PSRFITS 折叠档案。
2. 数值结果与现有 DSPSR 在容差内一致（浮点路径相对误差 < 1e-6）。
3. 无 PSRCHIVE、无 CUDA、无 SWIG；CMake 构建；CPU 多线程。
4. 格式层可插拔：新增基带格式不触碰核心。
5. 去除全局可变静态状态，支持库内多实例并发。

### 2.2 非目标（v1）

- 30+ 历史后端格式（按需以插件补回）。
- GPU 加速。
- 极化定标 / 测量方程求解。
- `psrsh` 脚本、PSRCHIVE Archive 类插件、`pdmp` 输出。
- MPI 分布式。
- PGPLOT 交互绘图（暂缓，见 §10）。

---

## 3. 目标架构

### 3.1 分层 DAG

```text
L4 apps/            dspsr, digifil, digifits(可选)
        │
L3 pipeline/        SingleThread, DedispersionPipe, LoadToFold, 多线程调度
        │
L2 ops/             Unpack, Filterbank, InverseFilterbank, Convolution, Response,
        │           Dedispersion, SpectralKurtosis, Detection, Fold, Scrunch, Rescale
        │
L1 io/              Format 插件, PSRFITS/SIGPROC/DADA/UWB reader, PSRFITS/SIGPROC writer
        │
L0 core/            MJD, Observation, BitSeries, TimeSeries, PhaseSeries, Predictor,
                    Error, Log, Registry, 连续内存容器
```

**铁律：**

- L0 只依赖 C++17 STL 与 CFITSIO 之外的必要基础类型（MJD 可自带）。
- 上层不得向数据类注入成员函数；所有变换是独立算子。
- 禁止全局可变静态状态；配置以值对象显式传入。
- 所有数据缓冲区连续存储、明确所有权（`unique_ptr` 或 `shared_ptr` + `span` 视图）。

### 3.2 目录布局

```text
phasotron/
├── CMakeLists.txt
├── cmake/                          # FindCFITSIO.cmake, compiler options
├── include/phasotron/
│   ├── core/                       # mjd.hpp observation.hpp bit_series.hpp
│   │                               # time_series.hpp phase_series.hpp predictor.hpp
│   ├── io/                         # format.hpp reader.hpp writer.hpp
│   ├── ops/                        # unpack.hpp filterbank.hpp convolution.hpp ...
│   ├── pipeline/                   # single_thread.hpp dedispersion_pipe.hpp
│   └── legacy/                     # 兼容旧头文件名（可选）
├── src/
│   ├── core/
│   ├── io/psrfits/ sigproc/ dada/ uwb/ dummy/
│   ├── ops/
│   ├── pipeline/
│   └── predict/
├── apps/psrfold.cpp psrfil.cpp
├── tests/unit/ tests/golden/
└── docs/
```

命名空间 `phasotron`，CMake 目标：`phasotron_core`、`phasotron_io`、`phasotron_ops`、`phasotron_pipeline`。

### 3.3 核心数据模型

```cpp
namespace phasotron {

// 高精度时刻：整数天 + 当日秒，避免 double 在 MJD~60000 的精度损失
struct MJD {
  int64_t day = 0;
  double  sec = 0.0;   // [0, 86400)
  double  diff_seconds(const MJD&) const noexcept;
};

struct Observation {
  // 维度
  uint64_t ndat = 0;
  unsigned nchan = 1, npol = 1, ndim = 1, nbit = 0;

  // 物理状态
  Signal::State state = Signal::Intensity;   // Nyquist / Analytic / Intensity
  Signal::Basis basis = Convention::Linear;
  bool swap = false, dc_centred = false;

  // 元数据
  std::string telescope, receiver, source, identifier, mode, machine, format;
  double centre_frequency = 0.0;   // MHz
  double bandwidth = 0.0;          // MHz，可为负
  double rate = 0.0;               // Hz
  MJD start_time;
  double dispersion_measure = 0.0;
  double rotation_measure = 0.0;
  double scale = 1.0;

  std::vector<double> frequencies; // 每通道中心频率（Hz/MHz），支持非等间隔
  std::vector<double> deripple;    // PFB 去涟漪参数
  unsigned pfb_nchan = 0;
  bool pfb_dc_chan = true;
};

// 原始压缩数据
class BitSeries : public Observation {
public:
  std::unique_ptr<uint8_t[]> data;
  uint64_t nbytes = 0;
};

// 浮点时间序列：默认 FPT = [nchan][npol][ndat]
class TimeSeries : public Observation {
public:
  bool weighted = false;
  std::vector<float> data;        // 连续
  std::vector<float> weights;     // [nchan][npol][ndat]（可选）
  float* get_datptr(unsigned ichan, unsigned ipol);
  void resize(uint64_t ndat);
};

// 折叠结果：[nchan][npol][nbin]
class PhaseSeries : public TimeSeries {
public:
  std::vector<double> hits;       // [nbin]
  double reference_phase = 0.0;
  double folding_period = 0.0;
  std::shared_ptr<const PhasePredictor> predictor;
};

} // namespace phasotron
```

**与旧实现的关系：** 先保留 `OrderFPT/OrderTFP` 两种视图以降低移植风险；Phase 3 再评估统一为 TFP 是否影响性能。

### 3.4 管线与线程

```cpp
class Operation {
public:
  virtual ~Operation() = default;
  virtual void prepare() {}
  virtual void reserve() {}
  virtual void operate() = 0;
  virtual void combine(const Operation*) {}
  virtual const char* name() const = 0;
};

class Source : public Operation {          // 生产者：File + Unpacker
public:
  virtual Observation* info() = 0;
  virtual TimeSeries* output() = 0;
  virtual bool end_of_data() const = 0;
};

class Pipeline {
public:
  void set_source(std::unique_ptr<Source>);
  void add(std::unique_ptr<Operation>);
  void run();                               // 顺序执行 operations
};
```

- 单线程：`SingleThread` 持有 `Source` + `std::vector<std::unique_ptr<Operation>>`。
- 多线程：按时间块划分，`InputBuffering`/`BlockQueue` 在 Source 与 Fold 之间传递；每个线程独立算子实例，`combine()` 汇总。
- 取消 `Operation::verbose/record_time` 等全局变量，改为 `PipelineContext { verbosity, timers, scratch }`。

### 3.5 错误、日志、配置

- 错误：`phasotron::Error`（继承 `std::runtime_error`），错误码采用 `InvalidArgument/OutOfRange/FileNotFound/UnsupportedFormat/IoError/FitsError/InvalidState/NumericalError/NotImplemented`（与日志系统一并移植自 Phasar）；新代码可用 `std::expected`（C++23 可选）或异常。
- 日志：`phasotron::Log`（verbosity 实例化），禁止 `std::cerr` 直接散落。
- CLI：CLI11（header-only，BSD-3）或保留现有 `CommandLine` 的轻量重写。
- 配置：`Config` 值对象；支持 TOML/YAML（可选，v1 先命令行）。

---

## 4. 数据格式层

### 4.1 插件 API

```cpp
class Format {
public:
  virtual ~Format() = default;
  virtual std::string name() const = 0;
  virtual bool is_valid(const std::filesystem::path&) const = 0;
  virtual std::unique_ptr<Reader> open(const std::filesystem::path&) = 0;
};

class Reader {                 // 输入：头解析 + 原始字节读取
public:
  virtual ~Reader() = default;
  virtual Observation info() const = 0;
  virtual uint64_t read_bytes(uint8_t* buffer, uint64_t nbytes) = 0;
  virtual void seek(uint64_t sample) = 0;
  virtual bool eod() const = 0;
};

class Writer {                 // 输出：SIGPROC / PSRFITS
public:
  virtual ~Writer() = default;
  virtual void write(const TimeSeries&) = 0;   // search-mode
  virtual void close() = 0;
};
```

注册：编译期静态注册表（无全局可变状态：注册发生在 `main` 之前，之后只读）。
v1 内置：`psrfits`、`sigproc`、`dada`、`uwb`、`dummy`。

### 4.2 PSRFITS 原始读入

用 **CFITSIO C API** 直接实现（不经过 PSRCHIVE）：

- PRIMARY：`FITSTYPE`、`OBS_MODE`（SEARCH）、`TELESCOP`、`SRC_NAME`、`RA/DEC`、`OBSFREQ`、`OBSBW`、`OBSNCHAN`、`TBIN`、`STT_IMJD/STT_SMJD/STT_OFFS`。
- SUBINT 表：`INDEX`、`MJD`、`SEC`、`TSUBINT`、`OFFS_SUB`、`DAT_FREQ`、`DAT_WTS`、`DAT_SCL`、`DAT_OFFS`、`DAT`（variable-length）。
- 支持 1/2/4/8/16-bit、`SIGNINT`、`ZERO_OFF`、每行 `nsblk`、每通道 `DAT_FREQ`。
- 反量化：`value = raw * DAT_SCL[p,c] + DAT_OFFS[p,c]`；权重为 0 的通道标记 zap。
- 保留 `psrfitsio` 的少量工具函数（读写 key/col）或重写为 RAII 包装。

### 4.3 PSRFITS 折叠写出（核心交付）

以 PSRCHIVE 的 `Base/Formats/PSRFITS` 为兼容性基准，但完全用 CFITSIO API 建表，不使用模板文件、不使用 `fits_execute_template`。

**HDU 结构：**

1. **PRIMARY**
   - `FITSTYPE = PSRFITS`、`FITSVER`、`OBS_MODE = FOLD`
   - `TELESCOP`、`OBSERVER`、`PROJID`、`SRC_NAME`、`RA`、`DEC`
   - `OBSFREQ`、`OBSBW`、`OBSNCHAN`、`NPOL`、`NBIN`、`TBIN`
   - `STT_IMJD`、`STT_SMJD`、`STT_OFFS`、`STT_LST`
   - `DATE-OBS`、`DATE`
2. **SUBINT**（binary table，每子积分一行）
   - 标量列：`INDEX`(J)、`MJD`(D)、`SEC`(D)、`TSUBINT`(D)、`OFFS_SUB`(D)、`LSTS`(D)、`RA`(D)、`DEC`(D)、`TELESCOP`(A)、`INST`(A)、`FEDBACK`(D)
   - 通道列：`DAT_FREQ`(nchan E)、`DAT_WTS`(nchan E)
   - 极化×通道列：`DAT_SCL`(npol*nchan E)、`DAT_OFFS`(npol*nchan E)
   - 数据列：`DAT`（variable-length；v1 默认 **INT16 + 每 (subint, pol, chan) 缩放/偏移**，可选 FLOAT32）
   - `DAT` 维度：`[npol][nchan][nbin]`，行内 `TDIM` 正确设置
3. **HISTORY**（binary table，每处理步骤一行）
   - 至少写：`DATE_PRO`、`PROC_CMD`、`POL_TYPE`、`NSUB`、`NPOL`、`NBIN`、`NCHAN`、`CTR_FREQ`、`CHAN_BW`、`DM`、`RM`、`DEDISP`、`PR_CORR`、`FD_CORR`、`BE_CORR`、`RM_CORR`
4. **PSRPARAM**（可选）：星历行文本
5. **POLYCO** / **T2PREDICT**（可选）：折叠所用预测器原文

**权重语义：** `DAT_WTS == 0` 表示该通道被 zap；所有统计、压缩、拟合必须严格跳过零权重通道。

**精度：** 子积分时刻用 `MJD{day, sec}` 计算；`OFFS_SUB` 相对观测起始，避免 double 截断。

**验收：** 生成的档案能被 PSRCHIVE `vap`、`psrstat`、`tempo2`、PINT 正常读取；`pam -D` 等处理结果与旧 DSPSR 输出一致。

### 4.4 SIGPROC filterbank

- 直接移植 [Kernel/Formats/sigproc](../../source/dspsr/Kernel/Formats/sigproc/) 的 C 头解析与 `SigProcUnpacker`（AFL-2.1）。
- 读取：`header.h` 的 key/value 头、`nbits`、`nchans`、`tstart`、`tsamp`、`fch1`、`foff`、`srcname`。
- 写出：复用 `SigProcOutputFile` 逻辑（供 `digifil`）。
- 清理旧的 `filterbank_header.c` 全局状态，改为结构体上下文。

### 4.5 DADA

- 文件型 DADA：`DADAFile` + `ascii_header`（始终内置），解析 `HDR_SIZE`、`OBS_ID`、`NCHAN`、`NPOL`、`NBIT`、`TSAMP`、`FREQ`、`BW` 等 key。
- 实时 DADA：`DADABuffer` 保留为可选后端，依赖 PSRDADA；CMake 选项 `DSPSR_ENABLE_PSRDADA=ON/OFF`。
- 输出 DADA 不在 v1 范围（`the_decimator` 可后续以插件形式恢复）。

### 4.6 UWB

- 移植 [Kernel/Formats/uwb](../../source/dspsr/Kernel/Formats/uwb/)：`UWBUnpacker` 基类 + Float/2/4/8-bit 子类。
- 依赖 `HistUnpacker`/`TwoBitTable`/`TwoBitCorrection` 机制（AFL-2.1），一并保留。
- 无 CUDA 版本（删除 `UWB*CUDA.cu`）。

### 4.7 dummy 与测试信号源

- 保留 `dummy` 格式与 `Signal/Generators`（ImpulseTrain、PureTones、Superposition），用于无数据测试。
- 新增合成 PSRFITS 生成器（测试 writer 往返）。

---

## 5. DSP 算子移植矩阵

| 算子 | 旧文件 | 行数 | 优先级 | 动作 |
|---|---|---:|---|---|
| 解包基类 | `Kernel/Classes/BitUnpacker.C`、`FloatUnpacker.C`、`EightBitUnpacker.C`、`FourBitUnpacker.C`、`SixteenBitUnpacker.C` | ~2k | P0 | 移植，改为 `Reader + Unpacker` |
| 2-bit/直方图校正 | `ExcisionUnpacker.C`、`HistUnpacker.C`、`TwoBitCorrection*.C`、`TwoBitTable.C` | ~3k | P0（UWB 需要） | 移植 |
| 电压量化 | `GenericVoltageDigitizer.C`、`Digitizer.C` | ~1k | P1 | 保留（writer 量化） |
| PFB 通道化 | `Filterbank.C`、`FilterbankEngineCPU.C` | 1.2k | P0 | 原样移植 |
| PFB 反演 | `InverseFilterbank.C`、`InverseFilterbankEngineCPU.C`、`InverseFilterbankResponse.C` | ~1.9k | P0 | 原样移植 |
| 卷积/响应 | `Convolution.C`、`Response.C`、`ResponseProduct.C` | ~2.7k | P0 | 原样移植，去 CUDA |
| 相干消色散 | `Dedispersion.C`、`DedispersionSampleDelay.C`、`SampleDelay.C` | ~1k | P0 | 原样移植 |
| 去旋转 | `Derotation.C`、`DelayStartTime.C` | ~0.5k | P1 | 移植 |
| 窗函数 | `Apodization.C` | 0.3k | P0 | 移植 |
| SK/RFI | `SpectralKurtosis.C`、`SKDetector.C`、`SKFilterbank.C`、`SKMasker.C`、`SKComputer.C`、`RFIFilter.C` | ~4k | P1 | 移植，去 CUDA |
| 检测 | `Detection.C`、`FourthMoment.C` | 0.8k | P0 | 移植 |
| 压缩 | `PScrunch.C`、`TScrunch.C`、`FScrunch.C`、`FZoom.C`、`Resize.C` | ~2k | P1 | 移植 |
| 重标度 | `Rescale.C`、`ScaleOffsetCalculator*.C` | ~1k | P1 | 移植 |
| 统计 | `Stats.C`、`Signal/Statistics/*` | ~0.8k | P2 | 移植 |
| 折叠 | `Fold.C`、`CyclicFold.C`、`PhaseSeries.C`、`Subint.h`、`TimeDivide.C` | ~3k | P0 | 移植，替换 Predictor |
| 管线 | `DedispersionPipe.C`、`SingleThread.C`、`LoadToFold1/N.C` | ~3k | P0 | **重写**为显式 `Pipeline` |
| 档案输出 | `Archiver.C`、`ArchiverExtensions.C` | ~1.5k | P0 | **重写**为 PSRFITS writer |
| 极化定标 | `PolnCalibration.C`、`DynamicFilter.C` | ~1.5k | — | v1 删除（§10） |
| 绘图 | `ExcisionStatsPlotter.C`、`BitStatsPlotter.C`、`More/` | ~2k | P2 | 暂留/后移 |

**移植原则：** 数值代码尽量逐行保留算法与计算顺序；只替换容器、内存管理和日志接口。每个算子移植后立即加单元测试，与旧实现对比。

---

## 6. 相位预测层

### 6.1 接口

```cpp
struct Phase { int64_t turns; double frac; };

class PhasePredictor {
public:
  virtual ~PhasePredictor() = default;
  virtual Phase  phase(const MJD& epoch, double freq_mhz) const = 0;
  virtual double spin_freq_hz(const MJD& epoch, double freq_mhz) const = 0;
};
```

### 6.2 Polyco（Tempo1）

- 解析标准 polyco 文件：`PULSENAME`、`DATE`、`UTC`、`TMID`、`DM`、`DOCTYPE`、`NSPAN`、`NCOEF`、`REF_FREQ`、`B`、系数行。
- 求值：以 `TMID` 为参考的 1D 多项式，输出 turns/phase；支持 60 秒数据块跨界。
- 约 150–250 行，纯 C++。

### 6.3 T2PREDICT（Tempo2）

- 解析 `T2PREDICT` 文本头与二维 Chebyshev 系数（时间 × 频率）。
- 求值：先按频率插值/求值，再按时间求值；输出 turns/phase。
- 约 250–350 行，纯 C++。

### 6.4 `-E` 星历策略

- v1 **原生支持** `-P polyco` 与 `-P t2predictor`。
- `-E par` 需要从 `.par` 生成预测器；v1 采用可选外部 `tempo2`/`PINT` 生成 T2PREDICT 后传入，或标记为 Phase 3 特性。
- 不实现完整 TT/TDB/太阳系质心改正；避免半成品导致相位错误。

### 6.5 时间精度

- 全程使用 `MJD{int64 day, double sec}`；禁止单 `double` 存 MJD。
- 子积分边界、polyco 分段、相位对齐均用秒差 + 整数天计算。

---

## 7. CLI 兼容面

### 7.1 `psrfold` 保留选项（兼容 `dspsr`）

| 类别 | 选项 | 说明 |
|---|---|---|
| 输入 | `-B`、`-f`、`-k`、`-N`、`-m`、`-C` | 覆盖带宽/频率/望远镜/源/MJD/钟差 |
| 消色散 | `-D`（DM）、`-F`（通道数）、`-K`（相干消色散）、`-x`（FFT） | 核心 |
| 折叠 | `-b`、`-c`、`-E`、`-P`、`-p`、`-X` | `-E` 见 §6.4 |
| 积分划分 | `-A`、`-L`、`-turns`、`-nsub`、`-s`、`-y`、`-Lmin` | 核心 |
| 检测 | `-d`、`-n`、`-4` | 核心 |
| SK | `-skz*` | 保留 |
| 输出 | `-O`、`-e`、`-fname`、`--no_dyn` | 保留（改为自有 writer） |
| 性能 | `-t`（线程）、`-v`、`--time` | 保留 |

### 7.2 删除的 PSRCHIVE 相关选项

- `-a`（archive class）：只输出 PSRFITS。
- `-j`/`-J`（psrsh 脚本）：删除。
- `-Y`（pdmp extras）：删除。
- `--skz_config`（YAML 依赖 PSRCHIVE 配置）：v2 再议。

### 7.3 其他程序

| 程序 | v1 | 说明 |
|---|---|---|
| `psrfold` | ✅ | 主程序；安装时创建 `dspsr` 兼容软链 |
| `psrfil` | ✅ | SIGPROC 输出；安装时创建 `digifil` 兼容软链 |
| `digifits` | 可选 | PSRFITS search 输出，Phase 3（暂用旧名） |
| `digidada`/`the_decimator` | 可选 | Phase 4 |
| `digitxt`/`digidiff`/`digihist`/`digislice`/`digimon`/`digistat` | 删除或后移 | 非核心 |
| `t2pred` | 可选 | 依赖 Tempo2 库，后移 |
| `sklimit`/`searchplot`/`passband` | 后移 | 绘图/统计 |

---

## 8. 分阶段路线图

### Phase 0：裁剪与基线（1–2 周）

1. 新建分支 `refactor/streamlined`。
2. `backends.list = fits sigproc dada uwb dummy`。
3. 删除/移出构建：CUDA 源与 `#if HAVE_CUDA`、`python/`、MPI 死代码、Fortran 文件、`PolyPhaseFilterbank.C`。
4. 删除未保留的格式目录（或先仅移出构建，Phase 1 再删）。
5. 用当前版本生成黄金数据（见 §9）。
6. CPU-only 构建通过；现有核心单元测试通过。

**验收：** `dspsr` 可读 4 种保留格式并输出 PSRFITS；测试全绿；二进制不链接 CUDA/Python。

### Phase 1：新核心与 I/O（3–4 周）

1. 引入 CMake 与新目录树；`phasotron_core`：MJD、Observation、BitSeries、TimeSeries、PhaseSeries、Error、Log。
2. 实现 Reader/Unpacker 框架与 dummy 格式。
3. 实现 PSRFITS 原始读取器（CFITSIO）。
4. 实现 SIGPROC、DADA、UWB 读取器。
5. 实现 SIGPROC writer、PSRFITS writer（先 FLOAT32，后 INT16）。
6. 新旧实现并行：旧 autotools 构建保留作参考。

**验收：** 读 4 种格式 → 解包为 TimeSeries，与旧实现逐样本一致；PSRFITS writer 输出可被 PSRCHIVE 读取。

### Phase 2：算子与管线（3–5 周）

1. 移植 Filterbank/InverseFilterbank/Convolution/Response/Dedispersion/Apodization。
2. 移植检测、SK、压缩、重标度。
3. 移植 Fold/CyclicFold/PhaseSeries/TimeDivide；接入新 Predictor。
4. 重写 DedispersionPipe/SingleThread/LoadToFold。
5. 多线程调度（可选，Phase 2 末）。

**验收：** `dspsr` 可对真实数据完成相干消色散 + 折叠；与旧版输出逐 bin 对比通过。

### Phase 3：CLI、验证与收尾（2–3 周）

1. 完成核心 CLI 选项与输出命名。
2. 黄金回归 + 性能基线。
3. 删除旧 autotools 与 PSRCHIVE 依赖；清理文档。
4. 可选：`digifits`、PSRFITS search writer、PGPLOT 移植。

**验收：** 全新环境 `cmake -B build && cmake --build build` 即可构建；无 PSRCHIVE/CUDA/Python 依赖。

---

## 9. 验证方案

### 9.1 黄金数据

- 至少 3 组真实观测：
  1. PSRFITS search-mode（FAST/Parkes/GBT 任一）
  2. SIGPROC `.fil`
  3. DADA 文件或 UWB 基带
- 用旧 `dspsr` 生成参考档案：`dspsr -b 512 -L 10 -K -D <DM> <input>`。

### 9.2 对比项

- 维度：`nsub, npol, nchan, nbin`
- 数据：逐 bin 相对误差 < 1e-6（float32 路径）
- 权重、`DAT_FREQ`、`DAT_SCL/OFFS`、时间戳、DM/RM、相位对齐
- 头信息：`TELESCOP/SRC_NAME/OBSFREQ/OBSBW/STT_*`

### 9.3 互操作

- PSRFITS 输出用 PSRCHIVE `vap`/`psrstat` 读取。
- 用 `tempo2`/PINT 读取输出的 `POLYCO`/`T2PREDICT` 并做 TOA 流程。
- SIGPROC 输出用 `sigproc`/`presto` 读取。

### 9.4 单元测试

- 保留并移植：`Signal/General/tests/FilterbankTest`、`InverseFilterbankTest`、`ConvolutionTest`、`DetectionTest`、`RescaleTest`、`TScrunchTest`、`FScrunchTest`、`ResponseTest`、`ChanPolSelectTest`。
- 新增：PSRFITS reader/writer 往返、Polyco/T2PREDICT 求值基准、MJD 精度测试。

---

## 10. 风险与开放问题

### 10.1 与"未移除"选项的冲突

1. **极化定标（PolnCalibration）**
   - 现状：依赖 `Pulsar::Database`、`PolnCalibrator`、`Pulsar::Archive`。
   - 去 PSRCHIVE 后无法原样保留。
   - **建议 v1 删除**，后续如需定标，按 PSRCHIVE 重写项目的 `pol` 模块接入。
2. **PGPLOT/More**
   - 现状：`More/Plotting/dsp/FluxPlot.h` 依赖 `Pulsar::Archive`；`digistat`/`passband` 也依赖 PSRCHIVE 绘图。
   - **建议 v1 暂缓**，Phase 3 后按新 Archive 移植或删除。
3. **MPI**
   - 现状：`MPIRoot/MPIServer/MPITrans` 仅安装头文件，源文件未编译，属死代码。
   - **建议直接删除**。

### 10.2 技术风险

| 风险 | 影响 | 缓解 |
|---|---|---|
| PSRFITS writer 兼容性 | 下游无法读取 | 以 PSRCHIVE 输出为黄金样本，逐 HDU/列对比 |
| 2-bit 解包数值细节 | UWB 数据错误 | 保留 `HistUnpacker`/`TwoBitTable` 原实现，逐样本对比 |
| `-E` 星历 | 无法从 par 直接折叠 | v1 只支持 polyco/T2PREDICT；`-E` 走外部 tempo2 |
| 多线程共享缓冲 | 数据竞争/顺序错误 | Phase 2 末引入，先用单线程验证数值 |
| 相位精度 | 长时间折叠相位漂移 | `MJD{day,sec}` + 整数圈数；黄金对比 |
| UWB 头解析 | 观测元数据错误 | 保留原 `UWBUnpacker` 逻辑，增加真实样本测试 |

### 10.3 许可证

- 保留的 5 个格式均为 AFL-2.1。
- 若后续加入 `vdif`/`mark5`/`emerlin`/`guppi`，需隔离 GPL/LGPL 文件，或改用独立进程/插件。
- PSRCHIVE 代码不再链接；但 PSRFITS 格式规范本身不受著作权限制。

---

## 11. 预期体量

| 层 | 预计行数 |
|---|---:|
| core | 6–8k |
| io（含 4 格式 + writer） | 8–10k |
| ops | 18–22k |
| pipeline | 3–4k |
| apps/CLI | 2–3k |
| tests | 8–10k |
| **合计（不含测试）** | **约 37–47k** |

相比当前 15.3 万行，减少约 **70%**；主要来自 33 个格式（-40k）、CUDA（-14k）、绘图/应用（-10k）和 PSRCHIVE 适配层（-4k）。

---

## 12. Phase 0 可执行清单

- [ ] `git switch -c refactor/streamlined`
- [ ] 确定 CMake 工程名 `phasotron`，主程序 `psrfold`（兼容软链 `dspsr`）
- [ ] 写 `backends.list`：`fits sigproc dada uwb dummy`
- [ ] 从 `configure.ac` 删除未保留格式的 `Makefile` 条目
- [ ] 从 `Kernel/Formats/` 删除未保留目录（或先 git rm 后保留历史）
- [ ] 删除 `python/` 的构建入口与 `SUBDIRS`
- [ ] 删除 CUDA 源、`Makefile.cuda` 引用、`HAVE_CUDA` 分支（分步提交）
- [ ] 删除 MPI 头文件、Fortran 文件、`PolyPhaseFilterbank.C`
- [ ] CPU-only 构建 + 运行现有测试
- [ ] 生成 3 组黄金数据与参考档案
- [ ] 记录当前二进制大小、运行时、内存作为基线

> Phase 0 的删除动作全部在 Git 历史中可恢复；建议按"一个格式/一类依赖一个提交"进行，便于回滚与对比。
