# PHASOTRON

原始基带/电压数据 → 折叠脉冲星档案的现代 C++17 DSP 引擎。

- **定位**：DSPSR 的精简重构；与 [PHASAR](https://github.com/zhangyazhou416/phasar)（折叠档案处理）成对。
- **CLI**：尽可能兼容 dspsr（单/双横线长选项、`-D123.4`、`--threads`、`--cuda`、`-U`、`-Z` 等）。
- **输入**：PSRFITS、SIGPROC filterbank、DADA 基带文件、DADA 环形缓冲（上游由同作者项目 jue 写入）、UWB（可插拔扩展）。
- **输出**：PSRFITS 折叠档案；可选 SIGPROC filterbank。
- **流程**：流程是数据。dspsr 选项或 `--flow` 生成 `Flow`，规划器编译成 `Plan`（`--print-plan` 可见），
  再由 `Runtime` 执行；并行纯前缀 + 有序归约，`--threads N` 不改变结果。
- **计算**：CPU 多核基线；可选 CUDA；未来其他计算卡通过后端插件接入。
- **算法**：相干消色散的响应可相乘；独立卷积可换 FFT overlap-save / 时域 FIR，也可放进滤波器组的 FFT 里（`-F N:D`）；相位模型 exact/taylor。
- **构建**：CMake + C++17，无 PSRCHIVE / SWIG；CUDA/jue 为可选依赖。

操作手册：
- [docs/MANUAL.md](docs/MANUAL.md) — English user manual (installation, quick-start, all CLI options, processing model, troubleshooting)
- [docs/MANUAL.zh.md](docs/MANUAL.zh.md) — 中文用户手册（安装、快速入门、全部 CLI 选项、处理模型、故障排查）

设计文档：
- [docs/PROCESSING_FLOW.md](docs/PROCESSING_FLOW.md) — **处理流程模型**（`Signal`/`Node`/`Flow`/`Plan`/`Runtime`）、`--flow` 语法、调度与确定性；附 dspsr 现状分析
- [docs/DESIGN.md](docs/DESIGN.md) — **v2 主设计**：CLI 兼容、统一数据源（文件 / DADA 环）、CPU/CUDA/未来后端、可替换算法
- [docs/CLI_COMPAT.md](docs/CLI_COMPAT.md) — dspsr 选项逐项兼容矩阵与解析规则
- [docs/DETAILED_DESIGN.md](docs/DETAILED_DESIGN.md) — 源码对齐的实现细节（数据模型、格式、DSP、PSRFITS）
- [docs/DESIGN_V1.md](docs/DESIGN_V1.md) — v1 历史设计（无 CUDA / PSRDADA 可选版本）

## 构建与测试

```bash
cmake --preset debug && cmake --build --preset debug -j
ctest --preset debug        # 12 个：log_smoke、time_model、predict、fft、convolve、filterbank、dada、psrfits_search、nodes、fold、write、flow_model
```

预设：`debug`、`release`、`asan`（ASan + UBSan）。依赖 CMake ≥ 3.18、C++17 编译器与 CFITSIO（PSRFITS 读写）。

## 最小闭环：`psrfold`

```bash
./build/debug/apps/psrfold -b 64 -c 0.1 -L 10 -o out.ar -O search.fits --print-plan
```

PSRFITS search → `unpack` → `detect` → `fold` → `write`：一条命令从原始采样走到折叠档案。
`psrfold` 是最薄的前端，命令行变成 `fold | write` 两个节点的 `Flow`，规划器补上输入需要的 `unpack`。
对检测后的数据（不做消色散），同一份输入写出的档案与 dspsr 逐值一致（`tests/unit/test_write.cpp`），
PSRCHIVE 的 `vap`、`pam`、`pdv` 都能直接读。DADA 基带文件（如 jue 写出的那种）也是直接读的：规划器补上 `unpack` 和
默认形态的 `detect`（相干乘积），解包结果与 dspsr 逐位相同；`-cepoch start` 以数据起点为相位零点，与 dspsr 同样写法，
这样折叠出的档案与 dspsr 逐值相同（`tests/data/dada`）。

电压可以相干消色散：`psrfold -D 10 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -o out.ar baseband.dada`
在折叠前放一个 `dedisperse(dm=10)`。它切出的 FFT 段与 dspsr 的相同，消色散后的电压逐样本一致（相对偏差 3e-7），
折叠出的档案与 `dspsr -D 10` 的只差两个 FFT 库的舍入；dspsr 的电压大了 √nfft 倍，Phasotron 保持单位增益，见 `docs/DETAILED_DESIGN.md` §5.3。

频带可以分成通道：`psrfold -F 8 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -o out.ar baseband.dada`
在检测前放一个 `filterbank(n=8)`，同 dspsr 的默认放在消色散之后（`-F N:B` 放在之前，`-t-taper` 加窗）。
每 8 个样本的 FFT 给出 8 个通道各一个样本，通道按频率沿频带排列，正是 dspsr 档案里的次序：分出的电压与 `dspsr -F 8` 的相差不超过 1e-7，
折叠出的档案同样只差舍入（`tests/data/dada`）。消色散也可以放进滤波器组的 FFT 里：`-F 8:D` 写成 `filterbank(n=8, dm=10)`，
分出的电压与 `dspsr -F 8:D` 的相差不超过 1.4e-7，档案同样只差舍入。`-F N:B`、`-F N` 加 `-D`、`-F N:D` 是三种不同的运算
（`docs/PROCESSING_FLOW.md` §5.5），规划器不会把其中一种换成另一种；它并在一起的只有相连的两个 `dedisperse`。
`-F N` 之后再 `-D` 的结果不与这台 dspsr 对标：它在这条路上把消色散核转了半个通道（`docs/DETAILED_DESIGN.md` §5.4）。

## 处理流程模型

处理流程是数据：先声明做什么（`Flow`），再规划怎么做（`Plan`），最后执行（`Runtime`）。
[docs/PROCESSING_FLOW.md](docs/PROCESSING_FLOW.md) 给出完整模型，这里是已落地部分的用法：

```cpp
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

phasotron::NodeRegistry nodes;      // 节点种类 -> 工厂，程序启动时注册 unpack/detect/fold/…

phasotron::Flow flow;               // 声明
flow.add("boxcar", {{"n", "4"}});
flow.add("downsample", {{"q", "2"}});
flow.add("square");
flow.add("histogram", {{"nbin", "8"}, {"subint", "7"}});

phasotron::Planner planner;         // 规划：类型检查、窗口几何；有问题时抛出带路径的 Error
phasotron::Plan plan = planner.plan(flow, source, nodes);
std::printf("%s\n", plan.describe().c_str());

phasotron::Runtime runtime(plan);   // 执行：按作业窗口依次喂给节点，归约节点按流序累加
runtime.run(source);
```

一个节点只需要实现两个函数：`contract()` 在规划期声明它的输出类型、`lookback`、`ratio`、`alignment`，
`process()` 在运行期处理一个窗口。

## 日志系统

`phasotron_core` 内置 Phasar 同款 spdlog 门面（spdlog 源码内置，不污染公共头文件）：

```cpp
#include "phasotron/core/log.hpp"

phasotron::log::Config cfg;
cfg.default_level = phasotron::log::Level::Info;
phasotron::log::init(cfg);                         // 默认写 stderr，可用 file sink
phasotron::log::configure_levels("io.psrfits:debug,ops:warn");
```

源码内部使用带位置前缀的宏（`src/internal/log_macros.hpp`）：

```cpp
PHASOTRON_LOG_INFO("io.psrfits", "Loaded {} subints", nsub);
PHASOTRON_THROW(UnsupportedFormat, "unknown format: {}", path);
```

- 环境变量：`PHASOTRON_LOG_LEVEL=debug`；
- 默认级别 `warn`，CLI 会在启动时设为 `info`；
- 日志只写 `stderr`；`PHASOTRON_THROW` 记录一次并抛出同一消息的 `phasotron::Error`。

> 当前进度：最小闭环已打通并通过测试——日志/错误基础设施、`MJD`/`Observation`、相位预测层、PSRFITS search 读取、
> `unpack`/`detect`/`fold`/`write` 节点、`psrfold`、DADA 基带文件读取、FFT、相干消色散（`convolve`、`dedisperse`）与滤波器组（`filterbank`）；
> 折叠、写出、消色散和分通道的结果都已和 dspsr 逐值对比，消色散放进滤波器组的也一样。
> 下一步（`docs/PROCESSING_FLOW.md` §12）：通道间的整数样本移位与 `scrunch`（`-K`）、卷积与滤波器组的 Nyquist 输入，然后是 dspsr
> 兼容前端与 `--flow` 解析器、作业池（`--threads`）、读 DADA 环形缓冲的 `RingSource`（jue 写入的环）、CUDA 后端。
