# Phasotron 处理流程设计：流程即数据

> 本文只回答一个问题：**Phasotron 的处理流程应该长什么样，才能优雅、简单、强大——
> 很多操作可以抽象，并且流程可以只由命令行定义。**
>
> - 架构、后端与 PSRFITS 细节见 [DESIGN.md](DESIGN.md)、[DETAILED_DESIGN.md](DETAILED_DESIGN.md)；
>   选项拼写见 [CLI_COMPAT.md](CLI_COMPAT.md)。
> - 数据源只有两类：**文件**和 **DADA 环形缓冲**。jue 是上游往环里写数据的程序；对 Phasotron 来说，
>   「读 jue 写的环」和「读 DADA 基带文件」是同一条处理路径，差别只有一个能力位（§8）。
> - dspsr 源码依据取自 `source/dspsr` 快照。

---

## 0. 结论

一句话：**把流程从代码里的指针变成数据。**

```text
命令行 ──► Flow（做什么）──► Plan（怎么做）──► Runtime（去做）──► PSRFITS
```

| 目标 | 含义 | 检验标准 |
|---|---|---|
| 优雅 | 全系统只有 5 个名词、2 个动词；dspsr 的 `When::{Before,During,After}`、各算子自带的输入缓冲、`get_delay_time()` 特例都是同一套契约的自然结果 | 新需求不需要给核心加特例 |
| 简单 | 新增操作 = 写一个 `Node`（两个函数）+ 一行注册；新增输入 = 写一个 `Source`；定义新流程 = 命令行里写一行 | 每种扩展都不需要改已有代码 |
| 强大 | 同一条流程在离线/流式、1/N 线程、CPU/CUDA 下通用；流程可打印、可存档、可复现 | `--threads 8` 与 `--threads 1` 逐位一致 |

---

## 1. dspsr 现状

### 1.1 实际拓扑：一张手工接线的有向图

管线入口 [LoadToFold::construct](../../source/dspsr/Signal/Pulsar/LoadToFold1.C#L109)
（1171 行）和 [DedispersionPipe::construct](../../source/dspsr/Signal/General/DedispersionPipe.C#L81)
（548 行）按选项逐个 `new` 算子、`set_input/set_output`、`operations.push_back`。把指针连线画出来是：

```text
Source(File | DADABuffer) → Unpack
  → [Conv]                      ← convolve_when = Before
  → [InverseFilterbank] → [Filterbank]
  → [Conv]                      ← convolve_when = After（默认）
  → [SampleDelay (-K)]
  → [SpectralKurtosis] ←──────── 第二路输入：上游卷积/滤波器组的 zero-DM 输出
  → Detection → [FourthMoment]
  → Fold #1 … #N                ← 多脉冲星、-sk_fold 时一份输入喂多个 Fold
  → Archiver
```

源码事实：

- **不是线性链**。`-skz` 且做了相干消色散时，卷积/滤波器组额外输出一路未消色散的
  `zero_DM_time_series`，SK 同时吃两路（[LoadToFold1.C:265](../../source/dspsr/Signal/Pulsar/LoadToFold1.C#L265)）——
  一次分叉加一次汇合。`-sk_fold` 在检测前再接一个 Fold（[:243](../../source/dspsr/Signal/Pulsar/LoadToFold1.C#L243)），
  多个 `-E` 时一个输入喂 `nfold` 个 Fold（[:647](../../source/dspsr/Signal/Pulsar/LoadToFold1.C#L647)）。
- **`-F N:D/B` 只是顺序**。`Before` = 先建卷积再建滤波器组，`After` = 反过来
  （[DedispersionPipe.C:190](../../source/dspsr/Signal/General/DedispersionPipe.C#L190)）。
  `During` = 滤波器组 `set_response()`：一次前向 FFT 的频域结果**先乘响应、再做逆 FFT 通道化**
  （[FilterbankEngineCPU.C:276](../../source/dspsr/Signal/General/FilterbankEngineCPU.C#L276)），
  省掉独立卷积的一对 FFT。zero-DM 输出也是在乘响应之前从同一次 FFT 分出来的（[:283](../../source/dspsr/Signal/General/FilterbankEngineCPU.C#L283)）。
- **响应本来就是可乘的**。`append_response()` 把 `Dedispersion`、`Derotation`、`RFIFilter`、
  `DynamicFilter`、`PolnCalibration` 拼成一个核（[DedispersionPipe.C:143](../../source/dspsr/Signal/General/DedispersionPipe.C#L143)）。
- **检查发生在运行期**。算子的输入/状态校验在 `operate()` 时（`vchecks`、各算子的 `transformation()`），
  不是在搭链子的时候（[Transformation.h:214](../../source/dspsr/Kernel/Classes/dsp/Transformation.h#L214)）。
- **流程已经被记录**。每个输出的 `SignalPath` 扩展保存了算子列表（[LoadToFold1.C:690](../../source/dspsr/Signal/Pulsar/LoadToFold1.C#L690)）——
  说明「把流程写进档案」是有先例的。

### 1.2 dspsr 里已有、但没有显式化的三个想法

| 想法 | dspsr 里的形态 | 问题 |
|---|---|---|
| 位置即语义 | `Filterbank::Config::When` + `-F N:D` 解析 + `get_convolve_when()` 三处分支；默认值旁的注释是 `// not good, but the original default`（[FilterbankConfig.C:35](../../source/dspsr/Signal/General/FilterbankConfig.C#L35)） | 用参数表达本该由顺序表达的东西 |
| 响应可乘 | `append_response()` → `ResponseProduct` | 组合规则只存在于构造代码里，用户看不到 |
| 算子有契约 | `minimum_samps_can_process`、`get_delay_time()`、`BufferingPolicy`、`Behaviour{inplace,outofplace}` | 各管一摊：延迟只在 `seek_epoch` 里求和（[SingleThread.C:454](../../source/dspsr/Signal/General/SingleThread.C#L454)），重叠缓冲每个算子自己挂（[:1068](../../source/dspsr/Signal/General/SingleThread.C#L1068) 的 `-overlap` 开关，[LoadToFold1.C:606](../../source/dspsr/Signal/Pulsar/LoadToFold1.C#L606) 注释写着 `// kludge`） |

Phasotron 做的只是把这三件事变成第一公民：**顺序由图表达、响应用乘法组合、契约集中声明并由规划器统一处理。**

### 1.3 必须原样保留的折叠语义

[Fold::fold](../../source/dspsr/Signal/Pulsar/Fold.C#L672) 的核心：

```text
t0 = input.start_time + (idat_start + 0.5) / rate
phi = fract(predictor.phase(t0)) - reference_phase
pfold = 1 / predictor.frequency(t0)
phase_per_sample = (1/rate) / pfold
每样本: phi -= floor(phi); ibin = floor(phi*nbin); phi += phase_per_sample
```

- 块内固定 `pfold` 与 `phase_per_sample`，块首重算；
- `hits[ichan][ibin]` 记录实际累加的样本数，权重 0 的样本不计；
- 输出前按 `hits` 归一化，空 bin 用命中 bin 的均值填充；
- 主头起始 MJD 对齐相位零点（dspsr 只在用预测器折叠时做），子积分 epoch 取积分中点退到 bin 零点起点。

三处有意做得更准，`fold` 的实现（`include/phasotron/ops/fold.hpp`）以此为准：

- 相位不把两个时刻之差压成一个 double，而是整秒与秒的小数部分各自对周期取模。dspsr 以 MJD 0 为参考时刻
  （`-c` 不带 `-cepoch`）时，一个 double 的秒数只能分辨约 1 µs，对毫秒脉冲星在 1024 个 bin 下相当于三分之一个 bin；
  这里没有这个损失。采样率上了 MHz，这 1 µs 就是一两个采样，dspsr 每个 bin 的边界都跟着偏移约一个采样：
  1 MHz、周期 2.048 ms 的 DADA 测试数据（`tests/data/dada`）上，两边默认配置的 profile 在脉冲最陡处相差 1%–8%；
  几十 kHz 的 PSRFITS search 数据上，差别在 16 bit 之下，逐值相同。要与 dspsr 逐值对比，以数据起点为相位零点
  （dspsr `-cepoch start`），两边的档案逐值相同。
- 样本中点恰好落在两个 bin 的边界上时（相差不到 1 ns 或 1e-11 周），归入相位增大方向的那一个 bin，末尾的边界归 bin 0，
  与窗口怎样划分无关。dspsr 多数情况也归上面，但取决于舍入：同一组数据带不带 `-cepoch`，边界样本的归属不同。
  黄金数据上两边由此产生的差别只有 `-cepoch` 时 600 个边界样本里的第一个。
- 子积分的时间戳按折叠所用的参考相位取整。dspsr 常周期折叠时恒按 MJD 0 的相位取整，带 `-cepoch` 时与折叠本身的相位
  不一致，时间戳差一个周期。中点离下一个 bin 零点起点不到 1 ns 或 1e-11 周时记在该起点上：周期整除子积分的长度时中点
  正落在起点上，该记在原地还是提前一个周期不应由舍入决定。

这些属于 `fold` 节点的内部实现（[DETAILED_DESIGN.md §7](DETAILED_DESIGN.md)），不因流程模型而改变。

### 1.4 应当继承的优点

| 优点 | 具体表现 | 在 Phasotron 中的位置 |
|---|---|---|
| 科学正确性 | 多年真实观测验证的 DSP 链路 | 各节点的数值内核逐条移植，黄金数据对标 |
| 操作与实现分离 | `Operation` / `Engine` | `Node::contract` / `(algorithm, backend)` 实现 |
| 折叠语义完整 | hits/权重/相位/时间对齐、部分积分 | `fold` 节点 |
| 格式覆盖广 | PSRFITS/SIGPROC/DADA/UWB 等 | `Source` 注册表 |
| CPU/GPU 双路径 | 热点算子有 CUDA 版 | 后端注册表 |
| FFT 基准驱动 | `-Z`/`-fft-bench` | `--fft-backend` + 基准表 |
| CLI 实用 | `getopt_long_only` | 兼容前端 |
| 流程可追溯 | `SignalPath` 写入输出 | `Plan` 写入 `HISTORY` |

---

## 2. 核心模型：5 个名词、2 个动词

```text
 命令行 ──►  Flow   ──►   Plan    ──►  Runtime ──► 结果
 (说什么)   (做什么)      (怎么做)     (去做)       (可复现)
```

| 名词 | 回答的问题 | 内容 | dspsr 对应物 |
|---|---|---|---|
| `Signal` | 流动的是什么 | 数据块 + 类型 + 元数据 + 绝对样本区间 | `BitSeries`/`TimeSeries`/`PhaseSeries` + `Observation` |
| `Node` | 一步做什么 | 端口 + 契约 + 实现 | `Operation` + `Transformation` + `BufferingPolicy` + `Engine` |
| `Flow` | 整体做什么 | 节点与连线的声明，纯数据 | `construct()` 函数里的手工指针 |
| `Plan` | 具体怎么做 | 实例化后的图 + 窗口几何 + 后端绑定 + 子积分表 | 无（散落在各算子的 `prepare`） |
| `Runtime` | 执行 | 作业池、有序归约、写出 | `SingleThread`/`MultiThread`/`InputBufferingShare`/`UnloaderShare` |

两个动词，每个节点只需要实现它们：

```cpp
Contract contract(const SignalType& in, Observation& meta) const;   // 规划期：纯函数，不碰数据
void     process(const Signal& in, Signal& out, Context& ctx);     // 运行期：只依赖输入窗口
```

`meta` 进来时描述输入，节点改写它来描述自己的输出（`detect` 改 `state`，`filterbank` 改频率轴），其余原样传下去。

dspsr `Signal/General` 与 `Kernel/Classes` 里几十个操作类，归并后是 **4 类节点、十来种节点、5 种响应**（§4.3）。

---

## 3. `Signal`：类型化的数据

```cpp
enum class Domain { Raw, Baseband, Detected, Folded };   // Folded 也用于子积分「慢流」

struct SignalType {
  Domain     domain;
  DType      dtype;        // Raw: nbit + 编码；其余 float32
  TimeLayout layout;       // 时间域: FPT | TFP
  int        nchan, npol, ndim;
  Rational   rate;         // 相对源采样率
};

struct Window { std::uint64_t begin, end; };   // 有效区，绝对样本序号

struct Signal {
  SignalType        type;
  Window            window;      // 有效区
  Mjd               epoch;       // 有效区第一个样本开始的时刻
  const Observation* observation;// 频率轴、起始时刻、源名、DM……
  const RawPacking*  raw;        // 仅 Raw：字节怎样编码样本（每行的 DAT_SCL/OFFS）
  uint64_t          history;     // 有效区之前可读的样本数，恒等于节点的 lookback
  BufferRef         data;        // 非拥有
  BufferRef         weights;     // uint16，每样本每 (pol, chan) 平面一个；0 = 无效；可以为空
};
```

- **类型是规划期的「静态类型」**：每个端口都有 `SignalType`，规划器沿图做符号传播，类型不匹配在启动时报告。
- **布局沿用 dspsr 的结论**：基带用 `FPT`（每通道时间连续，便于 FFT），检测后用 `TFP`。
  需要转换时由规划器插入 `transpose` 节点，节点自己不转布局。
- **`sample(i)` 以有效区起点为 0，`i` 一直可以取到 `-history`**。流刚开始时那些槽位是补出来的零、权重 0。
  节点因此永远按同一种方式访问历史，不需要知道自己处在流的哪个位置。
- **时间挂在信号上**：`epoch` 是有效区第一个样本的时刻，`sample_rate_hz()` 由 `Observation::rate_hz` 与
  `type.rate` 相乘得到，于是任意样本的时刻是 `epoch + i / rate`。运行时按契约里的 `delay` 顺流推算 `epoch`，
  节点不需要知道上游有没有延迟。
- Raw 域的 `Signal` 里 `data` 指向原始字节、`type` 描述位布局；行级 `DAT_SCL/OFFS` 由 `RawPacking` 给出，
  连同样本内的取值次序（`RawOrder`：PSRFITS 按极化、通道次快存放，这正是 dspsr 读取的次序），
  随第一个 Reader 落地（PSRFITS search，见 [DETAILED_DESIGN.md §4.3](DETAILED_DESIGN.md)）。
- 观测元数据（频率轴、起始时刻、已施加的 DM）是 `Observation`（`core/observation.hpp`）：规划期是 `contract()` 的第二个参数，
  运行期挂在 `Signal` 上。

---

## 4. `Node`：一个契约覆盖所有操作

### 4.1 契约

```cpp
struct Contract {
  SignalType out;        // 由输入类型推出
  uint64_t   lookback;   // 产出一个输出样本，还需要多少个更早的输入样本
  Rational   ratio;      // 输出样本数 / 输入样本数
  uint64_t   alignment;  // 窗口起点（绝对输入样本序号）必须整除的数
  uint64_t   min_window; // 一次 process 的最小输入样本数
  double     delay;      // 输出相对输入的时间延迟（秒）
  Space      space;      // 期望的内存空间：Host / Device
  WeightRule weights;    // PassThrough | Dilate | Recompute | Drop
};
```

全体节点遵守**同一条规则**：

> 输出窗口只取决于输入窗口的内容和它的绝对位置。节点不读全局状态，不依赖自己被调用的次数或顺序
> （`reset()` 除外）。

这一条规则直接换来三样东西：任意并行（窗口互不依赖）、可重放（存下窗口就能复现）、可单测（喂一个窗口即可）。

节点接口就两个函数，外加两个默认为空的钩子：

```cpp
class Node {
 public:
  virtual Contract contract(const SignalType& in, Observation& meta) const = 0;  // 规划期；类型不合适时抛 TypeMismatch
  virtual void     process(const Signal& in, Signal& out) = 0;  // 运行期；只写 out 的有效区
  virtual void     reset() {}                                   // 间隙或 seek 之后
  virtual void     finish() {}                                  // 最后一个作业之后，例如交出部分积分
};

class ReduceNode : public Node {            // 运行时保证按流序喂给它
  virtual void accumulate(const Signal& in) = 0;
};
```

权重不需要节点自己传播：运行时按契约里的 `WeightRule` 在 `process()` 之后统一处理
（`PassThrough` 原样照抄，`Dilate` 取输出所依赖的全部输入样本权重的最小值，`Recompute` 留给节点，`Drop` 丢弃）。
`prepare()` 与 `Context`（暂存内存、设备流）随后端一起加入。

### 4.2 节点契约一览

下表是设计取值，实现时以各自的 `contract()` 为准。「dspsr 对应」列出被吸收的类。

| 节点 | 类型变换 | lookback | ratio | alignment | 吸收的 dspsr 类 |
|---|---|---|---|---|---|
| `unpack` | Raw → Baseband/Detected | 0 | 1 | 帧长 | `Unpacker` 及其各位数子类 |
| `filterbank(n, [taper], [nfft], [dm])` | 基带 → 多通道基带，采样率降为 1/nfft | 0（带响应时 back·step） | 1/nfft | 块的步长 | `Filterbank`、`TFPFilterbank`、`Apodization`；响应乘在它的 FFT 里时是 `Convolution` |
| `invfb` | 多通道基带 → 基带 | 输入 FFT 重叠 | freq_res·osf | FFT 步长 | `InverseFilterbank`、`InverseFilterbankResponse` |
| `convolve(response)` | 基带 → 基带，输出滞后 back·step − after 个样本 | back·step | 1 | step | `Convolution`、`FIRFilter`、`Response`/`ResponseProduct` |
| `sample_delay` | 不变 | 最大通道延迟 | 1 | 1 | `SampleDelay`、`GeometricDelay`、`DelayStartTime` |
| `detect(mode)` | 基带 → 检测后 | 0 | 1 | 1 | `Detection` |
| `fourth_moment` | 检测后 → 检测后(npol=4) | 0 | 1 | 1 | `FourthMoment` |
| `scrunch(f, p, t)` | 检测后 → 检测后 | t − 1 | 1/t | t | `FScrunch`、`PScrunch`、`TScrunch` |
| `rescale(interval)` | 不变 | interval | 1 | interval | `Rescale`、`ScaleOffset*Calculator` |
| `sk(M)` | 不变（置零被污染的通道） | M − 1 | 1 | 1 | `SpectralKurtosis`、`SKDetector`、`SKMasker` |
| `select(chan, pol)` | 子集/重排 | 0 | 1 | 1 | `FZoom`、`ChanPolSelect`、`PolnSelect`、`Truncate` |
| `transpose` | 仅布局 | 0 | 1 | 1 | （dspsr 中隐式） |
| `fold(bins, schedule, model)` | 检测后 → Folded | 归约 | — | — | `Fold`、`Subint<Fold>`、`TimeDivide`、`CyclicFold` |
| `write(format)` | Folded → ∅ | 汇 | — | — | `Archiver`、`PhaseSeriesUnloader` |

`convolve` 的 step = nfft − before − after，是它每段保留下来的输出数（见 DETAILED_DESIGN §5.3 的实现说明）：窗口只能从
step 的倍数处开始，每段才总是落在流里固定的地方，结果才与作业跨度无关；它的输出依赖所在那一段的全部样本，其中有一部分在输出之后，
所以权重由节点自己给出（`Recompute`），不能套用「往回看 lookback 个样本」的 `Dilate`。

`filterbank` 把每个输入通道分成 nfft = n/输入通道数 个通道（dspsr `-F N`，一个 FFT bin 一个通道）：每 nfft 个样本为一块做 FFT，
一块给出每个通道的一个样本，采样率降为 1/nfft，所以 `ratio` 是 1/nfft。块在流里固定，窗口只能从 nfft 的倍数处开始。一个输出
同样依赖它那一块的全部样本，权重也是 `Recompute`：块完整地落在流里、样本都有效才有效，流末尾不满一块的样本不出输出。
FFT 的第 b 个 bin 是高于输入通道中心 b/nfft 个循环每样本的频率（从 nfft/2 起为负），所以输出通道 s 取第 (s + nfft/2) mod nfft
个 bin（nfft 为奇数时 nfft/2 向上取整），通道按频率沿频带排列，第 0 个在频带起始的边缘上，频率表因此逐通道给出。dspsr 的档案
也是这个次序，它自己的流是 FFT 的次序，写档案时才交换。每个样本是它那一块的 FFT 除以 √nfft，保持功率，时间戳取块的开头。
`taper` 是每块在做 FFT 之前乘的窗（`hanning`、`welch`、`bartlett`，`top_hat` 与默认的 `none` 是不加窗）。
带响应时（`dm`，dspsr 的 `-F N:D`）每通道 `nfft` 个 bin，块长 S·nfft 个样本（S 是每个输入通道分成的通道数），响应在每个通道
自己的频带里、按频率的次序求值（`Channel::centred = false`）。冲激响应前后共 nfilt 个样本，每块留 nfft − nfilt 个输出，输出块相隔
S·(nfft − nfilt) 个输入样本，段的起点回退 ⌈nfilt/(nfft − nfilt)⌉ 步：段不晚于它对应的输入结束，没有输出需要自己之后的样本，
作业跨度再小结果也一样。两个变换都按 1/√长度缩放，功率不变。不给出 `nfft` 时取 dspsr `OptimalFFT::get_nfft`（`simultaneous`）的
规则：一次 S·nfft 点正变换加 S 次 nfft 点逆变换的代价，严格更小才加倍。节点用 `Node::outputs_of` 说一个窗口给整块输出，流末尾
完整的最后一块不缺输出。不带响应的 `nfft`（`-F N:R`）节点能算，`psrfold` 还不给：这台 dspsr 在这种配置下写进档案的通道频率
与数据的位置不符，没有可对标的参考。

dspsr 没有独立的重采样类：降采样是 `Convolution`/`Filterbank` 上的 `downsampling` 开关，只在输入过采样时生效
（[Convolution.h:171](../../source/dspsr/Signal/General/dsp/Convolution.h#L171)）。这正是契约里要有 `ratio` 的原因——
`filterbank`/`invfb`/`convolve` 的 `ratio` 都可以不等于 1，规划器按同一条公式折算窗口。

**响应**（频域函数，只挂在 `convolve`/`filterbank`/`invfb` 上）：`dedispersion(dm)`、`derotation(rm)`、
`rfi_filter(file)`、`invfb_response`、`polcal(db)`。标量响应用 `*` 组合，等价于 dspsr 的 `ResponseProduct`。

### 4.3 四类节点

规划器和运行时只区分四类，其余节点一视同仁：

| 类别 | 形态 | 特殊处理 | 例子 |
|---|---|---|---|
| **Source** | ∅ → Raw（合成源可直接给浮点域） | 提供类型、元数据和能力位 | 文件、DADA 环、dummy |
| **Stream** | 1 个主输入 → n 个输出 | 按契约提供窗口；可并行 | `unpack`、`filterbank`、`convolve`、`detect`、`sk`… |
| **Reduce** | 快流 → 慢流 | 提供子积分边界；在单一上下文里按序执行 | `fold`、`cyclic_fold` |
| **Sink** | 慢流 → ∅ | 串行 | `write(psrfits)`、`write(sigproc)` |

两条简化约束：

- 附加端口（如 `convolve.zero_dm`、`sk.zero_dm`）**与主端口同几何**——同样的窗口、同样的有效区，只是类型可以不同。
  这样整张图只有一条几何轨道。
- 「快流」是逐样本的数据，「慢流」是逐子积分的结果。`Reduce` 是两者之间唯一的桥，慢流上的节点
  （如折叠后的 `tscrunch`）用的还是同一套 `Node` 接口，只是端口类型变成 `Folded`。

### 4.4 实现：算法 × 后端

```text
节点种类(kind) ─── 决定契约，只写一次
  ├── 算法(algorithm)  fft | fir …       决定数值方法
  └── 后端(backend)    cpu | cuda | …    决定在哪里算

NodeRegistry.add("convolve", {
  {"ols",   "cpu",  make<CpuConvolve>()},
  {"ols",   "cuda", make<CudaConvolve>()},
  {"fir",   "cpu",  make<CpuFirConvolve>()},
});
```

- 契约写在节点种类上，CPU 与 CUDA 实现共享，不再各抄一份几何逻辑。
- 某后端缺实现时，规划器在该节点两侧插入 `transfer` 回到 CPU，并在计划里标出来（[DESIGN.md §7](DESIGN.md)）。
  新计算卡只需实现热点节点。
- `Stream` 节点不知道自己运行在离线还是流式、CPU 还是 GPU、哪个线程。

---

## 5. `Flow`：由命令行定义的流程

### 5.1 两个前端，一种 `Flow`

```text
dspsr 兼容选项  -D 12.45 -F 1024 -b 2048 -L 30 ─┐
显式流程字符串  --flow "filterbank(n=1024) | …"  ┼──► Flow ──► Planner
（将来）配置文件                                ┘
```

dspsr 的选项**全部保留**，它是生成 `Flow` 的一个前端（§5.3）；`--flow` 是另一个前端，用于表达
选项模板表达不了的流程，也是调试和文档里的规范写法。**已确认（2026-12-13）：`--flow` 保留为正式前端，语法以 §5.2 为准。**

### 5.2 `--flow` 语法

```ebnf
flow  := path
path  := node { "|" node }
node  := name [ "(" key "=" value { "," key "=" value } ")" ] [ "@" label ]
group := "{" path { ";" path } "}"       % 扇出：各分支共享同一输入，各自以 Reduce 或 Sink 结尾
value := 字面量 | 响应表达式 | "@" label "." port      % 引用上游节点的某个输出端口
```

示例（`source`、`unpack`、`detect`、`write` 由规划器自动补齐，见 §5.4）：

```text
# 1) 最普通的折叠
dedisperse(dm=12.45) | fold(bins=2048, subint=30s, ephemeris=J0437.par)

# 2) 先通道化，再逐通道相干消色散         （= dspsr -D 12.45 -F 1024）
filterbank(n=1024) | dedisperse(dm=12.45) | fold(bins=2048)

# 3) 在通道化的同一次 FFT 里消色散         （= dspsr -D 12.45 -F 1024:D）
filterbank(n=1024, dm=12.45) | fold(bins=2048)

# 4) SK 同时参考未消色散的一路             （= dspsr -D 12.45 -skz）
dedisperse(dm=12.45)@dd | sk(zero_dm=@dd.zero_dm) | fold(bins=2048)

# 5) 一份输入折叠两颗脉冲星               （= dspsr -E A.par -X B.par）
{ fold(ephemeris=A.par) ; fold(ephemeris=B.par) }

# 6) 换一种消色散算法
dedisperse(dm=12.45, method=fir, phase=exact) | fold(bins=2048)
```

`dedisperse(...)` 是 `convolve(response=dedispersion(...), ...)` 的简写；多个响应用 `*` 相乘：
`convolve(dedispersion(dm=10) * derotation(rm=2))`。

### 5.3 兼容前端：dspsr 选项 → `Flow`

选项不再各自驱动代码分支，而是往一个模板的槽位里放节点：

```text
source → unpack → [invfb] → [conv Before] → [filterbank] → [conv After] → [sample_delay]
       → [sk] → detect → [fourth_moment] → fold → write(psrfits)
```

| dspsr 选项 | 放入的节点 / 参数 | 备注 |
|---|---|---|
| `-D dm`、`-do_dedisp` | `conv(dedispersion(dm))` | DM=0 不放 |
| `-F N` / `-F N:B` / `-F N:D` | `filterbank(n=N)`；`B` 在它前面放 `dedisperse`，`D` 写成 `filterbank(n=N, dm)` | 三者是三种运算（§5.5） |
| `-IF N[:D]`、`-dr` | `invfb(...)` | |
| `-K` | `sample_delay(dm)` | 非相干的通道间延迟 |
| `-t-taper`、`-f-taper` | `filterbank(taper=…)` / `conv(taper=…)` | 不是独立节点 |
| `-x`、`-Z`、`-fft-bench` | 卷积的 `nfft` / FFT 后端 | |
| `-R` | `conv(rfi_filter)` | 与 `dedispersion` 相乘成一个核 |
| `-skz`、`-skz*` | `sk(...)`，`zero_dm` 自动绑定上游 | |
| `-d`、`-n`、`-4` | `detect(mode)`、`fourth_moment` | |
| 输入本身已检测（如 filterbank 文件） | 模板退化为 `source → unpack → [sample_delay] → [sk] → fold → write` | 与 dspsr 的 detected 分支一致 |
| `-b/-c/-p/-E/-P/-X/-L/-turns/-s…` | `fold(...)` | 多个 `-E` 生成扇出 |
| `-O/-e/-A/-nsub/-y` | `write(psrfits, ...)` | |

这张表本身就是兼容前端的实现规格：**一个模板 + 一张表**，取代 `construct()` 的手工分支。

### 5.4 规划器的自动补全

| 规则 | 条件 | 插入 |
|---|---|---|
| 解包 | Raw 输出接到非 `unpack` 的输入 | `unpack` |
| 检测 | 基带接到要求 `Detected` 的输入（如 `fold`） | `detect`（形态由 `-d` 决定） |
| 布局 | `FPT`/`TFP` 不匹配 | `transpose` |
| 输出 | `Folded` 输出悬空 | `write(psrfits)` |
| 端口 | 可选输入端口未连接 | 绑定到最近的上游提供者（不唯一则报错） |

前三条与 dspsr 对基带输入的隐式行为一致（它总会加 `Unpacker`、`Detection`、`Archiver`）。补进去的 `detect` 取 dspsr
的默认形态：相干乘积 PP、QQ、Re(PQ)、Im(PQ)，也就是它的 `-d 4`；要别的形态，在流程里写 `detect(mode=...)`。
所有自动插入的节点在
`--print-plan` 里标 `[auto]`，并写入输出的 `HISTORY`；`--strict-flow` 关闭自动补全。

补进去的节点缺参数时，报错说明它是为谁补的、缺的是什么，让人把那个节点写进流程：
`write` 单独接在检测后的数据上，得到 `write#1 takes Folded input, and the fold put in front of it cannot be made:
fold#auto1: missing parameter nbin`。解包和检测没有要人给的参数，所以只有它们能被补全。

### 5.5 化简：`When` 的消失

融合在 `Flow` 上做，在补节点和算几何之前（`Planner::fused`，`Planner::Options::fuse` 关闭）。一条规则按「下游节点的种类、喂它的
节点的种类」登记，改写下游节点的参数，让它把上游的活一起干了、坐在上游原来的位置上；喂它的不必是紧挨着的前一个节点。只在上游
节点**只有这一个读者**时适用（还有别的节点要读它的输出），规则也可以拒绝。融合必须保持流程算的是同一件事：它是用更少的节点
做同一件事的办法，不是换一种运算。已登记的一条（`register_default_fusions`）：

```text
dedisperse(dm1) | dedisperse(dm2)   ≡  dedisperse(dm1 + dm2)     % 相位对色散量是线性的；nfft 须一致，或只给一个
```

通式 `convolve(R1) | convolve(R2) ≡ convolve(R1 * R2)` 的写法随 `--flow` 解析器来。**消色散与滤波器组相邻时不融合**：dspsr 的
三个位置是三种运算，不是同一件事的三种做法。在 `tests/data/dada/baseband_2pol.dada`（DM 10、8 个通道）上量过：在前面时核以
整个频带的中心为参考，各通道对齐；在单 bin 滤波器组之后时，它作用在矩形原型函数漏进来的邻通道成分上，与在滤波器组里面的
电压最大相差 6.2（最大值 10.4）；在里面时每个通道有自己的若干个 bin。所以三者各写各的：

| dspsr | 写法 | 结果 |
|---|---|---|
| `-F N`（After） | `filterbank \| dedisperse` | 逐通道短核卷积，便宜（默认） |
| `-F N:B`（Before） | `dedisperse \| filterbank` | 全带宽长核卷积，以频带中心为参考 |
| `-F N:D`（During） | `filterbank(n, dm)` | 响应乘在滤波器组的 FFT 里，每通道 `nfft` 个 bin，以各通道的中心为参考 |

`psrfold` 就按这张表写。`--print-plan` 的 flow 一行是化简之后的流程。`--dedisp-method fft|fir|pfb` 相应变成：`fft`/`fir` 是
独立 `convolve` 的两种算法，`pfb` 是 `filterbank(n, dm)`。不再需要 `during_transform` 一类开关。

---

## 6. `Plan`：把 `Flow` 编译成可执行计划

### 6.1 规划步骤

```text
1. 解析          选项 / --flow → Flow（节点、连线、参数）
2. 打开源        → 源的 SignalType(Raw) 与 Meta
3. 类型检查      拓扑序传播 SignalType；不匹配即报错；按 §5.4 自动补全
4. 化简          §5.5 的融合规则
5. 几何          合成 lookback / ratio / alignment → 作业窗口（§6.2）
6. 后端绑定      为每个节点选 (algorithm, backend)，按 space 插入 transfer
7. 子积分表      源时长已知 → 预计算全部边界；否则由 fold 节点按需生成
8. 输出 Plan     可打印、可哈希、写入 HISTORY
```

第 3 步的报错带路径，例如：

```text
error[flow]: fold#2 需要 Detected 输入，但上游 sk#1 的输出是 Baseband
  path: source → unpack → conv#1 → sk#1 → fold#2
  hint: 在 sk#1 之后加 detect，或开启自动补全
```

### 6.2 窗口几何

作业（job）是规划器切出的固定长度时间片。设源采样率下的作业跨度为 `J`，节点 `i` 的输入端累计速率为 `r_i`：

```text
第 seq 个作业交给节点 i 的窗口：   [ seq·J·r_i − L_i ,  (seq+1)·J·r_i )
其中有效的输出区间：               [ seq·J·r_i ,  (seq+1)·J·r_i )
```

- `J` 的最小允许值 = 源的 `resolution` 与各节点要求的**最小公倍数**。一个节点的要求是：它的输入样本数
  `J·r_i` 既是整数、又是 `alignment` 的倍数、还是 `ratio` 分母的倍数——三条合成一个数，再折算回源采样率。
  显式给出的 `J` 小于它时向上取整；
- `J` 太小则重叠区重复计算占比高，太大则负载不均、流式延迟高。自动选取的规则（已实现）：
  不低于 `min_window`，且 `J ≥ 20 × 最长回看`（重复计算不超过 5%），再以 65536 个源样本为下限；
  `--job-seconds` 显式指定时只做上面的取整。「作业数 ≥ 4×worker 数」一条要等作业池落地，届时按 worker 数收紧；
- 最后一个作业可以短于 `J`。输出 `j` 对齐输入 `j·q/p`，所以短作业的输出数按这条规则递推，
  链上每个节点得到多少由规划好的比率唯一确定，与作业怎么切无关；输出成块的节点（`Node::outputs_of`）可以把它向上取到整块，
  只有最后一个作业会因此多出输出；
- 源需要向前多读的最大量 = 各路径 `L_i / r_i` 的最大值，规划器算好后交给读取器。

FFT 内部的分块重叠与跨作业的历史是**同一个机制**：节点只声明 `lookback`，运行时统一给窗口。
`-overlap` 因此恒为开启（见 [CLI_COMPAT.md](CLI_COMPAT.md)）。

### 6.3 `--print-plan`

`Plan::describe()` 已经实现。下面是测试链 `boxcar(n=4) | downsample(q=2) | square | histogram(nbin=8, subint=7)`
在作业跨度 16 下的真实输出（玩具节点，见 [tests/unit/toy_nodes.hpp](../tests/unit/toy_nodes.hpp)）：

```text
flow:  boxcar(n=4) | downsample(q=2) | square | histogram(nbin=8, subint=7)
plan:  job = 16 src samples, lookback = 3 src samples
 #  node             in -> out                                       lookback ratio  delay us  window   span      weights
0  boxcar#1         Baseband/FPT[1,1,1] -> Baseband/FPT[1,1,1]      3        1      0         19       16        dilate
1  downsample#1     Baseband/FPT[1,1,1] -> Baseband/FPT[1,1,1]      0        1/2    0         16       8         dilate
2  square#1         Baseband/FPT[1,1,1] -> Detected/FPT[1,1,1]      0        1      0         8        8         passthrough
3  histogram#1      Detected/FPT[1,1,1] -> Folded/FPT[1,1,1]        reduce
```

`window` 是每个作业节点拿到的输入样本数（含历史），`span` 是它产出的样本数，`delay us` 是这一级的输出滞后源多少微秒
（含前面各级的延迟）；规划器自动插入的节点标 `[auto]`。同一份 DADA 基带文件加上相干消色散
（`psrfold --print-plan -b 64 -c 0.002048 -D 10 -o x.ar baseband_2pol.dada`）：

```text
flow:  dedisperse(dm=10) | fold(nbin=64, period=0.002048, subint=60) | write(...)
plan:  job = 65632 src samples, lookback = 224 src samples
 #  node             in -> out                                       lookback ratio  delay us  window   span      weights
0  unpack#auto1 [auto]Raw[8bit,1,2,2] -> Baseband/FPT[1,2,2]          0        1      0         0        65632     passthrough
1  dedisperse#1     Baseband/FPT[1,2,2] -> Baseband/FPT[1,2,2]      224      1      208       65856    65632     recompute
2  detect#auto2 [auto]Baseband/FPT[1,2,2] -> Detected/FPT[1,4,1]      0        1      208       65632    65632     recompute
3  fold#1           Detected/FPT[1,4,1] -> Folded/FPT[1,4,1]        reduce
4  write#1          Folded/FPT[1,4,1] -> Folded/FPT[1,4,1]          sink
```

这里 nfft = 256、每段丢弃 32 个样本，所以 step = 224：作业跨度取整到 224 的倍数，输出滞后 208 µs，检测一级继承这个延迟。
先分成 8 个通道再消色散（`psrfold --print-plan -F 8 -D 10 -b 64 -c 0.002048 -cepoch start -L 1 -o x.ar baseband_2pol.dada`）：

```text
flow:  filterbank(n=8) | dedisperse(dm=10) | fold(nbin=64, period=0.002048, subint=60) | write(...)
plan:  job = 65568 src samples, lookback = 48 src samples
 #  node             in -> out                                       lookback ratio  delay us  window   span      weights
0  unpack#auto1 [auto]Raw[8bit,1,2,2] -> Baseband/FPT[1,2,2]          0        1      0         0        65568     passthrough
1  filterbank#1     Baseband/FPT[1,2,2] -> Baseband/FPT[8,2,2]      0        1/8    0         65568     8196      recompute
2  dedisperse#1     Baseband/FPT[8,2,2] -> Baseband/FPT[8,2,2]      6        1      40      8202     8196      recompute
3  detect#auto2 [auto]Baseband/FPT[8,2,2] -> Detected/FPT[8,4,1]      0        1      40      8196     8196      recompute
4  fold#1           Detected/FPT[8,4,1] -> Folded/FPT[8,4,1]        reduce
5  write#1          Folded/FPT[8,4,1] -> Folded/FPT[8,4,1]          sink
```

滤波器组之后每通道只剩 125 kHz 的带宽，消色散的冲激响应短了 8 倍：nfft = 256 变成 8，每段留 6 个输出，`dedisperse` 的 lookback
是它自己输入（125 kHz）上的 6 个样本，折算到源样本是 48，作业跨度取整到 48 的倍数。这一级的 `delay us` 是累计的 40 µs。
把消色散放进滤波器组的 FFT 里（`psrfold --print-plan -F 8:D -D 10 …`）就是一个节点：

```text
flow:  filterbank(dm=10, n=8) | fold(nbin=64, period=0.002048, subint=60) | write(...)
plan:  job = 65568 src samples, lookback = 48 src samples
 #  node             in -> out                                       lookback ratio  delay us  window   span      weights
0  unpack#auto1 [auto]Raw[8bit,1,2,2] -> Baseband/FPT[1,2,2]          0        1      0         0        65568     passthrough
1  filterbank#1     Baseband/FPT[1,2,2] -> Baseband/FPT[8,2,2]      48       1/8    40        65616    8196      recompute
2  detect#auto2 [auto]Baseband/FPT[8,2,2] -> Detected/FPT[8,4,1]      0        1      40        8196     8196      recompute
3  fold#1           Detected/FPT[8,4,1] -> Folded/FPT[8,4,1]        reduce
4  write#1          Folded/FPT[8,4,1] -> Folded/FPT[8,4,1]        sink
```

每通道 8 个 bin，块长 64，冲激响应前后各 1 个样本：每块留 6 个输出，相隔 48 个输入样本，回看 48；输出滞后 1·6 − 1 = 5 个输出样本，
即 40 µs，与上面分两步时相同（两者都消色散到各通道的中心），但两者不是同一个运算（§5.5）。`span` 的 8196 是 65568/8 向上取到 6 的倍数。
后端绑定（`space`、`impl` 两列）、worker 数和耗时随对应功能加入。

这份输出同时是：用户的确认界面、bug 报告的附件、以及写进 `HISTORY` 的溯源记录。

---

## 7. `Runtime`：并行纯前缀 + 有序串行归约

### 7.1 执行模型

```text
            ┌───────────── 可并行、乱序完成、纯函数 ─────────────┐   ┌──── 串行、按 seq 有序 ────┐
Source ─►   job 0 ─► 快流节点（按拓扑序依次执行）─► 结果 0 ─┐
            job 1 ─► …                                ─► 结果 1 ─┤► 重排 ─► Reduce ─► 慢流节点 ─► Sink
            job 2 ─► …                                ─► 结果 2 ─┤  缓冲     (fold)              (write)
            …  由 N 个 worker 抢占，每个 worker 一套缓冲 ──────┘  （按序取）
```

- **一个作业全程在同一个 worker 里跑完**：快流节点之间不跨线程、不加锁、没有队列。
- **`Reduce` 永远按 `seq` 顺序累加**。结果先进入一个容量等于 worker 数的重排缓冲，再按序交给 `fold`。
- 不采用「每个节点一个线程」的流水线：吞吐受最慢节点限制，且重叠状态要在节点间传递。

### 7.2 为什么结果是确定的

```text
结果 = f (输入字节, 源元数据, Flow, 作业几何 J, 相位模型, 后端)
```

线程数、设备数、调度顺序都不出现在这个函数里：每个作业的输出只取决于它的窗口，累加顺序固定为 `seq`。
因此 `--threads 1/4/16` 的输出逐位相同，dspsr 里「克隆 Source + `InputBufferingShare` + `UnloaderShare`」
这套机制整体不再需要。

唯一的例外是多设备折叠：每台设备各自有序累加，子积分结束时按设备序合并。设备数固定时逐位可重复，
但 1 台与 2 台的结果在浮点末位可能有差异。

### 7.3 源的两种读取方式：只差一个能力位

| 源的能力 | 读取方式 |
|---|---|
| `seekable`（文件） | worker 自己读自己作业的窗口（`pread`，线程安全），读与算天然重叠 |
| `sequential_only`（环） | 一个读线程按序填满有界队列；分发器保留前一个块的引用，直到依赖它的作业全部完成 |

节点、`fold`、`write` 完全不知道自己在哪种模式下工作。

### 7.4 流的边界

| 情况 | 处理 |
|---|---|
| 流开始 | 第 0 个作业的历史区补零并置权重 0；被污染的边缘样本不参与折叠。输入本身不带权重时，回看的节点和权重为 `Recompute` 的节点从这里起给这条流带上权重（其余样本都是 1），前者开头的输出依赖补出来的零，后者要说出哪些输出它没能做出来；DADA 文件这样的源也一样 |
| 流结束 | 最后一个作业允许短窗口；权重 0 的尾部不折叠；写出最后一个（部分）子积分 |
| 间隙（环丢块、文件截断） | 调用整条链的 `reset()`，清空历史；记入指标与 `HISTORY`；受影响子积分按实际 `hits` 归一化 |
| SIGINT | 停止派发，等在途作业完成，写出已完成和部分子积分，退出码 130 |
| 新的头（环的下一个 transfer） | 头变化则重新规划（类型、几何），头不变则沿用 |

### 7.5 线程与设备

| 配置 | worker | 折叠位置 |
|---|---|---|
| `--threads N` | N 个主机线程 | 主线程，单一累加器 |
| `--cuda 0` | 设备 0 上的若干 stream | 该设备一条专用有序 stream，子积分结束时 D2H |
| `--cuda 0,1` | 每设备若干 stream，作业轮转分片 | 每设备一个累加器，结束时按设备序合并 |
| `--threads 4 --cuda 0` | 4 主机线程 + GPU stream | 设备上的结果 D2H 后交给主线程的同一累加器 |

节点内部默认单线程，避免 `N × OpenMP` 超订；需要时用 `--inner-threads M`。显存由 `--max-device-mem` 限制，
规划器按「每 worker 的窗口总字节数 × worker 数」预估。

---

## 8. `Source`：文件与环是同一种东西

```cpp
struct SourceCaps {
  bool     seekable;         // 任意线程可读任意区间
  bool     sequential_only;  // 只能由一个线程按序读
  Space    native_space;     // Host / HostPinned / Device
  uint64_t resolution;       // 最小寻读粒度（样本）
};

class Source {
 public:
  virtual const SignalType&   info() const = 0;              // 头 -> SignalType(Raw) + Observation
  virtual const Observation&  observation() const = 0;
  virtual SourceCaps          caps() const = 0;
  virtual bool         read(uint64_t sample, uint64_t nsamp, Signal& raw) = 0;   // 同时给出 window 与 epoch
};
```

| | 文件（PSRFITS/SIGPROC/DADA 文件） | 环（DADA ring，由 jue 写入） |
|---|---|---|
| 实现 | `FileSource` + 格式插件 | `RingSource` |
| `seekable` / `sequential_only` | 是 / 否 | 否 / 是 |
| 头 | 文件头，打开时读一次 | ASCII 头，每个 transfer 的开始读 |
| 帧对齐 | 文件系统保证 | 块尾的半帧并入下一块 |
| 时长 | 已知 → 子积分表可预计算 | 未知 → 按需生成 |
| 丢块/中断 | 截断 | `was_dropped()` / `set_interrupt()` |
| 内存 | 主机 | 主机或设备（零拷贝或 pinned + H2D） |

文件的实现：`open_file_source(path)` 依次用 `PsrfitsSearchSource::probe`、`DadaFileSource::probe` 试探，都不是就报
`UnsupportedFormat`。DADA 文件的头按 dspsr 的 `ASCIIObservation` 读成 `Observation` 与 `RawPacking`，解包交给 `unpack`
（[DETAILED_DESIGN.md §4.5](DETAILED_DESIGN.md)）。读文件与读环只差一个读字节的函数，ASCII 头是同一个读取器。

环的实现细节（jue 的 `DataBlockRead` 接口、描述符判定顺序、元数据约定、设备环）见
[DESIGN.md §5.2](DESIGN.md)。整个系统里只有 `RingSource` 一个类知道 jue 的存在。

---

## 9. 扩展方式

| 想扩展什么 | 需要写什么 | 需要改什么已有代码 |
|---|---|---|
| 一种操作 | 一个 `Node` 子类（`contract` + `process`）+ 一行 `NodeRegistry.add` | 无 |
| 一种算法 | 同一节点的另一个实现，注册为新的 `algorithm` | 无 |
| 一种计算卡 | `Context` 实现 + 热点节点的实现，注册为新的 `backend` | 无（冷门节点自动回退 CPU） |
| 一种输入格式 | 一个 `Source`（+ 对应的 `unpack` 参数） | 无 |
| 一种输出 | 一个 `Sink` | 无 |
| 一种相位模型 | 实现 `phase(t)`，注册名字 | 无 |
| 一条新流程 | 命令行一行 `--flow`，或往兼容模板加一个槽位 | 模板表加一行 |

有意的边界：**需要全局信息的操作**（例如整文件带通估计、两遍处理）不是窗口函数，本模型不直接支持。
留给后续的扩展方式是在契约里加 `requires_prescan`，由规划器插入一个预扫描阶段，不进入第一版。

---

## 10. 相对 dspsr 的提升

| dspsr 现象 | 根因 | 本设计 |
|---|---|---|
| `LoadToFold1.C`（1171 行）与 `DedispersionPipe.C`（548 行）里的手工接线 | 流程是指针，不是数据 | `Flow` 是可打印、可序列化的数据 |
| 非法组合跑到那个算子才报错 | 没有规划期类型检查 | 端口类型 + 符号传播，启动即报错并给出路径 |
| `When::{B,D,A}`、`during_transform` 等开关 | 用参数表达顺序 | 位置即语义；`During` 是带响应的 `filterbank` |
| 每个算子各挂 `BufferingPolicy`，`// kludge` | 重叠逻辑分散 | 节点声明 `lookback`，运行时统一给窗口 |
| 时间延迟只在 `seek_epoch` 里求和 | 契约不完整 | `delay` 进契约，规划器统一合成时间轴 |
| `InputBufferingShare`/`UnloaderShare`/克隆 Source/`OperationThread` | 并行与数据流耦合 | 窗口纯函数 + 有序归约，`--threads` 不改变结果 |
| 每个算子一套 CPU/CUDA `Engine`，几何逻辑抄两遍 | 节点定义与后端绑死 | 契约写一次，`(algorithm, backend)` 注册 |
| H2D/D2H 隐式散落在各 `Engine` | 没有驻留规划 | 规划器按 `space` 插入 `transfer`，计划里可见 |
| 文件与 `DADABuffer` 两套路径 | 源接口带模式 | `Source` + 能力位，只有读取方式不同 |
| 调试靠 `cerr` 和静态 `verbose` | 没有结构化的计划与指标 | `--print-plan`、节点级耗时/字节指标 |

其余工程层面的提升（独立构建、原生 PSRFITS writer、无全局业务状态、结构化日志）见
[DESIGN.md](DESIGN.md)，与本模型正交。

---

## 11. 取舍与风险

| 取舍 | 说明 | 对策 |
|---|---|---|
| 无状态窗口有重复计算 | 每个作业要多算一段 `lookback`，占比约 `L/J` | `J` 默认控制在 5% 以内；流式模式下这段来自上一个块，不额外读 |
| 逐节点整块处理 | 每个节点完整访存一遍，不如手工融合的内核快 | dspsr 也是逐算子处理；融合规则可按需增加，但必须是同一件事的另一种做法（§5.5） |
| 自动补全可能掩盖笔误 | 用户漏写 `detect` 不会报错 | `--print-plan` 全量展示并写入 `HISTORY`；`--strict-flow` 关闭 |
| 与 dspsr 不是逐位一致 | 作业边界与 dspsr 的块边界不同，浮点累加顺序不同 | 验收用逐 bin 相对误差（[DESIGN.md §11](DESIGN.md)） |
| 流起点的边缘样本 | 第一个作业没有历史数据，被补零污染的边缘样本权重置 0、不参与折叠；dspsr 此处依赖各算子自身的补零行为 | 用黄金数据量化两者差异并记录，不预设数值 |
| DSL 的表达力有边界 | 需要全局信息的操作不是窗口函数 | `requires_prescan` 扩展位，第一版不做 |

---

## 12. 落地顺序

每一步结束都有可运行、可验证的东西：

1. **模型骨架**（已完成）：`Signal`/`SignalType`、`Node` 接口、用 C++ 手工搭的 `Flow`、规划器的类型检查与几何、
   单线程 `Runtime`。
2. **最小闭环**（已完成）：`FileSource`（PSRFITS search）→ `unpack` → `detect` → `fold` → `write(psrfits)`，
   前端 `psrfold`。与 dspsr 同配置对比（无消色散的检测后数据，30 s、12500 Hz、64 通道，1 极化与 2 极化各一份，
   `-b 64 -c 0.1 -L 10`）：`DATA`、`DAT_SCL`、`DAT_OFFS`、`DAT_WTS`、`TSUBINT`、`PERIOD` 逐值相同，
   `OFFS_SUB` 相差不超过 3e-7 s，是 dspsr 取中点自身的舍入；63 个 bin 时两份都完全相同。
   带 `-cepoch` 时只有首个子积分里一个边界样本的归属不同（§1.3），档案里随之有 188/12288 与 495/24576 个值不同，
   都在那个样本所在的两个 bin 和缩放因此改变的 profile 里；时间戳的差别也见 §1.3。
3. **卷积族**：`convolve` + `dedispersion`、`filterbank`、融合规则、`--print-plan`。
   与 dspsr 默认配置逐 bin 对标。
   进度：**DADA 基带文件源**已完成（`DadaFileSource`、`open_file_source`；`psrfold` 直接读 DADA 文件，规划器补上解包和
   检测）。解包结果与 `dspsr -dump Detection` 逐位相同：8-bit 2 极化复数、4-bit 2 极化复数、8-bit 1 极化 Nyquist 与
   Analytic、声明为 OffsetBinary 的文件、奇数字节的 4-bit 文件。以数据起点为相位零点折叠，`tests/data/dada` 上的档案与
   dspsr 逐值相同（§1.3 说明了为什么不用默认的 MJD 0）。`--print-plan` 已有，并列出每级的延迟。
   **`convolve` 与 `dedispersion`** 已完成（`psrfold -D`）：与 dspsr 切出同样的 FFT 段，所以电压逐样本相同。对
   `tests/data/dada/baseband_2pol.dada`（1 MHz、1420 MHz、带宽 −1 MHz），`dspsr -D 10` 取 nfft = 256、每段留 224 个输出，
   Phasotron 的输出与它 `-dump Detection` 留下的电压（每八个样本留一个，含每段两端）相差不超过 3e-7（相对最大值），
   换四种作业跨度逐位相同；`-D 40` 时 dspsr 的规则取 nfft = 1024、每段留 896 个，同样一致。把文件截成作业段的整数倍
   （65184 与 64512 个样本），两者折叠的是同一批样本，档案的 `DATA`、`TSUBINT`、`PERIOD` 相同（256 个 16-bit 值里有 2 个
   相差一步，是两个 FFT 库的舍入）。与 dspsr 的差别都有来历：dspsr 的相干消色散把电压放大了 √nfft 倍（它只把响应除以
   √nfft，而两个不归一化的变换需要 1/nfft），Phasotron 保持单位增益，所以 `DAT_SCL`、`DAT_OFFS` 是它的 1/nfft；
   dspsr 的流从 16 µs 处开始、没有无效样本，`DAT_WTS` 是 1，Phasotron 的子积分从数据起点算起，`DAT_WTS` 是有效样本所占的比例；
   时间戳的算法不同（§1.3）。
   **`filterbank`** 已完成（`psrfold -F N`、`-t-taper`）：`dspsr -F 8 -D 0` 把文件的 1 MHz 分成 8 个 125 kHz 的通道，每 8 个样本留 1 个，
   Phasotron 的输出与它 `-dump Detection` 留下的电压（每 64 个样本留 1 个，首尾各 64 个，加 Hanning 窗的一份也一样）相差不超过
   1e-7（相对最大值），换四种作业跨度逐位相同。dspsr 的流按 FFT 的 bin 排通道，写档案时换成按频率的次序，Phasotron 直接按频率出：
   档案的 `DAT_FREQ`（1420.5 起每通道 −0.125 MHz）与它的逐位相同。折叠出的档案 `DATA` 在 2048 个 16-bit 值里有 5 个相差一步
   （Hanning 窗时 2 个），`TSUBINT`、`DAT_WTS` 相同；把文件截成 65530 个样本（8191 块零 6 个样本）时也一样，只是 dspsr 的流只有
   整块、`DAT_WTS` 是 1，Phasotron 的末块无效、`DAT_WTS` 是 8191/8192。`-F` 与 `-D` 同用（滤波器组之后逐通道卷积）时的电压和档案
   不与它对标：这台机器上的 dspsr 在多通道、以 DC 为中心的输入上把消色散核转了半个通道（`Response::swap_as_needed` 先为
   `dc_centred` 转 −nfft/2、再为双带输入交换两半，两者互相抵消），它的 dump 与按频带次序的核的模型相差 6e-5、与数据的次序相差
   0.2–0.3；Phasotron 的核按数据的次序（见 DETAILED_DESIGN §5.4）。
   **消色散在滤波器组里**（`psrfold -F N:D`，`filterbank(n, dm)`）已完成。dspsr 的三个位置是三种运算，所以规划器不把消色散与
   滤波器组合并；它的融合规则（§5.5）目前只有一条：两个 `dedisperse` 相连并成一个（色散量相加）。`dspsr -F 8:D -D 10` 每通道取
   8 个 bin：块长 64、每块留 6 个输出、
   相隔 48 个样本。Phasotron 的输出与它 `-dump Detection` 留下的电压（254 个抽样点，首尾各 64 个）相差不超过 1.4e-7（相对最大值），
   换五种作业跨度逐位相同。它的规则为「同时做」选的 FFT 长度，在跑过的 8 种配置上（1–64 个通道、DM 10–400）给出的输出样本数
   都与 Phasotron 的相同，其中 64 通道、DM 400 时 8 与 16 的代价相等、取短的。折叠出的档案 `DATA` 在 2048 个 16-bit 值里有 22 个
   相差一步（两级 FFT 的舍入），`DAT_SCL` 相差不超过 6e-7，`TSUBINT`、`DAT_FREQ` 相同；dspsr 的流从第一个输出起就有效、`DAT_WTS`
   是 1，Phasotron 的开头另有 6 个输出取自流开始之前、无效，`DAT_WTS` 是 8190/8191。
4. **两个前端**：兼容模板（§5.3）与 `--flow` 解析器；两者生成的 `Flow` 必须逐节点相同。
5. **并行与流式**：作业池（`--threads`）、`RingSource`、CUDA 后端。每加一种执行方式，
   第 2、3 步的对比测试原样重跑。

### 实现状态

| 本文内容 | 代码 | 状态 |
|---|---|---|
| `Mjd`、`DateTime`（三段式时刻，算术与 PSRCHIVE 逐位一致；`Mjd::parse` 把书写的 MJD 读到皮秒） | `include/phasotron/core/time.hpp` | 已完成 |
| `Observation`、`SignalState` | `include/phasotron/core/observation.hpp` | 已完成；`deripple`、PFB 参数待加 |
| `Phase`、`PhasePredictor`、`Polyco`、`PhaseModel`（`include/phasotron/predict/`，库 `phasotron_predict`；相位对远处的参考时刻不丢精度） | `include/phasotron/predict/*.hpp` | 已完成；T2PREDICT、`-E` 星历调用外部工具待实现 |
| `SignalType`、`Signal`（含 `epoch`/`observation`/`RawPacking`）、`Rational`、`Buffer` | `include/phasotron/core/{signal,buffer}.hpp` | 已完成 |
| `Node`（含 `outputs_of`：一个窗口给多少输出）、`ReduceNode`（每完成一个结果就交给下游的汇）、`SinkNode`、`Contract`（含 `delay`）、`TypeMismatch`、`NodeRegistry` | `include/phasotron/ops/node.hpp` | 已完成（尚无 `prepare`/`Context`） |
| `Source` 接口 | `include/phasotron/io/source.hpp` | 已完成 |
| PSRFITS search 读取（`PsrfitsSearchSource`，库 `phasotron_io`，CFITSIO 私有依赖） | `include/phasotron/io/{fits,psrfits_search}.hpp` | 已完成；SIGPROC 文件、`RingSource`、`DAT_WTS` 通道权重待实现 |
| DADA 文件读取（`DadaFileSource`、`open_file_source`，库 `phasotron_io`；头按 dspsr `ASCIIObservation` 读，`RawPacking.levels` 同 `BitTable`；解包结果与 dspsr 通用解包器逐位相同） | `include/phasotron/io/{dada_file,file_source}.hpp`、`src/internal/ascii_header.hpp` | 已完成；2-bit（`TwoBitCorrection`）、1/16-bit、`STATE=Coherence` 待实现 |
| `Flow`（图 + 规范字符串） | `include/phasotron/pipeline/flow.hpp` | 已完成；`--flow` 解析器待实现 |
| `Planner`（类型检查、融合规则 `add_fusion`（默认登记 `dedisperse \| dedisperse`）、自动补全、窗口几何、`describe`；Raw 头节点原位读取；归约节点必须接到汇上） | `include/phasotron/pipeline/plan.hpp` | 已完成；`transpose` 规则、后端绑定、`transfer` 插入待实现 |
| `Runtime`（归约节点的结果按完成顺序送给汇；回看的节点和自己给出权重的节点给不带权重的流带上权重；输出数问节点 `outputs_of`） | `include/phasotron/pipeline/runtime.hpp` | 单线程已实现；作业池、多设备、`reset()` 调用点待实现 |
| `unpack`（1/2/4/8/16-bit，`RawOrder`，`scloffs`，2-bit 非线性表；与 dspsr `FITSUnpacker` 逐值一致） | `include/phasotron/ops/unpack.hpp` | 已完成 |
| `detect`（intensity/ppqq/pp/qq/power/coherence/stokes；与 dspsr `Detection` 逐位一致） | `include/phasotron/ops/detect.hpp` | 已完成 |
| 节点注册表、默认转换与默认融合规则（`register_builtin_nodes`、`register_default_converters`、`register_default_fusions`） | `include/phasotron/ops/registry.hpp`、`include/phasotron/pipeline/defaults.hpp` | 已完成 |
| `fold`（常周期或 polyco；子积分按秒或按周数划分；`Profiles`、`FoldMeta`；与 dspsr `Fold` + `TimeDivide` 一致） | `include/phasotron/ops/fold.hpp` | 已完成；`-y`（未完成的子积分也写出）待实现 |
| PSRFITS FOLD 写出（`PsrfitsArchiveWriter`，库 `phasotron_io`；主头、`HISTORY`、`SUBINT`，16-bit 或 float32，逐值同 dspsr） | `include/phasotron/io/psrfits_archive.hpp` | 已完成；`LST_SUB` 等可选列、`PSRPARAM`/`POLYCO` 扩展、输出命名约定待实现 |
| `write`（`WriteArchive : SinkNode`；`file`、`command`、`float32`、`overwrite`、`Lmin`） | `include/phasotron/ops/write.hpp` | 已完成 |
| `psrfold`（最薄的前端：命令行变成 `filterbank | dedisperse | fold | write` 的 `Flow`） | `apps/psrfold.cpp` | 已实现 `-b -c -D -E -cepoch -L -Lepoch -Lmin -o -O --float32 --print-plan -v -F -t-taper`，读 PSRFITS search 与 DADA 文件，
`-cepoch`、`-Lepoch` 接受 MJD 或 `start`；`-D` 只对电压相干消色散，检测后的数据上报错并说明 `-K` 未实现；`-F N` 在检测前分通道，消色散默认放在它之后（`-F N:B` 放在之前，`-F N:D` 写成 `filterbank(n, dm)`），频率分辨率报「未实现」；其余选项随 `--flow` 解析器来 |
| FFT（`phasotron::fft`：内置 PocketFFT，或 `PHASOTRON_WITH_FFTW3=ON` 时 FFTW3f；正变换求和、逆变换乘 1/n） | `src/internal/fft.hpp`、`src/ops/fft.cpp`、`third_party/pocketfft/` | 已完成 |
| `convolve`（`Convolve`：频域重叠保留法，段与 dspsr 对齐；`alignment` = step，`lookback` = back·step，输出滞后 back·step − after，权重 `Recompute`）、`Response`/`Dedispersion`（`Channel`、`Impulse`；相位同 dspsr `build_compute`，nfft 同 `optimize_fft.c`） | `include/phasotron/ops/{convolve,response}.hpp`、`src/ops/{convolve,response}.cpp` | 已完成，只收复数电压（Nyquist 输入、`derotation`、`rfi_filter`、响应的 `*` 乘积随 `--flow` 解析器来） |
| `filterbank`（`Filterbank`：一块样本做 FFT，通道按频率排列；不带响应时一个 bin 一个通道，`alignment` = 块长，`ratio` = 1/nfft；带响应时每通道 nfft 个 bin，响应乘在块的 FFT 里，`alignment` = 步长，`lookback` = back·步长；权重都是 `Recompute`；taper 同 dspsr `Apodization`；`nfft` 的规则在 `src/internal/fft_length.hpp`，与卷积共用） | `include/phasotron/ops/filterbank.hpp`、`src/ops/filterbank.cpp` | 已完成，只收复数电压（Nyquist 输入待实现；不带响应的 `nfft` 节点能算，`psrfold` 还不给） |
| 附加端口（`zero_dm`）、汇合 | — | 待实现（当前每个节点一个主输入） |

测试：`tests/unit/test_flow.cpp`（`ctest -R flow_model`）、`tests/unit/test_nodes.cpp`（`ctest -R nodes`；
unpack 逐样本对照 PSRFITS 文件字节，detect 对照 dspsr 公式，含 float32 逐步一致性，自动补全、报错路径）、
`tests/unit/test_fold.cpp`（`ctest -R fold`；逐样本独立实现为参照，覆盖窗口与作业跨度、落在 bin 边界上的样本、子积分的划分、
polyco、权重、汇、PSRFITS 文件）、`tests/unit/test_write.cpp`（`ctest -R write`；每个 bin 的均值都能事先写出的数据，
核对档案头、时间戳、权重、16-bit 与 float32 的数据，再与 dspsr 对两个 8-bit 文件和 DADA 基带文件写出的档案
`tests/data/psrfits/dspsr_8bit_*.ar`、`tests/data/dada/dspsr_baseband_2pol.ar` 逐值对比，对基带文件的两个截段以 DM 10 与 DM 40
相干消色散后与 `tests/data/dada/dspsr_dedispersed_dm*.ar` 对比，分成 8 个通道后（整份文件、加 Hanning 窗、截去末块的 6 个样本）
与 `tests/data/dada/dspsr_filterbank_8*.ar` 对比，消色散放进滤波器组后与 `dspsr_filterbank_8_dm10.ar` 对比），
`tests/unit/test_convolve.cpp`（`ctest -R convolve`；冲激响应事先写出的响应对照逐项求和：FPT/TFP 两种布局、3 通道 2 极化、
无效样本、流末尾不满一段的块、两级卷积、五种作业跨度逐位相同；dspsr `optimize_fft.c` 的 FFT 长度规则；对 `tests/data/dada/dspsr_dedispersed_dm10.f32`
逐样本比较 dspsr 的消色散电压）、`tests/unit/test_filterbank.cpp`（`ctest -R filterbank`；对照逐项写出的离散傅里叶变换：FPT/TFP 两种布局、
1 路进 8 路出与 3 路进 12 路出、无效样本、流末尾不满一块、不带权重的流、四种窗、五种作业跨度逐位相同；单频信号只落在自己的通道里，
通道的频率与它所在的位置一致；对 `tests/data/dada/dspsr_filterbank_8*.f32` 逐样本比较 dspsr 分通道后的电压；消色散在滤波器组里时
对照逐项写出的正变换、核和逆变换：每通道 8、16、32 个 bin，段回退一到三步，两种布局、三个输入通道、Hanning 窗、无效样本，
五种作业跨度逐位相同，流开始与流末尾哪些输出无效逐个核对；dspsr 为「同时做」选的 FFT 长度，8 种配置的输出样本数与它跑出来的一样；
规划器的融合规则：两个、三个 `dedisperse` 并成一个之后与直接写出来的逐位相同、扇出时不融合、`nfft` 不一致时不融合、`fuse` 关闭
时不融合，而消色散与滤波器组相邻时保持分开、三者的输出确实不同）、
`tests/unit/test_flow.cpp` 的融合一节（`ctest -R flow_model`；玩具节点的融合规则：链上的三个并成一个、结果与不融合时相同，
上游另有读者时不融合，喂它的不是紧挨着的前一个节点时照样融合，规则拒绝时不融合，`fuse` 关闭时不融合）、`tests/unit/test_fft.cpp`（`ctest -R fft`；两种后端跑同一份：含义对照直接写出的求和与几个已知的变换，每个逆变换撤销
正变换，长度含 2 的幂与其它数，多线程同时调用）、`tests/unit/test_dada.cpp`（`ctest -R dada`；头文件的每个键、dspsr `BitTable` 的电平表逐一算出为参照、时间、字节对齐的
读取、经规划器折叠写出）。用一组玩具节点覆盖契约的每个部分，
并以「整条流一次算完」的独立实现为参照，验证结果与作业跨度无关（`0/4/8/16/64/1000`）、未知长度的流、
带无效样本的权重传播、FPT/TFP 两种布局、多平面、分叉，以及规划期报错的路径。

---

## 附录 A：dspsr 缺点详述

### A.1 依赖与构建

- **PSRCHIVE 强耦合**：输出 `Archiver`、头部扩展、预测器、定标都依赖 PSRCHIVE；
  `FITSFile` 读头仍调用 `Pulsar::Archive::load`。
- **Autotools + PSRHOME + Fortran + CUDA + SWIG**：构建链路长，环境敏感；
  默认静态库、安装布局复杂。
- **PSRDADA**：实时输入绑定 `dada_hdu_t`/`ipcio_t`，与 PSRDADA 版本强耦合。

### A.2 全局状态与库化

- `Operation::verbose/record_time/report_time/check_state` 是静态全局；
- `Observation::verbose`、`FTransform` 的库/线程/上下文是全局；
- `File::get_register()`、`Unpacker::get_register()` 是静态注册表；
- `Reference::To` 侵入式引用计数贯穿数据/算子。

### A.3 上帝类与配置分散

| 文件 | 行数 | 问题 |
|---|---:|---|
| [LoadToFold1.C](../../source/dspsr/Signal/Pulsar/LoadToFold1.C) | 1171 | 构建、检测、SK、折叠、归档分支集中 |
| [Fold.C](../../source/dspsr/Signal/Pulsar/Fold.C) | 1054 | 折叠、预测器、Engine、输出准备混在一起 |
| [Archiver.C](../../source/dspsr/Signal/Pulsar/Archiver.C) | 985 | PSRCHIVE 归档、扩展、脚本、量化 |
| [Response.C](../../source/dspsr/Signal/General/Response.C) | 1092 | 响应生成、FFT、形状、归一化 |
| [SpectralKurtosis.C](../../source/dspsr/Signal/General/SpectralKurtosis.C) | 1574 | SK 估计、检测、过滤、报告 |

配置分散在 `LoadToFold::Config`、`SingleThread::Config`、`DedispersionPipe::Config`、
各 `Filterbank::Config` 等；CLI 选项由多个类分别注册。

### A.4 内存与拷贝

- `BitSeries` → `TimeSeries` 解包；FPT/TFP 两种布局；
- PSRCHIVE `Archive/Integration/Profile` 产生大量小对象；
- 主机↔设备、共享内存↔设备、重叠缓冲拷贝；
- `InputBuffering`/`InputBufferingShare` 逻辑复杂，边界条件多。

### A.5 多线程模型

`LoadToFoldN` + `MultiThread`：线程 0 是主线程，其他线程克隆 `Source` 并 `share`；
`InputBuffering::Share` 协调输入重叠；`UnloaderShare` 合并/分发子积分归档；
每个线程有独立 Fold，最后合并。结果依赖线程调度与共享缓冲，确定性难以证明。

### A.6 实时 DADA 与 GPU 环形缓冲

`DADABuffer` 是「假装成 File 的 PSRDADA 客户端」；CUDA 路径把共享内存注册为 pinned，
`ipcio_read_cuda` 直接拷贝；EOD/中断/背压/被动 viewer 语义散落在 File/Input 层。

### A.7 格式注册与错误处理

`File_registry.C` 注释明确要求顺序，因为 `is_valid` 可能不严格；`is_valid` 会实际打开/解析文件；
`Error` 通过字符串拼接传递上下文，异常也用于控制流；日志散落 `cerr`。

### A.8 数值路径分散

2-bit 线性/非线性映射、`SIGNINT/ZERO_OFF`、`DAT_SCL/OFFS`；FPT/TFP 两套循环；
CPU/CUDA 两套 engine；相干/非相干、检测/未检测分支在 `LoadToFold1` 中交织。
