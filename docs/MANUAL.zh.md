# Phasotron — 用户手册

Phasotron 是一个现代 C++17 脉冲星基带/电压 → 折叠档案的 DSP 引擎。支持读取 PSRFITS search 模式数据、SIGPROC filterbank 文件和 DADA 基带文件，可选消色散和通道化，并输出 PSRFITS 折叠档案。命令行接口尽可能兼容 dspsr。

## 目录

1. [安装](#1-安装)
2. [快速入门](#2-快速入门)
3. [psrfold — 折叠脉冲星数据](#3-psrfold--折叠脉冲星数据)
4. [psrfil — 写 filterbank 文件](#4-psrfil--写-filterbank-文件)
5. [输入格式](#5-输入格式)
6. [处理模型](#6-处理模型)
7. [性能调优](#7-性能调优)
8. [故障排查](#8-故障排查)
9. [节点参考](#9-节点参考)

---

## 1. 安装

### 依赖

- CMake ≥ 3.18
- C++17 编译器（GCC 9+、Clang 10+、Apple Clang）
- **CFITSIO**（唯一必选的系统依赖）

```bash
# Debian / Ubuntu
sudo apt install cmake g++ pkg-config libcfitsio-dev

# macOS（Homebrew）
brew install cmake cfitsio
```

### 构建

```bash
git clone https://github.com/zhangyazhou416/phasotron.git
cd phasotron
cmake --preset release
cmake --build --preset release -j
ctest --preset release --output-on-failure
```

预设：`debug`、`release`、`asan`（AddressSanitizer + UBSan）。

可选功能：

| 选项 | 默认值 | 说明 |
|------|--------|------|
| `PHASOTRON_WITH_FFTW3` | OFF | 使用 FFTW3f 替代内置 PocketFFT |
| `PHASOTRON_WITH_OPENMP` | ON | 启用 OpenMP 并行 |
| `PHASOTRON_WITH_CUDA` | OFF | CUDA GPU 加速 |
| `PHASOTRON_WITH_JUE` | auto | DADA 环形缓冲输入 |
| `PHASOTRON_ENABLE_SANITIZERS` | OFF | ASan + UBSan |

---

## 2. 快速入门

### 折叠 PSRFITS search 文件

```bash
# 最简单折叠：64 个相位 bin，周期 0.1 s，子积分 10 s
./build/release/apps/psrfold -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### 使用预测器折叠

```bash
# Polyco 预测器（Tempo1 格式）
./build/release/apps/psrfold -b 256 -P polyco.dat -L 30 -o out.ar search.fits

# T2PREDICT 文件（Tempo2 ChebyModelSet 格式）—— 同一 -P 选项，自动识别
./build/release/apps/psrfold -b 256 -P t2predict.txt -L 30 -o out.ar search.fits
```

### 相干消色散 + 滤波器组

```bash
# DM=12.5 消色散，512 通道，折叠
./build/release/apps/psrfold -D 12.5 -F 512 -b 128 -c 0.005 -L 10 -o out.ar baseband.dada

# 消色散放在滤波器组内部（dspsr -F N:D）
./build/release/apps/psrfold -D 12.5 -F 512:D -b 128 -c 0.005 -L 10 -o out.ar baseband.dada

# 消色散放在滤波器组之前（dspsr -F N:B）
./build/release/apps/psrfold -D 12.5 -F 512:B -b 128 -c 0.005 -L 10 -o out.ar baseband.dada
```

### 通道间延迟消除（-K）

```bash
# 消除通道间色散延迟（非相干），适用于检测后数据
./build/release/apps/psrfold -D 20 -K -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### 多核折叠

```bash
# 使用 4 个 CPU 线程，结果与单线程完全一致
./build/release/apps/psrfold --threads 4 -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### 转换为 filterbank 文件（psrfil）

```bash
# 输出 8-bit SIGPROC filterbank 文件
./build/release/apps/psrfil -b 8 -o out.fil search.fits

# 输出 32-bit 浮点 filterbank 文件
./build/release/apps/psrfil --float32 -o out.fil baseband.dada
```

### 查看执行计划

```bash
# 运行前查看处理管线
./build/release/apps/psrfold -b 64 -c 0.1 -D 10 -F 512 -L 10 -o out.ar baseband.dada --print-plan
```

---

## 3. psrfold — 折叠脉冲星数据

`psrfold` 读取原始数据，输出 PSRFITS 折叠档案。

### 用法

```
psrfold -b NBIN [-c PERIOD | -P PREDICTOR] [-o ARCHIVE] [选项] FILE
```

### 折叠选项

| 选项 | 说明 |
|------|------|
| `-b NBIN` | 每个周期的相位 bin 数（**必选**） |
| `-c PERIOD` | 恒定折叠周期（秒） |
| `-P FILE` | Polyco 或 T2PREDICT 预测器文件 |
| `-p PHASE` | 零 bin 的参考相位（圈） |
| `--cepoch MJD` | 相位零点的历元（MJD，或 "start"） |
| `-E FILE` | 星历文件（.par）—— 暂未实现，请用 -P |

### 消色散 / 通道化

| 选项 | 说明 |
|------|------|
| `-D DM` | 相干色散量（pc/cm³），0 表示不做 |
| `-K` | 消除通道间色散延迟（非相干） |
| `-F N[:D\|:B]` | 分为 N 个通道；:D = 滤波器组内部，:B = 之前 |
| `--t-taper NAME` | 窗函数：hanning、welch、bartlett、top_hat |

### 子积分

| 选项 | 说明 |
|------|------|
| `-L SECONDS` | 子积分长度（秒，默认 60） |
| `--Lepoch MJD` | 第一个子积分的历元（MJD 或 "start"） |
| `--Lmin SECONDS` | 丢弃短于此值的子积分 |
| `--turns N` | 子积分长度（圈数） |
| `-s` | 单脉冲（--turns 1） |
| `-y` | 输出不完整的子积分 |
| `-A` | 所有子积分写入同一文件 |

### 输出

| 选项 | 说明 |
|------|------|
| `-o FILE` | 输出档案路径（默认：m<MJD>.ar） |
| `-O` | 覆盖已存在的文件 |
| `-e EXT` | 文件名扩展名（默认 .ar） |
| `-a CLASS` | 档案类别（仅 PSRFITS） |
| `--float32` | 存储 float32 而非 int16 轮廓 |

### 性能

| 选项 | 说明 |
|------|------|
| `--threads N` | CPU 线程数（0 = 自动检测） |
| `-U MB\|minX` | RAM 上限 |
| `-Z LIB` | FFT 库（pocketfft、fftw3f、help） |

### 管线控制

| 选项 | 说明 |
|------|------|
| `--flow TEXT` | 显式声明处理流程 |
| `--print-plan` | 打印编译后的计划并退出 |
| `--list-nodes` | 列出可用的节点类型 |

---

## 4. psrfil — 写 filterbank 文件

`psrfil` 读取任意支持的输入格式，输出 SIGPROC filterbank 文件。

### 用法

```
psrfil [-b NBITS] [-o FILE] [选项] INPUT
```

### 选项

| 选项 | 说明 |
|------|------|
| `-b N` | 每采样输出位数（8、16、32，默认 8） |
| `-o FILE` | 输出文件（默认：<输入>.fil） |
| `-D DM` | 相干消色散 |
| `-F N[:D\|:B]` | 分为 N 个通道 |
| `-d MODE` | 检测模式 |
| `--float32` | 输出 32-bit 浮点（自动设 -b 32） |
| `--flow TEXT` | 显式声明处理流程 |

---

## 5. 输入格式

| 格式 | 扩展名 | 自动识别 | 位数 | 状态 |
|------|--------|----------|------|------|
| PSRFITS search | `.fits` | 是 | 1,2,4,8,16 | 任意 |
| SIGPROC filterbank | `.fil` | 是 | 1,2,4,8,16,32 | 检测后 |
| DADA 基带 | `.dada` | 是 | 4,8 | 任意 |

格式检测基于文件内容自动进行。使用 `--format` 强制指定格式。

---

## 6. 处理模型

Phasotron 的处理模型分三层：

### Flow（声明式）

`Flow` 描述「做什么」。它是由 `|` 连接的节点链：

```
unpack | detect | dedisperse(dm=10) | filterbank(n=512) | fold(nbin=64,period=0.1,subint=10) | write(file=out.ar)
```

使用 `--flow` 显式编写流程，或让 `psrfold` 从选项自动构建。

### Plan（编译后）

`Planner` 将 `Flow` 编译为 `Plan`：

- 检查类型并自动插入转换器（`unpack`、`detect`、`fold`）
- 融合相邻操作（例如两个 `dedisperse` → 一个带总 DM）
- 计算窗口几何：作业跨度、回看、对齐

使用 `--print-plan` 查看编译后的计划。

### Runtime（执行）

`Runtime` 执行 `Plan`：

- 单线程：按作业窗口顺序处理，归约节点按流序累加
- 多线程（`--threads N`）：将总采样数分配给 N 个 worker，每个有独立的 Source 和 Plan；子积分边界确定，结果与线程数无关

---

## 7. 性能调优

### CPU 线程

```bash
# 自动检测核心数
psrfold --threads 0 -b 64 -c 0.1 -L 10 -o out.ar search.fits

# 显式指定
psrfold --threads 4 -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

输出与线程数无关（相同子积分边界）。

### 内存限制

```bash
# 每个 worker 限制 256 MB
psrfold -U 256 -b 64 -c 0.1 -L 10 -o out.ar search.fits

# 限制 1 GB
psrfold -U 1024 -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### FFT 后端

```bash
# 列出可用 FFT 库
psrfold -Z help

# 使用 FFTW3f（需要构建时开启 PHASOTRON_WITH_FFTW3）
psrfold -Z fftw3f -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

---

## 8. 故障排查

### "cannot read file: it is neither PSRFITS, DADA nor SIGPROC"

文件格式未被识别。请验证文件类型：

```bash
# 检查 PSRFITS 头
fitsheader search.fits | grep FITSTYPE

# 检查 SIGPROC 头
head -c 16 filterbank.fil | od -A x -t d4   # 第一个 int32 应为 12（= len("HEADER_START")）
```

### "-D needs voltages, got detected samples"

相干消色散需要基带（Nyquist/Analytic）数据。对于检测后（filterbank）数据，使用 `-K` 进行通道间延迟消除：

```bash
psrfold -D 20 -K -b 64 -c 0.1 -L 10 -o out.ar filterbank.fits
```

### "MJD ... is not covered by any ChebyModel segment"

观测时间超出 T2PREDICT 文件的 TIME_RANGE。使用 tempo2 以更宽的时间窗重新生成预测器：

```bash
tempo2 -gr predictor -f parfile.par -start <obs_start> -end <obs_end>
```

### 相位 / bin 对齐异常

Phasotron 的相位对齐与 dspsr 完全一致。请检查：

- `--cepoch start` 以观测起始时间为相位零点
- 未指定 `--cepoch` 时，MJD 0 为相位参考（与 dspsr 不带 -cepoch 一致）
- 轮廓第一个 bin 对应参考相位（默认 0 圈，可用 `-p` 调整）

---

## 9. 节点参考

内建节点类型（使用 `--list-nodes` 查看可用节点）：

| 节点 | 参数 | 说明 |
|------|------|------|
| `unpack` | `layout` (auto/fpt/tfp), `scloffs` (0/1) | 将压缩位转为 float32 |
| `detect` | `mode` (intensity/ppqq/pp/qq/power/coherence/stokes) | 从电压生成检测功率 |
| `dedisperse` | `dm` (pc/cm³), `nfft` (可选) | 通过 FFT overlap-save 进行相干消色散 |
| `filterbank` | `n` (通道数), `taper`, `nfft`, `dm` | 将每个输入通道分为 n 个输出通道 |
| `sample_delay` | `dm` | 通道间延迟消除（dspsr -K） |
| `fold` | `nbin`, `period` 或 `polyco`, `subint` 或 `turns`, `epoch`, `subint_epoch`, `phase` | 将检测后采样折叠为相位 bin |
| `write` | `file`, `command`, `float32` (0/1), `overwrite` (0/1), `Lmin` | 写入 PSRFITS 折叠档案 |
| `write_sigproc` | `file`, `nbits` (8/16/32), `command` | 写入 SIGPROC filterbank 文件 |