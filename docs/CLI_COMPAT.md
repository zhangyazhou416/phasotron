# Phasotron CLI 兼容矩阵（对照 dspsr）

> 目标：dspsr 的常用命令行脚本只需把程序名换成 `psrfold`（或使用安装的 `dspsr` 软链），
> 参数拼写、单/双横线、缩写、逗号列表与负参数行为保持一致。无法支持的选项必须**明确报错**，
> 不允许静默改变科学语义。
>
> 解析器：`getopt_long_only` 兼容层（见 [DESIGN.md](DESIGN.md) §4）。dspsr 的
> `CommandLine::Menu` 同样基于 `getopt_long_only`，见
> [CommandLine.C](../../source/psrchive/Util/genutil/CommandLine.C)。

---

## 0. dspsr 的选项注册方式（重要）

PSRCHIVE `CommandLine::Menu` 有两个常用重载：

```cpp
menu.add (value, 'B', "bandwidth");   // 只注册短选项 -B；"bandwidth" 是 metavar
menu.add (value, "cuda", "devices");  // 只注册长选项 -cuda（getopt_long_only 也接受 --cuda）
```

因此 dspsr 的真实拼写是：

- **短选项**：`-B 64`、`-D 123.4`、`-F 512`、`-K`、`-U 256`、`-S 10`、`-T 60`、`-Z fftw3`；
- **单横线长选项**：`-cuda 0,1`、`-threads 8`、`-cpu 0-7`、`-skz`、`-turns 10`、`-Lmin 5`；
- getopt_long_only 同时接受双横线形式（`--cuda`、`--threads`），并支持唯一前缀缩写；
- 短选项可粘连参数：`-D123.4`、`-S10`；短选项可捆绑：`-qV`；
- `-2` 是数字短选项。

本表 **dspsr 列**给出真实可用的拼写。Phasotron 额外接受 `--bandwidth` 之类的长别名，
但脚本兼容以 dspsr 列为准。

---

## 1. 解析规则

| 形式 | 行为 |
|---|---|
| `-D 123.4` / `-D123.4` | 短选项；粘连参数 |
| `-cuda 0,1` / `--cuda 0,1` | 单/双横线长选项 |
| `-skz` / `--skz` | 单横线长选项（dspsr 风格） |
| `-turns 10` / `--turns 10` | 同上 |
| `-qV` | 短选项捆绑（均为无参） |
| `-thre 4` | 唯一前缀匹配 `-threads`；歧义时报错 |
| `-b -512` | 负参数作为 option argument 消费 |
| `-2 0x01` | 数字短选项支持 |
| `--` | 其后全部为位置参数（文件名） |
| `-` | 位置参数（stdin/stdout，按程序支持情况） |

错误文本尽量与 dspsr 对齐：

```text
unrecognized option '--foo'
ambiguous option '-th'
option '-D' missing required argument
```

---

## 2. 状态定义

| 状态 | 含义 |
|---|---|
| `Exact` | 拼写与语义均一致 |
| `Alias` | 拼写不同或增加新别名，语义一致 |
| `Partial` | 支持子集/有明确限制，限制会打印 |
| `Planned` | 解析并给出“尚未实现”错误（退出码 4），不会静默忽略 |
| `AcceptedNoOp` | 接受但无效果，warn |
| `RemovedError` | 明确报错（依赖 PSRCHIVE 或已删除的能力） |
| `New` | Phasotron 扩展 |

---

## 3. 通用/输入

| dspsr 选项 | 参数 | dspsr 语义 | 状态 | 说明 |
|---|---|---|---|---|
| `-h`, `--help` | — | 帮助 | Exact | 分组顺序尽量与 dspsr 一致 |
| `--version` | — | 版本 | Exact | 额外打印后端/格式列表 |
| `-q` | — | 安静 | Exact | |
| `-v` | — | verbose | Exact | |
| `-V` | — | very verbose | Exact | **不是 version** |
| `-B` | MHz | 覆盖带宽 | Exact | Phasotron 额外接受 `--bandwidth` |
| `-f` | MHz | 覆盖中心频率 | Exact | 额外接受 `--frequency` |
| `-k` | name | 覆盖望远镜 | Exact | 额外接受 `--telescope` |
| `-N` | name | 覆盖源名/从文件读多源 | Exact | 额外接受 `--name` |
| `-m` | MJD | 覆盖起始时刻 | Exact | 额外接受 `--MJD` |
| `-C` | s | 钟差 | Exact | 额外接受 `--offset` |
| `-2` | code | 2-bit 校正配置 | Exact | 支持 `0x` 十六进制 |
| `-scloffs` | — | 用 DAT_SCL/OFFS 反量化 | Exact | 也可写 `--scloffs` |
| `-overlap` | bool | 输入重叠缓冲 | AcceptedNoOp | Phasotron 的窗口机制恒定提供历史样本，无法也不需要关闭；`false` 接受并提示 |
| `-cont` | — | 强制多文件连续 | Exact | |
| `-repeat` | — | 重复处理输入 | Exact | 环输入报错 |
| `-order` | — | 优化数据序 | Exact | |
| `-seek` | MJD | 从指定 MJD 开始 | Exact（文件） / Partial（环） | 环：丢弃到该时刻 |
| `-S` | s | 从 t=秒 开始 | Exact（文件） / Partial（环） | 环：丢弃 |
| `-T` | s | 只处理指定时长 | Exact | 环：到时主动退出 |
| `-set` | key=value | 设置 Observation 属性 | Partial | 支持常用键；未知键报错 |
| `-list` | — | 列出可编辑属性 | Exact | |
| `-header` | — | 命令行参数当头信息 | Exact | |
| `-W` | — | 禁用权重/允许坏数据 | Exact | |
| `-backends` | — | 列出文件格式后端 | Exact | 与计算后端无关 |
| `-minram` | MB | 最小 RAM | Exact | |
| `-U` | MB\|minX | 最大 RAM | Exact | 支持 `minX2` 语法 |
| `-threads` | N | CPU 线程数 | Exact | **无 `-t` 短选项**；与 `-cuda` 的设备数相加 |
| `-cpu` | cores | CPU 亲和性 | Exact | dspsr 语义为逗号列表；Phasotron 额外支持 `0-7` 范围 |
| `-cuda` | devices | CUDA 设备列表 | Exact（有 CUDA） | 无 CUDA 构建时报错；`0,0,1,1` = 设备 0/1 各两个 stream/worker |
| `-engine_time` | — | GPU kernel/FFT 计时 | Exact（有 CUDA） / AcceptedNoOp（无） | 串行化 stream，仅诊断 |
| `-Z` | lib | FFT 库 | Exact | `help`、`pocketfft`、`fftw3f`、`cufft`、`simd`；大小写不敏感，`FFTW3`→`fftw3f`；`IPP` 等未构建库报错并列出可用项 |
| `-r` | — | 每算子计时 | Exact | |
| `-dump` | op | 在操作前 dump | Planned | 先支持少数算子 |
| `-mask` | op | 在操作前 mask | Planned | 同上 |

---

## 4. 消色散/通道化

| dspsr 选项 | 参数 | dspsr 语义 | 状态 | 说明 |
|---|---|---|---|---|
| `-D` | DM | 色散量；基带时触发相干消色散 | Exact | DM=0 关闭相干路径；额外接受 `--dm` |
| `-K` | — | **去除通道间色散延迟（非相干）** | Exact | 不是相干消色散 |
| `-F` | `N[:D\|:B]` | N 通道 filterbank；`D`=during，`B`=before，默认 after | Exact | `D` = 响应在滤波器组内施加（`filterbank(n, dm)`，记作 `pfb`） |
| `-IF` | `N[:D]` | 逆滤波器组 | Exact | getopt_long_only 也接受 `--IF` |
| `-dr` | — | 逆 PFB 去涟漪 | Exact | |
| `-t-taper` | name | 时域窗 | Exact | hanning/welch/bartlett/tukey/top_hat |
| `-f-taper` | name | 频域窗 | Exact | 同上 |
| `-do_dedisp` | bool | 显式开关相干消色散 | Exact | |
| `-x` | `nfft\|minX` | FFT 长度覆盖 | Exact | `min`/`minX2` |
| `-dyn_resp` | file | 动态响应（PSRCHIVE 扩展） | Planned | 依赖 PSRCHIVE 扩展，v2.0 报“未实现” |
| `-R` | — | 时变窄带 RFI 滤波 | Partial | 仅 RFIFilter 子集 |
| `-pac` | dbase | 极化定标数据库 | RemovedError | 极化定标非目标 |
| `-derotate` | — | 相干 Faraday 去旋转 | Planned | 需 `Analytic` 输入 |
| `-rm` | RM | 旋转测度 | Planned | |
| `-fft-bench` | — | 用基准表选 FFT 长度/库 | Exact | 自带基准数据 |
| `-G` | nbin | phase-locked filterbank | Planned | |
| `-cyclic` | N | cyclic spectrum | Planned | |
| `-cyclicoversample` | M | cyclic 过采样 | Planned | |

**新增**：

| 选项 | 参数 | 说明 |
|---|---|---|
| `--dedisp-method` | `fft\|fir\|pfb` | 相干消色散应用方法 |
| `--dedisp-phase` | `exact\|taylor` | 相位模型 |
| `--fft-backend` | `pocketfft\|fftw3f\|cufft\|auto` | 与 `-Z` 同义（新拼写） |

---

## 5. RFI / SK

| dspsr 选项 | 参数 | 状态 | 说明 |
|---|---|---|---|
| `-skz` | — | Exact | 启用 SK |
| `-skz_omit` | — | Exact | 从后续 SK 统计中剔除 outlier |
| `-noskz_too` | — | Exact | 同时输出未 zap 版本 |
| `-skzm` | samples | Exact | 支持逗号列表（v2.0 单值，多值 warn） |
| `-skzover` | integer | Exact | |
| `-skzs` | stddevs | Exact | |
| `-skz_start` | chan | Exact | |
| `-skz_end` | chan | Exact | |
| `-skz_config` | file | Partial | 支持文档化 JSON 子集；未知键 warn |
| `-skz_no_fscr` | — | Exact | |
| `-skz_no_tscr` | — | Exact | |
| `-skz_no_ft` | — | Exact | |
| `-skzn` | threads | Exact | CPU |
| `-sk_fold` | — | Exact | 输出 `.sk` 附加档案 |

---

## 6. 检测 / 折叠 / 划分

| dspsr 选项 | 参数 | 状态 | 说明 |
|---|---|---|---|
| `-d` | 0/1/2/3/4 | Exact | 0=P,Q；1=PP+QQ；2=PP,QQ；3=(PP+QQ)^2；4=PP,QQ,PQ,QP |
| `-n` | ndim | Partial | 实验性；仅部分组合 |
| `-4` | — | Exact | fourth moment |
| `-b` | nbin | Exact | 负值表示 force sensible |
| `-c` | s | Exact | 恒周期折叠 |
| `-cepoch` | MJD | Exact | |
| `-p` | phase | Exact | |
| `-E` | file | Partial | `.par` 走外部 tempo2/PINT；Polyco/T2PREDICT 用 `-P` |
| `-P` | file | Exact | Polyco/T2PREDICT |
| `-w` | file | Partial | 预测器列表文件 |
| `-X` | name | Exact | 额外折叠脉冲星 |
| `-asynch-fold` | — | Exact | CPU/GPU 异步折叠 |
| `-A` | — | Exact | 单档案多子积分 |
| `-nsub` | N | Exact | 每 N 个子积分一个档案 |
| `-s` | — | Exact | 单脉冲子积分 |
| `-turns` | N | Exact | |
| `-L` | s | Exact | |
| `-Lepoch` | MJD | Exact | |
| `-Lmin` | s | Exact | |
| `-y` | — | Exact | 输出部分积分 |

---

## 7. 输出

| dspsr 选项 | 参数 | 状态 | 说明 |
|---|---|---|---|
| `-a` | archive class | Partial | 只接受 `PSRFITS`/`FITS`；其他报错 |
| `-e` | ext | Exact | 默认 `.ar` |
| `-O` | name | Exact | |
| `-fname` | convention | Partial | 支持 dspsr 常用约定 |
| `-Y` | — | AcceptedNoOp | pdmp 输出不再支持，warn |
| `-no_dyn` | — | Exact | 关闭动态扩展 |
| `-j` | job | RemovedError | psrsh 非目标 |
| `-J` | script | RemovedError | psrsh 非目标 |
| `--float32` | — | New | float32 DATA（默认 int16） |
| `--overwrite` | — | New | 覆盖已有输出 |

---

## 8. DADA 环形缓冲新增

| 选项 | 参数 | 说明 |
|---|---|---|
| `--ring-timeout` | s | 连接超时；默认 0 = 无限重试 |
| `--ring-transfers` | `first\|all\|N` | 处理 transfer 数量；默认 first |
| `--ring-queue-depth` | N | 内部有界队列深度（默认 4） |
| `--ring-drop-policy` | `never\|lagging` | 记录期望策略；实际由写者设置 |
| `--ring-max-lag` | N | 配合 lagging |
| `--allow-peer-copy` | — | 设备环与计算设备不同时允许 P2P 拷贝 |
| `--ring-viewer` | — | 以 viewer 方式连接（只读，不消费；用于监控/调试） |

输入形式：

```text
psrfold -D 100 dada
psrfold -D 100 0xdada
psrfold -D 100 ring.info
psrfold -D 100 jue://dada
```

---

## 9. 计算后端/算法新增

| 选项 | 参数 | 说明 |
|---|---|---|
| `--compute-backend` | `cpu\|cuda\|<plugin>` | 默认 cpu |
| `--require-backend` | — | 缺少 engine 时报错，不回退 |
| `--list-compute-backends` | — | 后端/设备/支持操作 |
| `--list-algorithms` | — | 操作 × 算法 × 后端矩阵 |
| `--max-device-mem` | MB | 每设备显存上限 |
| `--backend-plugin` | path | 动态后端插件（Phase 4） |
| `--flow "<expr>"` | expr | 显式声明处理流程（[PROCESSING_FLOW.md §5](PROCESSING_FLOW.md)）；与描述处理步骤的 dspsr 选项互斥 |
| `--print-plan[=json]` | — | 打印规划结果（流程、窗口几何、实现绑定）后退出 |
| `--strict-flow` | — | 关闭规划器的自动补全 |
| `--no-fuse` | — | 关闭规划器的融合规则（目前只把相连的两个 `dedisperse` 并成一个；命令行开关随 `--flow` 解析器来，现在是 `Planner::Options::fuse`） |
| `--list-nodes` | — | 列出可用节点、参数与契约 |
| `--job-seconds` | s | 作业跨度；默认自动 |

---

## 10. `psrfil`（digifil 兼容面）

`psrfil` 目标是对齐 `digifil` 的常用子集；不追求完整兼容。

| digifil | 参数 | 状态 | 说明 |
|---|---|---|---|
| `-b` | bits | Exact | 输出位数 8/16/32 |
| `-B` | MB | Exact | 块大小 |
| `-F` | nchan[:D] | Exact | |
| `-K` | — | Exact | 去通道间延迟 |
| `-D` | dm | Exact | |
| `-t` | nsamp | Exact | 时间压缩（digifil 的 `-t`，与 psrfold 无关） |
| `-f` | nchan | Exact | 频率压缩 |
| `-d` | npol | Exact | |
| `-P` | ipol | Exact | 极化选择 |
| `-I` | secs | Exact | 重标度间隔 |
| `-s` | fac | Exact | 缩放因子 |
| `-o` | file | Exact | 输出文件 |
| `-2` | code | Exact | 2-bit 校正 |
| `-scloffs` | — | Exact | |
| `-p` | — | Exact | 按 digifil 语义 |

---

## 11. 兼容性验收脚本（示例）

```bash
# 1) 短选项 + 粘连参数
psrfold -D123.4 -F 512:D -b 1024 -L 10 -A -O out.ar input.fits

# 2) dspsr 单横线长选项
psrfold -D 123.4 -skz -skzm 64 -threads 8 -U 1024 -cuda 0,1 input.dada

# 3) 负参数/捆绑/数字短选项
psrfold -D123.4 -b -512 -qV -2 0x01 input.fil

# 4) 前缀缩写
psrfold -thre 4 -D 10 input.fits    # -threads

# 5) 环输入
psrfold -D 100 -L 10 -A -O ring.ar dada

# 6) 错误路径
psrfold -j "zap" input.fits          # RemovedError: psrsh not supported
psrfold -a Pulsar input.fits         # Partial: only PSRFITS
psrfold -G 128 input.fits            # Planned: phase-locked filterbank not implemented

# 7) 查看由选项生成的处理流程（不读数据）
psrfold -D123.4 -F 512:D -b 1024 -L 10 input.fits --print-plan
```

验收要求：

- 每个 `Exact` 项解析结果与 dspsr 一致（argv → Config）；
- `Planned`/`RemovedError` 退出码为 4，错误信息包含选项名与原因；
- `AcceptedNoOp` 只 warn 一次，不改变输出；
- 帮助/版本可用；`-Z help`、`--list-compute-backends`、`--list-algorithms` 输出稳定。
