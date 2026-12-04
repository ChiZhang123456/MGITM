# 运行 M-GITM 需要哪些输入

运行随包算例需要一份 UAM 控制文件，以及 `data/` 中的初始条件、太阳辐照度和物性表。模型从这些文件生成每个格点的初始状态，随后自行计算输运、辐射和化学。`reference/` 中的 Fortran 快照、`validation/` 中的输出和观测剖面均不参与冷启动求解。[单柱入口](../src/native_driver.jl) · [全球入口](../src/global_driver.jl)

## 用 MGITM.cfg 设置全球模型

在仓库根目录编辑 [MGITM.cfg](../MGITM.cfg)。文件采用 TOML 语法。先查看实际网格、起止 UTC 和太阳强迫，再运行所选算例。

```powershell
julia --project=. examples/run_global.jl --check MGITM.cfg
julia --project=. --threads=12 examples/run_global.jl MGITM.cfg runs/config/global.bin
```

| 参数 | 含义 |
| --- | --- |
| `[grid] delta_lon`、`delta_lat` | 全球经纬度间距（度）。分别用 360° 和 180° 除以间距得到格数，要求结果为整数。跨极点的映射要求经度格数为偶数。两个值都设为 12 得到 30 × 15，设为 1 得到 360 × 180 |
| `[grid] dalt` | 0 至 300 km 之间的均匀垂直间距（km）。高度层数为 `300/dalt`，应为至少 50 的整数。取 2.5 得到 120 层 |
| `[grid] blocks_lon`、`blocks_lat` | 可选的经纬度分块数。每个方向的格数需能被其分块数整除。复现 30 × 15 算例时选 2 × 3 块，每块 15 × 5 个水平格点 |
| `[time] start_utc` | 指定真实历史起点，例如 `"2017-11-21T00:00:00Z"` |
| `[time] ls_deg` 或 `apsis` | 按轨道位置选起点时，用其中一个替换 `start_utc`，并给出 `search_from_utc`。`ls_deg` 用度，`apsis` 取 `"perihelion"`（近日点）或 `"aphelion"`（远日点）。程序从搜索起点向后寻找第一次到达该轨道位置的整秒 UTC |
| `[time] duration_sols` 或 `duration_s` | 任选一个设置积分时长。模型使用 1 sol = 88,775 s。`output_interval_s` 指定输出间隔（秒），首末时刻都输出 |
| `[solar] activity` | `"historical"` 随模拟 UTC 读取逐日光谱。`"min"`、`"intermediate"`、`"max"` 选择固定的太阳活动代表谱，可与任一轨道起点组合 |

也可以直接在 Julia 中调用 `run_global("MGITM.cfg")`。配置运行的返回值含 `config_sha256`，以及保留实际 UTC、块数和光谱来源的 `config`。二进制输出第三行保存这份配置文件的 SHA-256。若两版使用不同格式的输入，比较前应核对解析后的参数和物理表。

1° × 1°、120 层的每帧 44 字段约占 2.55 GiB，当前驱动会在内存中保留各帧。改变 `dalt` 时还需注意，原版重力波在第 4 个物理层启动，其中心高度为 `3.5 × dalt` km。

### 为什么要给日期或太阳黄经

2017-11-21 00:00:00 UTC 来自原版 Fortran 的基准输入，便于逐项比较。模型由 UTC 计算火星轨道位置、日火距离、日下点和各格点的太阳天顶角。该时刻在模型中对应 $L_s=90.4103^\circ$、日火距离 1.65588 AU，接近北半球夏至。输入的初始中性和电离层剖面仍取随包固定表。[上游基准输入](../data/cases/global.in) · [模型轨道几何](../src/solar_geometry.jl) · [NASA Mars24 时间与太阳黄经算法](https://www.giss.nasa.gov/tools/mars24/help/algorithm.html)

$L_s$ 以北半球春分为 0°，90°、180°、270° 分别为北半球夏至、秋分、冬至。每个火星年都会再经过同一 $L_s$，所以按季节指定起点还需选择一次轨道。例如，在 `[time]` 中用以下两行替换 `start_utc`，保留原有的时长和输出间隔，模型将从 **2017-11-20 01:41:24 UTC** 开始。

```toml
ls_deg = 90
search_from_utc = "2017-01-01T00:00:00Z"
```

如果关心的是日火距离，把上例的 `ls_deg = 90` 换成 `apsis = "aphelion"` 或 `apsis = "perihelion"`。程序在模型轨道上求距离极值。从同一搜索起点算，下一次远日点为 2017-10-06，约 1.666 AU、$L_s=70.61^\circ$。下一次近日点为 2018-09-15，约 1.381 AU、$L_s=250.37^\circ$。选择日期、季节或拱点都只确定起始时刻，轨道几何在积分过程中继续演化。[轨道事件搜索](../src/config_epoch.jl)

### 时间驱动的数据与太阳活动实验

`historical` 在每次 EUV 刷新时读取本地 `fismdaily.dat` 中时间不晚于当前模拟时刻的最新一条 FISM-M 记录，59 个波段给出火星处的积分辐照度（W m⁻²）。记录覆盖 2014-10-18 20:00 至 2023-06-25 20:00 UTC。2017 年基准启动时使用 **11 月 20 日 19:00 UTC** 的记录，随后读到 **11 月 21 日 19:00 UTC** 的下一条记录。输入表随包提供，运行可离线完成。UAM 中保留的 F10.7 = 125 是参考配置参数，实际驱动这个配置的光电离和 EUV 加热的是波段光谱。[辐照度文件与单位](../data/physical_inputs/README.md) · [LASP 团队的 FISM-M 模型论文](https://doi.org/10.1002/2016JA023512)

三个固定活动档用同一份光谱档案定义。先将各日火星处辐照度乘以当天以 AU 表示的日火距离平方，归一到 1 AU，然后按 59 个波段的辐照度总和排序。`min`、`intermediate`、`max` 分别取第 10、50、90 百分位所对应那一天的完整光谱。这三个标签表示该档案的低、中、高 EUV 强度。积分期间保持所选的 1 AU 谱不变，除以当时日火距离（以 AU 表示）的平方得到火星处的辐照度。固定起始 $L_s$ 后切换 `activity`，即可对比相同季节的不同 EUV 驱动。[代表光谱的选择与距离换算](../src/config_solar.jl)

## 运行控制

| UAM 段 | 随包全球配置 | 物理或数值含义 |
| --- | --- | --- |
| `#TIMESTART`、`#TIMEEND` | 2017-11-21 00:00:00 至 00:02:00 UTC | 年、月、日、时、分、秒各占一行。UTC 用于轨道几何、太阳天顶角和光谱记录选择 |
| `#GRID`、`#ALTITUDE` | 2 × 2 个逻辑块，每块 8 经度 × 4 纬度，120 个高度 | 全球覆盖 0° 至 360°E、90°S 至 90°N。物理高度中心从 1.25 至 298.75 km，间距 2.5 km，两个边界各另设两层虚拟格 |
| `#CFL`、`#SAVEPLOTS` | CFL = 0.7，全球输出间隔 3600 s | 全球共享自适应步长。初始和终止时刻都输出，中间帧在首次跨过指定输出间隔时写出 |
| `#EUV_DATA`、`#F107` | 启用数据文件，光谱已在火星处，F10.7 和 F10.7A 均为 125 | 该配置实际使用下表中的逐日波段辐照度。`UA/DataIn/fismdaily.dat` 是上游 UAM 写法，Julia 从包内定位相同内容 |
| `#ELECTRODYNAMICS` | 两个时间间隔均为 60 s | 该基准用第二个时间间隔控制 EUV 刷新 |
| `#DUST` | 0.5、0.003 | 均匀尘埃的参考光学厚度和 Conrath 垂直分布参数，供下层大气辐射计算 |
| `#CHEMISTRY`、`#IONFORCING` | `T F T`、`F F F F F` | 依次开启离子化学、关闭离子平流、开启中性化学。此算例采用局地离子化学闭合 |
| `#RESTART`、`#INITIAL` | 冷启动，火星表格初始化 | 从随包大气和电子密度剖面初始化，不需要重启快照 |

单柱默认位置为 65°E、0°N，输出间隔为 30 s。可用 `longitude_deg`、`latitude_deg` 指定其他格点。全球入口接受表中的整球划分。运行起止 UTC、CFL、输出间隔、EUV 刷新间隔和尘埃参数可通过 UAM 调整。其余物理选项以 `column_settings` 的校验为准。例如 `#F107`、`#KP` 或离子平流若改为其他配置，当前入口会报错。`#KP = 1` 是随包配置保留的指数。地壳磁场、外部 MHD 场和经验电子碰撞电离都关闭。[全球 UAM](../data/cases/global.in) · [单柱 UAM](../data/cases/column.in) · [检查可用开关的代码](../src/native_driver.jl)

### 30 × 15 × 120 全球算例

一火星日算例使用 2 个经度块、3 个纬度块。原版 Fortran 的每块格数是编译参数，Julia 需要在调用时指定相同的 `block_cells=(15,5)`。经纬度间距均为 12°，经度中心为 6°E 至 354°E，纬度中心为 84°S 至 84°N。模拟从 2017-11-21 00:00:00 至 2017-11-22 00:39:35 UTC，时长采用该模型的 88,775 s。其余物理输入与两分钟基准一致。[一火星日 UAM](../data/cases/global_30x15_sol.in)

在本地仓库的 Julia 环境中运行

```julia
using MGITM
uam = joinpath(pkgdir(MGITM), "data", "cases", "global_30x15_sol.in")
day = run_global(uam; block_cells=(15, 5))
write_global("global_30x15_sol.bin", day)
```

初帧和末帧对应输入文件指定的精确 UTC。中间帧每跨过一个 3600 s 输出边界保存一次，比较时应读取两版各自的实际 UTC。

## 原始物理数据

| 输入 | 内容及单位 | 模型怎样使用 |
| --- | --- | --- |
| `NewMarsAtm_2p5km.txt` | 高度（km）、中性温度（K）、CO₂、O₂、CO、N₂、O、Ar 数密度（m⁻³） | 在垂直格点上插值，建立中性背景。其他成分按原版种子值初始化，其中 He 按总中性数密度的 2 × 10⁻⁶ 设置 |
| `MarsInitialIonosphere.txt` | 100 至 220 km 的 25 个高度。最后一列为电子数密度（cm⁻³） | 初始化只读取高度与电子密度，将密度乘 10⁶ 转为 m⁻³，并按原版规则插值或外推。初始 O₂⁺ 取 0.9 nₑ，CO₂⁺ 取 0.1 nₑ，其余正离子有小的数值种子 |
| `ALBEDO_ASCII`、`THERMAL_ASCII` | 24 纬度 × 36 经度的地表反照率和热惯量 | 按当前格点经纬度选取地表属性，参与地表能量交换 |
| `fismdaily.dat` | 前六列为 UTC，后 59 列为每波段积分辐照度（W m⁻²） | 选取不晚于当前 UTC 的最近记录，用各波段光子能量换算成光子通量（photons m⁻² s⁻¹），用于 EUV 加热和光化学 |
| `ModEUV_literals.txt` | 波长边界（Å）、截面（cm²）、分支比 | 换算为 SI 单位后，根据吸收体斜柱密度计算衰减，得到每个高度、每个光反应通道的频率（s⁻¹） |
| `ModMars_literals.txt`、`CO2H2O_*_H2O1` | 可见光和红外辐射常数、带吸收系数 | 计算下层大气及地表的辐射通量和加热。该配置固定水汽混合比为 10⁻⁷，使用相应的第一组含水量表值 |
| `nlte/` | CO₂ 各同位素分子的能级、谱线组和逃逸因子等 | 计算上层大气 CO₂ 15 μm 非局地热力学平衡冷却 |

太阳光谱文件覆盖 2014-10-18 20:00 至 2023-06-25 20:00 UTC。代码在记录之间使用前一条值，早于首条会报错，晚于末条将沿用最后一条记录。解释跨出这一时段的模拟时要考虑辐照度已保持不变。[逐日光谱读取与选择](../src/irradiance.jl)

模型内部的数密度使用 m⁻³，长度使用 m，速度使用 m/s，温度使用 K。地理经纬度输入以东经、北纬的度数表示。全球结果的 `lon`、`lat` 字段为弧度，`sza_deg` 为度。绘制密度图时乘 10⁻⁶ 即可转成 cm⁻³。[初始表与文件校验值](../data/initialization/README.md) · [辐射数据来源与校验值](../data/physical_inputs/README.md) · [CO₂ 光谱数据](../data/physical_inputs/nlte/README.md) · [输出字段和单位](../src/global_driver.jl)
