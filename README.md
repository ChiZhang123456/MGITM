# MGITM.jl

MGITM.jl 是火星全球电离层与热层模型（Mars Global Ionosphere Thermosphere Model，M-GITM）的 Julia 实现。它从火星中性大气和电离层剖面冷启动，用太阳光谱驱动光化学和加热，计算各成分密度、温度与风场。可运行单根大气柱或具有球面水平输运的全球模型，全球网格间距可在配置文件中设置。两个求解器都能在 Windows 原生 Julia 中运行，只依赖 Julia 标准库。

| 想了解什么 | 从哪里开始 |
| --- | --- |
| 运行需要哪些文件，单位是什么，哪些参数能改 | [模型输入](docs/INPUTS.md) |
| 中性气体怎样输运，温度和离子密度怎样演化 | [控制方程与数值方法](docs/EQUATIONS.md) |
| 每条化学反应的反应物、产物、速率及 O₂⁺ 的收支 | [56 条反应及速率系数](docs/CHEMISTRY.md) |
| 如何重跑原版 Fortran，以及 Julia 各字段的误差 | [Fortran 基准](reference/README.md) · [全球逐项结果](validation/global_results/fields.tsv) · [一维柱逐项结果](validation/native_results/fields.tsv) |

## 安装与运行

全球配置文件的默认设置为 30 × 15 × 120、一个火星日。可以按经纬度和高度间距定义网格，按 UTC、太阳黄经、近日点或远日点选择起始时刻，并指定模拟时长及太阳活动水平。在仓库根目录先运行 `julia --project=. examples/run_global.jl --check MGITM.cfg` 预览参数，再运行 `julia --project=. --threads=12 examples/run_global.jl MGITM.cfg runs/config/global.bin`。[MGITM.cfg](MGITM.cfg) · [参数说明](docs/INPUTS.md)

在 Julia 的 REPL 中安装固定版本。私有仓库需要当前 Git 凭据有读取权限。已在 Windows、Julia 1.12.6 下验证。包声明的最低兼容版本为 Julia 1.10。

```julia
ENV["JULIA_PKG_USE_CLI_GIT"] = "true"   # 使用本机已获仓库访问权的 Git 凭据
using Pkg
Pkg.add(url="https://github.com/ChiZhang123456/MGITM.git", rev="v0.2.0")
using MGITM
```

以下代码从随包输入运行模型，提取末帧全球 O₂⁺ 数密度并保存完整输出。

```julia
column = run_column()                     # 65°E，0°N，120 个高度
globe = run_global()                      # 16 经度 × 8 纬度 × 120 高度
@show last(globe.times)                   # UTC
@show size(last(globe.frames))            # (16, 8, 120, 44)

i = findfirst(==("O2+"), globe.fields)
o2plus_m3 = last(globe.frames)[:, :, :, i]
alt_km = last(globe.frames)[1, 1, :, findfirst(==("alt"), globe.fields)] ./ 1000
write_global("global.bin", globe)
```

可向 `run_global("my_global.in")` 传入基于默认配置编辑的输入文件，也可用 `run_column(; longitude_deg=65, latitude_deg=0)` 选取单柱位置。全球每帧的轴顺序为经度、纬度、高度、字段，字段名与单位保存在 `globe.fields`、`globe.units`。单柱每帧为高度 × 字段。

如果已将仓库克隆到本地，可在仓库根目录执行下列命令。Julia 完成模拟。Python 3.10 或更高版本、NumPy 和 Matplotlib 用于读取 Fortran 参考输出、逐点比较和绘图。

```powershell
julia --project=. -e "using Pkg; Pkg.test()"
julia --project=. examples/run_native_column.jl
julia --project=. --threads=8 examples/run_global.jl
python validation/compare_native.py
python validation/compare_global.py
python examples/plot_global_composition.py
```

## 模型输入和控制方程

`data/cases/` 下的 UAM 文件指定 UTC、网格、时间步限制、输出间隔、尘埃和物理开关。模型另读中性大气与电子密度初始剖面、地表反照率与热惯量地图、火星处 59 个波段的逐日太阳辐照度，以及吸收截面和红外辐射系数。太阳天顶角由 UTC 和格点经纬度计算。随包提供完整的基准运行输入。[输入表、单位与可调参数](docs/INPUTS.md)

八种主要中性成分共用水平风，分别推进垂直风和数密度。控制方程包括球面上的成分连续性、动量及中性气体热力学方程。中性温度由压缩与膨胀、太阳加热、辐射冷却、热传导和重力波等过程更新。基准启用离子和中性化学，关闭离子平流。七种正离子按局地生成与损失演化，电子密度在化学步之后由电荷准中性确定。离子温度和电子温度采用经验闭合。[方程、物理开关与边界条件](docs/EQUATIONS.md)

化学网络包含 10 条光电离、6 条光解离和 40 条粒子碰撞反应。以 O₂⁺ 为例，O₂ 的直接光电离、CO₂⁺ 与 O 的反应，以及 O⁺ 与 CO₂ 的反应都能生成 O₂⁺。它可与电子解离复合产生两个 O 原子，也可与含氮组分反应。[全部反应、速率和 O₂⁺ 收支式](docs/CHEMISTRY.md)

## 与原版 Fortran 的对比

两个实现使用相同的 UAM 输入和物理表，从 2017-11-21 00:00:00 UTC 推进到 00:02:00 UTC。全球网格覆盖 0 至 300 km，垂直间距 2.5 km。短时冷启动检验初值和 28 个时间步的数值推进，长期平衡态及其他物理配置需要单独验证。[原版版本与构建步骤](reference/README.md)

| 算例 | 输出时刻 | 逐项比较 | 结果 |
| --- | ---: | ---: | --- |
| 65°E 赤道单柱，120 层 | 5 | 52 个字段，共 31,200 个值 | 全部通过预设容差 |
| 全球，16 × 8 × 120 | 2 | 44 个字段，共 1,351,680 个值 | 全部通过预设容差 |

全球中性温度最大绝对差为 0.00881 K。O₂⁺ 数密度最大绝对差为 34.88 m⁻³，对全部非零参考点求得的最大相对差为 0.00265%。全球时间步长最大绝对差为 1.33 × 10⁻¹⁴ s。[各字段误差与容差](validation/global_results/fields.tsv) · [时间步比较](validation/global_results/timesteps.tsv) · [Windows 独立运行记录](validation/global_results/standalone_windows.json)

下图取末帧全球面积加权平均 O₂⁺ 数密度达到峰值的高度（148.75 km）。前两幅共享数密度色标，白线为太阳天顶角 90°。右图为 Julia 相对 Fortran 的逐格差异。

![148.75 km 高度处的 Fortran 和 Julia 全球 O₂⁺ 数密度，以及相对差异](examples/figures/global_o2plus_map.png)

昼侧和夜侧各自按网格面积加权平均，剖面覆盖全部 120 层。[七种离子与电子的高度剖面](examples/figures/global_ion_profiles.png) · [十二种中性成分的高度剖面](examples/figures/global_neutral_profiles.png) · [绘图数值](validation/global_results/composition_profiles.tsv)

### 30 × 15 × 120 全球模型的一个火星日

两版从同一 UTC 和物理输入冷启动，经过 19,023 步到达 2017-11-22 00:39:35 UTC。末帧在 148.75 和 198.75 km 的 O 数密度最大逐格相对差分别为 0.0304% 和 0.0439%，CO₂ 分别为 0.0806% 和 0.1128%。检查全部 120 层，O 的最大相对差为 12.48%，位于 38.75 km、18°E、60°S。[O 全球图](examples/figures/sol30_neutral_o.png) · [CO₂ 全球图](examples/figures/sol30_neutral_co2.png) · [末帧地图统计](validation/sol30/neutral_summary.tsv) · [首末帧逐字段比较](validation/sol30/fields.tsv)

## 来源

物理模型对应固定的 Fortran M-GITM 版本 `278544ca`。引用模型时请注明原模型，使用太阳光谱时请同时注明 FISM-M 数据来源。[上游源码](https://github.com/dpawlows/MGITM/tree/278544ca392c4498e0c195765399ea4fde77b1a5) · [Bougher 等，2015](https://doi.org/10.1002/2014JE004715) · [Thiemann 等，2017](https://doi.org/10.1002/2016JA023512) · [来源及许可声明](NOTICE.md)
