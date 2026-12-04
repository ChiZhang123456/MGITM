# 火星基准的控制方程

本文对应随包的 16 × 8 × 120 全球冷启动算例。模型在火星自转坐标系中求解可压缩、多组分中性大气，允许各主要中性成分具有各自的垂直速度。七种正离子的数密度由局地光化学更新，电子数密度由电荷准中性闭合。全球算例采用球面水平输运，单柱算例沿用相同的垂直和源项求解器。[全球配置](../data/cases/global.in) · [全球推进](../src/global_driver.jl) · [单柱推进](../src/native_driver.jl)

## 状态与单位

取东经 $\lambda$、纬度 $\phi$、半径 $r=3\,388\,250\ {\rm m}+z$，东、北、径向向上为正。八种参与动力输运的中性成分为 CO₂、CO、O、N₂、O₂、Ar、He 和 N(⁴S)。其数密度为 $n_s$（m⁻³），单粒子质量为 $m_s$（kg），垂直速度为 $w_s$（m/s）。它们共用水平速度 $(u,v)$ 和中性温度 $T_n$（K）。另外四种中性成分为 H、N(²D)、NO 和 C。后面三种由局地化学更新，H 在该网络内的生成率和损失率均为零。混合气体的动力学质量密度和源项步结束时的整体垂直速度按八种主要成分求和。[状态与源项更新](../src/native_dynamics.jl) · [混合风速](../src/sources.jl)

$$
\rho=\sum_s m_s n_s,\qquad w=\rho^{-1}\sum_s m_s n_s w_s .
$$

水平方程和源项保存的内部温度变量为 $\Theta$（m²/s²），代码计算 $p=\rho\Theta$（Pa）和 $T_n=\Theta\,U_T$，其中 $U_T=\bar m/k_B$。理想混合气体有 $\bar m=\sum_s m_sn_s/\sum_s n_s$。复现代码计算 $U_T$ 时先对中性数密度施加 $10^3$ m⁻³ 下限，并在先前求得的主要成分总数密度分母中加 $1$ m⁻³。$\rho$、$p$、$U_T$、混合比热和 $\gamma$ 在分裂算法的指定阶段刷新，因此比较输出时应保留这些刷新时序。[压力更新](../src/native_dynamics.jl) · [温度换算和输运系数](../src/rates.jl) · [混合气体比热及 $\gamma$](../src/mixture.jl)

## 径向动力学

下标 $V$ 表示仅作用垂直输运算子。下面的微分式表示各 RK 子步中离散的动力学项，数值扩散、组分摩擦和限幅另述。连续性方程在对数数密度上推进。[垂直求解器](../src/vertical.jl)

$$
\left.\partial_t\ln n_s\right|_V
=-w_s\partial_r\ln n_s-\partial_r w_s-\frac{2w_s}{r}.
$$

令 $\Omega=2\pi/(88775\ {\rm s})$，径向重力 $g_r=-3.73\,[3\,388\,250\ {\rm m}/r]^2$ m/s²。每个成分的垂直动量包含自身平流、分压梯度、重力、曲率、自转和 He 的热扩散修正。[垂直动量子步](../src/vertical.jl) · [几何常数](../src/native_dynamics.jl)

$$
\begin{aligned}
\left.\partial_t w_s\right|_{V,\mathrm{dyn}}
={}&-w_s\partial_r w_s
-\frac{k_B}{m_s}\big(T_n\partial_r\ln n_s+\partial_r T_n\big)
+g_r+\frac{u^2+v^2}{r}\\
&+\Omega^2r\cos^2\phi+2\Omega u\cos\phi
+\mathbf{1}_{s=\mathrm{He}}\frac{k_B}{4m_s}\partial_r T_n .
\end{aligned}
$$

中性成分间的碰撞摩擦用八组分线性方程隐式求解，相互作用频率来自成分对的二元扩散系数。涡扩散随后给各组分垂直速度加上 $-K_{zz}\partial_r\ln(m_s n_s/\rho)$。基准启用垂直阻尼，每个 RK 子步按上游离散式直接扣除 $w_s/\tau$，其中 $\tau=15-5[1-\exp(-z/(40\,{\rm km}))]$。这一扣减项在代码中没有额外的 $\Delta t$ 因子。子步将 $w_s$ 限制在 ±25 m/s。[组分摩擦、阻尼和限幅](../src/vertical.jl) · [涡扩散系数](../src/mars_forcing.jl)

径向算子还以整体垂直风平流 $u$ 与 $v$，并用物理温度 $T_n$ 计算平流和绝热压缩。每个高度上的 $\gamma$ 来自当步混合成分。[垂直温度更新](../src/vertical.jl)

$$
\begin{aligned}
\left.\partial_t (u,v)\right|_V&=-w\partial_r(u,v),\\
\left.\partial_t T_n\right|_V&=-w\partial_r T_n-(\gamma-1)T_n
 \left(\partial_r w+\frac{2w}{r}\right).
\end{aligned}
$$

## 球面水平方程

在同一高度定义 $D_x=(r\cos\phi)^{-1}\partial_\lambda$、$D_y=r^{-1}\partial_\phi$、$A_h=uD_x+vD_y$ 和水平速度散度 $\delta_h=D_xu+D_yv-v\tan\phi/r$。下标 $H$ 表示水平算子。它推进 $\rho$、八个 $n_s$、$\Theta$、三个整体风速和八个 $w_s$，共 21 个量。以下公式略去每个变量单独计算的 Rusanov 数值耗散。[水平重建与推进](../src/global_horizontal.jl)

$$
\begin{aligned}
\left.\partial_t q\right|_H&=-A_hq-q\delta_h,
&&q\in\{\rho,n_1,\ldots,n_8\},\\
\left.\partial_t\Theta\right|_H&=-A_h\Theta-(\gamma-1)\Theta\delta_h,\\
\left.\partial_t w\right|_H&=-A_hw,\qquad
\left.\partial_t w_s\right|_H=-A_hw_s .
\end{aligned}
$$

$$
\begin{aligned}
\left.\partial_t u\right|_H={}&-A_hu-\frac{u(w-v\tan\phi)}r
-D_x\Theta-\frac{\Theta}{\rho}D_x\rho
+2\Omega(v\sin\phi-w\cos\phi),\\
\left.\partial_t v\right|_H={}&-A_hv-\frac{vw+u^2\tan\phi}{r}
-D_y\Theta-\frac{\Theta}{\rho}D_y\rho
-\Omega^2r\cos\phi\sin\phi-2\Omega u\sin\phi .
\end{aligned}
$$

由 $p=\rho\Theta$，连续形式的压力加速度为 $-\rho^{-1}\nabla_h p$。实际离散分别重建 $\rho$ 和 $\Theta$ 的梯度，再组合成上式。经度周期延拓。跨极点的邻格为相差 180° 经度的反射纬度，东风和北风均反号，径向量及标量按原符号交换。[边界映射](../src/global_grid.jl) · [水平求解器](../src/global_horizontal.jl)

## 温度与风的物理源项

用 $\Theta$ 写出基准温度源项的一步更新。$Q_{\rm LTE}$ 为下层大气净辐射率，$C_{15}$ 为 CO₂ 的 15 μm 非 LTE 冷却率，$Q_{\rm GW}$ 为重力波净加热率，均以 K/s 表示。$H_{\rm EUV}$ 与 $C_{\rm O}$ 分别是程序已换算为 $\Theta$/s 的太阳 EUV 加热和原子氧精细结构冷却。[源项组合](../src/sources.jl) · [辐射与化学调用顺序](../src/global_sources.jl)

$$
\Theta^{\,\mathrm{after}}-\Theta^{\,\mathrm{before}}
=\Delta t\left[\frac{Q_{\rm LTE}-C_{15}+Q_{\rm GW}}{U_T}
               +H_{\rm EUV}-C_{\rm O}\right]
  +\Delta\Theta_{\rm cond}+\Delta\Theta_{\rm chem}.
$$

热传导增量 $\Delta\Theta_{\rm cond}$ 由径向隐式三对角求解给出，使用混合热导率和体积热容 $\rho c_p$。该参考离散省略扩散系数的梯度贡献。水平风的黏性项也沿径向隐式求解，使用黏度和 $\rho$，另加参数化重力波产生的东、北向加速度。基准保留化学加热的接口，当前反应网络给出 $\Delta\Theta_{\rm chem}=0$。焦耳加热、极光加热和离子拖曳开关均关闭。[传导离散](../src/conduction.jl) · [火星重力波与 O 冷却](../src/mars_forcing.jl) · [CO₂ 冷却](../src/native_nlte.jl) · [太阳与下层辐射](../src/native_radiation.jl)

## 光化学与等离子体闭合

每一格的化学方程为 $\partial_t n_a|_{\rm chem}=P_a-L_a$，$P_a$、$L_a$ 是按体积计的总生成和损失率（m⁻³ s⁻¹）。令 $\ell_a=L_a/(n_a+\epsilon_a)$，一步半隐式更新为

$$
n_a^{\,\rm new}=\frac{n_a+\Delta t\,P_a}{1+\Delta t\,\ell_a},
\qquad
n_e^{\,\rm new}=\sum_{\text{七种正离子}}n_i^{\,\rm new}.
$$

正离子的 $\epsilon_a=10^{-6}$ m⁻³，中性成分的 $\epsilon_a=0.1$ m⁻³。七种离子为 O⁺、O₂⁺、CO₂⁺、N₂⁺、NO⁺、CO⁺ 和 C⁺，均带一个正电荷。全球基准关闭离子平流、离子压强梯度、离子重力、电场漂移及中性风对离子的拖曳，离子速度的三个输出分量为零。中性大气演化及太阳天顶角仍可通过光学厚度和反应率改变局地离子数密度。[反应网络](CHEMISTRY.md) · [数密度更新](../src/chemistry.jl) · [配置开关](../data/cases/global.in)

$T_e$ 与 $T_i$ 由经验高度函数给定，以下仅在本段中将 $h$ 取为以 km 表示的高度数值。$T_*$ 为最高一个严格低于 130 km 的物理层的 $T_n$，基准网格中该层位于 128.75 km。上游在昼侧和夜侧都使用此温度参数化。[等离子体温度闭合](../src/thermal.jl)

$$
T_e(h)=
\begin{cases}
T_n(h), &h<130,\\
T_*+(810-T_*)(h-130)/50, &130\le h\le180,\\
1825+1315\tanh[(h-241)/60], &h>180 ,
\end{cases}
\quad
T_i(h)=
\begin{cases}
T_n(h), &h<180,\\
10^{2.243+(h-180)/95}, &180\le h\le300,\\
T_e(h), &h>300 .
\end{cases}
$$

## 时间推进与垂直边界

1. 在 120 个物理高度中心和 128 个水平格点上更新压强、混合比热和声速 $c_s=\sqrt{\gamma\Theta}$。垂直 CFL 特征速度为 $\max_s|w_s|+c_s$。水平 CFL 使用 $(|u|+c_s)/\Delta x+(|v|+c_s)/\Delta y$ 的倒数乘以 CFL 系数。每一步采用这两项上限的全球最小值，并限制到算例结束时刻。基准 CFL 系数为 0.7。[垂直 CFL](../src/timestep.jl) · [全球共享步长](../src/global_grid.jl)
2. 各柱先执行垂直四阶段 Runge Kutta（RK4），再依次计算物理源项和局地化学。全球模式随后交换边界并执行一次水平显式更新。垂直和水平输运均使用单调中心（MC）限制器和局地 Rusanov 耗散，整个分裂步的时间精度不能从垂直 RK4 的阶数单独推断。[分裂顺序](../src/global_driver.jl) · [逐柱源项](../src/global_sources.jl)
3. 上下边界各有两层虚拟格。上界令 $T_n,u,v$ 延用顶层值，按各成分尺度高度外推数密度。整体风向上时延拓垂直外流，向下时反射垂直速度。下界整体风虚拟格置零，O 与 N(⁴S) 的对数数密度和垂直风使用专门的外推或反射条件。下层辐射更新可设置底部虚拟格温度。热传导另用固定底值、顶端零梯度边界。[动力学边界](../src/vertical.jl) · [热传导边界](../src/conduction.jl)

随包全球算例验证了 2017-11-21 00:00:00 至 00:02:00 UTC 的冷启动演化。该时段包含 28 个共享时间步。长期平衡、离子水平输运及其他行星配置需要相应的独立验证。[基准输入](../data/cases/global.in)
