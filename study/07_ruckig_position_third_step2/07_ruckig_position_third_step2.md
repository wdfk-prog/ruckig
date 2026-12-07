<meta name="referrer" content="no-referrer" />

# Ruckig 三阶位置轨迹：Step2 指定时间求解与候选搜索

> 摘要：解析 Ruckig 位置 Step2 的指定时间求解机制，梳理 UDDU、UDUD 候选结构、三至六次方程求根、可变 Jerk、退化轨迹及搜索顺序，说明 time_none_smooth 的未启用状态，并提供源码速查关系。

[TOC]

Ruckig 是在线轨迹生成（Online Trajectory Generation，OTG）库，在位置、速度、加速度边界及 Jerk（加加速度，即加速度对时间的导数）限制下构造运动轨迹。三阶位置 Step1 求解最短时间及可行时间边界；Step2 则在同步时间已确定后，为需要重新求解的自由度构造满足该时间的轨迹。两者沿用同一套分段恒定 Jerk 运动学模型，差别在于已知条件与待求变量，而不是采用不同的运动学原理。[S1][S2][S3] 源码节选遵循上游 MIT 许可。[S7]

## 1. Step2 的入口与求解任务

`include/ruckig/calculator_target.hpp` 的时间同步阶段先确定当前自由度（Degree of Freedom，DoF，即独立受控运动轴）的主体轨迹时间。其值不包括预处理制动阶段和附加加速阶段：

```cpp
const double t_profile = traj.duration - p.brake.duration - p.accel.duration;
```

当已有 Step1 极值轨迹可以直接复用，或者相应同步策略允许跳过重新计算时，不必调用 Step2。需要重新计算且使用三阶位置接口时，`TargetCalculator::calculate()` 进入以下位置控制分支（连续源码节选）：[S2]

```cpp
if (!std::isinf(inp.max_jerk[dof])) {
    PositionThirdOrderStep2 step2 {t_profile, p.p[0], p.v[0], p.a[0], p.pf, p.vf, p.af, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
    found_time_synchronization = step2.get_profile(p);
}
```

```mermaid
flowchart TD
    A["各自由度 Step1：Block"] --> B["同步时间确定"]
    B --> C["时间同步：计算 t_profile"]
    C --> D{"可以复用或跳过？"}
    D -->|是| E["沿用已有 Profile"]
    D -->|否，三阶位置接口| F["PositionThirdOrderStep2::get_profile()"]
    F --> G["尝试不同候选结构并校验"]
    G -->|成功| H["写入当前自由度 Profile"]
    G -->|全部失败| I["ErrorSynchronizationCalculation 或异常"]
```

Step2 不负责重新计算 Block，也不决定全局同步时间。它接收已经确定的主体轨迹时间 `tf`，通过引用修改 `Profile`；找不到有效候选时返回 `false`，调用方按 `throw_error` 配置抛出异常或返回 `Result::ErrorSynchronizationCalculation`。[S2]

| 对比 | Position Step1 | Position Step2 |
| --- | --- | --- |
| 初末位置、速度、加速度及运动限制 | 已知 | 已知 |
| 主体轨迹总时间 | 待求 | 已知 |
| 七阶段时间 | 待求 | 待求 |
| 结果 | Block，含最短时间与可能的不可行区间 | 满足指定时间的 Profile |
| 候选管理 | 极值轨迹与时间可行性 | 第一个通过校验的候选 |

例如，从静止出发、最终停车，位移 3 m，速度限制 ±2 m/s，加速度限制 ±1 m/s²，Jerk 限制 2 m/s³。最短时间轨迹可以取 `[0.5, 1, 0.5, 0, 0.5, 1, 0.5]`，总时间为 4 s。指定 6 s 时，一条有效的双加速度平台候选时间为 `[0.5, 0.1139990637, 0.5, 3.7720018727, 0.5, 0.1139990637, 0.5]`，中间速度约为 0.614 m/s。

![相同位移下4秒最短时间轨迹和6秒指定时间候选的加速度速度与位移](images/01-step1-step2.png)

图中曲线由 UDDU 的分段运动学方程积分得到，两条轨迹均到达 3 m 且终末速度、加速度为零。6 s 示例用于说明指定时间如何改变平台分配，不表示完整求解器一定选择该候选。[S5]

## 2. 构造函数与统一求解关系

`PositionThirdOrderStep2::PositionThirdOrderStep2()` 保存边界条件、指定时间和约束，预计算位置差 `pd`、速度差 `vd`、加速度差 `ad`、时间及加速度的各次幂。后续常见的两个公共量为：[S1]

```cpp
    g1 = -pd + tf*v0;
    g2 = -2*pd + tf*(v0 + vf);
```

`g1` 是保持初始速度得到的参考位移与目标位移之差；`g2/2` 是按初末平均速度计算的参考位移与目标位移之差。两者均为代数公共量，并不额外施加运动约束。`get_profile()` 使用与 `g1` 等价的比较选择优先搜索方向。

对每个恒定 Jerk 阶段，使用下列关系即可从阶段初始状态计算终点：

$$
\begin{aligned}
a'&=a+j\tau,\\
v'&=v+a\tau+\frac12j\tau^2,\\
p'&=p+v\tau+\frac12a\tau^2+\frac16j\tau^3.
\end{aligned}
$$

这里 $\tau$ 为当前阶段时长，$j$ 为该阶段 Jerk，$p,v,a$ 为阶段初值。对于线性运动，量纲依次为 s、m/s³、m、m/s、m/s²。通过七段积分满足末端位置、速度、加速度及总时间约束：

$$
\sum_{i=0}^{6}t_i=T,\qquad p(T)=p_f,\quad v(T)=v_f,\quad a(T)=a_f.
$$

其中 $T=t_f$，$p_d=p_f-p_0$，$v_d=v_f-v_0$，$a_d=a_f-a_0$。以下以正方向搜索为例，令 $A=a_{\max}>0$、$B=a_{\min}<0$、$J=j_{\max}>0$；反方向搜索时源码交换上下限并改变 Jerk 符号。

不同候选的区别在于哪些阶段时间为零、哪些切换加速度固定，以及是否允许调整实际 Jerk。确定轨迹结构后，先使用速度、加速度及总时间约束消元，再由位移约束求解剩余未知量。前三个函数的长表达式主要是这一过程的代数展开，并非新的运动学公式。

## 3. 带匀速平台的四组候选

UDDU、UDUD 表示四个非零 Jerk 位置上的符号模式，对应七阶段符号序列：

- UDDU：`[+J, 0, -J, 0, -J, 0, +J]`。
- UDUD：`[+J, 0, -J, 0, +J, 0, -J]`。

若某阶段时间为零，则该段不发生实际运动。`VEL` 标记的候选要求 `t[3]` 存在匀速区间，`a[3]` 被设为零；它并不要求中间速度等于 `vMax`。这与 Step1 的极值候选设计不同。[S3]

![四类匀速平台候选在UDDU和UDUD下的加速度结构](images/02-velocity-profile-shapes.png)

图为独立的结构示例，初末加速度均为零，$J=2$ m/s³，$A=1$ m/s²，$B=-1$ m/s²。每行分别选择阶段时间 `[0.5,0.5,0.5,1,0.5,0.5,0.5]`、`[0.3,0,0.3,1,0.5,0.5,0.5]`、`[0.5,0.5,0.5,1,0.3,0,0.3]`、`[0.3,0,0.3,1,0.35,0,0.35]`，仅用于说明平台及符号结构，不表示各候选共享目标速度、位置或同步时间。[S5]

| 函数 | 主要未知量 | UDDU 求解 | UDUD 求解 | 位移 Newton 修正 |
| --- | --- | --- | --- | --- |
| `time_acc0_acc1_vel()` | 中间速度或平台时间分配 | 二次 | 一次 | 无 |
| `time_acc1_vel()` | `t[0]` | 四次 | 四次 | UDDU 一次 |
| `time_acc0_vel()` | `t[4]` | 四次 | 四次 | 两个分支均有 |
| `time_vel()` | `t[0]`，关联 `t[4]` | 三次特例、一般五次 | 六次 | 三次/五次最多一次；六次最多两次 |

### 3.1 time_acc0_acc1_vel()：两个加速度平台

源码位置：`position_third_step2.cpp` 第 41～75 行。[S1]

在 UDDU 中，第一平台加速度为 $A$，第二平台为 $B$，四个 Jerk 阶段时间可直接由加速度边界计算。设中间速度为 $W$，由速度约束可分别计算两个平台时间，再由总时间计算匀速时间。将其代入位移方程得到关于 $W$ 的二次方程。另一数学根在正常正向符号条件下会导致负的匀速时间，因此源码只构造一个根对应的候选。

UDUD 的两个加速度平台均为 $A$，末端速度约束直接确定 `t[1] + t[5]`，总时间约束确定 `t[3]`，仅剩两个平台的时间分配问题。在保持两平台时间总和不变时，第一平台时间越长，速度增量越早产生，位移也随之变化。位移关于第一平台时间是一次关系：

$$
D(t_1)=D(0)+A(t_3+A/J)t_1.
$$

其中 $D(0)$ 表示令第一平台时间为零的数学参考位移。源码直接用代数表达式计算 `t[1]`，无需通用求根器。

### 3.2 time_acc1_vel()：取消第一加速度平台

源码位置：第 77～163 行。[S1]

`t[1] = 0` 后，第一次切换加速度不再固定，选择 `t[0] = t` 作为未知量。由前两段 Jerk 积分得到中间速度：

$$
W(t)=v_0+\frac{a_0^2}{2J}+2a_0t+Jt^2.
$$

随后根据第二加速度平台及终末速度计算 `t[5]`，再用总时间计算 `t[3]`。带恒加速度平台的一侧，位移包含中间速度的二次项，因此代入 $W(t)$ 后产生四次项。两种符号结构均调用 `roots::solve_quart_monic()`。

| 步骤 | UDDU | UDUD |
| --- | --- | --- |
| 第二平台 | $B$ | $A$ |
| 时间根预筛选 | 非负根、`t_min`、`t_max` | 同左，时间上限表达式不同 |
| Newton 修正 | 若 `abs(a0 + jMax*t) > 16*DBL_EPSILON`，执行一次 | 不执行 |
| 七阶段重建 | `t[0]=t`、`t[2]=t+a0/jMax`，求 `t[3]`、`t[5]` | 同样流程，后半段符号不同 |
| 轨迹校验 | `UDDU, ACC1_VEL` | `UDUD, ACC1_VEL` |

UDDU 的 Newton 修正针对实际位移残差，而不是直接对首一多项式再求一次根。源码中的 `orig` 为位移误差，`deriv` 为其关于候选时间的导数，修正后的时间再用于重建各段。切换加速度非零的判断仅保护导数的一个公共因子，不是对所有可能的除零情形作保证。[S1]

### 3.3 time_acc0_vel()：取消第二加速度平台

源码位置：第 165～257 行。[S1]

与上一函数对称，`t[5] = 0`，未知量变为 `t[4] = t`。通过末端速度反推中间速度：

$$
\begin{aligned}
W_{\mathrm{UDDU}}(t)&=v_f+Jt^2-\frac{a_f^2}{2J},\\
W_{\mathrm{UDUD}}(t)&=v_f-Jt^2+\frac{a_f^2}{2J}.
\end{aligned}
$$

再利用第一平台的加速度 $A$ 计算 `t[1]`，剩余时间归入 `t[3]`。前半段位移包含中间速度的二次项，最终仍得到四次多项式。

值得关注的源码差异：两个分支的 `polynom[2] = 0` 表示一次项确实消失。以中间速度为参考时，前半段修正只有常数、二次、四次项，后半段修正只有常数、二次、三次项。这不是人为忽略一次项。

UDDU 分支在 `t > DBL_EPSILON` 时执行 Newton 修正；UDUD 分支没有同样的判断，直接计算 `t -= orig / deriv`。若零根进入修正，导数可能为零。这是静态代码所体现的数值边界风险，不能据此认定实际求解一定失败。

此外，Newton 块内部的 `h1` 是速度量纲的公共表达式，块外的 `h1` 是用于恢复 `t[1]` 的加速度量纲表达式。两者作用域和数学含义不同。

### 3.4 time_vel()：同时取消两个加速度平台

源码位置：第 259～488 行。[S1]

此时 `t[1] = t[5] = 0`，两个切换加速度均需计算。相对于前两组四次方程，这是最值得关注的变化：通过速度约束求出后半段时间时出现平方根，消除根式后形成高次多项式。一般 UDDU 使用五次方程，UDUD 使用六次方程。下面保留三个分支的实际求解思路。

一般情况下，两个分支仍选择 `t[0] = t`，令 `t[4] = h1`。由速度约束可恢复后半段时间：

$$
\begin{aligned}
h_{1,\mathrm{UDDU}}&=\sqrt{\frac{a_0^2+a_f^2}{2J^2}+\frac{2a_0t+Jt^2-v_d}{J}},\\
h_{1,\mathrm{UDUD}}&=\sqrt{\frac{a_f^2-a_0^2}{2J^2}-\frac{2a_0t+Jt^2-v_d}{J}}.
\end{aligned}
$$

| 阶段 | UDDU | UDUD |
| --- | --- | --- |
| `t[2]` | $t+a_0/J$ | $t+a_0/J$ |
| `t[3]` | $T-2(t+h_1)-(a_0+a_f)/J$ | $T-2(t+h_1)+a_d/J$ |
| `t[6]` | $h_1+a_f/J$ | $h_1-a_f/J$ |

公共搜索时间边界为 `tz_min = max(0.0, -a0/jMax)`、`tz_max = min((tf - a0/jMax)/2, (aMax - a0)/jMax)`，只用于候选预筛选；完整阶段时间及运动限制仍由轨迹校验确认。

#### 对称特例：三次方程

当初末速度、加速度均接近零，UDDU 的四个 Jerk 阶段具有相同时间 `t`。位移约束简化为：

$$
p_d=Jt^2(T-2t).
$$

`time_vel()` 中的完整三次特例代码块（外层条件及循环，原始源码节选）：

```cpp
if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(vf) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
    std::array<double, 4> polynom;
    polynom[0] = 1;
    polynom[1] = -tf/2;
    polynom[2] = 0;
    polynom[3] = pd/(2*jMax);

    auto roots = roots::solve_cubic(polynom[0], polynom[1], polynom[2], polynom[3]);
    for (double t: roots) {
        if (t > tf/4) {
            continue;
        }

        // Single Newton step (regarding pd)
        if (t > DBL_EPSILON) {
            const double orig = -pd + jMax*t*t*(tf - 2*t);
            const double deriv = 2*jMax*t*(tf - 3*t);
            t -= orig / deriv;
        }

        profile.t[0] = t;
        profile.t[1] = 0;
        profile.t[2] = t;
        profile.t[3] = tf - 4*t;
        profile.t[4] = t;
        profile.t[5] = 0;
        profile.t[6] = t;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }
}
```

上面摘录的闭合大括号对应上游 `else` 之前的特例分支结束位置；一般 UDDU 位于该 `else` 内，UDUD 在其后。如果三次特例没有成功，不会回到一般 UDDU 分支，而是继续尝试 UDUD。

#### 一般 UDDU：五次方程

`time_vel()` 构造首一五次多项式后，不使用通用五次解析公式，而是先计算四次导数的零点。前篇 `roots.hpp` 的多项式求值、首一化求导、四次解析求根及区间搜索在此处串联起来。[S1][S4]

```cpp
auto deriv = roots::poly_monic_derivative(polynom);
auto dderiv = roots::poly_derivative(deriv);

// Solve 4th order derivative analytically
auto d_extremas = roots::solve_quart_monic(deriv[1], deriv[2], deriv[3], deriv[4]);
```

驻点将原多项式划分为单调区间；区间端点异号时，可调用安全 Newton 方法 `shrink_interval()` 搜索一个根。仅检测异号会漏掉与横轴相切的重根，因此还需要对驻点本身执行近零判断。

![五次多项式的驻点划分与异号区间搜索示意](images/03-derivative-partition.png)

图使用教学多项式 $P(t)=t^5-5t^3+4t$，在 `[0.1, 2.2]` 内的两个驻点约为 0.544、1.644，两个正根为 1、2。这不是某组真实 Step2 输入生成的多项式，只用于说明求导降阶与分区搜索的关系。[S5]

`time_vel()` 的 UDDU 搜索循环（原始源码节选，`check_root` 为前面定义的候选校验 lambda）：

```cpp
for (double tz: d_extremas) {
    if (tz >= tz_max) {
        continue;
    }

    const double orig = roots::poly_eval(deriv, tz);
    if (std::abs(orig) > roots::tolerance) {
        tz -= orig / roots::poly_eval(dderiv, tz);
    }

    const double val_new = roots::poly_eval(polynom, tz);
    if (std::abs(val_new) < 64 * std::abs(roots::poly_eval(dderiv, tz)) * roots::tolerance) {
        if (check_root(tz)) {
            return true;
        }
    } else if (roots::poly_eval(polynom, tz_current) * val_new < 0) {
        if (check_root(roots::shrink_interval(polynom, tz_current, tz))) {
            return true;
        }
    }
    tz_current = tz;
}
const double val_max = roots::poly_eval(polynom, tz_max);
if (roots::poly_eval(polynom, tz_current) * val_max < 0) {
    if (check_root(roots::shrink_interval(polynom, tz_current, tz_max))) {
        return true;
    }
} else if (std::abs(val_max) < 8 * DBL_EPSILON) {
    if (check_root(tz_max)) {
        return true;
    }
}
```

`tz_current` 初始为 `tz_min`。循环依次处理排序后的非负驻点，先修正导数零点，再尝试驻点近零或异号区间，最后处理 `tz_max`。这些阈值属于该版本的数值策略，并不是普适的重根判定定理；例如源码未在每次驻点修正后重新进行完整的上下界筛选。

`check_root()` 另外执行最多一次针对原始位移的 Newton 修正，具有 `isnan` 与导数绝对值判断，然后恢复 `t[0]`、`t[2]`、`t[3]`、`t[4]`、`t[6]` 并调用 `check_with_timing<UDDU, VEL>()`。这一步能够拒绝不满足实际运动学约束的数学候选，包括消除根式时可能产生的增根。

#### UDUD：六次方程

UDUD 的六次多项式先连续两次首一化求导，降为四次多项式，再从低阶向高阶逐层搜索。[S1]

`time_vel()` 的 UDUD 导数分区构造（连续源码节选）：

```cpp
std::array<double, 6> deriv = roots::poly_monic_derivative(polynom);
std::array<double, 5> dderiv = roots::poly_monic_derivative(deriv);

double dd_tz_current {tz_min};
roots::Set<std::pair<double, double>, 6> dd_tz_intervals;

auto dd_extremas = roots::solve_quart_monic(dderiv[1], dderiv[2], dderiv[3], dderiv[4]);
for (double tz: dd_extremas) {
    if (tz >= tz_max) {
        continue;
    }

    const double orig = roots::poly_eval(dderiv, tz);
    if (std::abs(orig) > roots::tolerance) {
        tz -= orig / roots::poly_eval(roots::poly_derivative(dderiv), tz);
    }

    if (roots::poly_eval(deriv, dd_tz_current) * roots::poly_eval(deriv, tz) < 0) {
        dd_tz_intervals.insert({dd_tz_current, tz});
    }
    dd_tz_current = tz;
}
if (roots::poly_eval(deriv, dd_tz_current) * roots::poly_eval(deriv, tz_max) < 0) {
    dd_tz_intervals.insert({dd_tz_current, tz_max});
}
```

区间容器中存放五次导数可能存在根的异号区间。其后，`time_vel()` 的 UDUD 分支对这些区间调用 `shrink_interval(deriv, ...)`，得到六次多项式的驻点，再通过相同的近零与异号策略搜索六次多项式：

```cpp
for (auto interval: dd_tz_intervals) {
    const double tz = roots::shrink_interval(deriv, interval.first, interval.second);

    if (tz >= tz_max) {
        continue;
    }

    const double p_val = roots::poly_eval(polynom, tz);
    if (std::abs(p_val) < 64 * std::abs(roots::poly_eval(dderiv, tz)) * roots::tolerance) {
        if (check_root(tz)) {
            return true;
        }

    } else if (roots::poly_eval(polynom, tz_current) * p_val < 0) {
        if (check_root(roots::shrink_interval(polynom, tz_current, tz))) {
            return true;
        }
    }
    tz_current = tz;
}
if (roots::poly_eval(polynom, tz_current) * roots::poly_eval(polynom, tz_max) < 0) {
    if (check_root(roots::shrink_interval(polynom, tz_current, tz_max))) {
        return true;
    }
}
```

```mermaid
flowchart TD
    A["六次多项式"] --> B["首一化求导：五次"]
    B --> C["首一化求导：四次"]
    C --> D["四次解析求根，修正驻点"]
    D --> E["收集五次导数异号区间"]
    E --> F["shrink_interval：求五次导数的根"]
    F --> G["六次方程分区、驻点近零或异号求根"]
    G --> H["原始位移残差 Newton 修正"]
    H --> I["恢复阶段时间并校验"]
```

与五次分支相比，六次分支的 `check_root()` 首先执行一次位移 Newton 修正；重新计算残差后，若 `abs(orig) > 1e-9`，再执行第二次修正。六次分支的末区间仅采用异号判断，未设置与五次分支完全相同的 `val_max` 近零补充判断；对五次导数的分区构造也只收集异号区间。因此该流程应理解为特定求解器的候选搜索，而不是保证枚举任意高次多项式全部实根的通用算法。

## 4. time_acc0_acc1()：无匀速平台与实际 Jerk

源码位置：第 490～542 行。[S1]

前四个求解函数固定实际 Jerk 为 `jMax`。`time_acc0_acc1()` 则在 `t[3] = 0`、两个加速度平台保留的条件下，把实际使用的 Jerk `jf` 也作为未知量，分初末加速度为零和一般情况两组 UDDU 候选。这样既能保持切换加速度满足边界结构，又能改变 Jerk 阶段占用的时间。

初末加速度近零时，`time_acc0_acc1()` 直接使用以下完整分支：

```cpp
if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
    const double h1 = 2*aMin*g1 + vd_vd + aMax*(2*pd + aMin*tf_tf - 2*tf*vf);
    const double h2 = ((aMax - aMin)*(-aMin*vd + aMax*(aMin*tf - vd)));

    const double jf = h2/h1;
    profile.t[0] = aMax/jf;
    profile.t[1] = (-2*aMax*h1 + aMin*aMin*g2)/h2;
    profile.t[2] = profile.t[0];
    profile.t[3] = 0;
    profile.t[4] = -aMin/jf;
    profile.t[5] = tf - (2*profile.t[0] + profile.t[1] + 2*profile.t[4]);
    profile.t[6] = profile.t[4];

    return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jf, vMax, vMin, aMax, aMin, jMax);
}
```

一般情况通过根式计算 `jf`，再恢复阶段时间；上游另有一组使用固定 Jerk 的公式已被注释，不属于执行路径。初末加速度近零的分支直接返回校验结果，不会在该函数内继续尝试一般分支。

`jf` 与 `jMax` 不是同一个概念：前者是轨迹使用的 Jerk，后者是约束。这里调用七参数版本的 `check_with_timing()`，额外校验 `abs(jf) < abs(jMax) + j_eps`。[S3]

## 5. time_acc1() 与 time_acc0()：特殊加速度平台

不带 `VEL` 的结构不必将 `a[3]` 置零。即使 `t[3] > 0`，该阶段也可能是非零恒加速度平台，此时速度线性变化而非恒定。`ACC0`、`ACC1` 是候选分类标记，不能仅凭名称断言所有实际加速度都严格达到正负极限。

`time_acc1()` 的四组候选如下（数字为允许非零的阶段下标，实际时长仍需校验）：[S1]

| 源码行 | ControlSigns | 阶段组合 | 主要区别 |
| --- | --- | --- | --- |
| 544～562 | UDDU | 0256 | `t[2]` 与 `t[4]` 同号，后者为零，保留第二平台 |
| 564～580 | UDUD | 2456 | 第一正 Jerk 阶段为零，采用后续切换结构 |
| 582～601 | UDDU | 23456 | `t[0]=0`，中间允许非零加速度平台，后段达到 `aMin` |
| 603～622 | UDUD | 23456 | `t[0]=0`，第二平台为 `aMax`，中间允许恒加速度 |

四个分支均使用固定 `jMax` 并以 `ReachedLimits::ACC1` 校验。第一、第二个分支不一定通过直接赋值将第二平台固定为某个极限；最终以积分和校验结果为准。

`time_acc0()` 则包含三组候选：[S1]

| 源码行 | 实际 ControlSigns | 阶段组合 | 校验标记 |
| --- | --- | --- | --- |
| 626～642 | UDUD | 0124 | NONE |
| 644～662 | UDDU | 01236 | NONE |
| 664～684 | UDDU | 01234 | ACC0 |

第二个分支的源码注释为 `UDUD`，但实际模板参数为 `ControlSigns::UDDU`，应以模板参数为准。前两个分支使用 `NONE`，也说明函数名与校验枚举不一定一一对应。求解仍然是利用初末状态及指定总时间消元，通过根式求取阶段时长。

## 6. time_none()：不强制特定极限平台的补充候选

源码位置：第 689～1012 行。[S1]

`NONE` 表示不使用特定平台的校验特化，不代表加速度为零、不允许出现平台或实际一定未达到任何极限。该函数包括固定 Jerk 的不同阶段组合、可变 Jerk 的候选，以及针对数值退化的补充分支。

### 6.1 固定阶段比例，反求实际 Jerk

`time_none()` 的第一个特例在初始速度及初末加速度接近零时进入：

```cpp
if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
    const double h1 = std::sqrt(tf_tf*vf_vf + pow2(4*pd - tf*vf));
    const double jf = 4*(4*pd - 2*tf*vf + h1)/tf_p3;

    profile.t[0] = tf/4;
    profile.t[1] = 0;
    profile.t[2] = 2*profile.t[0];
    profile.t[3] = 0;
    profile.t[4] = 0;
    profile.t[5] = 0;
    profile.t[6] = profile.t[0];

    if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
        return true;
    }
}
```

在正位移、初末状态均为静止、指定时间 $T>0$ 的特例中，上述公式简化为：

$$
j_f=\frac{32p_d}{T^3},\qquad a_{\mathrm{peak}}=\frac{8p_d}{T^2},\qquad v_{\mathrm{peak}}=\frac{2p_d}{T}.
$$

因此固定轨迹形状及位移时，总时间增加一倍，Jerk 变为原来的 1/8，峰值加速度变为 1/4，峰值速度变为 1/2。这是延长运动时间的另一种方式，不必强制保持最大 Jerk。

![相同位移下固定阶段比例的4秒和8秒轨迹对比](images/04-reduced-jerk.png)

理论算例：$p_d=1.024$ m，分别指定 4 s、8 s，阶段时间为 `[T/4, 0, T/2, 0, 0, 0, T/4]`，对应 `jf` 为 0.512、0.064 m/s³。两者均到达目标且终末速度、加速度为零；尚需由上层约束和轨迹校验判断能否采用。[S5]

需要注意，该特例的入口并未要求 `vf` 为零；当初末加速度严格为零时，这一固定时间比例只能产生零净速度变化，因此非零目标速度不匹配时仍需由 `Profile` 校验拒绝。这一正位移简式也不应直接外推到负位移分支。

### 6.2 其他正常与退化候选

下表用于直接定位 `time_none()` 的剩余求解分支，无须重复展开其多项式系数。[S1]

| 源码行 | ControlSigns | 阶段组合 | 求解及用途 |
| --- | --- | --- | --- |
| 707～768 | UDDU | 0234 | 初末加速度近零特例，四次方程、一次 Newton 修正；另有注释掉的分支 |
| 770～788 | UDUD | 0246 | 四个 Jerk 段，无恒值平台，根式求解 |
| 790～834 | UDDU | 0234 | 一般四次方程、一次 Newton 修正 |
| 836～853 | UDDU | 3456 | 初始恒加速度及末段平台，根式求解 |
| 855～904 | UDDU | 2346 | 四次方程、一次 Newton 修正，允许中间加速度平台 |
| 907～947 | UDUD | 0124 | 四次方程，直接重建候选时间 |
| 949～964 | UDDU | 012 | UZD 三阶段补充候选 |
| 966～994 | UDDU | 016 | UZU 三阶段补充候选，三次方程及可变 Jerk |
| 996～1009 | UDDU | 026 | UDU 三阶段补充候选 |

其中 UZD 表示 `+Jerk → 0 → -Jerk`，UZU 表示 `+Jerk → 0 → +Jerk`，UDU 表示 `+Jerk → -Jerk → +Jerk`（符号相对于当前搜索方向）。源码注释明确说明后三种三阶段结构用于补充可能因数值误差遗漏的候选。任一候选通过校验即返回 `true`，全部失败才返回 `false`。

## 7. time_none_smooth()：未接入搜索链的额外候选

源码位置：第 1014～1110 行，私有声明位于 `include/ruckig/position.hpp`。[S1][S6]

该函数使用固定 `jMax` 和 UDDU 符号结构，包含五组通过根式计算的阶段组合。它不是轨迹生成后再执行的滤波器，也没有额外的 Jerk 最小化、能量最小化或平滑度评价逻辑。

| 源码行 | 阶段组合 | 有效 Jerk 符号序列（含零 Jerk 段） |
| --- | --- | --- |
| 1015～1031 | 1236 | 0, −, 0, + |
| 1033～1050 | 0125 | +, 0, −, 0 |
| 1052～1068 | 0236 | +, −, 0, + |
| 1070～1089 | 2345 | −, 0, −, 0 |
| 1091～1107 | 0456 | +, −, 0, + |

各候选都使用 `check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)` 校验。第三与第五组有效 Jerk 符号序列相同，但时间槽位及求解表达式不同。

在本文分析的版本中，**`get_profile()` 没有调用 `time_none_smooth()`**，即使正常候选全部失败，也不会进入该函数。与普通 `time_none()` 相比，它仅提供一些额外的候选组合，不是当前默认启用的轨迹优化方法。源码没有给出未接入的原因，现有证据不足以认定其为废弃、实验性或因性能原因被移除，也不能证明启用后必然更平滑。

## 8. get_profile()：实际候选选择顺序

上述章节按函数定义与理解依赖顺序组织，实际执行顺序由 `get_profile()` 决定。以下是该函数的完整源码：[S1]

```cpp
bool PositionThirdOrderStep2::get_profile(Profile& profile) {
    // Test all cases to get ones that match
    // However we should guess which one is correct and try them first...
    const bool up_first = (pd > tf * v0);
    const double vMax = up_first ? _vMax : _vMin;
    const double vMin = up_first ? _vMin : _vMax;
    const double aMax = up_first ? _aMax : _aMin;
    const double aMin = up_first ? _aMin : _aMax;
    const double jMax = up_first ? _jMax : -_jMax;

    return time_acc0_acc1_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc1_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0_acc1_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc0_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc1_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc1(profile, vMax, vMin, aMax, aMin, jMax)
        || time_none(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc0(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc1(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_none(profile, vMin, vMax, aMin, aMax, -jMax);
}
```

`pd > tf * v0` 用于估计相对保持初始速度的参考位移是否需要增加，进而确定优先 Jerk 方向。这不是运动方向的强制约束。C++ 的 `||` 短路特性保证一旦某个候选成功，就停止后续搜索。

| 顺序 | 候选组 | 函数顺序 |
| --- | --- | --- |
| 1～4 | 有匀速平台，优先方向 | ACC0_ACC1_VEL → VEL → ACC0_VEL → ACC1_VEL |
| 5～8 | 有匀速平台，相反方向 | 同上，交换上下限及 Jerk 符号 |
| 9～12 | 不要求匀速平台，优先方向 | ACC0_ACC1 → ACC0 → ACC1 → NONE |
| 13～16 | 不要求匀速平台，相反方向 | 同上，交换上下限及 Jerk 符号 |

所以 Step2 的搜索结果是第一条满足运动约束的候选，并不比较所有可行轨迹的平滑度或寻找最小 Jerk。`time_none_smooth()` 不在这 16 次调用中。

## 9. check_with_timing() 的校验边界

所有求解函数最终都把阶段时间交给 `Profile`。关键区别是固定 Jerk 的六参数重载，与可变 Jerk 的七参数重载：[S3]

```cpp
template<ControlSigns control_signs, ReachedLimits limits>
inline bool check_with_timing(double, double jf, double vMax, double vMin, double aMax, double aMin) {
    // Time doesn't need to be checked as every profile has a: tf - ... equation
    return check<control_signs, limits>(jf, vMax, vMin, aMax, aMin); // && (std::abs(t_sum.back() - tf) < t_precision);
}

template<ControlSigns control_signs, ReachedLimits limits>
inline bool check_with_timing(double tf, double jf, double vMax, double vMin, double aMax, double aMin, double jMax) {
    return (std::abs(jf) < std::abs(jMax) + j_eps) && check_with_timing<control_signs, limits>(tf, jf, vMax, vMin, aMax, aMin);
}
```

虽然函数名带有 `timing`，目标版本没有独立检查 `t_sum.back()` 与 `tf` 的误差；首个重载没有使用该时间参数。求解过程依赖各候选的总时间消元公式，不能把函数名称当作额外的时间误差保证。七参数重载增加 Jerk 幅值检查，其他逻辑仍复用 `check()`。

`Profile::check()` 负责非负阶段时间、特定平台时间、阶段累计时间上限、Jerk 符号、分段运动学积分、相关速度和加速度限制及末端状态精度。其速度限制检查考虑部分阶段内部的加速度过零极值，并允许初始超限恢复的特定情况；它不是对所有时刻简单执行同一个区间比较。`VEL` 相关类型在第三阶段结束后令 `a[3]=0`，`NONE` 则不进行该特化。[S3]

这也是求根后不能省略实际轨迹校验的原因。时间根非负、代数方程残差足够小，并不等价于最终轨迹满足全部运动约束。

Step2 完成后，`Profile` 中保存了阶段时间、Jerk、累计时间及分段边界状态，可由后续轨迹采样逻辑计算任意运动时刻的位置、速度和加速度。对于工程阅读，掌握候选结构、未知量关系、根搜索、边界筛选及返回条件比记忆展开后的长系数更重要。遇到具体候选异常时，再回到表中的源码位置复核其消元表达式。

## 资料来源

### [S1] Position Step2 上游源码

- 类型：开源项目目标版本源码。
- 版本：`14c9814ff00e683daa3877028b422411d2264653`。
- 定位：[src/ruckig/position_third_step2.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/position_third_step2.cpp)，构造函数及全部候选函数、`get_profile()`。正文各节注明实际源码行范围；较长的系数表达式可按行号直接复核。
- 使用位置：第 1～9 节。
- 支撑内容：时间约束、轨迹候选、四次/高次多项式构造、Newton 修正、可变 Jerk、特殊候选、未使用函数及实际搜索顺序。

### [S2] 同步调用入口

- 类型：同版本上游源码。
- 定位：[include/ruckig/calculator_target.hpp，第 459～520 行](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator_target.hpp#L459-L520)。
- 使用位置：第 1、9 节。
- 支撑内容：主体轨迹时间、复用已有极值轨迹、Step2 调用及失败返回。

### [S3] Profile 校验

- 类型：同版本上游源码。
- 定位：[include/ruckig/profile.hpp，第 172～281 行](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/profile.hpp#L172-L281)，`check()`、`check_with_timing()`。
- 使用位置：第 1～9 节。
- 支撑内容：控制符号、状态积分、平台标记、校验范围、Jerk 限制与时间参数的实际语义。

### [S4] 数学工具层

- 类型：同版本上游源码。
- 定位：[include/ruckig/roots.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/roots.hpp)，`solve_cubic()`、`solve_quart_monic()`、`poly_eval()`、`poly_monic_derivative()`、`poly_derivative()`、`shrink_interval()`。
- 使用位置：第 3 节。
- 支撑内容：解析求根、非负根过滤、导数区间搜索与安全 Newton 方法。

### [S5] 理论计算与技术图

- 类型：分段运动学理论计算及确定性绘图，非实机测量。
- 定位：正文第 1、3、6 节给出的阶段时间、Jerk、初末状态、位移及教学多项式。
- 使用位置：四张正文技术图。
- 支撑内容：指定时间改变速度平台、四类加速度结构、驻点分区、固定比例轨迹的 Jerk 缩放。位置与速度终态按分段积分复算；未运行完整 Ruckig 求解器，不以教学候选代替实际搜索结果。

### [S6] 类声明

- 类型：同版本上游源码。
- 定位：[include/ruckig/position.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/position.hpp)，`PositionThirdOrderStep2`。
- 使用位置：第 2、7 节。
- 支撑内容：成员参数、预计算变量及 `time_none_smooth()` 私有声明。

### [S7] 上游源码许可

- 类型：同版本上游许可证。
- 定位：[MIT License](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/LICENSE)。
- 使用位置：全文上游 C++ 源码节选。
- 支撑内容：保留上游版权及许可声明。

```text
MIT License

Copyright (c) 2021 Lars Berscheid

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
