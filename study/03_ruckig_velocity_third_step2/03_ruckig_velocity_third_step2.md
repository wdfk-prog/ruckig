<meta name="referrer" content="no-referrer" />

# Ruckig 三阶速度轨迹求解：VelocityThirdOrderStep2 指定时间与同步轨迹解析

> 摘要：在三阶速度 Step1 的基础上，推导指定时间下 UD、UU、两阶段退化及可变 Jerk 候选，解释阶段时间、终点位置积分与正反方向搜索机制。

[TOC]

## 1. 从最短时间到指定时间

上一篇《Ruckig 三阶速度轨迹求解：VelocityThirdOrderStep1 最短时间与不可行区间解析》解决了如何在加速度和 Jerk（加加速度）约束下，尽可能快地从当前速度过渡到目标速度的问题。对于在线轨迹生成库 Ruckig，如果多个运动自由度需要同时达到各自的目标状态，仅计算每个自由度的最短时间还不够。

假设两个自由度分别需要 1 s 和 2 s 才能达到各自的目标速度。如果要求两个自由度在 2 s 时同时结束速度过渡，第一个自由度就需要重新计算一条持续 2 s 的轨迹。

![两个自由度的最短时间与指定时间同步曲线](images/01-time-synchronization.png)

图中两个自由度初始速度和初末加速度均为零，加速度限制为 ±2 m/s²，Jerk 幅值为 4 m/s³，目标速度分别为 1 m/s 和 3 m/s。第一个自由度的最短时间为 1 s，第二个自由度的最短时间为 2 s；时间同步后，第一个自由度的主体轨迹延长至 2 s，而第二个自由度可以使用已经求得的最短轨迹。图为运动学计算示例，不是设备实测。

| 对比项 | Step1 | Step2 |
| --- | --- | --- |
| 求解目标 | 尽可能快地达到目标状态 | 在指定时刻达到目标状态 |
| 总时间 | 未知，需要求解 | 已知 `tf` |
| 各阶段时间 | 未知 | 未知 |
| Jerk | 使用极限 Jerk 构造极值候选，另有零 Jerk 特殊情况 | 使用极限 Jerk 或反求所需 Jerk |
| 输出 | 最短轨迹与不可行时间区间 | 满足指定时间的轨迹 |

这就是 Step1 和 Step2 的根本区别。Step1 得到的 `Block` 不仅保存最短时间，还记录了某些不可行时间区间。如果某个自由度在 2 s 时无法达到目标状态，同步逻辑就不能直接选取 2 s，而需要寻找所有参与同步的自由度都允许的时间。[S1][S7]

### 1.1 从哪里进入 Step2？

三阶速度 Step2 的调用入口仍然位于 `TargetCalculator::calculate()`。在普通时间同步路径中，执行关系如下。[S1]

```mermaid
flowchart TD
    A["各自由度执行 Step1"] --> B["Block：最短时间和不可行区间"]
    B --> C["确定全局同步时间"]
    C --> D{"是否需要重新求解？"}
    D -->|否| E["复用或保留已有轨迹"]
    D -->|是| F["计算主体轨迹时间 t_profile"]
    F --> G["构造 VelocityThirdOrderStep2"]
    G --> H["get_profile()：指定时间求解"]
```

除了多自由度时间同步，最小持续时间和离散时间约束也可能使最终选定的时长大于独立最短时间。对于不需要重新求解的情况，上层可以直接使用 Step1 中的候选轨迹。这里分析的是选择速度接口、最大 Jerk 有限且确实需要执行 Step2 的路径；同步时间本身如何选择，留待 `synchronize()` 的分析。

调用前需要从全局持续时间扣除前置、后置子轨迹时长：

```cpp
const double t_profile = traj.duration - p.brake.duration - p.accel.duration;
```

因此，Step2 接收的 `tf` 是七阶段主体轨迹需要满足的时间。前篇已介绍 `brake` 用于初始状态修正；如果发生前置修正，传给 Step2 的初始速度和加速度就是修正后的主体轨迹起点。`accel` 是保留的后置子轨迹，本次路径未启用其计算，正常情况下持续时间为零。

### 1.2 构造 VelocityThirdOrderStep2

进入 `src/ruckig/velocity_third_step2.cpp` 的构造函数：[S2]

```cpp
VelocityThirdOrderStep2::VelocityThirdOrderStep2(
    double tf, double v0, double a0, double vf, double af,
    double aMax, double aMin, double jMax
): a0(a0), tf(tf), af(af), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    vd = vf - v0;
    ad = af - a0;
}
```

相比 Step1，增加了指定总时间 `tf` 和加速度变化量 `ad`。

| 参数或成员 | 含义 | 线速度场景单位 |
| --- | --- | --- |
| `tf` | Final time，主体轨迹总时间 | s |
| `v0` / `vf` | 初始速度 / 目标速度 | m/s |
| `a0` / `af` | 初始加速度 / 目标加速度 | m/s² |
| `_aMax` / `_aMin` | 原始加速度上限 / 下限 | m/s² |
| `_jMax` | 最大 Jerk 幅值 | m/s³ |
| `vd` | 速度变化量 | m/s |
| `ad` | 加速度变化量 | m/s² |

构造函数提前计算：

$$
v_d=v_f-v_0,\qquad a_d=a_f-a_0
$$

Step2 要找到一组阶段时间和 Jerk，同时满足以下边界条件：

$$
\begin{cases}
v(t_f)=v_f\\
a(t_f)=a_f\\
\displaystyle\sum_{i=0}^{6}t_i=t_f
\end{cases}
$$

其中 $t_i$ 对应源码的 `profile.t[i]`。所有有效阶段还必须满足运动约束，阶段时间不能为负。速度接口没有目标位置约束。

构造完成后，上层调用 `step2.get_profile(p)`。它通过 `check_all()` 组织 `time_acc0()`、`time_none()` 的搜索。先理解两类时间公式，再分析如何在这些候选中选择有效轨迹。

## 2. time_acc0()：指定时间下的恒加速度平台

Step1 中的 `time_acc0()` 为了追求最短时间，直接令恒加速度平台达到方向上的加速度极限。Step2 则已经知道总时长，可以通过降低平台加速度、延长平台时间来满足同样的速度变化量。

![相同速度变化量下 Step1 与 Step2 的加速度曲线](images/02-step1-step2-acceleration.png)

图中 $v_d=2$ m/s，$a_0=a_f=0$，加速度限制为 ±2 m/s²，Jerk 幅值为 4 m/s³。Step1 最短时间为 1.5 s，Step2 指定时间为 2 s。两条曲线的加速度积分均为 2 m/s，但 Step2 的恒加速度平台低于加速度上限。

**因此，Step2 的 ACC0 不等于必须达到最大加速度。** `Profile::check_for_velocity()` 对 ACC0 的特殊要求是 `t[1]` 必须具有有效时长，并不检查该阶段的加速度是否恰好等于 `aMax`。[S4]

### 2.1 time_acc0() 完整源码

```cpp
bool VelocityThirdOrderStep2::time_acc0(Profile& profile, double aMax, double aMin, double jMax) {
    // UD Solution 1/2
    {
        const double h1 = std::sqrt((-ad*ad + 2*jMax*((a0 + af)*tf - 2*vd))/(jMax*jMax) + tf*tf);

        profile.t[0] = ad/(2*jMax) + (tf - h1)/2;
        profile.t[1] = h1;
        profile.t[2] = tf - (profile.t[0] + h1);
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UU Solution
    {
        const double h1 = (-ad + jMax*tf);

        profile.t[0] = -ad*ad/(2*jMax*h1) + (vd - a0*tf)/h1;
        profile.t[1] = -ad/jMax + tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[0] + profile.t[1]);

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UU Solution - 2 step
    {
        profile.t[0] = 0;
        profile.t[1] = -ad/jMax + tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = ad/jMax;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    return false;
}
```

[S2] 中的 `time_acc0()` 依次尝试三种轨迹结构。第一种失败后才进入第二种，第二种失败后再尝试第三种。

| 候选 | Jerk 序列（正向搜索为例） | 有效阶段 |
| --- | --- | --- |
| UD Solution 1/2 | +J → 0 → -J | `t[0]`、`t[1]`、`t[2]` |
| UU Solution | +J → 0 → +J | `t[0]`、`t[1]`、`t[6]` |
| UU Solution - 2 step | 0 → +J | `t[1]`、`t[6]` |

下面分别推导这三种结构的时间公式。记 $J$ 为当前调用传入的 `jMax`，正向为正值，反向为负值。公式推导适用于 $J\ne0$；图中以正向 Jerk 为例。

### 2.2 UD Solution：已知总时间，反求恒加速度平台

UD 表示两个非零 Jerk 阶段方向相反。正向时先使用正 Jerk 建立加速度，中间保持加速度，最后使用负 Jerk 将加速度恢复到目标值。

![UD 候选的 Jerk 与加速度阶段关系](images/03-ud-stages.png)

图为阶段关系示意，按恒定 Jerk 积分绘制（示例参数 $a_0=0.2$、$a_f=0.6$ m/s²，$J=2$ m/s³，三个阶段分别为 0.6、0.9、0.4 s）。与 Step1 不同，中间加速度 $a_m$ 不再直接指定为加速度极限，而是待求量。

**首先建立总时间和加速度变化量约束。**

总时间为：

$$
t_0+t_1+t_2=t_f
$$

两个 Jerk 阶段产生的加速度变化为：

$$
a_d=Jt_0-Jt_2
$$

因此可以得到：

$$
\begin{aligned}
t_0+t_2&=t_f-t_1\\
t_0-t_2&=\frac{a_d}{J}
\end{aligned}
$$

联立求出 $t_0$、$t_2$：

$$
\boxed{t_0=\frac{t_f-t_1}{2}+\frac{a_d}{2J}}
$$

$$
\boxed{t_2=\frac{t_f-t_1}{2}-\frac{a_d}{2J}}
$$

恒加速度平台则为：

$$
a_m=a_0+Jt_0=\frac{a_0+a_f+J(t_f-t_1)}{2}
$$

现在三个阶段时间只剩 $t_1$ 一个未知数。

**对加速度直接积分，求出平台持续时间。**

设 $\tau$ 为各阶段内的局部时间，三个阶段分别使用以下加速度函数：

| 阶段 | 加速度 |
| --- | --- |
| $t_0$ | $a_0+J\tau$ |
| $t_1$ | $a_m$ |
| $t_2$ | $a_m-J\tau$ |

由 $v_d=v_f-v_0$ 可得：

$$
\begin{aligned}
v_d&=\int_0^{t_0}(a_0+J\tau)\,d\tau
    +\int_0^{t_1}a_m\,d\tau
    +\int_0^{t_2}(a_m-J\tau)\,d\tau\\
&=a_0t_0+\frac{Jt_0^2}{2}+a_mt_1+a_mt_2-\frac{Jt_2^2}{2}
\end{aligned}
$$

利用 $a_0=a_m-Jt_0$ 和 $t_0+t_1+t_2=t_f$，整理为：

$$
v_d=a_mt_f-\frac{J}{2}(t_0^2+t_2^2)
$$

将前面求出的 $t_0$、$t_2$、$a_m$ 代入并化简：

$$
v_d=\frac{(a_0+a_f)t_f}{2}
    +\frac{J(t_f^2-t_1^2)}{4}
    -\frac{a_d^2}{4J}
$$

求解 $t_1$，取非负的平方根：

$$
\boxed{t_1=\sqrt{t_f^2+\frac{2J[(a_0+a_f)t_f-2v_d]-a_d^2}{J^2}}}
$$

这就是源码中第一个 `h1` 的来源：

```cpp
const double h1 = std::sqrt((-ad*ad + 2*jMax*((a0 + af)*tf - 2*vd))/(jMax*jMax) + tf*tf);

profile.t[0] = ad/(2*jMax) + (tf - h1)/2;
profile.t[1] = h1;
profile.t[2] = tf - (profile.t[0] + h1);
```

此处 `h1` 表示恒加速度平台的持续时间，单位为秒。负平方根不能产生合法的平台时间，因此没有单独尝试。`t[2]` 使用总时间减去已计算阶段的形式，从构造上满足时间约束。

如果根号内为负、任何阶段时间为负、平台时间不足或加速度超出约束，这个候选就不成立。最终由 `check_for_velocity_with_timing()` 对候选进行积分和校验，而不是仅凭公式求得实数结果就认为轨迹有效。[S2][S4]

### 2.3 UU Solution：为什么两个 Jerk 阶段方向相同？

当初始加速度与目标加速度不同时，并不一定要先把加速度提高到某个峰值再降低，也可以先改变一部分加速度，中间保持一段时间，最后继续沿相同方向改变加速度，直到达到目标加速度。

![UU 候选的同向 Jerk 与恒加速度平台](images/04-uu-stages.png)

图为阶段关系示意，参数为 $a_0=0.1$、$a_f=0.4$ m/s²，$J=1$ m/s³，三个阶段分别为 0.15、0.7、0.15 s。正向时加速度单调增大，反向时加速度单调减小。

为什么最后一个阶段使用 `t[6]` 而不是 `t[2]`？因为前篇介绍的 UDDU 控制符号已经规定了七个阶段的 Jerk 序列：[S4]

| 阶段 | `t[0]` | `t[1]` | `t[2]` | `t[3]` | `t[4]` | `t[5]` | `t[6]` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| UDDU 的 Jerk | J | 0 | -J | 0 | -J | 0 | J |
| UU 候选 | 使用 | 使用 | 0 时长 | 0 时长 | 0 时长 | 0 时长 | 使用 |

只要把 `t[2]`～`t[5]` 设置为零，就可以在原有的 `ControlSigns::UDDU` 数据结构中表示 UU 轨迹，不需要增加新的控制符号类型。

**先求出平台时间 `t[1]`。**

两个非零 Jerk 阶段方向相同，因此：

$$
a_d=J(t_0+t_6)
$$

而总时间为：

$$
t_0+t_1+t_6=t_f
$$

联立得到：

$$
\boxed{t_1=t_f-\frac{a_d}{J}}
$$

恒加速度平台时间已经确定，剩余问题是如何分配两个 Jerk 阶段的持续时间，使速度变化量满足 $v_d$。

**再通过积分求解 `t[0]`。**

设中间加速度为 $a_m=a_0+Jt_0$，速度变化量为：

$$
\begin{aligned}
v_d&=\int_0^{t_0}(a_0+J\tau)\,d\tau
    +\int_0^{t_1}a_m\,d\tau
    +\int_0^{t_6}(a_m+J\tau)\,d\tau\\
&=a_0t_0+\frac{Jt_0^2}{2}+a_mt_1+a_mt_6+\frac{Jt_6^2}{2}
\end{aligned}
$$

将 $a_m=a_0+Jt_0$ 代入：

$$
v_d=a_0t_f+Jt_0t_1+\frac{J}{2}(t_0+t_6)^2
$$

由于 $t_0+t_6=a_d/J$，所以：

$$
v_d=a_0t_f+Jt_0t_1+\frac{a_d^2}{2J}
$$

令：

$$
h_1=Jt_1=Jt_f-a_d
$$

解出 $t_0$：

$$
\boxed{t_0=\frac{v_d-a_0t_f}{h_1}-\frac{a_d^2}{2Jh_1}}
$$

对应 UU Solution 的时间计算代码：

```cpp
const double h1 = (-ad + jMax*tf);

profile.t[0] = -ad*ad/(2*jMax*h1) + (vd - a0*tf)/h1;
profile.t[1] = -ad/jMax + tf;
profile.t[2] = 0;
profile.t[3] = 0;
profile.t[4] = 0;
profile.t[5] = 0;
profile.t[6] = tf - (profile.t[0] + profile.t[1]);
```

注意，这里 `h1` 的含义与 UD 分支不同。UD 的 `h1` 就是平台时间；UU 的 `h1` 等于 $Jt_1$，量纲为加速度。

### 2.4 UU Solution - 2 step：两阶段退化情况

第三种候选是 UU 在 `t[0] = 0` 时的特殊形式。先保持初始加速度 $a_0$，最后使用恒定 Jerk 将加速度过渡到 $a_f$。

```cpp
profile.t[0] = 0;
profile.t[1] = -ad/jMax + tf;
profile.t[2] = 0;
profile.t[3] = 0;
profile.t[4] = 0;
profile.t[5] = 0;
profile.t[6] = ad/jMax;
```

由于第一个 Jerk 阶段不存在，可以直接得到：

$$
\boxed{t_6=\frac{a_d}{J}},\qquad
\boxed{t_1=t_f-\frac{a_d}{J}}
$$

两阶段轨迹实际产生的速度变化量为：

$$
\begin{aligned}
v_{d,\mathrm{actual}}&=\int_0^{t_1}a_0\,d\tau
    +\int_0^{t_6}(a_0+J\tau)\,d\tau\\
&=a_0t_f+\frac{a_d^2}{2J}
\end{aligned}
$$

这也就是普通 UU 公式在 $t_0=0$ 时的结果。因此，两阶段 UU 并不是一套完全不同的运动学解，而是普通 UU 的边界退化。

### 2.5 普通 UU 校验失败，为什么两阶段 UU 还可能成功？

从精确数学意义上看，只要普通 UU 的公式不存在除零并且结果完全精确，两阶段 UU 并不会扩大它的可行解范围。

但普通 UU 的 `t[0]` 是通过两项浮点计算相减得到的。如果运动目标恰好落在 $t_0=0$ 的临界条件上，理论上有：

$$
v_d=a_0t_f+\frac{a_d^2}{2J}
$$

因此 $t_0$ 应当为零。实际使用 `double` 计算时，可能由于舍入和消减误差而得到一个极小的负数。

考虑以下临界工况，初始速度取零，加速度限制取 ±2 m/s²：

| 参数 | 数值 |
| --- | ---: |
| `a0` | 0.1 m/s² |
| `af` | 0.4 m/s² |
| `jMax` | 1 m/s³ |
| `tf` | 1 s |
| `vd` | 0.145 m/s |

按照源码表达式进行双精度计算，结果如下（未进行完整求解器运行）：

| 候选 | `t[0]` | `t[1]` | `t[6]` | 校验结果分析 |
| --- | ---: | ---: | ---: | --- |
| 普通 UU | -4.16 × 10⁻¹⁷ s | 0.7 s | 约 0.3 s | 第一阶段为负，失败 |
| 两阶段 UU | 0 s | 0.7 s | 约 0.3 s | 终态误差在容差内，可以通过 |

此前的 UD 候选在这组条件下也会出现负的 `t[2]`，因此不会抢先返回成功。

关键原因在于 `Profile::check_for_velocity()` 对阶段时间的判断是严格的：

```cpp
if (t[0] < 0) {
    return false;
}
```

阶段时间的负值检查没有浮点容差，即使只有极小的负值，也会拒绝候选。而两阶段 UU 直接将 `t[0]` 赋值为零，不需要执行相减计算，避免了这个临界问题。

两阶段 UU 在本例中的速度增量计算误差约为 2.78 × 10⁻¹⁷ m/s，远小于 `v_precision = 1e-8`；终点加速度同样符合目标。[S4]

这说明了独立处理两阶段退化轨迹在数值上的实际意义，但源码未说明这就是作者单独设置该分支的唯一原因。

### 2.6 哪些情况下两种 UU 都不成立？

UU 结构本身就有约束。设两个非零 Jerk 阶段的总时间为 $d=a_d/J$，要求 $d\ge0$；恒加速度平台时间为 $t_f-d$，普通 UU 还必须满足 $0\le t_0\le d$。下表包含两者共同的限制，也包含各自独有的失败条件。

| 不成立的条件 | 原因 |
| --- | --- |
| $a_d/J<0$ | 当前搜索方向无法通过同向 Jerk 达到目标加速度 |
| $t_f<a_d/J$ | 总时间不足，平台时间为负 |
| `t[1]` 小于机器 epsilon | ACC0 要求有效的恒加速度平台 |
| 普通 UU 的 `t[0]` 或 `t[6]` 为负 | 目标速度不在当前 UU 结构的可达范围内 |
| 两阶段 UU 的实际速度变化量与 `vd` 不匹配 | 固定阶段时间后，已经没有调整速度增量的自由度 |
| 加速度超出允许范围 | 候选不能满足运动约束 |

例如 $a_0=0$、$a_f=1$ m/s²，$J=1$ m/s³，$t_f=2$ s，要求速度增加 0.4 m/s，加速度限制为 ±2 m/s²。

![两阶段 UU 的实际速度增量与目标不一致](images/05-uu-two-step-invalid.png)

普通 UU 求出 `t[0] = -0.1 s`，因此不成立。两阶段 UU 的时长虽然都是合法的，但产生的速度增量固定为 0.5 m/s，与目标的 0.4 m/s 不一致，同样会被拒绝。

**这只意味着这两个 UU 候选失败，不意味着整个 Step2 失败。** UD、可变 Jerk 候选或者相反方向的搜索仍有可能得到有效轨迹。对于这组示例，正向 UD 的 `t[2]` 为负，但反向 UD 可以构造满足终态与加速度约束的候选。因此不能根据某个候选失败就判断整体运动目标不可达。

## 3. 轨迹校验与最终位置更新

`time_acc0()` 的三个分支校验成功后都有相同的处理：[S2]

```cpp
if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
    profile.pf = profile.p.back();
    return true;
}
```

`check_for_velocity_with_timing()` 的四参数版本直接调用 `Profile::check_for_velocity()`。该函数按阶段对 Jerk、加速度和速度进行积分，同时更新当前 `Profile` 对象中的 `a`、`v` 和 `p` 数组：[S4]

```cpp
for (size_t i = 0; i < 7; ++i) {
    a[i+1] = a[i] + t[i] * j[i];
    v[i+1] = v[i] + t[i] * (a[i] + t[i] * j[i] / 2);
    p[i+1] = p[i] + t[i] * (v[i] + t[i] * (a[i] / 2 + t[i] * j[i] / 6));
}
```

七个阶段积分完成后，`p.back()` 即 `p[7]`，表示主体轨迹的最终位置。速度接口不约束目标位置，`pf` 保存的是轨迹积分结果，而不是输入的目标位置。位置积分由三阶校验自身完成，不依赖二阶速度校验。

## 4. time_none()：反向求解实际需要的 Jerk

如果 `time_acc0()` 的三个候选均未通过校验，`check_all()` 会继续尝试 `time_none()`。[S2][S3]

与 `time_acc0()` 不同，`time_none()` 不再限定非零 Jerk 阶段必须使用最大 Jerk，而是可以根据指定时间、速度变化量和加速度变化量求出实际使用的 Jerk。

### 4.1 time_none() 完整源码

```cpp
bool VelocityThirdOrderStep2::time_none(Profile& profile, double aMax, double aMin, double jMax) {
    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON && std::abs(vd) < DBL_EPSILON) {
        profile.t[0] = 0;
        profile.t[1] = tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UD Solution 1/2
    {
        const double h1 = 2*(af*tf - vd);

        profile.t[0] = h1/ad;
        profile.t[1] = tf - profile.t[0];
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        const double jf = ad*ad/h1;

        if (std::abs(jf) < std::abs(jMax) + 1e-12 && profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    return false;
}
```

整个函数包含两类候选：

| 候选 | 运动过程 | 实际 Jerk |
| --- | --- | --- |
| 近零加速度且速度不变 | 保持当前速度 | 0 |
| 一般候选 | 先改变加速度，再保持目标加速度 | 反求 `jf` |

### 4.2 特殊情况：保持当前速度

第一个分支使用 `DBL_EPSILON` 判断初始加速度、目标加速度和速度变化量是否接近零。

理想情况下：

$$
a_0=0,\qquad a_f=0,\qquad v_d=0
$$

既然速度不需要变化，就可以让 `t[1] = tf`，其他阶段时间全部为零。虽然校验时传入 `jMax`，但非零 Jerk 所对应的阶段均不存在，因此实际 Jerk 数组为零。

注意，这不是静止，而是保持当前速度。只要 $v_0\ne0$，位置仍然会发生变化：

$$
p_f=p_0+v_0t_f
$$

这个特殊分支也避免了后面一般公式在 `ad = 0` 时的除零问题。它并不意味着所有恒速运动都会进入 `time_none()`：如果总时间为正且足够满足平台时间检查，前面的 ACC0 UD 候选也可能直接生成同样的恒速轨迹。

### 4.3 一般情况：先改变加速度，再保持目标加速度

![NONE 候选使用小于最大值的 Jerk 并保持目标加速度](images/06-none-variable-jerk.png)

图中初始速度为 0.3 m/s，初始加速度为 0.2 m/s²，目标加速度为 1 m/s²，指定总时间为 2 s，目标速度为 1.98 m/s，Jerk 幅值限制为 2 m/s³。该 NONE 候选计算得到的实际 Jerk 为 1 m/s³，先经过 0.8 s 的加速度变化，再保持 1.2 s。此图仅展示候选公式的行为，不表示 `get_profile()` 一定选中它。

虽然源码将第二个分支注释为 `UD Solution 1/2`，实际只保留两个可能非零的阶段：

| 阶段 | Jerk | 加速度 |
| --- | --- | --- |
| `t[0]` | `jf` | 从 `a0` 变化到 `af` |
| `t[1]` | 0 | 保持 `af` |
| `t[2]`～`t[6]` | 0 时长 | 不存在 |

**与 Step1 的 NONE 不同，这里可以存在恒加速度平台。** 第一阶段结束后，加速度已经达到目标值；如果目标加速度不为零，第二阶段的速度仍会继续线性变化。

### 4.4 推导 t[0]、t[1] 和 jf

第一阶段的加速度变化量为：

$$
a_f=a_0+j_ft_0
$$

因此：

$$
a_d=j_ft_0
$$

总时间约束为：

$$
t_0+t_1=t_f
$$

现在有三个未知数 $t_0$、$t_1$、$j_f$，还需要利用目标速度建立第三个方程。

速度变化量通过两个阶段的加速度积分获得：

$$
\begin{aligned}
v_d&=\int_0^{t_0}(a_0+j_f\tau)\,d\tau
    +\int_0^{t_1}a_f\,d\tau\\
&=a_0t_0+\frac{j_ft_0^2}{2}+a_ft_1
\end{aligned}
$$

将 $j_ft_0=a_d$ 和 $t_1=t_f-t_0$ 代入：

$$
\begin{aligned}
v_d&=a_0t_0+\frac{a_dt_0}{2}+a_f(t_f-t_0)\\
&=a_ft_f-\frac{a_dt_0}{2}
\end{aligned}
$$

解出第一阶段时间：

$$
\boxed{t_0=\frac{2(a_ft_f-v_d)}{a_d}}
$$

令 $h_1=2(a_ft_f-v_d)$，即可得到源码中的 `t[0] = h1/ad`。

再根据加速度变化关系反求 Jerk：

$$
\boxed{j_f=\frac{a_d}{t_0}=\frac{a_d^2}{h_1}}
$$

这正是 `time_none()` 一般分支的公式：

```cpp
const double h1 = 2*(af*tf - vd);

profile.t[0] = h1/ad;
profile.t[1] = tf - profile.t[0];
profile.t[2] = 0;
profile.t[3] = 0;
profile.t[4] = 0;
profile.t[5] = 0;
profile.t[6] = 0;

const double jf = ad*ad/h1;
```

此处 `h1` 的量纲为速度，与前面 UD、UU 中同名变量的物理含义均不同。`jf` 的符号由实际求解结果确定，不一定与当前搜索方向传入的 `jMax` 符号相同。

### 4.5 为什么还需要检查 Jerk？

`time_acc0()` 直接使用允许的最大 Jerk，`time_none()` 一般分支的 Jerk 则是反求出来的，可能超过限制。源码在调用校验前增加幅值判断：[S2]

```cpp
if (std::abs(jf) < std::abs(jMax) + 1e-12 && profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, aMax, aMin)) {
    profile.pf = profile.p.back();
    return true;
}
```

从物理约束看，对于非零的加速度变化量，第一阶段必须满足：

$$
\boxed{\frac{|a_d|}{|J|}\le t_0\le t_f}
$$

其中左边是使用最大 Jerk 完成加速度变化所需的最短时间，右边来自剩余平台时间不能为负。

| 计算结果 | 含义 |
| --- | --- |
| $t_0<0$ | 时间本身不合法 |
| $0<t_0<|a_d|/|J|$ | 所需 Jerk 超过幅值限制 |
| $|a_d|/|J|\le t_0\le t_f$ | 时间及 Jerk 幅值可能满足约束，仍需校验终态和加速度 |
| $t_0>t_f$ | `t[1]` 为负 |

实际代码的 Jerk 幅值比较使用 `1e-12` 的数值容差。一般公式还需要非零的 `ad` 和 `h1`；源码没有为这两个分母设置独立的保护。当出现除零退化时，在通常 IEEE 754 浮点计算下会产生无穷或 NaN，相关候选不能通过后续时间、Jerk 或终态检查。并不能因此断言所有退化输入都会使整个 Step2 失败，其他候选可能已经满足目标。

### 4.6 为什么 NONE 也可以有恒加速度平台？

Step1 和 Step2 都使用 `ReachedLimits::NONE`，但生成的候选结构并不相同。

| 比较项 | Step1 的 `time_none()` | Step2 的 `time_none()` |
| --- | --- | --- |
| `t[1]` | 固定为零 | 可以为零，也可以大于零 |
| Jerk | 使用极限 Jerk | 一般分支反求 `jf` |
| 主要目的 | 生成无有效极限平台的最短时间候选 | 生成满足指定时长的候选 |

回顾 `Profile::check_for_velocity()` 中关于 ACC0 的平台检查：[S4]

```cpp
if constexpr (limits == ReachedLimits::ACC0) {
    if (t[1] < std::numeric_limits<double>::epsilon()) {
        return false;
    }
}
```

只有 `ReachedLimits::ACC0` 要求 `t[1]` 具有有效的平台时间。NONE 并没有这项要求，因此不能把 Step2 的 NONE 理解为绝对不存在恒加速度平台。

**如果 ACC0 候选都因平台消失而失败，NONE 仍可能通过。**

例如指定总时间恰好等于加速度变化所需的最短时间：

$$
t_f=\frac{|a_d|}{|J|}
$$

整个过程必须沿同一方向使用最大 Jerk，没有剩余时间插入恒加速度平台。

![只有一个恒定 Jerk 阶段的边界情况](images/07-none-no-plateau.png)

图中 $a_0=0$、$a_f=1$ m/s²，$J=1$ m/s³，$t_f=1$ s，要求 $v_d=0.5$ m/s，加速度限制为 ±2 m/s²。各候选的结果为：

| 候选 | 计算或校验结果 |
| --- | --- |
| UD | `t[1] = 0`，不符合 ACC0 的平台检查 |
| UU | `h1 = 0`，普通公式退化 |
| UU - 2 step | `t[1] = 0`，同样不符合 ACC0 的平台检查 |
| NONE | `t[0] = 1`、`t[1] = 0`、`jf = 1`，可以通过 |

这组条件用于解释 Step2 局部候选的边界行为。如果 Step1 已经保存了同一时长的极值轨迹，上层还可能直接复用该轨迹，而不会重新进入 Step2。

此例也说明 NONE 求得的 Jerk 不一定严格小于 `jMax`，也可能恰好等于最大允许 Jerk。

## 5. check_all()：怎样组织候选搜索？

时间公式已经完整，现在回到组织候选的 `check_all()`，它定义在 `include/ruckig/velocity.hpp` 的 `VelocityThirdOrderStep2` 中。[S3]

```cpp
inline bool check_all(Profile& profile, double aMax, double aMin, double jMax) {
    return time_acc0(profile, aMax, aMin, jMax) || time_none(profile, aMax, aMin, jMax);
}
```

这里使用 C/C++ 的逻辑或短路求值特性。如果 `time_acc0()` 返回 `true`，后面的 `time_none()` 就不会执行。

一个搜索方向下，最多依次尝试以下五个候选：

```mermaid
flowchart TD
    A["check_all()"] --> B["UD Solution"]
    B -->|失败| C["UU Solution"]
    C -->|失败| D["UU Solution - 2 step"]
    D -->|失败| E["NONE：保持当前速度"]
    E -->|条件不满足或失败| F["NONE：反求 jf"]
    F -->|失败| G["返回 false"]
    B -->|成功| H["返回 true"]
    C -->|成功| H
    D -->|成功| H
    E -->|成功| H
    F -->|成功| H
```

Step1 在 `af=0` 时优先尝试 NONE，因为最短时间轨迹可能不需要有效的加速度极限平台，再尝试 ACC0。[S5] Step2 的 ACC0 已经可以通过改变平台时间和加速度，使极限 Jerk 候选满足指定总时长。因此当前实现先尝试这一组候选，再尝试反求 Jerk 的 NONE。

这是源码采用的搜索顺序，并不意味着 ACC0 优先能够额外保证更好的舒适性、更小的 Jerk 或更低的能耗。

## 6. get_profile()：正反方向的选择

最后回到 `velocity_third_step2.cpp` 的公开求解入口：[S2]

```cpp
bool VelocityThirdOrderStep2::get_profile(Profile& profile) {
    // Test all cases to get ones that match
    // However we should guess which one is correct and try them first...
    if (vd > 0) {
        return check_all(profile, _aMax, _aMin, _jMax) || check_all(profile, _aMin, _aMax, -_jMax);
    }

    return check_all(profile, _aMin, _aMax, -_jMax) || check_all(profile, _aMax, _aMin, _jMax);
}
```

### 6.1 根据速度变化量决定优先方向

| 条件 | 优先传入的参数 | 失败后传入的参数 |
| --- | --- | --- |
| `vd > 0` | `_aMax, _aMin, _jMax` | `_aMin, _aMax, -_jMax` |
| `vd < 0` | `_aMin, _aMax, -_jMax` | `_aMax, _aMin, _jMax` |
| `vd == 0` | `_aMin, _aMax, -_jMax` | `_aMax, _aMin, _jMax` |

注意 Step2 使用的是 `vd > 0`，而 Step1 近零目标加速度分支使用的是 `vd >= 0`。

交换加速度上下限并反转 Jerk 符号，与 Step1 的方向映射方法一致。这里的 `_aMax`、`_aMin` 是原始运动约束，传给反向公式时只交换形参位置，不是改变物理约束。

搜索方向只是优先尝试的方向，不代表各阶段的实际加速度或 Jerk 都同号。尤其是 `time_none()`，它的 `jf` 由自己的公式确定。

```mermaid
flowchart TD
    A["get_profile()"] --> B{"vd > 0"}
    B -->|是| C["正向 check_all()"]
    B -->|否| D["反向 check_all()"]
    C -->|失败| E["反向 check_all()"]
    D -->|失败| F["正向 check_all()"]
    C -->|成功| G["返回 true"]
    D -->|成功| G
    E -->|成功| G
    F -->|成功| G
    E -->|失败| H["返回 false"]
    F -->|失败| H
```

两个方向都失败时，`get_profile()` 返回 `false`。上层 `TargetCalculator::calculate()` 会根据错误处理策略抛出同步求解异常，或者返回 `Result::ErrorSynchronizationCalculation`。[S1]

### 6.2 为什么 Step2 找到第一条有效轨迹就停止？

Step1 解决的是时间最优问题：

$$
\min T
$$

它需要寻找最短时间，并根据极值候选构造不可行时间区间。对于目标加速度不为零等情况，可能需要保存多条有效候选。

Step2 解决的则是指定时长下的可行解问题：

$$
T=t_f
$$

所有通过校验的候选都应满足同一个指定时长和目标状态。即使存在多条不同加速度、Jerk 分布的可行轨迹，其总时间也相同。这里没有额外的最小峰值加速度、最小 Jerk 积分或者能耗优化目标，所以无需继续比较候选。

因此 Step2 没有 Step1 的 `valid_profiles` 候选数组、`add_profile()` 操作以及 `Block::calculate_block()` 过程。它直接在传入的 `Profile` 对象中尝试写入阶段时间、积分结果和分类信息。成功后设置 `pf` 并立即返回；失败候选的结果由后续尝试覆盖，不能视为有效输出。[S2][S3][S5]

至此，三阶速度轨迹的求解形成了完整关系：Step1 计算各自由度的最短时间与不可行区间，时间同步选择共同的可行时长，Step2 根据该时长生成需要重新求解的速度轨迹。下一步是研究 `TargetCalculator::synchronize()` 如何利用这些时间区间选出同步时长。

## 资料来源

### [S1] TargetCalculator：指定时间求解入口

- 定位：[include/ruckig/calculator_target.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator_target.hpp)，`TargetCalculator::calculate()`。
- 使用位置：第 1、4.6、6 节。
- 支撑内容：Step1 与 Step2 的衔接、主体轨迹时长扣除、已有极值候选复用及同步失败处理。

### [S2] 三阶速度 Step2 求解器

- 定位：[src/ruckig/velocity_third_step2.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/velocity_third_step2.cpp)，构造函数、`time_acc0()`、`time_none()`、`get_profile()`。
- 使用位置：第 1.2～6 节。
- 支撑内容：UD、UU、两阶段 UU 与可变 Jerk 公式、候选顺序、终点位置赋值和返回行为。

### [S3] 速度求解器声明与搜索组织

- 定位：[include/ruckig/velocity.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/velocity.hpp)，`VelocityThirdOrderStep2`、`check_all()` 及 Step1 候选数组声明。
- 使用位置：第 1.2、4、5、6 节。
- 支撑内容：函数关系、短路搜索、成员变量及 Step1/Step2 候选存储差异。

### [S4] Profile 数据结构及积分校验

- 定位：[include/ruckig/profile.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/profile.hpp)，`Profile`、`check_for_velocity()`、`check_for_velocity_with_timing()`、`check_for_second_order_velocity()`。
- 使用位置：第 2、3、4 节。
- 支撑内容：七阶段 Jerk 符号、时间与平台检查、状态数组、位置积分、终态容差、二阶与三阶速度的独立校验路径。

### [S5] 三阶速度 Step1 求解器

- 定位：[src/ruckig/velocity_third_step1.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/velocity_third_step1.cpp)，`time_acc0()`、`time_none()`、`get_profile()`。
- 使用位置：第 2、4.6、5、6 节。
- 支撑内容：Step1 与 Step2 的 ACC0/NONE 差别、候选搜索顺序及时间最优目标。

### [S7] Block：极值轨迹与不可行时间区间

- 定位：[include/ruckig/block.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/block.hpp)，`Block`、`is_blocked()`、`calculate_block()`。
- 使用位置：第 1、6 节。
- 支撑内容：最短时长、不可行时间区间以及 Step1 输出与时间同步的关系。
