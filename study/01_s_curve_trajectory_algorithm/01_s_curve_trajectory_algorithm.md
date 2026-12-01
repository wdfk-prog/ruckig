<meta name="referrer" content="no-referrer" />

# S 型加减速算法解析：从 Jerk 积分到 Ruckig 七阶段轨迹校验

> 摘要：从机器人起步和停车引出七阶段 S 型轨迹，结合 Ruckig 源码解释恒定 Jerk 积分、极限平台组合、控制符号、段内速度极值与轨迹校验，并对比三阶速度接口。

[TOC]

## 1. 从速度阶跃到 S 型加减速

假设一台机器人现在静止，收到指令：速度增加到 1 m/s。

最简单的做法当然是直接下发 1 m/s。但实际机械系统有惯性，电机需要时间才能加速，速度指令突然改变还可能造成明显冲击。于是出现了第二种做法：限制每次速度变化的大小，让速度慢慢增加。

例如加速度限制为 1 m/s²，经过 1 s，速度就可以从 0 增加到 1 m/s。速度是一条斜线，已经比直接下发目标速度平滑得多。

不过，加速度本身还有一个问题：开始运动时，它突然从 0 变成 1 m/s²；到达目标速度时，又突然从 1 变回 0。能否让加速度也像速度一样慢慢变化？这便是 **Jerk 限制（加加速度限制）** 要解决的问题。

![直接下发速度、恒加速度和Jerk限制的对比](images/00-start-comparison.png)

上图三个方案都以 1 m/s 为目标。后两个方案都在 1 s 到达目标，但图中恒加速度方案为 1 m/s²，而 Jerk 限制方案的峰值加速度为 2 m/s²，目的是在相同过渡时间下看清曲线形态，并不是在相同加速度上限下比较谁更快。直接速度阶跃的理想瞬时加速度没有有限值，因此加速度图中不绘制它。

注意蓝色速度曲线的开头和结尾：开始时斜率很小，中间变陡，接近目标时又逐渐变平。这就是通常所说的 S 型速度过渡。

其背后的逻辑并不复杂：**速度由加速度决定，而加速度又由 Jerk 决定。** 只要能够控制加速度的变化速度，就能够避免加速度的突变。

### 1.1 从起步到停车的完整 S 型轨迹

单独一次速度过渡只解决了起步问题。如果要求机器人从静止出发，向前运动一段距离，最后平稳停下，还需要安排匀速和减速过程。

以向前运动 5.25 m 为例，最大速度为 1.5 m/s，加速度限制为 ±1 m/s²，Jerk 幅值为 1 m/s³。完整运动可以分为三个部分：先提高速度，再保持速度，最后降低速度。加速和减速都要求加速度连续，因此这两个部分还需要各自分成三个阶段。

![七阶段 S 型轨迹](images/01-seven-phases.png)

上图的四条曲线共用一个时间轴，从上到下分别表示 Jerk、加速度、速度、位置。**三个加速阶段 + 一个匀速阶段 + 三个减速阶段，共七个阶段。**

| 阶段 | 持续时间 | Jerk | 加速度变化 | 速度变化 |
| --- | --- | ---: | --- | --- |
| 1 | `t[0]` | +J | 0 → +A | 逐渐加快速度增长 |
| 2 | `t[1]` | 0 | 保持 +A | 线性增加 |
| 3 | `t[2]` | -J | +A → 0 | 仍然增加，增长逐渐放缓 |
| 4 | `t[3]` | 0 | 保持 0 | 保持匀速 |
| 5 | `t[4]` | -J | 0 → -A | 开始减速，减速幅度逐渐增大 |
| 6 | `t[5]` | 0 | 保持 -A | 线性降低 |
| 7 | `t[6]` | +J | -A → 0 | 仍然降低，逐渐平稳停车 |

其中 $J$ 和 $A$ 分别表示正的 Jerk 幅值与加速度幅值。图中七段时长分别为 1、0.5、1、1、1、0.5、1 s，共 6 s。蓝色速度曲线从 0 平滑增加至 1.5 m/s，最终下降至 0；绿色位置曲线从 0 增长至 5.25 m。

七阶段不是要求每个阶段都必须存在。例如移动距离较短时，机器人可能还没达到最高速度就需要开始减速，此时中间匀速阶段的时间为零。如果距离更短，两个恒加速度平台也可能消失。这些情况下依然可以用同一套七阶段模型表示运动，只需将相应的阶段时长设为零。

在这个模型中，存在两类计算：

- **轨迹求解**：给定当前状态、目标状态及运动约束，求出各个阶段持续多久、使用什么 Jerk。
- **轨迹校验**：已经得到一组阶段时间和 Jerk，按照运动学公式向前计算状态，判断能否到达目标以及运动过程是否满足约束。

Ruckig 是一个在线轨迹生成库（Online Trajectory Generation，OTG），使用当前位置、速度、加速度及目标状态生成受运动约束的轨迹。下面结合 Ruckig 的 `utils.hpp` 和 `profile.hpp`，从单段积分进入候选轨迹校验。轨迹求解器中一般边界条件下的时间方程和多轴同步不在本篇展开。

## 2. 恒定 Jerk 下的运动学积分：utils.hpp

位置 $p$、速度 $v$、加速度 $a$ 和 Jerk $j$ 的关系为：

$$
v=\frac{dp}{dt},\qquad a=\frac{dv}{dt},\qquad j=\frac{da}{dt}
$$

| 运动量 | 单位 | 含义 |
| --- | --- | --- |
| $p$ | m | 当前的位置 |
| $v$ | m/s | 位置变化的速度 |
| $a$ | m/s² | 速度变化的速度 |
| $j$ | m/s³ | 加速度变化的速度 |

每个阶段的 Jerk 保持恒定，因此可以连续进行三次积分。令 $p_0,v_0,a_0$ 为该阶段开始时的状态，$t$ 为从该阶段开始经过的时间，$s$ 为积分中的临时时间变量。

$$
\begin{aligned}
a(t)&=a_0+\int_0^t j\,ds\\
&=a_0+jt\\[6pt]
v(t)&=v_0+\int_0^t a(s)\,ds\\
&=v_0+\int_0^t(a_0+js)\,ds\\
&=v_0+a_0t+\frac{1}{2}jt^2\\[6pt]
p(t)&=p_0+\int_0^t v(s)\,ds\\
&=p_0+\int_0^t\left(v_0+a_0s+\frac{1}{2}js^2\right)ds\\
&=p_0+v_0t+\frac{1}{2}a_0t^2+\frac{1}{6}jt^3
\end{aligned}
$$

对应 Ruckig `include/ruckig/utils.hpp` 中的 `integrate()` 函数 [S1]。

C++ 原始实现使用 `std::tuple` 作为返回类型：`std::tuple<double, double, double>` 表示返回三个 `double`，`std::make_tuple(...)` 则把位置、速度和加速度三个计算结果组合成这个返回对象。[S1]

```cpp
#include <tuple>

// std::tuple<double, double, double>：函数返回包含三个 double 的元组。
// std::make_tuple(...)：把位置、速度、加速度三个结果组合成这个元组。
inline std::tuple<double, double, double>
integrate(double t, double p0, double v0, double a0, double j) {
    return std::make_tuple(
        p0 + t * (v0 + t * (a0 / 2 + t * j / 6)),
        v0 + t * (a0 + t * j / 2),
        a0 + t * j
    );
}
```

C 语言没有标准库 `std::tuple`，可以用结构体保存相同的三个结果。下面给出本文对应的 C 语言等价示例，并非 Ruckig 上游代码；计算公式与上面的 C++ 版本相同：

```c
/* C 语言使用结构体保存位置、速度和加速度三个返回值。 */
typedef struct {
    double p;
    double v;
    double a;
} KinematicState;

static inline KinematicState integrate(
    double t,
    double p0,
    double v0,
    double a0,
    double j)
{
    KinematicState result;

    result.p = p0 + t * (v0 + t * (a0 / 2.0 + t * j / 6.0));
    result.v = v0 + t * (a0 + t * j / 2.0);
    result.a = a0 + t * j;

    return result;
}
```

两种实现都只负责：给定阶段持续时间、阶段起点的位置/速度/加速度以及恒定 Jerk，计算阶段终点的三个运动状态。它们不负责选择 Jerk，也不负责判断轨迹是否满足运动约束。位置和速度采用嵌套乘法形式，展开后与上面的积分公式完全一致。

## 3. Profile 的轨迹数据与校验入口

`include/ruckig/profile.hpp` 中的 `Profile` 表示单个运动自由度的一条候选轨迹，例如机器人直线运动的一个位置轨迹，或者某个电机轴的角位置轨迹。类成员保存阶段时间、每段 Jerk、各段边界状态以及目标状态。[S2]

```cpp
std::array<double, 7> t, t_sum, j;
std::array<double, 8> a, v, p;

//! Brake sub-profiles
BrakeProfile brake, accel;

//! Target (final) kinematic state
double pf, vf, af;
```

`std::array<double, 7>` 表示包含七个 `double` 元素的固定长度数组。对照第 1 节的七阶段图，`t[0]` 至 `t[6]` 保存各段时长，`j[0]` 至 `j[6]` 保存各段 Jerk。

每段既有起点又有终点，而且相邻阶段共享同一个边界，因此七个阶段对应八个运动状态边界：

```text
边界   0      1      2      3      4      5      6      7
       ●------●------●------●------●------●------●------●
         t[0]   t[1]   t[2]   t[3]   t[4]   t[5]   t[6]
```

| 成员 | 含义 |
| --- | --- |
| `t[i]` | 第 i 段的持续时间 |
| `t_sum[i]` | 第 i 段结束时，从主轨迹开始累计经过的时间 |
| `j[i]` | 第 i 段的恒定 Jerk |
| `p[i]`、`v[i]`、`a[i]` | 第 i 个边界的位置、速度、加速度 |
| `pf`、`vf`、`af` | 期望到达的最终位置、速度、加速度 |
| `brake`、`accel` | 独立于主轨迹保存的制动、加速子轨迹 |

第 i 段从边界 i 开始，持续 `t[i]` 秒，在边界 i+1 结束。`p[7]`、`v[7]`、`a[7]` 是最终积分得到的运动状态，`pf`、`vf`、`af` 是要求达到的目标状态，不能把两者混为一谈。

### 3.1 初始化轨迹边界

位置控制首先通过 `Profile::set_boundary()` 设置当前和目标运动状态：[S2]

```cpp
inline void set_boundary(double p0_new, double v0_new, double a0_new, double pf_new, double vf_new, double af_new) {
    a[0] = a0_new;
    v[0] = v0_new;
    p[0] = p0_new;
    af = af_new;
    vf = vf_new;
    pf = pf_new;
}
```

函数只设置初始边界 `p[0]`、`v[0]`、`a[0]` 和目标 `pf`、`vf`、`af`，没有计算阶段时间，也没有提前设置最后一个状态边界。

当求解器需要尝试多条候选轨迹时，可以通过另一个重载从已有 Profile 复制相同的运动任务：

```cpp
inline void set_boundary(const Profile& profile) {
    a[0] = profile.a[0];
    v[0] = profile.v[0];
    p[0] = profile.p[0];
    af = profile.af;
    vf = profile.vf;
    pf = profile.pf;
    brake = profile.brake;
    accel = profile.accel;
}
```

注意这里复制的是边界状态和子轨迹，不是另一条候选轨迹的阶段时间和积分结果。每个新的候选都需要自行计算时间并进行校验。

### 3.2 从时间求解进入轨迹校验

以 `src/ruckig/position_third_step1.cpp` 中的 `PositionThirdOrderStep1::get_profile()` 为例，求解器先从 `valid_profiles` 候选数组取得一个位置，再复制输入 Profile 的边界：[S3]

```cpp
const ProfileIter start = valid_profiles.begin();
ProfileIter profile = start;
profile->set_boundary(input);
```

随后根据初始状态和目标状态选择不同的时间求解函数。在目标速度、目标加速度为零，且不属于静止原点特殊情况的一条执行路径中，`get_profile()` 首先尝试 `time_all_vel()`，传入沿候选方向整理好的速度、加速度、Jerk 极限。

在 `PositionThirdOrderStep1::time_all_vel()` 中，第一种候选轨迹使用完整的加速、匀速、减速平台。它先计算 `t[0]` 至 `t[3]`，再计算最后三个阶段，下面是该候选末尾的连续源码片段：[S3]

```cpp
profile->t[4] = -aMin/jMax;
profile->t[5] = -(af_af/2 - aMin*aMin - jMax*(vf - vMax))/(aMin*jMax);
profile->t[6] = profile->t[4] + af/jMax;
if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
    add_profile(profile);
    return;
}
```

此时七个阶段时间均已经计算完成。`check()` 的两个显式模板参数分别指定 Jerk 控制符号序列和极限平台组合，普通参数传入当前候选的 Jerk、速度与加速度边界。

若 `check()` 返回 `true`，调用方通过 `add_profile()` 保留当前候选并返回；若返回 `false`，`time_all_vel()` 继续尝试其他极限平台组合。这里不展开 `t[0]` 至 `t[6]` 的复杂求解公式，下面进入负责验证这些结果的 `Profile::check()`。[S2][S3]

## 4. 三阶位置轨迹校验：Profile::check()

`check()` 是三阶位置接口的候选校验函数。它接收求解器已经计算出的阶段时间，配置每段 Jerk，逐段积分，最终判断候选轨迹是否满足运动约束与目标状态。

函数按照下面的顺序执行：[S2]

```mermaid
flowchart TD
    A["求解器传入候选阶段时间和极限"] --> B["检查时间并计算累计时间"]
    B --> C["按 ReachedLimits 检查平台时间"]
    C --> D["配置 Jerk 与实际速度边界"]
    D --> E["逐段积分，修正特定边界，检查内部速度极值"]
    E --> F["检查终点及中间状态"]
    F --> G["返回 true 或 false"]
```

其中任何一项检查不成立，都可能直接返回 `false`，不需要继续计算其余阶段。下面按函数实际顺序阅读源码。

### 4.1 阶段时间检查与累计时间

`Profile::check()` 的函数签名和开头的连续源码如下：[S2]

```cpp
template<ControlSigns control_signs, ReachedLimits limits, bool set_limits = false>
bool check(double jf, double vMax, double vMin, double aMax, double aMin) {
    if (t[0] < 0) {
        return false;
    }

    t_sum[0] = t[0];
    for (size_t i = 0; i < 6; ++i) {
        if (t[i+1] < 0) {
            return false;
        }

        t_sum[i+1] = t_sum[i] + t[i+1];
    }
```

这里首先检查七个阶段时间是否为负数。求解方程得到负时间，表示当前候选类型无法满足该组输入，而不是轨迹要反向运行一段负时间。零时间则是允许的，表示对应阶段不存在。

`t_sum[0]` 直接等于第一段的时长，后续每次将下一段时长累加到前一段的结束时间。对于第 1 节的标准 S 型轨迹，可以直接得到以下累计时间：

| i | `t[i]` (s) | `t_sum[i]` (s) |
| ---: | ---: | ---: |
| 0 | 1.0 | 1.0 |
| 1 | 0.5 | 1.5 |
| 2 | 1.0 | 2.5 |
| 3 | 1.0 | 3.5 |
| 4 | 1.0 | 4.5 |
| 5 | 0.5 | 5.0 |
| 6 | 1.0 | 6.0 |

例如第 4 段（数组下标 `3`）结束时，`t_sum[3]=3.5 s`。第 5 段（下标 `4`）持续 `t[4]=1 s`，对应全局时间 3.5～4.5 s。如果在整条轨迹开始后的第 4 秒采样，则应以边界 4 的状态为初值，使用 $4-3.5=0.5$ s 作为当前阶段的积分时间，而不是直接使用 4 s。

`t_sum.back()` 即 `t_sum[6]`，表示七段主轨迹的总时间；如果还包含制动或加速子轨迹，它们的时间需要另行计入。通过保存每段的时间和起始状态即可计算任意时刻的运动参考值，不必预先保存每一个控制周期的状态。

### 4.2 ReachedLimits：八种极限平台组合

在 `Profile` 中定义了以下候选分类：[S2]

```cpp
enum class ReachedLimits { ACC0_ACC1_VEL, VEL, ACC0, ACC1, ACC0_ACC1, ACC0_VEL, ACC1_VEL, NONE } limits;
```

在第 1 节的标准正向七阶段图中，橙色加速度曲线包含两个水平平台，蓝色速度曲线包含一个水平平台。它们分别对应：

| 分类标识 | 典型对应阶段 | 含义 |
| --- | --- | --- |
| `ACC0` | `t[1]` | 第一加速度极限平台 |
| `VEL` | `t[3]` | 速度极限平台 |
| `ACC1` | `t[5]` | 第二加速度极限平台 |

`ACC0` 和 `ACC1` 中的数字表示第一组和第二组极限条件，不是加速度的具体数值。对标准正向轨迹，第一组对应正加速度，第二组对应负加速度；反向候选时可以相反。`VEL` 对应速度达到极限并保持，此时加速度为零。

三个平台的典型存在组合共有八种。以下各图均使用 Jerk 幅值 1 m/s³、加速度范围 ±1 m/s²、速度范围 ±2 m/s，起始位置为零，初始和目标加速度为零。每种类型是独立的理论轨迹，初始速度、目标位置和目标速度允许不同；图中灰色虚线为限值或阶段边界，橙色背景标出加速度平台，蓝色背景标出匀速平台。为便于观察正向速度过程，图中的速度下限 -2 m/s 不在显示范围内。

| 类型 | 第一加速度平台 | 匀速平台 | 第二加速度平台 |
| --- | :---: | :---: | :---: |
| ACC0 | 有 | 无 | 无 |
| ACC1 | 无 | 无 | 有 |
| VEL | 无 | 有 | 无 |
| ACC0_ACC1 | 有 | 无 | 有 |
| ACC0_VEL | 有 | 有 | 无 |
| ACC1_VEL | 无 | 有 | 有 |
| ACC0_ACC1_VEL | 有 | 有 | 有 |
| NONE | 无 | 无 | 无 |

**ACC0：第一加速度极限平台**

![ACC0](images/02-acc0.png)

第一组加速度达到 +1 m/s² 并保持，第二组负加速度只达到 -0.65 m/s²。速度峰值为 1.6 m/s，没有达到速度上限 2 m/s。该运动需要较大幅度的提速，随后只需降低一部分速度，因此只有第一加速度平台。

**ACC1：第二加速度极限平台**

![ACC1](images/02-acc1.png)

第一组加速度峰值为 +0.65 m/s²，第二组加速度达到 -1 m/s² 并保持。它与 ACC0 的例子相反：从较高的初始速度开始，先稍微加速，再较大幅度减速。负加速度期间速度仍然为正，机器人没有反向运动。

**VEL：速度极限平台**

![VEL](images/02-vel.png)

两组加速度都没有达到加速度极限，但速度仍然达到了 2 m/s 并保持。速度达到上限只需要足够的加速度面积，不要求加速度先达到上限。该例的初始速度已经较高，只需少量速度增量即可进入匀速。

**ACC0_ACC1：两个加速度极限平台**

![ACC0_ACC1](images/02-acc0-acc1.png)

先达到正加速度上限，再达到负加速度下限，速度峰值仍低于 2 m/s。`t[3]=0`，中间没有匀速。由于 `t[2]` 与 `t[4]` 的 Jerk 都为负，这两段可以在时间轴上直接连接；加速度经过零时速度达到峰值，但不需要在那里停留。

**ACC0_VEL：第一加速度极限平台与速度极限平台**

![ACC0_VEL](images/02-acc0-vel.png)

前半部分达到最大正加速度，速度达到 2 m/s 后进入匀速。后半部分只需减速至较高的目标速度，因而没有达到负加速度极限。

**ACC1_VEL：第二加速度极限平台与速度极限平台**

![ACC1_VEL](images/02-acc1-vel.png)

前半部分仅需小幅提高速度即可到达 2 m/s，匀速之后需要较大幅度减速，因而第二组加速度达到极限。

**ACC0_ACC1_VEL：三个极限平台均存在**

![ACC0_ACC1_VEL](images/02-acc0-acc1-vel.png)

完整的七阶段标准形态，两侧加速度极限和中间速度极限均达到，并分别保持一段时间。该图的初始速度与目标速度均为 0.5 m/s，说明完整 S 型位置轨迹并不要求从静止起步或者在终点停车。

**NONE：没有显式极限平台的候选类型**

![NONE](images/02-none.png)

三个平台的时间均为零，但仍有四个有效的 Jerk 阶段。`NONE` 不是没有运动、没有加速度或没有 Jerk，而是没有采用上述显式极限平台组合的候选类型。

各图对应的阶段时间如下，单位为 s。

| 类型 | `t[0]` | `t[1]` | `t[2]` | `t[3]` | `t[4]` | `t[5]` | `t[6]` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ACC0 | 1 | 0.5 | 1 | 0 | 0.65 | 0 | 0.65 |
| ACC1 | 0.65 | 0 | 0.65 | 0 | 1 | 0.5 | 1 |
| VEL | 0.65 | 0 | 0.65 | 0.6 | 0.65 | 0 | 0.65 |
| ACC0_ACC1 | 1 | 0.5 | 1 | 0 | 1 | 0.5 | 1 |
| ACC0_VEL | 1 | 0.5 | 1 | 0.6 | 0.65 | 0 | 0.65 |
| ACC1_VEL | 0.65 | 0 | 0.65 | 0.6 | 1 | 0.5 | 1 |
| ACC0_ACC1_VEL | 1 | 0.5 | 1 | 0.6 | 1 | 0.5 | 1 |
| NONE | 0.65 | 0 | 0.65 | 0 | 0.65 | 0 | 0.65 |

对应的运动状态如下。

| 类型 | 初始速度 (m/s) | 峰值速度 (m/s) | 目标速度 (m/s) | 总时间 (s) | 目标位置 (m) |
| --- | ---: | ---: | ---: | ---: | ---: |
| ACC0 | 0.1 | 1.6 | 1.1775 | 3.8 | 3.930375 |
| ACC1 | 1.1775 | 1.6 | 0.1 | 3.8 | 3.930375 |
| VEL | 1.5775 | 2.0 | 1.5775 | 3.2 | 5.850750 |
| ACC0_ACC1 | 0.1 | 1.6 | 0.1 | 5.0 | 4.250000 |
| ACC0_VEL | 0.5 | 2.0 | 1.5775 | 4.4 | 6.650375 |
| ACC1_VEL | 1.5775 | 2.0 | 0.5 | 4.4 | 6.650375 |
| ACC0_ACC1_VEL | 0.5 | 2.0 | 0.5 | 5.6 | 7.450000 |
| NONE | 1.1775 | 1.6 | 1.1775 | 2.6 | 3.610750 |

### 4.3 按候选分类检查平台时间

完成普通时间检查后，`Profile::check()` 继续根据模板参数 `limits` 检查对应极限平台是否存在。以下为函数中的连续源码：[S2]

```cpp
if constexpr (limits == ReachedLimits::ACC0_ACC1_VEL || limits == ReachedLimits::ACC0_VEL || limits == ReachedLimits::ACC1_VEL || limits == ReachedLimits::VEL) {
    if (t[3] < std::numeric_limits<double>::epsilon()) {
        return false;
    }
}

if constexpr (limits == ReachedLimits::ACC0 || limits == ReachedLimits::ACC0_ACC1) {
    if (t[1] < std::numeric_limits<double>::epsilon()) {
        return false;
    }
}
if constexpr (limits == ReachedLimits::ACC1 || limits == ReachedLimits::ACC0_ACC1) {
    if (t[5] < std::numeric_limits<double>::epsilon()) {
        return false;
    }
}

if (t_sum.back() > t_max) { // For numerical reasons, is that needed?
    return false;
}
```

`limits` 是模板参数，由调用方选择的候选分类决定。`if constexpr` 在编译期确定分支，不会在运行时根据时间数组反向判断应该使用哪一种轨迹类型。例如，实例化 `check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>()` 时，会保留第一和第二加速度平台的时间检查，不会保留速度平台检查。

`std::numeric_limits<double>::epsilon()` 是机器 epsilon，表示 1.0 和下一个更大的可表示 `double` 数值之间的距离。在常见 IEEE 754 双精度格式下： [S5]

$$
\varepsilon=2^{-52}\approx2.220446049250313\times10^{-16}
$$

阶段时间小于 epsilon 即被对应平台分支拒绝，包括零和极小的正时间。它不是物理时间精度，也不是 `double` 能表示的最小正数。对于普通的阶段时间，只要求非负；对于需要存在的平台，才有这里的额外判据。

源码中三种平台时间的实际检查条件为：

| 候选分类 | `t[1]` 必须 ≥ epsilon | `t[3]` 必须 ≥ epsilon | `t[5]` 必须 ≥ epsilon |
| --- | :---: | :---: | :---: |
| ACC0 | 是 | 否 | 否 |
| ACC1 | 否 | 否 | 是 |
| VEL | 否 | 是 | 否 |
| ACC0_ACC1 | 是 | 否 | 是 |
| ACC0_VEL | 否 | 是 | 否 |
| ACC1_VEL | 否 | 是 | 否 |
| ACC0_ACC1_VEL | 否 | 是 | 否 |
| NONE | 否 | 否 | 否 |

这里的“否”表示没有在这一段代码中额外检查平台时间，不表示对应平台一定不存在。例如 `ACC0_VEL` 的时间判据仅要求 `t[3]` 有效，没有额外要求 `t[1]` 非零。候选方程可以在极限处退化：加速度刚好达到上限后立即下降，达到极限与在极限处保持一段正时间并不是同一个条件。

因此前面八种波形是建立物理直觉的典型形态，而 `ReachedLimits` 在源码中实际上用于区分候选方程及其校验分支。是否达到相应边界还依赖求解器计算的阶段时间，不能仅凭枚举名称推导出比源码更严格的判据。

最后检查 `t_sum.back()`，该版本中 `t_max=1e12` s，是数值范围保护，并非控制周期或任务超时时间。通过这些检查，才开始计算轨迹状态。[S2]

### 4.4 根据 ControlSigns 设置 Jerk

时间数组已经检查完毕，接下来需要为每个阶段设置 Jerk。`Profile` 使用两种控制符号序列：

```cpp
enum class ControlSigns { UDDU, UDUD } control_signs;
```

`Profile::check()` 中，实际的 Jerk 配置为：[S2]

```cpp
if constexpr (control_signs == ControlSigns::UDDU) {
    j = {(t[0] > 0 ? jf : 0), 0, (t[2] > 0 ? -jf : 0), 0, (t[4] > 0 ? -jf : 0), 0, (t[6] > 0 ? jf : 0)};
} else {
    j = {(t[0] > 0 ? jf : 0), 0, (t[2] > 0 ? -jf : 0), 0, (t[4] > 0 ? jf : 0), 0, (t[6] > 0 ? -jf : 0)};
}
```

`jf` 是当前候选传入的有符号基准 Jerk。U 表示使用 `jf`，D 表示使用 `-jf`；只有 `jf` 为正时，U 才对应正 Jerk、D 才对应负 Jerk。

七阶段中 `t[1]`、`t[3]`、`t[5]` 使用零 Jerk，四个字母对应其他四段的 Jerk 符号。两个序列只有 `t[4]` 和 `t[6]` 不同。

| 阶段 | UDDU | UDUD |
| --- | ---: | ---: |
| `t[0]` | +jf | +jf |
| `t[1]` | 0 | 0 |
| `t[2]` | -jf | -jf |
| `t[3]` | 0 | 0 |
| `t[4]` | -jf | +jf |
| `t[5]` | 0 | 0 |
| `t[6]` | +jf | -jf |

![UDDU 与 UDUD 的 Jerk、加速度、速度对比](images/03-uddu-udud.png)

图中使用相同的七段时长 (1、0.5、1、1、1、0.5、1 s)，相同的零初始速度、零初始加速度和 `jf=1 m/s³`。左侧 UDDU 是标准的先加速、再减速过程，最终速度为 0；右侧 UDUD 在后半段重新建立正加速度，最终速度为 3 m/s。这里只比较改变控制符号序列后的运动形态，并不要求右侧满足左侧的速度上限或目标位置。

实际 UDUD 也不一定表现为连续两次正向加速。由于每段持续时间可以不同，前半段退出加速度时可能越过零并进入负加速度区域，后半段再通过正 Jerk 将加速度提高。比如初始速度 1 m/s、初始加速度 0，阶段时间为 (0.5、0、1.5、0、1.5、0、0.5 s)，`jf=1 m/s³`：`t[2]` 内加速度从 +0.5 降到 -1 m/s²，速度先增后减；`t[4]` 内加速度从 -1 升至 +0.5 m/s²，速度先减后增，最终速度为 0.5 m/s。这个候选具有内部速度极大值和极小值，而不是标准的单一速度峰值。指定时间求解器确实包含 UDUD 候选分支。[S4]

每个非零 Jerk 的赋值还包含 `(t[i] > 0 ? jf : 0)` 这样的判断。若该阶段持续时间大于零，就按控制符号序列设置对应 Jerk；若持续时间为零，则将该段 Jerk 设置为零。数学上零时长不产生状态增量，将 Jerk 清零可以明确表示该阶段没有实际控制动作。这里没有根据当前速度所在象限动态决定 Jerk，而是根据求解器选择的控制序列、有符号基准 Jerk 和各段时长进行配置。

需要注意：Jerk 为零表示加速度保持不变，并不直接表示匀速；只有加速度同时为零才会保持速度不变。

### 4.5 确定候选方向与实际速度边界

`Profile` 使用 `enum class Direction { UP, DOWN } direction;` 保存候选方向。在 Jerk 数组设置完成后，`Profile::check()` 继续执行以下代码：[S2]

```cpp
direction = (vMax > 0) ? Profile::Direction::UP : Profile::Direction::DOWN;
const double vUppLim = (direction == Profile::Direction::UP ? vMax : vMin) + v_eps;
const double vLowLim = (direction == Profile::Direction::UP ? vMin : vMax) - v_eps;
```

`vMax` 并不始终等于应用层配置的原始最大速度。为了让同一套求解方程处理正方向和负方向，求解器会沿当前候选方向传入速度、加速度和 Jerk 边界。

例如 `PositionThirdOrderStep1::get_profile()` 在目标速度、目标加速度近零的分支中，根据位置差 `pd = pf - p0` 选择方向：[S3]

```cpp
const double vMax = (pd >= 0) ? _vMax : _vMin;
const double vMin = (pd >= 0) ? _vMin : _vMax;
const double aMax = (pd >= 0) ? _aMax : _aMin;
const double aMin = (pd >= 0) ? _aMin : _aMax;
const double jMax = (pd >= 0) ? _jMax : -_jMax;
```

原始限制由 `_vMax`、`_vMin`、`_aMax`、`_aMin`、`_jMax` 保存。假设速度范围 [-1.5, 2] m/s，加速度范围 [-1, 2] m/s²，Jerk 幅值为 4 m/s³，则参数映射如下。

| 参数 | UP 候选 | DOWN 候选 |
| --- | ---: | ---: |
| `vMax` | 2 | -1.5 |
| `vMin` | -1.5 | 2 |
| `aMax` | 2 | -1 |
| `aMin` | -1 | 2 |
| `jf`（此处由 jMax 传入） | 4 | -4 |
| 实际速度上限（不含容差） | 2 | 2 |
| 实际速度下限（不含容差） | -1.5 | -1.5 |

在其他候选分支或尝试相反方向时，调用方也可以交换参数并反转 Jerk。因此 `Direction::UP` 和 `Direction::DOWN` 表示**候选求解方向**，而不是保证轨迹中的速度始终为正或始终为负。

![UP 与 DOWN 候选轨迹方向](images/04-direction.png)

图中为对称限制、零初始状态以及相同阶段时间下的正反方向镜像，`jf` 分别为 +1 和 -1 m/s³。在非对称限制或非零初始状态下，不能简单将正向轨迹取反作为另一组有效解。

回到 `Profile::check()`，利用 `direction` 重新确定物理意义上的速度上下限，随后分别增加、减去 `v_eps=1e-12` 的数值容差，避免接近极限的舍入误差造成误判。得到的 `vUppLim`、`vLowLim` 将用于下一步积分时的速度极值检查。[S2]

### 4.6 逐段积分与加速度边界修正

有了七段时长和对应 Jerk，`Profile::check()` 就可以从边界 0 开始计算整条轨迹。函数中的积分循环如下：[S2]

```cpp
for (size_t i = 0; i < 7; ++i) {
    a[i+1] = a[i] + t[i] * j[i];
    v[i+1] = v[i] + t[i] * (a[i] + t[i] * j[i] / 2);
    p[i+1] = p[i] + t[i] * (v[i] + t[i] * (a[i] / 2 + t[i] * j[i] / 6));
    if constexpr (limits == ReachedLimits::ACC0_ACC1_VEL || limits == ReachedLimits::ACC0_ACC1 || limits == ReachedLimits::ACC0_VEL || limits == ReachedLimits::ACC1_VEL || limits == ReachedLimits::VEL) {
        if (i == 2) {
            a[3] = 0.0;
        }
    }
    if constexpr (set_limits) {
        if constexpr (limits == ReachedLimits::ACC1) {
            if (i == 2) {
                a[3] = aMin;
            }
        }

        if constexpr (limits == ReachedLimits::ACC0_ACC1) {
            if (i == 0) {
                a[1] = aMax;
            }

            if (i == 4) {
                a[5] = aMin;
            }
        }
    }
    if (i > 1 && a[i+1] * a[i] < -std::numeric_limits<double>::epsilon()) {
        const double v_a_zero = v[i] - (a[i] * a[i]) / (2 * j[i]);
        if (v_a_zero > vUppLim || v_a_zero < vLowLim) {
            return false;
        }
    }
}
```

前三行是第 2 节积分公式在七阶段数组上的应用。第 `i` 段从 `p[i]`、`v[i]`、`a[i]` 出发，经过 `t[i]` 后得到下一边界的 `p[i+1]`、`v[i+1]`、`a[i+1]`。下一轮循环再从这个边界状态继续计算。

$$
\begin{aligned}
a_{i+1}&=a_i+j_it[i]\\
v_{i+1}&=v_i+a_it[i]+\frac12j_it[i]^2\\
p_{i+1}&=p_i+v_it[i]+\frac12a_it[i]^2+\frac16j_it[i]^3
\end{aligned}
$$

当某个阶段时间为零时，该阶段不会产生状态增量，相邻边界在时间轴上重合。积分得到边界状态后，源码还会对少数已经由候选轨迹方程确定的加速度边界进行精确赋值。先看循环中的第一类处理：

```cpp
if constexpr (
    limits == ReachedLimits::ACC0_ACC1_VEL ||
    limits == ReachedLimits::ACC0_ACC1 ||
    limits == ReachedLimits::ACC0_VEL ||
    limits == ReachedLimits::ACC1_VEL ||
    limits == ReachedLimits::VEL
) {
    if (i == 2) {
        a[3] = 0.0;
    }
}
```

这些候选的阶段构造关系要求第三阶段结束时回到零加速度，因此将 `a[3]` 明确设为 `0.0`。对于 `VEL`，这个边界是匀速阶段的起点；对于 `ACC0_ACC1`，即使 `t[3]` 为零，`a[3]` 仍是从第一组加速度变化转入第二组加速度变化的连接边界。

`ACC1` 没有包含在这组条件中。它有一种特殊的阶段合并形式：原本连续的两个负 Jerk 阶段合并到 `t[2]`，所以第三阶段结束时已经到达 `aMin`，而不是零。下面看这个候选的时间构造。

`src/ruckig/position_third_step1.cpp` 的 `time_all_none_acc0_acc1()` 在 ACC1 分支中写入以下阶段时间，并将 `set_limits` 设为 `true`：[S3]

```cpp
profile->t[0] = t;
profile->t[1] = 0;
profile->t[2] = (a0 - aMin) / jMax + t;
profile->t[3] = 0;
profile->t[4] = 0;
profile->t[5] = h3_acc1 - (2 * a0 + jMax * t) * t / aMin;
profile->t[6] = (af - aMin) / jMax;

if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1, true>(
        jMax, vMax, vMin, aMax, aMin)) {
    add_profile(profile);
    if (return_after_found) {
        return;
    }
}
```

这里 `t[1]`、`t[3]`、`t[4]` 都为零。`t[0]` 先使用正 Jerk 建立正加速度，随后 `t[2]` 使用负 Jerk 一直下降到 `aMin`。由于 `t[3]` 和 `t[4]` 不再承担独立的运动时间，原本可以分开的负 Jerk 过程被合并到了 `t[2]`。

![ACC1 候选的 Jerk、加速度和速度曲线，标出 a[3] = aMin](images/09-acc1-boundary-curves.png)

在这条候选中，`t[0]=t`，`t[2]=(a0-aMin)/jMax+t`。按 UDDU 的 Jerk 符号，前两段非零 Jerk 分别为 `+jMax` 和 `-jMax`，因此：

$$
\begin{aligned}
a[1]&=a_0+j_{\max}t[0]\\
a[3]&=a[1]-j_{\max}t[2]\\
&=a_0+j_{\max}t-j_{\max}\left(\frac{a_0-a_{\min}}{j_{\max}}+t\right)\\
&=a_{\min}
\end{aligned}
$$

所以这个 ACC1 候选的 `a[3]` 应当是 `aMin`。源码在 `i==2` 时直接赋值：

```cpp
if constexpr (set_limits) {
    if constexpr (limits == ReachedLimits::ACC1) {
        if (i == 2) {
            a[3] = aMin;
        }
    }
}
```

该候选的 `t[3]`、`t[4]` 都为零，因此 `a[4]`、`a[5]` 会通过后续两次零时间积分沿用 `a[3]` 的值。也就是说，虽然曲线上 `a[3]` 到 `a[5]` 之间没有实际运动时间，后面的 `t[5]` 恒加速度阶段仍然从 `aMin` 开始；不需要再单独给 `a[5]` 赋值。

再看同时达到两个加速度极限的 `ACC0_ACC1`。`src/ruckig/position_third_step1.cpp` 的 `time_acc0_acc1()` 已经根据边界条件计算出 `h1`、`h2`、`h3`，随后构造七段时间：[S3]

```cpp
profile->t[0] = (-a0 + aMax) / jMax;
profile->t[1] = h2 - h1 / aMax;
profile->t[2] = aMax / jMax;
profile->t[3] = 0;
profile->t[4] = -aMin / jMax;
profile->t[5] = h3 + h1 / aMin;
profile->t[6] = profile->t[4] + af / jMax;

if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1, true>(
        jMax, vMax, vMin, aMax, aMin)) {
    add_profile(profile);
}
```

这组时间把两个加速度平台都明确构造出来：`t[1]` 保持第一加速度极限，`t[5]` 保持第二加速度极限；`t[3]` 为零，表示中间没有匀速持续时间，但第三阶段结束的边界仍然是零加速度。

![ACC0_ACC1 候选的 Jerk、加速度和速度曲线，标出 a[1]、a[3]、a[5]](images/10-acc0-acc1-boundary-curves.png)

三个关键边界可以直接从阶段时间得到：

第一阶段结束时：

$$
\begin{aligned}
a[1]&=a_0+j_{\max}t[0]\\
&=a_0+j_{\max}\frac{a_{\max}-a_0}{j_{\max}}\\
&=a_{\max}
\end{aligned}
$$

第三阶段结束时：

$$
\begin{aligned}
a[3]&=a[1]-j_{\max}t[2]\\
&=a_{\max}-j_{\max}\frac{a_{\max}}{j_{\max}}\\
&=0
\end{aligned}
$$

第五阶段结束时：

$$
\begin{aligned}
a[5]&=a[3]-j_{\max}t[4]\\
&=0-j_{\max}\left(-\frac{a_{\min}}{j_{\max}}\right)\\
&=a_{\min}
\end{aligned}
$$

因此，ACC0_ACC1 的三个关键边界分别是 `a[1]=aMax`、`a[3]=0`、`a[5]=aMin`。其中 `a[3]=0` 由前面的 `ReachedLimits` 分支处理；另外两个边界由 `set_limits=true` 分支处理：

| 候选类型 | `a[1]` | `a[3]` | `a[5]` | 显式赋值 |
| --- | --- | --- | --- | --- |
| `ACC1` | 积分得到 | `aMin` | 由零时间阶段继承 `aMin` | `a[3] = aMin` |
| `ACC0_ACC1` | `aMax` | `0` | `aMin` | 三个边界均有对应处理 |

```cpp
if constexpr (set_limits) {
    if constexpr (limits == ReachedLimits::ACC0_ACC1) {
        if (i == 0) {
            a[1] = aMax;
        }

        if (i == 4) {
            a[5] = aMin;
        }
    }
}
```

### 已知加速度边界的数值修正

这不是因为其他中间状态不重要。位置、速度和加速度的每个中间状态都会参与后续积分；区别在于，这几个加速度边界的理论值已经由候选轨迹的构造公式明确确定，而一般中间状态没有另一个独立的精确目标值，只能由运动学积分计算出来。

例如 `a0=0.2`、`aMax=2.0`、`jMax=3.0` 时，先计算 `t[0]=(aMax-a0)/jMax`，再通过 `a0+jMax*t[0]` 反算边界，浮点结果可能是 `1.9999999999999998`，而不是精确的 `2.0`。如果求解方程已经保证这个边界就是 `aMax`，直接写入 `aMax` 就能消除这点舍入残差。这样做尤其有利于后续 Jerk 为零的阶段：加速度误差不会在该阶段自行消失，而会保持为常量，并继续影响速度和位置。

假设某个零 Jerk 阶段开始时只有加速度存在一个很小的误差 `δa`，持续时间为 `T`，则这个误差会造成：

$$
\Delta v=\delta a\,T,\qquad
\Delta p=\frac12\delta a\,T^2
$$

因此，`a[1]`、`a[5]` 这类恒加速度平台的起始边界，以及 `a[3]` 这样的关键连接边界，若已知理论值，就可以在后续阶段使用前先恢复为精确边界值。已经修正的值还会自然传递到相邻零 Jerk 阶段。因为零 Jerk 阶段满足 `a[i+1] = a[i] + t[i] * 0 = a[i]`，所以 `a[1]` 修正后，经过 `t[1]` 得到的 `a[2]` 会保持同一个值；`a[3]` 经过 `t[3]` 得到 `a[4]` 时也一样；`a[5]` 经过 `t[5]` 得到 `a[6]` 时同样如此，不需要重复赋值。循环的执行顺序也很重要：当前阶段的 `a[i+1]`、`v[i+1]`、`p[i+1]` 先完成积分，随后才修正 `a[i+1]`；当前阶段已经算出的速度和位置不会被回头改写，下一阶段则会使用修正后的加速度继续计算。

这属于轨迹计算中的数值一致性处理，不是直接给电机增加减振或滤波。它可以避免极小的舍入残差继续进入后续阶段，但不能据此声称能够消除机械振动。实际机械波动还取决于轨迹采样、控制周期、伺服响应、反馈噪声和机械系统本身。

其他边界没有被统一赋值，不是因为它们影响较小，而是因为它们通常是积分过程中自然产生的中间状态，并没有由当前候选分类单独规定一个可直接写入的精确值。若把这些状态随意替换成 `0`、`aMax` 或 `aMin`，反而会改变轨迹。位置和速度的中间值同样必须由积分得到；最终的 `p[7]`、`v[7]`、`a[7]` 更不能直接改成目标值，否则就会掩盖候选轨迹没有真正到达目标的问题。

还要注意，`set_limits` 不是对所有达到加速度极限的候选统一执行的全局修正。当前版本中，ACC1 和 ACC0_ACC1 的上述求解分支显式传入 `true`；ACC0 单独候选的调用没有传入该参数，因此不会执行这两处 `set_limits` 赋值。这里描述的是这些特定候选方程与校验代码之间的配合，不能推广成“所有极限平台边界都会被强制重写”。

## 4.7 阶段内部速度极值

回到 `Profile::check()` 的积分循环末尾。计算完成当前阶段的起点和终点速度之后，程序还需要检查这个阶段的内部速度极值。

$$
v(\tau)=v_i+a_i\tau+\frac12j_i\tau^2,\qquad
 a(\tau)=a_i+j_i\tau
$$

这里 $\tau$ 表示**从当前阶段开始经过的局部时间**，单位为秒，取值范围为 $0\le\tau\le t[i]$。例如第 5 段从全局时间 3.5 s 开始，全局时刻 4 s 对应本段的 $\tau=0.5$ s。$v_i$、$a_i$ 是该段起始速度和加速度，$j_i$ 是该段恒定 Jerk。

由于速度的导数就是加速度，当加速度由正变负时，速度先增加再减小，形成局部最大值；当加速度由负变正时，速度先减小再增加，形成局部最小值。因此在加速度发生变号的阶段内，令加速度为零即可求出速度极值对应的时刻：

$$
\begin{aligned}
a(\tau)&=a_i+j_i\tau=0\\
j_i\tau&=-a_i\\
\tau_{\mathrm{zero}}&=-\frac{a_i}{j_i}
\end{aligned}
$$

将该时刻代入速度积分公式：

$$
\begin{aligned}
v_{\mathrm{ext}}&=v_i+a_i\tau_{\mathrm{zero}}+\frac12j_i\tau_{\mathrm{zero}}^2\\
&=v_i+a_i\left(-\frac{a_i}{j_i}\right)+\frac12j_i\left(-\frac{a_i}{j_i}\right)^2\\
&=v_i-\frac{a_i^2}{j_i}+\frac{a_i^2}{2j_i}\\
&=\boxed{v_i-\frac{a_i^2}{2j_i}}
\end{aligned}
$$

该公式也可以直接通过加速度曲线的三角形面积得到。从阶段起点至加速度过零点的有符号面积为 $\Delta v=\frac12 a_i\tau_{\mathrm{zero}}$，代入过零时间，结果完全相同。

假设某段持续 1 s，初始速度为 1 m/s，初始加速度为 +2 m/s²，Jerk 为 -4 m/s³，速度上限为 1.3 m/s：

![加速度过零、三角形面积与速度极值](images/06-zero-crossing.png)

橙色曲线表示加速度，它在前 0.5 s 从 +2 降到 0，后 0.5 s 从 0 降到 -2。前半部分的正面积使速度增加 0.5 m/s，后半部分的负面积使速度减少 0.5 m/s。蓝色速度曲线的两个端点均为 1 m/s，内部峰值却达到 1.5 m/s。

$$
\begin{aligned}
\tau_{\mathrm{zero}}&=-\frac{2}{-4}=0.5\ \mathrm{s}\\
\Delta v&=\frac12\times0.5\times2=0.5\ \mathrm{m/s}\\
v_{\mathrm{ext}}&=1+0.5=1.5\ \mathrm{m/s}
\end{aligned}
$$

| 阶段内时间 (s) | 加速度 (m/s²) | 速度 (m/s) | 与 1.3 m/s 上限比较 |
| ---: | ---: | ---: | --- |
| 0 | 2 | 1.000 | 正常 |
| 0.25 | 1 | 1.375 | 超限 |
| 0.5 | 0 | 1.500 | 超限，局部最大值 |
| 0.75 | -1 | 1.375 | 超限 |
| 1 | -2 | 1.000 | 正常 |

因此，仅检查阶段端点无法保证速度过程满足限制。前面的 `Profile::check()` 积分循环已包含段内过零判断及极值计算：`v_a_zero = v[i] - (a[i] * a[i]) / (2 * j[i])`。一旦算出的极值超过 `vUppLim` 或低于 `vLowLim`，便立即返回 `false`。[S2]

由于段内 Jerk 恒定，加速度是一条直线，只要起点和终点加速度异号，就能判断加速度在阶段内部穿过零点。相乘为负数就是异号的数学判据：

| `a[i]` | `a[i+1]` | 乘积 | 阶段内部过零情况 |
| ---: | ---: | ---: | --- |
| +2 | +1 | +2 | 不过零 |
| -2 | -1 | +2 | 不过零 |
| +2 | -2 | -4 | 从正变负，速度局部最大 |
| -2 | +2 | -4 | 从负变正，速度局部最小 |
| +2 | 0 | 0 | 只在终点到达零 |

使用 `-std::numeric_limits<double>::epsilon()` 而不是直接与 0 比较，可以避免某些非常小的浮点残差进入极值计算分支。这是 Ruckig 在当前实现中使用的绝对数值阈值，并不等于加速度的测量误差。由严格异号条件可知正常连续积分下 Jerk 必不为零，因此公式分母中的 `j[i]` 不需要在这一分支再单独判断为零。

`i > 1` 表示该实现不在前两个阶段执行这项内部速度极值检查。结合函数末尾对中间速度的检查范围，可以看出它是候选轨迹校验的一部分，并不是接受任意时长、任意初值的全程安全检查器。初始速度和加速度过高时，算法允许起始阶段发生特定的恢复性运动；外层输入检查、制动轨迹和候选方程共同约束这一行为。[S2] 如果独立实现要求严格全程限速的通用校验器，应根据其契约检查所有实际段的端点和内部极值，而不是直接沿用这里的下标范围。

加速度在每个恒定 Jerk 阶段内是线性的，所以它的极值位于阶段端点；速度是二次函数，则可能在内部产生极值。这样便可以通过解析公式直接确定极值，无须依靠固定控制周期不断采样寻找峰值。

### 4.8 最终状态与中间运动限制校验

当七段积分全部完成且内部速度极值没有触发拒绝时，`Profile::check()` 继续记录候选类型和确定加速度范围。以下为函数末尾源码；仅分开展示边界设置与返回条件，中间的上游调试注释不列入代码块。[S2]

```cpp
this->control_signs = control_signs;
this->limits = limits;
const double aUppLim = (direction == Profile::Direction::UP ? aMax : aMin) + a_eps;
const double aLowLim = (direction == Profile::Direction::UP ? aMin : aMax) - a_eps;
```

加速度边界与前面的速度边界使用相同的方向处理方法，`aUppLim`、`aLowLim` 表示物理数值上的上限和下限，而不是简单假定 `aMax` 永远大于 `aMin`。

随后 `Profile::check()` 通过以下返回表达式完成最终判断：

```cpp
return std::abs(p.back() - pf) < p_precision && std::abs(v.back() - vf) < v_precision && std::abs(a.back() - af) < a_precision
    && a[1] >= aLowLim && a[3] >= aLowLim && a[5] >= aLowLim
    && a[1] <= aUppLim && a[3] <= aUppLim && a[5] <= aUppLim
    && v[3] <= vUppLim && v[4] <= vUppLim && v[5] <= vUppLim && v[6] <= vUppLim
    && v[3] >= vLowLim && v[4] >= vLowLim && v[5] >= vLowLim && v[6] >= vLowLim;
```

`p.back()`、`v.back()`、`a.back()` 分别是七段积分后的 `p[7]`、`v[7]`、`a[7]`。位置接口要求三个计算结果都足够接近目标值：

$$
|p_7-p_f|<p_{\mathrm{precision}},\qquad
|v_7-v_f|<v_{\mathrm{precision}},\qquad
|a_7-a_f|<a_{\mathrm{precision}}
$$

这里采用绝对误差判断，而不是直接使用 `==`，因为浮点计算可能产生舍入误差。终点满足目标之后，还要检查特定中间状态是否越界。`a[1]`、`a[3]`、`a[5]` 分别对应三个 Jerk 为零的阶段起点；`v[3]` 至 `v[6]` 则属于源码要求检查的中间速度边界。

注意该函数检查的是**特定边界下标**，不是简单遍历全部八个边界状态。其他边界关系依赖候选时间方程及外层输入、制动等处理。其源码注释也说明，在初始速度和加速度过高时，起始阶段可能突破速度限制。[S2]

具体容差由 `Profile` 类开头的常量定义：[S2]

```cpp
constexpr static double v_eps {1e-12};
constexpr static double a_eps {1e-12};
constexpr static double j_eps {1e-12};

constexpr static double p_precision {1e-8};
constexpr static double v_precision {1e-8};
constexpr static double a_precision {1e-10};
constexpr static double t_precision {1e-12};
constexpr static double t_max {1e12};
```

| 常量 | 数值 | 用途 |
| --- | ---: | --- |
| `v_eps`、`a_eps` | $10^{-12}$ | 速度、加速度上下限比较的边界容差 |
| `j_eps` | $10^{-12}$ | Jerk 幅值限制比较的边界容差 |
| `p_precision`、`v_precision` | $10^{-8}$ | 最终位置、速度与目标的绝对误差阈值 |
| `a_precision` | $10^{-10}$ | 最终加速度与目标的绝对误差阈值 |
| `t_precision` | $10^{-12}$ | 时间误差阈值的定义，当前 timing 包装未启用总时长比较 |
| `t_max` | $10^{12}$ | 主轨迹总时间数值范围保护 |

这些常量与前面使用的机器 epsilon 不同。机器 epsilon 描述浮点格式本身的相对精度；这里的常量是实现选择的绝对数值容差。例如计算结果 1.000000001 m/s 与目标 1 m/s 的误差小于 `v_precision`，可以满足最终速度比较。它们不等同于真实电机的控制精度、传感器精度或安全裕量。

至此，`Profile::check()` 返回布尔结果。回到第 3 节的 `PositionThirdOrderStep1::time_all_vel()`：如果校验通过，调用 `add_profile()`。该函数位于 `include/ruckig/position.hpp`：[S7]

```cpp
inline void add_profile(ProfileIter& profile) const {
    const auto prev_profile = profile;
    ++profile;
    profile->set_boundary(*prev_profile);
}
```

它保留当前已计算完成的候选，将迭代器移动至下一候选槽位并复制初始边界和目标边界，为后续尝试准备数据。若校验失败，则不推进候选迭代器，调用方可以继续使用当前槽位尝试其他候选。最终由上层求解流程消费这些有效候选；`check()` 本身不决定哪条轨迹耗时最短。

### 4.9 指定时间候选的校验入口

前面的 `check()` 负责校验已经求出的七阶段轨迹。对于 Step2（指定时间求解），总时长 `tf` 已经给定，求解器需要在该时间内生成满足运动约束的候选轨迹。

例如，在 `src/ruckig/position_third_step2.cpp` 的 `PositionThirdOrderStep2::time_acc0_acc1_vel()` 中，UDDU 候选完成前四个阶段的时间计算后，继续执行以下代码：[S4]

```cpp
profile.t[4] = -aMin/jMax;
profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3] + 2*profile.t[4] + af/jMax);
profile.t[6] = profile.t[4] + af/jMax;

if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
    return true;
}
```

其中 `t[6]` 根据末段的加速度边界确定，`t[5]` 则通过 `tf` 减去其余六段时间之和得到。这样，总时间相等的约束由求解阶段保证，无须在校验阶段再次比较总时间；若剩余时间为负数，仍由 `check()` 的阶段时间检查拒绝该候选。

阶段时间计算完成后，求解器通过 `check_with_timing()` 进入轨迹校验。

#### 第一个重载：使用已确定的 Jerk

`include/ruckig/profile.hpp` 中的六参数重载如下：[S2]

```cpp
template<ControlSigns control_signs, ReachedLimits limits>
inline bool check_with_timing(double, double jf, double vMax, double vMin, double aMax, double aMin) {
    // Time doesn't need to be checked as every profile has a: tf - ... equation
    return check<control_signs, limits>(jf, vMax, vMin, aMax, aMin); // && (std::abs(t_sum.back() - tf) < t_precision);
}
```

第一个 `double` 参数接收 `tf`，但未命名，也未参与实际计算；注释中的总时间误差比较并未启用。这并不是放弃时间约束，而是把时间相等约束交给前面的求解阶段。该重载直接复用 `check()`，执行阶段时间、运动状态积分、速度与加速度边界以及目标状态的校验。

上述 `time_acc0_acc1_vel()` 的调用直接将 `jMax` 作为候选 Jerk `jf` 传入，因此无须再单独比较两者的幅值。

#### 第二个重载：额外校验候选 Jerk 幅值

部分指定时间候选并不直接使用最大 Jerk，而是根据目标状态和指定时间求出一个候选 Jerk `jf`。此时还需要判断该值是否超过允许的 Jerk 限制，使用七参数重载：[S2]

```cpp
template<ControlSigns control_signs, ReachedLimits limits>
inline bool check_with_timing(double tf, double jf, double vMax, double vMin, double aMax, double aMin, double jMax) {
    return (std::abs(jf) < std::abs(jMax) + j_eps) && check_with_timing<control_signs, limits>(tf, jf, vMax, vMin, aMax, aMin);
}
```

这里 `jf` 是求解得到的带符号 Jerk，`jMax` 是沿候选方向传入的 Jerk 极限。由于每个有效 Jerk 阶段只会使用 `jf` 或 `-jf`，而其余阶段的 Jerk 为零，只需要检查基准 Jerk 的幅值：

$$
|j_f|<|j_{\max}|+j_{\varepsilon}
$$

其中 `j_eps` 为 `1e-12`，用于浮点数比较时的边界容差。使用绝对值是为了让正、反方向的候选采用相同的幅值判定规则。

`&&` 具有短路求值特性：若幅值检查失败，函数直接返回 `false`；通过后才调用第一个重载，再由 `check()` 完成轨迹校验。

例如，`PositionThirdOrderStep2::time_acc0_acc1()` 中一个 UDDU 候选使用已经求出的 `jf` 计算阶段时间，并通过七参数重载进行校验。以下为该候选末尾的连续源码片段：[S4]

```cpp
profile.t[4] = -aMin/jf;
profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + 2*profile.t[4] + af/jf);
profile.t[6] = profile.t[4] + af/jf;

if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
    return true;
}
```

两种重载的区别如下：

| 对比项 | 六参数重载 | 七参数重载 |
| --- | --- | --- |
| 候选 Jerk | 典型调用直接传入 `jMax` | 传入单独求得的 `jf` |
| Jerk 幅值检查 | 无独立幅值比较 | 比较 `jf` 与 `jMax` 的绝对值 |
| 总时间与 `tf` 的比较 | 不执行 | 不执行 |
| 轨迹校验 | 直接调用 `check()` | 幅值检查通过后，经六参数重载调用 `check()` |

最终，校验结果返回 Step2 对应的候选求解函数。返回 `true` 时接受该候选并返回成功；返回 `false` 时继续尝试其他可行候选。`check_with_timing()` 不负责计算阶段时间，两个重载只是在普通轨迹校验的基础上适配指定时间求解过程中不同的 Jerk 参数来源。

## 5. 三阶速度轨迹：Profile::check_for_velocity()

前面的三阶位置轨迹要求同时到达目标位置、速度和加速度。三阶速度接口仍然使用同样的恒定 Jerk 积分，只是不再要求最终位置达到指定值，也不以绝对速度上下限作为该接口的规划约束。[S2][S6]

典型应用是移动底盘从当前速度平滑过渡到新的速度指令，例如从 0.3 m/s 过渡到 1 m/s。若目标加速度为零，过渡完成后可以继续匀速运行，不需要为了准确停在某个位置再安排一组减速阶段。对于差速底盘的线速度和角速度，仍需结合左右轮速度约束与运动学关系处理，而不能仅凭独立速度轨迹就保证曲率不变。

### 5.1 速度候选的时间与边界

速度接口通过 `set_boundary_for_velocity()` 设置当前状态和目标速度、加速度：[S2]

```cpp
inline void set_boundary_for_velocity(double p0_new, double v0_new, double a0_new, double vf_new, double af_new) {
    a[0] = a0_new;
    v[0] = v0_new;
    p[0] = p0_new;
    af = af_new;
    vf = vf_new;
}
```

这里保留起始位置，因为积分时仍然会计算位置；但没有设置目标位置 `pf`。

`src/ruckig/velocity_third_step1.cpp` 中的 `VelocityThirdOrderStep1::time_acc0()` 计算存在恒加速度平台的候选，得到阶段时间后调用速度校验函数：[S6]

```cpp
void VelocityThirdOrderStep1::time_acc0(ProfileIter& profile, double aMax, double aMin, double jMax, bool) const {
    profile->t[0] = (-a0 + aMax)/jMax;
    profile->t[1] = (a0*a0 + af*af)/(2*aMax*jMax) - aMax/jMax + vd/aMax;
    profile->t[2] = (-af + aMax)/jMax;
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, aMax, aMin)) {
        add_profile(profile);
    }
}
```

其中 `vd=vf-v0` 为目标速度与初始速度之差。典型的速度过渡只使用 `t[0]`、`t[1]`、`t[2]`，对应建立加速度、保持加速度和退出加速度。其余四个阶段时间不需要参与本次候选，直接设为零。

![三阶速度轨迹 ACC0 与 NONE 对比](images/07-velocity-types.png)

上图以初始和目标加速度均为零的最短时间速度过渡为例，最大加速度 $A=2$ m/s²，Jerk 幅值 $J=4$ m/s³。左图 ACC0 需要增加 2 m/s，因此加速度达到上限后维持一段时间；右图 NONE 仅需增加 0.5 m/s，还没达到加速度上限就必须开始降低加速度。

建立和退出最大加速度各需 $A/J$ 秒，两段三角形加速度面积决定了临界速度变化量：

$$
\Delta v_{\mathrm{critical}}=2\times\frac12\frac{A}{J}A=\frac{A^2}{J}
$$

设 $\Delta v=v_f-v_0>0$，当 $\Delta v>A^2/J$ 时，需要恒加速度平台，速度变化量等于两个三角形面积加矩形面积：

$$
\Delta v=\frac{A^2}{J}+A\,t[1]
$$

由此得到 ACC0 的时间：

$$
\boxed{t[0]=t[2]=\frac{A}{J},\qquad t[1]=\frac{\Delta v}{A}-\frac{A}{J}}
$$

当 $\Delta v\le A^2/J$ 时，不需要恒加速度平台。两段非零 Jerk 时间相同，记为 $r$，此时加速度峰值为 $Jr$，加速度曲线面积为 $Jr^2$。

$$
\boxed{t[0]=t[2]=\sqrt{\frac{\Delta v}{J}},\qquad t[1]=0,\qquad A_{\mathrm{peak}}=\sqrt{J\Delta v}}
$$

对应 `VelocityThirdOrderStep1::time_none()` 的第二个候选分支，它先根据初末加速度和速度变化量计算平方根 `h1`，再求得两段 Jerk 时间；下面是该分支的连续时间赋值和校验片段：[S6]

```cpp
profile->t[0] = (-a0 + h1)/jMax;
profile->t[1] = 0;
profile->t[2] = (-af + h1)/jMax;
profile->t[3] = 0;
profile->t[4] = 0;
profile->t[5] = 0;
profile->t[6] = 0;

if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, aMax, aMin)) {
    add_profile(profile);
}
```

其中 $h_1=\sqrt{(a_0^2+a_f^2)/2+j_{\max}\Delta v}$。将 $a_0=a_f=0$ 代入这组表达式，便得到前面的三角形加速度公式。取 $A=2$、$J=4$，两种类型及临界点的计算结果如下。

| 速度变化量 (m/s) | 峰值加速度 (m/s²) | `t[0]` (s) | `t[1]` (s) | `t[2]` (s) | 总时间 (s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 | 1.414214 | 0.353553 | 0 | 0.353553 | 0.707107 |
| 1 | 2 | 0.5 | 0 | 0.5 | 1 |
| 2 | 2 | 0.5 | 0.5 | 0.5 | 1.5 |

在临界点，加速度刚好达到上限，但平台时间仍为零。前文的 ACC0 平台时间判据会拒绝零时间平台，NONE 可以表示这种退化情况。若误将 0.5 m/s 的速度增量代入 ACC0 时间公式，`t[1]` 会得到 -0.25 s，这也直接体现了时间非负检查的作用。

以上三阶段时间公式只对应零初末加速度、正向速度增量、正的加速度和 Jerk 幅值以及最短时间的典型情形。非零初末加速度、速度反向或者指定时长时，求解器会采用相应候选方程，不能直接套用这组简化公式。

### 5.2 速度轨迹的校验与位置接口的区别

`VelocityThirdOrderStep1` 在计算候选时间后进入 `Profile::check_for_velocity()`。函数签名为 `template<ControlSigns control_signs, ReachedLimits limits> bool check_for_velocity(double jf, double aMax, double aMin)`。它复用三阶位置接口的时间非负检查、累计时间、Jerk 配置和积分表达式，仅在平台时间判断处保留 ACC0 分支：[S2]

```cpp
if constexpr (limits == ReachedLimits::ACC0) {
    if (t[1] < std::numeric_limits<double>::epsilon()) {
        return false;
    }
}
```

与位置接口不同，逐段积分过程中不再执行特殊加速度边界赋值与内部速度极值判断。七段积分完成后，`Profile::check_for_velocity()` 的方向和加速度范围设置如下：[S2]

```cpp
this->control_signs = control_signs;
this->limits = limits;
direction = (aMax > 0) ? Profile::Direction::UP : Profile::Direction::DOWN;
const double aUppLim = (direction == Profile::Direction::UP ? aMax : aMin) + a_eps;
const double aLowLim = (direction == Profile::Direction::UP ? aMin : aMax) - a_eps;
```

`Profile::check_for_velocity()` 随后返回终点速度、加速度和中间加速度限制的判断结果（以下连续片段不包含前面的调试注释）：

```cpp
return std::abs(v.back() - vf) < v_precision && std::abs(a.back() - af) < a_precision
    && a[1] >= aLowLim && a[3] >= aLowLim && a[5] >= aLowLim
    && a[1] <= aUppLim && a[3] <= aUppLim && a[5] <= aUppLim;
```

主要差异如下：

| 检查内容 | 三阶位置 `check()` | 三阶速度 `check_for_velocity()` |
| --- | --- | --- |
| 阶段时间、累计时间 | 检查 | 相同 |
| 平台时间 | 根据八种分类判断 | 仅 ACC0 额外检查 `t[1]` |
| Jerk 配置与逐段积分 | 执行 | 相同 |
| 方向依据 | `vMax > 0` | `aMax > 0` |
| 特定加速度边界赋值 | 包含 | 不包含 |
| 阶段内部速度极值、速度区间 | 检查指定范围 | 不检查 |
| 中间加速度区间 | `a[1]`、`a[3]`、`a[5]` | 相同 |
| 最终位置 `pf` | 检查 | 不检查 |
| 最终速度 `vf`、加速度 `af` | 检查 | 相同 |

速度校验虽然复用七段数组，但不要求所有速度候选都只有三个有效阶段。例如 `VelocityThirdOrderStep1::time_all_single_step()` 在 Jerk 为零、初末加速度相同的特殊情况下可用 `t[3]=vd/a0` 表示恒加速度过渡。[S6] 这再次说明，中间下标 `3` 只表示一个阶段，只有该段加速度为零时才是匀速。

由于速度接口不接收 `vMax`、`vMin`，它没有独立的速度区间检查；目标速度也不必然是整个过渡过程的最大速度。例如初始速度为 1 m/s、初始加速度为 +1 m/s²，目标速度为 1.1 m/s，目标加速度为零，Jerk 幅值限制为 2 m/s³。即使立即使用最大负 Jerk，也要 0.5 s 才能将初始加速度降到零，这段时间的正加速度面积为 0.25 m/s，速度至少升至 1.25 m/s。

![非零初始加速度下的速度过冲](images/08-velocity-overshoot.png)

图中示例通过负 Jerk 将加速度降低至约 -0.547723 m/s²，再通过正 Jerk 将其恢复为零，最终速度回到 1.1 m/s。两段有效时间分别约为 0.773861 s 和 0.273861 s。目标速度约束不等于过程中的速度上限，因此速度控制仍需要结合系统本身的限速契约。

若需要指定完成时间，`check_for_velocity_with_timing()` 与三阶位置接口采用相同的包装方式：基础重载转入 `check_for_velocity()`，另一个重载先判断 Jerk 幅值，未启用独立的总时间误差比较。[S2]

## 6. 其他阶数接口与辅助计算

`profile.hpp` 还提供二阶位置、一阶位置以及二阶速度校验。阶数指对位置的最高受约束导数，不是轨迹阶段的数量。[S2]

| 接口 | 典型运动模型 | 与三阶接口的区别 |
| --- | --- | --- |
| `check_for_second_order()` | 恒加速度分段、梯形速度 | 允许加速度突变，单段速度为一次函数 |
| `check_for_first_order()` | 恒速度分段 | 允许速度突变，仅对最终位置进行校验 |
| `check_for_second_order_velocity()` | 恒加速度速度过渡 | 目标是速度，`t[1]` 为有效过渡阶段 |

二阶位置与二阶速度积分不再使用恒定非零 Jerk，位置计算为二次函数，速度为一次函数。因此在恒加速度阶段内部不会出现额外速度极值；一阶位置进一步简化为 $p=p_0+vt$。这些接口同样可以复用 Profile 数组，但数组中的零 Jerk 不代表低阶模型在加速度或速度突变处具有有限的物理 Jerk。

`Secondary features` 则将相同的运动学公式用于查询。例如 `get_position_extrema()` 通过 `check_step_for_position_extremum()` 和 `check_position_extremum()` 获取可能的位置极值；在恒定非零 Jerk 阶段中，位置极值的候选时刻由速度过零确定：[S2]

$$
\frac12 j_i\tau^2+a_i\tau+v_i=0
$$

令判别式 $D=a_i^2-2j_iv_i$，当 $D\ge0$ 时，候选根为：

$$
\tau=\frac{-a_i\pm\sqrt{D}}{j_i}
$$

只取位于当前阶段内部的根，并用 `integrate()` 计算该时刻的位置及加速度。速度仅接触零而未变号时，不一定形成位置极值；对于一般数学模型，Jerk 为零时还需要考虑恒加速度的一次速度方程。当前 `check_step_for_position_extremum()` 只在 `j != 0` 的分支求内部根，不能把它当成任意运动输入的通用完整求根函数。

类似地，`get_first_state_at_position()` 查询指定位置对应的时间，可以将位置积分式整理成关于局部时间的方程：

$$
\frac16j_i\tau^3+\frac12a_i\tau^2+v_i\tau+(p_i-p^*)=0
$$

其中 $p^*$ 为待查询位置，实际方程可能根据 Jerk、加速度退化成低阶方程。到此，从初始和目标状态、候选时间与 Jerk 设置，到逐段积分、内部极值、终点校验的基本过程已经完整。更复杂的候选时间求解和多自由度同步建立在这些机制之上。

## 资料来源

源码统一采用 Ruckig Community Version 的 commit `14c9814`。本文源码片段依据该版本，许可证为 MIT（见 [Ruckig LICENSE](https://github.com/pantor/ruckig/blob/14c9814/LICENSE) 及随文附带的 [许可证原文](LICENSE-Ruckig.txt)）。数值波形为根据正文给定参数计算的理论示例，不是设备实测或最短时间求解器的输出。

### [S1] [include/ruckig/utils.hpp](https://github.com/pantor/ruckig/blob/14c9814/include/ruckig/utils.hpp)

- 版本：Ruckig commit `14c9814`。
- 使用位置：第 2 节。
- 支撑内容：恒定 Jerk 的 `integrate()` 函数及返回形式。

### [S2] [include/ruckig/profile.hpp](https://github.com/pantor/ruckig/blob/14c9814/include/ruckig/profile.hpp)

- 版本：Ruckig commit `14c9814`。
- 使用位置：第 3～6 节。
- 支撑内容：数据成员、边界设置、极限分类、三阶位置和速度校验、低阶接口及位置查询。

### [S3] [src/ruckig/position_third_step1.cpp](https://github.com/pantor/ruckig/blob/14c9814/src/ruckig/position_third_step1.cpp)

- 版本：Ruckig commit `14c9814`。
- 使用位置：第 3、4 节。
- 支撑内容：候选入口、方向边界传递、ACC1 阶段合并和 `set_limits` 实际调用。

### [S4] [src/ruckig/position_third_step2.cpp](https://github.com/pantor/ruckig/blob/14c9814/src/ruckig/position_third_step2.cpp)

- 版本：Ruckig commit `14c9814`。
- 使用位置：第 4 节。
- 支撑内容：UDDU、UDUD 控制序列与指定时间方程。

### [S5] [std::numeric_limits::epsilon（cppreference）](https://en.cppreference.com/w/cpp/types/numeric_limits/epsilon)

- 类型：C++ 标准库参考资料。
- URL/文档：[std::numeric_limits::epsilon](https://en.cppreference.com/w/cpp/types/numeric_limits/epsilon)
- 使用位置：第 4 节。
- 支撑内容：机器 epsilon 的定义。

### [S6] [src/ruckig/velocity_third_step1.cpp](https://github.com/pantor/ruckig/blob/14c9814/src/ruckig/velocity_third_step1.cpp)

- 版本：Ruckig commit `14c9814`。
- 使用位置：第 5 节。
- 支撑内容：ACC0、NONE 和零 Jerk 速度候选。

### [S7] [include/ruckig/position.hpp](https://github.com/pantor/ruckig/blob/14c9814/include/ruckig/position.hpp)

- 版本：Ruckig commit `14c9814`。
- 使用位置：第 3、4 节。
- 支撑内容：候选数组与 `add_profile()` 的数据推进。
