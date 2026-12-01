<meta name="referrer" content="no-referrer" />

# Ruckig 三阶速度轨迹求解：VelocityThirdOrderStep1 最短时间与不可行区间解析

> 摘要：从 S 型速度过渡出发，推导 Ruckig 三阶速度 Step1 的阶段时间，结合曲线解释 ACC0、NONE、正反方向搜索、最短时间及 Block 不可行时间区间。

[TOC]

## 1. 从轨迹校验到轨迹求解

上一篇《S 型加减速算法解析：从 Jerk 积分到 Ruckig 七阶段轨迹校验》介绍了如何对给定的阶段时间和 Jerk 进行积分，并判断生成的轨迹是否有效。现在反过来思考：如果只知道当前速度、目标速度以及加速度和 Jerk（加加速度）限制，七个阶段的时间应该怎样计算？

这就是在线轨迹生成库 Ruckig 中三阶速度 Step1 的任务。**在加速度和 Jerk 约束下，从当前运动状态平滑过渡到目标运动状态，并且使过渡时间最短。** 优化目标是时间，平滑性通过运动约束保证，而不是额外优化一个舒适度指标。

| 实现 | 解决的问题 |
| --- | --- |
| `VelocityThirdOrderStep1` | 已知运动目标和约束，反求最短轨迹的阶段时间 |
| `Profile::check_for_velocity()` | 已知阶段时间，正向积分并校验候选轨迹 |
| `VelocityThirdOrderStep2` | 已知指定总时间，重新求解轨迹 |

### 1.1 从哪里进入 Step1？

在 `TargetCalculator::calculate()` 中，选择速度接口（`ControlInterface::Velocity`）且最大 Jerk 有限时，经过以下步骤进入三阶速度 Step1。[S1]

```mermaid
flowchart TD
    A["TargetCalculator::calculate()"] --> B["选择速度接口，有限 max_jerk"]
    B --> C["计算 brake 前置修正轨迹"]
    C --> D["设置初始状态和目标状态"]
    D --> E["brake.finalize()：得到主体轨迹起点"]
    E --> F["构造 VelocityThirdOrderStep1"]
    F --> G["get_profile()：求解最短时间"]
```

这里的 `brake` 是**初始状态越界时的前置修正**，不一定意味着减速。比如当前加速度为 3 m/s²，而新的上限为 2 m/s²，不能直接把加速度截断为 2，只能利用负 Jerk 将它降下来。

![初始加速度越界时先执行 brake，再进入主体轨迹](images/02-brake.png)

图中初始速度为 0.3 m/s，Jerk 幅值为 4 m/s³。忽略极小的数值余量，修正时间为 `(3-2)/4 = 0.25 s`，修正期间速度增加 0.625 m/s，因此 Step1 的实际起点为 0.925 m/s、2 m/s²。初始加速度已经处于允许范围时，通常不需要这段前置轨迹。[S5]

`Profile` 中还保留 `accel` 后置子轨迹，但这里分析的调用路径没有启用其计算和积分，持续时间正常为零。它不是主体 S 型曲线的加速阶段。总时长的组成是 `brake.duration + t_sum.back() + accel.duration`。

### 1.2 构造 VelocityThirdOrderStep1

下面进入 `src/ruckig/velocity_third_step1.cpp` 的构造函数。[S2]

```cpp
VelocityThirdOrderStep1::VelocityThirdOrderStep1(
    double v0, double a0, double vf, double af,
    double aMax, double aMin, double jMax
): a0(a0), af(af), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    vd = vf - v0;
}
```

| 参数 | 含义 | 线速度场景单位 |
| --- | --- | --- |
| `v0` | Initial velocity，主体轨迹初始速度 | m/s |
| `vf` | Final velocity，目标速度 | m/s |
| `a0` | Initial acceleration，主体轨迹初始加速度 | m/s² |
| `af` | Final acceleration，目标加速度 | m/s² |
| `_aMax` | 原始加速度上限 | m/s² |
| `_aMin` | 原始加速度下限 | m/s² |
| `_jMax` | 最大 Jerk 幅值 | m/s³ |
| `vd` | Velocity difference，速度变化量 | m/s |

`f` 是 final 的缩写，表示最终状态，所以 `vf` 是目标速度，`af` 是目标加速度。构造函数没有复杂计算，只提前保存了 `vd = vf - v0`。

| 初始速度 | 目标速度 | `vd` | 有符号速度变化 |
| ---: | ---: | ---: | --- |
| 0 | 2 | +2 | 增大 |
| 2 | 0 | -2 | 减小 |
| -2 | -1 | +1 | 增大，但速度绝对值减小 |
| -1 | -3 | -2 | 减小，但速度绝对值增大 |

注意，没有传入目标位置 `pf`。速度接口的终点是速度和加速度，而不是指定位置。后续 Profile 仍计算位置，但不检查最终位置是否等于某个目标位置。

构造完成后，调用方执行 `step1.get_profile(p, blocks[dof])`。这个函数主要负责组织候选，真正的时间计算由 `time_acc0()`、`time_none()` 和零 Jerk 特殊函数 `time_all_single_step()` 完成。先理解每种轨迹是怎么算出来的，再回到 `get_profile()` 研究如何选择。[S1][S2]

## 2. time_acc0()：达到最大加速度后保持一段时间

前篇已经建立了七阶段 Profile 的概念。三阶速度 Step1 不需要按照完整位置 S 型轨迹走完七个阶段，通常只使用前三个阶段。

![NONE 与 ACC0 的 Jerk、加速度及速度曲线](images/05-none-acc0.png)

上图两种轨迹使用相同的加速度和 Jerk 限制（2 m/s²、4 m/s³），但目标速度变化量分别为 0.5 和 2 m/s，初始速度及起终加速度均为零。速度变化量较小时，加速度不必保持在极限；变化量较大时，需要增加一个恒加速度平台。两者是**候选轨迹类型**，不是同一次运动的两个连续阶段。

| 阶段 | ACC0（图右） | NONE（图左） |
| --- | --- | --- |
| `t[0]` | Jerk 为 `jMax`，达到方向极限 `aMax` | Jerk 为 `jMax`，达到切换加速度 |
| `t[1]` | Jerk 为零，保持极限加速度 | 时间为零，无平台 |
| `t[2]` | Jerk 为 `-jMax`，恢复目标加速度 | Jerk 为 `-jMax`，恢复目标加速度 |
| `t[3]`～`t[6]` | 均为零 | 均为零 |

`ACC0` 表示存在第一加速度极限平台，`NONE` 表示没有有效的平台。临界情况下 NONE 的切换点也可能恰好触及极限，不能理解为绝对不允许达到极限。

### 2.1 time_acc0() 完整源码

`get_profile()` 在尝试带加速度平台的候选时调用 `time_acc0()`。[S2]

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

这里最重要的是三个时间公式。第一段和第三段的目标加速度已经确定，所以容易计算；真正需要推导的是中间平台 `t[1]`。

### 2.2 t[0] 和 t[2]：建立和退出加速度

以正向 Jerk 开始的候选为例，第一段从 `a0` 上升到 `aMax`。根据恒定 Jerk 下的加速度关系：

$$
a_{max}=a_0+j_{max}t_0
$$

移项得到：

$$
t_0=\frac{a_{max}-a_0}{j_{max}}
$$

第三段从 `aMax` 出发，Jerk 变为负值，到达目标加速度 `af`：

$$
a_f=a_{max}-j_{max}t_2
$$

因此：

$$
t_2=\frac{a_{max}-a_f}{j_{max}}
$$

这就是源码中 `t[0]` 和 `t[2]` 的来源。这里的 `aMax`、`jMax` 是当前候选方向的有符号参数，搜索负方向时会同时进行映射，公式仍然成立。

### 2.3 t[1]：最大加速度需要保持多久？

速度是加速度对时间的积分。第一段和第三段的持续时间已经确定，剩下的速度变化量由中间的恒加速度阶段完成。

![ACC0 三个阶段的加速度函数与积分区间](images/06-acc0-integral.png)

图为正向候选的符号示意。设每一段的局部时间为 $s$，从该阶段起点的零时刻开始计时。三个阶段的加速度函数分别为：

| 阶段 | 加速度函数 | 积分区间 |
| --- | --- | --- |
| `t[0]` | $a_0+j_{max}s$ | $0\le s\le t_0$ |
| `t[1]` | $a_{max}$ | $0\le s\le t_1$ |
| `t[2]` | $a_{max}-j_{max}s$ | $0\le s\le t_2$ |

将三个阶段的加速度分别积分，得到总速度变化量：

$$
v_d=\int_0^{t_0}(a_0+j_{max}s)\,ds+\int_0^{t_1}a_{max}\,ds+\int_0^{t_2}(a_{max}-j_{max}s)\,ds
$$

$$
v_d=a_0t_0+\frac{j_{max}t_0^2}{2}+a_{max}t_1+a_{max}t_2-\frac{j_{max}t_2^2}{2}
$$

将前面求出的 $t_0=(a_{max}-a_0)/j_{max}$ 和 $t_2=(a_{max}-a_f)/j_{max}$ 代入并化简：

$$
v_d=\frac{a_{max}^2-a_0^2}{2j_{max}}+a_{max}t_1+\frac{a_{max}^2-a_f^2}{2j_{max}}
$$

移项求解平台时间：

$$
\boxed{t_1=\frac{a_0^2+a_f^2}{2a_{max}j_{max}}-\frac{a_{max}}{j_{max}}+\frac{v_d}{a_{max}}}
$$

这正是 `time_acc0()` 中 `profile->t[1]` 的计算公式，而不是数值迭代的结果。推导要求当前方向的加速度极限和 Jerk 均非零。

计算结束后，`check_for_velocity()` 会校验三个阶段的时间和积分结果。如果 `t[1]` 为负，则不满足阶段时间非负的条件；如果平台时间小于 `DBL_EPSILON`（double 的机器精度），也不能作为有效的 ACC0 候选。[S4] 此时可以尝试没有恒加速度平台的 `time_none()`，重新求解切换加速度。

## 3. time_none()：没有恒加速度平台的时间求解

与 `time_acc0()` 相比，这里不再提前知道切换加速度是多少。`get_profile()` 调用 `time_none()` 计算无平台候选。[S2]

```cpp
void VelocityThirdOrderStep1::time_none(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const {
    double h1 = (a0*a0 + af*af)/2 + jMax*vd;
    if (h1 >= 0.0) {
        h1 = std::sqrt(h1);

        // Solution 1
        {
            profile->t[0] = -(a0 + h1)/jMax;
            profile->t[1] = 0;
            profile->t[2] = -(af + h1)/jMax;
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, aMax, aMin)) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // Solution 2
        {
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
        }
    }
}
```

重点有两个：`h1` 为什么要开平方，以及为什么有 Solution 1 和 Solution 2 两个候选。

### 3.1 h1 的数学来源

与 ACC0 不同，NONE 没有恒加速度平台，第一段结束时立即切换 Jerk。设切换加速度为 $a_m$，由于 `t[1] = 0`，它同时也是第三段的起始加速度。下图为正向 Jerk 开始的候选示意。

![NONE 两个 Jerk 阶段及待求解的切换加速度](images/06-none-integral.png)

根据恒定 Jerk 的加速度关系：

$$
a_m=a_0+j_{max}t_0,\qquad a_f=a_m-j_{max}t_2
$$

因此：

$$
t_0=\frac{a_m-a_0}{j_{max}},\qquad t_2=\frac{a_m-a_f}{j_{max}}
$$

对两个阶段的加速度直接积分，其中 $s$ 为各阶段从零开始的局部时间：

$$
v_d=\int_0^{t_0}(a_0+j_{max}s)\,ds+\int_0^{t_2}(a_m-j_{max}s)\,ds
$$

$$
v_d=a_0t_0+\frac{j_{max}t_0^2}{2}+a_mt_2-\frac{j_{max}t_2^2}{2}
$$

代入 $t_0$ 和 $t_2$，化简得到：

$$
v_d=\frac{2a_m^2-a_0^2-a_f^2}{2j_{max}}
$$

移项求切换加速度的平方：

$$
\boxed{a_m^2=\frac{a_0^2+a_f^2}{2}+j_{max}v_d}
$$

这正是源码 `double h1 = (a0*a0 + af*af)/2 + jMax*vd;` 的来源。

右侧是加速度的平方，必须非负。因此函数先判断 `h1 >= 0.0`，再执行 `h1 = std::sqrt(h1)`。开平方之后的 `h1` 才是切换加速度的幅值。

### 3.2 为什么需要两个 Solution？

平方方程存在正负两个根：

$$
a_m=\pm\sqrt{\frac{a_0^2+a_f^2}{2}+j_{max}v_d}
$$

将两个根分别代入阶段时间公式，就得到源码中的两个 Solution。

| 候选 | 切换加速度 | `t[0]` | `t[2]` |
| --- | --- | --- | --- |
| Solution 1 | `-h1` | `-(a0 + h1)/jMax` | `-(af + h1)/jMax` |
| Solution 2 | `+h1` | `(-a0 + h1)/jMax` | `(-af + h1)/jMax` |

两个 Solution 都使用 UDDU 的 Jerk 符号序列。改变的是切换加速度取哪个根，不是直接改变 Jerk 序列。阶段时间是否为正、切换加速度是否越界、最终运动状态是否正确，仍需通过校验。

当 `a0=af=0`、`vd>0` 且 `jMax>0` 时，负根会得到负时间，不能通过校验；正根对应的切换加速度为 $\sqrt{j_{max}v_d}$，两段时间均为 $\sqrt{v_d/j_{max}}$。切换加速度满足极限约束时，NONE 候选成立。

### 3.3 为什么负根也可能成立？

Ruckig 允许当前和目标加速度不为零，所以负根不能直接舍弃。考虑以下减速过程：

| 参数 | 数值 |
| --- | ---: |
| `v0` / `vf` | 4 / 1 m/s |
| `vd` | -3 m/s |
| `a0` / `af` | -2 / -2 m/s² |
| 加速度范围 | [-3, +3] m/s² |
| 本次候选的 `jMax` | +1 m/s³ |

$$
h_1=\sqrt{\frac{(-2)^2+(-2)^2}{2}+1\times(-3)}=1
$$

| 参数 | Solution 1 | Solution 2 |
| --- | ---: | ---: |
| 切换加速度 | -1 | +1 |
| `t[0]` | 1 s | 3 s |
| `t[1]` | 0 | 0 |
| `t[2]` | 1 s | 3 s |
| 总时间 | **2 s** | **6 s** |
| 最终速度 | 1 m/s | 1 m/s |
| 最终加速度 | -2 m/s² | -2 m/s² |

![相同目标下两根及反向候选的完整曲线](images/07-three-extrema.png)

蓝色曲线是负根解，橙色曲线是正根解，两者的加速度有符号面积都是 -3 m/s。负根过程中加速度始终为负；正根过程中加速度会过零，速度也会出现非单调变化。它们都能到达同一个目标状态，但所需时间不同。

图中的绿色曲线来自后续相反 Jerk 方向的求解，仅需约 1.292 s。这说明 2 s 虽然是当前方向的较快解，却未必是全局最短时间。后面还要根据这些候选解释为什么存在不可行时间区间。

### 3.4 ACC0 和 NONE 的临界条件

如果初始和目标加速度均为零，设需要完成的速度变化量幅值为 $D=|v_d|$，对应方向的加速度极限幅值为 $A>0$，最大 Jerk 幅值为 $J>0$。

NONE 的切换加速度幅值为 $\sqrt{JD}$。当它恰好达到 $A$ 时：

$$
\boxed{D_{crit}=\frac{A^2}{J}}
$$

于是可以得到常见速度平滑场景下的最短时间公式：

| 项目 | NONE：$D\le D_{crit}$ | ACC0：$D>D_{crit}$ |
| --- | --- | --- |
| 峰值加速度幅值 | $\sqrt{JD}$ | $A$ |
| `t[0]`、`t[2]` | $\sqrt{D/J}$ | $A/J$ |
| `t[1]` | 0 | $D/A-A/J$ |
| **最短时间** | $2\sqrt{D/J}$ | $D/A+A/J$ |

![速度变化量与加速度峰值、最短时间的关系](images/08-critical-time.png)

以 $A=2$ m/s²、$J=4$ m/s³ 为例，临界速度变化量为 1 m/s。低于临界值时，峰值加速度和最短时间均按平方根关系变化；超过临界值后，峰值固定，只能通过延长平台产生更多的速度变化。临界点处平台时间为零，两个最短时间公式均得到 1 s。

这些公式适用于起终加速度为零的典型工况，并不是 `get_profile()` 在实际源码中直接选择候选类型的条件。非零初始加速度同样会影响有效候选的方向与形状。

## 4. time_all_single_step()：最大 Jerk 为零的特殊情况

前面两个函数都需要非零 Jerk 来改变加速度。如果 `_jMax == 0.0`，`get_profile()` 会直接进入特殊路径，不再搜索 NONE 或 ACC0。[S2]

```cpp
bool VelocityThirdOrderStep1::time_all_single_step(Profile* profile, double aMax, double aMin, double) const {
    if (std::abs(af - a0) > DBL_EPSILON) {
        return false;
    }

    profile->t[0] = 0;
    profile->t[1] = 0;
    profile->t[2] = 0;
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (std::abs(a0) > DBL_EPSILON) {
        profile->t[3] = vd / a0;
        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, aMax, aMin)) {
            return true;
        }

    } else if (std::abs(vd) < DBL_EPSILON) {
        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, aMax, aMin)) {
            return true;
        }
    }

    return false;
}
```

**Jerk 为零，不等于加速度为零，而是表示加速度不能再变化。**

![零 Jerk 时正、负、零初始加速度对应的速度变化](images/04-zero-jerk.png)

加速度保持初始值，速度只能线性变化。因此，如果 `af` 与 `a0` 不一致，第一处判断就会拒绝轨迹。源码使用 `DBL_EPSILON`（double 的机器精度）作为绝对比较阈值。

当 `a0` 非零时，只需要求以当前加速度运动多久能够达到目标速度：

$$
v_f=v_0+a_0t
$$

$$
\boxed{t=\frac{v_f-v_0}{a_0}=\frac{v_d}{a_0}}
$$

例如当前速度 0.3 m/s、目标速度 0.8 m/s，当前和目标加速度均为 0.5 m/s²，则 `t[3] = (0.8-0.3)/0.5 = 1 s`，其他六个阶段时间为零。`t[3]` 在这个特殊分支中只是一个恒定加速度阶段，不一定表示匀速。

| 条件（忽略浮点容差） | 处理结果 |
| --- | --- |
| `af != a0` | 加速度不能改变，直接失败 |
| `a0 != 0` | 计算 `t[3] = vd / a0`，进入校验 |
| `a0 == 0` 且 `vd == 0` | 七段时间均为零，进入校验 |
| `a0 == 0` 且 `vd != 0` | 无法改变速度，失败 |
| 计算得到负时间或违反其他校验条件 | 拒绝候选 |

非零恒加速度情况下，能够满足目标速度的时长是唯一的。例如上述过程只能用 1 s 完成；如果延长到 2 s，速度就会增加到 1.3 m/s。因此，特殊分支成功时会直接记录最短时间，并在 `a0` 非零时将 `(t_min, +∞)` 标记为不可行区间。若 `a0=af=0` 且速度已经满足目标，则可以保持该速度。

## 5. get_profile()：如何选择候选轨迹？

三个时间计算函数已经明确。接下来回到构造函数后的真正求解入口，研究它何时调用哪一个候选，以及如何知道候选是否成功。[S2]

```cpp
bool VelocityThirdOrderStep1::get_profile(const Profile& input, Block& block) {
    // Zero-limits special case
    if (_jMax == 0.0) {
        auto& p = block.p_min;
        p.set_boundary(input);

        if (time_all_single_step(&p, _aMax, _aMin, _jMax)) {
            block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
            if (std::abs(a0) > DBL_EPSILON) {
                block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
            }
            return true;
        }
        return false;
    }

    const ProfileIter start = valid_profiles.begin();
    ProfileIter profile = start;
    profile->set_boundary(input);

    if (std::abs(af) < DBL_EPSILON) {
        // There is no blocked interval when af==0, so return after first found profile
        const double aMax = (vd >= 0) ? _aMax : _aMin;
        const double aMin = (vd >= 0) ? _aMin : _aMax;
        const double jMax = (vd >= 0) ? _jMax : -_jMax;

        time_none(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }

        time_none(profile, aMin, aMax, -jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, aMin, aMax, -jMax, true);

    } else {
        time_none(profile, _aMax, _aMin, _jMax, false);
        time_none(profile, _aMin, _aMax, -_jMax, false);
        time_acc0(profile, _aMax, _aMin, _jMax, false);
        time_acc0(profile, _aMin, _aMax, -_jMax, false);
    }

return_block:
    return Block::calculate_block(block, valid_profiles, std::distance(start, profile));
}
```

```mermaid
flowchart TD
    A["get_profile()"] --> B{"_jMax 等于 0？"}
    B -->|是| C["time_all_single_step()：直接填写 Block 或失败"]
    B -->|否| D{"目标加速度 af 近似为 0？"}
    D -->|是| E["优先方向 NONE / ACC0；失败再尝试反向；首个有效即停止"]
    D -->|否| F["正反方向 NONE / ACC0；收集有效候选"]
    E --> G["Block::calculate_block()"]
    F --> G
```

### 5.1 候选轨迹怎样保存？

`velocity.hpp` 中定义了候选数组：[S3]

```cpp
// Max 3 valid profiles + 1 for probing
std::array<Profile, 4> valid_profiles;
using ProfileIter = decltype(valid_profiles)::iterator;
```

正常情况下最多有三条有效极值候选，再预留一个试算槽位。`get_profile()` 开始时将 `start` 和 `profile` 都指向数组下标 0，并通过 `set_boundary(input)` 建立相同的初始、目标状态。

前面三个时间计算函数已经使用 `check_for_velocity()` 校验候选。对于正常候选，校验通过后调用 `add_profile()`：

```cpp
inline void add_profile(ProfileIter& profile) const {
    const auto prev_profile = profile;
    ++profile;
    profile->set_boundary(*prev_profile);
}
```

轨迹已经计算在当前槽位中，所以不需要再次拷贝整条轨迹。只需要移动迭代器，并为下一槽位复制边界状态。

| 操作 | `start` | `profile` | 已保存候选 |
| --- | ---: | ---: | --- |
| 初始化 | 0 | 0 | 无 |
| 第一条有效 | 0 | 1 | [0] |
| 第二条有效 | 0 | 2 | [0]、[1] |
| 第三条有效 | 0 | 3 | [0]、[1]、[2] |

校验失败时不移动 `profile`，下一次计算覆盖当前试算槽位。因此 `profile > start` 表示已经保存了有效候选，`std::distance(start, profile)` 就是有效候选数量。这和嵌入式 C 中的固定数组加计数器非常相似。

`return_after_found` 只影响 `time_none()` 是否在 Solution 1 成功后继续尝试 Solution 2；`time_acc0()` 的对应 `bool` 参数没有变量名，传入 true 或 false 均不改变其行为。

### 5.2 为什么要交换 aMax、aMin 和 jMax？

目标加速度接近零时，源码先根据速度变化量 `vd` 选择优先方向。

| `vd` | 局部 `aMax` | 局部 `aMin` | 局部 `jMax` |
| --- | --- | --- | --- |
| `vd >= 0` | `_aMax` | `_aMin` | `+_jMax` |
| `vd < 0` | `_aMin` | `_aMax` | `-_jMax` |

例如原始加速度上下限为 +2、-2 m/s²，最大 Jerk 幅值为 4 m/s³。当需要降低速度时，局部 `aMax=-2`、`aMin=+2`、`jMax=-4`。

局部 `aMax` 表示当前搜索方向的加速度极限，而不是数值上较大的加速度。这使同一套时间公式既可以用于正向候选，也可以用于反向候选；`check_for_velocity()` 再根据方向恢复实际的加速度上下限。[S4]

目标加速度近零时的搜索顺序为：

| 顺序 | 候选 | 搜索方向 |
| ---: | --- | --- |
| 1 | `time_none()` | 优先方向 |
| 2 | `time_acc0()` | 优先方向 |
| 3 | `time_none()` | 相反方向 |
| 4 | `time_acc0()` | 相反方向 |

每找到一条有效候选就结束搜索。为什么不能只尝试 `vd` 对应的方向？需要考虑当前加速度。

### 5.3 速度需要增大，为什么可能要先使用负 Jerk？

假设当前速度 1 m/s，目标速度 1.5 m/s，需要增加 0.5 m/s。但初始加速度已经达到 2 m/s²，目标加速度为零，Jerk 幅值最多为 2 m/s³，加速度范围为 [-3, +3] m/s²。

即使立即用最大负 Jerk 将加速度降为零，也要 1 s，这段时间的正加速度面积为 `2 × 1 / 2 = 1 m/s`，超过所需的 0.5 m/s。

因此必须先让加速度降为负值，再恢复到零，利用负面积抵消多余的速度增量。

![目标速度增大却需要先采用负 Jerk 的实际候选](images/09-reverse-hold.png)

正向 NONE 的切换加速度正根为 $\sqrt{3}$，小于初始加速度 2，无法通过正 Jerk 到达；其负根同样不成立，ACC0 也会产生负平台时间。反向 NONE 使用 `jMax=-2`，计算得到切换加速度 `am=-1`，于是：

$$
t_0=\frac{-1-2}{-2}=1.5\ \mathrm{s},\qquad t_2=\frac{-1-0}{-2}=0.5\ \mathrm{s}
$$

图中 1 s 时速度先增加到 2 m/s，随后开始减速，2 s 时达到目标 1.5 m/s、加速度为零。注意，这里允许速度过冲，因为速度接口没有指定位置终点和独立的全程速度上下限校验。实际底盘若不能接受过冲，需要结合接口与应用约束设计。

### 5.4 为什么 af=0 时找到第一条有效轨迹就停止？

源码注释：`There is no blocked interval when af==0, so return after first found profile`。

要理解这句话，必须区分两个问题：**为什么第一条有效极值轨迹就是最短解，以及为什么不需要寻找其他时间边界。**

先考虑通常的零目标加速度情况。若初始加速度也为零，NONE 和 ACC0 的临界关系已经在 3.4 节得到：速度变化量小，ACC0 的平台时间为负；变化量大，NONE 的峰值超过加速度极限。对同一个目标，只有满足条件的候选才能通过校验，临界退化情况除外。

如果初始加速度不为零，以最大 Jerk 幅值 $J$ 将加速度直接恢复为零，产生的有符号速度增量为：

$$
D_0=\frac{a_0|a_0|}{2J}
$$

| 目标速度变化量 | 最短候选的方向 |
| --- | --- |
| $v_d>D_0$ | 先使用正 Jerk，再恢复至零 |
| $v_d<D_0$ | 先使用负 Jerk，再恢复至零 |
| $v_d=D_0$ | 直接将当前加速度恢复至零 |

从物理上理解这个判断：最短时间内需要取得足够的加速度面积，因此应在需要的方向上尽可能利用 Jerk，必要时保持在加速度极限，最后预留足够时间恢复目标加速度。这正好对应 NONE 或 ACC0 及其镜像。

以 5.3 节的例子为例，固定总时长 $T$ 时，任何可行加速度都必须能够从 2 出发、在 $T$ 时恢复为 0，并满足 Jerk 幅值不超过 2 及加速度上下限。一般情况下，其逐点上下界可以表示为：

$$
a_+(t;T)=\min(a_{max},a_0+Jt,J(T-t))
$$

$$
a_-(t;T)=\max(a_{min},a_0-Jt,-J(T-t))
$$

![目标加速度为零时的加速度范围与可行速度增量](images/10-af-zero-envelope.png)

上图的上下边界分别给出允许的最大和最小加速度曲线；它们的积分给出指定时长内可以实现的最大、最小速度增量。下图中，目标增量 0.5 m/s 在 2 s 时才首次落入可行范围，正好对应反向 NONE 的最短解。

对于起点已处于允许范围、正负加速度极限均非零、有限非零 Jerk 和精确 `af=0` 的正常情况，最短时刻就是目标面积首次被上下界覆盖的时刻。上下界由极限 Jerk 与可能的加速度平台组成；固定方向下，`t[2] = am / jMax` 又限制了切换加速度的符号，两个根不会同时产生不同的有效解（零根重合除外）。因此只需要按方向、按 NONE/ACC0 的成立条件寻找有效极值候选，不需要将所有任意可行轨迹重新排序。源码用 `vd` 的符号预测优先方向，预测不成立时再尝试反方向。

接下来考虑为什么没有不可行区间：**一旦以零加速度达到目标速度，就可以保持 Jerk 为零，让加速度保持零、速度保持 `vf`。** 例如 2 s 到达目标后，图中的绿色保持段可以延长到 3 s 或更久，而最终速度和加速度不变。这个延长过程不是 Step1 原始轨迹的额外阶段，只用于说明可行性。

所以，提前返回不是因为“随便找到一条合法轨迹就是最短解”，而是因为候选生成结构给出了最短时间极值，而零最终加速度又使之后的时长连续可行。源码使用 `DBL_EPSILON` 近零比较；数学结论针对精确零的正常工况。位置接口有指定位置约束，不能直接套用保持目标速度来延长时间的结论。

### 5.5 如果目标加速度不为零呢？

如果 `af` 不为零，到达目标速度后继续保持最终加速度，就会使速度再次改变。想延长运动时间必须重新安排整个轨迹，某些时长甚至可能完全无法实现。

所以 `get_profile()` 的另一个分支不会找到一条候选就停止，而是依次尝试正向 NONE、反向 NONE、正向 ACC0、反向 ACC0，并让 `time_none()` 继续尝试两个数学根。

这些有效候选不是所有可能的合法轨迹，而是**极值候选（Extremal Profiles）**：它们对应最短时间或时间可行域的边界，后续需要利用它们建立不可行时间区间。[S2][S7]

## 6. 为什么会出现不可行时间区间？

回到 3.3 节的算例：`v0=4`、`vf=1`、`a0=af=-2`，加速度限制 ±3 m/s²，最大 Jerk 1 m/s³。已经得到两条正向候选，持续时间为 2 s 和 6 s。反向 NONE 使用 `jMax=-1`，负根为：

$$
a_m=-\sqrt{\frac{(-2)^2+(-2)^2}{2}+(-1)(-3)}=-\sqrt{7}
$$

$$
t_0=t_2=\sqrt{7}-2\approx0.6458\ \mathrm{s}
$$

反向正根和两方向的 ACC0 均不满足阶段时间要求。最终保存三个有效候选（曲线见 3.3 节）：

| 保存顺序 | 候选 | 总时间 (s) |
| ---: | --- | ---: |
| 0 | 正向 NONE，负根 | 2 |
| 1 | 正向 NONE，正根 | 6 |
| 2 | 反向 NONE，负根 | 1.2915 |

最短时间只有 1.2915 s。那么，恰好用 4 秒完成同一运动一定可行吗？答案是否定的。

![固定 4 秒时长的加速度可行域与完整时间区间](images/11-blocked-envelope.png)

图上半部分表示时长固定为 4 s 时允许的加速度范围。初始和目标加速度都为 -2 m/s²，Jerk 最多为 ±1 m/s³，因此即使第一段全程使用正 Jerk，第二段全程使用负 Jerk，加速度也只能在中间时刻达到零。两个负三角形面积各为 -2 m/s，能够实现的最大有符号速度增量为 -4 m/s。

然而需要的速度增量是 -3 m/s。即使使用允许的最大面积，最终速度也只能达到 0 m/s，而不是 1 m/s。所以 4 s 不可行。

同理，对固定时长 $T$，在上界尚未达到正加速度极限（$0\le T\le10$ s）时，最大的速度增量为：

$$
\Delta v_{max}(T)=-2T+\frac{T^2}{4}
$$

令其等于目标增量 -3，得到 $(T-2)(T-6)=0$，即 2 s 与 6 s 两个时间边界。下界在 $T\le2$ s 时为 $-2T-T^2/4$，之后因达到 -3 m/s² 极限而变为 $-3T+1$。它首次达到 -3 时，时长恰好为 $2(\sqrt{7}-2)$。

在同一时长下，上下界曲线的中间组合仍满足加速度、Jerk 和起终状态限制，因此两条积分界之间的速度增量可以实现。超过 10 s 后上界进入正加速度平台，积分上界继续增大。

图下半部分清楚地展示了结果：**[1.2915, 2] 和 [6, +∞) 可行，(2, 6) 不可行**，其中 1.2915 s 是近似值。2 s 和 6 s 两条轨迹并非无用的慢速解，而是不可行时间区间的两个边界。

这正是 `Block` 存在的原因。对于多个自由度的同步，除了知道最快能多长时间完成，还要知道指定时长是否可行。

## 7. Block：最短轨迹与时间区间

正常候选搜索结束后，`get_profile()` 统一返回 `Block::calculate_block(block, valid_profiles, std::distance(start, profile))`。[S2][S6]

在 `include/ruckig/block.hpp` 中，Block 主要保存以下结果：

| 成员 | 含义 |
| --- | --- |
| `p_min` | 最短时间轨迹 |
| `t_min` | 最短总时间，包含前后子轨迹 |
| `a` | 第一个不可行时间区间（可选） |
| `b` | 第二个不可行时间区间（可选） |

这里的 `a`、`b` 是 `std::optional<Interval>`，不是加速度。不存在对应区间时使用 `std::nullopt`。

### 7.1 Interval：为什么还保存一条 Profile？

`Block::Interval` 的定义如下：[S6]

```cpp
struct Interval {
    double left, right; // [s]
    Profile profile; // Profile corresponding to right (end) time

    explicit Interval(double left, double right): left(left), right(right) { }

    explicit Interval(const Profile& profile_left, const Profile& profile_right) {
        const double left_duration = profile_left.t_sum.back() + profile_left.brake.duration + profile_left.accel.duration;
        const double right_duration = profile_right.t_sum.back() + profile_right.brake.duration + profile_right.accel.duration;
        if (left_duration < right_duration) {
            left = left_duration;
            right = right_duration;
            profile = profile_right;
        } else {
            left = right_duration;
            right = left_duration;
            profile = profile_left;
        }
    };
};
```

第一个构造函数直接传入左右时间边界，例如零 Jerk 特殊情况使用 `Interval(t_min, +∞)`，此时没有实际的有限右边界轨迹。

第二个构造函数传入两条候选轨迹，计算各自总时间，并自动按照时间大小设置左右边界：

| 输入两条轨迹 | `left` | `right` | 保存的 `profile` |
| --- | ---: | ---: | --- |
| 第一条 3 s、第二条 2 s | 2 | 3 | 第一条 |
| 第一条 2 s、第二条 6 s | 2 | 6 | 第二条 |

构造函数始终保存较长时间对应的 Profile。当多自由度同步时间落在不可行区间内时，可以考虑延长到该区间右边界，并直接复用已求出的边界轨迹。左右边界本身不会被这个区间排除。

### 7.2 set_min_profile()：保存最短轨迹

`calculate_block()` 选择最短候选后会调用：[S6]

```cpp
void set_min_profile(const Profile& profile) {
    p_min = profile;
    t_min = p_min.t_sum.back() + p_min.brake.duration + p_min.accel.duration;
    a = std::nullopt;
    b = std::nullopt;
}
```

`p_min` 保存完整的最短轨迹；`t_min` 由主体时间 `t_sum.back()` 加上 1.1 节解释的 `brake.duration` 和 `accel.duration` 得到。然后清空旧区间 `a`、`b`，为本次求解结果做准备。

由于各候选共享同样的前后修正轨迹，正常情况下比较主体时间就等价于比较总时间。

### 7.3 为什么有效候选数量通常是 1、3、5？

一般非退化情况下，最短时间需要一条极值候选；每个有限不可行时间区间需要两条边界候选。因此有 `N = 1 + 2 × 不可行区间数量`。[S7]

![一个、三个、五个极值候选对应的时间可行性](images/12-block-count.png)

上图使用示意时长说明时间区间结构，其中三候选一行沿用第 6 节的实际公式算例。普通三阶速度 Step1 最多需要三条有效候选（`std::array<Profile,4>`，包括一个试算槽）；三阶位置 Step1 最多需要五条（`std::array<Profile,6>`）。`Block::calculate_block()` 是共用模板，所以同时支持这两类情况。[S3][S8]

### 7.4 calculate_block() 的所有候选数量分支

**先看完整的分支汇总表。**

| 有效数量 | 处理结果 |
| ---: | --- |
| 0 | 失败 |
| 1 | 直接保存最短轨迹 |
| 2 | 尝试数值鲁棒处理 |
| 3 | 一个不可行区间 |
| 4 | 尝试删除重复项，恢复为 3 |
| 5 | 两个不可行区间 |
| 其他偶数 | 失败 |
| 其他奇数 | 后续未匹配有效数量，最终失败 |

表中以候选数量在数组容量内为前提。通用 `Block` 的四、五候选分支并不表示速度 Step1 可以把额外的试算槽位当作常规有效候选使用。下面按 `calculate_block()` 的实际执行顺序分段阅读源码，避免先展示整段代码又逐段重复。[S6]

函数模板声明为：

```cpp
template<size_t N, bool numerical_robust = true>
static bool calculate_block(Block& block, std::array<Profile, N>& valid_profiles, size_t valid_profile_counter)
```

`N` 是数组容量，`valid_profile_counter` 是已经保存的有效候选数量。`numerical_robust` 是数值鲁棒性选项，默认开启，用于两候选异常数量时的处理。

### 7.5 候选为 1 或 2：直接保存与数值鲁棒性

`calculate_block()` 首先处理 1 和 2 条候选（以下为函数中的连续片段，略去函数开头的调试注释）：

```cpp
    if (valid_profile_counter == 1) {
        block.set_min_profile(valid_profiles[0]);
        return true;

    } else if (valid_profile_counter == 2) {
        if (std::abs(valid_profiles[0].t_sum.back() - valid_profiles[1].t_sum.back()) < 8 * std::numeric_limits<double>::epsilon()) {
            block.set_min_profile(valid_profiles[0]);
            return true;
        }

        if constexpr (numerical_robust) {
            const size_t idx_min = (valid_profiles[0].t_sum.back() < valid_profiles[1].t_sum.back()) ? 0 : 1;
            const size_t idx_else_1 = (idx_min + 1) % 2;

            block.set_min_profile(valid_profiles[idx_min]);
            block.a = Interval(valid_profiles[idx_min], valid_profiles[idx_else_1]);
            return true;
        }
```

只有一个有效候选时，直接保存为最短轨迹，不需要记录额外区间。两候选情况则先比较持续时间差：

- 如果两条轨迹时间差小于 8 倍 double 机器精度，按同一个时间边界处理，保存第一条轨迹。
- 如果时间明显不同，默认启用 `numerical_robust`，保存较短的一条作为最短轨迹，再将两条候选之间的开区间记录为 `block.a`。

例如两条候选时间分别为 1.2 s、2 s，默认兜底得到 `t_min=1.2`、`a=(1.2, 2)`，并保存 2 s 候选作为右边界 Profile。这是说明源码处理规则的示意，不意味着任意两条合法轨迹之间都不可行。

为什么正常理论是奇数，而这里要处理 2？由于解析方程、根号运算和临界阶段退化都可能受到浮点精度影响，理论上的边界候选可能重合或丢失。源码提供数值鲁棒兜底，避免某些异常数量直接导致求解失败。

`if constexpr (numerical_robust)` 是 C++17 的编译期条件判断。这个参数不是普通运行时变量；如果显式实例化 `calculate_block<4, false>`，时间不同的两候选兜底代码就不会参与该实例的执行，函数最终失败。时间近似相等的处理不受该选项控制。失败时不得使用部分写入的 Block。

### 7.6 候选为 4：为什么要删除重复候选？

继续阅读 `calculate_block()` 的四候选及其他偶数分支：

```cpp
    // Only happens due to numerical issues
    } else if (valid_profile_counter == 4) {
        // Find "identical" profiles
        if (std::abs(valid_profiles[0].t_sum.back() - valid_profiles[1].t_sum.back()) < 32 * std::numeric_limits<double>::epsilon() && valid_profiles[0].direction != valid_profiles[1].direction) {
            remove_profile<N>(valid_profiles, valid_profile_counter, 1);
        } else if (std::abs(valid_profiles[2].t_sum.back() - valid_profiles[3].t_sum.back()) < 256 * std::numeric_limits<double>::epsilon() && valid_profiles[2].direction != valid_profiles[3].direction) {
            remove_profile<N>(valid_profiles, valid_profile_counter, 3);
        } else if (std::abs(valid_profiles[0].t_sum.back() - valid_profiles[3].t_sum.back()) < 256 * std::numeric_limits<double>::epsilon() && valid_profiles[0].direction != valid_profiles[3].direction) {
            remove_profile<N>(valid_profiles, valid_profile_counter, 3);
        } else {
            return false;
        }

    } else if (valid_profile_counter % 2 == 0) {
        return false;
    }
```

这里不是任意删除一个候选，而是尝试找到由于数值退化产生的近似重复边界。

| 比较对象 | 时间差阈值 | 方向要求 | 删除对象 |
| --- | --- | --- | --- |
| [0]、[1] | `32 × epsilon` | 不同 | [1] |
| [2]、[3] | `256 × epsilon` | 不同 | [3] |
| [0]、[3] | `256 × epsilon` | 不同 | [3] |

为什么要求 `direction` 不同？当某个阶段时间退化为零时，正反方向的求解公式可能产生对应同一个时间边界的候选。源码利用时间接近且方向不同这一特征进行近似识别，并未逐元素比较整条轨迹。

32、256 倍机器精度以及特定下标组合是本实现的数值处理规则，源码中没有提供进一步推导。它不是通用的轨迹去重条件，也不受前面 `numerical_robust` 开关控制。

如果找到重复项，就调用 `remove_profile()`，把有效数量从 4 变为 3；如果三组都不符合条件，直接失败。

`remove_profile()` 的完整代码：[S6]

```cpp
template<size_t N>
inline static void remove_profile(std::array<Profile, N>& valid_profiles, size_t& valid_profile_counter, size_t index) {
    for (size_t i = index; i < valid_profile_counter - 1; ++i) {
        valid_profiles[i] = valid_profiles[i + 1];
    }
    valid_profile_counter -= 1;
}
```

假设删除下标 1：

| 操作 | [0] | [1] | [2] | [3] | 有效数量 |
| --- | --- | --- | --- | --- | ---: |
| 删除前 | P0 | P1 | P2 | P3 | 4 |
| 将后续元素向前移 | P0 | P2 | P3 | P3 | 4 |
| 减少有效数量 | P0 | P2 | P3 | 不再计入 | 3 |

这是固定数组的逻辑删除，没有动态内存释放，也没有改变 `std::array` 的容量。计数器通过引用传入，所以回到 `calculate_block()` 后能够继续走三候选的处理路径。

紧接着的 `valid_profile_counter % 2 == 0` 用于拒绝除 2 和 4 之外的其他偶数，尤其是 0：所有候选均失败时必须在查找最短轨迹之前退出。

### 7.7 候选为 3：最短轨迹加一个不可行区间

正常三候选情况以及四候选去重成功后的情况，都会继续执行 `calculate_block()` 中的最短候选查找和三候选分支：

```cpp
    // Find index of fastest profile
    const auto idx_min_it = std::min_element(valid_profiles.cbegin(), valid_profiles.cbegin() + valid_profile_counter, [](const Profile& a, const Profile& b) { return a.t_sum.back() < b.t_sum.back(); });
    const size_t idx_min = std::distance(valid_profiles.cbegin(), idx_min_it);

    block.set_min_profile(valid_profiles[idx_min]);

    if (valid_profile_counter == 3) {
        const size_t idx_else_1 = (idx_min + 1) % 3;
        const size_t idx_else_2 = (idx_min + 2) % 3;

        block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_2]);
        return true;
```

`std::min_element()` 在有效候选范围内找出主体时间最小的元素，`std::distance()` 得到最短轨迹下标 `idx_min`，然后保存最短 Profile。

仍以第 6 节的三候选例子说明：

| 数组下标 | 时长 | 用途 |
| ---: | ---: | --- |
| 0 | 2 s | 不可行区间左边界 |
| 1 | 6 s | 不可行区间右边界 |
| 2 | 约 1.2915 s | 最短轨迹 |

`idx_min=2`。剩余两个候选的下标分别为 `(2+1)%3=0`、`(2+2)%3=1`，所以得到 `block.a=(2,6)`，`block.a.profile` 保存 6 s 的候选，`block.b` 为空。

### 7.8 候选为 5：最短轨迹加两个不可行区间

继续阅读 `calculate_block()` 的五候选分支及函数结尾：

```cpp
    } else if (valid_profile_counter == 5) {
        const size_t idx_else_1 = (idx_min + 1) % 5;
        const size_t idx_else_2 = (idx_min + 2) % 5;
        const size_t idx_else_3 = (idx_min + 3) % 5;
        const size_t idx_else_4 = (idx_min + 4) % 5;

        if (valid_profiles[idx_else_1].direction == valid_profiles[idx_else_2].direction) {
            block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_2]);
            block.b = Interval(valid_profiles[idx_else_3], valid_profiles[idx_else_4]);
        } else {
            block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_4]);
            block.b = Interval(valid_profiles[idx_else_2], valid_profiles[idx_else_3]);
        }
        return true;
    }

    return false;
}
```

这一分支主要为三阶位置接口服务。首先通过取模运算从最短候选之后循环取得其余四个候选。例如 `idx_min=3`，则 `idx_else_1` 至 `idx_else_4` 分别为 4、0、1、2。接着按前两个剩余候选的方向关系决定配对。

| 判断 | 区间 `a` | 区间 `b` |
| --- | --- | --- |
| `direction` 相同 | (idx_else_1, idx_else_2) | (idx_else_3, idx_else_4) |
| `direction` 不同 | (idx_else_1, idx_else_4) | (idx_else_2, idx_else_3) |

这里并没有将候选按时间大小排序，而是依赖上游求解器生成候选的顺序及方向关系。`Interval` 仅保证每一对候选自身的左右边界按时间排列，不保证两个区间 `a`、`b` 的全局顺序。五候选配对的更深层理论需结合三阶位置 Step1 的候选生成过程理解，不能将这个规则直接套用于任意五条轨迹。

如果是其他未覆盖的奇数，代码会执行最短候选查找，但不匹配 3、5 两种情况，最后返回 `false`。

### 7.9 is_blocked() 与 get_profile(t)

建立 Block 后，就可以检查一个指定的同步时长能否实现。

```cpp
inline bool is_blocked(double t) const {
    return (t < t_min) || (a && a->left < t && t < a->right) || (b && b->left < t && t < b->right);
}
```

只要时长小于最短时间，或者处于任一个不可行区间内部，就返回 `true`。仍以上面的三候选例为例：

| 指定时长 | `is_blocked()` | 原因 |
| ---: | --- | --- |
| 1 s | true | 小于最短时间 |
| 1.5 s | false | 处于可行范围 |
| 2 s | false | 区间左边界可行 |
| 4 s | true | 处于 (2,6) 内部 |
| 6 s | false | 区间右边界可行 |
| 7 s | false | 大于区间右边界 |

注意，判断使用严格小于，两个有限区间的端点不会被该区间自身排除。

再看 `Block::get_profile(t)`：[S6]

```cpp
const Profile& get_profile(double t) const {
    if (b && t >= b->right) {
        return b->profile;
    }
    if (a && t >= a->right) {
        return a->profile;
    }
    return p_min;
}
```

这个函数返回 Block 中已有的极值候选，不重新计算轨迹。它先检查 `b` 的右边界，再检查 `a`，否则返回 `p_min`。例如 `Block::get_profile(7)` 在三候选算例中返回的是 6 s 的边界 Profile，而不是一条新的 7 s 轨迹。它也不会代替 `is_blocked()` 判断指定时间是否合法。

## 8. Step1 求解结果的使用

`get_profile()` 返回 `true` 后，`TargetCalculator::calculate()` 保存当前自由度的独立最短时间 `blocks[dof].t_min`。对于单自由度、无额外最小时长、无时间离散化要求的普通场景，直接使用 `blocks[0].p_min`；其他需要时间同步的情况，则根据各 Block 的最短时间和不可行区间确定同步时间，必要时进入 Step2 重新求解。失败时返回相应错误，而不是继续使用未成功的 Block。[S1]

对于移动底盘常见的速度控制，可以通过设置目标加速度为零、指定允许的加速度和 Jerk，使 Step1 自动求出最快的平滑速度过渡，而不是人为固定选择 ACC0 或 NONE。当要求线速度、角速度等多个规划量在同一指定时刻到达目标时，才涉及后续的时间同步问题。

## 资料来源

本文引用的源码遵循 Ruckig 的 MIT 许可证，详见随文提供的 [LICENSE-Ruckig.txt](LICENSE-Ruckig.txt)。所有曲线均由上述运动学公式和给定教学参数计算绘制，并非实机测量结果。

### [S1] TargetCalculator：调用入口及同步边界

- 定位：[include/ruckig/calculator_target.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator_target.hpp)，`TargetCalculator::calculate()`、`synchronize()`。
- 使用位置：第 1.1、7.9、8 节。
- 支撑内容：初始状态修正、速度边界设置、Step1 的实际调用参数、后置修正调用处于注释状态、独立最短时长及同步消费路径。

### [S2] 三阶速度 Step1 求解器

- 定位：[src/ruckig/velocity_third_step1.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/velocity_third_step1.cpp)，构造函数、`time_none()`、`time_acc0()`、`time_all_single_step()`、`get_profile()`。
- 使用位置：第 1.2～7 节。
- 支撑内容：各阶段时间公式、候选数学根、零 Jerk 特殊情况、目标加速度分支及方向搜索顺序。

### [S3] 速度求解器数据结构

- 定位：[include/ruckig/velocity.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/velocity.hpp)，`VelocityThirdOrderStep1`、`add_profile()`、`valid_profiles`。
- 使用位置：第 5.1、7.3 节。
- 支撑内容：固定数组容量、迭代器推进、候选边界复制及 Step1/Step2 职责区分。

### [S4] Profile 数据结构与三阶速度校验

- 定位：[include/ruckig/profile.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/profile.hpp)，`set_boundary()`、`set_boundary_for_velocity()`、`check_for_velocity()`。
- 使用位置：第 1.2、2～5 节。
- 支撑内容：七阶段数组、边界复制、Jerk 符号映射、加速度约束、终态检查及平台时间容差。

### [S5] 前置与后置子轨迹定义

- 定位：[include/ruckig/brake.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/brake.hpp)、[src/ruckig/brake.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/brake.cpp)，`BrakeProfile`、`get_velocity_brake_trajectory()`、`finalize()`。
- 使用位置：第 1.1、7.2 节。
- 支撑内容：初始加速度越界修正、两阶段子轨迹结构、修正时长与主体初始状态更新。

### [S6] Block 与时间不可行区间

- 定位：[include/ruckig/block.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/block.hpp)，`Interval`、`set_min_profile()`、`calculate_block()`、`remove_profile()`、`is_blocked()`、`get_profile()`。
- 使用位置：第 4、6、7 节。
- 支撑内容：最短候选、区间构造、所有候选数量处理分支、数值退化去重、同步时间查询与已存候选复用。

### [S7] Ruckig 算法论文

- 类型：算法论文，Lars Berscheid、Torsten Kröger，2021 年。
- 定位：[Jerk-limited Real-time Trajectory Generation with Arbitrary Target States](https://arxiv.org/abs/2105.04830)。
- 使用位置：第 5～7 节。
- 支撑内容：时间最优轨迹生成、极值候选、不可行时间区间及同步的整体算法背景。本文三阶速度公式、数值算例、区间推导以 [S2][S4][S6] 和运动学关系为直接依据，并非逐字转录论文。

### [S8] 三阶位置求解器的候选容量

- 定位：[include/ruckig/position.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/position.hpp)，`PositionThirdOrderStep1::valid_profiles`。
- 使用位置：第 7.3、7.8 节。
- 支撑内容：共用 `Block` 的五候选分支来源及速度、位置求解器正常候选容量差异。
