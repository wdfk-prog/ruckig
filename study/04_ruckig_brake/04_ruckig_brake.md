<meta name="referrer" content="no-referrer" />

# Ruckig 初始状态超限处理：BrakeProfile 制动与轨迹修正解析

> 摘要：结合移动机器人正向减速、过零换向及反向超限场景，解析 Ruckig BrakeProfile 的两阶段修正、速度极值预测、制动时间推导及主体轨迹初始状态更新。

[TOC]

## 1. 初始状态超限与前置修正轨迹

前两篇轨迹求解文章介绍了 Ruckig 在线轨迹生成库的三阶速度 Step1 和 Step2，分别求解最短时间和指定时间的速度轨迹。两者都需要以当前运动状态作为起点。但机器人进入限速区域、运动限制动态调整或重新规划轨迹时，当前速度和加速度可能已经超出新的允许范围。Ruckig 的 `BrakeProfile` 用于在主体轨迹之前生成一段前置修正轨迹，尽可能为后续规划建立合适的初始状态。

例如机器人当前加速度为 3 m/s²，最大允许加速度调整为 2 m/s²。如果直接将加速度从 3 改为 2，就会产生加速度突变，不符合有限 Jerk（加加速度）的限制。此时需要使用负 Jerk，使加速度连续下降至允许范围。

![加速度超限修正期间速度仍然增大](images/01-acceleration-only-brake.png)

图为运动学计算示例：初始速度 0.3 m/s、初始加速度 3 m/s²、加速度范围 ±2 m/s²、Jerk 幅值 4 m/s³。经过约 0.25 s 的修正，加速度下降到 2 m/s²，速度反而从 0.3 增加到 0.925 m/s。

**Brake 并不等同于停车或降低速度。** 它处理初始状态与运动限制之间的冲突，而不是直接规划到目标位置或目标速度的完整运动。初始状态已经超限时，修正期间仍可能超限；某些情况下，修正轨迹结束时速度也没有完全回到允许区间，但已经为后续主体轨迹保留了必要的运动余量。

### 1.1 调用入口与数据结构

在 Ruckig 的普通状态到状态规划路径中，`Ruckig::calculate()` 调用输入校验时将 `check_current_state_within_limits` 设置为 `false`、将 `check_target_state_within_limits` 设置为 `true`，因此初始状态越界并不必然导致直接拒绝。这不代表其他输入合法性要求可以忽略。[S5]

`TargetCalculator::calculate()` 为每个启用的自由度选择控制接口和运动阶数，使用当前状态及相应限制调用 brake 生成函数，然后设置 Profile 的初始和目标边界；接着执行积分，最后以修正后的状态进入 Step1。[S1]

```mermaid
flowchart TD
    A["TargetCalculator::calculate()"] --> B{"控制接口与限制阶数"}
    B -->|三阶位置| C["get_position_brake_trajectory()"]
    B -->|三阶速度| D["get_velocity_brake_trajectory()"]
    B -->|二阶| E["对应的二阶 brake 入口"]
    C --> F["设置 Profile 初始状态和目标状态"]
    D --> F
    E --> F
    F --> G["brake.finalize() 或 finalize_second_order()"]
    G --> H["更新主体轨迹 p[0]、v[0]、a[0]"]
    H --> I["对应 Step1 求解器"]
```

上图只展开本篇关注的三阶和二阶路径。未启用的自由度在外层直接跳过；位置接口根据最大 Jerk 和最大加速度是否有限选择求解阶数，其中两者均为无穷大时的一阶位置路径不执行这里的修正计算。

`include/ruckig/brake.hpp` 定义了 `BrakeProfile`，其中与修正轨迹直接相关的数据成员如下：[S3]

```cpp
double duration {0.0};

std::array<double, 2> t, j, a, v, p;
```

| 成员 | 含义 |
| --- | --- |
| `duration` | 修正轨迹总时长 |
| `t[0]`、`t[1]` | 两个修正阶段的持续时间 |
| `j[0]`、`j[1]` | 各阶段的 Jerk |
| `a[0]`、`a[1]` | 各阶段起始加速度 |
| `v[0]`、`v[1]` | 各阶段起始速度 |
| `p[0]`、`p[1]` | 各阶段起始位置 |

不同于主体轨迹的七阶段 Profile，三阶 brake 最多包含两个阶段：第一阶段使用恒定 Jerk 改变加速度，第二阶段按需保持恒定加速度。各阶段时间由 `brake.cpp` 计算，位置、速度和加速度数组由 `brake.hpp` 中的 `finalize()` 积分更新。只有第一阶段就足以完成修正时，`t[1]` 保持为零。[S2][S3]

### 1.2 运动方向、加速度方向与 brake 的边界

以移动机器人沿一条直线运动为例，将正速度 V+ 定义为向前运动，负速度 V− 定义为向后运动。速度符号表示运动方向，加速度符号表示有符号速度变化方向，不能简单地把负加速度理解为任何情况下的减速。

| 速度 | 加速度 | 运动状态 |
| --- | --- | --- |
| V+ | A+ | 正向加速 |
| V+ | A− | 正向减速 |
| V− | A+ | 反向减速 |
| V− | A− | 反向加速 |

当速度从正值经过零点变成负值，而加速度仍为负时，运动从正向减速转为反向加速。正常的减速、停车或过零换向由主体轨迹完成，并不意味着一定需要前置 brake。

例如当前速度为 +0.8 m/s、当前加速度为 0、速度限制为 ±1 m/s、加速度限制为 ±1 m/s²、Jerk 幅值为 1 m/s³。无论之后目标速度为 +0.3、0 还是 −0.5 m/s，前置修正的判断条件均相同，此时无需 brake。对于位置接口，完整主体轨迹还要满足目标位置约束；对于速度接口，则只要求达到目标速度和加速度。

## 2. 速度预测的两个辅助函数

`src/ruckig/brake.cpp` 中的 `v_at_t()` 和 `v_at_a_zero()` 分别用于预测指定时刻的速度与加速度归零时的速度极值。后续三阶位置修正的分支判断及时间求解均依赖这些关系。[S2]

```cpp
inline double v_at_t(double v0, double a0, double j, double t) {
    return v0 + t * (a0 + j * t / 2);
}

inline double v_at_a_zero(double v0, double a0, double j) {
    return v0 + (a0 * a0)/(2 * j);
}
```

`v_at_t()` 是恒定 Jerk 下的速度积分公式：

$$
a(t)=a_0+jt,\qquad v(t)=v_0+a_0t+\frac12jt^2
$$

`v_at_a_zero()` 中的参数 `j` 则需要注意符号。令该函数的参数为 $q$，实际施加的 Jerk 为 $-q$，则加速度恢复至零所需的时间为 $t_z=a_0/q$。当 $q\ne 0$ 且 $t_z\ge 0$ 时，速度极值为：

$$
\begin{aligned}
v(t_z)&=v_0+\int_0^{a_0/q}(a_0-q\tau)\,d\tau\\
&=v_0+\frac{a_0^2}{2q}
\end{aligned}
$$

因此，设原始最大 Jerk 幅值为 $J>0$：

| 初始加速度 | 实际恢复 Jerk | 对应调用 | 预测结果 |
| --- | --- | --- | --- |
| $a_0>0$ | $-J$ | `v_at_a_zero(v0, a0, jMax)` | $v_0+a_0^2/(2J)$，速度峰值 |
| $a_0<0$ | $+J$ | `v_at_a_zero(v0, a0, -jMax)` | $v_0-a_0^2/(2J)$，速度谷值 |

函数自身不检查归零时间是否非负。只有符合相应加速度方向时，返回值才表示真实的未来速度极值；其他方向下的计算值仍可能作为入口条件中的代数判断量。不能把任意参数组合都解释成可以执行的归零轨迹。

## 3. 三阶速度接口：get_velocity_brake_trajectory()

速度接口不限制运动过程的速度上、下界，所以三阶速度 brake 仅根据初始加速度和加速度限制决定是否修正。`TargetCalculator::calculate()` 在 `ControlInterface::Velocity` 且最大 Jerk 有限时调用下面的函数。[S1][S2]

```cpp
void BrakeProfile::get_velocity_brake_trajectory(double a0, double aMax, double aMin, double jMax) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;

    if (jMax == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (a0 > aMax) {
        j[0] = -jMax;
        t[0] = (a0 - aMax)/jMax + eps;

    } else if (a0 < aMin) {
        j[0] = jMax;
        t[0] = -(a0 - aMin)/jMax + eps;
    }
}
```

进入函数时先清空两阶段的持续时间与 Jerk。若 `jMax == 0`，有限 Jerk 的连续模型无法改变当前加速度，函数不生成修正阶段，而由后续求解逻辑处理零限制情况下的可行性。

对于非零 Jerk，使用 $a(t)=a_0+jt$ 直接求得两个方向的修正时间。忽略数值余量时：

$$
t_0=\begin{cases}
(a_0-a_{\max})/J, & a_0>a_{\max}\\
(a_{\min}-a_0)/J, & a_0<a_{\min}\\
0, & a_{\min}\le a_0\le a_{\max}
\end{cases}
$$

| 初始加速度 | `j[0]` | 修正结果 |
| --- | ---: | --- |
| `a0 > aMax` | `-jMax` | 将加速度降低至上限附近 |
| `a0 < aMin` | `+jMax` | 将加速度提高至下限附近 |
| 加速度处于限制内 | 0 | 无修正轨迹 |

![速度接口通过负 Jerk 修正初始正加速度](images/01-acceleration-only-brake.png)

当前速度可能仍然增加，这并不违反速度接口的 brake 职责。函数没有传入 `v0`、`vMax`、`vMin` 或目标速度 `vf`，第二阶段也始终为零。

源码中的 `eps` 是 `BrakeProfile` 定义的常量 `2.2e-14`。[S3] 在越界修正时间上加 `eps`，使修正后的加速度在数学上略微进入允许区间，减小浮点边界问题。它不是实际控制周期，也不是硬件安全裕量。后面的教学曲线采用忽略该极小余量的运动学模型。

## 4. 三阶位置接口：get_position_brake_trajectory()

位置接口除了目标位置外，还限制运动过程中允许的速度、加速度和 Jerk。即使当前速度尚未超限，如果当前加速度无法及时恢复到零，也可能出现不可避免的速度超限。因此，位置 brake 需要同时处理当前超限和预测超限。[S2]

`TargetCalculator::calculate()` 在 `ControlInterface::Position` 且最大 Jerk 有限时调用：

```cpp
void BrakeProfile::get_position_brake_trajectory(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;

    if (jMax == 0.0 || aMax == 0.0 || aMin == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (a0 > aMax) {
        acceleration_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if (a0 < aMin) {
        acceleration_brake(v0, a0, vMin, vMax, aMin, aMax, -jMax);

    } else if ((v0 > vMax && v_at_a_zero(v0, a0, -jMax) > vMin) || (a0 > 0 && v_at_a_zero(v0, a0, jMax) > vMax)) {
        velocity_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if ((v0 < vMin && v_at_a_zero(v0, a0, jMax) < vMax) || (a0 < 0 && v_at_a_zero(v0, a0, -jMax) < vMin)) {
        velocity_brake(v0, a0, vMin, vMax, aMin, aMax, -jMax);
    }
}
```

```mermaid
flowchart TD
    A["初始速度 v0、加速度 a0 和运动限制"] --> B{"Jerk 或任一加速度限制为零？"}
    B -->|是| Z["保持零时长，不生成 brake"]
    B -->|否| C{"加速度超限？"}
    C -->|是| D["acceleration_brake()"]
    C -->|否| E{"符合正向或反向速度修正条件？"}
    E -->|是| F["velocity_brake()"]
    E -->|否| Z
    D --> G["得到 t 和 j"]
    F --> G
```

先检查零限制，其次优先检查加速度越界，只有加速度位于允许区间内才进入速度超限判断。`acceleration_brake()` 内部还可能根据速度预测结果转入 `velocity_brake()`。

反方向通过交换限制、反转 Jerk 符号复用公式：

| 参数 | 正向修正调用 | 反向修正调用 |
| --- | --- | --- |
| 方向速度边界 `vMax` | 原始 `vMax` | 原始 `vMin` |
| 另一侧速度边界 `vMin` | 原始 `vMin` | 原始 `vMax` |
| 方向加速度边界 `aMax` | 原始 `aMax` | 原始 `aMin` |
| 另一侧加速度边界 `aMin` | 原始 `aMin` | 原始 `aMax` |
| 内部参数 `jMax` | $+J$ | $-J$ |
| 内部第一阶段 `j[0] = -jMax` | $-J$ | $+J$ |

初始速度和加速度本身没有取反。内部参数 `vMax`、`aMax` 的含义是当前修正方向对应的边界，而非在所有调用中都表示数值上更大的限制。以下公式推导统一以正向修正、$J>0$ 为例；反向使用源码中的交换参数方式处理。

### 4.1 当前速度尚未超限，但预测速度峰值越界

`get_position_brake_trajectory()` 中的正向速度修正条件之一为 `a0 > 0 && v_at_a_zero(v0, a0, jMax) > vMax`。

假设当前速度 1.8 m/s，允许速度范围 ±2 m/s，当前加速度 1 m/s²，允许加速度范围 ±1 m/s²，Jerk 幅值 2 m/s³。即使马上使用最大负 Jerk，加速度下降到零之前速度仍然增加。

![速度未超限时的预测峰值及修正轨迹](images/02-predicted-upper-overshoot.png)

速度峰值为：

$$
v_{\mathrm{peak}}=v_0+\frac{a_0^2}{2J}=2.05\ \mathrm{m/s}
$$

该峰值超过 2 m/s 的限制，因此函数进入 `velocity_brake()`。这条教学曲线先在约 0.276 s 达到速度上限，0.5 s 达到峰值，再在约 0.724 s 从超限区域回到上限附近。两个交点对应后面求解 `t_to_v_max` 时的一元二次方程的两个根。

这里的超限来自初始运动状态与有限 Jerk 的共同作用，不能通过立即把加速度置零来规避。brake 是连续状态修正，而不是能够保证初始状态不越界的硬限幅器。

### 4.2 速度在正方向超限，但需要使用正 Jerk 修正

另一个正向速度修正条件是：当前速度大于 `vMax`，同时 `v_at_a_zero(v0, a0, -jMax) > vMin`。

当初始加速度为负时，后一项判断即使立即施加最大正 Jerk、将负加速度恢复至零，预测速度谷值是否仍位于另一侧下限之上。如果已经无法避免反向速度超限，就不能仅依据当前 V+ 超限继续施加负 Jerk。

例如当前速度 +1.5 m/s、加速度 −3 m/s²，速度范围 ±1 m/s，加速度范围 ±4 m/s²，Jerk 幅值 1 m/s³。此时加速度尚未超限，但预测归零速度为 −3 m/s，低于速度下限。上限修正条件不成立，下限侧的 `a0 < 0 && v_at_a_zero(v0, a0, -jMax) < vMin` 成立，于是使用交换参数后的 `velocity_brake()`，实际施加正 Jerk。

![正向超速但初始负加速度过大导致修正方向反转](images/03-opposite-boundary-prediction.png)

图中橙线是按 brake 公式计算的修正过程：速度先过零，在 3 s、加速度为零时达到 −3 m/s，随后逐渐恢复，约 5 s 时回到 −1 m/s，加速度为 +2 m/s²。蓝色虚线表示之后以负 Jerk 将加速度恢复至零的预测过程，并非额外的 brake 阶段。

这说明修正方向不是由速度符号单独决定的。初始 V+ 超限时，算法也可能选择正 Jerk，甚至在 brake 内发生方向切换。反向速度超限的判断使用完全对称的思路。代码中的比较使用严格不等式，边界相等时不能直接按超限处理。[S2]

## 5. acceleration_brake()：加速度超限时兼顾速度限制

当 `get_position_brake_trajectory()` 检测到 `a0 > aMax` 或 `a0 < aMin` 时，调用 `acceleration_brake()`。该函数不只是把加速度拉回限制，而是先预测修正后的速度，再决定单独修正加速度、转入速度修正，还是增加恒加速度阶段。[S2]

```cpp
void BrakeProfile::acceleration_brake(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax) {
    j[0] = -jMax;

    const double t_to_a_max = (a0 - aMax) / jMax;
    const double t_to_a_zero = a0 / jMax;

    const double v_at_a_max = v_at_t(v0, a0, -jMax, t_to_a_max);
    const double v_at_a_zero = v_at_t(v0, a0, -jMax, t_to_a_zero);

    if ((v_at_a_zero > vMax && jMax > 0) || (v_at_a_zero < vMax && jMax < 0)) {
        velocity_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if ((v_at_a_max < vMin && jMax > 0) || (v_at_a_max > vMin && jMax < 0)) {
        const double t_to_v_min = -(v_at_a_max - vMin)/aMax;
        const double t_to_v_max = -aMax/(2*jMax) - (v_at_a_max - vMax)/aMax;

        t[0] = t_to_a_max + eps;
        t[1] = std::max(std::min(t_to_v_min, t_to_v_max - eps), 0.0);

    } else {
        t[0] = t_to_a_max + eps;
    }
}
```

### 5.1 预测两个关键时刻

以初始正加速度超限为例，$a_0>a_{\max}>0$，使用最大负 Jerk 时有：

$$
a(t)=a_0-Jt
$$

函数计算两个时刻：

$$
t_{\mathrm{to\_a\_max}}=\frac{a_0-a_{\max}}{J},\qquad
 t_{\mathrm{to\_a\_zero}}=\frac{a_0}{J}
$$

第一个时刻表示加速度刚恢复到允许上限；第二个时刻表示若继续使用负 Jerk，加速度降到零的位置。在这两个时刻之间，加速度仍为正，速度还在增加。

将两个时刻分别传给 `v_at_t()`，就得到 `v_at_a_max` 和 `v_at_a_zero`。对于正向修正，后者可以写成 $v_0+a_0^2/(2J)$，表示在最大负 Jerk 下能够达到的速度峰值。

### 5.2 预测速度峰值超限：转入 velocity_brake()

若 `v_at_a_zero > vMax`，仅将加速度恢复到 `aMax` 仍不足以解决速度问题，因此第一个条件分支调用 `velocity_brake()`。反向使用 `v_at_a_zero < vMax` 判断方向速度边界。[S2]

例如进入限速区域时，当前速度 +0.8 m/s、加速度 +2 m/s²，速度限制 ±2 m/s，加速度限制 ±1 m/s²，Jerk 幅值 1 m/s³。

![初始加速度越界且预测速度峰值越界的计算曲线](images/04-acceleration-brake-peak.png)

| 时刻 | 加速度 | 速度 | 物理含义 |
| --- | ---: | ---: | --- |
| 0 s | +2 | +0.8 | 初始加速度超限 |
| 1 s | +1 | +2.3 | 加速度进入限制，但速度仍在增加 |
| 2 s | 0 | +2.8 | 预测速度峰值超过上限 |
| 3 s | −1 | +2.3 | 达到反方向加速度下限 |
| 3.3 s | −1 | +2 | 保持负加速度，使速度回到上限 |

速度单位为 m/s，加速度单位为 m/s²。这里最终由 `velocity_brake()` 生成两个修正阶段：3 s 的负 Jerk 和 0.3 s 的恒定负加速度。虚线是以正 Jerk 恢复加速度的理论预测，具体主体轨迹仍由后续位置求解器确定。

这一分支解释了加速度超限为何不能总是只处理 `t_to_a_max`。两个内部函数的分工不是互斥的；加速度修正可能升级为速度修正。

### 5.3 加速度恢复后，速度仍低于另一侧下限

如果预测速度峰值没有超出上限，但 `v_at_a_max < vMin`，则进入第二个分支。典型工况是机器人正在高速倒车，正加速度已经很大，新的加速度限制降低后，仍需要一段时间才能使倒车速度恢复到允许范围。

![倒车速度超限时，先修正正加速度再保持正加速度](images/05-acceleration-brake-platform.png)

图中的理论参数为初始速度 −4 m/s、初始加速度 +2 m/s²、速度范围 ±1 m/s、加速度范围 ±1 m/s²、Jerk 幅值 1 m/s³。第一阶段持续 1 s，使加速度降至 +1 m/s²，速度升至 −2.5 m/s，仍低于速度下限。因此必须考虑第二阶段的恒正加速度。

**保持 `aMax` 直到速度达到下限。** 设第一阶段结束时速度为 $v_b$，第二阶段持续时间为 $s$。恒定加速度的速度关系为：

$$
v(s)=v_b+ a_{\max}s
$$

令 $v(s)=v_{\min}$，得到：

$$
\boxed{t_{\mathrm{to\_v\_min}}=\frac{v_{\min}-v_b}{a_{\max}}}
$$

其中 $v_b$ 对应源码的 `v_at_a_max`，从而得到 `acceleration_brake()` 内部的第一个时间公式：

```cpp
const double t_to_v_min = -(v_at_a_max - vMin)/aMax;
```

**保持时间还必须为未来加速度恢复预留速度余量。** 在第二阶段结束后，如果马上使用最大负 Jerk 将正加速度恢复至零，仍会增加一部分速度：

$$
\Delta v_r=\int_0^{a_{\max}/J}(a_{\max}-J\tau)\,d\tau
=\frac{a_{\max}^2}{2J}
$$

于是后续速度峰值为 $v_b+a_{\max}s+\Delta v_r$。令其等于上限，求得能够保持恒正加速度的最迟切换时间：

$$
\boxed{t_{\mathrm{to\_v\_max}}=\frac{v_{\max}-v_b}{a_{\max}}-\frac{a_{\max}}{2J}}
$$

这就是 `acceleration_brake()` 中的第二个时间公式：

```cpp
const double t_to_v_max = -aMax/(2*jMax) - (v_at_a_max - vMax)/aMax;
```

两个时间具有不同的约束意义：`t_to_v_min` 是消除当前反向超速所需的保持时间，`t_to_v_max` 是避免未来正向超速所允许的保持时间。`acceleration_brake()` 选择较短的时间，并将负时间截断为零：

```cpp
t[0] = t_to_a_max + eps;
t[1] = std::max(std::min(t_to_v_min, t_to_v_max - eps), 0.0);
```

上述示例的两个时间分别为 1.5 s 和 3 s，因此第二阶段持续约 1.5 s，结束时速度为 −1 m/s、加速度为 +1 m/s²。即使随后恢复加速度到零，速度也只会增加至 −0.5 m/s，不会超过上限。

如果仅将速度范围缩小为 ±0.2 m/s，其他参数保持不变，则两个时间分别变为 2.3 s 和 2.2 s。算法选择 2.2 s，brake 结束速度仍为 −0.3 m/s；再恢复加速度到零，预测速度达到 +0.2 m/s。这是修正轨迹可能在速度尚未回到限制内时提前结束的一个具体场景。

### 5.4 仅需修正加速度

当预测速度峰值不超过方向速度边界，且加速度恢复至方向限制时速度也没有超出另一侧边界，`acceleration_brake()` 进入最后一个分支，仅执行 `t[0] = t_to_a_max + eps`，保持 `t[1] = 0`。

例如第 3 节中的初始状态：速度 +0.3 m/s、加速度 +3 m/s²、加速度上限 +2 m/s²、Jerk 幅值 4 m/s³。若位置接口的速度范围为 ±2 m/s，预测速度峰值为 1.425 m/s，小于上限；到达加速度上限时速度为 0.925 m/s，位于速度区间内。因此位置接口也只需要 0.25 s 左右的第一阶段。

| 正向条件（按源码优先级判断） | 处理方式 |
| --- | --- |
| `v_at_a_zero > vMax` | 转入 `velocity_brake()`，同时处理速度问题 |
| 前一项不成立，且 `v_at_a_max < vMin` | 恢复加速度后，按两个速度时间边界保持恒加速度 |
| 以上条件均不成立 | 只将初始加速度修正到允许范围 |

## 6. velocity_brake()：速度修正与防止制动过度

`velocity_brake()` 既可能由 `get_position_brake_trajectory()` 的速度判断直接调用，也可能由 `acceleration_brake()` 转入。该函数要在尽量消除当前速度超限的同时，为后续恢复加速度预留速度变化空间，并限制加速度不继续越过反方向极限。[S2]

```cpp
void BrakeProfile::velocity_brake(double v0, double a0, double vMax, double vMin, double, double aMin, double jMax) {
    j[0] = -jMax;
    const double t_to_a_min = (a0 - aMin)/jMax;
    const double t_to_v_max = a0/jMax + std::sqrt(a0*a0 + 2 * jMax * (v0 - vMax)) / std::abs(jMax);
    const double t_to_v_min = a0/jMax + std::sqrt(a0*a0 / 2 + jMax * (v0 - vMin)) / std::abs(jMax);
    const double t_min_to_v_max = std::min(t_to_v_max, t_to_v_min);

    if (t_to_a_min < t_min_to_v_max) {
        const double v_at_a_min = v_at_t(v0, a0, -jMax, t_to_a_min);
        const double t_to_v_max_with_constant = -(v_at_a_min - vMax)/aMin;
        const double t_to_v_min_with_constant = aMin/(2*jMax) - (v_at_a_min - vMin)/aMin;

        t[0] = std::max(t_to_a_min - eps, 0.0);
        t[1] = std::max(std::min(t_to_v_max_with_constant, t_to_v_min_with_constant), 0.0);

    } else {
        t[0] = std::max(t_min_to_v_max - eps, 0.0);
    }
}
```

正向修正情况下，第一阶段持续施加 $-J$。到达 $a_{\min}<0$ 之前，加速度可以继续降低；到达后则只能保持恒定负加速度或交给后续轨迹处理。因此函数首先计算三个候选时间：到达加速度下限、当前速度恢复到上限、以及未来速度不会越过下限的最迟切换时间。

### 6.1 t_to_a_min：到达反方向加速度极限的时间

根据 $a(t)=a_0-Jt$，令 $a(t)=a_{\min}$：

$$
\boxed{t_{\mathrm{to\_a\_min}}=\frac{a_0-a_{\min}}{J}}
$$

该时间是第一阶段在加速度约束下的持续时间上限，对应 `velocity_brake()` 中的 `t_to_a_min`。

### 6.2 t_to_v_max：速度下降至上限的时间

恒负 Jerk 下的速度为：

$$
v(t)=v_0+a_0t-\frac12Jt^2
$$

令 $v(t)=v_{\max}$，得到：

$$
Jt^2-2a_0t+2(v_{\max}-v_0)=0
$$

该方程的两个根为：

$$
t=\frac{a_0\pm\sqrt{a_0^2+2J(v_0-v_{\max})}}{J}
$$

![同一速度上限可能对应上升与下降两个交点](images/02-predicted-upper-overshoot.png)

当初始加速度为正时，速度可能先增加、越过上限、达到峰值，然后下降至上限。图中的两次交点分别位于加速度为正和为负的阶段。修正需要的是下降阶段重新回到允许区间的时刻，因此正向求解取较晚的根：

$$
\boxed{t_{\mathrm{to\_v\_max}}=\frac{a_0}{J}+\frac{\sqrt{a_0^2+2J(v_0-v_{\max})}}{J}}
$$

源码用 `a0/jMax + sqrt(...)/abs(jMax)` 表达两个方向统一的较晚根。进入反向修正时，`jMax` 为负，速度边界已经交换；根号后的分母仍使用其绝对值，保持根号项非负。

### 6.3 t_to_v_min：为后续加速度恢复预留速度余量

`velocity_brake()` 计算的 `t_to_v_min` 不是当前速度降到 `vMin` 的时间。它表示继续使用负 Jerk 的最迟切换时刻：如果再继续降低加速度，即使立即使用最大正 Jerk 将加速度恢复到零，也可能不可避免地出现反向速度超限。

假设机器人初始速度 +5 m/s、初始加速度 0，新的速度范围为 ±1 m/s，加速度范围 ±5 m/s²，最大 Jerk 幅值 2 m/s³。该教学工况的重点是比较两种不同的切换时机。

![提前结束负 Jerk 与延迟切换的速度下限对比](images/07-release-limit.png)

如果持续施加负 Jerk，直到速度降到 +1 m/s，再尝试将加速度恢复到零，运动过程如下：2 s 时速度达到 +1 m/s，但加速度已达到 −4 m/s²；以最大正 Jerk 恢复加速度还需要 2 s，其间速度继续下降，最终达到 −3 m/s，造成反向超速。

**因此需要将制动后的恢复过程也纳入预测。** 设持续施加负 Jerk 的时间为 $t$，此时的加速度及速度为：

$$
a_b=a_0-Jt,\qquad v_b=v_0+a_0t-\frac12Jt^2
$$

当 $a_b\le 0$ 时，再施加正 Jerk 将加速度恢复为零，恢复时间为 $t_r=-a_b/J$。这段恢复过程产生的速度变化为：

$$
\begin{aligned}
\Delta v_r&=\int_0^{-a_b/J}(a_b+J\tau)\,d\tau\\
&=-\frac{a_b^2}{2J}
\end{aligned}
$$

最终预测速度为 $v_b-a_b^2/(2J)$。为了避免反向超速，取速度下限临界条件：

$$
v_{\min}=v_0+a_0t-\frac12Jt^2-\frac{(a_0-Jt)^2}{2J}
$$

展开并配方：

$$
J\left(t-\frac{a_0}{J}\right)^2=v_0-v_{\min}+\frac{a_0^2}{2J}
$$

选择加速度已降至零以下的分支，得到：

$$
\boxed{t_{\mathrm{to\_v\_min}}=\frac{a_0}{J}+\frac{\sqrt{a_0^2/2+J(v_0-v_{\min})}}{J}}
$$

这就是源码中根号内部出现 `a0*a0 / 2 + jMax * (v0 - vMin)` 的原因。反方向仍使用交换后的参数与 `std::abs(jMax)`。

两个速度相关的时间含义如下：

| 变量 | 计算对象 | 约束含义 |
| --- | --- | --- |
| `t_to_v_max` | 当前负 Jerk 阶段的速度 | 消除当前速度上限超限所需的时间 |
| `t_to_v_min` | 负 Jerk 后再恢复加速度时的预测速度谷值 | 为避免另一侧速度超限，允许继续降低加速度的最迟时间 |

因此 `velocity_brake()` 取 `t_min_to_v_max = std::min(t_to_v_max, t_to_v_min)`。对于上图工况，`t_to_v_max = 2 s`，`t_to_v_min = √3 s ≈ 1.732 s`，而到达加速度下限需要 2.5 s。算法只生成第一阶段，在约 1.732 s 提前结束负 Jerk，此时速度 +2 m/s、加速度约 −3.464 m/s²。如果随后以正 Jerk 恢复加速度至零，速度最终到达 −1 m/s，而不是 −3 m/s。

图中的蓝色虚线仅说明后续恢复预测；红色点划线是假设继续制动至速度上限才恢复的对照轨迹。**源码不会把这个预测恢复阶段追加为 brake 的第三阶段。** 后续由位置轨迹求解器以修正后的状态继续规划。

### 6.4 先达到 aMin 时增加恒加速度阶段

若 `t_to_a_min < t_min_to_v_max`，表示继续使用负 Jerk 将先触及加速度下限，不能一直降低加速度至速度时间边界。此时 `velocity_brake()` 预测到达 $a_{\min}$ 时的速度 $v_b$（`v_at_a_min`），然后计算允许保持恒定负加速度的时间。

恒定加速度阶段的速度关系为：

$$
v(s)=v_b+a_{\min}s
$$

令当前速度达到上限，得到：

$$
\boxed{t_{\mathrm{to\_v\_max\_with\_constant}}=\frac{v_{\max}-v_b}{a_{\min}}}
$$

对应 `velocity_brake()` 中的 `t_to_v_max_with_constant`。

另一方面，保持负加速度后再恢复加速度为零，仍会损失 $a_{\min}^2/(2J)$ 的速度。因此限制未来速度谷值的临界方程为：

$$
v_{\min}=v_b+a_{\min}s-\frac{a_{\min}^2}{2J}
$$

求得：

$$
\boxed{t_{\mathrm{to\_v\_min\_with\_constant}}=\frac{v_{\min}-v_b}{a_{\min}}+\frac{a_{\min}}{2J}}
$$

这就是 `velocity_brake()` 中的 `t_to_v_min_with_constant`。与 `acceleration_brake()` 的恒正加速度分支一样，一个时间表示达到当前速度边界所需的时长，另一个表示避免另一侧速度超限的最迟切换时长，只是速度变化方向相反。

最终分支内设置 `t[0] = std::max(t_to_a_min - eps, 0.0)`，并对两个恒加速度时间取最小值、截断至非负，作为 `t[1]`。若不先达到加速度下限，则最后的 `else` 只设置 `t[0] = std::max(t_min_to_v_max - eps, 0.0)`，第二阶段保持为零。[S2]

若速度范围很窄而加速度恢复需要较大的速度余量，恒加速度阶段也可能提前结束。例如 $v_0=5$ m/s、$a_0=0$、速度范围 ±0.2 m/s、加速度范围 ±2 m/s²、$J=2$ m/s³：第一阶段持续 1 s，到达 −2 m/s²、速度 4 m/s；两个恒加速度候选时间分别为 1.9 s 和 1.6 s，选择后者时 brake 结束速度为 +0.8 m/s，恢复加速度后的预测速度为 −0.2 m/s。

### 6.5 相同 brake 后继续前进或过零倒车

以机器人进入限速区为例：初始位置取 0，初始速度 +2 m/s、初始加速度 0，新的速度范围为 ±1 m/s，加速度范围 ±1 m/s²，Jerk 幅值为 1 m/s³。

该工况进入 `velocity_brake()` 的两阶段分支。第一阶段使用负 Jerk 持续 1 s，速度由 +2 降到 +1.5 m/s，加速度从 0 降到 −1 m/s²；第二阶段保持 −1 m/s² 持续 0.5 s，使速度下降至 +1 m/s。主体轨迹的起点为：时间 1.5 s、位置约 2.4583 m、速度 +1 m/s、加速度 −1 m/s²。

![同一初始修正轨迹后，继续正向运动与过零反向运动的对比](images/06-forward-or-reverse.png)

两种后续任务采用相同初始状态和运动限制，仅改变目标状态。为了符合位置接口的约束，图中根据两条选定的可行主体轨迹积分确定各自的目标位置，而非只指定目标速度。

| 运动任务 | 主体轨迹（阶段持续时间，Jerk） | 目标位置 | 目标速度 | 目标加速度 |
| --- | --- | ---: | ---: | ---: |
| V+ → V+：减速后继续前进 | 1 s，+1 m/s³ | 3.125 m | +0.5 m/s | 0 m/s² |
| V+ → V−：减速并过零换向 | 1 s，0；1 s，+1 m/s³ | 2.625 m | −0.5 m/s | 0 m/s² |

两条曲线是满足给定运动学条件的教学构造，不代表完整位置求解器实际选择的最短轨迹。橙色区域内的 brake 一致；蓝色实线与绿色虚线表示两个不同目标下的主体轨迹。换向工况中，位置先增大，在速度降至零时达到最大值，然后随负速度而减小。

相同 brake 的原因直接来自入口参数：`get_position_brake_trajectory()` 只接收初始速度、初始加速度和运动限制，没有传入 `pf`、`vf` 或 `af`。位置目标或速度目标改变时，只要初始状态和限制相同，前置修正就相同；后面的主体轨迹才负责区分正向减速、停车、反向运动以及目标位置。

此外，在第 3 节的三阶速度接口中，即使上述初始速度为 +2 m/s，也不会因为位置接口的速度上限为 +1 m/s 而触发相同的速度修正。速度接口本身不使用该速度上限，只根据加速度是否越界决定 brake。[S1][S2]

### 6.6 三个候选时间与两个阶段

`velocity_brake()` 的主要变量可以按约束来源归纳：

| 变量 | 含义 |
| --- | --- |
| `t_to_a_min` | 继续改变加速度直至到达另一侧加速度极限的时间 |
| `t_to_v_max` | 当前速度恢复到方向速度边界的时间 |
| `t_to_v_min` | 为后续加速度恢复预留速度余量的最迟切换时间 |
| `t_min_to_v_max` | 两个速度相关时间中的较小值 |
| `v_at_a_min` | 到达另一侧加速度极限时的速度 |
| `t_to_v_max_with_constant` | 恒加速度下达到当前速度边界所需的时间 |
| `t_to_v_min_with_constant` | 恒加速度下考虑后续恢复时的最迟切换时间 |

只要记住三个约束来源，就能恢复两阶段的求解逻辑：还能继续改变加速度多久、何时消除当前速度超限、何时必须停止进一步制动以避免另一侧速度超限。正反方向通过同一套公式计算。加速度越界回归使用 `+eps`，而接近反向加速度极限或速度切换边界时通常使用 `-eps`，目的是留出极小的浮点余量；`std::max(..., 0.0)` 则用于截断负时长。这些操作并不替代运动可行性校验。

## 7. 二阶接口的修正轨迹

当最大 Jerk 设置为无穷大而加速度限制有限时，位置接口采用二阶模型，不再约束加速度的变化速度。因此在前置修正时可以直接选择恒定加速度，无需先通过 Jerk 将加速度连续调整至某个限制。[S1][S2]

`TargetCalculator::calculate()` 对二阶位置接口调用：

```cpp
void BrakeProfile::get_second_order_position_brake_trajectory(double v0, double vMax, double vMin, double aMax, double aMin) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;
    a[0] = 0.0;
    a[1] = 0.0;

    if (aMax == 0.0 || aMin == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (v0 > vMax) {
        a[0] = aMin;
        t[0] = (vMax - v0)/aMin + eps;

    } else if (v0 < vMin) {
        a[0] = aMax;
        t[0] = (vMin - v0)/aMax + eps;
    }
}
```

| 初始速度 | 使用的恒加速度 | 修正目的 |
| --- | --- | --- |
| `v0 > vMax` | `aMin` | 降低速度至上限附近 |
| `v0 < vMin` | `aMax` | 提高速度至下限附近 |
| 速度已在范围内 | 无 | 不需要修正 |
| `aMax == 0` 或 `aMin == 0` | 无 | 跳过 brake，由后续求解判断可行性 |

两个修正时间直接由 $v(t)=v_0+at$ 求出，只使用第一阶段。二阶模型不要求加速度连续，因此与三阶位置接口的速度极值预测及未来 Jerk 恢复问题不同。

当速度接口的最大 Jerk 为无穷大时，调用 `get_second_order_velocity_brake_trajectory()`：

```cpp
void BrakeProfile::get_second_order_velocity_brake_trajectory() {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;
}
```

这个函数不生成修正轨迹。速度接口没有过程速度范围约束，而二阶模型可以直接改变加速度，所以无需在主体速度轨迹之前安排有限 Jerk 的加速度修正。后续二阶求解器仍需满足相应的加速度和目标速度要求。

## 8. finalize()：更新主体轨迹的初始状态

前面的生成函数只确定了修正阶段持续时间和控制量。返回 `TargetCalculator::calculate()` 后，调用方先通过 `set_boundary()` 或 `set_boundary_for_velocity()` 设置初始和目标状态。随后对于三阶接口执行 `p.brake.finalize(p.p[0], p.v[0], p.a[0])`，将前置修正轨迹实际积分得到的终态写回主体 Profile。[S1]

`BrakeProfile::finalize()` 位于 `include/ruckig/brake.hpp`：[S3]

```cpp
void finalize(double& ps, double& vs, double& as) {
    if (t[0] <= 0.0 && t[1] <= 0.0) {
        duration = 0.0;
        return;
    }

    duration = t[0];
    p[0] = ps;
    v[0] = vs;
    a[0] = as;
    std::tie(ps, vs, as) = integrate(t[0], ps, vs, as, j[0]);

    if (t[1] > 0.0) {
        duration += t[1];
        p[1] = ps;
        v[1] = vs;
        a[1] = as;
        std::tie(ps, vs, as) = integrate(t[1], ps, vs, as, j[1]);
    }
}
```

`ps`、`vs`、`as` 是主体 Profile 初始位置、速度、加速度的引用。每次 `integrate()` 根据当前状态、恒定 Jerk 和阶段时间返回积分后的三项结果；`std::tie()` 将结果写回这三个引用。因此 `BrakeProfile` 内的数组保存每个修正阶段的起始状态，而主体 Profile 的 `p[0]`、`v[0]`、`a[0]` 在函数返回后成为 brake 结束状态。[S3][S4]

如果两个阶段的时长都不大于零，则将 `duration` 设置为零并返回，不修改主体初始状态。如果存在第二阶段，就在第一阶段终点继续积分，并累计其时长。第二阶段的 Jerk 已在前面的入口函数中初始化为零，故其速度和位置积分对应恒加速度运动。

二阶路径调用 `BrakeProfile::finalize_second_order()`：[S3]

```cpp
void finalize_second_order(double& ps, double& vs, double& as) {
    if (t[0] <= 0.0) {
        duration = 0.0;
        return;
    }

    duration = t[0];
    p[0] = ps;
    v[0] = vs;
    std::tie(ps, vs, as) = integrate(t[0], ps, vs, a[0], 0.0);
}
```

不同之处在于，二阶积分直接使用 `get_second_order_position_brake_trajectory()` 选定的恒加速度 `a[0]`，而不是主体原有加速度，并将 Jerk 设为零。没有修正轨迹时，函数直接返回，不改变引用对应的状态。

通过上述积分，brake 与主体轨迹完成衔接。`TargetCalculator::calculate()` 随后构造对应阶数的 Step1 求解器，初始状态取自更新后的 `p.p[0]`、`p.v[0]`、`p.a[0]`；目标状态仍然是原来设置的目标。若后续求解失败，调用方根据零限制情况及错误类型返回相应结果，而不是将 brake 的生成视为整条轨迹求解成功。[S1]

Step1 中 `Block::set_min_profile()` 保存的最短时间包含前置修正时长、主体轨迹时长以及预留的 `accel` 子轨迹时长：[S6]

$$
T=T_{\mathrm{brake}}+T_{\mathrm{profile}}+T_{\mathrm{accel}}
$$

这里分析的普通状态到状态路径中，后置 `accel` 生成与积分代码处于注释状态。后续主体轨迹求解仍以实际运动状态、目标位置和运动限制为约束，而非把原始越界状态直接截断为合法数值。

## 资料来源

### [S1] TargetCalculator：前置修正、主体轨迹初始化及调用关系

- 定位：[include/ruckig/calculator_target.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator_target.hpp)，`TargetCalculator::calculate()`。
- 使用位置：第 1、3、4、6.5、7、8 节。
- 支撑内容：控制接口与阶数选择、制动函数调用、Profile 边界设置、初始状态更新及 Step1 入口和错误处理。

### [S2] BrakeProfile 的修正时间求解实现

- 定位：[src/ruckig/brake.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/brake.cpp)，`v_at_t()`、`v_at_a_zero()`、`get_position_brake_trajectory()`、`get_velocity_brake_trajectory()`、`acceleration_brake()`、`velocity_brake()`、两个二阶修正入口。
- 使用位置：第 1～7 节。
- 支撑内容：速度极值预测、初始状态超限判断、方向参数交换、单阶段及两阶段修正公式、保持时间约束和数值余量。

### [S3] BrakeProfile 数据结构与积分入口

- 定位：[include/ruckig/brake.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/brake.hpp)，`BrakeProfile`、`finalize()`、`finalize_second_order()`。
- 使用位置：第 1、3、8 节。
- 支撑内容：两阶段数组、`eps`、积分结果写回、时长累计及空修正轨迹处理。

### [S4] 恒定 Jerk 运动学积分

- 定位：[include/ruckig/utils.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/utils.hpp)，`integrate()`。
- 使用位置：第 2～8 节。
- 支撑内容：位置、速度及加速度的分段积分关系，教学曲线的运动学计算依据。

### [S5] Ruckig 计算入口的输入校验

- 定位：[include/ruckig/ruckig.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/ruckig.hpp)，`validate_input()`、`calculate()`。
- 使用位置：第 1 节。
- 支撑内容：正常计算路径允许初始状态超出限制时尝试轨迹规划，同时保留目标状态及其他输入合法性检查。

### [S6] Block 中的总时长计算

- 定位：[include/ruckig/block.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/block.hpp)，`Block::set_min_profile()`。
- 使用位置：第 8 节。
- 支撑内容：前置修正、主体轨迹和后置子轨迹时长的合计关系。
