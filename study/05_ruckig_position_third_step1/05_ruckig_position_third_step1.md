<meta name="referrer" content="no-referrer" />

# Ruckig 三阶位置轨迹：Step1 最短时间求解

> 摘要：解析 Ruckig 三阶位置 Step1 的全部候选函数，从七阶段运动学积分推导匀速时间、中间速度和阶段时间方程，结合曲线解释四次求根、Newton 修正、数值退化候选及 Block 构建流程。

[TOC]

Ruckig 是在线轨迹生成（Online Trajectory Generation，OTG）库，用于在速度、加速度和 Jerk（加加速度，即加速度对时间的导数）限制下，从当前运动状态生成满足目标状态的轨迹。三阶位置接口同时约束目标位置、速度和加速度，相比只指定目标速度的速度接口，多了一个位移积分条件。Step1 负责寻找各自由度的最短时间轨迹和不可行时间区间；Step2 才在指定同步时间下重新求解。本篇聚焦 `PositionThirdOrderStep1`，适用于需要理解机器人底盘、伺服轴等运动控制中的限 Jerk 轨迹规划实现。[S1][S2][S3]

## 1. 真实入口与七阶段运动学模型

### 1.1 Position Step1 在计算流程中的位置

`include/ruckig/calculator_target.hpp` 在目标轨迹计算过程中按自由度选择控制接口与轨迹阶数。对于位置接口，`max_jerk` 不为无穷大时，进入三阶位置求解：构造 `PositionThirdOrderStep1`，随后调用 `get_profile(p, blocks[dof])`。[S1]

```mermaid
flowchart TD
    A["目标轨迹计算：逐自由度"] --> B["BrakeProfile 前置修正与 finalize"]
    B --> C["Position 接口，有限 max_jerk"]
    C --> D["PositionThirdOrderStep1 构造"]
    D --> E["get_profile()"]
    E --> F{"零加速度或 Jerk 限制？"}
    F -->|是| G["time_all_single_step"]
    F -->|否| H["主要候选函数：VEL、ACC0_ACC1、NONE/ACC0/ACC1"]
    H --> I{"已有有效候选？"}
    I -->|否| J["two_step 数值补充搜索"]
    I -->|是| K["Block::calculate_block"]
    J --> K
    G --> L["直接填写 Block 或返回失败"]
    K --> M["返回候选计算结果"]
    L --> M
```

`BrakeProfile::finalize()` 已在此之前将主轨迹的起始位置、速度和加速度更新为前置修正后的状态。构造函数使用这些状态及目标状态进行求解；不能将前置修正前的位移直接代入主体轨迹方程。`get_profile()` 返回失败时，调用方根据零限制等条件进入对应的错误处理；成功时，当前自由度的 `Block` 参与后续时间同步。[S1][S5]

本篇按数学依赖顺序先展开各候选函数，最后回到 `get_profile()` 的真实调用顺序。所有核心函数代码位于 `src/ruckig/position_third_step1.cpp`，保留上游完整实现。[S9] 长公式的数学解释使用等价的分段积分表达式。[S2]

### 1.2 七阶段 Profile 与统一积分公式

`Profile` 将各阶段持续时间存储于 `t[0]` 至 `t[6]`，累计时间存储于 `t_sum`，各阶段起止位置、速度、加速度则保存在长度为 8 的数组 `p`、`v`、`a` 中。阶段 $i$ 从状态 `p[i]`、`v[i]`、`a[i]` 开始，经过 `t[i]` 后得到下一组状态。`t[i] = 0` 表示该阶段不占用时间。[S4]

以下公式使用正方向的符号约定，反方向搜索通过交换方向相关的限制并反转 Jerk 符号复用相同代数式。

| 符号 | 源码变量 | 含义 |
| --- | --- | --- |
| $p_d$ | `pd` | 主体轨迹的相对位移 $p_f-p_0$ |
| $v_0,a_0$ | `v0,a0` | 主体轨迹初始速度与加速度 |
| $v_f,a_f$ | `vf,af` | 目标速度与加速度 |
| $V$ | `vMax` | 当前方向的速度极限 |
| $A$ | `aMax` | 当前方向的第一加速度极限 |
| $B$ | `aMin` | 当前方向的另一侧加速度极限 |
| $J$ | `jMax` | 带方向符号的 Jerk 参数，正方向下 $J>0$ |
| $t_i$ | `t[i]` | 第 $i$ 阶段时间，单位 s |

对于通常的正方向候选，$A>0,B<0,J>0$。反方向时 `aMax`、`aMin` 只是当前搜索方向的命名，不再是按数值大小排序的上下限。后文涉及不等式的物理推导均以正方向为例，源码对反方向采用带符号的公式及方向相关校验。

三阶位置 Step1 的候选使用 `ControlSigns::UDDU`，七阶段 Jerk 序列为：

| 数组阶段 | `t[0]` | `t[1]` | `t[2]` | `t[3]` | `t[4]` | `t[5]` | `t[6]` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Jerk | $+J$ | 0 | $-J$ | 0 | $-J$ | 0 | $+J$ |
| 标准完整形态 | 加速度上升 | 第一加速度平台 | 加速度降至零 | 匀速平台 | 加速度降至负极限 | 第二加速度平台 | 加速度恢复 |

上述物理名称仅对应初末状态常见的完整 S 型形状。时间为零时，边界会合并；起始加速度非零时，运动也不必从零加速度开始。

设某一阶段起始状态为 $(p,v,a)$，Jerk 为 $j$，局部时间为 $\tau$，则直接积分得到：

$$
\begin{aligned}
a(\tau)&=a+j\tau\\
v(\tau)&=v+a\tau+\frac{j\tau^2}{2}\\
p(\tau)&=p+v\tau+\frac{a\tau^2}{2}+\frac{j\tau^3}{6}
\end{aligned}
$$

将单阶段速度增量与位移增量分别记为：

$$
\Delta v(a,j,t)=at+\frac{jt^2}{2},\qquad
S(v,a,j,t)=vt+\frac{at^2}{2}+\frac{jt^3}{6}
$$

每次积分都使用前一阶段的结束状态，得到总位移约束：

$$
p_d=\sum_{i=0}^{6}S(v[i],a[i],j[i],t_i)
$$

速度接口的数学求解主要使用加速度和速度边界；位置接口还必须满足这一位移等式。各种候选函数的共同思想是先确定 Jerk 结构，利用加速度约束和速度积分消去部分未知时间，再用位移约束求解剩余未知量。

### 1.3 构造函数：相对位移与幂次预计算

```cpp
PositionThirdOrderStep1::PositionThirdOrderStep1(double p0, double v0, double a0, double pf, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax): v0(v0), a0(a0), vf(vf), af(af), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    pd = pf - p0;

    v0_v0 = v0 * v0;
    vf_vf = vf * vf;

    a0_a0 = a0 * a0;
    af_af = af * af;

    a0_p3 = a0 * a0_a0;
    a0_p4 = a0_a0 * a0_a0;
    af_p3 = af * af_af;
    af_p4 = af_af * af_af;

    // max values needs to be invariant to plus minus sign change
    jMax_jMax = jMax * jMax;
}
```

`pd` 将绝对位置问题转换为相对位移问题；初末位置整体平移相同距离时，主体轨迹的阶段时间无需因此改变。`v0_v0`、`vf_vf`、`a0_a0`、`a0_p3`、`a0_p4` 等变量用于复用多项式系数中反复出现的幂次，`p3` 和 `p4` 指三次方、四次方，并不是位置数组下标。`jMax_jMax` 为 $J^2$，反方向调用传入 $-J$ 后仍然有效。[S2]

### 1.4 候选校验：数学根不等于合法轨迹

所有主要候选都调用 `Profile::check()`。其职责是检查阶段时间、按 Jerk 序列逐段积分、检查终态及对应的边界条件，然后保存 `limits`、`control_signs` 和 `direction` 等描述信息。[S4]

源码要求 `t[i]` 非负；对具有 `VEL` 的类型，`t[3]` 至少为 `std::numeric_limits<double>::epsilon()`；对 `ACC0` 或 `ACC0_ACC1`，`t[1]` 至少为该阈值；对 `ACC1` 或 `ACC0_ACC1`，`t[5]` 至少为该阈值。注意带 `VEL` 的类型没有单独强制 `t[1]`、`t[5]` 为正。末端的位置、速度、加速度精度阈值分别为 `1e-8`、`1e-8`、`1e-10`。[S4]

`check()` 不是无限精度数学证明，也不是逐点采样校验。它对指定阶段边界以及阶段内某些加速度过零对应的速度极值进行检查；初始超限由前置修正机制配合处理。带 VEL 的候选与 `ACC0_ACC1` 在 `t[2]` 后将 `a[3]` 显式置零；其他已知极限处也可能显式赋值。这些操作用于消除理论切换点的浮点误差，不是额外添加运动阶段。后文在对应候选处具体说明这些赋值。

## 2. time_all_vel()：存在匀速平台

`time_all_vel()` 首先假设主体轨迹存在非零匀速阶段，所选方向的中间速度已知为 $V$。加速度平台可能存在，也可能因距离、初末速度等条件而消失。[S2]

```cpp
void PositionThirdOrderStep1::time_all_vel(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax, bool) const {
    // ACC0_ACC1_VEL
    profile->t[0] = (-a0 + aMax)/jMax;
    profile->t[1] = (a0_a0/2 - aMax*aMax - jMax*(v0 - vMax))/(aMax*jMax);
    profile->t[2] = aMax/jMax;
    profile->t[3] = (3*(a0_p4*aMin - af_p4*aMax) + 8*aMax*aMin*(af_p3 - a0_p3 + 3*jMax*(a0*v0 - af*vf)) + 6*a0_a0*aMin*(aMax*aMax - 2*jMax*v0) - 6*af_af*aMax*(aMin*aMin - 2*jMax*vf) - 12*jMax*(aMax*aMin*(aMax*(v0 + vMax) - aMin*(vf + vMax) - 2*jMax*pd) + (aMin - aMax)*jMax*vMax*vMax + jMax*(aMax*vf_vf - aMin*v0_v0)))/(24*aMax*aMin*jMax_jMax*vMax);
    profile->t[4] = -aMin/jMax;
    profile->t[5] = -(af_af/2 - aMin*aMin - jMax*(vf - vMax))/(aMin*jMax);
    profile->t[6] = profile->t[4] + af/jMax;

    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
        add_profile(profile);
        return;
    }

    // ACC1_VEL
    const double t_acc0 = std::sqrt(a0_a0/(2*jMax_jMax) + (vMax - v0)/jMax);

    profile->t[0] = t_acc0 - a0/jMax;
    profile->t[1] = 0;
    profile->t[2] = t_acc0;
    profile->t[3] = -(3*af_p4 - 8*aMin*(af_p3 - a0_p3) - 24*aMin*jMax*(a0*v0 - af*vf) + 6*af_af*(aMin*aMin - 2*jMax*vf) - 12*jMax*(2*aMin*jMax*pd + aMin*aMin*(vf + vMax) + jMax*(vMax*vMax - vf_vf) + aMin*t_acc0*(a0_a0 - 2*jMax*(v0 + vMax))))/(24*aMin*jMax_jMax*vMax);
    // profile->t[4] = -aMin/jMax;
    // profile->t[5] = -(af_af/2 - aMin*aMin + jMax*(vMax - vf))/(aMin*jMax);
    // profile->t[6] = profile->t[4] + af/jMax;

    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
        add_profile(profile);
        return;
    }

    // ACC0_VEL
    const double t_acc1 = std::sqrt(af_af/(2*jMax_jMax) + (vMax - vf)/jMax);

    profile->t[0] = (-a0 + aMax)/jMax;
    profile->t[1] = (a0_a0/2 - aMax*aMax - jMax*(v0 - vMax))/(aMax*jMax);
    profile->t[2] = aMax/jMax;
    profile->t[3] = (3*a0_p4 + 8*aMax*(af_p3 - a0_p3) + 24*aMax*jMax*(a0*v0 - af*vf) + 6*a0_a0*(aMax*aMax - 2*jMax*v0) - 12*jMax*(-2*aMax*jMax*pd + aMax*aMax*(v0 + vMax) + jMax*(vMax*vMax - v0_v0) + aMax*t_acc1*(-af_af + 2*(vf + vMax)*jMax)))/(24*aMax*jMax_jMax*vMax);
    profile->t[4] = t_acc1;
    profile->t[5] = 0;
    profile->t[6] = t_acc1 + af/jMax;

    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(jMax, vMax, vMin, aMax, aMin)) {
        add_profile(profile);
        return;
    }

    // VEL
    // Solution 3/4
    profile->t[0] = t_acc0 - a0/jMax;
    profile->t[1] = 0;
    profile->t[2] = t_acc0;
    profile->t[3] = (af_p3 - a0_p3)/(3*jMax_jMax*vMax) + (a0*v0 - af*vf + (af_af*t_acc1 + a0_a0*t_acc0)/2)/(jMax*vMax) - (v0/vMax + 1.0)*t_acc0 - (vf/vMax + 1.0)*t_acc1 + pd/vMax;
    // profile->t[4] = t_acc1;
    // profile->t[5] = 0;
    // profile->t[6] = t_acc1 + af/jMax;

    if (profile->check<ControlSigns::UDDU, ReachedLimits::VEL>(jMax, vMax, vMin, aMax, aMin)) {
        add_profile(profile);
    }
}
```

四类候选按源码实际顺序排列如下。$t_1,t_5$ 是两个恒加速度平台，$t_3$ 是匀速平台。

| 候选 | 第一加速度平台 | 匀速平台 | 第二加速度平台 |
| --- | --- | --- | --- |
| `ACC0_ACC1_VEL` | 有或边界零时长 | 有 | 有或边界零时长 |
| `ACC1_VEL` | 无 | 有 | 有或边界零时长 |
| `ACC0_VEL` | 有或边界零时长 | 有 | 无 |
| `VEL` | 无 | 有 | 无 |

图中固定 $p_d=8$ m、$V=2$ m/s、$A=1$ m/s²、$B=-1$ m/s²、$J=2$ m/s³，初末加速度均为零，只改变初末速度。虚线为阶段边界和约束参考线，各行使用统一时间与数值尺度，便于观察平台的消失。[S8]

![四种具有速度平台的候选加速度和速度曲线](images/01-velocity-platform-candidates.png)

四种结构的主要区别不在匀速阶段，而在达到和离开速度极限所需要的两侧加速度过程。源码逐个构造并调用 `check()`，每个方向只要找到一个有效候选就返回。函数末尾未命名的 `bool` 参数不参与分支决策，即使调用者传入 `false` 也是如此。

### 2.1 ACC0_ACC1_VEL：两个加速度极限与速度极限均已知

第一侧加速度从 $a_0$ 变化到 $A$，保持一段时间，再从 $A$ 下降到零：

$$
t_0=\frac{A-a_0}{J},\qquad t_2=\frac{A}{J}
$$

速度变化来自三段加速度积分：

$$
V-v_0=\frac{A^2-a_0^2}{2J}+At_1+\frac{A^2}{2J}
$$

因此：

$$
\boxed{t_1=\frac{a_0^2/2-A^2-J(v_0-V)}{AJ}}
$$

第二侧从零加速度变化到 $B$，保持后再恢复至 $a_f$：

$$
t_4=-\frac{B}{J},\qquad t_6=\frac{a_f-B}{J}=t_4+\frac{a_f}{J}
$$

同样利用速度积分：

$$
v_f-V=-\frac{B^2}{2J}+Bt_5+\frac{a_f^2-B^2}{2J}
$$

解得：

$$
\boxed{t_5=-\frac{a_f^2/2-B^2-J(v_f-V)}{BJ}}
$$

至此除匀速阶段外的六个时间已经确定。设两侧实际位移为 $S_{\mathrm{acc}}$ 和 $S_{\mathrm{dec}}$，则：

$$
\begin{aligned}
S_{\mathrm{acc}}={}&S(v_0,a_0,J,t_0)\\
&+S(v[1],A,0,t_1)+S(v[2],A,-J,t_2)\\
S_{\mathrm{dec}}={}&S(V,0,-J,t_4)\\
&+S(v[5],B,0,t_5)+S(v[6],B,J,t_6)
\end{aligned}
$$

各段的起始速度由前段速度积分确定。总位移为：

$$
p_d=S_{\mathrm{acc}}+Vt_3+S_{\mathrm{dec}}
$$

当 $V\ne0$ 时：

$$
\boxed{t_3=\frac{p_d-S_{\mathrm{acc}}-S_{\mathrm{dec}}}{V}}
$$

![速度积分的三段位移与匀速时间的关系](images/02-cruise-displacement.png)

标准静止到静止的 8 m 算例中，加速与减速各需要 2.5 m，剩余 3 m 以 2 m/s 匀速运动，所以 $t_3=1.5$ s。源码中长达一行的 `t[3]` 表达式就是将两侧分段位移积分展开、代入时间并合并同类项后的结果，并不是另一种独立的运动学算法。

如果计算得到 $t_1<0$ 或 $t_5<0$，说明对应的加速度平台假设不能成立。如果 $t_3<0$，说明所构造的两侧运动已经无法与当前目标位移匹配，不能通过增加一个非负匀速时间补足。对于图示正向静止到静止的场景，这是距离不足以达到限速的表现；对于存在反向速度的复杂状态，应以带符号的位移方程和完整校验为准。

### 2.2 ACC1_VEL：第一加速度平台消失

当第一侧不能达到并保持 $A$ 时，`t[1]=0`，第一切换加速度不再预先固定。记第一切换加速度为 $x$，中间速度仍然固定为 $V$：

$$
t_0=\frac{x-a_0}{J},\qquad t_2=\frac{x}{J}
$$

速度增量为：

$$
V-v_0=\frac{x^2-a_0^2}{2J}+\frac{x^2}{2J}
$$

令 $u=t_2=x/J$，可得：

$$
\boxed{u=\sqrt{\frac{a_0^2}{2J^2}+\frac{V-v_0}{J}}}
$$

对应源码中的 `t_acc0`：

$$
t_0=u-\frac{a_0}{J},\qquad t_1=0,\qquad t_2=u
$$

第二侧仍然使用第 2.1 节的 $t_4,t_5,t_6$，所以源码只更新第一侧和匀速时间，后三个赋值保留为注释。位移约束仍然是 $p_d=S_{\mathrm{acc}}+Vt_3+S_{\mathrm{dec}}$，只是 $S_{\mathrm{acc}}$ 改为两个 Jerk 阶段的位移和。若根号内为负、阶段时间不合法、切换加速度超限或终态不符，当前候选不能通过校验。

### 2.3 ACC0_VEL：第二加速度平台消失

第一侧保持最大加速度平台，第二侧取消 `t[5]`，记第二切换加速度为 $y$：

$$
t_4=-\frac{y}{J},\qquad t_6=\frac{a_f-y}{J}
$$

根据第二侧的速度变化：

$$
v_f-V=\frac{a_f^2-2y^2}{2J}
$$

令 $r=t_4=-y/J$，得到：

$$
\boxed{r=\sqrt{\frac{a_f^2}{2J^2}+\frac{V-v_f}{J}}}
$$

即源码 `t_acc1`。对应时间为：

$$
t_4=r,\qquad t_5=0,\qquad t_6=r+\frac{a_f}{J}
$$

由于上一轮候选已经修改第一侧，当前 `ACC0_VEL` 必须重新写入 $t_0,t_1,t_2$；第二侧更新为上述三角形加速度结构，重新积分并反求匀速时间。

### 2.4 VEL：两个加速度平台均消失

两侧分别使用已经计算的 `t_acc0` 与 `t_acc1`。七阶段时间可以直接写成：

$$
(t_0,t_1,t_2,t_3,t_4,t_5,t_6)=\left(u-\frac{a_0}{J},0,u,t_3,r,0,r+\frac{a_f}{J}\right)
$$

将两侧的分段位移展开并整理后：

$$
\begin{aligned}
t_3={}&\frac{a_f^3-a_0^3}{3J^2V}\\
&+\frac{a_0v_0-a_fv_f+(a_f^2r+a_0^2u)/2}{JV}\\
&-\left(\frac{v_0}{V}+1\right)u-\left(\frac{v_f}{V}+1\right)r+\frac{p_d}{V}
\end{aligned}
$$

这与源码中的最后一个 `t[3]` 公式逐项对应。此时只有匀速阶段时间需要通过位置约束求解，因此本质仍然是一个关于 $t_3$ 的一次方程。

四种候选的理论时间对比如下（与本节第一张曲线一致，初末加速度均为零）。

| 候选 | $v_0$ (m/s) | $v_f$ (m/s) | $t_1$ (s) | $t_3$ (s) | $t_5$ (s) | 总时间 (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ACC0_ACC1_VEL` | 0 | 0 | 1.5 | 1.5 | 1.5 | 6.5 |
| `ACC1_VEL` | 1.8 | 0 | 0 | 2.149167 | 1.5 | 5.281623 |
| `ACC0_VEL` | 0 | 1.8 | 1.5 | 2.149167 | 0 | 5.281623 |
| `VEL` | 1.8 | 1.8 | 0 | 2.798334 | 0 | 4.063246 |

其中三角形侧的两个 Jerk 阶段各为 $\sqrt{0.1}$ s；每行均使用相同位移及约束，但初末速度不同，因此是候选结构对比，不是同一输入下的性能比较。

## 3. time_acc0_acc1()：不存在匀速平台

如果不能保持速度极限，但仍可达到两侧加速度极限，则取消 `t[3]`，保留两个恒加速度平台。这时中间速度不再已知，需要利用位置约束反求。[S2]

```cpp
void PositionThirdOrderStep1::time_acc0_acc1(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax, bool return_after_found) const {
    double h1 = (3*(af_p4*aMax - a0_p4*aMin) + aMax*aMin*(8*(a0_p3 - af_p3) + 3*aMax*aMin*(aMax - aMin) + 6*aMin*af_af - 6*aMax*a0_a0) + 12*jMax*(aMax*aMin*((aMax - 2*a0)*v0 - (aMin - 2*af)*vf) + aMin*a0_a0*v0 - aMax*af_af*vf))/(3*(aMax - aMin)*jMax_jMax) + 4*(aMax*vf_vf - aMin*v0_v0 - 2*aMin*aMax*pd)/(aMax - aMin);

    if (h1 >= 0) {
        h1 = std::sqrt(h1) / 2;
        const double h2 = a0_a0/(2*aMax*jMax) + (aMin - 2*aMax)/(2*jMax) - v0/aMax;
        const double h3 = -af_af/(2*aMin*jMax) - (aMax - 2*aMin)/(2*jMax) + vf/aMin;

        // UDDU: Solution 2
        if (h2 > h1/aMax && h3 > -h1/aMin) {
            profile->t[0] = (-a0 + aMax)/jMax;
            profile->t[1] = h2 - h1/aMax;
            profile->t[2] = aMax/jMax;
            profile->t[3] = 0;
            profile->t[4] = -aMin/jMax;
            profile->t[5] = h3 + h1/aMin;
            profile->t[6] = profile->t[4] + af/jMax;

            if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1, true>(jMax, vMax, vMin, aMax, aMin)) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // UDDU: Solution 1
        if (h2 > -h1/aMax && h3 > h1/aMin) {
            profile->t[0] = (-a0 + aMax)/jMax;
            profile->t[1] = h2 + h1/aMax;
            profile->t[2] = aMax/jMax;
            profile->t[3] = 0;
            profile->t[4] = -aMin/jMax;
            profile->t[5] = h3 - h1/aMin;
            profile->t[6] = profile->t[4] + af/jMax;

            if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1, true>(jMax, vMax, vMin, aMax, aMin)) {
                add_profile(profile);
            }
        }
    }
}
```

### 3.1 以中间切换速度 W 为未知量

定义 $W=v[3]=v[4]$ 为两个加速度过程相接处的速度。由于 `t[3]=0`，这两个边界处在同一时刻。第一侧达到 $A$，第二侧达到 $B$，四个 Jerk 阶段的时间与前面相同：

$$
t_0=\frac{A-a_0}{J},\quad t_2=\frac{A}{J},\quad t_4=-\frac{B}{J},\quad t_6=\frac{a_f-B}{J}
$$

将第 2 节速度约束中的 $V$ 替换为 $W$：

$$
\begin{aligned}
t_1&=\frac{W-v_0}{A}+\frac{a_0^2}{2AJ}-\frac{A}{J}\\
t_5&=\frac{v_f-W}{B}-\frac{a_f^2}{2BJ}+\frac{B}{J}
\end{aligned}
$$

两个平台时间均为 $W$ 的一次函数。恒加速度阶段的位移包含 $At_1^2/2$ 或 $Bt_5^2/2$，因此代入后出现 $W^2$。再对其余 Jerk 阶段积分，合并所有同次项：

$$
\begin{aligned}
S_{\mathrm{acc}}(W)&=\frac{W^2}{2A}+\frac{AW}{2J}+C_{\mathrm{acc}}\\
S_{\mathrm{dec}}(W)&=-\frac{W^2}{2B}-\frac{BW}{2J}+C_{\mathrm{dec}}
\end{aligned}
$$

其中两个常数项分别由各侧积分式在代数上取 $W=0$ 得到，不要求此取值对应实际合法时间。为了便于复算，其展开为：

$$
\begin{aligned}
C_{\mathrm{acc}}={}&-\frac{v_0^2}{2A}+\frac{a_0^2v_0}{2AJ}-\frac{a_0^4}{8AJ^2}\\
&+\frac{Av_0}{2J}-\frac{Aa_0^2}{4J^2}-\frac{a_0v_0}{J}+\frac{a_0^3}{3J^2}\\
C_{\mathrm{dec}}={}&\frac{v_f^2}{2B}-\frac{a_f^2v_f}{2BJ}+\frac{a_f^4}{8BJ^2}\\
&-\frac{Bv_f}{2J}+\frac{Ba_f^2}{4J^2}+\frac{a_fv_f}{J}-\frac{a_f^3}{3J^2}
\end{aligned}
$$

令 $C=C_{\mathrm{acc}}+C_{\mathrm{dec}}$，$k=1/(2A)-1/(2B)$，总位移方程为：

$$
\boxed{D(W)=kW^2+\frac{A-B}{2J}W+C=p_d}
$$

### 3.2 h1、h2、h3 与二次方程求根的关系

对于 $A>0,B<0$ 的正方向候选，$k>0$。对二次式配方：

$$
\left(W-\frac{AB}{2J}\right)^2=\left(\frac{AB}{2J}\right)^2+\frac{p_d-C}{k}
$$

因此：

$$
W=\frac{AB}{2J}\pm h_1,\qquad h_1=\sqrt{\left(\frac{AB}{2J}\right)^2+\frac{p_d-C}{k}}
$$

源码最初计算的 `h1` 是上述根号内表达式的四倍，随后 `std::sqrt(h1) / 2` 得到真实的根偏移量。原值为负则没有实数解，不进入两个候选分支。`h1` 的物理含义是中间速度根到二次函数对称轴的距离，而不是阶段时间。

将两个速度根代入平台时间表达式，可以得到公共部分：

$$
\begin{aligned}
h_2&=\frac{a_0^2}{2AJ}+\frac{B-2A}{2J}-\frac{v_0}{A}\\
h_3&=-\frac{a_f^2}{2BJ}-\frac{A-2B}{2J}+\frac{v_f}{B}
\end{aligned}
$$

| 候选 | 中间速度 | 第一平台时间 | 第二平台时间 |
| --- | --- | --- | --- |
| Solution 2（先尝试） | $AB/(2J)-h_1$ | $h_2-h_1/A$ | $h_3+h_1/B$ |
| Solution 1 | $AB/(2J)+h_1$ | $h_2+h_1/A$ | $h_3-h_1/B$ |

两个 `if` 的判断条件分别要求计算得到的 `t[1]`、`t[5]` 为正。随后 `Profile::check()` 还会检查所有阶段时间、终态与相关边界。`return_after_found=true` 时，Solution 2 一旦通过即提前返回；否则继续尝试 Solution 1。

例如初末速度、加速度均为零，$p_d=3$ m，$A=1,B=-1,J=2,V=2$，得到 $W^2+0.5W=3$。其中一个根为 $-2$，平台时间为负；另一个根为 $1.5$，对应 `t={0.5,1,0.5,0,0.5,1,0.5}`，总时间 4 s。

### 3.3 为什么两个数学根可能都有效？

初末状态不一定是静止。以机器人倒车为例，令 $v_0=v_f=-1.5$ m/s、$a_0=a_f=0$、$A=1,B=-1,J=2$、速度限制为 ±2 m/s，目标位移为 $-2.8125$ m。仍使用正方向 UDDU 候选，得到：

$$
D(W)=W^2+0.5W-3
$$

因此 $D(W)=-2.8125$ 的两个根分别为 $W=-0.75$ 和 $W=0.25$ m/s。

![二次位移方程的两个根及对应加速度、速度曲线](images/03-two-middle-velocity-roots.png)

左图说明两个根关于 $AB/(2J)=-0.25$ 对称，`h1=0.5`。中间与右图说明两个数学根对应不同的运动过程：短轨迹始终倒车，长轨迹在运动过程中两次穿过零速度。两条轨迹的终态与位移相同。

| 参数 | Solution 2 | Solution 1 |
| --- | ---: | ---: |
| $W$ (m/s) | -0.75 | 0.25 |
| $t_1$、$t_5$ (s) | 0.25 | 1.25 |
| 总时间 (s) | 2.5 | 4.5 |
| 位移 (m) | -2.8125 | -2.8125 |

这两条理论候选都满足当前运动边界，但不意味着两条都是全局最优轨迹。非零终态情况下，其他有效极值候选仍具有构建不可行时间区间的意义。

### 3.4 为什么 check() 设置 set_limits=true？

该函数的两个分支调用 `check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1, true>()`。此时 $t_0$ 结束的理论加速度为 $A$，$t_4$ 结束的理论加速度为 $B$。积分完成后，`Profile::check()` 分别将 `a[1]`、`a[5]` 显式赋值为 `aMax`、`aMin`，并在 `t[2]` 后将 `a[3]` 归零。[S4]

其意义是让后续恒加速度平台从精确的边界值开始，避免理论已知的切换值因浮点计算产生微小误差。位置和速度并不会因这次赋值而重新积分。普通中间状态没有可直接替代的已知极限，仍需按照运动学关系计算；不能为了减少误差而随意将其他加速度设为极限值。

## 4. time_all_none_acc0_acc1()：一个或两个加速度平台消失

当匀速平台不存在、至少一侧恒加速度平台也消失时，切换速度和切换加速度不再能够全部预先确定。源码统一建立三个首一四次多项式，对应 `NONE`、`ACC0`、`ACC1`，然后求根、筛选、修正并构造候选。[S2][S6]

### 4.1 为什么 t[2] 与 t[4] 能够合并？

UDDU 的 `t[2]` 和 `t[4]` 使用相同的负 Jerk。当 `t[3]=0` 时，它们连续作用，中间加速度过零不再需要作为独立的阶段边界。因此可直接令新的 `t[2]` 等于原两个阶段的时间和，并设 `t[4]=0`。

加速度可以在合并后的 `t[2]` 内部过零，`a[3]` 不再普遍为零；在 `ACC1` 候选中，该阶段结束后直接到达第二平台的加速度 $B$。

下图显示三种候选的实际加速度、速度形状。所有曲线均使用理论分段积分，$J=2$、$A=1,B=-1$、$v_{\max}=2,v_{\min}=-2$，初末加速度为零。NONE 使用位移 0.256 m，ACC0/ACC1 使用位移 1.4453125 m，初末速度见图中标签。

![NONE、ACC0 和 ACC1 三种无匀速平台的运动曲线](images/05-quartic-candidate-shapes.png)

| 类型 | `t[1]` | `t[3]` | `t[5]` | 第一切换加速度 | 第二切换加速度 |
| --- | --- | --- | --- | --- | --- |
| `NONE` | 0 | 0 | 0 | 未知 | 未知 |
| `ACC0` | 非零 | 0 | 0 | $A$ | 未知 |
| `ACC1` | 0 | 0 | 非零 | 未知 | $B$ |

### 4.2 完整源码：建立三个四次多项式并处理根

```cpp
void PositionThirdOrderStep1::time_all_none_acc0_acc1(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax, bool return_after_found) const {
    // NONE UDDU / UDUD Strategy: t7 == 0 (equals UDDU), this one is in particular prone to numerical issues
    const double h2_none = (a0_a0 - af_af)/(2*jMax) + (vf - v0);
    const double h2_h2 = h2_none*h2_none;
    const double t_min_none = (a0 - af)/jMax;
    const double t_max_none = (aMax - aMin)/jMax;

    std::array<double, 4> polynom_none;
    polynom_none[0] = 0;
    polynom_none[1] = -2*(a0_a0 + af_af - 2*jMax*(v0 + vf))/jMax_jMax;
    polynom_none[2] = 4*(a0_p3 - af_p3 + 3*jMax*(af*vf - a0*v0))/(3*jMax*jMax_jMax) - 4*pd/jMax;
    polynom_none[3] = -h2_h2/jMax_jMax;


    // ACC0
    const double h3_acc0 = (a0_a0 - af_af)/(2*aMax*jMax) + (vf - v0)/aMax;
    const double t_min_acc0 = (aMax - af)/jMax;
    const double t_max_acc0 = (aMax - aMin)/jMax;

    const double h0_acc0 = 3*(af_p4 - a0_p4) + 8*(a0_p3 - af_p3)*aMax + 24*aMax*jMax*(af*vf - a0*v0) - 6*a0_a0*(aMax*aMax - 2*jMax*v0) + 6*af_af*(aMax*aMax - 2*jMax*vf) + 12*jMax*(jMax*(vf_vf - v0_v0 - 2*aMax*pd) - aMax*aMax*(vf - v0));
    const double h2_acc0 = -af_af + aMax*aMax + 2*jMax*vf;

    std::array<double, 4> polynom_acc0;
    polynom_acc0[0] = -2*aMax/jMax;
    polynom_acc0[1] = h2_acc0/jMax_jMax;
    polynom_acc0[2] = 0;
    polynom_acc0[3] = h0_acc0/(12*jMax_jMax*jMax_jMax);


    // ACC1
    const double h3_acc1 = -(a0_a0 + af_af)/(2*jMax*aMin) + aMin/jMax + (vf - v0)/aMin;
    const double t_min_acc1 = (aMin - a0)/jMax;
    const double t_max_acc1 = (aMax - a0)/jMax;

    const double h0_acc1 = (a0_p4 - af_p4)/4 + 2*(af_p3 - a0_p3)*aMin/3 + (a0_a0 - af_af)*aMin*aMin/2 + jMax*(af_af*vf + a0_a0*v0 + 2*aMin*(jMax*pd - a0*v0 - af*vf) + aMin*aMin*(v0 + vf) + jMax*(v0_v0 - vf_vf));
    const double h2_acc1 = a0_a0 - a0*aMin + 2*jMax*v0;

    std::array<double, 4> polynom_acc1;
    polynom_acc1[0] = 2*(2*a0 - aMin)/jMax;
    polynom_acc1[1] = (5*a0_a0 + aMin*(aMin - 6*a0) + 2*jMax*v0)/jMax_jMax;
    polynom_acc1[2] = 2*(a0 - aMin)*h2_acc1/(jMax_jMax*jMax);
    polynom_acc1[3] = h0_acc1/(jMax_jMax*jMax_jMax);


    auto roots_none = roots::solve_quart_monic(polynom_none);
    auto roots_acc0 = roots::solve_quart_monic(polynom_acc0);
    auto roots_acc1 = roots::solve_quart_monic(polynom_acc1);

    for (double t: roots_none) {
        if (t < t_min_none || t > t_max_none) {
            continue;
        }

        // Single Newton-step (regarding pd)
        if (t > DBL_EPSILON) {
            const double h1 = jMax*t*t;
            const double orig = -h2_h2/(4*jMax*t) + h2_none*(af/jMax + t) + (4*a0_p3 + 2*af_p3 - 6*a0_a0*(af + 2*jMax*t) + 12*(af - a0)*jMax*v0 + 3*jMax_jMax*(-4*pd + (h1 + 8*v0)*t))/(12*jMax_jMax);
            const double deriv = h2_none + 2*v0 - a0_a0/jMax + h2_h2/(4*h1) + (3*h1)/4;

            t -= orig / deriv;
        }

        const double h0 = h2_none/(2*jMax*t);
        profile->t[0] = h0 + t/2 - a0/jMax;
        profile->t[1] = 0;
        profile->t[2] = t;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = -h0 + t/2 + af/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            if (return_after_found) {
                return;
            }
        }
    }

    for (double t: roots_acc0) {
        if (t < t_min_acc0 || t > t_max_acc0) {
            continue;
        }

        // Single Newton step (regarding pd)
        if (t > DBL_EPSILON) {
            const double h1 = jMax*t;
            const double orig = h0_acc0/(12*jMax_jMax*t) + t*(h2_acc0 + h1*(h1 - 2*aMax));
            const double deriv = 2*(h2_acc0 + h1*(2*h1 - 3*aMax));

            t -= orig / deriv;
        }

        profile->t[0] = (-a0 + aMax)/jMax;
        profile->t[1] = h3_acc0 - 2*t + jMax/aMax*t*t;
        profile->t[2] = t;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = (af - aMax)/jMax + t;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            if (return_after_found) {
                return;
            }
        }
    }

    for (double t: roots_acc1) {
        if (t < t_min_acc1 || t > t_max_acc1) {
            continue;
        }

        // Double Newton step (regarding pd)
        if (t > DBL_EPSILON) {
            const double h5 = a0_p3 + 2*jMax*a0*v0;
            double h1 = jMax*t;
            double orig = -(h0_acc1/2 + h1*(h5 + a0*(aMin - 2*h1)*(aMin - h1) + a0_a0*(5*h1/2 - 2*aMin) + aMin*aMin*h1/2 + jMax*(h1/2 - aMin)*(h1*t + 2*v0)))/jMax;
            double deriv = (aMin - a0 - h1)*(h2_acc1 + h1*(4*a0 - aMin + 2*h1));
            t -= std::min(orig / deriv, t);

            h1 = jMax*t;
            orig = -(h0_acc1/2 + h1*(h5 + a0*(aMin - 2*h1)*(aMin - h1) + a0_a0*(5*h1/2 - 2*aMin) + aMin*aMin*h1/2 + jMax*(h1/2 - aMin)*(h1*t + 2*v0)))/jMax;

            if (std::abs(orig) > 1e-9) {
                deriv = (aMin - a0 - h1)*(h2_acc1 + h1*(4*a0 - aMin + 2*h1));
                t -= orig / deriv;

                h1 = jMax*t;
                orig = -(h0_acc1/2 + h1*(h5 + a0*(aMin - 2*h1)*(aMin - h1) + a0_a0*(5*h1/2 - 2*aMin) + aMin*aMin*h1/2 + jMax*(h1/2 - aMin)*(h1*t + 2*v0)))/jMax;

                if (std::abs(orig) > 1e-9) {
                    deriv = (aMin - a0 - h1)*(h2_acc1 + h1*(4*a0 - aMin + 2*h1));
                    t -= orig / deriv;
                }
            }
        }

        profile->t[0] = t;
        profile->t[1] = 0;
        profile->t[2] = (a0 - aMin)/jMax + t;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = h3_acc1 - (2*a0 + jMax*t)*t/aMin;
        profile->t[6] = (af - aMin)/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1, true>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            if (return_after_found) {
                return;
            }
        }
    }
}
```

函数首先计算三个候选的多项式系数、时间范围；然后分别调用 `roots::solve_quart_monic()`，按 NONE、ACC0、ACC1 的顺序处理各自的根。以下分别推导未知阶段时间与各个系数的关系，统一的数学基础为加速度与速度积分消元，而不是记忆一组孤立的长公式。

### 4.3 NONE：两个切换加速度都未知

非零阶段最多只有 `t[0]`、`t[2]`、`t[6]`。令第一切换加速度为 $x$，第二切换加速度为 $y$，未知中间时间为 $t=t_2$。根据加速度关系：

$$
x-y=Jt,\quad t_0=\frac{x-a_0}{J},\quad t_6=\frac{a_f-y}{J}
$$

对三个阶段的加速度积分：

$$
v_f-v_0=\frac{x^2-a_0^2}{2J}+\frac{x^2-y^2}{2J}+\frac{a_f^2-y^2}{2J}
$$

定义源码中的公共量：

$$
H=h2\_none=\frac{a_0^2-a_f^2}{2J}+v_f-v_0
$$

整理得到 $x^2-y^2=JH$。当 $t>0$ 时，利用平方差：

$$
(x-y)(x+y)=JH\quad\Longrightarrow\quad x+y=\frac{H}{t}
$$

![NONE 的切换加速度曲线和两条直线约束](images/04-none-elimination.png)

图示非对称算例采用 $v_0=0,v_f=0.24,a_0=a_f=0,J=2,t=0.6$，所以 $x-y=1.2$、$x+y=0.4$，两条直线的交点为 $(0.8,-0.4)$。该关系说明：一旦选择 $t$，两个未知切换加速度就已经唯一确定。

联立两式：

$$
\boxed{x=\frac{H}{2t}+\frac{Jt}{2},\qquad y=\frac{H}{2t}-\frac{Jt}{2}}
$$

将其代回时间公式：

$$
\begin{aligned}
t_0&=\frac{H}{2Jt}+\frac t2-\frac{a_0}{J}\\
t_6&=-\frac{H}{2Jt}+\frac t2+\frac{a_f}{J}
\end{aligned}
$$

其中 `h0=H/(2*J*t)` 是速度边界所决定的时间偏移量。

现在利用位置约束。第一和第二阶段的结束速度分别为：

$$
v[1]=v_0+\frac{x^2-a_0^2}{2J},\qquad v[3]=v[1]+\frac{x^2-y^2}{2J}
$$

因此总位移是：

$$
D_N(t)=S(v_0,a_0,J,t_0)+S(v[1],x,-J,t)+S(v[3],y,J,t_6)
$$

将上述时间、速度和加速度代入，整理同类项：

$$
\begin{aligned}
D_N(t)={}&\frac J4t^3+\left(v_0+v_f-\frac{a_0^2+a_f^2}{2J}\right)t\\
&+\frac{a_0^3-a_f^3+3J(a_fv_f-a_0v_0)}{3J^2}\\
&-\frac{H^2}{4Jt}
\end{aligned}
$$

因为最后一项含有 $1/t$，需要在 $t>0$ 的前提下将位置误差方程整体乘以 $4t/J$，消去分母并将最高次项归一化。

| 位移误差中的项 | 乘以 $t$ 后的次数 |
| --- | --- |
| $Jt^3/4$ | 四次项 |
| 与 $t$ 成正比的项 | 二次项 |
| 常数项减去 $p_d$ | 一次项 |
| $-H^2/(4Jt)$ | 常数项 |

因此首一四次方程没有三次项：

$$
\boxed{P_N(t)=t^4+c_2t^2+c_1t+c_0=0}
$$

$$
\begin{aligned}
c_2&=-\frac{2(a_0^2+a_f^2-2J(v_0+v_f))}{J^2}\\
c_1&=\frac{4(a_0^3-a_f^3+3J(a_fv_f-a_0v_0))}{3J^3}-\frac{4p_d}{J}\\
c_0&=-\frac{H^2}{J^2}
\end{aligned}
$$

对应 `polynom_none[0..3]` 的三次、二次、一次和常数项。`h2_h2` 即 $H^2$。

时间根还应符合必要范围。由 $t_0+t_6=t+(a_f-a_0)/J\ge0$，可得 $t\ge(a_0-a_f)/J$；由 $x\le A,y\ge B,x-y=Jt$，可得 $t\le(A-B)/J$。两者就是 `t_min_none` 与 `t_max_none`。这个范围只是必要条件，不能代替单独检查 $t_0,t_6$ 是否非负及切换加速度是否超限。

在初末速度、加速度均为零时，$H=0$，$D_N(t)=Jt^3/4$。取 $J=2,p_d=0.256$ m，四次方程退化为 $t^4-0.512t=0$，非零根 $t=0.8$ s，$t_0=t_6=0.4$ s，总时长 1.6 s，最大速度为 0.32 m/s，切换加速度为 ±0.8 m/s²。零根不能代表非零目标位移；通用还原式在 $t=0$ 处存在除零问题，后续仍要依靠候选校验以及退化候选处理，而不是将所有非负根直接接受。

### 4.4 ACC0：仅第一加速度平台存在

在第一侧保持 $A$，第二切换加速度仍未知。未知量仍选择 $t=t_2$，于是：

$$
x=A,\qquad y=A-Jt,\qquad t_0=\frac{A-a_0}{J},\qquad t_6=\frac{a_f-A}{J}+t
$$

在 NONE 的速度约束基础上增加第一平台的速度增量 $At_1$：

$$
H=\frac{A^2-y^2}{J}+At_1=2At-Jt^2+At_1
$$

所以：

$$
\boxed{t_1=\frac HA-2t+\frac JA t^2}
$$

`h3_acc0` 即 $H/A$。现在 `t[1]` 是未知中间时间 $t$ 的二次函数，这是与 NONE 分支的重要区别。平台位移 $S(v[1],A,0,t_1)$ 中包含 $At_1^2/2$，自然产生四次项。

按以下四段分别积分：

$$
\begin{aligned}
v[1]&=v_0+\frac{A^2-a_0^2}{2J}\\
v[2]&=v[1]+At_1\\
v[3]&=v[2]+At-\frac{Jt^2}{2}\\
D_0(t)&=S(v_0,a_0,J,t_0)+S(v[1],A,0,t_1)\\
&\quad+S(v[2],A,-J,t)+S(v[3],y,J,t_6)
\end{aligned}
$$

代入并合并后：

$$
D_0(t)=\frac{J^2}{2A}t^4-Jt^3+\frac{A^2-a_f^2+2Jv_f}{2A}t^2+C_0
$$

$C_0$ 为独立于 $t$ 的常数项，可按上面的积分表达式计算；`h0_acc0` 为 $24AJ^2(C_0-p_d)$，`h2_acc0` 为 $A^2-a_f^2+2Jv_f$。将位置误差乘以 $2A/J^2$ 进行首一化，得到：

$$
\boxed{P_0(t)=t^4-\frac{2A}{J}t^3+\frac{h2\_acc0}{J^2}t^2+\frac{h0\_acc0}{12J^4}=0}
$$

与 NONE 不同，ACC0 的一次项为零，三次项不为零。源码的 `polynom_acc0` 正好是该方程的四个系数。由 $t_6\ge0$ 和 $y\ge B$ 得到时间范围：

$$
\frac{A-a_f}{J}\le t\le\frac{A-B}{J}
$$

### 4.5 ACC1：仅第二加速度平台存在

第二侧平台固定为 $B$，第一切换加速度 $x$ 未知。源码改选第一 Jerk 阶段为未知量 $t=t_0$：

$$
x=a_0+Jt,\qquad y=B,\qquad t_2=\frac{a_0-B}{J}+t,\qquad t_6=\frac{a_f-B}{J}
$$

速度约束中增加第二平台的速度增量 $Bt_5$：

$$
H=\frac{x^2-B^2}{J}+Bt_5
$$

代入 $x=a_0+Jt$，整理：

$$
\begin{aligned}
h3\_acc1&=-\frac{a_0^2+a_f^2}{2JB}+\frac BJ+\frac{v_f-v_0}{B}\\
t_5&=h3\_acc1-\frac{(2a_0+Jt)t}{B}
\end{aligned}
$$

同样，恒加速度平台时间是 $t$ 的二次函数。四个非零阶段的起始速度及总位移为：

$$
\begin{aligned}
v[1]&=v_0+a_0t+\frac{Jt^2}{2}\\
v[3]&=v[1]+xt_2-\frac{Jt_2^2}{2}\\
v[6]&=v[3]+Bt_5\\
D_1(t)&=S(v_0,a_0,J,t)+S(v[1],x,-J,t_2)\\
&\quad+S(v[3],B,0,t_5)+S(v[6],B,J,t_6)
\end{aligned}
$$

整理位移误差并归一化，得到 $D_1(t)-p_d=-J^2P_1(t)/(2B)$，其中：

$$
\boxed{P_1(t)=t^4+c_3t^3+c_2t^2+c_1t+c_0=0}
$$

$$
\begin{aligned}
h2\_acc1&=a_0^2-a_0B+2Jv_0\\
c_3&=\frac{2(2a_0-B)}J\\
c_2&=\frac{5a_0^2+B(B-6a_0)+2Jv_0}{J^2}\\
c_1&=\frac{2(a_0-B)h2\_acc1}{J^3}\\
c_0&=\frac{h0\_acc1}{J^4}
\end{aligned}
$$

`h0_acc1` 为位置误差常数项经过缩放后的结果，即 $-2BJ^2(D_1(0)-p_d)$。这次四次方程一般具有完整的五项。由 $t_2\ge0$ 与 $x\le A$ 得到必要范围：

$$
\frac{B-a_0}{J}\le t\le\frac{A-a_0}{J}
$$

此候选在 `check()` 时传入 `set_limits=true`，因为合并后的 `t[2]` 结束时应直接到达 $B$。积分完成后 `a[3]=aMin`，使 `t[5]` 平台从准确的第二加速度极限开始。[S4]

### 4.6 三种位移方程的交点与时间根

四次方程的数学求解与轨迹积分之间的关系，可以通过位移函数与目标位移的交点建立直观理解。下图使用第 4.1 节的三个理论算例；横轴是待求解阶段时间，不是从轨迹开始累计的全局时间。

![三个候选的位移函数与目标位移交点](images/06-displacement-equation-roots.png)

对于 NONE，$D_N(t)=0.5t^3$，有效非零根为 0.8 s。对于 ACC0，初始速度为 0、目标速度为 1 m/s；对于 ACC1，初始速度为 1、目标速度为 0 m/s。两个候选分别得到：

$$
\begin{aligned}
D_0(t)&=2t^4-2t^3+2.5t^2+0.25\\
D_1(t)&=2t^4+2t^3+2.5t^2+2t+0.75
\end{aligned}
$$

当 $p_d=1.4453125$ m 时，ACC0 的 $t_2=0.75$ s，ACC1 的 $t_0=0.25$ s。还原阶段时间：

| 阶段 | NONE | ACC0 | ACC1 |
| --- | ---: | ---: | ---: |
| `t[0]` | 0.4 | 0.5 | 0.25 |
| `t[1]` | 0 | 0.625 | 0 |
| `t[2]` | 0.8 | 0.75 | 0.75 |
| `t[3]`、`t[4]` | 0 | 0 | 0 |
| `t[5]` | 0 | 0 | 0.625 |
| `t[6]` | 0.4 | 0.25 | 0.5 |
| 总时间 (s) | 1.6 | 2.125 | 2.125 |

ACC0 和 ACC1 的速度曲线互为时间反转。一种是从静止出发到达仍有速度的路径点，另一种是从运动中进入停止状态。此例用于区分两种平台形状，不是它们唯一的适用场景。

### 4.7 solve_quart_monic() 的接口与职责

三个多项式都是首一四次方程：

$$
P(t)=t^4+bt^3+ct^2+dt+e=0
$$

最高次项系数为 1，所以 `std::array<double, 4>` 只存储其余四个系数，从三次项到常数项依次排列。`roots::solve_quart_monic()` 使用辅助三次方程将一般四次方程分解为两个二次方程；辅助三次方程使用 Cardano 实数根式或三角函数法求解。若命中可以直接降阶的特殊结构，则不需要通用分解。[S6]

```mermaid
flowchart TD
    A["首一四次多项式"] --> B{"可直接降阶？"}
    B -->|是| C["零根、二次或立方根"]
    B -->|否| D["辅助三次方程"]
    D --> E["求辅助根并重构两个二次因式"]
    E --> F["两个二次方程求根"]
    F --> G["PositiveSet：非负实根"]
    C --> G
    G --> H["按时间范围筛选"]
    H --> I["Newton 修正与还原阶段时间"]
    I --> J["Profile::check"]
```

辅助变量的根不是轨迹时间。只有还原二次因式并求得原四次多项式的非负实根后，才可能成为时间候选。`PositiveSet<double, 4>` 使用固定容量数组，插入时拒绝负数，遍历时排序，但不执行去重。解析求根、韦达定理、Cardano 公式与 Ferrari 降阶法的完整数学推导属于独立的《一元四次方程求解原理》数学专题；本篇仅保留理解轨迹求解所需的接口与结果含义。

### 4.8 Newton 修正：根据位置误差调整阶段时间

解析求根得到的时间在精确数学意义上应满足方程，但有限精度运算会产生舍入误差。Newton（牛顿迭代法）通过当前函数值和导数提供局部修正量。对于位置残差 $F(t)=D(t)-p_d$，希望调整 $\Delta t$ 使残差为零。使用一阶局部近似：

$$
F(t+\Delta t)\approx F(t)+F'(t)\Delta t=0
$$

所以在导数非零时：

$$
\boxed{t_{\mathrm{new}}=t-\frac{F(t)}{F'(t)}}
$$

导数 $F'(t)$ 表示总位移对候选阶段时间的敏感度，不等同于轨迹在某一时刻的瞬时速度。位置残差除以这个导数，量纲为秒。

![Newton 切线将当前位移残差换算为时间修正量](images/07-newton-correction.png)

沿用 NONE 的 $p_d=0.256$ m 算例，$F(t)=0.5t^3-0.256$。为了说明原理，刻意选择初始估计 0.9 s（并非实际解析求根器的输出）。当前位置残差为 0.1085 m，导数为 1.215 m/s，因此第一次修正为：

$$
t_{\mathrm{new}}=0.9-\frac{0.1085}{1.215}\approx0.810699588\ \mathrm{s}
$$

蓝线是真实位置残差，橙色虚线是当前点的切线；切线的零点是新的时间估计，而不是直接到达真实根。得到新时间后可重新计算残差和导数，进一步提高精度。

三个候选的源码修正量具有不同代数形式。记 $F_N=D_N-p_d$，$P_0,P_1$ 为前述首一多项式：

| 候选 | `orig` | `deriv` |
| --- | --- | --- |
| NONE | $F_N(t)$ | $F_N'(t)$ |
| ACC0 | $J^2P_0(t)/t$ | $J^2P_0'(t)/t$ |
| ACC1 | $-J^3P_1(t)/2$ | $-J^3P_1'(t)/2$ |

NONE 直接使用位置残差及其导数：

$$
F_N'(t)=v_0+v_f-\frac{a_0^2+a_f^2}{2J}+\frac{H^2}{4Jt^2}+\frac{3Jt^2}{4}
$$

ACC0、ACC1 则使用等价的多项式残差与导数缩放形式。公共因子在 `orig/deriv` 中约掉，所以修正量仍然符合 Newton 公式。尤其 ACC0 的因子包含 $1/t$，`deriv` 是对 $P_0'(t)$ 进行同比例缩放，并不是对完整 `orig` 表达式直接求导。

### 4.9 为什么 Double Newton step 最多执行三次？

对于 NONE 和 ACC0，时间根通过范围筛选且 `t > DBL_EPSILON` 时，执行一次 `t -= orig / deriv`。ACC1 在相同的正时间条件下先执行一次修正，随后按照残差阈值最多增加两次修正：

```mermaid
flowchart TD
    A["ACC1 初始解析根，已通过时间范围筛选"] --> B{"t 大于 DBL_EPSILON？"}
    B -->|否| G["还原阶段时间并校验"]
    B -->|是| C["第一次 Newton 修正，重新计算 orig"]
    C --> D{"abs(orig) 大于 1e-9？"}
    D -->|否| G
    D -->|是| E["第二次 Newton 修正，重新计算 orig"]
    E --> F{"abs(orig) 大于 1e-9？"}
    F -->|否| G
    F -->|是| H["第三次 Newton 修正"]
    H --> G
```

虽然源码注释为 `Double Newton step`，实际最多可以执行三次。第一次使用 `t -= std::min(orig / deriv, t)`，使有限数值情况下的减量不会超过当前时间，避免此次修正直接得到负时间。后两次没有这一限制。`1e-9` 是 `orig` 的缩放残差阈值，不应直接解释为对所有轨迹统一的 $10^{-9}$ m 位置误差。

三个根处理循环均在还原全部阶段后调用 `check()`。若 `return_after_found` 为真，则首个有效候选立即返回；否则继续收集。时间范围仅在 Newton 前筛选，修正后的候选是否合法仍由最终校验决定。Newton 是局部方法，不能保证从任意初始值找到所有根，也不能保证有限次数内收敛，所以不能代替解析求根或最终轨迹校验。

## 5. two_step：特殊数值边界下的补充求解

此前三个主要函数已经覆盖基本的候选结构。但某些时间恰好为零、通用方程退化、根接近数值边界时，可能无法从普通解析候选得到有效轨迹。`position.hpp` 明确将四个 `two_step` 函数标记为 `Only for numerical issues, always return_after_found`。[S3]

这些函数只在主要候选全部失败后被调用，并在找到首个有效候选时返回。名称 `two_step` 不意味着内部所有候选都只有两个非零阶段。其职责是通过特殊形态的简化公式补充数值求解，而不是将普通短距离轨迹强制交由另一套规划器处理。

## 6. time_acc1_vel_two_step()：直接从初始加速度进入限速

```cpp
void PositionThirdOrderStep1::time_acc1_vel_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    profile->t[0] = 0;
    profile->t[1] = 0;
    profile->t[2] = a0/jMax;
    profile->t[3] = -(3*af_p4 - 8*aMin*(af_p3 - a0_p3) - 24*aMin*jMax*(a0*v0 - af*vf) + 6*af_af*(aMin*aMin - 2*jMax*vf) - 12*jMax*(2*aMin*jMax*pd + aMin*aMin*(vf + vMax) + jMax*(vMax*vMax - vf_vf) + aMin*a0*(a0_a0 - 2*jMax*(v0 + vMax))/jMax))/(24*aMin*jMax_jMax*vMax);
    profile->t[4] = -aMin/jMax;
    profile->t[5] = -(af_af/2 - aMin*aMin + jMax*(vMax - vf))/(aMin*jMax);
    profile->t[6] = profile->t[4] + af/jMax;

    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
        add_profile(profile);
    }
}
```

该函数是 `ACC1_VEL` 的特殊形式：第一段正 Jerk 消失，直接使用 `t[2]` 将已有的正加速度降至零。随后保留匀速平台及第二侧恒加速度平台。

![直接恢复加速度至零的 ACC1_VEL 与 VEL 特殊候选](images/08-velocity-two-step.png)

观察第一行：初始速度为 1.75 m/s，初始加速度为 1 m/s²，负 Jerk 持续 0.5 s 后恰好到达 2 m/s。加速度下降过程中速度仍然增加。

根据 $a(t)=a_0-Jt$：

$$
t_2=\frac{a_0}{J},\qquad v[3]=v_0+\frac{a_0^2}{2J}
$$

按候选构造的理论假设，若该速度恰好等于 $V$，普通 `ACC1_VEL` 的三角形加速公式就会退化为：

$$
u=\sqrt{\frac{a_0^2}{2J^2}+\frac{V-v_0}{J}}=\frac{a_0}{J},\qquad t_0=u-\frac{a_0}{J}=0
$$

这里以正方向且 $a_0\ge0$ 为前提。特殊函数省略了求这个根式的过程，直接使用 $t_2=a_0/J$。该边界关系不是源码中的独立等式判断，实际构造后统一进行 `check()`。`t[3]` 仍然来自 $t_3=(p_d-S_{\mathrm{start}}-S_{\mathrm{end}})/V$，后续 `t[4]`、`t[5]`、`t[6]` 使用第二加速度平台的常规公式。

图中第一行的理论算例采用 $V=2,A=1,B=-1,J=2,v_0=1.75,a_0=1,v_f=a_f=0,p_d=131/24$ m。时间为 `t={0,0,0.5,1,0.5,1.5,0.5}`，总时间 4 s。当前状态并未超限，与前置 BrakeProfile 修复初始超限的职责不同。普通候选也可能直接求出这条轨迹，因此算例仅说明特殊形态，不能据此断言实际一定执行此补充函数。

## 7. time_acc0_two_step()：四类第一加速度平台特殊候选

```cpp
void PositionThirdOrderStep1::time_acc0_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    // Two step
    {
        profile->t[0] = 0;
        profile->t[1] = (af_af - a0_a0 + 2*jMax*(vf - v0))/(2*a0*jMax);
        profile->t[2] = (a0 - af)/jMax;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Three step - Removed pf
    {
        profile->t[0] = (-a0 + aMax)/jMax;
        profile->t[1] = (a0_a0 + af_af - 2*aMax*aMax + 2*jMax*(vf - v0))/(2*aMax*jMax);
        profile->t[2] = (-af + aMax)/jMax;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Three step - Removed aMax
    {
        const double h0 = 3*(af_af - a0_a0 + 2*jMax*(v0 + vf));
        const double h2 = a0_p3 + 2*af_p3 + 6*jMax_jMax*pd + 6*(af - a0)*jMax*vf - 3*a0*af_af;
        const double h1 = std::sqrt(2*(2*h2*h2 + h0*(a0_p4 - 6*a0_a0*(af_af + 2*jMax*vf) + 8*a0*(af_p3 + 3*jMax_jMax*pd + 3*af*jMax*vf) - 3*(af_p4 + 4*af_af*jMax*vf + 4*jMax_jMax*(vf_vf - v0_v0))))) * std::abs(jMax) / jMax;
        profile->t[0] = (4*af_p3 + 2*a0_p3 - 6*a0*af_af + 12*jMax_jMax*pd + 12*(af - a0)*jMax*vf + h1)/(2*jMax*h0);
        profile->t[1] = -h1/(jMax*h0);
        profile->t[2] = (-4*a0_p3 - 2*af_p3 + 6*a0_a0*af + 12*jMax_jMax*pd - 12*(af - a0)*jMax*v0 + h1)/(2*jMax*h0);
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Three step - t=(aMax - aMin)/jMax
    {
        const double t = (aMax - aMin)/jMax;

        profile->t[0] = (-a0 + aMax)/jMax;
        profile->t[1] = (a0_a0 - af_af)/(2*aMax*jMax) + (vf - v0 + jMax*t*t)/aMax - 2*t;
        profile->t[2] = t;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = (af - aMin)/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }
}
```

该函数尝试以下四种候选，成功后立即返回。

| 源码注释 | 非零阶段 | 主要假设 |
| --- | --- | --- |
| `Two step` | `t[1]`、`t[2]` | 平台直接使用 $a_0$ |
| `Three step - Removed pf` | `t[0]`、`t[1]`、`t[2]` | 平台固定为 $A$，位置交给校验 |
| `Three step - Removed aMax` | `t[0]`、`t[1]`、`t[2]` | 平台未知，利用位置约束反求 |
| `Three step - t=(aMax - aMin)/jMax` | `t[0]`、`t[1]`、`t[2]`、`t[6]` | 合并中间 Jerk 阶段达到另一侧极限 |

![四种 ACC0 特殊候选的加速度形状](images/09-acc0-fallback-shapes.png)

图中所有候选使用相同的 $J=2$、加速度限制 ±1 m/s²，但初末速度、加速度与位移不同；时间分别由各自的边界条件决定。由于这四类结构存在不同的物理前提，不能用总时间直接判断哪个函数更优。

### 7.1 Two step：直接保持初始加速度

`t[0]=0`，第一平台加速度即 $a_0$，其后通过负 Jerk 将加速度变化到 $a_f$：

$$
t_2=\frac{a_0-a_f}{J}
$$

速度变化为：

$$
v_f-v_0=a_0t_1+\frac{a_0^2-a_f^2}{2J}
$$

解得：

$$
\boxed{t_1=\frac{a_f^2-a_0^2+2J(v_f-v_0)}{2a_0J}}
$$

该公式不使用 `pd`，两段时间已经完全由速度和加速度边界决定。只有积分得到的实际位移同时满足目标位置，才能通过 `check()`。当 $a_0=0$ 时该公式存在除零问题，因而不是通用求解方式。

对应图中第一行：$v_0=0,a_0=0.5,v_f=0.5625,a_f=0$，`t[1]=1,t[2]=0.25`，目标位移为 $0.3854166667$ m。

### 7.2 Three step - Removed pf：固定平台加速度

此时在两个 Jerk 阶段之间保留最大加速度平台：

$$
t_0=\frac{A-a_0}{J},\qquad t_2=\frac{A-a_f}{J}
$$

由速度约束：

$$
v_f-v_0=\frac{A^2-a_0^2}{2J}+At_1+\frac{A^2-a_f^2}{2J}
$$

得到：

$$
\boxed{t_1=\frac{a_0^2+a_f^2-2A^2+2J(v_f-v_0)}{2AJ}}
$$

这与速度接口的恒加速度平台求解具有相同的运动学结构。`Removed pf` 表示时间方程没有使用位置约束，并不表示放弃目标位置要求：`Profile::check()` 仍然检查末端位置。

例如 $v_0=0,v_f=1,a_0=a_f=0,A=1,J=2$，得到三段时间均为 0.5 s，积分位移为 0.75 m。只有当前目标位置与该位移相符（考虑数值容差），候选才成立。

### 7.3 Three step - Removed aMax：反求平台加速度

相比前一分支，不再强制平台加速度等于 $A$，而是将其设为未知量 $x$，保留三个阶段：正 Jerk、恒加速度、负 Jerk。加速度关系为：

$$
t_0=\frac{x-a_0}{J},\qquad t_2=\frac{x-a_f}{J}
$$

速度约束为：

$$
v_f-v_0=\frac{x^2-a_0^2}{2J}+xt_1+\frac{x^2-a_f^2}{2J}
$$

定义：

$$
K=v_f-v_0+\frac{a_0^2+a_f^2}{2J}
$$

在 $x\ne0$ 时：

$$
\boxed{t_1=\frac Kx-\frac xJ}
$$

三个阶段时间均表示为平台加速度 $x$ 的函数。继续对位置积分：

$$
\begin{aligned}
D(x)&=S(v_0,a_0,J,t_0)+S(v[1],x,0,t_1)+S(v[2],x,-J,t_2)\\
&=L\left(\frac xJ+\frac Kx\right)+C
\end{aligned}
$$

其中：

$$
\begin{aligned}
L&=\frac{v_0+v_f}{2}+\frac{a_f^2-a_0^2}{4J}\\
C&=-\frac{a_0v_0+a_fv_f}{J}+\frac{a_0^3-a_f^3}{3J^2}
\end{aligned}
$$

使用 $D(x)=p_d$，并在 $x\ne0$ 时乘以 $x$：

$$
\boxed{\frac LJx^2+(C-p_d)x+LK=0}
$$

因此该分支的复杂公式来自一个二次方程，而不是四次方程。

进一步令 $M=(p_d-C)/L$（要求 $L\ne0$），则 $M=x/J+K/x$，而 $t_1=K/x-x/J$。利用平方差：

$$
t_1^2=M^2-\frac{4K}{J}
$$

源码中的 `h0=12JL`，`h1` 的平方等于 $(Jh0)^2(M^2-4K/J)$；通过 `t[1]=-h1/(jMax*h0)` 选择一组候选，然后根据 $x/J=(M-t_1)/2$ 得到其他阶段时间。`h2/(J*h0)=M/2-a_0/J`。这就建立了 `h0`、`h1`、`h2` 与二次方程之间的对应关系，而无需将源码长式作为独立公式记忆。该函数仅构造其中一组时间，不是显式遍历两个二次根。

以降低倒车速度为例：$v_0=-1,v_f=-0.28,a_0=a_f=0,p_d=-0.832$ m，$J=2,A=1,B=-1$。得到：

$$
x^2-2.6x+1.44=0
$$

![Removed aMax 的二次方程根与合法运动曲线](images/10-removed-amax-roots.png)

两个数学根分别为 $x=0.8$ 和 $x=1.8$ m/s²。较小根对应 $t_0=t_2=0.4$ s、$t_1=0.5$ s，速度始终为负但绝对值下降，积分终态满足目标；较大根超过加速度上限，并会产生负平台时间。选择平台加速度并不意味着放宽加速度限制，仍然需要完整校验。对于 $L=0$ 等使公式分母退化的边界，不能保证本候选有效。

### 7.4 Three step - t=(aMax - aMin)/jMax：直接取时间边界

这一分支对应普通 ACC0 的特殊边界。合并后的 `t[2]` 直接使加速度从 $A$ 变化到 $B$，随后立即以正 Jerk 恢复到目标加速度；不保持第二平台。

$$
\boxed{t=\frac{A-B}{J}}
$$

之前 ACC0 的通用速度公式为：

$$
t_1=\frac HA-2t+\frac JA t^2,\qquad H=\frac{a_0^2-a_f^2}{2J}+v_f-v_0
$$

将边界值直接代入即可确定全部阶段时间，不需要四次方程求根。最终由 `check()` 验证位置条件。图中第四行对应 $v_0=0,v_f=0.5,a_0=a_f=0$、$t_0=t_1=t_6=0.5$ s、$t_2=1$ s，目标位移为 1.5 m。

四个分支都调用 `check<ControlSigns::UDDU, ReachedLimits::ACC0>()`，但 `Two step` 与 `Removed aMax` 的平台加速度不一定等于 `aMax`。在这些补充候选中，`ReachedLimits::ACC0` 更准确的作用是选择第一加速度平台存在的校验类别，`check()` 要求 `t[1]` 存在并检查边界与终态，并未强制 `a[1] == aMax`。[S4]

## 8. time_vel_two_step()：直接恢复初始加速度的两种方式

```cpp
void PositionThirdOrderStep1::time_vel_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    const double h1 = std::sqrt(af_af/(2*jMax_jMax) + (vMax - vf)/jMax);

    // Four step
    {
        // Solution 3/4
        profile->t[0] = -a0/jMax;
        profile->t[1] = 0;
        profile->t[2] = 0;
        profile->t[3] = (af_p3 - a0_p3)/(3*jMax_jMax*vMax) + (a0*v0 - af*vf + (af_af*h1)/2)/(jMax*vMax) - (vf/vMax + 1.0)*h1 + pd/vMax;
        profile->t[4] = h1;
        profile->t[5] = 0;
        profile->t[6] = h1 + af/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }


    // Four step
    {
        profile->t[0] = 0;
        profile->t[1] = 0;
        profile->t[2] = a0/jMax;
        profile->t[3] = (af_p3 - a0_p3)/(3*jMax_jMax*vMax) + (a0*v0 - af*vf + (af_af*h1 + a0_p3/jMax)/2)/(jMax*vMax) - (v0/vMax + 1.0)*a0/jMax - (vf/vMax + 1.0)*h1 + pd/vMax;
        profile->t[4] = h1;
        profile->t[5] = 0;
        profile->t[6] = h1 + af/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }
}
```

两个分支均保留匀速阶段，第二侧是没有恒加速度平台的减速结构。与 `time_acc1_vel_two_step()` 相比，第二侧 `t[5]=0`，且第一侧多了一种从负初始加速度恢复至零的可能。

![两种 VEL 退化候选与 ACC1_VEL 形状对照](images/08-velocity-two-step.png)

观察第二、第三行，区别仅在第一阶段的 Jerk 符号和初始状态：

| 正方向候选 | 初始加速度 | 第一个非零阶段 | 加速度归零时的速度 |
| --- | --- | --- | --- |
| 第一种 | $a_0<0$ | `t[0]`，正 Jerk | $v_0-a_0^2/(2J)$ |
| 第二种 | $a_0>0$ | `t[2]`，负 Jerk | $v_0+a_0^2/(2J)$ |

第一种由 $a_0+Jt_0=0$ 得到 $t_0=-a_0/J$。如果恢复到零时恰好处于速度极限 $V$，理论上要求 $v_0=V+a_0^2/(2J)$。因此这是初始速度超出当前方向速度上限、但已有负加速度使速度降低的特殊边界，不能视为允许超速的正常运动。实际进入主体轨迹前还要结合 BrakeProfile 的处理。

第二种由 $a_0-Jt_2=0$ 得到 $t_2=a_0/J$，要求恢复到零时的速度为 $v_0+a_0^2/(2J)=V$，与上一节第一侧相同。

两种结构的第二侧均使用：

$$
h_1=\sqrt{\frac{a_f^2}{2J^2}+\frac{V-v_f}{J}},\qquad t_4=h_1,\quad t_5=0,\quad t_6=h_1+\frac{a_f}{J}
$$

因此 `h1` 就是普通 VEL 的 `t_acc1`。中间 `t[3]` 仍由位移关系反求，只是第一阶段的符号不同，导致起始位移展开式不同。图示两条 VEL 候选取 $v_f=1.875,a_f=0,V=2,A=1,B=-1,J=2$，均有 $t_3=1$、$t_4=t_6=0.25$ s；第一种 $v_0=2.25,a_0=-1,p_d=385/96$ m，第二种 $v_0=1.75,a_0=1,p_d=377/96$ m。两条理论运动的总时长均为 2 s。

## 9. time_none_two_step()：两个或一个 Jerk 阶段

```cpp
void PositionThirdOrderStep1::time_none_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    // Two step
    {
        const double h0 = std::sqrt((a0_a0 + af_af)/2 + jMax*(vf - v0)) * std::abs(jMax) / jMax;
        profile->t[0] = (h0 - a0)/jMax;
        profile->t[1] = 0;
        profile->t[2] = (h0 - af)/jMax;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Single step
    {
        profile->t[0] = (af - a0)/jMax;
        profile->t[1] = 0;
        profile->t[2] = 0;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }
}
```

### 9.1 Two step：只有第一切换加速度未知

仅保留 `t[0]`、`t[2]` 时，两个阶段分别使用 $+J$ 和 $-J$。与通用 NONE 不同，末尾 `t[6]` 被取消，所以只有一个切换加速度 $x$。

$$
t_0=\frac{x-a_0}{J},\qquad t_2=\frac{x-a_f}{J}
$$

利用速度积分：

$$
v_f-v_0=\frac{x^2-a_0^2}{2J}+\frac{x^2-a_f^2}{2J}
$$

解得：

$$
x^2=\frac{a_0^2+a_f^2}{2}+J(v_f-v_0)
$$

`h0` 取平方根，再乘以 `std::abs(jMax)/jMax`，即 $J$ 的符号。正方向选择非负切换加速度，反方向选择非正切换加速度；这只是当前候选的构造策略，不保证选择的根一定合法。

### 9.2 Single step：仅保留第一 Jerk 阶段

只剩一个恒 Jerk 阶段时，$t_0=(a_f-a_0)/J$，其余时间为零。终态必须满足：

$$
\begin{aligned}
a_f&=a_0+Jt_0\\
v_f&=v_0+a_0t_0+\frac{Jt_0^2}{2}\\
p_d&=v_0t_0+\frac{a_0t_0^2}{2}+\frac{Jt_0^3}{6}
\end{aligned}
$$

第一个等式直接决定时间，另外两个等式交由 `check()` 校验。

![两个或一个 Jerk 阶段的速度、加速度曲线](images/11-none-fallback.png)

图中 Two step 采用 $v_0=-1,v_f=-0.68,a_0=a_f=0,J=2$，得到 $x=0.8$、$t_0=t_2=0.4$ s、位移为 -0.672 m，表示倒车速度的绝对值降低。Single step 采用静止起步、$a_f=1,J=2$，得到 $t_0=0.5$ s、$v_f=0.25$ m/s、$p_d=1/24$ m。两种情况都不使用 `pd` 求时间，目标位移只能由终态校验确认。

## 10. time_all_single_step()：零限制条件下的单阶段运动

`time_all_single_step()` 与上节的 Single step 有本质区别：上节仍使用非零恒定 Jerk 改变加速度，而此处传给 `check()` 的 Jerk 为 0.0，采用恒加速度运动。它只在 `get_profile()` 检测到最大 Jerk 或一侧加速度限制精确为零时进入。[S2]

```cpp
bool PositionThirdOrderStep1::time_all_single_step(Profile* profile, double vMax, double vMin, double aMax, double aMin, double) const {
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
        const double q = std::sqrt(2*a0*pd + v0_v0);

        // Solution 1
        profile->t[3] = (-v0 + q) / a0;
        if (profile->t[3] >= 0.0 && profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }

        // Solution 2
        profile->t[3] = -(v0 + q) / a0;
        if (profile->t[3] >= 0.0 && profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }

    } else if (std::abs(v0) > DBL_EPSILON) {
        profile->t[3] = pd / v0;
        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }

    } else if (std::abs(pd) < DBL_EPSILON) {
        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}
```

Jerk 为零时加速度不能变化，所以该函数首先拒绝初末加速度不同的情况，随后清零全部时间，并尝试三种结构。

### 10.1 恒加速度：通过位移方程求两个时间根

当初始加速度非零时，$p_d=v_0t+a_0t^2/2$。求解一元二次方程得到：

$$
\boxed{t=\frac{-v_0\pm\sqrt{v_0^2+2a_0p_d}}{a_0}}
$$

位置方程可能存在两个非负根，但两个时刻的终速度不同，因此两个候选还要分别进行 `check()`。

例如机器人初始速度 -1 m/s、恒定加速度 +1 m/s²、目标位移 -0.375 m，运动到 1 s 时速度过零并换向，随后可能第二次经过相同位置。

![恒加速度运动经过同一位置两次而速度不同](images/12-single-step-position-roots.png)

| 时间 | 位移 | 速度 |
| ---: | ---: | ---: |
| 0.5 s | -0.375 m | -0.5 m/s |
| 1.5 s | -0.375 m | +0.5 m/s |

在该算例中，源码的 Solution 1 首先尝试 1.5 s；如果目标速度为 -0.5 m/s，终态速度校验不通过，继续尝试 Solution 2 的 0.5 s。相同位置不代表相同运动状态。

### 10.2 恒速度与静止

初始加速度为零（按源码 epsilon 判断）、初始速度非零时，使用 $t=p_d/v_0$，并检查终态和阶段时间。初始速度与加速度均近似为零、目标位移也近似为零时，则使用已经清零的阶段时间进行校验，尝试构造零时长轨迹。

这三个分支都把唯一的非零时间存储到 `t[3]`，并使用 `ReachedLimits::NONE`。不能根据数组下标 `t[3]` 推断一定是匀速运动；本函数允许加速度非零，且不使用带 `VEL` 的强制归零分支。

需要区分物理条件与库实现策略：最大 Jerk 为零确实意味着加速度不能变化；某一侧加速度限制为零时使用恒加速度求解，则是本版本的特殊处理，并不意味着所有仅有单侧加速度约束的物理系统都必须保持恒定加速度。

## 11. get_profile()：候选搜索、正反方向与 Block 构建

前面的计算函数分别负责特定形态的候选。`get_profile()` 负责根据边界状态决定实际搜索次序、保存有效候选并生成最短时间与不可行时间区间。[S2][S3]

### 11.1 候选数组与 add_profile()

`include/ruckig/position.hpp` 中定义了固定大小的候选数组和迭代器：[S3]

```cpp
// Max 5 valid profiles + 1 for probing
std::array<Profile, 6> valid_profiles;
using ProfileIter = decltype(valid_profiles)::iterator;
```

数组设计上最多保存 5 个有效候选，另一个用于尝试新候选。候选求解直接写入迭代器指向的槽位，校验成功后执行：

```cpp
inline void add_profile(ProfileIter& profile) const {
    const auto prev_profile = profile;
    ++profile;
    profile->set_boundary(*prev_profile);
}
```

`add_profile()` 不需要复制已经存储在当前槽位的完整轨迹，只需要将迭代器移至下一槽位，并复制相同的起始、目标及前置修正信息。`Profile::set_boundary(const Profile&)` 的完整实现如下：[S4]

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

这里复制的是前一候选的初始状态与目标状态，不是以前一候选的终态作为新的起点。若校验失败，迭代器不移动，下一个候选可以复用当前槽位。`profile > start` 表示至少已有一个有效候选，`std::distance(start, profile)` 即有效候选数。

### 11.2 完整搜索函数

```cpp
bool PositionThirdOrderStep1::get_profile(const Profile& input, Block& block) {
    // Zero-limits special case
    if (_jMax == 0.0 || _aMax == 0.0 || _aMin == 0.0) {
        auto& p = block.p_min;
        p.set_boundary(input);

        if (time_all_single_step(&p, _vMax, _vMin, _aMax, _aMin, _jMax)) {
            block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
            if (std::abs(v0) > DBL_EPSILON || std::abs(a0) > DBL_EPSILON) {
                block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
            }
            return true;
        }
        return false;
    }

    const ProfileIter start = valid_profiles.begin();
    ProfileIter profile = start;
    profile->set_boundary(input);

    if (std::abs(vf) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        const double vMax = (pd >= 0) ? _vMax : _vMin;
        const double vMin = (pd >= 0) ? _vMin : _vMax;
        const double aMax = (pd >= 0) ? _aMax : _aMin;
        const double aMin = (pd >= 0) ? _aMin : _aMax;
        const double jMax = (pd >= 0) ? _jMax : -_jMax;

        if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(pd) < DBL_EPSILON) {
            time_all_none_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax, true);

        } else {
            // There is no blocked interval when vf==0 && af==0, so return after first found profile
            time_all_vel(profile, vMax, vMin, aMax, aMin, jMax, true);
            if (profile > start) { goto return_block; }
            time_all_none_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax, true);
            if (profile > start) { goto return_block; }
            time_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax, true);
            if (profile > start) { goto return_block; }

            time_all_vel(profile, vMin, vMax, aMin, aMax, -jMax, true);
            if (profile > start) { goto return_block; }
            time_all_none_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax, true);
            if (profile > start) { goto return_block; }
            time_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax, true);
        }

    } else {
        time_all_none_acc0_acc1(profile, _vMax, _vMin, _aMax, _aMin, _jMax, false);
        time_all_none_acc0_acc1(profile, _vMin, _vMax, _aMin, _aMax, -_jMax, false);
        time_acc0_acc1(profile, _vMax, _vMin, _aMax, _aMin, _jMax, false);
        time_acc0_acc1(profile, _vMin, _vMax, _aMin, _aMax, -_jMax, false);
        time_all_vel(profile, _vMax, _vMin, _aMax, _aMin, _jMax, false);
        time_all_vel(profile, _vMin, _vMax, _aMin, _aMax, -_jMax, false);
    }

    if (profile == start) {
        time_none_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_none_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
        if (profile > start) { goto return_block; }
        time_acc0_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_acc0_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
        if (profile > start) { goto return_block; }
        time_vel_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_vel_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
        if (profile > start) { goto return_block; }
        time_acc1_vel_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_acc1_vel_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
    }

return_block:
    return Block::calculate_block(block, valid_profiles, std::distance(start, profile));
}
```

### 11.3 零限制特殊处理

当 `_jMax == 0.0 || _aMax == 0.0 || _aMin == 0.0` 时，直接使用 `block.p_min` 存放 `time_all_single_step()` 的结果。成功后，最短运动时间由主轨迹时长加上 `brake.duration` 与 `accel.duration` 得到。如果初始速度或初始加速度非零，直接构造 `block.a=Interval(t_min, infinity)`。[S2]

例如以固定速度 1 m/s 前进 2 m，唯一符合目标位置的运动时间为 2 s。无法为了同步而将同一恒速度运动任意延长到 3 s。在 `Block::is_blocked()` 的严格区间比较下，小于 `t_min` 的时间及大于 `t_min` 的有限时间均不可行，`t_min` 自身保留。若初末均静止且无需位移，零限制分支则不新增这个无穷区间，可保持静止。[S7]

### 11.4 目标速度和目标加速度均近似为零

先按目标位移 `pd` 决定优先搜索方向。若 $p_d\ge0$，先使用原方向的限制；若 $p_d<0$，先交换速度和加速度两侧极限，并反转 Jerk 参数：

| 参数 | 正方向 | 反方向 |
| --- | --- | --- |
| `vMax` | `_vMax` | `_vMin` |
| `vMin` | `_vMin` | `_vMax` |
| `aMax` | `_aMax` | `_aMin` |
| `aMin` | `_aMin` | `_aMax` |
| `jMax` | `_jMax` | `-_jMax` |

反方向调用继续使用 `ControlSigns::UDDU`，但 Jerk 参数为负，所以实际序列符号反转。搜索方向指候选的 Jerk、加速度结构方向，不意味着整个过程中速度必然同号。前述倒车算例已经说明正方向 UDDU 候选也可以描述全程负速度的运动。

如果初始速度、加速度及位移也都近似为零，只先尝试 `time_all_none_acc0_acc1(..., true)`，无有效候选时仍会进入后面的 `two_step` 补充搜索。普通目标静止场景则遵循以下实际次序：

```mermaid
flowchart TD
    A["pd 决定优先搜索方向"] --> B["time_all_vel"]
    B -->|无有效候选| C["time_all_none_acc0_acc1"]
    C -->|无有效候选| D["time_acc0_acc1"]
    D -->|无有效候选| E["交换方向"]
    E --> F["反方向 time_all_vel"]
    F -->|无有效候选| G["反方向 time_all_none_acc0_acc1"]
    G -->|无有效候选| H["反方向 time_acc0_acc1"]
    B -->|有效| I["构建 Block"]
    C -->|有效| I
    D -->|有效| I
    F -->|有效| I
    G -->|有效| I
    H -->|有效| I
    H -->|无有效候选| J["two_step 补充搜索"]
```

源码注释指出 `vf==0 && af==0` 时不存在额外的 blocked interval。终态为静止时，在普通非零限制的模型中，可通过在终点等待等方式延长轨迹时间而不改变目标状态。因此本实现采用优先方向及候选次序，找到首个有效候选就结束；这里的依据是算法设计中的候选搜索顺序和终态性质，而不是简单地认为任意候选都一定是最优轨迹。[S2]

### 11.5 目标速度或目标加速度非零

当目标仍有速度或加速度时，不能任意在目标状态等待，不保证任意大于最短时间的总时长都存在可行轨迹。因此需要收集能够确定不可行时间区间边界的有效极值候选。下图仅说明三类时间可行性的区间结构，不使用实际算例的数值尺度。

![零限制、静止终态及非零终态的时间可行性区间对比](images/13-time-feasibility.png)

普通限制且终态静止时，最短时长右侧没有额外的不可行区间；非零终态则可能出现区间 a、b，其端点由有效极值候选提供。图示两个区间仅为概念示意，实际可能没有区间、只有一个区间或有两个区间。源码按函数为单位分别搜索正方向、反方向：

```mermaid
flowchart TD
    A["非零终态"] --> B["NONE/ACC0/ACC1 正方向"]
    B --> C["NONE/ACC0/ACC1 反方向"]
    C --> D["ACC0_ACC1 正方向"]
    D --> E["ACC0_ACC1 反方向"]
    E --> F["VEL 正方向"]
    F --> G["VEL 反方向"]
    G --> H{"有效候选数为零？"}
    H -->|否| I["Block::calculate_block"]
    H -->|是| J["two_step 补充搜索"]
```

此处前两个主要求解函数使用 `return_after_found=false`，保留多个有效根。`time_all_vel()` 虽然同样接收 `false`，但函数内部并不使用该参数，每个方向仍只保存首个有效 VEL 候选。这也解释了第 3 节两个速度根与第 4 节多个时间根为何有必要被收集，而不是统一只保留第一个根。

### 11.6 补充候选与最终返回

仅在 `profile == start` 时进入补充搜索，依次调用 `time_none_two_step()`、`time_acc0_two_step()`、`time_vel_two_step()`、`time_acc1_vel_two_step()`；每个函数依次尝试原方向和反方向，只要找到一个有效候选就进入最终 Block 构建。这里的顺序与源码文件中的函数定义顺序不同。

最终执行 `Block::calculate_block(block, valid_profiles, std::distance(start, profile))`，将候选数组及有效候选数量交给 `Block`。其接口输出包括：[S7]

| 成员 | 含义 |
| --- | --- |
| `p_min` | 最短时间对应的 Profile |
| `t_min` | 最短时长，包含前置及后置修正时长 |
| `a` | 可选的一个不可行时间区间 |
| `b` | 可选的第二个不可行时间区间 |

`Block::calculate_block()` 在只有一个候选时直接保存该 Profile；多候选时会根据候选数量、时长及方向处理最短时间和区间边界，并对部分数值重复情况进行处理。没有有效候选或候选集合无法构建合法 Block 时返回 `false`。这里不展开区间配对规则，相关机制留待 Block 专题。

通过上述各函数，三阶位置 Step1 完成从运动边界到有效候选、最短时间及同步时间可行性的计算。下一阶段接收指定的同步时间进行轨迹求解；本阶段没有直接执行多轴同步，也没有直接下发运动控制指令。

## 资料来源

### [S1] Ruckig 目标计算器

- 版本：`14c9814ff00e683daa3877028b422411d2264653`。
- 定位：[include/ruckig/calculator_target.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator_target.hpp#L275-L312)，前置修正 finalize、三阶位置 Step1 构造与 `get_profile()` 调用。
- 使用位置：第 1 节。
- 支撑内容：真实调用入口、边界参数来源、控制接口与轨迹阶数选择及失败处理衔接。

### [S2] Ruckig 三阶位置 Step1 实现

- 版本：与 [S1] 相同。
- 定位：[src/ruckig/position_third_step1.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/position_third_step1.cpp)，构造函数、第 25～284 行的三组主要求解函数、第 287～443 行的四个补充候选、第 445～564 行的零限制与候选组织函数。
- 使用位置：第 1～11 节。
- 支撑内容：全文核心源码、阶段时间公式、三类四次多项式、Newton 修正流程、特殊候选以及实际搜索顺序。正文数学推导由分段运动学关系展开得到，非上游注释。

### [S3] Ruckig 三阶位置求解器声明

- 版本：与 [S1] 相同。
- 定位：[include/ruckig/position.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/position.hpp#L10-L52)，`PositionThirdOrderStep1`。
- 使用位置：第 1、5、11 节。
- 支撑内容：成员数据、候选数组容量、补充候选的数值用途与 `add_profile()` 边界复制。

### [S4] Ruckig Profile 运动校验

- 版本：与 [S1] 相同。
- 定位：[include/ruckig/profile.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/profile.hpp)，`Profile`、三阶位置 `check()`、`set_boundary()`。
- 使用位置：第 1～11 节。
- 支撑内容：数组索引、Jerk 序列、积分式、平台时长条件、极限显式赋值、边界与终态校验。

### [S5] Ruckig 前置制动修正

- 版本：与 [S1] 相同。
- 定位：[include/ruckig/brake.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/brake.hpp)，`BrakeProfile::finalize()`。
- 使用位置：第 1、6、8 节。
- 支撑内容：前置制动阶段修正主轨迹起始状态，以及制动与主体候选的职责边界。

### [S6] Ruckig 求根实现

- 版本：与 [S1] 相同。
- 定位：[include/ruckig/roots.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/roots.hpp)，`Set`、`PositiveSet`、`solve_resolvent()`、`solve_quart_monic()`。
- 使用位置：第 4 节。
- 支撑内容：首一四次方程系数布局、辅助三次方程分解、实根计算和非负根存储策略。

### [S7] Ruckig 时间可行性描述

- 版本：与 [S1] 相同。
- 定位：[include/ruckig/block.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/block.hpp)，`Block::calculate_block()`、`Block::is_blocked()`。
- 使用位置：第 11 节。
- 支撑内容：最短时间、候选计数、不允许区间及输出语义。

### [S8] 理论运动曲线与数学算例

- 定位：正文各节给出的边界条件、阶段时间、分段积分公式与多项式。
- 使用位置：第 2～4、6～11 节。
- 支撑内容：所有数值曲线由对应数学函数或恒定 Jerk 分段积分确定性绘制，用于解释候选结构与数学关系；时间可行性图为区间结构示意。均不是实际设备测量或完整求解器运行结果。
