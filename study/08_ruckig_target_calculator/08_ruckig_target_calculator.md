<meta name="referrer" content="no-referrer" />

# Ruckig 多轴时间同步：TargetCalculator 调度与 Step2

> 摘要：结合 TargetCalculator 源码与多轴运动算例，解释 Brake、Step1、Block 的衔接、同步时间选择、Continuous 与 Discrete、四种同步模式及 Step2 的轨迹复用与重新求解。

[TOC]

Ruckig 是在线轨迹生成（Online Trajectory Generation，OTG）库，可以在速度、加速度和 Jerk（加加速度）限制下生成运动轨迹。单轴 Step1 已经能够求出最快的运动轨迹，但两个轴的最短时间不同，如果需要同时到达目标，就必须确定一个共同的运动时间，再对较快的轴进行重新规划。`TargetCalculator` 负责组织这一过程，它连接 Brake、Step1、Block 和 Step2，最终输出供控制循环采样的 `Trajectory`。[S1][S2]

## 1. TargetCalculator 从哪里进入？

直接调用 `Ruckig::calculate()` 可以生成一条完整的轨迹。在线控制时，`Ruckig::update()` 在需要重新规划时也会调用 `calculate()`。

`include/ruckig/ruckig.hpp` 中的计算入口如下，本文的源码节选遵循 MIT 许可。[S2][S10]

```cpp
Result calculate(const InputParameter<DOFs, CustomVector>& input,
                 Trajectory<DOFs, CustomVector>& trajectory,
                 bool& was_interrupted) {
    if (!validate_input<throw_error>(input, false, true)) {
        return Result::ErrorInvalidInput;
    }

    return calculator.template calculate<throw_error>(
        input, trajectory, delta_time, was_interrupted);
}
```

输入校验通过后，`Calculator::calculate()` 将普通起点到终点的轨迹计算交给 `TargetCalculator::calculate()`。其主要流程如下：

```mermaid
flowchart TD
    A["Ruckig::calculate()"] --> B["TargetCalculator::calculate()"]
    B --> C["逐轴计算 Brake 与 Step1"]
    C --> D["得到各轴 Block"]
    D --> E{"单轴、连续时长且无外部最小时长？"}
    E -->|是| R["返回已有轨迹"]
    E -->|否| F["synchronize()：选择同步时间"]
    F --> G["处理独立轴及总时长"]
    G --> H["尝试 Phase 相位同步"]
    H -->|满足直接返回条件| R
    H -->|仍需同步| I["逐轴复用轨迹或执行 Step2"]
    I --> R
```

| 模块 | 负责解决什么问题？ |
| --- | --- |
| Brake | 当前速度或加速度超限时，怎样修正主体轨迹的起点？ |
| Step1 | 单个轴最快需要多长时间？ |
| Block | 最短时间之后，哪些时间仍然不可行？ |
| `synchronize()` | 多个轴应该选择哪个共同时间？ |
| Step2 | 如何让某个轴在指定时间内达到目标？ |
| Trajectory | 如何保存轨迹并查询运动状态？ |

这里的计算并不是每调用一次 `calculate()` 就让电机运动一个控制周期。它计算的是整条轨迹，后续才会按照控制周期查询位置、速度和加速度。

## 2. TargetCalculator 的成员与输入配置

### 2.1 每个自由度保存哪些数据？

`include/ruckig/calculator_target.hpp` 中与同步有关的成员如下。DoF（Degree of Freedom，自由度）在此可理解为一个独立受控的运动轴。[S1]

```cpp
template<class T>
using Vector = CustomVector<T, DOFs>;

template<class T>
using StandardVectorIntervals = StandardSizeVector<T, DOFs, 3*DOFs+1>;

constexpr static double eps {std::numeric_limits<double>::epsilon()};
constexpr static bool return_error_at_maximal_duration {true};

Vector<double> new_phase_control, pd;

StandardVectorIntervals<double> possible_t_syncs;
StandardVectorIntervals<size_t> idx;

StandardVector<Block, DOFs> blocks;

StandardVector<double, DOFs> inp_min_velocity, inp_min_acceleration;
StandardVector<ControlInterface, DOFs> inp_per_dof_control_interface;
StandardVector<Synchronization, DOFs> inp_per_dof_synchronization;
```

| 成员 | 含义 |
| --- | --- |
| `blocks[dof]` | 各轴 Step1 的最短轨迹及不可行时间区间 |
| `possible_t_syncs` | 可供选择的同步时间 |
| `idx` | 时间候选的排序索引 |
| `inp_min_velocity` | 各轴有效速度下限 |
| `inp_min_acceleration` | 各轴有效加速度下限 |
| `inp_per_dof_control_interface` | 各轴实际使用 Position 或 Velocity 接口 |
| `inp_per_dof_synchronization` | 各轴实际使用的同步方式 |
| `pd`、`new_phase_control` | Phase 相位同步所用的位移及控制量 |

为什么同步时间容器的容量是 `3*DOFs+1`？每个轴的 Block 最多提供三个时间：最短时间 `t_min`、不可行区间 `a.right`、不可行区间 `b.right`。另外还可以设置一个 `minimum_duration`，所以 N 个轴最多需要 `3*N+1` 个候选。这里的 3 不是三阶轨迹的阶数。

### 2.2 固定自由度与动态自由度

TargetCalculator 有固定自由度构造函数，也有运行时指定自由度的构造函数：[S3]

```cpp
template<size_t D = DOFs,
         typename std::enable_if<(D >= 1), int>::type = 0>
explicit TargetCalculator()
    : degrees_of_freedom(DOFs) { }

template<size_t D = DOFs,
         typename std::enable_if<(D == 0), int>::type = 0>
explicit TargetCalculator(size_t dofs)
    : degrees_of_freedom(dofs) {

    blocks.resize(dofs);
    inp_min_velocity.resize(dofs);
    inp_min_acceleration.resize(dofs);
    inp_per_dof_control_interface.resize(dofs);
    inp_per_dof_synchronization.resize(dofs);
    new_phase_control.resize(dofs);
    pd.resize(dofs);
    possible_t_syncs.resize(3*dofs+1);
    idx.resize(3*dofs+1);
}
```

对应的标准容器类型定义在 `utils.hpp`：

```cpp
template<class T, size_t DOFs>
using StandardVector = typename std::conditional<DOFs >= 1,
    std::array<T, DOFs>, std::vector<T>>::type;

template<class T, size_t DOFs, size_t SIZE>
using StandardSizeVector = typename std::conditional<DOFs >= 1,
    std::array<T, SIZE>, std::vector<T>>::type;
```

| 方式 | 使用的默认容器 | 特点 |
| --- | --- | --- |
| `Ruckig<2>` | `std::array` | 编译时已经确定为两个自由度 |
| `Ruckig<0>` | `std::vector` | 构造时根据实际自由度分配空间 |

例如左右轮始终只有两个自由度的微控制器（MCU）底盘，可以采用固定自由度模式，减少上述动态容器的内存分配。动态自由度构造时还会将 `blocks`、速度与加速度下限容器等调整为实际自由度数量，并将 `possible_t_syncs` 与 `idx` 调整为 `3*dofs+1`。这只是上述容器的区别，不代表整个库在任何配置下均没有动态内存操作。

### 2.3 calculate() 的逐轴循环

`TargetCalculator::calculate()` 的参数如下：[S1]

```cpp
template<bool throw_error>
Result calculate(const InputParameter<DOFs, CustomVector>& inp,
                 Trajectory<DOFs, CustomVector>& traj,
                 double delta_time, bool& was_interrupted)
```

| 参数 | 含义 |
| --- | --- |
| `inp` | 当前状态、目标状态、运动限制与同步配置 |
| `traj` | 最终写入的轨迹对象 |
| `delta_time` | 配置的控制周期，例如 0.01 s |
| `was_interrupted` | 是否中断计算的输出标志 |

`calculate()` 首先遍历各个自由度。每轮循环执行以下配置赋值：

```cpp
auto& p = traj.profiles[0][dof];

inp_min_velocity[dof] = inp.min_velocity
    ? inp.min_velocity.value()[dof] : -inp.max_velocity[dof];
inp_min_acceleration[dof] = inp.min_acceleration
    ? inp.min_acceleration.value()[dof] : -inp.max_acceleration[dof];
inp_per_dof_control_interface[dof] = inp.per_dof_control_interface
    ? inp.per_dof_control_interface.value()[dof] : inp.control_interface;
inp_per_dof_synchronization[dof] = inp.per_dof_synchronization
    ? inp.per_dof_synchronization.value()[dof] : inp.synchronization;
```

例如 `max_acceleration=2`，未提供 `min_acceleration` 时，下限默认为 -2；如果提供 -0.7，则使用 -0.7。它们是有符号的加速度上下限，并不是在任何运动方向下都使用相同的减速幅值。

`per_dof_control_interface` 和 `per_dof_synchronization` 用于覆盖全局配置。例如全局采用 Position 和 Time，但第三个轴可以单独采用 Velocity 和 None。

| 轴 | 实际控制接口 | 实际同步方式 |
| --- | --- | --- |
| X | Position | Time |
| Y | Position | Time |
| Z | Velocity | None |

上述混合配置只是说明逐轴配置能力，并不表示这些轴一定需要耦合运动。

继续阅读 `calculate()` 中对禁用自由度的处理：

```cpp
if (!inp.enabled[dof]) {
    p.p.back() = inp.current_position[dof];
    p.v.back() = inp.current_velocity[dof];
    p.a.back() = inp.current_acceleration[dof];
    p.t_sum.back() = 0.0;

    blocks[dof].t_min = 0.0;
    blocks[dof].a = std::nullopt;
    blocks[dof].b = std::nullopt;

    continue;
}
```

该轴不再执行本次 Brake 和 Step1，最短时间设为零，清除原有的不可行区间。保存的终态仍是输入的当前位置、速度、加速度。

因此 `enabled=false` 只是禁用这个自由度的规划，不等同于关闭电机使能或立即停车。如果当前速度非零，后续轨迹采样仍可能依据保存的终态进行外推。[S5]

## 3. Brake 与 Step1：各轴怎样得到独立最短轨迹？

### 3.1 根据控制接口和运动限制选择 Brake

在 `calculate()` 中，三阶位置控制使用下面的 Brake 计算：[S1]

```cpp
p.brake.get_position_brake_trajectory(
    inp.current_velocity[dof], inp.current_acceleration[dof],
    inp.max_velocity[dof], inp_min_velocity[dof],
    inp.max_acceleration[dof], inp_min_acceleration[dof],
    inp.max_jerk[dof]);
```

不同控制接口和约束，对应不同的前置修正函数：

| 控制接口 | 约束条件 | Brake 函数 |
| --- | --- | --- |
| Position | Jerk 有限 | `get_position_brake_trajectory()` |
| Position | Jerk 无穷，加速度上限有限 | `get_second_order_position_brake_trajectory()` |
| Position | Jerk 和加速度上限均无穷 | 无需调用上述 Brake 求解函数 |
| Velocity | Jerk 有限 | `get_velocity_brake_trajectory()` |
| Velocity | Jerk 无穷 | `get_second_order_velocity_brake_trajectory()` |

源码通过 `std::isinf()` 区分这些条件。

```cpp
const double inf = std::numeric_limits<double>::infinity();
std::isinf(1.0);  // false
std::isinf(inf);  // true
```

`std::isinf()` 判断浮点数是否为无穷大。对于 Ruckig，将 `max_jerk` 设置为正无穷大，表示不限制 Jerk；将 `max_acceleration` 设置为正无穷大，表示没有有限的加速度上限。一个很大的有限数仍会被当作有限限制。具体输入还必须满足库的合法性检查。[S4]

### 3.2 Brake 求解完成后，怎样修改主体轨迹的起点？

Brake 的求解函数计算的是前置修正所需的阶段时间和控制量。接下来需要设置 Profile 的边界，例如 `calculate()` 的 Position 分支：

```cpp
p.set_boundary(inp.current_position[dof], inp.current_velocity[dof],
    inp.current_acceleration[dof], inp.target_position[dof],
    inp.target_velocity[dof], inp.target_acceleration[dof]);
```

这一步将原始输入状态写入 `p.p[0]`、`p.v[0]`、`p.a[0]`，并设置目标状态 `p.pf`、`p.vf`、`p.af`。Velocity 分支则使用 `set_boundary_for_velocity()`，不要求指定目标位置。

随后在 `calculate()` 中执行积分：

```cpp
if (!std::isinf(inp.max_jerk[dof])) {
    p.brake.finalize(p.p[0], p.v[0], p.a[0]);
    // p.accel.finalize(p.pf, p.vf, p.af);
} else if (!std::isinf(inp.max_acceleration[dof])) {
    p.brake.finalize_second_order(p.p[0], p.v[0], p.a[0]);
    // p.accel.finalize_second_order(p.pf, p.vf, p.af);
}
```

`BrakeProfile::finalize()` 的参数是引用：

```cpp
void finalize(double& ps, double& vs, double& as)
```

这意味着它能够直接修改传入的三个变量。

例如自动导引车（AGV，Automated Guided Vehicle）当前速度为 1.5 m/s，此时 Position 接口的最大速度降为 1 m/s。由于速度无法瞬间改变，需要先执行前置修正。Brake 计算出修正时间，`finalize()` 再把修正结束时的位置、速度、加速度写回 `p.p[0]`、`p.v[0]`、`p.a[0]`。原始状态则保留在 Brake 自身的阶段状态数组中。

```mermaid
flowchart LR
    A["原始状态"] --> B["Brake 修正"]
    B --> C["修正后的位置、速度、加速度"]
    C --> D["Step1 / Step2 主体轨迹"]
    D --> E["目标状态"]
```

因此传给 Step1 的起点并不一定等于 `inp.current_position`、`inp.current_velocity`、`inp.current_acceleration`。如果不需要 Brake，则主体起点仍为原始输入状态。[S7]

### 3.3 p.accel 是什么？为什么被注释？

Profile 中有两个同类型的成员：

```cpp
BrakeProfile brake, accel;
```

首先区分三个容易混淆的名称：

| 名称 | 保存的内容 |
| --- | --- |
| `p.a[0]` | 主体轨迹起点的加速度 |
| `p.af` | 要求达到的目标加速度 |
| `p.accel` | 一个独立的两阶段轨迹对象，与 `p.brake` 类型相同 |

`p.accel` 不是目标加速度，也不是 S 型轨迹中某一个正常加速阶段。它是为主体轨迹之后的附加运动预留的对象。

`brake` 位于主体轨迹之前，用于修正当前状态；`accel` 位于数据结构所描述的主体轨迹之后。二者都可以存放各自的阶段时间及运动状态，但**当前实现只计算前置 Brake，不计算后置 Accel。** `p.accel` 的求解、`finalize()` 和后置轨迹采样逻辑都被注释。

![Profile 的三个组成部分与实际启用的轨迹](images/01-profile-layout.png)

图中宽度仅用于表示先后关系，Brake 不需要执行时其时长也为零。

`BrakeProfile::duration` 默认初始化为 0。因此在正常的当前实现中，`p.accel.duration=0`，主体轨迹本身就需要到达最终目标。后面计算总时间时仍保留 `+ p.accel.duration`，只是在正常路径下加了一个零。[S5][S7]

例如 Position 接口的速度上限为 1 m/s：

| 输入情况 | 当前处理 |
| --- | --- |
| 当前速度为 1.5 m/s，目标速度在限制内 | 允许当前状态超限，先计算 Brake 修正，再规划主体轨迹 |
| 目标速度为 1.5 m/s | 目标本身违反速度限制，输入校验不能通过 |
| 目标速度为 0.8 m/s，目标加速度为合法的非零值 | 由主体三阶轨迹求解目标状态，不需要额外的 `p.accel` |

上述第一种情况的目标状态还须满足输入校验，Brake 是否存在及其时长由实际状态决定。第二种情况不会通过启用 `p.accel` 来绕过目标速度限制。

`Ruckig::calculate()` 的调用条件是 `validate_input<throw_error>(input, false, true)`：其中 `false` 表示不强制当前状态已处于运动限制内，`true` 表示检查目标状态。Velocity 接口的目标速度不受 Position 接口那套速度上限约束。源码没有说明禁用 `p.accel` 的历史原因。理解当前流程时，只需要记住 `p.accel.duration` 正常为零，主体轨迹直接到达目标；不必再求解一个后置加速过程。[S2][S4]

### 3.4 执行 Step1

Brake 完成积分后，`calculate()` 开始求解单轴最短时间。以三阶位置接口为例：

```cpp
PositionThirdOrderStep1 step1 {
    p.p[0], p.v[0], p.a[0], p.pf, p.vf, p.af,
    inp.max_velocity[dof], inp_min_velocity[dof],
    inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]
};
found_profile = step1.get_profile(p, blocks[dof]);
```

注意构造参数使用的是 `p.p[0]`、`p.v[0]`、`p.a[0]`，因此已经包含 Brake 对初始状态的修正。`get_profile()` 的输出保存在 `blocks[dof]` 中。

不同接口使用的 Step1 求解器如下：

| 控制接口 | Jerk 限制 | 加速度上限 | Step1 求解器 |
| --- | --- | --- | --- |
| Position | 有限 | 按输入配置 | `PositionThirdOrderStep1` |
| Position | 无穷 | 有限 | `PositionSecondOrderStep1` |
| Position | 无穷 | 无穷 | `PositionFirstOrderStep1` |
| Velocity | 有限 | 按输入配置 | `VelocityThirdOrderStep1` |
| Velocity | 无穷 | 按输入配置 | `VelocitySecondOrderStep1` |

为什么 Position 有三种阶数，而 Velocity 只有两种？阶数按照位置的导数定义：一阶是速度，二阶是加速度，三阶是 Jerk。

| 阶数 | 最高受限的导数 | Position 接口典型速度曲线 | Velocity 接口典型过渡 |
| --- | --- | --- | --- |
| 一阶 | 速度 | 矩形 | 理论上可以直接设定目标速度 |
| 二阶 | 加速度 | 梯形或三角形 | 恒加速度升速或降速 |
| 三阶 | Jerk | S 型 | 加速度连续变化的 S 型速度过渡 |

注意一阶的**位置-时间曲线**是直线，速度-时间曲线则是矩形。梯形和 S 型一般指速度曲线。

以下图为例，左侧要求移动 2 m 后停止，最大速度 1 m/s；二阶额外限制加速度为 ±1 m/s²，三阶再限制 Jerk 为 ±2 m/s³。右侧只要求从零速度升至 1 m/s。曲线为按上述模型计算的理论算例。[S6][S9]

![一阶、二阶、三阶的位置与速度控制对比](images/02-order-comparison.png)

一阶位置规划仍然需要计算时间：移动 2 m，以 1 m/s 匀速运动，需要 2 s。`PositionFirstOrderStep1::get_profile()` 的时间赋值为：

```cpp
const double vf = (pd > 0) ? _vMax : _vMin;
p.t[0] = 0;
p.t[1] = 0;
p.t[2] = 0;
p.t[3] = pd / vf;
p.t[4] = 0;
p.t[5] = 0;
p.t[6] = 0;
```

这里的 `pd` 是目标位移，`vf` 是根据方向选出的控制速度。主体轨迹只使用 `t[3]`。

对于速度控制，若不限制加速度和 Jerk，理论上直接给出新的速度指令就可以，不需要计算速度过渡时间。而二阶速度规划则需要求出完成速度变化的时间。`VelocitySecondOrderStep1::get_profile()` 中：

```cpp
const double af = (vd > 0) ? _aMax : _aMin;
p.t[0] = 0;
p.t[1] = vd / af;
p.t[2] = 0;
p.t[3] = 0;
p.t[4] = 0;
p.t[5] = 0;
p.t[6] = 0;
```

`vd` 是目标速度与初始速度之差，局部变量 `af` 是选中的有符号恒加速度，因此 `t[1]=vd/af`。三阶速度规划在此基础上还要限制加速度的变化速度。

不过当前实现没有 Velocity 一阶求解器。将 `max_jerk` 和 `max_acceleration` 都设置成无穷，并不会自动切换到直接下发速度的模式，仍然走二阶速度求解分支。理论上的直接速度控制与库实际实现要区分开。[S6]

图中的三阶位置算例七个阶段均为 0.5 s，Jerk 依次为 `[2, 0, -2, 0, -2, 0, 2]` m/s³，积分得到位移 2 m，总时间 3.5 s。右侧三阶速度算例采用 `[0.5, 0.5, 0.5]` s 和 `[2, 0, -2]` m/s³，最终速度为 1 m/s，加速度为零。短距离和不同初末状态下，不一定存在完整的恒加速度或匀速平台。

### 3.5 Step1 返回后保存什么？

每个轴求解成功后，`calculate()` 保存该轴独立运行时的最短时间：

```cpp
traj.independent_min_durations[dof] = blocks[dof].t_min;
```

如果一个轴最快 2 s，另一个轴最快 5 s，这里就分别保存 2 s 和 5 s。即使后续把第一个轴重新规划为 5 s，它的独立最短时间仍然是 2 s。

所有轴完成 Step1 后，`calculate()` 会检查能否直接返回：

```cpp
const bool discrete_duration =
    (inp.duration_discretization == DurationDiscretization::Discrete);

if (degrees_of_freedom == 1 && !inp.minimum_duration && !discrete_duration) {
    traj.duration = blocks[0].t_min;
    traj.profiles[0][0] = blocks[0].p_min;
    traj.cumulative_times[0] = traj.duration;
    return Result::Working;
}
```

如果只有一个正常启用的自由度，没有设置额外的 `minimum_duration`，也不要求总时长对齐控制周期，则已经拥有完整的最短时间轨迹，直接使用 `blocks[0].p_min` 即可。

这时没有必要再执行同步计算和 Step2。反过来，单轴如果指定了额外的最小时长或使用离散时长模式，也可能需要执行 Step2。

## 4. synchronize()：如何找到共同的运动时间？

前面每个轴已经完成 Step1。`TargetCalculator::synchronize()` 负责选择一个共同时间，输出 `t_sync` 和 `limiting_dof`。后者记录提供选中时间的轴，可能直接复用其 Step1 轨迹。[S1]

### 4.1 为什么不能直接取最慢轴的时间？

假设 X、Y、Z 三个轴的 Block 如下，全部参与时间同步：

| 轴 | 最短时间 `t_min` | 不可行区间 `a` | 不可行区间 `b` |
| --- | --- | --- | --- |
| X | 1 s | (2, 4) s | 无 |
| Y | 3 s | 无 | 无 |
| Z | 2 s | (3.5, 5) s | 无 |

这些数值是用来解释同步过程的假设 Block，不是同一台设备的实测结果。Block 最多保存三个可复用的 Profile：`p_min`、`a->profile`、`b->profile`，其中后两者对应不可行区间的右边界。

`Block::is_blocked()` 判断指定时间是否不可行：[S8]

```cpp
inline bool is_blocked(double t) const {
    return (t < t_min) || (a && a->left < t && t < a->right)
        || (b && b->left < t && t < b->right);
}
```

最短时间以下不可行；额外的不可行区间是开区间，因此有限区间的左右端点本身不会被该区间判为不可行。

如果直接取三个最短时间的最大值，则结果为 3 s。但 3 s 落在 X 轴的不可行区间 (2, 4) 内，X 无法生成这个时长的轨迹。

进一步尝试 4 s，X 可以通过，但 Z 轴又被 (3.5, 5) 阻塞。直到 5 s，三个轴才同时可行。

![X、Y、Z 三轴的可行时间与共同时间选择](images/03-synchronization-time-search.png)

所以 Ruckig 不只是寻找最慢轴，还需要考虑各个 Block 的不可行区间。也不用按 10 ms 逐点扫描：当某个时间落在不可行区间中，最早可能恢复可行的位置就是这个区间的右边界。

### 4.2 收集所有候选时间

`synchronize()` 先把每个轴的最短时间及两个右边界存入 `possible_t_syncs`：

```cpp
bool any_interval {false};

for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
    if (inp_per_dof_synchronization[dof] == Synchronization::None) {
        possible_t_syncs[dof] = 0.0;
        possible_t_syncs[degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
        possible_t_syncs[2 * degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
        continue;
    }

    possible_t_syncs[dof] = blocks[dof].t_min;
    possible_t_syncs[degrees_of_freedom + dof] = blocks[dof].a
        ? blocks[dof].a->right : std::numeric_limits<double>::infinity();
    possible_t_syncs[2 * degrees_of_freedom + dof] = blocks[dof].b
        ? blocks[dof].b->right : std::numeric_limits<double>::infinity();

    any_interval |= blocks[dof].a || blocks[dof].b;
}

possible_t_syncs[3 * degrees_of_freedom] =
    t_min.value_or(std::numeric_limits<double>::infinity());
any_interval |= t_min.has_value();
```

以刚才的三个轴为例，`degrees_of_freedom=3`，数组共有 10 个槽位。

| 分组 | X（dof=0） | Y（dof=1） | Z（dof=2） |
| --- | --- | --- | --- |
| `t_min` | [0] = 1 | [1] = 3 | [2] = 2 |
| `a.right` | [3] = 4 | [4] = +∞ | [5] = 5 |
| `b.right` | [6] = +∞ | [7] = +∞ | [8] = +∞ |

最后一个槽位 `[9]` 用来保存外部设置的最小时长。不存在的边界使用无穷大占位。

为什么 `Synchronization::None` 要单独处理？因为它表示该轴不参与共同时间的选择。这里只将对应候选置为 0、+∞、+∞，并没有删除轴原来的 Block。它自己的最短轨迹稍后还会使用。

函数参数 `t_min` 是外部可选的 `minimum_duration`，并非某个轴的 `blocks[dof].t_min`。例如设为 6 s，则 `[9]=6`，最终选择的同步时间不能小于 6 s。但如果 6 s 不可行，仍然需要选择更长的时间，所以它是最小时长，不是强制精确等于 6 s。

`any_interval` 表示是否存在额外的区间或外部时长。没有这些候选时，只需要比较前 N 个最短时间槽位。

### 4.3 Continuous 与 Discrete：为什么要对齐时间？

收集完候选时间后，`synchronize()` 在离散时长模式下执行：

```cpp
if (discrete_duration) {
    for (auto& possible_t_sync: possible_t_syncs) {
        if (std::isinf(possible_t_sync)) {
            continue;
        }

        const double remainder = std::fmod(possible_t_sync, delta_time);
        if (remainder > eps) {
            possible_t_sync += delta_time - remainder;
        }
    }
}
```

例如控制周期为 10 ms，候选时间为 637 ms，则余数为 7 ms，需要补 3 ms，使候选时间变为 640 ms。无穷大的占位值不需要进行取余。

| 模式 | 对规划时长的要求 |
| --- | --- |
| `Continuous`（默认） | 允许总时长为任意连续值 |
| `Discrete` | 将同步候选时长向上对齐到控制周期的整数倍，再进行可行性检查 |

用同一个 AGV 加速过程理解：目标速度为 1 m/s，目标加速度为零，假设 Step1 的最短加速时间为 637 ms，控制周期为 10 ms。

![同一 10 ms 控制周期下的轨迹终点与实际线程调用时刻](images/04-duration-grid-and-jitter.png)

| 时间 | Continuous | Discrete（640 ms 可行时） |
| --- | --- | --- |
| 630 ms | 尚未达到目标速度 | 尚未达到目标速度 |
| 637 ms | 理论轨迹达到目标速度 | 理论轨迹尚未结束 |
| 640 ms | 采样得到 1 m/s | 理论轨迹恰好结束 |

这就是为什么每 10 ms 定时控制，并不意味着必须选择 Discrete。Continuous 允许理论轨迹在 637 ms 结束，但线程仍然可以在 640 ms 才查询轨迹。由于目标加速度为零，637 ms 之后保持 1 m/s 即可，无需额外唤醒一次线程。

如果是位置控制，目标速度与加速度均为零，同样可以在下一控制拍得到静止目标位置。若目标速度非零、还要求在某一采样拍恰好经过目标位置，则将终点对齐更有意义。

**两种模式都能用于定时线程；Discrete 对齐的是同步总时间，而不是每一个 Jerk 阶段的时间。** 它也没有把连续的运动学积分改成离散斜坡算法。对齐之后仍可能进入不可行区间，所以不能直接把取整后的结果当成最终可行时间。[S1][S4]

| 实际场景 | 可考虑的模式 | 原因 |
| --- | --- | --- |
| AGV 每 10 ms 执行一次速度平滑 | Continuous | 只需按周期下发速度，不强制轨迹在整数拍结束 |
| 普通点到点定位、机械臂离线规划 | Continuous | 保留连续时间规划结果 |
| CNC（计算机数控）运动段要求在插补拍边界完成 | Discrete | 需要规划终点对齐统一的时间网格 |
| 多轴动作需要在指定控制拍同时结束 | Discrete | 便于与后续动作或控制节拍衔接 |

这些选择以是否要求终点对齐为依据，而不是以设备类型直接决定。混合同步模式、提前完成的轴及特殊返回路径还需按实际 Profile 的时长理解，Discrete 并不保证每条子轨迹都恰好结束于同一控制拍。

#### 抢占式线程会不会改变轨迹时间？

RTOS（Real-Time Operating System，实时操作系统）周期线程可能被高优先级线程抢占。但 Ruckig 的 `update()` 不是根据两次调用之间的实际时间差推进轨迹。

`Ruckig::update()` 中的采样代码如下：[S2]

```cpp
const size_t old_section = output.new_section;
output.time += delta_time;
output.trajectory.at_time(output.time, output.new_position,
    output.new_velocity, output.new_acceleration,
    output.new_jerk, output.new_section);
output.did_section_change = (output.new_section > old_section);
```

每调用一次，就执行 `output.time += delta_time`。如果 `delta_time=0.01`，每次推进 10 ms。

假设前三次控制调用中，第三次被抢占而延迟了 4 ms，之后恢复原有周期相位：

| 调用次数 | 实际经过时间 | Ruckig 内部时间 |
| --- | --- | --- |
| 1 | 10 ms | 10 ms |
| 2 | 20 ms | 20 ms |
| 3 | 34 ms | 30 ms |
| 4 | 40 ms | 40 ms |

上图下半部分显示的正是这组时刻。第三次命令实际在 34 ms 才下发，但 Ruckig 查询的是 30 ms 的参考状态。

如果线程没有任何延时，一直高速循环调用 `update()`，那么每次循环都会推进 10 ms，逻辑时间就可能比真实时间快很多。如果采用先 `calculate()`、后 `trajectory.at_time()` 的方式，则可由应用根据单调时钟指定实际查询时间。

因此 Continuous 和 Discrete 都不能解决 RTOS 调度抖动。周期线程应按照可靠的时间基准调用轨迹采样接口；`calculation_duration` 记录计算耗时，不会自动成为下一个轨迹步长。

### 4.4 为什么排序的是 idx？

`synchronize()` 接着执行：

```cpp
auto idx_end = any_interval ? idx.end() : idx.begin() + degrees_of_freedom;
std::iota(idx.begin(), idx_end, 0);
std::sort(idx.begin(), idx_end, [&](size_t i, size_t j) {
    return possible_t_syncs[i] < possible_t_syncs[j];
});
```

`std::iota()` 先生成连续的索引，`std::sort()` 再根据这些索引对应的时间大小进行排序。时间数组本身没有被移动。

仍以三个轴的假设 Block 为例，去掉无穷大的候选后，排序结果如下：

| 排序位置 | 原始索引 | 时间 | 来自哪里？ |
| --- | --- | --- | --- |
| 0 | 0 | 1 s | X 的最短时间 |
| 1 | 2 | 2 s | Z 的最短时间 |
| 2 | 1 | 3 s | Y 的最短时间 |
| 3 | 3 | 4 s | X 的 `a.right` |
| 4 | 5 | 5 s | Z 的 `a.right` |

因此既可以按照时间从小到大检查，又能够通过原始索引找到相应轴和 Profile。如果没有额外时间候选，`idx_end` 只指向前 `degrees_of_freedom` 个元素的末尾，不需要排序后面的占位时间。

### 4.5 遍历候选：如何确定 limiting_dof？

`synchronize()` 最后进行时间筛选和轨迹复用：

```cpp
for (auto i = idx.begin() + degrees_of_freedom - 1; i != idx_end; ++i) {
    const double possible_t_sync = possible_t_syncs[*i];
    bool is_blocked {false};

    for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
        if (inp_per_dof_synchronization[dof] == Synchronization::None) {
            continue;
        }

        if (blocks[dof].is_blocked(possible_t_sync)) {
            is_blocked = true;
            break;
        }
    }

    if (is_blocked || possible_t_sync < t_min.value_or(0.0)
        || std::isinf(possible_t_sync)) {
        continue;
    }

    t_sync = possible_t_sync;
    if (*i == 3*degrees_of_freedom) {
        limiting_dof = std::nullopt;
        return true;
    }

    const auto div = std::div(static_cast<long>(*i),
        static_cast<long>(degrees_of_freedom));
    limiting_dof = div.rem;

    switch (div.quot) {
        case 0: {
            profiles[limiting_dof.value()] = blocks[limiting_dof.value()].p_min;
        } break;
        case 1: {
            profiles[limiting_dof.value()] = blocks[limiting_dof.value()].a->profile;
        } break;
        case 2: {
            profiles[limiting_dof.value()] = blocks[limiting_dof.value()].b->profile;
        } break;
    }

    return true;
}
return false;
```

这段代码分为两部分。

首先检查每个候选能否被所有参与同步的轴接受：

- None 轴不参与 `is_blocked()` 检查。
- 有一个轴阻塞，就继续尝试下一个候选。
- 候选时间不能低于外部设置的最小时长，也不能是无穷大。

为什么从 `idx.begin()+degrees_of_freedom-1` 开始？N 个轴至少有 N 个最短时间候选，即使额外的区间右端也混合参与排序，最小共同时间也不可能小于这些最短时间的最大值。因此前 N-1 个排序位置不需要单独尝试；存在相等时间时，后面仍保留等值候选。

对于 X、Y、Z 的假设 Block，搜索结果为：

| 候选时间 | X | Y | Z | 处理 |
| --- | --- | --- | --- | --- |
| 3 s | 不可行 | 可行 | 可行 | 跳过 |
| 4 s | 可行 | 可行 | 不可行 | 跳过 |
| 5 s | 可行 | 可行 | 可行 | 选中 |

最后选中的是原始索引 5。通过 `std::div()` 计算商和余数：`5 / 3 = 1` 余 `2`。

商 `div.quot=1` 对应 a.right 分组，余数 `div.rem=2` 对应 Z 轴。因此 `limiting_dof=2`，直接复制 `blocks[2].a->profile`。

| 商 `div.quot` | 时间来源 | 对应轨迹 |
| --- | --- | --- |
| 0 | 该轴 `t_min` | `p_min` |
| 1 | 该轴 `a.right` | `a->profile` |
| 2 | 该轴 `b.right` | `b->profile` |

这也解释了 Block 为什么还保存不可行区间右边界对应的 Profile：在同步时间恰好等于这个边界时，不需要重新求解该轨迹。

这里 Y 的独立最短时间最长，但最后提供同步时间的是 Z。因此 **limiting_dof 不一定是最慢的轴，而是提供选中时间的轴。** 如果选中的时间来自外部最小时长（最后一个槽位），则 `limiting_dof=std::nullopt`，表示没有由该候选直接提供的限制轴轨迹。

所有候选都被拒绝时，`synchronize()` 返回 `false`；选中候选则返回 `true`。至此共同时间已经确定，但其他轴尚未必拥有这个时长的轨迹。

## 5. 四种同步方式：决定各轴是否需要同时到达

`input_parameter.hpp` 中定义了四种同步方式：[S4]

```cpp
enum class Synchronization {
    Time,
    TimeIfNecessary,
    Phase,
    None,
};
```

Time 是默认值。

| 模式 | 实际要求 | 示例 |
| --- | --- | --- |
| `Time` | 参与同步的轴同时达到目标 | Delta 蜘蛛手关节点到点抓取，允许中间路径变化 |
| `TimeIfNecessary` | 必要时进行时间同步，静止目标可提前到达 | XYZ 平台独立定位，某轴到位后可以保持不动 |
| `Phase` | 尝试保持各轴的运动比例，无法实现时回退 Time | H-Bot 耦合机构的直线运动、AGV 固定轮速比例过渡 |
| `None` | 每个轴独立求解 | AGV 左右轮独立速度过渡、彼此无同步要求的执行轴 |

例如 XYZ 平台只运动 X 和 Y 两轴，X 需要移动 100 mm、最快 2 s，Y 需要移动 200 mm、最快 5 s，两个轴的初末速度、加速度都是零。假设 5 s 为共同可行时间，采用 Continuous：

![静止到静止的位置控制：四种同步模式的时长关系](images/05-position-sync-modes.png)

Time 要求 X 主动延长至 5 s。TimeIfNecessary 允许 X 在 2 s 提前到达后保持静止。None 则让 X、Y 独立完成，在这个例子中表现与 TimeIfNecessary 一样。Phase 成功时除了同时到达，还要求二者保持相同的归一化运动进度，例如当 X 移动 25 mm 时，Y 移动 50 mm。图中的 Phase 仅为满足条件时的示意，并不表示任意一组轴约束都能实现相位同步。

在 H-Bot 的 YZ 耦合机构中，可以通过正确的电机位移比例保持 YZ 直线。假设运动学为电机 A 的等效位移 `Y+Z`，电机 B 为 `Y-Z`，则 YZ 位移 (100, 50) mm 对应两电机 (150, 50) mm，Phase 成功时可以维持 3:1 的增量比例。实际符号和传动比取决于机构。圆弧中 Y、Z 的速度比例持续变化，不能仅使用一个固定比例的 Phase 轨迹完成整段圆弧。Delta 蜘蛛手的关节空间与末端空间为非线性关系，关节同时到达也不意味着末端沿直线运动。

对于 CNC 和 3D 打印机，需要保证加工或打印轮廓时，还应使用明确的几何路径及插补方式，不能依赖 Phase 失败后自动回退的 Time 来保证轮廓。这里先理解模式差异，不展开相位同步的内部算法。

### 5.1 None 轴怎样处理？

在 `synchronize()` 中，None 轴已经被排除在共同时间候选筛选之外。返回 `calculate()` 后，还要把这些轴自己的轨迹写入 Trajectory：

```cpp
for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
    if (inp.enabled[dof]
        && inp_per_dof_synchronization[dof] == Synchronization::None) {
        traj.profiles[0][dof] = blocks[dof].p_min;

        if (blocks[dof].t_min > traj.duration) {
            traj.duration = blocks[dof].t_min;
            limiting_dof = dof;
        }
    }
}
```

假设 X 轴采用 None，最短时间为 2 s，Y 轴最短时间为 5 s，整个 Trajectory 仍然需要覆盖 5 s。如果某个 None 轴的最短时间比当前 `traj.duration` 更长，代码也会延长全局总时间，并更新限制轴。

这里需要区分两件事：

| 时间 | 含义 |
| --- | --- |
| 每个轴自身的 Profile 时长 | 该轴完成自己的轨迹需要多久 |
| `traj.duration` | 整个 Trajectory 的总时间范围 |

所以一个独立轴在 2 s 已经到达目标，整个 Trajectory 仍然可以继续到 5 s。若终态不为静止，这个轴在其轨迹结束后还可能继续运动。

None 处理之后还有零总时长、独立运动等提前返回判断；如果执行到最大时长检查，则超过 7600 s 返回 `ErrorTrajectoryDuration`。下文以正常正时长、进入后续同步分支为例继续分析。特殊组合下全局时长可能被 None 轴修改，不应把它与此前的候选时间简单视为永远相同。[S1]

### 5.2 Time 同步到底改变了什么？

时间同步不是让较快的轴先完成最快轨迹，然后等待较慢的轴，而是让较快的轴重新生成一条持续更长时间的轨迹。

以 AGV 左右轮速度规划为例。采用二阶 Velocity 接口，不限制 Jerk，最大加速度为 0.2 m/s²，初始速度均为零，目标加速度均为零。

| 参数 | 左轮 | 右轮 |
| --- | --- | --- |
| 目标速度 | 0.4 m/s | 1.0 m/s |
| 独立最短时间 | 2 s | 5 s |
| 独立规划加速度 | 0.2 m/s² | 0.2 m/s² |

如果选择 None，左轮在 2 s 达到 0.4 m/s，随后保持这个速度；右轮仍需要 5 s 才能达到 1.0 m/s。

如果选择 Time，同步时间为 5 s。右轮继续使用最短轨迹，左轮需要将速度过渡延长到 5 s，因此重新计算恒加速度：

$$
a_L=\frac{0.4}{5}=0.08\ \mathrm{m/s^2}
$$

![AGV 左右轮独立速度规划与时间同步对比](images/06-velocity-time-synchronization.png)

右侧蓝线不是左轮原来的轨迹加上 3 s 等待，而是一条重新规划的速度曲线。从 0 到 5 s，左轮按照 0.08 m/s² 加速，右轮按照 0.2 m/s² 加速，在 5 s 同时达到各自的目标速度。图中灰色虚线为左轮原来的 Step1 轨迹。该二阶理论算例采用恒加速度公式计算。[S9]

由于本例恰好是从静止开始的恒加速度速度过渡，同步后的左右轮速度比保持 0.4:1。但普通 Time 只要求共同到达时间，一般情况下并不保证轮速比例。因此底盘需要直行或维持固定转弯半径时，还需要判断两轮速度关系；None 仅在初始状态、目标及约束均适合的情况下自然得到相同的运动曲线，不能主动保证直线。

### 5.3 Phase 分支什么时候进入？

继续阅读 `calculate()` 中普通时间同步之前的分支：

```cpp
if (limiting_dof && std::any_of(inp_per_dof_synchronization.begin(),
        inp_per_dof_synchronization.end(), [](Synchronization s) {
            return s == Synchronization::Phase;
        })) {
    const Profile& p_limiting = traj.profiles[0][limiting_dof.value()];
```

`std::any_of()` 是 C++ 标准库中判断是否至少有一个元素满足指定条件的函数。例如三个轴的配置为 `{Time, Phase, None}`，这里就返回 `true`。`std::all_of()` 要求所有元素都满足条件，`std::none_of()` 则要求没有元素满足条件。

因此相位同步入口要求存在限制轴，并且至少有一个轴使用 Phase。接下来调用 `is_input_collinear()` 判断运动状态是否满足共线条件；若满足，则尝试复制限制轴的阶段时间、按比例计算控制量并校验各轴轨迹。

相位同步执行后，`calculate()` 的直接返回条件如下：

```cpp
if (found_time_synchronization
    && std::all_of(inp_per_dof_synchronization.begin(),
        inp_per_dof_synchronization.end(), [](Synchronization s) {
            return s == Synchronization::Phase || s == Synchronization::None;
        })) {
    return Result::Working;
}
```

相位轨迹校验通过，而且所有同步方式都是 Phase 或 None，才在这个分支直接返回。如果共线判断失败、校验失败或仍存在 Time / TimeIfNecessary 轴，就继续执行普通时间同步循环。当前循环没有单独的标志用来保证所有此前生成的 Phase 轨迹不再被处理。相位同步的共线判断、参考轴及控制量计算将单独分析。[S1]

## 6. Time Synchronization：哪些轴真正需要 Step2？

现在进入 `TargetCalculator::calculate()` 最后的普通时间同步循环。共同时间已经确定，任务变成了为每个轴生成满足相应要求的最终 Profile，而不是再次搜索共同时间。

### 6.1 为什么限制轴可以跳过 Step2？

`calculate()` 遍历所有自由度，并在每轮循环开始时判断当前轴能否直接跳过：

```cpp
const bool skip_synchronization =
    (dof == limiting_dof || inp_per_dof_synchronization[dof] == Synchronization::None)
    && !discrete_duration;

if (!inp.enabled[dof] || skip_synchronization) {
    continue;
}
```

| 条件 | 处理 |
| --- | --- |
| `!inp.enabled[dof]` | 跳过禁用的轴 |
| `dof == limiting_dof` 且不是离散时长模式 | 限制轴已经拥有对应的轨迹，直接跳过 |
| `Synchronization::None` 且不是离散时长模式 | 独立轨迹已经保存，不再强制同步 |

这里的 `&& !discrete_duration` 同时作用于限制轴和 None 轴。

假设 X 轴独立最短时间为 0.637 s，Y 轴为 1.237 s，两个轴均使用 Time、无 Brake、无不可行区间，控制周期 10 ms。

| 模式 | 同步时间 | X 轴 | Y 轴（限制轴） |
| --- | --- | --- | --- |
| Continuous | 1.237 s | Step2 重新求解 | 直接复用 Step1 |
| Discrete | 1.240 s | Step2 重新求解 | 原时长为 1.237 s，需要继续检查并重新求解 |

离散化可能将限制轴原来的时间向上取整。因此即使该轴是 `limiting_dof`，也不能仅凭这一点跳过后续处理。如果采用 Discrete 并实际进入此循环，None 轴也不会仅因设置为 None 就直接跳过，这是当前源码中的条件关系。[S1]

### 6.2 为什么 Step2 需要扣除 Brake 的时间？

`calculate()` 对需要处理的轴执行：

```cpp
Profile& p = traj.profiles[0][dof];
const double t_profile = traj.duration - p.brake.duration - p.accel.duration;
```

`traj.duration` 是从原始初始状态开始计算的全局总时间。Step2 求解的是主体轨迹，它不包括前置修正与可选的后置轨迹。

例如共同时间为 5 s，X 轴 Brake 已经占用了 0.5 s，Y 轴 Brake 占用了 1.2 s，当前后置轨迹为零：

![两个轴共同结束，但主体轨迹具有不同的时长](images/07-brake-main-time.png)

| 参数 | X 轴 | Y 轴 |
| --- | --- | --- |
| `traj.duration` | 5 s | 5 s |
| `p.brake.duration` | 0.5 s | 1.2 s |
| `p.accel.duration` | 0 s | 0 s |
| `t_profile` | 4.5 s | 3.8 s |

两轴的最终完成时间相同，但主体七阶段的总时间不同。图中的 Brake 时长是教学假设，用于说明总时间和主体时间之间的关系。

### 6.3 TimeIfNecessary 为什么必须判断目标速度和加速度均为零？

计算完主体时间之后，`calculate()` 接着执行：

```cpp
if (inp_per_dof_synchronization[dof] == Synchronization::TimeIfNecessary
    && std::abs(inp.target_velocity[dof]) < eps
    && std::abs(inp.target_acceleration[dof]) < eps) {
    p = blocks[dof].p_min;
    continue;
}
```

当同步方式为 TimeIfNecessary，并且目标速度和目标加速度都近似为零时，直接使用独立最短轨迹，然后 `continue`，不再执行 Step2。

为什么必须同时检查这两个条件？假设 X 轴最快在 2 s 到达 100 mm，Y 轴需要 5 s 才能完成。先考虑 X 提前完成之后的状态。

- X 的目标速度为零、目标加速度为零：到达 100 mm 后可以保持静止。
- X 的目标速度为 10 mm/s、目标加速度为零：到达 100 mm 时还在运动，接下来 3 s 会移动 30 mm。
- X 的目标速度为零、目标加速度为 2 mm/s²：到达目标的瞬间速度为零，但接下来速度还会不断增大。

`Trajectory::state_to_integrate_from()` 在独立主体轨迹已经结束时，执行以下积分分支：[S5]

```cpp
// Non-time synchronization
if (t_diff_dof >= p.t_sum.back()) {
    // Keep constant acceleration
    set_integrate(dof, t_diff_dof - p.t_sum.back(),
        p.p.back(), p.v.back(), p.a.back(), 0.0);
    continue;
}
```

这里的最后一个参数 `0.0` 是 Jerk，而不是加速度。加速度仍为 `p.a.back()`，即轨迹最后的加速度。因此独立轨迹结束后，是以终态速度和恒定终态加速度继续进行运动学积分。

设提前到达后又经过 $\tau$ 秒，则位置和速度为：

$$
p=p_f+v_f\tau+\frac12a_f\tau^2,\qquad v=v_f+a_f\tau
$$

在上述例子中，继续采样到 5 s 时，$\tau=3$ s。

![X 轴提前到达 100 mm 后，三种终态的外推位置与速度](images/08-terminal-state-extension.png)

| X 轴在 2 s 时的终态 | X 轴在 5 s 时的位置 | 5 s 时的速度 |
| --- | --- | --- |
| 速度 0，加速度 0 | 100 mm | 0 |
| 速度 10 mm/s，加速度 0 | 130 mm | 10 mm/s |
| 速度 0，加速度 2 mm/s² | 109 mm | 6 mm/s |

图中只计算 2～5 s 的终态外推，不假设三种初始轨迹来自同一组输入。只有第一种情况能够提前到达目标位置并保持不动。若只判断速度为零而忽略加速度，下一时刻的速度仍可能改变，无法保持目标位置。

这时再比较三种普通同步方式：

| X 轴目标状态 | Time | TimeIfNecessary | None |
| --- | --- | --- | --- |
| 静止 | 按 5 s 规划 | 可以在 2 s 到达并保持静止 | 独立完成，保持静止 |
| 非零速度、零加速度 | 按 5 s 规划 | 继续执行时间同步，按需重新求解 | 在 2 s 完成后继续匀速运动 |
| 非零加速度 | 按 5 s 规划 | 继续执行时间同步，按需重新求解 | 在 2 s 完成后按终态加速度外推 |

例如第二行中的 TimeIfNecessary 会在规划时重新分配 X 轴轨迹，让它在 5 s 时到达指定位置并具有目标速度，而不是 2 s 时到达后继续运动到 130 mm。前提是共同时间可行。表格描述正常 Continuous 路径，并非所有特殊配置的强制行为。

再考虑速度接口：之前左右轮的目标速度分别为 0.4 和 1.0 m/s，虽然目标加速度为零，但目标速度均非零。使用 TimeIfNecessary 时同样不会命中上述提前完成条件，而是继续普通时间同步。这是源码统一采用的判断规则；并不是说速度接口在物理上不能保持一个非零的目标速度。

这里的 `eps` 取自 `std::numeric_limits<double>::epsilon()`，约为 $2.22\times10^{-16}$，是非常严格的近零判断，不是底盘用于判断停车的速度死区。[S1]

### 6.4 为什么还要比较 Block 的时间边界？

如果前面的条件没有命中，`calculate()` 继续执行下面的复用逻辑：

```cpp
if (std::abs(t_profile - blocks[dof].t_min) < 2*eps) {
    p = blocks[dof].p_min;
    continue;
} else if (blocks[dof].a
           && std::abs(t_profile - blocks[dof].a->right) < 2*eps) {
    p = blocks[dof].a->profile;
    continue;
} else if (blocks[dof].b
           && std::abs(t_profile - blocks[dof].b->right) < 2*eps) {
    p = blocks[dof].b->profile;
    continue;
}
```

这三项分别判断主体时间是否对应已有的最短轨迹、区间 a 的右边界轨迹、区间 b 的右边界轨迹。

假设一个没有 Brake 与 Accel 的 Block，其最短时间为 1 s，不可行区间分别为 (2, 4) s 和 (5, 6) s。

| 要求的同步时间 | 处理 |
| --- | --- |
| 1 s | 直接复用 `p_min` |
| 4 s | 直接复用 `a->profile` |
| 4.5 s | Block 没有对应 Profile，需要 Step2 |
| 6 s | 直接复用 `b->profile` |
| 7 s | 需要 Step2 |

例如 3 s 位于不可行区间，正常情况下在共同时间筛选时已经被拒绝。2 s 虽然是可行的左边界，但 Block 并没有为这个边界保留专门的 Profile，如果需要规划该时间仍可能进入 Step2。

这里比较的是浮点数绝对差，小于 `2*eps` 才认为相等，不能将其理解成毫秒级的时间容差。

需要留意一个源码细节：`Block::set_min_profile()` 保存的其实是总时间。

```cpp
t_min = p_min.t_sum.back() + p_min.brake.duration + p_min.accel.duration;
```

而刚才用于复用比较的 `t_profile` 已经扣除了 Brake 和 Accel。没有这两段时间时，两者没有区别；存在 Brake 时，比较口径可能不同。比如最短主体时间 4 s，Brake 为 0.5 s，Block 最短总时间为 4.5 s，而同步总时间要求 5 s，算出的 `t_profile` 恰好也是 4.5 s。若当前轴进入该比较，可能错误命中一个总时间只有 4.5 s 的 Profile。这个例子只用于说明时间口径上的静态风险，并未复现真实输入下的求解故障。[S1][S8]

### 6.5 正式执行 Step2

当跳过条件、提前完成条件及边界复用条件都不满足时，`calculate()` 才进入对应的 Step2 求解器。例如三阶位置控制：

```cpp
PositionThirdOrderStep2 step2 {
    t_profile,
    p.p[0], p.v[0], p.a[0], p.pf, p.vf, p.af,
    inp.max_velocity[dof], inp_min_velocity[dof],
    inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]
};
found_time_synchronization = step2.get_profile(p);
```

对比两种求解的输入：

| 条件 | Step1 | Step2 |
| --- | --- | --- |
| 初始位置、速度、加速度 | 已知 | 已知 |
| 目标位置、速度、加速度 | 已知 | 已知 |
| 各阶运动限制 | 已知 | 已知 |
| 主体轨迹需要持续多久 | 待求最短时间 | 已知 `t_profile` |
| 输出 | Block | 指定时间的 Profile |

Step2 不再寻找最短时间，而是在指定时间内重新求解七阶段时间、实际控制量等参数。根据实际控制接口及约束，`calculate()` 选择以下五种求解器：

| 控制接口 | Jerk 限制 | 加速度上限 | Step2 求解器 |
| --- | --- | --- | --- |
| Position | 有限 | 按输入配置 | `PositionThirdOrderStep2` |
| Position | 无穷 | 有限 | `PositionSecondOrderStep2` |
| Position | 无穷 | 无穷 | `PositionFirstOrderStep2` |
| Velocity | 有限 | 按输入配置 | `VelocityThirdOrderStep2` |
| Velocity | 无穷 | 按输入配置 | `VelocitySecondOrderStep2` |

`get_profile(p)` 求解成功后，新的轨迹会直接写入当前轴的 Profile。此前已经学习的各个候选结构、求根与积分校验，就是在这里被调用的。

```mermaid
flowchart TD
    A["逐轴进入普通时间同步"] --> B{"禁用或满足跳过条件？"}
    B -->|是| H["处理下一轴"]
    B -->|否| C["计算主体时间 t_profile"]
    C --> D{"TimeIfNecessary 且终态静止？"}
    D -->|是| E["复用最短轨迹"]
    E --> H
    D -->|否| F{"已有对应时间的边界轨迹？"}
    F -->|是| G["复用已有 Profile"]
    G --> H
    F -->|否| I["调用对应 Step2"]
    I --> J{"求解成功？"}
    J -->|是| H
    J -->|否| K["返回同步计算错误"]
    H --> L{"还有其他轴？"}
    L -->|是| A
    L -->|否| M["返回 Working"]
```

### 6.6 求解失败与返回结果

Step2 求解失败时，`calculate()` 执行：

```cpp
if (!found_time_synchronization) {
    if constexpr (throw_error) {
        throw RuckigError("error in step 2 in dof: " + std::to_string(dof)
            + " for t sync: " + std::to_string(traj.duration)
            + " input: " + inp.to_string());
    }
    return Result::ErrorSynchronizationCalculation;
}
```

只要某一个必须进行同步的轴求解失败，整个轨迹计算就返回错误，而不是使用一条不满足目标状态的轨迹继续下发给电机。

`calculate()` 的主要返回路径如下：

| 条件 | 返回值或行为 |
| --- | --- |
| 输入校验失败 | `ErrorInvalidInput` 或异常 |
| Step1 失败且命中零限制特殊错误条件 | `ErrorZeroLimits` |
| Step1 其他求解失败 | `ErrorExecutionTimeCalculation` 或异常 |
| 同步时间搜索失败且命中零限制特殊错误条件 | `ErrorZeroLimits` |
| 同步时间其他搜索失败 | `ErrorSynchronizationCalculation` 或异常 |
| 执行到最大时长检查且超过 7600 s | `ErrorTrajectoryDuration` |
| Step2 求解失败 | `ErrorSynchronizationCalculation` 或异常 |
| 正常规划完成 | `Working` |

最大时长检查位于 `calculate()` 的相应执行路径，并非所有提前返回分支都经过它。当前目标计算器开始计算时将 `was_interrupted` 置为 `false`，`continue_calculation()` 直接返回 `Result::Error`。[S1]

最终所有轴的轨迹保存在 `traj.profiles[0]` 中。此处返回 `Working` 表示轨迹计算成功，不表示硬件已经运行到目标位置。

至此可以将三个时间概念区分开：

| 变量 | 实际含义 |
| --- | --- |
| `delta_time` | 控制循环的配置采样步长 |
| `traj.duration` | 整条 Trajectory 的总运动时间 |
| `t_profile` | 当前轴主体七阶段轨迹需要占用的时间 |

Step1 决定单轴最快多久完成，Block 描述哪些时间不可行，`synchronize()` 选出共同时间，最后 Step2 为尚未满足同步要求的轴重新计算轨迹。轨迹执行时，只需要在相应时间查询已经生成的 Profile。

## 资料来源

源码依据为 Ruckig `14c9814ff00e683daa3877028b422411d2264653` 的既有源码阅读材料，以下保留文件路径及对应符号。本文使用源码阅读片段、理论积分与假设时间区间解释行为，未重新读取远端仓库或运行完整求解器。代码按讲解位置分段展示，未保存完整源码的外围分支使用行为说明，不补写未经核对的实现。

### [S1] TargetCalculator 调度

- 定位：`include/ruckig/calculator_target.hpp`，`TargetCalculator::calculate()`、`synchronize()`、`is_input_collinear()`、`continue_calculation()`。
- 使用位置：第 1～6 节。
- 支撑内容：逐轴配置、Brake、Step1、同步候选、Phase 入口、普通时间同步及错误路径。

### [S2] 计算和更新入口

- 定位：`include/ruckig/ruckig.hpp` 的 `calculate()`、`update()`、`validate_input()`；`include/ruckig/calculator.hpp` 的 `Calculator::calculate()`。
- 使用位置：第 1、3.3、4.3、6.6 节。
- 支撑内容：计算入口、输入校验及固定步长采样。

### [S3] 自由度容器

- 定位：`include/ruckig/utils.hpp` 的 `StandardVector`、`StandardSizeVector`，`include/ruckig/calculator_target.hpp` 的构造函数。
- 使用位置：第 2 节。
- 支撑内容：固定与动态自由度、同步候选容量。

### [S4] 输入与同步模式

- 定位：`include/ruckig/input_parameter.hpp`，`ControlInterface`、`Synchronization`、`DurationDiscretization`、`InputParameter::validate()`。
- 使用位置：第 2～5 节。
- 支撑内容：控制接口、目标约束、同步模式及默认配置。

### [S5] 轨迹查询

- 定位：`include/ruckig/trajectory.hpp`，`Trajectory::state_to_integrate_from()`、`at_time()`。
- 使用位置：第 2.3、3.3、6.3 节。
- 支撑内容：已结束主体轨迹的终态外推、后置轨迹采样状态。

### [S6] 一阶、二阶、三阶求解器

- 定位：`src/ruckig/position_first_step1.cpp`、`src/ruckig/position_second_step1.cpp`、`src/ruckig/velocity_second_step1.cpp`；位置及速度三阶 Step1、Step2 实现；`include/ruckig/profile.hpp` 对应积分校验函数。
- 使用位置：第 3.4、6.5 节。
- 支撑内容：不同阶数模型及求解器职责。

### [S7] Brake 与 Profile 数据结构

- 定位：`include/ruckig/brake.hpp`，`BrakeProfile::duration`、`finalize()`、`finalize_second_order()`；`include/ruckig/profile.hpp`，`brake`、`accel`、`set_boundary()`、`set_boundary_for_velocity()`。
- 使用位置：第 3.1～3.3、6.2 节。
- 支撑内容：前置修正积分与主体起点、后置轨迹结构。

### [S8] Block

- 定位：`include/ruckig/block.hpp`，`Block::Interval`、`set_min_profile()`、`is_blocked()`。
- 使用位置：第 4、6.4 节。
- 支撑内容：总时间、不可行区间、边界轨迹复用。

### [S9] 教学计算与技术图

- 类型：确定性理论计算与教学假设，非实机测量。
- 定位：正文各算例的初末状态、阶段时间、运动学积分公式以及 `images/` 下的八张技术图。
- 使用位置：第 3.3～3.4、4.1～4.3、5.1～5.2、6.2～6.3 节。
- 支撑内容：Profile 布局、阶数对比、时间可行域、采样时序、同步方式、轮速及终态外推。图中参数、阶段时间和积分关系均在相应段落给出。

### [S10] 源码许可

- 定位：Ruckig 根目录 `LICENSE`。
- 使用位置：全文源码节选。
- 支撑内容：上游 MIT 许可及版权声明。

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
