<meta name="referrer" content="no-referrer" />

# Ruckig 多轴相位同步：共线判断与比例轨迹生成

> 摘要：结合 XYZ 多轴运动解析 Ruckig 的共线判断、非零参考量、限制轴控制量缩放、阶段时间复制与轨迹校验，说明相位同步如何保持运动比例，以及 AGV 和 H-Bot 的应用方式。

[TOC]

Ruckig 是在线轨迹生成（Online Trajectory Generation，OTG）库，根据初始状态、目标状态和运动限制计算运动轨迹。时间同步（Time）使多个自由度同时达到目标状态，相位同步（Phase）则使参与同步的自由度按照共同的运动比例完成轨迹。对于 XYZ 直线运动、H-Bot 耦合机构和差速底盘的固定半径转弯，这个运动比例十分重要。

## 1. 相位同步在 TargetCalculator 中的位置

`include/ruckig/calculator_target.hpp` 的 `TargetCalculator::calculate()` 已经通过 Step1 得到各轴的最短轨迹及不可行时间区间，并通过 `synchronize()` 选出共同运动时间 `traj.duration` 和提供该时间的限制轴 `limiting_dof`。限制轴已有一条对应的 `Profile`。Phase 同步发生在普通 Time 同步的 Step2 求解之前。[S1]

```mermaid
flowchart TD
    A["Step1：各轴最短轨迹与 Block"] --> B["synchronize()：共同时间与限制轴"]
    B --> C{"存在限制轴且有 Phase 轴"}
    C -->|是| D["is_input_collinear()"]
    D -->|共线| E["复制时间、缩放控制量、校验轨迹"]
    D -->|不共线| F["普通时间同步"]
    C -->|否| F
    E --> G{"满足提前返回条件"}
    G -->|是| H["Result::Working"]
    G -->|否| F
```

`calculate()` 中 Phase 分支的入口：

```cpp
if (limiting_dof && std::any_of(inp_per_dof_synchronization.begin(),
        inp_per_dof_synchronization.end(), [](Synchronization s) {
            return s == Synchronization::Phase;
        })) {
    const Profile& p_limiting = traj.profiles[0][limiting_dof.value()];

    if (is_input_collinear(inp, p_limiting.direction, limiting_dof.value())) {
```

`limiting_dof` 保存限制轴下标，`p_limiting` 引用该轴的轨迹。`std::any_of()` 用于判断一组元素中是否至少有一个满足指定条件。例如三个轴的同步模式分别为 `{Time, Phase, None}`，此处返回 `true`。

| C++ 算法 | 判断条件 | 对 `{Time, Phase, None}` 判断是否为 Phase |
| --- | --- | --- |
| `std::any_of()` | 至少一个满足 | `true` |
| `std::all_of()` | 全部满足 | `false` |
| `std::none_of()` | 没有一个满足 | `false` |

因此只有存在限制轴、且至少有一个轴需要 Phase 同步时，才调用 `is_input_collinear()`，传入输入状态、限制轴的求解方向和限制轴下标。

### 1.1 Time 与 Phase 的运动过程

假设 X、Y 两轴从静止出发，分别移动 100 mm、200 mm，终点速度和加速度均为零。速度限制为 ±150 mm/s，加速度限制为 ±150 mm/s²，Jerk（加加速度）限制为 100 mm/s³。共同运动时间取 4 s。

对于位置接口的 UDDU 七阶段轨迹，Jerk 符号为 `[+, 0, -, 0, -, 0, +]`。在相同的目标、时间和限制下，可以构造以下轨迹：

| 轨迹 | 七阶段时间（s） | Jerk 幅值（mm/s³） | 位移（mm） | 总时间（s） |
| --- | --- | ---: | ---: | ---: |
| Y 轴 | `[1, 0, 1, 0, 1, 0, 1]` | 100 | 200 | 4 |
| X 轴 Time 候选 | `[0.75, 0, 0.75, 1, 0.75, 0, 0.75]` | $640/9$ | 100 | 4 |
| X 轴 Phase 候选 | `[1, 0, 1, 0, 1, 0, 1]` | 50 | 100 | 4 |

![相同运动时间下的归一化进度和 XY 路径](images/01-time-vs-phase.png)

普通 Time 候选的 X 轴具有 1 s 的匀速平台，而 Y 轴没有匀速平台。两个轴都在 4 s 完成运动，但中间的运动进度不同，XY 平面路径可能不是直线。

Phase 候选直接使用 Y 轴的七阶段时间，X 轴的 Jerk 为 Y 轴的一半。因此在整个运动过程中，X 位移始终为 Y 位移的一半。例如 X 移动 25 mm 时，Y 恰好移动 50 mm。

**Time 同步的是结束时间，Phase 同步的还包括运动过程中的比例关系。** 图中的三条轨迹为按所列参数分段积分得到的可行候选，用于说明这一差别。[S4]

## 2. `is_input_collinear()` 的参考向量选择

### 2.1 五个边界状态向量

进入 `is_input_collinear()`，首先计算各自由度的目标位移：[S1]

```cpp
for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
    pd[dof] = inp.target_position[dof] - inp.current_position[dof];
}
```

`pd` 是位置差，不是绝对位置。X 轴从 20 mm 移动到 120 mm，Y 轴从 50 mm 移动到 250 mm，实际位移依然是 100 mm 和 200 mm。

假设 XYZ 三轴具有如下初始状态和目标状态：

| 状态向量 | X（轴 0） | Y（轴 1） | Z（轴 2） | 单位 |
| --- | ---: | ---: | ---: | --- |
| `pd` | 100 | 200 | 50 | mm |
| `current_velocity` | 10 | 20 | 5 | mm/s |
| `current_acceleration` | 2 | 4 | 1 | mm/s² |
| `target_velocity` | 5 | 10 | 2.5 | mm/s |
| `target_acceleration` | 0 | 0 | 0 | mm/s² |

这五组数据都符合 X:Y:Z = 1:2:0.5 的比例。设 $s(t)$ 是从 0 变化到 1 的共同运动进度，则位置轨迹可以表示为：

$$
\begin{aligned}
p_X(t)&=p_{X0}+100s(t),\\
p_Y(t)&=p_{Y0}+200s(t),\\
p_Z(t)&=p_{Z0}+50s(t).
\end{aligned}
$$

如果各轴位置始终满足该比例，对时间求导得到的速度、加速度也必须符合该比例。初始速度是 `(10, 20)` mm/s 时，其方向与位移 `(100, 200)` mm 一致；如果 Y 轴初始速度为 30 mm/s，则初始运动方向已变成 1:3，无法从这一状态直接保持 1:2 的运动比例。

因此 `is_input_collinear()` 检查的是目标位移、初始速度、初始加速度、目标速度和目标加速度这五组边界状态。它们是轨迹起点和终点必须满足的条件。

最大速度、最大加速度、最大 Jerk 不属于边界状态，而是运动约束。例如两个轴的最大 Jerk 都可以是 100 mm/s³，而实际运动分别使用 50 mm/s³ 和 100 mm/s³。约束不需要具有相同的比例。

### 2.2 非零参考分量搜索

`is_input_collinear()` 使用两个变量保存找到的参考量：

```cpp
const Vector<double>* scale_vector = nullptr;
std::optional<size_t> scale_dof;
```

- `scale_vector`：指向一个完整的状态向量。
- `scale_dof`：保存该向量中用于计算比例的非零分量下标。

对于 `pd = {100, 200, 50}`，可以直接使用 X 轴位移 100 作为参考分量，记录 `scale_vector = &pd`、`scale_dof = 0`，就能够得到三个轴的比例 `100:200:50`。

但 Velocity 接口不要求目标位置，Position 接口也可能出现目标位置和当前位置相同的情况。因此参考量不能固定为位移。

`is_input_collinear()` 的参考量搜索逻辑如下（按原判断顺序整理的阅读版）：

```cpp
for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
    if (inp_per_dof_synchronization[dof] != Synchronization::Phase) {
        continue;
    }

    if (inp_per_dof_control_interface[dof] == ControlInterface::Position
        && std::abs(pd[dof]) > eps) {
        scale_vector = &pd;
        scale_dof = dof;
        break;
    }

    if (std::abs(inp.current_velocity[dof]) > eps) {
        scale_vector = &inp.current_velocity;
        scale_dof = dof;
        break;
    }

    if (std::abs(inp.current_acceleration[dof]) > eps) {
        scale_vector = &inp.current_acceleration;
        scale_dof = dof;
        break;
    }

    if (std::abs(inp.target_velocity[dof]) > eps) {
        scale_vector = &inp.target_velocity;
        scale_dof = dof;
        break;
    }

    if (std::abs(inp.target_acceleration[dof]) > eps) {
        scale_vector = &inp.target_acceleration;
        scale_dof = dof;
        break;
    }
}
```

源码先遍历自由度，只处理 Phase 轴，然后按下表顺序检查当前轴的状态。找到第一个非零参考分量就执行 `break`。

| 优先顺序（当前轴） | 参考向量 | 条件 |
| ---: | --- | --- |
| 1 | `pd` | Position 接口且位移非零 |
| 2 | `current_velocity` | 初始速度非零 |
| 3 | `current_acceleration` | 初始加速度非零 |
| 4 | `target_velocity` | 目标速度非零 |
| 5 | `target_acceleration` | 目标加速度非零 |

这里不是先检查所有轴的位移，再检查所有轴的速度。例如 X 轴位移为零，但初始速度非零，源码可能先选择 X 轴的初始速度，而不会继续寻找 Y 轴的非零位移。

只要边界状态确实共线，任意一个非零参考向量都能够表示相同的轴间比例。选择非零分量是为了后续除法，其他状态是否符合这个比例则由共线检查决定。`eps` 是 double 的机器 epsilon，约为 $2.22\times10^{-16}$，这里用来判断参考分量是否非零。[S1]

例如 AGV（Automated Guided Vehicle，自动导引车）使用 Velocity 接口规划左右轮速度：

| 状态 | 左轮 | 右轮 |
| --- | ---: | ---: |
| 初始速度（m/s） | 0.5 | 1.0 |
| 目标速度（m/s） | 1.0 | 2.0 |
| 初始、目标加速度（m/s²） | 0 | 0 |

此时不使用 `pd`，可以选择 `scale_vector = &inp.current_velocity`、`scale_dof = 0`，参考比例仍然为 1:2。如果两轮从静止开始，初始速度和加速度均为零，就继续检查非零的目标速度。

### 2.3 静止状态与全零向量

参考量搜索结束后，`is_input_collinear()` 执行：

```cpp
if (!scale_dof) {
    return false; // Zero everywhere is in theory collinear, but that trivial case is better handled elsewhere
}
```

全零状态的典型场景是 AGV 已经停车，下一条指令仍然要求停车。此时传入 `is_input_collinear()` 的速度接口状态为：

```cpp
inp.current_velocity     = {0.0, 0.0};
inp.current_acceleration = {0.0, 0.0};
inp.target_velocity      = {0.0, 0.0};
inp.target_acceleration  = {0.0, 0.0};
```

对于位置接口，当前位置和目标位置也可以相同，例如都为 `{100.0, 200.0}` mm。这时 `pd = {0, 0}`，并且初末速度、加速度均为零。绝对位置并不需要为零。

全零向量在数学上可以认为是共线的，但它不能提供作为除数的非零分量。因此 `is_input_collinear()` 返回 `false`，不使用该相位同步路径。

这里的 `scale_dof` 是 `std::optional<size_t>`，并不是普通的整数。`!scale_dof` 判断的是 optional 是否为空。

| `scale_dof` 的内容 | `!scale_dof` | 含义 |
| --- | --- | --- |
| `std::nullopt` | `true` | 没有找到参考轴 |
| `0` | `false` | 找到了轴 0 |
| `1` | `false` | 找到了轴 1 |

所以选择第 0 轴不会导致 `return false`。

### 2.4 指针访问与 `operator[]`

`is_input_collinear()` 接下来从选中的参考向量中读取参考分量：

```cpp
const double scale = scale_vector->operator[](*scale_dof);
```

以固定长度数组为例：

```cpp
std::array<double, 3> pd = {100.0, 200.0, 50.0};
const std::array<double, 3>* scale_vector = &pd;
std::optional<size_t> scale_dof = 0;
```

![scale_vector 选择向量，scale_dof 选择分量](images/03-scale-vector-index.png)

`*scale_dof` 先取出 optional 保存的下标 0；`scale_vector->` 通过指针访问 `pd` 这个数组对象；`operator[](0)` 调用数组对象的下标运算符。

下面四种写法在该示例中得到相同的数值：

```cpp
const double a = scale_vector->operator[](*scale_dof);
const double b = (*scale_vector)[*scale_dof];
const double c = (*scale_vector)[scale_dof.value()];
const double d = pd[0];
```

结果均为 100.0。

| 表达式 | 作用 |
| --- | --- |
| `scale_vector` | 数组对象的地址 |
| `*scale_vector` | 取得整个数组对象 |
| `*scale_dof` | 取得 optional 内的下标 |
| `operator[]` | 显式调用下标访问运算符 |

两个 `*` 的操作对象不同：一个是指针，一个是 `std::optional`，不是二级指针。使用这种写法的原因是 `scale_vector` 可以指向五种不同的状态向量，`scale_dof` 也不一定是 0。

## 3. `is_input_collinear()` 的比例一致性检查

### 3.1 参考轴的归一化系数

`is_input_collinear()` 从选中的参考分量计算参考轴的五个状态比例：

```cpp
const double scale = scale_vector->operator[](*scale_dof);

const double pd_scale = pd[*scale_dof] / scale;
const double v0_scale = inp.current_velocity[*scale_dof] / scale;
const double vf_scale = inp.target_velocity[*scale_dof] / scale;
const double a0_scale = inp.current_acceleration[*scale_dof] / scale;
const double af_scale = inp.target_acceleration[*scale_dof] / scale;
```

仍使用 XYZ 的非零状态算例，`scale_vector = &pd`，`scale_dof = 0`，所以 `scale = 100`。各状态的计算结果为：

| 状态 | X（参考轴） | Y | Z | X 轴归一化系数 |
| --- | ---: | ---: | ---: | --- |
| 目标位移（mm） | 100 | 200 | 50 | `pd_scale = 100 / 100 = 1` |
| 初始速度（mm/s） | 10 | 20 | 5 | `v0_scale = 10 / 100 = 0.1` |
| 初始加速度（mm/s²） | 2 | 4 | 1 | `a0_scale = 2 / 100 = 0.02` |
| 目标速度（mm/s） | 5 | 10 | 2.5 | `vf_scale = 5 / 100 = 0.05` |
| 目标加速度（mm/s²） | 0 | 0 | 0 | `af_scale = 0 / 100 = 0` |

这些系数是参考轴各状态与参考分量的比值，并不是新的运动限制。例如 `v0_scale = 0.1` 表示初始速度与位移的关系，单位为 1/s。

### 3.2 各自由度边界状态的比例一致性检查

为了判断一个轴是否共线，只需用参考系数乘以该轴在参考向量中的分量，再与该轴实际状态进行比较。`is_input_collinear()` 在逐轴循环中执行以下判断：[S1]

```cpp
const double current_scale = scale_vector->operator[](dof);

if (
    (inp_per_dof_control_interface[dof] == ControlInterface::Position
        && std::abs(pd[dof] - pd_scale * current_scale) > eps)
    || std::abs(inp.current_velocity[dof] - v0_scale * current_scale) > eps
    || std::abs(inp.current_acceleration[dof] - a0_scale * current_scale) > eps
    || std::abs(inp.target_velocity[dof] - vf_scale * current_scale) > eps
    || std::abs(inp.target_acceleration[dof] - af_scale * current_scale) > eps
) {
    return false;
}
```

当循环处理 Y 轴时，`dof = 1`，`current_scale = pd[1] = 200`。把实际数据代入五个判断条件：

| 判断项 | 理论值（参考系数 × 200） | 实际 Y 轴状态 | 误差 |
| --- | ---: | ---: | ---: |
| `pd` | `1 × 200 = 200` | 200 | 0 |
| `current_velocity` | `0.1 × 200 = 20` | 20 | 0 |
| `current_acceleration` | `0.02 × 200 = 4` | 4 | 0 |
| `target_velocity` | `0.05 × 200 = 10` | 10 | 0 |
| `target_acceleration` | `0 × 200 = 0` | 0 | 0 |

Y 轴五个状态全部符合比例。对于 Z 轴，`current_scale = 50`，理论状态分别为 50、5、1、2.5、0，也符合比例。

如果只将 Y 轴初始速度修改为 30 mm/s，其他参数保持不变，初始速度检查相当于：

```cpp
// 将示例中的实际值代入比较式
std::abs(30.0 - 0.1 * 200.0) > eps
```

理论速度为 20 mm/s，实际速度为 30 mm/s，相差 10 mm/s。该条件成立，整个 `if` 返回 `false`。

![初始速度为 10:20 与 10:30 时的共线关系](images/02-collinear-check.png)

五项条件使用 `||` 连接，任何一个需要检查的状态不满足比例，即结束本次共线检查。不需要计算向量夹角或三角函数。

位移检查额外判断 `ControlInterface::Position`，因为 Velocity 接口不要求达到某个目标位置。对于 Velocity，只需检查初末速度和加速度的比例。

共线也可以包含负比例或零分量。例如 X、Y 的位移为 100 mm、-50 mm，只要其他边界状态也满足 1:-0.5 的关系，仍然共线；某一轴位移及初末速度、加速度均为零，也可以满足比例为零的关系。

## 4. `new_phase_control` 的控制量缩放

### 4.1 参考轴与限制轴

`scale_dof` 和 `limiting_dof` 是两个不同的下标。参考轴用于检查运动比例，限制轴提供已选出的轨迹结构。

以 X、Y 两轴静止到静止的直线移动为例：

| 参数 | X 轴 | Y 轴 |
| --- | ---: | ---: |
| 目标位移（mm） | 100 | 200 |
| 最大速度（mm/s） | 150 | 150 |
| 最大加速度（mm/s²） | 150 | 150 |
| 最大 Jerk（mm/s³） | 100 | 100 |

参考向量搜索先找到 X 轴的位移 100，得到 `scale_dof = 0`；Y 轴需要移动更远的距离，是本例的限制轴，`limiting_dof = 1`。Y 轴最短轨迹时间为 4 s。

`is_input_collinear()` 在进入比例检查循环之前，还计算限制轴的参考分量和带方向的控制量：

```cpp
const double scale_limiting = scale_vector->operator[](limiting_dof);

double control_limiting =
    (limiting_direction == Profile::Direction::UP)
    ? inp.max_jerk[limiting_dof]
    : -inp.max_jerk[limiting_dof];

if (std::isinf(inp.max_jerk[limiting_dof])) {
    control_limiting =
        (limiting_direction == Profile::Direction::UP)
        ? inp.max_acceleration[limiting_dof]
        : inp_min_acceleration[limiting_dof];
}
```

`scale_limiting` 相当于 `pd[1] = 200`。`limiting_direction` 来自 `p_limiting.direction`，表示轨迹求解时采用的方向；UP 使用正向控制量，DOWN 使用反向控制量。三阶轨迹使用带符号的 Jerk 上限，二阶轨迹（Jerk 为无穷大）使用加速度限制。[S1]

`std::isinf()` 判断浮点数是否为无穷大，Ruckig 用 `std::numeric_limits<double>::infinity()` 表示不限制相应的导数。对于本例的三阶位置轨迹，Y 轴采用 UP 方向，得到 `control_limiting = 100` mm/s³。

### 4.2 共线检查通过后的控制量计算

`is_input_collinear()` 的逐轴循环只处理 Phase 轴。每个轴先执行五项共线检查，全部通过后，执行该循环中的控制量赋值：

```cpp
new_phase_control[dof] = control_limiting * current_scale / scale_limiting;
```

最后这一行控制量计算就是相位同步的核心：

$$
u_i=u_L\frac{s_i}{s_L}
$$

其中 $u_L$ 是限制轴的带符号控制量，$s_i$ 是当前轴参考分量，$s_L$ 是限制轴参考分量。三阶模型中 $u$ 表示 Jerk，二阶模型中表示加速度。

| 计算项 | X 轴 | Y 轴 |
| --- | ---: | ---: |
| `current_scale` | 100 | 200 |
| `scale_limiting` | 200 | 200 |
| `control_limiting`（mm/s³） | 100 | 100 |
| `new_phase_control`（mm/s³） | `100 × 100 / 200 = 50` | `100 × 200 / 200 = 100` |

因此 X 使用 50 mm/s³，Y 使用 100 mm/s³。运动幅值较小的轴降低本次轨迹的控制量，跟随限制轴的运动节奏。原来的 `inp.max_jerk` 并没有被修改。

完成全部 Phase 轴的检查和控制量计算后，`is_input_collinear()` 返回 `true`，控制权回到 `TargetCalculator::calculate()`。

## 5. Phase 轨迹生成

### 5.1 复制阶段时间与控制符号

`calculate()` 中 `is_input_collinear()` 返回 `true` 后，逐个处理其他 Phase 自由度：[S1]

```cpp
bool found_time_synchronization {true};

for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
    if (!inp.enabled[dof]
        || dof == limiting_dof
        || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
        continue;
    }
```

| 跳过条件 | 原因 |
| --- | --- |
| `!inp.enabled[dof]` | 轴未启用 |
| `dof == limiting_dof` | 限制轴已经具有轨迹 |
| 同步模式不是 Phase | 该循环只处理 Phase 轴 |

`calculate()` 在当前轴的循环中读取 Profile，并复制限制轴的阶段时长和控制符号：

```cpp
Profile& p = traj.profiles[0][dof];

const double t_profile = traj.duration - p.brake.duration - p.accel.duration;

p.t = p_limiting.t;
p.control_signs = p_limiting.control_signs;
```

`t_profile` 是当前轴的主体轨迹时间，即总时间扣除前置修正和后置修正的时间。相位同步并不是直接复制整个 `Profile`，而是复制 `p.t` 和 `p.control_signs`，再使用各轴自己的边界状态与 `new_phase_control[dof]` 进行积分。

### 5.2 相同阶段时间下的比例积分

在 `calculate()` 的 Phase 分支中，假设没有前置修正，限制轴 Y 已得到一条 4 s 的 UDDU 轨迹，`p_limiting.t` 中保存的阶段时间为：

```cpp
p_limiting.t = {1, 0, 1, 0, 1, 0, 1};
```

X 轴复制相同的七阶段时间，但使用一半的 Jerk。

| 阶段下标 | 阶段时间（s） | X 轴 Jerk（mm/s³） | Y 轴 Jerk（mm/s³） |
| ---: | ---: | ---: | ---: |
| 0 | 1 | 50 | 100 |
| 1 | 0 | 0 | 0 |
| 2 | 1 | -50 | -100 |
| 3 | 0 | 0 | 0 |
| 4 | 1 | -50 | -100 |
| 5 | 0 | 0 | 0 |
| 6 | 1 | 50 | 100 |

对于每一段恒定 Jerk，设该段初始状态为 $p_s,v_s,a_s$，经过时间 $\tau$ 后：[S2][S3]

$$
\begin{aligned}
a&=a_s+j\tau,\\
v&=v_s+a_s\tau+\frac{1}{2}j\tau^2,\\
p&=p_s+v_s\tau+\frac{1}{2}a_s\tau^2+\frac{1}{6}j\tau^3.
\end{aligned}
$$

两轴都从静止出发，Jerk 始终为 1:2，各阶段的时间完全相同，积分后的加速度、速度、相对位移也就始终保持 1:2。若初始速度和加速度非零，它们也必须具有同样的比例，这就是前面共线检查初始状态的原因。

![X 与 Y 的 Jerk、加速度、速度和位移波形](images/04-phase-profile-waveforms.png)

| 时间（s） | X 位移（mm） | Y 位移（mm） | X 速度（mm/s） | Y 速度（mm/s） | X 加速度（mm/s²） | Y 加速度（mm/s²） |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | 8.333 | 16.667 | 25 | 50 | 50 | 100 |
| 2 | 50 | 100 | 50 | 100 | 0 | 0 |
| 3 | 91.667 | 183.333 | 25 | 50 | -50 | -100 |
| 4 | 100 | 200 | 0 | 0 | 0 | 0 |

图和表由所列的七阶段时间直接积分得到。[S4] 2 s 时两个轴均完成 50% 的目标位移，4 s 时同时到达目标。Phase 不需要再为 X 轴独立求解七阶段的时间方程，而是直接使用限制轴的时间结构，通过缩放 Jerk 构造轨迹。

## 6. `check_with_timing()` 的运动约束校验

### 6.1 按控制接口和轨迹阶数执行校验

`calculate()` 的相位同步循环复制阶段时间以后，根据 Position / Velocity、有限 Jerk / 无限 Jerk、控制符号等条件选择校验函数。对于三阶位置轨迹，UDDU 分支调用：[S1]

```cpp
found_time_synchronization &=
    p.check_with_timing<
        Profile::ControlSigns::UDDU,
        Profile::ReachedLimits::NONE
    >(
        t_profile,
        new_phase_control[dof],
        inp.max_velocity[dof],
        inp_min_velocity[dof],
        inp.max_acceleration[dof],
        inp_min_acceleration[dof],
        inp.max_jerk[dof]
    );
```

UDUD 分支采用相同的参数，控制符号模板改为 `Profile::ControlSigns::UDUD`。不同接口与阶数的分发关系为：

| 控制接口 | 条件 | 校验使用的控制量 | 检查内容 |
| --- | --- | --- | --- |
| Position 三阶 | Jerk 有限 | 带符号 Jerk | 对应 UDDU / UDUD 结构，位置、速度、加速度及运动限制 |
| Position 二阶 | Jerk 无限、加速度有限 | 带符号加速度 | 对应控制符号，位置、速度及相关限制 |
| Position 一阶 | Jerk 和加速度均无限 | 一阶速度轨迹 | 位移和速度限制 |
| Velocity 三阶 | Jerk 有限 | 带符号 Jerk | 速度、加速度及相关限制 |
| Velocity 二阶 | Jerk 无限 | 带符号加速度 | 速度状态及加速度限制 |

三阶位置分支的最后一个实参 `inp.max_jerk[dof]` 是该轴原本的 Jerk 上限，而 `new_phase_control[dof]` 是此次构造轨迹所使用的实际 Jerk。这两个量可能不同。

进入 `include/ruckig/profile.hpp` 中的 `Profile::check_with_timing()`，七参数重载先检查 Jerk 幅值，再调用六参数重载；六参数重载最终进入 `check()`：[S2]

```cpp
template<ControlSigns control_signs, ReachedLimits limits>
inline bool check_with_timing(double tf, double jf, double vMax, double vMin,
                              double aMax, double aMin, double jMax) {
    return (std::abs(jf) < std::abs(jMax) + j_eps)
        && check_with_timing<control_signs, limits>(tf, jf, vMax, vMin, aMax, aMin);
}
```

`Profile::check_with_timing()` 六参数重载的实际校验语句为：

```cpp
return check<control_signs, limits>(jf, vMax, vMin, aMax, aMin); // && (std::abs(t_sum.back() - tf) < t_precision);
```

因此当前三阶校验首先确认实际 Jerk 未超过上限，随后根据 `p.t` 和控制符号重新建立分段状态，检查阶段时间、最终位置、速度、加速度及相应运动限制。总时长的独立误差比较在该版本中为注释状态。

例如限制轴使用 100 mm/s³，另一轴根据比例计算得到 50 mm/s³。若当前轴的 Jerk 上限为 40 mm/s³，这条复制候选就会在七参数重载中返回 `false`；若上限为 100 mm/s³，则继续积分和其余检查。

### 6.2 `ReachedLimits::NONE` 的作用

相位同步调用 `check_with_timing()` 时使用 `ReachedLimits::NONE`，而不是直接沿用限制轴的极限平台分类。

假设限制轴达到了自身的最大加速度 100 mm/s²，另一轴只需要按照 1:2 的比例达到 50 mm/s²。如果两轴最大加速度均为 100 mm/s²，就不能要求后一轴也达到最大加速度。因此使用 `NONE`，不强制候选达到特定极限平台，但仍检查运动限制和终点状态。

`calculate()` 完成当前轴的对应校验后，执行：

```cpp
p.limits = p_limiting.limits;
```

这条语句保存限制轴的轨迹分类标记。实际的轨迹状态由前面的积分和校验生成。

### 6.3 `&=` 累计相位同步结果

`found_time_synchronization` 初始为 `true`，每个轴的校验结果通过 `&=` 累计：

```cpp
found_time_synchronization &= check_result;
```

在 `calculate()` 中，该表达式等价于：

```cpp
found_time_synchronization = found_time_synchronization & check_result;
```

| 原来的结果 | 当前轴校验 | 更新后的结果 |
| --- | --- | --- |
| `true` | `true` | `true` |
| `true` | `false` | `false` |
| `false` | `true` | `false` |
| `false` | `false` | `false` |

只要有一个轴校验失败，总结果就变成 `false`。与 `&&` 不同，按位与运算没有短路行为，所以即使某个轴已经失败，后面的轴仍会执行相应的校验函数。

## 7. Phase 分支的返回与回退

回到 `TargetCalculator::calculate()`，相位同步循环结束后执行：[S1]

```cpp
if (found_time_synchronization
    && std::all_of(inp_per_dof_synchronization.begin(),
        inp_per_dof_synchronization.end(), [](Synchronization s) {
            return s == Synchronization::Phase || s == Synchronization::None;
        })) {
    return Result::Working;
}
```

直接返回 `Working` 需要满足两个条件：相位轨迹校验全部通过；所有轴的同步配置均为 Phase 或 None。None 轴已有独立轨迹。

| X 轴 | Y 轴 | Z 轴 | 相位轨迹校验成功后的处理 |
| --- | --- | --- | --- |
| Phase | Phase | Phase | 直接返回 `Working` |
| Phase | Phase | None | 直接返回 `Working` |
| Phase | Phase | Time | 继续普通时间同步 |
| Phase | Phase | TimeIfNecessary | 继续普通时间同步 |

```mermaid
flowchart TD
    A["is_input_collinear()"] -->|true| B["复制阶段时间并重新积分"]
    A -->|false| E["Time Synchronization"]
    B --> C{"found_time_synchronization"}
    C -->|false| E
    C -->|true| D{"all_of：Phase 或 None"}
    D -->|是| F["return Result::Working"]
    D -->|否| E
```

没有满足上述返回条件时，代码继续进入 `calculate()` 后面的 `// Time Synchronization` 循环。Phase 失败后转为普通时间同步，不再要求各轴始终保持固定的运动比例。`Working` 表示轨迹计算成功。

## 8. 相位同步的运动学应用

### 8.1 AGV 轮速比例与固定转弯半径

差速底盘的左、右轮线速度分别为 $v_L$、$v_R$，轮距为 $B$。车体中心线速度与角速度为：

$$
v=\frac{v_R+v_L}{2},\qquad \omega=\frac{v_R-v_L}{B}
$$

车体中心的转弯半径（角速度非零时）为：

$$
R=\frac{v}{\omega}=\frac{B}{2}\frac{v_R+v_L}{v_R-v_L}
$$

由此可见，固定转弯半径的关键不是左右轮的绝对速度，而是它们的速度比例。只要保持固定比例，就可以在转弯过程中同时加速或减速，而不改变理想转弯半径。

假设轮距为 0.4 m，两轮从静止加速，目标速度分别为 0.4 m/s 和 1.0 m/s，最大加速度均为 0.2 m/s²。使用二阶速度轨迹：

| 同步方式 | 左轮 | 右轮 | 达到目标速度 |
| --- | --- | --- | --- |
| None | 0.2 m/s² 加速至 0.4 m/s 后匀速 | 0.2 m/s² 加速至 1.0 m/s | 2 s / 5 s |
| Phase 成功 | 0.08 m/s² 加速 | 0.2 m/s² 加速 | 都在 5 s |

在 0～5 s 的时间范围内，None 模式对应 $v_L=\min(0.2t,0.4)$、$v_R=0.2t$；Phase 轨迹对应 $v_L=0.08t$、$v_R=0.2t$。

![两轮独立加速与比例加速时的速度和曲率对比](images/05-agv-wheel-ratio.png)

None 模式下前 2 s 两轮速度相等，机器人先直行。2 s 后左轮已经达到目标速度，右轮继续加速，曲率逐渐增大。Phase 模式下，左右轮从开始运动就保持 0.4:1 的速度比例，因此转弯半径保持约 0.467 m，对应曲率约 2.143 m⁻¹。图中曲率为 $\kappa=\omega/v$，静止时没有确定的瞬时曲率。[S4]

对于直线运动，只要 $v_L=v_R$ 即可。两轮初始状态、目标状态和限制完全相同，使用 None 也能得到相同的速度轨迹。Phase 的作用是主动保持比例，而不是专门用于转弯。

例如底盘已在直行时，收到新的转弯指令：

```cpp
current_velocity = {0.5, 0.5};
target_velocity  = {0.4, 1.0};
```

初始速度比例为 1:1，目标速度比例为 0.4:1，这两组状态不共线。`is_input_collinear()` 会返回 `false`，进入普通时间同步。

| 运动场景 | Phase 的作用 |
| --- | --- |
| 直线加减速 | 保持两轮 1:1 |
| 固定半径转弯时加减速 | 保持对应的轮速比例 |
| 角速度和线速度等比例变化 | 角速度可以变化，转弯半径仍然不变 |
| 从直线进入弯道 | 初末轮速比例不同，无法使用一个固定比例覆盖整个过程 |
| 转弯半径持续变化 | 需要规划变化的曲率关系 |

需要改变转弯半径时，可以由路径规划或底盘运动模型确定 $v(t)$ 和 $\omega(t)$，再分配左右轮速度：

$$
v_L=v-\frac{B}{2}\omega,\qquad v_R=v+\frac{B}{2}\omega
$$

### 8.2 H-Bot 的 YZ 耦合与直线、圆弧运动

以 YZ 平面耦合的 H-Bot 为例，假设两个电机的等效线位移为 $q_A$、$q_B$，运动学关系为：

$$
q_A=Y+Z,\qquad q_B=Y-Z
$$

反向计算为：

$$
Y=\frac{q_A+q_B}{2},\qquad Z=\frac{q_A-q_B}{2}
$$

实际符号和传动比例由皮带绕法、电机安装方向确定。

假设 YZ 平面从 `(0, 0)` 移动到 `(100, 50)` mm，对应两个电机的位移分别为 150 mm 和 50 mm。只要两个电机始终保持 3:1 的相对位移比例，就可以使 YZ 平面沿直线运动。

| 运动进度 | 电机 A（mm） | 电机 B（mm） | Y（mm） | Z（mm） |
| ---: | ---: | ---: | ---: | ---: |
| 0% | 0 | 0 | 0 | 0 |
| 25% | 37.5 | 12.5 | 25 | 12.5 |
| 50% | 75 | 25 | 50 | 25 |
| 75% | 112.5 | 37.5 | 75 | 37.5 |
| 100% | 150 | 50 | 100 | 50 |

![H-Bot 的固定比例直线运动与变化方向的圆弧运动](images/06-hbot-path-geometry.png)

Phase 适合这种固定比例的直线运动。圆弧则不同。例如半径为 100 mm 的四分之一圆可以表示为：

$$
Y=100\cos\theta,\qquad Z=100\sin\theta
$$

当 $\theta$ 从 0 变化至 $\pi/2$ 时，圆弧的切线方向持续改变，Y 和 Z 的速度比例也持续改变，两个电机不能始终采用同一个位移比例。[S4]

直线或圆弧均可先定义几何路径，再使用 Ruckig 规划单个路径进度 $s$（或者圆弧角度 $\theta$），计算 Y、Z 的运动状态，最后通过 H-Bot 逆运动学得到电机指令。圆弧的路径进度限制还需要考虑向心加速度和电机实际约束。

### 8.3 多轴机构的同步方式

| 设备或任务 | 同步方式与运动关系 |
| --- | --- |
| XYZ 点到点定位 | Time，使各轴同时到达；静止目标允许提前结束时可选 TimeIfNecessary |
| Delta 并联机器人（蜘蛛手）点到点抓取 | Time，使各关节同时完成；关节与末端的映射为非线性，关节同步不等于末端直线 |
| H-Bot、XYZ 直线移动 | Phase，使线性坐标或电机位移保持所需比例 |
| CNC（计算机数字控制）直线加工、3D 打印 | 需要保持路径轮廓；可使用明确的标量路径进度规划并转换为各轴状态 |

Ruckig 负责受速度、加速度、Jerk 限制的运动状态生成；直线、圆弧和连续几何路径的定义与插补属于路径规划。相位同步是保持固定运动比例的方法，而不是任意曲线插补器。

## 资料来源

### [S1] TargetCalculator 与输入参数

- 版本：Ruckig commit `14c9814ff00e683daa3877028b422411d2264653`。
- 定位：`include/ruckig/calculator_target.hpp`，`is_input_collinear()`（第 44～121 行）、`calculate()` 的 Phase Synchronization 分支（第 392～457 行）；`include/ruckig/input_parameter.hpp`，`Synchronization` 与 `ControlInterface`。
- 使用位置：第 1～7 节。
- 支撑内容：调用顺序、参考量、共线判断、控制量、阶段时间复制和返回分支。

### [S2] Profile 轨迹校验

- 定位：同版本的 `include/ruckig/profile.hpp`，`check()`、`check_with_timing()`（第 172～281 行）、`ControlSigns`、`ReachedLimits`。
- 使用位置：第 5～6 节。
- 支撑内容：轨迹结构、积分校验及 Jerk 幅值检查。

### [S3] 运动学积分及源码许可

- 定位：同版本的 `include/ruckig/utils.hpp`（恒定 Jerk 积分）、项目根目录 `LICENSE`（MIT）。
- 使用位置：第 5 节及源码节选。
- 支撑内容：恒定 Jerk 分段积分及 MIT 许可。

### [S4] 理论算例与技术图

- 文件：`images/` 中六张技术图及正文对应参数。
- 使用位置：第 1.1、2.4、3.2、5.2、8 节。
- 支撑内容：正文的阶段时间、恒定 Jerk 积分、差速运动学及 H-Bot 线性变换。六张技术图采用这些参数进行理论计算。

源码节选来自既有学习材料，参考量搜索为保留实际判断顺序的阅读版。本文未重新运行完整 Ruckig 求解器。
