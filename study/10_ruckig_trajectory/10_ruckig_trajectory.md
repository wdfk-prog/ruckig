<meta name="referrer" content="no-referrer" />

# Ruckig 轨迹采样与状态查询：Trajectory 的阶段定位、积分与位置反查

> 摘要：结合 trajectory.hpp 与 Profile 源码，解析 Section 和七阶段时间索引、指定时刻采样、Brake 与终态外推，并说明位置极值及首次经过指定位置的求解方法与使用边界。

[TOC]

Ruckig 是在线轨迹生成（Online Trajectory Generation，OTG）库，在速度、加速度和 Jerk（加加速度）限制下计算从当前运动状态到目标运动状态的轨迹。Step1、Block、时间同步、相位同步和 Step2 已经确定各轴的阶段时间及运动状态，最终将结果写入 `Trajectory`。在嵌入式控制循环中，下一步不再是重新推导轨迹，而是查询指定时刻的运动状态，将位置或速度指令交给伺服控制器。[S1][S2][S3]

## 1. 从规划到采样：`Trajectory` 的入口

`Ruckig::calculate()` 负责规划整条轨迹，`Trajectory::at_time()` 负责查询轨迹中的一个时间点。在线控制接口 `Ruckig::update()` 则组织必要的重新规划和下一控制拍的采样。[S2]

`include/ruckig/ruckig.hpp` 中采样相关的连续源码如下，全文的上游源码节选遵循 MIT 许可。[S2][S9]

```cpp
const size_t old_section = output.new_section;
output.time += delta_time;
output.trajectory.at_time(output.time, output.new_position, output.new_velocity, output.new_acceleration, output.new_jerk, output.new_section);
output.did_section_change = (output.new_section > old_section);  // Report only forward section changes
```

`delta_time` 是配置的采样步长。例如 MCU（Microcontroller Unit，微控制器）以 10 ms 为周期调用 `update()`，每次调用将轨迹时间推进 0.01 s。发生重新规划时，`update()` 将 `output.time` 重置为零，再执行上述采样。这里的时间不是直接读取 RTOS（Real-Time Operating System，实时操作系统）时钟得到的实际经过时间。

```mermaid
flowchart TD
    A["TargetCalculator：生成各轴 Profile"] --> B["Trajectory：保存完整轨迹"]
    C["update()：推进配置采样时间"] --> D["Trajectory::at_time(time)"]
    B --> D
    E["外部调用 at_time(time)"] --> D
    D --> F["state_to_integrate_from()：寻找积分起点"]
    F --> G["回调 set_integrate：恒定 Jerk 积分"]
    G --> H["输出 p、v、a、j 及 Section"]
```

离线计算成功后也可以直接调用 `at_time()`，不必先执行之前的所有采样点。Trajectory 本身不负责线程定时、硬件反馈或实际指令下发。本文重点是 `include/ruckig/trajectory.hpp` 中的数据组织、采样过程及查询接口，`update()` 的输入变化检测和重新规划细节属于后续入口分析。

## 2. Trajectory 的数据结构

### 2.1 Section 与 Profile 是什么关系？

`Trajectory` 的成员定义如下：[S1]

```cpp
template<size_t DOFs = 0, template<class, size_t> class CustomVector = StandardVector>
class Trajectory {
#if defined WITH_CLOUD_CLIENT
    template<class T> using Container = std::vector<T>;
#else
    template<class T> using Container = std::array<T, 1>;
#endif

    template<class T> using Vector = CustomVector<T, DOFs>;

    friend class TargetCalculator<DOFs, CustomVector>;
    friend class WaypointsCalculator<DOFs, CustomVector>;

    Container<Vector<Profile>> profiles;

    double duration {0.0};
    Container<double> cumulative_times;

    Vector<double> independent_min_durations;

    size_t continue_calculation_counter {0};
```

`DOFs`（Degrees of Freedom，自由度数量）在这里可以理解为独立控制的运动轴数。`profiles` 具有两层容器：第一层为 Section（轨迹段），第二层为该段中的各个自由度。

```text
profiles[section][dof]

                    X 轴          Y 轴          Z 轴
Section 0       Profile[0]    Profile[1]    Profile[2]
Section 1       Profile[0]    Profile[1]    Profile[2]
Section 2       Profile[0]    Profile[1]    Profile[2]
```

普通的起点到终点规划只使用 Section 0；若未定义 `WITH_CLOUD_CLIENT`，外层容器就是长度为 1 的 `std::array`。例如使用默认向量类型的 `Trajectory<3>`，`profiles` 等价于：

```cpp
std::array<std::array<Profile, 3>, 1> profiles;
```

因此在前面的 `TargetCalculator::calculate()` 中，逐轴计算时一直使用 `traj.profiles[0][dof]`。[S3]

每个 Section 的单轴 Profile 又具有独立的七阶段时间和八组边界状态。`profile.hpp` 中的相关成员如下：[S4]

```cpp
std::array<double, 7> t, t_sum, j;
std::array<double, 8> a, v, p;

//! Brake sub-profiles
BrakeProfile brake, accel;

//! Target (final) kinematic state
double pf, vf, af;
```

```text
              Section 中的一个单轴 Profile
边界下标      0       1       2       3       4       5       6       7
              |-------|-------|-------|-------|-------|-------|-------|
阶段下标          0       1       2       3       4       5       6
时间              t[0]    t[1]    t[2]    t[3]    t[4]    t[5]    t[6]
状态          p/v/a[0]                                              p/v/a[7]
```

| 变量 | 实际含义 |
| --- | --- |
| `duration` | 整条 Trajectory 的总运动时间 |
| `cumulative_times[i]` | 第 i 个 Section 的累计结束时间 |
| `independent_min_durations[dof]` | Step1 得到的各轴独立最短总时间 |
| `p.t[i]` | 某个 Profile 内第 i 个主体阶段的持续时间 |
| `p.t_sum[i]` | 同一个 Profile 主体阶段的累计结束时间 |
| `p.p[i]`、`p.v[i]`、`p.a[i]` | 第 i 个阶段边界的运动状态 |
| `p.j[i]` | 第 i 个阶段的恒定 Jerk |

`cumulative_times` 和 `t_sum` 都是累计时间数组，但前者用于定位 Section，后者用于定位单轴 Profile 的主体阶段。Brake 有独立的时间与边界状态，不计入主体 `t_sum`。

### 2.2 多个 Section 为什么有用？

Section 对应相邻路径点之间的一段运动，并不是七阶段 S 型轨迹中的单个 Jerk 阶段。例如 A 到 D 的运动需要依次经过 B、C 两个中间点，就可以形成三个 Section：A 到 B、B 到 C、C 到 D。

Community 本地计算器处理单段 state-to-state（状态到状态）轨迹；如果编译启用 Cloud Client 并提供非空的 `intermediate_positions`，且全局控制接口为 Position，`Calculator::calculate()` 将请求交给 `WaypointsCalculator`。README 描述的 Community 多路径点计算通过云端 API 完成，Pro 支持本地多路径点规划。云端请求不具备本地硬实时控制所要求的确定性，实际云服务可用性需单独确认。[S6]

普通本地版本完全可以分多次调用计算器，依次经过多个位置。区别在于：调用者需要为每段选定目标速度和加速度；多点联合规划能够同时考虑相邻段的边界状态，避免无意义的停车。

假设一条直线模组需要从 0 mm 经过 100 mm，再到达 200 mm，初末状态静止。使用同样的限制：最大速度 80 mm/s、最大加速度 65 mm/s²、最大 Jerk 50 mm/s³。以下两个理论候选均满足限制，采用 UDDU 结构，实际非零 Jerk 段依次为 $+J,-J,-J,+J$，每个候选的四个非零阶段等长。[S8]

| 候选 | 非零 Jerk 阶段长度 | 通过中间点的速度 | 完成时间 |
| --- | ---: | ---: | ---: |
| 两条独立的静止到静止轨迹 | 每段 1 s | 0 mm/s | 8 s |
| 一条连续通过的轨迹 | $\sqrt[3]{2}$ s | 约 79.37 mm/s | 约 5.04 s |

![两次独立规划在中间点停车与连续候选带速度通过的对比](images/01-waypoint-comparison.png)

图中的连续候选在 100 mm 处仍然具有非零速度，无需再次从静止起步。两个候选均为分段恒定 Jerk 理论积分，并非 Community 与 Pro 实测性能对比；单段规划也可以实现这条直线上的连续运动，或由上层为 B 点指定适当的非零目标速度与加速度。

多路径点联合规划对 Delta 并联机器人（蜘蛛手）的抬升、转移和下降，XYZ/H-Bot 的连续搬运，以及关节机械臂的多点运动都有价值。但路径点只描述必须经过的运动位置，不自动保证段间直线、圆弧、避障或加工轮廓。CNC（Computer Numerical Control，计算机数字控制）与 3D 打印还需要几何插补和路径约束。AGV（Automated Guided Vehicle，自动导引车）的 MCU 速度平滑通常是左右轮当前速度到目标速度的状态规划，本地单段求解已可满足这一职责。地图路径点则由导航和路径跟踪层处理。

### 2.3 构造及内存容量

固定自由度、动态自由度的容器选择与前面的 `TargetCalculator` 一致。[S1][S5]

```cpp
template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
Trajectory(): degrees_of_freedom(DOFs) {
#if defined WITH_CLOUD_CLIENT
    resize(0);
#endif
}

template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
Trajectory(size_t dofs): degrees_of_freedom(dofs) {
#if defined WITH_CLOUD_CLIENT
    resize(0);
#endif

    profiles[0].resize(dofs);
    independent_min_durations.resize(dofs);
}
```

固定自由度的无云端版本使用编译期容量；动态自由度版本在构造时为 Section 0 的轴容器和独立最短时间分配容量。Cloud Client 分支的 `resize(max_number_of_waypoints)` 将外层轨迹和累计时间容器调整到 `max_number_of_waypoints + 1`；动态自由度的重载进一步调整各段的轴容器。对应的多路径点构造函数用于提前准备容量，不表示已经生成有效轨迹。`continue_calculation_counter` 是保留的内部计算状态成员，不参与本文所述采样分支。

## 3. `at_time()`：积分参数怎样传递给输出？

### 3.1 完整的多自由度采样入口

`Trajectory::at_time()` 接收查询时间和输出引用，返回该时刻的运动状态。[S1]

```cpp
void at_time(double time, Vector<double>& new_position, Vector<double>& new_velocity,
             Vector<double>& new_acceleration, Vector<double>& new_jerk, size_t& new_section) const {
    if constexpr (DOFs == 0) {
        if (degrees_of_freedom != new_position.size() || degrees_of_freedom != new_velocity.size()
            || degrees_of_freedom != new_acceleration.size() || degrees_of_freedom != new_jerk.size()) {
            throw RuckigError("mismatch in degrees of freedom (vector size).");
        }
    }

    state_to_integrate_from(time, new_section, [&](size_t dof, double t, double p, double v, double a, double j) {
        std::tie(new_position[dof], new_velocity[dof], new_acceleration[dof]) = integrate(t, p, v, a, j);
        new_jerk[dof] = j;
    });
}
```

以上为源码的等义换行展示。动态自由度需要检查输出向量长度；固定自由度默认由数组类型确定容量。

`state_to_integrate_from()` 是内部模板函数，第三个参数 `Func&& set_integrate` 接收这里传入的 Lambda 回调。`[&]` 以引用方式捕获外部输出变量；内部函数在找到某轴对应的阶段后调用 `set_integrate(dof, t, p, v, a, j)`。回调再通过 `integrate()` 计算状态，并用 `std::tie()` 将返回的元组解包写入三个输出容器。Jerk 直接使用当前阶段的常量。

### 3.2 整体采样分支

真实执行入口是 `state_to_integrate_from()`。它先检查整条轨迹是否结束，再定位 Section；进入逐轴循环后检查 Brake、该轴主体是否提前结束，最后才搜索正常七阶段。[S1]

```mermaid
flowchart TD
    A["state_to_integrate_from(time)"] --> B{"time >= duration"}
    B -->|是| C["最后一个 Section：逐轴按终态外推，返回"]
    B -->|否| D["upper_bound(cumulative_times)：定位 Section"]
    D --> E["逐轴读取 Profile 与段内时间"]
    E --> F{"仍处于 Brake？"}
    F -->|是| G["定位 Brake 阶段并回调"]
    F -->|否| H["必要时扣除 Brake 时长"]
    H --> I{"主体时间已结束？"}
    I -->|是| J["从主体终态按 Jerk = 0 外推"]
    I -->|否| K["upper_bound(t_sum)：定位主体阶段"]
    K --> L["扣除已完成阶段时长并回调"]
    G --> M["处理下一轴"]
    J --> M
    L --> M
```

以下先建立正常采样所需的时间坐标，再分别解释 Brake 与终态分支。各段代码均为实际执行函数中的连续逻辑单元；真实分支优先级以上图为准。Accel 后置轨迹采样代码已被整段注释，不参与执行。

## 4. 两层 `upper_bound()`：定位 Section 与主体阶段

### 4.1 先定位 Section

当 `time < duration` 时，函数执行以下代码：[S1]

```cpp
const auto new_section_ptr = std::upper_bound(cumulative_times.begin(), cumulative_times.end(), time);
new_section = std::distance(cumulative_times.begin(), new_section_ptr);
double t_diff = time;
if (new_section > 0) {
    t_diff -= cumulative_times[new_section - 1];
}

for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
    const Profile& p = profiles[new_section][dof];
    double t_diff_dof = t_diff;
```

`std::upper_bound()` 在有序数组中寻找第一个严格大于查询值的元素，`std::distance()` 计算从容器起点到该迭代器的距离，此处即下标。

例如三个 Section 的累计结束时间为 `{2.0, 5.0, 9.0}`，查询 `time = 6.0 s`：

```text
全局时间        0          2                  5                      9 s
                |----------|------------------|----------------------|
Section              0              1                   2
累计时间下标               [0]                [1]                    [2]
                                              |----|
                                                   time = 6 s
                                              < 1 s >
```

第一个严格大于 6 的值是 9，因此 `new_section = 2`。扣除前两个 Section 的累计时长 5 s，得到当前 Section 已经过的时间 `t_diff = 1 s`。

| 全局查询时间 | Section 下标 | 段内时间 |
| ---: | ---: | ---: |
| 1 s | 0 | 1 s |
| 2 s | 1 | 0 s |
| 5 s | 2 | 0 s |
| 6 s | 2 | 1 s |
| 9 s | 结束标记 3 | 走终态外推分支，不访问 `profiles[3]` |

对于无云端的普通单 Section 轨迹，规划时间范围内 `new_section = 0`，`t_diff = time`。每个轴复制一份 `t_diff_dof`，是因为各轴 Brake 和主体时长可能不同，不能修改共用的段内时间。

### 4.2 再定位主体七阶段

在确认当前轴已不处于 Brake，且主体轨迹未结束之后，执行：[S1]

```cpp
const auto index_dof_ptr = std::upper_bound(p.t_sum.begin(), p.t_sum.end(), t_diff_dof);
const size_t index_dof = std::distance(p.t_sum.begin(), index_dof_ptr);

if (index_dof > 0) {
    t_diff_dof -= p.t_sum[index_dof - 1];
}

set_integrate(dof, t_diff_dof, p.p[index_dof], p.v[index_dof], p.a[index_dof], p.j[index_dof]);
```

使用一条无 Brake 的三阶位置轨迹作为理论积分算例。初始位置、速度、加速度为零，Jerk 幅值为 2 m/s³，阶段时间和 Jerk 分配如下：[S8]

| 阶段 i | `t[i]` (s) | `t_sum[i]` (s) | `j[i]` (m/s³) |
| ---: | ---: | ---: | ---: |
| 0 | 0.5 | 0.5 | 2 |
| 1 | 0.5 | 1.0 | 0 |
| 2 | 0.5 | 1.5 | -2 |
| 3 | 1.0 | 2.5 | 0 |
| 4 | 0.5 | 3.0 | -2 |
| 5 | 0.5 | 3.5 | 0 |
| 6 | 0.5 | 4.0 | 2 |

查询 1.25 s：`upper_bound()` 找到累计时间 1.5 s，对应 `index_dof = 2`，即第三阶段。此时不能将 1.25 s 直接代入第三阶段的积分公式，而要扣除前两个阶段已经经过的 1 s。

```text
主体时间    0              0.5              1.0              1.5 s
            |---------------|----------------|----------------|
阶段               0                1                 2
                                             |-------|
                                             起点    查询 1.25 s
                                              0.25 s
```

最终阶段内部时间为 0.25 s。Step1 或 Step2 校验 Profile 时已经提前积分得到了各阶段边界的状态，因此只需要读取 `p.p[2]`、`p.v[2]`、`p.a[2]` 和 `p.j[2]`。[S4]

![标准七阶段轨迹及 1.25 s 时的 Jerk、加速度、速度与位置采样](images/02-seven-phase-sampling.png)

### 4.3 `integrate()`：从阶段起点一次积分

`utils.hpp` 中的积分函数如下：[S5]

```cpp
inline std::tuple<double, double, double> integrate(double t, double p0, double v0, double a0, double j) {
    return std::make_tuple(
        p0 + t * (v0 + t * (a0 / 2 + t * j / 6)),
        v0 + t * (a0 + t * j / 2),
        a0 + t * j
    );
}
```

它对应恒定 Jerk 阶段的三个运动学公式，$\tau$ 为从阶段起点开始经过的时间：

$$
\begin{aligned}
p(\tau)&=p_0+v_0\tau+\frac{1}{2}a_0\tau^2+\frac{1}{6}j\tau^3,\\
v(\tau)&=v_0+a_0\tau+\frac{1}{2}j\tau^2,\\
a(\tau)&=a_0+j\tau.
\end{aligned}
$$

前面的七阶段轨迹在 1.0 s 时具有 $p=7/24$ m、$v=0.75$ m/s、$a=1$ m/s²，第三阶段的 Jerk 为 -2 m/s³。对应回调等价于执行：

```cpp
integrate(0.25, 7.0/24.0, 0.75, 1.0, -2.0);
```

| 运动状态 | 阶段起点（1.0 s） | 采样点（1.25 s） |
| --- | ---: | ---: |
| 位置 (m) | 0.291667 | 0.505208 |
| 速度 (m/s) | 0.750000 | 0.937500 |
| 加速度 (m/s²) | 1.000000 | 0.500000 |
| Jerk (m/s³) | -2 | -2 |

这就是第 125 个理想 10 ms 采样点的状态。该轨迹在 1.5 s 进入匀速段，速度为 1 m/s；4 s 到达 2.5 m，速度和加速度均为零。图和表均由同一组阶段参数积分得到。[S8]

每次采样不需要从零重新积分全部阶段，也不依赖上一次输出的位置进行递推。已有边界状态加一次多项式求值即可得到当前状态。这样可以直接进行非顺序时间查询，减少运行时运算量，也避免逐拍积分误差在采样之间持续传递。预计算边界状态的浮点误差和调用时间误差仍然存在。

### 4.4 为什么是 `upper_bound()` 而不是 `lower_bound()`？

| 算法 | 返回条件 |
| --- | --- |
| `std::lower_bound()` | 第一个大于或等于查询值的元素 |
| `std::upper_bound()` | 第一个严格大于查询值的元素 |

七阶段中允许存在持续时间为零的阶段。假设 `t_sum = {0.5, 0.5, 1.0, 2.0, 2.5, 2.5, 3.0}`，查询 0.5 s：

```text
下标                  0        1        2        3        4        5        6
累计时间             0.5      0.5      1.0      2.0      2.5      2.5      3.0
                      ^                 ^
                 lower_bound       upper_bound
```

`lower_bound()` 找到已经结束的阶段 0；`upper_bound()` 跳过已完成的阶段 0 和零时长阶段 1，直接进入阶段 2，局部时间为 0。对正常三阶轨迹而言，位置、速度和加速度在阶段切换处连续，Jerk 则取新的有效阶段值。二阶和一阶模型允许更高阶运动量在边界发生突变，不能套用三阶轨迹的连续性要求。[S1][S4]

## 5. Brake 与终态外推：不同时间区间怎样采样？

### 5.1 Brake 前置轨迹

`state_to_integrate_from()` 进入逐轴循环后，在主体七阶段定位之前先执行 Brake 分支：[S1]

```cpp
// Brake pre-trajectory
if (new_section == 0 && p.brake.duration > 0) {
    if (t_diff_dof < p.brake.duration) {
        const size_t index = (t_diff_dof < p.brake.t[0]) ? 0 : 1;
        if (index > 0) {
            t_diff_dof -= p.brake.t[index - 1];
        }

        set_integrate(dof, t_diff_dof, p.brake.p[index], p.brake.v[index], p.brake.a[index], p.brake.j[index]);
        continue;
    } else {
        t_diff_dof -= p.brake.duration;
    }
}
```

Brake 最多有两个阶段，因此直接使用一次三目运算确定当前阶段。它拥有独立的时间与初始状态。主体 Profile 的 `p[0]`、`v[0]`、`a[0]` 是前置修正后的状态，而不是一定等于原始输入。[S4][S7]

假设单轴初始位置为 0，速度为 1.5 m/s，加速度为零，使用以下教学 Brake 参数：

| 阶段 | 时间 (s) | 起始速度 (m/s) | 起始加速度 (m/s²) | Jerk (m/s³) |
| --- | ---: | ---: | ---: | ---: |
| Brake 0 | 0.5 | 1.5 | 0 | -2 |
| Brake 1 | 0.25 | 1.25 | -1 | 0 |

Brake 总时间为 0.75 s。查询 0.6 s 时，`index = 1`，局部时间为 `0.6 - 0.5 = 0.1 s`。从第二阶段起点积分得到速度 1.15 m/s、加速度 -1 m/s²。图中的末端速度为 1 m/s，末端加速度为 -1 m/s²。这组参数是用于解释前置段的理论候选，不声称实际 Brake 求解器必然返回这些阶段时间。[S8]

![Brake 两阶段内的速度与加速度变化、0.6 s 采样点及阶段边界](images/03-brake-sampling.png)

| 查询时间 | 当前部分 | 传给相应部分的局部时间 |
| ---: | --- | ---: |
| 0.2 s | Brake 0 | 0.2 s |
| 0.5 s | Brake 1 | 0 s |
| 0.6 s | Brake 1 | 0.1 s |
| 0.75 s | 主体 Profile | 0 s |
| 1.0 s | 主体 Profile | 0.25 s（再定位七阶段） |

处于 Brake 内部时，回调后 `continue` 直接处理下一个自由度；Brake 结束时只扣除 `brake.duration`，再继续主体轨迹的判断。`new_section == 0` 限制了前置 Brake 只在第一个 Section 的采样路径中处理。

当前源码还保留了一整段注释掉的 `Accel post-trajectory`，用于表示潜在的后置轨迹结构。前篇已经说明 `p.accel` 没有在当前 TargetCalculator 的正常计算路径中启用，此处也不对它执行采样。[S1][S3]

### 5.2 单轴提前结束：Jerk 为零并不等于停止

`state_to_integrate_from()` 中，如果当前轴的主体时间已经结束，但整条 Trajectory 尚未结束，进入以下分支：[S1]

```cpp
// Non-time synchronization
if (t_diff_dof >= p.t_sum.back()) {
    // Keep constant acceleration
    set_integrate(dof, t_diff_dof - p.t_sum.back(), p.p.back(), p.v.back(), p.a.back(), 0.0);
    continue;
}
```

函数不再访问七个 Jerk 段，而是读取主体终点状态 `p.p[7]`、`p.v[7]`、`p.a[7]`，将 Jerk 固定为零。设当前轴经过 Brake 修正之后的主体结束时间为 $T_m$，已经进入主体的时间为 $t_m$，则外推时间为 $\Delta t=t_m-T_m$。

此时的恒定 Jerk 公式退化为恒加速度外推：

$$
\begin{aligned}
p &= p_e+v_e\Delta t+\frac{1}{2}a_e\Delta t^2,\\
v &= v_e+a_e\Delta t,\\
a &= a_e,\qquad j=0.
\end{aligned}
$$

这里的 $p_e,v_e,a_e$ 指该轴实际保存的终点边界状态。对于有效的三阶 Position 轨迹，它们应当与目标状态在数值精度范围内一致。

例如 X 轴在 2 s 到达 100 mm，Y 轴在 5 s 完成运动。假设两个轴没有 Brake，采用允许 X 提前结束的同步配置，X 轴的外推行为取决于它自己的终态。[S8]

```text
全局时间     0                 2                           5 s
X 轴         |----主体轨迹------|----------终态外推----------|
Y 轴         |-------------------主体轨迹-------------------|
```

![静止、非零速度、非零加速度三种终点状态的外推位置与速度](images/04-terminal-extrapolation.png)

| X 轴在 2 s 的终点状态 | 5 s 的位置 | 5 s 的速度 | 外推行为 |
| --- | ---: | ---: | --- |
| $v_e=0$、$a_e=0$ | 100 mm | 0 mm/s | 保持静止 |
| $v_e=10$ mm/s、$a_e=0$ | 130 mm | 10 mm/s | 保持匀速 |
| $v_e=0$、$a_e=2$ mm/s² | 109 mm | 6 mm/s | 恒加速度运动 |

这正是 `TimeIfNecessary` 在静止目标时可以复用最短轨迹的原因：终态外推不会让该轴离开已经到达的目标位置。`None` 在允许独立完成的路径中不要求该轴同时到达；如果终点速度或加速度不为零，外推后仍会继续运动。真正的时间同步则是在规划阶段让尚未满足共同时间的轴执行 Step2，而不是在非静止目标处强制停车等待。[S3]

### 5.3 整条 Trajectory 结束

`state_to_integrate_from()` 的实际函数入口首先检查 `time >= duration`，对应完整分支如下：[S1]

```cpp
if (time >= duration) {
    // Keep constant acceleration
    new_section = profiles.size();
    const auto& profiles_dof = profiles.back();
    for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
        const double t_pre = (profiles.size() > 1) ? cumulative_times[cumulative_times.size() - 2] : profiles_dof[dof].brake.duration;
        const double t_diff = time - (t_pre + profiles_dof[dof].t_sum.back());
        set_integrate(dof, t_diff, profiles_dof[dof].p.back(), profiles_dof[dof].v.back(), profiles_dof[dof].a.back(), 0.0);
    }
    return;
}
```

`new_section = profiles.size()` 是结束标记，不是实际存在的 Section 下标；这个分支只访问 `profiles.back()`。对于正常单 Section 本地轨迹，执行 `t_pre = brake.duration`，所以外推的起算时刻是各轴自己的 Brake 与主体时间之和，而不一定等于 `duration`。多 Section 的分支则使用最后一个 Section 的开始累计时间。

例如 `duration = 5 s`，查询 6 s：

| 参数 | X 轴 | Y 轴 |
| --- | ---: | ---: |
| Brake 时间 | 0.5 s | 1.0 s |
| 主体时间 | 1.5 s | 4.0 s |
| 该轴实际结束时刻 | 2.0 s | 5.0 s |
| `t_diff` | 4.0 s | 1.0 s |

X 轴需要从终点状态外推 4 s，Y 轴只外推 1 s。整条轨迹结束分支与单轴提前结束分支使用相同的恒加速度模型，只是时间坐标转换方式不同。

在精确的 Section 边界，`upper_bound()` 选中新的 Section；在精确的 Brake 结束边界，进入主体；在精确的主体结束边界，进入单轴外推；而全局时间达到 `duration` 时，直接进入全局终态分支。各分支不需要循环积分之前的阶段。

### 5.4 `Finished` 并不表示下发零速度

`Ruckig::update()` 是先调用 `at_time()` 得到输出，再检查以下返回条件：[S2]

```cpp
if (output.time > output.trajectory.get_duration()) {
    return Result::Finished;
}

return result;
```

注意这里使用 `>`，而 `Trajectory` 的终态分支使用 `>=`。若数值恰好等于总时间，采样已进入终态处理，但不会因为上述条件返回 `Finished`。正常成功路径仍返回 `Working`。

假设配置周期为 10 ms，Continuous 模式的规划总时间为 1237 ms：

| 内部采样时刻 | 采样行为 | 正常返回值 |
| ---: | --- | --- |
| 1230 ms | 主体轨迹采样 | `Working` |
| 1240 ms | 终态外推 3 ms（假设轴在 1237 ms 完成） | `Finished` |

Continuous 与 Discrete 的差异是总时长是否要求与配置周期对齐，不是控制线程是否周期执行。实际双精度累计时间还会受浮点舍入影响。若 AGV 的目标速度为 1 m/s、加速度为零，`Finished` 表示速度过渡已结束，输出仍可保持 1 m/s；若位置目标要求静止，则终态外推保持位置。非零终点加速度长期外推可能使速度超出限制，因为该分支不再执行轨迹求解和约束检查。上层需要根据任务边界决定是否继续规划、保持或停止输出。

## 6. 其他采样与轨迹查询接口

`at_time()` 一共提供六个重载，区别仅在输出参数和是否使用单自由度标量接口。[S1]

| 查询内容 | 向量接口 | 单自由度标量接口 |
| --- | --- | --- |
| 位置、速度、加速度、Jerk、Section | 支持 | 支持 |
| 位置、速度、加速度 | 支持 | 支持 |
| 仅位置 | 支持 | 支持 |

例如只查询 XYZ 平台的位置，可以调用向量重载：

```cpp
// trajectory 为已经成功规划的 Trajectory<3> 对象
std::array<double, 3> position;
trajectory.at_time(1.25, position);
```

仅输出位置的完整重载如下：

```cpp
void at_time(double time, Vector<double>& new_position) const {
    if constexpr (DOFs == 0) {
        if (degrees_of_freedom != new_position.size()) {
            throw RuckigError("mismatch in degrees of freedom (vector size).");
        }
    }

    size_t new_section;
    state_to_integrate_from(time, new_section, [&](size_t dof, double t, double p, double v, double a, double j) {
        std::tie(new_position[dof], std::ignore, std::ignore) = integrate(t, p, v, a, j);
    });
}
```

`std::ignore` 忽略积分返回值中的速度与加速度，其余重载也使用同一内部采样函数。单自由度标量重载通过模板条件 `D == 1` 提供，默认 `D = DOFs`，因此常规使用方式是编译期 `Trajectory<1>`，不需要定义长度为 1 的输出数组。运行时自由度为 1 的动态模板实例不能仅凭运行时数值获得该默认标量重载。

### 6.1 `at_times()` 批量采样

```cpp
void at_times(const Container<double>& times, Container<CustomVector<double, DOFs>>& positions,
              Container<CustomVector<double, DOFs>>& velocities, Container<CustomVector<double, DOFs>>& accelerations) const {
    size_t new_section;
    for (size_t i = 0; i < times.size(); ++i) {
        state_to_integrate_from(times[i], new_section, [&](size_t dof, double t, double p, double v, double a, double j) {
            std::tie(positions[i][dof], velocities[i][dof], accelerations[i][dof]) = integrate(t, p, v, a, j);
        });
    }
}
```

它遍历输入时间，对每个时间调用一次相同的内部采样函数。未启用 Cloud Client 时，`Container` 是长度为 1 的 `std::array`，因此该 C++ 接口不能在无云端配置下一次传入任意数量的时间点。动态容器分支也没有在函数内部调整输出容器大小或检查尺寸，调用者应预先准备与 `times` 及自由度相匹配的输出空间。MCU 或离线绘图直接循环调用 `at_time()` 即可。

### 6.2 获取已保存的数据

| 接口 | 返回内容 |
| --- | --- |
| `get_profiles()` | 各 Section、各轴的 `Profile` 容器 |
| `get_duration()` | 整条轨迹总时间 |
| `get_intermediate_durations()` | 各 Section 累计结束时间 |
| `get_independent_min_durations()` | 各自由度独立最短时间 |

这四个 getter 均按值返回，三个容器 getter 并不是返回内部数组的引用。`get_profiles()` 适合分析规划结果、阶段时间和波形，不需要在每个周期控制回调中复制整个轨迹；在线采样使用 `at_time()` 即可。

## 7. `get_position_extrema()`：运动过程中的最大与最小位置

位置极值查询用于分析运动过程是否越过某个位置。例如 Z 轴当前向上高速运动，目标位置低于减速过程中可能达到的最高点，单纯检查起点与目标位置不能确认整个运动过程都在机械行程内。

### 7.1 `Bound` 与 Trajectory 汇总入口

`profile.hpp` 定义的结果结构为：[S4]

```cpp
struct Bound {
    //! The extreme position
    double min, max;

    //! Time when the positions are reached
    double t_min, t_max;
};
```

`min`、`max` 是位置极值，`t_min`、`t_max` 是相应出现时刻。这里的 `t_min` 不是 Block 的最短时间。

```cpp
void get_position_extrema(CustomVector<Bound, DOFs>& position_extrema) const {
    for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
        position_extrema[dof] = profiles[0][dof].get_position_extrema();
    }

    for (size_t i = 1; i < profiles.size(); ++i) {
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            auto section_position_extrema = profiles[i][dof].get_position_extrema();
            if (section_position_extrema.max > position_extrema[dof].max) {
                position_extrema[dof].max = section_position_extrema.max;
                position_extrema[dof].t_max = section_position_extrema.t_max;
            }
            if (section_position_extrema.min < position_extrema[dof].min) {
                position_extrema[dof].min = section_position_extrema.min;
                position_extrema[dof].t_min = section_position_extrema.t_min;
            }
        }
    }
}
```

`Trajectory` 先取得 Section 0 的各轴极值，再遍历后续 Section 更新最大值和最小值。真正的极值计算由 `Profile::get_position_extrema()` 完成。对于动态自由度，调用者需要提前准备相应长度的 `position_extrema` 容器。[S1]

### 7.2 为什么不能只检查阶段边界？

某个 Jerk 阶段内部也可能发生速度过零，导致位置先增加再减少。设阶段起点位置 0 m、速度 1 m/s、加速度 0 m/s²，Jerk 为 -2 m/s³，阶段长度 1.6 s。[S8]

$$
v(\tau)=1-\tau^2,\qquad p(\tau)=\tau-\frac{\tau^3}{3}
$$

阶段结束位置约为 0.235 m，而 1 s 时速度为零，位置达到约 0.667 m。只检查两个边界会漏掉中间更大的位置。

![速度过零时的位置极值，以及恒加速度阶段的退化情况](images/05-position-extrema.png)

左侧展示恒定非零 Jerk 阶段的极值，右侧展示 Jerk 为零时仍可能出现的极值。两组曲线都是阶段局部的理论计算，用于说明检测机制，并非完整轨迹求解器生成的运动。[S8]

### 7.3 `Profile::get_position_extrema()`：依次检查 Brake、主体、目标

```cpp
Bound get_position_extrema() const {
    Bound extrema;
    extrema.min = std::numeric_limits<double>::infinity();
    extrema.max = -std::numeric_limits<double>::infinity();

    if (brake.duration > 0.0) {
        if (brake.t[0] > 0.0) {
            check_step_for_position_extremum(0.0, brake.t[0], brake.p[0], brake.v[0], brake.a[0], brake.j[0], extrema);

            if (brake.t[1] > 0.0) {
                check_step_for_position_extremum(brake.t[0], brake.t[1], brake.p[1], brake.v[1], brake.a[1], brake.j[1], extrema);
            }
        }
    }

    double t_current_sum {0.0};
    for (size_t i = 0; i < 7; ++i) {
        if (i > 0) {
            t_current_sum = t_sum[i - 1];
        }
        check_step_for_position_extremum(t_current_sum + brake.duration, t[i], p[i], v[i], a[i], j[i], extrema);
    }

    if (pf < extrema.min) {
        extrema.min = pf;
        extrema.t_min = t_sum.back() + brake.duration;
    }
    if (pf > extrema.max) {
        extrema.max = pf;
        extrema.t_max = t_sum.back() + brake.duration;
    }

    return extrema;
}
```

初始化时将最小值设置为正无穷、最大值设置为负无穷，确保有效位置可以更新它们。若存在 Brake，则按源码所示检查前置段；主体循环检查全部七个阶段，最后比较目标位置 `pf`。传入辅助函数的累计时间包含 Brake 时长，因此 Profile 返回的极值时刻以该 Profile 的开始为基准。[S4]

这里有两层时间使用：主体的 `t_sum[i-1]` 用来取得阶段起点时刻，`check_step_for_position_extremum()` 再根据段内候选时刻更新极值。

### 7.4 `check_step_for_position_extremum()`：怎样求出速度过零点？

```cpp
static void check_step_for_position_extremum(double t_sum, double t, double p, double v, double a, double j, Bound& ext) {
    if (p < ext.min) {
        ext.min = p;
        ext.t_min = t_sum;
    }
    if (p > ext.max) {
        ext.max = p;
        ext.t_max = t_sum;
    }

    if (j != 0) {
        const double D = a * a - 2 * j * v;
        if (std::abs(D) < std::numeric_limits<double>::epsilon()) {
            check_position_extremum(-a / j, t_sum, t, p, v, a, j, ext);

        } else if (D > 0.0) {
            const double D_sqrt = std::sqrt(D);
            check_position_extremum((-a - D_sqrt) / j, t_sum, t, p, v, a, j, ext);
            check_position_extremum((-a + D_sqrt) / j, t_sum, t, p, v, a, j, ext);
        }
    }
}
```

先比较当前阶段的起始位置，再根据速度方程计算阶段内部可能出现的极值时刻。[S4]

因为位置的导数是速度，内部极值的候选点满足 $v(\tau)=0$。当 Jerk 非零时：

$$
\frac{1}{2}j\tau^2+a\tau+v=0
$$

判别式与根为：

$$
D=a^2-2jv,\qquad \tau_{1,2}=\frac{-a\pm\sqrt{D}}{j}
$$

源码用机器 epsilon 判断判别式接近零的情况；若 $D$ 为正且未进入近零分支，则计算两个候选时间，否则没有相应的实根需要检查。以上述非零 Jerk 算例为例，$D=4$，两个根为 -1 s 和 1 s。负时间不在当前阶段内，只有 1 s 是有效候选。

### 7.5 `check_position_extremum()`：用加速度判别极大值与极小值

```cpp
static void check_position_extremum(double t_ext, double t_sum, double t, double p, double v, double a, double j, Bound& ext) {
    if (0 < t_ext && t_ext < t) {
        double p_ext, a_ext;
        std::tie(p_ext, std::ignore, a_ext) = integrate(t_ext, p, v, a, j);
        if (a_ext > 0 && p_ext < ext.min) {
            ext.min = p_ext;
            ext.t_min = t_sum + t_ext;
        } else if (a_ext < 0 && p_ext > ext.max) {
            ext.max = p_ext;
            ext.t_max = t_sum + t_ext;
        }
    }
}
```

首先要求候选时刻严格位于阶段内部，避免重复处理边界。积分得到该时刻的位置和加速度。对于准确的速度零点：

| 加速度 | 位置变化趋势 | 处理 |
| --- | --- | --- |
| 正 | 反向转为正向 | 极小值候选 |
| 负 | 正向转为反向 | 极大值候选 |
| 零 | 不能通过该二阶导数判定 | 源码不更新内部极值 |

对于 $v(\tau)=1-\tau^2$，在 1 s 时加速度为 -2 m/s²，因此得到最大位置 $2/3$ m。只有这个位置超过已保存的最大值，才更新 `ext.max` 和 `ext.t_max`。累计时间 `t_sum + t_ext` 将段内时刻转换为 Profile 的时间坐标。

### 7.6 位置极值查询的使用边界

上述代码并没有针对 `j == 0 && a != 0` 求解内部速度零点。此时速度退化为一次函数，仍可能在 $\tau=-v/a$ 处过零。例如初始位置 0 m、速度 1 m/s、加速度 -2 m/s²、Jerk 为 0、时长 1 s，则起点和终点位置均为 0 m，0.5 s 时的最大位置为 0.25 m。该内部候选不会由当前辅助函数检查，对应图 05 的右侧。[S4][S8]

另外，`Trajectory::get_position_extrema()` 汇总后续 Section 时直接复制局部 `t_min`、`t_max`，没有加上该 Section 开始的累计时间。位置极值的汇总与时刻是否为全局时间是两个问题。在多 Section 下不能直接把这些时刻当作整条轨迹的全局时刻。

查询不覆盖单轴提前完成后的终态外推；Profile 最后比较的是 `pf`，而 Velocity 接口的 `set_boundary_for_velocity()` 不设置 `pf`，禁用轴也不一定拥有完整的七阶段状态。因此，该接口应主要用于分析具有完整 Profile 的单 Section Position 轨迹。上述均为静态源码分析和局部理论反例，不代表已经复现完整求解器的某个具体故障。实际机械行程保护还需要独立的软件限位、反馈校验及硬件保护，不能依赖这个查询接口单独实现。

## 8. `get_first_time_at_position()`：从位置反查时间

`at_time()` 是给定时间求位置，`get_first_time_at_position()` 则给定某轴的位置，查询轨迹中第一次满足该位置条件的时刻。在直线模组的联动场景中，可以用它估计到达相机触发点、喷涂点或者其他工艺位置的规划时间。实际触发仍需考虑控制周期、通信延迟和机械反馈。[S1]

### 8.1 Trajectory 查询入口

```cpp
std::optional<double> get_first_time_at_position(size_t dof, double position, double time_after=0.0) const {
    if (dof >= degrees_of_freedom) {
        return std::nullopt;
    }

    double time;
    for (size_t i = 0; i < profiles.size(); ++i) {
        if (profiles[i][dof].get_first_state_at_position(position, time, time_after)) {
            const double section_time = (i > 0) ? cumulative_times[i-1] : 0.0;
            return section_time + time;
        }
    }
    return std::nullopt;
}
```

`std::optional<double>` 表示查询可能没有结果。自由度下标无效或者没有找到满足条件的位置时刻时，返回 `std::nullopt`。成功时返回保存的时刻。例如：

```cpp
// 约定第 0 轴位置单位为 mm，trajectory 已成功规划
auto time = trajectory.get_first_time_at_position(0, 100.0);
if (time) {
    double trigger_time = *time; // 规划轨迹经过 100 mm 的时刻
}
```

外层按 Section 顺序调用内部求解函数，找到后增加该 Section 的起始累计时间，再立即返回。需要注意 `time_after` 在这段代码中未经转换直接传入每个 Section，后文说明这一时间口径限制。

### 8.2 为什么需要 `time_after`？

同一位置可能被多次经过。仍然使用第 7 节的恒定 Jerk 阶段算例：

$$
p(\tau)=\tau-\frac{\tau^3}{3},\qquad 0\leq\tau\leq1.6
$$

查询位置 0.375 m，存在两个有效时间：

$$
\tau_1=\frac{-1.5+\sqrt{5.25}}{2}\approx0.395644\ \mathrm{s},\qquad \tau_2=1.5\ \mathrm{s}
$$

![同一位置被正向和反向运动两次经过，time_after 过滤早期根](images/06-first-time-at-position.png)

在这个算例中，阶段从轨迹时间零点开始且没有 Brake。`time_after = 0` 时第一个有效根为约 0.395644 s；`time_after = 0.8` 时第一个根被排除，返回 1.5 s。若查询起始时刻大于 1.5 s，则本阶段内没有更晚的交点。图中灰色阴影表示已经排除的时间范围。[S8]

### 8.3 `Profile::get_first_state_at_position()` 的实际搜索逻辑

```cpp
bool get_first_state_at_position(double pt, double& time, double time_after=0.0) const {
    double t_cum = 0.0;

    for (size_t i = 0; i < 7; ++i) {
        if (t[i] == 0.0) {
            continue;
        }

        if (std::abs(p[i] - pt) < DBL_EPSILON && t_cum >= time_after) {
            time = t_cum;
            return true;
        }

        for (const double _t: roots::solve_cubic(j[i]/6, a[i]/2, v[i], p[i] - pt)) {
            if (0 < _t && time_after - t_cum <= _t && _t <= t[i]) {
                time = _t + t_cum;
                return true;
            }
        }

        t_cum += t[i];
    }

    if ((t[6] > 0.0 || t_sum.back() == 0.0) && std::abs(pf - pt) < 1e-9 && t_sum.back() >= time_after) {
        time = t_sum.back();
        return true;
    }

    return false;
}
```

`pt` 是待查询的位置，`time` 是成功时写入的输出，`t_cum` 记录已经完成的主体阶段时间。函数从阶段 0 开始按顺序搜索：[S4]

```mermaid
flowchart TD
    A["遍历主体七阶段"] --> B{"当前阶段时长为 0？"}
    B -->|是| N["下一阶段"]
    B -->|否| C{"阶段起点匹配且不早于 time_after？"}
    C -->|是| R["写入累计时间并返回 true"]
    C -->|否| D["solve_cubic：计算段内位置方程的根"]
    D --> E{"找到符合时间范围的根？"}
    E -->|是| R
    E -->|否| F["累计当前阶段时长"]
    F --> N
    N --> G{"还有阶段？"}
    G -->|是| A
    G -->|否| H{"满足目标端点回退条件？"}
    H -->|是| R
    H -->|否| X["return false"]
```

第一种命中情况是某个非零时长阶段的起点恰好等于查询位置，并且累计时间不早于 `time_after`。起点比较使用 `DBL_EPSILON` 作为绝对误差阈值。

第二种命中情况是阶段内部或结束边界经过查询位置。恒定 Jerk 阶段的位置公式只需要令 $p(\tau)=p_t$，整理为三次方程：

$$
\frac{j_i}{6}\tau^3+\frac{a_i}{2}\tau^2+v_i\tau+(p_i-p_t)=0
$$

对应的四个参数为 `roots::solve_cubic(j[i]/6, a[i]/2, v[i], p[i] - pt)`。本系列第 06 篇对 `roots.hpp` 的分析已经解释了三次求根器，此处不再展开求根公式。若最高次系数接近零，求解器会退化为二次或一次方程；`PositiveSet` 保留非负根，遍历 `begin()` 时按值排序。[S5]

| 源码筛选条件 | 含义 |
| --- | --- |
| `0 < _t` | 不重复处理阶段起点，只接受正的段内时间 |
| `time_after - t_cum <= _t` | 累计时刻 `t_cum + _t` 不早于查询下限 |
| `_t <= t[i]` | 不超过当前阶段的持续时间 |

因为阶段是按时间顺序遍历的，同一阶段内根也按升序遍历，所以第一个通过筛选的根就是这套搜索范围内首先找到的命中。返回的 `time = _t + t_cum` 已从阶段内时间转换为主体轨迹累计时间。

第三种情况是遍历结束后进行目标端点的特殊回退：只有最后一个阶段时长大于零，或者主体总时长为零，并且 `pf` 与查询位置的差小于 `1e-9`、总时长不早于 `time_after`，才返回主体终点时间。否则返回 `false`。这两种位置容差与 Profile 的校验容差不是同一个工程参数。

### 8.4 反查时刻与实际采样时间并非所有情况下都一致

在无 Brake 的单 Section Position 轨迹中，主体累计时间与全局轨迹时间一致，最容易直接理解和使用该接口。当前实现还存在以下明确边界：[S1][S4][S5]

| 情况 | 当前实现行为 |
| --- | --- |
| 存在前置 Brake | 内部函数只搜索七阶段主体，不搜索 Brake；返回时间未增加 Brake 时长 |
| 多 Section | 外层返回值增加 Section 起始时间，但 `time_after` 未减去该 Section 起始时间 |
| 单轴提前结束后的外推 | 不搜索外推段 |
| 恒定位置平台 | 若 `time_after` 落在平台内部，恒等式存在无穷多个根，`solve_cubic()` 不表示整个解区间；可能无法返回最早的有效时刻 |
| Velocity 接口 | 末端特殊回退使用 `pf`，但速度接口设置边界时并不写入 `pf`，不应无条件假定该路径具有有效的位置目标 |

因此，对精确位置触发或安全限位，必须明确 API 的时间坐标与搜索覆盖范围；不能因为 `get_first_time_at_position()` 返回了某个时间，就认为其中已经包含所有前置修正、等待及外推过程。以上是依据目标源码得出的静态分析，未运行完整求解器复现这些边界。

## 资料来源

源码统一依据 Ruckig commit `14c9814ff00e683daa3877028b422411d2264653`，本文定稿时重新核对了轨迹采样、位置查询与更新入口的上游实现。源码节选遵循项目 MIT 许可。各数值图是可复算的理论积分或教学候选，不是实机测试和 Pro 求解器运行结果。

### [S1] Trajectory 轨迹数据结构与查询接口

- 定位：[include/ruckig/trajectory.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/trajectory.hpp)，第 19～172 行（容器、构造及 `state_to_integrate_from()`）、第 174～310 行（各查询接口）。
- 使用位置：第 1～8 节。
- 支撑内容：Section 和轴的容器组织、时间坐标转换、Brake、正常采样、提前完成和全局结束、重载、位置极值汇总和位置反查。

### [S2] Ruckig 在线更新入口

- 定位：[include/ruckig/ruckig.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/ruckig.hpp#L198-L253)，`calculate()`、`update()`。
- 使用位置：第 1、5.4 节。
- 支撑内容：重新规划后的时间重置、固定步长推进、输出采样和 `Finished` 判断顺序。

### [S3] TargetCalculator 的规划输出

- 定位：[include/ruckig/calculator_target.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator_target.hpp)，`calculate()`、`synchronize()`、Phase 与普通 Time 同步分支。
- 使用位置：第 1、2.1、5.1～5.2 节。
- 支撑内容：各轴 Profile、总时间和独立最短时间的来源，以及 TimeIfNecessary、None 的轨迹选择与后置轨迹未启用状态。

### [S4] Profile 边界状态和位置查询实现

- 定位：[include/ruckig/profile.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/profile.hpp)，`Bound`、七阶段状态数组、`set_boundary_for_velocity()`、各阶 `check()`、第 404～505 行的极值辅助函数及 `get_first_state_at_position()`。
- 使用位置：第 2.1、4、5、7、8 节。
- 支撑内容：预计算边界状态、速度零点、位置极值分类、各阶段位置方程及查询的实际时间范围。

### [S5] 运动学积分与多项式求根

- 定位：[include/ruckig/utils.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/utils.hpp) 的 `StandardVector`、`integrate()`；[include/ruckig/roots.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/roots.hpp) 的 `Set`、`PositiveSet`、`solve_cubic()`。
- 使用位置：第 2.3、4.3、8.3～8.4 节。
- 支撑内容：自由度容器、恒定 Jerk 的积分公式、非负根排序、三次方程退化处理与恒等式的搜索边界。

### [S6] 多路径点支持及求解器分发

- 定位：[README：Intermediate Waypoints](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/README.md#intermediate-waypoints)、[include/ruckig/calculator.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/calculator.hpp) 的 `use_waypoints_trajectory()`、`calculate()`。
- 使用位置：第 2.2 节。
- 支撑内容：Community、Cloud Client 与 Pro 的多路径点能力，Position 接口的分发条件。

### [S7] Brake 前置轨迹

- 定位：[include/ruckig/brake.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/brake.hpp)，`BrakeProfile`、`finalize()` 与 `finalize_second_order()`。
- 使用位置：第 5.1 节。
- 支撑内容：两段前置修正的状态和时间、主体起点更新。

### [S8] 理论算例与技术图

- 文件：`images/01-waypoint-comparison.png`、`images/02-seven-phase-sampling.png`、`images/03-brake-sampling.png`、`images/04-terminal-extrapolation.png`、`images/05-position-extrema.png`、`images/06-first-time-at-position.png`。
- 使用位置：第 2.2、4.2～4.3、5.1～5.2、7.2～7.6、8.2 节。
- 支撑内容：同限制条件下的中间点停车与连续通过、七阶段采样、Brake 时间转换、终态外推、阶段内极值与位置反查。参数、时间与状态公式均在对应正文给出。

### [S9] 源码许可

- 定位：[Ruckig LICENSE](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/LICENSE)。
- 使用位置：全文源码节选。
- 支撑内容：MIT 许可证与版权声明。

<details>
<summary>上游源码 MIT 许可</summary>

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

</details>
