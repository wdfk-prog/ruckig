<meta name="referrer" content="no-referrer" />

# Ruckig 多项式求根：roots.hpp 解析求根与安全 Newton 法

> 摘要：解析 Ruckig roots.hpp 的非负根容器、三次与四次方程求根、多项式求值和首一化求导，结合复平面、切线及区间曲线解释安全 Newton 法，并建立五次、六次多项式搜索与位置 Step2 的联系。

[TOC]

Ruckig 是在线轨迹生成（Online Trajectory Generation，OTG）库，用于在速度、加速度及 Jerk（加加速度，即加速度对时间的导数）约束下求解运动轨迹。`include/ruckig/roots.hpp` 是轨迹求解器的数学工具层：输入多项式系数或搜索区间，返回可能的阶段时间、导数系数或数值根。它不直接决定轨迹能否执行；运动时间、速度、加速度及终态仍由轨迹规划器和 `Profile` 校验。[S1][S2][S3]

## 1. 求根工具在轨迹规划中的位置

位置 Step1 求解满足目标状态的最短运动时间，其中 `time_all_none_acc0_acc1()` 将位移约束整理为三个首一四次方程，调用 `roots::solve_quart_monic()`，再进行时间范围筛选、Newton（牛顿法）修正及轨迹校验。位置 Step2 则在指定总时间的条件下重新分配七阶段运动时间；`time_vel()` 的不同分支会遇到三次、五次及六次多项式。另外，`Profile::get_first_state_at_position()` 使用 `solve_cubic()` 查询已有轨迹第一次经过指定位置的时间。[S2][S3][S4]

```mermaid
flowchart TD
    A["PositionThirdOrderStep1::time_all_none_acc0_acc1()"] --> B["solve_quart_monic()"]
    C["PositionThirdOrderStep2::time_vel()"] --> D["solve_cubic()：三次特例"]
    C --> E["poly_monic_derivative()：高次多项式"]
    E --> B2["solve_quart_monic()：导数方程"]
    B2 --> F["Step2：导数零点划分搜索区间"]
    F --> G["shrink_interval()"]
    G --> H["poly_eval() + poly_derivative()"]
    B --> I["还原候选时间并校验"]
    D --> I
    G --> I
    J["Profile::get_first_state_at_position()"] --> K["solve_cubic()：阶段位置方程"]
    K --> L["阶段范围筛选，返回首次经过时间"]
```

图中 `solve_quart_monic()` 的结果在 Step1 中是原方程的时间候选，在 Step2 高次方程分支中则先用于获得导数的零点；后者不能直接当成原轨迹时间。两条路径的参数含义及结果消费方式不同。[S2][S3]

本篇沿数学依赖顺序学习 `roots.hpp`：先建立固定容量容器和解析求根，再理解多项式求值、求导、安全 Newton 法及高次方程的区间搜索。通用的韦达定理、Cardano 公式和 Ferrari 四次方程降阶法已在独立数学专题《一元四次方程求解原理》中展开，当前内容保留理解源码所需的完整实现与关键数学关系，不依赖该专题才能理解调用过程。

| 函数或类型 | 主要职责 |
| --- | --- |
| `pow2()` | 平方 |
| `Set<T, N>` | 固定容量候选存储，遍历前排序 |
| `PositiveSet<T, N>` | 只插入非负值 |
| `solve_cubic()` | 一般三次方程及低次退化的非负实根 |
| `solve_resolvent()` | 首一辅助三次方程的根及返回类型信息 |
| `solve_quart_monic()` | 首一四次方程的非负实根 |
| `poly_eval()` | 多项式求值 |
| `poly_derivative()` | 生成导数系数 |
| `poly_monic_derivative()` | 生成首一化导数系数 |
| `shrink_interval()` | 在给定异号区间内搜索单个根 |

正文数值曲线均为公式或源码分支复算得到的教学图，不是实测轨迹。[S5]

下文核心源码均来自 `include/ruckig/roots.hpp`，保留原始函数和注释；外围调用位置单独说明。源码遵循 MIT 许可，版权和许可声明见资料来源。[S1][S6]

## 2. 基础计算与固定容量根容器

### 2.1 pow2()

```cpp
template<typename T>
inline T pow2(T v) {
    return v * v;
}
```

`pow2()` 直接返回 $v^2$，与通用幂函数相比，其表达式只包含一次乘法。具体溢出、精度及运算类型仍取决于传入类型，不额外提供数值保护。[S1]

### 2.2 Set：插入时不排序，遍历时排序

`solve_cubic()`、`solve_quart_monic()` 的根需要存储在容量已知的容器中。`Set` 使用 `std::array` 而不是动态节点集合，以固定容量支持实时计算中的候选存储；容器自身不需要动态内存分配。[S1]

```cpp
// Use own set class on stack for real-time capability
template<typename T, size_t N>
class Set {
protected:
    using Container = typename std::array<T, N>;
    using iterator = typename Container::iterator;

    Container data;
    size_t size {0};

public:
    // Sort when accessing the elements
    const iterator begin() {
        std::sort(data.begin(), data.begin() + size);
        return data.begin();
    }

    const iterator end() {
        return data.begin() + size;
    }

    void insert(T value) {
        data[size] = value;
        ++size;
    }
};
```

模板参数 `T` 表示元素类型，`N` 表示最大存储容量。`size` 是已插入元素数量，不是数组容量。`insert()` 将元素写入当前有效区间末尾；`begin()` 对有效元素排序，`end()` 指向有效区间之后的位置。因此范围 `for` 遍历得到的是排序后的候选序列。

以容量为 4、依次插入 3、1、2 为例：

| 状态 | `data[0]` | `data[1]` | `data[2]` | `data[3]` | `size` |
| --- | ---: | ---: | ---: | --- | ---: |
| 插入后 | 3 | 1 | 2 | 未使用 | 3 |
| 调用 `begin()` 后 | 1 | 2 | 3 | 未使用 | 3 |

![固定容量 Set 在插入及遍历前排序时的有效数据布局](images/01-set-layout.png)

需要区分 `Set` 与 `std::set`：前者没有去重、没有逐次有序插入，也没有 `insert()` 内部的容量检查；其容量安全依赖调用方和求根算法的约束。`data` 中未使用的元素不属于有效数据，不应读取。对于根容器，三次及四次求根分别使用容量 3 和 4；后续六次多项式搜索还会使用 `Set<std::pair<double, double>, 6>` 保存区间，说明它并非只用于标量根。[S1][S3]

### 2.3 PositiveSet：过滤负根但保留零根

```cpp
// Set that only inserts positive values
template<typename T, size_t N>
class PositiveSet: public Set<T, N> {
public:
    void insert(T value) {
        if (value >= 0) {
            Set<T, N>::insert(value);
        }
    }
};
```

`PositiveSet` 继承 `Set`，只改变插入条件。尽管命名包含 Positive，实际条件是 `value >= 0`，因此零也能够插入。负根被过滤，而重复的非负根仍可能同时存在。它不是完整的数学根验证器：没有 `isfinite()` 检查，没有代回原方程计算残差，也没有检查阶段时间的物理上界。[S1]

这符合轨迹求解的第一层筛选需求，但只有上层还原运动状态并完成校验后，候选时间才具有物理意义。辅助三次方程的未知量并非运动时间，因此其负根必须由专门的 `solve_resolvent()` 接口保留。

## 3. solve_cubic()：一般三次方程的解析求根

`solve_cubic()` 接收一般多项式 $ax^3+bx^2+cx+d=0$ 的四个系数，返回固定容量 3 的非负实根容器。它既可求解真正的三次方程，也可处理最高次项或常数项退化的情况。位置 Step2 的三次特例以及已有轨迹的位置查询都直接调用该函数。[S1][S3][S4]

```cpp
//! Calculate all roots of a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 3> solve_cubic(double a, double b, double c, double d) {
    PositiveSet<double, 3> roots;

    if (std::abs(d) < DBL_EPSILON) {
        // First solution is x = 0
        roots.insert(0.0);

        // Converting to a quadratic equation
        d = c;
        c = b;
        b = a;
        a = 0.0;
    }

    if (std::abs(a) < DBL_EPSILON) {
        if (std::abs(b) < DBL_EPSILON) {
            // Linear equation
            if (std::abs(c) > DBL_EPSILON) {
                roots.insert(-d / c);
            }

        } else {
            // Quadratic equation
            const double discriminant = c * c - 4 * b * d;
            if (discriminant >= 0) {
                const double inv2b = 1.0 / (2 * b);
                const double y = std::sqrt(discriminant);
                roots.insert((-c + y) * inv2b);
                roots.insert((-c - y) * inv2b);
            }
        }

    } else {
        // Cubic equation
        const double inva = 1.0 / a;
        const double invaa = inva * inva;
        const double bb = b * b;
        const double bover3a = b * inva / 3;
        const double p = (a * c - bb / 3) * invaa;
        const double halfq = (2 * bb * b - 9 * a * b * c + 27 * a * a * d) / 54 * invaa * inva;
        const double yy = p * p * p / 27 + halfq * halfq;

        constexpr double cos120 = -0.50;
        constexpr double sin120 = 0.866025403784438646764;

        if (yy > DBL_EPSILON) {
            // Sqrt is positive: one real solution
            const double y = std::sqrt(yy);
            const double uuu = -halfq + y;
            const double vvv = -halfq - y;
            const double www = std::abs(uuu) > std::abs(vvv) ? uuu : vvv;
            const double w = std::cbrt(www);
            roots.insert(w - p / (3 * w) - bover3a);
        } else if (yy < -DBL_EPSILON) {
            // Sqrt is negative: three real solutions
            const double x = -halfq;
            const double y = std::sqrt(-yy);
            double theta;
            double r;

            // Convert to polar form
            if (std::abs(x) > DBL_EPSILON) {
                theta = (x > 0.0) ? std::atan(y / x) : (std::atan(y / x) + M_PI);
                r = std::sqrt(x * x - yy);
            } else {
                // Vertical line
                theta = M_PI / 2;
                r = y;
            }
            // Calculate cube root
            theta /= 3;
            r = 2 * std::cbrt(r);
            // Convert to complex coordinate
            const double ux = std::cos(theta) * r;
            const double uyi = std::sin(theta) * r;

            roots.insert(ux - bover3a);
            roots.insert(ux * cos120 - uyi * sin120 - bover3a);
            roots.insert(ux * cos120 + uyi * sin120 - bover3a);
        } else {
            // Sqrt is zero: two real solutions
            const double www = -halfq;
            const double w = 2 * std::cbrt(www);

            roots.insert(w - bover3a);
            roots.insert(w * cos120 - bover3a);
        }
    }
    return roots;
}
```

### 3.1 先判断是否能够降阶

对于 $d=0$ 的精确数学情形：

$$
ax^3+bx^2+cx=x(ax^2+bx+c)=0
$$

零是一个根，剩余问题变成二次方程。源码在 `std::abs(d) < DBL_EPSILON` 时插入零根，再执行系数移位：

| 系数变量 | `a` | `b` | `c` | `d` |
| --- | --- | --- | --- | --- |
| 原系数 | $a$ | $b$ | $c$ | $0$ |
| 提取零根之后 | $0$ | $a$ | $b$ | $c$ |

这个移位不是将多项式整体平移，而是将原式除以 $x$ 后，把剩余低次系数重新存入四个参数。若原始 `a` 本来接近零，也可以不经此移位直接进入低次求解。

| 当前系数条件 | 实际处理 |
| --- | --- |
| `abs(d) < DBL_EPSILON` | 插入零根并将其余方程降阶 |
| `abs(a) < DBL_EPSILON`，`abs(b) >= DBL_EPSILON` | 计算二次判别式 `c*c - 4*b*d`，非负时计算两个候选 |
| `abs(a)`、`abs(b)` 均小于阈值，`abs(c) > DBL_EPSILON` | 计算一次方程根 `-d/c` |
| 最高次项和一次项均无法构成有效方程 | 不再插入其他根 |
| `abs(a) >= DBL_EPSILON` | 进入真正的三次求解 |

这些判断使用绝对阈值 `DBL_EPSILON`（通常 IEEE 754 binary64 的机器 epsilon，约 $2.22\times10^{-16}$），不是任意系数尺度下通用的零判据。二次分支在判别式等于零时仍执行两次插入，因此可能出现重复根。所有系数为零时，数学上每个实数都是根；该接口仅保留已插入的零根，不表示无限解。[S1]

### 3.2 消去二次项，建立 Cardano 判别量

当 `a` 非零时，首先除以最高次项系数并作变量替换：

$$
x=u-\frac{b}{3a}
$$

原方程变成降幂三次方程（Depressed Cubic）：

$$
u^3+pu+q=0
$$

其中

$$
\begin{aligned}
p&=\frac{c}{a}-\frac{b^2}{3a^2}\\
q&=\frac{2b^3}{27a^3}-\frac{bc}{3a^2}+\frac{d}{a}
\end{aligned}
$$

| 源码变量 | 数学含义 |
| --- | --- |
| `inva` | $1/a$ |
| `invaa` | $1/a^2$ |
| `bb` | $b^2$ |
| `bover3a` | $b/(3a)$，求根后还原坐标 |
| `p` | 降幂三次方程的一次项系数 |
| `halfq` | $q/2$ |
| `yy` | $\Delta=p^3/27+q^2/4$ |

Cardano（卡尔达诺）公式令 $u=M+N$，再选择 $MN=-p/3$ 消去一次项。于是 $M^3+N^3=-q$，$M^3N^3=-p^3/27$。根据韦达定理，这两个立方量为辅助二次方程 $z^2+qz-p^3/27=0$ 的根：

$$
M^3=-\frac q2+\sqrt\Delta,\qquad
N^3=-\frac q2-\sqrt\Delta
$$

如果采用 `solve_resolvent()` 对应的另一套记号 $u^3-3Qu+2R=0$，那么 $p=-3Q$、$q=2R$，判别量完全等价：

$$
\Delta=\frac{p^3}{27}+\frac{q^2}{4}=R^2-Q^3
$$

`solve_cubic()` 将判别量分为大于 epsilon、小于负 epsilon 和近零三个区域。[S1] 下图固定 $p=-3$，改变 $q$，观察三个分支对应的实根结构。

![三次函数随常数项改变而产生三实根、重根及单实根的曲线](images/02-cubic-discriminant.png)

判别量为正时只有一个实根，另外两个根为共轭复根；判别量为负时有三个不同实根；判别量精确为零时存在重根（特殊情况下三重根）。图中的精确数学分类与源码按 epsilon 进行的浮点分类需要区分。

### 3.3 判别量为正：选择较大的立方量以减小相消误差

`solve_cubic()` 中 `yy > DBL_EPSILON` 的分支首先构造 `uuu` 与 `vvv`，再选择其中绝对值较大的一个 `www` 并开立方，得到 `w`。

$$
\begin{aligned}
M&=\sqrt[3]{\mathrm{www}}\\
N&=-\frac{p}{3M}\\
x&=M+N-\frac b{3a}
\end{aligned}
$$

相消误差是两个相近浮点数相减时，有效数字可能显著减少的现象。直接分别计算两个 Cardano 立方量可能使其中较小的量受到相消影响。利用 $MN=-p/3$，源码选择较大模长的立方量计算一个立方根，再通过乘积关系反求另一个，从而避免直接对较小的差值开立方。在精确的此分支条件下，所选择的立方量不为零；浮点溢出、下溢等极端输入仍不在该代数保证内。

例如 $u^3-6u-9=0$ 中，$p=-6$、$q=-9$，两个立方量为 8 和 1。选择 `www=8` 得到 `w=2`，另一项为 $-p/(3w)=1$，最终根为 3。源码最后调用 `roots.insert()`，因此若这个唯一实根为负，则返回容器为空。[S1]

### 3.4 判别量为负：通过复数极坐标得到三个实根

当 `yy < -DBL_EPSILON` 时，两个 Cardano 立方量在实数范围内无法直接表示：

$$
\begin{aligned}
M^3&=-\frac q2+i\sqrt{-\Delta}\\
N^3&=-\frac q2-i\sqrt{-\Delta}
\end{aligned}
$$

这里的 $i$ 是虚数单位，满足 $i^2=-1$。两个量的实部相同、虚部相反，构成共轭复数。`solve_cubic()` 中的局部变量 `x`、`y` 表示 $M^3$ 的实部和虚部，不是原方程的根。

$$
x_c=-\frac q2,\qquad y_c=\sqrt{-\Delta}
$$

复数可以用直角坐标 $z=x_c+iy_c$ 表示，也可以用极坐标（模长和角度）表示：

$$
z=\rho(\cos\phi+i\sin\phi),\qquad \rho=\sqrt{x_c^2+y_c^2}
$$

模长是复平面中该点到原点的距离，角度是从实轴正方向旋转至该点的角度。源码 `atan(y/x)` 在实部为负时需要加 $\pi$，才能选择正确象限；实部接近零时直接取 $\pi/2$。由于 `y` 在这个分支恒正，角度位于上半平面。

复数乘法使模长相乘、角度相加，因此开立方只需要将模长开立方、角度除以 3，并考虑角度周期产生的三个分支：

$$
M_k=\sqrt[3]{\rho}\left[\cos\left(\frac{\phi+2k\pi}{3}\right)+i\sin\left(\frac{\phi+2k\pi}{3}\right)\right],\quad k=0,1,2
$$

选取对应的共轭根 $N_k=\overline{M_k}$。由于 $\Delta<0$ 必有 $p<0$，并且 $\rho^2=-p^3/27$，有 $M_kN_k=\rho^{2/3}=-p/3$，恰好满足 Cardano 代换的乘积约束。两者相加时虚部抵消，得到三个实根：

$$
u_k=2\sqrt[3]{\rho}\cos\left(\frac{\phi+2k\pi}{3}\right)
$$

![Cardano 共轭复数的极坐标及开立方后的三个投影](images/03-complex-cube-roots.png)

以 $u^3-3u+1=0$ 为例，$p=-3$、$q=1$、$\Delta=-0.75$。两个立方量为 $-0.5\pm0.866025i$，模长为 1，正虚部立方量的角度为 $120^\circ$。开立方后得到 $40^\circ$、$160^\circ$、$280^\circ$ 三个角度。图中右侧的三个横坐标乘以 2 就是三个实根。

| 角度 | $2\cos\theta$ | `PositiveSet` |
| --- | ---: | --- |
| $40^\circ$ | 1.532089 | 保留 |
| $160^\circ$ | -1.879385 | 过滤 |
| $280^\circ$ | 0.347296 | 保留 |

源码 `r = 2 * std::cbrt(r)` 已将共轭相加所需的系数 2 合并到模长中，再用 `ux = r*cos(theta)`、`uyi = r*sin(theta)` 配合余弦和角公式计算其余两个实根。`ux` 本身已是其中一个降幂三次方程的实根，`uyi` 是计算偏移角余弦值的中间量，不是原多项式的虚根。最后三个候选分别减去 `bover3a`，还原原始变量后才执行非负筛选。[S1]

原方程拥有三个不同的实根，但 Cardano 的中间量为复数，这并不矛盾。三倍角公式与复数极坐标是同一数学结构的两种表示；这里不需要创建 `std::complex` 对象，就能使用实数运算得到结果。

### 3.5 判别量接近零：重根分支

当判别量精确为零时，令 $s=\sqrt[3]{-q/2}$，则 $p=-3s^2$，因此：

$$
u^3+pu+q=(u-2s)(u+s)^2
$$

两个不同实根分别为 $2s$ 与 $-s$。源码通过 `w = 2 * std::cbrt(-halfq)` 得到第一根，`w * cos120` 得到第二根，再分别减去 `bover3a`。若 $p=q=0$，两者重合于三重根，源码可能插入两个相同的非负值。对于只是在 epsilon 范围内接近重根的情况，返回的是这一分支的近似计算结果，并非精确的重数判定。[S1]

### 3.6 回到调用方：已有轨迹的指定位置查询

`Profile::get_first_state_at_position()` 遍历七个主体运动阶段。如果某个阶段的时间为零则跳过；若阶段起点已满足目标位置和 `time_after` 条件则直接返回。否则，当前阶段采用恒定 Jerk 的运动学积分：[S4]

$$
p(\tau)=p_i+v_i\tau+\frac12a_i\tau^2+\frac16j_i\tau^3
$$

其中 $\tau$ 是当前阶段的局部时间，$p_i$、$v_i$、$a_i$、$j_i$ 是该阶段初始位置、速度、加速度及恒定 Jerk。要求 $p(\tau)=p_t$，即可得到一般三次方程：

$$
\frac{j_i}{6}\tau^3+\frac{a_i}{2}\tau^2+v_i\tau+(p_i-p_t)=0
$$

`Profile::get_first_state_at_position()` 的实际调用片段如下：[S4]

```cpp
for (const double _t: roots::solve_cubic(j[i]/6, a[i]/2, v[i], p[i] - pt)) {
    if (0 < _t && time_after - t_cum <= _t && _t <= t[i]) {
        time = _t + t_cum;
        return true;
    }
}
```

局部时间必须严格大于零、不得早于指定搜索起点且不得超过当前阶段时间。返回的 `time` 是局部时间与主体轨迹此前累计时间 `t_cum` 之和。由于 `PositiveSet::begin()` 会排序，当前阶段按非负根从小到大搜索，符合条件的第一个根就是该阶段最早的可用时间。外层阶段也按时间顺序遍历，因此按这些候选根寻找满足条件的首次经过时间；终点还存在单独的近似匹配处理。对于整个阶段恒等于目标位置且查询起点落在阶段内部的退化情况，不能把有限根容器理解成能枚举无穷多个经过时间。[S4]

这个调用说明了三次函数必须支持低次退化的原因：当 `j[i]` 为零时，位置方程成为二次方程；当 `a[i]` 也为零时，进一步变成一次方程。求解的是已有轨迹的位置查询，并不是生成新的运动轨迹。

## 4. solve_resolvent() 与 solve_quart_monic()：辅助三次方程到四次方程

位置 Step1 的三组四次方程，以及位置 Step2 的导数四次方程，都进入 `solve_quart_monic()`。首一（Monic）多项式指最高次项系数为 1 的多项式。四次求根器要求这一形式，而 `solve_cubic()` 支持一般系数。[S1][S2][S3]

### 4.1 solve_resolvent()：辅助三次方程不能过滤负根

一般首一四次方程 $x^4+ax^3+bx^2+cx+d=0$ 可以写成两个二次因式的乘积：

$$
(x^2+p_1x+q_1)(x^2+p_2x+q_2)=0
$$

引入 $y=q_1+q_2$ 后，系数约束可整理为辅助三次方程（Resolvent Cubic）：

$$
y^3-by^2+(ac-4d)y-a^2d-c^2+4bd=0
$$

`solve_quart_monic()` 构造该方程的三个系数，调用 `solve_resolvent(x3, a3, b3, c3)`。其中 `x3` 用于保存辅助根或相关复根信息；返回值决定四次求根器能够从哪些数组元素中选择辅助根。[S1]

```cpp
// Solve resolvent eqaution of corresponding Quartic equation
// The input x must be of length 3
// Number of zeros are returned
inline int solve_resolvent(std::array<double, 3>& x, double a, double b, double c) {
    constexpr double cos120 = -0.50;
    constexpr double sin120 = 0.866025403784438646764;

    a /= 3;
    const double a2 = a * a;
    double q = a2 - b / 3;
    const double r = (a * (2 * a2 - b) + c) / 2;
    const double r2 = r * r;
    const double q3 = q * q * q;

    if (r2 < q3) {
        const double qsqrt = std::sqrt(q);
        const double t = std::min(std::max(r / (q * qsqrt), -1.0), 1.0);
        q = -2 * qsqrt;

        const double theta = std::acos(t) / 3;
        const double ux = std::cos(theta) * q;
        const double uyi = std::sin(theta) * q;
        x[0] = ux - a;
        x[1] = ux * cos120 - uyi * sin120 - a;
        x[2] = ux * cos120 + uyi * sin120 - a;
        return 3;

    } else {
        double A = -std::cbrt(std::abs(r) + std::sqrt(r2 - q3));
        if (r < 0.0) {
            A = -A;
        }
        const double B = (0.0 == A ? 0.0 : q / A);

        x[0] = (A + B) - a;
        x[1] = -(A + B) / 2 - a;
        x[2] = std::sqrt(3) * (A - B) / 2;
        if (std::abs(x[2]) < DBL_EPSILON) {
            x[2] = x[1];
            return 2;
        }

        return 1;
    }
}
```

与 `solve_cubic()` 相比，这里已经知道最高次项系数为 1，因此输入仅为三个系数。令原辅助方程系数为 $\alpha,\beta,\gamma$，变量替换 $y=u-\alpha/3$ 后得到 $u^3-3Qu+2R=0$，其中：

$$
Q=\frac{\alpha^2}{9}-\frac{\beta}{3},\qquad R=\frac{\alpha^3}{27}-\frac{\alpha\beta}{6}+\frac{\gamma}{2}
$$

源码的 `q` 和 `r` 分别对应 $Q$、$R$，`r2 < q3` 对应 $R^2<Q^3$。三个实根时，利用 $u=-2\sqrt Q\cos\theta$ 和三倍角公式得到 $\cos3\theta=R/(Q\sqrt Q)$。`std::min/std::max` 将 `acos` 的输入限制在 $[-1,1]$，避免边界浮点误差产生非法反余弦参数；随后用相隔 $120^\circ$ 的角度求三个实根。这里的局部 `q` 又被改写为 $-2\sqrt Q$，并非始终保存最初的 $Q$。

另一分支使用 Cardano 根式并通过 `q / A` 得到另一项。`A` 为零时显式令 `B=0`。在精确代数下，令 $A,B$ 表示两个相配的实立方根，可以写出全部三个根：

$$
\begin{aligned}
y_1&=A+B-\frac{\alpha}{3}\\
y_{2,3}&=-\frac{A+B}{2}-\frac{\alpha}{3}\pm i\frac{\sqrt3(A-B)}2
\end{aligned}
$$

因此该函数的返回约定必须与数组内容共同解释，而不是把三个数组元素都当作独立的实根。[S1]

| 返回值 | `x[0]` | `x[1]` | `x[2]` |
| ---: | --- | --- | --- |
| 3 | 第一实根 | 第二实根 | 第三实根 |
| 2 | 单根对应值 | 重根对应值 | 与 `x[1]` 相同 |
| 1 | 唯一实根 | 共轭复根实部 | 共轭复根的带符号虚部 |

返回 2 的分支使用 `abs(x[2]) < DBL_EPSILON` 判断虚部接近零；三重根时 `x[0]` 和 `x[1]` 也可重合。返回 1 时，不能把 `x[1]`、`x[2]` 当作另外两个实根。`solve_cubic()` 过滤所有负根，且没有这套返回约定，因此不能直接替换 `solve_resolvent()`。

### 4.2 solve_quart_monic()：构造两个二次因式并求根

```cpp
//! Calculate all roots of the monic quartic equation: x^4 + a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 4> solve_quart_monic(double a, double b, double c, double d) {
    PositiveSet<double, 4> roots;

    if (std::abs(d) < DBL_EPSILON) {
        if (std::abs(c) < DBL_EPSILON) {
            roots.insert(0.0);

            const double D = a * a - 4 * b;
            if (std::abs(D) < DBL_EPSILON) {
                roots.insert(-a / 2);
            } else if (D > 0.0) {
                const double sqrtD = std::sqrt(D);
                roots.insert((-a - sqrtD) / 2);
                roots.insert((-a + sqrtD) / 2);
            }
            return roots;
        }

        if (std::abs(a) < DBL_EPSILON && std::abs(b) < DBL_EPSILON) {
            roots.insert(0.0);
            roots.insert(-std::cbrt(c));
            return roots;
        }
    }

    const double a3 = -b;
    const double b3 = a * c - 4 * d;
    const double c3 = -a * a * d - c * c + 4 * b * d;

    std::array<double, 3> x3;
    const int number_zeroes = solve_resolvent(x3, a3, b3, c3);

    double y = x3[0];
    // Choosing Y with maximal absolute value.
    if (number_zeroes != 1) {
        if (std::abs(x3[1]) > std::abs(y)) {
            y = x3[1];
        }
        if (std::abs(x3[2]) > std::abs(y)) {
            y = x3[2];
        }
    }

    double q1, q2, p1, p2;

    double D = y * y - 4 * d;
    if (std::abs(D) < DBL_EPSILON) {
        q1 = q2 = y / 2;
        D = a * a - 4 * (b - y);
        if (std::abs(D) < DBL_EPSILON) {
            p1 = p2 = a / 2;
        } else {
            const double sqrtD = std::sqrt(D);
            p1 = (a + sqrtD) / 2;
            p2 = (a - sqrtD) / 2;
        }
    } else {
        const double sqrtD = std::sqrt(D);
        q1 = (y + sqrtD) / 2;
        q2 = (y - sqrtD) / 2;
        p1 = (a * q1 - c) / (q1 - q2);
        p2 = (c - a * q2) / (q1 - q2);
    }

    constexpr double eps {16 * DBL_EPSILON};

    D = p1 * p1 - 4 * q1;
    if (std::abs(D) < eps) {
        roots.insert(-p1 / 2);
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p1 - sqrtD) / 2);
        roots.insert((-p1 + sqrtD) / 2);
    }

    D = p2 * p2 - 4 * q2;
    if (std::abs(D) < eps) {
        roots.insert(-p2 / 2);
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p2 - sqrtD) / 2);
        roots.insert((-p2 + sqrtD) / 2);
    }

    return roots;
}
```

开头先处理两种可直接降阶的特殊结构：

| 数学条件 | 原方程结构 | 计算方法 |
| --- | --- | --- |
| $d=c=0$ | $x^2(x^2+ax+b)=0$ | 插入零根，再求二次方程 |
| $d=a=b=0$ | $x(x^3+c)=0$ | 插入零根与 $-\sqrt[3]{c}$ |

源码通过 `DBL_EPSILON` 判断系数是否接近零，前一分支还以相同阈值判断二次判别式是否接近零。注意这两条快捷路径没有覆盖所有可能的四次方程退化结构；例如一般的 $d=0,c\ne0$ 不一定立即转为普通三次方程，而可能继续执行一般分支。[S1]

一般分支首先构造辅助三次方程的系数：

$$
a_3=-b,\qquad b_3=ac-4d,\qquad c_3=-a^2d-c^2+4bd
$$

`solve_resolvent()` 返回后，`solve_quart_monic()` 选择实根中绝对值最大的一个 `y`。返回 1 时仅使用 `x3[0]`，其他情况允许比较 `x3[1]` 和 `x3[2]`。选取较大的 $|y|$ 可以增加 $D_q=y^2-4d$，在非退化的实因式分解中增大两个常数项之差的模长。这解释了选择策略的数值意义，但不代表它对任意浮点尺度和重根都具有无条件稳定性。

接着按韦达定理恢复因式系数：

$$
\begin{aligned}
q_1+q_2&=y,&q_1q_2&=d\\
p_1+p_2&=a,&p_1p_2&=b-y\\
p_1q_2+p_2q_1&=c
\end{aligned}
$$

当 $D_q>0$ 时，可由 $q^2-yq+d=0$ 求出 $q_1,q_2$，再通过最后一条系数关系确定正确配对：

$$
\begin{aligned}
q_{1,2}&=\frac{y\pm\sqrt{y^2-4d}}2\\
p_1&=\frac{aq_1-c}{q_1-q_2}\\
p_2&=\frac{c-aq_2}{q_1-q_2}
\end{aligned}
$$

当 $D_q$ 为零时，两个常数项相等，不能再除以 $q_1-q_2$。此时使用 $p^2-ap+b-y=0$ 恢复两个一次项系数；判别式也接近零时，两个一次项系数同为 $a/2$。源码将绝对值小于 `DBL_EPSILON` 的 $D_q$ 进入该特殊路径。

得到因式后分别使用二次方程求根公式。一般分支使用 `16 * DBL_EPSILON` 作为最后两个二次判别式的近零阈值：近零插入一个候选，正且不在近零范围内插入两个候选，负且不在近零范围内不插入。最后由 `PositiveSet` 完成非负筛选。[S1]

![同一四次多项式与两个二次因式的零点关系](images/04-quartic-factors.png)

例如四次方程 $x^4+x^3-7x^2-x+6=0$ 的辅助三次方程为 $y^3+7y^2-25y-175=0$，实根为 $-7,-5,5$。源码选择 $y=-7$，得到 $q_1=-1$、$q_2=-6$、$p_1=0$、$p_2=1$，原式分解为 $(x^2-1)(x^2+x-6)$。图中对应四个实根 $-3,-1,1,2$，最终 `PositiveSet` 只返回 1 和 2。辅助根 $y=-7$ 不能被当成运动时间，也不能在辅助三次方程求解时预先过滤负根。

最后，数组重载将四个系数传递给上述实现：

```cpp
//! Calculate the quartic equation: x^4 + b*x^3 + c*x^2 + d*x + e = 0
inline PositiveSet<double, 4> solve_quart_monic(const std::array<double, 4>& polynom) {
    return solve_quart_monic(polynom[0], polynom[1], polynom[2], polynom[3]);
}
```

它的数组长度是 4，按三次项、二次项、一次项、常数项排列，不包含首项 1。四次求根函数返回的是候选根，而不是保证每个根在实际浮点运算下都满足所需残差的证明。例如因式恢复过程中若判别式为明显负值，源码并未对所有 `sqrt()` 逐一设置非法输入保护。调用方仍需检查时间范围及轨迹结果。

## 5. poly_eval()：从系数数组计算多项式值

在 Position Step2 的高次方程搜索过程中，`poly_eval()` 用来计算搜索端点、驻点以及 Newton 迭代点的函数值。它和前面的解析求根器职责不同：求值输入已知 $x$，输出 $P(x)$；求根输入 $P(x)=0$ 的系数，输出可能的 $x$。[S1][S3]

```cpp
//! Evaluate a polynomial of order N at x
template<size_t N>
inline double poly_eval(const std::array<double, N>& p, double x) {
    double retVal = 0.0;
    if constexpr (N == 0) {
        return retVal;
    }

    if (std::abs(x) < DBL_EPSILON) {
        retVal = p[N - 1];
    } else if (x == 1.0) {
        for (int i = N - 1; i >= 0; i--) {
            retVal += p[i];
        }
    } else {
        double xn = 1.0;

        for (int i = N - 1; i >= 0; i--) {
            retVal += p[i] * xn;
            xn *= x;
        }
    }

    return retVal;
}
```

`N` 是系数数量，而不是多项式最高次数。数组按降幂排列：

$$
P(x)=p_0x^{N-1}+p_1x^{N-2}+\cdots+p_{N-1}
$$

`N == 0` 时直接返回 0；当 `abs(x) < DBL_EPSILON` 时直接返回常数项；当 `x == 1.0` 时只需要累加所有系数。前一个是浮点近零近似，后一个是精确比较。其余输入则从常数项向最高次项遍历，每轮先累加当前项，然后用 `xn *= x` 递推下一次幂。[S1]

以 `std::array<double, 4> p {2, -3, 4, -5}` 为例，表示 $P(x)=2x^3-3x^2+4x-5$。取 $x=2$，普通分支执行过程如下：

| 循环索引 `i` | `p[i]` | `xn` | 当前乘积 | 累加值 `retVal` |
| ---: | ---: | ---: | ---: | ---: |
| 3 | -5 | 1 | -5 | -5 |
| 2 | 4 | 2 | 8 | 3 |
| 1 | -3 | 4 | -12 | -9 |
| 0 | 2 | 8 | 16 | 7 |

最终 $P(2)=7$。该实现是幂次递推加权累加，不是 Horner（秦九韶）算法；不需要对每一项单独调用 `pow()`，也没有额外的误差补偿或溢出检测。

不同接口的系数数组表示尤其需要区分：

| 接口 | 对 $x^4+ax^3+bx^2+cx+d$ 的数组输入 |
| --- | --- |
| `solve_quart_monic()` | `{a, b, c, d}` |
| `poly_eval()` / `poly_derivative()` / `poly_monic_derivative()` | `{1, a, b, c, d}` |

不能把省略了首项的四次求根器参数直接传入多项式求值函数，否则求值函数会将其视为最多三次的多项式。[S1]

## 6. poly_derivative()：生成导数的系数数组

`shrink_interval()` 在进入迭代前调用 `poly_derivative(p)`，生成原函数的真实导数多项式；随后 `poly_eval()` 分别计算原函数值与导数值。该函数返回的是一组系数，不是特定点处的导数值。[S1]

```cpp
// Calculate the derivative poly coefficients of a given poly
template<size_t N>
inline std::array<double, N-1> poly_derivative(const std::array<double, N>& coeffs) {
    std::array<double, N-1> deriv;
    for (size_t i = 0; i < N - 1; ++i) {
        deriv[i] = (N - 1 - i) * coeffs[i];
    }
    return deriv;
}
```

对 $N$ 个降幂排列的系数，数组中下标 $i$ 对应的幂次为 $N-1-i$，因此对每个非常数项求导时只需将原系数乘以原幂次，输出长度减少 1。

$$
\frac{d}{dx}(c_ix^{N-1-i})=(N-1-i)c_ix^{N-2-i}
$$

继续使用前面的三次多项式：

$$
\begin{aligned}
P(x)&=2x^3-3x^2+4x-5\\
P'(x)&=6x^2-6x+4
\end{aligned}
$$

| 原系数 | 对应幂次 | 求导结果的系数 |
| ---: | ---: | ---: |
| 2 | 3 | 6 |
| -3 | 2 | -6 |
| 4 | 1 | 4 |
| -5 | 0 | 不保留 |

于是 `poly_derivative()` 返回 `{6, -6, 4}`；若进一步使用 `poly_eval(deriv, 2.0)`，可得 $P'(2)=16$。Newton 法需要的 `f` 与 `df` 由两个通用求值调用得到，不必为不同阶数的多项式手写导数公式。

这个模板要求 `N >= 1`。常数多项式（`N == 1`）产生长度为零的导数数组，由 `poly_eval()` 将其求值为 0；空输入则不符合 `N-1` 的数组长度契约。[S1]

## 7. poly_monic_derivative()：为什么导数还要首一化

与 `shrink_interval()` 需要真实导数不同，Position Step2 的 `time_vel()` 在查找多项式驻点时，只关心导数等于零的位置。因为 `solve_quart_monic()` 要求最高次项系数为 1，所以需要先将导数首一化。[S1][S3]

```cpp
template<size_t N>
inline std::array<double, N-1> poly_monic_derivative(const std::array<double, N>& monic_coeffs) {
    std::array<double, N-1> deriv;
    deriv[0] = 1.0;
    for (size_t i = 1; i < N - 1; ++i) {
        deriv[i] = (N - 1 - i) * monic_coeffs[i] / (N - 1);
    }
    return deriv;
}
```

设原多项式本身为首一多项式，次数为 $n=N-1$，则其真实导数的最高次项系数是 $n$。将导数整体除以 $n$：

$$
Q(x)=\frac{P'(x)}n
$$

就得到另一个首一多项式。源码直接设置 `deriv[0] = 1.0`，其余系数按原幂次乘积除以 `N-1`。调用前提是输入为首一多项式且至少包含两个系数；该函数不检查这一前提，也不负责将一般非首一输入自动归一化。[S1]

例如原始五次多项式 $P(x)=x^5-5x^3+4x$：

$$
\begin{aligned}
P'(x)&=5x^4-15x^2+4\\
Q(x)&=x^4-3x^2+0.8
\end{aligned}
$$

两种求导接口分别产生：

| 操作 | 系数数组 |
| --- | --- |
| 原多项式 | `{1, 0, -5, 0, 4, 0}` |
| `poly_derivative()` | `{5, 0, -15, 0, 4}` |
| `poly_monic_derivative()` | `{1, 0, -3, 0, 0.8}` |

![真实导数与首一化导数的共同零点](images/05-monic-derivative.png)

首一化仅缩放纵坐标，不改变零点。因此求解 $Q(x)=0$ 就能得到 $P'(x)=0$ 的位置，这些位置称为驻点；驻点是导数为零的点，不一定都是局部极值。

然而，Newton 法中的分子和分母必须匹配。如果原函数为 $P(x)$，却使用 $P'(x)/n$ 作分母，修正量会被扩大 $n$ 倍。只有在分子、分母同时使用同一个缩放后的函数及其导数时，比值才保持不变。

### 7.1 回到 Step2 的四次导数求根调用

`PositionThirdOrderStep2::time_vel()` 的一般 UDDU 分支（四个非零 Jerk 的符号顺序为 Up-Down-Down-Up）构造五次首一多项式后执行：[S3]

```cpp
auto deriv = roots::poly_monic_derivative(polynom);
auto dderiv = roots::poly_derivative(deriv);

// Solve 4th order derivative analytically
auto d_extremas = roots::solve_quart_monic(deriv[1], deriv[2], deriv[3], deriv[4]);
```

`deriv` 是四次首一导数，`dderiv` 则是 `deriv` 的真实导数，两者可配对执行针对 `deriv` 零点的 Newton 修正。四次求根调用明确省略 `deriv[0]` 的首项 1。返回的 `d_extremas` 是原五次多项式驻点候选，并非原多项式的根；调用方还会筛选边界、修正驻点及检查原多项式值，然后使用 `shrink_interval()` 在适合的区间内求根。

## 8. shrink_interval()：安全 Newton 法

普通 Newton 法（牛顿迭代法）使用函数值及局部切线斜率计算下一次根估计：

$$
x_{n+1}=x_n-\frac{F(x_n)}{F'(x_n)}
$$

它能够在适合的初值和非零导数条件下快速逼近单根，却不能保证新估计保持在运动规划所允许的时间区间内。`shrink_interval()` 结合二分法与 Newton 法：当切线给出的候选超出区间或步幅过大时，采用二分法；否则接受 Newton 修正。调用方负责提供连续多项式及异号端点，并对返回候选继续进行轨迹约束检查。[S1][S3]

### 8.1 二分法如何保持根所在的区间

设连续函数 $F(x)$ 在 $l<h$ 时满足 $F(l)<0$、$F(h)>0$。根据介值定理，区间内至少存在一个根。选择中点：

$$
m=\frac{l+h}{2}
$$

如果 $F(m)<0$，就用 $m$ 替代负值端点；如果 $F(m)>0$，则用 $m$ 替代正值端点。如果 $F(m)=0$，已得到根。每次二分都将区间宽度减半，并保留至少一个根。在精确算术下，经过 $n$ 次二分后的宽度为 $L_0/2^n$。

![二分法在 x³−10 的初始区间内逐步缩小异号括区](images/06-bisection.png)

图中函数为 $F(x)=x^3-10$，初始区间 $[0,2.5]$，唯一实根为 $\sqrt[3]{10}\approx2.154435$。每次根据中点函数值更新一侧端点，真实根始终保留在区间内。区间逐次减半能够提供可靠的收缩机制，但接近根时仍以固定比例缩小，通常不如适当初值下的 Newton 法快速。

### 8.2 普通 Newton 法可能跳出合法区间

对同一函数，导数为 $F'(x)=3x^2$。若使用区间中点 1.25 作为 Newton 初值：

$$
\begin{aligned}
x_1&=1.25-\frac{1.25^3-10}{3\times1.25^2}\\
&\approx2.966667
\end{aligned}
$$

![当前估计的 Newton 切线与横轴交于搜索区间之外](images/07-newton-overshoot.png)

当前点的切线与横轴交于区间右边，超过 2.5 的合法上界。这说明即使根已经被异号区间包围，直接执行 Newton 也可能越界。在轨迹求解中，搜索上界可能来自最大阶段时间或加速度约束，不能无条件接受切线交点。

### 8.3 完整源码与初始区间约定

```cpp
// Safe Newton Method
constexpr double tolerance {1e-14};

// Calculate a single zero of polynom p(x) inside [lbound, ubound]
// Requirements: p(lbound)*p(ubound) < 0, lbound < ubound
template<size_t N, size_t maxIts = 128>
inline double shrink_interval(const std::array<double, N>& p, double l, double h) {
    const double fl = poly_eval(p, l);
    const double fh = poly_eval(p, h);
    if (fl == 0.0) {
        return l;
    }
    if (fh == 0.0) {
        return h;
    }
    if (fl > 0.0) {
        std::swap(l, h);
    }

    double rts = (l + h) / 2;
    double dxold = std::abs(h - l);
    double dx = dxold;
    const auto deriv = poly_derivative(p);
    double f = poly_eval(p, rts);
    double df = poly_eval(deriv, rts);
    double temp;
    for (size_t j = 0; j < maxIts; j++) {
        if ((((rts - h) * df - f) * ((rts - l) * df - f) > 0.0) || (std::abs(2 * f) > std::abs(dxold * df))) {
            dxold = dx;
            dx = (h - l) / 2;
            rts = l + dx;
            if (l == rts) {
                break;
            }
        } else {
            dxold = dx;
            dx = f / df;
            temp = rts;
            rts -= dx;
            if (temp == rts) {
                break;
            }
        }

        if (std::abs(dx) < tolerance) {
            break;
        }

        f = poly_eval(p, rts);
        df = poly_eval(deriv, rts);
        if (f < 0.0) {
            l = rts;
        } else {
            h = rts;
        }
    }

    return rts;
}
```

函数模板参数 `N` 是原多项式系数数量，`maxIts` 是迭代次数上限，默认为 128。`tolerance` 是源码固定的绝对步长阈值 $10^{-14}$。[S1]

函数先求原始两个端点的值，若任何一个恰好为零，直接返回对应端点。然后检查 `fl > 0.0`，若成立则交换 `l`、`h`。这是为了统一端点的符号语义，而不是简单按照数值大小排序：交换后 `l` 指向函数值为负的端点，`h` 指向函数值为正的端点（后续迭代也可能为零）。例如对于递减函数，可能有 `l > h`。此时 `(h-l)/2` 为负，`l + (h-l)/2` 仍然是正确的中点。

![递增与递减函数的负值端点 l、非负值端点 h](images/08-bracket-orientation.png)

这里要求初始区间内存在异号端点；除精确端点零根外，函数没有验证 `fl*fh<0`，也没有验证输入端点顺序、有限性等条件。`l` 与 `h` 不是传统意义的永久下界与上界，而是符号括区（Bracket）的两个端点。符号括区是指两个端点函数值异号，能保证连续函数在其中至少有一个根的区间。

| 变量 | 含义 |
| --- | --- |
| `l`、`h` | 符号括区的负值端点与非负值端点 |
| `rts` | 当前根估计，初始取区间中点 |
| `dx` | 当前记录的迭代步长；初始为区间宽度 |
| `dxold` | 历史步长参考；每次接受一种方法前由旧的 `dx` 更新 |
| `deriv` | 由 `poly_derivative(p)` 得到的真实导数系数 |
| `f`、`df` | 当前 `rts` 处的函数值与真实导数值 |

`dxold` 是源码保存的历史参考量，不是每轮重新计算的当前括区宽度，也不能简单理解为始终等于前一次估计值的实际差值：二分分支记录的是半区间宽度，即使当前估计恰好已位于中点。

### 8.4 第一个判断：Newton 候选是否越界

`shrink_interval()` 的循环中先计算一个无需直接除以 `df` 的越界判断。设拟采用的 Newton 候选为：

$$
x_N=rts-\frac f{df}
$$

如果新估计位于两个端点之间，它与两个端点的差值符号相反或其中之一为零：

$$
(x_N-h)(x_N-l)\le0
$$

反过来，两差值同号就表示候选在区间之外。该判断与两个端点的数值顺序无关。代入 Newton 候选表达式，在 $df\ne0$ 时乘以非负的 $df^2$，得到：

$$
\boxed{[(rts-h)df-f][(rts-l)df-f]>0}
$$

这正是源码 `if` 的第一个条件。它先判断候选是否越界，不必先执行 `f/df`；等于零时代表候选落在端点上，不会由此条件判为越界。浮点乘积的上溢、下溢或非有限值仍需要与精确数学关系区分。[S1]

### 8.5 第二个判断：Newton 步幅是否过大

同一 `if` 还有第二个条件：`std::abs(2 * f) > std::abs(dxold * df)`。当 $df\ne0$ 时等价于：

$$
\boxed{\left|\frac f{df}\right|>\frac{|dxold|}{2}}
$$

左侧是准备执行的 Newton 修正量绝对值，右侧是历史步长参考的一半。当 Newton 估计虽然没有越界，但修正量仍然过大时，也转为二分法。这是一项限制迭代步幅的策略，不是额外的数学根条件。

| 越界条件 | 步幅过大条件 | 采用方法 |
| --- | --- | --- |
| 成立 | 任意 | 二分 |
| 不成立 | 成立 | 二分 |
| 不成立 | 不成立 | Newton |

当 `df == 0` 而 `f != 0` 时，第二项在普通有限数值下会拒绝 Newton；若 `df == 0` 且 `f == 0`，两个判断都可能为假，进而出现 `0/0`。因此这里的 Safe Newton Method 表示带有区间和步幅保护的算法，不意味着对所有输入都能成功。

### 8.6 二分与 Newton 如何协同收敛

在二分分支，先保存原 `dx`，再设置 `dx = (h-l)/2`、`rts = l+dx`。在 Newton 分支，同样保存原 `dx`，再设置 `dx=f/df`、`rts-=dx`。若未触发停止条件，则重新计算 `f` 和 `df`，再按函数值符号更新端点。[S1]

```mermaid
flowchart TD
    A["输入异号区间和系数"] --> B{"端点值为零？"}
    B -->|是| C["返回该端点"]
    B -->|否| D["按函数值符号整理 l、h；计算初始中点和导数"]
    D --> E{"Newton 越界或步幅过大？"}
    E -->|是| F["二分：rts = l + (h-l)/2"]
    E -->|否| G["Newton：rts -= f/df"]
    F --> H{"浮点停滞或步长低于阈值？"}
    G --> H
    H -->|是| K["返回当前 rts"]
    H -->|否| I["重新求 f、df，更新相同符号端点"]
    I --> J{"还有迭代次数？"}
    J -->|是| E
    J -->|否| K
```

仍使用 $F(x)=x^3-10$ 和区间 $[0,2.5]$，按源码实际两个分支判断和更新顺序复算，得到以下教学计算结果。这里保留第一次二分重新选择初始中点的行为，并未人为跳过该次循环。

| 次数 | 当前估计 | Newton 候选 | 方法 | 新估计 | 当前绝对残差 |
| ---: | ---: | ---: | --- | ---: | ---: |
| 1 | 1.250000000000 | 2.966666666667 | 二分 | 1.250000000000 | 8.046875e+00 |
| 2 | 1.250000000000 | 2.966666666667 | 二分 | 1.875000000000 | 3.408203e+00 |
| 3 | 1.875000000000 | 2.198148148148 | Newton | 2.198148148148 | 6.211337e-01 |
| 4 | 2.198148148148 | 2.155298234926 | Newton | 2.155298234926 | 1.202948e-02 |
| 5 | 2.155298234926 | 2.154435035975 | Newton | 2.154435035975 | 4.817175e-06 |
| 6 | 2.154435035975 | 2.154434690032 | Newton | 2.154434690032 | 7.744916e-13 |
| 7 | 2.154434690032 | 2.154434690032 | Newton | 2.154434690032 | 1.776357e-15 |
| 8 | 2.154434690032 | 2.154434690032 | Newton | 2.154434690032 | 1.776357e-15 |

![安全 Newton 法的括区、根估计与误差收敛过程](images/09-safe-newton-convergence.png)

前两次二分拒绝了越界的 Newton 候选。第 8 次 Newton 修正后估计值因舍入未发生变化，触发 `temp == rts` 退出；这一算例的最终残差约为 $1.78\times10^{-15}$。第一次迭代虽然仍取 1.25，但由于重新计算函数值并更新负值端点，区间已经收缩；第二次中点变为 1.875。接下来 Newton 候选落入允许区间且符合步长条件，因此直接采用切线修正，快速逼近根。图中竖条表示该轮完成后保存的括区，各个标记均由源码分支逻辑的双精度教学复算得到，不是完整 Ruckig 轨迹运行的实测数据。[S5]

这说明带保护的求根方法并非每轮都将区间减半：二分提供保持括区的回退机制，Newton 提供接近单根时的快速修正，端点符号更新则保留继续搜索的范围。

### 8.7 停止条件及返回语义

`shrink_interval()` 的终止条件如下：[S1]

| 条件 | 含义 |
| --- | --- |
| `fl == 0.0` 或 `fh == 0.0` | 端点已经是零点，直接返回 |
| 二分分支 `l == rts` | 浮点舍入使中点与负值端点重合 |
| Newton 分支 `temp == rts` | 新估计因浮点精度未发生变化 |
| `std::abs(dx) < tolerance` | 记录的步长绝对值低于 $10^{-14}$ |
| 达到 `maxIts` | 结束循环，返回最后估计 |

这里没有独立的收敛状态返回值，也没有在结束前强制检查 `abs(F(rts))` 是否低于某个残差阈值。步长小不等于原函数残差必然小，尤其在多项式系数尺度很大或存在浮点异常时。上层轨迹校验仍是必要环节。

## 9. 高次多项式求根：为什么 Step2 需要导数与区间搜索

`solve_quart_monic()` 可以解析求解首一四次方程，`shrink_interval()` 则只负责在给定括区中逼近一个零点。位置 Step2 一般 UDDU 分支会产生五次多项式，UDUD 分支（Up-Down-Up-Down）会产生六次多项式。由于搜索范围内可能存在多个根，单独调用一次区间求根不足以构成完整搜索过程。[S3]

### 9.1 五次多项式：通过四次导数零点划分单调区间

对可微多项式，如果相邻两个驻点之间导数不为零，则由导数连续性可知该区间内导数保持同号，原函数在区间内严格单调。因此一个这样的区间内部至多存在一个不同的实根；结合两端函数值是否异号，即可决定是否需要进一步数值求根。

以第 7 节的教学多项式为例：

$$
P(x)=x^5-5x^3+4x=x(x^2-1)(x^2-4)
$$

其非负驻点由 $P'(x)=5x^4-15x^2+4=0$ 给出：

$$
x_{1,2}=\sqrt{\frac{15\mp\sqrt{145}}{10}}\approx0.544,\ 1.644
$$

![五次多项式的驻点将合法搜索范围划分为不同单调区间](images/10-stationary-partition.png)

在假定合法搜索范围 $[0.1,2.2]$ 时，可以根据两个驻点划分三个区间。这里使用已知因式分解的多项式，仅用于验证图中的数学根及驻点分割，不代表 Step2 实际生成的系数。

| 搜索区间 | 原函数两端符号 | 处理 |
| --- | --- | --- |
| $[0.1,x_1]$ | 正、正 | 区间内部无根 |
| $[x_1,x_2]$ | 正、负 | 数值求根得到 1 |
| $[x_2,2.2]$ | 负、正 | 数值求根得到 2 |

原多项式的零根不在当前合法范围内；负根也不属于本例的搜索目标。这里并不是通过求导直接求得原方程的根，而是借助导数的零点定位搜索区间，再对原方程执行 `shrink_interval()`。当所有相关驻点都得到正确识别时，这一方法可以避免对同一单调区间重复搜索。

### 9.2 为什么还需要检查驻点自身

单靠端点异号判断可能漏掉偶数重根。对 $F(x)=(x-1)^2$，根为 1，但在 $[0,2]$ 上两端函数值都为正。导数 $F'(x)=2(x-1)$ 却能直接给出驻点 1。若该驻点处原函数值也为零，就发现了重根。

![二重根与横轴相切，端点同号但驻点为零](images/11-tangent-root.png)

这正是 Position Step2 高次方程分支除了检测区间异号之外，还需要将驻点代入原函数、检查残差是否接近零的原因。源码采用具体的浮点阈值，而不是要求任意计算结果必须严格等于零。[S3]

`PositionThirdOrderStep2::time_vel()` 在一般 UDDU 分支中，先由 `poly_monic_derivative()` 得到 `deriv`，再通过 `solve_quart_monic()` 获得 `d_extremas`。以下为该函数中消费驻点候选的完整循环与末端区间处理：[S3]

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

`tz_current` 初始为 `tz_min`，`tz_max` 来自当前候选的阶段时间约束。`orig` 是导数多项式在驻点候选处的残差；`dderiv` 是该导数多项式的真实导数，因此两者可配对进行 Newton 修正。之后 `val_new` 才是原五次多项式在修正驻点处的函数值。源码对这一值检查近零阈值；如果不属于近零分支且当前两端异号，就调用 `shrink_interval()`。末端 `tz_max` 也有区间异号及近零检查。[S3]

`check_root()` 是 `time_vel()` 内定义的局部 lambda（匿名函数对象）。它接收找到的时间候选，针对原始位移条件进一步修正，构造七阶段 `profile.t`，最后调用 `Profile::check_with_timing()` 校验。成功则 `time_vel()` 提前返回 `true`，失败则继续搜索。这里只保留区间求根的直接消费关系，候选系数、`tz_min/tz_max` 的完整来源和位移还原留在 Position Step2 的源码篇展开。

需要区分数学上的完整驻点分割和当前实现的具体搜索策略。例如上述循环直接跳过 `tz >= tz_max` 的候选，原代码没有在该处显式检查 `tz < tz_min`，Newton 修正后也没有再次执行相同的上界判断。因此不能将教科书意义的完整区间隔离证明直接当成此实现对所有浮点输入都能找到所有根的保证。这里的目标是找到一个满足完整轨迹约束的候选，而非提供通用的全部实根枚举接口。[S3]

### 9.3 六次多项式：两次求导，再逐层向上搜索

六次首一多项式不能直接使用四次解析求根器。`PositionThirdOrderStep2::time_vel()` 的 UDUD 分支构造六次首一多项式后，首先进行两次首一化求导：[S3]

```cpp
std::array<double, 6> deriv = roots::poly_monic_derivative(polynom);
std::array<double, 5> dderiv = roots::poly_monic_derivative(deriv);
```

令原六次多项式为 $P_6$，则 `deriv` 对应五次首一多项式 $Q_5=P_6'/6$，`dderiv` 对应四次首一多项式 $Q_4=Q_5'/5=P_6''/30$。比例缩放不会改变驻点所在的横坐标。源码随后通过四次解析求根找到 $Q_5$ 的驻点，以这些驻点为边界检查 $Q_5$ 的异号区间，并将区间存入 `Set<std::pair<double, double>, 6>`。接着 `shrink_interval(deriv, interval.first, interval.second)` 求出 $Q_5$ 的零点，它们就是 $P_6$ 的驻点候选；最后利用这些候选及搜索端点对原六次多项式进行区间求根。[S3]

```mermaid
flowchart TD
    A["六次多项式 P6"] --> B["首一化求导，五次 Q5"]
    B --> C["再次首一化求导，四次 Q4"]
    C --> D["solve_quart_monic()：求 Q4 的非负根"]
    D --> E["用 Q5 的驻点划分其搜索区间"]
    E --> F["shrink_interval()：求 Q5 的根"]
    F --> G["用 P6 的驻点划分原方程搜索区间"]
    G --> H["shrink_interval()：求 P6 的根"]
    G --> I["检查驻点是否为原方程的根"]
    H --> J["check_root()：还原阶段时间并校验"]
    I --> J
```

这是逐层降阶和逐层向上搜索的结合，并不是将六次方程求导两次后，直接把四次方程的根当作六次方程的根。理想数学条件下，各层驻点帮助隔离原函数的不同根；实际实现还受到合法时间范围、重复根、浮点误差及候选校验影响，不能宣称对任意多项式都能完整枚举所有实根。

## 10. 从解析求根到指定时间轨迹

`roots.hpp` 将运动学问题中的数学运算与轨迹约束分开。Step1 已经展示三次辅助方程、四次解析根和 Newton 精度修正的应用；Step2 则利用导数零点、括区与安全 Newton 法处理指定时间下更高次的轨迹方程。

| 数学机制 | 对应函数 | 调用方如何使用 |
| --- | --- | --- |
| Cardano 公式与复数极坐标 | `solve_cubic()` | 查询经过位置的时间及三次轨迹方程候选 |
| Cardano 公式与三倍角法 | `solve_resolvent()` | 恢复四次方程二次因式的辅助变量 |
| Ferrari 降阶法 | `solve_quart_monic()` | Step1 时间候选、Step2 导数驻点候选 |
| 幂次递推 | `poly_eval()` | 计算函数值、残差和斜率 |
| 普通求导 | `poly_derivative()` | 提供与原函数匹配的 Newton 导数 |
| 首一化求导 | `poly_monic_derivative()` | 降低搜索多项式的次数并适配首一四次求根 |
| 二分与 Newton 结合 | `shrink_interval()` | 在异号区间中数值求解一个根 |

解析求根、数值精度修正及轨迹校验是三个不同的职责。求根器提供候选；上层构造运动状态，判断时间、运动边界和终态能否满足目标。下一阶段 `position_third_step2.cpp` 将进一步说明指定总时间 `tf` 如何约束七阶段时间，以及上述数学工具如何协同形成可行轨迹。

## 资料来源

### [S1] Ruckig 求根工具源码

- 类型：目标版本上游源码。
- 版本：`14c9814ff00e683daa3877028b422411d2264653`。
- 定位：[include/ruckig/roots.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/roots.hpp)。
- 使用位置：全文核心函数与第 1～8 节。
- 支撑内容：`pow2()`、`Set`、`PositiveSet`、`solve_cubic()`、`solve_resolvent()`、`solve_quart_monic()`、`poly_eval()`、`poly_derivative()`、`poly_monic_derivative()`、`shrink_interval()` 的原始实现、数据契约与分支行为。

### [S2] Position Step1 四次时间方程

- 类型：目标版本上游源码。
- 版本：与 [S1] 相同。
- 定位：[src/ruckig/position_third_step1.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/position_third_step1.cpp#L130-L284)，`PositionThirdOrderStep1::time_all_none_acc0_acc1()`。
- 使用位置：第 1、4、10 节。
- 支撑内容：三组首一四次多项式的求根入口、候选时间及后续修正和轨迹校验。

### [S3] Position Step2 高次多项式搜索

- 类型：目标版本上游源码。
- 版本：与 [S1] 相同。
- 定位：[src/ruckig/position_third_step2.cpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/src/ruckig/position_third_step2.cpp#L259-L484)，`PositionThirdOrderStep2::time_vel()`。
- 使用位置：第 1、2、3、4、5、7、8、9、10 节。
- 支撑内容：三次特例、UDDU 五次多项式、UDUD 六次多项式、导数首一化、驻点修正、异号区间搜索与候选校验。

### [S4] Profile 指定位置查询

- 类型：目标版本上游源码。
- 版本：与 [S1] 相同。
- 定位：[include/ruckig/profile.hpp](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/include/ruckig/profile.hpp#L476-L505)，`Profile::get_first_state_at_position()`。
- 使用位置：第 1、3 节。
- 支撑内容：阶段三次位置方程系数、低次退化、时间范围筛选及首次经过时间。

### [S5] 数学图表与教学计算

- 类型：理论推导、确定性绘图、双精度数值复算。
- 定位：正文第 2～4、7～9 节中的多项式系数、极坐标参数、二分区间和 Newton 迭代规则。
- 使用位置：正文对应图表和迭代数值表。
- 支撑内容：曲线由正文公式直接计算；安全 Newton 迭代按 [S1] 中的分支及停止条件复算。未执行完整 Ruckig 求解器，不将教学计算作为实际轨迹测试结果。

### [S6] Ruckig 源码许可

- 类型：上游许可证。
- 版本：与 [S1] 相同。
- 定位：[MIT License](https://github.com/pantor/ruckig/blob/14c9814ff00e683daa3877028b422411d2264653/LICENSE)。
- 使用位置：全文引用的上游 C++ 源码。
- 支撑内容：源代码版权与使用许可。以下保留上游版权和许可声明。[S6]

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
