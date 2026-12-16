# Q101　用全部训练约束核验直接流的误选数

[硬行筛查](screen.md)不能排除达到给定错误数的训练集时，按条件分布补齐其余掩码。[整数判定器](../checks-indep/q101_direct_upper.hpp)在同一份完整数据上给出两个计数 $L,U$。若 $G_F$ 是单位间隔下的最小 Frobenius 范数解，则
$$
L\ \le\ \#\{s_j s^\top (G_F)_j<0\}
\ \le\ \#\{s_j s^\top (G_F)_j\le0\}\ \le\ U .
$$
[直接流方向定理](flow.md)使它们也夹住充分晚时的实际误选数。在[平均误选率估计](mean.md)中，给定阈值 $t$，$U<t$ 就能排除至少 $t$ 项误选，$L\ge t$ 就能确认。若 $L<t\le U$，上界统计须保留这份数据对应的可能错误。

## 1　两个候选点给出的距离界

每个查询 $s\in\{\pm1\}^8$ 有 $1\le k\le8$ 个合法掩码。对其中一行 $e$ 记掩码为 $m$、翻转数为 $r_e$，写
$$
C_e=s(s\odot m)^\top,\qquad 2\le r_e=\operatorname{tr}C_e\le8,\qquad
\|C_e\|_F^2=8r_e .
$$
这是训练行的两倍。取 $D=2^{24}$，令 $V=DG_F$，它是原点到 $\langle C_e,V\rangle\ge2D$ 全部约束交集的投影。

取任意非负整数 $\lambda_e$，令 $H=\sum_e\lambda_e C_e$。展开 $\|V-H\|_F^2\ge0$ 给出对偶下界
$$
\|V\|_F^2\ge J:=4D\sum_e\lambda_e-\|H\|_F^2 .
$$
再取
$$
a=\max_e\left\lceil\frac{(2D-\langle C_e,H\rangle)_+}{r_e}\right\rceil,\qquad
P=H+aI .
$$
扫描全部 $256k$ 行后 $P$ 必可行。由投影不等式 $\langle V,P-V\rangle\ge0$ 得
$$
\boxed{\quad\|V-P\|_F^2\le\|P\|_F^2-\|V\|_F^2\le\|P\|_F^2-J=:B.\quad}
$$
上述不等式不要求乘子满足互补松弛或候选点接近最优。

## 2　将距离界换成误选计数

对任一测试项令 $z=s_js^\top P_j$。相应线性泛函的 Frobenius 范数为 $\sqrt8$，故
$$
|s_js^\top V_j-z|\le\sqrt{8B}.
$$
若 $z>0$ 且 $z^2>8B$，排除这项错误。其余测试全部计入上界，只有 $z<0$ 且 $z^2>8B$ 的测试计入下界。等号一律留在上界。

第 $j$ 列最小的 $z$ 为 $P_{jj}-\sum_{i\ne j}|P_{ij}|$。如果最小值已能排除错误，就跳过整列。否则只枚举最高位固定的 128 个查询，计数乘二，因为 $s$ 与 $-s$ 的测试相同。不同核验轮的上界取最小值，下界取最大值。

## 3　整数迭代与提前结束

程序从零乘子开始，先轮流更新全部恰翻两位的行。对于当前行 $e$，将
$$
\frac{2D-\langle C_e,H\rangle}{8r_e}
$$
舍入到最近整数，再与 $-\lambda_e$ 取较大值，得到增量 $u$。同步加上 $u$ 和 $uC_e$ 到 $\lambda_e$ 和 $H$。由于目标增量恰是
$$
J_{\rm new}-J=2u(2D-\langle C_e,H\rangle)-8r_e u^2 ,
$$
此更新在所有允许的整数增量中最优，故 $J\ge0$ 始终成立。

第 8、16、32 等轮、乘子全未变化的轮次和最后一轮均核验全部约束。把当前 $H$ 违反且尚未加入的行列入后续更新。每行至多加入一次。上界低于阈值即可结束，乘子全未变化且未加入新行时也结束。即使提前结束，每次核验都使用全体训练行构造 $P$，所以计数界有效。

## 4　整数范围

程序在 32 位有符号整型中保存乘子、矩阵元素与点积，在 64 位有符号整型中保存平方和。由 $J\ge0$ 和 $r_e\ge2$，
$$
\|H\|_F^2\le4D\sum_e\lambda_e
\le2D\operatorname{tr}H\le2D\sqrt8\|H\|_F .
$$
因此 $\|H\|_F\le2\sqrt8D$，$\sum_e\lambda_e\le8D$。从零开始，以下估计也保证每次更新的中间整数都可表示。

- 任一训练行点积及其部分和的绝对值至多 $16\sqrt{r_e}D<46D$。更新分子加上舍入偏移后绝对值小于 $49D$，每次增量绝对值至多 $8D$。累加、取相反数和更新矩阵元素皆在 $2^{31}$ 内。
- $a\le13D$，因为 $(2+16\sqrt r)/r<13$ 对 $2\le r\le8$ 成立。测试列点积与求最小值时的绝对值和至多 $16D+13D=29D$。
- $\|P\|_F\le15\sqrt8D$，所以 $B\le1800D^2$。累加 $B$ 时先减 $4D\sum_e\lambda_e$，再加两项平方和，部分和绝对值至多 $1832D^2$。比较所用的 $8B$ 和测试值平方都小于 $2^{14}D^2=2^{62}$。

## 5　接口与复核

调用为 `direct_upper(masks,k,threshold,max_rounds,&positive)`。掩码是按查询编号连续存放的 $256\times k$ 个字节，第 $j$ 位为 1 表示翻转该位。查询编号 $s$ 对应符号 $(-1)^{\operatorname{bit}_j(s)}$。返回值是 $U$，可选输出 `positive` 是 $L$。完整的抽样和统计复现见[硬行筛查](screen.md)与[均值比较](mean.md)。

两个确定输入可以直接检查计数约定。若每个查询都只选同一个掩码 $m$，翻转数为 $r$，则对所有查询的约束取平均得 $\sum_{j:m_j=1}G_{jj}\ge2$。最小范数解在这些对角元取 $2/r$，其余位置为零。故严格错误为零，非正项为 $256(8-r)$。阈值为 1、最多 512 轮时，掩码 `0x11` 给出 $[0,1536]$，掩码 `0xff` 给出 $[0,0]$。

在 `review/checks-indep` 运行以下两例。

```sh
g++ -std=c++17 -O2 -x c++ -o /tmp/q101_upper_check - <<'CPP'
#include "q101_direct_upper.hpp"
#include <cstdio>
int main() {
    std::uint8_t masks[256];
    for (int mask : {0x11, 0xff}) {
        std::fill_n(masks, 256, mask);
        int lower;
        int upper = direct_upper(masks, 1, 1, 512, &lower);
        std::printf("%02x %d %d\n", mask, lower, upper);
    }
}
CPP
/tmp/q101_upper_check
```
