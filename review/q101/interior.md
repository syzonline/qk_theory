# Q101　两个等宽组的内部选解

**只要硬行在可见空间内包围零，且初值满足 (I)，联合梯度流必选中最优线段内部。** 两组都保留正的主阶分差，所有单比特测试最终严格为正。这一结论不要求某一条容易行实际出现。它把[全局证书](tame.md)和[可见残差定理 R](face.md)接到一起。初值的作用见[仅激活一组时的反例](rank-endpoint.md)。

## 1　陈述

设 $d=2n$，$P_A,P_B$ 是两组的坐标投影，$T=P_A-P_B$，$\mathcal W=\{I,T\}^{\perp}$。取任意有限训练行 $X_i$，要求
$$
\operatorname{tr}_A X_i\ge1/2,\qquad
\operatorname{tr}_B X_i\ge1/2,\qquad
\min_{i:\operatorname{tr}X_i=1}\langle X_i,Y\rangle
\le-\eta\|Y\|_F\quad(Y\in\mathcal W),\qquad \eta>0 . \tag{1}
$$
其中 $\operatorname{tr}_A X=\langle P_A,X\rangle$，另一组同理。训练用[全局定理](tame.md)的固定正权重成对 logistic、分组 softmax 或指数损失。假定 $W_0=[U_0\ V_0]$ 满足[条件 (I)](flow.md)，即 $U_0U_0^\top-V_0V_0^\top$ 有 $d$ 个正或 $d$ 个负特征值。则
$$
G/m\longrightarrow I+\tau T,\qquad -1<\tau<1 . \tag{2}
$$
本结论适用于任意等宽两组，先固定一份数据再取训练时间极限。

**主要思路。** 全局定理给出一列时刻，归一化的乘积负梯度趋于 $I/d$。只要此时两组平均打分都趋于正无穷，[剩余弧长界](face.md)就能阻止轨迹靠到端点。为证明缺失组也在增长，下文从指数软最小值中扣掉已占优的那一组分差，比较余下的能量和另一组的因子大小。即使两个增长尺度相差很大，也只用一个标量比值。

## 2　反设极限为一个端点

由 (1)，硬行的某个凸组合等于 $I/d$。单位间隔的最小核范数是 $d$，达到它须有 $\operatorname{tr}G=\|G\|_*=d$，即 $G$ 对称半正定。硬行内球迫使 $\Pi_{\mathcal W}G=0$，故最优集为整条线段 $I+\tau T,\ |\tau|\le1$。由[全局定理式 (1)](tame.md)，令 $\gamma=1/d$，有
$$
G/S\longrightarrow\gamma(I+\tau T),\qquad
S=\|W\|_F^2/2,\qquad \log\|W\|_F=\gamma s+o(s).
$$
下文 $s$ 是该定理的归一化时钟。写
$$
F=-\log\sum_i\omega_i e^{-m_i},\qquad
M=\nabla_G F,\qquad W'=WJ(M)+\mathcal E .
$$
这里 $M$ 是指数权重下的凸组合，与真实归一化梯度之差为 $O(e^{-m})$，其中 $m=\min_i m_i$，$\mathcal E=O(\|W\|e^{-m})$。因为 $\operatorname{tr}M\ge1$，算子范数为 $1/d$ 的聚点只可能为 $I/d$。由该定理存在 $s_j\to\infty$ 满足
$$
M(s_j)\to \gamma I . \tag{3}
$$

若 (2) 不成立，交换两组后可设 $\tau=1$。记
$$
a=\operatorname{tr}_A G/n,\qquad b=\operatorname{tr}_B G/n,\qquad
Y=G-aP_A-bP_B,\qquad
W_B=[UP_B\ VP_B],\qquad N=1+\|W_B\|_F^2 .
$$
由方向收敛和平衡守恒知 $a\sim S/n\to\infty,\ N=o(a),\ |b|\le C N$，且 $m\sim a/2$。由[梯度对齐式 (2)](flow.md)有
$$
D=M-\gamma P_A,\qquad \delta=\|P_A D\|_F+\|D P_A\|_F=o(1),\qquad
\operatorname{tr}_A D=O(e^{-c a}) . \tag{4}
$$
末式使用 $\operatorname{tr}_A X_i>1/2$ 的行都在主阶上不活跃。把 $\langle G,M\rangle\le m+C$ 与 (1) 比较，得到
$$
\frac a2-CN-\delta\|Y\|_F
\ \le\ \langle G,M\rangle
\ \le\ \frac{a+b}2-\eta\|Y\|_F+C .
$$
左侧用 $\|G_{BB}\|_F\le C N$，其余偏移项由 (4) 控制。因此
$$
\|Y\|_F\le C N,\qquad E=F-\gamma\operatorname{tr}_A G=F-a/2,\qquad |E|\le C N . \tag{5}
$$
最后一项还用了 $|F-\langle G,M\rangle|\le C$，这是有限正权重的熵界。

**两侧 Gram 矩阵。** 写 $L=U^\top U,\ K=V^\top V$，$\beta_0=\|UU^\top-VV^\top\|_{\rm op}$ 是常数。由 $-\beta_0 L\preceq L^2-GG^\top\preceq\beta_0 L$，配方后对两侧取算子单调的平方根，有
$$
\sqrt{GG^\top}-\beta_0 I/2\preceq L\preceq \sqrt{GG^\top}+\beta_0 I .
$$
上界用 $(L-\beta_0 I/2)^2\preceq GG^\top+\beta_0^2 I/4$，下界用 $GG^\top\preceq(L+\beta_0 I/2)^2$。对 $K$ 同理。在两个对称矩阵的特征基中展开 Frobenius 距离可见，给特征值取绝对值不会增大该距离。应用于 $J(G)$ 和 $J(aP_A+bP_B)$ 即得
$$
L,\ K=aP_A+|b|P_B+O(1+\|Y\|_F)=aP_A+O(N). \tag{6}
$$
式中两矩阵分别满足相同估计。

## 3　缺失组的因子不能停在有界尺度

定义
$$
R=\nabla_W E=WJ(D),\qquad
g=E/N,\qquad x=N'/(2N),\qquad
v=\|R\|_F/\sqrt N,\qquad \epsilon=\sqrt{N/a}.
$$
本节所有常数可以依赖训练行和初值。由 (I)，至少一侧 Gram 矩阵有一致正下界。又 $\operatorname{tr}_B D\ge1/2$，故
$$
\|R\|_F\ge c_0>0,\qquad
\delta\le C(\|R\|_F+\sqrt N)/\sqrt a=C\epsilon(1+v). \tag{7}
$$
第二式分别写出 $UD,VD^\top$ 中属于 A、B 的求和项。$U,V$ 限制在 A 上的最小奇异值由 (6) 至少为 $c\sqrt a$，B 项因 $D$ 有界而不超过 $C\sqrt N$。

沿真实流求导，保留 $O(ae^{-c a})$ 的速度误差。由 (6) 和 $\operatorname{tr}_A D\ge0$，
$$
\begin{aligned}
E'&=\|R\|_F^2+\gamma\langle D,L P_A+P_A K\rangle+O(ae^{-c a})\\
&\ge \|R\|_F^2-CN\delta-O(ae^{-c a}),\\
N'&=4\langle G_{BB},M_{BB}\rangle
+2\langle G_{AB},M_{AB}\rangle+2\langle G_{BA},M_{BA}\rangle+O(ae^{-c a})\\
&=4E+O(1+N\delta).
\end{aligned}\tag{8}
$$
末式用 (4)–(5) 和熵界。因而 $g,x$ 有界，$x=2g+O(\delta+1/N)$。又 $W_B'$ 是 $R$ 在 B 列上的限制加上指数小误差，所以 $|x|\le v+O(ae^{-c a})$。由此
$$
g'=E'/N-2gx\ \ge\ -C(\epsilon+1/N). \tag{9}
$$
确切地，右侧下界来自 $v^2-x^2-C\epsilon(1+v)-C/N-O(ae^{-c a})$。当 $v$ 有界时用 $|x|\le v+O(ae^{-c a})$，当 $v$ 大于 $2\sup|x|+2$ 时用 $v^2$ 吸收负项。

在 $N\le a^{1/4}$ 的所有充分晚时刻，(7)–(8) 给出
$$
E'\ge \tfrac12\|R\|_F^2-C(N^2/a+N^{3/2}/\sqrt a)-O(ae^{-c a})
\ge c_0^2/4 . \tag{10}
$$
若最终始终在此区域，$E\to\infty$。否则，证明最终 $N\ge a^{1/8}$。若有任意晚的时刻从 $N>a^{1/4}$ 下落到 $N<a^{1/8}$，仅靠这次下落的两个端点无法比较两次速度。改取一次更早的向上穿过 $a^{1/4}$ 的时刻和随后第一次向下触及 $a^{1/8}$ 的时刻。若两区域都反复出现，就可使这段区间任意晚。

因 $G'=LM+MK+O(ae^{-c a})$，由 (4)、(6) 有 $a'/a\to2\gamma$。两端分别有 $x\ge (a'/a)/8$、$x\le (a'/a)/16$，所以 $g$ 必下降一个固定正量。为使用 (9)，取区间内 $g$ 从略低于 $\gamma/8$ 首次降至略高于 $\gamma/16$ 的一段，中间始终介于这两个数之间。该段 $(\log(N/a))'=2x-a'/a\le-\gamma$ 在充分晚时成立，故 $\epsilon$ 的积分至多为起点的 $2\epsilon/\gamma=o(1)$。又 $N\ge a^{1/8}$，$1/N$ 的尾积分趋零，与 (9) 矛盾。这里用 $x=2g+o(1)$ 在此段一致成立。

在最终 $N\ge a^{1/8}$ 的情形下，还必有 $\liminf g\ge0$。若 $g\le-\delta_0<0$ 最终成立，则 $x$ 最终为负且远离零，与 $N\to\infty$ 矛盾。若 $g$ 任意晚仍低于某个 $-2\delta_0$，取从 $-\delta_0$ 降至 $-2\delta_0$ 的区间。此段仍有 $(\log(N/a))'\le-\gamma$，用同一积分界再次与 (9) 矛盾。综上，两种情形都给出
$$
N\longrightarrow\infty,\qquad \liminf E/N\ge0 . \tag{11}
$$

## 4　沿对偶证书时刻进入内部

沿 (3) 的时刻，$\langle G,M\rangle\ge(a+b)/2-o(N)$，这里用 $a>0$、$\operatorname{tr}_A M\ge1/2$、$|b|+\|Y\|_F=O(N)$。结合 (1)、(5) 和熵界即得
$$
\|Y\|_F=o(N),\qquad E=b/2+o(N).
$$
由 (6)，$N=1+2n|b|+o(N)$，故 $|b|/N\to1/(2n)$。式 (11) 排除负号，从而该列上 $b\to+\infty$。现在 $\operatorname{tr}_B M\ge1/2$ 的贡献也可按正号保留，得到
$$
\frac{a+b}2-o(1)\|Y\|_F
\le\langle G,M\rangle\le
\frac{a+b}2-\eta\|Y\|_F+C .
$$
所以这列上 $Y$ 有界。

最后由 (6) 知 $L,K=aP_A+bP_B+O(1)$，$S=n(a+b)+O(1)$。由 (1) 和所有行两组的迹下界，$m=(a+b)/2+O(1)$。令 $f$ 为[分组损失说明](tame.md) §5 中的平滑间隔，则 $f=m+O(1)$。在[定理 F 式 (2)](face.md)中取 $g_0=1/d-f/S=O(1/S)$，$\beta=\sqrt{2dg_0}$。充分晚时右端至多 $C S^{-1/2}$，左端至少 $\sqrt{(b-O(1))/S}$。所以该列有某时刻进入定理 F 的内部区域。与端点反设矛盾，证明 (2)。

这个证明仅用对偶聚点的一列时刻。与[先消去主方向再估计秩](endpoint.md)的路线不同，它没有求出假设端点存在时的下一阶指数。对真实单比特测试，只须内部极限的正分差便能确定最终符号。
