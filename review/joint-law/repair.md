# 极少量可见比较何时修复持续误选

[联合分布总览](README.md) · [四掩码程序](../../QK-Joint-Law-Checks/matching_check.py) · [时间表](../../QK-Joint-Law-Checks/matching.csv) · [双因子对照](../checks-indep/out/joint_flow.txt)

**X249、X250。** 固定下述初值，按 $\varepsilon$ 混入构造 C，其余取 D₀。零混合时正时间恒错 256 项。任意 $0<\varepsilon\le1$，这 256 项同时且只变号一次，之后永久全对。令 $L=\log(1/\varepsilon)$，平均 logistic 损失的物理时间满足

$$
\boxed{\quad t_c\sim \frac67\left(\frac32\right)^{11/3}
              \frac{\varepsilon^{-11/3}}{\log(1/\varepsilon)}\quad}
\qquad(\varepsilon\downarrow0).
$$

这是对包内数值目标的解析推导。$t_c$ 是严格全对区间的左端点，在端点本身有平局。先令时间趋于无穷再令权重趋零，误选数为 0。交换次序得到 256。固定正权重的极限定理没有给出关于权重的一致时间界。

## 1　两种匹配和同一初值

令 $\chi_{i_1\cdots i_k}=\prod_\ell s_{i_\ell}$。给定一对符号 $p,q$，翻转 $(i,i+4)$，其中 $i=1+2\mathbf1_{p=-1}+\mathbf1_{q=-1}$。C 用 $\chi_{12345},\chi_{45678}$，D₀ 用 $\chi_{1256},\chi_{3478}$。两者恰在 192 个查询上选不同边。每个掩码下，各非空符号乘积的均值仅在它是两个定义字符之一或两者乘积时可能非零。这由字符正交性直接得到。故 C 到四阶、D₀ 到三阶均为零。对同一查询混合两种损失，等价于给两组比较分别赋权 $\varepsilon,1-\varepsilon$。

记 $X$ 为对称矩阵，$X_{16}=X_{61}=1,\ X_{25}=X_{52}=-1$，其余为零。这一节用 $X_i$ 表示训练行。令 $P=X^2$，$Z=\operatorname{diag}(1,1,0,0,-1,-1,0,0)$。有 $Z^2=P$，$XZ=-ZX$，故
$H=I+rX-q_0 Z$，$r=3/4,\ q_0=1/2$ 正定。取[正交初值](README.md)。两种分布均满足 $\mathbb E X_i=I/8$，所以直接流从零打分出发在正时间全对。D₀ 中 $X,Z$ 对所有训练行都不可见，C 中则有 $\mathbb E\langle X,X_i\rangle^2=1/4$，$Z$ 仍不可见。

## 2　降维与变号条件

写 $h(x)=1/(1+e^x)$。由[分组枚举](../../QK-Joint-Law-Checks/matching_check.py)，在打分为 $mP+zX-q_0\sinh(A)Z+g(I-P)$ 时，负梯度为 $aP+bX+c(I-P)$，其中

$$
\begin{aligned}
D&=\varepsilon(h_-+h_+)+(4-2\varepsilon)h_0,\qquad
h_\pm=h(m\pm z),\quad h_0=h(m),\\
a&=D/32,\qquad b=\varepsilon(h_+-h_-)/32,\qquad c=h(g)/8 .
\end{aligned}
$$

各时刻梯度对称且相互交换。定义 $A=2\int_0^t a$，$y=-2\int_0^t b$，对应包内 $A,-B$。对 $U+V,U-V$ 分别右乘正负梯度的指数得到

$$
m\pm z=(1\pm r)\sinh(A\mp y),\qquad
g=\sinh(2\int_0^t c),\qquad
\frac{dy}{dA}=\frac{\varepsilon(h_--h_+)}{D},\qquad
\frac{dt}{dA}=\frac{16}{D}.
\tag{1}
$$

其中 $Z$ 把 $X$ 的正负特征空间互换，两个指数相乘时 $y$ 抵消，故 $Z$ 的系数确为 $-q_0\sinh A$。这也证明了上述打分形式的闭合。

$A$ 严格增至无穷，若有界，$|dy/dA|\le1$ 使 $m,z$ 有界，$D$ 有正下界，矛盾。$A>0$ 时 $z>0$，因为在 $z=0$ 处 $dy/dA=0$ 且 $\partial_A z>0$。因此 $0\le y<\operatorname{artanh}(r\tanh A)$。当 $\varepsilon>0$，$y$ 递增至 $\operatorname{artanh}r$。否则 $z$ 随 $\sinh A$ 以正比例增长，$h_-$ 支配式 (1)，$dy/dA\to1$，与有界性矛盾。

令 $S=\sinh A$。只有第 1、2 列会出错，每列一半符号取到最坏值，两倍分差为 $m-z-q_0 S$。第 5、6 列的最坏值为 $m-z+q_0S>0$，其余四列只读 $g>0$。

第 1、2 列的另一半符号始终满足 $m+z>q_0S$。当 $S\ge1$，用 $y\le\operatorname{artanh}(r\tanh A)$ 得
$(m+z)/S\ge(1-r^2)/\sqrt{1-r^2\tanh^2 A}\ge(7/16)\sqrt{32/23}>1/2$。
当 $0<S\le1$，式 (1) 给出 $dy/dA\le\tanh z\le z\le rS$，所以 $y\le r(\cosh A-1)$。由凸性 $\sinh(A-y)/S\ge1-y\coth A\ge1-r\sqrt2/2$，乘上 $1+r$ 仍大于 $1/2$。故只需判断最坏符号，变号恰在

$$
y=y_*(A)=\operatorname{arsinh}(2S)-A.
$$

$y_*$ 从 0 严格递增至 $\log2<\operatorname{artanh}r$，其斜率严格递减。起点 $y'=0<y_*'=1$。若 $\varepsilon=0$ 则 $y=0$，故始终错误。

**唯一性。** 沿界线 $m-z=S/2$，且

$$
(m+z)/S=\frac{7}{2}\,
  \frac{S^2}{\sqrt{(1+S^2)(1+4S^2)}+1+2S^2}.
$$

右端严格增加，趋于 $7/8$。在可到达的 $z\ge0$ 部分，$z$ 严格增加。对 $v,w\ge0$，$h(v+w)/h(v)$ 随 $w$ 严格减、随 $v$ 不增，故 $h_+/h_-,h_0/h_-$ 沿界线下降。式 (1) 除以 $h_-$ 可知界线上的 $y'$ 严格增加。于是 $y'-y_*'$ 沿界线至多由负转正一次。首次从下方接触时若斜率相同，该差沿界线的导数为正，会使 $y-y_*$ 在零处取严格局部最小，矛盾。因此相交一次且不再重入。

## 3　小混合权重的精确时间尺度

下标 $c$ 记唯一的正时间交点。固定有限 $A$ 时，$y$ 随 $\varepsilon\downarrow0$ 趋零，故 $S_c\to\infty$。由界线公式展开得

$$
y_c=\log2+O(S_c^{-2}),\quad
z_c=\tfrac3{16}S_c+O(S_c^{-1}),\quad
m_c=\tfrac{11}{16}S_c+O(S_c^{-1}).
\tag{2}
$$

要算出时间首项，还要确定 $z_c-L$ 的常数。记
$a_0(y)=\cosh y-r\sinh y$，$d_0(y)=r\cosh y-\sinh y$，
$w=z-L$，$f(w)=e^w/(4+e^w)$。在交点前 $0\le y\le\log2$，两函数均有统一正下界，$a_0-d_0\ge1/4$。由双曲公式
$m=Sa_0+O(1/S),\ z=Sd_0+O(1/S)$。因为 $m-z\ge S/4$，将式 (1) 的分子、分母乘 $e^m$，在大 $S$ 上一致得到

$$
\frac{dy}{dA}=f(w)+O(\varepsilon+e^{-S/4}),\qquad
\frac{dw}{dS}=d_0-a_0 f(w)+O(S^{-2}+\varepsilon+e^{-S/4}).
\tag{3}
$$

**为何可以用移动零点。** 后一主项对 $w$ 严格递减，唯一零点为
$w_*(y)=\log[4d_0/(a_0-d_0)]$。取足够大的固定 $M$，在 $w\le-M$ 时 $dw/dS$ 有正下界，在 $w\ge M$ 时有负上界。以下估计均限于交点之前。

1. 初始 $w$ 约为 $-L$。在到达 $-M$ 之前 $dy/dA\le C e^w$，由式 (1) 直接可得。固定大 $S_0$ 之前 $y=O(\varepsilon)$。其后积分 $dy/dS\le C e^w/S$，用 $dw/dS$ 的正下界可得 $y\le O(\varepsilon)+C'e^{-M}/S_0$。取 $M$ 足够大，这个值小于 $(\log2)/4$，因此在交点前一定进入 $[-M,M]$，且不会再离开。
2. 进入时 $S$ 至少为常数倍的 $L$，因为 $z\le rS$。从进入到交点还需增加固定正量的 $y$，而 $dy/dS\le1/S$，故所剩 $S$ 区间长度至少为常数倍的 $L$。又由 (2) 和 $|w_c|\le M$ 知 $S_c=O(L)$。
3. 在该紧带内 $a_0 f'(w)$ 有正下界，$dw_*/dS=O(1/S)$。从 (3) 减去零点的导数，对 $|w-w_*|$ 得到导数上界 $-c|w-w_*|+O(1/L)$，其中 $c>0$。积分后在交点及其前任意固定长度的 $S$ 区间内，$w-w_*=O(1/L)$。

代入 $y_c\to\log2$，$a_0\to11/16$，$d_0\to3/16$，得到

$$
z_c-L\to\log(3/2),\quad
S_c/L\to16/3,\quad
m_c-\tfrac{11}3L\to\tfrac{11}3\log(3/2).
$$

最后由 $dt/dS=16e^m/(\sqrt{1+S^2}\,e^mD)$ 积分。在 $S_c-S$ 有界的区间，$e^mD\to11/2$，$dm/dS=a_0-d_0\,dy/dA+O(S^{-2})\to7/11$。在其余大 $S$ 区间，$dm/dS$ 和 $e^mD$ 都有统一正下界。把积分除以 $e^{m_c}/S_c$，前半段因指数衰减趋零，后半段令 $u=S_c-S$，被 $Ce^{-cu}$ 控制。由支配收敛

$$
t_c S_c e^{-m_c}\to\frac{16}{11/2}\int_0^\infty e^{-7u/11}\,du
=\frac{32}7 .
$$

结合 (2) 即得开头公式。[原表](../../QK-Joint-Law-Checks/matching.csv)在 $L=1000$ 给出缩放时间 3.81345，极限常数约为 3.79072。该表与渐近式的差包含有限 $L$ 修正。

## 4　E 的 512 项何时消失（X247）

沿用[四环记号](README.md)，写 $B=D/\sqrt2$，$B^2=I$，$H=I+rB$，$r=3\sqrt2/5$。由两层训练行的梯度闭合，$G=mI+zB$ 时有
$F=(h_++h_-)I/16+(h_+-h_-)B/(16\sqrt2)$，此处 $h_\pm=h(m\pm z/\sqrt2)$。仍用两倍标量系数积分 $A$ 和两倍负的 $B$ 系数积分 $y$。则
$m\pm z=(1\pm r)\sinh(A\mp y)$，
$dy/dA=(h_--h_+)/[\sqrt2(h_-+h_+)]$。同样有 $z>0$ 且 $y\uparrow\operatorname{artanh}r$，若极限更低则导数趋于 $1/\sqrt2$。

每列最坏两倍分差为 $m-\sqrt2z$。设 $\beta=1/\sqrt2$，其变号线为
$y_*=\operatorname{artanh}[(r-\beta)\tanh A/(1-r\beta)]$。
括号内 $\tanh A$ 的系数在 $(0,r)$，所以界线斜率严格递减且极限高度低于 $y$ 的极限。沿界线 $z=\beta m$，$m$ 严格增长，因为 $m-z=(1-r)\sinh(A+y_*)$ 增长。于是 $h_+/h_-$ 严格下降，界线上的 $dy/dA$ 严格增加。由第 2 节的相交论证，512 项同时且只纠正一次。双因子数值积分给出 $\log t_c\simeq3.03320$。F 中负梯度恒沿 $I$，对应 $y=0$，持续误选。
