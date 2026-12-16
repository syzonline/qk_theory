# Q101　无界法向距离下的对偶收敛与临界高度

**结论。** 采用[增长率定理](dual-rate.md)或[插值定理](interpolation.md)的假设和所选移动图。若出现[球内情形 A](sphere.md)，则整个归一化乘积梯度 $M\to M_*$，也包括对偶证书的零奇异方向。相同证明适用于情形 B 中实际 $(b,\rho)\to\mathfrak p$ 的情形。以下引理以坐标描述，便于辨认它还适用于哪些区域。法向距离有界时见[有界法向证明](bounded-dual.md)。

## 1　慢时间和能量

沿用[球内和球面估计](sphere.md)的 $W=P(q)+a D(q,y)$。在 A 中，$q$ 是球心基点，$a=h(q)$，实际 $y$ 与闭球边界保持固定正距离。在 B 的真球面上，$q=(b,\rho)$，$a=\rho$，只对 $y$ 取球面切向导数。先假设整条尾段位于所述坐标内，$q$ 趋于相应超滤且
$$
a\to\infty,\quad \log a=o(s),\qquad
\tau=\int_{s_0}^s a^{-2}\,ds\to\infty . \tag{1}
$$
在 A 中，前两项见[增长率证明 §2](dual-rate.md)。若积分有限，则该文引用的球内长度估计迫使 $y$ 收敛，与选图引理排除的 (a) 矛盾。在 B 中若 $(b,\rho)\to\mathfrak p$，则同一论证用选图引理排除的 (b) 给出 (1)。

由[球面估计 §3.1](sphere.md)，分隔高度只向上穿过，故尾段只在一组内。固定该组代表高度 $c(q)$ 和向量场 $L$。令
$$
\begin{gathered}
F=-\log\sum_i\omega_i e^{-m_i(W)},\quad
g=F-c(q),\quad z=\|\nabla_y F\|=a^2d_y,\\
S_\xi=\sum_\xi|D\xi[L]|,\qquad V=\sum_\xi |D\xi[q']|.
\end{gathered}
$$
撇号对 $s$ 求导。列表含该文式 (13)、(16)、(18) 的函数，可以增加任意有限个有界半代数基点函数。

**对每个这样的列表有 $a^2 S_\xi\to0$。** 事实上，该文式 (14) 给 $\int^s (d_y+S_\xi)\,ds\le C(1+\tau)$。式 (13) 给一个有界量，其导数至少 $S_\xi/2-\epsilon(d_y+a^{-2})$，后者对任意固定 $\epsilon>0$ 在充分晚时成立。使用第一次积分所得的固定 $C$，再令 $\epsilon\downarrow0$，得 $\int^s S_\xi\,ds=o(\tau)$。$a^2S_\xi$ 沿基点有广义极限，故只能趋零。于是由该文式 (12)–(13) 及组内宽度界，
$$
a^2 V=o(1)(1+z),\qquad |g|\le C(1+z),\qquad
\int^{\tau} z\,d\tau=O(1+\tau). \tag{2}
$$

下面需要比原式 (8) 更精细的一项。由 $W'=\nabla F+E,\ E=o(1/a)$，竖直方程
$$
g_{yy}y'=\nabla_y F-g_{yq}q'+(D_y W)^\top E
$$
中的三个度量界分别为 $a^{-2}g_{yy}=I+o(1)$，$\|g_{yq}q'\|\le Ca^2 V$，$\|D_yW\|\le Ca$。这里 $g_{yy},g_{yq}$ 为坐标度量的分块。故
$$
\left\|\frac{dy}{d\tau}-\nabla_y F\right\|=o(1)(1+z).
$$
在 $|g|\le K$ 的任一固定高度范围内，对该文的辅助能量减去 $c$ 用式 (4)，增补相应列表后得 $|D_q g[q']|\le C_K(1+z)V$。因此
$$
|g|\le K\quad\Longrightarrow\quad \frac{dg}{d\tau}\ge z^2/2-o(1). \tag{3}
$$

## 2　竖直速度趋零时的高度

这里竖直 Hessian 可以很大。我们将用切向微分关系代替[有界情形](bounded-dual.md)中的一致半凹性。

### 2.1　半代数紧集的极限保留微分关系

设非空紧集 $K(q)$ 在一个固定紧球中，族为半代数，$q$ 逐渐满足某个固定的半代数型，即每个半代数条件最终真假固定。则 $K(q)$ 有一个半代数的 Hausdorff 极限 $K_\infty$。事实上到每个固定点的距离有极限，距离函数的 1-Lipschitz 性给出在紧球上一致收敛，极限的零集即所求。该零集由“对每个 $\epsilon>0$，距离最终小于 $\epsilon$”定义。按[有界情形 §1](bounded-dual.md)的有限维系数投影论证，这个条件为半代数。

若一个光滑一阶微分形式 $\alpha$ 在每个 $K(q)$ 内的光滑曲线切向上为零，则在 $K_\infty$ 内的每条光滑半代数弧上也为零。证明时，固定一条闭区间上的弧 $\gamma$。逐点在 $K(q)$ 上取最近点，按半代数选择得 $\gamma_q$，且 $\gamma_q\to\gamma$ 一致。按参数作半代数分解，$\gamma_q$ 分段 $C^1$、各坐标分段单调，段数一致有界，故总变差一致有界，所有跳跃的长度之和趋零。在各段上积分 $\alpha(\gamma_q)\cdot d\gamma_q$ 得零。将系数换成 $\alpha(\gamma)$ 只多出趋零的误差。再分部积分，端点误差由一致收敛和跳跃长度之和控制，得到 $\int\alpha(\gamma)\cdot d\gamma=0$。对子区间同样成立，即得逐点切向结论。这里用到[半代数选择与有限分解](https://arxiv.org/pdf/2612.21513#page=5)。

### 2.2　把实际梯度嵌入上述紧集

令
$$
r_i=m_i(P(q)+aD(q,y))-c(q),\qquad t_i=\frac{r_i}{\sqrt{1+r_i^2}}.
$$
取以下半代数纤维，变量为 $(y,t,v,Z)$
$$
t_i=t_i(q,y),\quad |v_i|\le B,\qquad
Z=\sum_i v_i\nabla_y t_i,\quad\|Z\|\le B .
$$
$y$ 取整个固定闭球或单位球面。集合紧且非空。在固定 $q$ 的纤维曲线上恒有
$$
\sum_i v_i\,dt_i-\langle Z,dy\rangle=0 . \tag{4}
$$
取 $z\to0$ 的实际时刻列，设 $p_i=\omega_i e^{F-m_i}$。令 $v_i=p_i(1+r_i^2)^{3/2}$，则 $Z=\nabla_y F$，包括真球面上投影后的梯度。由 (2)，$g$ 在这些时刻有界，所以全部 $r_i$ 有下界，$r_i\to+\infty$ 的项有 $v_i\to0$。故可取一个固定充分大的 $B$ 包含所有 $z\le1$ 的实际点。

取极限点，令 $I$ 为 $|t_i|<1$ 的指标。$I$ 非空，其他 $t_i=1$。在这一部分上考虑光滑函数
$$
\mathfrak h_I(t)=-\log\sum_{i\in I}\omega_i
\exp\!\left(-\frac{t_i}{\sqrt{1-t_i^2}}\right) .
$$
它的值正是 $g$ 的子列极限，且微分为 $\sum_{i\in I}v_i\,dt_i$。将 $K_\infty$ 按 $I$ 的取值和 $Z=0$ 的条件分成光滑半代数流形。由 §2.1，式 (4) 在其上保持，故上述 $Z=0$ 极限点是所在流形上 $\mathfrak h_I$ 的临界点。这里每个切向都可由流形内的局部半代数光滑弧实现。由[Sard 定理](https://math.mit.edu/~shaoyunb/18.952/Week_6.pdf#page=4)，所有这些临界值合计为零测集。

于是沿 $z\to0$ 的 $g$ 聚点构成一个不含区间的紧集，允许该集为空。由 (2) 的积分界，$\limsup g>-\infty$，且存在任意晚的时刻使 $|g|$ 有统一上界。若 $g$ 没有有限极限，则在其上下极限之间有一个与该紧集不交的非退化紧区间。充分晚时在这一区间必有 $z\ge c>0$，由 (3) 无法向下通过，矛盾。因此 $g$ 有有限极限。

## 3　相邻时刻的权重

### 3.1　一个单位时长内的位移

回到原时钟。由 (1)、(3) 及 $g$ 收敛，对 $I_s=[s,s+1]$ 有
$$
\int_{I_s}(z/a)^2\,dt=o(1).
$$
由[球面估计式 (16)](sphere.md)，$|(\log a)'|\le C a V$，再用 (2)，得到
$$
\sup_{t\in I_s}|a(t)/a(s)-1|\to0,\qquad
\int_{I_s}a(\|y'\|+V)\,dt=o(1). \tag{5}
$$
因此可选 $t_s\in I_s$ 使 $z(t_s)/a(t_s)\to0$。此时 $a\eta=a(d_y+S_\xi+a^{-2})\to0$。由[增长率证明 §3.2–3.3](dual-rate.md)，$M(t_s)\to M_*$。确切地，图上的高阶与低阶判别沿整条尾段固定，高阶对数导数在这些时刻仍有同一极限。式 (9) 的分块消去于是对任意子列聚点给出相同的正部，反交换关系恢复整个矩阵。取真球面时，径向分量为 $a'+o(1)$，由 $|a'|/a\to0$ 可用速率引理。这里没有把球面切向梯度当作全部法向梯度。

### 3.2　把相对分差带到同一基点

对 §2 的紧化向量 $t(q,y)=(t_i)$ 以及所有 $\|\lambda\|\le1$，用[球面估计式 (4)](sphere.md)作用于 $\lambda^\top t(q,y)$。将 $\lambda$ 看成附加有界变量，对它的导数有界。由齐次性，增加有限个控制函数后，对所有 $\lambda$ 有
$$
|\lambda^\top D_qt[q']|
\le C V\big(\|\lambda\|+\|(D_y t)^\top\lambda\|\big). \tag{6}
$$
沿 $I_s$ 取 $w(s)=y(s)$，在当前 $(q,w)$ 处令 $w'$ 为使
$$
\|v\|^2+\|D_qt[q']+D_y t[v]\|^2
$$
最小的切向量 $v$。球内取整个向量空间，球面取切空间。由 (6)，最小值至多为 $C'V^2$。事实上令 $B=D_y t,\ x=D_q t[q']$，该最小值为 $x^\top(I+BB^\top)^{-1}x$，在 (6) 取 $\lambda=(I+BB^\top)^{-1}x$ 即得。选出的向量场连续，对 $w$ 局部 Lipschitz，且 $\|w'\|\le C V$。球内实际点离边界有固定余量，球面紧，故 (5) 保证辅助轨迹可解至 $t_s$。于是
$$
a(t_s)\|w(t_s)-y(t_s)\|=o(1),\qquad
\|t(q(t_s),w(t_s))-t(q(s),y(s))\|=o(1). \tag{7}
$$
增补列表后的 (2) 仍成立，所以可预先采用包含 (6) 的同一列表。

在终点 $t_s$，用 $\widetilde W$ 表示坐标 $(q,w)$ 的因子，$W$ 为实际因子。因 $g$ 趋于有限极限，每个实际相对分差有下界，至少有一个有上界。将 (7) 的第二式还原为指数和时，$t_i\to1$ 的项连续延拓为零。因此
$$
F(\widetilde W)-F(W)\to0,\qquad
\|p(\widetilde W)-p(W(s))\|\to0 ,
$$
前式使用两个终点共享同一 $c(q)$，且起点与实际终点的 $g$ 之差趋零。

### 3.3　用实际速度控制终点的权重差

由 (7) 有 $\|\widetilde W-W\|=o(1)$。还需证明
$$
\langle\nabla F(W),\widetilde W-W\rangle=o(1). \tag{8}
$$
记 $\delta=w-y$，以下均在 $t_s$ 处计算。球内由 $D=Ny-\tau_0 X$，其中 $\tau_0$ 是[球内参数化式 (5)](sphere.md)的标量。这里 $\nabla_y\tau_0,\nabla_y^2\tau_0$ 有界。故
$$
\widetilde W-W=D_y W[\delta]+a\,O(\|\delta\|^2)X .
$$
第一项与梯度的内积至多 $z\|\delta\|=o(1)$。第二项用 $\langle\nabla F,X\rangle=O(a)$。这是因为 $X=DP(DP^\top DP)^{-1}\nabla a$，所以 $\langle DP[q'],X\rangle=a'$。余下的 $a'D+a D'$ 与误差项范数至多 $C a^2\eta+o(1)=o(a)$，$X$ 有界。真球面上改用 $\delta$ 的切向投影，剩余向量为 $-a\|\delta\|^2 Ny/2$，且 $\langle\nabla F,Ny\rangle=a'+o(1)$，同样得到 (8)。

最后利用相对熵的恒等式
$$
\sum_i p_i(W)\log\frac{p_i(W)}{p_i(\widetilde W)}
=\sum_i p_i(W)\big(m_i(\widetilde W)-m_i(W)\big)-F(\widetilde W)+F(W).
$$
右端第一项由二次式、(8) 和 $\|\widetilde W-W\|^2=o(1)$ 知为 $o(1)$。故两端点的权重差趋零。例如由 Jensen 不等式，左端至少为 $-2\log\sum_i\sqrt{p_i(W)p_i(\widetilde W)}$。结合前节与 $M(t_s)\to M_*$，得到 $M(s)\to M_*$。固定步长插值和真实分组权重的传递同[逐时证明 §4](pointwise.md)。
