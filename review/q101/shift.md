# Q101　时间平移与球面梯度估计的边界

**即使联合流收敛到唯一的全局核范数解，消去主阶的时间平移差仍可指数增长，归一化乘积梯度的变化也可以远慢于球面梯度的衰减。** 下面给出同一条真实 logistic 轨迹上的两个结论。它使用有限个秩一测量，初始乘积为零，两侧及拼接矩阵均满足共同的各向同性 Gram 条件。反例针对两种证明所需的估计。[定理 G](tame.md)通过移动坐标绕开了这两种估计。

## 1　平移恒等式

沿用[定理 A](flow.md) 的 $W=[U\ V]$、$G=U^\top V$、$S=\|W\|_F^2/2$、$m_i(W)=\langle G,X_i\rangle$ 和 $J$。在 $ds/dt=\sum_i w_i$ 下记
$$
w_i=(1+e^{m_i})^{-1},\quad \pi_i=w_i/\sum_j w_j,\quad
M=\sum_i\pi_i X_i,\quad B=J(M),\qquad W'=WB .
$$
固定平移量 $u>0$，下标 $+$ 表示在 $s+u$ 取值。对常数 $c>0$ 令 $R=cW_+-W$。记熵 $H(\pi)=-\sum\pi_i\log\pi_i$、相对熵 $D(q\|\pi)=\sum q_i\log(q_i/\pi_i)$，以及 $\ell_i=\log(1+e^{-m_i})$。则
$$
\begin{aligned}
\left(\tfrac12\|R\|_F^2\right)'
={}&\left\langle R,R\,\tfrac{B+B_+}{2}\right\rangle
 -D(\pi_+\|\pi)-c^2D(\pi\|\pi_+)\\
&+(1-c^2)(H(\pi)-H(\pi_+))
 +\langle\pi_+-\pi,\ell-c^2\ell_+\rangle .
\end{aligned} \tag{1}
$$
事实上 $R'=R(B+B_+)/2+(cW_++W)(B_+-B)/2$。因 $B_+-B$ 对称，第二项与 $R$ 的内积为 $\langle\pi_+-\pi,c^2m(W_+)-m(W)\rangle$，这里 $m(W)$ 表示全部分差组成的向量。代入 $m_i=-\log\pi_i-\log\sum_jw_j-\ell_i$ 即得 (1)。

熵差积分只留下两端长度 $u$ 的区间。对定理 A 的低损失轨迹，$\min_i m_i$ 按 $e^{2\gamma s+o(s)}$ 增长，$\gamma>0$，故末项绝对可积。要借 (1) 对相对熵积分给出一致上界，还须控制第一项和左端距离的增长。

## 2　三维可解轨迹

任选 $0<\mu<1$、$a>0$，令 $W_0=\sqrt a I_6$。取八条等权测量
$$
v_{b,\epsilon,\eta}=(1,\epsilon\sqrt\mu,\eta\sqrt b)^\top,\qquad
X_{b,\epsilon,\eta}=v_{b,\epsilon,\eta}v_{b,\epsilon,\eta}^\top,\quad
b\in\{0,1\},\quad \epsilon,\eta\in\{-1,1\}.
$$
$b=0$ 时保留重数。单位间隔的唯一最小核范数解为 $G_*=e_1e_1^\top$。它可行，而 $b=0$ 组的平均测量 $\operatorname{diag}(1,\mu,0)$ 算子范数为 1，给出相同下界。最高奇异值单重，等号迫使单位核范数可行矩阵的每个非零奇异分量都沿 $e_1e_1^\top$。

按坐标将 $U,V$ 对应的列配对，同时重排行。解由三个对角块组成，
$$
\sqrt a\,T(s),\quad\sqrt a\,T(\mu s),\quad\sqrt a\,T(\tau),\qquad
T(x)=\begin{pmatrix}\cosh x&\sinh x\\\sinh x&\cosh x\end{pmatrix}.
$$
事实上此时 $G=a\operatorname{diag}(\sinh 2s,\sinh 2\mu s,\sinh 2\tau)$。两组分差分别为 $m$ 和 $m+z$，其中
$$
m=a(\sinh 2s+\mu\sinh 2\mu s),\qquad z=a\sinh 2\tau .
$$
组内权重相等，符号平均消去非对角项，故 $M=\operatorname{diag}(1,\mu,\rho)$，其中 $\rho$ 为 $b=1$ 组总权重。代回方程，取
$$
\tau(0)=0,\quad \tau'=\rho=\frac{1+e^{-m}}{1+e^z+2e^{-m}},\qquad
z'=2\sqrt{a^2+z^2}\,\rho . \tag{2}
$$
这就验证了原方程的解。若 $z$ 有界，则 $\rho$ 有正下界，与 (2) 矛盾。故 $z\to\infty$，$\rho\sim e^{-z}$，积分 $ds/dz\sim e^z/(2z)$ 得
$$
s\sim\frac{e^z}{2z},\qquad z\sim\log s,\qquad
\rho\sim\frac{1}{2s\log s},\qquad \rho'\sim-\frac{1}{2s^2\log s}. \tag{3}
$$
最后一步直接对 (2) 中 $\rho$ 的公式取对数导数，含 $m'e^{-m}$ 的项可忽略，余下为 $-(1+o(1))z'\sim-1/s$。于是 $G/m\to G_*$，极限归一化间隔 $\gamma=1$。

## 3　最优方向与平移差

$T(x)$ 在固定正交基中的特征值是 $e^{x},e^{-x}$。取 $c=e^{-u}$ 消掉第一块的增长项，记 $A_u=1-e^{-(1-\mu)u}>0$。由第二块的增长项及第三块的平方范数 $2\sqrt{a^2+z^2}=O(\log s)$ 得
$$
\|R\|_F^2\sim a A_u^2 e^{2\mu s},\qquad
\left\langle R,R\,\tfrac{B+B_+}{2}\right\rangle
\sim a\mu A_u^2e^{2\mu s}. \tag{4}
$$
换成随时刻优化的标量也不能使距离有界。仅前两块增长项的平方和对 $c$ 的最小值就达到
$$
a\min_c\big[e^{2s}(ce^u-1)^2+e^{2\mu s}(ce^{\mu u}-1)^2\big]
=\frac{a e^{2s+2\mu s}(e^u-e^{\mu u})^2}
{e^{2s+2u}+e^{2\mu s+2\mu u}}
\sim a A_u^2 e^{2\mu s}.
$$
此处只比较距离，(1) 本身使用固定 $c$。若改用最优解的最小代价因子作比较，$U^\top V=G_*$、$S=1$ 迫使 $U=V=q e_1^\top$、$\|q\|=1$，由第一列内积的 Cauchy 等号可见。任意放大、旋转这些因子仍无法消去第二块，最小平方距离也渐近于 $a e^{2\mu s}$。

与 (4) 同时成立的是
$$
D(\pi_+\|\pi)\sim D(\pi\|\pi_+)\sim \frac{u^2}{4s^3\log s}.
$$
两组内各自均匀，故只需比较参数 $\rho_+,\rho$ 的 Bernoulli 分布。由 (3)，$\rho_+-\rho\sim-u/(2s^2\log s)=o(\rho)$，两个相对熵均渐近于 $(\rho_+-\rho)^2/(2\rho(1-\rho))$。因此本例中相对熵可积，但 (1) 的第一项与距离导数分别都有指数增长。单独把其中之一当成有界误差会丢掉关键抵消。

## 4　平方根权重与球面梯度

令 $Y=W/\|W\|_F$、$p_i=\sqrt{\pi_i}$，在两个单位球面的乘积上考虑多项式
$$
h(Y,p)=\sum_i p_i^2\big(m_i(Y)-\gamma S(Y)\big).
$$
写 $r=\langle Y,YB\rangle$。球面梯度满足
$$
\operatorname{grad}_Yh=YB-rY=Y',\qquad
(\operatorname{grad}_p h)_i=2p_i\big(m_i(Y)-\sum_j\pi_jm_j(Y)\big).
$$
在以上轨迹上，$h=(r-1)/2$。逐块使用 $B$ 的特征值 $\pm1,\pm\mu,\pm\rho$ 及对应的平方权重 $a e^{\pm2s},a e^{\pm2\mu s},a e^{\pm2\tau}$ 除以 $\|W\|_F^2$，得到
$$
\begin{aligned}
|h|&\sim\tfrac{1-\mu}{2}e^{-2(1-\mu)s},&
\|\operatorname{grad}_Yh\|_F&\sim(1-\mu)e^{-(1-\mu)s},\\
\|\operatorname{grad}_p h\|&=\frac{2z\sqrt{\rho(1-\rho)}}{\|W\|_F^2}
=O(e^{-2s}).
\end{aligned}
$$
而 (3) 给出
$$
\|p'\|=\frac{|\rho'|}{2\sqrt{\rho(1-\rho)}}
\sim\frac{1}{2\sqrt2\,s^{3/2}\sqrt{\log s}},\qquad
\|M'\|_F=|\rho'|\sim\frac1{2s^2\log s}.
$$
因此即使常数允许依赖数据和初值，也不存在 $C,\theta>0$ 使充分晚时
$$
\|M'\|_F\le C\big(|h|+\|\operatorname{grad}h\|\big)^\theta .
$$
左侧换成 $\|p'\|$ 仍然失败。任意固定正长度的窗口上，左侧积分和端点位移仍按同一幂次衰减，右侧积分仍指数衰减。

这一差别源于两组变量的速度方程不同。例如对指数损失，令 $Q(W,p)=\|WJ(\sum_i p_i^2X_i)\|_F^2$，有 $p'=-\operatorname{grad}_p Q/8$，因为 $\partial_{p_i}Q=4p_i m_i'$ 且 $p_i'=-p_i(m_i'-\sum_j\pi_j m_j')/2$。对 logistic 损失，后式中的 $m_i'$ 换成 $(1-w_i)m_i'$，产生 $O(\|W\|_F^2 e^{-\min_i m_i})$ 的误差。控制 $h$ 的球面梯度和控制这个含未归一化 $W$ 的速度方程需要不同的估计。

**留下的问题。** 例中 $M$ 本身收敛，因此满足[定理 A §3.2](flow.md) 的局部积分条件。这里排除的是直接使用标量平移差的有界性，或把球面 Kurdyka–Łojasiewicz 估计经正幂传给权重速度。一般情形下能否通过进一步消去次主阶来证明局部积分条件，或直接证明全局核范数选解，本文没有解决。
