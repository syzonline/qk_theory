# Q101　用下一阶因子残差继续排除非全局方向

**余秩有限时的独立证明。** [定理 G](tame.md)后来去掉了余秩及切空间的附加假设。本页说明按阶消元如何利用低维结构。

 在任意有限可分的 $3\times3$ 秩一测量上，只要初值的守恒差矩阵有 3 个正特征值或 3 个负特征值，联合梯度流就达到全局核范数最大间隔。拼接因子满列秩是其中一类初值。更一般地，在相应的 $d$ 维初值条件下，若归一化乘积极限的余秩为 2，且活跃约束在该秩流形的切空间上张成整个切空间、$\gamma P Q^\top$ 位于这些投影的凸包相对内部，同一结论成立。允许活跃约束线性相关、余块不交换、实际的乘积梯度方向没有已知极限。下文给出更弱的静态检验，并证明对任意余秩的必要条件。§11 进一步消去沿主阶等间隔解集的运动。

思路是继续看低一阶的因子。当主方向未达到全局最大间隔时，除去主方向和无关的隐藏层旋转，剩下的因子必须以某个正指数增长。若它在原隐藏子空间以外又占用了一个奇异方向，余秩 2 的问题就只剩一个可能超速增长的方向。这个方向可以缓慢转动，证明仍能跟踪它。

## 1　记号与结论

沿用[梯度流定理 A](flow.md) 的等权 logistic 设置、宽度 $h$ 和时间 $ds/dt=\sum_i w_i$。本页所有撇号都对 $s$ 求导。设 $W=[U\ V]$，假定[定理 A 条件 (I)](flow.md) 成立，即守恒差矩阵 $\Delta_0=U_0U_0^\top-V_0V_0^\top$ 有 $d$ 个正特征值或 $d$ 个负特征值。该条件允许 $h=d$，例如 $U_0=I,V_0=0$。记

$$
Z=\lim W/\|W\|_F=[Z_U\ Z_V],\qquad
Y=2Z_U^\top Z_V=P\Sigma Q^\top,\qquad
\gamma=\min_i\langle Y,X_i\rangle>0 .
$$

注意本页 $Z$ 的 Frobenius 范数为 1。令 $r=\operatorname{rank}Y$、$c=d-r$。取 $R$ 为 $Z$ 的列空间的正交基，选基后可写
$Z_U=RDP^\top,\ Z_V=RDQ^\top,\ D=(\Sigma/2)^{1/2}$。$L=I_h-RR^\top$ 投影到未占用的隐藏方向。记
$$
J_i=J(X_i)=\begin{pmatrix}0&X_i\\X_i^\top&0\end{pmatrix},\quad
J_0=\operatorname{diag}(I_d,-I_d),\quad
I_*=\{i:\langle Y,X_i\rangle=\gamma\}.
$$
这里 $J_0$ 单独表示守恒量中的符号阵，数据行编号从 1 起。对 $i\in I_*$ 定义
$$
V_i=Z(J_i-\gamma I),\quad
\ell_i(x)=\langle V_i,x\rangle,\quad
f_i(x)=\tfrac12\langle xJ_i,x\rangle.
$$
均使用 Frobenius 内积。对活跃行上的概率向量 $p$，下标 $p$ 表示取加权平均，例如 $V_p=\sum p_i V_i$。置
$$
K=\{p\in\Delta(I_*):V_p=0\},\qquad
\mathcal C=\{x:\ell_i(x)\ge0\ (i\in I_*)\}.
$$
由定理 A，$K$ 非空，$\{X_p:p\in K\}$ 正是该文的 $\mathcal K$。

**定理 B。** 如果 $Y/\gamma$ 没有全局最小化核范数，则必存在 $0<\mu\le\gamma$、$x\in\mathbb R^{h\times 2d}$ 与 $p\in K$ 满足

$$
\begin{gathered}
\|x\|_F=1,\quad x\perp Z,\quad x\in\mathcal C,\quad
xZ^\top=Zx^\top,\quad xJ_0Z^\top+ZJ_0x^\top=0,\\
2f_p(x)=2\min_{q\in K} f_q(x)=\mu,\qquad
\mu x-xJ_p\in \operatorname{cone}\{V_i:\ell_i(x)=0\}. \tag{1}
\end{gathered}
$$

更强地，**至少有一组**这样的解满足
$$
\operatorname{rank}(Lx)\le c-2 . \tag{2}
$$
因此对 $c=2$，只需排除 $Lx=0$ 的正值候选。一个简单充分条件是，对满足 (1) 首行且 $Lx=0$ 的每个 $x$，都有 $\min_{q\in K}f_q(x)\le0$。检验中的量完全由候选方向、数据和宽度确定。由于对隐藏空间的等距变换不变，$R$ 可以任取相同维数的标准正交基。

**推论。** 若 $c=2$，设 $\mathcal T=\{PB^\top+AQ^\top\}$ 是秩 $r$ 流形在 $Y$ 处的切空间。以下两条联合成立即足够
$$
\operatorname{span}\{\Pi_{\mathcal T}X_i:i\in I_*\}=\mathcal T,\qquad
\gamma P Q^\top\in\operatorname{ri}\operatorname{conv}
 \{\Pi_{\mathcal T}X_i:i\in I_*\}. \tag{3}
$$
这与[定理 A §3.2](flow.md) 的切空间单射条件不同。那里要求从投影恢复活跃线性张成中的矩阵，这里允许同一投影对应多个矩阵。[秩一数据的例子](switching.md)说明 (1)–(2) 的检验还可以覆盖缺失一个切向维度的情况。

## 2　除去主方向与隐藏旋转

以下反设没有全局最优性。由[定理 A 的证明](flow.md)，$U^\top U$ 或 $V^\top V$ 至少有一侧在全程满足 $\succeq c_0 I$，某个 $c_0>0$ 与时间无关。事实上若 $\Delta_0$ 有 $d$ 个正特征值，$UU^\top=\Delta_0+VV^\top$ 的第 $d$ 大特征值至少为 $\Delta_0$ 的第 $d$ 大特征值。负的情形交换两侧。并且
$$
(\log\|W\|_F)'\to\gamma,\qquad
\min_{p\in K}\|X_p\|_{\rm op}\ge\gamma+\kappa,\quad\kappa>0 . \tag{4}
$$
式 (4) 后半由紧性与定理 A 的对偶判据而来。还要用到 [Ji 与 Telgarsky 定理 3.1](https://arxiv.org/pdf/2006.06657#page=5) 的完整结论，即 $W/\|W\|_F$ 的球面弧长有限。单调时间变换不改变弧长。

选择随时间变化的正交矩阵 $O$ 使 $\widetilde W=OW$ 满足 $\widetilde W Z^\top$ 对称半正定。可在充分晚时连续可微地选择它，同时使
$$
\Omega=O'O^\top,\quad \Omega^\top=-\Omega,\qquad L\Omega L=0 .
$$
具体地，$WZ^\top R$ 的薄极分解有满列秩，令 $O$ 把它的正交因子 $D_0$ 映到 $R$。若 $N$ 是 $D_0$ 的正交补，沿 $N'=-D_0D_0'^\top N$ 延拓，并令 $O$ 把 $N$ 映到固定的补基。微分即见 $D_0^\top N=0,\ N^\top N=I$ 保持，且所选 $\Omega$ 满足上述性质。

定义尺度与残差
$$
a=\langle\widetilde W,Z\rangle,\quad H=\widetilde W-aZ,\quad
b=\sqrt{1+\|H\|_F^2},\quad x=H/b,\quad \varepsilon=b/a .
$$

$a$ 是 $\langle OW,Z\rangle$ 在正交群上的最大值，所以 $a/\|W\|_F\to1$，$\varepsilon\to0$。还成立
$$
\int^\infty|\varepsilon'|\,ds<\infty . \tag{5}
$$
事实上 $a/\|W\|_F$ 是单位矩阵方向 $W/\|W\|_F$ 与 $Z$ 的正交轨道的最大内积，是 Lipschitz 函数。$\|H\|_F/\|W\|_F$ 是到该轨道生成的射线并集的距离，同样是 Lipschitz 函数。结合 $1/\|W\|_F$ 最终单调递减，$b/\|W\|_F$ 是两个有限变差量组成的向量的欧氏长度，再除以远离零的 $a/\|W\|_F$ 即得 (5)。

## 3　从真实 logistic 流得到残差势函数

对活跃行有精确展开
$$
m_i=\tfrac{\gamma}{2}a^2+a\ell_i(H)+f_i(H).
$$
令
$$
\Psi=-\log\!\sum_{i\in I_*}e^{-a\ell_i(H)-f_i(H)},\quad
p_i=e^{\Psi-a\ell_i(H)-f_i(H)},\qquad
E=-\sum_i p_i\log p_i\in[0,\log |I_*|].
$$
本页从此处起 $p=p(s)$ 为上述概率，实际的归一化梯度仍记为 $M=F/\sum w_i$。活跃行最小分差和非活跃行的额外分差均至少为正常数乘 $a^2$。故用指数尾替换 logistic 权重并去掉非活跃行给出
$$
M=X_p+O(e^{-\eta a^2}),\quad V_p\to0 .
$$
后者由定理 A 的参数对齐得到。以下 $\mathcal E$ 表示 $O(e^{-\eta' a^2})$ 型误差，可减小 $\eta'>0$ 吸收 $a$ 的任意固定次多项式。设 $\Pi$ 是到 $Z^\perp$ 的正交投影，$D_H=\Pi\nabla_H\Psi$。微分得
$$
a'=\gamma a+\ell_p(H)+\mathcal E,\qquad
H'=D_H+\Omega\widetilde W+\mathcal E,\qquad
D_H=a V_p+\Pi(HJ_p)=\Pi(\widetilde W J_p). \tag{6}
$$
这里 $\langle\Omega\widetilde W,Z\rangle=0$ 来自 $\widetilde W Z^\top$ 对称。由于 $J_p$ 对称，$D_H\perp\Omega\widetilde W$。

**一个不随 $s$ 缩小的梯度下界。** 令 $P_N=\operatorname{diag}(I-PP^\top,I-QQ^\top)$。$ZP_N=0$，故 $D_HP_N=\widetilde W J_pP_N$。由 §2 的单侧下界得
$$
\|D_H\|_F^2\ge c_0\min\big\{
\|X_p(I-QQ^\top)\|_F^2,\|X_p^\top(I-PP^\top)\|_F^2\big\}.
$$
$p$ 的聚点都在 $K$。在 $K$ 上，两项都等于剩余奇异块的 Frobenius 范数平方，而其算子范数由 (4) 大于 $\gamma$。因此充分晚时 $\|D_H\|_F\ge c_1>0$。

写
$$
A=a'/a,\quad \lambda=b'/b,\quad
v^2=\|H'\|_F^2/b^2-\lambda^2=\|x'\|_F^2+\lambda^2/b^2,\quad
u=\Psi/b^2,\quad \delta=\ell_p(x)/\varepsilon,\quad d_0=\|V_p\|_F.
$$
注意 $A\to\gamma$。以下三个等式来自 (6)、$\Psi=\sum p_i[a\ell_i(H)+f_i(H)]-E$ 和 $\partial_a\Psi=\ell_p(H)$，
$$
\begin{aligned}
u&=\delta+f_p(x)-E/b^2,\\
\lambda&=2u-\delta+2E/b^2+\mathcal E,\\
u'&=v^2-\|\Omega\widetilde W\|_F^2/b^2+(A-\lambda)\delta+2\lambda E/b^2+\mathcal E .
\end{aligned} \tag{7}
$$

旋转项满足更强的估计
$$
\|\Omega\widetilde W\|_F^2/b^2\le C\varepsilon^2v^2+\mathcal E . \tag{8}
$$
因为 $L\Omega L=0$，有 $\|\Omega Z\|_F\ge c_2\|\Omega\|_F$，进而 $\|\Omega\widetilde W\|_F\ge c_3 a\|\Omega\|_F$。$H' Z^\top$ 对称，故 $\langle H',\Omega Z\rangle=0$。由正交性及 (6)，
$$
\|\Omega\widetilde W\|_F^2
=\langle H'-\lambda H,\Omega H\rangle+\mathcal E
\le b v\cdot b\|\Omega\|_F+\mathcal E .
$$
误差与 $\Omega\widetilde W$ 的乘积仍属 $\mathcal E$，例如由 $D_0$ 对 $W/\|W\|_F$ 的局部光滑性可知 $\Omega$ 有界。用前述下界即得 (8)。

## 4　活跃约束未必都有正极限权重

要控制 $\delta$，不能直接把 $p$ 当成 $K$ 中的一点，因为还要除以 $\varepsilon$。以下保留权重趋零的行。线性等式与不等式的误差界给出
$$
\operatorname{dist}(x,\mathcal C)\le C\max_i(-\ell_i(x))_+,\qquad
\operatorname{dist}(p,K)\le C d_0 .
$$
这里两次用到的只是有限维多面体的距离界。把等式写成两条不等式。点到其投影的差向量是投影点处活跃外法向的非负组合，可消去线性相关项直到所用法向线性无关。有限组法向中，每组的系数和都不超过该差向量长度的常数倍。将组合与差向量作内积，用最大违反量控制每一项，再除以长度即得。法向表示来自投影的最优性，若差向量不在这些法向的锥中，分离后会得到一个可行的下降方向。

令 $m_x=\min_i\ell_i(x)\le0$，因为 $K\ne\varnothing$。将 Gibbs 平均与达到 $m_x$ 的单行作比较，利用 $f_i(x)$、$E$ 有界及 $b\ge1$，
$$
m_x\le\ell_p(x)\le m_x+C\varepsilon,\qquad
\ell_p(x)\ge -d_0\,\operatorname{dist}(x,\mathcal C)\ge-Cd_0(-m_x).
$$
由 $d_0\to0$ 得 $-m_x=O(\varepsilon)$，故 $\operatorname{dist}(x,\mathcal C)=O(\varepsilon)$。

把至少被某个 $q\in K$ 赋正权的行记为 $I_+$。对这些行，$\ell_i(x)=O(\varepsilon)$，因为 $\ell_q=0$ 且所有 $\ell_j(x)\ge-C\varepsilon$。其余行的 $p_i$ 之和至多 $Cd_0$。由 $p_i$ 的公式及 $\Psi\le C b^2$，
$$
\ell_i(x)/\varepsilon\le C+b^{-2}\log(1/p_i).
$$
取距 $p$ 最近的 $q\in K$，把 $\ell_p(x)$ 写成 $\sum(p_i-q_i)\ell_i(x)$，两类行分别估计。有限个非负数之和为 $t$ 时，其未归一化熵至多 $t\log(|I_*|/t)$。因此
$$
-Cd_0\le\delta,\qquad
|\delta|\le Cd_0\left(1+\frac{\log(e/d_0)}{b^2}\right)=o(1), \tag{9}
$$
$d_0=0$ 时右侧按连续延拓取零。由 (7) 知 $u,\lambda$ 有界。再由 (6) 与正交性，
$$
a d_0\le\|D_H\|_F+C b\le\|H'\|_F+C b+\mathcal E,\qquad
d_0\le C\varepsilon(1+v). \tag{10}
$$
特别地，$|\varepsilon'|=|\lambda-A|\varepsilon\le C\varepsilon$。当 $b^2\ge c_4 s$ 时，由 $\log(1/\varepsilon)\le\log a=O(s)$ 和 (9)–(10) 得
$$
|\delta|\le C\varepsilon(1+v).
$$
例如可分别讨论 $d_0\ge\varepsilon$ 和 $d_0<\varepsilon$，后者用 $t\log(e/t)$ 在 $0<t<1$ 单调递增。代回 (7)，用 (8) 和 Young 不等式可得
$$
u'\ \ge\ \tfrac12 v^2-C|\varepsilon'|+2\lambda E/b^2+\mathcal E
\qquad (b^2\ge c_4s). \tag{11}
$$

## 5　残差的增长指数严格为正

先给出两种尺度的估计。

**较小尺度。** 在 $b\le a^{3/10}$ 上最终有 $\Psi'\ge c_5>0$。因为
$$
\Psi'=\|D_H\|_F^2+A b^2\delta+\mathcal E
\ge\|D_H\|_F^2-C b^2(\|D_H\|_F+b)/a+\mathcal E .
$$
这里用 (9) 的单侧界和 (10) 第一项。吸收一半平方项后，损失为 $O(b^4/a^2+b^3/a)=o(1)$，而 $\|D_H\|_F\ge c_1$。

**较大尺度。** 在 $b\ge a^{1/4}$ 上由 (11)
$$
u'\ge\tfrac12 v^2-C|\varepsilon'|-C a^{-1/2}.
$$
两个负项的尾积分都趋零，由 (5) 及 $(\log a)'\to\gamma>0$ 得到。并且此时 $\lambda=2u+o(1)$。

由此只有两种可能，最终 $b\ge a^{1/4}$，或最终 $b\le a^{3/10}$。否则，在任意晚时都能找到向上穿越 $b=a^{3/10}$ 的时刻以及随后首次向下到达 $b=a^{1/4}$ 的时刻，两者之间保持在较大尺度。第一处 $\lambda\ge(3/10)A$，第二处 $\lambda\le A/4$。因为 $A\to\gamma>0$，这要求 $u$ 在该段下降一个固定正量，与上述负项尾积分趋零矛盾。

在第一种可能下，$u$ 有界且其导数的负部可积，故 $u$ 收敛并且 $\int^\infty v^2 ds<\infty$。从 $\lambda=2u+o(1)$ 及 $b\ge a^{1/4}$ 得 $\lim\lambda\ge\gamma/4$。

在第二种可能下，$\Psi\ge c_6s$，故 $u>0,\ b^2\ge c_7s$，可使用 (11)。若 $\lambda<0$，由 (7) 有 $\delta=2u+2E/b^2-\lambda+\mathcal E$。此时
$$
(A-\lambda)\delta+2\lambda E/b^2
=(A-\lambda)(2u-\lambda)+2AE/b^2+\mathcal E\ge\mathcal E .
$$
因此无论 $\lambda$ 符号如何，都有 $u'\ge v^2/2-C|\varepsilon'|+\mathcal E$。同样 $u$ 收敛、$\int^\infty v^2 ds<\infty$。若 $\lambda\to2u_\infty=0$，则 $b=e^{o(s)}$，$\varepsilon=e^{-\gamma s+o(s)}$，且 $|\varepsilon'|\le C\varepsilon$。从 $s$ 积分至无穷，得 $u(s)\le C e^{-\gamma s/2}$，与 $u(s)\ge c_6s/b(s)^2$ 矛盾。

综上，存在
$$
\boxed{\quad \lambda\to\mu=2u_\infty\in(0,\gamma],\qquad
 b=e^{\mu s+o(s)},\qquad\int^\infty v^2 ds<\infty .\quad} \tag{12}
$$
上界来自 $b/a\to0$。允许等号 $\mu=\gamma$。两个指数相同时，$b/a$ 仍可因更低阶的项而趋零。没有使用指数严格分离。

## 6　每个固定时间窗都会给出下一阶约束

取任意固定 $\tau>0$。由 (12)，
$$
\sup_{0\le t\le\tau}\|x(s+t)-x(s)\|_F
\le\sqrt{\tau}\left(\int_s^{s+\tau}v^2\right)^{1/2}\to0 . \tag{13}
$$
对任意 $s_n\to\infty$ 取子列，使 $x(s_n)\to x_*$，$\tau^{-1}\int_{s_n}^{s_n+\tau} p(s)\,ds\to p_*$。下证这些极限满足 (1)。

- $b\to\infty$ 给出单位范数，$x\perp Z$、$xZ^\top=Zx^\top$ 来自构造。由 $\widetilde W J_0\widetilde W^\top=O(W_0J_0W_0^\top)O^\top$ 有界及 $ZJ_0Z^\top=0$，展开后除以 $ab$ 得 $x_*J_0Z^\top+ZJ_0x_*^\top=0$。§4 给出 $\operatorname{dist}(x,\mathcal C)\to0$。
- $V_p\to0$ 给出 $p_*\in K$。Gibbs 最小化公式或对数和不等式给出 $u\le f_q(x)$，任取 $q\in K$。由 (7)、(9)、(12)，$f_p(x)\to\mu/2$。在时间窗内取平均后用 (13) 得 $f_{p_*}(x_*)=\min_K f_q(x_*)=\mu/2$。
- 将 (6) 的 $H'$ 方程除以 $b$，左端变成 $x'+\lambda x$。平均后，$x'$ 的贡献由 (13) 消失，$\Omega\widetilde W/b$ 的贡献由 (8)、(12) 消失。$\Pi(x_*J_{p_*})=x_*J_{p_*}$，因为 $ZJ_{p_*}=\gamma Z$。故 $V_p/\varepsilon$ 在这些时间窗上的平均收敛到 $\mu x_*-x_*J_{p_*}$。若 $\ell_i(x_*)>0$，由 (13) 整个窗上 $\ell_i(x)$ 远离零。又 $\Psi\le Cb^2$，故 $p_i/\varepsilon\le e^{-c_8 b^2/\varepsilon}/\varepsilon\to0$。余下的平均位于有限生成的闭锥内，极限也在此锥内。这证明 (1) 的最后一项。

这里得到的是时间窗的平均约束。并未要求 $x(s)$ 或 $p(s)$ 本身收敛。

## 7　把余秩降至一，跟踪可转动的特征方向

若 $c=0$，由定理 A 已无非全局可能。设 $c\ge1$。对任意满足 (1) 的候选，$LxZ^\top=LxJ_0 Z^\top=0$，故 $Lx$ 的两组列分别只在 $P^\perp,Q^\perp$ 上有分量。再由 $LV_i=0$，
$$
(Lx)J_p=\mu Lx . \tag{14}
$$
写 $X_p=\gamma PQ^\top+P_\perp C_p Q_\perp^\top$。矩阵 $J(C_p)$ 的正特征值恰为 $C_p$ 的正奇异值，重数相同。式 (14) 表明，余块至少有 $\operatorname{rank}(Lx)$ 个奇异值等于 $\mu$。由 (4)，还有一个奇异值至少为 $\gamma+\kappa$，故 $\operatorname{rank}(Lx)\le c-1$。

反设 (2) 失败，即 (1) 的所有候选都恰有 $\operatorname{rank}(Lx)=c-1$。固定 (12) 的 $\mu$。对每个可能的 $x$，(14) 固定了余块的 $c-1$ 对奇异方向及其作用。具体地，余块上 $Lx$ 的行写成 $(u^\top,v^\top)$，则 $C_pv=\mu u,\ C_p^\top u=\mu v$。由于 $\mu>0$，左右两组向量各自张成 $c-1$ 维空间，线性关系一致。剩下的是一维到一维的映射。满足 (1) 的 $p$ 对固定 $x,\mu$ 构成凸集，故这个标量不能变号，否则会与 (4) 矛盾。于是对该 $x$ 的所有可行 $p$，$J_p$ 具有同一个唯一的最大特征直线，记其正交投影为 $D(x)$，满足
$$
J_p D(x)=\|X_p\|_{\rm op}D(x),\qquad
\lambda_{\max}(J_p|_{\ker D(x)})\le\gamma . \tag{15}
$$
$c=1$ 时也包含在这段论证中，已固定的奇异对数为零。

对上述固定 $\mu$，(1) 的解集紧。最后的锥约束是闭的，可按有限个零指标集合取子列，极限时允许更多零指标。由紧性、(15) 和统一谱隙，$D(x)$ 在可行 $x$ 集合上连续。确切地，若 $x_n\to x$，为每项任选一个可行 $p_n$，对子列取 $p_n$ 的聚点，最大特征投影就趋于 $D(x)$，极限与聚点选择无关。

取充分小的固定 $\tau>0$，令 $s_n=s_0+n\tau$、$\overline M_n=\tau^{-1}\int_{s_n}^{s_n+\tau}M(s)\,ds$。由 §6，存在满足 (1) 的 $(x_n,p_n)$ 使
$$
\|x(s_n)-x_n\|_F+\|\overline M_n-X_{p_n}\|_F=o(1).
$$
否则取收敛子列即与 §6 冲突。再由 (13) 与连续性，$D_n=D(x_n)$ 满足 $\|D_{n+1}-D_n\|_{\rm op}=o(1)$。

回到**未旋转**的线性方程 $z'=J(M)z$。其一个步长的演化矩阵为
$$
B_n=I+\tau J(X_{p_n})+E_n,\qquad \|E_n\|_{\rm op}\le C\tau^2+o(1). \tag{16}
$$
这只需将积分方程展开一次，系数在有限个矩阵的凸包内，常数 $C$ 对 $0<\tau\le1$ 统一。令 $a_n=\|D_n z_n\|,\ b_n=\|(I-D_n)z_n\|$。由 (15)–(16)，对 $\tau$ 小到 $\tau\sup\|J_p\|_{\rm op}<1$，
$$
\begin{aligned}
a_{n+1}&\ge (1+\tau(\gamma+\kappa))a_n-(C\tau^2+o(1))(a_n+b_n),\\
b_{n+1}&\le (1+\tau\gamma)b_n+(C\tau^2+o(1))(a_n+b_n).
\end{aligned}
$$
先减小 $\tau$，再取足够晚的 $n$，就使锥 $b_n\le a_n$ 前向保持，且 $a_{n+1}\ge[1+\tau(\gamma+\kappa/2)]a_n$，其中 $\log[1+\tau(\gamma+\kappa/2)]/\tau>\gamma$。取此时 $z_n$ 为直线上的单位向量，得到一个增长指数严格超过 $\gamma$ 的解。

固定上述起点 $s_n$，记这个列向量方程从此处到 $s$ 的演化矩阵为 $B$。有 $W(s)=W(s_n)B^\top$。由[定理 A 式 (3a)](flow.md)，在 $\|B\|_{\rm op}>1$ 时条件 (I) 保证 $\|W(s)\|_F\ge c_9\|B\|_{\rm op}$，其中 $c_9>0$ 与终点 $s$ 无关。这与 (4) 的增长率矛盾，故 (2) 成立。

## 8　为何切空间条件足够

令 $x=[x_U\ x_V]$ 满足 (1) 首行。令
$$
D_G=Z_U^\top x_V+x_U^\top Z_V\in\mathcal T .
$$
有 $\ell_i(x)=\langle X_i,D_G\rangle\ge0$，且 $\langle PQ^\top,D_G\rangle=\langle Z,x\rangle=0$。由 (3) 的相对内部条件，$\gamma PQ^\top$ 可写为全体活跃投影的严格正凸组合，故所有 $\ell_i(x)=0$。再由张成条件，$D_G=0$。

写 $A_1=R^\top x_U P,\ B_1=R^\top x_V Q$。$D_G=0$ 给出 $R^\top x_U P_\perp=R^\top x_V Q_\perp=0$，以及 $D B_1+A_1^\top D=0$。对称条件与一阶平衡条件分别给出 $(A_1+B_1)D$ 对称、$(A_1-B_1)D$ 反对称，所以 $B_1D=DA_1^\top$。代回得 $D^2A_1^\top+A_1^\top D^2=0$，由 $D\succ0$ 即 $A_1=B_1=0$。于是 $x=Lx$，其秩至少为 1。当 $c=2$ 时与 (2) 矛盾，推论得证。

## 9　秩一测量的三维无条件推论

设 $r=1$，并且活跃矩阵都是秩一。此时 (1) 的所有正值候选都满足 $Lx\ne0$，即使投影没有张成整个切空间。

反设 $Lx=0$，则 $x$ 的列都在 $R$ 张成的一条直线上。$R^\top x_U P$ 与 $R^\top x_V Q$ 为两个标量。由 $x\perp Z$，它们的和为零，由一阶平衡条件，它们的差为零。故它们都为零。在 $[P,P_\perp]$、$[Q,Q_\perp]$ 坐标中写
$$
R^\top x_U=(0,l^\top),\quad R^\top x_V=(0,t^\top),\qquad
X_i=\binom{a_i}{u_i}\binom{b_i}{v_i}^{\!\top}.
$$
活跃性给出 $a_i b_i=\gamma>0$。因 $p\in K$ 且 $\ell_i(x)\ge0$，所有 $p_i>0$ 的行都有
$$
0=\sqrt2\,\ell_i(x)=b_i(l^\top u_i)+a_i(t^\top v_i).
$$
于是每个这样的 $f_i(x)=(l^\top u_i)(t^\top v_i)=-(b_i/a_i)(l^\top u_i)^2\le0$。这与 $2f_p(x)=\mu>0$ 矛盾。

若 $d=3$ 且每行秩一，归一化极限的秩至少为 1。秩为 1 时，余秩 2，刚才的结论排除了 (2)。秩为 2 或 3 时直接应用定理 A。这证明三维结论。此处“无条件”指在有限、可分、等权 logistic、连续联合流、§1 初值条件以及三维秩一数据这些前提下，无需额外证明轨迹或事件条件。原八位数据仍须核对相应的判据。

## 10　探索边界与复核

- 初始思路是在投影到余块后直接构造新的梯度流。主子空间的倾斜会进入余块的分差，这样截断一般不闭合。§2 保留完整因子残差，仅去掉等价的共同正交旋转。
- 仅控制 $\delta=o(1)$ 不能保证 (7) 的误差可积。§4 区分永远不可能赋正权的行，§5 再用原参数方向的有限弧长消化该误差。
- 试图先证明第二层方向收敛会引入额外的谱分离条件。§7 只要求固定时间窗内变化趋零，并跟踪对应的最大特征直线，覆盖同指数 $\mu=\gamma$ 的可能性。
- 若存在 (1)–(2) 的候选，定理 B 没有排除它。特别是更高余秩时，第二层选出的奇异对可能仍然不足。没有由此证明任意数据上仅凭条件 (I) 必达全局最优。

[静态例子、证书及与其他条件的关系](switching.md)使用[检查脚本](../checks-indep/q101_secondary.py)与[保存输出](../checks-indep/out/q101_secondary.txt)。这些计算验证具体例子，定理 B 的动力学论证见上文。

## 11　把主阶等间隔解集中的运动一并消去

隐藏空间的旋转保持整个乘积不变。还可以有另一种自由度，即在已占用奇异子空间内改变乘积，保持全部活跃分差和核范数不变。只扣除旋转时，这种运动会作为增长指数等于 $\gamma$ 的候选留在 (1) 中。下面给出更强的必要条件。

### 11.1　定理 B+

记 §1 的极限为 $Z_\infty$，令 $R_*=RD$，于是 $Z_\infty=[R_*P^\top,R_*Q^\top]$。只在它的邻域内考虑
$$
\mathcal M=\left\{
[R_1P^\top,R_1Q^\top]:
C=2R_1^\top R_1\succ0,\ \operatorname{tr}C=1,\quad
\langle P C Q^\top,X_i\rangle=\gamma\ (i\in I_*)\right\}.
$$
其中每个因子方向都是单位向量，非活跃行仍严格大于 $\gamma$。$\mathcal M$ 由正交列矩阵 $R_1(C/2)^{-1/2}$ 和对称正定矩阵 $C$ 的仿射切片光滑参数化。取 $T_*=\mathrm T_{Z_\infty}\mathcal M$。

**定理 B+。** 在定理 B 的假设下，若极限非全局，必存在一组满足 (1)、(2) 的候选，且
$$
\boxed{\quad x\perp T_* .\quad} \tag{17}
$$
因此可把 (17) 加到 §1 的静态检验中。$T_*$ 可直接线性求解。令 $\dot Z=[H_1 P^\top,H_1 Q^\top]$，把 $\dot C=2(R_*^\top H_1+H_1^\top R_*)$ 代入迹及逐行分差的齐次线性方程即可。定理不要求实际参数在任意有限时刻恰好位于这张流形上。

### 11.2　移动的参考因子与势函数

**证明。** 仍反设非全局。下文重新定义 $Z=Z(s)$ 为 $W/\|W\|_F$ 在 $\mathcal M$ 上的最近点，不再旋转 $W$。它最终唯一、光滑且趋于 $Z_\infty$。事实上局部坐标中，距离平方的一半在极限处的 Hessian 是坐标导数的正定 Gram 矩阵。隐函数定理给出唯一局部极小点，缩小到闭坐标邻域使边界距离远离零即可。置
$$
a=\langle W,Z\rangle,\ H=W-aZ,\quad b=\sqrt{1+\|H\|_F^2},\quad
x=H/b,\quad\varepsilon=b/a,\quad T_s=\mathrm T_Z\mathcal M .
$$
有 $H\perp Z,\ H\perp T_s$。局部最近点映射为 Lipschitz，因而 $a/\|W\|_F$ 和 $\|H\|_F/\|W\|_F$ 沿单位参数方向具有有限变差，(5) 继续成立。

令 $V_i(s)=Z(J_i-\gamma I)$，$\ell_i$ 同步改变。$V_i(s)\perp T_s$，因为沿 $\mathcal M$ 的活跃分差和范数均恒定。对所有 $q\in K$，有 $ZJ_q=\gamma Z$，并且对任意 $D_1\in T_s$ 有 $D_1J_q=\gamma D_1$。此外
$$
V_i(s)=A_s V_i(\infty),\qquad
A_s=I+(R_1(s)-R_*) (R_*^\top R_*)^{-1}R_*^\top\to I .
$$
故 $K$ 不变，$\mathcal C_s$ 是极限锥在 $A_s^\top$ 下的逆像。§4 的两个多面体距离界常数可统一选取。

使用 §3 的活跃 Gibbs 权重与势函数，但代入当前 $Z$。记 $D_H=\Pi_{Z^\perp}(WJ_p)$，$d_0=\|V_p(s)\|_F$。非活跃行与 logistic 尾部仍有相同的指数小误差。沿用 $A=a'/a,\ \lambda=b'/b,\ u=\Psi/b^2,\ \delta=\ell_p(x)/\varepsilon$，则
$$
\begin{aligned}
a'&=\gamma a+\ell_p(H)+\mathcal E,\qquad H'=D_H-a Z'+\mathcal E,\\
\Psi'&=\|D_H\|_F^2+A b^2\delta+\mathcal E .
\end{aligned} \tag{18}
$$
第二式中，$H'\perp Z$，而 $\langle D_H,Z'\rangle=\langle H,Z'(J_p-\gamma I)\rangle$。因此沿 $H'$ 微分产生的 $-a\langle D_H,Z'\rangle$ 正好与沿移动参考点微分产生的项抵消。

定义非负量
$$
v^2=\|D_H-\lambda H\|_F^2/b^2+\lambda^2/b^2
=\|D_H\|_F^2/b^2-\lambda^2+\mathcal E .
$$
等号用到 $H\perp Z'$。取 $T_s$ 的局部光滑标准正交标架，微分 $H$ 与每个标架向量正交的等式，得到
$$
a\|Z'\|_F\le C\|\Pi_{T_s}D_H\|_F+C b\|Z'\|_F+\mathcal E.
$$
因 $b/a\to0$，右端第二项可吸收。切向投影至多为 $bv$。又取距 $p$ 最近的 $q\in K$，则投影只剩 $H(J_p-J_q)$ 的切向部分，故也至多为 $C b d_0$。于是
$$
\|x'\|_F\le C v+\mathcal E,\qquad
\|Z'\|_F\le C\varepsilon\min(v,d_0)+\mathcal E . \tag{19}
$$

### 11.3　如何沿用增长与时间窗论证

(7) 的前两式不变，最后一式去掉旋转损失，直接由 (18) 得到。$ZP_N=0$ 仍成立，故 §3 的 $\|D_H\|_F\ge c_1$ 下界不变。由 $D_H=aV_p+\Pi_{Z^\perp}(HJ_p)$ 得 $a d_0\le\|D_H\|_F+Cb$。因此 §4 先得 (9) 及 $u,\lambda$ 有界，再由 $v$ 的定义得 $d_0\le C\varepsilon(1+v)$。(11) 和 §5 的两种尺度估计逐项成立，得到 (12)。

由 (19)，$x$ 在固定时间窗上的变化量趋零，$Z'/\varepsilon$ 的平均范数也趋零。所以 (18) 除以 $b$ 后，§6 的窗口积分给出同一极限方程。对最后的锥约束，不能直接把每个 $V_i(s)$ 换成极限后再乘 $p_i/\varepsilon$。这里用
$$
\frac{\|V_p(s)-A_s^{-1}V_p(s)\|_F}{\varepsilon}
\le C\|I-A_s^{-1}\|_{\rm op}(1+v),
$$
右端窗口平均趋零。故可把整个加权和换到固定极限法向量上，再按 §6 去掉 $\ell_i(x_*)>0$ 的行。其余等式同样通过取极限得到。$H\perp T_s$ 给出 (17)，且 $T_*$ 包含所有隐藏旋转切向量，所以也有 $xZ_\infty^\top=Z_\infty x^\top$。

对固定 $\mu$ 加入 (17) 的候选集仍紧，对固定 $x$ 的可行乘子集仍凸。§7 的移动特征直线论证排除所有候选的 $\operatorname{rank}(Lx)$ 都等于 $c-1$，故至少一组满足 (2)。定理 B+ 得证。

### 11.4　与再下一层判据的接口

使用[再消去一层的判据](third.md)时，原定理 B 的证明仍可单独使用。若改用 B+，必须将该文的 $\mathcal D$ 改为 $\mathcal D\cap T_*^\perp$，重新确定 $\mathcal E,\mathcal E_0,\mathcal E_1$，并在新空间上核对严格正乘子、已占用候选的 $\mu<\gamma/3$、限制算子不依赖乘子三项前提。所有 $V_i(\infty)$ 都与 $T_*$ 正交，而右乘 $J_q$ 保持 $T_*$ 及其正交补，所以该文 §1 的投影等价性仍然成立。

这里给出所需的尺度比较。若 $\mu<\gamma$，则 $\varepsilon'/\varepsilon\to\mu-\gamma<0$。结合 (19) 和 $d_0\le C\varepsilon(1+v)$，
$$
\|Z(s)-Z_\infty\|_F\le C\int_s^\infty\varepsilon(t)^2(1+v(t))\,dt
+O(e^{-\eta a(s)^2})=O(\varepsilon(s)^2) . \tag{20}
$$
最后一步用指数下降及 $v\in L^2$。因此换成固定的极限投影时，$a(V_i(s)-V_i(\infty))$ 和 $aZ'$ 均为 $O((b^2/a)(1+v))$。$H$ 对固定切空间的正交误差为 $O(b\varepsilon^2)$，平衡等式的一阶误差仍为 $O(b^2/a)$。特别地，$Z(s)P_N=0$，而 $LZ(s)=O(\varepsilon^2)$，所以该文 §2 的未占用方向下界只需在 $LUP$ 上多计 $O(a\varepsilon^2)=O(b^2/a)$，不改变其量级。在 $\mu<\gamma/3$ 时，取 $b^3/a\le e^{-\tau s}$，这些误差均落在该文式 (2) 的 $O(e^{-\tau s}(1+v)/b)$ 之内。(18) 直接给出该文所需的势函数导数。由此可用固定的极限子空间继续分析。若 $\mu=\gamma$，(17) 仍成立，但这里没有得到 (20) 的速率。

### 11.5　严格增强的四维例子

取 $d=4,\ Y=\operatorname{diag}(1,1,0,0)/2,\ \gamma=1$。对 $i=1,2$ 和 $\xi,s,t\in\{-1,1\}$ 取 16 个秩一测量
$$
X=2\binom{e_i}{\xi(1,s)^\top}
       \binom{e_i}{\xi(1,t)^\top}^{\!\top}.
$$
所有行在 $Y$ 及 $E_{33}/2$ 上分差均为 1，故 $Y$ 非全局。均匀平均矩阵为 $\operatorname{diag}(1,1,2,0)$，属于 $\mathcal K$。固定 $s=t$ 后平均得 $\operatorname{diag}(1,1,2,2)$，固定 $t=1$ 后平均则得到不同且提升不交换的矩阵。前一个矩阵的提升最大特征值有重数二。

令 $Z_{\infty,U}=Z_{\infty,V}=[R,0]/2$，$R$ 有两列标准正交向量。对 $Lx=0$ 的候选，用对称和平衡条件写成
$$
x_U=[R A,R F],\qquad x_V=[R A^\top,R G].
$$
因均匀权重严格为正，全部 $\ell_i(x)=0$。对应的一阶乘积变化为 $\left(\begin{smallmatrix}A^\top&G/2\\F^\top/2&0\end{smallmatrix}\right)$。逐行取正负号得到 $A$ 对角为零，$F_{:2}=G_{:2}=0,\ F_{:1}=-G_{:1}$。只用定理 B 时，取 $F=G=0$、$A_{12}=A_{21}=1/2$，则 $xJ_q=x$ 对每个 $q\in K$ 成立，$\mu=1$ 满足全部必要条件。

该对称交叉项恰好是 $T_*$ 的一个方向。加入 (17) 后只剩反对称的 $A$。此时对均匀权重 $\bar q$，
$$
f_{\bar q}(x)=-\|A\|_F^2-2\|F_{:1}\|^2<0 ,
$$
与 (1) 的正值矛盾。因 $c=2$，定理 B+ 排除了这个主方向。[整数脚本中的 primary_face_example](../checks-indep/q101_local.py)和[输出](../checks-indep/out/q101_local.txt)核对了 16 条测量、切向方程的秩及剩余二次型。

## 附录　用行列式排除另一类非交换余块

**判据。** 仍设 §1 的初值条件成立。若存在固定正交阵 $O_d$，使每个 $p\in K$ 都满足
$$
\operatorname{sym}(O_d^\top X_p)\succ0,\qquad
\operatorname{tr}(O_d^\top X_p)>d\gamma ,
$$
则该参数 KKT 候选不可能是流的极限方向。

**证明。** 由紧性与乘积梯度的聚点性质，充分晚时可写 $O_d^\top M(s)=S+A$，其中 $S=S^\top\succ0,\ A=-A^\top$ 且 $\operatorname{tr}S\ge d\gamma+\delta$，$\delta>0$。先以 $\operatorname{diag}(O_d,I)$ 变基，再取上下两个坐标块的归一化和、差。列向量方程 $z'=J(M)z$ 的 $d$ 个解组成的矩阵在新坐标下满足
$$
X'=SX-AY,\qquad Y'=AX-SY .
$$
取晚时初值 $X=I,\ Y=0$。$D=X^\top X-Y^\top Y$ 满足
$$
D'=2(X^\top SX+Y^\top SY),\qquad D\succeq I.
$$
因 $D\preceq X^\top X$，有 $XD^{-1}X^\top\succeq I$。故
$(\log\det D)'=\operatorname{tr}(D^{-1}D')\ge2\operatorname{tr}S\ge2d\gamma+2\delta$。
又 $\det D\le\|X\|_{\rm op}^{2d}$。故列向量方程的演化矩阵增长指数至少为 $\gamma+\delta/d$。按 §7 末段，这与 $W$ 的增长指数为 $\gamma$ 矛盾。

**独立作用。** 取 $d=4,\ Y=e_1 e_1^\top,\ \gamma=1$，给出 8 个秩一测量。令 $s=\pm1,\ r_+=1,\ r_-=2$，遍历 $w\in\{\pm1\}^3$ 中分量乘积为 1 的四个顶点，取
$$
C_s=\begin{pmatrix}2&-s&0\\s&2&0\\0&0&1/2\end{pmatrix},\qquad
X_{s,w}=\binom{1}{r_s w}\binom{1}{C_s^\top w/r_s}^{\!\top}.
$$
所有行的第一对角元为 1，第二、三对角元之和为 4，因此 $Y$ 可行，而 $\operatorname{diag}(0,1,1,0)/4$ 也可行且核范数只有 $1/2$。每个固定 $s$ 下对四行均匀平均得 $\operatorname{diag}(1,C_s)$。反过来，$K$ 要求两组交叉块均为零。记两类中 $r_sw$ 的未归一化加权和为 $u_s$，则 $u_++u_-=0$ 且 $C_+^\top u_++C_-^\top u_-/4=0$。两系数之差可逆，故 $u_+=u_-=0$，每类中均须等权。所有候选矩阵恰为这两个均值的线段。

这条线段的提升不交换，且每个提升的最大特征值重数为 2，故不满足[共同不可约正锥判据](switching.md)。定理 B 也留下一个候选。取 $x_U=x_V=l e_4^\top/\sqrt2$，$l$ 为未占用隐藏方向中的单位向量。此时 $\ell_i(x)=0$，$xJ_p=x/2$，$\operatorname{rank}(Lx)=1=c-2$。但是所有 $X_p$ 的对称部分都是 $\operatorname{diag}(1,2,2,1/2)$，迹为 $11/2>4$。取 $O_d=I$ 即可排除该极限。[脚本的 determinant_example](../checks-indep/q101_local.py)与[输出](../checks-indep/out/q101_local.txt)对该例用整数验算。
