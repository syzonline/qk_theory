# Q101　每个介于 0 和 1 之间的方向收敛指数都能出现

**结论。** 任给 $0<\kappa<1$，用四条 $2\times2$ 秩一比较即可使直接流和联合流具有相同且唯一的满秩最优方向 $I$，但从同一个初始乘积出发，角度分别按 $a^{-1}$ 和 $a^{-\kappa}$ 衰减。这里 $a=\operatorname{tr}G/2$ 是训练进度。联合流的首项系数严格为正，在因子初值的一个开集上成立。下文给出这个开集和系数的显式上下界，说明[一般速率定理](rates.md)的慢指数能够取到。

本例使用有限个实秩一测量。它检验一般理论的速率边界，没有把任意指定的指数归给原八位抽样分布。

## 1　四条训练比较

记
$$
D=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\quad
B=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
R=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
p=\sqrt\kappa,\quad q=\sqrt{1-\kappa},\quad \eta=\sqrt2\,q.
$$
取互相正交的两个方向 $A=pB-qR,\ Z=qB+pR$，令
$$
X_{\sigma\tau}=\tfrac12(I+\sigma\eta D+\tau A),
\qquad \sigma,\tau\in\{-1,1\}.
$$
每行迹为 1，行列式为 $(1-\eta^2-p^2+q^2)/4=0$。给每个 $X_{\sigma\tau}$ 权重 $1/2$ 求和得 $I$。这给出两种单位分差问题在 $I$ 的严格正 KKT 乘子。$F$ 的唯一性来自严格凸性。对 $N$，任何最优解均须四行取等，且核范数等于迹。前者给出 $G\in I+\mathbb R Z$，后者要求 $G$ 对称半正定。由于 $p>0$，只能取 $G=I$。

在[速率定理](rates.md)的记号下，正交极因子和正定因子均为 $I$，活跃行张成 $\operatorname{span}\{I,D,A\}$，正交补为 $\mathbb R Z$。Sylvester 算子 $\mathcal L(H)=IH+HI=2H$，故
$$
\frac{\langle\operatorname{skew} Z,\mathcal L^{-1}\operatorname{skew} Z\rangle}
{\langle Z,\mathcal L^{-1}Z\rangle}=p^2=\kappa .
$$

## 2　开集内的联合流

采用[定理 A](flow.md)的等权 logistic 总损失与连续梯度流。写
$$
G=U^\top V=aI+dD+wA+eZ=aI+dD+bB+cR,\quad
b=pw+qe,\quad c=-qw+pe,\qquad z=e/a .
$$
四条训练分差是 $a+\sigma\eta d+\tau w$。它们看不见 $e$。设宽度 $h\ge2$，记守恒量 $\Delta=UU^\top-VV^\top$、$\beta=\|\Delta\|_{\rm op}$，置 $r=\min(\kappa,1-\kappa)$、$\epsilon=r/10000$。下标 0 表示初值。

**定理。** 若
$$
a_0>64/r,\quad 0<z_0<\epsilon,\quad
\beta/e_0<\epsilon,\qquad |w_0|<8z_0,\quad \eta^2|d_0|<8z_0, \tag{1}
$$
则 $a$ 严格递增到无穷，且
$$
\boxed{\quad a^\kappa(G/a-I)\ \longrightarrow\ C_* Z,\quad C_*>0.\quad} \tag{2}
$$
对每个 $a\ge a_0$，有
$$
\left|\log\frac{a^\kappa z(a)}{a_0^\kappa z_0}\right|
\le \frac4{a_0}+\frac{800z_0}{\kappa}
+\frac{800\beta}{(1-\kappa)e_0}. \tag{3}
$$
左端分子可换成 $C_*$。因而初值决定的首项不会在后续演化中消失。

**开集非空。** (1) 全为严格不等式。取 $G_0=a_0I+e_0 Z$，其中 $e_0>0$，$a_0$ 充分大。按奇异值分解 $G_0=L_0\Sigma R_0^\top$ 取 $U_0=\Sigma^{1/2}L_0^\top,\ V_0=\Sigma^{1/2}R_0^\top$，不足 $h$ 行时补零。此时 $\beta=0$，满足 (1)。当 $h\ge4$ 时还允许拼接初值满列秩。任选 $0<\rho<\epsilon e_0$，取 $W_0=[U_0\ V_0]$ 使
$$
W_0^\top W_0=H_0=
\begin{pmatrix}
(G_0G_0^\top+\rho^2I)^{1/2} & G_0\\
G_0^\top &(G_0^\top G_0+\rho^2I)^{1/2}
\end{pmatrix}.
$$
在 $G_0$ 奇异基中，每个二维块的两个特征值为 $\sqrt{\sigma^2+\rho^2}\pm\sigma>0$。令 $J_0=\operatorname{diag}(I,-I)$，则 $H_0 J_0 H_0=\rho^2 J_0$。故 $\Delta^2 W_0=\rho^2 W_0$，而 $\Delta$ 在 $W_0$ 列空间的正交补上为零，得到 $\beta=\rho$。该构造只用于给出初值开集中的一点，证明允许任意满足 (1) 的邻近初值。

**一般随机初值。** 只问指数时不需要晚期初值 (1)。对 $h\ge3$ 的任意绝对连续因子初值，[定理 A 的条件 (I)](flow.md) 几乎必然成立。二维非零归一化乘积极限至多损失一秩，故定理 A 给出全局最优方向 $I$，再由[定理 S](rates.md) 得到联合流指数几乎必然是 $\kappa$。直接流由同文 §6 有 $G-aI=O(1)$，且在同一初始乘积上有 $e=e_0$。因 $e_0=0$ 是非平凡多项式的零点集，直接流指数几乎必然为 1。下文对 (1) 的证明独立给出全程控制和首项大小。

### 2.1　控制可见分量

以下证明只在
$$
a\ge a_0,\qquad e\ge e_0,\qquad 0<z\le z_0,\qquad
|w|\le8z,\quad \eta^2 |d|\le8z \tag{4}
$$
上作估计，再证明轨道不会离开。令 $g_{\sigma\tau}=(1+\exp(a+\sigma\eta d+\tau w))^{-1}$，则
$$
F=\sum_{\sigma,\tau}g_{\sigma\tau}X_{\sigma\tau}
=f(I+\Psi),\qquad f=\tfrac12\sum g_{\sigma\tau}>0,\quad
\Psi=-\ell D-vA .
$$
此处 $f$ 仅表示梯度中 $I$ 的系数。$v$ 是 $-\tau$ 按 $g$ 加权的均值，$\ell$ 是 $-\eta\sigma$ 的加权均值。固定 $\sigma$，两项给出的 $v$ 为
$$
\frac{\sinh w}{\cosh w+\exp(-a-\sigma\eta d)}.
$$
由 (4)，$|w|,|\eta d|\le1$，$a\ge4$。分母小于 2，故 $v$ 与 $w$ 同号，$|w|/2\le|v|\le |w|$。交换两个符号可知 $\ell$ 与 $d$ 同号，$\eta^2|d|/2\le|\ell|\le\eta^2|d|$。特别地 $\|\Psi\|_{\rm op}\le20z$。

### 2.2　把因子的影响保留到一阶

本段范数均取算子范数。记 $S=dD+bB$、$M=G-aI$、$L=U^\top U$、$K=V^\top V$。由 (4)，$|b|/a,|c|/a\le(1+8/a)z$，$|d|/a\le z/16$，所以 $\|S\|\le2az,\ \|M\|\le3az$。由
$$
L^2=GG^\top+U^\top\Delta U,\qquad
K^2=G^\top G-V^\top\Delta V
$$
知 $\|L\|,\|K\|\le\|G\|+\beta<2a$。于是
$$
\|L^2-(aI+S)^2\|\le13a^2z^2+2a\beta,\qquad
\|L-(aI+S)\|\le26az^2+4\beta .
$$
第一式展开后只剩 $MM^\top-S^2+U^\top\Delta U$。第二式用 $L\succeq0$、$aI+S\succeq aI/2$。对 $LH+H(aI+S)=E$ 取 $H=\int_0^\infty e^{-tL} E e^{-t(aI+S)}\,dt$ 即得。$K$ 有同样的界。

令 $\Gamma=z^2+\beta/a$。将上述结果代入 $\dot G=LF+FK$ 得
$$
\left\|\frac{\dot G}{2af} -I-S/a-\Psi\right\|
\le40z^2+(26z^2+4\beta/a)(1+20z)\le100\Gamma .
$$
由于 $S,\Psi$ 无迹，$\dot a/(2af)=1+\theta$，$|\theta|\le100\Gamma<1/4$。故可改用 $a$ 为时间。因 $\|I+S/a+\Psi\|\le2$，除以 $1+\theta$ 后的误差至多 $400\Gamma$。在 $D,A,Z$ 上提取系数时，每个系数的绝对误差不超过该算子范数。以下撇号对 $a$ 求导，
$$
\begin{aligned}
d'&=-\ell+d/a+R_d,\\
w'&=-v+pb/a+R_w,\\
e'&=qb/a+R_e,\qquad |R_d|,|R_w|,|R_e|\le400\Gamma .
\end{aligned} \tag{5}
$$
这里可见慢指数的来源。梯度对 $Z$ 的投影恒为零，但实际乘积更新中有 $S/a$。它投到 $Z$ 后是 $q b/a=q^2e/a+pq w/a$，让未归一化的 $e$ 继续增长。

### 2.3　保持估计并证明首项非零

由 $|pq|\le1/2$ 及 (4)–(5)，有
$$
\left|a e'/e-q^2\right|\le 4/a+400(z+\beta/e)<r/4. \tag{6}
$$
从而 $e$ 递增，$z$ 递减，且 $|z'|\le z/a$。当 $|w|=8z$，有 $(|w|)'\le-4z+2z+400\Gamma<-z$，而 $(8z)'\ge-8z/a>-z$。当 $|d|=8z/\eta^2$，有 $(|d|)'\le-4z+z/16+400\Gamma<-z$，而 $(8z/\eta^2)'\ge-z/16$。故不可能首次离开 (4)。若 $a$ 有界，(4) 保证所有分差有界，$f$ 有正下界，和 $\dot a\ge af$ 矛盾。原参数方程的系数有界，解在任意有限时间存在，故 $a\to\infty$。

由 (6) 积分，
$$
e(a)\ge e_0(a/a_0)^{(1-\kappa)/2},\qquad
z(a)\le z_0(a/a_0)^{-\kappa/2}.
$$
式 (6) 的左端正是 $\left|d\log(a^\kappa z)/d\log a\right|$。将上两式代入其右端，在 $[a_0,\infty)$ 上对 $d\log a$ 积分即得 (3)。所以 $\log(a^\kappa z)$ 有有限极限，$C_*$ 严格为正。由 $w,d=O(z)$ 得 (2)。

## 3　直接流、方向角与训练时间

直接流从相同的 $G_0$ 出发，$\dot G=F$，故
$$
e=e_0,\qquad d'=-\ell,\qquad w'=-v.
$$
$|d|,|w|$ 都不增，沿用 §2.1 得到它们关于 $a$ 指数下降。所以 $a(G/a-I)\to e_0 Z$。记 $\theta_G$ 为 $G$ 与 $I$ 的 Frobenius 夹角，则
$$
\tan\theta_G=\frac{\sqrt{e^2+w^2+d^2}}{a}
\sim
\begin{cases}
e_0/a & \text{直接流},\\
C_*a^{-\kappa} & \text{联合流}.
\end{cases}
$$
两条流的最小训练分差都为 $m=a-\eta|d|-|w|$。在 $G/a$ 中把 $a$ 换成 $m$，首项极限保持不变。进一步，两条流各自对应的归一化间隔满足
$$
1-\frac{\sqrt2\,m}{\|G_{\rm direct}\|_F}
\sim\frac{e_0^2}{2a^2},\qquad
1-\frac{2m}{\|G_{\rm joint}\|_*}
\sim\frac{\kappa C_*^2}{2a^{2\kappa}} .
$$
分别用各自的 $m$ 和 $a$。直接流代入 $\|G\|_F^2=2(a^2+d^2+w^2+e^2)$ 即得。联合流在 $a$ 充分大时行列式为正，于是 $\|G\|_*^2=\|G\|_F^2+2\det G=4(a^2+c^2)$。此时 $c/a\sim p C_*a^{-\kappa}$，而 $1-m/a=O(a^{-1-\kappa})=o(a^{-2\kappa})$，给出上式。

按 logistic 总损失的原时间 $t$，两者均有 $f\sim2e^{-a}$。直接流 $\dot a=f$，联合流 $\dot a\sim2af$，分别得到 $t\sim e^a/2$ 与 $t\sim e^a/(4a)$。因此方向角关于原时间的主阶分别是 $(\log t)^{-1}$ 与 $(\log t)^{-\kappa}$。

[有理数检查](../checks-indep/q101_slow.py)和[输出](../checks-indep/out/q101_slow.txt)核对了估计常数，并给出若干 $\kappa$ 下适用于所有后续进度的系数区间。这些区间直接来自 (3)，不需要对极小的 logistic 权重做浮点积分。
