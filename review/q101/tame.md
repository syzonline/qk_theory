# Q101　一般可分双线性测量的全局证书

**定理 G。** 在[初值条件 (I)](flow.md)下，对任意有限可分数据，连续联合流都达到全局核范数间隔方向。这里不缩放各个比较，不假设乘积空间的梯度方向收敛，也不限制余秩。核心工作是从有界的权重和发散的因子中取出一列时刻，在这些时刻，乘积空间的余块不能有超过主方向的谱增长。

[主报告](README.md) · [有界情形](flag.md) · [上界引理](upper-rate.md) · [无界情形](sphere.md) · [候选乘子的熵投影](entropy.md) · [内部选解](interior.md) · [文献定位](../q105/tame.md)

## 1　精确目标与证明分工

给定有限个 $X_i\in\mathbb R^{d\times d}$，假定存在 $G$ 使所有 $\langle G,X_i\rangle\ge1$。对任意固定 $\omega_i>0$，最小化
$$
\mathcal L(W)=\sum_i\omega_i\log(1+e^{-m_i(W)}),\quad
W=[U\ V],\quad G=U^\top V,\quad
m_i(W)=\langle G,X_i\rangle=\tfrac12\langle WJ(X_i),W\rangle ,
\qquad
J(X)=\begin{pmatrix}0&X\\X^\top&0\end{pmatrix}
$$
的负梯度流。令 $w_i=\omega_i/(1+e^{m_i})$，$ds/dt=\sum_iw_i$，
$M=\sum_iw_i X_i/\sum_iw_i$，故 $W'=WJ(M)$。要求 $\Delta=U_0U_0^\top-V_0V_0^\top$ 有 $d$ 个严格正特征值或 $d$ 个严格负特征值。定义 $S=\|W\|_F^2/2$，$m=\min_i m_i$。

**定理。** 记 $\gamma=\lim m/S>0$。则
$$
\boxed{\qquad \liminf_{s\to\infty}\|M(s)\|_{\rm op}=\gamma,\qquad
\lim_{t\to\infty} G(t)/m(t)\in\arg\min_{\langle X_i,G\rangle\ge1}\|G\|_* .\qquad} \tag{1}
$$
结论指出全局性。若最优集有多个点，或选中方向有零测试分差，还要进一步判定实际检索。

**起点。** 权重可整体缩放至 $\min_i\omega_i=1$。由[定理 A §2.1](flow.md)，(I) 给出一侧列 Gram 阵定正下界。该证明中 $1-e^{-\mathcal L}\le\sum_iw_i$ 对这些权重仍成立，故自动进入低损失。采用[一般正权重的方向和梯度对齐证明](entropy.md) §5，亦见[相同论证](unequal-entry.md) §2。一般有限可分行的分差上界可直接取 $\max_i\|X_i\|_{\rm op} S$，最小行的指数尾部给加权均值与 $m$ 之差为 $O(1)$。于是
$$
\frac{W}{\|W\|_F}\to Z,\quad
\frac{G}{S}\to Y,\quad \|Y\|_*=1,\quad \frac mS\to\gamma>0,\qquad
\log\|W\|_F=\gamma s+o(s).
$$
对 $Y=P_0\Sigma Q_0^\top$ 的薄奇异分解，$M$ 的全部聚点满足
$$
\mathcal K=\bigl\{M\in\operatorname{conv}\{X_i:\langle X_i,Y\rangle=\gamma\}:
 MQ_0=\gamma P_0,\ M^\top P_0=\gamma Q_0\bigr\}.
$$
即全部聚点属于这个紧集。故 $\liminf\|M\|_{\rm op}\ge\gamma$。有一列趋于 $\gamma$ 时，取聚点除以 $\gamma$ 就是[全局对偶证书](flow.md) §2.3。以后反设存在 $\kappa>0$ 使
$$
\|M(s)\|_{\rm op}\ge\gamma+\kappa\quad\text{在一整条尾段上成立。} \tag{2}
$$

**证明线索。** 以下位移、距离均在原始因子矩阵的欧氏空间中测量。将 $W$ 看作 $n=2hd$ 维向量，$h$ 为因子行数。在一个半代数图上取移动基点 $P(b)$，令实际轨迹与它的法向差为 $N(b)u$，长度为 $\rho$。要求基点对每个固定半代数条件的真假最终固定。于是图上奇异值的相对尺度有极限，但真实轨迹还有未知的法向运动。

1. 若法向差有界，[有界图命题 2](flag.md)从真实损失推出与 (2) 矛盾的一列时刻。使用辅助变量 $\sqrt{p_i}$ 和有界熵项把能量及其对因子的偏导同时表示为半代数函数，避免对真实权重速度作假定。
2. 若法向差无界，§2 选图时强制排除两种最终稳定的法向行为。§3 给出比较半径的两种情况。[上界引理](upper-rate.md)约束任意更大奇异尺度的瞬时对数增长率，再由[无界法向分析](sphere.md)在 (2) 下推出必有一种已排除的稳定行为。
3. 这就排除 (2)，得到 (1)。实际上整个无界法向分析只为排除一直存在的谱超额服务。若某一列时刻已经给出全局证书，无需再判定轨迹的全部振荡。

**与已有工作的关系。** 本文的选图、法向球、移动能量水平和选半径方法依循 [Ding 预印本，2026 年 12 月，§§2–10](https://arxiv.org/pdf/2612.21513)。其定理 1.1、1.2 假定实解析梯度轨迹在流形内有一个极限点。这里 $\|W\|\to\infty$，简单紧化也不能保证 logistic 损失在新边界实解析。本文只在半代数对象上使用其辅助引理。§2–3 说明几何部分在无穷远的改变，有界能量误差、增长率比较和对数导数估计则须另证。下面的数学论证不依赖该预印本的主定理。

## 2　从任意发散轨迹选择移动基点

对参数 $b\in\mathbb R^k$，用 $\mathfrak q$ 表示一个半代数集合上的超滤子。说 $b(s)\to\mathfrak q$，即对任意固定的半代数集合 $E$，若 $E\in\mathfrak q$ 则整条轨迹的基点在充分晚时都属于 $E$，否则在充分晚时都不属于 $E$。$\mathfrak q$ 称为满维，是指它不包含任何低维集合。沿满维 $\mathfrak q$ 可将任一包含尾段的半代数集合缩到仍包含尾段的开集，因为边界维数较低。称在这些开集上相同的函数为同一个芽。每个实值半代数函数芽都有广义极限，对每个实数作大小比较即可。所有半代数定义允许任意固定实参数。

**选图引理。** 若 $W$ 是 $C^1$ 曲线，$\|W(s)\|\to\infty$ 且 $W(s)/\|W(s)\|\to Z$，存在 $1\le k\le n$、满维 $\mathfrak q$、有界斜率的 $C^3$ 半代数图 $P$ 及 $C^2$ 半代数正交法标架 $N$，使充分晚时有 $C^1$ 坐标
$$
W=P(b)+N(b)u,\quad
DP^\top N=0,\quad N^\top N=I,\qquad b(s)\to\mathfrak q .
$$
对任一非空闭低维半代数集 $Z_0\subset\mathbb R^k$，记 $d_{Z_0}$ 为到它的距离。则
$$
d_{Z_0}(b)\to\infty,\qquad \rho=\|u\|=o(d_{Z_0}(b)).
\tag{3}
$$
若 $\limsup\rho=\infty$，则下述两种行为都不可能。
- **(a)** 存在正半代数芽 $h(b)$ 使 $u/h(b)\to v\ne0$。
- **(b)** 最终 $\rho>0$，$u/\rho$ 收敛，而且 $(b,\rho)$ 对每个固定半代数条件的归属最终固定。

当 $k=n$ 时法标架没有列，取 $\rho=0$。

**证明。** 以下改写 [Ding 命题 3.1](https://arxiv.org/pdf/2612.21513#page=6)，把所有有界距离先放到允许的误差族中。取包含全部尾段的时间超滤子 $\mathfrak u$。对于满足下列两条件的每个半代数开集 $O$ 定义 $r_O(s)=\operatorname{dist}(W(s),O^c)$，条件为 $W\in O$ 沿 $\mathfrak u$ 成立但并非最终成立。定义非负函数的族 $\mathcal I$，成员为沿 $\mathfrak u$ 有界的函数，以及沿 $\mathfrak u$ 由某个 $C r_O$ 控制的函数。由于任意两个函数沿超滤子可以比较，这个族对有限和、常数倍及向下取小封闭，故
$$
D\in\mathcal I,\quad E\notin\mathcal I
\quad\Longrightarrow\quad E\to\infty,\quad D=o(E)\quad\text{沿 }\mathfrak u .
\tag{4}
$$
若对所有满足 $\|Y-W\|\in\mathcal I$ 的任意点族 $Y(s)$ 都有 $Y\in O$ 沿 $\mathfrak u$ 成立，则 $W$ 最终留在 $O$。否则取到补集的最近点就矛盾。下文称此为提升到尾段。

在所有沿 $\mathfrak u$ 有点 $A(s)$ 与 $W$ 相距属于 $\mathcal I$ 的半代数集合中，选维数最小者。一定存在，因为可取整个空间。若没有任何上述开集 $O$，允许误差仍包括一切有界量。若最小维数为零，则 $W$ 的范数属于 $\mathcal I$。为直接排除零维情形，注意可用于定义 $\mathcal I$ 的每个 $r_O$ 都是 $o(\|W\|)$。否则沿 $\mathfrak u$ 有 $r_O\ge c\|W\|$，从而沿 $\mathfrak u$ 有
$\operatorname{dist}(\|W\|Z,O^c)\ge c\|W\|/2$。这个条件只依赖正实数 $\|W\|$，是半代数的，且沿一列趋于无穷的实数成立，故在所有充分大的实数上成立。由方向收敛，$W$ 最终留在 $O$，矛盾。这里使用了 §1 的单位方向极限。

**从最小维数得到相对距离。** 取上面集合的有限个有界斜率图覆盖，允许略去低维余集。具体地，在 $k$ 维光滑胞腔的切空间上用有限个线性投影 $\pi$ 之一，满足 $\|\pi\|\le1$ 且在切空间上最小奇异值至少 $1/2$。可用所有收缩映射的有限 $1/2$ 网逼近每个切空间上的等距映射。在每个满足这两个界的部分，投影的纤维离散，半代数性给出一致有限个原像。将这些原像分支再作 $C^3$ 胞腔分解，留下开域上的图即可。这里及下文使用半代数胞腔分解、选择和闭包的维数性质，参见 [Ding 引理 2.1–2.2](https://arxiv.org/pdf/2612.21513#page=5)。

由最小性可沿 $\mathfrak u$ 取其中一个图 $A=P(b_0)$，$P:D\to\mathbb R^n$，$\pi P=I,\ \|DP\|\le 2$。对任一 $Z_0$ 有
$$
d_{Z_0}(b_0)\notin\mathcal I .
$$
若该距离属于 $\mathcal I$，沿到 $Z_0$ 的最短线段将基点移动至终点或第一次碰到 $\partial D$。图上路长至多是线段长度的两倍，极限点落在 $P(Z_0\cap D)$ 或 $\overline{P(D)}\setminus P(D)$，两者维数都小于 $k$，矛盾。

任取 $\|Y-W\|\in\mathcal I$，则 $\|\pi Y-b_0\|\in\mathcal I$。由 (4) 以及距离函数的 Lipschitz 性，$\pi Y$ 与 $b_0$ 到 $Z_0$ 的距离之比沿 $\mathfrak u$ 趋于一。取 $Z_0=\partial D$（若非空），连接这两个基点的线段全在 $D$，由有界斜率即得 $\|Y-P(\pi Y)\|\in\mathcal I$。对任意半代数集合，沿 $\mathfrak u$ 取包含 $b_0$ 的一侧，删去边界仍包含 $b_0$，并且包含所有上述 $\pi Y$，每个 $Y$ 各沿 $\mathfrak u$ 成立。提升这一开条件到尾段，得到 $\bar b=\pi W\to\mathfrak q$，其中 $\mathfrak q$ 是 $b_0$ 沿 $\mathfrak u$ 给出的满维超滤子。对固定 $R>0,\varepsilon>0$，同样提升
$$
\pi Y\in D,\qquad d_{Z_0}(\pi Y)>R,\qquad
\|Y-P(\pi Y)\|<\varepsilon d_{Z_0}(\pi Y).
$$
故在整条尾段上 $d_{Z_0}(\bar b)\to\infty$ 且 $D_0=\|W-P(\bar b)\|=o(d_{Z_0}(\bar b))$。沿 $\mathfrak u$ 还有 $D_0\in\mathcal I$。

**取正交法向。** 之后可将 $D$ 缩到 $\mathfrak q$ 中的任意开集。在这样的开集上选半代数 $C^2$ 正交法标架 $N$。用下述相对微分界，若 $g$ 半代数，则在去掉一个闭的低维半代数集 $Z_g$ 后有
$$
d_{Z_g}\|Dg\|\le C_g |g| . \tag{5}
$$
可把定义域边界并入 $Z_g$。简证如下。把 $g$ 的非光滑处、零集边界及各 $|\partial_j g/g|$ 的非光滑处与其沿第 $j$ 轴导数的符号区域边界都删去，取闭包并加入原点。对非零比值，选该轴上使比值绝对值不减的一边，行进距离 $d_{Z_g}/2$。若 (5) 不成立，可对任意大 $T$ 半代数地选择这段线使 $|\partial_j g/g|$ 的起始值乘长度大于 $T$。积分后两端 $|g|$ 大值与小值之比超过 $e^T$，与单变量半代数函数的多项式增长矛盾。

令 $\Phi(b,u)=P(b)+N(b)u$。矩阵 $A_0=(DP(\bar b),N(\bar b))$ 及其逆一致有界。对 $DP,N$ 的各分量用 (5)，合并例外集、原点和定义域边界为 $Z_1$。在 $(\bar b,0)$ 周围半径 $K D_0$ 的球中，有
$$
\|D^2P\|+\|DN\|=O(1/d_{Z_1}(\bar b)),\qquad D\Phi=A_0+o(1)
$$
对每个固定 $K$ 成立。取 $K>4\sup\|A_0^{-1}\|$，映射 $w\mapsto w+A_0^{-1}(W-\Phi(w))$ 在该球中压缩且把球送入自身。唯一不动点 $(b,u)$ 距球心至多 $K D_0/2$，$D_0=0$ 时就取球心。$D_0>0$ 时解在球内，由局部逆和唯一性得 $C^1$。在零点处该距离界给出连续性，再用局部逆得 $C^1$。故 $b$ 和 $\bar b$ 最终处在每个固定半代数边界的同一侧，得到 (3)，并有 $\rho\in\mathcal I$。

**排除两种极限。** 设 $\limsup\rho=\infty$。在 (a) 中令 $\tau=h(b)$，由 $\rho/\tau\to\|v\|>0$ 及 $\tau$ 有广义极限可知 $\rho\to\infty$。在 (b) 中对每个固定 $R$ 考虑 $\rho>R$ 也得 $\rho\to\infty$，令 $\tau=\rho$，$v=\lim u/\rho$。两种情形都有
$$
X=P(b)+\tau N(b)v,\qquad \|X-W\|=o(\tau),\qquad \rho\asymp\tau .
$$
由于 $\rho\in\mathcal I$ 且沿 $\mathfrak u$ 也趋于无穷，必有一个定义 $\mathcal I$ 的 $O$ 使 $\rho\le C r_O$ 沿 $\mathfrak u$ 成立。因此对某个 $c>0$ 有 $\operatorname{dist}(X,O^c)>c\tau$ 沿 $\mathfrak u$ 成立。它是关于 $b$ 或 $(b,\rho)$ 的固定半代数条件，两种情形都得到该条件最终成立。从而 $W$ 最终留在 $O$，矛盾。证毕。


## 3　法向距离与半代数尺度

以下只处理 $\limsup\rho=\infty$。若存在正半代数芽 $h$ 有
$$
0<\limsup_s \rho/h(b)<\infty ,
$$
则 $h\to\infty$ 且 $h=o(d_{Z_0})$ 对所有 $Z_0$ 成立。前者用 $h$ 有广义极限及 $\rho$ 无界，后者沿 $\rho/h$ 远离零的一列时刻用 (3)，再用比值有广义极限。这是[球内分析](sphere.md)的情形 A。

否则为情形 B，所有正芽按下式分为两类。
$$
U=\{h:\rho/h(b)\to0\},\qquad
L=\{l:\limsup_s\rho/l(b)=\infty\}.
$$
各类对乘正常数不变，$1\in L$，全部 $d_{Z_0}\in U$。对 $l\in L,h\in U$，由 $l/h$ 有极限，必有 $l=o(h)$。在 $(b,r)$ 空间定义 $\mathfrak p$，由所有包含下述集合之一的半代数集组成。
$$
b\in D'\in\mathfrak q,\qquad l(b)<r<h(b),\qquad l\in L,\quad h\in U . \tag{6}
$$
这里端点须在 $D'$ 有定义，可缩小 $D'$ 使它开且端点连续。任意有限交非空，因有限个下端点的最大者仍远小于所有上端点。对任意半代数集，沿 $r$ 作柱形分解，额外加入 $1,\|b\|$ 两条图。在 $\mathfrak q$ 选定的基底上，取最大下类分界和最小上类分界之间的开带，则该集合或其补集完整包含这条带。故 $\mathfrak p$ 是满维超滤子。沿 $\mathfrak p$ 有
$$
r\to\infty,\quad b\to\mathfrak q,\quad l=o(r),\quad r=o(h)\qquad(l\in L,h\in U). \tag{7}
$$
此时尚不能推出 $(b(s),\rho(s))\to\mathfrak p$，因为 $\limsup\rho/l=\infty$ 容许无穷多次回落。

对 (A) 中的 $(q,a)=(b,h(b))$ 或 (B) 中的 $((b,r),r)$，有以下微分规则。对任意固定半代数标量芽 $g$，
$$
a\|Dg\|\lesssim |g|,\qquad |g|=O(1)\ \Longrightarrow\ a\|Dg\|=o(1).
$$
对另带有界纤维变量 $y$ 的半代数 $g(q,y)$，要求给定偏导半代数且对光滑截面满足链式法则。令 $H=\|D_y g\|$。则有一致界
$$
\begin{aligned}
a\|D_qg\|&\lesssim |g|+H,\\
a\|D_qg\|&\le o(1)(1+H) &&(|g|\le C_0),\\
|D_qg[v]|&\lesssim (1+H)\sum_\nu|D\xi_\nu[v]| &&(|g|\le C_0),\\
|D_qg[v]|&\lesssim H\sum_\nu|D\xi_\nu[v]| &&(g=0)
\end{aligned}\tag{8}
$$
其中 $\xi_\nu$ 是有限个有界 $C^1$ 半代数基底芽。证明见[无界法向 §2.1](sphere.md)及[有界法向 §2.1](flag.md)。具体地，(5) 给出 (A) 的标量界。(B) 中利用 (5) 估计 (6) 两端点在半径 $r/2$ 内的相对变化，得沿 $\mathfrak p$ 每个固定邻域包含这一半径的球，再对任意例外集的补集用此性质。取半代数截面 $y(q)$，对 $g(q,y(q))$ 和截面各分量用标量界可得前两式。若第一式失效，选择使 $(|g|+H)/(a\|D_qg\|)$ 在其下确界加 $1/a$ 之内的截面即可反驳，第二式对每个固定容差选择违反者。对末两式分别以 $1+H$ 或 $H$ 归一化 $D_qg$，在各基向量上逐次选择达到剩余线性形式上确界绝对值至少一半的截面并消元。只需对选出的有限多个截面使用链式法则。这也说明为何 [Ding 引理 4.1、4.2](https://arxiv.org/pdf/2612.21513#page=9) 的这部分证明在 $a\to\infty$ 仍适用。

## 4　选取可比较的下半径

本节只在情形 B 使用。约定两个正芽同阶指比值趋于有限正数。按比值趋零定义严格小于，得全序。

**幂次表示。** 存在固定正的 $C^2$ 半代数芽 $\chi_1,\ldots,\chi_k$，使每个正芽与某个下式中的 $H_\lambda$ 同阶。
$$
H_\lambda(b)=\prod_{\mu=1}^k\chi_\mu(b)^{\lambda_\mu},\qquad
\lambda\in\mathbb Q^k .
$$
对任意联合半代数族 $g(b,\eta)$，当任意实参数 $\eta$ 固定时，全部非零芽 $|g(\cdot,\eta)|$ 合计只有有限多个阶。

**证明。** 这里给出 [Ding 引理 8.1](https://arxiv.org/pdf/2612.21513#page=19) 的半代数版本，以保证幂次可取有理数。写 $b=(b',x)$，投影到 $b'$ 后仍是满维。对较低维数的两条结论同时归纳，零维显然。先说明对任意正芽，可用有限种形式
$$
|A(b',\eta)|\prod_j |x-\theta_j(b',\eta)|^{a_j},\qquad a_j\in\mathbb Q
$$
估计至相同阶，$A,\theta_j$ 联合半代数。对图作无量词描述。固定输入后，输出必是至少一个关于输出变量不恒为零的多项式的根，否则在该点附近全部非恒零多项式的符号不变，无法定义唯一输出。对这个多项式写成若干项 $P_i(b',x,\eta)\,g^i$，最大绝对值项必与另一非零项可比，因各项之和为零。因此 $g$ 的阶由两个系数绝对值之比的有理幂给出。按 $x$ 分解各系数多项式，次数和降次情形有限，可按实部、虚部排序选取半代数根。共轭对的对应因子为 $(x-\theta)^2+\beta^2$，由两项中较大者确定阶。这就得到所需的有限种形式。所有分段的选择对每个固定参数沿 $\mathfrak q$ 均可固定。

若每个中心距离 $|x-\theta(b')|$ 都与某个低维基底芽同阶，则可额外取 $\chi_k=1$。否则取其中无法如此表示的一个距离为 $\chi_k=|x-\theta_0(b')|$。对任意另一中心，$|\theta-\theta_0|$ 或为零，或与 $\chi_k$ 阶严格不同，故 $|x-\theta|$ 的阶由两者中的较大者给出。对低维部分用归纳假设，得到有理幂次表示。满维性允许缩小开集使全部代表为 $C^2$。

对每个共同的中心族 $\theta(b',\eta)$，两个参数的中心差绝对值按归纳假设只有有限多个非零阶。若某个中心距离比另一个严格大阶，则大者与二者的中心差同阶。因此除了至多一个最小阶，所有距离的阶都在这张有限表中。再对 $A$ 用归纳假设，有限乘积所用幂次也只有有限多种。即得第二条。证毕。

**下半径选择。** 给定 $l\in L$ 和有限多个半代数条件 $E(b,r,\lambda,\eta)$，先可固定一个 $\lambda\in\mathbb Q^k$。再给定任意有限组数值参数 $\eta$，则取充分大的常数 $C$，令
$$
h=C H_\lambda\in L,\qquad
\ell_\lambda=D\log h=\sum_\mu \lambda_\mu D\chi_\mu/\chi_\mu .
$$
则 $h>l$ 沿 $\mathfrak q$ 成立，且对每个在所选参数下属于 $\mathfrak p$ 的条件，同时有
$$
E(b,h(b),\lambda,\eta)\ \text{沿 }\mathfrak q\text{ 成立},\qquad
\rho(s)\ge h(b(s))\ \Longrightarrow\
E(b(s),\rho(s),\lambda,\eta)\ \text{在充分晚时成立}. \tag{9}
$$

这是 [Ding 命题 8.2](https://arxiv.org/pdf/2612.21513#page=20) 的选择次序。虽 $H_\lambda$ 只对每个固定有理指数半代数，$\ell_\lambda$ 却对实参数 $\lambda$ 联合半代数。对所有条件同时按 $r$ 作柱形分解，加入 $1,\|b\|$。如 (6) 所述，对每个固定参数组，选定的开带的下端点属于 $L$，上端点属于 $U$。对所有参数，可出现的下端点阶只有有限多个。加入 $l$ 的阶后取最大者，并固定代表它的有理 $\lambda$，同阶性保证 $H_\lambda\in L$。此后对有限组已固定的参数把 $C$ 取大，就可同时超过所有相应下端点和 $l$。上端点远大于任何固定的 $C H_\lambda$，且最终大于实际半径 $\rho$。开带中每个条件取值固定，故得 (9)。

特别地，下半径可能只是一个很大的常数。需要 $1/h$ 很小时，先将容差写入有限多个条件，随后选 $C$。这一步不能预设选出的 $h(b(s))$ 发散。如何控制 $\rho<h(b)$ 的回落及如何由 (9) 得到最终归属，见[无界法向 §5–6](sphere.md)。


## 5　矩形测量、分组 softmax 和有效输入维度

以下推广只需修改主阶归一化与记号。它们在相同可分行上给出同一对最大间隔问题。若最优点不唯一，本定理仍允许不同损失选择不同的点。

### 5.1　损失和时钟

将有限个行指标分成非空组 $I_g$，固定 $\nu_g,c_i>0$。令
$$
B_g=\sum_{i\in I_g}c_i e^{-m_i},\qquad
\mathcal L=\sum_g\nu_g\log(1+B_g),\qquad
w_i=\frac{\omega_i e^{-m_i}}{1+B_g},\qquad \omega_i=\nu_g c_i \quad(i\in I_g).
$$
也可用 $\mathcal L=\sum_i\omega_i e^{-m_i}$，此时 $w_i=\omega_i e^{-m_i}$。每组只有一条比较且 $c_i=1$ 时回到加权 logistic。每个查询的所有负键合为一组、$c_i=1$，就是一个正键与多个负键的 softmax 交叉熵，$m_i$ 是正键减相应负键的分差。这里给定比较特征，未把可训练的值矩阵、读出层或字典纳入状态。

令 $D=1-e^{-\mathcal L},\ f=-\log(e^{\mathcal L}-1),\ R=\sum_i w_i,\ M=\sum_i w_i X_i/R$。仍用 $ds/dt=R$。同比放大损失，令全部 $\nu_g,\omega_i\ge1$。对分组情形，单组不等式
$$
1-(1+B_g)^{-\nu_g}\le \nu_g B_g/(1+B_g),\qquad
(1+B_g)^{\nu_g}\ge1+\nu_g B_g
$$
分别给出 $D\le R$ 和 $f\le m$。指数损失时 $R=\mathcal L\ge D$，$e^{\mathcal L}-1\ge\mathcal L$。两种情形都有
$$
-\nabla\mathcal L=D\nabla f,\qquad m-f=O(1)\quad(\mathcal L\to0).
$$
末式用 $\mathcal L\le\sum_i\omega_i e^{-m_i}$。若需要全程严格的 $f<m$，在开始时将各外权重取到足够大，使所有 $\omega_i>1$ 即可。

**进入低损失。** 在任一有限时间区间上，$\mathcal L$ 不增，$R$ 有界，故流无有限时刻爆炸。取单位间隔可行 $H$，则 $\|RM\|_F\|H\|_F\ge R\ge D$。直接流和 (I) 下的联合流都有 $-\dot{\mathcal L}\ge c\|RM\|_F^2$，于是 $\mathcal L\to0$。这一步涵盖所有上述权重与分组。

**直接流。** 取 $H=G_F$ 即最小 Frobenius 范数可行解。由 $\dot f=\|RM\|_F^2/D\ge\|\dot G\|_F/\|G_F\|_F$，
$$
\|G(t)\|_F\le f(t)\|G_F\|_F+O(1).
$$
除以 $m$ 后每个聚点都可行且范数不超过最优值，由唯一性 $G/m\to G_F$。无需方向收敛的先验假设。

**联合流。** [正权重主阶证明](entropy.md) §5 使用的 $f/S$ 单调性对上述损失逐式成立。其余只须检查两个误差。令 $\pi_i=w_i/R$，有
$$
\pi_i\le C e^{-(m_i-m)},\qquad
(\log w_i)'=-m_i'+O(S e^{-m}) .
$$
第二式中分组分母的对数导数至多为 $\sum_{j\in I_g} c_j e^{-m_j}|m_j'|$，用 $W'=WJ(M)$ 即得。指数损失的误差为零。于是相同的多项式梯度不等式、方差上界及速度导数估计给出 §1 的所有主阶结论。并且
$$
W'=\nabla_W F+\mathcal E,\qquad F=-\log\sum_i\omega_i e^{-m_i},\qquad
\|\mathcal E\|\le C\|W\| e^{-m}.
$$
这是因为各分组分母均为 $1+O(e^{-m})$。故 [有界图](flag.md)、[速率](upper-rate.md)和[球面论证](sphere.md)中的辅助函数、超多项式小的速度误差及精确线性式 $W'=WJ(M)$ 都满足，得到 (1)。[定理 F](face.md) §1 仅用 $D\le R$、$f<m$、$\dot W=D\nabla f$、可行比较行和所述内球。因此其有限时刻判据在上述损失下也成立。由[内部选解定理](interior.md)即可处理等组内球的情形。

### 5.2　矩形版本

对 $X_i,G\in\mathbb R^{d_1\times d_2}$，取 $U\in\mathbb R^{h\times d_1},V\in\mathbb R^{h\times d_2}$，将 (I) 改为
$$
n_+(\Delta)=d_1\quad\text{或}\quad n_-(\Delta)=d_2 . \tag{10}
$$
式 (1) 不变。逐项核对维度如下。

- $J_0=\operatorname{diag}(I_{d_1},-I_{d_2})$，$J(X_i)$ 是相应的非对角对称提升。守恒差仍给出一侧列 Gram 阵的正下界。[锥下界](flag.md)式 (2) 的证明只需将正子空间写成 $\{(x,Tx)\}$，其中 $T:\mathbb R^{d_1}\to\mathbb R^{d_2}$ 是严格压缩映射，或交换两侧。
- 平衡极限的共同左奇异基只涉及两个因子的非零奇异值。$Y=P_0\Sigma Q_0^\top$ 的两组奇异向量有相同列数。归一化、活跃行与对偶判据全部保留。
- 几何部分的维度为 $h(d_1+d_2)$。图上奇异分解允许左右基数不同，Schur 补允许任一剩余维数为零。若 $\|M\|_{\rm op}>0$，提升的正负特征向量仍成 $(v,w),(v,-w)$ 对，$\|v\|=\|w\|$。这正是两种法向分析使用 (10) 的地方。

### 5.3　只对数据看得见的列检查初值

取正交列阵 $P,Q$，分别张成所有 $X_i$ 的列空间之和与行空间之和，维数记 $p,q$。写 $\widetilde X_i=P^\top X_iQ$。因梯度只在这两个空间有分量，$\widetilde U=UP,\ \widetilde V=VQ$ 严格遵循缩小后的方程，$U(I-PP^\top),V(I-QQ^\top)$ 恒定。只须在 $\widetilde U_0,\widetilde V_0$ 上检查 (10)。约化可行域的最小核范数等于原最小值，因为 $G\mapsto P^\top GQ$ 不增核范数，反向嵌入 $Z\mapsto PZQ^\top$ 保持核范数，二者都保持全部训练分差。且
$$
G/m-P(\widetilde U^\top\widetilde V/m)Q^\top=O(m^{-1/2}),
$$
因为投影因子均为 $O(\sqrt m)$。因此原空间乘积也达到全局核范数方向。留在两侧常数列上的交叉项仍可能左右归一化后分差为零的测试。

**投影保留每个最优解的秩。** 对原问题的任一核范数最优解 $A$，由可行性与最优值相同，
$$
\|A\|_*=\|P^\top A Q\|_*\le\|P^\top A\|_*\le\|A\|_* .
$$
在 $A^\top PP^\top A\preceq A^\top A$ 中，按降序排列的特征值逐项不增，且两边特征值的平方根之和相等。故所有特征值相同。取迹得 $\|(I-PP^\top)A\|_F^2=0$。交换投影次序可得 $A(I-QQ^\top)=0$。因而原问题与约化问题的最优集由 $Z\mapsto PZQ^\top$ 一一对应，并保持秩和行、列空间的包含关系。[最大秩定理 H](max-rank.md)也只需在这两个空间上验证初值条件。

对于联合有密度的初值，$h\ge p+q-1$ 使投影后的 (10) 几乎必然成立。$h\ge p+q$ 时拼接矩阵几乎必然满列秩。少一行时投影后的 $\Delta$ 几乎必然非奇异，因为其行列式在从单位阵删一行的例子非零。故正负惯性指数之和为 $p+q-1$，至少一侧达到最大值。该宽度保证 (10)，无需据此断言它是每一份固定训练数据所需的最小宽度。
