# Q101　从参数化梯度流到两种间隔解

**直接流总能到达 Frobenius 方向。联合流需要区分分离、参数方向收敛和核范数全局最优。** 在初值满足下文的不平衡条件 (I) 时，前两步对任意有限可分样本成立。拼接因子满列秩是其特例。第三步由[定理 G](tame.md)在相同 (I) 下普遍成立，[定理 H](max-rank.md)还给出最大秩。本页独立提供余秩一、归一化乘积梯度收敛等较简短的充分条件。[八位精确例子](witness.md)给出真实轨迹，既包含全局选解，也包含对称初值的严格反例。

## 1　记号与定理

给定有限个实 $d\times d$ 矩阵 $X_i$，存在 $H$ 使 $\langle H,X_i\rangle\ge1$。记

$$
m_i=\langle G,X_i\rangle,\quad m=\min_i m_i,\quad
L=\sum_{i=1}^n\log(1+e^{-m_i}),\quad
w_i=(1+e^{m_i})^{-1},\quad F=\sum_i w_i X_i.
$$

平均损失只改变时间单位。此处定理针对无正则、等权、连续时间的梯度流。对八位试点的行取 $H=I$ 即可。对比

$$
\dot G=F,\qquad
G=U^\top V,\quad \dot U=VF^\top,\quad\dot V=UF,\quad
W=[U\ V]\in\mathbb R^{h\times 2d}.
$$

令 $\Delta=U_0U_0^\top-V_0V_0^\top$，记 $n_+,n_-$ 为严格正、严格负特征值的个数。考虑初值条件
$$
\boxed{\quad n_+(\Delta)=d\quad\text{或}\quad n_-(\Delta)=d.\quad} \tag{I}
$$
两个数各自至多为 $d$。若 $W_0$ 满列秩，两者都等于 $d$，因为 $\Delta=W_0\operatorname{diag}(I_d,-I_d)W_0^\top$。条件 (I) 还允许 $d\le h<2d$，例如 $h=d$、$U_0=2I,\ V_0=I$。若 $U_0=V_0$，则 $\Delta=0$，须另行检查。

**高斯初值的宽度。** 对独立非退化高斯初值，$h\ge2d-1$ 恰好保证 (I) 以概率 1 成立。$h\ge2d$ 时拼接矩阵几乎必然满列秩。$h=2d-1$ 时，$\det\Delta$ 是非零多项式，取 $W_0$ 为 $2d$ 维单位阵的前 $2d-1$ 行即可验证。于是两个惯性指数之和几乎必然为 $2d-1$，其中一个必为 $d$。若 $h\le2d-2$，在正负两个坐标块各省去一条坐标轴，从余下坐标轴中任选 $h$ 条作为 $W_0$ 的行。所得 $\Delta$ 非奇异，两个惯性指数都小于 $d$，这个性质在开邻域内保持，因此 (I) 有正概率失败。结合 §2.1，这一宽度针对同一初值对所有可分秩一数据的统一保证。固定一份数据后，所需宽度可能更小。

**定理 A。**

1. 直接流从任意初值出发均有 $L\to0$、$G/m\to G_F$，其中 $G_F$ 为单位间隔下唯一的最小 Frobenius 范数解。
2. 设联合流在某时刻满足 $L<\log2$。则 $L\to0$，存在 $\gamma>0$ 和 $\|Y\|_*=1$ 使
   $$
   S=(\|U\|_F^2+\|V\|_F^2)/2,\quad
   G/S\to Y,\quad m/S\to\gamma,\quad G/m\to Y/\gamma.
   $$
   条件 (I) 自动保证进入上述低损失阶段。只要求 $G_0$ 可逆无法保证。例如 $d=h=1,\ X_1=1,\ U_0=1,\ V_0=-1$ 时，$U=-V$ 保持，$G=-U^2$ 从负侧趋零。
3. 设 $Y=P\Sigma Q^\top$ 为薄奇异值分解，$r=\operatorname{rank}Y$，$I_*=\{i:\langle Y,X_i\rangle=\gamma\}$。定义紧凸集
   $$
   \mathcal K=\{M\in\operatorname{conv}\{X_i:i\in I_*\}:
   MQ=\gamma P,\quad M^\top P=\gamma Q\}.
   $$
   该集非空。$Y/\gamma$ 是全局核范数最优解的**充要条件**为
   $$
   \min_{M\in\mathcal K}\|M\|_{\rm op}\le\gamma. \tag{1}
   $$
   $r=d$ 时自动成立。若初值满足 (I)，下列任一条件也足够。
   - $r=d-1$。
   - $M(t)=F/\sum_i w_i$ 收敛。§3.2 还给出只要求局部积分收敛的版本。
   - 在秩 $r$ 流形的切空间 $\mathcal T_Y$ 上，活跃矩阵的投影足以确定原矩阵，即 $\operatorname{span}\{X_i:i\in I_*\}\cap \mathcal T_Y^\perp=\{0\}$。
   - 进入 §4 的高间隔区域。这个判据不需要预先知道 $Y$。

若全局解唯一，以上条件确定唯一极限。若有多个全局解，定理给出收敛到其中一点。具体点与零极限测试分差的符号需要进一步分析。此处 $M(t)$ 是乘积空间负梯度除以损失导数之和。它与参数空间梯度的方向是两个对象。

## 2　损失、方向和全局证书

### 2.1　不平衡条件使联合流自动分离

记
$$
J(D)=\begin{pmatrix}0&D\\D^\top&0\end{pmatrix},\qquad
J_0=\operatorname{diag}(I,-I).
$$

则 $\dot W=WJ(F)$。$F$ 有界，故解在有限时间存在。写 $W=W_0\Phi$，$\Phi(0)=I$，$\dot\Phi=\Phi J(F)$。反交换关系 $J(F)J_0+J_0J(F)=0$ 给出
$\Phi J_0\Phi^\top=J_0$，也有 $\Phi^\top J_0\Phi=J_0$。因此 $UU^\top-VV^\top=WJ_0W^\top=\Delta$ 全程守恒。

若 $n_+(\Delta)=d$，取 $\Delta$ 第 $d$ 大特征值 $c>0$。由 $UU^\top\succeq\Delta$，矩阵 $UU^\top$ 的第 $d$ 大特征值至少是 $c$，故 $A=U^\top U\succeq cI$。若 $n_-(\Delta)=d$，同理有 $K=V^\top V\succeq cI$，其中 $c$ 取 $-\Delta$ 的第 $d$ 大特征值。类似的不平衡判据已用于[两层线性回归，Min 等定理 1](https://proceedings.mlr.press/v139/min21c/min21c.pdf#page=4)。下文只需两侧中有一侧的下界。若 $W_0^\top W_0\succeq cI$，还可从 $\Phi^\top\Phi$ 的两个主对角块均至少为 $I$ 直接得到 $A,K\succeq cI$。

由原方程 $\dot G=AF+FK$，故 $-\dot L\ge c\|F\|_F^2$。直接流有 $-\dot L=\|F\|_F^2$。另一方面
$$
\|F\|_F\|H\|_F\ \ge\ \langle H,F\rangle\ \ge\ \sum_iw_i
\ \ge\ 1-e^{-L}\ \ge\ c_0 L ,
$$
其中 $c_0=(1-e^{-L(0)})/L(0)>0$，倒数第二步用 $e^{-L}=\prod_i(1-w_i)$。两条流均有 $L=O(1/t)$，从而进入总损失小于 $\log2$ 的阶段。这一步也解释了为什么宽度足够时，非平衡随机初始化能提供对称初始化缺少的条件。

**条件 (I) 的准确范围。** 固定初值，要求对**每一份**有限可分的秩一测量都自动达到零损失，则 (I) 也必要。这个结论允许任意秩一测量，未把测量限制在八位任务的离散集合上。

先证 (I) 等价于 $\ker W_0$ 不含非零向量 $w$ 满足 $w^\top J_0w=0$。若 $n_+(\Delta)=d$，把 $\Delta$ 的正特征子空间经 $W_0^\top$ 映入行空间，得到一个 $d$ 维子空间，$J_0$ 在其上严格正定。该子空间必为 $\{(x,Tx):x\in\mathbb R^d\}$，其中 $\|T\|_{\rm op}<1$。其欧氏正交补 $\{(-T^\top y,y)\}$ 上 $J_0$ 严格负定，故 $\ker W_0$ 也有此性质。另一种符号交换两块即可。反过来，若核中没有非零的零二次型向量，$J_0$ 在核上必为正定或负定。以正定为例，核是定义在某子空间上的严格压缩映射的图像。把映射在定义域的正交补上延为零，就得到包含该核的正定 $d$ 维子空间。其欧氏正交补是行空间中的负定 $d$ 维子空间，经 $W_0^\top$ 取原像基，得 $n_-(\Delta)=d$。负定情形同理。

如果 (I) 不成立，取单位向量 $x,y$ 使 $U_0x=-V_0y$。只用一个测量 $xy^\top$，数据可分，但 $Ux+Vy=0$ 始终保持，因而分差 $-\|Ux\|^2\le0$。这证明必要性。

**即使损失趋零也可能次优。** 当 $d\ge3,\ W_0\ne0$ 且 (I) 不成立，总能构造两个可分秩一测量，使真实联合流损失趋零、乘积梯度方向恒定，极限解核范数却是最优值的两倍。

为此选上述 $x,y$，记 $z=U_0x=-V_0y$，再取单位向量 $\xi\perp x,\ \eta\perp y$，使 $z$ 同时正交于 $U_0\xi,V_0\eta$ 且 $U_0\xi+V_0\eta\ne0$。若至少一个因子满列秩，每边至多两条正交限制，因 $d\ge3$ 可取非零向量，必要时翻转一侧符号以免抵消。若两个因子都缺秩，则分别在其核中重选 $x,y$，此时 $z=0$。因 $W_0\ne0$，仍能使和非零。

取
$$
X_\pm=(\xi\pm\sqrt2 x)(\eta\pm\sqrt2 y)^\top,\qquad
M_0=(X_++X_-)/2=\xi\eta^\top+2xy^\top .
$$
在 $ds=(w_++w_-)dt$ 下先解 $W_s=WJ(M_0)$。有 $Ux=-Vy=e^{-2s}z$，而 $U\xi\pm V\eta=e^{\pm s}(U_0\xi\pm V_0\eta)$，其余正交方向保持常数。故两条分差的差 $2\sqrt2[(U\xi)^\top Vy+(Ux)^\top V\eta]$ 恒为零。权重确实相同，所以这就是真实 logistic 流。每个有限 $s$ 对应有限 $t$，且 $t\to\infty$ 当且仅当 $s\to\infty$。两条分差均渐近于 $e^{2s}\|U_0\xi+V_0\eta\|^2/4$，故损失趋零且 $G/m\to\xi\eta^\top$。矩阵 $xy^\top/2$ 也可行，其核范数 $1/2$ 已达到由 $\|M_0\|_{\rm op}=2$ 给出的下界。

### 2.2　归一化乘积的收敛

使用 [Ji 和 Telgarsky 定理 3.1、4.1](https://arxiv.org/pdf/2006.06657#page=5)。可从首次满足其假设 2.3 的任意时刻重新计时。这里每个分差都是参数的一次或二次齐次多项式，可定义、光滑且梯度局部 Lipschitz，类别标签可都取 $+1$。因此参数方向收敛，负梯度与参数渐近同向。

为核对正间隔和归一化，设 $f=-\log(e^L-1)$、$D=1-e^{-L}$，则 $f\le m$，$m-f$ 有界。后者由 $e^L-1\le Le^L\le ne^{L-m}$ 得到。联合流满足
$$
\dot W=D\nabla f,\qquad
\langle W,\nabla f\rangle=2\sum_iw_i m_i/D\ge2f\qquad(f>0).
$$
于是
$$
\frac d{dt}\frac fS =
\frac D S\left(\|\nabla f\|_F^2-\frac fS\langle W,\nabla f\rangle\right)\ge0
$$
由 Cauchy 不等式。$S$ 必趋于无穷。否则由 $\dot S=2\sum w_i m_i$、$m_i\ge f>0$ 以及有界参数下 $\sum w_i$ 的正下界会有矛盾。$f/S$ 单调有界且为正，故 $m/S\to\gamma>0$，$m\to\infty$、$L\to0$。直接流用 $\|G\|_F$ 代替 $S$，将 Euler 等式中的系数 2 换成 1，得到同样的正归一化间隔。

令 $\widehat W=W/\sqrt S\to[\bar U\ \bar V]$。$UU^\top-VV^\top$ 守恒，所以 $\bar U\bar U^\top=\bar V\bar V^\top$。取共同非零左奇异基 $R$，写 $\bar U=R\Sigma^{1/2}P^\top,\ \bar V=R\Sigma^{1/2}Q^\top$，则 $\operatorname{tr}\Sigma=1$，$Y=\bar U^\top\bar V=P\Sigma Q^\top$。这证明核范数归一化，无须预先假设因子平衡。

### 2.3　参数对齐只确定已占用的奇异子空间

若 $i\notin I_*$，则 $m_i-m$ 至少按 $S$ 线性增长，故 $w_i/\sum w_i\to0$。$M(t)$ 位于紧凸包内，所有聚点只使用活跃行。又
$$
\frac{\langle W,WJ(M(t))\rangle}{\|W\|_F^2}
=\frac{\langle G,M(t)\rangle}{S}\longrightarrow\gamma .
$$

结合参数对齐及 $M(t)$ 有界，得到 $\widehat W(J(M(t))-\gamma I)\to0$。对任何聚点代入薄奇异分解，恰好给出 $\mathcal K$ 的两条等式。因此 $\operatorname{dist}(M(t),\mathcal K)\to0$。直接流同理，$F/\sum w_i$ 的聚点与归一化 $G$ 正平行，由活跃行的非负组合得到 Frobenius 问题 KKT，严格凸性给出 $G_F$。

对联合流，若存在 (1) 中的 $M=\sum p_iX_i$，则乘子 $p_i/\gamma$ 满足核范数对偶约束，目标为 $1/\gamma=\|Y/\gamma\|_*$。反向由严格可行性、凸对偶与等号条件得到。特别地，该证书允许换一组乘子。用一组乘子的算子范数超标来否定全局最优并不充分。选取 $P,Q$ 的正交补后，所有 $M\in\mathcal K$ 都有形式

$$
M=\gamma P Q^\top+P_\perp C Q_\perp^\top . \tag{2}
$$

当 $r=d$ 时没有余块。有限时刻 $G$ 满秩或静态最优解满秩，都不能代替极限的秩条件。

## 3　如何排除非全局的参数方向

取新时间 $ds=(\sum_iw_i)dt$。由于 $W_s=WJ(M)$，$M$ 有界而 $S\to\infty$，必有 $s\to\infty$。由 §2.3，

$$
\frac d{ds}\log\|W\|_F\to\gamma,\qquad
\lim_{s\to\infty}s^{-1}\log\|W\|_F=\gamma . \tag{3}
$$

**线性方程的增长率。** 固定任意有限时刻 $s_0$，令 $\Phi(s_0)=I$、$\Phi_s=\Phi J(M)$，于是 $W(s)=W(s_0)\Phi(s)$。当 $W(s_0)$ 满列秩时，任一行向量解都是 $W$ 各行的固定线性组合。条件 (I) 下仍有以下较弱但足够的结论。存在仅依赖 $s_0$ 和该轨迹的常数 $c_*>0$，使得
$$
\|W(s)\|_{\rm op}\ge c_*\|\Phi(s)\|_{\rm op}
\qquad \text{只要 }\|\Phi(s)\|_{\rm op}>1 . \tag{3a}
$$

由 $W(s_0)J_0W(s_0)^\top=\Delta$，§2.1 中的等价条件在 $s_0$ 仍然成立。故紧集 $\{u:\|u\|=1,\ u^\top J_0u=0\}$ 上 $\|W(s_0)u\|$ 有正的最小值 $c_*$。

再令 $\sigma=\|\Phi\|_{\rm op}>1$，取相应单位左奇异向量 $u$。由 §2.1 的两条守恒关系有 $(\Phi\Phi^\top)J_0(\Phi\Phi^\top)=J_0$，从而 $(\sigma^4-1)u^\top J_0u=0$。将 $W(s_0)\Phi$ 作用于相应右奇异向量，立即得到 (3a)。因此只要能构造一个从固定晚时刻出发、增长指数严格大于 $\gamma$ 的线性解，演化矩阵 $\Phi$ 的算子范数便至少同样快地增长，由 (3a) 与 (3) 矛盾。列向量形式的解使用 $\Phi^\top$，算子范数相同。

### 3.1　余秩一

假设 (1) 不成立，$d-r=1$。式 (2) 的余块是一个标量 $c$。其可能值为紧区间，故全都 $\ge\gamma+\delta$ 或全都 $\le-\gamma-\delta$，其中 $\delta>0$。在固定正交基中，$J(M)$ 有一个共同单位特征向量 $v$，特征值 $\ge\gamma+\delta$，在 $v^\perp$ 上最大特征值 $\le\gamma$。真实系数与这个族的距离趋零。

将线性解写为 $av+b$，$b\perp v$。在锥 $a\ge\|b\|$ 内，足够晚时
$$
a'\ge(\gamma+\delta)a-\epsilon(a+\|b\|),\qquad
D^+\|b\|\le\gamma\|b\|+\epsilon(a+\|b\|).
$$
取 $\epsilon<\delta/4$，锥边界向内，$a$ 至少按 $\gamma+\delta/2$ 的指数增长。取初值 $v$ 即矛盾。这一证明没有要求实际余块收敛。

### 3.2　乘积梯度方向与切空间

若 $M(s)\to M_\infty$，而 $\lambda=\|M_\infty\|_{\rm op}>\gamma$，则对 $J(M_\infty)$ 的最大特征子空间作同样的锥比较。用投影长度代替 $a$，补空间最大特征值严格小于 $\lambda$，同样矛盾。还可放宽到存在 $M_\infty$ 满足

$$
\sup_{0\le v\le1}\left\|\int_s^{s+v}(M(u)-M_\infty)\,du\right\|\longrightarrow0. \tag{4}
$$

此时 $M_\infty\in\mathcal K$，由单位时间平均和凸性可知。每个单位时段从单位阵出发的演化矩阵 $B(v)$ 及其导数一致有界。对 $\int_0^v B(w)J(M(s+w)-M_\infty)\,dw$ 分部积分得到一致 $o(1)$，再用积分方程与 Grönwall 不等式，得单位步演化为 $\exp J(M_\infty)+o(1)$。若 $\lambda>\gamma$，其最大特征子空间上的伸长率为 $e^\lambda$，补空间算子范数严格较小。取投影长度之比至少 1 的同一锥，足够晚时每步保锥且主投影增长率严格大于 $e^\gamma$，与 (3) 矛盾。

秩 $r$ 矩阵流形的切空间为 $\mathcal T_Y=\{PB^\top+DQ^\top\}$。任意两个候选 $M$ 的差都在 $\mathcal T_Y^\perp$，也在活跃矩阵线性张成中。两空间交为零时，$\mathcal K$ 是单点，直接得到 $M(t)$ 收敛。这里无需每个乘子分别收敛。

余秩至少二时，紧凸余块族与算子范数球严格分离仍不足以单独推出增长。见[三段切换构造与非交换正面条件](switching.md)。其中切换系统使用外部权重，不能当成原 logistic 流的反例。

### 3.3　对几乎所有连续比较尺度的无条件推论

固定有限个可分矩阵 $X_i$，把每行换为 $a_iX_i$，$a_i>0$。对 $(a_1,\ldots,a_n)$ 的 Lebesgue 几乎处处，**所有满足 (I) 的初值的联合流**都收敛到相应的某个全局核范数方向。行可以是秩一，可共享查询。无需独立扰动每个矩阵的全部元素。

证明只需对每个秩 $r\ge1$ 和每个非空子集 $B$，在秩 $r$ 的光滑流形上考察映射
$$
G\longmapsto (\langle G,X_i\rangle)_{i\in B}.
$$
由 [Sard 定理](https://web.math.ucsb.edu/~bigelow/books/MilnorDiff.pdf#page=8)，临界值集合为零测集。向量 $(1/a_i)_{i\in B}$ 几乎处处是正则值，且只有有限个 $r,B$。对任何单位分差归一化极限取其秩和活跃集合，此映射的导数满行秩，故切空间投影后的活跃行线性无关，§3.2 适用。

这个推论改变了分差的相对尺度。原分层抽样的尺度向量恒为 $\mathbf1$，没有绝对连续性。把每项损失**乘权**也不会改变各硬间隔右端，不能借此调用 Sard 推论。即使扰动趋零，也须另证时间极限和扰动极限可交换。

## 4　一个有限时刻可用的充分条件

设 $d\ge2$。定义 $\gamma_{\le j}=\max_{\|Z\|_*\le1,\ \operatorname{rank}Z\le j}\min_i\langle Z,X_i\rangle$。若初值满足 (I)，在某时刻
$$
L<\log 2,\qquad f/S>\gamma_{\le d-2} ,
$$
则归一化极限秩至少 $d-1$，由定理 A 得全局最优。若只知低损失，可将右侧换成 $\gamma_{\le d-1}$，无须 (I)。证明是 $f/S$ 单调且趋于 $\gamma$。若所有核范数最优解秩均超过相应的 $j$，由紧性可知 $\gamma_{\le j}$ 严格小于全局最大间隔。取 $h\ge d$ 和任一平衡的全局解因子，放大两因子后 $f/S$ 趋于全局最大间隔。充分大的有限放大与小扰动给出一个非空开集。要满足 (I)，可在共同左奇异基中把 $U$ 的非零奇异值略增，并沿正交补添加任意小的奇异值直至秩为 $d$，保持 $V$ 不动。

**不用求解低秩非凸问题的界。** 若已知满秩解 $G_*$ 和[局部定理式 (3)](local.md)中 $\sigma>0$ 的证书，设 $n_*=\|G_*\|_*$、$\Delta_j=\sum_{\ell>j}s_\ell(G_*)^2$，奇异值降序。任意秩至多 $j$ 的单位间隔可行矩阵 $Z$ 满足
$$
\sigma^2\Delta_j\le \sigma^2\|Z-G_*\|_F^2
\le\rho\|Z\|_*(\|Z\|_*-n_*).
$$
首个不等式可将 $Z-G_*$ 限制到 $Z$ 的核上，由最小奇异值平方和界得到。因此
$$
\gamma_{\le j}\le
\frac{2}{n_*+\sqrt{n_*^2+4\sigma^2\Delta_j/\rho}} .
$$
该阈值不依赖未知极限秩，但可能很保守。[低秩代价证书](gap.md)利用反对称代价、相对对称偏差和逐行非负的松弛量给出更强的阈值。对原试点 $k=1,2,4$ 的 32 个种子，[有限轨迹验证](validation.md)已对原始随机、白化以及宽度 16 和 32 的对称初值逐条证明联合流进入上述区域。含平局端点的线段另用[定理 F](face.md)。各档与初值的覆盖情况见[验证汇总](README.md)。

## 5　结论如何接到误选数

若 $G/m\to H$，则所有在 $H$ 上非零的有限集测试分差最终固定为相同符号。若 $H$ 上有 $e$ 个严格负值和 $b$ 个零值，充分晚时严格误选数介于 $e$ 和 $e+b$。多解时要对可能选中的极限取范围。故[风险报告](risk.md)直接刻画静态最大间隔解，在满足本页选解条件且无平局时也刻画流的充分晚期错误。对[精确三流例子](witness.md)，可继续计算平局的次主阶并把区间收缩为单个数。单独的参数 KKT、损失趋零、有限时刻满秩或一次大进度积分都不足以完成这条推理。

原试点 $k=1,2$ 的四个核范数平局各自对应两条活跃训练约束之差。[活跃乘子比值](gap.md)证明其未归一化分差都收敛到严格正数。结合逐条选解，四种初始化各自在这两档的充分晚期联合流严格误选总数分别为 $1404,368$，直接流分别为 $328,28$。这些数字不含出现时间。[有限进度证书](checkpoints.md)另行判定了误选出现、消失和重叠的情形。
