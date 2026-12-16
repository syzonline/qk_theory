# Q101　临界半样本的逐列滤波估计

[岭正则证明](ridge.md)式 (6) 可在 $\eta\le\beta\le1$ 中加强到
$$
\boxed{\qquad
\max_i\|J_i P B\|_2\le\widetilde O(\sqrt{p\beta}),\qquad
\|Q B\|_\infty\le\widetilde O(1/\sqrt\beta).
\qquad}\tag{1}
$$
本篇中 $\eta=p^{-1+\varepsilon}$，$0<\varepsilon\le1/2$ 固定，$\beta$ 可以是这个区间中的任一预定序列。固定多项式个 $\beta$ 也可同时用。概率均针对[岭正则证明 §1](ridge.md)的联合抽样。对每个固定 $D>0$，可使下述概率至少为 $1-p^{-D}$，其中常数和对数幂可依赖 $D$。$\widetilde O$ 只略去对数幂和常数。

## 1　符号和参数

沿用该文的半样本 $S$、设计矩阵 $A=A_S$、带符号表示 $\sigma_e=\operatorname{sgn}v_e$（$e\in S$），以及
$$
v=K^{1/2}g,\quad K=R(\eta)\ \text{或}\ \eta R(\eta)^2,\quad R(z)=z(z^2I+AA^\top)^{-1},\quad
P=\beta^2(\beta^2I+A^\top A)^{-1},\quad
Q=(\beta^2I+AA^\top)^{-1}A .
$$
$J_i$ 为目标列 $i$ 的位置投影，$U_l$ 为输入行 $l$ 的位置投影。两者都在去掉对角后的坐标空间中定义。$E_i$ 为半样本中和 $i$ 相接的边集，$F_e=t_e(E_{ij}+E_{ji})$ 对 $e=(i,j)$，右侧 $E_{ij}$ 为矩阵单位。置
$$
B_0=\sum_{e\in S}F_e,\qquad
B_1=\sum_{e\in S}(|v_e|-\mu_e)F_e,\qquad
B_2=\sum_{e\in S}(\mu_e-\bar\mu)F_e
$$
其中 $\mu_e=\mathbb E_g |v_e|$，$\bar k=\operatorname{tr}(K)/|S|$，$\bar\mu=\sqrt{2\bar k/\pi}$，$g$ 为给定设计后的独立标准高斯。对 $K=R(\eta)$ 时可取产生同一条件分布的其他线性高斯表示。于是岭正则证明中的 $D=\bar\mu B_0+B_1+B_2$。由逐行围绕共同值的误差和重数平方和界，
$$
\max_i\|J_i B_2\|_2\le\widetilde O(1),\qquad
\bar\mu\asymp1 .
$$
两个协方差均由[正则逆矩阵引理](resolvent.md)式 (3)、(5) 给出 $K_{ee}\ge c$、$\max_i\|K_{E_i,E_i}\|_{\rm op}\le C$、$\max_e|\mu_e-\bar\mu|\le\widetilde O(p^{-1/2})$。所引引理的概率可取任意高的多项式精度。图计数用对数幂余量，符号矩阵估计使用 $\lceil\log^3p\rceil$ 阶矩，矩形符号阵的失效概率指数小，取并集仅含多项式个网点、行与顶点。

式 (1) 要对 $B=B_0,B_1$ 证明。这里先把 $B_0$ 中的共同乘子留到估计之后，以保持 $B_0$ 给定图和端点符号后确定。

**删目标的版本。** 全部滤波界也允许预先删去一个目标和它的入射行，保留全部输入。涉及的列、顶点、边均按剩余集合计，$B_0,B_1,B_2$ 只遍历剩余边，$H$ 在缺失列补零。§2.2 再删一个目标，§2.3 再删一行。所用部分迹、块范数和图界对这两类操作的适用性见[重抽估计 §1](promotion.md)。每个剩余顶点的度数仍为 $4p+\widetilde O(\sqrt p)$，$A$ 对输入翻转仍然分布不变。涉及组内对角和的等式需要保留相应的和为零条件，以下 (4a) 没有这一条件。

取独立公平符号 $x_l$，令 $X=\sum_l x_l U_l$。条件于图、端点符号和 $g$，用 $AX$ 替换 $A$ 不改变分布，用 $K^{1/2}g$ 的条件表示时 $v,\sigma|_S,B$ 不变，$P,Q$ 变为 $XPX,QX$。因此可对 $PXB,QXB$ 证明 (1)。$X$ 与 $J_i$ 交换。

## 2　逐列估计

### 2.1　$B_1$ 的中心化

由[岭正则证明 §3.1](ridge.md)对 $U_l B_1$ 的高斯集中及输入翻转，对每个固定矩阵 $C$ 等于 $P$ 或 $Q$，同时有
$$
|(CX B_1)_r|\le\widetilde O(\|C_{r,:}\|_2)
$$
对全部行成立。这里先给定 $A$，$C$ 随之固定。改用下列行平方和上界，
$$
\operatorname{tr}(J_iP^2J_i)\le\operatorname{tr}(J_iPJ_i)\le C p\beta,
\qquad (QQ^\top)_{ee}\le[(\beta^2I+AA^\top)^{-1}]_{ee}
      =R(\beta)_{ee}/\beta\le C/\beta .
$$
两式分别来自[正则逆矩阵引理式 (1)](resolvent.md) 的目标部分迹和行对角界。这给出 $B_1$ 的 (1)。

### 2.2　$B_0$ 的逐列估计

令 $b=XB_0$。固定目标列 $i$，记 $E=E_i$，$P_-$ 为删去全部 $E$ 行后定义的 $P$，$y=P_-(I-J_i)b$。沿用[岭正则证明 §3.2](ridge.md)在其余目标上先作输入翻转、再条件于其余行的估计，有
$$
\|y\|_2\le\widetilde O(p\sqrt\beta),\qquad
\|A_E y\|_2\le\widetilde O(\sqrt{p\beta}),\qquad J_i y=0 .
$$
该步只用删去一个目标和相应行后的输入块界，故对这里的 $\beta$ 成立。尤其在给定图、$t,x$ 及 $E$ 外的行时，$y$ 与 $E$ 行的输入符号独立。

记 $C_i=A_E|_{\mathrm{im} J_i}$。由[正则逆矩阵引理 §4.1](resolvent.md)，在 $z=\beta$ 时
$$
\beta^2 I+A_E P_- A_E^\top=\beta W+C_i C_i^\top,\qquad
W=\beta I+X_i^\top X_i,\qquad
cI\preceq W\preceq C I,\quad cI\preceq C_i^\top C_i\preceq C I .
$$
这里 $X_i$ 是该文丢掉目标 $i$ 后由其余目标形成的矩阵，与输入符号翻转 $X$ 无关。$P_-$ 在目标 $i$ 上为恒等。因而 Woodbury 恒等式给出
$$
\begin{aligned}
J_i P(I-J_i)b
 &=-C_i^\top(\beta W+C_i C_i^\top)^{-1}A_E y,\\
C_i^\top(\beta W+C_i C_i^\top)^{-1}
 &=(\beta I+C_i^\top W^{-1} C_i)^{-1}C_i^\top W^{-1}.
\end{aligned}
$$
右端第二行算子范数为 $O(1)$。又由该文式 (5) 的目标块界，$\|J_i P J_i b\|\le C\beta\|J_i b\|\le C'\beta\sqrt p$。两部分相加即为 (1) 第一项。

### 2.3　$B_0$ 的单行估计

删去行 $e=(i,j)$ 后记矩阵为 $P_{-e}$，令 $y_e=P_{-e}b$。给定图、$t,x$ 以及其余行，用符号和尾界得到
$$
|A_e y_e|\le\widetilde O(p^{-1/2})(\|J_i y_e\|+\|J_j y_e\|) .
$$
由[正则逆矩阵引理 §4.1](resolvent.md)的删一行版本，$P_{-e}$ 在任一目标块上的压缩范数至多 $C\beta$，任意两目标的交叉块也由半正定性满足同一界。又 $\|A_e\|\le2$，于是
$$
\begin{aligned}
J_i(Pb-y_e)&=-J_i P_{-e} A_e^\top
       [ (\beta^2 I+AA^\top)^{-1}]_{ee}\, A_e y_e,\\
\|J_i(Pb-y_e)\|+\|J_j(Pb-y_e)\|
 &\le C\beta\cdot(C'/\beta)\, |A_e y_e|.
\end{aligned}
$$
故代回时的系数仅为 $\widetilde O(p^{-1/2})$，与 $\beta$ 无关。用 §2.2 及吸收得到 $|A_e y_e|\le\widetilde O(\sqrt\beta)$。乘上相同行逆矩阵的对角元就是 $(Qb)_e$，证得 (1)。

## 3　小高斯坐标的计数

[正则逆矩阵引理](resolvent.md)给出条件于 $A$ 后，任一 $E_i$ 中的 $v_e$ 均为中心高斯，方差有固定正下界，协方差算子范数有固定上界。于是以趋于 1 的概率，同时对所有顶点和所有 $0<u\le1$ 有
$$
\#\{e\in E_i: |v_e|\le u\}\ \le\ C(pu+\log p).\tag{2}
$$
以下给出所需的高斯乘积不等式证明。

设 $X_l=a_l^\top g$，其中 $g$ 是标准高斯，$\|a_l\|=1$，$\|\sum_l a_l a_l^\top\|_{\rm op}\le K$。对正的有界光滑函数 $f_l$，先假定有正常数下界，用 $P_t f(x)=\mathbb E f(x+\sqrt t\,g_1)$ 记一维热半群，取
$$
u(t,x)=\prod_l [(P_{1-t} f_l^K)(a_l^\top x)]^{1/K}.
$$
设 $d_l$ 为各一维因子的对数导数，则
$$
\frac{(\partial_t+\Delta/2)u}{u}
=\frac12\left(\big\|\sum_l d_l a_l\big\|^2-K\sum_l d_l^2\right)\le0 .
$$
因此 $\mathbb E u(t,\sqrt t\,g)$ 不增，取两个端点得到
$\mathbb E\prod_l f_l(X_l)\le\prod_l(\mathbb E f_l(g_1)^K)^{1/K}$。用于正阶梯函数时可以高斯卷积逼近再用有界收敛。对 $v_e$ 除以标准差，归一化后协方差算子范数仍有固定上界 $K$。把上式用于 $\exp(\mathbf 1_{|v_e|\le u}/K)$，便得计数 $N_i(u)$ 的指数矩
$$
\mathbb E_g\exp(N_i(u)/K)\le \exp(Cpu).
$$
取足够大的常数作 Chernoff 界，对顶点及 $p^{-1}\le u\le 1$ 的二进制网取并集，再用单调性推广即可。$u<p^{-1}$ 时用 $u=p^{-1}$ 的界。

## 4　带符号的辅助对角项

对 $B=B_0,B_1$ 有
$$
\boxed{\quad
\max_i\left|\sum_{e\in E_i}\sigma_e(QB)_e\right|
  \le\widetilde O(\sqrt{p/\beta}).
\quad}\tag{3}
$$
这里 $\sigma_e$ 和 $B_1$ 使用同一个 $v$。以下不拆开这一依赖。

### 4.1　两个高斯块的混合形式

设 $x=Ag,y=Cg$ 为同一标准高斯向量的两个线性像，维数至多 $p^{C_0}$。本小节的 $A$ 仅为局部记号。要求 $\|A\|_{\rm op}+\|C\|_{\rm op}\le C_0$ 且 $A$ 的各行 $a_i^\top$ 长度至少 $c_0>0$。允许两块有相同的坐标。记 $d(g)=|y|-\mathbb E|y|$。对任意固定矩阵 $F$，以任意高多项式概率，
$$
|f(g)|\le\widetilde O(\|F\|_F),\qquad
f(g)=\operatorname{sgn}(x)^\top Fd(g).\tag{3a}
$$
证明时令 $q=\lceil C_1\log p\rceil$。对任意 $w$，由 §3 的乘积不等式，
$$
\mathbb E e^{\lambda w^\top\operatorname{sgn}(x)}\le e^{C_2\lambda^2\|w\|^2},
\qquad
\|w^\top\operatorname{sgn}(x)\|_{L^q}\le C_3\sqrt q\|w\|.
$$
各因子只用对称符号的一维指数矩。$w^\top d$ 有同一矩界，由高斯 Lipschitz 集中即得。

令 $f_t(u)=\mathbb E_Z f(u+\sqrt t Z)$，$Z$ 为独立标准高斯，$0<t\le1$，取 $U\sim N(0,(1-t)I)$ 与 $Z$ 独立。关键界为
$$
\big\|\|\nabla f_t(U)\|\big\|_{L^q}\le C\sqrt{q/t}\,\|F\|_F .\tag{3b}
$$
把 $g=U+\sqrt t Z$。对 $d$ 微分的部分为
$C^\top\mathbb E[\operatorname{diag}(\operatorname{sgn} y)F^\top\operatorname{sgn}(x)\mid U]$。由上一段的矩界，逐坐标估计再对平方和用 $L^{q/2}$ 三角不等式，其 $L^q$ 范数至多 $C'\sqrt q\|F\|_F$。对符号微分的部分是 $A^\top w$，其中
$$
w_i=\frac{2e^{- (a_i^\top U)^2/(2t\|a_i\|^2)}}{\sqrt{2\pi t}\|a_i\|}
       \ \mathbb E[(F d(g))_i\mid U,\ a_i^\top g=0].
$$
沿 $a_i$ 的方向对一维高斯密度分部积分即可看到这个跳跃项，使用了 $d$ 连续。给定 $U$，超平面上的条件分布由把 $g$ 正交投影到 $a_i^\perp$ 得到。投影前后 $d$ 的欧氏距离至多 $C_0|a_i^\top g|/\|a_i\|$。因此上式的条件期望作为 $U$ 的函数，其 $L^q$ 范数至多 $C'\sqrt q\|F_{i,:}\|$。按平方求和并用 $\|A\|_{\rm op}\le C_0$，即证 (3b)。

为消去 $1/\sqrt t$，取 $t_k=2^{-k}$，$U_0=0$，令 $U_k-U_{k-1}$ 为相互独立的 $N(0,t_k I)$。$f_{t_k}(U_k)$ 的上一步条件期望恰为 $f_{t_{k-1}}(U_{k-1})$。对标准高斯 $Z$ 的光滑函数用
$$
\|h(Z)-\mathbb E h(Z)\|_{L^q}
\le C\sqrt q\,\big\|\|\nabla h(Z)\|\big\|_{L^q} .
$$
证明是取独立副本 $Z'$，沿 $Z\cos u+Z'\sin u$，$0\le u\le\pi/2$ 积分导数。各时刻速度与位置独立，用 Jensen、积分三角不等式及一维高斯矩即可。条件于上一步，对 $h(Z)=f_{t_k}(U_{k-1}+\sqrt{t_k}Z)$ 用此式，再对上一步取 $L^q$ 范数。由 (3b)，每个增量的 $L^q$ 范数至多 $Cq\|F\|_F$。因 $f$ 为奇函数，起点为零。

在 $n=\lceil C_4\log p\rceil$ 步停止。Markov 不等式给 $|f_{t_n}(U_n)|\le C q n\|F\|_F$，例外概率可任意多项式小。最后一步取 $g=U_n+\sqrt{t_n}Z$，与相同 $U_n$、独立噪声 $Z'$ 得到的 $g'$ 比较。每个符号不同的概率为 $O(\sqrt{t_n})$，因为给定噪声时共同部分在一个长度 $O(\sqrt{t_n}|a_i^\top(Z-Z')|)$ 的区间内。又 $\mathbb E\|d(g)-d(g')\|^2\le 2t_n\|C\|_F^2$。用 Cauchy 不等式及多项式维数得
$$
\mathbb E|f(g)-f_{t_n}(U_n)|\le\mathbb E|f(g)-f(g')|
\le C p^{C_5} t_n^{1/4}\|F\|_F .
$$
取固定 $C_4$ 足够大即得 (3a)。

### 4.2　应用于入射行

对 $B_0$，$QB_0$ 给定矩阵后固定，由 (1) 和 §4.1 的线性形式界可得 (3)。对 $B_1$，按 §2 的输入翻转，置 $z=\operatorname{sgn}(v_{E_i})$。有
$$
z^\top(QX B_1)_{E_i}=\sum_l x_l z^\top F_l d_l,\qquad
d_l=|v_{E_l}|-\mu_{E_l}.
$$
其中 $U_l B_1=T_l d_l$，对边 $e$ 相应的列为 $U_l F_e$，$F_l=Q_{E_i,:}T_l$。这里 $F_l$ 按输入下标，$F_e$ 按边下标。每个 $T_l$ 的列各只有一个非零项，落在同一位置的至多 $\log^2p$ 个，像空间都在 $U_l$ 内。因此
$$
\sum_l \|F_l\|_F^2\le\widetilde O(\|Q_{E_i,:}\|_F^2)\le\widetilde O(p/\beta).
$$
给定设计后，(3a) 同时适用于各对 $v_{E_i},v_{E_l}$，因为它们的协方差主块算子范数有界且对角元有正常数下界。故 $|z^\top F_l d_l|\le\widetilde O(\|F_l\|_F)$。再对独立的 $x_l$ 用一次符号和尾界，即证 (3)。

## 5　端点矩阵的总贡献

写 $\mathcal Y=\sum_{e\in S}|v_e|Y_{e,H}$，$H\in W$，$L(H)=p$，所有硬行分差非负。定义
$$
\mathcal D=\sum_i H_{ii}\left(\sum_{e\in E_i}|v_e|-4p\bar\mu\right).
$$
这是原始对角项，和 (3) 所控的辅助对角项不同。由[岭正则证明](ridge.md)式 (4)，
$$
\mathcal Y=\mathcal D+\mathcal E+\langle D,H^\circ\rangle ,
\qquad \mathcal E=\sqrt p\langle A^\top v,H^\circ\rangle .
$$
令 $0<u\le1,\ pu\ge\log p$。以下证明同时界
$$
\begin{aligned}
|\langle D,H^\circ\rangle|
\le\widetilde O\left(
 p+p^{3/2}\sqrt\beta+\frac{p}{\sqrt\beta}
 +\frac{\mathcal Y}{u\sqrt{p\beta}}+
 \frac{p^{3/2}\sqrt u}{\sqrt\beta}\right).
\end{aligned}\tag{4}
$$
若对每个半样本行已知
$$
 Y_{e,H}\le\widetilde O(1)(1+\|H_i\|+\|H_j\|),\qquad e=(i,j),\tag{5}
$$
则 (4) 末项中的 $\sqrt u$ 可换成 $u$。

事实上，$B_2$ 对配对的贡献至多 $\widetilde O(p)$。对 $B=B_0,B_1$，由 $I=P+A^\top Q$，
$$
\langle B,H^\circ\rangle=\langle PB,H^\circ\rangle
 +p^{-1/2}\sum_{e\in S}(QB)_e\,\sigma_e
  [Y_{e,H}-H_{ii}-H_{jj}-t_e(H_{ij}+H_{ji})].
$$
第一项用 (1) 的逐列界。方括号内的两个对角项由 (3) 及 $\sum|H_{ii}|\le p$ 控制。两个交叉项用重数平方和界
$\sum_{e\in S}(|H_{ij}|+|H_{ji}|)\le Cp^{3/2}$，贡献至多 $\widetilde O(p/\sqrt\beta)$。分差项中 $|v_e|\ge u$ 的部分用 (1) 及非负性，由 $\mathcal Y$ 控制。

也可直接用全部非负分差之和 $\mathcal T=\sum_{e\in S}Y_{e,H}$，得到
$$
|\langle D,H^\circ\rangle|
\le\widetilde O\left(p^{3/2}\sqrt\beta+
 \frac{p}{\sqrt\beta}+\frac{\mathcal T}{\sqrt{p\beta}}\right).
\tag{4a}
$$
这一步只要求 $L(H)\le Cp$，不要求任何对角和限制。例如 $\|H\|_F\le C_0\sqrt p$ 就足够。

剩下的行在每个顶点至多 $Cpu$ 条，记作 $S_0$。由[岭正则证明 §2](ridge.md)的 $\|AJ_i\|_{\rm op}\le C$ 和 Cauchy 不等式，
$$
\sum_{e\in S_0}|A_e H^\circ|\le C\sqrt{pu}\,p,\qquad
\sum_{e\in S_0}|H_{ii}+H_{jj}+t_e(H_{ij}+H_{ji})|\le C p^2u .
$$
第二式各个坐标绝对值直接用所在列范数控制即可。因此 $\sum_{e\in S_0}Y_{e,H}\le Cp^2\sqrt u$。若有 (5)，直接逐顶点相加得到 $\widetilde O(p^2u)$。由此得 (4) 的两种版本。

**小坐标项的两种幂次。** 取 $\eta=p^{-1+\varepsilon}$，$0<\varepsilon\le1/3$。对任意 $H$，用 $\beta=p^{-1/5}$ 和 $u=\beta^2\log^K p$，其中固定 $K$ 足够大。则 (4) 内 $\mathcal Y$ 的系数趋零，其余项至多 $\widetilde O(p^{3/2-1/10})$。若有 (5)，改为 $\beta=p^{-1/3}$ 和 $u=\beta\log^K p$，则其余项至多 $\widetilde O(p^{3/2-1/6})$。因此
$$
\mathcal Y\le 2(|\mathcal D|+\mathcal E_+)+
\begin{cases}
\widetilde O(p^{3/2-1/10}) & \text{所有候选},\\
\widetilde O(p^{3/2-1/6}) & \text{满足 (5) 的候选}.
\end{cases}\tag{6}
$$
对 $K=\eta R(\eta)^2$，由[正则逆矩阵引理式 (4)](resolvent.md)有 $|\mathcal E|\le C\eta p^2$。对 $K=R(\eta)$，(1)–(6) 仍成立，$\mathcal E$ 的控制需另用生成 $v$ 的方式。由[对角元估计](diagonal.md)和[正则逆矩阵引理式 (5)](resolvent.md)，已知 $|\mathcal D|\le\widetilde O(p^{3/2-1/2000})$。结合 $\sum_{e\in S}|v_e|\asymp p^2$，取 $K=\eta R(\eta)^2$，即得在全部 $H$ 上
$\min_e Y_{e,H}\le\widetilde O(p^{-1/2-1/2000})$。式 (6) 指明了再改进这个幂次时仍需控制的原始对角项。

**(5) 的一个适用情形。** 若先在给定凸域与硬行约束 $Y_{e,H}\ge w$ 上按固定顺序优化连续凸目标，末项严格凸且解存在唯一，$0\le w\le C$ 是固定值或一并优化的变量，则其选定解满足 (5)，这里约束只在所有硬行上施加。所用凸域和目标均预先给定。在同一模型中删去行 $e$ 后仍能选出最优解时，若该行严格松弛，原解仍是删行问题的唯一解。否则把它与删行后更优点作充分小比例的凸组合，仍满足该行且改进原目标，矛盾。若该行取等，(5) 由 $w\le C$ 自动成立。条件于图、其他行及删行解，松弛行的分差用独立符号和尾界控制，尺度为 $O(\|H_i\|+\|H_j\|)$，确定项也在同一尺度。精确地，先对无条件于该行是否松弛的删行解作此估计，再在松弛事件上使用。对多项式个行和预定规则取并集即可。该论证只用于可作上述独立删行比较的规则，没有把 $L(H)=p$ 当作凸域。

## 6　正弦校正向量的逐行与能量界

以下两组参数都适用，
$$
(\eta,\beta)=(p^{-0.68},p^{-0.36})
\quad\text{或}\quad(p^{-3/4},p^{-1/2}),\qquad
K=R(\eta),\quad R=R(\beta),\quad
(\log p)^3\le L\le p^{0.002}.
$$
$L$ 是预定频率，和列范数和 $L(H)$ 分开。仍允许删去一个目标。改用 $B$ 表示无符号关联矩阵，行 $b_f^\top$ 在边 $f$ 两端各为 1。记 $V$ 为剩余两组各自分量和为零的子空间，$\Pi$ 是到 $V$ 的正交投影。定义
$$
\begin{gathered}
\bar r(z)=|S|^{-1}\operatorname{tr}R(z),\qquad
\tau=\bar r(\beta)\, \mathbb E_{X\sim N(0,\bar r(\eta))}
                   [\operatorname{sgn}(X)\sin(L X)],\\
d=\Pi B^\top |v|,\qquad
h^{(-f)}=\frac{d-\Pi b_f(|v_f|-\mu_f)}{4p\tau},\qquad
z_f=\sin(Lv_f)\,b_f^\top h^{(-f)},\qquad q=R z .
\end{gathered}\tag{7}
$$
这里 $\mu_f=\mathbb E[|v_f|\mid A,S,t]$。仅扣掉同一行的中心化项。$q$ 即[正弦校正 §5.1](incidence.md)的 $u$。由于两个共同方差都在正常数区间内，$\tau\asymp L^{-1}$。确实对方差 $\bar r(\eta)$ 的高斯密度 $\varphi$，在正半轴上两次分部积分给
$2\int_0^\infty\sin(Lx)\varphi(x)\,dx=2\varphi(0)/L+O(L^{-2})$，误差由 $\|\varphi''\|_1$ 控制。

**结论。** 以任意高多项式概率，
$$
\boxed{\begin{aligned}
\|q\|_\infty&\le\widetilde O(L/\sqrt{p\beta}),
&\quad\|q\|_2&\le\widetilde O(L\sqrt{p/\beta}),\\
\max_i\|J_i A^\top q\|_2&\le\widetilde O(L\sqrt\beta),
&\quad\|A^\top q\|_2&\le\widetilde O(L\sqrt{p\beta}) .
\end{aligned}}\tag{8}
$$
第一组参数取 $L=p^{0.002}$ 时，首项为 $\widetilde O(p^{-0.318})$，末项为 $\widetilde O(p^{0.322})$。第二组参数取 $L=(\log p)^3$ 时，(8) 及 (4a) 给出
$$
\begin{gathered}
\|q\|_\infty\le\widetilde O(p^{-1/4}),\qquad
\|A^\top q\|_2\le\widetilde O(p^{1/4}),\\
|\langle D,H^\circ\rangle|
\le\widetilde O\big(p^{5/4}+p^{-1/4}\mathcal T\big).
\end{gathered}\tag{8a}
$$
确实 $\eta<\beta$，并且 (4a) 中 $p^{3/2}\sqrt\beta=p/\sqrt\beta=p^{5/4}$。§2.3 的吸收系数为 $\widetilde O(p^{-1/2})$，所以 $\beta=p^{-1/2}$ 在此仍可用。这里和下文均为固定设计下对 $v$ 的估计，再与设计的高概率事件相交。$v$ 可按[重抽估计式 (2)](promotion.md)与目标高斯向量联立生成，不需要 $q$ 与后续选解独立。

### 6.1　分开正弦和绝对值的标号

给定支撑及设计，对任意预定行向量 $a$，令 $n=2\lceil\log p\rceil$。证明
$$
\|a^\top z\|_{L^n(v)}\le \widetilde O(L/\sqrt p)\,\|a\|_2 .
\tag{9}
$$
因 $K_{ff}\asymp1$ 且 $\max_{f\ne g}|K_{fg}|\le\widetilde O((p\eta)^{-1/2})\le\widetilde O(p^{-1/8})$，任意至多 $2n$ 个不同坐标的协方差矩阵都以正常数为下界。非对角估计可直接由[入射矩阵 §5.1](incidence.md)的删行公式得到。只用删去一行后的 $R(\eta)$ 对角上界及该行输入独立性，故也适用于预先缺失一个目标。于是给定另外至多 $2n-1$ 个坐标，任一未给定坐标的条件方差都至少是某个 $c>0$，因为它是线性预测误差方差的最小值。

用与 $v$ 独立的公平标号把行随机分成 $I,I^c$，记
$$
d_0=\Pi B^\top\mu,\qquad
h_I=(4p\tau)^{-1}
\left(d_0+2\Pi\sum_{g\notin I} b_g(|v_g|-\mu_g)\right).
$$
式 (7) 中删去的正是 $g=f$ 项，所以逐项有恒等式
$$
a^\top z=2\mathbb E_I \sum_{f\in I} a_f\sin(Lv_f)\, b_f^\top h_I .
\tag{10}
$$
对任一固定 $I$，各顶点中心化和的 $L^n$ 范数至多 $C\sqrt{np}$，因为入射高斯块算子范数有界，至多 $Cp$ 项绝对值之和的 Lipschitz 常数为 $O(\sqrt p)$。又 $\|d_0\|_\infty\le\widetilde O(\sqrt p)$，由度数界和 $\max_f|\mu_f-\bar\mu|\le\widetilde O(p^{-1/2})$，在投影前扣掉共同值 $4p\bar\mu$ 即可。$\|\Pi\|_{\infty\to\infty}\le2$，故
$$
\max_f\|b_f^\top h_I\|_{L^n(v)}\le\widetilde O(L/\sqrt p).
\tag{11}
$$
这里不要求各顶点和之间独立，也不对所有分割作概率并集。

### 6.2　矩展开中的单次标号

固定 $I$，展开 (10) 右侧内部和的 $n$ 次矩，先设 $\|a\|_2=1$。某一正弦标号 $f$ 若只出现一次，将全部 $h_I$ 也展开成常数及中心化绝对值的线性组合。每个单项至多涉及 $2n$ 个不同坐标，所有绝对值的标号都在 $I^c$，因而除这一次正弦外不再涉及 $v_f$。条件于该单项中的其他坐标，高斯特征函数给
$$
\big|\mathbb E[\sin(Lv_f)\mid\text{该项其余坐标}]\big|
 \le e^{-c L^2/2}.
$$
其余正弦绝对值至多 1，中心化绝对值各有 $O(\sqrt n)$ 的 $L^n$ 范数。标号及展开项数总计至多 $(C p^2)^{2n}$，系数至多 $p^{Cn}$，故由 Hölder，此类项的绝对贡献之和至多
$\exp(Cn\log p-cL^2/2)$。这比 $(L/\sqrt p)^n$ 小。此处只条件于单项用到的少数坐标，没有条件于整个 $I^c$。

剩余项中每个正弦标号至少出现两次。无需展开 $h_I$，用 (11)、Hölder 和 $|\sin|\le1$，每项除 $a$ 的系数外至多为 $[\widetilde O(L/\sqrt p)]^n$。固定标号相等关系的分组，各组大小为 $k\ge2$，忽略不同组不能同标号的限制后，每组只需乘 $\sum_f|a_f|^k\le1$。分组方式至多 $n^n$，取 $n$ 次根后仅损失对数因子。由 (10) 和积分三角不等式得到 (9)。

### 6.3　代入正则逆矩阵

用 (9) 及 Markov 不等式可同时控制任意预定多项式个 $a$，只需把常数按失败概率放大。对 $R$ 的每行使用
$$
(R^2)_{ff}\le R_{ff}/\beta\le C/\beta .
$$
得到 $\|q\|_\infty$ 的界，乘 $\sqrt{|S|}=O(p)$ 控制 $\|q\|_2$。对 $A^\top R$ 的每行使用
$$
 A^\top R^2 A
 \preceq \beta^2(\beta^2 I+A^\top A)^{-1}=P .
$$
这个不等式逐奇异值成立。由目标块界 $\|J_i P J_i\|_{\rm op}\le C\beta$，各行长度至多 $C'\sqrt\beta$。故 $\|A^\top q\|_\infty\le\widetilde O(L\sqrt{\beta/p})$，逐列及整体求平方和即得 (8)。同理对 $R^{1/2}$ 用 (9) 还得 $q^\top R^{-1}q\le\widetilde O(L^2 p)$。
