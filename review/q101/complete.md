# Q101　完整训练集上逐个排除低秩极限

**对每个查询取全部负键，已能排除端点、含零对角元的候选，以及一部分左右零空间不同的低秩候选。** [一般全局定理](tame.md)与[最大秩定理](max-rank.md)已经推出原始宽度 16 的一次独立高斯初始化几乎必然最终全对。下文记录只利用局部信息时能推到何处。八位时若出现非全局极限，它必须每个对角元都严格为正，秩为 4、5 或 6。秩 6 时左右零空间还必须通过 §4 的半圆检验，且至少一个坐标的左右零空间投影长度不同。证明的关键是把真实轨道上已经占用的奇异方向精确消去，在余下维度直接检验增长。

沿用[定理 A](flow.md)，假设初值满足 (I)，记 $W=[U\ V]$、$G=U^\top V$、$S=\|W\|_F^2/2$，用 $s$ 表示 $ds/dt=\sum_i w_i$ 的时钟。令
$$
Z=\lim W/\|W\|_F,\quad Y=\lim G/S=P\Sigma Q^\top,\quad
\gamma=\min_i\langle Y,X_i\rangle>0,\quad
r=\operatorname{rank}Y,\quad c=d-r .
$$
$P,Q$ 是薄奇异基，$N_L,N_R$ 分别是 $\ker Y^\top,\ker Y$ 的正交标架。$M(s)=\sum_i w_iX_i/\sum_iw_i$ 的每个聚点都在
$$
\mathcal K=\left\{
M=\gamma P Q^\top+N_L C N_R^\top:
M\in\operatorname{conv}\{X_i:\langle Y,X_i\rangle=\gamma\}
\right\}. \tag{1}
$$
§1–2、§4 用两组各 $p\ge2$ 位、$d=2p$、全部符号查询 $\sigma$、全部两组各翻至少一位的掩码 $m$，$X=\sigma(\sigma\odot m)^\top/2$。§3 的判据对一般有限可分测量成立。

## 1　可行性对两个零空间的不同限制

若 $0\ne v\in\ker Y$、$0\ne u\in\ker Y^\top$，则
$$
\begin{array}{ll}
\|v_B\|_\infty>\|v_A\|_1 &\text{或}\quad \|v_A\|_\infty>\|v_B\|_1 ,\\
\|u_B\|_\infty>\|u_A\|_\infty &\text{或}\quad \|u_A\|_\infty>\|u_B\|_\infty .
\end{array} \tag{2}
$$
每个零空间内，所有非零向量都取同一侧的不等式。两个空间所取的侧暂不要求相同。因此 $c\le p$。

**右核。** 若两种严格不等式均不成立，则 $|v|/\|v\|_\infty$ 各项不超过 1，且每组之和至少为 1。它是合法掩码的凸组合。确实，单组立方体加上坐标和至少为 1 的限制后，顶点不会有两个分数坐标，也不能恰有一个分数坐标。两组分别取凸组合再相乘即可。固定 $\sigma=\operatorname{sign}v$，零坐标任取符号，按此组合平均训练分差就得到零，矛盾。**左核。** 若两组无穷范数相等，每组固定一个达到最大绝对值的坐标，取这两个位置的硬掩码。取各查询符号的均值为 $u/\|u\|_\infty$，被翻的两位是确定的，平均分差仍为零。最后，单位球上两种严格选项互斥且开，维数至少二时由连通性知选项一致，一维时由整体变号不变性即得。投影到占优组是单射，故有维数上界。

**单个向量的限制已紧。** 假定右核候选满足第一行左侧不等式，取 $j\in B$ 使 $|v_j|=\|v_B\|_\infty$。取 $AA$ 块为 $I_p$，另取 $Aj$ 列为 $-v_A/v_j$，其余为零。该矩阵消掉 $v$，任一合法行的两倍分差至少为 $1-\|v_A\|_1/|v_j|>0$。若给定左核向量，取同样的 $AA$ 块和第 $j$ 行的 $A$ 部分 $-u_A^\top/u_j$，$|u_j|=\|u_B\|_\infty$。每个被翻的 $A$ 位都贡献至少 $1-\|u_A\|_\infty/|u_j|>0$。这些矩阵均可放大至可行。单凭一条核向量的可行性无法进一步收紧 (2)。

## 2　反射不等式及零对角元

置 $[\bar U\ \bar V]=\sqrt2 Z$，故 $Y=\bar U^\top\bar V$。对每个 $M\in\mathcal K$，参数对齐给出 $\bar U M=\gamma\bar V,\ \bar V M^\top=\gamma\bar U$。将每条活跃查询的第 $i$ 位符号反转，掩码不变，仍是训练行。记 $D_i=I-2e_i e_i^\top$。可行性给 $\langle D_iYD_i-Y,M\rangle\ge0$。展开得
$$
\gamma(\|\bar U_i\|^2+\|\bar V_i\|^2)\le2Y_{ii}M_{ii},
\qquad M_{ii}\ge0, \tag{3}
$$
其中下标 $i$ 表示列。因此每个对角元非负，若为零则两列因子都为零。对正对角元，$M_{ii}\ge\gamma$。等权完整数据还给出真实流上的逐时版本。令 $S_i=(\|U_i\|^2+\|V_i\|^2)/2$，则
$$
S_i'\le2G_{ii}M_{ii}(s)\le2 S_i M_{ii}(s).
$$
这是由于总损失在 $G$ 与 $D_i G D_i$ 处相等，凸性给 $\langle D_i G D_i-G,M(s)\rangle\ge0$。

若 $j\in B$ 的对角元为零，对每个查询和每个 $i\in A$ 取硬掩码 $\{i,j\}$，得到 $\sigma_i\sigma^\top Y_{:i}\ge2\gamma$。故每个活跃行在 $B$ 组的贡献非正。对 $M$ 取平均，该贡献是 $\gamma\|\bar V_B\|_F^2$，所以全部 $B$ 列为零。还需排除 $B$ 行。此时每个活跃行只翻一个 $A$ 位，且该位分差不随这一行选择的 $B$ 掩码变化。固定 $\sigma_A$ 和掩码，翻转 $\sigma_B$ 保持可行，故原活跃行在 $BA$ 块的贡献非正。平均后为 $\gamma\|\bar U_B\|_F^2$，所以 $B$ 行也为零。

现在所有 $M$ 的 $AA$ 块迹都是 $1/2$。由 (2) 有 $r=p$，$P,Q$ 的像均为 $A$ 组子空间。因此 $M_{AA}$ 为 $\gamma$ 倍正交阵，$1/2\le p\gamma$。均匀硬行给 $\gamma\le1/d$，只能取等。由[完整硬行的恢复](matching.md)，极限只能是对应端点，而[端点定理 §3.2](endpoint.md)已在 (I) 下排除它。交换组别同理。

于是所有对角元严格为正。定义
$$
a_i=N_L^\top e_i,\quad b_i=N_R^\top e_i,\quad
p_i=P^\top e_i,\quad q_i=Q^\top e_i .
$$
由 (1)、(3)，对每个候选余块同时有
$$
a_i^\top C b_i
\ \ge\ \gamma(1-p_i^\top q_i)
=\frac{\gamma}{2}\left(\|a_i\|^2+\|b_i\|^2+\|p_i-q_i\|^2\right). \tag{4}
$$
特别地 $a_i,b_i$ 同时为零或同时非零。这是对同一 $C$ 的一整组限制，不能只用其中一项来推断切换系统的增长。

非全局极限的两个零空间在两个组上都要有非零投影。否则不妨设 $b_i=0$ 对全部 $i\in A$ 成立。由 (4) 有 $a_i=0,\ p_i=q_i$，故 $M_{ii}=\gamma$。但是每个训练行的 $AA$ 块迹至少为 $1/2$，从而 $p\gamma\ge1/2$，矛盾。

## 3　精确消去已占用的方向

**余块行列式判据。** 对任意定理 A 中满足 (I) 的有限可分数据，设 $c\ge2$。若存在一个固定 $O\in O(c)$，使 (1) 中的每个余块 $C$ 均满足
$$
\operatorname{tr}(O^\top C)>c\gamma,\qquad
\lambda_1(\operatorname{sym}(O^\top C))+
\lambda_2(\operatorname{sym}(O^\top C))>0, \tag{5}
$$
则该 $Y$ 不能是极限。特征值按从小到大排列。余秩二时只需迹条件。这里无需 $M(s)$ 收敛。

### 3.1　演化矩阵方向的收敛

取 $J_0=\operatorname{diag}(I,-I)$，$\Phi'=\Phi J(M(s)),\ \Phi(0)=I,\ W=W_0\Phi$。令 $X=W/\|W\|_F,\ H=\Phi/\|W\|_F$。由[定理 A 式 (3a)](flow.md)知 $H$ 有界。$X,H$ 右乘同一对称矩阵 $J(M)-(\log\|W\|_F)'I$ 得到各自导数，因此
$$
(HX^\top)'=2H(X')^\top.
$$
由定理 A 使用的单位方向有限弧长结论，右边绝对可积。于是 $HX^\top$ 有极限。对 $H$ 的任一聚点 $\widehat H$，由 $\Phi^\top J_0\Phi=J_0$ 和 $\|W\|_F\to\infty$，其列空间上的 $J_0$ 双线性型为零。由 (I)，$W_0$ 在该列空间上为单射。因 $W_0\widehat H=Z$，可知 $\widehat H$ 秩为 $r$，行空间恰是 $Z$ 的行空间。于是 $\widehat H Z^\top$ 唯一确定 $\widehat H$，证明 $H\to H_\infty$。再用 (1) 和 $(\log\|W\|_F)'\to\gamma$ 可知 $H'\to0$。

### 3.2　随轨迹移动的商空间

取 $E_0=\operatorname{im}H_\infty$，$E(s)=\Phi(s)^\top E_0$。这些都是 $r$ 维子空间，$J_0$ 在其上的双线性型为零。若 $D$ 是 $E_0$ 的正交标架，则 $H(s)^\top D$ 以满列秩趋于 $H_\infty^\top D$，且导数趋零。因而 $E(s)\to\operatorname{row} Z$，其正交投影导数趋零。记
$$
\mathcal N(s)=(E(s)+J_0E(s))^\perp .
$$
两个被加的空间正交。$\mathcal N(s)$ 在 $J_0$ 下不变，极限为 $\operatorname{im}N_L\oplus\operatorname{im}N_R$，后者由平衡因子的表示直接得到。取充分晚的时刻起，选分块正交标架 $B(s)=\operatorname{diag}(B_L,B_R)$，趋于 $\operatorname{diag}(N_LO,N_R)$，且 $B'=o(1)$。将极限标架投影到 $\mathcal N(s)$ 再右乘 Gram 阵逆平方根即可。

固定晚时刻 $s_0$，令 $F(s)=\Phi(s)^\top\Phi(s_0)^{-\top}$，以及
$$
D(s)=B(s)^\top F(s)B(s_0).
$$
因 $F$ 保持 $J_0$ 且输运 $E(s_0)$ 到 $E(s)$，$F(s)B(s_0)$ 的每列均属于 $E(s)\oplus\mathcal N(s)$。对 $z(s)=F(s)z_0,\ z_0\in E(s_0)$，有 $(B^\top z)'=0$。故微分 $D$ 时，落在 $E(s)$ 的分量**精确消失**，从而
$$
D'=\left[
J(B_L^\top M B_R)+\operatorname{diag}(K_L,K_R)
\right]D,\quad
K_j=B_j'{}^\top B_j=-K_j^\top=o(1),\quad D(s_0)=I. \tag{6}
$$
由定理 A 的增长率和 $H$ 有界，$\|D(s)\|_{\rm op}\le e^{\gamma s+o(s)}$。式 (6) 避免在高维系统中直接忽略两个块之间的小耦合。

### 3.3　用成对特征值控制行列式

记 $C_s=B_L^\top M B_R,\ S_s=\operatorname{sym} C_s$。由 (5)、紧性及 (1)，充分晚时 $\operatorname{tr} S_s\ge c\gamma+\delta$，且最小两个特征值之和至少为 $\delta>0$。令
$$
\binom{X}{Y_1}=D(s)\binom{I_c}{I_c}.
$$
由 (6)，$X^\top X=Y_1^\top Y_1$，且堆叠阵满列秩，故 $X$ 可逆、$R=Y_1 X^{-1}$ 正交。取
$$
L=\operatorname{sym}(X^\top Y_1)=X^\top R_s X,\qquad R_s=\operatorname{sym}R.
$$
初值 $L=I_c$。在其正定期间，$R_s\succ0$。用 $R$ 与 $R_s$ 交换，直接对 $L$ 求导，得到
$$
(\log\det L)'=
2\operatorname{tr}(S_s R_s^{-1})
+\operatorname{tr}\!\left(R_s^{-1}(K_R-K_L)R\right).
$$
第二项绝对值至多 $\|K_R-K_L\|_{\rm op}\operatorname{tr}(R_s^{-1})$。正交阵 $R$ 的非实特征值共轭成对，实特征值只能是 $+1$，所以 $R_s^{-1}-I$ 半正定且所有正特征值成对出现。对称阵 $A$ 在任意两条正交单位向量上的二次型之和至少为其最小两个特征值之和。取 $A=S_s-\|K_R-K_L\|_{\rm op}I/2$，充分晚时即有
$$
(\log\det L)'\ge 2\operatorname{tr}(A R_s^{-1})
\ge2\operatorname{tr}A\ge2c\gamma+\delta .
$$
取 $s_0$ 足够晚。此下界排除了有限时间首次丧失正定性，又与 $\det L\le\|X\|_{\rm op}^{2c}\le e^{2c\gamma s+o(s)}$ 矛盾。判据得证。

## 4　余秩二的角度条件

设完整任务存在非全局极限且 $c=2$。只对 $a_i,b_i$ 非零的指标，取二者在各自平面中的极角 $\alpha_i,\beta_i$。考虑下列两组单位圆上的点，
$$
e^{\mathrm i(\alpha_i-\beta_i)},\qquad
e^{\mathrm i(\alpha_i+\beta_i)} . \tag{7}
$$
**每组必须落在某个闭半圆内，且至少有一组落在开半圆内。** 若每个坐标的左右零空间投影长度相等，则这样的极限不存在。

**证明。** 把实平面识别为复平面。任意实线性 $C$ 可写成 $z\mapsto \xi z+\eta\bar z$，由 (4)
$$
\operatorname{Re}\!\left(
\xi e^{-\mathrm i(\alpha_i-\beta_i)}
+\eta e^{-\mathrm i(\alpha_i+\beta_i)}
\right)
\ge\gamma\,\frac{\|a_i\|^2+\|b_i\|^2+\|p_i-q_i\|^2}{2\|a_i\|\,\|b_i\|}
\ge\gamma . \tag{8}
$$
若第二组不包含在任何开半圆，其凸包包含原点。按相应概率权重平均，(8) 左侧成为 $\operatorname{Re}(\xi\overline z)$，其中 $z$ 为第一组的加权平均。必有 $0<|z|\le1$。若 $|z|<1$，取 $O$ 为乘以 $z/|z|$ 的旋转，即有 $\operatorname{tr}(O^\top C)>2\gamma$ 对所有候选成立，与 (5) 矛盾。若任一正权项在 (8) 最后一步严格，也得到同样矛盾。

余下情形为 $|z|=1$ 且所有正权项都取等。此时正权项满足 $a_i=O b_i$、$p_i=q_i$。若所有指标都可赋正权，连同 $a_i=b_i=0$ 的坐标在内就有 $N_L O=N_R$。于是
$$
\operatorname{tr}(O^\top C)=\operatorname{tr}M-\gamma\operatorname{tr}(P Q^\top)
\ge 1-r\gamma>2\gamma ,
$$
最后一步因非全局极限有 $\gamma<1/d$，仍矛盾。若原点在第二组凸包的相对内部，正是所有指标都可赋正权的情形，可分别取带某个指标正权的表示再平均。因此第二组要么落在开半圆内，要么落在闭半圆内、包含两端且还有内部点。后一种情况下，两端的任何指标都满足上述等号限制，且所有 $\xi$ 在同一固定方向上的投影至少为 $\gamma$。通过把右平面反射而交换两组，同样的结论也适用于第一组和 $\eta$。

还需排除两组都无法落在开半圆内的情形。此时 $\xi,\eta$ 各有一个固定投影下界 $\gamma$。分别旋转左右标架，可以把两方向同时取成实轴正向，因为这改变两种相位时分别取转角的和与差。将 (6) 的余块写成
$$
C_s=x I+y R+u D_1+v D_2,\qquad
R=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
D_1=\operatorname{diag}(1,-1),\quad
D_2=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
这里 $x+\mathrm i y,\ u+\mathrm i v$ 为两种复系数，故 $x,u\ge\gamma-o(1)$。四个提升 $J(I),J(R),J(D_1),J(D_2)$ 在固定正交基下依次为
$$
D_1\otimes I,\quad D_2\otimes I,\quad I\otimes D_1,\quad I\otimes D_2.
$$
事实上，取 $J(I),J(D_1)$ 的共同 $+1$ 单位特征向量 $w$，以 $J(R)^iJ(D_2)^j w$ 为基，$i,j\in\{0,1\}$。两对各自反交换，跨对交换且各平方为单位阵，直接得到上述表示。两个反对称块组成的 $\operatorname{diag}(K_L,K_R)$ 是 $J(I)J(R)$ 与 $J(D_1)J(D_2)$ 的线性组合，系数均为 $o(1)$。所以 (6) 的演化矩阵精确等于两个二维演化矩阵的张量积，两个生成元分别为
$$
xD_1+yD_2+\epsilon_1 D_1D_2,\qquad
uD_1+vD_2+\epsilon_2 D_1D_2,\qquad
\epsilon_1,\epsilon_2=o(1).
$$
第一式的列解 $z$ 从足够晚时的 $(1,0)^\top$ 出发，有
$(z^\top D_1 z)'\ge 2(x-|\epsilon_1|)\|z\|^2$。故第一矩阵的算子范数至少按 $e^{\gamma s-o(s)}$ 增长，第二式同理。其积与 (6) 后的增长上界矛盾。

**一般有限数据的两个平面判据。** 以上张量积分解只使用 $c=2$ 和 (6)。因此对任何满足 (I) 的有限可分数据，余秩二的非全局极限必须满足
$$
\min_{\mathcal K}|\xi|+\min_{\mathcal K}|\eta|
\ \le\ \gamma\ <\ \min_{\mathcal K}(|\xi|+|\eta|). \tag{9}
$$
事实上两种复系数各自取值于紧凸集。若到原点的距离为 $a>0$，按最近点方向投影就有一致下界 $a$，相应二维矩阵的增长指数至少为 $a$。若距离为零，其生成元无迹，演化矩阵的行列式为 1，算子范数至少为 1。再用 (6) 的增长上界得到左式。右式因 $\|C\|_{\rm op}=|\xi|+|\eta|$ 和定理 A 的对偶判据而成立。两个最小值对应的乘子允许不同。若角度条件仅给一种复系数投影下界 $\gamma$，则另一种复系数必须能取到零。

[三段切换例子 §1](switching.md)展示了这一区别。按该页的 $T>0$ 和三个 $C_i$，$\xi$ 的三个值是 $2+\mathrm i\sqrt{12},2-\mathrm i\sqrt{12},-T$，$\eta$ 的三个值是同组数的排列。两个平面凸包各自包含零，而同一凸组合必有 $|\xi|+|\eta|\ge\operatorname{Re}(\xi+\eta)\ge2-T>1$。这组外部控制恰能绕过 (9) 的排除条件。该页 §4 另证在该构造上真实 logistic 权重无法产生给出的周期轨道。

**投影长度相等的推论。** 若每个 $\|a_i\|=\|b_i\|$，由两个正交标架分别有
$$
\sum_i\|a_i\|^2 e^{2\mathrm i\alpha_i}
=\sum_i\|b_i\|^2 e^{2\mathrm i\beta_i}=0 .
$$
给两个半圆各取一个中心角 $\theta,\psi$，第一组不妨取开半圆。乘积化和差得到
$$
\sum_i\|a_i\|^2
\cos(\alpha_i-\beta_i-\theta)\cos(\alpha_i+\beta_i-\psi)=0 .
$$
然而每个非零项对应的第一个余弦都为正，第二个余弦非负且至少有一个为正，矛盾。

## 5　结论范围

完整任务的满秩极限和余秩一极限由[定理 A](flow.md)保证全局，完整硬行又排除两个端点，故这两种情形都最终严格全对。对八位任务，(2) 将其余秩限制在 4、5、6。本页的局部排除方法没有覆盖通过 §2–4 各项必要条件的所有候选，一般情形采用[移动坐标方法](tame.md)。独立高斯宽度 16 几乎必然满足 (I)，但分布的左右对称性不推出单次轨迹上的左右零空间投影长度相等。

式 (6) 和行列式判据不要求完整数据，也不要求极限乘积梯度已知。完整数据在此处用于 (2) 的掩码凸组合、(3) 的逐坐标反射及零对角排除。只少一个负键也须重新核对这些前提。

**有限复核。** 在 `review/checks-indep` 运行以下命令。[脚本](../checks-indep/q101_complete.py)用 SymPy 枚举两位一组的可行例子，在有理标架上以符号生成元核对行列式导数，并验证余秩二的四个对称生成元、两个反对称生成元和切换例子的凸组合。见[输出](../checks-indep/out/q101_complete.txt)。

```sh
/usr/bin/python3 -IB q101_complete.py > out/q101_complete.txt
```
