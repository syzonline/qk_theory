# Q101　临界半样本的正则逆矩阵和端点权重

这一页只处理随机矩阵。把八键的 Poisson 硬行独立保留一半，先去掉端点处的确定项，行数和列数都是 $4p^2+O_{\Pr}(p)$。在正则参数 $z\ge p^{-1+\varepsilon}$ 时，行侧逆矩阵的对角元与它们的**共同均值**至多相差 $p^{-1/2}$ 乘对数因子。先用 §3 的粗估计得到部分迹的上下界，再在 §4 删掉一个目标及其入射行，分别控制入射行块和目标列块。于是重新估计单行二次型时，控制方差的算子范数从 $1/z$ 降到了常数。共同均值本身可随行数变化，对角和为零时这部分误差精确抵消。

## 1　模型与可直接使用的结论

两组各有 $p$ 个顶点。每对跨组顶点独立抽 $\operatorname{Pois}(4)$ 条边，重边逐行编号。行 $e=(i,j)$ 有独立均匀符号 $t_e$，以及 $\ell\notin\{i,j\}$ 上独立均匀的 $\epsilon_{e\ell}$，各行也独立。记 $E_i$ 为接触 $i$ 的行集，$m$ 为行数。把零对角矩阵 $H$ 作为 $d=2p(2p-1)$ 维向量，坐标写成 $(\ell,i)$，称 $\ell$ 为输入、$i$ 为目标。令
$$
 (AH)_e=\frac1{\sqrt p}\sum_{\ell\ne i,j}\epsilon_{e\ell}
                    (H_{\ell i}+t_e H_{\ell j}).
$$
左边的 $A$ 表示矩阵，与组名无关。$A_e$ 是一行。记 $J_i$ 为到目标 $i$ 的坐标投影，$U_\ell$ 为到输入 $\ell$ 的坐标投影。写
$$
 P(z)=z(z^2I+A^\top A)^{-1},\qquad R(z)=z(z^2I+AA^\top)^{-1},\qquad
 T_{ij}(z)=\frac1p\sum_{\ell\notin\{i,j\}} P(z)_{\ell i,\ell j}.
$$
给缺失的对角坐标补零后，$T$ 是 $2p$ 个输入主块之和除以 $p$。取固定 $0\le\delta<1/2$，$\eta=p^{-1/2-\delta}$，$b=(p\eta)^{-1/2}=p^{-1/4+\delta/2}$。下文 $\widetilde O$ 只略去固定的对数幂和常数，允许依赖 $\delta$。令
$$
 t(z)=\frac{\sqrt{z^2+16}-z}{4},\qquad r(z)=\frac1{z+2t(z)}=\frac{t(z)}2 .
$$

**引理。** 以趋于 1 的概率有以下结论。

1. 一致于 $\eta/2\le z\le 2$，
   $$
   \begin{aligned}
   \max_\ell\|U_\ell P(z)U_\ell\|_{\rm op}&\le C,\\
   \max_i|T_{ii}(z)-t(z)|+\max_{i\ne j}|T_{ij}(z)|
         +\max_e|R(z)_{ee}-r(z)|&\le\widetilde O(b),\\
   \max_i|T_{ii}(z)-t(z)|
       +\max_i\left|p^{-1}\sum_{e\in E_i}R(z)_{ee}-4r(z)\right|
         &\le\widetilde O(b^2).
   \end{aligned} \tag{1}
   $$
2. 取 $K=\eta R(\eta)^2$。一致于行和顶点，
   $$
   K_{ee}=1/4+\widetilde O(b),\qquad
   \frac1p\sum_{e\in E_i}(K_{ee}-1/4)=\widetilde O(b^2).
   \tag{2}
   $$
   而且有整个入射行块的算子范数界，
   $$
   \max_i\sup_{\eta/2\le z\le 2}
            \|R(z)_{E_i,E_i}\|_{\rm op}\le C,\qquad
   \max_i\|K_{E_i,E_i}\|_{\rm op}\le C.\tag{3}
   $$
3. 再取独立标准高斯 $g\in\mathbb R^m$，$v=\sqrt\eta R(\eta)g$。以趋于 1 的联合概率，
   $$
   \begin{aligned}
   \max_e|v_e|&\le C\sqrt{\log p},&
   \max_i\|J_i A^\top v\|_2&\le C\eta\sqrt p,\\
   \max_i\left|\sum_{e\in E_i}|v_e|-4p/\sqrt{2\pi}\right|
         &\le\widetilde O(1/\eta),&
   \max_i\#\{e\in E_i: |v_e|\le u\}
         &\le C p u+\widetilde O(\sqrt p/u).
   \end{aligned} \tag{4}
   $$
   最后一式可同时取 $0<u\le1$。给定矩阵后，$\mathbb E_g|v_e|=1/\sqrt{2\pi}+\widetilde O(b)$，$A^\top v$ 每坐标的条件标准差至多 $C\eta$，未归一化的 $(\sqrt p A)^\top v$ 则至多 $C\sqrt p\eta$。对 $\widehat P_z=zP(z)$，(1) 也给出 $\operatorname{tr}(J_i\widehat P_z^2J_i)\le Cpz$。

**更精确的共同值。** 记 $\bar r(z)=m^{-1}\operatorname{tr}R(z)$、$\bar k=m^{-1}\operatorname{tr}K$、$\bar\mu=\sqrt{2\bar k/\pi}$。以趋于 1 的概率，
$$
 \begin{aligned}
 \max_i\sup_z\|J_i P(z)J_i\|_{\rm op}&\le C,\\
 \max_e\sup_z |R(z)_{ee}-\bar r(z)|+\max_e|K_{ee}-\bar k|
       +\max_e|\mathbb E_g |v_e|-\bar\mu|&\le\widetilde O(p^{-1/2}),\\
 |\bar k-1/4|+|\bar\mu-1/\sqrt{2\pi}|&\le\widetilde O(b^2),\\
 \max_i\left|\sum_{e\in E_i}|v_e|-4p\bar\mu\right|
       &\le\widetilde O(\sqrt p).
 \end{aligned}\tag{5}
$$
这里 $\sup_z$ 仍取 $[\eta/2,2]$。第 (3) 式不需要删掉任何异常行。上述估计也同时适用于删去任一个目标及其入射行、保留全部输入的子矩阵，共同均值按该子矩阵重算。因此每个剩余目标都有 $T_{jj}\ge c$，每个输入块范数仍至多 $C$。

本页的样本是**无条件的半样本**。若先固定全部符号，再按某个解的活跃约束选行，必须另证相应的同分布关系。

## 2　图与随机和的预备界

记重数为 $n_{ij}$。以下图事件以趋于 1 的概率同时发生，
$$
\begin{gathered}
 |m-4p^2|\le\widetilde O(p),\quad
 \max_i\big||E_i|-4p\big|\le\widetilde O(\sqrt p),\quad
 \max_{ij} n_{ij}\le\log^2 p,\\
 \sum_j n_{ij}n_{kj}=16p+\widetilde O(\sqrt p)
 \quad(i\ne k\text{ 同组}),\qquad
 \max_i\sum_j n_{ij}^2\le Cp .
\end{gathered} \tag{G}
$$
直接用 Poisson 尾界，对乘积和平方先把计数截到 $\log^2 p$，再用有界独立和尾界。以下固定满足 (G) 的图。相邻转移矩阵 $W_{ij}=n_{ij}/|E_i|$ 各列和是 $1+\widetilde O(p^{-1/2})$。$W^2$ 在同组的每行到均匀分布的 $\ell_1$ 距离是 $\widetilde O(p^{-1/2})$，由 (G) 分开本点与其他点即可。

**矩阵符号和。** 对独立均匀符号和 $X=\sum_b\epsilon_b D_b$，矩阵两维均至多 $p^C$，有
$$
 \big\|\|X\|_{\rm op}\big\|_{L^q}
 \le C'\sqrt{q+\log p}
 \max\left(\left\|\sum_bD_bD_b^\top\right\|_{\rm op}^{1/2},
           \left\|\sum_bD_b^\top D_b\right\|_{\rm op}^{1/2}\right). \tag{6}
$$
为自足起见，先用对称扩张把 $D_b$ 放进对称阵的非对角块，再用 Jensen 把符号换为除以 $\mathbb E|g_1|$ 的标准高斯。对高斯和 $Y$，分部积分把 $\mathbb E\operatorname{tr}Y^{2h}$ 写成 $\sum_{b,j}\mathbb E\operatorname{tr}(D_bY^jD_bY^{2h-2-j})$，$0\le j\le 2h-2$。在 $Y$ 的特征基中对两特征值绝对值的乘积用加权算术几何均值，每个 $j$ 求和至多 $\|\sum_b D_b^2\|_{\rm op}\mathbb E\operatorname{tr}Y^{2h-2}$。$h=1$ 时直接求迹。递推并取 $2h\ge q+\log p$ 的最小偶数即得 (6)。

以下反复用一个推论。若
$$
 X=\sum_b\epsilon_b x_b y_b^\top,\quad
 \left\|\sum_b\|x_b\|^2 y_by_b^\top\right\|_{\rm op}\le C,\qquad
 \max_b\|y_b\|^2\left\|\sum_b x_bx_b^\top\right\|_{\rm op}\le h\le1 ,
$$
则
$$
 \|X^\top X-\mathbb E X^\top X\|_{\rm op}
       \le C'\log^C p\,\sqrt h \tag{7}
$$
除概率 $\exp(-c\log^3p)$ 外成立，项数至多 $p^C$。把下标随机二分成 $D,D^c$，非对角和等于 $4\mathbb E_D X_D^\top X_{D^c}$。固定二分，取 $q=\lceil\log^3p\rceil$，由 (6)，$\|X_D\|_{\rm op}$ 的 $L^q$ 范数至多 $C\sqrt q$，且所有 $\|X_D^\top x_b\|/\|x_b\|$ 的最大值的 $L^q$ 范数至多 $C\sqrt{qh}$，零向量略去。后者利用 $\sum_{c\in D}\|y_c\|^2|x_c^\top x_b|^2\le h\|x_b\|^2$。给定 $X_D$，再对 $X_D^\top X_{D^c}$ 用 (6)，两方差阵的范数分别至多 $h\|X_D\|_{\rm op}^2$ 和 $C\max_b\|X_D^\top x_b\|^2/\|x_b\|^2$。故所求 $L^q$ 范数是 $O(q\sqrt h)$。Jensen 与 Markov 给 (7)。

**行二次型。** 若确定矩阵 $B$ 满足 $\|B\|_{\rm op}\le C/(pz)$、$\|B\|_F^2\le C/(pz)$，则均匀符号向量的中心化二次型与两独立符号向量的双线性型均至多 $\widetilde O((pz)^{-1/2})$，失败概率可压至 $\exp(-\log^3p)$。双线性型连续两次用 (6)，先给定一边再平均，所得 $L^q$ 范数至多 $Cq\|B\|_F$。二次型去对角后用同一随机二分。取 $q=\lceil\log^3p\rceil$ 即可。

## 3　行与输入块的方程

再用 (6) 固定满足
$$
 \left\|\left(\sum_{e=(i,j)}t_e\right)_{i,j}\right\|_{\rm op}
          \le\widetilde O(\sqrt p) \tag{8}
$$
的端点符号，矩阵取跨组的 $p\times p$ 块。它的两方差阵是度数对角阵。以下只用 (G)、(8) 和 $\epsilon$ 的独立性。

**预先删去少数目标。** §3 的粗估计允许删掉至多两个顶点作为目标及相应入射行，保留 $2p$ 个输入。这样 §4–5 再用一次删目标估计后，仍允许预先删去任一个目标。删目标时，式 (12) 及 $\bar t$ 中的目标个数均使用剩余数目。此时只在剩下的目标上定义 $T$，各目标仍有 $2p-1$ 个坐标。式 (G)、(8) 的误差量级不变，$W^2$ 到各自组内均匀分布的距离仍为 $\widetilde O(p^{-1/2})$。确实，每点最多少 $2\log^2p$ 条边，组内二步计数每项最多少 $2\log^4p$。下文按完整矩阵书写，子矩阵的两处归一化变化会另行注明。此外，原矩阵和这些子矩阵都允许再删去任一行。(G)、(8) 的精度不变，所有概率界可对这 $O(p^4)$ 个矩阵取并集。

### 3.1　从单行到部分迹

删去行集 $S$ 后用上标 $(S)$ 表示相同的逆矩阵，单行可直接写 $(e)$。在本页的实参数区间取步长不超过 $p^{-10}$ 的等距网，下文先在网上证明。令 $Q=A(z^2 I+A^\top A)^{-1}$，直接由分块求逆或秩一更新，
$$
 R_{ee}^{-1}=z+A_eP^{(e)}A_e^\top,\qquad
 Q_e=R_{ee} A_eP^{(e)},\qquad I=zP+A^\top Q. \tag{9}
$$
$0\preceq P^{(S)}-P\preceq z^{-1}I$ 且秩至多 $|S|$。写 $t_i=T_{ii}$。用 $L_{ij}$ 把目标 $i$ 的坐标等输入复制到目标 $j$，缺失的对角坐标补零。因此 $L_{ii}=J_i$。设行 $e$ 接触 $i$，另一端为 $k$，则
$$
 \begin{aligned}
 A_eP^{(e)}A_e^\top&=t_i+t_k+2t_e T_{ik}+X_e+O(b^2),\\
 A_eP^{(e)}L_{ij}A_e^\top&=T_{ij}+t_e T_{kj}+X_{e,ij}+O(b^2).
 \end{aligned} \tag{10}
$$
这里为使第二式成立，$A_e$ 在右边只取目标 $i$ 的分量，这已包含在 $L_{ij}$ 中。$X$ 是对应二次型减去**给定其余行时的均值**。等式来自输入符号的独立性，均值换回 $P$ 的误差由秩一差控制，各被略去的输入坐标损失也至多 $C/(pz)$。

当 $\max_i t_i\le2$ 时，除概率 $\exp(-c\log^3p)$ 外，(10) 中全部 $X$ 是 $\widetilde O(b)$。准确地说，对给定其余行后 $\max_i T^{(e)}_{ii}\le3$ 的样本用 §2 的行二次型界。把行写成 $A_e=\epsilon_e^\top D_e/\sqrt p$，$\|D_e\|_{\rm op}\le\sqrt2$。$D_eP^{(e)}D_e^\top$ 的迹至多 $Cp$，含 $L_{ij}$ 的右因子也有同样的二次型迹界。由 $\|P^{(e)}\|_{\rm op}\le 1/z$，除以 $p$ 后所需的 Frobenius 范数平方至多 $C/(pz)$。在 $\max_i t_i\le2$ 的事件上，删行迹界自动成立。这种条件估计不需要给定整矩阵的迹事件后仍有独立性。

由 (9) 的最后一式取输入部分迹，得到精确方程
$$
 (2-1/p)\mathbf 1_{i=j}-zT_{ij}
      =\frac1p\sum_{e\in E_i} R_{ee} A_eP^{(e)} L_{ij} A_e^\top. \tag{11}
$$
还需一个稳定平均值的关系。$A^\top A, AA^\top$ 的非零谱相同，故
$$
 \frac1{2p}\sum_i t_i
     =\frac1{2p^2}\sum_e R_{ee}+\frac{d-m}{2p^2 z}. \tag{12}
$$
剩 $n$ 个目标时，将左边的 $2p$ 换成 $n$，右边的 $2p^2$ 均换成 $pn$，$d,m$ 使用删后的维数。最后一项仍是 $\widetilde O(b^2)$。在 $z$ 接近零时，仅对 (11) 取平均会失去稳定性。

### 3.2　输入块的算子范数

当 $\max_i t_i\le2$ 时，(9)、(10) 和 $|T_{ik}|\le\sqrt{t_i t_k}$ 保证 $R_{ee}\ge c>0$。删去整个输入块 $\ell$ 后记行侧逆矩阵为 $R_-$，则 $R_-\succeq R$，而输入块矩阵 $A_\ell^{\rm in}$ 与 $R_-$ 独立。Schur 补给出
$$
 P_{\ell\ell}^{\rm in}=(zI+(A_\ell^{\rm in})^\top R_- A_\ell^{\rm in})^{-1}.
$$
为应用独立性，在给定其他块后，从 $0\preceq D\preceq R_-$ 中选一个满足 $D_{ee}\ge c$ 且 $D_{ee}\le C$ 的矩阵。这一步若已有 $R_{ee}\le C$，可行性由 $R$ 给出。**下文只在同时有这一常数上界的网点使用本段**。选择只依赖其他块，例如取最小 Frobenius 范数解，不可行时略过。

$A_\ell^{\rm in}$ 的第 $e$ 行为 $\epsilon_{e\ell} M_e^\top/\sqrt p$，其中 $M_e=e_i+t_e e_j$，碰到 $\ell$ 的行改为零，并在 $\ell$ 仍为目标时删除目标 $\ell$ 坐标。由 (G)、(8)，$p^{-1}\sum_e M_e M_e^\top=4I+o_{\rm op}(1)$。对 $D^{1/2} A_\ell^{\rm in}$ 用 (7)，取 $x_e=D^{1/2}e_e$、$y_e=M_e/\sqrt p$，$h\le2/(pz)$。于是
$$
 (A_\ell^{\rm in})^\top D A_\ell^{\rm in}
   =p^{-1}\sum_e D_{ee}M_eM_e^\top+o_{\rm op}(1)\succeq 2c I .
$$
这就证明了 (1) 的输入块界，同时 $\|T\|_{\rm op}\le C$。选择 $D$ 时的可行性检查只用于逻辑蕴含，所有条件尾界都可对网点和输入取并集。

### 3.3　先得到单行精度

先在 $z=2$ 工作，$t_i\le1$ 且 $R_{ee}\le1/2$。其他网点暂假设 $\max_i t_i\le2$ 和 $R_{ee}\le 2$。由 §3.2 和 (G)，
$$
 \max_{i,j}\frac1p\sum_k n_{ik}|T_{kj}|
 \le\frac1p\max_i(\sum_k n_{ik}^2)^{1/2}\|T\|_{\rm op}
 \le C/\sqrt p. \tag{13}
$$
在 (11) 取 $i\ne j$，把右边含 $T_{ij}$ 的项移到左边。系数 $z+p^{-1}\sum_{e\in E_i}R_{ee}\ge c$，因而 (10)、(13) 给 $\max_{i\ne j}|T_{ij}|\le\widetilde O(b)$。于是
$$
 R_{ee}=\frac1{z+t_i+t_k}+\widetilde O(b),\qquad
 2=z t_i+\frac1p\sum_k n_{ik}\frac{t_i}{z+t_i+t_k}+\widetilde O(b). \tag{14}
$$
分母有正常数下界，因为 (9) 的分母至少为 $1/2$。在 $z=2$ 处，取 $t_i$ 的最大值和最小值代入，利用 $x\mapsto zx+4x/(z+2x)$ 的导数至少为 2，得 $\max_i|t_i-t(z)|\le\widetilde O(b)$。这里 $t(z)$ 是该函数取 2 时的唯一正根。

**稳定性。** 设 $\max_i|t_i-t(z)|\le\tau$，$\tau>0$ 是足够小的固定常数。若 (14) 第二式和 (12) 中换成 $1/(z+t_i+t_k)$ 后的加性误差均至多 $h\ge p^{-1/2}$，则
$$
 \max_i|t_i-t(z)|\le C h+\widetilde O(p^{-1/2}). \tag{15}
$$
证明如下。令 $\bar t=(2p)^{-1}\sum_i t_i$，$x_i=t_i-\bar t$。在 $(\bar t,\bar t)$ 对 $f(u,v)=u/(z+u+v)$ 展开。以 $D_x=\max_i|x_i|$ 记偏差，取 $a_0=f_u$、$c_0=-f_v$，则 $a_0\ge c_0\ge c>0$。有
$$
 (z+4a_0)x-4c_0 W x
     =C_*\mathbf 1+O(h+D_x^2)+\widetilde O(p^{-1/2})
$$
逐项成立。取全体平均，因 $W$ 列和近于 1，常数 $C_*$ 也在右端误差内。写 $q=4c_0/(z+4a_0)\in(0,1]$，在 $x=qWx+u$ 中令 $u$ 表示同一量级的误差。分组取平均时，两组均值互为相反数，且 $1+q\ge1$，两均值均在误差内。删目标后两组均值之比相应地改为负的组大小逆比，相加的系数仍至少为 1。再迭代一次，用 $W^2$ 的组内混合界，得 $D_x\le C(h+D_x^2)+\widetilde O(p^{-1/2})$。取 $\tau$ 足够小吸收平方项。由 (12) 有 $\bar t=2/(z+2\bar t)+O(h)+\widetilde O(p^{-1/2})$，左减右的导数至少 1，证得 (15)。

从 $z=2$ 的起点逐个网点下降。$P,R$ 的算子范数导数至多 $1/z^2$，故前一网点的精度保证后一网点满足 $\tau$ 假设和上述 $t_i,R_{ee}$ 常数界。每个网点由 (14)、(15) 重新给出 $\widetilde O(b)$ 精度，误差不逐步累积。这样便得到 (1) 前两式。这里及下文网点间的延拓也只需同一导数界。

## 4　整块逆矩阵与单行精度

### 4.1　入射行和目标列相互控制

固定 $i$，令 $E=E_i$，先给定 $E$ 外的行。$P^{(E)}$ 在目标 $i$ 块上是 $z^{-1}I$，与其余目标完全解耦。其余部分记 $D$，正是 §3 删去目标 $i$ 的矩阵。该节保证除趋于零的总概率外，全部剩余目标 $j$ 都满足 $p^{-1}\operatorname{tr}J_jD\ge c$。对 $E$ 行作 Schur 补，
$$
 R_{E,E}=(z I + A_E P^{(E)} A_E^\top)^{-1}.
$$
在分母中丢掉共享目标 $i$ 的半正定贡献。剩余项为 $X^\top X$，第 $e=(i,j)$ 列 $X_e$ 是
$$
 X_e=\frac{1}{\sqrt p}\sum_{\ell\ne i,j}
       \widetilde\epsilon_{e\ell}\,D^{1/2} e_{\ell j},
$$
其中 $j$ 表示另一端，固定端点符号已并入 $\widetilde\epsilon$。均值 Gram 矩阵是对角阵，每个对角至少 $c-1/(pz)$ 且至多 $C$，因只少掉一个输入。用 (7)，取 $x_{e\ell}=D^{1/2} e_{\ell j}/\sqrt p$，$y_{e\ell}=e_e$。每个坐标至多重复 $\log^2 p$ 次，故 $h\le\log^2 p/(pz)$。条件于 $E$ 外的行，所用符号仍独立。对全部顶点和网点取并集得 $c'I\preceq X^\top X\preceq C'I$。这给出 (3)，其中 $K\preceq R(\eta)$ 直接按谱验证。

进一步，将 $A_E$ 在目标 $i$ 上的 $|E|\times(2p-1)$ 矩阵记为 $C_i$。先删掉目标 $i$ 的列但保留所有行，此时行侧逆矩阵在 $E$ 的主块恰为 $(zI+X^\top X)^{-1}$。再把该目标加回，用目标侧 Schur 补得到
$$
 P^{\rm target}_{ii}=
     (zI+C_i^\top(zI+X^\top X)^{-1} C_i)^{-1}. \tag{16}
$$
由于 $X^\top X\preceq C'I$，只需 $C_i$ 的最小奇异值有正常数下界。这个结论及整段论证都允许预先删去任意一行。与 §3 一样，只需取多项式次并集。

**矩形符号矩阵。** 条件于图与 $t$，给每行唯一缺少的另一端坐标补一个独立的符号除以 $\sqrt p$。补入矩阵每行只有一个位置，每列至多 $\log^2 p$ 个位置，所以算子范数至多 $\log p/\sqrt p$。补全后 $C_i$ 是独立均匀符号阵 $Z$ 除以 $\sqrt p$，行数 $N=4p+\widetilde O(\sqrt p)$，列数 $d_0=2p-1$。以下说明 $c\sqrt p\le s_{\min}(Z)\le\|Z\|_{\rm op}\le C\sqrt p$ 除概率 $e^{-\Omega(p)}$ 外成立。

- 上界用两侧单位球的 $1/4$ 网和一维符号和尾界。对固定单位向量 $x$，单行投影的二阶矩为 1、四阶矩至多 3，故由 Cauchy 不等式有 $\Pr(|Z_e x|\ge1/2)\ge3/16$。独立行的二项下尾给出 $\Pr(\|Zx\|\le c_1\sqrt p)\le e^{-c_2p}$，$c_1,c_2>0$ 固定。
- 取固定 $h<c_1/(8C)$。支撑至多 $\alpha p$ 的单位向量有一个半径 $h$ 的网，点数至多 $\sum_{l\le\alpha p}\binom{d_0}l(1+2/h)^l$。取固定 $\alpha>0$ 足够小使其至多 $e^{c_2p/2}$。结合上界，距这些稀疏单位向量至多 $h$ 的单位向量都有 $\|Zx\|\ge c_1\sqrt p/2$。
- 余下的单位向量至少有 $\lfloor\alpha p\rfloor$ 个坐标的绝对值不小于 $h/(4\sqrt p)$。否则截到这些坐标再归一化，距离至多 $2\sqrt{2p}\,h/(4\sqrt p)<h$。给定其余坐标的符号，把这些较大坐标的系数改为正再看所有正符号的子集。若子集严格包含，符号和之差至少为 $h/(2\sqrt p)$。故长度小于此值的区间对应反链，概率至多 $C_0/\sqrt p$。确实，随机排列逐个加入元素的链最多遇到一项，得反链大小至多中间二项式系数，该系数与 $2^{\lfloor\alpha p\rfloor}$ 之比为 $O(p^{-1/2})$。覆盖 $[-u,u]$ 得 $\Pr(|Z_e x|\le u)\le C_3(u+p^{-1/2})$。
- 取固定小 $u>0$，在最后一类向量内取半径 $u/(8C)$ 的网。若其中某向量有 $\|Zx\|\le u\sqrt p/8$，对应网点的范数至多 $u\sqrt p/4$，至少 $3p$ 行的投影绝对值不超过 $u$。并集界至多 $(1+16C/u)^{2p}2^{5p}(2C_3u)^{3p}$。取足够小的 $u$ 即指数衰减。

至此 (16) 的右边算子范数有常数上界。入射行与目标列块的估计都先在同一参数网上证明，再按 §3.3 延拓。

### 4.2　重新估计条件二次型

回到 (10)。删一行后每个目标块的算子范数均至多 $C$。由于 $P^{(e)}$ 半正定，任意两个目标间的交叉块范数也至多 $C$，这是对应两坐标子空间的 Cauchy 不等式。因此，给定除 $e$ 外的行，在这些块界成立时，
$$
 \left\|p^{-1}D_e P^{(e)} L D_e^\top\right\|_{\rm op}\le C'/p,
 \qquad
 \left\|p^{-1}D_e P^{(e)} L D_e^\top\right\|_F^2\le C''/p ,
 \qquad L=I\ \text{或}\ L_{ij}.
$$
第一式只涉及至多三个目标，第二式用输入维数至多 $2p$。应用 §2 的行二次型界可把两种 $X$ 的一致误差降为 $\widetilde O(p^{-1/2})$。条件均值的替换误差也降到 $O(1/p)$，因 $P^{(e)}-P$ 秩至多一，在所用的几个目标组成的坐标子空间上的压缩范数为 $O(1)$。这里按 §3.1 的同一逻辑，只条件化于**删行矩阵**，再和其余事件相交。

在 (11) 和 (13) 中再算一遍，有
$$
 \max_{i\ne j}|T_{ij}|\le\widetilde O(p^{-1/2}),\qquad
 R_{ee}=1/(z+t_i+t_k)+\widetilde O(p^{-1/2}).
$$
(14) 第二式也有 $\widetilde O(p^{-1/2})$ 误差。按 (15) 的证明先只估计 $D_x=\max_i|t_i-\bar t|$。这一步只用组间混合和 (14) 第二式，没用 (12)，故 $D_x\le\widetilde O(p^{-1/2})$。因此全部 $R_{ee}$ 在 $1/(z+2\bar t)$ 周围只偏差 $\widetilde O(p^{-1/2})$，改用共同均值 $\bar r(z)$ 也成立。现在才用 (12)。由 $(d-m)/(2p^2 z)=\widetilde O(b^2)$，有
$$
 |\bar t-t(z)|+|\bar r(z)-r(z)|\le\widetilde O(b^2).
$$
这证明 (1) 最后一行以及 (5) 中有关 $R$ 的结论。特别地，在 $z$ 很小时，整体迹偏差可大于逐行相对共同值的偏差。

## 5　协方差和高斯绝对值

### 5.1　导数保持精度

直接求导得 $2K=R(\eta)-\eta R'(\eta)$。不能对 (1) 的误差直接求导。对 $R(z)_{ee}-\bar r(z)$ 和 $\bar r(z)-r(z)$ 两种误差函数，置 $z=\eta(1+x)$。它在 $|x|\le1/2$ 解析且模至多 $C/\eta$，因为 $z/(z^2+\lambda^2)$ 是 $(z\pm\mathrm i\lambda)^{-1}$ 的平均，$r(z)$ 在该小圆盘内解析有界。取 Taylor 多项式至 $h=\lceil20\log p\rceil$ 阶，实区间 $|x|\le1/4$ 上余项至多 $C2^{-h}/\eta$。对多项式 $q_h(x)$，$q_h(\sin u/4)$ 是次数至多 $h$ 的三角多项式，各 Fourier 系数均不超过其上确界。因此
$$
 |q_h'(0)|\le4h(h+1)\max_{|x|\le1/4}|q_h(x)|.
$$
左边也是误差对 $x$ 在零点的导数绝对值。因此 $K_{ee}-\bar k=\widetilde O(p^{-1/2})$，$\bar k-(r(\eta)-\eta r'(\eta))/2=\widetilde O(b^2)$。用 $r(0)=1/2$、$\eta\le b^2$ 得到 (2) 和 (5) 中有关 $K$ 的结论。

### 5.2　权重

给定矩阵后，$v$ 是具有协方差 $K$ 的中心高斯。由 (5) 已证部分，
$$
 \mathbb E_g|v_e|=\sqrt{2/\pi}\,\sqrt{K_{ee}}
  =\bar\mu+\widetilde O(p^{-1/2}),\qquad
 \bar\mu=1/\sqrt{2\pi}+\widetilde O(b^2).
$$
故每顶点绝对值总和的条件均值是 $4p\bar\mu+\widetilde O(\sqrt p)$，换成 $4p/\sqrt{2\pi}$ 时需再加 $\widetilde O(p b^2)=\widetilde O(1/\eta)$。
由 (3)，这一总和关于 $g$ 的 Lipschitz 常数至多 $C\sqrt p$。应用[高斯集中界](groups.md) §2.3 得到 (4) 相应结论。最大坐标直接用高斯尾界。用在 $[-u,u]$ 为 1、在 $[-2u,2u]$ 外为零、中间线性的上包络，同理得到小值计数界，条件均值至多 $Cpu$，Lipschitz 常数至多 $C\sqrt p/u$。仅需对 $p^{-1}\le u\le 1$ 的二进制网取并集，再用单调性，较小 $u$ 的结论平凡。

最后按奇异值分解，
$$
 \operatorname{Cov}_g(A^\top v)
       =\eta^2(P(\eta)-\eta P(\eta)^2)\preceq\eta^2 P(\eta) .
$$
由 (1) 的输入块界，每坐标标准差至多 $C\eta$。每个目标块的均方范数至多 $Cp\eta^2$，范数的 Lipschitz 常数至多 $\sqrt\eta$。因 $p\eta\gg\log p$，高斯集中及并集界给 (4) 的剩余一项。
