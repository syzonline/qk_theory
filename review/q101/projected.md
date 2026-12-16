# Q101　八键时的最大硬行间隔与高斯宽度

**定理。** 使用[半样本构造](promotion.md)的独立 Poisson 硬行模型。两组各 $p$ 位，每对跨组端点平均有八条硬行。保留全部目标，或预先删去一个目标及涉及它的行，保留全部输入。$H$ 是有 $2p$ 个输入的实矩阵，删掉的目标列恒置零。两倍硬行分差记为 $Y_e(H)$。固定常数 $C_0>0$，令
$$
\mathcal C(R)=\left\{H:\ \|H\|_F\le C_0\sqrt p,\quad
\left|\sum_{i\in D} H_{ii}\right|\le R\quad(D=A,B),\quad
Y_e(H)\ge0\quad(\forall e)\right\}.
$$
在任意预先固定的 $0\le R\le p$ 下，以任意多项式精度有
$$
\boxed{\begin{aligned}
\sup_{H\in\mathcal C(0)}\min_e Y_e(H)&\le p^{-0.677},\\
\mathbb E_Z\sup_{H\in\mathcal C(R)}\langle Z,H\rangle&\le p^{1.163}+p^{0.841}R .
\end{aligned}}\tag{1}
$$
第二式的期望只针对独立标准高斯矩阵 $Z$，是给定数据的高斯宽度。此处“任意多项式精度”指对每个固定 $D_*>0$，充分大 $p$ 下失败概率至多 $p^{-D_*}$。可对全部单列删除及预定的多项式个 $R$ 取并集。原分层抽样由[硬行耦合](width-errors.md)转移后，成功概率趋于 1。[全部检索比较](close.md)只需第一式及第二式的 $R=p^{0.165}$ 版本。§4 给出同一证明达到的更强幂次。

## 1　为什么比较两个量

用独立高斯项同时生成正交象限中的对偶权重和一个随机线性目标。适当加权再相加，得到对所有 $H\in\mathcal C(R)$ 的估计
$$
\mathcal Y+\sqrt{p\eta}\,\langle Z,H^\circ\rangle
\le\widetilde O\big(p^{1.322}+pR+p^{-0.318}\mathcal T\big),\qquad
\mathcal Y=\sum_{e\in S}|v_e|Y_e(H),\qquad
\mathcal T=\sum_{e\in S}Y_e(H).\tag{2}
$$
其中 $H^\circ$ 去掉对角，$v,S$ 见下文。$\widetilde O$ 只省略固定的对数幂和常数。$\mathcal Y$ 控制最小分差。另一个非负项 $\mathcal T$ 的系数很小，但它仍可能远大于 $\mathcal Y$。为控制这项，§3 才把问题限制到给定优化规则的解，在单行上应用[重抽定理](promotion.md)。两次使用分别选取最大间隔解和高斯线性目标的最大解，最后得到 (1) 中的两个上确界。

## 2　同时界的推导

记 $\eta=p^{-0.68},\ \beta=p^{-0.36},\ L=p^{0.002}$。使用[重抽证明式 (1)](promotion.md)的 $v,S,w$ 和同一个 $Z$。本节把 $A$ 用于半样本 $S$ 中的设计矩阵，列分组只在取组内和时用到。$B$ 表示 $S$ 中每条行与两端的无符号关联矩阵，每行 $b_e^\top=(e_i+e_j)^\top$。令 $a_i=H_{ii}$，只计保留目标。写 $D_\sigma=\operatorname{diag}(\sigma_e:e\in S)$、$F_e=t_e(E_{ij}+E_{ji})$、$F(H)_e=\langle F_e,H\rangle$，其中 $E_{ij}$ 是矩阵单位。则
$$
Y=\sqrt p\,D_\sigma A H^\circ+B a+F(H).
$$
由 $v_e=\sigma_e|v_e|$ 及 $w=\sqrt\eta Z+A^\top v_S$，
$$
\mathcal Y+\sqrt{p\eta}\,\langle Z,H^\circ\rangle
=\sqrt p\,\langle w,H^\circ\rangle+
\langle B^\top|v_S|,a\rangle+
\langle D,H^\circ\rangle,\qquad D=\sum_{e\in S}|v_e|F_e .\tag{3}
$$
右边的三项分别是高斯余项、对角偏移和两端的交叉项。

### 2.1　高斯余项与交叉项

条件于半样本支撑和设计，$w$ 的协方差是 $\eta^2P(\eta)$，$P(\eta)=\eta(\eta^2 I+A^\top A)^{-1}$。用[目标块界](resolvent.md)和逐坐标高斯尾界，有 $\|w\|\le\widetilde O(p\eta)$。所以
$$
\sqrt p\,|\langle w,H^\circ\rangle|\le\widetilde O(p^2\eta)=\widetilde O(p^{1.32}) .
$$
对交叉项用[滤波估计](filter.md)式 (1)、(3)、(4a)，在作大小权重划分前保留原始的 $\mathcal T$。得到
$$
|\langle D,H^\circ\rangle|
\le\widetilde O\left(p+p^{3/2}\sqrt\beta+\frac p{\sqrt\beta}
             +\frac{\mathcal T}{\sqrt{p\beta}}\right)
\le\widetilde O\left(p^{1.32}+p^{-0.32}\mathcal T\right).
$$
这里允许 $\sum_i\|H_i\|\le\sqrt{2p}\|H\|_F\le Cp$ 及非零的组内迹。该式对角项的估计用 $\sum_i|a_i|\le Cp$，没有用到迹抵消。选择 $K=R(\eta)$，正是 (3) 中 $v_S$ 的协方差。相关性不妨碍分别证明 $w$ 与 $D$ 的同时事件。

### 2.2　用同一批行抵消对角偏移

记 $\Pi$ 为从保留目标上的向量中减去各组均值的正交投影。令 $d=\Pi B^\top|v_S|$。每个顶点的总权重至多 $Cp$，由[权重界](filter.md)的高斯入射块估计得到。因而
$$
\left|\langle B^\top|v_S|,a\rangle-\langle d,a\rangle\right|\le CpR .
$$
取[关联矩阵估计 §5](incidence.md)与[滤波估计 §6](filter.md)中同一个修正向量 $q$，即前一文中的 $u$。具体地，$R_z=z(z^2I+AA^\top)^{-1}$，$\bar r_z$ 为它的对角均值，$\mu_e=\mathbb E|N(0,(R_\eta)_{ee})|$。取
$$
\begin{aligned}
\tau&=\bar r_\beta\,\mathbb E_{X\sim N(0,\bar r_\eta)}[\operatorname{sgn}(X)\sin(LX)],\\
h^{(-e)}&=\frac{d-\Pi b_e(|v_e|-\mu_e)}{4p\tau},\qquad
z_e=\sin(Lv_e)b_e^\top h^{(-e)},\qquad q=R_\beta z .
\end{aligned}
$$
每行在形成振荡系数前，先去掉该行的中心化绝对值。由上述两项估计，以任意多项式精度，
$$
\|\Pi B^\top D_\sigma q-d\|_2\le p^{0.69},\qquad
\|q\|_\infty\le\widetilde O(p^{-0.318}),\qquad
\|A^\top q\|_2\le\widetilde O(p^{0.322}).\tag{4}
$$
这里不需 $q$ 本身提供非负乘子。利用 (4) 估计对角偏移与修正的差，
$$
|\langle d,a\rangle-\langle D_\sigma q,Ba\rangle|
\le p^{0.69}\|a\|_2+C p\|q\|_\infty R .
$$
第二项来自去掉投影后的组均值，使用最大度数 $O(p)$。再按 (3) 前的行等式，
$$
\langle D_\sigma q,Ba\rangle
=\langle D_\sigma q,Y\rangle-\sqrt p\,\langle A^\top q,H^\circ\rangle
  -\langle D_\sigma q,F(H)\rangle .
$$
由于 $Y\ge0$，第一项至多 $\|q\|_\infty\mathcal T$。第二项的绝对值至多 $\widetilde O(p^{1.322})$。最后，重数 $n_{ij}$ 满足 $\sum_{ij}n_{ij}^2=O(p^2)$，故 $\|F(H)\|_1\le Cp\|H\|_F\le Cp^{3/2}$，第三项至多 $\widetilde O(p^{1.182})$。这样从 (3) 得 (2)。

上述同时界均在原始 Poisson 模型中以任意多项式精度成立。若预先少了一个目标，所有用到的逆矩阵界仍见[删目标的说明](promotion.md) §1。式 (3) 左侧的量有固定阶的多项式矩界，故在以下取期望时可以直接删去 (2) 不成立的事件，付出任意预定的 $p^{-D_*}$ 误差。无需在坏事件上对 $\tau^{-1}$ 单独积分。

## 3　只在选定解上吸收无权重的项

取[重抽定理](promotion.md)允许的指示函数 $J$，即在单行重抽保留选解时也不变。固定 $r=p^{-0.23}$。先在原概率空间上对 (2) 乘以 $J$ 取期望，再用[式 (8)](promotion.md)第一行，
$$
\mathbb E[J\mathcal T]\le
 C p^{0.23}\mathbb E[J\mathcal Y]+C p^{1.54}\mathbb E J+p^{-D_*}.
$$
因此乘 $\mathcal Y$ 的额外系数至多 $\widetilde O(p^{-0.088})$，其余新增项为 $\widetilde O(p^{1.222})\mathbb E J$。吸收后
$$
\tfrac12\mathbb E[J\mathcal Y]+p^{0.16}\mathbb E[J\langle Z,H^\circ\rangle]
\le\widetilde O(p^{1.322}+pR)\mathbb E J+p^{-D_*}.\tag{5}
$$
两种选择都先固定优化目标，最后用最小 $\|H\|_F^2+\lambda^2$ 打破平局。应用[重抽证明 §3](promotion.md)时，基础域只含范数、迹与 $\lambda$ 的界，所有 $Y_e(H)\ge\lambda$ 均作为逐条加入的约束。

**最大间隔。** 取 $R=0$，在 $\mathcal C(0)$ 上最大化满足 $0\le\lambda\le1,\ Y_e(H)\ge\lambda$ 的 $\lambda$。取 $J=\mathbf1_{\{\lambda>p^{-0.677}\}}$。$H,\lambda$ 在给定实际硬行后与 $Z$ 独立，因为[半样本构造](promotion.md)先取独立 $\sigma$ 再解象限问题，故第二项期望为零。另一方面 $\sum_{e\in S}|v_e|\ge cp^2$，除任意多项式小的概率外成立。于是
$$
c' p^{1.323}\mathbb EJ\le\widetilde O(p^{1.322})\mathbb EJ+p^{-D_*}.
$$
故超出所述阈值的事件有任意多项式小的概率。因阈值小于 1，事先截断 $\lambda$ 不改变这一事件。

**高斯宽度。** 固定 $\lambda=0$，在 $\mathcal C(R)$ 上最大化 $\langle Z,H^\circ\rangle$，令 $J$ 指示该值超过 $(p^{1.163}+p^{0.841}R)/3$。由 (5) 和 $\mathcal Y\ge0$，又有
$$
\tfrac13(p^{1.323}+p^{1.001}R)\mathbb EJ
 \le\widetilde O(p^{1.322}+pR)\mathbb EJ+p^{-D_*}.
$$
所以 $\mathbb E J$ 仍任意多项式小。对数据使用条件 Markov，不计任意多项式小的概率，给定数据后对 $Z$ 的成功概率至少 $3/4$。上确界是 $C_0\sqrt p$-Lipschitz 函数，由[高斯集中](groups.md)知其条件均值只需在上述界上增加 $O(\sqrt p)$。独立的对角高斯项另增至多 $C_0\sqrt p\,\mathbb E\|\operatorname{diag}Z\|=O(p)$。这两个余量均能吸收，得到 (1)。

## 4　同一估计可达到的更强幂次

式 (1) 保留了明确的幂次余量。允许对数因子后，对于相同的抽样、域和量词，可以达到
$$
\boxed{\begin{aligned}
\sup_{H\in\mathcal C(0)}\min_e Y_e(H)&\le\widetilde O(p^{-3/4}),\\
\mathbb E_Z\sup_{H\in\mathcal C(R)}\langle Z,H\rangle
    &\le\widetilde O(p^{9/8}+p^{7/8} R).
\end{aligned}}\tag{6}
$$
这里依然在 $p\to\infty$ 时给出上界，没有对应的同阶下界。

取
$$
\eta=p^{-3/4},\qquad \beta=p^{-1/2},\qquad L=(\log p)^3.
$$
[正则逆矩阵引理](resolvent.md)允许这一参数。[正弦校正 §5](incidence.md)只需 $\max_{e\ne f}|(R_\eta)_{ef}|\le\widetilde O(p^{-1/8})$ 使有限阶矩中涉及的 $O(\log p)$ 个坐标仍一致非退化。$e^{-cL^2}$ 足以压低 $\exp(C\log^2p)$ 个单项式的总误差。式 (4) 的三个右端因而可依次换为
$$
\widetilde O(\sqrt{p/\beta})=\widetilde O(p^{3/4}),\quad
\widetilde O(1/\sqrt{p\beta})=\widetilde O(p^{-1/4}),\quad
\widetilde O(\sqrt{p\beta})=\widetilde O(p^{1/4}).
$$
后两式用[滤波估计 §6](filter.md)。把它们代入 (3) 后，各项都在下式允许的阶内，
$$
\mathcal Y+p^{1/8}\langle Z,H^\circ\rangle
 \le C(\log p)^b\left(p^{5/4}+pR+p^{-1/4}\mathcal T\right).
$$
具体地，$p^2\eta=p^{3/2}\sqrt\beta=p/\sqrt\beta=p^{5/4}$。对角校正的误差乘 $\|a\|$ 至多 $\widetilde O(p^{5/4})$，校正的能量项乘 $\sqrt p\,\|H^\circ\|_F$ 及交叉项乘 $\|F(H)\|_1$ 后均在同一阶。常数 $C,b$ 可先根据所需失败概率固定。

再取 $r=p^{-1/4}(\log p)^{b+2}$。它在[重抽引理 §2.3](promotion.md)的范围内。此时 $\mathbb E[J\mathcal Y]$ 的额外系数为 $O((\log p)^{-2})$，可以吸收，新增余项 $\widetilde O(p^{-1/4}p^2r^2)=\widetilde O(p^{5/4})$。式 (5) 改为
$$
\tfrac12\mathbb E[J\mathcal Y]+p^{1/8}\mathbb E[J\langle Z,H^\circ\rangle]
\le C'(\log p)^{b'}(p^{5/4}+pR)\mathbb E J+p^{-D_*}.
$$
分别取 $J$ 指示 $\lambda$ 或高斯目标超过 (6) 中的量级，右端对数幂再增加 1 即可。余下同 §3，比较 $p^{5/4}/p^2$ 和 $(p^{5/4}+pR)/p^{1/8}$ 得 (6)。

## 5　复核

在 `review/checks-indep` 运行 `/usr/bin/python3 -IB q101_projected.py > out/q101_projected.txt`。[脚本](../checks-indep/q101_projected.py)按有理数核对高斯协方差、固定一行时的 64 种支撑斜率、单行重抽矩、随机划分的两条恒等式和两版幂次。[结果](../checks-indep/out/q101_projected.txt)中对 $g=e$ 的重合标号单独扣回了重复次数。
