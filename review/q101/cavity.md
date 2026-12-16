# Q101　临界八键的列长和删列比较

**结论。** 两组各 $p$ 位、每个查询取 8 个负键时，硬约束允许的偏离方向在每一列上都比 $\sqrt p$ 小一个固定幂次。负对角元由删列后的高斯宽度控制，正对角元由删列后重建一个可行解控制。直接训练还有一个性质。以趋于 1 的概率，只用恰翻两位的硬行求最小 Frobenius 范数解，就得到原全部约束的同一个最优解。

## 1　记号与界

沿用[临界方向引理](critical.md)的 $W=\{I,T\}^\perp$，$T=\operatorname{diag}(I_p,-I_p)$，$L(H)=\sum_i\|H_i\|_2$。下标 $i$ 指第 $i$ 列。硬行 $e$ 含跨组的一对端点 $i,j$ 和均匀查询符号 $s_e\in\{\pm1\}^{2p}$，两倍分差为
$$
r_{ei}(H)=s_{ei}s_e^\top H_i,\qquad
Y_e(H)=r_{ei}(H)+r_{ej}(H).
$$
按[硬行耦合](width-errors.md) §1.1，每一对可先独立取 $\operatorname{Pois}(8)$ 次、每次独立抽查询，最后把只涉及硬行的高概率事件转回原模型。定义
$$
\mathcal H=\{ H\in W:L(H)=p,\ Y_e(H)\ge0\text{ 对每一条硬行}\}.
$$
取 $\rho=1/1000$，$\xi=1/80000$。用到[对角元估计](diagonal.md)式 (2) 和[硬行间隔上界](ridge.md)式 (1)，即对每个 $H\in\mathcal H$，
$$
\sum_i |H_{ii}|\le C p^{1-\rho/2},\qquad
\min_e Y_e(H)\le C p^{-1/2-\xi}.\tag{1}
$$
本页证明，以趋于 1 的概率对**全部** $H\in\mathcal H$ 同时有
$$
\boxed{\quad
\|H\|_F\le C\sqrt p,\qquad
\|\operatorname{diag}H\|_2+\max_i\|H_i\|_2\le C p^{1/2-\xi}.
\quad}\tag{2}
$$
更具体地，若 $a_i=H_{ii}$、$x_+=\max(x,0)$，则
$$
\sum_i(-a_i)_+^2\le C p^{1-\rho/3}\log^2 p,\qquad
\sum_{a_i>C\sqrt{\log p}}a_i\le C' p^{1/2-\xi}.\tag{3}
$$

再令 $G$ 是硬行约束 $Y_e(G)\ge2$ 下的最小 Frobenius 范数解。它也是全部训练约束的直接解，概率趋于 1。若 $G\ne I$，可唯一写成
$$
G=\bar a I+\theta H,\qquad \theta>0,\quad H\in\mathcal H .
$$
对这个方向有更强的估计
$$
\boxed{\quad
\max_i a_i\le C,\qquad
\|\operatorname{diag}H\|_2\le C p^{1/2-\rho/6}\log p,\qquad
\max_i\|H_i\|_2\le C p^{1/2-\rho/4}\sqrt{\log p}.
\quad}\tag{4}
$$
以上均不预设 $\mathcal H$ 非空。式 (2)–(4) 仍容许个别列远大于 $p^\xi$，因此单靠它们还没有排除整个测试立方体上存在严格误选。结合[更强的间隔与宽度](projected.md)，[最坏列定理](close.md)完成了对两类最优解的证明。

## 2　删去同一组的一批列

取同一组内任意 $t$ 个位置组成 $J$，删去这些列及其接触的全部硬行。记删去的行集为 $E(J)$，每行另一端为 $l(e)$。写
$$
\lambda_t=\log(ep/t),\qquad n_{J,l}=\#\{e\in E(J):l(e)=l\}.
$$
对固定 $J,l$，$n_{J,l}$ 为均值 $8t$ 的 Poisson 变量。由指数矩和 $\binom pt\le e^{t\lambda_t}$，以趋于 1 的概率对全部 $t,J,l$ 有 $n_{J,l}\le C t\lambda_t$。常数可取到使每个尾概率至多 $e^{-10t\lambda_t}$。同时采用[硬行二阶矩界](groups.md)式 (3)，即每列在相邻全部训练行上的平方和至多 $Cp$ 倍该列范数平方。

定义 $\mathcal D_J$ 为满足以下条件的全部 $D$，
$$
D_j=0\ (j\in J),\quad L(D)\le p,\quad
\operatorname{tr}D\le C_0p^{1-\rho/2},\quad
Y_e(D)\ge0\ (e\notin E(J)).
$$
这里 $C_0$ 取 (1) 的常数。将 $H\in\mathcal H$ 的 $J$ 列置零，所得矩阵属于 $\mathcal D_J$。此集合本身只依赖保留的行。条件在全部端点上，它与被删行的查询符号独立。

### 2.1　宽度随删去列数的变化

以下可只取 $t=1,2,4,\ldots\le p$。令 $Z$ 为独立的标准高斯矩阵。以趋于 1 的概率同时对上述 $t$ 及全部 $J$ 有
$$
w_J:=\mathbb E_Z\sup_{D\in\mathcal D_J}\langle Z,D\rangle
\le C p^{3/2}\left(p^{-\rho/4}+\sqrt{\lambda_t}(t/p)^{1/4}\right).\tag{5}
$$
先在原来的**全部硬行**上证明一个统一估计，因而无需对每个 $J$ 分别进行高斯比较。

取 $B=4\sqrt{\lambda_t}$，令 $g,g'$ 为独立标准高斯，
$$
U=\min((g+g')_+,B),\quad b_B=\mathbb E U,\quad
F_B(D)=B\sum_e(-Y_e(D))_++8 b_B p\operatorname{tr}D.
$$
在 $D\in\mathcal D_J$ 上，只有 $E(J)$ 的行能贡献第一项。按另一端 $l$ 用 Cauchy 不等式，该端总贡献在乘以 $B$ 前至多 $C\sqrt{t\lambda_t p}\,\|D_l\|$。故
$$
F_B(D)\le C p^2 u_t,\qquad
u_t=p^{-\rho/2}+\lambda_t\sqrt{t/p}.
$$

取 $\epsilon=c\sqrt{u_t}$，$c>0$ 为充分小的固定常数。使用[八键宽度证明](eight.md)式 (12) 的下列版本。在硬行和 $Z$ 共同取样下，以趋于 1 的概率对全部 $L(D)\le p$ 和上述 $t$ 同时有
$$
F_B(D)-\epsilon\sqrt p\,\langle Z,D\rangle
\ge -C p^2\left(p^{-\rho}+e^{-4\lambda_t}+\epsilon^2\right).\tag{6}
$$
说明参数变化。仍取[临界方向证明 §2–3](critical.md)的 $R_p=p^{1/100}$，$4\le B\le 4\sqrt{1+\log p}$。单列下界只用固定截断 4，故 $\epsilon$ 取小常数以内即可吸收大列上的线性项。临界方向证明中的替换、投影、集中和删列误差均仍为 $O(p^{2-\rho})$。在 $\|Z\|_{\rm op}\le C\sqrt p$、$\max|Z_{ij}|\le C\log p$ 上，稀疏及低秩部分的线性项至多
$$
C\epsilon\sqrt p\left(p^{1.45}\log p+\sqrt p\,p^{1/6}\sqrt{2p}\,R_p\right)
=o(p^{2-\rho}).
$$
在逐列高斯比较中，$q=\mathbb E(gU)\ge1/2-e^{-B^2/4}$、$l=\mathbb E U^2\le1$ 且 $l\ge c_1>0$。因此 $8q-4\sqrt l\ge-8e^{-4\lambda_t}$。与原证明一样，将偏移与高斯向量 $w_i$ 合并后有
$$
\big\|\|u^{(i)}\|w_i-\epsilon\sqrt p Z_i\big\|
\le4p\sqrt l+C(p^{2/3}+\epsilon^2p),
$$
这里 $u^{(i)}$ 是接触 $i$ 的行权重向量。上界用 $|\langle Z_i,w_i\rangle|\le Cp^{2/3}$ 及 $l$ 的正下界。乘高秩部分的各列范数再求和，总损失至多 $C(p^{5/3}+\epsilon^2p^2)$。得 (6)。上述比较中共同的图与高斯范数条件只取一次，各个 $t$ 的冻结位置并集、非冻结符号集中及系数尾界在原估计下均小于任意固定负幂，允许再对 $O(\log p)$ 个 $t$ 取并集。

由 (6)，对满足 $F_B(D)\le C p^2 u_t$ 的全部候选，有 $\langle Z,D\rangle\le C p^{3/2}\sqrt{u_t}$。以趋于 1 的硬行概率，这个同时界对 $Z$ 的条件概率至少为 $3/4$。每个上确界是 $p$-Lipschitz 函数，由[高斯集中](groups.md) §2.3，期望至多再加 $O(p)$。得 (5)。

### 2.2　控制被删行上的另一端

对每个固定 $J$，给定全部端点及保留行的符号，写
$$
Z_J=\sup_{D\in\mathcal D_J}\sum_{e\in E(J)}|s_e^\top D_{l(e)}|,\qquad
n_*=\max_l n_{J,l}.
$$
对这个条件抽样有
$$
\mathbb E Z_J\le p n_*+C\sqrt{n_*}\,w_J.\tag{7}
$$
第一项控制各固定 $D$ 的均值，因 $\mathbb E|s_e^\top D_l|\le\|D_l\|$。中心项用独立副本取差，再在每行交换两个副本，得到上界 $2\mathbb E\sup_D\sum_e\delta_e|s_e^\top D_{l(e)}|$，$\delta_e$ 为额外独立公平符号。去掉绝对值只会增大这个上界。逐行固定其余符号，对当前行的两种选择先分别取上确界，即比较
$$
\sup_{D,D'}\{b_D+b_{D'}+|x_D|-|x_{D'}|\}
\le\sup_{D,D'}\{b_D+b_{D'}+|x_D-x_{D'}|\}.
$$
右侧交换 $D,D'$ 可去掉差的绝对值，$b_D$ 表示其他行的和。现在 $\delta_e s_e$ 仍是独立均匀符号向量。对每个符号乘以独立的 $|g|/\mathbb E|g|$，由 Jensen 取上确界的期望只增不减。此时各列的高斯方差为 $n_{J,l}$ 乘共同常数，用独立高斯补齐至 $n_*$ 再用一次 Jensen，即得 (7)。

翻转任一行的一个符号，在原极大点 $D$ 上比较，$Z_J$ 的正下降量至多为相应坐标绝对值的两倍。全部翻转的正下降量平方和至多为 $4n_*\|D\|_F^2\le4n_*p^2$。由[符号单侧熵界](separate.md)式 (11) 后的证明，超过 (7) 右侧 $C p t\lambda_t$ 的概率至多 $e^{-6t\lambda_t}$，这里用了 $n_*\le C_1 t\lambda_t$，增大第一个常数即可。对全部 $J$ 取并集，结合 (5)，得
$$
Z_J\le C\left[p t\lambda_t+
p^{3/2}\sqrt{t\lambda_t}\left(p^{-\rho/4}+\sqrt{\lambda_t}(t/p)^{1/4}\right)\right].\tag{8}
$$
这里先对各自可见的 $w_J$ 使用条件界，最后才与 (5) 的共同事件取交。没有在给定共同事件后继续假设符号独立。

### 2.3　大列中必须有多少正对角元

由[单列引理](column.md)取 $k=8,B=4$，对某个常数 $C_2>0$ 定义
$$
d_j=(\|H_j\|-C_2a_j)_+ .
$$
该引理保证对全部列同时有 $cp d_j\le\sum_{e\ni j}(-r_{ej}(H))_+$。硬行可行性给 $(-r_{ej}(H))_+\le|r_{e,l(e)}(H)|$，故 $cp\sum_{j\in J} d_j\le Z_J$。在每一组内将 $d_j$ 降序排列，记第 $t$ 大值为 $d_{(t)}$。式 (8) 先用于最大的 $t$ 项，再用不超过 $t$ 的最大二次幂，得对所有 $1\le t\le p$，
$$
d_{(t)}\le C\left[\lambda_t(p/t)^{1/4}+
 p^{1/2-\rho/4}\sqrt{\lambda_t/t}\right].\tag{9}
$$
平方求和时，第一项用 $\int_0^1 x^{-1/2}\log^2(e/x)\,dx<\infty$，第二项的平方和至多 $C p^{1-\rho/2}\log^2p$。因此
$$
\sum_i d_i^2\le Cp,\qquad
\max_i d_i\le C p^{1/2-\rho/4}\sqrt{\log p}.\tag{10}
$$
又令 $t_0=\lfloor p^{1-2\rho/3}\rfloor$，则 $d_{(t_0)}\le C p^{\rho/6}\log p$，前 $t_0$ 项的平方和至多 $C p^{1-\rho/3}\log^2p$。其余项用 $(-a_j)_+\le d_j/C_2$ 和 (1) 中的对角绝对值总和，即得 (3) 第一式。

## 3　把删去的列放回去

### 3.1　单列不等式有低代价解

固定一列 $j$，令 $V_j$ 的各行是 $(s_{ej}s_{ei})_{i\ne j}$，遍历 $e\ni j$。以趋于 1 的概率，对全部列和每个向量 $z$ 有
$$
\sqrt p\,\|z\|_2\le C(\|V_j^\top z\|_2+\|z\|_1).\tag{11}
$$
给定端点，行数至多 $9p$，每一列的这个设计矩阵有独立符号元素。固定单位向量 $z$，$V_j^\top z$ 的坐标独立，均有方差 1、四阶矩至多 3、尾界 $2e^{-x^2/2}$。平方和小于 $p/2$ 或大于 $C_3p$ 的概率至多 $e^{-c p}$，前者用 $e^{-x}\le1-x+x^2/2$，后者用固定小正数的指数矩，$C_3$ 取大。先用固定大 $C_3$ 和 $1/4$ 网得到 $\|V_j\|_{\rm op}\le C_4\sqrt p$，因上尾指数系数可任意增大。再在所有至多 $m=\lfloor c_0p\rfloor$ 个坐标的支撑上取半径 $1/(4C_4)$ 的网，网的对数规模至多 $C c_0p\log(C/c_0)$。取 $c_0$ 足够小，即得每个这类支撑上都有 $\|V_j^\top z\|\ge c\sqrt p\|z\|$。截取任意 $z$ 中最大的 $m$ 个绝对值，剩余部分范数至多 $\|z\|_1/\sqrt m$。结合算子范数上界即得 (11)。

设为恢复被删行需要第 $j$ 列给出至少 $b_e$ 的分差，$e\ni j$。由 (11)，对 $z\ge0$ 有
$$
\langle z,b\rangle\le R(\mathbf1^\top z+\|V_j^\top z\|),\qquad
R=C\|b\|/\sqrt p .
$$
故存在对角元为 $R$、非对角部分范数不超过 $R$ 的列满足全部这些不等式。否则将 $b$ 与闭凸集合
$R\mathbf1+V_j\{x:\|x\|\le R\}-\mathbb R_+^{|E_j|}$
严格分离，分离向量必须非负，违反上式。这里 $E_j=E(\{j\})$。这个存在性结论对给定设计矩阵的**所有** $b$ 成立。

### 3.2　控制同时恢复的总代价

固定 $J$ 和半径 $B\ge\sqrt p$。在保留的行上，取满足下式的最小迹矩阵 $D$，
$$
D_j=0\ (j\in J),\qquad L(D)\le p,\qquad \|D\|_F\le B,\qquad
Y_e(D)\ge0\ (e\notin E(J)).
$$
该集合紧且含零，同迹时取最小 Frobenius 范数解。**这次只给定保留的行，包括它们的端点和计数。** 被删去的各对的计数仍独立服从 $\operatorname{Pois}(8)$，查询也独立。所需分差取 $b_e=-r_{e,l(e)}(D)$，其中 $e\in E(J)$。若对保留的列均有 $\|D_l\|\le M$，则对 $0\le v\le c/M^2$，
$$
\mathbb E\exp\left(v\sum_{e\in E(J)} b_e^2\right)
\le \exp(C v t\|D\|_F^2)\le \exp(C v t B^2).\tag{12}
$$
这是上述条件概率下的估计。事实上 $b_e^2=(s_e^\top D_l)^2$，单次抽样用符号和尾界积分得 $\mathbb E e^{v b_e^2}\le1+C v\|D_l\|^2$，再用 Poisson 指数矩即可。

取 $M=B$，以失败概率至多 $e^{-8t\lambda_t}$ 得 $\sum b_e^2\le C t\lambda_t B^2$。对两组内全部非空 $J$ 和 $\sqrt p\le B\le 4p$ 的所有二次幂取并集。由于 $J$ 在同一组，一条硬行最多接触 $J$ 的一列。按 (11) 逐列恢复，得到满足全部硬行 $Y_e(\widehat D)\ge0$ 的矩阵，且
$$
\sum_{j\in J}\|\widehat D_j\|\le C_5 t B\sqrt{\lambda_t/p}.\tag{13}
$$
这里使用了 $\sum_{j\in J}\|b_{E_j}\|\le\sqrt t\,(\sum_{e\in E(J)}b_e^2)^{1/2}$。式 (12) 只要求用于恢复的 $D$ 是保留行的函数，(11) 和 (12) 的事件最后取交。

### 3.3　把正对角总量转成更大的最小间隔

现在给定任一 $H\in\mathcal H$。取不小于 $P=\max(\sqrt p,\|H\|_F)$ 的最小二次幂 $B$，在一组内取
$$
J=\{j:a_j>2 C_5 B\sqrt{\log(ep)/p}\},\qquad
A_J=\sum_{j\in J}a_j .
$$
若 $J$ 非空，将 $H$ 的 $J$ 列置零给 §3.2 一个候选，所以其最小迹至多 $-A_J$。式 (13) 给 $\operatorname{tr}\widehat D\le-A_J/2$，且 $L(\widehat D)\le p+A_J/2\le 3p/2$。此时 $J$ 允许依赖所有数据，因 (13) 已对全部 $J$ 同时成立。

把 $\widehat D$ 正交投影到 $W$，即从每一组的对角元分别减去组内均值，所得矩阵记为 $D_0$。有 $L(D_0)\le2L(\widehat D)\le3p$，每条硬行的分差则增加 $-\operatorname{tr}\widehat D/p\ge A_J/(2p)$。故 $D_0\ne0$，归一化至 $L=p$ 后用 (1)，得到
$$
A_J\le C p^{1/2-\xi}.
$$
在两组分别使用此结论。较小的正对角元按阈值乘以 (1) 的总量估计，较大的用总量的平方，得
$$
\sum_i(a_i)_+^2\le
 C B p^{1/2-\rho/2}\sqrt{\log p}+C p^{1-2\xi}.\tag{14}
$$
而 $\|H_i\|\le d_i+C_2(a_i)_+$，$B\le2P$。由 (10)、(14) 得
$$
P^2\le C p+C P p^{1/2-\rho/2}\sqrt{\log p}.
$$
所以 $P\le C\sqrt p$，这也把 $J$ 的阈值降到 $C\sqrt{\log p}$，证明 (3) 第二式。再用 (14)、(3) 第一式和 (10) 即得 (2)。

## 4　直接训练的正对角偏移有常数上界

以下暂只用硬行。因为 $Y_e(T)=0$ 且最小 Frobenius 范数解 $G$ 唯一，$\langle G,T\rangle=0$。又 $I$ 可行，故 $\|G\|_F\le\sqrt{2p}$，于是 $\bar a=\operatorname{tr}G/(2p)\le1$，$\|G\|_*\le2p$。若 $G\ne I$，则 $\theta=L(G-\bar a I)/p>0$ 及 $H=(G-\bar a I)/\theta\in\mathcal H$。由[硬行间隔上界](ridge.md)式 (7)，其证明只用硬约束，
$$
0\le \gamma=(1-\bar a)/\theta\le C p^{-1/2-\xi},\qquad
\theta\le C p^{-1/2-\xi}.
$$
令 $D=(G-I)/\theta=H-\gamma I$。它在 $Y_e(D)\ge0$ 下最小化
$$
f_\theta(D)=\operatorname{tr}D+\tfrac12\theta\|D\|_F^2,
$$
这是展开 $\|I+\theta D\|_F^2$ 的结果。由 (2)，$\|D\|_F\le C_6\sqrt p$、$\max_l\|D_l\|\le M=p^{1/2-\xi/2}$ 对充分大 $p$ 成立。

固定 $j$，先只看保留的行，按 §3.2 删去第 $j$ 列。对 $v\in[0,1]$ 的步长 $p^{-4}$ 网格，在
$$
Z_j=0,\quad \|Z\|_F\le C_6\sqrt p,\quad
\max_l\|Z_l\|\le M,\quad
Y_e(Z)\ge0\ (e\notin E_j)
$$
上求 $f_v$ 的最小值，同值时仍取最小 Frobenius 范数。对每个这样的解用 (12)，取指数参数 $c/M^2$，则 $\sum_{e\in E_j}b_e^2>C_7 p$ 的概率至多 $\exp(-c' p^\xi)$。这允许对各个列和全部网格取并集。再按 (11) 恢复第 $j$ 列，只需范数不超过常数的列向量。

取最接近 $\theta$ 的 $v$。在上述球上两个目标之差至多 $O(p^{-3})$。将 $D$ 的第 $j$ 列置零给出删列问题的候选，而恢复后的矩阵可以参与原问题的比较。因此
$$
D_{jj}+\tfrac12\theta\|D_j\|^2\le C+O(p^{-3}).
$$
即 $a_j\le C'$ 对全部 $j$ 成立。结合 (1)、(3) 得到正负对角元的平方和界，再用 (10) 即得 (4)。

## 5　原模型的较易约束和测试风险

### 5.1　从硬行解到原问题

取任何只由硬行决定的矩阵 $G$，满足全部 $Y_e(G)\ge2$、$\|G\|_*\le 2p$。以趋于 1 的概率，它也满足**所有训练约束**。这一步允许同时使用多项式个事先指定的选择规则。选择规则可对所有测试作优化。

具体地，写 $G=\bar a I+bT+\theta H$，$\bar a$ 为对角平均，$b=\langle G,T\rangle/(2p)$，$\theta=L(G-\bar a I-bT)/p$。当 $\theta=0$，硬行和核范数预算给出 $\bar a=1,|b|\le1$，所有合法掩码约束都已满足。以下设 $\theta>0$，则 $H\in\mathcal H$。记 $t_{\min}=\bar a-|b|$，由[硬行间隔上界](ridge.md)式 (7)，
$$
0\le1-\bar a\le C\theta p^{-1/2-\xi},\qquad
t_{\min}\ge c\theta p^{1/2+\xi}.\tag{15}
$$
对任一固定合法掩码 $m$，翻转数 $h=|m|\ge3$。两组各至少占一位，所以标量部分的两倍分差至少是 $2\bar a+(h-2)t_{\min}$。若总分差违反约束，必有
$$
s^\top H P_m s\le-c' h p^{1/2+\xi},
$$
其中 $P_m$ 为掩码的坐标投影。由 (2)，$\|H P_m\|_{\rm op}\le\|H P_m\|_F\le C\sqrt p$，迹的绝对值至多 $C\sqrt{hp}$。因此对均匀查询，违反概率至多 $2e^{-c''h p^\xi}$。

为说明最后的尾界，令 $A$ 是 $H P_m$ 的对称部分再置零对角，仍有 $\|A\|_{\rm op},\|A\|_F\le C\sqrt p$。将坐标以公平符号独立二分为 $B,B^c$，则 $s^\top A s$ 为 $4s_B^\top A_{B,B^c}s_{B^c}$ 对随机二分的均值。由 Jensen，先对一边符号取指数矩，得到至多 $\exp(Cv^2\|A_{B,B^c}s_{B^c}\|^2)$。再将该指数写成标准高斯线性型的指数矩，对另一边符号积分后，上界为
$\mathbb E_g\exp(C'v^2\|A_{B,B^c}^\top g\|^2)$。
按奇异值相乘，当 $|v|\le c_0/\sqrt p$ 时至多为 $\exp(C''v^2 p)$。取 $v=-c_0/\sqrt p$ 并应用 Markov 不等式即可。

现回到原始分层抽样。给定全部硬行后，每个查询未用完的抽样名额在其余 $M-p^2$ 个掩码中均匀无放回分配，$M=(2^p-1)^2$。对每个候选和每个非硬掩码，条件抽中概率至多 $8/(M-p^2)$。将违反的查询数按均匀比例换算，$4^p/(M-p^2)$ 有常数上界，故任意一条较易约束失败的条件概率至多
$$
C\sum_{h=3}^{2p}(2p)^h e^{-c''h p^\xi}=o(p^{-K})\quad\text{对每个固定 }K>0.
$$

特别地，原问题与硬行问题的直接解相同，两种问题的核范数最优值也相同，且原问题的核范数最优解集包含于硬行最优解集。对每个可能的秩，可在硬行最优解中按该秩分别选取严格错误数、非正分差数最多和最少的见证，空集略过。有限整数值保证极值能取到。由上述同时界，原问题和硬行问题的可达最优秩及各秩上的这四个计数极值相同，概率趋于 1。这个结论不需要假定两个核范数最优解集完全相同。

### 5.2　对随机查询和最坏查询分别能说什么

条件在 (2)、(3)、(9)、(15) 的共同事件上。对每个满足硬行与核范数预算且 $\theta>0$ 的 $G$，任一位的两倍测试分差非正都要求
$$
|s^\top H_i|\ge t_{\min}/\theta\ge c p^{1/2+\xi}.
$$
对所有位用符号和尾界，再由 (2)，
$$
\boxed{\quad
\Pr_s\{\exists i:s_i s^\top G_i\le0\}
\le \sum_i\Pr_s(s_i s^\top G_i\le0)
\le e^{-c' p^{4\xi}} .
\quad}\tag{16}
$$
对直接解还可由 (4) 将最后一项改为 $\exp(-c'p^{2\xi+\rho/2}/\log p)$。当 $\theta=0$ 时所有严格误选都不存在，端点可能有平局。对满足 (I) 的实际训练，若极限 $\theta=0$，则 $I$ 也是最优解，[满秩选解](full.md)排除端点。

若问**是否存在某个查询**使第 $i$ 位非正，用 $|s^\top H_i|\le\sqrt{2p}\|H_i\|$，可知这样的列必须满足 $\|H_i\|\ge c_8 p^\xi$。式 (3) 使 $a_i\ge c_8p^\xi/(2C_2)$ 的列至多 $O(p^{1/2-2\xi})$ 个。余下的列要求 $d_i\ge c_8p^\xi/2$。解 (9) 中两项的必要条件，列数至多
$$
C\left(p^{1-4\xi}\log^4 p+p^{1-\rho/2-2\xi}\log p\right)
\le C' p^{1-4\xi}\log^4 p .
$$
这一结论仍是对 $\theta>0$ 的统一界。式 (16) 显著缩小随机查询上的风险，但距离排除 $4^p$ 个查询中的每个例外还差一步。

## 6　联合解的两组对角均值、满秩和列界

### 6.1　最优值决定两种情形

在上述共同高概率事件上，硬行的最小核范数满足以下二选一。这里每个结论同时适用于所有最优解。

1. 最优值等于 $2p$。核范数最优集恰为 $I+bT$、$|b|\le1$，直接解为 $I$。这些矩阵全部满足较易约束，故原问题也有相同结论。
2. 最优值小于 $2p$。在 §5 的分解中必有 $\theta>0$。存在与 $p$ 无关的 $c>0$ 使
$$
\boxed{\quad
\bar a-|b|\ge c,\qquad
\operatorname{sym}G=(G+G^\top)/2\succeq cI,\qquad
\sigma_{\min}(G)\ge c .
\quad}\tag{17}
$$
这里减小了共同常数。原问题也以趋于 1 的概率具有同样的最优值且全部核范数最优解满足 (17)。

若 $I$ 最优，核范数在 $I$ 的梯度为 $I$，沿任一可行线段的方向导数给出 $\operatorname{tr}G\ge2p$。这也是 $I$ 为直接解的充要条件。于是任何核范数最优解都满足 $\bar a=1$。当矩阵的核范数等于迹时，矩阵对称半正定，按奇异值分解逐项取等即可。若 $\theta>0$，[临界方向引理](critical.md)式 (3) 给同组块非零的反对称部分，矛盾。所以第一种情形成立。反过来若最优值小于 $2p$，$\theta=0$ 的可行矩阵均无法最优。

现在考虑第二种情形。对某个硬行核范数最优解，令 $N_*=\|G\|_*$，$Q_*=N_*-2p\bar a\ge0$。从 $G$ 去掉 $bT$ 不改变任何硬行分差。由最优性、$H\in W$、$\bar a\ge1/2$ 和 (2) 得
$$
N_*\le\|\bar a I+\theta H\|_*
\le\sqrt{4p^2\bar a^2+2p\theta^2\|H\|_F^2}
\le 2p\bar a+C p\theta^2 .
$$
对任一同组块 $M=G_{DD}$，设 $t_D=\bar a\pm b$。按[临界方向证明 §1](critical.md)，$\|M\|_*-\operatorname{tr}M\le Q_*$，且
$$
c_0^2p^2\theta^2\le
\|\operatorname{skew}M\|_*^2
\le 2\|M\|_*Q_*
\le 2(pt_D+Q_*)Q_* .
$$
由于 $Q_*\le Cp\theta^2$，消去 $p^2\theta^2$ 后有 $t_D+C\theta^2\ge c_1>0$。式 (15) 和 $\bar a\le1$ 给 $\theta\le C p^{-1/2-\xi}$，因而两组的 $t_D$ 均有正下界。又 $\theta\|H\|_{\rm op}\le C p^{-\xi}=o(1)$，于是对称部分也有正下界。对单位向量 $x$ 用 $\|Gx\|\ge x^\top Gx$，得到 (17)。

取硬行最优集中使 $b$ 最大、最小和使最小奇异值最大、最小的四个见证，紧性保证能取到。按 §5.1，这四个极值也同时传递到原问题。满秩时两个最优解必有相同的正交极因子，因沿它们的线段核范数线性，且核范数的支持线性泛函在可逆矩阵上唯一。若还只相差 $bT$，就必须相同。事实上对共同极因子 $Q$，两解相减会要求 $Q^\top T$ 对称。由 $Q$ 正交可得 $Q_{DD}$ 对称，且 $Q^\top T=TQ$ 等价于 $TQT=Q^\top$。因此 $TQ$ 是对称正交阵。下节给出这个情形不可能的定量理由。这里仍未证明不同非标量部分不能共享同一极因子。

### 6.2　极因子在同组内必有反对称分量

当 (17) 成立，令 $A=\bar a I+bT$，$G=Q P$ 为极分解，$P\succ0$。有
$$
\|Q-I\|_F\le C\theta\sqrt p,\qquad
\|P-A\|_F\le C\theta\sqrt p.
$$
第一式用极因子的 Lipschitz 界。对 $G_i=Q_iP_i$，$P_i\succeq cI$，有
$$
\langle G_1-G_2,Q_1-Q_2\rangle
=\tfrac12\operatorname{tr}[(P_1+P_2)(Q_1-Q_2)^\top(Q_1-Q_2)]
\ge c\|Q_1-Q_2\|_F^2 .
$$
取 $G_2=A$ 即可。第二式用 $P=Q^\top G$。现在
$$
G=P+(Q-I)A+(Q-I)(P-A).
$$
末项核范数至多 $C\theta^2p$。取同组块的反对称部分，得到
$$
c_0 p\theta\le t_D\|\operatorname{skew}Q_{DD}\|_*+C\theta^2p.
$$
所以 $Q_{DD}$ 无法对称，排除了只相差非零 $bT$ 的两解。这一步仅排除一个方向上的非唯一性。

### 6.3　删除一列时如何保留交叉项

对任一满足 (17) 的硬行最优解，记 $D=(G-I-bT)/\theta=H-\gamma I$，$\gamma=(1-\bar a)/\theta$。此时 $D$ 在 $Y_e(D)\ge0$ 下最小化
$$
f_{b,\theta}(D)
=\frac{\|I+bT+\theta D\|_*-\|I+bT\|_*}{\theta}.
$$
沿用 §4 的同一个删列域及球半径上界。将 $b$ 和 $\theta$ 都换成步长 $p^{-4}$ 的网格，分别取 $|b|\le1-c/2$ 与 $0\le\theta\le p^{-1/2-\xi/2}$ 的覆盖，其中 $c$ 取 (17) 的常数。零点延拓为 $f_{b,0}=\operatorname{tr}$。在整个球上两参数换网前后的目标之差至多 $O(p^{-3})$。确实有积分式
$$
f_{b,\theta}(Z)=\int_0^1
\langle Q(I+bT+v\theta Z),Z\rangle\,dv ,
$$
其中 $Q(\cdot)$ 为正交极因子。积分内矩阵的最小奇异值至少为 $c/4$，由 $\theta\|Z\|_F\le C_6p^{-\xi/2}$ 得到。于是 §6.2 的 Lipschitz 界给出所需精度。

给每个网格点选择删列域上的最小解，同值取最小 Frobenius 范数。再用 (12) 及 (11)，多项式个选择同时只需范数不超过常数的列向量即可恢复。恢复使 $f_{b,\theta}$ 增加至多常数，因为单列矩阵的核范数等于该列长度。把真实解的第 $j$ 列置零得到 $D^{(-j)}$，与 §4 相同的目标比较给
$$
f_{b,\theta}(D)-f_{b,\theta}(D^{(-j)})\le C .
$$
令 $Q_0=Q(I+bT+\theta D^{(-j)})$。由凸性及 $\|Q_0-I\|_F\le C\theta\sqrt p$，
$$
C\ge\langle (Q_0)_j,D_j\rangle
\ge D_{jj}-C p^{-\xi}\|D_j\|.
$$
因此 $a_j\le C+C p^{-\xi}\|H_j\|$。结合 $\|H_j\|\le d_j+C_2(a_j)_+$，吸收右端的趋零系数，得到
$$
\boxed{\quad \|H_j\|\le C(1+d_j),\qquad
a_j\le C+C p^{-\xi}d_j.\quad}\tag{18}
$$
对 $d_j$ 排序最大的前 $t_0$ 列使用 §2.3 的平方和界，其余列用 $|a_j|\le\|H_j\|\le C(1+p^{\rho/6}\log p)$ 与 (1) 的对角总量。于是 §1 式 (4) 中的**对角二范数和最大列长**两界同样适用于全部非平凡核范数最优解，包括由 §5.1 传递到的原问题最优解。式 (16) 最后的直接解加强界也可用于它们。对联合解的正对角元，这里得到的是 (18)，还没有直接解的常数上界。

## 7　有限复核

在 `review/checks-indep` 运行 `/usr/bin/python3 -IB q101_cavity.py > out/q101_cavity.txt`。[复核脚本](../checks-indep/q101_cavity.py)用有理数检查式 (6)、(9)–(10)、(16) 中的幂次，在六位立方体上核对 576 条硬行和 2,560 条较易行的对角偏移，在一个正交设计上验证 625 种单列插入，并对六组不交换的有理矩阵检查极分解恒等式。[输出](../checks-indep/out/q101_cavity.txt)记录有限代数检查。抽样概率与统一渐近界由上文证明。
