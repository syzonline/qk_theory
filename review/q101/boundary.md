# Q101　八键不能以高概率恢复总体最优解集

**定理。** 采用[变宽模型](width.md)和[必要条件中的事件记号](width-lower.md)。当 $k=8$，存在与 $p$ 无关的有限常数 $C>0$，使
$$
\boxed{\quad \limsup_{p\to\infty}\Pr(\mathcal H)
\le \limsup_{p\to\infty}\Pr(\mathcal I)
\le \Phi(C)<1.\quad} \tag{1}
$$
$\Phi$ 是标准正态分布函数，$\mathcal H$ 表示两种总体最优解集一并恢复，$\mathcal I$ 表示 $I$ 满足任一种范数问题的最优性条件。故结合[九键充分性](groups.md)，**使恢复概率趋于 1 的最小固定整数是 9**。这里仍未确定八键时的极限概率。$C$ 很大，式 (1) 只用于严格排除概率趋于 1。它没有给出误选概率下界。

### 为什么需要另证八键

只检查原点在硬行凸包的内部，八键时的成功概率上界是 $1/2+o(1)$。但是原点在边界也可能使 $I$ 最优。为控制边界，需要把[七键证明](width-lower.md)中最小支撑的 $3.6p^2$ 提高到 $4p^2-O(p)$，使维数损失至多与抽样波动同阶。这里用到四步。

1. 将涉及支撑过少的列组成一个最小集合，按森林分解相邻的硬行。
2. 在大素数域上先对所有非零系数求和。森林上的顶点标记产生独立的边标记，因此 Hölder 不等式只需一个向量上的高阶矩。
3. 对有足够多非零坐标的标记，用和集增长把这个矩压到带零点的随机符号和的矩以下。
4. 用有限域的余秩估计控制最后这个矩。素数可以大到 $e^{\delta p}$，故每列只需损失常数个维度。

## 1　从最小支撑到森林

在[Poisson 上界模型](width-lower.md)中，每条跨组边的计数独立服从 $\operatorname{Pois}(\lambda)$，$\lambda=8+O(2^{-p})\le9$，给定边序列后各行的查询独立均匀。行编号记为 $r$。若边端点是 $i,j$，取
$$
X_r=s(s_i e_i+s_j e_j)^\top,\qquad Z_r=X_r-I/p .
$$
事件 $\mathcal I$ 等价于存在非空行集 $S$ 和严格正的系数 $a_r$ 使 $I=\sum_{r\in S}a_r X_r$。下文证明，除 $e^{-\Omega(p)}$ 的概率外，凡有这样的表示，最小支撑均满足
$$
|S|\ge 2p(2p-C). \tag{2}
$$

**三项预备估计。** 除 $e^{-\Omega(p)}$ 的概率外，以下条件同时成立。

- 每列度数至多 $16p$。这是 $\operatorname{Pois}(\lambda p)$ 的上尾。
- 任意 $2\le h\le p/100$ 个顶点诱导的边数至多 $p(h-1)$。每个固定顶点集的计数为 Poisson，均值至多 $9 h^2/4$，阈值至少 $ph/2$。上尾至多 $(9eh/(2p))^{ph/2}$，再对至多 $(2p)^h$ 个集合求和。
- 每列的任意至多 $p/8$ 个同行，在这一列的非对角坐标上线性无关。给定度数正常的边序列，同一列的各行在这些坐标上是独立的 $2p-1$ 维均匀符号向量。维数 $l$ 的子空间至多含 $2^l$ 个这样的向量，因为某 $l$ 个坐标在其上决定全向量。逐行揭示后，对每列取并集，失败概率至多
  $$
  \sum_{h=1}^{\lfloor p/8\rfloor}\binom{16p}h 2^{h-(2p-1)}=e^{-\Omega(p)}.
  $$
  在 $I$ 的任意表示中，对角等式要求每列至少出现一次，非对角等式要求这些同行线性相关，故每列在支撑中实际出现超过 $p/8$ 次。

以下常数均固定，取值顺序见 §5。记
$$
d=2p-2,\qquad L=d-H,\qquad L_0=L-400=2p-C,\qquad C=H+402,
$$
其中 $H$ 为足够大的固定正整数。充分大 $p$ 时 $L\ge p$。若 (2) 失败，对列集 $B$ 记 $S(B)$ 为 $S$ 中至少接触它一列的行。取按包含关系极小的非空 $B$ 使 $|S(B)|<L_0|B|$。取全体 $2p$ 列时满足此不等式，故这样的 $B$ 存在。令 $b=|B|,\ J=S(B),\ m=|J|$，则
$$
pb/16\le m<L_0 b.
$$

把 $B$ 外的所有顶点合成一个根 $0$，仅保留 $J$ 的边，重边照计。对任意非空 $A\subseteq B$，
$$
e(A\cup\{0\})=m-|S(B\setminus A)|\le L_0|A|,
$$
其中 $e$ 为诱导边数。故含根的任一非空顶点集 $U$ 满足 $e(U)\le L(|U|-1)$。不含根时，$|U|\le p/100$ 用预备估计，$|U|>p/100$ 则 $400|U|>4p>L$，故 $e(U)\le L_0|U|\le L(|U|-1)$。由 [Nash-Williams 森林分解定理](https://doi.org/10.1112/jlms/s1-39.1.12)的[多重图形式，定理 1.19](https://www.math.cmu.edu/~bwsulliv/21801lecturenotes.pdf#page=6)，$J$ 可以分成 $L$ 个森林，允许空森林。

## 2　同时对非零系数求和

### 2.1　选择素数时保留整个支撑

独立均匀选一个素数 $q\in[e^{\delta p},e^{2\delta p}]$，其中 $\delta>0$ 足够小。若存在小于 (2) 的支撑，在选素数前固定一个最小支撑。其 $X_r$ 线性无关，因为任一线性相关都可沿系数方向移动至某个正系数归零，且不改变表示。取一组满秩坐标，用 Cramer 法则通分。分子均是非零整数，由 Hadamard 界，每个绝对值的对数为 $O(p^2\log p)$。因而会整除任一分子的不同素数合计至多 $O(p^4\log p)$ 个。

区间中的素数有 $e^{\Omega(p)}$ 个。确实，$\binom{2n}{n}\ge2^n$，而任一素数 $l$ 的指数至多 $\lfloor\log_l(2n)\rfloor$，由阶乘的素因子公式逐项相减可见。因此 $(2n)^{\pi(2n)}\ge2^n$，在上端取整后扣掉下端以下的整数数目即得。故给定上述样本，以 $1-e^{-\Omega(p)}$ 的概率，所有分子模 $q$ 仍非零。对 $B$ 内各列的非对角坐标，我们得到
$$
\sum_{r\in J} w_r (X_r)_{li}=0\quad (i\in B,\ l\ne i),\qquad
w_r\in\mathbb F_q^*. \tag{3}
$$
通分后这些坐标右端本来就是零，分母是否模 $q$ 可逆无关紧要。

### 2.2　独立的森林边标记

对固定的 $q$、边序列、$B,J$，只要求上述大小及森林条件，**不条件化于查询所得的线性无关性**。再固定各行端点符号积 $t_r=s_i s_j$。剩下的 $s_i s_l$ 对 $l\notin\{i,j\}$ 是独立均匀符号，在两列相应位置的贡献为 $s_i s_l,\ t_r s_i s_l$。

定义
$$
K(z)=\frac1{q-1}\sum_{w\in\mathbb F_q^*}
\prod_{l=1}^d\left|\cos(2\pi w z_l/q)\right|,
\qquad z\in\mathbb F_q^d .
$$
给 $B$ 内每个顶点独立均匀标记 $v_i\in\mathbb F_q^{2p}$，$B$ 外的顶点标记均为零。这里的标记是用于有限域 Fourier 展开的辅助变量。令 $z_r$ 为 $v_i+t_r v_j$ 去掉原端点 $i,j$ 两坐标后的向量。对固定 $w_r$ 用 $\mathbf1_{x=0}=q^{-1}\sum_{v\in\mathbb F_q}e^{2\pi\mathrm i vx/q}$ 展开 (3) 的全部等式，独立符号产生上述余弦，端点互相对应的固定项只产生模为 1 的相位。取绝对值，再对每个 $w_r\ne0$ 求和，得到
$$
\Pr\big[\text{存在 (3) 中的系数}\big]
\le (q-1)^m\mathbb E_v\prod_{r\in J} K(z_r). \tag{4}
$$
标记中的对角坐标未用到，其均匀平均不改变右侧。

在每个森林内部，全部 $z_r$ 独立均匀。含根的分量从根向外揭示，不含根的分量任选起点并先给定其标记。每条新边都引入一个新顶点，它的独立均匀标记使边上的线性组合条件均匀。丢掉两个坐标仍然均匀。对这 $L$ 个森林的乘积使用 Hölder 不等式，得到
$$
(q-1)^m\mathbb E_v\prod_{r\in J} K(z_r)
\le q^m\left(q^{-d}\sum_{z\in\mathbb F_q^d}K(z)^L\right)^{m/L}.
$$
因此只需证明
$$
\boxed{\qquad \sum_{z\in\mathbb F_q^d} K(z)^L\le q^{d-L} e^{-50L}.\qquad} \tag{5}
$$

## 3　用含零符号的集中概率控制 $K$

令 $\xi_\mu$ 以各 $\mu$ 的概率取 $1,-1$，以 $1-2\mu$ 的概率取零。对 $z\in\mathbb F_q^d$ 记
$$
\rho_\mu(z)=\Pr\left[\sum_l z_l\xi_{\mu,l}=0\right],
$$
各坐标独立。对任意固定整数 $A\ge2$，取 $\mu=1/(64A^2)$。存在只依赖 $A$ 的整数 $s_0$，使对所有充分大的奇素数 $q$、所有至少含 $s_0$ 个非零坐标的 $z$，
$$
K(z)\le (3/A)\rho_\mu(z). \tag{6}
$$
乘子 $3/A$ 可任意小。此处 $K$ 的均值必须排除零频率。

**证明。** 在 $\mathbb F_q$ 上写
$$
f(x)=\prod_l|\cos(\pi xz_l/q)|,\qquad
g(x)=\prod_l\big[1-4\mu\sin^2(\pi xz_l/q)\big].
$$
因 $w\mapsto 2w$ 是置换，$K$ 等于 $f$ 在非零元上的均值。Fourier 展开给出 $\rho_\mu(z)$ 等于 $g$ 在全域上的均值。对 $0<t\le1$ 记 $S_t=\{x:f(x)\ge t\}$，其 $A$ 重和集为 $A S_t$。有
$$
A S_t\subseteq\{x:g(x)\ge\sqrt t\}.
$$
事实上 $f(x)\ge t$ 迫使 $\sum_l\sin^2(\pi xz_l/q)\le-2\log t$，由 $1-u\le e^{-u}$ 即得。对 $A$ 个这样的点之和，利用 $|\sin(a+b)|\le|\sin a|+|\sin b|$ 再用 Cauchy 不等式，上界变为 $-2A^2\log t$。由 $\log(1-u)\ge-2u$ 对 $0\le u\le1/2$ 成立，和点处的 $g$ 至少为 $t^{16\mu A^2}\ge\sqrt t$。

取 $s_0$ 个非零坐标，其余因子按 1 估计。用 Hölder 不等式和非零乘法的置换性，
$$
q^{-1}\sum_x f(x)
\le q^{-1}\sum_{x=0}^{q-1}|\cos(\pi x/q)|^{s_0}\le A^{-3}.
$$
最后一步可取 $s_0=8A^6$。由 $|\cos(\pi x)|\le e^{-2\operatorname{dist}(x,\mathbb Z)^2}$，相应的单位区间积分至多 $\sqrt{\pi/(2s_0)}<A^{-3}/2$，故对充分大的 $q$ 得到所需界。因此 $t\ge A^{-2}$ 时 $|S_t|\le q/A$。由 [Cauchy–Davenport 不等式](https://arxiv.org/pdf/math/0308286#page=5) 连续相加，
$$
|A S_t|\ge\min(q,1+A(|S_t|-1)).
$$
若 $1+A(|S_t|-1)\le q$，则 $|S_t|-1\le |A S_t|/A$。反之 $|A S_t|=q$ 且 $t<A^{-2}$。合起来总有
$$
|S_t|-1\le\frac{|\{x:g(x)\ge\sqrt t\}|}{A\sqrt t}.
$$
两边在 $t\in(0,1)$ 上积分。左侧为 $(q-1)K(z)$，右侧为 $2q\rho_\mu(z)/A$，故得 (6)。

## 4　指数大小素数域上的余秩矩

本节适配 [Hunter、Kwan、Sauermann、Sawhney 的高余秩论证，§2–3](https://arxiv.org/pdf/2510.12933#page=2)。该文的定理 1.1 针对实数域的均匀符号方阵。此处需要有限域、含零符号和核大小的期望。下文给出这些步骤的证明，特别处理有限域上的离散误差。

**余秩矩引理。** 固定 $0<\mu\le1/8$。存在 $\delta>0$，使对充分大的 $p$、$p\le L\le2p$ 和 $e^{\delta p}\le q\le e^{2\delta p}$ 内的任意素数，若 $M$ 是 $L\times L$ 独立 $\xi_\mu$ 阵，则
$$
\mathbb E q^{L-\operatorname{rank}_{\mathbb F_q} M}\le e^{4L}. \tag{7}
$$
右侧指数常数与 $\mu$ 无关。证明中 $\delta$ 可取任意充分小的固定正数。

### 4.1　子空间概率比较

设 $V\subseteq\mathbb F_q^L$ 为余维 $h$ 的线性子空间。对独立坐标向量 $X\sim\xi_\mu^{\otimes L}$、$Y\sim\xi_\nu^{\otimes L}$，记
$$
\nu=\mu/16,\quad \beta=\mu/500,\quad \kappa=\beta/4,\qquad
\alpha=\Pr(X\in V),\quad \alpha'=\Pr(Y\in V).
$$
我们证明对 $q$ 充分大，$h\ge h_0(\mu)$ 时
$$
\alpha\ge q^{-2}\quad\Longrightarrow\quad
\alpha\le e^{-\kappa h}\alpha'. \tag{8}
$$

取核为 $V$ 的满行秩 $h\times L$ 矩阵，列记为 $w_j$。经行变换和列重排，前 $h$ 列为单位阵。记
$$
f_a(x)=\prod_{j=1}^L
\left(1-4a\sin^2(\pi\langle w_j,x\rangle/q)\right),\qquad x\in\mathbb F_q^h .
$$
按有限域均匀平均，$\mathbb E f_\mu=\alpha,\ \mathbb E f_\nu=\alpha'$。有
$$
f_\nu(x+y)\ge\sqrt{f_\mu(x)f_\mu(y)} .
$$
这是因为 $\sin^2(u+v)\le2(\sin^2 u+\sin^2 v)$，取对数后左侧下界为两组正弦平方之和乘 $-16\nu$，右侧上界为同一和乘 $-2\mu$。取 $y=0$ 得 $f_\nu\ge\sqrt{f_\mu}$。置 $\tau=e^{-\beta h}$，于是
$$
\mathbb E\min(f_\mu,\tau)\le \sqrt\tau\,\alpha'.
$$

对 $\tau\le t\le1$，记 $S_t=\{x:f_\mu(x)\ge t\}$。任一 $x\in S_t$ 至多有 $h/1000$ 个坐标在模 $q$ 的区间 $[-q/4,q/4]$ 外，因为每个这样的坐标使一个主元因子至多为 $e^{-2\mu}$。按例外坐标集合划分，盒子数至多 $\sum_{a\le h/1000}\binom ha\le 1000^{h/1000}(1+1/1000)^h\le e^{h/10}$。每一坐标在上述区间或其补集内，两者都是长度至多 $(q+1)/2$ 的连续剩余类。故每个盒子可平移到 $\{0,\ldots,(q-1)/2\}^h$ 内，其内部的加法可按整数处理。

**离散倍增界。** 对此整数盒内任意集合 $E$，
$$
|E+E|\ge 2^{h/2}\left(|E|-2^h q^{h/2}\right).
$$
逐坐标将每条非空纤维换成从 0 开始的等长整数段。每次压缩都保持大小且不增加和集大小。固定其余坐标的一个和，原来每对长度 $l,m$ 的非空纤维贡献至少 $l+m-1$ 个和，而替换后各对的和都是从 0 开始的整数段，并集大小为这些 $l+m-1$ 的最大值。后续压缩也保留已取得的向下封闭性，因为它保持纤维间的包含关系。故可设 $E$ 向下封闭。每个 $x\in E$ 给出 $2^{|\operatorname{supp}x|}$ 个和 $2x-v$，其中 $v$ 是支撑在 $x$ 的非零位置内的任意 0–1 向量。确有 $x-v\in E$，这些和逐坐标除以 2 再向上取整可还原 $x$，所以不同 $x$ 的贡献互不相交。非零坐标少于 $h/2$ 的点不超过 $2^h q^{h/2}$ 个，得到所述下界。

取 $S_t$ 中点数最多的盒子应用该界。又有 $S_t+S_t\subseteq\{f_\nu\ge t\}$，故
$$
|S_t|\le e^{h/10}
\left(2^{-h/2}|\{f_\nu\ge t\}|+2^h q^{h/2}\right).
$$
对 $t\in[\tau,1]$ 积分后加回低值部分，
$$
\alpha\le
\big(e^{-\beta h/2}+e^{-h/5}\big)\alpha'
 +e^{0.8 h} q^{-h/2}.
$$
对 $h\ge10$ 及充分大 $q$，最后一项不超过 $q^{-2}/2$。若 $\alpha\ge q^{-2}$，便可移至左侧吸收。取 $h_0=\lceil10/\beta\rceil$，则 $h\ge h_0$ 时 $4e^{-\beta h/2}\le e^{-\kappa h}$，即得 (8)。

### 4.2　从子空间到余秩

以下固定
$$
0<\delta\le\min\{\kappa/8,\ \nu/8,\ 1/(2h_0)\}.
$$
令 $X_1,\ldots,X_L$ 为 $M$ 的独立列，考虑其张成空间恰为余维 $h$ 的事件。若 $h\ge h_0$，分成两种情形。

**若张成的 $V$ 满足 $\alpha<q^{-2}$。** 取 $L-h$ 列作基，先揭示基，其他 $h$ 列都要落在该张成空间中。对基位置取并集，这种情形的概率至多 $2^Lq^{-2h}$。

**若 $\alpha\ge q^{-2}$。** 另取 $n=\lceil L/2\rceil$ 个独立的 $Y$ 型列。固定 $V$，用 $P_X(V)$ 表示原 $L$ 列恰张成 $V$ 的概率，$P_{X,Y}(V)$ 表示加入新列后恰张成 $V$ 的概率。由 (8)，
$$
P_{X,Y}(V)\ge P_X(V)(\alpha')^n
\ge P_X(V)e^{\kappa hn}\alpha^n .
$$
反向估计时，先选出 $a$ 个 $Y$ 型列构成所有新列的基，再选 $L-h-a$ 个原列补成 $V$ 的基。给定这些列后，其余 $n-a$ 个新列必须落在新列中已选的 $a$ 列的张成空间内，其余 $h+a$ 个原列须落入 $V$。任一维数至多 $a$ 的空间上，$Y$ 型列的概率至多 $(1-2\nu)^{L-a}$，因为给定至多 $a$ 个确定空间中向量的坐标后，剩余坐标独立且最大原子为 $1-2\nu$。由 $a\le n$ 及 $\delta$ 的选择，
$$
(1-2\nu)^{L-a}\le e^{-\nu(L-1)}\le q^{-2}\le\alpha .
$$
故补齐概率至多 $\alpha^{n-a}\alpha^{h+a}\le\alpha^n$。令 $P_a(V)$ 表示取前 $a$ 个新列和前 $L-h-a$ 个原列恰张成 $V$ 的概率，只取非负且可行的个数。按选择基的位置计数，
$$
P_{X,Y}(V)\le 2^{L+n}\alpha^n\sum_a P_a(V).
$$
合并两界并对满足条件的 $V$ 求和，利用每个 $a$ 有 $\sum_V P_a(V)\le1$，得到
$$
\Pr(L-\operatorname{rank} M=h)
\le2^L q^{-2h}+(n+1)2^{L+n}e^{-\kappa hn}
\quad(h\ge h_0). \tag{9}
$$
将 (9) 乘 $q^h$ 求和。由 $q^h e^{-\kappa hn}\le e^{-\kappa hL/4}$，再加上 $h<h_0$ 的总贡献至多 $q^{h_0}\le e^L$，即得 (7)。

## 5　合并常数、支撑和投影

先选整数 $A$ 使 $3/A\le e^{-60}$，在 §3 中取相应的 $\mu,s_0$，再按 §4 选 $\delta$。最后取
$$
H=s_0+\lceil120/\delta\rceil,\qquad C=H+402 .
$$
全部常数均不随 $p$ 改变。对 $d=2p-2,\ L=d-H$ 取充分大 $p$，使 $p\le L\le2p$。令 $M'$ 是 $L\times d$ 独立 $\xi_\mu$ 阵。逐向量计数，并用前 $L$ 列组成的方阵 $M$ 作秩下界，
$$
\sum_{z\in\mathbb F_q^d}\rho_\mu(z)^L
=\mathbb E|\ker M'|
\le q^{d-L}\mathbb E q^{L-\operatorname{rank}M}
\le q^{d-L}e^{4L}.
$$
故由 (6) 至少含 $s_0$ 个非零坐标的 $z$ 在 (5) 左侧贡献至多 $q^{d-L}e^{-56L}$。其余 $z$ 的数目至多 $\sum_{a<s_0}\binom da q^a\le q^{s_0}$，由 $K\le1$，它们的贡献至多 $q^{d-L}e^{-120p}\le q^{d-L}e^{-60L}$。这就证明了 (5)。

**支撑。** 由 (4) 和 (5)，每个满足森林条件的候选 $B,J$ 对应的 (3) 概率至多 $e^{-50m}$，与边标号和端点积无关。给定度数正常的边序列，$B$ 有 $b$ 列时至多有 $16pb$ 条相邻行，大小为 $m\ge pb/16$ 的 $J$ 至多有 $\binom{16pb}m\le(256e)^m$ 种。故所有候选的失败概率至多
$$
\sum_{b=1}^{2p}\binom{2p}b\sum_{m\ge pb/16}(256e)^m e^{-50m}
=e^{-\Omega(p)} .
$$
这个界对所取区间内的每个素数都成立。若 §1 预备事件发生且 (2) 失败，§2.1 给出同一有限域事件关于独立素数的条件概率至少 $1-e^{-\Omega(p)}$。故上述联合概率上界加上预备事件的失败概率，给出 (2)。

**投影。** 取 $D=2pL_0-1=4p^2-2Cp-1$。若 (2) 成立且 $\mathcal I$ 发生，最小支撑在 $Z_r$ 上给出一个维数至少为 $D$、相对内部含零的单纯形。事实上所有 $X_r$ 的迹均为 2，故 $\sum a_r=p$，平移后权重为 $a_r/p$。线性无关的 $X_r$ 平移后仿射无关。在抽样前固定一个线性映射到 $\mathbb R^D$，使它在每个可能的这种支撑张成空间上满射。每个 $p$ 的可能行有限，连续随机选取的映射几乎必然满足。投影凸包因而在内部包含零。

使用[必要条件 §1–2](width-lower.md)中的单向 Poisson 耦合和 [Wagner–Welzl 内部概率界](https://people.inf.ethz.ch/emo/PublFiles/ContAnalog_DCG26_01.pdf#page=12)。直接对预先固定的投影应用该界，不在支撑事件上条件化，得到
$$
\Pr(\mathcal I)\le e^{-\Omega(p)}
+\Pr\big[\operatorname{Pois}(\lambda p^2/2)\ge D\big].
$$
右侧的 Poisson 变量均值为 $4p^2+o(1)$，标准差为 $2p+o(1)$。由中心极限定理，尾概率趋于 $\Phi(C)$，即得 (1)。

## 6　独立 Poisson 模型中接近临界值时的必要条件

若直接给每条跨组边独立的 $\operatorname{Pois}(\lambda_p)$ 次查询，$\lambda_p$ 可以是实数。上述支撑估计对 $0<\lambda_p\le9$ 一致成立，因为 §1 的度数和小顶点集估计只用到参数的上界，后面均在给定边序列后论证。故
$$
\Pr(\mathcal I)\le e^{-\Omega(p)}
+\Pr\big[\operatorname{Pois}(\lambda_p p^2/2)\ge4p^2-2Cp-1\big].
$$
当 $\lambda_p=8+t/p+o(1/p)$ 且 $t\in\mathbb R$ 固定时，右侧趋于 $\Phi(C+t/4)<1$。当 $p(\lambda_p-8)\to-\infty$ 时，阈值高于均值的差除以 $p$ 趋于无穷，方差为 $O(p^2)$，故成功概率趋零。由此，恢复概率趋于 1 必须有 $p(\lambda_p-8)\to+\infty$。这一必要条件没有确定临界区间的精确宽度。

**有限校验。** [核验脚本](../checks-indep/q101_boundary.py)和[输出](../checks-indep/out/q101_boundary.txt)以整数或有理数核对常数、两片森林的标记独立性、有限域余弦和、核计数恒等式、离散压缩与倍增步骤。举例取 $A=3^{61}$ 和 §4.2 允许的最大 $\delta$，得到的 $C$ 有 176 位十进制数字。对这种常数，$\Phi(C)<1$ 需按正态分布的严格正尾概率理解，浮点计算会舍入到 1。
