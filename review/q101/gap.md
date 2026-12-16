# Q101　低秩可行解与核范数最优值之间的间隔

**原 32 个种子在 $k=1,2,4$ 上共 96 份数据，全部得到严格的低秩代价下界。** 对秩至多 6 的可行乘积，每份数据的核范数都至少比全局最优值高 $0.0632\%$。对秩至多 7 的乘积，对应下界为 $0.0395\%$。这些是对所有 96 份数据统一有效的数值，逐份下界更强。

[完整证书表](../checks-indep/out/q101_gap.csv)中，nuclear_lower 和 nuclear_upper 包围最小核范数 $n_*$，区间宽度至多 $2\times10^{-12}$。rank6_lower 与 rank7_lower 分别是秩至多 6、7 的**所有单位间隔可行矩阵**的核范数下界。它们无须是对应低秩问题的最优值。下表将逐行的低秩下界除以 nuclear_upper 再减一，取最小值并向下显示。

| $k$ | 秩至多 6 的最小相对下界 | 秩至多 7 的最小相对下界 | 两列各自最小值所在种子 |
|---:|---:|---:|---:|
| 1 | 0.06872% | 0.04508% | 127 |
| 2 | 0.08943% | 0.06001% | 113 |
| 4 | 0.06323% | 0.03959% | 127 |

按[梯度流定理 A §4](flow.md)，若 $W_0=[U_0,V_0]$ 满列秩，且在某个时刻可证
$$
\frac{-\log(e^L-1)}{(\|U\|_F^2+\|V\|_F^2)/2}
>\frac{1}{\text{rank6\_lower}},
$$
则可排除极限秩小于等于 6，由余秩一结果达到全局最优。若没有拼接秩保证，改用 rank7_lower 仍足够。这里 $L$ 为 logistic 损失总和。此页验证右端，轨迹是否越过阈值须独立判断。

## 1　把低秩条件转为相对对称偏差

设 $G_*=QP$ 是给定训练集的满秩核范数最优解，$Q$ 正交，$P\succ0$，并有证书 $Q=\sum_i\mu_i X_i$，其中 $\mu_i\ge0$，$\mu_i>0$ 的比较在 $G_*$ 上取等。记 $p>0$ 为 $P$ 最小特征值的一个下界。任取满足 $\langle X_i,Z\rangle\ge1$ 的矩阵，令
$$
D=Z-G_*,\qquad B=Q^\top Z,\qquad
A=\operatorname{skew}(Q^\top D),\qquad
T=P^{-1/2}\operatorname{sym}(Q^\top D)P^{-1/2},\qquad t^2=\|T\|_F^2 .
$$

若 $\operatorname{rank}Z\le d-m$，其中 $m=1$ 或 $2$，则 $P^{-1/2}BP^{-1/2}$ 至少有 $m$ 维核空间。其对称部分是 $I+T$，在该核空间上的二次型为零。由特征值极小极大原理，$T$ 至少有 $m$ 个特征值不大于 $-1$，从而
$$
t^2\ge m,\qquad
\operatorname{sym}B\preceq(1+\sqrt{t^2-m})P . \tag{1}
$$

这一步保留了最优解在不同奇异方向上的尺度。若只用普通 Frobenius 距离到低秩集合的下界，最小奇异值小的样本会损失较多精度。

## 2　分开计算约束松弛量与极分解代价

由互补性与 $\|G_*\|_*=\operatorname{tr}P$，
$$
\|Z\|_*-n_* = s+e,\qquad
s=\sum_i\mu_i\langle X_i,D\rangle,\qquad
e=\|B\|_*-\operatorname{tr}B .
$$
两项都非负。$s$ 的每个加数也都非负。若 $0\le\underline\mu_i\le\mu_i$ 且 $s+e\le g$，$g>0$，则
$$
R(D)=\sum_i\underline\mu_i^2\langle X_i,D\rangle^2\le s^2\le g s. \tag{2}
$$

定义正定算子 $\mathcal L_P(K)=PK+KP$ 及二次型
$$
F(D)=\langle A,\mathcal L_P^{-1}A\rangle
=\sum_{i<j}\frac{2\widetilde A_{ij}^2}{p_i+p_j}.
$$
右式在 $P$ 的特征基中书写。它正是[局部定理 §1](local.md)使用的反对称代价。这里需要一个对可能奇异、远离 $G_*$ 的 $Z$ 也有效的界。

令 $B=U R_0$ 为极分解，必要时把 $U$ 补成正交阵。记 $R_1=U R_0 U^\top,\ E=U-I$。则
$$
R_0+R_1=2\operatorname{sym}B+E R_0 E^\top,\qquad
\operatorname{tr}(E R_0 E^\top)=2e .
$$
对任意反对称 $K$，有 $\langle K,A\rangle=\langle K,E R_0\rangle=\langle K,R_1 E\rangle$。对后两式分别用 Cauchy 不等式，注意 $K^\top K=KK^\top$，且 $\operatorname{tr}(E^\top R_1 E)=2e$。将两个平方上界平均后，利用 (1) 与 $E R_0 E^\top\preceq 2eI$ 得
$$
\langle K,A\rangle^2
\le e\,\operatorname{tr}\big(K^\top K(R_0+R_1)\big)
\le e(1+\sqrt{t^2-m}+g/p)\langle K,\mathcal L_P K\rangle .
$$
取 $K=\mathcal L_P^{-1}A$，它仍反对称。若 $F(D)>0$ 则约去一因子，$F(D)=0$ 时结论直接成立。故
$$
F(D)\le e\,c_m(g)t^2,\qquad
c_m(g)=\sup_{z\ge0}\frac{1+g/p+z}{m+z^2}
=\frac{1+g/p+\sqrt{(1+g/p)^2+m}}{2m}. \tag{3}
$$

## 3　一个 64 维正定性检验

若下式对所有非零 $D$ 成立，
$$
\boxed{\quad \frac{F(D)}{c_m(g)}+\frac m g R(D)-g\|T\|_F^2>0,\quad} \tag{4}
$$
则每个秩至多 $d-m$ 的可行 $Z$ 均满足 $\|Z\|_*>n_*+g$。

证明如下。若反有 $s+e\le g$，由 (1)–(3) 得
$$
F(D)/c_m(g)+(m/g)R(D)\ \le\ e t^2+ms
\ \le\ (e+s)t^2\ \le\ gt^2 .
$$
这与 (4) 矛盾，因为降秩强制 $D\ne0$。证毕。

## 4　复现与数值验收

在 review/checks-indep 下运行。若已有原 32 组候选，可直接运行第二行。使用 Python、NumPy、SciPy 与 python-flint 0.9.0。

```sh
python -IB q101_limits.py /tmp/q101/warm --pilot
python -IB q101_gap.py /tmp/q101/warm > out/q101_gap.csv
```

[脚本](../checks-indep/q101_gap.py)按下述顺序验证结果。

1. 调用[原核验器](../checks-indep/q101_certify.py)的整数收缩判据，得到极因子 $Q$、$P$ 和乘子的包围区间。原始行存为 $2X_i$，对这些行使用的乘子是 $\mu_i/2$。因此代码中用乘子下端乘以原始整数行，得到 (2) 所需的 $\underline\mu_iX_i$。对 $P$ 的中心矩阵减去 $pI$ 及八倍逐元半径后，用整数顺序主子式确认正定。
2. 按行展平 $D$，用 Arb 球算术构造 (4) 的三个实对称矩阵。$\mathcal L_P$ 的矩阵为 $P\otimes I+I\otimes P$，$\|T\|_F^2$ 先取 $\operatorname{sym}(Q^\top D)$，再用 $P^{-1}\otimes P^{-1}$ 计算二次型。无需验证特征向量。
3. 浮点二分只提出 $g$。对具体 $g$，以 Arb 重新构造整条不等式的区间矩阵 $H$。浮点 Cholesky 给出预条件矩阵 $B_0$，用区间运算逐行检查 $B_0HB_0^\top$ 正对角且严格对角占优。因此真实二次型正定。检验本身也迫使 $B_0$ 满秩。
4. 用 $\operatorname{tr}P$ 包围 $n_*$，将 $\operatorname{tr}P+g$ 的下端向下取到小数点后 12 位。候选优化器及浮点分解的精度只影响能否得到证书。

## 5　最优方向上的四个平局最终全为正

**凡收敛到相应核范数方向的联合 logistic 流，四个平局均在充分晚时选对。** 在[原试点静态记录](../checks-indep/out/q101_pilot.csv)的 $k=1,2,4$ 中，仅下表两份数据在核范数解上有单比特测试平局。对每个平局，未归一化测试分差有严格正的常数极限。

### 5.1　乘子如何决定次主阶

设 $G/m\to G_*$，$m=\min_\ell m_\ell\to\infty$，$G_*=QP$ 满秩。把相同训练矩阵 $X_\ell$ 合并，记出现次数为 $n_\ell$。对每个不同矩阵，$w_\ell=(1+e^{m_\ell})^{-1}$ 是单个副本的权重，$m_\ell=\langle X_\ell,G\rangle$。由[定理 A §2.3](flow.md)，满秩极限使
$$
\sum_\ell \frac{n_\ell w_\ell}{\sum_h n_hw_h}X_\ell\ \longrightarrow\ \gamma Q,\qquad
\gamma=\frac1{\|G_*\|_*}.
$$
非活跃行的权重占比趋零。若不同活跃行线性无关，则它们在 $Q=\sum_\ell\lambda_\ell X_\ell$ 中的系数唯一，故每个活跃行的合并权重占比趋于 $\gamma\lambda_\ell$。对任意两个正乘子，
$$
m_i-m_j=\log(w_j/w_i)+o(1)
\ \longrightarrow\ \log\frac{\lambda_j/n_j}{\lambda_i/n_i}. \tag{5}
$$

表中每个查询的符号向量 $s\in\{-1,1\}^8$ 与测试位 $b$ 都满足精确整数恒等式
$$
s_b s e_b^\top = 2(X_i-X_j).
$$
因此 $s_b(s^\top G)_b=2(m_i-m_j)$。主阶虽为零，式 (5) 的对数却为正。若实际测试采用 $s/2$ 的编码，分差另乘正的固定系数，结论不变。

### 5.2　整数核验

下表的查询、位和训练行编号从 0 起算。$i,j$ 是对全部活跃矩阵按行展平、去重并作字典序排序后的编号。原行按样本生成顺序编号。$\lambda$ 是相对于 $X_\ell$ 的合并乘子，脚本中以 $2X_\ell$ 求解时的乘子须乘 2。两组配对行各自仅出现一次。

| 种子，$k$ | 平局的（查询，位） | 活跃行总数 / 去重后秩 | $i,j$ | 对应原行 | 式 (5) 对数内比值的包围区间 |
|---|---|---:|---|---|---|
| 124，1 | (88,0)，(167,0) | 54 / 53 | 40,14 | 88,167 | [7.142197812150, 7.142197812155] |
| 116，2 | (4,7)，(251,7) | 55 / 55 | 52,51 | 502,503 | [1.210359631300, 1.210359631303] |

[逐项证书](../checks-indep/out/q101_ties.csv)另列出两个乘子的区间、最小正乘子和非活跃松弛量的下界。[核验脚本](../checks-indep/q101_ties.py)沿用 §4 的整数收缩包围，逐行证明非活跃训练间隔严格大于 1，以整数顺序主子式验证去重后活跃行的 Gram 矩阵正定。全部 $2048$ 个测试中只留下表中平局可能为零，逐个核对上述恒等式，再用正乘子的有理数区间判定 (5) 的符号。生成 §4 的候选后运行

```sh
python -IB q101_ties.py /tmp/q101/warm > out/q101_ties.csv
```

[有限轨迹包围](validation.md)逐条确认了四种初值的联合流进入 §4 对应的全局方向。因此原试点 $k=1,2,4$ 的充分晚期严格误选总数即分别为 $1404,368,8$。这个论证依赖唯一的活跃乘子，不能据此确定 $k=16$ 时整个最优线段中会选中哪一点。

## 6　利用非活跃行增强四份样本的秩界

四份样本在有限时刻仍接近 §4 的判定阈值。下表的[增强证书](../checks-indep/out/q101_gap_extra.csv)给出更强的下界。改进全部来自可行域的几何，适用于同一份训练数据的所有初值。

| 种子 | $k$ | 秩至多 6 的核范数下界 | 秩至多 7 的核范数下界 | 相应的间隔增量 $g$ |
|---:|---:|---:|---:|---|
| 102 | 1 | 6.284179876808 | 6.278579876808 | 0.0160，0.0104 |
| 110 | 1 | 6.395923589672 | 6.392123589672 | 0.0098，0.0060 |
| 127 | 1 | 6.227501562666 | 6.224201562666 | 0.0096，0.0063 |
| 129 | 4 | 7.778606234375 | 7.772106234375 | 0.0190，0.0125 |

### 6.1　非负松弛量的乘积

式 (2) 只用活跃行松弛量的平方。这里另用两行松弛量的乘积，允许其中一行为非活跃行。令 $x=\operatorname{vec}(D)$，以行优先顺序展平。记
$$
y_i=(Yx)_i=\underline\mu_i\langle X_i,D\rangle\quad(i\text{ 活跃}),\qquad
z_h=(Lx)_h=\langle X_h,D\rangle/b_h\quad(h\text{ 非活跃}),
$$
其中 $b_h\ge\langle X_h,G_*\rangle-1>0$。若 $\|Z\|_*-n_*\le g$，则 $y\ge0,\ \sum_i y_i\le s\le g$，且 $z\ge-\mathbf1$。任选矩阵 $B\ge0$ 和 $W=W^\top$ 满足以下逐元不等式
$$
a=B\mathbf1\le\mathbf1,\qquad W_{ij}\le 1-(a_i+a_j)/2 .
$$
无需 $W$ 正定。把式 (2) 中的 $R(D)$ 换成
$$
R'(D)=y^\top Wy-g\,y^\top Bz
\le \left(\sum_i y_i\right)\left(\sum_j(1-a_j)y_j\right)
  +g\sum_i a_i y_i
\le g\sum_i y_i\le gs . \tag{6}
$$
于是原来的反证仍成立。若 $M$ 是 $(g/m)[F(D)/c_m(g)-g\|T\|_F^2]$ 的矩阵，只需核验
$$
M+Y^\top W Y-g\,\operatorname{sym}(Y^\top B L)\succ0. \tag{7}
$$
这给出一个对 $B,W$ 线性的半正定可行性问题。$B=0,\ W=I$ 恰好返回 §3。

### 6.2　求候选与独立验收

为使候选搜索可以仅靠 NumPy 复现，先在 $Yx=y$ 上最小化 $x^\top Mx$。搜索按 $Y$ 满行秩、$M$ 在其零空间上正定的情形设计，记最小点为 $Vy$。取零空间基 $Q_0$，使 $Q_0^\top M Q_0=I$，代入 $x=Vy+Q_0u$、消去 $u$，得 (7) 的 Schur 补
$$
V^\top M V+W-g\,\operatorname{sym}(B L V)
-\frac{g^2}4 B L Q_0Q_0^\top L^\top B^\top .
$$
对固定 $B$ 先令 $W$ 取逐元上界。每个 Schur 补对角元只依赖 $B$ 的一行，且是凹二次函数。脚本逐行沿单纯形顶点方向作线搜索，再减小 $W$ 的部分元素，以交替投影寻找正定的 Schur 补。种子 127 上，这样做虽可提高下界，但未能达到表中的值。改用联合搜索，把 $W$ 写成上界减非负矩阵，以投影梯度同时调整该矩阵和 $B$，令 Schur 补小于 $10^{-3}$ 的各特征值与 $10^{-3}$ 之间的平方距离之和减小。

浮点搜索只提出候选。验收时将 $B,W$ 向下取到 $2^{-36}$ 网格，用整数检查 (6) 的系数限制，最后沿用 §4 的 Arb 检验直接证明完整的 (7) 正定。该检验独立于 Schur 补计算和候选搜索的收敛性。

在 §4 的目录和环境中运行[增强脚本](../checks-indep/q101_gap_extra.py)即可复现

```sh
python -IB q101_gap_extra.py /tmp/q101/warm > out/q101_gap_extra.csv
```
