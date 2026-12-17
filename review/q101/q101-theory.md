# Q101：把 L3–L4 定理化

**有限样本最大间隔、k 阈值，以及与命题 C 的统一**

2026-12-16 · mac-claude（分支 `agent/mac-claude`）

- 脚本：`../checks-indep/q101/q101_threshold.py`（`bounds | cone | solve k... | flows k [seeds] | summary`）。
- 输出：`../checks-indep/out/q101_*`。
- 定理 A、B 的证明是严格的，数值核对全部通过；定理 C 是形式渐近展开，有数值验证但缺严格证明。
- 全部结论都待独立复核（按 `../q21/proposal.md` §7 的协议）。

---

## 0. 结论速览

1. **定理 A（局部等价，精确形式）**：当 $P=\operatorname{Sym}G\succ0$、$A=\operatorname{Skew}G$ 时，
   $$\operatorname{tr}G\;\le\;\|G\|_*\;\le\;\operatorname{tr}G+\tfrac12\operatorname{tr}(A^\top P^{-1}A).$$
   - 二阶系数在 $P$ 的特征基下是 $\sum_{i<j}2\tilde A_{ij}^2/(p_i+p_j)$。
   - 核范数的 KKT 对偶矩阵是 $\operatorname{polar}(G)=I+\Omega+O(A^2)$，它的**对称无迹分量为零**（到 $O(A^2)$）。Frobenius 的对偶矩阵是 $G$ 本身。
   - 所以核范数最大间隔就是加权 Frobenius 族在 $S$ 方向取权重 $w=0$ 的一端，$A$ 按 $2/(p_i+p_j)$ 重新加权。
   - 试点全部 352 个 $G_*$（k=1–16，32 个种子）都满足适用条件 $\operatorname{Sym}G_*\succ0$。
2. **定理 B（阈值，精确）**：记 $K$ 为抽到的最难层（$d=2$）比较张成的锥。
   - $G_F=I\iff I\in K\iff\min\|G\|_*=8$。
   - 若 $I\in\operatorname{relint}K$，且 $K$ 张满 $T^\perp$（63 维；relint 的种子在数值上全部满足），核范数最优集就是线段 $\{I+bT:|b|\le1\}$，与报告 C5 的总体结论相同，与样本无关。
   - 阈值以下，只要 $P_K(I)$ 可行就有 $G_F=P_K(I)$；而且总有 $\|G_F-I\|^2\le8-\|G_F\|^2$。核范数没有这样的控制。
3. **阈值的位置**：
   - 最难层的仿射维数 $D'=62$。Wendel 公式给出临界值约 $N_c\approx2D'=124$ 条最难比较，即 $k_c\approx6.8$。实测 50% 跨越在 $k\approx7.1$。
   - **误选**：$G_F$ 的位移随 k 连续收缩，误选在 **k=4** 消失；$G_*$ 的位移一直停在 O(1)，在 k=8 的非锥种子上，值差只有 0.005，位移仍有 0.54。零星误选持续到 k=6，在 $k_c$ 处随锥条件成立而一次性消失。
   - 试点 k=1 只有约 19 条最难比较，约为阈值的 15%。
4. **定理 C（广义命题 C）**：在区间 (i)，即 $I\in\operatorname{relint}K$ 时：
   - 直接流的残差指数收敛到最难层残差 $Y_*$；
   - 联合流满足 $\alpha\,(P_V\Delta-Y_*)\to\mathcal K^{-1}P_V\operatorname{Sym}(Y_*)$，二阶修正也已给出。
   - 报告的 C6 是 $Y_*=\lambda E_{15}$ 的特例，常数正是 $\tfrac{4\lambda}{5\alpha}$。
   - 在 k=12/16/32 的有限样本上逐种子验证：α=256 时两项展开的最大相对误差为 4.1%/1.4%/0.9%，方向余弦 ≥0.9997。
   - 刚过阈值（k=8）时 $\lambda_{\min}(\mathcal K)\to0$、$|Y_*|\to\infty$，出现**临界慢化**。
   - **定理 C′**：两种流都不沿各自的显式正则化路径走。核范数路径的反向项是 $\tfrac{4\lambda}{3\alpha}$，不是 $\tfrac{4\lambda}{5\alpha}$。但"联合流 − 直接流"恰好等于"核范数路径 − Frobenius 路径"，4/5 = 4/3 − 8/15。已在报告总体上数值核对到 1%。
5. **统一（Q101(c) 的精确表述）**：同一个几何事实以两种阶数出现。这个事实是定理 A：核范数在对称无迹方向 $S$ 上曲率为零。
   - **区间 (ii)，$k<k_c$**：平坦性作用在最大间隔问题本身，表现为主阶、持久的方向差，也就是 X101 的误选。
   - **区间 (i)，$k>k_c$**：间隔约束已经把 $S$ 钉住，平坦性只在动力学中以 $+\operatorname{Sym}_0(\Delta)/\alpha$ 出现，表现为次主阶、会衰减的偏差，也就是命题 C。
   - 两个区间的分界就是锥条件 $I\in K$。

---

## 1. 设定与记号

- **行与层**：
  - 试点任务（γ=0），比特 $z\in\{\pm\tfrac12\}^8$，A 组为第 1–4 位，B 组为第 5–8 位。
  - 训练行 $X=z_q(z_q-z_n)^\top$，分差为 $\langle X,G\rangle$。
  - $\langle X,I\rangle=d/2$，其中 $d=|q\oplus n|\ge2$，因为负样本在两组都不同。
  - **最难层** $\mathcal S_2$：$d=2$ 的行，即每组各翻一位。$I$ 在这一层的间隔恰为 1，在其余各层为 $d/2>1$。
- **锥与子空间**：
  - $K=\operatorname{cone}\{X_i:i\in\mathcal S_2\}$（抽到的部分）。
  - $V=\operatorname{span}\{X_i-I/8:i\in\mathcal S_2\}$。
- **矩阵分解**：$G=cI+S+A$，其中 $c=\operatorname{tr}G/8$，$S$ 为对称无迹部分，$A$ 为反对称部分；$T=\operatorname{diag}(I_4,-I_4)$。
- **两个极限**（margin 归一化，最小间隔 = 1）：
  - $G_F=\arg\min\|G\|_F$，是直接流的方向极限（Soudry 2018）；
  - $G_*=\arg\min\|G\|_*$，是因子化流的方向极限（Lyu & Li 2020；本任务中唯一性见 X101）。
- **误选**：未训练的单比特测试共 2048 个。列判据（A1）：误选 $>0\iff$ 存在某列 $j$ 使 $\sum_{k\ne j}|G_{kj}|>G_{jj}$。下文的"列比"即 $\max_j\sum_{k\ne j}|G_{kj}|/G_{jj}$。
- **采样**：每个 query 取 k 个负样本（k=1 即试点样本），种子 100–131；锥概率另用种子 100–299。

**最难层的结构（数值事实，`q101_cone.txt` 首行）**：
- 4096 条总体最难行中有 2048 种不同矩阵（$z$ 与 $-z$ 给出同一行）。
- 它们张成 63 维，零空间恰为 $T$；仿射维数 $D'=62$；均值为 $I/8$。
- 一般情形：两组各 $n$ 位时，张成维数为 $4n^2-1$，所有行都与 $T$ 正交。已对 n=2–5 核对。

---

## 2. 定理 A：局部等价（Q101(a)）

**定理 A.** 设 $P=\operatorname{Sym}G\succ0$，$A=\operatorname{Skew}G$，$p_i$ 为 $P$ 的特征值，$\tilde A$ 为 $A$ 在 $P$ 特征基下的表示。

1. （精确夹逼）
   $$\operatorname{tr}G\le\|G\|_*\le\operatorname{tr}G+\tfrac12\operatorname{tr}(A^\top P^{-1}A)\le\operatorname{tr}G+\frac{\|A\|_F^2}{2\lambda_{\min}(P)} .$$
   下界取等当且仅当 $G$ 对称半正定；上界在 $A=0$ 时取等。
2. （二阶展开）
   $$\|G\|_*=\operatorname{tr}G+\sum_{i<j}\frac{2\tilde A_{ij}^2}{p_i+p_j}+O\!\left(\frac{\|A\|^4}{\lambda_{\min}(P)^3}\right).$$
   在 $P=cI$ 时，二阶项为 $\|A\|_F^2/(2c)$，与上界一致。
3. （次梯度）$\partial\|G\|_*=\{\operatorname{polar}(G)\}$，且
   $$\operatorname{polar}(G)=I+\Omega+O(\|A\|^2/\lambda_{\min}^2),\qquad \tilde\Omega_{ij}=\frac{2\tilde A_{ij}}{p_i+p_j}.$$
   这里 $\Omega$ 是反对称的。对称部分为 $I-\tfrac12\operatorname{Sym}(\Omega^\top\Omega)+\dots$，没有一阶的 $S$ 分量。

**证明.**
- **下界**：$\|G\|_*=\max_{\|W\|_{op}\le1}\langle W,G\rangle\ge\langle I,G\rangle=\operatorname{tr}G$。取等当且仅当 $I$ 是 $G$ 处的次梯度，即 $G$ 对称半正定。
- **上界**：对任意 $Z\succ0$，
  $$\|G\|_*=\|Z^{1/2}\cdot Z^{-1/2}G\|_*\le\|Z^{1/2}\|_F\|Z^{-1/2}G\|_F\le\tfrac12\big(\operatorname{tr}Z+\operatorname{tr}(G^\top Z^{-1}G)\big).$$
  取 $Z=P$，并利用 $(P-A)P^{-1}(P+A)=P-AP^{-1}A$，得到 $\tfrac12\operatorname{tr}(G^\top P^{-1}G)=\tfrac12\operatorname{tr}P+\tfrac12\operatorname{tr}(A^\top P^{-1}A)$。
- **第 2 条**：$\|G\|_*=\operatorname{tr}(G^\top G)^{1/2}$，其中 $G^\top G=P^2+[P,A]+A^\top A$。对 $\operatorname{tr}\sqrt{\cdot}$ 用 Daleckii–Krein 二阶展开：
  - 一阶项给出 $\tfrac12\sum_{ij}\tilde A_{ij}^2/p_i$；
  - $[P,A]$ 的二阶项给出 $-\tfrac14\sum_{ij}(p_i-p_j)^2\tilde A_{ij}^2/(p_ip_j(p_i+p_j))$；
  - 两者相加为 $\sum_{ij}\tilde A_{ij}^2/(p_i+p_j)$。
- **第 3 条**：设 $G=QH$ 为极分解。在 $Q=I$、$H=P$ 处一阶展开，得 $A=\operatorname{Skew}(\Omega P)=\tfrac12(\Omega P+P\Omega)$，在特征基下即为所述公式。∎

**推论 A（核范数最大间隔 = 去掉 $S$ 惩罚的 Frobenius 最大间隔）。** 考虑加权族
$$R_w(G)=\tfrac12\big[(\operatorname{tr}G)^2/8+w\|S\|^2+\|A\|^2\big].$$
- $w=1$ 就是 $\tfrac12\|G\|_F^2$。它的 KKT 条件为
  $$\sum_i\lambda_iX_i=\nabla R_w=cI+wS+A,\qquad \lambda_i\ge0\ \text{只在紧约束上非零}.$$
- 核范数在 $\operatorname{Sym}G_*\succ0$ 时的 KKT 条件为 $\sum_i\lambda_iX_i=I+\Omega+O(A^2)$。
- 两者对照：
  - 对偶矩阵的 $S$ 分量为零，所以 $S$ 不受范数控制，只由约束决定，也就是 $w=0$；
  - $A$ 的系数从 $1/c$ 变为 $2/(p_i+p_j)$；$P=cI$ 时 $\Omega=A/c$，两者完全一致。
- 限制在 $\{A=0,\ G\succeq0\}$ 上时这是精确的：核范数问题就是 $\min\operatorname{tr}G$（SDP，忽略 PSD 约束时就是 LP），而 $(\operatorname{tr}G)^2/8=\|G\|_F^2-\|S\|^2-\|A\|^2$。

**适用范围与数值**（`q101_bounds.txt`，`q101_summary.txt` 第二个表）：
- **随机矩阵检查**（4000 个随机 $(P\succ0,A)$）：
  - 夹逼不等式全部成立：最小余量为 5e-6 和 4.5e-7。
  - $|A|/p_{\min}<0.05$ 时，二阶余项与 $a^4p_{\min}$ 之比落在 [−0.16, 0]，其中 $a=\|A\|_{op}/p_{\min}$。
  - 极分解一阶余项 $\le0.51\,a^2$。
- **试点 $G_*$**：
  - 所有种子、所有 k 都有 $\operatorname{Sym}G_*\succ0$，$\lambda_{\min}(\operatorname{Sym}G_*)/c\ge0.126$（k=1 时最小）；
  - 夹逼不等式成立；
  - $\|G_*\|_*-\operatorname{tr}G_*$ 只占范数的 ≤5.8%（k=1），随 k 增大而减小；
  - 上界的紧度 $(\|G_*\|_*-\operatorname{tr})/(\text{上界}-\operatorname{tr})\ge0.63$。

  也就是说，在真实的极限解上，"核范数 = 迹 + 小的 $A$ 二次惩罚，对 $S$ 没有惩罚"是定量成立的。这一点即使在 $S$ 并不小时也成立（k=1 时 $S$ 的相对大小约 0.4）：定理 A 的夹逼不要求 $S$ 小，只要求 $\operatorname{Sym}G\succ0$。
- X101 §1.3 的插值实验（$w$ 从 1 降到 0.05，误选从 328 单调升到 1372，$G_*$ 为 1404）就是推论 A 的数值图像。

**附注（稀释算子）**：定理 A 在 $I$ 处的二阶部分为
- $\|I+E\|_*=8+\operatorname{tr}E+\tfrac12\|\operatorname{Skew}E\|^2+O(E^3)$；
- $\tfrac12\|I+E\|_F^2=4+\operatorname{tr}E+\tfrac12\|E\|^2$。

两者的 Hessian 分别是 $\mathsf P_{\rm Skew}$ 与 $\mathrm{Id}$，正好是 Q21 提案 A7 中两种流在 $\mathcal E=\Delta/\alpha$ 坐标下的"稀释算子"（见 §5）。

---

## 3. 定理 B：阈值（Q101(b) 的精确部分）

**定理 B.** 对任意样本，以下成立。

1. $G_F=I\iff I\in K$。
2. $\min\{\|G\|_*:\langle X_i,G\rangle\ge1\}=8\iff I\in K$，此时 $I$ 是核范数最大间隔解之一。
3. 若 $I\in\operatorname{relint}K$，且 $\operatorname{span}K=T^\perp$（63 维），则核范数最优集恰为 $\{I+bT:|b|\le1\}$。

**证明.**
1. $I$ 可行（各层间隔 $d/2\ge1$），紧约束恰为最难层。Frobenius 问题严格凸，所以 $I$ 最优当且仅当 $I=\nabla\tfrac12\|I\|^2\in\operatorname{cone}\{\text{紧约束}\}=K$。
2. "⇐"：设 $I=\sum\lambda_iX_i$，$\lambda\ge0$。由 $\langle X_i,I\rangle=1$ 得 $\sum\lambda_i=\langle I,I\rangle=8$。对任意可行 $G$，
   $$\|G\|_*\ge\langle I,G\rangle=\sum\lambda_i\langle X_i,G\rangle\ge8=\|I\|_*.$$
   "⇒"：约束是线性的，KKT 条件必要；$I$ 满秩，所以 $\partial\|I\|_*=\{I\}$，于是 $I\in K$。
3. 由第 2 条，最优 $G$ 使链中各处取等：
   - $\langle I,G\rangle=\|G\|_*$，所以 $G$ 对称半正定；
   - 每个 $\lambda_i>0$ 的行都有 $\langle X_i,G\rangle=1$。relint 时这包括全部最难行，所以 $G-I\perp\operatorname{span}K$，即 $G-I=bT$。

   半正定要求 $|b|\le1$。对 $|m_A|+|m_B|=d$ 的行，间隔为 $d/2+b(|m_A|-|m_B|)/2\ge1+(d-2)(1-|b|)/2\ge1$，所以其余各层自动满足。∎

**命题 B1（阈值以下的 Frobenius 解）.**
1. 只看最难层约束时，Frobenius 解恰为 $P_K(I)$，即 $I$ 在 $K$ 上的投影。
   - 理由：由 Moreau 分解，$I-P_K(I)\in K^\circ$，所以 $\langle X_i,P_K(I)\rangle\ge\langle X_i,I\rangle=1$；而 $P_K(I)=\sum\mu_iX_i$ 满足互补松弛。
   - 因此只要 $P_K(I)$ 也满足 $d\ge3$ 的约束，就有 $G_F=P_K(I)$，并且 $\|G_F-I\|=\operatorname{dist}(I,K)$。
2. 一般地，$G_F$ 是 0 在可行凸集上的投影，而 $I$ 可行，所以 $\langle I-G_F,G_F\rangle\ge0$，从而
   $$\|G_F-I\|_F^2\le\|I\|^2-\|G_F\|^2=8-\|G_F\|_F^2 .$$
   Frobenius 的位移被值差控制（强凸性）。$G_F=P_K(I)$ 时取等。

**附注 B2（核范数没有类似控制）。** 在 $\{G\succeq0:\operatorname{tr}G=8\}$ 这个 35 维的面上 $\|\cdot\|_*\equiv8$（定理 A 下界取等）。核范数问题在 $S$ 方向是 LP 型的：最优点落在由约束决定的顶点上，位移不受值差控制。这里只给数值证据，没有一般性的定量下界：

| k | 非锥种子 | 核范数值差中位数 | $\sqrt{\text{Frobenius 值差}}$ | $\|G_F-I\|$ | $\|G_*-I\|$ | 紧的 $d\ge3$ 行（F/N） |
|---|---|---|---|---|---|---|
| 4 | 32/32 | 0.365 | 0.690 | 0.579 | 0.773 | 2.8 / 8.9 |
| 6 | 29/32 | 0.089 | 0.272 | 0.272 | 0.669 | 0.2 / 1.8 |
| 7 | 15/32 | 0.032 | 0.186 | 0.186 | 0.565 | 0.1 / 1.6 |
| 8 | 4/32 | **0.005** | 0.063 | **0.063** | **0.536** | 0.0 / 0.5 |

（距离列是非锥种子的中位数，紧约束列是非锥种子的平均数。）

- 当值差 → 0 时，$G_F$ 的位移按 $\sqrt{\text{值差}}$ 连续趋于 0，而且在 k≥6 时恰等于 $\operatorname{dist}(I,K)$。
- $G_*$ 的位移停在约 0.55，到锥条件成立时才一次性跳到线段 $I+bT$ 上。
- $G_*$ 用到更多次难层的紧约束，与"被下一层约束挡住的 LP 顶点"图像一致。

**Wendel 近似.**
- 由 $\langle X_i,I\rangle=1$，$I\in\operatorname{relint}K\iff0\in\operatorname{relint}\operatorname{conv}\{X_i-I/8\}$，而这些点落在 62 维空间里。
- 若分布中心对称且点处于一般位置，Wendel 定理给出
  $$P=\Pr[\operatorname{Bin}(N-1,\tfrac12)\ge D'],\qquad D'=62,$$
  临界值约 $N\approx2D'=124$。
- 这里的点非对角部分符号对称，但对角部分（6 维）不对称，而且点是离散的（会重复），所以 Wendel 只是近似。
- 用不同行数 $N$ 计算，偏差 ≤0.10（`q101_cone.txt`）：

| 采样 | N 或 k | 实测 $P(I\in\operatorname{relint}K)$ | Wendel |
|---|---|---|---|
| i.i.d. 抽最难行 | N=110 / 124 / 132 / 150 | 0.025 / 0.318 / 0.522 / 0.910 | 0.052 / 0.366 / 0.626 / 0.955（用不同行数） |
| 试点采样（200 个种子） | k=5 / 6 / 7 / 8 / 9 / 10 | 0.015 / 0.150 / 0.460 / 0.845 / 0.955 / 0.980 | 0.008 / 0.136 / 0.527 / 0.883 / 0.990 / 0.999 |

- 由此，$k_c$ 由 $\mathbb E N_2(k)=256k\cdot16/225\approx18.2k\approx2D'$ 决定，得 $k_c\approx6.8$；实测 50% 跨越在 $k\approx7.1$。
- **推广到两组各 n 位**（外推：只核对了 n=2–5 的张成维数，没有核对锥概率）：
  $$k_c\approx\frac{2(4n^2-2)(2^n-1)^2}{4^nn^2}$$
  n=2–5 时依次为 3.9、5.8、6.8、7.4，n→∞ 时趋于 8。原因是维数（约 $4n^2$）与每个 query 中最难负样本的比例（约 $n^2/4^n$）抵消，所以阈值几乎不随 n 变。

---

## 4. 误选随 k 的规律（Q101(b)）

32 个种子（`q101_summary.txt`）：

| k | 最难行数 | 锥成立 | $G_F$ 误选（种子数） | $G_*$ 误选（种子数） | 列比中位数 F / N | $\|G_*-G_F\|$ 中位数 |
|---|---|---|---|---|---|---|
| 1 | 19.7 | 0/32 | 328 (29) | 1404 (32) | 1.19 / 1.56 | 0.448 |
| 2 | 37.2 | 0/32 | 28 (6) | 368 (27) | 0.92 / 1.14 | 0.376 |
| 3 | 56.0 | 0/32 | 12 (4) | 78 (14) | 0.85 / 0.99 | 0.378 |
| 4 | 74.1 | 0/32 | **0** | 8 (3) | 0.61 / 0.82 | 0.325 |
| 5 | 90.8 | 1/32 | 0 | 14 (2) | 0.56 / 0.75 | 0.320 |
| 6 | 111.8 | 3/32 | 0 | 4 (1) | 0.27 / 0.52 | 0.412 |
| 7 | 129.2 | 17/32 | 0 | **0** | 0 / 0 | — |
| 8–16 | ≥148 | 28–32/32 | 0 | 0 | 0 / 0 | — |

（k=7 起，锥成立的种子上 $G_*-G_F$ 只沿 $T$，即线段 $I+bT$ 上的点，求解器选在哪一点是任意的。）

**规律**：
1. **两个阈值。**
   - **恢复阈值** $k_c\approx7$：$G_F=I$，核范数最优集变成 $I+bT$，由 Wendel 型锥条件精确刻画。
   - **误选阈值**：$G_F$ 在 k=4 达到，早于 $k_c$。$G_*$ 的误选在 $k\approx3$–4 降到零星水平，但要到 $k_c$ 才完全消失。
2. **机制。** 误选只取决于列比是否超过 1。列比是位移的陡峭函数：位移需要达到相对 O(1)，约 $\|G-I\|\gtrsim0.5$–0.8，才会出现误选。
   - $G_F$ 的位移 = $\operatorname{dist}(I,K)$（B1），随 k 连续减小，所以在阈值前就降到误选线以下。
   - $G_*$ 的位移在阈值前不收缩（B2），所以误选拖到阈值前，并在 $k_c$ 处一次性消失。
3. **试点的位置。** k=1 只有约 19 条最难比较，约为 $N_c$ 的 15%，深处区间 (ii)。此时两种极限都远离 $I$，$\|G_F-I\|=1.13$，$\|G_*-I\|=1.28$。
   - $G_*$ 的列比更大（1.56 对 1.19），所以误选多 4.3 倍。
   - 列比的差别主要来自 $S$ 的非对角部分：相对大小为 0.338 对 0.240，而 $A$ 是 0.263 对 0.283，几乎相同。这正是推论 A 的预言。
4. **没做到的。** 阈值以下误选数没有闭式。这是一个"离散总体 + 随机锥"的最大间隔问题，与感知机/SVM 的统计力学（Gardner 型计算）同类。这里只给出精确的阈值判据、Frobenius 位移的精确刻画（B1），以及数值标度。

---

## 5. 定理 C：区间 (i) 的残差与命题 C（Q101(c) 的动力学部分）

**设定**：
- 设 $I\in\operatorname{relint}K$，且 $\operatorname{span}K=T^\perp$。重数记为 $m_i$，$z$ 与 $-z$ 给出同一行，计重。
- **最难层残差**（Soudry 2018 中"残差 $\tilde w$"的对应物）：
  $$Y_*=\arg\min_{Y\in V}\sum_{i\in\mathcal S_2}m_ie^{-\langle X_i,Y\rangle}.$$
  relint 保证它存在且唯一。
- **曲率**：$\mathcal K=8\operatorname{Cov}_w(X)|_V$，权重 $w_i\propto m_ie^{-\langle X_i,Y_*\rangle}$。
- 两种流都从 $\alpha_0I$ 出发；联合流取平衡初值 $U=V$。

**定理 C（形式渐近展开；α → ∞）.** 记 $\Delta=G-\alpha I$，$e=P_V\Delta-Y_*$。
1. **直接流**：$e=O(e^{-\lambda_{\min}(\mathcal K)\alpha})+O(e^{-\alpha/2})$，后一项来自次难层。$T$ 分量冻结在有限值，相对值 → 0。
2. **平衡的联合流**：
   $$e=\frac{e_1}{\alpha}+\frac{e_2}{\alpha^2}+O(\alpha^{-3}),\qquad e_1=\mathcal K^{-1}P_V\operatorname{Sym}(Y_*),\qquad e_2=\mathcal K^{-1}\big(e_1+P_V\operatorname{Sym}e_1+Q(e_1,e_1)\big).$$
   其中 $Q(h,h)=4\kappa_3^{w}(X,\langle X,h\rangle,\langle X,h\rangle)$ 是数据力的二阶项。
   - $T$ 分量的相对值 $b=\beta/\alpha$ 收敛到常数 $b_\infty$，即平坦面上的坐标。
   - 若 $b_\infty\ne0$，把 $\mathcal K$ 换成 $\mathcal S_b\mathcal K$，其中 $\mathcal S_b(Z)=\tfrac12[(I+bT)Z+Z(I+bT)]$。

**推导（形式）**：
1. **平衡性守恒**：$UU^\top-VV^\top$ 守恒，平衡初值下它为零，所以 $A=(GG^\top)^{1/2}$，$K=(G^\top G)^{1/2}$。
2. **展开预条件子**：写 $G=\alpha M+Y$，$M=I+bT$。则 $A=\alpha M+L$，$K=\alpha M+L'$，且一阶有 $L+L'=2\operatorname{Sym}Y$，与 $M$ 无关。
3. **数据力**：最难层主导，$F/f=8\mathbb E_w[X]=:\Phi$，$f=\operatorname{tr}F/8$；在 $Y_*$ 处 $\Phi=I$。展开为 $\Phi=I-\mathcal Ke+Q(e,e)+\dots$。
4. **α-时间方程**：
   $$\frac{dG}{d\alpha}=\tfrac12(M\Phi+\Phi M)+\frac{\operatorname{Sym}Y}{\alpha}+\text{h.o.t.}$$
   投影到 $V$（$\mathcal S_b$ 保持 $V$ 不变）得
   $$\frac{dY_V}{d\alpha}=\mathcal S_b(\Phi-I)_V+\frac{P_V\operatorname{Sym}Y}{\alpha}.$$
   直接流没有第二项。
5. **按 $1/\alpha$ 的幂逐阶匹配**，即得 $e_1$、$e_2$。

这和 Q21 提案的稀释引理（A7）是同一条式子，只是把展开点从 $\alpha I$ 换成了 $\alpha I+Y_*$。

**命题 C 是特例.**
- 报告的总体（γ>0）的最难层残差为 $Y_*=\lambda E_{15}$，其中 $\lambda=2\operatorname{artanh}\gamma$。在 $Y_*$ 处，倾斜权重被 $e^{-\langle X,Y_*\rangle}$ 精确抵消，所以 $w$ 是均匀的，$\mathcal K=8\,\mathbb E[X\otimes X]=2\mathcal H$。
- 在 $\{15,51\}$ 上，$\mathcal K=\tfrac18\begin{pmatrix}4&1\\1&4\end{pmatrix}$，$z_+$ 方向的特征值为 5/8。
- 于是 $e_1=\dfrac{\lambda/2}{5/8}\,(E_{15}+E_{51})=\tfrac45\lambda\,(E_{15}+E_{51})$，即 $G_{15}-\lambda=G_{51}=\tfrac{4\lambda}{5\alpha}$，正是 C6。
- 跨组元素在 $\mathcal S_b$ 下的因子是 $1+b(T_{11}+T_{55})/2=1$，所以 C6 的常数与 $b_\infty$ 无关。
- γ=0 总体有 $Y_*=0$，效应消失，这与 D2（试点没有单向目标）一致。**有限样本则一般有 $Y_*\ne0$，所以"命题 C 效应"在任何锥条件之上的样本里都会出现，方向是随机的。**

**数值**（`q101_flows_k*.txt`，`q101_summary.txt` 第三部分）：
- 设置：从 $0.5I$ 出发，H=16，U=V 为平衡且各向同性的初值；在 τ 时间用 DOP853 积分（rtol 1e-11），推到 α=256。
- 下表中"一项""两项"是联合流 $\alpha e$ 相对 $e_1$、$e_1+e_2/\alpha$ 的相对误差，"中/大"指种子的中位数/最大值。

| k | relint 种子 | $\lvert Y_*\rvert$ 中位数 | $\lambda_{\min}(\mathcal K)$ 中位数 | 直接流 $\lvert e\rvert$（α=128） | 一项，α=128 中/大 | 一项，α=256 中/大 | 两项，α=256 中/大 | cos 最小（α=256） |
|---|---|---|---|---|---|---|---|---|
| 12 | 32/32 | 4.01 | 0.086 | 4.5e-5 | 0.168 / 0.498 | 0.072 / 0.162 | **0.012 / 0.041** | 0.9997 |
| 16 | 32/32 | 2.85 | 0.126 | 2.2e-7 | 0.104 / 0.178 | 0.047 / 0.075 | **0.006 / 0.014** | 0.9998 |
| 32 | 32/32 | 1.45 | 0.222 | 1.4e-11 | 0.046 / 0.056 | 0.023 / 0.027 | **0.003 / 0.009** | 0.9999 |
| 8 | 26/32 | 10.3 | 0.019 | 0.48 | 0.58 / 1.47 | 0.59 / 1.81 | 0.30 / 14.8 | −0.96 |

- k≥12 时：
  - 一项误差按 $1/\alpha$ 衰减，两项误差按约 $1/\alpha^2$ 衰减；
  - 直接流按 $e^{-\lambda_{\min}\alpha}$ 收敛到 $Y_*$；
  - $Q$ 在 $e_2$ 中所占的中位数为 7.8%/5.1%/3.4%（k=12/16/32），因为分布近似对称，三阶累积量很小；
  - 测得 $|b_\infty|\approx0.002$，可以忽略。
### 5.1 定理 C′：流与显式正则化路径（回应文献轨道的建议）

文献轨道（T7）建议检查：核范数**正则化路径**是否也带有常数 4/5 的反向项。用同一套准静态展开可以算出来：

- 路径 $\min L+\mu R$ 的 KKT 条件为 $F=\mu\nabla R(G)$。在 $\alpha I$ 附近，$F/f=I+\mathsf H_R(Y)/\alpha+\dots$，其中 $\mathsf H_R$ 是 $R$ 在 $I$ 处的归一化 Hessian：Frobenius 为 $\mathrm{Id}$，核范数为 $\mathsf P_{\rm Skew}$（来自定理 A 第 3 条的 $\Omega$）。由此
  $$e_{\rm path}=-\frac{\mathcal K^{-1}\mathsf H_R\,P_VY_*}{\alpha},\qquad e_{\rm flow}=\frac{\mathcal K^{-1}(\mathrm{Id}-\mathsf H_R)\,P_VY_*}{\alpha}.$$
- 所以：
  - 两种参数化都有 $e_{\rm flow}-e_{\rm path}=\mathcal K^{-1}P_VY_*/\alpha$，**与参数化无关**；
  - 联合流 − 直接流 = 核范数路径 − Frobenius 路径 = $\mathcal K^{-1}P_V\operatorname{Sym}(Y_*)/\alpha$。
- 在报告总体（γ=0.2）上，用 Newton 法直接解路径的 KKT 方程（`q101_paths.py`，残差 ≤3e-7），以 $\alpha(G_{15}-\lambda)/\lambda$ 和 $\alpha G_{51}/\lambda$ 读数：

| 对象 | 预言 | α=16 | α=24 | α=48 | Richardson 外推（32, 48） |
|---|---|---|---|---|---|
| 核范数路径 | −4/3, +4/3 | −1.176, +1.137 | −1.202, +1.201 | −1.264, +1.264 | **−1.328, +1.328** |
| Frobenius 路径 | −32/15, +8/15 | −1.904, +0.410 | −1.953, +0.450 | −2.039, +0.489 | **−2.127, +0.529** |
| 路径之差 | +4/5, +4/5 | | | | +0.799, +0.799 |
| 联合流（报告 C6） | +4/5, +4/5 | | | | |
| 直接流 | 0, 0 | | | | |

  （联合流与直接流两行来自报告与本审阅此前的独立复现。）

- **结论**：命题 C 的反向项**不是**核范数正则化路径的性质：核范数路径的反向项是 $\tfrac{4\lambda}{3\alpha}$，而且正向项低于 λ。它是一个动力学量。但"因子化 − 直接"的差恰好等于两条路径之差：
  $$\Big(\tfrac43-\tfrac8{15}\Big)\lambda=\Big(-\tfrac43+\tfrac{32}{15}\Big)\lambda=\tfrac45\lambda .$$
  两种梯度流都在各自路径上加了同一个与参数化无关的偏移 $\mathcal K^{-1}Y_*/\alpha$。前者正是"稀释算子 = 隐式正则的 Hessian"的定量形式。
- 这也回答了 L3 的定位问题：次主阶隐式偏好不能由显式正则化路径读出，但两种参数化之间的**差**可以。

- **临界慢化**（k=8，刚过阈值）：
  - 随着 relint 余量 → 0，$\lambda_{\min}(\mathcal K)\to0$（最小 0.0006），$|Y_*|$ 随之发散（最大 61）；两者的对数相关系数为 −0.986。
  - 渐近区要到 $\alpha\gg1/\lambda_{\min}$ 才出现，α=256 远远不够。直接流本身也收敛得极慢（α=256 时中位数仍有 0.039）。
  - 这给 Q102（因子化向 $G_*$ 收敛很慢）提供了一个候选机制：阈值附近的软模。区间 (ii) 本身的收敛速率尚未分析。

---

## 6. 统一表述（Q101(c)）

在本玩具模型（γ 任意、梯度流、平衡小初值）中，因子化与直接训练的差别**全部**沿定理 A 给出的平坦方向，并分成三层。

| 阶段 / 区间 | 主导项 | 因子化 − 直接 | 对应结论 |
|---|---|---|---|
| 早期（α ≲ 几） | 初值 Gram 各向异性 | 冻结的相对各向异性，只由数据曲率消除，衰减 $e^{-\int\kappa}$ | Q21 / X102–X104（A7） |
| 后期，区间 (ii)：$I\notin K$（$k<k_c$） | 最大间隔问题本身在 $S$ 上不定（LP 型） | **主阶**方向差 $G_*\ne G_F$，在 $S$ 上 O(1)，持久，产生误选 | X101 + 定理 B、B1、B2 |
| 后期，区间 (i)：$I\in\operatorname{relint}K$（$k>k_c$；总体） | 间隔问题已钉住 $S$，只剩 $T$ 平坦 | 方向都是 $I$（因子化取 $I+b_\infty T$）；**次主阶**差 $e_1/\alpha$，衰减 | 命题 C（C5、C6）+ 定理 C |

精确的联系：
- 定理 C′ 把"次主阶隐式偏好"与显式正则化联系起来：单条流不沿自己的路径走，但两种参数化的差等于两条路径的差（§5.1）。
- 命题 C 的 C5（核范数最优集为 $I+bT$）是定理 B 第 3 条的总体情形。
- C6 是定理 C 在 $Y_*=\lambda E_{15}$ 时的 $e_1$。
- 两个区间由同一个锥条件 $I\in K$ 分开；它在总体中自动成立，在有限样本中按 Wendel 型相变成立。
- 两种平坦都来自定理 A，即核范数在 $\operatorname{Sym}G\succ0$ 区域对 $S$ 的零曲率：
  - "间隔问题里的平坦"：对偶矩阵没有 $S$ 分量；
  - "动力学里的平坦"：稀释算子 $\mathsf P_{\rm Skew}$ 等于核范数在 $I$ 处的 Hessian。
- $T$ 在两种意义上都平坦。由于所有最难行都与 $T$ 正交，这一点在任何样本里都成立。

**与 X101"这是解读不是定理"的关系**：现在有了定理 A、B（严格）和定理 C（形式渐近，数值验证到两阶）。L4 可以从"解读"升级为"引理 + 形式定理"。仍然缺的是：
- 定理 C 的严格证明，可以仿照报告对 C6 的证明；
- 区间 (ii) 中误选数的定量理论。

---

## 7. 文献定位（Q105，摘自 `../q21/reports/T7-Q105-literature.md`）

文献由 subagent 检索：40 条通用术语查询、46 个来源，逐源标注了阅读程度。其中 5 篇用 pdftotext 逐段核对，多数是经抓取工具转述的相关章节。本节只列结论；出处与阅读程度以原报告为准。

| 论断 | 判断 | 关键出处 |
|---|---|---|
| 因子化 → 核范数最大间隔，直接 → Frobenius | **已知** | Gunasekar et al. 2018（ICML，Thm 7，带条件，最早出处）；Lyu & Li 2020（KKT 点）；Soudry 2018。Tarzanagh 2023 Thm 2 是正则化路径而非 GD；Sheen 2024 的假设本设定不满足 |
| PSD 上核范数 = 迹 | 已知（教科书） | Gunasekar 2018 Remark 2 等 |
| 定理 A 的局部展开与"对 $S$ 平坦"，以及用它同时解释非唯一与泛化变差 | **未见先例** | 同族机制：Braun–Hashimoto–Imaizumi 2026（谱几何下对偶平坦 → 非唯一 → 泛化优劣随数据翻转；只读了相关章节） |
| 核范数解单比特泛化**更差** | 未见先例；已有比较都是相反方向（目标低秩或与测试对齐时核范数更好） | Woodworth 2020、Huang 2025、Ma 2026 |
| 锥条件 / Wendel 型阈值（定理 B） | 工具已知，应用未见 | Wendel 1962；Wagner–Welzl 2001（Wendel 值是 P(0∈conv) 的**上界**，平衡分布时取等，与 §3 中实测略低于 Wendel 一致）；Hayakawa–Lyons–Oberhauser 2021（任意分布，含离散：$1/(2\alpha_T)\lesssim N\lesssim3d/\alpha_T$，$\alpha_T$ 为 Tukey 深度） |
| 次主阶 1/log t 的参数化依赖（命题 C、定理 C、C′） | **未见先例** | 已知的只有主阶速率、Soudry Thm 4 的残差极限、Nacson 2019 的残差有界；最近邻 Moroshko 2020（初值尺度进入隐式偏好，不是数据驱动的反向项） |
| 早期 Gram 冻结（L2 / A7） | 部分覆盖 | 零件已知（Stöger & Soltanolkotabi 2021；Arora 2019 Thm 3；Jacot 2021；Dai–Karzand–Srebro 2021 的 Schatten-2/L），但相关定理恰好排除了 $F(0)\propto I$ 的退化情形 |
| 最近邻 Huang 2025、Ma 2026 | 核对后两篇都是 **OV 电路**的合并/分解，不是 QK（Ma 把 $W_{KQ}$ 固定为 0），结论都在主阶 | Ma Thm 3.3：只有正向数据时主阶反向间隔恰为 0，与"本文反向项只在次主阶"相容 |

**对既有文档的修正建议**（待合并时执行）：
- `03-assessment.md`：
  - Tarzanagh 2023 注明是正则化路径；
  - Huang 2025 的多类情形只到 KKT 点；
  - Ma 2026 假设 SVM 解唯一；
  - 补 Gunasekar 2018 ICML 为最早出处。
- `CLAUDE.md` 文献段："Huang 2025 与 Ma 2026 在主阶方向层面展示因子化改变反向关联"应补一句"二者分解的是 OV 电路而非 QK"。

**定位**：
- 动力学工具与"因子化 → 核范数"都是已知的。
- 本审阅新增的三点在检索范围内都未见先例：
  1. 定理 A 的局部等价及其泛化含义（与既有比较方向相反的一个受控反例）；
  2. 定理 B 的锥阈值，即两个极限精确恢复总体解的样本量；
  3. 定理 C / C′ 的次主阶结构，即参数化之差等于路径之差，而流与路径相差一个与参数化无关的项。
- 第 3 点把命题 C 从"一个设计好的现象"变成"任何锥条件之上的样本都有的一般结构"。

## 8. 局限与下一步

**局限**：
- 定理 C 是形式渐近展开：用了平衡小初值的极限与逐阶匹配，没有给出余项估计。
- 区间 (ii) 中 $G_*$ 的位移为什么停在 O(1)，目前只有 LP 顶点的图像和数值，没有下界定理。
- Wendel 只是近似（对角部分不对称、离散、有重复）；一般 n 的 $k_c$ 是外推。
- 所有结论都限于梯度流/GD 加 logistic 损失。试点用的是 Adam，有限 α，见 Q103。

**下一步**（建议并入 Q21 提案的轨道体系）：
1. **复核**：按提案 §7 由独立 verifier 从定义重推定理 A、B，并独立实现锥判据与 $Y_*$。T8 与本节合并。
2. **定理 C 严格化**：在区间 (i) 中证明 $\alpha e\to e_1$。可以仿照报告证明 C6 的路线（不变流形 + 比较原理）。
3. **区间 (ii) 位移律**：
   - 证明或否证"$G_*$ 的位移在 $I\notin K$ 时有与值差无关的下界"；
   - 解释 $G_*$ 误选在 k=3–6 的长尾；
   - 研究 $\operatorname{dist}(I,K)$ 随 $N$ 的标度（锥积分几何 / 统计维数）。
4. **Q102**：阈值附近的软模（$\lambda_{\min}(\mathcal K)\to0$）与区间 (ii) 慢收敛之间的定量联系。
5. **Q104**：多候选 softmax 版本中锥条件与阈值的对应。
