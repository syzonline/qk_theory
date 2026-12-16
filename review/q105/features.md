# 无约束特征模型　从实际训练到类别几何

**任意正类别计数下，满足下述初值条件的双因子训练达到中心化标签方向。每个竞争类别的分差还可以算到加性 $o(1)$。** 这是[全局定理](../q101/tame.md)的外部应用。静态目标和极因子的符号已有直接先例。这里每个样本的特征单独训练。[Huang 的固定注意力模型](huang.md)把不同问题的输入绑在主体和关系上，需要另一份最优解证明。

## 1　与已有工作的关系

- [Thrampoulidis 等，定理 1、推论 1.2，第 6–7 页](https://arxiv.org/pdf/2208.05512#page=6)在多数类与少数类各有一个样本量的 STEP 设定中给出全局最优的中心化标签及其奇异值分解所定的两侧 Gram 阵，称为 SELI 几何。[附录 I.2，第 53–54 页](https://arxiv.org/pdf/2208.05512#page=53)明确区分静态全局解和未正则化梯度下降能否到达它。[Abrahao，附录 B.4 引理 3，第 25 页](https://arxiv.org/pdf/2607.09487#page=25)对任意正对角矩阵给出了更一般的极因子符号证明，下面只用其等权投影特例。
- [Ji 等，定理 3.2 与例 3.1，第 5–6 页](https://arxiv.org/pdf/2110.02796#page=5)在均衡设定、交叉熵进入低损失后，得到梯度流方向聚点的参数 KKT，也展示了非最优驻点。[Garrod 等，定理 1–3，第 5–7 页](https://arxiv.org/pdf/2512.04006#page=5)在均衡、类别数为二的幂时，证明 Hadamard 初始化下的平衡正谱动力学收敛到神经坍缩。[HiLD 2026 的 STEP 模型，附录 A.2 定理 5](https://openreview.net/pdf/f5e103187340913ed82e5a9d60e1e088b39a8e02.pdf#page=12)也在指定谱初始化下研究不变子空间。本页允许一般左右基及任意类别计数，但对初值的惯性另有要求，因子完全平衡的起点不在其中。

## 2　训练结论

取 $K\ge2$ 个类别、$N$ 个样本，标签 $y_i$，每类计数 $n_c>0$。设分类器列阵 $U\in\mathbb R^{h\times K}$、自由特征列阵 $V\in\mathbb R^{h\times N}$，无偏置、无正则。写
$$
G=U^\top V,\qquad m_{ij}=G_{y_i i}-G_{ji},\quad j\ne y_i,\qquad
L=\sum_i\omega_i\log\left(1+\sum_{j\ne y_i}e^{-m_{ij}}\right),\quad \omega_i>0 .
$$
令 $Y=[e_{y_i}]_i$，$\Pi=I_K-\mathbf1\mathbf1^\top/K$，$Z=\Pi Y$，$m=\min m_{ij}$。在训练所用的列上令
$$
\Delta_0=U_0\Pi U_0^\top-V_0V_0^\top,\qquad
n_+(\Delta_0)=K-1\quad\text{或}\quad n_-(\Delta_0)=N .
$$
对有联合密度的初值，$h\ge K+N-2$ 足以使条件几乎必然成立。确定性初值可直接验惯性，例如 $h=K-1$、$U_0\Pi$ 满行秩且 $V_0=0$。梯度流和[充分小固定步长的同步全批量梯度下降](../q101/gd.md)都满足
$$
m\to\infty,\qquad
\frac{G}{m}\to Z,\qquad
\frac{U^\top U}{m}\to\sqrt{ZZ^\top},\qquad
\frac{V^\top V}{m}\to\sqrt{Z^\top Z}. \tag{1}
$$
同类的特征之差除以 $\sqrt m$ 趋于零。进一步令 $A$ 是 $\Pi\operatorname{diag}(n_c)\Pi$ 在 $\mathbf1^\perp$ 上的逆平方根，在 $\mathbf1$ 上取零，并令
$$
\lambda_{ij}=-A_{j,y_i}>0,\qquad a_{ij}=\lambda_{ij}/\omega_i,\qquad a_{\max}=\max_{i,j\ne y_i}a_{ij}.
$$
则每项分差都满足
$$
m_{ij}=m+\log(a_{\max}/a_{ij})+o(1). \tag{2}
$$
例如类别均衡且所有权重相同时，$\Pi G=mZ+o(1)$。任意正重加权都不改写 (1)，但可以改变 (2) 的常数。

## 3　证明

比较行是 $X_{ij}=(e_{y_i}-e_j)e_i^\top$。左右有效维数分别为 $K-1,N$，且各列的 $K-1$ 个比较构成零和空间的一组基。$Z$ 的所有分差为 1。$D=AZ$ 是它的极因子，算子范数为 1。为核对符号，记 $T_t=\operatorname{diag}((n_c+t)^{-1})$，$v_t=T_t\mathbf1$。在 $\mathbf1^\perp$ 上解线性方程，再用逆平方根的积分表示，得
$$
A=\frac1\pi\int_0^\infty t^{-1/2}
\left(T_t-\frac{v_tv_t^\top}{\mathbf1^\top v_t}\right)\,dt .
$$
括号内的矩阵消灭 $\mathbf1$，左乘 $\Pi(\operatorname{diag}(n_c)+t I)\Pi$ 得 $\Pi$。每个非对角元严格负，故 $D=\sum_{i,j\ne y_i}\lambda_{ij}X_{ij}$，全部系数严格正。这也可由前述引理 3 对 $\Pi\operatorname{diag}(\sqrt{n_c})$ 的结论得到。

对可行 $G$，$\|G\|_*\ge\langle D,G\rangle\ge\langle D,Z\rangle=\|Z\|_*$。取等迫使所有分差恰为 1，即 $G=Z+\mathbf1 b^\top$。此时 $G^\top G=Z^\top Z+Kbb^\top$，若 $b\ne0$，有序特征值逐项不减且至少一项严格增大，核范数严格增大。故最优解唯一。由[矩形及投影推论](../q101/tame.md) §5 和[有界不平衡下的 Gram 恒等式](../q101/dual-rate.md)式 (10) 得 (1)。

在有效空间内 $Z$ 满行秩，因此[参数对齐](../q101/interpolation.md) §2.2 给出归一化乘积负梯度 $M\to D/\|Z\|_*$。比较行线性无关，故每条在 $M$ 中的系数趋于 $\lambda_{ij}/\|Z\|_*$。这些系数正比于 $\omega_i e^{-m_{ij}}(1+o(1))$，相除、取对数、减去最小分差便得 (2)。证明同样适用于离散节点。这里刻画的是训练样本的特征与输出几何。未见输入的预测需要指定特征共享机制。
