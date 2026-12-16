# Q101　硬约束凸包在 62 维空间中的内半径

**定理。** 原 32 份 $k=16$ 数据集分别满足
$$
\boxed{\qquad\min_{i\in\mathcal I}\langle X_i,Y\rangle
\le -0.0620\,\|Y\|_F\qquad (Y\in W).\qquad} \tag{1}
$$
对 $Y\ne0$ 不等式严格。这里沿用[恢复判据](sampling.md)的记号，$T=\operatorname{diag}(I_4,-I_4)$，$W=\{I,T\}^\perp$，$\mathcal I$ 是抽到的二位翻转行。等价地，$\operatorname{conv}\{X_i-I/8:i\in\mathcal I\}$ 的内部包含 $W$ 中半径 $0.0620$ 的闭球。[逐份证书](../checks-indep/out/q101_inradius.csv)给出的下界范围是 $0.0620$ 至 $0.0699$，最低下界出现在种子 120。数值对应这 32 份数据，未对新样本的内半径作概率推断。

**用于方向控制。** 写 $G=\alpha I+\xi T+Y$，$Y=\Pi_W G$。若所有硬约束的分差至少为 $f$，由 $\operatorname{tr}X_i=1$、$\langle T,X_i\rangle=0$ 得
$$
0.0620\|Y\|_F\le\alpha-f. \tag{2}
$$
对 $G=U^\top V$，令 $S=(\|U\|_F^2+\|V\|_F^2)/2$，有 $8\alpha\le S$。可取 $f=-\log(e^L-1)$，其中 $L$ 是 logistic 总损失，每行损失均不超过 $L$。采用[定理 F 应用式 (6)](face.md)的参数 $\eta=0.06$，若 $f>0$ 且 $S/f\le8.02$，则
$$
\|\Pi_W G\|_F/S\le (1/8-1/8.02)/0.06=1/(3208\cdot0.06)<0.005196.
$$
这同时控制对称与反对称偏差。$T$ 方向完全不影响硬约束。若同时有 $\min(\sigma_{\min}(U),\sigma_{\min}(V))/\sqrt S\ge1/4$，[线段选解证明 §2](face.md)进一步排除两个端点，并证明从该时刻起每个单比特分差均大于 $0.0016 S$。

## 1　把不等式两两相乘

取线性基映射 $V_W:\mathbb R^{62}\to W$，前六列是 $E_{jj}-E_{44}$（$j=1,2,3$）和 $E_{jj}-E_{88}$（$j=5,6,7$），其余列是全部非对角矩阵单位。记
$$
D=V_W^\top V_W=\operatorname{diag}(I_3+\mathbf1\mathbf1^\top,I_3+\mathbf1\mathbf1^\top,I_{56}),\quad
A_i=\binom{1}{2V_W^\top X_i},\quad A=[A_i]_{i\in\mathcal I}.
$$
每个 $A_i$ 都是 $\{-1,0,1\}$ 整数列。若存在 $Y=V_W v$，$v^\top D v=1$，使所有 $\langle X_i,Y\rangle\ge-\eta$，则松弛向量 $z=A^\top(2\eta,v)^\top$ 逐项非负。于是对任意**逐项非负**的对称矩阵 $B$ 都有 $z^\top Bz\ge0$。

给定 $B$，算出
$$
ABA^\top=\begin{pmatrix}a&b^\top\\ b&-H\end{pmatrix},\quad
\beta=1+\left\lfloor\sqrt{b^\top D^{-1}b}\right\rfloor,\quad
c=\left\lceil4a\eta^2+4\beta\eta\right\rceil .
$$
若 $H-cD\succ0$，则 $|b^\top v|\le\beta$，从而
$$
z^\top Bz=4a\eta^2+4\eta b^\top v-v^\top Hv
<4a\eta^2+4\eta\beta-c\le0,
$$
矛盾。按 $\|Y\|_F$ 缩放即得 (1)。整个判据只需检验一个 $62\times62$ 矩阵的正定性和 $B$ 各元素的符号。

**为什么要用二次式。** 一种直接做法是为球内每个 $Y$ 选择仿射凸组合权重 $\lambda_i+\langle R_i,Y\rangle$，表示 $Y=\sum_i(\lambda_i+\langle R_i,Y\rangle)Z_i$，$Z_i=X_i-I/8$，$R_i\in W$。非负性给出 $\lambda_i\ge\eta\|R_i\|_F$。对该线性部分在 $W$ 上取迹，有
$$
62=\sum_i\langle Z_i,R_i\rangle
\le\sqrt{31/8}\sum_i\|R_i\|_F\le\sqrt{31/8}/\eta,
$$
因为 $\|X_i\|_F^2=4$、$\sum_i\lambda_i=1$。这类证明至多给出 $\eta\le\sqrt{31/8}/62<0.032$。式 (1) 利用了松弛量之间的二次关系。

## 2　寻找候选与整数验算

[脚本](../checks-indep/q101_inradius.py)读取与[轨迹验证](validation.md)相同的[固定输入](../checks-indep/out/q101_inputs.npz)中 `C16` 数组，行是 $2X_i$，首轴为种子 100 至 131。抽样过程见 [export_inputs](../checks-indep/q101_path.py) 和[原 Q22 生成器](../checks-indep/pilot/q22_gd.py)。在 `review/checks-indep` 中运行

```sh
/usr/bin/python3 -IB q101_inradius.py > out/q101_inradius.csv
```

1. **寻找候选。** 以 $r=0.070$ 为搜索目标，希望 $ABA^\top$ 接近 $C=\operatorname{diag}(1,-4r^2D)$。令 $L_0$ 为 $AA^\top$ 的 Cholesky 下三角因子之逆，$U_0=L_0A$，$C_0=L_0 C L_0^\top$。对
   $$
   F(J)=\tfrac12\|[U_0^\top J U_0]_+\|_F^2-\langle J,C_0\rangle
   $$
   作 128 步加速梯度迭代，其中正部逐项取值。梯度是 $U_0[U_0^\top J U_0]_+U_0^\top-C_0$，因 $U_0U_0^\top=I$，其 Lipschitz 常数至多为 1。将末步的正部对称化，放大 $2^{44}$ 后取整得到 $B$。用最小广义特征值近似选取 $\eta=q/10^4$。上述浮点步骤只生成候选。
2. **精确验证。** 检查 $B$ 对称逐项非负。硬行数 $n$ 满足 $n^2\max B_{ij}<2^{60}$，故 $ABA^\top$ 运算适合有符号 64 位整数。两块 $D^{-1}$ 均为 $I_3-\mathbf1\mathbf1^\top/4$，其余为单位阵，$4b^\top D^{-1}b$ 为整数。用整数平方根求 $\beta$，有理数向上取整求 $c$，检查 $0<q$、$c<2^{60}$，故 $H-cD$ 也在整数范围内。
3. **正定性。** 取近似 Cholesky 逆乘 $2^{42}$ 后取整为 $R$。用任意精度整数计算 $K=R(H-cD)R^\top$，检查表中 `congruence_margin` 即 $\min_i(K_{ii}-\sum_{j\ne i}|K_{ij}|)$ 严格为正。于是 $K\succ0$，$R$ 可逆，$H-cD\succ0$。无需对迭代误差、浮点特征值或近似逆的精度作假设。
