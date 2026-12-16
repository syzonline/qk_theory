# Q101　互逆变换后允许多大幅度的逐行缩放

**结论。** [附近模型推论 2](nearby.md) 的缩放半径可以统一取为 $c\epsilon$，其中 $c>0$ 与训练集、$k$、初值均无关。这个**线性阶**在要求覆盖所有一般位置缩放分布时不能提高。即使 $k=225$，对每个 $C>1$，半径 $C\epsilon$ 的邻域内也会有非空开集使所有核范数最优解严格误选。这里没有确定最大的可行常数 $c$。

记 $E=E_{15}$、$R=I+\epsilon E$，$\widehat X_i=R^{-T}X_iR^\top$。训练行是 $a_i\widehat X_i$，测试只作互逆变换。设 $\delta=\max_i|a_i-1|$，训练的单位间隔解为 $\widehat G$，原坐标下读出矩阵为 $G=R^{-1}\widehat G R$。以下的加强恢复条件 $\mathcal H'$ 是指 $I$ 在硬行非负锥内，且硬行在 $\mathcal W_s+\operatorname{span}\{E\}$ 上的投影凸包把原点包含在内部，其中 $\mathcal W_s=\{I,T\}^\perp\cap\mathrm{Sym}(8)$，$T=\operatorname{diag}(I_4,-I_4)$。

## 1　充分界

**定理。** 存在 $K,\epsilon_0,\delta_0>0$，使每份满足 $\mathcal H'$ 的八位数据、每个 $0<\epsilon<\epsilon_0$ 和 $0\le\delta<\delta_0$ 都满足
$$
\|\widehat G_F-I\|_F\le K\delta,\qquad
\|\widehat G_N-I\|_F\le K\delta/\epsilon . \tag{1}
$$
第二式适用于全部核范数最优解。

**先在相同迹上构造比较点。** 变换保持 $I$，所以硬行仍有表示 $I=\sum_i\lambda_i\widehat X_i$，$\lambda_i\ge0$，$\sum_i\lambda_i=8$。下界由约束给出，上界用可行点 $I/(1-\delta)$ 与最优性，分别用 $\operatorname{tr}\widehat G\le\sqrt8\|\widehat G\|_F$ 或 $\operatorname{tr}\widehat G\le\|\widehat G\|_*$。于是
$$
8/(1+\delta)\le\operatorname{tr}\widehat G\le 8/(1-\delta),\quad
\tau=\operatorname{tr}\widehat G-8=O(\delta).
$$

在**原坐标**中取 Frobenius 范数最小的 $Z$ 满足
$$
\operatorname{tr} Z=\tau,\qquad \langle Z,X_i\rangle\ge1/a_i-1
\quad(i\text{ 为硬行}).
$$
$G-I$ 可行。$Z$ 一定位于迹等式与活跃约束的法向张成空间内，否则沿正交分量的反向移动足够小的一步就能减小范数。选这些法向的任一独立基作行矩阵 $A$，则 $\operatorname{vec}Z=A^\top(AA^\top)^{-1}r$，其中右端 $r$ 的每个元素都是 $O(\delta)$。全部可能的 $A$ 只涉及原始离散行和 $I$，种类有限，故 $\|Z\|_F=O(\delta)$ 一致成立。

令 $D=RZR^{-1}$，仍有 $\|D\|_F=O(\delta)$。$I+D$ 与 $\widehat G$ 同迹且满足缩放后的硬约束。其他原始行在 $I$ 处的分差至少为 $3/2$，故充分小的 $\delta$ 使 $I+D$ 满足全部约束。

**同迹比较把反对称误差压到一阶。** 对 $F$，将最优性不等式 $\|\widehat G_F\|_F^2\le\|I+D\|_F^2$ 在 $I$ 展开，线性项相同，直接得到 $\|\widehat G_F-I\|_F\le\|D\|_F$。对 $N$，由 $2\|B\|_*\le 8+\|B\|_F^2$ 得
$$
0\le\|\widehat G_N\|_*-\operatorname{tr}\widehat G_N
\le\|I+D\|_*-\operatorname{tr}(I+D)\le\tfrac12\|D\|_F^2.
$$
对任意 $B=QP$，其中 $Q$ 正交、$P\succeq0$，有
$$
\|\operatorname{skew}B\|_F^2\le \|(Q-I)P\|_F^2
\le 2\|B\|_{\rm op}(\|B\|_*-\operatorname{tr}B).
$$
第二步用 $P^2\preceq\|P\|_{\rm op}P$。由此 $\|\operatorname{skew}\widehat G_N\|_F=O(\delta)$。若仅用 $I/(1-\delta)$ 比较，通常在这一步只能得到 $O(\sqrt\delta)$。

**恢复 $T$ 方向。** 分解 $\widehat G_N=(1+\tau/8)I+Y+bT+S$，其中 $Y\in\mathcal W_s$，$S$ 反对称。用 $R^{-1}TR=T+2\epsilon E$，每条硬约束给出
$$
\langle X_i,R^{-1}YR+2\epsilon bE\rangle\ge -O(\delta).
$$
由 $\mathcal H'$，在 $\epsilon=0$ 和 $\|Y\|_F^2+z^2=1$ 上，$\min_i\langle X_i,R^{-1}YR+zE\rangle$ 严格为负，这里的 $i$ 只取硬行。用单位球紧性与数据空间有限性，充分小的 $\epsilon$ 下该最小值仍统一小于某个 $-\eta<0$。令 $z=2\epsilon b$ 并按长度缩放，就得 $\|Y\|_F+|\epsilon b|=O(\delta)$，证明 (1)。

**用于风险界。** 因 $R,R^{-1}$ 一致有界，(1) 也控制 $G-I$。单比特分差在 $I$ 处为 $1/2$，线性泛函的 Frobenius 范数为 $\sqrt2$。故统一选取足够小的 $c>0$，$\delta<c\epsilon$ 时满足 $\mathcal H'$ 的样本在所有测试上严格正确。其余样本中，[推论 2](nearby.md) 用到的唯一解若有严格负分差或全部分差严格为正，则由最优集的上半连续性在 $(\epsilon,\delta)\to(0,0)$ 时保持相应判断。可能的数据有限，再统一缩小 $\epsilon_0$ 即可。

因此可取 $a_i=1+\epsilon^2\xi_i$，给定训练集后 $\xi$ 在 $[-1,1]^n$ 内有联合密度。对每个固定的充分小 $\epsilon>0$，[一般位置推论](flow.md)都保证几乎处处的尺度使所有满足 (I) 的初值达到全局核范数方向。这个几乎处处的断言是逐个固定 $\epsilon$ 作出的。

## 2　更大的尺度可以破坏严格正确

取 $k=225$，满足 $\mathcal H'$。沿用[逐行缩放反例](scaling-counterexample.md)的正交矩阵 $Q_e$ 和正定矩阵 $H$，即
$$
Q_e=\frac{1}{1+e^2}\begin{pmatrix}1-e^2&-2e\\2e&1-e^2\end{pmatrix}\oplus I_6,
\qquad H=\begin{pmatrix}1&2\\2&5\end{pmatrix}\oplus I_2.
$$
令 $e=\epsilon^2$，取 $\widehat G=Q_e\operatorname{diag}(2I_4,eH)$。它的正交极因子为 $Q_e$，原坐标下读出为
$$
G=I+T+2\epsilon E_{15}+O(\epsilon^2).
$$
若 $s_1=-s_5$，翻转第 5 位的单比特测试分差为 $-\epsilon+O(\epsilon^2)$，严格为负。

原始行 $X_i=s(s\odot m)^\top/2$ 在第一组翻转 $r_i$ 位，则
$$
\langle \widehat X_i,\widehat G\rangle
=r_i+\epsilon s_1s_5m_5+O(\epsilon^2).
$$
当 $r_i=1$ 时取其倒数为 $a_i$，其余取 $a_i=1$。故 $\widehat G$ 可行且 $\delta\le\epsilon+O(\epsilon^2)$。

**唯一最优性。** 将对偶矩阵写回原始行的坐标，令 $D_0=R^\top Q_e R^{-T}$。由于 $Q_e$ 在两组间没有非对角元，
$$
\langle T,D_0\rangle=\langle T-2\epsilon E_{15},Q_e\rangle=-4e^2/(1+e^2).
$$
任选一条在第一组翻一位、在第二组翻两位的行 $X_0$，有 $\langle T,X_0\rangle=-1/2$。取 $\lambda=8e^2/(1+e^2)>0$，则 $D_0-\lambda X_0\in T^\perp$ 且趋于 $I$。全体硬行在 $T^\perp$ 中的非负锥把 $I$ 包含在内部，见[正乘子构造](scaling-counterexample.md)。故 $D_0-\lambda X_0$ 是全体硬行的严格正组合。将等式变换回去，就得到 $Q_e$ 在变换后硬行及 $\widehat X_0$ 上的严格正表示。各权重再除以 $a_i$ 就是缩放问题的正乘子。这些活跃行张成整个矩阵空间，故核范数最优解唯一。

任给 $C>1$，充分小的 $\epsilon>0$ 使 $\delta<C\epsilon$。每个这样的固定 $\epsilon$ 下，最优集上半连续性使同一严格误选在该尺度向量的某个开邻域内对所有最优解保持，且可保持 $\delta<C\epsilon$。排除一般位置推论的例外零测集后仍有正测度，故可取支持在此邻域的绝对连续缩放分布，使联合流的极限误选概率为 1。这证明统一半径的量级上界。它没有估计均匀抽满整个立方体时的失败概率。

## 3　有理实例

[脚本](../checks-indep/q101_radius.py)以无界整数矩阵同时核对原反例和本节反例的全部 57,600 条比较、正对偶权重和一项测试。取 $\epsilon=1/100$，$e=1/10000$，算得 $\delta/\epsilon<1.069$，测试分差小于 $-0.0100$。见[输出](../checks-indep/out/q101_radius.txt)。在 `review/checks-indep` 运行

```sh
python -IB q101_radius.py > out/q101_radius.txt
```
