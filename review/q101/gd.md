# Q101　固定步长的全批量梯度下降

**连续流的全局间隔、对偶增长率、等宽两组的内部选解都能传给充分小的固定步长。** 证明给出两个可算的充分条件。一个只看初始点，另一个容许先从任意点更新有限次。后一种可直接检查原试点实际使用的步长。本页考虑实数算术中的同步更新，训练损失的总和与平均会改变步长单位。

[主报告](README.md) · [速度误差下的定理](interpolation.md) · [连续流全局证书](tame.md) · [有限步程序](../checks-indep/q101_gd.py)

## 1　精确陈述

取[定理 G §5](tame.md)的有限可分矩形测量 $X_i$ 及任意固定正权重。训练损失 $L$ 为成对 logistic、分组 softmax 交叉熵或指数损失。权重 **按实际步长的单位保留**。记 $G=U^\top V,\ W=[U\ V],\ S=\|W\|_F^2/2,\ m_i=\langle X_i,G\rangle,\ m=\min_i m_i$，定义
$$
\begin{gathered}
w_i=-\partial L/\partial m_i,\quad R=\sum_i w_i,\quad M=\sum_i w_iX_i/R,\qquad
B=\max\{1,\max_i\|X_i\|_{\rm op}\},\\
\Delta=UU^\top-VV^\top,\qquad
\lambda(W)=\max\{\lambda_{d_1}(\Delta),\lambda_{d_2}(-\Delta)\}.
\end{gathered}
$$
这里 $d_1,d_2$ 是两侧列数，特征值降序，缺少的第 $d_i$ 项取零。分组损失写成
$L=\sum_g\nu_g\log(1+\sum_{i\in I_g}c_i e^{-m_i})$，令 $\omega_i=\nu_g c_i$，取 $\sigma=\min(\min_g\nu_g,\min_i\omega_i)$。指数损失 $L=\sum_i\omega_i e^{-m_i}$ 取 $\sigma=\min_i\omega_i$。

**联合更新定理。** 每次在同一个旧状态的两个因子上计算梯度，
$$
W_{j+1}=W_j+\eta R_j W_jJ(M_j),\qquad s_0=0,\quad s_{j+1}-s_j=\eta R_j .
$$
满足下列任一条件即可。

- 初值 $\lambda(W_0)>0$，固定 $\eta>0$ 充分小。§3 给出只依赖已知量的取法。
- 固定 $\eta>0$。在任意一个有限步状态上验得
$$
\boxed{\qquad
L\le\sigma/16,\qquad
\eta B^2(1+S)L\le1/5,\qquad
\lambda(W)>2\eta L .
\qquad}\tag{1}
$$
第二条对该步之前的轨道没有要求。

则 $L_j\to0,\ s_j\to\infty$，且对某个 $\gamma>0$，有
$$
\frac{m_j}{S_j}\to\gamma,\qquad
\frac{G_j}{m_j}\longrightarrow G_*\in
\arg\min\{\|G\|_*:\langle X_i,G\rangle\ge1\},\qquad
\liminf_j\|M_j\|_{\rm op}=\gamma . \tag{2}
$$
同时成立[增长率定理](dual-rate.md)的全时间极限和正指数公式，只需取 $s=s_j$。若有[两组内球](interior.md)式 (1)，$G_*=I+\tau T,\ |\tau|<1$。在 $X_i$ 只用到两侧部分方向时，可如[定理 G §5.3](tame.md)先投影再检查条件，因为未用到的因子列在离散更新中也不变。

**直接更新。** 从任意有限 $G_0$ 开始，$G_{j+1}=G_j+\eta R_j M_j$ 在充分小固定步长下满足 $L_j\to0,\ G_j/m_j\to G_F$，$G_F$ 是唯一的单位间隔最小 Frobenius 范数解。若整个空间有 Hessian 上界 $K$，则 $0<\eta K\le1$ 足够。

因此对固定数据和固定适用初值，存在一个正的步长区间，最大间隔问题相同，具体多解选点仍可能不同。对一份固定的八位初值，全部抽样结果只有有限多种，故可以取有限多个步长上界的最小值。对重新抽取高斯初值，不能据此声称存在一个对无界初值都足够小的统一正步长。

## 2　局部下降与守恒量的离散替代

下文用 $+$ 表示下一步。取 $Z=\sum_i\omega_i$。两类损失都满足
$$
\sigma(1-e^{-L/\sigma})\le R\le L,\qquad
\sigma\log(1+e^{-m})\le L\le Z e^{-m} . \tag{3}
$$
左侧两条下界由 $L/\sigma$ 的各权重至少为 1 及[定理 G §5.1](tame.md)得到，分组上界用 $x/(1+x)\le\log(1+x)$。另由 $w_i\le\omega_i e^{-m_i}$，有
$$
\bar m=\sum_i w_i m_i/R\le\log(Z/R) \tag{4}
$$
（对 $w_i/R$ 用 Jensen 不等式）。

设 $J_i=J(X_i)$。各 $m_i(W)$ 的 Hessian 是右乘 $J_i$，范数至多 $B$。$L$ 对分差的 Hessian 半正定且被 $\operatorname{diag}(w_i)$ 控制，分组时每块再减去 $w_g w_g^\top/\nu_g$，其中 $w_g$ 是该组的权重列向量。于是
$$
\|\nabla_W L\|_F\le B R\sqrt{2S},\qquad
\|\nabla_W^2 L\|_{\rm op}\le R(B+2S B^2).
$$
若当前 $\eta B^2(1+S)L\le1/5$，沿这一步的整条线段有 $\|\widetilde W\|\le (6/5)\|W\|$，每一个分差变化至多
$$
B\|W\|_F^2\,\eta B R(1+\eta B R/2)\le 11/25 .
$$
分组指数和变化至多乘 $e^{11/25}$，故沿段 $\widetilde R\le e^{11/25}R$。于是
$$
\eta\|\nabla^2 L(\widetilde W)\|_{\rm op}
\le \frac{2(6/5)^2 e^{11/25}}5<1 .
$$
写 $D=W_+-W=-\eta\nabla L$，可得
$$
L_+\le L-\frac{\eta}{2}\|\nabla L\|_F^2,\qquad
S_+=S+2\eta R\bar m+\|D\|_F^2/2 . \tag{5}
$$
与 $J_0=\operatorname{diag}(I_{d_1},-I_{d_2})$ 的反交换使 $\Delta$ 的一阶变化恰好消失，故
$$
\Delta_+-\Delta=D J_0D^\top,\qquad
\|\Delta_+-\Delta\|_{\rm op}\le\|D\|_F^2\le 2\eta(L-L_+). \tag{6}
$$
这是离散更新使用的累计漂移界。只要 (5) 持续成立，从某步开始往后加总有限次或无限次，漂移至多为该步 $2\eta L$。该步 $\lambda(W)>2\eta L$ 就保证同一侧的惯性界一直保留，且有严格正的统一下界。

## 3　让下降条件永久保持

### 3.1　有限时刻的判据

若 $L\le\sigma/16$，由 (3) 得 $R\ge(15/16)L,\ m\ge\log15>5/2$，于是 $R\bar m\ge2L$。用 $\langle -\nabla L,W\rangle=2R\bar m$ 得
$\|\nabla L\|_F^2\ge 2(R\bar m)^2/S$。在 (1) 的前两项下，由 (5) 以及 $S_+\ge S$，
$$
(1+S_+)L_+-(1+S)L
\le 2\eta R\bar m L-\frac{\eta}{2}(1+S-\eta L)\|\nabla L\|_F^2
\le0 .
$$
末式用 $\eta L\le1/5$。故 (1) 的前两项永久保持，再用 (6) 保留严格正的单侧惯性下界。

### 3.2　只依赖初值的步长

统一将起算点标为 0。取一份可行矩阵 $H$，$\langle X_i,H\rangle\ge1$。令
$$
\begin{gathered}
\lambda_0=\lambda(W_0)>0,\qquad
\beta=\frac{\sigma(1-e^{-L_0/\sigma})}{L_0},\qquad
C_0=\log\frac{Z}{\beta L_0},\qquad K=\frac{4\|H\|_F^2}{\lambda_0\beta},\\
\eta\le1,\qquad 4\eta L_0\le\lambda_0,\qquad
\eta B^2 L_0\big[1+S_0+L_0+2K(C_0+2)\big]\le 1/5 . \tag{7}
\end{gathered}
$$
由 $Z\ge\sigma>\beta L_0$ 知 $C_0>0$。

假设前 $j$ 步的下降界 (5) 已经成立。由 (6)，相应状态中至少一侧的列 Gram 阵有 $\lambda_0 I/2$ 的下界。于是
$$
\|\nabla L\|_F^2\ge\tfrac12\lambda_0\|RM\|_F^2
\ge \frac{\lambda_0 R^2}{2\|H\|_F^2}.
$$
再由 $R\ge\beta L$，令 $q_i=\log(L_0/L_i)$，有
$$
q_{i+1}-q_i\ge (L_i-L_{i+1})/L_i\ge\eta R_i/K \qquad(i<j).
$$
对 (5) 第二式求和，使用 (4)、$\log(Z/R_i)\le C_0+q_i$，得到
$$
S_j\le S_0+\eta L_0+2K(C_0+q_j)q_j . \tag{8}
$$
因 $L_j=L_0e^{-q_j}$，$q e^{-q}\le1,\ q^2 e^{-q}\le2$ 对 $q\ge0$ 成立。因此 (7) 保证 $\eta B^2 L_j(1+S_j)\le1/5$，即下一步也有 (5)。从 $j=0$ 开始归纳即可。

### 3.3　分离与参数尺度

两种起点都已保证 (5) 和同一侧的惯性下界 $c>0$，由此 $L_j-L_{j+1}\ge c'\eta L_j^2$，所以 $L_j\to0$，(3) 给出 $m_j\to\infty$。对有限时刻进入的情形，从该点重新计算 $\beta$，用 $c$ 代替 $\lambda_0/2$，同样由求和得到 (8) 的量级。结合 $|m_i|\le BS$（此处 $i$ 为行指标）和 (3)，
$$
S_j\to\infty,\qquad S_j=O(1+\log^2(1/L_j)),\qquad
m_j\ge c_1\sqrt{S_j},\qquad
R_j=O(e^{-c_1\sqrt{S_j}}) . \tag{9}
$$
最后两个界仅要求充分晚时成立。这里及定理中带步数下标 $j$ 的 $m_j$ 表示该步的最小分差。

## 4　把离散步嵌入连续时钟

设 $A(W)=WJ(M(W))$，$\delta_j=\eta R_j$。由 $\|W_{j+1}\|\le(1+B\delta_j)\|W_j\|$ 和 $S_j\to\infty$ 可知 $\sum\delta_j=\infty$。在 $s_j\le s\le s_{j+1}$ 令 $z=(s-s_j)/\delta_j$，定义三次插值
$$
W(s)=W_j+\delta_j z A(W_j)
+\delta_j z^2(z-1)\big[A(W_{j+1})-A(W_j)\big]. \tag{10}
$$
它在每个节点经过真实离散状态，左右导数同为 $A(W_j)$，所以是 $C^1$ 曲线。

在半径 $O(\delta_j\sqrt{S_j})$ 的节点邻域内有 $\|DA\|=O(1+S_j)$。具体地，$\|D_W m_i\|\le B\|W\|$，各 $\log w_i$ 的导数由它与组内概率加权项组成，故为 $O(\sqrt{S_j})$。再对归一化权重求导，得 $\|D_W M\|=O(\sqrt{S_j})$。由两端的 $\|A\|=O(\sqrt{S_j})$，整个插值段落在该邻域中。于是
$$
\|W'-A(W)\|_F=O(\delta_j(1+S_j)\sqrt{S_j}),\qquad
\|\Delta(s)-\Delta_j\|_{\rm op}+\|M(s)-M_j\|_F=O(\delta_j S_j).
$$
同样 $m(s)-m_j=O(\delta_j S_j)$，$S(s)/S_j\to1$。由 (9)，速度误差比 $\|W\|$ 的任何固定负幂都小，(6) 保证 $\Delta(s)$ 最终有界且单侧惯性有严格正下界。满足[插值定理](interpolation.md)全部条件。因此其全时间结论可取在离散节点上。任一连续时刻的 $M(s)$ 与左节点的差趋零，故其聚点集也与离散序列相同，给出 (2) 的最后一项以及[增长率定理](dual-rate.md)指定的对偶聚点。

## 5　直接更新

对直接训练的 $G$，Hessian 范数至多 $R\max_i\|X_i\|_F^2$。若令 $B_F=\max_i\|X_i\|_F$，则 $\eta L_0 B_F^2\le1/4$ 足以保证每一步下降。因为 $\|\nabla L\|_F\le B_F L$，在更新线段上分差至多变化 $1/4$，故线段上的 $\eta\|\nabla^2 L\|\le e^{1/4}/4<1$。有全局 Hessian 界时直接用该界。由 $\|\nabla L\|_F\ge R/\|G_F\|_F$ 和 (3) 得 $L_j\to0$。

再令 $f=-\log L$。在尾段上，线段 Hessian 为 $O(L_j)$，$R_j/L_j\to1$。于是
$$
f_{j+1}-f_j\ge \frac{L_j-L_{j+1}}{L_j}
\ge(1-o(1))\frac{\eta\|\nabla L_j\|_F^2}{L_j}
\ge(1-o(1))\frac{\|G_{j+1}-G_j\|_F}{\|G_F\|_F}.
$$
固定任意正容差后从充分晚的点求和，再让容差趋零。因 $f_j=m_j+O(1)$，有 $\limsup\|G_j/m_j\|_F\le\|G_F\|_F$。可行性和唯一性给出直接更新结论。


## 6　试点实际使用的四个步长

**$k=1$ 下，联合两个步长各自最终错 1,404 项，直接两个步长各自最终错 328 项。** 分母均为 $32\times2,048$。[试点固定步长代码](../checks-indep/pilot/q22_gd.py#L136)使用 256 项 logistic 的平均，$h=16$，步长按 $U,V$ 或 $G$ 计。$U,V$ 是原两侧投影除以 $16^{1/4}$ 后的因子。结论针对实数同步迭代，适用于[固定输入](../checks-indep/out/q101_inputs.npz)中 `pilot` 的 32 个中心和各自 Frobenius 半径 $10^{-9}$ 的球，直接更新允许任意初始点。这里没有把充分晚时的计数当成有限步结果，也不适用于 Adam。

| 更新 | 步长 | 证书检查成功的步数范围 | 式 (1) 中间项上界 | $\lambda/(\eta L)$ 下界 |
|---|---:|---:|---:|---:|
| 联合 | 1 | 2,000–2,500 | 0.169358 | 2.14091 |
| 联合 | 0.5 | 3,750–4,250 | 0.087070 | 4.03585 |
| 直接 | 2、1 | 全局 Hessian 界 | 无须此项 | 无须此项 |

**直接更新。** 令 $C$ 的第 $i$ 行是 $2X_i$ 的展平，$N=256$。由单项 logistic 的二阶导数至多为 $1/4$，Hessian 算子范数至多为 $\|C^\top C\|_F/(16N)\le0.355473$。两个步长都满足 §5 的条件。

**联合更新。** 令 $w_i=(1+e^{m_i})^{-1}$ 表示未除以 $N$ 的单项权重，$q_i=w_i(1-w_i),\ \bar w=\sum_i w_i/N,\ F=\sum_iw_i X_i/N$。此时 $B\le4$。从某个中心 $W$ 的半径 $r$ 球出发，写 $z=\|W\|_F,\ \delta=4(z+r/2)r$，则每个分差变化不超过 $\delta$。因 $|\partial_m\log w|,|\partial_m\log q|\le1$，两者都至多放大 $e^\delta$ 倍。一步映射的导数为
$$
\mathcal T'=I+\eta\,(\cdot)J(F)
-\frac{\eta}{N}\sum_i q_i\,(WJ_i)\otimes(WJ_i),
$$
其中 $A\otimes A$ 指 $H\mapsto\langle A,H\rangle A$。被减去的算子半正定。球内其迹有以下两个上界，先检查简单的一个，需要时再算第二个
$$
16\eta e^\delta(z+r)^2\bar w,\qquad
\frac{\eta e^\delta}N\sum_i q_i
\big(\|WJ_i\|^2+32(z+r/2)r\big).
$$
后一式用 $\|J_i\|_{\rm op}\le4$ 及平方范数差。每步均证得一个上界小于 2，全程最大使用值小于 1.999853。故单位阵减去此算子的范数至多为 1。再计入 $F$ 的球内变化，上一步半径乘以
$$
1+\eta\big(\|F\|_F+4\bar w(e^\delta-1)\big)
$$
再加中心计算的 Arb 舍入误差，就是新半径的上界。

每 250 步检查一次。$L$ 以 $e^\delta\sum_i e^{-m_i}/N$ 为上界，表中所有通过点均小于 $1/4096=\sigma/16$。在中心的 $\Delta$ 或 $-\Delta$ 上，用浮点特征向量给出候选列阵 $Q$，以区间证明 $Q^\top(\pm\Delta-\ell I)Q\succ0$，其中 $Q$ 有 8 列。于是 $\lambda$ 在整个球内至少为 $\ell-(2z+r)r$。通过点半径均小于 $1.381\times10^{-6}$。这给出式 (1) 的全部条件。

由 (2) 及[静态证书](certificates.md)，非零方向分差的符号已确定。种子 124 另有两项主阶平局，满秩方向和[插值对齐](interpolation.md) §2.2 给 $M_j\to\gamma Q_*$，这里 $Q_*$ 是最优解的极因子。统一的 $1/N$ 权重在比值中约去，[乘子比公式](gap.md) §5 逐步成立，两项实际分差都趋于 $\log(7.14219781215\ldots)>0$。故可按严格符号合计上述误选。

**复跑。** 在 `review/checks-indep` 下使用[同一 Arb 环境](gap.md)运行[脚本](../checks-indep/q101_gd.py)，得到[64 条证书](../checks-indep/out/q101_gd.csv)。

```sh
python -IB q101_gd.py --jobs 2 > out/q101_gd.csv
```
