# Q101　随机样本中正向和反向的次主阶能否相等

[定理 R](face.md)把命题 C 推广到恢复最优线段的样本。这里把它代入原来的 32 份 $k=16$ 训练集。虽然没有人为设置单向偏好，抽样本身会使可见残差 $Y_*$ 非零。直接流和联合流有相同的可见残差极限。差别在于**联合流通常还多一项 $1/\alpha$ 修正，且两个方向的系数可以不同号**。对照坐标固定为命题 C 的 $(1,5)$ 和 $(5,1)$，从 1 开始编号。

## 1　把动静两部分分开

沿用[定理 R §3](face.md)的符号。$Y=\Pi_W G$，$\phi$ 是硬行指数和的对数，$M(Y)$ 是相应概率下的行均值。写 $C_*=\nabla^2_W\phi(Y_*)$，则 $\mathcal H=4C_*$。本页 $X_i=s(s\odot m)^\top/2$，用等权原样本，重复行按重数计算。两组记作 $A,B$，$T=\operatorname{diag}(I_4,-I_4)$。

令 $S=\operatorname{sym}Y_*$。将 $S$ 依照坐标分成 $AA$ 块、$BB$ 块、两个跨组块，其余补零，分别记为 $S_A,S_B,S_C$。各块都在 $W$ 中。定义
$$
D_j=(4C_*)^{-1}S_j/2\quad(j=A,B,C),\qquad
D(b)=\frac{D_A}{1+b}+\frac{D_B}{1-b}+D_C . \tag{1}
$$
因为 $P_{I+bT}$ 在三种位置分别乘 $2(1+b),2(1-b),2$，定理 R 给出
$$
Y_{\rm joint}=Y_*+\frac{D(b_\infty)}{\alpha}+O(\alpha^{-2}),\qquad
Y_{\rm direct}=Y_*+O(e^{-\nu\alpha}) .
$$
比较均在相同进度 $\alpha$ 上进行。$Y_*$ 和 $D_j$ 只依赖样本。初值在 (1) 的影响只通过最终所选的 $b_\infty$ 进入。即便 $S$ 对称，$C_*^{-1}$ 也可能把它送到非对称矩阵。命题 C 完整硬层的跨组对称方向是 $\mathcal H$ 的特征方向，因此保留了正反系数相等这一额外性质。

### 1.1　样本残差的静态证书

使用[内半径核验](inradius.md)的 $64\times62$ 基 $V$。记 $h_i=V^\top X_i$，用矩阵与行优先展平向量的自然对应。在一组浮点候选 $y$ 处，以球算术计算 $Y_c=Vy$、$w_i\propto e^{-h_i^\top y}$（总和为 1）、$g=\sum_i w_i h_i$、$J=\sum_i w_i h_i h_i^\top$。以 $\varepsilon=2^{-39}$ 为半径，对所有样本验证
$$
\|g\|_2<\varepsilon/100,\qquad
0.0121 V^\top V\prec J-gg^\top\prec0.1699 V^\top V,\qquad
\|Y_c\|_F+\varepsilon<4.4 .
$$
因为 $V$ 的最小奇异值为 1，第一式上界也控制 $\|\nabla_W\phi(Y_c)\|$。半径为 $r$ 的点相对中心的概率密度比在 $[e^{-4r},e^{4r}]$ 内，因为硬行的 Frobenius 范数为 2。任一线性形式的方差是关于中心常数的最小均方误差，故两个 Hessian 在正定序下也满足这个比较。于是 $\varepsilon$ 球面上梯度与向外方向的内积严格为正，极小点在球内。特别地，
$$
\|Y_c-Y_*\|_F\le\varepsilon,\quad
0.012 I_W\prec C_*\prec0.17 I_W,\quad \|Y_*\|_F<4.4 . \tag{2}
$$
上界使用了候选点检验中保留的 $0.0001$ 余量。

令 $C_c$ 为 $Y_c$ 处投影硬行的非中心二阶矩，$V^\top C_c V=J$。真根上的一阶矩为零。用同一概率密度比，$\|C_c-C_*\|_{\rm op}\le0.18(e^{4\varepsilon}-1)\le\varepsilon$。故用 $Y_c$ 和 $J$ 求 (1) 的候选 $\widehat D_j$，各有 $\|\widehat D_j\|_F\le4.4/(8\cdot0.012)<46$。解线性方程的扰动满足
$$
\|D_j-\widehat D_j\|_F
\le\frac{\varepsilon/2+4\varepsilon\cdot46}{4\cdot0.012}<2^{-27}.
$$
[程序](../checks-indep/q101_bias.py)将此半径另加到球算术的求解区间，再逐坐标向外取整。见[逐份残差与系数](../checks-indep/out/q101_bias.csv)。

## 2　从一次读数确定最终选择

[定理 F](face.md)已排除端点。为了用 (1) 判断实际轨迹的符号，还要缩小 $b_\infty$ 所在的区间。下文给出一个只需一次有限读数的判据，含所有后续时间的误差。

**引理。** 在本页样本与 (2) 下，设 $\Delta=UU^\top-VV^\top$ 的 Frobenius 范数不超过 1。在某个时刻有
$$
\alpha_0\ge2900,\quad |b_0|\le0.17,\quad
r_0=\|Y_0-Y_*\|_F\le0.05 .
$$
则进度此后严格递增至无穷，联合流选中的 $b_\infty$ 满足
$$
\boxed{\qquad |b_\infty-b_0|<7\cdot10^{-6}.\qquad} \tag{3}
$$

### 2.1　在候选邻域内写出余项常数

暂设 $\alpha\ge2900, |b|\le0.2, r=\|Y-Y_*\|_F\le0.4$。写 $B=I+bT$，$A=U^\top U$，$K=V^\top V$，$D=M(Y)-I/8=-\nabla_W\phi(Y)$。同 §1.1 的密度比较给
$$
\|D\|_F\le 0.17e^{1.6}r\le0.85r,\qquad
\langle Y-Y_*,D\rangle
\le-0.012(1-e^{-1.6})r^2/1.6\le-0.0059 r^2 .
$$
后式沿线段积分。令 $F$ 为总 logistic 损失在 $G$ 上的负梯度，$Z=e^{-\alpha+\phi(Y)}$。硬行分差至少 $\alpha-9.6$，其他行的分差至少 $1.4\alpha-19.2$，因为两组都至少翻一位，第三位的附加分差至少 $0.4\alpha$，且每行范数至多 4。以一条硬行下界 $Z\ge e^{-\alpha-9.6}$，总行数为 4096。由 $0\le e^{-x}-1/(1+e^x)\le e^{-2x}$，得到 $\|F/Z-M(Y)\|_F\le\alpha^{-6}$。

定理 R 中 $A^2=GG^\top+U^\top\Delta U$ 和 $K^2=G^\top G-V^\top\Delta V$ 给
$$
0.79\alpha I\preceq A,K\preceq1.21\alpha I,\qquad
\|A-\alpha B\|_F,\ \|K-\alpha B\|_F\le8.1 .
$$
事实上 $\|A\|_{\rm op}\le\|G\|_{\rm op}+1$，$\lambda_{\min}(A)^2\ge(0.8\alpha-4.8)^2-1.21\alpha$。解 $A(A-\alpha B)+(A-\alpha B)\alpha B=A^2-\alpha^2 B^2$，上界为 $(2.4\alpha\cdot4.8+4.8^2+1.21\alpha)/(1.59\alpha)<8.1$。$K$ 同理。再由 $(U-V)G^\top=\Delta U+U(G^\top-A)$ 得 $\|U-V\|_F\le20/\sqrt{\alpha}$。

记 $J_G=\dot G/(\alpha Z)$。利用 $A+K=G+G^\top+(U-V)^\top(U-V)$ 展开，
$$
J_G=P_B M(Y)+\frac{\operatorname{sym}Y}{4\alpha}+\mathcal R,
\qquad
\|\mathcal R\|_F\le \frac{16.2}{\alpha}\|D\|_F+\frac{51}{\alpha^2} . \tag{4}
$$
特别地 $\operatorname{tr}J_G=2+\operatorname{tr}\mathcal R\in[1.99,2.01]$，故进度可以作时钟。以下撇号均对 $\alpha$ 求导，
$$
Y'=\frac{8}{\operatorname{tr}J_G}
       \left(P_B D+\frac{\operatorname{sym}Y}{4\alpha}+\Pi_W\mathcal R\right),
\qquad
|b'|=\frac{|\langle T-bI,\mathcal R\rangle|}{\alpha\operatorname{tr}J_G}
\le\frac{1.5}{\alpha}\|\mathcal R\|_F . \tag{5}
$$
所有涉及 $D$ 和 $\operatorname{sym}Y$ 的主项在 $b'$ 中都恰好抵消。

### 2.2　控制邻域及无穷积分

令 $V_0=\langle Y-Y_*,P_B^{-1}(Y-Y_*)\rangle/2$。有 $r^2/4.8\le V_0\le r^2/3.2$。在 $V_0=0.032$ 处 $0.32\le r<0.4$，由 (4)–(5) 及 $\|(P_B^{-1})'\|_{\rm op}\le2|b'|/1.6^2$，
$$
V_0'\le
\frac8{\operatorname{tr}J_G}
\left[-0.0059r^2+\frac{r}{1.6}
  \left(\frac{1.2+16.2\cdot0.85r}{\alpha}+\frac{51}{\alpha^2}\right)\right]
+\frac{r^2}{1.6^2}|b'|<0 .
$$
故在其余条件成立的区间内，$r$ 不会先达到 0.4。

又由 (5)，在相同区间
$$
\phi'\le\frac8{\operatorname{tr}J_G}
\left[-(1.6-16.2/\alpha)\|D\|_F^2
+(1.2+51/\alpha)\|D\|_F/\alpha\right]
\le-3\|D\|_F^2+\frac{2}{\alpha^2}.
$$
末步用 $xy\le0.8x^2+y^2/3.2$。初始势差至多 $0.17e^{0.2}r_0^2/2<0.00026$。对任意区间终点 $a$，
$$
\int_{\alpha_0}^a\|D\|_F^2\,d\alpha
\le(0.00026+2/2900)/3<0.00032 .
$$
把它代入 (4)–(5) 并用 Cauchy 不等式，
$$
\int_{\alpha_0}^a|b'|\,d\alpha
\le1.5\left(16.2\sqrt{\frac{0.00032}{3\alpha_0^3}}
                     +\frac{51}{2\alpha_0^2}\right)<7\cdot10^{-6}.
$$
因此 $|b|$ 也不能先达到 0.2。两项合起来延拓到全程。若 $\alpha$ 有界，$Z$ 和 $\dot\alpha=\alpha Z\operatorname{tr}J_G/8$ 都有正下界，矛盾。故 $\alpha\to\infty$，(3) 成立。$Y$ 有界，于是定理 R 的主阶假设亦可独立得到。

## 3　将区间代入原训练集

[有限轨迹验证](validation.md)的 128 条 $k=16$ 轨迹都满足 §2 的入口条件。由初值及守恒量得 $\|\Delta\|_F\le1$，四种初值中最小的进度下界为 2983，$r_0<0.032$，$|b_0|<0.161$。把每个 $b_0$ 的区间两端各放宽 $7\cdot10^{-6}$ 得到 $b_\infty$ 的区间。在 (1) 中，对每个分式以分子和 $b$ 区间端点的四种组合取极值，再对区间求和。所有运算用有理数，写出时向外舍入至小数点后 12 位。

**结果。** 每种初值各 32 份，$D_{15}$ 严格为正的有 20 份，$D_{51}$ 严格为正的有 18 份，二者异号的有 12 份。所有 128 条轨迹都满足
$$
|D_{15}|>0.039,\quad |D_{51}|>0.011,\quad |D_{15}-D_{51}|>0.024 .
$$
这比较的是联合流减直接流的 $1/\alpha$ 系数。共同极限 $Y_*$ 中，两项异号的是 32 份中的 19 份。每份训练集分别比较原始初值和白化初值，两者的 $b_\infty$ 区间都不交，$D_{15}$ 区间和 $D_{51}$ 区间也各自不交。因而在同一个样本上，初值确实能改变两个系数。

例如原始初值种子 100 有 $(Y_{*,15},Y_{*,51})\approx(0.609586,-0.210403)$，且
$$
\begin{split}
0.01955659&<b_\infty<0.01957570,\\
1.396185&<D_{15}<1.396196,\\
-0.586640&<D_{51}<-0.586626 .
\end{split}
$$

**不依赖初值的检验。** 对某一坐标或两坐标之差，将 (1) 乘上 $1-b^2>0$，得到
$$
D_A(1-b)+D_B(1+b)+D_C(1-b^2).
$$
取三个系数的下端点或上端点，再在区间端点及内部顶点求二次式的极值。即使容许全部 $-1<b<1$，也有至少 16 份保证两项不同，至少 7 份保证两项异号。后者的种子为 101、102、111、113、118、127、130。例如种子 102，三项贡献在 15 位置都负、51 位置都正，仅用跨组项即得 $D_{15}<-0.172$、$D_{51}>0.169$。区间法未能分离的其余情形不作反向断言。

复核时在 `review/checks-indep` 中，按[验证说明](validation.md)生成四个 `q101_face_*.csv`，执行 `python -IB q101_bias.py > out/q101_bias.csv` 和 `python -IB q101_transfer.py > out/q101_transfer.txt`。[程序](../checks-indep/q101_transfer.py)也核对 §2 的数值不等式。见[逐条区间](../checks-indep/out/q101_transfer.csv)与[汇总](../checks-indep/out/q101_transfer.txt)。
