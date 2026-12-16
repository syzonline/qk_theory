# Q101　不等宽分组的正反向系数与初值效应

**在 X3 的硬行倾斜下，若倾斜从较小的 $A$ 组指向较大的 $B$ 组，反向系数的符号由 $p^2-q$ 决定。** 这里 $p=|A|<q=|B|$，倾斜强度 $\lambda>0$。在[两尺度定理](unequal.md)覆盖的轨道上，若 $i\in A,j\in B$ 是该有向匹配，$a$ 是 $A$ 组平均对角元，则
$$
\boxed{\quad
a\binom{G_{ij}-\lambda}{G_{ji}}
\longrightarrow
\frac{2\lambda}{pq-1}\binom{q^2-p}{p^2-q} .
\quad} \tag{1}
$$
两个首项都不依赖初值。有限进度时，因子不平衡可以产生慢得多的收敛，见 §2。$(p,q)=(2,4)$ 的反向首项恰好为零，标量初始 Gram 阵下真正的首个非零项为正。若 $q>p^2$，反向项最终与正向匹配异号。

## 1　假设和进度换算

沿用[两尺度定理](unequal.md)的梯度时钟 $s$，令 $P_A,P_B$ 为对应坐标投影，$d=p+q$。本页撇号均对 $s$ 求导。用
$$
a=\operatorname{tr}(G_{AA})/p,\quad b=\operatorname{tr}(G_{BB})/q,\quad
D=aP_A+bP_B,\quad
\mathcal W=\{P_A,P_B\}^\perp,\quad Y=G-D,
$$
$$
L=U^\top U,\quad K=V^\top V,\quad G=U^\top V,\qquad
U'=VM^\top,\quad V'=UM,\quad G'=LM+MK .
$$
守恒量是 $\Delta=UU^\top-VV^\top$。设所有硬行的权重正比于 $\exp\langle Z,X\rangle$，其中 $X=\sigma(\sigma\odot m)^\top/2$，硬行每组恰翻一位。记 $Y_*=\Pi_{\mathcal W}Z$、$E=Y-Y_*$，$c_A=1/(2p), c_B=1/(2q)$。使用的轨道假设为
$$
\begin{gathered}
a\sim A_0 e^{s/p},\qquad b\sim B_0 e^{s/q},\qquad
A_0,B_0>0,\quad E=O(1/b),\\
M=M_h(E)+O(e^{-\kappa b}),\quad
M_h(E)=\frac{\mathbb E_h[X e^{-\langle E,X\rangle}]}
{\mathbb E_h[e^{-\langle E,X\rangle}]},\qquad \kappa>0 .
\end{gathered} \tag{2}
$$
这里 $\mathbb E_h$ 是全部硬行的均匀平均。因为每条硬行在两组的迹都为 $1/2$，$Z-Y_*$ 对权重的影响恰好约掉，$M_h(0)=M_*=c_AP_A+c_BP_B$。下文所有矩阵误差均按固定 $p,q$ 取 Frobenius 范数。

[X3 的 hardtilt](../checks-indep/indep_flows.py) 在硬行上的相对权重是 $1+\gamma\sigma_i\sigma_j\mathbf1_{\{m_j=1\}}$。等价地
$$
Z=\lambda E_{ij}+\log(1-\gamma^2)E_{jj},\qquad
\lambda=2\operatorname{artanh}\gamma,\quad |\gamma|<1.
$$
故 $Y_{*,AB}$ 仅 $ij$ 位置为 $\lambda$，$Y_{*,BA}=0$，
$Y_{*,BB}=\log(1-\gamma^2)(E_{jj}-I_q/q)$，这里 $E_{jj}$ 表示相应组内的矩阵单位。记
$$
\delta=(Y_*)_{jj}=(1-1/q)\log(1-\gamma^2).
$$

**换算到原始输出。** X3 用 $\alpha=\operatorname{tr}G/d$ 和 $\beta=\operatorname{tr}((P_A-P_B)G)/\operatorname{tr}G$。因而
$$
a=\frac{d}{2p}\alpha(1+\beta),\qquad b=\frac{d}{2q}\alpha(1-\beta),\qquad
\frac{\alpha}{a}=\frac pd+\frac qd\frac ba .
$$
原脚本输出的 $\alpha(1\pm\beta)$ 在不等宽时需按上式换算。使用 $\alpha$ 读出 (1) 时，极限系数要乘 $p/d$。

## 2　不平衡进入哪一阶

置
$$
\rho=\sqrt{b/a},\qquad \omega=\rho^2+1/b,\qquad
H=\frac1{4pq}\begin{pmatrix}p&1\\1&q\end{pmatrix},
\qquad
w=\frac{2(q-p)}{pq-1}\binom{-q-1}{p+1}.
$$
存在正交列标架 $R=[R_A\ R_B]$ 满足
$$
U_A/\sqrt a,\ V_A/\sqrt a\to R_A,\qquad
U_B/\sqrt b,\ V_B/\sqrt b\to R_B .
$$
令 $D_\Delta=R_A^\top\Delta R_B$。写 $z_0=(z_f,z_r)^\top$ 表示 (1) 右端。对 X3 有
$$
\boxed{\begin{aligned}
a\binom{G_{ij}-\lambda}{G_{ji}}
={}&z_0+\rho\, w(D_\Delta)_{ij}
+\rho^2(w\lambda-z_0)\\
&+\frac{\delta}{b}H^{-1}\binom{c_A\lambda}{-z_r/(4p)}
+o(\omega).
\end{aligned}} \tag{3}
$$
跨组矩阵的下标 $ij$ 均用原始组内位置。若要换成 $\alpha$ 读数，须将右端整体乘 $(p+q\rho^2)/d$。特别是 $\rho^2$ 阶也含来自进度换算的贡献。

- 若 $q<3p$，则 $1/b=o(\rho)$，首个可能随不平衡而变的修正按 $\rho\asymp a^{-(1-p/q)/2}$ 衰减。$(3,5)$ 时指数只有 $1/5$。§5 说明在一类开邻域内该系数确实能改变符号。
- 若 $q=3p$，则 $\rho$ 与 $1/b$ 同阶。若 $q>3p$，则 $\rho=o(1/b)$，式 (3) 的余量不足以单独识别 $\rho$ 项。
- 对标量初始 Gram 阵，即 $L_0,K_0,G_0$ 各自为标量阵，$D_\Delta=0$。于是在 $q=p^2$、$\lambda\ne0$ 时，
  $$
  aG_{ji}=\frac{2\lambda}{pq-1}
  \left[(q-p)(p+1)\frac ba-\frac{q\delta}{b}\right]+o(\omega). \tag{4}
  $$
  方括号内两项均正。因此 $(2,4)$ 时标量起点的 $G_{ji}$ 与 $a^{-3/2}$ 同阶，符号与 $\lambda$ 相同。一般起点可有更大的 $\rho/a$ 阶项，方向由 $(D_\Delta)_{ij}$ 决定。

## 3　不同区块的收敛速度

以下先允许任意固定硬行倾斜矩阵 $Z$。对任意矩阵 $X$ 记
$$
\mathcal C X=\binom{X_{AB}}{X_{BA}^\top}.
$$
两行都是 $p\times q$ 矩阵，$H$ 等二阶矩阵按每一对坐标作用。组内的迹零偏差记为 $E_A=E_{AA}$、$E_B=E_{BB}$。下文将用到简单比较事实，若
$$
z'=h(s)\big[-(H_0+o(1))z+f_0+o(1)\big],
\qquad H_0=H_0^\top\succ0,\quad h>0,\quad\int^\infty h\,ds=\infty ,
$$
则 $z\to H_0^{-1}f_0$。减去目标点，在时间 $\int h\,ds$ 下，差的范数的上右导数至多为 $-c\|z-H_0^{-1}f_0\|+o(1)$，积分即可。只知强迫项有界时，同样给出 $z=O(1)$。

### 3.1　两个 Gram 阵及跨组曲率

由 $L^2=GG^\top+U^\top\Delta U$，令 $L_*=(GG^\top)^{1/2}$。若 $(L-L_*)v=\xi v$，则
$$
\xi\,v^\top(L+L_*)v=v^\top U^\top\Delta Uv .
$$
因此 $|\xi|\le\|\Delta\|_{\rm op}$，分母为零时两个正半定阵都消掉 $v$。对 $K$ 用 $K^2=G^\top G-V^\top\Delta V$ 同理。由[谱绝对值的 Frobenius 界](endpoint.md)及 $Y=O(1)$，
$$
L=D+O(1),\qquad K=D+O(1). \tag{5}
$$
两组迹和 (2) 给 $a'=a/p+O(1)$、$b'=b/q+O(1)$，故 $a,b,\rho,\omega$ 的对数导数有界。

对 $M_h$ 在零点求导得到负协方差。硬行中 $X_{ij}=\sigma_i\sigma_j\mathbf1_{\{m_j=1\}}/2$，$X_{ji}=\sigma_i\sigma_j\mathbf1_{\{m_i=1\}}/2$，所以这对坐标协方差恰为 $H$。不同跨组对正交，跨组与组内也正交。特别地 $H\succ0$。当 $\mathcal C E=0$ 时，整组查询符号反转使 $\mathcal C M_h(E)=0$，组内块关于 $\mathcal C E$ 为偶函数。平滑性故给出
$$
\mathcal C M=-(H+O(\|E\|_F))\,\mathcal C E+O(e^{-\kappa b}).
$$
这里 $O(\|E\|_F)$ 可为耦合不同坐标对的线性算子。由 (5) 得
$(\mathcal C E)'=(a+b)\mathcal C M+O(1)$。对 $z=a\mathcal C E$ 用比较事实，$a'/a=O(1)$ 而 $a e^{-\kappa b}$ 比任意 $1/a$ 的幂都小，于是
$$
\mathcal C E=O(1/a),\qquad\mathcal C M=O(1/a). \tag{6}
$$
整组反转这一步很关键。仅用 $O(\|E\|^2)$ 作跨组余项时，若 $a/b^2\to\infty$，不能由此推出 (6)。

### 3.2　组内修正与极限标架

当 $\mathcal C E=0$ 时，硬行权重分解成独立的两组因子。于是 $M_{h,AA}$ 仅依赖 $E_A$，$M_{h,BB}$ 仅依赖 $E_B$。每组恰选一位，在该组的迹零矩阵空间上，均匀单组协方差分别为 $I/(4p)$ 和 $I/(4q)$。这是因为不同列不可能同时被选中，给定选中列后各行的相对符号与常数正交。用跨组偶性及 (6)，得到
$$
M_{AA}=c_A I-\frac{E_A}{4p}+O(\|E_A\|^2+a^{-2}),\qquad
M_{BB}=c_B I-\frac{E_B}{4q}+O(\|E_B\|^2+a^{-2}). \tag{7}
$$
把 $G'$ 的 $AA$ 块投影到组内迹零空间，有
$E_A'=-aE_A/(2p)+O(a\|E_A\|^2+1)$。由 $E_A=o(1)$，对 $aE_A$ 用比较事实可得 $E_A=O(1/a)$。

令 $J=U-V$。由 (5)–(7) 和 $E_B=O(1/b)$，
$$
J'=-J M_*+V(M-M_*)^\top-U(M-M_*)=-J M_*+O(b^{-1/2}).
$$
两组列范数分别为 $O(\sqrt a),O(\sqrt b)$，跨组误差为 $O(1/a)$，这保证最后一个界。因 $M_*\succ0$，可知 $J=o(1)$。又 $L+K-G-G^\top=J^\top J$。故对 $B$ 组投影并用 (7) 有
$$
E_B'=-\frac b{2q}E_B+\frac1q T_B+o(1),\qquad
T_B=\operatorname{sym}(Y_{*,BB}).
$$
对 $bE_B$ 用比较事实，得到
$$
bE_B\to 2T_B,\qquad M_{BB}=c_B I-c_B T_B/b+o(1/b). \tag{8}
$$

最后，$U_A/\sqrt a$ 的导数为
$c_A(V_A-U_A)/\sqrt a+O(1/a)$，$U_B/\sqrt b$ 的导数为
$c_B(V_B-U_B)/\sqrt b+O(1/b)$。$V$ 两组同理。各组导数分别为 $o(a^{-1/2}),o(b^{-1/2})$，由 (2) 积分，归一化列趋于同一对标架，误差分别为 $o(a^{-1/2}),o(b^{-1/2})$。由 (5) 的各块可知 $R^\top R=I$。

## 4　跨组方程及其系数

### 4.1　任意固定硬行倾斜的首项

写 $X_0=Y_{*,AB},\ X_1=Y_{*,BA}^\top$。用 (5) 展开两个 Gram 阵的平方恒等式，跨组块满足
$$
\begin{aligned}
(a+b)L_{AB}&=a X_1+b X_0+U_A^\top\Delta U_B+O(1),\\
(a+b)K_{AB}&=a X_0+b X_1-V_A^\top\Delta V_B+O(1).
\end{aligned}
$$
此处 (6) 保证用极限跨组块代替当前跨组块只付出 $O(1)$。由 §3.2，两处守恒量的矩阵元均为 $\sqrt{ab}(D_\Delta+o(b^{-1/2}))$。除以 $a+b$ 后相应余项是 $o(1/\sqrt a)=o(\omega)$，因为 $\omega=b/a+1/b\ge 2/\sqrt a$。故
$$
\begin{aligned}
L_{AB}&=X_1+\rho D_\Delta+\rho^2(X_0-X_1)+o(\omega),\\
K_{AB}&=X_0-\rho D_\Delta-\rho^2(X_0-X_1)+o(\omega).
\end{aligned} \tag{9}
$$
特别地，任意固定 $\Delta$ 都不改变这两个块的极限。尽管 $U_A,V_A$ 比 $U_B,V_B$ 的尺度大，分母 $a+b$ 仍比 $\sqrt{ab}$ 高一阶。

对 $z=a\mathcal C E$，由 $G'=LM+MK$、(5)–(6) 和 $z=O(1)$，
$$
\frac{z'}a=(a+b)\mathcal C M+
\binom{L_{AB}M_{BB}+M_{AA}K_{AB}}
      {M_{AA}^\top L_{AB}+K_{AB}M_{BB}^\top}+O(1/a). \tag{10}
$$
在首阶，右端为 $-Hz+\binom{c_A X_0+c_B X_1}{c_B X_0+c_A X_1}+o(1)$。由比较事实和 $H^{-1}$ 的显式公式，
$$
\boxed{\quad
\lim a\,\mathcal C E
=\frac{2}{pq-1}
\begin{pmatrix}q^2-p&pq-q\\ p^2-q&pq-p\end{pmatrix}
\binom{X_0}{X_1}.
\quad} \tag{11}
$$
这也给出相反方向的倾斜，或同时有多条跨组匹配时的首项。若只有 $B\to A$ 方向的正倾斜，$p>1$ 时诱发的 $A\to B$ 系数严格为正。只放入 $X_0=\lambda E_{ij}$，就得到 (1)。

### 4.2　X3 的低一阶项

现在取 X3 的 $Z$。写 $z$ 只表示第 $ij$ 对。只看组内误差时，将 $E_A$ 换成零、将 $E_B$ 换成 $2T_B/b$，对跨组响应矩阵的影响为 $o(1/b)$，由 (7)–(8) 和光滑性可知。此时权重只依赖被选中的 $B$ 位，符号仍均匀。$A$ 位 $i$ 被选中的概率为 $1/p$，$B$ 位 $j$ 被选中的概率为
$(1-\delta/b)/q+O(1/b^2)$，两事件独立。相应跨组协方差按 §3.1 计算。由 (6)，其余跨组对的系数误差乘 $a\mathcal C E$ 为 $o(1/b)$，二阶及更高次的跨组余项乘 $a$ 为 $O(1/a)$。于是
$$
(a+b)\binom{M_{ij}}{M_{ji}}
=-(1+\rho^2)\big(H-(\delta/b)H_1\big)z+o(\omega),\qquad
H_1=\frac1{4pq}\begin{pmatrix}p&1\\1&0\end{pmatrix}.
$$
将 (7)–(9) 代入 (10)，得
$$
\frac{z'}a=
-(1+\rho^2)\big(H-(\delta/b)H_1\big)z
+\lambda\binom{c_A}{c_B}
+\left[\rho (D_\Delta)_{ij}+\rho^2\lambda\right]\binom{c_B-c_A}{c_A-c_B}
-\frac{\delta}b\binom{0}{c_B\lambda}+o(\omega). \tag{12}
$$
由 $Hz_0=\lambda(c_A,c_B)^\top$，
$$
H_1 z_0-\binom{0}{c_B\lambda}
=\binom{c_A\lambda}{-z_r/(4p)},\qquad
H^{-1}\binom{c_B-c_A}{c_A-c_B}=w .
$$
故把 (3) 的显式部分 $z_{\rm app}$ 代入 (12)，右侧是 $o(\omega)$。又 $z_{\rm app}'/a=O((\rho+1/b)/a)=o(\omega)$，$\omega'/\omega=O(1)$。对 $(z-z_{\rm app})/\omega$ 使用 §3 的比较事实便得 (3)。在 $q=p^2$ 时 $z_r=0$，取第二个坐标就得到 (4) 中的两项。

## 5　什么时候不平衡项消失或改变符号

**标量初始 Gram 阵。** 设 $L_0=uI,\ K_0=vI,\ G_0=gI$。写 $W=[U\ V]$、$C=W^\top W$、$J_0=\operatorname{diag}(I,-I)$、$\theta=(u-v)/2$。由[Gram 演化方程](zero.md)，$W=W_0\Phi,\ \Phi^\top J_0\Phi=\Phi J_0\Phi^\top=J_0$。故
$$
(C-\theta J_0)J_0(C-\theta J_0)
=\left[(u+v)^2/4-g^2\right]J_0 .
$$
左上块给 $L^2-GG^\top=2\theta L+\text{标量阵}$。这也是 $U^\top\Delta U$，其跨组块由 (5) 有界。除以 $\sqrt{ab}$ 取极限，得到 $D_\Delta=0$。

**可变性。** 对 X3 的规范初值 $W_0=I_{2d}$，假设 (2) 在一个初值邻域上一致成立，特别地 $a e^{-s/p},b e^{-s/q}$ 在共同的晚时段均有一致正下界和有限上界。这一入口的依据见[配对初值](unequal-entry.md)和[邻域稳定性](unequal.md)。缩小到紧邻域，§3 的估计可一致使用，归一化列的导数有共同的可积上界 $C e^{-s/(2q)}$。有限时间连续依赖与一致尾界给出 $R$ 关于初值连续。

取 $C_0=I_{2d}+\epsilon\operatorname{diag}(H_0,0)$，其中 $H_0$ 是任意固定对称 $d\times d$ 矩阵，$|\epsilon|$ 足够小。以 $W_0=C_0^{1/2}$ 实现，初始打分仍为零。置 $\bar R=W_0^{-1}R$。由 $\Phi^\top J_0\Phi=J_0$，把 $\Phi$ 的前 $d$ 列按各组分别除以 $\sqrt a,\sqrt b$ 再取极限，得 $\bar R^\top J_0\bar R=0$。因此
$$
R^\top\Delta R
=\bar R^\top(C_0 J_0 C_0-J_0)\bar R
=2\epsilon\,\bar R_1(0)^\top H_0\bar R_1(0)+o(\epsilon),
$$
其中 $\bar R_1(0)$ 是 $\epsilon=0$ 对应极限标架的前 $d$ 行。此处只用连续性，未对无限时间极限求导。由 $R^\top R=I$ 及零二次型，$\bar R_1(0)$ 是 $1/\sqrt2$ 倍的正交阵。于是右端的一阶系数可为任意对称矩阵，特别是 $(D_\Delta)_{ij}$ 可正可负。

当 $(p,q)=(2,4)$ 且 $\lambda>0$，这个变化在 (3) 中支配 (4) 的两项。于是同一训练分布、同一零初始打分，只改动任意小的初始 Gram 偏差，就能让反向矩阵元的首个非零项异号。对 $(3,5)$，这种变化只影响趋近速度，反向首系数仍由 (1) 固定。
