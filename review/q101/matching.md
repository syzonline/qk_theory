# Q101(c) 与 Q1　从一条匹配到多条匹配

**不共用属性的多条匹配可以同时得到命题 C 的精确系数。** 两组各 $p$ 位时，一条强度为 $\lambda$ 的单向匹配在两个方向上的 $1/\alpha$ 系数都是 $p\lambda/(p+1)$。对下文保留低阶统计量的分布，这个结论允许每条匹配取任意有限实数强度。若多条匹配共用属性，即使所有目标都从 A 指向 B、训练使用完整总体且低阶统计量照旧，也能让同一对坐标的两个修正异号。§4 给出八位例子。

本页沿用[定理 F、R](face.md)的成对 logistic 流。组宽 $p\ge2$，$d=2p$，$T=\operatorname{diag}(I_p,-I_p)$，$W=\{I,T\}^\perp$。比较矩阵 $X=s(s\odot m)^\top/2$，$s$ 遍历所有符号查询，掩码在两组均非空。所有每组翻一位的硬行都有正权重，其他行允许缺失。初值取原报告的
$$
G_0=a_0I,\qquad U_0^\top U_0=V_0^\top V_0=r_0 I,\qquad
r_0\ge |a_0|,\qquad r_0+a_0>0 . \tag{1}
$$
下文联合流结论都允许每个此类初值的可实现邻域。直接流允许任意有限初值。

## 1　怎样保证真的选中内部方向

**配对定理。** 将 $d$ 个坐标分为 $p$ 对。若同时翻转任一对中的两个查询符号都保持各掩码的权重不变，则从 (1) 出发，
$$
\alpha=\operatorname{tr}G/d\to\infty,\qquad
G/\alpha\to B=I+b_\infty T,\qquad |b_\infty|<1 . \tag{2}
$$
对任何符合条件的固定权重与 (1)，结论在初值以及**同一支持上的正权重**的某个开邻域中仍成立。在这个邻域内不要求配对对称性。对给定支持，权重只影响时间单位和轨道，不改变可行的最大间隔约束。

### 1.1　硬行凸包

先独立以均匀分布取两组位置 $i,j$ 和全部符号。硬行 $X$ 的均值为 $I/d$。定义 $H_0=p\,\mathbb E_{\rm hard} X\otimes X$ 限于 $W$，其中 $(X\otimes X)Z=\langle X,Z\rangle X$。组内对角和各为零的对角方向的特征值为 $1/4$。组内各个非对角矩阵单位也是特征值 $1/4$ 的特征向量。对任意跨组坐标 $u,v$，在基 $E_{uv},E_{vu}$ 上，
$$
H_0\big|_{uv,vu}=\frac14
\begin{pmatrix}1&1/p\\1/p&1\end{pmatrix} . \tag{3}
$$
事实上不同无序对的符号积正交，同一无序对只有跨组时才有机会两端同被选中，概率为 $1/p^2$。对角块的交叉项在组内零和空间上消失。这给出所有 $d^2-2$ 维，最小特征值 $(p-1)/(4p)>0$。所以任何非零 $Y\in W$ 的硬行分差有零均值、正方差，必有严格负值。由紧性得到[定理 F 式 (1)](face.md)的内半径。此结论只用支持。

### 1.2　每一对有一个不塌缩的面积

以 $w_i=(1+e^{\langle X_i,G\rangle})^{-1}$，权重 $p_i>0$，令
$$
ds/dt=\sum_i p_i w_i,\qquad M=\sum_i p_i w_i X_i\Big/\sum_i p_iw_i .
$$
本小节 $s$ 表示新时钟，撇号表示对它求导。$M$ 有界，线性方程 $[U,V]'=[U,V]J(M)$ 不会在有限 $s$ 上发散，其中 $J(M)=\bigl(\begin{smallmatrix}0&M\\M^\top&0\end{smallmatrix}\bigr)$。若 $s$ 有界，参数有界使 $ds/dt$ 有正下界，矛盾。

对任意所述对的符号反转矩阵 $D$，负梯度映射满足 $F(DGD)=DF(G)D$。由 $G,U^\top U,V^\top V$ 的[闭合方程](../../QK-Reverse-Coupling-EN.pdf#page=3)和解的唯一性，三者保持配对分块，$M$ 也如此。每行 $X_i$ 都有非负对角元、迹至少为 1。故 $M$ 每个块的迹非负，$\operatorname{tr}M\ge1$。

设 $\Phi'=\Phi J(M)$、$\Phi(0)=I_{2d}$。写
$$
\binom{X}{Y}=\Phi^\top\binom{I_d}{I_d},
\qquad X'=M Y,\quad Y'=M^\top X .
$$
这里 $X,Y$ 只表示辅助矩阵。两者均分块，$X^\top X=Y^\top Y$，因为导数相同。堆叠矩阵满列秩，故两者可逆。先取任一 $2\times2$ 块，在该块内写 $O=YX^{-1}$，它是从单位阵出发的旋转，角度记为 $\vartheta$。令 $a=\operatorname{tr}M,\ z=M_{12}-M_{21}$ 仍只取本块。有
$$
O'=M^\top-OMO,\qquad
\vartheta'=z\cos\vartheta-a\sin\vartheta,\qquad
(\log\det X)'=a\cos\vartheta+z\sin\vartheta .
$$
因 $a\ge0$，$|\vartheta|<\pi/2$ 在有限时间内保持。具体地，尚未离开时 $(\cos\vartheta)'\ge-|z|\cos\vartheta$。两式相加消去 $z$，
$$
\boxed{\qquad
(\log\det X+\log\cos\vartheta)'=\frac{a}{\cos\vartheta}\ge a .
\qquad} \tag{4}
$$
乘回所有块，恢复 $X,Y$ 为 $d\times d$ 矩阵，就有 $\det X=\det Y\ge e^{\int_0^s\operatorname{tr}M\,du}\ge e^s$。此处各块可以旋转，也不要求 $M$ 的对称部分半正定。

### 1.3　总体增长上界和有限时刻入口

记 $m=\min_i\langle G,X_i\rangle$，$S=(\|U\|_F^2+\|V\|_F^2)/2$。均匀硬行给出 $m\le\operatorname{tr}G/d\le S/d$。还存在只依赖权重的常数 $C$，使
$$
S'=2\langle G,M\rangle\le 2m_++C\le 2S/d+C .
$$
若 $m\ge0$，用一条最小分差行给分母下界 $\min_i p_i\,e^{-m}/2$，多出的分差 $x\ge0$ 以 $xe^{-x}\le1/e$ 控制。若 $m<0$，分母至少为 $\min_i p_i/2$，只保留分子中正分差行，使用同一个界。因此 $S\le C'e^{2s/d}$。

由 (1) 的初始分块 Gram 矩阵，
$$
[U_0,V_0]^\top [U_0,V_0]\succeq
\frac{r_0+a_0}{2}\binom I I (I\ \ I).
$$
左右乘 $\Phi^\top,\Phi$，得 $U^\top U\succeq(r_0+a_0)XX^\top/2$，$V^\top V\succeq(r_0+a_0)YY^\top/2$。所以 $X,Y$ 的奇异值至多 $C''e^{s/d}$，由行列式下界，每个奇异值又至少为 $c e^{s/d}$。特别地 $S\asymp e^{2s/d}$ 且两个因子的最小奇异值均至少为 $c'\sqrt S$。这一证明也覆盖 $r_0=a_0>0$。

积分 $S'/(2S)\le m_+/S+C/(2S)$，利用 $\log S=2s/d+O(1)$ 与 $1/S$ 可积可知 $\int_0^\infty(1/d-m_+/S)\,ds<\infty$。因此有一列时刻 $m/S\to1/d$。将正权重整体放大至最小值为 1 后，按[定理 F](face.md)记 $f=-\log(e^L-1)$。沿上述时刻 $m\to\infty$ 且 $f=m+O(1)$。先取固定充分小的 $\beta>0$，再取充分晚的上述时刻，就能严格满足定理 F 的两个不等式。这证明 (2)，并可使用[定理 R](face.md)的残差展开。只需该有限时刻的不等式严格成立，故由常微分方程的有限时间连续依赖性得到开邻域结论。

## 2　完整硬层下的精确系数

若在硬层的权重正比于 $\exp(\langle Z,X\rangle)$，就有 $Y_*=\Pi_W Z$。这是因为 $X$ 在硬层的 $I,T$ 分量相同，倾斜后权重均匀，硬行均值为 $I/d$。定理 R 的 $\mathcal H$ 恰为 (3)。对 $u\in A,v\in B$，$P_B H=BH+HB$ 在两个有向矩阵单位上均乘 2，$H_0$ 在对称方向乘 $(1+1/p)/4$。只要有 (2)，
$$
\begin{aligned}
G_{uv}^{\rm joint}&= Z_{uv}+
\frac{p}{p+1}\frac{Z_{uv}+Z_{vu}}{\alpha}+O(\alpha^{-2}),\\
G_{vu}^{\rm joint}&= Z_{vu}+
\frac{p}{p+1}\frac{Z_{uv}+Z_{vu}}{\alpha}+O(\alpha^{-2}) .
\end{aligned} \tag{5}
$$
直接流从任意有限初值出发，两项偏差均为 $O(e^{-(p-1)\alpha/(2p)})$。这是因为非硬行的迹至少为 $3/2$，[定理 R 的直接流证明](face.md)中 $h_0=(p-1)/(2p)<1/2$。

- $Z$ 只在配对的块内非零、非硬权重也具配对对称性时，(2) 已由 §1 证明，$Z$ 可以任意大。反对称目标的 $1/\alpha$ 项抵消，同强度对称目标的单方向系数是单向例子的两倍。
- 对稠密的 $Z$，在配对分布的充分小正权重邻域中可用同一公式。对任意有限稠密目标，只要初值满足 (I)，[多组定理](blocks.md)与[定理 R](face.md)即给出相应选点和系数。
- 在[原分布](../../QK-Reverse-Coupling-EN.pdf#page=4)中，硬行满足
  $1+\gamma s_1s_5\mathbf1_{m_5=1}=\exp(\langle \lambda E_{15}+\log(1-\gamma^2)E_{55},X\rangle)$。
  取 $p=4$ 即给出命题 C。这里的对角截距确实存在，它不参与 (5) 的跨组对。原分布端点有些非硬行权重为零，删去这些行再使用 §1 即可。

## 3　同时保留原报告控制的低阶统计量

以下设 $p\ge3$。取任意实 $p\times p$ 矩阵 $C$，行指组 A 的查询位，列指组 B 的键位，$C_j$ 为第 $j$ 个键的目标列。用 $j^+$ 表示 B 内按循环次序紧接着 $j$ 的一个位置。定义
$$
\begin{aligned}
z_j(s)&=\tfrac12 s_j s_A^\top C_j,\qquad g_j(s)=\tanh z_j(s),\\
f(a)&=\mathbf1_{\{|a|=1\}}-\tfrac{2}{p-1}\mathbf1_{\{|a|=2\}},\\
c_j(m)&=\mathbf1_{\{m_B=e_j\}}f(m_A)
 +\mathbf1_{\{m_B=e_j+e_{j^+}\}} f(\mathbf1-m_A),\\
\Pr(s,m)&=\frac{1+\sum_{j\in B}g_j(s)c_j(m)}
                 {4^p(2^p-1)^2}.
\end{aligned} \tag{6}
$$
矩阵下标用原坐标或对应组内坐标，下文 $E_{uv}$ 使用原坐标。每个查询的正键始终是它本身。

### 3.1　配权的性质

各个单点和相邻点对掩码互不重复，故每行最多有一个 $c_j\ne0$。因 $|f|\le1$ 且 $|g_j|<1$，所有概率严格为正。$\sum_a f(a)=0$，空集与全集取值为零。把 $a$ 与 $\mathbf1-a$ 配对，得到对每一 $j$ 都有 $\sum_m c_j(m)=0$ 及 $\sum_m c_j(m)m=0$。于是查询边缘与 $\mathbb E[X\mid s]$ 与均匀分布相同。

对固定负键，比较 $(a,e_j)$ 和 $(\mathbf1-a,e_j+e_{j^+})$ 这两个掩码所重构的查询。它们的 A 组符号相反，$s_j$ 不变，故 $g_j$ 反号，权重偏移抵消。负键边缘也保持均匀。整组反转查询的 A 组符号使 $g_j$ 反号，却不改变 $(X_{AA},X_{BB},m)$，故后三者的联合分布保持。负键的条件一阶矩由 $\mathbb E[X\mid s]$ 确定，所以查询与负键的二阶交叉矩不变。最后整体符号反转保持 (6)，全部奇次矩为零。因此**截至三阶的全部联合矩、两边的边缘、决定零打分梯度的条件均值 $\mathbb E[X\mid s]$ 和组内统计量全部保持**。

### 3.2　目标残差与配对推论

硬行只翻 A 内一个位置 $i$ 与 B 内一个位置 $j$。把 $C$ 填进全矩阵的 AB 块，其余补零，记为 $C^\uparrow$。倾斜后硬权重满足
$$
(1+g_j)e^{-\langle C^\uparrow,X\rangle}=\operatorname{sech}z_j .
$$
右侧只依赖 $s_A$ 和 $j$。在 $W$ 中只允许 AA 块和 BB 的对角元非零的子空间中，求 $\phi(C^\uparrow+D)$ 的唯一极小点 $D$。它存在且唯一，因为硬层凸包有内点。倾斜后的 $s_B$ 仍均匀且独立，所有涉及 B 的非对角元均有零均值。这补齐了其余方向的一阶方程，故
$$
Y_*=C^\uparrow+D,\qquad (Y_*)_{AB}=C,\qquad (Y_*)_{BA}=0 . \tag{7}
$$
不论联合流选点如何，直接流都会学到这些可见极限。

若每个键位至多有一个来源，记该强度为 $\lambda_j$，无来源取零。则 $\operatorname{sech}z_j=\operatorname{sech}(\lambda_j/2)$。此时硬权重恰是 §2 的指数型，
$$
Z=C^\uparrow-2\sum_j\log\cosh(\lambda_j/2)E_{jj}.
$$
若每个查询位也至多使用一次，就把对应的查询位与键位配对，其余位置任意补成跨组对。(6) 有配对对称性。**对任意这样的部分匹配，(5) 在 (1) 及其邻域成立，强度无小量限制**。若同一查询位有多个去向，(5) 仍在满足 (2) 时成立。所有充分小的 $C$ 都满足 (2)，因为 $C=0$ 是均匀权重，§1 的入口对它的正权重邻域成立。若一个键位有多个来源，须用下节式 (8) 计算系数。

## 4　多源匹配可使两方向的修正异号

### 4.1　任意目标的分块系数

用 (7) 得到的硬层倾斜概率 $\mu$，下文期望仅对 $\mu$ 取。记 $i,j$ 为所选 A 位和 B 位。$\mathbb E_\mu X=I/d$ 保证 $i,j$ 各自均匀。对每个固定键位 $j$，定义两个 $p\times p$ 矩阵
$$
A_j=\mathbb E_\mu[s_A s_A^\top\mid j],\qquad
B_j=\mathbb E_\mu[s_A s_i e_i^\top\mid j].
$$
$B_j$ 是条件矩矩阵，与 (2) 的极限方向 $B$ 区分。涉及该键位的跨组分差向量，在一次硬行抽到 $i,v$ 时，正向是 $\mathbf1_{\{v=j\}}s_j s_A/2$，反向是 $s_j s_i e_i/2$。由 B 组符号的独立性，不同键位对应的 $2p$ 维子空间及其余坐标均在协方差中解耦。因此在此子空间上，
$$
\mathcal H_j=\frac14\begin{pmatrix}A_j&B_j\\B_j^\top&I_p\end{pmatrix}.
$$
写 $F_j,R_j$ 为联合流第 $j$ 键正向、反向的 $1/\alpha$ 系数，其中 $R_j$ 以列向量表示原反向行的转置。由定理 R，若 (2) 成立，则
$$
\boxed{\quad
\begin{pmatrix}A_j&B_j\\B_j^\top&I_p\end{pmatrix}
\binom{F_j}{R_j}=\binom{C_j}{C_j}.
\quad} \tag{8}
$$
因为 $P_B$ 在跨组块乘 2，右端在两边都取了同一个向量。矩阵正定，但没有一般的交换对称性。因而判定 $F_j=R_j$ 的充要条件是存在 $x$ 同时满足 $(A_j+B_j)x=C_j$ 与 $(I+B_j^\top)x=C_j$。若整个 $C_j=0$，该键的两个系数均为零。单个分量为零并不保证这一点。

### 4.2　八位解析例子

以下用实参数 $\varepsilon\to0$ 展开系数。先固定足够小的正 $\varepsilon$，再令训练进度 $\alpha\to\infty$。取 $p=4$，仅指定
$$
C_{1,5}=\varepsilon,\qquad
C_{1,6}=C_{2,6}=\varepsilon,\qquad
C_{2,5}=\varepsilon^3/40.
$$
其他项为零。从 (1) 及其邻域出发，(2) 由 §1 在均匀分布附近的稳定性成立。**键 5 对查询位 2 的联合流修正为**
$$
(F_5)_2=-\varepsilon^3/60+O(\varepsilon^5),\qquad
(R_5)_2=+\varepsilon^3/60+O(\varepsilon^5). \tag{9}
$$
这里比较的是 $G_{25}-C_{2,5}$ 和 $G_{52}$ 的首项系数。两者分别为负和正，$G_{25}$ 本身最终仍为正。若把很弱的边 $C_{2,5}$ 删除，直接流两向极限均为零，联合流的两个修正系数则分别为 $-11\varepsilon^3/300$ 和 $-\varepsilon^3/300$ 加 $O(\varepsilon^5)$。

**证明。** 令 $C=\varepsilon L+O(\varepsilon^3)$，本例是奇解析族。写 $K_j$ 为 $L_j L_j^\top$ 将对角置零后所得矩阵，$\bar K=p^{-1}\sum_j K_j$。$D$ 的驻点方程在零处有可逆导数，由 (3) 及解析隐函数定理，$D$ 对 $\varepsilon$ 偶解析，$D(0)=0$。在未施加 $D$ 前，
$$
\operatorname{sech}z_j
=1-\varepsilon^2\left(\frac{\|L_j\|^2}{8}
     +\frac14\sum_{u<v}(K_j)_{uv}s_us_v\right)+O(\varepsilon^4).
$$
$D$ 的二阶系数在 AA 的对角为零、非对角为 $-\bar K/2$，在 BB 的对角为 $-(\|L_j\|^2-p^{-1}\sum_v\|L_v\|^2)/4$。直接代入可验证，归一化后 $\mu$ 相对均匀硬行的密度为
$$
1+\frac{\varepsilon^2}{4}\sum_{u<v}
 \left(\mathbf1_{\{i\in\{u,v\}\}}\bar K_{uv}-(K_j)_{uv}\right)s_us_v
 +O(\varepsilon^4) . \tag{10}
$$
其二阶项在每个 $(i,j)$ 上平均为零，对每个 $\mathbf1_{\{i=v\}}s_us_v$ 加权平均也为零，所以恰好解出全部驻点等式。于是
$$
A_j=I+\frac{\varepsilon^2}4(2\bar K/p-K_j)+O(\varepsilon^4),\qquad
B_j=I/p+\frac{\varepsilon^2}{4p}(\bar K-K_j)+O(\varepsilon^4).
$$
本例 $K_5=0$，$\bar K=(E_{12}+E_{21})/4$。在第 5 键的两个方向上，一阶系数都为 $4e_1/5$。把上式放回 (8)，保留第 2 个分量，两个三阶系数 $f,r$ 满足
$$
\begin{pmatrix}1&1/4\\1/4&1\end{pmatrix}\binom f r
=\binom{1/40}{1/40}-\frac45\binom{3/64}{1/64}
=\binom{-1/80}{1/80}.
$$
反解即为 (9)。删掉弱边时，将右侧的两个 $1/40$ 都置零。这个例子使用完整总体，失配来自倾斜后的曲率变化。三个强度相同的匹配已经足够在未指定的第四对上产生修正。它与[离散抽样中的失配](sampled-c.md)有不同的来源。

## 5　复核

在 `review/checks-indep` 运行 `python -IB q101_matching.py > out/q101_matching.txt`。[脚本](../checks-indep/q101_matching.py)用有理数核对 (4) 的转动符号，枚举 $p=2,3,4$ 的完整硬层核对 (3)，并用有理赔率实例枚举 $p=3,4$ 的全部配权检查 (6)。另对八位例子的 4,096 条硬行逐项展开二阶权重，验证所有 64 个均值方程，再用加权二阶矩独立重建 (9) 的两个三阶系数。见[结果](../checks-indep/out/q101_matching.txt)。一般组宽的论证由上文给出。
