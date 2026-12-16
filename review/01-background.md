# 01 · 项目背景、模型设定与记号

> 来源：`QK-Reverse-Coupling-{EN,ZH}.pdf`（14 页，2026-12-16 版）及解压后的 `QK-Reverse-Coupling-Sources/`。
> 中英文 TeX 内容一致，PDF 与 TeX 关键数值逐一核对一致。页码均指 PDF 页码，与 TeX 中 `\hh{NN}` 编号相同。

## 1. 研究项目定位

- **研究计划**：QK（query–key）模块学习动力学的理论研究。本报告是其中的**命题 C**（"单向匹配与反向分量 / Reverse coupling from a one-way target"）。按编号推测存在命题 A、B，但不在本仓库中。
- **前序工作**：报告称试点实验来自另一个项目 `QK-Theory-Checks`，源码包里只保留了汇总表 `checks/pilot_cut_audit.csv`。审阅时在本机没有找到这个项目，但从同伴会话恢复了生成 original 行的试点脚本（`review/checks-indep/pilot/`，见 PROVENANCE.md），original 行已精确复现。试点设定：有限样本（每个 query 一个联合变化负样本）、γ=0、随机 32 维编码器、Adam 训练 400 步。误选的成因见 02 的 X7。
- **文献比较**：README 写明"文献比较见配套会话"，但该会话**不在仓库和 shared_cache 中**（2026-12-16 核查时 handoff 为空）。报告本身**没有参考文献列表**。本次审阅另做的文献定位见 `03-assessment.md` §3。

## 2. 研究动机：可解码 ≠ 可独立匹配（p.2）

- 表示 $Ux$、$Vy$ 各自满列秩时，两组属性都可以线性解码（**decodability**）。
- 打分 $x^\top G y$（$G=U^\top V$）按属性分块后含跨组项 $x_A^\top G_{AB}y_B + x_B^\top G_{BA}y_A$。两个跨组块都为零时，称匹配**功能独立（functional independence）**。
- 反例：$V=UP$（$P$ 交换两组），两侧都正交，但 $G=P$，所有配对都跨组。因此要直接测量 $G$。
- **单比特读出**：只翻负键第 $j$ 位时，分差为 $M_j(s)=\tfrac12\sum_i G_{ij}s_is_j$，并有 $2\mathbb E[s_is_jM_j]=G_{ij}$，$\min_s M_j=\tfrac12(G_{jj}-\sum_{i\ne j}|G_{ij}|)$。负分差记为误选。
- **试点实验（历史数据）**：32 个随机初值，Adam 训练 400 步。原采样条件下 65,536 个单比特比较中有 278 次误选。删除指定跨组块后误选为 0，但另外 34 种等大切分中也有 20 种能做到零误选。结论是删项实验无法定位训练中学到的方向，所以本报告改为"预先固定有向坐标对，比较两种参数化"。

`pilot_cut_audit.csv` 的五个条件（只有 original 行被报告引用）：

| group | errors | after_original_split | zero_error_alternatives | mean_cross_energy_fraction | random-cut 基准 |
|---|---|---|---|---|---|
| original | 278 | 0 | 20 | 0.552 | 0.571 (=32/56) |
| paired | 146 | 32 | 34 | 0.169 | 0.571 |
| shuffle | 308 | 32 | 3 | 0.585 | 0.571 |
| tilt+ | 532 | 96 | 14 | 0.398 | 0.571 |
| tilt− | 420 | 128 | 9 | 0.377 | 0.571 |

> 审阅注：original 条件下跨块能量占比 0.552，与随机切分基准 0.571 相当。这说明试点中学到的 $G$ 的非对角能量**没有按原分组集中**，试点现象与本报告研究的"特定有向对"机制不是同一回事（见 03 中的 D2）。

## 3. 任务与两种训练流（p.3）

- 符号 $s\in\{-1,1\}^8$，A 组为第 1–4 位，B 组为第 5–8 位。查询与正键为 $x=y^+=s/2$，负键为 $y^-=s\odot(1-2m)/2$。掩码 $m=(m_A,m_B)$ 两半都非空，共 $256\times15^2=57{,}600$ 个比较。
- $X=x(y^+-y^-)^\top=\tfrac12 s(s\odot m)^\top$，分差 $z=\langle G,X\rangle$。
- 损失 $L(G)=\sum_i p_i\log(1+e^{-z_i})$，负梯度 $F=\sum_i p_iX_i\,w(z_i)$，其中 $w(z)=(1+e^z)^{-1}$。
- **联合流（QK 因子化）**：$U=H^{-1/4}W_QE$，$V=H^{-1/4}W_KE\in\mathbb R^{H\times8}$，$E^\top E=I_8$ 固定。梯度流为 $\dot U=VF^\top$，$\dot V=UF$。记 $A=U^\top U$，$K=V^\top V$：
  $$\dot G=AF+FK,\quad \dot A=FG^\top+GF^\top,\quad \dot K=F^\top G+G^\top F.\tag{1}$$
- **直接流（对照）**：$\dot G=F$。
- **守恒量**：$\Delta=UU^\top-VV^\top$ 恒定（balancedness）。对特殊初值，$\mathcal M J_0\mathcal M$ 恒定，从而 $A^2=GG^\top+d^2I$，$K^2=G^\top G+d^2I$。$d>0$ 时全程可解码。
- **初值族**：$G(0)=a_0I$，$A(0)=K(0)=r_0I$，$r_0\ge|a_0|$，$r_0+a_0>0$，$d^2=r_0^2-a_0^2$。**标准初值**为 $U(0)=\binom{I_8}{0}$，$V(0)=\binom{0}{I_8}$，$H=16$，$d=1$，$G(0)=0$。

## 4. 数据分布：只编码一个方向（p.4、p.12）

- **原分布 (2)**：$p(s,m)=\dfrac{1+\gamma s_1s_5\,c(m_A,m_B)}{57{,}600}$，$\gamma=\tanh(\lambda/2)$，
  $c=\mathbf 1_{m_B=e_5}\big(\mathbf 1_{|m_A|\in\{1,3\}}-4\cdot\mathbf 1_{m_A\in\{n,\bar n\}}\big)$，$n=(1,1,0,0)$。
  可行域为 $|\gamma|\le1/4\iff|\lambda|\le\log(5/3)$。
- **保持不变的统计量**（相对均匀采样）：查询边缘、负键边缘、$\mathbb E[X\mid s]$、$(D_{\rm in},m)$ 的联合分布（即组内比较分布），以及查询与负键的全部 ≤3 阶联合矩。方向信息只出现在 4 阶及以上统计量中。
- **"单向目标"**的含义：直接流的极限残差含 $\lambda E_{15}$（查询第 1 位 → 键第 5 位）。损失里**没有**任何矩阵目标或正则项，目标完全由采样比例决定。
- **扩展分布**（p.12）：$\tilde c=\mathbf 1_{m_B=e_5}f(m_A)+\mathbf 1_{m_B=e_5+e_6}f(\mathbf 1-m_A)$，$f(a)=\mathbf 1_{|a|=1}-\tfrac23\mathbf 1_{|a|=2}$。对任意有限 $\lambda$ 都严格正，最难层权重不变。

## 5. 关键结构与记号表

| 记号 | 含义 |
|---|---|
| $\mathcal S$ | 最难层：$|m_A|=|m_B|=1$，共 4,096 个比较，$\operatorname{tr}X=1$，$\langle T,X\rangle=0$ |
| $T=\operatorname{diag}(I_4,-I_4)$ | 两组对角差方向，最难层看不见它 |
| $\mathcal V=T^\perp$，$\mathcal W=\{I,T\}^\perp$ | 投影分别记 $\Pi$、$Q$ |
| $\alpha=\operatorname{tr}G/8$ | 学习进度（平均对角分数），$\alpha\sim\log t$ |
| $\beta=\langle G,T\rangle/8$，$b=\beta/\alpha$ | 组间不平衡度 |
| $Y=QG$，$G=\alpha I+\beta T+Y$ | 残差分解 |
| $R_*=\log\tfrac4{225}I+\lambda E_{15}+\log(1-\gamma^2)(E_{55}+T/8)$ | 使所有最难层倾斜权重相等（$q_i^*=1/1024$）的残差 |
| $Y_*=QR_*$ | $\mathcal W$ 上的极限残差 |
| $\mathcal H=4\,\mathbb E_{\mathcal S}[X\otimes X]$ | 最难层 Hessian：秩 63，核为 $\operatorname{span}(T)$，$\mathcal H|_{\mathcal V}\succeq\tfrac3{16}$ |
| $\mathcal H_{\{15,51\}}=\tfrac1{16}\begin{pmatrix}4&1\\1&4\end{pmatrix}$ | 特征值 $5/16$（对称模 $z_+$）、$3/16$（反对称模 $z_-$） |
| $B=I+bT$，$\mathcal P_bZ=BZ+ZB$ | 联合流的主阶算子，在跨组元素上恒乘 2 |
| $\xi$：$\dot\xi=\xi e^{-\xi}$ | 物理时间与进度的换算，$\xi=\log t+\log\log t+o(1)$ |

**命名冲突提示**：$V$（键因子）与 $\mathcal V$（子空间）不同；$W$ 同时用于子空间 $\mathcal W$、势函数 $W=\log Z$ 和 p.14 的最大间隔变量；$D$ 同时用于 $D(y)$ 块、$D=Y-Y_*$、$D_{\rm in}$ 和 $\mathcal D$。阅读和修改时要注意区分。

## 6. 核心机制（审阅者的一句话版本）

联合流是一个**预条件梯度流**：$\dot G=AF+FK$。在近平衡因子下有 $A\approx(GG^\top)^{1/2}$，$K\approx(G^\top G)^{1/2}$。在 $G\approx\alpha B+Y$ 附近，$A+K=G+G^\top+(U-V)^\top(U-V)=2\alpha B+2\,\mathrm{sym}\,Y+O(\alpha^{-1})$。

由于主阶梯度方向是标量阵 $M_*=I/8$，$A$、$K$ 各自依赖初值不平衡 $\Delta$ 的 $O(1)$ 修正在一阶上**只以和的形式出现**，于是相对速度多出一项对称化漂移 $\mathrm{sym}(Y)/(4\alpha)$。单向残差 $\lambda E_{15}$ 的对称部分在两个方向上各为 $\lambda/2$，再被最难层曲率 $\mathcal P_b\mathcal H$ 回拉，得到

$$z_+=\tfrac{(\lambda/2)}{2\cdot 5/16}\cdot\tfrac1\alpha=\tfrac{4\lambda}{5\alpha}.$$

直接流没有这一项，偏差以 $e^{-3\alpha/8}$ 收缩，其中 $3/8=2\times\lambda_{\min}(\mathcal H|_{\mathcal V})$。
