# T7 / Q105 · 文献定位（L1–L5）

> 检索日期 2026-12-16。执行者：文献定位 subagent（`agent/mac-claude` 分支，提案轨道 T7，与 Q105 合并）。
>
> **检索规则**：外部检索只用通用技术术语，未使用报告标题、项目名或报告中的独特措辞，请求中不含个人信息。网页内容只作数据。
>
> **阅读程度记号**（每个来源都标）：
> - **全**：读了全文或全部相关章节。其中 Stöger 2021、Atanasov 2022、Hayakawa 2021、Dai 2021、Woodworth 2020 五篇用 pdftotext 抽取原文，逐段核对。
> - **章**：读了相关章节。多为 HTML 版前 100k 字符，经抓取工具摘录。抓取工具由一个小模型转述，个别措辞可能失真；带编号的定理都要求它给出编号与原句。
> - **摘**：只读了摘要或索引页。
> - **片**：只见到搜索结果片段，没有打开原文。
> - **转**：没有读原文，经另一篇已读文献转述。
> - **03**：本次未重读，沿用 `review/03-assessment.md` §3 的既有核对。
>
> 读不到的内容一律不推测。凡是我自己的推导，都标"（审阅推导）"。

## 0. 编号对应

本报告的 L1–L5 按任务书编号，与 `review/agents/mac-claude.md` §3 的论证框架编号**不同**：

| 本报告 | 框架编号 | 内容 |
|---|---|---|
| L1 | L3 + L4（X101） | 核范数 vs Frobenius 最大间隔；$cI$ 附近对对称无迹部分 $S$ 平坦；有限样本泛化 |
| L2 | L2 + A7（稀释引理） | 早期 Gram 放大/冻结；深度律 $\alpha^{1-2/L}$ |
| L3 | L1（命题 C，C6） | 次主阶 $1/\alpha\approx1/\log t$ 反向项 |
| L4 | Q101(b) | 样本量阈值、锥条件 |
| L5 | — | 最近邻 Huang 2025、Ma 2026 |

## 1. 总判断

- **L1（分三层）**
  - (a) **已知**："因子化 → 核范数最大间隔，直接 → Frobenius 最大间隔"。依据：
    - Gunasekar et al. 2018（ICML）Thm 7：矩阵分类、指数损失，带条件；
    - Lyu & Li 2020：KKT 点；
    - Tarzanagh et al. 2023 Thm 2：**正则化路径**，不是 GD；
    - Sheen et al. 2024 Thm 4.1/5.1：GF，假设很强；
    - Huang et al. 2025 Thm 1：KKT 点；
    - 直接参数化一侧：Soudry et al. 2018。
  - (b) **几何底层已知，局部展开与用法未见先例**。"核范数在 PSD 锥上等于迹"是教科书事实，常被使用（Gunasekar 2018 Remark 2；Mason/Jain/Nowak 2017）。但下面两点在检索范围内未见先例：
    - 局部展开：在 $cI$ 附近核范数对 $S$ 完全平坦，只以 $\|A\|^2/(2c)$ 惩罚反对称部分；
    - 用这一点同时解释最大间隔解集非唯一（$I+bT$）和有限样本泛化差。
    - 最近邻：Tarzanagh 2023 §5.4 只泛泛说"范数不强凸时解集可能非单点"；Braun, Hashimoto, Imaizumi 2026 在谱范数几何下给出"对偶目标平坦 → 最大间隔解非唯一 → 由动力学选择 → 泛化优劣随数据几何翻转"，属于同族机制。
  - (c) **未见先例，且已有结果的方向相反**。论断是"核范数解在未训练比较上泛化比 Frobenius 解**差**"。已有的核范数 vs Frobenius 泛化比较都是核范数**更好**：Huang 2025、Ma 2026、Woodworth et al. 2020 矩阵补全。另有 Salakhutdinov & Srebro 2010 的"迹范数在非均匀采样下变差"，但它是显式正则，机制不同。
- **L2：近邻 / 部分覆盖。** 机制的每个零件都已知：
  - 小初值早期 ≈ 幂迭代 $U_t\approx(I+\mu M)^tU_0$：Stöger & Soltanolkotabi 2021（对称版）；Soltanolkotabi, Stöger, Xie 2023（非对称 $VW^\top$ 版）；
  - 深度因子 $\sigma^{2-2/N}$：Arora, Cohen, Hu, Luo 2019 Thm 3；Saxe 2014；Atanasov 2022；
  - 逃逸时间三分法：$L=2$ 为 $\log(1/\alpha)$，$L>2$ 为 $\alpha^{-(L-2)}$（Jacot et al. 2021 §5.1）；
  - Schatten-$2/L$ 表示代价：Dai, Karzand, Srebro 2021 Thm 1。

  但这些定理**恰好排除** $F(0)\propto I$ 这一最退化的情形：Jacot Thm 2 要求 $\nabla C(0)$ 的最大奇异值单重；Jin et al. 2023 要求奇异值互异；Stöger 系列依赖低秩目标与有限的 κ。silent alignment（Atanasov 2022）讨论的是相反的极端：有结构的目标把初值结构洗掉。完整的论断是"各向同性初始梯度下，两层因子化冻结初值 Gram 的相对各向异性；直接参数化以 $1/\alpha$ 稀释；深度 $L$ 按 $\alpha^{1-2/L}$"。作为一条明确陈述，它**在检索范围内未见**。它是已知工具在被排除的退化情形下的推论；新颖性应定位为"填补退化情形，并与直接参数化对照"，而不是"新机制"。
- **L3：在检索范围内未见先例。** 已知的结果有三类：
  - 主阶方向收敛速率 $O(1/\log t)$：Soudry 2018；Ji & Telgarsky 2021；Nacson et al. 2019 AISTATS 的深度版间隔速率；
  - 线性模型残差的存在与极限：Soudry Thm 4，**没有速率**；
  - 深线性网络残差**有界**：Nacson 2019 Thm 9，极限未刻画。

  "参数化改变残差趋于同一极限的速率阶"（因子化 $\propto1/\log t$，直接指数小）未见先例。最近邻是 Moroshko et al. 2020：对角网络中，初值尺度以 $\alpha^D/\log(1/\varepsilon)$ 进入隐式偏好，是一个 $1/\log$ 级、依赖初值的修正。但那是初值记忆，不是数据驱动的反向分量。Zhu et al. 2024 在引言中定性说过"重参数化可能使正反方向弱相关"。
- **L4：工具已知，应用未见先例。** "给定点落在随机样本的凸包（锥）中"的样本量阈值有现成的严格结果：
  - Wendel 1962：对称分布下 $N=2d$；
  - Wagner & Welzl 2001：绝对连续分布下 Wendel 是概率上界，平衡时取等；
  - **Hayakawa, Lyons, Oberhauser 2021**：任意分布，含离散分布，$1/(2\alpha_T)\le N\le 3d/\alpha_T$，$\alpha_T$ 为 Tukey 深度。

  同类几何的已知应用：Cover 1965 与 Candès & Sur 2020（可分性阈值）；支持向量泛滥（Hsu, Muthukumar, Xu 2021）给出"最大间隔＝最小范数插值"的阈值。但把锥覆盖阈值用于"核范数与 Frobenius 两种隐式偏好的最大间隔解在样本量越过阈值后重合"，未见先例。另需注意：锥条件只保证 $I$ 是核范数问题的**一个**解；唯一性另有条件（§4.4）。
- **L5：两篇都已找到并核对。** Huang et al. 2025（arXiv 2506.10887）与 Ma et al. 2026（arXiv 2602.02470）的共同点：
  - 都在**主阶极限方向**上工作；
  - 分解的都是 **OV** 电路，不是 QK；Ma 2026 把 $W_{KQ}$ 固定为 0；
  - 都不分析次主阶或衰减项。

  Ma 2026 Thm 3.3 证明：只有正向数据时，核范数 SVM 的反向间隔**恰为 0**。这与本文"单向目标只在残差中、反向项只以 $1/\alpha$ 次主阶出现"相容。Huang 2025 的"因子化泛化更好"与 L1(c) 的"更差"方向相反，但机制同源（§4.1）。

## 2. 对照表

记号：● 覆盖；◐ 部分覆盖；○ 同主题但结论或条件不同；— 无关。L1 拆成 a（主阶隐式偏好）、b（平坦几何）、c（泛化比较）三列。

| # | 来源 | 读 | L1a | L1b | L1c | L2 | L3 | L4 | L5 |
|---|---|---|---|---|---|---|---|---|---|
| S1 | Soudry, Hoffer, Nacson, Gunasekar, Srebro 2018 | 章 | ●（直接→Frob） | — | — | ◐（直接流初值影响有界） | ◐（残差极限，无速率） | ◐（KKT/对偶变量） | — |
| S2 | Gunasekar, Lee, Soudry, Srebro 2018（ICML） | 章 | ● | ◐（PSD 上核范数=迹） | — | — | — | — | — |
| S3 | Lyu & Li 2020 | 摘 | ● | — | — | — | ○ | — | — |
| S4 | Tarzanagh, Li, Thrampoulidis, Oymak 2023 | 章 | ●（正则化路径） | ◐（解集可能非单点） | — | — | — | — | ◐ |
| S5 | Sheen, Chen, Wang, Zhou 2024 | 章 | ◐（强假设） | — | — | — | — | — | ◐ |
| S6 | Huang, Zhu, Guo, Jiao, Sojoudi, Jordan, Russell, Mei 2025 | 章 | ● | — | ○（方向相反） | — | ○ | — | ● |
| S7 | Ma, Huang, Zhu, Sojoudi 2026 | 章 | ● | ○（假设解唯一） | ○ | — | ○（主阶反向为 0） | — | ● |
| S8 | Zhu, Huang, Zhang, Jordan, Jiao, Tian, Russell 2024 | 章 | ○（直接 Θ） | — | — | — | ◐（定性"弱相关"） | — | ◐ |
| S9 | Woodworth et al. 2020 | 全（相关节） | ◐ | — | ○（核范数更好） | ◐（初值形状记忆） | — | — | — |
| S10 | Salakhutdinov & Srebro 2010 | 摘 | — | — | ◐（迹范数变差，机制不同） | — | — | — | — |
| S11 | Jain, Mason, Nowak 2017 | 章 | — | ◐ | ○ | — | — | — | — |
| S12 | Braun, Hashimoto, Imaizumi 2026 | 章 | — | ◐（平坦 → 非唯一） | ◐（优劣随几何翻转） | — | — | — | — |
| S13 | Slawski, Li, Hein 2015 | 摘 | — | ◐ | — | — | — | — | — |
| S14 | Saxe, McClelland, Ganguli 2014 | 章 | — | — | — | ◐ | — | — | — |
| S15 | Arora, Cohen, Hu, Luo 2019 | 章 | — | — | — | ◐（深度因子） | — | — | — |
| S16 | Stöger & Soltanolkotabi 2021 | 全（相关节） | — | — | — | ◐（幂迭代；退化情形未讨论） | — | — | — |
| S17 | Soltanolkotabi, Stöger, Xie 2023 | 章 | — | — | — | ◐（非对称幂迭代） | — | — | — |
| S18 | Atanasov, Bordelon, Pehlevan 2022 | 全（相关段） | — | — | — | ○（相反极端） | — | — | — |
| S19 | Jacot, Ged, Şimşek, Hongler, Gabriel 2021 | 章 | — | — | — | ◐（排除退化；逃逸时间） | — | — | — |
| S20 | Jin, Li, Lyu, Du, Lee 2023 | 章 | — | — | — | ○（排除退化） | — | — | — |
| S21 | Gidel, Bach, Lacoste-Julien 2019 | 摘 | — | — | — | ○ | — | — | — |
| S22 | Pesme & Flammarion 2023 | 摘 | — | — | — | ○ | — | — | — |
| S23 | Azulay et al. 2021 | 章 | — | — | — | ◐（初值形状进入 Q；回归） | — | — | — |
| S24 | Min, Tarmoun, Vidal, Mallada 2021 | 摘 | — | — | — | ○ | — | — | — |
| S25 | Moroshko et al. 2020 | 章 | — | — | — | ◐ | ◐（$1/\log$ 级初值修正） | — | — |
| S26 | Dai, Karzand, Srebro 2021 | 全（Thm 1） | ◐（d=2 为核范数） | — | — | ●（Schatten-2/L） | — | — | — |
| S27 | Dominé et al. 2025 | 摘 + 03 | — | — | — | ○ | — | — | — |
| S28 | Varre, Vladarean, Pillaud-Vivien, Flammarion 2023 | 摘 | — | — | — | ○ | — | — | — |
| S29 | Zhang, Singh, Latham, Saxe 2025 | 摘 | — | — | — | ○ | — | — | ◐ |
| S30 | Nacson, Lee, Gunasekar, Savarese, Srebro, Soudry 2019（AISTATS） | 章 | — | — | — | — | ◐（残差有界） | — | — |
| S31 | Ji & Telgarsky 2019（ICLR） | 章 | ◐ | — | — | ◐（初值"可忽略"） | ○（无速率） | — | — |
| S32 | Ji & Telgarsky 2021（ALT） | 片 | — | — | — | — | ◐（紧速率） | — | — |
| S33 | Ji & Telgarsky 2019（COLT） | 摘 | — | — | — | — | ◐（偏移速率，对象不同） | — | — |
| S34 | Nacson, Gunasekar, Lee, Srebro, Soudry 2019（ICML） | 摘 + 03 | — | ◐ | — | — | ◐ | — | — |
| S35 | Ji, Dudík, Schapire, Telgarsky 2020 | 片 | — | — | — | — | ◐ | — | — |
| S36 | Li, Wang, Lee, Arora 2022 | 03 | — | — | — | — | ◐ | — | — |
| S37 | Lyu, Jin, Li, Du, Lee, Hu 2024 | 摘 | — | — | — | — | ○ | — | — |
| S38 | Wendel 1962 | 转 | — | — | — | — | — | ◐ | — |
| S39 | Cover 1965 | 转 | — | — | — | — | — | ◐ | — |
| S40 | Wagner & Welzl 2001 | 转 | — | — | — | — | — | ◐ | — |
| S41 | Hayakawa, Lyons, Oberhauser 2021 | 全（相关节） | — | — | — | — | — | ◐（工具完整） | — |
| S42 | Amelunxen, Lotz, McCoy, Tropp 2014 | 摘 | — | — | — | — | — | ◐ | — |
| S43 | Candès & Sur 2020 | 章 | — | — | — | — | — | ◐ | — |
| S44 | Hsu, Muthukumar, Xu 2021；Muthukumar et al. 2021 | 片 | — | — | — | — | — | ○ | — |
| S45 | Jeon, Shin, Kim, Lee, No 2026 | 摘 | — | — | — | — | ○ | — | ○ |
| S46 | Vashisht & Ramaswamy 2026（ICML） | 摘 | ○ | — | — | ○ | — | — | ○ |

L4 列统一标 ◐：这些文献覆盖的是"概率与阈值"部分，没有一篇涉及"两种最大间隔解重合"。

## 3. 逐来源条目

### 3.1 A 组：因子化 → 核范数最大间隔（L1a）与最近邻（L5）

**S1 · Soudry, Hoffer, Nacson, Gunasekar, Srebro 2018**，JMLR 19(70)，arXiv 1710.10345。读：章（Thm 3、Thm 4、速率段，ar5iv 前 100k 字符）。
- **陈述与条件**
  - 线性模型，可分数据，β-光滑、递减、指数尾损失，GD 步长 $\eta<2\beta^{-1}\sigma_{\max}^{-2}(X)$，任意初值。
  - Thm 3：$w(t)=\hat w\log t+\rho(t)$。一般情形 $\rho=O(\log\log t)$；几乎所有数据集上 $\rho$ 有界。
  - Thm 4：再加"支持向量张成数据"（几乎所有数据集），则 $\rho(t)\to\tilde w$，且对每个支持向量 $\eta\exp(-x_n^\top\tilde w)=\alpha_n$（SVM 对偶变量）。**没有给出 $\rho\to\tilde w$ 的速率。**
  - 速率：方向（L2 距离）$O(1/\log t)$（几乎所有数据），角度 $O(1/\log^2t)$，间隔差 $O(1/\log t)$，损失 $O(1/t)$。
- **关系**
  - L1a 覆盖：直接训练 $G$ 就是对 $\mathrm{vec}(X)$ 的 logistic 回归，因此收敛到 Frobenius 最大间隔。
  - L3 部分覆盖：给出了残差结构（即报告 C3 的 $R_*$），但既无速率，也没有比较参数化。
  - L4 部分覆盖：给出 KKT/对偶刻画，即 $I$ 是 Frobenius 解当且仅当 $I$ 落在支持向量的锥中。
  - L2：直接流的残差有界，所以初值影响相对于主阶是 $O(1/\log t)$。这与"直接参数化以 $1/\alpha$ 稀释"一致，属于平凡部分。

**S2 · Gunasekar, Lee, Soudry, Srebro 2018**，"Characterizing implicit bias in terms of optimization geometry"，ICML 2018，arXiv 1802.08246。读：章（§4 Thm 7、Remark 2）。
- **陈述与条件**
  - 指数损失；对几乎所有可被 PSD 线性分类器分开的数据集。
  - 对称分解 $W=UU^\top$；非对称的 $UV^\top$ 通过块矩阵嵌入化归为对称情形。
  - 任意满秩初值 $U(0)$，任意有限步长序列。
  - **条件**：$W(t)$ 渐近极小化损失，且 $U(t)$ 与 $\nabla\mathcal L(W(t))$ 都按方向收敛。
  - 结论：$U$ 的极限方向是 $\min\|U\|^2$（约束 $y_n\langle UU^\top,X_n\rangle\ge1$）的一阶驻点的数倍。
  - Remark 2：该问题的任何全局最小对应"带间隔约束、核范数最小的 PSD 线性分类器"；作者"期望"极限就是这个最小者；无秩约束时二阶驻点都是全局最小。
- **关系**
  - L1a 覆盖：这是矩阵分类中"因子化 → 核范数"最早的严格陈述（带条件），比注意力文献更早，03 §3 未列入。
  - L1b 部分覆盖：PSD 分解下，隐式目标就是迹，等于 PSD 上的核范数；但文中没有讨论平坦方向或泛化。

**S3 · Lyu & Li 2020**，"Gradient descent maximizes the margin of homogeneous neural networks"，ICLR 2020，arXiv 1906.05890。读：摘。
- **陈述与条件**：齐次模型（可非光滑），logistic 或交叉熵损失，GD/GF。训练损失低于阈值后，平滑归一化间隔单调增加；归一化间隔收敛到间隔最大化问题某个 KKT 点的目标值。
- **关系**
  - L1a 覆盖：$G=U^\top V$ 是 2-齐次的。$\min\tfrac12(\|U\|^2+\|V\|^2)$ 的 KKT 点对应核范数问题的驻点；这一等价见 Huang 2025 Lemma 1 的证明，经典出处是 Srebro 等的最大间隔矩阵分解。
  - 只到 KKT 点，不保证全局。本仓库 X101 用对偶证书数值认证了全局与唯一。
  - L3 不同：只刻画方向。

**S4 · Tarzanagh, Li, Thrampoulidis, Oymak 2023**，"Transformers as Support Vector Machines"，arXiv 2308.16898。读：章（ar5iv 前 100k：Thm 1、Thm 2、Lemma 1、Lemma 3、§5.4）。
- **陈述与条件**
  - 损失满足 Assumption A：有界区间上严格递减，$|\ell'|$ 有界，$\ell'$ Lipschitz；覆盖 logistic、指数与相关损失。
  - 最优 token 下标唯一；(Att-SVM) 可行。
  - **Thm 2 是正则化路径结果**：
    - $W$ 路径（$\|W\|_F\le R$）收敛到唯一的 Frobenius SVM 方向 $W^{mm}/\|W^{mm}\|_F$；
    - $(K,Q)$ 路径（$\|K\|_F^2+\|Q\|_F^2\le2R$）满足 $\mathrm{dist}(\bar K_R\bar Q_R^\top/R,\ \mathcal W^{mm}_\star/C_\star)\to0$，即收敛到秩 $\le m$ 的核范数 SVM **解集**。
  - 在所读部分，$(K,Q)$ 的 GD 只有实验（图 1b、图 7），没有定理。
  - §5.4：范数非强凸时，解集"可能不是单点"。Lemma 1：任一最优解的秩 $\le n$。
- **关系**
  - L1a 覆盖，但只在正则化路径意义下（对 03 的修正，见 §5）。
  - L1b 部分覆盖：只泛泛提到解集非单点，没有指出平坦方向是什么。
  - L5 部分覆盖：注意力语境，分解的是 KQ，主阶。

**S5 · Sheen, Chen, Wang, Zhou 2024**，"Implicit regularization of gradient flow on one-layer softmax attention"，ICLR 2024 workshop，arXiv 2403.08699。读：章（HTML v1 前 100k，含全部主定理）。**任务书要求核对的条件如下。**
- **模型与训练**：$\Phi=v^\top X^\top\sigma(XKQ^\top z)$，线性头 $v$ **固定**，训练 $K,Q\in\mathbb R^{d\times d_e}$；**指数损失**；对 $K$、$Q$ 分别做**梯度流**。
- **假设**
  - A1（可分性）：最优 token 唯一，存在 $W^*$ 使 $(x_{i,opt}-x_{il})^\top W^*z_i\ge1$；
  - A2：每个样本的非最优 token 得分相同（作者称可放宽到小扰动）；
  - A3：初始损失有上界；
  - A4（一般矩阵情形）：各样本的最优 token 互相正交，query 也互相正交；每个 query 的绝对值方向平行于本样本的最优 token；非最优 token 成对，差与最优 token 正交、和沿最优 token。
- **初值**
  - 对角情形：$K=\mathrm{diag}(\xi_k)$，$Q=\mathrm{diag}(\xi_q)$，$\beta(0)=0$，$\xi_k(0)\odot\xi_q(0)=0$，$\xi_k^{\odot2}+\xi_q^{\odot2}=2\omega_0^{\odot2}$。这是一种平衡初值。
  - 一般情形要求"对齐性质"：$K(0)=U_K\Lambda_K(0)V^\top$，$Q(0)=U_Q\Lambda_Q(0)V^\top$。Lemma 5.1 证明该性质沿流保持。
  - 两种情形都要求 $d_e\ge d$。
- **结论**
  - Thm 4.1（对角）与 Thm 5.1（一般）：**若**间隔归一化方向的极限存在，则它是核范数 SVM 的**全局**最优解；对角情形化为 $\ell_1$-SVM。
  - **极限存在是假设，不是结论**。证明用近似 KKT（Dutta et al. 2013）。
  - 不比较泛化（列为未来工作），不讨论对称/反对称部分。
- **关系**
  - L1a 部分覆盖。结构上，$(x_{opt}-x_l)^\top Wz$ 与本文的 $\langle z_q(z_q-z_n)^\top,G\rangle$ 同型；A4(ii) 的"query 平行于最优 token"对应本文的自检索（正键＝query）。
  - 但本文设定不满足 A4(i)（8 位符号向量不正交），随机初值也不满足对齐性质。所以 Sheen 只能作为"结论形态"引用，严格依据应是 S2、S3 加上 X101 的数值证书。
  - L5 部分覆盖。

**S6 · Huang, Zhu, Guo, Jiao, Sojoudi, Jordan, Russell, Mei 2025**，"Generalization or Hallucination? Understanding out-of-context reasoning in transformers"，NeurIPS 2025，arXiv 2506.10887（v4，2026-02）。读：章（HTML v4 约 200k/222k 字符）。
- **模型与训练**：单层单头、只有注意力的 transformer；比较分解的 $(W_O,W_V)$ 与合并的 $W_{OV}$。交叉熵损失；梯度流，或小步长 GD。
- **假设**：Assumption 1 为局部 Lipschitz 加可分性，即某时刻训练损失 < 1；文中说 $d,d_h\ge3$ 时成立。
- **Thm 1**
  - 分解模型：$\theta/\|\theta\|$ 的极限点沿着"对 $(W_O,W_V)$ 施加 Frobenius 惩罚的最大间隔问题"的 KKT 点；Lemma 1 把它等价为 $W_{OV}$ 上的核范数 SVM。
  - 二分类的全局收敛引用 Vardi 等；多类情形"猜想"成立。
  - 合并模型：收敛到 Frobenius SVM 的全局最小。
- **Thm 2**（附录 Thm 4/6，要求 $n>1$）
  - 分解模型在测试蕴含上的间隔 $h\ge\min\{\sqrt{m_{train}/m_{test}},1\}>0$；
  - 合并模型的测试间隔**恰为 0**；
  - 作者的解释：Frobenius 范数让尽可能多的元素为 0，核范数不这样。
- **Thm 3**：可训练的 $W_{KQ}$（合并）下测试损失 $\ge\log|A_2|$。分解的 $W_{KQ}$ 留作未来工作。
- 全部结论都在主阶极限方向上；所读部分没有反向或转置分析。
- **关系**
  - L1a 覆盖。
  - **L1c 不同（方向相反）**：这里核范数泛化更好。
  - L3 不同：主阶，不涉及次主阶。
  - L5 覆盖：最近邻。

**S7 · Ma, Huang, Zhu, Sojoudi 2026**，"Breaking the reversal curse in autoregressive language models via identity bridge"，arXiv 2602.02470（v2，2026-05-31）。读：章（HTML v2 前 100k/122k，正文与定理陈述齐全；附录证明后段未读）。
- **设定**
  - 单层 decoder。Assumption 3.1 把 $W_{KQ}$ **固定为 0**，于是注意力对 $s$、$r$ 各取 1/2；要求 $d_h\ge d$。
  - 可训练的是分解的 $(W_O,W_V)$。
  - 实体是 one-hot；$z_{r^-}=-z_{r^+}$；恒等关系的嵌入为 0。
  - 交叉熵损失；梯度流或小步长 GD。
- **结论**
  - Lemma 3.2（即 Huang Thm 1）：极限点沿核范数 SVM 的 KKT 点。
  - **Thm 3.3**：只有正向数据，$N\ge2$，**假设 SVM 解唯一**，则所有反向间隔 $=0$。
  - **Thm 3.4**：加入恒等数据（A→A）且解唯一，则所有反向间隔 $>0$。
  - 机制：恒等数据迫使两个对角块为正，核范数最小化把右上（反向）块推为正。
  - 结论在主阶极限上，持续存在，没有给出速率；没有并列比较分解与合并。
- **关系**
  - L5 覆盖。
  - L1b 不同：它**假设**核范数解唯一，而 L1b 的要点恰是沿 $S$ 的非唯一性。
  - L3 不同但相容：Thm 3.3 说只有正向信息时主阶反向间隔为 0。这支持"本文的反向项不在主阶，只能是次主阶"的读法。
  - 注意它分解的是 OV，不是 QK。

**S8 · Zhu, Huang, Zhang, Jordan, Jiao, Tian, Russell 2024**，"Towards a theoretical understanding of the 'reversal curse' via training dynamics"，NeurIPS 2024，arXiv 2405.04669（v2）。读：章（前 100k）。
- **陈述与条件**
  - 双线性模型 logits $=x^\top\Theta y$，**直接训练** $\Theta\in\mathbb R^{d\times d}$；交叉熵；梯度流；小高斯初值或预训练初值；嵌入 i.i.d. $N(0,I_d/d)$，$d\ge\mathrm{poly}(n,m,1/\varepsilon,\log1/\delta)$。
  - Thm 1–2：训练损失趋于 0，而反向损失 $\ge C$。机制：训练 (x,y) 增大 $\Theta_{ij}$，不增大 $\Theta_{ji}$。
  - 引言第一条贡献的原句片段："might be related to some extent due to reparameterization, their correlation is weak"。文中没有对双线性模型做因子化分析。
- **关系**
  - L3 部分覆盖：这是对"弱相关"的定性表述。本文的 C6 可视为它在一个可解模型中的首个定量形式，$\frac{4\lambda}{5\alpha}$ 且衰减。
  - L5 部分覆盖。

### 3.2 B 组：泛化比较与平坦几何（L1b、L1c）

**S9 · Woodworth, Gunasekar, Lee, Moroshko, Savarese, Golan, Soudry, Srebro 2020**，"Kernel and rich regimes in overparametrized models"，COLT 2020，arXiv 2002.09277。读：全（pdftotext 抽取 §3 与 §5 相关段）。
- **陈述与条件**
  - Thm 1：对角 $D=2$ 模型，平方损失，插值，初值形状 $w_0$ 非均匀。极限为 $\arg\min Q_{\alpha,w_0}(\beta)$（约束 $X\beta=y$）。
    - $\alpha\to\infty$：按 $\mathrm{diag}(1/w_0^2)$ 加权的二次范数；
    - $\alpha\to0$：$\frac1{\log(1/\alpha^2)}Q=\|\beta\|_1+O(1/\log(1/\alpha^2))$。
    - 原文："the specifics of the initialization, $w_0$, therefore affect the implicit bias in the kernel regime (and in the intermediate regime) but not in the rich limit"。
  - §5 Thm 4：宽并行矩阵分解，测量矩阵可交换。隐式偏好是谱上的 $Q_\mu$：$\mu$ 小时近似迹范数，$\mu$ 大时近似 Frobenius。
  - 矩阵补全（测量不可交换，只有实验）：秩 r 目标时，最小核范数在 $N=\tilde\Omega(d^{1.2}r)$ 下恢复；核区（隐式 Frobenius）要到 $N=\Omega(d^2)$。
- **关系**
  - L1c 不同：低秩目标下核范数更好。
  - L2 部分覆盖：$D=2$ 时初值形状的记忆只以 $1/\log(1/\alpha^2)$ 的速度消失。这与"L=2 冻结、只对数级消除"的读法一致（审阅推导），但它是回归、对角、可交换的情形。

**S10 · Salakhutdinov & Srebro 2010**，"Collaborative filtering in a non-uniform world: learning with the weighted trace norm"，NeurIPS 2010，arXiv 1002.2780。读：摘。
- **陈述**：迹范数正则的矩阵补全在非均匀采样下"can be significantly hurt"；加权迹范数能修复。
- **关系**：L1c 部分覆盖。这是迹范数泛化变差的已知例子，但它是显式正则，机制是采样权重，不是 PSD 面平坦。

**S11 · Jain, Mason, Nowak 2017**，"Learning low-dimensional metrics"，NeurIPS 2017，arXiv 1709.06171（作者顺序依来源而异）。读：章。
- **陈述与条件**
  - 三元组比较：标签是 $\mathrm{sign}(d_K(x_i,x_j)-d_K(x_i,x_k))$，$K\succeq0$，损失为 $\langle M_t,K\rangle$ 的 hinge 或 logistic。
  - 估计器：核范数约束的 ERM，加上 PSD 与 $\max_t\langle M_t,K\rangle\le\gamma$；另有 $\ell_{1,2}$ 约束版本。
  - Thm 2.1 给出上界，Thm 2.3 给出 $\ell_{1,2}$ 球上的 minimax 下界。没有 Frobenius 约束的估计器。
  - Lemma 2.2 的证明用到"PSD 上 $\mathrm{Trace}=\|K\|_*$"。
- **关系**
  - 设定（成对比较、二次型）最接近本文，但它是显式正则，且 $K$ 按构造对称，不存在"对称漂移"问题。
  - L1b 部分覆盖（PSD 上核范数＝迹）；L1c 不同（结论是核范数更可取）。

**S12 · Braun, Hashimoto, Imaizumi 2026**，"Overfitting of spectral gradient descent: how matrix geometry shapes generalization and implicit bias"，arXiv 2609.32270（2026-09）。读：章（前 100k）。
- **陈述与条件**
  - 矩阵分类 $X_i=y_iS+Z_i$（低秩信号加秩一捷径），带标签噪声；线性 $f_W=\langle W,X\rangle$；指数损失。
  - 比较 GD（Frobenius 最大间隔）与 SpecGD（梯度取极分解因子，谱范数最大间隔）。
  - 谱范数最大间隔问题"need not have a unique optimizer"：精确正交时对偶目标 $\|Z(\alpha)\|_1\equiv1$ 平坦，方向由对偶动力学决定；随机近正交带来 $O(1/D)$ 曲率，恢复唯一性。
  - 捷径集中时 SpecGD 泛化更好，捷径分散时 GD 更好（Thm 1–2、Cor 1–2、表 1）。
- **关系**：L1b、L1c 部分覆盖，属于同族机制：非严格凸几何 → 最大间隔解非唯一 → 由动力学或样本决定 → 泛化优劣随数据几何翻转。差别有四点：优化器（SpecGD 而不是因子化 GD）、范数（谱范数，核范数只出现在对偶里）、没有 PSD 或对称结构、带标签噪声。

**S13 · Slawski, Li, Hein 2015**，"Regularization-free estimation in trace regression with symmetric positive semidefinite matrices"，arXiv 1504.06305。读：摘。
- **陈述**：目标为对称 PSD、设计满足一定条件时，只加 PSD 约束的最小二乘可以与调好参数的核范数正则方法相当。
- **关系**：L1b 部分覆盖，是互补视角：在 PSD 锥上，PSD 约束本身承担了全部正则，迹惩罚不再偏好任何形状。他们研究的是回归加有利设计，不是有限样本最大间隔。

### 3.3 C 组：小初值早期动力学与深度律（L2）

**S14 · Saxe, McClelland, Ganguli 2014**，"Exact solutions to the nonlinear dynamics of learning in deep linear neural networks"，ICLR 2014，arXiv 1312.6120。读：章（§1.3、§2、附录 A/B）。
- **陈述与条件**
  - 白化输入、解耦（任务对齐）初值时，三层网络每个模式满足 $\tau\dot u=2u(s-u)$，解为 S 形（Eq. 12）。学习时间约 $(\tau/s)\ln(s/u_0)$，初值只以对数方式进入。
  - $N_l$ 层、各层相等时：$\tau\dot u=(N_l-1)u^{2-2/(N_l-1)}(s-u)$（Eq. 15）；深网络相对浅网络的延迟 $\propto1/u_0$（Eq. 45）。
  - 随机初值时各模式相互竞争，S 形近似仍然大致成立；**没有讨论初值的模式间差异是被保留还是被放大**。
- **关系**：L2 部分覆盖。标量模式律已经蕴含"L=2 对初值是对数敏感，L≥3 是幂律敏感"，但它的表述是任务对齐模式的学习时间，不是各向同性梯度下随机初值的各向异性。

**S15 · Arora, Cohen, Hu, Luo 2019**，"Implicit regularization in deep matrix factorization"，NeurIPS 2019，arXiv 1905.13655。读：章（Thm 3、Eq. 11 的示例）。
- **陈述与条件**
  - Thm 3（梯度流，**平衡初值**，任意解析损失）：$\dot\sigma_r=-N(\sigma_r^2)^{1-1/N}\langle\nabla\ell(W),u_rv_r^\top\rangle$。
  - 原文要点：这一因子"enhance movement of large singular values, attenuate small"，深度越大，奇异值间隙越大。
  - Eq. 11 示例（单测量、平方损失）：$N=1$ 线性，$N=2$ 幂律，$N\ge3$ 趋于渐近线。
- **关系**：L2 部分覆盖。（审阅推导）若各 $r$ 的 $\langle-\nabla\ell,u_rv_r^\top\rangle$ 相同（$F\propto I$ 且 $G$ 对称），则 $\dot\sigma=Nf\sigma^{2-2/N}$：
  - $N=1$：差值守恒，相对偏差 $\propto1/\alpha$；
  - $N=2$：比值守恒，即冻结；
  - $N\ge3$：$\sigma^{-(1-2/N)}$ 的差值守恒，相对偏差 $\propto\alpha^{1-2/N}$。

  这就是 L2 深度律的一行推导；在所读部分，原文没有写出这一推论。注意：随机小初值不严格平衡。不平衡量 $O(\sigma_0^2)$ 守恒（Du 2018），G 增长后可忽略，但早期阶段需要单独处理。

**S16 · Stöger & Soltanolkotabi 2021**，"Small random initialization is akin to spectral learning"，NeurIPS 2021，arXiv 2106.15013。读：全（pdftotext：Thm 3.3、§5.2）。
- **陈述与条件**
  - 对称 PSD 矩阵感知 $\bar U\mapsto\mathcal A(\bar U\bar U^\top)$。
  - 条件：GD 步长 $\mu\le c\kappa^{-4}\|X\|^{-2}$；初值 $U_0=\alpha U$，$U$ 的元素 i.i.d. $N(0,1/r)$；秩 $2r^*+1$ 的 RIP，$\delta\le c\kappa^{-4}r^{*-1/2}$；κ 为低秩真值 $X$ 的条件数。
  - §5.2 Eq. 11：$U_t\approx(\mathrm{Id}+\mu\mathcal A^*\mathcal A(XX^\top))^tU_0$，即幂迭代。$U_tU_t^\top$ 前 $r^*$ 个特征向量与 $\mathcal A^*\mathcal A(XX^\top)$ 的对齐。
- **关系**：L2 部分覆盖。（审阅推导）若 $\mathcal A^*\mathcal A(XX^\top)\propto\mathrm{Id}$，Eq. 11 给出 $U_t\approx(1+\mu c)^tU_0$，Gram 被整体放大、形状不变，正是"冻结"。原文的保证针对有信号子空间的低秩目标，没有讨论各向同性情形。

**S17 · Soltanolkotabi, Stöger, Xie 2023**，"Implicit balancing and regularization: generalization and convergence guarantees for overparameterized asymmetric matrix sensing"，COLT 2023，arXiv 2303.14244。读：章（前 100k，§6.2、§6.4.1、Lemma 6.8）。
- **陈述与条件**
  - 非对称 $VW^\top$，两个因子都用小高斯初值。
  - 取 $Z=[V;W]/\sqrt2$，$\tilde Z=[V;-W]/\sqrt2$，$\mathrm{sym}(X)=\begin{pmatrix}0&X\\X^\top&0\end{pmatrix}$。
  - 第一阶段：$Z_t\approx(\mathrm{Id}+\mu\mathcal B^*\mathcal B(\mathrm{sym}X))^tZ_0$，$\tilde Z_t\approx(\mathrm{Id}-\mu\cdots)^t\tilde Z_0$。
  - 不平衡量 $\tilde Z^\top Z\propto V^\top V-W^\top W$ 的增长受控（Lemma 6.8）。
  - RIP 阶 $2r+1$，$\delta\le c/(\kappa^3\sqrt r)$；相对误差 $\lesssim\alpha^{3/5}$。
- **关系**：L2 部分覆盖。这正是 L2 机制的非对称版本：$X\propto I$ 时沿 $[e;e]$（即 $U+V$）增长，于是放大的是 $(U_0+V_0)^\top(U_0+V_0)$。原文没有讨论各向同性情形。

**S18 · Atanasov, Bordelon, Pehlevan 2022**，"Neural networks as kernel learners: the silent alignment effect"，ICLR 2022，arXiv 2111.00034。读：全（pdftotext 抽取 §3–§4 相关段）。
- **陈述与条件**
  - 齐次网络，小初值，**白化数据**：核在损失几乎不动时先完成特征结构的对齐，之后只变尺度。
  - 两层线性网络：核获得秩一修正 $\beta\beta^\top$；小初值下假设平衡 $aa^\top-WW^\top=0$，并忽略 $O(\sigma^2)$ 的初始权重。
  - 深网络：$\dot c=c^{2-2/L}(s-c)$。
  - 各向异性数据破坏静默对齐。
- **关系**：L2 不同，是相反的极端。那里有结构的目标定义了对齐方向，初值结构被忽略或洗掉；L2 中 $F(0)\propto I$ 没有优选方向，没有东西去洗掉初值 Gram。两者给出相同的深度指数。

**S19 · Jacot, Ged, Şimşek, Hongler, Gabriel 2021**，"Saddle-to-saddle dynamics in deep linear networks: small initialization training, symmetry, and sparsity"，arXiv 2106.15933。读：章（Thm 2、§5.1、§5.5）。
- **陈述与条件**
  - 深线性网络，梯度流，一般凸代价 $C$（0 不是全局最小），小初值。
  - Thm 2：从原点逃逸沿 $\nabla C(0)$ 最大奇异对 $(u_1,v_1)$ 的秩一路径。**假设最大奇异值重数为 1**；$L\le3$ 时以概率 1 成立，$L>3$ 时概率 $\ge1/2$。
  - §5.1：逃逸时间对浅网络是 $-\log\alpha$ 量级，对 $L>2$ 是 $\alpha^{-(L-2)}$。
- **关系**：L2 部分覆盖。$F(0)\propto I$ 正是 Thm 2 排除的最大重数情形。逃逸时间的三分法与 L2 的深度律对应。

**S20 · Jin, Li, Lyu, Du, Lee 2023**，"Understanding incremental learning of gradient descent: a fine-grained analysis of matrix sensing"，ICML 2023，arXiv 2301.11500。读：章（前 100k）。
- **陈述与条件**：对称 PSD 矩阵感知，小初值 GD；Thm 4.1 按秩依次学到最优秩 s 解。原文："For simplicity, we only consider the case where $Z^*$ has distinct singular values"；界对 $\kappa=\sigma_1^2/\min_s(\sigma_s^2-\sigma_{s+1}^2)$ 呈多项式依赖。没有讨论退化情形。
- **关系**：L2 不同，退化情形被排除。

**S21 · Gidel, Bach, Lacoste-Julien 2019**，NeurIPS 2019，arXiv 1904.13262。读：摘。
- **陈述**：两层线性网络，最小二乘，初值趋于 0，小步长，依次学到秩递增的降秩回归解；依赖可交换性假设。
- **关系**：L2 不同。

**S22 · Pesme & Flammarion 2023**，"Saddle-to-saddle dynamics in diagonal linear networks"，arXiv 2304.00488（索引页未列会议）。读：摘。
- **陈述**：对角线性网络，梯度流，初值趋于 0，在鞍点之间跳跃直到最小 $\ell_1$ 解，过程类似 LARS。
- **关系**：L2 不同（对角模型，均匀初值）。

**S23 · Azulay, Moroshko, Nacson, Woodworth, Srebro, Globerson, Soudry 2021**，"On the implicit bias of initialization shape: beyond infinitesimal mirror descent"，ICML 2021，arXiv 2102.09769。读：章（前 100k）。
- **陈述与条件**
  - 平方损失，插值。
  - Thm 1（对角 $\tilde w=u_+\circ v_+-u_-\circ v_-$）：极限极小化 $Q_k$，$k_i$ 由逐坐标的尺度 $\alpha_i$ 与形状 $s_i$（$|v|/|u|$ 的平衡比）决定。
  - 单神经元全连接见 Thm 2；多神经元、无穷小初值时为最小 $\ell_2$（Thm 3）。
  - 没有推导分类情形（脚注说可按 Moroshko 的思路推广）。
- **关系**：L2 部分覆盖：初值的逐坐标结构保留在隐式偏好中。但这是回归、对角的情形，不是矩阵分解中各向同性梯度下的 Gram 冻结。

**S24 · Min, Tarmoun, Vidal, Mallada 2021**，ICML 2021，arXiv 2105.06351。读：摘。
- **陈述**：两层线性回归中，收敛速率由初值的不平衡度与间隔决定；恰当的初值把动力学限制在一个不变集内，从而得到最小范数解。
- **关系**：L2 不同。

**S25 · Moroshko, Woodworth, Gunasekar, Lee, Srebro, Soudry 2020**，"Implicit bias in deep linear classification: initialization scale vs training accuracy"，NeurIPS 2020，arXiv 2007.06738。读：章（前 100k）。
- **陈述与条件**
  - 深度 D 的对角网络 $\langle u_+^D-u_-^D,x\rangle$，初值 $u(0)=\alpha\mathbf 1$；指数损失，可分，梯度流，训练到损失 ε 时停止。
  - Thm 4：若 $\varepsilon=\exp(-o(\alpha^D))$，结果是 $\ell_2$ 最大间隔（核区）。
  - Thm 6：若 $\alpha^D/\log(1/\varepsilon)\to\mu$，结果是 $\arg\min Q^D_\mu$。
  - Thm 7：若 $\varepsilon=\exp(-\omega(\alpha^D))$，结果是 $\ell_1$（$D=2$）。
  - 没有给出显式的 $1/\log t$ 修正定理，也不比较直接参数化。
- **关系**
  - L3 部分覆盖：这是找到的唯一一个"因子化分类模型的偏好按 $\alpha^D/\log(1/\varepsilon)$ 偏离极限"的结果，属于 $1/\log$ 型修正，但来源是初值尺度记忆。
  - L2 部分覆盖：只有均匀初值，不涉及各向异性。

**S26 · Dai, Karzand, Srebro 2021**，"Representation costs of linear neural networks: analysis and design"，NeurIPS 2021（proceedings，未找到 arXiv）。读：全（pdftotext：Thm 1 与相关工作段）。
- **陈述与条件**：Thm 1：各层宽度 $\ge\min(m,n)$ 时，深度 d 全连接线性网络的表示代价为 $R(\beta)=d\sum_i\sigma_i^{2/d}$，即 Schatten-$2/d$ 拟范数；单输出时退化为 $\ell_2$。相关工作段转述：线性卷积网络是 Fourier 域上的 Schatten-$2/d$（Gunasekar 2018，本次未读）。
- **关系**
  - L2 覆盖"Schatten-$2/L$ 几何"这一部分。与 S3 合起来：深度 L 的因子化在指数损失下收敛到 Schatten-$2/L$ 最大间隔的 KKT 点。
  - L1a 部分覆盖：$d=2$ 时就是核范数。

**S27 · Dominé et al. 2025**，"From lazy to rich: exact learning dynamics in deep linear networks"，arXiv 2409.14623（03 记为 ICLR 2025）。读：摘 + 03。
- **陈述**：给出 λ-平衡初值下的精确解。
- **关系**：L2 不同，是结构化的平衡初值，不是随机各向异性初值。

**S28 · Varre, Vladarean, Pillaud-Vivien, Flammarion 2023**，"On the spectral bias of two-layer linear networks"，NeurIPS 2023。读：摘（PDF 首页）。
- **陈述**：两层线性网络，梯度流，平方损失。对一种特定的初值形状给出变分刻画；小初值时隐层偏向低秩；给出奇异值的隐藏镜像流。
- **关系**：L2 不同。

**S29 · Zhang, Singh, Latham, Saxe 2025**，"Training dynamics of in-context learning in linear attention"，arXiv 2501.16265（03 记为 ICML 2025）。读：摘。
- **陈述**：合并 KQ 时动力学有两个不动点，损失一次突降；分离的 K、Q 有指数多个不动点，出现鞍点到鞍点的动力学，在上下文中实现主成分数递增的 PCR。
- **关系**：L2 不同（因子化通过鞍点结构改变动力学，与初值 Gram 无关）；L5 部分覆盖（注意力中 KQ 分解对合并）。

### 3.4 D 组：方向收敛速率与残差（L3）

**S30 · Nacson, Lee, Gunasekar, Savarese, Srebro, Soudry 2019**，"Convergence of gradient descent on separable data"，AISTATS 2019，arXiv 1803.01905。读：章（ar5iv 前后两段）。
- **陈述与条件**
  - Thm 2：深度 L 线性网络；几乎所有可分数据与初值，步长有界；损失尾满足 $\ell'(u)=-\exp(-f(u))$。**以下作为假设**：损失趋于 0；权重与端到端预测器按方向收敛；梯度按方向收敛。结论：极限是 $\ell_2$ 最大间隔方向。
  - Thm 4：间隔差为 $O(1/g(t))$，其中 $\dot g=-\ell'(g)g^{2(1-1/L)}$。Remark 6：指数损失下，任意深度都有 $g=\log t+o(\log t)$，"depth effect will become negligible"。
  - 附录 E Thm 9：$w=\tilde g\hat w+\rho$，$\rho=o(\tilde g)$，$\rho^\top\hat w=0$；在"支持向量张成数据"的附加条件下，$\rho$ 的某一投影分量为 $O(1)$。投影的确切定义经工具转述，未逐字核实。**极限未刻画。**
  - Thm 10 只适用于 L=1。
- **关系**：L3 部分覆盖，是最接近的已有结果：深线性网络残差有界，但没有极限、没有速率，也不比较参数化。Remark 6 说深度效应在间隔速率中可忽略，与"效应在次主阶"相符。

**S31 · Ji & Telgarsky 2019**，"Gradient descent aligns the layers of deep linear networks"，ICLR 2019，arXiv 1810.02032。读：章（前 100k）。
- **陈述与条件**
  - 梯度流，严格递减损失，初值风险 $\le\ell(0)$ 且不是临界点。
  - Thm 2.2：风险趋于 0，各层趋于秩一并相邻对齐。
  - 加上支持向量张成假设（2.7），在指数或 logistic 损失下：Thm 2.8 给出端到端预测器 → 最大间隔 $\bar u$。GD 版本是 Thm 3.6/3.7（自适应步长）。
  - **没有速率**，原文："This paper only proves asymptotic convergence"。初值影响进入 Lemma 2.6 的常数 D，范数变大后"negligible"。
- **关系**
  - L1a 部分覆盖：向量输出的深线性网络收敛到 $\ell_2$。
  - L3 不同：没有速率。
  - L2 部分覆盖：初值影响渐近可忽略，与稀释的方向一致，但没有定量。

**S32 · Ji & Telgarsky 2021**，"Characterizing the implicit bias via a primal-dual analysis"，ALT 2021，arXiv 1906.04540。读：片（检索得到的摘要）。
- **陈述**：指数损失加常数步长时，方向以 $O(\ln n/\ln t)$ 收敛到 $\ell_2$ 最大间隔，并且在 n、t 上都是紧的；激进步长可以达到 $O(1/t)$。
- **关系**：L3 部分覆盖，只涉及主阶速率与线性模型。

**S33 · Ji & Telgarsky 2019**，"The implicit bias of gradient descent on nonseparable data"，COLT 2019（arXiv 标题为 "Risk and parameter convergence of logistic regression"，1803.07300）。读：摘。
- **陈述**：一般数据（可能不可分）上的 logistic GD，迭代沿唯一一条射线：方向是最大可分子集的最大间隔预测器，偏移是其余数据上风险的有界最优；方向速率 $O(\ln\ln t/\ln t)$，偏移以 $O(\ln^2t/\sqrt t)$ 恢复。
- **关系**：L3 部分覆盖，只能作类比。它说明线性模型的"偏移"可以按 t 的多项式速率收敛，与本文直接流 $e^{-3\alpha/8}$（随 t 多项式衰减）同类；但这里的偏移对应不可分部分，不是 Soudry 意义下支持向量张成空间内的 $\tilde w$。

**S34 · Nacson, Gunasekar, Lee, Srebro, Soudry 2019**，"Lexicographic and depth-sensitive margins in homogeneous and non-homogeneous deep models"，ICML 2019，arXiv 1905.07325。读：摘 + 03。
- **陈述**：齐次模型下的字典序最大间隔（无穷小正则化与 GD 的条件）。03 的审阅核对：本模型的因子化流**不**收敛到字典序解，$b_\infty$ 依赖初值。
- **关系**：L1b 部分覆盖（非唯一解集内的打破平局）；L3 部分覆盖。

**S35 · Ji, Dudík, Schapire, Telgarsky 2020**，"Gradient descent follows the regularization path for general losses"，COLT 2020，arXiv 2006.11226。读：片。
- **陈述**：线性预测器、凸且严格递减的损失：只要 GD 路径或 $\ell_2$ 正则化路径之一按方向收敛，两者收敛到同一方向。
- **关系**：L3 部分覆盖，并提示一个可检验的桥（见 §4.3）：因子化的正则化路径就是 Tarzanagh 的 KQ-RP，即核范数球。

**S36 · Li, Wang, Lee, Arora 2022**，"Implicit bias of gradient descent on reparametrized models"，NeurIPS 2022，arXiv 2207.04036。读：03。
- **陈述**：不可交换的重参数化（包括 $UV^\top$）不能写成镜像流。
- **关系**：L3 部分覆盖。它解释了为什么没有静态势函数能预言次主阶项，因而需要动力学分析。

**S37 · Lyu, Jin, Li, Du, Lee, Hu 2024**，"Dichotomy of early and late phase implicit biases can provably induce grokking"，ICLR 2024，arXiv 2311.18817。读：摘。
- **陈述**：大初值加小权重衰减时，齐次网络早期停在核预测器，后期急剧转向最小范数或最大间隔解。
- **关系**：L3 不同：涉及偏好的时间尺度分离，但机制是权重衰减驱动的核区到 rich 区转变。

### 3.5 E 组：随机锥与样本量阈值（L4）

**S38 · Wendel 1962**，"A problem in geometric probability"，Math. Scand. 11:109–111，doi:10.7146/math.scand.a-10655。读：转（Wikipedia 条目与 S41 的 Eq. 1）。
- **陈述与条件**：设 $X\overset d=-X$，且 $X_1,\dots,X_d$ 几乎必然线性无关。则 $P(0\in\mathrm{conv}\{X_1..X_n\})=1-2^{-(n-1)}\sum_{i=0}^{d-1}\binom{n-1}{i}$，因而 $N(0)=2d$。
- **关系**：L4 部分覆盖：给出概率公式与 2d 阈值。前提是对称性，而结构化的"最难比较"未必满足。

**S39 · Cover 1965**，IEEE Trans. Electronic Computers（函数计数定理）。读：转（S43 §1.3）。
- **陈述**：零信号情形下，$\kappa=p/n<1/2$ 时数据（几乎必然）重叠，$\kappa>1/2$ 时可分。
- **关系**：L4 部分覆盖：给出可分性阈值，但对应的事件不同。

**S40 · Wagner & Welzl 2001**，"A continuous analogue of the Upper Bound Theorem"，Discrete Comput. Geom. 26:205–219。读：转（S41 Thm 6）。
- **陈述与条件**：分布绝对连续时，对 $n\ge d+1$ 有 $p_n\le$ Wendel 的右端，当且仅当分布平衡（对所有单位向量 c，$P(\langle c,X\rangle\le0)=1/2$）时取等。
- **关系**：L4 部分覆盖：在绝对连续分布中，Wendel 的 2d 是**最乐观**的阈值，不平衡的分布需要更多样本。

**S41 · Hayakawa, Lyons, Oberhauser 2021**，"Estimating the probability that a given vector is in the convex hull of a random sample"，arXiv 2101.04250（v2）。读：全（pdftotext：§1、Thm 6、Thm 8、Thm 14、Thm 16）。
- **定义**：$p_{n,X}(\theta)=P(\theta\in\mathrm{conv}\{X_1..X_n\})$；$N_X(\theta)=\inf\{n:p\ge1/2\}$；Tukey 深度 $\alpha_X(\theta)=\inf_cP(\langle c,X-\theta\rangle\le0)$。
- **陈述与条件**
  - Thm 16（**任意**分布，含离散分布）：$\frac1{2\alpha_X}\le N_X\le\frac{3d}{\alpha_X}$。
  - Thm 14：$n\ge3d/\alpha^\varepsilon_X$ 时，$p^\varepsilon_n>1-2^{-d}$（ε 松弛版本）。
  - Thm 8：若 $p_{d,X}=0$（绝对连续分布与"usual empirical measures"都满足），Wendel 的右端是上界，并有若干单调性不等式。
  - 动机之一就是离散测度的约化（cubature）。
- **关系**：L4 部分覆盖，但作为工具是完整的。把锥条件化归为凸包条件以后（§4.4，审阅推导），它直接给出 Q101(b) 阈值的严格双侧界。它与最大间隔本身无关。

**S42 · Amelunxen, Lotz, McCoy, Tropp 2014**，"Living on the edge: phase transitions in convex programs with random data"，Inf. Inference 3(3)，arXiv 1303.6672。读：摘。
- **陈述**：用统计维数 $\delta(C)$ 与近似运动学公式刻画相变：随机旋转的锥与固定锥非平凡相交，当且仅当两者统计维数之和超过环境维数（相变尖锐）。应用包括线性逆问题、去混合与锥规划。
- **关系**：L4 部分覆盖。它需要旋转不变的随机性，而本文的比较矩阵是离散、结构化的，不能直接套用。

**S43 · Candès & Sur 2020**，"The phase transition for the existence of the maximum likelihood estimate in high-dimensional logistic regression"，Ann. Statist. 48(1)，arXiv 1804.09753。读：章（§1.3、§2.2、§3.3）。
- **陈述与条件**
  - 高斯协变量、$p/n\to\kappa$ 时，MLE 存在当且仅当 $\kappa<h_{MLE}(\beta_0,\gamma_0)$。
  - 零信号时 $h_{MLE}(0,0)=1/2$，原文："recovers and extends Cover's result"。
  - 证明用近似运动学公式（Amelunxen Thm I）与统计维数（Lemma 3、Thm 3）。
- **关系**：L4 部分覆盖。这是把 Cover/Amelunxen 用于 logistic 样本量阈值的标准例子，但对应的事件是"分离器是否存在"，不是"两种隐式偏好的解重合"。

**S44 · Hsu, Muthukumar, Xu 2021**，"On the proliferation of support vectors in high dimensions"，AISTATS 2021，arXiv 2009.10670；**Muthukumar, Narang, Subramanian, Belkin, Hsu, Sahai 2021**，JMLR，arXiv 2005.08054。读：片。
- **陈述**：有效过参数化足够大时（如各向同性高斯下 $d\gtrsim n\log n$），所有训练点都是支持向量，硬间隔 SVM 等于最小范数插值。
- **关系**：L4 不同。它也给出"最大间隔解退化为更简单的解"的阈值，但发生在样本少的一侧，事件也不同。

### 3.6 F 组：其他近邻（L5）

**S45 · Jeon, Shin, Kim, Lee, No 2026**，"A theoretical analysis of why masked diffusion models mitigate the reversal curse"，arXiv 2602.02133（v3，2026-10）。读：摘。
- **陈述**：在掩码扩散模型中，正向与反向条件分布之间存在参数层面的耦合：共享参数存储 token 对证据，query/key 负责路由；正向训练在一阶上降低反向损失（单层模型中证明）。
- **关系**：L5、L3 不同：耦合来自共享存储，是一阶效应，不是因子化带来的次主阶项。

**S46 · Vashisht & Ramaswamy 2026**，"Faster query-key learning sharpens attention in self-attention models"，ICML 2026（海报页 https://icml.cc/virtual/2026/poster/60639）。读：摘。
- **陈述**：比较 QK/OV 电路的合并与分解；梯度流分析表明，分解等价于隐式地重标两个电路的学习率，参数沿直线运动；QK 学得越快，注意力越尖锐。摘要不涉及对称或转置部分。
- **关系**：L5、L2、L1a 不同：因子化被理解为学习率重标。

### 3.7 沿用 03 的工具类来源（本次未重读）

Arora, Cohen, Hazan 2018（arXiv 1802.06509，Thm 1，端到端预条件）；Du, Hu, Lee 2018（arXiv 1806.00900，Thm 2.2，平衡量守恒）；Saponati et al. 2025（arXiv 2502.10927，目标导致的 QK 对称性）；Cabannes, Simsek, Bietti 2024（arXiv 2402.18724）；Ji & Telgarsky 2020（arXiv 2006.06657，方向收敛与对齐）；Kunin et al. 2024（arXiv 2406.06158）；Marcotte, Gribonval, Peyré 2023。它们与 L1–L5 的关系已在 03 §3.1–3.4 写明，本报告不改动这些结论。

## 4. 分条结论与建议写法

### 4.1 L1

- **已知（给出处）**
  - (a) 部分：因子化收敛到核范数最大间隔的驻点或 KKT 点（S2 Thm 7 + Remark 2；S3），直接参数化收敛到 Frobenius（S1）。注意力语境中的实例有 S4（正则化路径）、S5（强假设下的梯度流）、S6（KKT）。
  - "$\|G\|_*\ge\operatorname{tr}G$，当且仅当 $G$ 对称 PSD 时取等"是教科书事实。（审阅推导）由 $\|G\|_*=\max_{\|Q\|_{op}\le1}\langle Q,G\rangle\ge\langle I,G\rangle$ 立得。S2、S11 都用过它。
- **近邻但条件不同**
  - 非唯一性：S4 §5.4 泛泛提到解集非单点；S12 的"对偶平坦 → 非唯一 → 动力学选择"属同族机制，但用的是谱范数几何；S7 直接假设解唯一。
  - 泛化比较：S6、S7、S9、S11 都显示核范数（或因子化）在低秩目标、或耦合与测试任务对齐时**更好**；S10 给出迹范数变差的例子，但机制是非均匀采样，且是显式正则。
- **在检索范围内未见先例**
  - 局部展开 $\|cI+S+A\|_*=8c+\sum_{i<j}2\tilde A_{ij}^2/(p_i+p_j)+O(\|A\|^4)$。我在 Hessian 与奇异值扰动方向检索了一次，只找到 Kan & Song 2024（arXiv 2412.09898，核范数的二阶上图导数，侧重秩亏情形，未读）。建议 Q101(a) 给出自包含的证明，只需几行奇异值扰动。
  - 用"核范数对 $S$ 平坦"同时解释 C5/C13 的 $I+bT$ 非唯一与有限样本泛化差。
  - "因子化（核范数）最大间隔在未训练比较上泛化**更差**"的受控例子。
- **建议表述**（供报告与 X101 使用）：

  > 因子化与直接参数化分别对应核范数与 Frobenius 最大间隔，这一点已知（Gunasekar et al. 2018；Lyu & Li 2020；在注意力中见 Tarzanagh et al. 2023、Sheen et al. 2024、Huang et al. 2025）。已有的泛化比较都表明，目标低秩或耦合与测试对齐时核范数更好（Woodworth et al. 2020；Huang et al. 2025；Ma et al. 2026）。我们给出相反方向的一个受控例子：目标是满秩的 $I$ 时，核范数在 PSD 面上对对称无迹方向平坦，有限样本下这些方向被样本钉住，单比特泛化变差。两者机制同源：Frobenius 把未被约束的方向收缩到 0，核范数不收缩。这一差别是利是弊，取决于这些方向与测试任务是否对齐（参见 Braun et al. 2026 在谱几何下的类似翻转）。

### 4.2 L2

- **已知**：幂迭代近似（S16 Eq. 11；S17 §6.4.1）；深度因子 $\sigma^{2-2/N}$（S15 Thm 3；S14 Eq. 15；S18）；逃逸时间三分法（S19 §5.1）；Schatten-$2/L$（S26 Thm 1，配合 S3）。
- **近邻**：初值形状进入隐式偏好（S23，回归、对角）；$D=2$ 时初值形状的记忆只以 $1/\log(1/\alpha^2)$ 消失（S9 Thm 1，回归）；分类中初值尺度以 $\alpha^D/\log(1/\varepsilon)$ 进入（S25）。
- **在检索范围内未见**："各向同性初始梯度下，两层因子化冻结初值 Gram 的相对各向异性，直接参数化以 $1/\alpha$ 稀释，深度 L 按 $\alpha^{1-2/L}$ 变化"这一完整陈述，以及它与直接参数化的对照。已有定理恰好排除了这一退化情形：S19 Thm 2 要求单重，S20 要求奇异值互异，S16、S17 依赖低秩目标与有限 κ。
- **建议表述**：

  > 早期阶段就是 Stöger & Soltanolkotabi (2021) 与 Soltanolkotabi et al. (2023) 的幂迭代近似。在初始梯度各向同性（$F(0)\propto I$）这一被既有定理排除的退化情形（Jacot et al. 2021, Thm 2；Jin et al. 2023），幂迭代没有优选方向，于是初值 Gram 被整体放大并保留。深度推广是 Arora et al. (2019) Thm 3 中 $\sigma^{2-2/N}$ 因子的直接推论，与 Saxe et al. (2014) 和 Jacot et al. (2021) 的逃逸时间三分法一致；对应的极限几何是 Schatten-$2/L$（Dai et al. 2021）。

  新颖性应写成"已知工具在退化情形下的推论，加上与直接参数化的定量对照"。

### 4.3 L3

- **已知**：主阶方向速率 $O(1/\log t)$（S1；S32；S30 Thm 4、Remark 6）；线性模型残差的极限 $\tilde w$（S1 Thm 4，无速率）；深线性网络残差有界（S30 Thm 9，极限未刻画）；线性模型中不可分部分的偏移以多项式速率收敛（S33，对象不同）。
- **近邻**：S25 给出 $1/\log$ 级、依赖初值尺度的修正（对角网络）；S8 定性提到"重参数化使正反方向弱相关"。
- **在检索范围内未见先例**："参数化改变残差趋于同一极限 $R_*$ 的速率阶"，即因子化为 $\frac{4\lambda}{5\alpha}\propto1/\log t$、直接为 $e^{-3\alpha/8}$。
- **可检验的桥**（建议并入 Q101(c)）：S35 说明在线性模型中，GD 路径与正则化路径方向一致。因子化的正则化路径就是核范数球路径（S4 的 KQ-RP）。可以计算核范数正则化路径在反向坐标上是否也有 $\frac{c}{R}$ 项、常数是否为 4/5：
  - 若是，命题 C 可以写成"核范数路径的次主阶几何"，这会与 L1/L4 统一；
  - 若否，它是纯动力学效应，与 S36（不能写成镜像流）一致。
- **建议表述**：

  > Soudry et al. (2018, Thm 4) 给出线性模型残差的极限但没有速率；Nacson et al. (2019) 对深线性网络只证明残差有界。我们在一个可解实例中给出两种参数化下残差趋于同一极限的速率：直接流为指数小，因子化流为 $\frac{4\lambda}{5\alpha}\sim1/\log t$。据我们检索，参数化改变残差收敛的速率阶此前未被刻画。最接近的是 Moroshko et al. (2020) 中初值尺度以 $\alpha^D/\log(1/\varepsilon)$ 进入隐式偏好的结果，但那是初值记忆，不是数据驱动的反向分量。

### 4.4 L4

- **已知工具**：S38（Wendel）、S40（Wagner–Welzl）、S41（Hayakawa–Lyons–Oberhauser）、S39 与 S43（Cover，Candès–Sur）、S42（Amelunxen 等）。
- **在检索范围内未见先例**：把锥覆盖阈值用于"两种隐式偏好的最大间隔解在样本量越过阈值后重合"。
- **（审阅推导，供 Q101(b)）化归与注意事项**
  1. 若抽到的最难比较在 $I$ 下间隔相同，即 $\langle X_n,I\rangle=m$，则 $I\in\mathrm{cone}\{X_n\}\iff0\in\mathrm{conv}\{P_\perp X_n\}$，其中 $P_\perp$ 是到 $I^\perp$ 的投影。因此 $P(I\in\mathrm{cone})=p_{N,Y}(0)$，$Y=P_\perp X$，维数取 $d_{\rm eff}=\dim\mathrm{span}(Y)$。
  2. 由 S41 Thm 16，$\frac1{2\alpha_T}\le N\le\frac{3d_{\rm eff}}{\alpha_T}$，其中 $\alpha_T$ 是 0 在 Y 的分布中的 Tukey 深度。Y 平衡且处于一般位置时，S38 给出精确的 $p_N$，$N=2d_{\rm eff}$；S40 说明这是绝对连续分布中最乐观的情形。离散分布可能违反 $p_{d}=0$ 与一般位置，这时 Wendel 公式只能作启发。
  3. 锥条件成立时，$I$ 对两种范数都是**一个**最大间隔解：$\nabla\|I\|_F\propto I$，而 $I$ 满秩时核范数在 $I$ 处可微、梯度为 $I$，两者的 KKT 条件相同。Frobenius 严格凸，所以 $G_F=I$ 唯一；核范数的唯一性还需要：不存在非零的对称无迹 $H$ 与所有正乘子的紧约束正交（审阅推导）。X101 的 k=16 正是这一条失败（紧约束只张 35 维，解集是线段 $I+bT$），k=1、2、4 则成立（张满 36 维）。
  4. 从 k（每个 query 的负样本数）到"抽到的最难比较个数"还需要单独一步，这是采样问题，不是几何问题。

### 4.5 L5

- **已知**：S6 与 S7 都已核对（见 §3.1）。
- **"两种机制"的定位**（03 §3.4 的调和思路，现在有了 Ma Thm 3.3 的直接支持）：
  - Huang/Ma：分解 OV；目标信息在主阶方向上；反向或跨项效应**持续存在**。正向数据不足时主阶反向间隔恰为 0（Ma Thm 3.3）。
  - 本文命题 C：分解 QK；单向目标只在 $O(1)$ 残差中；反向项以 $\frac{4\lambda}{5\alpha}$ 出现在**次主阶**并**衰减**。
  - 本文 X101（L1）：与 Huang/Ma 一样在主阶、持续存在，但是**有害**的方向，因为目标是满秩的 $I$。
- **注意**：S6、S7 都只到 KKT 点；S7 还假设解唯一。本文在核范数解非唯一的情形（C5/C13）下，这些引理不能直接搬用。

## 5. 对 03 §3 与 X101 的修正和补充

1. **Tarzanagh et al. 2023 Thm 2 是正则化路径结果**（约束 $\|K\|_F^2+\|Q\|_F^2\le2R$）；$(K,Q)$ 的 GD 在所读部分只有实验。03 §3.2 写"分离的 K、Q 在梯度流下极小化核范数"，应把条件分开：梯度流版本只来自 Sheen 2024（强假设）与一般性的 S2、S3（驻点或 KKT）。
2. **Sheen et al. 2024 的条件**（X101 §1.1 原注"未核读"）：已核读，见 S5。要点有五：固定线性头；指数损失；梯度流；A1–A4 中包括跨样本正交与"query 平行于最优 token"；对角或对齐初值，$d_e\ge d$；**极限方向的存在是假设**。结论是全局最优（不只是 KKT）。本文设定不满足 A4 与对齐初值。
3. **Nacson et al. 2019 AISTATS Thm 9**：残差有界需要"支持向量张成数据"的附加条件，且有界的是某一投影分量。03 写作"支持向量张成部分的残差有界"，投影的确切对象应回原文核对。
4. **Huang et al. 2025 Thm 1**：多类情形只到 KKT 点，全局收敛只对二分类有证明，多类为猜想。
5. **Ma et al. 2026**：$W_{KQ}$ 固定为 0，分解的是 OV。Thm 3.3/3.4 都假设 SVM 解唯一。补充：只有正向数据时反向间隔**恰为 0**（Thm 3.3），这直接支持 03 §3.4 的调和思路。
6. **新增出处**
   - Gunasekar et al. 2018 ICML Thm 7：矩阵分类中"因子化 → 核范数"的最早严格陈述，带条件；
   - Dai, Karzand, Srebro 2021 Thm 1：Schatten-$2/L$；
   - Stöger & Soltanolkotabi 2021、Soltanolkotabi et al. 2023：幂迭代；
   - Jacot et al. 2021 Thm 2 的单重假设；
   - Hayakawa–Lyons–Oberhauser 2021、Wagner–Welzl 2001：L4 工具；
   - Braun–Hashimoto–Imaizumi 2026：L1 同族机制。

本条只是建议；按 AGENTS 约定，03 与登记表在合并到 main 时由主会话决定是否修改，本 subagent 没有改动它们。

## 6. 检索记录

时间：2026-12-16，全部在一次会话中完成。工具：WebSearch（standard 或 extended）与 WebFetch；PDF 用本地 pdftotext 抽取，存放在会话 scratchpad，不入库。

### 6.1 查询词（按执行顺序）

| # | 查询 | 模式 | 用于 |
|---|---|---|---|
| 1 | implicit regularization gradient flow one-layer softmax attention nuclear norm key query factorization | std | L1a/S5 |
| 2 | max-margin token selection attention nuclear norm SVM separate key query weights gradient descent | std | L1a/S4 |
| 3 | factorized output-value matrix nuclear norm SVM implicit facts generalization transformers out-of-context reasoning | std | L5/S6 |
| 4 | arXiv 2602.02470（只查编号，无内容词） | std | L5/S7 |
| 5 | trace norm versus Frobenius norm max-margin matrix factorization generalization bound comparison | std | L1c |
| 6 | implicit bias matrix factorization hurts generalization example nuclear norm worse than Frobenius minimum norm | std | L1c |
| 7 | nuclear norm equals trace on positive semidefinite cone flat directions implicit regularization symmetric matrix sensing | std | L1b |
| 8 | learning low-dimensional metrics triplet comparisons nuclear norm sample complexity lower bound Mason Jain Nowak | std | L1c/S11 |
| 9 | generalization bounds bilinear similarity learning trace norm Frobenius norm regularization triplet | std | L1c |
| 10 | small random initialization is akin to spectral learning low-rank matrix recovery overparameterized | std | L2/S16 |
| 11 | neural networks as kernel learners silent alignment effect small initialization linear networks | std | L2/S18 |
| 12 | gradient descent aligns the layers of deep linear networks logistic loss directional convergence rate | std | L3/S31 |
| 13 | implicit bias second-order term beyond max-margin direction residual characterization factorized parameterization separable logistic | ext | L3 |
| 14 | diagonal linear network separable data exponential loss initialization scale training accuracy implicit bias | std | L3/S25 |
| 15 | gradient descent follows the regularization path for general losses Ji Dudik Schapire Telgarsky | std | L3/S35 |
| 16 | characterizing the implicit bias via a primal-dual analysis tight rate directional convergence logistic | std | L3/S32 |
| 17 | representation cost deep linear network Schatten quasi-norm 2/L max margin product of matrices | std | L2/S26 |
| 18 | implicit balancing asymmetric matrix sensing small random initialization overparameterized UV^T generalization guarantees | std | L2/S17 |
| 19 | saddle-to-saddle dynamics deep linear networks small initialization Jacot Ged Simsek Hongler Gabriel | std | L2/S19 |
| 20 | understanding incremental learning of gradient descent fine-grained analysis matrix sensing small initialization | std | L2/S20 |
| 21 | reversal curse bilinear model factorized parameterization gradient dynamics transpose coupling theory | ext | L5/L3 |
| 22 | query-key weight matrix symmetry training dynamics factorized W_Q W_K gradient flow asymmetric directional | std | L5/L3 |
| 23 | probability fixed vector lies in positive hull conic hull of N random vectors Wendel Cover-Efron threshold 2d | std | L4 |
| 24 | Living on the edge phase transitions convex programs random data statistical dimension approximate kinematic formula | std | L4/S42 |
| 25 | phase transition existence maximum likelihood estimate high-dimensional logistic regression separability Cover conic geometry | std | L4/S43 |
| 26 | Wagner Welzl continuous analogue of the upper bound theorem probability origin in convex hull random points symmetric distribution maximizes | std | L4/S40 |
| 27 | proliferation of support vectors high dimensions all training points support vectors threshold SVM equals minimum norm interpolation | std | L4/S44 |
| 28 | "Representation costs of linear neural networks" analysis and design Dai Karzand Srebro arXiv | std | L2/S26 |
| 29 | nuclear norm max-margin solution not unique factorized linear classifier limit depends on initialization KKT point matrix | std | L1b/S2 |
| 30 | bilinear similarity learning triplet constraints implicit regularization gradient descent low-rank factorization versus full matrix generalization | std | L1c |
| 31 | implicit regularization of discrete gradient dynamics linear neural networks incremental learning Gidel Bach Lacoste-Julien | std | L2/S21 |
| 32 | two-layer linear network degenerate equal singular values target gradient flow small random initialization determines learned subspace symmetry breaking | std | L2（未见先例检索） |
| 33 | factorized parameterization amplifies initialization noise compared to direct parameterization relative anisotropy preserved exponential growth phase | std | L2（未见先例检索） |
| 34 | Hessian of nuclear norm at full rank matrix second-order expansion singular values 1/(sigma_i+sigma_j) skew-symmetric part | std | L1b（局部展开出处） |
| 35 | deep linear network classification logistic loss residual term converges limit characterized beyond direction initialization dependent bias term | ext | L3（未见先例检索） |
| 36 | sample size threshold max-margin classifier recovers population solution random constraints dual certificate cone condition implicit bias | std | L4（未见先例检索） |
| 37 | deep linear network initialization sensitivity depth singular value dynamics sigma^(2-2/L) relative spread of singular values amplified with depth small initialization | std | L2（未见先例检索） |
| 38 | rate of convergence residual logistic regression separable data parameterization dependent 1/log t correction factorized vs linear model | std | L3（未见先例检索） |
| 39 | implicit bias factorized bilinear model symmetric component drift preconditioning U^T V gradient flow transpose leakage | ext | L3/L1b（未见先例检索） |
| 40 | nuclear norm implicit bias generalization worse than Frobenius full-rank target positive definite non-unique solutions trace minimization | std | L1c（未见先例检索） |

说明：第 39 条中的 "transpose leakage" 是审阅工作区（03 §3.1）用来概括机制的词，不是报告原文的措辞，也不含标题、项目名或个人信息。其余查询都是通用术语，或公开论文的作者名、标题词。

**"未见先例"所依据的查询**：
- L1b/L1c：#5、#6、#7、#9、#29、#30、#34、#40；
- L2：#32、#33、#37（另以 #10、#11、#18–#20 的结果核对了"退化情形被排除"）；
- L3：#13、#21、#22、#35、#38、#39；
- L4：#23、#36（另以 #24–#27 核对工具类文献）。

### 6.2 打开过的页面（WebFetch）

arxiv.org/html/2403.08699v1；ar5iv 2308.16898；arxiv.org/html/2506.10887v4（两段）；arxiv.org/abs/2602.02470；arxiv.org/html/2602.02470v2；arxiv.org/pdf/2106.15013（pdftotext）；arxiv.org/pdf/2111.00034（pdftotext）；ar5iv 1905.13655；ar5iv 2007.06738；ar5iv 1803.01905（两段）；ar5iv 2301.11500；ar5iv 1312.6120；ar5iv 2303.14244；ar5iv 2106.15933；arxiv.org/html/2405.04669v2；icml.cc/virtual/2026/poster/60639；arxiv.org/abs/2602.02133；arxiv.org/abs/2102.09769 与 ar5iv 2102.09769；arxiv.org/abs/2105.06351；arxiv.org/abs/1002.2780；NeurIPS 2021 Dai et al. PDF（pdftotext）；ar5iv 1804.09753；arxiv.org/abs/1804.09753；ar5iv 1802.08246；ar5iv 1709.06171；arxiv.org/abs/1906.05890；ar5iv 1710.10345；ar5iv 1810.02032；arxiv.org/abs/1905.07325；arxiv.org/abs/2311.18817；arxiv.org/abs/2610.29864；NeurIPS 2023 Varre et al. PDF（pdftotext 首页）；arxiv.org/abs/2304.00488；arxiv.org/abs/2409.14623；arxiv.org/abs/2501.16265；arxiv.org/abs/2609.32270 与 HTML；arxiv.org/abs/1504.06305；arxiv.org/abs/1803.07300v3；en.wikipedia.org Wendel's theorem；arxiv.org/abs/2101.04250 与 PDF（pdftotext）；arxiv.org/pdf/2002.09277（pdftotext）。

### 6.3 检索到但排除或未作结论依据的来源

| 来源 | 原因 |
|---|---|
| Cao, Guo, Ying 2016（MLJ，arXiv 1207.5437）；Guo et al.（arXiv 1306.3108）；Maurer 2008（JMLR） | 只见片段；是显式正则的相似度/度量学习上界，没有核范数 vs Frobenius 的下界比较，也不是隐式偏好 |
| Kan & Song 2024（arXiv 2412.09898）；arXiv 2506.03764 | 可能是核范数二阶展开的出处，但未读，侧重秩亏或单个奇异值；不作依据 |
| Silent alignment 高维版（arXiv 2610.29864） | 摘要：白化输入、各向同性的不平衡；没有讨论退化目标或初值结构的保留；与 L2 关系不明，不作依据 |
| Neural Similarity Learning（arXiv 1910.13003） | 只见片段；是因子化相似度的经验工作，不是隐式偏好理论 |
| Chen & Luo 2025（arXiv 2510.06954） | 只见片段；线性化 transformer 的两阶段动力学，与 L1–L5 无直接关系 |
| Ma, Li, Chi "Beyond Procrustes"；Wind 2023（arXiv 2309.01796） | 非对称矩阵感知的局部收敛或另一证明，未读，与 L2 退化情形无关 |
| Tang & Ye 2020（arXiv 1908.06208）；arXiv 2104.13628、1911.05822、2105.14084、2310.00176、2110.15824、2004.12019 | 高维最大间隔与可分性阈值的其他结果，只见片段；对 L4 只提供背景，不改变判断 |
| arXiv 2606.12058（关于 copy head 相变的贝叶斯理论） | 片段称"只有当 key 维度远大于模型维度时，用合并矩阵代替分解乘积才无害"，未核实；**值得后续一读**（与"合并 QK 简化"的适用范围有关） |
| Kunin et al. 2024；Dominé et al. 2025 | 平衡/λ-平衡的精确解，与随机各向异性初值无关；03 已收录 |
| Cover & Efron 1967 | 只见片段（$C(N,d)/2^N$），由 S41 的转述替代 |

### 6.4 最大的不确定性

1. 多数 HTML 页面经抓取工具转述，只有 5 篇 PDF 逐段核对过原文。S30 Thm 9 的投影对象、S7 附录与 S6 最后约 22k 字符没有读到。
2. 检索引擎对 2025–2026 预印本的覆盖有限，"未见先例"只代表上表 40 条查询的范围。尤其可能存在未被索引的"分解注意力的次主阶隐式偏好"工作。
3. L4 的化归（锥 → 凸包）与核范数唯一性条件是审阅推导；离散的最难比较分布是否满足 $p_d=0$，需要在 Q101(b) 中核对。
