# QK 学习动力学研究进展

更新于 2026-12-18 · [跨分支复核](review/q101/cross-review.md) · [项目背景](review/01-background.md) · [声明登记表](review/02-claims-register.md) · [开放问题](review/05-open-questions.md) · [分支记录与编号对照](review/agents/yinnet-codex.md)

**核心结论**　查询与翻转位置怎样配对，决定训练能看见哪些方向。直接流选择最小 Frobenius 范数解，联合流在 (I) 下选择秩最大的核范数最优解。极限分差非零时符号决定晚期胜负，平局还需次阶增长率。[理论总述](proposal.md) · [六组构造与证明](review/joint-law/README.md)

**R5 新结果**　固定查询、负键和掩码各自的边缘分布及前三阶条件矩，E、F 在同一初值下仍可分别晚期全对与错 512 项。B 的两个静态解各错 256 项，实际联合流晚期错 384 项。C、D₀ 混合给出了从持续误选到永久全对的[时间公式](review/joint-law/repair.md)。

[终端命令与维护指南](review/agents/counts-guild.md) · [主报告](review/q101/README.md) · [复现记录](review/q101/record.md) · [Mac 进度图原件](https://github.com/syzonline/qk_theory/blob/af24f96112a26d830d7fe0710272340fd8ba6c58/review/agents/mac-claude-structure.md)

**[Q109 复核](review/q109/cross-review.md)**　352 份存档都能从完整训练分差向量恢复打分矩阵。原抽样的训练行秩亏概率小于 $5.58\times10^{-32}$。即使满秩，最优点仍可能不唯一。新构造的两条联合流从相同零打分出发，训练分差随后分开，最终分别错 0 和 128 项。

## 〇、符号系统与轮次

### 〇.1 符号

<!-- block:legend -->
```text
✓ 已证明或已复现，具体类型见推进图和证据表。◐ 部分解决。✗ 已否定。○ 未开始。
🟡 形式推导、🔵 待复核仅用于历史。— 该轮尚未单列。强弱次序为 ✓ > 🔵 > 🟡 > ◐ > ○。
＝ 不变   ↑ 证据增强   ↓ 收窄   ✗ 否定   ＋ 新增   ⇄ 回答改写（同时增删依据）
上轮依据、本轮依据列出支撑 L5 各回答的论断。回答不强于最弱的依据，ROOT 取最弱的回答。
GOAL 汇总下一轮目标。支柱记录已有支持，目标只取 ○ 或 ◐，达成后转入对照树。
[Y] yinnet-codex   [M] mac-claude   [M+Y] 双方复核。各分支保留原编号。
```

### 〇.2 轮次

| 轮次 | 研究记录 | 内容 |
|---|---|---|
| R3 | [Y] `a105436` · [M] `ba755de` | 选解、风险阈值、命题 C 与文献定位 |
| R4 | [Y] `c1410b6`、`152a585` · [M] `af24f96` | 跨分支复核、X232–X241、D202–D205，含 [X108–X110 后续复核](review/q109/cross-review.md) |
| R5 | [Y] 从 `49fda4c` 开始 · [原包](QK-Joint-Law-Checks.zip) | X242–250。查询与掩码配对、平局、条件矩与修复时间。Q109–Q112 沿用 [Mac 提案](https://github.com/syzonline/qk_theory/blob/af24f96112a26d830d7fe0710272340fd8ba6c58/review/q109/proposal.md)编号。 |

### 〇.3 终端使用

```sh
python3 -I review/agents/structure_tool.py show main
python3 -I review/agents/structure_tool.py show compare --layer L5
python3 -I review/agents/structure_tool.py show answers
python3 -I review/agents/structure_tool.py show expect
python3 -I review/agents/structure_tool.py node SECOND
```

## 一、研究分支速览

<!-- block:main -->
```text
查询与掩码的联合分布和 QK 参数化如何改变未见匹配？
├─ L5 对原问题的回答
│  ├─ WHETHER    ✓ 两流均可误选。B 的直接流错 256 项，指定联合流错 384 项
│  ├─ WHY        ✓ 参数化决定范数，联合分布决定哪些方向可见，平局看次阶
│  ├─ HOWLONG    ◐ 混合匹配的永久修复时间已解，均匀小初值的时间分布待求
│  ├─ WHEN       ◐ 均匀八位门槛 4、6、9。结构化配对可使等频掩码晚期错 0 或 512 项
│  ├─ LINKC      ◐ 保留原总体 4/5。组内误选可在跨组块全零时持续
│  └─ WHICHLAW   ✓ 均值 I/d 的纯硬行中，掩码及条件矩到四阶足以判定持续误选可达性
├─ L0 更新与试点
│  ├─ FLOW       ✓ 联合流与直接流的更新方程不同
│  ├─ EARLY      ✓ 复现 · X5、X7 早期误选与初值干预
│  └─ ERRORS     ✓ 复现 · X8 有限样本下的误选差异
├─ L1 报告机制与多组反向耦合
│  ├─ PATH       ◐ 训练途中为何产生反向项？
│  ├─ RESID      ✓ 命题 C 的正反修正首项均为 4λ/(5α)
│  ├─ MATCH      ✓ 多组配对系数与异号构造
│  ├─ BLOCKS     ✓ 多组的增长幂次与共享边公式
│  └─ GENERAL    ◐ Q1、Q4、Q6 一般配权与首项抵消
├─ L2 初始化与消退（Q21）
│  ├─ INIT       ◐ Q21 初始化如何影响早期匹配？
│  ├─ GRAM       ✓ 小初值首达律，均匀总体高斯头宽 16 单项风险 7.5034%
│  ├─ DILUTE     ✓ 均匀总体七块响应，平衡轨道附近的局部稀释
│  └─ CLEAR      ◐ Q204 混合例已解，均匀小初值的全对时间待求
├─ L3 极限选解（Q22、Q101）
│  ├─ SELECT     ◐ Q22 极限解能否解释泛化差异？
│  ├─ MARGIN     ✓ 原试点 128 份样本的静态解与符号
│  ├─ ALIGN      ✓ 512 条联合轨迹的最终符号
│  ├─ OPT        ✓ 可分比较在条件 I 下的全局最优
│  ├─ DUAL       ✓ 奇异值幂次与完整对偶收敛
│  ├─ RANK       ✓ 最优集中的最大秩选解
│  ├─ ZERO       ✓ 零打分大初值的选解能力
│  ├─ ENDPOINT   ✓ 同为全局方向，晚期可错四分之一
│  ├─ SCALE      ◐ Q203 秩受限初值需要多大尺度？
│  ├─ TIE        ✓ 方向唯一、晚期胜负相反的构造
│  ├─ PICK       ◐ Q205 B 的次阶选点已解，一般平局定号待求
│  └─ STEP       ✓ 固定步长条件及试点验证
├─ L3′ 阈值与误选长尾（Q106）
│  ├─ CONE       ✓ 硬行内点 ⇒ 共同恢复 ⇒ 共同最优，逆向均有反例
│  ├─ PROJECT    ✓ 硬行投影及全约束修正
│  ├─ FEASIBLE   ✗ “从第六档起硬行投影必定可行”，352 份中 138 份不可行
│  ├─ DISP       ◐ Q106 典型位移与误选长尾
│  ├─ RISK       ✓ 复现 · 八位静态风险阈值 4、6、9
│  ├─ GLOBAL     ✓ 复现 · Q201 八位 5% 误选风险阈值为直接 4、联合 6
│  ├─ PAIR       ✓ 复现 · 第 1–8 档联合流整份风险与平均误选率均较高
│  ├─ WIDTH      ✓ 组宽增长时恢复阈值 9
│  ├─ BOUND      ✓ 硬行分差与删列后的高斯宽度
│  ├─ EIGHT      ✓ 组宽增长时全对阈值为八键
│  └─ WINDOW     ◐ Q206 八键恢复概率极限与偏移阶
├─ L4a 局部几何
│  ├─ LOCAL      ✓ 正标量阵处的局部二阶等价
│  ├─ PROXY      ✗ 代理解与核范数解的预测总相同
│  └─ FLAT       ✓ 训练分差全程相同，未见误选可为 0 或 128 项
├─ L4b 方向速率与残差（Q107）
│  ├─ RATE       ✓ 满秩正乘子下的慢指数
│  ├─ SCOPE      ◐ X1–X3 组宽与分布的影响
│  ├─ OLDSECOND  ✗ 平衡中点的旧二阶式，k=11 反例
│  ├─ SECOND     ✓ 修正二阶式及三阶余项，需硬行内点与轨迹内部方向
│  ├─ ENTRY      ◐ 平衡初值 86/122 条数值通过入口判据，严格认证待完成
│  ├─ REG        ✓ Q107-P 同迹进度的两条路径之差给出 4λ/(5α) 首项
│  ├─ IDENTITY   ✓ Q107-W 全可见空间等式的充要条件
│  ├─ UNIVERSAL  ✗ Q107-S 硬行内点足以保证等式
│  └─ NPOINT     ◐ 核范数路径如何选点？
├─ Q109 可识别性与初值选点
│  ├─ SPAN64     ✓ 352 份存档全都包含模 107 秩为 64 的首键子矩阵
│  ├─ RANKLOSS   ✓ 原抽样秩亏概率低于 5.58×10⁻³²，每份必满秩的阈值为 114
│  ├─ MULTI      ✓ 满秩数据上两组 (I) 初值从同一零打分出发，晚期可错 0 或 128 项
│  ├─ EMPTYFACE  ✗ “原抽样的 C₀∖C₁ 为空”，零次观测不能排除正概率
│  ├─ FACEBOUND  ✓ C₀∖C₁ 有正概率恰在 k=1–222
│  ├─ PREFIX     ✓ 复现 · 512 份嵌套前缀零次命中，单侧 95% 上界 0.584%
│  └─ SYMCARRY   ✓ 复现 · k=1 的 1146 项新增误选中，仅加对称分量复现 866 项
├─ LAW 查询与掩码的联合分布（X242–X250）
│  ├─ LAWREPLAY  ✓ 复现 · 六个构造、三张表及双因子对照
│  ├─ ASSIGN     ✓ A、B 掩码等频，B 的两个唯一解逐行同分差但错项不同
│  ├─ SLOWBLOCK  ✓ B 的次阶幂为 √(5/6)，256 个方向平局各半正负，晚期错 384 项
│  ├─ SYMLIMIT   ✓ B 固定分差、只准对称变化时，核范数最优点不新增误选
│  ├─ FOURTH     ✓ 纯硬行均值 I/d 时，掩码概率及条件四阶内的符号矩决定误选可达性
│  ├─ CYCLE      ✓ E、F 三种边缘和条件前三阶矩相同，同一起点晚期错 0 或 512 项
│  ├─ REPEAT     ✓ 每组 4n 位随机选环对，E、F 晚期误选率为 0 与 1/4
│  ├─ MIXTURE    ✓ C、D₀ 混合中，指定轨迹的 256 项误选在任意正修复权重下一次消失
│  └─ REPAIR     ✓ 修复时间与 ε^(−11/3) / log(1/ε) 渐近成正比，首项常数已知
└─ Q105 文献定位
   └─ PRIOR      ✓ 复现 · 近邻定理与勘误已核对，Q107 优先权未定
```

**如何读阈值**　$k$ 是每个查询均匀无放回抽取的负键数。下表的直接流允许任意有限初值，联合流须满足[条件 (I)](review/q101/tame.md)。八位时，该条件要求 $U_0U_0^\top-V_0V_0^\top$ 有 8 个正或 8 个负特征值。头宽 16 的独立高斯初值几乎必然满足，$U_0=V_0$ 时不满足。

| 抽样与判据 | 最小固定 $k$ | 证据 |
|---|---|---|
| 八位，每份训练集至少一项晚期严格误选的概率从本档起均不超过 5% | 直接 4，联合 6 | [配对与初值条件](review/q101/paired.md) |
| 八位，两种总体最优解集未同时恢复的概率从本档起均不超过 5% | 9 | [恢复证书](review/q101/sampling.md) |
| 保留全部查询，先取晚期再令每组位数趋于无穷，所有单比特测试严格全对的概率趋一 | 两种流均为 8 | [全对定理](review/q101/close.md) |
| 保留全部查询，每组位数趋于无穷，同时恢复两种总体最优解集的概率趋一 | 9 | [充分条件](review/q101/groups.md) · [八键边界](review/q101/boundary.md) |

八位任务中，$k=1$ 至 $8$ 每档的整份误选风险和平均每项误选率均为联合流更高。以训练集为统计单位，这两组比较与八位三个阈值的[同时置信度至少为 96.88%](review/q101/mean.md)。Mac 每档另有 200 份样本，硬行凸包内点率在第 7、8 档分别为 92/200、169/200。对 50% 作线性插值得 [7.104](review/checks-indep/out/q106_archive.txt)，这批数据单独统计。

## 一′、两轮对照树（R4 → R5）

以 `49fda4c` 的总述和 `55b6ad3` 的进展图为上轮依据。R5 取联合分布的六个构造作对照。既有均匀抽样结论保持原量词。R3 → R4 对照见文末归档。

<!-- block:compare -->
```text
ROOT ↑ [◐ → ◐] 查询与掩码的联合分布和 QK 参数化如何改变未见匹配？
├─ L5 对原问题的回答
│  ├─ WHETHER ↑ [✓ → ✓] 未见比较会发生跨属性误选吗？
│  │  上轮：均匀八位第 1–8 档联合流的两项风险较高，逐份样本的排序可以相反。
│  │  本轮：原均匀抽样的风险排序不变。B 同一零打分下，联合流保留直接流全部 256 项误选，另错 128 项。
│  │  上轮依据：MARGIN、ALIGN、PAIR
│  │  本轮依据：MARGIN、ALIGN、PAIR、ASSIGN、SLOWBLOCK
│  ├─ WHY ↑ [✓ → ✓] 两种更新为什么会给出不同决策？
│  │  上轮：两种更新选择不同范数的最优解。训练行满秩时，给定全部分差就能确定打分矩阵，但最优性条件仍可留下对称方向上的选点自由。
│  │  本轮：两种选解定理保持成立。B 的两个唯一解逐行同分差，未见决策仍可不同，纯对称受限最优点未复现新增错误。
│  │  上轮依据：FLOW、OPT、RANK、FLAT、LOCAL、SPAN64、MULTI
│  │  本轮依据：FLOW、OPT、RANK、FLAT、LOCAL、SPAN64、MULTI、ASSIGN、SLOWBLOCK、SYMLIMIT
│  ├─ HOWLONG ↑ [◐ → ◐] 干扰会持续多久？
│  │  上轮：均匀总体的七块响应给出局部衰减。首达后何时永久全对仍待求。
│  │  本轮：C、D₀ 混合的指定初值在修复权重为零时持续误选，正权时一次修复。时间按 ε^(−11/3) / log(1/ε) 增长。
│  │  上轮依据：RATE、GRAM、CLEAR、DILUTE
│  │  本轮依据：RATE、GRAM、CLEAR、DILUTE、MIXTURE、REPAIR
│  ├─ WHEN ↑ [◐ → ◐] 何时改变未见比较的决策？
│  │  上轮：八位 5% 门槛为 4、6、9，组宽增长时全对为 8、恢复为 9。共同最优却未恢复在前 222 档都有正概率。
│  │  本轮：原均匀抽样门槛保留。结构化配对可在每个硬掩码等频时仍持续错四分之一，组宽增长也可保持。
│  │  上轮依据：GLOBAL、RISK、WIDTH、EIGHT、WINDOW、CONE、PROJECT、DISP、FACEBOUND、PREFIX
│  │  本轮依据：GLOBAL、RISK、WIDTH、EIGHT、WINDOW、CONE、PROJECT、DISP、FACEBOUND、PREFIX、CYCLE、REPEAT
│  ├─ LINKC ↑ [◐ → ◐] 与报告命题 C 有何关系？
│  │  上轮：同一迹进度下两条显式路径之差复现两个跨组首项。全空间等式有条件，平衡样本入口待认证。
│  │  本轮：原总体衰减首项与路径条件保留。B 的跨组翻转能纠错，F 的跨组块恒零仍误选，两者要分开解释。
│  │  上轮依据：RESID、SCOPE、REG、IDENTITY、SECOND、ENTRY
│  │  本轮依据：RESID、SCOPE、REG、IDENTITY、SECOND、ENTRY、SLOWBLOCK、CYCLE
│  └─ WHICHLAW ＋ [— → ✓] 哪些分布信息足以判定持续误选是否可达？
│     本轮：在均值为 I/d 的纯硬行上，掩码概率及条件符号矩到四阶决定是否有 (I) 初值持续误选。条件前三阶不够。
│     本轮依据：FLAT、FOURTH、CYCLE
├─ L0 更新与试点
│  ├─ FLOW       ＝ [✓ → ✓]  联合流与直接流的更新方程不同
│  ├─ EARLY      ＝ [✓ → ✓]  X5、X7 早期误选与初值干预
│  └─ ERRORS     ＝ [✓ → ✓]  X8 有限样本下的误选差异
├─ L1 报告机制与多组反向耦合
│  ├─ PATH       ＝ [◐ → ◐]  训练途中为何产生反向项？
│  ├─ RESID      ＝ [✓ → ✓]  命题 C 的正反修正首项均为 4λ/(5α)
│  ├─ MATCH      ＝ [✓ → ✓]  多组配对系数与异号构造
│  ├─ BLOCKS     ＝ [✓ → ✓]  多组的增长幂次与共享边公式
│  └─ GENERAL    ＝ [◐ → ◐]  Q1、Q4、Q6 一般配权与首项抵消
├─ L2 初始化与消退（Q21）
│  ├─ INIT       ＝ [◐ → ◐]  Q21 初始化如何影响早期匹配？
│  ├─ GRAM       ＝ [✓ → ✓]  小初值首达律，均匀总体高斯头宽 16 单项风险 7.5034%
│  ├─ DILUTE     ＝ [✓ → ✓]  均匀总体七块响应，平衡轨道附近的局部稀释
│  └─ CLEAR      ↑ [◐ → ◐]  Q204 混合例已解，均匀小初值的全对时间待求
├─ L3 极限选解（Q22、Q101）
│  ├─ SELECT     ＝ [◐ → ◐]  Q22 极限解能否解释泛化差异？
│  ├─ MARGIN     ＝ [✓ → ✓]  原试点 128 份样本的静态解与符号
│  ├─ ALIGN      ＝ [✓ → ✓]  512 条联合轨迹的最终符号
│  ├─ OPT        ＝ [✓ → ✓]  可分比较在条件 I 下的全局最优
│  ├─ DUAL       ＝ [✓ → ✓]  奇异值幂次与完整对偶收敛
│  ├─ RANK       ＝ [✓ → ✓]  最优集中的最大秩选解
│  ├─ ZERO       ＝ [✓ → ✓]  零打分大初值的选解能力
│  ├─ ENDPOINT   ＝ [✓ → ✓]  同为全局方向，晚期可错四分之一
│  ├─ SCALE      ＝ [◐ → ◐]  Q203 秩受限初值需要多大尺度？
│  ├─ TIE        ＝ [✓ → ✓]  方向唯一、晚期胜负相反的构造
│  ├─ PICK       ↑ [◐ → ◐]  Q205 B 的次阶选点已解，一般平局定号待求
│  └─ STEP       ＝ [✓ → ✓]  固定步长条件及试点验证
├─ L3′ 阈值与误选长尾（Q106）
│  ├─ CONE       ＝ [✓ → ✓]  硬行内点 ⇒ 共同恢复 ⇒ 共同最优，逆向均有反例
│  ├─ PROJECT    ＝ [✓ → ✓]  硬行投影及全约束修正
│  ├─ FEASIBLE   ＝ [✗ → ✗]  “从第六档起硬行投影必定可行”，352 份中 138 份不可行
│  ├─ DISP       ＝ [◐ → ◐]  Q106 典型位移与误选长尾
│  ├─ RISK       ＝ [✓ → ✓]  八位静态风险阈值 4、6、9
│  ├─ GLOBAL     ＝ [✓ → ✓]  Q201 八位 5% 误选风险阈值为直接 4、联合 6
│  ├─ PAIR       ＝ [✓ → ✓]  第 1–8 档联合流整份风险与平均误选率均较高
│  ├─ WIDTH      ＝ [✓ → ✓]  组宽增长时恢复阈值 9
│  ├─ BOUND      ＝ [✓ → ✓]  硬行分差与删列后的高斯宽度
│  ├─ EIGHT      ＝ [✓ → ✓]  组宽增长时全对阈值为八键
│  └─ WINDOW     ＝ [◐ → ◐]  Q206 八键恢复概率极限与偏移阶
├─ L4a 局部几何
│  ├─ LOCAL      ＝ [✓ → ✓]  正标量阵处的局部二阶等价
│  ├─ PROXY      ＝ [✗ → ✗]  代理解与核范数解的预测总相同
│  └─ FLAT       ＝ [✓ → ✓]  训练分差全程相同，未见误选可为 0 或 128 项
├─ L4b 方向速率与残差（Q107）
│  ├─ RATE       ＝ [✓ → ✓]  满秩正乘子下的慢指数
│  ├─ SCOPE      ＝ [◐ → ◐]  X1–X3 组宽与分布的影响
│  ├─ OLDSECOND  ＝ [✗ → ✗]  平衡中点的旧二阶式，k=11 反例
│  ├─ SECOND     ＝ [✓ → ✓]  修正二阶式及三阶余项，需硬行内点与轨迹内部方向
│  ├─ ENTRY      ＝ [◐ → ◐]  平衡初值 86/122 条数值通过入口判据，严格认证待完成
│  ├─ REG        ＝ [✓ → ✓]  Q107-P 同迹进度的两条路径之差给出 4λ/(5α) 首项
│  ├─ IDENTITY   ＝ [✓ → ✓]  Q107-W 全可见空间等式的充要条件
│  ├─ UNIVERSAL  ＝ [✗ → ✗]  Q107-S 硬行内点足以保证等式
│  └─ NPOINT     ＝ [◐ → ◐]  核范数路径如何选点？
├─ Q109 可识别性与初值选点
│  ├─ SPAN64     ＝ [✓ → ✓]  352 份存档全都包含模 107 秩为 64 的首键子矩阵
│  ├─ RANKLOSS   ＝ [✓ → ✓]  原抽样秩亏概率低于 5.58×10⁻³²，每份必满秩的阈值为 114
│  ├─ MULTI      ＝ [✓ → ✓]  满秩数据上两组 (I) 初值从同一零打分出发，晚期可错 0 或 128 项
│  ├─ EMPTYFACE  ＝ [✗ → ✗]  “原抽样的 C₀∖C₁ 为空”，零次观测不能排除正概率
│  ├─ FACEBOUND  ＝ [✓ → ✓]  C₀∖C₁ 有正概率恰在 k=1–222
│  ├─ PREFIX     ＝ [✓ → ✓]  512 份嵌套前缀零次命中，单侧 95% 上界 0.584%
│  └─ SYMCARRY   ＝ [✓ → ✓]  k=1 的 1146 项新增误选中，仅加对称分量复现 866 项
├─ LAW 查询与掩码的联合分布（X242–X250）
│  ├─ LAWREPLAY  ＋ [— → ✓]  复现 · 六个构造、三张表及双因子对照
│  ├─ ASSIGN     ＋ [— → ✓]  A、B 掩码等频，B 的两个唯一解逐行同分差但错项不同
│  ├─ SLOWBLOCK  ＋ [— → ✓]  B 的次阶幂为 √(5/6)，256 个方向平局各半正负，晚期错 384 项
│  ├─ SYMLIMIT   ＋ [— → ✓]  B 固定分差、只准对称变化时，核范数最优点不新增误选
│  ├─ FOURTH     ＋ [— → ✓]  纯硬行均值 I/d 时，掩码概率及条件四阶内的符号矩决定误选可达性
│  ├─ CYCLE      ＋ [— → ✓]  E、F 三种边缘和条件前三阶矩相同，同一起点晚期错 0 或 512 项
│  ├─ REPEAT     ＋ [— → ✓]  每组 4n 位随机选环对，E、F 晚期误选率为 0 与 1/4
│  ├─ MIXTURE    ＋ [— → ✓]  C、D₀ 混合中，指定轨迹的 256 项误选在任意正修复权重下一次消失
│  └─ REPAIR     ＋ [— → ✓]  修复时间与 ε^(−11/3) / log(1/ε) 渐近成正比，首项常数已知
└─ Q105 文献定位
   └─ PRIOR      ＝ [✓ → ✓]  近邻定理与勘误已核对，Q107 优先权未定
```

<!-- counts:begin -->
<!-- counts:compare same=53 up=2 down=0 retract=0 new=9 promote=0 nodes=64 answers=6 a_same=0 a_up=5 a_down=0 a_rewrite=0 a_new=1 a_retract=0 -->
**合计**（由 `structure_tool.py sync` 生成，勿手改）：论断节点 64 个：＝ 不变 53，↑ 升级 2，↓ 收窄 0，✗ 撤回 0，＋ 新增 9；其中由 🔵/🟡/◐/○ 升为 ✓ 的原有节点 0 个。L5 回答 6 个：↑ 升级 5，＋ 新增 1。ROOT ↑ [◐ → ◐]。
<!-- counts:end -->

<!-- answers:begin -->
**L5 回答两轮对照**（由 `structure_tool.py sync` 生成，勿手改；各轮表述见上面对照树的 L5 层）

| 回答 | 子问题 | 标记 | R4 → R5 | 保留的依据 | 补入的依据 | 撤回或不再引用 |
|---|---|---|---|---|---|---|
| WHETHER | 未见比较会发生跨属性误选吗？ | ↑ | ✓ → ✓ | MARGIN ＝✓、ALIGN ＝✓、PAIR ＝✓ | ASSIGN ＋✓、SLOWBLOCK ＋✓ | — |
| WHY | 两种更新为什么会给出不同决策？ | ↑ | ✓ → ✓ | FLOW ＝✓、OPT ＝✓、RANK ＝✓、FLAT ＝✓、LOCAL ＝✓、SPAN64 ＝✓、MULTI ＝✓ | ASSIGN ＋✓、SLOWBLOCK ＋✓、SYMLIMIT ＋✓ | — |
| HOWLONG | 干扰会持续多久？ | ↑ | ◐ → ◐ | RATE ＝✓、GRAM ＝✓、CLEAR ↑◐、DILUTE ＝✓ | MIXTURE ＋✓、REPAIR ＋✓ | — |
| WHEN | 何时改变未见比较的决策？ | ↑ | ◐ → ◐ | GLOBAL ＝✓、RISK ＝✓、WIDTH ＝✓、EIGHT ＝✓、WINDOW ＝◐、CONE ＝✓、PROJECT ＝✓、DISP ＝◐、FACEBOUND ＝✓、PREFIX ＝✓ | CYCLE ＋✓、REPEAT ＋✓ | — |
| LINKC | 与报告命题 C 有何关系？ | ↑ | ◐ → ◐ | RESID ＝✓、SCOPE ＝◐、REG ＝✓、IDENTITY ＝✓、SECOND ＝✓、ENTRY ＝◐ | SLOWBLOCK ＋✓、CYCLE ＋✓ | — |
| WHICHLAW | 哪些分布信息足以判定持续误选是否可达？ | ＋ | — → ✓ | — | FLAT ＝✓、FOURTH ＋✓、CYCLE ＋✓ | — |
| ROOT | 总问题 | ↑ | ◐ → ◐ | 由以上 6 个回答推出 | — | — |

依据后面先写该节点本轮的变化标记，再写本轮状态。回答的标记由依据推出：既有撤回（或不再引用）又有补入为 ⇄；只撤回、状态下降或保留的依据收窄为 ↓；只补入、状态上升或保留的依据升级为 ↑；否则为 ＝。回答的状态不能高于该轮最弱的依据；ROOT 取各回答的最低状态。
<!-- answers:end -->

## 一″、预期结论层（R5 进展与后续目标）

沿用 [Mac Q109 提案](https://github.com/syzonline/qk_theory/blob/af24f96112a26d830d7fe0710272340fd8ba6c58/review/q109/proposal.md) 的三个支柱和七个目标，依据映射到本分支节点。[Mac X109、X110 的样本读数](https://github.com/syzonline/qk_theory/blob/af24f96112a26d830d7fe0710272340fd8ba6c58/review/checks-indep/out/q109_anchors.txt) 已在本分支[逐项复核](review/q109/cross-review.md)。

<!-- block:expect -->
```text
GOAL ◐ 数据分布与训练方式如何共同决定未见误选？（Q109）
│      支柱：INTERFERE、JOINTMORE、SAMEFIT
├─ INTERFERE ✓ 属性干扰：负键不足时两种流均可能误选
│  │  现有：均匀抽样有独立的全对与恢复阈值。结构化分布下等频掩码仍允许持续误选。
│  │  预期：给出误选率随样本量、组宽及训练进度的变化。
│  │  依据：MARGIN、ALIGN、RISK、GLOBAL、WIDTH、EIGHT、CYCLE、REPEAT
│  │  关联：CONE、WINDOW、DISP、CLEAR
│  │  目标：RATELAW、CROSSOVER
│  ├─ RATELAW ○ 误选率律：估计阈值以下的误选分布和长尾（Q106、Q112）
│  │  依据：RISK、WIDTH、DISP
│  │  首步：区分沿线段的选点与法向位移，比较最小列分差的分布。
│  └─ CROSSOVER ◐ 时间过程：混合分布的一次修复已证，均匀首达后的消退待求（Q21、Q204）
│     依据：GRAM、DILUTE、RATE、CLEAR、MIXTURE、REPAIR
│     首步：控制首达后到首次严格列占优的误差，再检验是否重入。
├─ JOINTMORE ✓ 统计差异：八位第 1–8 档联合流的整份风险与平均误选率均较高
│  │  现有：联合流须满足 (I)，比较针对随机训练集上的晚期误选。
│  │  预期：解释差异来源并找出排序反转的条件。
│  │  依据：PAIR、GLOBAL、LOCAL、SLOWBLOCK
│  │  关联：DISP、EARLY
│  │  目标：BLINDSPOT、SEPARATE、ADAMNORM
│  ├─ BLINDSPOT ◐ 对称分量：B 受限最优点未新增误选，样本外预测待检验（Q110）
│  │  依据：LOCAL、PROJECT、PAIR、SYMCARRY、SYMLIMIT
│  │  首步：在独立样本上逐项比较，单列 T 方向占比、替代矩阵可行性和新增误选。
│  ├─ SEPARATE ◐ 分离与反号：四环分离已证，均匀大组宽下比较两流的平均误选率（Q110、Q112）
│  │  依据：WIDTH、PAIR、REPEAT
│  │  首步：按组宽分层估计两种解的误选率和差值。
│  └─ ADAMNORM ○ 优化器：检验 Adam 与符号下降的选解机制（Q103）
│     依据：EARLY
│     首步：比较试点 Adam 读数和无穷范数最大间隔解的误选范围。
└─ SAMEFIT ✓ 同分差、不同决策：构造数据上训练分差相同仍可有不同测试结果
   │  现有：逐时同分差的 0 与 128 项反例在原抽样中有正概率。训练行满秩时分差必然分开。
   │  预期：确定该现象在随机抽样下的频率和选点条件。
   │  依据：FLAT、OPT、RANK、CONE、SPAN64、RANKLOSS、MULTI、ASSIGN、FOURTH
   │  关联：ENTRY、NPOINT、SCALE
   │  目标：FACEFREQ、SELECTLAW
   ├─ FACEFREQ ◐ 典型性：比较原抽样和结构化分布下共同最优却未恢复的概率（Q111）
   │  依据：FLAT、CONE、FACEBOUND、PREFIX、FOURTH、CYCLE
   │  首步：已有原抽样 95% 上界 0.584%，再测结构化样本的频率与误选可达性。
   └─ SELECTLAW ◐ 选点律：从 B 的次阶矩阵块推广到一般初值与平局符号（Q205）
      依据：RANK、TIE、PICK、MULTI、SLOWBLOCK
      首步：检验非主块能否独立比较对偶谱，再分析最大奇异值重根。
```

<!-- expect:begin -->
**预期结论层一览**（由 `structure_tool.py sync` 生成，勿手改；表述与续行见上面的 expect 块）

| 节点 | 层级 | 状态 | 表述 | 依据（本轮状态） | 关联 |
|---|---|---|---|---|---|
| GOAL | 根 | ◐ | 数据分布与训练方式如何共同决定未见误选？（Q109） | 由 3 个支柱和 7 个目标推出 | — |
| INTERFERE | 支柱 | ✓ | 属性干扰：负键不足时两种流均可能误选 | MARGIN ✓、ALIGN ✓、RISK ✓、GLOBAL ✓、WIDTH ✓、EIGHT ✓、CYCLE ✓、REPEAT ✓ | CONE ✓、WINDOW ◐、DISP ◐、CLEAR ◐ |
| RATELAW | 目标（INTERFERE） | ○ | 误选率律：估计阈值以下的误选分布和长尾（Q106、Q112） | RISK ✓、WIDTH ✓、DISP ◐ | — |
| CROSSOVER | 目标（INTERFERE） | ◐ | 时间过程：混合分布的一次修复已证，均匀首达后的消退待求（Q21、Q204） | GRAM ✓、DILUTE ✓、RATE ✓、CLEAR ◐、MIXTURE ✓、REPAIR ✓ | — |
| JOINTMORE | 支柱 | ✓ | 统计差异：八位第 1–8 档联合流的整份风险与平均误选率均较高 | PAIR ✓、GLOBAL ✓、LOCAL ✓、SLOWBLOCK ✓ | DISP ◐、EARLY ✓ |
| BLINDSPOT | 目标（JOINTMORE） | ◐ | 对称分量：B 受限最优点未新增误选，样本外预测待检验（Q110） | LOCAL ✓、PROJECT ✓、PAIR ✓、SYMCARRY ✓、SYMLIMIT ✓ | — |
| SEPARATE | 目标（JOINTMORE） | ◐ | 分离与反号：四环分离已证，均匀大组宽下比较两流的平均误选率（Q110、Q112） | WIDTH ✓、PAIR ✓、REPEAT ✓ | — |
| ADAMNORM | 目标（JOINTMORE） | ○ | 优化器：检验 Adam 与符号下降的选解机制（Q103） | EARLY ✓ | — |
| SAMEFIT | 支柱 | ✓ | 同分差、不同决策：构造数据上训练分差相同仍可有不同测试结果 | FLAT ✓、OPT ✓、RANK ✓、CONE ✓、SPAN64 ✓、RANKLOSS ✓、MULTI ✓、ASSIGN ✓、FOURTH ✓ | ENTRY ◐、NPOINT ◐、SCALE ◐ |
| FACEFREQ | 目标（SAMEFIT） | ◐ | 典型性：比较原抽样和结构化分布下共同最优却未恢复的概率（Q111） | FLAT ✓、CONE ✓、FACEBOUND ✓、PREFIX ✓、FOURTH ✓、CYCLE ✓ | — |
| SELECTLAW | 目标（SAMEFIT） | ◐ | 选点律：从 B 的次阶矩阵块推广到一般初值与平局符号（Q205） | RANK ✓、TIE ✓、PICK ◐、MULTI ✓、SLOWBLOCK ✓ | — |

合计：支柱 3 个（✓ 3）；目标 7 个（◐ 5、○ 2）；根节点 ◐（由支柱与目标推出：全为 ✓ 时为 ✓，全为 ○ 时为 ○，否则为 ◐）。支柱的状态不得高于其依据中最弱者；目标只能是 ○ 或 ◐。
<!-- expect:end -->

```mermaid
flowchart LR
    %% expect:begin 由 structure_tool.py sync 生成，勿手改
    classDef proved fill:#e6f4ea,stroke:#1e7a3c,color:#111;
    classDef partial fill:#fff7e0,stroke:#a06d00,color:#111;
    classDef todo fill:#f1f1f1,stroke:#777,color:#111;
    classDef target fill:#ffffff,stroke:#777,color:#111,stroke-dasharray:4 3;
    subgraph SUP["依据（本轮节点）"]
      MARGIN["MARGIN · ✓"]
      ALIGN["ALIGN · ✓"]
      RISK["RISK · ✓"]
      GLOBAL["GLOBAL · ✓"]
      WIDTH["WIDTH · ✓"]
      EIGHT["EIGHT · ✓"]
      CYCLE["CYCLE · ✓"]
      REPEAT["REPEAT · ✓"]
      PAIR["PAIR · ✓"]
      LOCAL["LOCAL · ✓"]
      SLOWBLOCK["SLOWBLOCK · ✓"]
      FLAT["FLAT · ✓"]
      OPT["OPT · ✓"]
      RANK["RANK · ✓"]
      CONE["CONE · ✓"]
      SPAN64["SPAN64 · ✓"]
      RANKLOSS["RANKLOSS · ✓"]
      MULTI["MULTI · ✓"]
      ASSIGN["ASSIGN · ✓"]
      FOURTH["FOURTH · ✓"]
      DISP["DISP · ◐"]
      GRAM["GRAM · ✓"]
      DILUTE["DILUTE · ✓"]
      RATE["RATE · ✓"]
      CLEAR["CLEAR · ◐"]
      MIXTURE["MIXTURE · ✓"]
      REPAIR["REPAIR · ✓"]
      PROJECT["PROJECT · ✓"]
      SYMCARRY["SYMCARRY · ✓"]
      SYMLIMIT["SYMLIMIT · ✓"]
      EARLY["EARLY · ✓"]
      FACEBOUND["FACEBOUND · ✓"]
      PREFIX["PREFIX · ✓"]
      TIE["TIE · ✓"]
      PICK["PICK · ◐"]
    end
    subgraph EXP["预期结论层"]
      GOAL["GOAL · ◐<br/>数据分布与训练方式如何共同决…"]
      INTERFERE["INTERFERE · ✓<br/>属性干扰"]
      RATELAW["RATELAW · ○<br/>误选率律"]
      CROSSOVER["CROSSOVER · ◐<br/>时间过程"]
      JOINTMORE["JOINTMORE · ✓<br/>统计差异"]
      BLINDSPOT["BLINDSPOT · ◐<br/>对称分量"]
      SEPARATE["SEPARATE · ◐<br/>分离与反号"]
      ADAMNORM["ADAMNORM · ○<br/>优化器"]
      SAMEFIT["SAMEFIT · ✓<br/>同分差、不同决策"]
      FACEFREQ["FACEFREQ · ◐<br/>典型性"]
      SELECTLAW["SELECTLAW · ◐<br/>选点律"]
    end
    GOAL --> INTERFERE
    MARGIN --> INTERFERE
    ALIGN --> INTERFERE
    RISK --> INTERFERE
    GLOBAL --> INTERFERE
    WIDTH --> INTERFERE
    EIGHT --> INTERFERE
    CYCLE --> INTERFERE
    REPEAT --> INTERFERE
    GOAL --> JOINTMORE
    PAIR --> JOINTMORE
    GLOBAL --> JOINTMORE
    LOCAL --> JOINTMORE
    SLOWBLOCK --> JOINTMORE
    GOAL --> SAMEFIT
    FLAT --> SAMEFIT
    OPT --> SAMEFIT
    RANK --> SAMEFIT
    CONE --> SAMEFIT
    SPAN64 --> SAMEFIT
    RANKLOSS --> SAMEFIT
    MULTI --> SAMEFIT
    ASSIGN --> SAMEFIT
    FOURTH --> SAMEFIT
    INTERFERE -.-> RATELAW
    RISK -.-> RATELAW
    WIDTH -.-> RATELAW
    DISP -.-> RATELAW
    INTERFERE -.-> CROSSOVER
    GRAM -.-> CROSSOVER
    DILUTE -.-> CROSSOVER
    RATE -.-> CROSSOVER
    CLEAR -.-> CROSSOVER
    MIXTURE -.-> CROSSOVER
    REPAIR -.-> CROSSOVER
    JOINTMORE -.-> BLINDSPOT
    LOCAL -.-> BLINDSPOT
    PROJECT -.-> BLINDSPOT
    PAIR -.-> BLINDSPOT
    SYMCARRY -.-> BLINDSPOT
    SYMLIMIT -.-> BLINDSPOT
    JOINTMORE -.-> SEPARATE
    WIDTH -.-> SEPARATE
    PAIR -.-> SEPARATE
    REPEAT -.-> SEPARATE
    JOINTMORE -.-> ADAMNORM
    EARLY -.-> ADAMNORM
    SAMEFIT -.-> FACEFREQ
    FLAT -.-> FACEFREQ
    CONE -.-> FACEFREQ
    FACEBOUND -.-> FACEFREQ
    PREFIX -.-> FACEFREQ
    FOURTH -.-> FACEFREQ
    CYCLE -.-> FACEFREQ
    SAMEFIT -.-> SELECTLAW
    RANK -.-> SELECTLAW
    TIE -.-> SELECTLAW
    PICK -.-> SELECTLAW
    MULTI -.-> SELECTLAW
    SLOWBLOCK -.-> SELECTLAW
    class MARGIN,ALIGN,RISK,GLOBAL,WIDTH,EIGHT,CYCLE,REPEAT,PAIR,LOCAL,SLOWBLOCK,FLAT,OPT,RANK,CONE,SPAN64,RANKLOSS,MULTI,ASSIGN,FOURTH,GRAM,DILUTE,RATE,MIXTURE,REPAIR,PROJECT,SYMCARRY,SYMLIMIT,EARLY,FACEBOUND,PREFIX,TIE,INTERFERE,JOINTMORE,SAMEFIT proved;
    class DISP,CLEAR,PICK,GOAL,CROSSOVER,BLINDSPOT,SEPARATE,FACEFREQ,SELECTLAW partial;
    class RATELAW,ADAMNORM target;
    %% expect:end
```

## 二、问题推进图

箭头表示研究问题的展开顺序。节点开头的短名对应下方证据表中的同名行。

- **✓ 已证明**　有明确假设下的数学论证。
- **✓ 已复现**　指定实验或对照已完成，结论限于所测条件。
- **◐ 部分**　已有推导或数值支持，仍有关键问题未解。
- **✗ 已否定**　反例推翻了节点所述命题，成立的较弱结论另列。

```mermaid
flowchart TD
    ROOT["ROOT · ◐ 部分<br/>联合分布和 QK 参数化如何改变未见匹配？"]
    FLOW["FLOW · ✓ 已证明<br/>联合流与直接流的更新方程不同"]
    ROOT --> FLOW

    INIT["INIT · ◐ 部分<br/>Q21 初始化如何影响早期匹配？"]
    GRAM["GRAM · ✓ 已证明<br/>小初值首达方向与头宽风险"]
    EARLY["EARLY · ✓ 已复现<br/>X5、X7 早期误选与初值干预"]
    CLEAR["CLEAR · ◐ 部分<br/>Q204 特例可解，均匀时间分布待求"]
    DILUTE["DILUTE · ✓ 已证明<br/>均匀总体七块与局部稀释"]
    FLOW --> INIT --> GRAM --> EARLY --> CLEAR
    GRAM --> DILUTE --> CLEAR

    PATH["PATH · ◐ 部分<br/>训练途中为何产生反向项？"]
    RESID["RESID · ✓ 已证明<br/>命题 C 残差对称化与衰减"]
    SCOPE["SCOPE · ◐ 部分<br/>X1–X3 组宽与分布的影响"]
    MATCH["MATCH · ✓ 已证明<br/>多组配对系数与异号构造"]
    BLOCKS["BLOCKS · ✓ 已证明<br/>多组的增长幂次与共享边公式"]
    GENERAL["GENERAL · ◐ 部分<br/>Q1、Q4、Q6 一般配权与首项抵消"]
    SECOND["SECOND · ✓ 已证明<br/>Q107 内部方向的二阶修正与余项"]
    OLDSECOND["OLDSECOND · ✗ 已否定<br/>平衡中点的旧二阶式"]
    ENTRY["ENTRY · ◐ 部分<br/>平衡初值轨迹能否严格认证？"]
    REG["REG · ✓ 已证明<br/>Q107-P 原总体跨组坐标的路径差"]
    IDENTITY["IDENTITY · ✓ 已证明<br/>Q107-W 全可见空间等式的充要条件"]
    UNIVERSAL["UNIVERSAL · ✗ 已否定<br/>Q107-S 硬行内点足以保证等式"]
    NPOINT["NPOINT · ◐ 部分<br/>核范数路径如何选点？"]
    FLOW --> PATH --> RESID --> SCOPE --> MATCH --> BLOCKS --> GENERAL
    SCOPE --> SECOND --> OLDSECOND
    SECOND --> ENTRY
    DILUTE --> RESID --> REG --> IDENTITY
    SCOPE --> IDENTITY
    IDENTITY --> UNIVERSAL
    IDENTITY --> NPOINT

    SELECT["SELECT · ◐ 部分<br/>Q22 极限解能否解释泛化差异？"]
    ERRORS["ERRORS · ✓ 已复现<br/>X8 有限样本下的误选差异"]
    MARGIN["MARGIN · ✓ 已证明<br/>原试点 128 份样本的静态解与符号"]
    ALIGN["ALIGN · ✓ 已证明<br/>512 条联合轨迹的最终符号"]
    LOCAL["LOCAL · ✓ 已证明<br/>正标量阵处的局部二阶等价"]
    PROXY["PROXY · ✗ 已否定<br/>代理解与核范数解的预测总相同"]
    FLAT["FLAT · ✓ 已证明<br/>相同训练分差下的误选可达判据"]
    RATE["RATE · ✓ 已证明<br/>满秩正乘子下的慢指数"]
    RISK["RISK · ✓ 已复现<br/>八位静态风险阈值 4、6、9"]
    WIDTH["WIDTH · ✓ 已证明<br/>组宽增长时恢复阈值 9"]
    BOUND["BOUND · ✓ 已证明<br/>硬行分差与删列后的高斯宽度"]
    EIGHT["EIGHT · ✓ 已证明<br/>组宽增长时全对阈值为八键"]
    WINDOW["WINDOW · ◐ 部分<br/>Q206 八键恢复概率极限与偏移阶"]
    ZERO["ZERO · ✓ 已证明<br/>零打分大初值的选解能力"]
    ENDPOINT["ENDPOINT · ✓ 已证明<br/>同为全局方向，晚期可错四分之一"]
    SCALE["SCALE · ◐ 部分<br/>Q203 秩受限初值需要多大尺度？"]
    OPT["OPT · ✓ 已证明<br/>可分比较在条件 I 下的全局最优"]
    DUAL["DUAL · ✓ 已证明<br/>奇异值幂次与完整对偶收敛"]
    TIE["TIE · ✓ 已证明<br/>方向唯一、晚期胜负相反的构造"]
    PICK["PICK · ◐ 部分<br/>Q205 已判定 B，其他初值待求"]
    RANK["RANK · ✓ 已证明<br/>最优集中的最大秩选解"]
    STEP["STEP · ✓ 已证明<br/>固定步长条件及试点验证"]
    GLOBAL["GLOBAL · ✓ 已复现<br/>Q201 八位实际流风险阈值 4、6"]
    PAIR["PAIR · ✓ 已复现<br/>固定八位第 1–8 档的风险与均值"]
    PRIOR["PRIOR · ✓ 已复现<br/>Q105 近邻定理条件与贡献核对"]
    FLOW --> SELECT --> ERRORS --> MARGIN --> ALIGN
    SELECT --> LOCAL --> RESID
    LOCAL --> PROXY
    LOCAL --> FLAT
    RANK --> FLAT
    ALIGN --> RATE
    CONE["CONE · ✓ 已证明<br/>Q101 内点、共同恢复与共同最优"]
    PROJECT["PROJECT · ✓ 已证明<br/>硬行投影及全约束修正"]
    FEASIBLE["FEASIBLE · ✗ 已否定<br/>从第六档起投影必定可行"]
    DISP["DISP · ◐ 部分<br/>Q106 典型位移与误选长尾"]
    MARGIN --> CONE --> RISK --> WIDTH --> BOUND --> EIGHT --> WINDOW
    CONE --> PROJECT --> DISP
    PROJECT --> FEASIBLE
    CONE --> SCOPE
    ALIGN --> ZERO --> ENDPOINT --> SCALE
    SELECT --> OPT --> DUAL --> RANK --> GLOBAL --> PAIR
    DUAL --> TIE --> PICK
    RANK --> EIGHT
    OPT --> STEP
    RANK --> BLOCKS
    RISK --> GLOBAL
    ZERO --> GLOBAL
    SELECT --> PRIOR
    FLAT --> PRIOR
    PAIR --> PRIOR
    EIGHT --> PRIOR
    IDENTITY --> PRIOR

    SPAN64["SPAN64 · ✓ 已证明<br/>X110 存档训练行均满秩"]
    RANKLOSS["RANKLOSS · ✓ 已证明<br/>训练行秩亏概率与满秩阈值"]
    MULTI["MULTI · ✓ 已证明<br/>满秩训练行仍允许多解"]
    EMPTYFACE["EMPTYFACE · ✗ 已否定<br/>原抽样中共同最优必然恢复"]
    FACEBOUND["FACEBOUND · ✓ 已证明<br/>共同最优却未恢复的支持范围"]
    PREFIX["PREFIX · ✓ 已复现<br/>嵌套前缀的差集概率上界"]
    SYMCARRY["SYMCARRY · ✓ 已复现<br/>X109 对称分量与误选重合"]
    FLAT --> SPAN64 --> RANKLOSS
    SPAN64 --> MULTI
    ZERO --> MULTI
    CONE --> EMPTYFACE
    EMPTYFACE -. 修正 .-> FACEBOUND --> PREFIX
    FACEBOUND --> MULTI
    LOCAL --> SYMCARRY
    PAIR --> SYMCARRY
    class SPAN64,RANKLOSS,MULTI,FACEBOUND proved;
    class PREFIX,SYMCARRY reproduced;
    class EMPTYFACE refuted;

    LAWREPLAY["LAWREPLAY · ✓ 已复现<br/>六个构造与双因子复核"]
    ASSIGN["ASSIGN · ✓ 已证明<br/>A、B 等频掩码与 B 的两个唯一解"]
    SLOWBLOCK["SLOWBLOCK · ✓ 已证明<br/>次阶方向判定 B 的 256 个平局"]
    SYMLIMIT["SYMLIMIT · ✓ 已证明<br/>对称受限最优点不新增误选"]
    FOURTH["FOURTH · ✓ 已证明<br/>均值 I/d 的硬行条件矩判据"]
    CYCLE["CYCLE · ✓ 已证明<br/>条件前三阶相同，晚期错 0 或 512 项"]
    REPEAT["REPEAT · ✓ 已证明<br/>随机选环对，持续误选四分之一"]
    MIXTURE["MIXTURE · ✓ 已证明<br/>正修复权重下只变号一次"]
    REPAIR["REPAIR · ✓ 已证明<br/>稀有比较的修复时间及首项常数"]
    ROOT --> LAWREPLAY
    LAWREPLAY --> ASSIGN --> SLOWBLOCK --> PICK
    DUAL --> SLOWBLOCK
    ASSIGN --> SYMLIMIT
    SYMCARRY --> SYMLIMIT
    FLAT --> FOURTH
    LAWREPLAY --> CYCLE --> FOURTH
    CYCLE --> REPEAT
    FOURTH --> MIXTURE --> REPAIR --> CLEAR
    class LAWREPLAY reproduced;
    class ASSIGN,SLOWBLOCK,SYMLIMIT,FOURTH,CYCLE,REPEAT,MIXTURE,REPAIR proved;

    classDef proved fill:#e6f4ea,stroke:#1e7a3c,color:#111;
    classDef reproduced fill:#e8f0fe,stroke:#1a56b0,color:#111;
    classDef partial fill:#fff7e0,stroke:#a06d00,color:#111;
    classDef refuted fill:#fde8e8,stroke:#b42318,color:#111,stroke-dasharray:4 3;
    classDef todo fill:#f1f1f1,stroke:#777,color:#111;
    class FLOW,GRAM,DILUTE,RESID,MATCH,BLOCKS,SECOND,REG,IDENTITY,MARGIN,ALIGN,LOCAL,FLAT,RATE,WIDTH,BOUND,EIGHT,ZERO,ENDPOINT,OPT,DUAL,TIE,RANK,STEP,CONE,PROJECT proved;
    class EARLY,ERRORS,RISK,GLOBAL,PAIR,PRIOR reproduced;
    class ROOT,INIT,CLEAR,PATH,SCOPE,GENERAL,ENTRY,NPOINT,SELECT,WINDOW,SCALE,PICK,DISP partial;
    class OLDSECOND,UNIVERSAL,PROXY,FEASIBLE refuted;
    %% answers:begin 由 structure_tool.py sync 生成，勿手改
    subgraph L5["L5 对原问题的回答"]
      WHETHER["WHETHER · ✓<br/>未见比较会发生跨属性误选吗？"]
      WHY["WHY · ✓<br/>两种更新为什么会给出不同决策？"]
      HOWLONG["HOWLONG · ◐<br/>干扰会持续多久？"]
      WHEN["WHEN · ◐<br/>何时改变未见比较的决策？"]
      LINKC["LINKC · ◐<br/>与报告命题 C 有何关系？"]
      WHICHLAW["WHICHLAW · ✓<br/>哪些分布信息足以判定持续误选是否可达？"]
    end
    ROOT --> WHETHER
    ROOT --> WHY
    ROOT --> HOWLONG
    ROOT --> WHEN
    ROOT --> LINKC
    ROOT --> WHICHLAW
    class WHETHER,WHY,WHICHLAW proved;
    class HOWLONG,WHEN,LINKC partial;
    %% answers:end
```

## 三、R4 → R5 变化表

| 节点 | 本轮变化 | 依据 |
|---|---|---|
| LAWREPLAY / ASSIGN | 从每查询负键数转向固定频数、更换配对，补齐负键边缘与条件矩的控制范围。 | [六组对照](review/joint-law/README.md) |
| SLOWBLOCK / PICK | 从平局上下界推进到一个秩五最优解的实际选点和逐项符号。 | [B 的次阶幂](review/joint-law/primary.md) |
| SYMLIMIT | 从分量代入推进到固定全部训练分差的受限优化。 | [可行对照](review/joint-law/primary.md) |
| FOURTH / CYCLE / REPEAT | 连接 X231 与条件矩，给出前三阶不足的四环实例及任意多个环的推广。 | [四阶判据](review/joint-law/README.md) |
| MIXTURE / REPAIR / CLEAR | 在混合分布中证明正权重的唯一修复及其时间渐近。 | [永久全对](review/joint-law/repair.md) |

## 四、节点与证据

C1–C15、X1–X8 等沿用共享登记表。X201–250、D201–205 和 Q201–206 见[本分支待登记条目](review/agents/yinnet-codex.md)。带下标的 $C_0,C_1,C_2$ 仅表示 CONE 行的三个几何事件。八位任务的进度为 $\alpha=\operatorname{tr}(G)/8$。单比特测试的正负分差小于零记为误选，等于零单列为平局。

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| ROOT | 分别检验打分矩阵的变化、原始分差的变化和误选。可解码性本身不能保证匹配独立。 | [背景 §2](review/01-background.md) · [报告第 2 页](QK-Reverse-Coupling-ZH.pdf#page=2) · [核验 §3.5–3.6](review/04-verification.md) |
| FLOW | 固定正交编码器，令 $G=U^\top V$、$F=-\nabla_G L$。联合流为 $\dot G=U^\top U F+FV^\top V$，直接流为 $\dot G=F$。 | [报告第 3 页式 (1)](QK-Reverse-Coupling-ZH.pdf#page=3) · [独立实现](review/checks-indep/indep_flows.py) |

### 初始化与早期干扰

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| INIT | 随机初值和总体损失已能产生早期误选。固定样本与先取总体再缩小初值的结果可以不同。 | [X5–X7](review/02-claims-register.md) · [探针](review/checks-indep/out/adam_probe.jsonl) · [尺度过渡](review/q101/start-data.md) |
| GRAM | X6、X210。$\sigma^2\ll\tau\ll1$ 首达时，标量负梯度放大初始和的 Gram 阵，单重首奇异值则选秩一。总体高斯宽度 16 单项误选率趋于 7.5034%。 | [证明](review/q101/start.md) · [头宽](review/q101/start-risk.md) · [脚本](review/checks-indep/q101_start.py) · [存档缩放](review/checks-indep/out/q101_start.txt) |
| EARLY | X5、X7。白化初值之和显著减少早期误选。原试点 Adam 第 400 步仍有 278 次误选，改用总体损失后为 0，早期放大不足以解释后期读数。 | [试点来源](review/checks-indep/pilot/PROVENANCE.md) · [脚本](review/checks-indep/pilot/q9_pilot_check.py) · [复现](review/checks-indep/out/q9_repro.jsonl) · [干预](review/checks-indep/out/q9_interv.jsonl) |
| DILUTE | X237。均匀总体、标量轨道附近的正进度紧区间内，平衡联合流只稀释反对称相对偏差。跨组对称和反对称的晚期曲率分别为 $5/8,3/8$。 | [七块及余项](review/q101/q21-proposal.md) · [分层核验](review/checks-indep/out/q101_cross_q21.txt) |
| CLEAR | Q21、Q204。完整均匀总体、固定正初值尺度、头宽至少 15 的独立高斯起点下，八位联合流几乎必然最终全对。直接流有先全对又出错的实例。[C、D₀](review/joint-law/repair.md) 在指定初值下给出一次修复与时间渐近。仍需控制小初值下再次出错的概率及永久全对时刻的分位数。 | [消退判据](review/q101/q21-proposal.md) · [直接流](review/q101/direct.md) · [读数](review/checks-indep/out/q101_direct.csv) |

### 训练轨迹与反向耦合

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| PATH | C8–C9。原分布从零打分出发，两种流都有早期反向项。需区分配权造成的出现次序与参数化造成的晚期差异。 | [报告第 11 页](QK-Reverse-Coupling-ZH.pdf#page=11) · [早期轨迹](review/checks-indep/out/early.jsonl) · [改变容易层的对照](QK_REVIEW.md#改变容易层就能改变出现顺序) |
| RESID | C4–C7、C10、C14。在命题 C 的分布与初值下，联合流的正向偏差和反向项均为 $4\lambda/(5\alpha)+O(\alpha^{-2})$，直接流两项均为 $O(e^{-3\alpha/8})$。两者最终都答对全部单比特比较。 | [假设](QK-Reverse-Coupling-ZH.pdf#page=4) · [联合流证明](QK-Reverse-Coupling-ZH.pdf#page=9) · [直接流证明](QK-Reverse-Coupling-ZH.pdf#page=10) · [读出](QK-Reverse-Coupling-ZH.pdf#page=14) · [独立复核](review/checks-indep/out/table1.jsonl) |
| SCOPE | X1–X3、X207。硬行凸包内点且选到线段内部时，任意正权重的修正由曲率、极限选点与对称部分决定。原第 16 档每种初值有 12/32 份正反异号。 | [定理 R](review/q101/face.md) · [逐份系数](review/q101/sampled-c.md) · [证书](review/checks-indep/out/q101_transfer.csv) · [不等组](review/checks-indep/out/unequal_long.jsonl) |
| MATCH | X208。等组指定配权的多条不共用属性匹配，系数为 $p\lambda/(p+1)$。共用属性的四边例子在完整总体上也有异号修正。 | [配对定理](review/q101/matching.md) · [脚本](review/checks-indep/q101_matching.py) · [输出](review/checks-indep/out/q101_matching.txt) |
| BLOCKS | X216、X222、D201。硬行投影包围零时，每组增长幂次由最小训练贡献除以组宽决定。完整硬层联合指数倾斜下，正边从窄组到宽组，反向首项符号由 $p^2-q$ 决定。 | [多组定理](review/q101/blocks.md) · [临界项](review/q101/unequal-cross.md) · [旧读数换算](review/q101/unequal.md) · [计算](review/checks-indep/out/q101_blocks.txt) |
| SECOND | X234。在定理 R 的硬行内点和联合流趋于线段内部的条件下，可见残差展开至二阶，余项为 $O(\alpha^{-3})$。二阶项保留选点、初始守恒差和两侧 Gram 修正。 | [推导与余项](review/q101/second-order.md) · [三类初值](review/checks-indep/out/q107_initial.csv) |
| OLDSECOND | D204。平衡且选到中点时，旧二阶式在曲率求逆前漏掉 $-\Pi_W(S^2+A^2/2)$，其中 $S,A$ 为极限可见残差的对称及反对称部分。$k=11$ 标量例的系数为 2.59279，旧式为 2.83301。命题 C 的首项不变。 | [解析反例 §1](review/q101/counterexamples.md) · [高精度积分](review/checks-indep/out/q107_examples.txt) |
| ENTRY | Q107。Mac 的 128 条平衡初值记录中，6 条原已跳过。重算其余 122 条，在 $\alpha=256$ 时，$k=8,12,16,32$ 分别有 0/26、22/32、32/32、32/32 条数值通过式 (4)。严格认证仍需包围有限轨迹、残差极小点和谱界。 | [入口判据](review/q101/second-order.md) · [逐份余量](review/checks-indep/out/q107_second_entry.csv) · [误差](review/checks-indep/out/q107_second.csv) |
| REG | Q107-P、X235。命题 C 原总体、同一迹进度下，在 $(1,5),(5,1)$ 两坐标，核范数和 Frobenius 路径的 $1/\alpha$ 系数分别为 $(-4/3,4/3)\lambda$ 和 $(-32/15,8/15)\lambda$。逐项相减均得 $4\lambda/5$，与联合流减直接流一致。 | [全局路径](review/q101/regularization-path.md) · [约化 KKT](review/checks-indep/out/q107_paths.csv) |
| IDENTITY | Q107-W、X236。在定理 R 的数据条件下，设联合流、核范数路径均选到线段内部。全可见空间的首项系数差相等，当且仅当以下两条同时成立。联合流偏离中点时 $S$ 仅有跨组分量，核范数路径偏离中点时 $A$ 仅有跨组分量。 | [充要条件 §3](review/q101/regularization-path.md) · [选点核验](review/checks-indep/out/q107_selection.txt) |
| UNIVERSAL | Q107-S。硬行内点仍允许两类反例。八位等权 $k=28$ 使联合流偏离中点。四位配权例使核范数路径选到 $b_N=1/3$。两例均破坏全可见空间等式。 | [八位反例](review/q101/counterexamples.md) · [积分](review/checks-indep/out/q107_examples.txt) · [四位构造 §3.1](review/q101/regularization-path.md) · [路径计算](review/checks-indep/out/q107_selection.txt) |
| NPOINT | Q107。设 $a_1,a_2$ 是 $A$ 两个组内块的 Frobenius 范数。两者均正时 $b_N=(a_1-a_2)/(a_1+a_2)$，仅一者正时无内部选点。两者都为零且无特殊对称性时，待求极因子沿组间方向的下一阶投影。 | [选点式 (3)](review/q101/regularization-path.md) · [待解情形](review/q101/cross-review.md) |
| GENERAL | Q1、Q4、Q6。超出上述配权时，能否仅由匹配图、权重及初值确定选点、首项抵消及各边符号？ | [原问题](review/05-open-questions.md) · [共享边](review/q101/matching.md) · [一般残差](review/q101/face.md) |

### 极限解选择与泛化

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| SELECT | Q22、Q101。试点 $\gamma=0$，两种流都会在未见比较上出错。若极限有平局，还须推实际残差。 | [Q22 原问题](review/05-open-questions.md) · [主结论](review/q101/README.md) · [取舍](review/q101/record.md) |
| ERRORS | X8。头宽 16，每个查询一个负样本，32 个种子共 65,536 次测试。$\alpha=8$ 时联合流误选 318 次，直接流 12 次。改为四个负样本时两者均为 0。仅覆盖所测进度。 | [训练脚本](review/checks-indep/pilot/q22_gd.py) · [逐种子梯度流](review/checks-indep/out/q22_flow_H16.jsonl) · [离散 GD 核对](review/checks-indep/out/q22_gd_literal.jsonl) |
| MARGIN | X203。静态间隔解在原试点四档的严格误选为核范数 1404、368、8、0，Frobenius 328、28、0、0。前两档各有 2 项核范数平局。 | [证明](review/q101/certificates.md) · [脚本](review/checks-indep/q101_certify.py) · [逐份数据](review/checks-indep/out/q101_pilot.csv) |
| ALIGN | X202–204。四类存档初值的实际连续流均选到全局解，四项平局的实际符号为正。有限进度和最终错的位置会改变。 | [流定理 A](review/q101/flow.md) · [轨迹包围](review/q101/validation.md) · [汇总](review/checks-indep/out/q101_flow_summary.txt) · [首达重叠](review/q101/checkpoints.md) |
| LOCAL | X201。平方核范数适当归一化后与去掉对称无迹惩罚的目标在正标量阵处二阶一致。有限非对称扰动下，极因子可有二阶对称无迹项。 | [局部定理与反例](review/q101/local.md) · [独立复核](review/checks-indep/out/q101_cross_local.txt) |
| PROXY | D202。原试点 $k=1$ 的 32 份数据中，$w=0$ 代理解误选 1,536 项，核范数解误选 1,404 项。两者对 500 项测试的误选判断不同。 | [代理最优点](review/q101/proxy.md) · [逐份记录](review/checks-indep/out/q101_proxy.csv) |
| FLAT | X231。平均硬行等于 $I/d$ 时，存在误选可达的充要条件和线性规划检验。全部 256 个查询、同一零打分、联合流训练分差全程相同，未见测试可错 0 或 128 项。 | [定理与构造](review/q101/flat.md) · [核对](review/checks-indep/out/q101_flat.txt) |
| RATE | X209、Q102。在指定收敛域内几乎处处，保持活跃约束的最小反对称能量比例给出方向指数。96 份原样本为 0.03696–0.29874。 | [定理 S](review/q101/rates.md) · [任意慢指数](review/q101/slow.md) · [逐份区间](review/checks-indep/out/q101_rates.csv) |
| CONE | X233、D203。硬行凸包内点 $C_2$ 推出两解集共同恢复 $C_1$，再推出 $I$ 共同最优 $C_0$。两个逆命题均有反例。Mac 的 $k=8$ 样本中 28/32 份恢复，仅 26/32 份满足内点条件，差别在种子 112、130。均匀硬层深度为 $1/8$。 | [证明及边界例](review/q101/sampling.md) · [证书输出](review/checks-indep/out/q106_archive.txt) |
| PROJECT | X232。只用硬行时，Frobenius 解为 $I$ 在硬行锥 $K$ 上的投影 $P_K(I)$。当且仅当投影也满足其余训练约束时，它仍是全约束解。 | [B1](review/q101/sampling.md) · [修正上下界](review/q101/displacement.md) · [复核输出](review/checks-indep/out/q106_archive.txt) |
| FEASIBLE | D203。352 份中有 138 份投影不可行。$k=7$、种子 108 的投影最小训练分差约为 0.99168，低于要求的 1。 | [失效样本](review/q101/displacement.md) · [逐份记录](review/checks-indep/out/q106_archive.csv) |
| DISP | Q106。$k=8$ 的 4 份锥外样本中，核范数解距 $I$ 和距总体最优线段的中位数分别为 0.536、0.126。已有位移下界与逐列误选判据，仍需用选点和最小列分差的联合分布估计典型位移与误选长尾。 | [位移与列判据](review/q101/displacement.md) · [距离统计](review/checks-indep/out/q106_archive.txt) · [统计单位](review/q101/cross-review.md) |
| RISK | X205。按整份数据 5% 风险且以后各档均达标，静态误选阈值 4 与 6，同时恢复两解集为 9，联合置信度至少 95.5%。 | [定义与区间](review/q101/risk.md) · [统计](review/checks-indep/out/q101_statistics.txt) · [解析界](review/q101/sampling.md) · [最坏样本](review/q101/dense.md) |
| WIDTH | X206。每组 $p$ 位，保留全部查询，恢复概率趋一的最小固定整数为 9。至多 7 键时两类目标均以高概率出现严格误选。 | [充分](review/q101/groups.md) · [必要](review/q101/width-lower.md) · [边界](review/q101/boundary.md) · [误选](review/q101/width-errors.md) · [计算](review/checks-indep/out/q101_width.txt) |
| BOUND | X227–229。第 8 档的硬行最大分差为 $\widetilde O(p^{-3/4})$ 上界。小权重行用重抽，端点偏移用投影与正弦校正。 | [半样本](review/q101/ridge.md) · [正则逆](review/q101/resolvent.md) · [删列](review/q101/cavity.md) · [重抽](review/q101/promotion.md) · [间隔与宽度](review/q101/projected.md) · [计算](review/checks-indep/out/q101_projected.txt) |
| EIGHT | Q202、X229。第 8 档全部最优解以高概率没有严格误选。加入任意合法非硬行保持最优集。实际联合流满足 (I) 时排除平局端点，最坏查询相对偏移上界为 $\widetilde O(p^{-1/8})$。 | [全部查询证明](review/q101/close.md) · [列长与非硬掩码复核](review/checks-indep/out/q101_cavity.txt) |
| WINDOW | Q206。八键恢复概率的上极限严格小于 1。其精确极限和最大分差的最优幂次仍未知。 | [八键恢复边界](review/q101/boundary.md) · [最小分差](review/q101/projected.md) |
| ZERO | X211。可构造大初值精确选中任一相对内部解。按训练量选取足够多次高斯启动，严格误选阈值 6。 | [定理 Z](review/q101/zero.md) · [代数](review/checks-indep/out/q101_zero.txt) · [留出](review/checks-indep/out/q101_nearby.txt) |
| ENDPOINT | X212–213。相同零打分与总能量，秩受限初值可在 32 份第 16 档数据每份持续错 512 项，各向同性初值全部正确。组宽增大时差异仍在。 | [端点定理](review/q101/rank-endpoint.md) · [64 份证书](review/checks-indep/out/q101_rank_endpoint.csv) · [定理 W](review/q101/wide-flow.md) · [反集中](review/checks-indep/out/q101_persistence.txt) |
| SCALE | Q203。组宽增长时，单组秩受限初值的四分之一误选结论用了随组宽增长的充分尺度。待确定普通初值尺度下该结论是否保持。 | [尺度假设](review/q101/wide-flow.md) · [其他初值](review/q101/selection.md) |
| OPT | X202、X217。有限可分测量，初始守恒差的正或负惯性达到一侧列数时，联合流达到全局核范数解。允许矩形和分组 softmax。 | [定理 G](review/q101/tame.md) · [初值边界](review/q101/flow.md) · [计算](review/checks-indep/out/q101_tame.txt) |
| DUAL | X214、X218、X224。奇异值增长率给出全局最优对偶矩阵。归一化乘积负梯度和逐行权重均收敛。 | [增长率](review/q101/dual-rate.md) · [逐时证明](review/q101/pointwise.md) · [完整极限](review/q101/dual-limit.md) · [代数](review/checks-indep/out/q101_tame.txt) |
| TIE | X225。12 条秩一训练行和唯一最优打分方向，固定零初始打分、能量和守恒差仍可有两种对偶矩阵和相反的晚期测试符号。 | [构造 §6](review/q101/lex.md) · [计算](review/checks-indep/out/q101_lex.txt) |
| PICK | Q205。对偶极限存在。[B 的闭合块](review/joint-law/primary.md)已可确定选点与符号。尚需由具体初值预测哪个对偶解及其余极限平局的实际符号。 | [极限式](review/q101/dual-limit.md) · [选解支撑](review/q101/selection.md) |
| RANK | X219。(I) 下选到最优集中秩最大的点，排除已恢复线段的两个端点。其他任务中最大秩可落在相对边界。 | [定理 H](review/q101/max-rank.md) · [八位应用](review/q101/full.md) · [反例](review/q101/selection.md) · [核验](review/checks-indep/out/q101_blocks.txt) |
| STEP | X220。固定步长充分条件、损失与物理时间首项。原 $k=1$ 的联合步长 1 和 0.5、直接步长 2 和 1 均有最终符号结论。 | [固定步长](review/q101/gd.md) · [插值](review/q101/interpolation.md) · [时钟](review/q101/clock.md) · [有限步证书](review/checks-indep/out/q101_gd.csv) |
| GLOBAL | Q201、X215、X221。原始抽样、单次高斯宽度 16，实际 5% 风险阈值直接 4、联合 6。对每个满足 (I) 的初值都适用。 | [统计与量词](review/q101/paired.md) · [留出结果](review/checks-indep/out/q101_nearby.txt) · [配对](review/checks-indep/out/q101_paired.txt) · [独立轨迹法](review/q101/single.md) |
| PAIR | X221、X226、X230。固定八位第 1–8 档，单份数据的误选风险与每项平均误选率均为联合更高。第 8 档留出分歧数为 91 对 0，按新抽直接侧上界每百万项至少多错 0.2562 项。 | [配对分析](review/q101/paired.md) · [独立留出](review/q101/holdout.md) · [区间](review/checks-indep/out/q101_holdout.txt) · [后续定号](review/checks-indep/out/q101_holdout_refine.txt) · [均值与证明](review/q101/mean.md) · [分层结果](review/checks-indep/out/q101_mean.txt) |
| PRIOR | Q105、X223。近邻已有两类间隔问题、特殊分解流、正负迁移及路径距离定理。Q107 的文献优先权未定。贡献集中在选解到严格符号的证明、抽样阈值、慢指数与正反修正的边界。 | [逐定理对照](review/q105/literature.md) · [全局证明](review/q105/tame.md) · [OV 应用](review/q105/huang.md) · [零打分](review/q105/zero.md) · [速率](review/q105/rates.md) · [组宽](review/q105/width.md) · [启动](review/q105/start.md) |

### 可识别性与初值选点

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| SPAN64 | X110、X238。352 份存档中，逐行同分差必有相同打分。207 份锥外数据的唯一解、四项平局的正号及其余 145 份的最大秩选解共同保证 (I) 下的晚期符号。 | [复核 §2](review/q109/cross-review.md) · [脚本](review/checks-indep/q109_archive.py) · [结果](review/checks-indep/out/q109_archive.txt) · [平局证书](review/checks-indep/out/q101_ties.csv) |
| RANKLOSS | X239。模 3 核矩阵计数给出训练行秩亏概率上界。每查询抽至少 114 键时任何样本都满秩，更低档位有正概率例外。 | [证明 §3](review/q109/cross-review.md) · [计数](review/checks-indep/q109_support.py) · [结果](review/checks-indep/out/q109_support.txt) |
| EMPTYFACE | D205。存档未见 $C_0\setminus C_1$，但每查询保留指定匹配边并排除三条硬边就能构造反例。 | [构造 §4](review/q109/cross-review.md) · [整数核验](review/checks-indep/out/q109_support.txt) |
| FACEBOUND | X240。共同最优却未恢复的正概率支持为 $1\le k\le222$。第 222 档仍能保证满足 (I) 的联合流严格全对。 | [下界](review/q109/cross-review.md) · [确定性阈值](review/q101/sampling.md) · [核验](review/checks-indep/out/q109_support.txt) |
| PREFIX | X240。逐份比较首次入锥和恢复的档位。512 份中无错开，95% 单侧界对任一档均适用，单独统计。 | [证书](review/checks-indep/out/q101_sampling.csv) · [脚本](review/checks-indep/q109_support.py) · [上界](review/checks-indep/out/q109_support.txt) |
| MULTI | X241。满秩数据下两个最优点的训练分差向量不同。$C_0\setminus C_1$ 和 $\neg C_0$ 中，都有从零打分启动的 (I) 联合流可分别错 0 或 128 项。 | [构造 §5](review/q109/cross-review.md) · [定理 Z](review/q101/zero.md) · [整数核验](review/checks-indep/out/q109_support.txt) |
| SYMCARRY | X109、X238。只加对称分量在第 1 档另错 354 项，两种代入在 207 份锥外样本上均违反单位间隔约束。误选总数接近不足以判定机制。 | [逐项比较](review/q109/cross-review.md) · [脚本](review/checks-indep/q109_archive.py) · [统计](review/checks-indep/out/q109_archive.txt) |

### 查询与掩码的联合分布

| 节点 | 已知结论 | 依据与记录 |
|---|---|---|
| LAWREPLAY | X242。原表 256 行逐字段复现。B 的前十个分差极值、E 与混合分布的修复时刻另用双因子积分核对。 | [复跑](review/checks-indep/joint_replay.py) · [输出](review/checks-indep/out/joint_replay.txt) · [独立积分](review/checks-indep/joint_flow.py) · [读数](review/checks-indep/out/joint_flow.txt) |
| ASSIGN | X243。A 达到硬行内点，B 在共同最优锥外。B 的两个解逐行均为单位分差，各错 256 项，严格负项重合 128 项。 | [静态证明](review/joint-law/primary.md) · [原始行](QK-Joint-Law-Checks/primary.csv) · [代数核验](review/checks-indep/joint_law.py) |
| SLOWBLOCK | X244。B 的正交零打分、相等正标量 Gram 初值。实际对偶证书的次阶矩阵块选 r=1/6，另一个静态证书不能直接用于定号。 | [对偶选点](review/joint-law/primary.md) · [谱与符号](review/checks-indep/out/joint_law.txt) |
| SYMLIMIT | X245。对称核三维，反对称核一维，其直和在训练核中余 14 维。最优位移的两部分分别改变训练行，合起来抵消。 | [受限优化](review/joint-law/primary.md) · [符号](review/checks-indep/out/joint_law.txt) |
| FOURTH | X246。由训练分差平方期望恢复不可见对称空间，代入 X231。前三阶不够。判定的是是否存在 (I) 初值持续误选。 | [判据](review/joint-law/README.md) · [可达性](review/q101/flat.md) |
| CYCLE | X247。查询、负键、掩码各自均匀。E、F 只改第二组翻转位置，指定联合初值下跨组打分恒零，E 一次修复，F 持续误选。 | [四环](review/joint-law/README.md) · [变号证明](review/joint-law/repair.md) · [条件矩](review/checks-indep/out/joint_law.txt) |
| REPEAT | X248。均匀选环对再按组内规则选点，复制八位初值。每块梯度缩至 1/n，E 修复时间乘 n。 | [分块推广](review/joint-law/README.md) · [原块核验](QK-Joint-Law-Checks/cycle_check.py) |
| MIXTURE | X249。固定四边的掩码频率。C 权重为 0 时持续误选，为正时所有 (I) 轨迹最终全对，指定轨迹只变号一次。 | [唯一变号](review/joint-law/repair.md) · [原程序](QK-Joint-Law-Checks/matching_check.py) |
| REPAIR | X250。混合平均 logistic 流，指定初值下物理修复时间的首项常数为 $(6/7)(3/2)^{11/3}$。 | [解析推导](review/joint-law/repair.md) · [原表](QK-Joint-Law-Checks/matching.csv) · [双因子](review/checks-indep/out/joint_flow.txt) |

## 五、维护方式

1. 先将结论与证据写进[分支记录](review/agents/yinnet-codex.md)。按 [AGENTS.md](AGENTS.md) 保留原编号，合并时再更新共享登记表。
2. 维护速览树和对照树的节点与 L5 依据。在第二节同步节点、连线与颜色，第三、四节补上变化与证据。保留被否定的命题和反例。下一轮目标写在一″，完成后移到对照树。
3. 修改后从仓库根目录执行以下命令。`sync` 更新合计、回答对照表和子图、预期表和预期图。`check` 检查状态、依据和生成区。新一轮的归档方法见[维护指南](review/agents/counts-guild.md)。

```sh
python3 -I review/agents/structure_tool.py sync
python3 -I review/agents/structure_tool.py check
```

<details>
<summary>历史对照树与变化表 · R3 → R4</summary>

以本分支 `a105436` 的节点为上轮基准，按当时的证据补写 L5 回答。✗ [— → ✗] 表示本轮首次单列并否定的外部分支说法。变化标记按节点计，原图的 ROOT 和五个 L5 回答另计。

```text
ROOT ↑ [◐ → ◐] QK 参数化如何改变属性匹配与泛化？
├─ L5 对原问题的回答
│  ├─ WHETHER ＝ [✓ → ✓] 未见比较会发生跨属性误选吗？
│  │  上轮：两种流都有误选，八位第 1–8 档联合流的整份风险和平均误选率均较高。
│  │  本轮：保持上述统计结论，逐份样本的排序可以相反。
│  │  上轮依据：MARGIN、ALIGN、PAIR
│  │  本轮依据：MARGIN、ALIGN、PAIR
│  ├─ WHY ↑ [✓ → ✓] 两种更新为什么会给出不同决策？
│  │  上轮：直接流与满足 (I) 的联合流分别选 Frobenius 解与最大秩核范数解。相同训练分差也允许不同决策。
│  │  本轮：两种更新选择不同范数的最优解。训练行满秩时，给定全部分差就能确定打分矩阵，但最优性条件仍可留下对称方向上的选点自由。
│  │  上轮依据：FLOW、OPT、RANK、FLAT
│  │  本轮依据：FLOW、OPT、RANK、FLAT、LOCAL、SPAN64、MULTI
│  ├─ HOWLONG ↑ [◐ → ◐] 干扰会持续多久？
│  │  上轮：极限方向不同会留下差异。慢指数已知，消退时刻未知。
│  │  本轮：均匀总体的七块响应给出局部衰减。首达后何时永久全对仍待求。
│  │  上轮依据：RATE、GRAM、CLEAR
│  │  本轮依据：RATE、GRAM、CLEAR、DILUTE
│  ├─ WHEN ↑ [◐ → ◐] 何时改变未见比较的决策？
│  │  上轮：固定八位的 5% 阈值为 4、6、9。组宽增长时高概率全对需 8 键，共同恢复需 9 键。
│  │  本轮：保留两组阈值。共同最优却未恢复在前 222 档都有正概率。误选长尾仍待求。
│  │  上轮依据：GLOBAL、RISK、WIDTH、EIGHT、WINDOW
│  │  本轮依据：GLOBAL、RISK、WIDTH、EIGHT、WINDOW、CONE、PROJECT、DISP、FACEBOUND、PREFIX
│  └─ LINKC ↑ [◐ → ◐] 与报告命题 C 有何关系？
│     上轮：原总体的正反修正同为 4λ/(5α)，一般配权的首项取决于曲率与选点。
│     本轮：同一迹进度下两条显式路径之差复现两个跨组首项。全空间等式有条件，平衡样本入口待认证。
│     上轮依据：RESID、SCOPE
│     本轮依据：RESID、SCOPE、REG、IDENTITY、SECOND、ENTRY
├─ L0 更新与试点
│  ├─ FLOW       ＝ [✓ → ✓]  联合流与直接流的更新方程不同
│  ├─ EARLY      ＝ [✓ → ✓]  X5、X7 早期误选与初值干预
│  └─ ERRORS     ＝ [✓ → ✓]  X8 有限样本下的误选差异
├─ L1 报告机制与多组反向耦合
│  ├─ PATH       ＝ [◐ → ◐]  训练途中为何产生反向项？
│  ├─ RESID      ＝ [✓ → ✓]  命题 C 的正反修正首项均为 4λ/(5α)
│  ├─ MATCH      ＝ [✓ → ✓]  多组配对系数与异号构造
│  ├─ BLOCKS     ＝ [✓ → ✓]  多组的增长幂次与共享边公式
│  └─ GENERAL    ＝ [◐ → ◐]  Q1、Q4、Q6 一般配权与首项抵消
├─ L2 初始化与消退（Q21）
│  ├─ INIT       ＝ [◐ → ◐]  Q21 初始化如何影响早期匹配？
│  ├─ GRAM       ↑ [✓ → ✓]  小初值首达律，均匀总体高斯头宽 16 单项风险 7.5034%
│  ├─ DILUTE     ＋ [— → ✓]  均匀总体七块响应，平衡轨道附近的局部稀释
│  └─ CLEAR      ＝ [◐ → ◐]  Q204 首次全对到永久全对的间隔
├─ L3 极限选解（Q22、Q101）
│  ├─ SELECT     ＝ [◐ → ◐]  Q22 极限解能否解释泛化差异？
│  ├─ MARGIN     ＝ [✓ → ✓]  原试点 128 份样本的静态解与符号
│  ├─ ALIGN      ＝ [✓ → ✓]  512 条联合轨迹的最终符号
│  ├─ OPT        ＝ [✓ → ✓]  可分比较在条件 I 下的全局最优
│  ├─ DUAL       ＝ [✓ → ✓]  奇异值幂次与完整对偶收敛
│  ├─ RANK       ＝ [✓ → ✓]  最优集中的最大秩选解
│  ├─ ZERO       ＝ [✓ → ✓]  零打分大初值的选解能力
│  ├─ ENDPOINT   ＝ [✓ → ✓]  同为全局方向，晚期可错四分之一
│  ├─ SCALE      ＋ [— → ◐]  Q203 秩受限初值需要多大尺度？
│  ├─ TIE        ＝ [✓ → ✓]  方向唯一、晚期胜负相反的构造
│  ├─ PICK       ＝ [◐ → ◐]  Q205 能否由因子初值确定平局胜负？
│  └─ STEP       ＝ [✓ → ✓]  固定步长条件及试点验证
├─ L3′ 阈值与误选长尾（Q106）
│  ├─ CONE       ＋ [— → ✓]  硬行内点 ⇒ 共同恢复 ⇒ 共同最优，逆向均有反例
│  ├─ PROJECT    ＋ [— → ✓]  硬行投影及全约束修正
│  ├─ FEASIBLE   ✗ [— → ✗]  “从第六档起硬行投影必定可行”，352 份中 138 份不可行
│  ├─ DISP       ＋ [— → ◐]  Q106 典型位移与误选长尾
│  ├─ RISK       ＝ [✓ → ✓]  八位静态风险阈值 4、6、9
│  ├─ GLOBAL     ＝ [✓ → ✓]  Q201 八位 5% 误选风险阈值为直接 4、联合 6
│  ├─ PAIR       ＝ [✓ → ✓]  第 1–8 档联合流整份风险与平均误选率均较高
│  ├─ WIDTH      ＝ [✓ → ✓]  组宽增长时恢复阈值 9
│  ├─ BOUND      ＝ [✓ → ✓]  硬行分差与删列后的高斯宽度
│  ├─ EIGHT      ＝ [✓ → ✓]  组宽增长时全对阈值为八键
│  └─ WINDOW     ＝ [◐ → ◐]  Q206 八键恢复概率极限与偏移阶
├─ L4a 局部几何
│  ├─ LOCAL      ↑ [✓ → ✓]  正标量阵处的局部二阶等价
│  ├─ PROXY      ✗ [— → ✗]  代理解与核范数解的预测总相同
│  └─ FLAT       ＝ [✓ → ✓]  训练分差全程相同，未见误选可为 0 或 128 项
├─ L4b 方向速率与残差（Q107）
│  ├─ RATE       ＝ [✓ → ✓]  满秩正乘子下的慢指数
│  ├─ SCOPE      ＝ [◐ → ◐]  X1–X3 组宽与分布的影响
│  ├─ OLDSECOND  ✗ [— → ✗]  平衡中点的旧二阶式，k=11 反例
│  ├─ SECOND     ＋ [— → ✓]  修正二阶式及三阶余项，需硬行内点与轨迹内部方向
│  ├─ ENTRY      ＋ [— → ◐]  平衡初值 86/122 条数值通过入口判据，严格认证待完成
│  ├─ REG        ＋ [— → ✓]  Q107-P 同迹进度的两条路径之差给出 4λ/(5α) 首项
│  ├─ IDENTITY   ＋ [— → ✓]  Q107-W 全可见空间等式的充要条件
│  ├─ UNIVERSAL  ✗ [— → ✗]  Q107-S 硬行内点足以保证等式
│  └─ NPOINT     ＋ [— → ◐]  核范数路径如何选点？
├─ Q109 可识别性与初值选点
│  ├─ SPAN64     ＋ [— → ✓]  352 份存档全都包含模 107 秩为 64 的首键子矩阵
│  ├─ RANKLOSS   ＋ [— → ✓]  原抽样秩亏概率低于 5.58×10⁻³²，每份必满秩的阈值为 114
│  ├─ MULTI      ＋ [— → ✓]  满秩数据上两组 (I) 初值从同一零打分出发，晚期可错 0 或 128 项
│  ├─ EMPTYFACE  ✗ [— → ✗]  “原抽样的 C₀∖C₁ 为空”，零次观测不能排除正概率
│  ├─ FACEBOUND  ＋ [— → ✓]  C₀∖C₁ 有正概率恰在 k=1–222
│  ├─ PREFIX     ＋ [— → ✓]  512 份嵌套前缀零次命中，单侧 95% 上界 0.584%
│  └─ SYMCARRY   ＋ [— → ✓]  k=1 的 1146 项新增误选中，仅加对称分量复现 866 项
└─ Q105 文献定位
   └─ PRIOR      ↑ [✓ → ✓]  近邻定理与勘误已核对，Q107 优先权未定
```

**合计**（由 `structure_tool.py sync` 生成，勿手改）：论断节点 55 个：＝ 不变 31，↑ 升级 3，↓ 收窄 0，✗ 撤回 5，＋ 新增 16；其中由 🔵/🟡/◐/○ 升为 ✓ 的原有节点 0 个。L5 回答 5 个：＝ 不变 1，↑ 升级 4。ROOT ↑ [◐ → ◐]。

**L5 回答两轮对照**（由 `structure_tool.py sync` 生成，勿手改；各轮表述见上面对照树的 L5 层）

| 回答 | 子问题 | 标记 | R3 → R4 | 保留的依据 | 补入的依据 | 撤回或不再引用 |
|---|---|---|---|---|---|---|
| WHETHER | 未见比较会发生跨属性误选吗？ | ＝ | ✓ → ✓ | MARGIN ＝✓、ALIGN ＝✓、PAIR ＝✓ | — | — |
| WHY | 两种更新为什么会给出不同决策？ | ↑ | ✓ → ✓ | FLOW ＝✓、OPT ＝✓、RANK ＝✓、FLAT ＝✓ | LOCAL ↑✓、SPAN64 ＋✓、MULTI ＋✓ | — |
| HOWLONG | 干扰会持续多久？ | ↑ | ◐ → ◐ | RATE ＝✓、GRAM ↑✓、CLEAR ＝◐ | DILUTE ＋✓ | — |
| WHEN | 何时改变未见比较的决策？ | ↑ | ◐ → ◐ | GLOBAL ＝✓、RISK ＝✓、WIDTH ＝✓、EIGHT ＝✓、WINDOW ＝◐ | CONE ＋✓、PROJECT ＋✓、DISP ＋◐、FACEBOUND ＋✓、PREFIX ＋✓ | — |
| LINKC | 与报告命题 C 有何关系？ | ↑ | ◐ → ◐ | RESID ＝✓、SCOPE ＝◐ | REG ＋✓、IDENTITY ＋✓、SECOND ＋✓、ENTRY ＋◐ | — |
| ROOT | 总问题 | ↑ | ◐ → ◐ | 由以上 5 个回答推出 | — | — |

依据后面先写该节点本轮的变化标记，再写本轮状态。回答的标记由依据推出：既有撤回（或不再引用）又有补入为 ⇄；只撤回、状态下降或保留的依据收窄为 ↓；只补入、状态上升或保留的依据升级为 ↑；否则为 ＝。回答的状态不能高于该轮最弱的依据；ROOT 取各回答的最低状态。

| 节点 | 本轮变化 | 依据 |
|---|---|---|
| GRAM / DILUTE | 首达律与 Mac 对照一致。补入均匀总体七块响应和局部稀释的适用域。 | [X237](review/q101/q21-proposal.md) |
| LOCAL / PROXY | 扩充极因子展开，单列代理最优点等价的反例。 | [D202](review/q101/local.md) · [代理比较](review/q101/proxy.md) |
| CONE / PROJECT / FEASIBLE / DISP | 区分三个几何事件，补全约束修正和误选长尾问题。 | [X232–233](review/q101/sampling.md) · [D203](review/q101/displacement.md) |
| OLDSECOND / SECOND / ENTRY | 修正二阶公式。Mac X108 另用 12 份轨迹核对衰减趋势，平衡样本的严格入口仍待证。 | [D204、X234](review/q101/second-order.md) · [Mac 独立积分](https://github.com/syzonline/qk_theory/blob/af24f96112a26d830d7fe0710272340fd8ba6c58/review/checks-indep/out/q101_crosscheck_second_summary.txt) |
| REG / IDENTITY / UNIVERSAL / NPOINT | 给出两个指定坐标的路径差、全空间判据及两类反例，保留退化选点问题。 | [X235–236](review/q101/regularization-path.md) · [反例](review/q101/counterexamples.md) |
| SCALE | 将已有的秩受限初值尺度问题独立列出。 | [Q203](review/q101/wide-flow.md) |
| PRIOR | 核对 T7 的原文版本和适用条件，Q107 文献优先权未定。 | [Q105 §10](review/q105/literature.md) |
| SPAN64 / RANKLOSS | 把 Mac X110 存档满秩提升到整数证书，补入原抽样的秩亏上界和确定性阈值。 | [X238–239](review/q109/cross-review.md) |
| EMPTYFACE / FACEBOUND / PREFIX | 区分零观测与零概率，给出支持范围和整条前缀的频率上界。 | [X240、D205](review/q109/cross-review.md) |
| MULTI | 区分相同训练分差与相同初始打分，补入锥外和满秩反例。 | [X241](review/q109/cross-review.md) |
| SYMCARRY | 复核 Mac X109，同时检查错误集合的重合与代入矩阵的可行性。 | [X238](review/checks-indep/out/q109_archive.txt) |

</details>
