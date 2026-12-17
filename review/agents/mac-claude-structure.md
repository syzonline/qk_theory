# QK 学习动力学研究进度图（mac-claude 视角，含 yinnet 对应节点）

更新于 2026-12-17 · 分支 `agent/mac-claude` · 对照 `origin/agent/yinnet-codex@152a585` · [进度文件](mac-claude.md) · [跨分支回应](../q101/cross-review-mac.md) · [Q101 理论（含勘误 E1–E10）](../q101/q101-theory.md) · [Q21 提案](../q21/proposal.md) · [R5 提案](../q109/proposal.md) · [共享登记表](../02-claims-register.md)

**总问题**：两个投影各自都能解码全部属性时，QK 匹配会不会把不同属性配在一起？在同样的数据和初始打分下，联合训练 $G=U^\top V$ 和直接训练 $G$ 为什么学到不同的属性交互？差异持续多久？什么时候会改变未见比较的决策？评审还要回答：这与报告的命题 C 是什么关系？五问依次对应 L5 的 WHETHER、WHY、HOWLONG、WHEN、LINKC。

**目前的答案**（R4，按子问题分列；括号里是 L5 的回答节点和本轮状态；两轮对照见"一′"；范围限于本玩具设定：单头、两候选、8 位、GD 或梯度流）：
- **会不会**（WHETHER ✓）：会。有限样本下，两种参数化的最大间隔极限都带跨属性误选。联合流的单份风险和平均误选率在第 1–8 档都更高，这是统计意义下的结论，逐份不一定成立。
- **为什么**（WHY ✓）：直接流趋于 Frobenius 解；满足惯性条件 (I) 时，联合流趋于全局核范数最优集里秩最大的解，最优集不唯一时初值参与选点。核范数对对称无迹方向 $S$ 局部平坦，但这不推出两种最优点等价；决定未见比较的是约束钉不住的对称方向上的选点。构造数据上这些方向可以全程看不见（FLAT）；原抽样下训练行张满 64 维，它们只在极限意义上未被钉住，联合极限多出的误选由两解之差的对称部分携带（SYMCARRY、SPAN64）。
- **多久**（HOWLONG ◐）：两种极限不同时，差异不会消失，而且联合流的方向收敛很慢（慢指数 0.037–0.299）。在 $C_2$、内部选点和入口条件下，次主阶残差按 $1/\alpha$ 衰减（$\alpha\sim\log t$）。首次全对之后能否永久全对、$C_2$ 边界附近的临界慢化仍待解决。
- **何时**（WHEN ◐）：取决于负键数 $k$ 和选点。5% 风险阈值为直接 4、联合 6、同时恢复 9；组宽增大时全对需 8、恢复需 9。阈值以下的典型位移和长尾、$k=8$ 的恢复概率仍待定。
- **与命题 C**（LINKC ◐）：报告的命题 C 是这一几何在总体、平衡初值、$C_2$ 成立时的次主阶首项，首项已有条件证明；但平衡初值不满足 (I)，平衡轨迹的入口认证尚未完成。

**下一轮的预期结论**见"一″"：以"会互相干扰""联合流统计上误选更多""同样的训练分差可以对应不同的未见决策"三个支柱组织；分析、轨道和 Gap 见 [R5 提案](../q109/proposal.md)。

**符号与轮次**：见"〇"。终端展示和一致性检查都用 `review/agents/structure_tool.py`（只需标准库），命令见"〇.3"。完整的介绍、书写约定和维护流程见 [counts-guild.md](counts-guild.md)。

---

## 〇、符号系统与轮次

### 〇.1 符号

<!-- block:legend -->
```text
状态（节点当前的证据水平）
  ✓ 已证明    有明确假设的数学论证（证明在本分支文档或 [Y] 文件中）
  ✓ 已复现    数值、证书或实验；结论限于所测条件
  🟡 形式推导  有推导和数值，缺严格证明（只出现在历史状态中）
  🔵 待复核    已有结果，尚未独立复核（只出现在历史状态中）
  ◐ 部分      有部分结果，关键问题未解
  ✗ 已否定    被反例否定；节点保留，用 └→ 指向取代它的节点
  ○ 未开始    只立了问题
  —           该轮还没有这个节点
  强弱次序    ✓ > 🔵 > 🟡 > ◐ > ○（用于 L5 回答的状态上限）

变化标记（对照树中，本轮相对上轮）
  ＝  表述与状态都不变
  ↑  状态升级、证据增强（如被另一分支独立复核）或优先级提升
  ↓  表述收窄、加限定、降级或优先级下调
  ✗  撤回：被反例否定
  ＋  本轮新增节点
  ⇄  改写：只用于 L5 回答和 ROOT，表示旧依据有撤回或不再引用，同时补入了新依据

L5 回答（对照树最前面的一层：总问题的各个子问题及其两轮回答）
  上轮：/ 本轮：            两轮的回答表述
  上轮依据：/ 本轮依据：    支撑该轮回答的节点名，用顿号分隔，各占一行
  状态上限    回答在某一轮的状态不能强于该轮依据中最弱的那个
  标记推出    既有撤回（或不再引用）又有补入 → ⇄；只撤回、状态下降或保留的依据收窄 → ↓；
              只补入、状态上升或保留的依据升级 → ↑；否则 ＝
  ROOT        状态取各回答的最低者；标记取各回答中最强的变化（⇄ > ↓ > ↑ > ＝）

预期结论层（一″ 的 expect 块：下一轮的目标）
  根节点      下一轮要回答的总问题；状态由支柱与目标推出：全为 ✓ 时为 ✓，全为 ○ 时为 ○，否则为 ◐
  支柱        现有：已能声明的表述；预期：下一轮要争取的加强形式；状态不得强于依据中最弱者
  目标        支柱下挂的待证结论，只取 ○ 或 ◐；完成后以 ＋ 节点进入下一轮的对照树
  依据：/ 关联：   本轮未被否定的论断节点名；依据决定状态上限，关联只作索引

来源
  [M] 本分支   [Y] yinnet 分支   [M+Y] 双方独立得到或互相复核
  Y:路径 = origin/agent/yinnet-codex@152a585 上的文件（git show origin/agent/yinnet-codex:路径）

树的写法
  ├─ └─        分支；顶层分支是层（L5、L0–L4b、Q105、未覆盖），首词是层名，不带标记
  └→           被否定节点的取代者
  NAME         大写节点名；与 yinnet structure.md 同名的节点含义相同
  NAME 标记 [上轮 → 本轮] 描述     对照树的节点行（structure_tool.py 按此格式解析）
  NAME 状态 描述                   主线速览的节点行
  上轮：/ 本轮：                   节点行下方的续行，表述有变化时给出旧、新表述；缩进更深的行接续上一行

问题推进图（二）的颜色：绿 = ✓ 已证明，蓝 = ✓ 已复现，黄 = ◐，红色虚框 = ✗，灰 = ○；L5 子图由工具生成
```

### 〇.2 轮次

| 轮次 | 提交 | 内容 | 对照树 |
|---|---|---|---|
| R1 | `53132e3` | X101：有限样本最大间隔极限 | — |
| R2 | `dbf500c` | Q21 形式化，锚点 A1–A7，多 agent 提案 | — |
| R3 | `ba755de` | Q101/Q105：定理 A–C′、锥阈值、文献定位 | — |
| R4 | `ba755de` 的下一提交 | 对照 `yinnet@152a585` 的跨分支复核：勘误 E1–E10、X108、Q108；L5 回答的两轮对照；锚点 X109（SYMCARRY）、X110（SPAN64）与 R5 预期结论层（2026-12-17） | 一′（R3 → R4）；一″（R5 预期） |

R4 的提交号可用 `git log --oneline ba755de..agent/mac-claude` 查到；R5 开始时把 R4 行改成提交号。

### 〇.3 终端展示与检查

在仓库根目录运行（完整说明见 [counts-guild.md](counts-guild.md)）：

```sh
python3 -I review/agents/structure_tool.py show compare                # 两轮对照树（R3 → R4），L5 在最前
python3 -I review/agents/structure_tool.py show compare --layer L5     # 只看 L5：原问题各子问题的两轮回答
python3 -I review/agents/structure_tool.py show answers                # L5 逐项对照：两轮表述、依据增减、推出的标记
python3 -I review/agents/structure_tool.py show compare --only '✗↓'    # 只看撤回和收窄的节点
python3 -I review/agents/structure_tool.py show main                   # 当前状态树
python3 -I review/agents/structure_tool.py show legend                 # 符号表
python3 -I review/agents/structure_tool.py show expect                 # R5 预期结论层：根节点、三个支柱及其目标
python3 -I review/agents/structure_tool.py node FASTER                 # 一个节点在各处的记录，以及引用它的回答和预期层节点
python3 -I review/agents/structure_tool.py sync                        # 重写生成区：合计、L5 对照表、L5 子图、预期层一览与图
python3 -I review/agents/structure_tool.py check                       # 一致性检查
```

`check` 会做以下检查：
- 对照树、速览树中的论断节点都在问题推进图或"四"的表里有定义；
- 同一节点的本轮状态、速览状态和图中颜色三者一致，推进图的每个节点都指定了颜色；
- 标记与状态不矛盾：⇄ 只用于 L5 回答和 ROOT，🟡、🔵 不作本轮状态；
- L5 回答：依据都是存在的论断节点，上轮依据在上轮已有，本轮依据在本轮没有被否定；状态不强于该轮最弱的依据；标记与按依据推出的一致；ROOT 的状态和标记与各回答一致；
- 预期结论层：名称不与论断节点重名；依据与关联都是本轮未被否定的论断节点；支柱不强于最弱的依据；目标只取 ○ 或 ◐，且与支柱的"目标："行一致；根节点状态由支柱与目标推出；
- 五个生成区（合计、L5 对照表、推进图的 L5 子图、预期层一览表、预期层图）与重算结果一致。

---

## 一、主线速览（当前状态，R4）

<!-- block:main -->
```text
QK 参数化如何改变未见属性的匹配？
├─ L5 对原问题的回答（两轮对照见一′）
│  ├─ WHETHER    ✓ 会：两种参数化的极限都带误选；联合流统计上更多，逐份不一定
│  ├─ WHY        ✓ 直接流 → G_F；(I) 下联合流 → 核范数最优集的最大秩解；约束钉不住的对称方向与初值参与选点
│  ├─ HOWLONG    ◐ 两种极限不同时差异不消失（慢指数 0.037–0.299）；C2 下次主阶按 1/α 衰减；永久全对、临界慢化待定
│  ├─ WHEN       ◐ C2 ⇒ C1 ⇒ C0；5% 风险 4/6/9；组宽极限 8/9；典型位移、长尾、k=8 恢复概率待定
│  └─ LINKC      ◐ 命题 C = 平衡初值、C2 下的次主阶首项；平衡初值不满足 (I)，入口认证待完成
├─ O  现象与报告
│  ├─ PILOT      ✓ 试点 Adam 第 400 步误选 278/65,536 [M]                 C15、X7
│  └─ PROPC      ✓ 命题 C：总体加单向目标时反向项 4λ/(5α)（报告）[M 复核]   C6、C14
├─ A  早期（Q21）
│  ├─ GRAM       ✓ Phase-1 / 首达律 [M+Y]                                 X102 = X210
│  ├─ BLOCKS7    ✓ 七块曲率 5/8、3/8 [M+Y]                                X103 = X237
│  ├─ DILUTE     ✓ 局部稀释：标量轨道附近的正进度紧区间 [M+Y]             X104 = X237
│  ├─ UNIV       ◐ 小初值普适性：全轨迹未证；"<2%"更正为约 2% [M]
│  └─ CLEAR      ◐ 首次全对 → 永久全对 [Y]                                Q204
├─ B  极限选解（L3）
│  ├─ MARGIN     ✓ 原抽样 G_*/G_F 计数 1404/328… [M+Y]                    X101 = X203
│  ├─ OPT/RANK   ✓ (I) 下联合流 → 全局核范数最优集、秩最大 [Y]            X217、X219
│  ├─ BAL        ◐ 平衡初值 Δ=0 不满足 (I)：报告与定理 C 的设定是退化边界 [M+Y]
│  ├─ FASTER     ✗ "逐份、任意初值都更早更多" [M]                         被 X204、X212 否定
│  ├─ PAIR       ✓ 第 1–8 档单份风险与均值联合更高（≥96.88%）[Y]          X221、X226、X230
│  ├─ SELECTI    ✓ 最优集不唯一时初值参与选点（可每份错 512 项）[Y]       X211–X213、X225
│  └─ SPAN64     ✓ 原抽样训练行张满 64 维；¬C0 时核范数解唯一 [M]          X110
├─ C  局部几何（L4）
│  ├─ SANDWICH   ✓ 定理 A：tr G ≤ ‖G‖_* ≤ tr G + ½tr(AᵀP⁻¹A) [M]，经 X201 复核 [Y]
│  ├─ PROXY      ✗ 推论 A：核范数解 = 去掉 S 惩罚的 Frobenius 解 [M]     D202
│  ├─ FLAT       ✓ 训练分差全程相同，未见错 0 或 128 项 [Y]               X231
│  └─ SYMCARRY   ✓ 联合极限多出的误选由两解之差的对称部分携带 [M]          X109
├─ D  阈值（Q101(b)）
│  ├─ CONE       ✓ G_F=I ⟺ C0；C2 ⇒ C1 ⇒ C0，逆命题不成立 [M+Y]         X105、X233
│  ├─ PROJECT    ✓ 投影可行时 G_F = P_K(I)；修正界 [M+Y]                  X105-B1、X232
│  ├─ FEASIBLE   ✗ "k≥6 时投影总可行" [M]；138/352 不可行                  D203
│  ├─ JUMP       ✗ "G_* 位移停在 O(1)，到 k_c 一次性跳回" [M]；k=8 时到线段距离 0.126
│  ├─ THRESH     ◐ Wendel k_c≈6.8 是启发式；C2 的 50% 点为 7.104 [M]
│  ├─ RISK       ✓ 5% 风险阈值：直接 4、联合 6、同时恢复 9 [Y]             X205
│  ├─ WIDTH      ✓ 组宽增长：全对 8、恢复 9 [Y]；Mac 外推 k_c(n)→8 与之相合 X206、X229
│  ├─ WINDOW     ◐ k=8 恢复概率极限（<1）[Y]                              Q206
│  └─ DISP       ◐ 典型位移与误选长尾 [M+Y]                               Q106
├─ E  次主阶（Q101(c)、Q107）
│  ├─ RESID      ✓ 首项 e₁ = K⁻¹S_B⁻¹ Sym Y_*（C2、内部选点、入口）[M+Y]  X107 首项、X207
│  ├─ OLDSECOND  ✗ 旧二阶式漏 −Π(S²+A²/2) [M]                             D204
│  ├─ SECOND     ✓ 改正的二阶式 [Y]，本分支积分器独立确认 [M]             X234、X108
│  ├─ ENTRY      ◐ 平衡轨迹的入口认证 [Y]                                 Q107
│  ├─ CRIT       ◐ C2 边界的临界慢化：λ_min(K)→0、|Y_*|→∞ [M]             Q108
│  ├─ REG        ✓ 原总体 15/51 坐标的路径差 = 4λ/5 [M 数值 + Y 证明]     X235
│  ├─ IDENTITY   ✓ 一般可见空间：路径恒等式的充要条件 [Y]                 X236
│  ├─ UNIVERSAL  ✗ C′ 的一般形式 [M]                                      Q107-S
│  ├─ NPOINT     ◐ 两组内反对称块为零时的路径选点 [Y]
│  └─ RATE       ✓ 方向慢指数 0.037–0.299 [Y]（Q102 的主体）              X209
├─ F  文献（Q105）
│  └─ PRIOR      ◐ OV/QK 区分 ✓；Gunasekar 全局性 ✗；"都是核范数更好" ✗；Q107 优先权未定 [M+Y]
└─ G  未覆盖
   ├─ ADAM       ○ Adam / 符号下降的隐式范数（试点用的就是 Adam）[M 接手] Q103（P1）
   └─ SOFTMAX    ◐ 多候选 softmax：全局方向已由 X217 覆盖，阈值未做      Q104（P3）
```

---

## 一′、两轮对照树（R3 `ba755de` → R4）

按层组织。最前面是 L5：原问题（ROOT）各子问题的两轮回答；其后是依据层 L0–L4b、Q105 和未覆盖项。每个节点行给出变化标记和 [上轮 → 本轮] 状态；表述有变化的节点，续行给出旧、新表述。L5 的每个回答还列出两轮的依据节点。工具据此推出回答的标记、检查状态上限，并生成下方的 L5 对照表和推进图里的 L5 子图。

R3 只给出 L5 的整体状态（🟡，`ba755de` 的 mac-claude.md §3），各回答的上轮状态按上轮依据中最弱的状态补记。

<!-- block:compare -->
```text
ROOT         ⇄ [🟡 → ◐]  两个投影都能解码全部属性时，QK 匹配会不会把不同属性配在一起？
│              联合训练与直接训练为何学到不同的属性交互？差异持续多久？何时改变未见比较的决策？与命题 C 是什么关系？
│              上轮：会；因子化让误选更早、更多；命题 C 是总体极限下的次主阶残影
│              本轮：会；联合流的误选在统计意义上更多，逐份不一定；约束钉不住的对称方向和初值参与选点；
│                    命题 C 是平衡初值、C2 成立时的次主阶首项
│              分项见 L5；ROOT 的状态取各回答的最低者，标记由各回答推出
│
├─ L5 对原问题的回答（结论层，依据见下方各层；范围：单头、两候选、8 位、GD 或梯度流）
│  ├─ WHETHER    ⇄ [✓ → ✓]  会不会把不同属性配在一起？
│  │               上轮：会。有限样本下两种参数化的最大间隔极限都带跨属性误选；
│  │                     因子化让误选更早出现、在极限下更多、需要更多负样本才能消除
│  │               本轮：会。两种参数化的极限都带跨属性误选；联合流的单份风险和平均误选率
│  │                     在第 1–8 档都更高（统计意义，置信度 ≥96.88%），逐份、任意初值下不一定
│  │               上轮依据：PILOT、MARGIN、FASTER
│  │               本轮依据：PILOT、MARGIN、PAIR
│  ├─ WHY        ⇄ [🔵 → ✓]  联合训练与直接训练为什么学到不同的属性交互？
│  │               上轮：隐式范数不同：因子化流趋于核范数最大间隔解 G_*，直接流趋于 Frobenius 解 G_F；
│  │                     核范数对对称跨属性耦合 S 零曲率（定理 A），推论 A 把 G_* 写成去掉 S 惩罚的
│  │                     Frobenius 解；早期另有依赖初值的 Gram 放大，其 Q21 锚点尚待复核
│  │               本轮：直接流趋于 G_F；满足 (I) 时联合流趋于全局核范数最优集中秩最大的解，
│  │                     最优集不唯一时初值参与选点；S 的局部平坦保留，但不推出最优点等价，
│  │                     决定未见比较的是约束钉不住的对称方向上的选点：构造数据上可全程不可见（FLAT），
│  │                     原抽样下训练行张满 64 维，只在极限意义上未被钉住，多出的误选由两解之差的对称部分携带；
│  │                     早期的首达律和七块曲率已由两个分支证明
│  │               上轮依据：GRAM、BLOCKS7、MARGIN、SANDWICH、PROXY
│  │               本轮依据：GRAM、BLOCKS7、MARGIN、OPT/RANK、SELECTI、SANDWICH、FLAT、SYMCARRY、SPAN64
│  ├─ HOWLONG    ⇄ [🟡 → ◐]  差异持续多久？
│  │               上轮：早期 Gram 放大在 α≲3 主导，试点 α≈4.7 时仍占大头；有限样本下两种极限不同，
│  │                     差异不消失，因子化流的方向收敛很慢（末段约 α^-0.27）；总体极限下差异是
│  │                     按 1/α 衰减的次主阶项，首项和二阶为形式推导（"数值验证到二阶"）
│  │               本轮：首达律已证，首次全对之后能否永久全对待定；稀释项 Sym₀(Δ)/α 只在局部证明；
│  │                     两种极限不同时差异不消失，联合流的方向慢指数为 0.037–0.299；在 C2、内部选点
│  │                     和入口条件下次主阶残差按 1/α（α∼log t）衰减，首项有条件证明，二阶式已改正；
│  │                     C2 边界附近的临界慢化待定（Q108）
│  │               上轮依据：GRAM、DILUTE、MARGIN、PROPC、RESID、OLDSECOND
│  │               本轮依据：GRAM、DILUTE、CLEAR、MARGIN、RATE、PROPC、RESID、SECOND、CRIT
│  ├─ WHEN       ⇄ [✓ → ◐]  什么时候会改变未见比较的决策？
│  │               上轮：取决于负键数 k：锥条件 I∈K 时两种解都精确恢复总体解，Wendel 估计 k_c≈6.8；
│  │                     阈值以下 G_F 位移连续收缩（k=4 时误选归零），G_* 位移停在 O(1) 直到 k_c；
│  │                     k≥6 时 G_F 恰为锥投影
│  │               本轮：取决于 k 和选点：C2 ⇒ C1 ⇒ C0，两个逆命题都不成立；5% 风险阈值为直接 4、
│  │                     联合 6、同时恢复 9；组宽增大时全对需 8、恢复需 9；Wendel 只是启发式；
│  │                     两种解都连续收缩，典型位移、长尾和 k=8 的恢复概率待定；
│  │                     训练分差全程相同的两条轨迹可在未见比较上分别错 0 项和 128 项
│  │               上轮依据：MARGIN、CONE、PROJECT、THRESH、FEASIBLE、JUMP
│  │               本轮依据：MARGIN、CONE、PROJECT、THRESH、RISK、WIDTH、WINDOW、DISP、FLAT
│  └─ LINKC      ⇄ [🟡 → ◐]  与报告的命题 C 是什么关系？
│                  上轮：同一几何在总体极限下的次主阶残影：e₁ = K⁻¹P_V Sym Y_*，命题 C 是 Y_* = λE15
│                        的特例（定理 C）；定理 C′：联合 − 直接 = 核范数路径 − Frobenius 路径；均为形式推导
│                  本轮：平衡初值、C2 成立时的次主阶首项：e₁ = K⁻¹S_B⁻¹ Sym Y_* 在 C2、内部选点和入口
│                        条件下成立，总体 Y_* 还含 log(1−γ²)E55；原总体两条路径之差 4λ/5 已证；
│                        C′ 只在选点条件下成立；平衡初值不满足 (I)，平衡轨迹的入口判据在 k=8 时
│                        数值上 0/26 通过，严格认证待完成
│                  上轮依据：PROPC、RESID、REG、UNIVERSAL
│                  本轮依据：PROPC、RESID、REG、IDENTITY、BAL、ENTRY
│
├─ L0 现象
│  └─ PILOT      ＝ [✓ → ✓]  试点 Adam 第 400 步误选 278/65,536（C15、X7）
│
├─ L1 报告机制
│  └─ PROPC      ＝ [✓ → ✓]  命题 C：总体加单向目标时反向项 4λ/(5α)（C6、C14）
│                  附注（R4）：平衡初值 Δ=0 不满足 (I)；总体 Y_* 还含 log(1−γ²)E55
│
├─ L2 早期（Q21：X102–X104）
│  ├─ GRAM       ↑ [🔵 → ✓]  Phase-1 律，H=16 时 153.7；[M+Y] = Y X210
│  ├─ BLOCKS7    ↑ [🔵 → ✓]  七块曲率 5/8、3/8；[M+Y] = Y X237
│  ├─ DILUTE     ↓ [🟡 → ✓]  稀释引理
│  │               上轮：联合流 = 直接流 + Sym₀(Δ)/α
│  │               本轮：只在标量轨道附近的正进度紧区间成立（证明为 Y X237）
│  ├─ UNIV       ↓ [🔵 → ◐]  小初值普适性
│  │               上轮：σ=0.354 与 σ→0 的 α_clear 相差不到 2%
│  │               本轮：约 2%（1.954 对 1.912）；全轨迹极限未证
│  └─ CLEAR      ＋ [— → ◐]  首次全对 → 永久全对；[Y] Q204
│
├─ L3 极限选解（X8、X101）
│  ├─ MARGIN     ↑ [✓ → ✓]  G_* 1404/368/8/0，G_F 328/28/0/0；[M+Y]，推广到 512 条实际轨迹
│  ├─ OPT/RANK   ＋ [— → ✓]  满足 (I) 时联合流收敛到全局核范数最优集中秩最大的解；[Y] X217、X219
│  │               上轮：只引 Lyu–Li 的 KKT 结论，没有单列节点
│  ├─ BAL        ＋ [— → ◐]  平衡初值 Δ=0 不满足 (I)，命题 C 与定理 C 落在退化边界上
│  ├─ FASTER     ✗ [✓ → ✗]  "逐份、任意初值下因子化都更早、更多"；反例 Y X204、X212
│  │  └→ PAIR    ＋ [— → ✓]  第 1–8 档单份风险与平均率联合流更高，置信度 ≥96.88%；[Y]
│  ├─ SELECTI    ＋ [— → ✓]  最优集不唯一时初值参与选点，k=16 可每份错 512 项；[Y]
│  │               上轮（X8）：有限样本成分"与初值无关"
│  │               本轮：只在满足 (I) 且最优集为单点时成立
│  └─ SPAN64     ＋ [— → ✓]  原抽样训练行张满 64 维（k=1–16，32 份），¬C0 时核范数解唯一（207/207）；[M] X110
│                  FLAT 型"训练分差全程相同"在原抽样下不会出现；极限选点的初值歧义只可能在 C0（145/145 不唯一）
│
├─ L3′ 阈值（X105，Q101(b)）
│  ├─ CONE       ↓ [✓ → ✓]  G_F=I ⟺ I∈K ⟺ min‖G‖_*=8
│  │               上轮："I 在 relint K 时核范数最优集即总体线段"（交接中略去了张满条件）
│  │               本轮：拆成三个事件 C2 ⇒ C1 ⇒ C0，两个逆命题都不成立（k=8 的种子 112、130）
│  ├─ PROJECT    ↑ [✓ → ✓]  B1：投影可行时 G_F = P_K(I)；另有 Y X232 的修正界
│  ├─ FEASIBLE   ✗ [✓ → ✗]  "k≥6 时 G_F 恰为锥投影"；352 份中 138 份不可行（本分支存档复算）
│  ├─ JUMP       ✗ [✓ → ✗]  "G_* 位移停在 O(1)，到 k_c 一次性跳回"；k=8 时到总体线段的距离为 0.126
│  │  └→ DISP    ↑ [○ → ◐]  两种解都连续收缩，核范数慢 1.3–2 倍；典型位移与长尾待定；[M+Y] Q106
│  ├─ THRESH     ↓ [✓ → ◐]  Wendel 给出 k_c≈6.8，降为启发式；经验 50% 点为 7.104
│  ├─ RISK       ＋ [— → ✓]  5% 风险阈值：直接 4、联合 6、同时恢复 9；[Y] X205
│  ├─ WIDTH      ＋ [— → ✓]  组宽 p→∞：全对需 8，恢复需 9；[Y] X229；本分支外推 k_c(n)→8 与之吻合
│  └─ WINDOW     ＋ [— → ◐]  k=8 时恢复概率的极限（上极限 <1）；[Y] Q206
│
├─ L4a 局部几何（X106）
│  ├─ SANDWICH   ↑ [✓ → ✓]  定理 A：tr G ≤ ‖G‖_* ≤ tr G + ½tr(AᵀP⁻¹A)；经 Y X201 复核
│  ├─ PROXY      ✗ [✓ → ✗]  推论 A："核范数解 = 去掉 S 惩罚的 Frobenius 解"；1536 对 1404，500 项不同（D202）
│  │  └→ FLAT    ＋ [— → ✓]  训练分差全程相同，未见比较可错 0 项或 128 项；[Y] X231
│  │                L4 的核心论断由"S 平坦"换成"约束钉不住的对称方向上的选点"（原抽样下的范围见 SPAN64）
│  └─ SYMCARRY   ＋ [— → ✓]  联合极限多出的误选由两解之差 D=G_*−G_F 的对称部分携带（32 份存档，k=1–8）；[M] X109
│                  Sym D 占 ‖D‖² 的 72%–99%；G_F+Sym D 误选 1510/354/104，G_* 为 1404/368/78（k=1–3）；
│                  G_F+Skew D 为 290/36/14，与 G_F 的 328/28/12 相当；描述性，不是机制定理
│
├─ L4b 次主阶（X107，Q101(c)、Q107）
│  ├─ RESID      ↑ [🟡 → ✓]  首项 e₁ = K⁻¹S_B⁻¹ Sym Y_*，C6 为特例；需 C2、内部选点、入口条件（Y 定理 R）
│  ├─ OLDSECOND  ✗ [🟡 → ✗]  旧二阶式 e₂ = K⁻¹(e₁ + Sym e₁ + Q)（D204）
│  │  └→ SECOND  ＋ [— → ✓]  补上 −Π(S²+A²/2)；[Y] X234；本分支 X108 数值确认
│  ├─ REG        ↑ [🟡 → ✓]  原总体两条路径之差 = 4λ/5；本分支数值，Y X235 证明
│  ├─ UNIVERSAL  ✗ [🟡 → ✗]  C′："流 − 路径与参数化无关"；反例 k=28、四位例
│  │  └→ IDENTITY ＋ [— → ✓]  恒等式成立的充要条件（两种选点）；[Y] X236
│  ├─ NPOINT     ＋ [— → ◐]  两组内反对称块为零时的路径选点；[Y]
│  ├─ ENTRY      ＋ [— → ◐]  平衡轨迹的入口认证，k=8 时 0/26 通过；[Y]
│  ├─ CRIT       ↑ [◐ → ◐]  阈值附近的临界慢化 λ_min(K)→0、|Y_*|→∞；由观察立为 Q108（P1）
│  └─ RATE       ＋ [— → ✓]  方向慢指数 0.037–0.299，Q102 的主体已回答；[Y] X209
│
├─ Q105 文献（PRIOR）
│  ├─ OVQK       ＝ [✓ → ✓]  Huang 2025、Ma 2026 处理的是 OV 电路，不是 QK
│  ├─ GUNASEKAR  ✗ [✓ → ✗]  "Gunasekar Thm 7 是因子化 → 全局核范数的先例"；v3 只保证一阶驻点
│  ├─ ALLNUC     ✗ [✓ → ✗]  "已有泛化比较都是核范数更好"；Lin–Chen–Xu 有负间隔例
│  ├─ C5NAME     ✗ [✓ → ✗]  总体线段记作"C5"；应为 C13
│  └─ PRIORITY   ↓ [✓ → ◐]  上轮称次主阶结构"未见先例"；本轮改为文献优先权未定
│
└─ 未覆盖与新开
   ├─ ADAM       ↑ [○ → ○]  Q103 Adam / 符号下降的隐式范数；P2 → P1，由本分支接手
   └─ SOFTMAX    ↑ [○ → ◐]  Q104 多候选 softmax；全局方向已由 Y X217 覆盖，优先级 P2 → P3
```

<!-- counts:begin -->
<!-- counts:compare same=3 up=11 down=5 retract=9 new=16 promote=5 nodes=44 answers=5 a_same=0 a_up=0 a_down=0 a_rewrite=5 a_new=0 a_retract=0 -->
**合计**（由 `structure_tool.py sync` 生成，勿手改）：论断节点 44 个：＝ 不变 3，↑ 升级 11，↓ 收窄 5，✗ 撤回 9，＋ 新增 16；其中由 🔵/🟡/◐/○ 升为 ✓ 的原有节点 5 个。L5 回答 5 个：⇄ 改写 5。ROOT ⇄ [🟡 → ◐]。
<!-- counts:end -->

<!-- answers:begin -->
**L5 回答两轮对照**（由 `structure_tool.py sync` 生成，勿手改；各轮表述见上面对照树的 L5 层）

| 回答 | 子问题 | 标记 | R3 → R4 | 保留的依据 | 补入的依据 | 撤回或不再引用 |
|---|---|---|---|---|---|---|
| WHETHER | 会不会把不同属性配在一起？ | ⇄ | ✓ → ✓ | PILOT ＝✓、MARGIN ↑✓ | PAIR ＋✓ | FASTER ✗ |
| WHY | 联合训练与直接训练为什么学到不同的属性交互？ | ⇄ | 🔵 → ✓ | GRAM ↑✓、BLOCKS7 ↑✓、MARGIN ↑✓、SANDWICH ↑✓ | OPT/RANK ＋✓、SELECTI ＋✓、FLAT ＋✓、SYMCARRY ＋✓、SPAN64 ＋✓ | PROXY ✗ |
| HOWLONG | 差异持续多久？ | ⇄ | 🟡 → ◐ | GRAM ↑✓、DILUTE ↓✓、MARGIN ↑✓、PROPC ＝✓、RESID ↑✓ | CLEAR ＋◐、RATE ＋✓、SECOND ＋✓、CRIT ↑◐ | OLDSECOND ✗ |
| WHEN | 什么时候会改变未见比较的决策？ | ⇄ | ✓ → ◐ | MARGIN ↑✓、CONE ↓✓、PROJECT ↑✓、THRESH ↓◐ | RISK ＋✓、WIDTH ＋✓、WINDOW ＋◐、DISP ↑◐、FLAT ＋✓ | FEASIBLE ✗、JUMP ✗ |
| LINKC | 与报告的命题 C 是什么关系？ | ⇄ | 🟡 → ◐ | PROPC ＝✓、RESID ↑✓、REG ↑✓ | IDENTITY ＋✓、BAL ＋◐、ENTRY ＋◐ | UNIVERSAL ✗ |
| ROOT | 总问题 | ⇄ | 🟡 → ◐ | 由以上 5 个回答推出 | — | — |

依据后面先写该节点本轮的变化标记，再写本轮状态。回答的标记由依据推出：既有撤回（或不再引用）又有补入为 ⇄；只撤回、状态下降或保留的依据收窄为 ↓；只补入、状态上升或保留的依据升级为 ↑；否则为 ＝。回答的状态不能高于该轮最弱的依据；ROOT 取各回答的最低状态。
<!-- answers:end -->

**各层变化**

| 层 | 主要变化 | 要点 |
|---|---|---|
| L5 回答（ROOT） | ⇄ 全部改写 | 五个回答各有依据被撤回，同时补入新依据（见上面的 L5 对照表）。状态：会不会 ✓→✓，为什么 🔵→✓，多久 🟡→◐，何时 ✓→◐，与命题 C 🟡→◐；ROOT 🟡→◐。"会干扰"不变，"更早、更多"改为统计意义下更多 |
| L0、L1 | ＝ | 主体不变；L1 加了"平衡初值不满足 (I)""Y_* 含 E55"两条附注 |
| L2 早期 | ↑ 为主，有 ↓ | Phase-1 律、七块曲率由双方独立证明；稀释引理收窄为局部；"<2%"改为约 2% |
| L3 极限选解 | ＋↑ 与 ✗ 并存 | 有了 (I) 下的全局定理；"逐份更早更多"撤回，由统计版本 PAIR 接替；初值选点成为新论断 |
| L3′ 阈值 | 变化最多 | 撤回 FEASIBLE、JUMP；"入锥"拆成三个事件；Wendel 降为启发式；新增 4/6/9 和 8/9 两组阈值 |
| L4a 局部几何 | 核心论断更换 | 夹逼不等式保留并经复核；推论 A 撤回；FLAT 成为新核心 |
| L4b 次主阶 | ✗ 与 ＋ 成对出现 | 首项升为有条件证明；旧二阶式和 C′ 一般形式撤回，分别由 SECOND（含 X108）和 IDENTITY 接替；临界区立为 Q108 |
| Q105 | ✗ 为主 | 三条说法撤回，优先权由"未见先例"降为待定 |

<details>
<summary>历史对照树</summary>

R3 之前没有对照树。新一轮开始时，把上面的 compare 块、合计和 L5 对照表整体移到这里并去掉机器标记，加上标题"R3 → R4"，再写新的对照树。

</details>

---

## 一″、预期结论层（R5 目标）

删去 ✗ 节点后，R4 的五个回答都还成立（WHETHER ✓、WHY ✓、HOWLONG ◐、WHEN ◐、LINKC ◐）。但 WHY 只说明两种训练"为什么不同"，没有说明联合流"为什么更差"。下一轮按三个支柱组织预期结论：
- INTERFERE：会互相干扰；
- JOINTMORE：联合流在统计意义上误选更多；
- SAMEFIT：同样的训练分差可以对应不同的未见决策。

每个支柱给出"现有："和"预期："两种表述：
- "现有："是现在已能声明的，状态不得强于依据；
- "预期："是 R5 要争取的。

支柱下挂目标节点（○ 或 ◐）。依据和关联都是本轮对照树中的节点。完整的支持度分析、轨道简报和 Gap 见 [R5 提案](../q109/proposal.md)。

<!-- block:expect -->
```text
GOAL         ◐  数据分布 × 联合训练动力学 → QK 功能干扰：两者如何共同决定干扰的形成（Q109）
│               调整后的表述：在单头双线性检索玩具模型中，功能干扰（未见单比特比较上的跨属性误选）出现在负样本不足、
│                 困难行锥包不住 I 的区域（¬C0）；联合训练的隐式核范数对约束钉不住的对称方向没有恢复力，统计上误选更多；
│                 最优集成片且片上含误选点时（构造数据可实现，原抽样未见），同样的训练拟合不能决定未见决策；
│                 命题 C 是 C2 区内按 1/α 衰减的次主阶残影
│               支柱：INTERFERE、JOINTMORE、SAMEFIT
│
├─ INTERFERE    ✓  会互相干扰：k 低于阈值时两种参数化的极限都带跨属性误选
│  │              现有：8 位 5% 风险阈值为直接 4、联合 6，同时恢复 9；组宽 p→∞ 时 k≤7 任何最优解都高概率误选，
│  │                k≥8 两者都高概率全对；只覆盖极限、GD 与梯度流
│  │              预期：阈值以下误选率的定量律（随 k、p）；从早期放大到极限选点再到清除的时间过程
│  │              依据：PILOT、MARGIN、RISK、WIDTH、CONE
│  │              关联：THRESH、WINDOW、DISP、CRIT、GRAM、CLEAR
│  │              目标：RATELAW、CROSSOVER
│  ├─ RATELAW   ○  误选率律：8 位误选数的分布；p→∞、k≤7 时两流平均误选率的阶（Q112，并入 Q106）
│  │              依据：RISK、WIDTH、DISP
│  │              首步：用现有抽样拟合误选数分布；在组宽 p=2–5 上测两流的平均误选率
│  └─ CROSSOVER ○  时间过程：早期 Gram 放大 → 极限选点 → 清除，预测有限时刻的计数（Q204、Q21）
│                 依据：GRAM、DILUTE、RATE、CLEAR
│                 首步：用首达律拼接极限解，预测 X8 的 GD 计数（H=16 时约 310）
│
├─ JOINTMORE    ✓  统计上更多：联合流的单份风险与平均误选率更高（逐份、任意初值下不成立）
│  │              现有：第 1–8 档同时置信度 ≥96.88%；比较的是极限，初值满足 (I)；多出的误选由两解之差的
│  │                对称部分携带（存档描述）
│  │              预期：对称盲区机制定理：在可解区内证明 E[c_N]−E[c_F] ≥ c>0；大组宽下的分离与反号条件；
│  │                试点的 Adam 设定是否同属对称盲区
│  │              依据：PAIR、SANDWICH、SYMCARRY
│  │              关联：DISP、RISK、ADAM
│  │              目标：BLINDSPOT、SEPARATE、ADAMNORM
│  ├─ BLINDSPOT ○  对称盲区：超额误选来自 Sym(G_*−G_F) 的统计律；近恒等区的 LP 型对称修正（Q110）
│  │              依据：SYMCARRY、SANDWICH、PROJECT
│  │              首步：预先固定 ≥1,024 份新抽样，复算 SYMCARRY 并做配对检验；写出约化问题，逐份比对精确解
│  ├─ SEPARATE  ○  分离与反号：大组宽下两流误选率之比 ρ(k)；因子化反而更好的数据条件（Q110、Q112）
│  │              依据：WIDTH、PAIR
│  │              首步：在组宽 p=2–5 上用两种求解器测平均误选率与比值
│  └─ ADAMNORM  ○  优化器：直接 Adam / 符号下降 ≈ ℓ∞ 最大间隔；因子化 + Adam 是否也有对称盲区（Q103）
│                 依据：PILOT
│                 关联：ADAM
│                 首步：用 linprog 求 ℓ∞ 最大间隔解集的误选范围，与 adam_probe 的长程运行对照
│
└─ SAMEFIT      ✓  同分差、不同决策：存在性已证，原抽样下的适用范围已划定
   │              现有：构造数据上两条联合轨迹训练分差全程相同，未见误选 0 对 128；最优集不唯一时初值参与选点。
   │                原抽样训练行张满 64 维；¬C0 时核范数解唯一（存档 207/207），C1 时最优集为线段 I+bT，内部无误选、
   │                无平局。故满足 (I) 时，极限层面的歧义只可能出现在 C0∖C1，而存档 352 份与 k=7、8 扩至种子 100–299
   │                的抽样中 C0∖C1 都是空的；不满足 (I) 的初值不在此列（秩受限初值可收敛到端点，1024 项平局，X212）
   │              预期：哪些数据分布让 C0∖C1 的平坦误选面变得常见；不满足 (I) 时由初值预测选点与平局符号
   │              依据：FLAT、SELECTI、OPT/RANK、SPAN64、CONE
   │              关联：BAL、ENTRY、NPOINT
   │              目标：FACEFREQ、SELECTLAW
   ├─ FACEFREQ  ◐  典型性：原抽样未见 C0∖C1（存档 352 份；k=7、8 扩至种子 100–299）；结构化分布下的频率待测（Q111）
   │              依据：FLAT、SPAN64、CONE
   │              首步：给出原抽样频率的置信上界；构造只含困难负样本、属性相关两种抽样，测 C0∖C1 的频率并跑 FLAT 的 LP 判据
   └─ SELECTLAW ○  选点律：给定初值预测最优集中的选点与平局符号（Q205，yinnet）
                  依据：SELECTI、OPT/RANK
                  首步：沿用 yinnet 的计划
```

<!-- expect:begin -->
**预期结论层一览**（由 `structure_tool.py sync` 生成，勿手改；表述与续行见上面的 expect 块）

| 节点 | 层级 | 状态 | 表述 | 依据（本轮状态） | 关联 |
|---|---|---|---|---|---|
| GOAL | 根 | ◐ | 数据分布 × 联合训练动力学 → QK 功能干扰：两者如何共同决定干扰的形成（Q109） | 由 3 个支柱和 7 个目标推出 | — |
| INTERFERE | 支柱 | ✓ | 会互相干扰：k 低于阈值时两种参数化的极限都带跨属性误选 | PILOT ✓、MARGIN ✓、RISK ✓、WIDTH ✓、CONE ✓ | THRESH ◐、WINDOW ◐、DISP ◐、CRIT ◐、GRAM ✓、CLEAR ◐ |
| RATELAW | 目标（INTERFERE） | ○ | 误选率律：8 位误选数的分布；p→∞、k≤7 时两流平均误选率的阶（Q112，并入 Q106） | RISK ✓、WIDTH ✓、DISP ◐ | — |
| CROSSOVER | 目标（INTERFERE） | ○ | 时间过程：早期 Gram 放大 → 极限选点 → 清除，预测有限时刻的计数（Q204、Q21） | GRAM ✓、DILUTE ✓、RATE ✓、CLEAR ◐ | — |
| JOINTMORE | 支柱 | ✓ | 统计上更多：联合流的单份风险与平均误选率更高（逐份、任意初值下不成立） | PAIR ✓、SANDWICH ✓、SYMCARRY ✓ | DISP ◐、RISK ✓、ADAM ○ |
| BLINDSPOT | 目标（JOINTMORE） | ○ | 对称盲区：超额误选来自 Sym(G_*−G_F) 的统计律；近恒等区的 LP 型对称修正（Q110） | SYMCARRY ✓、SANDWICH ✓、PROJECT ✓ | — |
| SEPARATE | 目标（JOINTMORE） | ○ | 分离与反号：大组宽下两流误选率之比 ρ(k)；因子化反而更好的数据条件（Q110、Q112） | WIDTH ✓、PAIR ✓ | — |
| ADAMNORM | 目标（JOINTMORE） | ○ | 优化器：直接 Adam / 符号下降 ≈ ℓ∞ 最大间隔；因子化 + Adam 是否也有对称盲区（Q103） | PILOT ✓ | ADAM ○ |
| SAMEFIT | 支柱 | ✓ | 同分差、不同决策：存在性已证，原抽样下的适用范围已划定 | FLAT ✓、SELECTI ✓、OPT/RANK ✓、SPAN64 ✓、CONE ✓ | BAL ◐、ENTRY ◐、NPOINT ◐ |
| FACEFREQ | 目标（SAMEFIT） | ◐ | 典型性：原抽样未见 C0∖C1（存档 352 份；k=7、8 扩至种子 100–299）；结构化分布下的频率待测（Q111） | FLAT ✓、SPAN64 ✓、CONE ✓ | — |
| SELECTLAW | 目标（SAMEFIT） | ○ | 选点律：给定初值预测最优集中的选点与平局符号（Q205，yinnet） | SELECTI ✓、OPT/RANK ✓ | — |

合计：支柱 3 个（✓ 3）；目标 7 个（◐ 1、○ 6）；根节点 ◐（由支柱与目标推出：全为 ✓ 时为 ✓，全为 ○ 时为 ○，否则为 ◐）。支柱的状态不得高于其依据中最弱者；目标只能是 ○ 或 ◐。
<!-- expect:end -->

```mermaid
flowchart LR
    %% expect:begin 由 structure_tool.py sync 生成，勿手改
    classDef proved fill:#e6f4ea,stroke:#1e7a3c,color:#111;
    classDef partial fill:#fff7e0,stroke:#a06d00,color:#111;
    classDef todo fill:#f1f1f1,stroke:#777,color:#111;
    classDef target fill:#ffffff,stroke:#777,color:#111,stroke-dasharray:4 3;
    subgraph SUP["依据（本轮节点）"]
      PILOT["PILOT · ✓"]
      MARGIN["MARGIN · ✓"]
      RISK["RISK · ✓"]
      WIDTH["WIDTH · ✓"]
      CONE["CONE · ✓"]
      PAIR["PAIR · ✓"]
      SANDWICH["SANDWICH · ✓"]
      SYMCARRY["SYMCARRY · ✓"]
      FLAT["FLAT · ✓"]
      SELECTI["SELECTI · ✓"]
      OPT["OPT/RANK · ✓"]
      SPAN64["SPAN64 · ✓"]
      DISP["DISP · ◐"]
      GRAM["GRAM · ✓"]
      DILUTE["DILUTE · ✓"]
      RATE["RATE · ✓"]
      CLEAR["CLEAR · ◐"]
      PROJECT["PROJECT · ✓"]
    end
    subgraph EXP["预期结论层"]
      GOAL["GOAL · ◐<br/>数据分布 × 联合训练动力学 → …"]
      INTERFERE["INTERFERE · ✓<br/>会互相干扰"]
      RATELAW["RATELAW · ○<br/>误选率律"]
      CROSSOVER["CROSSOVER · ○<br/>时间过程"]
      JOINTMORE["JOINTMORE · ✓<br/>统计上更多"]
      BLINDSPOT["BLINDSPOT · ○<br/>对称盲区"]
      SEPARATE["SEPARATE · ○<br/>分离与反号"]
      ADAMNORM["ADAMNORM · ○<br/>优化器"]
      SAMEFIT["SAMEFIT · ✓<br/>同分差、不同决策"]
      FACEFREQ["FACEFREQ · ◐<br/>典型性"]
      SELECTLAW["SELECTLAW · ○<br/>选点律"]
    end
    GOAL --> INTERFERE
    PILOT --> INTERFERE
    MARGIN --> INTERFERE
    RISK --> INTERFERE
    WIDTH --> INTERFERE
    CONE --> INTERFERE
    GOAL --> JOINTMORE
    PAIR --> JOINTMORE
    SANDWICH --> JOINTMORE
    SYMCARRY --> JOINTMORE
    GOAL --> SAMEFIT
    FLAT --> SAMEFIT
    SELECTI --> SAMEFIT
    OPT --> SAMEFIT
    SPAN64 --> SAMEFIT
    CONE --> SAMEFIT
    INTERFERE -.-> RATELAW
    RISK -.-> RATELAW
    WIDTH -.-> RATELAW
    DISP -.-> RATELAW
    INTERFERE -.-> CROSSOVER
    GRAM -.-> CROSSOVER
    DILUTE -.-> CROSSOVER
    RATE -.-> CROSSOVER
    CLEAR -.-> CROSSOVER
    JOINTMORE -.-> BLINDSPOT
    SYMCARRY -.-> BLINDSPOT
    SANDWICH -.-> BLINDSPOT
    PROJECT -.-> BLINDSPOT
    JOINTMORE -.-> SEPARATE
    WIDTH -.-> SEPARATE
    PAIR -.-> SEPARATE
    JOINTMORE -.-> ADAMNORM
    PILOT -.-> ADAMNORM
    SAMEFIT -.-> FACEFREQ
    FLAT -.-> FACEFREQ
    SPAN64 -.-> FACEFREQ
    CONE -.-> FACEFREQ
    SAMEFIT -.-> SELECTLAW
    SELECTI -.-> SELECTLAW
    OPT -.-> SELECTLAW
    class PILOT,MARGIN,RISK,WIDTH,CONE,PAIR,SANDWICH,SYMCARRY,FLAT,SELECTI,OPT,SPAN64,GRAM,DILUTE,RATE,PROJECT,INTERFERE,JOINTMORE,SAMEFIT proved;
    class DISP,CLEAR,GOAL,FACEFREQ partial;
    class RATELAW,CROSSOVER,BLINDSPOT,SEPARATE,ADAMNORM,SELECTLAW target;
    %% expect:end
```

一览表和图都由 `structure_tool.py sync` 按 expect 块生成，不要手改。
- 图中的线：实线表示根节点到支柱、依据到支柱；点线箭头表示支柱到目标、依据到目标。
- 颜色：绿 = ✓，黄 = ◐，灰虚框 = ○ 目标。
- 目标完成后，在下一轮的对照树里以 ＋ 节点登记，再从 expect 块中删去或改写（[counts-guild.md](counts-guild.md) §6.8）。

---

## 二、问题推进图

```mermaid
flowchart TD
    ROOT["ROOT · ◐<br/>QK 参数化如何改变属性匹配与未见泛化？"]

    subgraph O["O 现象与报告 · L0–L1"]
      PILOT["PILOT · ✓ 已复现 [M]<br/>试点误选 278/65,536"]
      PROPC["PROPC · ✓ 已证明（报告）<br/>命题 C：反向项 4λ/(5α)"]
    end

    subgraph A["A 早期 · Q21"]
      GRAM["GRAM · ✓ 已证明 [M+Y]<br/>Phase-1 / 首达律"]
      BLOCKS7["BLOCKS7 · ✓ 已证明 [M+Y]<br/>七块曲率 5/8、3/8"]
      DILUTE["DILUTE · ✓ 已证明（局部）[M+Y]<br/>稀释引理"]
      UNIV["UNIV · ◐ [M]<br/>小初值普适性（全轨迹未证）"]
      CLEAR["CLEAR · ◐ [Y]<br/>Q204 永久全对"]
    end

    subgraph B["B 极限选解 · L3"]
      MARGIN["MARGIN · ✓ 已复现 [M+Y]<br/>X101 计数 1404 / 328"]
      OPT["OPT · RANK · ✓ 已证明 [Y]<br/>(I) 下全局核范数、最大秩"]
      BAL["BAL · ◐ [M+Y]<br/>平衡初值不满足 (I)"]
      FASTER["FASTER · ✗ 已否定 [M]<br/>逐份、任意初值都更早更多"]
      PAIR["PAIR · ✓ 已复现 [Y]<br/>第 1–8 档风险与均值联合更高"]
      SELECTI["SELECTI · ✓ 已证明 [Y]<br/>初值在最优集内选点"]
      SPAN64["SPAN64 · ✓ 已复现 [M]<br/>训练行张满 64 维；¬C0 时核范数解唯一"]
    end

    subgraph C["C 局部几何 · L4"]
      SANDWICH["SANDWICH · ✓ 已证明 [M]，复核 [Y]<br/>定理 A 夹逼"]
      PROXY["PROXY · ✗ 已否定 [M]<br/>推论 A：最优点等价"]
      FLAT["FLAT · ✓ 已证明 [Y]<br/>训练分差相同，未见 0 对 128"]
      SYMCARRY["SYMCARRY · ✓ 已复现 [M]<br/>多出的误选由两解之差的对称部分携带"]
    end

    subgraph D["D 阈值 · Q101(b)"]
      CONE["CONE · ✓ 已证明 [M+Y]<br/>G_F=I ⟺ C0；C2⇒C1⇒C0"]
      PROJECT["PROJECT · ✓ 已证明 [M+Y]<br/>B1 与投影修正界"]
      FEASIBLE["FEASIBLE · ✗ 已否定 [M]<br/>k≥6 投影总可行"]
      JUMP["JUMP · ✗ 已否定 [M]<br/>G_* 位移停在 O(1)"]
      THRESH["THRESH · ◐ [M]<br/>Wendel 启发式；C2 的 50% 点 7.1"]
      RISK["RISK · ✓ 已复现 [Y]<br/>5% 风险：4 / 6 / 9"]
      WIDTH["WIDTH · ✓ 已证明 [Y]<br/>组宽增长：8 / 9；Mac 外推相合"]
      WINDOW["WINDOW · ◐ [Y]<br/>Q206 k=8 恢复概率"]
      DISP["DISP · ◐ [M+Y]<br/>Q106 典型位移与长尾"]
    end

    subgraph E["E 次主阶 · Q101(c) / Q107"]
      RESID["RESID · ✓ 已证明（有条件）[M+Y]<br/>首项 e1，C6 为特例"]
      OLDSECOND["OLDSECOND · ✗ 已否定 [M]<br/>旧二阶式"]
      SECOND["SECOND · ✓ 已证明 [Y]<br/>X108 数值确认 [M]"]
      ENTRY["ENTRY · ◐ [Y]<br/>平衡轨迹的入口认证"]
      CRIT["CRIT · ◐ [M]<br/>Q108 C2 边界的临界慢化"]
      REG["REG · ✓ 已证明 [M+Y]<br/>原总体路径差 4λ/5"]
      IDENTITY["IDENTITY · ✓ 已证明 [Y]<br/>路径恒等式的充要条件"]
      UNIVERSAL["UNIVERSAL · ✗ 已否定 [M]<br/>C′ 一般形式"]
      NPOINT["NPOINT · ◐ [Y]<br/>路径选点"]
      RATE["RATE · ✓ 已证明 [Y]<br/>慢指数（Q102）"]
    end

    subgraph F["F 文献 · Q105"]
      PRIOR["PRIOR · ◐ [M+Y]<br/>先例边界已修正，优先权未定"]
    end

    subgraph G["G 未覆盖"]
      ADAM["ADAM · ○ [M 接手]<br/>Q103 Adam 的隐式范数"]
      SOFTMAX["SOFTMAX · ◐<br/>Q104 多候选"]
    end

    ROOT --> PILOT
    ROOT --> PROPC --> RESID
    PROPC --- BAL
    ROOT --> GRAM --> BLOCKS7 --> UNIV --> CLEAR
    ROOT --> MARGIN --> OPT --> BAL
    MARGIN --> FASTER
    FASTER -. 被取代 .-> PAIR
    OPT --> SELECTI --> FLAT
    SELECTI --> SPAN64
    FLAT --- SPAN64
    ROOT --> SANDWICH --> PROXY
    SANDWICH --> FLAT
    PAIR --> SYMCARRY
    SANDWICH --> SYMCARRY
    MARGIN --> CONE --> PROJECT --> FEASIBLE
    PROJECT --> DISP
    CONE --> JUMP -. 被取代 .-> DISP
    CONE --> THRESH --> RISK --> WIDTH --> WINDOW
    THRESH --> CRIT
    CONE --> RESID
    BLOCKS7 --> DILUTE --> RESID
    SANDWICH --> RESID
    RESID --> OLDSECOND -. 被取代 .-> SECOND
    RESID --> SECOND --> ENTRY
    BAL --> ENTRY
    ENTRY --- CRIT
    CRIT --- WINDOW
    RESID --> REG --> IDENTITY --> UNIVERSAL
    IDENTITY --> NPOINT
    OPT --> RATE
    REG --> PRIOR
    FLAT --> PRIOR
    OPT --> SOFTMAX
    ROOT --> ADAM

    classDef proved fill:#e6f4ea,stroke:#1e7a3c,color:#111;
    classDef reproduced fill:#e8f0fe,stroke:#1a56b0,color:#111;
    classDef partial fill:#fff7e0,stroke:#a06d00,color:#111;
    classDef refuted fill:#fde8e8,stroke:#b42318,color:#111,stroke-dasharray:4 3;
    classDef todo fill:#f1f1f1,stroke:#777,color:#111;
    class PROPC,GRAM,BLOCKS7,DILUTE,OPT,SELECTI,SANDWICH,FLAT,CONE,PROJECT,WIDTH,RESID,SECOND,REG,IDENTITY,RATE proved;
    class PILOT,MARGIN,PAIR,RISK,SPAN64,SYMCARRY reproduced;
    class UNIV,CLEAR,BAL,THRESH,WINDOW,DISP,ENTRY,CRIT,NPOINT,PRIOR,SOFTMAX,ROOT partial;
    class FASTER,PROXY,FEASIBLE,JUMP,OLDSECOND,UNIVERSAL refuted;
    class ADAM todo;

    %% answers:begin 由 structure_tool.py sync 生成，勿手改
    subgraph L5["L5 对原问题的回答"]
      WHETHER["WHETHER · ✓<br/>会不会把不同属性配在一起？"]
      WHY["WHY · ✓<br/>联合训练与直接训练为什么学到不同的属性交互？"]
      HOWLONG["HOWLONG · ◐<br/>差异持续多久？"]
      WHEN["WHEN · ◐<br/>什么时候会改变未见比较的决策？"]
      LINKC["LINKC · ◐<br/>与报告的命题 C 是什么关系？"]
    end
    ROOT --> WHETHER
    ROOT --> WHY
    ROOT --> HOWLONG
    ROOT --> WHEN
    ROOT --> LINKC
    class WHETHER,WHY proved;
    class HOWLONG,WHEN,LINKC partial;
    %% answers:end
```

虚线"被取代"表示一个被否定的节点由哪个节点接替。L5 子图（五个回答及其颜色）由 `structure_tool.py sync` 按对照树生成，不要手改。

---

## 三、R3 → R4 变化表（含依据）

树形视图见"一′"；本表逐项给出变化的依据文件。

| 节点 | 之前（`ba755de`） | 现在 | 依据 |
|---|---|---|---|
| ROOT / L5 | 🟡（§3 的 L5："会互相干扰……因子化使它更早、更多……命题 C 是同一几何在总体极限下的次主阶残影"，限于本玩具设定） | ◐；拆成五个子回答，全部改写（⇄），见一′ 的 L5 层和 L5 对照表。12-17 按 SPAN64 把 WHY 与 ROOT 中的"训练不可见方向"改为"约束钉不住的对称方向"，WHY 补入 SYMCARRY、SPAN64 两个依据（状态与标记不变） | `git show ba755de:review/agents/mac-claude.md` §3 · [mac-claude §3](mac-claude.md) |
| MARGIN | ✓ 已复现 [M] | ✓ 已复现 [M+Y]，并推广到 512 条实际轨迹和固定步长 GD | Y:`review/q101/validation.md`、`gd.md` |
| OPT / RANK | （无，只引了 Lyu–Li 的 KKT 结论） | ✓ 已证明 [Y] | Y:`review/q101/tame.md`、`max-rank.md` |
| BAL | （无） | ◐ 新节点：报告和定理 C 的平衡初值在 (I) 之外 | `../q101/cross-review-mac.md` §0 |
| FASTER | ✓（"更早、更多"写在 X101 和 L3、L5 中） | ✗ 已否定，由 PAIR（统计版本）取代 | Y:`review/q101/witness.md`、`rank-endpoint.md` |
| SANDWICH | ✓ [M]，未复核 | ✓ [M]，经 Y 复核 | Y:`review/q101/local.md` |
| PROXY（推论 A） | ✓（写成定理 A 的推论） | ✗ 已否定（D202） | Y:`review/q101/proxy.md`；本分支 X101 的权重扫描与之一致 |
| CONE | ✓ [M]（"入锥"与"relint"混用） | ✓ [M+Y]，改为三个事件 $C_0$、$C_1$、$C_2$ | Y:`review/q101/sampling.md`；`../checks-indep/out/q101_crosscheck_archive.txt` |
| FEASIBLE | ✓（"k≥6 时 $G_F=P_K(I)$"） | ✗ 已否定（D203），本分支存档复算 138/352 不可行 | 同上 |
| JUMP | ✓（附注 B2 的数值图像） | ✗ 已否定；到总体线段的距离连续收缩 | 同上 |
| THRESH | ✓（Wendel，$k_c\approx6.8$） | ◐ 降为启发式；经验量为 $C_2$ 的 50% 点 7.104 | Y:`review/q101/cross-review.md` §2 |
| RISK、WIDTH | （无） | ✓ [Y]；本分支的 $k_c(n)\to8$ 外推与之相合 | Y:`review/q101/risk.md`、`close.md`、`groups.md` |
| RESID | 🟡 形式推导 [M] | ✓ 有条件证明（定理 R）[M+Y] | Y:`review/q101/face.md` |
| OLDSECOND | 🟡（二阶式，"验证到二阶"） | ✗ 已否定（D204） | Y:`review/q101/counterexamples.md` |
| SECOND | （无） | ✓ [Y]，并经本分支独立积分器确认（X108） | `../checks-indep/out/q101_crosscheck_second_summary.txt` |
| REG | 🟡 数值 [M] | ✓ 证明 [Y]，数值 [M] | Y:`review/q101/regularization-path.md` |
| UNIVERSAL（C′） | 🟡（"与参数化无关"） | ✗ 已否定；由 IDENTITY 的充要条件取代 | Y:`review/q101/counterexamples.md` §2–§3 |
| CRIT | 观察（定理 C 表格的 k=8 行） | ◐ 立为 Q108（P1），与 ENTRY、WINDOW 相连 | `mac-claude.md` §5 |
| RATE | Q102 开放 | ✓ [Y]，Q102 的主体已回答 | Y:`review/q101/rates.md` |
| PRIOR | ✓（T7："都是核范数更好"，Gunasekar 是全局先例） | ◐ 两条概括被否定；Q107 的优先权未定 | Y:`review/q105/literature.md` §10 |
| ADAM | ○ P2 | ○ P1，由 Mac 接手 | 两个分支都未覆盖 |
| DILUTE | 🟡（X104：联合流 = 直接流 + Sym₀(Δ)/α） | ✓ 局部：只在标量轨道附近的正进度紧区间成立 | Y:`review/q101/q21-proposal.md` §5（X237） |
| UNIV | 🔵（"<2%"） | ◐ 改为约 2%，全轨迹普适性待证 | `../checks-indep/out/q21_factored_16_{0.354,1e-3}.txt` |
| SYMCARRY | （无） | ✓ [M] 新节点：联合极限多出的误选由两解之差的对称部分携带（32 份存档，k=1–8；描述性） | `../checks-indep/out/q109_anchors.txt` 的 [carry]（X109） |
| SPAN64 | （无） | ✓ [M] 新节点：原抽样训练行张满 64 维，FLAT 型构造在原抽样下不会出现；¬C0 时核范数解唯一（207/207），非唯一只在 C0（145/145） | `../checks-indep/out/q109_anchors.txt` 的 [span]、[unique]（X110） |

---

## 四、节点与证据

### O　现象与报告（L0–L1）

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| PILOT | 试点（γ=0、Adam、k=1）第 400 步单比特误选 278/65,536；换成总体损失后为 0 | `../checks-indep/pilot/q9_pilot_check.py` · `../checks-indep/out/q9_repro.jsonl`（C15、X7） |
| PROPC | 报告命题 C：联合流 $G_{15}-\lambda=G_{51}=\tfrac{4\lambda}{5\alpha}+O(\alpha^{-2})$，直接流为 $O(e^{-3\alpha/8})$。R4 附注：平衡初值不满足 (I)；总体 $Y_*$ 还含 $\log(1-\gamma^2)E_{55}$ | `../02-claims-register.md` C6、C14 · [勘误 E7、E10](../q101/q101-theory.md) |

### A　早期（Q21）

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| GRAM | $\mathbb E N_{\rm err}=2048\,I_{x^*}(H/2,H/2)$，H=16 时 153.7；与 yinnet 的单项 7.5034% 一致 | [提案 §3](../q21/proposal.md) · `../checks-indep/out/q21_*` · Y:`review/q101/start-risk.md`（X210） |
| BLOCKS7 | 总体 Hessian 在 7 个同型块上是标量，跨组对称、反对称的曲率为 5/8、3/8；直接流与平衡联合流的相对稀释算子分别是恒等和反对称投影（局部） | [提案 §3.2](../q21/proposal.md) · Y:`review/q101/q21-proposal.md` §5（X237） |
| DILUTE | 在 α 时间里，平衡联合流 = 直接流 + $\operatorname{Sym}_0(\Delta)/\alpha$；只在标量轨道附近的正进度紧区间内证明 | [提案 §3.2](../q21/proposal.md) · Y:`review/q101/q21-proposal.md` §5（X237） |
| UNIV | σ=0.354 与 σ→0 的 α_clear 中位数为 1.954 对 1.912（约 2%）；全轨迹极限未证 | `../checks-indep/out/q21_factored_16_0.354.txt` · Y:`review/q101/cross-review.md` §1 |
| CLEAR | 首次全对之后能否永久全对；固定初值下的时间间隔 | Y:`review/q101/q21-proposal.md`（Q204） |

### B　极限选解（L3）

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| MARGIN | k=1/2/4/16：$G_*$ 1404/368/8/0，$G_F$ 328/28/0/0，带对偶证书 | [mac-claude §1](mac-claude.md) · `../checks-indep/out/q22_mm_*` · Y:`review/q101/certificates.md`（X203） |
| OPT / RANK | 有限可分测量，满足 (I) 时联合流收敛到全局核范数最优集中秩最大的解；直接流收敛到 $G_F$ | Y:`review/q101/tame.md`、`max-rank.md`（X217、X219） |
| BAL | $U_0=V_0$ 使 $\Delta=0$，不满足 (I)。报告的命题 C 与本分支定理 C 的数值都在这条退化边界上，只能靠配对对称性（Y X208）或逐条入口判据处理 | [回应 §0](../q101/cross-review-mac.md) · Y:`review/q101/second-order.md` §3 |
| FASTER ✗ | 反例：同一初始打分下首次误选次序可以颠倒（X204），秩受限初值可以逐份多错（X212） | Y:`review/q101/witness.md`、`rank-endpoint.md` |
| PAIR | 第 1–8 档单份风险与平均每项误选率都是联合流更高，同时置信度 ≥96.88% | Y:`review/q101/paired.md`、`mean.md`（X221、X226、X230） |
| SELECTI | 最优集不唯一时，初值决定选点：零打分大初值可以选中任一相对内部点；k=16 时秩受限初值每份错 512 项 | Y:`review/q101/zero.md`、`rank-endpoint.md`、`lex.md` |
| SPAN64 | 原抽样（k=1–16，32 份）训练行矩阵的秩恒为 64：训练分差全程相同 ⇒ $G$ 全程相同，FLAT 型构造不会出现；直接流没有冻结分量。困难行对称部分的秩：k=1 为 10–26，k=2 为 25–35，k≥3 为 35（上限，只剩 $T$ 看不见）。¬C0 时核范数解唯一（207/207，数值判据），非唯一只在 C0（145/145）；C0 份数 k=5–8 依次为 1、3、17、28 | `../checks-indep/q109/q109_anchors.py` · `../checks-indep/out/q109_anchors.txt`（X110） |

### C　局部几何（L4）

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| SANDWICH | $\operatorname{Sym}G\succ0$ 时 $\operatorname{tr}G\le\Vert G\Vert_*\le\operatorname{tr}G+\tfrac12\operatorname{tr}(A^\top P^{-1}A)$，二阶系数 $2/(p_i+p_j)$ | [q101-theory §2](../q101/q101-theory.md) · `../checks-indep/out/q101_bounds.txt` · Y:`review/q101/local.md`（X201） |
| PROXY ✗ | 去掉 $S$ 惩罚的代理解在 k=1 时错 1536 项，核范数解错 1404 项，误选集合相差 500 项 | Y:`review/q101/proxy.md`（D202）· [勘误 E1](../q101/q101-theory.md) |
| FLAT | 平均硬行为 $I/d$ 时，误选可达性有充要条件；两条联合轨迹训练分差全程相同，未见比较分别错 0 项和 128 项。原抽样训练行张满 64 维，这一构造不会出现（SPAN64） | Y:`review/q101/flat.md`（X231） |
| SYMCARRY | $D=G_*-G_F$：对称部分占 $\Vert D\Vert_F^2$ 的 72%–99%（k=1–8 的均值）。$G_F+\operatorname{Sym}D$ 的误选为 1510/354/104/16/20/2（k=1–6），$G_*$ 为 1404/368/78/8/14/4；$G_F+\operatorname{Skew}D$ 为 290/36/14/0/2/0，$G_F$ 为 328/28/12/0/0/0。对称部分的对角、组内、跨组三块单独加上都会增加误选（k=1：726、606、648）。描述性结论，不是机制定理 | `../checks-indep/q109/q109_anchors.py` · `../checks-indep/out/q109_anchors.txt`（X109） |

### D　阈值（Q101(b)）

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| CONE | $G_F=I\iff C_0\iff\min\Vert G\Vert_*=8$；$C_2\Rightarrow C_1\Rightarrow C_0$；k=8 的种子 112、130 属于 $C_0\setminus C_2$ | [q101-theory §3](../q101/q101-theory.md) · `../checks-indep/out/q101_crosscheck_archive.txt` · Y:`review/q101/sampling.md`（X233） |
| PROJECT | $P_K(I)$ 可行时 $G_F=P_K(I)$；不可行时有修正上下界 | [q101-theory §3](../q101/q101-theory.md) · Y:`review/q101/displacement.md`（X232） |
| FEASIBLE ✗ | 352 份中 138 份不可行；k=6 的种子 100、118、126，k=7 的种子 108（最小分差 0.99168） | `../checks-indep/out/q101_crosscheck_archive.txt` |
| JUMP ✗ | 非锥种子上到总体线段的距离中位数，k=1–8 依次为 1.266、1.008、0.863、0.729、0.677、0.456、0.363、0.126 | 同上 |
| THRESH | Wendel：$k_c\approx6.8$（启发式）；200 份样本上 $C_2$ 比例为 92/200（k=7）和 169/200（k=8），50% 点 7.104；$k_c(n)$ 为 3.9、5.8、6.8、7.4，趋于 8 | `../checks-indep/out/q101_cone.txt` · [勘误 E8](../q101/q101-theory.md) |
| RISK | 5% 风险：直接 4，联合 6，同时恢复 9 | Y:`review/q101/risk.md`、`paired.md`（X205、X221） |
| WIDTH | 组宽 $p\to\infty$：全部单比特最终全对的最小固定整数为 8，恢复为 9 | Y:`review/q101/close.md`、`groups.md`、`boundary.md`（X206、X229） |
| WINDOW | k=8 时恢复概率的极限是多少？已知上极限小于 1 | Y:`review/q101/boundary.md`（Q206） |
| DISP | 典型位移、k=3–6 的误选长尾；需要选点与最小列分差的联合分布 | Y:`review/q101/displacement.md`（Q106） |

### E　次主阶（Q101(c)、Q107）

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| RESID | 在 $C_2$、内部选点和入口条件下，$\alpha e\to e_1=\mathcal K^{-1}\mathcal S_B^{-1}\operatorname{Sym}Y_*$；原总体的 15、51 坐标给出 C6 的 $\tfrac{\lambda/2}{5/8}$；总体 $Y_*$ 还含 $\log(1-\gamma^2)E_{55}$ | [q101-theory §5](../q101/q101-theory.md) · Y:`review/q101/face.md`（定理 R，X207） |
| OLDSECOND ✗ | 漏了 $-\Pi(S^2+A^2/2)$；k=11 的标量例中系数为 2.59279，旧式为 2.83301 | Y:`review/q101/counterexamples.md` §1（D204） |
| SECOND | yinnet 式 (1)/(3)。本分支在 12 份样本上积分到 α=2048：新式的残差比 $R_2(1024)/R_2(2048)=2.01$–$2.07$，旧式停在平台 0.036–0.064 | Y:`review/q101/second-order.md`（X234）· [回应 §6.2](../q101/cross-review-mac.md)（X108） |
| ENTRY | 平衡轨迹何时可证明进入渐近区？α=256 时数值通过的份数为：k=8 0/26，k=12 22/32，k=16 32/32，k=32 32/32 | Y:`review/q101/second-order.md` §3 |
| CRIT | k=8：$\lambda_{\min}(\mathcal K)$ 中位数 0.019（最小 0.0006），$\vert Y_*\vert$ 中位数 10.3（最大 61），两者对数相关 −0.986。要求给出标度律，并与 ENTRY、WINDOW 对接 | [q101-theory §5](../q101/q101-theory.md) · `../checks-indep/out/q101_flows_k8.txt`（Q108） |
| REG | 原总体：核范数路径 $(-\tfrac43,\tfrac43)\lambda$，Frobenius 路径 $(-\tfrac{32}{15},\tfrac8{15})\lambda$，两者之差 $\tfrac45\lambda$ | `../checks-indep/out/q101_paths.txt` · Y:`review/q101/regularization-path.md`（X235） |
| IDENTITY | 全可见空间上，等式成立当且仅当两种选点条件都满足 | Y:`review/q101/regularization-path.md` §3（X236） |
| UNIVERSAL ✗ | 八位 k=28 时联合流偏离中点；四位配权例中核范数路径选到 $b_N=1/3$ | Y:`review/q101/counterexamples.md` §2–§3 |
| NPOINT | 两组内反对称块都为零时，核范数路径怎样选点？ | Y:`review/q101/regularization-path.md` 式 (3) |
| RATE | 方向指数由受限反对称能量比例给出，96 份数据上为 0.037–0.299；直接流为 $\Theta(1/\alpha)$ | Y:`review/q101/rates.md`（X209） |

### F、G　文献与未覆盖

| 节点 | 结论或待答问题 | 依据 |
|---|---|---|
| PRIOR | 保留：OV 与 QK 的区分、Braun 等的翻转机制。修正：Gunasekar v3 Thm 7 只到一阶驻点；Lin–Chen–Xu 有负间隔例。待定：Q107 的优先权（Ji 2020、Nacson 2019、Wu 等 2025） | [T7 报告](../q21/reports/T7-Q105-literature.md) · [勘误 E9](../q101/q101-theory.md) · Y:`review/q105/literature.md` §10 |
| OVQK | Huang 2025、Ma 2026 处理的是 OV 电路，不是 QK | [T7 报告](../q21/reports/T7-Q105-literature.md) · Y:`review/q105/huang.md` |
| GUNASEKAR ✗ | "Gunasekar 2018 Thm 7 是因子化 → 全局核范数的先例"：v3 Thm 7 只保证因子的一阶驻点 | Y:`review/q105/literature.md` §10.1 · [勘误 E9](../q101/q101-theory.md) |
| ALLNUC ✗ | "已有泛化比较都是核范数更好"：Lin–Chen–Xu Thm 2 有负间隔例 | 同上 |
| C5NAME ✗ | 总体最大间隔解集写成"C5"，按共享登记表应为 C13 | `../02-claims-register.md` 第 22、30 行 · [勘误 E2](../q101/q101-theory.md) |
| PRIORITY | 次主阶结构（定理 C/C′）的文献优先权：由"未见先例"降为待定（Ji 2020、Nacson 2019、Wu 等 2025 相关） | Y:`review/q105/literature.md` §10.2 |
| ADAM | 直接训练时 Adam / 符号下降对应 $\ell_\infty$ 型最大间隔，可能解释 X7 (iii)；因子化加 Adam 的极限未知 | [mac-claude §5](mac-claude.md)（Q103） |
| SOFTMAX | 分组 softmax 的全局方向已由 X217 覆盖；阈值和误选未做 | Y:`review/q101/tame.md` |

---

## 五、维护方式

完整说明见 [counts-guild.md](counts-guild.md)。

**日常更新（同一轮内）**
1. 有新结论时，先写进 [mac-claude.md](mac-claude.md)（证据要先放进 `review/checks-indep/out/`）。再在本文件做四处修改：
   - "一"中改节点的状态；
   - "二"中改节点标签和 `class` 行的颜色；
   - "四"中改证据行；
   - "一′"中改本轮状态，有表述变化的写上"上轮：/本轮："续行。
2. 新增节点时：
   - 节点名用大写，与 yinnet `structure.md` 同名的含义要相同；
   - "一""一′""二""四"各补一处；
   - 被否定的节点保留，用 `└→` 指向取代它的节点。
3. 检查受影响的 L5 回答：`node 名字` 会列出引用该节点的回答。依据被否定时，从"本轮依据"里去掉它，需要时补入接替的节点，再改"本轮："表述和回答状态；回答的标记按依据推出，`check` 会给出应有的标记。
4. 运行 `python3 -I review/agents/structure_tool.py sync`，再运行 `python3 -I review/agents/structure_tool.py check`，后者应输出 `OK`。

**预期结论层（一″）**
- 目标有进展时改它的状态（○ → ◐）。目标完成后不在 expect 块里标 ✓：先在下一轮的对照树里登记为 ＋ 节点，再从 expect 块删去该目标，或改写成新的目标。
- 依据变化时改支柱的"现有："；`check` 会核对状态上限、目标列表和根节点状态。详见 [counts-guild.md](counts-guild.md) §6.8。

**开始新一轮**（例如 R4 提交之后进入 R5）
1. 在"〇.2"的轮次表加一行，把上一轮的临时写法（如"`ba755de` 的下一提交"）换成提交号。
2. 把"一′"的 compare 块、合计和 L5 对照表整体移进"历史对照树"，标题写"R3 → R4"，并去掉其中的机器标记（块注释和生成区的起止标记），免得工具读到旧内容。
3. 写新的 compare 块：
   - 论断节点：上轮状态 = 原本轮状态，标记先全部写 ＝，再按变化改成 ↑ ↓ ✗ ＋；
   - L5 回答：原"本轮："改成"上轮："，原"本轮依据："改成"上轮依据："，上轮状态 = 原本轮状态；再按新结论写"本轮："、"本轮依据："和本轮状态。
4. 放回空的生成区起止标记，改"三"的标题和内容，然后按"日常更新"第 4 步运行 `sync` 和 `check`。
5. 一″ 的 expect 块是新一轮的目标清单。新一轮里达成的目标按"预期结论层"一段处理；轮末写下一轮的 expect 块。

**合并到 main**
- 合并时本图与 yinnet 的 `structure.md` 合成一张。
- 同名节点取两边证据的并集；状态冲突时以跨分支复核的裁决为准。
- 状态只记在节点上，不另行分配声明编号。编号以共享登记表为准，按 `AGENTS.md` 执行。
