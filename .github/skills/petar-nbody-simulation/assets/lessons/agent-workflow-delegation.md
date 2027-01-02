# Lessons — Agent Workflow & Delegation

> Incident records (subagent delegation, model pins). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-12: 大 subagent 拆分用于“已推导内容”的落地，延迟高且增量低

**Mistake**: 方案 G 的设计与验证约束已在主会话完成推导后，仍按 conductor 默认模式把“写实施计划”整体委派给 Planner（Pro 档），随后又把含全文底稿的文档整合委派给 Documentation Maintainer。两次调用用户体感异常缓慢；事后评估 Planner 增量价值 ≈ 10%（几个代码锚点核实与 .sh 命令摘录），Doc Maintainer 实为机械编辑执行（4 处 replace），且主会话事后仍自行 grep 复核，产生双重验证成本。

**Root cause**: 委派判断基于任务“形式”（写计划→Planner、改文档→Doc Maintainer）而非“上下文状态”。subagent 无状态：主会话已读过的 ~7000 行代码/文档（symplectic_integrator.h 4420 行、ar.cxx 717 行、plan doc 731 行、NOTES 680 行）必须由 agent 从磁盘重读；Pro 档模型推理慢；agent 内部 read→grep→read→write→verify 多轮串行，每轮都是完整模型推理。已有的“well-specified mechanical task 不升档”规则未被应用——当 prompt 已包含成品内容的绝大部分时，任务已经是 well-specified mechanical。

**Prevention rule**: 委派门槛基于上下文状态而非任务形式：
1. 上下文已在主会话建立、只剩“表达出来”（写计划/文档、聚焦单文件编辑）→ conductor 直接做，不经 subagent；
2. 只需少量新事实（锚点/命令/行号）→ 主会话 grep/read 直接获取；
3. subagent 保留给：大量**新**上下文探索（内置 Explore）、长仿真与回归战役（Simulation Engineer，已吸收 Build & Test Maintainer——隔离长输出有真实价值）、根因未明的开放式推理（才升 Pro）；
4. 委派前自问：这个任务的增量是“获取新上下文”还是“表达已有上下文”？后者不委派。

落地（2026-09-12）：agent 套件 9 → 3 + 内置 Explore。Planner/Researcher/Implementer/Build & Test Maintainer/Validation Analyst/Documentation Maintainer 移除；职责分别并入 Developer（规划/聚焦编辑/文档/lessons）、Simulation Engineer（configure/Makefile/smoke/validation harness 接线）、Reviewer（验证层级选择/T1-T3/阈值判定）。

### 2026-09-17: 模型分层只走委派参数，不走 frontmatter pin

**Mistake**: 工作区（未提交）给 `petar-developer.agent.md` 和 `petar-reviewer.agent.md` 的 frontmatter 重新加了 `model: GLM-5.3 ...` pin，而同一文件的 "Model Allocation" 仍写着 "No agent pins a model in frontmatter"（2026-09-12 移除 pin 的决策记录）。pin 使用的 picker 显示名是否可解析未经验证——正是 2026-09-12 记录的静默回退失效模式，会产生"已强制强模型"的假信心。

**Root cause**: 模型分层的意图（conductor/reviewer 强、executor 高效）没有权威落点，实现时直接改了 frontmatter 而未对照同文件内已有的分配规则；frontmatter 编辑也不会触发阅读正文 doctrine。

**Prevention rule**: 模型分层的唯一权威位置是 `petar-developer.agent.md` 的 "Model Allocation"（委派时 `model` 参数：Reviewer 默认强档、Simulation Engineer 默认 Flash 档 + 根因未知时升档）。不改 frontmatter pin。若确要为"picker 直接调用"加 pin 强制，必须先验证 pin 真实生效，并在同一次改动中更新 Model Allocation 文本，消除矛盾。（同日三探测后修正：pin 机制验证可行，策略见[Agent Workflow & Delegation] 2026-09-17「政策先于验证落盘——"不走 pin"一日内两次反转」。）

### 2026-09-17: 委派 `model` 参数失效即报错并列出目录——Flash 名可探测解析

**Mistake**: 在未经探测的情况下，把 frontmatter pin 的"静默回退"失效模式外推到委派时 `model` 参数上，写成 "never guess — an unresolvable name silently falls back"，并把 Flash 名解析设计为"问用户一次"。四探测验证（继承对照 / 假名 / 猜测名 / 目录精确名）证明：委派参数解析失败是**响亮报错并附完整可用模型目录**（工具层拒绝，零推理成本），不运行任何回退；精确到目录字符串的名字（`GLM-5.3-Flash (ZhiPu AI (Coding Plan)) (unify-chat-provider)`）成功让 subagent 跑在 Flash 上。

**Root cause**: 两种机制（frontmatter pin vs 委派参数）失效模式不同，但 doctrine 只基于 pin 的历史教训（2026-09-12）写作，未区分二者；且假设"委派时无模型目录"，实际目录可通过一次无效名探测免费获得。

**Prevention rule**: 委派参数允许试错——假名以零成本换回完整目录。但**选名不是纯技术决策**：目录混合 Coding Plan / Free / PayGo / copilot 路由 / BSCC 等互不相同的计费来源，同族匹配只是能力约束，不是计费约束；tier→名的映射必须由用户指定（或按其约束表选择），不得由 agent 擅自硬编码。frontmatter pin 的谨慎仍然成立（其静默回退未被推翻）。任何"X 会静默失败"的规则写入配置前，先用零成本探测验证 X 的真实失效模式。

### 2026-09-17: 政策先于验证落盘——"不走 pin"一日内两次反转

**Mistake**: 基于未验证的历史教训（2026-09-12 "pin 静默回退"）把 "No agent pins a model in frontmatter" 写成硬规则，并据此移除了用户手工添加的 pin。用户质疑后三探测（T1–T3）确立完整机制：委派参数 > frontmatter pin > 继承；pin 用目录精确字符串完全生效（委派路径亦然）；仅 pin 名失效时静默回退到继承——该降级对成本分层是安全的（回退=强档，成本回退而非正确性故障）。同一条规则一日内两次反转。

**Root cause**: 把历史教训当作当前环境的机制事实，未区分"当时的失效可能源于名字格式"与"机制本身不可用"；移除用户手工配置前未先用其精确值做零成本探测。

**Prevention rule**: 涉及机制行为的配置规则（pin/参数/优先级/失效模式）落盘前必须探测验证；移除用户手工添加的配置前，先验证该配置是否实际生效。验证后的最终策略：Flash 默认 = Simulation Engineer 的 frontmatter pin（用户指定，目录精确字符串，写入后探测一次确认生效）；升档 = 委派参数（覆盖 pin，失效响亮报错）；pin 静默回退可接受，供应商/订阅变更后重测 pin。

### 2026-10-23: 条件式任务（"核实→若解决则归档"）的未解决分支是决策点，不是实现触发器

**Mistake**: 用户指令"核实 plan item 4/6 是否已解决；解决则按规则归档，然后提交"。核实发现 item 4 的 BLogH 侧（`calcEffectivePeriod` 双曲 t_cross 下限）未实现后，agent 未停下汇报选项，而是直接开始为该缺口准备代码实现，被用户当场纠正："没有要求继续更改代码，先需要向我确认"。

**Root cause**: 把"条件未满足"读成了"补齐条件的授权"——核实类任务发现缺口时，任务边界从"验证+归档"静默漂移为"实现+归档"；缺一条规则：条件的否定分支必须回到用户决策。

**Prevention rule**: 条件式指令（"如果 X 则 Y"）中 X 为假时，唯一合法输出是汇报核实结果 + 选项（实现 / 留 open / 其他），等待选择；"按规则归档"只覆盖已完成的调查结论，不覆盖调查中暴露的新实现缺口。同类泛化：任何"先调查"任务的中途发现若改变任务性质（调查→改码、验证→修复），性质变化本身需要确认。

### 2026-12-17: 自动委派由主 agent 规则触发——入口选 PeTar Developer

**Mistake**: 配置了三个 custom agent 后，用户每次仍要手动切换/调用各 agent，怀疑应再配"研究/执行/Review"三个通用子 agent 才能自动串联。

**Root cause**: VS Code custom agent 只有两种进入方式——picker 手动选择，或父 agent 通过 `agent` 工具按 `description` 委派（官方文档："Delegation is optional"）；默认 agent 不会自动切到 custom agent，PeTar Developer 的 Delegation Threshold 只有在其正文被加载时才生效。现有阈值还有意把"表达已有上下文"的任务留在主会话（2026-09-12 教训），不会每个任务都 fan-out。另：Local 默认禁用嵌套 subagent（`chat.subagents.allowInvocationsFromSubagents`），默认 agent → Developer → Engineer 的链路本就不通。

**Prevention rule**: ① 会话入口固定为 PeTar Developer（选中后保持到切换），不在各 agent 间手动切换；需要委派时由 conductor 自己用 `agent` 工具发起，不要求用户手动调用；② 维持"长任务/大改动才委派"策略，用具体触发条件写清（> ~2 条命令或预计 > ~1 min、任何仿真运行、回归矩阵 → Simulation Engineer；多文件/物理数值/CLI/工作流改动 → Reviewer）；③ 研究/执行/Review 的输出模板作为输出契约并入现有 agent，不新增通用角色 agent（与 2026-09-12 的 9→3 合并一致）；④ Local frontmatter 用 `agents:` 显式列出允许的子 agent（Local-only，迁移 Copilot 时移除）。

### 2026-12-17: 模型目录改名后 frontmatter pin 静默失效——先探测目录再重钉

**Mistake**: 三个 agent 的 frontmatter pin（`GLM-5.3 (ZhiPu AI (Coding Plan)) (unify-chat-provider)`、`DeepSeek-V4.1-Flash (unify-chat-provider)`）已不在当前模型目录中；目录现为 `GLM-5.4 (CodingPlan) (gcmp.zhipu)`、`GLM-5.3 (CodingPlan) (gcmp.zhipu)`、`GLM-5.3-Flash (CodingPlan) (gcmp.zhipu)`、`DeepSeek V4.1 Flash (unify-chat-provider)`。pin 名失效静默回退到继承，导致模型分层（conductor/reviewer 强档、engineer Flash 档）实际未生效。

**Root cause**: 模型目录的命名/路由随 provider 与订阅变化；委派 `model` 参数失效会响亮报错并附目录，而 frontmatter pin 失效静默回退，没有告警；上一次探测（2026-09-17）之后目录已改名。

**Prevention rule**: 每次模型/订阅/provider 变更或调整 agent 模型配置前，先用一个无效 `model` 参数探测当前目录，按目录精确字符串重钉（pin 用数组写首选+回退，首选不可用时自动用下一个）；重钉后核对字符串逐字匹配目录；不要在 doctrine 正文复述具体模型名（单一权威在 frontmatter pin）。
