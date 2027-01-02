# Lessons — Configuration Hygiene

> Incident records (rule placement, de-duplication, maintenance of the customization files). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-17: 规则重复与矛盾——同一事实最多被复述 6 次，且存在 4 处互斥表述

**Mistake**: PeTar + SDAR 配置文件系统性健康检查发现：`petar.select` 规则出现 6 处、确认门 4 处、版本一致性检查 2 处（含逐字相同的 bash 块）、"用工具而非空谈" 4 处；必读清单在 `SKILL.md` 与 `assets/minimal-question-sets.md` 之间环形互指；`petar-simulation-engineer.agent.md` 在同一文件内把 assist 输出字段列了两遍。另有 4 处矛盾：SDAR 的 `G` 常量（已记入 SDAR lessons 2026-09-17）、PeTar "不得假设任何默认值" vs "默认 `-u 1`/前缀 `data`"、SKILL "现代运行无需 gather" vs agent "MPI 输出需先 gather"、`petar.select` 规则会在 SDAR-only 任务中被误用。常驻的 `AGENTS.md` 还要求每个会话读 357 行的 `HANDOFF.md`，单条典型执行路径达 ~1690 行。此外 4 个 asset（`binary-scenario-map`、`default-postprocessing`、`input-source-workflows`、`prompt-starters`）从未被 `SKILL.md`/`AGENTS.md` 引用，属死重。

**Root cause**: 规则按"写作时最方便的位置"落笔——首次出现处 + 每个新读者视角各复述一次——缺少"每个事实只有一个权威位置"的约束。`SKILL_CONTENT_INDEX.md` 的覆盖表只记录搬运历史，不校验重复；矛盾片段各自孤立看都正确，从未被并列对照。HANDOFF 等临时性文件被误列入常驻必读。

**Prevention rule**:
1. **每个事实一个权威位置**：执行正确性规则 → `SKILL.md`；内部实现/构建细节 → 仓库 `AGENTS.md`；参考型细节（签名、表、模板）→ `assets/`。其余出现处一律改为带路径的指针，不复述。
2. **常驻文件只放指针**：`AGENTS.md` 不复制 agent 文件、SKILL 规则或 HANDOFF 内容；HANDOFF/`prompt-starters.md` 属 on-demand 维护材料，不得进入常驻必读路径。
3. **同步新增时对照同一常量的既有取值**：把"X 在此处说 A、在彼处说 B"当作缺陷修复，而不是各自保留。

### 2026-09-17: 规则正文夹杂论证性叙述——agent 文件按调用加载同样吃上下文

**Mistake**: Model Allocation 的 Tier rules 以"规则+论证+示例"的散文体写入 agent 文件（15 行），每次 Developer 调用整体加载；其中论证性内容（钱包枚举理由、家族匹配充分性讨论、失效成本说理）在委派时刻不可执行，且"never escalate well-specified task"与同文件 Delegation Threshold 已有规则重复。

**Root cause**: 把"agent 定义只承载委派规则"理解为只约束**主题**（内容属于委派域即可），未约束**文体**（可执行规则 vs 论证叙述）；且 agent 文件不在"always-loaded"字面范围内，上下文效率要求未被显式适用于它。

**Prevention rule**: 规则正文 = 可执行指令 + 至多一句反直觉理由；论证、历史、示例归 lessons。写入后 grep 同文件相邻 section 去重。该文体约束已固化到 `.github/skills/README.md` Update Rules（agent 定义条 + 预算条）。
4. 分层口径见 `SKILL_CONTENT_INDEX.md` 的 "Layering Contract"；改动 `SKILL.md` 结构时同步更新该索引。
5. 注意"看起来像常识"的规则里，**反直觉的领域规则必须保留**（`find.dt` 结果减半、`commands.log`、求解器前确认门、`petar.init` 参数顺序、`--r-ratio` 与 `r_in` 同向），而通用的良好行为（"善用工具"、"简洁作答"、"不存在则创建目录"）保留一处即可。

### 2026-09-17: 优化设计目标未落盘，跨 session 后部分丢失

**Mistake**: 首次系统性健康检查优化时，用户给出的设计目标（① 减轻规则长度、保证上下文高效；② 层级化——顶层只留必读规则，场景细节下放子集文件；③ 职责清晰——`SKILL.md` 覆盖 PeTar 模拟与数据分析且自足，`AGENTS.md`/subagent 只管代码开发且不复述 SKILL），以及两条简化判据（主流模型必然会做的规则应删；重复/矛盾规则应合并，PeTar+SDAR 共有的下放 SDAR），只存在于那次会话的对话里，**没有写进任何仓库文件**。后续 session 再改 SKILL 时，落点与体积控制全凭临场判断：新增内容把上一轮的压缩成果退回约一半，并制造出同一事实最多 6 处复述。

**Root cause**: "设计目标"与"如何更新这些文件"本身**不属于任何既有文件的职责范围**——`SKILL.md` 是执行时加载的（写进去等于违反目标 ②），agent 定义是调用时加载的，而本应承载它的 `.github/skills/README.md` 当时**未被任何文件引用**（同时是 Hygiene 条点名的死重）。于是"维护这些文件"这一活动没有自己的规范。

**Prevention rule**:
1. 定制文件（`AGENTS.md`、`.github/agents/*.md`、`.github/skills/**`，两仓）的维护规范归 `.github/skills/README.md`：Design Goals / Simplification Questions / Layering Rules / Update Rules / Health-Check Procedure。两个 `AGENTS.md` 各留一行指针；改动前先读。
2. 改动的验收条件包含**体积预算**：报告 `SKILL.md`（及 `AGENTS.md`）的行/字节增减；把参考型表格或实测数据加进 `SKILL.md` 视为缺陷——移入 `assets/`，只留一行加指针。
3. 新增规则后立即 grep 它，其余出现处一律改为 `<path> → "<section>"` 指针。
4. 设计目标类信息一旦确立即随手落盘到上述规范文件，不要依赖会话记忆。

### 2026-09-17: AGENTS.md 里的条件指针未被遵循——执行者自己的 agent 定义需要一跳直达指针

**Mistake**: 用户在独立会话中让 Agent 修改 agent 规则文件，"改任何定制文件前先读 `.github/skills/README.md`" 的指针（写在两个 `AGENTS.md`）未被遵循，直接动手修改了文件。

**Root cause**: 指针距执行者两跳（agent 定义 → `AGENTS.md` → README）。`AGENTS.md` 虽常驻加载，但条件式指令（"改 X 前先读 Y"）未被主动对照时约束力是概率性的；而唯一有权修改定制文件的角色（PeTar Developer）自己的定义里没有该指针，Reviewer 的检查清单里也没有对应的验收项。

**Prevention rule**: 把指针直接钉进 `petar-developer.agent.md`（Conductor Rules 2 + Key Reference Files）与 `petar-reviewer.agent.md`（PeTar-Specific Checks 第 5 项），一跳可达。指针不是规则复述，不违反 "维护规则只住在 README" 的归属约束——Design Goal 4 允许 pointer 出现在一切需要的发现点。

### 2026-09-29: 精确文本替换在行尾双空格上两次失败——先 `cat -A` 诊断再改策略

**Mistake**: 批量下沉 SKILL.md 章节到资产文件时，两处大段 `replace_string_in_file` 连续失败（find.dt 工作流段、hard dump 段），第一次失败后仍按原思路整段重试，浪费两轮；根因是段落内某行以两个行尾空格（Markdown 硬换行 `for binary.␣␣$`）结尾，整段 oldString 无法逐字节匹配。

**Root cause**: Markdown 硬换行的行尾双空格在普通读取视图中不可见；整段替换对隐藏空白零容错。

**Prevention rule**: 整段精确替换失败一次后，立即 `sed -n 'A,Bp' <file> | cat -A` 检查目标区间的隐藏空白/制表符，再决定：把编辑拆成以问题行为边界的两段，或改用智能编辑工具；不要原样重试。另记录本次分层下沉预算（复查修正后终值，供下次健康检查对比）：SKILL.md 565 行/46.6 KB → 387 行/33.3 KB（-32%/-29%），新增资产 ic-generation / changeover-tuning / build-toolchain / controlled-experiments，DSM 硬规则并入 dsm-workflow，hard dump 调用规则并入 script-tools，场景问询表去重后单一家园为 minimal-question-sets.md。

### 2026-09-29: 反直觉环境规则必须无条件进常载层——OMP_NUM_THREADS 曾藏在资产层

**Mistake**: 实际会话中小 N 模拟未设 `OMP_NUM_THREADS`，OpenMP 默认吃满全部核心，占用巨大计算资源且效率更低。"Parallel Launch Heuristics"（N≲10³→1 线程）与实测数据（N=500：4 线程 +19%、8 线程 +66%）早已在 `script-tools.md`，但 (1) 常载层 "Environment requirements" 只要求 `OMP_STACKSIZE`；(2) 资产层措辞是条件式——"set OMP_NUM_THREADS explicitly **when user asks for a concrete launch layout**"——用户不主动问就不设。

**Root cause**: 反直觉规则（OpenMP 默认全核对小 N 是负优化）停留在按需读取的资产层且带触发条件；主流模型默认不设置线程数，任何条件化都会让规则在"简单运行"场景静默失效。

**Prevention rule**: 执行安全类环境规则（线程数、栈大小）必须无条件写入 SKILL.md 常载层并进入 Gate 3 确认摘要的可视项；资产层只保留 N→线程数对照表与实测数据。已落实：Environment requirements 新增无条件硬规则、Gate 3 摘要第 2 项显式含 `OMP_NUM_THREADS`、script-tools 条件式措辞改为 "every launch command"。

### 2026-09-29: 新硬规则须与同主题既有规则并列对照

**Mistake**: 独立复查（Reviewer 对照 skills README 契约，8 项必查）抓出两类问题：(1) OMP 硬规则补写时写 "N ≲ 10³ 用 1 线程" 未加 binaries-rich 限定，与同仓 "Parallel sizing quick rule"（双星多的小 N 建议 2–4 线程）及 sample 脚本相抵，且实测样本（N=500 含 1 个双星）不支持无条件推广；(2) ic-generation.md 下沉时把三条 never-delete 规则全文复制进资产并与 SKILL.md 双向声明所有权（"restated"/"owns the detail"），违反 "Never restate a fact in a second place"。另抓出 6 项建议（机制细节复述、quick rule 回声、controlled-experiments 复述 gates、lessons 预算数字未随微调回写、README 章节名指针错误）。全部已修。

**Root cause**: 增写规则时只对照触发事故本身，未 grep 主题关键词把同主题全部既有表述拉出来并列对照（矛盾/张力在孤立看各自都正确）；下沉时用"复制+互指"代替"指针+增量"，把单一家园契约软化成了双家园。

**Prevention rule**: (1) 新增或修改任何规则前，grep 主题关键词（如线程数、-C 5、hard.debug）把所有出现并列对照，矛盾或未限定的一般化即缺陷；(2) never-delete 规则的唯一全文在 SKILL.md 常载层，资产层只允许指针加不超过一行的增量说明；(3) 记录在 lessons 的预算/测量数字在后续微调后必须回写；(4) 结构性改动（分层、下沉、规则强化）完成后跑一次独立复查（Reviewer 按 skills README 健康检查程序）。

### 2026-10-13: 追加不查重——三条条目被重复追加 10/9/9 次

**Mistake**: 【静默未执行的 regime】【阈值校准必须用 runner 度量】【T6 单步重设计】三条以逐字节相同的内容(仅一处日期不同)重复出现 10/9/9 次,直到 doc 整理时 `grep '^### ' | sort | uniq -d` 扫描才发现;此前没有任何机制(人工或 agent)在追加前查重,冗余悄悄膨胀了近 260 行。

**Root cause**: 追加路径无查重步骤——多次会话/重试把同一块内容反复 append;文件只增不减时索引 grep 也无法暴露重复;T6 案例还显示同内容可携带不同日期标题,须全标题查重才可见。

**Prevention rule**: ① 追加前 `grep -n '^### ' lessons-learned.md` 查同题条目,同题就地扩展(更新既有条目)而非另起;② 新条目按日期放入正确分类的时间序位置,同步维护顶部 Categories 列表;③ 每次 doc 整理或健康检查跑一次 `grep '^### ' <file> | sort | uniq -d` 全文查重;④ 规则 canonical 固化于 `SDAR/AGENTS.md` 捕获流程第 2 步(两仓库共用,PeTar AGENTS.md 经指针路由)。

### 2026-10-16: 快照型资产退役——机器耦合快照与无消费者副产物不入库

**Mistake**: skill 资产中混入两类"看似要维护、实际无承重"的生成物:`option-matrix.md`(单机 ~/bin 二进制快照,换机即全错;12 天未刷新+一次换机,无人执行也无人发现缺失)与 `option-list.txt`(生成器 write-only 副产物,166 行无任何读者)。两者还让 HANDOFF 新机恢复步骤背负多余的"记得执行"义务。

**Root cause**: 早期把动态可查的信息(`petar.select` 列家族、`<binary> -h` 实测选项、Build 横幅核对)缓存成落盘快照;agent 时代现查成本低于维护缓存成本,快照只剩过期误导价值;write-only 副产物从未被清理。判别标准就两问:谁读它?从上次生成到发现缺失隔了多久(没人发现=无承重)?

**Prevention rule**: ① 生成物入库前两问:有消费者吗?机器无关吗?机器耦合快照与无消费者副产物一律不入库;② skill 维护按 `README.md` Health-Check Procedure 执行(死指针扫描:grep 引用→验存在;冗余/矛盾/泛化扫描;读路径预算记录)——本次(2026-10-16)结果:死指针 0、`script-tools` 链条健康(6 天前仍在更新、在读路径、保留)、agents 三件齐全、SKILL.md 预算基线 386 行/35 KB;③ HANDOFF 恢复步骤只保留有承重的刷新项(现为 script-tools 刷新+一致性检查两项)。

### 2026-12-26: 写入时才生效的规则不能只留在 lessons——四天内同类重犯

**Mistake**: SDAR lessons 2026-12-21 条的 Prevention ③ 已写明“新增成员照抄所在类既有写法……注释只写机制、不写版本号和修改日期”；四天后（12-25 `cd7b674`、12-26 `d0fa52d`）同一类问题在 IOParams help 文本上重犯：日期 `2026-12-25`、扫描代号、补丁叙事写进 `--group-switch-tide-bb`，并伴随 `;` 误作句内标点、help 行 142～166 列（见 SDAR lessons Documentation, Style & Units 2026-12-26「IOParams help 文本是给用户的引导——首段短名、`;` 只作换行、不写日期与补丁叙事」 条）。用户指出“当前写代码的规范还是太随意”。

**Root cause**: ① 该规则只存在于 lessons 文件（837 行）里，而 lessons 按设计不在读取路径上——编辑代码时没有任何常载文本提示它；② 它藏在一个标题讲“清理诊断代码”的条目的第③小点里，按标题 grep 索引也找不到；③ 没有任何检查点（作者自查或 Reviewer 清单）覆盖风格，规则全凭模型自觉；④ 既有 agent 规则只有文档风格（编辑 SKILL.md 或用户文档时保留原风格），代码风格是空白。

**Prevention rule**: ① 判形：预防规则若约束的是“每次写代码/注释/help 时怎么做”（而非“诊断某个 bug 的方法”），必须在记录 lesson 的同一次改动里升级到常载层——仓库 `AGENTS.md` 的约定节（PeTar+SDAR 共享的下放到 SDAR，PeTar 留指针），并在作者 agent（完成前自查 `git diff`）与 Reviewer 清单各钉一跳直达指针；只留在 lessons 里等于没有规则。capture 流程第 4 步已加“立即升级”分支。② lesson 里独立的次级规则要有自己的标题条目，不能寄生在主题无关的条目下。③ 规则配一条可执行的检查（本例 `<binary> -h | awk 'length > 100 && (/^ *--?[a-zA-Z]/ || /^ {30}/)'`），比“力求简洁”这类形容词更可能被执行。

### 2027-01-02: 批量重构知识文件——映射取自机器解析的原文，搬运逐字比对

**Mistake**: 重构 lessons 归档（181+88 条、拆成索引加分类文件）时，索引用终端打印来查看，其中一段显示被截断，8 个条目没进入视野，差点在不完整的清单上做分类映射；两处补丁脚本因末尾一条断言失败而整体未写回，直到发现干跑输出与上次完全相同才察觉；子代理返回的合并稿里，一份把条目标签译成了中文，合并组的“源行→合并条”引用表默认指向组内最后一条，使一个跨仓指针指错了条目（10-07 的审计条而不是 10-06 的结案条）。

**Root cause**: ① 人读终端输出不可靠——截断与行宽折行都会吞行；② 多步补丁缺少“写回后校验”的闭环，失败模式是静默不变；③ 一对多合并时引用表按组赋值而不是按条目；④ 子代理稿件的格式与事实需要机械审核，不能凭印象接受。

**Prevention rule**: ① 批量重构的映射以机器解析的原文为唯一事实源（行号+日期双键校验），任何“看一眼”得到的清单只作参考；② 生成脚本先干跑并打印统计，写入后核对统计与文件时间，输出与上次一致即视为未生效；③ 逐字搬运用脚本做正向比对（原文→套用改写→解析 == 输出），合并稿用“每个数字与反引号标识符必须出现在源条目”加“规则逐字覆盖率”审核，未保留的规则逐条写明去向；④ 一对多合并显式声明每个合并条吸收了哪些源行；⑤ 文档里按日期引用条目的外部锚点在重构前清单化、重构后逐个 grep。

### 2027-01-02: agent 的 tools 只写内置工具与核心工具集——扩展 ID 与 MCP 工具集随环境失效

**Mistake**: `petar-developer.agent.md` 的 `tools:` 里 7 个扩展工具引用（`ms-python.python/getPythonEnvironmentInfo` 等 4 个、`ms-toolsai.jupyter/configureNotebook` 等 3 个）在本机全部悬空：已安装扩展注册的是 `get_python_environment_details`、`configure_notebook` 这类下划线名——扩展升级后改了标识符，无人察觉（能力经 `pylance-mcp-server/*` 等其他途径仍可达，所以从未报错）。另有两个依赖 MCP 服务器配置的工具集（`pylance-mcp-server/*`、`zotero/*`），换机器即不存在。

**Root cause**: 工具引用是从某一版环境的聊天工具里照抄的；VS Code 对不存在的引用静默忽略，没有任何检查提示失效。

**Prevention rule**: agent 的 `tools:` 只写 VS Code 内置工具与核心工具集（`read`/`edit`/`search`/`execute`/`agent`/`todo`/`web`/`notebook_tools/*`）；扩展工具 ID 与 MCP 工具集不写，需要时在会话里直接用。新增工具引用前，对照 `~/.vscode-server/extensions/<ext>/package.json` 的 `contributes.languageModelTools` 核对注册名，并假定它在别的机器上不存在。规则已写入 PeTar `.github/skills/README.md` → Update Rules。
