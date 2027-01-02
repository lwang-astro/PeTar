# Lessons — Post-Processing & Python Tools

> Incident records (`petar.*` analysis tools, readers, output schema and sidecar files). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-14: 读二进制快照须指定 header offset 与 `interrupt_mode`

**Mistake**: 用 `petar.Particle().fromfile('data.0')` 读取标准孤立星团快照时，第一个粒子被读成 header（mass=0, id=101），其余 100 个粒子的质量、ID 全部错乱（负质量、巨大 ID），导致总质量为负、Lagrangian 半径计算完全错误。同时产生 `Binary file size ... not aligned with dtype itemsize` 警告，但 initially 被当作非致命警告忽略。

**Root cause**: `petar.Particle.fromfile` 默认从文件字节 0 开始按粒子 dtype 解析，而 PeTar 二进制快照前 `HEADER_OFFSET`（24 字节）是文件头（time, N, file_id）；漏掉偏移会把 header 解释成第一个粒子。此外，不同编译特性（interrupt/external 模式）会改变粒子 dtype 的列布局，必须用对应的 `interrupt_mode`/`external_mode` 构造 reader。

**Prevention rule**:
1. 读取 PeTar 原始二进制快照时，**必须**使用 `petar.Particle(interrupt_mode='...', external_mode='...').fromfile(fname, offset=petar.HEADER_OFFSET)`。
2. `interrupt_mode` 取值为 `none` / `merger` / `bse` / `mobse` / `bseEmp` / `dsm`，必须与编译和运行时一致；`external_mode` 取值为 `none` / `galpy` / `agama`。
3. 任何 `Binary file size not aligned` 警告都应视为潜在 dtype/偏移/模式不匹配的信号，先修正 reader 参数再忽略警告。
4. 分析前做快速 sanity check：总质量应为正、粒子数等于 header.n、ID 在合理正整数范围内。

### 2026-09-14: hard.debug 日志用错 reader、未分割混合列、多线程残缺视图

**Mistake**: 分析 `petar.hard.debug` 的 h4 日志（n59 弹弓问题排查）时连环三个错：(1) 先用 `sdar.HermiteData` 读取，列匹配直接报 IndexError——PeTar 构建额外输出恒星演化/外场列，SDAR reader 不认识；(2) 换对 reader 后又整文件直读——AR group 形成使中途列数变化（2369→3083→4154），单一构造参数读不了；(3) 默认多线程下日志只含 thread 0 的粒子子集，前几轮“粒子冻结/缺失”的结论全部基于残缺视图，险些误导根因判断（实际那些粒子在其他线程里正常积分）。

**Root cause**: h4 日志的列布局同时依赖构建特性（interrupt/external 模式）与运行时组结构（SD 列随组增减）；hard_debug 的 OpenMP 输出只写 thread 0；time 重置标志重启轮、每轮能量参考重置。

**Prevention rule**: 读 `data.*_h4_*.log` 前必读 `data-readback-patterns.md` Pattern 11：(1) 只用 `petar.HermiteData`，构造参数匹配构建；(2) 先 `awk 'NF>1{c[NF]++}'` 列数直方图，按列数分割后分段读取；(3) 按 time 重置分轮分析；(4) 需要完整粒子视图时 `OMP_NUM_THREADS=1` 重跑（gdb 调试时也必须单线程）。

### 2026-09-17: `data.lagr` 的 `m` 是平均质量而非累计质量

**Mistake**: 把 `lagr.all.m` 当各 Lagrangian 半径内的累计质量使用，得出的 enclosed-mass 剖面自相矛盾，一度怀疑 `petar.data.process` 的粒子计数。

**Root cause**: `data.lagr` 列语义无任何文档。每块 6 列 = 质量分数 `[10%,30%,50%,70%,90%]` + 末列核心半径（Casertano & Hut 1985）；`m` 是平均质量、`n` 是粒子数（`tools/analysis/lagrangian.py`：`mcum[rindex]` 后再除以 `nlagr`）。

**Prevention rule**: 按 `data-readback-patterns.md` Pattern 1 读写；enclosed mass = `m × n`（shell 模式下 `m`/`n` 为壳层值）。下结论前先做一次 `m × n` 与独立求和的自洽检查。

### 2026-09-27: 列数不匹配穷举 kwargs 后必须停下上报——读取入口文档须自带终局规则，仅指针不够

**Mistake**: Pal5 会话读 2021 年 `data.status`（73 列 vs bse+galpy 期望 75 列）时，穷举 interrupt×external 组合仍不匹配后没有停下上报，而是两次自写 workaround（先 `np.loadtxt` 手工取列；被用户指出后改为裁剪到 global 块宽 + `readArray`）。SKILL.md「Snapshot Read-Mismatch Policy」明确禁止此做法，但未被遵守。

**Root cause**: 政策硬规则只存在于 SKILL.md 尾部；Python 读取的强制入口 `data-readback-patterns.md` 只有 kwargs 匹配说明加一行指向政策的指针（2026-06 已存在，事故仍发生），其 Warning Classification 只写 "Stop, correct flags, retry" 而无终局上报步骤，且 "Column-count mismatch fallback" 示范了裁列读取（Profile 专用但无作用域限定），直接诱导同类做法。

**Prevention rule**:
1. patterns 文档「Common Parameters」现自带「Column mismatch: stop rules」：穷举 kwargs（含版本相关行）→ 仍不匹配 → 停止并上报（文件模式、reader 类、kwargs、报错原文）；禁止自写 parser 或裁列；Profile fallback 已显式限定仅 `data.profile`。
2. 写读取代码前通读 patterns 文档含 stop rules，不能只看 kwargs 表。
3. SKILL.md 政策段已声明同样适用于旧版本输出（schema 代差按 reader/producing-solver 版本缺口上报，而非 mode flags 错误）。

### 2026-09-27: 旧格式列差先做 git 考古——pre-2024-12 输出读法是 spin_3d=False

**Mistake**: 初步诊断把 2 列差怀疑为 `mass_bk`/`status`、`r_in`/`r_out`、`pot_*`（全部错误——这些字段 2021 已存在），未先做 git 历史 diff，险些立项开发"旧格式读取器"。

**Root cause**: 差异实际在嵌套块 `SSEStarParameter` 内部：`spin` 1D（SSE 块 10 列）→ 3D（12 列），C++ 侧 2024-12-23 引入（`5c96ac1`）；Python 侧 2026-02-03 已加 `spin_3d=False` 读取选项（`669b6cb`），但 `Status`/`Particle`/escaper/`GroupInfo` 的 docstring 与 patterns 文档 kwargs 表均未提及，按文档穷举 kwargs 永远试不到它。

**Prevention rule**:
1. 列数差鉴定：`git show <同期 commit>:tools/analysis/<file>.py` 对比 keys 列表；优先检查嵌套子块的版本开关（`SSEStarParameter`/`BSEBinaryEvent` 的 `spin_3d`、`BSEDynamicMerge` 的 `less_output`）。
2. 已知 legacy 读取项：pre-2024-12 BSE 系输出 → `spin_3d=False`；pre-2020-09 并合记录 → `less_output=True`；pre-2020-12 galpy 快照 → `petar.format.transfer -c`；pre-2020 group data → `-g`。
3. 新增影响列布局的 kwargs 时，同步补齐所有 kwargs 转发容器的 docstring 与 patterns 文档 kwargs 表，并检查 `petar.data` / `petar.get.object.snap` 等 CLI 是否透传（本次已补 `spin_3d`/`collect_sp_acc` 文档，CLI 增加 `--spin-1d`）。

**Update（同日）**: 崩溃点已在 SDAR 侧修复——`DictNpArrayMix.readArray` 列数不匹配由 warning 改为抛带类名、列数与 reader kwargs 的描述性 `ValueError`（含 legacy 提示），列过剩静默丢列一并消除；详见 SDAR lessons-learned 2026-09-27「Python Tools」条目。

### 2026-09-27: petar.data.process 三层误导：错位读取宽容 + auto-resume 无可观测性

**Mistake**: 漏 `-i bse` 的 `petar.data.process` 崩在 `np.histogram` "bins must increase monotonically"，与根因（interrupt 模式不匹配）相距三层：错位读取仅警告 → 垃圾"双星" c.m. 除零 NaN → histogram 表面报错。崩溃残留的 realtime partial 又被后续重跑的 auto-resume 静默合并追加，多轮日志呈现"不同失败"，成为排查耗时主因。

**Root cause**: 二进制字节错位在 sdar `fromfile` 中只警告不终止（已于 SDAR 侧改为默认抛错）；恢复/去重/跳过全程不打印记录数与时间范围，跨 key（lagr/core/tidal/bse_status）时间集不一致也无任何提示。

**Prevention rule**:
1. 错位读取现第一步即抛带 kwargs 提示的 `ValueError`；`Lagrangian.calcOneSnapshot` 计算前校验质量 NaN/inf——错位但字节碰巧对齐时也能早失败。
2. `petar.data` 恢复时打印每 key 记录数与时间范围；输出 key 文件时间覆盖不一致时显式警告（多由不同 flags 的中断运行造成）。
3. 排查 data.process 崩溃先看第一条 warning 而非最后的 traceback；重跑前清理 `.parallel.*` partial 并核对恢复日志。

### 2026-10-05: 写自定义 dump/格式读取工具前先查 skill 工具清单

**Mistake**: 排查 BSE 断言时,为回答"dump 备份态里各粒子的 time_record/time_interrupt/kw"这个静态问题,直接手写了 struct 布局式 dump reader(/tmp/read_hard_dump.cxx),而没先查 skill 的 script-tools.md——其中 "Hard dump debugging" 节已完整覆盖 hard.debug 的调用规则、setarch、par 拷贝、版本匹配与 dump 分类。用户质疑后改用 hard.debug,重放输出(group 形成序列、interrupt 上下文)才是定案证据;手写 reader 则因 PtclHard 布局与写方二进制不完全一致输出乱码。

**Root cause**: ① 拿到"读数据"类需求时惯性写一次性脚本,没走"先查 skill 工具清单"的流程;② 工具定位与字段覆盖分辨不足(实证 2026-10-05):hard.debug=全状态重放;dump2test=转换为 petar.hard.test 输入,仅 20 列动力学字段(mass/pos/vel/id/bin_stat/r_search/r_in/r_out),**丢弃 t_record、t_interrupt、dm/radius 与全部恒星参数(kw/tphys/mt...)**——即 BSE 中断调度诊断所需的簿记字段;"含簿记字段的 dump 静态读回"当时确无文档化工具(当日已由 hard.debug -m 2 关闭,勿再视为缺口),正确反馈路径是 skill/工具改进,而非布局脆弱的临时脚本。附:dump2test 亦为 ASan 构建,调用需 setarch $(uname -m) -R 前缀(当时未注明,已补入 script-tools.md)。

**Prevention rule**: ① 涉及 dump/快照/事件文件的读取分析,第一步 grep SKILL.md 与 script-tools.md 的工具清单;不覆盖再考虑自写,且自写前评估格式耦合度(内存布局式格式严禁临时脚本);② 临时脚本连续失败两次即停,换 skill 文档化的正式工具;③ 发现 skill 工具矩阵缺口(如 dump 静态读回)时,记入 lessons 并在维护窗口提议:给 hard.debug 加 --print 模式或在 script-tools.md 增加读回配方,由维护流程决定。(已实施 2026-10-05:hard.debug -m 2 静态读回,含簿记字段,列图见 script-tools.md;经 Case-A dump 验证与已知真值一致。)

### 2026-10-13: 改 `tools/analysis` 后 `import petar` 仍解析到 `~/include` 旧副本

**Mistake**: 修复 escaper `removeDuplicate`（issue #82）后立即运行最小验证脚本，`sys.path.insert(0,'tools')` + `import petar` 下行为仍是旧的（4 行重复 id 未去重），一度怀疑修复写错。

**Root cause**: `petar` 包通过 PYTHONPATH 优先解析到安装副本 `~/include/petar/`（`make install` 的目标），工作区 `tools/` 的改动在重新安装前不影响运行时。

**Prevention rule**:
1. 编辑 `tools/analysis/*.py` 或 `tools/*.py` 后、做任何运行时验证前，先重新安装：`install -m 644 tools/analysis/*.py ~/include/petar/` 及对应 `~/bin/petar.*`（C++ 构建独立，可跳过）。
2. 验证脚本里打印 `petar.__file__` 确认实际加载路径再下结论。

### 2026-10-18: 宽容标志把错误读法变成绿色——data.interrupt 是 ASCII 流

**Mistake**: dsm 的 `data.interrupt` 读回检查显示 pass,人工读取却报 dtype 不对齐。检查从未真正验证过任何内容:读法错了(二进制 vs ASCII),strict_mismatch=False 把错误压成绿色,records=2 是文本字节的乱解。

**Root cause**: ① 写入端 `printColumnAscii(fout_interrupt)` 是 ASCII,读取端想当然用了 fromfile;② 为"可能的尾字节"加的宽容标志没有对照真实文件验证过(file 命令一查便知是 ASCII);③ 宽容标志一旦存在,它屏蔽的就不再是噪声而是读法本身的错误——假绿比红更危险。

**Prevention rule**: ① 读回检查首选严格模式,宽容标志只对"已实测确认的良性现象"使用且注明依据;② 新增读回前先 `file` 确认格式(ASCII/二进制)再选 fromfile/loadtxt;③ 假绿模式自查:details 里的 records 数与文件行数/字节预算对不上(2 条 vs 单行文件)就该起疑。

**闭环(2026-10-19)**: 该向量已被结构性封堵,不再依赖人工遵守②③——SDAR `tools/base.py` 的 `fromfile()` 先嗅探首字节(printable ASCII 判定 `detectAsciiFile`),ASCII 文件在 alignment/`strict_mismatch` 逻辑**之前**分发到 `loadtxt()`(带 UserWarning;`strict_mismatch=False` 不再能掩盖错读;带 `offset`/`count` 则直接报错指引正确读法);功能冒烟的 `add_check(expect_format=...)` 对每个产物断言物理格式,写入端格式翻转直接红。见 `doc/output-format-contract_notes.md`(P1 执行与 P2/P3 搁置记录)。

### 2026-10-30: 用 `ls data.*` 拼 snap.lst 会混入 .single/.binary 派生文件

**Mistake**: 测试 `petar.data.process` 自动检测时用 `ls data.* data.0 data.1 > snap.lst` 生成快照清单，通配把 `data.0.single/.binary` 也列入；process 对每个清单项施加原始快照的 24 字节头偏移，派生文件（无头）被错读，报 `binary file size ... not aligned with dtype itemsize` ——与真正的 schema 错配同指纹。

**Root cause**: `data.*` 同时匹配原始快照与派生后缀；`petar.data.process` 的快照清单只应含原始快照路径（`data.<N>`），`data.snap.lst` 由求解器事务性生成即为正确来源。

**Prevention rule**: 构造快照清单用精确模式（`ls data.[0-9]*` 后过滤派生后缀，或直接用求解器生成的 `<prefix>.snap.lst`）；读回错位排查时先核对清单内容是否混入 `.single/.binary/.npy` 等派生文件，再怀疑 reader kwargs/schema。

### 2026-10-30: 单元素元组误作成员测试——`opt in (a, b)` 恒 False，显式 flag 被静默覆盖

**Mistake**: `petar.get.object.snap` 的显式 flag 检测写成元组对字符串列表做 `in`（Python 语义：元组不是列表任一元素），四个检测全部恒 False；自动填充覆盖了用户的显式 `-i/-t/--use-mpfrc`。functional smoke 一直全绿——它传的 flag 恰与检测结论一致，覆盖不住优先级回归。

**Root cause**: 成员测试的类型错误在 Python 里不报错只永假；测试只验证“默认路径正确”未验证“显式输入胜出”的优先级不变量。

**Prevention rule**: ① 多 token 任一匹配写 `any(tok in (...) for tok in tokens)`，永不用元组对列表做 `in`；② 优先级/覆盖类逻辑的验证必须用**与默认相反的显式值**做 disagreeing-flag 复现（显式错值应被保留并让下游大声失败，而不是被“纠正”）；③ 交叉验证只比对探测器能**唯一钉死**的事实——tier 解析胜者不是 ground truth（同题另见 schema.py `_verifyMetaAgainstStructure` 修复：稀有构建的正确 sidecar 不得被 tier-0 嗅探否决）。

### 2026-10-31: 迁移重构丢策略——schema.py 拆解后交叉验证静默消失

**Mistake**: 消解 schema.py 的类迁移重构中,sidecar 与结构的交叉验证(防拷贝错配 sidecar)只搬了检测、没搬验证——wrong-sidecar 场景从"拒"退化为"静默接受";同轮还发现 `__func__` 重绑单个 classmethod 无法让 Binary/GroupInfo 复用整套机制(cls 错绑成 Particle,验证用了错误记录布局,误拒合法数据)。

**Root cause**: 按"函数"而非"行为清单"迁移——每个函数都有归宿≠每个可观察行为都有归宿;classmethod 机制是成组的,单方法重绑破坏 cls 一致性。

**Prevention rule**: ① 迁移/拆解类重构前先列**可观察行为清单**(每条对应一个自检场景:selftest 的 4 场景即此清单),迁移后逐条对账,清单缺项即测试缺口;② 多个 classmethod 协作的机制用 **mixin 类**整体复用(单一继承点,cls 全程正确),不用 `__func__`/委托单方法;③ "检测"与"验证"是两个行为,重命名/合并函数时最容易只留其一。

### 2026-11-02: 伴生文件副本的文件名必须按生产者的命名规则推导——is_file() 守卫会掩盖死分支

**Mistake**: lagr 变体 scratch 隔离里,求解器 sidecar 副本用 `snap_list.stem + '.meta'`(→ `data.snap.meta`)推导,而求解器实际写 `<output-prefix>.meta`(`data.meta`);`if solver_meta.is_file()` 守卫让这个错名副本静默变成死代码,scratch 运行悄悄回落到结构嗅探路径——std 上无感,但 bse/galpy/稀有布局 case 上会退化为 tier 抑制警告甚至 AmbiguousSchemaError。Reviewer 比对磁盘文件与 `src/io.hpp` 命名规则后抓出。

**Root cause**: 伴生文件名从"手头对象"(snap list 文件名)猜,而不是从生产者的命名契约推导;`is_file()` 守卫把"找不到"吞成无操作,分支死了没有信号。

**Prevention rule**: ① 复制伴生文件前先确认生产者的命名规则(读写入方代码/实际 ls 产物目录),文件名从 `output prefix` 等契约字段推导,不从相邻文件名拼接;② 带 `is_file()` 守卫的复制分支,验收时必须 ls 目标目录确认副本真的落了(守卫静默跳过=死代码无告警);③ 依赖 sidecar 的测试路径,日志/报告应能区分"sidecar 命中"与"结构嗅探回落",否则隔离副本缺失不可见。

### 2026-11-02: 裁剪工具不得静默改变文件格式标记;读取侧应自动识别而非依赖调用者记住格式

**Mistake**: `petar.data.clear` 裁剪 `data.prof.rank.*` 时丢掉了列名 header 行——fresh 运行写 header、restart 保留、经 data.clear 的文件没有,同一文件族三种形态;读取侧(`Profile().loadtxt(skiprows=)`)要求调用者知道 header 在不在,连 functional 检查都无条件 `skiprows=1`,对无 header 文件静默丢掉第一行数据(10 行读成 9 行,无人察觉)。

**Root cause**: 流裁剪工具按"纯数据行"处理 ASCII 流,没有把 header 视为文件格式的一部分;而读者把格式知识外包给调用者,两层都无信号。

**Prevention rule**: ① 输出格式必须全族统一:同一族流要么都有格式标记要么都没有——为单一文件族加独有标记(header/前缀行)就是制造多形态的根源,加之前先对照其他流;② 格式不一致的修法优先改生产侧恢复统一(prof header 已于 1868e 从写入端移除,与 status/lagr/core/esc 一致无 header),不新造读取侧特判;③ 历史多形态数据靠通用机制兜底(路径构造的通用标题行跳过对任何 ASCII 文件生效,非某类专属),不为单一类写专属探测;④ 测试的读取检查禁止无条件 skiprows——必须走自动路径,否则丢行是静默的。

### 2026-11-06: output() 不总在提交窗口内——t=0 初始输出在窗口外

**Mistake**: 实现 packed 快照输出（-w 4）时把记录 staging 注册进 OutputCommitManager、随窗口提交：std-packed 冒烟稳定出现"索引整体错位一条"（卷首记录丢失、idx 行 0 指向记录 1 的字节）。第一轮修复（共享 staging 文件改为按 nfile 逐记录 staging）无效——同样错位原样复现，浪费一轮完整重建+冒烟循环（且该轮又因 VERSION 跳过重建跑了陈旧二进制，见 2026-10-01 条）。

**Root cause**: 初始 t=0 快照的 output() 调用发生在任何 beginWindow/commitWindow 之外；beginWindow() 开头就 records_.clear()，窗口外注册的 staging 永远等不到提交即被丢弃；而 idx 行写在持续打开的 tmp 流里随下一个窗口正常提交——于是"索引行在、记录字节不在"。-w 1 无此问题是因为它把快照直接写最终文件（output 时刻即完整落盘），不依赖窗口。

**Prevention rule**: 给 PeTar 新增输出风格时，output() 时刻即应完整的载荷（快照记录字节）不要走窗口批量 staging——立即 append 落盘；需要与 status 行同事务的只有"提交记录"语义（packed 的 idx 行：在 registerTransactionalOutputs() 内注册、随窗口 Append 提交），崩溃自愈靠启动时按提交记录截断载体尾部（见 doc/packed-output_notes.md）。判定指纹：idx 与卷内记录头整体错位一条 = 窗口外输出丢了记录。"立即落载体 + 延迟提交记录"的配对还必须双向校验不一致：提交记录引用的载体缺失要中止，反向（载体有字节但无任何提交记录，如崩溃在首次窗口提交前/idx 被删）同样要中止——只堵一边，另一边就是静默错位（1875e 审查发现）。

### 2026-11-06: 成员级 writeAscii 严禁带行尾换行——DSM ASCII 快照每粒子裂成两行的隐形缺陷

**Mistake**: `StarParameter::writeAscii`(disk_star_merger.hpp)的 fprintf 带行尾 `\n`,而它是粒子记录的**中间成员**——每个 dsm 粒子输出成两物理行(100 粒子 200 行、18/12 列交错)。C++ 的 `fscanf` 按空白读取对新旧格式都兼容,所以重启/工具转换"能用";但一切按行/列结构的读取器(np.loadtxt、petar.Particle ascii 路径)全崩。自 2020 引入以来无人发现——functional 只跑 binary 快照,ascii 快照路径零覆盖;format.matrix 补上覆盖后当场暴露(dsm 一例失败,追到求解器原生 ascii 输出同样交错,排除工具嫌疑)。

**Root cause**: ① 成员 writeAscii 违反约定(换行只由记录最外层写者发出——soft_ptcl 的 n_ngb、io.hpp 的单行 header 是合法末尾);② fscanf 的空白容忍让缺陷在 C++ 生态内不可见,只在外部读取器爆炸;③ ASCII 输出路径无测试覆盖。

**Prevention rule**: ① 成员类 writeAscii 一律以空格结尾,不得带 `\n`;新增成员的 writeAscii 后跑一次 `awk '{print NF}' file | sort -u`(单列数=均匀记录);② 输出格式类缺陷要用**非自有读取器**验证(python/loadtxt),自带 fscanf 读得通不代表格式自洽;③ 求解器每个输出格式的每种 data_format 分支至少被一条测试真实走过——format.matrix 现在每 case 覆盖 binary/ascii 快照 × npy/ascii 产物。

### 2026-12-30: `petar.GWKick` 读 30 列、写 16 列——读取器类存在≠可用

**Mistake**: Reviewer 对 PR #8 冒烟产物实测 `petar.GWKick().loadtxt(<真实 .gw_kick 文件>)` 报 `ValueError: (16) mismatches (30)`；资产文档示例本身用的是 `BSEKick`（正确），但旧 `GWKick` 类是一个无法读任何文件的死类。

**Root cause**: `tools/analysis/bse.py` `GWKick`（L888）的 keys 列表（vkick 3 矢量、time、m1/m2/mf、r1/r2/rf、semi、ecc、chi1/chi2/chif、am、dr）是设计稿；实际写入器（`src/ar_interaction.hpp` ~L1511 与 `bse_test.cxx`）写的是 `id1 id2 k |v|` + `StarParameter.printColumnAscii`（kw m0 mt r mc rc ospin×3 epoch tphys lum）共 16 列，不写矢量 kick、不写 am/dr。格式从 GW kick 接入起就这样，PR #8 未改动列含义（只修正了 |v| 的单位：旧值多除了一次 vscale）。

**Prevention rule**: ① 读 `.gw_kick`/`.sn_kick` 用 `BSEKick`（16 列）；需要 pre-merger 双星、remnant 与 kick 大小的合并视图用 `GWKick().getKickInfo(type_change, kick)`（1885e）：用 `BSEMerge.getMergeFromTypeChange` 定位并合，pre-merger 取并合事件自身的 init（`getMergeFromTypeChange` 返回的 init 是双星首条记录），remnant 取 kick 记录；vkick 只有大小，am/dr 不在流里；② 新增/修改事件流写入器时，同一改动里用真实产物跑一遍对应读取器（`loadtxt` 严格列匹配）；③ pre-merger 的 3D 自旋不可靠：BSE 的 bpp 记录只写 ospin 标量（见本文件「BSE bpp 记录的 3D 自旋列只有 PeTar 写的 init 记录有效」条）。
