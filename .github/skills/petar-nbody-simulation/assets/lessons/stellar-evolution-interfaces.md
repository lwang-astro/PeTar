# Lessons — Stellar-Evolution Interfaces

> Incident records (BSE/SSE/mobse/bseEmp/SEVN, stellar-evolution interrupts, kicks, DSM and TDE channels). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-16: DSM 并合残骸锚到簇质心致伪双星混入 AR 积分——重生位置须避开 SMBH

**Mistake**: tsalm2p3（DSM 构建）两个生产 run（drag t≈1971 / nodrag t≈6320.5）NaN 崩溃：盘内形成含 1e8 M☉ SMBH 的 214+ 成员巨型 hard cluster 后，恒星对并合走 `setRemnantOrbitToCM`（`disk_star_merger.hpp`，调用点 `hard.hpp` writeBack 路径），残骸位置被覆盖为 **cluster 质心**——质心被 SMBH 主导，残骸实际落在 SMBH+0.17 AU；`redistributeStar` mode 1 以该距离为重生半径，1 M☉ seed 星生在 SMBH 旁（a≈0.065–0.155 AU），1e8:1 伪双星混入链式 AR 积分 → NaN → `hard.hpp` `assert(!std::isnan(vbk.x))`。

**Root cause**: "残骸放质心"对质量同量级的 cluster 成立，但含超大质量中心天体时质心 ≈ SMBH 位置本身；重生半径继承质心距离即产生极端质量比密近双星，超出 AR 可积范围。原设质心的动机（怕残骸速度过快漂移）经量化排除：窗口 ≤1 tree step 内理论上限漂移 ~0.4%，实测仅 ~2 AU，且 redistributeStar 本会重新生成圆轨道速度。

**Prevention rule**:
1. 2026-09-16 修复：`setRemnantOrbitToCM` 不再覆盖 pos/vel（保留 writeBack 的真实并合位置）；如需再改进，用并合双星的质心（而非全 cluster 质心）定重生轨道面。
2. 任何"把粒子放到某质心/代表点"的设计，先检查该代表点是否被极端质量成员（SMBH/IMBH）主导。
3. 相关但不同的后续坑：Configuration Hygiene 2026-09-20（零质量镜像粒子与残骸逐位重合的 0/0 NaN）；Restart/Resume 2026-09-16（重启派生参数过期触发 559 断言）。

### 2026-09-20: DSM 并合后零质量粒子与残骸重合——eps=0 下 0/0=NaN

**Mistake**: `calcMergerProperties` 把去活化的零质量粒子 `p0` 停放在 `-pm->pos`（关于 group c.m. 的镜像点）。对双成员 group（AR 在 group c.m. 系积分，质量加权和为零），`pm->pos` 可舍入到精确 0（等质量对必然），镜像点与残骸**逐位重合**；eps_sq=0 时 AR/Hermite 力与能量循环算出 `0/0 = NaN`，依次毒化 `epot_`/`etot_ref_`/`gt_kick_inv_`/`de_change_interrupt_`，group break 时经 `accumDESlowDownChangeBreakGroup` 进入 `energy_.de_cum`，最终触发 `hard.hpp` 的 `ASSERT(!std::isnan(energy.de))`（生产运行表现为并合事件后能量误差永久异常）。2026-09-16 的修复（case 2，残骸重锚定）只覆盖了另一条路径，未覆盖此重合。

**Root cause**: 815af98 用精确镜像替换旧的 `pm->pos*(1+1e-8)+1e-12` 停放时，未考虑双成员 group 中 `pm->pos == 0` 精确成立的情形；NaN 只在**精确**重合时出现（r≠0 时零质量对贡献恰为 0），因此只有个别并合触发——表现为随机、不可必然复现。Makefile 的 `HARD_SRC` 依赖表漏掉 `disk_star_merger.hpp`，头文件改动不会触发重编，也会让"修复未生效"假象。

**Prevention rule**: 任何"停放/重生"粒子的代码必须保证与所有粒子保持有限距离（对零质量粒子，任意 r>0 的相互作用严格为 0，只有 r==0 产生 0/0）；DSM 侧已改为重合时按并合前分离向量偏移 `1e-3*|dr0|`。调试此类"偶发 NaN"用条件 watchpoint（`condition N isnan(*(double*)addr)`，注意用裸地址而非符号名——跨帧求值会失败）。`disk_star_merger.hpp` 已补入 `HARD_SRC`（Makefile 与 Makefile.in 同步）；对仍可能未列入依赖表的头文件，改动后需 `touch` 其 includer 或先对照 `HARD_SRC` 检查。同函数内 `pm->dm` 累加顺序（先加后赋值 mass）已对齐其他质量变更点的模式（2026-09-20 修复，原顺序恒加 0）。

### 2026-10-04: 接线跨库状态先验证消费端存在——写而无读即删除

**Mistake**: SEVN 分支的 `BSEManager::initial()` 一直在写 `value3_.idum`(含 MPI rank 偏移),代码形态与旧 BSE 的 COMMON /VALUE3/ 播种完全一致,审阅时自然认定"SEVN 种子已接入"。实际上:SEVN 库既不导出也不读取 `value3_`/`rand3_`(`nm libsevn_lib_static.a` 无此符号,头文件零引用),写入的是 PeTar 侧自建的孤儿结构;而 BSE 家族的 kick 早已改走 Fortran `rand_f64()`(PeTar 并行随机,`--rand-seed` 播种),`-idum` 选项同样无人消费。死代码让"随机数不可复现"这一真实缺陷被掩盖。另外 sevn.x 的 CLI 解析要求 argc(含 argv[0])为**奇数**——所有选项必须严格 `-名 值` 成对、不接受无值开关,否则直接报误导性的 "odd number of option-value arguments"(此时 argc 其实是偶数),无法用作对照排查。

**Root cause**: 上游 PR 按旧版 SEVN 的 BSE 式接口写种子代码,SEVN 库后来换成自带 `utilities` 随机数,接口蒸发但调用侧残留;静态审阅只看"写没写",没验证"谁在读"。CLI 坑在 SEVN 源码 `src/general/params.cpp` 的 `SEVNpar::load`(n%2==0 即报错)。

**Prevention rule**: ① 接线随机种子(或任何跨库状态)时必须验证消费端存在:查库符号导出(`nm`)与头文件引用,写而无读即删除,不留"安慰性"代码;② 判断某 CLI 选项是否仍有效,反向 grep 其 `.value` 的全部消费点,而不是看帮助文本;③ 排查 sevn.x 时所有参数写成 `-名 值` 成对形式(布尔也用 `-名 true/false`),argc 保持奇数。

**后续(2027-01-02)**: 被"安慰性代码"掩盖的真实缺陷——SEVN 随机数不可复现——已修复(1893e,PR #86)。做法正是本条规则①的正向应用:先在 SEVN 头文件里找到真实的消费端——`Star`/`Binstar` 构造函数的 `rseed` 参数(`Star::init` 在 `io->rseed_provided()` 为假时用它 `utilities::mtrand.seed(rseed)`,`rseed==0` 则回落到 `gen_rseed()` 的 `std::random_device`,所以 PeTar 侧把 0 映射为 1),再由 `draw_sevn_seed()` 从 PeTar 并行随机流(`rand_uint64`)逐构造取种子。独立驱动 `petar.sevn` 实测:同 `--rand-seed` 两次输出逐字节一致,异种子 6 次 SN kick 速度全部不同,合并前同种子两次不同。

### 2026-10-04: `isCallBSENeeded` 新增调用条件须核对主调 dt>0 不变量

**Mistake**: N1k 无双星 SEVN 运行在 t=7.75 Myr(BH 形成后)触发 `ar_interaction.hpp:1230 (dt>0)` 断言。直觉归因方向全错:先怀疑 SEVN overshoot(dtmiss<0 使 time_record 超前)——独立工具逐星实测排除;真因是 dt **恰好为 0**(bit 级 `time_record == time_interrupt == time_now`,gdb 十六进制比对确认):被 SN 踢出的 BH 与 MS 星新形成**双曲对**(semi<0, ecc 1.88),两成员 SSE 状态已同步到 time_now,而 `isCallBSENeeded` SEVN 分支对 unbound 对(`_semi<=0`/`_ecc>=1`)无条件返回 true、不查 dt——主调方的 `ASSERT(dt>0)` 不变量被破坏。非 SEVN 分支无此规则,故 bse 免疫(对照实验存活只是巧合性证据)。修复:unbound 对仅在 `max(dt1,dt2)>0` 时调用,否则推迟到下一中断点。另一坑:首次修复后回放仍复现断言——worktree 头文件 mtime(17:33)晚于二进制(12:04,时钟跳变导致 make 未感知头已更新),编译的还是旧头;gdb 断点行号与源码不符是唯一线索。

**Root cause**: 上游 SEVN 分支新增"负 SMA/高心率即调用"判据时,没有与主调方 `dt = time_now − max(time_record) > 0` 的前置约定对齐;dt=0 调用本就无演化量可做。构建侧:文件 mtime 时钟跳变使 make 依赖失效。

**Prevention rule**: ① 时序断言类崩溃,先 gdb 十六进制比对涉事时间量(==0 与 <0 的区分直接决定归因方向),再用同 IC 的对照模式解释差异来源,不接受"对照组存活"作为充分证据;② 给 `isCallBSENeeded` 类判据函数加新调用条件时,必须核对主调方对该调用成立的全部隐含前提(此处是 dt>0);③ cp+make 之后、回放之前,核对 `binary_mtime > header_mtime`,不符则 touch 强制重建——gdb 断点行号与源码不符即为陈旧二进制的特征信号。

### 2026-10-04: SEVN 上游合并：静态审查不替代真编译；表越界先实测再写文档

**Mistake**: 审视 SEVN PR(#79) 合入 master 时,静态审阅只抓到 Makefile/tools 层问题,实际构建验证连续暴露:非 SEVN 构建(bse/mobse/bseEmp)全部编译失败(`bse_interface.h` 的 Fortran `merge_()` 调用丢分号、两处空 `#elif`、`../src/io.hpp` include 被挪进 `#ifdef SEVN`),`Makefile.in` 的 `se_modfe` 与 `bse-interface/Makefile.in` 的 `BSE_LIB_S` 两个变量名 typo 让 `--with-interrupt=bse` 静默退化成无 BSE 构建、测试工具丢失 `-lbse`——无任何报错。SEVN 模式长期只有静态审查+伪造安装 dry-run,从未真编译;装好真 SEVN 后首次编译连续暴露 7 处:① bse-interface 子目录用顶层相对路径找 SEVN 头文件(IO.h not found);② `IOParamsBSE::idum` 成员声明在合并中丢失但 SEVN 构造函数仍初始化它;③ SEVN 构造缺 `fname_par` 初始化(IOParams<string> 无默认构造直接编译错);④ 保存参数文件块缺 `#elif SEVN` 分支;⑤ `isCallBSENeeded` 的 SEVN 分支少一个 `}`(整个 BSEManager 类花括号失衡,导致后续文件所有报错全被误导成"constexpr 成员"之类);⑥ `petar.sevn` 链接缺 `-lrand`;⑦ initdata.sh sevn 模板 19 列应为 18 列。运行期 PeTar 侧输入读取(42 列/星 18 列)、表加载均通过,却长期被 `MZAMS 0.91 out of range` 阻塞,当时推断为"库版本↔表集版本不匹配"并写进了 SKILL/plan;实测(petar.sevn 逐质量探测)推翻:非 gold MIST 表(AGBnotpedantic)在部分 Z 下 ~1 M☉ 以下覆盖稀疏,换 `SEVNtracks_MIST_AGBrobust_gold` 后 0.7 M☉ 起全通(0.65 失败,90+ 失败@Z=0.00142857),且 SEVN 安装器不拷贝 tables/,`--tables` 必须指向 SEVN 源码目录。另有三处误导:用共享 checkout 验证 PeTar master 时误配 SDAR experiment(`adr` 私有)与 FDPS master v8.0(profile API 改名),`adr`/`collect_sample_particle`/`IOParams<PS::S64>` 三类错误全是版本配对假象;`~/bin/petar.bse` 是 bse-interface 的独立测试工具(bse_test.cxx),与主程序家族二进制同名;端到端首测报"requiring 18, only obtain 17",根因是已安装的 `~/bin/petar.init` 还是修复前的 19 列旧版。

**Root cause**: 上游 PR 只在自己环境、只在新增特性模式下编译验证——`#ifdef` 新分支天然掩盖旧分支的语法破坏(preprocessor 直接剪掉 #else 分支,语法错误不可见);Makefile 条件分支 typo 属"静默功能退化"类,configure/编译都不报错;合并时保留的"实验侧 if 块开括号 + 上游侧结尾"混搭在条件分支组合下漏了一个闭合,花括号平衡与 `#if/#endif` 配平是两个维度——dry-run 与静态检查都不能替代真实编译。运行期:报错范围来自表元数据标称值,真实覆盖由轨道裁剪决定;多仓工作区(共享 ../SDAR、../FDPS checkout)里分支配对关系没有显式记录,`petar.bse` 一名二物从未被文档强调,已安装工具与仓库 HEAD 漂移没有检查习惯。早先一章把"sevn.x 也因 CLI 解析怪癖跑不起来、无法对照排除"直接推断为"库版本与表集的匹配问题,非 PeTar 集成层"写进 SKILL/plan,未经实测证伪。表覆盖与运行前提的机制事实已记录在 `doc/sevn_integration_plan.md`(D6 表)与 SKILL.md Gate 4,本条只保留教训。

**Prevention rule**: ① 审阅/合并 stellar-evolution 类 PR 后,至少在 bse 模式完整 configure+make+微运行(10 分钟内),不接受"只看 diff";② SEVN 类条件合并后必须真编译(sevn + bse 两模式),检查包括:#if/#endif 配平 + 花括号净深度(`cpp -E -DSEVN ... | 数 {}`)两层;③ 大型合并解决冲突后,用脚本 diff 两边所有特性关键词(SEVN 等)出现的行集,审计自动合并是否吞掉 `#ifdef` 块,再数 `#if*/#endif` 配平;④ 子目录 Makefile 引用仓库根相对路径时必须做 `$(patsubst ./bse-interface/%,./%,...))` 之类的上下文换算或用 @prefix@ 单独导出;⑤ 验证某分支的 PeTar 前先确认依赖配对:PeTar master↔SDAR master+FDPS ≤8.0 前版本、PeTar experiment↔SDAR experiment+FDPS 8.0,用临时 worktree 钉住依赖版本(`git worktree add --detach ... <tag>`),不碰共享 checkout;⑥ 冒烟主程序用 `petar`(经 petar.select)或完整家族名(如 `petar.mpi.omp.avx512.bse.galpy`),`petar.bse` 永远指测试工具;⑦ SEVN 运行环境三要素先备齐再跑:MIST 表(`--tables`)+ `--tabuse_rhe/rco/envconv false` + 质量下限 0.7 M☉(MIST)/2.2 M☉(PARSEC 默认表);⑧ 首跑报"out of range"先查所用表集的质量/金属丰度覆盖,再怀疑集成代码;⑨ SEVN 质量/Z 越界先做逐点探测(`petar.sevn --tables <集> -z <精确Z> 质量1 质量2 ...`),再读 `tables/tables_info.md` 的覆盖说明,gold 表优先;⑩ 凡"工具行为怪异",先 `diff` 已安装副本与仓库版再查代码;⑪ 运行期新结论必须实测(本条:gold 表 + N1k 无双星全程跑通 + type_change 事件落盘)后才更新 SKILL/plan,推断性结论要标注"未验证"。

**Ruled out**:
- "MZAMS out of range"是库版本↔表集版本不匹配 / PeTar 集成层缺陷 — 实测推翻:非 gold MIST 表(AGBnotpedantic)在部分 Z 下 ~1 M☉ 以下覆盖稀疏(SEVN 的 `tables/tables_info.md` 明说未达 CO 燃烧的轨道被裁剪),报错信息引用的 0.7–150 是标称范围不反映实际网格;换 `SEVNtracks_MIST_AGBrobust_gold` 后 0.7 M☉ 起全通(0.65 失败,90+ 失败@Z=0.00142857)。
- 用 SEVN 自带 sevn.x 作对照排除集成层 — 不可行:sevn.x 因 CLI 解析怪癖跑不起来(要求 argc 为奇数,见 [Stellar-Evolution Interfaces] 2026-10-04「接线跨库状态先验证消费端存在——写而无读即删除」),无法对照排除。
- 端到端首测"requiring 18, only obtain 17"是代码侧问题 — 根因是 `~/bin/petar.init` 还是修复前的 19 列旧版。
- 静态审查 + 伪造安装 dry-run / 只看 diff 足以验证合并 — dry-run 与静态检查都不能替代真实编译;"宏配平(#if/#endif)检查"无法发现 ⑤(花括号平衡是另一维度)。
- 共享 checkout 上的 `adr`/`collect_sample_particle`/`IOParams<PS::S64>` 报错是 PeTar master 缺陷 — 三类错误全是版本配对假象,PeTar master 实际配 FDPS ≤v7.1c + SDAR master。

**Sources**: merged from the entries of 2026-10-03, 2026-10-04, 2026-10-04 (pre-split lines 970–977, 978–985, 994–1001; originals kept in git history before commit 6bd0ac7).

### 2026-10-05: 双星中断断言与 SEVN merge 无关——归因先 blame 失败行再 `cpp -E` 对比

**Mistake**: BSE 双星两个断言(ar_interaction.hpp:1230 `dt>0` 与 :1342 零质量星)恰好在 SEVN 集成提交(55d09bd/1a12bab)合入次日复现,时间上高度可疑;且 ±hard.hpp 修复 A/B 表现为"换个位置崩",容易被读成"merge 引入新缺陷"。

**Root cause**: (1) 归因依据是时间邻近而非代码谱系:git blame 显示两条断言及其触发判据(isCallBSENeeded 的 Roche/trflow 分支)分别引入于 2021-01、2024-04、2024-07、2024-10,远早于 2026-10-04 的 merge;用 `g++ -E` 携带目标构建完整 -D 集(SEVN 未定义)对 bse_interface.h 做 merge 前后真实预处理对比,BSE 可见差异仅剩:readAscii 错误消息计数修正(fscanf 本来就按 12 列读)、#endif 后分号重排、static constexpr 重构、选项解析重构——无数值路径变化(手写 ifdef 剥离脚本连续两版都有 bug,不可靠)。(2) 运行对照方法错误:默认 `--rand-seed` 固定后仍不可复现——同一二进制、同 seed、同线程数(1 rank/2 threads)两次运行分别崩在 hard.hpp:3116(NaN vbk)与 ar_interaction.hpp:1342,BSE 中断处理的线程交错使每次运行对"崩在哪"重新采样,单次崩溃签名不能区分代码变体;而 pre-SEVN 二进制(worktree 1a89cd2)同输入 seed 1 即精确复现 Case-B 断言。

**Prevention rule**: ① 归因"最近合并"前先两步:blame 失败行与触发判据的引入日期;对涉事头文件用 cpp -E(带目标构建完整 -D、目标宏未定义一侧)做前后对比,不要肉眼扫 diff 或手写宏剥离脚本;② BSE 家族运行对照必须重复多次比较"崩溃集合"是否一致,`--rand-seed` 固定不构成可复现性保证(结论自包含:两条断言行均 2021/2024 引入,cpp -E 全 -D 对比 merge 前后 BSE 可见代码无数值路径变化,pre-SEVN worktree 二进制同输入复现 Case-B 断言);③ 对称性检查:一侧修了某判据缺陷(如 1a12bab 只给 SEVN 分支加了 dt>0 guard)后,必须检查其他 interrupt 分支(BSE/mobse/bseEmp)是否需要等价 guard。

### 2026-10-05: 防御性 clamp 照搬前先查危害是否已被根修

**Mistake**: 修复双星两断言后,我在 postProcess 又加了 `std::max(time_interrupt_max, time_now)` clamp,理由是"单星路径 modifyOneParticle 已有同款防护,注释列了两个危害"。用户追问后查证:两个危害都是已修复的 bug——hard dump 时间偏移(40b1ee4 已在 hard_debug 源头修复,clamp 只是残留 harden)、Hermite dt-max 超 drift 步宽(1bc65f9 已修)。Case-A dump 里 stale-max 也从未发生(触发是正常排程 ti=rec+dtstar 恰落在 time_now)。同轮还发现 isCallBSENeeded 的 SEVN 分支里 `getTimeStepBinary(...) < dt_sevn` 轮询自 SEVN 集成起就是死代码:束缚对走第一判据,else 分支要求束缚对与 !call_flag 矛盾;SEVN 下一事件时间本就由 postProcess 的 getTimeStepBinary 写进 time_interrupt,不需要检查时二次查询。均已移除。

**Root cause**: 把"别处有防护"当成"此处需要防护",没有验证危害在当前代码是否可达;把 2024 年注释列举的 hazard 当作活机制,而没查这些 hazard 对应的根修提交。SEVN 死代码则源于集成时照搬了不成立的假设(检查时轮询替代排程),从未做可达性推演。

**Prevention rule**: ① 加防御性 clamp/assert 豁免前,先回答:当前代码里这个危害可达吗?用 git log -S 找防护代码的引入提交,读它修的根因是否已在源头修复;若已根修,防护只是残留,照搬等于掩盖未来的真 bug。② 不变式类(time_interrupt_max >= time_now)设计上应严格成立,违反即 bug:暴露优于 clamp,clamp 只应存在于已知的工具性时间偏移场景(如 hard_debug 回放)且需注释指向根修提交。③ 评审继承的判据代码时做可达性推演:第一判据已覆盖的状态,后续分支是否可达;不可达即删。

### 2026-10-05: BSE 双星两断言——dt>0 不变式要求两成员都落后；kw15 须豁免

**Mistake**: (1) Case A(dt>0 断言)最初归因为 Roche/trflow 非时间判据在 dt=0 时触发;实际 trflow.f 对已溢出恒星返回正值(一个轨道周期),dt=0 永远不会触发——真机制是新 group 形成时成员 time_record 混合(一个已在 time_now、另一个因 SSE 事件 dtmiss 落后),isCallBSENeeded 第一判据 `(_dt1>0 or _dt2>0)` 只要有一个落后就调用,catch-up 后二体区间恰为 0。(2) Case B(零质量星断言)假设是 merger 簿记泄漏;实际 hrdiag.f 三处(544/798/979)在无残骸超新星(PISN/碳点燃失败)时合法返回 kw=15/mt=0,evolv2 内部产生时只记 type-change 事件(event_flag≤2),断言在 postProcess 已有的零质量清理之前就 abort。两次都是 hard.debug dump 重放 + gdb watchpoint(bin_interrupt.status)定案,静态假设全部偏了。

**Root cause**: (1) 断言编码了错误的不变式("dt>0"实际要求两个成员都严格落后于 time_now),而混合 record 状态在新鲜 group/重组时常规出现;(2) 事件分类根因:evolv2.f 的 kw15 转变经 goto 135 本就写 marker 12(no remnant),真正的漏在 PeTar 侧 evolveBinary 的 kw15 早退分支——SSE(evolv1)产生的 kw15 无二体事件通道,该分支把状态记成 type 2 且仅伴星有事件才记录;修正为始终记 type 12,isNoRemnant→event_flag=5,断言门自然关闭,断言恢复严格(豁免移除)。消失处理最终为"每处自含":叶子 catch-up(catchup_modify==3→status=merge 且 modify_return=max(...,3))、叶子 postProcess mass-zero(既有)、树分支单成员注册点(branch==3→merge,带 destroy 保护);最初的集中提升块已删。中途教训:catch-up 注册曾写死 modify_return=2,把 3(消失信号)吞掉——父树节点永远看不到 3,hard.hpp 非 merge 路径的 ASSERT(!isUnused) 会炸;返回码语义必须透传(std::max),不得整体覆盖。诊断方法论:t=12.5 快照全净 + binary_merge 无新行即可排除 merger 泄漏,锁定窗口内 SSE/evolv2 直接产生。

**Prevention rule**: ① 排查 BSE 断言先取 dump 实际状态再验证触发过程:状态假设(成员 time_record/time_interrupt/kw/tphys)用 hard.debug -m 2 静态读回,触发序列用 -m 0 重放;不要从判据代码反推触发路径——反推两次都错(Roche 假设、merger 泄漏假设);② 对 BSE/SSE 返回值写 invariant assert 时必须核对 Fortran 侧全部产出通道(kw15 三处、mix.f 一处),"mt>0"类断言要豁免 kw15 或改为检查 kw 一致性;③ 中断状态机:凡设 status!=none 必须同时 setBinaryTreeAddress(SDAR checkParams 强制),编辑该区域后若新增状态赋值路径,grep 确认每个路径都带地址;④ 修复后必须重放原 abort dump 回归——本次重构(catch-up 前置)曾意外丢失入口 setBinaryTreeAddress,gdb watchpoint 立即暴露。

### 2026-10-05: checkConsistence 质量备份断言在 STELLAR_EVOLUTION 下无效

**Mistake**: pulsar 分支 debug 模式跑 binary_test 在 T=18.49 abort 于 `artificial_particles.hpp` checkConsistence 的 `abs(mass_cm_check-getMassBackup())<1e-3`,形态像质量簿记 bug。addr2line 定位真实触发点是 hard.hpp `driftClusterAndArtificialCMAndWriteBack` 中 AR 积分刚结束处:该 checkConsistence 执行在 BSE 步内质量演化之后、`setMassBackup()` 刷新(hard.hpp ~1914)之前,比较对象天然是"新成员质量和 vs 旧备份快照"。任何单步超 1e-3 的恒星演化质量损失(星风/SN/质量转移,pulsar 测试必含 SN)都必然触发——断言编码的不变式与代码自身数据流矛盾,不是 bug 信号。

**Root cause**: 备份同步是离散事件(每硬步末刷新;软侧 CM 质量由 calcRsearchAndGetMassBackupAndsetGroupDataToCM 在刷新后另行同步),BSE 恰在两个同步点之间改成员质量;1e-3 容差只是对单步质量损失的任意猜测,SN 超它数个量级。同构隐患:`correctOrbitalParticleForce` 内 `m_ob_tot` vs backup 的 1e-10 断言(orbit 采样粒子开启时同样会比较刷新前备份,当前默认关)。真正有效的簿记校验已存在(如 `ASSERT(getMassBackup()!=0.0)`、writeBack 的 dm 记账)。

**Prevention rule**: ① 写/保留备份类调试断言前先排数据流:断言点必须落在"生产者已写、消费者未改"窗口内,备份不变式只能在刷新点之后紧邻校验;② STELLAR_EVOLUTION 构建下任何固定容差的质量差断言都无效(单步质量损失无上界),应改用簿记类校验(非零、dm 记账);③ abort 栈先 addr2line 定位真实调用点再判断断言合理性,不要只看断言表达式。处置:删除该断言的 STELLAR_EVOLUTION 分支,保留非 SE 构建的 1e-10 版本(无质量演化时不变式成立)。

### 2026-10-24: BSE CE 并合不记 Coalescence 事件——成员消失≠已有终结事件

**Mistake**: 生产运行（grid7_binaries s11）97.75 Myr abort 于 ar_interaction 的 `getMass>0` 断言（旧版 1369 行/当前 1472 行）；0.86 M☉ WD + 5.46 M☉ HG 星在 ~44 R☉ 近心点进入 CE 并合。本地排查先被 FDPS S64 参数断层误导（见[Build & Configure] 2026-10-24「参数文件整数 tag 绑定精确 C++ 类型——换 typedef 后选项静默丢弃」目），修复 IO 后才到达物理层。

**Root cause**: evolv2（bse/bseEmp/mobse 三副本同病，继承经典 Hurley BSE）CE 以并合收场时只记 Common_envelope(8)：comenv 后 `com=.true.` 跳到 label 135，`if(com)` 分支跳过记录，Coalescence(10) 永不写出。PeTar 的 `isMerger`=10/14 把该终态（一员 kstar=15、质量 0）归为质量转移（event_flag≤2）→ 断言崩溃。gdb 断在断言行直接读 `bin_event.record` 数组即还原完整事件链（m₁ 0.86→0、kw 11→15、mc₂ 0.96+0.86=1.82 证实 WD 溶入核心）。

**Prevention rule**: 修复在源头（label 135 条件 `com.and..not.coel`，else 补 `com=.false.` 复位防 label 140 的 -1 结束标记被跳过；CE 存活与直接并合路径行为不变）。① 消费 BSE/SSE 事件流分类时逐条核对所有 comenv/coel 路径的记录行为，不假定"成员质量归零 ⇒ 必有 10/12/13 终结事件"；② 相邻边缘未修待观察：CE 双成员俱灭（com=true 且双 kw=15）仍跳过 label 140 的 type-12 记录；③ 这类问题应在事件产生方（evolv2）修复而不是消费方补丁——下游只做分类，不重写记录。

### 2026-10-24: TDE 延迟中断的三元优先级 bug——外部贡献模块先对照姐妹实现

**Mistake**: Rastello TDE 模块（a9978e1）的延迟 TDE 分支写 `std::min(time_now + drdv<0 ? t_peri : (period - t_peri), time_interrupt_max)`，实际解析为 `((time_now+drdv)<0 ? t_peri : period-t_peri)` 再取 min——`time_now` 偏移丢失、条件变成时间与 r·v 点积的无意义比较，延迟 TDE 会在下一次检查立即触发而非近心点。作者参考数据 10 事件仅 1 个 slowdown>1，此路径从未被生产暴露。

**Root cause**: `+` 优先级高于 `<`、`?:` 低于比较，编译器对 `std::min(a+b<0?x:y,c)` 无警告；同函数非 BSE delaycollision 路径（~1700 行）的正确写法带括号，合并外部分支时未对照。

**Prevention rule**: ① 合并外部贡献代码先 diff 同文件内的姐妹实现——同模式已有正确写法时，写法差异即疑点；② 表达式混用 `?:`+算术+比较时无条件加括号；③ 新模块必须有分支覆盖测试（T9 已覆盖直接触发/边界/路由/吸积；延迟+slowdown 路径的 IC 级测试归 S2——用 event 4/9 类宽双星 IC）。

### 2026-10-26: writeback 断言 `mass_bk!=0` 的真凶是单星 SSE 演化到 kw15

**Mistake**: 重启复现 `hard.hpp:3224 writeBackPtclForOneClusterOMP` 断言 `mass_bk!=0.0`,崩溃前恰有两份 `data.dump_binary_merger_*` dump,用户与首轮分析均归因于"并合产物零质量粒子被写回"。三点证伪:(1) BSE merger/no_remain 路径(ar_interaction.hpp postProcess mass-zero 分支)走 InterruptStatus::merge→强制破组→写回 unused 位→下一步 removeParticles 正常移除; (2) 崩溃步最近的 hard_large_energy dump(n4_g2 簇,粒子 957/958/1991/1992)全为正质量——崩溃粒子不在其中; (3) `data.bse.binary_merge` 里的并合对(1921+1922、139+140、2971+2972、2645+2646)不含崩溃粒子 id 3306。

**Root cause**: 单星(one-cluster singles)在 `driveForOneClusterOMP→modifyOneParticle` 中 SSE 演化到 kw=15 且 mt=0(本例 id 3306:kw 7→8@102.67、8→9@103.33、9→15@103.48,氦星完全消散):ptcl 标记 unused、质量置 0、modify_flag=3,但 one-cluster 路径只做能量记账——不入 remove_list、不强制 tree_mklist(petar.hpp:2584-2586 的挂载点被注释掉,而 removeParticles 只认 `mass==0 && isUnused()`)。写回把 unused 位复制进 system_soft 后,下一个 mklist 步的 `calcRsearchAndGetMassBackupAndsetGroupDataToCM→system_hard_one_cluster.resetParticleGroupData`(hard.hpp:4135,cm 视图 16 字节清零)或每步的 `kickOne setParticleTypeToSingle` 都会在下一次 removeParticles **之前**把 unused 位清成 (0,0)=single——幽灵粒子(质量 0、single 位)从此永不移除;下一树步 modifyOneParticle 再次把 ptcl 标记 unused(mt=0 恒成立),写回时 mass_bk=sys.mass=0 → 断言崩。NDEBUG 构建下不崩,但质量 0 幽灵粒子永久留在 N、树力和快照里。(MPI 路径 cluster_list.hpp:1299 早已注释掉同一断言并注明 "Unused particle has mass 0"。)用户报告的 halved-step 崩溃(101.5)为另一颗星同机制,与并合 dump 时间相邻纯属活跃区域巧合。

**取证方法(免重编译)**: ① 事件日志先于代码归因:data.sse.type_change.0.tmp 末行 kw→15、mt=0 即锁定崩溃星; ② gdb batch 对已安装二进制(仅 symtab 无 DWARF):先跑到 SIGABRT 拿 `__assert_fail` 调用点,`x/i` 反汇编定出各断言的 setup 地址(行号在 `mov $0xNNN,%edx`),再以该地址设断点重跑,从循环体反汇编解出寄存器含义(本例 rax=&sys[adr]、rdi=ptcl.id、0x150=sizeof(FPSoft)、0xfc=adr_org 偏移),按偏移手工解码 FPSoft(group_data@+208/+216、id@+200、star.kw@+96)即得双方位数证据; ③ dump2test 必须用同变体二进制(petar.mpi.omp.avx512.bse.galpy.dump2test),默认符号链接指向 merger 变体时布局不匹配报 "Group number<0" 假错。

**Prevention rule**: (1) 写回/移除类断言崩溃,归因先查两类事件流:data.bse.binary_merge(并合,no_remain 也在其中)与 data.sse.type_change(单星 kw→15 mt=0),崩溃时间对齐 tphys 列;merger dump 时间相邻不构成因果; (2) 任何"标记 unused 待移除"的位,必须审计从置位到 removeParticles 之间所有会写 group_data 的路径(kickOne、resetParticleGroupData、calcRsearch 的 cm 写回)——one-cluster 与 isolated 两条链对 unused 位的保全行为不同; (3) 修复方向:vanish 时入 remove_list(removeParticles 对 list 内粒子强制重标 unused,位被清也不影响)+ writeback 断言放行 ptcl-unused&&sys.mass==0 的待移除态(与 MPI 路径一致)。

**Fix**(2026-10-26 实施,1856e,经用户两轮审查定稿为"保位"方案,不再新增移除链路):根因是 unused 位在 vanish 写回到 removeParticles 之间被四处 cm/single 模式写入清掉——修复即给这四处加守卫,让 removeParticles() 既有的 (mass==0 && isUnused) 判据自然生效:① kickOne 不再对 unused 粒子 setParticleTypeToSingle;② resetParticleGroupData 跳过 mass==0 粒子;③ calcRsearchAndGetMassBackupAndsetGroupDataToCM 两个 bid 分支的 group_data.cm 写回对 mass==0 跳过(ptcl 与 sys 两侧);④ 重启参数初始化的 cm 清零对 mass==0 跳过(快照可含待移除粒子)。另保留:⑤ 写回断言 `mass_bk!=0` 对 ptcl 侧 unused 粒子放行(待移除窗口期内 mass_bk=0 是合法中间态,与 MPI 路径当年删除断言同理);⑥ kickSend 的 HARD_DEBUG 断言同样放行(仅代码审查,无 MPI 实测)。中间两版被否:correctSoftPotMassChange 内扫描注册(能量函数不应担移除职责)、SystemHard 注册表上报(与既有 mass+类型统一判据重复)。开发中遗的真实回归:重构版判据误用 `sys[adr].mass==0`(组成员恒 0,真实质量在 massBackup)致 2344 个有星风质量变化的成员被整批误删——N_remove 监控指标当场抓包;移除判据改动必须与 N_remove/事件流对账。验证:同一重启复现(100→106)零断言、五份 merger dump 与修复前逐位一致、N_remove=6 恰为窗口内 6 次消散/并合事件、t=105 能量误差 -1.2e-3 正常;100→125 全程跑通 EXIT 0、t=125 能量误差 -4.5e-5。残余可选跟进:为"SSE 单星消散→移除"链条加 functional 锁定用例。

### 2026-12-30: standalone `petar.bse` 单位陷阱——`-b` 周期列是 [IN] 单位不是天

**Mistake**: 验证 Gitee PR #8（GW kick 修复）时用独立驱动跑 30+20 M☉ BBH，`-b` 表周期写 0.1（意图 0.1 天），输出 `P0[days]=3.6525e+07`（被读成 0.1 Myr），20 Myr 内无并合；au–Msun–yr 单位制下 `-t 20` 只到 20×1e-12 Myr；全 1 单位制（rscale=1 Rsun、vscale=1 km/s，**非自洽**）与 au–yr 单位制下残骸自旋方向不同（kick 大小与质量逐位相同）。

**Root cause**: 驱动把表中的 `period` 直接当 NB 时间传给 `evolveBinary`（`period_days = _period*tscale*myr_to_day`，`-h` 首行标 `unit:IN`，但输出列表头写 `P0[days]`，字段名也叫 period）；`tend = time*tscale` 与 `getTime() = tphys/tscale` 比较，tscale 被平方；驱动先算 Rsun 单位的 `semi`（`*PC_TO_RSUN`），`evolveBinary` 再 `semi_rsun = _semi*rscale`；1883e 起 `calcFinalSpin` 用 `|dr|` 算牛顿轨道角动量 `L_newt = η√(r/r_g)`，驱动固定传 `dr=(1,0,0)`[NB 长度]，1 NB 长度 = 1 Rsun 时 L 可忽略（纯自旋方向）、= 1 au/pc 时 L 主导（自旋沿 +z）。生产路径（`ar_interaction.hpp`）传的是物理 NB 分离矢量，无此问题。

**Prevention rule**: ① 独立驱动 `-b` 表：周期列按**输入时间单位**换算（天 → [IN]：Myr 除 3.6525e8，yr 再除 1e-6）；`-t`/`-d` 同为 [IN] 单位（1885e 前的驱动 `-t` 需给 t_end/tscale²，用旧驱动复现旧结果时注意）；② 1885e 起 kick 大小、残骸质量与自旋**方向**在三个单位制下逐位一致：`calcFinalSpin` 的光速改为 `SPEED_OF_LIGHT*PC_TO_RSUN*tscale/rscale`（与 `gravitational_constant` 同源；原 `c/vscale` 在驱动默认的 Rsun–Myr–km/s 非自洽单位制下把 L_newt 压低 4.5e7 倍，自旋方向偏差 55°/120°）；③ 1885e 已修：`tend=time`、`semi` 以 [IN] 单位传给 `evolveBinary`/`getTimeStepBinary`/`merge`（此前 rscale≠1 时事件记录 semi 放大 rscale 倍）、`dr` 大小取当前 semi（此前固定 1 NB 长度）；④ 驱动固定传 L=(0,0,1)、dr 沿 x，即 E=I——**任何坐标变换类 bug（正向/逆向矩阵、e1 方向、pos_red 翻转）在独立驱动里永远不可见**，验证框架修复必须用非正则系：直接对 header 做 harness（随机 L、dr，校验 calcAxisL∘calcInverterAxisL=I 与两种星序等价）或跑一个轨道面倾斜的 BBH 星团。

### 2026-12-30: GW kick 面内/面外约定被疑为 bug——先查论文定义式，自旋是伪矢量

**Mistake**: Reviewer 与 conductor 都怀疑 `calcKickVel` 把 superkick 项（V11·Δ⊥，`vpar`）沿 L̂ 放在轨道面外是错的（"superkick 是面内效应"），并按 75% 置信度报成开放物理检查。

**Root cause**: 轨道面反射把自旋（伪矢量）变号：等质量、自旋面内反平行的 superkick 位形映射到自旋反转的位形，kick 也随之反转，对称性并不限制 kick 在面内。Lousto & Zlochower 2013（arXiv:1211.7099）Eq. 2 明确定义 V_recoil = V_m ê₁ + V_⊥(cos ξ ê₁ + sin ξ ê₂) + V_∥ L̂，ê₁、ê₂ 在轨道面内，ξ=145° 是面内质量项与自旋项的夹角；Table 1 与 Eq. 9/24 给出 V_⊥ = Hη²Δ∥ 面内、V_∥ ∝ Δ⊥V11 沿 L̂。Gerosa & Kesden 2016 Eq. 44–47 同样写法（Zotero `6HXGTPQJ`）。precession 与 PeTar 逐行一致。另一个假警报：LZ13 记 q=m₁/m₂、Δ=m²(α₂−qα₁)/(1+q)，即 BH 1 = **较轻**者；precession 用 BH 1 = 较重、Δ=(χ₁−qχ₂)/(1+q)，换标签后 Δ 同号。

**Prevention rule**: ① 判定"文献拟合的实现约定是否有 bug"前，先读论文的定义式而不是凭物理直觉（本例 arXiv HTML `arxiv.org/html/<id>` 可直接抓，LaTeX 在 `alttext`）；② 代码处留机制注释引用定义式（`calcKickVel` 已加 LZ13 Eq. 2）；③ 比较 Δ/q/χ̃ 的符号与权重时先统一 BH 1 的定义（较重 vs 较轻）。

### 2026-12-30: BSE bpp 的 3D 自旋列只有 PeTar 写的 init 记录有效

**Mistake**: `getKickInfo` 首版用 `spin[1]==0 && spin[2]==0` 判 1D ospin，BSE 写的 pre-merger 记录给出 chi2=[2e8, −7e66, 0] 之类的垃圾，且不同单位制下垃圾值不同。

**Root cause**: `evolv2.f` 只写 `bpp(19)=ospin(1)`、`bpp(20)=ospin(2)`，第 21–24 列（3D 分量）从不赋值，而 `BinaryEvent::record` 数组从未初始化（垃圾值 1e-310～1e129，逐次运行都变）；lum 的垃圾另源：`StarParameter::initial()` 设 r=mc=rc=0 但漏设 `lum`（驱动 -s/-b/-m 表与 ParticleBase 短构造函数走此路径，首次 BSE 调用前 lum 是未初始化内存；petar.init 的 IC 文件是 12 列含 lum，读入无此问题；Fortran 各记录分支的 lum 都有写）。只有 C++ `recordEvent`（每次调用的 init 记录）写 `_p.ospin[0..2]`（BH 有 3D chi 时即 chi，否则 [BSE ospin, 0, 0]）。另外首个 dt=0 调用里 BSE 置 `coel`，C++ GW 块对该 type-10 记录无条件 `setType(…,14)`（只有在 mt==0 时才改质量），于是 `.type_change`/`.binary_merge` 多出一行 t=0、质量不变的 type-14。

**Prevention rule**: ① 1885e 起 `BinaryEvent` 构造时清零 record（Fortran 只填前 20 行，其余为 0=「无 3D 记录」，不再出垃圾值）、`StarParameter::initial` 补 `lum=0`；② 读 BSE 系记录的自旋：三分量全在 [−1,1] 才当 3D chi，否则只用 spin[0] 按 `compactOspinToChi`（0.21 r²/(30.12 m)）换算量级，方向视为未记录；③ 选并合事件要同时要求 type 14 与某一成分质量为 0（`getMergeFromTypeChange` 的质量判据天然排除 t=0 行）；④ 待裁决的 C++ 候选：BSE 分支像 SEVN 分支那样对致密天体回填记录的 3D 分量（真实方向），且仅在形成残骸（mt==0）时才标 type 14。
