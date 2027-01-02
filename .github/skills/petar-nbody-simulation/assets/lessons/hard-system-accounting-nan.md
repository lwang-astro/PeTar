# Lessons — Hard-System Accounting & NaN

> Incident records (AR groups, changeover, energy/momentum bookkeeping, tidal tensor, NaN poisoning, group and dump output). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-10-03: large_energy 归因先做事件级验证；簿记列有语义边界

**Mistake**: 对 Pal5-IMF 生产运行新出现的大量 `hard_large_energy` dump,交接计划文档诊断为"BSE 质量损失能量修正未接线"(dm 记账 active、消费者被注释),并给出改 dm 簿记的方向;事件级回放(gdb 断点 `evolveStar` + ADJUST_GROUP_DEBUG 组事件打印)三案例全部证伪:步内 12 次 evolveStar 全部 dm=0 或 ~1e-14,`.sse.*` 事件文件为空,每个案例步内都发生组 form/break,每次状态改写注入 O(1e-3)×相遇动能(16.4 / 1.12 / 0.138)。随后落地的"治标"修复(事件步 `calcEnergySlowDown(true)` 重基线、注入计入 `dE_change` 簿记列;三案例回放 dE 降至 ~1e-10、零触发)经用户审查撤回:`de_change_cum`/`de_sd_change_cum` 设计语义是**物理**能量变化(恒星演化质量损失、双星中断),把算法误差折入等于让簿记列失去诊断意义、并掩盖真实误差信号,告警压力本身是"过渡层注入真实误差"的正确信号。调查最终零代码改动关闭。

**Root cause**: 真凶是双曲近遇的组进出注入——40.5+40.5 M☉ BH 对在无束缚/临界束缚近遇的近心点瞬间 d<r_crit 成组、越界即释放(两例还有 form→break→re-form→break 抖动);`dE_mod`、`dE_change` 恒 ~0 因为过渡注入从未进簿记列——参考相对 dE 携带全部偏移并反复触发告警,在稠密星团 BH 近遇上以 ~40 dump/小时的量级显形;过渡注入正是此前回文工作已测得的层(判据对称≠过渡对称);形成点卡在半径边界的机制见 [Validation & Debugging Method] 2026-10-04「hard.debug 回放改 par 判据半径无效——判据状态内嵌在 dump 粒子里」。正确的根本方向是消除注入本身——SDAR 过渡层逐事件互逆 + 混合量纯态化;该调查已按其停止规则关闭(2026-10-03,零代码改动:审计的不对称性早被移除,剩余注入为混合切换固有截断;见 SDAR lessons 2026-10-03 条目,完整记录 git d474412)。早先一章的误判:判据性诊断只看了"dE 在首子步即达终值且恒定"的形态与 dm 簿记的存在,未做事件级归因;重基线修复则在诊断上有效(三案例 dE→1e-10)但语义错误。

**Prevention rule**: ① large_energy 归因必须先做事件级验证:`grep "Find new group\|Break group"` + gdb 断点 `evolveStar` 看 dm,再谈修正方向;② "dE 恒定于首子步"同时兼容参考偏移(组事件)与真实误差,不能单凭形态定罪;③ 数值方案中的簿记列各有语义边界(物理变化 vs 算法残差 vs 参考重置),任何"把 X 挪到 Y 列"的修复必须先核对 Y 的设计语义;④ 治标修复落地时必须在文档中标注其掩盖性质与撤回条件。

**Ruled out**:
- "BSE 质量损失能量修正未接线"(dm 记账 active、消费者被注释)— 事件级回放三案例全部证伪:步内 12 次 evolveStar 全部 dm=0 或 ~1e-14,`.sse.*` 事件文件为空。
- 修复 = 事件步重基线 + 注入计入 `dE_change`/`de_change_cum` 簿记列 — 经用户审查撤回:`de_change_cum`/`de_sd_change_cum` 设计语义是**物理**能量变化,把算法误差折入等于让簿记列失去诊断意义、并掩盖真实误差信号;正确的根本方向是消除注入本身。
- 再修过渡层不对称性以消除注入 — 已无可修:审计的不对称性早被移除,剩余注入为混合切换固有截断,调查按停止规则零代码改动关闭。

**Sources**: merged from the entries of 2026-10-02, 2026-10-03 (pre-split lines 954–961, 962–969; originals kept in git history before commit 6bd0ac7).

### 2026-10-04: t=0 全簇硬系统连锁先查 r_search 连通簇——不是 SDAR 组分析

**Mistake**: `doc/ic-hard-failures-plan.md` 初版把 N=1000 单簇硬系统归因于 "SDAR group analysis 经巨大 r_search 链式合并"(n_group=336→单组),方向误导:真正把全簇连成一个连通硬系统的是上游 r_search 连通簇收集(`cluster_list.hpp` 的 DFS);SDAR 的 r-search-group(物理钳制 a_hs≈0.0068 pc)没有参与——无初始双星 IC 以 n_group=0 失败即为反证。

**Root cause**: `-s 0.5`(dt_soft=0.5 Myr)≫ 该簇自动值(~2.4e-4 Myr),自动反推 r_out_base=3.26 pc(`src/petar.hpp:3807` Kepler 约束,nstep=16,m_avg=2.38 M☉)> 簇维里半径(G·M/3σ²≈2.27 pc);每粒子 r_search≥r_search_min=5.13 pc,再叠加 (m/m_avg)^{1/3} 质量放大(73.6 M☉ ×3.16→r_out=10.24 pc)与双星成员 |v|·dt 项(783 pc),连通判据覆盖全簇→999/1000 粒子一簇。outA/outB 日志中 r_in/r_out/r_search 与公式逐位吻合。双星成员 783 pc 的成因是时序空窗:每树步 `calcRsearchAndGetMassBackupAndsetGroupDataToCM`(`src/hard.hpp:4152`)对已标记组员(bid≠0)本用**质心速度**算 r_search 并复制给成员,但首树步建组发生在刷新**之后**,原始双星成员当时 bid==0 全按单粒子自身速度刷新;建组后同树步只 floor r_search 到 r_out(`syncMemberChangeoverScale`,commit 2fa15b7)不覆盖为 CM 值,783 pc 判据随即进入 SDAR 扰动者判据(hermite_integrator.h:1579 取成员 max)。`-b` 仅影响 IC 载入时一次性的 σ-based r_search(petar.hpp:3937)、σ 统计的成员配对(3684)和 tree 容量(3245),不进入运行期半径公式。

**Prevention rule**: 归因 "整簇进硬积分" 类故障,第一步读 `data.par`/`data.par.hard` 的解析半径(r、r-ratio、r-search-min、r-search-group)与日志的 "Mean inner/outer changeover radius / Average mass / Velocity dispersion",用 r_virial≈G·M/(3σ²) 对照 r_out;检查 -s 是否被显式放大到自动值之上。HARD_DEBUG 版的 "Maximum rsearch particle" 打印直接给出肇事粒子及其半径。

**【关闭 2026-10-26】复现工单 `doc/ic-hard-failures-plan.md` 归档删除**:Issue1 三问已闭环——本条=Q1/Q3 根因(手动放大 `-s` 致 r_out_base 超维里半径,叠加质量放大与双星 |v|·dt 项),2026-10-16 条=Q2(大 group 高扰动下 slowdown 结构性失效,接触双星靠 BSE interrupt 并合,t=0 的 10⁶ 步为 interrupt 前瞬态);Issue2 workaround(`--hermite-n-neighbor-max 2000`)已文档化并应用于 sevn 与 bse 两个 N1k-binaries sample;两项设计改进(默认自动缩放/r_search 封顶)经 2026-10-22 决策门评估不 pursuing——生产自动 `-s` 配置不触发,无已证需求。复现配方(seed 42 mcluster 命令)留在 git 历史(该文件最后版本)。**2026-10-26 追记**:Issue2 workaround 已随 1855e 移除——SDAR 481e 起 group 邻居地址表按需增长,该选项仅为兼容提示,sample 脚本中的 `--hermite-n-neighbor-max 2000` 已删除。

### 2026-10-04: hard_large_energy 洪泛根因是组 form/break 切换注入，非 SE 质量损失

**Mistake**: Pal5-IMF 生产网格(7 run,密集星团)以 ~40 dumps/hour 积累 `data.hard_large_energy_h4_*` 警告;t≈369/1199 Myr 恰处 AGB/WD 形成期,初判 "紧密 few-body 内 SE 质量损失削弱势场"——方向错误。曾实施的修复(组事件步后重置能量参考、把注入折入 `dE_change` 列)也被撤回。

**Root cause**: 事件级重放证伪 SE 假设:步内全部 `evolveStar` 调用 dm=0(BH)或 ~1e-14,`.sse.*` 事件文件为空。真根因:近抛物线 close flyby 过 peri 时短暂越过 r_crit 成组→出界破组(部分案例 form-break-reform 抖动),每次切换重写积分器状态(CM↔singles、slowdown/ds/vcm_record 重初始化)注入 O(1e-3) 的 interacting-pair 能量(实测 16.4/1.12/0.138)。判别指纹:**dE 在第一个子步打印即达终值且整步恒定**(步边界烘焙,非积分增长)而 Ekin/Epot 平滑演化,且 `dE_change`≈0(注入从未入 change 列)。进一步:切换位置是主导杠杆(回文往返误差:孤立相遇早切换好 400×,强扰动场 ~3× 中间最优;kappa 分支已校准在实测最优 kappa gate 1e-2),但生产被半径钳制——三个案例全部恰在半径边界成组,kappa_org 超门限 7–13 个量级,`r_group/r_in=0.00375` 压住了 kappa 分支的更早切换请求。"强扰动下成组有害"亦被证伪(6 个环境 6×..1e8× 扰动下分组全胜)。

**Prevention rule**:
1. 诊断 hard_large_energy:dE 首子步恒定 + dE_change≈0 → 先查组事件(每步 form/end 组计数),不是积分器发散也不是恒星演化;
2. **不要把算法性切换注入折入 `de_change_cum`**——该列保留给物理变化(星风/并合中断);折入会混淆物理与数值并掩盖真实误差,警告压力本身是正确信号(2026-10-03 撤回决策);
3. `*.hard.debug` 重放**不能**测试判据半径类参数:判据半径烧录在 dump 的逐粒子 changeover 态,par 文件修改无效(实测 0.1–10× 因子下 r_crit 逐位相同),须用生产重启段;
4. SDAR 侧切换层统一调查已关闭(2026-10-03 按其停止规则,零代码改动:审计的非对称性早被 2026-09 整合移除,分组路径反而比不分组好 32×,剩余注入为混合切换固有截断),结论在 SDAR lessons 2026-10-03 条目(完整实验记录:git d474412);PeTar 侧三项剩余行动均已处置,2026-10-26 计划归档删除(`doc/hard-large-energy-plan.md`):生产 switch-radius 测试段从未执行——问题已在运维层收口(2026-10-02 起清理管线 md5 验证+修剪,首清 ~11.8k dump、峰值 ~40/时,稳态每 pass 数十个,全部本地留档;事件重放判定良性 WARNING,见 Tidal_stream_Pal5_IMF_NOTES.md),且生产网格中途改 r-group 会混淆 IMF 对比科学目标,该优化决策 moot——若未来网格再遇 dump 压力,按当时构建重测;dm-tracking 缺口 2026-10-26 核实关闭(见[Hard-System Accounting & NaN] 2026-10-26「指控能量记账缺口前先枚举每本账的评估内容」);警告判据改用 dE_change 一项 2026-10-25 经用户决策废弃(de_change* 列是恒星演化物理账目,非数值误差度量)。

### 2026-10-06: 动量泄漏十轮误归因——守恒破坏先分跳变/漂移，再用全量探针定真凶

**Mistake**: run_N1k_200Myr(N=1000, W0=5, 583 Msun, Kroupa IMF, 自动 changeover: r_out=0.079/r_in=0.008 pc)在 t≈47-48 出现"77.6 Msun 巨双星(id 184+377, 13% 簇质量)携 ~40 颗近邻星逃逸、data.core 随之漂移到 (-110,18,-31) pc",若只看 data.core/data.esc 或逃逸速度量级(1.5-2.1 km/s,与该处 v_esc 同量级)会误判为物理弹射——实为动量泄漏造成的假逃逸。泄漏定位历经十轮误归因——组 form/break 表示切换、失配人工粒子联锁、slowdown/perturber churn、星 282 边界翻转、步内暂现组、calcCenterOfMass 重算——两轮修复打在未测量的猜测点上(retire 侧校正把 |P| 从 143 恶化到 216;联锁零改善回退)。直到用户坚持"TT perturbation 计算导致积分内动量不守恒"并引入决定性探针(Σm·acc_pert after removal+tensor:正常窗口 <1e-3,泄漏窗口 29–39 pc/Myr²)才结案;首轮 NETP-A 探针还误置于成员循环内(测到中途部分和,~0.027 假信号)。

**Root cause**: calcAccPert 对列表力做 CM 扣除(Σm·a 精确=0)之后加入潮汐张量;fit() 按构造 T1=0("assume input force already remove the c.m.")、T2 线性项 Σm·T2·x=0(CM 系精确抵消),但 T3 二次项 Σm·T3·x²≠0(x² 为偶函数,±x 成员不抵消)——张量给组成员留下非零质量加权平均力,无任何反作用通道(×77.65 M☉×dt=+4.7/树步=泄漏量,333,630 次 AR 子步持续作用;∫m×a_注入dt = +85.5 M☉·km/s ≈ 77.6 M☉ × 1.1 km/s)。近距暂现体(存储 Pout=2.7e6-4.7e7 反解出 0.24-7.8 M☉ 天体在 0.01-0.06 pc,以 group 型成员带合并质量进入 perturber 列表)主导张量拟合时 T3∝r⁻⁴ 爆炸(净力 11-30 pc/Myr²,实测 29-39 ✓);n_pert>0 与 n_pert==0 两个分支都有同一泄漏。10-06 的修复(张量 eval 挪入循环 1,让既有 CM 扣除自动覆盖张量均值)后来证明是治标:泄漏的均值实为 F13 污染张量的均值(~8000x the physical mean),producer 侧修复(acorr-phase guard)后成员均值扣除已于 2026-10-27 回退——机制以 `doc/tidal-tensor-design_notes.md` §2–3 为准(见 [Hard-System Accounting & NaN] 2026-10-27「TidalTensor::fit 假设输入已扣 c.m. 力——跨层前提被单测掩蔽」、[Hard-System Accounting & NaN] 2026-10-27「幅度接近≠正确——参考值误差未定性前勿比漂移幅度」)。前期章节误归因,是因为探针都停在表示层(实粒子 P、簇内能量、kappa/perturber churn——"kappa_org 尖峰/pert_out 振荡/NB churn 全是同一近距源的伴生症状"),从未直接测过作用在组成员上的 Σm·acc_pert。

**Prevention rule**: 判定逃逸/喷出事件是否物理,按序审计:① 相邻快照算全粒子总动量 P(t)(孤立系统严格守恒,比能量灵敏;快照坐标为单一惯性系,初始 P=0 可作基准;output 日志的 "C.M." 行是势中心 _mode=3 不是动量 CM,勿混用);② output 日志事件步的 E_total/Modify/|L|err_cum 跳变;③ 能量预算:逃逸组动能 vs 全部双星硬化增量(事后无残留硬化双星=数值注入);④ 反冲方向核对。大 AR 组(>10 成员)是红旗:致密核+大质量 IMF 下自动 changeover 的质量放大项会让巨双星捕获整核,须显式收紧 -s/-r 并复跑。⑤ 动量泄漏诊断必须分层:SDAR 簇内(calcEnergySlowDown 加 ptot_,已实现 getPtotTrue)→ soft 实粒子(petar.hpp drift() 入口,已实现 SoftP drift jump 打印)→ 快照全局;硬域守恒≠全局守恒,表示切换(质量置零成员+人工 CM)是盲区;⑥ 排查守恒破坏先分类"一次性跳变 vs 连续漂移"——表示切换类跳变(质量置零/恢复)必须用 P_full=real+arti 审计,只看 real 会满眼假泄漏;⑦ 探针测动量必须含 CM 项(簇/组坐标系动量恒≈0 是结构性盲区,两次踩坑);⑧ 聚合探针必须在完整循环后(首轮 NETP-A 探针误置于成员循环内,测到中途部分和,~0.027 假信号);⑨ 探针打印列表须在事件发生时刻(步内)而非 drift 末端——暂现组在末端已解散,末端快照看不见;⑩ 逐步 dump(id/mass/vel 全粒子+人工)到文件离线分析是最高性价比方案:方向对齐检验(dP vs m·Δv_cm)一步区分"组被单方加速"与"表示错位";⑪ NBLIST 探针已删,复现方法:在 matched 更新处打印 neighbor_address 的 id 列表(NBAdr::Group 取 ->cm.id,Single 取 ->id);⑫ 边界修复前先验证不变量是否已被现有代码满足(matched 锁定的 dv=1e-16 一测即知),别在未测量的猜点上动刀;⑬ 表示级联锁修复方向正确但需先证主通道:实施前先用最小探针(如 CMVIEW 分解 bink/gcm/ccm 三分量)确认泄漏载体;⑭ "机制 X 无关"的推断必须检查其是否在**上游**驱动观测变量(tt-off 改善与"kappa 恒 1"两事实并存的原因:TT 驱动列表churn而非直接施力);⑮ 归因反转解:从存储量(Pout/kappa)反推所需的 m/r 组合,与实测列表逐项对照,不一致即存在未识别通道(本轮由此定位暂现组通道);⑯ churn 事件计数要区分 run 实现(重启与原 run 的混沌实现不同,事件主体可能不同——87 三体是原 run 的,暂现对是重启的);⑰ 质量放大 changeover(r∝m^(1/3))使大质量组的邻域边界(~0.4 pc)覆盖大量场星,边界翻转是结构性隐患——perturber 列表与 kappa 判据都无滞回;⑱ 判据阈值(kappa_org≥1e-2)与 perturber 列表更新均无滞回,churn 环境下必然翻转——修复可考虑双阈值滞回或列表变化平滑,但须先定位积分段内的注入函数;⑲ checkGroupResolve 的注释历史("kappa>3.0 oscillation")说明 resolved/CM 表示切换早有振荡前科,值得在修复设计时回看;⑳ gdb 硬件 watchpoint 必须用裸地址(`watch *(double*)addr`),带 this-> 的表达式离开作用域会被自动删除造成"零触发"假阴性;-O1 -g 与 -O3 逐位一致可放心降级调试;㉑ SDAR 组 cm.vel 的写入者(calcCenterOfMass 重算/AR 内部漂移/initial)可用裸地址 watchpoint 逐个抓——模板头文件行断点(hermite_integrator.h:2694)在 -O1 下可能不绑定,改用函数名 rbreak 或在调用方(非模板)行设断;㉒ gdb 追 VLA 内部对象必须 -O0 构建;裸地址 watchpoint + 非模板调用行(hard.hpp:3491 lambda 行)布防;COMM::List 计数字段是 num_ 非 size_;栈上 VLA 每 drift 复用同地址,watch 会串簇/串噪声——用 backtrace 的参数(_n_group 等)区分;㉓ 跨优化级重跑会漂移泄漏步,先在同构建里重定位再布防;㉔ 命令行 CXXFLAGS=... 会整体覆盖 Makefile 的 += 累积(SIMD 标志丢失导致虚假编译错误),加宏应直接追加进 Makefile;㉕ Makefile 追加行不触发重编(SDAR 头文件不在依赖),改 Makefile 后必须 make -B;configure 备份要在 configure 之前拷贝(时序错误曾把 plain 当 bse.g 恢复);㉖ 重启复现时快照文件名编号连续自输入快照,审计时用日志时间对齐;㉗ 诊断探针改动保持未提交并在完成后恢复 configure(已恢复 bse.g);㉘ system_soft 侧任何成员识别必须走 ptcl_hard_,DataCopy 剥离 group_data 是结构性陷阱;㉙ python 字符串手术连吞三处结构性括号/宏(每次以不同编译错误显形),多 edits 必须从 git 原版一次性重放并逐锚点断言;㉚ 读分支代码必须读到块尾(EXTERNAL_HARD 嵌套截断了我的视野);㉛ 未触发路径的错误重构不会被验证场景暴露(n_pert==0 在本测试中不执行)——重构后要静态核对所有分支的施加次数恰好一次。

**Ruled out**:
- 物理弹射 — 相邻快照全粒子总动量 P: (9.2,-1.7,-2.3)→(-119,8.6,-54.4) Msun·pc/Myr(|ΔP|≈130 Msun·km/s,为事件前 46 Myr 累计漂移 9.6 的 14 倍);注入 +144 中双星硬化仅 ΔEb≈+31(Eb=G m1 m2/(2a):370.8→401.8);双星 CM 获得 |Δp|≈114 Msun·km/s 而入侵者星 87 仅 0.242 M☉(动量 ~0.25-0.67,需 ~471 km/s 才能平衡);簇剩余部分反冲方向与逃逸组同向
- "巨型 AR 组" — hard.debug 重放 dump 证实 t≈11 为 111-134 粒子 Hermite 簇 + 1 个 2→3 成员 AR 组(日志 "N_members" 直方图统计的是连通簇,来源 petar.hpp:2399-2413 clusterCount(connected_cluster_n_list))
- 组 form/break 表示切换动量失配(陈旧 cm_vel_org 平移 bink.vel ~2088 行、人工 CM 冲量双重/遗漏记账)— matched 侧 dv 恒为 ~1e-16;retire 侧校正把 |P| 从 143 恶化到 216;P_full=P_real+P_arti 在切换时刻守恒到 0.02(总质量 583.6→506);±53/+85.9 大跳变是表示切换假象,真实泄漏是连续的(每个树步 P_full 增 1.3-8.9,累计 +85.5 与快照 |P| 55→143.7 精确吻合);组 form/break 状态重写经 CM 含入审计 3174 事件 dP≤4e-14 动量中性
- 轻星 87(0.24 M☉)表示翻转 — 不可能贡献 85.9
- AR perturber 双重计数 — ar_interaction.hpp:505-510 明确扣除 CM 净分量做差分化
- 失配陈旧人工粒子(ARTI_MISMATCH_INTERLOCK 联锁)— 真实失配事件正确触发 2 次,但主泄漏窗口(47.625-47.72)组为稳定 n2、每步 matched 更新,联锁零触发,|P| 泄漏不变(55.2→143.7);已按"无改善不改码"回退
- kick 体/createGroup/张量 eval(T1 置零逐位不变)— 排除链收口全部排除;kickCM 与成员 kick 用同一 CM 加速度
- resolved-member 对力不对称 / 簇 CM 帧漂移 pcm.pos+=pcm.vel*_time_end 陈旧/新值不一致(hard.hpp:1984-2042)— checkGroupResolve() 恒 resolved(CM 模式被注释,注释自述 "_kappa>3.0 seems cause oscillation")
- slowdown 因子更新(syncTreeSlowDownAndDs/calcBinaryTreeSlowDown)— kappa(实际应用因子)恒 1;尖峰步注入簇 CM 速度 +0.018/步 只是伴生症状
- 星 282 列表翻转(0.111 M☉,距组 0.3-0.4 pc,以 tree-nstep-mklist=2 刷新周期进出列表;r_out=0.0804×(77.65/0.584)^(1/3)≈0.41 pc)— 仅症状,0.11 M☉@0.35 pc 占 pert_out ~1% 不可能造成 12-130× 振荡
- 星 87 三体 churn(t=47.627 永久离开列表,恰为泄漏窗口起点)— 重启实现泄漏窗口 n3 记录为零,那是原始 run 的实现
- "TT 无关"(以"kappa 恒 1"与"转换重写中性"推断)— --tt-switch 0 仍是最有效改善(绕过整条人工粒子路径);TT/人工粒子在上游驱动扰动列表 churn 而非直接施力
- calcCenterOfMass@hard.hpp:2042 drift 尾重算(簇 CM 速度 ccm 每大步跳 0.045 pc/Myr)— 只是测量结果;重算前后 CM 速度差 dcm_vel 的动能记账进 Modify 列(事件时 +115 的指纹)
- 公式 m·m/r³ 与 apo 基 pert_in 算术错误 — pert_in=1454/0.0135³=5.9e8 与实测 6.15e8 吻合

**Sources**: merged from the entries of 2026-10-06 (pre-split lines 1057–1135; originals kept in git history before commit 6bd0ac7).

### Entry M1-B

### 2026-10-07: 动量审计以快照 Σmv 为准——日志 C.M. 行非动量

**Mistake**: 验证动量修复时先用日志 `C.M.:` 行算 |P|(全系统质心速度×质量),得 39–136 振荡、误判"修复可能失效";三轮对照(未修复 re47/中间版 re47k/新 fix47)该指标不分彼此,才起疑指标本身。另 fix47 在 t≈167 遇 `driveForOneClusterOMP` 的 `!isnan(pi.vel.x)` 断言 abort——从 fix47.167 快照重启即绕过,未固定根因,属 hard 积分鲁棒性独立问题,待查。

**Root cause**: status.hpp 的 `C.M.:` 行速度与快照 Σmv/M 不一致(fix47.50: 快照 59.5 vs 日志行 113.3),语义非全系统动量。快照直算 |Σmv| 后结论干净:原始 55→132→165→238(单调泄漏),修复版 47–66 有界振荡 153 Myr 无增长;巨双星(id184+377,77.65 M☉)原始 t=200 飞至 243 pc(假逃逸),修复版留在 22 pc 束缚;能量 t=50 处 29.9→5.3。

**Prevention rule**: ① 动量守恒审计一律直接对快照算 |Σ m·v|(`petar.Particle.fromfile(f, offset=petar.HEADER_OFFSET)`,不含 BSE 列时默认参数即可),不信日志 C.M. 行;② 多版本对照若"不分彼此",先怀疑度量再怀疑物理;③ 快照重启不逐位复现崩溃(内态重建),NaN/断言类问题复现要靠 dump 回放(hard.debug)或同进程续跑 [归因修正见 [Validation & Debugging Method] 2026-10-07「solver 跨运行位级不可复现是地址依赖（ASLR）——验证 run 须 `setarch -R`」];④ 长程验证中出现的一次性 NaN 断言要单独立案,不得因"重启绕过"而静默关闭。

**Ruled out**:
- 日志 `C.M.:` 行 = 全系统动量 — fix47.50: 快照 59.5 vs 日志行 113.3,语义不符
- "修复可能失效" — 快照直算:修复版 47–66 有界振荡 153 Myr 无增长
- "重启重建内态不可复现"(t≈167 NaN 的复现归因)— 由 [Validation & Debugging Method] 2026-10-07「solver 跨运行位级不可复现是地址依赖（ASLR）——验证 run 须 `setarch -R`」 修正为 ASLR 地址依赖

**Sources**: merged from the entry of 2026-10-07 (pre-split lines 1169–1175; originals kept in git history before commit 6bd0ac7).

### 2026-10-08: NaN 诊断先相位扫描且须覆盖人工粒子——毒源是轨道采样 pos NaN

**Mistake**: NaN 一度按"稀有随机事件"处理;env-padding 采样显示 t=0 起跑 8 实现中 5 个死在同一 t=79(去重 5/6)——几乎每实现必遇。随后五轮归因先后被证伪——摄动源与组重合(r→0 除零)、摄动力溢出、AR 时间变换积分器内部发散/form-break-重构震荡、簇 Hermite 单粒子 predictor-corrector 失稳、速度更新通道(jerk/块步长/changeover 修正)——多轮"零命中"还是陈旧二进制造成的假象(强制吸收补丁多次构建因 Makefile 家族切换与头文件不被 make 跟踪而静默未编入,直到 strings|grep BLAME=0 才暴露),NaN 机制叙述全部基于陈旧二进制的"安静"证据。直到按用户提示做相位扫描(硬积分入口/出口)发现两端口真实粒子都干净,把检查移到喂树的 soft 系统人工粒子,才在出口抓到 arti j=8/12(TT 采样,块布局 4TT+1orb+1CM)pos=(-nan,-nan,-nan) 而 vel 有限;此前一切"安静"的解释:毒在人工粒子几何(位置),不在力。

**Root cause**: NaN 生成点是 `orbit_manager.createSampleParticles`(由 `updateArtificialParticles` 调用):组根为双曲线(semi<0,ecc>1)时 `orbitToParticle/calcMeanAnomaly` 无椭圆采样解→采样粒子 pos NaN→写回 soft→树矩 NaN→全体单粒子 acc NaN→全局 vel NaN→漂移步断言 abort。入口确认:1901 孤立路径有 `semi>0` 守卫,2089(driftClusterAndArtificialCMAndWriteBack)缺失——故障全部经此进入;动力学诱因是 0.132 M☉ 星(id 848)从 77.65 M☉ 紧双星(184+377,a~0.005 pc)内部穿过(距成员 7.6e-4–2.7e-3 pc,Pert_In=1.85e9),摄动力量级大但始终有限(changeover 加权在),848(双曲线)远离时根对判散→整组解散。最终修复(用户设计,已验证):hard.hpp 写回循环中 `if (bink.semi <= 0.0) continue;`(声明前移修复编译序)——跳过刷新+成员质量备份,且 `group_arti_update_list` 保持 false → 计入 `sdar_n_groups_arti_change` → 人工粒子集标记变更、下次调整真实重建(非保留陈旧);artificial_particles.hpp `updateArtificialParticles` 内加 `ASSERT(_bin.semi>0)` 固化调用契约。验证:NaN 窗口电池 6/6(修复前 6/6 必死)、T5 回归 9/9、ASSERT 零触发、全程跑穿 t=10–15 暴力相(0.59 单事件 dE 与对照变体逐位同)。前期章节误归因,是因为所有探针都盯着力通道(摄动力/张量值/Hermite acc/AR dt)与真实粒子,从未检查喂树的人工粒子的位置。

**Prevention rule**: ① NaN/全局毒化的诊断顺序:漂移步检测点打印全表状态 → 定位首个 NaN 粒子 → 取最近 dump 回放(hard.debug)看 form/break 序列与 Pert_In/Out;② 相位扫描法(每个相位边界全表查非有限)应从第一次就用,且**必须覆盖人工粒子**(soft 系统全量,不只 ptcl_hard_)——"谁喂树谁可能是毒源";③ 力值诊断的阴性结果只排除力通道,几何(pos)通道需要独立检查;④ 双阈值诊断(几何距离层 + 物理量溢出层)可一次实验同时证实/证伪两类假设——本例距离层命中+溢出层零命中直接把责任从"力计算"移到"积分器";⑤ Pert_In>1e6 即"重合/近零距摄动"红旗,值得在 perturber 收集处加距离下限断言;⑥ 采样协议(setarch -R + env padding)把"不可复现 NaN"变成可复现枚举,是此类问题的标准工具 [协议定义见 [Validation & Debugging Method] 2026-10-07「solver 跨运行位级不可复现是地址依赖（ASLR）——验证 run 须 `setarch -R`」];⑦ 复用本轮基建:strings 验证 + setarch -R + env padding 电池是标准 NaN 狩猎流水线;⑧ 任何"诊断零命中"结论前必须 `strings <binary> | grep <DIAG标记>` 验证诊断确实在二进制里,再跑实验;⑨ make 家族切换(configure/restore)后立即核对目标存在(`make -n`),头文件改动一律 -B;⑩ 强制吸收类改动必须同步 ap_manager 记账(createArtificialParticles 的成员注册路径),否则触发 hard.hpp 成员计数断言;⑪ gdb 批处理调试需 `unset environment LINES/COLUMNS`(gdb 向 inferior 泄漏自身终端变量→改变实现),且输出前缀字符串长度也参与地址布局抽样;⑫ SDAR break-guard(成员选择性保组)实验未命中本 bug 已回退,但其方向(内层退化保护)与本根因同族,重做时可复用;⑬ open(双曲)系统的椭圆类采样/开普勒类计算一律先判据;人工粒子生命周期变更必须走正式删除/重建通道,不能"跳过更新但保留状态";⑭ 调用契约用入口 ASSERT 固化,调用点守卫保持与既有范式一致(1901/2089 对称);⑮ 重负载多实现验证避免 9p 盘(localdata=E:\):dump 洪泛阶段 37 s/Myr(15× 慢,wchan=p9_client_rpc),改用 ext4 目录;⑯ 单事件 dE/Etot~0.6 的暴力相是修复后大质量核心固有活动,评估方案优劣要看事件特征跨方案一致性而非绝对值。

**Ruled out**:
- 稀有随机事件 — t=0 起跑 8 实现中 5 个死在同一 t=79(去重 5/6);同窗 6/6
- 摄动源与组近零距重合(r→0 除零,2026-09-20"停放粒子重合→0/0"家族 [Stellar-Evolution Interfaces] 2026-09-20「DSM 并合后零质量粒子与残骸重合——eps=0 下 0/0=NaN」)— calcAccPert 加 r²<1e-12 诊断,6 个全 NaN 实现零命中
- 摄动力溢出 — 双阈值诊断 r<0.01 距离层命中 + |acc_pert|>1e60 层零命中;acc 有限
- AR 时间变换积分器内部发散(form-break-重构震荡吸收失败;0.0007 Myr 内 form→break→3 体重构,窗口内 41 次 large-energy)— strings 验证后:AR 子步无 dt 奇点、无近距对(r<1e-4)
- 方案(a) hard.hpp 检测层强制吸收(摄动者进入组半径内即吸收为组成员)— 持久组旁路检测;吸收生效时触发 ap_manager 成员计数一致性断言;用户纠正为错的方向
- SDAR 侧成员选择性保组(anyInnerNodeGroupedIter + break 调用点)— 6 实现电池仍 6/6 NaN,form/break 震荡假设被否定(或非唯一通道),已回退
- 簇 Hermite 单粒子 predictor-corrector 在极端力梯度下失稳 / 力通道 — 单粒子 |acc|<1e6、无 r<1e-2 近对、AR 子步有限、TT/张量有界、κ 有钳制,全部干净;真实成员/AR 成员检查干净
- 速度更新通道(Hermite 校正器 jerk 项、Aarseth 块时间步、changeover 力修正 Force_corr——历史上 ULP bug 同域 [Validation & Debugging Method] 2026-10-06「T4 m1 既有 abort——r_search 断言的 1-ULP 舍入」、AR↔Hermite 写回)— 相位扫描:两端口真实粒子都干净,而 kickOne:soft acc 已非有限(1936 处扩散,首发即 BLAME 罪犯 id=1)→ 毒在人工粒子位置,不在速度更新
- 内层轨道根数退化(ecc→1/近心距→0)使 Kepler 放置产生 NaN(中间假设)— 结案修正为组根双曲根数无椭圆采样解:TT 生成输入正常(TTGEN 零)、人工粒子入口干净(ENTRY 零)、出口 NaN(EXIT 命中 m=25.93=77.65/3 轨道采样)、"after create" 命中(TTUPD,semi=-0.046)
- 中间方案 guard-wrap(仅跳过刷新但保留人工粒子为"当前")— t≈15 因 n63 巨簇能量灾难死亡;open 组的陈旧人工表示不能复用,必须真实删除
- gdb 批处理捕获路线 — 实现彩票(+gdb LINES/COLUMNS 环境泄漏、输出前缀长度参与布局抽样 [Validation & Debugging Method] 2026-10-07「solver 跨运行位级不可复现是地址依赖（ASLR）——验证 run 须 `setarch -R`」)效率过低,放弃

**Sources**: merged from the entries of 2026-10-07 and 2026-10-08 (pre-split lines 1185–1231; originals kept in git history before commit 6bd0ac7).

### 2026-10-09: 判据谓词对 NaN/未评估场须双侧一致处理；跨家族 A/B 先核对二进制 md5

**Mistake**: Pal5 N210k 的 group 记录爆炸（3.4TB，1e-9 Myr 翻转）本地从 data.1152 复现后，首轮 A/B 结论（"legacy 同样爆炸"）作废：`make install` 只重建 configure 的家族（mpi.omp.avx512.bse），**galpy 家族二进制自 10-05 起从未被重建**——三个"A/B"二进制 md5 相同；且 `install_petar_major_versions.sh` 在 VERSION 匹配时静默跳过（第二次踩坑，内容变化不 bump VERSION 则版本串不变必跳过）。10-01 的教训重演：跨家族 A/B 前必须 stat 目标二进制 mtime/md5。

**Root cause**: 灾难性翻转 = 统一判据（10-01 提交）break 侧 kappa 估计的 NaN 角点：新成组 CM 力场未评估（acc0=pot=0）时 `calcPertFromForcePot` 得 0/0=NaN，`NaN>=1e-2` 恒假→break；formation 侧同零场走 pert_out==0 退化分支得 kappa=1→form——两侧对"力场未算"处理不对称，apo≈r_crit 的紧 BH-BH 对每微步永久翻转（sd 被 applyStableCheckAndSlowDown 因 apo>=r_break_crit 强制 1，微步 1e-9）。背景级（每半轨道一次，~1e4 条/对/Myr）两种判据共有，属边界徘徊结构性现象。

**Prevention rule**: 判据谓词的每个分支对"输入不可用"（未评估场、NaN）必须双侧一致处理——用 NaN 安全比较（`!(k<x)` 使 NaN 判过）或显式守卫，禁止裸 `>=` 阈值比较出现在以运行期场为输入的谓词里；apo>=r_break_crit 强制 sd=1 的路径使这类对无慢化微步积分，放大一切翻转问题，值得复查。验证：dump 回放 15142→3 事件，solver 级 2.8GB/4min→6.7MB/7min（~400x）。

### 2026-10-09: group 文件撑爆=边界振荡×重启循环；去重按 pair+时间窗折叠

**Mistake**: 初始假设"重启重复追加同字节/同时间段数据"是错的方向——采样证明无字节级重复、无大时间回跳;真相是重新生成的事件(每次重启从快照重新积分,事件内容不同但同窗口)。且 level-1"连续同对 run 折叠"对轮转式振荡(多对粒子轮流 form/end,每对都是 2 记录短 run)完全无效,首次作业因此输出海量中间结果到 /dev/shm 触发 cgroup OOM(64 worker 全灭)。应急 episode 管线还有 pair 读取 bug:`S_QQ.unpack_from(buf, o+408)` 一次读 16 字节当 (id1,id2)——第二个 8 字节实为 mass_bk 字段,id1/id2 顺序会交替的双星(p1/p2 翻转是常态)被拆进两个错误 key 流,每流各发首尾=4 条而非 2 条;同一报告 bug 在泛用化首版 stitch_pass 里又复发一次。泛用化测试另暴露:相位扫描只试 8 字节倍数(真实碎片任意长度)、尾部主网格外字节无人扫描(bounds[-1]=main_end)、单记录 episode 双发、stitch 单遍非幂等(时间倒置 episode 排序后重新链)。

**Root cause**: ① 高偏心(e~0.7-0.999)紧 BH-BH 双星在群判据边界上以 ~1e-9 Myr 微步振荡,每步输出 form/end 记录对,sd=1 显示 slowdown 未生效(振荡机制后由 [Hard-System Accounting & NaN] 2026-10-09「判据谓词对 NaN/未评估场须双侧一致处理；跨家族 A/B 先核对二进制 md5」 定案:统一判据 break 侧 kappa 估计的 NaN 角点);② 振荡使积分停滞→作业墙钟超时被杀→从快照重启→同一双星继续→循环放大(70 次 crashed.*);③ 最后一次崩溃留下 448 字节半条记录,后续追加整体错相 448 字节(网格校验全挂,形似"垃圾区"实为有效数据);④ 配额(3.5TB)打满后事务性提交静默失败,tmp 无限累积。手写二进制字段偏移时 "<qq" 连读是隐形陷阱——id1 与 id2 相隔一个粒子步长(240B),连读读到的是下一个标量字段;n3 的 bin0.p2 还是质心粒子(负 ID=内层最小 ID 取负),校验必须按绝对值。非幂等的本质:输入含时间回退(重启岛)时 episode 的 (first,last) 可时间倒置,排序后相邻 episode 又落在 gap 内,需迭代到不动点(每遍记录数严格递减,必收敛)。去重正解:worker 内直接做 episode 折叠(归一化 pair,时间间隔 ≤0.1 Myr 视为同一事件,只留首条 form 与末条状态),join 后再全流式缝合跨 stripe 边界;严格校验(质量/ID/SSE 类型范围)过滤错位假阳性(宽松头部校验在高度重复数据里必然漏网)。落地:`tools/group_dedup.py` → 安装为 `petar.group.dedup`,正式数据 27540→22948 条(修正欠坍缩),petar.GroupInfo.fromfile 官方读取器验证通过。

**Prevention rule**: ① 二进制 group 文件诊断基线:本配置(bse+galpy+spin_3d)记录 688 字节,type(i4)@0/n(i4)@4/time(f8)@8/id1@408/id2@648,先暴力搜 R 再谈其他;② "重复数据"要先区分**字节重复**(重启重放)与**事件重生成**(重新积分),后者只能按 pair+时间窗折叠,不能按哈希去重;③ 长运行监控 data.group.n* 体积(>100 GB 报警);④ 崩溃残留 tmp 重启前清掉,配额打满会让提交静默失败加重事故;⑤ 崩溃后文件末尾出现"解码全垃圾"区域时,先试 +Δ 相位重读(Δ=崩溃碎片长度)再下结论;⑥ 计算节点多进程读超大文件:posix_fadvise(DONTNEED) 逐 chunk 丢页缓存,且中间产物体积必须与最终产物同量级(episode 折叠进 worker 而非后置),否则 tmpfs/cgroup OOM;⑦ 任何手写二进制字段提取,id 偏移一律分别单读,禁止跨字段连读;粒子 ID 校验允许负值(质心惯例)且非零;⑧ 布局来源优先用官方 dtype(collectDtype.itemsize/fields),经验检测只作回退,且回退必须只统计头部有效的网格记录(错位区垃圾会污染签名);⑨ 去重类算法交付前必须做**幂等性测试**(输出再跑一遍 sha 相同),非幂等说明存在排序/链式效应,迭代至不动点是通用解法;⑩ 合成测试数据要覆盖:任意长度碎片(非 8 倍数)、多错位区、主网格外尾部、id 交替、负 ID——本次 4 个 bug 全部由合成测试暴露。

**Ruled out**:
- 字节重复/重启重放 — 采样证明无字节级重复、无大时间回跳;是重新生成的事件
- level-1 连续同对 run 折叠 — 对轮转式振荡(每对都是 2 记录短 run)完全无效,海量中间结果撑爆 /dev/shm(cgroup OOM,64 worker 全灭)
- 崩溃后"解码全垃圾"区=垃圾数据 — 实为错相 448 字节(最后一次崩溃的半条记录)的有效数据,后续追加整体错相
- 哈希去重 — 事件重生成只能按 pair+时间窗折叠
- 宽松头部校验 — 在高度重复数据里必然漏网,须严格校验(质量/ID/SSE 类型范围)

**Sources**: merged from the entries of 2026-10-09 and 2026-10-10 (pre-split lines 1233–1249; originals kept in git history before commit 6bd0ac7).

### Entry M3-B

### 2026-10-09: 成员 changeover 终身保持自身质量——形成时同步为 CM 值零收益

**Mistake**: n100 的百 dump 洪泛归因两轮错误:先"AR 积分发散"(dE 形成后冻结排除),再"SD 替换注入"(gdb 对账真/SD 四能量逐位相等推翻)。真因是纯监视器假阳性(动力学无恙),但随后的记账修复两轮实现各踩一坑(即时记账过记 1.16;索引版首跑 NaN 误诊为 adjustGroups 重排数组),落地后 dump 366→5——方向本身治标;用户追问"同步设计本身是否必要、pcm 微扰失配有无实证"后,逐力路径审计发现前提不成立,记账修复整体废弃。回退 8df337b 又漏改 f14606f 同带的 `_check_changeover_invariant`,烟测 5 用例假失败(dsm/bse/bse-galpy/bse-agama/binaries-invariant)。

**Root cause**: 近抛物线双曲对 {m4.6, m46} 形成时,`collectGroupMemberAdrAndSetMemberParametersIter` 把成员 changeover 替换为组 CM 的(质量换算 m^(1/3):轻成员 r_in/r_out ×2.22 跃变,gdb 实测 0.0160/0.160→0.0356/0.356);`HermiteInteraction::calcEnergy` 的每对势能权重 = `calcPotWTwo(chi_i, chi_j, r)` — 物理位置不变、权重全变 → 簇 Epot 跳 +9.34、Ekin +0.31,监视器对冻结的旧参考报 dE=9.65 并永久带偏;力侧有配套修正(correctForceChangeOverUpdate),能量参考侧无重锚定——缺口即此。而全部力路径(AR calcAccPert、Hermite PairSingleSingle/PairSingleGroupMember、PairSingleGroupCM 逐成员、PairGroupCMSingle)用的都是成员自身 changeover,CM 模式权重取 max(CM.rout, 成员.rout)=CM 的更大值——把成员 changeover 同步为 CM 值对力精度零收益,只制造形成/打断瞬间的权重跳变(监视器假阳性源头)与配套补丁链(打断重缩放×2、r_search 拷贝、记账);petar.hpp 的 CM 模式 r_search 设置处本就把 CM.rout 撑到成员最大值(上游固有),断言 pcm.r_search>=成员.r_out 恒成立,最简设计与之自洽。最终设计:① 删除形成时赋值;② 删除两处 ex-member 重缩放(driveForOneClusterOMP 写回、findGroups 重置循环);③ syncMemberChangeoverScale 只拷 r_search 且加 max 下限 `std::max(pcm.r_search, 成员.r_out)`;④ 写回路径 Ptcl::calcRSearch 天然含 +r_out 项、setRNeighbor/轨道粒子处各有下限,不变量全覆盖;⑤ SDAR 侧 addDEChangeModifySingle 公共接口一并移除。副作用:i_cluster_changeover_update_/changeover_update_flag 机构成为死代码(标志永不置真)——留作防御,因发送列表侧 MPI 轨道粒子修正仍活跃。验证:6 实现电池 6/6 干净 dump=0(优于记账版 5);T5 9/9;n100 dump 回放 dE=-1e-9 无事件。配套检查的契约随之改述为"钉死于初始化,运行中不重标",基线按 id 锚定首快照(IC)质量 `own(m_ic)`(实例:id7 r_in=0.0829=own(10M☉),当前 19.9M☉ 并合残骸,own(19.9)=0.1044);上游 master 对并合残骸同样不刷新(changeover setR 仅存在于初始化/重启/组 CM 路径)。

**Prevention rule**: ① 任何"表示切换改 changeover/质量"的事件,力与能量两侧必须对称处理:力侧修正已有,**能量参考需同步重锚定或把权重差记账进 Modify 列**(与质量变化 de_change_modify 同范式);② 能量误差归因三问:形成/打断瞬间?(查表示切换记账)· 冻结不涨?(查参考偏置)· 量纲可能?(ΔE vs Δr·∇Φ);③ gdb 断点命令里调方法会返回垃圾值(getRin() 等),读私有字段(r_in_)可靠;VLA(ptmp)与 vec 索引同样不可靠,用 .x/.y/.z 或绕开;④ dump 洪泛≠积分病:先指纹去重统计(88% 不同指纹=成员 churn),再抽单 dump 回放对账,一步分辨真误差/假阳性;⑤ 表示切换类记账必须在**消费点的状态**下求值(与监视器同帧),切换时刻求值会引入过渡带位置漂移误差;⑥ 除零防护(r>0)是重合位置对的硬性要求;SDAR 步中 adjust 不重排/不删除 particles 数组(实测),数组索引跨迭代安全——但下结论前先做双因子分离实验,双改动同时上会混淆归因(本轮 ID+r防护 即教训);⑦ 消费型账目配对设计:记录点最小快照+消费点完整求值,中间状态变化由 ID 解析吸收;⑧ 修复后残差事件要做性质抽检(确认是真实误差而非新假阳性);⑨ 加补偿层前先审计补偿对象的**全部消费路径**——若力路径根本不用被同步的量,同步本身就是噪声源;⑩ "配套修改链"(2fa15b7+f14606f)回退时必须整链回退,靠 git log 找齐依赖 commit;⑪ 最小设计优于记账修补:消除跳变源 vs 为跳变记账,前者使 dump 从 5→0 且删代码;⑫ 回退上游固有行为(形成时赋值是 master 既有代码)前,先 `git show <commit>^` 确认归属,避免误删上游机制;⑬ 回退某 commit 的"整链"必须包含其测试/检查——先 `git show <commit> --stat` 列出全部文件再逐项归类代码/测试/文档;⑭ 检查失败先读 examples 定性质(质量漂移 vs CM 泄漏:携带值<期望=增重史,>期望=减重史或 CM 大值),再决定改检查还是改代码;⑮ 长任务监控用独立终端 + 作业 setsid 脱离,避免终端清理连带杀运行(本次 N1k 重跑 t=55.85 被杀的教训,复跑浪费 15 分钟)。

**Ruled out**:
- AR 积分发散 — dE 形成后冻结,排除
- SD 替换注入 — gdb 对账 真/SD 四能量逐位相等,推翻
- 真实积分误差 — 量纲论证:窗口内位移 1.2e-4 pc,产生 9.34 Epot 需 46 M☉ 星在 0.001 pc 内(实际 0.026,差 4 个量级)
- 即时记账(切换时刻求值)— 过记 1.16;双求值实验证明精确表示差 9.6526 需在监视器同状态(singles 预测位/成员写回位)下求值
- adjustGroups 重排数组导致陈旧索引 NaN — 实测 4737 条记账,索引移动 0、离开 0(SDAR 步中不重排 particles 数组);真因是重合位置对 r=0 除零,ID 寻址冗余已回退索引版
- 成员 changeover 同步为 CM 值提升力精度 / pcm 微扰失配 — 全部力路径用成员自身 changeover,零收益;petar.hpp CM 模式 r_search 设置处本就把 CM.rout 撑到成员最大值,断言 pcm.r_search>=成员.r_out 恒成立
- 记账修复(延迟入账至 Modify 列,dump 366→5)— 治标,整体废弃;最简设计 dump=0
- 烟测 5 用例失败=代码回归 — 检查断言"孤立粒子 r_in == 当前质量的 own-mass 值"是 f14606f ex-member 重缩放才成立的契约;最简设计 changeover 在初始化钉死、运行中不再刷新;std/merger/galpy 无质量演化故通过

**Sources**: merged from the entries of 2026-10-09 and 2026-10-10 (pre-split lines 1251–1275 and 1285–1293; originals kept in git history before commit 6bd0ac7).

### Kept separate

- **L1277** (2026-10-09, `data.group.n2 爆炸复现归因`) — different root cause (unified-criterion break-side NaN corner + galpy-family stale binary); it is the root-cause follow-up of M3-A's oscillation and is referenced from M3-A via `[Hard-System Accounting & NaN] 2026-10-09「判据谓词对 NaN/未评估场须双侧一致处理；跨家族 A/B 先核对二进制 md5」`. Proposed title (40 chars): `判据谓词对 NaN/未评估场须双侧一致处理;跨家族 A/B 先核对二进制 md5`

### 2026-10-12: dt 塌缩 abort 的输入 acc 全为零——零力粒子飞行时间界

**Mistake**: 接手调查时先入为主按"力爆炸/数值发散"排查:给 dt 计算入口加"加速度指数位>0x430"断点屡次未命中后,一度转而怀疑未初始化内存(确实另发现 NaN 流动并修了,但对崩溃无效);两轮无效后才回头核对 abort 值本身——dt=2.22e-16 恰为 dt_min/2、一个减半,说明 dt_limit=dt_min 而 dt_ref<dt_min,与输入无关。

**Root cause**: ① 零力(邻居空)粒子在 calcDt* 走 HERMITE_MONOPOLE_DT_LIMIT 分支返回 eta·|pos|/|vel|(2026-09-13 IMBH slingshot 引入的飞行时间界);孤立 cluster 在自身质心系积分,组 c.m. 的 pos/vel 都是质心化舍入残差,比值任意——可小于 dt_min → 减半一次越界 abort。这解释全部"玄学":优化级别翻转、插桩消失、eta-init 使崩溃时刻移动(全都只改变 ulp 级舍入)。② SDAR initialIntegration 的宽双星保护 `while(dt_limit>t_peri) dt_limit*=0.5` 无下限:近抛物线瞬时开普勒估计下边界平近点角≈0 → t_peri≈1e-16,把 info.dt_limit 从 dt_max 压到网格底,与①叠加保证越界。③ gdb 符号断点默认落在 entry+0x20(prologue 后),参数寄存器已被改写——条件断点读 args 必须用 `break *(base+nm地址)` 的精确入口;PIE 下还要先确认基址。

**Fix(2026-10-13 终版,经 review 再改架构)**: 几何修复版(calcDtMonopole 改 eta·(r−r_dt_limit)⁺/|v|)虽正确但方向仍错——SDAR 是通用库,步长估计器不该读应用的 changeover 成员;边界约束本质是"外部步长约束",归属 dt_limit,归应用所有。终版:① SDAR block_time_step.h 整体还原到 ad5642d^ 形态(删 calcDtMonopole 与 HERMITE_MONOPOLE_DT_LIMIT 分支,签名还原,简并分支恢复返回 NUMERIC_FLOAT_MAX);② SDAR 新增通用 per-slot 目标半径 r_dt_limit_(索引同 time_next_:单粒子 k、组 c.m. k+offset;initialSystemSingle/addGroups 置 -1;setter setRDtLimitOne),四个 dt 调用点由 calcDtLimitCrossing 用粒子**当前**质心系状态现算 eta_4th·(r−r_dt_limit)⁺/|v| 并与 dt_limit 取 min——段内位置速度持续变化,段初设置的静态 cap 会陈旧(无力粒子逼近区域时真 cap 收紧而静态值不变,可能放任一步跨过坡道),故约束的"缓变几何量"(r_dt_limit)每段设一次、"步长界"每次 dt 评估现算;③ PeTar Makefile 删宏;PeTar hard.hpp initial() 每段以 eta_4th·(r−r_in)⁺/|v| 填充各 slot(质心系,r 对各自 changeover r_in)——slingshot 保护移到 PeTar 端,帧中心组 c.m.(r<r_in)天然无 cap=崩溃构型按构造解决;④ t_peri 减半循环 dt_min 兜底保留(独立 bug)。验证:复现器与 eta-init 变体跑净 t=3.2、dE/E~3e-12 且与几何版逐位一致;SDAR sample 默认构建/运行无影响。

**Prevention rule**: ① "time step too small" 类 abort 先核对打印值与 dt_min 的幂关系(dt=dt_min/2ⁿ ⇒ dt_limit 本身已触底或 dt_ref 恰在网格下),再决定查力还是查界;② 通用库的步长估计器不得读取应用特有字段(changeover 等):应用级几何/物理约束一律以 dt_limit 形式注入——需要逐粒子约束时就给积分器加 per-slot 限步数组(与既有组级 info.dt_limit 对称),而非把应用概念下沉进库;③ 零力/零邻居粒子的任何 r/v 类时间尺度界,几何量必须指向"不可跨越的目标区域边界"而非坐标原点——质心系里帧中心粒子的 r、v 是舍入残差,指向原点的界会产出任意小伪影;③ 无下限的 while 减半循环一律加 dt_min 类网格底;④ gdb 条件断点读函数参数:用 `break *(PIE基址+nm符号地址)` 精确入口,`break 符号名` 会跳过 prologue 导致读错寄存器(本次浪费三轮排查)。

### 2026-10-26: 指控能量记账缺口前先枚举每本账的评估内容

**Mistake**: plan 条目"dm-tracking 缺口"连续两轮过度指控而未验证账本内容:第一轮称"硬域册只拿到动能项"(漏查 SDAR `modifySingleParticles()` 的势能入账 `de_pot = force_[k].pot*dm`,hermite_integrator.h ~2969,含多粒子同时修改的 pairwise 过修正);第二轮改口"外势 dm×pot_soft 漏进 per-system de_sd"(漏查 per-system 能量根本不含 singles 的外场项)。两轮均被用户以行号纠正。

**Root cause**: 只枚举了"谁在入账"(消费者),没枚举"每本账评估值里有什么"(账本内容)。"缺口"论证需两个条件同时成立:ΔE 出现在该账本的评估值里、且未被该账本的参考/变化列入账。实测:per-system 硬域能量(`HermiteInteraction::calcEnergy`,hermite_interaction.hpp:555)只含 changeover 加权簇内 epot + ekin + AR 组的潮汐 epert(`calcEnergyPertOneGroup`,singles 无外场项)——故 singles 风质量损失的外势部分在 per-system 无从泄漏;其唯一消费者全局册已被 `correctSoftPotMassChange`(petar.hpp:2575,每树步扫写回记录的 dm×pot_soft,四参考全更新)覆盖。退役的 `correctSoftPotMassChangeOneParticle`(cbe4cee 加/7f91849 删,注释调用残留在 hard.hpp:2702/4300/4436)是 2575 扫账的逐粒子前身,2020 合并为全局单记,并非留洞。

**残余与关闭**: 唯一真实残渣——组成员 wind dm 使 per-system epert(每次现算 Σm·evalPot−epert_record)跳 dm×φ_tidal,interrupt 入账只含簇内项(`force_[cm].pot*dm`),须待破组 `accumDESlowDownChangeBreakGroup` 折入 de_cum,中间为瞬态窗口;量级可忽略(每步 dm 极小、潮汐势平滑;2026-10-04 事件 dm=0)。plan 条目 2 据此关闭(2026-10-26 用户决策);同日条目 1(switch-radius 测试段,从未执行)以"运维已收口 + 中途改径会混淆科学网格"为由一并关闭,整个 plan 归档删除(完整关闭记录:2026-10-04 条目第 4 点)。

**Prevention rule**: (1) 指控"记账缺口/泄漏"前,列出该账本评估值的全部分量与全部入账路径,双向核实——账本不含的项无从泄漏;(2) 注释/退役的函数先查继任者(本例:逐粒子修正→全局扫账),不默认"删了就是洞";(3) 用户以行号质疑时,先读该行号所在完整函数再决定是否修正表述。

### 2026-10-27: TidalTensor::fit 假设输入已扣 c.m. 力——跨层前提被单测掩蔽

**Mistake**: TT 内双星 e 退化 25–140x 调查中,standalone 单测(`tidal_tensor_test`)通过——因为它自己显式调用了 `subtractCMForce`,掩盖了生产布线里扣除与拟合节奏不一致的问题;而孤立 AR cluster(block 步 dt_soft/2,每 tree 步积分两次)恰好让每两次拟合有一次消费未修正的原始 accs。前期判别实验只能证明“误差与窗口数无关、随潮汐线性”,无法定位到生产路径的输入污染;最终靠编译门控插桩(`#ifdef TT_DEBUG_DUMP` 打印 fit 输入/输出)一次短程运行即锁定。

**Root cause**: ① fit 的 T1≡0 构造依赖外部预处理,而预处理(correctArtficialParticleForce)挂在 treeForceCorrectChangeover 节奏上,消费点不在同一节奏;② T3 拟合行系数和非零(Axxx 行和=1.0),常数偏置被放大 1/dc²(dc=0.16·r_group),而 T2 行和为零、二阶构建免疫——不对称的放大结构让症状只出现在三阶;③ 单测自行准备输入,绕过了生产布线,给出假阴性。

**Prevention rule**: ① 消费者对输入的前提不变量(已扣 c.m./已加权/已换算)要么在消费者内部自足强制,要么与生产者原子同拍——分散在两个节奏层必然在 block-step 下错位;② 单测通过≠生产路径正确:测试自己构造输入时会绕过布线缺陷,关键前提必须在生产路径 dump 验证一次;③ 诊断优先“编译门控插桩+临时二进制(不 make install)”而非 gdb 重编——零风险、可重复、输出可直接离线对解析;④ 数值律验证(T3[0]=A_cm/dc² 到 0.06%)是根因确认的金标准,先找放大定律再谈修复;⑤ 下游修复可能掩蔽上游污染的症状(1795e 的成员均值扣除把泄漏 T3 的均值一并扣掉→动量症状消失),但其差分签名会存活(→本次 e 泵浦)——每个修复必须用对“差分/相位/幅度”各通道敏感的指标验收,不能只用对修复层敏感的指标(T5 动量指标 vs T4 轨道元素读回)。

### 2026-10-27: `tt-nstep` 实为 slowdown 时标上限与 TT 激活阈值——别想当然

**Mistake**: TT 树通道退化诊断中,把 `--tt-nstep` 当作"TT 更新间隔"解读,并据 nstep=1→误差消失 35× 得出"张量 staleness"结论汇报用户。用户质疑语义后查证:`petar -h` 与 `src/hard.hpp:780` 明示它是 `dt_max_hermite×nstep` 的孤立双星 slowdown 时标上限、兼 TT 激活判据;nstep=1 时 cap(0.0156)<P_in(0.0296),TT 从未激活——N_all 全程=3(无人工粒子)直接证伪,与 2026-10-12【静默未执行的 regime】同族。同族教训在 15 天内两次踩中(前次是 Form_Ngroup,本次是 N_all)。

**Root cause**: ① 参数名直觉解读(nstep 听起来像"每步数",未核对 help 文本与代码赋值点);② sweep 出现"治愈"点时未先验证机制路径激活状态就归因;③ 报告里 m4 基线同样 N_all=3(第三体在 r_search_group 外,潮汐根本没到达)——A/B 两臂都偏离设计意图,对比本身失义。

**Fix**: 撤回 staleness 结论;已验证事实、开放问题与判别实验程序沉淀到转交 plan（已闭环删除,知识蒸馏至 doc/tidal-tensor-design_notes.md,调查记录见该 plan 文件的 git 历史）。

**Prevention rule**: ① 任何参数的 A/B/sweep 解读前,先 `petar -h` + grep 源码赋值点确认语义,名字不可信;② "参数 X 治愈误差"类结论必须配路径激活证据(人工粒子计数/Form_End_Ngroup/N_all 等 census),未激活即整个结论无效;③ 对照基线也要做 census——两臂机制都按设计运行,A/B 才有意义;④ 诊断结论分级汇报:实锤事实/机制推断/待判别,不混装;⑤ sweep 自变量若进入激活判据公式(如 cap=dt_max_hermite×nstep 而 dt_max_hermite∝dt_soft),必须协变参数保持判据恒定并逐臂 census——2026-10-27 dt_soft 判别实验中 tt-nstep 同步 8→16→32 使 cap≡0.125,三臂 N_all=15 全激活,对比才有效(用户把关指出)。

### 2026-10-27: 幅度接近≠正确——参考值误差未定性前勿比漂移幅度

**Mistake**: TT 修复验证中,撤销 1795e 均值扣除后外轨道漂移从 2.3e-7 变为 2.4e-5,我据"比保留版差 100x"判为退化并建议保留修正;用户质疑"撤销版更接近 m1 真值"。实测三独立积分器(m1 SDAR / m2 Hermite / m4 tree)外轨道漂移一致到三位有效数字(2.5e-5/3.3e-5)且 e_out(t) 相关 +1.000——该漂移是物理信号;保留版才是错的(压制物理信号 100x、相位相关 −0.63),撤销版 corr +0.98 正确恢复。

**Root cause**: ① 拿单一参考(m1)的漂移幅度当真值,未先定性其误差构成(m1 自身积分误差与物理信号同量级时,幅度 closeness 无信息量);② "更小漂移=更好"的隐含假设在参考值有误差时失效;③ 没有第一时间做时间序列形状对比(物理信号应跨积分器相互追踪,数值伪影不相关)。

**Prevention rule**: ① 判某指标演化是物理还是伪影:≥3 个独立积分路径的幅度共识 + 时间序列相关性(相关≈1 → 物理;不相关/反相关 → 各自误差);② "变体 X 与参考幅度更接近"不构成正确性证据,除非参考的误差已被界定且远小于被测差异;③ 对"修掉一个症状的修正"保持怀疑:它可能连带修掉物理信号(1795e 均值扣除=掩蔽 F13 泄漏的同时抹掉真实 c.m. 耦合),上游根因修复后要重审下游"修正"的正当性。

### 2026-10-29: 成对态表示必须规范化——成员顺序交换使伪奇极矩翻号

**Mistake**: 用户回忆"3 粒子因双星成员顺序调换导致反作用力大跳变"。排查发现 `createSampleParticles` 直接消费 `particleToOrbit` 的 `rot_self`,而成对分解对成员顺序恰差 π:交换两成员,am=r×v 不变(两因子同负),但 rot_self 精确 +π → PM 三角形在轨道面内点反演。设计目标(四极矩,偶阶)不变,但 3 点离散化的伪奇极矩(3 点与连续椭圆之差,等质量三角形偶极为零,领头为八极)整体翻号 → 外部粒子受力不连续跳变,相对幅度 ~(a_bin/d)³(实测 d/a=150 处 3.4e-8,d/a=5 处 9.2e-4,与常×(a/d)³ 拟合差 3%)。成员顺序来自 `generateBinaryTree` 的 binding-chain 重排,非稳定约定 → 每次组重组都可能镜像翻转,无任何守卫。

**Root cause**: ① 表示层(PM 粒子)消费了约定依赖量(rot_self)而未做规范化;② 对称性分析只核对了目标量(偶阶矩)不变,未审视离散化伪矩(奇阶)的翻转;③ 无 swap 不变性测试。

**Prevention rule**: ① 从成对可分解状态构造的任何表示必须规范化(成员全序:先质量再 ID 破等质量平局)或显式验证 swap 不变;② 单测走生产路径(generateBinaryTree→createSampleParticles)断言 PM(p1,p2)≡PM(p2,p1),红/绿验证(修复前 max rel diff 1.74,修复后 2.8e-16,`make build/petar.pm.test`);③ 离散化近似的误差审计分偶/奇阶矩——目标量对称不等于误差对称。

### 2026-12-30: AR 群内力不含 `eps_sq`——`--soft-eps` ≥ 1e-4 即触发能量告警

**Mistake**: S5 单极 changeover 的“软化开/关”A/B 在 eps = 1e-6 过关（动量漂移 3.65e-9，能量 2.4e-6），但更大的软化无法干净通过：eps 1e-4 → 能量 1.0e-2 + 273 条警告 + 2 个 dump；eps 1e-3 → 1.98 + 327 条。差点被记成 S5 核的问题。

**Root cause**: `src/ar_interaction.hpp` 的 `calcInnerAccPotAndGTKickInvTwo` / `calcInnerAccPotAndGTKickInv` 不使用 `eps_sq`（`HardManager` 已把它传给 `ar_manager.interaction`），而 Hermite hard 相互作用与输出的成对能量审计都用 `eps_sq`——软化运行时群内力未软化，与审计基线不一致。普通 T3 双星（无群-单星核）eps 1e-4 同样 1.5e-3 + 15 条警告，证明是既有的通用 AR 群/软化不一致；eps 1e-5 时误差 1e-4 **无警告**（静默）。

**Prevention rule**: ① 带软化且有 AR 群的运行，预期能量误差 ~eps² 量级来自未软化的群内力，验证门限要据此设（分辨率群上“软化开/关”门只在 eps ≤ 1e-6 干净）；② 归因软化相关的能量警告前，先用无群-单星核的普通双星复现，区分通用 AR 问题与新核；③ 修复候选（群内力加 `eps_sq`，或在文档里把软化与 AR 群标为不兼容）待用户裁决。
