# Lessons — Restart / Resume

> Incident records (restart parameters, snapshot lists, replay from dumps). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-16: 重启改 `-s` 后 par 文件中的派生参数过期，触发 DSM 559 断言崩溃

**Mistake**: tsalm2p3（DSM 构建）重启时用 `-s 0.0625` 缩小树时间步，未同步处理 `data.par.hard` 中存储的 `hermite-dt-max`（= 旧 dt_soft/2 = 0.0625，首启自动推导后被写入 par 文件）。重启后 drift 半步 `time_interrupt_max` = 0.03125，而 H4 块步边界可达 0.0625，DSM 活跃星的 `time_interrupt` 越过 timax 使 `next_dt<0`，在 `disk_star_merger.hpp:559`（`calcMassChange`）断言崩溃。同理 `-r` 改变后 `r-search-group`/`r-group`/`r-search-min` 等派生半径也不会自动更新，需手动加 `--r-search-min 0 --r-group -1 --r-search-group -1`，既繁琐又无文档。

**Root cause**: PeTar 每次启动把**解析后的最终值**（含自动推导结果）覆盖写入 data.par/data.par.hard；重启读取后，仅当值等于哨兵值（0/-1）才走自动推导路径——哨兵已被派生值替换，推导永不触发。命令行显式给出的选项与 par 文件载入的值无法区分，"改 `-s` 时哪些依赖参数需要联动"没有机制保证。

**Prevention rule**:
1. 2026-09-16 起源码已实现重启自动重算（`petar.hpp` `initialParameters()`），且 `-s`/`-r` 互耦（2026-09-17，与首启一致）：只给 `-s` → `r_out` 连同 `hermite-dt-max`、`r-search-min`、`r-search-group`、`r-group`、`hermite-acc-offset-sq` 重算；只给 `-r` → `dt_soft` 连同上述半径参数重算；两者都给则互不重置；`-s 0`/`-r 0` 哨兵是推导请求不触发交叉重置；`--r-ratio`/`--r-search-group-safety` 给出 → 组半径重算。当前命令行显式给出的参数不被重置；关闭特性的 0 值（如 `--r-search-group 0`）永不重置。半径变化时 `update_changeover_flag` 置位，重启逐粒子更新 changeover。重启只需 `petar -p data.par -s <new> [snap]`。
2. 显式 `--hermite-dt-max` 不得超过一个 tree drift step（KDKDK4 = dt_soft/2），否则会错过时间中断（恒星演化/DSM 事件）引发断言；越界时代码会打印警告。
3. 组合重启命令时牢记：PeTar 每次启动都会用解析后的参数**覆盖写** data.par*——复现实验之间不要互相复制 par 文件；重启二进制快照默认需 `-i 0`（`i=2` 默认按 ASCII 读会报 "cannot read header" 中止）。

### 2026-09-17: hard.debug 读 merger dump 触发 559 断言——漏加 `time_offset`

**Mistake**: 用 `petar.hard.debug` 读 DSM merger 触发的 `data.dump_interrupt_t*` 报 `disk_star_merger.hpp:559`（`time_interrupt>=time_record`）断言。HEAD 版 `hard_debug.cxx` 把 `interaction.time_interrupt_max = hard_dump.time_end`——而 dump 头里 `time_end` 是**相对步长**（如 0.0625），粒子 `time_record/time_interrupt/last_mass_change_time` 却是**物理时间**（含 offset，如 6321.0）。`calcMassChange` 收到 `next_dt = 0.0625 - 6321.06 ≈ -6321` → `time_interrupt < time_record` → 断言。另确认 dump 文件格式：`time_offset(F64)@0, time_end(F64)@8, gcm..., n_ptcl(S32)@72`，每粒子记录 192 字节（`time_record@80, time_interrupt@88, star.last_mass_change_time@120`）。

**Root cause**: 与 `-s` 重启同根：`time_interrupt_max` 的不变量是"≥ modifyOneParticle 可能收到的任何 `_time_end`"，但各调用点各自拼装（主运行 `stat.time+dt_drift`、hard_debug `time_end`），只保证窗口通常够用，不保证必然。hard_debug 拼装时漏加 offset 是直接死因。

**Prevention rule**:
1. 2026-09-17 起 `hard_debug.cxx` 已修为 `time_offset + time_end`，且 `ar_interaction.hpp::modifyOneParticle` 在 DSM/BSE 两分支统一用 `max(time_interrupt_max, _time_end)` 作有效上限——**任何** `_time_end > timax` 的调用点失配（陈旧 par、H4 块步越界、未来新调用点）都不再触发断言，只会把下次检查推迟到窗口末端。
2. 处理 hard dump 时间字段时记住语义：`time_offset`=物理时刻，`time_end`=相对步宽；粒子时间字段恒为物理时间。凡是与粒子时间比较/相加的量必须先加 offset。

### 2026-09-17: restart 漏掉 `<prefix>.par.*` 伴随文件与 `-i` 读取格式

**Mistake**: 只复制 `data.par` 与 `data.60` 重启 → `Cannot open file data.par.hard`；补上后又 `cannot read header` + core dump。两次都误判为“restart 本来就坏”，实为两个独立手续缺失。

**Root cause**: 参数被拆成主文件 `data.par` + 按特性拆分的伴随文件（所有构建都有 `data.par.hard`；BSE 系有 `.par.bse`/`.mobse`/`.bseEmp`；DSM/Galpy/Agama 同）；而快照默认写出二进制，`-i` 默认 2 只读 ASCII。canonical 形式两者都没写，照抄必失败。

**Prevention rule**: 复制 `<prefix>.par` **及全部 `<prefix>.par.*`**；读二进制快照用 `-i 0`（或 `-i 3`）。归属：`assets/input-source-workflows.md` → "Restart / resume"。修正后以“重启区间能量与原始运行逐位一致（ΔE = 0.000e+00）”作为手续齐全的判据。

### 2026-10-18: 自旧快照重启时 snap.lst 不截断——status 会截断而快照列表不会

**Mistake**: 通用 restart 流程按 SKILL 的 legacy 场景设计(阶段 A 跑到 t=4 → petar.data.clear -t 3 → 从 data.3 规范重启),首次运行即被自建的重复检查命中:data.snap.lst: repeated entries。

**Root cause**: petar 重启时事件/status 流有截断逻辑,tmp-commit 机制防事件重复;但 snap.lst 在重启合并时保留旧列表全部条目并追加新窗口条目,重启点之后的陈旧条目不删除;data_clear.sh 的 suffix 清单也不含 snap.lst。

**Prevention rule**: ① 修复方向二选一:petar 重启时按重启快照重写 snap.lst,或 data_clear.sh 把 snap.lst 纳入清理;② functional 的 restart 流程保留三段检查(clear 无误删/进度/重复);③ 下游工具消费 snap.lst 前可加唯一性断言自我防御。

**Fix(2026-10-18 当日,方案②落地)**:`tools/data_clear.sh` 修剪 snap.lst 并删除修剪时刻之后的快照文件,dt_out 从 par 的 `F o <hex>` 行读取;顺带修掉两个先存发现漏斗——单 rank 的 `data.group.nN`(无 rank 段)匹配不到 egrep,solver 的 esc 流为无 rank 段的 `data.esc`。

**Fix 续(2026-10-19,ASCII 事件流三连修)**:① 发现漏斗——`data.sse.type_change`/`data.bse.sn_kick` 等子后缀名单 rank 运行下从未被 data_clear 发现;② 列号系统错误——自动检测假设前置 label 列(+1)而写入端从不输出 label,时间列系统性偏移一位(sse 读成 lum、bse 读成 ecc);③ 正确列(对照写入端实证):sse/sevn 系=id+StarParameter 块 init.tphys=col12,bse 系=type+BinaryEvent 块 record[0]=col2。修正后 functional 精确切分断言双向成真(bse.type_change pre 6 kept+1 beyond → post 6+0)。

### 2026-10-19: 重启后 AR slowdown 冷态磨积分——同物理耗时差 240 倍

**【2026-10-22 更正:本条"冷态 slowdown"根因被同日后续调查推翻】** gdb 平衡态采样显示 κ_in≈1.3e6 顶在时标帽上——slowdown 是**热**的,塌的是 AR 的 ds。真实链条(逐层定案,记录:`SDAR/docs/etot_sd_ref_corruption_fix_notes.md`,与下一条播种混淆):墙钟默认播种 → 重启掷出不同混沌骰子 → 刀尖态三体 × 处于 changeover 过渡带的扰动星 → SD 参考以**全权重**吸收扰动功(减速系统只取 κ 加权部分)→ 记账残差 R=S−etot_sd_ref_ 以 −(1−1/κ)·W 漂移 → ds 塌 5 个量级。SDAR 2026-10-22 根治(commit `6a8a357`:κ 加权功记账、移除 n≥3 `later` 自动授予、物理门控规范修复);与重启无关的连续运行同样可触发。重启角度仅剩的真实教训:restart 会换骰子,对照实验必须钉死 seed。

**Mistake**: functional bse 用例 6.3 分钟(全套 7.6 分钟的 83%),最初怀疑 restart 命令重复传参(-b 等)干扰重启语义;最小命令实验排除后,对照实验(全新 vs 重启的并合轨迹+步数告警)才定位为状态重建问题。

**Root cause**: 连续运行中 slowdown 树/时标保持热态,紧双星积分廉价;重启只恢复粒子/组结构,AR 内部状态从默认冷态起步,未并合的紧双星群组反复撞步数上限(与 5765150 修复的 cluster copy-in Hermite 状态重置同区域)。

**Prevention rule**: ① "慢"先量化再归因:计时三段(全新/阶段A/重启段)+ 步数告警计数 + 物理轨迹对照,一步分离"参数干扰"与"状态重建";② 重启性能回归的活体探测器:functional restart 流程天然覆盖此路径,用例时长异常即信号;③ 规范重启命令只覆盖变化参数(-t),IC 期参数(-b 等)对重启后粒子布局无意义甚至有害。

### 2026-10-19: "restart 特别慢"实为混沌触发的 AR 磨洋工——A/B 须钉死 `--rand-seed`

**Mistake**: functional `bse` restart 段 6.3 min vs fresh 1.4 s，据此立档"restart 后 AR slowdown 冷态回归"（原 PeTar plan 首版，2026-10-22 蒸馏删除；机制记录：SDAR/docs/etot_sd_ref_corruption_fix_notes.md）。gdb dump 重放定案机制后复查触发条件才发现对比被 seed 混淆：`--rand-seed` 默认 0=墙钟时间（`parallel-random/rand_io.hpp`），每次执行换一个 BSE 随机实现，grind 与否由轨迹实现（混沌）决定。

**Root cause**: 病灶本体在 SDAR AR ds 控制器（见 SDAR lessons 2026-10-19 条），触发是概率性的；`--rand-seed` 墙钟默认使 fresh/restart 对比（各自重新播种）变成两次独立掷骰。同 seed 实验（functional 的 1792391053081014136）：fresh 0→10=1.41s/0 警告（`f.3` 与 functional `data.3` 逐位一致）；同 seed restart 流水线=1.16s/0 警告；而另一墙钟 seed 的 **fresh**（无 restart）也在 t≈8.9 磨 10 次警告。其它扰动源实证：`--write-group-info 2` 使 `a.1.randseeds`≠`b.1.randseeds`（粒子 t≤3 仍逐位一致，下次 BSE kick 才分岔）；同 seed 下 `-t 4` vs `-t 10` 到 t=3 已差 864 字节。restart 重建只是扰动源之一，不是成因。

**Prevention rule**:
1. 任何 fresh/restart/选项 A-vs-B 的耗时或轨迹对比必须显式 `--rand-seed` 钉死（并核对 `<prefix>.par.rand` 里记录的 seed）；快照逐位 `cmp` 是"同实现"的金标准。
2. 判定"X 导致慢"前先做同 seed 同状态对照；单样本"慢 vs 快"在 BSE+混沌系统上不构成证据。
3. functional `bse` 用例时长是随机变量（1.2s…6+min），应视为病灶探测器而非回归基线——harness 已固定 seed（2026-10-22），确定性触发案例见 validation T7。

### 2026-10-22: 提前拆组缓解被生产证据否决——加高风险谓词前先过决策门

**Mistake**: root-fix（SDAR `6a8a357` 记账 + `96f0d39`/`d14ce63` BTLogH ds 估计）落地后，仍计划实施"n≥3 组内双星 κ 顶时标帽即提前拆组"的状态触发缓解，未先验证生产中是否还有组达到成本阈值。

**Root cause**: 缓解目标从"治病"（ds 塌缩，已根治）悄然漂移为"省合法成本"；而剩余成本是真实相遇解析（T8 量化：cascade 规范比 0.11 等）。决策门数据（N=1000 双星富集基准）：跑完 t=30、零 step-cap 告警、全簇 ~4,960 AR 子步/树步、3.2 ms/步（AR 在墙钟剖面不可见）——没有任何 n≥3 组接近触发阈值，机制将是只带风险的死代码。且"未接近"状态谓词在 v≈v_esc 刀尖轨道上正是 2021 `later` 授予的同款盲区（stab/apo 基判据看不见近心点）；漏检俯冲 = 无 abort 兜底的静默错误物理。

**Prevention rule**: (1) 为性能添加携带正确性风险的谓词前，必须先用生产运行的成本统计证明触发条件真实可达（决策门）；(2) 若未来重开，用成本触发式设计（实测步数超阈 + 近心评估 q_outer 守卫 + 默认关 + 大声日志 + churn 回退），不用状态触发谓词；(3) 剩余真问题不在群组管理射程内（2 体接触磨积分 = SDAR plan 条目 6；双曲根垃圾 ds_init = 条目 4），别用拆组去够它们。

### 2027-01-01: Galpy MPI 重启 `time` 只在 rank 0 读取未广播——外力静默出错

**Mistake**: 用户报告 galpy+MPI 重启后外力不对。`GalpyManager::readDataFromFile` 只在 rank 0 读保存的 `time`（时变参数上次演化到的 Galpy 单位时刻），随后的 `broadcastDataMPI()` 广播了 `update_time`/参数/变化率却漏掉 `time`；`evolveChangingArguments` 以本地 `dt = _time - time` 推演，非根 rank 的 `time` 停在构造时的未初始化值（静态存储下为 0），把 checkpoint→当前时刻整段 dt 多加一遍（用户探针：振幅 120 被推成 140，多出 10×2；下一次 update 后各 rank 重新一致，掩盖首次错误）。生产指纹：重启边界同一时刻势能跳变（−9.54e8→−8.67e8）而动能不变，不匹配粒子恰好是全部非根粒子；ChangeRate 置 0 的对照 mismatch=0。bug 自 1047（2021-11 引入 configure 文件）起存在至 1886e。

**Root cause**: ① "rank 0 读文件 + 广播子集"模式没有机制保证广播集合 == 读取集合；② 构造函数初始化列表漏掉 `time`——非根 rank 上它不崩溃、只静默出错（垃圾值无论正负都错：dt<0 跳过演化、dt 过大参数推过头）；③ 测试盲区：functional 冒烟直接启动 `petar`（单进程，rank 0 永远正确），galpy 用例用预定义 `MWPotential2014`（无 configure、无 ChangeRate），"MPI restart + 时变参数"路径从未被执行。

**Prevention rule**:
1. 凡在 `if (my_rank==0)` 守卫内读取/修改的成员，离开守卫后逐个核对是否被广播；读一个成员 → 广播一个成员。`MWPotentialEvolve` 路径（`frw`/`init` 整体广播）是正面范例；Agama 接口无 restart 状态文件，不受影响。
2. 管理器类的标量成员一律在构造函数显式初始化。
3. MPI-only 路径（rank 0 读 + 广播）的回归检查必须多 rank 运行，单进程冒烟按构造抓不到。用户探针是模板：无需粒子数据，静态存储 manager，restart 初始化后跨 rank 比对 `time`/`update_time`/`pot_args`，不匹配 exit 1。修复前 4 rank failed_ranks=3；修复后 ASCII 与 binary 两条读取路径 1/4 rank 全过。
4. 触发条件：galpy configure 模式 + MPI 多 rank + 从非零时刻 restart + 重启后存在 ChangeRate≠0 的参数，四者同时满足才出错。
5. 2027-01-01 起已修（`galpy_interface.h`：`readDataFromFile` 的 `broadcastDataMPI()` 前加 `PS::Comm::broadcast(&time, 1, 0)`，构造函数加 `time(0.0)`），1887e 生效。
