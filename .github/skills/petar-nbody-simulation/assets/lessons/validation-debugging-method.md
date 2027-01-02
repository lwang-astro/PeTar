# Lessons — Validation & Debugging Method

> Incident records (scenarios and thresholds, A/B design, baselines, `hard.debug` usage, attribution discipline). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-28: T3/T4 管线对 `-b 1` 场景三处断裂

**Mistake**: 为验证 SDAR ds 改动跑验证层矩阵：T2 直接全绿，但 T3/T4 管线全断——(1) 场景 setup 的 `petar.init -f input input.base` 未加 `-s bse`，而运行命令全部带 `-b 1`，输入列数在读取期即不匹配（"requiring 4, only obtain 2"）；(2) `run_validation.py` 的 `_select_or_build_petar` 每次调用 `petar.select --optional avx2,omp` 把用户事先选好的 bse 家族切回 plain（症状同上但更隐蔽——手动选好后管线内部又改掉）；(3) 分析端 `Status(N_particle=...)` 不带 `interrupt_mode`，bse 列使 dtype 错位。另：`-f` 前缀残留旧输出时 petar 自动重启，HARD_DEBUG 断言 `id>0` 拦截损坏 status（正确行为，但排障时需先清 `t3_*/t4_*` 残留）。

**Root cause**: T3/T4 场景定义于 bse 化运行命令，但管线从选二进制、生成输入到读输出全链路都默认 plain 特性集——三层没有任何一处校验特性一致性；套件长期只被 plain 家族跑过（T2），bse 路径从未端到端通过。

**Prevention rule**: (1) t3/t4 场景 setup 已补 `petar.init -s bse`；extract 配置新增 `"interrupt_mode": "bse"`，`extract_orbital_drift_from_status` 增加 interrupt_mode 参数透传给 Status reader；(2) 跑 T3/T4 需用场景模式显式指定二进制：`run_validation.py --scenario <json> --var petar_bin_switch=<bse二进制>`（管线包装器的自动选择与此类场景不兼容，待加 per-scenario 家族声明）；(3) A/B 基线构建时警惕 configure 状态漂移：验证管线自身的 `_select_or_build_petar` 会静默 `./configure` 重置根 Makefile 特性集（本次两次"基线"二进制因此作废）；(4) 排障 `-f` 前缀运行先清残留输出。

### 2026-09-29: hard.debug 的 dump 文件名是位置参数；ASan+Intel MPI 须 setarch -R

**Mistake**: 用 `--dump-filename <file>` 传 dump 文件名——该选项不在 getopt 表内被静默忽略，回退默认 `hard_dump` 后 "Error: filename hard_dump cannot be open!" 中止。首次直接运行又撞 "Shadow memory range interleaves with an existing memory mapping. ASan cannot proceed"。

**Root cause**: `IOParamsHardDebug::read` 的 getopt 串只有 `-m:n:p:h`，dump 文件名取 `argv[argc-1]`（位置参数，用法 `petar.hard.debug -p data.par <dumpfile>`）；ASan shadow 与 Intel MPI so 映射冲突是 ASLR 相关（ELF_ET_DYN_BASE）。

**Prevention rule**: 调用形式固定为 `setarch $(uname -m) -R petar.<family>.hard.debug -p <prefix> <dump文件>`；参数文件用 `<prefix>.par*`（需含 `hermite-acc-offset-sq`、`hermite-dt-max` 的持久化值）。重现结果与生产日志逐位可比（本次 N210k Pal5 dump `dE_SD/Etot_SD` 复现 -1.64123）。

### 2026-09-29: 多线程 stderr 的 message↔文件名配对会错位——按线程交错，须以文件系统为准

**Mistake**: 从 `output` 日志解析 1648 条 "Hard energy significant !"+"Dump file:" 相邻两行当作同一事件，据"最差 |ratio|=998"去 run/ 找对应 dump 文件——文件名不存在（n/t/O/c 均对不上）。

**Root cause**: OpenMP 多线程写同一 stderr，message 行与其 Dump 文件名行可被其他线程插入隔开；相邻行配对随机错位。

**Prevention rule**: 分析 dump 事件时以 run/ 实际文件清单为准（文件数=事件数可先核对），日志只用来取 ratio/dE_SD 分布；需要 message↔文件精确配对时按线程号聚合连续行并对照文件名校验。

### 2026-09-29: DATADUMP 的 backup 每 cluster-步只支撑一次写盘

**Mistake**: 给 `hard_large_energy` 加重复抑制后，冷坍缩测试首例事件 `allow=1` 却既无文件也无 "Dump file:" 打印，一度怀疑 map/关键键逻辑；更早还把 `dumpThread` 的 `dump_once_flag` 误当死参数（只读了函数前半）。

**Root cause**: `dumpThread` 尾部 `if (dump_once_flag) hard_dump[ith].backup_flag = false;`——backup 在 `driveForMultiCluster` 每 cluster 每 tree 步取一次，之后**第一个** DATADUMP 写盘并清零 backup_flag；同步内后续任何 DATADUMP 静默 no-op（无警告、无打印）。测试中 `dump_binary_merger` 在积分中途先触发，把步末能量检查的 dump 吃掉。

**Prevention rule**: 排查"DATADUMP 无产物"先确认本步该 cluster 是否已有更早 dump 事件（grep 同线程相邻 "Dump file:" 行）；读 `dumpThread` 必须读全——副作用在函数尾部。临时打印 key/allow 一轮即可定位此类问题。

### 2026-10-01: 冒烟回归三重假象——陈旧家族二进制等

**Mistake**: SDAR 统一判据落地后跑 `test/functional` 冒烟，bse-galpy 稳定 SIGABRT，一度判定为新判据回归并用 stash 双向重建做 A/B。结论部分正确但过程被三个无关因素污染：(1) `install_petar_major_versions.sh` 在 installed VERSION == source VERSION 时**跳过重建**——改源码不 bump VERSION 时，冒烟跑的是陈旧家族二进制（bse 案例用 `petar.mpi.omp.avx512.bse`，与手动 make install 的 avx512.bse.galpy 不同族），失败被错误归因；(2) 真实根因是**长寿组成员 changeover 漂移**：CM 的 r_in/r_out 每步按组总质量重算，成员只在成组时缩放一次，BSE 质量漂移累积突破 DEBUG 断言（1e-3）与 `r_search>=r_out` 不变量——旧判据频繁进出组掩盖，新判据（设计上）保持紧组更久从而暴露；(3) `np.in1d`（numpy2 移除）与 imageio 无 ffmpeg 后端让全部案例倒在工具步。

**Root cause**: 成员同步只存在于 `collectGroupMemberAdrAndSetMemberParametersIter`（成组时一次性 r_scale_next）；质量变化路径（`correctSoftPotMassChange` 只修能量簿记）无 changeover/r_search 刷新；诊断依赖行号匹配源码但二进制来自 VERSION 缓存。

**Prevention rule**: 源码级 A/B 或回归验证前必须核对运行二进制的 mtime/家族与源码一致（`ls -la` + 断言行号对照），VERSION 不 bump 时安装脚本会静默跳过重建；开发期迭代验证用 `PURGE_OLD_BINARIES=1 ./install_petar_major_versions.sh` 强制全量重建，或先 `strings <binary> | grep <新代码特征串>` 确认修复确实在二进制里（2026-11-06 packed 输出开发再次踩中：两轮"修复无效"实为二进制未更新）；修复方式：`syncMemberChangeoverScale()`（每个组级 `pcm.changeover.setR` 后把 CM changeover 复制给成员并 floor r_search）+ 硬域入口 `updateWithRScale()` 后 floor `r_search>=r_out`（4 处组初始化位点 + 入口守卫）；成员与 CM 在同一边界一起跳变，与 CM 自身 setR 的即时性对称。已验证：双并合冒烟 IC 连续多轮通过、诊断断言零违例、Pal5 811 dump 回放与修复前逐位一致。

### 2026-10-04: hard.debug 回放改 par 判据半径无效——判据状态内嵌在 dump 粒子里

**Mistake**: 想用 `*.hard.debug` 回放做 r-group 参数扫描,直接改 `data.par.hard` 的 `r-group`/`r-search-group`(0.1×–10× 共 30× 范围),结果三档 dE 与有效 r_crit 逐位不变,一度误以为"生产事件与半径无关"。

**Root cause**: 有效 r_crit = 每粒子 changeover 半径(dump 内嵌)× r_group_over_in,回放工具从 dump 恢复粒子态时判据半径随之固化,par 文件的 r-group 行不重算它(×30 还会触发 r_search 界断言)。真正该看的:Pal5 三案形成点全部精确卡在半径边界(dr≈r_crit_eff)、κ_org 超门 7–13 个量级——事件是**半径钳制**而非 κ 门限,κ 分支(自适应放置器,样例实测校准在最优)被 r_group/r_in=0.00375 上限拦住。

**Prevention rule**: 回放只能复现不能重parametrize 判据;判据参数的生产效应要么改 dump 二进制里的粒子半径,要么跑真实段。归因任何判据行为先打印事件触发点的 dr/r_crit/κ_org,判断卡在半径分支还是 κ 分支,再谈参数。

### 2026-10-05: 破组 changeover 残留用 data.process 成员判定——status 列假阳性

**Mistake**: 对症检查初版用快照 `status<0` 当组员判据,758 个"违规"全是活跃双星成员(输出时刻 status 不可靠);二版要求所有 data.process 双星带 pair 缩放,又把宽双星(SDAR 不建组、按设计带自身值)误判——两版都差点得出"修复无效"的错误结论。

**Root cause**: 成员身份的权威来源是 SDAR 分组;`status` 列在输出时刻被重置/不完整,`petar.data.process` 的双星是 Kepler 束缚判定,与 SDAR r_group 判组是两套标准。正确不变量:单星 r_in == 自身质量公式;双星成员接受"pair 值或自身值",匹配两者皆非才是陈旧。终版结果:基线(无修复)561 例陈旧、最高 +260%;修复版(sync+簇守卫+孤立单星守卫)0 例,唯一成员案例 0.12%(SE 漂移量级)。

**Prevention rule**: 写 changeover/成员不变量检查用 petar.data.process 的 single/binary 分类,不用原始快照 status 列;双星成员判据必须同时接受 pair 与自身两种合法值,容差 ≥2e-4;量化修复效果必须带无修复基线(stash→重编译→同 IC 重跑);修复版与基线中止于同子系统不同断言 = 既有缺陷而非回归。**第三类假阳性:层级组(n≥3)**——data.process 只识别双星,n3/n4 组成员按设计带组总质量 changeover,与 pair/自身期望都不匹配;严格判定需用 data.group.nN 成员表。MPI 验证(2 秩,bse,N=500 双星簇,t=2 Myr):干净完成、hard_connected=9+1(跨节点连通簇路径与 adr<0 远端分支实际执行,守卫经既有 send-back/correctForceForChangeOverUpdateOMP 机制传播),所有不变量标记均属三体假阳性(经 data.group.n3 确证,ids 47/48/371、449/450)。复现配方(mcluster -N 500 -b 0.95 -m 0.5 -m 50 -C 5 -u 1 -s 7 → petar.init bse 模板 → petar -u 1 -b 237 --bse-metallicity 0.02)记录于 2026-10-05 断言修复提交信息。

### 2026-10-06: 回归阈值必须用未修复二进制实测定标

**Mistake**: T5 场景初版三处想当然:(1) r3 命令 `--r-search-group 0.03` 触发断言 `r_search_group_over_in<=1.0` 直接 abort(0.03/0.024>1,r_in=r_ratio·r_out);(2) r1(hard 模式)期望 `tt_engaged>=1` 失败——3 体事件构型中 churner 轨道(0.01–0.04 pc)与并组半径必然重叠,系统恒为孤立 AR 组、TT 结构性关闭(r1≡r2 逐位一致本身是有效回归:证明无人工粒子路径不被修复扰动);(3) 初版动量阈值 0.02 用修复版结果(0.0014)直接外推,未实测未修复版——实测未修复仅 0.0102(<0.02,拦不住旧 bug)。

**Root cause**: ① r_search_group 上限是 r_in(非 r_out),树模式缩小 r_out 时必须同步缩 r_search;② hard 模式 TT 人工粒子需要"组外 perturber",3 体尺度重叠构型无此状态(T4 能触发因其尺度干净分离:双星 1.9e-3 ≪ perturber 0.15);③ 泄漏在该 IC 上早期一次近距通过即饱和(t=3 与 t=10 同为 ~0.0103),延时不能增大判别力,判别力只能来自阈值。

**Prevention rule**: ① 新增回归检查的阈值必须双向定标:同一命令分别跑修复/未修复二进制,取"修复版裕度≥3×、未修复版超限≥2×"的阈值(此处定 0.005:修复 0.0014 / 未修复 0.0103);② 定标未修复版的最短路径:`git show HEAD:file > file && make install`,测完从暂存副本恢复再重装(全程 ~2 分钟);③ 泄漏型 bug 的回归指标先测时间饱和性再决定跑多长;④ 场景命令先手动跑通再写入 JSON,断言失败会在 work 目录留下部分输出易误导诊断方向。

### 2026-10-06: 场景 setup 与二进制家族强耦合——BSE 构建要求 petar.init -s bse

**Mistake**: T5 HTML 报告首跑失败:恢复用户 bse.g 选定后,`petar` 读 setup 生成的 input 直接 abort("Ptcl data reading r_search, id, and group_data fails! requiring 4, only obtain 2")。同一 setup + plain 家族全部通过,误以为 setup 与二进制无关;首版归因还把 .g 后缀误判为 galpy——实为 `--with-debug=g`(Makefile.in:280 `ifeq ($(debug_flag),g)` 添加 .g 后缀)。

**Root cause**: 输入粒子列数是**编译期特性**(interrupt/external 列),与运行时旗标(-b 0)无关:BSE 中断构建的粒子类额外读恒星演化列,petar.init 需 `-s bse`(运行也要 -b 1);galpy 外势构建需 `-t`(外势列+header offsets)。plain 格式 input 只能被 no-interrupt/no-external 家族读。

**Prevention rule**: ① 编写验证场景先确定目标二进制家族,setup 的 petar.init 旗标必须与之一致;纯引力测试选 plain 家族,报告脚本经 `petar.select --optional mpi,omp,avx2` 选择(不带 --require 即 plain 家族)并显式 `--var petar_bin_switch=<选中路径>`——不硬编码绝对路径、不依赖运行前谁被选中;注意 select 会**改变当前选定**(副作用同 T1-T3 管线);② 该 abort 的指纹是"requiring 4, only obtain 2"——列数不匹配即查家族特性列;③ 报告脚本(T2/T3/T5 范式)把 --petar 做成参数,空值走 petar.select,失败时报错而非静默回退(静默回退正是本轮 bse.g 失败被延迟发现的原因)。

### 2026-10-06: T4 m1 既有 abort——r_search 断言的 1-ULP 舍入

**Mistake**: T4 管线重启即挂(m1 t≈10.9 abort `pcm.r_search >= member.getRout()`),先入为主怀疑当日 TT 修复/重建引入——用 `git show HEAD:` 回退重建对照后同点 abort,证明是 HEAD 既有问题(Sep 28 旧报告全过 → 之后 f14606f/2fa15b7 的 r_search 不变量提交引入)。静态分析三轮推不出违例(逻辑上 r_out_max 扫描+放缩应恒覆盖),误判方向包括 NaN/能量爆炸(实际能量 1e-9 干净)。

**Root cause**(gdb -O0 帧内实测):BSE 质量流失使 mass_cm 微降 → member r_out 比 pcm 基准值大 1.3e-12 相对量 → r_ratio=1.0000000000013>1 → `updateWithRScale()` 用**乘法重构** `pcm_r_out·ratio`,舍入后比 member 值短 ~4e-15;平时 cushion 是 |v_cm|·dt·factor,但质心系下 v_cm≈6e-13 → cushion≈1e-16 失效 → 断言差 1 ULP 失败。**修法**:ratio>1 时改用两参 `setR(rin·ratio, r_out_max)` 把 r_out **精确赋值**为 r_out_max(无舍入路径),r_search=max(≥0 项+r_out,·) ≥ r_out_max 恒成立。验证:-O0 与 -O3 完整跑通 t=20(161 输出,无断言),T4 全 5 模式恢复。

**Prevention rule**: ① "重构应有值"类断言禁止经乘法/除法往返(`a·(b/a)≠b`,1-ULP 短缺);需要 ≥b 保证时直接赋值 b;② 断言的 cushion 项(速度·dt)可在质心系退化到 0,边界分析必须考虑 cushion=0 情形;③ 恢复旧验证先跑再改:同命令 HEAD 回退对照是排除"新改动引入"的最快手段(~2 分钟);④ abort 在 omp outlined 函数内时,断点帧 locals 要 `frame N`+`info locals` 取(N=bt 中 _omp_fn 帧),-batch 脚本注意 grep "Assertion" 无匹配返回码非零会误报失败。

### 2026-10-07: 模拟配置先查记录再推测——并行/时长/重启三连错

**Mistake**: N1k 验证重启的启动配置连错三轮,均为"推测优先、查证滞后":① 提议 OMP 4 线程(SKILL 明文 N≲10³ 用 1 线程,script-tools 有 N=500 实测 4 线程 +19%);② wall 实测显示"mpirun -n 4 快 8×"推荐 MPI——实为对照探针缺 `UCX_VFS_ENABLE=n` 的混淆(环境变量只设了 MPI 组),直跑+环境变量后差距消失;③ 用短探针 wall 外推时长(0.25 Myr 探针 wall 5 s 里计算仅 1.3 s,启动/IO 占 3/4),先后报出 2 h→52 min→10 min 三个错误估计,真值(prof: 2.6 s/Myr)自始至终可一步获得。另:重启命令最初漏 `-p data.par`(SKILL Restart/resume 节明文"Use -p before overrides"与"-i 0 for binary snapshot"),该节内容我未读即拼命令。

**Root cause**: 并行规模与时长属于"有实测数据可查"的问题,却被当作可直觉推断的问题;wall 计时在短探针上系统性失真(启动+IO+UCX 逐通信开销),且 A/B 对照未控制环境变量;SKILL 相节日录(Restart/resume、Parallel Launch Heuristics、UCX 环境要求)都已覆盖,失败在"没有先读对应章节"。

**Prevention rule**: ① 提议任何多线程/多进程配置前,先查 `assets/performance-log.md` 实测记录,无记录则当场用 prof 输出(`Wallclock time per step: Total`)做基准,不得凭直觉;② 时长估算一律用 prof 每步 Total × 总步数(或输出文件 mtime 间隔),禁止短探针 wall 外推;③ A/B 对照必须逐变量控制环境(UCX/OMP/MPI 变量在两组间完全一致);④ 拼重启命令前重读 SKILL "Workflow Patterns → Restart/resume"(-p 前置、-i 匹配快照格式、.par.* 伴随文件);⑤ 每次正式/验证模拟后向 performance-log.md 追加一行实测(N、家族、启动配置、ms/step、s/Myr)——该文件是实测基准唯一权威家,script-tools/SKILL 只留指针。

### 2026-10-07: solver 跨运行位级不可复现是地址依赖（ASLR）——验证 run 须 `setarch -R`

**Mistake**: fix47 在 t≈167 NaN abort 后,先后用"快照 166/167 重启"与"data.47 完整重跑"试图复现,全部干净通过,一度归因于"重启重建内态不可复现"并怀疑内存问题。完整重跑(同快照/同 par/同二进制/同 seed/单线程)在第一个输出 t=48 即与 fix47 字节级不同(C.M. 打印仍相同——差异在打印精度下),证明**同配置重跑本来就不同**。

**Root cause**: 判别实验:`setarch $(uname -m) -R`(关 ASLR)下连跑两次输出**逐位一致**;ASLR 开时每次进程堆布局不同→某处存在地址依赖行为(指针序/布局敏感路径,值键容器与值排序已排除)→FP 求和序等微差被混沌放大。因此每个进程是一次"实现采样",NaN 是该实现系综的稀有事件(fix47 命中、repfull 未命中)。

**Prevention rule**: ① 需要复现/对拍/调试的 run 一律加 `setarch $(uname -m) -R` 前缀(与 ASan 构建并用时本就是仓库惯例);② 采样可复现实现系综:关 ASLR + 改变环境变量填充(如加无效 env pad)平移初始栈→不同布局且可复现;③ 判定"是否位级可复现"用输出快照 `cmp` 而非日志打印(打印精度会掩盖分歧);④ "重启不复现"不能作为排除 bug 的证据——完整重跑不可复现时先做 setarch -R 对照;⑤ 下次 NaN 出现时:先打印失败簇成员(id/质量/间距)再 abort 的一行诊断 + 上述可复现采样,即可闭环定位。

### 2026-10-10: 人工粒子语义先查编译模式——伪多极≠轨道采样

**Mistake**: 用户问"人工粒子 changeover 怎么定"时,我按 orbit-sampling 语义分析(getMember(j%2) 与质量对应),得出"轨道粒子用成员值自洽"。用户纠正:当前用的是三个粒子代表双星——是 PseudoParticleMultipoleManager(默认构建,`#ifdef ORBIT_SAMPLING` 关)。

**Root cause**: 两模式共用同一赋值循环但语义完全不同:pseudo 模式 3 个**等质量**(M/3)粒子构成固定三角形、携带组全部质量(CM 质量=0)、复现轨道平均四极矩,是组的引力场表示。`getMember(j%2)` 继承是 os 布局(粒子对携带 m1·w/m2·w)的概念;pseudo 模式下 2 个粒子拿 member0 的带、1 个拿 member1 的,不等质量双星的等质量三角形软化带差 (m2/m1)^(1/3)(4.6:46 → 2.15 倍)——近场各向异性伪影,上游被"形成时成员≈CM 值"掩盖。诊断锚点:`N_all - N_real` = 每组人工粒子数(本次 12 = 8TT + 3 伪 + 1CM,立即识别模式)。

**Fix**: `#ifdef ORBIT_SAMPLING` 保留成员继承;pseudo 分支改赋 `binary_stable_i.changeover`(组 CM 值,与 TT 粒子同款)+ r_search=bin.r_search——匹配 Hermite CM 模式权重 max(CM.rout) 约定,消除各向异性,且 if 分支不再触发 → r_scale_next 待定切换(孤立簇死状态/MPI 连接簇每步真切换的孤连分歧)在 pseudo 模式自然消失。验证:6 电池 6/6 dumps=0;T5 9/9;2-rank MPI 连接簇短跑干净(该路径首次被验证)。os 模式构建(orb_mode=os)需另行回归。

**Prevention rule**: ① 分析人工粒子语义前先确认编译模式:`#ifdef ORBIT_SAMPLING` / configure `orb_mode`(伪粒子=默认,os-nsplit 选项存在与否是旁证);② `N_all-N_real` 除以组数 = 人工粒子数,一眼分辨 8TT+3伪+1CM vs 8TT+2×n_split+1CM;③ 共享代码路径服务两种编译模式时,修改必须 `#ifdef` 分叉而非统一改;④ "成员继承 changeover"类代码的正确性依赖"继承源与携带质量对应"——质量表示变了的模式里就是错的。

### 2026-10-10: 验证阈值须按 IC 标定——紧凑 IC 的核失配可达 12%

**Mistake**: T6 初版把 N1k 实测的 1.2e-3 失配阈值直接套在自造 N=300 紧凑 IC 上,首跑 ratio=0.12(两个量级差)误报失败;又因 r1(测量)/r2(无环境变量)动力学本应相同但 err 差 6×,一度疑似测量不中立。

**Root cause**: ① 失配幅度强依赖"扰动源落入 member.r_out..cm.r_out 环带的份额"——紧凑团簇(邻居距离~带半径)几乎每个 list 力都被环带截获(frac>1e-2 达 97%),生产 N1k 稀核心仅 0.18%;阈值是 IC 的函数,不是普适常数。② r1≠r2 的能量差来自插桩语句改变编译器向量化/调度→FP 舍入不同→混沌放大;同构建内仍逐位确定(N1k 电池 6 实现位相同可证)。测量本身不改 acc_pert(纯加法累计),中立性成立。

**Fix**: T6 重构为三层:r1 测量+回归带(ratio∈(0.01,0.5), eval>1e6,防结构性退化而非锁定数值);r2/r3 同 IC 跑成员核(设计)与 CM 核(上游一致反事实,PERT_KERNEL_CM=1),各自要求 |dE/E|<0.01、零 dump、零 abort——等效性检查比绝对阈值更具尺度鲁棒性。HTML 报告含指标卡/趋势图/A-B 对照表。

**Prevention rule**: ① 物理量级类验证阈值先在目标 IC 上实测标定,跨 IC 移植阈值前先问"该量是否随密度/尺度变化";② 判别"测量是否中立"不能靠跨构建对比(插桩必改代码布局),要靠同构建 A/B 或代码审查(累计器不回写);③ 阈值语义要明确:回归带(宽松上下界,防结构性破裂)vs 精度阈值(紧上界,防精度退化),混用会产生误报。

### 2026-10-10: 成组历史是混沌量——多步 A/B 靠运气成组使对照失效

**Mistake**: T6 多步版依赖团簇"自然"成组:A/B 运行(r2/r3)在所有输出时刻竟无一带人工粒子的组(成组事件本身是混沌稀有事件,三实现各不相同),被测代码路径根本没运行;r1 的组纯属运气。能量演化图也随之失去意义(另发现 -t 会被步长网格向上取整,-t 0.004 跑了 2 步,单步须 -t 恰为 dt_soft)。

**Root cause**: ① 紧凑 IC 的"大质量组形成"是稀有混沌事件,跨实现不可复现;A/B 等效性检验要求两运行遍历相同构型,多步模拟无法保证。② 参数耦合陷阱:r_search_group ≤ r_in = r-ratio·r_out 有断言;组半径大就得配大 r-ratio(T5 用 0.3 即为此),或压缩三体尺度适配默认 r-ratio。

**Fix**: IC 工程化——中心三体(4+4+3 M☉,a_in=0.0012/a_out=0.008 pc 近心点起始)保证第一步即有带 TT 的组(N_all-N_real=12 恒定);运行恰好 1 个树步(-t 0.00390625 = 自动 dt_soft),舍入无时间被混沌放大 → 三运行复刻同一轨迹。结果:r1(测量开)与 r2(干净)ε_E 逐位相同(2.008576e-5)——测量中立性的直接证明;r3(CM 核)1.78e-5,差 11% = 纯核内效应。14 项检查含每运行的单步与 TT 激活守护(final_time≤0.005、人工粒子≥12)。

**Prevention rule**: ① A/B 类验证必须守护"被测路径确实被运行"(TT 激活/人工粒子计数入检查),否则全绿也是空转;② 消除混沌比较噪声的最强手段是缩短至单步而非增加统计;③ 依赖"自发事件"(成组、并合)的测试 IC 应改为工程化构造(植入目标构型);④ -t 与 dt_soft 网格:结束时间向上补齐整步,精确单步须 -t == dt_soft;⑤ r_search_group/r_in 耦合断言先查 --r-ratio。

### 2026-10-12: HTML f-string 是输出不是代码——改完报告脚本须 grep 生成文本

**Mistake**: T6 参考实现里混入了一段 `from report_common import (...)`,位置在 `build_html` 的三引号 f-string 正中(Table 2 caption 内)。Python 语法完全合法(纯字符串内容),脚本能跑、检查全绿,但重新生成后该代码片段会原样出现在 HTML 报告正文里;由于现存 HTML 是在粘贴前生成的,问题被输出文件掩盖,直到 T1-T5 迁移通读全文件才发现。

**Root cause**: ① 报告脚本的 HTML 以巨型 f-string 形式内嵌,编辑器/语言服务把 import 视为普通文本,不会有任何告警;② 生成的 .html 输出不会被 diff 审查,坏文本只要不触发异常就永久潜伏;③ "脚本可运行 + 检查通过"不等于"报告内容正确"——渲染层没有守护。

**Fix**: 删除串内文本;迁移后用 `grep -n 'report_common import' test/out/*.html` 验证生成物不含源码 token(结果 0 处)。

**Prevention rule**: ① 编辑含巨型 f-string 的报告脚本后,必须重新生成并对生成 HTML 做源码 token 扫描(`grep -E 'import |def |return ' test/out/*.html`),把"渲染层无源码泄漏"当作生成物检查项;② 在 f-string 内粘贴代码片段前先确认光标在字符串外;③ 大段文本改动后 diff 生成的前后两个 HTML,比只看退出码更能发现静默内容损坏。

### 2026-10-12: 静默未执行的 regime——质量加权使有效阈值偏离设计

**Mistake**: T3 设计三 regime:恒成组/成组切换(churn)/永不成组,但从未验证组 census 是否真的按设计发生。实测(Form/End_Ngroup 累计计数器):churn 组(r_group=8e-3,>2×近心距)Form=0——从未成组,一直是纯 Hermite;即三 regime 实际只有两种,中位 run 与 inside_peri 完全同质,检查却"通过"(排序检查在简并数据上靠容差通过)。

**Root cause**: ① 组链接判据质量加权(成员自身质量缩放,与 own-mass changeover 同源):1:10 双星的有效成组阈值≈0.013 pc,远高于按 r_peri 的朴素预期,名义 r_group<阈值即永不成组;② 统一成员判据 grouped=(d<r_crit)&&(apo≤r_crit||κ≥1e-2) 中 form/break 互为逆:两体孤立系统外场为零→κ 分支恒真→一旦成组永不解散;且重组员的加权 r_crit 在任何能成组的 r_group 下都≥apo→周期性切换在结构上不可能(需≥3 体的成员进出,T5 的 churner 即此);③ 无微扰者的组不产生人工粒子,N_all−N_real 恒为 0——人工粒子计数不是组 census 的可靠探测器,Form/End 计数器才是。

**Fix**: runner 新增 `ar_form_ngroup`/`ar_end_ngroup` 度量(解析日志 AR 统计块);中位 run 移到 r_group=0.014(阈值上方,成组后保持)作为质量加权判据守护;三 regime 用 census 检查钉死(0/0、1/0、1/0),§1 明文记录结构不可能性并指向 T5。

**Prevention rule**: ① 依赖某机制"发生"的测试必须先解析日志计数器验证该机制确实执行(census/guard 思想的再次实例);② 非等质量系统的半径类判据先实测有效阈值再设 regime 分组,不要按等质量直觉取值;③ 探测组存在性优先用 Form/End_Ngroup 累计计数器,人工粒子计数仅在有微扰者时可用。

### 2026-10-12: 阈值校准必须用 runner 度量——自写脚本弄反索引

**Mistake**: T1 目标修正时用临时 python 脚本从日志重算各族 ε_E 与斜率来定检查阈值。脚本里把 dt 写成 `2^-(13+si)`(实际应为 `2^-(13-si)`,si 越大 dt 越粗),x 轴反向导致所有斜率符号翻转;又把 hard 族 si05 的值(5.29e-7)当成 si04 参与比值,得出"平台比值 0.79",据此设带 [0.1, 1.9]。正式重跑 ratio=2.0069 立刻 FAIL。

**Root cause**: ① 临时脚本重新实现数据映射(si→dt、族内排序),与 runner 已记录的 `dt_soft` 度量脱节,映射错误无交叉验证;② 阈值校准用了"记忆中的数值"而非当场从 per_run 度量打印的数值;③ 斜率符号翻转本可通过"误差应随 dt 增大而增大→斜率必为正"这一物理直觉当场发现,但没有做符号 sanity check。

**Fix**: 改为以实测为中心设带(expected_ratio=2.0, relative_tolerance=0.9 → [0.2, 3.8]),重跑 12/12 通过;窗口斜率检查(si03–si06)与 Hermite 细端斜率检查均以 runner `dt_soft` 为 x 轴,符号与量级与设计预期一致后才定容差。

**Prevention rule**: ① 校准检查阈值时直接读 runner JSON 里的 `metrics`(含 dt_soft),不要用临时脚本重推映射;② 任何 log-log 斜率计算先做符号 sanity check(截断误差斜率为正、舍入地板斜率≈0);③ 阈值写进场景后先跑一次再收工,"首轮必失败再修"本身说明校准链路绕开了数据源。

### 2026-10-12: BSE 地板掩盖 AR 精度——无 BSE 孪生对照才见真实误差

**Mistake**: T3 分组 run(纯 AR sym_int)能量误差 1.45e-7,与 Hermite 对(4.7e-7)仅差 3.3×,报告据此写"block-step Hermite resolves the pericenter less cleanly than the regularized AR group"——暗示两者是同一类积分误差的对比。用户质疑:纯 AR 对孤立双星不该有这么大误差。

**Root cause**: ① bse IC 的 10 M☉ 恒星在 3.2 Myr 内质量损失/modify 记账给能量预算注入 ~1.45e-7 的演化地板,分组 run 的 AR 积分误差(~4e-12)被完全掩盖;② Hermite 对的 4.7e-7 是真实块步长截断(有无 BSE 逐位相同),恰好高于 BSE 地板,使两个水平看起来"可比";③ 无对照实验时,水平比较隐含假设误差同源。

**Fix**: 无 BSE 孪生对照(plain 家族+plain IC 同参数):分组 run 4.0e-12(dt 细 8×→1.8e-12,随 AR 步长微降),Hermite 对 4.7e-7(与 bse 版逐位一致)。报告 Table 4 caption 改为误差源分解:AR≈4e-12 / 分组水平=bse 演化地板 1.45e-7 / 未分组=真实 Hermite 截断 4.7e-7;水平比值检查注释同步。

**Prevention rule**: ① 跨 run/跨通道的误差水平比较前先做误差源分解(无扰动对照:去演化、去外场等单变量孪生 run);② bse/演化 IC 上读到"平坦误差地板"时,先怀疑演化记账而非积分器;③ 宣称"A 比 B 准"类结论前,确认两者误差同源。

### 2026-10-12: 装好的二进制不能当 bisect 基线

**Mistake**: 用不同时间构建的已安装二进制做回归判定:声称 980e6ad+1799e "干净完成"的 A.log 尾部其实带着与崩溃运行完全相同的 abort(同 t、同栈、同 dump 文件名前缀),当初只看了能量序列没看退出状态;SDAR 回滚测试又因 Makefile 不跟踪 ../SDAR/src 头文件依赖而链接了旧对象,等于没测。据此把崩溃归因于 3848bc8 的 12 行伪粒子改动,并据此写了 handoff note。

**Root cause**: ① 判定"运行干净"必须查 log 尾部的 abort/退出码,不能只看指标序列;② 该崩溃本身是临界数值发散:-O1/-O3+g/加打印即消失,-O3 无 -g 必崩,崩溃时刻还随 --hermite-eta-init 移动(0.169→0.227)——代码生成/浮点细节决定是否触发,任何改变布局的构建差异都会伪装成"源码回归"或"修复";③ PeTar Makefile 的依赖只含 ./src/*.hpp,切换 SDAR checkout 后必须 touch 强制重编译,否则回滚实验无效。

**Prevention rule**: ① 源码归因只能用"同一构建配置下仅还原目标 hunk"的 A/B(本次做法),且 SDAR/FDPS 侧回滚必须强制全量重编译;② "baseline 干净"要有退出码/abort 扫描证据;③ 遇到随优化级别翻转的崩溃先按未初始化/临界数值处理:修复已知未初始化流(本次:soft 粒子 acc0/acc1/pot/time/dt 从 IC 起为 NaN,经 setPtcl/writeBack 双向流动,已在 4 个拷贝点清零),再用运行时参数(eta 等)看崩溃时刻是否移动来区分 UB 与数值发散;④ 已安装二进制的时间戳/VERSION 只能提示,不能证明源码等价。

### 2026-10-13: T2 误差爆炸实为构建状态伪影——A/B 端点须记录二进制 md5

**Mistake**: note §9 据同机 A/B(仅变 SDAR 源码)判定"回归在 63e8308..b51ffa6 链内"——但 A/B 的两个二进制来自同一种(受污染的)构建配置,源码变化自然显示逐位相同;缺 6020bfc 端点(API 不兼容被当作无法测试)。真因:产出 7.98e-3 的 B1 二进制构建于二分密集期(-O1/-O3-g/插桩 configure 轮换),autoconf 的 config.status 会跨裸 ./configure 继承旧参数,B1 的实际编译标志不可复原。

**Root cause(机制)**: §9 自己观测到每次环带穿越注入 ~1e-2 误差且下一轨道基本相消(包络 2700× 摆动)——可观测量是大幅抵消后的残差;FMA/收缩类代码生成差异决定残差停在 1e-7 还是 1e-3~1e-2 注入水平。6020bfc+no-op shim 端点(补上缺失基线,当前 PeTar 无 MONOPOLE 定义故旧分支未激活)与 2c3dd3e 在同一构建配置下给出同一 2.748237e-07;全 T2 重跑粗半段逐位=桌面基线。另:checkout 带 shim 未提交改动会静默 Aborting(输出被 tail 吞掉),后续构建仍用旧 checkout——A/B 标签必须以构建后 grep/md5 验证。

**Prevention rule**: ① 抵消型误差(逐穿越注入+轨道间相消)体制下,误差"水平"是构建敏感量——跨二进制比较水平前先记录双方 md5+configure 版本戳;② 二分/插桩会话后,裸 ./configure 不重置参数,产数前显式重配目标选项;③ API 不兼容不是 A/B 终点的豁免——写 no-op shim 补端点;④ git checkout 失败(Aborting)可能被管道吞掉:多步验证链中每步检查分支/版本(git branch --show-current、grep 特征代码、md5sum)后再贴标签。

### 2026-10-13: 追加污染伪装成 schema 错配——工作目录 setup 必须先清

**Mistake**: T4 重跑在度量提取阶段报"binary file size not aligned with dtype itemsize (1168), remaining 80",一度按"writer/reader schema 漂移"排查(对比 src/status.hpp 与 tools/analysis 列数)。实测解码:文件=头段 126224 B(4 月旧布局,784 B/记录) + 尾段 188048 B=161×1168 B(当日干净段,与 reader 期望完全一致)——reader 没错,纯粹是 PeTar status 以 Append 模式打开、T4 setup 只 `mkdir -p` 不清理,4 月陈旧输出与今日输出追加混杂(314272=269×1168+80 正是报错的 remaining)。另:runner 崩溃后 $REPORT 未重写,报告脚本读到旧 JSON 里旧绝对路径 → 二次 FileNotFoundError,加剧"多 bug"错觉。T5/T6 同样不清理,只是本机首跑目录干净才没踩。

**Root cause**: ① PeTar status/esc/事件文件全部 Append 打开,工作目录跨管线调用存活;② 场景 setup_commands 只建目录不清产物;③ 二进制布局确实随版本变过(784→1168),使混杂段的错位表象酷似 schema 回归;④ 读回崩溃点在提取阶段,run 未完成 → 报告 JSON 陈旧,错误沿管线级联。

**Fix**: 四个场景(T4/T4o/T5/T6)setup_commands 首条改为 `rm -rf <workdir> && mkdir -p <workdir>`;顺带修复 T4o 控制组漏 `-s bse`(其运行用 `-b 1`,IC 必须带恒星演化列)。重跑 T4:五模式全跑完、10/10 检查评估。

**Prevention rule**: ① 验证场景 setup 一律先清工作目录(生成物目录 rm -rf 重建),Append 类输出的跨调用污染是必然而非偶然;② 二进制读回 size/dtype 不对齐时,先扫文件里多个 t=0 头/混合记录步长判断"多段追加",再怀疑读写 schema;③ runner 中途崩溃后,下游报告脚本的输入 JSON 是陈旧的——先看 mtime 再当新数据用。

### 2026-10-13: 小结合能系统上的比值阈值被账务地板放大

**Mistake**: m1_reference_energy_bound 沿用 Error/Total 比值阈值 1e-8,在 T4 层级三体 IC(|E_tot|=1.7e-4)上必然失败:实测分解 AR 瞬时 |Error|max=2.4e-10、Error_cum 终值 5.9e-9(SDAR 参考质量极佳),2.4e-10/1.7e-4=1.4e-6 纯属归一化;m2/m3(Hermite 通道)同压 1.38e-6——整个硬通道家族的比值指标都退化到 BSE 风质量损失账务地板,通道间差异被完全掩盖。

**Root cause**: ① 比值阈值的隐含假设是 |E_tot| 为 O(1) 量纲尺度;层级/弱束缚系统结合能小,同一绝对地板读出完全不同的比值;② BSE 每次恒星演化同步注入 ~1e-13-2.4e-10 绝对账务残差(T3 教训的推广:地板是绝对量,比值表现随 IC 漂移);③ 检查校准未做误差源分解。

**Fix**: 判据改为 `regex_floats` 提取终值 Error_cum(绝对累计),阈值 1e-7(实测 5.9e-9,17× 裕度,远低于被比较模式);检查 comment 与 README 记录分解依据。重跑 10/10。

**Prevention rule**: ① 弱束缚/层级 IC 的能量误差检查用绝对 Error 或 Error_cum,或以特征能量尺度(GM²/a)归一,不用 |E_tot|;② 比值阈值校准前先分解:瞬时 Error、Error_cum、Modify 项各自量级(本例一行 pandas 即分辨);③ 跨模式比较若各模式比值相同,先怀疑共同地板(BSE 账务/舍入)再解读为物理一致性。

### 2026-10-16: 功能层停跑一周即漂移——hard 链变更后必跑 functional

**Mistake**: functional 层 10-10 后未随 hard 链变更(5765150/8df337b/3848bc8)运行,10-16 重跑时暴露三个漂移:① std 系家族停留在 1823e_466e(含 09-28 已改为 ds 缩减的 negative-dt abort),全用例 t=0 崩溃,abort 消息在当前源码 grep 不到——先别当源码 bug,查 Build 横幅/溯源戳;② `petar.get.object.snap` 输出自 7fd1e88 起带快照类型后缀(`object.1.origin`),期望产物 `object.1` 失配 → 用例 fail,且旧读回路径 `object.1` 不存在时 `add_check` 静默跳过 = 双重失效;③ group 文件读回 glob `{prefix}.group.n*` 漏了实际的 rank 段(`[prefix].group.[rank].n[N]`),该检查自加入起从未执行过。

**Root cause**: 测试层与代码/工具层没有同步节奏;产物名断言与"文件存在才检查"的读回设计让改名退化为静默跳过而非显式失败;glob 模式没对照真实文件名验证过。

**Prevention rule**: ① hard 链/工具命名类提交后必须跑一次 functional 层(它是漂移探测器);② 关键产物断言用精确名(现在含后缀),读回检查对"应存在"的文件用显式存在性断言而非 glob-then-skip;③ glob 模式引入时用一次真实产物 `ls` 验证;④ 遇到源码中 grep 不到的报错消息,先比对二进制溯源戳(Build 横幅)再定位代码;⑤ 同日二次教训:group 文件 glob 按帮助文本写了 rank 段(`.group.*.n*`),实际单 rank 运行省略该段(`data.group.n2`),兼容形式为 `[prefix].group[.rank].n[N]`——帮助文本与代码注释都可能是过时快照,glob/正则以 `ls` 实测为准;⑥ 工具行为事实:`petar.group.dedup` 的布局校验需 ≥50 条记录(冒烟按记录数门控跳过小文件),`petar.<family>.format.transfer` 默认按 ASCII→BINARY 读,二进制快照必须传 `-b`。

### 2026-10-16: 全绿但图是空的——报告渲染路径也要存在性守护

**Mistake**: T4 报告 19/19 检查全绿、控制组对比表(Table 6)有数据,但控制组 6 张图一直是空白(HTML 里 0 个 svg)。排查发现:`build_orbit_figure_section` 按 MODE_ORDER 基名(m1_pure_sdar_ref)查 series 标签,而控制组 run id 带 `_o15` 后缀 → 全部曲线查不到被过滤,`svg_curves_plot` 对空曲线列表返回空串——渲染层静默吞掉,检查层无感知。该 bug 自 4 月 paper-style 重设计起就存在,因控制组此后从未重跑而一直潜伏,直到本次合并单 JSON 重跑才暴露。

**Root cause**: ① 报告检查只评估数值检查,不守护"图非空"(渲染路径的存在性守护缺失);② 空曲线早退返回空串而非报错;③ 序列键(run_id 含后缀)与图形键(mode 基名)两套命名未做归一(normalize_mode_id 已存在却只用于表格);④ 控制组长年不跑 = 无执行即无验证。

**Fix**: 控制组 series 构建前将 run_id 临时映射到 mode 基名;外层守护:生成后断言 svg 计数/图题数符合预期(人工验证 12 svg + 6 标题)。

**Prevention rule**: ① 报告脚本对"应渲染 N 张图/表"做存在性断言(计数入验证),防止静默空白;② 空 curves 的绘图函数应报错或至少打印警告,不返回空串;③ 同一实体在数据层(run_id)与展示层(mode)有两套键时,入口处统一归一;④ 场景重命名/合并后必须完整重跑一次含控制组在内的全部路径,再信任全绿。

### 2026-10-16: r2>0 断言先查 IC 重合再疑中断簿记；未提交用例不构成回归

**Mistake**: 为 merger/dsm 触发 interrupt 写的 collision IC 把双曲对放在 rows[0]/rows[1] 但锚定在 rows[3] 的位置——锚星未被替换,与对质心共位,首步即触发 SDAR `calcOneGroupMemberAccJerkNB` 的 `(r2>0.0)` 断言(`hermite_integrator.h:1170`)。错误归因链:断言在 SDAR/Hermite 源码 → 判为"当前代码回归" → 圈定 f14606f→5765150 回归窗口 → 写转交 plan,交接 note 据此立了 interrupt 簿记假设;后续"固定种子对照实验"14/14 全部 abort,又引出"非确定性触发"的错误方向。hard.debug 重放定案:失败簇仅 3 粒子(碰撞对+锚星),碰撞中断从未执行,真因是 make_ic.py 新增(未提交)的 `functional_mcluster_collision_smoke`;另一 session 的修复(替换锚星行自身 + 生成器零距守卫)后 merger/dsm 用例全绿。

**Root cause**: 断言行为本身正确(共位粒子本就非法);错在 IC 生成器:双曲对锚定在 `rows[3]` 位置但没删该星,等质量对称偏移使对 c.m. 恰为锚星位置(dist2==0.0 实测)——t=0 对刚成组、锚星保持 single,组 c.m. 预测子与锚星逐位重合 → 邻居扫描 r2==0 中止。放大器:① 归因时只查代码谱系没查输入,注入体与背景星的空间关系从未验证;② 交接 note 的症状归因("发生在碰撞中断触发时刻")是从 abort 时刻反推的假设,未经 dump 重放验证;③ 对照实验按预设 grep 信号('Assertion')分类失败,没读日志尾部原文——实际是 `Error: option rand-seed is not defined!`(merger/dsm 家族未编译随机管理器,启动即退出),无 --rand-seed 的时间种子运行 3/3 通过,与修复后状态一致;④ 全新未提交用例的失败被当成既有路径回归,回归窗口与 bse 对照的推理全部建立在错误前提上(bse 过是因为用不同 IC,不是中断路径更健壮)。早先一章虽已指向 IC 生成器,但"回归窗口"论断仍建立在未提交用例这一错误前提上。

**Prevention rule**: ① 断言/崩溃归因代码前先验证输入 IC:生成器内建零距守卫(任意两粒子距离==0 即 raise),把非法 IC 在生成层挡死;② IC 注入体(碰撞对/多体)生成后断言 min pairwise dist2>0,重合在 IC 期暴露;③ `r2>0` 断言类 t≈0 abort,先 hard.debug 重放 + 检查 IC 是否存在 dist2==0 的重合粒子,再疑积分器/中断簿记;④ 症状描述中的"发生在 X 时刻"是假设不是证据,立案前先重放确认真实触发点;⑤ 用例失败先 `git status` 测试资产——未提交的新用例没有绿色基线,不构成回归,禁止据此开 bisect 窗口;⑥ "回归窗口"论断需要交叉证据(旧代码+新 IC 失败,或新代码+旧 IC 通过)才能成立,单侧复现不够;⑦ 每次对照实验先读 abort 日志尾部原文再归类失败,不按预设信号分类;⑧ 家族专属选项(--rand-seed 等仅恒星演化家族编译)做跨家族实验前先确认该二进制支持。

**Ruled out**:
- 当前代码回归(f14606f→5765150 窗口)/ interrupt 簿记回归 — hard.debug 重放定案:失败簇仅 3 粒子(碰撞对+锚星),t=0 对刚成组、锚星保持 single,组 c.m. 预测子与锚星逐位重合 → 邻居扫描 r2==0 中止;碰撞中断从未执行;真因是 make_ic.py 新增(未提交)的 `functional_mcluster_collision_smoke`。
- 非确定性触发(固定种子对照 14/14 abort)— 实际是 `Error: option rand-seed is not defined!`(merger/dsm 家族未编译随机管理器,启动即退出),日志尾部一行就能看清;无 --rand-seed 的时间种子运行 3/3 通过。
- bse 对照通过说明中断路径更健壮 — bse 过是因为用不同 IC,不是中断路径更健壮。
- 积分器缺陷(`calcOneGroupMemberAccJerkNB`/SDAR)— 断言行为本身正确(共位粒子本就非法)。

**Sources**: merged from the entries of 2026-10-16, 2026-10-16 (pre-split lines 396–405, 424–431; originals kept in git history before commit 6bd0ac7).

### 2026-10-17: 功能冒烟 IC 按模式的并合通道分流；碰撞对须预标记为成员对

**Mistake**: functional 全部 mode 共用 `functional_mcluster_dual_merge_smoke` IC,其注入的三条 BSE 目标双星(44+59、121+124、19+24 Msun,周期 1e-8 Myr 量级,semi≈1e-6 pc≈恒星接触尺度)只在 bse 模式下按设计于首次 interrupt 并合;std/gasdrag 等模式无并合通道,AR 只能靠 slowdown 硬啃,当前代码下(n81 群组高扰动,`pert_in`~1e19)slowdown 无法介入,t≈8.8 起进入 Step_count=1e6 的死循环(过期二进制时代则表现为 t=0 的 negative-dt abort,见 [Validation & Debugging Method] 2026-10-16「功能层停跑一周即漂移——hard 链变更后必跑 functional」)——同一 IC 在不同模式下从"冒烟"变成"酷刑测试";functional IC 现按并合通道分流:纯 Plummer(默认)/ +碰撞对(merger/dsm)/ dual-merge(仅 bse 系)。分流后给 no-SE 系 IC 加初生双星,merger 卡死;回退无双星 + `-b 0` 仍卡死;中途一度结论"dsm(DISK_STAR_MERGER)不受影响"——基于陈旧日志,随后全量运行 dsm 同样卡死 20+ 分钟,双重纠正。进程在 t=0 写 dump_interrupt 后静默无限循环(无断言无输出,CPU 满载、日志行数停滞),只能靠 CPU 时间+日志行数停滞发现;冒烟 IC 须把碰撞对写成文件前两行 + `-b 1`。

**Root cause**: 接触双星没有恒星演化并合出口时是永久数值病态源,能否通过取决于 slowdown 的偶然介入而非确定性保障——分层判定:并合通道 = {BSE 系→interrupt 并合;merger/dsm→碰撞半径判定;std/外部场→无}。卡死的真因:interrupt 写 dump 后 modify_return=2 触发重试,未标记对经动态成组进入 interrupt 路径后重试永不收敛;标记成员对路径完整可用——触发条件始终是"标记状态"而非"双星存在性"或"interrupt 变体"。早先误判之处:"dsm 同 IC 正常"读的是被杀运行前一轮的陈旧日志(该轮死在 merger,dsm 未跑),"merger 时代通过"靠 `-b 4` 恰好把碰撞对标记为成员对 #2 的副作用。

**Prevention rule**: ① 功能冒烟 IC 按模式的并合通道分流,接触/超紧凑注入只给有并合出口的模式;② 需要触发 interrupt 记录的无演化模式用双曲碰撞对(pericenter ≪ 碰撞半径,立即触发立即并合),不留存续病态源;③ collision-pair 冒烟 IC 把对写成文件前两行(成员对约定)并配 `-b 1`,merger 与 dsm 一致;④ 新 mode 入矩阵时先问"该 IC 的每个注入体在本模式下最终去向是什么";⑤ "以前通过"的配置要弄清通过的机制(-b 标记副作用),否则改参数时会把靠副作用支撑的通过误当默认正确;⑥ 结论"某用例通过"前核对该日志的时间戳/本轮是否真的跑到该用例子集运行被杀时,后续用例的旧日志原样留存,极易当成本轮结果;⑦ 长跑冒烟必须有外层 timeout 与 per-step wall-clock 上限,零输出死循环靠人肉 20 分钟才发现太迟。

**Ruled out**:
- dsm(DISK_STAR_MERGER)不受影响 — 基于陈旧日志:读的是被杀运行前一轮的日志(该轮死在 merger,dsm 未跑);全量运行 dsm 同样卡死 20+ 分钟。
- 触发条件是"双星存在性"或"interrupt 变体" — 回退无双星 + `-b 0` 仍卡死;触发条件始终是"标记状态"。
- "merger 时代通过"证明配置正确 — 靠 `-b 4` 恰好把碰撞对标记为成员对 #2 的副作用。
- dual-merge IC 可作全局默认 — 接触双星无并合出口时能否通过取决于 slowdown 的偶然介入而非确定性保障(早期版本侥幸通过)。

**Sources**: merged from the entries of 2026-10-16, 2026-10-17 (pre-split lines 380–387, 406–413; originals kept in git history before commit 6bd0ac7).

### 2026-10-24: runner `--dry-run` 会重写 petar 符号链接

**Mistake**: T9 首跑在 `--scenario` 模式下 auto-detect 到 `petar.mpi.omp.avx512.64b.kdkdk4`（非 bse 家族），读 BSE 列即失败；此前一次 `--dry-run` 已把符号链接重指到 kdkdk4。

**Root cause**: `_detect_petar_binary()` 设计上"优先 KDKDK4 变体"，经 `petar.select --require kdkdk4` 探测——而 petar.select 有重写符号链接的副作用；dry-run 并非无副作用，`--scenario` 的默认变量按 `command -v petar` 解析，可能拿到错误家族。

**Prevention rule**: ① 特定家族场景一律显式 `--var petar_bin_switch=<binary>`（选好之后）或直接用报告脚本 `--run` 入口（内部 `select_or_install_petar` 按家族解析并传 var）；② dry-run 之后要真跑，先 `petar.select` 回目标家族；③ dry-run 重指链接是运行器已知副作用，报告命令前检查 `(binary ...)` 行打印的家族；④ 共享 `~/bin/petar` 符号链接在多会话并行时是竞态点——2026-11-06 功能矩阵驱动跑中途被并行修复会话的 select/build 换了家族，bse restart 报 `Cannot open file data.par.galpy`、galpy 读 IC 报列数不匹配，均为伪失败（单独重跑全过）；矩阵/批量验证要么确认无并行会话活动（查 `petar` 符号链接 mtime + `pgrep` 构建/选择进程），要么容忍并复跑可疑用例。

### 2026-10-24: 近抛物线 TDE 测试 IC——ν 按目标 r0 反解，R_ref 用实际 ZAMS 半径

**Mistake**: 双曲 TDE IC 初版按 `(|a|=0.05pc, ν=-0.75·f_inf)` 参数化，实际 r0 只有 0.04 AU（≈6.8 r_p），初速 ~200 km/s，成组前轨道已破坏（logged semi 偏 9 倍、事件提前）；β 设计初用作者 CSV 的 R_star=1.9965 Rsun（t=183 Myr 中途 MS 值），而 BSE Z=0.02 的 ZAMS 是 1.7543 Rsun，β 全网格整体偏移 12%。

**Root cause**: 近抛物线轨道 p≈2 r_p 极小，r(ν) 从 r_p 到渐近线跨度无界，固定 ν 分数 ≠ 固定 r0；恒星半径随龄演化，ZAMS 值与文献中途值不可混用。

**Prevention rule**: ① 双曲 TDE IC 按 (v_inf, r0) 参数化、ν 从 r(ν)=r0 反解（r0~100 AU 即"远"，v~20 km/s 可被 dt_soft 分辨，触发时刻可解析预测）；② β 网格的 R_ref 取所用金属度下 BSE 的 ZAMS 半径（一次短跑的事件记录即可反读），报告侧再用 logged 半径重算 β 自洽；③ 触发时刻/t_peri 核对用 Barker 方程，小心 G 的单位（AU³/yr²=39.48，不是 day² 的 2.96e-4——本会话因此误判实现有 bug）。

### 2026-10-29: 测试用 Kepler 态生成器混用偏近点角与真近点角

**Mistake**: PM 单测 5000 随机轨道中偶发 NaN,先后三轮错误假设:等质量分支读未初始化 getMember、particleToOrbit 未设聚合场、generateBinaryTree 路径差异——多轮插桩后才打印 failing trial 的轨道根数:semi=−0.0023,ecc=1.04,未束缚;生成器公式本身才是 bug。

**Root cause**: ① 位置与速度公式取自不同教材形式(位置是 E-异常形式,速度是 f-异常形式),混用产生能量不自洽状态,部分样本 e>1;② β=√((1−e²)/4) 对 e>1 静默 NaN;③ 调试顺序按"最近改动"(生产路径重构)而非"数据本身"(先打印根数)。

**Prevention rule**: ① 测试里生成 Kepler 态后立即用分解(`particleToOrbit`)断言 semi>0 && ecc<1——一个便宜不变量把生成器 bug 钉死在第一现场;② NaN 守卫(isfinite+exit)必须保留,防止 NaN==NaN 空洞通过;③ 数值 NaN 类 bug 先打印最小复现的全部根数/中间量,再怀疑代码路径。

### 2026-10-30: 快速验证别手造 IC——直接复用 functional 矩阵的 IC 与 init 参数

**Mistake**: 验证 data.meta 写出时手写 20 体 IC 跑 bse 族：先因缺 r_search/id/group_data 列在读入即崩，改用 `petar.init` 默认参数仍缺恒星演化列，凑齐列后又因 IC 物理不合理在 SDAR 自适应步长（adaptive ds below time resolution）处 abort——三轮排障全部与被验证的改动无关，浪费整轮时间。

**Root cause**: bse 族 IC 需要 `petar.init -s bse -v <scale>` 补齐 SE 列，且任意手造质量/位置分布可能触发真实物理失败；functional 矩阵（test/functional/functional_matrix.json）每 case 的 `ic_case`（make_ic.py）+ `init_args` + `run_args` 是现成的已验证组合。

**Prevention rule**: 求解器侧改动的快速验证，优先复用 functional 矩阵的 IC 生成与 init/run 参数（或直接拷 `test/out/functional_<case>/ic.raw` + 矩阵 init_args 重跑）；手造 IC 只用于纯工具链（petar.init/reader）验证，不当求解器输入。

### 2026-11-06: 单元素成员测试一律写 ('x',) 元组；报错排查用用户原始命令复现

**Mistake**: bse-agama 报 meta=35/structure=37,错误地让用户去删一个**正确**的 data.meta(删了也不会好),而用户原始命令里根本没有 `--spin-1d`(有 `-s ascii`)。第一轮把触发归因为"用户传了 --spin-1d",并用自造的 `--spin-1d` 最小命令"复现成功",反而强化了错误假设;真正根因是 `elif opt in ('--spin-1d')` 括号内无逗号——是**字符串**而非元组,`in` 退化为子串匹配,`'-s'` 恰为 `'--spin-1d'` 的子串,任何 `-s`(snapshot-format)都会注入 `spin_3d=False` 并短路真正的 `-s` 处理器(snapshot_format 丢失)。tools 全量排查同型 102 处(data_process 7、movie 83、external_pot_movie 10、get_object_snapshot 2),多数被更早分支遮挡而"侥幸正确",唯一有害碰撞即 `-s`,已全部改为单元素元组 `('x',)`。functional 与 selftest 均未拦截:schema 检查只走"正确旗标/无旗标"路径,wrong-sidecar-rejected 只断言 ValueError 类型——误归因消息同样是 ValueError,测试照样绿。

**Root cause**: ① Python 单元素括号是字符串不是元组,`in` 对字符串做子串匹配——静态无告警、运行不报错;② 校验把三个事实源(sidecar、显式 kwargs、结构)合并成一份再比对(`_verifySidecarAgainstStructure` 用合并后的 kwargs 实例化布局),丢失归因信息,矛盾时一律报"data.meta disagrees...(sidecar 来自别的运行)";③ 测试把"报错存在"当验收,没把"报错归因"当被测行为,错误路径覆盖只想到"缺失/错误输入",没想到"矛盾显式输入"。早先一章误归因之处:归因修复(显式矛盾点名 spin_3d=False)恰好把真凶暴露在错误消息里,但第一轮没有拿到用户原始命令——**报错排查必须以用户原始命令复现,不能以自造的最小命令代替**。

**Prevention rule**: ① 单元素成员测试一律写 `('x',)`;提交前 grep `in ('[^',]*')` 清零;② 排查用户报错第一步是拿到并原样运行用户命令;③ CLI 每个选项至少被一次测试真实解析过——全局 lagr 变体已加 `-s binary`,任何 case 都会钉住 `-s` 解析路径;④ 多事实源校验必须逐源诊断:sidecar 单独 vs 结构、显式单独 vs 结构,分别给消息(已修:显式矛盾点名参数与旗标,sidecar 一致时不再被冤枉);⑤ 结构比对须用全体候选形状而非 matches[0](别名时正确 sidecar 不得被误拒);⑥ 诊断类错误(selftest)断言消息前缀+点名内容,不能只断言异常类型;⑦ 用户可传的每个兼容旗标(--spin-1d 这类 legacy 开关)至少配一条"与新数据矛盾"的错误路径检查。

**Ruled out**:
- 用户在 3D-spin 数据上误传 `--spin-1d`(spin_3d=False 经 setdefault 存活)— 拿到用户原始命令(无 --spin-1d,有 `-s ascii`)复现后插桩发现是 `opt in ('--spin-1d')` 缺逗号,与用户用法无关。
- sidecar 来自别的运行(data.meta 错误,删掉即可)— 错误地让用户去删一个**正确**的 data.meta(删了也不会好)。

**Sources**: merged from the entries of 2026-11-06, 2026-11-06 (pre-split lines 1544–1551, 1552–1559; originals kept in git history before commit 6bd0ac7).

### 2026-11-21: h4 日志是 append 模式——跨构建比对前先数行数/查整倍尺寸

**Mistake**: 复现 bseEmp+galpy+gasdrag 生产断言（`ar_interaction.hpp:1550` tphys 断言，根因见 2026-11-21 交接）时，为验证"当前 SDAR 修改是否影响结果"而比对 h4 日志 md5：同一目录跑了 1 次普通 replay + 3 次 gdb 会话后文件变成 4×19951197 字节/1596 行，与参考单轮日志（399 行）"处处不同"且 Hermite 计数列 123≠128，一度误判"SDAR 482e↔485e+dirty 轨迹发散"；按轮拆分比对后，两版构建首轮 399 行逐位一致，差异全是拼接伪影。

**Root cause**: hard_debug 的 `<dump>_h4_<n>_<g>.log` 以 append 打开，进程 abort 不截断文件，同目录每次运行（含 gdb batch 会话）追加一整轮或半轮；计数列每轮重置，整文件 md5/逐行 diff 不分轮必误读。另：参考日志（产线机器 Intel MPI/gcc-14 工具链重放）与本地构建仅在计数列（123 vs 128）不同——跨工具链计数路径差异，不是 SDAR 版本影响。

**Prevention rule**: ① 跨构建/版本比对 h4 日志前先 `wc -l -c`，尺寸不是单轮整倍即换干净目录重放单轮再比；② gdb 调试会话也应在干净目录跑；③ 判定"SDAR/依赖版本是否影响轨迹"以单轮逐位一致为准，先排除轮次拼接再归因版本。

### 2026-11-21: bseEmp hard.debug 重放需 ./ffgeneva 在 CWD——相对路径

**Mistake**: 在 scratch 目录首次 `-m 2` 静态读回即 `empfuncs.cpp:369: Assertion 'fp' failed` 中止，一度以为构建缺数据文件。

**Root cause**: EMP 轨迹插值数据以 `./ffgeneva/metal*.dat` 相对 **CWD** 打开（`bse-interface/bseEmp/emptrack/empfuncs.cpp` `setMetallicityInterpolation`），与仓库/二进制位置无关；par 文件不记录该路径，scratch 目录缺 `ffgeneva/` 即裸 assert。

**Prevention rule**: bseEmp（trackmode=2）/ffbonn（=1）的 hard.debug 重放与生产 restart 目录迁移，必须在工作目录放 `ffgeneva/`（或 `ffbonn/`）软链/副本；dump 源目录常已带一份，拷 par 时一并链接。

### 2026-12-30: T3 管线对陈旧工作目录累加事件文件——普查数字先查目录

**Mistake**: item-3 go/no-go 用现成 `--pipeline t3` 跑 T3，能量指标 10/10 PASS 但普查严重超报（首次运行外 14 / 间 1664 / **break 1651**，状态行数异常），与 README 记录的 ~110/113 不符。

**Root cause**: `test/validation` 的 T3 场景只 `mkdir -p test/out/work/t3`（不清理），且 `-a 0` 不截断 group/status 事件文件——每次运行都在追加；`test/out/work/t3` 在首跑前已有 13 页早期战役的陈旧状态文件。能量检查解析的是本次运行的 stdout 行，所以不受影响。

**Prevention rule**: 跑 T3 普查前清空 `test/out/work/t3`（或复制场景指向全新目录——本次 `t3_clean_workdir.json` 做法，干净目录 10/10、break 113）；break/between-form 计数远超 README 文档值时，先怀疑陈旧工作目录而不是回归（管线加清理是待办小修）。
