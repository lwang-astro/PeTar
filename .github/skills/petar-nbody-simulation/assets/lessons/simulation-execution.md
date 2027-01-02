# Lessons — Simulation Execution

> Incident records (IC generation and conversion, CLI usage, launch/MPI/site environment, runtime behaviour of external potentials). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-06-30: r-ratio 分析反了 r_in 的变化方向

**Mistake**: 用户请求 `--r-ratio 0.5` 与默认 0.1 对比，初步分析时直觉认为 r-ratio 增大 → r_in 减小（转换区变窄）→ 更少系统进入 SDAR。实际上 r_in = r_out × r_ratio，且 r_out 也会因 auto 调整而改变。最终 r_in 从 0.000838 pc 增大到 0.00532 pc（6.4×），**更多**系统进入 SDAR，含一个 4 体层次系统中的极紧双星导致 large step dump。

**Root cause**: 仅凭 r_ratio 数值直觉判断，没有先计算 r_in 绝对值再下结论。也没有注意到 r_out 会随 r_ratio 变化而 auto 调整。

**Prevention rule**: 分析 `--r-ratio` 或 `-r` 对 SDAR/Hermite 划分的影响时，必须先从 `data.par` 或运行输出中提取 r_out 和 r_ratio 的数值，**显式计算 r_in = r_out × r_ratio**，再对比 baseline 的 r_in 值。不要仅凭 r_ratio 比值做推断。

### 2026-06-30: Silent defaults for physics-defining IC parameters
**Mistake**: When user requested a Plummer N=500 cluster without specifying half-mass radius, virial ratio, IMF, mass range, or tidal filling, the agent silently used mcluster defaults (Rh=0.8 pc, Q=0.5, Kroupa IMF, 0.08–150 Msun) without asking — violating reproducibility and potentially producing unintended physics.
**Root cause**: The SKILL.md "Star-Cluster Generation Inputs" checklist was too brief (5 items) and did not enumerate all parameters that must be confirmed. The agent interpreted "do not proceed until the IC parameter set is complete" as satisfied by the 5 listed items, ignoring unlisted parameters.
**Prevention rule**: The definitive checklist in SKILL.md must enumerate every mcluster parameter that affects the initial physical state. Agents must iterate through all applicable rows and ask for any missing value. A "not safe to default" classification must be applied to Rh, Q, IMF, mass range, and COM phase-space.

### 2026-07-01: r-ratio 增大使总模拟时间增加而非减少

**Mistake**: 在 N=1000 无星族演化的 Plummer 星团中，增大 `--r-ratio` 从 0.1 到 0.5 使 `r_in` 扩大 2.5 倍（0.00335 → 0.00844）。直观上 dt_tree 可随之增大（s/r_in 从 0.29 到 0.46），每 Myr 步数减少到 1/4（1024 → 256）。但每步 wallclock 从 0.006 s 暴涨到 0.072 s（12 倍），导致总耗时反而增加约 3 倍（6.1 → 18.5 s/Myr）。

**Root cause**: `r-ratio` 增大使更多粒子落入 changeover 区域（r_in ~ r < r_out），这些粒子需要用 Hermite 直接积分和 group 搜索，每步计算量大幅增加。find.dt 的早期性能评估（data2 仅需 1.38 s/Myr）严重低估了实际开销，因为早期双星尚未形成、硬积分成本低。

**Prevention rule**: 评估 `--r-ratio` 对性能的影响时，不能只看步数减少。必须同时考虑：
1. `r_in = r_out × r_ratio` 的绝对值变化
2. 每步 wallclock 的变化趋势（从实际运行的 timing profile 提取）
3. find.dt 的早期评估可能严重低估长时间模拟的硬积分成本
4. 总耗时 ≈ (每 Myr 步数) × (每步 wallclock)，两者可能反向变化

### 2026-09-13: SDAR integrator lessons moved

*(The four 2026-09-13 SDAR entries — getH evaluator mismatch, cross-build-flag step
comparisons, sorted-cck assumptions, ds-floor landing kills — moved to
`SDAR/.github/skills/sdar-fewbody-integration/assets/lessons-learned.md`.)*

### 2026-09-14: petar.init `-f` 参数顺序写反，覆盖原初条件文件

**Mistake**: 运行 `petar.init -v kms2pcmyr -s merger --radius 1e-5 -f N100_b0.5.txt input` 时，本意是将 `N100_b0.5.txt`（mcluster 输出）转换为 PeTar 输入文件 `input`，但 `-f` 指定的是**输出文件**，位置参数 `input` 才是输入文件。结果把 PeTar 格式的数据写回了 `N100_b0.5.txt`，覆盖了原始初始条件；后续重新跑模拟时只能从被污染的文件读取，导致粒子数错误（N=1）和一系列格式断言失败。

**Root cause**: 误以为 `-f` 是输入文件参数，与常见工具（如 `mcluster -o`）的语义混淆，也没有在运行后核对 `petar.init` 的提示语 `Transfer "..." to PeTar input data file "..."`。

**Prevention rule**:
1. `petar.init -f <output> <input>`：`-f` 永远是**输出**（PeTar 输入快照），位置参数是**输入**（原始粒子表）。
2. 执行后必须核对提示语 `Transfer "<input>" to PeTar input data file "<output>"` 是否符合预期。
3. 对原始 IC 文件做只读保护：用 `chmod -w <raw_ic>` 或保留一个 `.orig` 备份，防止误覆盖。

### 2026-09-17: mcluster 默认输出 `test.txt` 带表头，被 `petar.init` 吞成幽灵粒子

**Mistake**: 用 mcluster 默认输出生成 N=500 IC，`petar.init` 报 `Skip rows: 0`，把 `#` 表头行解析成零质量、位于原点的粒子——快照变成 N=501，平均质量被稀释。

**Root cause**: `-C` 决定输出格式：`-C 5` 给无表头的 `test.dat.10`，默认给带表头的 `test.txt`。SKILL.md 只记了 `-u`，`-C` 语义仅存在于 sample 脚本注释。

**Prevention rule**: 星团 IC 一律 `-C 5`；转换后核对 `head -1 input` 的第二个字段等于请求粒子数（实测 `-N 10` 默认 → `0 11 0`，`-C 5` → `0 10 0`）。`Skip rows: 0` 两种情况都打印，不是判据。

### 2026-09-17: `petar.find.dt` 漏 `-a "-u 1"` → 以 G=1 解读物理单位 IC

**Mistake**: 对 `-u 1` 快照运行 `petar.find.dt -i 1 input` 而 `-a` 未带 `-u 1`，自引力被放大 ~222 倍、集群假坍缩、group 爆炸（N_all=1520），最终以 `neighbor address list full` 崩溃——错误信息完全不指向单位。

**Root cause**: `petar.find.dt` 会真实启动 solver，`-a` 内一切均按生产参数解释；但 SKILL.md 的示例只举 `--galpy-set`/`-b` 等场景选项，把 `-u` 衬成可省项。

**Prevention rule**: `-a` 须复述单位模式与全部单位定义选项（`petar.find.dt -a "-u 1 <scenario-opts>" -i 1 input`）。遇 `neighbor address list full` 先核对 `-u`/`-G` 与 IC 量级（virial 平衡下 K ≈ |U|/2），再怀疑树/精度参数。

### 2026-09-17: 小 N 用多线程反而更慢——线程数须随 N 缩放

**Mistake**: N=500、t=2 Myr 给 8 线程，比单线程慢 66%（1.88 s vs 1.13 s；4 线程已慢 19%）；`petar.find.dt -o 8` 同样被并行开销拖长。

**Root cause**: 域分解/树构建/barrier 的每步开销与 N 无关，力的计算量才随 N 增长；N~500 时前者压倒后者。SKILL.md 只问“用几线程”而无缩放指引，双方只能“选个好看的数字”。

**Prevention rule**: 按 N 缩放（≲10³ → 1 线程；~10⁴ → 数条；≳10⁵ → 全部核心），对 `petar.find.dt -o` 与生产 launch 一视同仁；用户坚持小系统多线程时先给实测代价再确认。细节：`assets/script-tools.md` → "Parallel Launch Heuristics"。

### 2026-09-22: 输入快照须是最后一个参数（1863e 起任意位置）

**Mistake**: 把 `input.B` 放在选项中间（`petar -u 1 -i 0 input.B -t 0.125`），文件名被解析为 `0.125`，全体 rank 打不开输入文件 MPI_ABORT；用户 `run.sh` 参照命令同样写错。

**Root cause**: `petar.hpp` 的 `read()` 在有剩余位置参数时执行 `fname_inp.value = argv[argc-1]`——文件名永远取最后一个 token，所有选项必须在其前面。

**Prevention rule**: 组 `petar` 命令时输入快照仍建议放最后（`petar [options] <snapshot>`，向后兼容旧版本）；1863e（2026-10-29）起文件名改在 getopt 循环内以非选项返回值捕获，任意位置、含尾部负值选项（如 `--rlo_gamma_angmom -1`）的场景均可正确识别——见 2026-10-29 条目。（规则已同步入 SKILL.md。）

### 2026-09-22: BSCC-M9 跨节点 MPI 仅经典 Intel MPI 20.4.3 可用

**Mistake**: 按常规假设逐栈排查跨节点段错误，多轮作业后才定位到栈级问题：OpenMPI 4.1.0/4.1.8+UCX 1.18 在 `rc_mlx5` inter-node 端点建立即 SIGSEGV（UCX info 日志直接可见）；oneAPI 2022/2026（Intel MPI 2021.5/2021.18）崩溃或 `UD endpoint unhandled timeout` 挂起。`UCX_VFS_ENABLE=n` 全程生效、纯 MPI（1 线程）也崩、单节点全过——排除 VFS bug/OMP 混用/应用与构建问题。

**Root cause**: 集群 inter-node RDMA 用户态栈失配：较新 UCX/libfabric 无法在节点对间建立 RC/UD 连接，而经典 Intel MPI 2020 系自带 fabric 层正常（作业 5394248：跨节点 16×8 ×3 + 16×1 全过；5394302/5394303 完整 0.125 Myr + 快照读回验证通过）。

**Prevention rule**: 该集群跨节点一律 `mpi/intel/20.4.3`（`MPICXX=mpiicpc CC=icc ./configure`）+ `srun` + `I_MPI_PMI_LIBRARY=/opt/slurm/slurm/lib/libpmi2.so`；作业脚本自包含 module；模板 `~/data/N1k/sub.template.sh`，完整证据与工单 `~/data/N1k/ib-crossnode-mpi-failure-report.md`。OpenMPI 若必须用：显式 hostfile + `--oversubscribe`（plm slurm 下槽位推算偏少会拒启）+ `--mca plm slurm`；注意 `hostname` 排布检查不是 MPI 程序，不能证明 wire-up 正常。

### 2026-09-22: sbatch 默认继承提交 shell 的全部环境——残留 module 污染 MPI 库

**Mistake**: 会话 shell 残留 oneAPI 2026 的 `LD_LIBRARY_PATH`，`ldd` 与新提交作业把经典 Intel MPI 构建的二进制解析到 oneAPI 的 `libmpi.so.12`（两代 Intel MPI 共享 soname），差点得出错误测试结论。

**Root cause**: `sbatch` 默认导出提交环境；不同代 Intel MPI 的 `libmpi.so.12` 路径不同，`LD_LIBRARY_PATH` 顺序决定胜者。

**Prevention rule**: 提交前清理 shell 无关 module，或在作业脚本内 `module load` 后加 `ldd $(readlink -f $(command -v petar))` 路径断言（模板已内置 `case "$MPIPATH" in *intel/2020*)`）。

### 2026-09-23: BSCC-M9 上多个 PeTar 作业并发互相拖慢 10–40×——基准与生产须串行/错峰

**Mistake**: N=10⁶ 基准时 6 个配置作业同时提交（各自独占节点，互不同节点）。全部作业每步 2–7 s（同配置单独跑仅 0.15 s），两轮（none/cores 绑定）皆然，几乎废弃全部数据。各 rank Total 逐位一致（全体同步等待签名），计算相位（PP_single/Tree_Force）与单独跑完全一致，膨胀全在未计时残差（hard 部分同步等待），突发式波动。

**Root cause**: 共享资源争用（最可能 publicfs10 共享文件系统元数据：每步每作业 ~50 个文件追加写 × 6 作业；petar 自己的 Output 计时不覆盖该等待）。作业独占节点不能隔离共享 FS/基础设施；该集群按核调度、夜间批处理重载（421/522 节点占用）时风险更高。

**Prevention rule**: 该集群上基准作业一律串行执行（`sbatch --dependency=afterok` 链，模板 `~/data/N1m/submit_seq.sh`）；生产运行避免多作业同时写同一共享 FS；对比实验若出现"各 rank 同步变慢 + 计算相位不变 + 残差膨胀"签名，先怀疑并发/共享 FS 干扰，再用单作业复测。

### 2026-09-23: MPI+OMP 启动须 `--cpu-bind=cores`，`none` 在多 NUMA 慢 2–3×

**Mistake**: 沿用 SKILL 旧建议 `--bind-to none`（防单核限制），N=10⁶ 基准实测 32×8 配置下 none 比 cores 慢 2–3×（稳态 ~0.5 vs ~0.16 s/步）。历史上"设 OMP=8 每 MPI 最多 2 线程"的担忧在本栈（Intel MPI 20.4.3 + icc + libiomp）未复现：探针实测每 rank 9 线程（1主+8 OMP）、全节点 32×8=256 线程、线程分散不同 CPU；8×32（32 线程/rank）是 256 核最快配置（134 ms/步 vs 32×8 的 180 ms），线程失效时这不可能。

**Root cause**: `--cpu-bind=none` 下线程在 256 核多 NUMA 域间浮动，缓存/NUMA 亲和反复失效；显式 cores 绑定每 rank 固定 8/16/32 个互不重叠 CPU。线程创建与亲和限制本身无问题（旧故障应为当年 mpirun 默认绑定到单核所致，非 OMP 本身）。

**Prevention rule**: 该集群 MPI+OMP 一律 `srun --cpu-bind=cores`（配合 `-c <线程数>`）；`--cpu-bind=none` 仅作 cores 异常时的对照。验证线程是否真并行：作业内 `ps -eo pid,comm | awk '$2 ~ /^petar/'` 取 pid 后读 `/proc/<pid>/status` 的 Threads 与 Cpus_allowed_list + `ps -L` 逐线程 psr（勿用 /proc/<pid>/exe readlink，见[Simulation Execution] 2026-09-23「检测 rank 进程用 ps comm 匹配——readlink 受 ptrace_scope 限制」）。N=10⁶ 规模每 rank 线程越多越快（8×32 ≥ 16×16 > 32×8）。

### 2026-09-23: BSCC-M9 跨节点"能跑"≠可用——N=10⁶ 拆双节点即慢 6×

**Mistake**: 基于 N1k 结论"经典 Intel MPI 20.4.3 跨节点可用"直接把 512 核基准排成 2 节点；实测 64×8 每步 1.9 s，比单节点 256 核慢 10×、比 64 核还慢 5×。对照实验（32×8 同 256 核拆双节点）确认：计算相位不变，全部膨胀在跨节点同步等待残差，每 rank 8 线程仅 ~200% CPU 占用（多数时间阻塞）。复测一致，非环境波动。

**Root cause**: N1k 的"可用"只验证了正确性（N=10³ 通信量极小）；该集群 inter-node RDMA 用户态栈故障（见 `~/data/N1k/ib-crossnode-mpi-failure-report.md`）在经典 Intel MPI 下表现为能通信但性能严重受损——N=10⁶ 每步大量跨节点集合通信将其放大为每步秒级等待。

**Prevention rule**: 该集群上 N=10⁶ 生产运行与基准以单节点（≤256 核）为上限；跨节点方案须等集群 IB 工单解决并重测（对照法：同核数 1 节点 vs 2 节点，比值即跨节点代价）。N1k 小规模跨节点验证结论不可外推到大 N 性能场景。确需跨节点时的应用层缓解：**低 rank 高线程布局**——2 节点 8×32（4 rank/节点×32 线程）实测 359–458 ms/步 vs 32×8 的 ~1000–1120 ms（快 ~2.3×；管理员扫描 2026-09-23，`~/data/N1m.opt.20260923/optimization.report.20260923.md`）；但计算相位不变、残差仍 ~0.32 s/步，比单节点同布局（134 ms）慢 ~3×——缓解非根治，rank 数决定跨节点通信量。

### 2026-09-23: petar.find.dt 外层勿用 srun；profile `Total` 列是每步墙钟

**Mistake**: 作业里写 `srun -n 32 petar.find.dt ...`——find.dt 是 bash 包装器，srun 起 32 份各自内部再 srun，互相争抢 allocation（发现于 finddt.log 出现 32 行 commander）。又因 N1k 目录的 profile 只有一行（单次输出），误判 `Total` 列为累计值，用相邻行差分得到负数/巨幅波动。

**Root cause**: 包装器脚本无 MPI 感知；profile `Total` 实为"自上次输出以来的每步墙钟"（输出块标题 "Wallclock time per step"），`N_steps` 列在此构建恒为常量 2 不可用；hard/Hermite 无独立计时列，其耗时 = Total − Σ(列出的相位) 残差。

**Prevention rule**: find.dt 在作业内直接 `petar.find.dt -r "srun -n N" ...`（-r 指定内部前缀，不用外层 srun）；解析 profile 主块行用 `Time ≈ k·DT 且严格递增` 过滤（尾部 FDPS 附加块的 Time 列会撞上小数值）；每步耗时直接取 Total（-o=DT 时每行恰一步），不要差分。

### 2026-09-23: 检测 rank 进程用 ps comm 匹配——readlink 受 ptrace_scope 限制

**Mistake**: 采样器用 `readlink /proc/<pid>/exe` 匹配 petar 进程，登录节点自测通过（假进程是 shell 子进程），作业内却 0 命中（srun 进程由 slurmd 派生，非采样 shell 后代）。另一次脚本里 `TAG=$1` 把 `--export=ALL,TAG=...` 传入的环境变量覆盖为空（sbatch 不传位置参数），探针静默失败一轮。

**Root cause**: yama ptrace_scope=1 下 `/proc/<pid>/exe` 的 readlink 需 PTRACE_MODE_READ，仅对调用者的后代进程开放；`ps -eo pid,comm` 读 /proc 公开字段无此限制（comm 截断为 "petar.mpi.omp."，用前缀匹配）。

**Prevention rule**: 作业内进程检测用 `ps -eo pid,comm | awk '$2 ~ /^petar/'`；`--export` 传参的脚本直接引用环境变量，禁止 `X=$1` 形式；登录节点自测进程检测逻辑时须用非后代进程（否则结果不可信）。

### 2026-10-24: 中途时刻 IC 三重对齐——petar.init --time 只改恒星年龄

**Mistake**: 用作者快照（t=380 Myr）重建 micro-TDE 事件 IC：`petar.init --time '$9'` 设了 tphys=380，但首跑直接 abort 于 `hard.hpp:2148 (star.tphys<=time_origin+_time_end)`；把头部时间改为 380 后仍 abort——IC 第 11/12 列 t_record/t_interrupt 还是 0，首次 SSE 补齐演化把 tphys 推过窗口。另外 `-o` 误当绝对时刻传入（t_snap+interval），触发事件写在 `.0.tmp` 永不提交（输出网格上只有一个提交点）。

**Root cause**: 起始时刻非零的 IC 需要**三处一致**：头部 Time、每粒子 t_record/t_interrupt、恒星 tphys（--time 只管第三处）；事件流的事务提交发生在输出步，输出间隔必须保证事件后有提交点。

**Prevention rule**: ① 重建中途时刻 IC：`petar.init --time '$N'` 之后必须补头部时间与 t_record/t_interrupt（make_ic.py `t9_replay_fix` 已固化）；② `-o` 是间隔不是绝对时刻，重放类运行的间隔取 dt_before/5 且保证 t_snap 在输出网格上；③ 事件文件读回时若为空，先查同名 `.0.tmp` 是否残留未提交事件。

### 2026-10-29: 负值选项被报缺文件名——根因是文件名启发式，不是 getopt

**Mistake**: SEVN 集成 PR 为"保护负值选项"在 `bse_interface.h` 加了就地 argv 预合并（`--flag -1` → `--flag=-1`）；用户报告 `--rlo_gamma_angmom -1` 仍报 "the input data filename is not provided" 时，若顺着"getopt 不认负数"的直觉继续在 BSE reader 内修补，修不对地方。

**Root cause**: 真正的失败在 `petar.hpp` 主 reader：文件名靠事后取 `argv[argc-1]` 且要求不以 `-` 开头，同时 `opt_used` 把每个未知选项（含其负值 token）各计 +2——主 reader 不认识的选项（BSE/SEVN/硬过程长选项）触发两次 `?` 计数超调，加上尾部负值被 `-` 守卫拒绝，文件名丢失。而实测 GNU getopt 对 `required_argument` 长选项**本就无条件取下一个 argv 元素（含负数）**，BSE reader 的预合并完全多余，且它就地移位共享 argv（尾部残留重复元素污染后续 reader）+ `&storage.back()[0]` 在 vector 重分配后悬垂（SSO 短串）。修复：文件名改在循环内 `case 1`（optstring 以 `-` 开头时非选项参数逐个返回）捕获；`?` 分支跳过未知长选项分离的值；删除 BSE 预合并块。

**Prevention rule**: 参数解析 bug 先用最小 getopt 复现程序实证行为（哪个 reader、哪个 token、计数如何走）再动代码；文件名/位置参数必须在 getopt 循环内捕获而非事后取 `argv[argc-1]`；绝不在一个 reader 内就地移位/重写跨 reader 共享的 argv——需要改写就构造新数组传递。

### 2027-01-01: Galpy Mode-2 势反作用加速度无 MPI 归约——各 rank 只算本地粒子

**Mistake**: Reviewer 在 restart 修复审查中标记 Mode-2（势中心"按其他势与粒子系统的力运动"）的反作用加速度为 rank 相关；直觉上"每 rank 只算本地粒子、势参数一致即可"想否决，用隔离对照实验才确认。

**Root cause**: `calcAccPot` 对 Mode-2 集执行 `acc_pot -= (gm_i/gm_pot)·a_i`——这是对所有粒子的集体求和，却放在 `externalForce()` 的本地粒子循环里，Galpy 接口与 petar.hpp 之间没有任何 `PS::Comm` 归约；各 rank 的部分和驱动各自的 `kickMovePot/driftMovePot`，下一步 `broadcastDataMPI()` 再把 rank 0 的部分和轨迹覆盖到所有 rank 并写入状态文件。同一累加器在 `#pragma omp parallel for` 内无原子保护（多线程丢失更新）；KDKDK4 的 `externalForceGradient()` 以非零质量对每粒子调用 6 次 `calcAccPot`，梯度子步累加器为 7×，按子步权重 1/3、2/3 折算每树步有效 5×（实测，单 rank 亦然）。反作用项自 1126（2022-05，`ceb0e0c`）起存在；默认步模式为 kdkdk4，所有 Mode-2 运行都受影响。

**Prevention rule**: ① 隔离对照实验（只放 Mode-2 Plummer、无星系势）指纹：2 rank 的反作用加速度与积分速度均为 1 rank 的 0.40×；有星系势时被 ~6 pc/Myr² 的银道加速度淹没，差异仅 1e-5 量级——验证 MPI 一致性必须用效应不被掩盖的对照。总能量误差**不是**这个 bug 的指纹：同一 IC 换成同位置的静态 Mode-0 势，2 rank 的 Error/Total 同样是 −8e-7（1 rank 1e-10）；纯 N-body（std 家族）2 rank 绝对误差 +0.033 vs 1 rank −8e-5。多 rank 下 hard 积分器里硬双星的混沌发散是该 IC 的既有基线行为（六组运行的树/PP 部分 Error_PP ≈ −8.4e-5 完全一致，差异全在 hard 项），曾一度被误归因为"反冲缺失"；② 逐粒子结果不需要跨 rank 一致，但任何由粒子循环累加出的集体量（反作用、质心、能量）都要显式归约 + 原子操作或线程私有累加；③ 排查手法：比较同一输出时刻 `*.galpy` 状态文件里 Mode-2 集的 Pos/Vel/acc（ASCII，14 位）；输出时刻存的 acc 来自非梯度子步，与解析值吻合不能排除梯度多计，要看积分速度。④ 2027-01-01 起已修（1888e）：`calcAccPot` 累加改 `#pragma omp atomic` 且 `gm=0` 不累加；`externalForce()` 粒子循环后 `sumPotAccMPI()`（`PS::Comm::getSum`，仅在 MPI 宏内）再 `calcMovePotAccFromPot`（其贡献各 rank 本就相同，必须放在求和之后）；梯度探测传 `gm=0`。验证：单 rank 单线程反作用速度恰变为 1/5 并与解析冲量吻合（0.99）；2 rank/1 rank 反作用比 0.40→1.000000；2 线程与 1 线程在该运行中一致（状态文件 14 位与粒子快照数值差均为 0；原子操作不保证跨线程数逐位可复现）；Mode-0 运行与修复前逐位一致（五组 cmp）。

### 2027-01-02: 范围断言写成 `x>=a||x<=b` 恒真——校验要放在状态被消费前的汇合点

**Mistake**: `galpy_interface.h` 五处 `assert(mode_k>=0||mode_k<=2)` 与 `petar.hpp` 一处 `assert(data_format.value>=0||data_format.value<=3)` 用 `||` 连接上下界，对任何值都为真，Review 指出前从未被注意。同时新加的 Mode-2 `GM>0` 检查只放在 configure 文件读取器，漏掉 `Index -1` 线性递减 GM 与 restart 状态文件原样回读两条路径，会被 Reviewer 判为完整性缺口。

**Root cause**: 范围检查的直觉写法是"不低于下界且不高于上界"，`||`/`&&` 一字之差不触发任何编译警告；输入校验只覆盖"读入"一处时，运行期演化与状态文件回读会绕过它。

**Prevention rule**: ① 改动含断言的文件时 `grep -n -E 'assert\s*\([^;]*>=\s*[^;]*\|\|\s*[^;]*<='`（反向亦然），命中即改为 `&&`；② "某量必须满足约束"的校验放在状态被消费前的唯一汇合点做兜底（Galpy 为 `updatePotentialSet()`，`initial()` 与 `updatePotential()` 都经广播后到达，各 rank 一致中止），读取器处的检查只用于给出精确的文件上下文；③ 运行期兜底写 `!(x>0.0)` 而非 `x<=0.0`，NaN 一并拦截。
