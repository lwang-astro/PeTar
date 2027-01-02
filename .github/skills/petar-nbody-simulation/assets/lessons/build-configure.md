# Lessons — Build & Configure

> Incident records (configure, Makefile, compile flags, toolchains, freshness of installed binaries). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-09-13: 头文件依赖缺口使 make 静默不重编——"改了没编"浪费整轮 gdb 推理

**Mistake**: 修 SDAR `symplectic_integrator.h` 的 merger 能量记账后跑 PeTar `make install`，输出全部 "up to date"，直接 install 了 `build/` 里的**旧二进制**；随后 gdb 行断点打印的账本值与源码逻辑矛盾，推演多轮（宏未定义？时序错位？）后才发现二进制根本不含新代码。同轮 SDAR 侧 `make -C sample/AR` 对 `information.h` 同样静默跳过。另两次犯同一 gdb 错误：**行断点停在语句执行前**——在第 N 行断点打印的是 N-1 及之前语句的效果，用它验证"清零是否生效"必然读到旧值（需断在块之后的行）。

**Root cause**: PeTar Makefile 对 `../SDAR/src/*.h` 与 SDAR sample/AR 对自身 src 的头依赖规则都不完整（未列出的头文件不在目标的依赖链上），mtime 变化不触发重编；install 目标无条件拷贝 build/ 内容，掩盖了未编译。gdb 行断点语义（语句前停止）与"验证赋值效果"的直觉冲突。

**Prevention rule**:
1. 改 SDAR/PeTar 头文件后，**不要信任 make 的 up-to-date 判断**：`rm` 目标二进制（或 `make -B <target>`）强制重编，跑前 `md5sum` 确认二进制 mtime/md5 已变；
2. gdb 验证一段赋值代码是否生效，断点设在块**结束后**的行；打印值与源码预期矛盾时，第一反应先确认二进制含新代码（`md5sum`/反汇编一行），再推演时序；
3. 长期修复方向：两个 Makefile 补全头依赖（wildcard `$(SDAR_SRC)/*.h` 入依赖表），或改用 compile_commands/化构建。

### 2026-09-17: "最新版安装后仍复现"实为多目标 install 非原子——复现前先核对已安装二进制 mtime

**Mistake**: 用户 12:18 `make install` 后报 `petar.hard.debug` 读 dump 断言"最新版可复现"。排查发现 12:18 install 只更新了主 `petar` 等目标，`petar.hard.debug` 目标 12:28 才重编落地；12:18–12:24 两次"复现"用的都是含旧代码（`hard_debug.cxx` 漏加 `time_offset`，见 Restart/Resume 2026-09-17 条）的陈旧工具二进制。主会话最初按"最新代码仍有 bug"推演窗口边界越界，白耗数轮——直接重跑用户命令却一次通过，才暴露真凶。

**Root cause**: `make install` 一次安装多个目标（petar、hard.debug、dump2test…），编译耗时长的目标落地晚于 symlink 创建时刻；"安装时间戳"≠"全部目标都已更新"。用户与 agent 都以"刚跑过 make install"为准据断言二进制内容。

**Prevention rule**:
1. 调试"确定可复现"的问题前，`ls -la --time-style=full-iso $(which <bin>)` 与 `readlink -f`，确认**每个用到的**已安装二进制 mtime ≥ 相关源文件 mtime；不符则先重装再谈复现；
2. "直接重跑一次用户命令"应是与源码推演并列的第一步（本例中它一次就否定了"最新版可复现"前提）；
3. 源码已修但未 commit 时（git status 出现 M），先看 diff——工作树修复可能已存在，问题只剩"哪个二进制含它"。

### 2026-09-17: 功能冒烟套件 `--phase all` 会原地重 configure 并劫持 petar 符号链接

**Mistake**: 为验证一处修改跑 `python3 test/functional/run_functional_smoke.py --phase all`。该套件每个 case 在**源码树原地** `./configure <case 专用>` + make install（std→merger→dsm→bse→galpy→bse-galpy→bse-agama 依次覆盖），最后一个 case 把 `petar`/`petar.hard.debug` 符号链接与 Makefile/config.status 全部留在 bse-agama 配置——生产 dsm.galpy.gasdrag 状态被静默顶掉。且各 case 的 petar 步骤因 IC ASCII 列数不匹配（20 vs 25）全部 fail，与本修改无关。

**Root cause**: 套件设计为独立全量构建验证，不区分"源码树当前配置"是否是用户生产状态；无恢复步骤。

**Prevention rule**:
1. 验证单点修改优先用目标二进制直接跑（如 petar.hard.debug 读 dump），不要默认拉全套件；
2. 若必须跑套件：先记录 `./configure --help` 口径下的生产 configure 参数（可从二进制名反推：`petar.mpi.omp.avx512.64b.dsm.galpy.gasdrag` → `--with-interrupt=dsm --with-external=galpy --with-external-hard=gasdrag --enable-64b`），跑完立即重新 configure + make install 恢复；
3. 套件 run-phase 失败先看失败机制（启动即读文件格式错 vs 运行中断言），IC 列数类失败与运行时修改无关，不要据此回滚代码。

### 2026-09-21: 本机缺 libasan RPM,asan 调试目标链接失败但 configure 通过

**Mistake**: `make`/`make install` 在链接 `petar.hard.debug` 与 `petar.dump2test` 时报 `cannot find /usr/lib64/libasan.so.5.0.0`,误以为 PeTar 代码问题排查多轮;实际是机器环境问题。另外先尝试 `LIBRARY_PATH=$HOME/.local/asan-shim make` 注入影子链接脚本,同样失败——Intel MPI 的 mpicxx 包装器不吃这个变量。

**Root cause**: 1) 本机 RHEL8 系统未安装 `libasan` RPM(`/usr/lib64/libasan*` 不存在),GCC 8 自带的 `libasan.so` 链接脚本写死 `INPUT(/usr/lib64/libasan.so.5.0.0)`;2) configure 的 `AX_CHECK_COMPILE_FLAG([-fsanitize=address])` 只测编译不测链接,asan 默认(auto 模式)启用,于是 configure 通过、make 阶段才炸;3) `TARGET` 含两个 asan 目标且 `install: $(TARGET)`,所以 `make install` 必挂;4) 共享盘 intelpython3 带 GCC 8 同版本(soname .so.5)的 libasan 可借用。

**Prevention rule**:
1. 该机 asan 目标链接失败(`cannot find /usr/lib64/libasan.so.5.0.0`)时,标准修复路径:确保 `~/.local/asan-shim/libasan.so` 为影子链接脚本 `INPUT ( /publicfs10/fs10-share/soft/share-soft/intel/2020/intelpython3/lib/libasan.so.5.0.0 )`,并在生成的(已 gitignore 的)Makefile `CXXFLAGS=` 行加 `-L$(HOME)/.local/asan-shim`;永久修复是管理员 `dnf install libasan`,装好后移除补丁;
2. 不要用 `LIBRARY_PATH` 注入——mpicxx(2021.5.0 包装器)会忽略;用命令行/Makefile 内 `-L` 才有效;
3. 运行 asan 调试二进制需 `LD_LIBRARY_PATH` 含借用 libasan 目录(intelpython3/lib),缺 soname .so.5 的库只能用它,不能拿 gcc-13/14 的 .so.8 混用;
4. configure 报告编译器支持某 flag ≠ 链接期可用;`AX_CHECK_COMPILE_FLAG` 的局限在解读 configure 结果时要记得。

### 2026-09-21: gcc/14.2.0 module 导出绝对路径 CC/CXX/FC——工具链切换须全量清理

**Mistake**: 用户把登录环境从 oneAPI(Intel MPI + gcc8.5)切换到 `gcc/14.2.0 + openmpi/4.1.0-gcc14.2.0 + gsl/2.8` 后,`make` 连环失败,agent 最初按报错逐个修(先 asan,再 Fortran,再 MPI:: 符号),每修一个又冒出下一个;且第一次在长会话终端里测"module 是否接管 PATH"得到误判(残留 PATH 遮蔽,误以为 openmpi module 不导出工具链)。

**Root cause**: 多因叠加:
1. `gcc/14.2.0` module 会把 `CC/CXX/FC` 导出为**裸编译器绝对路径**(不带 MPI 包装),configure 直接继承 `CXX=<裸 g++14>` → 所有链接缺 `-lmpi/-lmpi_cxx`;
2. configure.ac 的 `AS_IF([test x"$FC" == xgfortran], [FCLIBS+=' -lgfortran'])` 只认**字面量** `gfortran`,module 导出的绝对路径不匹配 → `-lgfortran` 静默丢失;
3. `bse-interface/Makefile`(用户此前已提交)硬编码 `CXX=<裸 g++14>` 且 `FCLIBS` 为空,`petar.bse` 链接同时缺 `-lgfortran` 和 `-lmpi*`;
4. `parallel-random/rand.cxx` 使用 MPI-2 `MPI::` C++ 绑定,链接方必须带 `-lmpi_cxx -lmpi`(OpenMPI 4.1 仍提供 libmpi_cxx,已验证 63 个符号);
5. 全部旧 `.a`/`.o` 是旧工具链产物,make 头依赖不全静默跳过重编(同 2026-09-13 条目),陈旧 `randc.o` 报出源码里根本不存在的 `MPI::` 引用,误导排查方向。

**Prevention rule**:
1. 切换工具链/module 栈后,**必须 `make clean` + 子目录 clean + `rm -rf build` 全量重编**,不要信任增量;排查报错前先看 `.o`/`.a` 是否为旧产物(`strings`/`nm` 查它引用的符号源码里是否存在);
2. 测 module 行为要用 `env -i bash -c 'source ~/.bashrc; ...'` 模拟全新登录 shell,长会话终端的 PATH 残留会得出相反结论;
3. **根因修复(用户 2026-09-22 修正)**:gcc module 把 `CC/CXX/FC` 导出为裸编译器绝对路径,覆盖了 autoconf 对这三个 precious 变量的自动探测(这是 configure 生成 Makefile 的输入,才是问题实质)。正确做法是在 `.bashrc` 的 `module load` 之后 `unset CXX CC FC`,让 configure 自动探测恢复工作(生成 `CXX=mpic++`、`FCLIBS=-lgfortran`);configure 命令行显式传 `CXX=<mpicxx> FC=gfortran` 只是应急替代,不要作为常规规则;
4. 换 `--with-interrupt` 等风味参数重跑 configure 时,对比新旧 Makefile 的 MT_FLAGS/TARGET 名(如 bseEmp→bse 被静默降级),确认没丢原有选项;
5. gcc14 自带 `libasan.so.8`(位于其 install/lib64 且驱动会解析),gcc8 时代"系统缺 libasan RPM"的 shim(`~/.local/asan-shim` + Makefile `-L` 补丁)在新栈下不再需要;
6. configure.ac 的 `test x"$FC" == xgfortran` 字面量比较对绝对路径 FC 失效,上游可改成 basename 比较(待办,勿忘);
7. `bse-interface/Makefile` **同样由 configure 生成**(configure.ac `AC_CONFIG_FILES`,模板 `Makefile.in` 中 `FC=@FC@`/`CXX=@CXX@`/`FCLIBS=@FCLIBS@`),其中的裸编译器绝对路径与空 `FCLIBS` 就是污染环境下 configure 的输出,不是手写硬编码;干净环境重跑 configure 后即生成 `FC=gfortran`/`CXX=mpic++`/`FCLIBS=-lgfortran`。**推论:生成文件(bse-interface/Makefile、根 Makefile)永远靠重跑 configure 修复——手动编辑会被下次 configure 静默覆盖(实测发生过),编辑器 undo 也可能把生成文件退回到污染版本**;判断子目录 Makefile 性质先查 `AC_CONFIG_FILES` 和是否存在 `Makefile.in`,不要凭内容里的绝对路径臆断为手写文件。

### 2026-09-22: sanitizer 可用性必须用链接级测试判定——编译通过≠可链

**Mistake**: configure 原用 `AX_CHECK_COMPILE_FLAG([-fsanitize=address])` 只测编译;oneAPI+gcc8.5(系统缺 libasan RPM)下编译通过、`make install` 在 `hard.debug`/`dump2test` 链接期才炸。首次修复实现还误杀了 auto 模式:auto 在 Linux 下先被重写为 `with_sanitize=asan`,显式失败分支随之触发。

**Root cause**: gcc8 的 `libasan.so` 链接脚本写死 `INPUT(/usr/lib64/libasan.so.5.0.0)`,缺 RPM 即链接失败;编译级测试覆盖不到链接期;`AS_CASE` 分支无法区分"用户显式要求"与"auto 解析结果"(原始值须用重写前记录的 `sanitize_mode_requested`)。

**Prevention rule**: 运行时库可用性检测一律用 `AC_LINK_IFELSE` 走 `$CXX`(同文件 `-no-pie` 检测写法);显式请求失败给可操作报错,auto 失败优雅降级(`auto-no-asan-runtime`,debug 工具不带 sanitizer 照编,`make install` 不再阻断)。三分支已实测:gcc14 链接通过→asan;oneAPI 链接失败→降级;显式 `--with-sanitize=asan`→报错。**加固(同日 review 后)**:链接测试改为手动编译并捕获驱动输出——Intel 经典编译器(icc/icpc)对未知旗标只发 `#10006: ignoring unknown option` 警告仍链接成功,会被链接级测试误判为 asan 可用(实际静默无 sanitizer 且编译警告刷屏);现 grep 该警告判 `no`,icc 栈如实降级 `auto-no-asan-runtime`(实测)。

### 2026-09-22: 站点 GSL 可能带异构 MPI 依赖——ld 冲突警告须在 configure 期拦截

**Mistake**: 本集群 `gsl/2.8` 的 `libgsl.so` 带 `NEEDED libmpi.so.40`(上游 GSL 无 MPI,系站点构建污染);oneAPI/Intel 主 MPI 是 `libmpi.so.12`,纯 oneAPI 运行环境直接 `library not found` 起不来,双 module 挂着则同进程双 MPI 运行时。

**Root cause**: 共享库的 DT_NEEDED 整体进入进程;站点 gsl 在 OpenMPI 环境下构建被污染,集群又无干净 gsl(系统 `/usr/lib64` 亦无)。

**Prevention rule**: configure 已加自动回退:`readelf` 提取 `libgsl.so` 的 `libmpi.so.N`,与 `$CXX` 试链程序的 libmpi soname 比对,失配且存在 `libgsl.a`/`libgslcblas.a` 时自动改用静态归档并打 NOTICE(静态归档无 DT_NEEDED;`nm` 已验证 gsl 无 MPI 符号引用)。oneAPI 2026 与 icc20 两次真实构建 `ldd` 干净。

### 2026-09-22: 目标名 token 变化先查 git log 再怀疑 configure 丢参

**Mistake**: 换 MPI 栈重 configure 后新二进制名少了 `.btlogh`,误判为 configure 旗标丢失(`config.status --config | head -3` 截断多行输出加剧误判),几乎重查 configure 参数。

**Root cause**: commit `197c2b9`("build: compile BTLogH support unconditionally in PeTar")把 BTLogH 改为无条件编译、运行时 `--ar-g-func` 切换,目标名随之去掉 token——二进制名是构建产物命名约定,不是 configure 旗标清单。

**Prevention rule**: 重 configure 后对比新旧 `TARGET` 差异,先 `git log --oneline -- Makefile.in configure.ac` 查命名约定演进;读 `./config.status --config` 输出不要用 `head` 截断。

### 2026-09-28: 改编译宏必须 `make -pn` 验证生效值——DEBFLAGS 的 += 块默认全灭

**Mistake**: 欲在生产主程序开启 hard_assert 的 ASSERT（`-D HARD_DEBUG`），先把宏加进 DEBFLAGS 的 `+=` 块（Makefile 238-250 行），重编后二进制零断言字符串；`make -pn | grep ^DEBFLAGS` 才发现该块整体位于 `ifneq ($(debug_mode),no)` 内，默认 configure（debug_mode=no）下全部无效，实际生效的只有块外无条件的 `-D AR_DEBUG_DUMP -D HARD_DUMP`。此前"生产构建带 AR_DEBUG（kickVelIter 精确质量求和断言激活）"的推断同样基于这块死代码，均为错误。

**Root cause**: 条件赋值与无条件赋值混排的 Makefile 里，读片段推断生效 flags 不可靠；块内本就有 HARD_DEBUG（hard.debug 语义），易误以为生产目标继承。

**Prevention rule**: 增删编译宏后必须 `make -pn | grep ^DEBFLAGS` 验证生效值，并 `strings <binary> | grep '!ISNAN(dt)'` 确认断言表达式真正嵌入（`__FILE__`/表达式字符串是活断言的标志）。HARD_DEBUG 现已移入无条件区（`DEBFLAGS += -D HARD_DEBUG`，AR_DEBUG_DUMP/HARD_DUMP 旁）。A/B 实测（functional `std` 双并合用例，N=100, -u 1, -b 4）：断言版死于 `ASSERT(!ISNAN(integration_error_rel_abs))`，而无断言旧版同点位 `|Int_err/E|` 已是 nan——watchdog 类断言无误报，抓到的是真实损坏；同时实测确认负 dt 无条件缩减（2026-09-28 SDAR 提交）让新版越过旧版致死的 negative-dt streak abort。该用例当前仍红：interval 1 内出现真 NaN（旧版亦有，早于本周所有改动；疑与 2026-09-20 DSM 0/0 同族），待用 SDAR 恒等式残差 gdb 法定位。

### 2026-10-04: 改外部库构建选项前查其头文件条件编译与调用方旗标耦合

**Mistake**: 主树 `make install` 在 `format.transfer` 链接失败(undefined `omp_get_thread_num`)。误判一:以为 worktree 曾成功构建该目标即"免疫"——实为其产物从未真正重链(文件缺失),旧规则强制链接同样失败;误判二:尝试以 `-Dopenmp=OFF` 重建 SEVN 求干净——SEVN 头文件在 `_OPENMP` 下把 `liststars` 等静态流声明为 `threadprivate`(IO.h),PeTar 的 OMP 构建编译 `evolve_sevn.cpp` 产生 TLS 引用,与无 OMP 库的非 TLS 定义错配无法链接;且 petar 主程序在 OMP 并行区(integrateGroupsOneStep→evolveStar)、`petar.sevn` 逐星并行均调用 SEVN,线程安全恰恰依赖其 openmp 构建的 threadprivate。终案:SEVN 保持默认 openmp=ON,拉取 SEVN 归档成员的目标(format.transfer,因显式链接 evolve_sevn.o)加**仅链接**旗标 `OMPLINKFLAGS`(不带 `-D PARTICLE_SIMULATOR_THREAD_PARALLEL`、不产生任何并行);不引用 SEVN 符号的目标(simd.test/tt.test)静态库成员不被拉入、无需任何旗标;链接集统一为 `SELIBS`。另:hard.debug 回放退出时 LeakSanitizer 报 ~6.5 kB 字符串持有(IOParamsContainer::readAscii/add_sevn_param)属静态生命周期噪声,非泄漏,`ASAN_OPTIONS=detect_leaks=0` 可静默。

**Root cause**: SEVN cmake `option(openmp ... ON)` 默认开启,日志用 `omp_get_thread_num` 随库分发;静态库成员拉取规则(无未解析符号不拉入)决定哪些目标受影响;SEVN 头文件的 `_OPENMP` 条件编译使库构建选项与调用方编译旗标强耦合。

**Prevention rule**: ① 判断某工具是否需要 OpenMP 链接旗标:看它是否显式链接 SEVN 对象(`SE_OBJS`)或引用 SEVN 符号——显式列出的静态库仅按需拉成员;同理,`evolve_sevn.cpp` 新增任何外部符号依赖(1893e 的 `rand_uint64` → `$(RANDFILES)`/`$(RANDLIBS)`)都要同步加到**所有**链接 `$(SE_OBJS)` 的目标(`grep -n 'SE_OBJS' Makefile.in`:主程序、format.transfer、hard.debug),否则该目标链接失败——外部 PR 只补了当时 fail 的那个,合并时须逐目标核对;② 改动外部库构建选项前,先 grep 其头文件的条件编译宏(`_OPENMP` 类)与 PeTar 侧编译旗标的耦合,并确认调用是否发生在 OpenMP 并行区;③ 链接期 `-fopenmp` ≠ 启用并行(零线程占用),与编译宏 `THREAD_PARALLEL` 必须区分使用。

### 2026-10-13: 外部头文件依赖黑洞——Makefile 不跟踪 ../SDAR 头变更、版本戳烧录

**Mistake**: 在笔记本上 bisect SDAR 回归:checkout 旧版+touch+make 测试,三轮"结果"全崩;后经 distclean+configure 发现版本戳仍是 _461e——多轮 make 实为空操作或静默失败,旧二进制反复被测。更早桌面机上的"回退重建"实验同样无效,导致错误排除了 SDAR 嫌疑。

**Root cause**: ① PeTar Makefile 用 -I../SDAR/src 引用外部树但不生成对其头文件的依赖——SDAR checkout 后 make 视为最新,需 touch src/hard.hpp 或全清;② 版本串 _SDARver 在 ./configure 时写入 src/get_version.hpp,make clean 不重 stamp——二进制版本号可证明来源但只有 fresh configure 才刷新;③ 命令输出重定向到 /dev/null 后无法区分"编译失败留旧件"与"无操作",链条里 && 断掉也无声。

**Fix**: 可信 bisect 流程:rm -rf build && ./configure && make -j(全清+新 configure,以版本戳为 provenance 证明),输出必可见;据此确认 SDAR 459e/460e/461e 全清构建均崩,排除 459-461e 回归假设。

**Prevention rule**: ① 涉及 ../SDAR(FDPS 同理)的任何 bisect/验证,先 rm -rf build + fresh ./configure,用二进制版本戳核对实际编译的 SDAR 版本;② 构建命令永远保留输出或落盘检查 exit code;③ 跨机器对比结论前,先确认两边二进制的版本戳与构建来源一致。

### 2026-10-13: 溯源三件套：Build 横幅、SDAR 头依赖、runner preflight

**内容**:① configure 生成双仓 git SHA+dirty 戳;make 生成 build_info.hpp(生效 CXXFLAGS+MT_FLAGS 全量+时刻,cmp 守卫防抖动);petar 与 hard.debug 启动打印 `Build:` 一行。② Makefile 将 ../SDAR/src 头列为 4 个编译目标前置依赖,touch SDAR 头即重链(陈旧对象类根除)。③ run_validation.py preflight 把涉及二进制的 path+md5+Build 行写入每份 report JSON。首次运行即发现 ~/bin 中一个坏替换窗口期构建的安装件(横幅含未替换 @petar_version@)。SKILL.md Gate 4 版本检查已由 strings 方案改为 Build 横幅方案(391→387 行,净 -4)。

**Prevention rule**: 溯源检查用 `<binary> -h | grep '^Build:'`;`-dirty` 或异常 flags 条目=二进制不匹配干净检出,其误差水平不可信;验证报告的 petar_provenance 字段自动可用,无需手工 md5。

### 2026-10-24: 参数文件整数 tag 绑定精确 C++ 类型——换 typedef 后选项静默丢弃

**Mistake**: 用本机最新构建 replay 旧生产版本的 hard dump（bse+galpy），17 个整数参数（`id-offset`、`ar-g-func`、`stellar-evolution`…）全部 `parameter name key not found`，`id_offset` 默认 -1 使 `ArtificialParticleManager::checkParams` 断言崩溃；最初误疑 dump 版本不兼容或 PeTar 代码回归，而同事环境（SDAR 472e）同版本代码 replay 正常。

**Root cause / 修复**: 见 SDAR lessons 2026-10-24 条（`SDAR/.github/skills/sdar-fewbody-integration/assets/lessons-learned.md`，修复于 `SDAR/src/Common/io.h`）：FDPS 8.0 把 `PS::S64` 从 `long long int` 改为 `std::int64_t`（LP64 上 = `long int`），`IOParams<PS::S64>` 的 tag 从 `L` 变 `I`，跨 FDPS 7↔8 构建的 par 文件互读时整数选项全部静默落默认值。**不止 hard.debug：主程序 restart 读旧 `data.par*` 同样中招（`n`/`b`/`u`/`i` 等无断言保护，静默损坏）**。修复后本地重建 replay 通过参数层并复现 `ar_interaction.hpp:1472` 物理断言（与同事结果一致）。

**Prevention rule**: 升级 FDPS 等上游依赖后，restart/replay 旧参数文件必须 grep `Warning: parameter name key`——出现即整数 tag 断层、参数已静默落默认；跨机器交换 dump/par 时两端 FDPS 主版本不一致即触发。

### 2026-11-21: `--with-sdar-prefix` 换源后 make 静默装陈旧二进制

**Mistake**: 为复现生产 dump（SDAR 482e 产出），`git worktree` 检出 2c79c46 到 /tmp 并 `./configure --with-sdar-prefix=/tmp/sdar-482e` 重建 hard.debug：`make install` 正常退出，但装出的二进制 `strings` 仍含未提交 SDAR 修改的特征串（`peri_guard_nsub`）——即换源根本没编译进去；Build 横幅照旧显示 `SDAR 485e (018116f-dirty)`，两个信号都不能据此发现。

**Root cause**: ① Makefile 的 `SDAR_SRC` prerequisite glob 硬编码 `../SDAR/src/**`，与 `--with-sdar-prefix` 无关——`../SDAR` 的头早于上次构建，make 判定目标 up-to-date，直接把 build/ 里的陈旧目标 install 出去；② `build_info.hpp` 的 cmp 守卫使横幅内容（SDAR 版本、flags）停在旧值，且横幅本就不含 per-target 特性 flags（BSEEMP/GALPY/GAS_DRAG 等都不在里面）。

**Prevention rule**: `--with-sdar-prefix`（或任何换 include 源）后必须强制重建目标（`rm build/<target>` 或 `make clean` 再装），并用**内容证据**验证换源生效：`grep -m1 '<target>.cxx' <build-log> | tr ' ' '\n' | grep <prefix>` 看编译行 `-I`，`strings <binary> | grep <旧源特征串>` 应为空；横幅只作参考不作判据。

### 2026-12-18: SDAR 头文件改动后先做 PeTar 只编译构建——`pos` 是 `F64vec`

**Pointer**: 规则与经过在 SDAR lessons 2026-12-18 条（`SDAR/.github/skills/sdar-fewbody-integration/assets/lessons-learned.md`）：SDAR 控制器改动里的 `const Float* xi = particles[i].pos;` 在 PeTar 里不编译；`SDAR/src/` 有改动就在报告前跑一次只编译构建（`make -C PeTar -j16`，不 install、不 select）。同日 SDAR 的 AR 步长控制器加了能量监视的舍入地板（`SDAR/docs/ar-controller-roundoff-floor_notes.md`）：PeTar 侧只做了编译检查，没有做数值验证。

### 2027-01-01: `Build` 横幅时间戳与 flags 可能陈旧——build_info.hpp 不重编

**Mistake**: 四个 galpy 家族用 `install_petar_major_versions.sh` 完整重编（对象文件 mtime 为当日）后，横幅仍显示 `configured 2027-01-01 20:54:50; built 2026-12-29 17:30`。SKILL Gate 4 把横幅当 provenance 记录（含 flags），但 `built` 从首次生成后从未刷新。

**Root cause**: `Makefile.in` 中 `src/build_info.hpp:` 规则无 prerequisite（也非 .PHONY/FORCE），文件一旦存在 make 即视为 up-to-date，`printf ... date` 与 `cmp -s` 的"内容变才改写"逻辑永远不再执行；`make clean` 也不删它。注释 "rewritten only when content changes" 是作者意图而非实际行为；若以不同 flags 重 configure，横幅的 `flags [...]` 同样停在首次生成的值——实测 galpy 家族的横幅列着 `-D STELLAR_EVOLUTION -D DISK_STAR_MERGER`，而真实编译行里根本没有，即 flags 串可以来自另一个家族的构建。

**Prevention rule**: ① 读横幅时以 `configured` 时间和版本串（版本 + SHA + `-dirty`）判断来源，`built` 时间仅对首次构建可信；② 验证重建要看对象文件/二进制 mtime 与 build.log，不看横幅 `built`；③ 根治需改 Makefile（FORCE 触发 + 仅由一个小 TU 包含该头文件以免每次全量重编，或改为打印二进制 mtime），待定；④ 工作区任何未提交改动（哪怕是 agent 文档）都使横幅带 `-dirty`，要干净横幅就先提交或 stash。

### 2027-01-01: 接口头也被无 FDPS 的测试编译——PS::Comm 调用必须在 MPI 宏内

**Mistake**: Mode-2 修复新增的 `GalpyManager::sumPotAccMPI()` 直接调用 `PS::Comm::getSum`，求解器与探针都编过、验证通过，但家族重建时 `build/petar.external.galpy` 报 `'PS' has not been declared`（`external_test.cxx` 不包含 FDPS 头、不定义 MPI 宏）。

**Root cause**: 该头文件里所有既有的 `PS::Comm` 调用都在 `#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL` 内，而它被两类翻译单元包含：带 FDPS/MPI 的求解器，和不带 FDPS 的工具 `petar.external.<mode>`。只编译求解器看不到工具的约束。

**Prevention rule**: ① 在 `galpy-interface.h`/`agama-interface/*` 新增任何 FDPS 符号，一律放进 MPI 宏内（无 MPI 时本地粒子即全部粒子，空实现即正确）；② 头文件改动后的最小编译检查要覆盖 `src/external_test.cxx`（`-DGALPY -DFDPS_V8 -DFDPS_COMM`，加 SDAR/FDPS 头路径但不加 MPI 宏）；③ galpy 家族 `make clean` 后直接 `make -j install` 单目标会在 `EXT_INSTALL` 上与 `galpy-interface` 子 make 竞争（`install: cannot stat 'petar.galpy.help'`），按安装脚本的两步走：先 `make -j`，再 `make install`。④ 该工具翻译单元也不开 OpenMP（`Makefile.in` 的 `build/petar.external.$(ext_mode)` 规则无 `$(OMPFLAGS)`），头文件里新增的 `#pragma omp` 在 `-Wall` 下各报一条 `ignoring '#pragma omp atomic'`（良性，顺序执行即正确；按仓库惯例保留裸 pragma，不加 `_OPENMP` 守卫）。
