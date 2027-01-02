# Lessons — Repository Workflow

> Incident records (VERSION, release.note, PR merge, editor and git hygiene). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-10-24: VERSION 双 e——脚本已保留 e 后缀，永不手工拼

**Mistake**: `get_version.sh` 2026-10-22 起自动保留 `e` 实验后缀(直接产出 `1850e`),但仍沿用旧模式 `get_version.sh && echo "$(cat VERSION)e" > VERSION`,PeTar 连续两提交(1848ee/1849ee)与 SDAR 一提交(478ee)全部双 e,用户审查发现。

**Root cause**: 脚本行为变更(commit 1843e)未同步清除我记忆中的旧手动模式;AGENTS.md 规则已写明"脚本自动保留 e",但执行时按惯性照抄历史命令而非当前规则;`ee` 后缀无任何校验拦截。

**Prevention rule**: ① bump VERSION 只跑 `(cd tools && bash get_version.sh)` 后直接 stage,**永不手工追加后缀**;② 从历史会话/旧提交里复制命令前,先对照 AGENTS.md 当前规则;③ 提交前 `cat VERSION` 目检一次(应为纯数字+单个 e);④ 规则/脚本行为变更后,相关联的惯用命令模式应在同变更中审计。

### 2026-10-28: 内容级≠提交级归属——并行分支下同内容双线提交

**Mistake**: release.note 分区审计(10-24)用"按主题精确匹配 commit → merge-base 祖先判定"判定 between 区 15 条中 8 条为 experiment 侧并迁入顶层;用户复查发现错误——该 8 条(SSE 零时刻调用、BSEMerge 假并合、输出步长整数倍等,master 1238-1255)确实在 master 中,但 master 侧提交的**措辞与条目不同**(如 "Fix the warning of close file" vs "Fix the warning message of the file closing"),精确 `-F` 匹配落空、宽松匹配又先命中旧 experiment 线的同内容副本,祖先判定测的是副本而非 master 原件。

**Root cause**: 双线并行开发(旧 experiment 线 2022-12 起与 master 各自演进,同改动两条线各有措辞不同的提交);"提交级祖先测试"只能证明"某个 commit 在不在",不能证明"内容在不在";`git cherry` patch-id 也检不出措辞/冲突解算后的改写副本。

**Prevention rule**: ① 判定条目归属时,对**两个分支的日志都做主题模糊检索**(关键词而非整句),任一侧命中即属该侧;匹配不到 ≠ 不存在;② 双线重复开发仓库里,"精确匹配落空"本身就是可疑信号(应升级为 diff/pickaxe 内容比对);③ 用户是历史事实的最终权威——原始作者手写的分区标签((1238)-(1255) 本为 master 版本)在被推翻前需要超出措辞差异的证据。

### 2026-11-03: 编辑器旧缓冲区覆盖工作区文件——恢复后先 `git status` 校验再动手

**Mistake**: VS Code(profile 损坏/窗口恢复 bug)把 `test/functional/run_functional_smoke.py` 的**数周前旧缓冲区**写回磁盘:已提交内容(schema selftest、paired_loader、lagr_variants、ASCII twin 检查)与待提交的 1868e loader 改动被一次性抹掉,文件内容回到 5c1963f 之前的未提交中间态;期间我基于会话开头读到的 diff 与随后磁盘内容自相矛盾排查了三轮才定位。

**Root cause**: 长期打开的编辑器 tab 持有旧缓冲区,窗口/profile 恢复后按缓冲区时间戳覆盖磁盘,git 未察觉(工作区改动本来就有,`git status` 仍显示 modified,签名不变);会话内两次读取间文件被静默替换。

**Prevention rule**: ① 会话中若同一文件的两次读取出现不可解释的矛盾(内容回退/改动消失),立即 `git diff <历史提交> -- <file>` 逐提交对比定位还原基线(选 diff 最小的提交),不要继续在矛盾状态上编辑;② 恢复方法:`git checkout HEAD -- <file>` 取回已提交内容,再重放已知待提交改动(小改动优于猜测);③ 经历 VS Code 崩溃/profile 恢复后,动手前对全部 modified 文件 `git diff --stat` 与预期改动清单核对;④ 编辑器中打开过但已被外部恢复的文件,先 Revert/关闭 tab 再编辑,防止二次覆盖。

### 2026-12-30: Gitee PR 本地合并——`refs/pull/N/head` 可直接 fetch

**Mistake**: 差点漏改：PR 的 WARNING 行（"…versions 1325e-1876e … Fixed in 1878e (entries 142-145)"）与目标分支无冲突、被 git 自动合并，但目标分支自 PR 基线后已新增 3 条 release.note 条目且 VERSION 已到 1882e——自动合并后文件无冲突标记，数字却全错。

**Root cause**: git 只解决文本冲突，不校验条目编号与版本前缀的一致性；PR 作者按自己的 VERSION/条目号写入 WARNING 指针；网页端合并的历史 PR（"Merge pull request #N"）都保留第一父提交的 VERSION，使 "Fixed in X" 的 X 与无该修复的提交重名。

**Prevention rule**: ① 取 PR 提交不必克隆 fork：`git fetch origin refs/pull/<N>/head:refs/remotes/origin/pr/<N>`，`git merge-base origin/pr/<N> <branch>` 看基线，`git merge-tree --write-tree experiment origin/pr/<N>` 预演冲突；② 合并前 `git diff --stat <merge-base> HEAD -- <PR 触及文件>` 找出"无冲突但被两侧改过”的文件，逐个核对其中的版本号/条目号；③ VERSION 冲突解为目标分支头 +1（保留 `e` 后缀），PR 带的条目按目标分支末条续号并改前缀，WARNING 的版本窗口写到目标分支头、修复指针写到新版本；④ 合并后跑 `python3 tools/release_note_tool.py check`（mode 说明里的 `.pyenv/.../general3.12/bin/python` 在本机不存在，直接用 `python3`）。

### 2026-12-30: 主线 VERSION 标签不连续——宣布窗口未表征前先核对第一父链

**Mistake**: Reviewer 按"1325e 引入 /vscale、1600e 设置 gw_kick.vscale"线性推论，判 PR #8 WARNING 的子窗口 "1342e–1451e" 之外的 1325e–1341e 与 1452e–1599e "未表征"。

**Root cause**: VERSION 来自提交所在分支的 commit 计数，分支合并会让主线标签跳变；`669b6cb` 的第一父提交就是 `09a7e46`(1451e)，主线上不存在 1452e–1599e 标签的提交。实际窗口：1325e–1341e 在 ar_interaction 路径正确设置 vscale；1342gw（PR #6 合入局部 `GWKick`，默认 −1）到 1451e 方向反转；1600e 起双重除法。PR 作者的数字正确。

**Prevention rule**: 核对版本窗口用 `git rev-list --first-parent HEAD` 配合 `git show <c>:VERSION` 逐提交走标签，并用 `git log -S'<符号>' -- <文件>` 定位语义变更；不要从两个端点的 VERSION 线性外推中间版本存在。

### 2027-01-01: `release_note_tool.py insert` 把 `--help` 当条目写入

**Mistake**: 想查 `insert` 子命令用法时执行 `python3 tools/release_note_tool.py insert --help`，输出 "inserted 1; total 156"——字符串 `--help` 被作为第 156 条插入 release.note 并带一个尾随空行，`git diff` 才发现，手工撤销两处。

**Root cause**: `main()` 只对 `--dry-run` 特判，`sys.argv[1:]` 其余全部当条目；`insert` 是写操作，无需任何确认。

**Prevention rule**: ① 用法看顶层 `--help`（已列全子命令）或读脚本，不要向子命令传 `--help`；② 任何 `insert` 先 `--dry-run` 预览；③ 插入后立即 `release_note_tool.py check` + `git diff release.note`，确认只多出目标行（工具在末条后补一个空行属工具行为）。

### 2027-01-01: `get_version.sh` 须在 `tools/` 下运行——否则写出无 `e` 后缀的 VERSION

**Mistake**: 在仓库根目录执行 `bash tools/get_version.sh`，无任何报错，但仓库 `VERSION` 未变；实际写到了 `/home/lwang/code/VERSION`（仓库上一层），内容 `1887`（丢了 `e` 后缀），直到 Reviewer 指出版本号偏差才追查发现，手工删除。

**Root cause**: 脚本用相对路径 `../VERSION` 读写且靠它判断 `e` 后缀，cwd 错了就写错位置、丢后缀，且不打印任何信息——静默失败。

**Prevention rule**: 严格按 AGENTS.md 写法 `(cd tools && bash get_version.sh)`；跑完 `git diff --stat VERSION` 确认仓库内文件有改动、`cat VERSION` 带后缀，二者缺一即跑错了目录。
