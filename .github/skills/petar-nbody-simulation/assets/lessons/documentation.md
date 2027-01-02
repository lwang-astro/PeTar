# Lessons — Documentation

> Incident records (SKILL, doc and help wording). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-07-07: SKILL.md Python 分析工具节缺少 Binary 类文档

**Mistake**: SKILL.md 的 "Python Data Analysis Tools" 节只记录了 `petar.Particle` 的用法，完全缺少 `petar.Binary` 类。当用户问如何读取双星数据（离心率、半长轴）时，agent 错误地用 `petar.Particle` + `offset=HEADER_OFFSET` 去读 `data.*.binary` 文件，并用错误的属性名（`.sma` 而非 `.semi`）。

**Root cause**: SKILL.md 只覆盖了原始快照读取这一种场景，没有涵盖 `petar.data.process` 后的 `.binary` 文件读取。agent 在没有查阅 `sample/data_analysis.ipynb` 或 `assets/data-readback-patterns.md` 的情况下凭记忆作答。

**Prevention rule**: SKILL.md 的 Python 分析工具节必须覆盖以下关键类：
1. `petar.Particle` — 原始快照（需指定 `interrupt_mode`/`external_mode` 和 `offset`）
2. `petar.Binary` — 后处理双星数据（`data.*.binary`，无 header，无需 offset）
   - 核心属性：`.semi`（半长轴）、`.ecc`（离心率）、`.p1`/`.p2`（分量星）
   - 单位转换：`-u 1` 下 `semi * 206265` → AU
3. agent 在回答 Python 读取相关问题时，必须先查阅 `assets/data-readback-patterns.md` 和 `sample/data_analysis.ipynb`，不要凭记忆推断 API。

### 2026-07-07: SKILL.md Python 节重构为映射表+硬规则

**Mistake**: SKILL.md 的 Python 分析工具节试图以内联教程的方式覆盖所有类的用法（只写了 Particle 和 Binary），但实际有十几种文件类型和对应的 reader 类（LagrangianMultiple, Core, Status, Escaper, SSEType/BSE*, GroupInfo, Profile 等），零散列举永远不可能完整。而且 agent 倾向于从 SKILL.md 的内联内容直接作答，不会主动查阅外部的 `data-readback-patterns.md`。

**Root cause**: 结构设计错误 — 教程式内容放在 SKILL.md 本身会产生"这里有完整信息"的错觉，抑制了 agent 查阅权威参考文件的意愿。

**Prevention rule**: SKILL.md 的 Python 节不应尝试做教程。正确结构是：
1. **硬性规则**（红色警语）：写任何分析代码前 MUST READ `assets/data-readback-patterns.md`
2. **快速映射表**：文件类型 → Reader 类 + 一行关键提示（如 offset、kwargs 需求）
3. **通用关键字参数表**：`interrupt_mode` / `external_mode` 等跨类共用的参数
4. 详细的构造函数签名、属性列表、偏移量选择 → 全部放在 `data-readback-patterns.md`，禁止在 SKILL.md 中重复

### 2026-09-29: dsm-workflow `--radius` 示例值与换算节自相矛盾（差 20×）

**Mistake**: SKILL 分层下沉后的实测（5 个全新上下文子代理纸面演练，追踪读取路径）发现 `assets/dsm-workflow.md` 的 `--radius` 旗标表示例值 `4.5092203040509496e-08` 标注 "(0.2 au in pc)"，与同文件 "Radius calculation" 节的 0.2 au = 9.69627362e-07 pc 矛盾（示例值实为 ~0.0093 au）；照抄示例会把盘外缘缩小 20×。同批发现并修复：default-postprocessing 的 `petar.movie -i` 枚举漏 `dsm`；changeover-tuning 缺孤立双星 r_in 定尺寸规则与 Gate 5 优先级说明（已补）。

**Root cause**: 同一物理量在两节各自写数值、从未并列对照；分层重组时只搬运未做数值一致性核对。实测还暴露的已知残留（未修，待决）：`-G 0.00449830997959438`（default-postprocessing 模板）与 `petar.G_MSUN_PC_MYR = 0.004498502…`（data-readback）不一致；binary-scenario-map 无 DSM 条目；`petar.HardData`（主 debug.log）在 11 个 Pattern 中无覆盖。

**Prevention rule**: 搬运或新增任何带物理数值的示例时，grep 同文件/同主题文件中该量的其他出现并对照；数值不一致即缺陷，当次修掉。纸面演练（新上下文子代理 + 读取路径追踪 + "将执行的命令"对照规则原文）是验证 skill 路由与规则保留的低成本手段，重组/大改后应跑。

### 2026-09-29: 只说"不是生产求解器"不够——hard.debug 被误用为 debug 版

**Mistake**: 实际使用中 `petar.hard.debug` 被误当作"主程序的 debug 版"用于跑/调试模拟，而非其真实用途：重放运行产生的 dump 文件（输入是 dump 文件，不能从快照启动模拟）。binary-scenario-map 的 Helper 条目只写 "diagnostics and hard-integrator debugging; not a production simulation executable"——负面否定 + 模糊正面描述正是误用诱因；且 script-tools 工具清单缺少 `hard.debug`/`dump2test`/`hard.test`/`format.transfer`/`petar.bse` 系的逐条用途条目。

**Root cause**: 工具分类采用"不是什么"而非"是什么 + 输入形态"；清单以常用工具为主，helper 与 standalone 工具无正向用途描述，模型只能按名字猜测语义（"debug" 后缀天然诱导"调试版主程序"解读）。

**Prevention rule**: 每个已安装工具必须有正向用途 + 输入形态描述（输入是什么文件、能否从快照启动模拟），helper 条目同时保留"不可替代 solver"的否定句。已落实：Gate 4 显式声明 hard.debug 是 dump 重放工具、binary-scenario-map Helper/standalone 条目重写为正向用途、script-tools 新增 "Solver-adjacent binaries and standalone tools" 一节（用途经源码 usage 文本核实）。
