# Lessons — Binary Selection

> Incident records (choosing the solver family with `petar.select`). Part of the lessons index in [`../lessons-learned.md`](../lessons-learned.md); entries are chronological, newest last.

### 2026-12-29: 新选项只进了被重建的家族——战役前先核对所选二进制的 -h 里确有要用的选项

**Mistake**: tide/ecc 选项迁移（4823e37/af47eab）后，`petar.select` 按可选旗标推荐的标准家族二进制（2026-11-06 构建）**不含**新选项；星团战役若直接采用会静默退化为库默认值（边界 3e-6 不可控）。工程师在开跑前用 `-h` 核对选项存在，改选当日重建的 `.dsm` 家族后才继续。

**Root cause**: 选项按家族编译——只重建了一个家族时其它家族静默落后；banner 的版本串是 configure 时刻的（更陈旧，显示 1875e/485e），不能作为"二进制是否含新代码"的判断依据；`petar.select` 的推荐只看旗标匹配，不看构建新旧。

**Prevention rule**: 改硬层代码/加选项后多家族共存时，要么全部重建，要么战役前对所选二进制跑 `-h | grep <option-key>` 确认选项在；二进制新旧以嵌入串/对应 commit 为准，不以 banner 为准。
