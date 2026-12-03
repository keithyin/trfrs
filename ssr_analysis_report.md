# trfrs `--minscore 8 --ssr` 输出分析报告

数据：`/home/keith/Datasets/str-seqs/str-seqs.fa`（70 条序列）
对照：穷举精确扫描参考实现（`ssr_exhaustive.py`）+ `hp_tr_finder` 生成的 GFF 基准

## 一、trfrs 输出概况

- 共输出 **600 条** SSR tract
- 每条记录自校验全部通过：`seq[start..end] == motif × copies` 精确成立、
  copies 为整数且 ≥3、`percent_matches=100` —— **精确性 100%，无假阳性**
  （600 条全部落在参考 tract 内且周期/motif 一致）

## 二、对比结果（参考实现：穷举精确扫描，共 3798 条极大 tract）

| 指标 | 数值 |
| --- | --- |
| 参考 tract 总数 | 3798（其中 unit 1–3：3745） |
| trfrs 报出 | 600 |
| 碱基级召回率 | **39.6%**（参考 18014 bp 中 trfrs 覆盖 7129 bp） |
| GFF 基准 3770 条的召回 | **573 条（15.2%）** |
| 命中 GFF 的记录坐标/motif/拷贝数不一致 | **0**（只要报出来就是对的） |

参考实现耗时 0.14 s（70 条约 48 kb，O(n×15) 纯 Python）。

## 三、发现的问题

### 问题 1（真 bug）：边界裁剪丢弃完整拷贝，输出非极大 tract

**14 条** tract 左侧可整体延伸一个 motif（右侧 0 条），即报告的不是极大精确重复：

- `STR5-3 226-233 (TA)4`，实际 `(TA)5` 应为 224–233（GFF 基准同）。
  根因：`GT×11 [203,224]` 与 `TA×5 [224,233]` 共享 1 个碱基（1-based 224 的 T），
  `trim_boundary_overlaps` 按 `ceil(overlap/period)=1` 个整周期右移起点，
  把一个**完全干净的拷贝** "TA" 整个丢掉。
- `260805STR18-1 243-251 (AGG)3`，实际 `(AGG)4` 应为 240–251（GFF 基准同）。
  根因：`AAG×4 [230,241]` 与 `AGG×4 [240,251]` 仅重叠 2 个碱基（< period=3），
  同样按整周期裁剪，又丢一个干净拷贝。

位置：`src/ssr.rs` 的 `trim_boundary_overlaps`（L242–273）。
`overlap < period` 时 `ceil(overlap/period)=1` 次整周期平移 over-shoot：
清除 overlap 只需移动 overlap 个碱基，却移动了整个 period。
GFF 基准（hp_tr_finder）对这类相位相触的重叠 tract 是两条都报告的（共享碱基重复计入）。

### 问题 2（结构性漏报）：两阶段设计导致大规模漏检

漏报 3197 条 GFF tract，分两类：

**B1 — minscore=8 的固有盲区（2821 条，88%）**：单碱基重复 `(N)3`/`(N)4`
的理论比对分 = 4/6 < 8，检测层永远不可能报告。README 声称“SSR tract 本身
不再套用 minscore”，但扫描阶段的门槛仍然生效，SSR 模式拿不到这些 tract。
属于参数固有行为，但与 `--ssr` 的“干净的 motif × 重复次数”语义有落差。

**B2 — 检测层启发式漏检（376 条，12%，分数明明够）**，三种模式（均已用
`--str --no-redundancy` 排除冗余剔除的因素，即检测层本身就没报）：

1. **嵌入复杂序列的单碱基重复**：如 `STR-105-2` 的 `(C)5`(177–181)、
   `(C)5`(189–193)、`(C)6`(365–370)、`(C)7`(428–434) —— score 10/12 ≥ 8，
   周围被 p=7/p=11/p=13 的大周期比对覆盖，TRF 从未为其生成 p=1 记录；
   而 `(C)5`(170–174) 和 `(C)6`(197–202) 却报了 —— 同样情形结果不一致。
2. **相邻不同 motif 被并入大区域**：如 `260623STR2-1` 的 `(AC)6`(276–287)
   被 `AT×59.5 [228,346]` 大记录吞掉（AC 每 2 碱基错配 1 次仍在容差内），
   而 SSR 提取只认记录自身 motif（AT 的旋转），AC tract 无法恢复。
   对比：后面的 `(AC)7` [346,360] 独立成记录，就被正常报出。
3. **恰好 3 拷贝的孤立二元重复**：如 `STR-115-1 (CG)3`(95–100)、
   `STR-109-2 (CG)3`(245–250)，score 恰在阈值边界（8 或 12），
   嵌入上下文后 wraparound 对齐分数被拉低而漏检。

### 问题 3（无问题项）

- 假阳性：0。trfrs 报出的 600 条全部真实存在、精确、相位正确。
- 与 GFF 基准的 573 条交集记录中，坐标、motif（含循环移位）、拷贝数完全一致。
- `--minscore 8` 下 p≥2 的 tract 极大性除问题 1 的 14 条外全部正常。

## 四、结论与建议

1. **精度好、召回差**：`--ssr` 输出的每一条都可信，但只覆盖了参考的 ~40% 碱基。
   若目标是完整 SSR 目录，建议直接使用穷举精确扫描（脚本 `ssr_exhaustive.py`，
   对 15 bp 以内 unit 是完备算法：eq 游程法 O(n×15)，无启发式、无漏检）。
2. **修复问题 1**：`trim_boundary_overlaps` 中当 `overlap < period` 时裁剪量
   over-shoot；更简单的做法是与 GFF/参考实现一致——overlap ≤ period-1
   （即仅相触或重叠不足一个整周期）时两条都保留，重叠碱基共享。
3. **缓解问题 2**：SSR 提取阶段改为对每个记录区域独立重扫全部周期 1–15
   （而非只认记录 consensus 的旋转），可同时修掉“AC 被 AT 区域吞掉”与
   “嵌入 mono tract 漏检”两类；`minscore` 对短 mono tract 的盲区则需要在
   `--ssr` 模式下单独放宽（如对 p=1 按 tract 分数而非扫描分数过滤）。

## 附：复现方式

```bash
# 1. trfrs 输出
trfrs /home/keith/Datasets/str-seqs/str-seqs.fa --minscore 8 --ssr --csv -o /tmp/ssr_out
# 2. 参考实现对比（A=精确性/极大性自校验, C=漏报清单）
python3 ssr_exhaustive.py /home/keith/Datasets/str-seqs/str-seqs.fa /tmp/ssr_out/str-seqs.fa.csv
# 3. 验证问题1的检测层证据（--no-redundancy 排除冗余剔除因素）
trfrs <单序列.fa> --minscore 8 --str --no-redundancy --csv -o /tmp/dbg
```
