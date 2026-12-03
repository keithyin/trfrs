#!/usr/bin/env python3
"""SSR 穷举精确扫描参考实现（最优算法）+ 与 trfrs --ssr 输出的对比。

算法（穷举精确扫描，O(n * maxperiod)，无任何启发式，结果完备）：
  对每个周期 p ∈ [1, maxperiod]：
    构造数组 eq[i] = (s[i] == s[i+p])，找 eq 的极大连续 True 游程。
    游程 [i, j) 意味着 s[i .. j+p) 是 p-周期精确串联重复。
    copies = run // p + 1（只取完整拷贝，末尾不完整拷贝丢弃）。
    copies >= 3 且 motif 原始（不可再分）时记录为 tract。
  正确性论证：
    - 任何精确 SSR tract 必然对应某个 p 的 eq 游程，故不会漏；
    - 非 primitive 的 p-视图（如 AGAGAG 的 p=4 视图）必然同时被更小周期
      覆盖并在该周期被报告，直接丢弃不会丢失任何极大 tract；
    - tract 起点取游程起点、终点只取完整拷贝，天然保证极大（左右都不可延伸）。

用法:
  python3 ssr_exhaustive.py <fasta> [trfrs输出.csv]
只给 fasta 时打印全部 tract（tab 分隔）；给 csv 时执行对比校验并打印问题清单。
"""
import csv
import sys
from collections import defaultdict

MAXP = 15
MIN_COPIES = 3


def read_fasta(path):
    seqs, name, chunks = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(chunks)))
                name, chunks = (line[1:].split()[0] if line[1:].split()
                                else line[1:]), []
            elif line:
                chunks.append(line)
    if name is not None:
        seqs.append((name, "".join(chunks)))
    return seqs


def find_ssrs(s, maxp=MAXP):
    """返回全部极大精确 SSR tract (start0, end0, period, motif, copies)"""
    n = len(s)
    tracts = []
    for p in range(1, maxp + 1):
        if n < MIN_COPIES * p:
            continue
        eq = bytearray(n - p)
        for i in range(n - p):
            eq[i] = s[i] == s[i + p]
        i = 0
        while i < len(eq):
            if not eq[i]:
                i += 1
                continue
            j = i
            while j < len(eq) and eq[j]:
                j += 1
            run = j - i
            if run >= 2 * p:  # copies >= 3
                copies = run // p + 1
                start, end = i, i + copies * p  # 只取完整拷贝
                motif = s[start:start + p]
                primitive = all(
                    p % q != 0 or motif[:q] * (p // q) != motif
                    for q in range(1, p))
                if primitive:
                    tracts.append((start, end, p, motif, copies))
            i = j
    tracts.sort()
    return tracts


def check(fasta, trfrs_csv):
    seqs = read_fasta(fasta)
    idx = {i + 1: (name, seq) for i, (name, seq) in enumerate(seqs)}

    trfrs = defaultdict(list)
    with open(trfrs_csv) as f:
        for row in csv.DictReader(f):
            trfrs[int(row["sequence_index"])].append((
                int(row["start"]) - 1, int(row["end"]),
                int(row["period"]), row["repeat_unit"],
                round(float(row["copy_number"]))))

    problems = []
    ref_total = 0
    ref_bases = out_bases = covered = 0
    for si in sorted(idx):
        name, seq = idx[si]
        ref = find_ssrs(seq)
        ref_total += len(ref)
        out = sorted(trfrs.get(si, []))

        # A. trfrs 记录自校验（精确性 + 极大性）
        for (a, b, p, motif, copies) in out:
            tag = f"[{name} {a+1}-{b} p={p} motif={motif}]"
            if seq[a:b] != motif * copies:
                problems.append(f"A1 序列不符 {tag}")
            if a - p >= 0 and seq[a - p:a] == motif:
                problems.append(f"A3 左侧可延伸 {tag}: 前缀={seq[a-p:a]}")
            if b + p <= len(seq) and seq[b:b + p] == motif:
                problems.append(f"A4 右侧可延伸 {tag}: 后缀={seq[b:b+p]}")

        # B. 碱基覆盖率
        mask_ref = bytearray(len(seq))
        for (a, b, p, m, c) in ref:
            mask_ref[a:b] = b"\x01" * (b - a)
        mask_out = bytearray(len(seq))
        for (a, b, p, m, c) in out:
            mask_out[a:b] = b"\x01" * (b - a)
        ref_bases += sum(mask_ref)
        out_bases += sum(mask_out)
        covered += sum(1 for x, y in zip(mask_ref, mask_out) if x and y)

        # C. 漏报的参考 tract
        for (a, b, p, motif, copies) in ref:
            if not any(o[0] <= a and o[1] >= b and o[2] == p for o in out):
                cov = sum(min(b, o[1]) - max(a, o[0])
                          for o in out if min(b, o[1]) > max(a, o[0]))
                problems.append(
                    f"C 漏报 tract ({a+1},{b},p={p},{motif}x{copies}) "
                    f"trfrs 覆盖率={cov/(b-a):.2f}")

    print(f"序列数={len(seqs)}  trfrs 记录={sum(len(v) for v in trfrs.values())}  "
          f"参考 tract={ref_total}  问题={len(problems)}")
    print(f"碱基覆盖: 参考 {ref_bases} bp, trfrs {out_bases} bp, "
          f"参考侧召回率 {covered/max(ref_bases,1)*100:.1f}%")
    for p in problems:
        print(p)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        for name, seq in read_fasta(sys.argv[1]):
            for (a, b, p, motif, copies) in find_ssrs(seq):
                print(f"{name}\t{a+1}\t{b}\t({motif}){copies}")
    else:
        check(sys.argv[1], sys.argv[2])
