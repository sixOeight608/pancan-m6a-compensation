# -*- coding: utf-8 -*-
"""pancan_02a_decompress.py — 泛癌甲基化 14GB gz 分段解压（argv: part=1|2）
part1: 输出前 20GB；part2: 丢弃前 20GB 解压输出、写出剩余（重新解压一趟）。
python zlib 实测 175MB/s，远快于 zcat CLI。"""
import os, sys, time, zlib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GZ = os.path.join(ROOT, "data", "raw", "pancan",
                  "jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.gz")
OUT = os.path.join(ROOT, "data", "processed", "pancan", "_methyl_plain.tsv")
PART = int(sys.argv[1])
SKIP = os.path.getsize(OUT) if (PART == 2 and os.path.exists(OUT)) else 0
LIMIT = 20 * 1024**3 if PART == 1 else None

t0 = time.time()
d = zlib.decompressobj(31)
written, skipped, eof = 0, 0, False
mode = "wb" if PART == 1 else "ab"
if PART == 2 and SKIP < 20 * 1024**3:
    raise SystemExit("part1 缺失或过小")
with open(GZ, "rb") as f, open(OUT, mode) as o:
    while True:
        if LIMIT is not None and written >= LIMIT:
            break
        blk = f.read(8 * 1024 * 1024)
        if not blk:
            eof = True
            break
        chunk = d.decompress(blk)
        if skipped < SKIP:
            need = SKIP - skipped
            if len(chunk) <= need:
                skipped += len(chunk)
                continue
            chunk = chunk[need:]
            skipped = SKIP
        o.write(chunk)
        written += len(chunk)
print({"part": PART, "written_GB": round(written / 1024**3, 2),
       "elapsed_s": round(time.time() - t0, 1), "eof": eof})
