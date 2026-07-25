# -*- coding: utf-8 -*-
"""pancan_run_all.py — 总控：ssGSEA → 模块A → B → C → D（参数=癌种清单，默认COAD LIHC LUAD）
用法: python pancan_run_all.py [CANCER ...]
每步子进程执行并实时输出；任一步失败即停并报告。随机种子统一42（各模块内部固定）。
"""
import os, subprocess, sys, time

CODE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
CANCERS = sys.argv[1:] or ["COAD", "LIHC", "LUAD"]

STEPS = [
    ("模块A HMS筛选", ["pancan_05_moduleA.py"] + CANCERS),
    ("模块B 四象限", ["pancan_06_moduleB.py"] + CANCERS),
    ("模块C 交互检验+置换", ["pancan_07_moduleC.py"] + CANCERS),
    ("模块D 补偿基因", ["pancan_08_moduleD.py"] + CANCERS),
]

def main():
    t0 = time.time()
    # ssGSEA 为全 33 癌种一次性脚本，仅在无产物时运行
    need_ssgsea = any(
        not os.path.exists(os.path.join(CODE, "..", "data", "processed", "pancan",
                                        f"{c}_m6a_scores.tsv")) for c in CANCERS)
    if need_ssgsea:
        STEPS.insert(0, ("ssGSEA 33癌种打分", ["pancan_04_ssgsea.py"]))
    for name, args in STEPS:
        print(f"\n===== {name} =====", flush=True)
        r = subprocess.run([PY, os.path.join(CODE, args[0])] + args[1:])
        if r.returncode != 0:
            print(f"FAILED: {name} (code={r.returncode})", flush=True)
            sys.exit(r.returncode)
    print(f"\n全部完成，总耗时 {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
