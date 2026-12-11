#!/usr/bin/env python
"""
Build the Step C vs local-floor summary table from 08's raw output, instead of
copying numbers into a markdown file by hand.

    python 28_boot_summary.py <08 output file> [<08 output file> ...] [--md out.md]

Why. On 2026-12-09 the summary results/stepc_boot_vslocal.md was written by
hand from 08's output. Re-running the same bootstrap on 2026-12-11 (08 is
deterministic -- the across-seed means do not even depend on its RNG) showed
three cells that had never matched the output: a drug_r of -0.1379 that is
-0.1327, an RMSE of +0.0317 that is +0.0313, and an RMSE left as "--" that is
+0.0876. Worse, the raw output those cells came from was gone: 26 truncates
its output file on every run, and the LDO run overwrote the LPO/LCO one. A
summary that cannot be regenerated from a file is prose, and prose is not
checked.

Input: any number of files containing 08's text output, each block headed by
`===== <dir>  (mode <MODE>) =====` (26_boot_vslocal.sh and a plain loop both
print this). A later file overrides an earlier one for the same <dir>, so a
re-run can be appended. A block cut off before its summary (a run killed by a
reboot) is ignored and reported.

Every number in the table is followed by its source as file:line.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

HEAD = re.compile(r"^===== (?P<dir>\S+)\s+\(mode (?P<mode>\w+)\) =====")
STAT = re.compile(r"^\s+(?P<metric>RMSE|drug_r)\s+Δ 평균 (?P<mean>[-+]\d+\.\d+)\s+"
                  r"\(seed 간 표준편차 (?P<sd>\d+\.\d+)\)\s+모델 우세 (?P<win>\d+)/(?P<n>\d+) seed"
                  r"\s+·\s+1-표본 t 검정 p=(?P<p>\d+\.\d+)")
WITHIN = re.compile(r"seed 내 bootstrap에서 유의: RMSE (?P<r>\d+)/\d+ · drug_r (?P<d>\d+)/\d+")
VERDICT = re.compile(r"^\s+판정: (?P<v>[^—]+?)\s*(—|$)")
DIR = re.compile(r"^xsboot_(?P<train>[A-Za-z0-9]+?)(?:_nz)?_(?P<mode>LPO|LCO|LDO)_(?P<test>[A-Za-z0-9]+?)"
                 r"(?:_(?P<part>seen|unseen))?_vslocal$")
PART = {None: "full", "seen": "본 약물", "unseen": "미지 약물"}
ORDER = {"full": 0, "본 약물": 1, "미지 약물": 2}


def parse(path: Path) -> tuple[dict, list[str]]:
    blocks, incomplete = {}, []
    cur = None
    for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if m := HEAD.match(line):
            if cur and not {"RMSE", "drug_r"} <= set(cur):
                incomplete.append(cur["dir"])
            cur = {"dir": m["dir"], "mode": m["mode"], "file": path.name, "line": i}
            blocks[m["dir"]] = cur
            continue
        if cur is None:
            continue
        if m := STAT.match(line):
            cur[m["metric"]] = {k: m[k] for k in ("mean", "sd", "win", "n", "p")} | {"line": i}
        elif m := WITHIN.search(line):
            cur["within"] = (int(m["r"]), int(m["d"]))
        elif "판정" not in cur and (m := VERDICT.match(line)):
            cur["판정"] = m["v"].strip()
    if cur and not {"RMSE", "drug_r"} <= set(cur):
        incomplete.append(cur["dir"])
    for d in incomplete:
        blocks.pop(d, None)
    return blocks, incomplete


def label(d: str) -> tuple[str, str, int]:
    m = DIR.match(d)
    if not m:
        return d, "?", 9
    part = PART[m["part"]]
    return f"{m['train']} {m['mode']} → {m['test']}", part, ORDER[part]


def cell(s: dict) -> str:
    return f"{s['mean']} (sd {s['sd']}, {s['win']}/{s['n']}, t p={s['p']})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--md", type=Path)
    a = ap.parse_args()

    merged, notes = {}, []
    for f in a.files:
        blocks, incomplete = parse(f)
        for d in incomplete:
            notes.append(f"{f.name}: {d} — 요약 전에 끊긴 블록, 무시")
        merged.update(blocks)
    if not merged:
        sys.exit("완결된 08 블록이 없다")

    rows = sorted(merged.values(), key=lambda b: (label(b["dir"])[0], label(b["dir"])[2]))
    out = ["| 방향 · split | 부분 | RMSE Δ (seed 간 sd, 모델 우세, t p) | drug_r Δ (seed 간 sd, 모델 우세, t p) "
           "| seed 내 유의 (RMSE · drug_r) | 08 판정 | 출처 |",
           "|---|---|---|---|---|---|---|"]
    for b in rows:
        name, part, _ = label(b["dir"])
        w = b.get("within", ("?", "?"))
        out.append(f"| {name} | {part} | {cell(b['RMSE'])} | {cell(b['drug_r'])} | "
                   f"{w[0]}/{b['RMSE']['n']} · {w[1]}/{b['drug_r']['n']} | {b.get('판정', '?')} | "
                   f"`{b['file']}:{b['RMSE']['line']}` |")
    worse = sum(float(b["RMSE"]["mean"]) > 0 for b in rows)
    out.append("")
    out.append(f"RMSE Δ > 0 (모델이 local floor 보다 나쁨): {worse}/{len(rows)} 행.")
    if notes:
        out.append("")
        out += [f"- {n}" for n in notes]
    text = "\n".join(out)
    print(text)
    if a.md:
        a.md.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
