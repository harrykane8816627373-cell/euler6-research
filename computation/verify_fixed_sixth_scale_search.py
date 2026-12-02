#!/usr/bin/env python3
"""Combine a fixed-ratio sweep and independently audit small windows."""

import argparse
import json
import subprocess
from collections import defaultdict
from functools import cache
from math import gcd
from pathlib import Path

from search_elliptic_quadruples import certify_candidate


MODULI = (13,19,31,49,5,11,17,37,43,61,73,79,97,125,169)


@cache
def seventh_fibers():
    modulus = 7**6
    fibers = defaultdict(list)
    for A in range(1,modulus):
        if A%7:
            fibers[pow(A,6,modulus)].append(A)
    return fibers


def audit_window(low, high, x, y):
    powers = [i**6 for i in range(high+1)]
    small = {powers[i]: i for i in range(7,high,7)}
    bounds = {m: {(a+b)%m for a in {pow(i,6,m) for i in range(m)}
                  for b in {pow(i,6,m) for i in range(m)}} for m in MODULI}
    counts = [dict(scales=0,F_choices=0,positive=0,after_pair_moduli=0,hits=0) for _ in range(4)]
    D = x**6+y**6
    fibers = seventh_fibers()
    for q in range(7,(high-1)//y+1,7):
        target = D*q**6
        if target>=powers[high]:
            break
        branch = (q%2==0)+2*(q%3==0)
        if sum(a*q%2!=0 for a in (x,y))>1 or sum(a*q%3!=0 for a in (x,y))>1:
            continue
        row = counts[branch]
        row["scales"] += 1
        for F in range(max(low,y*q+1),high+1):
            if gcd(F,42)!=1 or powers[F]<=target:
                continue
            if any(q%p and (powers[F]-target)%p**6 for p in (2,3)):
                continue
            row["F_choices"] += 1
            for a0 in fibers[powers[F]%(7**6)]:
                for A in range(a0,F,7**6):
                    if powers[A]+target>=powers[F]:
                        break
                    if any(A%p and (q%p or (powers[F]-powers[A])%p**6) for p in (2,3)):
                        continue
                    row["positive"] += 1
                    residual = powers[F]-powers[A]-target
                    assert residual%7**6==0
                    if any(residual//7**6%m not in bounds[m] for m in MODULI):
                        continue
                    row["after_pair_moduli"] += 1
                    for B in range(7,F,7):
                        if 2*powers[B]>residual:
                            break
                        C = small.get(residual-powers[B])
                        if C is None:
                            continue
                        values = A,B,C,x*q,y*q
                        if all(sum(t%p!=0 for t in values)==1 for p in (2,3,7)):
                            certify_candidate((F,A,B,C),(x*q,y*q))
                            row["hits"] += 1
    return counts


def check_window(executable, low, high, x, y):
    run = subprocess.run([str(executable),str(low),str(high),str(x),str(y),"15"],
                         text=True, capture_output=True, check=True)
    expected = audit_window(low,high,x,y)
    observed = json.loads(run.stderr)["branches"]
    assert len(observed)==len(expected) and all(all(actual[key]==value for key,value in control.items())
               for actual,control in zip(observed,expected))
    return {"F_min":low,"F_max":high,"counts":expected}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranges",type=Path)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    windows = json.loads(args.ranges.read_text(encoding="utf-8-sig"))
    if isinstance(windows,dict):
        windows = windows.get("windows",[windows])
    x,y = windows[0]["ratio"]
    assert x%7 and y%7 and gcd(x,y)==1
    expected_min = 1
    for window in windows:
        assert window["ratio"]==[x,y] and window["scale_multiple"]==7 and window["F_min"]==expected_min
        assert window["F_min"]<=window["F_max"] and len(window["branches"])==4
        assert all(row["enabled"] and row["mask"]==i for i,row in enumerate(window["branches"]))
        expected_min = window["F_max"]+1
    fields = "F_choices","positive","after_pair_moduli","exact_last_targets","hits"
    totals = [{"mask":i,"scales":windows[-1]["branches"][i]["scales"],
               **{key:sum(w["branches"][i][key] for w in windows) for key in fields}} for i in range(4)]
    # Data for this zero-hit sweep require no candidate CSV.
    assert all(row["hits"]==0 for row in totals)
    audit_ranges = [(1,4000),(39951,40000),(149981,150000),(expected_min-3,expected_min-1)]
    audits = [check_window(args.exe.resolve(),low,high,x,y)
              for low,high in audit_ranges if y<high<expected_min]
    report = {"right_ratio":[x,y],"F_max":expected_min-1,"branches":totals,
              "audits":audits,"windows":windows}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(totals,indent=2))


if __name__=="__main__":
    main()
