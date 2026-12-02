#!/usr/bin/env python3
"""Verify a fixed right 7-unit search and bound deeper seventh-place charts."""

import argparse
import json
from math import gcd, isqrt
from pathlib import Path

from sieve_gaussian_ratio_lattices import gauss_reduce, lattice_pairs
from verify_fixed_sixth_scale_search import MODULI, check_window, seventh_fibers


DATA = Path(__file__).with_name("data")


def unit_count(n, power, modulus):
    while n % power == 0:
        n //= power
    return n % modulus


def triple_tables():
    result = {}
    for m in MODULI:
        powers = {pow(x,6,m) for x in range(m)}
        pairs = {(a+b)%m for a in powers for b in powers}
        result[m] = {(a+b)%m for a in powers for b in pairs}
    return result


def triple_possible(n, tables):
    return 1<=unit_count(n,64,8)<=3 and 1<=unit_count(n,729,9)<=3 and all(
        n%m in values for m,values in tables.items())


def positive_row(F, q, D):
    gap = F**6-D*q**6
    if gcd(F,42)!=1 or gap<=0:
        return None
    if (q%2 and gap%64) or (q%3 and gap%729):
        return None
    return gap


def audit_pinned(window, x, y, tables):
    low,high = window["F_min"],window["F_max"]
    D = x**6+y**6
    modulus = 7**6
    active = x if x%7 else y
    fibers = seventh_fibers()
    rows = [dict(scales=0,F_choices=0,cyclotomic_factors=[0]*4,after_seventh=0,
                 seventh_all_nonunits=0,after_triple_moduli=0) for _ in range(4)]
    for q in range(1,(high-1)//y+1):
        if D*q**6>=high**6:
            break
        if q%7==0 or any(sum(t*q%p!=0 for t in (x,y))>1 for p in (2,3)):
            continue
        branch = (q%2==0)+2*(q%3==0)
        row = rows[branch]
        row["scales"] += 1
        inverse = pow(active*q,-1,7)
        floor = max(low,y*q+1)
        for residue in fibers[pow(active*q,6,modulus)]:
            for F in range(floor+(residue-floor)%modulus,high+1,modulus):
                gap = positive_row(F,q,D)
                if gap is None:
                    continue
                z = F*inverse%7
                k = 0 if z==1 else 1 if z==6 else 2 if (z*z+z+1)%7==0 else 3
                row["F_choices"] += 1
                row["cyclotomic_factors"][k] += 1
                N,rem = divmod(gap,modulus)
                assert rem==0
                if not 1<=unit_count(N,modulus,7)<=3:
                    continue
                row["after_seventh"] += 1
                row["seventh_all_nonunits"] += N%7==0
                row["after_triple_moduli"] += triple_possible(N,tables)
    for a,b in zip(rows,window["branches"]):
        assert all(b[key]==value for key,value in a.items()), (low,high,a,b)


def least_depth_height(x, y, depth, tables):
    """Find the first point of each necessary test in the weighted congruence lattices."""
    D = x**6+y**6
    roots = [r for r in range(1,7) if (r**6-D)%7==0]
    assert len(roots)==6
    modulus = 7
    for _ in range(6*depth-1):
        roots = [r+modulus*((D-r**6)//modulus*pow(6*r**5,-1,7)%7) for r in roots]
        modulus *= 7
    assert all((r**6-D)%modulus==0 for r in roots)
    bases = [gauss_reduce((modulus,0),(r,y)) for r in roots]
    height = 2*isqrt(y*modulus)
    while True:
        core, extra = [], []
        for index,basis in enumerate(bases):
            for F,Y in lattice_pairs(*basis,height,primitive=False):
                q,remainder = divmod(Y,y)
                assert remainder==0 and (F-roots[index]*q)%modulus==0
                if q%7==0:
                    continue
                gap = positive_row(F,q,D)
                if gap is None:
                    continue
                row = (F,q,index)
                core.append(row)
                N = gap//modulus
                if 1<=unit_count(N,7**6,7)<=3 and triple_possible(N,tables):
                    extra.append(row)
        if extra:
            break
        height *= 2
    return {"depth":depth,"modulus":modulus,"roots":roots,"reduced_bases":bases,"certified_height":height,
            "minimum_congruences":min(core),"minimum_after_triple_residues":min(extra),
            "congruence_candidates":len(core),"triple_residue_candidates":len(extra)}


def load_windows(path, right_unit):
    rows = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(rows,dict):
        key = "right_unit_windows" if right_unit else "left_unit_windows"
        rows = rows.get(key,[rows])
    expected = 1
    for row in rows:
        assert row["F_min"]==expected and row["F_max"]>=expected and row["ratio"]==[40,189]
        assert row.get("right_unit_at_7",False)==right_unit
        assert len(row["branches"])==4 and all(b["mask"]==i and b["enabled"]==1 and b["hits"]==0
                                               for i,b in enumerate(row["branches"]))
        expected = row["F_max"]+1
    return rows


def totals(windows):
    result = []
    for branch in range(4):
        rows = [row["branches"][branch] for row in windows]
        values = {"mask":branch,"scales":rows[-1]["scales"]}
        for key,example in rows[-1].items():
            if key in ("mask","enabled","scales"):
                continue
            values[key] = ([sum(row[key][i] for row in rows) for i in range(len(example))]
                           if isinstance(example,list) else sum(row[key] for row in rows))
        result.append(values)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left_unit_windows",type=Path)
    parser.add_argument("right_unit_windows",type=Path)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=DATA/"fixed_40_189_all_scales.json")
    args = parser.parse_args()
    left = load_windows(args.left_unit_windows,False)
    right = load_windows(args.right_unit_windows,True)
    F_max = left[-1]["F_max"]
    assert F_max==right[-1]["F_max"]
    tables = triple_tables()
    for window in right:
        audit_pinned(window,40,189,tables)
    controls = [check_window(args.exe.resolve(),lo,hi,40,189)
                for lo,hi in ((1,5000),(39951,40000),(149981,150000),(F_max-2,F_max)) if hi<=F_max]
    depths = [least_depth_height(40,189,k,tables) for k in range(2,6)]
    report = {"right_ratio":[40,189],"F_max":F_max,"left_unit":totals(left),"right_unit":totals(right),
              "left_unit_short_audits":controls,"right_unit_full_projection_audit":True,
              "deep_lattice":depths,"left_unit_windows":left,"right_unit_windows":right}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"left":report["left_unit"],"right":report["right_unit"],
                      "minimum_depths":[(i["depth"],i["minimum_congruences"],i["minimum_after_triple_residues"])
                                        for i in depths]},indent=2))


if __name__=="__main__":
    main()
