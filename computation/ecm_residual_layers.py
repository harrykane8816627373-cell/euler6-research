#!/usr/bin/env python3
"""Resume the unresolved residuals with bounded GMP-ECM curves and exact certificates."""

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from math import gcd, prod
from pathlib import Path
from time import perf_counter

from sympy import isprime

from audit_elliptic_residuals import (
    algebraic_blocks,
    cached_candidates,
    inspect,
    pari,
    partial_factors,
    split_support,
)
from search_seven_specializations import local_tables


def norm_root(value, bit_limit=1600):
    """Find a verifiable square root of -1 without assuming primality."""
    if value % 4 != 1 or value.bit_length() > bit_limit:
        return 0
    power = value - 1
    exponent = (power & -power).bit_length() - 1
    odd_part = power >> exponent
    for base in range(2, 8):
        x = pow(base, odd_part, value)
        for _ in range(exponent - 1):
            square = x*x % value
            if square == value-1:
                return x
            if square == 1:
                break
            x = square
    return 0


def ecm_curve(tool, value, b1, b2, seconds, layer):
    sigma = 6 + (value % 2147483600) + layer
    try:
        result = subprocess.run([tool, "-q", "-sigma", str(sigma), str(b1), str(b2)],
                                input=f"{value}\n", text=True, capture_output=True, timeout=seconds)
    except subprocess.TimeoutExpired:
        return [], "timeout"
    divisors = sorted({q for token in result.stdout.split() if token.isascii() and token.isdecimal()
                       and 1 < (q := int(token)) < value and value % q == 0})
    if divisors:
        return divisors, "split"
    if result.returncode != 0:
        return [], f"execution error {result.returncode}"
    return [], "no factor"


def refine(tool, value, seconds):
    if norm_root(value):
        return [value], ["norm certificate"]
    pieces, statuses = [value], []
    for layer,(b1,b2,limit) in enumerate(((1000,10000,30000),(5000,100000,2400))):
        if value.bit_length() > limit:
            continue
        divisors, status = ecm_curve(tool,value,b1,b2,seconds,layer)
        statuses.append(status)
        for divisor in divisors:
            pieces = split_support(pieces,divisor)
        if len(pieces)>1 or status.startswith("execution error"):
            break
    assert prod(pieces)==value
    return pieces,statuses


def certified_prime(value, gp):
    if value < 2**64:
        return bool(isprime(value))
    if value.bit_length()>600 or not isprime(value):
        return False
    try:
        return pari(gp,f"print(isprime({value})); quit(0);\n",timeout=20).strip()=="1"
    except subprocess.TimeoutExpired:
        return False


def check_initial(factors, gp):
    alleged = {q for rows in factors.values() for q,_,proved,_ in rows if proved}
    assert all(certified_prime(q,gp) for q in alleged)
    for block, rows in factors.items():
        assert prod(q**e for q,e,_,_ in rows)==block
        assert all(not root or (root*root+1)%q==0 for q,_,_,root in rows)
        assert all(gcd(q,r)==1 for i,(q,_,_,_) in enumerate(rows) for r,_,_,_ in rows[:i])


def run(args):
    start = perf_counter()
    with args.previous.open(encoding="utf-8",newline="") as f:
        ids = {(tuple(int(row[key]) for key in ("seed_f","seed_a","seed_r","seed_s")),int(row["multiple"]))
               for row in csv.DictReader(f) if row["status"]=="unresolved factorization"}
    candidates = [c for c in cached_candidates(args.candidates) if (c.seed,c.multiple) in ids]
    assert len(candidates)==len(ids)
    split = [algebraic_blocks(c) for c in candidates]
    if args.factor_cache and args.factor_cache.exists():
        factors = {int(k):v for k,v in json.loads(args.factor_cache.read_text(encoding="utf-8")).items()}
        check_initial(factors,args.gp)
    else:
        factors = partial_factors((b for blocks in split for b in blocks),args.gp,10000000,155,1600)
        if args.factor_cache:
            args.factor_cache.write_text(json.dumps(factors),encoding="utf-8")
    assert {b for blocks in split for b in blocks} <= factors.keys()
    values = sorted({q for blocks in split for block in blocks for q,e,proved,root in factors[block]
                     if not proved and not root and e%6})
    # Positive check of the external factor finder. Its mathematical output is
    # used only after exact divisibility is checked.
    control = 1009*1000003
    assert any(q in (1009,1000003) for q in ecm_curve(args.ecm,control,1000,10000,5,0)[0])
    trials = {}
    start_ecm = perf_counter()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for value,result in zip(values,pool.map(lambda q: refine(args.ecm,q,args.seconds),values)):
            trials[value] = result
    counts = Counter(status for _,statuses in trials.values() for status in statuses)
    print(f"Cofactors={len(values)}; ECM layer seconds={perf_counter()-start_ecm:.3f}",dict(counts),flush=True)
    exceptional = {q for pieces,statuses in trials.values() if "split" in statuses for q in pieces}
    info = {p:(certified_prime(p,args.gp),norm_root(p)) for p in exceptional}
    revised = {}
    for block,rows in factors.items():
        out = []
        for q,e,proved,root in rows:
            pieces,statuses = trials.get(q,([q],[]))
            if len(pieces) == 1:
                out.append((q,e,proved,root))
            else:
                out.extend((value,e,*info[value]) for value in pieces)
        revised[block] = out
        assert prod(q**e for q,e,_,_ in out)==block
    tables = list(local_tables())
    with args.report.open("w",encoding="utf-8",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("seed_f","seed_a","seed_r","seed_s","multiple","status","ecm_timeouts","ecm_errors","certificate"))
        totals = Counter()
        for c,blocks in zip(candidates,split):
            status,certificate = inspect(c,tables,blocks,revised)
            if status in ("local inert prime","local inert parity"):
                q,e = certificate
                assert c.residual % q**e == 0 and gcd(q,c.residual//q**e)==1
                assert q % 4 == 3
            stats = [s for block in blocks for q,_,_,_ in factors[block] for s in trials.get(q,([],[]))[1]]
            totals[status] += 1
            writer.writerow((*c.seed,c.multiple,status,stats.count("timeout"),
                             sum(s.startswith("execution error") for s in stats),
                             ":".join(map(str,certificate))))
    print(dict(totals),f"total seconds={perf_counter()-start:.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ecm",default="ecm")
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--candidates",type=Path,required=True)
    parser.add_argument("--previous",type=Path,default=Path(__file__).with_name("data")/"elliptic_residual_audit.csv")
    parser.add_argument("--factor-cache",type=Path)
    parser.add_argument("--report",type=Path,required=True)
    parser.add_argument("--seconds",type=float,default=2)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    if args.seconds<=0 or args.workers<1:
        parser.error("positive timeout and worker count required")
    sys.set_int_max_str_digits(0)
    run(args)
