#!/usr/bin/env python3
"""Read split-prime valuations for certified twice-switched Gaussian points."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from math import gcd, prod
from pathlib import Path

from kq_local_points import InsufficientPrecision
from scan_gaussian_split_valuations import split_primes, x_multiple_mod
from search_gaussian_iterated_charts import A, local_values
from search_gaussian_multisection import exact_multiple, witness_seed
from verify_gaussian_multisection_modular import residue_w


def move_mod(s, t, alpha, index, inv6, modulus):
    n,d = s
    b,c = t
    scale = (d+alpha*n)*c % modulus
    a1 = alpha*b*d % modulus
    a2 = (alpha*d-inv6*n)*b % modulus
    x,z = x_multiple_mod(scale,(a1+a2)%modulus,a1*a2%modulus,index,modulus)
    return b*scale*z%modulus,c*x%modulus


def residual_mod(old, anchor, j, k, l, opposite, modulus):
    A0 = A.numerator*pow(A.denominator,-1,modulus) % modulus
    H = old.h**2
    inv2,inv3 = (pow(d,-1,modulus) for d in (2,3))
    s = residue_w(old,anchor,j,modulus)
    t = move_mod(s,(H.numerator%modulus,H.denominator%modulus),A0,k,inv2*inv3,modulus)
    if opposite:
        a,b = s
        c,d = t
        F2 = (b*d+A0*(a*d+b*c)) % modulus
        s,t = (a*d%modulus,F2),(c*b%modulus,F2)
        A0 = -A0
    w = move_mod(t,s,A0,l,inv2*inv3,modulus)
    a,b = t
    c,d = w
    den = b*d%modulus
    mixed = (a*d+b*c)%modulus
    delta = 3*inv2*inv2*mixed%modulus
    bracket = 25*inv3**3*delta*delta+3*(den+A0*mixed)*den-inv2*a*c*den
    return delta*bracket%modulus,pow(den,3,modulus)


def scan(indices, opposite, limit):
    j,k,l = indices
    old,P = witness_seed()
    anchor = exact_multiple(old,P,18) if j%18==0 else P
    index = j//18 if j%18==0 else j
    primes = split_primes(limit)
    tested = suspects = 0
    readings = []
    unresolved = []
    while group := list(islice(primes,48)):
        tested += len(group)
        modulus = prod(group)
        n,d = residual_mod(old,anchor,index,k,l,opposite,modulus)
        shared = gcd(modulus,n*d)
        if shared==1:
            continue
        for p in group:
            if shared%p:
                continue
            suspects += 1
            try:
                v,u,*_ = local_values(old,P,j,k,l,opposite,p,p**6)
            except InsufficientPrecision:
                unresolved.append(p)
                continue
            if v%6:
                readings.append([p,v,u//p**(v%6)%p])
    return {"indices":list(indices),"opposite":opposite,"tested_split_primes":tested,
            "flagged_for_padic_readout":suspects,"nonzero_valuation_mod_6":readings,
            "unresolved_primes":unresolved}


def controls(entries):
    old,P = witness_seed()
    for indices,opposite in entries:
        j,k,l = indices
        found = scan(indices,opposite,400)
        expected = []
        for p in split_primes(400):
            v,u,*_ = local_values(old,P,j,k,l,opposite,p,p**6)
            if v%6:
                expected.append([p,v,u//p**(v%6)%p])
            n,d = residual_mod(old,P,j,k,l,opposite,p)
            if n*d%p:
                assert v==0 and n*pow(d,-1,p)%p==u%p
        assert not found["unresolved_primes"]
        assert found["nonzero_valuation_mod_6"]==expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate",type=Path,nargs="?")
    parser.add_argument("--same",nargs=3,type=int,action="append",default=[])
    parser.add_argument("--only",nargs=3,type=int,action="append",default=[])
    parser.add_argument("--limit",type=int,default=5_000_000)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    entries = [(tuple(index),False) for index in args.same]
    if args.certificate:
        data=json.loads(args.certificate.read_text(encoding="utf-8"))
        entries.extend((tuple(row["indices"]),row["opposite_second"]) for row in data["witnesses"])
    if args.only:
        selected = set(map(tuple,args.only))
        entries = [entry for entry in entries if entry[0] in selected]
        if selected != {indices for indices,_ in entries}:
            parser.error("some --only entries were absent from the input")
    if not entries or args.workers<1 or args.limit<5:
        parser.error("valid seeds, a prime bound >=5 and positive worker count are required")
    controls(entries)
    with ProcessPoolExecutor(max_workers=min(args.workers,len(entries))) as pool:
        jobs = [pool.submit(scan,indices,opposite,args.limit) for indices,opposite in entries]
        rows = [job.result() for job in jobs]
    report={"prime_bound":args.limit,"batch_size":48,"witnesses":rows}
    document=json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__=="__main__":
    main()
