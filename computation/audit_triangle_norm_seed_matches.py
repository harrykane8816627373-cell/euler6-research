"""Join the locally soluble triangle-square norm seeds to fixed left coefficients."""

import argparse
import json
import sys
from collections import Counter
from math import prod
from pathlib import Path

from sympy import primerange

from audit_split_norm_classes import pari_factors
from formal_denominator_joins import left_targets
from reverse_projective_blocks import certified_prime
from sieve_gaussian_ratio_lattices import integer_signature
from weighted_sixth_local_join import allowed_scales, controls


def partial_support(M,primes):
    N=M
    facts={}
    for p in primes:
        if N%p:
            continue
        e=0
        while N%p==0:
            N//=p
            e+=1
        facts[p]=e
    if 1<N<2**64 and certified_prime(N):
        facts[N]=1
        N=1
    assert prod(p**e for p,e in facts.items())*N==M
    return facts,N


def compare(M,targets,places,proved,cofactor):
    signatures={p:integer_signature(M,p) for p in places}
    counts={}
    hits=[]
    for mode,tag,R,support in targets:
        bucket=counts.setdefault(mode,Counter())
        obstacle=next((p for p in places if not allowed_scales(p,integer_signature(R,p),signatures[p])),None)
        if obstacle is None:
            extra=set(support)|set(proved)
            additional=tuple(sorted(extra-signatures.keys()))
            obstacle=next((p for p in additional
                           if not allowed_scales(p,integer_signature(R,p),integer_signature(M,p))),None)
        if obstacle is None:
            bucket["surviving"]+=1
            hits.append({"source":mode,"tag":tag,"R":str(R),"fully_locally_soluble":cofactor==1})
        else:
            bucket[str(obstacle)]+=1
    return counts,hits


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bank",type=Path,required=True)
    parser.add_argument("--older-coordinates",type=Path)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--trial-bound",type=int,default=10000)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.trial_bound<421:
        parser.error("trial bound must cover the small primes")
    controls()
    sys.set_int_max_str_digits(0)
    bank=json.loads(args.bank.read_text(encoding="utf-8"))
    places=tuple(primerange(2,422))
    small_primes=tuple(primerange(2,args.trial_bound+1))
    targets=left_targets()
    first=bank["small_bank"]
    second=[seed for q in bank["two_divisor_bank"] for seed in q["seeds"]]
    fact=pari_factors(args.gp,(int(row["M"]) for row in first))
    reports=[]
    for seed in first+second:
        M=int(seed["M"])
        known,cofactor=(fact[M],1) if M in fact else partial_support(M,small_primes)
        counts,hits=compare(M,targets,places,known,cofactor)
        reports.append({"M":str(M),"denominator":seed["denominator"],"factors":known,
                        "unfactored":str(cofactor),"first_obstructions":counts,"matches":hits})
    older=[]
    if args.older_coordinates:
        data=json.loads(args.older_coordinates.read_text(encoding="utf-8"))["seeds"]
        for item in data:
            M=int(item["N"])
            counts,hits=compare(M,targets,places,{},M)
            valuation,unit=integer_signature(M,5)
            older.append({"indices":item["indices"],"denominator":item["denominator"],
                          "signature_at_5":[valuation,unit],"first_obstructions":counts,"matches":hits})
    result={"trial_bound":args.trial_bound,"small_prime_limit":421,"target_count":len(targets),
            "current_seeds":reports,"older_seeds":older}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(len(reports),sum(r["unfactored"]=="1" for r in reports),
          sum(len(r["matches"]) for r in reports),sum(x["fully_locally_soluble"] for r in reports for x in r["matches"]),
          flush=True)


if __name__=="__main__":
    main()
