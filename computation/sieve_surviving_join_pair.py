"""Intersect direct and reciprocal two-cover labels on the same sextic residue."""

import argparse
import json
from functools import reduce
from operator import xor
from pathlib import Path

from sympy import primerange

from audit_imaginary_weighted_joins import DATA
from sieve_large_join_two_cover_labels import local_cover_samples, verify_basis
from sieve_rank_three_two_covers import finite_labels


def possible_pairs(M,R,p,scale0,scale1,label0,label1):
    powers={v**6%p:v for v in range(p)}
    answer=set()
    u=pow(M,-1,p)
    ax=-M*pow(scale0,-2,p)%p
    ay=-M*M*pow(scale0,-3,p)%p
    bx=M*R*pow(scale1,-2,p)%p
    by=M*M*R*pow(scale1,-3,p)%p
    for z in range(p):
        s=powers.get((R*z**6-1)*u%p)
        if s is None:
            continue
        if z:
            direct=(ax*pow(z,-2,p)%p,ay*pow(s*pow(z,-1,p)%p,3,p)%p)
        else:
            direct=None
        reciprocal=bx*z*z%p,by*pow(s,3,p)%p
        answer.add((label0(direct),label1(reciprocal)))
    s=powers.get(R*u%p)
    if s is not None:
        answer.add((label0((0,ay*pow(s,3,p)%p)),0))
    return answer


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prime-limit",type=int,default=2500)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    old=json.loads((DATA/"large_join_elliptic_quotients.json").read_text(encoding="utf-8"))["rows"]
    row=next(r for r in old if r["tag"]==[4192,13453])
    C=[next(q for q in row["quotients"] if (q["chart"],q["direction"])==(2,mode))
       for mode in ("direct","reciprocal")]
    originals=[json.loads((DATA/s).read_text(encoding="utf-8"))["rows"][0]
               for s in ("weighted_4192_direct_two_cover.json","weighted_4192_two_cover.json")]
    M,K=map(int,(row["M"],row["K"]))
    R=3*K*K
    B0,B1=(int(q["B"]) for q in C)
    s0,s1=(int(q["scale"]) for q in C)
    bases=[verify_basis(a["basis"],int(q["B"])) for a,q in zip(originals,C,strict=True)]
    candidates={(j,k) for j in originals[0]["surviving_classes"] for k in originals[1]["surviving_classes"]}
    records=[]
    checked=0
    for p in primerange(5,args.prime_limit+1):
        if M*K%p==0:
            continue
        r0,l0=finite_labels(B0,p)
        r1,l1=finite_labels(B1,p)
        if not r0 or not r1:
            continue
        S0=local_cover_samples(bases[0],p,l0)
        S1=local_cover_samples(bases[1],p,l1)
        if S0 is None or S1 is None:
            continue
        checked+=1
        possible=possible_pairs(M,R,p,s0,s1,l0,l1)
        def label(mask,samples):
            return reduce(xor,(v[-1] for j,v in enumerate(samples) if mask&(1<<j)),0)
        new={(j,k) for j,k in candidates if (label(j,S0),label(k,S1)) in possible}
        if new!=candidates:
            records.append({"p":p,"samples":[S0,S1],"allowed_label_pairs":sorted(possible),
                            "surviving_pairs":sorted(new)})
        candidates=new
        if not candidates:
            break
    result={"tag":row["tag"],"prime_limit":args.prime_limit,"places_tested":checked,
            "sieve":records,"surviving_pairs":sorted(candidates),"excluded_all_heights":not candidates}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result)


if __name__=="__main__":
    main()
