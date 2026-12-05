"""Generate new triangle remainders after screening complete Gaussian charts."""
import argparse
import json
from math import gcd, prod
from pathlib import Path

from sympy import factorint, primerange

from reverse_projective_blocks import certified_prime
from search_triangle_gaussian_single_square import gaussian_charts, joint_failure, support_failure
from sieve_shared_reciprocal_classes import DATA


def local_residues():
    tables=[]
    for p,m in [(2,8),(3,27)]+[(p,p) for p in primerange(5,421) if p%4==3]:
        # Require a unit variable for strong Hensel at 2 and 3.
        powers={pow(a,6,m) for a in range(m)}
        units={pow(a,6,m) for a in range(m) if a%p}
        tables.append((m,{(a+b)%m for a in powers for b in units}))
    return tables


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start",type=int,default=40)
    parser.add_argument("--stop",type=int,default=110)
    parser.add_argument("--base-limit",type=int,default=200)
    parser.add_argument("--prime-limit",type=int,default=229)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    data=json.loads((DATA/"constructive_attachment_inputs.json").read_text(encoding="utf-8"))
    pool=data["triangle_pool"]
    if not 0<=args.start<args.stop<=len(pool) or not 1<=args.base_limit:
        parser.error("invalid pool slice or base bound")
    local=local_residues()
    tested=small=audited=0
    examined=[]
    for row in pool[args.start:args.stop]:
        A,B,F,G,K=(row[k] for k in ("A","B","F","G","K"))
        assert A*A+B*B==F*F and A*B*F==G**3*K
        for c in range(1,args.base_limit+1,2):
            if gcd(c,21)>1:
                continue
            N=3*K*K-c**6
            if N<=0:
                break
            tested+=1
            if any(N%m not in values for m,values in local):
                continue
            small+=1
            f={int(p):int(e) for p,e in factorint(N,limit=100000).items()}
            if not all((p==2 or p%4==1) and p<2**64 and certified_prime(p) for p in f):
                continue
            assert f.get(2)==1 and prod(p**e for p,e in f.items())==N
            audited+=1
            charts=gaussian_charts(N,f)
            remaining=[(a,b) for a,b in charts
                       if not support_failure(a,b,f) and not joint_failure(a,b,f,args.prime_limit)]
            if not remaining:
                continue
            a,b=remaining[0]
            assert F**6==A**6+B**6+(G*c)**6+(G**3*a)**2+(G**3*b)**2
            examined.append({**row,"c":c,"q":N,"factors":f,"r":a,"s":b,"remaining_gaussian_charts":remaining})
            print(row["m"],row["n"],c,len(remaining),flush=True)
    report={"pool_slice":[args.start,args.stop],"base_limit":args.base_limit,
            "prime_limit":args.prime_limit,"tested":tested,"passed_small":small,
            "factored_and_screened":audited,"triangle_seeds":examined}
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(tested,small,audited,len(examined))


if __name__=="__main__":
    main()
