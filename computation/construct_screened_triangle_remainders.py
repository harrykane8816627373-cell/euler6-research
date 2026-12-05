"""Generate new triangle remainders after screening complete Gaussian charts."""
import argparse
import json
from math import gcd, prod
from pathlib import Path

from sympy import factorint, primerange

from audit_gaussian_sixth_factor_transfer import audit_transfers, sixth_free_part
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
    parser.add_argument("--input",type=Path,default=DATA/"constructive_attachment_inputs.json")
    parser.add_argument("--start",type=int,default=40)
    parser.add_argument("--stop",type=int,default=110)
    parser.add_argument("--base-limit",type=int,default=200)
    parser.add_argument("--prime-limit",type=int,default=229)
    parser.add_argument("--factor-transfer",action="store_true")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    data=json.loads(args.input.read_text(encoding="utf-8"))
    pool=data["triangle_pool"]
    if not 0<=args.start<args.stop<=len(pool) or not 1<=args.base_limit:
        parser.error("invalid pool slice or base bound")
    local=local_residues()
    tested=small=audited=passed_first=0
    examined=[]
    rejected=[]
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
            reduced,factors,scale=sixth_free_part(N,f) if args.factor_transfer else (N,f,1)
            charts=gaussian_charts(reduced,factors)
            remaining=[(a,b) for a,b in charts
                       if not support_failure(a,b,factors) and not joint_failure(a,b,factors,args.prime_limit)]
            if not remaining:
                continue
            passed_first+=1
            extra={"sixth_scale":scale} if scale>1 else {}
            a,b=remaining[0]
            if args.factor_transfer:
                branches=audit_transfers(remaining,factors,args.prime_limit)
                transfers=[b for b in branches if b["obstruction"] is None]
                if transfers:
                    a,b=transfers[0]["anchor"]
                    extra["remaining_transfers"]=transfers
            r,s=a*scale**3,b*scale**3
            assert F**6==A**6+B**6+(G*c)**6+(G**3*r)**2+(G**3*s)**2
            seed={**row,"c":c,"q":N,"factors":f,"r":r,"s":s}
            if args.factor_transfer and not transfers:
                rejected.append({**seed,"branches":branches,**extra})
                continue
            examined.append({**seed,"remaining_gaussian_charts":remaining,**extra})
            print(row["m"],row["n"],c,len(remaining),
                  len(extra["remaining_transfers"]) if args.factor_transfer else "",flush=True)
    report={"pool_slice":[args.start,args.stop],"base_limit":args.base_limit,
            "prime_limit":args.prime_limit,"tested":tested,"passed_small":small,
            "factored_and_screened":audited,"triangle_seeds":examined}
    if args.factor_transfer:
        report["passed_first_orientation_sieve"]=passed_first
        report["rejected_at_factor_transfer"]=rejected
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(tested,small,audited,len(examined))


if __name__=="__main__":
    main()
