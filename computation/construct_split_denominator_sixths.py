"""Generate actual two-sixth pairs with the denominator split between both factors."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path

from sympy import integer_nthroot, primerange

from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import integer_signature, reduce_basis
from sieve_shared_reciprocal_classes import DATA


def hensel_roots(p,degree):
    # The two factors of x^6+1 are x^2+1 and x^4-x^2+1.
    def f(x):
        return x*x+1 if degree==4 else x**4-x*x+1
    def df(x):
        return 2*x if degree==4 else 4*x**3-2*x
    roots=[r for r in range(1,p) if f(r)%p==0]
    assert len(roots)==(2 if degree==4 else 4)
    m=p
    for _ in range(5):
        roots=[r+m*(-(f(r)//m)*pow(df(r),-1,p)%p) for r in roots]
        m*=p
    assert all((pow(r,6,m)+1)%m==0 for r in roots)
    return m,roots


def pair_bank(p,q,bound,kept):
    m,roots4=hensel_roots(p,4)
    n,roots12=hensel_roots(q,12)
    den=p*q
    modulus=m*n
    pairs=set()
    for r,s in product(roots4,roots12):
        root=r+m*((s-r)*pow(m,-1,n)%n)
        a,b=reduce_basis(modulus,root)
        for i,j in product(range(-bound,bound+1),repeat=2):
            u,v=sorted((abs(i*a[0]+j*b[0]),abs(i*a[1]+j*b[1])))
            if not u or gcd(u,v)>1 or gcd(u*v,42*den)>1:
                continue
            assert (u*u+v*v)%m==0
            assert (u**4-u*u*v*v+v**4)%n==0
            total,extra=divmod(u**6+v**6,den**6)
            assert extra==0
            pairs.add((total,u,v))
    return [{"N":str(N),"numerators":[u,v],"denominator":den,"linear_prime":p,"quartic_prime":q}
            for N,u,v in sorted(pairs)[:kept]]


PRIMES=(2,3,5,7,13,19,31,37,43,61,73)


def compare(bank,pool,c_bound,save_rejections=False):
    tab=defaultdict(list)
    def key(x):
        return tuple(integer_signature(x,p) for p in PRIMES)
    for r in bank:
        tab[key(int(r["N"]))].append(r)
    targets=collisions=0
    hits=[]
    rejections=[]
    later_primes=tuple(p for p in primerange(5,501) if p not in PRIMES) if save_rejections else ()
    for t in pool:
        A,B,F,G,K=(t[k] for k in ("A","B","F","G","K"))
        assert F*F==A*A+B*B and A*B*F==G**3*K
        for c in range(1,c_bound+1,2):
            N=3*K*K-c**6
            if N<=0:
                break
            if gcd(c,21)>1:
                continue
            targets+=1
            for r in tab.get(key(N),()):
                collisions+=1
                M=int(r["N"])
                ratio=Fraction(N,M)
                numerator,exact_num=integer_nthroot(ratio.numerator,6)
                denominator,exact_den=integer_nthroot(ratio.denominator,6)
                if not (exact_num and exact_den):
                    if save_rejections:
                        witness=next((p for p in later_primes if integer_signature(N,p)!=integer_signature(M,p)),None)
                        rejections.append({"triangle":[t["m"],t["n"],c],"target":str(N),"pair":r,
                                           "obstruction_prime":witness,
                                           "sixth_root_floors":[str(numerator),str(denominator)]})
                    continue
                d=r["denominator"]
                u,v=r["numerators"]
                s=Fraction(numerator,denominator)
                identity=certify_candidate(tuple(map(Fraction,(F,A,B,G*c))),
                                           (G*s*u/d,G*s*v/d))
                hits.append({"triangle":[t["m"],t["n"],c],"pair":r,"identity":identity})
    result={"targets":targets,"local_class_collisions":collisions,"hits":hits}
    if save_rejections:
        result["rejected_collisions"]=rejections
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime-cap",type=int,default=109)
    parser.add_argument("--linear-cap",type=int,default=41)
    parser.add_argument("--index-bound",type=int,default=3)
    parser.add_argument("--keep-per-denominator",type=int,default=16)
    parser.add_argument("--base-cap",type=int,default=360)
    parser.add_argument("--summary-only",action="store_true",help="save exact collision witnesses instead of the entire pair bank")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.index_bound,args.keep_per_denominator,args.base_cap)<1:
        parser.error("use positive enumeration and record bounds")
    assert pair_bank(5,13,3,25)
    pools=[json.loads((DATA/f).read_text(encoding="utf-8"))["triangle_pool"] for f in
           ("constructive_attachment_inputs.json","triangle_crt_pool.json")]
    bank=[]
    shapes=0
    for p in primerange(5,args.linear_cap+1):
        if p%12!=5:
            continue
        for q in primerange(13,args.prime_cap+1):
            if q%12!=1:
                continue
            shapes+=1
            bank.extend(pair_bank(p,q,args.index_bound,args.keep_per_denominator))
    match=compare(bank,pools[0]+pools[1],args.base_cap,args.summary_only)
    smallest=min(bank,key=lambda r:int(r["N"]),default=None)
    seeds={"seed_count":len(bank),"smallest_seed":smallest} if args.summary_only else {"seeds":bank}
    result={"linear_prime_cap":args.linear_cap,"quartic_prime_cap":args.prime_cap,
            "basis_index_bound":args.index_bound,"kept_per_denominator":args.keep_per_denominator,
            "base_cap":args.base_cap,"denominator_shapes":shapes,**seeds,"match":match}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(shapes,len(bank),smallest,match["targets"],match["local_class_collisions"],len(match["hits"]))


if __name__=="__main__":
    main()
