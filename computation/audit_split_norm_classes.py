"""Audit separate sixth-power classes of the quadratic and quartic norm factors."""

import argparse
import json
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import factorint, primerange, sqrt_mod

from audit_elliptic_residuals import pari
from reverse_projective_blocks import certified_prime
from sieve_gaussian_ratio_lattices import integer_signature
from sieve_shared_reciprocal_classes import DATA


def quadratic(u, v):
    return u*u+v*v


def quartic(u, v):
    return u**4-u*u*v*v+v**4


@cache
def product_places():
    tables=[]
    for p,m in [(2,8),(3,9)]+[(p,p) for p in primerange(5,421) if p%4==3]:
        units={pow(x,6,m) for x in range(1,m) if x%p}
        powers=units|{0}
        tables.append((p,m,{(a+b)%m for a in units for b in powers}))
    return tables


def product_failure(N):
    for p,m,values in product_places():
        reduced=N
        p6=p**6
        while reduced%p6==0:
            reduced//=p6
        if reduced%m not in values:
            return p
    return None


@cache
def dyadic_and_triadic(p):
    modulus=16 if p==2 else 9
    return {(integer_signature(quadratic(u,v),p),integer_signature(quartic(u,v),p))
            for u,v in product(range(modulus),repeat=2) if u%p or v%p}


def sixth_class(x, p):
    return pow(x,(p-1)//gcd(p-1,6),p)


@cache
def good_direction_tags(p):
    """Read the quadratic class of L and sixth class of Q/L^2."""
    tags=[]
    for t in range(p+1):
        l,q=(1,1) if t==p else (quadratic(t,1)%p,quartic(t,1)%p)
        if not l:
            tags.append(("L",pow(q,(p-1)//2,p)))
        elif not q:
            tags.append(("Q",pow(l,(p-1)//2,p)))
        else:
            tags.append((pow(l,(p-1)//2,p),sixth_class(q*pow(l*l,-1,p)%p,p)))
    return tuple(tags)


@cache
def directions(p, lp, qp):
    """All possible directions modulo an odd prime p>3, including poles."""
    targets=set()
    if lp:
        targets.add(("Q",pow(lp,(p-1)//2,p)))
    if qp:
        targets.add(("L",pow(qp,(p-1)//2,p)))
    if lp and qp:
        targets.add((pow(lp,(p-1)//2,p),sixth_class(qp*pow(lp*lp,-1,p)%p,p)))
    return tuple(t for t,x in enumerate(good_direction_tags(p)) if x in targets)


def allowed_at_support(p,L,Q):
    if L%p==0:
        # Q(u,v) = 3v^4 when L vanishes. The factor divided by 3 must be square.
        return pow(3*Q,(p-1)//2,p)==1
    # All four quartic roots differ by sign and inversion. These operations
    # preserve the square class of t^2+1, so one primitive root suffices.
    i=cached_sqrt_minus_three(p)
    t2=(1+i)*pow(2,-1,p)%p
    return pow((t2+1)*L,(p-1)//2,p)==1


@cache
def cached_sqrt_minus_three(p):
    root=sqrt_mod(-3,p)
    assert root is not None
    return int(root)


def factor_allocations(support):
    """Distribute each valuation block intact; a p=5 mod 12 block is forced."""
    if any((e!=1 if p==2 else p%4!=1) for p,e in support.items()):
        return
    fixed=prod(p**e for p,e in support.items() if p==2 or p%12==5)
    free=[p**e for p,e in support.items() if p%12==1]
    for choice in product((False,True),repeat=len(free)):
        yield (fixed*prod(k for k,to_left in zip(free,choice) if to_left),
               prod(k for k,to_left in zip(free,choice) if not to_left))


def split_failure(L,Q,support,primes):
    for p in (2,3):
        key=(integer_signature(L,p),integer_signature(Q,p))
        if key not in dyadic_and_triadic(p):
            return p
    for p in sorted(support):
        if p>3 and not allowed_at_support(p,L,Q):
            return p
    for p in primes:
        if p not in support and not directions(p,L%p,Q%p):
            return p
    return None


def load(name):
    return json.loads((DATA/name).read_text(encoding="utf-8"))


def targets(source,bound):
    if source=="triangle":
        for f in ("constructive_attachment_inputs.json","triangle_crt_pool.json"):
            for x in load(f)["triangle_pool"]:
                for c in range(1,bound+1,2):
                    N=3*x["K"]**2-c**6
                    if N<=0:
                        break
                    if gcd(c,21)==1:
                        yield N,(x["F"],x["A"],x["B"],x["G"]*c),(x["m"],x["n"],c),x["G"]
    else:
        for x in load("ternary_sixth_frontier.json")["rows"]:
            F=x["F"]
            A,B=x["kept"]
            R=F**6-A**6-B**6
            for c in range(1,bound+1):
                N=R-c**6
                if N<=0:
                    break
                yield N,(F,A,B,c),(F,A,B,c),1


def pari_factors(gp,values):
    # Work in fixed small batches so a single large GP vector is unnecessary.
    result={}
    values=sorted(set(values))
    for start in range(0,len(values),48):
        group=values[start:start+48]
        code="default(factor_proven,1);\n"
        code+="foreach(["+",".join(map(str,group))+"],n,my(f=factor(n));print(vector(matsize(f)[1],i,[f[i,1],f[i,2],isprime(f[i,1])])));\nquit(0);\n"
        lines=pari(gp,code,stack=128_000_000).splitlines()
        if len(lines)!=len(group):
            raise ArithmeticError("missing PARI factorization rows")
        for n,line in zip(group,lines):
            row=json.loads(line)
            if not all(proved==1 for _,_,proved in row) or prod(p**e for p,e,_ in row)!=n:
                raise ArithmeticError("uncertified PARI factorization")
            result[n]={p:e for p,e,_ in row}
    return result


def audit_targets(inputs,factor_limit,prime_limit,gp=None):
    primes=tuple(primerange(5,prime_limit+1))
    counts=Counter()
    reasons=Counter()
    candidates=[]
    for N,coords,tag,scale in inputs:
        counts["targets"]+=1
        assert coords[0]**6-sum(x**6 for x in coords[1:])==N*scale**6
        bad=product_failure(N)
        if bad:
            reasons[bad]+=1
            continue
        counts["product_passed"]+=1
        candidates.append((N,coords,tag,scale))
    certified=pari_factors(gp,(x[0] for x in candidates)) if gp else None
    cols=[]
    for N,coords,tag,scale in candidates:
        if certified is not None:
            f=certified[N]
        else:
            try:
                raw=factorint(N,limit=factor_limit)
            except ValueError:
                # Bounded p-1 can return a composite divisor rejected by SymPy's cache.
                raw=factorint(N,limit=factor_limit,use_pm1=False)
            f={int(p):int(e) for p,e in raw.items()}
            if any(p>=2**64 or not certified_prime(p) for p in f):
                counts["uncertified"]+=1
                continue
        assert prod(p**e for p,e in f.items())==N
        counts["factored"]+=1
        support={p:e%6 for p,e in f.items() if e%6}
        result=[]
        for L,Q in factor_allocations(support):
            bad=split_failure(L,Q,support,primes)
            result.append({"L":str(L),"Q":str(Q),"obstruction":bad})
        hits=sum(r["obstruction"] is None for r in result)
        counts["allocations"]+=len(result)
        counts["surviving_allocations"]+=hits
        counts["surviving_targets"]+=bool(hits)
        cols.append({"tag":tag,"coords":coords,"normalization":scale,"N":str(N),"factors":f,
                     "allocations":result})
    factor_method={"factor_method":"PARI proven"} if gp else {"factor_limit":factor_limit}
    return {**factor_method,"prime_limit":prime_limit,
            "counts":dict(sorted(counts.items())),"first_product_obstructions":dict(sorted(reasons.items())),
            "factored_targets":cols}


def target_report(source,bound,factor_limit,prime_limit,gp=None):
    return {"base_bound":bound,**audit_targets(targets(source,bound),factor_limit,prime_limit,gp)}


def write_report(output,path):
    rows=output["factored_targets"]
    heading=json.dumps({k:v for k,v in output.items() if k!="factored_targets"},indent=2)
    joined=",\n".join("    "+json.dumps(row,separators=(",",":")) for row in rows)
    path.write_text(heading[:-2]+',\n  "factored_targets": [\n'+joined+"\n  ]\n}\n",
                    encoding="utf-8",newline="\n")


def controls():
    # An independent full affine residue check explains the common multiplier.
    for p in (5,7,11,13,17,19):
        six={pow(x,6,p) for x in range(1,p)}
        for lp in range(p):
            for qp in range(p):
                if not (lp or qp):
                    continue
                expected=set()
                for u,v in product(range(p),repeat=2):
                    if not (u or v):
                        continue
                    l,q=quadratic(u,v)%p,quartic(u,v)%p
                    if l and (not lp or l*pow(lp,-1,p)%p not in six):
                        continue
                    if q and (not qp or q*pow(qp,-1,p)%p not in six):
                        continue
                    expected.add(u*pow(v,-1,p)%p if v else p)
                assert set(directions(p,lp,qp))==expected
    for u,v,h1,h2 in ((1,1,1,1),(1,2,1,1),(44,117,5,1),(147683,709819,5,13)):
        L,extra=divmod(quadratic(u,v),h1**6)
        Q,extra_q=divmod(quartic(u,v),h2**6)
        assert not (extra or extra_q)
        f=factorint(L*Q)
        A=L//prod(p**(6*(e//6)) for p,e in factorint(L).items())
        B=Q//prod(p**(6*(e//6)) for p,e in factorint(Q).items())
        support={int(p):int(e%6) for p,e in f.items() if e%6}
        assert (A,B) in factor_allocations(support)
        assert split_failure(A,B,support,tuple(primerange(5,100))) is None


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",choices=("triangle","general"),required=True)
    parser.add_argument("--base-bound",type=int,default=360)
    parser.add_argument("--factor-limit",type=int,default=20000)
    parser.add_argument("--prime-limit",type=int,default=229)
    parser.add_argument("--gp",help="use PARI/GP for full, proven factorization")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.base_bound,args.factor_limit,args.prime_limit)<1:
        parser.error("use positive bounds")
    controls()
    output=target_report(args.source,args.base_bound,args.factor_limit,args.prime_limit,args.gp)
    write_report(output,args.out)
    print(args.source,output["counts"],flush=True)


if __name__=="__main__":
    main()
