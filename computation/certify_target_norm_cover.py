"""Certify local points and the elliptic obstruction on the last split norm targets."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import nthroot_mod, primerange, sqrt_mod

from audit_elliptic_residuals import pari
from audit_gaussian_sixth_factor_transfer import norm
from audit_split_norm_classes import quartic, sixth_class
from search_tangent_covers import multiply
from search_ternary_cubic_lattices import refine
from search_triangle_gaussian_single_square import power
from sieve_gaussian_ratio_lattices import gauss_reduce, integer_signature, split_unit
from steer_split_norm_lattices import at_quartic_support, gaussian_product, hard_lattice_lines, lift_from, ray_table
from verify_eisenstein_lifts import ONE, UNITS, conjugate as eis_conjugate, multiply as eis_multiply
from verify_eisenstein_lifts import power as eis_power, reduce_pair, residue_tables, split_factor


WEIL_LIMIT=12100


def small_lines(z,Q,p):
    m=8 if p==2 else 9
    candidates=[(0,1,t) for t in range(m)]+[(1,0,t) for t in range(0,m,p)]
    wanted=integer_signature(Q,p)
    lines=[]
    for i,j,t in candidates:
        h=(t,1) if i==0 else (1,t)
        if norm(h)%p and integer_signature(quartic(*gaussian_product(z,h,m)),p)==wanted:
            lines.append((i,j,t))
    return m,lines


def fast_witness(z,Q,p):
    inverse=pow(Q,-1,p)
    for t in range(p+1):
        u,v=gaussian_product(z,(t,1) if t<p else (1,0),p)
        value=quartic(u,v)%p
        if (u or v) and (not value or sixth_class(value*inverse%p,p)==1):
            return [p,t,not value]
    return [p,None,None]


def root_directions(z,p):
    i=int(sqrt_mod(-1,p))
    possible=set()
    for value in at_quartic_support(z,p):
        if sixth_class(value,p)!=1:
            continue
        for root in nthroot_mod(value,6,p,all_roots=True):
            possible.add(p if root==1 else i*(int(root)+1)*pow(int(root)-1,-1,p)%p)
    assert all(quartic(*gaussian_product(z,(t,1) if t<p else (1,0),p))%p==0 for t in possible)
    return tuple(sorted(possible))


def with_valuation(z,Q,p,dirs,extra):
    exp,_=split_unit(Q,p)
    depth=exp+extra+1
    lines=tuple(lift_from(z,t if t<p else 0,t==p,p,depth,Q*p**extra) for t in dirs)
    return p**depth,lines


def prove_local(z,L,Q,support):
    small=[[p,*small_lines(z,Q,p)] for p in (2,3)]
    bound=tuple(fast_witness(z,Q,p) for p in primerange(5,WEIL_LIMIT+1) if p not in support)
    exceptional=[]
    for p in sorted(support):
        if p<=3:
            continue
        if L%p==0:
            value=quartic(*z)%p
            exceptional.append({"p":p,"sixth_class_at_H_1":sixth_class(value*pow(Q,-1,p)%p,p)})
        else:
            modulus,lines=with_valuation(z,Q,p,root_directions(z,p),0)
            exceptional.append({"p":p,"modulus":str(modulus),"lifted_directions":lines})
    local=all(row[2] for row in small) and all(row[1] is not None for row in bound)
    local=bool(local and all(r.get("sixth_class_at_H_1")==1 or r.get("lifted_directions") for r in exceptional))
    return {"weil_limit":WEIL_LIMIT,"small":small,"good_prime_witnesses":bound,
            "support":exceptional,"locally_soluble":local}


def targeted_witnesses(z,L,Q,support,limit):
    tests=tuple(sorted({*support,*primerange(2,limit+1)}))
    results=[]
    for p,q in product((5,17),(13,37,61)):
        if L%q==0:
            continue
        lp=hard_lattice_lines(z,Q,p,q)[1]
        direct_q=root_directions(z,q)
        if not lp or not direct_q:
            continue
        conditions=[(p,lp),with_valuation(z,Q,q,direct_q,6)]
        for ell in tests:
            if ell in (p,q):
                continue
            if ell<=3:
                conditions.append(small_lines(z,Q,ell))
            elif ell in support:
                conditions.append((ell,((1,0,0),)) if L%ell==0 else
                                  with_valuation(z,Q,ell,root_directions(z,ell),0))
            else:
                dirs=sorted(ray_table(z,Q,ell))
                nonzero=tuple(t for t in dirs if quartic(*gaussian_product(z,(t,1) if t<ell else (1,0),ell))%ell)
                if nonzero:
                    conditions.append((ell,tuple((1,0,0) if t==ell else (0,1,t) for t in nonzero)))
                else:
                    conditions.append(with_valuation(z,Q,ell,dirs,6))
        if any(not lines for _,lines in conditions):
            continue
        for branch in range(4):
            basis=[(1,0),(0,1)]
            for j,(modulus,lines) in enumerate(conditions):
                i,k,t=lines[(branch*(j+1)+j*j)%len(lines)]
                basis=refine(basis,modulus,i,k,t)
            a,b=gauss_reduce(*basis)
            best=None
            for i,j in product(range(-3,4),repeat=2):
                h=(i*a[0]+j*b[0],i*a[1]+j*b[1])
                if gcd(*h)!=1:
                    continue
                u,v=sorted(map(abs,multiply(z,power(h,6))))
                if not u or gcd(u,v)!=1:
                    continue
                raw=quartic(u,v)
                h1=norm(h)
                assert u*u+v*v==L*h1**6 and h1%p==raw%q**6==0
                assert all(integer_signature(raw,ell)==integer_signature(Q,ell) for ell in tests)
                if best is None or u+v<best[0]:
                    best=(u+v,h,u,v,h1)
            if best is None:
                continue
            _,h,u,v,h1=best
            raw=quartic(u,v)
            fail=next((ell for ell in primerange(limit+1,2001) if ell not in support
                       and integer_signature(raw,ell)!=integer_signature(Q,ell)),None)
            results.append({"p":p,"q":q,"branch":branch,"h":list(map(str,h)),"h1":str(h1),
                            "numerators":[str(u),str(v)],"first_further_failure":fail})
    return {"all_primes_through":limit,"tested_primes":tests,"witnesses":results}


def curve_certificate(gp,Q):
    places=tuple(p for p in (5,7,11,13,17,19,23,29) if Q%p)[:5]
    code=("default(factor_proven,1);setrand(1);"
          f"d={Q};E=ellinit([0,-d,0,d^2,0]);E2=ellinit([0,-7*d,0,12*d^2,0]);"
          "P=["+",".join(map(str,places))+"];print([ellrank(E)[1..3],elltors(E)[1..2],ellrank(E2)[1..3],"
          "vector(#P,i,[P[i],ellcard(E,P[i])])]);quit(0);\n")
    rank,torsion,dual,counts=json.loads(pari(gp,code,stack=128_000_000,timeout=30))
    for p,n in counts:
        assert (6*Q)%p and 1+sum((y*y-x*(x*x-Q*x+Q*Q))%p==0
                                 for x,y in product(range(p),repeat=2))==n
    # Positive control on the same map with Q=13, (u,v,h2)=(1,2,1).
    x=13*Fraction(1,4)
    y=13**2*Fraction(1,8)
    assert y*y==x*(x*x-13*x+13**2)
    return {"Q":str(Q),"rank":rank,"torsion":torsion,"isogenous_rank":dual,
            "good_reductions":counts,"closed":rank[1]==0 and torsion==[2,[2]]}


def eisenstein_certificate(L,Q,support):
    factors=[]
    for p,e in sorted(support.items()):
        if Q%p==0:
            z,_=split_factor(p)
            factors.append((eis_power(z,e),eis_power(eis_conjugate(z),e)))
    rows=[]
    for choice in product(*factors):
        base=ONE
        for t in choice:
            base=eis_multiply(base,t)
        for unit in UNITS:
            z=eis_multiply(unit,base)
            readings={m:L%m in residue_tables(m).get(reduce_pair(z,m),()) for m in (16,27)}
            rows.append({"base":list(map(str,base)),"unit":unit,"passed":readings})
    return {"rows":rows,"closed":not any(all(r["passed"].values()) for r in rows)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classes",type=Path,required=True)
    parser.add_argument("--steering",type=Path,required=True)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--witness-prime-limit",type=int,default=509)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if not 61<=args.witness_prime_limit<=509:
        parser.error("use a witness modulus limit between 61 and 509")
    inputs=json.loads(args.classes.read_text(encoding="utf-8"))
    rows=json.loads(args.steering.read_text(encoding="utf-8"))["rows"]
    source={tuple(r["tag"]):r for r in inputs["factored_targets"]}
    proofs=[]
    for row in rows:
        for branch in row.get("anchors",[]):
            if branch["obstruction"] is not None:
                continue
            src=source[tuple(row["tag"])]
            support={int(p):e%6 for p,e in src["factors"].items() if e%6}
            L,Q=map(int,(row["L"],row["Q"]))
            z=tuple(map(int,branch["anchor"]))
            assert norm(z)==L and prod(p**e for p,e in support.items())==L*Q
            local=prove_local(z,L,Q,support)
            ec=curve_certificate(args.gp,Q)
            eis=eisenstein_certificate(L,Q,support)
            witnesses=targeted_witnesses(z,L,Q,support,args.witness_prime_limit) if local["locally_soluble"] else None
            proofs.append({"tag":row["tag"],"L":row["L"],"Q":row["Q"],"anchor":branch["anchor"],
                           "local_cover":local,"elliptic_quotient":ec,"eisenstein_units":eis,
                           "constructed_witnesses":witnesses})
    args.out.write_text(json.dumps({"proofs":proofs},indent=2)+"\n",encoding="utf-8",newline="\n")
    print([(r["tag"],r["local_cover"]["locally_soluble"],r["elliptic_quotient"]["closed"],
            len(r["constructed_witnesses"]["witnesses"]) if r["constructed_witnesses"] else 0)
           for r in proofs])


if __name__=="__main__":
    main()
