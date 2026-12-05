"""Construct the quadratic norm exactly, then steer the quartic norm on the same Gaussian ratio."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange, sqrt_mod

from audit_gaussian_sixth_factor_transfer import embeddings, norm, powmod
from audit_split_norm_classes import quartic, sixth_class
from search_elliptic_quadruples import certify_candidate
from search_joint_reciprocal_cover import choose_places
from search_tangent_covers import multiply
from search_ternary_cubic_lattices import refine
from search_triangle_gaussian_single_square import gaussian_charts, power
from sieve_gaussian_ratio_lattices import gauss_reduce, integer_signature, split_unit


def gaussian_product(z,h,m):
    return tuple(x%m for x in multiply(z,powmod(h,6,m)))


@cache
def quartic_roots(p):
    assert p%12==1
    i=int(sqrt_mod(-3,p))
    roots=tuple(sorted({int(r) for b in (i,-i)
                        for r in sqrt_mod((1+b)*pow(2,-1,p)%p,p,all_roots=True)}))
    assert len(roots)==4 and all(quartic(r,1)%p==0 for r in roots)
    return roots


def at_quartic_support(z,p):
    i=int(sqrt_mod(-1,p))
    left,right=embeddings(z,p)
    assert left*right%p
    vals=tuple((t+i)*right*pow((t-i)*left,-1,p)%p for t in quartic_roots(p))
    return vals


def support_class_failure(z,L,Q,support):
    for p in sorted(support):
        if p<=3:
            continue
        if L%p==0:
            a,b=(t%p for t in z)
            if sixth_class(quartic(a,b)*pow(Q,-1,p)%p,p)!=1:
                return {"prime":p,"type":"quadratic_support_unit"}
        else:
            values=at_quartic_support(z,p)
            if not any(sixth_class(x,p)==1 for x in values):
                return {"prime":p,"type":"quartic_support_sixth","values":values}
    return None


@cache
def ray_values(z,p):
    return tuple(gaussian_product(z,(t,1) if t<p else (1,0),p) for t in range(p+1))


def ray_table(z,Q,p):
    exp,unit=split_unit(Q,p)
    inverse=pow(unit,-1,p)
    return {t for t,(u,v) in enumerate(ray_values(z,p)) if (u or v)
            and ((not quartic(u,v)%p) or (not exp and sixth_class(quartic(u,v)*inverse%p,p)==1))}


def small_place(z,Q,p):
    m=8 if p==2 else 9
    wanted=integer_signature(Q,p)
    rays=[(t,1) for t in range(m)]+[(1,t) for t in range(0,m,p)]
    return any(integer_signature(quartic(*gaussian_product(z,h,m)),p)==wanted
               for h in rays if norm(h)%p)


def anchor_failure(z,L,Q,support,primes):
    bad=support_class_failure(z,L,Q,support)
    if bad:
        return bad
    for p in (2,3):
        if not small_place(z,Q,p):
            return {"prime":p,"type":"small_place"}
    for p in primes:
        if not ray_table(z,Q,p):
            return {"prime":p,"type":"empty_direction_set"}
    return None


def polynomial_step(z,t,reciprocal,power_mod):
    h,d=((1,t),(0,1)) if reciprocal else ((t,1),(1,0))
    u,v=gaussian_product(z,h,power_mod)
    a,b=multiply(multiply(z,d),powmod(h,5,power_mod))
    slope=6*(a*(4*u**3-2*u*v*v)+b*(4*v**3-2*u*u*v))
    return quartic(u,v)%power_mod,slope%power_mod


def lift_from(z,t,reciprocal,p,depth,target=0):
    value,derivative=polynomial_step(z,t,reciprocal,p)
    assert (value-target)%p==0 and derivative
    inverse=pow(derivative,-1,p)
    modulus=p
    for _ in range(1,depth):
        next_mod=modulus*p
        value,_=polynomial_step(z,t,reciprocal,next_mod)
        value=(value-target)%next_mod
        assert value%modulus==0
        t+=modulus*(-(value//modulus)*inverse%p)
        modulus=next_mod
    assert (polynomial_step(z,t,reciprocal,modulus)[0]-target)%modulus==0
    return (1,0,t) if reciprocal else (0,1,t)


def hard_lattice_lines(z,Q,p,q):
    lp=[(0,1,t) for t,(u,v) in enumerate(ray_values(z,p))
        if t<p and (t*t+1)%p==0 and (u or v)
        and sixth_class(quartic(u,v)*pow(Q,-1,p)%p,p)==1]
    h,_=split_unit(Q,q)
    qmod=q**(6+h)
    rp=[lift_from(z,t if t<q else 0,t==q,q,6+h)
        for t,(u,v) in enumerate(ray_values(z,q)) if (u or v) and not quartic(u,v)%q]
    return p,lp,qmod,rp


def lattice_bases(z,Q,p,q,primes,capacity):
    pmod,lp,qmod,rp=hard_lattice_lines(z,Q,p,q)
    if not lp or not rp:
        return [],(),len(lp),len(rp)
    candidates=[(ell,ray_table(z,Q,ell)) for ell in primes if ell not in (p,q)]
    _,_,chosen=choose_places(candidates,capacity)
    bases=[]
    conditions=[(pmod,lp),(qmod,rp)]
    for ell,dirs in candidates:
        if ell in chosen:
            conditions.append((ell,[(1,0,0) if t==ell else (0,1,t) for t in sorted(dirs)]))
    det=prod(modulus for modulus,_ in conditions)
    for row in product(*(lines for _,lines in conditions)):
        basis=[(1,0),(0,1)]
        for (modulus,_),(i,j,t) in zip(conditions,row):
            basis=refine(basis,modulus,i,j,t)
        a,b=gauss_reduce(*basis)
        assert abs(a[0]*b[1]-a[1]*b[0])==det
        bases.append((a,b))
    return bases,chosen,len(lp),len(rp)


def reconstruct(row,un,vn,h1,h2):
    N=int(row["N"])
    L0=prod(int(p)**(e//6) for p,e in row["factors"].items())
    den=h1*h2
    ratio=Fraction(row["normalization"]*L0,den)
    assert (un**6+vn**6)*L0**6==N*den**6
    return certify_candidate(tuple(map(Fraction,row["coords"])),(ratio*un,ratio*vn))


def seek(row,z,L,Q,support,p,q,primes,capacity,bound):
    bases,chosen,num_p,num_q=lattice_bases(z,Q,p,q,primes,capacity)
    vectors=set()
    tested=0
    survivors=0
    witness=None
    nearest=None
    hits=set()
    remaining=tuple(ell for ell in primes if ell not in (*chosen,p,q))
    for a,b in bases:
        for i,j in product(range(-bound,bound+1),repeat=2):
            r,s=i*a[0]+j*b[0],i*a[1]+j*b[1]
            if gcd(r,s)!=1 or (r,s) in vectors or (-r,-s) in vectors:
                continue
            vectors.add((r,s))
            u,v=sorted(map(abs,multiply(z,power((r,s),6))))
            h1=norm((r,s))
            if not u or gcd(u,v)!=1:
                continue
            assert (u*u+v*v)==L*h1**6
            e,_=split_unit(Q,q)
            raw=quartic(u,v)
            assert h1%p==0 and raw%q**(6+e)==0
            tested+=1
            miss=next((ell for ell in (2,3,*sorted(support),*remaining,p,q)
                       if integer_signature(Q,ell)!=integer_signature(raw,ell)),None)
            # Keep one short exact partial seed from each nonempty template.
            rank=(u+v,u,v)
            if nearest is None or rank<nearest:
                nearest=rank
                witness={"gaussian_parameter":[str(r),str(s)],"numerators":[str(u),str(v)],
                         "quadratic_denominator":str(h1),"quartic_after_q":str(raw//q**6),
                         "first_quartic_obstruction":miss}
            if miss is not None:
                continue
            survivors+=1
            quotient,remainder=divmod(raw,Q)
            h2,exact=integer_nthroot(quotient,6)
            if exact and not remainder:
                hits.add(reconstruct(row,u,v,h1,int(h2)))
    return {"p":p,"q":q,"linear_roots":num_p,"quartic_roots":num_q,"steering_places":chosen,
            "lattices":len(bases),"primitive_partial_seeds":tested,"full_local_survivors":survivors,
            "short_partial_seed":witness,"hits":sorted(hits)}


def process(doc,primes,p_values,q_values,capacity,bound,search_cap):
    rows=[]
    totals=Counter()
    for row in doc["factored_targets"]:
        source_factors={int(p):e%6 for p,e in row["factors"].items() if e%6}
        for alloc in row["allocations"]:
            if alloc["obstruction"] is not None:
                continue
            L,Q=map(int,(alloc["L"],alloc["Q"]))
            result={"tag":row["tag"],"L":alloc["L"],"Q":alloc["Q"]}
            totals["incoming_allocations"]+=1
            if isqrt(Q)**2==Q:
                if L==2 and Q==1:
                    result["equal_pair"]=reconstruct(row,1,1,1,1)
                    totals["hits"]+=1
                else:
                    result["obstruction"]="Euler_quartic_square"
                    totals["Euler_closed_allocations"]+=1
                rows.append(result)
                continue
            left_support={p:e for p,e in source_factors.items() if L%p==0}
            anchors=[]
            active=[]
            for z in sorted({tuple(sorted((a,b))) for a,b in gaussian_charts(L,left_support) if gcd(a,b)==1}):
                bad=anchor_failure(z,L,Q,source_factors,primes)
                anchors.append({"anchor":list(map(str,z)),"obstruction":bad})
                if bad is None:
                    active.append(z)
            result["anchors"]=anchors
            result["templates"]=[]
            totals["anchors"]+=len(anchors)
            totals["surviving_anchors"]+=len(active)
            if active:
                totals["allocations_with_anchors"]+=1
            for z in active:
                for p,q in product(p_values,q_values):
                    if totals["searched_templates"]>=search_cap:
                        break
                    template=seek(row,z,L,Q,source_factors,p,q,primes,capacity,bound)
                    totals["searched_templates"]+=1
                    for key in ("lattices","primitive_partial_seeds","full_local_survivors"):
                        totals[key]+=template[key]
                    totals["hits"]+=len(template["hits"])
                    result["templates"].append({"anchor":list(map(str,z)),**template})
            rows.append(result)
    seen={tuple(r["tag"]) for r in rows}
    active={tuple(r["tag"]) for r in rows if r.get("equal_pair") or
            any(x["obstruction"] is None for x in r.get("anchors",[]))}
    totals["incoming_targets"]=len(seen)
    totals["newly_closed_targets"]=len(seen-active)
    return {"counts":dict(sorted(totals.items())),"rows":rows}


def controls():
    # A genuine h1 divisible by 5 and h2 divisible by 13 has both denominator charts.
    u,v=147683,709819
    L=(u*u+v*v)//5**6
    Q=quartic(u,v)//13**6
    assert L*5**6==u*u+v*v and Q*13**6==quartic(u,v)
    facts={int(p):int(e) for p,e in factorint(L*Q).items()}
    active=[z for z in gaussian_charts(L,{p:e for p,e in facts.items() if L%p==0})
            if gcd(*z)==1 and anchor_failure(z,L,Q,facts,(5,7,11,13,19)) is None]
    assert active
    assert any(hard_lattice_lines(z,Q,5,13)[1] and hard_lattice_lines(z,Q,5,13)[3] for z in active)
    expected=tuple(t for t,(u,v) in enumerate(ray_values((2,1),13))
                   if (u or v) and quartic(u,v)%13==0)
    assert 13 in expected
    mod,depth=13**3,3
    for t in expected:
        i,j,r=lift_from((2,1),t if t<13 else 0,t==13,13,depth)
        assert quartic(*gaussian_product((2,1),(r,1) if i==0 else (1,r),mod))%mod==0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--prime-limit",type=int,default=229)
    parser.add_argument("--search-cap",type=int,default=120)
    parser.add_argument("--lattice-cap",type=int,default=128)
    parser.add_argument("--index-bound",type=int,default=3)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.lattice_cap,args.index_bound)<1 or args.search_cap<0 or args.prime_limit<43:
        parser.error("use prime limit at least 43 and valid enumeration bounds")
    controls()
    inputs=json.loads(args.input.read_text(encoding="utf-8"))
    primes=tuple(primerange(5,args.prime_limit+1))
    p_values=(5,17)
    q_values=(13,37,61)
    output=process(inputs,primes,p_values,q_values,args.lattice_cap,args.index_bound,args.search_cap)
    result={"prime_limit":args.prime_limit,"search_cap":args.search_cap,"lattice_cap":args.lattice_cap,
            "index_bound":args.index_bound,"p_values":p_values,"q_values":q_values,**output}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(result["counts"],flush=True)


if __name__=="__main__":
    main()
