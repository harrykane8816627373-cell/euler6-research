"""Sieve the denominator-forcing elliptic indices against moving left remainders."""

import argparse
import json
import sys
from collections import Counter
from functools import cache
from math import prod
from pathlib import Path

from sympy import factorint, primerange, sqrt_mod

from audit_split_norm_classes import load, quartic
from construct_steered_reciprocal_seeds import (COEFFICIENTS, P, Q, T, congruence_rows, cyclic_reduction, exact_seed,
                                                 signed_multiple)
from reverse_projective_blocks import certified_prime
from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod
from sieve_gaussian_ratio_lattices import integer_signature
from weighted_sixth_local_join import allowed_scales, controls, finite_class


def formal_over_prime(point,q,digits):
    x,y=point
    t=-x/y
    modulus=q**(digits+1)
    z=t.numerator*pow(t.denominator,-1,modulus)%modulus
    assert z%q==0
    # The invariant differential is (1+2Q*z^2-3Q^2*z^4)^(-1/2) dz.
    ell=z-Q*pow(3,-1,modulus)*z**3
    if q==5 and digits==6:
        ell+=3*Q**2*(z**5//5)
    return (ell%modulus)//q


@cache
def quartic_phase(q):
    """Return the next digit of the same linear form used for the forced denominator."""
    row=congruence_rows(q,1)
    A,B=row["periods"]
    g=formal_over_prime(signed_multiple(P,2*A),q,3)
    h=formal_over_prime(signed_multiple(T,2*B),q,3)
    assert [g%(q*q),h%(q*q)]==row["linear_coefficients"]
    table={}
    for r in row["initial_charts"]:
        a0,b0=r["base"]
        point=add_points(COEFFICIENTS,signed_multiple(P,a0),signed_multiple(T,b0))
        f=formal_over_prime(add_points(COEFFICIENTS,point,point),q,3)
        assert f%(q*q)==r["offset"]
        x,_=r["two_torsion_reduction"]
        derivative=(3*x*x-2*Q*x+Q*Q)%q
        scale=(1+x*pow(Q,-1,q))*derivative**2*pow(4*Q*Q*x,-1,q)%q
        assert scale
        table[a0,b0]=(f,scale)
    return g,h,table


def at_q(q,j,k,a0,b0):
    g,h,table=quartic_phase(q)
    f,scale=table[a0,b0]
    v=(f+j*g+k*h)%q**3
    assert v%q**2==0
    shift=v//q**2
    return (0,finite_class(scale*shift*shift%q,q)) if shift else None


@cache
def phase_five(digits):
    # P reduces to order 4. T reduces to (0,0) of order 2.
    assert cyclic_reduction(P,5)==[None,(2,3),(0,0),(2,2)]
    assert cyclic_reduction(T,5)==[None,(0,0)]
    return tuple(formal_over_prime(signed_multiple(pt,n),5,digits) for pt,n in
                 ((P,4),(P,16),(T,8)))


def at_five(a,b,digits=6):
    f,g,h=phase_five(digits)
    a0=1 if a%4==1 else -1
    u=(a0*f+((a-a0)//4)*g+(b//2)*h)%5**digits
    if not u:
        return None
    e=1
    while u%5==0:
        e+=1
        u//=5
    return e%6,finite_class(3*(3 if a0==1 else 2)*u*pow(2*Q,-1,5)%5,5)


@cache
def finite_cycles(p):
    def reduction(pt):
        if pt[0].denominator%p==0:
            return [None]
        return cyclic_reduction(pt,p)
    return reduction(P),reduction(T)


def at_good(a,b,p):
    cp,ct=finite_cycles(p)
    z=add_mod(cp[a%len(cp)],ct[b%len(ct)],*COEFFICIENTS[:2],p)
    m=1 if z is None else (1+pow(z[0]*pow(Q,-1,p)%p,3,p))%p
    return (0,finite_class(m,p)) if m else None


@cache
def exact_support(n):
    factors={int(p):int(e) for p,e in factorint(n).items()}
    assert prod(p**e for p,e in factors.items())==n and all(certified_prime(p) for p in factors)
    return tuple(sorted(factors))


def left_targets():
    rows=[]
    for r in load("ternary_sixth_frontier.json")["rows"]:
        a,b=r["kept"]
        F=r["F"]
        R=F**6-a**6-b**6
        rows.append(("general",(F,a,b),R,exact_support(R)))
    for name in ("constructive_attachment_inputs.json","triangle_crt_pool.json"):
        for r in load(name)["triangle_pool"]:
            K=r["K"]
            rows.append(("triangle",(r["m"],r["n"]),3*K*K,tuple(sorted({3,*exact_support(K)}))))
    return rows


@cache
def ramified_character(p):
    root_square=(1+int(sqrt_mod(-3,p)))*pow(2,-1,p)%p
    character=pow((root_square+1)*(Q//p)%p,(p-1)//2,p)
    assert pow((pow(root_square,-1,p)+1)*(Q//p)%p,(p-1)//2,p)==character
    return character


def ramified_compatible(R,p):
    key=integer_signature(R,p)
    character=ramified_character(p)
    return any(allowed_scales(p,key,(e,u)) for e in (1,3,5)
               for u in {finite_class(t,p) for t in range(1,p) if pow(t,(p-1)//2,p)==character})


@cache
def image_mod_31():
    allowed=[]
    for t in range(32):
        u,v=(t,1) if t<31 else (1,0)
        V=quartic(u,v)%31
        assert V and (u**6+v**6)%31
        if pow(V*pow(Q,-1,31)%31,15,31)==1:
            allowed.append(finite_class((u**6+v**6)%31,31))
    return tuple(sorted(set(allowed)))


def reduction_mod_31(R):
    return any(allowed_scales(31,integer_signature(R,31),(0,m)) for m in image_mod_31())


def orbit_compatible(R,p):
    cp,ct=finite_cycles(p)
    key=integer_signature(R,p)
    for a in range(1,2*len(cp),2):
        for b in range(0,2*len(ct),2):
            phase=at_good(a,b,p)
            if phase is None or allowed_scales(p,key,phase):
                return True
    return False


def global_filters(sources):
    decisions=[]
    remaining=[]
    for mode,tag,R,support in sources:
        prime=next((p for p in (13,181) if not ramified_compatible(R,p)),None)
        reason={"p":prime,"obstruction":"quartic_valuation_and_unit"} if prime else None
        if not reason and not reduction_mod_31(R):
            reason={"p":31,"obstruction":"full_quartic_squareclass"}
        if not reason and not orbit_compatible(R,19):
            reason={"p":19,"obstruction":"elliptic_coset"}
        decisions.append({"source":mode,"tag":tag,"obstruction":reason})
        if reason is None:
            remaining.append((mode,tag,R,support))
    return decisions,remaining


def two_prime_screen(q,height,limit,targets,deep=True):
    primes=[int(p) for p in primerange(7,limit+1) if Q%p and p!=q]
    sigs={p:tuple(integer_signature(R,p) for _,_,R,_ in targets) for p in (5,q,*primes)}
    sim=congruence_rows(q,height)
    allbits=(1<<len(targets))-1

    @cache
    def compatible_mask(p,key):
        return sum(1<<j for j,rsig in enumerate(sigs[p]) if allowed_scales(p,rsig,key))

    passed=Counter()
    counts=Counter()
    chosen=[]
    stage_desc=(5,q,*primes)
    for row in sim["indices"]:
        a,b,j,k,a0,b0=row
        subset=allbits
        uncertain=[2,3,13,181]
        for p in stage_desc:
            phase=at_five(a,b,6 if deep else 2) if p==5 else at_q(q,j,k,a0,b0) if p==q else at_good(a,b,p)
            if phase:
                subset &= compatible_mask(p,phase)
            else:
                uncertain.append(p)
            if not subset:
                counts[f"empty_at_{p}"]+=1
                break
            passed[p]+=1
        if not subset:
            continue
        selected=[]
        for ix,(mode,tag,R,support) in enumerate(targets):
            if subset>>ix&1:
                pending=sorted(set(uncertain)|{p for p in support if p>limit})
                selected.append({"source":mode,"tag":tag,"deferred_places":pending})
        chosen.append({"indices":[a,b],"index_branch":list(row[2:]),
                       "at_denominator":at_q(q,j,k,a0,b0),"at_five":at_five(a,b,6 if deep else 2),
                       "local_targets":selected})
    sortkey=lambda r:(max(map(abs,r["indices"])),sum(map(abs,r["indices"])),r["indices"])
    return {"denominator":q,"index_candidates":len(sim["indices"]),
            "stage_counts":passed,"first_empty_counts":counts,"survivors":sorted(chosen,key=sortkey)}


def corrected_five_seed(gp,height):
    q=37
    recipe=next((r for r in congruence_rows(q,height)["indices"]
                 if at_five(*r[:2])==(2,4) and at_q(q,*r[2:]) is not None),None)
    if recipe is None:
        return None
    data,coords=exact_seed(gp,q,*recipe[:2])
    sys.set_int_max_str_digits(0)
    N=int(coords["N"])
    assert integer_signature(N,5)==(2,4) and integer_signature(N,q)==at_q(q,*recipe[2:])
    bad=next((p for p in primerange(5,20001) if p%12==5 and integer_signature(N,p)[0]%2),None)
    return {**data,"signature_at_5":[2,4],"signature_at_denominator":at_q(q,*recipe[2:]),
            "index_branch":recipe[2:],"next_odd_valuation_prime_through_20000":bad}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound",type=int,default=1600)
    parser.add_argument("--prime-limit",type=int,default=229)
    parser.add_argument("--gp",help="expand a seed with specified even valuation at 5")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.bound<1 or args.prime_limit<97:
        parser.error("use a positive index bound and prime limit at least 97")
    controls()
    sources=left_targets()
    globally,possible=global_filters(sources)
    results=[]
    for q in (37,61,73,97):
        preliminary=two_prime_screen(q,args.bound,args.prime_limit,sources,deep=False)
        row=two_prime_screen(q,args.bound,args.prime_limit,possible)
        row["preliminary_surviving_indices"]=len(preliminary["survivors"])
        row["preliminary_pairs"]=sum(len(x["local_targets"]) for x in preliminary["survivors"])
        results.append(row)
        print(q,row["index_candidates"],len(row["survivors"]),
              sum(len(x["local_targets"]) for x in row["survivors"]),flush=True)
    result={"coefficient_bound":args.bound,"prime_limit":args.prime_limit,
            "ramified_unit_characters":{p:ramified_character(p) for p in (13,181)},
            "quartic_class_image_mod_31":image_mod_31(),"global_filters":globally,"results":results,
            "constructed_five_adic_seed":corrected_five_seed(args.gp,args.bound) if args.gp else None}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
