#!/usr/bin/env python3
"""Direct sixth-power and first-square searches on primitive scale ratios."""

import argparse
import json
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import integer_nthroot
from sympy.ntheory.residue_ntheory import nthroot_mod

from audit_linked_sixth_product import factors, sixth_root
from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import ceil_div, determinant, interval, reduce_basis


DATA = Path(__file__).with_name("data")
PROBE_PRIMES = (7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193)


def lift_roots(p,q,prime,exponent):
    target = -q*pow(p,-1,prime)%prime
    residues = [int(r) for r in nthroot_mod(target,6,prime,all_roots=True)]
    group = gcd(6,prime-1)
    assert len(set(residues))==len(residues)==(group if pow(target,(prime-1)//group,prime)==1 else 0)
    modulus = prime
    for _ in range(exponent-1):
        residues = [r-modulus*(((p*r**6+q)//modulus)*pow(6*p*r**5,-1,prime)%prime)
                    for r in residues]
        modulus *= prime
        residues = [r%modulus for r in residues]
    assert all((p*r**6+q)%modulus==0 for r in residues)
    return modulus,residues


def ratio_lattice(p,q,kf,power):
    modulus,residues = 1,[0]
    active = []
    for prime,valuation in sorted(kf.items()):
        e = valuation%power
        if prime<5 or p*q%prime==0 or not e:
            continue
        m,roots = lift_roots(p,q,prime,e)
        active.append([prime,e,len(roots)])
        inv = pow(modulus,-1,m)
        residues = [r+modulus*((x-r)*inv%m) for r in residues for x in roots]
        modulus *= m
    return modulus,sorted(residues),active


def positive_rectangle(u,v,height):
    modulus = determinant(u,v)
    lower = ceil_div(min(u[0],u[0]*height)-max(u[1],u[1]*height),modulus)
    upper = (max(u[0],u[0]*height)-min(u[1],u[1]*height))//modulus
    for n in range(lower,upper+1):
        x,y = n*v[0],n*v[1]
        bounds = []
        for value,step in ((x,u[0]),(y,u[1])):
            if step:
                bounds.append(interval(value,step,height))
            elif not 1<=value<=height:
                break
        else:
            lo = max(a for a,_ in bounds)
            hi = min(b for _,b in bounds)
            for m in range(lo,hi+1):
                a,b = x+m*u[0],y+m*u[1]
                if gcd(a,b)==1:
                    yield a,b


def ratio_pairs(modulus,residues,height):
    for r in residues:
        yield from positive_rectangle(*reduce_basis(modulus,r),height)


def append_good_places(p,q,k,power,lattice):
    modulus,residues,active = lattice
    choices = []
    for prime in PROBE_PRIMES:
        if modulus*p*q*k%prime==0:
            continue
        values = {k*pow(a,power,prime)%prime for a in range(prime)}
        # B=0 is tested before restricting to a finite slope in this prime.
        if p%prime in values:
            continue
        roots = [t for t in range(prime) if (p*pow(t,6,prime)+q)%prime in values]
        choices.append((Fraction(len(roots),prime),prime,roots))
    used = []
    for _,prime,roots in sorted(choices):
        if len(residues)*len(roots)>32000:
            continue
        inv = pow(modulus,-1,prime)
        residues = [r+modulus*((x-r)*inv%prime) for r in residues for x in roots]
        modulus *= prime
        used.append([prime,len(roots)])
        if not residues or len(used)==6:
            break
    return (modulus,sorted(residues),active),used


def search_ratios(p,q,k,kf,power,height,lattice=None):
    modulus,residues,active = ratio_lattice(p,q,kf,power) if lattice is None else lattice
    counts = {"ratios_checked":0,"exact":0}
    hits = []
    for a,b in ratio_pairs(modulus,residues,height):
        counts["ratios_checked"] += 1
        r = p*a**6+q*b**6
        if power==2:
            y = isqrt(k*r)
            root = Fraction(y,r) if y*y==k*r else None
        else:
            root = sixth_root(Fraction(k,r))
        if root is not None:
            counts["exact"] += 1
            hits.append({"ratio":[a,b],"scale_power_3" if power==2 else "scale":str(root)})
    shortest = min((u[0]**2+u[1]**2 for u,_ in (reduce_basis(modulus,r) for r in residues)),default=None)
    bound = isqrt(shortest//2) if shortest is not None else None
    if shortest is not None and 2*bound*bound<shortest:
        bound += 1
    return {"height":height,"power":power,"modulus":str(modulus),"active_places":active,
            "residue_count":len(residues),"first_possible_ratio_height":bound,
            **counts,"hits":hits}


def next_height(p,q,kf,power,cap,budget):
    m,r,_ = ratio_lattice(p,q,kf,power)
    return min(cap,max(1024,isqrt(m*budget//max(1,len(r)))))


def extended_ratios(p,q,k,kf,power,cap,budget):
    lattice,used = append_good_places(p,q,k,power,ratio_lattice(p,q,kf,power))
    m,residues,_ = lattice
    height = min(cap,max(1024,isqrt(m*budget//max(1,len(residues)))))
    return {**search_ratios(p,q,k,kf,power,height,lattice),"good_places_without_infinity":used}


def denominator_floor(p,q,k,height):
    target = min(p,q)*(height+1)**6
    lower = int(integer_nthroot(target//k,6)[0])
    return lower if k*lower**6>=target else lower+1


def controls():
    p,q = 7**6*(2**6+3**6),7**6*(5**6+7**6)
    k = (p*2**6+q*3**6)//7**6
    for power,want in ((2,"1/343"),(6,"1/7")):
        hits = search_ratios(p,q,k,factors(k),power,64)["hits"]
        key = "scale_power_3" if power==2 else "scale"
        assert {"ratio":[2,3],key:want} in hits
        # Both *directions* of the reduced lattice are required.
        reverse = search_ratios(q,p,k,factors(k),power,64)["hits"]
        assert {"ratio":[3,2],key:want} in reverse
    m,r,_ = ratio_lattice(p,q,factors(k),6)
    direct = {(a,b) for a in range(1,65) for b in range(1,65)
              if gcd(a,b)==1 and any((a-z*b)%m==0 for z in r)}
    actual = list(ratio_pairs(m,r,64))
    assert len(actual)==len(set(actual)) and set(actual)==direct
    extended = extended_ratios(p,q,k,factors(k),6,64,30000)
    assert {"ratio":[2,3],"scale":"1/7"} in extended["hits"]
    p,q = 65,793
    k = p*2**6+q*7**6
    extension = extended_ratios(p,q,k,factors(k),6,64,30000)
    assert {"ratio":[2,7],"scale":"1"} in extension["hits"]
    assert all(prime!=7 for prime,_ in extension["good_places_without_infinity"])
    # This lattice includes a zero slope and exercises the non-invertible chart.
    actual = set(ratio_pairs(13,[0,2],34))
    assert actual=={(a,b) for a in range(1,35) for b in range(1,35)
                   if gcd(a,b)==1 and (a%13==0 or (a-2*b)%13==0)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cap",type=int,default=10**9)
    parser.add_argument("--square-cap",type=int,default=10**8)
    parser.add_argument("--extended-cap",type=int,default=10**12)
    parser.add_argument("--extended-square-cap",type=int,default=10**10)
    parser.add_argument("--output",type=Path,default=DATA/"cube_ratio_lattices.json")
    args = parser.parse_args()
    controls()
    source = json.loads((DATA/"moving_sixth_pairs.json").read_text(encoding="utf-8"))
    result = []
    for row in source["local_fibers"]:
        p,q,k = row["P"],row["Q"],int(row["K"])
        kf = {int(f):e for f,e in row["K_factorization"].items()}
        assert prod(f**e for f,e in kf.items())==k
        full = search_ratios(p,q,k,kf,6,next_height(p,q,kf,6,args.cap,30000))
        square = search_ratios(p,q,k,kf,2,next_height(p,q,kf,2,args.square_cap,50000))
        extended = extended_ratios(p,q,k,kf,6,args.extended_cap,12000)
        extended_square = extended_ratios(p,q,k,kf,2,args.extended_square_cap,12000)
        hits = []
        for match in full["hits"]+extended["hits"]:
            a,b = match["ratio"]
            scale = Fraction(match["scale"])
            x,y = (t*a*scale for t in row["arm1"])
            z,w = (t*b*scale for t in row["arm2"])
            proof = certify_candidate((row["F"],x,y,z),(w,row["E"]))
            if proof not in hits:
                hits.append(proof)
        facts = {"scale_numerator_divides":str(prod(f**(e//6) for f,e in kf.items()))}
        if not hits:
            facts["scale_denominator_at_least"] = denominator_floor(p,q,k,max(full["height"],extended["height"]))
        result.append({"input":{t:row[t] for t in ("F","E","P","Q","arm1","arm2","K")},
                       "direct":full,"first_square":square,"extended_direct":extended,
                       "extended_square":extended_square,"scale_facts":facts,"certificates":hits})
        print(row["F"],row["E"],full["height"],full["ratios_checked"],full["exact"],
              extended["height"],extended["ratios_checked"],extended["exact"],
              extended_square["height"],extended_square["exact"],flush=True)
    args.output.write_text(json.dumps({"fibers":result},indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
