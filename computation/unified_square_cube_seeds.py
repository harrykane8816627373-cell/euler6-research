#!/usr/bin/env python3
"""Build one-square and one-cube representations of the same residual."""

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import gcd, isqrt, prod
from pathlib import Path
from typing import NamedTuple

from sympy import integer_nthroot, primerange

from audit_single_cube_seeds import cube_root
from cayley_sixth_pairs import decimal_digits, multiply
from search_conic_pencil import square_root
from search_elliptic_quadruples import certify_candidate, residual_candidates


DATA = Path(__file__).with_name("data")
SMALL_INERT = tuple(p for p in primerange(7,421) if p%4 == 3)
KEY_PRIMES = (2,3,7,13,19,31,37,61,73,97,109)


class Bridge(NamedTuple):
    square_leg: Fraction
    square_base: Fraction
    cube_leg: Fraction
    cube_base: Fraction

    @property
    def residual(self):
        return self.square_leg**6 + self.square_base**2


def doubled(a, b):
    """Exact integral model after common scaling by 2*b^3."""
    a6,b6 = a**6,b**6
    return Bridge(2*a*b**3, abs(-8*b6*b6+36*a6*b6-27*a6*a6),
                  2*b**4, a*a*(9*a6-8*b6))


def bridge_at_multiple(a, b, index):
    """The y and x coordinates give square and cube residuals with different known legs."""
    a,b = Fraction(a),Fraction(b)
    if min(a,b) <= 0 or a == b or index < 1:
        raise ValueError("need two distinct positive legs and a positive index")
    c = b**6-a**6
    point = multiply((0,0,c), (a*a,b**3), index)
    if point is None:
        return None
    u,y = point
    if u <= 0 or y == 0:
        return None
    out = Bridge(a,abs(y),b,u)
    assert out.residual == b**6+u**3
    return out


@cache
def sixth_sums(p):
    powers = {pow(x,6,p) for x in range(p)}
    return frozenset((a+b)%p for a in powers for b in powers)


def split(n, p):
    v = 0
    while n%p == 0:
        n //= p
        v += 1
    return v,n


def local_read(value, p, modulus):
    value=Fraction(value)
    a,u=split(value.numerator,p)
    b,v=split(value.denominator,p)
    return a-b,u*pow(v,-1,modulus)%modulus


def local_failure(value, primes):
    e,u=local_read(value,2,8)
    if not ((e%6 == 0 and u == 1) or (e%6 == 1 and u%4 == 1)):
        return 2
    e,u=local_read(value,3,9)
    if e%6 or u not in (1,2):
        return 3
    for p in primes:
        e,u=local_read(value,p,p)
        if e%6 or u not in sixth_sums(p):
            return p
    return None


def sixth_key(value):
    keys=[]
    for p in KEY_PRIMES:
        modulus={2:8,3:9}.get(p,p)
        e,u=local_read(value,p,modulus)
        keys.append((e%6,pow(u,(p-1)//gcd(6,p-1),p) if p>=5 else u))
    return tuple(keys)


def sixth_root(value):
    r = square_root(value)
    return cube_root(r) if r is not None else None


def input_catalog():
    fixed=defaultdict(set)
    elliptic_ids={}
    square=json.loads((DATA/"exact_square_frontiers.json").read_text(encoding="utf-8"))
    for tag in ("auxiliary","local"):
        for row in square[tag]["squares"]:
            f,*known,root,_=row["row"]
            assert f**6-sum(a**6 for a in known)==root**2
            for d in set(known):
                remain=known.copy()
                remain.remove(d)
                fixed[f,*sorted(remain)].add("square")
    cube=json.loads((DATA/"single_cube_seeds.json").read_text(encoding="utf-8"))
    for row in cube["seed_library"]:
        f,*known,root=row["seed"]
        assert f**6-sum(a**6 for a in known)==root**3
        for d in set(known):
            remain=known.copy()
            remain.remove(d)
            fixed[f,*sorted(remain)].add("cube")
    original=len(fixed)
    for candidate in residual_candidates(DATA/"seven_term_seeds.csv",5,Counter()):
        f,*terms=candidate.coordinates
        coords=(f,*sorted(terms))
        fixed[coords].add("elliptic_seven_term")
        elliptic_ids.setdefault(coords,[*candidate.seed,candidate.multiple])
    buckets=defaultdict(list)
    for fs,types in sorted(fixed.items()):
        residual=fs[0]**6-sum(a**6 for a in fs[1:])
        buckets[sixth_key(residual)].append((fs,residual,sorted(types),elliptic_ids.get(fs)))
    return fixed,buckets,original


def tag_digest(n):
    n=abs(n)
    sizing=(n.bit_length()+7)//8
    return {"digits":decimal_digits(n),"sha256":hashlib.sha256(n.to_bytes(sizing,"big")).hexdigest()}


def crt_examples(indices):
    # The 2- and 3-adic unit branches, and all finite inert-prime gaps, can be locked at t=1.
    gaps=tuple(p for p in SMALL_INERT if len(sixth_sums(p))<p)
    mod=6*prod(gaps)
    examples=[]
    for index in indices:
        for depth in range(1,9):
            m=mod**depth
            k=64**(depth+1)
            a,b=1+k*m,1+(k+1)*m
            out=bridge_at_multiple(Fraction(a,b),1,index)
            if out is not None and local_failure(out.residual,SMALL_INERT) is None:
                k=Fraction(out.residual)
                examples.append({"index":index,"base_modulus":mod,"modulus_power":depth,
                                 "ratio":[a,b],"numerator":tag_digest(k.numerator),
                                 "denominator":tag_digest(k.denominator)})
                break
        else:
            raise ArithmeticError(f"CRT construction not found at index {index}")
    return examples


def run(height):
    gaps=tuple(p for p in SMALL_INERT if len(sixth_sums(p))<p)
    fixed,buckets,original=input_catalog()
    counts=Counter({"left_equal_local_keys":0})
    first=[]
    both=[]
    collisions=[]
    key_collisions=[]
    for b in range(2,height+1):
        b6=b**6
        for a in range(b-1,0,-1):
            a6=a**6
            if 9*a6 <= 8*b6:
                break
            if gcd(a,b) != 1:
                continue
            out=doubled(a,b)
            k=out.residual
            counts["positive"]+=1
            fail=next((p for p in gaps if k%p not in sixth_sums(p)),None)
            if fail is not None:
                counts[f"prime_{fail}"]+=1
                continue
            counts["everywhere_local"]+=1
            if len(first)<12:
                first.append({"ratio":[a,b],"doubled_model":list(out),"K":k})
            sq=isqrt(out.cube_base)
            u,exact=integer_nthroot(out.square_base,3)
            if sq*sq==out.cube_base or exact:
                both.append({"ratio":[a,b],"K":k,"cube_seed_completed":sq*sq==out.cube_base,
                             "square_seed_completed":exact})
            for coords,residual,types,elliptic_id in buckets.get(sixth_key(k),()):
                counts["left_equal_local_keys"]+=1
                scalar=sixth_root(Fraction(residual,k))
                if scalar is None:
                    first_prime=None
                    for p in primerange(5,500):
                        e,u=local_read(k,p,p)
                        v,w=local_read(residual,p,p)
                        if e%6!=v%6 or pow(u*pow(w,-1,p)%p,(p-1)//gcd(6,p-1),p)!=1:
                            first_prime=p
                            break
                    key_collisions.append({"ratio":[a,b],"left_elliptic_id":elliptic_id,
                                           "left_residual":tag_digest(residual),
                                           "first_extra_prime":first_prime})
                    continue
                record={"ratio":[a,b],"fixed":[str(x) if x.bit_length()<14000 else tag_digest(x) for x in coords],
                        "scale":str(scalar),"sources":types,"left_elliptic_id":elliptic_id}
                if sq*sq==out.cube_base:
                    record["counterexample"]=certify_candidate(coords,(scalar*out.cube_leg,scalar*sq))
                elif exact:
                    record["counterexample"]=certify_candidate(coords,(scalar*out.square_leg,scalar*u))
                collisions.append(record)
    return {"height":height,"inert_gap_primes":gaps,"counts":dict(counts),
            "first_locally_soluble":first,"direct_lifts":both,"left_catalog_size":len(fixed),
            "left_integer_seed_projections":original,
            "left_catalog_already_both":sum({"square","cube"}<=types for types in fixed.values()),
            "rejected_equal_local_keys":key_collisions,
            "exact_left_joins":collisions,"crt_examples":crt_examples((2,3,5,7,11))}


def controls():
    degenerate=doubled(1,1)
    assert degenerate.residual == 65 and degenerate.cube_base==degenerate.square_base==1
    for a,b in ((53,54),(54,55),(56,57),(59,60),(61,62)):
        old=bridge_at_multiple(a,b,2)
        assert old is not None
        scalar=2*b**3
        actual=doubled(a,b)
        assert actual == Bridge(old.square_leg*scalar,old.square_base*scalar**3,
                                old.cube_leg*scalar,old.cube_base*scalar**2)
        assert actual.residual==actual.cube_leg**6+actual.cube_base**3
        assert local_failure(actual.residual,SMALL_INERT) is None
    assert sixth_key(65) == sixth_key(65*19**6)
    assert sixth_root(Fraction(65,65*19**6))==Fraction(1,19)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=2500)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    if args.height<2:
        parser.error("height must be at least 2")
    controls()
    result=json.dumps(run(args.height),indent=2,sort_keys=True)+"\n"
    if args.out:
        args.out.write_text(result,encoding="utf-8",newline="\n")
    else:
        print(result,end="")


if __name__=="__main__":
    main()
