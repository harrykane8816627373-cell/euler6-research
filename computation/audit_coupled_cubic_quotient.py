#!/usr/bin/env python3
"""Compute the coupled cubic-quotient target classes of the moving fibers."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from math import prod
from pathlib import Path

from audit_linked_sixth_product import factors, sixth_root
from audit_moving_sixth_pairs import cube_root
from search_elliptic_quadruples import certify_candidate
from verify_k3_cubic_rank import cubic_rows, rank_mod3


DATA = Path(__file__).with_name("data")


def image(p,q,k,u,v):
    assert p*u**3+q*v**3==k
    d = p*q*k
    x,y = -4*p*q*u*v,4*p*q*(p*u**3-q*v**3)
    assert y*y==x**3+16*d*d
    return x,y


def recover(p,q,k,x,y):
    d = p*q*k
    if not -4*d<y<4*d or x>=0:
        return None
    a = Fraction(4*d+y,8*p*p*q)
    b = Fraction(4*d-y,8*p*q*q)
    u,v = cube_root(a),cube_root(b)
    if u is None or v is None:
        return None
    assert p*u**3+q*v**3==k and u*v==-x/(4*p*q)
    return u,v


def classify(row):
    p,q,k = row["P"],row["Q"],int(row["K"])
    exponents = Counter()
    for n in (p,q,k):
        exponents.update(factors(n))
    f = {u:v%3 for u,v in sorted(exponents.items()) if v%3}
    assert 3 not in f
    c = prod(u**v for u,v in f.items())
    primes = sorted(f)
    rational,eisenstein,m,n = cubic_rows(f)
    d_r = m-rank_mod3(rational,m)
    d_e = n-rank_mod3(eisenstein,n)
    beta = Counter(factors(p))
    beta.update({u:2*e for u,e in factors(q).items()})
    v = [beta.get(u,0)%3 for u in primes]
    extra = {u:e%3 for u,e in beta.items() if e%3 and u not in f}
    assert not extra and all(sum(a*b for a,b in zip(z,v))%3==0 for z in rational)
    torsion = [f[u] for u in primes]
    non_torsion = rank_mod3([v,torsion],m)>1
    equality = []
    a,b = sixth_root(Fraction(k,2*p)),sixth_root(Fraction(k,2*q))
    if a and b:
        u,v0 = row["arm1"]
        s,t = row["arm2"]
        equality.append(certify_candidate((row["F"],u*a,v0*a,s*b),(t*b,row["E"])))
    return {"input":{z:row[z] for z in ("F","E","arm1","arm2","P","Q","K")},
            "cubefree_product":str(c),"factorization":f,"beta_prime_order":primes,
            "required_beta":v,"torsion_beta":torsion,"beta_not_in_torsion":non_torsion,
            "local_image_upper_dimensions":[d_r,d_e],"rank_upper":d_r+d_e-1,
            "equality_counterexamples":equality}


def controls():
    p,q = 65,793
    u,v = Fraction(2,7)**2,Fraction(3,7)**2
    k = p*u**3+q*v**3
    x,y = image(p,q,k,u,v)
    assert recover(p,q,k,x,y)==(u,v)
    assert (4*p*q*k-y)/(8*p*q*q)==v**3
    assert (4*p*q*k+y)/(8*p*p*q)==u**3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DATA/"coupled_cubic_quotient.json")
    args = parser.parse_args()
    controls()
    source = json.loads((DATA/"moving_sixth_pairs.json").read_text(encoding="utf-8"))
    rows = [classify(row) for row in source["local_fibers"]]
    args.output.write_text(json.dumps({"fibers":rows},indent=2)+"\n",encoding="utf-8")
    print("non-torsion class",sum(row["beta_not_in_torsion"] for row in rows))
    print("rank bounds",dict(Counter(row["rank_upper"] for row in rows)))


if __name__=="__main__":
    main()
