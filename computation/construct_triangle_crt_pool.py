"""Generate Pythagorean cube classes using exact 2, 3 and 7 arithmetic."""
import argparse
import json
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import factorint


def mod_seven_values():
    # At a primitive projective direction, the scalar contributes a sixth power.
    tags=[]
    for m,n in [(r,1) for r in range(7)]+[(1,0)]:
        tags.append(2*m*n*(n**4-m**4)%7)
    assert set(tags)=={0,3,4}
    return tags


def valuation(value,p):
    e=0
    while value%p==0:
        e+=1
        value//=p
    return e


def directions(n,p):
    v=valuation(n,p)
    if not v:
        modulus=p**3
        return modulus,(0,n%modulus,-n%modulus)
    if v%3:
        return 1,()
    # This case contributes its entire valuation through n. Coprimality
    # already forces m to be a p-adic unit.
    return 1,(0,)


def crt_rows(n):
    a,x=directions(n,3)
    b,y=directions(n,7)
    if not x or not y:
        return 1,()
    inverse=pow(a,-1,b)
    return a*b,tuple(i+a*((j-i)*inverse%b) for i,j in product(x,y))


@lru_cache(maxsize=24000)
def small_factors(n):
    return factorint(n)


def core(A,B,F,m,n):
    f=Counter()
    for p in (2,m,n,n-m,n+m,F):
        f.update(small_factors(p))
    g=prod(int(p)**(e//3) for p,e in f.items())
    k=prod(int(p)**(e%3) for p,e in f.items())
    assert A*B*F==g**3*k
    return g,k


def generate(lower,upper,keep):
    choices={}
    visits=admissible=0
    for n in range(lower,upper+1):
        if n%2==0 and (n&-n).bit_length()%3:
            continue
        m0,slopes=crt_rows(n)
        for a in slopes:
            if (a+n)%2==0:
                a+=m0
            for m in range(a or 2*m0,n,2*m0):
                visits+=1
                if gcd(m,n)>1 or m%2==0 and (m&-m).bit_length()%3:
                    continue
                A,B,F=2*m*n,n*n-m*m,n*n+m*m
                R=A*B*F
                if any(valuation(R,p)%3 for p in (3,7)):
                    continue
                admissible+=1
                G,K=core(A,B,F,m,n)
                if K%7 not in (1,6):
                    continue
                old=choices.get(K)
                rec={"m":m,"n":n,"A":A,"B":B,"F":F,"R":R,"G":G,"K":K}
                if old is None or F<old["F"]:
                    choices[K]=rec
    return {"n_range":[lower,upper],"visited_crt_directions":visits,"valuation_compatible":admissible,
            "distinct_k":len(choices),"keep_smallest_k":keep,
            "mod_seven_projective_values":mod_seven_values(),
            "triangle_pool":[choices[k] for k in sorted(choices)[:keep]]}


def controls():
    for n in range(2,170):
        m,slopes=crt_rows(n)
        actual={r for r in range(1,n) if gcd(r,n)==1 and r%m in slopes}
        brute={r for r in range(1,n) if gcd(r,n)==1
               and all(valuation(r*n*(n**4-r**4),p)>=3 and
                       (n%p or valuation(n,p)%3==0) for p in (3,7))}
        assert actual==brute


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lower",type=int,default=5001)
    parser.add_argument("--upper",type=int,default=20000)
    parser.add_argument("--keep",type=int,default=120)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if not 2<=args.lower<=args.upper or args.keep<1:
        parser.error("use a positive height interval and record cap")
    controls()
    data=generate(args.lower,args.upper,args.keep)
    args.out.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8",newline="\n")
    print({k:v for k,v in data.items() if k!="triangle_pool"})
    print([(r["m"],r["n"],r["K"]) for r in data["triangle_pool"][:8]])


if __name__=="__main__":
    main()
