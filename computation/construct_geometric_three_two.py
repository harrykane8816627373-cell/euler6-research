"""Give a 3+2 sextic two explicit signed Mordell points using a geometric progression."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path

from sympy import primerange

from audit_linked_sixth_product import factors
from construct_direct_weighted_sextics import START, global_filter, local_signature, signature
from construct_three_two_blocks import lift
from reverse_phase_blocks import UNITS31
from reverse_projective_blocks import certified_prime
from search_conic_pencil import add_points
from search_elliptic_quadruples import certify_candidate
from sieve_three_two_rank_one import add, directions, mul, order_of_curve, reduction


def independence(n,points):
    for ell in (2,3,5,7):
        # Nonzero coefficient pairs modulo ell up to multiplication by a unit.
        lines={(1,b) for b in range(ell)}|{(0,1)}
        no_torsion=None
        witnesses=[]
        for p in primerange(5,360):
            if p==ell or 6*n%p==0:
                continue
            size=order_of_curve(n,p)
            if size%ell:
                no_torsion=p
            elif lines:
                g,h=(mul(size//ell,reduction(pt,p),p) for pt in points)
                removed=sorted((a,b) for a,b in lines if add(mul(a,g,p),mul(b,h,p),p) is not None)
                if removed:
                    witnesses.append({"p":p,"order":size,"scaled_points":[g,h],"removed":removed})
                    lines.difference_update(removed)
            if not lines and no_torsion:
                return {"prime":ell,"torsion_check_prime":no_torsion,"witnesses":witnesses}
    return None


def orbit(point,p):
    values=[None]
    nxt=point
    while nxt is not None:
        values.append(nxt)
        nxt=add(nxt,point,p)
    return values


def periodic(flags,bound):
    period=len(flags)
    # First bit corresponds to coefficient -bound.
    small=sum(1<<i for i in range(period) if flags[(i-bound)%period])
    width=2*bound+1
    repeat=((1<<(period*((width+period-1)//period)))-1)//((1<<period)-1)
    return small*repeat&((1<<width)-1)


def parity_sieve(P,Q,points,five):
    possibilities={(a,b) for a in (0,1) for b in (0,1)}
    record=[]
    for p in primerange(5,200):
        if 6*P*Q%p==0:
            continue
        g,h=(orbit(reduction(pt,p),p) for pt in points)
        if len(g)%2 and len(h)%2:
            continue
        target=directions(P,Q,p,five)
        keep=set()
        for a,b in possibilities:
            gs=g[a::2] if len(g)%2==0 else g
            hs=h[b::2] if len(h)%2==0 else h
            if any(add(u,v,p) in target for u in gs for v in hs):
                keep.add((a,b))
        if keep!=possibilities:
            record.append({"p":p,"orders":[len(g),len(h)],"surviving":sorted(keep)})
            possibilities=keep
        if not possibilities:
            break
    return {"surviving":sorted(possibilities),"places":record}


def sieve(P,Q,points,bound,five=True):
    tables=[]
    for p in primerange(5,200):
        if 6*P*Q%p==0:
            continue
        allowed=directions(P,Q,p,five)
        g,h=(orbit(reduction(pt,p),p) for pt in points)
        flags=[[add(a,b,p) in allowed for b in h] for a in g]
        passed=sum(sum(row) for row in flags)
        full=len(g)*len(h)
        if passed==full:
            continue
        tables.append((Fraction(passed,full),p,[periodic(row,bound) for row in flags]))
    tables.sort()
    live=[]
    for i in range(-bound,bound+1):
        mask=(1<<(2*bound+1))-1
        for _,p,table in tables:
            mask &= table[i%len(table)]
            if not mask:
                break
        while mask:
            bit=mask&-mask
            mask-=bit
            live.append((i,bit.bit_length()-1-bound))
    return [p for _,p,_ in tables],live


def make_point(n,points,coefficients):
    total=None
    for point,k in zip(points,coefficients):
        g=(point[0],point[1] if k>=0 else -point[1])
        k=abs(k)
        while k:
            if k&1:
                total=add_points((0,0,n),total,g)
            k//=2
            if k:
                g=add_points((0,0,n),g,g)
    return total


def study(x,y,bound):
    Q=x**6+y**6
    P=Q**2-(x*y)**6
    n=P*Q**2
    pts=[(Fraction(-Q*u*u),Fraction(Q*v**6)) for u,v in ((x,y),(y,x))]
    assert all(Y*Y==X**3+n for X,Y in pts)
    independence_proof=independence(n,pts)
    positive=add_points((0,0,n),*pts)
    assert positive[0]>0 and positive[1]**2==positive[0]**3+n
    primes,live=sieve(P,Q,pts,bound)
    hits=[]
    pending=[]
    for i,j in live:
        if max(abs(i),abs(j))>20:
            pending.append([i,j])
            continue
        point=make_point(n,pts,(i,j))
        if point:
            _,_,coords=lift(point,(P,Q,-1),(2,1,0),1)
            if coords:
                t,s,f=coords
                legs=(x*x*t,x*y*t,y*y*t,x*s,y*s)
                hits.append(certify_candidate((f,*legs[:3]),legs[3:]))
    return {"x":x,"y":y,"P":P,"Q":Q,"mordell_constant":str(n),"points":[list(map(str,pt)) for pt in pts],
            "positive_x_sum":list(map(str,positive)),"independence":independence_proof,"primes":primes,
            "parity_all_projective":parity_sieve(P,Q,pts,False),
            "parity_five_units":parity_sieve(P,Q,pts,True),
            "after_modular":len(live),"pending":pending,"counterexamples":hits}


def controls():
    P,Q=244,9
    point=(Q*Fraction(1,2)**2,Q*Fraction(5,2)**3)
    n=P*Q**2
    other=add_points((0,0,n),point,point)
    primes,live=sieve(P,Q,(point,other),4,False)
    assert (1,0) in live and (-1,1) in live
    assert make_point(n,(point,other),(-1,1))==point
    assert (1,0) in parity_sieve(P,Q,(point,other),False)["surviving"]
    reductions=[(orbit(reduction(point,p),p),orbit(reduction(other,p),p),p,directions(P,Q,p,False))
                for p in primes]
    for i in range(-4,5):
        for j in range(-4,5):
            assert ((i,j) in live)==all(add(g[i%len(g)],h[j%len(h)],p) in allowed
                                        for g,h,p,allowed in reductions)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=150)
    parser.add_argument("--index",type=int,default=10000)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    if min(a.height,a.index)<1:
        parser.error("positive bounds required")
    controls()
    counts=Counter()
    rows=[]
    for x in range(2,a.height+1):
        for y in range(1,x):
            if x*y%42 or x*y%31==0 or gcd(x,y)!=1:
                continue
            counts["primitive_parameters"]+=1
            q=x**6+y**6
            p=q*q-(x*y)**6
            if not any((p*i+q*j)%31==1 for i in UNITS31 for j in UNITS31):
                continue
            counts["five_units_at_31"]+=1
            if not all(local_signature(l,(signature(l,p),signature(l,q),signature(l,-1))) for l in START):
                continue
            counts["small_places"]+=1
            # P=(x^6+x^3*y^3+y^6)*(x^6-x^3*y^3+y^6).
            if global_filter(p,q,1,{}) is None:
                assert all(certified_prime(v) for n in (p,q) for v in factors(n))
                rows.append(study(x,y,a.index))
    a.out.write_text(json.dumps({"height":a.height,"index_bound":a.index,"counts":dict(counts),
                                 "seeds":rows},indent=2)+"\n",encoding="utf-8",newline="\n")
    print([(r["x"],r["y"],bool(r["independence"]),r["after_modular"]) for r in rows])
