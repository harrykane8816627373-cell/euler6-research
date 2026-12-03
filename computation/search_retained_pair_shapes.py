"""Complete a pair shape inherited from an actual square or cube seed."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, lcm, prod
from pathlib import Path

from sympy import integer_nthroot, primerange, sqrt_mod

from audit_coupled_cubic_quotient import classify
from audit_shared_square_cube_charts import arms_at, factor, first_bad, joined_scales
from audit_moving_sixth_pairs import coefficient, conic_seed, local_at, projective_conic, sixths
from search_cube_ratio_lattices import (append_good_places, controls as lattice_controls,
                                       denominator_floor, extended_ratios, lift_roots,
                                       ratio_lattice, ratio_pairs)
from search_elliptic_quadruples import certify_candidate
from search_ternary_cubic_lattices import run_fiber
from unified_square_cube_seeds import local_read, sixth_root


@cache
def finite_pass(p, fixed, residue, k):
    # A vanishing coefficient needs its exact valuation and unit at a later stage.
    return residue==0 or local_at(p,fixed,residue,-k)


def four_term_local(prime, coeffs):
    """Local solubility of the surface before choosing the second pair shape."""
    m=prime**3 if prime in (2,3) else prime
    signature=[coefficient(n,prime,m) for n in coeffs]
    for e in {v for v,_ in signature}:
        group=[u for v,u in signature if v==e]
        if len(group)<2:
            continue
        if prime>=421:
            if len(group)>=3 or pow(-group[0]*pow(group[1],-1,prime),
                                    (prime-1)//gcd(6,prime-1),prime)==1:
                return True
            continue
        sums={(0,False)}
        for v,u in signature:
            weight=u*prime**((v-e)%6)%m
            sums={((a+weight*b)%m, flag or (v==e and b%prime!=0))
                  for a,flag in sums for b in sixths(m)}
        if (0,True) in sums:
            return True
    return False


def scan(ratio, shape, pool):
    f,a=ratio
    k=f**6-a**6
    fixed=sum(t**6 for t in shape)
    counts=Counter()
    survivors=[]
    support=sorted(set(factor(k))|set(factor(fixed)))
    stages=(2,3,7,13,19,31,37,43,61)
    steps=[(p,p**3 if p in (2,3) else p) for p in stages]
    for u,v,b in pool:
        for p,m in steps:
            r=b%m
            if (not finite_pass(p,fixed,r,k) if r%p else not local_at(p,fixed,b,-k)):
                counts["small_prime"]+=1
                break
        else:
            if any(not local_at(p,fixed,b,-k) for p in support if p not in stages):
                counts["fixed_support"]+=1
                continue
            if any(not local_at(p,fixed,b,-k) for p in range_primes if p not in stages and p not in support):
                counts["other_small_prime"]+=1
                continue
            if any(not local_at(p,fixed,b,-k) for p in factor(b) if p>419 and p not in support):
                counts["new_support"]+=1
                continue
            assert first_bad(fixed,b,k) is None
            survivors.append([u,v])
    surface_bad=[p for p in sorted(set((2,3,*range_primes)) | set(support))
                 if not four_term_local(p,(fixed,1,1,-k))]
    assert sum(counts.values())+len(survivors)==len(pool)
    assert not (surface_bad and survivors)
    return {"shape":shape,"counts":dict(counts),"unrestricted_surface_bad_primes":surface_bad,
            "everywhere_local_free_arms":survivors}


range_primes=tuple(primerange(5,421))


def is_local_cube(value, prime):
    if not value:
        return False
    modulus=9 if prime==3 else prime
    v,u=local_read(value,prime,modulus)
    if v%3:
        return False
    return u in (1,8) if prime==3 else pow(u,(prime-1)//gcd(3,prime-1),prime)==1


def exceptional_directions(p,q,u,v,ell):
    """Resolve zeros and poles of the rational conic map at simple roots."""
    den=lcm(u.denominator,v.denominator)
    a,b=int(u*den),int(v*den)
    forms=[(-p*a,-2*q*b,q*a),(p*b,-2*p*a,-q*b),(p,0,q)]
    for flip in (False,True):
        for form in forms:
            c,s,r=form[::-1] if flip else form
            g=gcd(c,s,r)
            c,s,r=c//g,s//g,r//g
            if ell==2:
                roots=[t for t in (0,1) if ((r*t+s)*t+c)%ell==0]
            elif r%ell:
                roots=[(-s+int(z))*pow(2*r,-1,ell)%ell
                       for z in sqrt_mod((s*s-4*r*c)%ell,ell,all_roots=True)]
            else:
                roots=[-c*pow(s,-1,ell)%ell] if s%ell else []
            for t in roots:
                if (2*r*t+s)%ell==0:
                    continue
                modulus=ell
                for depth in range(1,7):
                    for j in range(min(ell,32)):
                        trial=t+j*modulus
                        yield (1,trial) if flip else (trial,1)
                    t-=modulus*((((r*t+s)*t+c)//modulus)*pow(2*r*t+s,-1,ell)%ell)
                    modulus*=ell
                    t%=modulus


def lock_depths(p,q,u,v,places,directions):
    common=lcm(u.denominator,v.denominator)
    h,j=int(u*common),int(v*common)
    depths=[]
    for ell,(a,b) in zip(places,directions):
        forms=(h*(q*a*a-p*b*b)-2*q*j*a*b,
               j*(p*b*b-q*a*a)-2*p*h*a*b,common*(p*b*b+q*a*a))
        if not all(forms):
            raise ArithmeticError("parameter meets an axis or pole")
        depths.append(max(local_read(t,ell,ell)[0] for t in forms)+(2 if ell==3 else 1))
    return depths


def simultaneous_conic(p,q,k,origin,places,lock=False):
    u,v=origin
    local=[]
    for ell in places:
        for n in range(12000 if ell in (2,3,7) else min(256,2*ell)):
            candidates=[(n,1)]
            if n%ell==0:
                candidates.append((1,n))
            choice=next((pair for pair in candidates if
                         all(is_local_cube(x,ell) for x in projective_conic(p,q,u,v,*pair))),None)
            if choice is not None:
                local.append(choice)
                break
        else:
            choice=next((pair for pair in exceptional_directions(p,q,u,v,ell) if
                         all(is_local_cube(x,ell) for x in projective_conic(p,q,u,v,*pair))),None)
            if choice is None:
                raise ArithmeticError(f"local conic parameter missing at {ell}")
            local.append(choice)
    depths=lock_depths(p,q,u,v,places,local) if lock else []
    for depth in ([None] if lock else range(1,15)):
        moduli=[ell**e for ell,e in zip(places,depths or [depth]*len(places))]
        m=prod(moduli)
        weights=[(m//n)*pow(m//n,-1,n) for n in moduli]
        a,b=[sum(w*x for w,x in zip(weights,coords))%m for coords in zip(*local)]
        x,y=map(abs,projective_conic(p,q,u,v,a,b))
        if not all(is_local_cube(z,ell) for z in (x,y) for ell in places):
            continue
        assert p*x*x+q*y*y==k
        bad=next((l for l in primerange(421,10000) if l not in places and
                  not all(is_local_cube(z,l) for z in (x,y))),None)
        return {"places":places,"local_directions":local,"crt_depth":depth,"individual_depths":depths,
                "parameter":[str(a),str(b)],"positive_coordinates":[str(x),str(y)],
                "first_extra_failure_through_10000":bad}
    raise ArithmeticError("CRT precision did not suffice")


def projective_box(p,q,k,height):
    lattice,_=append_good_places(p,q,k,6,ratio_lattice(p,q,factor(k),6))
    modulus,slopes,_=lattice
    filters=[]
    for ell in primerange(5,200):
        if modulus*p*q*k%ell==0:
            continue
        valid={k*t%ell for t in sixths(ell)}
        allowed=[bytes((p*pow(i,6,ell)+q*pow(j,6,ell))%ell in valid for j in range(ell))
                 for i in range(ell)]
        count=sum(map(sum,allowed))-1
        if count < ell*ell-1:
            filters.append((Fraction(count,ell*ell-1),ell,allowed))
    filters=sorted(filters,key=lambda t:t[0])[:12]
    counts=[0]*len(filters)
    seen=exact=0
    hits=[]
    for i,j in ratio_pairs(modulus,slopes,height):
        seen+=1
        for index,(_,ell,allowed) in enumerate(filters):
            if not allowed[i%ell][j%ell]:
                counts[index]+=1
                break
        else:
            exact+=1
            scale=sixth_root(Fraction(k,p*i**6+q*j**6))
            if scale is not None:
                hits.append({"ratio":[i,j],"scale":str(scale)})
    assert seen==exact+sum(counts)
    return {"height":height,"lattice_vectors":seen,"filters":[[ell,n] for (_,ell,_),n in zip(filters,counts)],
            "exact_tests":exact,"hits":hits}


def modular_axes(p,q,k,ell):
    modulus=9 if ell==3 else ell
    values=sixths(modulus)
    return sorted({tuple(int(t%ell!=0) for t in (x,y,z))
                   for x in values for y in values for z in values if (x or y or z)
                   and (p*x+q*y-k*z)%modulus==0})


def merge_roots(lattice,m,roots):
    n,slopes,active=lattice
    inv=pow(n,-1,m)
    return n*m,sorted(a+n*((b-a)*inv%m) for a in slopes for b in roots),active


def denominator_box(p,q,k,height):
    """Search i/h with j forced onto deep residue classes on this specific fiber."""
    coeffs=(p,q,k)
    if any(gcd(a,b)>1 for a,b in ((p,q),(p,k),(q,k))) or any(
            e>=6 for a in coeffs for e in factor(a).values()):
        raise ValueError("transposed primitive chart requires disjoint sixth-free coefficients")
    axes={l:modular_axes(p,q,k,l) for l in (3,7,19,61)}
    if axes!={3:[(0,1,1)],7:[(0,1,1)],19:[(0,1,1),(1,0,1)],61:[(1,0,1)]}:
        raise ValueError("different unit patterns on the proposed chart")
    base=ratio_lattice(p,-k,factor(q),6)
    base=merge_roots(base,21,[0])
    base=merge_roots(base,*lift_roots(p,-k,61,6))
    branches=[]
    hits=[]
    imax=int(integer_nthroot((k*height**6-1)//p,6)[0])
    for label,m,roots in (("19|i",19,[0]),("19|j",*lift_roots(p,-k,19,6))):
        grid,used=append_good_places(p,-k,-q,6,merge_roots(base,m,roots))
        mod,slopes,_=grid
        tested=0
        filtered=0
        screens=[]
        for ell in (13,19,31,37,43,61,67,73,79,97,103,109):
            if mod%ell==0:
                continue
            values={q*t%ell for t in sixths(ell)}
            masks=[bytes((k*pow(h,6,ell)-p*pow(i,6,ell))%ell in values for h in range(ell))
                   for i in range(ell)]
            screens.append((ell,masks))
        for i,h in ratio_pairs(mod,slopes,max(height,imax)):
            if h>height or i>imax:
                continue
            tested+=1
            if any(not table[i%l][h%l] for l,table in screens):
                continue
            n=k*h**6-p*i**6
            if n<=0:
                continue
            assert n%q==0
            filtered+=1
            j,ok=integer_nthroot(n//q,6)
            if ok:
                hits.append([i,int(j),h])
        branches.append({"branch":label,"modulus":str(mod),"slope_count":len(slopes),
                         "extra_places":used,"vectors_in_rectangle":tested,"exact_tests":filtered})
    return {"h_at_most":height,"i_at_most":imax,"unit_patterns":axes,
            "branches":branches,"integer_hits":hits}


def inspect_fiber(gp,ratio,first,second,h_bound):
    f,a=ratio
    p,q,k=sum(t**6 for t in first),sum(t**6 for t in second),f**6-a**6
    places=sorted(set(primerange(2,421))|set(factor(p))|set(factor(q))|set(factor(k)))
    origin=conic_seed(gp,k,p,q)
    conic=simultaneous_conic(p,q,k,origin,places)
    repaired=simultaneous_conic(p,q,k,origin,sorted(set(places)|set(primerange(421,998))),lock=True)
    lattice=extended_ratios(p,q,k,factor(k),6,10**13,24000)
    wide=projective_box(p,q,k,10**12)
    hits=[]
    for match in wide["hits"]:
        i,j=match["ratio"]
        s=Fraction(match["scale"])
        hits.append(certify_candidate((f,a,first[0]*i*s,first[1]*i*s),
                                      (second[0]*j*s,second[1]*j*s)))
    for point in (conic,repaired):
        roots=[]
        for val in map(Fraction,point["positive_coordinates"]):
            n,good=integer_nthroot(val.numerator,3)
            d,ok=integer_nthroot(val.denominator,3)
            if good and ok:
                roots.append(Fraction(n,d))
        if len(roots)==2:
            x,y=joined_scales(p,q,k,point["positive_coordinates"],[r*r for r in roots])
            hits.append(certify_candidate((f,a,first[0]*x,first[1]*x),(second[0]*y,second[1]*y)))
    if not wide["hits"] and all(e<6 for e in factor(k).values()):
        floor=denominator_floor(p,q,k,wide["height"])
        wide.update(scale_denominator_at_least=floor,primitive_rhs_at_least=f*floor)
    input_row=dict(F=f,E=a,P=p,Q=q,K=k,arm1=first,arm2=second)
    signed_cubic=run_fiber(input_row,10**24,50000,729)
    hits.extend(r["counterexample"] for r in signed_cubic["hits"] if "counterexample" in r)
    transposed=None
    if (f,a,tuple(first),tuple(second))==(1045,378,(454,935),(378,1381)):
        transposed=denominator_box(p,q,k,h_bound)
        for i,j,h in transposed["integer_hits"]:
            hits.append(certify_candidate((f*h,a*h,first[0]*i,first[1]*i),(second[0]*j,second[1]*j)))
        if not transposed["integer_hits"]:
            transposed["primitive_rhs_at_least"]=f*(transposed["h_at_most"]+1)
    return {"ratio":ratio,"pairs":[first,second],"P":p,"Q":q,"K":k,
            "conic_origin":list(map(str,origin)),"conic_point":conic,"conic_through_997":repaired,
            "cubic_quotient":classify(input_row),"signed_cubic_box":signed_cubic,
            "relative_scale_box":lattice,"projective_scale_box":wide,
            "transposed_denominator_box":transposed,"counterexamples":hits}


def audit(data,h,gp,h_bound):
    pool=[(u,v,u**6+v**6) for v in range(1,h+1) for u in range(1,v+1) if gcd(u,v)==1]
    results=[]
    fibers=[]
    for item in data["shared_one"]:
        ratio=tuple(item["left_ratio"])
        shapes=set()
        for name,ids in (("square",item["square_ids"]),("cube",item["cube_ids"])):
            for i in ids:
                shapes.update(arms_at(data[name+"_seeds"][i],ratio))
        rows=[scan(ratio,s,pool) for s in sorted(shapes)]
        results.append({"ratio":ratio,"arms":rows})
        for row in rows:
            for pair in row["everywhere_local_free_arms"]:
                fibers.append(inspect_fiber(gp,ratio,row["shape"],pair,h_bound))
    return {"free_arm_height":h,"primitive_free_shapes":len(pool),"ratios":results,"fibers":fibers}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=1536)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--denominator-height",type=int,default=10**20)
    parser.add_argument("--charts",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.height,args.denominator_height)<1:
        parser.error("positive height required")
    lattice_controls()
    demo=projective_box(65,793,65*2**6+793*7**6,16)
    assert {"ratio":[2,7],"scale":"1"} in demo["hits"]
    for p,i,j,h in ((20035,399,61,1),(3086749,21,1159,2)):
        q=23531
        k,r=divmod(p*i**6+q*j**6,h**6)
        assert not r and [i,j,h] in denominator_box(p,q,k,h)["integer_hits"]
    result=audit(json.loads(args.charts.read_text(encoding="utf-8")),args.height,
                 args.gp.resolve(),args.denominator_height)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
