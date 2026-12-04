"""Search all surviving complementary two-descent classes by translation."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from sympy import primerange

from close_geometric_complementary_quotient import finite_image
from search_conic_pencil import add_points
from search_joint_reciprocal_cover import DATA, get_cover, homogeneous, lift_point, search
from sieve_rank_three_two_covers import basis_samples, check_samples
from sieve_three_two_rank_one import add, mul, reduction


def square_roots(p):
    return {y*y % p:y for y in range(p)}


def parametric_tables(source, cap, cover, disc, n, shifts):
    """Apply the same target image to the known span and its translated cover."""
    P,Q,k=(source[key] for key in ("P","Q","scale"))
    tables={mask:[] for mask in shifts}
    for p in primerange(5,cap+1):
        if 6*n%p==0:
            continue
        allowed=finite_image(P,Q,k,p)
        roots=square_roots(p)
        target=tuple(allowed)
        shift={m:reduction(pt,p) if pt is not None else None for m,pt in shifts.items()}
        for mask in (2,5):
            base=shift[mask]
            local={p} if base in allowed else set()
            for x in range(p):
                y=roots.get((x**3+n)%p)
                if y is None:
                    continue
                d=mul(2,(x,y),p)
                if add(d,base,p) in allowed or (d is not None and add((d[0],-d[1]%p),base,p) in allowed):
                    local.add(x)
            tables[mask].append((p,local))

        if disc%p==0:
            continue
        # Translate the target backwards and collapse the two signs for testing R.
        images={}
        for mask in (1,3,4):
            neg=shift[mask]
            if neg is not None:
                neg=(neg[0],-neg[1]%p)
            inverse={add(pt,neg,p) for pt in target}
            images[mask]={(pt[0],pt[1]*pt[1]%p) for pt in inverse if pt is not None}
        local={m:set() for m in images}
        r,h,g=cover
        for x in range(p+1):
            u,v=(1,0) if x==p else (x,1)
            R=homogeneous(r,u,v)%p
            if R==0:
                # Keep every chart at a pole for cross-checks at other primes.
                for values in local.values():
                    values.add(x)
                continue
            if R not in roots:
                continue
            inverse=pow(R,-1,p)
            key=(homogeneous(h,u,v)*inverse%p,homogeneous(g,u,v)**2*inverse**3%p)
            for mask,points in images.items():
                if key in points:
                    local[mask].add(x)
        for mask,values in local.items():
            tables[mask].append((p,values))
    return tables


def exact_targets(mask,cover,found,base,n):
    if mask in (2,5):
        yield base, None  # The parameter point at infinity maps to the shift.
    for u,v,w in found:
        if mask in (2,5):
            assert v
            X,Y=Fraction(u,v), Fraction(w,v*v)
        else:
            X=Fraction(homogeneous(cover[1],u,v),w*w)
            Y=Fraction(homogeneous(cover[2],u,v),w**3)
        for sign in ((1,-1) if Y else (1,)):
            pt=X, sign*Y
            if mask in (2,5):
                pt=add_points((0,0,n),pt,pt)
            yield add_points((0,0,n),pt,base), [u,v,w]


def controls():
    # Move a known positive projection through translation, even at a denominator prime.
    P,Q=244,9
    n=P**3*Q**2
    source={"P":P,"Q":Q,"scale":1}
    a=(Fraction(-P*Q,25),Fraction(8*P*P*Q,125))
    masks={m:a for m in (1,2,3,4,5)}
    tables=parametric_tables(source, 31, ([0]*5, [0]*5, [0]*7), 0, n, masks)
    for p,directions in tables[2]:
        assert p in directions
    masks[2]=(a[0],-a[1])
    tables=parametric_tables(source,31,([0]*5,[0]*5,[0]*7),0,n,masks)
    for p,directions in tables[2]:
        pt=reduction(a,p)
        assert (p if pt is None else pt[0]) in directions
    u,v=a[0].numerator,a[0].denominator
    w=int(a[1]*v*v)
    assert Fraction(w,v*v)==a[1]
    values=exact_targets(2,None,[(u,v,w)],masks[2],n)
    assert a in {pt for pt,_ in values}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--prime-limit",type=int,default=1300)
    parser.add_argument("--budget",type=int,default=200_000)
    parser.add_argument("--lattice-cap",type=int,default=120_000)
    parser.add_argument("--height-cap",type=int,default=10**20)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.prime_limit<61 or min(args.budget,args.height_cap,args.lattice_cap)<1:
        parser.error("include prime 61 and use positive search bounds")
    controls()
    source=next(r for r in json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))["rows"]
                if (r["x"],r["y"])==(798,761))
    n=int(source["constant"])
    gp=args.gp.resolve()
    polys,samples=basis_samples(source,gp,args.prime_limit)
    classes=check_samples(source,polys,samples)
    assert classes["G_and_H_classes"]==[5,7]
    assert classes["surviving_classes"]==[1,2,3,4,5]
    cover,disc=get_cover(n,gp,3)
    assert list(map(str,cover[0]))==classes["basis_cover_coefficients"][2]
    G,H=(tuple(map(Fraction,pt)) for pt in source["points"])
    shifts={1:G,2:add_points((0,0,n),G,H),3:H,4:None,5:G}
    tables=parametric_tables(source,args.prime_limit,cover,disc,n,shifts)
    rows=[]
    for mask,table in tables.items():
        quartic=[0,1,0,0,n] if mask in (2,5) else cover[0]
        result=search((quartic,),table,args.height_cap,args.budget,lattice_cap=args.lattice_cap)
        candidates=[]
        for pt,parameter in exact_targets(mask,cover,result.get("quartic_points",()),shifts[mask],n):
            identity=lift_point(source,pt) if pt is not None else None
            if identity:
                candidates.append({"parameter":parameter,"identity":identity})
        row={"class":mask,"by_prime":[[p,len(opts),p in opts] for p,opts in table],
             "counterexamples":candidates,**result}
        rows.append(row)
        print(mask,row.get("height"),row.get("counts"),row.get("local_obstruction"),candidates,flush=True)
    output={"parameters":[798,761],"prime_limit":args.prime_limit,"budget":args.budget,
            "height_cap":args.height_cap,"lattice_cap":args.lattice_cap,"outside_known_span_cover":[list(map(str,row)) for row in cover],
            "charts":[{"class":mask,"shift":list(map(str,pt)) if pt is not None else None,
                       "initial_cover":"doubling" if mask in (2,5) else 4}
                      for mask,pt in shifts.items()],"certificates":rows}
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
