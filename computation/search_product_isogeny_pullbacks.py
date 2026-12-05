"""Search the three-isogeny pullback of a product class, with optional doubling."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from sympy import primerange

from audit_three_two_product_quotient import inverse
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import certify_candidate
from search_joint_reciprocal_cover import DATA, search
from sieve_rank_three_two_covers import basis_samples, finite_labels
from sieve_shared_reciprocal_classes import affine_and_infinity, combinations
from sieve_three_two_rank_one import add, reduction


def negative(pt):
    return (pt[0],-pt[1]) if pt is not None else None


def dual_map(point,n):
    """Map y²=x³−27n to y²=x³+n, where n=d²."""
    if point is None or point[0]==0:
        return None
    x,y=point
    return (x**3-108*n)/(9*x*x), y*(x**3+216*n)/(27*x**3)


def dual_map_mod(point,n,p):
    x,y=point
    if not x:
        return None
    return (x**3-108*n)*pow(9*x*x,-1,p)%p, y*(x**3+216*n)*pow(27*x**3,-1,p)%p


def projective_product_images(P,Q,k,d,ncomp,p,allowed=None):
    """Read the product point and complementary class from the same source point."""
    _,label=finite_labels(ncomp,p)
    result=set()
    xc=-P*Q*pow(k,-2,p)%p
    yc=P*P*Q*pow(k,-3,p)%p
    for t2,t3,s,f in affine_and_infinity(P,Q,p):
        if f:
            comp=(xc*s*s%p,yc*t3%p)
            point=(-d*t2*s*s%p,d*(2*P*t3*t3-1)%p)
        else:
            comp,point=None,None
        if allowed is None or label(comp) in allowed:
            result.add(point)
    return result


def recipes(source,complement,places,charts,L):
    P,Q=(source[x] for x in ("P","Q"))
    d=4*P*Q
    n=d*d
    ncomp=int(complement["constant"])
    k=complement["scale"]
    result={name:[] for name in charts}
    for p,local in places:
        roots,read=finite_labels(ncomp,p)
        labels=None
        if roots and all(local):
            labels=combinations([read(pt[2]) for pt in local])
        targets={
            "unrestricted": projective_product_images(P,Q,k,d,ncomp,p,
                             None if labels is None else {labels[m] for m in (1,2,3,4,5)}),
            "mask4": projective_product_images(P,Q,k,d,ncomp,p,
                             None if labels is None else {labels[4]}),
        }
        shifts={name:reduction(base,p) for name,(_,base) in charts.items()}
        rules={}
        for name,(degree,_) in charts.items():
            target=targets["mask4" if degree==2 else "unrestricted"]
            rules[name]={p} if shifts[name] in target else set()
        squares={y*y%p:y for y in range(p)}
        for z in range(p):
            x=L*L*z%p
            y=squares.get((x**3-27*n)%p)
            if y is None:
                continue
            r=dual_map_mod((x,y),n,p)
            twice=add(r,r,p)
            for name,(degree,_) in charts.items():
                image=r if degree==1 else twice
                opposite=None if image is None else (image[0],-image[1]%p)
                target=targets["mask4" if degree==2 else "unrestricted"]
                base=shifts[name]
                if add(image,base,p) in target or add(opposite,base,p) in target:
                    rules[name].add(z)
        for name,slopes in rules.items():
            result[name].append((p,slopes))
    return result


def check_lift(source,point):
    if point is None:
        return None
    P,Q,x,y=(source[key] for key in ("P","Q","x","y"))
    ans=inverse(P,Q,point,1)
    if ans is None or min(ans)<=0:
        return None
    t,s=map(square_root,ans)
    if t is None or s is None:
        return None
    return certify_candidate((Fraction(1),x*x*t,x*y*t,y*y*t),(x*s,y*s))


def controls():
    n=Fraction(16)
    # The first point on the dual to y²=x³+16 comes from the Fermat cubic.
    pt=(Fraction(12),Fraction(36))
    assert pt[1]**2==pt[0]**3-27*n
    image=dual_map(pt,n)
    assert image[1]**2==image[0]**3+n
    for p in primerange(5,40):
        assert dual_map_mod(tuple(int(a)%p for a in pt),int(n),p)==reduction(image,p)
    P,Q,k=244,9,1
    d=4*P*Q
    ncomp=P**3*Q**2
    t,s=Fraction(2,5),Fraction(1,5)
    product=(-d*t*t*s*s,d*(2*P*t**6-1))
    for p in primerange(5,40):
        if 6*d%p:
            assert reduction(product,p) in projective_product_images(P,Q,k,d,ncomp,p)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--prime-limit",type=int,default=1300)
    p.add_argument("--budget",type=int,default=200_000)
    p.add_argument("--lattice-cap",type=int,default=120_000)
    p.add_argument("--height-cap",type=int,default=10**20)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.prime_limit<61 or min(args.budget,args.lattice_cap,args.height_cap)<1:
        p.error("include prime 61 and use positive search bounds")
    controls()
    rows=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))["rows"]
    source=next(r for r in rows if (r["x"],r["y"])==(798,761))
    rows=json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))["rows"]
    complement=next(r for r in rows if (r["x"],r["y"])==(798,761))
    n=int(source["constant"])
    d=4*source["P"]*source["Q"]
    assert d*d==n and source["scale"]==1
    L=1<<((d.bit_length()-1)//3)
    C=(0,0,n)
    G,H=[tuple(map(Fraction,pt)) for pt in source["points"]]
    charts={"all":(1,G),"H":(2,G),"G_plus_H":(2,negative(add_points(C,G,H)))}
    basis,places=basis_samples(complement,args.gp.resolve(),args.prime_limit)
    ref=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))["joint_798_761"]
    assert [list(map(str,f)) for f in basis]==ref["cover_polynomials"]
    assert ref["surviving_pairs"]==[[4,2],[4,3]]
    tables=recipes(source,complement,places,charts,L)
    quartic=[0,L**6,0,0,-27*n]
    report=[]
    for name,(degree,base) in charts.items():
        result=search((quartic,),tables[name],args.height_cap,args.budget,lattice_cap=args.lattice_cap)
        lifts=[]
        fixed=check_lift(source,base)
        if fixed:
            lifts.append({"parameter_infinity":fixed})
        for u,v,w in result.get("quartic_points",()):
            assert v
            for sign in (1,-1):
                point=dual_map((Fraction(L*L*u,v),Fraction(sign*w,v*v)),n)
                if degree==2:
                    point=add_points(C,point,point)
                identity=check_lift(source,add_points(C,point,base))
                if identity:
                    lifts.append({"parameter":[u,v,sign*w],"identity":identity})
        report.append({"chart":name,"map_degree":3*degree**2,"base":list(map(str,base)),
                       "by_prime":[[p,len(s),p in s] for p,s in tables[name]],
                       "verified_counterexamples":lifts,**result})
        print(name,result.get("height"),result.get("counts"),len(lifts),flush=True)
    output={"parameters":[798,761],"chart_x_scale":str(L**2),"prime_limit":args.prime_limit,
            "lattice_cap":args.lattice_cap,"budget":args.budget,"height_cap":str(args.height_cap),
            "certificates":report}
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
