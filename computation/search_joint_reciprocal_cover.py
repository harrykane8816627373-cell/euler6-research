"""Search the singled-out two-cover using joint finite images of two quotients."""
import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd,isqrt
from pathlib import Path

from sympy import Poly,primerange,symbols

from audit_elliptic_residuals import pari
from audit_single_cube_seeds import cube_root
from search_conic_pencil import square_root
from search_elliptic_quadruples import certify_candidate
from sieve_shared_reciprocal_classes import combinations,coupled_images,reciprocal_labels
from search_ternary_cubic_lattices import refine
from search_transposed_sextic import rectangle_lines
from sieve_gaussian_ratio_lattices import determinant,gauss_reduce

DATA=Path(__file__).with_name("data")


def get_cover(n,gp,index):
    code=(f"setrand(1);default(factor_proven,1);E=ellinit([0,{n}]);B=ell2cover(ellrankinit(E));"
          f"C=B[{index}];print([Vec(C[1]),Vec(simplify(C[2][1]*y^2)),"
          "Vec(simplify(C[2][2]*y^3))]);quit(0);\n")
    rows=json.loads(pari(gp,code,stack=800_000_000,timeout=55))
    x=symbols("x")
    f,h,g=[Poly.from_list(coef,x) for coef in rows]
    assert [len(coef) for coef in rows]==[5,5,7]
    assert g*g==h**3+n*f**3
    return rows,int(f.discriminant())


def homogeneous(values,a,b):
    total=0
    power=1
    for c in values:
        total=total*a+c*power
        power*=b
    return total


def residues(cover,source,rec,mask,p):
    f,h,g=cover
    possible=coupled_images(source["P"],source["Q"],source["scale"],
                            rec["scale"],int(rec["constant"]),p)
    chosen=combinations(reciprocal_labels(rec,p))[mask]
    accepted=set()
    for z in range(p+1):
        a,b=(1,0) if z==p else (z,1)
        rr=homogeneous(f,a,b)%p
        if rr==0:
            # Retain branch points conservatively, including reductions of poles.
            accepted.add(z)
            continue
        if pow(rr,(p-1)//2,p)!=1:
            continue
        xx=homogeneous(h,a,b)*pow(rr,-1,p)%p
        yy2=homogeneous(g,a,b)**2*pow(rr,-3,p)%p
        if chosen in possible.get((xx,yy2),()):
            accepted.add(z)
    return accepted


def choose_places(tables,capacity):
    # Cost multiplies by the number of direction classes. Keep the greatest
    # determinant for each cost, then remove dominated states.
    states={1:(1,())}
    for p,allowed in tables:
        nxt=dict(states)
        for count,(det,used) in states.items():
            cost=count*len(allowed)
            if cost<=capacity and det*p>nxt.get(cost,(0,()))[0]:
                nxt[cost]=(det*p,(*used,p))
        top=0
        states={}
        for cost,(det,used) in sorted(nxt.items()):
            if det>top:
                states[cost]=(det,used)
                top=det
    cost,(det,used)=max(states.items(),key=lambda v:Fraction(v[1][0],v[0]))
    return det,cost,used


def lattice_pairs(chosen,h,modulus):
    for direction in product(*(sorted(allowed) for p,allowed in chosen)):
        basis=[(1,0),(0,1)]
        for (p,_),slope in zip(chosen,direction):
            if slope==p:
                basis=refine(basis,p,1,0,0)
            else:
                basis=refine(basis,p,0,1,slope)
        for sign in (-1,1):
            reduced=gauss_reduce(*[(sign*a,b) for a,b in basis])
            assert determinant(*reduced)==modulus
            assert all((b if slope==p else sign*a-slope*b)%p==0 for a,b in reduced
                       for (p,_),slope in zip(chosen,direction))
            for a,b,da,db,count in rectangle_lines(*reduced,h,h):
                if a*db==b*da:
                    divisor=gcd(a,b)
                    v,w=a//divisor,b//divisor
                    if all((w if slope==p else sign*v-slope*w)%p==0 for
                           (p,_),slope in zip(chosen,direction)):
                        yield sign*v,w
                    continue
                for j in range(count):
                    v,w=a+j*da,b+j*db
                    if gcd(v,w)==1:
                        yield sign*v,w


def search(cover,recipe,height,budget,*,lattice_cap=36_000):
    tables=[(p,set(values)) for p,values in recipe]
    if any(not opts for p,opts in tables):
        return {"local_obstruction":next(p for p,opts in tables if not opts)}
    tables.sort(key=lambda t:Fraction(len(t[1]),t[0]+1))
    modulus,classes,used=choose_places(tables,lattice_cap)
    chosen=[(p,opts) for p,opts in tables if p in used]
    h=min(height,max(1024,isqrt(budget*modulus//classes)))
    residual=[(p,opts) for p,opts in tables if p not in used]
    counts={"primitive_vectors":0,"exact_squares":0}
    points=[]
    def check(a,b):
        counts["primitive_vectors"]+=1
        for p,opts in residual:
            z=a*pow(b,-1,p)%p if b%p else p
            if z not in opts:
                return
        counts["exact_squares"]+=1
        value=homogeneous(cover[0],a,b)
        if value<=0:
            return
        root=isqrt(value)
        if root*root==value:
            points.append([a,b,root])
    for a,b in lattice_pairs(chosen,h,modulus):
        check(a,b)
    for a,b in ((0,1),(1,0)):
        if all((a*pow(b,-1,p)%p if b%p else p) in opts for p,opts in tables):
            check(a,b)
    return {"height":h,"modulus":str(modulus),"lattices":classes,"chosen_places":[[p,len(opts),p in opts] for p,opts in chosen],
            "counts":counts,"quartic_points":points}


def lift(source,cover,pt):
    a,b,y=pt
    if not y:
        return None
    X=Fraction(homogeneous(cover[1],a,b),y*y)
    Y=Fraction(homogeneous(cover[2],a,b),y**3)
    return lift_point(source,(X,Y))


def lift_point(source,pt):
    X,Y=pt
    P,Q,k=(source[x] for x in ("P","Q","scale"))
    t=cube_root(abs(Y)*k**3/Fraction(P*P*Q))
    s=square_root(-X*k*k/Fraction(P*Q))
    if not t or not s:
        return None
    x,y=source["x"],source["y"]
    assert P*t**6+Q*s**6==1
    return certify_candidate((Fraction(1),x*x*t,x*y*t,y*y*t),(x*s,y*s))


def controls():
    assert homogeneous([2,3,4],2,3)==62
    # A constant map to the positive control 244*(2/5)^6+9*(1/5)^6=1.
    P,Q=244,9
    X=Fraction(-P*Q,25)
    Y=Fraction(8*P*P*Q,125)
    point=(int(X*625),int(Y*15625))
    rows=([0,0,0,0,625],[0,0,0,0,point[0]],[0,0,0,0,0,0,point[1]])
    p=19
    # Test the exact quartic search with an explicit nontrivial denominator.
    found=search(rows,[(p,{pow(3,-1,p)})],15,100)
    assert [1,3,225] in found["quartic_points"]
    tables=[(5,{1,5}),(7,{2,3}),(11,{0,4,6}),(13,{3})]
    d,c,qs=choose_places(tables,15)
    want=[]
    for flags in product((0,1),repeat=len(tables)):
        count=det=1
        for active,(p,slopes) in zip(flags,tables):
            if active:
                count*=len(slopes)
                det*=p
        if count<=15:
            want.append(Fraction(det,count))
    assert Fraction(d,c)==max(want)
    found=set(lattice_pairs(tables[:2],37,35))
    brute={(a,b) for a,b in product(range(-37,38),range(1,38)) if a and gcd(a,b)==1 and
           all((a*pow(b,-1,p)%p if b%p else p) in values for p,values in tables[:2])}
    assert found==brute


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--prime-limit",type=int,default=1300)
    p.add_argument("--height-cap",type=int,default=10**20)
    p.add_argument("--budget",type=int,default=200000)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.height_cap,a.budget)<1 or a.prime_limit<43:
        p.error("bounds must be positive and include prime 43")
    controls()
    saved=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))["joint_798_761"]
    assert saved["surviving_pairs"]==[[4,2],[4,3]]
    comp=json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))
    source=next(r for r in comp["rows"] if (r["x"],r["y"])==(798,761))
    rec_data=json.loads((DATA/"geometric_reciprocal_quotients.json").read_text(encoding="utf-8"))
    rec=next(r for r in rec_data["rows"] if r["parameters"]==[798,761])
    n=int(source["constant"])
    cover,disc=get_cover(n,a.gp.resolve(),3)
    assert list(map(str,cover[0]))==saved["cover_polynomials"][2]
    rows=[]
    for mask in (2,3):
        allowed=[(p,sorted(residues(cover,source,rec,mask,p)))
                 for p in primerange(5,a.prime_limit+1) if 6*n*disc%p]
        result=search(cover,allowed,a.height_cap,a.budget)
        proofs=[]
        for point in result.get("quartic_points",[]):
            candidate=lift(source,cover,point)
            if candidate:
                proofs.append(candidate)
        rows.append({"reciprocal_mask":mask,"tests":[[p,len(r)] for p,r in allowed],
                     "counterexamples":proofs,**result})
        print(mask,result,flush=True)
    dest={"prime_limit":a.prime_limit,"budget":a.budget,"height_cap":a.height_cap,
          "cover":[list(map(str,row)) for row in cover],"certificates":rows}
    a.out.write_text(json.dumps(dest,indent=2)+"\n",encoding="utf-8",newline="\n")
