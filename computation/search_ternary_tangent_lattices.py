"""Enumerate simultaneous support lattices and projective tangent lattices on a cubic."""
import argparse
import hashlib
import json
from collections import Counter
from itertools import product
from math import gcd,prod
from pathlib import Path

from sympy import Matrix, integer_nthroot, isprime

from audit_linked_sixth_product import factors
from search_ternary_cubic_lattices import exact_lll,lattice_box,refine,support_conditions
from search_rank_three_isogeny_cubics import class_specs,to_point
from reverse_projective_blocks import certified_prime

DATA=Path(__file__).with_name("data")


def value(coefficients,point):
    return sum(a*x**3 for a,x in zip(coefficients,point))


def directions(coefficients,p,depth):
    # Last nonzero coordinate is the projective pivot, including at infinity.
    for pivot in range(3):
        varying=[j for j in range(3) if j!=pivot]
        for digits in product(*(range(p) if j<pivot else (0,) for j in varying)):
            point=[1,1,1]
            for j,a in zip(varying,digits):
                point[j]=a
            if value(coefficients,point)%p:
                continue
            mod=p
            lifts=[point]
            for _ in range(1,depth):
                more=[]
                for current in lifts:
                    first,second=varying
                    if (3*coefficients[second]*current[second]**2)%p==0:
                        first,second=second,first
                    inverse=pow(3*coefficients[second]*current[second]**2,-1,p)
                    residual=value(coefficients,current)//mod
                    derivative=3*coefficients[first]*current[first]**2
                    for digit in range(p):
                        new=current.copy()
                        new[first]+=digit*mod
                        new[second]+=(-inverse*(residual+digit*derivative)%p)*mod
                        assert value(coefficients,new)%(mod*p)==0
                        more.append(new)
                lifts=more
                mod*=p
            for point in lifts:
                yield pivot,tuple(point)


def tangent_basis(coefficients,point,pivot,modulus):
    free=[j for j in range(3) if j!=pivot]
    gradient=[3*c*x*x for c,x in zip(coefficients,point)]
    first,second=free
    if gcd(gradient[second],modulus)!=1:
        first,second=second,first
    inv=pow(gradient[second],-1,modulus)
    correction=-value(coefficients,point)//modulus*inv%modulus
    slope=-gradient[first]*inv%modulus
    anchor=list(point)
    anchor[second]+=correction*modulus
    along=[0,0,0]
    along[first]=modulus
    along[second]=slope*modulus
    transversal=[0,0,0]
    transversal[second]=modulus**2
    assert value(coefficients,anchor)%modulus**2==0
    return [anchor,along,transversal]


def bases(conditions,coefficients,p,depth):
    modulus=p**depth
    expected=modulus**3*prod(m for m,_,_,_ in conditions)
    for pivot,direction in directions(coefficients,p,depth):
        initial=tangent_basis(coefficients,direction,pivot,modulus)
        for selected in product(*(row[3] for row in conditions)):
            basis=initial
            for (m,i,j,_),root in zip(conditions,selected):
                basis=refine(basis,m,i,j,root)
            try:
                matrix=Matrix(basis).lll()
            except AssertionError:
                matrix=Matrix(exact_lll(basis))
            assert abs(matrix.det())==expected
            out=[tuple(map(int,v)) for v in matrix.tolist()]
            gradient=[3*a*x*x for a,x in zip(coefficients,direction)]
            for v in out:
                differences=[x-v[pivot]*y for x,y in zip(v,direction)]
                assert all(r%modulus==0 for r in differences)
                assert (v[pivot]*value(coefficients,direction)+sum(
                    g*r for g,r in zip(gradient,differences)))%modulus**2==0
                assert all((v[i]-root*v[j])%m==0 for (m,i,j,_),root in zip(conditions,selected))
            yield out


def scan(coefficients,p,depth,budget,cap,class_limit=100_000):
    if any(gcd(coefficients[i],coefficients[j])!=1 for i,j in ((0,1),(0,2),(1,2))):
        raise ValueError("the coefficients must be pairwise coprime")
    assert isprime(p) and p>=5 and 3*prod(coefficients)%p
    conditions=support_conditions(coefficients,class_limit)
    for m,_,_,roots in conditions:
        if not roots:
            return {"coefficients":coefficients,"local_obstruction_modulus":m,"points":[]}
    support=prod(m for m,_,_,_ in conditions)
    count_directions=sum(1 for _ in directions(coefficients,p,depth))
    size=count_directions*prod(len(r) for _,_,_,r in conditions)
    determinant=(p**depth)**3*support
    height=min(cap,int(integer_nthroot(budget*determinant//size,3)[0]))
    counts=Counter()
    points=set()
    all_bases=hashlib.sha256()
    for basis in bases(conditions,coefficients,p,depth):
        counts['lattices']+=1
        all_bases.update((json.dumps(basis,separators=(",",":"))+"\n").encode("ascii"))
        for xyz in lattice_box(basis,height,coefficients,counts):
            counts["primitive_vectors_tested"]+=1
            if value(coefficients,xyz)==0:
                points.add(xyz)
    assert counts['lattices']==size
    return {"coefficients":coefficients,"height":height,"good_prime":p,"depth":depth,
            "directions":count_directions,"conditions":conditions,"determinant":str(determinant),
            "all_coefficient_support":support==abs(prod(coefficients)),
            "counts":dict(counts),"basis_sha256":all_bases.hexdigest(),"points":sorted(points)}


def controls():
    coeffs=(2,5,-7)
    want={(a,b,c) for a,b,c in product(range(-12,13),repeat=3)
          if a and b and c>0 and gcd(a,b,c)==1 and value(coeffs,(a,b,c))==0}
    assert (1,1,1) in want
    found=scan(coeffs,13,1,10000,12)
    assert set(found["points"])==want
    coeffs=(1,2,-3)
    p,depth=5,2
    mod=p**depth
    exact_points={xyz for xyz in product(range(mod),repeat=3)
                  if any(v%p for v in xyz) and value(coeffs,xyz)%mod**2==0}
    # Enumerate the reduced direction charts independently over the local ring.
    from sympy import Matrix
    local=[(point,pivot,Matrix(tangent_basis(coeffs,point,pivot,mod)).T.inv())
           for pivot,point in directions(coeffs,p,depth)]
    for xyz in product(range(12),repeat=3):
        if not any(v%p for v in xyz):
            continue
        members=sum(all(z.denominator==1 for z in (basis*Matrix(xyz)))
                    for _,_,basis in local)
        assert members==(xyz in exact_points)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prime",type=int,default=7)
    p.add_argument("--depth",type=int,default=2)
    p.add_argument("--budget",type=int,default=80000)
    p.add_argument("--height-cap",type=int,default=10**24)
    p.add_argument("--max-support-lattices",type=int,default=100_000)
    p.add_argument("--other-covers",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.depth,a.budget,a.height_cap,a.max_support_lattices)<1:
        p.error("depth and bounds must be positive")
    controls()
    source=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))
    if a.other_covers:
        targets=[r for r in source["rows"] if not r["global_closure"]
                 and r["dimensions"][0]==3 and (r["x"],r["y"])!=(798,761)]
    else:
        targets=[r for r in source["rows"] if (r["x"],r["y"])==(798,761)]
    reports=[]
    for target in targets:
        _,_,specs=class_specs(target["P"],target["Q"])
        chart_keys=sorted({tuple(sorted(s["coefficients"])) for s in specs},key=lambda c:(max(c),c))
        for x,y,z in chart_keys:
            facts=[factors(v) for v in (x,y,z)]
            assert all(e in (1,2) and p!=3 and certified_prime(p) for row in facts for p,e in row.items())
            result=scan((x,y,-z),a.prime,a.depth,a.budget,a.height_cap,a.max_support_lattices)
            result["parameters"]=[target["x"],target["y"]]
            if result["points"]:
                spec=next(s for s in specs if tuple(sorted(s["coefficients"]))==(x,y,z))
                result["mordell_points"]=[to_point(target,spec,pt) for pt in result["points"]]
            reports.append(result)
            print(result["parameters"],result.get("height"),result.get("counts"),result["points"],flush=True)
    a.out.write_text(json.dumps({"budget":a.budget,"height_cap":a.height_cap,"max_support_lattices":a.max_support_lattices,"charts":reports},
                                indent=2)+"\n",encoding="utf-8",newline="\n")
