"""Enumerate both positive right representations of small integer residuals."""
import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, prod
from pathlib import Path

from sympy import integer_nthroot, nthroot_mod, primerange

from audit_single_cube_seeds import pair_status
from search_elliptic_quadruples import certify_candidate
from unified_square_cube_seeds import input_catalog, sixth_key, sixth_root
from verify_eisenstein_lifts import first_extra_obstruction, good_prime_test, lifting_classes
from verify_k3_exact import checked_factorization


def right_records(height, bound, degree):
    limit=height**6
    for q in range(1,bound+1):
        mod=q**6
        roots=[0] if q==1 else nthroot_mod(-1,degree,mod,all_roots=True)
        if not roots:
            continue
        for d in range(1,height*q):
            if gcd(d,q)!=1:
                continue
            leg=d**6
            cap=int(integer_nthroot(mod*limit-leg,degree)[0])
            for z in roots:
                start=(int(z)*d**(6//degree))%mod or mod
                for w in range(start,cap+1,mod):
                    yield (leg+w**degree)//mod, (d,w,q)


def at_left(k, rep, degree, left):
    d,w,q=rep
    assert d**6+w**degree==k*q**6 and gcd(d,q)==1
    f,*terms=left
    row=(f*q,*sorted([v*q for v in terms]+[d]),w)
    assert gcd(*row[:-1])==1 and sum(v**6 for v in row[1:-1])+w**degree==row[0]**6
    return row


def exact_root(n, degree):
    root,ok=integer_nthroot(n,degree)
    return int(root) if ok else None


def left_pool(height):
    left=defaultdict(list)
    for f in range(2,height+1):
        for a,b,c in combinations_with_replacement(range(1,f),3):
            k=f**6-a**6-b**6-c**6
            if k>0 and gcd(f,a,b,c)==1:
                left[k].append((f,a,b,c))
    return left


def brute_control():
    h,bound=5,8
    for degree in (2,3):
        expected=set()
        for q in range(1,bound+1):
            exact={z**degree:z for z in range(1,(h*q)**(6//degree)+1)}
            for d in range(1,h*q):
                if gcd(d,q)>1:
                    continue
                for k in range(1,h**6+1):
                    n=q**6*k-d**6
                    if n<=0:
                        continue
                    if n in exact:
                        expected.add((k,(d,exact[n],q)))
        assert expected==set(right_records(h,bound,degree))


def class_audit(catalog,left,h):
    classes=defaultdict(list)
    for i,rec in enumerate(catalog):
        factor=checked_factorization(rec["K"])
        base=prod(p**(e%6) for p,e in factor.items())
        classes[base].append(i)
    old,old_keys,_=input_catalog()
    audited=[]
    for base,indices in sorted(classes.items()):
        facts=checked_factorization(base)
        direct=next((i for i in indices if catalog[i]["sixth_pair"]),None)
        if direct is not None:
            status={"status":"verified_sixth_pair","record":direct}
        else:
            status=pair_status(base,facts)
            if status["status"]=="undecided":
                rows=[]
                for a,directions,z in lifting_classes(facts):
                    if first_extra_obstruction(facts,a,z) is None:
                        ell=next((p for p in primerange(23,200) if p not in facts and
                                  not good_prime_test(a,z,p)),None)
                        rows.append({"linear":a,"orientations":directions,"seed":z,"bad_prime":ell})
                status["further_eisenstein_tests"]=rows
                if rows and all(r["bad_prime"] for r in rows):
                    status["status"]="eisenstein_obstruction_after_extension"
        joins=[]
        for t in range(1,h+1):
            k=base*t**6
            if k>h**6:
                break
            joins.extend((r,k) for r in left.get(k,()))
        for coords,k,_,_ in old_keys.get(sixth_key(base),()):
            if sixth_root(Fraction(k,base)) is not None:
                joins.append((coords,k))
        joined=[]
        for coords,k in joins:
            rec=catalog[direct if direct is not None else indices[0]]
            scale=sixth_root(Fraction(k,rec["K"]))
            assert scale and coords[0]**6-sum(a**6 for a in coords[1:])==k
            row={"coordinates":list(map(str,coords)),"record_scale":str(scale)}
            if direct is not None:
                row["certificate"]=certify_candidate(coords,[Fraction(v)*scale for v in rec["sixth_pair"]])
            joined.append(row)
        audited.append({"sixth_free":base,"factors":facts,"records":indices,"two_sixths":status,
                        "same_sixth_class_left":joined})
    return len(old),audited


def audit(h,bound):
    left=left_pool(h)
    cube=defaultdict(list)
    for k,rep in right_records(h,bound,3):
        cube[k].append(rep)
    counts=Counter()
    squares=set()
    cubes=set()
    attached=[]
    catalog=[]
    hits=set()
    for k,records in cube.items():
        for coords in left.get(k,()):
            for rep in records:
                cubes.add(at_left(k,rep,3,coords))
    for k,rep in right_records(h,bound,2):
        counts["square_representations"]+=1
        for coords in left.get(k,()):
            squares.add(at_left(k,rep,2,coords))
        if k not in cube:
            continue
        d,w,q=rep
        for e,u,r in cube[k]:
            counts["all_representation_pairs"]+=1
            if d*r==e*q:
                counts["coincident_known_leg"]+=1
                continue
            cube_lift=exact_root(u,2)
            square_lift=exact_root(w,3)
            if cube_lift is not None and square_lift is not None:
                counts["both_already_sixths"]+=1
                continue
            if cube_lift is None and square_lift is None:
                counts["neither_direct_lift"]+=1
            else:
                counts["one_direct_lift"]+=1
            rec={"K":k,"square":[d,w,q],"cube":[e,u,r],
                 "sixth_pair":([str(Fraction(d,q)),str(Fraction(square_lift,q))]
                               if square_lift is not None else
                               [str(Fraction(e,r)),str(Fraction(cube_lift,r))]
                               if cube_lift is not None else None)}
            catalog.append(rec)
            for coords in left.get(k,()):
                attached.append({"left":coords,**rec})
    for pool,degree in ((squares,2),(cubes,3)):
        for f,a,b,c,d,w in pool:
            t=exact_root(w,6//degree)
            if t is not None:
                hits.add(certify_candidate((f,a,b,c),(d,t)))
    catalog.sort(key=lambda rec:(rec["K"],rec["square"],rec["cube"]))
    old_count,classes=class_audit(catalog,left,h)
    for row in classes:
        hits.update(tuple(j["certificate"]) for j in row["same_sixth_class_left"] if "certificate" in j)
    return {"height":h,"max_reduced_denominator":bound,"left_residuals":len(left),
            "left_rows":sum(map(len,left.values())),"cube_representations":sum(map(len,cube.values())),
            "counts":dict(counts),"nontrivial_mixed_right":catalog,"sixth_classes":classes,
            "historical_left_count":old_count,
            "square_seeds":sorted(squares),"cube_seeds":sorted(cubes),
            "attached_nontrivial_mixed":attached,"counterexamples":sorted(hits)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=48)
    parser.add_argument("--denominator",type=int,default=256)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.height,args.denominator)<1:
        parser.error("positive bounds required")
    brute_control()
    result=audit(args.height,args.denominator)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
