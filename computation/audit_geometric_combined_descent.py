"""Join paired 2-descent classes to alternating 3-isogeny constraints."""
import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path

from sympy import Poly, primerange, symbols

from audit_dual_class_sieve import dual_image, local_character, reduced_points, reduction_row, residue_character
from reverse_projective_blocks import certified_prime
from search_conic_pencil import add_points
from search_extra_cubic_classes import kernel
from search_product_isogeny_pullbacks import dual_map, negative, projective_product_images
from sieve_rank_three_two_covers import basis_samples, finite_labels
from sieve_shared_reciprocal_classes import DATA
from sieve_three_two_rank_one import add, mul, reduction
from sieve_paired_direct_classes import images_of_covers
from verify_eisenstein_lifts import split_factor
from verify_k3_cubic_rank import cubic_rows


def signature(vector,row):
    return sum(c*z for c,z in zip(vector,row,strict=True))%3


def signed_mul(n,pt,p):
    if n<0 and pt is not None:
        pt=(pt[0],-pt[1]%p)
    return mul(abs(n),pt,p)


def torsion_read(pt,d,p,character):
    if pt is None:
        return 0
    y=pt[1]
    v=(y+d)%p
    return character((v,0)) if v else -character(((y-d)%p,0))%3


def lift_difference(G,H,d):
    n=d*d
    shift=add_points((0,0,n),H,negative(G))
    X,Y=shift
    z=symbols("z")
    roots=Poly(z**3-9*X*z*z-108*n,z).ground_roots()
    assert len(roots)==1
    x=Fraction(next(iter(roots)))
    y=27*Y*x**3/(x**3+216*n)
    assert y*y==x**3-27*n and dual_map((x,y),n)==shift
    return x,y


def good_group(n,p):
    return [None]+reduced_points(p,n%p)


def short_anchor(row,support):
    P,Q=row["P"],row["Q"]
    D=P*Q
    d=4*D
    _,matrix,_,columns=cubic_rows(support)
    A=list(kernel(matrix,columns))
    assert len(A)==3
    G,H=[tuple(map(Fraction,pt)) for pt in row["points"]]
    cert=[]
    for p in (7,151):
        g,h=reduction(G,p),reduction(H,p)
        diff=add(h,None if g is None else (g[0],-g[1]%p),p)
        points=good_group(d*d,p)
        triple={mul(3,pt,p) for pt in points}
        targets=projective_product_images(P,Q,1,d,P**3*Q**2,p)
        images=[{add(add(g,mul(j,diff,p),p),t,p) for t in triple} for j in range(3)]
        cert.append({"prime":p,"group_size":len(points),"G":g,"H":h,"difference":diff,
                     "third_image":sorted(triple,key=str),"target":sorted(targets,key=str),
                     "difference_in_thirds":diff in triple,
                     "intersections":[sorted(rows&targets,key=str) for rows in images]})
    assert not cert[0]["difference_in_thirds"] and all(not a for a in cert[1]["intersections"])
    return {"parameters":[row["x"],row["y"]],"dual_matrix":matrix,"dual_kernel":A,"places":cert,"closed":True}


def check_case(row,comp,mask_row,support,gp,prime_limit,max_depth):
    P,Q=row["P"],row["Q"]
    D=P*Q
    d=4*D
    n=d*d
    ncomp=int(comp["constant"])
    G,H=[tuple(map(Fraction,pt)) for pt in row["points"]]
    diff_lift=lift_difference(G,H,d)
    rational,dual,mt,nt=cubic_rows(support)
    A=sorted(kernel(dual,nt))
    B=sorted(kernel(rational,mt))
    split={p:split_factor(p)[0] for p in sorted(support) if p%3==1}
    ps=tuple(p for p in primerange(5,prime_limit+1) if D%p)
    delta=A[:]
    readings=[]
    for p in ps:
        chi=residue_character(p)
        log=reduction_row(p,split,chi)
        local=local_character(reduction(diff_lift,p),D,p,chi)
        new=[c for c in delta if signature(c,log)==local]
        if new!=delta:
            readings.append([p,log,local,new])
        delta=new
        if len(delta)==1:
            break
    assert len(delta)==1 and any(delta[0])
    line={tuple(j*c%3 for c in delta[0]):j for j in range(3)}
    beta_g=tuple(e*(2 if P%p==0 else 1)%3 for p,e in sorted(support.items()))
    beta_t=tuple(e%3 for _,e in sorted(support.items()))
    span={tuple((i*g+j*t)%3 for g,t in zip(beta_g,beta_t)):i
          for i,j in product(range(3),repeat=2)}
    assert len(span)==9 and set(span)<=set(B)
    basis,samples=basis_samples(comp,gp,prime_limit)
    assert [list(map(str,r)) for r in basis]==mask_row["positive_basis"]
    marks={}
    basis_samples_at=dict(samples)
    requires_pairing=(row["x"],row["y"])==(532,243)
    field="source_pairs_in_pairing_radicals" if requires_pairing else "source_pairs"
    masks=sorted({j[0] for j in mask_row[field]})
    for p,s in samples:
        roots,_=finite_labels(ncomp,p)
        if roots and all(s):
            marks[p]=images_of_covers(comp,basis,s,p,roots)

    @cache
    def targets(p,mask):
        match={marks[p][mask]} if p in marks else None
        return projective_product_images(P,Q,comp["scale"],d,ncomp,p,match)

    @cache
    def group_and_logs(p,side):
        chi=residue_character(p)
        if side=="alpha":
            log=reduction_row(p,split,chi)
            rows=[(dual_image(pt,D,p),local_character(pt,D,p,chi)) for pt in good_group(-27*n,p)]
        else:
            log=[chi((q,0)) for q in sorted(support)]
            rows=[(pt,torsion_read(pt,d,p,chi)) for pt in good_group(n,p)]
        return log,rows

    def verify_targets(p,mask,target):
        allowed=marks[p][mask] if p in marks else None
        _,read=finite_labels(ncomp,p)
        k=comp["scale"]
        expected=set()
        for t,s in product(range(p),repeat=2):
            if (P*t**6+Q*s**6-1)%p:
                continue
            C=(-P*Q*s*s*pow(k,-2,p)%p,P*P*Q*t**3*pow(k,-3,p)%p)
            if allowed is None or read(C)==allowed:
                expected.add((-d*t*t*s*s%p,d*(P*t**6-Q*s**6)%p))
        if (allowed is None or allowed==0) and any((P+Q*s**6)%p==0 for s in range(p)):
            expected.add(None)
        assert target==expected

    def visit(mask,side,k,i,j,depth):
        candidates=A if side=="alpha" else B
        alive=set(candidates)
        events=[]
        for p in ps:
            if side=="beta" and p%3!=1:
                continue
            log,points=group_and_logs(p,side)
            g,h=reduction(G,p),reduction(H,p)
            base=add(signed_mul(i,g,p),signed_mul(j,h,p),p)
            target=targets(p,mask)
            keep={value for t,value in points if add(base,mul(3**k,t,p),p) in target}
            new={v for v in alive if signature(v,log) in keep}
            if new!=alive:
                verify_targets(p,mask,target)
                events.append({"p":p,"row":log,"allowed":sorted(keep),"remaining":len(new),
                               "target":sorted(target,key=str),
                               "cover_samples":basis_samples_at.get(p) if p in marks else None})
                alive=new
            if not alive:
                break
        same={"side":side,"offset":[i,j],"power_of_three":k,"events":events,"survivors":sorted(alive)}
        if depth>=max_depth:
            return {**same,"unresolved":sorted(alive),"children":[],"closed":not alive}
        outside=[]
        children=[]
        for vector in sorted(alive):
            if side=="alpha" and vector in line:
                v=line[vector]*3**k
                child=visit(mask,"beta",k+1,i-v,j+v,depth+1)
            elif side=="beta" and vector in span:
                child=visit(mask,"alpha",k,i+span[vector]*3**k,j,depth+1)
            else:
                outside.append(vector)
                continue
            children.append({"vector":vector,**child})
        return {**same,"unresolved":outside,"children":children,
                "closed":not outside and all(child["closed"] for child in children)}

    charts=[{"complementary_mask":mask,**visit(mask,"alpha",0,1,0,1)} for mask in masks]
    return {"parameters":[row["x"],row["y"]],"dual_matrix":dual,"rational_matrix":rational,
            "preimage_of_difference":list(map(str,diff_lift)),"delta":delta[0],"delta_readings":readings,
            "pairing_used":requires_pairing,"charts":charts,"closed":all(c["closed"] for c in charts)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--prime-limit",type=int,default=350)
    parser.add_argument("--depth",type=int,default=5)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    known=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))
    support={tuple(r["parameters"]):{int(p):e for p,e in r["support"]}
             for r in known["known_classes_and_frobenius"]}
    assert all(certified_prime(p) for f in support.values() for p in f)
    src=[json.loads((DATA/name).read_text(encoding="utf-8"))["rows"] for name in
         ("geometric_product_rank.json","geometric_complementary_quotient.json","paired_direct_classes.json")]
    pr,cr=({(r["x"],r["y"]):r for r in packet} for packet in src[:2])
    mr={tuple(r["parameters"]):r for r in src[2]}
    focus=((203,114),(532,243))
    anchor=short_anchor(pr[798,761],support[798,761])
    rows=[]
    for z in focus:
        row=check_case(pr[z],cr[z],mr[z],support[z],args.gp.resolve(),args.prime_limit,args.depth)
        print(z,[(r["complementary_mask"],r["closed"],len(r["survivors"])) for r in row["charts"]],flush=True)
        rows.append(row)
    old={(r["x"],r["y"]) for r in src[1] if r["all_height_closed"]}
    old.update((r["x"],r["y"]) for r in src[0] if r["global_closure"])
    negative_rows=json.loads((DATA/"negative_direct_geometric_quotient.json").read_text(encoding="utf-8"))["rows"]
    zero={tuple(r["parameters"]) for r in negative_rows if r["all_height_closed"]}
    pairing={tuple(r["parameters"]) for r in src[2] if r.get("source_pairs_in_pairing_radicals")==[]}
    mixed={tuple(r["parameters"]) for r in rows if r["closed"]}
    groups={"prior_rounds":sorted(old),"rank_zero":sorted(zero),"cassels_pairing":sorted(pairing),
            "short_dual":[[798,761]],"joint_two_three":sorted(mixed)}
    closed=old|zero|pairing|mixed|{(798,761)}
    remaining=set(cr)-closed
    output={"prime_limit":args.prime_limit,"max_depth":args.depth,"short_anchor":anchor,"rows":rows,
            "closure_groups":groups,"closed_count":len(closed),"remaining":sorted(remaining)}
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
