"""Link reciprocal 2-descent classes and test simultaneous Frobenius restrictions."""
import argparse
import json
from fractions import Fraction
from functools import reduce
from itertools import product
from operator import xor
from pathlib import Path

from sympy import expand,primerange,symbols

from audit_linked_sixth_product import factors
from reverse_projective_blocks import certified_prime
from sieve_rank_three_two_covers import basis_samples, finite_labels
from sieve_three_two_rank_one import reduction
from verify_geometric_reciprocal_quotients import finite_image

DATA=Path(__file__).with_name("data")


def combinations(labels):
    return [reduce(xor,(label for i,label in enumerate(labels) if mask>>i&1),0)
            for mask in range(1<<len(labels))]


def reciprocal_labels(row,p):
    n=int(row["constant"])
    _,label=finite_labels(n,p)
    return [label(reduction(tuple(map(Fraction,pt)),p)) for pt in row["points"]]


def affine_and_infinity(P,Q,p):
    cubes={}
    for t in range(p):
        cubes.setdefault(pow(t,6,p),set()).add((t*t%p,pow(t,3,p)))
    inverse=pow(P,-1,p)
    for s in range(p):
        for t2,t3 in cubes.get((1-Q*pow(s,6,p))*inverse%p,()):
            yield t2,t3,s,1
    if -P*pow(Q,-1,p)%p in cubes:
        # The image at F=0 used below is independent of the unit coordinate.
        yield 1,1,1,0


def coupled_images(P,Q,k_comp,k_rec,n_rec,p):
    _,label=finite_labels(n_rec,p)
    points={}
    a=-P*Q*pow(k_comp,-2,p)
    b=P*P*Q*pow(k_comp,-3,p)
    c=Q*Q*pow(k_rec,-2,p)
    d=Q*Q*pow(k_rec,-3,p)
    for t2,t3,s,f in affine_and_infinity(P,Q,p):
        if f:
            common=(a*s*s%p,(b*t3)**2%p)
            other=(c*s**4*pow(t2,-1,p)%p,d*(P*t3*t3+1)*pow(t3,-1,p)%p) if t2 else None
        else:
            common,other=None,None
        points.setdefault(common,set()).add(label(other))
    return points


def raw_kummer_readout(x,p,roots,coefficient):
    # Roots of the elliptic cubic are coefficient*theta. At a 2-torsion
    # point the zero component is replaced by the derivative.
    if x is None:
        return 0
    return sum(1<<i for i,theta in enumerate(roots)
               if pow((x-coefficient*theta)%p or 3*(coefficient*theta)**2%p,(p-1)//2,p)==p-1)


def verify_reciprocal_identity_mod(P,Q,p):
    roots=[t for t in range(p) if (t**3-4*P*Q)%p==0]
    if not roots:
        return
    for t2,_,s,f in affine_and_infinity(P,Q,p):
        if not f:
            xT,xS,xF=None,None,0
        else:
            s2=s*s%p
            xT=P*P*t2*t2*pow(s2,-1,p)%p if s2 else None
            xS=Q*Q*s2*s2*pow(t2,-1,p)%p if t2 else None
            xF=pow(t2*s2,-1,p) if t2 and s2 else None
        tags=[raw_kummer_readout(x,p,roots,c) for x,c in ((xT,-P),(xS,-Q),(xF,1))]
        assert tags[0]==tags[1]==tags[2],(P,Q,p,t2,s,tags)


def frobenius_sieve(source,parameters,prime_limit):
    P,Q=(source[k] for k in ("P","Q"))
    x,y=source["x"],source["y"]
    D=P*Q
    assert P%8==Q%8==P%9==Q%9==1 and x*y%6==0
    support=factors(D)
    assert all(certified_prime(p) and e in (1,2) for p,e in support.items())
    n,k=int(parameters["constant"]),parameters["scale"]
    assert n*k**6==4*P*Q**4
    for (a,b),point in zip(((x,y),(y,x)),parameters["points"],strict=True):
        X,Y=map(Fraction,point)
        assert X==Fraction(Q**2*a**4,k**2*b**4) and Y*Y==X**3+n
    span=set(range(4))
    distinguished=set()
    events=[]
    sample_places=[]
    for p in primerange(5,prime_limit+1):
        if 6*D%p==0:
            continue
        roots,label=finite_labels(n,p)
        if not roots:
            continue
        verify_reciprocal_identity_mod(P,Q,p)
        labels=reciprocal_labels(parameters,p)
        left=combinations(labels)
        supported={label(pt) for pt in finite_image(P,Q,parameters["scale"],p)}
        new_span={i for i in span if left[i] in supported}
        new_distinguished=distinguished|{i for i in (1,2,3) if left[i]}
        if new_distinguished!=distinguished or new_span!=span:
            events.append({"p":p,"roots":roots,"known_labels":labels,
                           "target_labels":sorted(supported),"span_survivors":sorted(new_span),
                           "distinguished_nonzero_classes":sorted(new_distinguished)})
        span,distinguished=new_span,new_distinguished
        sample_places.append(p)
    assert distinguished=={1,2,3}
    return {"parameters":[x,y],"radicand":str(4*D),"tested_good_primes":len(sample_places),
            "support":[[str(p),e] for p,e in sorted(support.items())],
            "known_unramified_classes":[[str(Q*Q*x**4),str(Q*y**4)],[str(Q*Q*y**4),str(Q*x**4)]],
            "events":events,"span_survivors":sorted(span),"class_rank_lower":2,
            "necessary_class_rank_if_solution":3 if not span else 2}


def joint_sieve(standard,reciprocal,polys,samples):
    P,Q=standard["P"],standard["Q"]
    ncomp,nrec=int(standard["constant"]),int(reciprocal["constant"])
    live=set(product(range(8),range(4)))
    trace=[]
    for p,local in samples:
        roots,comp_label=finite_labels(ncomp,p)
        rec_roots,_=finite_labels(nrec,p)
        if not (roots or rec_roots) or roots and not all(local):
            continue
        if roots:
            for polynomial,(u,v,_) in zip(polys,local):
                value=0
                for c in polynomial:
                    value=(value*u+c)%p
                assert v%p and value==v*v%p
        comp=combinations([comp_label(s[2]) for s in local]) if roots else [0]*8
        rec=combinations(reciprocal_labels(reciprocal,p))
        images=coupled_images(P,Q,standard["scale"],reciprocal["scale"],nrec,p)
        tags=set()
        for key,labels in images.items():
            if key is None:
                mark=0
            else:
                x,y_squared=key
                assert (x**3+ncomp-y_squared)%p==0
                mark=raw_kummer_readout(x,p,roots,1)
            tags.update((mark,code) for code in labels)
        new={z for z in live if (comp[z[0]],rec[z[1]]) in tags}
        if new!=live:
            trace.append({"p":p,"complementary_cover_samples":local,"coupled_labels":sorted(tags),
                          "standard_class_labels":comp,"reciprocal_class_labels":rec,
                          "remaining":sorted(new)})
        live=new
        if not live:
            break
    return {"cover_polynomials":[list(map(str,poly)) for poly in polys],
            "trace":trace,"surviving_pairs":sorted(live)}


def controls():
    a,b,c,u,v,w,t=symbols("a b c u v w t")
    identity=expand((a*u*u+t*v*w)*(b*v*v+t*u*w)+c*t*(w*w-t*u*v/(2*c))**2)
    assert expand(4*c*identity-4*c*t*w*(a*u**3+b*v**3+c*w**3)
                  -(t**3+4*a*b*c)*u*u*v*v)==0
    # Positive and denominator controls from 244*2^6+9*1^6=5^6.
    for p in primerange(5,85):
        if 6*244*9%p:
            verify_reciprocal_identity_mod(244,9,p)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--limit",type=int,default=2000)
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.limit<300:
        p.error("limit must allow the class witnesses through 271")
    controls()
    data=json.loads((DATA/"geometric_reciprocal_quotients.json").read_text(encoding="utf-8"))
    source=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))
    by_pair={(r["x"],r["y"]):r for r in source["rows"]}
    rows=[frobenius_sieve(by_pair[tuple(r["parameters"])],r,a.limit) for r in data["rows"]]
    r=next(r for r in data["rows"] if r["parameters"]==[798,761])
    comp=json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))
    anchor=next(r for r in comp["rows"] if (r["x"],r["y"])==(798,761))
    polys,samples=basis_samples(anchor,a.gp.resolve(),a.limit)
    assert anchor["rank"]["interval"]==[3,3] and len(polys)==3
    joint=joint_sieve(anchor,r,polys,samples)
    report={"limit":a.limit,"known_classes_and_frobenius":rows,"joint_798_761":joint}
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print([r["parameters"] for r in rows if r["necessary_class_rank_if_solution"]==3],
          joint["surviving_pairs"],flush=True)
