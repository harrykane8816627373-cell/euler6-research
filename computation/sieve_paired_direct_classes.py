"""Sieve the two direct quotients in each fixed leading-weight pair."""
import argparse
import json
import re
from itertools import product
from pathlib import Path
import subprocess

from sympy import Poly, expand, symbols, sympify

from audit_negative_direct_quotient import quotient_constant
from sieve_rank_three_two_covers import basis_samples
from sieve_shared_reciprocal_classes import DATA, affine_and_infinity, combinations


def label(x,p,roots):
    if x is None:
        return 0
    return sum(1<<i for i,r in enumerate(roots)
               if pow((x-r)%p or 3*r*r%p,(p-1)//2,p)==p-1)


def matched_images(P,Q,kc,kn,p,roots_c,roots_n):
    a=-P*Q*pow(kc,-2,p)
    b=P*pow(kn,-2,p)
    tags=set()
    for _,_,s,f in affine_and_infinity(P,Q,p):
        C=a*s*s%p if f else None
        N=b*f*f*pow(s,-2,p)%p if s else None
        u,v=label(C,p,roots_c),label(N,p,roots_n)
        assert u==v,(p,s,f,u,v)
        tags.add(u)
    return tags


def images_of_covers(model,polynomials,samples,p,roots):
    n=int(model["constant"])
    if not all(samples):
        return None
    tested=[]
    for coefficients,(u,v,point) in zip(polynomials,samples,strict=True):
        value=0
        for c in coefficients:
            value=(value*u+c)%p
        x,y=point
        assert v%p and value==v*v%p and y*y%p==(x**3+n)%p
        tested.append(label(x,p,roots))
    return combinations(tested)


def compare(pos,neg,pc,pn,sc,sn):
    P,Q=pos["P"],pos["Q"]
    masks=set(product(range(1<<len(pc)),range(1<<len(pn))))
    common=set(masks)
    trace=[]
    used=0
    by_p=dict(sn)
    for p,left in sc:
        roots=[r for r in range(p) if (r**3-Q)%p==0]
        if not roots or p not in by_p:
            continue
        rc=[-P*r*r*pow(pos["scale"],-2,p)%p for r in roots]
        rn=[P*r*pow(neg["scale"],-2,p)%p for r in roots]
        C=images_of_covers(pos,pc,left,p,rc)
        N=images_of_covers(neg,pn,by_p[p],p,rn)
        if C is None or N is None:
            continue
        used+=1
        same={z for z in common if C[z[0]]==N[z[1]]}
        target=matched_images(P,Q,pos["scale"],neg["scale"],p,rc,rn)
        remaining={z for z in masks if C[z[0]]==N[z[1]] and C[z[0]] in target}
        if same!=common or remaining!=masks:
            trace.append({"p":p,"cubic_roots":roots,"positive_samples":left,
                          "negative_samples":by_p[p],"tags_positive":C,"tags_negative":N,
                          "source_tags":sorted(target),
                          "remaining_common_pairs":sorted(same),"remaining_source_pairs":sorted(remaining)})
        masks,common=remaining,same
    return {"positive_basis":[list(map(str,poly)) for poly in pc],
            "negative_basis":[list(map(str,poly)) for poly in pn],
            "places_read":used,"trace":trace,"common_pairs":sorted(common),"source_pairs":sorted(masks)}


def pairing_radical(model,polys,gp):
    """Read the Cassels pairing only after matching its ordered quartic basis."""
    n=int(model["constant"])
    gp_code=(f"default(factor_proven,1);setrand(1);E=ellinit([0,{n}]);R=ellrankinit(E);"
             'setdebug("ellrank",2);r=ellrank(R);print([r[1],r[2],r[3]]);quit(0);\n')
    try:
        result=subprocess.run([gp,"-f","-q","-s","900000000"],input=gp_code,text=True,
                              capture_output=True,check=True,timeout=45)
    except (subprocess.TimeoutExpired,subprocess.CalledProcessError) as e:
        return {"status":type(e).__name__}
    if not result.stdout.lstrip().startswith("["):
        return {"status":"rank_output_unavailable"}
    rlo,rhi,sha=json.loads(result.stdout)
    extracted=re.search(r"Cassels Pairing:\s*\[([^\[\]]+)\]",result.stderr)
    if not extracted:
        return {"status":"pairing_unavailable","rank_interval":[rlo,rhi]}
    M=[[int(v.strip()) for v in row.split(",")] for row in extracted[1].split(";")]
    dim=len(polys)
    if len(M)!=dim or any(len(row)!=dim for row in M):
        return {"status":"pairing_dimension_mismatch"}
    printed=re.findall(r"reduced quartic: Y\^2 = ([0-9 x+^*-]+)",result.stderr[:extracted.start()])
    x=symbols("x")
    quartics=[list(map(int,Poly(sympify(q.replace("^","**")),x).all_coeffs())) for q in printed]
    if len(set(map(tuple,polys)))!=dim or any(poly not in quartics for poly in polys):
        return {"status":"quartic_order_mismatch","rank_interval":[rlo,rhi]}
    # The rank path can try additional representatives of the same class.
    # The ordered first appearances of the cover basis must still agree.
    indices=[quartics.index(poly) for poly in polys]
    if indices!=sorted(indices) or indices[0]!=0:
        return {"status":"quartic_order_mismatch","rank_interval":[rlo,rhi]}
    assert all(M[i][j] in (0,1) and M[i][j]==M[j][i] for i,j in product(range(dim),repeat=2))
    assert all(M[i][i]==0 for i in range(dim))
    kernel=[mask for mask in range(1<<dim)
            if all(sum((mask>>i&1)*r[i] for i in range(dim))%2==0 for r in M)]
    assert len(kernel)==1<<(dim-sha)
    return {"matrix":M,"radical_masks":kernel,"rank_interval":[rlo,rhi],
            "matched_quartic_indices":indices}


def controls():
    a,b,c,t,r=symbols("a b c t r")
    assert expand(-a*c*(1/r**2+1/t)+a*b*(r*r+t)*t*t/r**2
                  +a*(c-b*t**3)*(r*r+t)/(t*r**2))==0
    for p in (5,7,11,13,17,19,23,29,31):
        if 6*244*9%p:
            roots=[r for r in range(p) if (r**3-9)%p==0]
            matched_images(244,9,1,1,p,[-244*r*r%p for r in roots],[244*r%p for r in roots])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--prime-limit",type=int,default=1300)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--pair",type=int,nargs=2)
    parser.add_argument("--all-open",action="store_true")
    args=parser.parse_args()
    controls()
    supports=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))["known_classes_and_frobenius"]
    rows=json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))["rows"]
    by_pair={(r["x"],r["y"]):r for r in rows}
    trials=[args.pair] if args.pair else [[532,243],[798,761]]
    if args.all_open and not args.pair:
        negative=json.loads((DATA/"negative_direct_geometric_quotient.json").read_text(encoding="utf-8"))
        trials=[r["parameters"] for r in negative["rows"] if not r["all_height_closed"]]
    result=[]
    for pair in trials:
        base=next(r for r in supports if r["parameters"]==pair)
        pos=by_pair[tuple(pair)]
        n,k=quotient_constant(pos,dict((int(p),e) for p,e in base["support"]))
        neg={**pos,"constant":str(n),"scale":k}
        try:
            pc,sc=basis_samples(pos,args.gp.resolve(),args.prime_limit)
            pn,sn=basis_samples(neg,args.gp.resolve(),args.prime_limit)
            report=compare(pos,neg,pc,pn,sc,sn)
            # A pairing constraint is used only when the exact basis is matched.
            rp=pairing_radical(pos,pc,args.gp.resolve())
            rn=pairing_radical(neg,pn,args.gp.resolve())
            report["positive_pairing"]=rp
            report["negative_pairing"]=rn
            kp=set(rp.get("radical_masks",range(1<<len(pc))))
            kn=set(rn.get("radical_masks",range(1<<len(pn))))
            report["source_pairs_in_pairing_radicals"]=[z for z in report["source_pairs"]
                                                          if z[0] in kp and z[1] in kn]
        except (ArithmeticError,subprocess.TimeoutExpired) as e:
            report={"status":type(e).__name__}
        result.append({"parameters":pair,**report})
        print(pair,report.get("source_pairs"),report.get("source_pairs_in_pairing_radicals"),
              report.get("negative_pairing",{}).get("radical_masks"),report.get("status"),flush=True)
    output={"prime_limit":args.prime_limit,"rows":result}
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
