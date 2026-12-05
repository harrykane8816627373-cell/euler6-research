"""Close the remaining rational-third-leg targets by the second norm ring."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from math import prod
from pathlib import Path

from certify_target_norm_cover import curve_certificate, eisenstein_certificate
from verify_eisenstein_lifts import (evaluate, first_extra_obstruction, inert_linear_test,
                                    multiply, quadratic_factor_test, reduce_pair, residue_tables,
                                    split_factor, split_linear_test)


def check_unit(row,L,Q,factors):
    for m in (16,27):
        if not row["passed"][m]:
            return {"modulus":m,"kind":"two_components_and_sum"}
    z=multiply(tuple(map(int,row["base"])),row["unit"])
    if L%7 not in residue_tables(7).get(reduce_pair(z,7),()):
        return {"modulus":7,"kind":"two_components_and_sum"}
    for p in sorted(factors):
        if p<=3:
            continue
        if L%p==0:
            test=inert_linear_test if p%3==2 else split_linear_test
            if not test(z,p):
                return {"prime":str(p),"kind":"quadratic_support"}
        else:
            assert Q%p==0
            _,root=split_factor(p)
            if evaluate(z,root,p):
                root=(-1-root)%p
            assert evaluate(z,root,p)==0
            if not quadratic_factor_test(z,L,p,root):
                return {"prime":str(p),"kind":"quartic_support"}
    p=first_extra_obstruction(factors,L,z)
    return {"prime":str(p),"kind":"extra_prime"} if p is not None else None


def certify_window(classes,anchors,gp,check_target):
    raw_classes,raw_anchors=classes.read_bytes(),anchors.read_bytes()
    doc=json.loads(raw_classes)
    charts=json.loads(raw_anchors)
    assert doc["counts"]["factored"]==doc["counts"]["product_passed"]
    assert not doc["counts"].get("uncertified") and not charts["counts"].get("hits")
    live={(tuple(x["tag"]),a["L"],a["Q"]) for x in doc["factored_targets"]
          for a in x["allocations"] if a["obstruction"] is None}
    audited=[(tuple(x["tag"]),x["L"],x["Q"]) for x in charts["rows"]]
    assert len(audited)==len(live) and set(audited)==live
    source={tuple(t["tag"]):t for t in doc["factored_targets"]}
    results=[]
    for row in charts["rows"]:
        active=[o["anchor"] for o in row.get("anchors",[]) if o["obstruction"] is None]
        if not active:
            continue
        case=source[tuple(row["tag"])]
        L,Q=map(int,(row["L"],row["Q"]))
        factors={int(p):e%6 for p,e in case["factors"].items() if e%6}
        assert L*Q==prod(p**e for p,e in factors.items())
        cert=eisenstein_certificate(L,Q,factors)
        units=[{**unit,"obstruction":check_unit(unit,L,Q,factors)} for unit in cert["rows"]]
        if gp and tuple(row["tag"])==tuple(check_target):
            quartic=curve_certificate(gp,Q)
        else:
            quartic=None
        results.append({"tag":row["tag"],"N":case["N"],"factors":case["factors"],
                        "L":row["L"],"Q":row["Q"],"gaussian_anchors":active,
                        "eisenstein_units":units,"elliptic_quotient":quartic,
                        "closed":all(u["obstruction"] is not None for u in units)
                                 or bool(quartic and quartic["closed"])})
    return {"denominator_window":doc["denominator_window"],"forbidden_primes":doc["forbidden_denominator_primes"],
            "enumeration":doc["enumeration"],"by_denominator":doc["by_denominator"],
            "class_counts":doc["counts"],"gaussian_counts":charts["counts"],
            "class_report_sha256":sha256(raw_classes).hexdigest(),"gaussian_report_sha256":sha256(raw_anchors).hexdigest(),
            "final_allocations":results}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--window",type=Path,nargs=2,action="append",required=True,metavar=("CLASSES","ANCHORS"))
    parser.add_argument("--gp",help="optional rank-zero check for the first prime quartic twist")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    check=(2173,1806,1974,11718,13)
    windows=[certify_window(a,b,args.gp,check) for a,b in args.window]
    previous=1
    counts=Counter()
    for w in windows:
        first,last=w["denominator_window"]
        assert first>previous
        previous=last
        counts.update(w["enumeration"])
        counts["fully_factored"]+=w["class_counts"]["factored"]
        counts["after_both_real_classes"]+=w["class_counts"]["surviving_targets"]
        counts["last_gaussian_targets"]+=len({tuple(r["tag"]) for r in w["final_allocations"]})
        counts["unresolved"]+=len({tuple(r["tag"]) for r in w["final_allocations"] if not r["closed"]})
    report={"counts":dict(sorted(counts.items())),"windows":windows}
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(report["counts"],flush=True)


if __name__=="__main__":
    main()
