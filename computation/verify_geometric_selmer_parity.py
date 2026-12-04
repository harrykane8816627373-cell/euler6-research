"""Compute the cubic-twist root numbers and bound the 3-primary Selmer coranks."""
import argparse
import json
from math import isqrt,prod
from pathlib import Path

from audit_elliptic_residuals import pari
from audit_linked_sixth_product import factors
from reverse_projective_blocks import certified_prime
from verify_k3_cubic_rank import cubic_image_dimensions

DATA=Path(__file__).with_name("data")


def local_signs(D,support):
    """For y^2=x^3+16D^2 with D odd, cube-free and prime to 3."""
    assert D%2 and D%3 and all(p>=5 and e in (1,2) for p,e in support.items())
    assert D==prod(p**e for p,e in support.items())
    # Varilly-Alvarado, Proposition 4.4 and Lemmas 4.1-4.2.
    # The 2-adic valuation is 4 with unit D^2=1 mod 4.
    signs={"infinity":-1,"2":1,"3":-1 if 16*D*D%9==7 else 1}
    signs.update({str(p):1 if p%3==1 else -1 for p in support})
    return signs


def investigate(row):
    constant=int(row["constant"])
    d=isqrt(constant)
    assert d*d==constant and d%4==0
    D=d//4
    support=factors(D)
    assert all(certified_prime(p) for p in support)
    dimensions=cubic_image_dimensions(support)
    assert list(dimensions)==row["dimensions"]
    assert row["independence"]
    signs=local_signs(D,support)
    number=prod(signs.values())
    upper=sum(dimensions)-1  # The 3-torsion contributes one dimension.
    options=[r for r in range(2,upper+1) if (-1)**r==number]
    if row["global_closure"]:
        assert options==[2]
    return {"parameters":[row["x"],row["y"]],"constant":row["constant"],"D":str(D),
            "factorization":support,"root_number":number,"local_numbers":signs,
            "isogeny_selmer_upper_dimensions":dimensions,"corank_options":options,
            "selmer_three_dimension_upper":sum(dimensions),
            "selmer_three_dimension_exact":sum(dimensions) if options==[upper] else None}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp",type=Path,help="independently cross-check all local signs with PARI/GP")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    source=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))
    rows=[investigate(r) for r in source["rows"]]
    if a.gp:
        for row in rows:
            primes=[int(x) if x!="infinity" else 0 for x in row["local_numbers"]]
            code=(f"e=ellinit([0,{row['constant']}]);"
                  f"print([ellrootno(e),apply(p->ellrootno(e,p),{primes})]);quit(0);\n")
            number,readings=json.loads(pari(a.gp.resolve(),code,timeout=20))
            assert number==row["root_number"] and readings==list(row["local_numbers"].values())
    a.out.write_text(json.dumps({"pari_checked":bool(a.gp),"rows":rows},indent=2)+"\n",
                     encoding="utf-8",newline="\n")
    print([(r["parameters"],r["root_number"],r["corank_options"]) for r in rows])
