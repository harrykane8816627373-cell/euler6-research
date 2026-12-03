"""Construct weighted sextics directly by intersecting local coefficient classes."""
import argparse
import json
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import cache
from math import gcd, prod
from pathlib import Path

from sympy import primerange

from audit_linked_sixth_product import arms, difference_factors, factors, split
from audit_moving_sixth_pairs import coefficient, local_at, local_signature
from audit_single_cube_seeds import pair_status
from search_cube_ratio_lattices import extended_ratios
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import has_two_isogeny_class
from weighted_conic_product_cover import elliptic_quotients, search as conic_cover, verify_controls

DATA=Path(__file__).with_name("data")
SMALL=tuple(primerange(5,421))
START=(2,3,7,13,19,31,37,43,61,67,73,79,97,103)


def signature(p,n):
    e,u=coefficient(n,p,p**3 if p in (2,3) else p)
    if p not in (2,3):
        # Store a representative of the actual sixth-power unit coset.
        u=representatives(p,u)
    return e,u


@cache
def unit_representatives(p):
    step=(p-1)//gcd(p-1,6)
    reps={}
    for u in range(1,p):
        reps.setdefault(pow(u,step,p),u)
    return {u:reps[pow(u,step,p)] for u in range(1,p)}


def representatives(p,u):
    if p<=419:
        return unit_representatives(p)[u]
    return u


class CoefficientPool:
    def __init__(self,height):
        self.rows=list(arms(height))

    @cache
    def group(self,p):
        indexes=defaultdict(int)
        row_keys=[]
        for i,(_,_,value) in enumerate(self.rows):
            sig=signature(p,value)
            row_keys.append(sig)
            indexes[sig]|=1<<i
        return row_keys,indexes

    @cache
    def mask(self,p,first,third):
        _,groups=self.group(p)
        return sum(group for sig,group in groups.items() if local_signature(p,(first,sig,third)))


def iter_bits(n):
    while n:
        bit=n&-n
        yield bit.bit_length()-1
        n-=bit


def possible_outer(f,a):
    k=f**6-a**6
    for p,m in ((2,8),(3,9),(7,7)):
        n=k
        while n%p**6==0:
            n//=p**6
        if n%m not in (1,2,3,4):
            return False
    return split(k,31)[0]%6==0


def find_pairs(pool,k,include_equal):
    third={p:signature(p,-k) for p in START}
    for i,(_,_,a) in enumerate(pool.rows):
        n=((1<<len(pool.rows))-1) ^ ((1<<(i+(not include_equal)))-1)
        for p,sig in third.items():
            n &= pool.mask(p,pool.group(p)[0][i],sig)
            if n==0:
                break
        for j in iter_bits(n):
            yield i,j


def global_filter(a,b,k,kf):
    support=(set(kf)|set(factors(a))|set(factors(b)))-set(START)
    needed=sorted(support)+sorted(set(SMALL)-set(START)-support)
    for p in needed:
        triple=tuple(signature(p,n) for n in (a,b,-k))
        test=local_signature if p<=419 else local_signature.__wrapped__
        if not test(p,triple):
            return p
    return None


def direct_grid(height,arm_height):
    pool=CoefficientPool(arm_height)
    counts=Counter()
    entries=[]
    for f in range(2,height+1):
        if gcd(f,42)!=1:
            continue
        for a in range(1,f):
            if gcd(f,a)!=1:
                continue
            counts["outer"]+=1
            if not possible_outer(f,a):
                continue
            counts["outer_after_2_3_7_31"]+=1
            k=f**6-a**6
            kf=difference_factors(f,a)
            for i,j in find_pairs(pool,k,True):
                counts["passing_bitsets"]+=1
                b,c,p=pool.rows[i]
                d,e,q=pool.rows[j]
                failure=global_filter(p,q,k,kf)
                if failure is not None:
                    counts["after_bitset_rejected_by_support_or_small_prime"]+=1
                    continue
                entries.append({"F":f,"A":a,"pairs":[[b,c],[d,e]],"P":p,"Q":q,"K":k,
                                "K_factors":kf})
    return {"height":height,"arm_height":arm_height,"arms":len(pool.rows),"counts":dict(counts),"fibers":entries}


def controls():
    pool=CoefficientPool(10)
    for k in (89**6-84**6,95**6-84**6,17,2**7*3**6+1):
        got=set(find_pairs(pool,k,True))
        want={(i,j) for i in range(len(pool.rows)) for j in range(i,len(pool.rows))
              if all(local_at(p,pool.rows[i][2],pool.rows[j][2],-k) for p in START)}
        assert got==want
    p,q=65,793
    k=p*2**6+q*3**6
    i,j=sorted((pool.rows.index((2,1,p)),pool.rows.index((3,2,q))))
    assert (i,j) in set(find_pairs(pool,k,True))
    assert global_filter(p*7**6,q*7**6,k,factors(k)) is None


def direct_lift(row,height,budget):
    p,q,k=[row[x] for x in ("P","Q","K")]
    f,a=row["F"],row["A"]
    (b,c),(d,e)=row["pairs"]
    result=extended_ratios(p,q,k,row["K_factors"],6,height,budget)
    witnesses=[]
    for match in result["hits"]:
        scalar=Fraction(match["scale"])
        i,j=match["ratio"]
        witnesses.append(certify_candidate((f,a,b*i*scalar,c*i*scalar),(d*j*scalar,e*j*scalar)))
    return {**result,"counterexamples":witnesses}


def equal_pair(row):
    kf=row["K_factors"]
    pf=factors(row["P"])
    reduced={p:e for p in sorted(kf.keys()|pf.keys()) if (e:=(kf.get(p,0)-pf.get(p,0))%6)}
    k=prod(p**e for p,e in reduced.items())
    record=pair_status(k,reduced)
    if record["status"]=="undecided" and not has_two_isogeny_class(k,factorization=reduced):
        record["status"]="two_isogeny_obstruction"
    return {"sixth_free":k,"factors":reduced,**record}


def key(f,a,pairs):
    return f,a,tuple(sorted(tuple(sorted(p)) for p in pairs))


def follow_up(result,gp,quota,slope_height,ratio_height,ratio_budget,rank_quota):
    old=json.loads((DATA/"moving_sixth_pairs.json").read_text(encoding="utf-8"))
    prior={key(r["F"],r["E"],(r["arm1"],r["arm2"])) for r in old["local_fibers"]}
    found=set()
    new=[]
    for r in result["fibers"]:
        k=key(r["F"],r["A"],r["pairs"])
        if k in prior:
            found.add(k)
        elif r["P"]!=r["Q"]:
            new.append(r)
        if r["P"]==r["Q"]:
            r["equal_pair_descent"]=equal_pair(r)
    result["historical_fibers_recovered"]=len(found)
    result["new_unequal_fibers"]=len(new)
    result["equal_pair_status_counts"]=dict(Counter(
        r["equal_pair_descent"]["status"] for r in result["fibers"] if r["P"]==r["Q"]))
    ordered=sorted(new,key=lambda r:(r["P"]*r["Q"]*r["K"],r["F"],r["A"],r["pairs"]))
    with ThreadPoolExecutor(4) as threads:
        rank_rows=ordered[:rank_quota]
        for row,ranks in zip(rank_rows,threads.map(lambda row:elliptic_quotients(row,gp,4),rank_rows)):
            row["elliptic_quotients"]=ranks
    for row in ordered[:quota]:
        row["direct_lift"]=direct_lift(row,ratio_height,ratio_budget)
        row["conic_product"]=conic_cover(row,gp,slope_height,5,12000)
    deepen_sparse_covers(result,gp)
    result["lift_inputs"]={"quota":quota,"slope_height":slope_height,
                           "elliptic_quota":rank_quota,"elliptic_probe_seconds":4,
                           "ratio_cap":ratio_height,"ratio_budget":ratio_budget}


def deepen_sparse_covers(result,gp):
    checked=[r for r in result["fibers"] if "conic_product" in r]
    checked.sort(key=lambda r:(r["conic_product"]["lattice_primitive_vectors"],
                               r["F"],r["A"],r["pairs"]))
    for row in checked[:4]:
        row["deeper_conic_product"]=conic_cover(row,gp,10**9,7,120000)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=800)
    parser.add_argument("--arm-height",type=int,default=64)
    parser.add_argument("--ratio-height",type=int,default=10**12)
    parser.add_argument("--ratio-budget",type=int,default=2000)
    parser.add_argument("--slope-height",type=int,default=1000000)
    parser.add_argument("--lift-count",type=int,default=20)
    parser.add_argument("--elliptic-count",type=int,default=32)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--input-grid",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    controls()
    verify_controls()
    if args.input_grid:
        result=json.loads(args.input_grid.read_text(encoding="utf-8"))
        for row in result["fibers"]:
            row["K_factors"]={int(p):e for p,e in row["K_factors"].items()}
    else:
        result=direct_grid(args.height,args.arm_height)
    if min(args.height,args.arm_height,args.slope_height,args.ratio_height,args.ratio_budget)<1:
        parser.error("heights and ratio budget must be positive")
    if min(args.lift_count,args.elliptic_count)<0:
        parser.error("fiber quotas must be nonnegative")
    follow_up(result,args.gp.resolve(),args.lift_count,args.slope_height,args.ratio_height,
              args.ratio_budget,args.elliptic_count)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
