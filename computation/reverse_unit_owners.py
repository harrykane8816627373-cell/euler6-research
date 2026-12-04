"""Reverse the unit owners at 2, 3, 7 and 31 into integer lattices."""
import argparse
import json
from bisect import bisect_right
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from pathlib import Path

from sympy import integer_nthroot, primerange

from invert_sixth_unit_phases import completion, controls as completion_controls, unit_counts
from search_cube_ratio_lattices import lift_roots
from search_elliptic_quadruples import certify_candidate
from search_transposed_sextic import rectangle_lines
from sieve_gaussian_ratio_lattices import ceil_div, reduce_basis
from verify_four_residual import integral_local_obstructions, valuation


FLOOR_PRIMES=(2,3,7,31)
SHARED=7*31
DATA=Path(__file__).with_name("data")


def phase_table(prime):
    units=sorted({pow(i,6,prime) for i in range(1,prime)})
    cases=list(combinations_with_replacement([0,*units],5))
    return {str(k):[t for t in cases if any(t) and sum(t)%prime==k] for k in (0,1)}


def merge(classes,p,residues):
    n,roots=classes
    inv=pow(n,-1,p)
    return n*p,sorted(a+n*((b-a)*inv%p) for a in roots for b in residues)


def owner_charts(primes=(7,31)):
    base=(1,[0])
    for p in primes:
        base=merge(base,*lift_roots(1,-1,p,6))
    for owns2,owns3 in product((False,True),repeat=2):
        chart=merge(base,32 if owns2 else 2,[1,31] if owns2 else [0])
        modulus,roots=merge(chart,243 if owns3 else 3,[1,242] if owns3 else [0])
        yield (owns2,owns3),modulus,roots


def block_chart(block):
    chart=(1,[0])
    for p in FLOOR_PRIMES:
        if p not in block:
            chart=merge(chart,p,[0])
        elif p in (2,3):
            modulo=32 if p==2 else 243
            chart=merge(chart,modulo,[1,modulo-1])
        else:
            chart=merge(chart,*lift_roots(1,-1,p,6))
    return chart


def owner_pairs(modulus,roots,height,primes):
    prime_product=prod(primes)
    for t in roots:
        u,v=reduce_basis(modulus,t)
        for a,f,da,df,steps in rectangle_lines(u,v,height,height):
            gap,increment=f-a,df-da
            lo,hi=0,steps-1
            if increment>0:
                lo=max(lo,ceil_div(1-gap,increment))
            elif increment<0:
                hi=min(hi,(gap-1)//(-increment))
            elif gap<=0:
                continue
            for j in range(lo,hi+1):
                g,x=f+j*df,a+j*da
                # The original gcd condition is on all six coordinates.
                if gcd(g,prime_product)==1:
                    yield g,x,t


def residual(f,a,owner):
    scale=SHARED*prod(p for flag,p in zip(owner,(2,3)) if flag)
    k=f**6-a**6
    assert k%scale**6==0
    return k//scale**6,scale


def partitions(values):
    if not values:
        yield ()
        return
    first,*rest=values
    for partition in partitions(rest):
        yield ((first,),*partition)
        for i,block in enumerate(partition):
            yield (*partition[:i],(first,*block),*partition[i+1:])


def projected_bounds(height):
    first={}
    rows=[]
    for size in range(1,len(FLOOR_PRIMES)+1):
        for block in combinations(FLOOR_PRIMES,size):
            m,roots=block_chart(block)
            lo,hi=1,min(2,height)
            def find(b):
                return next(owner_pairs(m,roots,b,FLOOR_PRIMES),None)
            while hi<height and find(hi) is None:
                lo,hi=hi,min(2*hi,height)
            if find(hi) is None:
                first[block]=height+1
                rows.append({"owners":block,"modulus":str(m),"at_least":height+1})
                continue
            while hi-lo>1:
                mid=(lo+hi)//2
                if find(mid) is None:
                    lo=mid
                else:
                    hi=mid
            f,a,_=min(owner_pairs(m,roots,hi,FLOOR_PRIMES))
            assert f==hi
            first[block]=f
            rows.append({"owners":block,"modulus":str(m),"at_least":f,"witness":[f,a]})
    combinations_report=[{"partition":part,"at_least":max(first[b] for b in part)}
                         for part in partitions(FLOOR_PRIMES)]
    assert len(rows)==len(combinations_report)==15
    return {"blocks":rows,"partitions":combinations_report}


def coherent_skeleton(partition,lower,height):
    charts=[block_chart(block) for block in partition]
    m,roots=max(charts,key=lambda chart:chart[0]//len(chart[1]))
    ordinary=prod(FLOOR_PRIMES)
    copies=5-len(charts)
    def trials(bound):
        seen=set()
        for f,_,_ in owner_pairs(m,roots,bound,FLOOR_PRIMES):
            if f<lower or f in seen:
                continue
            seen.add(f)
            legs=[min((z*f)%mod for z in roots) for mod,roots in charts]
            legs.extend([ordinary]*copies)
            if max(legs)>=f:
                continue
            slack=f**6-sum(a**6 for a in legs)
            if slack>=0:
                yield f,legs,slack
    lo=max(lower-1,1)
    hi=min(max(lower,2),height)
    while hi<height and next(trials(hi),None) is None:
        lo,hi=hi,min(hi*2,height)
    if next(trials(hi),None) is None:
        return {"at_least":height+1}
    while hi-lo>1:
        mid=(hi+lo)//2
        if next(trials(mid),None) is None:
            lo=mid
        else:
            hi=mid
    f,legs,slack=min(trials(hi))
    return {"at_least":f,"first_rhs":f,"smallest_legs":legs,"slack":str(slack)}


def place_progressions(f,chart):
    modulus,roots=chart
    return sorted(x for z in roots for x in range((z*f)%modulus,f,modulus))


def last_owner_masks(powers,terms):
    tables=[]
    for p in (19,31,43,61,67,73):
        possible=unit_counts(p,p,terms)
        rows=[0]*p
        for i,value in enumerate(powers):
            rows[value%p]|=1<<i
        masks=[sum(bits for j,bits in enumerate(rows) if possible[(r-j)%p]) for r in range(p)]
        tables.append((p,masks))
    return tables


def complete_slots(f,a,others,terms,scale,counts):
    if others:
        last=others[-1]
        last_powers=[z**6 for z in last]
        masks=last_owner_masks(last_powers,terms)
        for prefix in product(*others[:-1]):
            base=f**6-a**6-sum(b**6 for b in prefix)
            size=bisect_right(last_powers,base-terms*scale)
            counts["ordinary_targets_before_modular"]+=size
            legal=(1<<size)-1
            for p,mask in masks:
                legal &= mask[base%p]
                if not legal:
                    break
            while legal:
                bit=legal&-legal
                legal-=bit
                index=bit.bit_length()-1
                yield (*prefix,last[index]),base-last_powers[index]
    else:
        remainder=f**6-a**6
        if remainder>=terms*scale:
            counts["ordinary_targets_before_modular"]+=1
            yield (),remainder


def separate_owner_search(partitions_report,height,budget):
    ordinary=prod(FLOOR_PRIMES)
    scale=ordinary**6
    rows=[]
    witnesses=[]
    first_pending=height+1
    for record in partitions_report:
        parts=record["partition"]
        minimum=record["simultaneous_size_bound"]["at_least"]
        counts=Counter()
        if minimum<=height:
            charts=sorted((block_chart(block) for block in parts),key=lambda row:row[0]//len(row[1]),reverse=True)
            modulus,roots=charts[0]
            terms=5-len(charts)
            # The rarest owner is generated by the lattice. The remaining
            # owner slots have disjoint unit profiles so no ordering is needed.
            for f,a,_ in owner_pairs(modulus,roots,height,FLOOR_PRIMES):
                if f<minimum:
                    continue
                counts["first_owner_points"]+=1
                others=[place_progressions(f,chart) for chart in charts[1:]]
                if not all(others) or a**6+sum(v[0]**6 for v in others)+terms*scale>f**6:
                    continue
                counts["with_room_for_other_owners"]+=1
                for legs,remainder in complete_slots(f,a,others,terms,scale,counts):
                    assert remainder%scale==0
                    target=remainder//scale
                    counts["ordinary_targets"]+=1
                    result=completion(target,terms,budget)
                    if result["status"]!="completed":
                        first_pending=min(first_pending,f)
                        counts["budget_exhausted"]+=1
                        continue
                    for hit in result["hits"]:
                        x,y,z,u,v=(a,*legs,*(ordinary*b for b in hit))
                        witnesses.append(certify_candidate((f,x,y,z),(u,v)))
        rows.append({"partition":parts,"counts":dict(counts)})
    return {"height":height,"rows":rows,"counterexamples":witnesses,
            "first_rhs_not_excluded":min([first_pending,*(r[-1] for r in witnesses)])}


def primes_without_short_zero_sums():
    # At every good prime p >= 421 the Fermat sextic triple has a point
    # by the Hasse--Weil bound (genus ten).
    bad=[]
    for p in primerange(5,421):
        if not any(unit_counts(p,p,4)[0] & (1<<n) for n in range(1,5)):
            bad.append(p)
    return bad


def weighted_owner_types(path):
    """Trace the new unit prerequisites on the previous weighted library."""
    rows=json.loads(path.read_text(encoding="utf-8"))["fibers"]
    counts=Counter()
    samples={}
    unequal=Counter()
    for row in rows:
        f,a=row["F"],row["A"]
        (b,c),(d,e)=row["pairs"]
        owners={}
        for p in (7,31):
            values=sorted({pow(i,6,p) for i in range(p)})
            head=[pow(u,6,p) for u in (a,b,c,d,e)]
            right=pow(f,6,p)
            compatible=[]
            for x,y in product(values,repeat=2):
                legs=[head[0],head[1]*x%p,head[2]*x%p,head[3]*y%p,head[4]*y%p]
                if sum(legs)%p==right:
                    compatible.append(tuple(i for i,v in enumerate(legs) if v))
            assert compatible
            owners[p]={x[0] for x in compatible if len(x)==1}
            if p==7:
                assert all(len(x)==1 for x in compatible)
            else:
                mode=("rhs_divisible_by_31" if not right else
                      "singleton_only" if all(len(x)==1 for x in compatible) else
                      "singleton_or_multiple" if owners[p] else "multiple_only")
        if row["P"]!=row["Q"]:
            unit_numbers=sorted({len(t) for t in compatible})
            label=mode+"_"+",".join(map(str,unit_numbers))
            unequal[label]+=1
        counts[mode]+=1
        if owners[7]&owners[31]:
            counts["same_owner_7_and_31_possible"]+=1
        if owners[31] and len(owners[7]|owners[31])>1:
            counts["different_owners_7_and_31_possible"]+=1
        samples.setdefault(mode,{"F":f,"A":a,"pairs":row["pairs"],
                                 "zero_based_singleton_slots":{p:sorted(v) for p,v in owners.items()}})
    return {"fibers":len(rows),"counts":dict(counts),"unequal_by_possible_unit_counts":dict(unequal),"samples":samples}


def core_target(n,scale):
    for p in FLOOR_PRIMES:
        d=p**(valuation(n,p)//6)
        n//=d**6
        scale*=d
    # A single remaining variable is below the first integer strictly larger
    # than the real root, and three other positive terms contribute at least 3.
    height=int(integer_nthroot(max(0,n-3),6)[0])
    return n,scale,height


def construct(height):
    rows=[]
    for owner,modulus,roots in owner_charts():
        counts=Counter()
        examples=[]
        first=None
        for f,a,z in owner_pairs(modulus,roots,height,FLOOR_PRIMES):
            counts["primitive_at_2_3_7_31"]+=1
            first=min((f,a),first) if first else (f,a)
            n,s=residual(f,a,owner)
            bad=integral_local_obstructions(n)
            if bad:
                counts[f"first_local_failure_{bad[0]}"]+=1
                continue
            core,s_core,bound=core_target(n,s)
            if not bound:
                counts["too_small_for_four_positive"]+=1
                continue
            counts["everywhere_integral_local"]+=1
            examples.append({"F":f,"A":a,"crt_root":z,"scale":s,"K":str(n),
                             "core_target":str(core),"core_scale":s_core,"core_leg_bound":bound})
        rows.append({"owners":owner,"modulus":str(modulus),"roots":roots,"first_pair":first,
                     "counts":dict(counts),"candidates":sorted(examples,key=lambda v:(v["F"],v["A"]))})
    return rows


def exact_search(rows,height,quota,budget):
    entries=sorted((v for r in rows for v in r["candidates"]),key=lambda v:(v["F"],v["A"]))
    certificates=[]
    for row in entries[:quota]:
        prime={8813663:19,11200463:7}.get(row["F"])
        result=completion(int(row["core_target"]),4,budget,prime)
        row["exact"]={"first_prime":prime,**result}
        for legs in result.get("hits",[]):
            a,b,c,d=(row["core_scale"]*x for x in legs)
            certificates.append(certify_candidate((row["F"],row["A"],a,b),(c,d)))
    first_unresolved=next((v["F"] for v in entries if v.get("exact",{}).get("status")!="completed"
                           or v["exact"].get("hits")),height+1)
    # At the same F there may be several anchors. Keep the bound on the RHS.
    return {"completed":sum(v.get("exact",{}).get("status")=="completed" for v in entries),
            "first_rhs_not_excluded":first_unresolved,"certificates":certificates}


def controls():
    assert primes_without_short_zero_sums()==[7,31]
    assert phase_table(31)["0"]==[(1,2,4,8,16)]
    rays=phase_table(31)["1"]
    assert all(sum(t)==32 for t in rays if t!=(0,0,0,0,1))
    # The small-prime version admits common factors and tests rectangles with
    # lines that cross the diagonal. Cross-check every point in the box.
    for owner,m,roots in owner_charts(primes=(7,)):
        h=810
        actual={(f,a) for f,a,_ in owner_pairs(m,roots,h,(2,3,7))}
        brute={(f,a) for f in range(1,h+1) for a in range(1,f) if gcd(f,42)==1
               and (a%2!=0,a%3!=0)==owner and (a**6-f**6)%7**6==0
               and (not owner[0] or (f-a)%32==0 or (f+a)%32==0)
               and (not owner[1] or (f-a)%243==0 or (f+a)%243==0)}
        assert actual==brute
    # A long line of a small artificial lattice exercises a nonprimitive pair.
    actual=set(owner_pairs(17,[12],30,(17,)))
    assert (21,14,12) in actual and (3,2,12) in actual
    # A staged last-slot mask must agree with a direct modular test.
    f,a,scale=30,1,1
    others=[[1,3,9],[2,5,11],[1,4,9,13]]
    direct=set()
    for legs in product(*others):
        n=f**6-a**6-sum(t**6 for t in legs)
        if n>=2 and all(unit_counts(p,p,2)[n%p] for p in (19,31,43,61,67,73)):
            direct.add((legs,n))
    assert direct==set(complete_slots(f,a,others,2,scale,Counter()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=100_000_000)
    parser.add_argument("--projection-height",type=int,default=1_000_000_000)
    parser.add_argument("--exact-count",type=int,default=60)
    parser.add_argument("--budget",type=int,default=12_000_000)
    parser.add_argument("--all-owners-height",type=int,default=25_000_000)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.height,args.projection_height,args.all_owners_height)<2 or args.exact_count<0 or args.budget<1:
        parser.error("height must be at least 2")
    controls()
    completion_controls()
    rows=construct(args.height)
    projection=construct(args.projection_height)
    bounds=projected_bounds(args.projection_height)
    for row in bounds["partitions"]:
        row["simultaneous_size_bound"]=coherent_skeleton(row["partition"],row["at_least"],
                                                       args.projection_height)
    report={"height":args.height,"phase_tables":{p:phase_table(p) for p in (13,19,31)},
            "weighted_library_at_7_and_31":weighted_owner_types(DATA/"direct_weighted_sextics.json"),
            "primes_p_at_least_5_without_short_zero_sums":primes_without_short_zero_sums(),
            "projected_height":args.projection_height,"projected_bounds":bounds,
            "wide_census":[{**r,"candidates":r["candidates"][:3]} for r in projection],
            "joint_7_31_owner":rows,"budget":args.budget,
            "all_owners_exact":separate_owner_search(bounds["partitions"],args.all_owners_height,args.budget),
            "exact_search":exact_search(rows,args.height,args.exact_count,args.budget)}
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
