"""Prove cubic liftability through signed norm relations for (343,5948)."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

from sympy import isprime, sqrt_mod, primerange

from audit_imaginary_weighted_joins import DATA, multiply
from audit_weighted_join_support import residue, ring_power, SIGNS, at_support, signed_images
from certify_minimum_join_artin import coefficients, reduce_row, signs_and_norm, write_factor_base
from construct_oriented_norm_seeds import construct
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join


TAG = (343,5948)


def inputs():
    seeds = json.loads((DATA / "oriented_weighted_norm_seeds.json").read_text(encoding="utf-8"))["rows"]
    row = next(r for r in seeds if tuple(r["tag"]) == TAG)
    M,K = map(int,(row["M"],row["K"]))
    old = json.loads((DATA / "unobstructed_sqrt3_joins.json").read_text(encoding="utf-8"))
    target = next(r["target"] for r in old["unobstructed_joins"]
                  if (r["target"]["m"],r["target"]["n"]) == TAG)
    kf = {int(p):e for p,e in target["kfac"].items()}
    conics = json.loads((DATA / "weighted_join_conic_probes.json").read_text(encoding="utf-8"))
    anchor = next(r["conic_anchor"] for r in conics["rows"] if tuple(r["tag"]) == TAG)
    roots,seeds = construct(tuple(map(int,anchor)),M,K,row["support_primes"])
    assert roots == row["roots"]
    real = sieve_sqrt3_multiprime_join(M,{M//2:1},K,kf,tuple(p for p in (13,19,31,37,43,61,67,73,79,97)))["survivors"]
    return M,K,row["support_primes"],roots,seeds,kf,real


def relations_from(paths):
    rows = {}
    for path in paths:
        for line in path.read_text(encoding="ascii").splitlines():
            fields = line.split()
            if not fields:
                continue
            x = abs(int(fields[0]))
            if x in rows:
                continue
            f = Counter()
            for term in fields[1:]:
                p,e = map(int,term.split(":"))
                f[p] += e
            rows[x] = dict(f)
    return sorted(rows.items())


@cache
def split_root(D,p,k):
    r = sqrt_mod(D,p**k)
    return int(r)


@cache
def local_factor(x,D,p,k,e,r):
    """Unit part and valuation of (x+sqrt(D))/(x-sqrt(D)) in one split branch."""
    m = p**k
    root = split_root(D,p,k+e)
    if root % p != r:
        root = -root
    a,b = (x+root) % (m*p**e),(x-root) % (m*p**e)
    if e and not a%p:
        return (a//p**e) * pow(b,-1,m) % m,e
    if e:
        return a * pow(b//p**e,-1,m) % m,-e
    return a * pow(b,-1,m) % m,0


def local_ratio(rows,witness,D,p,k,root):
    unit,val = 1,0
    for i,e in witness:
        x,f = rows[i]
        u,v = local_factor(x,D,p,k,f.get(p,0),root)
        unit = unit * pow(u,e,p**k) % (p**k)
        val += e*v
    return unit,val


def read_matrix(rows,D,extra_primes,report_step=6000):
    primes = sorted({p for _,f in rows for p in f} | set(extra_primes))
    assert all(isprime(p) for p in primes)
    roots = {p:split_root(D,p,1) if D%p else 0 for p in primes}
    index = {p:i for i,p in enumerate(primes)}
    basis = [None]*len(primes)
    ramification_witness = None
    rank=0
    for i,(x,f) in enumerate(rows):
        plus,minus=signs_and_norm(x,f,D,roots)
        a = sum(1<<index[p] for p in f if (plus.get(p,0)-minus.get(p,0))%3==1)
        b = sum(1<<index[p] for p in f if (plus.get(p,0)-minus.get(p,0))%3==2)
        u,_ = local_factor(x,D,3,2,f.get(3,0),roots[3])
        char = {1:0,8:0,2:1,7:1,4:2,5:2}[u]
        a,b,c,d,char=reduce_row(a,b,1<<i,0,char,basis)
        if a|b:
            j=(a|b).bit_length()-1
            basis[j]=(a,b,c,d,char) if (a>>j)&1 else (b,a,d,c,-char%3)
            rank+=1
        elif char and ramification_witness is None:
            ramification_witness=coefficients(c,d)
        if report_step and i and i%report_step==0:
            print("norm relations",i,"rank",rank,flush=True)
    return index,roots,basis,rank,ramification_witness


def find_generator(q,index,basis):
    a,b,c,d,_=reduce_row(1<<index[q],0,0,0,0,basis)
    if a|b:
        return None
    return coefficients(d,c)


def square_signatures(seed,real,M,K,kf):
    c,s,h=map(int,seed["conic_point"])
    possible={(i,t,j) for i in range(len(real)) for t in (1,2) for j in range(len(SIGNS))}
    for p in sorted([*kf,M//2]):
        possible={(i,t,j) for i,t,j in possible
                  if at_support(real[i]["g"],(t*c,t*s),Fraction(t*h),M,K,p,SIGNS[j],2)}
    return sorted(possible)


@cache
def nonsplit_factor(x,M,p,k):
    modulus=p**k
    if M%p==0 and x%p==0:
        t=residue(Fraction(-x,M),modulus)
        return tuple(v*pow((1+M*t*t)%modulus,-1,modulus)%modulus
                     for v in multiply((1,t),(-1,-t),-M,modulus))
    return tuple(v*pow((x*x+M)%modulus,-1,modulus)%modulus
                 for v in multiply((x,1),(x,1),-M,modulus))


def remove_p(n,p):
    e=0
    while n%p==0:
        n//=p
        e+=1
    return n,e


def normalized_sixth(rows,witness,seed,M,K,kf,p,k):
    """Return normalized gamma at a prime, and the unit part of Q*Z."""
    c,s,z=map(int,seed["conic_point"])
    Q=3*K*K
    modulus=p**k
    q,e=remove_p(Q,p)
    hz,hv=remove_p(Q*z,p)
    if p>2 and M%p and (root:=sqrt_mod(-M,p)) is not None:
        if e:
            support=[3,*sorted(kf)]
            bit=seed["orientation"][support.index(p)]
            anchor=(1-2*bit)*int(root)%p
        else:
            anchor=0
        norm_exp=e+2*(hv-e)
        denom=p**norm_exp
        r=split_root(-M,p,k+norm_exp)
        if r%p!=root:
            r=-r
        w,wv=local_ratio(rows,witness,-M,p,k,int(root))
        units=[]
        for sign in (1,-1):
            branch=(sign*int(root))%p
            av=e if branch==anchor else 0
            v=norm_exp if (c+sign*s*r)%p==0 else 0
            value=((c+sign*s*r)%(modulus*denom))//p**v
            assert value%p
            assert (3*v+2*e+2*sign*wv-av)%6==0
            factor=w if sign==1 else pow(w,-1,modulus)
            units.append(q*q*value**3*factor*factor*p**av%modulus)
        a,b=units
        return ((a+b)*pow(2,-1,modulus)%modulus,(a-b)*pow(2*r,-1,modulus)%modulus),hz
    omega=(1,0)
    for i,j in witness:
        x,_=rows[i]
        w=nonsplit_factor(x,M,p,k)
        omega=multiply(omega,ring_power(w,j,-M,modulus),-M,modulus)
    assert hv==0
    gen=multiply(ring_power((c,s),3,-M,modulus),ring_power(omega,2,-M,modulus),-M,modulus)
    return tuple(v*q*q%modulus for v in gen),hz


def local_sieve(rows,witness,seed,M,K,kf,real,possible,prime_limit,memo):
    """Sieve the explicit root and its shift by the known ramified order-two ideal."""
    obstacles=Counter()
    for p,k in ((19,1),(M//2,1), (2,5),(3,4), *((p,1) for p in primerange(5,prime_limit+1) if M*K%p)):
        if not possible:
            break
        g,h=normalized_sixth(rows,witness,seed,M,K,kf,p,k)
        modulus=p**k
        keep=[]
        for i,t,j in possible:
            if p==2 and t==2:
                # Locally the ideal of norm 2 is generated by j. Cancel j^6.
                unit=pow(-(M//2),-3,modulus)
                shifted=tuple(v*unit%modulus for v in g)
                n=h*pow(M//2,-1,modulus)%modulus
            else:
                shifted=tuple(v*t**3%modulus for v in g)
                n=h*t%modulus
            sg=SIGNS[j]
            if p in (19,M//2):
                ok=at_support(real[i]["g"],shifted,n,M,K,p,sg)
            else:
                key=(i,modulus)
                if key not in memo:
                    memo[key]=signed_images(real[i]["g"],3,1,pow(K,-1,modulus),p,modulus,True)
                right=signed_images(shifted,-M,pow(n,3,modulus),1,p,modulus,False)
                ok=bool(memo[key][j//2]&right[j%2])
            if ok:
                keep.append((i,t,j))
        if len(keep)!=len(possible):
            obstacles[modulus]+=len(possible)-len(keep)
        possible=keep
    return list(possible),dict(obstacles)


def audit_orientations(M,K,support,desired_roots,seeds,kf,real,rows,witnesses,limit):
    D=-M
    primes={p for _,f in rows for p in f}
    assert all(isprime(p) for p in primes)
    roots={p:split_root(D,p,1) if D%p else 0 for p in primes}
    facts=[signs_and_norm(x,f,D,roots) for x,f in rows]
    for q,witness in witnesses.items():
        values=Counter()
        for i,e in witness:
            assert 0<=i<len(rows) and e in (1,2)
            for p,v in facts[i][0].items():
                values[p]+=e*v
            for p,v in facts[i][1].items():
                values[p]-=e*v
        assert {p:v%3 for p,v in values.items() if v%3}=={q:1}
    valuation={3:1,**{p:2*e for p,e in kf.items()}}
    result=[]
    memo={}
    for seed in seeds:
        bits=seed["orientation"]
        signed={q:(1-2*bit)*(1 if r==roots[q] else -1)*valuation[q]
                for q,r,bit in zip(support,desired_roots,bits,strict=True)}
        coeff=Counter()
        for q,e in signed.items():
            for i,v in witnesses[q]:
                coeff[i]+=e*v
        witness=sorted((i,e%3) for i,e in coeff.items() if e%3)
        item={"orientation":bits,"square_signatures":square_signatures(seed,real,M,K,kf)}
        item["explicit_lift_survivors"],item["local_obstructions"]=local_sieve(
            rows,witness,seed,M,K,kf,real,item["square_signatures"],limit,memo)
        result.append(item)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--relations",nargs="+",type=Path)
    group.add_argument("--verify",type=Path)
    group.add_argument("--base",type=Path)
    parser.add_argument("--mirror",action="store_true",help="write the positive mirror factor base")
    parser.add_argument("--out",type=Path)
    parser.add_argument("--local-limit",type=int,default=97)
    args=parser.parse_args()
    M,K,support,desired_roots,seeds,kf,real=inputs()
    if args.base:
        write_factor_base(args.base,3*M if args.mirror else -M,165000,[] if args.mirror else [35496353])
        return
    if args.verify:
        info=json.loads(args.verify.read_text(encoding="utf-8"))
        rows=[(int(x),dict(f)) for x,f in info["relations"]]
        witnesses={int(q):v for q,v in info["support_ideal_cubic_witnesses"].items()}
        limit=info["local_limit"]
    else:
        if args.out is None:
            parser.error("--relations needs --out")
        rows=relations_from(args.relations)
        index,roots,basis,rank,ramification=read_matrix(rows,-M,support)
        witnesses={q:find_generator(q,index,basis) for q in support}
        assert all(v is not None for v in witnesses.values())
        used=sorted({i for v in witnesses.values() for i,_ in v})
        lookup={i:j for j,i in enumerate(used)}
        witnesses={q:[[lookup[i],e] for i,e in v] for q,v in witnesses.items()}
        info={"tag":TAG,"relation_stats":[len(rows),len(index),rank],
              "nonprimary_dependency_seen":ramification is not None,"real_classes":real}
        rows=[rows[i] for i in used]
        limit=args.local_limit
    assert set(witnesses)==set(support)
    result=audit_orientations(M,K,support,desired_roots,seeds,kf,real,rows,witnesses,limit)
    print("lifts",len(result),"surviving orientations",sum(bool(r["explicit_lift_survivors"]) for r in result),
          "surviving signed pairs",sum(len(r["explicit_lift_survivors"]) for r in result),flush=True)
    if args.verify:
        assert json.loads(json.dumps(result))==info["orientation_checks"]
    else:
        info.update({"local_limit":limit,"relations":[[str(x),sorted(f.items())] for x,f in rows],
                     "support_ideal_cubic_witnesses":witnesses,"orientation_checks":result})
        args.out.write_text(json.dumps(info,separators=(",",":"))+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
