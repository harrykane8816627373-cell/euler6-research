"""Certify the 3-adic reflection case and the mirror class of 19."""

import argparse
import json
from pathlib import Path

from sympy import isprime

from audit_imaginary_weighted_joins import multiply
from audit_weighted_join_support import ring_power
from audit_343_cubic_relations import relations_from, inputs, nonsplit_factor, split_root
from certify_minimum_join_artin import coefficients, reduce_row, signs_and_norm


def ramification_classes(M):
    D=3*M
    m=27
    j=split_root(-M,3,3)
    pi=(3*pow(2,-1,m)%m,-pow(2*j,-1,m)%m)
    a,b=ring_power(pi,3,D,m)
    eta=((1+a)%m,b)
    units={(a,b) for a in range(m) if a%3 for b in range(m)}
    cubes={ring_power(u,3,D,m) for u in units}
    unram={multiply(c,ring_power(eta,e,D,m),D,m) for e in range(3) for c in cubes}
    units={u for u in units if (u[0]*u[0]-D*u[1]*u[1])%m==1}
    unram=units&unram
    assert len(units)==3*len(unram)
    first=min(units-unram)
    second=multiply(first,first,D,m)
    return {multiply(u,v,D,m):e for e,v in enumerate(((1,0),first,second)) for u in unram}


def prove(rows,M):
    D=3*M
    primes=sorted({p for _,f in rows for p in f}|{19})
    assert all(isprime(p) for p in primes)
    roots={p:split_root(D,p,1) if D%p else 0 for p in primes}
    index={p:i for i,p in enumerate(primes)}
    local=ramification_classes(M)
    basis=[None]*len(primes)
    ram=None
    rank=0
    for i,(x,f) in enumerate(rows):
        plus,minus=signs_and_norm(x,f,D,roots)
        a=sum(1<<index[p] for p in f if (plus.get(p,0)-minus.get(p,0))%3==1)
        b=sum(1<<index[p] for p in f if (plus.get(p,0)-minus.get(p,0))%3==2)
        cls=local[nonsplit_factor(x,-D,3,3)]
        a,b,c,d,char=reduce_row(a,b,1<<i,0,cls,basis)
        if a|b:
            j=(a|b).bit_length()-1
            basis[j]=(a,b,c,d,char) if (a>>j)&1 else (b,a,d,c,-char%3)
            rank+=1
        elif char and ram is None:
            ram=coefficients(c,d)
            print("nonprimary mirror witness",i,len(ram),char,flush=True)
        if i and i%4000==0:
            print("mirror relations",i,"rank",rank,flush=True)
    a,b,c,d,_=reduce_row(1<<index[19],0,0,0,0,basis)
    mirror=None if a|b else coefficients(d,c)
    print("mirror rank tested",rank,"prime columns",len(index),"19 triple",mirror is not None,flush=True)
    return ram,mirror


def verify(data,M):
    D=3*M
    rows=[(int(x),dict(f)) for x,f in data["relations"]]
    primes={p for _,f in rows for p in f}
    assert all(isprime(p) for p in primes)
    roots={p:split_root(D,p,1) if D%p else 0 for p in primes}
    signs=[signs_and_norm(x,f,D,roots) for x,f in rows]
    local=ramification_classes(M)
    checks={}
    for key in ("nonprimary_mirror_unit","mirror_19_in_triples"):
        witness=data[key]
        if witness is None:
            checks[key]=False
            continue
        vector={}
        u=(1,0)
        for i,e in witness:
            assert 0<=i<len(rows) and e in (1,2)
            x,_=rows[i]
            u=multiply(u,ring_power(nonsplit_factor(x,-D,3,3),e,D,27),D,27)
            for j,sgn in enumerate((1,-1)):
                for p,v in signs[i][j].items():
                    vector[p]=(vector.get(p,0)+e*v*sgn)%3
        expected={} if key=="nonprimary_mirror_unit" else {19:1}
        assert {p:v for p,v in vector.items() if v}==expected
        if key=="nonprimary_mirror_unit":
            assert local[u]!=0
            checks["unit_mod_27"]=u
            checks["ramification_class"]=local[u]
        checks[key]=True
    return checks


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--relations",nargs="+",type=Path)
    g.add_argument("--verify",type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    M,*_=inputs()
    if args.verify:
        data=json.loads(args.verify.read_text(encoding="utf-8"))
        assert json.loads(json.dumps(verify(data,M)))==data["checks"]
    else:
        if args.out is None:
            p.error("--relations needs --out")
        rows=relations_from(args.relations)
        ram,mirror=prove(rows,M)
        used=sorted({i for i,_ in ram or ()}|{i for i,_ in mirror or ()})
        index={i:j for j,i in enumerate(used)}
        data={"relations":[[str(rows[i][0]),sorted(rows[i][1].items())] for i in used],
              "nonprimary_mirror_unit":[[index[i],e] for i,e in ram] if ram else None,
              "mirror_19_in_triples":[[index[i],e] for i,e in mirror] if mirror else None}
        data["checks"]=verify(data,M)
        args.out.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    print(json.dumps(data["checks"]))


if __name__=="__main__":
    main()
