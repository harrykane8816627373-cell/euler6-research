#!/usr/bin/env python3
"""Add projective residue lines to the split-prime lattices, then search them."""

import argparse
import json
import subprocess
from math import gcd, prod
from pathlib import Path

from sympy import primerange

from kq_local_points import InsufficientPrecision
from search_gaussian_multisection import witness_seed
from search_gaussian_valuation_lattices import combined_roots, constraints, lifted_roots, row_signature
from sieve_gaussian_ratio_lattices import (
    determinant, dot, gauss_reduce, integer_signature, reduce_basis, unit_class,
)


def residue_table(p, key):
    exponent, character = key
    values = [pow(r,6,p) for r in range(p)]
    characters = [0]+[unit_class(r,p) for r in range(1,p)]
    digits = []
    for x in range(p):
        for y in range(p):
            if not (x or y):
                keep = False
            elif p==2:
                keep = (exponent==1 and character in (1,5)) if x==y else key==(0,1)
            elif p==3:
                keep = key==(0,int(bool(x))+int(bool(y)))
            else:
                value = (values[x]+values[y]) % p
                if value:
                    keep = exponent==0 and characters[value]==character
                else:
                    # A split-prime zero may belong to a deeper cancellation branch.
                    keep = p%4==1
            digits.append("1" if keep else "0")
    return "".join(digits)


def projective_lines(p, table):
    lines = [(r,1) for r in range(p) if table[r*p+1]=="1"]
    if table[p]=="1":
        lines.append((1,0))
    return lines


def intersect_line(basis, p, direction):
    a,b = basis
    r,s = direction
    alpha = (s*a[0]-r*a[1]) % p
    beta = (s*b[0]-r*b[1]) % p
    if beta:
        step = (-alpha*pow(beta,-1,p))%p
        new = (a[0]+step*b[0],a[1]+step*b[1]),(p*b[0],p*b[1])
    else:
        if not alpha:
            raise ValueError("projective prime already divides the lattice determinant")
        new = (p*a[0],p*a[1]),b
    pair = gauss_reduce(*new)
    if determinant(*pair)!=p*determinant(*basis) or any((s*x-r*y)%p for x,y in pair):
        raise ArithmeticError("invalid lattice intersection")
    return pair


def build_bases(selected, tables, primes, max_bases, height):
    modulus, roots = combined_roots(selected)
    base_count = prod(len(roots) for _,roots in selected.values())
    count = base_count
    stages = []
    for p in primes:
        if p not in tables or modulus%p==0:
            continue
        lines = projective_lines(p,tables[p])
        if count*len(lines)>max_bases:
            continue
        stages.append((p,lines))
        count *= len(lines)
    bases = [reduce_basis(modulus,root) for root in roots]
    for p,lines in stages:
        bases = [intersect_line(basis,p,line) for basis in bases for line in lines]
    assert len(bases)==count
    threshold = 2*height*height
    active = [(a,b) for a,b in bases if dot(a,a)<=threshold]
    if any(abs(value)>=2**62 for basis in active for vector in basis for value in vector):
        raise ArithmeticError("active basis exceeds the integer range of the native enumerator")
    return modulus,base_count,[(p,len(lines)) for p,lines in stages],count,active


def native_run(binary, height, bases, tables, workers):
    lines = [f"{height} {len(bases)} {len(tables)} {workers}"]
    lines.extend(f"{a[0]} {a[1]} {b[0]} {b[1]}" for a,b in bases)
    lines.extend(f"{p} {table}" for p,table in tables.items())
    run = subprocess.run([str(binary.resolve())],input="\n".join(lines)+"\n",
                         capture_output=True,text=True,check=True)
    header,*pairs = run.stdout.splitlines()
    geometric, modular, count = map(int,header.split())
    primitive = sorted(tuple(map(int,line.split())) for line in pairs)
    if len(primitive)!=count or len(set(primitive))!=count:
        raise ArithmeticError("unexpected duplicate primitive vector across projective lattices")
    return geometric,modular,primitive


def controls(binary):
    for p in (2,3,5,7,13,19,31):
        lines = [(r,1) for r in range(p)]+[(1,0)]
        for r,s in lines:
            key = integer_signature(r**6+s**6,p)
            table = residue_table(p,key)
            assert (r,s) in projective_lines(p,table)
            for t in range(1,p):
                assert table[p*(r*t%p)+s*t%p]=="1"
    # The positive denominator control is (117/5)^6+(44/5)^6.
    selected = {5:lifted_roots(5,6)}
    N = 117**6+44**6
    keys = {p:integer_signature(N,p) for p in (2,3,7,13,19,31)}
    tables = {p:residue_table(p,key) for p,key in keys.items()}
    modulus,_,_,_,bases = build_bases(selected,tables,(2,3,7,19),5000,150)
    _,_,observed = native_run(binary,150,bases,tables,2)
    expected = [(x,y) for x in range(2,151) for y in range(1,x)
                if gcd(x,y)==1 and (x**6+y**6)%modulus==0
                and all(table[p*(x%p)+y%p]=="1" for p,table in tables.items())]
    assert (117,44) in observed and observed==expected

    # A dense toy lattice checks off-axis, negative coefficient and interval cases.
    bases = [reduce_basis(19,r) for r in (0,3,8,13)]
    geometric,modular,observed = native_run(binary,65,bases,{},2)
    expected = [(x,y) for x in range(2,66) for y in range(1,x) if gcd(x,y)==1
                and any((x-r*y)%19==0 for r in (0,3,8,13))]
    assert observed==expected
    exact_visits = sum((x-r*y)%19==0 for x in range(2,66) for y in range(1,x)
                       for r in (0,3,8,13))
    assert geometric==modular==exact_visits


def search(row, height, binary, workers, primes, max_bases):
    old,P = witness_seed()
    selected,split_targets,exponents = constraints(row,max_bases,True)
    if not exponents:
        raise ArithmeticError("this search requires a cancellation prime to exclude the equal ratio")
    keys = dict(split_targets)
    unreadable = []
    for p in primerange(2,400):
        try:
            v,u = row_signature(old,P,row,p)
        except InsufficientPrecision:
            unreadable.append(p)
            continue
        keys[p] = (v%6,unit_class(u,p))
    tables = {p:residue_table(p,keys[p]) for p in keys if p<400}
    modulus,base_count,stages,count,bases = build_bases(selected,tables,primes,max_bases,height)
    order = sorted(tables,key=lambda p:tables[p].count("1")/len(tables[p]))
    ordered_tables = {p:tables[p] for p in order}
    geometric,modular,primitive = native_run(binary,height,bases,ordered_tables,workers)
    survivors = [[x,y] for x,y in primitive
                 if all(integer_signature(x**6+y**6,p)==key for p,key in keys.items())]
    return {"indices":row["indices"],"height":height,"forced_modulus":modulus,
            "forced_lattice_count":base_count,"projective_primes_and_line_counts":stages,
            "lattice_count":count,"active_lattices":len(bases),"geometric_vectors":geometric,
            "finite_table_passes":modular,"primitive_finite_table_survivors":primitive,
            "exact_signature_survivors":survivors,"unreadable_signature_primes":unreadable}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("binary",type=Path)
    parser.add_argument("--target",nargs=4,type=int,action="append",required=True,metavar=("J","K","L","HEIGHT"))
    parser.add_argument("--workers",type=int,default=10)
    parser.add_argument("--projective-primes",nargs="+",type=int,default=[2,3,7,19,31,43])
    parser.add_argument("--max-bases",type=int,default=450000)
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    if args.workers<1 or args.max_bases<1 or any(not 2<=r[3]<=10**12 for r in args.target):
        parser.error("require positive worker and lattice limits and heights from 2 to 10^12")
    controls(args.binary)
    source = json.loads(args.source.read_text(encoding="utf-8"))
    rows = {tuple(x["indices"]):x for x in source["witnesses"]}
    results = []
    for *indices,height in args.target:
        row = rows.get(tuple(indices))
        if row is None:
            parser.error(f"{indices} absent from the valuation source")
        result = search(row,height,args.binary,args.workers,args.projective_primes,args.max_bases)
        results.append(result)
        print(json.dumps(result),flush=True)
    if args.json:
        document = {"workers":args.workers,"max_bases":args.max_bases,
                    "split_prime_bound":source["prime_bound"],"witnesses":results}
        args.json.write_text(json.dumps(document,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
