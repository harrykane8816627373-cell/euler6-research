"""A genus-four cover of a conic that recovers both sextic scales."""
from fractions import Fraction
from collections import Counter
from itertools import product
from math import gcd,lcm,prod

from sympy import integer_nthroot, primerange

from audit_moving_sixth_pairs import conic_seed
from audit_square_shape_cubics import mordell_rank
from search_elliptic_quadruples import certify_candidate
from search_ternary_cubic_lattices import refine
from search_transposed_sextic import rectangle_lines
from sieve_gaussian_ratio_lattices import gauss_reduce
from verify_joint_residuals import valuation_unit
from verify_k3_exact import checked_factorization


def forms(p,q,origin):
    u,v,w=origin
    return ((-p*u,-2*q*v,q*u),(p*v,-2*p*u,-q*v),(p*w,0,q*w))


def evaluate(form,r,s):
    a,b,c=form
    return (a*r+b*s)*r+c*s*s


def primitive_origin(gp,p,q,k):
    u,v=conic_seed(gp,k,p,q)
    w=lcm(u.denominator,v.denominator)
    return int(u*w),int(v*w),w


def recover(values,support):
    # The only primes that can appear in two nonzero forms are in support.
    if not all(values):
        return None
    a,b,c=map(abs,values)
    g=gcd(a,b,c)
    a,b,c=a//g,b//g,c//g
    for ell in support:
        orders=[valuation_unit(t,ell)[0]%3 for t in (a,b,c)]
        if len(set(orders))!=1:
            return None
    _,cube=integer_nthroot(a*b*c,3)
    if not cube:
        return None
    roots=[integer_nthroot(n,3) for n in (a,b,c)]
    assert all(ok for _,ok in roots)
    x,y,z=(int(r) for r,_ in roots)
    return Fraction(x,z),Fraction(y,z)


def local_lines(coeffs,p):
    exponent=(p-1)//3
    def state(r,s):
        values=[evaluate(f,r,s)%p for f in coeffs]
        characters={pow(v,exponent,p) for v in values if v}
        if len(characters)>1:
            return None
        zeros=[i for i,v in enumerate(values) if not v]
        assert len(zeros)<=1
        return zeros
    for direction in range(-1,p):
        infinity=direction<0
        r,s=(1,0) if infinity else (direction,1)
        zeros=state(r,s)
        if zeros is None:
            continue
        i,j=(1,0) if infinity else (0,1)
        if not zeros:
            yield p,i,j,0 if infinity else direction
            continue
        form=coeffs[zeros[0]]
        a,b,c=form[::-1] if infinity else form
        t=0 if infinity else direction
        deriv=pow(2*a*t+b,-1,p)
        modulus=p
        for _ in range(2):
            t-=modulus*(((a*t+b)*t+c)//modulus*deriv%p)
            modulus*=p
            t%=modulus
        assert ((a*t+b)*t+c)%modulus==0
        yield modulus,i,j,t


def selector(coeffs,bad,budget,cap):
    choices=[]
    checks=[]
    for p in primerange(7,420):
        if p%3!=1 or bad%p==0:
            continue
        rows=tuple(local_lines(coeffs,p))
        if not rows:
            return [rows],checks,[p]
        density=sum(Fraction(p,m*(p+1)) for m,_,_,_ in rows)
        choices.append((density,p,rows))
        checks.append((p,set(rows)))
    lattices=1
    chosen=[]
    primes=[]
    for _,p,rows in sorted(choices):
        if len(rows)*lattices>cap:
            continue
        lattices*=len(rows)
        chosen.append(rows)
        primes.append(p)
        if len(chosen)==budget:
            break
    return chosen,checks,primes


def verify_controls():
    # Same conic construction with a real point of denominator 7.
    p,q=65,793
    x,y,z=2,3,7
    k=p*x**6+q*y**6
    p*=z**6
    q*=z**6
    base=(-x**3,-y**3,z**3)
    coeffs=forms(p,q,base)
    support=checked_factorization(2*p*q*k*base[2])
    # Origin and its sign changes occur among the conic directions.
    assert recover(tuple(evaluate(f,0,1) for f in coeffs),support)==(Fraction(x,z),Fraction(y,z))
    for ell in (13,19,31):
        if (2*p*q*k*base[2])%ell:
            keep=list(local_lines(coeffs,ell))
            assert any(t==0 and i==0 for m,i,j,t in keep)
    # Product is a cube, but the finite support condition matters.
    values=tuple(evaluate(f,0,1) for f in forms(1,1,(2,4,1)))
    assert values==(2,-4,1) and recover(values,[2,5]) is None
    for a,b,c in ((p,q,-k),(q,p,-k),(-k,q,p)):
        origin={p: x**3,q: y**3,-k:z**3}
        U,V,W=(Fraction(origin[n],origin[c]) for n in (a,b,c))
        T=Fraction(x*y*z,origin[c])
        X=T*T/V
        Y=2*b*V+a*X**3
        assert a*U*U+b*V*V+c==0 and T**3==U*V
        assert Y*Y==a*a*X**6-4*b*c


def elliptic_quotients(row,gp,timeout):
    p,q,k=(row[x] for x in ("P","Q","K"))
    readings=[]
    for a,b,c in ((p,q,-k),(q,p,-k),(-k,q,p)):
        # With W=1 and x=T^2/V, the quotient is
        # y^2=a^2*x^6-4*b*c. Its first elliptic map has positive x.
        f=Counter({2:2})
        for n,e in ((a,4),(b,1),(c,1)):
            f.update({l:e*j for l,j in checked_factorization(abs(n)).items()})
        n=prod(l**(e%6) for l,e in f.items())
        if b*c>0:
            n=-n
        reading=mordell_rank(gp,n,timeout)
        closed=(reading.get("rank")==[0,0] and
                all(Fraction(x)<=0 for x,_ in reading["torsion_points"]))
        readings.append({"a":a,"b":b,"c":c,"constant":str(n),**reading,
                         "excludes_positive_x":closed})
        if closed:
            break
    return readings


def search(fiber,gp,cap,budget,lattices):
    p,q,k=(fiber[x] for x in ("P","Q","K"))
    origin=primitive_origin(gp,p,q,k)
    bad=2*p*q*k*origin[2]
    # Coefficient factors were already certified. Avoid factoring the big product.
    support=sorted(set().union(*(checked_factorization(z) for z in (2,p,q,k,origin[2]))))
    coeffs=forms(p,q,origin)
    chosen,checks,selected=selector(coeffs,bad,budget,lattices)
    rest=[]
    for ell,rows in checks:
        if ell in selected:
            continue
        mf={i:{m:set() for m in (ell,ell**3)} for i in (0,1)}
        for m,i,_,t in rows:
            mf[i][m].add(t)
        rest.append((ell,mf))
    # Explicitly keep coordinate-zero slopes. Integer normalization uses abs().
    trials={(0,1),(1,0)}
    retained=0
    candidates=[]
    for line_choices in product(*chosen):
        basis=[(1,0),(0,1)]
        for m,i,j,t in line_choices:
            basis=refine(basis,m,i,j,t)
        for sign in (1,-1):
            u,v=gauss_reduce(*(tuple((sign*i,j)) for i,j in basis))
            for a,b,da,db,N in rectangle_lines(u,v,cap,cap):
                for h in range(N):
                    r,s=sign*(a+h*da),b+h*db
                    if gcd(r,s)!=1:
                        continue
                    retained+=1
                    if any(not any(coords[i]%m==t*coords[1-i]%m
                                       for i,groups in chart.items() for m,residues in groups.items() for t in residues)
                           for ell,chart in rest for coords in ((r,s),)):
                        continue
                    trials.add((r,s))
    for r,s in sorted(trials):
        values=tuple(evaluate(f,r,s) for f in coeffs)
        a,b,c=values
        assert p*a*a+q*b*b==k*c*c
        scale=recover(values,support)
        if scale is not None:
            x,y=scale
            f,e=fiber["F"],fiber["A"]
            (l1,l2),(r1,r2)=fiber["pairs"]
            candidates.append({"slope":[r,s],"scales":[str(x),str(y)],
                               "six_tuple":certify_candidate((f,e,l1*x,l2*x),(r1*y,r2*y))})
    return {"origin":origin,"forms":coeffs,"support":support,"slope_height":cap,
            "CRT_places":[[p,len(group)] for p,group in zip(selected,chosen)],
            "lattice_primitive_vectors":retained,"exact_tests":len(trials),"counterexamples":candidates}
