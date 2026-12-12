"""Intersect real and imaginary quadratic sixth-power descents on compact joins."""

import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import primerange, sqrt_mod

from audit_elliptic_residuals import pari
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join


DATA=Path(__file__).with_name("data")
ANCHOR_PROGRAM=r"""
redpow(B,I,n)={
  my(A=idealhnf(B,1));
  while(n,if(n%2,A=idealred(B,idealmul(B,A,I)));n=n\2;
           if(n,I=idealred(B,idealmul(B,I,I))));
  A
};
genprod(B,G,e)={
  my(A=idealhnf(B,1));
  for(i=1,#G,if(e[i],A=idealred(B,idealmul(B,A,redpow(B,G[i],e[i])))));
  A
};
notprincipal(B,I,M)={
  my(H=idealred(B,I),n=idealnorm(B,H));
  if(n<=1 || n>=M || denominator(H)!=1 || content(H)!=1,error("no reduced ideal witness"));
  [n,H[1,2]]
};
subgroup_orders(B,M,d,F)={
  my(fs=factor(prod(i=1,#d,d[i]))[,1],T=List());
  if(B.zk!=[1,x],error("unexpected integer basis"));
  for(i=1,#d,if(idealnorm(B,redpow(B,F[i],d[i]))!=1,error("invalid group relation")));
  for(i=1,#fs,my(p=fs[i],idx=select(j->d[j]%p==0,[1..#d]),H=vector(#idx,j,redpow(B,F[idx[j]],d[idx[j]]/p)),w=List());
    if(#idx==1,
      listput(w,notprincipal(B,H[1],M)),
      forvec(e=vector(#idx,j,[0,p-1]),
        my(j=1);while(j<=#e && !e[j],j++);
        if(j<=#e && e[j]==1,listput(w,notprincipal(B,genprod(B,H,e),M)));
      )
    );
    listput(T,[p,#idx,Vec(w)]);
  );
  Vec(T)
};
group_orders(B,M)=subgroup_orders(B,M,B.cyc,B.gen);
anchors(M,S,E)={
  my(B=bnfinit(x^2+M,1),d=B.cyc,F=B.gen,P=vector(#S,i,idealprimedec(B,S[i])),
      V=vector(#S,i,bnfisprincipal(B,P[i][1],0)), opts=vector(#S,i,[1,2]),
      L=vector(#d,j,[0,gcd(d[j],6)-1]));
  if(sum(i=1,#P,#P[i]!=2),error("anchor prime did not split"));
  for(i=1,#P,my(J=idealmul(B,P[i][1],idealinv(B,genprod(B,F,Vec(V[i])))));
    if(idealnorm(B,idealred(B,J))!=1,error("prime class relation failed")));
  print([d,vector(#V,i,Vec(V[i])),group_orders(B,M)]);
  forvec(s=opts,
    my(v=vector(#d,j,sum(i=1,#S,E[i]*(3-2*s[i])*V[i][j])),
      A,I,J,G,gamma,nB,k0);
    if(sum(j=1,#d,v[j]%gcd(6,d[j]))==0,
      A=idealhnf(B,1);
      for(i=1,#S,A=idealmul(B,A,idealpow(B,P[i][s[i]],E[i])));
      k0=vector(#d,j,my(w=gcd(6,d[j]),h=d[j]/w);if(h==1,0,lift(Mod(-v[j]/w,h)/Mod(6/w,h))));
      forvec(k=L,
        I=idealhnf(B,1);
        for(j=1,#d,I=idealred(B,idealmul(B,I,redpow(B,F[j],k0[j]+k[j]*d[j]/gcd(d[j],6)))));
        J=idealmul(B,A,idealpow(B,I,6));
        G=bnfisprincipal(B,J,3);
        if(sum(j=1,#d,abs(G[1][j]))!=0,error("anchor ideal is not principal"));
        gamma=lift(nfbasistoalg(B,G[2]));
        if(idealhnf(B,gamma)!=idealhnf(B,J),error("principal generator verification failed"));
        nB=idealnorm(B,I);
        print([s,k,[Str(polcoef(gamma,0)),Str(polcoef(gamma,1))],Str(nB)]);
      )
    )
  )
};
"""


def compact_rows():
    src=json.loads((DATA/"compact_sqrt3_joins.json").read_text(encoding="utf-8"))
    return src["unobstructed_joins"]


def cert_class_group(gp,M,timeout):
    if timeout==0:
        return {"status":"not_run"}
    code=f"setrand(1);B=bnfinit(x^2+{M},1);print([B.cyc,bnfcertify(B)]);quit(0);\n"
    try:
        invariants,certified=json.loads(pari(gp,code,stack=550_000_000,timeout=timeout))
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError):
        return {"status":"pari_error"}
    return {"status":"certified" if certified==1 else "uncertified","invariants":invariants}


def imaginary_anchors(gp,M,kfac,support=()):
    primes=[3,*sorted(kfac)]
    orders=[1,*(2*kfac[p] for p in primes[1:])]
    command=("default(factor_proven,1);setrand(1);\n"+ANCHOR_PROGRAM
             +f"\nS={sorted(set(primes)|set(support))};"
             +"for(i=1,#S,if(!isprime(S[i]),error(\"invalid prime support\")));"
             +f"anchors({M},{primes},{orders});quit(0);\n")
    output=pari(gp,command,stack=400_000_000,timeout=75).splitlines()
    inv,readouts,witnesses=json.loads(output[0])
    for p,dimension,rows in witnesses:
        assert len(rows)==(p**dimension-1)//(p-1)
        assert all(1<n<M for n,_ in rows)
    expected=set()
    for signs in product((1,2),repeat=len(primes)):
        v=(sum((3-2*s)*e*r[j] for s,e,r in zip(signs,orders,readouts))
           for j in range(len(inv)))
        if all(a%gcd(d,6)==0 for a,d in zip(v,inv)):
            expected.add(signs)
    all_roots=prod(gcd(d,6) for d in inv)
    actual=set()
    result=[]
    for line in output[1:]:
        signs,k,a,norm=json.loads(line)
        pair=tuple(map(Fraction,a))
        n=Fraction(norm)
        assert pair[0]**2+M*pair[1]**2==prod(p**e for p,e in zip(primes,orders))*n**6
        tag=(tuple(signs),tuple(k))
        assert tag not in actual and tag[0] in expected
        actual.add(tag)
        result.append((tag,pair,n))
    assert len(result)==len(expected)*all_roots
    return inv,witnesses,primes,len(expected),result


def multiply(a,b,radical,prime):
    return ((a[0]*b[0]+radical*a[1]*b[1])%prime,(a[0]*b[1]+a[1]*b[0])%prime)


@cache
def rays(radical,p,modulus):
    rows=[]
    for x,y in [(1,t) for t in range(modulus)]+[(t,1) for t in range(0,modulus,p)]:
        w=x,y
        w2=multiply(w,w,radical,modulus)
        w3=multiply(w2,w,radical,modulus)
        rows.append((multiply(w3,w3,radical,modulus),pow(x*x-radical*y*y,3,modulus)))
    return tuple(rows)


def norm_image(g,radical,p,scale_norm,scale_coord,is_real,modulus=None,all_units=False):
    modulus=modulus or p
    cube={pow(x,3,modulus) for x in range(modulus)}
    a,b=(t.numerator*pow(t.denominator,-1,modulus)%modulus for t in map(Fraction,g))
    out=set()
    for v,ns in rays(radical%modulus,p,modulus):
        c,w=multiply((a,b),v,radical,modulus)
        w=w*scale_coord%modulus
        if c not in cube or w not in cube:
            continue
        n=scale_norm*ns%modulus
        if not (c%p or w%p or n%p) or all_units and not (c%p and w%p and n%p):
            continue
        for s in (1,-1):
            z=(c,s*n%modulus,w) if is_real else (c,w,s*n%modulus)
            inv=pow(next(t for t in z if t%p),-1,modulus)
            out.add(tuple(t*inv%modulus for t in z))
    return out


def strip(n,p):
    k=0
    while n%p==0:
        n//=p
        k+=1
    return k


def imag_product(a,b,M):
    return a[0]*b[0]-M*a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def imag_power(a,k,M):
    out=(1,0)
    while k:
        if k%2:
            out=imag_product(out,a,M)
        a=imag_product(a,a,M)
        k//=2
    return out


def remove_ideal_support(g,nB,M,p):
    """Change the imaginary generator by a local sixth power so the root ideal is a unit."""
    if (nB.numerator*nB.denominator)%p and all(t.denominator%p for t in g):
        return g,nB
    if not nB.denominator%p or any(t.denominator%p==0 for t in g):
        # No such chart in the compact data; leave a failed normalization unsieved.
        return None
    degree=strip(nB.numerator,p)
    if M%p==0:
        theta=imag_power((0,1),degree,M)
    elif pow(-M,(p-1)//2,p)==p-1:
        assert degree%2==0
        theta=p**(degree//2),0
    else:
        # The anchor contributes at most four additional valuation steps at p | K.
        modulus=p**(6*degree+5)
        r=int(sqrt_mod(-M,modulus))
        mod=lambda x:x.numerator*pow(x.denominator,-1,modulus)%modulus
        a,b=map(mod,g)
        values=((a+b*r)%modulus,(a-b*r)%modulus)
        assert all(values)
        m,n=(strip(t,p)//6 for t in values)
        assert m+n==degree
        t=r%(p*p)
        theta=imag_product(imag_power((p-t,1),m,M),imag_power((p+t,1),n,M),M)
    norm=theta[0]**2+M*theta[1]**2
    inv=(Fraction(theta[0],norm),Fraction(-theta[1],norm))
    result=imag_product(g,imag_power(inv,6,M),M)
    norm_ideal=nB/norm
    assert all(t.denominator%p for t in result) and (norm_ideal.numerator*norm_ideal.denominator)%p
    return result,norm_ideal


def joint_sieve(gammas,images,M,K,places):
    """Use normalized representatives at every available prime."""
    excluded=Counter()
    unmatched=0
    records=[]
    real={m:[norm_image(r["g"],3,p,1,pow(K,-1,m),True,m,p<=3) for r in images] for p,m in places}
    for label,gn,nB in gammas:
        possible=set(range(len(images)))
        bad=[]
        normalized={}
        for p,m in places:
            if p not in normalized:
                normalized[p]=remove_ideal_support(gn,nB,M,p)
            if normalized[p] is None:
                continue
            local_g,local_n=normalized[p]
            n=local_n.numerator*pow(local_n.denominator,-1,m)%m
            im=norm_image(local_g,-M,p,pow(n,3,m),1,False,m,p<=3)
            old=possible
            possible={j for j in possible if im & real[m][j]}
            rejected=old-possible
            if rejected:
                excluded[m]+=len(rejected)
                bad.append([m,sorted(rejected)])
            if not possible:
                break
        unmatched+=len(possible)
        records.append({"orientation":label[0],"ideal_root":label[1],"generator":list(map(str,gn)),
                        "ideal_norm":str(nB),"obstructions":bad,"surviving_real_classes":sorted(possible)})
    return dict(sorted(excluded.items())),unmatched,records


def controls(gp):
    # (1,1,1) is a positive point of c^6+2s^6=3z^6.
    # Real gamma=1+sqrt(3), imaginary gamma=1+sqrt(-2).
    for p in (5,7,13,19,31,37):
        R=norm_image((1,1),3,p,1,1,True)
        I=norm_image((1,1),-2,p,1,1,False)
        assert (1,1,1) in R & I
        # At the pole chart beta is still a legal nonzero ring residue.
        assert all(any(t) and next(u for u in t if u)==1 for t in R|I)
    # Genuine weighted solution with denominator 7, from the upstream real descent.
    P,K,c,s,z=1275021037,85,1,1,7
    M=2*P
    assert c**6+M*s**6==3*K*K*z**6
    kf={5:1,17:1}
    real=sieve_sqrt3_multiprime_join(M,{P:1},K,kf)["survivors"]
    _,_,_,_,imaginary=imaginary_anchors(gp,M,kf)
    places=[(2,32),(3,81),*((p,p) for p in primerange(7,100) if M*K%p),(7,343),(13,169)]
    _,survivors,_=joint_sieve(imaginary,real,M,K,places)
    assert survivors>0
    return {"c":c,"s":s,"z":z,"M":str(M),"K":K,"joint_classes":survivors}


def count_certificate(exe,M,inv,threads):
    result=subprocess.run([str(exe.resolve()),str(M),str(threads)],capture_output=True,text=True,check=True)
    data=json.loads(result.stdout)
    assert data["M"]==M and data["class_number"]==prod(inv)
    return {"status":"certified_by_reduced_forms",**data}


def run_case(gp,row,prime_limit,certify_timeout,counter,threads,full):
    M=int(row["seed"]["M"])
    K=int(row["target"]["K"])
    tag=[row["target"][k] for k in ("m","n")]
    mf={int(p):e for p,e in row["seed"]["M_odd_factors"].items()}
    kf={int(p):e for p,e in row["target"]["kfac"].items()}
    assert all(e==1 for e in mf.values()) and gcd(6*M,K)==1
    assert M==2*prod(mf) and M%8==2 and M%9==2
    assert K==prod(p**e for p,e in kf.items()) and all(e in (1,2) for e in kf.values())
    real=sieve_sqrt3_multiprime_join(M,mf,K,kf,tuple(p for p in primerange(5,200) if p%3==1))["survivors"]
    inv,witnesses,ps,orients,ig=imaginary_anchors(gp,M,kf,mf)
    primes=tuple(p for p in primerange(5,prime_limit+1) if M*K%p)
    places=[(2,32),(3,81),*((p,p) for p in primes)]
    places.extend((p,p**(3 if p<10 else 2)) for p in (5,7,13,19,31,37) if p in primes)
    votes,survivors,detail=joint_sieve(ig,real,M,K,places)
    assert sum(votes.values())+survivors==len(ig)*len(real)
    certainty=count_certificate(counter,M,inv,threads) if counter else cert_class_group(gp,M,certify_timeout)
    if certainty["status"]=="certified":
        assert certainty["invariants"]==inv
    closed=survivors==0 and certainty["status"] in ("certified","certified_by_reduced_forms")
    digest=sha256(json.dumps(detail,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    return {"tag":tag,"M":str(M),"K":str(K),"class_group_invariants":inv,"class_group_check":certainty,
            "reduced_ideal_witnesses":witnesses,"real_classes":real,"imaginary_anchor_primes":ps,"imaginary_orientations":orients,
            "imaginary_classes":len(ig),"joint_obstructions":votes,"surviving_joint_classes":survivors,
            "excluded_all_heights":closed,"imaginary_certificates_sha256":digest,
            "imaginary_certificates":detail if full else [r for r in detail if r["surviving_real_classes"]][:12]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--row",type=int,choices=range(4))
    parser.add_argument("--prime-limit",type=int,default=421)
    parser.add_argument("--certify-timeout",type=float,default=0)
    parser.add_argument("--class-counter",type=Path,help="certify via the reduced-form counter")
    parser.add_argument("--threads",type=int,default=8)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.prime_limit<5 or args.certify_timeout<0 or args.threads<1:
        parser.error("use valid prime and time bounds")
    control=controls(args.gp)
    rows=compact_rows()
    if args.row is not None:
        rows=[rows[args.row]]
    result=[]
    for row in rows:
        r=run_case(args.gp,row,args.prime_limit,args.certify_timeout,args.class_counter,args.threads,args.full)
        result.append(r)
        print(r["tag"],r["imaginary_orientations"],r["imaginary_classes"],r["surviving_joint_classes"],
              r["class_group_check"],flush=True)
    args.out.write_text(json.dumps({"prime_limit":args.prime_limit,"positive_control":control,"rows":result},indent=2)+"\n",
                        encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
