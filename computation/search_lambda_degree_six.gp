\\ Search rational degree-six multisections for i:j=2:1.
\\ Run with gp -q -f computation/search_lambda_degree_six.gp.
default(factor_proven,1);
K=9986; k0=195;
alpha=Mod('a,'a^6+K);
nf=nfinit('a^6+K);
require(ok,msg)=if(!ok,error(msg));

\\ A homogeneous quartic can lose degree in the affine chart modulo p.
\\ Count the lost degrees as linear factors at infinity, with multiplicity.
quartic_blocks(F,p)={
  my(f=Mod(1,p)*F, N=[0,0,0,0], M, d);
  if(!f,return(1));
  N[1]=24-poldegree(f);
  M=factormod(f,p);
  for(i=1,matsize(M)[1],d=poldegree(M[i,1]);if(d>4,return(0));N[d]+=M[i,2]);
  N[1]>=N[3] && (N[2]%2==0 || N[1]-N[3]>=2)
};

exact_quartics(F)={
  my(M=nffactor(nf,F));
  if(matsize(M)[1]!=6,return([]));
  if(!vecmin(vector(6,i,M[i,2]==1 && poldegree(M[i,1])==4)),return([]));
  Vec(M[,1])
};

linear_factors(F)={
  my(M=nffactor(nf,F));
  select(h->poldegree(h)==1,Vec(M[,1]))
};

\\ Solve for a multiplier c in Q(alpha) with c*h in Q[x]+alpha*Q[x].
span_forms(h)={
  my(n=poldegree(h),eq=matrix(4*(n+1),6,i,j,
     polcoef(lift(alpha^(j-1)*polcoef(h,(i-1)\4)),2+(i-1)%4,'a)),
     ker=matker(eq),w, c);
  if(#ker!=1,return([]));
  c=sum(j=1,6,ker[j,1]*alpha^(j-1));
  w=vector(n+1,i,lift(c*polcoef(h,i-1)));
  [sum(i=1,n+1,polcoef(w[i],0,'a)*x^(i-1)),-sum(i=1,n+1,polcoef(w[i],1,'a)*x^(i-1))]
};

find_forms(P,Q,T,U,F,H,L,R)={
  my(target=9/16*F*H*L^2*R^2,lp=if(T,[(1)],linear_factors(P)),
     lq=if(U,[(1)],linear_factors(Q)), pair, actual, ratio, scale);
  if(T,target/=pollead(P)^4);
  if(U,target/=pollead(Q)^4);
  F=exact_quartics(F);if(!#F,return([0,[]]));
  H=exact_quartics(H);if(!#H,return([0,[]]));
  foreach(F,f,foreach(H,h,foreach(lp,l,foreach(lq,r,
    pair=span_forms(f*h*(l*r)^2);
    if(#pair,
      actual=pair[1]^6+K*pair[2]^6;
      ratio=pollead(target)/pollead(actual);
      if(ratio*actual==target && ispower(ratio,6,&scale),return([1,scale*pair]));
    );
  ))));
  [1,[]]
};

validate_intersections(P,Q,g,A,B)={
  my(t,Z,u,z,F0,A0,v);
  for(s=0,50,
    if(!subst(P*Q*g*A*B,x,s),next);
    t=abs(subst(P,x,s)/subst(Q,x,s));if(t*t==k0,next);
    if(t*t<k0,t=k0/t);
    Z=abs(subst(A,x,s)/subst(g,x,s));u=abs(subst(B,x,s)/subst(g,x,s));z=Z/u;
    F0=(t+k0/t)/2;A0=(t-k0/t)/2;
    v=[A0/u,9,7,2*z,z,F0/u];v*=lcm(apply(denominator,v));v/=gcd(v);
    require(vecmin(v)>0 && sum(i=1,5,v[i]^6)==v[6]^6,"invalid exact reconstruction");
    print("EXACT INTEGER COUNTEREXAMPLE: ",v);return();
  );
  error("no non-boundary rational specialization");
};

probe(P,Q,p0,q0,primes)={
  my(F=3*P^4+9*k0^2*Q^4,H=3*P^4+k0^2*Q^4,r,g);
  if(poldegree(gcd(P,Q))>0,return(-2));
  foreach(primes,p,if(!quartic_blocks(F,p) || !quartic_blocks(H,p),return(-1)));
  r=find_forms(P,Q,p0!=0,q0!=0,F/3,H/3,if(p0,1,P),if(q0,1,Q));
  if(#r[2],g=if(p0,p0^2,P)*if(q0,q0^2,Q);validate_intersections(P,Q,g,r[2][1],r[2][2]);return(2));
  r[1]
};

control()={
  my(h=x^8-alpha, t=span_forms(h), f=lift(ffinit(5,5,'x)),
     factor_control=prod(j=1,6,x^4+[11,13,17,19,23,29][j]));
  require(#t && t[2]!=0 && t[1]/t[2]==x^8,"linear recovery control");
  require(!#span_forms(x^8+alpha*x+alpha^2),"linear exclusion control");
  require(#exact_quartics(factor_control)==6,"exact field-factor control");
  require(matsize(nffactor(nf,x^4+3*k0^2))[1]==1 &&
          matsize(nffactor(nf,x^4+k0^2/3))[1]==1,"quartic compositum control");
  require(quartic_blocks(x^20,5),"homogeneous positive control");
  require(!quartic_blocks(x^19*f,5),"factor-degree negative control");
};

main()={
  my(primes=select(p->p>3 && K%p && #polrootsmod(x^6+K,p),primes([5,101])),
     stats=matrix(2,5),res,base=x^6+K,tri,st=getwalltime());
  control();print("Degree-one reduction primes: ",primes);
  foreach([1,2,3,1/2,1/3],c,
    my(a=numerator(c),b=denominator(c));
    for(u=-4,4,for(v=-4,4,
      tri=x^2+u*x+v;
      res=probe(a*tri^3,b*base,tri,0,primes);stats[1,res+3]++;
    ));
    for(h=-5,5,if(!h,next);
      res=probe(a*base,b*((x+h)^6+K),0,0,primes);stats[2,res+3]++;
      res=probe(a*base,b*(x^6+K*(h*x+1)^6),0,0,primes);stats[2,res+3]++;
    );
  );
  print("Columns: degenerate, modular exclusion, number-field exclusion, no norm lift, exact lift");
  print("TC: ",stats[1,]);print("CC: ",stats[2,]);print("Time (ms): ",getwalltime()-st);
};

iferr(main(),e,print(e);quit(1));
quit(0);
