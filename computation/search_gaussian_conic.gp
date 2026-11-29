\\ Find first-layer rational points through a conic parametrization and reduced quartic.
default(factor_proven,1);
require(ok,msg)=if(!ok,error(msg));

hom(P,u,v,n)=sum(i=0,n,polcoef(P,i)*u^i*v^(n-i));

back(P,m)={
  my(u=P[1],v=P[2],A=m[2],a=A*[u,v]~);
  [a[1],a[2],m[1]*P[3]+hom(m[3],u,v,2)]
};

quartic_search(q,bound)={
  my(l=6*q/(1+6*q^2),n=numerator(l),d=denominator(l),
     M=[2*d,3*n,0;3*n,-2*d,0;0,0,-6*d],P=qfsolve(M),old,m1,m2);
  require(type(P)!="t_INT","no rational conic point");
  my(forms=qfparam(M,P)*['x^2,'x,1]~,pol=forms[3]^2-2*l*forms[1]*forms[2],
     scale=denominator(pol),F=scale^2*pol);
  require(denominator(F)==1,"integral quartic");
  my(C=hyperellminimalmodel(F,&m1),D=hyperellred(C,&m2),points=List(),
     rr,Q2=polcoef(D[2],2),T=4*polcoef(D[1],4)+Q2^2);
  foreach(hyperellratpoints(D,bound),p,
    my(v=denominator(p[1]));
    listput(points,[numerator(p[1]),v,p[2]*v^2]);
  );
  if(ispower(T,2,&rr),
    listput(points,[1,0,(-Q2+rr)/2]);
    if(rr,listput(points,[1,0,(-Q2-rr)/2]));
  );
  my(coords=List());
  foreach(points,p,
    old=back(back(p,m2),m1);
    my(u=old[1],v=old[2],f=hom(forms[1],u,v,2),a=hom(forms[2],u,v,2),
       r=hom(forms[3],u,v,2),s=old[3]/scale);
    require(3*(r^2+s^2)==2*(f^2-a^2) && r^2-s^2==2*l*f*a,"inverse map validation");
    if(f*a*r*s,listput(coords,apply(x->simplify(abs(x)),[a/f,r/f,s/f])));
  );
  [Set(Vec(coords)),#digits(vecmax(apply(abs,Vec(F)))),#digits(vecmax(apply(abs,Vec(D[1]))))]
};

verify()={
  my(test=quartic_search(-2,100000));
  require(setsearch(test[1],[1/2,1/10,7/10]),"positive first-layer control");
  print("Positive control: ",#test[1]," first-layer points in reduced chart.");
  foreach([216000/6235397,288576/11176655,50112/11882549,6129/15059072],q,
    my(r=quartic_search(q,100000));
    print([q,#r[1],r[2],r[3]]);
    if(#r[1],print("Verified first-layer points: ",r[1]));
  );
};
iferr(verify(),e,print(e);quit(1));
quit(0);
