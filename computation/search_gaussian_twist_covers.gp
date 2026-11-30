\\ Bounded reduced two-cover search on the 7:2 quadratic twist and its dual.
default(factor_proven,1);
setrand(1);
require(ok,msg)=if(!ok,error(msg));

hom(P,u,v,n)=sum(i=0,n,polcoef(P,i)*u^i*v^(n-i));
back(P,M)={
  my(u=P[1],v=P[2],q=M[2]*[u,v]~);
  [q[1],q[2],M[1]*P[3]+hom(M[3],u,v,2)]
};

reduced_cover(R,map,E,bound)={
  my(m1,m2,C=hyperellminimalmodel(R,&m1),D=hyperellred(C,&m2),pts=List(),img=List(),
     h=polcoef(D[2],2),I=4*polcoef(D[1],4)+h*h,root);
  foreach(hyperellratpoints(D,bound),P,
    my(v=denominator(P[1])); listput(pts,[numerator(P[1]),v,P[2]*v*v]);
  );
  if(ispower(I,2,&root),
    listput(pts,[1,0,(-h+root)/2]);
    if(root,listput(pts,[1,0,(-h-root)/2]));
  );
  foreach(pts,P,
    my(old=back(back(P,m2),m1),Q);
    if(old[2] && old[3],
      Q=substvec(map,['x,'y],[old[1]/old[2],old[3]/old[2]^2]);
      require(ellisoncurve(E,Q),"cover map"); listput(img,Q);
    );
  );
  [#pts,Set(Vec(img))]
};

try_lift(P,n)={
  if(#P==1 || !P[2],return());
  my(W,X,d=7^6+2^6,k=27*d,C=25*d*d-24*14^6,B=144*C-2*k*k,Y,t,T,z,v);
  if(!ispower(n*n/abs(P[2]),3,&W),return());
  X=W*W*(1-P[1]/n);
  require(W^6-X^3==n,"inverse twist map");
  if(!X,return());
  Y=W^3+n/W^3;
  if(Y<=B/36 || !ispower((Y-B/36)/18^3,12,&t),return());
  T=18*t^3; z=abs(X/W)/(6*t*t);
  v=[(T+k/T)/2,abs((T-k/T)/2),3*(7^3+2^3),3*(7^3-2^3),21*z,6*z];
  v*=lcm(apply(denominator,v)); v/=gcd(v);
  require(vecmin(v)>0 && v[1]^6==sum(j=2,6,v[j]^6),"original sixth-power equation");
  print("EXACT INTEGER COUNTEREXAMPLE: ",v);
};

verify()={
  my(n=90901420383515381331355,E=ellinit([0,-3*n,0,3*n*n,0]),F=ellinit([0,6*n,0,-3*n*n,0]),
     test=ellinit([-25,4]),q=ell2cover(test)[1]);
  require(setsearch(reduced_cover(q[1],q[2],test,30)[2],[-109/25,686/125]),"positive control");
  for(side=1,2,
    my(curve=if(side==1,E,F),covers=ell2cover(curve));
    foreach(covers,c,
      my(result=reduced_cover(c[1],c[2],curve,100000));
      print([side,result[1],#result[2]]);
      foreach(result[2],P,
        if(side==1,try_lift(P,n),
          if(P[1],my(Q=[(P[2]/P[1])^2/4,P[2]*(1+3*n*n/P[1]^2)/8]);
            require(ellisoncurve(E,Q),"dual isogeny"); try_lift(Q,n)));
      );
    );
  );
};
iferr(verify(),e,print(e);quit(1));
quit(0);
