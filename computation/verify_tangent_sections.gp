require(ok,msg)=if(!ok,error(msg));
default(factor_proven,1);
verify_pairing()={
  my(d=Mod(28,31),F=ellinit([0,-d^2]),count=0);
  require(ellgroup(F)==[5,5],"two independent modulus-five directions");
  for(u=0,30,for(b=0,30,
    if(d*b^3!=u^6+1,next);
    require(u*b%31!=0,"boundary in the affine chart");
    my(P=[d*b,d*u^3],Q=[d*b/u^2,d/u^3]);
    require(ellweilpairing(F,P,Q,5)!=1,"dependent pair modulo 31");
    count++;
  ));
  require(count==36 && !ispower(1/d,3),"36 points and no point in the other chart");
};
verify_eisenstein()={
  my(w=ffgen(Mod(1,29)*(x^2+x+1),'w),e=(29^2-1)/3);
  require(w^e!=1 && (w-1)^e==(w^2)^e,"cube-unit class in F_841");
  foreach([497/12,273/152],h,
    my(D=numerator(h)^6-denominator(h)^6/4,fac=factor(D));
    require(valuation(D,29)%3!=0 && D%2!=0,"29 in the odd twist support");
    for(i=1,matsize(fac)[1],require(isprime(fac[i,1]) && fac[i,1]%12==5,"inert support"));
  );
};
verify_split_candidate()={
  my(D=1337^6-528^6/4,E=ellinit([0,0,D,0,0]));
  require(D==2316380777*2463578729 && isprime(2316380777) && isprime(2463578729),"split support");
  require(valuation(1337,7)==1 && ellrank(E)[1..2]==[2,2],"rank and numerator obstruction");
};
verify()={
  my(m=497,n=12,D=m^6-n^6/4,d=4*D);
  my(E=ellinit([0,0,D,0,0]),P=[D/n^2,D*m^3/n^3-D/2]);
  require(ellisoncurve(E,P) && ellorder(E,P)==0,"non-torsion section");
  require(ellrank(E,0,[P])[1..2]==[2,2],"rank two with the supplied section");
  require(elltors(E)[1]==3 && ellcard(ellinit([0,0,1,0,0],2))==3,"torsion and good reduction");
  my(F=ellinit([0,-(273^6-152^6/4)^2]),H=ellinit([0,-432*4^2]));
  require(ellrank(ellminimalmodel(F))[1..2]==[1,1] && elltors(F)[1]==1,"rank-one 31-adic obstruction");
  require(ellrank(H)[1..2]==[0,0] && elltors(H)[1]==1,"4 is not a rational sum of cubes");
  my(short=ellinit([0,d^2]),section=[d/n^2,2*d*m^3/n^3],tors=[0,d],real_count=0);
  for(j=1,24,for(k=0,2,
    my(Q=elladd(short,ellmul(short,section,j),ellmul(short,tors,k)));
    if(Q[1]<0,real_count++;require(!ispower((d+Q[2])/(d-Q[2]),6),"unexpected sixth-power ratio"));
  ));
  require(real_count==24,"positive real ratio count");
  my(points=hyperellratpoints(n^6*(x^2-1)^2-4*m^6*x^2,100000));
  require(Set(points)==Set([[0,n^3],[0,-n^3]]),"partial shape search");
  verify_pairing();
  verify_eisenstein();
  verify_split_candidate();
  print("Verified ranks 2, 2 and 1, the fixed rank-zero curve, 72 section points and the partial quartic search.");
};
iferr(verify(),e,print(e);quit(1));
quit(0);
