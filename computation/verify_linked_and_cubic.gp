\\ Exact linked-family, signed-section, and independent-generator experiments.
default(factor_proven,1);
require(ok,msg)=if(!ok,error(msg));

from_cubes(D,a,b)=[12*D/(a+b),36*D*(a-b)/(a+b)];

to_cubes(D,P)={
  if(#P<2 || !P[1],return([]));
  [(36*D+P[2])/(6*P[1]),(36*D-P[2])/(6*P[1])]
};

search_box(E,D,basis,radius)={
  my(counts=[0,0,0],hits=List());
  my(multiples=vector(#basis,i,vector(2*radius+1,j,ellmul(E,basis[i],j-radius-1))));
  forvec(index=vector(#basis,i,[1,2*radius+1]),
    my(P=[0],pair,u,v);
    for(i=1,#basis,P=elladd(E,P,multiples[i][index[i]]));
    if(#P<2,next);
    counts[1]++;
    pair=to_cubes(D,P);
    if(#pair!=2 || vecmin(pair)<=0,next);
    require(pair[1]^3+pair[2]^3==D,"inverse cubic map");
    counts[2]++;
    if(ispower(pair[1],2,&u) && ispower(pair[2],2,&v),
      require(u && v && u^6+v^6==D,"exact square lift");
      counts[3]++;
      listput(hits,vecsort([abs(u),abs(v)]));
    );
  );
  [counts,Set(Vec(hits))]
};

verify_linked()={
  my(mu=2/3,k=2/9,t='t,T=t^2,alpha=1-1/(4*mu^3),la=k/mu,
     kappa=3*(1-la^2/mu),D=(T-1)*(alpha*(T-1)^2+kappa*T));
  require(13*mu^3+3*k^2==4 && kappa==16*alpha,"linked parameter relation");
  require(D/((t+1)^6+(t-1)^6)==alpha*(T-1)/(2*(T+1)),"reciprocal ratio cancellation");
  my(E=ellinit([0,-16]));
  require(ellrank(E)[1..2]==[0,0] && elltors(E)[1]==1,"proportional-pair specialization");
};

verify_signed()={
  my(i=-1,j=6,x=4,z=7,R=28,t='t, T=t^2,mu=z/(2*x),la=R/(2*x*z),k=mu*la);
  require(i^3+j^3+2*x^3==z^3 && 2*x*(2*x^3+i*j*(i+j))==R^2,"signed seed");
  my(U=(i*T-j)/z,V=(j*T-i)/z,
    D=(T-1)*((1-1/(4*mu^3))*(T-1)^2+3*(1-la^2/mu)*T));
  require(U^3+V^3==D,"signed cubic polynomial identity");
  my(L=ellinit([0,354,0,49*305,0]),P=[-63,462]);
  require(16*k==7 && ellrank(L)[1..2]==[1,1] && ellorder(L,P)==0,"signed left rank");
  require(ellsaturation(L,[P],3)==[P] && elltors(L)[1..2]==[4,[2,2]],"odd-index subgroup");
  require(Set(elltors(L)[3])==Set([[-305,0],[0,0]]) && core(P[1]+49)==-14,"left square classes");
  my(d=14625,E=ellinit([0,-432*d^2]),Q=from_cubes(d,-10,25),pair=to_cubes(d,ellmul(E,Q,2)));
  require(ellorder(E,Q)==0 && vecmin(pair)>0 && pair[1]^3+pair[2]^3==d,
    "positive second-layer point at t=2");
  print("Signed section at t=2, twice its cubic point: ",pair/7);
};

verify_generators()={
  my(D=1185776072,E=ellinit([0,-432*D^2]),seed=from_cubes(D,594,992));
  require(D==45^6-24^6-36^6-41^6 && D==594^3+992^3,"rank-four residual");
  my(rank=ellrank(E,0,[seed]));
  require(rank[1..2]==[4,4] && #rank[4]==4 && elltors(E)[1]==1,"four independent points");
  my(result=search_box(E,D,rank[4],2));
  require(result[1][1]==624 && result[1][3]==0,"rank-four finite box");
  print("Euler residual rank-four box [affine, positive cubics, sixth lifts]: ",result[1]);
  D=164634913; E=ellinit([0,-432*D^2]);
  seed=from_cubes(D,(44/5)^2,(117/5)^2);
  my(Q=[292890032312455046926699628476/127118000726696224954809,
        32765519179714728903760735529171481682052788/45322158023587694247016582788323373]);
  my(F=ellinit([0,-432*D^2],7));
  require(ellisoncurve(E,seed) && ellisoncurve(E,Q) && elltors(E)[1]==1,
          "benchmark points on the torsion-free curve");
  require(ellgroup(F)==[6,2] && ellweilpairing(F,ellmul(F,seed,3),ellmul(F,Q,3),2)==Mod(-1,7),
          "two independent points by reduction modulo 7");
  require(ellrank(E)[2]==2,"benchmark rank upper bound");
  result=search_box(E,D,[seed,Q],2);
  require(setsearch(result[2],[44/5,117/5]),"known rational representation recovered");
  print("Known rank-two positive control: ",result);
};

verify()={verify_linked();verify_signed();verify_generators();};
iferr(verify(),e,print(e);quit(1));
quit(0);
