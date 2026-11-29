\\ Exact certificates for the elliptic quadruple construction.
require(ok,label)=if(!ok,error(label));
default(factor_proven,1);

parameters(f,a,r,s)={
  my(mu=(f^2-a^2)/(r^2+s^2),la=(r^2-s^2)/(2*f*a),k=mu*la);
  my(x=mu*(r+s)^2/(2*a^2)-k^2,L=ellinit([0,2*k^2+1,0,k^2*(k^2+1),0]));
  [mu,la,k,L,[x,f*x/a]]
};

verify_rank_zero()={
  for(sign=-1,1,if(sign==0,next);
    my(E=ellinit([0,27*sign]));
    require(ellrank(E)[1..2]==[0,0],"collision curve rank");
    require(elltors(E)==[2,[2],[[-3*sign,0]]],"collision curve torsion");
  );
  my(E=ellinit([0,-432*4^2]));
  require(ellrank(E)[1..2]==[0,0] && elltors(E)[1]==1,"4 is not a rational sum of two cubes");
};

verify_seed()={
  my(p=parameters(38191,6216,16506,33726),mu=p[1],la=p[2],k=p[3],L=p[4],P=p[5]);
  require(ellisoncurve(L,P) && !ellorder(L,P),"infinite order seven-term seed");
  my(Q=ellmul(L,P,3),t=abs(Q[2]/Q[1]),h);
  require(ispower(2*(Q[1]+k^2)/mu,2,&h),"square class of 3P");
  my(r=abs(h+2*la*t/h)/2,s=abs(h-2*la*t/h)/2);
  my(den=lcm(apply(denominator,[t,r,s])),D=den^6*(t^6-1-r^6-s^6));
  require(r>0 && s>0 && r^2+s^2==(t^2-1)/mu && (r^2-s^2)^2==(2*la*t)^2,"recover four positive coordinates");
  require(D>0 && #digits(D)==201 && D%1000000007==947411116,"exact new residual");
};

verify_twists()={
  my(p=parameters(4,1,1,3),mu=p[1],la=p[2],P=p[5],L=p[4],w=3,t=4);
  my(A=1-1/(4*mu^3),K=3*(1-la^2/mu),c=1/(1+w^6));
  require(ellisoncurve(L,P) && !ellorder(L,P),"infinite order sample left curve");
  my(E=ellinit([0,c*K,0,c^2*A*K,0]),F=ellinit([0,-c*K,0,c^2*A*K,0]));
  require(ellrank(E)[1..2]==[1,1] && ellrank(F)[1..2]==[0,0],"different ranks of the two twists");
  require(elltors(F)==[2,[2],[[0,0]]],"all rational points of the negative twist");
  my(H=(x-1)*(A*(x-1)^2+K*x));
  require(x^3*subst(H,x,1/x)==-H,"reciprocal sign identity");
  require(subst(H,x,t^2)==4^6-1-1-3^6,"exact residual polynomial");
};

verify_polynomial_identity()={
  my(left='a,right='b,T='t^2);
  my(alpha=left^3+right^3,kappa=3*(left+right)*(left-right)^2);
  require((left*T-right)^3+(right*T-left)^3==(T-1)*(alpha*(T-1)^2+kappa*T),
    "quadratic polynomial cube ansatz");
};

verify()={
  verify_rank_zero();
  verify_seed();
  verify_twists();
  verify_polynomial_identity();
  print("Verified the two rank-zero collision curves, a non-torsion seed and its triple, and both quadratic twists.");
};
iferr(verify(),failure,print(failure);quit(1));
quit(0);
