\\ Elliptic quotients and low-genus sections of the normalized double-square system.
default(factor_proven,1);
require(ok,label)=if(!ok,error(label));

verify()={
  my(S=5/4,z=7/4,R=7/4,W=7/4,K=S^3+8);
  require(R^2==2*(K-z^3)/3 && W^2==(4*z^3-K)/(3*S),"known point in both sections");
  my(E=ellinit([0,8*K/27]),F=ellinit([0,-16*K/(27*S^3)]));
  require(ellisoncurve(E,[-2*z/3,2*R/3]),"first genus-four quotient");
  require(ellisoncurve(F,[4*z/(3*S),4*W/(3*S)]),"second genus-four quotient");
  my(t='x);
  require(Set(hyperellratpoints(21-12*t^6,100000))==Set([[1,3],[1,-3],[-1,3],[-1,-3]]),
    "bounded search with R=W");
  require(Set(hyperellratpoints(1536-15*t^6,100000))==
    Set([[1,39],[1,-39],[-1,39],[-1,-39],[2,24],[2,-24],[-2,24],[-2,-24]]),
    "bounded search with W=z");
  foreach([[3024,1],[-5292,1],[345600,2],[-35389440,1]],v,
    my(Q=ellinit([0,v[1]]));
    require(ellrank(Q)[1..2]==[v[2],v[2]] && elltors(Q)[1]==1,
      "strict ranks of the genus-two elliptic quotients");
  );
  print("Verified genus-four quotient maps and both genus-two section searches.");
};
iferr(verify(),e,print(e);quit(1));
quit(0);
