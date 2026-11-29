\\ Symbolic certificates and exact algebraic ranks for the combined descent.
require(ok, label) = if(!ok, error(label));

verify_maps() = {
  my(u='u, v='v, L=u^2+v^2, B=u^4-u^2*v^2+v^4, S=u+v, D=u^6+v^6);
  my(z=D*L/v^2, y=D^2/v^3, zd=D*L/S^2, yd=2*D^2/S^3);
  require(D==L*B && L^2+6*L*S^2-3*S^4==4*B, "pair polynomial identities");
  require(y^2==z*(z^2-3*D*z+3*D^2) && z==B*(L/v)^2, "pair point on the first model");
  require(yd^2==zd*(zd^2+6*D*zd-3*D^2) && zd==B*(L/S)^2, "pair point on the dual model");

  my(F='F, A='A, R=F^6-A^6, C=F^4+F^2*A^2+A^4);
  my(x=-R*A^2/F^2, Y=R^2/F^3);
  require(Y^2==x^3+R^3 && x+R==C*((F^2-A^2)/F)^2, "difference point and square class");
  print("Verified both 2-isogenous pair maps and the difference square class symbolically.");
};

verify_arithmetic() = {
  my(E1=ellinit([0,1]), E8=ellinit([0,8]));
  require(ellglobalred(E1)[1]==36 && ellrootno(E1)==1, "odd base conductor and root number");
  require(ellglobalred(E8)[1]==576 && ellrootno(E8)==-1, "even base conductor and root number");
  for (i=1,2,
    my(v=[[5,15626,24,144,3,-1],[6,46657,52,96,2,1]][i], d=v[2]);
    my(K=bnfinit(x^2-d,1), H=bnfinit(x^2+3*d,1), E=ellinit([0,d^3]));
    require(d==core(1+v[1]^6) && bnfcertify(K) && bnfcertify(H), "class-group certification");
    require(K.no==v[3] && H.no==v[4], "class numbers");
    require(ellrank(E)[1..2]==[v[5],v[5]] && ellrootno(E)==v[6], "represented ranks and signs");
  );
  print("Verified base root numbers, represented ranks, and unconditional example class numbers.");
};

verify_ray() = {
  my(F=741817, A=734041, R=F^6-A^6, d=218833131941326278169617903913);
  my(E=ellinit([0,d^3]), P=[-d*A^2/F^2,6^3*d^2/F^3]);
  require(R==d*6^6 && issquarefree(d), "squarefree parameter of the local witness");
  require(ellisoncurve(E,P) && ellrank(E,0,[P])[1..2]==[2,2], "exact rank on the witness ray");
  print("Verified exact rank 2 on the selected ray (741817,734041).");
};

iferr(verify_maps(); verify_arithmetic(); verify_ray(), failure, print(failure); quit(1));
quit(0);
