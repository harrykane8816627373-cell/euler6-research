\\ Used by verify_reflection_denominators.py. No numerical L-value tests.
reflection_scaled(f,e,a,b) = {
  my(q=60*(a^4-b^4),c=360*(a^4+b^4),h=12*(32*(f^6-e^6)-176*(a^6+b^6)));
  ellinit([0,c,0,12*q^2,12*q^2*c-3*h^2]);
};

reflection_signs(rows) = {
  for(i=1,#rows,
    my(a=rows[i][1],b=rows[i][2],E=reflection_scaled(215,210,a,b));
    my(G=ellglobalred(E),F=G[4]);
    for(j=1,matsize(F)[1],if(!isprime(F[j,1]),error("conductor factor")));
    print([a,b,G[1],ellrootno(E)])
  );
};

reflection_rank(f,e,b,upper) = {
  my(E=reflection_scaled(f,e,0,b),q=-60*b^4,c=360*b^4);
  my(h=12*(32*(f^6-e^6)-176*b^6),u=h^2/(4*q^2)-c,P=[u,-u*h/(2*q)]);
  my(R=ellrank(E,0,[P]));
  if(!ellisoncurve(E,P) || R[2]!=upper || elltors(E)[1]!=1,error("rank or torsion mismatch"));
  print([f,e,b,R[1],R[2],ellrootno(E)]);
};
