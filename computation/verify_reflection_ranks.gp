\\ Auxiliary rank bounds. Pair coordinates are twice the centers.
check_ref_rank(E, r) = {
  my(B=ellrank(E), T=elltors(E));
  print(E[1..5], " ", B[1..3], " torsion=", T);
  if(B[2]!=r || T[1]!=1,error("rank upper bound / torsion mismatch"));
};

check_cubic_quotient(a,b,r) = {
  my(q=60*(a^4-b^4),c=360*(a^4+b^4),h=12*(32*(43^6-42^6)-176*(a^6+b^6)));
  my(E=ellinit([0,c,0,12*q^2,12*q^2*c-3*h^2]));
  check_ref_rank(E,r);
};

window_rank_one = [[19,42],[21,26],[21,34],[21,40],[21,44],[23,42],[25,42],[27,28],[28,39],[30,49],[35,36],[35,48]];

\\ Diagnostic only. The full exclusion uses the separate Selmer certificate.
partial_rank() = {
  my(a=8,b=21,q=60*(a^4-b^4),c=360*(a^4+b^4),h=12*(32*(43^6-42^6)-176*(a^6+b^6)));
  my(E=ellinit([0,c,0,12*q^2,12*q^2*c-3*h^2]),x0=h^2/(4*q^2)-c);
  my(B=ellrank(E,4,[[x0,-x0*h/(2*q)]]));
  print("(8,21) rank interval ",B[1..2]);
};

verify_ranks() = {
  check_ref_rank(ellinit([-2275,-37150]),0);
  check_ref_rank(ellinit([0,-52272]),0);
  check_cubic_quotient(6,35,2);
  check_cubic_quotient(7,36,3);
  check_cubic_quotient(9,28,3);
  check_cubic_quotient(1,42,1);
  check_cubic_quotient(7,30,1);
  check_cubic_quotient(10,21,1);
  check_cubic_quotient(2,21,2);
  check_cubic_quotient(4,21,2);
  for(i=1,#window_rank_one,
    my(ab=window_rank_one[i]);
    check_cubic_quotient(ab[1],ab[2],1));
  check_cubic_quotient(21,50,2);
  partial_rank();
  \\ Used only by verify_reflection_joint.py, after the 34-curve descent.
  check_cubic_quotient(16,21,3);
  print("reflection rank bounds verified");
};
iferr(verify_ranks(), err, print(err); quit(1));
quit;
