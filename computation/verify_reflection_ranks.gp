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

verify_ranks() = {
  check_ref_rank(ellinit([-2275,-37150]),0);
  check_ref_rank(ellinit([0,-52272]),0);
  check_cubic_quotient(6,35,2);
  check_cubic_quotient(7,36,3);
  print("reflection rank bounds verified");
};
iferr(verify_ranks(), err, print(err); quit(1));
quit;
