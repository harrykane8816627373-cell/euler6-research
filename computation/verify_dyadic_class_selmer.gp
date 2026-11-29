\\ Exact certificates for the dyadic class condition and 3-isogeny bounds.
require(ok, label) = if(!ok, error(label));

rank_bounds(c) = ellrank(ellinit([0,c]))[1..2];

verify_local_models() = {
  my(pi=Mod(z,z^2+3), T='x);
  require((1+pi*T)^3==1+pi^3*(T^3-T-pi*T^2), "3-adic Kummer polynomial identity");
  require(polisirreducible(Mod(1,3)*(T^3-T+1)), "unramified residue polynomial at 3");
  my(E=ellinit([0,1]), H=ellinit([0,-27]));
  require(elllocalred(E,2)[4]==3 && elllocalred(H,2)[4]==1, "split dyadic Tamagawa ratio");
  require(elllocalred(E,3)[4]==elllocalred(H,3)[4], "split 3-adic Tamagawa ratio");
  E=ellinit([0,8]); H=ellinit([0,-27*8]);
  require(elllocalred(E,2)[4]==elllocalred(H,2)[4], "ramified dyadic Tamagawa ratio");
  print("Verified the 3-adic identity and local base-model ratios.");
};

verify_class_examples() = {
  my(d=40657, D=157^2*d, pol=x^3-x^2-24*x-17, K=bnfinit(y^2-d,1), coords);
  require(quaddisc(d)==d && d%8==1 && poldisc(pol)==d && nfdisc(pol)==d, "fundamental cubic discriminant");
  require(polisirreducible(Mod(1,2)*pol), "2 inert in the cubic field");
  require(bnfcertify(K) && K.cyc==[6], "certified real class group at 40657");
  coords = Vec(bnfisprincipal(K,idealprimedec(K,2)[1],0));
  require(coords[1]%3!=0, "dyadic class nonzero modulo 3");
  require(rank_bounds(D)==[2,2] && rank_bounds(4*D)==[2,2] && rank_bounds(d^3)==[2,2], "prior Mordell rank thresholds");

  d=62281; K=bnfinit(y^2-d,1);
  require(d==5^6+6^6 && bnfcertify(K) && K.cyc==[12], "certified represented parameter");
  coords = Vec(bnfisprincipal(K,idealprimedec(K,2)[1],0));
  require(coords[1]%12!=0 && coords[1]%3==0, "nonprincipal dyadic class zero modulo 3");
  require(rank_bounds(d^3)==[4,4], "sharpness with a nonprincipal dyadic prime");
  print("Verified the cubic obstruction at 40657 and the sharp rank bound at 62281.");
};

verify_b2_field() = {
  my(F=741817, A=734041, d=218833131941326278169617903913);
  my(pol=x^3-x^2-37792041072004*x-46497477599854655707);
  require(F^6-A^6==6^6*d && d%8==1 && quaddisc(d)==d, "B2 quadratic discriminant");
  require(polisirreducible(Mod(1,2)*pol) && poldisc(pol)%2==1, "2 inert in the B2 cubic field");
  require(nfdisc(pol)==d, "exact B2 cubic field discriminant");
  print("Verified the cubic obstruction on the B2 ray (741817,734041).");
};

iferr(verify_local_models(); verify_class_examples(); verify_b2_field(), failure, print(failure); quit(1));
quit(0);
