\\ Exact class groups, Mordell ranks, and the equal-valuation trace identity.
require(ok, label) = if(!ok, error(label));

rank_bounds(c) = ellrank(ellinit([0,c]))[1..2];

verify_reflection(d, real_cycles, mirror_cycles) = {
  my(K=bnfinit(y^2-d,1), J=bnfinit(y^2+3*d,1));
  require(bnfcertify(K) && bnfcertify(J), "unconditional class-group certification");
  require(K.cyc==real_cycles && J.cyc==mirror_cycles, "real and mirror class groups");
};

verify_examples() = {
  my(d=7954, D=75896439634);
  require(D==d*3089^2 && factor(d)==[2,1;41,1;97,1], "even squarefree part");
  verify_reflection(d,[6,2],[6,6,2]);
  require(rank_bounds(D)==[2,2] && rank_bounds(4*D)==[2,2] && rank_bounds(d^3)==[3,3], "earlier Mordell rank thresholds");

  require(730==1^6+3^6 && 46657==1^6+6^6, "represented controls");
  verify_reflection(730,[6,2],[6,2,2]);
  verify_reflection(46657,[26,2],[24,2,2]);
  print("Verified both reflection outcomes and the Mordell ranks of the even witness.");
};

verify_dyadic_generator() = {
  my(K=bnfinit(y^2-62281,1), P=idealprimedec(K,2), coordinate, C, principal, generator, w, gamma);
  require(bnfcertify(K) && K.cyc==[12], "dyadic fixture class group");
  coordinate=bnfisprincipal(K,P[1],0)[1];
  require(coordinate%12!=0 && coordinate%3==0, "nonprincipal class divisible by 3");
  C=idealpow(K,K.gen[1],coordinate/3,1);
  principal=idealdiv(K,P[1],idealpow(K,C,3));
  generator=bnfisprincipal(K,principal,1);
  require(generator[1]==[0]~, "dyadic auxiliary ideal is principal");
  w=nfbasistoalg(K,generator[2]);
  gamma=w/conj(w);
  require(norm(gamma)==1 && vector(2,i,idealval(K,gamma,P[i])%3)==[1,2], "dyadic Kummer valuations");
  print("Verified the explicit norm-one dyadic generator.");
};

verify_trace() = {
  my(z='z, B='b, C='c, F='f, R=B^2+C^2, q=R-B*C, w=B-C, s='s, t='t);
  require(lift(Mod((F+z)*(B+z)*(z-C),z^2-R))==F*q+R*w+(q+F*w)*z, "trace element expansion");
  require(q^2-R*w^2==B^2*C^2, "non-rationality identity");
  require((s+t)^3-3*s*t*(s+t)==s^3+t^3, "trace of the cube");
  print("Verified all symbolic identities for the equal-valuation trace.");
};

iferr(verify_examples(); verify_dyadic_generator(); verify_trace(), failure, print(failure); quit(1));
quit(0);
