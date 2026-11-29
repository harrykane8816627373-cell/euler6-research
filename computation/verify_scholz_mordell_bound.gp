\\ Exact Mordell ranks, quadratic class groups, and a cubic-field certificate.
require(ok, label) = if(!ok, error(label));

rank_bounds(c) = ellrank(ellinit([0,c]))[1..2];

verify_ranks() = {
  my(E=ellinit([0,-1]), torsion);
  require(rank_bounds(-1)==[0,0], "auxiliary Mordell rank");
  torsion = elltors(E);
  require(torsion[1]==2 && torsion[3]==[[1,0]], "auxiliary Mordell torsion");
  require(core(1^6+7^6)==4706, "model scaling for the odd-odd example");
  for (i=1,5,
    my(v=[[65,2,2,4],[4706,3,12,72],[7,1,1,4],[33,1,1,1],[3,0,1,1]][i]);
    my(d=v[1], K=bnfinit(x^2-d,1), H=bnfinit(x^2+3*d,1));
    require(issquarefree(d) && bnfcertify(K) && bnfcertify(H), "quadratic class group certification");
    require(K.no==v[3] && H.no==v[4] && rank_bounds(d^3)==[v[2],v[2]], "exact class numbers and rank");
  );
  print("Verified five exact Mordell ranks and class-number pairs, including d divisible by 3.");
};

verify_ray(f, a, expected_d) = {
  my(R=f^6-a^6, d=core(R), K=nfinit(x^2-d), H=nfinit(x^2+3*d));
  my(delta=sqrtint(R/d)*Mod(x,x^2-d), alpha=f^3+delta);
  my(pol=x^3-3*a^2*x-2*f^3, at_three, at_seven, factorization);
  require(f>a && gcd(f,a)==1 && f%2 && a%2 && a%7==0 && valuation(R,3)>=6, "ray hypotheses");
  require(d==expected_d && R==d*sqrtint(R/d)^2 && norm(alpha)==a^6, "difference norm");
  factorization = idealfactor(K,alpha);
  require(vecprod(apply(e -> e%6==0, Vec(factorization[,2]))), "virtual unit valuations");
  at_three = idealprimedec(K,3);
  at_seven = idealprimedec(K,7);
  require(vecprod(apply(P -> nfislocalpower(K,P,alpha,3),at_three)), "cubic at 3");
  require(#at_seven==2 && !vecsum(apply(P -> nfislocalpower(K,P,alpha,3),at_seven)), "noncubic at 7");
  require(#idealprimedec(H,7)==2 && polisirreducible(Mod(1,7)*pol), "splitting and Frobenius at 7");
  require(poldisc(pol)==-108*R && nfdisc(pol)==H.disc, "cubic field has fundamental discriminant");
  print("Verified difference ray [", f, ", ", a, "] with cubic field discriminant ", H.disc, ".");
};

verify_excluded_ray(f, a) = {
  my(R=f^6-a^6, d=core(R), v3=valuation(R,3));
  require(valuation(R,2)==6 && v3==6 && (R/3^v3)%9==2 && R%7==1, "ray valuation pattern");
  require(rank_bounds(d^3)[2]==2, "algebraic rank upper bound on the ray");
  print("Rank at most two excludes the whole rational sixth-power ray [", f, ", ", a, "].");
};

verify_sum_class(r, s, split_seven) = {
  my(n=r^6+s^6, d=core(n), K=nfinit(y^2-d));
  my(alpha=s^3+sqrtint(n/d)*Mod(y,y^2-d));
  require(norm(alpha)==-r^6 && gcd(r,s)==1 && r%2 && s%3==0, "pair norm and hypotheses");
  for (i=1,2,
    my(places=idealprimedec(K,[3,7][i]));
    my(expected=if(i==1,1,split_seven));
    require(#places==2 && apply(P -> nfislocalpower(K,P,alpha,3),places)==[expected,expected],
            "pair class has the stated local cubic behavior");
  );
  require(#nffactor(K,x^3-alpha)[,1]==1, "nontrivial pair class");
};

verify_pair_class_obstruction() = {
  my(D=834492457, d=65353, H=bnfinit(x^2+3*d,1));
  require(D==113^2*d && issquarefree(d) && D%2==1 && D%9==1 && D%7==1, "pair obstruction parameter");
  require(bnfcertify(H) && H.no==160, "exact mirror class number for the pair obstruction");
  verify_sum_class(1,42,1);
  verify_sum_class(7,6,0);
  verify_sum_class(1,6,0);
  print("Verified the three pair Frobenius cases and the certified pair obstruction at 834492457.");
};

{
  iferr(verify_ranks(); verify_ray(5081,2695,360585316531808201); verify_excluded_ray(5081,2695); verify_pair_class_obstruction(),
        failure, print(failure); quit(1));
}
print("All Scholz-Mordell GP certificates passed.");
quit(0);
