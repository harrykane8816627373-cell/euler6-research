\\ Exact rank bounds and a real quadratic ideal-class witness.
require(ok, label) = if(!ok, error(label));

rank_bounds(b) = ellrank(ellinit([0,b]))[1..2];

verify_pair_rank() = {
  my(E=ellinit([0,1]), torsion, points, d=834492457);
  require(rank_bounds(1)==[0,0] && rank_bounds(-108)==[0,0], "auxiliary rank bounds");
  require(elltors(ellinit([0,-108]))[1]==1, "torsion on y^2=x^3-108");
  torsion = elltors(E);
  require(torsion[1]==6, "torsion order on y^2=x^3+1");
  points = vector(5,i,ellmul(E,torsion[3][1],i));
  require(Set(points)==Set([[-1,0],[0,1],[0,-1],[2,3],[2,-3]]), "torsion points on y^2=x^3+1");
  require(vector(3,i,rank_bounds([65,260,65^3][i]))==[[2,2],[2,2],[2,2]], "sharpness at 65");
  require(vector(3,i,rank_bounds([117650,4*117650,117650^3][i]))==[[2,2],[2,2],[3,3]],
          "separation at 7");
  require(d==113^2*65353 && isprime(113) && isprime(65353), "witness factorization");
  require(rank_bounds(d)==[1,1] && rank_bounds(4*d)==[1,1], "rank-one witness");
  require(rank_bounds(d^3)==[0,0] && rank_bounds(-4*d^4)==[0,0], "bounds on other quotients");
  print("Exact auxiliary ranks, sharpness at 65, and rank-one witness at 834492457 verified.");
};

verify_class_group() = {
  my(d=3^6+10^6, K=bnfinit(x^2-1000729,1), theta=Mod(x,x^2-1000729), places, above, cls);
  require(d==1000729 && bnfcertify(K), "class group certification");
  require(K.disc==d && K.no==60 && K.cyc==[60], "class group structure");
  require(#K.fu==1, "unit rank");
  places = idealprimedec(K,3);
  require(#places==2, "3 must split");
  for (i=1,2,
    require(nfislocalpower(K,places[i],K.fu[1],3), "fundamental unit at 3");
    require(!nfislocalpower(K,places[i],1000+theta,3), "nontrivial pair class at 3");
  );
  above = select(p -> idealval(K,1000+theta,p)>0,places);
  require(#above==1 && idealval(K,1000+theta,above[1])==6, "ideal factorization");
  cls = bnfisprincipal(K,idealpow(K,above[1],2),0)[1];
  require(cls%60!=0 && 3*cls%60==0, "class of the squared ideal");
  print("D=1000729: class number 60 and the specified squared ideal has exact order three.");
};

iferr(verify_pair_rank(); verify_class_group(), failure, print(failure); quit(1));
quit(0);
