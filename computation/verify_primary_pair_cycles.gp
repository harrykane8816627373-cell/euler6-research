\\ Unconditional class group and rank certificates for the pair-cycle tests.
require(ok, label) = if(!ok, error(label));

has_nonzero_prime_class(K, p) = {
  my(primes=idealprimedec(K,p), coords);
  require(#primes==2, "auxiliary prime splits in the quadratic field");
  coords=bnfisprincipal(K,primes[1],0);
  return(sum(i=1,#coords,K.cyc[i]%3==0 && coords[i]%3!=0)!=0);
};

verify_pair_witness() = {
  my(D=21287162, d=73658, K=bnfinit(y^2-d,1), J=bnfinit(y^2+3*d,1));
  require(D==d*17^2 && core(D)==d, "squarefree part of the witness");
  require(bnfcertify(K) && bnfcertify(J) && K.cyc==[12,2] && J.cyc==[132,2,2], "unconditionally certified class groups");
  require(!has_nonzero_prime_class(J,67), "the prime over 67 is trivial modulo 3");
  my(coefficients=[D,4*D,d^3]);
  require(vector(3,i,ellrank(ellinit([0,coefficients[i]]))[1..2])==[[2,2],[2,2],[3,3]], "prior Mordell rank thresholds");
  print("Verified the class obstruction at 67 and the Mordell ranks for D=21287162.");
};

verify_triangle() = {
  my(pairs=[[5,11],[5,19],[1,23]], groups=[[168,4,2],[972,4,2],[798,2,2,2,2]]);
  my(D,d,J);
  for(i=1,#pairs,
    D=pairs[i][1]^6+pairs[i][2]^6;
    d=core(D);
    require(d==D, "squarefree normalized pair value");
    J=bnfinit(y^2+3*d,1);
    require(bnfcertify(J) && J.cyc==groups[i], "unconditionally certified triangle class group");
    require(has_nonzero_prime_class(J,7), "the prime over 7 is nonzero modulo 3");
  );
  print("Verified the three rank-one mirror class groups and their nonzero prime classes at 7.");
};

iferr(verify_pair_witness(); verify_triangle(), failure, print(failure); quit(1));
quit(0);
