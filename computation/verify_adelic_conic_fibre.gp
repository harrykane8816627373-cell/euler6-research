\\ Exact replay for the everywhere-locally-soluble residual-conic fibre.
default(factor_proven,1);
require(ok, label) = if(!ok, error(label));

verify_factorization(value, factors) = {
  require(prod(i=1,matsize(factors)[1],factors[i,1]^factors[i,2])==value, "factor product");
  for(i=1,matsize(factors)[1],
    require(isprime(factors[i,1]), "certified prime factor");
    require(factors[i,1]<=3 || factors[i,1]%4==1, "the moving tangency and corner primes split in Q(i)");
  );
};

verify_bad_support(q, A0, B0, N0) = {
  my(h=B0^3+N0, k=A0^3*42^12, L=h*q^12-k, V=4*h*q^12-k);
  my(C=(B0^3+4*N0)*q^12-k, U=4*k-(B0^3+4*N0)*q^12);
  verify_factorization(L, [3,1;13,1;1777,1;14091097,1;44057864749,1;54605405770736569281416019506965156372083865579403569359264995401,1]);
  verify_factorization(V, [2,2;3,1;5,1;1777,1;2838149,1;31055751630822820268815196456305217444362470110553658847625408033905849440657,1]);
  my(values=[L,V,C,U]);
  require(vecprod(values)!=0, "characteristic-zero fibre is geometrically connected and not tangent");
  for(i=1,4,for(j=i+1,4,
    require(69303*63%gcd(values[i],values[j])==0, "exceptional reductions do not overlap above 3000");
  ));
  require(isprime(1091) && isprime(1777) && A0==1777*1091^2, "constant primes");
};

has_smooth_affine(a, b, n, p) = {
  my(squares=vectorsmall(p), rhs=vectorsmall(p), z, slot);
  for(i=1,p-1,squares[i^2%p+1]=1);
  for(y=1,p-1,z=(b-y)%p;
    if(squares[y+1] && squares[z+1],
      slot=(n+y^3+z^3)%p+1;
      rhs[slot]=max(rhs[slot],if(y==z,1,2));
    );
  );
  for(x=1,p-1,z=(x-a)%p;
    if(squares[x+1] && squares[z+1],
      slot=(x^3-z^3)%p+1;
      if(rhs[slot] && ((x+z)%p || rhs[slot]==2),return(1));
    );
  );
  return(0);
};

verify_small_primes(q, A0, B0, N0) = {
  my(counts=[0,0,0], t, a, b, n);
  forprime(p=2,2999,
    if((42*A0)%p==0,counts[1]++;next);
    t=Mod(42,p)/q;
    a=lift(A0*t^6); b=lift(B0*t^2); n=lift(N0*t^6);
    if(p%4==1 && (Mod(a,p)/b)^((p-1)/4)==1,counts[2]++;next);
    require(has_smooth_affine(a,b,n,p),Str("smooth reduction at ",p));
    counts[3]++;
  );
  require(counts==[5,105,320], "expected local witness counts");
  print("Verified all 430 finite primes below 3000.");
};

verify_global_quotients(A, B, N) = {
  my(U=(A^3-B^3/4-N)/(3*A), V=(B^3+N-A^3/4)/(3*B));
  my(E=ellinit([0,-A,0,U,0]), F=ellinit([0,-B,0,V,0]));
  require(elltors(E)==[2,[2],[[0,0]]] && elltors(F)==[2,[2],[[0,0]]], "torsion of the two quotients");
  require(ellrank(ellminimalmodel(E))[1..2]==[0,0], "unconditional rank zero on the first quotient");
  require(ellrank(ellminimalmodel(F))[1..2]==[0,0], "unconditional rank zero on the second quotient");
  print("Verified rank zero and the complete rational point sets of both quotients.");
};

verify() = {
  my(q=2843143, t=42/2843143, B0=1777, A0=B0*1091^2, N0=25^6+37^6);
  my(A=A0*t^6, B=B0*t^2, N=N0*t^6);
  require(isprime(q) && q%12==7 && gcd(q,42*A0)==1, "denominator prime");
  require((16^6+39^6+N0)==3*A0 && 3*A<1, "positive real fibre");
  require(A/B==(1091*t^2)^2 && vector(3,i,valuation(A,[2,3,7][i]))==[6,6,6], "square ratio and explicit local lifts");
  verify_bad_support(q,A0,B0,N0);
  verify_small_primes(q,A0,B0,N0);
  verify_global_quotients(A,B,N);
};

iferr(verify(), failure, print(failure); quit(1));
quit(0);
