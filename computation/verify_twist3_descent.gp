\\ Exact 2-descent upper bound for the Jacobian of the cubic twist C3.
require(ok, label) = if(!ok, error(label));

mul_pair(a, b) = [a[1]*b[1], a[2]*b[2]];

local_square(a, fields, primes) = {
  for (i=1, #fields,
    for (j=1, #primes[i],
      if (!nfislocalpower(fields[i], primes[i][j], a[i], 2), return(0));
    );
  );
  return(1);
};

local_contains(group, a, fields, primes) = {
  for (i=1, #group,
    if (local_square(mul_pair(group[i], a), fields, primes), return(1));
  );
  return(0);
};

local_span(generators, fields, primes) = {
  my(group = [[1,1]]);
  for (i=1, #generators,
    require(!local_contains(group, generators[i], fields, primes), "dependent local generators");
    group = concat(group, vector(#group, j, mul_pair(group[j], generators[i])));
  );
  return(group);
};

square_q2(a) = {
  my(v = valuation(a,2));
  return(v%2 == 0 && lift(Mod(a/2^v,8)) == 1);
};

prime_degrees(primes) = vecsort(vector(#primes, i, primes[i][4]));

verify_descent() = {
  my(f2=x^2+1/3, f3=x^3-15/4*x^2+3*x-5/4, f=f2*f3, s=(x-1)/(x+1));
  my(K=bnfinit(x^2+x+1,1), L=bnfinit(x^3-3,1));
  my(w=Mod(x,x^2+x+1), a=Mod(x,x^3-3), fields=[K,L], primes2, primes3);
  my(t2=(1+2*w)/3, t3=(3+a)/(3-a), torsion, generators, group2, group3, d, bits);
  my(xs=[0,2,-13/4], values, count3=0, survivors=List());

  require((x+1)^6*(-27*s^6+30*s^3-3) == 144*f, "odd model identity");
  require(poldisc(f) == 256, "odd model discriminant");
  require(subst(f2,x,t2) == 0 && subst(f3,x,t3) == 0, "roots in the descent fields");
  require(bnfcertify(K) && bnfcertify(L), "number field certification");
  require(K.no == 1 && L.no == 1 && K.tu[1] == 6 && L.tu[1] == 2, "class groups or unit torsion");
  require(#L.fu == 1 && abs(bnfisunit(L,a^2-2)[1]) == 1, "fundamental unit");
  require(nfeltnorm(K,1+2*w) == 3 && nfeltnorm(L,a-1) == 2 &&
          nfeltnorm(L,a^2+a+1) == 4 && nfeltnorm(L,a) == 3, "prime generators");

  primes2 = vector(2, i, idealprimedec(fields[i],2));
  primes3 = vector(2, i, idealprimedec(fields[i],3));
  require(vector(2,i,prime_degrees(primes2[i])) == [[2],[1,2]], "local factors at 2");
  require(vector(2,i,prime_degrees(primes3[i])) == [[1],[1]], "local factors at 3");
  torsion = [-subst(f3,x,t2),subst(f2,x,t3)];
  values = vector(#xs,i,subst(f,x,xs[i]));
  require(values == [-5/12,-39/4,-236919/256], "local witness values");
  for (i=1, #values, require(square_q2(values[i]), "local witness not a square"));
  group2 = local_span(concat([torsion],vector(#xs,i,[xs[i]-t2,xs[i]-t3])), fields, primes2);
  group3 = local_span([torsion], fields, primes3);
  require(#group2 == 16 && #group3 == 2, "local images not spanned");

  generators = [[-1,1],[2,1],[1+2*w,a],[1,a^2-2],[1,a^2+a+1]];
  for (mask=0, 31,
    d = [1,1];
    bits = vector(5,i,bittest(mask,i-1));
    for (i=1, 5, if (bits[i], d=mul_pair(d,generators[i])));
    if (local_contains(group3,d,fields,primes3),
      count3++;
      if (local_contains(group2,d,fields,primes2), listput(survivors,mask));
    );
  );
  require(count3 == 16 && Vec(survivors) == [0,31], "unexpected global Kummer candidates");
  d = [-2*(1+2*w),a*(a^2-2)*(a^2+a+1)];
  require(nfeltissquare(K,torsion[1]/d[1]) && nfeltissquare(L,torsion[2]/d[2]), "torsion class");
  forprime (p=5,7,
    require(subst(hyperellcharpoly(Mod(1,p)*f),x,1) == 36, "good-reduction Jacobian order");
  );
  print("C3: exact local image dimensions 4 and 1; global survivors 0 and 31; Jacobian rank zero.");
};

iferr(verify_descent(), failure, print(failure); quit(1));
quit(0);
