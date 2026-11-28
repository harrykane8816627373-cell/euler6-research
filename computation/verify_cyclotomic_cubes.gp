\\ Exact rank and quotient identities for the cyclotomic cube-ratio obstruction.
cubic() = {
  my(a = -315, b = -2154, E = ellinit([a,b]), bounds, twist = -27*x^6+30*x^3-3);
  bounds = ellrank(E);
  if (bounds[1] != 0 || bounds[2] != 0, error("nonzero rank bound"));
  if (elltors(E)[1] != 1, error("unexpected torsion"));
  if (ellcard(E,5) != 6 || ellcard(E,7) != 9, error("unexpected reduction counts"));
  if (a*(-9) + b + (-9)^3 != -48, error("unexpected ordinate at -9"));
  if (x^4 + 2*a*x^2 + 4*b*x - a^2/3 !=
      (x+9)*(x^3-9*x^2-549*x-3675), error("3-division identity"));
  for (i = 0, 12, if ((i^3-9*i^2-549*i-3675) % 13 == 0, error("rational 3-torsion candidate")));
  if ((4*x-9)^3 + a*(4*x-9) + b != 16*(4*x^3-27*x^2-18*x-3),
      error("elliptic substitution"));
  if ((x^3+1)^2 - 4*(x^3-1)^2 != -3*x^6+10*x^3-3, error("ratio identity"));
  if ((3*x^3+1)^2 - 4*(3*x^3-1)^2 != twist || poldegree(gcd(twist, deriv(twist))) != 0,
      error("twisted ratio or smoothness identity"));
  if (subst(hyperellcharpoly(Mod(1,5)*twist), x, 1) != 36 ||
      subst(hyperellcharpoly(Mod(1,7)*twist), x, 1) != 36, error("twist Jacobian counts"));
  if ((-3*x^6+10*x^3-3)*(x-1)^2/x^4 !=
      (x+1/x-2)*(-3*(x+1/x)^3+9*(x+1/x)+10), error("genus-two quotient identity"));
  print("E: exact rank bounds ", bounds[1..2], ", trivial torsion; quotient identities verified.");
  print("C3 Jacobian: exact good-reduction orders at 5 and 7 are both 36.");
};
iferr(cubic(), failure, print(failure); quit(1));
quit(0);
