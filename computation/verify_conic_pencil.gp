\\ Verify the residual-conic identities and the constructive examples.
require(ok, label) = if(!ok, error(label));

verify_identities() = {
  my(A='a, B='b, X='x, Y='y, N='n, F='f, W='w, alpha='h, gamma='g);
  my(K=N+(B^3-A^3)/4);
  require(X^3-(X-A)^3-Y^3-(B-Y)^3-N ==
    3*A*(X-A/2)^2-3*B*(Y-B/2)^2-K, "plane section and residual conic");
  require(subst(3*A*(X-A/2)^2-3*B*(Y-B/2)^2-K,X,0) ==
    -3*B*(Y-B/2)^2+A^3-B^3/4-N, "tangency of the two vertical coordinate sections");
  require(subst(3*A*(X-A/2)^2-3*B*(Y-B/2)^2-K,Y,0) ==
    3*A*(X-A/2)^2+A^3/4-B^3-N, "tangency of the other two coordinate sections");
  require(subst(X^2-A*X,X,F^2+A)==F^4+A*F^2, "quartic for the other first-pair coordinate");
  require((3*B*(F^2-B/2)^2+K)/(3*A)==
    (B/A)*(F^4-B*F^2)+(B^3+N-A^3/4)/(3*A), "quartic for either second-pair coordinate");
  require((alpha*F*W)^2-((alpha*F^2)^3-alpha*A*(alpha*F^2)^2+alpha*gamma*(alpha*F^2)) ==
    (alpha*F)^2*(W^2-alpha*F^4+alpha*A*F^2-gamma), "elliptic quotient map");
  print("Verified the residual conic, its coordinate tangencies, and its elliptic quotient.");
};

verify_cube_seed() = {
  my(D=636^3+807^3, E=ellinit([0,-432*(636^3+807^3)^2]), P);
  require(31^6==15^6+14^6+21^6+D, "integral cube seed");
  P=[12*D/(636+807),36*D*(636-807)/(636+807)];
  require(ellisoncurve(E,P) && ellorder(E,P)==0, "cube seed has infinite order");
  print("Verified an infinite-order seed for producing new pencil parameters.");
};

verify_local_fibre() = {
  my(t=42/1849, r=16*t, s=39*t, u=25*t, v=37*t, T, A, B, N, alpha, gamma, E);
  T=r^6+s^6+u^6+v^6;
  A=T/3; B=r^2+s^2; N=u^6+v^6;
  require(T==6345388011*t^6 && 0<T && T<1, "positive real parameters");
  require(vector(3,i,valuation(A,[2,3,7][i]))==[6,6,6], "valuation of the difference parameter");
  require(valuation(A^2/12,2)>=4 && valuation(A^2/12,3)>0 && valuation(A^2/12,7)>0, "local square tests for the first radical");
  alpha=A/B; gamma=(A^3-B^3/4-N)/(3*B);
  require(alpha==(1091*t^2)^2 && gamma<0, "rational infinity on the nonsingular genus-one cover");
  require(vector(3,i,lift(Mod([A,B,N][i],11)))==[7,2,8], "coefficients at 11");
  my(squares=Set(vector(11,i,(i-1)^2%11)), left=List(), right=List());
  for(i=1,#squares,
    my(q=squares[i]);
    if(setsearch(squares,(q-7)%11),listput(left,(q^3-(q-7)^3)%11));
    if(setsearch(squares,(2-q)%11),listput(right,(8+q^3+(2-q)^3)%11));
  );
  require(Set(left)==[1,2,8] && Set(right)==[9,10], "disjoint congruence values at 11");
  E=ellminimalmodel(ellinit([0,-A,0,gamma/alpha,0]));
  require(ellratpoints(E,10000)==[], "finite affine height test on the specified minimal model");
  print("Verified the explicit fibre's lifts at 2, 3, 7, its obstruction at 11, and the finite quotient search.");
};

iferr(verify_identities(); verify_cube_seed(); verify_local_fibre(), failure, print(failure); quit(1));
quit(0);
