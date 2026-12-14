\\ Generate a full 2-Selmer basis for each remaining reflection fibre.
\\ Called from verify_reflection_selmer.py. Use no known-point subgroup.
reflection_curve(a,b) = {
  my(q=60*(a^4-b^4), c=360*(a^4+b^4), h=12*(32*(43^6-42^6)-176*(a^6+b^6)));
  ellinit([0,c,0,12*q^2,12*q^2*c-3*h^2]);
};

compact_cover(R,P) = {
  my(S=P[1]*y^2, T=P[2]*y^3, A0=subst(S,y,0), B0=subst(T,y,0));
  my(U=subst(S,y,1)-A0, V=subst(T,y,1)-B0, A=A0+U*R, B=B0+V*R);
  if(S!=A0+U*y^2 || T!=B0+V*y^2,error("unexpected cover shape"));
  [Vecrev(R),Vecrev(A),Vecrev(B)];
};

emit_covers(a,b) = {
  my(E=reflection_curve(a,b), L=ell2cover(E));
  print([a,b,vector(#L,i,compact_cover(L[i][1],L[i][2]))]);
};

\\ For a nonzero sum of basis vectors, parametrize the conic in the cubic field.
\\ C is the third entry of the row from emit_covers, in that exact order.
cover_product(a,b,C,idx) = {
  my(E=reflection_curve(a,b), c=E[2], F=z^3+c*z^2+E[4]*z+E[5], T=Mod(z,F));
  if(#idx!=#C || !vecmax(idx),error("expect a nonzero coefficient vector"));
  my(alpha=prod(i=1,#idx,if(idx[i],C[i][2][1]-T*C[i][1][1],1)));
  my(H=matrix(3,3,i,j,polcoef(lift(alpha*T^(i+j-2)),2)), sol=qfsolve(H));
  my(L=qfparam(H,sol)*[x^2,x,1]~, W=lift(alpha*(L[1]+L[2]*T+L[3]*T^2)^2));
  my(R=-polcoef(W,1,z), A=polcoef(W,0,z), fac=factor(gcd(content(R),content(A))));
  my(g=prod(i=1,matsize(fac)[1],fac[i,1]^(fac[i,2]\2)));
  R=R/g^2; A=A/g^2;
  \\ Track the same GL2 substitution and square scale in all three polynomials.
  my(M,N,R1=hyperellminimalmodel(R,&M),R2=hyperellred(R1,&N),B=M[2]*N[2]);
  my(f=B[1,1]*x+B[1,2],h=B[2,1]*x+B[2,2],d=M[1]*N[1]);
  my(X=sum(i=0,4,polcoef(A,i)*f^i*h^(4-i))/d^2);
  my(Z=sum(i=0,4,polcoef(R,i)*f^i*h^(4-i))/d^2,Y);
  my(m=lcm(vector(5,i,lcm(denominator(polcoef(X,i-1)),denominator(polcoef(Z,i-1))))));
  X*=m^2; Z*=m^2;
  if(!issquare(X^3+c*X^2*Z+E[4]*X*Z^2+E[5]*Z^3,&Y),error("invalid covering"));
  my(k=m/(g*d),D=vector(3,j,k*sum(i=0,2,polcoef(L[j],i)*f^i*h^(2-i))));
  my(r=lcm(vector(3,i,lcm(vector(3,j,denominator(polcoef(D[i],j-1)))))));
  \\ Keep all three columns even when a component is linear.
  [a,b,idx,Vecrev(Z),Vecrev(X),Vecrev(Y),r,vector(3,i,vector(3,j,polcoef(r*D[i],j-1)))];
};
