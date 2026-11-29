\\ Exact rank of the Mordell quotient on the everywhere-local witness.
require(ok, label) = if(!ok, error(label));

verify_trace_identities() = {
  my(a='a, b='b, k='k, T=b^2-a^2, B=a^4-a^2*b^2+b^4);
  require(T^3+3*a^2*b^2*T==b^6-a^6, "trace-cubic value at T");
  require((T+k)^3+3*a^2*b^2*(T+k)-(b^6-a^6)==k*(k^2+3*T*k+3*B),
          "trace-cubic shift");
  my(R='R, f='f, c='c);
  require((R-f^3*c^3)^2-R*(f^3-c^3)^2==(R-f^6)*(R-c^6), "norm identity");
  print("Verified identities for the trace-cubic reduction.");
};

verify_mordell_rank() = {
  my(F=11577313, A=11569537, R=F^6-A^6, d=core(R), h=sqrtint(R/d));
  my(E=ellinit([0,d^3]), P=[-d*A^2/F^2,d^2*h/F^3]);
  require(R==d*h^2 && d==8305574204896961692510970125285657, "squarefree part");
  require(ellisoncurve(E,P), "mapped difference point");
  require(ellrank(E,0,[P])[1..2]==[2,2], "exact Mordell rank");
  print("Verified exact Mordell rank 2 for the everywhere-local Frobenius witness.");
};

iferr(verify_trace_identities(); verify_mordell_rank(), failure, print(failure); quit(1));
quit(0);
