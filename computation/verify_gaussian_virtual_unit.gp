\\ Optional unconditional virtual-unit certificate on the 5:1 linked fiber.
\\ Run with gp -q -f -s 640000000 computation/verify_gaussian_virtual_unit.gp.
default(factor_proven,1);
require(ok,msg)=if(!ok,error(msg));

residue(f,field,z,precision)={
  my(v=0,u=Mod(1,9));
  for(i=1,matsize(f)[1],
    my(a=subst(lift(nfbasistoalg(field,f[i,1])),x,z),e=valuation(a,3),n=f[i,2]);
    require(a && e+2<=precision,"precision lost");
    v+=n*e;
    u*=Mod(a/(3^e),9)^n
  );
  [v,lift(u)]
};

verify_unit()={
  my(d=5^6+1,C=25*d^2-24*5^6,G=19*d^2-96*5^6,N=C*G,D=70771398203698009,
    field=bnfinit(x^2-x+(1-D)/4,1),f=bnfunits(field)[1][1]);
  require(N==400*D && D%4==1,"field normalization");
  forstep(precision=24,40,16,
    my(m=3^precision,R=lift(sqrt(D+O(3^precision))),z=lift(Mod(1+R,m)/2),pair);
    require((R^2-D)%m==0,"square root");
    pair=Set([residue(f,field,z,precision),residue(f,field,(1-z)%m,precision)]);
    require(pair==[[0,4],[0,7]] || pair==[[0,2],[0,5]],"unit residues up to sign")
  );
  require(#field.cyc==0 && bnfcertify(field,1)==1,"class group must be trivial");
  print("5:1: class group trivial and a choice of sign gives unit residues 4 and 7 mod 9");
};

verify_rank()={
  my(d=5^6+1,C=25*d^2-24*5^6,G=19*d^2-96*5^6,E=ellinit([0,0,0,0,16*C*G]),r=ellrank(E,0));
  require(r[1..2]==[0,0] && elltors(E)[1]==1,"rank-zero isogenous obstruction");
  print("5:1: y^2=x^3+16CG has rank zero and trivial torsion");
};

iferr(verify_rank();verify_unit(),e,print(e);quit(1));
quit(0);
