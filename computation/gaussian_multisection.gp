\\ Local tests for fixed-node Gaussian multisections, before exact multiplication.
prime_status(D,p,m,allowed) = {
  if(D==0,return(-1));
  my(v=valuation(D,p),scale=6*(v\6));
  \\ GP integer division truncates toward zero, so correct negative valuations.
  if(v<scale,scale-=6);
  if(padicprec(D,p)<scale+valuation(m,p),return(-1));
  my(r=lift(D/p^scale)%m);
  if(#allowed,setsearch(allowed,r)>0,r!=0)
};

local_status(Ep,Pp,n,h,M,A0,Wscale,table) = {
  iferr(
    my(Q=ellmul(Ep,Pp,n));
    if(#Q==1 || Q[1]==0,-1,
      my(W=Wscale/Q[1],delta=3*(W+h^2)/4);
      prime_status(delta*(25*delta^2/27+3*(M+A0*W)-h^2*W/2),table[1],table[2],table[3])),
    err,-1)
};

scan(h,M,A0,Wscale,ab,P,first,step,count,precision,tables) = {
  my(a=ab[1],b=ab[2],E=ellinit([0,a+b,0,a*b,0]));
  if(!ellisoncurve(E,P) || ellorder(E,P),error("invalid non-torsion seed"));
  my(columns=vector(#tables,i,
    my(Oprec=O(tables[i][1]^precision),Ep=ellinit(E[1..5],Oprec),Pp=apply(t->t+Oprec,P));
    vector(count,j,local_status(Ep,Pp,first+step*(j-1),h,M,A0,Wscale,tables[i]))));
  vector(count,j,vector(#tables,i,columns[i][j]))
};

progressive(h,M,A0,Wscale,ab,P,first,step,count,precision,tables) = {
  my(a=ab[1],b=ab[2],E=ellinit([0,a+b,0,a*b,0]),indices=vector(count,i,first+step*(i-1)));
  if(!ellisoncurve(E,P) || ellorder(E,P),error("invalid non-torsion seed"));
  my(stats=vector(#tables,i,
    my(table=tables[i],Oprec=O(table[1]^precision),Ep=ellinit(E[1..5],Oprec),
      Pp=apply(t->t+Oprec,P), kept=List(), unknown=0);
    foreach(indices,n,
      my(ok=local_status(Ep,Pp,n,h,M,A0,Wscale,table));
      if(ok,listput(kept,n));if(ok==-1,unknown++);
    );
    indices=Vec(kept);
    [table[1],#indices,unknown]
  ));
  [stats,indices]
};

rank_probe(a,b,effort) = {
  my(E=ellinit([0,a+b,0,a*b,0]),r=ellrank(E,effort));
  [r[1],r[2],elltors(E)[1],apply(P->apply(t->[numerator(t),denominator(t)],P),r[4])]
};
