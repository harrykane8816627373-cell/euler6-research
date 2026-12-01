\\ Exact rank bounds and torsion checks for the unweighted Pythagorean charts.
\\ Load this file, then run collision_report(u_max). PARI/GP 2.17.4 was used.

collision_fail(message) = error(message);

collision_factors(m, n) = {
  my(l=m^2+n^2, k=m^4+m^2*n^2+n^4);
  [l,k,k*(m^2+2*n^2),k*(2*m^2+n^2)]
};

collision_constants(m, n) = {
  my(f=collision_factors(m,n),k=f[2]);
  [243*f[3],-243*f[4],81*k^4*m^2,81*k^4*n^2]
};

collision_partner_constants(m, n, d) = {
  my(f=collision_factors(m,n),k=f[2],d3=d^3);
  [81*f[3]^2*d3,81*f[4]^2*d3,-243*k^2*m^4*d3,243*k^2*n^4*d3]
};

collision_square_data(m,n,d) = {
  my(f=collision_factors(m,n),k=f[2],d3=d^3);
  [[d,d,m^2,n^2],[f[3]*d*d3/3,-f[4]*d*d3/3,-k^2*d3/3,k^2*d3/3]]
};

collision_check_identities() = {
  my(m='m,n='n,t='t,w='w,d='d);
  my(f=collision_factors(m,n),l=f[1],k=f[2],beta=f[3],alpha=f[4]);
  my(da=3-alpha*t, db=3+beta*t, bc=3*m^2-k^2*t, bd=3*n^2+k^2*t);
  my(data=collision_square_data(m,n,d),a=data[1],b=data[2],s=a+w^6*b);
  my(v=collision_partner_constants(m,n,d));
  if(da^3+t*(2*(3*l)^3+bc^3+bd^3)!=db^3 || bc+bd!=3*l,
     collision_fail("cubic identity or Pythagorean sum failed"));
  if((9*beta*d)^2*s[1]!=(3*beta*d^2*w^2)^3+v[1] ||
     (-9*alpha*d)^2*s[2]!=(-3*alpha*d^2*w^2)^3+v[2] ||
     (27*m^2)^2*s[3]/w^6!=(9*m^2/w^2)^3+v[3] ||
     (27*n^2)^2*s[4]/w^6!=(9*n^2/w^2)^3+v[4],
     collision_fail("partner Mordell map failed"));
  for(i=1,3,for(j=i+1,4,
    my(x=b[i]*b[j]*w^6);
    if((b[i]*b[j])^2*s[i]*s[j]*w^6!=x*(x+a[i]*b[j])*(x+a[j]*b[i]),
      collision_fail("pair compatibility map failed"));
  ));
};

collision_rank_evidence(e, effort=0) = {
  my(r=ellrank(e,effort), tors=[], closes=0);
  if(r[2]==0,
    my(data=elltors(e), orders=data[2], gens=data[3]);
    tors=[[0]];
    for(i=1,#orders,
      tors=concat(tors,concat(vector(orders[i]-1,j,
        vector(#tors,k,elladd(e,tors[k],ellmul(e,gens[i],j)))))));
    if(#Set(tors)!=data[1],collision_fail("torsion enumeration failed"));
    closes=1;
    for(i=2,#tors,if(tors[i][1] && tors[i][2], closes=0));
  );
  [r[1],r[2],r[3],closes,tors]
};

collision_rank_row(c, effort=0) = {
  concat([c],collision_rank_evidence(ellinit([0,c]),effort))
};

collision_pairs(m,n,d) = {
  my(data=collision_square_data(m,n,d), a=data[1], b=data[2], rows=List());
  for(i=1,3,for(j=i+1,4,
    my(x=9*a[i]*b[j]/d^2,y=9*a[j]*b[i]/d^2);
    if(denominator(x)!=1 || denominator(y)!=1 || !x || !y || x==y,
      collision_fail("invalid integral pair model"));
    my(g=factor(gcd(x,y)), scale=prod(k=1,matsize(g)[1],g[k,1]^(2*(g[k,2]\2))));
    x/=scale; y/=scale;
    my(row=collision_rank_evidence(ellinit([0,x+y,0,x*y,0])));
    listput(rows,concat([i,j,x,y],row));
    if(row[4],return(Vec(rows)));
  ));
  Vec(rows)
};

collision_squareclasses(factors) = {
  my(ds=[1]);
  for(i=1,matsize(factors)[1],
    if(!isprime(factors[i,1]),collision_fail("unproved factor of K"));
    if(factors[i,2]>1,ds=concat(ds,factors[i,1]*ds));
  );
  vecsort(ds)
};

collision_scan_one(m,n) = {
  my(f=collision_factors(m,n), factors=factor(f[2]), ds=collision_squareclasses(factors));
  my(base=List(), partners=List(), closed=0, all_closed=1);
  my(cs=collision_constants(m,n));
  for(i=1,#cs,
    my(row=collision_rank_row(cs[i]));
    listput(base,row);
    if(row[5],closed=1;break);
  );
  if(!closed,
    for(j=1,#ds,
      my(rows=List(), has_obstruction=0);
      cs=collision_partner_constants(m,n,ds[j]);
      for(i=1,#cs,
        my(row=collision_rank_row(cs[i]));
        listput(rows,row);
        if(row[5],has_obstruction=1;break);
      );
      my(pairs=[]);
      if(!has_obstruction,
        pairs=collision_pairs(m,n,ds[j]);
        has_obstruction=pairs[#pairs][8];
      );
      listput(partners,[ds[j],Vec(rows),pairs,has_obstruction]);
      if(!has_obstruction,all_closed=0);
    );
    closed=all_closed;
  );
  [m,n,sqrtint(f[1]),f[2],Vec(factors[,1]),Vec(factors[,2]),Vec(base),Vec(partners),closed]
};

collision_report(u_max=10) = {
  my(old_curves=[4792203,-3974022,53527912321,69372174368016], old_rows);
  my(e=ellinit([0,old_curves[1]]), points=[[1117,37396],[-491/9,58096/27],[474529/729,329711966/19683]]);
  my(old_saturated, scan=List(), closed=0, partner_closed=0, pair_closed=0, m, n, row);
  my(new_base, new_partners);
  if(u_max<3,collision_fail("u_max must be at least three"));
  setrand(1);
  collision_check_identities();
  old_rows=vector(#old_curves,i,collision_rank_row(old_curves[i],1));
  if(old_rows[1][2]!=3 || old_rows[1][3]!=3 || !old_rows[2][5] || !old_rows[3][5],
     collision_fail("original rank or obstruction changed"));
  if(!ellisoncurve(e,points[1]) || !ellisoncurve(e,points[2]) || !ellisoncurve(e,points[3]),
     collision_fail("bad Mordell basis point"));
  if(ellrank(e,1,points)[4]!=points,
     collision_fail("PARI did not retain three independent basis points"));
  old_saturated=ellsaturation(e,points,101);
  if(old_saturated!=points,collision_fail("unexpected saturation at bound 101"));

  new_base=apply(c->collision_rank_row(c,1),collision_constants(12,5));
  new_partners=apply(c->collision_rank_row(c,1),collision_partner_constants(12,5,1));
  if(vecmax(apply(r->abs(r[2]-1)+abs(r[3]-1),new_base)) || !new_partners[1][5] || !new_partners[2][5],
    collision_fail("the 12:5 comparison failed"));

  for(u=2,u_max,for(v=1,u-1,
    if(gcd(u,v)==1 && (u-v)%2==1,
      m=u^2-v^2; n=2*u*v;
      for(j=0,1,
        row=if(j,collision_scan_one(n,m),collision_scan_one(m,n));
        listput(scan,row);
        closed+=row[9];
        if(row[9] && #row[8],
          if(sum(i=1,#row[8],#row[8][i][3])>0,pair_closed++,partner_closed++);
        );
      );
    );
  ));
  print("{\"pari_version\":",version(),",\"u_max\":",u_max,",");
  print("\"original_curves\":",old_rows,",");
  print("\"original_mordell_basis\":\"",points,"\",\"saturation_bound\":101,");
  print("\"twelve_five_base\":",new_base,",\"twelve_five_partners\":",new_partners,",");
  print("\"tested\":",#scan,",\"closed\":",closed,",\"partner_closed\":",partner_closed,
        ",\"pair_closed\":",pair_closed,",");
  print("\"rows\":",Vec(scan),"}");
};

collision_proportional_polynomials(m,n,h,t) = {
  my(f=collision_factors(m,n),l=f[1],k=f[2],r=k^2/3);
  [3+k*(l+h*n^2)*t,3-k*(m^2+h*l)*t,
   3*l+r*(1-h)*t,3*m^2-r*(1+2*h)*t,3*n^2+r*(2+h)*t]
};

collision_proportional_report(u_max=6,k_max=6,height=50000) = {
  my(m='m,n='n,h='h,t='t,x='x);
  my(s=collision_proportional_polynomials(m,n,h,t),hits=List(),total=0);
  if(s[2]^3+t*((1+h)*s[3]^3+s[4]^3+h*s[5]^3)!=s[1]^3 || s[3]!=s[4]+s[5],
    collision_fail("proportional chart identity failed"));

  for(u=2,u_max,for(v=1,u-1,
    if(gcd(u,v)==1 && (u-v)%2==1,
      for(i=0,1,m=if(i,2*u*v,u^2-v^2);n=if(i,u^2-v^2,2*u*v);
        for(k=2,k_max,for(j=0,1,h=if(j,1/k^6,k^6);
          s=collision_proportional_polynomials(m,n,h,x^3);
          my(lim=min(3/polcoef(s[1],3),-3*m^2/polcoef(s[4],3)));
          my(polys=[s[1]*s[2],x*s[1]*s[3]]);
          total++;
          for(r=1,#polys,
            my(p=polys[r], points=hyperellratpoints(denominator(p)^2*p,height));
            for(l=1,#points,
              my(q=points[l][1]);
              if(q>0 && q^3<lim,listput(hits,Str([m,n,h,r,points[l]])));
            );
          );
        ));
      );
    );
  ));
  print("{\"u_max\":",u_max,",\"ratio_numerator_or_denominator_max\":",k_max,
        ",\"height\":",height,",\"tested\":",total,",\"positive_single_square_hits\":",Vec(hits),"}");
};
