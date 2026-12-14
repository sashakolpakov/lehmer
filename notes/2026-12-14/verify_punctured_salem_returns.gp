\\ Exact arithmetic for the compact means in the plastic-number Salem family.
require_value(condition, label) = if(!condition, print("FAILED ", label); quit(1));

compact_moment_interval(k, sums, lo, hi, degree) = {
  my(total = sums[k + 1], compact_count = degree - 2);
  \\ The function y^k+y^(-k) increases for y>1.
  [(total - hi^k - hi^(-k))/compact_count,
   (total - lo^k - lo^(-k))/compact_count]
};

check_punctures() = {
  my(b=x^3-x-1, c=1-x^2-x^3, theta=Mod(x,b), db=deriv(b));
  my(w1=-subst(c,x,theta)/(theta^2*subst(db,x,theta)));
  my(a=c^2/x^3);
  my(w2=-(subst(deriv(a),x,theta)/subst(db,x,theta)^2
           -subst(a,x,theta)*subst(deriv(db),x,theta)/subst(db,x,theta)^3));
  my(n=120, q=x^n*b-c, p=q\(x-1), degree=poldegree(p));
  my(lo=13/10, hi=4/3, mid, sums, e, h, j);

  require_value(3-4*w1+2*w2 == (1689-12*theta-682*theta^2)/529,
                "compact variance residue");
  require_value(p*(x-1)==q && degree==122 && polisirreducible(p),
                "marked factor");
  require_value(polcoef(q,0)==-1 && polcoef(q,n)==-1
                && polcoef(q,2)==1 && polcoef(q,n+1)==-1, "punctured signs");
  require_value(subst(p,x,lo)<0 && subst(p,x,hi)>0
                && polsturm(p,[lo,hi])==1, "real root bracket");
  for(i=1,160,
    mid=(lo+hi)/2;
    if(subst(p,x,mid)<0,lo=mid,hi=mid)
  );
  sums=polsym(p,2*n);
  e=compact_moment_interval(n,sums,lo,hi,degree);
  h=compact_moment_interval(n-1,sums,lo,hi,degree);
  j=compact_moment_interval(2*n-2,sums,lo,hi,degree);
  require_value(107/100<2+2*e[1] && 2+2*e[2]<108/100,
                "finite compact mean");
  require_value(93/100<3-4*h[2]+2*j[1] && 3-4*h[1]+2*j[2]<94/100,
                "finite compact variance");
  print("Punctured Salem return checks passed.")
};

check_punctures();
