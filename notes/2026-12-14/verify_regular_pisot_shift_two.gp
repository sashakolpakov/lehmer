\\ From the repository root: gp -q notes/2026-12-14/verify_regular_pisot_shift_two.gp
default(parisize, 32000000);
read("notes/2026-12-14/verify_irregular_pisot_shift_three.gp");

radius = 127/100;
strip_bound = 24;
center = x^3-2*x^2+x-1;
remainders = [x*(x^2-x+1), (x-1)*(x^2+1), x^2-x+1];
chi = x^4-x^3-2*x^2+1;
psi3 = x^4-x^3-x^2-x-1;
chi_rows = [x^3+x^2-x-1,x^4-x^2+1];
salem5 = x^10-x^6-x^5-x^4+1;
salem19 = x^10-x^8-x^5-x^2+1;

\\ For a strip D, either its signed hosts are all cyclotomic up to monomials
\\ or they are already negative at radius for every shift j >= strip_bound.
check_strip(D) = {
  my(a = subst(D,x,radius), b = subst(polrecip(D),x,radius), factors);
  if(a<0 && radius^strip_bound*(-a)>abs(b),return());
  factors = factor(D);
  for(i=1,matsize(factors)[1],
    if(factors[i,1]!=x && !poliscyclo(factors[i,1]),error("uncertified strip: ",D))
  );
};

check_tails() = {
  my(V, reversed, amount, A, B, phi, psi);
  for(i=1,#remainders,
    V = remainders[i];
    reversed = x^3*subst(V,x,1/x);
    amount = -subst(center,x,radius)-abs(subst(V,x,radius))/radius^strip_bound;
    if(radius^strip_bound*amount<=abs(subst(reversed,x,radius))+abs(subst(polrecip(center),x,radius))/radius^strip_bound,
      error("two-parameter tail")
    );
    for(j=1,strip_bound-1,
      check_strip(x^j*center+V);
      forstep(s=-1,1,2,check_strip(x^j*center+s*reversed))
    )
  );
  check_strip(center);
  for(i=1,2,check_strip(x^2*chi+sign(subst(chi_rows[i],x,0))*x^4*subst(chi_rows[i],x,1/x)));
  \\ Sample the symbolic identities at the two smallest nondegenerate r.
  for(r=2,3,
    phi = x^r*(x-2)+x-1;
    psi = x^(r+1)-sum(j=0,r,x^j);
    A = [x^r-x^(r-1)+1,x^r-x+1,(x^r+1)*(x-1),x^(r+1)-1,sum(j=0,r-1,x^j)];
    for(i=1,5,
      B = x^2*if(i<=3,phi,psi)+sign(subst(A[i],x,0))*x^(r+1)*subst(A[i],x,1/x);
      if(i==4,B=(x-1)*B);
      if(B!=[x*(x-1)^2*(x^r+1),x^r*center+remainders[1],x^r*center+remainders[2],x^(r+1)*center+remainders[3],x^(r+2)*(x-1)][i],
        error("regular row identity")
      )
    )
  );
};

collect_output(host, bound, ~seen) = {
  my(factors);
  while(subst(host,x,1)==0,host=divrem(host,x-1)[1]);
  if(!polsturm(host,1,bound),return());
  factors = factor(host);
  for(i=1,matsize(factors)[1],
    if(polsturm(factors[i,1],1,bound),listput(seen,factors[i,1]))
  );
};

regular_outputs() = {
  my(seen=List(), phi, psi, rows, low, H, s);
  for(r=1,strip_bound,
    phi = x^r*(x-2)+x-1;
    psi = x^(r+1)-sum(j=0,r,x^j);
    rows = [phi,phi,phi,psi,psi];
    low = [x^r-x^(r-1)+1,x^r-x+1,(x^r+1)*(x-1),x^(r+1)-1,sum(j=0,r-1,x^j)];
    for(i=1,2,
      H = [phi,psi][i];
      collect_output(x^2*H-polrecip(H),radius,~seen)
    );
    for(i=1,5,for(m=1,strip_bound,forstep(u=-1,1,2,
      H = x^m*rows[i]+u*low[i];
      while(polcoef(H,0)==0,H=H/x);
      s = sign(polcoef(H,0));
      collect_output(x^2*H+s*polrecip(H),radius,~seen)
    )))
  );
  collect_output(x^2*chi+polrecip(chi),radius,~seen);
  for(i=1,2,for(m=1,strip_bound,forstep(u=-1,1,2,
    H=x^m*chi+u*chi_rows[i];
    collect_output(x^2*H+sign(polcoef(H,0))*polrecip(H),radius,~seen)
  )));
  Set(Vec(seen));
};

interval_outputs(seeds) = {
  my(seen = List());
  for(i=1,#seeds,forstep(s=-1,1,2,
    collect_output(x^2*seeds[i]+s*polrecip(seeds[i]),61/50,~seen)
  ));
  Set(Vec(seen));
};

\\ Use the degree-by-degree remainder Gram matrix for the ratio at d^2.
last_ratio(P) = {
  my(d=poldegree(P), G=matid(d), z=Mod(x^d,P), column, previous);
  for(i=1,d^2,
    if(i==d^2,previous=matdet(G));
    column=Col(vector(d,j,polcoef(lift(z),j-1)));
    G+=column*column~;
    z*=x
  );
  matdet(G)/previous;
};

extend_search() = {
  my(q=polrecip(chi), v=polrecip(psi3), seeds, A, F, J, orders=[0,1,2,0], initials=[1,-1,1,-1]);
  seed_bound=1933/1000;
  A=[1+x-x^2-x^3,1-x^2+x^4,1-x^4,1+x+x^2];
  for(i=1,4,
    F=if(i<=2,chi,psi3);
    J=F*polrecip(F)-A[i]*x^4*subst(A[i],x,1/x);
    if(valuation(J,x)!=orders[i] || polcoef(J,orders[i])!=initials[i],error("first stream deviation"))
  );
  width_one=concat(width_one,[A[1]/q,A[2]/q,A[3]/v,A[4]/v]);
  stream_stops=vector(10);
  stream_levels=vector(10);
  terminal_seeds=List();
  node_count=0; maximum_depth=0; alpha3_stops=0;
  enumerate_seeds();
  seeds=Set(Vec(terminal_seeds));
  if([node_count,maximum_depth,alpha3_stops,stream_stops,#seeds]!=[11260,45,22,vector(10,i,1),1145],error("extended tree totals"));
  if(stream_levels!=[18,3,26,19,24,11,33,44,19,32],error("extended stream levels"));
  if(#seeds!=#terminal_seeds || vecmax(apply(poldegree,seeds))!=45,error("extended degree or repetitions"));
  if(sum(i=1,#seeds,denominator(seeds[i],1)!=1 || !polisirreducible(seeds[i]) || polsturm(seeds[i],1,seed_bound)!=1),error("extended minimal polynomials"));
  if(vecmax(apply(graeffe_steps,seeds))!=19,error("extended Pisot root count"));
  seeds;
};

check_shift_two() = {
  my(regular, old, expanded, hits, target, halves, witness, second, ratios);
  check_tails();
  regular=regular_outputs();
  if(regular!=Set([salem5,salem19]),error("regular finite rectangle"));
  if(!polsturm(salem5,1,61/50) || !polsturm(salem19,61/50,radius),error("regular root ordering"));
  witness=x^9-x^8-x^7+x^2-1;
  if(!polisirreducible(witness) || polsturm(witness,1,2)!=1 || graeffe_steps(witness)>12 || x^2*witness-polrecip(witness)!=(x-1)*salem5,error("regular attaining seed"));
  second=x^5*chi+chi_rows[1];
  if(!polisirreducible(second) || polsturm(second,1,2)!=1 || graeffe_steps(second)>12 || x^2*second-polrecip(second)!=(x-1)*salem19,error("second regular seed"));
  if(last_ratio(salem5)!=4295416174858593882605385/2694838366466057274805114 || last_ratio(salem5)>=min(radius^2,last_ratio(salem19)),error("regular determinant minimum"));
  old=interval_outputs(Set(Vec(terminal_seeds)));
  expanded=extend_search();
  hits=interval_outputs(expanded);
  halves=[[1,1,0,-1,-1,-1],[1,-1,1,-1,0,0,-1,1,-1,1],[1,0,0,-1,-1,0,0,1],[1,0,0,0,-1,-1],[1,-1,0,0,0,0,0,0,-1,1]];
  target=apply(v->Pol(concat(v,Vecrev(v[1..#v-1]))),halves);
  if(hits!=Set(target) || old!=hits,error("outputs through 61/50"));
  ratios=apply(last_ratio,target);
  if(vecmin(ratios)!=ratios[2] || ratios[2]>=(61/50)^2 || #select(r->r==ratios[2],ratios)!=1,error("interval determinant minimum"));
  if(polsturm(target[1],1,59/50)!=1 || sum(i=2,#target,polsturm(target[i],1,59/50)),error("interval root minimum"));
  print("Regular seeds: exactly two factors through 127/100; both minima attained by ",salem5,".");
  print("Extended tree: 11260 nodes, maximum depth 45, 1145 integral Pisot terminals.");
  print("All Pisot seeds through 1.89 and 1.933: five factors through 61/50, minimum ratio ",ratios[2],".");
};

iferr(check_shift_two(),failure,print(failure);quit(1));
