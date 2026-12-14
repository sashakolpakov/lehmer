\\ Run with gp -q verify_irregular_pisot_shift_three.gp.
\\ Every stop in the recursion is an arithmetic or regular-family test.

seed_bound = 189/100;
regular_left = 186675/100000;
regular_right = 1866762/1000000;
phi1 = x^2-x-1;
phi2 = x^3-2*x^2+x-1;
psi2 = x^3-x^2-x-1;
phi3 = x^4-2*x^3+x-1;
width_one = [1/polrecip(phi1), (1-x^2)/polrecip(phi1), (1-x+x^2)/polrecip(phi2), (1-x)*(1+x^2)/polrecip(phi2), (1+x)/polrecip(psi2), (1-x^3)/polrecip(psi2)];

\\ The two endpoint polynomials from Boyd (1984), equations (1.2) and (1.3).
left_endpoint = Pol([1,-1,-1,-2,1,1,1,-1,-1,0,0,0,-1,0,0,1,-1,-1,-1,1,1,0,-1,-1]);
right_endpoint = Pol([1,-2,1,-1,-2,3,-3,3,1,-2,4,-4,1,0,-3,3,-2,1,1,-1,1,-1,1,-1,1,0,-2,2,-3,1,1,-2,4,-2,1,1,-3,2,-2,0,1,-1,1]);

\\ Construct D of degree n, with leading coefficient sign, such that
\\ D/(sign*D*) has the given n initial coefficients. Only used at n=3,4.
initial_polynomial(prefix, sign_value) = {
  my(n = #prefix, coefficients, equations);
  equations = matrix(n,n,i,j, (i==j) - if(n-j+1<=i-1,sign_value*prefix[i-(n-j+1)],0));
  coefficients = matsolve(equations, prefix~);
  sign_value*x^n + Polrev(Vec(coefficients));
};

next_coefficient(P, prefix, sign_value) = {
  my(n = #prefix);
  sign_value - sum(j=1,n,sign_value*polcoef(P,n-j)*prefix[n+1-j]);
};

regular_stream(prefix) = {
  my(partial = Polrev(prefix));
  for(i=1,#width_one,
    if(valuation(numerator(width_one[i])-denominator(width_one[i])*partial,x)>=#prefix, return(i))
  );
  0;
};

terminal_seeds = List();
node_count = 0;
maximum_depth = 0;
alpha3_stops = 0;
stream_stops = vector(6);
stream_levels = vector(6);

record_terminal(D) = {
  my(P = pollead(D)*D);
  if(denominator(P,1)==1 && subst(P,x,seed_bound)>=0 && polsturm(P,1,seed_bound)>0,
    listput(terminal_seeds,P)
  );
};

visit(prefix, lower, upper, previous_lower, previous_upper, previous_w, previous_wstar) = {
  my(n = #prefix, w, wstar, stream, next_lower, next_upper, last);
  node_count++;
  maximum_depth = max(maximum_depth,n);
  if(subst(lower,x,seed_bound)>0, return());
  if(subst(lower,x,regular_left)>0 && subst(upper,x,regular_right)>0,
    alpha3_stops++;
    return()
  );
  w = next_coefficient(lower,prefix,-1);
  wstar = next_coefficient(upper,prefix,1);
  if(wstar-w<9/4,
    stream = regular_stream(prefix);
    if(stream,
      stream_stops[stream]++;
      stream_levels[stream] = n;
      return()
    )
  );
  last = min(floor(wstar),floor((prefix[n]+1)*seed_bound));
  for(value=ceil(w),last,
    if(value==w, record_terminal(lower); next);
    if(value==wstar, record_terminal(upper); next);
    if(n==3,
      next_lower = initial_polynomial(concat(prefix,value),-1);
      next_upper = initial_polynomial(concat(prefix,value),1),
      next_lower = (1+x)*lower-x*previous_lower*(value-w)/(prefix[n]-previous_w);
      next_upper = (1+x)*upper-x*previous_upper*(wstar-value)/(previous_wstar-prefix[n])
    );
    visit(concat(prefix,value),next_lower,next_upper,lower,upper,w,wstar)
  );
};

enumerate_seeds() = {
  my(prefix, lower, upper);
  for(first=1,3,
    for(second=ceil(first^2/2),floor((first+1)*seed_bound),
      if(second==first^2/2, record_terminal(-x^2+(first/2)*x+1); next);
      prefix = [1,first,second];
      lower = initial_polynomial(prefix,-1);
      upper = initial_polynomial(prefix,1);
      visit(prefix,lower,upper,0,0,0,0)
    )
  );
};

\\ Root-squaring and strict coefficient dominance give an independent
\\ unit-circle count for each retained polynomial.
graeffe_steps(P) = {
  my(n = poldegree(P), even_part, odd_part, steps = 0);
  while(2*abs(polcoef(P,n-1))<=vecsum(apply(abs,Vec(P))),
    even_part = sum(j=0,n\2,polcoef(P,2*j)*x^j);
    odd_part = sum(j=0,(n-1)\2,polcoef(P,2*j+1)*x^j);
    P = (-1)^n*(even_part^2-x*odd_part^2);
    steps++
  );
  steps;
};

small_outputs(seeds, shift, radius) = {
  my(hits = List(), host);
  for(i=1,#seeds,
    forstep(sign_value=-1,1,2,
      host = x^shift*seeds[i]+sign_value*polrecip(seeds[i]);
      while(subst(host,x,1)==0,host=divrem(host,x-1)[1]);
      if(polsturm(host,1,radius),listput(hits,[seeds[i],sign_value]))
    )
  );
  Vec(hits);
};

check() = {
  my(seeds, max_graeffe, control_seed, lehmer_polynomial);
  if(polsturm(left_endpoint,1,regular_left)!=1 || polsturm(right_endpoint,regular_right,2)!=1,
    error("Boyd interval endpoints")
  );
  enumerate_seeds();
  seeds = Set(Vec(terminal_seeds));
  if([node_count,maximum_depth,alpha3_stops,stream_stops,#seeds]!=[5089,42,22,[1,1,1,1,1,1],630],
    error("enumeration totals")
  );
  if(#seeds!=#terminal_seeds || vecmax(apply(poldegree,seeds))!=42,error("terminal degrees or repetitions"));
  if(sum(i=1,#seeds,!polisirreducible(seeds[i]) || polsturm(seeds[i],1,seed_bound)!=1),error("seed minimal polynomial"));
  max_graeffe = vecmax(apply(graeffe_steps,seeds));
  if(max_graeffe!=14,error("seed root-squaring count"));
  if(#small_outputs(seeds,3,11/10),error("shift-three output in (1,11/10]"));
  if(#small_outputs([phi1,phi2,psi2,phi3],3,11/10),error("limit seed"));
  if(#small_outputs([x-2],3,11/10),error("integer seed"));
  control_seed = x^7-sum(j=0,5,x^j);
  lehmer_polynomial = x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
  if(small_outputs(seeds,4,6/5)!=[[control_seed,-1]] || x^4*control_seed-polrecip(control_seed)!=(x-1)*lehmer_polynomial,
    error("positive shift-four control")
  );
  print("Visited ",node_count," nodes; maximum depth ",maximum_depth,".");
  print("Regular stops: ",alpha3_stops," interval nodes, six stream levels ",stream_levels,".");
  print(#seeds," distinct Pisot terminals; maximum degree 42, maximum Graeffe steps ",max_graeffe,".");
  print("Zero shift-three hits in (1,11/10]; the positive shift-four control recovered Lehmer's polynomial.");
};

iferr(check(),failure,print(failure);quit(1));
