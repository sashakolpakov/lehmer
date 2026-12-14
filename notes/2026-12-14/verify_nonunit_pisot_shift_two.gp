\\ Run with gp -fq verify_nonunit_pisot_shift_two.gp.
default(nbthreads,1);
default(parisize,64000000);
radius = 5/4;
max_trace = radius + 1/radius;
seed_bound = 1 + max_trace;
streams = [2/(1-2*x-x^2), (2-x)/(1-3*x+x^2)];
start_level = 2;
nodes = 0;
pencil_stops = 0;
integral_terminals = 0;
stream_stops = List();
hits = List();

\\ Boyd's extremal polynomials, initialized by matching Taylor coefficients.
initial_polynomial(prefix, sign_value) = {
  my(n=#prefix, equations);
  equations=matrix(n,n,i,j,(i==j)-if(n-j+1<=i-1,sign_value*prefix[i-(n-j+1)],0));
  sign_value*x^n+Polrev(Vec(matsolve(equations,prefix~)));
};

next_coefficient(P,prefix,sign_value) = {
  my(n=#prefix);
  sign_value-sum(j=1,n,sign_value*polcoef(P,n-j)*prefix[n+1-j]);
};

record_terminal(D) = {
  my(P=D/pollead(D), H);
  if(denominator(P,1)!=1,return());
  integral_terminals++;
  H=x^2*P+sign(polcoef(P,0))*polrecip(P);
  while(subst(H,x,1)==0,H=divrem(H,x-1)[1]);
  if(polsturm(H,[1,radius]),listput(hits,P));
};

\\ Keep every pencil which might be positive semidefinite somewhere in [2,C].
possible_pencil(m) = {
  my(n=#m-1, U, L, at_two, at_max, detpol);
  U=matrix(n,n,i,j,m[abs(i-j)+1]);
  L=matrix(n,n,i,j,my(k=abs(i-j));if(k==0,-2*m[2],-m[k]-m[k+2]));
  at_two=2*U+L;
  at_max=max_trace*U+L;
  if(qfsign(at_max)[2]==0 || qfsign(at_two)[2]==0,return(1));
  detpol=matdet(at_two+(y-2)*U);
  if(detpol==0,return(1));
  polsturm(detpol,[2,max_trace])>0;
};

visit(prefix,m,D,E,previous_D,previous_E,previous_w,previous_wstar) = {
  my(n=#prefix,w,wstar,known,base,left,right,lower,upper);
  nodes++;
  if(subst(D,x,seed_bound)>0,return());
  w=next_coefficient(D,prefix,-1);
  wstar=next_coefficient(E,prefix,1);
  if(wstar-w<9/4 && n>=3,
    for(i=1,#streams,
      if(valuation(numerator(streams[i])-denominator(streams[i])*Polrev(prefix),x)>=n,
        listput(stream_stops,[i,n]);return())));
  known=sum(i=1,n,prefix[i]*m[n-i+2]);
  base=known-m[n+1];
  left=2*m[n+2];
  right=max_trace*m[n+2];
  lower=max(ceil(w),ceil(-max_trace-base-max(left,right)));
  upper=min(floor(wstar),floor((prefix[n]+1)*seed_bound));
  upper=min(upper,floor(max_trace-base-min(left,right)));
  for(value=lower,upper,
    my(new_m=concat(m,-value-known), new_prefix=concat(prefix,value),F,G);
    if(!possible_pencil(new_m),pencil_stops++;next);
    if(value==w,record_terminal(D);next);
    if(value==wstar,record_terminal(E);next);
    if(n==start_level,
      F=initial_polynomial(new_prefix,-1);G=initial_polynomial(new_prefix,1),
      F=(1+x)*D-x*previous_D*(value-w)/(prefix[n]-previous_w);
      G=(1+x)*E-x*previous_E*(wstar-value)/(previous_wstar-prefix[n]));
    visit(new_prefix,new_m,F,G,D,E,w,wstar)
  );
};

graeffe_test(P) = {
  my(d=poldegree(P),even_part,odd_part);
  for(i=0,20,
    if(2*abs(polcoef(P,d-1))>vecsum(apply(abs,Vec(P))),return(1));
    even_part=sum(j=0,d\2,polcoef(P,2*j)*x^j);
    odd_part=sum(j=0,(d-1)\2,polcoef(P,2*j+1)*x^j);
    P=(-1)^d*(even_part^2-x*odd_part^2)
  );
  0;
};

certify_factors(seeds,unit_seeds) = {
  my(F,marked,all=Set([]),low=Set([]));
  my(L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1);
  foreach(seeds,P,
    if(!polisirreducible(P) || pollead(P)!=1 || (abs(polcoef(P,0))==1)!=unit_seeds ||
       polsturm(P,[1,seed_bound])!=1 || !graeffe_test(P),error("Pisot certificate"));
    F=x^2*P+sign(polcoef(P,0))*polrecip(P);
    marked=select(R->!poliscyclo(R),Vec(factor(F)[,1]));
    if(#marked!=1,error("noncyclotomic factor"));
    my(R=marked[1]);all=setunion(all,[R]);
    if(polsturm(R,[1,61/50]),low=setunion(low,[R]))
  );
  if(select(R->polsturm(R,[1,59/50]),all)!=[L],error("minimum"));
  [all,low];
};

check() = {
  my(Q,A,F,B,all,low,seeds,nonunit_factors,unit_factors,d);
  for(i=1,2,
    Q=denominator(streams[i]); Q=Q/polcoef(Q,0); A=Q*streams[i];
    F=polrecip(Q); B=Q*F-A*x^(2-poldegree(A))*polrecip(A);
    if(B!=if(i==1,-(1-x^2)^2,(1-x)^4) ||
       Q+x^2*A!=(1-x)^(i+1),error("regular identity"))
  );
  for(u0=2,3,
    record_terminal(x-u0);
    for(u1=u0^2,floor((u0+1)*seed_bound),
      my(prefix=[u0,u1],m=[1,0,-u0,-u1]);
      if(possible_pencil(m),
        visit(prefix,m,initial_polynomial(prefix,-1),initial_polynomial(prefix,1),0,0,0,0)))
  );
  seeds=Set(Vec(hits));
  if([nodes,pencil_stops,integral_terminals,Vec(stream_stops),#hits,#seeds]!=
     [419,48,142,[[1,18],[2,33]],13,13],error("tree census"));
  nonunit_factors=certify_factors(seeds,0);
  all=nonunit_factors[1];low=nonunit_factors[2];
  if(sum(i=1,#all,x^poldegree(all[i]))!=3*x^10+x^12+x^14+x^16+2*x^18+x^20 ||
     sum(i=1,#low,x^poldegree(low[i]))!=2*x^10+x^14+2*x^18,error("degree counts"));
  print("419 nodes; width-one exits at 18 and 33; 13 seeds and nine factors through 5/4.");

  start_level=3; nodes=0; pencil_stops=0; integral_terminals=0;
  hits=List(); stream_stops=List();
  streams=concat([(1+u*x)/(1-2*x-u*x^3)|u<-[-1,1]],
                 [(1-u*x^2+u*x)/(1-2*x-u*x^2+u*x^3)|u<-[-1,1]]);
  for(i=1,#streams,
    Q=denominator(streams[i]); Q=Q/polcoef(Q,0); A=Q*streams[i]; d=poldegree(Q);
    F=polrecip(Q); B=Q*F-A*x^(d-poldegree(A))*polrecip(A);
    if(abs(polcoef(B,0))!=1 || !graeffe_test(F) || polsturm(F,1,+oo)!=1,
      error("unit stream pole or first deviation"));
    F=factor(Q+x^2*A)[,1];
    if(sum(j=1,#F,!poliscyclo(F[j])),error("unit stream host"))
  );
  for(u1=1,floor(2*seed_bound),if(u1==2,next);
    for(u2=ceil(u1^2/2),floor((u1+1)*seed_bound),
      if(u2==u1^2/2,record_terminal(-x^2+u1*x/2+1);next);
      my(prefix=[1,u1,u2],m=[1,0,-1,-u1,1-u2]);
      if(possible_pencil(m),
        visit(prefix,m,initial_polynomial(prefix,-1),initial_polynomial(prefix,1),0,0,0,0)))
  );
  seeds=Set(Vec(hits));
  if([nodes,pencil_stops,integral_terminals,Vec(stream_stops),#hits,#seeds]!=
     [1051,163,319,[[1,18],[3,26],[2,24],[4,41]],31,31],error("unit tree census"));
  unit_factors=certify_factors(seeds,1);
  if(unit_factors[2]!=low || #setminus(all,unit_factors[1]),error("unit factor comparison"));
  my(extra=setminus(unit_factors[1],all));
  if(#extra!=1 || poldegree(extra[1])!=22,error("additional degree"));
  print("1,051 nodes for norm-one seeds with u1 different from two; 31 seeds and ten factors.");
  print("Lehmer's polynomial is the unique factor below 59/50.");
};

iferr(check(),failure,print(failure);quit(1));
