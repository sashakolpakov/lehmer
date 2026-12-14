\\ Run with gp -fq verify_pisot_shift_minimum.gp.
\\ Each vector lists coefficients starting with the highest power.
default(nbthreads,1);
default(parisize,64000000);
seed3 = [\
  [1, 0, -1, -2, -3, -3, -2, -1],\
  [1, -1, -1, -1, 0, 0, -1, -1, -1],\
  [1, -1, -1, 0, -1, -1, 0, -1, -1],\
  [1, -1, -1, 0, 0, 0, 1, 0, -1],\
  [1, -1, 0, -1, -1, -1, -1, 0, -1],\
  [1, 0, -1, -2, -2, -2, -2, -2, -1],\
  [1, -1, 0, -1, -1, -1, -1, -1, 0, -1],\
  [1, 0, -1, -2, -2, -2, -2, -2, -2, -1],\
  [1, -1, -1, 0, 0, 0, -1, 0, 0, 0, 0, -1],\
  [1, -1, 0, -1, -1, 0, -1, 0, 0, -1, 0, -1],\
  [1, 0, -1, -2, -2, -2, -2, -2, -2, -2, -2, -1],\
  [1, -2, 1, -1, 1, -1, 0, 1, -1, 1, -1, 1, -1],\
  [1, 0, -1, -2, -2, -2, -2, -2, -2, -2, -2, -2, -1],\
  [1, -1, -1, 0, 0, 0, 0, -1, -1, 0, 0, 0, 0, -1],\
  [1, -1, 0, -1, -1, 0, -1, 1, 0, 0, 0, -1, 0, -1],\
  [1, -1, -1, 0, -1, 1, 1, -1, 0, -1, -1, 1, 0, 0, 0, -1],\
  [1, -1, -1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, -1],\
  [1, -1, 0, -1, -1, 0, -1, 1, 0, 1, 0, 0, 0, -1, 0, -1],\
  [1, -2, 1, -1, 0, 1, -1, 1, 0, -1, 1, -1, 0, 1, -1, 1, -1],\
  [1, -2, 1, -1, 0, 1, 0, 0, 0, -1, 0, 0, 0, 1, -1, 1, -1],\
  [1, -2, 1, -1, 1, -1, 1, -1, 0, 1, -1, 1, -1, 1, -1, 1, -1],\
  [1, -2, 2, -3, 2, -2, 1, 0, 0, 1, -1, 2, -2, 2, -2, 1, -1]];
seed4 = [\
  [1, -1, -1, 0, 0, 1, 0, -1],\
  [1, -1, 0, -1, 0, -1, 0, -1],\
  [1, 0, -1, -1, -1, -1, -1, -1],\
  [1, -1, 0, -1, 0, -1, 0, -1, 0, -1],\
  [1, 0, -1, -1, -1, -1, -1, -1, -1, -1],\
  [1, 0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]];

\\ Schur's root count on a circle without boundary roots.
\\ A completed recursion certifies the absence of boundary roots as well.
disk_count(P) = {
  my(d=poldegree(P), a=pollead(P), b=polcoef(P,0), Q);
  if(!d,return(0));
  if(abs(a)==abs(b),error("singular Schur step"));
  if(abs(a)<abs(b),return(d-disk_count(polrecip(P))));
  Q=(a*P-b*polrecip(P))/x;
  return(1+disk_count(Q/content(Q)));
};

gram_ratio(P) = {
  my(d=poldegree(P), k=d^2, Z=P*polrecip(P));
  my(G=matrix(k,k,i,j,polcoef(Z,d+abs(i-j))));
  return(matdet(G)/matdet(G[1..k-1,1..k-1]));
};

gram_minor(P,k) = {
  my(d=poldegree(P), power=matcompanion(P^2)^k);
  return(matdet(matrix(d,d,i,j,power[d+i,d+j])));
};

dilation_threshold_sign(P,j) = {
  my(k=j*poldegree(P)^2);
  return(sign(25*gram_minor(P,k)-36*gram_minor(P,k-1)));
};

check_band(rows,n,seen) = {
  my(A,F,factors,P,b=13/10,t=61/50);
  if(#Set(rows)!=#rows,error("duplicate seed"));
  for(i=1,#rows,
    A=Pol(rows[i]);
    if(!polisirreducible(A)||abs(polcoef(A,0))!=1||pollead(A)!=1||
       disk_count(subst(A,x,(999/1000)*x))!=poldegree(A)-1||
       subst(A,x,1)>=0,error("seed is not certified Pisot"));
    F=x^n*A+sign(polcoef(A,0))*polrecip(A);
    factors=factor(F)[,1];
    my(marked=select(f->!poliscyclo(f),Vec(factors)));
    if(#marked!=1,error("nontorsion factor"));
    P=marked[1];
    if(polsturm(P,[11/10,b])!=1||subst(P,x,11/10)==0||
       subst(P,x,b)==0,error("root outside published band"));
    if(n==4&&poldegree(P)>10,error("shift-four degree"));
    if(n==3&&poldegree(P)>18,error("shift-three degree"));
    if(polsturm(P,[11/10,t])==1,seen=setunion(seen,[P]));
  );
  return(seen);
};

{
if(#seed3!=22||#seed4!=6,error("Boyd counts"));
seen=check_band(seed3,3,[]);
seen=check_band(seed4,4,seen);
\\ These seven seeds and shifts are the complete remaining long-shift
\\ rectangle by the rational bounds in the preceding degree-cutoff note.
small=[x^3-x-1,x^4-x^3-1,x^5-x^4-x^3+x^2-1,x^3-x^2-1,x^6-x^5-x^4+x^2-1,x^5-x^3-x^2-x-1,x^7-x^6-x^5+x^2-1];
for(i=1,#small,for(n=5,8,forstep(s=-1,1,2,
  F=x^n*small[i]+s*polrecip(small[i]);
  fs=factor(F)[,1];
  for(j=1,#fs,P=fs[j];if(!poliscyclo(P)&&polsturm(P,[1,61/50])==1,
    seen=setunion(seen,[P]))))));
if(#seen!=5||sum(i=1,#seen,x^poldegree(seen[i]))!=2*x^10+x^14+2*x^18,error("measure count"));
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
if(!setsearch(seen,L),error("Lehmer factor missing"));
for(i=1,#seen,if(polsturm(seen[i],[1,59/50])!=(seen[i]==L),error("measure minimum")));

winner=x^18-x^17+x^16-x^15-x^12+x^11-x^10+x^9-x^8+x^7-x^6-x^3+x^2-x+1;
minratio=177026737615310940484504729769169044814119421796043357066828864602516865/119640742711887146656047441868708241099343595414825080930777214564429589;
if(gram_ratio(winner)!=minratio||minratio>=(61/50)^2,error("winning ratio"));
if(!setsearch(seen,winner),error("winner absent from band"));
G=0;
for(i=1,#seen,P=seen[i]; value=gram_ratio(P);
  if(P!=winner&&value<=minratio,error("minimum"));
  if(value<=(61/50)^2,G+=x^poldegree(P)));
if(G!=x^10+x^18,error("determinant count"));
if(select(P->polsturm(P,[1,6/5])==1,seen)!=Set([L,winner]),error("6/5 measure count"));
if(polsturm(L,[1,119/100])!=1||polsturm(winner,[1,119/100])!=1,error("padding bound"));
if(vector(2,j,dilation_threshold_sign(L,j))!=[1,-1]||
   vector(3,j,dilation_threshold_sign(winner,j))!=[1,1,-1],error("6/5 dilation thresholds"));
print("Verified the 6/5 measure count and the two first passing dilation indices.");
print("Verified 22 shift-three and six shift-four seeds, five factors at or below 61/50, unique degree-18 minimizer.");
}

\\ Cyclotomic factors of the plastic-seed hosts, by the shift modulo 360.
{
A=x^3-x-1; B=polrecip(A); cover=vector(360);
forstep(s=-1,1,2,
  my(c=vector(360),rows=List());
  for(q=1,288,if(eulerphi(q)>12,next);
    my(Phi=polcyclo(q),z=Mod(x,Phi),v=z^0,target=Mod(-s*B/A,Phi));
    for(r=0,q-1,
      if(v==target,
        listput(rows,[q,r]);
        if(360%q,error("period"));
        my(j=lift(z*Mod(deriv(B)/B-deriv(A)/A,Phi)));
        if(poldegree(j)<=0 && polcoef(j,0)>=8,error("multiplicity"));
        forstep(i=r,359,q,c[i+1]+=eulerphi(q)));
      v*=z));
  my(classes=vector(360));
  for(i=0,359,classes[1+(i+3-c[i+1])%360]=1);
  if(vecsum(classes)!=if(s==1,169,167),error("single-sign degree count"));
  cover+=classes);
if(sum(i=1,360,(cover[i]>0)!=(i%2==1)),error("even-degree coverage"));
for(i=1,2,t=[13/10,4/3][i];
  if(t^97*abs(subst(A,x,t))<=abs(subst(B,x,t)),error("plastic interval")));
print("Both plastic-seed signs together realize all 180 even residue classes modulo 360.");
}
