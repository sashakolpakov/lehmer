\\ Run with gp -fq verify_regular_pisot_shift_three.gp.

phiseed(r) = x^(r+1)-2*x^r+x-1;
psiseed(r) = x^(r+1)-sum(i=0,r,x^i);
phirows(r) = [[phiseed(r),g] | g <- [x^r-x^(r-1)+1,x^r-x+1,(x^r+1)*(x-1)]];
psirows(r) = [[psiseed(r),g] | g <- [x^(r+1)-1,(x^r-1)/(x-1)]];

tailcertificate(h,j,t) = {
  my(k=poldegree(h), B=x^3*h+sign(polcoef(j,0))*x^(k-poldegree(j))*polrecip(j));
  if(pollead(h)!=1 || !polcoef(j,0) || poldegree(j)>k,error("row not normalized"));
  if(subst(B,x,t)<0 && t^6*(-subst(B,x,t))>abs(subst(polrecip(B),x,t)),return(1));
  my(v=factor(B)[,1]);
  for(i=1,#v,if(v[i]!=x && !poliscyclo(v[i]),error("no tail certificate ",B)));
  return(0);
};

{
  my(t=11/10,q=189/100,C=x^4-x^3-2*x^2+1);
  my(chirows=[[C,x^3+x^2-x-1],[C,x^4-x^2+1]]);
  if(t^3<=(t*q-1)/(q-t)*(t+q)/(t*q+1),error("seed threshold"));
  if(q^6<=45 || 2-q-(q-1)/q^4<=1/25 || 1+q^(-4)>=27/25,error("phi bound"));
  if((2-q-q^(-4))/(q-1)<=7/200 || 1/((q-1)*q)>=1,error("psi bound"));
  if(subst(C,x,q)>=0,error("exceptional limit"));

  my(direct=chirows,transposed=List(),small=chirows,limits=[C]);
  for(r=1,6,small=concat(small,phirows(r));limits=setunion(Set(limits),[phiseed(r)]));
  for(r=1,5,small=concat(small,psirows(r));limits=setunion(Set(limits),[psiseed(r)]));
  for(r=1,3,direct=concat(direct,phirows(r)));
  for(r=1,2,direct=concat(direct,psirows(r)));
  direct=Set(select(row->polcoef(row[2],0)!=0,direct));
  my(ndirect=sum(i=1,#direct,tailcertificate(direct[i][1],direct[i][2],t)));
  if(#direct!=11 || ndirect!=10,error("direct tails"));

  for(m=1,5,forstep(u=-1,1,2,for(i=1,5,
    my(h=x^m*x*(x-2)+u*[x-1,x,x*(x-1),x*(x-1),1][i]);
    my(j=if(i<=3,x^m*(x-1),x^m)+u*[1,1-x,x-1,1-x,-1][i]);
    listput(transposed,[h,j]);
    for(r=3,4,
      my(row=if(i<=3,phirows(r)[i],psirows(r)[i-3]));
      my(H=x^m*row[1]+u*row[2]);
      if(x^if(i<=3,r-1,r)*h+j!=if(i<=3,H,(x-1)*H),error("transpose")))
  )));
  my(ntrans=sum(i=1,#transposed,tailcertificate(transposed[i][1],transposed[i][2],t)));
  if(#transposed!=50 || ntrans!=47,error("transposed tails"));

  small=Set(small);
  my(seeds=Set(limits),factors=Set([]));
  for(i=1,#small,for(m=0,5,forstep(u=-1,1,2,
    my(H=x^m*small[i][1]+u*small[i][2]);if(poldegree(H)<1,next);
    my(v=factor(H)[,1]);
    for(j=1,#v,my(p=v[j]);
      if(p!=x && pollead(p)==1 && !poliscyclo(p) && polsturm(p,1,+oo),
        seeds=setunion(seeds,[p])))
  )));
  for(i=1,#seeds,my(p=seeds[i],v=factor(x^3*p+sign(polcoef(p,0))*polrecip(p))[,1]);
    for(j=1,#v,if(!poliscyclo(v[j]),
      if(!polsturm(v[j],t,+oo),error("missing exterior root ",p,v[j]));
      factors=setunion(factors,[v[j]]))));
  if(#small!=27 || #seeds!=200 || #factors!=114,error("finite rectangle"));
  print("direct tails ",ndirect," extrapolated and ",#direct-ndirect," cyclotomic");
  print("transposed tails ",ntrans," extrapolated and ",#transposed-ntrans," cyclotomic");
  print("finite rectangle ",#small," rows, ",#seeds," seeds, ",#factors," factors");
}
