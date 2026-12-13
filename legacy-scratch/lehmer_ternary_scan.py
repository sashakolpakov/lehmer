from itertools import product
for d in range(1,6):
 hist={}
 worst=[]
 top=0
 for end in [1,2]:
  for inner in product(range(3),repeat=d-1):
   pol=(end,)+inner
   x=(1,)+(0,)*(d-1)
   s={(0,)*d}
   for n in range(1,4*d+1):
    s|={tuple((a+b)%3 for a,b in zip(u,x)) for u in s}
    x=tuple(((x[j-1] if j else 0) - x[-1]*pol[j])%3 for j in range(d))
    if len(s)==3**d:break
   hist[n]=hist.get(n,0)+1
   if n>top: top=n;worst=[]
   if n==top:worst.append(pol)
 print(d,hist,worst[:4],flush=True)
