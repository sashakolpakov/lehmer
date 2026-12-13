import math
from collections import defaultdict,deque
import numpy as np
beta=1.3247179572447458; upper=1/(1-1/beta)
start=(1,0,0);zero=(0,0,0)
states=[start];ids={start:0}; edges={}
for t in states:
  vs=[]
  for bit in range(2):
    a,b,c=t
    u=(c,a+c-bit,b)
    v=sum(u[i]*beta**i for i in range(3))
    if -.00000001<=v<=upper+.00000001:
      if u not in ids:ids[u]=len(states); states.append(u)
      vs.append((bit,u))
  edges[t]=vs
R={zero}
while True:
 A=R|{v for v in states if any(u in R for _,u in edges[v])}
 if A==R:break
 R=A
st=[v for v in states if v in R]
M=np.zeros((len(st),len(st)))
for i,v in enumerate(st):
 for b,u in edges[v]:
  if u in R:M[i,st.index(u)]+=1
rho=max(abs(np.linalg.eigvals(M)))
print('all,core,entropy,log2,lambda',len(states),len(st),rho,math.log2(rho),math.log2(beta),flush=True)
print(st)
