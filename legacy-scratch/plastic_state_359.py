import math
from collections import deque,Counter,defaultdict
from fractions import Fraction
import numpy as np
from sympy import symbols,Poly,Matrix,factor
lo=Fraction(132471795724,100000000000); hi=Fraction(132471795725,100000000000)
assert lo**3-lo-1<0<hi**3-hi-1
val=lambda t,x:sum(a*t**j for j,a in enumerate(x))
# R=beta/(beta-1)=? (beta-1)^-1=(beta^2+beta) because (b-1)(b²+b)=b³-b=1. R=b³+b²=1+b+b².
assert True
R=(1,1,1); zero=(0,0,0)
def sgn(x):
 if x==zero:return 0
 l=sum(z*(lo if z>0 else hi)**j for j,z in enumerate(x));h=sum(z*(hi if z>0 else lo)**j for j,z in enumerate(x))
 assert l*h>0,x
 return 1 if l>0 else -1
def next_(x,b):return (x[2],x[0]-b+x[2],x[1])
def inside(x):return sgn(x)>=0 and sgn(tuple(c-a for c,a in zip(R,x)))>=0
start=(1,0,0); front=deque([start]); seen={start}; E={};pred=defaultdict(list)
while front:
 x=front.popleft();E[x]={}
 for b in range(2):
  v=next_(x,b)
  if inside(v):
   E[x][b]=v;pred[v].append(x)
   if v not in seen:seen.add(v);front.append(v)
live={zero};f=deque([zero])
while f:
 v=f.popleft()
 for x in pred[v]:
  if x not in live: live.add(x);f.append(x)
print(len(seen),len(live),sum(len([v for v in vv.values() if v in live]) for k,vv in E.items() if k in live))
import networkx as nx
G=nx.DiGraph();G.add_nodes_from(live)
for x in live:
 for b,v in E[x].items():
  if v in live: G.add_edge(x,v,digit=b)
comps=sorted(nx.strongly_connected_components(G),key=len,reverse=True);print("SCCs",list(map(len,comps)))
t=symbols('t')
for comp in comps[:8]:
 A=nx.to_numpy_array(G,nodelist=list(comp)).astype(int)
 print(len(comp),max(np.abs(np.linalg.eigvals(A))),factor(Matrix(A).charpoly(t).as_expr()))
if __name__=='__main__':
 for x in sorted(live): print(x,E[x])
