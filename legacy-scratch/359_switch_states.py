from collections import deque
import numpy as np
from scipy.sparse import dok_matrix
from scipy.sparse.linalg import eigs
def machine(k):
  start=(k+1,k+1); states=[start]; ids={start:0}; edge=[]
  for a,b in states:
    row=[]
    for s in (0,1):
      for c in (0,1):
        if (s and a<k) or (c and b<k) or s-c+(b in (1,k)) not in (0,1):continue
        state=(1 if s else min(a+1,k+1),1 if c else min(b+1,k+1))
        if state not in ids:ids[state]=len(states);states.append(state)
        row.append(ids[state])
    edge.append(row)
  return states,edge
if __name__=='__main__':
 for k in (2,3,4,5,6,8,12,16,32):
  st,edges=machine(k); A=dok_matrix((len(st),len(st)),dtype=float)
  for i,row in enumerate(edges):
    for j in row:A[i,j]+=1
  A=A.tocsr();rho=eigs(A,k=1,which='LM',return_eigenvectors=False)[0].real
  print(k,len(st),rho,np.log2(rho))
