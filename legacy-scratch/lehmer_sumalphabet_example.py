from collections import defaultdict
import numpy as np, random
random.seed(22)
for k in range(3,9):
 for _ in range(4000):
  gens=[(random.randrange(5),random.randrange(5)) for j in range(k)]
  if (0,0) in gens:continue
  b=1+sum(r+s for r,s in gens)
  S={0}
  for i,j in gens:S|={v+i+b*j for v in S}
  if len(S)<3:continue
  W=len({a+b*c for a in S for c in S}); K=len(S)
  if W>=K*b:continue
  R=[(a%b,a//b) for a in S];start=tuple(sorted({j for _,j in R}));todo=[start];dfa={}
  while todo:
   st=todo.pop()
   if st in dfa:continue
   opts=defaultdict(set)
   for v in st:
    for i,j in R:opts[v+i].add(j)
   dfa[st]=[tuple(sorted(v)) for v in opts.values()]
   todo+=dfa[st]
   if len(dfa)>160:break
  if len(dfa)>160:continue
  ss=list(dfa);idx={s:j for j,s in enumerate(ss)};M=np.zeros((len(ss),len(ss)))
  for s,g in dfa.items():
   for v in g:M[idx[s],idx[v]]+=1
  if max(abs(np.linalg.eigvals(M))) > W/K+1e-7:
   print('binary-generator example',b,gens,sorted(S),W,K,len(ss),max(abs(np.linalg.eigvals(M))),flush=True);quit()
 print(k,flush=True)
