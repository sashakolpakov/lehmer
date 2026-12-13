from collections import defaultdict
import numpy as np, random
random.seed(22)
for k in range(3,9):
 for _ in range(12000):
  gens=[(random.randrange(-5,6),random.randrange(6)) for j in range(k)]
  if (0,0) in gens:continue
  b=1+sum(abs(r)+abs(s) for r,s in gens)
  S0={(0,0)}
  for i,j in gens:S0|={(v+i,w+j) for v,w in S0}
  a0=min(v for v,w in S0); a1=min(w for v,w in S0); S={v-a0+b*(w-a1) for v,w in S0}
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
   print('binary-generator example',b,gens,W,K,len(ss),max(abs(np.linalg.eigvals(M))),flush=True);quit()
 print(k,flush=True)
