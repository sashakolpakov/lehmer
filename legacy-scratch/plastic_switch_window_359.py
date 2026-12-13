from pathlib import Path
exec(open(Path(__file__).resolve().with_name('plastic_one_359.py')).read().split("M=np.zeros")[0])
core=R-{zero}; delta={(v,b):u for v in core for b,u in edges[v] if u in core}
def end(v,word):
 for b in word:
  v=delta.get((v,b))
  if v is None:return
 return v
hot={}
for v in sorted(core):
 for a in range(2):
  s=end(v,[1,a,0,0])
  if s is not None and s==end(v,[0,a,1,1]):hot[v]=(a,s)
reach={start}
for j in range(21):
 print(j,len(reach),next((v for v in sorted(reach) if v in hot),None))
 reach={u for v in reach for b,u in edges[v] if u in core}
print('hot',hot)
