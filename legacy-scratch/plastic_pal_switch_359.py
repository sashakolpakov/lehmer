from pathlib import Path
exec(open(Path(__file__).resolve().with_name('plastic_one_359.py')).read().split("M=np.zeros")[0])
d={(start,0)}
for length in range(1,39):
 d={(u,w+(b<<(length-1))) for v,w in d for b,u in edges[v] if u in R and u!=zero}
 loop=[w for v,w in d if v==start]
 if not loop:continue
 for sigma in (1,-1):
    seen={}
    for w in loop:
      rev=int(f'{w:0{length}b}'[::-1],2)
      # free integer-palindromicity needs coefficient check, so use base 3 halfword
      key=tuple(((w>>i)&1)-sigma*((w>>(length-1-i))&1) for i in range((length+1)//2))
      if key in seen:
        a=seen[key]; print('hit',length,sigma,[i for i in range(length) if (a>>i)&1],[i for i in range(length) if (w>>i)&1],flush=True);quit()
      seen[key]=w
 print(length,len(loop),flush=True)
