from collections import defaultdict
from itertools import groupby
from bisect import bisect_left
from operator import itemgetter
from functools import lru_cache
D=10**10
lo=8501371309
hi=8501371310
half_x=3*D//5
half_y=9*D//20
@lru_cache(None)
def rects(k):
  g1,g2=[D],[D]
  for i in range(1,2*k+1):
    g1.append(lo**i//D**(i-1))
    g2.append(-((-hi**i)//D**(i-1)))
  shifts=[(0,0,0,0)]; result=[]
  for j in range(k):
    shifts=[(a+(g1[j] if s==1 else -g2[j]),b+(g2[j] if s==1 else -g1[j]),c+(g1[2*j] if s==1 else -g2[2*j]),d+(g2[2*j] if s==1 else -g1[2*j])) for (a,b,c,d) in shifts for s in [-1,1]]
    bx=half_x*g1[j+1]//D
    by=half_y*g1[2*j+2]//D
    result.extend((b-bx,a+bx,d-by,c+by) for a,b,c,d in shifts if b-bx<half_x and a+bx>-half_x and d-by<half_y and c+by>-half_y)
  return result

def cover(k,shrink=0):
  boxes=[(max(-half_x,a+shrink),min(half_x,b-shrink),max(-half_y,c+shrink),min(half_y,d-shrink)) for a,b,c,d in rects(k)]
  boxes=[(a,b,c,d) for a,b,c,d in boxes if a<b and c<d]
  bounds=sorted(set([-half_y,half_y]+[v for _,_,c,d in boxes for v in (c,d)]))
  idx={v:j for j,v in enumerate(bounds)}; n=len(bounds)-1
  mins=[0]*(4*n+4);offset=[0]*len(mins)
  def update(l,r,ql,qr,i,amt):
    if ql<=l and r<=qr:
      mins[i]+=amt;offset[i]+=amt;return
    mid=(l+r)//2
    if ql<mid:update(l,mid,ql,qr,2*i,amt)
    if qr>mid:update(mid,r,ql,qr,2*i+1,amt)
    mins[i]=offset[i]+min(mins[2*i],mins[2*i+1])
  events=sorted((x,idx[c],idx[d],s) for a,b,c,d in boxes if a<b and c<d for x,s in [(a,1),(b,-1)])
  xprev=-half_x
  for x, group in groupby(events,key=itemgetter(0)):
     if x>xprev and mins[1]==0:return False
     for _,l,r,s in group:update(0,n,l,r,1,s)
     xprev=x
  return xprev==half_x

if __name__=='__main__':
  for k in range(11,16): print(k,len(rects(k)),cover(k),flush=True)
  for k in [14,15]:
   if cover(k):
    l,r=0,D//100
    while r-l>1:
     mid=(l+r)//2
     if cover(k,mid):l=mid
     else:r=mid
    print(k,'maximum inward-coverage ticks',l,flush=True)
