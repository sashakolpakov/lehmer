import math
p=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
widths=list(range(12))
lo=1.17628
C=math.ceil(math.log(1/(1-1/lo),lo))
N=max(widths)+2*C+1
d=len(p)-1; powv=[tuple(int(j==i) for j in range(d)) for i in range(d)]
for k in range(d,N):powv.append(tuple(-sum(c*row[j] for c,row in zip(p,powv[k-d:])) for j in range(d)))
radix=1+4*sum(max(map(abs,v)) for v in powv)
powers=[sum(c*radix**i for i,c in enumerate(v)) for v in powv]
def words(start,end):
 a={0}
 for i in range(start,end): a |= {v+powers[i] for v in a}
 return a
a=words(0,C);b=words(C,2*C);center={0}
for L in widths:
 a|={y+powers[L+C] for y in a};b|={y+powers[L+2*C] for y in b};center|={y+powers[L+C] for y in center}
 print(L,len(a&b)-1,len(center)-1,len((a&b)-center))
