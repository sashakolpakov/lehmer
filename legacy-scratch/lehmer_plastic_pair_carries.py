from collections import deque, Counter
from fractions import Fraction
from flint import acb_poly, acb, ctx, fmpz_poly
from time import monotonic
ctx.prec=96
p=fmpz_poly([-1,-1,0,1])
rev=fmpz_poly([-1,0,1,1])

def run(poly):
    coeff=tuple(map(int,poly.coeffs()[:-1]))
    d=len(coeff)
    roots=acb_poly(poly).roots(tol=1e-24)
    assert len(roots)==d
    cutoff=[(z,1/(abs(z)-1)) for z in roots if abs(z)>1 and not z.imag<0]
    powers=[([z**i for i in range(d)],lim) for z,lim in cutoff]
    def accept(v):
        for basis,lim in powers:
            val=sum((a*b for a,b in zip(v,basis) if a),acb(0))
            if abs(val)>lim: return False
        return True
    zero=(0,)*d
    pending=deque([zero]); idx={zero:0}; edges=[]; rejected=set()
    while pending:
        v=pending.popleft(); row=[]
        w=[a-v[-1]*b for a,b in zip((0,)+v[:-1],coeff)]
        for digit in (-1,0,1):
            t=tuple([w[0]+digit]+w[1:])
            if t not in idx:
                if t in rejected: continue
                if not accept(t):
                    rejected.add(t); continue
                idx[t]=len(idx); pending.append(t)
            row.append((idx[t],2 if digit==0 else 1))
        edges.append(row)
    back=[[] for _ in edges]
    for i,row in enumerate(edges):
        for j,_ in row: back[j].append(i)
    live={0}; pending=deque([0])
    while pending:
        t=pending.popleft()
        for j in back[t]:
            if j not in live: live.add(j); pending.append(j)
    ids={u:j for j,u in enumerate(sorted(live))}
    adj=[[(ids[v],w) for v,w in edges[u] if v in live] for u in sorted(live)]
    print('poly',poly,'reachable',len(edges),'live',len(adj),flush=True)
    v=[1]*len(adj)
    for k in range(1,257):
        b=[sum(w*v[j] for j,w in row) for row in adj]
        if k%32==0:
            ratios=[Fraction(y,x) for x,y in zip(v,b)]
            print(k,float(min(ratios)),float(max(ratios)), flush=True)
        v=b
    return adj
if __name__=='__main__':
    run(p)
    run(p*rev)
