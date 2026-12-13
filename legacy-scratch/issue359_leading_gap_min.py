from fractions import Fraction as F
P=(1,1,0,-1,-1,-1,-1,-1,0,1,1)
lower=F(117628,100000); upper=F(117629,100000)
def poly(t): return sum(a*t**i for i,a in enumerate(P))
assert poly(lower)<0<poly(upper)
for degree in range(11,33):
    D=degree; full=sum(upper**j for j in range(D-10));budget=full-lower**D
    assert full<(lower**D+lower**(D-10))
    residual=[int(i==D)-int(i<D-10) for i in range(D+1)]
    count=[0,0]
    def dfs(j,e):
        if e<0: return
        if j<0:
            count[0]+=1
            a=residual[:]
            for k in range(D-10,-1,-1):
                t=a[k+10]
                for i,b in enumerate(P):a[k+i]-=b*t
            if not any(a):count[1]+=1
            return
        for t in range(3):
            residual[j]=t-1;dfs(j-1,e-t*lower**j)
    dfs(D-11,budget)
    print(D,*count)
