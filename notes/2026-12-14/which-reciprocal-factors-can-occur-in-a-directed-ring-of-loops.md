# Which reciprocal factors can occur in a directed ring of loops?

Take $s\ge2$ disjoint directed simple cycles of lengths $u_1,\ldots,u_s$. Choose one vertex on each cycle and join the chosen vertices in cyclic order by directed paths whose interior vertices are new and pairwise disjoint, of total length $w\ge s$. If $A$ is the adjacency matrix, the walk generating function $(I-tA)^{-1}$ has determinant denominator

```math
 F(t)=\det(I-tA)=\prod_{i=1}^s(1-t^{u_i})-t^w .
```

Indeed the vertex-disjoint cycle collections are subsets of the original loops and the single circuit made of the paths. Let $P$ be a monic reciprocal nontorsion irreducible factor of degree $d\ge8$. Write $e$ for the number of its roots outside the unit circle. The other factors of $F$ can have arbitrary signatures.

Every such factor requires $s$ even and $\sum_i u_i=2w$. For $w\ge32$ it satisfies

```math
e>\frac{w}{4s\log(1+2w/s)}
     \left(\frac{\log\log(2w)}{\log(2w)}\right)^3.                 \tag{1}
```

Thus fixed bounds on $s,e$ give an effective degree cutoff. The same holds for growing bounds with $s e\log(1+2w/s)=o(w(\log\log w/\log w)^3)$ and a known onset for that comparison.

For $s=2$ and $e=1$, **the complete degree generating polynomial is $z^8+6z^{10}+2z^{14}+z^{16}$**. Thus the maximum degree is 16. Exactly one factor lies at measure at most $6/5$. It is Lehmer's degree-ten polynomial $L$, occurring at $(w,\min u_i)=(6,5),(7,3)$. The degree generating polynomial for distinct factors satisfying that measure cutoff is $z^{10}$. For the original determinant inequality $25\Delta_{d^2}(P)\le36\Delta_{d^2-1}(P)$ the generating polynomial is zero. In every realized host the remaining factors turn out to be cyclotomic. This recovers the degree-eight-and-above members of the length-five Salem polynomial list from the weaker hypothesis that the host merely contains a Salem factor. [Original determinant test](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [McKee and Smyth, definition and Theorem 1](https://arxiv.org/abs/2605.19013)

## Bounding every conjugate

Both $a$ and $a^{-1}$ satisfy $F=0$ at a root of $P$. The two equations give $a^{\sum u_i-2w}=(-1)^s$. Nontorsion gives the balance conditions and $d\le2w$. The graph is strongly connected and has row sums at most two. Its Perron root $\lambda$ is the unique real solution above one of

```math
                 \lambda^{-w}=\prod_i(1-\lambda^{-u_i}).
```

The two sides are strictly decreasing and increasing, respectively. Every root of $P$ is an eigenvalue of $A$, since its reciprocal is a zero of $F$. In particular all its conjugates have modulus at most $\lambda\le2$. Put $h=\log\lambda$ and $a=w/s$. We have $1\ge e^{ah}(1-e^{-h})\ge e^{ah}h/2$. Hence $(ah)e^{ah}\le2a$, which implies $ah\le\log(1+2a)$. Using $\log M(P)\le eh$ in Voutier's strict lower bound gives (1). For $8\le d\le2w$, $w\ge32$, the minimum of $\log\log d/\log d$ is attained at the larger endpoint, as follows by differentiation and comparison at 8 and 64. [Voutier, Theorem](https://arxiv.org/abs/1211.3110)

## Two loops and one exterior root

Write $u=\min u_i$ and $k=w-u$. The centered equation is $t^w+t^{-w}-(t^k+t^{-k})=1$. A real root below $-1$ requires both $w,k$ even, by comparing the signs and the strictly increasing values $b^j+b^{-j}$ for $b>1$, $j\ge0$. Its absolute value is then $\lambda$. Thus every one-exterior factor here is the minimal polynomial of the Salem number $\lambda$ or its reflection. The right side of (1) for $s=2$ exceeds one at $w=5000$ and increases thereafter: its logarithmic derivative with respect to $\log w$ is at least $1-4/\log w$. Therefore $w<5000$, $d<10000$ and $h>1/300$ by Voutier.

Put $y=\lambda^w$. The longer loop has length at least $w$, so $1\ge(y-1)(1-e^{-uh})$ and $y\le2+1/h$. The trace $y+1/y$ has degree $d/2$: the positive powers of a Salem number have the same degree, since no nontrivial torsion ratio occurs between its conjugates. Indeed any such pair can be sent by a field embedding to a pair that includes the unique exterior root. For each of the other $l=d/2-1$ trace conjugates the centered equation gives a value in $[-1,2]$, by adding one to a compact $k$-power trace and also using the compact $w$-power trace.

The compact Vandermonde determinant is at most $l^{l/2}2^{l-1}(3/4)^{l(l-1)/2}$. Replace the monomials in its columns by monic Chebyshev polynomials on $[-1,2]$, whose sup norms are $2(3/4)^j$ for $j\ge1$, and apply Hadamard. The remaining $l$ differences have size at most $y+2$. The full trace Vandermonde has absolute value at least $n^n/n!\ge2^{n-1}$ by Minkowski's discriminant bound for a totally real field of degree $n=l+1$. The last inequality follows by induction since $(1+1/j)^j\ge2$. Consequently

```math
                      1\le (y+2)\sqrt l\,(3/4)^{(l-1)/2}.              \tag{2}
```

The factor following $y+2$ decreases for $l\ge4$. Initially $y\le302$. At $l=60$ the right side of (2) is less than one, so $d\le120$ and Voutier gives $h>1/115$. Thus $y<117$ and $w<115\log117<548$. If $d\ge56$, then $l\ge27$. At $l=27$ and $y=6$ the right side of (2) is less than one, forcing $y>6$. Now $uh<\log(5/4)$ implies $u\le25$, and $wh>\log6>8\log(5/4)$ gives $w>8u$.

The following exact check covers $56\le d\le120$. It includes the redundant endpoint $w=548$. Since $\lambda>116/115$, evaluating the centered host in its original polynomial form at $116/115$ discards the pairs with a smaller Perron root. For every remaining pair factor $C_w-C_{w-u}-1$ over the integers, where $C_j(t+t^{-1})=t^j+t^{-j}$. The positive exterior trace is simple by the strict derivative in the loop equation. Hence its monic irreducible factor has negative value at 2. A Salem factor of degree $2n$ requires exactly $n-1$ distinct trace roots in $[-2,2]$. None of the 173 candidates has this property. Run the block with Python, python-flint and PARI/GP.

```python
from flint import fmpz_poly
from subprocess import run

x = fmpz_poly([0, 1])
C = [2 + 0*x, x]
for j in range(2, 549):
    C.append(x*C[-1] - C[-2])
a = [116**j for j in range(1097)]
b = [115**j for j in range(1097)]
checked, candidates = 0, []
for w in range(28, 549):
    for u in range(1, min(25, (w-1)//8) + 1):
        if (a[u]-b[u])*(a[2*w-u]-b[2*w-u]) >= a[w]*b[w]:
            continue
        checked += 1
        for f, multiplicity in (C[w] - C[w-u] - 1).factor()[1]:
            if 28 <= f.degree() <= 60 and f(2) < 0:
                candidates.append(f)
assert (checked, len(candidates)) == (4581, 173)
code = "".join(f"print(polsturm(({f}),[-2,2]));\n" for f in candidates)
out = run(["gp", "-fq"], input=code, text=True, capture_output=True, check=True)
counts = list(map(int, out.stdout.splitlines()))
assert not out.stderr and len(counts) == len(candidates)
assert all(n != f.degree()-1 for n, f in zip(counts, candidates))
```

The computation gives $d\le54$. At measure at most $6/5$ the exhaustive census through that degree leaves only $L,S$ and their reflections. Both Salem numbers exceed $7/6$, so *every* remaining Salem root, including those above $6/5$, has $\lambda>7/6$. Thus $y\le1+1/(1-\lambda^{-1})<8$ and $w\le13$. The following final divisions and Sturm counts compute the entire degree series and determine the small-measure placements. The same census excludes measures at most $6/5$ also in degrees four and six, so $w\le13$ covers those Salem factors as well. If a trace factor of degree $j\ge2$ has one root above two and all others in $(-2,2)$, its reciprocal lift has degree $2j$: the quadratic discriminant of the lift is negative at a compact real embedding. The check that there are $w-1$ distinct compact roots in each retained trace host proves the assertion about the cofactor. A negative exterior root contributes a reflection only when $w,u$ are both even. The exact native Gram ratio of $L$ is at least $1487/1000>36/25$. For all remaining factors Jensen's bound gives $\Delta_{d^2}/\Delta_{d^2-1}\ge M(P)^2>36/25$. [Bounded-degree census](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Exact Gram comparison](a-degree-cutoff-from-the-spectrum-of-an-integral-symmetric-matrix.md)

```gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
S=x^18-x^17+x^16-x^15-x^12+x^11-x^10+x^9-x^8+x^7-x^6-x^3+x^2-x+1;
res=List();
for(i=1,4,P=[L,subst(L,x,-x),S,subst(S,x,-x)][i];for(w=2,13,for(u=1,w,if(((1-x^u)*(1-x^(2*w-u))-x^w)%P==0,listput(res,[i,w,u])))));
if(Vec(res)!=[[1,6,5],[1,7,3]],error("placements"));
C=vector(14);C[1]=2;C[2]=x;for(i=3,14,C[i]=x*C[i-1]-C[i-2]);
G=Map();
checkhost(w,u)={
  my(F=C[w+1]-C[w-u+1]-1,ff=factor(F)[,1],f,j,g);
  for(i=1,#ff,f=ff[i];j=poldegree(f);
    if(j>=2 && subst(f,x,2)<0 && polsturm(f,[-2,2])==j-1,
      if(polsturm(F,[-2,2])!=w-1,error("cofactor"));
      g=simplify(x^j*subst(f,x,x+1/x));mapput(G,g,1);
      if(w%2==0 && u%2==0,mapput(G,subst(g,x,-x),1))))
};
for(w=2,13,for(u=1,w,checkhost(w,u)));
V=Vec(G);if(sum(i=1,#V,x^poldegree(V[i]))!=x^4+2*x^6+x^8+6*x^10+2*x^14+x^16,error("degrees"));
```

The two-loop test also applies to every monic reciprocal polynomial of coefficient length five with a Salem factor of any degree. A positive exterior root $b>1$ in the centered five-term equation forces the two inner signs to be negative, since $b^w+b^{-w}>b^k+b^{-k}\ge2$. This gives the balanced host above, taking $u=w-k$ and $w\ge2$. A negative exterior root is treated by reflection. The only other possible coefficient pattern is $T^{2w}\pm3T^w+1$; every root has a power in a quadratic reciprocal pair off the unit circle, which excludes a Salem factor. Thus a noncyclotomic cofactor cannot be concealed next to a Salem factor in a reciprocal length-five host.
