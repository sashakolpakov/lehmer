# Bounded-coefficient resultants on the logarithmic degree range

Let $P$ be the monic minimal polynomial of an algebraic unit, $d=\deg P$ and $H=\log M(P)\le1$. Uniformly for $N/(\log N)^2\le d\le N$ and all sufficiently large $N$, every polynomial $W$ of degree at most $N$ with coefficients of absolute value at most $B$, $B>0$, satisfies
~~~math
 |\operatorname{Res}(P,W)|
       \ \le\ \exp(NH)\big[B\sqrt N\,(\log N)^C\big]^d                 \tag{1}
~~~
with an absolute $C$. For $d<N/(\log N)^2$ the elementary bound is $\exp(NH)[B(N+1)]^d$. The square-root exponent in (1) comes from simultaneous sampling at almost all conjugates. The estimate handles an arbitrary bounded word difference, including those chosen after the prime and support are known.

## Root counts in short angular intervals

Partition the circle into $N$ equal arcs; here and below one can take $N$ integral. Let $b=(\log N)^4/N$. Call a root close to the circle if $|\log|\alpha||\le b$. Since $P$ is a unit, the sum of $|\log|\alpha||$ over its roots is $2H$. Thus the roots outside this annulus number $O(N/(\log N)^4)=O(d/(\log N)^2)$. The close roots in any single arc have mutual distances at most $C_0 b$.

An arc is crowded if it contains $s>(\log N)^{10}$ close roots. In the Vandermonde determinant on all $d$ roots, replace the evaluation rows of each crowded arc by their Newton divided-difference rows in any order. The original determinant is the new one times the products of pair differences within each such arc, up to sign. In its row of order $k$, the divided difference of $z^j$ vanishes for $j<k$ and otherwise is the complete homogeneous polynomial of degree $j-k$ in the first $k+1$ nodes. This follows by taking the divided difference of $(1-tz)^{-1}$ and comparing powers of $t$. There are $\binom{j}{k}$ terms, each of size at most $\exp(db)$. The row norm is therefore at most $\sqrt d\exp(db)\binom{d}{k}$. Each unmodified row has norm at most $\sqrt d\max(1,|\alpha|)^d$. By Hadamard, the logarithm of the original absolute determinant is at most
~~~math
 \frac d2\log d+dH+d^2b+
   \sum_{\mathrm{crowded\ arcs}}\ \sum_{k=1}^{s-1}
                         k\log(C_0 e d b/k).                            \tag{2}
~~~
Here the powers of $C_0 b$ account for every pair within each arc.

For a crowded arc the inner sum is at most $-c s^2$ for large $N$ with an absolute $c>0$. In fact $A=C_0e d b\ll(\log N)^4$, and the entire positive part $\sum_{k<A}k\log(A/k)$ is $O(A^2)$, using $\log(A/k)\le A/k$. The terms $s/2\le k<s$ each have $\log(A/k)\le-1$ and outweigh that cost. On the other hand the square of the determinant has absolute value at least one by the nonzero integral discriminant. Since $d^2 b\le d(\log N)^4$, (2) shows that $\sum_{\rm crowded}s^2\ll d(\log N)^4$. Removing those arcs discards at most $O(d/(\log N)^6)$ further roots.

The remaining set $G$ consequently has size $D=d-O(d/(\log N)^2)$, and no arc contains more than $(\log N)^{10}$ of its arguments. This bound is on occupancy with multiplicity, including roots of different modulus on a common ray.

## Bounding the evaluations from partial sums

Write $Q(\theta)=\sum_{j=0}^N b_j e^{ij\theta}$, $|b_j|\le B$, and $Q_k$ for its partial sums through $k$. For $0\le r\le1$, partial summation shows that $|\sum b_j r^j e^{ij\theta}|\le\max_{k\le N}|Q_k(\theta)|$. Subdivide the padded coefficient list into dyadic intervals, to the next power of two. Each partial sum breaks into at most $O(\log N)$ such intervals. At most $O(\log N)$ levels are used and at each level the coefficient intervals are disjoint.

For any interval polynomial $f(\theta)$ of this subdivision and any arc $I$ of length $l=2\pi/N$, the fundamental theorem of calculus and Cauchy–Schwarz give
~~~math
 \sup_I|f|^2\le \frac2l\int_I |f|^2+2l\int_I |f'|^2 .
~~~
Indeed start at a point with $|f|^2$ no greater than its average on $I$. Summing over arcs and applying Parseval bounds the sum of those suprema by $C_1N$ times the coefficient square sum of $f$. Thus summing instead over the arguments of $G$ costs at most an additional $(\log N)^{10}$. Cauchy–Schwarz for the partial-sum decomposition, followed by summation over its levels, now gives
~~~math
 \sum_{\alpha\in G}\max_{k\le N}|Q_k(\arg\alpha)|^2
           \ \ll\ N(\log N)^{12}\sum_{j=0}^N|b_j|^2.
~~~

Apply this bound to $W$ and its degree-$N$ reverse, using reflected angles for the latter on expanding roots. Reflection preserves the arc occupancy bound up to a factor two at arc endpoints. If $b_j$ are the coefficients of $W$, the normalized values $|W(\alpha)|/\max(1,|\alpha|)^N$ on $G$ consequently have square sum $O(B^2N^2(\log N)^{12})$. Their geometric mean is at most $C_2 BN(\log N)^6/\sqrt D\ll B\sqrt N(\log N)^7$. On each discarded root the normalized value is at most $B(N+1)$. The fraction discarded is $O((\log N)^{-2})$, so its cruder bound costs a factor $\exp(O(1/\log N))$ in the geometric mean. Restoring the normalizing factors proves (1).

## A coefficient square-norm bound at every degree

Write $\|W\|_2$ for the Euclidean norm of the coefficient vector. For every $2\le d\le N$ one has the stronger estimate
~~~math
 |\operatorname{Res}(P,W)|\ \le\ e^{NH}
       \left[C\sqrt{N/d}\,(\log(2d))^6\,\|W\|_2\right]^d.           \tag{3}
~~~
To prove this, run the root-count argument above with its partition parameter equal to $d$, irrespective of the degree of $W$. The resulting $D=d-O(d/(\log d)^2)$ good roots have at most $(\log d)^{10}$ arguments on each of the $d$ arcs. Bounded degrees can be handled by increasing $C$ and taking the trivial bound $\sqrt{N+1}\,\|W\|_2$ per normalized value.

Set $R=1+1/N$. For $z=re^{i\theta}$, $r\le1$, the Poisson formula on radius $R$ and Cauchy–Schwarz bound $|W(z)|^2$ by the boundary average of $|W(R e^{it})|^2$ against the kernel $P_{r/R}(\theta-t)$. For the angular distance $h\in[0,\pi]$ to zero and $0\le u\le1/R$, this kernel is at most $C_1\min(N,1/h)$ with $1/0=\infty$. Indeed $P_u(h)=(1-u^2)/((1-u)^2+4u\sin^2(h/2))$; for $u\ge1/2$ use the larger of the two denominator terms, and for $u<1/2$ the kernel is bounded.

At a fixed boundary point, sum the kernels from the good nodes with modulus at most one. Those in its arc and the two adjacent arcs cost $O(N(\log d)^{10})$. Arcs $j\ge2$ positions away, using circular distance, cost $O((d/j)(\log d)^{10})$ each. Thus the sum is $O((N+d\log(2d))(\log d)^{10})$. On the exterior nodes apply this estimate to the degree-$N$ reverse at $1/\alpha$, whose reflected angular occupancy at most doubles. Parseval on $R$ bounds both boundary square integrals, with normalized angular measure, by $e^2\|W\|_2^2$. If
~~~math
             U_\alpha = |W(\alpha)|/\max(1,|\alpha|)^N ,
~~~
the good-node geometric mean is therefore at most
~~~math
 \left(D^{-1}\sum_{G} U_\alpha^2\right)^{1/2}
     \le C_2\sqrt{N/d}\,(\log(2d))^6\,\|W\|_2 .
~~~
For any discarded node the trivial bound on $U_\alpha$ is at most $O(\sqrt d)$ times this last upper bound. Their proportion $O((\log d)^{-2})$ costs a bounded factor in the full geometric mean. Multiplying all the normalizations proves (3).

## Exact lifting of all bounded signed relations at a small support

At an odd prime $p$ set $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$. Let $g=n^{-1}\log|S_n(x)|$, where $S_n(x)$ counts distinct ordinary subset sums of the first $n$ powers. Fix $0<\epsilon<2\log2$. Suppose
~~~math
                  g\le(2\log2-\epsilon)\frac{\log\log n}{\log n}.
~~~
Then for all sufficiently large such primes there is a single monic irreducible nontorsion unit polynomial $P$ at $x$ with the following property. For **every** integer polynomial $W$ of degree at most $n+1$ and coefficient height at most any prescribed constant, $W(x)=0$ modulo $p$ exactly when $P$ divides $W$ over the rationals. One may also allow a height cap $\exp(o(\log n))$ fixed as a function of $n$.

Indeed the all-prime inverse gives $H\le g+o(g)$ and $(d/n)(v-\log v-O(1))\le g+O(g^3)$, $v=\log(1/g)$. Hence $d\log n/n\le 2\log2-\epsilon+o(1)$, since $v\ge(1-o(1))\log\log n$. Apply (1) with $N=n+1$, or the elementary bound there when $d<N/(\log N)^2$. In either case the nonzero resultant would have logarithm strictly less than $\log p$ for large $p$. A common modular root would make it divisible by $p$, which proves the claim. [All-prime degree and measure inequality](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

In particular if any nonoriginal direction has no isolated point on the ordinary support, its rate satisfies
~~~math
                    \liminf_{p\to\infty} g\frac{\log n}{\log\log n}
                              \ge 2\log2 .
~~~
The same improvement applies to a different unsigned generator multiset presenting this support or an extra affine symmetry of it. All the native rigidity arguments use only relations of bounded height and degree at most $n+1$. [Isolated endpoints and uniqueness of presentations](which-directions-pair-every-ordinary-endpoint-at-one-prime.md)

## How sparse can a modular relation that fails to lift be?

Take any sequence of eligible prime multipliers with $n\to\infty$ and $g\to0$. Keep the polynomial $P$ supplied by the all-prime inverse above. A signed polynomial $W$ of degree at most $n+1$ with $s$ nonzero coefficients that vanishes modulo $p$ but does not lift must satisfy
~~~math
 \log 2\ \le\ O(g)+\frac{d}{2n}\log s
                   + O\!\left(\frac d n\log\log(2d)\right)+o(1).    \tag{4}
~~~
Indeed $\|W\|_2=\sqrt s$, and $\log p\le\log|\operatorname{Res}(P,W)|$. The term $(d/n)\log((n+1)/d)$ from (3) is $O(g)$ since $d/n\ll g/v$ and $t\log(1/t)$ is increasing near zero. This proves (4). In particular, along any sequence where $g\log\log n=o(v)$, such a relation must have
~~~math
               \log s\ \ge\ (2\log 2-o(1))\frac{\log(1/g)}{g}.
~~~
Here one uses $d/n\le(1+o(1))g/v$. Without the restriction $g\log\log n=o(v)$ the elementary bound $|\operatorname{Res}(P,W)|\le e^{(n+1)H}s^d$ always gives the same conclusion with $\log 2$ in place of $2\log 2$.
