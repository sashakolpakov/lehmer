# Using an arc of conjugates to bound disjoint signed representations

Let $P_D(T)=T^D-T-1$ for $D\ge2$, and let $\alpha$ be any root. There is an absolute constant $C$ such that at every width at most $C$ pairwise disjoint sets of positive exponents can each give a signed representation of $1$ at $\alpha$. The same bound, after increasing $C$ once, holds at $\alpha^{-1}$. Every conjugate approaches the unit circle uniformly as $D\to\infty$. Thus the bound on disjointness uses cancellation between conjugates even where no single conjugate gives a uniform bound. The first-fit partition then gives $Y_n(\alpha)\ge 2^{n/(C+1)}$ for the original binary sums. [First-fit partition](disjoint-one-sided-representations-of-one-in-a-slow-power-list.md)

For any root $z$ with $|z|<1$, the equation gives $|z|^D=|1+z|\ge1-|z|$. For any root with $|z|\ge1$, it gives $|z|^{D-1}\le2$. These two bounds prove the uniform convergence of the radii to one. Selmer proved that $P_D$ is irreducible, so every root used below belongs to the same conjugacy class. [Selmer, *On the irreducibility of certain trinomials*](https://doi.org/10.7146/math.scand.a-10478)

## A linear functional on powers

Take nonnegative weights $w_z$ of total one on some conjugates of an algebraic number and set $A_j=\sum_z w_z z^j$. For every collection of $k$ disjoint signed representations of $1$, with supports $S_1,\ldots,S_k$, one has

```math
                 k\le\sum_{i=1}^k\sum_{j\in S_i}|A_j|
                    \le\sum_{j\ge1}|A_j|.                               \tag{1}
```

Indeed each representation gives $1=\sum_{j\in S_i}\epsilon_{ij} A_j$ by applying the weighted sum of embeddings. We construct weights for which the final series is bounded independently of $D$.

Choose an open arc of angles about $3\pi/4$ whose closure satisfies $0<|1+e^{iu}|<1$. Shrink it enough to choose one analytic logarithm of $1+z$ on a neighborhood of its associated unit-circle arc. On a fixed slightly smaller arc consider the analytic equation

```math
                 z=e^{iu}\exp(v\log(1+z)).                             \tag{2}
```

At $v=0$ it has solution $z=e^{iu}$ and derivative one in $z$ for the left side minus the right side. The implicit function theorem and compactness give solutions $z_D(u)$ at $v=1/D$ for all sufficiently large $D$, with $z_D\to e^{iu}$ and uniformly bounded derivatives through order two. Local solutions agree by uniqueness near the arc. Write $L_D(u)=\log(1+z_D(u))$. On this smaller arc there are fixed $\rho<1$ and $B<\infty$ with $\exp(\Re L_D)\le\rho$ and $`\|L_D\|_{C^2}\le B`$. At $u_l=2\pi l/D$ in this arc, the points $z_D(u_l)$ are roots of $P_D$. They are distinct since (2) recovers $e^{iu_l}$ from the root and the chosen logarithm.

Fix a nonnegative smooth bump $\psi$ supported strictly inside the arc, with positive integral. Give the sampled conjugates weights proportional to $\psi(u_l)$. The quantity $D^{-1}\sum_l\psi(u_l)$ tends to the positive circle mean of $\psi$. For each $j\ge1$ write $j=mD+b$ with $m\ge0$ and $-D/2\le b<D/2$. The sampled summand for $A_j$, before normalization, is $e^{ibu_l}f(u_l)$ for

```math
       f(u)=\psi(u)\exp((m+b/D)L_D(u)).
```

Extend $f$ periodically by zero outside the arc. Differentiating twice gives $`\|f\|_{C^2}\le C_1(1+m)^2\rho^m`$ uniformly, since $|b/D|\le1/2$ and both derivatives of $L_D$ are bounded. Thus its Fourier coefficient of index $h$ is at most $C_2(1+m)^2\rho^m/(1+h^2)$ in absolute value, by two integrations by parts. Its Fourier series converges absolutely. Averaging over all $D$ grid points retains just the coefficients with $h+b\equiv0\pmod D$. For $|b|\le D/2$ their reciprocal-square bound sums to $O(1/(1+b^2))$, by separating the nearest index from a tail bounded by $O(D^{-2})$. This gives

```math
         |A_{mD+b}|\le C_3\frac{(1+m)^2\rho^m}{1+b^2}.                 \tag{3}
```

The sum over $m,b$ converges with constants independent of $D$. Each of the finitely many smaller degrees has a contracting conjugate because $P_D$ is a unit polynomial with a real root greater than one. Its geometric series covers that finite set of exceptions in (1). For $\alpha^{-1}$ use an arc on which $|1+e^{iu}|>1$, so $\exp(-\Re L_D)\le\rho<1$, and apply the same estimate to the inverse powers, with phase $e^{-ibu_l}$.

The argument works more generally for $T^D-B(T)$ with fixed complex polynomial $B$ on any arc satisfying $0<|B(e^{iu})|<1$. It gives a packing bound at a chosen algebraic input when its defining factor contains all the sampled roots on the supporting arc. For reducible specializations, identifying which roots belong to that factor is an additional hypothesis.

## The original prime width

Let $x$ be a root of $P_D$ modulo a prime $p$ and $n=\lceil\log_2p\rceil$. If

```math
                    n^D(\sqrt3)^{\,n-1}\lt p,                            \tag{4}
```

every signed equality at this prime and width holds at $\alpha$. In fact a signed difference $V$ of degree less than $n$ has $|N(V(\alpha))|\le n^D M(P_D)^{n-1}$ by the triangle inequality at each embedding. Jensen's formula and Parseval give $`M(P_D)\le\|P_D\|_2=\sqrt3`$. Reduction at $x$ makes every vanishing $V$ have norm divisible by $p$, which under (4) forces zero. For the inverse multiplier use the reciprocal polynomial and the same bound. Consequently the packing bound and the exponential lower bound on $Y_n$ apply at the prime itself, including when $D=o(n/\log n)$ along a moving sequence of degrees. The bounds on $k$ and on the growth exponent are independent of $D,p$.

For each fixed $D$, infinitely many of these prime marks satisfy $`\mathop{\mathrm{ord}}_p(x)>(\log p)^2`$. Indeed the completely split primes in the splitting field have positive density by Chebotarev. Up to $X$, every exception divides some nonzero norm $N(\alpha^l-1)$ with $l\le(\log X)^2$. Each has logarithmic absolute norm $O_D(l+1)$, so their product has $O_D((\log X)^4)$ distinct prime divisors. This discards a density-zero set, and applies simultaneously to every choice of reducing root.

## An exact bound for the multinacci numbers

For the positive solution $\beta_d>1$ of $\beta_d^d=1+\beta_d+\cdots+\beta_d^{d-1}$, $d\ge2$, the maximal forward packing over all widths is exactly one. Despite the single representation allowed, every contracting conjugate approaches the circle uniformly as $d\to\infty$. In fact every conjugate $z$ satisfies $z^d(2-z)=1$, whence $|z|\ge3^{-1/d}$ when $|z|<1$.

Write $\beta=\beta_d\ge(1+\sqrt5)/2$. A primitive signed zero sum involving the constant term has top degree $L\ge d$ since $\sum_{r=1}^{d-1}\beta^{-r}<1$. Change its overall sign to give the top site coefficient one. Each of the previous $d-1$ coefficients must be negative one. Indeed the amount by which the sum of *all* smaller powers exceeds the top is

```math
  \sum_{j\lt L,\ j\ge0}\beta^j-\beta^L
       =\frac{\beta^{L-d}-1}{\beta-1}<\beta^{L-d+1} .
```

Omitting even the smallest among those $d-1$ terms would therefore make cancellation impossible. The top and these $d-1$ negative terms add to $\beta^{L-d}$. The coefficient already at $L-d$ cannot be positive one because $`2\beta^{L-d}>\sum_{j<L-d,\,j\ge0}\beta^j`$. If it is negative one, the top block is a zero subsum, so primitivity forces $L=d$ and the whole relation is the defining one. If it is zero, collapse the top block to its value $\beta^{L-d}$. A proper zero subsum of the shorter word would lift to a proper zero subsum of the original by expanding this single term if it occurs. Continue by decreasing $L$. In the final defining relation all sites $1,\ldots,d-1$ occur. Every earlier expansion was performed at an index at least $d$, hence these sites occur in the original row as well. Arbitrary rows can be made primitive by deleting signed zero subsums away from the constant term. Thus any two rows share site one, and the defining equation provides one row.

For completeness all roots of the defining polynomial other than $\beta$ have modulus less than one. On $|z|=r$ with $r>1$ sufficiently close to one, $r^d(2-r)>1$ and $r<\beta$. By Rouché, $z^d(2-z)-1$ has $d$ roots in that disk, one of which is the extraneous root $1$. Its only root on the unit circle is $1$, by equality in $|2-z|\ge1$. Sending $r$ to one proves the assertion. In particular the minimal polynomial of $\beta$ has Mahler measure $\beta<2$, and the preceding norm test gives packing number one at every sufficiently large root prime of this fixed source.

These results supply uniform packing bounds for families of high-order prime marks with exponential binary growth. Extending the bound to arbitrary high-order multipliers or producing such multipliers with unbounded packing remains open here.
