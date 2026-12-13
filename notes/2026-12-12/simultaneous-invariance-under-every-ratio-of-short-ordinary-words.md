# Simultaneous invariance under every ratio of short ordinary words

Fix a Salem number $1<\lambda<\sqrt2$ and any radical $\alpha^q=\lambda$, with $K=\mathbb Q(\alpha)$ and $H=\log M(\alpha)$. Write $A_m$ for the nonzero ordinary binary endpoints of width $m$, and $R_m=A_m/A_m$. On functions supported on $A_n$ use translation $T_z$ by $z$ with zero exterior. Define
```math
 w_{n,m}=\sup_{f\ge0,\ \|f\|_2=1}\ \min_{z\in R_m}\langle f,T_z f\rangle,\qquad
 v_{n,m}=\inf_{\mu}\lambda_{\max}\!\left(\sum_{z\in R_m}\mu(z)T_z\right),
```
where $\mu$ ranges over symmetric probability distributions on $R_m$. A common vector for all steps gives $w_{n,m}\le v_{n,m}$. Take $m=\lfloor C\log n\rfloor$ for fixed $C>0$. Each of the two quantities, denoted here by $b_{n,m}$, satisfies
```math
 \begin{aligned}
  1-b_{n,m}&=n^{-2(1-CH)+o(1)} &&(CH<1),
  \\ b_{n,m}&\longrightarrow0,\qquad \log b_{n,m}=o(\log n) &&(CH=1),
  \\ b_{n,m}&=n^{1-CH+o(1)} &&(CH>1).
 \end{aligned}
```
In the subcritical regime the same vector works for every individual ratio and every walk on them, including the uniform walk on the entire ratio set. In the supercritical and critical regimes the upper bounds use explicit symmetric walks supported on *some* of these ratios. A lower bound for the minimum and an upper bound for the infimum suffice for both conclusions. All statements transfer to the prime field at the natural width $n=\lfloor\log_2p\rfloor$ along all sufficiently large degree-one reductions of the fixed source.

## A common vector for an entire prefix

List the $t=|A_m|$ distinct endpoints as $u_1,\ldots,u_t$, with $1$ included. The archimedean word bound and norm separation give $t\le\exp(mH+O_K(\log m))$. Each nonzero word endpoint has absolute log modulus $O_K(m)$ at every place, by integrality and the upper embedding bounds. In the case of distinguished positive lifts its values at both of these real places are positive.

For a sufficiently small $c_K>0$, any family of products of at most $S\le c_K n/m$ of the $u_i$, allowing repetitions, can be multiplied by one common scalar so all its members lie in $A_n$. To see this, the absolute log moduli of all these products are $O_K(Sm)$ at each place, and the distinguished real signs are positive when needed. In the variable-width layer proof, take the reference log size zero and allow this $O_K(Sm)$ discrepancy in place of the error there. The end shifts, variable lane widths and shrinkage of the other archimedean components cost $O_K(Sm+1)$ in the scalar log budget. The available log budget is $nH$. With the stated small choice of $c_K$ it has positive linear slack. At the lifts without a positive root the zero-centered window uses the same shrinkage bound at every place. The scalar is taken in the order sublattice, so all the products times this scalar have the required integral coefficient lifts. [Variable-width scalar construction](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

If $CH<1$ take $L=\lfloor c_K n/(mt)\rfloor$. Embed the products $\prod_i u_i^{e_i}$ for $0\le e_i\le L$ by that lemma, since $tL\le c_K n/m$. On the exponent box take the product probability of the squares of the normalized first Dirichlet sine vectors of its paths. Push this probability forward to the endpoints under the scaled product map, and use its square root as a unit vector $f$.

For two discrete probability laws, their affinity $\sum_a\sqrt{\mu(a)\nu(a)}$ can only increase under a common pushforward, by Cauchy–Schwarz inside each fiber. Translation by $u_i$ corresponds to a shift by one along the $`i`$th coordinate before the pushforward. The affinity across that shift is $\cos(\pi/(L+2))$. The product map is defined on the whole exponent lattice, so this comparison remains valid at its boundary and when several exponent vectors map to the same endpoint. By the triangle inequality for the $\ell^2$ distance between square roots, translation by any ratio $u_i/u_j$ gives
```math
       1-\langle f,T_{u_i/u_j}f\rangle
                    \le 4\big(1-\cos(\pi/(L+2))\big).
```
Here the distances are taken in the ambient group after extension by zero. In particular $1-w_{n,m}\le n^{-2(1-CH)+o(1)}$.

For any $C>0$, put $s=\min(\lfloor t/2\rfloor,\lfloor c_K n/m\rfloor)$. Instead use the uniform law on all $s$-subsets of the $t$ indices, mapped by the product map with the same type of scalar. Exchanging a fixed $j$ for a different $i$ has overlap $s(t-s)/(t(t-1))$ before the map, hence at least that afterwards. The identity ratio has overlap one. For large $n$ this gives
```math
             w_{n,m}\gg_K \min(1,n/(mt)).
```
The endpoint cap on $t$ now gives the lower bounds in both remaining regimes.

## A short-ratio walk that attains the upper order

The short ratio set contains $\iota(a)/a$ for the balanced generators of every narrow-principal split prime ideal from the common cube construction with norm up to
```math
                         c_K\exp(mH)m^{u},
```
where $u$ is the total real dimension of the neutral embeddings of $K$ and $c_K>0$ is sufficiently small. In particular $u>0$ for every Salem radical. To verify the extra neutral factor, at a fixed compact subinterval of the two normalized real coordinates the base Salem interior admits neutral radius $c m$ for some $c>0$. Indeed its proof uses a centered inner box of neutral radius proportional to $m$, to which the two real-coordinate end wings add a bounded neutral vector. Shrinking the neutral radius by a constant factor keeps the conclusion. In the radical coefficient maps the inverse linear maps at each neutral place are fixed. In the zero-centered case the positive-coefficient kernel corrections have bounded neutral values. Thus allowing sufficiently small constant multiples of $m$ at every neutral lift still puts all the coefficient lanes inside the base neutral radius. In the scalar construction for the two endpoints $ga,g\iota(a)$, multiply each neutral target radius by $c'm$ for a sufficiently small fixed $c'>0$, leaving the other target coordinates unchanged. The pair discrepancies are $O_K(1)$ and the scalar's weighted log budget is now $mH+u\log m-\log N\mathfrak p-O_K(1)$. A sufficiently large positive constant of slack ensures the required scalar by the balanced lattice count. The two endpoints give the short ratio. [Base window with end wings](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places) · [Scalar construction for one ratio](a-multiplicative-cayley-graph-test-for-large-ordinary-product-fibers.md#how-long-the-words-defining-the-directions-must-be)

Take $X=c'_K\exp(mH)m^u$ with $c'_K$ sufficiently small and choose $k\asymp_K X/\log X$ such pairs with norms in $[X,2X]$. Use just their directions and inverses, equally weighted. On each orbit the coordinate-pair valuation sums $m_i$ satisfy
```math
          \sum_i m_i\le(nH+O_K(\log n))/\log X.
```
The box comparison and concavity give spectral radius at most $G((nH+O_K(\log n))/(k\log X))$, where $G$ linearly interpolates the values $\cos(\pi/(j+2))$ at nonnegative integers $j$. This argument has no restriction on $k$ relative to the word width. Since $G(y)\le y/2$ for $y\ge0$ and $1-G(y)\gg(1+y)^{-2}$, it gives both
```math
       v_{n,m}\ll_K n/X,\qquad
       1-v_{n,m}\gg_K (1+n/X)^{-2}.
```
At $CH=1$ one has $X\asymp_K n(\log n)^u$, so the first bound tends to zero. At the other two values of $CH$ the matching powers of $n$ now follow from the common-vector bounds. For prime transfer each direction is a pair of native short endpoints and every native or modular edge is a comparison of two full-width endpoint products. Their equality table transfers since $2H<\log2$. Equivalently for the upper walk one may check edge equality directly using the polynomial-in-$`n`$ norms of its two prime generators. The lower vectors push forward unchanged on the transferred endpoint set. [Valuation box comparison](counting-the-eigenvalues-of-the-split-prime-graph-on-ordinary-salem-sums.md#the-valuation-box-gives-the-upper-estimate)

## The scale of the transition, including its logarithmic correction

In fact $w_{n,m}=v_{n,m}$ for any finite vertex and ratio sets as above. Write $f=\sqrt{p}$ for a probability vector $p$. Each affinity $\sum_a\sqrt{p(a)p(az)}$ is concave in $p$ since the geometric mean is jointly concave; it has the same value at $z^{-1}$. The concave-linear minimax theorem for compact finite dimensional simplices exchanges the maximum over $p$ and the minimum over symmetric step distributions. For each such step distribution its maximum over $p$ is the top eigenvalue by nonnegativity of the matrix.

Put $X_m=e^{mH}m^u$. At each fixed Salem radical and for $m/\log n$ in any fixed compact subinterval of $(0,\infty)$, the bounds sharpen to
```math
   w_{n,m}\asymp\min(1,n/X_m),\qquad
   1-w_{n,m}\asymp\min(1,(X_m/n)^2).
```
Constants may depend on the compact interval and the source. Thus the transition takes place within a bounded distance of $m=(\log n-u\log\log n)/H$ in the sense of these two-sided comparisons. An offset tending to $-\infty$ gives a common overlap tending to one, and an offset tending to $+\infty$ gives a common overlap tending to zero. At $m=\lfloor(\log n)/H\rfloor$ it is of order $(\log n)^{-u}$. The split-prime walk already gives the upper bound on the overlap and the lower bound on its deficiency at these scales. It remains to construct better common vectors.

Every endpoint of width $m$ has absolute norm at most $Y=C_K X_m$. At an expanding embedding the geometric series is $O_K(|\alpha_v|^m)$, at a contracting embedding it is bounded, and at a neutral embedding it is at most $m$. Fix $C_K\ge1$ accordingly. Work with all prime ideals of norm at most $Y$. For $z\in R_m$ write its principal fractional ideal in reduced form as $I_z/J_z$. Both norms are at most $Y$. The prime valuation displacements $e_{\mathfrak p}=v_{\mathfrak p}(z)$ therefore have
```math
           \sum_{\mathfrak p}|e_{\mathfrak p}|\log N\mathfrak p
                          \le 2\log Y .
```

Here is a way to turn laws on ideals into vectors on the binary endpoints. Take the group of fractional ideals modulo principal ideals with a generator positive at the two distinguished real lifts if they occur, and with no sign condition otherwise. It is finite, being a quotient of the narrow class group. For each class $c$ choose a fixed integral ideal $D_c$ in its inverse class. For an ideal $I$ in $c$ choose a generator $b(I)$ of $I D_c$ with the requisite signs and with each log modulus within $O_K(1)$ of $d^{-1}\log N(I D_c)$. This is possible by the unit lattice with the corresponding positivity conditions. For integral $I$, the element $b(I)$ is integral. For any $z\in R_m$ the ideal $I(z)$ remains in the same class, as $z$ has the required signs. The quotient $e=b(I)z/b(I(z))$ is a unit satisfying them. Its log moduli are bounded by $O_K(m)$ uniformly in $I$, since those of $z$ are and the common ideal-class correction cancels. Thus its exponents in a fixed free unit basis have size $O_K(m)$.

In addition to drawing $I$, draw an independent unit $h$ in this sign subgroup. On its finite torsion part use the uniform law and on each free coordinate use the sine-squared law on a path of length $\lfloor c n\rfloor$, for sufficiently small $c>0$ depending on the source. Translation by any of the units just described has affinity at least $1-O_K((m/n)^2)$ by the triangle inequality for its square root and the single-step sine estimate. Restrict the ideal support to $\log NI\le c n$, decreasing $c$ if necessary. All $b(I)h$ then have archimedean log moduli of absolute value at most $O_K(cn+1)$ and the required signs. One scalar places the entire support in $A_n$: the variable-width scalar argument of the first section only used integrality, these signs and the bound on the archimedean logs. Push the law forward by this map. Before pushforward, the shift by $z$ changes $(I,h)$ to $(I(z),eh)$. This transformation is bijective on the unrestricted fractional ideals supported on these primes together with the unit coordinates. The map to field elements intertwines the two shifts. The affinity after pushforward is at least the ideal-shift affinity times $1-O_K((m/n)^2)$, since that is a uniform lower bound on the conditional unit affinity. This construction covers nonprincipal prime ideals and all unit directions.

For $Y/n$ sufficiently small, let ideal exponents have independent sine-squared laws on $0,\ldots,L_{\mathfrak p}$ with
```math
       L_{\mathfrak p}=\left\lfloor
               \frac{c' n\log Y}{Y\log N\mathfrak p}\right\rfloor .
```
Choose a fixed small $c'>0$. The prime ideal theorem upper bound $`\#\{\mathfrak p:N\mathfrak p\le Y\}\ll_K Y/\log Y`$ makes every resulting $\log NI\le cn$. If $Y/n$ is below a sufficiently small fixed cutoff, each floor is comparable to its argument. For any $z\in R_m$ the $\ell^2$ distance between square roots before and after the ideal shift is at most
```math
       O\!\left(\sum_{\mathfrak p}|e_{\mathfrak p}|/L_{\mathfrak p}\right)
                   =O_K(Y/n)
```
by the path sine estimate and the displacement budget. Including the unit contribution, this supplies $1-w_{n,m}\ll_K (Y/n)^2$. Above the fixed cutoff that inequality holds with an adjusted constant from $1-w_{n,m}\le1$.

For $Y/n$ bounded below by the chosen small cutoff use $\sigma=\log(Y/(c'' n))/\log Y$ with a fixed, still smaller $c''>0$. Then $0<\sigma<1$ for large $n$. Since $m/\log n$ stays in a compact interval, $1-\sigma=\log(c''n)/\log Y$ is bounded away from zero. At each prime ideal of norm $q\le Y$, give its exponent the geometric distribution with probabilities $(1-q^{-\sigma})q^{-\sigma j}$, $j\ge0$. If $Z$ is the resulting log norm, then
```math
                    \mathbb E Z=\sum_{q\le Y}\frac{\log q}{q^\sigma-1}
                                      \ll_K c''n+o(n),
```
with the sum over prime ideals and constants also depending on the compact interval. Indeed when $\sigma\ge1/4$, partial summation of the prime ideal Chebyshev bound gives $O_K(Y^{1-\sigma}/(1-\sigma))$, with $Y^{1-\sigma}=c'' n$. For $\sigma<1/4$, the terms $q\le\sqrt Y$ cost $O_K(\sqrt Y/\sigma)=o(n)$: one has $1/\sigma=O(\log Y)$ by the cutoff and $Y<(c'' n)^{4/3}$. For $q>\sqrt Y$, the factor $q^{-\sigma}$ stays bounded away from one since $Y^\sigma=Y/(c''n)$ is above a fixed constant greater than one. Partial summation gives the same bound as before. Choose $c''$ so small that $\Pr(Z\le cn-\log Y)\ge1/2$ for all sufficiently large $n$, by Markov's inequality.

For an unconditioned shift of the ideal valuation vector by $e_{\mathfrak p}$ its affinity is exactly $\prod_q q^{-\sigma|e_{\mathfrak p}|/2}\ge Y^{-\sigma}$. Indeed the two intersecting copies at each coordinate have valuations $j+\max(e_{\mathfrak p},0)$ and $j+\max(-e_{\mathfrak p},0)$; the square root of their probability product is $q^{-\sigma|e_{\mathfrak p}|/2}$ times the original geometric probability at $j$. Under this overlap law the two log norms are therefore $Z+\log N I_z$ and $Z+\log N J_z$. Conditioning the original law on $Z\le cn$ loses at most half this affinity, by the preceding probability bound and $N I_z,N J_z\le Y$. The normalization from conditioning can only increase the retained sum. The unit lifts and the common scalar now give $w_{n,m}\gg_K Y^{-\sigma}=c'' n/Y$. Together with the sine construction for smaller $Y/n$, this proves the two matching comparisons. The same vectors transfer by the product-table argument already given.
