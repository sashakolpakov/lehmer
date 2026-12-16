# Common first reaching widths on cosets of high-order multipliers

For a prime $p$ and $x\in\mathbb F_p^\times$, let $S_j(x)$ be the subset sums of $1,x,\ldots,x^{j-1}$. Write $w_\delta(x)$ for the first $j$ with $|S_j(x)|\ge p^\delta$. The partition at width $j$ groups two binary words together when their values agree. In a prime dyad $X<p\le2X$, set $L=\log X$ and $Y=L^{1/4}$. All unmarked logarithms are natural.

Fix a nontorsion algebraic unit $\gamma$ with irreducible reciprocal minimal polynomial and no root-of-unity quotient between distinct conjugates. Put $\alpha=\gamma^2$, $H=\log M(\alpha)$, and $b=\lim_j j^{-1}\log|S_j(\alpha)|$. Fix $0<\epsilon<1$ and $0<\delta<1$. Suppose either $\delta<1/2$ or $\delta H<b$.

At a proportion at least $c/Y$ of the dyadic primes, for some absolute $c>0$ and every sufficiently large $X$ depending on the fixed data, there are an integer $t\in[Y/\log Y,2Y]$ and a coset $D$ of the $t$th roots of unity in $\mathbb F_p^\times$ with the following properties.

1. **Every member has the same integer first reaching width $w$.** At every width through $w$ the binary partitions themselves agree. With $A_j=|S_j(\alpha)|$ and $A_0=1$, the common width is the least $m=jt+s$, $0\le s<t$, such that $A_j^{t-s}A_{j+1}^s\ge p^\delta$. In particular $w/\log p\to\delta/b$ uniformly on these cosets.
2. At least $(1-\epsilon)t$ members generate one subgroup of order $r$, where
   ~~~math
      \frac{\sqrt{pY}}{\log Y}< r\le\frac{p-1}{2}.
   ~~~
   The common index $(p-1)/r$ has no integer divisor in $[\log\log Y,L^{2/3}]$.
3. Each member has the same valuation $w+\mathbf1_{3\mid w}-6$ in the mod-five cubic test. [Cubic valuation and its normalization](a-cubic-modular-equation-at-any-fixed-growth-threshold.md#the-same-equation-directly-in-a-prime-cycle)

The prime proportion in this theorem is also $O_\alpha(1/Y)$ if the witness must arise from this source by the construction below, since that construction requires some divisor in $[Y,2Y]$ of the index of a scalar root of its polynomial. The constants in the lower estimate are independent of $\epsilon,\delta,\gamma$.

## Exact binary partitions at a radical

Put $K=\mathbb Q(\alpha)$. Squaring preserves the degree by the condition on conjugate ratios. Thus $K=\mathbb Q(\gamma)$ and every scalar reduction $z$ of $\alpha$ is a square at all sufficiently large primes. Its minimal polynomial $P$ again satisfies the same reciprocal and quotient conditions. Fix an even integer $B$ such that the Kummer image for $\alpha$ is full at all levels coprime to $B$ and independent of the components supported on $B$. We may enlarge $B$ by any fixed factors. For $(t,B)=1$, the full translations imply that $T^t-\alpha$ is irreducible over $K$ and $P(T^t)$ is irreducible over $\mathbb Q$. [Splitting means and the open Kummer image](how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#splitting-means-for-a-fixed-root)

Let $\beta^t=\alpha$. The basis $1,\beta,\ldots,\beta^{t-1}$ over $K$ gives a binary partition which is a product of the $t$ partitions on residue classes of positions modulo $t$. Its number of parts at $m=jt+s$ is $A_j^{t-s}A_{j+1}^s$. Write this number as $D_{m,t}$. Submultiplicativity gives $b=\inf_j (\log A_j)/j$. It is positive since there is a conjugate of modulus larger than one, and digits at a fixed stride whose corresponding power has modulus greater than two give distinct sums by the triangle inequality. Consequently $D_{m,t}\ge e^{bm}$. At $m\asymp_\alpha\log p$ and $t\le2Y$ we also have $m^{-1}\log D_{m,t}=b+o(1)$ uniformly, since $m/t\to\infty$.

For $\delta<1/2$, take the least $m_0$ with $D_{m_0,t}\ge(2X)^\delta$. Then $m_0=O_{\alpha,\delta}(L)$ and $D_{m_0,t}\le2(2X)^\delta$ by the binary recursion. Choose one word per native value. A difference $F$ between two representatives gives a nonzero integer resultant with $P(T^t)$ of log absolute value at most
~~~math
       t\deg(P)\log(2m_0)+m_0 H.
~~~
Indeed every coefficient of $F$ has magnitude at most one and $M(P(T^t))=M(P)$. Each resultant has $O_{\alpha,\delta}(1)$ prime factors in the dyad. Summing over all pairs and all $t\le2Y$ coprime to $B$ costs $X^{2\delta+o(1)}$ primes, a proportion $o(1/Y)$. Elsewhere all native parts remain distinct on reduction at every scalar root of $P(T^t)$. Native equalities reduce at every root as well. Zero-padding embeds all earlier words at width $m_0$, proving the exact partition claim through their common first threshold. Since the threshold lies between $\delta\log_2 p$ and $\lceil\delta\log p/b\rceil$, its normalized asymptotic follows.

If $\delta H<b$, use $m_1=\lceil\delta\log p/b\rceil$. At every prime every signed difference at width $m_1$ with a nonzero resultant has log absolute resultant at most $m_1 H+O_\alpha(Y\log L)<\log p$. Thus exact transfer through the first threshold holds at **every** scalar reduction with $(t,B)=1$, $t\le2Y$, for sufficiently large $p$.

There is a finite-field way to check the partition condition using only cardinalities at a single width $m$. For any coset $D=\{x:x^t=z\}$ of size $t$, write $m=jt+s$ and put $B_m=|S_j(z)|^{t-s}|S_{j+1}(z)|^s$. The common refinement of the binary partitions for $x\in D$ has exactly $B_m$ classes. Indeed two words have the same value at every $x\in D$ precisely when their difference is divisible by $T^t-z$ in $\mathbb F_p[T]$. Its remainder lists the $t$ lane differences read at $z$, and all lane choices are independent. Thus all partitions coincide if and only if $\min_{x\in D}|S_m(x)|=B_m$. One test at $m$ also covers every smaller width by zero-padding. On the cosets in the theorem, $w$ can be recovered at $z$ alone as the least $m$ with $B_m\ge p^\delta$, since the partitions agree through $w$.

When $b<\log2$, there is a first degree $d_0$ of a nonzero signed word vanishing at $\alpha$, since otherwise $A_j=2^j$ for every $j$. In that case, on these same cosets the exact first degree at every $x\in D$ is $td_0$. Substitution $T\mapsto T^t$ gives a vanishing signed word of this degree, while separation of the $t$ lanes proves minimality since $td_0+1<w$ for large $X$. In particular the slow-coset test below can additionally impose a first relation degree between $Y/\log Y$ and $Y\log Y$.

## Choosing a divisor with many generators

Write $I(z)=(p-1)/\operatorname{ord}_p(z)$. We refine the fixed-source divisor estimate by choosing a divisor $t$ with $\varphi(t)/t\ge1-\epsilon$. We use its degree-one prime ideal means, normalized by the number of rational primes on the dyad. For each fixed $s$ supported on $B$ and each $j\le4Y^2$ coprime to $B$, the mean of complete splitting at levels $s,j$ is
~~~math
        \frac{1+o(1)}{[K(\mu_s,\alpha^{1/s}):K]j\varphi(j)}
~~~
uniformly in $j$. The moving-modulus estimate includes the exceptional-zero term over the fixed base at level $s$. Alternatively, omit levels divisible by the finitely many ramified primes associated with possible exceptional quadratic characters in the fixed inclusion-exclusion. This removes $o(Y/s)$ integers from the first moment, also for the restriction on $\varphi(t)/t$ below, and leaves the same incidence estimate. [Alternative proof using the one-exceptional-zero region](how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#a-second-proof-for-the-prime-incidence-estimates) We use a separate one-sided estimate $O_\alpha(1/(j\varphi(j)))$ for arbitrary levels $j\ll L/(\log L)^3$. [Uniform means and their analytic hypotheses](how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#splitting-means-for-a-fixed-root) · [One-sided bound at larger levels](exponential-decay-from-a-divisor-of-the-multiplicative-index.md#an-upper-bound-for-power-residues-of-a-growing-list-of-algebraic-units) · [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

Include all primes up to a fixed $Q$ in $B$, with $Q$ sufficiently large in terms of $\epsilon$. Write $\rho=\varphi(B)/B$ and $f(t)=t/\varphi(t)$. Among integers coprime to $B$, the limiting conditional mean of $f$ is
~~~math
          \prod_{\ell\nmid B}\left(1+\frac{1}{\ell(\ell-1)}\right)
                 \le 1+O(1/Q),
~~~
where the product is over primes. This follows by expanding $f(t)=\sum_{a\mid t}\mu^2(a)/\varphi(a)$ and using the convergent series of means. Enlarging $Q$ ensures that at least half the integers coprime to $B$ in each sufficiently large dyadic interval satisfy $\varphi(t)/t\ge1-\epsilon$ by Markov applied to $f-1$.

For uniform affine groups at levels coprime to $B$, count identity levels $z_0\le t\le2z_0$ among these retained integers. The first moment is $\gg\rho/z_0$, since each such level has probability at least $1/t^2$. The unrestricted second moment is $O(\rho/z_0)$ by summing the identity probabilities at $[t,t']$ over pairs of coprime-to-$B$ levels. The unrestricted bound and both implied constants here are absolute as $z_0\to\infty$ with $B$ fixed. Cauchy–Schwarz gives probability $\gg\rho/z_0$. [Second moment with the coprimality factor](how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#a-lower-coefficient-independent-of-the-source)

Take $T=\prod_{\ell\mid B}\ell^J$ over primes for a fixed $J$, and put $U=\gcd(I(z),T)$. Its limiting mean is at least $\sum_{s\mid T}1/s$, by summing $\varphi(s)/[K(\mu_s,\alpha^{1/s}):K]$. Choose $J$ so this exceeds $1/(2\rho)$. Conditional on any value $U=s$ of positive limiting probability, use the same two moments at $z_0=Y/s$. Inclusion-exclusion on the fixed divisors of $T$ and the uniform splitting means give both conditional moments up to $1+o(1)$, as in the fixed-source estimate. Here one may use the untruncated second moment as an upper bound. Summing gives prime ideal incidence $\gg \rho\,\mathbb E U/Y\gg1/Y$ with absolute constants. Each witness has $t\mid I(z)$, $\varphi(t)/t\ge1-\epsilon$, $(t,B)=1$, and $st\in[Y,2Y]$ divides $I(z)$. In particular $Y/T\le t\le2Y$ with $T$ fixed. Outside a prime proportion $O_P(Y^{-2}\log Y\log\log Y)$ only one inverse pair of roots of $P$ can have such an index divisor. Removing those primes and dividing the ideal count by at most two yields the asserted absolute lower coefficient for rational primes. [Pair estimate for distinct conjugates and fixed sources](how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#two-independent-roots-rarely-qualify-together)

## The common order and its remaining index

For a witness $z$, all the solutions to $x^t=z$ constitute a multiplicative coset of size $t$. Put $r_0=\operatorname{ord}_p(z)$ and $u=I(z)/t$. In terms of a primitive root $g$, write $z=g^{tu j}$ with $(j,r_0)=1$. Its roots are $g^{u(j+k r_0)}$ for $k$ modulo $t$. Exactly
~~~math
         t\prod_{\ell\mid t,\ \ell\nmid r_0}
                     (1-1/\ell)\ \ge\ \varphi(t)
~~~
have order $r=t r_0$ and index $u$, by counting residues coprime to $t$ in this parametrization. The product is over primes. As $t$ is odd and $z$ is a square, $u$ is even and $r\le(p-1)/2$.

Discard dyadic primes having a scalar root of $P$ with order at most $R=\sqrt{X/(Y\log Y)}$. They divide nonzero norms of $\alpha^i-1$ for $i\le R$. The sum of the log absolute norms is $O_\alpha(R^2)$, so their proportion is $O_\alpha(R^2/X)=o(1/Y)$. With $t\ge Y/T$, the remaining members of common order have $r>\sqrt{pY}/\log Y$ for all sufficiently large $X$.

If $u$ admits a divisor $v\in[\log\log Y,L^{2/3}]$ then $tv\mid I(z)$. Here $tv\le 2L^{11/12}\ll L/(\log L)^3$. The one-sided splitting bound above and $\varphi(tv)\ge\varphi(t)\varphi(v)$ bound the total affected prime proportion by
~~~math
   O_\alpha\!\left(
       \sum_{t\ge Y/T}\frac1{t\varphi(t)}
       \sum_{v\ge\log\log Y}\frac1{v\varphi(v)}\right)
          =O_{\alpha,T}\!\left(\frac1{Y\log\log Y}\right).
~~~
The tail estimates follow by partial summation from the bounded mean of $t/\varphi(t)$. Both discards cost $o(1/Y)$ and therefore preserve the absolute lower coefficient.

## An explicit width and a sufficient upper estimate

Let $\gamma$ be the degree-ten Salem number $1.17628\ldots$ and $\alpha=\gamma^2$. The single conjugate of $\gamma$ outside the unit circle implies the quotient condition by conjugating one member of any putative torsion pair to that root. For $1<\alpha<2$, the maps $z\mapsto z/\alpha$ and $z\mapsto1+z/\alpha$ cover $[0,\alpha/(\alpha-1)]$ by their images of that interval. Iterating the cover and comparing lengths gives $A_j\ge\alpha^j$. Native conjugate packing gives $\log A_j\le jH+\deg(P)\log(6j)$, and $H=\log\alpha$. Consequently $b=H$ and every fixed $\delta<1$ qualifies for the all-prime partition argument. For the cosets above,
~~~math
          w_\delta(x)=\frac{\delta\log p}{2\log\gamma}
                           +O_\delta(Y\log\log p).
~~~
This follows by applying the two bounds for $A_j$ in the exact product for $D_{m,t}$. [Certified degree-ten example](../2026-12-15/a-uniform-degree-cutoff-for-the-generalized-boyd-family.md#the-completed-finite-search) · [Finite native support bounds](../2026-12-11/reading-power-degrees-and-the-first-growth-threshold-from-ordinary-prime-sums.md#getting-a-common-factor-with-the-actual-binary-partitions)

For a test stated entirely in the prime cycles, fix $0<\delta,\epsilon<1$ and $C>0$. Count dyadic primes with a multiplicative coset of size $t\in[Y/\log Y,2Y]$ satisfying the order, index, and $(1-\epsilon)t$ conditions above, whose members have identical partitions through a common first width $w>C\log p$. Write $E_X$ for the proportion. **An upper bound $E_X=O(1/Y)$ along any unbounded sequence of dyads would imply a positive uniform Mahler-measure gap and hence positive ordinary growth at every eligible multiplier on a density-one set of primes.** The estimate is open.

Indeed, if uniform positivity fails, take arbitrarily many fixed reduced reciprocal sources $\gamma$ of distinct degrees with arbitrarily small positive measure, then square them as above. Their degrees remain distinct. We have $b\le H$ and $b\ge H-O(H^2)$ as $H\to0$ by the finite native support bounds. Thus all have $\delta H<b$ and $\delta/b>C$ when their measures are small enough. Each contributes $\gg1/Y$ qualifying primes. A shared qualifying prime from our construction has scalar reductions from each of two fixed sources whose indices have divisors in $[Y,2Y]$. Units from distinct degrees here are multiplicatively independent modulo torsion because taking any nonzero power preserves the degree. The pair estimate bounds such overlaps by $O_{\mathrm{list}}(Y^{-2}\log Y\log\log Y)$. Summing over any fixed list before sending $X\to\infty$ proves $Y E_X\to\infty$. [Reduction to reduced reciprocal sources and the pair estimate](how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#the-original-multipliers-and-the-remaining-upper-estimate)
