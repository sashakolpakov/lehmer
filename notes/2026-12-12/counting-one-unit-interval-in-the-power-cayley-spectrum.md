# Counting one unit interval in the power Cayley spectrum

For an odd prime $p$, a nonzero $x$ of multiplicative order $o$, and a width $n$, put
```math
 S=\left\{\sum_{i=0}^{n-1} b_i x^i:b_i\in\{0,1\}\right\},\quad K=|S|,
 \qquad E(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^i/p).
```
The normalized lazy Laplacian for the signed power generators has eigenvalues $E(h)/n$, one per additive character $h$. Count the characters, with multiplicity, in **one unit interval** of the unnormalized energy:
```math
             B=\#\{h\in C_p:|E(h)-n/4|\le 1/2\}.
```

At $n=\lfloor\log_2 p\rfloor$, Lehmer's conjecture is equivalent to the following assertion. There exists $\delta>0$ such that on a set of primes of relative density one, every multiplier of order greater than $p^{1/3}$ satisfies $B\le p^{1-\delta}$. The center, the interval length and the graph are fixed by the formula. In fact on **any sequence of marked primes** with that order condition, $K=p^{o(1)}$ if and only if $B=p^{1-o(1)}$. Both tests use the very same multipliers. Only the equivalence to Lehmer uses the published finite-field theorem or the characteristic-zero reduction. [Breuillard and Varjú, Theorem 4 and the definition of bad primes](https://arxiv.org/pdf/1810.13363#page=3)

## Two bounds at one multiplier

Let $\mu$ be the endpoint law of the fair binary words, $\rho=\sum_v\mu(v)^2$ their collision probability, and $r$ the largest number of sites with all binary sums distinct. Let $H_2$ be the binary entropy in natural logarithms and take its inverse on $[0,1/2]$. Write $N_0=2n-1$. For $n\ge16$ one has
```math
 \begin{split}
 B &\le p\exp\!\left[-\frac{nr}{N_0}
      \big(\ln2-H_2(1/4+1/(2n))\big)\right],
 \qquad r\ge n H_2^{-1}((\ln K)/n),                                      \tag{1}
 \\ B &\ge p\rho^2/50\ \ge\ p/(50K^2)
   \quad\text{if } \ln K\le n/20,\quad o\ge\lceil4/\rho\rceil.          \tag{2}
 \end{split}
```
For (1), choose one lexicographically least mask per endpoint. If these representatives realize every pattern on a subset of sites, those sites are dissociated. Otherwise replace the larger of two equal-sum patterns by the smaller in a representative containing the larger pattern, contradicting minimality. The Sauer–Shelah bound now gives $K\le\sum_{i=0}^r\binom ni$, implying the inverse-entropy inequality (also immediate if $r>n/2$).

Choose a dissociated set of $r$ indices $D$. Each of its translates by an integer shift remains dissociated, since the powers are dilated by an invertible scalar. Intersect all translates by $1-n,\ldots,n-1$ with the window. Each site lies in exactly $r$ of the resulting sets $D_j$. Write $C_i(h)=\cos(2\pi h x^i/p)$. On a dissociated set $J$ and at any real $v$, convexity gives $e^{vC_i}\le\cosh v+C_i\sinh v$. Every nonconstant term of the expanded product on $J$ has mean zero over the uniform character, by signed dissociation. Thus the moment of $\exp(v\sum_{i\in J} C_i)$ is at most $(\cosh v)^{|J|}$. Hölder over the $N_0$ translates gives
```math
  \mathbb E_h e^{t\sum_i C_i(h)}
      \le \big[\cosh(N_0 t/r)\big]^{nr/N_0}.
```
The upper edge of the counted interval still requires $n^{-1}\sum_i C_i\ge1/2-1/n$. Optimizing the exponential moment gives (1). [Sauer's bound for a family of subsets](https://doi.org/10.1016/0097-3165(72)90019-2)

## Sliding the power window through the interval

For (2), give frequencies the probability weights $\nu(h)=F(h)/(p\rho)$, with
```math
 F(h)=|\widehat\mu(h)|^2=\prod_i\cos^2(\pi h x^i/p)\le e^{-E(h)}.
```
Parseval normalizes these weights. Let $\sigma(a)=\Pr(U-U'=a)$ for independent ordinary sums. Fourier inversion gives $\mathbb E_{\nu}\cos(2\pi h a/p)=\sigma(a)/\rho$. In particular all these correlations are nonnegative and their sum over $a$ equals $1/\rho$.

Put $J=\lceil4/\rho\rceil$. For each $i$ the $J$ residues $x^{i+j}$, $0\le j<J$, are distinct. Averaging $n^{-1}\mathbb E_{\nu}E(x^jh)$ over these shifts therefore gives at least $(1-1/(J\rho))/2\ge3/8$. Select one shift in this range with mean at least $3/8$. At that shift the probability that the energy is at least $n/4$ is at least $1/6$, since the energy is at most $n$. At the initial window the probability of energy at least $n/4$ is at most $e^{-n/4}/\rho\le e^{-n/5}$, by $1/\rho\le K$. Thus probability at least $1/10$ starts below and reaches or passes the level. Each shift removes one summand and inserts one summand in $[0,1]$. At least one endpoint of the first crossing step lies in the stated unit interval.

At least $p\rho/10$ starting characters do this, because no character has probability greater than $1/(p\rho)$. They belong to the union of at most $J$ multiplicative translates of the counted band. Each translate has size $B$, and $J\le5/\rho$. This proves (2). It also works at any fixed center $qn$ with $0<q<1/2$, with constants and the small-support cutoff depending on $q$.

For the same-mark claim, $K=p^{o(1)}$ ensures $J\le5K<o$ eventually, so (2) gives $B=p^{1-o(1)}$. Conversely (1) gives $r=o(n)$ whenever $B=p^{1-o(1)}$, hence $\ln K=o(n)$. Under a Lehmer gap the finite-field theorem supplies a density-one uniform exponential lower bound for $K$ and (1) gives the asserted power saving. If Lehmer fails, choose a fixed nontorsion algebraic unit $y$ with arbitrarily small $H=\ln M(y)>0$. Its split primes have positive density. In a dyad $[X,2X]$ removing primes where a reduction has order at most $(2X)^{1/3}$ costs density zero, by the product of the nonzero norms of $y^k-1$ up to that bound, of logarithm $O_y(X^{2/3})$. At any remaining reduction the embedding-box bound gives $K\le O_y(n^{[\mathbb Q(y):\mathbb Q]})e^{nH}$. Taking $H$ sufficiently small contradicts each proposed power saving via (2). The exponential estimate for the count in this one interval is open.

An unconditional estimate follows by inserting the known density-one lower bound for dissociated positions into (1). Simultaneously for every multiplier of order greater than $p^{1/3}$ on that set of primes,
```math
       B\le p\exp\!\left[-c n
              \left(\frac{\ln\ln(6n)}{\ln(6n)}\right)^3\right].          \tag{3}
```
The conjecture asks whether the factor after $n$ can be replaced by an absolute positive constant. [Dissociated positions on the original list](../2026-12-09/independent-positions-and-the-boundary-integral-for-binary-subset-sums.md)

## Exact count exponent at a fixed unit

Let $y$ be any fixed nontorsion unit, $H=\ln M(y)<\ln2$ and $x$ a reduction. Write $I(s)$ for the upper-tail exponent of the native cosine average, as in the cited fixed-unit theorem. For each $0<q<1/2$, at $n=\lfloor\log_2p\rfloor$ the actual unit interval satisfies
```math
  \ln\!\left(\frac{\#\{h:|E(h)-nq|\le1/2\}}p\right)
                      =-n I(1-2q)+o_y(n) .                              \tag{4}
```
The error here is at fixed $q$. This holds at **every** sufficiently large reducing prime for $H<\ln2$. The direct Fourier argument below already gives the claim when $2H<\ln2$ and outside a density-zero exceptional set throughout $H<\ln2$. A bound on the Haar mass next to the interval endpoints then gives the full prime range. [Cumulative fixed-unit rate and its continuity](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)

Here is the passage from a cumulative count to an interval of width one. Choose $0<2\epsilon<q$ and let $W(h)$ be the probability that a binomial variable with $n^2$ trials and success probability $E(h)/n$ is at most $n^2(q-\epsilon)$. Then $0\le W\le1$; at $E/n\le q-2\epsilon$ it is at least $1-e^{-2n^2\epsilon^2}$, and at $E/n\ge q$ it is at most $e^{-2n^2\epsilon^2}$. This follows from the bounded independent-sum tail inequality. As a finite Fourier sum it uses only frequencies $D(x)=\sum_{j<n}a_jx^j$ with integer coefficients of total absolute value at most $n^2$. This support statement uses the degree in $E/n$ of the binomial probability. It is independent of the Fourier coefficients' magnitudes.

Choose an embedding $\beta$ of $y$ with $|\beta|>1$. There is an integer $b=n+O_y(\ln n)$ such that $|\beta|^b>n^2\max_{j<n}|\beta|^j$. None of those native frequencies can equal $\pm y^i$ for $b\le i<b+n$. A nonzero difference has norm at most $(n^2+1)^d M(y)^{b+n}$, with $d$ the degree. For $2H<\ln2$, the norm is below $p$ eventually. Thus at every such reduction
```math
       \sum_h W(h)\cos(2\pi h x^i/p)=0\qquad(b\le i\lt b+n).              \tag{5}
```
For $H<\ln2$ the same conclusion follows after a density-zero exclusion. The distinct $D(y)$ number at most $\exp(nH+O_y(\ln n))$ by the fixed embedding box, since the coefficient budget is polynomial. Each of their $2n$ differences has log norm $O_y(n)$ and therefore only $O_y(1)$ prime divisors in the dyad. The union over the dyad costs $\exp(nH+O_y(\ln n))=o(2^n/n)$ primes. All estimates use just the possible support and apply simultaneously to every binomial threshold.

Under weights proportional to $W$, (5) gives mean energy exactly $n/2$ at shift $b$. A positive fraction depending on $q$ therefore reaches energy at least $nq$. The mass initially at energy at least $nq$ tends to zero under these weights: $\sum_h W(h)/p$ is bounded below by $(1-o(1))\Pr_h(E/n\le q-2\epsilon)$, whose exponential rate is finite, whereas the discarded numerator fraction is at most $e^{-2n^2\epsilon^2}$. Since $W\le1$, at least $c_q\sum_h W(h)$ starting points cross the level. Dividing by $b+1$ gives a lower bound for the unit-interval count. Apply the cumulative rate at $q-2\epsilon$ and then take $\epsilon\downarrow0$. For the upper bound the interval lies in the cumulative test at $q+\epsilon$ eventually. Continuity of $I$ gives (4) on the preceding prime set. The change between a floor and a ceiling in the reference width changes cumulative energies by at most one and leaves the fixed-level rate intact.

## Controlling both endpoints at every reducing prime

On the native character torus use Haar probability $m$, phases $\theta_j=\chi(y^j)$ in radians and $E(\chi)=\sum_{j<n}(1-\cos\theta_j)/2$. The preceding filter and sliding argument on the torus give
```math
             m\{|E-nq|\le1/2\}=\exp[-nI(1-2q)+o_y(n)].                  \tag{6}
```
Indeed the embedding test preceding (5) gives exact orthogonality directly under Haar measure. Every step of the sliding argument is a Haar-preserving torus automorphism since $y$ is a unit. To transfer the interval exactly at all reducing primes, we estimate how much of its mass lies in a narrow strip at either endpoint.

Put $R=|\beta|>1$. Translate $\chi$ by $t$ times the real linear form on the field sending $y^j$ to $`v_j=\mathop{\mathrm{Re}}(\beta^{j-n+1})`$. It is the real part of the chosen embedding multiplied by $\beta^{1-n}$. Along the resulting line the energy is
```math
 f_\chi(t)=\tfrac12\sum_{j=0}^{n-1}\bigl(1-\cos(\theta_j+t v_j)\bigr),
          \qquad -1\le t\le1 .
```
Here $v_{n-1}=1$ and $|v_j|\le R^{j-n+1}$. Thus $|f_\chi(t)-E(\chi)|\le C_y$. Choose an integer $k\ge1$ with $\sum_{l\ge1}R^{-kl}\le1/8$. In each derivative of order at least $k$, the total contribution of all terms except the last has modulus at most $1/16$. The last summands in the derivatives of orders $k$ and $k+1$ are the sine and cosine of the same angle, up to sign and a factor $1/2$. Consequently their full derivatives have maximum modulus at least $1/(2\sqrt2)-1/16>1/4$ at each $t$. Both derivatives have Lipschitz constant at most $9/16$. Partition $[-1,1]$ into intervals of length at most $1/4$. Choosing the order at the midpoint gives on each interval a derivative of order $`l\in\{k,k+1\}`$ with modulus bounded below by $1/8$.

On such an interval the set $|f_\chi(t)-a|\le\delta$ has length at most $C_l\delta^{1/l}$. Indeed if this set has length $M>0$, it contains $l+1$ ordered points with consecutive gaps at least $M/(2l+2)$, by selecting points at separated measure quantiles. Their order-$`l`$ divided difference of $f_\chi-a$ has modulus at most $C_l\delta/M^l$ by interpolation, and at least $1/(8l!)$ by the generalized mean-value theorem. Summing over the partition and using Haar translation invariance now gives, uniformly in $a$, $n$ and $0<\delta\le1$,
```math
   m\{|E-a|\le\delta\}
       \le C_y\delta^{1/(k+1)}m\{E\le a+C_y+1\}.                        \tag{7}
```
The cumulative factor is present because the line can meet the strip only when its starting energy is at most $a+C_y+\delta$.

The trace-dual rounding couples $m$ to uniform characters at each reduction with total phase error $O_y((n^d e^{nH}/p)^{1/d})$. Therefore for any $0<\kappa<(\ln2-H)/d$ the error in the **unnormalized** energy is at most $\delta_n=e^{-\kappa n}$ eventually. At $a=nq\pm1/2$ the cumulative factor in (7) is $\exp[-nI(1-2q)+o_y(n)]$ by continuity of the fixed-unit rate. Hence the two strips of width $\delta_n$ at the endpoints together have exponentially smaller mass than (6). Every remaining native point in the interval rounds to a finite character in the same interval. Coupling the upper bound to the enlarged cumulative tail proves (4) at every reducing prime. A neutral conjugate gives sharper estimates in intervals of shrinking width. [Trace-dual rounding and its deterministic error](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#coupling-the-finite-characters-to-haar-measure) · [Shrinking intervals at a neutral conjugate](the-density-in-narrow-spectral-intervals-at-a-neutral-conjugate.md)

## Counting upward crossings instead of vertices

There is also a directed-edge version of the same criterion. Count the characters $h$ with $E(h)<n/4\le E(xh)$. In the lower-bound proof the first crossing has precisely this orientation, so the count of those directed edges is itself at least $p\rho^2/50$ under the conditions of (2). Each edge has at least one endpoint in the unit interval, and each vertex of that interval is incident with at most two edges of the permutation $h\mapsto xh$. Thus its edge count is at most $2B$. The same-mark equivalence, the density-one criterion, and the limiting rate (4) at any interior threshold all hold for upward crossings as well. The number of downward crossings equals the number of upward crossings on every closed multiplicative orbit, by telescoping the indicator of the sublevel set.
