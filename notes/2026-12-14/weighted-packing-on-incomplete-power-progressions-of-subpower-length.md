# Weighted packing on incomplete power progressions of subpower length

Write $L=\ln P$ for a prime $P$ and fix $C>56.25$. Let $N$ consecutive powers of $x\in\mathbb F_P^\times$ be distinct, with $N\ge\exp(CL/\ln L)$. For all sufficiently large $P$ in terms of $C$, one can select

```math
             m=\left\lfloor\frac{\ln P-\ln\ln P-6}{\ln(3/2)}\right\rfloor
             \tag{1}
```

of these original positions such that the empty subset is the only subset of sum zero, and at each nonzero residue the sum of $2^{-|S|}$ over subsets $S$ with that sum is at most $7/10+O(e^{-m/2000})$. In particular every fiber, including the empty subset at zero, has total weight at most one. This reaches the counting upper bound $\ln P/\ln(3/2)$ to within $O(\ln\ln P)$ positions. That upper bound follows by summing the fiber weights over all $P$ residues.

The example $C=57$ already allows an incomplete progression of length $P^{o(1)}$. The estimate follows by applying Garaev's multilinear bound with its explicit dependence on the number of variables, then using the random packing theorem for laws with small Fourier bias. [Garaev, Theorem 4.1 and Corollary 4.2](https://www.mathnet.ru/links/ad27d33a54917f2c93d0a5ac9ef792ae/rm9367_eng.pdf#page=34) · [Random packing theorem](the-largest-weighted-fiber-of-randomly-selected-powers-in-a-prime-cycle.md)

## Fourier bias of the original interval

Write $e_P(v)=\exp(2\pi i v/P)$. For a sufficiently large prime, Garaev's Theorem 4.1 applies to $3\le r\le1.44\ln\ln P$ sets $X_i\subset\mathbb F_P^\times$ and any fixed $c>0$. If

```math
              |X_1||X_2|(|X_3|\cdots|X_r|)^{1/81}>P^{1+c},
```

the mean of $e_P(u_1\cdots u_r)$ over their Cartesian product has absolute value $O(P^{-0.45c/2^r})$. Garaev's Corollary 4.2 uses shifts in the exponent interval to prove qualitative cancellation for primitive roots at the constant $57$. Here are the error and the order hypothesis needed for (1).

Set $\sigma=1/1000$, $r=\lfloor1.44\ln L\rfloor$, and

```math
                    M=\left\lfloor N e^{-L^\sigma}/r\right\rfloor .
```

For large $P$ these are positive, with $3\le r$ and $M\le N$. Write the observed exponents as $j_0+[0,N)$. Add to a uniform exponent from this interval the sum of $r-1$ independent exponents uniform in $[0,M)$. The change in expectation of any complex phase of modulus one is at most $2(r-1)M/N\le2e^{-L^\sigma}$. Indeed a particular shift $s$ replaces at most $s$ terms of the averaged interval, and averaging over the shifts gives the assertion.

For a nonzero frequency $v$, the shifted mean of $e_P(v x^j)$ is Garaev's mean with sets $`X_1=vx^{j_0}\{x^i:0\le i<N\}`$ and $`X_2,\ldots,X_r=\{x^i:0\le i<M\}`$. The order condition gives cardinalities $N$ and $M$. The logarithm of their weighted size in the hypothesis is

```math
        \ln N+\left(1+\frac{r-2}{81}\right)\ln M
          \ \ge\ \left(\frac{1.44C}{81}-o(1)\right)L .
```

Here $\ln M\ge CL/\ln L-L^\sigma-O(\ln r+1)$, and the coefficient $1.44C/81$ exceeds one. Fix $c$ strictly between zero and $1.44C/81-1$. Since $L/2^r\ge L^{1-1.44\ln2}$ and $1-1.44\ln2>0.0018$, the error in the multilinear estimate is $o(e^{-L^\sigma})$. The bounded shift error proves a bias estimate for the uniform law on these actual powers,

```math
      \max_{v\ne0}\left|\frac1N\sum_{i=0}^{N-1} e_P(v x^{j_0+i})\right|
                              = O(e^{-L^{1/1000}}).                       \tag{2}
```

In particular this is $o(L^{-B})$ for every fixed $B$. If $C=500$, taking instead $r=\lfloor(\ln L)/2\rfloor$ and $\sigma=1/2$ gives $O(e^{-\sqrt L})$ by the same calculation. The weighted size coefficient then tends to at least $250/81>1$, and $1-(\ln2)/2>1/2$.

## Sampling with positive representatives

Let $q$ be a prime between $5(3/2)^m$ and $10(3/2)^m$, obtained by applying Bertrand's postulate at the integer part of the lower endpoint. Then $q\asymp P/L$ and $mq<P$ for all sufficiently large $P$. Indeed $10m(3/2)^m/P\le 10e^{-6}/\ln(3/2)<1$.

Let $\mu$ be the law on $\mathbb F_q$ obtained by sampling an original power conditional on its positive representative lying in $[1,q]$, and reducing that integer modulo $q$. To estimate the bias of $\mu$, extend $e_q(kt)$ on $1\le t\le q$ by zero to $\mathbb F_P$. Its constant Fourier coefficient vanishes for $1\le k<q$. The normalized Fourier coefficients have total absolute value $O(\ln P)$: the coefficient at $j$ is bounded by

```math
            \frac1P\min\!\left(q,\frac1{2\|k/q-j/P\|}\right).
```

Here distance is to the nearest integer and the first entry of the minimum applies at zero distance. The two nearest frequency grid points cost $O(q/P)$; the others give a harmonic sum. The same bound on the total absolute value holds at $k=0$, where the constant coefficient is $q/P$. Fourier inversion and (2) give probability $q/P+O(L e^{-L^{1/1000}})$ for the conditioning event. Division by this probability shows that

```math
         \max_{1\le k\lt q} |\widehat\mu(k)|
               \ll (P/q)L e^{-L^{1/1000}} = o(1/m).                    \tag{3}
```

The random packing theorem applies to $m$ independent samples from $\mu$ since $(3/2)^m/q\in[1/10,1/5]$. With probability tending to one the sampled residues are distinct and their maximum nonempty weight is $1/2+(3/2)^m/q+O(e^{-m/2000})$. Distinct auxiliary residues imply distinct power positions. Every nonempty integer subset sum lies in $[1,mq]\subset[1,P-1]$. Equality of original subset sums modulo $P$ therefore implies equality of their integer sums, hence equality modulo $q$. The nonzero original fibers inherit the upper bound and the original zero fiber contains just the empty subset. [Small-bias theorem and its finite-moment proof](the-largest-weighted-fiber-of-randomly-selected-powers-in-a-prime-cycle.md#sampling-laws-and-short-signed-sums)

## Transfer to a shorter list at another prime

Let $y$ be a multiplier in $\mathbb F_Q$ and consider its first $a$ powers. Suppose all signed polynomials of degree below $a$ vanishing at $y$ also vanish, coefficientwise, at a specified $x$ modulo $P$. Suppose the order of $x$ and $a$ are both at least $\lceil\exp(C\ln P/\ln\ln P)\rceil$. Apply (1) to the first $\min(a,\mathrm{ord}_P(x))$ powers of $x$. Any two subset words on those same sites agreeing at $y$ agree at $x$, since their difference is a signed return. Consequently each fiber at $y$ is contained in a passing fiber at $x$. This gives (1), with the same bound on the nonempty fibers, for those positions in the original $a$-site list. Only this direction of containment is needed.

For this single auxiliary reading its length hypothesis gives $\ln P=O_C(\ln a\ln\ln a)$ as $a\to\infty$. In fact $u/\ln u$ is increasing for $u>e$, and at $u=(2/C)\ln a\ln\ln a$ it exceeds $(\ln a)/C$ for sufficiently large $a$. A linear fraction on the original short schedule $a=\lfloor\log_2\lceil\log_2 Q\rceil\rfloor$ remains open.

There is also a constraint on applying the random packing theorem directly to any law $\nu$ supported on the $a$ available scalar residues at an auxiliary prime $q$. Parseval and Cauchy–Schwarz give

```math
       \max_{k\ne0}|\widehat\nu(k)|^2
             \ \ge\ \frac{q\sum_t\nu(t)^2-1}{q-1}
             \ \ge\ \frac{q/a-1}{q-1}.                               \tag{4}
```

At $m\ge\delta a$ for fixed $\delta>0$ and $q\asymp(3/2)^m$, the lower bound on the bias itself is $(1-o(1))/\sqrt a$. Thus (3)'s maximum-bias criterion cannot hold on this schedule. Estimates averaged over exceptional frequencies and the actual equality patterns can still bear on that case. [Fourier moments on short lists at the original prime](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md)

The obstruction persists for any fixed number $t$ of positions used per sampled scalar. Allow any sampling law supported on sums of at most $t$ signed generators, with repetitions. After $k$ independent samples every endpoint has signed coefficient vector of $\ell^1$ norm at most $tk$, so there are at most $2^{tk}\binom{a+tk}{tk}$ endpoints. Stars and bars counts the unsigned vectors and at most $tk$ signs can occur. Write $\beta$ for the maximum bias. Parseval bounds the collision probability of the $k$-step law above by $q^{-1}+\beta^{2k}$ and Cauchy–Schwarz bounds it below by the reciprocal of this endpoint count. If $\ln q\ge\theta a$ for fixed $\theta>0$, choose $\epsilon>0$ small enough that

```math
 \epsilon\ln2+(1+\epsilon)\ln(1+\epsilon)-\epsilon\ln\epsilon<\theta/2 .
```

For $k=\lfloor\epsilon a/t\rfloor$ the support bound is then at most $e^{\theta a/2}$ at large $a$. It follows that $\liminf\beta\ge\exp(-\theta t/(4\epsilon))>0$. Thus laws on pairs, triples or any bounded number of the original positions also face a fixed lower bound for their maximum bias in this regime.

## A high Fourier moment that works on the original width

For the same law on signed sums of at most $t$ positions, put

```math
             M=\frac1q\sum_{\xi\in\mathbb F_q}
                            |\widehat\nu(\xi)|^{2a}.
```

Let $Y$ count the ordinary binary endpoints at the original mark. For any compatible auxiliary reading its own binary endpoint count is at most $Y$; the original prime itself is allowed. For $1/3\le z<1$ one has

```math
        \ln Y\ \ge\ \frac{\ln2}{\ln((1+z)/(1-z))}
                  \left[-\ln M-ta\ln(1/z)\right].                      \tag{5}
```

Indeed $M$ is the collision probability of the sum of $a$ independent samples. Its support lies in the Cayley ball of radius $ta$ for the signed original generators at the reading used. The reciprocal collision probability is at most the size of that ball. The binary-support bound for the Cayley growth series gives the ball an upper bound $z^{-ta}((1+z)/(1-z))^{\log_2 Y}$. This proves (5). In particular if $M\le e^{-\gamma a}$ for a fixed $\gamma>0$, choose $z=\max(1/3,\exp(-\gamma/(2t)))$. Equation (5) yields exponential growth of the original ordinary sums even if some nontrivial Fourier coefficients are arbitrarily close to one. [Cayley growth series, equation (1)](../../research/lehmer-mahler-measure/cayley-balls-and-the-binary-subset-sum-growth-series.md)

For the uniform law on the $a$ original labelled singleton generators, this moment condition also follows from exponential binary growth, without a restriction on the order or width. Let $d$ be the largest number of positions with distinct binary sums. Select the lexicographically first binary representative for each of the $Y$ endpoints. If these representatives realize every bit pattern on a given set of coordinates, those coordinates are dissociated. Indeed a relation between two patterns there would let one replace the larger pattern by the smaller in a representative with the larger pattern. The Sauer–Shelah bound gives $Y\le\sum_{i\le d}\binom ai$. Hence $Y\ge e^{ca}$ for a fixed $c>0$ implies $d\ge\delta a$ for some $\delta(c)>0$. [Representative argument and binomial bound](../../research/lehmer-mahler-measure/growth-between-consecutive-layers-of-prime-cycle-subset-sums.md)

At each site draw an independent Poisson variable of mean one. Conditioned on their total being $a$, the occupancy counts have the multinomial distribution of the $a$ samples from $\nu$. At each of the $d$ dissociated sites, the Poisson variable is a mixture with probability $2/e$ of a fair bit and otherwise a variable at least two. Condition on the choice of active fair bits, all remaining variables and the complement of the dissociated set. For $j$ active fair bits every endpoint has probability at most $2^{-j}$. Averaging gives an unconditioned peak at most $(1-1/e)^d$. The conditioning event for the total has probability $e^{-a}a^a/a!\asymp a^{-1/2}$. The collision probability is at most the conditioned peak, so

```math
              M\le\frac{e^a a!}{a^a}(1-1/e)^d .
              \tag{6}
```

Consequently a uniform positive binary growth rate on the prescribed original prime lists is equivalent to exponential decay of this single moment of order $2a$ on the same lists. The fixed-order spectral moment estimates in the linked short-list study do not supply this growing-order estimate.

## The limiting prime-cycle moment and its near minimizers

For every prime $p$ take $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and a multiplier $x$ of order at least $n$. For a positive integer $k$ define

```math
 M_{p,x}(k)=\frac1p\sum_{v\in\mathbb F_p}
        \left|\frac1a\sum_{j=0}^{a-1} e_p(vx^j)\right|^{2k},
 \qquad R_{p,x}=-\frac1a\ln M_{p,x}(a^2).
```

Let $H_0$ denote the infimum of the logarithmic Mahler measures of nontorsion algebraic units. Then

```math
          \liminf_{p\to\infty}\ \min_{\mathop{\mathrm{ord}}_p(x)\ge n}
                                 R_{p,x}=H_0 .                         \tag{7}
```

There is also a characterization of all sequences attaining this liminf. Eventually each list has a signed relation, with a marked nontorsion irreducible factor of degree $d$ and logarithmic measure $H$. Along such a sequence $R_{p,x}\to H_0$ if and only if $H\to H_0$ and $d\ln a/a\to0$. A signed relation here means a nonzero polynomial of degree below $a$ with coefficients in $`\{-1,0,1\}`$ vanishing at $x$. The assertion covers sequences of primes tending to infinity.

For a list with a signed relation, remove its initial zero coefficients, make it monic and choose a monic irreducible factor $f$ vanishing at $x$ in $\mathbb F_p$. Its constant coefficient is $\pm1$, $d\le a-1$, and $e^H\le\sqrt a$ by the coefficient two-norm of the signed relation. It is nontorsion since any cyclotomic polynomial of degree $d$ has conductor at most $2d^2<n$ for large $a$. A root $\alpha$ of $f$ has all the same walk collisions as the prime list for each $k\le a^2$, once $a$ is large. In fact any difference $G$ of two walk sums has coefficient one-norm at most $2k$. If $f$ does not divide $G$, then

```math
        1\le |\mathop{\mathrm{Res}}(f,G)|\le (2k)^d e^{(a-1)H}
                \le (2a^2)^a a^{a/2} < 2^{2^a-1}\lt p .
```

Thus a modular zero forces an exact relation at $\alpha$, and every exact relation reduces to a modular zero. This also makes $f$ independent of which signed relation or factor was chosen: $f$ divides each observed signed relation, and a second marked factor has coefficient one-norm at most $2^a\sqrt a$ by the root product. Its nonzero resultant with $f$ would be bounded by $(2^a\sqrt a)^d e^{aH}<p$ for large $a$. [Short-prefix lift and conductor estimate](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For $k=a$ or $a^2$, let $\lambda=k/a$. Choose two independent arrays of independent Poisson variables of mean $\lambda$, one variable per site. Conditioning each array on total $k$ yields two independent multinomial walks. The cost in the probability upper bound is $(e^k k!/k^k)^2=O(k)$. The unconditioned native collision is the integral over the character torus of $\mathbb Z[\alpha]$ of the product of $\exp(-4\lambda\sin^2(\pi y_i))$, where $y_i$ is the phase in turns at $\alpha^i$. Each factor is at most $`\exp(-16\lambda\|y_i\|^2)`$. The Gaussian progression estimate therefore gives, for every integer $r\ge1$, with $t=\pi^2/(16\lambda r)$ and $\Theta(u)=\sum_{j\in\mathbb Z}e^{-u j^2}$,

```math
 -\ln M_{p,x}(k)\ \ge  \frac{a}{r}\ln\frac{\Theta(t)}{\Theta(t e^{2rH})}
  +\min(d,a/r)\ln\Theta(t e^{2rH})-O(\ln(2k)).                     \tag{8}
```

The estimate bounds the integral of $`\exp(-16\lambda\sum_i\|y_i\|^2)`$ directly. Consecutive powers supply rational progression rank $\min(d,a/r)$ after the Hölder power. Poisson summation gives the first term divided by $a$ as $H+r^{-1}\ln[\Theta(16\lambda r)/\Theta(16\lambda r e^{-2rH})]$. In particular for $k=a$ and $H\to0$, taking $r$ nearest to $1/(2H)$ gives $-a^{-1}\ln M_{p,x}(a)\ge H(1-O(e^{-c/H}))-O(\ln a/a)$ for an absolute $c>0$. [Gaussian progression integral](../2026-12-13/random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates) · [Progression estimate retaining the rank](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Earlier Poisson estimates for sampling powers on longer lists](../../research/lehmer-mahler-measure/sampling-powers-at-a-prescribed-weight-in-the-prime-cycle.md)

At $k=a^2,r=1$, the first term in (8) divided by $a$ is increasing in $H$. At any fixed $h\ge0$ its value is $h+O_h(e^{-c_h a})$. Since $H\ge H_0$, every list with a signed relation satisfies $R_{p,x}\ge H_0-o(1)$ uniformly. For every fixed bound $H\le B$, the rank term divided by $a$ is at least $(d/a)(\tfrac12\ln a-O_B(1))$ by Poisson summation. Thus any sequence of these lists with $R_{p,x}\to H_0$ has $H\to H_0$ by monotonicity, and then $d\ln a/a\to0$ by the rank term.

If the list has no signed relation, all $a$ positions are dissociated. A Poisson variable with mean $a$ is a sum of independent Poisson variables with means one and $a-1$. The fair-bit argument of (6) bounds the unconditioned peak at the prime by $(1-1/e)^a$. Conditioning one array on total $a^2$ multiplies this bound by $O(a)$, and $M_{p,x}(a^2)$ is at most the resulting peak. This gives $R_{p,x}\ge-\ln(1-1/e)-o(1)>H_0$. Indeed the real root of $T^3-T-1$ is less than $4/3$ and its two conjugates are a nonreal pair of modulus below one. This polynomial is irreducible by the rational-root test. Hence $H_0\le\ln(4/3)<-\ln(1-1/e)$.

For the upper bound, at any scalar reduction of any unit of degree $d$ and logarithmic measure $H$, the number of $k$-step endpoints is at most $(C(k+1))^d e^{(a-1)H}$ for an absolute $C$. At each conjugate $z$ the endpoint has size at most $k\max(1,|z|)^{a-1}$. Cover the real intervals and complex disks with boxes of diameter less than one. Two distinct algebraic integers in the same product box would have a nonzero integral norm of their difference of absolute value less than one. Cauchy–Schwarz bounds $M_{p,x}(k)$ below by the reciprocal of the endpoint count. This proves the converse near-minimizer assertion.

Finally each fixed nontorsion unit has a positive density of completely splitting primes in its Galois closure. Up to $X$, all reductions of order below $\lceil\log_2 X\rceil$ occur among the prime divisors of the product of the absolute norms of $\alpha^j-1$ for $j\le\lceil\log_2 X\rceil$. Its logarithm is $O_\alpha((\ln X)^2)$, so infinitely many splitting primes admit eligible reductions. Taking $k=a^2$ there proves that the left side of (7) is at most $H$ for every fixed source. Taking the infimum proves (7). A positive absolute value of this prime-cycle moment rate is still open. [Milne, Chebotarev density theorem](https://www.jmilne.org/math/CourseNotes/ANT210.pdf#page=129) · [Order exclusion at splitting primes](../2026-12-13/the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)

### A finite-catalogue threshold for attainment

The infimum $H_0$ is attained by a nontorsion unit if and only if there is a fixed $C$ and infinitely many eligible prime lists with

```math
                           R_{p,x}\le H_0+C\frac{\ln a}{a}.                \tag{9}
```

Indeed these lists have a signed relation eventually, and monotonicity in (8) forces $H\le H_0+1$ eventually. Uniformly on this fixed interval the first Gaussian term at $r=1$ differs from $aH$ by $O(ae^{-ca})$ for an absolute $c>0$, since $H_0\le\ln(4/3)$. The rank term is at least $d(\tfrac12\ln a-O(1))$ and the conditioning cost is $O(\ln a)$. As $H\ge H_0$, (9) forces bounded $d$. The monic marked polynomials then belong to a finite set: the absolute value of their coefficient of degree $d-i$ is at most $\binom di e^H$ by the elementary symmetric functions. Since their measures tend to $H_0$, one realizes $H_0$. Conversely the endpoint box for a fixed minimizing polynomial along the splitting primes gives (9). Equivalently, if the infimum is unattained, $(a/\ln a)(\min_xR_{p,x}-H_0)$ tends to positive infinity. This identifies the precision sufficient for a finite catalogue. Establishing (9) for an infinite sequence remains open.
