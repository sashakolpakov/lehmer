# Fourier mass on every interval at one multiplier

Use an $n$-bit prime $p$, a multiplier $x$ of order at least $n$ and $X=2^n$. The sums here are taken in $`\mathbb F_p`$. We use the [Fourier product, Abel average and quadratic weight](the-quadratic-fourier-weight-and-the-abel-limit-on-the-prime-cycle.md) at the **same** input throughout. The number of positions is always $n$.

## A pointwise comparison with the near-maximal frequencies

Put $q=\lceil\sqrt n\rceil$ and

```math
 D=\ln\frac{p}{\#\{\xi\in\mathbb F_p:
            |\sum_{i=0}^{n-1} e_p(\xi x^i)|\ge n-1\}},
 \qquad \eta=\frac{\ln\ln n}{\ln n}.
```

Except at $O(X\exp(-\ln^2 n))$ primes the following holds simultaneously for every eligible $x$ with $D\le0.22n$. With $w(k)$ the squared Fourier product for this alphabet at step $1/(nq)$ and $P$ its mean, for every interval $I$ of consecutive integers and every $K\ge1$,

```math
 \boxed{\begin{aligned}
 \left|\sum_{k\in I}w(k)-|I|P\right|
      &\le \exp\big(O(D/\ln^2 n)\big),
 \\ \ln R_K&=\min(\ln K,D)+O(\eta D),
 \\ \ln R&=D+O(\eta D).
 \end{aligned}}                                                      \tag{1}
```

The first error is **absolute** and independent of the length and location. For example once $`|I|P\ge\exp(D/\ln n)`$ the relative error is exponentially small in $D/\ln n$. Thus the second order Abel coefficient recovers the exponent of the near-maximal count, even when that exponent is sublinear.

There is a more precise location of the transition for interval masses. Write $`B_2=-\ln P`$. For $1\le m\le p$,

```math
           \ln\sum_{k=0}^{m-1}w(k)
               =(\ln m-B_2)_++O(D/\ln^2 n).                          \tag{2}
```

Indeed the first sum contains $w(0)=1$. When $mP$ is more than twice the absolute error bound use (1) directly. Otherwise the lower bound one suffices. Equivalently the normalized initial average has negative log $`\min(\ln m,B_2)+O(D/\ln^2 n)`$. Here $`B_2=D+O(\eta D)`$. The same estimate for the maximum over all intervals of length $m$ follows immediately.

## A uniform lift through this range

Use the modular relation lattice $\Lambda$ on the first $n$ powers, $v=\tfrac12\ln n$, and the cost

```math
 B=\min_{M\subseteq\Lambda}
          \big(\ln\det M+v(n-\mathop{\mathrm{rank}}M)\big).
```

The [uniform alphabet comparison (1)](../2026-12-19/the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#the-finite-comparison) gives $`D,B_2=B+O(\eta B)`$, by sandwiching collision entropy between negative log peak and log support. We have $B\gg n/\ln^3 n$ by the [prime-field determinant estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md). Thus for $D\le0.22n$ and $n$ large we have $B\le0.225n$.

Take the greatest-rank minimizer $M$, of codimension $k\le B/v$. At width $2n$ the two disjoint copies give cost at most $`2B<\ln p`$ at the same threshold $v$. Thus the greatest-rank minimizer there is saturated in $\mathbb Z^{2n}$ and contains every shift of $M$ fitting there. These are the [minimizer properties and gcd argument](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase). In detail, the projection of a new direction off the minimizing span would have determinant per dimension strictly above $e^v$, whereas the corresponding orthogonal quotient of a shifted minimizer has determinant per dimension at most $e^v$. Saturation inside the kernel follows by minimization, and a further index would be at least $p$.

Both endpoints are occupied in $M$ by shift invariance of the kernel and the same embedding property. The rational span of its shifts contains the primitive gcd $G$ of its rows. Indeed after dividing out the gcd, reduce modulo a divided row of highest degree. The other divided rows generate the unit ideal in this quotient, so polynomial coefficients of degree below $n$ suffice, and the remaining multiple of the highest row fits by division. Saturation therefore gives $G(x)=0\bmod p$.

For an irreducible factor vanishing at $x$, take a root $\beta$. The degree $d$ is at most $k$, since all rows of $M$ are multiples of that factor. Its log measure satisfies

```math
                H\le\frac{\ln\det M}{n-k}
                     \le\frac{B}{n-k}<(\ln2)/3                      \tag{3}
```

for large $n$, by Jensen on the orthogonalized rows in increasing pivot order as in the gcd argument. In particular $\beta$ is a unit since the end coefficients of the factor are nonzero integers of modulus below two. If it were cyclotomic its order would be the order of $x$ since its degree is below $p-1$. Padding the rows to that order then contradicts the [full cycle bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). Thus this is a nontorsion lift.

All native differences $f$ of unscaled digit sums at $\beta$ use the alphabet $[-q+1,q-1]$. The [projected cube bound](../2026-12-19/the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#counting-the-entire-support) applied to $M$, which also consists of native relations, gives

```math
 \ln\#\{f\}\le \ln\det M+k\ln(2q)+\tfrac12\ln\binom nk
                     \le B+O(\eta B).                               \tag{4}
```

Here $k\le B/v$ and $n/B\ll\ln^3 n$. This step makes no assumption about the preservation of native fibers.

## Paying once for every multiplier

For any fixed unit of degree $d\le n$ and log measure at most one, the [harmonic sum bound (10)](the-quadratic-fourier-weight-and-the-abel-limit-on-the-prime-cycle.md#a-harmonic-sum-controls-every-scale-at-once) controls $L$ at all its reductions. We also need a version with no probability weights. Let $U$ denote the number of distinct native differences, including zero, and put

```math
                A_d=C_1 d/\ln(2d)+3\ln^2 n.
```

Outside $O(X\exp(-\ln^2 n))$ primes, simultaneously for every such unit, every reduction and every $2\le q\le n$,

```math
 L\le e^{A_d},\qquad
 \max_{\substack{a\ne0\\m(a)>0}}\frac p{\|a\|_p}\le U e^{A_d}.          \tag{5}
```

Indeed the same harmonic sum proof with mass one per distinct native difference bounds the sum over primes of the maximum on the left of the second estimate by $O(Xn^3U)$. Markov's inequality now costs $`O(Xn^3 e^{-A_d})`$ primes per unit and alphabet for both bounds. The [bounded measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) bounds the number of units of degree $d$ in question by $\exp(O(d/\ln(2d)))$, including the conjugates. Choose $`C_1`$ sufficiently large and sum. This explains why the input may be selected after the prime.

Apply (5) to (3). Then $`A_d\ll B/\ln^2 n`$ by $d\le B/v$ and $B\gg n/\ln^3 n$ (split at $d=\sqrt n$). The interval bound follows from the geometric series estimate in (8) of the linked proof. Moreover (6) and (8) there give

```math
       R_K\ll L\min\{K,U e^{A_d}\},\qquad
                    R\ll L U e^{A_d}.
```

Combining (4), (5) and the lower bound $`R_K\gg\min(K,e^{B_2})`$ proves (1).

## Ordinary binary sums and their first integer hit

Return to $q=2$, put $`Y=\sum_{i<n}\{0,x^i\}`$, $`S=\ln|Y|`$, $s=S/n$ and $T=\ln(1/s)$. Take $s$ sufficiently small. Outside the same size exceptional set, uniformly in $x$,

```math
 \begin{aligned}
 \left|\sum_{k\in I}w(k)-|I|P\right|&\le\exp\big(O(S/(T\ln n))\big),
 \\ B_2-O(1)\le\ln R &\le S+O(S(\ln T)/T),
 \\ \boxed{\displaystyle
 S-\ln n\le \ln(p/g) &\le S+O(S(\ln T)/T),}
 \\ g&=\min\{a\in[n,p-1]\cap\mathbb Z:a\bmod p\in Y-Y\}.
 \end{aligned}                                                       \tag{6}
```

The last estimate concerns the **original** sums, without division by $2n$. In particular the leading constant is one along every sequence $s\to0$ among these primes. The [previous estimate](../2026-12-21/the-first-integer-collision-after-rotating-the-binary-sums.md) had an error involving $`2S-\ln|Y+x^nY|`$, which need not be assumed small here.

Indeed the [individual binary lift (5)–(6)](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) gives a nontorsion unit of log measure at most $2s$, degree $d\ll S/T$ and native log support at most $2S$. Thus $`A_d\ll S/(T\ln n)`$, again using $S\gg n/\ln^3 n$ by the [binary bound (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). The first line follows from (5).

We can require that distinct native signed differences reduce distinctly. In fact each candidate with native log support at most $`2s_0 n`$ has at most $`e^{8s_0 n}`$ pairs of differences, for a sufficiently small fixed upper threshold $`s_0`$ on $s$. The log norms of nonzero differences of differences are $O(n\ln n)$, and the number of candidates through degree $n$ is $\exp(O(n/\ln n))$. The extra deletions therefore fit in our exception. Now $`U=|Y-Y|`$, which equals $`|Y+Y|`$ by complementing bits. By the [ordinary sumset comparison (1) and (3)](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support),

```math
                         \ln U=S+O(S(\ln T)/T).
```

Use (5) as before to obtain the bounds on $R$.

For the first hit, repeat the unweighted estimate in (5) without division, restricting to the positive representatives $`n\le a<p`$ and using $p/a$ in the maximum. Every norm in the proof is nonzero since at a contracting embedding the absolute value of a signed binary difference is strictly less than $n$. This gives the upper bound on $\ln(p/g)$. The mean length of gaps spanning $n$ steps in the circular ordering of $Y$ is $`np/|Y|`$ and each such gap is at least $n$. There are at least $n+1$ points by the order assumption. This proves the lower bound.

For the rotated set $x^jY$ with $n^6\le j\le n^{10}$ the same estimate holds simultaneously for the smallest positive spacing, with the lower bound improved to $S$. In this case use $\beta^j f-a$ inside the norm. At a contracting embedding of modulus at most $\exp(-H/d)$ the first term has modulus at most $`n\exp(-jH/d)<1`$ by $H\gg1/\ln^3 n$. The log norms and number of shifts still cost only polynomial factors. The smallest positive spacing has upper bound $`p/|Y|`$ by averaging.

All the comparisons above concern the size of the exponent at an individual input. They leave open a fixed positive lower bound on that exponent.

## A single set of free positions across all scales

Keep the binary assumptions of (6). Say a reading is free on a set $J$ of positions if its binary representations realize every binary assignment on $J$. Let $\mu$ be the fair binary law on the unscaled $Y$. Fix $`0\le\delta<1/2`$ and put

```math
   \lambda=-\log_2(1-\delta),\qquad
   M_\delta=\sum_{y\in Y}\mu(y)^\lambda\ge\exp((1-\lambda)B_2).
```

The inequality follows by Jensen applied to $u^{\lambda-1}$ at $u=\mu(y)$ under the law $\mu$. The following estimate holds at **every prime**. There is one set $J$ satisfying

```math
       \big||J\cap I|-\delta|I|\big|\le C\sqrt{|I|S}
           \quad\text{for every interval of positions }I             \tag{7}
```

such that at **every** real $`2\le K\le M_\delta/(64n)`$ at least $`M_\delta/(32K)`$ distinct integers $a$ in $[n,p/K]$ have this property. The residue $a$ is a signed sum of the first $n$ powers with **any prescribed ternary coefficients on $J$**. All coefficients outside $J$ may be chosen after seeing the prescription.

Outside $O(X\exp(-\ln^2 n))$ primes, one can take the **same** $J$ across all scales with the interval sharpened to

```math
 \boxed{\displaystyle
       \max\{n,(p/K)\exp(-C_2 S/(T\ln n))\}
                              \le a\le p/K .}                        \tag{8}
```

The constants are absolute and $\delta$ can be prescribed as a function of $n$. Thus for $\delta=0$ each of these annuli has $\gg e^S/K$ distinct signed readings. For fixed $\delta>0$ one gets common freedom on $(\delta+O(\sqrt s))n$ coordinates and an exponential number of readings whenever $\ln K$ stays sufficiently below $`(1-\lambda)B_2`$. A fixed power saving in $p$ still requires control of the growth exponent.

### Choosing the set before the prime

For any binary fiber $\mathcal F$ let $\mathcal D$ be its family of free sets. It is decreasing under inclusion, and $`|\mathcal D|\ge|\mathcal F|`$. Indeed split on the last bit. The free sets omitting that bit include the union of the two free families on the shorter word, and those using it include their intersection with that bit adjoined. Induction proves the claim.

For a decreasing family of fair mass $u$, a random subset with independent inclusion probability $\delta$ belongs to it with probability at least $u^\lambda$. For $`0<\delta<1/2`$ split as before with section masses $v\ge w$. The induction step is

```math
          (1-\delta)v^\lambda+\delta w^\lambda
                       \ge ((v+w)/2)^\lambda .
```

Indeed $(1+y)^\lambda\le 1+(2^\lambda-1)y^\lambda$ on $[0,1]$ by differentiating $((1+y)^\lambda-1)/y^\lambda$ for $y>0$. At $\delta=0$ use $J=\varnothing$.

Consequently the expected number of readings free on a random $J$ is at least $`M_\delta`$. By Hoeffding and a union bound the probability of failing (7) is at most $2n^2\exp(-2C^2 S)$. Since $`|Y|=e^S\ge n+1`$, the contribution of such sets to the expectation is less than $1/2$ for large $C$. Select a maximizing $J$ under (7), breaking ties lexicographically. Let $W$ be the free readings, so $`N=|W|\ge M_\delta/2`$. This choice uses only the partition of binary words into fibers.

Take two independent uniform points of $W$ and write $\rho(a)$ for their difference law. In particular $\rho(a)\le 1/N$. Partition the prime cycle into $\lceil K\rceil$ consecutive intervals of nearly equal sizes. Two points fall in the same interval with probability at least $1/\lceil K\rceil$. Discard distances below $n$ at a cost at most $2n/N\le 1/(16K)$. The interval diameters are at most $p/K$. By symmetry,

```math
                   \sum_{n\le a\le p/K}\rho(a)\ge 1/(4K).            \tag{9}
```

Each nonzero term admits every ternary assignment on $J$, by prescribing the two binary representations independently. This proves the all-prime statement.

### Keeping the mass in an annulus

After the deletions in the proof of (6), the partition is the native one. For each candidate lift choose the maximizing $J$ on this partition. Give the native free readings uniform weight. We can now apply the harmonic estimate once more, with these weights chosen independently of the reducing prime. As for the first hit in (6), the restriction $a\ge n$ permits the unscaled differences. The identical norm count, summing probabilities of native differences of free readings, gives simultaneously over all reductions

```math
                \sum_{n\le a\lt p}\frac p a\rho(a)\le e^{A_d}
```

outside the same size exception by the union bound in (5). The part of (9) below $`p/(8K e^{A_d})`$ therefore costs at most $1/(8K)$. At least $N/(8K)$ distinct integers remain. Since $`A_d+\ln8\ll S/(T\ln n)`$ this proves (8) with room in the count.
