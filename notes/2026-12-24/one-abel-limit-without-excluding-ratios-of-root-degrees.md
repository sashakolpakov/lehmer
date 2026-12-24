# One Abel limit without excluding ratios of root degrees

## The count in the prime field

Take a sufficiently small fixed $s>0$. For primes $`2^{n-1}<p\le2^n`$ write

~~~math
         S_j(x)=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|
                   \qquad (x\in\mathbb F_p^\times).
~~~

Take a base $b$ of multiplicative order at least $n$. Choose $k$ roots $`x_i`$ with labels $`1\le h_i\le n`$, requiring $`x_i^{h_i}=b`$. Impose the following two tests.

1. For each $`h=h_i`$ and $m=\lfloor n/h\rfloor$ require the row budget

~~~math
              ((m+1)h-n)S_m(b)+(n-mh)S_{m+1}(b)\le sn .              \tag{1}
~~~

2. All $2^k$ products over subsets of the list must be distinct.

The labels can repeat. Grouping positions modulo $h$ shows $`S_n(x_i)\le sn`$. At each prime maximize $k$, allowing zero and varying $b$. Write $`I_n(s)`$ for the $\lceil2^n/n^2\rceil$-th largest maximum over the primes, padding by zeros. This is the [unrestricted common-base test](a-slow-product-in-every-large-list-of-roots-at-one-base.md#two-counts-at-one-multiplier). We impose no ratio restriction and use just its one ordinary generating function

~~~math
                       B_s(r)=\sum_{n\ge2} I_n(s)r^n .
~~~

The series converges for $`0<r<1`$ since $`I_n(s)\le n`$.

## The Abel criterion

Use the natural logarithm iterated $j$ times, denoted by $`\ln_j`$, and set

~~~math
   U(x)=\begin{cases}1,&x\le1,\\ xU(\ln x),&x>1,\end{cases}
      \qquad M_*(N)=\frac N{\ln N}U(\ln_3 N).
~~~

**Theorem.** At every sufficiently small fixed $s>0$ the following statements are equivalent.

* The real limit

~~~math
      \boxed{\displaystyle
          \lim_{N\to\infty}\frac{B_s(e^{-1/N})}{N M_*(N)}}            \tag{2}
~~~

  exists.
* $`I_n(s)/M_*(n)`$ converges.
* There is no nontorsion algebraic unit with log Mahler measure strictly below $s$.

The limits, when they exist, are zero. Thus proving existence in (2) at any one sufficiently small positive level would settle uniform exponential binary growth. This convergence remains open. The proof explains a limitation of ordinary smoothing. If the algebraic units below $s$ exist, averaging on the scale $N$ preserves variation occurring over much longer ranges.

There is an entropy version. Replace both row counts in (1) by Shannon entropies, in nats, for sums of independent fair bits times the powers. Keep the distinct product test. Write $`I_n^{\rm ent}(s)`$ for that count and $`B_s^{\rm ent}`$ for its generating function. Their corresponding limits exist precisely when the [convex entropy rank](the-convex-entropy-rank-of-connected-lists.md#changing-the-individual-test) $`\lambda_{\rm ent}(s)`$ vanishes. Existence at some sufficiently small positive level is again equivalent to uniform growth. This assertion about existence of a level does not identify the two thresholds.

## A comparison with dissociated reciprocals

For a finite union $E$ of intervals and points in $(0,1]$, write $`H_E(T)`$ for the largest number of positive integers $h$ with $h/T\in E$ for which the subset sums of $1/h$ are distinct. Let $H$ denote the count on $(0,1]$. We use the [uniform order bound and integral comparison (3)–(5)](a-differentiable-limit-for-unrestricted-dissociated-reciprocals.md#a-vanishing-absolute-error-in-the-integral-equation), in particular

~~~math
          H(T)\asymp M_*(T),\qquad
          H_E(cT)=cH_E(T)+o(M_*(T))                                  \tag{3}
~~~

uniformly for $c$ in compact subintervals of $(0,\infty)$ at fixed $E$.

For a nontorsion algebraic unit $\beta$ use the same binary log count in characteristic zero. Write

~~~math
       D_\beta(\theta)=((m+1)\theta-1)S_m(\beta)
                    +(1-m\theta)S_{m+1}(\beta),\qquad m=\lfloor1/\theta\rfloor ,
       \qquad E_\beta=\{\theta\in(0,1]:D_\beta(\theta)\le s\}.
~~~

If $`E_\beta`$ is nonempty, $`H_\beta=\ln M(\beta)<s`$ by the [single-unit lower bound (5)](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side). Conversely $`H_\beta<s`$ implies $`E_\beta`$ contains an interval $(0,c]$ for some $c>0$, by the embedding bound there. Thus each $`E_\beta`$ is a finite union of intervals and points, since away from zero there are finitely many affine pieces. In the entropy version use entropies in the definition of $D$ and write $`E_\beta^{\rm ent}`$. Each nonempty set is an interval starting at zero with the zero endpoint omitted, by [concavity](the-convex-entropy-rank-of-connected-lists.md#concavity-and-the-exact-derivative).

We prove for some finite list $`\mathcal L_s`$ depending on $s$,

~~~math
 \boxed{\begin{aligned}
        I_n(s)&=\max_{\beta\in\mathcal L_s}H_{E_\beta}(n)
                                                      +o(M_*(n)),
        \\ I_n^{\rm ent}(s)&=\lambda_{\rm ent}(s)H(n)+o(M_*(n)).
 \end{aligned}}                                                       \tag{4}
~~~

Use zero for an empty maximum. In the entropy case the second line follows from the same finite comparison and (3), since one interval contains all the others.

### Upper estimate at the original prime

First restrict to labels $h\ge\epsilon n$ at fixed $\epsilon>0$. Then $`S_m(b)\le 2sm`$ by (1), since $`h S_m(b)\le sn`$ and $m h\ge n/2$. For the entropy version the same inequality holds for the entropy. Either gives a binary collision at $b$ of length at most $\lfloor1/\epsilon\rfloor$. By [the short row transfer](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#transferring-short-rows-and-long-readings), for large $n$ all these labels at one $b$ come from one of a fixed finite list of units $\beta$. In fact factor the finitely many nonzero signed differences of these widths after removing monomials. Their endpoints are units and the order excludes cyclotomic factors. Avoid the finitely many nonzero resultants between different irreducibles and with signed differences up to length $\lfloor1/\epsilon\rfloor+1$. The entire partitions of these rows are then identical at $b$ and $\beta$, giving $`h/n\in E_\beta`$ or its entropy analogue. The same list includes every unit in characteristic zero with a parameter at least $\epsilon$ in its set.

For any one fixed $E$, labels with $h/n\in E$ contribute at most $`H_E(n)+o(M_*(n))`$ outside $o(2^n/n^2)$ primes. Indeed apply the [finite group count](a-slow-product-in-every-large-list-of-roots-at-one-base.md#the-finite-group-count) with cutoff $T=n$. It only needs the common base and injectivity of the product map for this argument. Labels supported on primes through $n/\ln n$ cost $O(n/\ln n)$ by clearing denominators in the multiplicative group. Every other label has a unique larger prime divisor $q$. That argument removes the groups with $q\mid p-1$, then removes the supports of a maximal collection of disjoint signed relations on the inner reciprocal labels, each relation inside one group. The cost is $o(n/\ln n)$ outside the stated exceptions. For a remaining label $h=qj$ we have $j/(n/q)\in E$, and the inner reciprocals in each group are dissociated. Hence the remaining count is bounded by

~~~math
       \sum_{n/\ln n\lt q\le n,\ q\ {\rm prime}}H_E(n/q)
                               \le H_E(n)+O_E(n/\ln n)
~~~

by [the prime sum comparison (3)–(4)](a-differentiable-limit-for-unrestricted-dissociated-reciprocals.md#a-vanishing-absolute-error-in-the-integral-equation). The same conclusion for the full interval gives an upper bound $`H(n)+o(M_*(n))`$. On the short interval $(0,\epsilon]$ it gives $`H(\epsilon n)+o(M_*(n))`$.

### Lower estimate for general denominators

Fix $\beta$ and take an optimal set of labels for $`H_{E_\beta}(n)`$, or its entropy version. By the [degree bound on ordinary sublevels](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side), all labels are at most $n/10$ for small $s$. For entropy use the [support comparison](the-convex-entropy-rank-of-connected-lists.md#concavity-and-the-exact-derivative) at $96s$. We show that at $`\gg_{\beta,\epsilon}2^n/n`$ primes one can use all but $`\epsilon M_*(n)`$ labels. Here the labels can have arbitrarily high prime powers.

For any integer $a\le n$, the number of selected labels divisible by $a$ is at most

~~~math
                    H(n/a)\ll M_*(n)/\sqrt a .                       \tag{5}
~~~

Dividing those labels by $a$ preserves dissociation. The inequality follows from the order bound in (3) and $`d\ln M_*(T)/d\ln T\ge 1/2`$ almost everywhere for sufficiently large $T$ by [the derivative bound for the recursion](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#a-comparison-for-the-recursion). When $n/a$ is bounded use $`M_*(n)\gg\sqrt n`$ directly.

Choose a large fixed $Y$ above all primes ramified in the normal closure of $\mathbb Q(\beta)$. For the finitely many primes $\ell\le Y$, discard labels divisible by $\ell^j$ for a sufficiently large fixed $j$. By (5) the total loss can be made less than $`\epsilon M_*(n)/4`$. Put $`Q=\prod_{\ell\le Y,\ \ell\ {\rm prime}}\ell^j`$ and use primes splitting completely in the field obtained from that normal closure by adjoining all $Q$-th roots of all conjugates of $\beta$. Call the field $K$. It is unramified above $Y$ by the discriminant of each binomial.

As in [the splitting field argument](a-slow-product-in-every-large-list-of-roots-at-one-base.md#accounting-for-prime-divisors-of-the-group-order), there are $`\gg_K 2^n/n`$ such primes, and for each fixed $\ell>Y$ the proportion satisfying $\ell\mid p-1$ tends to $1/(\ell-1)$. Indeed the field $K$ has trivial intersection with the field of $\ell$-th roots of unity by total ramification in the latter. Apply the fixed-field prime ideal theorem to the two splitting conditions. Choose a second fixed cutoff $`Y_1>Y`$ after choosing $K$. For $`\ell>Y_1`$ through $n$ the fraction is $`O_K(1/\ell)`$ by [Brun–Titchmarsh](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1024.pdf#page=6). By (5) the average number of labels sharing a prime divisor above $Y$ with $p-1$ is at most

~~~math
     M_*(n)\left(C\sum_{\ell>Y}\ell^{-3/2}
                           +C_K\sum_{\ell>Y_1}\ell^{-3/2}\right)
~~~

for large $n$, with $C$ absolute. Taking the cutoffs sufficiently large in that order makes this less than $`\epsilon M_*(n)/4`$. At least half the primes therefore retain all but $`\epsilon M_*(n)`$ labels after both deletions.

Each retained label $h$ admits a solution to $`x_h^h=\bar\beta`$ there, since its small-prime part divides $Q$ and the other part is coprime to $p-1$. Reduction preserves the required budget, since neither log support nor entropy increases under a function. Excluding prime divisors of norms of $\beta^j-1$ for $`1\le j<n`$ ensures the order condition at polynomial cost. For the distinct products, let $V$ be the least common multiple of all labels before deletion. Then $\ln V\le (1/10+o(1))n$ by the prime number theorem. A coincidence would imply $\bar\beta^a=1$ with a nonzero integer $`a=\sum_h c_h V/h`$ from a signed vector, nonzero by dissociation. There are $\exp(o(n))$ choices by (3), and $`|a|\le nV`$. The log absolute norms of the nonzero differences are $`O_\beta(nV+1)`$. The union costs at most $\exp((1/10+o(1))n)=o(2^n/n)$ primes. This proves the asserted lower estimate.

### Why only finitely many sets enter (4)

If every sublevel set is empty, the small-label upper bound through $\epsilon n$ suffices by letting $\epsilon\downarrow0$. Otherwise one fixed set contains $(0,c]$ with $c>0$. Its unrestricted integer count $H(cn)$ is $`\gg cM_*(n)`$. Choose a sufficiently small **fixed** $`\epsilon_0`$ so that lists supported on labels below $`\epsilon_0 n`$ have upper bound less than half this for large $n$ outside the exceptional primes. All other lists have a base reducing from one fixed finite collection $`\mathcal L_s`$ by the short row argument.

For these bases the labels smaller than $`\epsilon_0 n`$ still need to be counted. For any smaller fixed $\epsilon$ we have exact transfer on $[\epsilon,1]$ for the **same** unit in $`\mathcal L_s`$, by avoiding finitely many further resultants. Count all such labels by $`H_{E_\beta}(n)+o(M_*(n))`$, and count the rest by $`O(\epsilon M_*(n))+o(M_*(n))`$. Let $\epsilon\downarrow0$ and apply the lower estimate to the finitely many candidates. This proves the first formula of (4). For entropy, if necessary decrease $`\epsilon_0`$ to include a unit attaining $`\lambda_{\rm ent}(s)`$. The nested interval observation now proves the second formula.

## What survives averaging

Set $T(y)=\exp(\exp(\exp y))$, $`y_0=x>0`$, $`y_{k+1}=e^{y_k}`$ and $`N_k=T(y_k)`$. By (4) and [the differentiable limits (1)](a-differentiable-limit-for-unrestricted-dissociated-reciprocals.md#no-forbidden-ratios), we have

~~~math
 \begin{aligned}
   \lim_{k\to\infty}\frac{I_{\lfloor N_k\rfloor}(s)}{M_*(N_k)}
       &= \frac{\max_{\beta\in\mathcal L_s} A_{E_\beta}(x)}{U(x)},
   \\ \lim_{k\to\infty}\frac{I^{\rm ent}_{\lfloor N_k\rfloor}(s)}{M_*(N_k)}
       &= \lambda_{\rm ent}(s)\frac{A(x)}{U(x)} .
 \end{aligned}                                                       \tag{6}
~~~

Here $A$ is the limiting function for $H$. We also have, for either count,

~~~math
       \boxed{\displaystyle
      \frac{B_s(e^{-1/N})}{N M_*(N)}
                 -\frac{I_{\lfloor N\rfloor}(s)}{M_*(N)}
                                  \longrightarrow0.}                \tag{7}
~~~

Indeed (3)–(4) give $`I_n(s)=(n/N)I_{\lfloor N\rfloor}(s)+o(M_*(N))`$ uniformly on each compact subinterval of $`0<n/N<\infty`$. Here the maximum in (4) is over a fixed finite list. The normalized sum on such an interval therefore uses the Riemann sum for $u e^{-u}$, of integral one over the positive axis. Both tails are uniformly negligible as the compact interval expands, since $`I_n(s)\ll M_*(n)`$ at large $n$ and $`M_*(n)/M_*(N)\le\max((n/N)^{1/2},(n/N)^2)`$ for large $n,N$ by the derivative estimate used in (5). Any fixed initial terms are negligible as well.

For entropy (6)–(7) establish the claim immediately. Indeed $A/U$ is nonconstant by the derivative jump at one and $A>0$. For ordinary support a finite maximum of differentiable functions may have its own corners, so we need a separate argument.

Put $`\kappa(s)=\max_\beta |E_\beta|`$ with length as the measure. At positive levels the [largest admissible parameter bound](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#a-bound-for-two-consecutive-decreases) and [estimate for smaller parameters (4)](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#moving-a-single-admissible-row) give constants $`a_\pm(s)\to1`$ as $s\downarrow0$ such that

~~~math
          (0,a_-(s)\kappa(s)]\subseteq E_{\beta_*},\qquad
          E_\beta\subseteq(0,a_+(s)\kappa(s)]
                            \quad\text{for all }\beta.
~~~

Here $`\beta_*`$ is a maximizing unit, which we can include in $`\mathcal L_s`$. By (3) or the scaling property of the limiting functions,

~~~math
       a_-(s)\frac{A(x)}{U(x)}
           \le \frac{\max_{\beta\in\mathcal L_s} A_{E_\beta}(x)}
                     {\kappa(s)U(x)}
           \le a_+(s)\frac{A(x)}{U(x)} .                             \tag{8}
~~~

Take any two fixed positive arguments at which $A/U$ has distinct values. For every sufficiently small positive-rank $s$, the intervals in (8) at these arguments are disjoint. This proves nonconvergence whenever a nontorsion unit below that level exists. If none exists, $\kappa(s)=0$ and both limits vanish by (4) and (7). Finally the [ordinary and entropy rank comparison (1)](the-convex-entropy-rank-of-connected-lists.md#changing-the-individual-test) gives equivalence of the existence of a zero level for the two ranks.

The conclusion uses only the common-base row test (1). We have not established convergence of (2) at any positive level, or a positive uniform exponent for the original single multiplier.
