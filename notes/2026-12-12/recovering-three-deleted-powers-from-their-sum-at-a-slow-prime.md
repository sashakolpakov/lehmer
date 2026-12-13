# Recovering three deleted powers from their sum at a slow prime

Fix positive $C,\kappa$, put $n=\lceil C\log p\rceil$, and suppose $x\in\mathbb F_p^\times$ has order at least $\kappa n$. Write $E$ for minus the natural logarithm of the greatest atom of the fair binary sum on $1,x,\ldots,x^{n-1}$. All index sums in this note are ordinary integers. For a three-element subset $I\subset[0,n)$ write $s(I)=\sum_{i\in I} x^i$, and put $`r_y=\#\{I:s(I)=y\}`$.

There are constants $c>0$ and $K<\infty$, depending only on $C,\kappa$, such that for all sufficiently large primes with $E\le cn$,

```math
 \sum_{y\in\mathbb F_p}r_y(r_y-1)\le K n\left(1+\frac{E}{\log(2+n/E)}\right)^2.
```

Along every sequence with $E/n\to0$ the sharper formula is

```math
 \sum_y r_y(r_y-1)=o(n^3),\qquad
 \Pr_I\{r_{s(I)}=1\}=1-o(1).                                         \tag{1}
```

Here $I$ is a uniform three-element subset. In particular, a lower bound of $\epsilon n^3$ for the number of ordered pairs of distinct colliding triples forces $E\ge c_{C,\kappa,\epsilon}n$ at every sufficiently large prime. The same holds if an $\epsilon$ fraction of the triples have an alternative representation of size three. These conclusions also apply when the hypotheses on $E$ are replaced by the corresponding upper bounds on the logarithm of the ordinary support size, which dominates $E$.

More quantitatively, let $0<\eta\le1$ satisfy $\sum_y r_y(r_y-1)\ge\eta n^3$. Whenever $\eta\ge K'/n^2$ for a sufficiently large $K'=K'(C,\kappa)$, one obtains $E\gg_{C,\kappa}n\sqrt\eta\log(2+1/\eta)$. Indeed $E/n>c$ suffices. Otherwise the displayed bound gives $(E/n)/\log(2+n/E)\gg\sqrt\eta$ after absorbing $1/n$. The function $z/\log(2+1/z)$ is increasing and is comparable to $t$ at $z=t\log(2+1/t)$ for $0<t\le1$, giving the result.

## How far apart competing index sums must be

For multisets $I,J$ of three indices put $L(I)=\sum_{i\in I}i$. For sufficiently small fixed $c$ as above, distinct multisets with $s(I)=s(J)$ satisfy

```math
          |L(I)-L(J)|\ge \tfrac12\mathop{\mathrm{diam}}(I\cup J).         \tag{2}
```

It follows that adjoining the single integer $L(I)$ distinguishes all the triples, including those with repeated indices. In additive terminology the list $(i,x^i)$ is a $B_3$ set in $\mathbb Z\times\mathbb F_p$.

To prove (2), take their signed difference polynomial $F$. It has coefficient sum zero, and $F'(1)=L(I)-L(J)$, unaffected in absolute value by shifting its lowest occupied exponent to zero or changing the overall sign. A canceled site would give a nonzero relation of cost at most four. The cost-six classification excludes such a return at the given $E$. In particular the span $D$ of the trimmed relation is the diameter of the union. The proof of that classification supplies a common nontorsion unit factor with degree $d$ and logarithmic Mahler measure $H\ll_C E/n$ for all these relations, by decreasing $c$. We use both of its exceptional forms. [Cost-six classification and its transfer at the original prime](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md)

For six distinct sites the possible exception is $`A(T)\pm T^m A^*(T)`$, where $A$ is a signed trinomial of degree $h$, $m>40h$, $`A^*(T)=T^h A(T^{-1})`$, and $D=m+h$. The odd integer $A(1)$ is nonzero, so the coefficient sum requires the minus sign. The absolute derivative at one is $|2A'(1)-D A(1)|\ge D-6h>D/2$. All six sites lie in the two intervals $[0,h]$ and $[m,m+h]$, each containing three. For factors below the absolute measure floor in that classification, $h\le35d$. The sparse-factor estimate used in its proof gives $M\ge1+0.31d/(6!D)$, where $M=e^H$. Consequently

```math
                             h\ll H D                                 \tag{3}
```

uniformly when $H$ is small. [Factor widths and sparse-factor bound](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation)

For the other exception the relation is $1+\varepsilon T^{a+b}+2vT^a(1+\varepsilon T^{b-a})$, where $`v,\varepsilon\in\{-1,1\}`$ and $0<a<b$. Vanishing at one gives $\varepsilon=-1$. Now $D=a+b$ and the derivative is $-D+2v(a-b)$. Its magnitude is at least $D-4a$. At the common small-measure factor the known end-gap inequality gives $a/D\ll H^2$ along $H\to0$. Taking the constant $c$ sufficiently small gives (2) uniformly, by contradiction if necessary. [End-gap inequality (4)](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#transfer-at-the-original-prime-and-width)

## Counting the triples and the deletion chains

At a fixed residue, (2) implies that the representations of width at least $w\ge1$ have index sums in $[0,3n)$ separated by $w/2$. Their number is $O(n/w)$. The count of all nonformal collisions is sharper if we fix the first trinomial before counting the possible shifts.

Consider any fixed choice of six signs on six ordered sites, with repetitions permitted. After collecting terms, a return whose polynomial is nonzero has cost exactly six, since costs at most five are excluded. Thus no slots cancel, and there are only boundedly many ways to assign six labeled slots and their signs to its polynomial. After trimming the lowest occupied exponent and fixing the overall sign, a six-site host is specified by $A$, its relative sign and $m$. Its two positive exponents are at most $35d$, so there are $O((1+d)^2)$ choices of $A$. The denominator $`A^*(x)`$ is nonzero by the same exclusion at cost three. Hence $`x^m=\pm A(x)/A^*(x)`$ determines $m$ modulo the order of $x$. Among $m<n$ there are $O_\kappa(1)$ choices. Restoring the common shift gives $O_\kappa(n(1+d)^2)$ hosts.

In the four-site exception, the initial gap $a$ is at most $10d$ by the same sparse-factor estimate. Once $a,v,\varepsilon$ are fixed, the equation determines
```math
                         x^b=-\frac{1+2v x^a}{\varepsilon(x^a+2v)} .
```
A vanishing denominator would leave numerator $-3$, impossible for $p>3$. There are $O_\kappa(1)$ choices of $b$ and $O(n)$ choices of common shift. Thus the number of ordered nonformal sextuples, summed even over all sign patterns, is $O_\kappa(n(1+d)^2)$. The same bound holds for a subset of the sites without any density hypothesis.

The common marked factor satisfies $d\ll_C E/\log(2+n/E)$. Applying the count to three plus and three minus signs proves the displayed bound and (1). It proves unique recovery uniformly for a random triple in any sampling set of fixed positive lower density. With $e_p(t)=\exp(2\pi i t/p)$, orthogonality also gives
```math
 p^{-1}\sum_{h\bmod p}\left|\sum_{i\lt n}e_p(hx^i)\right|^6
 =6n^3-9n^2+4n+O_\kappa(n(1+d)^2).
```
The formal tuples contribute $36\binom n3+9n(n-1)+n$. In every other sixth mixed moment the nonformal contribution obeys the same bound. Inserting arbitrary complex weights of modulus at most one also preserves this error, by the triangle inequality. [Marked-degree inequality (3)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

When $n=3k$, choose a uniform ordered partition $(I_1,\ldots,I_k)$ of the sites into unlabeled triples within each part. Observe the remaining power sum after every deletion. Successive differences give the $s(I_j)$. For one uniform triple, Jensen's inequality yields

```math
 H(I\mid s(I))=\mathbb E_I\log r_{s(I)}
 \le\log\!\left(1+\binom n3^{-1}\sum_y r_y(r_y-1)\right).
```

Each $I_j$ has that marginal. The chain rule and conditioning therefore bound the entropy of the entire ordered partition given the observations by $O(n)$ at $E\le cn$, and by $o(n)$ when $E/n\to0$. In the latter case all except $o(n)$ groups are individually determined in expectation. The original partition entropy is $\log(n!/(3!)^k)$. The bound allows uncertainty about individual groups even when its total is sublinear.

## What three-position uniformity permits in a composite cycle

For an odd prime $\ell$ write $N=\ell^3$, $x=1+\ell$ modulo $N$, and $n=\lceil\log_2N\rceil$. The order is $\ell^2$. The expansion $x^i=1+i\ell+\binom i2\ell^2$ shows that the entire labeled binary partition at this width is the partition by the three integer moments $\sum B_i$, $\sum iB_i$, $\sum\binom i2B_i$. There are $O(n^6)$ ordinary endpoints. This is the degree-three instance of the earlier moment construction. [Integer moments in composite cycles](../../solved-conjectures/research/lehmer-mahler-measure/how-much-binary-growth-survives-prescribing-integer-moments.md#why-the-prime-assumption-matters-for-detecting-a-geometric-sum-from-its-moments)

Take any three distinct positions of diameter at most $T$. After translating, they are in $[0,T]$, since multiplication by a power of $x$ preserves the uniform frequency law. If $3Y(T+1)^2<\ell$, a relation with coefficients of magnitude at most $Y$ forces all three signed moments to vanish over the integers by successively reading the base-$`\ell`$ digits. The binomial Vandermonde determinant is nonzero. Thus every nonconstant Fourier test with frequencies in $[-Y,Y]^3$ has mean zero on this projection. The interval discrepancy is $O(1/Y)$ by the Erdős–Turán–Koksma inequality. Both $Y$ and $T$ can be positive powers of $N$. [Fourier discrepancy criterion used for the prime-field marginals](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md)

In this cycle, exactly $\lceil n/6\rceil$ cumulative endpoints suffice for deterministic decoding of every binary word when reading prefixes in their natural order, including the full word as the last reading. The successive observations are equivalent to the sums on consecutive disjoint blocks. On any six consecutive sites all subsets have different moment vectors. After cancellation, equal lists of size at most two agree from their first two power sums. Two disjoint triples occupying all six sites cannot split their odd total index sum equally. At length seven the triples $`\{0,4,5\}`$ and $`\{1,2,6\}`$ have equal sums and equal squared sums, and translation preserves this equality. A disjoint length-seven block thus contributes a factor at most $63/64$ to the proportion of distinguishable words, since the two alternatives on those six sites merge and the seventh site is free. For checkpoint spacings $b_1,\ldots,b_r$, optimal uniform-word decoding success is at most $(63/64)^{\sum_j\lfloor b_j/7\rfloor}$. In particular omitting even one reading from the optimal count keeps success bounded away from one.

The minimum over *all* permutations of the sites is of order $n/\log n$. More precisely its lower and upper asymptotic constants after multiplying by $(\log n)/n$ are bounded by $\log2/3$ from below and $\log3/3$ from above. A group of $b$ arbitrary indices has $O((b+1)^3n^3)$ possible moment triples. If $r$ such group sums distinguish all words, concavity gives $n\log2\le r(3\log n+3\log(1+n/r)+O(1))$. This first gives $r\gg n/\log n$ and then the claimed lower constant.

For the upper bound split a random permutation into blocks of $b=\lfloor(3/\log3-\epsilon)\log n\rfloor$ sites for fixed small $\epsilon>0$. There are at most $3^b$ candidate signed differences. To give a collision it must have equal positive and negative counts, each at least three by the uniqueness of one or two sites from their moments. Expose all sites except three of its positive slots. Those three now have prescribed ordinary sum $S$ and squared sum $Q$. Their number of ordered possibilities is $n^{o(1)}$, uniformly in $S,Q$. Indeed for entries $a,b',c$ put $U=3a-S$, $V=b'-c$. Then $U^2+3V^2=6Q-2S^2=O(n^2)$. For a positive right side the number of representations is bounded by a constant times a fixed power of its divisor count, by unique factorization in the Eisenstein integers applied to $U+V\sqrt{-3}$. The zero case forces all three entries equal. The pair $U,V$ and $S$ determine the ordered triple. The three remaining slots are uniform among $(n-b+3)(n-b+2)(n-b+1)$ ordered possibilities. A block therefore fails to be dissociated with probability at most $3^b n^{-3+o(1)}$. Splitting failing blocks into single sites costs $o(n/\log n)$ extra observations in expectation. Taking one successful design and then $\epsilon\downarrow0$ proves the upper constant.

There is also a prime-field list with the same small support, labeled binary partition, and checkpoint results. Take $R=\lfloor p^{1/3}/2\rfloor$ and use the residues $a_i=1+iR+\binom i2R^2$. On $0\le i\le T$, the same triple test works when $3Y(T+1)^2<R/2$, since the three coefficients after expansion have magnitude below $R/2$ and the entire integer has magnitude below $p$. Reading the digits also gives the exact three-moment partition at natural width. This list agrees with $1,1+R,(1+R)^2$ at the first three sites, but $a_3$ differs from $(1+R)^3$ by $R^3\not\equiv0\pmod p$. The prime-field growth criterion above uses multiplication by a single scalar throughout the list as well as the sparsity of its allowable six-term returns.
