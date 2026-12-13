# How the intersection of two power fields counts their common Fourier frequencies

Fix a nontorsion algebraic unit $\alpha$, let $K=\mathbb Q(\alpha)$ have degree $d$, write $H=\log M(\alpha)$, and let $u$ be the number of embeddings with $|\sigma\alpha|=1$, counting complex embeddings separately. At a prime $p$ with a reduction $\alpha\mapsto x\in\mathbb F_p$, take $n=\lceil\log_2 p\rceil$. For a finite nonempty menu of fixed positive integer strides $\mathcal S$, let $N_{\mathcal S}$ count the nonzero frequencies $h$ satisfying

```math
       \prod_{j=0}^{n-1}|\cos(\pi h x^{sj}/p)|\ge t
                    \qquad\text{for every }s\in\mathcal S,
```

where $0<t<1$ is fixed. Every word has the full $n$ sites, and all words use the same $h$, root and prime.

For $a<b$ put $K_s=\mathbb Q(\alpha^s)$ and $f=[K_a\cap K_b:\mathbb Q]$. If $u>0$ and the joint exponent $\Gamma$ below is less than $\log2$, then

```math
  \frac{N_{\{a,b\}}/p}{(N_{\{a\}}/p)(N_{\{b\}}/p)}
              \asymp_{\alpha,a,b,t} e^{naHf/d} n^{uf/(2d)},           \tag{1}
```

outside at most $X^{\Gamma/\log2+o(1)}$ primes in each dyad $[X,2X)$. This holds for every reducing root at each remaining prime. If $bH<\log2$, it holds at every sufficiently large reducing prime. The single-stride exponents are $\Gamma_s=sH[K_s:\mathbb Q]/d$ and the joint exponent is $\Gamma=\Gamma_a+\Gamma_b-aHf/d$. Thus the intersection field gives the excess over the product of the individual near-peak probabilities. [Single-word amplitude counts](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

## A formula for any finite menu

Order the strides $s_1<\cdots<s_m=S$, put $s_0=0$, and define the rational vector spaces and their dimensions by

```math
             V_i=\sum_{j=i}^m K_{s_j}\subset K,
       \qquad r_i=\dim_{\mathbb Q}V_i,\qquad r=r_1 .
```

Set

```math
   \Gamma=\frac H d\sum_{i=1}^m(s_i-s_{i-1})r_i,
       \qquad \nu=ur/d,\qquad W_n=e^{n\Gamma}n^{\nu/2}.              \tag{2}
```

For all $p$ sufficiently large the joint count including zero is $\gg p/W_n$, with constants depending only on $\alpha,\mathcal S,t$. If $\Gamma<\log 2$ this yields the same lower bound for nonzero frequencies at **every** reducing prime. In this range one has the following matching estimates outside $X^{\Gamma/\log2+o(1)}$ primes per dyad, uniformly over the reducing roots.

- If $u>0$, then $N_{\mathcal S}\asymp p/W_n$.
- If $u=0$, then $\log(N_{\mathcal S}/p)=-n\Gamma+O(\log n)$. If $t$ is sufficiently close to one in terms of the fixed unit and menu, then $N_{\mathcal S}\asymp p/W_n$ also in this case.

When $SH<\log2$, both estimates apply at every sufficiently large reducing prime. Formula (1) follows by using (2) for the pair and its singletons, since $\dim(K_a+K_b)=[K_a:\mathbb Q]+[K_b:\mathbb Q]-f$. Each singleton exponent is at most the joint one, by inclusion of its weighted forms below, so their exceptional sets fit the same dyadic budget.

## The volume of the simultaneous trace conditions

Let $V=V_1$ and $O=\sum_{s\in\mathcal S}\mathbb Z[\alpha^s]$, a full lattice in $V$. On the real dual $`V_{\mathbb R}^*`$ use the quadratic form

```math
       Q_n(c)=\sum_{s\in\mathcal S}\sum_{j=0}^{n-1}|c(\alpha^{sj})|^2.
```

For all large $n$ the columns span $V$. The ellipsoid $Q_n\le1$ has volume $\asymp W_n^{-1}$ in any fixed coordinates.

To see this, complexify the embedding map $K\otimes\mathbb C\simeq\mathbb C^d$. An element of $K_s\otimes\mathbb C$ is a vector constant on the fibers of embeddings $\sigma$ of $K$ restricting to the same embedding $\tau$ of $K_s$. Thus its subspace has a basis of fiber indicator vectors $b_{s,\tau}$. The real calculation uses conjugation-compatible coordinates. Equivalently one may compute the determinant on the complexification with the usual Hermitian inner product, since a real positive form and its complexification have the same eigenvalues. Use the fixed Hermitian inner product to identify the dual of $V$ with the span of the indicators, conjugating coordinates in pairings when needed.

For a given stride its contribution to $Q_n$ is uniformly equivalent to the sum of the squares of the pairings with $b_{s,\tau}$ weighted by $w_{s,\tau}^2=\sum_{j<n}|\tau(\alpha^s)|^{2j}$. Indeed the distinct numbers $\tau(\alpha^s)$ give an invertible Vandermonde matrix on each complete block of $[K_s:\mathbb Q]$ successive sites. Summing the block comparisons controls the geometric weights through $n$, including the final incomplete block up to a constant. Deleting a fixed number of sites from each end preserves the equivalence. [Vandermonde block comparison](../../solved-conjectures/research/lehmer-mahler-measure/the-best-spectral-gap-of-several-dilated-power-lists.md)

Group embedding coordinates by $R=|\sigma\alpha|$. An indicator lies in one group, since conjugates with equal $`s`$th powers have equal modulus. Within the group its weight is $\asymp R^{sn}$ for $R>1$, $\sqrt n$ for $R=1$ and $\asymp1$ for $R<1$. The subspace $V_i\otimes\mathbb C$ is spanned by the indicators of strides at least $s_i$. Its orthogonal projection has constant diagonal $r_i/d$, since the Galois group of the normal closure permutes the $d$ coordinates transitively and preserves each of these fiber partitions. This projection is block diagonal in $R$. Its rank in each group therefore equals the number of coordinates in that group times $r_i/d$. In particular the rank on the neutral group for all menus together is $\nu$.

Cauchy–Binet expresses the determinant of the weighted form as a sum, over bases chosen from the indicators, of squared fixed minors times squared products of their weights. For each $R>1$ the greatest product is attained by taking independent indicators in descending order of stride. Each tail of strides then contributes its full rank. The logarithm of this maximum in the group is $n\log R$ times the sum of $(s_i-s_{i-1})$ weighted by the group ranks just computed, up to $O(1)$. Summing the groups uses $\sum_{\sigma}\log^+|\sigma\alpha|=H$. The neutral group contributes $n^{\nu/2}$ to the square root determinant and the contracting groups contribute constant factors. This gives (2) and the volume assertion.

## Counting frequencies at one reducing prime

Reduction on $O$ is a surjective additive map to $\mathbb F_p$ since $1\in O$. Its kernel $I$ has index $p$. The $p$ characters of $O/I$ identify with the subgroup $`I^*/O^*`$ of the real dual torus, where a star denotes the lattice of real linear functionals integral on the indicated lattice. The embedding of a frequency sends $y\in O$ to $h\bar y/p$ modulo one.

For small fixed $b>0$, the ellipsoid $Q_n(c)\le b^2$ injects into this torus. A fixed finite list of the generating powers spans $O$ integrally by the monic recurrences, so an integral functional with all those readings of magnitude below one is zero. A uniform translate of the ellipsoid contains on average $\gg p/W_n$ subgroup points. Differences from one point in a translate attaining the average give that many distinct characters with a representative of $Q_n$-norm at most $2b$. For $b$ sufficiently small their individual readings have magnitude below $1/4$, and $\log|\cos(\pi z)|\ge-Cz^2$ there. All tested amplitudes exceed $t$. This proves the unconditional lower count including zero.

For the upper count, let $\theta_{s,j}$ be the centered readings at a counted frequency. For each $s$, $\sum_{j<n}\theta_{s,j}^2\le A_t$ by $|\cos(\pi z)|\le e^{-2z^2}$ for $|z|\le1/2$. If $P_s$ is the monic minimal polynomial of $\alpha^s$, the sequence $P_s(\text{shift})\theta_s$ on all complete windows is integral. Its squared norm is $O_{P_s}(A_t)$ by convolution. Hence it has boundedly many nonzero entries of bounded size and $n^{O(1)}$ possible strings. For $t$ sufficiently close to one this norm is less than one and the entire error vanishes. If $u>0$, every $P_s$ has a unit-circle zero. The central-window lemma gives a fixed $L$, uniform over the finite menu, such that the errors vanish on the middle interval after deleting $L$ sites at each end. Its proof passes an interior error to a bilateral square-summable limit with finitely supported integral recurrence error. Square integrability of the Fourier quotient forces the error polynomial to be divisible by $P_s$ at its unit-circle zero. The resulting sequence is integral and centered, so must vanish. [Central-window lemma and bounded error strings](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#the-upper-count)

Use the middle intervals when $u>0$. Otherwise sort the frequencies by all their error strings before taking differences, using the full intervals. On the first $[K_s:\mathbb Q]$ sites of each retained interval take the basis powers $\alpha^{sj}$ of $K_s$. The union generates $O$ integrally, even after its fixed initial shift, since $\alpha^s$ is a unit of $\mathbb Z[\alpha^s]$. For a fixed integral basis of the rational dependencies on this finite list, the corresponding linear combinations of the centered readings are bounded integers, by reduction modulo one. Sort by those finitely many values as well. Differences from a reference frequency in each class give consistent evaluations of a rational linear functional $c$ on $V$. These evaluations represent the difference character modulo one on the generators, so $`c\in I^*`$. The recurrences propagate the evaluations through the entire retained intervals, and the sum of their squares stays bounded by the energy estimates. The block comparison gives $Q_n(c)\ll1$ even after the fixed deletions. Distinct difference frequencies give distinct $c$. Thus the count is bounded by the number of lattice points of $`I^*`$ in a fixed dilate of the ellipsoid, times a constant for $u>0$ or for sufficiently high $t$, and times $n^{O(1)}$ otherwise.

## A dyadic sieve for the polar ellipsoid

Write $`\|y\|_{*,n}`$ for the dual norm on $V_{\mathbb R}$ of $Q_n^{1/2}$. Its unit ball has volume $\asymp W_n$. The number of $y\in O$ with $`\|y\|_{*,n}\le n`$ is $O(n^r W_n)$. Indeed $Q_n$ dominates a fixed positive form once the generating powers occur, so a fixed fundamental parallelepiped of $O$ has bounded dual norm. Its translates around the counted points fit in a dilation of radius $n+O(1)$.

Each such $y$ can be written as $\sum_{s,j} a_{s,j}\alpha^{sj}$ with real coefficients satisfying $\sum a_{s,j}^2\le n^2$, by the polar of the image of a Euclidean ball, or the least-norm solution of this linear system. Thus each conjugate obeys

```math
  |\sigma y|\le n\left(\sum_{s\in\mathcal S}\sum_{j\lt n}
                  |\sigma\alpha|^{2sj}\right)^{1/2}
      \ll n^{3/2}\max(1,|\sigma\alpha|)^{Sn}.
```

For nonzero $y\in O$ the absolute field norm is a nonzero integer at most $n^{O(1)} e^{SnH}$. Reduction to zero at any root forces $p$ to divide this norm, since $y\in\mathbb Z[\alpha]$. If $SH<\log2$ the bound is smaller than $p$ eventually. Otherwise, in a dyad every nonzero candidate norm has $O(1)$ prime divisors in that dyad. There are at most two applicable values of $n$. The count of candidates gives an exceptional set of size $X^{\Gamma/\log2+o(1)}$ outside which $I$ has no nonzero vector of dual norm at most $n$.

In coordinates making $Q_n$ Euclidean, the lattice $`I^*`$ has covolume $\asymp W_n/p$, and its Euclidean dual is the corresponding transform of $I$. Apply Poisson summation to $`e^{-\pi\|c\|^2}`$. The contribution from the nonzero dual vectors to the sum of their Gaussian weights is $o(1)$, since they are separated by more than $n$ in fixed dimension $r$. Disjoint balls of radius $n/2$ bound the number up to radius $R\ge n$ by $O_r((1+R/n)^r)$. The full Gaussian sum on $`I^*`$ is consequently $O(p/W_n)$ and bounds the number of points in each fixed-radius ball up to a constant. This proves the matching upper bounds.

## Two arbitrarily distant strides of the same unit

Let $\tau$ be Lehmer's Salem number. Its degree is ten, it has eight unit-circle conjugates and $H=\log\tau<\tfrac12\log2$. For every sufficiently large prime integer $s$, choose the positive root $\alpha=\tau^{1/s}$. Then $[\mathbb Q(\alpha):\mathbb Q(\tau)]=s$. In fact if the degree were $k<s$, taking the relative norm gives $w^s=\tau^k$ for some $w\in\mathbb Q(\tau)$. As $\gcd(k,s)=1$, Bézout's identity would make $\tau$ an $`s`$th power in its own field. Its successive putative roots there would have bounded degree and positive Weil height tending to zero, which Northcott excludes. Thus $\alpha$ has log Mahler measure $H$, degree $10s$ and $8s$ neutral conjugates. [Lehmer's Salem number and its conjugates](../../solved-conjectures/research/lehmer-mahler-measure/the-best-spectral-gap-of-several-dilated-power-lists.md)

At the same prime, at each reduction $x$ of this fixed $\alpha$, both full words at $x$ and $x^s$ have individual rate $H$. Their joint rate is $(2-1/s)H$. In particular every sufficiently large reducing prime satisfies

```math
            N_{\{1,s\}}\gg_{s,t} p\,\tau^{-(2-1/s)n} n^{-4s}.
```

Outside the stated exceptional set this is the sharp order of the count. Completely split primes have positive relative density for fixed $s$, so the sharp count holds on a positive-density set even for $sH>\log2$. The prime tends to infinity after fixing $s$. [Split-prime construction](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

More generally, if Lehmer's conjecture fails, each fixed finite menu and each $\delta>0$ admits a fixed nontorsion unit with $SH<\delta\log2$ and $SH<\log2$. Since $\Gamma\le SH$, its reductions at all sufficiently large reducing primes have at least $p^{1-\delta}$ common near-peak frequencies, after choosing the measure with strict slack. Thus testing a fixed menu of full-length powers cannot produce a uniform power saving on such sources without a lower bound for the Mahler measure. The formula quantifies the additional cost of each power at a fixed source. It leaves open a uniform conclusion for menus chosen with the growing prime or with the source degree.

For several strides this example gives an explicit arithmetic formula. Take $D$ to be a squarefree product of sufficiently large primes and $\alpha=\tau^{1/D}$. Write $F=\mathbb Q(\tau)$. The degree over $F$ is $D$. Otherwise the norm identity $w^D=\tau^k$ for $0<k<D$ would give a prime $q\mid D$ with $q\nmid k$, making $\tau$ a $`q`$th power in $F$. For each $s\mid D$, the field $K_s$ has as an $F$-basis precisely the powers $\alpha^j$ with $0\le j<D$ and $s\mid j$, by the power basis and $\alpha^D=\tau$. For any nonempty menu of divisors, (2) now reads

```math
        \frac{\Gamma}{H}=\frac1D\sum_{j=0}^{D-1}
              \max\big(\{s\in\mathcal S:s\mid j\}\cup\{0\}\big).
```

In particular, for two divisors $a<b$ the joint rate is $(2-\gcd(a,b)/b)H$, although each full word has individual rate $H$. For the menu of every divisor the maximum is $\gcd(j,D)$, with its usual value $D$ at zero, so the joint rate is $H\prod_{q\mid D}(2-1/q)$. The positive nonzero-frequency conclusions apply whenever the resulting $\Gamma$ is below $\log2$.
