# How many nearby primes recover the native binary support rate?

Let $S_n(y)$ be the set of values of all binary words on the first $n$ powers of $y$. Put $b_n=\min_\alpha |S_n(\alpha)|$ over nontorsion algebraic units and $`h_*=\inf_\alpha\lim_{n\to\infty}n^{-1}\ln|S_n(\alpha)|`$. The native finite minima satisfy $`n^{-1}\ln b_n\to h_*`$. Positivity of $`h_*`$ is equivalent to Lehmer's conjecture. [Native finite minima and their limiting rate](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

Take any integer modulus $M\ge2$ and unit $x\bmod M$. Assume $\varphi(\mathop{\mathrm{ord}}_p x)\ge n$ for *every* prime $p\mid M$. There is an absolute constant $C$ such that

```math
 \frac{\ln |S_n(x\bmod M)|}{n}
 \ge \frac{\ln b_n}{n}-C(1+w)e^{-2w},
 \qquad w=\frac{\ln M}{2n+1}.                                      \tag{1}
```

In particular, at the original bit width $n$ it suffices to read the same word at any $s\to\infty$ distinct $n$-bit primes with eligible marks to obtain the native lower rate $`h_*-o(1)`$. The number of primes can grow arbitrarily slowly. One lift modulo $p^s$ of an eligible residue at an $n$-bit prime satisfies the same lower bound. The argument extends the single-prime finite comparison by locating a common *prime divisor* at the low space of the composite evaluation lattice. An earlier resultant comparison gives an exact native refinement after the total log weight of the marks exceeds $\frac32 n\ln n$. [Single-prime finite comparison](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#comparing-the-finite-minima-directly) · [Exact refinement by a resultant](the-optimal-three-word-exponent-in-prime-cycles-of-nearly-linear-size.md#a-common-signed-relation-selects-one-native-unit)

## The prime divisor detected by the low space

Let $L_t$ be the kernel in $\mathbb Z^t$ of polynomial evaluation modulo $M$. It has index $M$ since constants reach every residue. Give it the Euclidean stable filtration, let $V_t$ be its low space through slope $w$, and let $k_t$ be its codimension. Every nonzero rank-$`i`$ sublattice of the projected lattice $\Gamma_t$ off $V_t$ has determinant greater than $e^{wi}$. For $n\le t\le2n$ there is at least one high slope, since otherwise $\ln M\le tw$. Padding and multiplication by the indeterminate send $V_t$ into $V_{t+1}$. Once $V_t\ne0$, the dimension of $V_t+TV_t$ is at least $\dim V_t+1$ and $k_t$ cannot increase. [Padding and equality of consecutive codimensions](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

If $V_n=0$, take $t=n$. Otherwise $1\le k_n<n$ and some $n\le t<2n$ has $k_t=k_{t+1}>0$. At such a pair $V_t=P\mathbb Q[T]_{<\dim V_t}$ in polynomial coordinates, with $P\in\mathbb Z[T]$ primitive and $\deg P\le k_t<n$. Write $U=V_t\cap\mathbb Z^t$, and $a=[U:U\cap L_t]$. By the determinant factorization,

```math
        M=a\det(U)\det(\Gamma_t)>a.
```

Indeed $\det U\ge1$ by integrality of exterior coordinates, and $\det\Gamma_t>1$. The evaluation image of $U$ in $\mathbb Z/M$ is a subgroup of order $a$, hence consists of the multiples of $M/a$. For any prime $p\mid M/a$, all integral elements of $V_t$, including $P$, evaluate to zero modulo $p$. This also applies when $p$ divides $a$.

For the relevant $t$, pad the $n$-bit words with zeros and project off $V_t$. Within any one modular fiber the projected points lie in a translate of $\Gamma_t$ and in a ball of radius $\sqrt n/2$, centered at the projection of the padded vector of half digits. A Gaussian weighted at scale $s_0$ bounds their number by

```math
      \exp\left(\frac{\pi n}{4s_0^2}\right)
        \left(1-\exp[-e^{2w}/(2e s_0^2)]\right)^{-k_t}.
```

This uses the translate bound by Poisson summation and the Gaussian mass estimate on the weakly stable lattice $e^{-w}\Gamma_t$. At $s_0^2=e^{2w}/(4e(w+1))$, using $k_t\le n$, the logarithm of the displayed bound is at most $Cn(1+w)e^{-2w}$. [Gaussian fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum) · [Letwin, Reis and Rothvoss, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

If all padded words have different projections, including the case $V_n=0$, counting them gives (1) since $b_n\le2^n$. Otherwise a nonzero signed difference is divisible by $P$. After its initial monomial is removed, its extreme coefficients have absolute value one. Since $x$ is a unit, some nonmonomial irreducible factor $Q$ of $P$ vanishes at $x\bmod p$ for the prime just found. Its extreme coefficients have absolute value one. A cyclotomic $Q=\Phi_m$ would have $\mathop{\mathrm{ord}}_p x\mid m$ and $\varphi(\mathop{\mathrm{ord}}_p x)\le\deg Q<n$. Thus a complex root of $Q$ is an eligible native unit. Equal projections imply equal native values since $Q\mid P$, so each modular fiber supplies at most $\exp[Cn(1+w)e^{-2w}]$ native values. Counting these across all fibers proves (1). The proof needs a marked factor at just the prime divisor selected by the index.

The same argument gives an exact finite conclusion under the stronger budget $\ln M\ge(n+1/2)\ln n$. In that case $e^w\ge\sqrt n$, and the shortest nonzero vector of $\Gamma_t$ has length strictly greater than $e^w$. Any two binary words differ in norm at most $\sqrt n$. Thus any modular equality forces zero projection. If a collision occurs, all joint collision polynomials are divisible by the same marked nontorsion unit polynomial $Q$. In particular $|S_n(x\bmod M)|\ge b_n$ exactly; in the collision-free case this also holds. This lowers the earlier $\frac32n\ln n$ sufficient log weight in this regime of high orders and one mark per prime. At distinct $n$-bit primes any $s\ge(1+o(1))\log_2 n$ with $s(n-1)\ln2\ge(n+1/2)\ln n$ suffices for this exact comparison.

## A short interval in one prescribed progression

Fix $0<\tau<1/2$ and $B>0$. At width $n$ put $X=2^{n-1}$ and choose any $q=q_n\le n^B$. Use the class $1\bmod q$, or choose any reduced class $a_n\bmod q$ if the least prime divisor of $q$ tends to infinity. The class and modulus may change with the bit width. For any positive integer schedule $s_n\to\infty$ and any $u_n\to\infty$ satisfying $u_n s_n n\varphi(q_n)=o(X)$, minimize the joint width-$`n`$ support size over the following choices.

- Choose $s_n$ distinct primes from $(X,2X)$ in the prescribed class, all in one interval of length $u_n s_n n\varphi(q_n)$.
- At each chosen prime $p$, take any mark of order greater than $p^\tau$.

Write $B_n$ for that minimum, with $2^n$ as the value on an empty menu. Then

```math
                            \lim_{n\to\infty}\frac{\ln B_n}{n}=h_* .  \tag{2}
```

For the lower bound, the Chinese remainder theorem identifies all the marked readings with a single evaluation modulo the product of the primes. For large $n$, each order exceeds $2n^2$, so the elementary estimate $\varphi(m)\ge\sqrt{m/2}$ verifies the hypothesis of (1). Here $w\ge s_n(n-1)\ln2/(2n+1)\to\infty$. The lower bound is uniform over all the permitted choices.

For the upper bound fix first any nontorsion unit $\alpha$ with degree $d$ and log Mahler measure $H$. Let $K$ be its splitting field of degree $D$. If $a_n=1$, its cyclotomic automorphism fixes $K\cap\mathbb Q(\zeta_q)$ for every $q$. If the least prime divisor of $q$ tends to infinity, eventually $(q,\mathop{\mathrm{disc}} K)=1$. The intersection is then unramified at all finite primes over $\mathbb Q$, hence trivial by Minkowski's discriminant bound, and every reduced class is compatible. The fixed-field Siegel–Walfisz estimate, with a fixed error power larger than $B+2$, counts in the dyad

```math
 (1+o_K(1))\frac{X}{D[K(\zeta_q):K]\ln X}
 \ \ge\ (1-o_K(1))\frac{X}{D\varphi(q)\ln X}
```

primes in the given class splitting completely in $K$. In the weighted prime-ideal form of the theorem, higher residue degrees contribute $O_K(\sqrt X\ln X)$ in total. Each degree-one unramified rational prime contributes $D\ln p$, and throughout the dyad $\ln p/\ln X\to1$ uniformly. [Smith, equation (4)](https://arxiv.org/pdf/1210.3863#page=2)

Primes where any reduction has order at most $(2X)^\tau$ divide the nonzero norms of $\alpha^j-1$ for $1\le j\le(2X)^\tau$. Their total log product is $O_\alpha(X^{2\tau})$ since the log absolute norm at $j$ is at most $jH+d\ln2$. The remaining count is still $\gg_\alpha X/(\varphi(q)n)$. Partition the dyad into intervals of the allowed length. Their average number of remaining primes exceeds $s_n$ eventually since $u_n\to\infty$. Take any $s_n$ of them in such an interval, and any reducing root at each. They jointly reproduce the entire labeled native binary partition for large $n$. Indeed a nonzero native signed difference has absolute norm at most $n^d e^{(n-1)H}$, while the product of these distinct primes exceeds that bound once $s_n\to\infty$. Agreement at every chosen prime would imply divisibility by their product. All native equalities descend automatically. This proves the upper bound in (2) by taking the infimum over the fixed units after the width limit.

There is also a scalar test using just one such progression. Lehmer is equivalent to the existence of $c>0$ and infinitely many bit widths at which all but a proportion tending to zero of primes in *one* allowed progression have $|S_n(x)|\ge e^{cn}$ for every mark of order greater than $p^\tau$. Under Lehmer the all-prime scalar bound supplies $c$. If Lehmer fails, fix a unit of native support rate below $c$. Its eligible split primes occupy a proportion at least $1/D-o(1)$ in every allowed progression at every sufficiently large width, by the estimates above and ordinary Siegel–Walfisz over $\mathbb Q$. Every such prime has a mark with $|S_n(x)|<e^{cn}$. The progression can consequently be chosen after seeing all the binary counts at that width. [All-prime scalar criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

For prime moduli of larger size let $R=R(X)\to\infty$ with $R=X^{o(1)}$. For a fixed source and every fixed $A>0$, all but $O_{K,A}(R/(\ln X)^A)$ prime moduli $R\le q\le2R$ have at least $\gg_K X/(q\ln X)$ eligible split primes in **each** reduced class. Indeed the Murty–Murty theorem gives a positive level of distribution for split primes over moduli coprime to the field discriminant. For large $X$ the range through $2R$ lies below that level and these prime moduli all avoid the discriminant. The sum of maximum dyadic class errors is $O_{K,A}(X/(\ln X)^{A+1})$. Each modulus where any class has less than half its split-prime main term costs $\gg_K X/(R\ln X)$ in this sum. The global order deletions above cost $o(X/(R\ln X))$. The same mean estimate over the rational field bounds the total prime count by $O(X/(q\ln X))$ in every class for all but the same order of exceptional moduli. Thus the fraction of slow primes is bounded below for every adaptive class on almost all prime moduli in this range when a fixed slow source exists. [Maynard, proof of Theorem 3.5, citing Murty and Murty](https://arxiv.org/pdf/1405.2593#page=12)

## Fixed numbers of primes at bounded distances

Fix the unit $\alpha$ and any integer $m\ge2$. There is a finite set of nonnegative integer offsets and an integer $k=k_{K,m}$ such that at least $\gg_{K,m}X/(\ln X)^k$ bases in each large bit dyad have $m$ distinct primes at these offsets, split completely in $K$, with all reduced roots of order greater than $p^\tau$. Use Maynard's Theorem 3.5 for the identity conjugacy class in $K$ and any admissible $k$ translates, with $k$ sufficiently large in terms of $K,m$. For example, take distinct nonnegative multiples of $k!$. The tuple is admissible since primes through $k$ see only one offset class and larger primes see at most $k$ classes. The fixed number of bases at the upper dyad boundary can be omitted. Each of the $O_\alpha(X^{2\tau}/\ln X)$ excluded primes spoils at most $k$ bases. A fixed subtuple of $m$ offsets succeeds for infinitely many widths by pigeonholing. [Maynard, Theorem 3.5](https://arxiv.org/pdf/1405.2593#page=4)

If $H<\ln2$ then $n^d e^{(n-1)H}<X$ eventually. Each prime in such a tuple already reproduces exactly the same native partition on the original $n$ ordinary positions. Thus failure of Lehmer supplies, at each fixed target rate $c>0$ and each fixed $m$, bounded-diameter prime tuples with identical labeled partitions of size below $e^{cn}$ at all their chosen marks. The diameter and the power $k$ can depend on the unit and $m$. The theorem counts primes at the selected offsets and allows other primes between them.
