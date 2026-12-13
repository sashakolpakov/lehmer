# Ordinary subset sums in every small multiplicative quotient

Let $S_n(x)$ be the sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime field. Put $G=\mathbb F_p^\times$, $b_j=1+x^j$ for $1\le j<n$, and
```math
 V=\left\{\prod_{j\in B}b_j:B\subseteq\{1,\ldots,n-1\}\right\}.
```

The short-prefix minimizing construction admits the following further choice. At every sufficiently large width $n$ choose $2^n<p<2^{n+1}$ and $x$ of order greater than $\sqrt p/\log n$. The prefix width $w=w(n)$ tends to infinity and $x$ attains the exact minimum there. Write $H=\log M(\alpha)$ for the native unit lifting this minimizer. These choices have all of the following properties.

1. The $b_j$ generate $G$. The squarefree product set $V$ has at least $p/n^C$ elements for an absolute $C$.
2. For every divisor $h$ of $p-1$ with $h\le n^w$, every coset of $G^h$ contains a single $b_j$ with $j$ odd and $j\le\sqrt n$. One can also require $w!\mid p-1$, so the quotients include every prescribed fixed index eventually.
3. Put $t=\lfloor(n-\lceil\sqrt n\rceil)/2\rfloor$. Each such coset $D$ has
```math
 |S_n(x)\cap D|\ \ge\ \frac{\exp(t I(2H))-1}{h},
 \qquad
 \log |S_n(x)\cap V\cap D|
 \ \ge\ \frac{(\log n)^2}{\log 3}-O(\log n\log\log(3n))-\log h .
```
Here $`I(s)=v\mathop{\mathrm{arctanh}}(v)-s`$ with $v=\sqrt{1-e^{-2s}}$. All these indices $h$ can simultaneously be made at most $\log n$ by the choice of primes. Along a hypothetical sequence $H\to0$, every such coset thus contains $\exp((1+o(1))nH)$ distinct ordinary sums, uniformly in the coset.

The construction strengthens the prime selection. It makes no assertion of full generation at every prime eligible in the earlier construction. The exponent $nH$ can still be $o(n)$. [Original minimum and faithful reduction of ordinary words](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Prior binomial product estimate](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#independent-products-of-the-ordinary-two-term-sums)

## Prescribing the small part of the group order

Fix a sufficiently large prefix width $w$ first. Let $K_0$ be the splitting field of all signed monic polynomials of degree less than $w$ with constant coefficient a sign. Put $M=w!$. Let $S$ be the rational primes dividing $`2M\mathop{\mathrm{disc}}(K_0)`$. Choose an $S$-supported multiple $m$ of $4M\prod_{\ell\in S}\ell$ so large in every $S$-adic exponent that
```math
 K_0\cap\bigcup_{a\text{ supported on }S}\mathbb Q(\mu_a)
 \ \subseteq\ \mathbb Q(\mu_m).
```
This is possible since the intersection has finite degree and hence a finite basis. Put $m'=m\prod_{\ell\in S}\ell$ and $`T=\{q\notin S:q\text{ prime},\ q\le m+1\}`$. On $K'=K_0(\mu_{m'},\mu_{\prod_{q\in T}q})$ choose an automorphism $g_0$ fixing $K_0(\mu_m)$, acting on $\ell^{a+1}$-th roots by the exponent $1+\ell^a$ for $\ell^a\parallel m$, and by inversion on the $q$-th roots for $q\in T$. The first prescriptions agree on the intersection with $K_0$. The cyclotomic field on $T$ and $K_0(\mu_{m'})$ are disjoint since their finite ramification sets are disjoint and $\mathbb Q$ has no nontrivial everywhere finitely unramified extension. The Chinese remainder theorem gives the asserted actions. Thus any prime with this Frobenius restriction has $S$-part of $p-1$ exactly $m$, and no $q\in T$ divides $p-1$. All sets and fields so far are fixed as $n$ grows at this stage.

## Choosing odd indices with independent power classes

For each nontorsion root $\alpha$ of the finite list of signed polynomials and each desired integer $r$, one can choose $r$ indices $j\equiv1\pmod 8$ such that $1+\alpha^j$ freely generate a copy of $(\mathbb Z/m)^r$ modulo $m$-th powers in $K'$. For the inductive step and a prime $\ell\mid m$, the preceding factors span only finitely many classes modulo $\ell$-th powers. For each representative $\gamma$ of these classes consider
```math
 Y^\ell=\gamma^{-1}(1+\alpha X^8).
```
The right side has eight simple roots. The smooth projective curve is geometrically irreducible and Riemann–Hurwitz gives $2g-2\ge-2\ell+8(\ell-1)>0$. Faltings's theorem gives finitely many $K'$-points. The possible $X=\alpha^k$ are distinct, so all sufficiently large $j=8k+1$ avoid every preceding class for every $\ell\mid m$. Independence modulo $\ell$ implies independence modulo $\ell^a$ for $\ell^a\parallel m$. Indeed any relation with an $\ell^a$-th power on the right first forces every exponent to be divisible by $\ell$. On dividing the exponents, the resulting ambiguity is an $\ell$-th root of unity, which is an $\ell^{a-1}$-th power in $K'$ since $\mu_{\ell^a}\subseteq K'$. Iterate this argument and use the prime power factorization of $m$. [Faltings's finiteness theorem as stated over number fields](https://arxiv.org/abs/1904.07268) · [Kummer pairing](https://kskedlaya.org/cft/sec_Kummer_theory.html)

Let $L$ be the normal extension of $\mathbb Q$ obtained by adjoining to $K'$ all $m$-th roots of the chosen factors and their conjugates. The group over $K'$ is abelian of exponent dividing $m$. Pick a uniformly random lift of $g_0$ to $L$. For the list belonging to one $\alpha$, its symbols $g(b^{1/m})/b^{1/m}$ are independent uniform elements of $\mu_m$. Indeed $g_0$ fixes every radicand and $\mu_m$, and varying a lift multiplies its tuple by the image of the full Kummer group on that tuple. Independence makes this image all of $\mu_m^r$. If there are $D_0$ candidate roots, the probability that some root misses some symbol is at most $D_0m(1-1/m)^r$. Choose $r$ to make this less than one and fix a successful lift $g$. Let $J$ be the largest index used. The property that every symbol occurs for each root at some odd $j\le J$ is invariant under conjugacy. A conjugation may permute the roots, relabel the symbols, and carry the originally selected lists to different lists in the same range.

## Removing the remaining small prime divisors

Let $U$ contain the rational primes ramifying in $L$ outside $S\cup T$, and set $E=K'(\mu_{\prod_{q\in U}q})$, taking the empty product as one. Again the ramification sets are disjoint for $K'$ and the extra cyclotomic field, so the actions on these roots over $K'$ form the full product of the groups $\mathbb F_q^\times$. Lift $g$ to $LE$. Each $m$-th power in $`\mathop{\mathrm{Gal}}(E/K')`$ fixes $E\cap L$ since its restriction there has exponent dividing $m$. It therefore extends to $LE$ fixing $L$. At each $q\in U$ one has $q-1>m$, so the $m$-th powers have at least two elements. By varying them independently we obtain a lift acting nontrivially on every $\mu_q$ for $q\in U$. Fix its conjugacy class. No prime outside $S\cup T\cup U$ ramifies in $LE$.

At an unramified rational prime of this class, away also from the fixed divisors of the radicands, $K_0(\mu_m)$ splits completely. At each corresponding prime the Kummer symbol reduces to $b^{(p-1)/m}$ by the Frobenius congruence. Hence for each candidate reduction the odd-indexed binomials through $J$ represent all cosets modulo $m$-th powers. Also no prime in $T\cup U$ divides $p-1$.

Write $X=2^n$ and $y=n^{w+C+2}$, where $C$ is the absolute product-support exponent from the prior estimate, enlarged if necessary. In the dyad there are
```math
 \gg_w\frac{X}{\log X\log y}
```
primes of this class for which no prime $q\le y$ outside $S\cup T\cup U$ divides $p-1$. Here the field and $w$ are fixed. To see this use the positive level of distribution for a fixed Chebotarev class and moduli prime to the field discriminant. For each squarefree modulus $a$ formed of the primes being sifted, the dyadic main term in the class $1\bmod a$ is the dyadic Chebotarev count divided by $\varphi(a)$. The summed absolute remainders up to $X^\theta$ are $O_{A,w}(X/(\log X)^A)$ for some fixed $\theta>0$. This is Lemma 4.1 of Thorner, with excluded primes precisely those dividing the discriminant. Here $w!\mid m$ already ensures that size for large $w$. [Thorner, Lemma 4.1](https://arxiv.org/pdf/1401.6677#page=8)

For the lower inclusion-exclusion bound, truncate at the first odd integer $r_0\ge10\log\log y$. The sum of the local densities $1/(q-1)$ is at most $\log\log y+O(1)$. The total absolute tail in the product of local densities is bounded by $\sum_{k>r_0}(\log\log y+O(1))^k/k!=o(1/\log y)$. The full product is $\gg_w1/\log y$ by Mertens's theorem, since 2 is excluded. Every modulus used is at most $y^{r_0}=X^{o(1)}$, so the summed remainder bound applies. This proves the asserted lower count.

The small-order exclusion costs $O_w(X/(n(\log n)^2))$ primes, by multiplying the nonzero norms of $\alpha^i-1$ up to $i=\sqrt{2X}/\log n$. The binomial energy exclusion costs $O(X/n^3)$ and ensures $|V|\ge p/n^C$ at every actual minimizer in this fixed stage. Both are smaller than the sifted prime count. At a remaining prime the earlier splitting and order conditions give the exact native short minimum and a faithful full-width ordinary reduction. For all sufficiently large $n$ at this stage, $J\le\sqrt n$ and $m\le\log n$. Every divisor of $p-1$ through $y$ divides $m$. The index of the subgroup generated by the binomials is at most $(p-1)/|V|\le n^C$. Since the short odd list represents every coset at that index, the index must equal one.

These conditions may all be imposed on the original prime selection. For example use its slow prefix cap $w\le\sqrt{\lceil\log\log(n+3)\rceil}$, require the original splitting and order tests, $w!\mid p-1$, the stated energy bound at minimizing roots, and that each divisor $h\le n^{w+C}$ of $p-1$ be at most $\log n$ with every coset represented at each minimizing root by an odd $b_j$ through $\sqrt n$. The preceding fixed-stage proof shows that each sufficiently large fixed $w$ eventually passes. Taking the largest passing width thus gives $w(n)\to\infty$, with the earlier limit $n^{-1}\log|S_n(x)|$ preserved. This argument uses no rate of Chebotarev or Faltings uniform in the growing width. [Fixed-stage energy and the simultaneous minimum](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#independent-products-of-the-ordinary-two-term-sums)

## The single squarefree product on low-order characters

Let $\nu$ be the law of the product with one independent fair bit per factor. There is an exact cancellation here even before allowing any repeated factors. In the fixed-stage construction the small divisors of $p-1$ all divide $m$, and $m\le\log n$. For the finite selection rule the same statement holds with $m$ taken to be the least common multiple of all divisors through $n^{w+C}$. Indeed each such divisor is at most $\log n$. If the least common multiple first exceeded $\log n$ upon adjoining one divisor, this intermediate least common multiple would be at most $(\log n)^2$ and would itself be a divisor in the tested range, a contradiction. Thus $w!\mid m\le\log n$, and the odd list represents every class modulo $G^m$.

Write $\widehat\nu(\chi)=\mathbb E\chi(V_B)$ for a fair random subset $B$. For every nonidentity character of order $d\mid m$ the complete set of $m$ coset representatives among the $b_j$ takes each $d$-th root of unity as its character value exactly $m/d$ times. Other factors have Fourier modulus at most one. Using $\prod_{z^d=1}(1+z)=2$ for odd $d$, and the factor $1+(-1)=0$ for even $d$, gives
```math
 |\widehat\nu(\chi)|\le
 \begin{cases}
 0 & d\text{ even},
 \\ 2^{-m(1-1/d)} & d>1\text{ odd}.
 \end{cases}
```
Hence the total Fourier modulus at all nontrivial orders through $n^w$ is at most $m2^{-2m/3}$. On any quotient of tested index $h$, Fourier inversion bounds the relative error from the uniform probability $1/h$ by the same quantity, simultaneously at each class. This tends to zero with $w$. The argument acts on the actual one-pass product at its original residues. The higher-order characters can still affect its intersection with the ordinary sums.

## Counting original words in a specified coset

At the exact native minimizer one has $\mathbb Q(\alpha^2)=\mathbb Q(\alpha)$. Otherwise the index is two, and the minimal polynomial of $\alpha$ is the minimal polynomial of $\alpha^2$ evaluated at $T^2$, which the strict descent for the short minimum excludes. Thus $\log M(\alpha^2)=2H$. The largest atom bound applied to the minimal polynomial of $\alpha^2$ gives $|S_t(\alpha^2)|\ge\exp(tI(2H))$. Its positions are even and its distinctions survive in the original prime field. [Strict descent at the minimum](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#a-loss-for-splitting-the-minimizing-word-into-residue-classes) · [Largest atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Take the largest coset of $G^h$ among the nonzero values in $S_t(x^2)$. Multiplying by one of the short odd $b_j$ sends it injectively into any designated coset. For every binary word $Q$, the supports of $Q(T^2)$ and $T^j Q(T^2)$ are disjoint by parity. Their sum has width at most $n$. This proves the first count. The upper bound $|S_n(x)|\le(1+2n)^d e^{(n-1)H}$ follows by packing the archimedean word box, where $d=[\mathbb Q(\alpha):\mathbb Q]$. Indeed conjugate coordinates are bounded by $n\max(1,|\sigma\alpha|)^{n-1}$ and distinct algebraic integers are one apart in the maximum norm. Since $H\gg1/d$ by the house bound and $d\le\log n$, the error $d\log(1+2n)$ is $o(nH)$. Together with $I(2H)=2H+O(H^2)$ and $h\le\log n$, this proves the uniform small-$`H`$ asymptotic. [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

For the second count take $k=\lfloor(\log t-4\log\log t)/\log3\rfloor$ and choose $k$ positive integer indices $i$ in $[t/(4k),t/(2k)]$. Among ordered samples a fraction $1-o(1)$ have no nontrivial signed relation. Indeed each of fewer than $3^k$ coefficient vectors has probability $O(k/t)$ of a relation by fixing all coordinates except one. For such a sample, $\prod_i(1+T^{2i})$ has binary coefficients, only even exponents, and degree at most $t$. All indices $2i$ in this interval have prime ideals at which $\alpha$ has exact order $4i$ in odd residue characteristic. This makes the binomials multiplicatively independent by considering the valuation at the greatest differing index. Distinct unordered samples give distinct native values and hence distinct ordinary endpoints modulo $p$. Dividing the sample count by $k!$ gives the displayed logarithmic lower bound before subtracting $\log h$. Retain the largest coset and multiply by a short odd $b_j$ as above. The odd index is new, so the product is still squarefree, and its polynomial still has binary coefficients and degree below $n$. This proves the claim for the untranslated intersection. [Primitive ideals and the count of admissible masks](how-many-products-of-two-term-sums-are-ordinary-before-reduction.md#reading-off-the-factors-from-primes-of-specified-order)

The last lower bound grows faster than any fixed power of $n$. Its logarithm divided by $n$ tends to zero. Proving a positive width-normalized lower bound for the ordinary supports at these minimizers remains the open step for Lehmer's conjecture.
