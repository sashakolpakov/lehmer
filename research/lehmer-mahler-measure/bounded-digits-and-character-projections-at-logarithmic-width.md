# Bounded digits and character projections at logarithmic width

Write $`S_{n,B}(x)`$ for the residues $`\sum_{j<n}a_jx^j\bmod p`$ with integer digits $`|a_j|\le B`$. Translation gives the same cardinality for digits from zero through $`2B`$. Fix $`C>0`$, set $`n=\lceil C\log p\rceil`$, and call $`x`$ eligible if its order is at least $`(\log_2 p)^2`$. Let $`h_{\mathrm M}`$ be the infimum of the logarithmic Mahler measures of nontorsion algebraic units.

## What one character can detect

If $`C h_{\mathrm M}\ge1`$, every eligible multiplier at every sufficiently large prime satisfies

```math
 \min_{\xi\ne0}\sum_{j\lt n}\left\|\frac{\xi x^j}{p}\right\|_{\mathbb R/\mathbb Z}
   > \tfrac12 e^{-2/C},\qquad
 \min_{\xi\ne0}\sum_{j\lt n}\left\|\frac{\xi x^j}{p}\right\|_{\mathbb R/\mathbb Z}^2
   \ge c_C>0.                                                         \tag{1}
```

Below this threshold, on a positive density of primes some eligible multiplier makes even the first minimum at most $`p^{-c}`$ for a fixed $`c>0`$. The interval spanned by the unwrapped digit sums in a character has length $`2B\sum_j\|\xi x^j/p\|`$. Thus some fixed $`B`$ suffices for length at least one in every character precisely at or above the threshold.

For the first bound let $`\theta_j`$ be the centered representatives of $`\xi x^j/p`$. Binary pigeonholing in $`\lceil\log_2p\rceil`$ positions gives a nonzero signed polynomial vanishing at $`x`$ of degree below $`n/2`$, since the plastic number gives $`h_{\mathrm M}<\frac12\log 2`$. If $`\sum|\theta_j|\le s=\tfrac12e^{-2/C}`$, the polynomial after trimming is an exact recurrence for $`z_j=p\theta_j`$: each shifted dot product with $`\theta`$ is an integer in $`(-1,1)`$. The primitive minimal recurrence $`D`$ of the bilateral rational extension has degree $`1\le r<n/2`$ and vanishes at $`x`$ modulo $`p`$. Its centered Hankel determinant gives

```math
         M(D)^{n-2r+1}\le p(2s)^r .                                    \tag{2}
```

Indeed the columns of both Hankel matrices have Euclidean norm at most $`sp`$. Since $`2s=e^{-2/C}`$, (2) gives $`\log M(D)<(\log p)/n`$. Eligibility excludes a cyclotomic marked factor and the measure bound below two makes the marked factor a unit polynomial. This contradicts $`C h_{\mathrm M}\ge1`$. [The centered Hankel estimate](testing-short-relations-at-one-root-in-characteristic-two.md#an-elementary-proof-of-the-upper-bound)

For the squared bound choose $`d/n`$ tending to a constant strictly between $`1/(C\log2)`$ and $`1/2`$. If $`\|\theta\|_2\le s`$, extend $`\theta`$ by zero outside the window. For a uniform binary word $`u`$ of width $`d`$ record its value at $`x`$ and the integers nearest to $`\sum_{i<d}(u_i-1/2)\theta_{j+i}`$ for $`1-d\le j<n`$, with a fixed tie rule. Hoeffding's bound gives each such integer $`Z`$ the tails $`\Pr(|Z|\ge k)\le2\exp(-2(k-1/2)^2/s^2)`$. Its entropy is $`O((1+s^{-2})e^{-1/(4s^2)})`$ as $`s\downarrow0`$, by comparison with masses proportional to $`\exp(-|k|/(4s^2))`$ and the tail bound for $`\mathbb E|Z|`$. For small fixed $`s=s(C)`$ the joint record has entropy strictly below $`d\log2`$. Two different words have equal records. Their difference gives an exact recurrence at every shift of its trimmed support in the window, since the modular equality makes its dot product an integer and the common rounded value makes its absolute value below one. Zero padding accounts for both ends. With $`s\le\tfrac12e^{-2/C}`$, the Euclidean column bound again gives (2).

For the converse choose a fixed unit of degree $`d`$ and logarithmic measure $`H<1/C`$. Its eligible reductions occur on a positive density of primes. For sufficiently small fixed $`u>0`$, native word counting shows that digits of size $`p^u`$ cover at most $`p^{CH+du+o(1)}<p`$ residues there. Apply Fourier inversion at an omitted target to $`\lceil\log p\rceil`$ independent copies of the uniform word with digits from zero through $`\lfloor p^u/\lceil\log p\rceil\rfloor`$. The geometric series supplies a nonzero character with all $`|\theta_j|\ll p^{-u}\log p`$. Summing proves the claim. [The fixed-unit word count](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold) · [The finite Fourier argument](testing-short-relations-at-one-root-in-characteristic-two.md#an-elementary-proof-of-the-upper-bound)

## How many residues a fixed alphabet covers

If $`Ch_{\mathrm M}\ge1`$, there are constants $`c_C,A_C>0`$ such that for every eligible $`x`$ at every sufficiently large prime and all integers $`B\ge1`$,

```math
      \log|S_{n,B}(x)|\ge\log p-A_Cn(1+B^2)e^{-c_C B^2}.               \tag{3}
```

In particular $`B=O_C(\sqrt{\log(2/\epsilon)})`$ gives at least $`p^{1-\epsilon}`$ residues for fixed $`0<\epsilon<1`$. Any $`B(p)\to\infty`$ gives $`p^{1-o(1)}`$ residues. Bound (3) gives a fixed positive fraction when $`B`$ is of order $`\sqrt{\log n}`$ with a sufficiently large constant.

For a prefix of width $`t\le n`$, write $`L_t`$ for the kernel of evaluation in $`\mathbb Z^t`$. With $`w=1+2/C`$, the diameter-threshold proof supplies a prefix at which every sublattice of $`e^w L_t^*`$ has determinant at least one. Otherwise its last equal pair produces a marked factor of logarithmic measure below $`(\log p)/n`$. Letwin, Reis and Rothvoss give a centered random vector $`X`$ uniform modulo $`L_t`$, with coordinates subgaussian of parameter $`e^w\sqrt{e/(2\pi)}`$. Its coordinatewise nearest-integer rounding $`V`$ is uniform modulo $`L_t`$ on the $`p`$ integer cosets, because rounding commutes with integral translations and the torus law is translation invariant. [The prefix and its dual lattice](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter) · [Letwin, Reis and Rothvoss, Theorem 1.1 and Corollary 1.5](https://arxiv.org/html/2610.29238v2#S1)

Write $`V_i=W_i+(2B+1)J_i`$ with $`-B\le W_i\le B`$. Then $`|J_i|\ge k`$ implies $`|X_i|\ge(2B+1)(k-1/2)`$. The subgaussian tails give $`\Pr(|J_i|\ge k)\le2e^{-c_C B^2 k^2}`$. Comparison with the two-sided geometric distribution with parameter $`e^{-c_C B^2/2}`$ bounds $`H(J_i)`$ by $`A_C(1+B^2)e^{-c'_C B^2}`$. The residue of $`W`$ and the vector of carries determine the uniform target. Thus $`\log p\le\log|S_{n,B}(x)|+\sum_{i<t}H(J_i)`$, proving (3).

There is an unconditional version at the Dobrowolski width. Take $`n=\lceil D\log p\,(\log\log p/\log\log\log p)^3\rceil`$ with sufficiently large absolute $`D`$. The same prefix exists with $`w=1`$ for every eligible multiplier. The carry bound gives at least $`p^{1-\epsilon}`$ residues with $`B=O(\sqrt{\log\log\log p+\log(2/\epsilon)})`$, since $`\log(n/\log p)=O(\log\log\log p)`$. [The unconditional low-slope prefix](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#mixing-with-one-use-of-each-consecutive-position)

## Full coverage from a sparse return

Suppose $`F\in\mathbb Z[T]`$ is primitive of degree $`r`$ with nonzero constant and $`s=\|F\|_1`$. Write $`F=AP`$ with $`P`$ primitive irreducible of degree $`d`$, $`P(x)=0\bmod p`$, and $`A(x)\ne0\bmod p`$. At any $`n\ge r`$ every residue has an integral word whose largest absolute digit is at most

```math
       \frac{s}{2}+\frac{d^{3/2}rs}{2}
                  \left(\frac{p}{M(P)^{n-r}}\right)^{1/d}.             \tag{4}
```

Let $`\alpha`$ be a root of $`P`$. Use as real coefficient body the values $`f(\alpha)`$ in the real embedding space with $`\deg(Af)<n`$ and $`\|Af\|_1\le1`$. Put $`a=|\mathrm{lc}(P)|`$, normalize the sign of $`P`$ so its leading coefficient is positive, and write $`m=n-r+d`$. The words of width $`m`$ span the additive lattice $`O_m=\langle1,\ldots,\alpha^{m-1}\rangle_{\mathbb Z}`$. Write $`I_m`$ for its index-$`p`$ evaluation kernel. For all nonzero $`\gamma\in I_m^\vee`$ in the trace dual,

```math
                     p|N(P'(\alpha)\gamma)|\ge a^{m-d+1}.               \tag{5}
```

To see this, for $`1\le k<d`$ let $`u_k=a\alpha^k+a_{d-1}\alpha^{k-1}+\cdots+a_{d-k+1}\alpha`$, using the coefficients of $`P`$. Multiplication by $`u_k`$ preserves $`O_m`$. On $`\alpha^i`$, $`0\le i<m`$, use the displayed expansion if $`i+k<m`$; otherwise use $`P(\alpha)=0`$ to express $`u_k\alpha^i`$ on exponents from $`i-(d-k)\ge m-d`$ through $`i`$. The same identities hold at $`x`$, so multiplication also preserves $`I_m`$. Thus $`\gamma I_m\subset R^\vee`$ for $`R=\langle1,u_1,\ldots,u_{d-1}\rangle_{\mathbb Z}`$. We have $`[O_d:R]=a^{d-1}`$ by triangularity and $`[O_m:O_d]=a^{m-d}`$ by the primitive leading-coefficient relation and Gauss's lemma. The absolute trace discriminant of $`O_d`$ is $`|N(P'(\alpha))|/a^d`$ by Vandermonde. Taking determinants in the inclusion proves (5). In particular the argument includes roots at primes dividing the discriminant. [The index of the finite power lattice](the-cost-of-one-half-at-the-roots-of-a-fixed-polynomial.md#covering-in-the-space-of-conjugates)

To bound the dual gauge of $`\gamma`$, use the isolating word $`P(T)/(T-z)`$ for each root $`z`$ of $`P`$ and its shift by $`n-r`$. After multiplication by $`A`$ their coefficient one-norm is at most $`rs`$: synthetic division of $`F`$ by $`T-z`$ starting at its leading end when $`|z|\le1`$ and its constant end when $`|z|\ge1`$ bounds each coefficient by $`s`$. For a complex word take a rotated real part attaining the modulus of the trace pairing, which does not increase its cost. Multiplying over the embeddings gives the factor $`(M(P)/a)^{n-r}`$, and (5) cancels its denominator. This bounds the dual minimum below by $`(M(P)^{n-r}/p)^{1/d}/(rs)`$. John's ellipsoid and Euclidean transference bound the covering radius by $`d^{3/2}/2`$ divided by that minimum. [Trace-dual index and transference](the-second-order-width-for-logarithmic-diameter-in-prime-cycles.md#a-real-representative-at-a-prime-index-evaluation-ideal)

Choose an integral representative $`g(\alpha)`$ of the target divided by $`A(x)`$ achieving this real cost, and a real word $`f`$ for that representative. Take $`g`$ integral of degree below $`m`$ by the definition of $`O_m`$. The difference $`g-f`$ equals $`Pq`$ for a real polynomial $`q`$. Then $`Ag-F\mathop{\mathrm{round}}(q)`$ is an integral word of width $`n`$ representing the target. Its coefficient distance from $`Af`$ is at most $`s/2`$, proving (4).

In particular suppose $`F`$ is squarefree, $`s`$ is bounded, and the marked factor has $`\log M(P)\ge H_0>1/C`$. For sufficiently small fixed $`a=a(C,H_0)>0`$, all $`r\le a\log p/\log\log p`$ give full coverage with digits of magnitude at most $`\lfloor s/2\rfloor`$ for large $`p`$. Indeed $`|\mathrm{disc}(F)|\le r^r M(F)^{2r-2}\le r^r s^{2r-2}<p`$ after decreasing $`a`$. Thus the marked factor is unique and $`A(x)\ne0`$. Also $`(n-r)H_0-\log p\ge(CH_0-1)\log p/2`$ for large $`p`$. Its exponential saving in (4) dominates $`d^{3/2}r`$ after a further decrease of $`a`$.

For a signed trinomial this gives unconditional full coverage with $`-1,0,1`$ at **every** eligible multiplier having such a return of the indicated width, for every $`C>1/\log\vartheta`$, where $`\vartheta^3=\vartheta+1`$ and $`\vartheta>1`$. Trim and normalize the return to $`T^r+bT^i+c`$ with $`|b|=|c|=1`$, $`0<i<r`$. A repeated root would satisfy both $`|z|^{r-i}=i/r<1`$ and $`|z|^i=r/(r-i)>1`$. A reciprocal factor common to the trinomial and its reciprocal has only roots of unity, by subtracting the two polynomials with signs cancelling their end terms; in the identically equal case all roots of the trinomial are roots of unity. Thus the marked factor is nonreciprocal by eligibility, and Smyth's lower bound gives $`H_0=\log\vartheta`$. [Reciprocity of trinomial factors](the-sharp-digit-alphabet-from-one-integral-relation.md#a-sparse-relation-at-a-prime) · [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)
