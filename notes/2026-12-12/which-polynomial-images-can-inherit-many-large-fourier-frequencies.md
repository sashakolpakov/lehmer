# Which polynomial images can inherit many large Fourier frequencies?

Write $n=\lceil\log_2p\rceil$. Let $B(x)$ count the characters $h\in\mathbb F_p$ on which the width-$`n`$ binary Fourier amplitude $\prod_{j<n}|\cos(\pi hx^j/p)|$ is at least $1/2$, and put $\Delta(x)=\log(p/B(x))$. Eligibility means $`\mathop{\mathrm{ord}}_p(x)\ge (\log_2 p)\log_2\log_2\log_2 p`$. Fix $0<\eta<1$ and write $`A_p=\{x\text{ eligible}:B(x)\ge p^\eta\}`$. Logs without a subscript are natural. For any algebraic number $u\ne0$, use its primitive integral minimal polynomial for Mahler measure and write $H(u)=\log M(u)$ and $h(u)=H(u)/\deg u$.

At every sufficiently large prime, every $x\in A_p$ is a reduction of a nontorsion unit $\alpha$ with $H(\alpha)<\log 2$, $d=\deg\alpha\le D=O_\eta(n/\log n)$, and $nH(\alpha)+d\log n\asymp\Delta(x)$. The catalogue of all candidate units across $X\le p\le2X$ has size $\exp(O_\eta(n/\log n))$. Conversely every marked nontorsion unit, including ones outside the catalogue, gives $\Delta(x)\le(n-1)H(\alpha)+d\log(Cn^2)+O(1/p)$. [Fourier count and converse](reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md)

## How many rational powers of one mark can qualify?

Fix $\epsilon>0$ and $0<\kappa<\epsilon/3$. Except at $O_{\eta,\epsilon,\kappa}(X^\epsilon)$ primes in the dyad, for every $x\in A_p$ the number of distinct $y\in A_p$ satisfying

```math
                 y^a=x^{\pm b},\qquad 1\le a,b\le p^\kappa,
```

is $O_\eta((n/\log n)^2)$. This counts both directions, all multiplicative orders of the images, and all the indicated exponents together.

Fix one place above $p$ of the splitting field of the whole catalogue. For each mark choose a catalogue root reducing to it at that place. For each pair of catalogue units and each $1\le a,b\le(2X)^\kappa$, exclude primes dividing a nonzero integer norm of $\beta^a-\alpha^{\pm b}$ from their joint field. This costs $X^{3\kappa+o(1)}$ primes in total. Indeed the log absolute norm is at most $D^2\log2+D(a+b)\log2$, by summing over the embeddings, and both signs give algebraic integers. At a remaining prime all relevant equalities lift, so every counted unit lies on the rational multiplicative line of the chosen lift of $x$, modulo torsion. There are $O(D^2)$ units on this line of degree at most $D$ and log measure at most $\log2$. Distinct residues require distinct units at the chosen place. [Count on one rational line](multiplicative-energy-of-the-set-of-slow-prime-field-multipliers.md#counting-the-units-on-one-rational-line)

There is also a transfer in the other direction at **every** prime. Suppose $x$ is marked by a nontorsion unit $\alpha$ of degree $d$ and $y^a=x^{\pm b}$ with positive $a,b$. The minimal polynomial of $\alpha^{\pm b}$ composed with $T^a$ vanishes at $y$ modulo $p$. It has degree at most $ad$, log measure at most $bH(\alpha)$, and unit constant term. A marked irreducible factor therefore gives

```math
              \Delta(y)\le(n-1)bH(\alpha)+ad\log(Cn^2)+O(1/p).
```

In particular, for fixed $\alpha$ with $H(\alpha)<(1-\eta)\log2$, every $`a`$th root of an eligible reduction qualifies for $a\le c_{\alpha,\eta} n/\log n$ with sufficiently small positive $c_{\alpha,\eta}$. For a fixed such source and each fixed $\delta>0$, the splitting-prime and divisor construction gives at least $X/(\log X)^{1+\delta}$ primes per large dyad at which **one** root $x$ has at least $\log X\exp(c_{\alpha,\eta,\delta}\log\log X/\log\log\log X)$ distinct qualifying preimages. The construction allows any fixed positive multiple of $n/\log n$ as its upper exponent cutoff. These counts fit within both the quadratic-logarithmic ceiling on the line and the subpower bound for the whole catalogue. [Many branches at the same prime](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#many-branches-at-the-same-prime)

## A nonlinear image needs degree proportional to its source degree

Let $f(T)=\sum_{i=1}^s c_iT^{j_i}\in\mathbb Z[T]$, with distinct nonnegative exponents, nonzero coefficients, $s\ge2$, and $g=\deg f$. There is an effective $c_s>0$ depending only on $s$ such that for every nontorsion unit $\alpha$ of degree $d$,

```math
  gh(\alpha)\lt c_s\quad\Longrightarrow\quad
  f(\alpha)\ne0,\qquad H(f(\alpha))\ge c_s\max(1,d/g).
```

Take $c_s$ to be the minimum of the small-height thresholds for rational relations of length $2,\ldots,s+1$. No nonempty subsum of $f(\alpha)$ can vanish. Otherwise a minimal such relation among distinct powers would force their ratios to be torsion. For $\beta=f(\alpha)$, the relation $\sum_i c_i\alpha^{j_i}-\beta=0$ is consequently nondegenerate. If $h(\beta)<c_s$, this relation once again forces torsion ratios between distinct powers of $\alpha$. Thus $h(\beta)\ge c_s$. Finally $[\mathbb Q(\alpha):\mathbb Q(\beta)]\le g$ by the equation $f(T)-\beta=0$. Coefficient size is unrestricted. In particular $H(\alpha),H(\beta)\le\log2$ implies $g\gg_s d$. If $H(\beta)<c_s$ then necessarily $g\ge c_s d/H(\alpha)$. [Small-height rational-relation theorem and proof](../../solved-conjectures/research/lehmer-mahler-measure/adaptive-arithmetic-progressions-and-rational-dependence-of-small-binary-support-multipliers.md#rational-relations-of-bounded-length) · [Amoroso and Viada, Theorem 1.1](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=4)

For the finite-field version, prescribe a family of $X^{o(1)}$ polynomials with degrees and $`\log(2+\|f\|_1)`$ bounded by $X^{o(1)}$ across the dyad. Exclude primes dividing any nonzero resultant $`\mathop{\mathrm{Res}}(P,Q(f))`$ of two catalogue polynomials and one family member. This removes $X^{o(1)}$ primes because

```math
 \log|\mathop{\mathrm{Res}}(P,Q(f))|
 \le d_Pd_Q\log(1+\|f\|_1)+g d_QH(P)+d_PH(Q)
```

whenever the resultant is nonzero, by bounding each factor $f(\alpha_i)-\beta_j$ over pairs of conjugates. At any remaining prime, if $x,f(x)\in A_p$, the corresponding resultant vanishes as an integer. Irreducibility of $P$ gives $Q(f(\alpha))=0$ for every root $\alpha$ of $P$. In particular, with $s,g$ bounded only a finite list of source units can qualify, since $d\ll_s g$ and their Mahler measures are bounded. For a sequence with $\Delta(x)=o(n)$, all chosen lifts have $H(\alpha)\to0$ and hence $d\to\infty$ by Northcott finiteness. No fixed nonmonomial polynomial can send such an eligible $x$ to another member of $A_p$ along the remaining primes. The exception here is a set of primes, independent of the source mark on each prime.

A smaller source gives an **every-prime** version. For a source lift of degree $d\le D$ and log measure $H$, suppose
```math
                 d\log(1+\|f\|_1)+gH=o(\log n).
```
Then for every $Q$ supplied at an eligible $f(x)\in A_p$ the nonzero resultant bound above is $o(n)$ in logarithm, since $d_Q\le D=O_\eta(n/\log n)$. Divisibility by $p$ forces the resultant to vanish. Thus fixed nonmonomials cannot carry qualifying sources of degrees $d\to\infty$, $d=o(\log n)$ to $A_p$ at any sufficiently large prime.

In particular fix an algebraic unit $\alpha$ and a fixed polynomial $f$, and set $\beta=f(\alpha)\ne0$. Along any sequence of eligible reductions $y=f(x)$ of this fixed pair with $p\to\infty$, one has $\Delta(y)/n\to\min(H(\beta),\log 2)$ if $\beta$ is a nontorsion unit, and $\Delta(y)/n\to\log2$ if $\beta$ is a nonunit. Indeed, any subsequence on which $\Delta(y)/n\le\log2-c$ for fixed $c>0$ has $y\in A_p$ for some fixed $\eta>0$. The every-prime resultant identifies its recovered polynomial as the minimal polynomial of $\beta$. The refined inverse bound $nH(\beta)\le\Delta(y)+o(n)$ and the converse prove the limit in the unit case. Identification excludes such a subsequence if $\beta$ is a nonunit. A fixed torsion image has bounded order at every reduction.

The high-measure and nonunit cases actually have only **polynomially many** peaks in the word length. Let $R$ be the primitive integral minimal polynomial of any fixed nonzero algebraic number $\beta$ of degree $r$. If $\beta$ is a nonunit or $H(\beta)\ge\log2$, choose a fixed $w>\max(2\log2,r\log2+H(\beta))$. Then every sufficiently large eligible reduction $y$ satisfies
```math
              B(y)\le e^2 n^{(4e\log2/\pi)e^{2w}}.
```
In the Fourier inverse estimate take $T=\log n$. Its full-low branch gives the displayed count directly. In its polynomial branch the recovered monic unit polynomial $Q$ has $H(Q)<\log2$ and $\deg Q<\log p/w$. A nonzero resultant of $R,Q$ then has log absolute value at most $(r\log2+H(\beta))\deg Q+r H(Q)<\log p$. The bound includes the leading coefficient of $R$ through $H(\beta)$. Since the resultant vanishes modulo $p$ wherever the reduction is defined, this forces the primitive polynomials to agree up to sign, impossible under either hypothesis. [Full-low branch and fixed-cutoff estimate](reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md#what-a-single-frequency-can-force)

For a concrete comparison take the plastic number $\theta$ and the map $f(T)=T+2$. The image has norm $7$ since its monic minimal polynomial is $(T-2)^3-(T-2)-1$. At a positive proportion of primes in every large dyad both reductions are eligible, $B(x)\ge p^{1-\log_2\theta-o(1)}$, and $B(x+2)$ is polynomial in $\log p$. Indeed take primes splitting completely in the fixed splitting field and omit primes dividing a nonzero norm of $v^j-1$ for $v=\theta,\theta+2$ and $j\le(\log_2(2X))^2$, together with the prime $7$. These order exclusions cost only a power of $\log X$. The same example works with $x+1=x^3$, since $\theta^3=\theta+1$ generates the same cubic field and has log measure $3\log\theta>\log2$.

The linear degree scale has an exact example. If $\theta^3=\theta+1$ is the plastic number and $\alpha=\theta^{1/q}$ for a prime $q$, the minimal polynomial is $P=T^{3q}-T^q-1$. The binomial $f=T^{3q-1}-T^{q-1}$ satisfies $Tf-1=P$. Thus $f(\alpha)=\alpha^{-1}$ with $g=d-1$, and at every marked prime $B(f(x))=B(x)$ by reversing the Fourier factors and changing $h$ to $hx^{1-n}$. For fixed $q$, there are infinitely many eligible split primes with $B(x)\ge p^\eta$ whenever $\eta<1-\log_2\theta$, by the converse and the order-exception argument in the Fourier count. [Plastic radical degrees](which-prime-strides-can-keep-the-original-binary-word-slow.md)

## Rational changes of variable and a sequence approaching zero Mahler measure

Let $F=A/B\in\mathbb Q(T)$ with coprime nonzero integral polynomials, $g=\max(\deg A,\deg B)\ge1$, and $s$ terms across numerator and denominator. For a nontorsion unit $\alpha$ of degree $d$ for which $\beta=F(\alpha)$ is defined and nonzero,
```math
 gh(\alpha)+h(\beta)\lt c_s\quad\Longrightarrow\quad F(T)=rT^e
     \quad(r\in\mathbb Q^\times,\ e\in\mathbb Z).
```
Here $c_s$ can be taken as the minimum threshold for relations up to length $s$. Partition the relation $A(\alpha)-\beta B(\alpha)=0$ into disjoint nondegenerate vanishing subsums. Every term before its rational coefficient has height below $c_s$. All ratios in each subsum are torsion, so it cannot contain two terms from the same side. Thus each subsum pairs a numerator exponent $j$ and a denominator exponent $k$, giving $\beta=r_i\alpha^{j-k}$ for a nonzero rational coefficient ratio $r_i$. Two different exponent differences would make a nonzero power of $\alpha$ rational. A rational algebraic unit must be $\pm1$, contradicting the infinite order of $\alpha$. The exponent differences and rational ratios therefore agree across all pairs, yielding $A(T)=r T^e B(T)$ in the Laurent polynomial ring. For any other $F$, $h(\beta)\ge c_s-gh(\alpha)$ and $\deg\beta\ge d/g$ by the equation $A(T)-\beta B(T)=0$. This argument uses the bounded-length rational relation theorem above. General height bounds for rational curves also apply. [Earlier rational-curve criterion](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#which-rational-changes-of-variable-preserve-small-measure)

For a family of finite-field tests the same resultant sieve applies to $P$ and $B^{d_Q}Q(A/B)$ at marks where $B(x)\ne0$. Bound each factor $A(\alpha_i)-\beta_j B(\alpha_i)$ by $`(\|A\|_1+\|B\|_1)\max(1,|\alpha_i|)^g\max(1,|\beta_j|)`$. This gives the earlier exceptional-prime bound with the indicated degree and coefficient norms.

If Lehmer's conjecture fails, there is **one sequence** of eligible marks $x_k\in\mathbb F_{p_k}^\times$ with the following limits for every fixed rational function over $\mathbb Q$. The maps $F(T)=\pm T^j$, $j\ne0$, give eligible images with $B(F(x_k))=p_k^{1-o(1)}$. Every other $F$ apart from the constants $0,1,-1$ eventually gives a defined eligible image with $B(F(x_k))=p_k^{o(1)}$.

To see this, enumerate the rational functions. Choose nontorsion units $\alpha_k$ with $H(\alpha_k)\to0$ and degrees tending to infinity. Passing to a subsequence ensures the first $k$ tests of the nonmonomial kind are finite and nonzero at $\alpha_k$ and have $H(F(\alpha_k))>\log2$ by the height bound. The remaining maps $rT^j$ with $r\ne\pm1$ give nonunits, because a rational multiple of a unit is a unit only for $r=\pm1$. Their images are nontorsion. For each fixed $k$, take sufficiently large primes that split completely in the normal closure of $\mathbb Q(\alpha_k)$. For the first $k$ tests other than $0,1,-1$, together with $T$, discard denominator primes and primes with zero or ineligible reduction at any place. Apart from finitely many numerator and denominator primes, any such prime must divide the numerator of a nonzero norm of $v^m-1$ for some tested image $v$ and $m\le(\log_2(2X))^2$. The log of the absolute norm numerator is $O_v(m+1)$ after clearing a fixed denominator to the $`m`$th power. These exclusions cost only $O_k((\log X)^{O(1)})$ primes per dyad. Choose $p_k$ so large that every one of the polynomial peak bounds for the first $k$ destructive images is at most $p_k^{1/k}$ and $d_k\log(Cn^2)/n\le1/k$. The direct power estimate, inversion, and the invariance under sign give the claimed limits for each fixed signed power. The constants for each test and algebraic input are fixed before taking its prime large.

## A translation and a square can erase every nonzero peak

Let $a$ be the real root of $T^3-T^2-1$. It lies strictly between $\sqrt2$ and $2$. The cubic is irreducible by the rational root test, has just one real root by its two critical values, and the nonreal conjugates have modulus $a^{-1/2}$. Put $b=a^2$. Since $a=(b+1)/b$, its degree is three and its minimal polynomial is $R(T)=T^3-T^2-2T-1$. It has $M(R)=b>2$ and $`\|R\|_2^2=7`$.

For **every** sufficiently large prime and every reduction $x$ of $a$, at the natural width one has
```math
 B(x^2)=B(x-1)=1,\qquad
 B(x^2-x)=B(x)\gg_a p a^{-n}.
```
Neither the count nor the extinction requires an order hypothesis. Eligible examples have positive prime density by the fixed-field order argument. The cubic gives $x^2(x-1)=1$ and $x(x^2-x)=1$, and reversal preserves the amplitude multiset. The lower bound for $B(x)$ follows from the native box count, since $a$ has no neutral conjugates. [Fixed-source frequency count](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#the-lower-count)

To see the extinction, suppose $y=x^2$ has a nonzero peak. Its centered phases $v_j$ satisfy $\sum_j v_j^2\le 2\log2/\pi^2<1/7$. The recurrence errors $\sum_{i=0}^3R_i v_{j+i}$ are integers. Cauchy–Schwarz bounds the square of each by $7\sum_j v_j^2<1$, so every error is zero. There is a unique $c\in\mathbb Q(b)$ with $`v_j=\mathop{\mathrm{Tr}}(cb^j)`$ through the word, by the trace pairing for the first three readings and the recurrence thereafter. Put $O=\mathbb Z[b]$, $I=\ker(O\to\mathbb F_p,b\mapsto y)$, and let $O^\vee$ denote the trace dual. The frequency condition gives $cI\subset O^\vee$, hence $|N(c)|\gg_R 1/p$ by covolumes since $[O:I]=p$ and $c\ne0$. Inverting the fixed three-by-three Vandermonde on the first three and the last three readings gives $|\sigma c|\ll_R \min(1,|\sigma b|^{3-n})$ at every embedding. Thus $|N(c)|\ll_R b^{-n}$, contradicting $b>2$ for large $p$. This uses only the homogeneous part of the fixed-source proof. [Trace lattice and norm bound](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#the-upper-count)

For a finite check, $p=1009$, $x=101$ has order $252$, and $n=10$. Exact integer enumeration gives $B(x)=9$ and $B(x^2)=1$. Specifically write $z_j$ for the centered integer residue of $hx^j$. Counting when $1000\sum_j z_j^2\le141p^2$ gives respective **upper** counts $9,1$ at the two marks, since $2\log2/\pi^2<0.141$. Requiring $5z_j^2<p^2$ for every $j$ and $2\prod_j(p^2-5z_j^2)\ge p^{2n}$ gives the matching lower counts by $\cos(\pi z_j/p)\ge1-5z_j^2/p^2$.

There is a version for every fixed amplitude $0<t<1$. If a fixed irreducible algebraic unit has a conjugate on the unit circle and $M>2$, the bounded-energy central-window lemma forces the homogeneous recurrence on all but a fixed number of end positions. Applying the same two-window norm bounds on that central interval gives $|N(c)|\ll_{R,t}M^{-n}$, impossible for a nonzero frequency at large $p$. Thus the maximum amplitude on nonzero frequencies tends to zero uniformly over its reducing roots. For the sextic Salem root $\tau$ of $T^6-T^4-T^3-T^2+1$, $1<\tau<\sqrt2$ and $\tau^3>2$. The widths at $x$ and $x^2$ have $\asymp_t p\tau^{-n}n^{-2}$ and $\asymp_t p\tau^{-2n}n^{-2}$ nonzero peaks at threshold $t$, respectively, whereas $x^3$ has none for large $p$. For $\tau^3$ the expanding conjugate is $\tau^3$ and some conjugates remain on the unit circle. [Central-window lemma and fixed Salem counts](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#the-upper-count) · [Paired sextic example](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#two-growth-exponents-with-the-same-three-position-bounds)

## A coefficient-sensitive bound with absolute constants

Suppose $d\ge2$, $H(\alpha)\le\log2$, and

```math
             g\min(g+1,s^2)\log(2d)\le c d
```

for a sufficiently small absolute $c>0$. Then

```math
             H(f(\alpha))\gg\frac{d}{g s}\log(e\|f\|_1).
```

This version permits growing $s$. For conjugates $a_i$ put $z_i=a_i/|a_i|$, $u_i=a_i/\max(1,|a_i|)^2$, and $t=1-1/d$. By the unit property $\sum_i|\log|a_i||=2H(\alpha)$. For two conjugates,

```math
 |1-u_i\overline u_j|\ge
 \frac{|a_i-a_j|}{\max(1,|a_i|)\max(1,|a_j|)}.
```

This is equality for opposite sides of the unit circle. On the same side use $|1-u\bar v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)\ge0$. Also $|1-tw|\ge\sqrt t|1-w|$ for $|w|\le1$. Expand the logarithmic kernel, use the nonzero integer discriminant off the diagonal, and bound each diagonal term by $\log d$ to obtain

```math
 \sum_{k\ge1}\frac{t^k}{k}\left|\sum_i u_i^k\right|^2
 \le d\log d+2(d-1)H(\alpha)-\tfrac12d(d-1)\log t .
```

The phase moments differ from the reflected moments by at most $2kH(\alpha)$ before division by $d$. Since $g\le d$, Cauchy–Schwarz over all $k\le g$, or the individual moment bound at each of at most $s-1$ sites per row, gives an absolute bound for the off-diagonal row sums of the normalized Gram matrix of the columns $z_i^{j_m}$. That bound is

```math
 C\min(g,s\sqrt g)\sqrt{\log(2d)/d}
       + C H(\alpha)\min(g^2,sg)/d.
```

Each positive lag occurs at most twice per row after taking absolute values. Discard conjugates with $|\log|a_i||>1/g$, at most $2gH(\alpha)$. This removes normalized angular squared norm at most $`2gH(\alpha)s\|f\|_2^2/d`$. On the remaining indices the normalized squared difference between $f(a_i)$ and $f(z_i)$ is at most $`2e^2 gH(\alpha)s\|f\|_2^2/d`$, using $|r^j-1|\le eg|\log r|$ there and $\sum_{\rm good}|\log|a_i||^2\le2H(\alpha)/g$. The hypothesis makes both errors small, as $s\le g+1$, and the Gram bound gives

```math
         d^{-1}\sum_{\rm good}|f(a_i)|^2\ge0.8\|f\|_2^2.
```

Here the two norms are of the coefficient vector. Since $`\|f\|_2^2\ge2`$, the mean of $(|f(a_i)|^2-1)_+$ on these indices, still divided by $d$, is at least $`0.3\|f\|_2^2`$. For $`0\le v\le U=e\|f\|_1`$, $(v^2-1)_+\le(U^2-1)\log^+v/\log U$. Each conjugate of $f(\alpha)\ne0$ occurs at most $g$ times. Summing this inequality and using $`\|f\|_1^2\le s\|f\|_2^2`$ proves the claim.
