# Reading a small-degree unit from the number of large binary frequencies

Let $p$ be an odd prime and $n=\lceil\log_2p\rceil$. For $x\in\mathbb F_p^\times$ count the additive characters on which the binary subset sum retains at least half its Fourier amplitude. Write
```math
 U_x(h)=\prod_{j=0}^{n-1}|\cos(\pi h x^j/p)|,\qquad
 B=\#\{h\in\mathbb F_p:U_x(h)\ge1/2\},\qquad
 \Delta=\log(p/B).
```
Use integer representatives inside the absolute cosines. The count includes $h=0$. An eligible multiplier has multiplicative order at least $(\log_2p)(\log_2\log_2\log_2p)$. Unsubscripted logarithms are natural. This is the order cutoff in the ordinary binary formulation. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

At **every sufficiently large prime**, uniformly in its eligible multipliers, the following statements hold.

- If $B\ge p^\eta$ for any fixed $\eta>0$, some monic irreducible unit polynomial $P$ has $P(x)=0\bmod p$. Its roots have infinite multiplicative order. With $d=\deg P$ and $H=\log M(P)$, one has $nH+d\log n\asymp\Delta$ with absolute comparison constants. More precisely, $nH+(\tfrac12-o(1))d\log n\le\Delta+o(\Delta)$.
- The same $P$ recovers the exact partition of all $2^n$ labeled binary words. Two sums agree at $x$ if and only if they agree at a complex root of $P$. This conclusion already holds, together with the degree and measure bounds, if $`\log B\ge(1+\epsilon)\log p\,\log\log n/\log n`$ for fixed $\epsilon>0$ and sufficiently large $p$ depending on $\epsilon$.
- For every fixed $\eta>0$ the number of eligible $x$ with $B\ge p^\eta$ is at most $\exp(O_\eta(n/\log n))=p^{o(1)}$. There can still be an individual multiplier of this kind at a prime.

## A direct estimate from the Fourier amplitudes

The centered phases $\theta_j\in[-1/2,1/2]$ of a counted character satisfy $\sum_{j<n}\theta_j^2\le R^2=2\log2/\pi^2$, by $\log\cos v\le-v^2/2$. Give each integer digit $a$ probability proportional to $\exp(-\pi a^2/g^2)$. Its Fourier transform at phase $\theta$ is nonnegative and at least $\exp(-\pi g^2\theta^2)$. In the Poisson formula pair the terms indexed by opposite integers and use $\cosh u\ge1$. At every prefix of length $1\le t\le n$, orthogonality bounds the probability of returning to zero modulo $p$ below by
```math
                       (B/p)\exp(-\pi g^2 R^2).
```

For comparison use the upper bound on this Gaussian return probability from the stable filtration of the index-$`p`$ lattice of words vanishing at $x$. At cutoff $w$, let $d_0$ be the covolume of the low sublattice and $k$ the rank of its orthogonal quotient. For $T\ge2$, $g=e^w\sqrt{2eT}$ and $K=(1-e^{-1/(2e)})^{-1}$, the upper bound is $d_0^{-1}(K e^{-w})^k\exp(2t e^{-T})$. For the untruncated estimate, Poisson summation on the low lattice bounds its dual mass by $\exp(2t e^{-T})$, and scaling the quotient bounds its normalized mass by $(Ke^{-w})^k$. Hence at every prefix
```math
                \log d_0+(w-\log K)k\le\Delta+E,
        \qquad E=\pi R^2g^2+2ne^{-T}.                                  \tag{1}
```
[Gaussian estimate on the two lattices](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

Choose $w>2\log p/n$. If some prefix has $k=0$, its low lattice has determinant $p$ and $\Delta\ge\log p-E$. Otherwise the last consecutive prefixes of equal high rank give a prefix of width $t$ with $n-t\le k<(\log p)/w$. Its low lattice consists of consecutive shifts of a primitive polynomial vanishing at $x$. Their determinant is at least the Mahler measure of that polynomial raised to $t-k$. The full determinant $p$ also includes the quotient determinant, which exceeds $e^{wk}$. Thus a marked irreducible factor $P$ has $d\le k$, $H<\log p/n<\log 2$, and (1) gives
```math
     nH+qd\le\Delta+E,\qquad q=w-\log K-2\log2,                        \tag{2}
```
provided $q>0$. Both extreme coefficients of this factor have absolute value one, since $x\ne0$ and $M(P)<2$. Its sign can therefore be chosen to make it monic. Any marking cyclotomic would have degree at least $\varphi(\mathop{\mathrm{ord}}_p x)$. The totient lower bound at this order cutoff gives $\varphi(\mathop{\mathrm{ord}}_p x)\ge(e^{-\gamma}/\log 2-o(1))n>n/2$, whereas $k<n/2$. [Consecutive-prefix argument and degree bound (3)](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure) · [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=25)

For the relative errors in the first conclusion, take $g^2=n/(\log n)^6$ and $T=6\log\log n$. Then $E=O(n/(\log n)^6)$ and $q=(\tfrac12-o(1))\log n$. In the polynomial case $d\ll n/\log n$, so Dobrowolski's lower bound, or its Louboutin refinement, applies uniformly. Bounded degrees have a fixed positive minimum. In the other case $\Delta\ge\log p-E$. In particular
```math
       \Delta\ \ge\ (9/4-o(1))\,n
             \left(\frac{\log\log n}{\log n}\right)^3,                 \tag{3}
```
so $E=o(\Delta)$ with these parameters. [Effective-degree lower bound and the Louboutin constant](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

## Recovering the entire binary partition

In the polynomial case let $P_0$ be the primitive polynomial that generates the low space at the two consecutive prefixes of equal high rank. Write $a=\deg P_0\le k$ and $l=t-k\ge n-2k$. The covolume $d_0$ equals the Euclidean volume of its first $l$ shifts as coefficient vectors. In particular $d_0\ge M(P_0)^l$ and $d_0 e^{wk}<p$. [The integral shift lattice and its covolume](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Let $\mathcal W$ consist of all nonzero differences of two width-$`n`$ binary words that vanish at $x$. Let $G$ be the primitive gcd of $P_0$ and all members of $\mathcal W$. At width $N=n+a-1$, begin with the $N-a$ shifts of $P_0$. Adjoin a maximal independent selection from the shifts $T^jW$, $0\le j<a$, $W\in\mathcal W$. The resulting rational span consists of **all** multiples of $G$ of degree below $N$. Indeed, modulo $P_0$ the indicated shifts span the ideal generated by the word differences, since the first $a$ powers span the quotient algebra. The initial shifts span the kernel of reduction in width $N$. At most $a$ additional vectors are needed.

The Euclidean length of each new vector is at most $\sqrt n$. For the shifts of $P_0$, the successive Gram–Schmidt lengths are nonincreasing: after shifting the preceding approximation by $T$ there is one more available vector to project off. Thus the mean log length through $N-a=n-1\ge l$ shifts is bounded by its mean through $l$ shifts. The Euclidean volume $V$ of the selected independent integer vectors satisfies
```math
              \log V\le(n/l)\log d_0+\tfrac a2\log n.                 \tag{3a}
```
The integer points in their rational span are precisely the integral multiples of $G$ within this width, by Gauss's lemma. If $G(x)\ne0$, evaluation maps this saturated lattice onto $\mathbb F_p$, whereas every selected vector evaluates to zero. The generated lattice therefore has index at least $p$ in its saturation. The saturation has covolume at least one, by Cauchy–Binet. It follows that **$`V<p`$ forces $G(x)=0$**. A marked irreducible factor $P$ of $G$ now divides every return in $\mathcal W$. Conversely $P\mid W$ implies $W(x)=0$. This proves equality of all binary fibers, including their multiplicities. The bounds (2) apply to this particular factor since $P\mid P_0$ and $d\le a\le k$.

For the stated count threshold take $g^2=n/\log n$ and $T=2\log\log n$ in (1). Then $E=O(n/\log n)$ and
```math
 w=\tfrac12\log n-(\tfrac12+o(1))\log\log n,\qquad
 k\le(2+o(1))\frac{\log p}{\log n}.
```
The full-lattice branch requires $\log B\le E$. In the other branch, $(n/l-1)\log d_0=O(k)$ since $l\ge n-2k$ and $d_0\le p$. Combining (3a) with (1) gives
```math
 \log V\le\Delta+E+\big(\tfrac12\log n-w+O(1)\big)k
       \le\Delta+(1+o(1))\log p\,\frac{\log\log n}{\log n}.
```
Thus $`\log B\ge(1+\epsilon)\log p\,\log\log n/\log n`$ implies $V<p$. For $\Delta\ge n/\sqrt{\log n}$ these parameters give $E=o(\Delta)$ as well. For smaller $\Delta$, the earlier choice $g^2=n/(\log n)^6$ gives (2) with $E=o(\Delta)$ and $k=O(n/\log n)$. In this range one can use any marked factor satisfying (2): the elementary bound $(n-1)H+d\log n=O(\Delta)<\log p$ on each nonzero word resultant already proves exactness.

## What a single frequency can force

For any fixed $0<c<\pi^2/32$, the existence of **one nonzero** additive character with $U_x(h)\ge e^{-c/n}$ suffices for exact preservation of every binary collision at a nontorsion unit at this prime. To see this, take $w=\tfrac12\log n+\log(4+\delta)$ with $\delta>0$ small enough that $\sqrt{2c}/\pi<1/(4+\delta)$. The centered phase vector of this character at every nonempty prefix belongs to the dual of the congruence lattice. Its length is at most $\sqrt{2c/n}/\pi<e^{-w}$ and its first coordinate is nonzero. A full-low prefix is therefore impossible, since the scaled dual $`e^w\Lambda^*`$ at such a prefix has shortest nonzero vector of length at least one. At the last equal pair, combine (3a) with $d_0<p e^{-wk}$:
```math
 \log V
 <\log p+k\left(\tfrac12\log n-w+
                         \frac{2\log p}{n-2k}\right)<\log p
```
for all sufficiently large $n$. Here $k=O(n/\log n)$ and $2\log p/(n-2k)=2\log2+o(1)$. The marked factor of $G$ consequently gives the entire partition as above. The count $B$ always includes the trivial character, which is why the single-character hypothesis explicitly requires $h\ne0$.

At the fixed amplitude $1/2$ there is also a polynomial threshold for finding a unit of measure below two and degree below $n/2$. For every fixed $\epsilon>0$, it suffices that $B\ge n^{64e\log 2/\pi+\epsilon}$. Take a fixed $w>2\log 2$ sufficiently close to $2\log2$ and $T=\log n$. In the full-low branch (1) gives $\log B\le (4e\log2/\pi)e^{2w}\log n+2$. This contradicts the assumed count. The polynomial branch gives $H<\log p/n$, $d<n/2$ and excludes torsion by the same totient argument. This last conclusion alone gives existence of a unit at $x$. Exact identification of all collisions at amplitude $1/2$ uses the stronger count bound above.

For a finite example separating the two amplitude hypotheses, take $p=509$, $x=415$ of order $127$, and $n=9$. At $h=44$ the centered phase numerators are $(44,-64,-92,-5,-39,103,-11,16,23)$. Their absolute cosine product exceeds $1/2$ since, for these numerators $z$, the rational lower bound $\prod_z(1-5z^2/509^2)$ exceeds $0.56$. Yet two binary differences vanishing at $x$ are
```math
    F=1+T^3+T^4,\qquad W=-1-T-T^2+T^3-T^5+T^6-T^7+T^8.
```
Their resultant is exactly $509$, so no complex number realizes both relations. This example concerns a single finite prime.

## The converse and the limiting exponent

For any marked nontorsion unit $\alpha$ of degree $d$ and log measure $H$, the number of width-$`n`$ sums at $\alpha$ with digits $0,\ldots,k$ is at most $(Ckn)^d e^{(n-1)H}$ for $k\ge1$ and absolute $C$. Indeed, scale each embedding by the reciprocal of $kn\max(1,|\sigma\alpha|)^{n-1}$. The points lie in a bounded cube in real dimension $d$. The nonzero integral norm of each nonzero difference separates its scaled real coordinates in maximum norm by at least $(\sqrt2 kn e^{(n-1)H/d})^{-1}$. Packing proves the claim. The reduction $x$ has at most the same number of distinct values. [Native norm packing](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)

Take $k=n$. Parseval and Cauchy–Schwarz give $\mathbb E_h U_x(h)^{2n}\ge1/|n S_n(x)|$, where $S_n(x)$ is the ordinary binary support. This reciprocal is at least $1/p$. Removing the amplitudes below $1/2$ subtracts at most $4^{-n}\le p^{-2}$. Consequently
```math
                  \Delta\le(n-1)H+d\log(Cn^2)+O(1/p).                 \tag{4}
```
Combining (2), (3), (4) and $\Delta\le\log p$ gives the pointwise comparison
```math
 \Delta\asymp\min\left\{n,\inf_{P(x)=0\bmod p}
             \big(n\log M(P)+(\deg P)\log n\big)\right\}
```
at every sufficiently large prime and every eligible multiplier, with absolute constants. The infimum runs over monic irreducible nontorsion unit polynomials and is infinite when the set is empty.

Let $`h_*=\inf_\alpha\log M(\alpha)`$ over nontorsion algebraic units. Then
```math
       \liminf_{p\to\infty}\ \min_{x\ {\rm eligible}}\frac{\Delta(p,x)}{n}
                    =h_*.                                             \tag{5}
```
Equation (2) gives the lower bound on every prime, including the full-lattice branch since $`h_*<\log2`$ by the golden ratio. For the upper bound fix any unit with $H$ arbitrarily close to $`h_*`$. Primes splitting completely in its fixed normal closure have positive density. In each large dyad $[X,2X]$, exclude the primes dividing any of the nonzero norms of $\alpha^j-1$ for $1\le j\le(\log_2(2X))^2$. The log of their product is $O_\alpha((\log X)^4)$, leaving a positive proportion of the dyad with eligible reductions. Apply (4) at their fixed degree. This proves (5) even after excluding an arbitrary relative-density-zero set of primes. Positivity of (5) is the unresolved uniform gap.

## How many multipliers can have large amplitudes

Repeating each binary position $Q$ times gives a proof using just the support of bounded-digit sums. The support of the repeated list is $Q S_n(x)$ and its Fourier intensity is $U_x(h)^{2Q}$. The support–frequency inequality for a list of length $Qn$, used at loss $Q\log4$, gives the finite-group bound
```math
                    \log |Q S_n(x)|\le\Delta+Q\sqrt{n\log4}.           \tag{6}
```
[Support–frequency inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#individual-frequencies-and-every-prescribed-nonzero-product)

Set $Q=\lfloor\sqrt n/(\log n)^6\rfloor$. Its logarithm is $(\tfrac12+o(1))\log n$ and the error in (6) is $o(n)$. Thus for each fixed $0<\delta<\log\vartheta$, where $\vartheta$ is the real root of $T^3-T-1$, the count of eligible multipliers with $\Delta\le\delta n$ is at most
```math
                \exp\left[(\delta^2/4+o(1))\,n/\log n\right].         \tag{7}
```
Indeed the bounded-measure polynomial count applied to (2) bounds $dH$ by $(\delta^2/2+o(1))n/\log n$ using the arithmetic–geometric mean inequality. Below the plastic number the log count of normalized degree-$`d`$ polynomials at a fixed log-measure cap $v$ is at most $(v/2+o(1))d$. Partition $H$ into fixed small intervals, count at their upper endpoints, and then send the mesh to zero. Counting each polynomial's at most $d$ modular roots adds $O(\log n)$ to the exponent. The estimate with $v$ in place of $v/2$ at higher measure caps gives $\exp(O_\eta(n/\log n))$ whenever $B\ge p^\eta$, $0<\eta<1$. One can equally apply the growing-digit count directly to (6). The remaining problem is to bound the largest $B$ over these individual multipliers by $p^{1-c}$ with some absolute $c>0$. [Polynomial count in the growing-digit problem](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#counting-the-polynomials-and-their-marked-roots) · [Dubickas and Konyagin, theorem on p. 327](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)
