# A finite half-rate threshold in factorial dimension

For $j\ge3$ put $D=j!$, $a=D\lceil\ln D\rceil$, $n=2^a$ and $B=3^a$. In the dyad $2^{n-1}<p<2^n$ keep all prime and multiplier pairs $(p,x)$ satisfying these finite tests in $\mathbb F_p$.

- The multiplicative order of $x$ is at least $n$.
- Two distinct binary words on $1,x,\ldots,x^{a-1}$ have equal sum.
- On the first $D$ sites all words with digits in $`\{0,\ldots,B\}`$ have distinct sums. On the first $D+1$ sites two such words have equal sum.

Write $Y_a(x)$ for the number of distinct binary sums, $e_p(t)=\exp(2\pi i t/p)$ and
```math
 F_a(x)=\frac1p\#\left\{v\in\mathbb F_p:
                      \left|\sum_{i=0}^{a-1}e_p(vx^i)\right|\ge a-1\right\}.
```
Even the boundary test compares real algebraic numbers after squaring the absolute value. Write $H_0$ for the infimum of the logarithmic Mahler measures of nontorsion algebraic units, and $`s_*`$ for the infimum of $m^{-1}\ln Y_m(\beta)$ over those units and all $m\ge1$. The retained set is nonempty for all sufficiently large $j$. Its two minima satisfy
```math
 \lim_{j\to\infty}\min_{p,x}\frac{-\ln F_a(x)}a=\frac12+H_0,
 \qquad
 \lim_{j\to\infty}\min_{p,x}\frac{\ln Y_a(x)}a=s_* .                   \tag{1}
```
Consequently a fixed positive surplus above $1/2$ for the first minimum on any unbounded subsequence would prove the uniform measure gap. Merely exceeding $1/2$ at each individual width already follows unconditionally for all sufficiently large $j$.

## The digit test and the lower bounds

A signed return produces a marked nontorsion unit $\alpha$ of degree $d<a$ and logarithmic measure $H\le\tfrac12\ln a$. Its binary equalities lift exactly from $x$. This follows from the norm bound for signed words and the exclusion of a cyclotomic factor by the order test. Every word difference in the two large-alphabet tests has degree at most $D$ and coefficient absolute values at most $B$. If its value at $\alpha$ is nonzero, its absolute norm is at most $((D+1)B)^d e^{D H}<p$ for all sufficiently large $j$, since its logarithm is $O(a^2)$. Thus these tests lift too. The coefficients of the monic minimal polynomial of $\alpha$ have absolute values at most $2^d e^H<B$. It follows that the two tests together say precisely $d=D$: the first $d$ powers are linearly independent, and the polynomial itself is the difference of two allowed words on the first $d+1$ sites. [Signed-return lift](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

The degree bound $F_a(x)\le(C/\sqrt a)^D$ therefore gives
```math
 \frac{-\ln F_a(x)}a\ge\frac{D}{2a}\ln a-O(D/a)
 =\frac12+\frac{\ln\ln D}{2\ln D}-O(1/\ln D).
```
Equivalently, the negative logarithm exceeds $a/2+(D/2)\ln\ln D-O(D)$ on every retained pair. The additive surplus tends to infinity. The remaining question requires a surplus proportional to $a$. The combined degree and measure bound with any $0<\epsilon<1$ improves the lower limit to $1/2+(1-\epsilon)H_0$, since $H\ge H_0$, $D/a\to0$ and $H_0<\ln2$ (use the golden ratio). Let $\epsilon\downarrow0$. Exact binary lifting gives $`\ln Y_a(x)/a\ge s_*`$ at every retained pair. [Degree and measure bounds, equations (1)–(2)](how-degree-changes-the-outer-annulus-on-one-list-and-its-strides.md)

## Attaining the bounds in each prescribed dyad

There are fixed nontorsion base units $\beta$ arbitrarily close to each respective infimum for which $Q(T^h)$ is irreducible for every $h\ge1$, where $Q$ is the minimal polynomial of $\beta$. For the measure this follows from the unit normalization by Capelli's criterion. For the binary rate $s(\beta)=\lim_m m^{-1}\ln Y_m(\beta)=\inf_m m^{-1}\ln Y_m(\beta)$ by subadditivity. The same normalization preserves or lowers this rate. Extracting a root $w^r=z$ gives $s(w)\le s(z)$ by splitting positions among $r$ residue classes. Collapsing an irreducible substitution $P(T^r)$ preserves the rate because the $r$ rows are independent over the field of the powered unit. These cover all normalization steps, including the fourth-root step. [Terminating normalization and Capelli's criterion](the-limiting-weighted-fraction-at-any-one-sublinear-exponent-gcd.md#choosing-one-polynomial-permitting-every-substitution)

Fix one such base, of degree $d_0$. Eventually $d_0\mid j!$. Put $h=D/d_0$ and $m=a/h=d_0\lceil\ln D\rceil$. A root $\gamma$ of $Q(T^h)$ has degree $D$ and the same logarithmic measure as $\beta$. At every sufficiently large prescribed dyad, let $X=2^{n-1}$. The field $K=\mathbb Q(\gamma)$ has $\ln|\Delta_K|+D\ln(2D)=O_Q(D\ln(2D))=o(\ln X)$ by the Vandermonde discriminant upper bound. The effective degree-one prime estimate gives $X^{1-o(1)}$ rational primes in $(X,2X)$ with a scalar reduction of $\gamma$. Primes at which a reduction has order below $n$ divide the product of the absolute norms of $\gamma^i-1$ for $1\le i\le n$. Its log is $O_Q(nD+n^2)$, negligible compared with the number of available primes. Thus each dyad supplies an eligible mark. This degree-one count applies to the growing field itself. [Uniform degree-one count, including an exceptional zero](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions) · [Thorner and Zaman, Theorem 1.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=3)

For the measure minimum choose $H(\beta)<\ln2$. Counting binary endpoints in the archimedean embedding boxes gives $s(\beta)\le H(\beta)$, so some fixed row has a signed return. For the binary minimum choose $s(\beta)<\ln2$, possible by the same golden-ratio bound; again a fixed row has a return. Substitution $T\mapsto T^h$ fits this return on the first $a$ sites for all sufficiently large $j$. The digit tests pass by degree and the preceding norm bounds. At this mark the $h$ rows have independent native readings of common length $m$, and the row annulus formula gives
```math
 \frac{\ln Y_a(x)}a=\frac{\ln Y_m(\beta)}m\longrightarrow s(\beta),
 \qquad
 \frac{-\ln F_a(x)}a
   =H(\beta)+\frac{D\ln h}{2a}+o_Q(1)
   \longrightarrow H(\beta)+\frac12 .
```
Taking the fixed bases arbitrarily close to the respective infima proves (1). If $H_0=0$, bases with $H(\beta)\to0$ have $s(\beta)\to0$, and the same pairs realize binary rates tending to zero and annulus rates tending to $1/2$ by taking a diagonal sequence. Whether there is an absolute positive surplus remains open. [Growing-row annulus and exact binary product](the-critical-annulus-when-the-exponent-gcd-and-the-row-length-both-grow.md)

At $j=3$ one retained pair occurs at the actual 4096-bit prime $p=40093\cdot2^{4080}+1$. The congruence $3^{(p-1)/2}=-1\bmod p$ certifies primality: every prime divisor must be $1\bmod 2^{4080}$, hence exceeds $\sqrt p$. Here $p=2\bmod3$ and $p=4\bmod5$. Choose a root $y$ of $T^2-T-1$ and its unique cube root $x$ in $\mathbb F_p$. The polynomial $T^6-T^3-1$ is irreducible: its reduction modulo two is $T^6+T^3+1=\Phi_9(T)$, irreducible since two has order six modulo nine. A native root $\gamma$ has measure $\varphi=(1+\sqrt5)/2$. For $1\le i\le4096$, $|N(\gamma^i-1)|\le2^6\varphi^{4096}<p$, so the order exceeds $4096$. The first six $B$-ary digits distinguish all words by the norm bound $(6B)^6\varphi^5<p$, and the seventh admits the defining relation. The twelve sites give $12^3=1728$ binary sums out of $4096$ words. Indeed the four-site row $1,\varphi,1+\varphi,1+2\varphi$ has twelve distinct sums, the three rows are independent, and $12^6\varphi^{11}<p$ preserves their distinctions.
