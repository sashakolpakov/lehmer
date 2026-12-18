# A small dual frequency lifts the Gaussian count down to the uniform scale

Take $n=\lceil\log_2 p\rceil$ at an odd prime and a multiplier $x$ of order at least $n$. Put $B=p^{1/L}$, where $24\le L$ and $B\ge n^{40}$. Give independent digits $Z_i\in\mathbb Z$ weights proportional to $\exp(-\pi Z_i^2/B^2)$. Write $G_j$ for the probability that $\sum_{i<j}Z_i x^i=0$ modulo $p$, and $A_n$ for the probability of this return together with $\sum_{i<n}Z_i=0$ over the integers. Let $R=\lceil nB\rceil$.

**Theorem.** At every sufficiently large prime, if $pG_n\ge n^{30L}$, there is a primitive monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, degree $d\le\lceil2L\rceil$, and $1<M(P)<2$. Throughout width $n$, an integer polynomial with coefficients in $[-R,R]$ vanishes at $x$ exactly when it is divisible by $P$. In particular the partition of ordinary subsets by their sum is exactly the partition at a complex root of $P$. For the two equations defining $A_n$ the common divisor is $(T-1)P$. The exponents satisfy

~~~math
 \begin{aligned}
 -\ln G_n&=d\ln B+n\ln M(P)+O(L\ln n),
 \\ -\ln A_n&=(d+1)\ln B+n\ln M(P)+O(L\ln n).
 \end{aligned}
~~~

If $L=o(n/\ln n)$ this gate permits every fixed exponent $a<1$ in $G_n\ge p^{-a}$, and the errors divided by $\ln p$ tend to zero. At fixed $L$ the gate is only a polynomial factor in $n$ above $1/p$. No exceptional set of primes is used. A hypothesis on $A_n$ in place of $G_n$ suffices by inclusion. The earlier $p^{-1/3}$ result also gives covariance information at smaller degrees. [Earlier full-width estimate and definitions](a-full-width-gaussian-count-that-selects-reciprocal-units-at-every-prime.md)

## From Fourier mass to one small integral sequence

Use centered integer representatives $[a]_p$ in $(-p/2,p/2)$, and set $h_j(t)=[tx^j]_p$. Poisson summation on one digit gives the characteristic function at $\xi$ as the sum of $\exp(-\pi B^2(k-\xi)^2)$ over all integers $k$, divided by the same sum at zero. It is nonnegative, at most one, and at most $`3\exp(-\pi B^2\|\xi\|_{\mathbb R/\mathbb Z}^2)`$ for large $B$. Fourier inversion represents $pG_n$ as a sum over $t$ of products of these factors. The total from residues with some $|h_j(t)|>p\sqrt n/B$ is at most $3p e^{-\pi n}=o(1)$. All other summands are at most one. Thus there are at least $pG_n-o(1)$ distinct small vectors $h(t)$ in this box.

Set $m=\lceil2L\rceil$ and $K=\lfloor B/n^4\rfloor$. Pigeonholing polynomials with coefficients in $[0,K]$ at $m+1$ sites yields a nonzero modular relation, since $(K+1)^{m+1}>p$ by $B\ge n^{40}$. Trim its zero end coefficients to obtain $f$ with nonzero ends and degree $e\le m$. Then $f(x)=0$ and $e\ge1$ since $K<p$. For each previously counted small vector, and every shift fitting $f$ in the window, the corresponding integer convolution is divisible by $p$ and has absolute value at most $(m+1)Kp\sqrt n/B<p$. Consequently every small vector satisfies the same rational recurrence at every fitting shift. These vectors lie in a real subspace of dimension $e$, since the first $e$ entries determine the rest by the nonzero leading coefficient of $f$.

In that subspace a max-norm ball of radius $p\sqrt n/B$ contains at most $(1+8n^{5/2})^e$ points mutually separated by more than $p/(4n^2B)$. This follows by packing disjoint balls of half the separation. Since $e\le\lceil2L\rceil$, this bound is less than $n^{8L}$ for large $n$. The gate supplies two of the small vectors with difference $h=(h_0,\ldots,h_{n-1})$ in the ball of radius $p/(4n^2B)$. This difference satisfies all the same recurrences, and $h_j\equiv t x^j\bmod p$ for a single nonzero difference $t$ of two residues. In particular $h_0\ne0\bmod p$.

## A common divisor at almost full width

Extend $h$ to a bilateral rational sequence by $f$. Its nonzero end coefficients determine the extension uniquely in both directions. In the rational polynomial ring the annihilator ideal of this sequence under the shift has a monic generator. Clear its denominators and divide out its content to obtain a primitive integral polynomial $\chi$. It divides $f$ over the rationals and $\deg\chi\le e$. Since $\sum_i\chi_i h_i=0$ and $h_0\equiv t\ne0\bmod p$, we have $\chi(x)=0\bmod p$. This holds even if the leading coefficient of $\chi$ vanishes modulo $p$. Primitivity supplies an irreducible integer factor $P$ with $P(x)=0$, normalized to positive leading coefficient.

Put $w=n-m$. Every width-$`w`$ relation $D$ at $x$ in the box $[-R,R]$ annihilates the sequence $h$. Indeed each fitting convolution is an integer divisible by $p$ of absolute value at most $`nR\,p/(4n^2B)<p`$. There are at least $m+1$ consecutive such zero outputs. The output sequence obeys $f$, since convolution commutes with the shift. Its $e$ consecutive zeros force it to vanish in both directions. Thus $\chi\mid D$ over the rationals and $P\mid D$ integrally by Gauss's lemma. Every integral multiple of $P$ vanishes at $x$. These two implications give equality of the modular partition and the $P$ partition on the difference box at width $w$.

## Extending the algebraic description to the last site

Write $d=\deg P$ and $u=M(P)$. Outside the box, the total digit probability is $O(e^{-cn^2})$. Fourier positivity gives $G_w\ge G_n$. The normalized Gaussian probability of divisibility by $P$ at width $w$ is at most $B^{-d}(1/B+1/u)^{w-d}$. For the first $d$ sites the only multiple is zero. At each later site slice by the last cofactor coefficient. The perpendicular distance of the last shift from the others is at least $u$ by Jensen and Parseval, including nonmonic $P$. Poisson summation on the previous span makes its centered Gaussian translate largest. Each normalized ratio is therefore at most $\vartheta_{B/u}/\vartheta_B\le 1/B+1/u$, where $\vartheta_s=\sum_k e^{-\pi k^2/s^2}$. [Gaussian slice estimate](the-self-dual-theta-ratio-at-the-full-binary-width.md#the-support-of-the-ordinary-binary-word)

Since $w-d\ge n-2m=(1-o(1))n$ and $G_n\ge1/p$, this first estimate gives $u<3$ eventually. Applying Poisson summation at $B/u$ now gives the sharper ratio $u^{-1}(1+O(e^{-cB^2}))$. Combining the bounds gives

~~~math
 d\ln B+(w-d)\ln u\ \le -\ln G_n+o(1)
                 \ \le\ln p-30L\ln n+o(1).                              \tag{1}
~~~

If $u\ge2$, the left side is at least $(n-2m)\ln2\ge \ln p-2m\ln2$, which contradicts (1). The integral nonzero end coefficients are bounded by $u<2$, making $P$ monic with unit constant coefficient. It cannot be cyclotomic. Indeed an order $s$ with $\varphi(s)=d$ satisfies $s\le2d^2$ by prime-power factorization. Listing its prime divisors in increasing order also gives $s/\varphi(s)\le1+\log_2s$, by bounding the $`i`$th prime below by $i+1$ and telescoping. Thus $s\le d(1+2\log_2 n)<n$ for large $n$ since $d\le2L+1\le 1+2\ln p/(40\ln n)$. This contradicts the order at the mark. Kronecker's theorem gives $u>1$.

For any integer polynomial $D$ through width $n$ in the box,
$|\mathrm{Res}(P,D)|\le(nR)^d u^{n-1}$. The log bound is at most the left side of (1) plus $d\ln(2n^2)+(m+d)\ln3$, which is smaller than $\ln p$ by (1). A modular relation makes this resultant divisible by $p$ and hence zero. This proves full-width divisibility.

For the exponent of $G_n$, the slice bound uses $d$ and $u$ through width $n$. In the other direction the zero term from Poisson summation on the shift lattice gives a normalized probability of at least $(1-o(1))B^{-d}n^{-d/2}u^{-(n-1)}$, by the squarefree determinant upper bound. For $A_n$ use $(T-1)P$ of degree $d+1$ and the same measure $u$. Its lower bound in particular exceeds $e^{-Cn}$ so the tail outside the box has negligible relative effect. These estimates give both stated exponents without needing the least singular value of the shift matrix. [Determinant proof](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Ordinary growth from one character and a reversal

Write $Y_n$ for the number of ordinary subset sums and $\theta=1.324717\ldots$ for the real root of $T^3-T-1$. Set $v=\sqrt{1-\theta^{-2}}$ and $`I_\theta=v\,\mathrm{arctanh}(v)-\ln\theta`$. Call a width-$`\ell`$ signed difference $D$ a reversal witness if it vanishes at $x$ but $T^{\ell-1}D(1/T)$ does not. Initial or terminal zero sites are allowed. The following tests use a single nonzero residue $t$ at the same prime and multiplier.

If $`\sum_{j<n}\|t x^j/p\|_{\mathbb R/\mathbb Z}<1`$ and there is a reversal witness of width $\ell$, then

~~~math
 \ln Y_n\ \ge\ \min\{(n-\ell)\ln2,\ n I_\theta\ln2/(I_\theta+\ln2)\}.
~~~

If $`\max_{j<n}\|t x^j/p\|_{\mathbb R/\mathbb Z}\le n^{-3}`$, a reversal witness at any width through $n$ gives $\ln Y_n\ge (I_\theta-o(1))n$ at every sufficiently large prime. The error is uniform. Equivalently $Y_n\le e^{cn}$ for any fixed $c<I_\theta$ forces all ordinary collisions through width $n$ to survive reversal at such a mark.

For the first test put $m$ equal to the least degree of a nonzero signed relation at $x$, using $m=n$ when there is none. Then $m\ln2\le\ln Y_n$ since the first $m$ sites are dissociated. If $m>n-\ell$ this already proves the bound. Otherwise use the minimal signed relation as recurrence $f$. The centered sequence $`h_j=[tx^j]_p`$ has $\sum_j|h_j|<p$. Every fitting convolution with a signed relation is therefore exactly zero. Both ends of $f$ are nonzero by minimality. The same bilateral extension argument shows that every signed relation of width at most $n-m$ is divisible by a common irreducible factor $P$ marked at $x$, and all multiples of $P$ return. The polynomial $P$ is a unit polynomial because it divides $f$, whose nonzero end coefficients are units. If it were reciprocal up to sign, reversing the witness would preserve divisibility. Hence it is nonreciprocal, and Smyth gives $M(P)\ge\theta$. At a root of this polynomial the log support at width $w$ is at least $w I_\theta$ by the finite binary atom bound. At $w=n-m$ the native and modular supports agree. Thus $\ln Y_n\ge(n-m)I_\theta$ and the first assertion follows using $m\ln2\le\ln Y_n$. [Smyth's lower bound](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7) · [Finite binary atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the second test take $m=\lceil\ln p/(2\ln n)\rceil$. Pigeonhole polynomials with coefficients from $0$ through $n^2$ on $m+1$ sites and trim a nonzero difference to obtain $f$. Every fitting convolution of $f$ with $h$ has absolute value at most $(m+1)n^2p/n^3<p$. Every signed relation also annihilates $h$ wherever the convolution fits. The same reasoning gives a marked irreducible $P$ of degree $d\le m$ which describes exactly the signed returns through width $w=n-m$. If those sites have no nonzero signed return then $Y_n\ge2^w$ already. Otherwise $P$ divides a nonzero signed relation, so its end coefficients are units. Suppose along some sequence $\ln Y_n/n\le I_\theta-\epsilon$ with a fixed $\epsilon>0$. The native finite binary atom bound at $w=n-o(n)$ then implies $M(P)<\theta$ eventually, since the lower bound as a function of $\ln M(P)$ is nondecreasing. Thus $P$ is reciprocal up to sign, including the cyclotomic case. For any signed polynomial $D$ through the full width,

~~~math
 \ln|\mathrm{Res}(P,D)|\ \le d\ln n+(n-1)\ln\theta<\ln p
~~~

when the resultant is nonzero. Here $d\ln n\le(\ln p)/2+\ln n$ and $\ln\theta<(\ln2)/2$. Hence $P$ describes all ordinary returns through width $n$, and none can be a reversal witness. This contradiction proves the uniform lower asymptotic. These conditions leave open the ordinary growth bound for general multipliers.

### The native nonreciprocal rate for a dense witness

Let $K_n$ be the inverse collision probability of two independent fair binary words at $x$. Let $s_{\rm nr}$ be the infimum, over nontorsion nonreciprocal units, of the limiting base-two log support per site. It satisfies $0.40361289\le s_{\rm nr}\le\log_2\theta$. A native nonreciprocal unit has $\log_2 K_j>0.40361289j$ at every width. For support its finite-width rate is at least the asymptotic one by submultiplicativity. [Nonreciprocal collision estimate](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md) · [All-prime bound for short witnesses and definition of the support rate](../2026-12-17/short-failures-of-digit-reversal-force-growth-at-every-prime.md)

Take either $(Z,c)=(Y_n,s_{\rm nr})$ or $(Z,c)=(K_n,0.40361289)$. In the total-distance test one may replace $Y_n$ by $Z$ and $I_\theta$ by $c\ln2$. Indeed inverse collision probability increases under convolution, the first $m$ dissociated bits have inverse probability $2^m$, and all fiber sizes agree with the native ones at the tested prefix.

For any fixed $\beta>1$, if the maximum distance of a nonzero character is at most $n^{-1-\beta}$ and a reversal witness occurs anywhere in the ordinary word, then

~~~math
 \frac{\ln Z}{n}\ge\min\{c\ln2,\ I((1-1/\beta)\ln2)\}-o(1),\qquad
 I(s)=\sqrt{1-e^{-2s}}\,\mathrm{arctanh}\sqrt{1-e^{-2s}}-s .
~~~

Use the preceding proof with $m=\lceil\ln p/\ln(\lfloor n^\beta\rfloor+1)\rceil$ and a recurrence of height at most $\lfloor n^\beta\rfloor$, found by the same pigeonhole argument. The convolution bound is still less than $p$. If the marked unit is nonreciprocal the prefix already gives $\ln Z\ge(n-m)c\ln2$. In the other case suppose the rate is below $I((1-1/\beta)\ln2)$ by a fixed margin. For a nontorsion mark the largest-atom bound gives $\ln M(P)\le(1-1/\beta)\ln2-\epsilon'$ for some $\epsilon'>0$, since $I$ is strictly increasing and the inverse of the largest atom bounds $K_{n-m}$ below. For a torsion mark the same strict height bound is immediate. Now $d\ln n\le (\ln p)/\beta+O(\ln n)$, and the resultant bound forces reciprocity at full width. This contradicts the witness.

In particular $\beta=3$ gives $Y_n\ge p^{s_{\rm nr}-o(1)}$ and $K_n\ge p^{0.40361289-o(1)}$, without restricting the span or number of differing bits of the witness. Indeed $I((2/3)\ln2)>\ln\theta$, as follows directly from $I(s)\ge (1-e^{-2s})/2$ and $\theta<4/3$. A uniform rate for all multipliers would require control also where the character or reversal hypothesis fails.
