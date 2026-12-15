# What a large Fibonacci coefficient forces at one prime

For a prime $`p`$, take $`m`$ positions labelled $`1,y,\ldots,y^{m-1}`$ in the additive group of the prime field. Give equal weights to the $`F_{m+2}`$ binary words with no consecutive ones, with $`F_0=0`$ and $`F_1=1`$. If their largest endpoint multiplicity is $`C_m`$, put $`u=m^{-1}\ln(F_{m+2}/C_m)`$. Fix positive constants $`c_0,c_1,\kappa_0`$ and assume
```math
 c_0\ln p\le m\le c_1\ln p,\qquad q=\mathop{\mathrm{ord}}_p(y)\ge\kappa_0 m.
```
At every sufficiently large prime, if $`u`$ is sufficiently small, there is a nontorsion algebraic unit $`\alpha`$ whose minimal polynomial vanishes at $`y\bmod p`$. Write $`H=\ln M(\alpha)`$ for its logarithmic Mahler measure and $`d`$ for its degree. Uniformly as $`u\to0`$,
```math
 H\le u+O(e^{-c/u}),\qquad
 d\le (2+o(1))\frac{mu}{\ln(1/u)},\qquad
 qu\ge (1-o(1))\ln p.                                                 \tag{1}
```
The constants may depend on the three fixed parameters. In particular the original prime recurrence, with $`y=-x`$ and $`m=2\lfloor(\lfloor\log_2p\rfloor+1)/2\rfloor-3`$, satisfies the following bound at **every** prime as $`p\to\infty`$ when $`\mathop{\mathrm{ord}}_p(x)\ge\kappa_0m`$:
```math
 C_m\le F_{m+2}\exp\!\left[-(9/4-o(1))m
                    \left(\frac{\ln\ln m}{\ln m}\right)^3\right].   \tag{2}
```
Indeed the order of $`-x`$ is at least half the order of $`x`$. The coefficient in (2) is the leading constant in the available degree bound for Mahler measure. Whether the exponent per site stays above a positive absolute constant at all eligible orders remains open. [The prime recurrence and its relation to unrestricted growth](the-largest-fibonacci-coefficient-in-a-cyclic-subset-sum.md#a-largest-coefficient-test-in-the-prime-group)

## A six-mask comparison with independent fair bits

For a deterministic mask $`J`$, let $`E(J)`$ be minus the logarithm of the largest endpoint probability for independent fair bits on $`J`$. On any geometric list as above, at **every** width,
```math
                         E([0,m))\le 6mu.                                \tag{3}
```
In fact the same proof works when consecutive labels are obtained by applying an automorphism of any abelian group. Shifting a mask preserves its endpoint probabilities. There is also a comparison in both directions for arbitrary labels. [Largest fibers and Shannon entropy for any abelian group](path-and-fair-subset-sums-have-comparable-largest-fibers.md)

Let $`\mathcal F`$ be a largest fiber of uniform path words, with probability $`A=e^{-mu}`$, and sample a word $`I`$ conditioned on $`\mathcal F`$. Call a site available if neither of its neighbors is occupied. For each parity $`S`$ let $`J_S`$ be the available sites in that parity; this mask depends only on the occupations outside $`S`$. Under the original unconditioned law, given those outside occupations $`O`$, the bits on $`J_S`$ are independent and fair and the other bits in $`S`$ are forced zero. Therefore $`\Pr(\mathcal F\mid O)\le e^{-E(J_S)}`$. The outside law under conditioning has density $`\Pr(\mathcal F\mid O)/A`$ with respect to its original law. Nonnegativity of relative entropy gives
```math
 \mathbb E[ E(J_S)\mid\mathcal F]
 \le\mathbb E[-\ln\Pr(\mathcal F\mid O)\mid\mathcal F]\le -\ln A .
```
Every unavailable site is adjacent to an occupied site, and every occupied site is available. Thus the two masks and their shifts by each of $`+1,-1`$ cover the path. Trim these six masks to the path and assign each site to one mask containing it. Removing sites decreases $`E`$, by independent convolution. For disjoint masks $`E`$ of their union is at most the sum of their exponents: the independent component sums can simultaneously take their modal values. Consequently $`E([0,m))\le3\sum_S E(J_S)`$ for every realization. Averaging proves (3).

## The lift and the degree cost

Apply the observed-atom lattice lift to the unrestricted bits at the same mark. Put $`E=E([0,m))`$ and $`w=(\ln2)\ln p/(8E)`$. By (3), $`w\gg1/u`$. The proof of the lift uses bounded upper and lower ratios of width to $`\ln p`$, so its constants can be taken uniformly on the stated interval. It gives one marked unit with $`H\ll E/m`$ and $`d\ll E/\ln(2+m/E)`$. A cyclotomic unit is excluded at sufficiently small $`u`$ because its order is a multiple of $`q\ge\kappa_0m`$ and its native fair-bit exponent is then $`\gg_{\kappa_0}m`$, whereas the lift bounds that exponent by $`2E`$. [Lattice construction, projected points and exclusion of torsion](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

In every modular fiber of binary words there are at most $`\exp(m\epsilon)`$ native endpoints, with $`\epsilon=K(1+w)e^{-2w}=O(e^{-c/u})`$ for an absolute $`K`$. This is the count of projected lattice points in the lifting proof; each determines the native endpoint. Restrict the same partition to the path words. If their native peak is $`A_\alpha`$, then $`e^{-mu}\le e^{m\epsilon}A_\alpha`$. The native path inequality gives $`-m^{-1}\ln A_\alpha\ge H(1-Ce^{-c'/H})`$, with absolute positive constants. Since $`H\ll u`$, this proves the height bound in (1). [Native path estimate (2)](the-largest-fibonacci-coefficient-in-a-cyclic-subset-sum.md#the-native-multiplicity-estimate)

For the leading degree term, the native path Fourier transform has modulus at most $`\exp(-\sum_{i<m}\|t_i\|^2/3)`$ at phases $`t_i`$, with distance to the nearest integer. Split off $`k=\lfloor m/d\rfloor`$ disjoint full blocks of $`d`$ consecutive powers. Each is linearly independent over the rationals, so its character coordinates under Haar measure are independent uniform circle coordinates. Hölder's inequality bounds the integral by
```math
 A_\alpha\le\left(\int_{-1/2}^{1/2}e^{-k t^2/3}\,dt\right)^d
                \le (\sqrt{3\pi/k})^d .
```
Here Fourier inversion bounds the peak by the integral of the majorant. We already have $`d/m\ll u`$, so $`\ln k\ge\ln(1/u)-O(1)`$. It follows that $`m(u+\epsilon)\ge(d/2)(\ln(1/u)-O(1))`$. This proves the degree bound. Finally $`\alpha^q-1\ne0`$ reduces to zero, so $`p`$ divides its nonzero norm, whose magnitude is at most $`2^d e^{qH}`$. Since $`d=o(\ln p)`$ and $`H\le(1+o(1))u`$, the order bound follows. The same norm argument gives $`\ln p\le d\ln\lVert G\rVert_1+(\deg G)H`$ for every modular relation $`G(y)=0`$ with $`G(\alpha)\ne0`$.

To obtain (2) consider any sequence on which $`u\to0`$; sequences bounded away from zero already exceed its right-hand exponent per site. The degrees tend to infinity by finiteness of bounded-degree units of bounded measure. Louboutin's refinement of Dobrowolski gives $`H\ge(9/4-o(1))(\ln\ln d/\ln d)^3`$. The ratio decreases for large $`d`$ and $`d\le m`$. Substituting (1) proves (2). [Louboutin's bound as reported by Langevin, p. 53](https://www.imo.universite-paris-saclay.fr/~biblio/numerisation/docs/39_SEMINAIRE/pdf/39_SEMINAIRE.pdf#page=58)

## The rank term when the measure nearly equals the observed exponent

The height and degree lower bounds can also be retained together. Put $`D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}`$. For an integer $`r\ge1`$ take $`\sigma^2=r/(6\pi^2)`$. The progression estimate with rank retained, applied to the path Fourier majorant, gives
```math
 u+\epsilon\ge\frac1r\ln\frac{D_\sigma}{D_{\sigma e^{-rH}}}
             +\min(d/m,1/r)\ln D_{\sigma e^{-rH}}.
```
Indeed the modulus bound on a progression after Hölder is $`\exp[-(r/3)\sum_i\|t_i\|^2]`$. The discrete Gaussian characteristic function majorizes each factor for $`2\pi^2\sigma^2=r/3`$. On the consecutive full mask the summed ranks of the progressions, after dividing by the Hölder exponent, equal $`\min(d,m/r)`$, including when the degree drops on taking powers. [Full proof of the rank and Gaussian integral estimate, equation (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Take $`r`$ nearest to $`1/(2H)`$. Poisson summation gives $`D_s=\sqrt{2\pi}s(1+O(e^{-2\pi^2s^2}))`$ for large $`s`$. The first term is at least $`H-O(H e^{-c'/H})`$ and the final logarithm is at least $`\frac12\ln(c'/H)`$ for an absolute $`c'>0`$ chosen small enough. Using $`1/r\ge H`$, $`H\ll u`$ and the projected-point estimate gives
```math
 u\ge H+\tfrac12\min(d/m,H)\ln(c'/H)-O(e^{-c/u}).                    \tag{4}
```
In particular if $`H/u\to1`$ then $`d=o(mu/\ln(1/u))`$. The alternative $`d/m\ge H`$ in (4) would contribute more than $`u`$ on its own.

## The exact arithmetic constant in the logarithmic prime recurrence

Put $`f(t)=(\ln t/\ln\ln t)^3`$ for large $`t`$ and define the extended real number
```math
 \mathcal D=\liminf_{\deg\beta\to\infty} f(\deg\beta)\ln M(\beta),
```
over nontorsion algebraic units. At the original even-width convention above, let $`S_m^{\rm path}(-x)`$ be the support of the path words and $`u(p,-x)`$ their observed exponent. Minimize over multipliers $`x`$ of order at least $`(\log_2p)\log_2\log_2\log_2p`$, as in the published prime-field theorem. Both equalities below also hold when the minimum is over all $`x`$ of order at least $`\kappa_0m`$. [Breuillard and Varjú, *On the Lehmer conjecture and counting in finite fields*](https://doi.org/10.19086/da.8306)
```math
 \liminf_{p\to\infty}f(m)\min_x u(p,-x)
  =\liminf_{p\to\infty}\frac{f(m)}m\min_x\ln|S_m^{\rm path}(-x)|
  =\mathcal D .                                                         \tag{5}
```
For the lower bound, only sequences with bounded $`f(m)u`$ need consideration. They have $`u\to0`$, $`d\to\infty`$ and $`d\le m`$ in (1), so the eventual increase of $`f`$ gives $`\liminf f(m)u\ge\mathcal D`$, including $`\mathcal D=+\infty`$. At any mark the logarithm of the path support is at least $`mu`$.

When $`\mathcal D<\infty`$, choose units of increasing degree $`d`$ with $`f(d)H\to\mathcal D`$. The degree-one prime construction supplies at least $`\exp(L-O(d\ln d))`$ primes with $`\ln p=L+O(1)`$ and a reduction $`x`$ of that unit of order greater than $`2\lceil\log_2p\rceil^2`$, where $`L=d(\ln d)^4`$. The ordinary support on $`m`$ sites at $`-x`$ has the same size as at $`x`$ by complementing the odd positions in the unrestricted cube. It contains the path support and its logarithm is at most $`mH+d\ln(2+4m)`$ by the algebraic conjugate box bound. Here $`f(m)\sim f(d)`$ and $`f(m)d\ln(2+4m)/m=o(1)`$. This proves the matching upper bound in (5); it also proves (5) with any Rényi entropy of nonnegative order in place of either endpoint statistic. [Prime supply and conjugate-box bound (8)](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

These equalities survive deletion of $`O(X^{1-\delta})`$ primes per dyad $`(X,2X]`$ for any fixed $`\delta>0`$. They also survive deleting $`O(X\exp[-(\ln X)/(\ln\ln X)^B])`$ per dyad for any fixed $`B>0`$: use the same construction at $`L=d(\ln d)^{B+4}`$. Then $`d\ln d=o(L/(\ln L)^B)`$, the realizing interval meets only boundedly many dyads, and the normalized conjugate-box error still tends to zero. This measures the number of realizing primes on selected intervals. It gives no positive lower bound for their proportion of all primes.

## When the full finite partition lifts exactly

There exists a fixed $`c_*>0`$ such that if $`u\le c_*\ln\ln m/\ln m`$ at a sufficiently large prime, **every pair of binary words on the full logarithmic width has the same equality test at the prime and at the single marked unit**. Indeed (1) makes $`d\ln m+(m-1)H<\ln p`$ on choosing $`c_*`$ sufficiently small in terms of $`c_1`$. Every nonzero signed difference has degree below $`m`$ and coefficient one-norm at most $`m`$. The norm inequality just proved forces each modular collision to hold at $`\alpha`$; the converse follows by reduction. This applies, in particular, at the scale on the right of (2).

## A positive rate from one polynomial relation at the prime

Keep the width and order hypotheses of (1). Suppose $G(y)=0\bmod p$ for a nonzero integer polynomial of degree $t\ge1$ and coefficient one-norm $L\ge2$. For each nontorsion algebraic-unit irreducible factor $P$ of $G$, let $B(P)$ be the number of conjugates of complex conjugation in its splitting-field Galois group. Define

```math
 s(G)=\min_{P}\frac{\deg P}{32 B(P)^2\ln(4B(P))},
 \qquad s(G)=+\infty\quad\text{when no such factor exists}.
```

Then the Fibonacci sums at the given multiplier obey the finite bound

```math
 \frac1m\log |I_m(y)|\ \ge\ u\ \gg_{c_0,c_1,\kappa_0}
 \min\left\{1,\ s(G),\ \frac mt,\
                  \frac{\ln(2+\ln L)}{\ln(2L)}\right\}.        \tag{6}
```

In particular a single relation of degree $O(m)$ and bounded coefficient one-norm gives **exponentially many distinct sums** if $B(P)^2\ln(4B(P))=O(\deg P)$ for every nontorsion unit factor. Both the degree of the relation and the sizes of its Galois groups can grow. For orders $\kappa_0m\le q\le A m$ with fixed $A$, the relation $G(X)=X^q-1$ gives a positive rate at every prime. A relation satisfying the same uniform conditions at all the other slow multipliers would suffice for the remaining range.

Indeed it suffices to treat small $u$, when (1) gives $H\le2u$ and $d\ll mu/\ln(2+1/u)$. If $G(\alpha)=0$, the splitting-field height estimate gives $H\ge s(G)$ for the minimal polynomial of $\alpha$. If $G(\alpha)\ne0$, the norm inequality gives $\ln p\le tH+d\ln L$. Since $m\asymp\ln p$, either $u\gg m/t$ or $u\ln L/\ln(2+1/u)\gg1$. Inverting the latter increasing function gives $u\gg \ln(2+\ln L)/\ln(2L)$. For instance $v=\ln(2+z)/(1+z)$ satisfies $v/\ln(2+1/v)\asymp1/(1+z)$ for $z\ge\ln2$; take $z=\ln L$. This proves (6) by the two alternatives. The same lower bound applies to ordinary support at $y$, since it contains the path support. [Height estimate (4) for complex conjugation](how-complex-conjugation-limits-the-weighted-cyclotomic-partition-count.md#a-height-bound-for-every-noncyclotomic-root)
