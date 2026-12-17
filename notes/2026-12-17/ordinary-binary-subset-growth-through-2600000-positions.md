# Ordinary binary subset growth through 2,600,000 positions

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Let $`Y_n(x)`$ count all distinct subset sums of $`1,x,\ldots,x^{n-1}`$, and set $`g=n^{-1}\ln Y_n(x)`$. Then at every prime,

~~~math
                  n\le2\,600\,000\quad\Longrightarrow\quad
                              Y_n(x)>e^{n/55}.
~~~

The same argument improves the degree term in the inverse estimate at arbitrarily large primes. For $`v=\ln(1/g)`$, sufficiently small $`g`$, and every fixed $`b>0`$, the marked nontorsion unit of degree $`d`$ and log Mahler measure $`H`$ satisfies

~~~math
 H+\frac dn\big(v-\tfrac12\ln v-C_b\big)\le g+C_b g^b .
 \tag{1}
~~~

The previous coefficient of $`\ln v`$ was one. Both improvements use the entropy already produced by the first few bases in each row of powers, together with an estimate for the entropy gained at every subsequent site. [Previous all-prime width of 1,800,000](ordinary-binary-subset-growth-through-1800000-positions.md) · [Previous joint bound and the marked unit](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

## Combining the entropy of a prefix with a row growth rate

Write $`Y_n(\alpha)`$ for the support at a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and log measure $`H`$. For any positive integers $`u,k`$ with $`(k+1)ud\le n`$, take the stabilized stride $`ue`$, where $`e=[\mathbb Q(\alpha):\mathbb Q(\beta)]`$ and $`\beta=\alpha^{ue}`$. Its degree is $`d/e`$ and its log measure is $`uH`$. Let $`A\ge0`$ be a uniform lower bound for the fair binary Shannon entropy per site at $`\beta`$, valid at every width. The power-row estimate gives

~~~math
 \ln Y_n(\alpha)\ge\frac nu A
    +d\left[\ln(1+(u-1)e^{-A})+B_k-kA\right],
 \qquad B_k=\ln\frac{4^k}{\binom{2k}{k}}.                              \tag{2}
~~~

Here $`B_k`$ can be replaced by any lower bound for the fair entropy of the first $`k`$ consecutive power bases at $`\beta`$, divided by $`d/e`$. In fact the successive entropy increments for a row decrease to its entropy rate, hence are at least $`A`$ after those first bases. Applying the lattice sumset inequality to the $`u`$ packets of independent rows uses only this prefix estimate and the lower bound on each increment. For $`k=2`$ we may thus take $`B_2=\tfrac32\ln2`$, the sharp Shannon bound for a pair of integral bases. [Derivation of (2)](ordinary-binary-subset-growth-through-1800000-positions.md#the-entropy-retained-in-each-row) · [Two-basis Shannon bound](../../research/lehmer-mahler-measure/entropy-power-growth-from-independent-binary-bases.md#one-block-and-a-choice-of-smoothing-length)

For any integer $`r\ge1`$ put $`\sigma=\sqrt{r/2}`$ and $`D_s=\sum_{j\in\mathbb Z}\exp(-j^2/(2s^2))`$. The native collision estimate gives the admissible Shannon lower bound $`r^{-1}\ln(D_\sigma/D_{\sigma e^{-ruH}})`$. Poisson summation, discarding the nonnegative correction in the numerator, shows that we can take

~~~math
 A=\max\!\left(0,\ uH-\frac1r\ln\left(1+\frac{2z}{1-z^3}\right)\right),
 \qquad z=\exp(-\pi^2 r e^{-2ruH}).
 \tag{3}
~~~

Indeed $`\sum_{j\ge1}z^{j^2}\le z/(1-z^3)`$, since $`j^2\ge1+3(j-1)`$. In particular $`A\le uH`$. [Finite Gaussian estimate, equation (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## The explicit prime range

Argue by contradiction and put $`N=2\,600\,000`$. If $`n\le N`$ and $`Y_n(x)\le e^{n/55}`$, the fixed-scale inverse gives a unit $`\alpha`$ with $`d<n/316`$ and

~~~math
 h_d=0.04914-t\ln d\lt H\lt H_0=3/160,\qquad
 t=0.004296,\qquad n^{-1}\ln Y_n(\alpha)\le s=1/55+10^{-7}.
~~~

These constants and the height bound apply in every signature. [Fixed-scale degree and support transfer](ordinary-binary-subset-growth-through-1800000-positions.md#a-single-degree-estimate) · [Signature-uniform height estimate](ordinary-binary-subset-growth-through-1200000-positions.md#a-height-estimate-in-every-signature)

Use $`u=14`$, $`k=2`$ and $`r=2`$. The width condition is $`42d\le n`$. Formula (3) gives $`A/u\ge H-\delta`$ with $`\delta=0.000072`$ by evaluating the error at $`H_0`$. The logarithmic term in (2) is at least $`\ln u-(1-1/u)A`$ by the arithmetic-geometric mean inequality. Writing $`C=\ln14+\tfrac32\ln2`$ gives

~~~math
 s\ge H-\delta+\frac dn(C-41H)
    >f(d),\qquad
 f(d)=h_d-\delta+\frac dN(C-41h_d).
~~~

The bracket is positive for $`H\le H_0`$, and $`1-41d/N>0`$, justifying both substitutions. For real $`d>0`$ one has $`f''(d)=t/d^2+41t/(Nd)>0`$. At $`d_0=3413`$ the tangent has positive slope and intercept exceeding $`s`$. This contradicts the displayed inequality and proves the finite bound. The following Arb interval comparisons verify the margins. All decimal constants represent exact rationals.

~~~python
from flint import arb, ctx

ctx.prec = 128
N, d0 = 2600000, 3413
u, r = 14, 2
h0, t = arb(3)/160, arb("0.004296")
delta, s = arb("0.000072"), arb(1)/55 + arb("1e-7")
z = (-arb.pi()**2 * r * (-2*r*u*h0).exp()).exp()
assert (1 + 2*z/(1-z**3)).log()/(r*u) < delta
C = arb(14).log() + 3*arb(2).log()/2
h = arb("0.04914") - t*arb(d0).log()
slope = -t/d0 + (C-41*h+41*t)/N
intercept = h+t-delta-41*t*d0/N
assert C > 41*h0 and slope > 0 and intercept > s
~~~

## The degree penalty at unrestricted widths

For sufficiently small $`g`$ the all-prime inverse gives $`d/n\le C_0g`$, $`H\le C_0g`$ and $`n^{-1}\ln Y_n(\alpha)\le g+C_0e^{-c_0/g}`$. Choose an auxiliary real $`h`$ with $`2\le h\le c/g`$, where $`c`$ is a sufficiently small absolute constant. In (2) take $`k=\lceil h\rceil`$ and $`u=\lfloor1/(Kgh)\rfloor`$ with $`K`$ a sufficiently large absolute constant. Taking $`c\le1/(2K)`$ gives $`u\ge1/(2Kgh)`$, and $`(k+1)ud\le n`$ by the degree bound.

We have $`uH\le C_0/(Kh)`$. In (3) take $`r`$ nearest to $`1/(2uH)`$. Increasing $`K`$ if necessary gives $`r\asymp1/(uH)`$, $`2ruH\le2`$ and $`z\le e^{-c_1/(uH)}`$. Hence $`A/u\ge H-C_1g e^{-c_2h}`$ and $`(k+1)A=O(1)`$. The logarithmic term in (2) is at least $`\ln u-A`$. The central binomial bound gives $`B_k\ge\tfrac12\ln(k+1)`$, by induction from the ratio $`(2k+1)/(2k+2)`$ for $`4^{-k}\binom{2k}{k}`$. Substituting into (2) proves, with absolute constants,

~~~math
 H+\frac dn\big(v-\tfrac12\ln h-C_2\big)
       \le g+C_2g e^{-c_2h}+C_2e^{-c_0/g}.
 \tag{4}
~~~

For (1) take $`h`$ equal to a sufficiently large constant multiple of $`v`$ depending on $`b`$. [Native support transfer for one marked unit](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

There is also a consequence at every eligible multiplier from any independently certified score $`G_m\ge e^{m\lambda}`$, where $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion units, with roots raised to the $`m`$th power. For sufficiently small $`\lambda>0`$ write $`L=\ln(1/\lambda)`$. For absolute $`C_3,c_3>0`$,

~~~math
 \ln Y_n(x)\ge n\big(\lambda-C_3e^{-c_3L^2}\big)
 \qquad\text{if}\qquad
 n\le\frac{m}{2\ln2}(L-\ln L-C_3).
~~~

To see this, only $`g<\lambda`$ needs consideration. Take $`h=v^2`$ in (4). The width condition gives $`2n\ln2/m\le v-\ln v-C_2`$ by eventual monotonicity and $`v>L`$. Testing the marked unit gives $`\lambda\le m^{-1}\ln G_m\le H+2d\ln2/m`$, proving the claim. The earlier degree bound gave $`L-2\ln L-C`$ at this accuracy. Unrestricted exponential growth would still require a uniform positive lower bound on the marked measures or another source of growth when $`d/n`$ is small. [Earlier transfer from one certified score](how-many-prime-field-digits-one-short-graeffe-score-certifies.md)
