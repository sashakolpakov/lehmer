# A power saving for the phase error in the unrestricted real Hecke cusp

For each minimal polynomial $`P`$ of a nontorsion algebraic unit put $`d_P=\deg P`$ and $`H_P=\ln M(P)`$. Write $`P^{[m]}`$ for the polynomial whose roots are the $`m`$th powers of the roots of $`P`$, with multiplicity. Compare the actual log scores with the lower envelope of the affine functions determined by the individual degrees and measures,

~~~math
 g_m=\min_P\big(d_P\ln2+\ln\|P^{[m]}\|_1\big),\qquad
 F(x)=\min_P(xH_P+d_P\ln2),\qquad r(x)=F(x)/x,\qquad h=\inf_P H_P.
~~~

The lower envelope can be evaluated without powering any of the polynomials. Each displayed minimum involves a finite box after testing a fixed competitor. One has $`r(x)\downarrow h`$. The main estimate holds on every dyadic interval, with no assumption on the infimum or on how often the minimizer changes,

~~~math
 0\le g_m-F(m),\qquad
 \sum_{M\le m<2M}\big(g_m-F(m)\big)
 \ll M^{8/5}(\ln(2M))^{4/5}\qquad(M\ge2).                                \tag{1}
~~~

Set $`u_m=2g_m-g_{2m}`$ and $`u_m^0=2F(m)-F(2m)=2m(r(m)-r(2m))`$. At $`t=1/X`$ let $`R(t)`$ be the real Hecke cusp average with weights $`W(mt)=1/(2\sinh(mt))`$ divided by $`Z(t)=\sum_{j\ge1}W(jt)`$. Write $`R_0`$ for the same average with the envelope weights $`u_m^0`$. For all $`X\ge2`$,

~~~math
 |R(1/X)-R_0(1/X)|\ll X^{3/5}(\ln(2X))^{-1/5}.                            \tag{2}
~~~

Thus any upper bound for the envelope average at the gap-testing scale $`X(\ln\ln X)^3/(\ln X)^5`$ transfers to the original cusp with a power saving. The actual oscillations from the coefficients of the winning polynomials can be controlled to this precision. An upper bound at the required scale for the changes of degree and measure in the envelope remains open. [Real cusp and the required scale](upper-and-lower-estimates-for-the-real-hecke-cusp-from-individual-winning-units.md)

## Estimating all the switching minima on a dyadic interval

The elementary coefficient norm bounds give $`mH_P\le\ln\|P^{[m]}\|_1\le mH_P+d_P\ln2`$. In particular any minimizer of $`F(x)`$ has $`H_P=O(1)`$ and $`d_P=O(x)`$ for $`x\ge1`$. The minimum of affine functions is concave. Divide the integer interval $`[M,2M)`$ into consecutive windows of length $`B`$ apart from a possibly shorter last one. We give the proof for integral $`M`$ and $`1\le B\le M`$. Taking integer parts or enlarging an interval by a bounded number of indices gives the stated general bound since $`g_m=O(m)`$. Denote the boundaries, including $`2M`$, by $`b_0,\ldots,b_s`$. At each boundary choose any polynomial realizing $`F(b_i)`$, of slope $`H_i`$. These supporting slopes are nonincreasing. For $`b_i\le m\lt b_{i+1}`$ the difference between the affine function from the left boundary and $`F(m)`$ is at most $`(m-b_i)(H_i-H_{i+1})`$. Indeed the chord connecting the two boundary values lies below $`F`$, and its slope is at least $`H_{i+1}`$. The sum of all such differences is at most $`B^2(H_0-H_s)=O(B^2)`$.

For the polynomial from the left boundary we must also pay its powered coefficient excess $`E_m(P)=\ln\|P^{[m]}\|_1-mH_P`$. On a window of length $`w\le B`$, the discriminant estimate for angular moments gives

~~~math
 \sum_{m\ {\rm in\ window}} E_m(P)
 \ll w\ln(2M)+
 \sqrt{M}\ln(2M)
      \left(\sum_{m,n\ {\rm in\ window}}\gcd(m,n)\right)^{1/2}.
~~~

This is the nonnegative-weight discriminant bound with all weights one on the window, degree $`O(M)`$ and bounded log measure. Its uniformity permits a different polynomial on each window. The diagonal of the gcd sum costs $`O(Mw)`$. For distinct indices a common divisor is at most $`w`$. Expanding the gcd as a divisor sum of totients bounds the off-diagonal by $`\sum_{k\le w}\varphi(k)(w/k+1)^2\ll w^2\ln(2w)`$. [Discriminant estimate for one polynomial, (5)](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-finite-gcd-bound-and-relative-accuracy-near-the-square-root-of-the-degree) · [Earlier test of the envelope on one moving window](../2026-12-16/partition-coefficients-at-the-first-drop-of-the-score.md#a-dyadic-coefficient-test-for-a-positive-gap)

In each window test the actual minimum using the polynomial chosen at its left boundary. Adding the tangent errors and coefficient excesses over at most $`2M/B`$ windows gives

~~~math
 \sum_{M\le m<2M}(g_m-F(m))
 \ll B^2+\frac{M^2\ln(2M)}{\sqrt B}
              +M^{3/2}(\ln(2M))^{3/2}.
~~~

Take $`B`$ of order $`M^{4/5}(\ln(2M))^{2/5}`$ for all sufficiently large $`M`$. This proves (1). It also bounds the sum of $`|u_m-u_m^0|`$ on the same interval by $`O(M^{8/5}(\ln(2M))^{4/5})`$ using nonnegativity of $`g_m-F(m)`$ at both widths. For $`m\le X`$ the cusp weight is at most $`X/(2m)`$, while for $`m>X`$ it is $`O(e^{-m/X})`$. Summing the interval bounds on the two sides of $`X`$ and dividing by $`Z(1/X)\asymp X\ln(2X)`$ gives (2). The Dirichlet series $`\sum_m(u_m-u_m^0)/m^s`$ converges absolutely and defines a holomorphic function throughout $`\mathop{\mathrm{Re}}s>8/5`$.

## The sharp critical tail

The ordinary coefficients satisfy a sharper tail formula than a comparison by absolute constants. For integral $`M\ge2`$,

~~~math
 T(M)=\sum_{m\ge M}\frac{u_m}{m^2}
     =2\int_M^{2M}\frac{r(x)-h}{x}\,dx
          +O\!\left(M^{-2/5}(\ln(2M))^{4/5}\right).                       \tag{3}
~~~

Indeed the total absolute cost of replacing $`u_m`$ by $`u_m^0`$ is bounded by the error in (3) by (1) and dyadic summation. Each of $`(r(x)-h)/x`$ and $`(r(2x)-h)/x`$ is nonnegative and decreasing. On any finite interval starting at $`M`$, the error from replacing its sum by its integral is $`O(1/M)`$ for either one by the integral test. In the integral of their difference from $`M`$ to $`N`$, the terminal contribution is $`-\int_N^{2N}(r(x)-h)\,dx/x=o(1)`$. Letting $`N`$ tend to infinity proves (3). In particular a single polynomial of degree $`d`$ and log measure $`H`$ gives $`T(M)\le2\ln2\,(H-h)+d\ln2/M+O(M^{-2/5}(\ln(2M))^{4/5})`$ at every sufficiently large $`M`$.

As a consequence, a zero gap forces

~~~math
 \liminf_{M\to\infty}\left(\frac{\ln M}{\ln\ln M}\right)^3
          \int_0^{1/M}\ln(1/t)R(t)\,dt\ge \frac{\pi^2\ln2}{8}.             \tag{4}
~~~

In fact Voutier's height bound and the degree bound $`d_P=O(x)`$ for envelope winners give
$`\liminf_{x\to\infty}r(x)(\ln x/\ln\ln x)^3\ge1/4`$.
If $`h=0`$, (3) therefore gives a lower limit of at least $`(\ln2)/2`$ for $`T(M)`$ with the same normalization. By Tonelli, keeping the indices $`m\ge\lceil M\ln M\rceil`$ in the cusp integral gives

~~~math
 \int_0^{1/M}t Z(t)R(t)\,dt\ge
 T(\lceil M\ln M\rceil)\int_0^{\ln M} yW(y)\,dy.
~~~

The last integral tends to $`\pi^2/8`$ by the odd-exponential expansion of $`W`$, and $`tZ(t)\sim\tfrac12\ln(1/t)`$. This proves (4). In particular the upper limit over real $`X\to\infty`$ of the normalized pointwise quantity $`R(1/X)(\ln X)^5/(X(\ln\ln X)^3)`$ is at least $`3\pi^2\ln2/8`$ in the zero-gap case. Otherwise integrating an eventual upper bound would contradict (4), since $`\int_{\ln M}^\infty (\ln z)^3 z^{-4}\,dz\sim(\ln\ln M)^3/(3(\ln M)^3)`$. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

## A positive average of monotone degrees

At each real $`x\ge1`$ let $`d(x)`$ be the least degree among minimizers of $`F(x)`$. This is nondecreasing. Indeed for $`x_1\lt x_2`$, optimality of two affine functions at the corresponding endpoints makes their slopes nonincreasing and their intercepts nondecreasing. On each compact interval only finitely many affine functions participate. Away from their crossing points $`r'(x)=-d(x)\ln2/x^2`$. Hence the envelope weights are exactly

~~~math
 u_m^0=2\ln2\int_1^2 d(mv)\frac{dv}{v^2}.                                 \tag{5}
~~~

They are nondecreasing in $`m`$. In particular the actual cusp agrees, to the error in (2), with $`\ln2`$ times the mean of $`d(mv)`$. Here $`m`$ is sampled with probabilities $`W(m/X)/Z(1/X)`$ and $`v`$ independently has density $`2/v^2`$ on $`[1,2]`$.

For the critical size write $`\ell(x)=(\ln\ln x)^3/(\ln x)^4`$ for $`x>e`$. If $`d(x)/(x\ell(x))\to D`$ for a finite $`D\ge0`$, then the actual, pointwise normalized cusp has limit

~~~math
 \lim_{X\to\infty}\frac{\ln X}{X\ell(X)}R(1/X)
             =\frac{\pi^2(\ln2)^2}{2}D .                                  \tag{6}
~~~

Indeed (5) gives $`u_m^0/(m\ell(m))\to2(\ln2)^2D`$. On compact subintervals of $`0\lt y<\infty`$ the ratio $`\ell(Xy)/\ell(X)`$ tends uniformly to one. For $`y\ge X^{-1/2}`$ and $`Xy`$ large the ratio is bounded by an absolute constant, since $`\ell`$ eventually decreases and $`\ell(\sqrt X)/\ell(X)`$ is bounded. The decreasing exponential at large $`y`$ and boundedness of $`yW(y)`$ at zero justify the Riemann sum after restricting to $`m\ge\sqrt X`$. The omitted range costs $`O(X^{3/2})`$ in the unnormalized sum by $`u_m^0=O(m)`$. Thus $`\sum_m u_m^0 W(m/X)/(X^2\ell(X))\to2(\ln2)^2D\int_0^\infty yW(y)\,dy`$. Since the integral is $`\pi^2/8`$, dividing by $`Z(1/X)`$ and using (2) proves (6).
