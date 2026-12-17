# The abscissa and Hecke radius of the unrestricted score defects

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Set $`H_P=\ln M(P)`$, $`h=\inf_P H_P`$, and for integer $`D\ge2`$ define the degree-cutoff error and its uniform exponent by

~~~math
 e_D=\min_{\deg P\le D}(H_P-h),\qquad
 \gamma=\sup\{a\ge0:e_D=O(D^{-a})\},\qquad \beta=(1+\gamma)^{-1}.
~~~

Bounded degree and measure bound the integer coefficients, so the minimum exists. The exponent concerns all sufficiently large cutoffs. We use $`\beta=0`$ if $`\gamma=\infty`$, including attainment, and $`\beta=1`$ if $`\gamma=0`$.

Write $`G_m=\min_P2^{\deg P}\|P^{[m]}\|_1`$, where the roots are raised to their $`m`$th powers with multiplicity and the norm sums absolute coefficients. Put $`g_m=\ln G_m`$, $`u_m=2g_m-g_{2m}`$ and $`U(s)=\sum_{m\ge1}u_m m^{-s}`$. Form $`L(q)=\sum_{m\ge1}g_m q^m/(1-q^m)`$. For the weight-two Hecke operator use $`[q^n]T_2L=[q^{2n}]L+2[q^{n/2}]L`$, interpreting a nonintegral index as zero. Set $`\mathcal P=T_2/3`$, $`c_j=[q]\mathcal P^j L`$ and $`K(w)=\sum_{j\ge0}(c_j-c_{j+1})w^j`$.

**Theorem.** The Dirichlet abscissa $`\sigma`$ of $`U`$ and the radius $`r_K`$ of $`K`$ are

~~~math
        \sigma=1+\beta,\qquad
        r_K=\frac{3}{2^v+2^{1-v}},\qquad v=\max(\tfrac12,\beta).
                                                                    \tag{1}
~~~

The same exponent measures the real cusp. Put $`Z(t)=\sum_{m\ge1}(2\sinh(mt))^{-1}`$ and $`R(t)=((3I-T_2)L)(e^{-t})/Z(t)`$. Then

~~~math
       \limsup_{j\to\infty}\frac{\ln R(2^{-j})}{j\ln2}=\beta.       \tag{2}
~~~

When $`h=0`$, the degree-height bound gives $`\gamma=0`$, so $`\sigma=2`$ and $`r_K=1`$. Meromorphic continuation of $`U`$ through the real point $`2`$ would prove $`h>0`$. A stronger test characterizes attainment: $`h`$ is attained if and only if $`U`$ continues holomorphically along the real interval $`(1,2]`$ and meromorphically through $`1`$ with at most a simple pole. Establishing either continuation for the actual scores remains open. Formula (1) includes a positive unattained infimum. [Degree-height bound](https://arxiv.org/abs/1211.3110) · [Hecke construction and Catalan identity](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md)

## Degree cutoffs and dyadic coefficients

Let $`b_m=g_m-mh`$. A competitor of degree $`d`$ has log score between $`mH_P+d\ln2`$ and $`mH_P+2d\ln2`$, by the bounds on the coefficient norm of a product of linear factors. Thus $`b_m/m\to0`$. For every $`0<\lambda<1`$,

~~~math
   b_m=O(m^\lambda)
    \quad\Longleftrightarrow\quad
   e_D=O\big(D^{-(1-\lambda)/\lambda}\big).                            \tag{3}
~~~

For the reverse implication test a minimizer at $`D=\lfloor m^\lambda\rfloor`$. For the forward implication a winner has degree at most $`C m^\lambda`$ and $`H_P-h\le C m^{\lambda-1}`$, for a fixed $`C\ge1`$. Take $`m`$ just below $`(D/C)^{1/\lambda}`$. The same implication holds if the bound on $`b_m`$ is given only at powers of two, by taking the preceding power of two. Consequently $`\beta`$ is the infimum of the nonnegative exponents bounding $`b_m`$ by a power of $`m`$, both at all widths and at dyadic widths.

Testing a winner of degree $`d_m`$ at $`2m`$ gives $`u_m\ge d_m\ln2`$, since $`\|P^{[2m]}\|_1\le\|P^{[m]}\|_1^2`$. Also $`u_m=2b_m-b_{2m}\le2b_m`$. Telescoping and $`b_m/m\to0`$ give

~~~math
           b_{2^j}=\sum_{i\ge j}2^{j-i-1}u_{2^i}.
~~~

Hence a bound $`u_{2^i}=O(2^{\lambda i})`$ gives the same power bound for $`b_{2^j}`$ when $`\lambda<1`$. It follows that $`\limsup_j\ln u_{2^j}/(j\ln2)=\beta`$, including both endpoints.

## The two generating functions

For the Dirichlet series put $`r(X)=\min_P(H_P+(\deg P)\ln2/X)`$ and $`T(M)=\sum_{m\ge M}u_m/m^2`$. The critical-tail comparison and the individual score bounds give

~~~math
 \frac{r(M)-h}{8}\le T(4M)\le T(M)\le12(r(M/2)-h),\qquad
 r(m)-h\le b_m/m\le r(m/2)-h .
~~~

In particular $`U(2)<\infty`$. For $`0<\lambda<1`$, these bounds and monotonicity of $`r`$ show that $`T(M)=O(M^{\lambda-1})`$ is equivalent to $`b_m=O(m^\lambda)`$. Convergence of $`U(1+\lambda)`$ implies that tail bound by positivity. Conversely the tail bound implies $`U(1+\lambda+\epsilon)<\infty`$ for all $`\epsilon>0`$, by grouping $`M\le m<2M`$ at dyadic $`M`$, each block costing $`O(M^{-\epsilon})`$. Since $`u_m\ge\ln2`$, the abscissa lies in $`[1,2]`$. Taking infima gives $`\sigma=1+\beta`$, including $`\beta=0,1`$. [Critical-tail comparison (6)](upper-and-lower-estimates-for-the-real-hecke-cusp-from-individual-winning-units.md#the-critical-dirichlet-sum-and-a-bound-along-one-sequence-of-cusp-tails)

For the cusp, $`S(t)=Z(t)R(t)=\sum_m u_m/(2\sinh(mt))`$ is positive and decreasing. For real $`s>1`$, Tonelli gives, allowing infinity,

~~~math
  \int_0^\infty t^{s-1}S(t)\,dt
           =\Gamma(s)(1-2^{-s})\zeta(s)U(s).
~~~

Comparison on consecutive dyadic intervals shows that this integral converges exactly when $`\sum_{j\ge1} 2^{-js}S(2^{-j})`$ does. The rest of the integral has an exponential tail. Since $`S(t)\ge(\ln2)Z(t)`$ and $`Z(t)\sim\ln(1/t)/(2t)`$, the root test gives (2), even for $`\sigma=1`$. [Positive real-cusp kernel](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#what-the-cusp-averages)

For the Hecke radius set $`A(u)=\tfrac13\sum_{j\ge0}u_{2^j}u^j`$, of radius $`2^{-\beta}`$. The Catalan walk identity gives $`K(w)=(1+2u^2)A(u)`$, with $`w=3u/(1+2u^2)`$ on the inverse branch starting at zero. Only indices that are powers of two enter this calculation, so removing multiples of three from the Lambert input gives the same $`K`$. The inverse $`u(w)`$ has nonnegative coefficients and first singularity at $`w_0=3/(2\sqrt2)`$, where $`u=1/\sqrt2`$.

If $`2^{-\beta}<1/\sqrt2`$, the positive singularity of $`A`$ maps to its corresponding $`w<w_0`$, since the map is locally invertible there. Pringsheim's theorem gives the singularity at the positive radius of $`A`$, and coefficient positivity gives analyticity of the composition inside the corresponding disk. If $`2^{-\beta}\ge1/\sqrt2`$, the composition is analytic for $`|w|<w_0`$. Its radius is at most $`w_0`$, including equality at $`2^{-\beta}=1/\sqrt2`$, since its coefficients dominate those of $`(u_1/3)(1+2u(w)^2)`$ with that radius. This proves (1). [Catalan walk identity (5)](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#the-generating-function-at-the-prime-two) · [Pringsheim's theorem, IV.6](https://ac.cs.princeton.edu/home/AC.pdf)

## What continuation would prove

Meromorphic continuation through $`2`$ is equivalent to $`\gamma>0`$. Indeed $`\gamma>0`$ gives absolute convergence in a neighborhood of $`2`$. If $`\gamma=0`$, then $`\sigma=2`$ and Landau's theorem places a singularity of the positive Dirichlet series at this real abscissa. Since $`U(2)<\infty`$, the singularity cannot be a pole. When $`h=0`$, the degree-height lower bound gives $`e_D\gg(\ln\ln D/\ln D)^3`$ for large $`D`$, using bounded-degree finiteness at the small degrees, so $`\gamma=0`$. More quantitatively, any finite upper bound $`U(1+\lambda)\le B`$ for $`0<\lambda<1`$ gives the degree-envelope certificate $`h\ge r(M)-8B(4M)^{\lambda-1}`$ at each integer $`M\ge2`$, by the critical-tail inequality above. [Landau's theorem](https://www.math.lmu.de/~forster/v/ann/annth_06.pdf#page=6)

If $`h`$ is unattained, every winning degree tends to infinity, by the finite coefficient box and $`g_m/m\to h`$. Thus $`u_m\to\infty`$. Holomorphy along $`(1,2]`$ would force $`\sigma=1`$ by Landau. Then $`(s-1)U(s)\to\infty`$ for real $`s\downarrow1`$, by comparing any sufficiently late tail of the positive series with an arbitrary constant multiple of the corresponding tail of $`\zeta(s)`$. This excludes a pole of order at most one.

Conversely suppose $`h`$ is attained in degree $`d`$. All winners eventually belong to a finite pool of attaining units of degrees at most $`2d`$. After normalizing by $`e^{mh}`$, their inside and outside roots give exponentially small errors. Taking a minimum yields $`b_m=f(\omega^m)+O(\rho^m)`$, $`0<\rho<1`$, for a Lipschitz function $`f`$ on a finite torus. Its coordinates $`\omega_i`$ are the unit-circle conjugates of this pool. Lipschitz continuity follows from the coefficient norm of the monic polynomial formed from those coordinates, which is at least one, followed by a logarithm and a finite minimum. Thus $`u_m=F(\omega^m)+O(\rho^m)`$, $`F(z)=2f(z)-f(z^2)`$. [Finite-pool torus formula](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#why-the-limit-exists-at-every-attained-infimum)

There exists $`\eta>0`$ with $`\sum_{m\le X}u_m=CX+O(X^{1-\eta})`$, where $`C`$ is the Haar mean of $`F`$ on the closure of the powers of $`\omega`$. For each character with frequency norm at most $`N`$ and value $`\omega^k\ne1`$, Baker–Wüstholz gives $`|1-\omega^k|\gg N^{-B}`$ with fixed $`B`$. The geometric sum is $`O(N^B)`$. Characters equal to one at $`\omega`$ contribute their exact group means, including on a disconnected orbit closure. Product Fejér approximation in the ambient dimension $`a`$ has uniform error $`O(\ln(2N)/N)`$ for Lipschitz $`F`$ and $`O(N^a)`$ bounded coefficients. Taking $`N`$ to be a sufficiently small fixed positive power of $`X`$ proves the estimate. The empty list of neutral roots gives a constant. Partial summation yields $`U(s)=C\zeta(s)+V(s)`$ with $`V`$ holomorphic for $`\Re s>1-\eta`$. The pole has positive residue since $`u_m\ge\ln2`$. [Baker–Wüstholz theorem, §5.2](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2) · [Previous benchmark power saving](../2026-12-16/the-divisor-term-at-the-cusp-of-the-unrestricted-score-series.md#the-second-term-and-the-first-drop)
