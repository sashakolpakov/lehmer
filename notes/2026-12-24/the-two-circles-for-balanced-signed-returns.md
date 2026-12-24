# The two circles for balanced signed returns

## The limiting measure and its moments

Take a sequence of odd primes $p>2^{n-1}$ with $x$ of order at least $n$ modulo $p$. Suppose a nontorsion algebraic unit $\alpha$ reducing to $x$ has degree $D$ and log Mahler measure $H$ with

~~~math
                   H\to0,\qquad D\ln(6n)=o(nH).
~~~

These are the [long reductions in the sharp transition law](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction). They include the retained dyadic near-minima under failure of uniform growth. All limits below are conditional on such a sequence.

A signed word $`v\in\{0,\pm1\}^n`$ has weight $`|v|`$ equal to its number of occupied sites. Define

~~~math
 B(t)=\sum_{\substack{\sum_{j\lt n}v_j x^j=0\bmod p\\\sum_{j\lt n}v_j=0}}
                       t^{|v|}
       =\prod_{i=1}^n(1-t\xi_i).
~~~

The second constraint is over the integers. We count **each signing** and pad the reciprocal root list with zeros. Thus $`B(t)=F_1(2t)`$ and $`\xi_i=2\xi_{1,i}`$ in the [fraction-of-signings convention](the-rank-from-the-roots-of-the-signable-set-polynomial.md#including-the-number-of-splittings).

**Theorem.** For every continuous $f$ compactly supported away from zero,

~~~math
  \boxed{\displaystyle
      \frac1{nH}\sum_i f(H\xi_i)\ \longrightarrow
      \ \frac1\pi\int_{\mathbb R}
        \left[f\left(\frac1{1/2+\mathrm i y}\right)
             +f\left(\frac1{-1/2+\mathrm i y}\right)\right]\,dy .}       \tag{1}
~~~

The two circles have centers $1,-1$ and radius one. The limiting measure has infinite mass near their point of tangency. For $`0<a<2`$,

~~~math
 \begin{aligned}
  \frac{\#\{i:\Re(H\xi_i)\ge a\}}{nH}
               &\longrightarrow\frac1\pi\sqrt{2/a-1},
  \\ \frac{\#\{i:|H\xi_i|\ge a\}}{nH}
               &\longrightarrow\frac2\pi\sqrt{4/a^2-1}.
 \end{aligned}                                                        \tag{2}
~~~

Both limits are zero for $a\ge2$. By symmetry the left real tail has the same limit as the right one.

For every fixed $`1<s<6`$ we get the sharp constants

~~~math
 \boxed{\begin{aligned}
    \frac{H^{s-1}}n\sum_i|\xi_i|^s
            &\longrightarrow
       \frac{2^s\Gamma((s-1)/2)}{\sqrt\pi\,\Gamma(s/2)},
    \\ \frac{H^{s-1}}n\sum_i|\Re\xi_i|^s
            &\longrightarrow
       \frac{2^s\Gamma(s-1/2)}{\sqrt\pi\,\Gamma(s)} .
 \end{aligned}}                                                       \tag{3}
~~~

For example the two limits at $s=2$ are $4$ and $2$. The real-part formula also holds at $s=1$, giving

~~~math
                 \frac1n\sum_i|\Re\xi_i|\longrightarrow 2.           \tag{4}
~~~

There are two extensions.

* Fix an integer $A\ge6$. In $B$ omit every word containing a nonempty zero subsum on fewer than $A$ sites, with its original signs, whether or not that subsum is balanced. For the resulting polynomial $`B_A`$, (1) and (2) still hold and (3) holds throughout $`1<s<A`$.
* Drop the balance condition altogether, using $Z(t)$ for the full signed count with reciprocal roots $`\zeta_i`$. On the **positive real side** we get (1) for tests supported in $\Re z>0$, and the first limit of (2) for $`H\zeta_i`$. For **every** fixed $s>1$ the two sums in (3), with $`\zeta_i`$ restricted to $`\Re\zeta_i>0`$, have half the displayed limits. This statement makes no assumption of evenness for $Z$.

## The pressure on bounded sets

Write $`Z_m`$ for the unrestricted signed polynomial through length $m$ and use

~~~math
      F_m(t)=\ln\mathbb E_b
           \exp\left(2t\sum_{j\lt m}\cos(2\pi b x^j/p)\right)
~~~

with $b$ uniform modulo $p$. The [estimate at the transition (5)](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction) gives $`F_n(H/2)=o(nH)`$. For all $m\le n$ we have $`F_m(H/2)\le F_n(H/2)`$ by Fourier positivity. For $t\ge0$ the functions are nondecreasing, with derivative at most $2m$. In the other direction [the binary collision bound (4)](a-sharp-transition-for-the-weighted-middle-power.md#finite-estimates-with-no-rank-parameter) gives

~~~math
               F_m(t)\ge\max(0,2mt-S_m) \qquad (0\le t\le1/8),
~~~

where the binary log count $`S_m`$ is at most $mH+D\ln(1+2m)$ by the same embedding packing used for (5) there. Thus on each fixed bounded interval $`x_0\ge0`$,

~~~math
   \ln Z_m(H x_0)=F_m(H x_0)+O(nH^2)
                  =mH(2x_0-1)_++o(nH)                                \tag{5}
~~~

uniformly for $m\le n$. The first equality follows by comparing each factor $`1+2H x_0\cos\theta`$ to its exponential.

Set $`U(z)=(2|\Re z|-1)_+`$. For each $`P=B,B_A,Z`$ we claim, uniformly on compact sets,

~~~math
        \frac1{nH}\ln|P(H z)|\le U(z)+o(1).                            \tag{6}
~~~

For $B$, introduce an extra uniform angle $\phi$ and average

~~~math
              \prod_{j\lt n}(1+2H z\cos(2\pi b x^j/p+\phi))
~~~

over $b,\phi$. For $Z$ fix $\phi=0$. The modulus is bounded by the exponential with coupling $2H\Re z$ times a factor $\exp(O(nH^2))$. Its integral is bounded using $`F_n(H|\Re z|)`$, by expanding the exponentials and taking absolute values of the Fourier coefficients. The same upper bound holds after removing any sites and imposing any prescribed target for the sum and for the imbalance. Target characters have modulus one, and restoring the missing sites in the positive exponential only increases the integral.

For $`B_A`$ use inclusion-exclusion over prescribed occurrences of primitive signed returns of weight below $A$. A primitive return has no proper nonempty returning subword. Each site belongs to $`O_A(1)`$ such occurrences by the [short equation bound](short-equations-with-arbitrary-coefficients-at-every-prime.md#a-uniform-bound-up-to-translation). In a compatible family the assigned digits on its union of sites are fixed. The remaining sites have prescribed targets, so the preceding upper bound applies multiplied by $`|H z|`$ to the power of the union size.

To sum these extra factors, join sites in a graph when they occur together in any forbidden word. Its degree is bounded in terms of $A$. Each component of the union has size at least two. A component of size $l$ containing a given vertex can be chosen in at most $`C_A^l`$ ways by a walk tracing a spanning tree, and the choice of occurrences in that component costs at most another $`C_A^l`$ since each site belongs to boundedly many of them. Dropping disjointness between components gives an upper bound

~~~math
       \exp\left(n\sum_{l\ge2}(C_A^2 |Hz|)^l\right)=\exp(O_A(nH^2))
~~~

on compact sets. This proves (6).

## A gap between two copies of a word

We need the matching lower bound on the real axis after both restrictions. All signed relations of length at most $n$ lift to $\alpha$ by the [norm test in (5)](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction). A nonzero signed value has log absolute norm at most $`nH+D\ln n<\ln p`$ eventually. Conversely any zero subsum at $\alpha$ reduces to one at $x$.

In a primitive return with fewer than $A$ terms, every gap $j-i$ between consecutive occupied sites satisfies

~~~math
                            (j-i)H\le D\ln A .                         \tag{7}
~~~

Indeed the sum $Y$ through site $i$ at $\alpha$ is nonzero and equals the negative of the sum starting at $j$. At an embedding with $`|\sigma\alpha|>1`$ we have $`|\sigma Y|\le A|\sigma\alpha|^i`$ from the first sum. At the other embeddings use the second sum to get $`|\sigma Y|\le A|\sigma\alpha|^j`$. Multiply and use the unit property to get $`1\le|N(Y)|\le A^D e^{-(j-i)H}`$. In particular every forbidden primitive return has diameter at most $A D\ln A/H=o(n)$.

Let $g=\lceil A D\ln A/H\rceil+1$ and $m=\lfloor(n-g)/2\rfloor$. Let $`R_m`$ count unrestricted signed returns of length $m$ with no forbidden subsum, without balance. At real $t=O(H)$, $t\ge0$,

~~~math
         R_m(t)\le Z_m(t)\le R_m(t)\exp(O_A(nt^2)).
~~~

Indeed successively extracting disjoint primitive returns of weight below $A$ gives a residual word and a set of extracted words that together recover the input. There are $`O_A(n)`$ possible extracted words and each has weight at least two.

For each integer $a$ write $`R_{m,a}`$ for the contribution of words with sum of signs $a$. The two copies of length $m$ starting at $0$ and $m+g$ may use any pair of such words of opposite imbalance. They give a balanced return. A short zero subsum would contain a primitive one, and (7) prevents that primitive one from crossing the gap. Thus

~~~math
        B(Hx_0)\ge B_A(Hx_0)\ge\sum_a R_{m,a}(Hx_0)^2
                        \ge R_m(Hx_0)^2/(2m+1) \qquad(x_0\ge0)
~~~

by sign reversal and Cauchy–Schwarz. Since $\ln n=o(nH)$, (5) proves equality up to $o(1)$ in (6) on the nonnegative real axis. Both balanced polynomials are even, so this holds on the full real axis for them.

## From the potential to the circles

For $`B,B_A`$ the normalized logarithms in (6) converge to $U$ in local $L^1$ on the plane. For $Z$ the same statement holds on $\Re z>-1/2$. Here are details. On each open region where $U$ is affine, (6) gives a nonnegative superharmonic difference after adding a constant $o(1)$ on any fixed large disk. Its value at a real interior point tends to zero by the preceding real estimates. The mean inequality along a finite chain of disks gives convergence in $L^1$ on compact subsets of that region. For $Z$ use just the central strip and the right half-plane.

To pass across the boundary lines use the [local square-integrability argument in (8)](a-sharp-transition-for-the-weighted-middle-power.md#zeros-near-the-transition-at-every-intermediate-scale). On any fixed disk about zero the normalized logarithms have bounded $L^2$ norms. Indeed they vanish at the center and are bounded above on a larger disk by (6). Jensen bounds the number of zeros through an intermediate radius by $O(nH)$. Removing the disk Blaschke factors at these zeros leaves a normalized harmonic logarithm bounded on the original disk by Harnack, and each removed logarithm has bounded $L^2$ norm there before normalization. Cauchy–Schwarz now makes the integral over narrow strips negligible.

Apply the distributional Laplacian divided by $2\pi$. Each line $\Re z=\pm1/2$ has density $dy/\pi$ from the jump of two in the normal derivative. For $Z$ this argument gives just the right line in the stated domain. The zero measures count roots of $P(H z)$ with weight $1/(nH)$. Inverting the variable gives (1). This explains the scale $`H\xi_i`$ and the locations $1/2,-1/2$ before inversion.

## Controlling both ends of the moment sums

We have $\delta=d/n\asymp H$ for the largest dissociated size $d$ in the original list. Indeed the [central-target rank estimate (1)](one-central-target-for-geometric-digits-in-a-prime-cycle.md#a-finite-ratio-that-locates-the-rank) places the half level at a constant multiple of $\delta$ up to absolute factors, and the [sharp law (6)](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction) places it at $(1+o(1))H/2$.

For each polynomial under consideration write $\mu$ for the empirical measure giving mass $1/(nH)$ to each rescaled reciprocal root. Uniformly for $R>0$,

~~~math
                 \mu\{|w|\ge R\}\ll_{a}\min(R^{-1},R^{-a}),           \tag{8}
~~~

where $a=6$ for $B$, $a=A$ for $`B_A`$ and $a$ can be any fixed integer at least six for $Z$. For the balanced polynomials apply Jensen on the circle of radius $2H/R$ in the original variable, bounding the log modulus by the log count on the positive ray by nonnegative coefficients. The elementary upper bound is $2n(2H/R)$. At sufficiently large $R$ the [sixth power estimate and the residual estimate (1)](all-fixed-powers-after-removing-short-zero-subsums.md) give $`O_a(d(2H/(R\delta))^a)`$ for the respective polynomials. For $Z$ use the [all-moments root count (2)](all-positive-moments-above-one-for-roots-of-the-signed-return-polynomial.md#a-bound-at-every-prime).

Equation (8) permits the removal of both radial cutoffs for every moment of order $`1<s<a`$ by summing geometric series. For $Z$ there is no mass lost on the imaginary axis in a compact annulus, since inversion maps it into the open strip of convergence, where the limiting Laplacian vanishes. In particular one can restrict to the right half-plane there. For (2), invert the lines and use

~~~math
      |1/(1/2+\mathrm i y)|^2=\frac1{1/4+y^2},\qquad
      \Re(1/(1/2+\mathrm i y))=\frac{1/2}{1/4+y^2}.
~~~

The level boundaries have limiting measure zero. For the moments integrate these expressions on both lines against $dy/\pi$ using

~~~math
   \int_{\mathbb R}(c^2+y^2)^{-v}\,dy
       =c^{1-2v}\sqrt\pi\,\frac{\Gamma(v-1/2)}{\Gamma(v)}
                        \qquad(c>0,\ v>1/2).
~~~

This gives (3) and the half constants for $Z$.

Finally the [real-part estimate (4)](the-rank-from-the-roots-of-the-signable-set-polynomial.md#including-the-number-of-splittings) gives $`\sum_i|\Re\xi_i|\le2n`$ for $B$. The integral of $`|\Re w|`$ in (1) equals two. Taking compact cutoffs and then exhausting the two circles gives the matching lower limit by positivity. This proves (4). In particular the pointwise bound $`|B(\mathrm i t)|\le(1+4t^2)^{n/2}`$ becomes sharp in the following integrated sense by the [imaginary-axis integral formula](the-rank-from-the-roots-of-the-signable-set-polynomial.md#integrating-the-real-and-imaginary-axes),

~~~math
     \int_0^\infty
       \left(\tfrac12\ln(1+4t^2)-\frac1n\ln|B(\mathrm i t)|\right)
                            \frac{dt}{t^2}\longrightarrow0 .
~~~
