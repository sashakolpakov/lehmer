# One binary word list for the Laplacian of every short block

Let $`n=\lceil\log_2 p\rceil`$ and $`F(n)=(\ln n/\ln\ln n)^3`$. Fix $`0<a<9/4`$. Set $`m=\lceil\ln n\rceil`$. There exists a list of $`O_a(m\ln m)`$ different ordinary binary words of length $`m`$ with the following property. Partition any $`km\le n`$ distinct positions in $`[0,n)`$ into ordered blocks of size $`m`$. Place an independent choice from **the same list** in each block, filling unused positions with zeros. At every sufficiently large prime of width $`n`$ and every multiplier $`x`$ of multiplicative order greater than $`c_a n/F(n)`$ the resulting subset sums take at least
```math
                         \exp(a k m/F(n))
```
different values in $`\mathbb F_p`$. One list works for all the placements and primes. The list can be obtained by sampling without replacement. The existence statement does not specify a deterministic efficient algorithm for certifying a sample.

The proof gives a relative approximation to each eigenvalue of the full block's Laplacian. The list size $`\Theta(m\ln m)`$ is optimal for this spectral statement at fixed accuracy, even when the list may be tailored to one prime and one large-order multiplier. The previous construction used separate lists for the blocks and controlled the fraction of distinct tuples. Here the quantity transferred through a repeated list is the collision probability. [Previous block construction and the all-mask estimate](../2026-12-12/multiplying-independent-short-word-lists-at-every-prime.md)

## Relative error at every frequency

Let $`\mu`$ be uniform on $`\{0,1\}^m`$. For a probability measure $`\sigma`$ on these words define its Fourier transform and Laplacian symbol on $`\mathbb T^m`$ by
```math
 \widehat\sigma(t)=\sum_u \sigma(u)e^{2\pi i u\cdot t},
 \qquad D_\sigma(t)=1-|\widehat\sigma(t)|^2.
```
For $`0<\varepsilon<1/2`$ there exists a uniform measure $`\nu`$ on a subset of at most $`C\varepsilon^{-2}m\ln(Cm/\varepsilon)`$ words such that
```math
       (1-\varepsilon)D_\mu(t)\le D_\nu(t)
                   \le (1+\varepsilon)D_\mu(t) \qquad(t\in\mathbb T^m).
       \tag{1}
```
For steps $`s_1,\ldots,s_m`$ in any finite abelian group, write $`P_\sigma`$ for convolution with the law of $`\sum_j u_j s_j`$. Substituting the phases of a character on the steps makes (1) an inequality of quadratic forms for $`I-P_\nu^*P_\nu`$ and $`I-P_\mu^*P_\mu`$. Sampling the words once therefore works for every choice of the steps.

Represent $`t`$ in $`[-1/2,1/2]^m`$ and put $`r=\|t\|_2`$. The identity and bounds
```math
 D_\mu(t)=1-\prod_j\cos^2(\pi t_j),\qquad
 1-e^{-4r^2}\le D_\mu(t)\le \min(1,\pi^2 r^2)
```
follow from $`2|t_j|\le|\sin(\pi t_j)|\le\pi |t_j|`$. For a fair word $`U`$ let $`X=U-\mathbf 1/2`$ and, for $`r>0`$, put
```math
                  g_t(X)=\frac{e^{2\pi i t\cdot X}-1}{\min(1,r)}.
```
The population variance $`\mathbb E|g_t|^2-|\mathbb E g_t|^2`$ equals $`D_\mu(t)/\min(1,r)^2`$ and is bounded above and away from zero by absolute constants. At any fixed $`0<r\le1`$ we have $`|g_t|\le 2\pi|v\cdot X|`$ with $`v=t/r`$. The product bound $`\mathbb E e^{s v\cdot X}\le e^{s^2/8}`$ gives a uniform subgaussian tail. For $`r\ge1`$ we have $`|g_t|\le2`$. Consequently, at each fixed parameter the empirical means of the real and imaginary parts of $`g_t`$ and of $`|g_t|^2`$ have additive errors at most $`\eta`$ except with probability $`C e^{-c q\eta^2}`$ for $`q`$ samples and $`0<\eta<1`$. Indeed the squared subgaussian tail is exponential, giving the Bernstein bound for its mean. This bound also holds without replacement. For any real observable $`h`$ and real $`s`$ the moment generating function of the sum without replacement is the normalized elementary symmetric mean of order $`q`$ of the numbers $`e^{s h(u)}`$. Maclaurin's inequality bounds this by the corresponding power of their arithmetic mean, which is the moment generating function with replacement.

For the uniform estimate, on $`0\le r\le1`$ use the parameters $`(r,v)\in[0,1]\times S^{m-1}`$ and extend at zero by $`g_{0,v}=2\pi i\,v\cdot X`$. The integral formula
```math
               g_{rv}=2\pi i(v\cdot X)\int_0^1 e^{2\pi i s r(v\cdot X)}\,ds
```
gives an $`O(m)`$ Lipschitz bound in $`r`$. The exponential difference bound gives $`O(\sqrt m)`$ in $`v`$. Since $`|g_{rv}|\le\pi\sqrt m`$, a mesh of size $`\eta/[C(1+m)^2]`$ controls the three observables within $`\eta`$. These estimates hold on the entire parameter set, including net points outside the wrapped cube. On the part of the cube with $`r\ge1`$, the undivided exponential gives an $`O(\sqrt m)`$ Lipschitz bound for all three observables. Each parameter set admits a net of size at most $`(Cm/\eta)^{Cm}`$, for example by Euclidean ball packing. A union bound gives uniform moment errors $`O(\eta)`$ at the asserted sample size. As $`|\mathbb E g_t|`$ is uniformly bounded, the error of the normalized sample variance is also $`O(\eta)`$. Take $`\eta`$ a sufficiently small absolute multiple of $`\varepsilon`$. At $`t=0`$ both symbols vanish. If the required sample size exceeds $`2^m`$, take all words.

## Transfer through independent block choices

Use one fixed list from (1) for every block. At a character $`s`$ of $`\mathbb F_p`$ write $`u_i(s)`$ and $`v_i(s)`$ for the Fourier transforms of the fair block and the list on block $`i`$. Different placements give different phase vectors, all covered by (1). Suppose for any set of positions $`U\subseteq[0,n)`$ the fair word on $`U`$ has peak probability at most $`e^{-h|U|}`$. Its collision probability, the sum of squared probabilities, is at most the same quantity. The collision probability $`J`$ of the repeated-list output satisfies
```math
 J=\frac1p\sum_s\prod_{i=1}^k |v_i(s)|^2
     \le \left[\varepsilon+(1-\varepsilon)e^{-hm}\right]^k.
 \tag{2}
```
Indeed (1) bounds each squared transform by $`\varepsilon+(1-\varepsilon)|u_i(s)|^2`$. Expand the product, or include each block independently with probability $`1-\varepsilon`$. Parseval turns the character average for $`j`$ included blocks into the fair collision probability on $`jm`$ original sites. This is at most $`e^{-hmj}`$, also for zero included blocks. Finally Cauchy–Schwarz bounds the number of distinct outputs below by $`1/J`$.

The estimate on all masks in the preceding work gives $`h=B/F(n)`$ for any fixed $`B<9/4`$ once the order exceeds $`c_B n/F(n)`$. Choose $`a<B<9/4`$ and $`(1-\varepsilon)B>a`$. Since $`m=o(F(n))`$, the negative logarithm of the bracket in (2) is $`[(1-\varepsilon)B+o(1)]m/F(n)`$. This proves the stated count simultaneously for every $`k`$. More generally the calculation works whenever $`hm\to0`$. [All-mask estimate and its degree and order hypotheses](../2026-12-12/multiplying-independent-short-word-lists-at-every-prime.md#a-bound-on-every-point-probability-on-every-mask)

## Why the number of words is sharp for eigenvalue comparison

Give $`\mathbb T^m`$ the wrapped Euclidean distance. A maximal 1-separated set covers the torus by balls of radius one. Their normalized volume is at most $`(C/\sqrt m)^m`$ by the Euclidean ball volume formula. Thus there are at least $`(\sqrt m/C)^m`$ such points. Distinct points $`z,z'`$ satisfy $`D_\mu(z-z')\ge 1-e^{-4}`$. Suppose a probability measure on $`q`$ words satisfies just $`D_\nu\ge c_0 D_\mu`$ for some fixed $`0<c_0\le1`$. Associate to each point its unit vector $`(\sqrt{\nu(u)} e^{2\pi i u\cdot z})_u\in\mathbb C^q`$. The modulus of the inner product of two different vectors is bounded by $`\sqrt{1-c_0(1-e^{-4})}`$. The vectors are separated by a fixed Euclidean distance $`\delta>0`$. Disjoint balls of radius $`\delta/2`$ in real dimension $`2q`$ bound their number by $`(1+2/\delta)^{2q}`$. Hence $`q\ge c_1 m\ln m`$ for large $`m`$, including arbitrary weights.

One prime graph can witness this lower bound. Take $`b=\lceil20\sqrt m\rceil`$, and let $`p>20 b^{m-1}`$ be prime. For each target $`z\in[0,1)^m`$ write the first $`m`$ base-$`b`$ digits of $`\theta`$ as $`d_j=\lfloor b z_j\rfloor`$ in order, followed by zeros. The first fractional digit of $`b^{j-1}\theta`$ is then $`d_j`$. Rounding $`\theta`$ to the nearest multiple $`s/p`$ changes the wrapped vector by at most $`b^{m-1}/(2p\sqrt{1-b^{-2}})`$. The total distance from the target is at most $`\sqrt m/b+b^{m-1}/(2p\sqrt{1-b^{-2}})<1/10`$. Rounding the preceding torus packing gives a set of frequency vectors at pairwise distance at least $`4/5`$. Differences are again frequency vectors in the same prime graph, so the same sphere argument applies with $`1-e^{-4(4/5)^2}`$.

For $`m=\lceil\ln n\rceil`$ every prime of width $`n`$ satisfies the size condition eventually. At most $`O(n^3\ln b)`$ primes in that dyad have $`b`$ of order at most $`2n^2`$, since each divides the product of $`b^j-1`$ for $`1\le j\le 2n^2`$ and each has logarithm $`\gg n`$. The prime number theorem gives admissible examples in every sufficiently large width. This lower bound concerns comparison of all eigenvalues. A list targeting only the number of subset sums can use different information.

## An annular count at almost every multiplier

For the consecutive block at $`x`$ write $`D(s)=1-\prod_{j<m}\cos^2(\pi s x^j/p)`$ and define the radius $`G(s)=\pi^{-1}\sqrt{-\ln(1-D(s))}`$. This is a monotone reparametrization of the actual Laplacian spectrum, including multiplicities. Put $`\kappa_m=\pi^{m/2}/\Gamma(1+m/2)`$. For $`m=\lceil\ln n\rceil`$, at each sufficiently large prime, outside a fraction $`e^{-m}`$ of its nonzero multipliers, the following estimate holds simultaneously for $`0\le u<v\le v_0`$ with $`v_0`$ a sufficiently small absolute constant:
```math
 \#\{s:u\lt G(s)\le v\}
   =p\kappa_m(v^m-u^m)
       \left[1+O\left(v^2+\frac{m\rho}{v}+
                                 \frac{\rho}{v-u}\right)\right],
 \qquad \rho=C\sqrt m\,p^{-1/m}.
 \tag{5}
```
Here $`m\rho/v`$ and $`\rho/(v-u)`$ must both be sufficiently small. A relative asymptotic holds when all three error terms tend to zero. For instance, $`v=1/m`$ and $`u=v(1-1/m^2)`$ work. This counts nonconstant characters even for $`u=0`$. The count concerns the original fair block of length $`m`$.

The phase vectors of these characters are the lattice
```math
 \Lambda=\mathbb Z^m+p^{-1}\mathbb Z(1,x,\ldots,x^{m-1})
                       \pmod{\mathbb Z^m}.
```
It has covolume $`1/p`$ and its dual is the lattice of integer coefficient vectors $`w`$ satisfying $`\sum_{j<m}w_jx^j=0\bmod p`$. For $`R=c\sqrt m\,p^{1/m}`$ with sufficiently small absolute $`c`$, the ball of radius $`R`$ contains at most $`\kappa_m(R+\sqrt m/2)^m`$ integer points by enclosing the unit cubes about them. For large $`n`$ one has $`R<p`$ and $`p^{1/m}\to\infty`$. Every nonzero vector counted therefore gives a nonzero polynomial modulo $`p`$ and has at most $`m-1`$ roots there. Using $`\kappa_m\le(C_0/\sqrt m)^m`$, the fraction of multipliers admitting any such vector is $`\le e^{-m}`$ after fixing $`c`$ small enough. At all remaining marks the Euclidean transference bound for a lattice and its dual gives covering radius $`\le C_1m/R\le\rho`$. This deterministic argument also applies to a specified multiplier with a known lower bound for its shortest nonzero relation, taking $`\rho=C_1m/\lambda_1(\Lambda^*)`$. [Euclidean transference bound](https://arxiv.org/abs/1907.09020)

To compute the continuous volume, center the torus coordinates $`t_j`$ at zero and change each one to
```math
                 y_j=\frac{\mathop{\mathrm{sgn}}(t_j)}{\pi}
                            \sqrt{-2\ln\cos(\pi t_j)}.
```
On the small level sets this is smooth, odd, and has derivative $`1+O(t_j^2)`$. In these coordinates $`G(t)=\|y\|_2`$ exactly. The logarithm of the inverse Jacobian is $`O(\sum_j y_j^2)=O(v^2)`$ throughout the entire shell. Hence its Haar volume is $`\kappa_m(v^m-u^m)(1+O(v^2))`$, with an absolute constant independent of dimension and shell thickness. This step allows thin shells even when $`mv^2`$ is large.

Assign each point of the torus to a closest character vector, splitting measure-zero ties arbitrarily. The $`p`$ cells have Haar measure $`1/p`$ and radius at most $`\rho`$. The function $`G`$ is Lipschitz with an absolute constant in a neighborhood of these small level sets, by the coordinate formula and the Euclidean norm. Thus the union of the cells with centers in the desired shell lies between shells with each boundary moved by at most $`C_2\rho`$. A lower inner boundary below zero can be dropped for the upper bound. When $`u=0`$ the lower estimate uses inner radius $`C_2\rho`$ and excludes the cell centered at zero. The volume discrepancy divided by $`\kappa_m(v^m-u^m)`$ is at most
```math
 O\!\left(\frac{m\rho}{v[1-(u/v)^m]}\right)
     =O\!\left(\frac{m\rho}{v}+\frac{\rho}{v-u}\right),
```
using $`m\rho/v`$ small and $`1-(u/v)^m\gg\min(1,m(v-u)/v)`$. This proves (5). Translating a consecutive block changes the indexing character by a nonzero scalar and leaves the count identical. Across several blocks the same initial character determines all those indices. Formula (5) alone gives no independence for their joint count.

The exceptional multipliers matter for the uniform problem. For example, any reduction of a root of $`X^2-X-1`$ has a dual vector of length $`\sqrt3`$ at every $`m\ge3`$. On a small ball that vector and its shifts impose exact linear equations on the centered phases. Counting frequencies in that smaller space is a different dimension problem. The fixed-source result gives the corresponding annuli when the unit is held fixed as the prime grows. [Annular counts for a fixed algebraic source](../2026-12-09/the-near-unit-frequency-annuli-of-the-ordinary-subset-sum-cayley-graph.md)

## Larger blocks and a fixed exponential rate

Here a separate absolute-error estimate gives better control when $`hm`$ is large. Sampling a uniform subset as above gives
```math
 \sup_t|\widehat\nu(t)-\widehat\mu(t)|\le\delta,\qquad
 q\le C\delta^{-2}m\ln(Cm/\delta).
 \tag{3}
```
Indeed the complex exponential has modulus one and Lipschitz constant $`2\pi\sqrt m`$ in $`t`$. Apply bounded-variable concentration to the real and imaginary parts and take a net of mesh $`\delta/(C\sqrt m)`$. Across blocks the triangle inequality in the normalized character $`L^2`$ norm gives
```math
 \sqrt J\le \left\|\prod_i(|u_i|+\delta)\right\|_2
              \le [\delta+e^{-hm/2}]^k .
 \tag{4}
```
To verify the last inequality, expand the product. The squared norm of a product of $`j`$ fair transforms is at most $`e^{-hmj}`$ by the mask estimate.

For example, take $`h=B/F(n)`$, $`0<a<B<9/4`$, $`m=\lceil F(n)\ln n\rceil`$ and $`\delta=e^{-a m/(2F(n))}`$. One list of $`q\le\exp[a m/F(n)+O(\ln\ln n)]`$ words reused on all blocks gives output collision entropy
```math
 -\ln J\ge k\left[\frac{a m}{F(n)}-
           2\ln\!\left(1+e^{-(B-a)m/(2F(n))}\right)\right].
```
Thus the output retains a fraction tending to one of the **logarithm** of the input count $`q^k`$. Repeated words across different blocks can still produce identical outputs. [Collisions forced by the golden-ratio recurrence](../2026-12-12/multiplying-independent-short-word-lists-at-every-prime.md#what-an-iteration-of-the-same-list-loses)

Under a uniform Mahler gap, the known implication to the all-mask estimate supplies an absolute $`h>0`$ for all marks of order above $`2n^2`$. With $`m=\lceil\ln n\rceil`$ and $`0<a<h`$ take $`\delta=e^{-a m/2}`$. Then (3) and (4) give a single repeated list of size at most $`\exp[am+O(\ln m)]`$ with output collision entropy at least $`(a-o(1))km`$. Conversely, at $`k=\lfloor n/m\rfloor`$ any universal positive rate for lists of ordinary words implies the Mahler gap by the split-prime upper bound for a fixed nontorsion unit. Its support on such reductions is at most $`\exp(n\ln M(\alpha)+O_\alpha(\ln n))`$, and arbitrarily large reducing primes have order above $`2n^2`$. [All-mask consequence of a gap](../2026-12-12/multiplying-independent-short-word-lists-at-every-prime.md#the-missing-uniform-exponent) · [Finite-field formulation, Lemmas 5 and 6](https://arxiv.org/pdf/1810.13363#page=4)

At logarithmic width the smaller list in (1) has only $`\exp[O(n\ln\ln n/\ln n)]`$ possible full input tuples. It can retain the unconditional exponent $`a n/F(n)`$, but its own input count precludes a positive constant rate per original digit. Establishing such a rate for the full binary sums, or for a larger repeated list in (4), remains open.
