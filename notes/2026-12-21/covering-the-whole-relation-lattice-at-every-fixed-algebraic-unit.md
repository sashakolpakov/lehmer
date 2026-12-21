# Covering the whole relation lattice at every fixed algebraic unit

Let $\beta$ be an algebraic unit, $P$ its monic minimal polynomial, $d=\deg P$, $M=M(P)$ its Mahler measure and $s$ the number of conjugates of modulus one, counting both members of a complex pair. For integers $n,k\ge1$ write

~~~math
     Y_n(k,\beta)=
      \left|\left\{\sum_{i=0}^{n-1}a_i\beta^i:
                     a_i\in\{0,\ldots,k\}\right\}\right| .
~~~

**Theorem.** Whenever $k+1>2\pi M$,

~~~math
    \boxed{\displaystyle
       Y_n(k,\beta)\asymp_{\beta,k} M^n n^s,\qquad
       Y_n(k,\beta)\ge M^n\quad(n\ge1).}                               \tag{1}
~~~

We give a quantitative starting width for a comparison with the volume of the entire zonotope. The mechanism is that the full integer lattice of relations eventually minimizes the determinant cost at **every fixed threshold** above $\ln M$. The result applies also at high Mahler measure, where the digit range must grow in this argument.

At the end we use (1) in the [two-sumset problem](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md). With the **same** number of copies on both sides it suffices to force a ratio tending to infinity arbitrarily slowly.

## When all fitting shifts belong to the minimizer

At width $n\ge d$ let $`\Lambda_n`$ be the lattice of integer coefficient words of degree below $n$ divisible by $P$. It has basis $P,XP,\ldots,X^{n-d-1}P$. Determinants of lattices are Euclidean covolumes in their spans, with determinant one at rank zero. Write

~~~math
    U=\max_{|z|=1}|P(z)|,\qquad
    E_j=\ln\det\Lambda_j-(j-d)\ln M .
~~~

For $t>M$ let $`N_j`$ be the greatest-rank minimizer over sublattices $`N\subseteq\Lambda_j`$ of

~~~math
                       \ln\det N+(j-\mathop{\mathrm{rank}} N)\ln t.
~~~

**Full lattice bound.** For any integer $j>d$,

~~~math
   \boxed{\displaystyle
       (j-d)t^2\ln(t/M)>U^2 E_j
           \quad\Longrightarrow\quad
              N_n=\Lambda_n\quad\text{for every }n\ge 2j .}          \tag{2}
~~~

One may replace $U$ by $2^d M$ and $`E_j`$ by $d\ln M+(d/2)\ln j$. Thus the sufficient inequality holds eventually for each fixed $t>M$.

First, every rank-$`r`$ sublattice of $`\Lambda_j`$ has determinant at least $M^r$. Take an integral basis in increasing distinct leading degrees by integer elimination. Each Gram–Schmidt residual is a real multiple of $P$ with leading coefficient a nonzero integer. Jensen's formula followed by Parseval bounds its length below by $M$.

For the upper bound let $`V_j`$ be the matrix of the remainders of $1,X,\ldots,X^{j-1}$ in the power basis modulo $P$. Its first $d$ columns form the identity. We have

~~~math
                 \det\Lambda_j=\sqrt{\det(V_j V_j^\top)}.
~~~

Indeed a lattice basis of the kernel extended by the first $d$ coordinate vectors is unimodular by monic division. Projection of those $d$ vectors off the kernel span therefore gives volume $`1/\det\Lambda_j`$, and $`V_j`$ carries the projection to a basis of determinant one. Multiplying $`V_j`$ on the left by the square Vandermonde matrix of the conjugates gives rows $(1,\gamma,\ldots,\gamma^{j-1})$ for $\gamma$ running over the conjugates. The absolute Vandermonde determinant is at least one by the nonzero integral discriminant. Hadamard gives $`\det\Lambda_j\le j^{d/2} M^j`$. This proves the asserted bound for $`E_j`$. The one for $U$ follows by multiplying the root bounds $`1+|\gamma|\le2\max(1,|\gamma|)`$.

Put $`e=\mathop{\mathrm{rank}}\Lambda_j-\mathop{\mathrm{rank}}N_j`$. Comparing with the full lattice and using the determinant lower bound gives

~~~math
                         e\ln(t/M)\le E_j.                            \tag{3}
~~~

Let $\Pi$ be orthogonal projection onto $`\mathop{\mathrm{span}}\Lambda_j\cap(\mathop{\mathrm{span}}N_j)^\perp`$. Every shift $X^iP$ missing from $`N_j`$ has projected length strictly greater than $t$. Indeed $`N_j`$ is saturated, since passing to the saturation decreases determinant for a proper enlargement. Adjoining a shift of projected length at most $t$ would then contradict optimality or the rank choice.

Multiplication by $P$ on real coefficient vectors has Euclidean operator norm at most $U$ by Parseval. Hence

~~~math
                \sum_{i=0}^{j-d-1}\|\Pi X^i P\|_2^2\le eU^2 ,
~~~

by summing the squared norms of the adjoint on an orthonormal basis of the projection space. The strict inequality in (2) together with (3) forces at least one individual shift to belong to $`N_j`$.

We now use [nesting and the description at consecutive equal codimensions](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension), which require just the shift inclusions of the kernels and $P(0)\ne0$. In particular $`N_l+XN_l\subseteq N_{l+1}`$, and once the rank is positive the ambient codimension cannot increase. Between $j$ and $2j$ a pair of consecutive widths must have the same codimension, since at $j$ it is at most $j-1$. At the upper width $w$ of this pair, $`N_w`$ consists of all fitting multiples of a primitive integral polynomial $F$ with $F(0)\ne0$ and $P\mid F$. But $F$ divides the shift $X^iP$ just obtained. Thus $F=\pm P$, and the inclusions propagate the full lattice to every later width. This proves (2).

## The dual bound and the central section of a cube

For every $n\ge2j$ as in (2), every rank-$`r`$ orthogonal quotient of $`\Lambda_n`$ by a primitive sublattice has determinant at most $t^r$, by comparing the cost to that of its kernel. By duality the lattice $`t\Lambda_n^\vee`$ in $`W=\mathop{\mathrm{span}}\Lambda_n`$ is weakly stable, meaning that every sublattice has determinant at least one. Indeed each primitive sublattice of the dual is dual to such an orthogonal quotient, and saturation can only decrease determinant. In particular, if $\tau$ denotes the least positive-rank normalized sublattice determinant (the determinant to the reciprocal rank), then

~~~math
          \lim_{n\to\infty}\tau(\Lambda_n^\vee)=1/M .
~~~

The lower limit follows by taking any $t>M$ in (2). The upper limit uses the entire dual and $`\det\Lambda_n\ge M^{n-d}`$.

We obtain the covering

~~~math
                W=\Lambda_n+\big(W\cap[-\pi t,\pi t]^n\big).         \tag{4}
~~~

For clarity, use [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) with differentiated space $W$ as in [the central section argument](../2026-12-20/reading-the-first-divergent-moment-by-comparing-two-ranks.md#the-short-rows-contain-the-minimizing-lattice). The product probability density proportional to $`\prod_i\cos^2 u_i`$ on $[-\pi/2,\pi/2]^n$, extended by zero, has mean zero and directional Fisher information $`4\|v\|^2`$ in every direction $v$. This follows by parity and the equality of the one-dimensional sine and cosine squared integrals. Convolution with a smooth even probability density supported in $[-\epsilon,\epsilon]^n$ preserves the mean and cannot increase this bound, by Cauchy–Schwarz under the convolution integral. The corollary covers $W$ by translates of the central section of the enlarged cube with dilation at most $`2/\tau(\Lambda_n^\vee)\le2t`$. Letting $\epsilon$ decrease to zero proves (4) by discreteness.

## The entire zonotope and the digit count

Let $`\mathcal Z_n=V_n[-1/2,1/2]^n`$ in power basis coordinates and $`Z_n=\mathop{\mathrm{vol}}_d(\mathcal Z_n)`$. For every $n\ge2j$ as in (2) and every integer $k$ with $k+1>2\pi t$ we have

~~~math
 \boxed{\displaystyle
       (k+1-2\pi t)^d Z_n\le Y_n(k,\beta)\le(k+1)^d Z_n .}            \tag{5}
~~~

There is also a pointwise inclusion. Write $\mathbf1$ for the vector of ones. Every integer point of

~~~math
             V_n(k\mathbf1/2)+(k+1-2\pi t)\mathcal Z_n
~~~

has a digit representative. Indeed choose a real representative $u$ in the corresponding smaller cube about $k\mathbf1/2$ and any integer representative $a$, available since $`V_n`$ contains the identity. By (4) approximate $u-a$ within $\pi t$ in sup norm by a relation in $`\Lambda_n`$. Adding the relation to $a$ gives a representative with all coordinates in $[-1/2,k+1/2]$, hence in $`\{0,\ldots,k\}`$.

For the volume bounds, give $`\mathbb R^n/\Lambda_n`$ the quotient measure induced by Euclidean volume on a fundamental domain. The image of $[-1/2,k+1/2)^n$ in this quotient has measure exactly $`Y_n(k,\beta)`$. This follows by tiling with unit cubes about integer words. Their images have volume one, and are identical or disjoint according to whether the readings agree, since $`\Lambda_n`$ is integral. The cube can be centered by translation.

Project the quotient by $`V_n`$ onto $\mathbb R^d$. Above a base point the fiber is a translate of $`W/\Lambda_n`$. The quotient measure disintegrates into ordinary Lebesgue measure in the base and **probability** measure on these fibers. Indeed the fiber cell has volume $`\det\Lambda_n`$ while the Jacobian of $`V_n`$ on $W^\perp$ equals that same determinant. The base of the centered cube image is contained in $`(k+1)\mathcal Z_n`$, giving the upper bound. Above every interior point of $`(k+1-2\pi t)\mathcal Z_n`$ choose a representative strictly inside the smaller cube, for instance by first scaling the base point slightly outward. By (4) the whole fiber is represented within the original cube. Integrating gives the lower bound in (5).

## Counting the neutral directions

For fixed $\beta$,

~~~math
                         Z_n\asymp_\beta M^n n^s .                    \tag{6}
~~~

Here are details to include all signatures. Pass from the power basis to evaluation at the conjugates, using one real coordinate per real embedding and one real plane per complex pair. The change of volume is a fixed nonzero factor. In each expanding coordinate multiply by $\gamma^{1-n}$, in each neutral coordinate by $1/n$, and in each contracting coordinate by one. This further changes volume by $M^{1-n}n^{-s}$. The resulting zonotopes are bounded uniformly by geometric summation and the triangle inequality.

They contain a ball of fixed positive radius for all sufficiently large $n$. Otherwise along a subsequence there are unit real linear functionals with support values tending to zero. Pass to a limiting unit functional. The support value is half the sum of the absolute values on the scaled columns. On each of the first $d$ columns the expanding and neutral parts tend to zero, and the contracting parts span the contracting space by Vandermonde. Thus the limiting contracting component vanishes. Reading the last $d$ columns in reverse gives the same conclusion for the expanding component since the entries there are the powers of $\gamma^{-1}$ starting at zero. The total absolute contribution of the two nonneutral components therefore tends to zero by the uniform geometric sum bounds.

For the neutral part we may now replace the functionals by the limit since the scaled columns have bounded total length there. Writing the real functional with conjugate coefficients on conjugate places gives

~~~math
                    \frac1n\sum_{i=0}^{n-1}
                         \left|\sum_{|\gamma|=1}c_\gamma\gamma^i\right|
                                    \longrightarrow0 .
~~~

The summands are bounded, so their mean square tends to zero. Geometric summation gives the mean square limit $`\sum |c_\gamma|^2`$ by distinctness of the conjugates. This contradicts the unit norm and proves (6).

For $k+1>2\pi M$ choose $`M<t<(k+1)/(2\pi)`$. Equations (5) and (6) prove the asymptotic comparison in (1). The bound for all lengths follows from $`Y_{an}(k,\beta)\le Y_n(k,\beta)^a`$ by taking $a$ to infinity. Equations (5)–(6) also give the uniform comparison

~~~math
          Y_n(k,\beta)\asymp_{\beta,t}
                         (k+1)^d M^n n^s\quad(k+1\ge4\pi t)
~~~

for all sufficiently large $n$, even when $k$ varies.

## A bounded ratio for two sumsets in a prime cycle

Take the [same prime field experiment](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#a-finite-additive-inequality). For an integer $Q\ge2$, let $p$ have bit length $2Qm$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. In the additive group let $A$ be the set of binary sums of the first $Qm$ powers and $B$ the set for positions $0,Q,\ldots,(m-1)Q$. Write $k\cdot A$ for the sum of $k$ copies, and similarly for $B$.

Uniform exponential growth means that for some absolute $c>0$ the log binary count on the first $v$ powers is at least $cv$ for every sufficiently large $v$-bit prime and every multiplier of order at least $v$.

Let $g(m)>0$ tend to infinity with $\ln g(m)=o(m)$, however slowly. Then uniform exponential growth is equivalent to the assertion that **for arbitrarily large fixed $Q$, at arbitrarily large $m$, every eligible input satisfies**

~~~math
     \boxed{\displaystyle
          |Q\cdot B|\ge ((Q+1)/7)^m
          \quad\Longrightarrow\quad
          |Q\cdot A|>g(m)\,|Q\cdot B| .}                             \tag{7}
~~~

The base $(Q+1)/7$ can be any prescribed positive number $`c_Q<(Q+1)/(2\pi)`$. There is a second version which retains the nearly full count hypothesis of the earlier test,

~~~math
     \boxed{\displaystyle
          |Q\cdot B|\ge(0.999(Q+1))^m
          \quad\Longrightarrow\quad
          |(26Q)\cdot A|>g(m)\,|(26Q)\cdot B| .}                     \tag{8}
~~~

In either assertion one may discard a vanishing fraction of the primes at each fixed $Q$.

Indeed under uniform growth splitting the binary word at $Qm$ gives $`\ln|A|\ge cQm`$ for an absolute $c>0$, by the growth bound at the full bit length. Meanwhile $`|k\cdot B|\le(k+1)^m`$, so the conclusions follow for both $k=Q$ and $k=26Q$ for all sufficiently large $Q$ and then all sufficiently large $m$.

Suppose growth fails. Use [the choice of powers at arbitrarily small measure](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#matching-the-measure-to-the-number-of-copies). Fix any sufficiently large $Q$. For (7) choose

~~~math
               \max(1,c_Q)\lt a\lt b<(Q+1)/(2\pi) .
~~~

Take a unit $\alpha$ with every power preserving degree and with positive $H=\ln M(\alpha)$ so small that $`QH<\ln(b/a)`$. Set $\theta=\alpha^{\lceil(\ln a)/(QH)\rceil}$ and $\beta=\theta^Q$. Then

~~~math
            a\le M(\beta)=M(\theta)^Q\lt b.
~~~

For (8) instead take $a=4Q$, $b=4.1Q$ in the same construction. In this case $`2\pi M(\beta)<26Q`$. At the algebraic input $\theta$ the hypothesis of (7) follows from (1), and that of (8) from [the large digit collision estimate (3)](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#a-uniform-digit-bound-at-one-algebraic-multiplier).

Take $k=Q$ in the first case and $k=26Q$ in the second. The units $\theta,\beta$ have the same degree and the same number $s$ of neutral conjugates because powering preserves degree. In both cases $k+1>2\pi M(\beta)\ge2\pi M(\theta)$. Equation (1) gives

~~~math
        \frac{Y_{Qm}(k,\theta)}{Y_m(k,\beta)}
               \asymp_{\theta,Q}
                   \frac{M(\theta)^{Qm}(Qm)^s}{M(\beta)^m m^s}
               = Q^s .                                               \tag{9}
~~~

In particular the ratio is bounded independently of $m$. Both neutral powers in (9) are needed for this conclusion when $s>0$.

Finally [the full digit partition transfer](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#keeping-the-full-digit-partition) applies with this fixed $\theta$ and digit range $0,\ldots,k$. Indeed $`2\ln M(\theta)\le2\ln(4.1Q)/Q<1`$ for large $Q$, giving the required order interval on a positive fraction of the primes by adjoining a square root. The number of distinct algebraic readings at length $Qm$ is at most $(4.5Q)^m$ eventually by (1). Each nonzero difference has log absolute norm $`O_{\theta,Q}(m)`$ by the embedding bounds. Hence at most $`O_{\theta,Q}((4.5Q)^{2m})`$ primes of the given bit length can introduce a new equality. This is negligible compared with the number of primes since $`4.5Q<2^Q`$ for sufficiently large $Q$. The selected positions and the smaller digit range are restrictions of that full partition.

Thus under failure, for every sufficiently large fixed $Q$ and every sufficiently large $m$, a positive fraction of the primes admit an input with the stated hypothesis and a ratio bounded by a constant depending on the chosen unit and $Q$. This proves both equivalences. Forcing the divergent ratio in either finite-field inequality remains open.
