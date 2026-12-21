# Common signed derivatives in every color and every ideal

## A restriction on the same sequence of inputs

Assume uniform exponential growth fails. Use the [regular dyadic inputs of the first prefix theorem](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices). Thus $p$ has bit length $n$, the multiplier $x$ has order at least $n$, and the first crossing is $w$. Use the algebraic unit $\alpha$ reducing to $x$ in that proof, with minimal polynomial $P$, degree $d$ and log Mahler measure $H$. Put

~~~math
                 r=\lfloor w/2\rfloor,\quad Z=rH,\quad
                 \mathcal O=\mathbb Z[\alpha].
~~~

Fix positive integers $l,q$ and use two adjacent blocks of length $m=l^2r$. In particular $2m=o(n)$. Use the [fixed-color experiment](a-fixed-number-of-colors-on-two-adjacent-binary-blocks.md) on these blocks, with either independent uniform colors on all positions or the same uniform coloring in the two blocks.

A polynomial $f$ uses one color in one block if it has coefficients in $`\{-1,0,1\}`$ supported on those original positions. Count common values of the following kind. Require $P^{l-1}\mid f$ in $\mathbb Z[T]$, and read

~~~math
          z=(f/P^{l-1})(\alpha)
             =\frac{f^{(l-1)}(\alpha)}
                    {(l-1)!\,P'(\alpha)^{l-1}} \quad\in\mathcal O .
~~~

Let $J_l$ be the set of $z$ with such a representation in **each color of each block separately**. In particular $l=1$ uses ordinary signed sums at this block length, while $l=2$ requires a zero value and reads the normalized first derivative. Put $W_l=(2l-1)Z$.

**Theorem.** With probability tending to one,

~~~math
           \boxed{\displaystyle \ln|J_l|=W_l+o(Z).}                 \tag{1}
~~~

The upper bound holds for every coloring. More precisely, for every coloring and simultaneously for every nonzero ideal $\mathfrak a$ of $\mathcal O$ and every coset $b+\mathfrak a$,

~~~math
 \boxed{\displaystyle
    \ln\max\{1,|J_l\cap(b+\mathfrak a)|\}
               \le (W_l-\ln[\mathcal O:\mathfrak a])_++o(Z).}        \tag{2}
~~~

Consequently on the event in (1), simultaneously for all these ideals,

~~~math
       \ln|J_l\bmod\mathfrak a|
            =\min\{W_l,\ln[\mathcal O:\mathfrak a]\}+o(Z).
~~~

In particular $\alpha\mapsto x$ preserves the leading log count since $\ln p\gg n$ and $Z=o(n)$. This reduction evaluates the **integer quotient** $f/P^{l-1}$, so it does not require $P'(x)$ to be nonzero. The same estimates at $l=1$ give log count $Z+o(Z)$ for ordinary common values even on the longer blocks of length $l^2r$, as shown below. Each extra order of vanishing therefore increases the necessary log count by $2Z+o(Z)$ at that same length.

## Binary sums modulo a polynomial power

For $1\le a\le l$ use $\mathcal O_a=\mathbb Z[T]/(P^a)$ and denote by $B_a(u)$ the set of binary words of length $u$ read in $\mathcal O_a$. For $u=m,2m$, we prove

~~~math
         \ln|B_a(u)|=a uH+a^2 Z+o(Z).                              \tag{3}
~~~

The upper bound holds for any fixed enlarged digit alphabet. In a single block the lower bound also holds in probability after retaining a uniform color.

Write $f_R(s)$ for the log volume of the first $s$ coefficient shifts of $R$ and $E_R(s)=f_R(s)-s\ln M(R)$. Put $L=\ln(1/H)$. We use [the lattice lift and estimates (5), (8)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-same-lattice-cost-on-the-whole-interval) there, in particular

~~~math
       H\sim h_n\to0,\quad dH^{-1/3}L=O(Z),\quad
                  E_P(v)=Z+o(Z)\quad(v\asymp r)
~~~

where $h_n$ is the minimum positive log measure of units through degree $n$. Thus $d\ln(2m/d)=o(Z)$ and $Z\to\infty$. The [density maximum (3)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present) satisfies $\mathcal L_{P^a}(v)=a^2\mathcal L_P(v/a)$ by scaling the test density by $a$. Using the adjacent integer widths on the right by monotonicity and the $O_l(d)$ error gives

~~~math
                  E_{P^a}(v)=a^2 Z+o(Z)\quad(v\asymp r).             \tag{4}
~~~

Projection of the enlarged digit cube off the shifts of $P^a$, as in the [support upper bound](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#the-binary-peak), gives $\ln|B_a(u)|\le f_{P^a}(u-ad)+O_l(d\ln(2m/d))$ for binary digits, with an additional $O_l(d)$ times the log alphabet width for enlarged digits. This proves the upper estimate.

For the lower estimate minimize $`\ln\det M+\sqrt H(u-\mathop{\mathrm{rank}}M)`$ over sublattices of the fitting multiples of $P^a$ in length $u$. Write $C_a(u)$ for the minimum. Testing the full lattice gives $C_a(u)=O_l(Z)$. We claim

~~~math
                        C_a(u)\ge auH+a^2 Z-o(Z).                   \tag{5}
~~~

First exclude pure substitutions $P=P_0(T^b)$ with $b>1$. The [consecutive widths proof (6)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#recovering-the-excess-up-to-twice-the-final-rate) applies to the native relation polynomial $P^a$. Indeed the increments are at least $aH$ by Jensen, as $\sqrt H\ge aH$. The minimizers nest under the identity and shift, and their codimensions are $O_l(u\sqrt H)$ through width $u$. Hence two consecutive widths near $u$ have equal codimension, and at the lower width $i=(1-o(1))u$ the greatest-rank minimizer consists of all fitting multiples of a primitive $G$ divisible by $P^a$. Writing $D=\deg G$, the disjoint block bound gives $D=O_l(Z/L)$, Jensen gives $H_G=\ln M(G)=O_l(H)$ so $G$ is monic up to sign with unit constant coefficient, and

~~~math
   C_a(u)-auH\ge
      (\sqrt H-aH)D+(i-D)(H_G-aH)+E_G(i-D).
~~~

If a further nontorsion factor occurs, $H_G-aH\ge h_n\sim H$ since $D<n$. This pays $uH-o(Z)\ge a^2 Z-o(Z)$, the reason for the block length.

Otherwise $G=P^a C$ with $C$ cyclotomic, allowing repetitions. We use the [cyclotomic removal argument (7)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#recovering-the-excess-up-to-twice-the-final-rate) with its nontorsion polynomial replaced by $P^a$. To detail the applicability, $E_G(i-D)\le C_a(u)=O_l(Z)$ and the width comparison gives $E_G(u)=E_G(i-D)+o(Z)$. The distinct roots of $P$ remain distinct at every prime exponent by $H<2h_d$ and the exclusion of pure substitutions. Powers at different prime exponents are coprime by height. Therefore all $a$ copies at each root go to the first powered layer and the quotient identity [in (6) here](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#bounding-both-pieces-separately) is unchanged. With primes $p'$ between $H^{-2/3}L$ and twice that, the errors $O_l(p'DH)$ are $o(Z)$ and $\ln(u/D)\gg L$. The quotient and interleaving bounds give energies $O_l(Z)$ for the powered nontorsion parts and $C$, and $O_l(Z/p')$ for the common interior cyclotomic layer. The optimizer for $P^a$ has potential error $O_l(Z/u)=O_l(H)$. The [pushed densities argument](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#removing-the-cyclotomic-part-in-the-lower-bound) thus gives pairings at distinct primes bounded above by $O_l(p'dH)=o(Z)$, so the average has energy $o(Z)$. Testing against the cyclotomic part as there yields $E_G(i-D)\ge E_{P^a}(u)-o(Z)$. Use (4) to conclude.

For $P=P_0(T^b)$ with $b$ maximal the native kernel splits orthogonally into the $b$ residue classes with relation polynomial $P_0^a$. Costs add by intersecting with one component and projecting onto the rest, and using direct sums for the reverse inequality. The block lengths are $u/b+O(1)$ with $b\le d=o(Z)$, and $H$ is unchanged. Since $E_P(bv)=b E_{P_0}(v)$ by splitting shifts, the argument applies with $d,r,Z$ divided by $b$ and the same lower bound $h_n$ for extra nontorsion factors. Summation gives (5).

The [low threshold estimate (4)–(5) for arbitrary lists](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) in the additive group of $\mathcal O_a$ now gives (3). For a single color, retained with probability $1/q$ independently at each position within one block, it gives expected log support at least $(1-o(1))C_a(m)$. Since the full count bounds each masked count, Markov's inequality on the deficits gives the claimed estimate in probability, simultaneously for all the finitely many masks and orders. Multiplication by $T$ is invertible, so this includes the second block.

## Imposing the lower derivatives exactly

Let $I_a$ count common signed values modulo $P^a$ in all colors in both blocks. The [two-block injection (2)](a-fixed-number-of-colors-on-two-adjacent-binary-blocks.md#the-easy-direction-and-a-finite-estimate) gives

~~~math
       \ln I_a\le 2\ln|B_a(m)+B_a(m)-B_a(m)|-\ln |B_a(2m)|
                  \le a^2 Z+o(Z).
~~~

Use $I_0=1$. For a fixed $a$ choose one binary reading in $\mathcal O_a$ per color per block. Record the sum of the two first-color readings and the differences from the first color within each block. By (3) some fiber has log size at least

~~~math
    2q(amH+a^2 Z)-(2amH+a^2 Z)-(2q-2)(amH+a^2 Z)-o(Z)
               =a^2 Z-o(Z)
~~~

with probability tending to one. Inside the fiber all first-block differences between tuples equal the difference at the first color and determine the tuple given a base tuple. All second-block differences equal its negative. Thus the first-color reading in the first block takes at most $I_{a-1}$ distinct values modulo $P^{a-1}$, by subtracting one reference tuple. Fix the most frequent such value and subtract one tuple within this smaller fiber, reversing signs in the second block. This gives signed words divisible by $P^{a-1}$, agreeing modulo $P^a$, with at least $\exp((2a-1)Z-o(Z))$ distinct quotients modulo $P$. This proves the lower bound for every $a\le l$, including (1) at $a=l$.

## A bound for each coset

Fix $1\le a\le l$ and use $J_a$ with the same two blocks of length $m$. For $m\le v\le m+d$ put the quotient norm on $\mathcal O_a\otimes\mathbb R$ from real words of length $v$ in the coefficient metric. Give $\mathcal O$ the induced norm $`\|\cdot\|_v`$ via the embedding as the kernel of $\mathcal O_a\to\mathcal O_{a-1}$ by multiplication by $P^{a-1}$, using the zero ring at depth zero. The quotient metric downstairs is the corresponding word metric by successive projection. Consequently the log determinant of $\mathcal O$ in this metric is

~~~math
    f_{P^{a-1}}(v-(a-1)d)-f_{P^a}(v-ad)
                =-mH-(2a-1)Z+o(Z),                                 \tag{6}
~~~

where $f_1=0$. Indeed each word quotient lattice has log determinant minus the log volume of its relation lattice by complementary volumes. Apply (4) and $d=o(Z)$.

Fix one value in $J_a\cap(b+\mathfrak a)$ if nonempty. Subtract it from all the values there and multiply by $\alpha^{-m}$ to get distinct $y\in\mathfrak a$, since $\alpha$ is a unit. The two signed representations give $`\|y\|_m,\|\alpha^m y\|_m\le 2\sqrt m`$. For the second block, removing its common monomial leaves divisibility by $P^{a-1}$ intact. Use the norm

~~~math
          |y|_v^2=\frac d{8m}
                       \left(\|y\|_v^2+\|\alpha^m y\|_v^2\right).
~~~

The points have $|y|_m\le\sqrt d$. Both identity and multiplication by $\alpha$ contract on increasing $v$ by one, by padding the word or shifting it, and preserve the ideal.

Here is the [minimum determinant argument for a pair](a-lower-bound-for-sums-of-shifted-full-orbits.md#the-lattice-of-pairs-at-two-times). Take a greatest-rank sublattice of minimum determinant at each $v$ in the ideal, allowing rank zero with determinant one. Both contractions send the minimizer into the next one. Indeed all orthogonal quotients of the former by primitive sublattices have determinant at most one by testing the kernel, whereas every positive-rank sublattice projected off the latter has determinant strictly above one by lifting and the tie rule. Saturation inside the ideal gives the inclusion. If the initial minimizer is nonzero then by irreducibility the rank grows at every step before it reaches $d$. Thus the minimum determinant at $m$ is at least that of the full ideal at $m+d$, since minimum determinants decrease under the identity contraction.

Passing to the unscaled pair multiplies the full determinant by at least $e^{mH}$ by the exterior power bound for the graph of multiplication by $\alpha^m$. The scaling costs $O(d\ln(2m/d))=o(Z)$ in log volume. Thus (6) gives for the initial minimum determinant $\delta$,

~~~math
       -\ln\delta\le \big((2a-1)Z-\ln[\mathcal O:\mathfrak a]\big)_+
                       +o(Z).
~~~

The [Gaussian count preceding (8)](short-trajectories-at-small-measure.md#varying-the-scale-of-the-counting-metric) bounds the log count at radius $\sqrt d$ by $-\ln\delta+O(d)$. Its proof uses the dual of the minimizing sublattice and the projection of the ambient lattice off it, so applies unchanged with the ideal as ambient lattice. This proves (2), including the full upper bound by taking the unit ideal. The error is independent of the ideal, coset and coloring. Dividing the total count by the maximal coset count proves the image estimate.

This gives a simultaneous restriction at every fixed order of vanishing. It does not prevent the degree and the block length from growing with that order, and does not prove the fixed-color inequality.
