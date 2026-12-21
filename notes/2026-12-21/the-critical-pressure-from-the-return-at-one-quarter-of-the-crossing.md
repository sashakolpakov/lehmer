# The critical pressure from the return at one quarter of the crossing

## The loss in changing the parameter

Use the [first crossing of the ordered return probabilities](one-return-probability-determines-the-scale-of-every-band-energy.md#the-two-counts). Thus $W$ is the limiting value per position of $\ln((2e)^{2k}R_k)$, where $k$ is the first index with $R_{4k}\ge e^{-4k}$. For the scalar pressure $P$ put $f(z)=z-P(z)$, $f(2t)=t$ with $t>0$ and $E=P(t)$. Then $W\asymp E$ and $t\sim H=\ln M(\theta)$ for small $H$. All limits in width or prime size precede the small-$`H`$ estimates.

We show

~~~math
    \boxed{\begin{aligned}
       f(z)-t&\ll E\ln(2+z/t) &&(z\ge2t),
       \\ W&\ll P(H)\ll W\big(1+\ln\ln(eH/W)\big).
    \end{aligned}}                                                     \tag{1}
~~~

The factor in parentheses is at most $O(1+\ln\ln(1/H))$. When a real conjugate carries all the expansion we will calculate $W$ to leading order.

## Increasing the precision of the tilt

Fix the unit with $H$ small. For a reduction at an $n$-bit prime use

~~~math
      U(u)=\sum_{i\lt n}(1-\cos(2\pi ux^i/p)),\qquad
      F_n(z)=-\ln\mathbb E e^{-zU}.
~~~

Thus $F_n(z)/n\to f(z)$ at each fixed $z$. Give $Y$ the law proportional to $e^{-2t U}$ on the cycle. By concavity of $F_n$ and (3) of the [scalar comparison](one-return-probability-determines-the-scale-of-every-band-energy.md#where-to-evaluate-the-exponential-moment),

~~~math
        \mathbb E U(Y)=F_n'(2t)\le\frac{F_n(2t)-F_n(t)}t
                             \le n(E+o(1))/t.
~~~

Each individual summand has expectation at most $(E+o(1))/t$ at all indices at distance at least $\lceil\sqrt n\rceil$ from both ends. Indeed, for a fixed such index reduce the tilt to an interval of length $\lceil\sqrt n\rceil$ containing it. This can only increase its expectation by [nonnegative correlations](intervals-and-selected-powers-at-the-half-bit-bound.md#positive-correlations-and-the-interval-estimates). Average over the possible placements. By translation the result is the average on that shorter interval, to which the same secant estimate applies. The shorter integral has the same limiting rate per site by the [grid coupling](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#uniform-coupling-to-the-prime-grid), using just the first $\lceil\sqrt n\rceil$ sites of the rounded orbit. As $E/t\to0$, the interior expectations are smaller than $10^{-9}$ for small enough $H$ and then large enough $n$.

In nats the entropy satisfies

~~~math
    \mathsf H(Y)=\ln p-F_n(2t)+2t\mathbb E U(Y)\ge\ln p-nt-o(n).
~~~

Moreover every combination $D$ of copies of $Y$ with integer coefficients of total absolute value at most four has $\mathsf H(D)\le\mathsf H(Y)+O(nE)+o(n)$. Indeed $\sqrt U$ is subadditive by the triangle inequality for the vector of character differences from one. Thus $\mathbb E U(D)\le16\mathbb E U(Y)$, and nonnegativity of relative entropy against the law of $Y$ gives the claim.

For each sufficiently large fixed integer $r$, use the [multiplier lists and final powers of two](all-integer-alphabets-from-the-half-bit-deficit.md#the-laplace-transform-at-every-higher-precision). They give a random frequency $D_r$ with

~~~math
      \ln p-\mathsf H(D_r)\le nt+O(rnE)+o(n),\qquad
      \mathbb E U(D_r)\ll e^{-cr} nE/t+o(n).
~~~

Here are the hypotheses in this application. Observe $aY+Y_a$ with independent fresh copies of the noise $Y$ at every list entry. The entropy bound for four signed copies bounds the information revealed by $O(rnE)+o(n)$, by subtracting earlier observations as in (6) of the linked proof. Take the difference of two conditionally independent samples from the posterior of $Y$. Its entropy is at least the conditional entropy of $Y$. At each interior site with original expected deficit $v_i$, the probability that either sample has too many large noises is $O(v_i e^{-cr})$ by (9) there, using $v_i\le10^{-9}$. On joint success the phase difference lies within $2^{-r}$ turns of zero. The last multiplier $2^{r-3}$ then enlarges that distance without wrapping, so the good-event contribution to expected squared distance is $O(4^{-r}v_i)$. Summing and bounding the two end intervals trivially proves the second estimate.

By the entropy inequality, for any fixed $z\ge2t$,

~~~math
       F_n(z)\le\ln p-\mathsf H(D_r)+z\mathbb E U(D_r).
~~~

Choose $r=\lceil C\ln(2+z/t)\rceil$, take $n$ to infinity and obtain the first line of (1).

## Returning to the critical value

The [near-maximal frequency tail (2)](../2026-12-20/return-counts-from-linear-time-and-the-near-maximal-frequency-tail.md#statement) gives $H-I(1-u)\le C H u\ln(e/u)$ for $0<u<1$ by taking the width limit at the fixed unit. Here $I$ denotes the modulus tail cost. Consequently

~~~math
     H-f(z)\le\max_{0\le u\le1}\{C H u\ln(e/u)-zu\}
                         =C H e^{-z/(CH)} .
~~~

Take $z=C' H\ln(eH/E)$ for a sufficiently large absolute constant $C'$. This gives $H-f(z)=O(E)$. Since $P$ is nondecreasing and 1-Lipschitz,

~~~math
      E\le P(H)\le E+H-t\ll E(1+\ln\ln(eH/E)).
~~~

Use $E\asymp W$ and $E\gg H^2$ to finish (1).

## A real conjugate carrying all the expansion

If a real conjugate has modulus $e^H$, then for each fixed $0<\epsilon<1/4$ we have

~~~math
   \boxed{P(H)=H^2/4+O_\epsilon(H^{3-\epsilon}),\qquad
                       W=H^2/8+O_\epsilon(H^{3-\epsilon}).}          \tag{2}
~~~

Indeed write $B(z)=\ln I_0(z)$ with $I_0$ the modified Bessel function. The [scalar transition estimate](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) gives $P(z)=\max(B(z),z-H)+O_\epsilon(H^{3-\epsilon})$. For a negative conjugate use the sign reversal at odd sites in the return expansion. Taking $z=H,2t$ gives the first assertion and $t=H+O_\epsilon(H^{3-\epsilon})$. The independent [estimate above the transition](a-cubic-error-for-returns-at-an-expanding-real-conjugate.md#a-bound-to-every-fixed-order) gives higher fixed orders farther out.

Let $\tau-B(\tau)=H$, so $\tau=H+H^2/4+O(H^3)$. By (7) of the [first crossing argument](one-return-probability-determines-the-scale-of-every-band-energy.md#recovering-a-coefficient-and-locating-the-first-crossing), $`q_*=\lim 4k/n=t+O(E^2/t)=H+O_\epsilon(H^{3-\epsilon})`$. We have $W\ge E/2=H^2/8+O_\epsilon(H^{3-\epsilon})$. For the reverse bound use $I(v)\ge\tau v-P(\tau)$ in the minimum defining $`b(q_*/2)`$. Minimizing at $`v=q_*/(2\tau)`$ gives

~~~math
        W\le P(\tau)+(q_*/2)\ln(q_*/\tau)
                      =H^2/8+O_\epsilon(H^{3-\epsilon}).
~~~

In particular the logarithm of the gain in the shorter ordered return is asymptotic to $2k^2/n$ in these successive limits. A linear gain in $k$ would therefore rule out the small Salem sequence.
