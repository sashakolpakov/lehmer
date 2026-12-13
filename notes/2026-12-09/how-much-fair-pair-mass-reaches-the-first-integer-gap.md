# How much fair pair mass reaches the first integer gap?

At an odd prime $p$ put $n=\lfloor\log_2 p\rfloor$ and fix $0\ne y\in\mathbb F_p$. Write $W(y)=\sum_{i<n}\epsilon_i y^i$ for independent fair binary digits. For an independent copy $W'$ set
```math
 c=\Pr(W(y)=W'(y)),\qquad E=-\ln c,\qquad
 Q_y(t)=\Pr\big(n<|W(y)-W'(y)|_p\le t\big),
```
where $|u|_p$ is the circle distance to zero. Let $T_*$ be the least integer $t\le(p-1)/2$ for which $Q_y(t)\ge c$, with default $T_*=p$. This tests the total probability of word pairs reaching an intermediate integer. The [first-gap criterion](the-first-integer-gap-between-ordinary-subset-sums-in-the-prime-circle.md) tests the existence of a single pair.

On a single density-one set of primes, at every sufficiently large $p$ and **simultaneously for every nonzero multiplier**,
```math
  \frac{p c^2}{C n^5}\le T_*\le 8(n+1)p c ,
  \qquad E-O(\ln(2n))\le\ln(p/T_*)\le2E+O(\ln(2n)).                 \tag{1}
```
The upper bound on the radius holds at every prime. More generally, on those density-one primes, for every integer $1\le t\le p$,
```math
             (c-2^{-n})Q_y(t)\le C n^5 t/p .                              \tag{2}
```
The subtracted probability is the chance that the two binary words coincide as strings. No restriction on multiplicative order is needed in (1) or (2).

## Averaging one integer resultant

Use a dyad $X=2^n\le p<2X$. Let $F$ and $G$ be independent differences of fair binary-word polynomials, each of width $n$. For each nonzero $F$ strip its initial zero coefficients to obtain $F_0$. Its leading and constant coefficients have absolute value one. Every complex root of $F_0$ belongs to a monic irreducible unit factor, which has at least one conjugate of modulus at most one. If $u$ is an integer with $|u|>n$, then $F_0$ and $G-u$ have no common complex root. Indeed at that conjugate the absolute value of the signed sum $G$ is at most $n$. Thus $\operatorname{Res}(F_0,G-u)$ is a nonzero integer. A constant $F_0$ has no nonzero modular root and can be omitted.

For $|u|\le2X$ the logarithm of the absolute resultant is $O(n\ln(n+2X))$, by the row norm bound on the Sylvester determinant using $\|F_0\|_2\le\sqrt n$ and $\|G-u\|_2\le |u|+\sqrt n$. It therefore has at most $O(n)$ prime divisors in this dyad. At a given $p$, if $F(y)=0$ and $G(y)=u$, that prime divides the resultant, for any choice of nonzero $y$.

For each $p$ independently choose a multiplier maximizing the product on the left of (2) at the specified $t$. The product is the probability of the two independent events $F\ne0,F(y)=0$ and $n<|G(y)|_p\le t$. For any realized $F,G$ with $F\ne0$, each prime where both occur divides one of the nonzero resultants just bounded, for some integer $u$ with $n<|u|\le t$. Summing over $u$ and taking expectations shows
```math
       \sum_{X\le p<2X}\max_{y\ne0}(c_n(y)-2^{-n})Q_y(t)\le Cnt
                  \qquad(1\le t\le2X).
```
For a dyadic $t$ discard primes where the summand exceeds $n^5t/X$. At most $O(X/n^4)$ primes are discarded. Summing over the $O(n)$ dyadic choices costs $O(X/n^3)$ per prime dyad, which gives a density-zero exceptional set by the prime number theorem. Rounding a general radius up to a power of two and using $p<2X$ proves (2).

## A bound in the other direction at every prime

Write $\mu$ for the distribution of $W(y)$. Cauchy–Schwarz gives $\sum_z\mu(z)\mu(z+h)\le c$ for every $h$. Thus distances at most $n$ have total probability at most $(2n+1)c$. For an integer $t\le(p-1)/2$, split the integer representatives of the circle into $\lceil p/(t+1)\rceil$ consecutive intervals of size at most $t+1$. Independent samples land in the same interval with probability at least the inverse of this count. Consequently
```math
               Q_y(t)\ge \frac1{\lceil p/(t+1)\rceil}-(2n+1)c.          \tag{3}
```
Take $t=\lfloor4(n+1)pc\rfloor$. If $t\le(p-1)/2$, the first term is at least $(t+1)/(2p)>2(n+1)c$. Otherwise $8(n+1)pc\ge p$, which also proves the upper bound in (1), including the default. For the lower bound, apply (2) at the first qualifying radius if $c\ge 2^{1-n}$, so $c-2^{-n}\ge c/2$. When $c<2^{1-n}$ we have $p c^2<8/2^n$ and the lower bound follows from $T_*\ge1$. If the default applies, $T_*=p$ already gives the lower bound.

## Equivalence to growth in the original prime group

Let $K$ be the number of distinct ordinary sums. Cauchy–Schwarz gives $K\ge1/c$. Conversely, choose the lexicographically least word representing each of the $K$ values. Any set $I$ of positions shattered by these representatives has distinct subset sums: if two different bit assignments on $I$ gave the same sum, a representative realizing the larger assignment could be reduced lexicographically while its other bits stay fixed. Conditioning the fair bits outside $I$ now bounds each endpoint probability by $2^{-|I|}$, so also $c\le2^{-|I|}$. The Sauer–Shelah lemma therefore gives
```math
                K\le \sum_{i=0}^{\lfloor E/\ln2\rfloor}\binom ni .
```
For $E/(n\ln2)\le1/2$, the logarithm of the right side is at most $n H_{\rm bin}(E/(n\ln2))$, where $H_{\rm bin}(u)=-u\ln u-(1-u)\ln(1-u)$. This proves that a uniform positive exponential support rate is equivalent to a uniform positive collision-entropy rate. [Canonical representatives and shattering](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md#lifting-just-the-shortest-relation)

It follows that the finite cyclic formulation of Lehmer is equivalent to the following assertion: for some $\epsilon>0$ on a density-one set of primes, **every** multiplier of order greater than $p^{1/3}$ has $Q_y(\lfloor p^{1-\epsilon}\rfloor)\ge c_n(y)$. Indeed (1) turns a lower bound for $E$ linear in $\ln p$ into the stated radius, allowing a smaller fixed exponent, and conversely bounds $E$ from below by $(\epsilon/2)\ln p-O(\ln\ln p)$. The dyadic estimates prove this equivalence and leave the uniform hitting assertion open. [Original finite-field criterion and the order cutoff](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

## Finite checks

Exact enumeration tested (3), the every-prime bound for $T_*$ and the shattering bound on $K$ for all 3,222 pairs of primes $5\le p<180$ and nonzero multipliers, covering 166,634 radii strictly above $n$. The default $T_*=p$ occurred at 82 of these marks. A separate check computed 5,616 signed-polynomial resultants at width three, for $4\le|u|\le7$, and verified nonvanishing and the divisibility implication at all 360 incidences at $p=11,13$. These checks concern the finite identities and estimates used in the proof.

For a larger example take $p=65537$, $y=256$, $n=16$. Its four successive directions are $1,256,-1,-256$, repeated four times. Counting the independent binary words gives $K=81$ and $c=41409225/1073741824$. The fair annulus has mass $4922775/134217728$ through radius 253 and $10648495/134217728$ through radius 254, so $T_*=254$. This small-order example tests the assertion for unrestricted multipliers in (1).
