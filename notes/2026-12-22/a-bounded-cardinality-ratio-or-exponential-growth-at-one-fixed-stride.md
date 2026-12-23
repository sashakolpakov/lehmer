# A bounded cardinality ratio or exponential growth at one fixed stride

## A generating function on the original prime cycles

For a nonzero multiplier $x$ modulo a prime let $`Y_m(x)`$ be the number of distinct subset sums of $1,x,\ldots,x^{m-1}$, with $`Y_0=1`$. For a fixed integer $q\ge136$ and $n\ge3$ take the positive **integer**

~~~math
       C_n(q)=
       \min_{p,x}\ \max_{1\le m\le n}
          \left\lceil\frac{Y_m(x)}
                           {Y_{\lfloor m/q\rfloor}(x^q)}\right\rceil ,
       \qquad
       F_q(z)=\sum_{n\ge3} C_n(q) z^n .                              \tag{1}
~~~

Here $p$ has exactly $n$ bits and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. The same $p,x$ must work on **all prefixes**. This uses ordinary counts before taking logarithms. The minimum is directly over the ratios. There is no lattice selection in (1).

**Theorem.** For each such $q$, either $`C_n(q)`$ is eventually constant or $`C_n(q)\to\infty`$. The following are equivalent.

1. There is a uniform positive exponential growth rate for ordinary binary subset sums at every sufficiently large prime and every multiplier of order at least the bit length.
2. For one fixed $q$, the integers $`C_n(q)`$ are unbounded, even just along a subsequence.
3. For one fixed $q$, $`(1-z)F_q(z)`$ is not a polynomial.
4. For one fixed $q$, the radius of convergence of $`F_q`$ is strictly less than one.

One can restrict $q$ to primes, or to any prescribed unbounded set of integers at least 136. If growth fails, every series is a polynomial plus a positive integer multiple of $1/(1-z)$. If growth holds, every sufficiently large fixed $q$ gives exponential growth of the coefficients. These alternatives concern the family as $q$ varies. We have no proof of unboundedness for a single fixed $q$.

## Why the prefix condition gives stabilization

Suppose $`C_n(q)\le C`$ for infinitely many $n$ and a fixed positive integer $C$. Put

~~~math
       L=\min\{l\ge1:2^{l-\lfloor l/q\rfloor}>C\}.
~~~

At each of these inputs with $n\ge L$ there must be a binary collision by length $L$. Cancel the lowest common power and normalize the leading sign. We have $P(x)=0$ modulo $p$ for one monic nonconstant polynomial of degree below $L$, with coefficients in $`\{-1,0,1\}`$ and unit constant term.

There are finitely many such polynomials. On a subsequence take one fixed irreducible monic factor $`P_0`$ with $`P_0(x)=0`$ modulo $p$. Its root $\alpha$ is a nontorsion algebraic unit, since a fixed cyclotomic polynomial would bound the orders. At each fixed length, reduction is eventually faithful on the binary sums. Indeed any nonzero difference at $\alpha$ has nonzero integer norm, divisible by each prime at which it vanishes under reduction. This also applies to the decimated sums as they are a subset. Thus with the same notation for counts in characteristic zero,

~~~math
         Y_m(\alpha)\le C\,Y_{\lfloor m/q\rfloor}(\alpha^q)
                               \le C\,2^{m/q}\quad(m\ge1).           \tag{2}
~~~

Write $`H=\ln M(P_0)`$, $`d=\deg P_0`$. We claim $H\le(\ln2)/q$. To see this, write $H$ as the sum of $`-\ln|z|`$ over contracting conjugates, grouping complex pairs. Each conjugate satisfies $`-\ln|z|<(\ln2)/(q-1)`$ on the contracting side. Otherwise the positions $0,q-1,2(q-1),\ldots$ give distinct sums by dominance of the first differing term at $z$, even at ratio $1/2$ for a finite sum. This contradicts (2) as $m\to\infty$.

If $H>(\ln2)/q$, select one group exceeding $(\ln2)/q$ if possible. Otherwise add groups until the sum $h$ first exceeds $(\ln2)/q$. In either case

~~~math
           (\ln2)/q\lt h\le 2(\ln2)/(q-1)<\tfrac12\ln(49/48).
~~~

Apply the [binary interpolation proof](one-alphabet-for-all-finite-lists-of-simultaneous-readings.md#simultaneous-interpolation) to just these contracting coordinates. The selected roots are closed under complex conjugation. Their real triangular convolution symbol has constant term one and squared coefficient tail $e^{2h}-1\le1/48$. Thus the same rounding gives an infinite binary expansion set of positive volume in this projection. Multiplication by the coordinate roots scales volume by $e^{-h}$. Covering by prefix translates of its $`m`$th iterate gives $`Y_m(\alpha)\ge e^{mh}`$ since equal words at $\alpha$ agree in the selected coordinates. This contradicts (2). We conclude

~~~math
          0\lt H\le(\ln2)/q,\qquad
          d\lt L,\qquad
          \ln C\ge d(1-1/q)\ln2 .                                   \tag{3}
~~~

The degree estimate also follows directly at $m=d$ since $`Y_d(\alpha)=2^d`$.

Now reduce this **one** unit at every sufficiently large bit length. By [the degree-one prime count](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) a positive proportion of the $n$-bit primes admit a reduction $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$, since $`2H<1`$. For every binary difference polynomial $R$ of degree below $n$ nonzero at $\alpha$,

~~~math
  1\le |N_{\mathbb Q(\alpha)/\mathbb Q}R(\alpha)|
        \le n^d e^{nH}<2^{n-1}\le p
~~~

for sufficiently large $n$. Thus **all** equalities up to width $n$ are preserved at once. Equation (2) gives $`C_n(q)\le C`$ at every sufficiently large $n$. Taking the least positive integer bound that recurs infinitely often proves eventual constancy whenever the liminf is finite.

In fact, each fixed integer bound $C$ gives a finite list of possible units, by the collision at $L$. One still needs to check (2) at all widths on a surviving unit. The list depends on $C$.

## When the rate tends to zero

Suppose uniform growth fails. By [identifying the minima](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) there are nontorsion units of arbitrarily small positive log measure. Choose a [strict degree record](../2026-12-19/coefficient-relations-beyond-one-expanding-pair.md#why-these-cases-suffice-at-strict-degree-records) $\alpha$ with log measure $H$ so small that the following fixed-unit count applies to $\alpha$ and every power $\alpha^b$ for $1\le b\le q$. At such a record the powers preserve degree, so their log measures are $bH$ and their numbers of conjugates of modulus one are the same, say $\nu$.

By [the fixed-unit coefficient bound (6)](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#the-coefficient-for-a-fixed-unit), uniformly over this finite list and $k\ge0$,

~~~math
                \ln Y_k(\alpha^b)=kbH+\nu\ln(1+k)+O_{\alpha,q}(1).
~~~

Consequently for every $m\ge1$,

~~~math
     \ln\frac{Y_m(\alpha)}{Y_{\lfloor m/b\rfloor}(\alpha^b)}
           \le bH+\nu\ln b+O_{\alpha,q}(1).
~~~

The linear terms cancel up to the remainder modulo $b$, and the equality of the neutral counts cancels the growing logarithms. This last cancellation is needed for bounded cardinality ratios. Reduction as above gives a bounded value in (1), even with the maximum taken over every $1\le b\le q$ as well as all prefixes. Stabilization now applies.

If uniform growth holds with rate $\gamma>0$, the final prefix alone gives

~~~math
                   C_n(q)\ge e^{n(\gamma-(\ln2)/q)}
~~~

eventually. The root test proves the radius assertion for sufficiently large $q$. Conversely, in the bounded case the integer coefficients stabilize, so the generating function has the stated form. This proves the equivalences.

## The Abel and Tauberian implications

For each fixed $q$ the stabilization proof gives the following additional statement. Give a series with nonnegative coefficients value $+\infty$ where it diverges on the positive axis. Then in the extended reals,

~~~math
            \lim_{z\uparrow1}(1-z)F_q(z)=\lim_{n\to\infty} C_n(q).
~~~

Indeed an eventually constant tail gives its constant in the limit. If $`C_n(q)\to\infty`$, bound a tail below by any fixed positive integer and sum its geometric series. In particular bounded normalized Abel values on any one sequence approaching one force an eventually constant integer tail. The step from recurrent bounded values to a constant tail uses the short polynomial and the reductions at every large bit length. Positivity alone would allow sparse unbounded spikes.

## A finite comparison for growing bounds

There is an absolute constant $A$ with the following property. Use $L=L(C,q)$ as above and put

~~~math
                      N(C,q)=\lceil A q^2 L\ln(2L)\rceil .
~~~

For each $n\ge N(C,q)$, the condition $`C_n(q)\le C`$ is equivalent to a test on a single finite list independent of $n$.

* Take the nontorsion roots $\alpha$ of all monic polynomials of degree below $L$ with coefficients in $`\{-1,0,1\}`$ and unit constant term. Retain only those with log measure at most $\lambda=\tfrac12\ln(49/48)$.
* Test whether one retained root satisfies $`Y_m(\alpha)\le C Y_{\lfloor m/q\rfloor}(\alpha^q)`$ for every $1\le m\le n$.

Consequently a single value $`C_n(q)>C`$ at or above this threshold proves $`C_k(q)>C`$ at **every** $k\ge n$. The threshold involves absolute constants from a prime-counting theorem and we do not give them numerical values.

For the forward direction take the collision at $L$ and choose an irreducible factor as before, this time just at the current prime. Its degree $`d<L`$ excludes any cyclotomic factor vanishing at $x$. Indeed for order $r$ the degree is $`\varphi(r)\ge r/(1+\log_2 r)`$ by bounding the $`i`$th prime divisor below by $i+1$. Here $r\ge n$ would give degree at least $L$ for large enough $A$.

Initially $H\le\tfrac12\ln L$ by Jensen and Parseval on the short collision polynomial. Take $M=2q^2 L$. For a difference on the first $M$ positions its nonzero norm is at most

~~~math
             M^d e^{MH}\le\exp(O(q^2 L\ln(2L)))< 2^{n-1}.
~~~

Thus the prefix comparison at length $M$ transfers, and

~~~math
     M^{-1}\ln Y_M(\alpha)
      \le(\ln C)/M+(\ln2)/q
      <(\ln2)(1/(2q^2)+1/q)<(\ln2)/(q-1).
~~~

The spaced positions argument again bounds each contracting contribution by $(\ln2)/(q-1)$. If $H>\lambda$, add conjugation blocks until the sum first exceeds $(\ln2)/(q-1)$, first taking a single block if one already exceeds it. The sum is at most $`2(\ln2)/(q-1)<\lambda`$. Binary interpolation on these coordinates contradicts the last display. We now have $H\le\lambda$, so $`n^d e^{nH}<2^{n-1}`$ uniformly. This transfers all remaining comparisons.

For the reverse direction we detail the uniformity of [the reducing prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment). In $K=\mathbb Q(\alpha)$ the absolute discriminant $\Delta$ satisfies

~~~math
            \ln(\Delta d^d)\ll d\ln(2d)\ll n/A
~~~

by Hadamard and $H\le\lambda$. Use [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) for the identity extension of $K$ at $X=2^n$ and $X/2$. The relative errors against the corrected main terms can be made smaller than any prescribed absolute constant by taking $A$ large, since both $(\ln X)/\ln(\Delta d^d)$ and $(\ln X)/d$ are at least a constant times $A$.

As in that estimate let $`a_X=1-X^{\beta-1}`$ for a subtractive exceptional zero $\beta$, and $`a_X=1`$ otherwise. The main term difference is $`\asymp a_X X/\ln X`$ by integrating its derivative on the dyad. Each main term is $`O(a_X X/\ln X)`$, using the integral from $X^\beta$ to $X$ in the subtractive case with $\beta\ge1/2$. By (1.4), $`a_X\ge \exp(-O(d\ln(2d)))`$. Thus the dyad contains more prime ideals than the $O(d\sqrt X)$ of higher residue degree. A degree-one prime gives a reduction of $\alpha$, and its order is at least $n$ since $`2^d e^{nH}<2^{n-1}`$ bounds the absolute norms of $\alpha^i-1$ for $`1\le i<n`$. Again $`n^d e^{nH}<2^{n-1}`$ preserves all binary equalities. This proves the finite comparison.

## Nonnegative increments without taking a running maximum

For fixed $q$ define

~~~math
  U_n=\left\lfloor \exp(n/(\ln n)^2)\right\rfloor,\qquad
  B_n=\min(C_n(q),U_n).
~~~

For all sufficiently large $n$,

~~~math
                          B_n\le B_{n+1}\le 2B_n.                    \tag{4}
~~~

Indeed $`N(2U_{n+1},q)=o(n)`$ and $`U_n\le U_{n+1}\le2U_n`$ eventually. If $`C_{n+1}(q)\le U_{n+1}`$, its finite comparison applies also at $n$ by discarding the last prefix. This proves the first inequality, including the trivial case $`C_{n+1}(q)>U_{n+1}`$.

If $`C_n(q)<U_n`$, its witnessing unit satisfies the next prefix comparison with bound $`2C_n(q)`$ since the numerator at most doubles and the denominator is nondecreasing. The list only enlarges when the bound doubles, so the reverse implication at $n+1$ proves the second inequality. When $`B_n=U_n`$ the cutoff gives it directly.

Thus $`\sum_{n\ge3}(B_{n+1}-B_n)z^n`$ converges in the open unit disk and has eventually nonnegative integer coefficients. Under failure of growth it is a polynomial at every fixed $q$. Under uniform growth it differs from $`\sum_{n\ge3}(U_{n+1}-U_n)z^n`$ by a polynomial at every sufficiently large fixed $q$. Equivalently it remains to force infinitely many strictly positive increments at one fixed $q$.
