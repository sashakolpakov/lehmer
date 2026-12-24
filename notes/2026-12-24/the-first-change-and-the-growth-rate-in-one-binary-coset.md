# The first change and the growth rate in one binary coset

## Two observations in the prime field

For an $n$-bit prime $p$ put

~~~math
       A_m(x)=\sum_{i=0}^{m-1}\{0,x^i\},\qquad s_n(x)=\frac{\ln|A_n(x)|}{n}.
~~~

Take $r$ odd, $D=n/r\to\infty$, $D\le 3\ln n$, and a full coset $`C=\{x:x^r=b\}`$ of $r$ elements in $`\mathbb F_p^\times`$, all of order at least $n$. Assume $`\mathop{\mathrm{ord}}_p b>\sqrt p/n^2`$. The orders in the [composite coset test](a-binary-collision-test-on-larger-composite-cosets.md#a-question-about-two-ordinary-words) with $k\le\ln\ln n$ satisfy this size condition on $D$.

For each $x\in C$ let $`w_x`$ be the first width at which two binary words agree at $x$ and disagree somewhere on $C$. Put $`w=\min_{x\in C} w_x`$. Make two observations.

1. Two distinct binary words of width $\lfloor\sqrt D\rfloor$ agree at $b$.
2. Every member of $C$ gives exactly the same partition of the binary words through width $150n$, that is, $w>150n$.

**Theorem.** Outside $O(2^n/n^4)$ primes at each length, simultaneously for all these cosets and every $x\in C$,

~~~math
 \boxed{\displaystyle
       \frac{w_x}{n}\,s_n(x)=\ln2+O\left(\frac{(\ln D)^4}{\sqrt D}\right).} \tag{1}
~~~

[Prescribing several agreements](#prescribing-several-agreements-removes-the-exceptional-primes) gives a version at **every prime**. For any $a=\lceil\ln n\rceil$ prescribed members replace $`w_x`$ by the first width of a changing collision agreeing on them all, divided by $a$. The same error applies.

Equation (1) also holds with $w$ in place of $`w_x`$. The upper inequality holds at every prime. Thus a single pair changing anywhere by width $cn$, for fixed $c$, gives at **every** member

~~~math
                       |A_n(x)|\ge 2^{\,n/c-o(n)}
~~~

outside the same exceptional set. The estimate is for the original binary sums.

Both observations can be imposed in the [equivalent binary test (2)](a-binary-collision-test-on-larger-composite-cosets.md#a-question-about-two-ordinary-words). In the first one, $\lfloor\sqrt D\rfloor$ may be replaced by **any** positive integer $h(n)\le\sqrt D$ tending to infinity, however slowly. Thus uniform exponential growth is equivalent to a bounded $w/n$ on this restricted family, or to a uniform positive lower bound for $`s_n(x)`$ on it. The quantifiers for a single order are given below.

## Growth at every prime from one row relation

First we give a lower bound needing neither the second observation nor any prime exceptions. Suppose $x$ has order at least $n$, $m\to\infty$, $rm\le n$ and two distinct binary words of width $m+1$ agree at $x^r$. No coset or parity hypothesis is needed here. Then

~~~math
       \boxed{\displaystyle
           s_n(x)\ge\left(\frac94-o(1)\right)
                     \left(\frac{\ln\ln m}{\ln m}\right)^3.}          \tag{2}
~~~

For the composite test we can take $m=\lfloor D\rfloor$ for a collision on that row. Under the first observation alone we can take $m=\lfloor\sqrt D\rfloor$, and for the more restrictive test below we can take $m=h(n)$, however slowly it grows.

Indeed on a violating sequence $`s=s_n(x)\to0`$. The [two-stride lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives a nontorsion unit $\gamma$ reducing to $x$ with log measure at most $s$ and degree

~~~math
              d_\gamma\ll n s^{4/3}/\ln(1/s).
~~~

Write $F$ for the signed row difference. If $F(\gamma^r)\ne0$ its integral norm has log modulus at least $\ln p$, but at most

~~~math
           ns+d_\gamma\ln(m+1)=o(n)
~~~

since $s\ll(\ln\ln m/\ln m)^3$. Hence $\alpha=\gamma^r$ has degree at most $m$. The relative norm $\lambda$ of $\gamma$ down to $\mathbb Q(\alpha)$ is a nontorsion unit, because $\lambda^r=\alpha^{[\mathbb Q(\gamma):\mathbb Q(\alpha)]}$. Its degree is at most $m$ and grouping the conjugates gives $\ln M(\lambda)\le\ln M(\gamma)$ by the triangle inequality on the log moduli. Applying the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) at degree at most $m$ proves (2), with bounded degrees covered by finiteness at bounded measure.

## Why the whole substitution is irreducible

Return to the two observations. Let $Q$ be an irreducible monic factor of the first signed difference vanishing at $b$, after removing any power of the variable. Its endpoints are units. A root $\alpha$ is nontorsion by the order bound and $\varphi(j)\ge\sqrt{j/2}$. Put

~~~math
                  d=\deg Q\le\sqrt D,\qquad H=\ln M(Q).
~~~

Initially $H\le\frac12\ln D$ by the coefficient norm. For every row of length at most $D^2$ the binary partition at $b$ is exactly the one at $\alpha$. In fact the log modulus of any nonzero resultant of a signed difference with $Q$ is at most $D^2 H+2d\ln D=o(n)$.

By the [row injection (7)](a-binary-collision-test-on-larger-composite-cosets.md#the-upper-bound-at-the-same-order), whenever $`mr<w_x`$, the $r$ row values in width $mr$ can be chosen independently and their tuple is uniquely recoverable from the sum at $x$. In particular for $m=\lfloor150D\rfloor$,

~~~math
                 \ln |A_m(\alpha)|\le (\ln p)/r\lt D\ln2 .
~~~

To avoid any rounding loss at the cutoff, use the individual row lengths $\lfloor150D\rfloor,\lceil150D\rceil$ at width $150n$. Their log counts sum to less than $n\ln2$. At least one length thus has log count per position less than $(\ln2)/150$. The [binary volume theorem and converse](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $`H<1/50`$ and $`\ln |A_j(\alpha)|\ge jH`$ at every length. In particular $H\le(\ln2)/150$. The degree estimate gives $1/H\ll(\ln D)^3$. Counting row tuples now at width $n$, with the [embedding box estimate](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset) for the upper bound, yields

~~~math
            H\le s_n(x)\le H+O(d\ln D/D)\qquad(x\in C).              \tag{3}
~~~

Suppose $Q(T^r)$ were reducible. By the [odd prime step argument](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset) we would have $\alpha=\theta^q$ for some prime $q\mid r$ and $\theta\in\mathbb Q(\alpha)$. This unit has degree $d$ and log measure $H/q$. Reduce at a prime sending $\alpha$ to $b$. Such a prime exists by lying over the evaluation ideal of $\mathbb Z[\alpha]$. All roots of $T^q-b$ are in $`\mathbb F_p`$ and occur as $x^{r/q}$ for $x\in C$. Choose $x$ giving the reduction of $\theta$. Group its first $n$ positions into $r/q$ rows. Reduction can only decrease the number of possible values, so the embedding box estimate gives

~~~math
       s_n(x)\le H/q+O\left(\frac{d\ln(2qD)}{qD}\right)
                 \le H/3+O(d\ln D/D).
~~~

This contradicts (3) since $d\le\sqrt D$ and $1/H\ll(\ln D)^3$. Thus $Q(T^r)$ is irreducible. This argument uses agreement already observed in the prime field and holds without any exceptional set.

## The first change at each member

If we take $m=1+\lfloor D\ln2/H\rfloor$, then $m\le D^2$ eventually and the binary row count at $b$ has logarithm at least $mH>D\ln2$. Injection fails at every prescribed member by pigeonholing. A pair of different row tuples cannot agree everywhere on $C$, since their difference gives a nonzero polynomial of degree less than $r$ in the row index representation. Thus

~~~math
                   w_x H/n\le\ln2+H/D .                              \tag{4}
~~~

For the other direction take

~~~math
       v=\left\lfloor\frac{n\ln2-C_1rd\ln D}{H}\right\rfloor
~~~

with a sufficiently large absolute $`C_1`$. Count distinct vectors of $r$ signed row values at $\alpha$ through width $v$. The maximum row length is $O(D(\ln D)^3)$ and the [row count (6)](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset) with digit bound one gives at most

~~~math
                    2^n \exp(-2rd\ln D)
~~~

vectors. For each nonzero vector take one signed representative. Its resultant with $Q(T^r)$ is nonzero by irreducibility, and its log modulus is at most $vH+rd\ln v=O(n\ln n)$. Exclude all prime divisors of these integers in the interval. Equal vectors give the same readings on $C$ by reduction, and the zero vector vanishes everywhere. Outside the excluded primes $`w_x>v`$ simultaneously.

This exclusion is uniform. There are at most $n$ orders to check and at most $`\sqrt D\,3^{1+\sqrt D}`$ candidate factors at each. We only use the factors satisfying the established height bounds and irreducibility. Since $D\le3\ln n$ and $r\ge n/(3\ln n)$, the union costs $O(2^n/n^4)$ primes, even $`O_B(2^n/n^B)`$ for each fixed $B$. Together with (3) and (4) this proves (1). More precisely

~~~math
      \left|\frac{w_x H}n-\ln2\right|\ll\frac{d\ln D}D .
~~~

## Prescribing several agreements removes the exceptional primes

Take any $U\subset C$ of size $1\le a\le\lfloor r/2\rfloor$. Let $`w_U`$ be the first width with two words agreeing at **every** member of $U$ and disagreeing somewhere on $C$. For the same two observations, at **every** prime we have

~~~math
 \boxed{\displaystyle
  \left|\frac{w_U}{an}s_n(x)-\ln2\right|
      \ll \frac{d\ln n}{aD}+\frac{d(\ln D)^4}D
                         \qquad(x\in C).}                            \tag{5}
~~~

For $a=\lceil\ln n\rceil$ the right side tends uniformly to zero. One can take the first $a$ members in increasing order of their integer representatives, or minimize over $U$.

For the upper bound use $m=1+\lfloor a D\ln 2/H\rfloor$. Now a nonzero row resultant has log modulus at most

~~~math
                  mH+d\ln m\le \tfrac12 n\ln2+o(n)<\ln p,
~~~

so the full row partition still lifts. There are more than $p^a$ vectors of row values since their number is at least $e^{rmH}$. Two agree on $U$ and must disagree somewhere. Thus $`w_U H/(an)\le\ln2+H/(aD)`$.

For the lower bound let $F$ be a witnessing signed difference. It cannot be divisible by $Q(T^r)$, since then it would vanish on all of $C$. By irreducibility the resultant is nonzero, and

~~~math
     p^a\mid\mathop{\mathrm{Res}}(Q(T^r),F),\qquad
               a\ln p\le w_U H+rd\ln w_U .                          \tag{6}
~~~

Indeed the quotient of $\mathbb Z[T]/(Q(T^r))$ by the image of multiplication by $F$ has cardinality the absolute resultant. It maps onto $`\mathbb F_p^U`$ by evaluation, since interpolation gives surjectivity and $F$ vanishes on $U$. The upper bound already gives $`\ln w_U=O(\ln n)`$. Divide (6) by $an$ and use (3) to prove (5).

In particular, putting $a=\lceil\ln n\rceil$, a width bound $`w_U\le c an`$ proves $`|A_n(x)|\ge2^{n/c-o(n)}`$ at every member with no prime exclusion. At that first width **any** witnessing difference vanishes at only $(1+o(1))a$ members. Indeed use (6) with the actual number of zeros on the left and keep the upper bound obtained with $a$.

## Restricting the test

Use the [single order](a-binary-collision-test-on-larger-composite-cosets.md#one-prescribed-order-and-a-bound-for-binary-words) with $k=\lfloor\sqrt{\ln\ln n}\rfloor$ and keep only cosets consisting of squares, with the stated order bound. Any discards allowed in [the composite test (1)](a-binary-collision-test-on-larger-composite-cosets.md#a-question-about-two-ordinary-words) are still permitted.

Suppose growth fails. Fix any $c>150$. Take a **fixed** nontorsion unit $\alpha$ with $`H<\ln 2/(2c)`$ that has no $q$-th root in its own field for any prime $q$. Such a unit can be obtained by taking a maximizer of $V(y)$ at a sufficiently large fixed $y$ in the [quantitative theorem](a-binary-collision-test-on-larger-composite-cosets.md#a-quantitative-version-with-larger-digits). For all sufficiently large $n$ the [prime supply proof](a-binary-collision-test-on-larger-composite-cosets.md#prime-supply-with-a-small-squarefree-part) applies to this same unit, taking $y'=\lfloor k/A\rfloor$ there, since its degree and discriminant are fixed. The order exclusion and signed row count through width $\lceil cn\rceil$ apply as before. Indeed $`cnH+O_\alpha(r\ln D)<(3/4)n\ln 2`$ eventually. More primes than the permitted discards have cosets with $w>cn$ and $`s_n(x)\le H+o(1)`$ by (3) or direct row counting.

There is a nonzero signed difference at $\alpha$ of some **fixed** width. The embedding bound gives fewer than $2^m$ binary values for large fixed $m$, since $`H<\ln2`$. Its reduction gives the first observation for every prescribed $h(n)\to\infty$, eventually. This proves the necessary failure on the restricted family. Conversely uniform growth immediately bounds $`s_n(x)`$ below, and (3)–(4) then bound $w/n$ above at every prime. By (5) with $a=\lceil\ln n\rceil$, a bounded $`w_U/(an)`$ on the restricted family is equivalent as well.

The number of prescribed members can even grow arbitrarily slowly if we choose the order accordingly. Fix any integer sequence $a=a(n)\to\infty$ with $a\le L=\ln\ln n$. In the composite test take

~~~math
          k=\lfloor L/\sqrt a\rfloor,\qquad
          h=\lfloor a^{1/4}\rfloor .
~~~

Then $r\asymp n\sqrt a/\ln n$, $d\le h$, and the first error in (5) is $O(a^{-1/4})$. The proof using a fixed unit still applies since $k\to\infty$ and $h\to\infty$. Thus even for this choice the all-prime test on $`w_U/(an)`$ is equivalent to uniform growth.
 The estimate (2) is positive but still tends to zero, and the required absolute bound remains open.
