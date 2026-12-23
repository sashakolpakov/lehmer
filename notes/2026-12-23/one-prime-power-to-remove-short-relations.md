# One prime power to remove short relations

## A polynomial bound for the exponent

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ such that no quotient of distinct conjugates is a root of unity. Write $H=\ln M(\alpha)$ and $h=H/d$ for its absolute logarithmic height. The hypothesis ensures that every nonzero power $\alpha^j$ still has degree $d$ and height $`|j|h`$.

**Theorem.** For every integer $r\ge2$ and every prime $q$ satisfying

~~~math
                       q\ge 2^{14}r^3\ln r ,
~~~

we have

~~~math
       \boxed{\displaystyle F(\alpha^q)\ne0
           \quad\text{for every nonzero }F\in\mathbb Z[T]
                      \text{ with }\|F\|_1\le r .}                    \tag{1}
~~~

Here the cost $`\|F\|_1`$ is the sum of the absolute values of the coefficients. There is no degree restriction on $F$. The conclusion persists after replacing $\alpha^q$ by any further positive power, since substitution of $T^v$ preserves the cost. By [Bertrand's postulate](https://mathworld.wolfram.com/BertrandsPostulate.html) we can take $q=O(r^3\ln r)$.

The [earlier construction](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#descent-through-prime-powers) uses repeated descent to produce a Vandermonde system, at the cost of an exponent exponential in $r$. Here a single descent makes the height of every term small. We then use a sharper version of the [angular argument for short intervals](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#short-intervals-of-exponents).

## An angular estimate uniform in the power

First we show

~~~math
                       \frac{\ln(2d)}d\le108H .                        \tag{2}
~~~

Take primes $`3d<p<6d<l<12d`$ by Bertrand's postulate. Form the three lists of conjugates of $\alpha,\alpha^p,\alpha^l$. They have $d$ distinct entries each and are disjoint by the height identity and positivity of $h$. In the Vandermonde product on their union each within-list product has magnitude at least one by the nonzero integral discriminant. The cross product between the last two lists also has magnitude at least one by the nonzero integral resultant.

For the minimal polynomial $P$ of $\alpha$, the difference $P(\alpha^p)-P(\alpha)^p$ belongs to $p\mathbb Z[\alpha]$ by Frobenius. Hence the cross product between the first two lists, equal up to sign to the norm of $P(\alpha^p)$, has magnitude at least $p^d$. Likewise the first and third lists give at least $l^d$. By Hadamard, bounding the row for a conjugate $z$ by $`\sqrt{3d}\max(1,|z|)^{3d-1}`$, we obtain

~~~math
      (18d^2)^d\le (pl)^d
         \le(3d)^{3d/2}\exp((3d-1)(1+p+l)H).
~~~

Since $1+p+l\le18d$ and $\ln(18d^2)-\tfrac32\ln(3d)\ge\tfrac12\ln(2d)$, this proves (2).

For $j\ne0$ let $`z_i=r_i e^{\mathrm i\theta_i}`$ be the conjugates of $\alpha^j$. Put $`b=|j|h`$ and reflect the outside points into the closed disk by using

~~~math
                         w_i=e^{-|\ln r_i|} e^{\mathrm i\theta_i}.
~~~

We have

~~~math
       |z_i-z_k|\le
        \max(1,r_i)\max(1,r_k)|1-w_i\overline{w_k}|.
~~~

For points on opposite sides of the circle this is equality. On the same side it follows from $`|w_i-w_k|\le|1-w_i\overline{w_k}|`$, by inversion for outside points. For $`0<\rho<1`$ and $`|v|\le1`$ we also have $`|1-v|\le\rho^{-1/2}|1-\rho v|`$, by squaring.

Sum the logarithms over ordered distinct pairs, using again the discriminant and $`\sum_i\ln^+ r_i=db`$. To include the diagonal in the last factor costs at most $d\ln(1/(1-\rho))$. Use the absolutely convergent identity

~~~math
       \sum_{i,k}\ln |1-\rho w_i\overline{w_k}|
           =-\sum_{n\ge1}\frac{\rho^n}{n}\left|\sum_i w_i^n\right|^2 .
~~~

Keeping the first term yields

~~~math
      \rho\left|d^{-1}\sum_i w_i\right|^2
          \le 2b-\tfrac12\ln\rho+\frac1d\ln\frac1{1-\rho}.
~~~

Take $\rho=1-1/d$, permissible since $d\ge2$. Then $\rho\ge1/2$ and $-\tfrac12\ln\rho\le1/d$. The average distance from $`w_i`$ to its unit phase is at most $`d^{-1}\sum_i|\ln r_i|=2b`$ by the unit property. Thus for a uniformly chosen embedding $\sigma$ of $\mathbb Q(\alpha)$ and $`U_j=\sigma(\alpha^j)/|\sigma(\alpha^j)|`$,

~~~math
          |\mathbb E U_j|\le 2b+
                  \sqrt{4b+2(1+\ln d)/d}.
~~~

In particular, if $H\le R\le1$ and $`|j|h\le R`$, then (2) and $1+\ln d\le2\ln(2d)$ imply

~~~math
                        |\mathbb E U_j|\le23\sqrt R .                 \tag{3}
~~~

## Descent and the short interval

Suppose (1) fails. From the signed terms take a minimal zero subsum at $\alpha^q$, remove its initial monomial and call the resulting polynomial $G$. Its constant term is nonzero. By the [norm estimate across each gap](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation), a gap $g$ between consecutive occupied exponents satisfies $gqh\le\ln r$. There are at most $r-1$ gaps. Since $\deg G\ge d$ we get

~~~math
                H\le h\deg G\le R:=\frac{r\ln r}{q}
                                \le\frac{1}{2^{14}r^2}.              \tag{4}
~~~

The minimal polynomial of $\alpha^q$ is congruent to $P$ modulo $q$. Indeed its roots are the $q$-th powers of all the original conjugates, so each elementary symmetric function is congruent to its original value raised to the $q$-th power by Frobenius, and those original values are integers. The congruence of rational integers follows since the intersection of $q$ times the ring of integers of the splitting field with $\mathbb Z$ is $q\mathbb Z$.

Consequently $G(\alpha)\in q\mathbb Z[\alpha]$ since $G$ is divisible integrally by the minimal polynomial of $\alpha^q$. But

~~~math
             |N(G(\alpha))|\le r^d\exp(H\deg G)
                             \le (r e^R)^d\lt q^d.
~~~

We must have $G(\alpha)=0$.

Divide this last relation by a term of largest coefficient magnitude. It takes the form

~~~math
           1+\sum_{j\in J}c_j\alpha^j=0,\qquad
        0\notin J,\qquad |J|\le r-1,\quad |c_j|\le1,\quad |j|h\le R
~~~

with rational coefficients. Negative exponents are allowed. At a uniform embedding put $`a=\max_{j\in J}|\ln|\sigma(\alpha^j)||`$. Since $`|j|\le\deg G`$, we have $\mathbb E a\le2h\deg G\le2R$. The embedded equality and the triangle inequality give

~~~math
             \left|1+\sum_{j\in J} c_j U_j\right|
                        \le r\min(1,e^a-1)\le2ra .
~~~

The expectation is at most $4rR$. On the other hand (3) makes it at least $1-23r\sqrt R$. These bounds contradict (4), proving (1).

## A smaller exponent when there is a real conjugate

If $\alpha$ has a real conjugate, including the case of a Salem number, the conclusion of (1) holds for every prime

~~~math
                         q\ge130r^2\ln^2(2r).
~~~

Indeed the gap estimate still gives $h\deg G\le R=r\ln r/q$, now with $R\le1/(130r\ln(2r))$. The same divisibility and norm comparison $`r e^R<q`$ yield $G(\alpha)=0$. For every prime $p$ in

~~~math
                         4r\lt p\le130r\ln(2r)
~~~

we then have $G(\alpha^p)\equiv G(\alpha)^p=0$ modulo $p\mathbb Z[\alpha]$. But

~~~math
                |N(G(\alpha^p))|\le(r e^{pR})^d\lt p^d ,
~~~

so $G(\alpha^p)=0$ for all those primes.

There are at least $r$ such primes. To see this set $m=\lceil64r\ln(2r)\rceil$. In the central binomial coefficient each prime $p$ has exponent at most $\lfloor\ln(2m)/\ln p\rfloor$, since each power of $p$ contributes at most one in the factorial formula. Thus

~~~math
            2^m\le\binom{2m}{m}\le(2m)^{\pi(2m)} .
~~~

As $2m\le130r\ln(2r)\le(2r)^6$, we obtain $\pi(2m)\ge(64\ln2/6)r>5r$ before excluding the primes up to $4r$.

At a real conjugate $\gamma$ the numbers $\gamma^p$ are distinct and have the same sign, since $`|\gamma|\ne1`$ and the primes are odd. They are all roots of $G$. A nonzero polynomial with at most $r$ monomials has at most $r-1$ distinct roots of one strict sign. For positive roots divide out the initial monomial and apply Rolle's theorem to reduce the number of monomials by one, starting from the one-term case. For negative roots apply this to $G(-T)$. This contradiction proves the improvement.

## Consequences in a prime cycle

Assume uniform exponential growth of the ordinary binary sums fails. Take [strict degree records](../2026-12-22/the-prime-power-images-of-a-degree-record.md) $\alpha$ with $H\to0$ as in the [earlier prime-cycle reduction](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#a-growing-exclusion-in-the-prime-cycle). These units have no torsion quotients among distinct conjugates. For each such $\alpha$ take **any** prime $`H^{-1/2}<q<2H^{-1/2}`$. Then $\beta=\alpha^q$ has log measure $H'=qH\to0$.

Use the [arbitrarily long prime reductions](../2026-12-22/what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) of $\beta$ with $p$ prime, $`N=\lceil\log_2 p\rceil`$, $x$ the reduction of $\beta$ of order above $p^{1/3}$, and

~~~math
       s=\frac1N\ln\left|\left\{\sum_{j\in A}x^j:
                                 A\subseteq[0,N)\right\}\right|
                               \sim H' .
~~~

Choose $N$ large enough that $N\ge q$ and $`(2N)^d\exp(NH')<p`$. The norm bound then transfers every integer zero relation of cost at most $2N$ on this list to $\beta$. Since $qs\sim q^2 H$ is bounded above and away from zero, (1) gives an absolute $c>0$ such that on these inputs every nonzero integer relation has cost greater than

~~~math
                 r_s=\left\lfloor c
                    \left(\frac1{s\ln(1/s)}\right)^{1/3}
                                 \right\rfloor.                       \tag{5}
~~~

Indeed $`2^{14}r_s^3\ln r_s\le q`$ for small enough $c$ and sufficiently small $s$. The earlier logarithmic exclusion concerned a specially chosen exponent. Here **all** prime exponents in the indicated interval work.

If the starting sequence of degree-preserving units with $H\to0$ has a real conjugate at each step, we can instead take $`r_s=\lfloor c/(\sqrt s\ln(1/s))\rfloor`$ by the preceding argument.

In particular, every signed change giving a reserved target $x^i$ from other positions has at least $`r_s`$ terms. A [half matching](one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-single-prescribed-sample-size) must use at least $`2^{r_s-1}`$ distinct changes, since each such change fixes at least $`r_s`$ input bits. Its changes have real rank $`R_*`$ with $`R_*+\sqrt{2R_*}\ge r_s`$ by the [reflection estimate](the-rank-of-the-changes-in-a-half-matching.md#the-reflection-estimate).

By the same single-size test, the probability of a half matching at the middle position tends to one on these inputs for each fixed positive sampling fraction. Thus one may impose (5) in seeking an obstruction to these matchings. The estimate does not yet give such an obstruction.
