# A degree cutoff from a short recurrence in the coefficients

Let $P$ be a monic reciprocal irreducible integer polynomial of degree $d$ with positive logarithmic Mahler measure. Write $s(P)$ for the least positive integer $s$ for which there is a nonzero rational polynomial $C$, with $C(0)\ne0$ and $\deg C\le s$, such that $CP$ is supported in its first and last $s+1$ coefficient positions. Both the coefficients of $C$ and the number of nonzero coefficients of $P$ are unrestricted.

**If $d\ge1024s(P)^2$, then $M(P)>61/50$.** In particular the ratio $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ of consecutive coefficient-shift Gram determinants is greater than $(61/50)^2$. For any fixed order bound $s$, only degrees below $1024s^2$ need checking at this threshold. In the unrestricted problem it suffices to handle polynomials with $s(P)>\sqrt d/32$. [Gram determinant inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

The test is rational linear algebra. For each proposed degree $e\le s$ of $C$, write $P=\sum p_iX^i$ and put $p_i=0$ outside its support. Solve

~~~math
    \sum_{j=0}^e c_jp_{i-j}=0\qquad(s\lt i\lt d+e-s),\qquad c_0c_e\ne0 .
~~~

The two endpoint conditions can be checked on a basis of the kernel over $\mathbb Q$. Thus the assertion concerns linear recurrences for the actual coefficient string of each input, allowing the recurrence to vary with the input.

## Reversal determines the numerator

Write $CP=A+X^n B$ with $\deg A,\deg B\le s$ and $A(0)B(0)\ne0$, taking $n$ at the start of the upper block. Clear denominators and take $C$ primitive. Divide any common factor of $A,B,C$ out of all three. These operations preserve integrality by Gauss's lemma, and the upper and lower blocks retain their nonzero constant terms. Write $b=\deg B$ and $e=\deg C$ after cancellation, so $n=d+e-b\ge d-s$. Since $d>s$ and $P$ is irreducible, any common irreducible factor of $A,B$ would divide $CP$ and hence $C$. Thus $A,B$ are coprime, and so are $C,B$.

For $D$ with nonzero endpoints put $`D^*(X)=X^{\deg D}D(1/X)`$. Since $`P=P^*`$ we have $`C^*(CP)=C(CP)^*`$. Below degree $n-s$ this identity contains precisely the two low products $`C^* A`$ and $`CB^*`$. Their degrees are at most $2s$, so when $n>3s$ it gives $`C^*A=CB^*`$. Coprimality of $A,C$ follows from that of $A,B$ and $C(0)\ne0$. Hence $C$ divides $`C^*`$ and $`C^*=\pm C`$. We obtain $`A=\pm B^*`$ and $`\gcd(B,B^*)=1`$. In particular $b\ge1$, since a constant $B$ would give only roots of unity in $P$. Also $B$ is primitive since $CP$ is primitive.

Write $m(D)=\log M(D)$. If $B$ has nonunit leading coefficient then $M(B)\ge2$. Otherwise it is monic up to sign, and each of its irreducible factors is nonreciprocal, since $B(0)\ne0$ and $`\gcd(B,B^*)=1`$. Smyth's theorem gives $M(B)\ge\rho$, where $\rho$ is the real root of $X^3-X-1$. For $s=1$ the lower bound improves to two, since a primitive linear polynomial of measure less than two with nonzero constant term is cyclotomic. For $s=2$ it improves to the golden ratio. Indeed a monic quadratic of measure below two has constant coefficient $\pm1$. At $+1$ it is reciprocal. At $-1$ it is $X^2+aX-1$, whose measure for $a\ne0$ is $(|a|+\sqrt{a^2+4})/2$. Products of linear factors already satisfy the stronger linear bound. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

## The contribution of the denominator

Let $\beta$ be any root of $C$. Since $B(\beta)\ne0$ and $\beta\ne0$, it satisfies $`\beta^n=\pm B^*(\beta)/B(\beta)`$. The absolute logarithmic Weil height therefore obeys

~~~math
 (n-b)h(\beta)\le\log\|B\|_1\le b\log 2+m(B).
~~~

For the first inequality use the projective coordinates $`[B^*(\beta):B(\beta)]`$. At each infinite place their maximum is at most $`\|B\|_1\max(1,|\beta|)^b`$. At each finite place the same bound holds with coefficient factor one. Summing with the normalized local weights gives the inequality. The second follows by multiplying the coefficient lengths of the linear factors of $B$. Since $C$ is primitive, $m(C)$ is the sum of the degrees times the root heights over its irreducible factors with multiplicity, also when $C$ is nonmonic. In particular

~~~math
                m(C)\le \frac{s}{n-s}\bigl(s\log2+m(B)\bigr).       \tag{1}
~~~

This estimates the entire cofactor, including factors of positive measure.

## A comparison uniform in the end coefficients

Fix $0<\eta\le1/4$, put $h=\eta/s$, and average the radius $r=1+hv$ over $1\le v\le2$. For each root $\alpha$ of $B$ with $|\alpha|\le1$ the factor $|1-\bar\alpha z|/|z-\alpha|$ is at most one on $|z|=r$. For $|\alpha|=1+hw>1$ its maximum on that circle is

~~~math
 \frac{r|\alpha|-1}{|r-|\alpha||}
 \le \frac{2+2w}{|v-w|}.
~~~

This follows by squaring and maximizing in the angle. If $w\ge4$, the last quotient is at most five. For $0<w<4$ the logarithm averages to at most $\log10+2<5$, since the integral of $\log^-|v-w|$ on any unit interval is at most two. Add over all roots and use conjugation invariance. There is a radius in the stated interval avoiding every root modulus with

~~~math
 \sup_{|z|=r}\left|\frac{B^*(z)}{z^n B(z)}\right|\le
        u:=\exp\bigl(5s-n\log(1+\eta/s)\bigr).
~~~

When $u<1$, integrate $\log|CP(z)|$ over this circle. Jensen's formula for a degree-$`k`$ polynomial $D$ says that its circle average minus $k\log r$ equals $`\log|\mathop{\mathrm{lc}}(D)|+\sum_{D(\alpha)=0}\log^+(|\alpha|/r)`$. For $r>1$ this lies between $m(D)-k\log r$ and $m(D)$. Apply its upper bound to $CP$ and its lower bound to $B$, using $|CP|\ge(1-u)r^n|B|$. Since $b\log r\le2\eta$, (1) now gives

~~~math
 m(P)\ge \left(1-\frac{s}{n-s}\right)m(B)
             -\frac{s^2\log2}{n-s}-2\eta+\log(1-u).                 \tag{2}
~~~

At $d\ge1024s^2$ we have $n\ge1023s^2$. Set $\eta=1/100$. Then $\log(1+\eta/s)\ge1/(101s)$, giving $u<1/32$. Also $s/(n-s)\le1/1022$ and $s^2/(n-s)\le1/1022$. From $\rho>13/10$ the lower bound for $M(P)$ in (2) is greater than

~~~math
 \frac{13}{10}\,\frac{31}{32}\exp\!\left(-\frac1{50}
                    -\frac{\log(13/5)}{1022}\right)>\frac{61}{50}.
~~~

For the last comparison use $\log(13/5)<1$ and $e^{-x}\ge1-x$. This proves the stated cutoff. If $s(P)^2/d\to0$, (2) for each fixed $\eta$ and then $\eta\downarrow0$ gives $\liminf M(P)\ge\rho$. The corresponding fixed-order lower limits are at least $2$ at order one and $(1+\sqrt5)/2$ at order two.

## The complete finite check at orders one and two

For the admissible list (distinct conjugates have nontorsion quotient), **$`s(P)\le2`$ implies $M(P)>13/10$ in every degree**. The analytic argument leaves only degrees through 26. The finite calculation checks 251 polynomials.

Suppose $s\le2$, $d\ge28$ and $M(P)\le13/10$. Then $n\ge26$. The polynomial $CP$ has at most six terms. The coefficient bound for a $k$-term polynomial gives $`\|CP\|_1\le 2^{k-1}M(CP)`$. In particular $`\|B\|_1\le32 M(C)M(P)`$. The height bound before (1) now yields

~~~math
             (n-4)m(C)\le 2\bigl(5\log2+\log(13/10)\bigr).
~~~

A primitive reciprocal-up-to-sign polynomial of degree at most two has measure either one or at least two. Indeed nonunit leading coefficient suffices. The monic quadratic $X^2+aX+1$ with $|a|>2$ has measure at least $(3+\sqrt5)/2$, and the monic anti-reciprocal quadratic is $X^2-1$. This proves $M(C)=1$ and $C$ is cyclotomic up to sign. [Sparse coefficient bound, Theorem 1.1](https://arxiv.org/abs/1810.12413)

Consequently $B$ is monic up to sign. It has a root with modulus at least $\sqrt2$. This follows from the product of the roots if $|B(0)|\ge2$, and from the linear and quadratic classification above otherwise. Choose either $r=13/10$ or $r=27/20$ so its distance from the modulus of the second root, if present, is at least $1/40$. The first modulus is above $7/5$ and so at distance at least $1/20$ from $r$. For any exterior root of modulus $a$, the maximum circle factor $(ra-1)/|r-a|$ is at most $r+(r^2-1)/|r-a|$. The two factors are therefore below 18 and 35, respectively. The interior factors are at most one. Since $(13/10)^{26}>630$, the term $X^n B$ dominates $`B^*`$ on this circle. Rouché gives a root of $CP$ outside the circle, since $B$ has one. It belongs to $P$ because $C$ is cyclotomic, contradicting the proposed measure ceiling.

For the remaining degrees, the published census of primitive irreducibles below $1.3$ is exhaustive through degree 44. Every admissible polynomial is primitive in this census's sense, since a substitution $G(X^j)$ with $j>1$ has distinct roots with a torsion quotient. Even degree and the bound $d<28$ leave degrees through 26. There are 251 catalogue representatives there. For each the rational matrices in the first section have full column rank for $s=2$ and each $e=0,1,2$. Reflection $X\mapsto-X$ preserves $s(P)$. Equality $M(P)=13/10$ is impossible, since for a monic integer polynomial the product of the exterior roots up to sign is an algebraic integer. The verifier uses exact arithmetic on the coefficient rows in the pinned catalogue and ignores the rounded measures. Thus the degree series counting admissible polynomials with $s(P)\le2$ and $R(P)\le169/100$ is identically zero. [Published census](https://doi.org/10.1080/10586458.2008.10128872) · [Mossinghoff's coefficient catalogue](https://github.com/mossinghoff/Mahler-Measure-Database/blob/598fbc5ba96de6094a67e9a928a6f48f4055e02c/AllSmallMeasures_200.txt) · [Exact rank check](verify_order_two_small_measure_census.py)

## Sharp limiting values and the uncovered degrees

The three limiting bounds are attained as lower limits. Take respectively $B=X-2$, $X^2-X-1$, and $X^3-X-1$. In each case $B$ has exactly one root $\beta>1$ outside the unit circle, and has no circle roots. Consider $`F_j=X^jB+B^*`$. Only finitely many orders of roots of unity can divide any $F_j$. Here is a finite bound. Put $`f=B^*/B`$ and suppose $\zeta$ has order $q$ and $\zeta^j=-f(\zeta)$. For $q$ odd, $q\equiv2\pmod4$, or $4\mid q$, respectively, cyclotomic conjugation can send $\zeta$ to $\zeta^2,-\zeta^2,-\zeta$. The resulting identity at $\zeta$ is $f(v\zeta^l)=\pm f(\zeta)^l$ with $l=2,2,1$ respectively. For $l=2$ the left side has simple poles and the right side double poles. For $l=1$ the pole sets of $f(X)$ and $f(-X)$ differ for each of these three explicit seeds. Thus clearing denominators gives a nonzero polynomial of degree at most $4\deg B$. Hence $\varphi(q)\le4\deg B$ and $q\le2\varphi(q)^2\le32(\deg B)^2$. [Cyclotomic conjugations and exact cubic-seed computation](the-degree-coefficients-for-all-pisot-shifts-of-at-least-three.md#counting-the-plastic-seed-in-each-degree)

Take arbitrarily large $j$ divisible by every positive integer through $32(\deg B)^2$. The cyclotomic roots then coincide with those of $`B+B^*`$, which equals $-X-1$, $-2X$, or $-X(X+1)$ respectively on these three seeds (zero is never a root of $F_j$). Each such circle root is simple for large $j$, since in the derivative the term $j\zeta^{j-1}B(\zeta)$ dominates. There is at most one exterior root of $F_j$. On the unit circle, Rouché gives this count for $`X^j B+tB^*`$ when $0<t<1$, and the count outside the closed disk cannot increase at $t=1$. A second application on a small disk around $\beta$ outside the unit circle gives an exterior root tending to $\beta$. Thus for large $j$ there is precisely one noncyclotomic irreducible factor $P_j$ and the other factor is $X+1$, $1$, or $X+1$ in the three cases. This uses monicity, unit constant term, and Kronecker's theorem. The unique exterior root is real by conjugation, and reciprocity puts its inverse in the same irreducible factor. Indeed any other factor containing that inverse would be noncyclotomic as well. All $P_j$ are admissible in the determinant problem for large $j$, since their unique conjugate of largest modulus rules out torsion quotients between distinct conjugates. They satisfy $s(P_j)\le\deg B$ and $M(P_j)\to\beta$. The finite Gram error gives $R(P_j)\to\beta^2$ as well. [Finite Gram error](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

There are also admissible bounded-measure polynomials whose coefficients require almost half the degree as recurrence order. For primes $q\ge7$, take $Q_q=1-X^{q-1}-X^q-X^{q+1}+X^{2q}$. Then $s(Q_q)=q-1$. Indeed if $s<q-1$, the coefficient of $X^{q-1}$ in $CQ_q$ equals $-C(0)\ne0$ and is between its allowed end blocks. Equality is attained by $C=1-X$, which leaves the two middle sites $q-1$ and $q+2$ at the respective block edges. Their measures converge to $1.28573486429\ldots$, above $61/50$. Thus even the ceiling $M(P)<1.29$ permits recurrence orders asymptotic to half the degree. The remaining uniform determinant inequality concerns small-measure polynomials with $s(P)>\sqrt d/32$. [Irreducibility and limiting measure of the five-term family](the-first-gram-ratio-below-two-in-a-five-term-prime-family.md)

For the degree-ten Lehmer polynomial the test gives $s(P)=3$. The same verifier checks the exact cutoff constants, the sharp-seed factorizations at shift 360, and the recurrence orders of the middle-block family through prime 47. A discriminant estimate improves the unrestricted sufficient degree from order $s^2$ to order $s^{3/2}\log(2s)$. [Exact checks](verify_coefficient_recurrence_cutoff.gp) · [Improved cutoff](angular-distribution-and-the-order-of-a-coefficient-recurrence.md)
