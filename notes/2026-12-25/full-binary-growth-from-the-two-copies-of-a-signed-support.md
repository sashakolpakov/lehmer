# Full binary growth from two copies of a signed support

## The two tests at one prime

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ a nonzero residue of order at least $n$. Write

~~~math
   s=\frac1n\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|.
~~~

Fix $A>0$, a positive integer $k$ and $0<\kappa\le1$. Let $U,V$ be polynomials with the same support of at most $k$ positions, of minimum zero and maximum $D>0$, all coefficients there equal to $1$ or $-1$. Assume there are at least three positions and the three highest span at least $\kappa D$. The three lowest can be used instead by reversing both blocks, swapping them and using $x^{-1}$. This preserves $s$ since reversing a word multiplies its reading at $x^{-1}$ by $x^{n-1}$ to recover the original reading at $x$.

Suppose

~~~math
     W(X)=X^mU(X)+V(X),\qquad D\lt m,\qquad m+D\le An,\qquad W(x)=0\pmod p .
~~~

Write $m=e b$ with $e$ a power of two and $b$ odd. For odd $a$ put $`o(a)=\mathop{\mathrm{ord}}_a(2)`$ with $o(1)=1$. When the signs in the two blocks are neither identical nor opposite throughout, cancel the polynomial gcd of $U,V$ over the rationals. Let $j$ be the gcd of all positive exponents remaining in either block. One may also use the first occupied position where $V_j/U_j$ differs from $V_0/U_0$. If the blocks are proportional then $s\gg1$ already.

**Theorem.** The following bounds hold on all $n$ positions. The constants may depend on $A,k,\kappa$.

**First bound.** For every $\epsilon>0$,

~~~math
               \boxed{\displaystyle s\gg_\epsilon
                   \left(\frac{o(b)}b\right)^{1+\epsilon}.}         \tag{1}
~~~

**Second bound.** For nonproportional blocks take any $K\mid b$ having at most $h$ distinct prime factors. Put

~~~math
       R=\frac{o(b)}{o(b/K)},\qquad G=\gcd(eK,j).
~~~

For a constant $C_h$ depending also on $h$,

~~~math
           \boxed{\displaystyle
               s\gg_h \frac R K
                     \exp\left(-C_h\sqrt{\frac{G\ln(2m)}{eR}}\right).} \tag{2}
~~~

Both conclusions apply to the negative log of the largest probability per position for independent fair bits by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). In particular **either** of the conditions below gives at least $\exp(cn)$ ordinary sums with $c>0$ depending only on the fixed parameters and $\delta>0$.

* $o(b)\ge\delta b$.
* For some $K$ as in (2), $R\ge\delta K$ and $eK/G\ge\delta\ln(2m)$.

In the second test $K=1$ allows a completely arbitrary odd part $b$. The same two estimates hold for $H=\ln M(P)$ in place of $s$ for every monic irreducible nontorsion factor $P$ of $W$ over the integers, without the prime-field conditions. The [common divisor rule](#removing-a-common-divisor-before-both-tests) also permits testing reduced spacings.

## Six terms

One application is to the [reciprocal pairs of trinomials](../../research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md) that remain after the short end argument. Take

~~~math
        U=X^{2g}+\sigma X^g-1,\qquad
        V=\tau(1+\sigma X^g-X^{2g}),\qquad \sigma,\tau\in\{-1,1\},
        \qquad m>2g .
~~~

Here $j=g$. For instance, either sign and every odd $g$ are covered at $e\ge\delta\ln(2m)$, including $m/g$ arbitrarily large. This goes beyond the [power of two spacing](../2026-12-14/a-half-rate-at-the-six-term-golden-relation-on-dyadic-slopes.md#a-large-irreducible-factor-over-the-2-adic-field). Another example allows odd $m=3^a b'$ with $a\ge1$, $3\nmid gb'$ and $3\nmid o(b')$. Take $K=3^a$. Then $R\ge3^{a-1}$, so $3^a\ge\delta\ln(2m)$ suffices. Indeed $o(3^a)=2\cdot3^{a-1}$ by successively cubing $4$ and tracking the exact power of three dividing the difference from one.

These tests still allow $s$ to approach zero at odd prime spacings $m$ with $o(m)/m\to0$. They also leave open trinomials whose middle term is away from the midpoint. The unrestricted uniform exponential rate is open.

## Four terms of two magnitudes

Here is a second application, including an [integral middle ratio](../2026-12-24/a-four-site-relation-with-a-nonintegral-middle-ratio.md#growth-from-one-relation). Fix nonzero coprime integers $q,r$ with $|q|\ne|r|$. Suppose

~~~math
   W(X)=q+rX^a+\tau r X^{N-a}+\tau q X^N,\qquad W(x)=0\pmod p,
   \qquad \tau\in\{-1,1\},\qquad 0<2a\lt N\le An .
~~~

**Theorem.** Both (1) and (2) hold with $j=a$ and the following spacing, with constants allowed to depend on $q,r,A$ and the indicated parameters in (1) and (2).

~~~math
         m=\begin{cases}
              N & r\ {\rm even},
              \\ N-2a & q\ {\rm even},
              \\ N-a & q,r\ {\rm odd}.
            \end{cases}
~~~

In particular for $q=1$, $r=\pm2$ and odd $a$, the largest power of two dividing $N$ need only be at least $\delta\ln(2N)$ to guarantee a uniform positive rate. The odd part is unrestricted. We [verify the three cases below](#the-four-term-calculation). Every odd prime dividing $qr(q^2-r^2)$ gives [an additional test](#other-primes-for-the-four-term-relation). For example the same $q=1$, $r=\pm2$ relation also admits a test using powers of three dividing $N-a$.

## Size and height of a factor

Return to the two signed blocks. Let $P$ be as above, $\alpha$ a root and $d=\deg P$. Both endpoint coefficients of $W$ are units, so $\alpha$ is an algebraic unit. It suffices to work at sufficiently small $H>0$. We have

~~~math
       D=o(d),\qquad d\ll mH,\qquad h(\alpha)=H/d\ll 1/m              \tag{3}
~~~

where $h(\cdot)$ denotes absolute logarithmic height, distinct from the prime count parameter in (2).

Indeed the [short end triple theorem](../../research/lehmer-mahler-measure/short-end-triples-and-exact-resultants-in-the-six-term-residual.md) gives the first estimate as $H\to0$. Equivalently the [tail bound (3)](../2026-12-14/how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#a-bound-from-the-three-highest-terms) and the quadratic capacity inequality there give $D\ll dH\ln(2/H)$. The [height bound for a bounded signed relation (1)](../2026-12-24/an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#a-bound-for-each-individual-root) gives the second estimate. Hence $D=o(m)$, and $U(\alpha)\ne0$ as $D<d$. At each conjugate $z$ of modulus above one, $|U(z)|\le k|z|^{D-m}$, and at all others $|U(z)|\le k$. Its nonzero integer norm gives $(m-D)H\le d\ln k$. This proves (3). If $U,V$ are proportional, $P$ would divide $U$, impossible for small $H$. Henceforth the blocks are nonproportional.

## What a factor must take modulo two

Let $C=(U+V)/2$. The signs ensure that $C$ is integral and nonzero modulo two. Use bars for reduction, so

~~~math
        W=(X^m-1)U+2C,\qquad
        \overline W=(X^b-1)^e\overline U .
~~~

We count geometric roots with multiplicity. Apart from $O(D)$ copies, every root $z$ of $\overline P$ satisfies

~~~math
       z^b=1,\qquad e/2\le m_z\le 2e,\qquad
              m_z=\mathop{\mathrm{mult}}_z(\overline P).               \tag{4}
~~~

This is a statement about each factor separately. The displayed factorization modulo two alone would allow a factor to take one copy at each of many repeated roots.

Here is a local observation allowing any integer $c\ge1$. Suppose $P$ divides

~~~math
                 (X^m-1)B+2^c C,\qquad
                 B,C\in\mathbb Z[X],\qquad \bar B,\bar C\ne0.
~~~

For a $`b`$th root $z$ in $\overline{\mathbb F}_2$ with $m_z>0$ we have

~~~math
            m_z>e/2^c\qquad\text{or}\qquad
                         m_z\le \mathop{\mathrm{mult}}_z(\bar C).
~~~

Indeed assume $m_z\le e/2^c$, so $2^c\mid e$. Let $J$ be the minimal polynomial of $z$ over $\mathbb F_2$. Localize the order $\mathbb Z[X]/(P)$ at the maximal ideal defined by $2$ and a lift of $J$, and denote this ring by $\mathcal O$. It is a domain. Modulo two the other irreducible factors of $\bar P$ become units, giving $\mathcal O/2\mathcal O=\mathbb F_2[X]/(J^{m_z})$. Since $J$ divides $X^b-1$ we have

~~~math
        X^{m/2^c}-1=(X^b-1)^{e/2^c}=0\quad\text{in }\mathcal O/2\mathcal O .
~~~

Squaring $c$ times gives $X^m\equiv1\bmod 2^{c+1}\mathcal O$. The relation then gives $2^c C\in 2^{c+1}\mathcal O$, so $C\in 2\mathcal O$. This proves the second alternative.

Outside $X^b=1$ there are at most $\deg B$ copies. At a $`b`$th root of unity $`m_z\le e+\mathop{\mathrm{mult}}_z(\bar B)`$, so the classes with $m_z>2e$ cost at most $2\deg B$. Finally the local observation bounds the total number of copies in the remaining classes with $m_z\le e/2^c$ by $\deg C$. Taking $c=1$ and $B=U$ proves (4).

Let $\mathcal Z$ be the roots satisfying (4). They are stable under squaring, with unchanged multiplicities. Their total multiplicity is $d-O(D)$.

## How much multiplicity can have short period

For $a\mid b$, let $M(a)$ count the copies in $\mathcal Z$ satisfying $z^{b/a}=1$. We claim

~~~math
                         M(a)/d\ll a^{-1/3}.                         \tag{5}
~~~

In characteristic two these copies lie in the gcd of $\overline P$ and $X^{2m/a}-1$, since all the roots in the latter have multiplicity $2e$. Thus

~~~math
       M(a)\ln2\le\ln\left|N_{\mathbb Q(\alpha)/\mathbb Q}
                                  (1-\alpha^{2m/a})\right| .
~~~

Indeed the matrix of multiplication by $1-X^{2m/a}$ in the power basis modulo $P$ has nullity at least $M(a)$ modulo two. Its determinant is the indicated nonzero norm.

Put $\beta=\alpha^{2m/a}$. By (3), $h(\beta)\ll1/a$. Use the Vandermonde determinant at $1,\beta,\ldots,\beta^{l-1}$ for $l\ge2$. It is divisible by $(1-\beta)^{l(l-1)/2}$ over the algebraic integers. At each embedding its modulus is bounded by $l^{l/2}\max(1,|\beta|)^{l(l-1)^2}$ with $\beta$ evaluated at that embedding. Therefore

~~~math
     \frac1d\ln|N(1-\beta)|\le
           \frac{\ln l}{l-1}+2(l-1)h(\beta).
~~~

Take $l=1+\lceil\sqrt a\rceil$ to get (5).

Consequently for each $K\mid b$ there is a number $B_K\ge1$ such that at least $d/2$ copies in $\mathcal Z$, writing $t$ for the order of $z$, satisfy

~~~math
               \gcd(K,b/t)\le B_K,\qquad
      B_K=C\prod_{\ell\mid K,\ \ell\ {\rm prime}}(1-\ell^{-1/6})^{-6}. \tag{6}
~~~

Here the scalar $C$ is a sufficiently large constant. Indeed the proportion excluded from $\mathcal Z$ by this gcd cutoff is at most a constant times

~~~math
       \sum_{\substack{a\mid K\\ a>B_K}} a^{-1/3}
          \le B_K^{-1/6}\prod_{\ell\mid K,\ \ell\ {\rm prime}}
                                              (1-\ell^{-1/6})^{-1}.
~~~

Use (3) for the other losses. The selected roots are still stable under squaring. The cutoff is bounded in terms of the number of distinct prime factors of $K$.

## The order bound

Use (6) at $K=b$. Take one retained root of order $t$, so $b/t\le B_b$. Its Frobenius orbit has size $o(t)$ and each member has multiplicity at least $e/2$. The reduction of the group generated by two from modulus $b$ to modulus $t$ has kernel of size at most $b/t$. Hence

~~~math
            d\ge \frac e2 o(t)\ge \frac{e\,o(b)}{2B_b}.
~~~

By (3) this gives $H\gg o(b)/(bB_b)$. Put $\delta=o(b)/b$. If $b$ has $w\ge1$ distinct prime factors, $\delta\le2^{1-w}$, since each of the $w$ prime power group orders is even and $o(b)$ divides their lcm. The product in (6) is $O_\epsilon(2^{\epsilon w})$ for every $\epsilon>0$, since all but finitely many individual factors are at most $2^\epsilon$. Thus $B_b\ll_\epsilon\delta^{-\epsilon}$, proving (1) for $H$.

## Which conjugates can coincide after powering

We claim that for sufficiently small $H$, if $\zeta$ is a root of unity and $\alpha,\zeta\alpha$ are both roots of $P$, then

~~~math
                           \zeta^m=\zeta^j=1 .                       \tag{7}
~~~

We include the uniformity argument because the internal exponents and the order of $\zeta$ can grow. Suppose otherwise along a sequence $H\to0$. For a nontorsion algebraic unit $y$ of height tending to zero, the embedding mean of its phase tends to zero. This holds also over any larger number field, by equal repetition. Indeed its degree $l$ tends to infinity by finiteness at bounded degree and height. With $y_i$ its conjugates, put $w_i=y_i/\max(1,|y_i|)^2$. For $0<r<1$,

~~~math
  r\left|\frac1l\sum_i w_i\right|^2
  \le \frac1{l^2}\sum_{i,j}-\ln|1-r w_i\bar w_j|
  \le 2h(y)-\tfrac12\ln r+\frac1l\ln\frac1{1-r}.
~~~

The first inequality keeps one term of the log series. For the second use $`|1-rz|\ge\sqrt r\,|1-z|`$ in the disk and

~~~math
  |1-w_i\bar w_j|\ge
      \frac{|y_i-y_j|}{\max(1,|y_i|)\max(1,|y_j|)} .
~~~

The latter follows by comparing squared moduli for two points on the same side of the circle, with equality on opposite sides. The product of the off-diagonal differences has modulus at least one by the integral discriminant. Let $r$ tend to one after taking the limit. Replacing each $w_i$ by its phase costs at most $2h(y)$ on average.

Write the polynomial identity with unknown coefficients

~~~math
          V(\zeta X)U(X)-\zeta^m U(\zeta X)V(X)=\sum_a c_a X^a .
~~~

The left side vanishes at $\alpha$. Each coefficient is a sum of signed roots of unity and the total number of summands before gathering is bounded by $2k^2$. In every embedding replace $\alpha$ by its phase. The resulting sum tends to zero in probability, since $2D|\ln|\alpha||$ has embedding mean $4Dh(\alpha)=o(1)$ by (3). Its modulus is bounded by $2k^2$, so its mean square tends to zero. In that mean square every cross term between different exponents tends to zero, by the phase estimate applied to $\zeta^v\alpha^{a-a'}$ with $a\ne a'$. These are nontorsion units of height at most $2Dh(\alpha)$, uniformly in the powers of $\zeta$. Thus the sum of the embedding means of $|c_a|^2$ tends to zero. Each nonzero $c_a$ would contribute at least one by its nonzero integer norm. The polynomial therefore vanishes identically for all sufficiently late indices. Its constant coefficient gives $\zeta^m=1$. Thus the quotient $V/U$ is invariant under $X\mapsto\zeta X$. Its reduced numerator and denominator are each invariant, by coprimality and their nonzero constant terms. This proves $\zeta^j=1$. Alternatively compare the coefficients at the first change of sign ratio in the original identity. All products involving only smaller indices cancel by proportionality and the remaining coefficient is $(\zeta^j-1)(V_jU_0-U_jV_0)$.

In particular, for every $i\ge0$ the list $\alpha^{eK2^i}$ under all $d$ embeddings has the same repetitions as the list at $i=0$. Indeed a root of unity of order dividing both $m$ and $eK2^i$ already has order dividing $eK$. All fibers have one size $u$ by conjugacy and $u\le G$ by (7). The distinct lists have size $d'=d/u$. They are disjoint across different $i$ because the absolute heights differ.

## Recovering the odd factor in a repeated residue

For the roots selected in (6) the map $z\mapsto z^K$ identifies at least $R/B_K$ distinct elements of the Frobenius orbit of each $z$. In fact put $t'=t/\gcd(t,K)$, $b'=b/K$, and $`l=\mathop{\mathrm{lcm}}(t,b')`$. Then $t'\mid\gcd(t,b')$ and $b/l=\gcd(K,b/t)\le B_K$. Hence

~~~math
 \frac{o(t)}{o(t')}\ge
    \frac{\mathop{\mathrm{lcm}}(o(t),o(b'))}{o(b')}
   =\frac{o(l)}{o(b')}\ge\frac R{B_K}.
~~~

The ratio on the left is the fiber size on the orbit. After powering by $eK$ and removing the $u$ repetitions, at least $d'/2$ roots therefore belong to residue classes of size at least $eR/(2B_K u)$, counting only the selected conjugates. To see that removal is legitimate, mark a distinct powered root whenever at least one of its preimages was selected. The number in each class is at least the old selected count divided by $u$. The same counts of preimages, divided by $u$, are lower bounds on the marked counts in every later layer at the **same** residues, since the original counts and the selection are invariant under squaring.

Use the valuation at two with $v(2)=1$ and denote by $[z]$ the unique odd order root of unity lifting a nonzero residue $z$. If $\alpha_i$ reduces to a selected $z$, then

~~~math
                 v(\alpha_i-[z])\ge 1/m_z\ge1/(2e).
~~~

Indeed the ramification index of $\mathbb Q_2(\alpha_i)$ is at most $m_z$, by counting embeddings fixing its maximal unramified subfield, which contains $[z]$. This is the [local multiplicity argument](../2026-12-13/deep-frobenius-congruences-from-repeated-residue-roots.md#the-discriminant-at-a-chosen-multiplicity-scale). Raising to $eK$ gives distance in valuation at least $1/2$ from the corresponding lift, by the binomial expansion at the power of two $e$. Each further squaring takes a lower bound $w$ to $\min(2w,1+w)$. Consequently in layer $i\ge1$ the valuation is at least $i$. Two marked points in different layers $i,l\ge1$ at the same residue have difference of valuation at least $\min(i,l)$.

## Discriminant of several powered lists

Use layers $1,\ldots,L$ for any $L\ge2$, forming the product of their minimal polynomials. Each pair of layers has at least $d'eR/(4B_K u)$ pairs of marked points with equal residue. Indeed the common lower bounds on class counts above have sum at least $d'/2$, with each nonzero bound at least $eR/(2B_K u)$. Sum their squares. Since the cross differences occur squared, the log absolute discriminant is at least a constant times

~~~math
              \frac{d'eR}{B_K u}\sum_{1\le i\lt l\le L} i
                          \gg\frac{d'eR L^3}{B_K u} .
~~~

Here the product has distinct roots by (7) and the height comparison. Its degree is $Ld'$ and its log Mahler measure is at most $2^{L+1}eK H/u$. Hadamard's inequality for its Vandermonde matrix gives an upper bound

~~~math
       Ld'\ln(Ld')+2Ld'\,2^{L+1}eK H/u .
~~~

It follows that

~~~math
                \frac{L^2 eR}{B_K u}
                  \ll \ln(2mL)+2^L eK H/u .                         \tag{8}
~~~

When $K$ has at most $h$ distinct prime factors, take

~~~math
        L=\left\lceil C_h\left(1+
                    \sqrt{\frac{G\ln(2m)}{eR}}\right)\right\rceil .
~~~

Since $u\le G\le m$ and $B_K\ll_h1$, a sufficiently large $C_h$ absorbs the first term in (8). More explicitly $\ln(2mL)\ll\ln(2m)+\ln(2C_h)$ whereas $L^2 eR/u\ge C_h^2\ln(2m)$. Thus $H\gg_h 2^{-L}R/K$, proving (2) for $H$. The kernel bound $R\le K$ ensures that the estimates are automatic outside the small $H$ regime.

## The four-term calculation

Use $W$ from the four-term theorem and take any monic irreducible nontorsion unit factor $P$. We again work with $H$ small. At an exterior root of modulus $R_0$, the first exponent gap gives $a\ln R_0\ll1$. The [quadratic capacity inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md#applying-the-integral-series-criterion) gives

~~~math
            1\ll d\sum_{P(z)=0}(\ln^+|z|)^2 \ll dH/a .
~~~

The same [sparse height bound (1)](../2026-12-24/an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#a-bound-for-each-individual-root) applies to these fixed coefficients, giving $d\ll NH$. Hence $a=o(d)$, $m\sim N$, and $h(\alpha)\ll1/m$ by the norm argument of (3) with the two blocks $\tau X^{N-a}(r+q X^a)$ and $q+rX^a$. The two linear polynomials in $X^a$ are coprime since $|q|\ne|r|$. The proof of (7) applied to these blocks, using $2(|q|+|r|)^2$ as the bound on the number of signed summands, gives $\zeta^{N-a}=\zeta^a=1$, hence $\zeta^m=1$ in all three cases.

It remains to replace (4). We show that all but $O_{q,r}(a)$ copies satisfy $z^b=1$ and $e\ll_{q,r}m_z\le 2e$. This suffices in (5)–(8), with the lower bound $e/2$ there replaced by a constant times $e$.

In the following table the polynomial $F$ is $X^a W$ in the first row and $W$ in the others. The identity is $F=(X^m-1)B+E$.

~~~math
 \begin{array}{c|l|l}
       &B&E\\ \hline
    r\ {\rm even}&\tau(q X^a+r)&(1+\tau)qX^a+r(X^{2a}+\tau)
    \\ q\ {\rm even}&\tau(rX^a+qX^{2a})&q(1+\tau X^{2a})+(1+\tau)rX^a
    \\ q,r\ {\rm odd}&\tau(r+qX^a)&(q+\tau r)(1+\tau X^a)
 \end{array}
~~~

Thus $B$ is nonzero modulo two and $E=2^c C$ with $C$ integral and nonzero modulo two, where $1\le c\ll_{q,r}1$. Both $B,C$ have degree at most $2a$. The extra monomial introduces no nonzero root. Apply the [local observation](#what-a-factor-must-take-modulo-two) with these $B,C,c$. The total cost outside $z^b=1$ or outside $e/2^c<m_z\le2e$ is at most $3\deg B+\deg C\le8a=o(d)$. This proves the replacement of (4) and gives (1) and (2) for $H$.

## Other primes for the four-term relation

In the four-term theorem one can also use any odd prime $\ell\mid qr(q^2-r^2)$. Define $m_0$ and $`\lambda\in\{-1,1\}`$ as follows.

~~~math
 \begin{array}{c|c|c}
     &m_0&\lambda\\ \hline
     \ell\mid r&N&-\tau
     \\ \ell\mid q&N-2a&-\tau
     \\ \ell\mid q^2-r^2&N-a& q+\tau\lambda r\equiv0\pmod\ell
 \end{array}
~~~

The cases are disjoint and the sign in the last row is unique. Use $m=m_0$ for $\lambda=1$, $m=2m_0$ for $\lambda=-1$. In (1) and (2) take $e$ to be the largest power of $\ell$ dividing $m$, $b=m/e$, $`o(t)=\mathop{\mathrm{ord}}_t(\ell)`$ with $o(1)=1$, and keep $j=a$.

For the proof use $F,B$ as in the corresponding rows of the preceding table, replacing the condition that a coefficient is even by divisibility by $\ell$. In $F=(X^{m_0}-\lambda)B+E$ the three remainders are respectively

~~~math
 \begin{aligned}
   &r(X^{2a}-1),
   \\ &q(1-X^{2a}),
   \\ &(q+\lambda\tau r)+(r+\lambda\tau q)X^a .
 \end{aligned}
~~~

All are nonzero and divisible by $\ell$. Write $E=\ell^c C$ with $\bar C\ne0$ over $\mathbb F_\ell$. The size and torsion arguments are unchanged with $m\asymp N$. Outside the roots of $X^{m_0}-\lambda$ the cost in degree is at most $\deg B$, and every root of this binomial has order dividing $b$ and multiplicity $e$. At such a root the local observation applies with $\ell$ in place of two. In detail, if $m_z\le e/\ell^c$, then $X^{m_0/\ell^c}=\lambda$ modulo $\ell$ in the localized ring because $\lambda^{\ell^i}=\lambda$. Raising to the $`\ell`$th power $c$ times gives the congruence modulo $\ell^{c+1}$ at exponent $m_0$. Thus $`m_z\le\mathop{\mathrm{mult}}_z(\bar C)`$. Apart from $O(a)$ copies one has $e/\ell^c<m_z\le 2e$.

In (5) use $X^{\ell m/a'}-1$ for a divisor $a'\mid b$, so all the relevant multiplicities are at least $2e$. The proof of (6) is unchanged. In (1) at most one prime power dividing $b$ exactly can have an odd group order, giving $o(b)/b\le 2^{2-w}$, which suffices. For (2) use the powers $eK\ell^i$ and the valuation at $\ell$. The initial valuation after powering by $eK$ is still at least $1/2$, and further steps send a lower bound $v$ to $\min(\ell v,1+v)$. Thus the same cross-layer estimate holds. The only exponential change in (8) is from $2^L$ to $\ell^L$, absorbed in $C_h$ since $\ell$ is bounded in terms of the fixed coefficients. This proves the additional tests.

## Removing a common divisor before both tests

For the signed blocks take any $L\mid\gcd(m,j)$, using the gcd definition of $j$. One may use both bounds with $m,j$ replaced by $m/L,j/L$, recomputing the other parameters. In particular taking $L=\gcd(m,j)$ makes $G=1$ at the new spacing. For the four-term relation one may likewise divide $N,a$ by any $L\mid\gcd(N,a)$ before choosing the spacing, including in the odd prime tests.

Here are the details for an arbitrary factor with $H$ small. Set $\gamma=\alpha^L$ of degree $d'\ge d/L$. In the signed case $V/U$ is a rational function of $X^L$. Retain in each block only the terms with exponent divisible by $L$, then divide their exponents by $L$ to obtain $U_0,V_0$. The identity

~~~math
                      \frac{V_0(X^L)}{U_0(X^L)}=\frac{V(X)}{U(X)}
~~~

follows by clearing the reduced denominator, which uses only powers of $X^L$, and selecting these terms in the resulting identity. Both constant coefficients survive. Since $D<d$, all the denominators used are nonzero at $\alpha$. We obtain $\gamma^{m/L}U_0(\gamma)+V_0(\gamma)=0$. The reduced quotient for $U_0,V_0$ has exponent gcd $j/L$ since coprime polynomials in $X^L$ stay coprime when viewed as polynomials in $X$. For the four-term relation simply substitute $\gamma$ in the relation with divided exponents.

In each case the new relation has a bounded number of terms and its width times $h(\gamma)$ is bounded by (3) or the corresponding four-term estimate. The [sparse division-line bound](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md#exponent-bounds-in-terms-of-height-times-width) therefore gives $\ln M(\gamma)\ll H$. Indeed that result bounds the ratio to the least positive log measure among units with a power equal to a power of $\gamma$, and $\alpha$ is one of these units. For the signed case the short end hypothesis need not survive the selection, but the new block degree is at most $D/L=o(d')$. This was the only use of that hypothesis. The rest of (3) follows from the new sparse relation and $h(\gamma)=Lh(\alpha)$. Thus the estimates apply at the reduced spacing and give the claimed bounds on $H$. No change to $x$ or its required order is needed.

## Transfer to the original prime

For sufficiently small $s$ the [all-prime inverse estimate (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) gives a monic irreducible nontorsion unit polynomial $P$ vanishing at $x$ modulo $p$, with $d\ll ns/\ln(1/s)$ and $H\le2s$. If it did not divide $W$, the nonzero integer resultant would be divisible by $p$, yet

~~~math
             \ln|\mathop{\mathrm{Res}}(P,W)|
                       \le d\ln(2k)+(m+D)H < \ln p .
~~~

For the four-term relation replace $2k$ by $2(|q|+|r|)$ and $m+D$ by $N$. In either case the width bound on the degree is $An$ and $p>2^{n-1}$, so the strict inequality holds at sufficiently small $s$ depending on the fixed parameters. This proves the divisibility even for a relation extending beyond the original word. The bounds for $H$ give (1) and (2) as stated. The bounded lengths outside the inverse estimate are covered by $ns\ge\ln2$.
