# Integer moments at one prescribed power

At the square root exponent there is a uniform upper bound on the first moment by the size of the [algebraic list](the-algebraic-list-at-one-prescribed-prime-power.md). At longer exponents a whole range of moments recovers integers by rounding. We calculate the sharp logarithmic order for moments of one radical family.

## The experiment and its first mean

Use fixed $0<a<b\le u=(\ln2)/68$. At an $n$-bit prime $p$ write $L_j(y)$ for the log number of distinct subset sums of the first $j$ powers of $y$, divided by $j$. Take a prime $q\le n$ and set

~~~math
    Y_p=\mathbf1_{\{q\nmid p-1\}}
        \#\{y\in\mathbb F_p^\times:
             a\lt L_n(y)\lt b,\quad L_n(y^q)\lt a,\quad
                       \mathop{\rm ord}_p(y^q)>p^{1/3}\}.
~~~

The indicator removes the second mechanism in the [tail calculation at the square root exponent](a-transition-in-the-tail-at-the-square-root-exponent.md). Expectations are uniform over all primes of the indicated bit length, with zero included for the discarded primes.

Write $H(Q)=\ln M(Q)$ and $L_j(Q)$ for the same log rate at a root of a monic irreducible nontorsion unit polynomial $Q$, in characteristic zero. For a prime $q$ in the range of [the list formula (1)](the-algebraic-list-at-one-prescribed-prime-power.md#the-list-and-the-bound) let $\mathcal V_{n,q}$ be the list defined there. Then for $q/(\ln n)^3\to\infty$, including $q\sim\sqrt n$,

~~~math
             \mathbb E Y_p\le(1+o(1))|\mathcal V_{n,q}|+o(1).         \tag{1}
~~~

Write $r_p(Q)$ for the number of distinct roots of $Q$ in the prime field. Outside the exceptional primes in the list formula, $Y_p\le\sum_{Q\in\mathcal V_{n,q}}r_p(Q)$. At **all** primes the [all-prime support theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and [polynomial count](the-total-contribution-of-large-degrees-to-binary-collisions.md#counting-the-candidate-degrees) give $Y_p\ll n e^{0.0052 n/40}$. Indeed each $y$ itself lifts to a polynomial of degree at most $n/40$. Hence $e^{0.47n}$ exceptional primes cost $o(1)$ in the first mean.

Every root field on the list has degree $d\le n/q$ and discriminant $\Delta$ with $\ln|\Delta|\le d\ln d+2du$ by the Vandermonde determinant and Hadamard. Thus $\ln(|\Delta|d^d)=o(n)$. The [uniform prime ideal estimate of Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) applied to the identity extension gives $\mathbb E r_p(Q)\le1+o(1)$ uniformly. More explicitly the two error terms in their formula tend to zero at $2^n$ and $2^{n-1}$. In the prime ideal theorem a possible exceptional term is subtractive and increasing in magnitude with the endpoint, so differencing still gives this upper bound. The power order discriminant is below $2^{n-1}$ for large $n$, so roots correspond to degree-one prime ideals. This proves (1).

## Rounding simultaneous moments

Let $a=(\ln2)/R$ for a fixed integer $R>68$. Take any integer $m\to\infty$, a prime $q\ge\exp(\exp(m))$, and $n=mq$. Define $Y'_p$ by adding just the restriction $L_m(y^q)<b$ to $Y_p$. This extra condition controls the contribution of the exceptional primes to high moments. Define a finite set of polynomials by

~~~math
       \mathcal V_m=\{Q:\deg Q\le m,\quad H(Q)\lt a,\quad a\lt L_m(Q)\lt b\}.
~~~

Let $\Omega_m$ be the disjoint union of their complex root sets. Write $O_{m,k}$ for the number of orbits of the absolute Galois group on $\Omega_m^k$, with repetitions allowed. Then

~~~math
     \boxed{\displaystyle
         \mathbb E (Y'_p)^k=O_{m,k}+o(1)
                 \qquad(1\le k\le m/(3\ln m)),}                      \tag{2}
~~~

with absolute error uniform in the indicated integers. In particular for all sufficiently large $m$ rounding the first mean gives precisely $|\mathcal V_m|$. The very long prime width here is a way to obtain absolute errors while letting $k$ grow. The resulting orbit counts concern the shorter width $m$ alone.

First $\mathcal V_m=\mathcal V_{n,q}$ eventually. The degree bound $\deg Q<\xi_b m$ follows from [the independent subset bound (4)](the-algebraic-list-at-one-prescribed-prime-power.md#degree-from-ordinary-supports) at width $m$, and $F_Q(q/n)=L_m(Q)$. To check $L_n(Q)<a$ uniformly for members of $\mathcal V_m$, the number $M(Q)$ is up to sign a product of the outside roots, hence an algebraic unit of degree at most $2^m$. Every conjugate has modulus at most $M(Q)$. Since $M(Q)^R<2$, taking the nonzero norm of $2-M(Q)^R$ gives $2-M(Q)^R\ge4^{-2^m}$. Thus

~~~math
       a-H(Q)\ge 4^{-2^m}/(2R),\qquad
       L_n(Q)\le H(Q)+m\ln(3n)/n\lt a ,
~~~

the latter by the [norm packing bound](the-resolvent-of-two-repeated-subset-sums.md#a-sharper-estimate-at-the-square-root-order). The reverse list inclusion is immediate.

Outside the list exceptions and $q\mid p-1$, the count $Y'_p$ equals the number of roots of this list modulo $p$. Indeed every contributing powered root reduces a $Q$ on the list, so the new short rate condition follows already by reduction. On all primes $Y'_p\le e^{O(m)}$ by the support theorem at width $m$ applied to $y^q$, and injectivity of the power map when the indicator is one. Also $|\Omega_m|\le e^{O(m)}$ by polynomial counting. The exceptional proportion is $O(1/q+n e^{-(\ln2-0.47)n})$ by Brun–Titchmarsh and the list formula. Thus the cost of replacing $Y'_p$ by the root count in every indicated moment is $o(1)$.

For each Galois orbit of tuples take the field $F$ generated by the entries of one tuple. Its degree $f$ is at most $m^k\le e^{m/3}$. The products of powers of the entries with each exponent less than $m$ span $F$. Choose $f$ giving a rational basis. These algebraic integers have moduli at most $\exp(ukm)$ at every embedding. Hadamard on their embedding determinant gives

~~~math
             \ln|\Delta_F|\le f(\ln f+2ukm)\le e^{m/2}
~~~

eventually. The number of tuples in this orbit fixed by Frobenius at $p$ equals the number of degree-one prime ideals of $F$ above $p$. Indeed the embeddings of $F$ identify with the orbit and, at an unramified prime, the Frobenius cycles have lengths the residue degrees. All primes in this bit range are unramified in the common splitting field since none divides any polynomial discriminant. Distinct roots remain distinct even across factors, by the same coefficient and resultant bounds used in the list proof. Thus summing the fixed counts over orbits gives the $`k`$th power of the root count.

For each such field the average degree-one prime ideal count differs from one by $O(n^{-2})$ uniformly. To check this use the identity extension in [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2). The log conductor parameter $\ln(|\Delta_F|f^f)$ is at most $2e^{m/2}$. A possible exceptional zero $\sigma$ satisfies

~~~math
      (1-\sigma)^{-1}\ll f^f\ln|\Delta_F|+|\Delta_F|^{1/f}
                     \le \exp(2e^{m/2})\le n^{1/2}
~~~

for large $m$. Hence the exceptional term and both relative errors at $2^n$ and $2^{n-1}$ are $O(n^{-3})$ relative to the logarithmic integral. Higher residue degrees cost $O(f2^{n/2})$ and the ordinary prime number theorem with its classical error suffices for the denominator. For $F=\mathbb Q$ the root average for the orbit is one exactly. Since $|\Omega_m|^k\le e^{O(mk)}$, the sum of the errors is $o(1)$. This proves (2). The same prime ideal comparison works for every sublist.

## The size of the moments from one family

Let $h$ be the infimum of log measures of nontorsion algebraic units. Suppose $h<a$. Choose by [primitive descent](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#radical-degrees) a fixed nontorsion unit $\beta$ with log measure below $a$ and minimal polynomial $P$ of degree $d$ such that $P(X^j)$ is irreducible for every $j$. Use the sublist of $\mathcal V_m$ consisting of all such $P(X^j)$ in it. Write $O_{m,k}(P)$ for its orbit count.

For each fixed real $A>0$ put $k=\lceil(\ln m)^A\rceil$. Then

~~~math
    \boxed{\displaystyle
      O_{m,k}(P)^{1/k}=m^{\,2-1/(1+A)+o(1)}.}                       \tag{3}
~~~

By positivity the lower bound holds for the full count and, by (2), for the $L^k$ norm of the finite prime experiment. The upper bound also holds for a fixed finite union of such families, by the triangle inequality. This isolates the contribution due solely to adjoining roots to one fixed field.

### Upper bound

Take a uniformly random automorphism $\sigma$ in a common splitting field also containing all $`j`$th roots of unity for $j\le m$. By orbit counting $O_{m,k}(P)$ is the $`k`$th moment of the number $V$ of fixed roots of the sublist. Write $M$ for the gcd of $`\mathop{\mathrm{lcm}}(1,\ldots,m)`$ with $v-1$, where $v$ represents the cyclotomic action of $\sigma$. For each fixed root of $P$ the number of fixed $`j`$th roots above it is either zero or $\gcd(j,M)$. Grouping by this divisor,

~~~math
             V\le d m\, \#\{s\mid M:s\le m\}.                       \tag{4}
~~~

The number $W$ of distinct prime factors of $M$ is a sum of independent indicators of means $1/(\ell-1)$ over primes $\ell\le m$. Indeed restriction to the cyclotomic field is uniform, so this follows by the Chinese remainder theorem. Thus with $J=\lceil k\ln m\rceil$,

~~~math
      \Pr(W>J)\le\frac{(O(\ln\ln m))^J}{J!}
                              =o(m^{-3k}).
~~~

Here $\ln J\sim(1+A)\ln\ln m$. Even $V\le dm^2$ therefore makes this event negligible. On its complement take $A/(1+A)<s_0<1$. Rankin's bound gives

~~~math
   \#\{s\mid M:s\le m\}
       \le m^{s_0}\prod_{\ell\mid M,\ \ell\ {\rm prime}}
                        (1-\ell^{-s_0})^{-1}
       \le m^{s_0}\exp(O_{s_0}(J^{1-s_0}))=m^{s_0+o(1)} .
~~~

The second inequality follows by using the integers $2,\ldots,J+1$ in place of the primes. Let $s_0$ decrease to $A/(1+A)$ in (4).

### Lower bound

There is a fixed interval $[u_1,v_1]\subset(0,1)$ of positive length such that every integer $j$ there after scaling by $m$ gives a member $P(X^j)$ of $\mathcal V_m$. Indeed the [radical support function](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) has values strictly between $a$ and $b$ on some such interval and $H(P(X^j))=H(P)$. The degree is at most $m$ since otherwise all binary sums would differ.

Choose $1<B<1+A$, put $z=(\ln m)^B$ and

~~~math
             l=\left\lfloor\frac{\ln(m/C)}{\ln z}\right\rfloor
~~~

for a large fixed $C$. Take products $w$ of $l$ distinct primes in $[z/2,z]$. They satisfy $w\le m/C$. Each can be multiplied by a number of the form $2^i3^j$ with nonnegative exponents to reach $[u_1m,v_1m]$, by choosing $C$ sufficiently large. Indeed $\ln3/\ln2$ is irrational, so finitely many nonnegative multiples of $\ln3$ form a net modulo $\ln2$ of mesh smaller than $\ln(v_1/u_1)$. For $m/w$ large the remaining power of two can be taken nonnegative. Distinct $w$ give distinct final integers since their factors are above three. By the prime number theorem the number of these integers is at least

~~~math
         \binom{\pi(z)-\pi(z/2)}{l}\ge
              \left(\frac{\pi(z)-\pi(z/2)}{l}\right)^l
                              =m^{1-1/B+o(1)} .
~~~

All divide one number $R$, obtained by multiplying the primes in $[z/2,z]$ by the largest powers of two and three at most $m$. Thus $\ln R=O(z+\ln m)=o(k\ln m)$. Enlarge the common field, if needed, to a Galois extension containing $\mathbb Q(\beta,\mu_R,\beta^{1/R})$. The fixed-root distribution is unchanged by uniform restriction. With probability at least $1/(d R^2)$ the automorphism fixes this latter field pointwise. It then fixes all the roots above $\beta$ at every selected index. The root sets are disjoint by irreducibility and their distinct degrees. Hence $V\ge u_1m\cdot m^{1-1/B+o(1)}$ on this event. Its probability to the power $1/k$ is $m^{-o(1)}$. Let $B$ increase to $1+A$ to prove (3).

For example, at $k=\lceil\ln m\rceil$, even one nontorsion unit below $a$ forces the $`k`$th root of the moment to be at least $m^{3/2-o(1)}$. An upper bound of $m^{3/2-\epsilon}$ for some fixed $\epsilon>0$ on an unbounded sequence of $m$ for the full experiment would prove $h\ge a$. We proved the sharp growth for each single family under the small-unit hypothesis. The required upper bound for the full count remains open.

## The same exponent directly at shorter prime widths

There is a finite prime version of (3) that requires much less separation of the scales. Let $m=n/q\to\infty$ be real, keep $k=\lceil(\ln m)^A\rceil$ and assume only

~~~math
                          (\ln m)^{1+A}\le\ln n .                     \tag{5}
~~~

Write $Y_p(P)$ for the part of $Y_p$ satisfying $P(y^{qj})=0$ for some $1\le j\le m$. There is no additional test at the shorter width. For the same fixed family,

~~~math
       \boxed{\displaystyle
             \big(\mathbb E Y_p(P)^k\big)^{1/k}
                                   =m^{\,2-1/(1+A)+o(1)}.}           \tag{6}
~~~

For the upper bound (4) holds with $V=Y_p(P)$ and $M=p-1$, by grouping $j$ by $\gcd(j,M)$ since the indicator discards $q\mid M$. Count only prime factors of $M$ at most $m$. The same bound on the probability of $W>J$ holds up to an absolute factor by summing Brun–Titchmarsh over products of $J$ distinct primes at most $m$. Indeed these products have log at most $J\ln m=O((\ln n)^{(2+A)/(1+A)})=o(n)$. The Rankin bound is unchanged.

For the lower bound use the same products $w$ as before, adjusting them by powers of **three and five** using irrationality of $\ln5/\ln3$. This gives the same number of indices $j$ in the interval. Their common multiple $R$ is now odd and $\ln R=O((\ln m)^B)=o(\ln n)$. Use the [splitting estimate (6)](a-transition-in-the-tail-at-the-square-root-exponent.md#splitting-with-an-odd-index) for $K=\mathbb Q(\beta)$ and $K(\mu_R,\beta^{1/R})$. It applies also with powers of three and five in $R$. Indeed the Kummer subgroup still has odd order, the same conductor estimate uses $R^3$, and the quadratic subextension in the exceptional-zero argument is still tamely ramified away from two and unramified over $K$ above two. Its relative discriminant divides the product of the primes above $R$, of norm at most $R^d$. Thus a proportion $\gg_P R^{-2}$ of the primes admit a reduction $x$ with $R\mid I(x)=(p-1)/\mathop{\rm ord}_p(x)$.

The cases $q\mid p-1$ cost $O(1/q)=o(R^{-2})$ since $q=n^{1-o(1)}$. At each remaining prime every selected $j$ supplies $j$ solutions of $y^{qj}=x$. All these solutions qualify and are distinct after the same exponentially small exclusions as in the [interval transfer](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#transferring-the-interval-to-a-prime). Indeed $qj/n=j/m$ is in the fixed interval, $j/n\le1/q$ and the order of $x$ exceeds $n$ for the remaining reductions. This gives (6) as $\ln R=o(k\ln m)$.

For instance take $A=1$ and the first prime $q\ge n\exp(-\sqrt{\ln n})$, so $\ln m\sim\sqrt{\ln n}$. A bound $`\|Y_p\|_k\le m^{3/2-\epsilon}`$ for any fixed $\epsilon>0$ along a subsequence would give $h\ge a$. This follows from (6) by retaining a single family if $h<a$.
