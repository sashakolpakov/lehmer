# One possible intermediate loss under repeated squaring

Use an odd prime $p$, $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$. Count ordinary subset sums in the prime field at the original width throughout. In nats put

~~~math
 Y_q=\#\left\{\sum_{i=0}^{n-1} b_i x^{qi}: b_i\in\{0,1\}\right\},
 \qquad a=\frac{\ln Y_1}n,\qquad b_j=\frac{\ln Y_{2^j}}{2^j\ln Y_1}.
~~~

One has $Y_{qr}\le Y_q^r$ by padding with zeros and cutting into blocks. Thus $b_0=1$, the $b_j$ decrease weakly to zero and $b_j\le(\ln2)/(2^j a)$.

## A finite selection and its forced behavior

At each bit length minimize $Y_1$ over the eligible pairs satisfying just

~~~math
                            Y_2^2>Y_1^3.                               \tag{1}
~~~

If no pair qualifies, use $a=\ln2$ and omit that length from statements about selected pairs. No later power enters the selection. All ties are allowed.

**Theorem.** Suppose there is no absolute positive lower bound on $a$ over all eligible pairs. Then (1) has candidates at every sufficiently large bit length and the selected $a$ tends to zero. There is a set of indices $\mathcal E$ with $\sum_{k\in\mathcal E}1/k<\infty$. At all lengths $2^k\le n<2^{k+1}$ with $k\notin\mathcal E$, every selected pair has the following properties as $k$ grows.

* There is a $`J\in\{2,3,\ldots\}\cup\{\infty\}`$, depending on the pair, such that uniformly whenever $2^j a\to0$,

~~~math
             b_j=\begin{cases}
                     1+o(1) & j\lt J,
                     \\ 1/2+o(1) & j\ge J .
                  \end{cases}                                         \tag{2}
~~~

* There are absolute $c,c'>0$ such that $b_j\ge 1/3$ whenever $2^j a\le c$. In particular the **one** stride $2^{\lfloor\log_2(c/a)\rfloor}$ gives at least $\exp(c'n)$ ordinary sums at the very same prime.
* Put $m=\log_2(1/a)$. The probability distribution assigning mass $b_j-b_{j+1}$ to $j$ satisfies

~~~math
      \boxed{\displaystyle
       \sum_{j\ge0}\left|b_j-
           \frac{\mathbf 1_{j\lt m}+\mathbf 1_{j<\min(J,m)}}2\right|=O(1).} \tag{3}
~~~

Thus the loss can occur near the final scale $m$ alone, or in two parts of equal mass. The earlier part may occur at bounded depth. The result concerns every minimizer of two ordinary counts, even when its higher power counts are unknown. We give the Abel and Tauberian consequences below.

## A comparison at every prime and every small stride

Let $H_n$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$. Here is the individual estimate behind the theorem. Suppose

~~~math
                  a\le \tfrac32 H_n,\qquad a\text{ sufficiently small}. \tag{4}
~~~

There is one nontorsion unit $\alpha$ of degree at most $n$ reducing to $x$. Write $H=\ln M(\alpha)$ and $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. With absolute constants and $\epsilon(v)=C\exp(-c_1\ln(1/v)/v)$, for **all** integers $q\ge1$ with $qa\le c$,

~~~math
 \boxed{\displaystyle
    H\left(1-C\exp\!\left(-\frac{c_2 e_q}{qH}\right)\right)
            \le \frac{e_q\ln Y_q}{qn}
            \le a+\epsilon(a),\qquad
        H_n\le H\le a+\epsilon(a)+Ca e^{-c_3/a}.}                      \tag{5}
~~~

The constants may be chosen after decreasing $c$. In fact each binary class at $x^q$ meets at most $\exp(n\epsilon(a_q))$ classes at $\alpha^q$, where $a_q=(\ln Y_q)/n$. In the other direction the algebraic value determines the prime-field value. No exceptional primes and no lower bounds on the orders of the powered multipliers are required.

### A low-cost polynomial with only one nontorsion factor

For a monic integer polynomial $F$, let $T_F(l)$ denote the covolume of its first $l$ shifts in coefficient space. Use $T_F(0)=1$. In width $n$ let $\Lambda$ be the lattice of integer relations at $x$ and set

~~~math
         B=\min_{M\subseteq\Lambda}
              \big((n-\mathrm{rank}\,M)\ln\sqrt2+\ln\det M\big).
~~~

Use covolume in the real span and $\det 0=1$. By [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the [peak asymptotic (3)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support), $B\le(1+o(1))na$ as $a\to0$. In detail $B/n\ll a$ and the negative log peak is $(1+o(1))B$ and at most $na$.

Take a greatest-rank minimizer and the monic gcd $Q$ of its rows. The [shift and saturation argument (6)–(7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice) at width $5n$ gives, with $D=\deg Q$,

~~~math
        Q(x)=0\bmod p,\qquad
        1\le D\le B/\ln\sqrt2,\qquad \ln T_Q(5n-D)\le5B.
~~~

Indeed the gcd has degree at most the starting codimension. The translates span its multiples, and their saturation index is less than $p$. Jensen on each orthogonalized shift gives

~~~math
        \ln M(Q)\le 5B/(5n-D)\le(1+o(1))a<2H_n.
~~~

Both end coefficients are units. For every root $\gamma$ of $Q$ the number of binary values at $\gamma$ has logarithm at most $2B$, since all rows of the minimizer vanish there and the [projected cube bound](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) applies.

If $\gamma$ is torsion of order $r$, this last logarithm is at least $c_4\min(r,n)$ for an absolute $c_4>0$. Indeed retain a sufficiently small fixed fraction of the first $\min(r,n)$ sites and use the [finite high-order prefix estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md). Bounded lengths are covered by the first bit. Thus $r\ll na$. In particular **no** such root can give $x^q$ by powering and reduction when $qa\le c$, since

~~~math
              \mathrm{ord}_p(x^q)\ge n/q\ge na/c .
~~~

Choose $c$ small enough. Reduction of a root of unity, even at a prime of bad reduction, has order dividing its original order. At $q=1$ this shows $Q$ has a nontorsion factor marked at $x$. By (4) and the bound on $\ln M(Q)$ it has exactly one nontorsion irreducible factor $P$, with multiplicity one. Choose a root $\alpha$ of $P$ and reduce by sending it to $x$.

### Simultaneous recovery in the prime field

Fix $qa\le c$. Let $R$ be the monic polynomial with roots the $`q`$th powers of the roots of $Q$, giving each image the maximum multiplicity among its preimages. Its coefficients are rational algebraic integers by Galois invariance. Its degree is at most $D$. Its only irreducible factor marked at $y=x^q$ is the minimal polynomial $P_q$ of $\alpha^q$, by the order argument above.

Intersect all multiples of $Q$ below width $qn$ with the coordinates at multiples of $q$. They are precisely $W(X^q)$ with $\deg W<n$ and $R\mid W$, since substitution preserves multiplicity at every nonzero complex root. Intersecting with a coordinate subspace can only decrease covolume by integrality of the projection on the omitted coordinates. Splitting shifts into at most $q$ groups gives

~~~math
       \ln T_R(n-\deg R)\le\ln T_Q(qn-D)
                    \le q\ln T_Q(n)\le5qB\ll qan.                     \tag{6}
~~~

This is the [coordinate restriction inequality](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime), with no primality requirement on the stride.

At $y$ use the [raised threshold construction](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#raising-the-threshold) at ordinary depth, with log support per site $a_q\le qa$ as upper bound for the negative log peak per site. It gives a monic integer polynomial $F$ with unit constant term satisfying

~~~math
   F(y)=0\bmod p,\qquad \deg F\ll na_q/\ln(1/a_q),\qquad
                   \ln T_F(n-\deg F)\le n/100 .
~~~

Moreover each binary class at $y$ has at most $\exp(n\epsilon(a_q))$ distinct remainders modulo $F$. The construction raises the threshold to $10^{-5}\ln(1/a_q)/a_q$ at widths between $n$ and $2n$. The cost stays below $n/100$. At a pair of equal consecutive codimensions the minimizing lattice consists of the shifts of $F$ that fit the smaller width. Shortening to width $n$ preserves the upper bound. The bound on the number of remainders is the projected lattice point estimate there. This part uses $y\ne0$ only.

Write $I=\gcd(F,R)$, monic. Since the degrees sum to less than $n$, the [resultant inequality (3)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $n$ gives

~~~math
   \ln|\mathrm{Res}(F/I,R/I)|
       \le\ln T_F(n-\deg F)+\ln T_R(n-\deg R)<\ln p
~~~

by choosing $c$ small. If $I(y)\ne0\bmod p$, both quotients would vanish at $y$ and this nonzero integer would be divisible by $p$. It follows that $P_q\mid I$. The remainder bound therefore applies to evaluation at $\alpha^q$.

### The two sides of the estimate

Write $Z_q$ for the number of width-$`n`$ binary values at $\alpha^q$. We have just proved

~~~math
                    Y_q\le Z_q\le Y_q e^{n\epsilon(a_q)}.
~~~

The $e_q$ sets of values at $\alpha^q$ multiplied respectively by $1,\alpha,\ldots,\alpha^{e_q-1}$ sum directly by linear independence over $\mathbb Q(\alpha^q)$. Their combined exponents are distinct since $e_q\le q$, and below $qn$. Consequently $Z_q^{e_q}\le Z_1^q$ by splitting at multiples of $n$. This gives the upper bound of (5).

Put $l=\ln M(\alpha^q)=qH/e_q$ by counting conjugates. It is small since $H\le(1+o(1))a$. The [native peak estimate (5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at multiplicity one gives

~~~math
               a_q+\epsilon(a_q)\ge n^{-1}\ln Z_q
                        \ge l\big(1-C e^{-c_2/l}\big).
~~~

If $a_q<l$, absorb $\epsilon(a_q)\le\epsilon(l)$ into the error, increasing $C$ if needed. Otherwise the lower bound holds immediately. The case $q=1$ gives the last assertion of (5), using $H\le 2a$. This completes the comparison.

## Why one square controls the whole dyadic range

In (4), assume also (1). The upper bound of (5) gives $e_2=1$, since $e_2=2$ would imply $\ln Y_2\le n(a+\epsilon(a))<3na/2$. Thus $P$ is not a polynomial in $X^2$. The [cyclotomic field containment (1)](the-cyclotomic-field-between-a-unit-and-its-powers.md) now gives

~~~math
        \mathbb Q(\alpha)\subseteq\mathbb Q(\alpha^{2^j},i),
                         \qquad e_{2^j}\in\{1,2\}.
~~~

Indeed the exponent gcd of $P$ is odd, so the cyclotomic field to be adjoined has conductor dividing four. The fields $\mathbb Q(\alpha^{2^j})$ are nested. Hence $e_{2^j}=1$ until a single possible change to two at some index $J\ge2$. Formula (5) implies, uniformly for $2^j a\le c$,

~~~math
 \frac{H}{a}\left(1-Ce^{-c_5/(2^j a)}\right)
       \le e_{2^j} b_j\le 1+\epsilon(a)/a .                           \tag{7}
~~~

In particular $b_j\ge 1/3$ for small enough $c$ if $H/a\to1$. At the last such dyadic stride $2^j>c/(2a)$, which gives $c'=c/6$.

## Why the finite minimization works

Under failure of uniform ordinary growth the [ordinary prime-field equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) gives $H_n\to0$. Put $d=\lfloor n/(\ln n)^6\rfloor$. Take a unit attaining $H_d$. By [grouping conjugates with torsion quotient](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) we can take it to have no such distinct conjugates, retaining measure and not increasing degree. Denote it by $\beta$. By the [moving prime count](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound) it has a reduction $x$ of order at least $n$ at a prime of this bit length.

For $q=1,2$ equality of binary words at $x^q$ is exactly equality at $\beta^q$. A nonzero algebraic difference has log absolute norm bounded by $d\ln n+nqH_d<\ln p$, so it cannot become zero in the reduction. The [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md) and the native peak estimate give

~~~math
       n^{-1}\ln Y_1\le H_d+O((\ln n)^{-5}),\qquad
       n^{-1}\ln Y_2\ge 2H_d(1-C e^{-c_2/(2H_d)}).
~~~

Here $\ln M(\beta^2)=2H_d$. The [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $H_d\gg(\ln\ln n/\ln n)^3$. Thus (1) holds, and the selected $a$ is at most $(1+o(1))H_d$.

For $2^k\le n<2^{k+1}$ the [regular scale argument](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#which-bit-lengths-are-regular) gives $H_d/H_n\to1$ outside the stated exceptional set. Explicitly, put $u_k=H_{2^k}$ and $l_k=\lceil C_0\ln k\rceil$ large enough that $2^{k-l_k}\le d$. Then $0\le\ln(H_d/H_n)\le\ln(u_{k-l_k}/u_{k+1})$. Summing the latter through $k=K$ costs $O((\ln K)^2)$, since each consecutive logarithmic drop occurs $O(\ln k)$ times for a drop at index $k$, and $\ln(1/u_{K+1})=O(\ln K)$ by the degree bound. Consequently the set of indices with $\ln(u_{k-l_k}/u_{k+1})>(\ln k)^4/k$ has finite weight even for the weights $1/k$. Indeed on $K<k\le2K$ it costs $O((\ln K)^{-2})$ by the cumulative bound. Sum over powers of two.

On the remaining blocks the selected $a$ is at most $H_n(1+O((\ln k)^4/k))$. In particular (4) holds. By (5), $H/a\to1$, so (7) gives (2). Quantitatively, for all $2^j a\le c$,

~~~math
       \left|1/e_{2^j}-b_j\right|
                    \ll (\ln k)^4/k+\exp(-c_5/(2^j a)).
~~~

Here the absolute error from the upper estimate of (7) is absorbed by decreasing $c_5$. By the degree bound $m=O(\ln k)$. Thus the total error is $O(1)$ since $m(\ln k)^4/k=o(1)$ and summing the exponentials backwards from the last such index costs at most $\sum_{r\ge0}\exp(-c_5 2^r/c)$. Only a bounded number of indices remain before $m$, and the tail from $m$ onward costs $O(1)$ by the geometric bound. This proves (3).

The same conclusions hold for a larger selection. At each prime with a qualifying pair choose one minimizing $Y_1$ subject to (1). Retain the $\lceil2^{n/2}\rceil$ primes with smallest resulting $Y_1$. The moving prime count above gives $2^{n-o(n)}$ distinct candidate primes for the very same $\beta$, so all the retained pairs satisfy the same upper bound for $a$. The rest of the proof is unchanged. This also gives [matching upper and lower derivative estimates](derivative-upper-bounds-from-ordinary-sums-and-their-square.md#an-application-to-selected-ordinary-counts).

## Abelian and Tauberian directions

Use the generating function of the losses,

~~~math
   G(z)=\sum_{j\ge0}(b_j-b_{j+1})z^j,\qquad
   1-G(z)=(1-z)\sum_{j\ge1}b_j z^{j-1}.
~~~

It has radius at least two by the geometric bound. At a fixed pair the orbit under squaring is eventually periodic, so the series can even be summed using a finite initial segment and a geometric tail.

On the selected scales of the theorem, put $\tau=\min(J/m,1)$, with $\tau=1$ when $J=\infty$. Then for every fixed $s\ge0$,

~~~math
              G(e^{-s/m})=\tfrac12(e^{-s}+e^{-s\tau})+O_s(1/m).           \tag{8}
~~~

Indeed (3) in the Abel identity costs $O_s(1/m)$, and rounding a step to an integer moves its argument by at most $1/m$ on the rescaled axis. The same statement holds uniformly for $s$ in a bounded interval.

**A converse using three values.** For any sequence of eligible pairs with $a\to0$, take arbitrary $\tau\in[0,1]$ varying along the sequence. If (8) holds with error $o(1)$ just for $s=1,2,3$, then

~~~math
       \frac1m\sum_{j\ge0}\left|b_j-
       \frac{\mathbf 1_{j\lt m}+\mathbf 1_{j<\tau m}}2\right|\to0.         \tag{9}
~~~

If one already knows $b_j\ge1/2-o(1)$ uniformly through $(1-\eta)m$ for every fixed $\eta>0$, just $s=1,2$ suffice. In both tests one may estimate $e^{-\tau}$ by clipping $2G(e^{-1/m})-e^{-1}$ to $[e^{-1},1]$ and checking the error also at $s=1$.

To prove this, let $K$ have mass $b_j-b_{j+1}$ at $j$, so $\Pr(K\ge j)=b_j$. Set $X=\min(K/m,1)$ and $U=e^{-X}$. Since $b_j\le(\ln2)2^{m-j}$,

~~~math
             \mathbb E|K/m-X|=O(1/m).
~~~

Pass to any subsequence along which $\tau$ converges, say to $t$, and the laws of $U$ converge weakly. Such a further subsequence always exists by compactness. Put $l=e^{-1}$ and $z=e^{-t}$. The limiting law on $[l,1]$ has the same first three moments as the equally weighted masses at $l,z$. Thus the nonnegative polynomial

~~~math
                             (u-l)(u-z)^2
~~~

has integral zero. The law is supported on $`\{l,z\}`$, with weights determined by its mean when $l\ne z$. For the two-value version the early lower bound gives limiting mass at least $1/2$ at $l$, by first using $X\ge1-\eta$ and then sending $\eta$ to zero. Remove half a unit of mass there and normalize. The remaining first two moments are $z,z^2$, so the variance is zero.

In either case the rescaled survival functions converge almost everywhere to the two-step function with jumps at $t,1$. Bounded convergence on $[0,1]$ and the tail estimate give (9) on this subsequence, since the moving target also converges in integral. More explicitly the survival function at $v>0$ uses index $\lceil mv\rceil$ and the rounding of either target step costs at most $1/m$ in integral. The subsequence argument proves (9) in general.

The finite selection gives a way to rule out vanishing growth by forcing a different loss pattern. For example it would suffice to find a fixed $\delta>0$ and a set of $k$ with divergent sum of $1/k$ such that at some length in each such block a selected pair has a value $b_j$ at distance at least $\delta$ from both $1$ and $1/2$ with $2^j a\to0$. No such deviation has been proved. The Abel identity and the converse alone allow both predicted steps, so the uniform positive growth bound remains open.
