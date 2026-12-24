# A longer binary word at subpolynomial strides for every prime

For an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$, set

~~~math
   S_m(y)=\ln\#\left\{\sum_{j=0}^{m-1}b_j y^j\bmod p:
                                       b_j\in\{0,1\}\right\},
       \qquad L=\ln\ln n,\qquad l=\ln L .
~~~

## Two bounds at the original prime

**Theorem.** There are absolute constants $c,C>0$ such that for every sufficiently large $n$ and every such $p,x$ one has

~~~math
 \begin{aligned}
    \max_{1\le t\le n^{C l^3/L^2}} S_n(x^t)
                   &\ge c n\,\frac{l}{L},
    \\ \max_{1\le t\le n^{C l/L}} S_N(x^t)
                   &\ge c N,\qquad
            N=\left\lfloor \frac{n}{L}\right\rfloor .
 \end{aligned}                                                       \tag{1}
~~~

In both lines the stride can be taken to have at most two prime factors, counting distinct primes. Alternatively one can require a power of two of size $O(n(\ln n)^3)$ in both lines. The two lengths can use different strides.

The second line gives exponential growth with an absolute rate on a word of length $N$. By concatenation it gives at least $e^{cm/2}$ readings at the same stride for every $1\le m\le N$. Both exponents on $n$ in the stride bounds tend to zero. At the same form of stride bound as the [earlier full-length estimate](ordinary-growth-at-a-subpolynomial-stride.md#two-lengths), the factor $l^2/L^2$ has increased to $l/L$. At the shorter length we obtain an absolute rate with a subpolynomial stride, and the length increases by a factor asymptotic to $L/l$.

Here is a sharper alternative at the full length. Use the fixed list of dyadic strides in (2) below. If they all fail the first rate, there is a stride $t=n^{o(1)}$ with at most three distinct prime factors at which

~~~math
                   S_n(x^t)\ge n/200 .
~~~

In this alternative a collision splits at each lift of $x^t$ modulo $p^2$ within $O(n)$ positions. Thus the part still requiring a positive rate at a subpolynomial stride is where at least one early stride already gives the first line of (1).

These statements allow the sites $0,t,\ldots,(m-1)t$. A positive absolute rate at the original $n$ consecutive sites remains open.

## The same algebraic root through all the comparisons

Write $m=n$ in the first case and $m=N$ in the second. Take $\eta>0$ a sufficiently small absolute constant, and put

~~~math
 \begin{array}{c|c|c}
       m&\delta & q \\ \hline
       n&\eta l/L &2^{\lfloor(\log_2 L)/2\rfloor}
       \\ N&\eta       &2
 \end{array}
 \qquad
 k=\min\{i:q^i\ge(\ln n)^5\},\quad Q=q^k,\quad
 \rho=\delta m/n .
~~~

The early strides are

~~~math
                          1,q,\ldots,q^k .                            \tag{2}
~~~

We have $Q\le(\ln n)^6$. If some $`S_m(x^{q^i})>\delta m`$ we are done with the corresponding line. Otherwise $q\delta$ is sufficiently small, and

~~~math
           (k+1)\rho\ll\eta .
~~~

Indeed $k=O(L/l)$ at the full length and $k=O(L)$ at the shorter length. Thus the [simultaneous recurrence argument](coherent-recurrences-and-local-multiplicities-along-a-chain.md) gives an algebraic unit $\alpha$ such that $\beta=\alpha^Q$ reduces to $x^Q$ and all the $\alpha^{q^i}$ are roots of the corresponding [small recurrences (7)](ordinary-growth-at-a-subpolynomial-stride.md#at-one-small-count-with-no-order-hypothesis). In particular, writing $`d_\gamma`$ and $`H_\gamma`$ for the degree and log Mahler measure of the minimal polynomial of $\gamma$, we have

~~~math
          d_\alpha\ll\delta m,\qquad
          H_\alpha\ll\delta,\qquad
          H_\beta\ll\delta,\qquad \beta=\alpha^Q .
~~~

We use only the terminal reduction. In particular we have not assumed that $\alpha$ reduces to $x$. If the order ever drops below $m$, at the preceding vertex it is some $a$ with $`m\le a<qm`$. The recurrence there has a nontorsion root $\gamma$ reducing to that vertex by (7) of the cited argument. The nonzero norm of $\gamma^a-1$ is divisible by $p$, whence

~~~math
                   \ln p\le d_\gamma\ln2+aH_\gamma
                                     \ll q\delta m ,
~~~

which is impossible for $\eta$ small and $n$ sufficiently large. Thus the terminal recurrence has only nontorsion factors among those vanishing at $x^Q$ modulo $p$. In particular $\beta$ and $\alpha$ are nontorsion.

By the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $`1/H_\alpha\ll(\ln n)^3`$, including bounded degrees by finiteness. Thus by absolute logarithmic height,

~~~math
            d_\beta=\frac{d_\alpha H_\beta}{QH_\alpha}
                                   \ll\frac{n}{(\ln n)^2}.            \tag{3}
~~~

## A short comparison allows a large final measure

Let $\theta=\beta^b$ for any integer $b\ge1$, and let $`H=H_\theta`$. For $1\le w\le m$ with $wH\le n/8$, every binary comparison on $w$ sites at $\theta$ agrees with the comparison at $x^{Qb}$ modulo $p$. In fact if $F$ is the difference polynomial and $F(\theta)\ne0$, the norm of $F(\theta)$ has log absolute value at most

~~~math
                  wH+d_\theta\ln n\le n/8+o(n)<\ln p
~~~

by (3), so its reduction cannot vanish. Conversely a zero algebraic difference reduces to zero.

For these widths one has

~~~math
               S_w(x^{Qb})\ge\frac{w}{48}\min(H,\ln\sqrt2).          \tag{4}
~~~

Indeed apply the [binary determinant bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) to the powers of $\theta$ in the additive group of its field. Every rank $a$ sublattice of the relation lattice has log covolume at least $aH$. Choose an integral basis of strictly increasing degrees by integer elimination from the highest coefficients. Each orthogonalized vector is a real polynomial multiple of the minimal polynomial, with unchanged nonzero integral leading coefficient. Jensen and Parseval bound its coefficient norm below by $e^H$. This proves the lattice estimate, and the determinant bound gives (4) by minimizing $aH+(w-a)\ln\sqrt2$ over $a$.

In particular, for $\delta$ sufficiently small, it suffices to reach

~~~math
                        \delta\le H\le\frac1{100\rho}.               \tag{5}
~~~

If $H\le\ln\sqrt2$, take $w=\min(m,\lfloor n/(8H)\rfloor)$ and obtain $wH\gg\delta m$. If $H>\ln\sqrt2$, the same choice gives $w\gg\delta m$ since $\rho n=\delta m$ tends to infinity. In either case $`S_m(x^{Qb})\gg\delta m`$. The upper limit of (5) uses the freedom to compare just a prefix.

## The size of the stride

For each prime $r\le1/(100\delta\rho)$ take $`b_r`$ to be the least power of $r$, including one, with $`H_{\beta^{b_r}}\ge\delta`$. It exists since the degree can only decrease, and a single step increases the measure on the logarithmic scale by a factor between one and $r$. Thus (5) holds when $`b_r>1`$. It also holds when $`b_r=1`$ since $`H_\beta\ll\delta`$.

Write $`e_r=[\mathbb Q(\beta):\mathbb Q(\beta^{b_r})]`$. The [product bound (12)](ordinary-growth-at-a-subpolynomial-stride.md#bounding-the-stride-by-sharing-the-degree-losses) gives $`\prod_r e_r\le d_\beta`$. In detail, walk through the primes in order, each time choosing one of the $`e_r`$ conjugates of the current unit with unchanged $`b_r`$th power. All walks have distinct endpoints since the ratios at the steps have pairwise coprime orders and are determined by their product. By the prime number theorem, for some $r$,

~~~math
     e_r\le n^{O(\delta\rho\ln(1/(\delta\rho)))} .
~~~

We have $`b_r=e_r H_{\beta^{b_r}}/H_\beta\ll e_r(\ln n)^3/\rho`$ by the degree estimate at $\beta$. Combining with the bound on $Q$ gives

~~~math
       Q b_r\ll \frac{(\ln n)^9}{\rho}
                     n^{O(\delta\rho\ln(1/(\delta\rho)))} .
~~~

This yields the two stride bounds in (1) after absorbing the logarithmic factors. The only primes used are two and $r$.

For the dyadic option take $b$ to be the least power of two with $`H_{\beta^b}\ge1/200`$. Since $\eta$ is sufficiently small, $`H_\beta<1/200`$ and hence $`H_{\beta^b}\le1/100`$. Thus

~~~math
                Qb=\frac{d_\alpha H_{\beta^b}}{d_{\beta^b}H_\alpha}
                                      \ll n(\ln n)^3 .
~~~

At this stride the norm comparison holds even at $w=n$, and the [contracting volume bound](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $`S_n(x^{Qb})\ge n/200`$.

## Constant rate if all early counts are small

In the full-length case $`H_\beta\ll\delta\to0`$. Thus the [two-prime degree formula and interval theorem](two-prime-powers-and-the-degree-of-an-algebraic-power.md#a-stride-reaching-a-fixed-interval) give an integer $`b=d_\beta^{o(1)}`$ supported on at most two primes such that

~~~math
                       1/200\le H_{\beta^b}\le1/100 .
~~~

The same argument gives $`S_n(x^{Qb})\ge n/200`$, now with $Qb=n^{o(1)}$. For both crossings of this interval, (3) and the [separation argument](ordinary-growth-at-a-subpolynomial-stride.md#separation-at-every-lift-in-the-common-alternative) give the claimed splits at all lifts of $x^{Qb}$. In particular their length is at most $\lfloor200\ln p\rfloor+1$. Nothing here bounds $Qb$ by an absolute constant. Substituting into the initial sequence can use up to $1+Qb(m-1)$ positions for a word with $m$ letters.

## A longer length under a test on even polynomials

At the dyadic strides $1,2,\ldots,2^k$ with $k$ least such that $2^k\ge(\ln n)^5$, take

~~~math
                m=\left\lfloor n\,\frac{l^2}{L}\right\rfloor .
~~~

Then one of the following holds for sufficiently large $n$.

* Some $t\le n^{C l^3/L}$ satisfies $`S_m(x^t)\ge cm`$.
* Every early count is at most $\eta m$, and at one of the vertices $`i<k`$ the recurrence $`G_i`$ selected by the consecutive-width construction is an even polynomial. In particular it vanishes at both $x^{2^i}$ and $-x^{2^i}$ modulo $p$.

Indeed in the absence of the second alternative and of a large early count, take $\delta=\eta$ and observe that $(k+1)\rho\ll\eta l^2$ and $\ln(1/\rho)\sim l$. The [stronger comparison (5)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#two-logarithms-when-powering-keeps-the-marked-roots-distinct) applies by its sign-change test. All the subsequent estimates through (5) of the present note are unchanged. Here $\delta\rho\ln(1/(\delta\rho))\ll l^3/L$, which gives the claimed stride. This argument does not exclude the second alternative.
