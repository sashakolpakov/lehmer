# Many multipliers attaining the doubling bound

The [largest doubling theorem](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-sharp-upper-bound-to-prove-in-the-cyclic-group) gives the optimal exponent at one scale. The lower bound persists simultaneously on every interval of scales and for many multipliers at a common prime.

## Statement

Let $h$ be the infimum of the log Mahler measures of nontorsion algebraic units. Take any integers $B=B(n)\to\infty$ with $L=\ln B=o(n)$. For an $n$-bit prime $p$ and $x\in\mathbb F_p^\times$ let $A$ consist of the ordinary subset sums of $1,x,\ldots,x^{n-1}$. Write $mA$ for $m$ copies added together, with $`0A=\{0\}`$.

**Theorem.** For any fixed $\epsilon,C>0$, a positive proportion of the primes in each sufficiently large bit interval have at least $C n/L$ distinct multipliers $x$ of order greater than $p^{1/3}$ such that

~~~math
     \boxed{\displaystyle
       \frac{|(v-1)A|}{|(u-1)A|}
          \ \ge\ (v/u)^{(\ln2-h-\epsilon)n/L}
                   \qquad(1\le u\lt v\le B,\quad u,v\in\mathbb Z).}       \tag{1}
~~~

The proportion may depend on $\epsilon,C$. In particular the multiplier is held fixed while testing every interval in (1).

## A unit with all radical degrees

Decrease $\epsilon$ if necessary so that $\epsilon<(\ln2-h)/2$. Choose a unit $\beta$ minimizing the log measure among nontorsion units up to a sufficiently large fixed degree bound, with $H=\ln M(\beta)<h+\epsilon/4$. Such a minimum exists by finiteness under bounded degree and measure. Write $d=\deg\beta$, $P$ for its minimal polynomial and $K=\mathbb Q(\beta)$.

In the free abelian group of units of $K$ modulo roots of unity, the class of $\beta$ is primitive. Otherwise $\beta=\zeta\eta^r$ with $\eta$ a unit of $K$, $\zeta$ torsion and $r\ge2$. Taking the sum of the positive log moduli over all embeddings of $K$ gives $\ln M(\eta)=H[\mathbb Q(\eta):\mathbb Q]/(rd)<H$, contrary to minimality.

For every positive integer $q$ and every $\gamma$ with $\gamma^q=\beta$, putting $f=[K(\gamma):K]$ gives

~~~math
               N_{K(\gamma)/K}(\gamma)^q=\beta^f.
~~~

Primitivity forces $q\mid f$ and $f\le q$. Thus $P(T^q)$ is irreducible and $\gamma$ has degree $dq$ and log measure $H$.

Set $Q=n/(dL)$, $c_-=\ln2-h-\epsilon$ and $c_+=\ln2-h-\epsilon/2$. Use all integers

~~~math
                         c_-Q\le q\le c_+Q.                            \tag{2}
~~~

In particular $dq<n$ eventually. The [count and norm argument at (10)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree) applies uniformly here. Separating sites modulo $q$, the log number of readings with digits in $[-2B,2B]\cap\mathbb Z$ at $\gamma$ is at most

~~~math
          nH+dqL+O_\beta(q\ln(2+n/q))
                         \le(\ln2-\epsilon/4+o(1))n.
~~~

Each nonzero value has nonzero integer norm of log absolute value at most $nH+dq\ln(2Bn)=O_\beta(n\ln n)$. Excluding the primes dividing any such norm for any $q$ in (2) removes $o(2^n/n)$ primes. Thus for every remaining prime and every root of $P(T^q)$ modulo that prime, all reading equalities with digits $0,\ldots,B$ agree in both directions with those at $\gamma$. We also exclude primes dividing $N_{K/\mathbb Q}(\beta^i-1)$ for $1\le i\le 2^{n/3}$. These cost $O_\beta(2^{2n/3})$ primes by summing log norms. Every reduction of $\beta$ now has order greater than $p^{1/3}$.

## A supply of odd factors independent of the number of layers

Fix an integer $a\ge1$, to be chosen large at the end. Let $F_a$ be the normal closure over $\mathbb Q$ of $K(\zeta_{2^a},\beta^{1/2^a})$. A fixed finite set $S$ contains all ramified rational primes for every $a$. Indeed take $2$ and the primes ramified in the normal closure of $K$. Over that closure we adjoin the roots of the polynomials $T^{2^a}-\beta_i$ for conjugates $\beta_i$, and the roots of unity of order $2^a$. Their defining polynomials, using $T^{2^a}-1$ for the latter, have unit discriminant away from $2$.

Restrict to primes splitting completely in $F_a$. By Chebotarev they have positive relative density $\delta_a=1/[F_a:\mathbb Q]$ in the bit intervals. For a fixed integer $Z\ge\max S$ put

~~~math
                   U_Z(p)=\sum_{\substack{\ell>Z,\ \ell\mid p-1
                                            \\ \ell\ {\rm prime}}}\frac1\ell .
~~~

The upper limit of its mean on these splitting primes is at most $1/Z$. To see this, for fixed prime $\ell>Z$ the field $F_a$ intersects $\mathbb Q(\zeta_\ell)$ trivially over $\mathbb Q$, since every nontrivial subfield of the latter is ramified at $\ell$. Thus conditional on splitting, the limiting probability of $\ell\mid p-1$ is $1/(\ell-1)$ by Chebotarev in the compositum. Up to any fixed cutoff $Y>Z$ the limiting mean is therefore bounded by $\sum_{j>Z}1/(j(j-1))=1/Z$. For $Y<\ell\le 2^{n/2}$, Brun–Titchmarsh bounds the number of primes $p<2^n$ with $p\equiv1\bmod\ell$ by $O(2^n/(n\ell))$. Hence this part of the conditional mean is $O(1/(\delta_a Y))$. At most one larger prime can divide $p-1$, contributing at most $2^{-n/2}$. Send $Y$ to infinity at fixed $a$.

Consequently at least half of the splitting primes eventually satisfy $U_Z(p)\le3/Z$. Put $\rho_Z=\prod_{\ell\le Z,\ \ell\ {\rm prime}}(1-1/\ell)$. For these primes and $X=Q/2^j$, $0\le j\le a$, the number of integers $m$ in $[c_-X,c_+X]$ coprime to $p-1$ is at least

~~~math
             \left((c_+-c_-)\rho_Z-3c_+/Z\right)X-O_Z(1).            \tag{3}
~~~

Indeed require first that $m$ avoid all primes through $Z$, using inclusion and exclusion. Larger prime divisors of $p-1$ remove at most $c_+ X U_Z(p)$ integers by counting multiples from one. Here $\rho_Z\gg Z^{-1/2}$ already by including every odd integer from three through $Z$ in the product in place of the odd primes, and summing the logarithms. Choose $Z$ large enough that the coefficient in (3) is positive. This choice is independent of $a$. For some fixed $\kappa>0$ independent of $a$ there are at least $\kappa Q/2^j$ choices simultaneously for all $0\le j\le a$ once $n$ is large enough at that $a$.

## Counting multipliers at a single prime

Retain these splitting primes after the earlier norm exclusions, still a positive proportion for fixed $a$. Fix a reduction $y$ of $\beta$ at one such prime. For each $j$ and $m$ counted above set $q=2^j m$, which satisfies (2). Since $m$ is coprime to $p-1$ it is odd, so different pairs give different $q$. The equation $x^q=y$ has exactly $2^j$ solutions. Indeed $`m`$th powering permutes $\mathbb F_p^\times$, while $y$ has a $`2^a`$th root and the field contains all $`2^a`$th roots of unity by splitting. All these solutions have order at least that of $y$. Two different $q$ cannot share a solution since their difference has absolute value less than $p^{1/3}$.

Each $x$ is a root of $P(T^q)$ modulo $p$. The integer kernel on the first $n$ powers of $\gamma$ has rank $n-dq$. By the [volume dilation inequality (11)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree), the ratio in (1) at $\gamma$ is at least $(v/u)^{dq}$. The preserved reading equalities give the same ratio at $x$, and $dq\ge c_-n/L$.

The number of distinct multipliers thus obtained is at least $(a+1)\kappa Q$. Choose $a$ so that $(a+1)\kappa\ge Cd$. All fields used in taking limits are now fixed. This proves (1).

## One adaptive comparison suffices

In particular $h>0$ is equivalent to the following statement for any one choice of $B(n)$ as above. There are constants $\eta,C>0$ such that, at infinitely many bit lengths, on a proportion tending to one of the primes, all but at most $C n/L$ multipliers of order greater than $p^{1/3}$ admit **some** integers $2\le u<v\le B$ with

~~~math
             \frac{|(v-1)A|}{|(u-1)A|}
                      \le (v/u)^{(\ln2-\eta)n/L}.
~~~

One may even require $v=u+1$. Indeed if $h>0$, the [binary growth bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives $\ln|A|\ge c n$ for some $c>0$ on every eligible input eventually. Compare $u=2,v=B$ using $|(B-1)A|\le p$ and take any $0<\eta<c$. At least one adjacent comparison is as good by telescoping. If $h=0$, apply (1) with $0<\epsilon<\eta$ and a larger constant than $C$. This excludes the proposed statement even on a subsequence. Finding such a comparison remains open.
