# Excluding short relations at a power of the original slow multiplier

At a prime $p$ put $n=\lceil\log_2p\rceil$. Let $S_t(x)$ denote the subset sums of $1,x,\ldots,x^{t-1}$ in $\mathbb F_p$, with $`S_0(x)=\{0\}`$. Write $g_n(x)=n^{-1}\ln|S_n(x)|$. The following reduction keeps the original prime and word width.

**Theorem.** There are absolute constants $c,g_0>0$ such that the following holds at every sufficiently large prime. Let $x$ have order at least $n$ and $g=g_n(x)\le g_0$. If an integer $K\ge2$ satisfies $gK^4\ln(2K)\le c$, there is a power $y=x^u$, $1\le u\le n$, with both properties

~~~math
      |S_n(y)|\le e^{n/K},\qquad Q(y)\ne0\pmod p                       \tag{1}
~~~

for every nonzero integer polynomial $Q$ of degree at most $Kn$, with at most $K$ nonzero coefficients, each of absolute value at most $K^2$. For Laurent polynomials use the span after removing an initial monomial. In particular, all sums of at most $\lfloor K/2\rfloor$ powers among the first $Kn+1$ sites are distinct as unordered multisets, allowing repetition. An equality of different multisets would give a forbidden polynomial. One may take $K=\lfloor c_1(g\ln(2/g))^{-1/4}\rfloor$ when $g$ is sufficiently small.

For each **fixed** $K$ there is the stronger conclusion that (1) holds throughout a block $y,y^2,\ldots,y^J$ of distinct multipliers with $J\gg_K1/g$ as $g\to0$. Each has order greater than $Kn$ and at least $\mathop{\mathrm{ord}}_p(x)/n$.

## Passing to a power without losing the original width

The all-prime inverse bound gives a monic minimal polynomial $P$ of a nontorsion algebraic unit $\alpha$, marked by $P(x)=0\bmod p$. Write $d=\deg P$, $H=\ln M(P)$ and $Y_n(\alpha)=|S_n(\alpha)|$ in characteristic zero. One can take the same $P$ with

~~~math
 d\ll ng,\qquad H\ll g,\qquad \ln Y_n(\alpha)\le n(g+Ce^{-c_2/g}),
~~~

where $C,c_2>0$ are absolute. The last bound counts characteristic-zero endpoints above each modular endpoint. [Simultaneous estimates, (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Let $m$ be the gcd of the positive exponents in $P$, and put $P(T)=P_0(T^m)$ and $\beta=\alpha^m$. Then $P_0$ is irreducible with exponent gcd one, $[\mathbb Q(\alpha):\mathbb Q(\beta)]=m$, $\deg P_0=d/m$, and $\ln M(\beta)=H$. The $m$ powers $\alpha^r$, $0\le r<m$, form a basis over $\mathbb Q(\beta)$. Write $l_r$ for the number of sites of the original word congruent to $r$ modulo $m$. Independence gives $Y_n(\alpha)=\prod_r|S_{l_r}(\beta)|$. Every equality at $\beta$ reduces to an equality at $x^m$. Partitioning a word at $x^m$ into successive blocks of lengths $l_r$ gives

~~~math
       |S_n(x^m)|\le\prod_r|S_{l_r}(x^m)|
                     \le \prod_r|S_{l_r}(\beta)|=Y_n(\alpha).          \tag{2}
~~~

Thus the possibly large power $m$ costs at most $Ce^{-c_2/g}$ in normalized log support.

## An odd prime removes every sparse relation in characteristic zero

Choose an odd prime $q$ with

~~~math
  \max\{2K^3,64K^2(K-1)\ln(K^3)\}\lt q\ll K^3\ln(2K).
~~~

Such a prime exists by Bertrand's postulate. We claim $\beta^q$ has no nonzero integer relation with at most $K$ terms of coefficient magnitude at most $K^2$, at any span.

Suppose such a polynomial existed. At $z=\beta^q$, take a minimal vanishing subsum, trim it, and call it $V$. Write $s\le K$ for its number of terms, $N$ for its degree, and $`L=\|V\|_1\le K^3`$. Put $A=N h(z)$ for absolute logarithmic Weil height $h$. The gap estimate by norms gives $A\le(s-1)\ln L$. For any nontorsion unit $v$ with $V(v)=0$, the sparse-factor estimate gives $N h(v)\ge1/(64s^2)$. These estimates allow reducible $V$. [Width and factor estimates](prime-power-degree-loss-for-every-unit-factor-of-a-bounded-length-relation.md#estimating-the-width-of-the-chosen-subsum)

The degree $e=[\mathbb Q(\beta):\mathbb Q(z)]$ is at most $q$. Equality would make the minimal polynomial of $\beta$ the minimal polynomial of $z$ evaluated at $T^q$, contrary to exponent gcd one. Hence $e$ is prime to $q$. The norm of $\beta$ down to $\mathbb Q(z)$ has $`q`$th power $z^e$, so Bézout gives $w\in\mathbb Q(z)$ with $w^q=z$. It is a unit and $N h(w)=A/q<1/(64s^2)$, giving $V(w)\ne0$.

The characteristic polynomials of multiplication by $w$ and by $w^q$ on the integers of $\mathbb Q(z)$ agree modulo $q$, by Frobenius on the eigenvalues and elementary symmetric functions. The latter polynomial is the minimal polynomial of $z$ and divides $V$. Evaluation at $w$ gives $V(w)\in q\mathcal O_{\mathbb Q(z)}$. Taking its nonzero absolute norm yields

~~~math
         q\le L e^{Nh(w)}=L e^{A/q}\le K^3e^{1/(64s^2)}<2K^3 ,
~~~

a contradiction. Since the exclusion holds at every span, each power $\beta^{qt}$ for $t\ge1$ inherits it by substituting $T^t$ in a putative relation. [Prime-power congruences for arbitrary factors](prime-power-degree-loss-for-every-unit-factor-of-a-bounded-length-relation.md)

## Returning a whole block to the same prime field

For $t\ge1$ put $u_t=mqt$ and $y_t=x^{u_t}$. If $Q(y_t)=0$ for a polynomial in (1), then the nonzero integer norm of $Q(\beta^{qt})$ in $\mathbb Q(\beta)$ is divisible by $p$. Indeed $P_0(x^m)=0\bmod p$, so the homomorphism on $\mathbb Z[\beta]$ evaluating $\beta$ at $x^m$ kills $Q(\beta^{qt})$. Bounding each conjugate evaluation by $K^3\max(1,|\sigma\beta|)^{qtKn}$ gives

~~~math
    \frac{\ln p}{n}\le\frac{d}{mn}\ln(K^3)+qtK H
                       \ll g\ln(2K)+gqtK.                               \tag{3}
~~~

For $t=1$, the right side is less than $\ln p/n$ when $gK^4\ln(2K)\le c$ with sufficiently small absolute $c$. For fixed $K$, the same strict inequality holds for every $1\le t\le c_3/(Kqg)$ once $g$ is sufficiently small, with sufficiently small absolute $c_3>0$. Thus none of these relations occurs, simultaneously.

A word at $(x^m)^{qt}$ embeds into $qtn$ sites at $x^m$. Splitting those sites into $qt$ successive blocks and applying (2) gives

~~~math
                 g_n(y_t)\le qt\big(g+Ce^{-c_2/g}\big)\le1/K
~~~

in the two ranges just specified, after decreasing the absolute constants. Since $m\le d\ll ng$, they also give $mqt\le n$. Excluding the binomial $T^a-1$ for $1\le a\le Kn$ proves the asserted order bound, together with the elementary formula for the order of a power. Set $y=y_1$. At fixed $K$, $J=\lfloor c_3/(Kqg)\rfloor\gg_K1/g$ as $g\to0$. We have $J\le n$ because $mqJ\le n$, so the powers $y,\ldots,y^J$ are distinct by the order bound on $y$.

## A sufficient problem about one finite cyclic group

It suffices to prove the following for **one fixed pair of integers** $K\ge2$, $J\ge1$. On a density-one set of primes, take any block $y,y^2,\ldots,y^J$ of distinct residues of order at least $p^{1/3}$. Suppose every member satisfies the polynomial nonvanishing condition of (1). Prove that at least one member has more than $e^{n/K}$ ordinary subset sums at width $n$.

Indeed if the uniform Mahler gap fails, for any fixed small $`g_*>0`$ a positive proportion of primes have a mark $x$ of order above $\sqrt p/\ln p$ with $`g_n(x)\le g_*`$. To see this, reduce a fixed unit of sufficiently small measure at splitting primes. Its binary support is bounded by a fixed polynomial in $n$ times its measure to the power $n$. On a dyad $X<p\le2X$ the primes with a reduction of order at most $\sqrt{2X}/\ln X$ divide the product of the nonzero norms of $\alpha^a-1$ up to that cutoff. The log of each norm is at most $d\ln2+a\ln M(\alpha)$, giving $O_\alpha(X/(\ln X)^3)$ exceptional primes. Completely split primes have positive density. [Prime-field formulation, high-order reductions and native support bound, Theorem 4 and Lemma 5](https://arxiv.org/pdf/1810.13363#page=3)

Choose $`g_*`$ small enough for the prescribed $K,J$. At the same primes the construction gives a block of length $J$ satisfying (1), with all orders at least $\sqrt p/(n\ln p)>p^{1/3}$ for sufficiently large $p$. This contradicts the proposed lower bound. Conversely, a positive Mahler gap bounds $g_n(x)$ below uniformly for all sufficiently large primes and all marks of order at least $n$, by the marked-unit estimate $H\ll g$ above. Choosing a sufficiently large fixed $K$ gives the stated strict lower bound already with $J=1$.

The estimate for one member of a block remains open. At fixed $K$, counting only multisets of $\lfloor K/2\rfloor$ sites supplies a polynomial lower bound in $n$, while the required bound is exponential.

There is also a formulation using sums alone, with the target rate independent of the number of tested summands. It is equivalent to the positive gap that there exist fixed integers $b\ge2$, $J\ge1$ and a real $\epsilon>0$ with the following property on a density-one set of primes. Take a block of $J$ distinct powers as above. For each member $v$ suppose all unordered sums of at most $b$ entries from $1,v,\ldots,v^{2bn}$ are distinct, allowing repetitions. Then at least one member satisfies $|S_n(v)|\ge e^{\epsilon n}$.

For sufficiency, fix these $b,J,\epsilon$, take $K=2b$ in the construction, and let the original upper rate $`g_*`$ be arbitrarily small. For the first $J$ powers their rates are at most $`qJ(g_*+Ce^{-c_2/g_*})`$, which is strictly below $\epsilon$ for small enough $`g_*`$. Their distinct-sum property follows from (1) since a difference of two such multisets has at most $2b$ terms and coefficient magnitudes at most $b$. The same positive-density contradiction applies. For necessity the uniform lower rate on all high-order marks again suffices. The block and all its sums in this formulation are taken in a single prime field.
