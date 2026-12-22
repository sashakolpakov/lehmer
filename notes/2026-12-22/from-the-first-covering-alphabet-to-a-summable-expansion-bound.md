# From the first covering alphabet to a summable expansion bound

For a prime $p$ of bit length $n$ and $x$ of order at least $n$, put

~~~math
 A_b=\left\{\sum_{i=0}^{n-1}a_ix^i:0\le a_i\le b,\quad a_i\in\mathbb Z\right\},
 \quad S=\ln|A_1|,\qquad s=S/n,\qquad U_b=\ln|A_b|-S .
~~~

The integer $`K=\min\{b:A_b=\mathbb F_p\}`$ measures exact coverage. Write $P=\ln p$ and $y=\ln K$. For $s$ sufficiently small, uniformly at every input and every integer $b\ge n$,

~~~math
     \boxed{\displaystyle
       U_b\asymp P\min\left(1,\frac{\ln b}{y}\right).}                 \tag{1}
~~~

In particular $`U_n/(n\ln n)`$, $1/(y+\ln n)$, and $`\sup_{b\ge n}U_b/(n\ln b)`$ are comparable. All constants are absolute. Below we also give an additive approximation valid uniformly from the first digit to the first covering alphabet when $y$ is large.

For the single stride loss $T$ of the [alphabet estimate (2)](all-polynomial-size-alphabets-from-one-critical-stride.md), for instance when $q\asymp1/s$, we get

~~~math
         T\gg\frac{n\ln(1/s)}{y+\ln n}.
~~~

Here and in this application the comparison constants for $q$ are fixed. The denominator is measured entirely in the original prime, with no choice of an algebraic lift.

## Summability at the actual minimizing pairs

Let $n=2^j$ and minimize $S$ over the eligible $p,x$ at each $j$. Use $`S_j`$ for the minimum, $`s_j=S_j/n`$, $`J_j=\ln(1/s_j)`$, and write

~~~math
     D_j=\max_{\rm ties} U_n/S_j,\qquad y_j=\min_{\rm ties} y.
~~~

Let $`t_j`$ be the minimum binary log count divided by $2^j$ at width $2^j$ among nontorsion algebraic units. Under failure of uniform exponential growth we have $`t_j\to0`$. For every sufficiently large $m$,

~~~math
   \boxed{\displaystyle
       \sum_{j\ge m}\left(\frac{J_j D_j}{j}
                  +\frac{J_j}{s_j(y_j+j)}\right)\ll t_m^{1/3}.}        \tag{2}
~~~

This strengthens the [logarithmic upper bound (8)](all-polynomial-size-alphabets-from-one-critical-stride.md#a-consequence-for-the-sum-of-stride-losses) to **convergence without exceptional indices**. It applies also to the maximum over all ties and all integer alphabets $b\ge n$ after replacing $`U_n`$ by $`U_b\ln n/\ln b`$. In particular one gets convergence for every polynomial size alphabet $b=\lfloor n^C\rfloor$, $C>0$, by monotonicity for $`C<1`$.

There is a stronger weighted conclusion. For each $\epsilon>0$ write $w(v)=1+\ln(1+v)$. Under the same hypothesis,

~~~math
   \boxed{\displaystyle
     \sum_{j\ge m}
       \frac{1}{w(J_j)^{1+\epsilon}}
       \left(\frac{D_j}{j s_j^{1/3}}
                  +\frac{1}{s_j^{4/3}(y_j+j)}\right)
           \ll_\epsilon w(\ln(1/t_m))^{-\epsilon}.}                    \tag{3}
~~~

Thus any of the following would suffice for uniform exponential growth.

* On a set of divergent reciprocal sum, $`D_j\gg s_j^{1/3}w(J_j)^{1+\epsilon}`$ for some $\epsilon>0$.
* On a set of divergent reciprocal sum, $`y_j\ll j/(s_j^{4/3}w(J_j)^{1+\epsilon})`$ for some $\epsilon>0$.
* On a set of positive upper logarithmic density, $`D_j\gg s_j^{1/3}/J_j^{1-\delta}`$ for some fixed $`0<\delta<1`$.

For the last implication, under failure $`J_j\ll\ln j`$ by the [all-prime lower bound and degree estimate](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime). Through $N$ with reciprocal mass of the set at least $c\ln N$, the first sum in (3) would therefore be at least a constant times $(\ln N)^\delta/(1+\ln\ln N)^{1+\epsilon}$. This is impossible.

## From a small alphabet to coverage

For $2\le b\le K$ choose a power of two $r\le b/2$ with

~~~math
          \ln(|A_{2r}|/|A_r|)\ll U_b/\ln b .
~~~

This follows by telescoping the successive dyadic increments. The [digit estimate (3)](the-entire-digit-alphabet-without-an-additive-error.md#a-doubling-estimate-on-a-mask), with $`B=A_r`$, gives

~~~math
              P\le S+U_b+O(U_b\ln K/\ln b).
~~~

Indeed $B$ is centrally symmetric, $`B+B=A_{2r}`$, and the sum of the scalar dilates $2^i B$ over $`0\le i<\lceil\log_2(K+1)\rceil`$ contains $`A_K`$ since $B$ contains $`A_1`$. This proves the lower bound in (1) even for $`2\le b<n`$, using $P-S\gg P$. For $b\ge K$ the claim is immediate.

## Interpolation up to the first norm obstruction

For the upper bound in (1) the trivial estimate suffices when $y\le10\ln(2n)$. Otherwise the [failed scalar cap inequality (3)](../2026-12-17/reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#a-failed-digit-cap-in-one-and-two-dimensions) gives a monic irreducible unit polynomial vanishing at $x$, of degree $d$, log Mahler measure $H$, with

~~~math
   P>nH+(v-2H)d,\qquad v=y-\tfrac12\ln\ln(2n)-C_0,\quad H\lt P/n .
~~~

Indeed $v\ge9\ln(2n)$ eventually, so the hypotheses there hold. Take an irreducible factor through $x$ as in the scalar proof. Its measure is less than two, forcing the two unit ends. A cyclotomic order $a\ge n$ is impossible since $d\le P/v$ while $`\varphi(a)\ge a/(1+\log_2 a)`$. Let $\alpha$ be a root.

All labeled readings through $`b_0=\lfloor K/(2n)^2\rfloor`$ have exactly their native equalities at $\alpha$. Indeed for any nonzero native difference its log absolute norm is at most

~~~math
          nH+d\ln(nb_0)\lt P
~~~

by the displayed bound on $P$. Reduction cannot kill that difference. At the binary alphabet the [small count bound (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) therefore gives $nH\le S$ for sufficiently small $s$.

For every $b$ native packing gives

~~~math
           \ln|A_b|\le nH+d\ln(1+2nb) .                              \tag{4}
~~~

For clarity, scale each embedding $\sigma$ by dividing by $`\max(1,|\sigma\alpha|^{n-1})`$. The native readings have maximum coordinate modulus at most $nb$. Distinct readings are separated in this norm by at least $\exp(-(n-1)H/d)$ by the integral norm of the difference. Packing disjoint balls of half that radius in real dimension $d$ proves (4), and reduction can only decrease the count. Since $d\ll P/y$, this proves (1).

In the same range $y>10\ln(2n)$ we in fact have for **all** $b\ge1$

~~~math
   \boxed{\displaystyle
      U_b=\min(P-S,d\ln b)+O(d\ln(2n)),\qquad
      dy=P-S+O(d\ln(2n)).}                                            \tag{5}
~~~

For $`b\le b_0`$ take $a=\lfloor(b+1)/2\rfloor$. Add an arbitrary word of digits $0,\ldots,a-1$ on the first $d$ positions to $a$ times a binary reading. These are $`a^d|A_1|`$ distinct readings since the first $d$ columns give an integral basis of $\mathbb Z[\alpha]$ modulo $a$, and the digits fit the cap $b$. Thus

~~~math
            d\ln b-d\ln2\le U_b\le d\ln(1+2nb).
~~~

At $`b=b_0`$ this lower bound, and at $b=K$ the upper bound (4), give the second formula in (5). Monotonicity between $`b_0`$ and $K$ proves the first formula on that interval and beyond. Below $`b_0`$ it follows from the two-sided estimate and $`U_b\le P-S`$.

## Charging every bit length to a drop of the native minimum

Use the [original prime width theorem (1)–(3) and lift estimate (10)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments), in which the names of the two rates differ from ours. For a fixed absolute integer $A$ put

~~~math
       L_j=\ln(1/t_j),\qquad \Delta_j=t_j-t_{j+A}.
~~~

The native rates are nonincreasing by concatenation. The cited results give $`s_j\ge t_j-O(\exp(-c L_j/\Delta_j))\ge t_j/2`$ eventually, with zero error for zero decrease. Also $`s_j\to0`$ by the [degree comparison (5)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime).

For all sufficiently large $j$, define

~~~math
      R_j=\max_{\rm ties}\ \sup_{b\ge n}\frac{U_b}{n\ln b}.
~~~

We claim the pointwise bounds

~~~math
       \frac{s_jD_j}{j}\asymp R_j\asymp\frac1{y_j+j}
                         \ll \frac{\Delta_j t_j^{1/3}}{L_j}.            \tag{6}
~~~

The comparisons are (1), taking $b=n$ for the lower bound. To bound $`R_j`$ at a regular index use the cited theorem's equality $`s_j=t_j`$ and (10) there. At **every** minimizing pair a nontorsion unit reducing to $x$ has degree $`d\ll n\Delta_j t_j^{1/3}/L_j`$ and log measure $`H\le s_j`$. The latter inequality follows also from exact transfer of the binary partition and the small count bound. By (4), $`R_j\ll d/n`$. At the exceptional indices the defining inequality of the same theorem is

~~~math
                    j\Delta_j t_j^{1/3}\gg L_j .
~~~

There $`R_j\le P/(n\ln n)\ll1/j`$ directly. This proves (6) also on the exceptional set. In this last argument $P$ can be bounded by $n\ln2$ before taking the maximum over primes.

By (6) and $`s_j\ge t_j/2`$ each summand in (2) is at most $`C\Delta_j t_j^{-2/3}`$. The integrals of $u^{-2/3}$ over $`[t_{j+A},t_j]`$ dominate these bounds up to constants. Those intervals overlap at most $A$ times away from their endpoints, proving (2).

For (3), the function $s^{4/3}w(\ln(1/s))^{1+\epsilon}$ increases in $s$ for sufficiently small $s$. Thus (6) bounds each summand by a constant times

~~~math
                \frac{\Delta_j}{t_j L_j w(L_j)^{1+\epsilon}} .
~~~

For small $u$ the integrand $1/(u\ln(1/u)w(\ln(1/u))^{1+\epsilon})$ decreases with $u$. Its integral over $`[t_{j+A},t_j]`$ therefore dominates this expression. The integral from zero to $`t_m`$ is $`O_\epsilon(w(L_m)^{-\epsilon})`$ by substitution, proving (3).

These estimates do not force the enlarged alphabet to expand by the stated amount. In particular the argument permits a long interval of widths with a single low-degree source and with $y$ much larger than $\ln n$.
