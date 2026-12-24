# Two chains and a fixed list of polylogarithmic strides

## A finite list before choosing the prime

Put $W=\ln n$, $L=\ln W$ and $l=\ln L$. For an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$ write

~~~math
     S_m(y)=\ln\#\left\{\sum_{a=0}^{m-1}b_a y^a\bmod p:
                                         b_a\in\{0,1\}\right\}.
~~~

**Theorem.** There is an absolute $c>0$ such that for every sufficiently large $n$ there are two lists $`U_n,V_n`$ of positive integers at most $(\ln n)^5$ with

~~~math
 \boxed{\begin{aligned}
        |U_n|&\ll W/l,&
            \max_{t\in U_n} S_n(x^t)&\ge c n\,l/L,
        \\ |V_n|&\ll W,&
            \max_{t\in V_n} S_N(x^t)&\ge cN,\qquad
                           N=\lfloor n/L\rfloor .
 \end{aligned}}                                                       \tag{1}
~~~

The lists depend only on $n$. The bounds hold for **every** $p,x$ as above. Each stride is a power of two or a power of two times one odd prime. The first list has $o(\ln n)$ entries. The second gives an absolute exponential rate throughout $1\le m\le N$ at one stride, with $c/2$ in place of $c$, since $`S_N\le\lceil N/m\rceil S_m`$.

This retains the [two growth bounds at subpolynomial strides](a-longer-binary-word-at-subpolynomial-strides-for-every-prime.md#two-bounds-at-the-original-prime) while reducing the largest stride to a fixed power of $\ln n$. The open problem is to get $`S_n(x)\ge c'n`$ at the original multiplier. The substitution of $T^t$ for $T$ can still use $t(m-1)+1$ consecutive positions.

## Construction and a stronger alternative

Set $D=(W/L)^3$, $A=200$ and $b=\lceil 32W/L\rceil$. Use the following parameters, with $\epsilon$ a sufficiently small absolute constant.

~~~math
 \begin{array}{c|c|c|c}
   \text{list}&m&q&\delta\\ \hline
   U_n&n&2^{\lfloor(\log_2 L)/2\rfloor}&\epsilon l/L
   \\ V_n&N&2&\epsilon
 \end{array}
 \qquad
      k=\min\{i:q^i\ge W D\},\qquad Q=q^k .
~~~

For $0\le i\le k$ take the first $b$ primes in

~~~math
                 [R_i,2R_i],\qquad R_i=A W Q/q^i ,
~~~

and write $`\mathcal P_i`$ for these primes. They exist by the prime number theorem, since $`R_i\ge AW`$. Form the union of the following three lists.

1. The powers $q^i$ for $0\le i\le k$.
2. The products $r q^i$ for $`r\in\mathcal P_k`$ and $0\le i\le k$.
3. The products $r q^i$ for $0\le i\le k$ and $`r\in\mathcal P_i`$.

The count is at most $(k+1)(2b+1)$, giving the stated sizes since $k=O(L/l)$ in the first case and $k=O(L)$ in the second. The largest stride is at most

~~~math
             2AW Q\le 2A q W^5/L^3\le W^5
~~~

for sufficiently large $n$.

In fact at least one of the following holds.

* Some $`S_m(x^{q^i})>\delta m`$.
* For at least half the primes $`r\in\mathcal P_k`$, some $`S_m(x^{r q^i})>\delta m`$.
* At a **single** $i$, for at least half the primes $`r\in\mathcal P_i`$,

~~~math
               S_m(x^{r q^i})\gg\min(m,n/q).                        \tag{2}
~~~

In the last case all these strides lie in $[AWQ,2AWQ]$. As $q\delta$ is small and $m\le n$, any alternative proves (1).

## What a slow chain gives

Suppose $y$ has order at least $n$ and $`S_m(y^{q^i})\le\delta m`$ for $0\le i\le k$. Write $`d_\theta`$ and $`H_\theta`$ for the degree and log Mahler measure of the minimal polynomial of a unit $\theta$. There is a nontorsion algebraic unit $\beta$ whose minimal polynomial vanishes at $y^Q$ modulo $p$, satisfying

~~~math
           H_\beta\ll\delta,\qquad
           \frac{d_\beta}{H_\beta}\ll\frac{\delta m D}{Q}
                                     \le \frac{\delta n}{W}.         \tag{3}
~~~

Indeed $q\delta$ and $(k+1)\delta m/n$ are sufficiently small for the [simultaneous comparison (2)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#a-common-terminal-factor). As in [the common root argument](a-longer-binary-word-at-subpolynomial-strides-for-every-prime.md#the-same-algebraic-root-through-all-the-comparisons), the order cannot drop below $m$ along the chain. Just before the first drop a nontorsion factor of degree $O(\delta m)$ and log measure $O(\delta)$ would reduce to a residue of order less than $qm$, contradicting the norm bound $\ln p\ll q\delta m$.

The terminal root is therefore nontorsion and is the $`Q`$th power of a root $\alpha$ of degree $O(\delta m)$. The [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`1/H_\alpha\ll D`$, including bounded degrees by finiteness. Since $`d_\beta/H_\beta=d_\alpha/(Q H_\alpha)`$, this proves (3). No reduction of $\alpha$ to $y$ is required.

Fix a small absolute $a>0$, say $10^{-3}$. By choosing $\epsilon$ small, we have

~~~math
                H_\beta\le a,\qquad d_\beta\le a n/W .             \tag{4}
~~~

## The prime choices

For any nontorsion unit $\gamma$ of degree at most $n$ and any one of the prime lists above, at least half the primes in that list simultaneously satisfy

~~~math
       \mathop{\mathrm{ord}}_p(x^r)\ge n,\qquad
       \mathbb Q(\gamma^r)=\mathbb Q(\gamma),\qquad
                              H_{\gamma^r}=rH_\gamma .              \tag{5}
~~~

In fact exclude the primes dividing $`d_\gamma`$, of which there are at most $W/L$ since all are at least $W$. Exclude also those for which $\mathbb Q(\gamma)$ contains a primitive $`r`$th root of unity. The product of their values of $r-1$ is at most $n$ by the degree of the cyclotomic field of the product of the primes, so these too number at most $W/L$. Finally, a failure of the order condition implies $`r\mid\mathop{\mathrm{ord}}_p(x)`$ and $`\mathop{\mathrm{ord}}_p(x)<2R_i n`$. If any such prime exists the number of these exclusions is at most $2W/L$ for large $n$, since $`R_i\le W^5`$. This leaves more than half.

For a remaining prime let $E=\mathbb Q(\gamma^r)$ and $e=[\mathbb Q(\gamma):E]$. Then $r\nmid e$. Taking the relative norm of $\gamma^r$ shows that $(\gamma^r)^e$ is an $`r`$th power in $E$. Bézout makes $\gamma^r$ itself an $`r`$th power in $E$, and the exclusion of primitive roots of unity gives $\gamma\in E$. The log measure identity follows from equality of degrees.

## Compare two terminal roots

Assume the first alternative fails and take $\beta$ from (3) at $y=x$. First consider

~~~math
                              A W H_\beta\ge1 .                       \tag{6}
~~~

Take $`r\in\mathcal P_k`$ satisfying (5) at $\gamma=\beta$. Then $\theta=\beta^r$ has

~~~math
     d_\theta\le an/W,\qquad 1\le H_\theta\le 2A W a ,
~~~

and reduces to $x^{rQ}$. If the counts on the second chain $x^r,(x^r)^q,\ldots,(x^r)^Q$ are all at most $\delta m$, (3) and (4) give another nontorsion unit $\beta'$ reducing to $x^{rQ}$ with $`d_{\beta'}\le an/W`$ and $`H_{\beta'}\le a`$.

These two units must be conjugate. Otherwise their distinct monic irreducible polynomials $P,P'$ have nonzero resultant divisible by $p$. Put $`d=d_\theta+d_{\beta'}`$. By the Vandermonde determinant on all the roots of $PP'$,

~~~math
 \ln p\le\ln|\mathop{\mathrm{Res}}(P,P')|
       \le \tfrac12\ln|\mathop{\mathrm{disc}}(PP')|
       \le \tfrac d2\ln d+(d-1)(H_\theta+H_{\beta'})<\ln p.            \tag{7}
~~~

Indeed the individual discriminants are nonzero integers, and a row at a root $z$ has norm at most $`\sqrt d\,\max(1,|z|)^{d-1}`$. For the strict inequality the upper bound is at most $(a+4Aa^2+o(1))n$ and $\ln p\ge(n-1)\ln2$. But conjugacy is impossible since the log measures differ. Therefore every prime retained in (5) gives the second alternative.

## Returning to a smaller power when the height is small

Now suppose $`AW H_\beta<1`$. Set $`\gamma_k=\beta`$. For $i=k-1,\ldots,0$ choose $`\gamma_i`$ whose minimal polynomial is an irreducible factor of $`P_{\gamma_{i+1}}(T^q)`$ vanishing at $x^{q^i}$ modulo $p$, with $`P_\gamma`$ denoting a minimal polynomial. This is possible by reduction and monicity. These units are nontorsion. The new chain can use different roots from the one proving (3). In particular it has the specified reductions at **every** step.

Write $`d_i=d_{\gamma_i}`$ and $`H_i=H_{\gamma_i}`$. As $`\gamma_i^q`$ is conjugate to $`\gamma_{i+1}`$, one has

~~~math
   d_{i+1}\le d_i\le qd_{i+1},\qquad
   \frac{H_i}{d_i}=\frac{q^i}{Q}\frac{H_\beta}{d_\beta},
       \qquad R_i H_i=AW\,\frac{d_i H_\beta}{d_\beta}.               \tag{8}
~~~

Let $j$ be the least index with $`d_j\le a n/W`$, which exists by (4). We claim $`R_j H_j\ge1`$. If $j=0$, then $`H_0\gg1/D`$ by the degree estimate, and $`R_0=AWQ`$. Otherwise $`d_j>a n/(qW)`$, so (3) and (8) give

~~~math
                 R_jH_j\gg\frac{a W}{q\delta}\longrightarrow\infty .
~~~

Here $`H_\beta/d_\beta\gg W/(\delta n)`$. Since $`R_k H_k<1`$ and the quantities $`R_i H_i`$ decrease by a factor at most $q$ in a step, we can choose a single $i\ge j$ with

~~~math
                       1\le R_i H_i\lt q,\qquad d_i\le an/W .            \tag{9}
~~~

For every prime $`r\in\mathcal P_i`$ retained by (5) at $`\gamma_i`$, put $`\theta=\gamma_i^r`$. Then $`1\le H_\theta\le 2q`$, $`d_\theta\le an/W`$, and the minimal polynomial of $\theta$ vanishes at $x^{r q^i}$. At

~~~math
                   w=\min\big(m,\lfloor n/(32q)\rfloor\big)
~~~

all binary equality tests at $\theta$ agree with those at $x^{r q^i}$. A nonzero difference at $\theta$ has log absolute norm at most $`w H_\theta+d_\theta\ln n\le n/16+an<\ln p`$, and algebraic equalities reduce to equalities. The [binary lattice estimate (4)](a-longer-binary-word-at-subpolynomial-strides-for-every-prime.md#a-short-comparison-allows-a-large-final-measure) at $\theta$ gives $`S_m(x^{r q^i})\ge w(\ln\sqrt2)/48`$. This proves (2) and completes the proof of (1).

## A bound summed over dyadic powers

There is a version which sees the full distribution of the counts. Use $q=2$ and the same $`Q,k,\mathcal P_i`$ as for $`V_n`$, but use the full word length $n$. Define

~~~math
      s_i(y)=\frac1n S_n(y^{2^i}),\qquad
      F(y)=\sum_{i=0}^k \frac{s_i(y)}{\ln(e/s_i(y))}.
~~~

For an absolute $`c_1>0`$ at least one of the following holds.

* $`F(x)\ge c_1`$.
* At least half of $`r\in\mathcal P_k`$ satisfy $`F(x^r)\ge c_1`$.
* For a single index $i$, at least half of $`r\in\mathcal P_i`$ satisfy $`s_i(x^r)\ge c_1`$.

Indeed if $`F(y)<c_1`$ and $y$ has order at least $n$, the [selection of a chain (1)](selecting-a-chain-from-all-the-dyadic-counts.md#a-bound-at-the-last-power) gives $`d_\beta/H_\beta\ll n s_0(y) D/Q`$ and $`H_\beta\ll s_k(y)`$. The two endpoint rates can be made arbitrarily small by decreasing $`c_1`$, so (4) holds. Under (6), applying the same estimate to $y=x^r$ now contradicts (7) whenever $`r\in\mathcal P_k`$ satisfies (5) and $`F(x^r)<c_1`$. In the other case (8)–(9) apply with $q=2$ and the bound on $`d_\beta/H_\beta`$ just given, proving the third alternative.

In particular if all the rates in this test are at most $u$, then

~~~math
      \sum_{i=0}^k \left(s_i(x)+
                \frac1b\sum_{r\in\mathcal P_k}s_i(x^r)+
                \frac1b\sum_{r\in\mathcal P_i}s_i(x^r)\right)
                       \gg \ln(e/u).                                \tag{10}
~~~

For the first two cases multiply the weighted lower bounds by $\ln(e/u)$. In the third case $`u\ge c_1`$, so $\ln(e/u)$ is bounded. For example if $u=O(l/L)$, the left side must be $\gg l$. Thus when the maximum is of the order of the first rate in (1), a positive fraction of this test, weighted as in (10), has rates of that order.

## What would obstruct a longer word

Use the same list $`V_n`$ of dyadic powers and products with primes as in (1), and set

~~~math
           M=\lfloor n l^2/L\rfloor,\qquad
           \eta=\epsilon M/n .
~~~

For any fixed $`0<\gamma<1`$ and $`\gamma/2<\kappa<1/2`$, choose $\epsilon$ sufficiently small in terms of these parameters. Suppose

~~~math
                   S_M(x^t)\le\epsilon M\qquad(t\in V_n).            \tag{11}
~~~

On a chain starting at $y$ use the consecutive-width recurrences $`G_i`$ for $`y_i=y^{2^i}`$ in (3) with length $M$ and threshold $\epsilon$. Define $`m_i`$ to be the largest integer $j$ with $`G_i`$ in the ideal $`(p,T-\widetilde y_i)^j`$, using any integer representative. A change at $`0<i<k`$ means that exactly one of $`G_{i-1},G_i`$ is an even polynomial.

Either the chain starting at $x$ or the chains starting at $x^r$ for at least half the $`r\in\mathcal P_k`$ must satisfy **both**

~~~math
 \begin{aligned}
     \#\{i:\text{a change occurs at }i,\ m_i>\eta^{-\kappa}\}
                         &>\eta^{-\gamma},
     \\ \#\{i:m_i\le C l\}&\gg 1/\eta
 \end{aligned}                                                       \tag{12}
~~~

for a constant $C$ depending on the fixed parameters.

Indeed call a chain successful for this argument if it gives (3) at $m=M$, $\delta=\epsilon$. If the chain at $x$ is successful, (8)–(9) and the ensuing norm transfer exclude the small-height case, since the lower bound in (2) would be an absolute multiple of $M$ for $q=2$. Thus (6) holds. For every prime retained by (5) the chain starting at $x^r$ must fail, by (7). All chains considered in this argument start at order at least $n$.

On a failing chain the order argument still applies. Since $(k+1)\eta\ll\epsilon l^2$ and $\ln(1/\eta)\sim l$, the [comparison through changes of parity](rotation-symmetry-through-runs-of-even-recurrences.md#a-common-root-through-changes-of-parity) proves the first line of (12) by contraposition. The [unconditional terminal estimate (2)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#a-common-terminal-factor) forces $`\eta\sum_i m_i^{-2}\gg1`$. The contribution of $`m_i>C l`$ is at most $(k+1)\eta/(C l)^2$, so the second line follows for large $C$.

The two sets of vertices in (12) are disjoint for sufficiently large $n$. Excluding their simultaneous occurrence would extend the absolute rate in the second line of (1) to $M$ positions.
