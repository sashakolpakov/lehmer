# The cost of the degree at consecutive powers of one multiplier

Write $H_d$ for the minimum positive log Mahler measure of algebraic units of degree at most $d$. Suppose $\beta$ is a nontorsion unit of degree $d$ with

~~~math
  H=\ln M(\beta)<2H_d,\qquad
     \gcd\{j>0:[X^j]P_\beta\ne0\}=1 ,
~~~

where $P_\beta$ is its minimal polynomial. Take a **single** word $W(X)=\sum_{j=0}^{N-1}B_jX^j$ of independent fair bits. For any $M\ge1$ write

~~~math
  V=(W(\beta^i))_{1\le i\le M},\qquad
  h=\sum_{i=1}^M\ln M(\beta^i),\qquad
  D=Md,\qquad R=N/D .
~~~

Here $M$ without an argument is the number of readings. Let $Y_{N,k}$ be the number of different vectors using exactly $k$ ones. Put $f(R)=R^{1/4}(\ln R)^{3/4}$ and $g(h)=h^{-1/3}\ln(1/h)$.

**Theorem.** For sufficiently large $R$,

~~~math
        -\ln\max_v\Pr(V=v)\gg D f(R).                                 \tag{1}
~~~

If also $h$ is sufficiently small, then for every $|2k/N-1|\le1/64$,

~~~math
       \boxed{\displaystyle
         \ln Y_{N,k}\ge Nh+cD\min\{f(R),g(h)\}.}                       \tag{2}
~~~

All constants are absolute. There is no upper bound on $M$ in terms of $R$ in (1). Both conclusions hold also for any nontorsion unit without torsion quotients between distinct conjugates, with no comparison between $H$ and $H_d$.

We give a [finite group version](#keeping-the-gain-at-the-original-prime) of (2) with no subtraction from $Nh$. Here $h\asymp M^2H$. Thus the extra term when $R$ is large enough is of order $d M^{1/3}H^{-1/3}\ln(1/(M^2H))$.


## Counting the products of exponents

Write $e_i=[\mathbb Q(\beta):\mathbb Q(\beta^i)]$. The [power degree count (6)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged) gives at least $M/6$ indices $i\le M$ with $e_i=1$. In the version without torsion quotients every $e_i=1$. Since $\ln M(\beta^i)=iH/e_i$, this proves the assertion about $h$. The minimal polynomials for different exponents are distinct by their different absolute logarithmic heights.

Take $Q$ large, and use all $s\asymp Q/\ln Q$ primes $q$ in $[Q,4Q]$. We claim that

~~~math
     \#\{iq:1\le i\le M,\ q\text{ selected},\ e_{iq}=1\}
                              \gg Ms .                                \tag{3}
~~~

The [proof of the prime selection (7)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#one-prime-preserving-almost-every-index) works for a positive proportion of these primes. Use its upper endpoint $4Q$ and lower endpoint $Q$. In that proof the small subgroup exclusions cost at most $3\pi(4\eta Q)+O(\sqrt Q\ln Q)$, less than half the primes upon taking $\eta$ small. On the remaining primes the sum of the upper bounds for the fractions of $i$ losing degree is $O(1/\ln Q)$, including $\sum_q1/q$ for the exceptional base prime. Hence for $\gg s$ choices of $q$, at most $M/12$ indices have $e_{iq}>e_i$. There are $\gg Ms$ pairs with $e_{iq}=1$.

Even counting all the pairs, the number of ordered coincidences $iq=jr$ with $q\ne r$ is at most $s^2 M/Q$. Indeed $r\mid i$ and $i$ determines $j$ once $q,r$ are fixed. This is $o(Ms)$ uniformly in $M$, proving (3).

Put $P=\prod_{i\le M}P_{\beta^i}$. Each index counted in (3) contributes $d$ distinct roots to the union of the $q$-th powers of the roots of $P$. Thus that union has size $\gg sD$. Apply the [shift comparison (7)–(9) and vector extraction](counting-all-the-degrees-in-a-common-binary-relation.md#from-the-union-to-the-word), with $Q=\sqrt{R'\ln R'}$ at $R'=\lfloor N/4\rfloor/D$. The comparison uses the whole interval $[Q,4Q]$ here, as allowed in the successive resultant bound. In this application $\deg P$ is between $D/6$ and $D$. This proves (1).

## Adding the measure at a fixed cardinality

The polynomial $P$ is squarefree, of degree at most $D$ and log measure $h$. Every irreducible factor has an expanding root by Kronecker's theorem. Consequently evaluating at all the expanding roots distinguishes exactly the vector readings, also when the positions are reversed in the contracting representation. Indeed a difference vanishing on those roots is divisible by every factor over the rationals.

The [fixed-cardinality volume estimate (3)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#simultaneous-control-of-the-count) therefore applies with $P,D,h$ in place of a single minimal polynomial, degree and log measure. The contracting map has the reciprocals of the expanding roots as eigenvalues. It has a cyclic vector by distinctness, absolute determinant $e^{-h}$, and the volume estimate uses $|P(1)|\ge1$. These verify the polynomial inputs to the argument. For $400000D\le L\le N$ we obtain, with $l=\lfloor L/4\rfloor$,

~~~math
       \ln Y_{N,k}\ge (N-L)h
                  +\ln|\mathop{\mathrm{supp}} V_l|-\ln(l+1)-C D ,
~~~

where $V_l$ uses the first $l$ sites. Take $L=\min(N,\lfloor\epsilon D h^{-4/3}\ln(1/h)\rfloor)$ with $\epsilon>0$ small and absolute. By (1) the support term is at least $c_1 D f(L/D)$. This absorbs $Lh$ with at least half to spare by decreasing $\epsilon$, since $u/f(u)$ increases for large $u$. The other losses are $o(D f(L/D))$ as $L/D\to\infty$. This gives (2).


## Keeping the gain at the original prime

Let $p$ be a sufficiently large odd prime, $n=\lceil\log_2p\rceil$, and $y$ of order at least $n$ modulo $p$. Use the [exact mask theorem](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), with $u=\ln\sqrt2$ and $b=B_n(y,u)/n$ sufficiently small. Take its unit $\beta$ with the extended threshold specified below. Suppose $\beta$ satisfies the hypotheses of (1), including the alternative without torsion quotients. For $M\le 1/(512b)$ put $R=n/(Md)$ and retain $D=Md$ and $h$ from above. For $h$ sufficiently small and $|2k/n-1|\le1/64$,

~~~math
   \boxed{\displaystyle
       \ln\#\{(W(y^i))_{i=1}^M:\textstyle\sum B_j=k\}
                \ge nh+cD\min\{f(R),g(h)\}.}                           \tag{4}
~~~

Here the word has width $n$. In particular one can use the [finite choice by cost and rank](a-quadratic-bound-on-every-dense-list-of-powers.md#a-finite-choice-of-multiplier) whenever its cost per bit is less than $2H_{n-1}$ and sufficiently small. Then the exponent gcd is one and $H\le b<2H_{n-1}\le2H_d$. For arbitrary small costs the [dense-list estimate](a-quadratic-bound-on-every-dense-list-of-powers.md#every-dense-sublist-of-the-finite-readings) applies with a different degree and absolute constants.

### Transferring all the readings at one threshold

Write $L_w(v)$ for the greatest-rank minimizing lattice at threshold $v$ for the modular vector through power $M$ and width $w$. As usual minimize $`(w-\mathop{\mathrm{rank}}L)v+\ln\det L`$ over its integer relations. Let $L'_w(v)$ impose also zero integer coefficient sum. Write $L^y_w(v)$ for the ordinary minimizer at $y$ alone with cost $B_w(y,v)$.

Fix a sufficiently small absolute $\sigma\le10^{-40}$. Suppose $L'_{\lfloor n/3\rfloor}(\sigma)\ne0$, and put $`D'=n-\mathop{\mathrm{rank}}L_n(\sigma)`$. Then

~~~math
                 1\le D'\le2\sigma n,\qquad t=n/(16D').
~~~

Indeed a full rank lattice would have index at least $p$. Translating a shorter nonzero minimizer uses every site by isometric inclusion and the end-coordinate property, so the [coordinate projection estimate (2)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold) applies. The shifts preserve all constraints.

To fix the unit independently of $M$, put $`k_0=n-\mathop{\mathrm{rank}}L^y_n(u)`$, $T=\ln(1/b)/(256b)$, $W_0=\lfloor n/(256b)\rfloor$ and $t_0=\max(T,n/(16k_0))$. Here $0<k_0\le D'$ by inclusion. For $W_0\le w\le2W_0$, concatenation, the nonincrease of codimension under shifts and the [codimension bound (7)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#raising-the-threshold-throughout-a-longer-interval) give

~~~math
 \begin{aligned}
 B_w(y,t_0)&\le\lceil w/n\rceil nb+k_0T+n/16
            \\ &\le (6/256+b+1/16)n<\ln p .
 \end{aligned} \tag{5}
~~~

The proof of the exact mask theorem thus works with $t_0$ throughout. Namely the ordinary minimizers are saturated in the ambient lattice since the saturation index divides $p$. Their positive codimensions are nonincreasing, so consecutive ones agree at some $W_0\le w<2W_0$. The [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a primitive polynomial $G$ generating that minimizing lattice by its fitting shifts, with $G(y)=0\bmod p$.

Take $\beta$ from any irreducible factor of this $G$ vanishing at $y$ modulo $p$. As in that theorem all minimizing relations on masks below $W_0$ at thresholds through $t_0$ vanish at $\beta$. Here $Mn\le W_0$ and $t\le t_0$. Embedding $L_n(t)$ at each stride $i\le M$ gives

~~~math
               F\in L_n(t)\ \Longrightarrow
                \ F(\beta^i)=0\quad(1\le i\le M).                        \tag{6}
~~~

If the starting count-constrained lattice was zero we still use this same choice of $\beta$, since (5) itself uses only $k_0$ and $b$.

By (6) and the [projection count for a modular fiber](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#counting-the-readings-lost-under-reduction) at most $\exp(D'e^{-t})$ native vectors occur in any one modular fiber. Indeed the projected kernel has rank at most $D'$, and the same sublattice bounds follow by optimality at $t$. Equal projections give equal native vectors by (6). Hence (2) gives (4) with an additional subtraction $D'e^{-t}$.

### Absorbing the reduction loss

Here are the details that keep the coefficient of $nh$ equal to one. The [count-constrained projection argument](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#paying-for-the-loss-without-reducing-the-leading-term) gives

~~~math
          \ln\#\{(W(y^i))_{i=1}^M:\textstyle\sum B_j=k\}
                      \ge nh+\tfrac1{20}D'\ln(1/\sigma).              \tag{7}
~~~

To verify its hypotheses, the count kernel now has the $M$ modular evaluations. Its rank is still one less than the width since it contains $p$ times the sum-zero lattice. Both shifts preserve the constraints. For each width $3n/4\le m\le n$ the greatest-rank count minimizer at $\sigma$ is contained by padding in $L_n(t)$, hence its primitive gcd is divisible by $P=\prod_i P_{\beta^i}$. The gcd also vanishes at one. It has log measure at least $h$ and at most $\sigma$ by the echelon estimate, so is monic with unit constant term, using the end-coordinate property. The argument requires only these gcd properties. In particular its open-disk root count is positive. The codimension at the chosen shortened width is at least $D'$ by inclusion followed by the nonincrease of unconstrained codimension. All projection and rounding bounds in the cited calculation therefore hold with this gcd and with $h$ as lower bound on its log measure. This gives (7). Average it with the transferred version of (2) and use $t\ge1/(32\sigma)$.

Finally, if $L'_{\lfloor n/3\rfloor}(\sigma)=0$, the [zero-minimizer case](the-exact-small-measure-bound-at-one-fixed-cardinality.md#the-lattice-with-a-count-coordinate) gives the lower bound $n\sigma/384$, since the first coordinate still distinguishes the $n$ individual powers. This implies (4) for sufficiently small $h,b$ because $R\to\infty$ uniformly as $b\to0$ by the degree estimate of the exact mask theorem, and $f(R)/R\to0$. This completes the proof.
