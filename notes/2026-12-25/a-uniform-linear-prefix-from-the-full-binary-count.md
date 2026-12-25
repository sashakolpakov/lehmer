# A uniform linear prefix from the full binary count

## The estimate at one prime

Let $p>2^{N-1}$ be an odd prime and let $x$ have order at least $N$ in the multiplicative group of the field. Put

~~~math
 S_v=\ln\left|\sum_{j=0}^{v-1}\{0,x^j\}\right|,
               \qquad s_v=S_v/v,\qquad T_v=2S_v-S_{2v}.
~~~

Suppose the first $m$ powers have distinct sums with digits from $0$ to $m^4$, where $1\le m\le N$. Put $t=N/m$, $L=\ln(2t)$. All constants below are absolute.

**Theorem.** With

~~~math
       J=\frac{m^2\sqrt{t}\,L}{S_N}
~~~

we have, simultaneously at all integer lengths $1\le v\le N$,

~~~math
 \boxed{\displaystyle
 S_v\gg \min\left\{v,\ J\sqrt L,
                 \ J(v/J)^{1/7}\ln^{3/7}(2+v/J)\right\}.}             \tag{1}
~~~

In particular **every prefix of length at most $J$ has at least $\exp(cv)$ ordinary sums** for one absolute $c>0$. Up to an absolute constant $J$ is also a lower bound for the first width at which the log count per position can fall below $c$. At $N=\lceil\log_2p\rceil$ one may use the largest admissible $m$. The case $m=1$ always qualifies.

This proves the endpoint $\eta=1$ of the [count-dependent product bound (7)](an-unconditional-product-bound-for-two-binary-counts-at-one-prime.md#a-threshold-depending-on-the-long-count) for $Q=S_N$ throughout its range. In that notation $J=B/A$. Previously this endpoint required $S_N\le m t^{1/2-\epsilon}$ for fixed $\epsilon>0$. For example, when $S_N\asymp m\sqrt t$, the guaranteed linear range now reaches $m\ln(2t)$, with absolute constants in (1). The proof does not assume the existence of a sequence in that regime.

The input is a bound on overlap losses. If $s_N$ and $s_v$ are sufficiently small, put $\ell=\ln(1/s_N)$ and $\lambda=\ln(1/s_v)$. Then

~~~math
 \boxed{\displaystyle
    T_v^2 T_N\gg \frac{m^3\ell^3}{s_N}
                    \min\{1,\lambda/(\ell s_v^{1/3})\}.}              \tag{2}
~~~

This removes the condition on $Z$ in [the earlier estimate (4)](an-unconditional-product-bound-for-two-binary-counts-at-one-prime.md#an-estimate-for-both-losses).

The proof counts new roots only until enough have been added to a least common multiple. One marked irreducible factor forces this stopping point to be reached. No assumption on the number of other factors or their heights is needed.

## A comparison at a single marked factor

All polynomials in the argument are monic with unit constant coefficient. For a polynomial $P$ write $d_P$ for its degree, $f_P$ for its nontorsion degree with multiplicities, $H_P=\ln M(P)$, and $t_w(P)$ for the log Euclidean volume of its $w-d_P$ fitting coefficient shifts.

We first exclude the following configuration along a sequence. Let $G\mid A$ be integral, with a common nontorsion root of degree $n$. Suppose

~~~math
 \begin{gathered}
  t_W(G)\le Y,\qquad t_v(A)\le S,\qquad
       D=d_A\le v/2,\qquad d_G\le W/2,\qquad D\ll S,\qquad
       S\ll v,
  \\ l=\ln(W/Y)\to\infty,\qquad U=\sqrt{Wnl}/Y,\qquad
          |\ln U|+\ln(D/n)=o(l).
 \end{gathered}
~~~

It is impossible to have both

~~~math
                 S=o(nUl),\qquad SD=o(n^2U^2l).                    \tag{3}
~~~

Indeed, assume both and choose

~~~math
 B=\sqrt{\frac{S}{nl}\min\{U,U^2 n/D\}},\qquad
 a=\left\lceil C_0 Y/(nl)\right\rceil,\qquad
 M=\lfloor aB\rfloor,\qquad Q=10M\ln M .
~~~

Here $C_0$ is a sufficiently large fixed constant. We have $S/(nl)=o(B)$, $B^2+BD/n=o(U^2)$, $|\ln B|=o(l)$ and $a,M=\exp(l+o(l))$, using $Y/(nl)=e^l/U^2$. Take $M$ primes $q\in[Q,2Q]$ by the prime number theorem. At the common integer width

~~~math
                         V=3aD+4Mn
~~~

we have $2QV=o(W)$ since $W=e^{2l}nl/U^2$.

For each $q$ take the [sorted output](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) $R_q(G)$. Its roots are the powered roots, with rotations of $q$-power order chosen by sorting the multiplicity columns. It has degree $d_G$ and algebraic integer coefficients. Over embeddings of a common normal field,

~~~math
              \left\langle t_V(R_q(G))\right\rangle
                         \le t_{qV}(G)\le Y .
~~~

Use the same sorting steps on the marked irreducible factor $P$ of $G$. The output $R_q(P)$ divides $R_q(G)$ since every order statistic is monotone in the input multiplicities. It is squarefree of degree $n$ since each sorting step preserves zero-one entries and total degree. These facts are also used in [the terminal valuation argument](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#following-a-root-to-an-output-outside-the-input).

All roots of $R_q(P)$ have absolute logarithmic Weil height $q h$ where $h>0$ is the height of the mark. Thus the marked outputs alone give $Mn$ distinct positions. At most $D$ can already be roots of $A$.

Start at $A^a$ and adjoin the successive outputs $R_q(G)$ by monic lcm. Let $g_q$ be the nontorsion degree added, and stop when $\sum g_q\ge Mn/2$. The preceding count guarantees a stop since $D=o(Mn)$. The overshoot is at most $D$. At each step the [torsion excess](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-exact-excess) is at most $d_G/(q-1)$ because $G$ already divides the running polynomial. All degrees therefore fit at $V$.

Let $C$ be the current polynomial before a step and $I=\gcd(C,R_q(G))$. The [single step resultant bound (6)](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#charging-only-new-roots-at-each-prime) gives

~~~math
 \left\langle\ln|\mathop{\mathrm{Res}}(C/I,R_q(G)/I)|\right\rangle
                  \ge \lfloor a/2\rfloor (g_q-2f_G/a)_+\ln q .
~~~

Its proof needs $G^a\mid C$, which follows from $G\mid A$. The total deduction $2M f_G/a$ is $o(Mn)$ since $f_G\le D$. Sum the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) up to the stop. The running volumes telescope and the remaining volume costs are nonnegative. This gives

~~~math
                 aMn l\ll t_V(A^a)+MY
                            \ll a^2 S(1+Bn/v)+MY .
~~~

The last bound uses [the power inequality (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) at $\lceil(V-aD)/a\rceil$ shifts of $A$, then subadditivity in blocks of $v-D$ shifts. The implicit constants are independent of $C_0$ since $\ln Q/l\to1$ for each fixed choice. The first term divided by $aMn l$ is $O(S/(Bnl)+S/(vl))=o(1)$, the second is at most $1/C_0$. This proves the exclusion.

## The short count at an algebraic unit

Let $\alpha$ be any nontorsion algebraic unit of degree $d$. Write $S_w(\alpha)$ for the log count of ordinary binary sums at width $w$. Given $S_N(\alpha)\le Y$, put

~~~math
          l=\ln(N/Y),\qquad Z=\sqrt{Nd l}/Y,\qquad X=dZl .
~~~

For $1\le v\le N$ put $S=S_v(\alpha)$, $s=S/v$ and $\lambda=\ln(1/s)$. For large $l$ and sufficiently small $s$ we claim

~~~math
               \boxed{\displaystyle
       S\gg X\min\{1,\sqrt{\lambda/(l s^{1/3})}\}.}                 \tag{4}
~~~

Suppose a sequence violates (4) by factors tending to infinity with $l,\lambda\to\infty$. For any fixed $\delta>0$ the [short prefix theorem (1a)](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#the-bound) excludes a subsequence with $Z\ge e^{\delta l}$. We treat the remaining range by (3).

Use the [native polynomials and bounds (5)](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#setting-up-a-failed-bound) at $N,v$, denoting their polynomials by $G,F$. They vanish at $\alpha$, and $G\mid F$ by nesting of the optimizing lattices. We have

~~~math
 \begin{gathered}
  t_N(G)\ll Y,\qquad t_v(F)\ll S,\qquad d_G\le d_F\ll S/\lambda,
                \qquad f=f_F\ll S s^{1/3}/\lambda,
       \\ S=o(dZl),\qquad f S=o(d^2 Z^2 l).
 \end{gathered}                                                       \tag{5}
~~~

Here $d\le f$ gives $\lambda e^{\lambda/3}\ll S/d=o(Zl)$. Thus $|\ln Z|=o(l)$ and $\lambda=o(l)$. In particular

~~~math
   \frac{v}{d}=e^{o(l)},\qquad \frac{Y}{d}=e^{l+o(l)},\qquad
                \frac{N}{d}=e^{2l+o(l)} .
~~~

### Two widths in the squaring argument

We adapt the [squaring iteration](forcing-nontorsion-roots-in-every-short-multiple-by-squaring.md#what-is-kept-in-the-iteration). Here the short length can be too small to compare the volume of a divisor there with its volume at the long length. We keep a separate intermediate width for that comparison.

Start with long width $W=N$, mark $\beta=\alpha$ of degree $n=d$, and long degree budget $g=d_F$. Write $W,v,Y,S,g,f$ for the moving widths and budgets. Keep $l$ fixed, and put

~~~math
 \begin{gathered}
  u=\lfloor v\rfloor,\quad w=\lfloor e^{l/2}v\rfloor,\qquad
  \Phi=\frac{t_w(G)+W H_G}{Y}+\frac{d_G}{g},\qquad
  \Psi=\frac{t_u(F)+d_F}{S}+\frac{f_F}{f},
  \\ U=\sqrt{Wnl}/Y,\qquad b=\frac{S^2}{n^2 U^2 l},\qquad
               \Delta=\frac{f S}{n^2 U^2 l}.
 \end{gathered}                                                       \tag{6}
~~~

Both cost sums are initially bounded by (5), monotonicity and $(N-d_G)H_G\le t_N(G)$. We require $G,F$ to share the current mark. Divisibility between them will no longer be required.

We use at most $k=\lceil10\log_2 l\rceil$ strict moves. The moves below keep $S/v$ fixed, multiply each of $W,v,Y,S,g,f$ per unit of $n$ by a bounded factor bounded away from zero at a strict step, and leave these ratios unchanged at neutral steps. Thus, uniformly throughout,

~~~math
 \begin{gathered}
      v/n,\ S/n,\ f/n,\ g/n,\ U=e^{o(l)},\qquad
      w/n=e^{l/2+o(l)},\qquad Y/n=e^{l+o(l)},\qquad W/n=e^{2l+o(l)},
      \\ S/v=o(1),\qquad e^{l/2}S/Y=o(1),\qquad
                  \ln(W/Y)=l+O(\ln l).
 \end{gathered}                                                       \tag{7}
~~~

The first line means each indicated ratio has logarithm $o(l)$. With bounded costs, $n\le d_F\ll S=o(v)$ ensures that the floors cause no relative loss at the short width. The moves do not increase $S/(nUl)$ or $\Delta$, initially $o(1)$. They preserve $b$ at neutral steps and multiply it by at most $18/25$ at strict steps.

### Applying the comparison at each state

Let $A$ be any monic integral polynomial with unit constant coefficient vanishing at $\beta$, with $d_A\ll S$ and $t_u(A)\ll S$. Then $t_w(A)\ll e^{l/2}S=o(Y)$ by subadditivity in shifts. For $J_0=\gcd(G,A)$ the gcd and lcm inequality at $w$ gives $t_w(J_0)\ll Y$, since $d_A+d_G=o(w)$. Also $W H_{J_0}\le W H_G\ll Y$. As

~~~math
                \frac{\ln(W/d_{J_0})}{\ln(w/d_{J_0})}=O(1),
~~~

the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) for the excess over the Mahler term gives $t_{\lfloor W\rfloor}(J_0)\ll Y$. The degree error is $O(d_{J_0})=o(Y)$.

Apply (3) to $J_0\mid A$ using constant multiples of $Y,S$ and widths $\lfloor W\rfloor,u$. The logarithmic parameter is asymptotic to $l$ and the new $U$ comparable to that in (6). All small logarithm requirements follow from (7). Since $S/(nUl)=o(1)$, we must have

~~~math
                            S d_A\gg n^2 U^2 l .                     \tag{8}
~~~

Otherwise a subsequence would satisfy both conditions in (3). In particular taking $A=F$ gives $b\gg1$. No such $A$ can have $d_A\ll f$ since $\Delta=o(1)$.

### Making the moves

Write $F^\pm$ for the monic associates of $F(\pm T)$, and $F_1,F_2$ for the larger and smaller multiplicity layers above a square, likewise for $G$. Degrees and nontorsion degrees add across the layers, $H_{G_1}+H_{G_2}=2H_G$, and [interleaving (7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives $t_j(F_1)+t_j(F_2)\le t_{2j}(F)$ when $j>d_F$, likewise for $G$. Set

~~~math
 D=F_2(T^2),\qquad I=\gcd(F,\mathop{\mathrm{lcm}}(F_1,F_1^-,D)).
~~~

By the [torsion and quotient calculation](forcing-nontorsion-roots-in-every-short-multiple-by-squaring.md#detecting-the-next-step), both $F/I$ and $F/D$ have log volume $O(S)$ at $u$, and $F/I$ has no torsion roots. Thus $d_{F/I}\ll f$ and (8) forces $I(\beta)=0$.

**Both signs occur.** If $D(\beta)=0$, both layers of $F$ contain $\beta^2$. With $e=[\mathbb Q(\beta):\mathbb Q(\beta^2)]$ the first $e$ layers of $G$ also contain that mark. Use $\beta^2$ and halve $v,S,f,W$. Divide $n,Y,g$ by $e$. Choose the new $F$ minimizing the new $\Psi$ over both layers and the new $G$ minimizing the new $\Phi$ over its first $e$ layers. Both costs are nonincreasing by averaging, since $u,w$ are both replaced by their floored halves. The new $U$ is $U\sqrt{e/2}$. Both $b,\Delta$ are multiplied by $e/2$. This is neutral if $e=2$ and strict otherwise.

**Two preimages.** Otherwise $F_1(\sigma\beta)=0$ for some sign $\sigma$. If $F_2(\sigma\beta)=0$, take $\sigma\beta$ for the mark and $G^\sigma$ for the long polynomial. Halve $v,S,f$ and choose the better short layer as before. The long width and budgets are unchanged. Both costs are nonincreasing and $b,\Delta$ are divided by four.

**One preimage.** In the remaining case a unique root $\gamma$ of $F$ satisfies $\gamma^2=\sigma\beta$. Its degree is $n$ by conjugacy over $\mathbb Q(\beta)$. Use it as the mark and keep the short side unchanged. Set

~~~math
  J_1=F/D,\qquad R=G^\sigma(T^2),\qquad K=\gcd(J_1,R).
~~~

Take $K$ as the new long polynomial. It contains $\gamma$ since the opposite root is absent. We have $d_K\le d_G$, $2H_K\le H_G$, as $J_1$ occupies at most one position above each square. Double $W$ and multiply $Y,g$ by $6/5$. At $V=2\lceil w/2\rceil$ the lcm of $J_1,R$ has second layer $G^\sigma$. The gcd and lcm inequality, interleaving, and $t_V(R)=2t_{V/2}(G)$ give

~~~math
    t_w(K)\le t_V(J_1)+t_{V/2}(G)
               \le O(e^{l/2}S)+t_w(G).
~~~

Here $V/2>d_{J_1}+d_R$ by (7). This is the [one-preimage calculation (7)](forcing-nontorsion-roots-in-every-short-multiple-by-squaring.md#the-three-moves) at the intermediate width. It does not require $G$ to have only nontorsion roots. Hence $\Phi$ becomes at most $(5/6)(\Phi+o(1))$ by (7). The new $U$ is $`5\sqrt2\,U/6`$, and $b,\Delta$ are multiplied by $18/25$.

These formulas also verify the asserted monotonicity of $S/(nUl)$. The bounds on costs hold inductively, first fixing an upper bound for $\Psi$ and then one for $\Phi$ above its starting value and one. Each neutral move halves the positive degree $n$. We can therefore reach $k$ strict moves. Then $b\le(18/25)^k o(l)=o(1)$ since initially $S=o(dZl)$. This contradicts (8) and proves (4).

## A prefix in terms of measure and discriminant

Let $P$ be the minimal polynomial of the unit $\alpha$. Suppose $H=\ln M(P)>0$ is sufficiently small and put

~~~math
   h=\ln(1/H),\qquad
   D_*=h+\max\{0,\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|\}.
~~~

For all positive integers $v$ we have

~~~math
       S_v(\alpha)\gg\min\left\{v,\frac{d h}{\sqrt{H D_*}}\right\}.    \tag{9}
~~~

In particular if $H\le1/\ln d$, there is a uniform exponential rate through length $d\ln(1/H)$, since $`HD_*\le Hh+1`$. At $H\asymp1/\ln d$ and $`D_*\asymp\ln d`$ the parameter $Z$ below grows only as the square root of $l$.

Take $`N=\lceil dD_*/H\rceil`$. Form the $d$ by $N$ matrix of evaluations of the powers $1,T,\ldots,T^{N-1}$ at the roots of $P$. Its row volume is at most $N^{d/2}e^{NH}$ by Hadamard. It is the product of the square Vandermonde matrix and the integer matrix of remainders in the power basis. Hence the row volume of the latter is at most $`N^{d/2}e^{NH}/\sqrt{|\mathop{\mathrm{disc}}P|}`$. By the [unit cube and zonotope bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width), the count is at most $2^d$ times the sum of the absolute maximal minors of the remainder matrix. Cauchy–Schwarz and Cauchy–Binet give

~~~math
 S_N(\alpha)\le d\ln2+\tfrac12\ln\binom Nd
        +\tfrac d2\ln N+NH-\tfrac12\ln|\mathop{\mathrm{disc}}P|\ll dD_* .
~~~

Indeed $`\ln(N/d)\le h+\ln D_*+O(1)`$. Use $`Y=C dD_*`$ for a sufficiently large absolute constant. Then $l=h+O(1)$ and $`Z\asymp\sqrt{h/(H D_*)}`$. For $v\le N$ at a small rate, (4) gives $`S_v(\alpha)\gg X/\sqrt l\asymp d h/\sqrt{H D_*}`$. At larger rates the first entry of (9) suffices. Since $`d h/\sqrt{H D_*}\le N`$, monotonicity completes the proof.

## Returning to ordinary binary sums

For (2), use the [common lift at the two lengths, equations (5) and (6)](an-unconditional-product-bound-for-two-binary-counts-at-one-prime.md#an-estimate-for-both-losses). Those steps precede any use of the size condition on $Z$. There is one nontorsion algebraic unit $\alpha$ of degree $d\gg m$ for which, at $w=v,N$,

~~~math
    T_w\gg d\,s_w^{-1/3}\ln(1/s_w),\qquad
    S_{b_w}(\alpha)\ll T_w,\qquad
    b_w=\lfloor T_w/s_w\rfloor\asymp T_w/s_w .
~~~

In particular $Z_0=\sqrt{m\ell/(s_N T_N)}\ll s_N^{-1/3}$ and $T_N\gg m Z_0\ell$. If $b_v\ge b_N$, then $T_v\gg T_N$ since $s_v\ge s_N/2$ by covering the long word with short blocks, so (2) follows. Otherwise apply (4) at $b_N,b_v$ with $Y$ a sufficiently large constant times $T_N$. The logarithm at the long width is $\ell+O(1)$ and the parameter $Z$ is comparable to $Z_0\sqrt{d/m}$. The short rate is $O(s_v)$. Thus

~~~math
          T_v\gg mZ_0\ell\min\{1,\sqrt{\lambda/(\ell s_v^{1/3})}\}.
~~~

Squaring and multiplying by $T_N$ proves (2).

For (1) we have $S_v\ge\min(v,m)\ln2$ and $0\le T_w\le S_w$. Bounded $t$ is immediate. For large $t$ if $S_N\ge m t^{3/4}$ then $J\sqrt L\le m L^{3/2}/t^{1/4}\le m$, again sufficient. Otherwise $\ell\asymp L$ since $m\ln2\le S_N<m t^{3/4}$. For $s_v$ bounded below use the first term of (1). In the remaining range (2) and $T_w\le S_w$ give

~~~math
             S_v\gg J\min\{\sqrt L,\sqrt{\lambda/s_v^{1/3}}\}.
~~~

The second entry yields $S_v\gg J(v/J)^{1/7}\lambda^{3/7}$. If $v\le2J$ this suffices. If $v>2J$ and $S_v\le\sqrt{vJ}$, use $\lambda\ge\tfrac12\ln(v/J)$. Otherwise $\sqrt{vJ}\gg J(v/J)^{1/7}\ln^{3/7}(2+v/J)$. This completes (1).

## How far the prefix reaches

For $N=\lceil\log_2 p\rceil$, even the largest admissible $m$ satisfies $(1+m^4)^m\le p\le2^N$. Hence $t\to\infty$ uniformly as $N\to\infty$. Since $S_N\ge m\ln2$, the cutoff in (1) satisfies

~~~math
               \frac JN\le\frac{\ln(2t)}{\sqrt t\ln2}=o(1).
~~~

Thus the guaranteed prefix always occupies a vanishing fraction of the word in this application. The uniform exponential rate for the entire word remains open.
