# The last binary step that can return

Form the directed graph on the distinct ordinary subset sums at one prime. From a vertex $a$ keep whichever of the two steps $a\mapsto xa$ and $a\mapsto xa+1$ stay in the set. The longest and shortest possible survival times give the same limiting generating function at **individual bit lengths**. We first bound the union over all choices of the digits.

## An estimate for all continuations together

For an odd $n$-bit prime $p$ and $x$ of order at least $n$, put

~~~math
       S_j=\left\{\sum_{i=0}^{j-1}e_i x^i:e_i\in\{0,1\}\right\},
       \quad S=S_n,\quad s=|S|,\quad K=|2S|/s,\quad v=(\ln s)/n.
~~~

Here $jS$ denotes the sum of $j$ copies of $S$. Count starting points once, even if many words succeed. Write

~~~math
       R_m=\frac{\#\{a\in S:\ x^m a+w\in S
                                      \text{ for some }w\in S_m\}}s .
~~~

This test allows even paths that have previously left the set. At every prime, if $s^{68}\le2^n$, a nontorsion unit reducing to $x$ exists with degree $d$ and log measure $H$ satisfying simultaneously

~~~math
 \boxed{\begin{aligned}
        nH+0.38d&\le\ln s,\qquad d\le16\ln K,
        \\ K^{-7} R_m&\le e^{-d/21}e^{-mH}
                        \qquad (0\le m\le\lfloor n/4\rfloor).
 \end{aligned}}                                                       \tag{1}
~~~

There is no factor for the number of continuations in (1).

### The covering in the polynomial quotient

Use the [choice of a common length](iteration-of-one-binary-overlap-at-every-prime.md#choosing-a-common-length-for-all-shifts) there, with $u_0=(\ln2)/68$ and $l$ maximal through $\lfloor n/4\rfloor$ such that $|S_{n+l}|\le e^{(n+l)u_0}$. We recall precisely the data used. The ring $R=\mathbb Z[X]/(F)$ has reduction $X\mapsto x$ and evaluation $X\mapsto\beta$ at the chosen unit. Multiplication by $X$ is invertible. With $f=\deg F\ge d$ and a parameter $\Delta\le f/20000$ we have

~~~math
       H\le u_0,\qquad nH+0.38 f\le\ln s,\qquad \ln K\ge f/16 .
~~~

Let $C_j$ be the binary readings of length $j$ in $R$ and $C=C_n$. The fiber bounds there for words of length $n+l$ with digits of span one and two give $|C|\le e^{9\Delta}s$, $|2C|\le e^{35\Delta}Ks$. The number of remainders with one fixed residue from digits in $[-1,1]$ is at most $e^{35\Delta}$.

Suppose $m\le l$ and put $L=X^m$ acting on $R$. Choose a witness $w$ and endpoint for each successful starting sum and lift all three readings to $a,w',b$ in $C,C_m,C$. The differences $La+w'-b$ reduce to zero and have digits in $[-1,1]$, since the positions of $La$ and $w'$ are disjoint. For a given difference $z$, the distinct first coordinates $La$ belong to

~~~math
                    J=LC\cap(z+C-C_m).
~~~

Put $U=3C-2C$. When $J$ is nonempty choose a maximal family of disjoint translates of $J$ by elements of $LU$, with translation set $D$. Then

~~~math
       |D||J|\le |LU+LC|=|6C|,\qquad
       LU\subset D+J-J\subset D+2C-2C .
~~~

Here $-C$ is a translate of $C$ by bit complementation. Hence $C+LU\subset D+U$. Iterate starting with $C\subset U$ to bound $|C+LC+\dots+L^t C|\le |U||D|^t$. The overlapping windows contain all binary readings through width $n+tm$. Their evaluations at $\beta$ number at least $e^{(n+tm)H}$ by the [binary volume bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). Letting $t\to\infty$ gives $|D|\ge e^{mH}$.

By the [iterated sumset bound](iteration-of-one-binary-overlap-at-every-prime.md#transferring-a-translated-overlap), $|6C|\le (|2C|/|C|)^6|C|$. Since $|C|\ge s$, we conclude

~~~math
          R_m\le e^{35\Delta}|6C|e^{-mH}/s
                   \le e^{254\Delta}K^6 e^{-mH}.
~~~

Now $1/16-254/20000>1/21$, proving (1) in this range.

For $l<m\le\lfloor n/4\rfloor$ use $J=x^mS\cap(S-S_m)$ of size $sR_m$ directly at $p$. The same sumset comparison gives

~~~math
     e^{(n+m)u_0}<|S_{n+m}|\le|S+x^mS|
       \le\frac{|S+J|\,|x^mS-J|}{|J|}
       \le K^4s/R_m .
~~~

Indeed the first numerator is at most $|3S|$ and the second at most $|2S|$. This proves (1) since $s\le e^{nu_0}$ and $K^{-3}\le e^{-d/21}$.

## The law of the two lifetimes

Give each starting vertex equal mass. Define $L_+$ as the greatest $m\le n$ for which some path of $m$ steps stays in $S$ throughout. Define $L_-$ the same way requiring that every path stays. For any $m\le n$,

~~~math
    \frac{|S_{n-m}|}s\le \Pr(L_-\ge m)
            \le\Pr(L_+\ge m)\le R_m .                                 \tag{2}
~~~

The first inclusion uses the unused $m$ positions. These lifetimes bound the survival time even for policies using extra randomness or the full graph.

Fix any unit satisfying the [pointwise overlap theorem](pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate) with $2H<\ln2$. At every scalar reduction for large $n$ that theorem and (2) give, with $r=e^{-H}$ and some $\delta>0$,

~~~math
 \begin{aligned}
    \Pr(L_\pm\ge m)&=r^m\left(1+O_\beta(((m+1)/n)^\delta)\right),

    \\ \Pr(L_+\ne L_-)&\le\mathbb E(L_+-L_-)=O_\beta(n^{-\delta}).
 \end{aligned}                                                        \tag{3}
~~~

Indeed sum the differences of the two tails. Thus with probability tending to one, **all digit choices have the same first exit time** up to the cap. The common limiting law of the lifetimes gives mass $(1-r)r^m$ to $m\ge0$. The total variation error is $O_\beta(n^{-\delta})$ by taking consecutive differences and summing, including the geometric tail past $n$.

## A pointwise Abelian limit on the prime graphs

Use a fixed sufficiently small $0<u\le1/400$. Write $\ell=\ln K$ and take the [degree estimate and weight](an-abelian-limit-with-a-smaller-power-of-the-doubling-constant.md) given by

~~~math
 \begin{aligned}
   J&=\min\!\left(16\ell,\max\!\left(\ell,
        \mathop{\rm round}\left(\log_2\frac{|(2n)S|}{|nS|}\right)\right)\right),

   \\ g(t)&=\frac{t\ln\ln(16+t)}{\ln(2+t)},\qquad W=e^{-v g(J)}.
 \end{aligned}
~~~

Take the uniform mean over $n$-bit primes. Sum over all $x$ with order at least $n$ and $v\le u$. For either sign form

~~~math
       F_n^\pm(z)=\sum_{m=0}^n z^m
          \left(e^{-um}+\mathbb E_p\sum_x W\Pr(L_\pm\ge m)\right).
~~~

For every fixed derivative order, including zero, there is convergence uniformly on $|z|\le1$ as $n\to\infty$,

~~~math
 \boxed{\displaystyle
         F_n^\pm(z)\longrightarrow F(z)=
             \frac1{1-e^{-u}z}
             +\sum_{P:H_P\lt u}\frac{e^{-H_Pg(d_P)}}{1-e^{-H_P}z}.}    \tag{4}
~~~

Here $P$ runs through the minimal polynomials of nontorsion units, with log measure $H_P$ and degree $d_P$. No averaging over bit lengths is needed. The limit also holds for an arbitrary policy between the two tests. It holds with $R_m$ or the maximal translated overlap in place of the path probability if the series is truncated at $\lfloor n/4\rfloor$.

To prove (4), for $m>\lfloor n/4\rfloor$ bound survival by survival at $\lfloor n/4\rfloor$. Thus for all large $n$ and $0\le m\le n$, (1) gives

~~~math
            \Pr(L_+\ge m)\le \min(1,\exp(7\ell-mH/5)).
~~~

This is enough for the [uniform tail proof (3)–(6)](an-abelian-limit-with-a-smaller-power-of-the-doubling-constant.md#a-bound-for-all-derivatives-at-every-prime). Indeed splitting the sum over $m$ at $70\ell/H$ still gives
$\sum_m(1+m)^j\Pr(L_+\ge m)\ll_j ((1+\ell)/H)^{j+1}$.
That proof uses only this bound, $H<v$, $d\le16\ell$ and the count of the possible polynomials. For fixed $j$ the contribution after weighting from degrees at least $D$ is $O_j(\exp(-cD/\ln^4(2D)))$ with some absolute $c>0$. The same conclusion holds at the shorter cutoff for $R_m$ by (1) or the maximum by the [translated bound (1)](iteration-of-one-binary-overlap-at-every-prime.md#a-bound-for-the-original-binary-set).

Through every fixed degree the [prime average and weight argument](an-abelian-limit-with-a-smaller-power-of-the-doubling-constant.md#passing-to-the-width-limit) applies at each individual width. The mean number of scalar reductions of each fixed polynomial tends to one, distinct polynomials have disjoint reductions eventually and $W\to e^{-H_Pg(d_P)}$. Their survival probabilities converge pointwise by (3), with a geometric majorant for each fixed polynomial even after summing against any fixed power of $m$. Every remaining multiplier must have a higher-degree witness by (1). Removing the degree cutoff proves (4).

## A criterion using just the vertices of outdegree zero

There is also a test using **no weights, character sums or averages over primes**. Here we can take the explicit cutoff $u_0=(\ln2)/68$ throughout. Put

~~~math
       D_i(p,x)=\frac{\#\{a\in S:
                \#(\{xa,xa+1\}\cap S)=i\}}s\qquad (i=0,1,2).
~~~

For each fixed $B\ge1$, uniformly over $n$-bit primes and multipliers with order at least $n$, $s^{68}\le 2^n$ and $K\le B$, there is a $\gamma_B>0$ with

~~~math
 \boxed{\displaystyle
    D_0=1-s^{-1/n}+O_B(n^{-\gamma_B}),\qquad
    D_1=O_B(n^{-\gamma_B}),\qquad
    D_2=s^{-1/n}+O_B(n^{-\gamma_B}).}                                  \tag{5}
~~~

Indeed (1) gives a unit witness of degree at most $16\ln B$ and log measure $H<u_0$. This leaves a fixed finite list, since bounded degree and measure bound all coefficients. We have $u_0<\tfrac12\ln(49/48)$. In the presence of neutral conjugates use the [enlarged central box range](a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box) and the [pointwise result (1)](pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate). Otherwise use the [hyperbolic estimate (7)](a-larger-determinant-range-for-triangular-rounding.md#hyperbolic-overlaps-without-an-exact-central-box). Equality of the native and reduced counts for this fixed list follows by the norm bound in the [reduction argument](pointwise-binary-overlaps-by-replacing-the-last-block.md#growing-derivatives-and-prime-reductions). Thus

~~~math
       e^{-H}+O_B(n^{-\delta_B})
           =\frac{|S_{n-1}|}{s}\le D_2\le 1-D_0=R_1
           =e^{-H}+O_B(n^{-\delta_B})
~~~

for some $\delta_B>0$. Also $v=H+O_B(\ln n/n)$ from the fixed-unit size bounds. This proves (5), decreasing the exponent if necessary.

For each $n,B$ let $d_{n,B}$ be the minimum of $1-e^{-u_0}$ and all $D_0(p,x)$ under the conditions of (5). Write $h$ for the infimum of positive log Mahler measures of units. Then

~~~math
 \boxed{\displaystyle
   \lim_{B\to\infty}\liminf_{n\to\infty}d_{n,B}
     =\lim_{B\to\infty}\limsup_{n\to\infty}d_{n,B}
     =1-\exp(-\min(h,u_0)).}                                         \tag{6}
~~~

The lower bound follows from (5) since (1) gives $v\ge h$ on the list. For the reverse bound take any fixed unit of log measure $H<u_0$. Its scalar reductions exist at every sufficiently large bit length by the [fixed-field prime ideal argument](the-resolvent-of-two-repeated-subset-sums.md#passing-to-the-prime-average). They have order at least $n$ eventually by the norm bound on $\beta^i-1$, $1\le i<n$. Their rates tend to $H$, and their doubling ratios are bounded by a constant depending only on that unit. Indeed the doubled native set fits in the same embedding box with twice the radii, of lattice count $O_\beta(n^b e^{nH})$, while $s\gg_\beta n^b e^{nH}$. Take $B$ above that constant, apply (5) and then take the infimum over the units. The cap handles an empty list and both outer limits exist by monotonicity.

Thus it suffices to prove that some fixed positive fraction of vertices have neither outgoing step, for each fixed doubling cap on an unbounded sequence of bit lengths. The sequence may depend on the cap. The fraction must be independent of it. The pointwise estimate proves the reduction but leaves this uniform lower bound open.
