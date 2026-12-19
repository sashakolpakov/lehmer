# Ordinary sums and the large record losses

The [record test](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-single-test-on-geometric-records) lets large individual losses through without testing the joint counts. Here we give a test that applies also to those losses. The comparison uses whole lists of earlier multipliers on the **same** bits as the current multiplier. At a large loss it covers every arithmetic progression of positions in the current word. An index failing even one comparison has loss $O_\epsilon(j^{-3})$.

## The finite test

For any nonzero residue $y$ at a prime write $Y_m(y)$ for the number of sums of subsets of $1,y,\ldots,y^{m-1}$. Use the [ordinary minimum](the-joint-count-at-two-consecutive-minima.md#a-test-using-only-finite-counts). At index $j$ and $n=2^j$ let $x_j$ minimize $Y_n$ over primes of bit length $n^2$ and multipliers of order at least $n^2$. Put

~~~math
          S_j=\ln Y_n(x_j),\qquad s_j=S_j/n,\qquad
               b_j=1-\frac{\ln Y_{2n}(x_j)}{2S_j},\qquad
               \tau_j=\sqrt{s_{\lceil j/2\rceil}} .
~~~

The list $\mathcal A$ may be any nonempty finite collection of entries $(i,p,y,v)$ satisfying

~~~math
 \begin{gathered}
     \lceil j/2\rceil\le i\le j-10\lceil\log_2 j\rceil,\qquad
     p\text{ prime of bit length } 2^{2i},\qquad
     \mathop{\mathrm{ord}}_p(y)\ge 2^{2i},\qquad v\in\mathbb Z\setminus\{0\},

     \\ u_i(y)=2^{-i}\ln Y_{2^i}(y),\qquad
                     \sum_{\mathcal A}|v|u_i(y)\le\tau_j .            \tag{1}
 \end{gathered}
~~~

Thus we can use ties and also nonminimizing multipliers. For minimizing entries all choices with $\sum_{\mathcal A}|v|\le1/\tau_j$ qualify eventually by monotonicity of the rates.

Choose positive integers $q,m$ with

~~~math
       qm\le n,\qquad
              q s_j\le\sqrt{\tau_j}\quad\text{or}\quad
              b_j\ge\tau_j^{1/4},                                    \tag{2}
~~~

where $qm\le n$ is required in both cases. For every binary word $W$ of length $m$, regarded as a polynomial in increasing order of degree, take

~~~math
         U(W)=(W(y^v))_{\mathcal A},\qquad V(W)=W(x_j^q).
~~~

Each component is read in its own prime cycle. With cardinalities of the ranges, put

~~~math
             I=\ln|\mathop{\mathrm{im}}U|+\ln|\mathop{\mathrm{im}}V|
                          -\ln|\mathop{\mathrm{im}}(U,V)|\ge0 .
~~~

An arbitrary starting position can be used in each component since the resulting nonzero scalar preserves the partition. A progression in the current word with $(m-1)q\lt n$ but $mq>n$ can also be used, as explained below. For $m=1$ it suffices to take $q=1$.

**Theorem.** Suppose $s_j\to0$. For each fixed $\epsilon>0$ and every sufficiently large $j$, uniformly in the minimizing choices, we have

~~~math
      \boxed{\displaystyle
        I>\epsilon b_j S_j\ \text{ for some allowed comparison}
                  \quad\Longrightarrow\quad b_j\ll_\epsilon j^{-3}.}   \tag{3}
~~~

The sum of $b_j$ over all failing indices $j\ge J$ is $O_\epsilon(J^{-2})$. This includes a maximum over all lists, all lengths and all strides. In particular at any loss bounded away from zero the deficit is uniformly $o(b_j S_j)$ for every stride. The same holds if $b_j\ge\tau_j^{1/4}$ since $s_k\gg k^{-3}$ eventually.

One can therefore impose **all** these comparisons $I\le\epsilon b_j S_j$ also on the large-loss records in the record test. Its equivalence (9) and both fractions in (10) hold unchanged. Indeed in the vanishing-rate case the total weight removed is bounded, including for every Abel sum. In the positive-limit case even the unrestricted losses are summable.

## Lifting all the readings

We use the [minimum comparison and degree bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). At sufficiently large indices the minimum equals the minimum over nontorsion algebraic units, the sequence $s_j$ is nonincreasing, and $s_j\gg j^{-3}$. Write $\beta$ for a minimizing unit preserving the labeled partition through width $2n$ at $x_j$.

For an entry in (1) put $l=2^i$. Its rate is small, so there is a nonzero binary difference at width $l$ vanishing at $y$. Trim its zero endpoints and take a monic irreducible factor vanishing at $y$ modulo $p$, with a root $\gamma$. This is a nontorsion unit of degree below $l$ by the same lifting argument, using $`\mathop{\mathrm{ord}}_p(y)\ge l^2`$. The norm comparison gives the identical binary partition through width $l$ since the measure is at most $\sqrt l$. Therefore

~~~math
                     \ln M(\gamma)\le u_i(y)
~~~

by the [full gcd bound (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Here and below $M$ uses the minimal polynomial for a unit.

In fact every nonvanishing binary difference at $\gamma$ through width $|v|n$ has log absolute norm at most

~~~math
              l\ln(|v|n)+|v|n u_i(y)=o(l^2)<\ln p .
~~~

Indeed $n\le l^2$, $|v|u_i(y)\le\tau_j\to0$ and $|v|\le l/\ln2$ eventually by $Y_l(y)\ge2$. Thus every equality also lifts at the powered multiplier, using reversal for negative exponents. All joint counts are preserved by intersecting the individual partitions on the labeled words.

Let $A$ be the product of the distinct minimal polynomials of the $\gamma^v$ in the list, with degree $D$. For any polynomial $R$ put $h_R=\ln M(R)$ and $d_R=\deg R$. By the height formula and the degree bound on powers,

~~~math
     h_A\le\tau_j,\qquad K=D\ln(3n),\qquad
        \frac K{S_j}\ll j^{-3},\qquad
        \frac {qK}{S_j}=o(1)\quad (q s_j\le\sqrt{\tau_j}).             \tag{4}
~~~

Indeed each $u_i(y)\ge s_i\ge s_j$, so the list has $O(j^3)$ entries, each of degree at most $n/j^{10}$. For the last assertion $q\ll j^3\sqrt{\tau_j}=o(j^3)$.

For every $m\le n$ the list alone satisfies

~~~math
                   S_A(m):=\ln|\mathop{\mathrm{im}} U|
                                    \le m h_A+O(K).                    \tag{5}
~~~

Use the [embedding count](../2026-12-18/the-generating-function-of-extra-ordinary-words-at-one-multiplier.md#identifying-the-coefficients) for each distinct factor. Conjugate roots have identical partitions, so each factor need be counted only once.

Write $E_R(t)$ for log volume of the first $t$ coefficient shifts of $R$ minus $t h_R$. For any monic squarefree integral unit polynomial $R$ with $d_R\le n$ and $h_R\le1$,

~~~math
                           E_R(n)\ll d_R\ln(3n).                       \tag{6}
~~~

Indeed by the [complementary minors identity](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) the volume is that of the rows of the power-basis remainder matrix on $n+d_R$ positions. Evaluating instead at the roots multiplies the volume by the absolute Vandermonde determinant, at least one by the integral nonzero discriminant. Each evaluation row at $z$ has norm at most $\sqrt{n+d_R}\max(1,|z|)^{n+d_R-1}$. Apply Hadamard and subtract $n h_R$.

## A common root bounds the loss itself

Abbreviate $S=S_j$, $s=s_j$ and $b=b_j$. Let $F$ be the monic gcd of the rows of the greatest-rank minimizing relation lattice at threshold $\ln\sqrt2$ for $\beta$ in width $n$. By [the two-block bounds (3) and (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width),

~~~math
       X=S-nh_F>0,\qquad X\le(2+o(1))b S,\qquad
           d_F+E_F(n)\ll X,\qquad h_F\le s .                          \tag{7}
~~~

First suppose $q s\le\sqrt{\tau_j}$. Let $B$ put at each $q$-th power of a root of $F$ the largest multiplicity in its fiber. It is an integral unit polynomial with $d_B\le d_F$ and $h_B\le q h_F$. We claim

~~~math
                  \gcd(A,B)\ne1\quad\Longrightarrow\quad
                                b S\ll K .                            \tag{8}
~~~

Indeed some nontorsion irreducible factor $R$ of $F$ divides $A(T^q)$, so $d_R\le qD$. Minimality at a root of $R$ and the embedding count give $S\le n h_R+O(qK)$. Consequently

~~~math
                       X+n h_{F/R}= S-n h_R\ll qK.
~~~

If $R(\beta)\ne0$, then $F/R$ still vanishes at $\beta$. By (6), (7) and the [quotient bound (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient), $d_{F/R}+E_{F/R}(n)\ll qK$. The recurrence upper bound (6) in that proof gives $S\le n h_{F/R}+O(qK)\ll qK$, contrary to (4).

Thus $R$ is the actual minimal polynomial of $\beta$. To remove the factor $q$, take the relative norm $w$ of $\beta$ down to $\mathbb Q(\beta^q)$. This field has degree at most $D$ since $A(\beta^q)=0$. If the relative degree is $e$, then $w^q=(\beta^q)^e$, so $w$ is a nontorsion unit. Its absolute logarithmic height is $e$ times that of $\beta$, and its degree is at most $d_R/e$. Hence $\ln M(w)\le h_R$. Minimality at $w$ and the embedding count give $S\le n h_R+O(K)$.

Now $\ln Y_{2n}(\beta)\ge2n h_R$, since $h_R\le s$ is small. Indeed apply the [earlier support bound (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) to arbitrarily large multiples of $2n$ with starting length one and use subadditivity. This gives $b S\le S-nh_R\ll K$ and proves (8). We have used the distinction between $h_F$ and $h_R$ here. The upper bound on $X$ in (7) by itself would give no upper bound on $b$.

## Removing the earlier list from the joint count

Retain $q s\le\sqrt{\tau_j}$, and suppose $\gcd(A,B)=1$. We prove, uniformly for $qm\le n$,

~~~math
                  I\ll K+\sqrt{K X}+o(X).                             \tag{9}
~~~

The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at block width $2n$ gives

~~~math
            E_B(n)\le E_F(2qn)+d_F q h_F\ll X .
~~~

For the last step use the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $q\le1/s$ and $n/d_F\gg1/s$. This works for the full $F$, with no smallness requirement on $X/S$. The [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) and monotonicity of excess therefore give

~~~math
       S_V(m):=\ln|\mathop{\mathrm{im}} V|\le m h_B+O(X)
                                                     \quad(m\le n).   \tag{10}
~~~

Use $S_V(m)\le m\ln2$ if $m\lt d_B$.

For $m\le (K+X)/\sqrt{\tau_j}$, (5) gives (9) immediately since $I\le S_A(m)$. Otherwise (5) and (10) give a joint rate tending uniformly to zero. Write $`S_G=\ln|\mathop{\mathrm{im}}(U,V)|`$, and let $G$ be the gcd at threshold $\ln\sqrt2$ for this joint reading in width $m$.

Every joint row vanishes on all roots of $A$. Also, for each joint minimizing row $W$, the polynomial $W(T^q)$ lies in the minimizing lattice at $\beta$ in width $n$ by isometric insertion of zeros and [variational inclusion](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#divisibility-and-support-at-the-chosen-stride). Thus $F\mid W(T^q)$, giving $B\mid W$ since the roots are nonzero. By coprimality $AB\mid G$, so

~~~math
        0\le X_G:=S_G-mh_G
            \le S_A(m)+S_V(m)-m(h_A+h_B)\ll K+X .                    \tag{11}
~~~

This cancellation of the two linear contributions allows the earlier list to have rate much greater than the current minimum.

We detail the application of the [joint volume comparison (5)–(6)](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#the-projected-volume-for-the-pair). The earlier list has as its kernel exactly the fitting multiples of $A$. The joint kernel is the lattice of fitting multiples of the least common multiple of $A$ and the minimal polynomial of $\beta^q$. The image is torsion-free, and multiplication by the variable acts invertibly by the unit constant terms. Thus the cited projection, entropy, and rounding proof applies with the entire list treated as one reading. Equivalently it is a reading in the additive group of $\mathbb Z[T]/(A)$, with the same binary partition. Its dimension and the number of entries have no effect on the absolute estimates there.

Put $R=G/A$, which vanishes at $\beta^q$. As in that comparison, let $D_T=(m-d_T)h_T+E_T(m-d_T)$ and let $V_T$ be the volume of the unit cube projected off the fitting multiples of $T$ modulo the projected relation lattice. Use the joint lattice for $G$ and the lattice at $\beta^q$ for $R$. The cited estimates give

~~~math
 \begin{aligned}
      S_G&=D_G+\ln V_G+o(X_G),&
       E_G(m)&\ll X_G,\qquad d_G=o(X_G),
      \\ S_V(m)&\le D_R+\ln V_R+d_R\ln2,&
       \ln V_R&\le\ln V_G+o(X_G).
 \end{aligned}
~~~

The [comparison with leading coefficient one](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#a-comparison-with-leading-coefficient-one) requires only $A\mid G$ and an upper bound for $d_A+E_A(m)$ at this step. That bound is $O(K)$ by (6). Explicitly, for the variational costs $\mathcal L_T$ between $E_T(m)$ and $E_T(m)+d_T/2$, it gives

~~~math
       \sqrt{\mathcal L_R}\le\sqrt{\mathcal L_G}
                                              +3\sqrt{\mathcal L_A}.
~~~

Hence $E_R(m)\le E_G(m)+O(K+\sqrt{KX_G})+o(X_G)$. The increase of $E_G$ from $m-d_G$ to $m$ is $o(X_G)$ by decreasing increments and $d_G=o(m)$. It follows that

~~~math
                   D_R-D_G\le-mh_A+O(K+\sqrt{KX_G})+o(X_G).
~~~

Combining with (5) and (11) proves (9).

## Summing the losses

For $qs\le\sqrt{\tau_j}$ and $qm\le n$, (8) handles a common root. In the remaining case (7) and (9) show

~~~math
                     I\ll K+\sqrt{K bS}+o(bS).
~~~

Thus $I>\epsilon bS$ forces $bS\ll_\epsilon K$. In either case (4) proves (3).

For $qs>\sqrt{\tau_j}$, (2) requires $b\ge\tau_j^{1/4}$. Then (5) gives

~~~math
             I\le S_A(m)\le n\tau_j/q+O(K)
                          \le S\sqrt{\tau_j}+O(K)=o(bS)+O(K),
~~~

which gives the same conclusion.

Finally if $(m-1)q\lt n$ but $mq>n$, omit the last site. Each marginal log count changes by at most $\ln2$ and the joint count cannot decrease on adding a site. The additive error $2\ln2$ is absorbed by $O(K)$, including the case $m=1$ with the empty word as prefix. This proves (3) in the stated extension. Sum $\sum_{j\ge J} j^{-3}\ll J^{-2}$ once over the failing indices, choosing any witness to failure at each such index.

The estimate leaves open the total weight of losses for which all these lists give nearly the product of the two counts.
