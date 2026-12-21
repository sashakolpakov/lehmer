# A local Tauberian test at minus one for the doubling slopes

For an $n$-bit prime $p$, consider a set $B\subseteq\mathbb F_p$ of size $\lfloor\sqrt p\rfloor$ with $|B+B|\le 2^k |B|$. Write $c_k$ for the limiting maximum length of a geometric progression of distinct nonzero terms in such a set, divided by $n$, maximizing also over the primes. These are the [slopes in the fixed doubling theorem](the-longest-geometric-progression-in-a-set-of-small-doubling.md#the-formula). We study

~~~math
                    F(z)=\sum_{k\ge1}c_k z^k.
~~~

The usual Abel limit of $(1-r)F(r)$ as $r\uparrow1$ equals $\sup_k c_k$, possibly infinite, by monotonicity. We give a converse test that uses only a neighborhood of **minus one**, however small. There is also a version using a one-sided inequality at even indices.

## The criterion

The following are equivalent.

1. The slopes $c_k$ are bounded, equivalently the positive Mahler measure gap holds.
2. The boundary values of $F$ are continuous on some open arc containing $-1$ and, for some smooth cutoff $\chi$ supported there and equal to one near $-1$,

~~~math
                   \widehat{\chi F}(j)=O\left(\frac1{1+|j|}\right)
                        \qquad (j\in\mathbb Z).                       \tag{1}
~~~

3. We have $\liminf_{r\uparrow1}|F(-r)|<\infty$ and, for some constant $C$, at all sufficiently large **even** indices,

~~~math
                     2k c_k-(k-1)c_{k-1}-(k+1)c_{k+1}\le C.           \tag{2}
~~~

Here the boundary values away from $+1$ exist locally in $L^2$ unconditionally. In condition 2 one may replace continuity by the radial liminf in condition 3. In particular a boundary function of bounded variation on one arc about $-1$ would suffice. Establishing any of these tests for the actual slopes is open.

## Why odd indices are different

Put $c_j=0$ for $j\le0$. Use

~~~math
        f_j=j c_j,\qquad g_j=f_j-f_{j-1}=c_{j-1}+j(c_j-c_{j-1}),
                      \qquad D_j=g_{j+1}-g_j .
~~~

The [slope formula](the-longest-geometric-progression-in-a-set-of-small-doubling.md#the-formula) expresses $f_j$ at positive indices as the maximum of $j/2$ and the functions

~~~math
       A\min(j,2j-d),\qquad A=\frac{\ln2}{2H},
~~~

where $H$ is the positive log measure of a nontorsion unit of degree $d$ with $H<\ln2$. Each maximizing unit has $d<2j$ and $A\le c_{2j}$. Using the maximizing function at $j$ also at $j-1$ gives $g_j\le 2c_{2j}$. Thus by [Dobrowolski's theorem, as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2),

~~~math
                c_{j-1}\le g_j\le 2c_{2j}\ll \log^3(2j),
                \qquad 0\le c_j-c_{j-1}\ll \frac{\log^3(2j)}j.        \tag{3}
~~~

In particular $(1-z)F$ has square summable coefficients. Its boundary values converge in $L^2$ in the radial limit. This gives the asserted local interpretation of $F$. A continuous boundary representative near $-1$ gives convergence of $F(-r)$ by the Poisson formula for $(1-z)F$, and local bounded variation gives bounded radial values and (1) by integration by parts.

If $c_j$ is bounded, then $(1-z)F$ has summable coefficients and they are $O(1/j)$ by (3). Multiplying by the smooth function $\chi(z)/(1-z)$ on the circle gives (1) by convolution with rapidly decreasing Fourier coefficients. Also $D_j$ is bounded. This proves necessity for both tests.

For the converses suppose $c_j\to\infty$. Every sufficiently late maximizing unit must be reciprocal by [Smyth's theorem](https://arxiv.org/pdf/1211.3110#page=2), since $A\ge c_j$. Its degree is even. For all large odd $j$ we obtain

~~~math
       D_j\ge0,\qquad
            c_j>c_{j-1}\ \Longrightarrow\ g_{j+1}\ge 2c_j.           \tag{4}
~~~

Indeed, the function attaining the maximum at $j$ is linear on $[j-1,j+1]$. The endpoints of the maximum dominate its endpoint values. In case of a strict rise we must have $d>j$, since otherwise $d\le j-1$ and $c_{j-1}\ge A$. Thus the slope of the active function is $2A\ge2c_j$.

## The radial limit always exists in the extended sense

In fact $\lim_{r\uparrow1}F(-r)$ exists and is either finite or positive infinity. For $b_j=c_j-c_{j-1}$ the identity $D_j=(j+1)b_{j+1}-(j-1)b_j$ gives

~~~math
 \begin{aligned}
       (1+r)F(-r)
        &=\sum_{j\ {\rm odd}}\frac{D_j}{j+1}r^{j+1}
          -2\sum_{j\ {\rm odd}}\frac{b_j}{j+1}r^{j+1}
        \\ &\hspace{2em}-(1-r)\sum_{j\ {\rm odd}} b_j r^j .
 \end{aligned}
~~~

The middle series is absolutely convergent at one by (3), and the final term tends to zero because $b_j\to0$. When the slopes are unbounded the first series has eventually nonnegative coefficients by (4). When they are bounded, $\sum b_j<\infty$ implies $\sum |D_j|/(j+1)<\infty$. In particular **the radial condition in the criterion is equivalent to**

~~~math
                    \sum_{j\ {\rm odd}}\frac{|D_j|}{j+1}<\infty .
~~~

For the rest of the proof suppose again $c_j\to\infty$. If the radial limit is finite there are infinitely many strict rises at odd indices. Otherwise the series

~~~math
                  (1+r)F(-r)=\sum_{j\ge1}(c_j-c_{j-1})(-r)^j
~~~

has all but finitely many nonzero terms positive and tends to infinity.

## A one-sided bound at even indices

Under (2), at a sufficiently late odd rise $j$ we have $g_{j+2}\ge g_{j+1}-C\ge2c_j-C$. This exceeds $c_{j+1}$ by (3) and divergence of $c_j$, forcing another odd rise at $j+2$. Hence every subsequent odd index is a rise. At each such $j$, (4) gives $c_{j+1}\ge(1+1/(j+1))c_j$. The product over odd indices grows at least as a positive constant times the square root of the final index, contradicting (3). This proves sufficiency of condition 3.

## Localizing at minus one

Assume (1) and the radial liminf. Choose rapidly decreasing weights $w_j>0$ on the integers, of sum one, whose Fourier series $W$ is supported on an arc around $+1$ small enough that $\chi=1$ on a neighborhood of its negative. For example take a smooth bump supported on a smaller arc in angle coordinates with nonzero integral. Dilate by a sufficiently small positive factor avoiding zeros of the Fourier transform at every rescaled integer. This is possible because that transform is entire with discrete zeros. Taking squared absolute Fourier coefficients and normalizing gives the required weights by the support of the autocorrelation.

Set $G_i=\sum_j w_{i-j}g_j$. We claim

~~~math
        G_{i+1}-G_i=2\sum_{j\ {\rm odd}}w_{i-j}D_j+O(1).             \tag{5}
~~~

Indeed the difference between the two sides before the error is the convolution of $w$ with $((-1)^j D_j)_j$. With the convention $z=e^{i\theta}$, the distribution with coefficients $D_j$ equals

~~~math
       (z^{-1}-1)(1-z)\,\frac1i\frac{d}{d\theta} F(e^{i\theta}).
~~~

Here $i$ in the derivative is the imaginary unit. The identity is coefficientwise, with polynomial growth by (3). Modulation by $(-1)^j$ shifts the angle by $\pi$. After multiplication by $W$ the derivative can be taken on $\chi F$ before that shift, since $\chi=1$ on a neighborhood of the relevant support. Its coefficients are bounded by (1), and the remaining smooth factors preserve boundedness. This proves (5).

We also use

~~~math
 \begin{aligned}
       G_i&\ge c_i-o(1),
       \\ G_{j+1}&\ge (1+w_0)c_j-o(1) &&\text{at late odd rises } j,
       \\ \sum_{i=a+1}^b G_i&= b c_b-a c_a+O(\log^3(2b))
                                    &&(1\le a\lt b).
 \end{aligned} \tag{6}
~~~

The first bound follows by averaging $g_j\ge c_{j-1}$, since individual increments tend to zero by (3) and the weights have finite first moment. For the second use the improvement at the central term in (4). For the third, translating the interval by $t$ changes its sum of $g_j$ by $O(|t|\log^3(2b+2|t|))$ by (3). Average this error and telescope the original sum.

### What a downward crossing costs

Fix $0<\eta<\min(w_0/4,1/8)$ and call an index high if $G_i\ge(1+\eta)c_i$. There are arbitrarily late high indices by the odd rises and (6).

We claim that, for large $i$, if $i-1$ is high and $i$ is not, then

~~~math
                              c_{4i}>10 c_i.                           \tag{7}
~~~

Suppose otherwise along a sequence of crossings. We have $G_i-G_{i-1}\le o(1)$ by (3). From (4) and (5) the difference is bounded below by a constant independent of $i$, and the sum of the nonnegative late odd terms in (5) at $i-1$ is bounded above. Since every $w_t$ is strictly positive, for each fixed $t$ we get

~~~math
                D_{i+t}=O_t(1)\qquad\text{whenever }i+t\text{ is odd}.
~~~

Dividing (5) by $c_i$ now gives $(G_{i+t+1}-G_{i+t})/c_i\to0$ for every fixed $t$. To justify the tails, $g_j\le 20c_i$ for $1\le j\le 2i$ by (3) and the assumed failure of (7). Beyond that range the rapid decay of the weights dominates the logarithmic bound in (3). We may therefore truncate to fixed distance and then send that distance to infinity.

The crossing implies $G_{i+t}/c_i\to 1+\eta$ for every fixed $t$. This rules out odd rises at every fixed offset by (6). Thus $g_{i+t}/c_i\to 1$ at the odd sites since there $g_{i+t}=c_{i+t}$ eventually. The neighboring even sites have the same limit by the bound on $D_{i+t}$ at odd sites. Truncating the weighted average as before now gives $G_i/c_i\to 1$, a contradiction. This proves (7).

### Iterating from a high index

Start at any sufficiently late high $m$. If every index through $2m$ is high then (6) gives

~~~math
       2m c_{2m}-m c_m\ge (1+\eta)m c_m-O(\log^3(4m)),
             \qquad c_{2m}\ge (1+\eta/3)c_m.
~~~

Otherwise take the first downward crossing $i\le 2m$. By (7) there is a first $l\in(i,4i]$ with $c_l\ge2c_i$. By (3), $c_l=2c_i+o(1)$. Some index from $l$ through $4i$ must be high. If all were low, (6) would imply

~~~math
              l(c_{4i}-c_l)\le \eta(4i-l)c_{4i}+O(\log^3(8i)).
~~~

This is impossible since $l\ge i$, $c_l/c_{4i}\le1/5+o(1)$ and $\eta<1/8$.

In either case a new high index is at most $8m$ with slope at least $(1+\eta/3)c_m$. Iteration contradicts (3). This proves the local Tauberian converse.

## An angular integral after rounding to whole lengths

There is a second way to eliminate all information near the positive real axis. It uses only the integer part of the number of positions per bit. Let

~~~math
    J(z)=(1-z)\sum_{k\ge1}\lfloor c_k\rfloor z^k
         =\sum_{m\ge1}z^{n_m},\qquad
              n_m=\min\{k:c_k\ge m\},
~~~

omitting empty levels. For every arc $I$ in angle coordinates and every $0<r<1$ we have

~~~math
  \boxed{\displaystyle
        \int_I |J(re^{i\theta})|^2\,d\theta
                    = |I|(1-r^2)F(r^2)+O(1).}                       \tag{8}
~~~

The error is uniform in the arc and radius. Hence a bounded liminf of this integral on **one fixed arc of positive length** is equivalent to the positive gap. In the absence of a gap the energy on every such arc diverges with bounded absolute discrepancy from the stated main term.

To prove (8) we need only (3). For all sufficiently large attained levels $m$ the crossing indices are distinct, $`n_m\ge\exp(c\,m^{1/3})`$ for some $c>0$, and

~~~math
                   n_m-n_{m-1}\gg n_m/\log^3(2n_m).
~~~

Indeed the overshoot at level $m-1$ is $o(1)$, and if $n_{m-1}\ge n_m/2$ we can sum the increment bound in (3) over the intervening indices. The other case is immediate. Thus all the off-diagonal terms with different indices have bounded total contribution in absolute value after integration, since

~~~math
          \sum_{m>l,\ n_m\ne n_l}\frac2{n_m-n_l}<\infty
~~~

by comparison in the tail with $\sum_m 2m/(n_m-n_{m-1})$. The finitely many repeated indices cost $O(1)$. The diagonal is exactly $|I|(1-r^2)\sum_{k\ge1}\lfloor c_k\rfloor r^{2k}$, which differs from the main term by at most $|I|$.
