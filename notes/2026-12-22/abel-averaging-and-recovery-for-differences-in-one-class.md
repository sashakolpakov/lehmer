# Abel averaging and recovery for differences in one class

## A finite inequality

For an $n$-bit prime $p$ and an element $x$ of order at least $n$ write $`[A]=\sum_{i\in A}x^i\bmod p`$. All sets are subsets of $[0,n)$. For a set $V$ use

~~~math
 \begin{aligned}
 F_y(V)&=\{A\subseteq V:[A]=y\},\qquad N(V)=\max_y|F_y(V)|,
 \\ \mathcal D_y(V)&=\{A\mathbin{\triangle}A': A,A'\in F_y(V)\},
 \\ B_*(V)&=\max_y\sum_{W\in\mathcal D_y(V)}
                        \frac1{N(W)N(V\setminus W)} .
 \end{aligned}
~~~

A difference set counts once. Its weight discounts multiple representations on either side. The maximum is over all common values, even ones with few representations. Put

~~~math
 f_k=\binom nk^{-1}\sum_{|V|=k}\ln B_*(V),\qquad
 A(z)=(1-z)^2\sum_{k=0}^n f_k z^k.
~~~

Uniform exponential growth of the ordinary subset sums is equivalent to the following inequality.

There exist absolute $c,\epsilon>0$ such that, for every sufficiently large $n$, every eligible $p,x$ and every integer $1\le h\le cn$,

~~~math
A(e^{-1/h})\le \tfrac12\ln2-\epsilon .
~~~

The trivial bound is $\ln2$. The factor $1/2$ comes from maximizing a quadratic polynomial. We show that under failure a sequence actually approaches this value, with an explicit polynomial profile for the other averages. We also give a Tauberian converse for the individual coefficients.

## The Abelian direction

Write $`Y_m`$ for the ordinary binary sums on $[0,m)$, $`S=\ln|Y_n|`$, $J=\lfloor(\ln p)/S\rfloor$ and $L=S/\ln2$. Consider any sequence on which

~~~math
          (\ln|Y_{Jn}|-S)/\ln p\longrightarrow1 .
~~~

The [last whole block test](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average) gives such inputs under failure of uniform growth. Here $L\to\infty$ and $L/n\to0$. The [weighted disagreement formula (5)–(6)](counting-distinct-disagreement-sets-inside-one-random-sample.md#a-test-that-keeps-only-small-multiplicities) gives, whenever $k/L\to u\ge0$,

~~~math
 \frac{f_k}L\longrightarrow g(u)
        =2\ln2\big((u-1)_+-(u-2)_+\big).                            \tag{1}
~~~

Indeed that formula uses any largest class for its lower bound. Its upper bound $`\min\{N(V)^2,e^{2S},2^k\}`$ works separately at every value $y$, hence also at the maximum. A largest class gives $`B_*\ge1`$. The case $u=0$ follows from $`f_k\le k\ln2`$.

For every $t>0$ the Abel limit is therefore

~~~math
 \boxed{\displaystyle
 A(e^{-t/L})\longrightarrow t^2\int_0^\infty e^{-tu}g(u)\,du
                   =2\ln2\,(e^{-t}-e^{-2t}).}                       \tag{2}
~~~

On each bounded interval (1) is uniform on the grid by subsequences and continuity. The bound $`f_k\le k\ln2`$ handles the tail uniformly for $t$ in compact subsets of $(0,\infty)$. For $t\to\infty$, use $`f_k/k\to0`$ whenever $1\le k=o(L)$, by (5) and the small-sample estimate following (6) of the same note. For precision, along such a sequence $`t=t_n`$ take $K=\lfloor L/\sqrt t\rfloor$. The maximum of $`f_k/k`$ through $K$ tends to zero, using zero for an empty maximum. The remaining geometric sum is bounded by

~~~math
 \ln2\ z^{K+1}(1+K(1-z)),\qquad z=e^{-t/L},
~~~

which tends to zero since $(K+1)t/L\ge\sqrt t$. For $t\downarrow0$, $A(e^{-t/L})\le2S(1-e^{-t/L})\to0$. Thus (2) holds uniformly on the entire positive axis.

Putting $a=e^{-t}$, the polynomial $`2\ln2\,a(1-a)`$ has unique maximum $(\ln2)/2$ at $a=1/2$. In particular the maximum over $`0<z<1`$ tends to $(\ln2)/2$. Taking $h$ nearest to $L/\ln2$ attains this limit. These integers are $o(n)$, so the proposed inequality excludes failure.

Conversely under uniform growth the [estimate using translates of a dissociated set](counting-distinct-disagreement-sets-inside-one-random-sample.md#from-a-sparse-sample-to-a-fixed-fraction) and Jensen give $`f_k\ll k^2/n`$ for $k/n$ sufficiently small. The implied constant may depend on the growth constant. Increasing it covers all $k$ by $`f_k\le k\ln2`$. Hence

~~~math
     A(z)\ll \frac{z(1+z)}{n(1-z)},\qquad A(e^{-1/h})\ll h/n
                    \quad(h\ge1).
~~~

Choosing $c$ small proves the other direction.

## The Tauberian direction

On **arbitrary** eligible inputs, let $L\to\infty$ with $L=o(n)$. It need not come from any count. Suppose (2) holds just at positive **integer** values of $t$. Then (1) follows for every $k/L\to u\ge0$, uniformly on bounded intervals of $u$.

The elementary regularity estimate is

~~~math
                      f_{k+1}\ge f_k-\ln2.                           \tag{3}
~~~

Indeed adjoin any site to $V$. At the old maximizing value all previous pairs remain by extending both words with zero. Each old denominator grows by at most two since only the complementary set changes, and one new bit at most doubles its largest multiplicity. Average over a uniform ordering. This is why the definition permits all common values.

To recover interval sums define measures on $[0,1]$ by

~~~math
         \mu_L=\frac1{L^2}\sum_{k=0}^n
                        f_k e^{-k/L}\,\delta_{\exp(-k/L)} .
~~~

The moment of degree $j\ge0$ is $A(e^{-(j+1)/L})/(L^2(1-e^{-(j+1)/L})^2)$. Thus all moments converge to those of the image of $`g(u)e^{-u}\,du`$ by $u\mapsto e^{-u}$. The masses are bounded by the zeroth moment and polynomial approximation gives weak convergence. The limit has no atoms. Integrating $1/x$ over each fixed interval $[e^{-b},e^{-a}]$, $`0\le a<b<\infty`$, now yields

~~~math
        L^{-2}\sum_{aL\le k\le bL} f_k
                         \longrightarrow \int_a^b g(u)\,du .
~~~

The same holds when the endpoints tend to $a,b$ by nonnegativity and continuity of the limiting interval masses.

For $k/L\to u>0$ take $`0<d<u`$. By (3) the mean on the next $\lfloor dL\rfloor$ indices bounds $`f_k`$ from above up to $dL\ln2$ in error. The preceding mean bounds it from below with the same error. Divide by $L$, use the interval limits, then send $d$ to zero. Continuity gives (1) and the elementary bound covers zero. The argument applies to every convergent sequence of scaled indices, giving the stated uniformity.

This converse recovers individual counts from the full list of integer-parameter limits. A single value gives the sufficient strict inequality above. Establishing that strict inequality uniformly remains open.
