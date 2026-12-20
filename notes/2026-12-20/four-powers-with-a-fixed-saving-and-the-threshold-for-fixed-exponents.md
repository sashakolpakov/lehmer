# Four powers with a fixed saving and the threshold for fixed exponents

Let $p$ be an $n$-bit prime. Write $L=\ln n$, $\rho=(\ln L)/L$ and $D=n\ln2/L$. At a multiplier $y$ of order at least $n$ take the ordinary subset sums $A_y$ of $1,y,\ldots,y^{n-1}$. Set

~~~math
    g_j(y)=\ln\frac{|(j+1)A_y|}{|jA_y|},\qquad
    S(y)=\max_{n/(2L)\le b\le n}\frac{\ln b}{n\ln2}
      \max\left\{\sum_{j\ge1}\frac jb e^{-j/b}g_j(y),
             \ \log_2\frac{|2bA_y|}{|bA_y|},
             \ b\min_{b-\lceil b/\ln b\rceil\le j\lt b}g_j(y)\right\}.
~~~

Both indices are integral. Use $S(y)=0$ at smaller orders. Thus $S=1-u$ for the [weighted estimate at prime powers](a-weighted-bound-for-the-abel-averages-at-prime-powers.md). Let $S_A(y)$ use only the Abel sum at $b=n$, with the same normalization and the same zero convention at smaller orders.

## Four evaluations at one prime

Take $a=\lfloor L/4\rfloor$. At every sufficiently large bit length,

~~~math
       \boxed{\displaystyle
        \max_{p,x}\min\{S(x),S(x^a),S(x^{a^2}),S(x^{a^3})\}
                    \le \frac34+o(1).}                                \tag{1}
~~~

Here and below the maximum uses $n$-bit primes and nonzero $x$ modulo $p$. Thus at least one of four multipliers has a fixed saving, simultaneously for every scale and every count displayed above. For instance, at $m=\lfloor 4n/(5L)\rfloor$ at least one of them has order below $n$ or satisfies

~~~math
          |(j+1)A_y|<2|jA_y|
         \quad\text{for some }\ m-\lceil m/\ln m\rceil\le j\lt m.
~~~

Indeed otherwise each score is at least $m\ln m/n=4/5+o(1)$. In particular four eligible multipliers cannot all admit a [matching at this level](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question).

## The exact threshold with fixed exponents

Let $\mathcal I$ be **any fixed finite set** of positive integers containing $1$, with maximum $k$. Let $h$ be the infimum of the log Mahler measures of nontorsion algebraic units. For $V=S$ or $S_A$,

~~~math
     \boxed{\displaystyle
       \lim_{n\to\infty}
         \max\left\{\frac34,\ \max_{p,x}\min_{j\in\mathcal I}V(x^j)\right\}
               =\max\left\{\frac34,\ 1-\frac{kh}{\ln2}\right\}.}       \tag{2}
~~~

The truncation states precisely which part of the range is determined. Even just the two exponents $1,k$ give this value. In particular (1) with **any fixed** $a\ge2$ and **any fixed** upper bound below one would imply $h>0$. The exponents in (1) grow.

## Passing from one large value to the next

Fix $3/4<c<1$. Whenever $S(y)\ge c$, the [dimension argument for the weighted estimate](a-weighted-bound-for-the-abel-averages-at-prime-powers.md#one-polynomial-for-each-large-value) gives a monic irreducible relation $P_y$ vanishing at $y$ modulo $p$, of a nontorsion unit. With $H_y=\ln M(P_y)$ it satisfies

~~~math
    (2c/3-o(1))D\le\deg P_y\le(1+o(1))D,\qquad
                   H_y\le (1-S(y))\ln2+O(\rho).                       \tag{3}
~~~

Here are details for the larger range of deficits. Take a maximizing $b$ and $t=\ln b-10\ln\ln b=L-O(\ln L)$. The [interval bounds (6)–(7)](a-strict-saving-before-the-matching-threshold.md#recovering-the-saving-in-actual-counts) give codimension at least $(S(y)-O(\rho))D$ for the greatest-rank optimizer at width $n$. The [last equal widths argument](the-polynomial-for-a-matching-and-its-powers.md#the-degree-and-uniqueness-at-every-prime) uses just this bound on codimension. Its polynomial $F$ of degree $J$ at width $w$ satisfies

~~~math
       (S(y)-O(\rho))D\le J\le\ln p/t,\qquad
       w\ge n-J,\qquad (w-J)H_y+Jt<\ln p .
~~~

The cyclotomic alternative would pay $(\ln2)/3$ in place of $H_y$, impossible for $c>3/4$. Testing the shifts of $P_y$ gives $\deg P_y\ge J(t-H_y)/(t+\tfrac12\ln w)$. This proves (3). As in that argument, a different monic irreducible relation of degree $e\le1.1D$ and log measure at most $L/16$ would either divide $F$ with degree greater than $J/2$ or force $Jt\le (J+e)L/16+(e/2)\ln w$. The former cannot fit together with $P_y$, and the latter contradicts $c>3/4>2.1/16+0.55$.

If $S(y^j)\ge c$ too and $jH_y\le L/16$, the minimal polynomial on the $`j`$th powers of the roots, taking distinct images, must therefore equal $P_{y^j}$. A degree drop by a factor of at least two contradicts $2c/3>1/2$. We obtain

~~~math
                H_{y^j}=j H_y .                                       \tag{4}
~~~

By (3), $j\le L/4$ always suffices for the height hypothesis once $n$ is large, since $(\ln2)/16<1/16$.

For these irreducibles we have $H_y\gg\rho^3$. This follows directly from the [angular determinant bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md). For $H_y\le L^{-1/2}$ it gives $H_y^{-1/3}\ln(1/H_y)\ll \ln(\deg P_y)\le L$, and otherwise the claim is immediate. If all four scores in (1) were at least $c$, then (4) applied three times would give

~~~math
                1\gg H_{x^{a^3}}=a^3 H_x
                            \gg(\ln L)^3 ,
~~~

an impossibility. This proves (1). For a fixed $k$ we can pass directly from $x$ to $x^k$. If the minimum in (2) is at least $c$, then (3) and (4) imply $kh\le kH_x\le(1-c)\ln2+O(\rho)$. This proves the upper limit in (2).

## Attainment for fixed exponents

Suppose $3/4<c<1-kh/\ln2$. Choose a nontorsion unit $\beta$ of least degree among those minimizing the log measure up to a sufficiently large fixed degree bound, with $H=\ln M(\beta)<(1-c)\ln2/k$. Write $d=\deg\beta$ and $R$ for its minimal polynomial. By the [fixed unit construction](the-matching-transition-for-roots-of-a-fixed-unit.md#prescribing-the-matched-powers), every power of $\beta$ has degree $d$ and $R(T^q)$ is irreducible for every positive $q$. These properties use only the choice of minimizer.

Fix $c<\theta<1-kH/\ln2$. Choose primes $q$ with $dq/D\to\theta$. At a positive proportion of primes $p$ in each sufficiently large bit interval there is a reduction $x$ with $R(x^q)=0$. Indeed take splitting primes for the fixed normal closure of $\mathbb Q(\beta)$ and omit $p\equiv1\bmod q$, as in [the prime selection argument](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree). For $1\le j\le k$ the powered polynomial is $R_j(T^q)$ where $R_j$ is the minimal polynomial of $\beta^j$. It is irreducible by the degree calculation in the [proof of the transition](the-matching-transition-for-roots-of-a-fixed-unit.md#proof-of-the-transition), since $\gcd(q,j)=1$. Its degree is $dq$ and log measure $jH$.

Take $t=L+4\ln L$ and $W=n+\lceil2D\rceil$. By [splitting the shifts into residue classes (7)](the-matching-transition-for-roots-of-a-fixed-unit.md#proof-of-the-transition), the cost of $R_j(T^q)$ is bounded above by

~~~math
        dq\,t+\ln T_{R_j(T^q)}(W-dq)
              \le n(jH+\theta\ln2+o(1))<\ln p ,
~~~

where $T$ denotes the Euclidean volume of the indicated number of consecutive coefficient shifts. The [transfer lemma (3)](the-matching-transition-for-roots-of-a-fixed-unit.md#a-transfer-lemma-using-one-extra-interval-of-positions) gives order at least $n$ and codimension at least $dq$ at width $n$ for each $x^j$. The [lower Abel bound after (6)](a-sharp-abel-average-for-repeated-ordinary-sums.md#an-interval-estimate-and-the-abel-average) yields $S_A(x^j)\ge dq/D-o(1)>c$ simultaneously. This proves the lower limit in (2).

## Two or three evaluations with growing exponents

The [small height estimate (1)](the-cost-of-a-matching-when-the-marked-height-is-small.md) improves the conclusion from a short list. For $r=1,2$ set

~~~math
        b_r=\left\lfloor(L/\rho)^{3/(3+r)}\right\rfloor,\qquad
        \omega_r=L^{(r-3)/(r+3)}(\ln L)^{3/(r+3)} .
~~~

For every sufficiently large $n$,

~~~math
       \max_{p,x}\min_{0\le i\le r}S(x^{b_r^i})
                          \le1-c_1\omega_r                             \tag{5}
~~~

for an absolute $c_1>0$. This gives savings of orders $(\ln L)^{3/4}/\sqrt L$ with two evaluations and $(\ln L)^{3/5}/L^{1/5}$ with three.

Indeed suppose the minimum is at least $1-v$ with $v=c_1\omega_r$. By the individual saving $v\gg\rho^{3/4}$. Applying the small height estimate at $x$ gives $H_x v^2\gg\rho^3$. To see why it applies to the score, its proof uses the matching hypothesis only to provide the estimates (2) there. Here at the maximizing scale the equal widths argument above gives $D_F\asymp n/L$, $w=n-O(D_F)$ and

~~~math
       \ln T_F(w-D_F)\le \ln p-D_F t\ll nv .
~~~

The marked degree exceeds $D_F/2$ by the trial bound. The estimate for distinct extra factors follows from the [divisor comparison](randomly-removing-factors-from-an-optimal-relation.md#returning-to-the-prime-graph) at the same $t=L-O(\ln L)$, since every divisor retaining the marked factor is a trial relation. These are exactly the required inputs with $\xi=O(v)$.

By (3), all the heights are $O(v)$. Since $b_r v\sim c_1 L$, a sufficiently small $c_1$ allows (4) at each step. It follows that

~~~math
             v\gg b_r^r H_x\gg b_r^r\rho^3/v^2 ,
            \qquad v\gg \rho b_r^{r/3}\sim\omega_r .
~~~

This contradicts sufficiently small $c_1$ and proves (5). Neither (5) nor (1) bounds the original multiplier alone by a fixed constant below one.
