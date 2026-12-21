# Discrepancy in the increments of additive dimension

Let $m_y(w)$ be the largest number of positions in $[0,w)$ on which all binary sums of the powers of $y$ are distinct. Call such a set of positions dissociated. Put $m_y(0)=0$. For a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$, write

~~~math
 d=\deg P,\qquad H=\ln M(P),\qquad
 \delta_\alpha=\inf_{w\ge1}\frac{m_\alpha(w)}w,\qquad
 \delta=\inf_\alpha\delta_\alpha .
~~~

By subadditivity $\delta_\alpha$ is also the limit at infinite width. We use the [slope bounds](the-abel-limit-of-additive-dimensions-at-finite-primes.md#the-two-directions-of-averaging)

~~~math
       \min(1,H)\ll\delta_\alpha\le\min(1,H/\ln2).
~~~

We first bound the error in approximating a sum of consecutive increments by its limiting mean, uniformly in the starting position. We then compare the minima at varying degrees, widths and primes, including relative estimates if $\delta=0$.

## A gap for joining any two dissociated sets

Write $b$ for the number of conjugates of modulus one and define

~~~math
 C=\prod_{P(z)=0,\ |z|\ne1}\frac1{\big||z|-1\big|},\qquad
 g(w)=\max\left(0,1+\left\lfloor
             \frac{\ln C+b\ln m_\alpha(w)}{H}\right\rfloor\right)
                  \quad(w\ge1).
~~~

**Theorem.** For all integers $w\ge1$,

~~~math
 \boxed{\displaystyle
 \sup_{k\ge0}
 |m_\alpha(k+w)-m_\alpha(k)-\delta_\alpha w|
 \le\delta_\alpha g(w)\ll d\ln(2d)+b\ln m_\alpha(w).}                  \tag{1}
~~~

For a fixed unit without neutral conjugates the error is bounded at all lengths and offsets.

Abbreviate $m=m_\alpha$. For $k\ge0$, take any dissociated sets in $[0,k)$ and $[0,w)$. Translating the second by $k+g(w)$ makes their union dissociated. Indeed, any nontrivial signed relation would have the form

~~~math
           U(\alpha)+\alpha^{k+g(w)}V(\alpha)=0,\qquad V(\alpha)\ne0,
~~~

with $U,V$ supported on the respective untranslated sets and coefficients in $`\{-1,0,1\}`$. At $|z|>1$ the first term gives $|V(z)|\le |z|^{-g(w)}/(|z|-1)$. At $|z|<1$ use $|V(z)|\le1/(1-|z|)$ directly, and at $|z|=1$ use $|V(z)|\le m(w)$. Thus the nonzero integral norm satisfies

~~~math
               1\le|N_{\mathbb Q(\alpha)/\mathbb Q}V(\alpha)|
                         \le e^{-g(w)H}C m(w)^b<1.
~~~

It follows that $m(k+w+g(w))\ge m(k)+m(w)$. Iteration at fixed $w$ gives $m(w)\le\delta_\alpha(w+g(w))$, which also bounds $m(k+w)-m(k)$ by subadditivity. For the other direction, if $w>g(w)$, take the second width to be $v=w-g(w)$. Then $g(v)\le g(w)$, so the increment is at least $m(v)\ge\delta_\alpha v$. For $w\le g(w)$ use monotonicity.

## Bounding the radial factors

Suppose first that $P$ is reciprocal and put $`D(P)=\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|`$. In the Vandermonde determinant pair each exterior root $z$ with $1/\bar z$ and put $R=|z|$. The exterior row has norm at most $\sqrt d R^{d-1}$. Subtracting the paired row gives the alternative bound $`\sqrt d R^{d-1}\,2d(R-1)`$ by the difference of powers formula. These choices are independent over the exterior rows. Thus

~~~math
 |\mathop{\mathrm{disc}}P|^{1/2}
   \le d^{d/2}e^{(d-1)H}
           \prod_{|z|>1}\min(1,2d(|z|-1)).
~~~

As $C=e^H\prod_{|z|>1}(|z|-1)^{-2}$, we obtain

~~~math
         \ln C\le (d-b)\ln(2d)+dD(P)+(2d-1)H.                          \tag{2}
~~~

Otherwise apply this calculation to the product of $P$ and its monic reciprocal. It is squarefree, has degree $2d$, log measure $2H$ and radial product $C^2$, since $\prod |z|=1$ for $P$. The determinant argument used only squarefreeness and reciprocity. Bounding the absolute discriminant below by one in both cases gives $\max(0,\ln C)\ll d\ln(2d)+dH$. The two upper bounds on $\delta_\alpha$ give (1).

There is a shorter bound for a run containing no increase. Write $R$ for the largest conjugate modulus. If $m(k+w)=m(k)$ with $w\ge1$, a maximum set in $[0,k)$ cannot be extended by the last position. The resulting signed representation of that power gives

~~~math
                R^w\le m(k),\qquad R^{w-1}<1/(R-1).
~~~

In particular $w\ll d\ln(2d)$ by [Dimitrov's house bound](https://arxiv.org/pdf/1912.12545#page=1), applied to the reversed polynomial to give $R\ge2^{1/(4d)}$. This estimate for a single run has no factor $1/H$.

More generally put $q=\lceil\ln2/\ln R\rceil$ and let $l$ be the least nonnegative integer with $R^l\ge1/(R-1)$. Then

~~~math
               m(k+w)-m(k)\ge
                  \max(0,\lceil(w-l)/q\rceil).
~~~

Indeed append all available sites $k+l+iq$ for $i\ge0$. At the chosen conjugate the sum of the moduli on the original set is strictly below $R^{k+l}$. Each added modulus exceeds the sum of all previous ones since successive added moduli grow by a factor at least two. In particular if $H=\ln R\to0$ and $wH/\ln(1/H)\to\infty$, the increment is at least $(1-o(1))wH/\ln2$ uniformly in $k$, and $\delta_\alpha\sim H/\ln2$ by taking infinite width.

For the Abel average with offset $k$, take $0<s<1$ and set

~~~math
 A_{y,k}(s)=s\sum_{w\ge1}(m_y(k+w)-m_y(k+w-1))(1-s)^{w-1},
          \qquad A_y(s)=A_{y,0}(s).
~~~

By summation by parts and (1),

~~~math
      \sup_{k\ge0}|A_{\alpha,k}(s)-\delta_\alpha|
         \ll s(d\ln(2d)+b\ln(1/s)).                                   \tag{3}
~~~

Indeed the discrepancy at width $w$ gets weight $s^2(1-s)^{w-1}$. Under the geometric probability weights $s(1-s)^{w-1}$ the mean of $\ln w$ is at most $\ln(1/s)$ by concavity.

## Minima at a moving degree

For real $t\ge2$ and positive integers $W,n$ define

~~~math
 \begin{aligned}
 D_*(t)&=\min_{\deg\alpha\le t}\delta_\alpha,\qquad
 F(W)=\min_\alpha m_\alpha(W)/W,
 \\ B_n(W)&=\min_{p,x}m_x(W)/W,\qquad
 A_n^*(s)=\min_{p,x} A_x(s).
 \end{aligned}
~~~

The algebraic minima are over nontorsion units. In the finite minima $p$ is prime with $\lceil\log_2 p\rceil=n$ and $x$ has order at least $n$ modulo $p$. We use these minima for sufficiently large $n$. The degree minimum exists since a slope below one forces some nonzero signed polynomial to vanish, bounding every conjugate by two and leaving only finitely many minimal polynomials at bounded degree. The golden ratio gives a slope below one. The [degree bound for log measure](https://arxiv.org/pdf/1211.3110#page=2) and the slope bounds give

~~~math
        D_*(t)\gg (\ln(2t))^{-3},\qquad D_*(t)\downarrow\delta .
~~~

**Theorem.** Fix $a\ge1$. Outside a set of dyadic indices containing $O_a((\ln(2J))^3)$ integers up to $J$, uniformly throughout $2^j\le n<2^{j+1}$ as $j\to\infty$,

~~~math
 \begin{aligned}
        F(n)&=(1+o(1))D_*(n),\qquad B_n(n)\asymp D_*(n),
        \\ A_n^*(s)&\asymp\min(ns,D_*(n))
                       \qquad(0\lt ns\le(\ln n)^a).
 \end{aligned} \tag{4}
~~~

Every algebraic minimizer of $F(n)$ has slope $`(1+o(1))D_*(n)`$. If $\delta=0$, every prime minimizer of $B_n(n)$ has a lift $\alpha$ at that same prime with

~~~math
        m_x(n)\asymp m_\alpha(n)\asymp n\delta_\alpha\asymp nD_*(n).
                                                                         \tag{5}
~~~

Further, if $\delta=0$, a single polynomial for each retained dyadic interval gives the following estimate at many primes of each bit length in it. For any fixed $0<\epsilon<\ln2$,

~~~math
 \boxed{\displaystyle
   m_x(k+w)-m_x(k)=(1+o(1))D_*(n)w
 \quad\left(w\ge\frac n{(\ln n)^a},\quad
       0\le k,\quad k+w\le\frac{(\ln2-\epsilon)n}{H}\right).}          \tag{6}
~~~

Here $`H\asymp D_*(n)`$ is the log measure of the polynomial. There are $2^{n-o(n)}$ distinct primes with such a root of order at least $p^{1/2-o(1)}$. The primes in (6) need not be exact minimizers.

### Lower estimates

At every width $n\ge2$, $`F(n)\ge D_*(n)`$ by the slope bound for degrees at most $n$ and independence of the first $n$ powers for larger degrees. For every eligible pair and every $W\ge1$, the [ordinary window theorem (1)](linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) gives

~~~math
                m_x(W)\gg \min(n,W D_*(n)).                            \tag{7}
~~~

Indeed degrees above $n$ give at least $\min(n,W)$ in characteristic zero. For $s\le1/2$ keep the first $\lceil1/s\rceil$ terms in the definition of $A_x(s)$, giving the lower bound in (4) by (7).

### A single source throughout an interval

Use the [variation argument for ordinary counts](../2026-12-17/the-natural-prime-cycle-minimum-at-almost-every-range-of-ordinary-widths.md#how-one-shorter-winning-width-suffices). Set $K=a+6$, $l_j=\lceil K\log_2(j+2)\rceil$, $L_j=2^{j-l_j}$ and $U_j=2^{j+1+l_j}$. Discard indices with $L_j<2$ or

~~~math
                \ln D_*(L_j)-\ln D_*(U_j)>1/\ln(j+2).
~~~

Each successive drop of $`\ln D_*(2^i)`$ occurs in $O_a(\ln(2J))$ of these intervals up to $J$. Their total variation up through $J+1+l_J$ is $O(\ln(2J))$ by the degree bound. This proves the claimed exceptional count.

Take a unit $\alpha$ attaining $`D_*(L_j)`$. On retained intervals, uniformly for $2^j\le n<2^{j+1}$,

~~~math
   d\le L_j\ll_a n/(\ln n)^K,\qquad
   \delta_\alpha=(1+o(1))D_*(n),\qquad
   d\ln(2n)=o(nD_*(n)/(\ln n)^a).
~~~

Thus (1) gives the upper bound for $F(n)$. Any algebraic minimizer eventually has degree below $n$ since $F(n)$ stays bounded away from one. Its slope is between $`D_*(n)`$ and $F(n)$.

When $\delta>0$, the two finite upper comparisons in (4) follow already by reducing a fixed unit of slope at most $2\delta$ at every sufficiently large bit length, as in the [fixed-unit argument](the-abel-limit-of-additive-dimensions-at-finite-primes.md#upper-bounds-at-every-large-bit-length). Use $A_x(s)\le\min(ns,A_\alpha(s))$ from summation by parts and $m_x(w)\le\min(n,m_\alpha(w))$.

When $\delta=0$, the chosen moving unit satisfies $`H\asymp D_*(n)\to0`$. Since $d\ln(2d)=o(n)$, the [moving-field prime count](../2026-12-17/the-natural-prime-cycle-minimum-at-almost-every-range-of-ordinary-widths.md#an-unconditional-prime-count-for-the-moving-fields) gives the primes and orders in (6). That count uses [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2). Its hypotheses here are $H=O(1)$ and $d\ln(2d)+\ln(2n)=o(n)$.

At each root $x$ of $P$ modulo such a prime, all signed relations coincide with those at $\alpha$ through width $V=\lfloor(\ln2-\epsilon)n/H\rfloor$. Indeed a nonzero algebraic value of a signed polynomial of width $V$ has absolute norm at most $V^d e^{(V-1)H}<p$ since $\ln V=O(\ln n)$ and $d\ln V=o(n)$. A new relation would make this norm divisible by $p$ by the resultant formula. Thus (1) gives (6). In particular $`B_n(n)\le (1+o(1))D_*(n)`$. Also (3) gives $`A_n^*(s)\le\min(ns,(1+o(1))D_*(n))`$ throughout (4) by reduction. These prove (4). For any prime minimizer, $m_x(n)=o(n)$, so the [simultaneous lift](linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) supplies $\alpha$ with $m_\alpha(n)\ll m_x(n)$. This forces $d<n$ and $`\delta_\alpha\ge D_*(n)`$, proving (5).

## Exact comparison when the minimum is small enough

There is a range where the constant loss in (5) disappears, including on exceptional intervals. Suppose along any sequence of bit lengths that either $F(n)$ or $B_n(n)$ is

~~~math
            o\big((\ln n)^{-3/4}(\ln\ln n)^{-1/4}\big).                \tag{8}
~~~

Then eventually $F(n)=B_n(n)$. Every prime minimizer has a lift attaining the algebraic minimum, with exactly the same binary collisions through width $n$. In particular both minima are $`(1+o(1))D_*(n)`$ on retained intervals in this range.

Indeed, a prime input with $\theta=m_x(n)/n\to0$ has a lift with

~~~math
 m_\alpha(n)\ll n\theta,\qquad H\ll\theta,\qquad
 d\ll n\theta^{4/3}(\ln(1/\theta))^{1/3}                               \tag{9}
~~~

by the [degree and measure estimates after (7)](linear-additive-dimension-in-an-ordinary-power-window.md#a-stride-and-its-independent-residue-classes). The last two estimates apply directly to algebraic inputs with $\theta=m_\alpha(n)/n\to0$ by the very same stride, fourth root and Sauer bounds. Under (8), $d\ln n=o(n)$ by monotonicity of $\theta^4\ln(1/\theta)$ near zero. For a small prime minimizer the norm comparison above now gives $m_\alpha(n)=m_x(n)$, hence $F(n)\le B_n(n)$. For a small algebraic minimizer the moving-field prime count gives an eligible reduction, hence $B_n(n)\le F(n)$. Starting with either small minimum thus allows both arguments.

For the Abel minimum assume $\delta=0$ and take retained intervals in (4). Uniformly along sequences with

~~~math
 \frac{ns}{D_*(n)}\longrightarrow\infty,\qquad
 D_*(n)^{4/3}\big(\ln(1/D_*(n))\big)^{1/3}\ln n=o(ns),\qquad
 ns\le(\ln n)^a ,
~~~

one has

~~~math
                        A_n^*(s)=(1+o(1))D_*(n).                       \tag{10}
~~~

In particular this holds for $ns$ bounded above and bounded away from zero when $`D_*(n)`$ satisfies (8).

For the lower bound take a prime minimizer and set $W=\lceil1/s\rceil$. The first $W$ terms give $`m_x(W)\ll W D_*(n)=o(\min(n,W))`$ by (4). Apply (9) with width $W$ in place of the width $n$, as permitted by the same estimates. We get $`H\ll D_*(n)`$ and $d\ln n=o(n)$. Thus $d<n$ and $`\delta_\alpha\ge D_*(n)`$. The norm comparison works up to $V=\lfloor(\ln2)n/(2H)\rfloor$, since $`H\ge(\ln2)D_*(n)`$ and hence $\ln V=O(\ln n)$. As $sV\to\infty$, summation by parts gives

~~~math
 A_x(s)\ge s^2\sum_{w=1}^V(1-s)^{w-1}wD_*(n)
       =D_*(n)(1-(1+sV)(1-s)^V).
~~~

The upper bound was proved after (6).

## Shorter Abel windows

If $s\to0$, $ns/\ln n\to\infty$ and the dyadic index of $W=\lceil1/s\rceil$ is retained, then

~~~math
                     A_n^*(s)=(1+o(1))D_*(W).                          \tag{11}
~~~

Here the retained interval is tested at the observation width, with no upper restriction on the bit length. When $\delta>0$ this follows from the [Abel limit (2)](the-abel-limit-of-additive-dimensions-at-finite-primes.md#a-series-with-binary-coefficients). When $\delta=0$, take the source chosen above for $W$ instead of $n$. It still satisfies $d\ln(2d)=o(n)$ and $H=O(1)$, so the same prime count and (3) give the upper bound.

For the lower bound let $L$ be the smaller of $\lfloor n/(2\ln n)\rfloor$ and $\lceil W\ln W\rceil$. By the [exact determinant cutoff](the-abel-limit-of-additive-dimensions-at-finite-primes.md#an-exact-lower-bound-before-the-determinant-cutoff), through width $L$ the dimensions at any eligible input agree with those of a single nontorsion unit, or equal the widths. Hence $`m_x(w)\ge wD_*(L)`$ there, using independence if the degree exceeds $L$. Since $sL\to\infty$ and $L\le U_j$ for the dyadic index of $W$, the same truncated sum gives (11).

These estimates bound the discrepancy along one orbit and compare the two kinds of minima even when their common scale tends to zero. They leave open an absolute positive lower bound on $`D_*(t)`$ as the degree limit grows.
