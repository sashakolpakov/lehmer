# How much the last orbit recovers at consecutive positions

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order greater than $2n^2$. For $L\ge2n$ suppose that some $\xi\ne0$ satisfies
~~~math
          \sum_{i=0}^{L-1}[\xi x^i]_p^2\le p^2/4 ,
~~~
using centered representatives. Take the [shortest recurrence](a-rank-penalty-for-one-orbit-without-boundary-losses.md) of this orbit or the common shortest recurrence of any nonempty collection of such orbits. Denote its monic integer polynomial by $F$, with degree $t<n$. It has $|F(0)|=1$, and $F(x)=0\bmod p$. Fix an irreducible monic factor $P$ vanishing at $x$ after reduction. This polynomial is noncyclotomic by the order condition. Write
~~~math
             d=\deg P,\qquad H=\ln M(P),\qquad
             K=\lfloor L/n\rfloor,\qquad \Delta=\ln p-(L+1)H.
~~~
Let $H_u$ be the least positive log Mahler measure of an algebraic unit of degree at most $u$, for integers $u\ge2$.

## An extra degree cost near the longest possible length

Suppose $H\le2H_d$, as is automatic when $\ln p/(L+1)<2H_n$. For $K$ sufficiently large we have
~~~math
        \boxed{\displaystyle
              d K^{1/3}\ln K\ll \Delta .}                          \tag{1}
~~~
The constant is absolute. The elementary rank penalty controls $t\ln K$ by $\Delta$. When $LH$ is within a fixed factor of $n$, one can replace $K$ by $1/H$ in (1) with constants depending on that factor. The extra power applies to the marked degree $d$ and the estimate includes polynomials of the form $P_0(T^a)$.

For the proof, write $V_b(F)$ for the volume of the first $b$ shifts of $F$. The [volume and rank estimates (2)–(3)](a-rank-penalty-for-one-orbit-without-boundary-losses.md#no-loss-of-either-endpoint) give
~~~math
        \frac t2\ln(K-1)\le\Delta,\qquad
        V_{L-2t+1}(F)\le p\,2^{-t}.
~~~
Each additional shift multiplies the volume by at least $M(F)\ge e^H$ by Jensen's inequality. Consequently for $t\le m\le L-t+1$,
~~~math
         \ln V_{m-t}(F)
               \le mH+\Delta+t(H-\ln2)\le mH+\Delta .
~~~
Let $Y_m(P)$ count the distinct binary remainders modulo $P$ at width $m$. The remainder modulo $F$ determines that modulo $P$. The [power-basis volume estimate](what-one-short-orbit-recovers-from-the-ordinary-bits.md#matching-upper-and-lower-bounds) gives
~~~math
     \ln Y_m(P)\le t\ln2+\tfrac t2\ln(\mathrm e m/t)+mH+\Delta.         \tag{2}
~~~
The same upper estimate holds for the binary support in $C_p$.

Fix a small absolute constant $c>0$, to be chosen, and put
~~~math
                       w=\lceil c d K^{4/3}\ln K\rceil .
~~~
The [full-degree binary estimate (2) and (10)](propagating-multiplicities-through-disjoint-groups-of-prime-strides.md#when-all-conjugates-can-be-used) yields
~~~math
     \ln Y_w(P)\gg w
          \left(\frac{\ln(2+w/d)}{1+w/d}\right)^{3/4}
                   \gg c^{-3/4}\frac wK .                             \tag{3}
~~~
Indeed $w/d\to\infty$ and $\ln(H/H_d)\le\ln 2$, so its full-degree hypothesis holds. Both constants are absolute for fixed $c$ and all sufficiently large $K$. Choose $c$ so the last lower bound is at least $10w/K$.

If $w<t$, (1) follows immediately from $t\ln(K-1)\le2\Delta$. Otherwise $w\le L-t+1$ for all large $K$. In fact, with $m=L-t+1$, the bound (2) gives $\ln Y_m(P)\le(2+o(1))\ln p$, since $mH+\Delta\le\ln p$ and $(t/2)\ln(K-1)\le\ln p$. For this estimate use $t\ll n/\ln K$ and $\ln(\mathrm e m/t)=\ln K+O(1+\ln(n/t))$.
If $w>m$, splitting into blocks gives
~~~math
       \ln Y_w(P)\le\lceil w/m\rceil\ln Y_m(P)
              \le (4+o(1))(w/m)\ln p < 10w/K,
~~~
a contradiction. Thus we may use (2) at $m=w$. Here $w/t\le 1+c K^{4/3}\ln K$, so $t\ln(\mathrm e w/t)\ll\Delta$. Since $H<1/K$, combining (2)–(3) gives $w/K\ll\Delta$, proving (1).

## Exact partitions almost to the last position

For each bit length $n$ write $T_n$ for the largest $L$ for which some $n$-bit prime $p$, multiplier $x$ of order above $2n^2$ and nonzero $\xi$ have squared norm **strictly** below $p^2/4$. Take the maximum to be zero if required. Set
~~~math
                 B(K)=\frac{K^{1/3}}{(1+\ln\ln(3K))^2}.
~~~
Suppose that uniform exponential support growth at the original consecutive $n$ sites fails. Consider $n=2^j$ with $j\ge2$ outside a set $\mathcal E$ satisfying
~~~math
                         \sum_{j\in\mathcal E}\frac1{j\ln j}<\infty .
~~~
The following assertions hold for **every** maximizing pair $(p,x)$ at such scales, with $L=T_n$ and $K=\lfloor L/n\rfloor$. In particular one need not discard exceptional primes within a given scale.

* We have $K\to\infty$. There is a unique marked irreducible factor $P$ for all the maximizing orbits at that pair, simple at $x$ after reduction, and
~~~math
                    LH=(1+o(1))\ln p,\qquad
                    d\,B(K)\ln n=o(n).                               \tag{4}
~~~
* There are integers $m_n,J_n$ with $m_n=(1-o(1))L$ and $J_n/B(K)\to\infty$ such that for every nonzero integer polynomial $Z$ of degree below $m_n$ and coefficient absolute values at most $n^{B(K)}$,
~~~math
       \boxed{\displaystyle
       \min\{J_n,\mathop{\rm ord}_{T=x}\overline Z\}
                       =\min\{J_n,\mathop{\rm ord}_P Z\}.}            \tag{5}
~~~
In particular every ordinary binary partition on consecutive positions through this width agrees exactly with reduction modulo $P$. Every partition by the first $b\le J_n$ Hasse readings agrees with reduction modulo $P^b$, with the zeroth reading included. This holds simultaneously on all masks and their translates. Multiplying a difference by $T^a$ does not change either order of vanishing.

The [entropy transfer from a short orbit](what-one-short-orbit-recovers-from-the-ordinary-bits.md) controls a typical loss and works without any maximality hypothesis. Here there is no loss on any pair of words. The conclusion uses a thinner collection of scales.

### Controlling the loss of degree

The [ordinary growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) gives $H_n\to0$. For $u_n=\lfloor n/(\ln n)^4\rfloor$ the [escape comparison (9)](one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) gives
~~~math
          (1-O(j^{-3}))\frac{n\ln2}{H_{u_n}}
                   \le L <\frac{n\ln2}{H_n}.
~~~
Write $g_j=\ln(1/H_{2^j})$, nondecreasing with $g_j=O(\ln(2j))$ by the degree bound in that comparison. Since $u_n\ge2^{j-a_j}$ with $a_j=\lceil C\ln j\rceil$ for fixed large $C$, a weighted telescoping estimate is available. Put
~~~math
    \epsilon_j=j^{-3}+g_j-\ln(1/H_{u_n}),\qquad
    \psi(v)=\frac1{(1+v)(1+\ln(1+v))^2}\quad(v\ge0).
~~~
Then
~~~math
                \sum_{j\ \mathrm{large}}
                    \frac{\epsilon_j\,\psi(g_j)}{\ln j}<\infty.        \tag{6}
~~~
The $j^{-3}$ term is harmless. Since $\psi$ decreases, the other numerator is at most the integral of $\psi$ from $g_{j-a_j}$ to $g_j$. Split those integrals into successive intervals $[g_{i-1},g_i]$. Each occurs at most $O(\ln i)$ times with weights $O(1/\ln i)$. Now use $`\int_0^\infty \psi(v)\,dv=1`$.

Consequently, outside a set with finite sum of $1/(j\ln j)$, we have $j\epsilon_j\psi(g_j)\to0$. For each positive integer $l$, discard a sufficiently late tail of the indices with $j\epsilon_j\psi(g_j)>1/l$, of cost at most $2^{-l}$ by (6). Take the union. In particular $\epsilon_j\to0$ since $g_j=O(\ln(2j))$.

Thus $LH_n/\ln p\to1$ and $K\asymp1/H_n$. Apply the common rank bound to all the surviving orbits at once. The common polynomial has log measure at most $(\ln p)/(L+1)<2H_n$, so there is just one noncyclotomic factor $P$, with multiplicity one. Each individual recurrence has a noncyclotomic marked factor, necessarily this same $P$. We have
~~~math
               H_n\le H_d\le H\le (1+O(\epsilon_j))H_n,\qquad
                          0\le\Delta\ll\epsilon_j n .
~~~
By (1),
~~~math
        \frac{d B(K)\ln n}{n}
           \ll\frac{j\epsilon_j}{\ln K\,(1+\ln\ln(3K))^2}
           \ll j\epsilon_j\psi(g_j)=o(1).
~~~
This proves the estimates of (4). In particular $\ln|\mathop{\rm disc}P|\le d\ln d+2dH=o(n)$ by Hadamard on the Vandermonde matrix, so the reduction is squarefree.

### The common width and depth

Choose integers $J_n$ with $J_n/B(K)\to\infty$ slowly enough that $dJ_n\ln n=o(n)$ uniformly among all maximizing pairs, possible by (4). As $L=O(n(\ln n)^3)$ by the escape bound, one may choose $m_n=(1-o(1))L$ so that
~~~math
              d\big(B(K)\ln n+J_n\ln L\big)+m_nH<\ln p
~~~
for all those pairs. Indeed $LH<\ln p$. Now use the [Hasse derivative resultant argument](recovering-binary-derivative-classes-at-every-prime-from-one-slow-depth.md#exact-recovery-through-the-larger-rectangle). For completeness if $a=\mathop{\rm ord}_P Z<J_n$, the Hasse derivative $D_a Z$ at any complex root $\alpha$ equals $P'(\alpha)^a (Z/P^a)(\alpha)\ne0$. Its modulus is at most
~~~math
               n^{B(K)} L^{a+1}\max\{1,|\alpha|\}^{m_n}.
~~~
The nonzero integral resultant of this derivative with $P$ therefore has absolute value below $p$. Thus the derivative remains nonzero at $x$ modulo $p$. Divisibility by $P^a$ accounts for all earlier zeros, and for the entire assertion when $a\ge J_n$. This proves (5).

## Consequences for consecutive sums

Reduce $J_n$ if necessary to ensure $J_n=o(K)$, preserving $J_n/B(K)\to\infty$. For $1\le b\le J_n$ and $m\le m_n$ read the first $b$ Hasse coefficients of a uniform binary polynomial $U$ of width $m$ at $x$. Denote the negative log of its largest atom by $A_{m,b}$ and the log support by $S_{m,b}$. Then uniformly
~~~math
         (1-o(1))m b H
                 \le A_{m,b}\le S_{m,b}
                 \le \min\{b\ln p,\ m b H+O(db^2\ln n)\}.              \tag{7}
~~~
The lower bound follows from (5) and the [native peak estimate (4)–(5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor), since $bH=o(1)$. The upper bound uses the [packing argument for derivative classes (11)](when-the-abel-limit-commutes-with-growing-prime-size.md#a-first-derivative-with-two-sided-bounds) at width $m$, or the trivial bound if $b>m$. For the latter case $db^2\ln n\ge m$.

In particular at the end $m=m_n$, **every** such depth satisfies
~~~math
                  A_{m_n,b}=(1-o(1))b\ln p.
~~~
For $1\le b\le\sqrt{B(K)}$ the stronger relative estimate
~~~math
           A_{m,b}\sim S_{m,b}\sim mbH
           \qquad \big(L/\sqrt{B(K)}\le m\le m_n\big)
~~~
follows by (4), since $db^2\ln n/(mbH)\ll dB(K)\ln n/n$. This relative estimate reaches a shrinking fraction of the orbit. At the original width $m=n$, (7) still gives $S_{n,b}=o(n)$ for every $b\le\sqrt{B(K)}$.

### Ordinary sums modulo prime powers

The same conclusions apply to ordinary consecutive sums in cyclic groups. For an integer $z$ reducing to $x$ put $h=v_p(P(z))\ge1$. For every $1\le b\le J_n$, the partition by $U(z)$ modulo $p^b$ agrees exactly with that by $U\bmod P^{\lceil b/h\rceil}$ on the original binary words and at all widths up to $m_n$. In fact let $Z=U_1-U_2=P^a A\ne0$ with $P\nmid A$. If $a<J_n$, the proof of (5) gives $\overline A(x)\ne0$ by $D_a Z(x)\ne0\bmod p$. Then $v_p(Z(z))=ah$. When $a\ge J_n$ divisibility by $p^b$ already holds. Thus (7) applies with depth $\lceil b/h\rceil$ to these ordinary sums. The case $h=1$ occurs on all but one of the $p$ lifts modulo $p^2$, by simplicity at $x$.

### A scalar reading without skipped positions

For $1\le b\le J_n$ set $m=\lfloor m_n/b\rfloor$. There are weights
~~~math
                w_i=x^i R(i)\quad(0\le i\lt m),\qquad
                  R\in\mathbb F_p[T],\quad\deg R\lt b ,
~~~
giving $p^{1-o(1)}$ distinct subset sums in $C_p$. In fact a proportion $1-o(1)$ of such polynomials works. The lower bound of (7) gives $A_{m,b}\ge(1-o(1))\ln p$. A uniformly chosen linear functional on the vector of the $b$ Hasse readings gives exactly the displayed law on weights, by using the polynomials $x^{-a}\binom{T}{a}$ for $0\le a<b$ as a basis. Two independent words then have expected scalar collision probability at most $e^{-A_{m,b}}+1/p=p^{-1+o(1)}$, since different vectors agree after random projection with probability $1/p$. Markov's inequality with multiplier $\ln p$ and Cauchy–Schwarz give the support assertion.

One random parameter also suffices, even for all the indicated depths at once. Put
~~~math
       R_b(i)=\sum_{a=0}^{b-1} c^a\binom ia,\qquad c\in\mathbb F_p .
~~~
Different Hasse vectors then collide at at most $b-1$ parameters by the polynomial root bound. Repeat the argument with $(b-1)/p$ replacing $1/p$ and multiplier $J_n\ln p$ in Markov's inequality. Since $J_n=o(K)=O((\ln n)^3)$, a union bound yields $p^{1-o(1)}$ distinct sums at every indicated depth for all but $o(p)$ choices of $c$. One may also discard all parameters giving a zero weight on any of the indicated positions, since each displayed polynomial in $c$ has constant coefficient one and there are at most $LJ_n$ such polynomials.

The multiplier $x$ and the consecutive sites here are unchanged, but the extra polynomial weight matters. At the ordinary reading with $b=1$, (7) gives a lower bound of $(1-o(1))nH$ at the original width. A positive lower bound proportional to $n$ independent of $H$ remains open.
