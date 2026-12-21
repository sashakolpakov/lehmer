# The middle sum and two series of trajectory counts

## A finite inequality in a prime cycle

For $k\ge2$ put $B=2^k$. Use primes $p$ of bit length $k^4$, integers $1\le m\le k$ and multipliers $x$ of order at least $k^3$ modulo $p$. Retain an input if sums on $1,x,\ldots,x^{m-1}$ with digits from zero to $4B^2-1$ are all distinct. Define

~~~math
 \begin{aligned}
 D&=\left\{\sum_{i=0}^{m-1}z_i x^i:\ z_i\in\mathbb Z,\ |z_i|\lt B\right\},
 & W_j&=\bigcap_{i=0}^j x^{-i}D,\qquad r=mk,
 \\ v&=\frac{1}{k}+\frac1{mk}\ln\frac{|D|}{|W_r|},
 & S&=W_r+x^r W_r .
 \end{aligned}
~~~

The two terms in the sumset are independent choices. They represent possible initial and final positions of runs of length $r$.

**Theorem.** There are absolute $v_0,c>0$ such that at every retained input with $v\le v_0$,

~~~math
 \boxed{\displaystyle
  \max\left\{
        \left(\frac{|S|}{|D|}\right)^{1/m},
        \left(\frac{|W_r|^2}{|D|\,|W_{2r}|}\right)^{1/m}
       \right\}\le \exp\left(-c\,v^{-1/3}\ln(1/v)\right).}           \tag{1}
~~~

Thus a small exponential loss per step forces a large loss **per digit** for the sumset. At the same time the probability of surviving twice as long is much larger than the square of the original probability under a uniform start in $D$.

In particular at each $k$ choose any input maximizing $|W_r|^{1/m}$. To prove a positive gap it would suffice to show that for arbitrarily large $k$ one can choose such a maximizer with

~~~math
                         |W_r+x^r W_r|\ge (\eta B)^m                  \tag{2}
~~~

for one absolute $\eta>0$. If the gap fails, (1) forces the left side of (2) to be smaller than $(\eta B)^m$ eventually for every fixed $\eta>0$. The lower bound (2) remains open.

## Joining two runs at any overlap

Write $F(j)=m^{-1}\ln(|D|/|W_j|)$, so $F(0)=0$ and $F$ is nondecreasing. We first explain a counting argument for an integral transition $T$. The [unique transition argument](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-unique-rational-transition) supplies this transition in the case used below. For all $j$ the initial words then correspond exactly to

~~~math
           K_j=\{z\in\mathbb Z^m:\|T^i z\|_\infty\lt B
                                              \ (0\le i\le j)\}.
~~~

Indeed all actual moves agree with $T$, and a trajectory in these boxes reduces to the required sequence of residues. Write $K_j'$ for the same set with bound $2B$. Partitioning by the residue of the initial vector modulo four gives $|K_j'|\le4^m|K_j|$. Within each class, subtract one fixed member and divide by four. The result lies in $K_j$ by linearity and the strict inequalities.

For integers $0\le t\le j$, map $K_j^2$ to $K_{j-t}'$ by $(z,w)\mapsto T^t z+w$. In a fiber, subtract a fixed pair. The first difference lies in $K_{j+t}'$, since the second difference is minus its translate by $T^t$ and the time intervals cover $[0,j+t]$. The first difference determines the pair in that fiber. Consequently

~~~math
 \begin{aligned}
 |W_j|^2&\le 16^m |W_{j-t}|\,|W_{j+t}|,
 \\ F(j-t)+F(j+t)&\le2F(j)+\ln16.
 \end{aligned} \tag{3}
~~~

At $t=j=r$ the image has size $|S|$ by the distinct readings assumption. The fiber bound gives one side of

~~~math
      4^{-m}\frac{|W_r|^2}{|W_{2r}|}\le |S|
                     \le16^m\frac{|W_r|^2}{|W_{2r}|}.                  \tag{4}
~~~

For the other side choose one pair for each sum. Replacing this pair by $(z+h,w-T^r h)$ for each $h\in K_{2r}$ gives distinct pairs in $(K_r')^2$. This proves (4).

## Bringing an early loss to the middle

Let $A=\ln16$. On any integer interval $[a,b]$, $F$ lies at least as high as the chord joining its endpoints minus $A$. To see this let $M$ be the maximum of the chord minus $F$ on the interval. Each interior integer $j$ is the midpoint between the closer endpoint and another integer of the interval. Applying (3) at a maximizing interior point gives $2M\le M+A$. The claim follows also when the maximum occurs at an endpoint.

Apply this observation on $[r,2r]$ at $2r-s$, $0\le s\le r$. Use (3) with $j=r$ first at $t=r-s$ and then at $t=r$. We obtain

~~~math
 \begin{aligned}
   2F(r)-F(2r)
    &\ge F(s)-\frac{s}{r}(F(2r)-F(r))-2A
    \\ &\ge F(s)-\frac{s}{r}F(r)-3A.
 \end{aligned} \tag{5}
~~~

The left side equals $`m^{-1}\ln(|D|\,|W_{2r}|/|W_r|^2)`$. The cost of the transfer is independent of the number of time scales between $s$ and $r$.

Suppose now $v$ is small. Since $k\ge1/v$, we can take $k$ sufficiently large. The count $|W_r|$ exceeds one. The [irreducibility argument](the-finite-degree-gap-inside-the-abel-coefficients.md#the-local-estimates) gives a primitive irreducible transition polynomial $Q$ of degree $m$ with $H=\ln M(Q)>0$. The order bound excludes torsion. The [whole trajectory bound](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#paying-for-every-expanding-root-and-for-denominators) applied before taking the infimum gives

~~~math
     k\ln 2-kv\le m^{-1}\ln|W_r|
                        \le (k\ln 2-(k-2)H)_++O(1).
~~~

Thus $H\ll v$, since $kv\ge1$. In particular $H<\ln2$, so $Q$ is monic with unit constant coefficient after normalization. Its multiplication matrix in the power basis is integral, as required above.

Take $s=m\lfloor1/v\rfloor\le r$. The [short trajectory bound (3)](short-trajectories-at-small-measure.md#longer-times-and-growing-digits) gives

~~~math
       F(s)\ge \min\left\{ k\ln2,\ c_1 H^{-1/3}
                   \ln\min(\lfloor1/v\rfloor,1/H)\right\}-O(1)
              \gg v^{-1/3}\ln(1/v).
~~~

Indeed $k\ge1/v$, both arguments in the inner minimum are at least a constant times $1/v$, and the nonnegative radial term may be dropped. On the other hand $sF(r)/r\le1$. Substituting in (5) and using (4) proves (1) after decreasing $v_0$.

## The coefficient comparison

For $i=1,2$ define $a_i(k)$ by maximizing $\lceil|W_{ir}|^{1/m}\rceil$ on the finite list above, with empty maximum one. Put

~~~math
         b_k=2^{-k}a_1(k),\qquad d_k=2^{-k}a_2(k).
~~~

Write $h_k$ for the minimum positive log Mahler measure of algebraic units through degree $k$, and $h=\lim h_k$. The [finite degree bound (1)](the-finite-degree-gap-inside-the-abel-coefficients.md#at-one-digit-size) gives, for large $k$,

~~~math
         \ln b_k=-k h_k+O(\sqrt k\ln k),\qquad
         \ln d_k=-2k h_k+O(\sqrt k\ln k).                             \tag{6}
~~~

Here $2h_k<\ln2$ with room to spare, for instance by the real root of $X^3-X-1$. By the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), $h_k\gg(\ln\ln k/\ln k)^3$. Thus at every maximizing input for $a_1(k)$, including ties from the ceiling, $v/h_k\to1$. This proves the assertion about (2).

**If $h=0$**, we obtain for an absolute $c>0$ and all sufficiently large $k$

~~~math
       \boxed{\displaystyle
          \frac{b_k^2}{d_k}\le
             \exp\left(-c\, h_k^{-1/3}\ln(1/h_k)\right).}             \tag{7}
~~~

Indeed use the second count in (1) at that same maximizing input. The denominator may then be increased to its maximum over all inputs. The ceilings and $|D|^{1/m}/B$ cost a bounded factor. In (6) the leading terms cancel in this ratio, and the errors by themselves would give no decay.

If $h$ is attained by a fixed unit, $b_k^2/d_k$ is bounded below by a positive constant. Use the [fixed unit lower bound (9)](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#lower-bounds-and-the-fixed-dimension-alternative) for $b_k$ and the upper bound $d_k\le513 e^{-2kh}$ from the same trajectory estimate. We make no assumption of attainment in (1) or (7).

## A Tauberian bound at one argument

Form the two series and take their derivatives at one from below divided by $j!$,

~~~math
 \begin{aligned}
   U(z)&=\sum_{k\ge2}b_k^2 z^k, & V(z)&=\sum_{k\ge2}d_k z^k,
   \\ U_j&=\sum_{k\ge2}\binom{k}{j}b_k^2,
       & V_j&=\sum_{k\ge2}\binom{k}{j}d_k .
 \end{aligned}
~~~

The binomial coefficients vanish for $k<j$. Equation (6) and the degree bound give convergence for every integer $j\ge0$. Put

~~~math
                       L_j=1+\max(0,\ln(V_j/U_j)).
~~~

**Theorem.** For an absolute constant, independently of $j$,

~~~math
      \boxed{\displaystyle
          U_j^{1/(j+1)}\ll
                    \left(\frac{L_j}{\ln(2+L_j)}\right)^3 .}         \tag{8}
~~~

This estimate also holds with *both* sums restricted to any common set of indices containing some $k\ge\max(j,2)$. In particular (8) is an inequality for finite rational sums, without taking a degree limit.

For the full series the Abelian direction is

~~~math
        \lim_{j\to\infty}U_j^{1/(j+1)}
         =\lim_{j\to\infty}V_j^{1/(j+1)}=\frac1{e^{2h}-1},             \tag{9}
~~~

with value $+\infty$ at zero. Indeed the $`k`$th roots of both coefficients tend to $e^{-2h}$ by (6). Compare above and below with powers of a constant $0<q<1$ on the appropriate side of this limit, using

~~~math
                 \sum_{k\ge j}\binom kj q^k
                       =\frac{q^j}{(1-q)^{j+1}}.
~~~

At limit one only the lower comparison is needed. Consequently **a bounded ratio $V_j/U_j$ on any unbounded subsequence** would prove a positive gap. If the gap fails this ratio tends to infinity. Both series then have radius one and finite derivatives of every order there.

To prove (8), fix a real $T$ above a sufficiently large absolute constant. At each $k$ take an input maximizing $a_1(k)$. If $v<1/T$, the same comparison as in (7) gives

~~~math
                   b_k^2\le C e^{-c T^{1/3}\ln T}d_k .
~~~

If $v\ge1/T$, then $b_k\le 4e^{1-k/T}$ by its definition and the ceiling. This bound also works for an empty list, since then $b_k=2^{-k}$. Multiply the two estimates on their respective sets by the same binomial weights. The geometric series identity bounds the second contribution even if only some indices are used. Thus

~~~math
               U_j\le C e^{-c T^{1/3}\ln T}V_j+(C T)^{j+1}.           \tag{10}
~~~

Take $T=C_0(L_j/\ln(2+L_j))^3$ with a sufficiently large absolute $C_0$. Then $cT^{1/3}\ln T\ge L_j+\ln(2C)$, so the first term is at most $U_j/2$. This proves (8).

The comparison uses the geometry of the counts. For unrelated coefficients one could set $d_k=b_k^2$ with $b_k=\exp(-\sqrt k)$, giving equal finite moments at every order and divergent roots by the same geometric comparison. The remaining issue is to control $V_j/U_j$ from above for the actual modular counts.

## How many extra differentiations suffice

There is a finite version in which the comparison uses only integer orders and rational numbers. At each large $j$ use **the same cutoff $j^2$** in all sums. Set

~~~math
 \begin{aligned}
 A_{j,l}&=\sum_{2\le k\le j^2}\binom{k}{j+l}b_k^2,
 & B_j&=\sum_{2\le k\le j^2}\binom{k}{j}d_k,
 \\ T_j&=A_{j,0}^{1/(j+1)},
 & l_j&=\min\{l\ge0:\ A_{j,l}\ge B_j\}.
 \end{aligned}
~~~

The minimum is taken over integers. Define $P_j=(\ln j/\ln\ln j)^3$. For all sufficiently large $j$ the minimum exists and

~~~math
      \boxed{\displaystyle
        T_j^{1/3}\ll 1+l_j,\qquad
        l_j\ll\frac{\sqrt j\,(\ln j)^{5/2}}{(\ln\ln j)^2}.}        \tag{11}
~~~

The limit of $T_j$ is the value in (9). Thus a bounded number of extra differentiations at arbitrarily large orders suffices for a gap. Even **one** fixed $l$ with $\limsup A_{j,l}/B_j>0$ suffices. If $h=0$ we prove $A_{j,l}/B_j\to0$ uniformly through $l\le cT_j^{1/3}$ for some absolute $c>0$.

### The unconditional upper bound on the order

By (6) and the degree bound, on $j\le k\le j^2$ both coefficients are at most $\exp(-c k/P_j)$ for large $j$. The geometric sum identity gives $T_j\ll P_j$. For the limit of $T_j$, the proof of (9) still works since for every fixed $0<q<1$ the discarded geometric tail is at most $q^{j^2/2}(1-\sqrt q)^{-j-1}$. The same limit holds for $B_j^{1/(j+1)}$.

Use a fixed $q_0$ with $1/2<q_0<e^{-2\ln\beta}$, where $\beta$ is the real root of $X^3-X-1$. We can use $e^{-2\ln\beta}$ because the other two roots have modulus below one. Thus $e^{-2h_j}\ge q_0$ at every sufficiently large $j$. Choose a constant $\delta>0$ so small that $2+3\delta<1/(1-q_0)$. We claim that at least half of $B_j$ comes from

~~~math
               (2+\delta)j\le k\le C j P_j\ln P_j                    \tag{12}
~~~

for a large absolute $C$.

For the upper tail write $y=k/j$. By $\binom{k}{j}\le(ey)^j$, once $y>C P_j\ln P_j$ the summand is at most $\exp(-c k/(2P_j))$, whose sum tends to zero. Meanwhile $B_j$ grows exponentially since the limit of its roots is larger than one.

For the lower tail allow $h_k$ to drop after $j$. Use $q=\exp(-2h_{\lfloor(2+\delta)j\rfloor})$. Then $d_k\le q^k\exp(O(\sqrt j\ln j))$ below the left endpoint of (12) and $d_k\ge q^k\exp(-O(\sqrt j\ln j))$ at $k=\lfloor(2+2\delta)j\rfloor$. The consecutive ratios $q(k+1)/(k+1-j)$ for $\binom{k}{j}q^k$ exceed one by a fixed margin through that later index. This makes the lower tail exponentially small relative to the single later term, proving (12).

On (12) use the bound $d_k/b_k^2\le\exp(C_1\sqrt k\ln k)$ from (6). Each of the $l$ consecutive ratios changing $\binom{k}{j}$ to $\binom{k}{j+l}$ is at least $(k/j)^{c_\delta}$ for a constant $c_\delta>0$ if $l=o(j)$. Indeed the smallest is $(k-j-l+1)/(j+l)$, uniformly above one at the left endpoint and growing linearly in $k/j$. Consequently it suffices to take

~~~math
       l=\left\lceil C_2\sqrt j\,\ln j
                   \max_{2+\delta\le y\le C P_j\ln P_j}
                            \frac{\sqrt y}{\ln y}\right\rceil
              \ll \frac{\sqrt j\,(\ln j)^{5/2}}{(\ln\ln j)^2}.
~~~

For $C_2$ large this multiplies the binomial coefficients by at least $2d_k/b_k^2$ on (12). The maximum occurs at an endpoint by differentiation. Thus $A_{j,l}\ge B_j$, as claimed.

### The cost of a growing derivative

Write $T=T_j$ and take $T$ sufficiently large. The constants here are independent of $j$. By (10) applied to the truncated sums with its parameter a sufficiently small fixed multiple of $T$, we have

~~~math
           A_{j,0}\le C_3 e^{-c_3 T^{1/3}\ln T} B_j .                \tag{13}
~~~

Indeed the last term in (10) is then at most $A_{j,0}/2$. For $0\le l\le c_4 T^{1/3}$ the ratio of binomial coefficients is at most $y^l$ with $y=k/j$, taking the ratio as zero if $k<j+l$. Thus for $y\le T^2$ the total contribution to $A_{j,l}$ is bounded by $T^{2l}A_{j,0}$. This is at most $C_3 e^{-(c_3/2)T^{1/3}\ln T}B_j$ if $c_4\le c_3/4$.

For $y>T^2$, choose a maximizing input for $a_1(k)$ as in (10). If $v\ge 4\ln(ey)/y$, then $b_k\le4e^{1-kv}$. Since $l\le j$ eventually by $T\ll P_j$,

~~~math
            \binom{k}{j+l}b_k^2\le 16e^2(ey)^{-6j}.
~~~

This bound also applies to an empty list for large $T$. The sum of these terms is $o(1)$ as $j\to\infty$. In the other case $v<4\ln(ey)/y$, so the comparison from (1) gives

~~~math
       y^l b_k^2\le C d_k
          \exp\left(l\ln y-c_5 y^{1/3}(\ln y)^{2/3}\right).
~~~

Since $y/\ln y$ is increasing there and $y>T^2$, the negative term dominates twice $l\ln y$ uniformly for sufficiently large $T$. These terms therefore contribute at most $C e^{-c_6 T^{1/3}\ln T}B_j$. Together with (13) this proves the asserted uniform decay when $T\to\infty$, and excludes all $l\le c_4 T^{1/3}$ once $T$ and $j$ are sufficiently large. Bounded $T$ is covered by the one on the right of (11).

The upper bound in (11) still grows with the starting order. Obtaining a fixed shift along an unbounded sequence of starting orders remains open.
