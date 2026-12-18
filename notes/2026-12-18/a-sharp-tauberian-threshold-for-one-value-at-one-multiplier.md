# A sharp Tauberian threshold for one value at one multiplier

The threshold is $1-1/\mathrm e$. The argument of the generating polynomial is determined by the same finite list as its coefficients. A small excess over the threshold forces the whole cumulative distribution to be close to a straight line. We also recover the leading exponent of the **ordinary** binary sums at every minimizing pair on a large set of scales if that exponent can go to zero.

## A finite test

Take an odd prime $p$, put $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$ in $\mathbb F_p^\times$. For $0\le t\le n$ form the integers
~~~math
         K_t=\min_A 4^{n-l}\det(AA^{\mathsf T})^3 .
~~~
Use $l$ independent integer rows of length $n$, each representing a polynomial divisible modulo $p$ by $(T-x)^t$. The empty matrix is allowed. This is a [finite search by bounded minors](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md), here with $\det(AA^{\mathsf T})^3\le4^l$. Delete repetitions from $\ln K_t/(n\ln4)$ and call the resulting list
~~~math
        0=b_0\lt b_1\lt\cdots\lt b_J=1 .
~~~
Extend by $b_i=1$ for $i>J$. Set
~~~math
 \begin{aligned}
        h &= \min\big(\{1\}\cup\{b_i/i:1\le i\lt J\}\big),
         &g(z)&=\sum_{i=0}^{J-1}(b_{i+1}-b_i)z^i,
         &V(p,x)&=g(e^{-h}).
 \end{aligned}
~~~
The terminal value one is excluded from the minimum over slopes. A shortened last increment could otherwise lower the slope even on an exactly linear profile.

Let $Y(p,x)$ be the number of different sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime field, and let $V_n$ be the **least** $V(p,x)$ at bit length $n$. The following statements hold.

* At every pair $V(p,x)>1-1/\mathrm e$. If $D=V(p,x)-(1-1/\mathrm e)$, then
~~~math
          h\ll D,\qquad
          0\le b_i-\min(ih,1)\le \sqrt{2\mathrm e D}\quad(i\ge0),
          \qquad \frac{\ln Y(p,x)}n\ll\sqrt D .                         \tag{1}
~~~
* The limit of $V_n$ exists. It is **strictly greater** than $1-1/\mathrm e$ if and only if $Y(p,x)\ge e^{cn}$ for some absolute $c>0$ at all sufficiently large eligible pairs. Thus a fixed positive margin for $V_n$ on any unbounded sequence of bit lengths suffices.
* If uniform growth fails, every choice of minimizing pairs satisfies $Jh\to1$ and
~~~math
       \sup_{s\ge0}\left|g(e^{-s h})-\int_0^1 e^{-sy}\,dy\right|\to0 .
                                                                         \tag{2}
~~~
  At the regular scales specified below, each such pair also satisfies
~~~math
          \boxed{\displaystyle
              \frac{J}{n}\ln Y(p,x)\longrightarrow u,\qquad
                        u=\frac{\ln2}3 .}                              \tag{3}
~~~
  The same limit holds for the negative logarithm of the largest binary probability in place of $\ln Y$.

## The Abel and Tauberian inequalities

Let $B_i(h)=\min(ih,1)$ for $i\ge0$. Its generating polynomial of successive differences evaluated at $e^{-h}$ is
~~~math
       R(h)=h\sum_{i=0}^{m-1}e^{-ih}+(1-mh)e^{-mh},
                \qquad m=\lfloor1/h\rfloor,\quad 0\lt h\le1 .
~~~
This is the left Riemann sum for $e^{-y}$ on $[0,1]$ with step $h$ and the last interval shortened when necessary. Thus $R(0)=1-1/\mathrm e$ by continuity.

We need the quantitative monotonicity
~~~math
        c_0(k-h)\le R(k)-R(h)\le k-h\qquad(0\le h\le k\le1),
        \qquad c_0=\tfrac12(1-\tfrac32e^{-1/2})>0.                    \tag{4}
~~~
Within a piece with $m$ constant, put $v=mh\in[1/2,1]$. Then
~~~math
         R'(h)=\sum_{i=0}^{m-1}(1-ih)e^{-ih}-m(2-v)e^{-v}.
~~~
The summand as a function of $i$ is decreasing and convex on $[0,m]$, with integral $m e^{-v}$. The left sum is at most the integral plus one, giving the upper bound. By the trapezoid inequality it is at least the integral plus $(1-(1-v)e^{-v})/2$. Thus
~~~math
          R'(h)\ge\frac{1-(2m+1)(1-v)e^{-v}}2
                   \ge\frac{1-(1+v)e^{-v}}2\ge c_0 ,
~~~
using $v\ge m/(m+1)$. The pieces agree at common endpoints, proving (4).

By choice of $h$, every $b_i\ge B_i(h)$, including the constant tail. Summing by parts gives the exact nonnegative remainder
~~~math
         V(p,x)-R(h)=(1-e^{-h})\sum_{i\ge1}
                           e^{-(i-1)h}(b_i-B_i(h)).                   \tag{5}
~~~
Write $\delta=\max_i(b_i-B_i(h))$. If the maximum occurs at $k\ge1$, then $b_{k+j}-B_{k+j}(h)\ge(\delta-jh)_+$ by monotonicity. At every index with positive difference, $ih<1$, so its weight in (5) is at least $h/\mathrm e$. Consequently
~~~math
       V(p,x)-R(h)\ge\frac h{\mathrm e}\sum_{j\ge0}(\delta-jh)_+
                              \ge\frac{\delta^2}{2\mathrm e}.          \tag{6}
~~~
Together (4) and (6) prove the profile bounds in (1). For the binary conclusion the [projected cube estimate](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives $`\ln Y\le n\ln2\, b_1`$. Indeed it gives $k\ln2+2\ln\det M$ for a relation lattice of codimension $k$ and covolume $\det M$, at most $3(ku+\ln\det M)$. Use the first minimizing lattice and $b_1\le h+\delta$.

Also $1-\delta\le Jh\le1+h$ by the terminal and penultimate values. Put mass $b_{i+1}-b_i$ at $ih$. Its distribution function differs from that of the uniform law on $[0,1]$ by at most $h+\delta$ everywhere. Integrating the decreasing function $e^{-sy}$ against these laws incurs at most the same error, uniformly in $s\ge0$. This proves (2) whenever $D\to0$. The uniform distribution is forced by the one evaluation in (5).

## Sharp bounds at each bit length

Write $H_k$ for the smallest log Mahler measure of a nontorsion algebraic unit of degree at most $k$, and $`H_*=\lim_k H_k`$. Set $m_n=\lfloor n/(\ln n)^{10}\rfloor$. For all sufficiently large $n$,
~~~math
 \boxed{\displaystyle
     R(H_{n-1}/u)\le V_n\le R(H_{m_n}/u)
                +O\left(\frac{m_n\ln n}{n H_{m_n}^2}\right).}           \tag{7}
~~~
For brevity write $H=H_{n-1}$ and $H'=H_{m_n}$. We have $H\le H'<u$ with a fixed margin by the [degree-ten polynomial](one-reversible-pair-for-the-exact-binary-growth-threshold.md). The [degree bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $1/H\ll(\ln n/\ln\ln n)^3$. Thus the error in (7) is $O((\ln n)^{-3})$ and is $o(H)$.

For the lower estimate, the [full cycle bound (8)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#counting-strict-increases-at-every-eligible-order) gives $b_i\ge iH/u$ at every $i<J$. Consequently $h\ge H/u$, so (4) and (5) apply.

For the upper estimate, take a polynomial attaining $H'$ and use its [moving recovery estimate (10)](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial) at the present threshold $u$. The same proof works since $H'\le u<\ln2$, and the threshold has no effect on the shift determinant estimate. At some eligible pair for each sufficiently large $n$, with $a=H'/u$, the raw costs satisfy
~~~math
          B_t(a)\le\frac{\ln K_t}{n\ln 4}
                  \le B_t(a)+O(m_n t^2\ln n/n)
                          \qquad(0\le t\le\lceil1/a\rceil).
~~~
From the last listed depth onward the value is exactly one. The error up to that depth is $o(a)$, so the increases up to $\lfloor1/a\rfloor$ are all strict. If a final repetition occurs it is already at one. Thus the bounds apply to $b_i$ including its infinite extension, and $h\ge a$. Since $g$ has nonnegative coefficients,
~~~math
       g(e^{-h})\le g(e^{-a})\le R(a)+O(m_n\ln n/(nH'^2))
~~~
by summation by parts at $a$. This proves (7).

It follows that $`\lim V_n=R(H_*/u)`$. If $`H_*>0`$, the [ordinary lower bound (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives uniform exponential growth. If $`H_*=0`$, (1) applied to a minimizing pair at each bit length rules out uniform growth and gives (2).

## The degree forced by the excess

Consider any sequence of eligible pairs with $D\to0$ and set
~~~math
                  E=V(p,x)-R(H/u).
~~~
Thus $0\le E\le D$, and (4)–(5) give $0\le uh-H\ll E$. We will prove that eventually there is a monic irreducible polynomial $P$ of a nontorsion unit with $P(x)=0\bmod p$, degree $d$ and log measure $H_P$, satisfying
~~~math
     \boxed{\displaystyle
          H\le H_P\le uh+O(hE),\qquad d\ll n h E .}                    \tag{8}
~~~

Choose a small fixed $\rho>0$ and consider $\rho\le ih\le2\rho$. There are $\asymp1/h$ such indices, all below $J$ since $Jh\to1$. Each has weight at least $h/\mathrm e$ in (5). Thus at some such $i$,
~~~math
           0\le b_i-ih\ll E,\qquad
           0\le u b_i-iH\ll E+i E\ll E/h .                            \tag{9}
~~~
Take $\rho$ small enough that the lattice cost per position $u b_i$ is below the absolute threshold in the [one-factor theorem (1)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#the-result) and below $u/2$. This applies at all earlier depths too. Each strict cost increase requires a strict increase of the exponent in that theorem. Hence the greatest-rank minimizing lattice at this index has all its rows divisible by $P^i$ for a single such $P$. It is nonzero because $b_i<1$, so $d<n$ and $H_P\ge H$.

Let $G$ be the primitive positive-leading gcd of its rows, $l=\deg G$ and $H_G=\ln M(G)$. Write $T_G(v)$ for the covolume of the first $v$ shifts of $G$. The [disjoint copies in (7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice), keeping the codimension term, give
~~~math
                lu+\ln T_G(5n-l)\le 5n u b_i .
~~~
By Jensen on each orthogonalized shift, $A(v)=\ln T_G(v)-vH_G$ is nonnegative and nondecreasing. It follows first that $iH_P\le H_G\le u b_i$, proving the measure bound by (9). Next subtract $5niH$ to get
~~~math
    l(u-iH)+(5n-l)(H_G-iH)+A(5n-l)\ll n E/h .
~~~
All terms are nonnegative and $iH<u/2$. Thus $l\ll nE/h$ and $A(l)\ll nE/h$. Shortening to width $2l$ now gives
~~~math
          \ln T_G(l)=lH_G+A(l)\ll n E/h.
~~~
The [squared multiplicity bound (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at this shorter width bounds the left side below by $cdi^2$, since $P^i\mid G$. Thus $d\ll n h E$, proving (8).

## The ordinary outputs and the exact partitions

Let $A$ be the negative log of the largest probability of an ordinary output under independent fair bits. Along the sequence just considered,
~~~math
       (1-o(1))uh\le\frac An\le\frac{\ln Y}n
                           \le uh+O(hE\ln n).                           \tag{10}
~~~
For the lower bound consider the ordinary lattice cost at threshold $\ln\sqrt2$. It is between $nub_1$ and $(3/2)nub_1$ by comparing its codimension charge with that at $u$. Since $b_1\to0$ by (1), the [entropy estimate (2)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) applies and $b_1\ge h$. For the upper bound reduction at $x$ can only identify outputs compared to evaluation at a complex root of $P$. The [norm packing argument](when-the-abel-limit-commutes-with-growing-prime-size.md#controlling-the-early-coefficients-and-the-circle-integral) gives log support at most $nH_P+O(d\ln n)$. Apply (8).

If $E\ln n\to0$, then (10) proves (3) since $Jh\to1$. It also gives $H_P\sim uh$ by the norm packing bound. In fact
~~~math
                D\sim\frac{1-e^{-1}}{2u}\frac{\ln Y}n
                 \qquad\text{if also } E=o(h).                        \tag{11}
~~~
Indeed $R(h)=(1-e^{-1})(1+h/2)+O(h^2)$ by summing the geometric progression in its definition, and $0\le V-R(h)\le E$.

There is exact recovery through many more depths than $J$ when $E\ln n\to0$. For any integers $w\ge2$, $B,t\ge1$ satisfying
~~~math
                  w H_P+d(\ln B+t\ln w)<\ln p,                         \tag{12}
~~~
every nonzero integer polynomial $Z$ of degree below $w$ with coefficients of magnitude at most $B$ satisfies
~~~math
      \min\{t,\mathop{\mathrm{ord}}_{T=x}\overline Z\}
                   =\min\{t,\mathop{\mathrm{ord}}_P Z\} .
~~~
Use infinite order for the zero reduction. Indeed $P(x)=0\bmod p$ gives one inequality. If the modular order were higher and $k=\mathop{\mathrm{ord}}_P Z<t$, the $k$-th Hasse derivative of $Z$ would vanish at $x$ after reduction and be nonzero at each complex root of $P$. Its coefficient one-norm is at most $Bw^{k+1}$. Its resultant with $P$ would be a nonzero multiple of $p$ of log absolute value at most the left side of (12). This is impossible.

In particular with $w=n$ and $B=1$ one can take $t/J\to\infty$, since $H_P\to0$ and $dJ\ln n/n\ll E\ln n\to0$. This applies simultaneously to all binary differences on all masks at that pair.

For the first $t$ Hasse readings, including the ordinary value, let $S_t$ be **any** Rényi entropy of order in $[0,\infty]$ under the uniform binary law. This includes log support and negative log peak. When $E\ln n\to0$ we have
~~~math
          \frac{J S_t}{nt}\longrightarrow u
                  \qquad\text{whenever }\quad t(h+E\ln n)\to0.        \tag{13}
~~~
Indeed (12) transfers the partition to reduction modulo $P^t$. Since $tH_P\to0$, the [binary peak bound for a repeated factor](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) gives $S_t\ge(1-o(1))ntH_P$. For the other direction the $n-dt$ shifts of $P^t$ have log volume at most $ntH_P+O(dt^2\ln n)$ by the [confluent determinant argument](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial). The [projected cube proof](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) adds at most $dt\ln2+\frac12\ln\binom n{dt}$ to this log volume to bound log support. Indeed the sum of the absolute projected maximal minors is at most $\binom n{dt}^{1/2}$ by Cauchy–Schwarz. Now $dt^2\ln n=o(nth)$ by (8), proving (13).

## Which bit lengths are regular

There is a set $\mathcal E$ of integers $j\ge2$ such that
~~~math
                    \sum_{j\in\mathcal E}\frac1{j\ln j}<\infty .
~~~
If uniform growth fails, (3), (11) and the conclusions following (12) hold for **every** minimizing pair at **every** bit length $2^j\le n<2^{j+1}$ with $j\notin\mathcal E$, as $j\to\infty$. In fact $uh\sim H_{n-1}$ on these scales.

To see this, put $a_j=H_{2^j}$ and $l_j=\lceil C\ln j\rceil$ with $C$ a sufficiently large absolute constant. For large $j$ the entire range of $n$ has
~~~math
      H_{m_n}-H_{n-1}\le a_{j-l_j}-a_{j+1}=U_j,\qquad
      \ln(H_{m_n}/H_{n-1})\le \ln(a_{j-l_j}/a_{j+1})=W_j.
~~~
By monotonicity and telescoping,
~~~math
      \sum_{j\ {\rm large}}\frac{U_j}{\ln j}<\infty,
      \qquad \sum_{j\le N,\ j\ {\rm large}} W_j\ll(\ln N)^2 .
~~~
In the first sum each drop $a_k-a_{k+1}$ occurs $O(\ln k)$ times with weights $O(1/\ln k)$. In the second each logarithmic drop occurs $O(\ln N)$ times and $\ln(1/a_{N+1})=O(\ln N)$ by the degree bound. Thus $\sum W_j/(j\ln j)<\infty$ by summing in doubled intervals. Outside a set of the stated finite weight, $jU_j+W_j\to0$. Indeed discard a sufficiently late tail of the indices with $jU_j+W_j>1/k$ for each positive integer $k$, at weight cost at most $2^{-k}$.

For every minimizing pair, (4) and (7) give
~~~math
       0\le E\ll H_{m_n}-H_{n-1}+(\ln n)^{-3}.
~~~
Thus $E\ln n\to0$ by the bound on $U_j$, and $E=o(H)$ by the bound on $W_j$ and the degree lower bound. The conclusions follow from (8)–(13) and $0\le uh-H\ll E$.

## An identity for the individual increases

Write $q_i=b_{i+1}-b_i$ for $0\le i<J$, $m=\lfloor1/h\rfloor$, and put
~~~math
       S(h)=m h^2+(1-mh)^2,\qquad
       W=\sum_{i\ge1}\big(b_i-\min(ih,1)\big).
~~~
The following identity has only nonnegative terms on the two outer sides.
~~~math
 \boxed{\displaystyle
   \sum_{i\lt J}q_i^2+2\sum_{i\lt J}q_i(b_i-ih)
            =1-2h g'(1)=S(h)+2h W .}                                  \tag{14}
~~~
Indeed $2\sum q_i b_i=1-\sum q_i^2$ by telescoping the squares of $b_i$. Also $g'(1)=\sum_{i\ge1}(1-b_i)$. Substituting $\min(ih,1)$ for $b_i$ gives increments $h$ repeated $m$ times and a final $1-mh$, proving the last equality.

By (5), $hW/\mathrm e\le V-R(h)\le hW$. Since $S(h)\le h$ and $J\le1+1/h$, (14) gives
~~~math
 \begin{aligned}
   \sup_{|z|\le1}\left|g(z)-\frac1J\sum_{i=0}^{J-1}z^i\right|^2
     &\le J\sum_{i\lt J}\left(q_i-\frac1J\right)^2
        =J\sum_{i\lt J}q_i^2-1
     \\ &\le h+2\mathrm e(1+h)\frac{V-R(h)}h .
 \end{aligned}                                                         \tag{15}
~~~
The first inequality is Cauchy–Schwarz. Thus if uniform growth fails, **every minimizing pair on the regular scales** satisfies $J\sum q_i^2\to1$ and the whole polynomial approaches the equally weighted geometric sum uniformly on the closed unit disk. In particular the bound reaches all Fourier angles.

There is a version without any exceptional scales. At each bit length take the minimum of $h+W$ over the same pairs. Then
~~~math
             \lim_{n\to\infty}\min_{p,x}(h+W)=H_*/u .                  \tag{16}
~~~
The lower bound is $h\ge H_{n-1}/u$. In the construction for (7), $a\le h\le b_1\le a+O(m_n\ln n/n)$. Because $B_i(h)\ge B_i(a)$, the unweighted sum of the errors in that construction gives
~~~math
          0\le W\ll\frac{m_n\ln n}{n H_{m_n}^3}
                   \ll(\ln\ln n)^{-9}.
~~~
This gives (16). Under failure of growth, every pair minimizing $h+W$ therefore satisfies the convergence in (15) at **every** sufficiently large bit length in the limit. In this version both the statistic and the sufficient lower bound are expressible by comparing rational linear combinations of logarithms of integers, since $h$ and $W$ have the same denominator $n\ln4$ up to integer factors.

The missing estimate is an absolute positive lower bound on $V_n-(1-1/\mathrm e)$ along some unbounded sequence. The strict finite inequality alone allows convergence to zero.
