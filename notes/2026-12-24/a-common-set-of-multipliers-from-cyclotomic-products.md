# A common set of multipliers from cyclotomic products

## One choice working in both directions at every shift

Use the [retained near-minimizers and notation for the two intersections](counting-lists-by-the-loss-in-two-intersections.md#a-bound-at-every-intersection-size). In particular the ordinary binary sums at $x$ are $`A=A_n`$, and

~~~math
 S=\ln|A|,\quad s=S/n\to0,\quad L=\ln(1/s),\quad
 B=2\ln|A_{n/2}|-S,\qquad
 D_h=((A-A)\cap x^{-h}(A-A))\setminus\{0\},\quad b_h=\ln|D_h|.
~~~

Let $d$ be the degree of the retained lift. Write $D=d+3a$ using the extra degree $a$ of the [simultaneous progression estimate (8)](long-progressions-in-many-directions-in-the-original-binary-sums.md#what-survives-a-full-word-of-shifts). Together with the [retained degree bounds](counting-lists-by-the-loss-in-two-intersections.md#separating-the-two-costs) this gives

~~~math
           d\le D\ll B s^{1/3}/L,\qquad \ln d\gg s^{-1/3}L .
~~~

**Theorem.** There are absolute $c,C>0$ and $`M_0`$ with the following property. Choose an integer $`M\ge M_0`$ with $2M^2\le d$ and $CD\sqrt M\le B/2$. There is one set $E$ of nonzero multipliers in the prime field with

~~~math
                          \ln|E|\ge\ln d+cM .                         \tag{1}
~~~

For every $0\le h\le n$ there are sets $`U_h,V_h\subseteq D_h`$ such that

~~~math
 \boxed{\begin{aligned}
    E U_h&\subseteq D_h, & E^{-1} V_h&\subseteq D_h,
    \\ \ln\min(|U_h|,|V_h|)&\ge b_h-CD\sqrt M-o(B).
 \end{aligned}}                                                       \tag{2}
~~~

Here products are setwise and $E^{-1}$ takes individual inverses. The error is uniform. Thus **every** ordered list of $k$ draws from $E$ passes the forward and inverse tests at **any** shifts $h,g$, with

~~~math
       \ln N_k(T;h,g)\ge k\ln|E|,\qquad T=2CD\sqrt M+o(B).           \tag{3}
~~~

In particular for any fixed $`0<\epsilon<1`$ one can take $T=\epsilon B$ and

~~~math
                 \ln|E|\ge\ln d+c'\epsilon^2 s^{-2/3}L^2
~~~

with an absolute $c'>0$ for sufficiently late indices. Take $M$ the integer part of a sufficiently small absolute constant times $\epsilon^2 s^{-2/3} L^2$. At the [leading rate](long-progressions-in-many-directions-in-the-original-binary-sums.md#ruling-out-a-last-nonzero-direction) $s\sim(9/4)(\ln\ln n/\ln n)^3$, this gives $`\ln|E|\gg\epsilon^2\ln^2 n`$. The log size furnished here is still much smaller than $B$. It does not yield a uniform positive rate from the two-intersection criterion.

## A polynomial construction

For $`J\subseteq\{1,\ldots,M\}`$ put

~~~math
                   f_J(T)=\prod_{j\in J}(1-T^j).
~~~

We prove the following lemma independently of the prime group. For every sufficiently large $M$ there is a fixed set $`I\subseteq\{1,\ldots,M\}`$ with at least $`\exp(c_0M)`$ subsets $J\subseteq I$ satisfying

~~~math
       \max\big(\|f_J\|_1,\|f_{I\setminus J}\|_1,\|f_I\|_1\big)
                       \le \exp(C_0\sqrt M),                          \tag{4}
~~~

where the norm sums absolute coefficients. All pairs have the same product $`f_I`$.

Set $r=\exp(-1/M^2)$, $e(t)=\exp(2\pi\mathrm i t)$ and

~~~math
                    g_j(t)=\ln|1-r^j e(jt)|.
~~~

The key assertion is that on **every** subset $`A'\subseteq\{1,\ldots,M\}`$ there are signs $`\eta_j`$ such that

~~~math
      \left|\sum_{j\in A'}\eta_j\right|
        +\sup_t\left|\sum_{j\in A'}\eta_j g_j(t)\right|
                        \le C_1\sqrt M .                               \tag{5}
~~~

For $`|A'|\ge M/3`$ at least $`\exp(c_1M)`$ signings work.

To deduce (4) first give index $j$ the weight $`w_j=1-j/(M+1)`$. On $`|z|=1`$ the modulus of $`\prod_j(1-z^j)^{M+1-j}`$ is the Vandermonde modulus of $1,z,\ldots,z^M$. It is at most $(M+1)^{(M+1)/2}$ by Hadamard's inequality. By the maximum modulus principle,

~~~math
                  \sum_j w_j g_j(t)\le\tfrac12\ln(M+1).
~~~

Round the weights to indicators of $I$ with error $O(\sqrt M)$ in this sum uniformly in $t$ and in their total mass. Indeed truncate the weights to multiples of $2^{-b}\le M^{-2}$, at cost $O(M2^{-b}\ln M)$ since $`|g_j|\ll\ln M`$. At each successive denominator $2^i$, from $i=b$ down to $1$, change the entries with odd numerator by $2^{-i}$ times the signs from (5) on that subset. All weights stay in $[0,1]$ and the total cost is at most $`C_1\sqrt M\sum_{i\ge1}2^{-i}`$.

Now $`|I|=M/2+O(\sqrt M)`$ and $`\sum_{j\in I}g_j(t)\le O(\sqrt M)`$. Color $I$ by (5), taking $J$ to be the positive class. Each of the two class sums is at most $O(\sqrt M)$ uniformly. This bounds the three polynomial moduli on $`|z|=r`$ by $\exp(O(\sqrt M))$. Their degrees are at most $M(M+1)/2\le M^2$. By Cauchy's formula each coefficient costs at most another factor $r^{-M^2}=\mathrm e$, so summing them proves (4).

## A fourth moment for the frequency blocks

We give the proof of (5). Use dyadic $K=1,2,4,\ldots$ with $`K<M^3`$, splitting the logarithm into blocks

~~~math
         p_{j,K}(t)=-\sum_{K\le l<2K}\frac{r^{jl}}{l}\cos(2\pi jlt).
~~~

The omitted tail in each $`g_j`$ is at most $`\sum_{l\ge M^3}e^{-l/M^2}/l\ll e^{-M}`$. Use the grid $`\mathcal T_K`$ of $16MK$ equidistant points in $[0,1)$. Any linear combination of these blocks at fixed $K$ has supremum norm at most three times its maximum modulus on the grid. Indeed its degree is below $b=2MK$. Interpolate by averaging the grid values against translates of $`2F_{2b}-F_b`$, where

~~~math
                   F_l(t)=l^{-1}\left|\sum_{a=0}^{l-1} e(at)\right|^2 .
~~~

The coefficient of the kernel is one at every required frequency and no alias is possible since the grid has more than $3b$ points. Each $`F_l`$ in the kernel is nonnegative with grid average one even after translation, giving the bound.

For $`m=|A'|`$ define $`V_K(t)=\sum_{j\in A'}p_{j,K}(t)^2`$. We claim

~~~math
          \sum_{t\in\mathcal T_K}V_K(t)^2
                 \ll M m^2/K+M^2\ln(2M).                            \tag{6}
~~~

The Fourier coefficients of $`p_{j,K}^2`$ are $O(1/K)$, by convolution of coefficients of size at most $1/K$ and bounded one-norm. They are supported on multiples of $j$ of modulus below $4Kj$. In the grid average of $`p_{i,K}^2 p_{j,K}^2`$ opposite frequencies must match exactly. The number of matches is at most $1+8K\gcd(i,j)/\max(i,j)$. Also

~~~math
     \sum_{i,j\le M}\frac{\gcd(i,j)}{\max(i,j)}
        \le 2\sum_{j\le M}\sum_{a\mid j}1\ll M\ln(2M),
~~~

by bounding $\gcd(i,j)$ by the sum of its positive divisors and summing first over $i\le j$. Multiplying the average bound by $16MK$ proves (6). In particular for $m\ge M^{3/4}$,

~~~math
         \sum_K K^{1/8}\sum_{t\in\mathcal T_K}V_K(t)^2
              \ll M m^2+M^{2+3/8}\ln(2M)\ll M m^2 .                 \tag{7}
~~~

## Coloring by matching rounded sums

For $m\ge M^{3/4}$ choose independent uniform signs $`\omega_j`$ on $A'$. Round each grid sum $`\sum_{j\in A'}\omega_j p_{j,K}(t)`$ to the nearest multiple of $`2\Delta_K`$, with

~~~math
                     \Delta_K=C_2(Mm)^{1/4}K^{-1/32}.
~~~

Also round the sum of signs using $`\Delta_1`$. For a signed sum of variance $V$ rounded at spacing $2\Delta$, the entropy of the resulting integer index is $O(V^2/\Delta^4)$. For $V=0$ this is immediate. Otherwise the probability of index $l\ne0$ is at most $2\exp(-l^2\Delta^2/(2V))$ by the exponential moment bound $\cosh u\le e^{u^2/2}$. Use $-p\ln p\ll\sqrt p$ for these indices and $`-p_0\ln p_0\le1-p_0`$ at zero. The estimate follows from $\exp(-l^2\Delta^2/(4V))\ll V^2/(l^4\Delta^4)$.

By (7) and entropy subadditivity the joint entropy is at most $`O(m/C_2^4)`$, including the extra row of ones. Take $`C_2`$ large enough that this is at most $0.05m\ln2$. Some class of identical rounded data therefore contains at least $2^{0.95m}$ signings. At least half the ordered pairs in this class differ in $m/4$ or more places for large $M$. Indeed a Hamming ball of radius $m/4$ contains at most $`(4/3^{3/4})^m<2^{0.82m}`$ signings by the binomial theorem.

For each such pair take half its difference. This assigns signs on at least a quarter of the active coordinates and leaves zero on the others. The discrepancy on every grid row is at most $`\Delta_K`$. Grid interpolation and summation over dyadic $K$ give total discrepancy $O((Mm)^{1/4})$ in (5) for this partial assignment, including the tail and the sum of signs.

Repeat on the unassigned coordinates until fewer than $M^{3/4}$ remain. The costs sum to $O(\sqrt M)$ since $m$ decreases geometrically. For the last $m$ coordinates one random signing has discrepancy $O(\sqrt{m\ln M})$ simultaneously over all $O(M^4)$ grid rows and the ones row by the same exponential moment bound, as $`|p_{j,K}|\le1`$. Summing over the blocks costs $O(M^{3/8}\ln^{3/2}M)=O(\sqrt M)$.

Finally, each first-step pair can be completed this way. A prescribed complete signing is compatible with at most $3^m$ ordered first-step pairs, since at each coordinate the pair may agree in either sign or differ in the prescribed direction. Hence at least $2^{1.9m-1}/3^m$ distinct completions exist. This proves the multiplicity in (5) and finishes the polynomial construction.

## Simultaneous witnesses

Return to the prime field. Take $t=\lfloor d/2\rfloor$, $`l=t+M(M+1)/2<d`$ for large $M$, and use the family in (4) to put

~~~math
               E=\{x^i f_J(x):0\le i\le t,\ J\text{ as in (4)}\}.
~~~

All polynomials here are distinct. The order at zero determines $i$ and the smallest differing index in two products gives different coefficients at that index. Their degrees are below $d$, so nonzero differences do not vanish at the lift $\alpha$. Their reductions also stay distinct and nonzero. Let $H\sim s$ be the log Mahler measure of $\alpha$. Then the log absolute norm of any nonzero difference, including a comparison to zero, is at most

~~~math
                    lH+d(\ln 2+C_0\sqrt M)=o(n)<\ln p .
~~~

Here $D\sqrt M=O(B)$, $B=o(S)$ and $S=ns$. The same applies to the nonzero polynomial $`T^t f_I`$. This gives (1).

Use the simultaneous signed-sum conclusion of the [full-shift bound (8)](long-progressions-in-many-directions-in-the-original-binary-sums.md#what-survives-a-full-word-of-shifts) at shift $h+l$ and cost $`Q=\lceil\exp(C_0\sqrt M)\rceil`$. With $\lambda=(S-B)/n$ it supplies a set of directions of log size at least

~~~math
             S-(h+l)\lambda-D\ln Q-o(B)
                           \ge b_h-CD\sqrt M-o(B).
~~~

Indeed $`b_h=S-hH+o(B)`$ by the [overlap estimate (6)](valuation-profiles-from-high-moments-of-sums.md#sizes-of-the-overlaps-and-of-their-repeated-sums), $n(\lambda-H)=o(B)$, and $l\lambda\ll ds=o(B)$. Since $`b_h\ge B-o(B)`$, the lower bound allows zero to be removed at negligible cost. Denote the remaining set by $`U_h`$. For every $`u\in U_h`$, every integral polynomial of degree at most $l$ and coefficient one-norm at most $Q$ gives a multiple of $u$ in both $A-A$ and $x^{-h}(A-A)$ on evaluation at $x$. In fact the common center allows both the polynomial and its shift by $h$ to be added to that center.

Take $`V_h=x^t f_I(x) U_h`$. The constant polynomial, $`T^t f_I`$ and $`T^i f_J`$ give $`U_h,V_h,E U_h\subseteq D_h`$. The identity

~~~math
             \frac{x^t f_I(x)}{x^i f_J(x)}
                        =x^{t-i}f_{I\setminus J}(x)
~~~

gives $`E^{-1}V_h\subseteq D_h`$. This proves (2) and (3).

## Many products and moving denominators

For any $h,g$, every element of $`U_h V_g`$ has at least $`|E|`$ ordered factorizations in $`D_h D_g`$, by sending $(u,v)$ to $(eu,e^{-1}v)$ for $e\in E$. By the [two-factor multiplicity bound (1)](valuation-profiles-from-high-moments-of-sums.md#products-at-different-shifts),

~~~math
      \ln|U_h V_g|\ge b_h+b_g-2CD\sqrt M
                           -O(s^{1/3}(b_h+b_g))-o(B).
~~~

At equal shifts one can vary both the numerator and denominator of a common scalar. For every $`u,v\in U_h`$ take the first multiplier to be $u/v$ and the other $k-1$ multipliers independently in $(u/v)E$. The two witnesses are $v$ and $`x^t f_I(x)u`$. The first entry recovers the ratio. By Cauchy–Schwarz,

~~~math
         |U_h/U_h|\ge |U_h|^2
                /\max_z\#\{(a,b)\in D_h^2:ab=z\},
~~~

since the number of equal ratios in $`U_h`$ equals the number of equal products by cross multiplication. Thus at the largest allowed loss,

~~~math
       \ln N_k(2b_h;h,h)\ge 2b_h+(k-1)\ln|E|
                            -2CD\sqrt M-O(s^{1/3}b_h)-o(B).
~~~

This combines a freely varying scalar with the independent choices from the same family of complementary factors.

## The coefficient cost for exponentially many subsets

The exponent $\sqrt M$ in (4) has the correct order for these factors. Fix $\eta>0$. If $`\|f_J\|_1\le e^R`$ for at least $e^{\eta M}$ different subsets of $`\{1,\ldots,M\}`$, then

~~~math
                             R\gg_\eta\sqrt M .                       \tag{8}
~~~

This holds without any condition on complementary products.

Use the same radius $r$ as in (5). For one such subset write $`g=\sum_{j\in J}g_j`$. Its mean on the circle is zero by the logarithmic series, and $g\le R$, so $`\int|g|\le 2R`$. We may take $R>0$, since a nonempty product has constant and leading coefficients of modulus one. Put

~~~math
                 b_l=\sum_{j\mid l}(j/l)\mathbf 1_J(j),
                           \qquad 1\le l\le M .
~~~

The Fourier coefficient of $g$ at $l$ is $`-r^l b_l/2`$. Smooth by $`G=F_{2M}*g`$ using the nonnegative kernel above. On the grid $\mathcal T$ of $8M$ equidistant points the average of $`|G|`$ is at most $2R$, by the grid average of every translate of $`F_{2M}`$. Since $G$ has degree below $2M$, its first $M$ coefficients are recovered exactly by grid averages. Thus

~~~math
       b=\frac1{8M}\sum_{t\in\mathcal T}G(t)v(t),\qquad
       v_l(t)=\frac{-2r^{-l}\cos(2\pi lt)}{1-l/(2M)} .
~~~

In particular $b/(2R)$ belongs to the convex hull of zero and the $16M$ signed vectors $\pm v(t)$, whose coordinates have modulus at most $4\mathrm e$. Sample $q$ independent vectors from such a convex representation. Their average times $2R$ has expected squared distance from $b$ at most $`C_3 R^2 M/q`$. For any fixed $\delta>0$ choose $`q=\lceil C_3 R^2/\delta^2\rceil`$. Some multiset of $q$ vectors therefore determines an approximation to $b$ within Euclidean distance $\delta\sqrt M$.

Möbius inversion gives $`\mathbf 1_J(l)=\sum_{j\mid l}\mu(l/j)(j/l)b_j`$. The absolute column sums in this inverse are at most $1+\ln(M/j)$, whose squares sum to $O(M)$ by integral comparison. Hence by Cauchy–Schwarz the inverse sends Euclidean error $\delta\sqrt M$ to one-norm error $O(\delta M)$. Two subsets choosing the same multiset differ in at most $`C_4\delta M`$ positions.

Choose $\delta$ small enough in terms of $\eta$ that a Hamming ball of this radius has at most $e^{\eta M/2}$ points. This follows from the binomial bound $`\sum_{j\le uM}\binom Mj\le \exp(M[-u\ln u-(1-u)\ln(1-u)])`$ for $`0<u<1/2`$. The number of possible multisets must then satisfy

~~~math
             e^{\eta M/2}\le\binom{16M+q}{q}
                    \le\big(\mathrm e(1+16M/q)\big)^q.
~~~

It follows that $`q\gg_\eta M`$, proving (8). Thus a better order of growth from a common family would require changing some part of the construction, such as the factors or the use of the coefficient one-norm to pay for all their shifts.
