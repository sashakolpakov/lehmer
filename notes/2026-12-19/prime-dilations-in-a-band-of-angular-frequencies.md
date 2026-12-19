# Prime dilations in a band of angular frequencies

The [joint determinant bound at prime ratios](a-quadratic-angular-bound-at-distinct-prime-ratios.md) forces a large interaction between different powers. Here we localize it to a dyadic band in which **every sampled frequency is distinct**. Near the usual degree bound, a positive fraction of the original angular energy must see a prime average with the opposite sign and an amplification of at least a constant times $\sqrt{\ln\ln d}$ over the quadratic mean divided by the square root of the number of primes.

A uniform bound on a normalized matrix norm on just the bands with large indices prime to all the selected primes would improve the usual lower bound on log Mahler measure by a factor $\ln\ln d$. A second version gives an exponent-two criterion. We prove the localization and the quantitative implications. The required uniform norm bound remains open.

## The matrices and the gain in the degree bound

Let $\alpha$ be a nontorsion algebraic unit of sufficiently large degree $d$, with no torsion quotients between distinct conjugates. This includes [all the strict degree records](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#every-degree-is-a-strict-record). Write

~~~math
     H=\ln M(\alpha),\quad J=\ln d,\quad L=\ln J,\qquad
     K=2^{\lfloor\log_2 d\rfloor}.
~~~

For every conjugate $z$ let $x_z=z$ when $|z|\le1$ and $x_z=1/\bar z$ otherwise. Use the real moments $s_m=\sum_z x_z^m$. For any integer $X$ in the range

~~~math
                     J^2/L\le X\le J^3
~~~

take all the primes $\mathcal P$ in $[X,4X]$ and put $b=|\mathcal P|\asymp X/L$ by the [elementary prime estimate](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides).

Factor each $1\le n\lt K$ uniquely as $n=g m$, where all prime factors of $g$ are in $\mathcal P$ and none of $m$ are. Form the nonempty bands $I$ by fixing $g$ and requiring $V\le m\lt 2V$ for a power of two $V\ge1$. Within each band, all indices $pn$ with $p\in\mathcal P$ and $n\in I$ are distinct. Indeed their parts supported on $\mathcal P$ are $pg$, determining $p$. Call a band **regular** when $g=1$ and $V\ge Y=XJ/L^2$. Such a band has $\gg V$ rows, since the excluded multiples account for at most $2V\sum_{p\in\mathcal P}1/p\ll V/L$.

On any band put

~~~math
    A_I=\left(\frac{s_{pn}}{\sqrt{dn}}\right)_{n\in I,\ p\in\mathcal P},
    \quad W_I=\sum_{n\in I}\frac1n+\frac{\|A_I\|_{\rm F}^2}{b},
    \quad R_I=\frac{\|A_I{\bf 1}/\sqrt b\|_2^2}{W_I}.
~~~

Here $`\|\cdot\|_{\rm F}`$ is the Frobenius norm and $\mathbf 1$ is the vector of ones. Thus $R_I$ uses one prescribed unit vector, and $`R_I\le\|A_I\|_{\rm op}^2/W_I`$. Let

~~~math
   R(X)=\max\{1,\ \max_{I\ {\rm regular}} R_I\},\qquad
   R'(X)=\max\{R(X),\ L^{-1}\max_{I\ {\rm not\ regular}}R_I\}.
~~~

Define $R_0$ as the maximum of $R(X)$ for $J^2/L\le X\le J^2$, and $R_1$ as the maximum of $R'(X)$ throughout $J^2/L\le X\le J^3$.

**Theorem 1.** With absolute constants,

~~~math
     \boxed{\displaystyle
          H\gg \max\left\{\frac{L^3}{J^3},\,
                       \frac{L^4}{J^3 R_0},\,
                       \frac{L^2}{J^2 R_1}\right\}.}                  \tag{1}
~~~

In particular $R_0=o(L)$ suffices for an unbounded gain over the first term. An upper bound on the larger operator norm ratio also suffices. On regular bands a factor $L$ gain follows from

~~~math
       \|A_I\|_{\rm op}^2 \ll 1+\|A_I\|_{\rm F}^2/b .
~~~

Indeed $\sum_{n\in I}1/n\asymp1$ on these bands. No estimate at all is needed on the other bands for this implication. For the last term in (1) it suffices to use the prescribed direction on every band, with a factor $L$ of additional tolerance on the others.

## Opposite signs at many individual centers

Suppose $H\le C_0(L/J)^3$ with $C_0$ fixed. There is a constant $c_0>0$ depending only on $C_0$ such that at $X=\lfloor c_0 J^2\rfloor$ we have $R(X)\gg_{C_0} L$. The following is a pointwise version of the obstruction.

**Theorem 2.** For any $1\le h\le L$ integral, partition $\mathcal P$ into $h$ groups of sizes differing by at most one. There is a set $\mathcal N$ of centers from regular bands with $s_n\ne0$ and

~~~math
                  \sum_{n\in\mathcal N}\frac{|s_n|^2}{dn}
                         \gg_{C_0} J .                               \tag{2}
~~~

For each $n\in\mathcal N$ at least $c h$ of the groups $\mathcal Q$ simultaneously satisfy, writing $q=|\mathcal Q|$,

~~~math
   \boxed{\begin{aligned}
        c\frac LJ &\le -\frac{\sum_{p\in\mathcal Q}s_{pn}}{q s_n}
                        \le C\frac LJ ,
        \\ \frac1q\sum_{p\in\mathcal Q}|s_{pn}|^2
                      &\le C |s_n|^2 .
   \end{aligned}}                                                     \tag{3}
~~~

Here $c,C>0$ depend only on $C_0$. In particular on each such group,

~~~math
        -\mathop{\mathrm{sgn}}(s_n)
         \frac{\sum_{p\in\mathcal Q}s_{pn}}
                   {(\sum_{p\in\mathcal Q}|s_{pn}|^2)^{1/2}}
                                  \gg_{C_0}\sqrt{L/h}.                \tag{4}
~~~

For $h=1$ this gives amplification at least a constant times $\sqrt L$. For $h=\lfloor\sqrt L\rfloor$ one obtains at least a constant times $L^{1/4}$ on at least order $\sqrt L$ disjoint groups at the same center. All the indices $pn$ over all these centers and groups are distinct, since the centers are prime to every active prime.

## Angular tests at two cutoffs

In the proof suppose $X H\le L/32$. At the end we choose $X$ or obtain the claimed lower bound on $H$ directly. Write

~~~math
      a_n=\frac{s_n}{\sqrt{dn}},\qquad v_i(n)=\frac{s_{in}}{\sqrt{dn}}.
~~~

Use the weights $w_n(T)$ in the [finite Fourier minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients), with zero above or at $T$. They lie in $[0,1]$ and are at least $1/8$ through $T/2$. Put $T=\lceil d J^6\rceil$ for the long cutoff. Denote the Ramanujan sum over reduced numerators of denominator $r$ by $c_r(n)$, including $c_1(n)=1$.

For all positive integers $i,j$ we have

~~~math
  \sum_n w_n(T)c_r(n)v_i(n)v_j(n)
      \le C J\,{\bf 1}_{i=j}{\bf 1}_{r=1}
                 +\phi(r)\left((i+j)H+\frac{d\ln2}{T}\right).          \tag{5}
~~~

For $i=j$ and $r=1$ this is the [discriminant upper estimate (3)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) for the minimal polynomial $P_i$ of $\alpha^i$, since $P_i$ has degree $d$ and log measure $iH$. In other cases apply the minorant to the differences $z^i-\zeta w^j$ over all ordered pairs of conjugates and primitive $`r`$th roots of unity. These differences do not vanish by the distinct heights for $i\ne j$ and by the torsion condition otherwise. Their product is an integer. Summing the folded distance inequality as in [the rotated pairing bound (4)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices) gives (5), with the additional minorant cost $d\ln2/T$ per twist.

At the short cutoff $K$ retain the resultant in the comparison of $P_1$ and $P_p$. Frobenius gives $P_p\equiv P_1\bmod p$, so their nonzero resultant is divisible by $p^d$. Thus for every $p\in\mathcal P$,

~~~math
       \sum_{n\lt K}w_n(K)a_n v_p(n)
             \le (1+p)H+d\ln2/K-\ln p\le -L                         \tag{6}
~~~

for sufficiently large $d$, since $\ln X\ge(2-o(1))L$. At the long cutoff, (5) with $r=1$ gives for every subset $\mathcal Q\subseteq\mathcal P$ of size $q$,

~~~math
  \sum_{n\lt K}\left|\sum_{p\in\mathcal Q}v_p(n)\right|^2
              \ll q J + q^2 X H.                                    \tag{7}
~~~

Indeed $w_n(T)\ge 1/8$ on the whole range in (7), and $q^2d/T\le 4qJ^{-3}$ by $q\le4J^3$. In particular $\sum_{n\lt K}|v_p(n)|^2\ll J$ and $\sum_{n\lt K}|a_n|^2\ll J$, the latter directly by (5). Hence

~~~math
                          \sum_I W_I\ll J.                            \tag{8}
~~~

## The loss on omitted centers

Write $\mathcal B$ for the union of bands that are not regular. We prove

~~~math
                      \sum_{n\in\mathcal B}|a_n|^2\ll J/L .          \tag{9}
~~~

The centers divisible by a prime of $\mathcal P$ cost at most
$\sum_{p\in\mathcal P} p^{-1}\sum_{m\lt K/p}|v_p(m)|^2\ll J/L$ by (7). It remains to treat $n\lt2Y$.

For $M\ge1$ and $B\ge1$ use the following first-coordinate estimate,

~~~math
     \sum_{i\le M}\frac{|s_i|^2}{d}
          \ll\frac{J+(H+J^{-6}) M^2 B^2}{\ln(2B)}.                   \tag{10}
~~~

To see (10), use vectors with coordinates $\sqrt{w_n(T)}c_r(n)v_i(n)$ for $i\le M$, $r\le B$. As in the [first-coordinate calculation](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#keeping-the-first-coordinate), $c_r c_s$ is a nonnegative integral combination of Ramanujan sums with coefficient $`\phi(r){\bf 1}_{r=s}`$ on $c_1$, and value $\phi(r)\phi(s)$ at zero. Apply (5) to the squared norm of a combination with nonnegative weights $u_{i,r}$. It is at most

~~~math
       C\big(J+(H+J^{-6})M^2 B^2\big)\sum_{i,r}\phi(r)u_{i,r}^2
~~~

by weighted Cauchy–Schwarz and $\sum_{r\le B}\phi(r)\le B^2$. Splitting positive and negative parts gives the same bound up to a factor two for arbitrary real weights. Keeping the coordinate $n=1$ and taking the squared dual norm gives (10), since $w_1(T)\ge1/8$ and

~~~math
       \sum_{r\le B}\frac{c_r(1)^2}{\phi(r)}
        =\sum_{r\le B}\frac{\mu(r)^2}{\phi(r)}\gg\ln(2B).
~~~

Here $\mu$ is the Möbius function. The last bound follows from the positive lower density of squarefree integers, for instance by removing multiples of all squares $j^2$ with $j\ge2$.

Apply (10) with $M=B=\lfloor J^{1/8}\rfloor$ to bound even the unweighted first block by $O(J/L)$. Use $B=1$ and dyadic summation on the rest through $2Y$, including the weights $1/i$. The additional cost is

~~~math
         O\big(J^{7/8}+(H+J^{-6})Y\big)=O(J/L),
~~~

since $Y=XJ/L^2$, $X\le J^3$ and $XH\le L/32$. This proves (9).

In applications with $XH\le L^3/J$ and $X\le J^2$ the same calculation gives (9) even with $Y=XJ^2/L^4$, since $(H+J^{-6})Y\ll J/L$. Hence the $R_0$ bound in (1) and Theorem 2 below hold also with this larger lower cutoff for regular bands. The proof only uses (9) in that range for those two conclusions, choosing $c_3\le1$.

## Turning localization into a lower bound on the measure

Summing (6) over $\mathcal P$ and applying Cauchy–Schwarz with (7) gives

~~~math
                   b^2 L^2\ll J(bJ+b^2 XH).                          \tag{11}
~~~

At $X=\lceil C_1 J^2/L\rceil$ with $C_1$ a sufficiently large absolute constant, $b\asymp X/L$ allows absorption of $bJ^2$. Thus $H\ge c_1 L^3/J^3$ for an absolute $c_1>0$. This is immediate also if $XH>L/32$ at that choice.

For the third term of (1) sum (6) again and split the centers into the two types of band. By definition and (8), the sum of the squares of $\sum_{p\in\mathcal P}v_p(n)$ is at most $C b J R'(X)$ on regular bands and at most $C b J L R'(X)$ on the other bands. Using (9) on the latter gives

~~~math
                 b L\ll J\sqrt{b R'(X)},\qquad
                 R'(X)\gg X L/J^2.                                   \tag{12}
~~~

Take $X=\lfloor c_2 L/H\rfloor$ with $c_2\le1/32$ fixed. This is at most $J^3$ by the first bound. If it is below $J^2/L$ we already have $H\gg L^2/J^2$. Otherwise (12) proves the third term.

To use only regular bands, bound the contribution from $\mathcal B$ in the sum of (6) by (7) and (9). We get

~~~math
 bL\ll J\sqrt{b R(X)}
         +\sqrt{(J/L)(bJ+b^2 XH)}.                                    \tag{13}
~~~

Whenever $XH\le c_3 L^3/J$ with $c_3$ sufficiently small, the second term, including its constant, is at most $bL/2$. Indeed its squared ratio to $(bL)^2$ is $O(J^2/(bL^3)+J XH/L^3)=O(1/L+c_3)$. This gives $R(X)\gg X L/J^2$ in this range. Now take

~~~math
                  X=\left\lfloor\frac{c_3 L^3}{J H}\right\rfloor ,
~~~

reducing $c_3$ below $c_1$ so that $X\le J^2$. If $X\lt J^2/L$ then $H\gg L^4/J^3$. Otherwise $R_0\gg L^4/(J^3 H)$. This completes (1).

### An average in place of the operator bound

Let $\lambda(I)=\sum_{n\in I}|a_n|^2$. In (1) the maxima over bands defining $R(X),R'(X)$ can also be replaced respectively by

~~~math
     1+\frac1J\sum_{I\ {\rm regular}}\lambda(I)R_I,\qquad
     1+\frac1J\sum_I\lambda(I)R_I .
~~~

Indeed the absolute contribution of a collection of bands to the summed left side in (6) is at most

~~~math
       \sqrt b\sum_I \sqrt{\lambda(I)R_I W_I}
              \ll\sqrt{bJ\sum_I\lambda(I)R_I}
~~~

by (8). Use all bands for (12) and just the regular ones for the first term of (13). This version allows any subset of the tested $X$ with $XH>L/32$ to be dropped from the corresponding outer maxima, retaining the baseline one. Equations (8) and (9) then give the stated control by the original maxima on all remaining $X$.

## Retaining a positive fraction of the angular energy

Assume $H\le C_0(L/J)^3$. Take $X=\lfloor c_0 J^2\rfloor$ with $c_0$ small enough that $c_0 C_0\le c_3$. Equation (13) gives $R(X)\gg_{C_0}L$. In fact for some $\epsilon>0$ depending only on $C_0$,

~~~math
        \sum_{\substack{I\ {\rm regular}\\ R_I\ge\epsilon L}}
                          \lambda(I)\gg_{C_0} J .
~~~

Indeed the other regular bands contribute at most $O(J\sqrt{b\epsilon L})$ by the average estimate. For small enough $\epsilon$ this is below $bL/4$. The omitted centers cost at most $bL/2$ by the proof of (13). Apply Cauchy–Schwarz and (7) to the bands left over. Their mass is at least a constant times $b^2 L^2/(bJ+b^2 XH)\gg_{C_0}J$. Thus even convergence of $R_I/L$ to zero in the measure $\lambda(I)/J$ on regular bands, at every fixed scale $X=\lfloor c_0 J^2\rfloor$ with $0\lt c_0\le1$, would exclude this regime.

For a group $\mathcal Q$ as in Theorem 2 we have $q\asymp c_0 J^2/(L h)$. The cost of centers in $\mathcal B$ in the sum of (6) over this group, divided by $q L$, is at most

~~~math
        C\left(\frac{J^2}{q L^3}+\frac{J XH}{L^3}\right)^{1/2}
        \le C'\left(\frac{1}{c_0 L}+c_0 C_0\right)^{1/2}
~~~

by (7), (9) and $h\le L$. Choose $c_0$ sufficiently small and then $d$ sufficiently large so this is below $1/2$.

On regular centers with $s_n\ne0$ write

~~~math
    D_n=-\frac{\sum_{p\in\mathcal Q}s_{pn}}{q s_n},\qquad
    E_n=\frac{\sum_{p\in\mathcal Q}|s_{pn}|^2}{q |s_n|^2},
                      \qquad \lambda_n=|a_n|^2 .
~~~

The retained part of (6) and the estimates (5), (7) give

~~~math
 \begin{aligned}
    \sum_n w_n(K)\lambda_n D_n &\ge L/2,\qquad
    \sum_n \lambda_n\ll J,\qquad \sum_n\lambda_n E_n\ll J,
    \\ \sum_n\lambda_n D_n^2
             &\ll J/q+XH\ll_{C_0} L^2/J .
 \end{aligned}                                                       \tag{14}
~~~

The first sum loses at most $O(\epsilon L)$ by dropping $D_n\lt\epsilon L/J$. It loses at most $O_{C_0}(L/M)$ by dropping $D_n>M L/J$ by the last estimate. Dropping $E_n>M$ costs at most $O_{C_0}(L/\sqrt M)$ by Markov's inequality and Cauchy–Schwarz. Thus for sufficiently small $\epsilon$ and sufficiently large $M$, the centers satisfying (3) retain at least $L/4$ in that sum. Since $D_n\le M L/J$ there, their total $\lambda_n$ is at least $J/(4M)$.

Count incidences between these centers and the $h$ groups with weights $\lambda_n$. The total is at least $hJ/(4M)$ and the weight of all centers is $O(J)$. Removing centers belonging to fewer than $c h$ groups leaves at least half the incidence weight for sufficiently small $c$. This proves (2) and (3) on one common set of centers. Finally (4) follows by dividing the lower bound on $D_n$ by $\sqrt{E_n/q}$.

The estimates require simultaneous alignment on distinct frequencies even after all multiples of the active primes have been removed. They do not rule out such alignment for the conjugates of an algebraic unit.
