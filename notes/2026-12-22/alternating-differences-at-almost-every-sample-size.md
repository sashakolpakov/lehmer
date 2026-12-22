# Alternating differences at almost every sample size

Take an $n$-bit prime $p$, an element $x$ of order at least $n$, and positions in $`F=\{0,\ldots,n-1\}`$. Write $`Y_A`$ for the number of distinct ordinary subset sums of the powers $x^i$ on $A$. Use $`\mathbb E_j`$ for the average over the $j$-subsets of $F$. Put

~~~math
       m=\lceil\log_2 Y_F\rceil,\qquad
       L=\ln\frac{2^m}{\mathbb E_m Y_A},\qquad
       U_s=\sum_{j=0}^s(-1)^{s-j}\binom sj\mathbb E_j Y_A.
~~~

Equivalently $`U_s`$ is the **mean** of $`\sum_{A\subseteq S}(-1)^{s-|A|}Y_A`$ over uniform $s$-sets $S$. The absolute value below is taken after averaging.

## A finite bound using only one positive average

Fix a nondegenerate compact interval $I\subset(3/2,2)$. Suppose $3m\le n$. For any fixed $c>0$ we have

~~~math
 \boxed{\displaystyle
   \#\left\{s:s/m\in I,\quad
              |U_s|\le e^{-cm}\,2^m\binom sm\right\}
                     \le C_{I,c}(1+L).}                             \tag{1}
~~~

Moreover,

~~~math
 \boxed{\displaystyle
   \#\{s:s/m,(s+1)/m\in I,\quad U_s U_{s+1}\ge0\}
                     \le C_I(1+L).}                                 \tag{2}
~~~

The scale $2^m\binom sm$ bounds $`|U_s|`$ up to a constant on $I$. The results hold for **any** list of elements of any abelian group with at least two distinct subset sums. No long-word or entropy estimates enter (1) or (2).

If uniform exponential growth fails, take the [inputs at every sufficiently large bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) with order greater than $p^{1/3}$. Then $m\to\infty$, $m/n\to0$ and $L=o(m)$ by the [random subset law (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement). Indeed the log count in bits at size $m$ is $m-o(m)$ in probability, which suffices for the mean count. Consequently throughout $`3m/2<s<2m`$, except at $o(m)$ integers,

~~~math
      |U_s|=2^m\binom sm\exp(o(m)),\qquad U_s U_{s+1}<0.             \tag{3}
~~~

Here and below one may exhaust the open interval by compact intervals and send $c$ to zero sufficiently slowly. The upper bound up to a constant on each compact interval gives the stated upper rate by the same diagonal choice.

### A sign test for uniform growth

For example take $I=[8/5,9/5]$. It suffices to show that **a positive fraction of the adjacent pairs fail to alternate in sign**. More precisely, it suffices to find $\gamma>0$ such that for infinitely many $n$, at every eligible input of order above $p^{1/3}$ with $m\le\min(n/3,\gamma n)$,

~~~math
            \#\{s:s/m,(s+1)/m\in I,\ U_s U_{s+1}\ge0\}\ge\gamma m .
~~~

A zero counts as a failure to alternate. By (2) this would force a linear loss in the positive average. The sign estimate is open. The same implication holds if the sign condition is replaced by the small absolute value in (1) with any fixed $c>0$.

Even a magnitude comparison suffices. By the [adjacent ratio estimate (7)](#the-ratio-on-adjacent-sizes) below, at most $O(1+L)$ pairs on $I=[8/5,9/5]$ satisfy

~~~math
                          |U_{s+1}|\le2|U_s|.
~~~

Indeed $(s+1)/(s+1-m)\ge9/4$ on these pairs and one can take $\varepsilon=1/10$ in (7). Proving this doubling bound on a positive fraction of pairs, with the same input restrictions, would therefore suffice as well.

## A binomial transform with a change of slope

Take an integer $m\ge1$, constants $a\ge1$, $`0<b\le1`$, $a>b$, and nonnegative numbers $`w_j`$ with

~~~math
               w_j\le\min(a^{j-m},b^{j-m})\qquad(0\le j\le n).
~~~

Suppose that for some $h\in[0,m/2]\cap\mathbb Z$ and $D\ge1$ we have $h\le D$ and $`w_{m-h}\ge e^{-D}`$. Let $I$ be a compact nondegenerate subinterval of

~~~math
                         1+1/a\lt t<1+1/b .
~~~

Assume $n\ge Rm$ for some fixed $R>\max I$. For $s/m\in I$ define

~~~math
             Q(s/m)=\frac{1}{\binom sm}
                     \sum_{j=0}^s (-1)^{j-m}\binom sj w_j.
~~~

We show that $`|Q|`$ is bounded above by a constant, at most $`O_c(D)`$ of these values have $`|Q|\le e^{-cm}`$, and at most $O(D)$ adjacent pairs satisfy $Q(s/m)Q((s+1)/m)\le0$. Implied constants can depend on $a,b,I,R$. Taking $a=2$, $b=1$, $`w_j=2^{-m}\mathbb E_j Y_A`$, $h=0$ and $D=1+L$ gives (1) and (2), since

~~~math
                 Q(s/m)=\frac{(-1)^{s-m}U_s}{2^m\binom sm}.
~~~

The reversal of the sign test comes from this last factor $(-1)^{s-m}$.

## Interpolating the sample size

Extend the values by

~~~math
              Q(z)=\sum_{j=0}^n(-1)^{j-m}w_j
                            \frac{\binom{mz}j}{\binom{mz}m}
~~~

using falling factorials. Terms with $j>s$ vanish at $z=s/m$ for $s\ge m$. These functions are holomorphic and uniformly bounded on a fixed complex neighborhood of $I$.

For the lower indices $`j<m`$, the downward step from $i$ to $i-1$ in the envelope has ratio $`i/(a|mz-i+1|)`$, bounded by $`1/(a(\Re z-1))<1`$ uniformly on a sufficiently small neighborhood. For $i\ge m$ the upward ratio is

~~~math
           \frac{b|mz-i|}{i+1}
               \le\frac{i}{i+1}
                   \left((1-m/i)b+(m/i)b|z-1|\right).
~~~

Choose the neighborhood so $`b|z-1|\le1-\delta`$ for a fixed $\delta>0$. Since $b\le1$, the product from $i=m$ up to $j-1$ is bounded by $(m/j)^{1+\delta m}$, using $`\sum_{i=m}^{j-1}1/i\ge\ln(j/m)`$. The sum over $j\ge m$ is bounded by $1+1/\delta$. This proves the claim, including $b=1$.

## A large value in each fixed subinterval

Let $J\subset I$ be any fixed nondegenerate closed subinterval. We prove

~~~math
                     \max_{t\in J}|Q(t)|\ge e^{-C_J D}               \tag{4}
~~~

when $m$ is sufficiently large and $`D\le c_J m`$ for some $`c_J>0`$. Larger $D$ already makes the desired counting estimates trivial.

Set $K=\lfloor Rm\rfloor$, and for $k\le K$ put $`P_k(z)=\sum_{j=0}^k\binom kj w_j z^j`$. Choose $`0<r_1<r_2<1`$ such that $`1+(R-1)[r_1,r_2]`$ is strictly inside $J$. For $`r_1\le r\le r_2`$ the majorants for

~~~math
                \frac{\binom Kj w_j r^j}{\binom Km r^m}
~~~

decrease geometrically on both sides of $j=m$, uniformly in $m$. Indeed the first upward ratio of the upper envelope is at most $br(K-m)/(m+1)$ and the first downward ratio at most $m/(ar(K-m+1))$. Both are at most $1-\delta'$ for some $\delta'>0$, and subsequent ratios decrease. The term $j=m-h$ gives a lower bound $e^{-CD}$ since $h\le m/2$, $h\le D$ and each downward step of the binomial factor times $r^j$ has ratio bounded below by a positive constant. Thus

~~~math
               e^{-CD}\le\frac{P_K(r)}{\binom Km r^m}\le C.
~~~

Apply the [opposite-ray bound (4)](from-positive-weights-to-parity-of-zero-sum-free-sets.md#transferring-a-logarithmic-bound-to-the-opposite-ray) on this interval. Its proof is unchanged with $`P_K(r_1 z)`$ and strip width $`\ln(r_2/r_1)`$ in place of $\ln2$. Since the sine weight has positive integral, some $`r\in[r_1,r_2]`$ satisfies

~~~math
                      \frac{|P_K(-r)|}{\binom Km r^m}\ge e^{-C'D}.
~~~

Now use independent retention with probability $r$,

~~~math
        P_K(-r)=\sum_{s=0}^K\binom Ks r^s(1-r)^{K-s} P_s(-1).        \tag{5}
~~~

Inside $s/m\in J$, the normalized absolute contribution is at most $`\max_J|Q|`$, since $\mathbb E\binom sm=\binom Km r^m$ for $s$ binomial with parameters $K,r$.

Outside $J$ replace $`P_s(-1)`$ by its absolute majorant $`P_s(1)`$. After interchanging sums, each normalized term indexed by $j$ is

~~~math
   \frac{\binom Kj w_j r^j}{\binom Km r^m}
          \Pr\left\{\frac{j+\mathrm{Bin}(K-j,r)}m\notin J\right\}.
~~~

If $`|j-m|>\varepsilon m`$ the geometric bound makes their total exponentially small in $m$. For sufficiently small fixed $\varepsilon$ the remaining probabilities are exponentially small by binomial concentration, since the centers stay strictly inside $J$. This estimates even the terms $`s<m`$ without dividing by $\binom sm$. The total outside is at most $e^{-c'm}$ for some $c'>0$ and all large $m$. Taking $`c_J`$ sufficiently small proves (4).

## Passing from a real interval to its integer samples

Partition $I$ into finitely many closed subintervals $J$ with disjoint interiors. Take them short enough that for each $J$ of length $\ell$ the closed disk of radius $4\ell$ about its midpoint lies in the neighborhood above. We may assume $m$ is large and $`D\le c_J m`$ for each of them.

For $N$ distinct real nodes in $J$, interpolation of $Q$ at those nodes by a polynomial of degree less than $N$ gives an error bounded on $J$ by $C 2^{-N}$. Indeed by the Cauchy integral formula the error at $t$ is the contour integral on that circle of

~~~math
             \frac{Q(z)}{z-t}\prod_{i=1}^N\frac{t-t_i}{z-t_i}
~~~

divided by $2\pi i$, and each ratio has modulus at most $2/7$. Taking the nodes to be zeros, (4) gives at most $O(D)$ distinct real zeros in $J$. Every pair with product nonpositive gives a real zero between its endpoints, including the endpoints. Each zero accounts for at most two pairs. This proves the sign estimate.

For the small-value estimate take as nodes points $s/m\in J$ with $`|Q(s/m)|\le e^{-cm}`$. The sum of the absolute Lagrange coefficients anywhere on $J$ is at most

~~~math
       \sum_{i=1}^N\frac{(m\ell)^{N-1}}{(i-1)!(N-i)!}
                     =\frac{(2m\ell)^{N-1}}{(N-1)!}.
~~~

This uses spacing at least $1/m$ in the ordered list. For a sufficiently small fixed $\theta>0$ depending on $c,J$, this bound is at most $e^{cm/2}$ whenever $1\le N\le\theta m$, by the factorial bound. Take $N$ to be the number of such nodes capped at $\lfloor\theta m\rfloor$, omitting the argument if there are none. Then

~~~math
                      e^{-C_J D}\le e^{-cm/2}+C 2^{-N}.
~~~

Since $N\le\theta m$ this gives $`N=O_c(D)`$. If the cap is reached it gives $`m=O_c(D)`$, which also bounds the total number of nodes. Summing over the fixed partition proves the general result.

## The ratio on adjacent sizes

There is also a local estimate. On $I$, for $`0<\varepsilon\le1`$, outside at most $O(D/\varepsilon)$ adjacent pairs the two values of $Q$ have the same nonzero sign and

~~~math
       e^{-\varepsilon}\le
          \frac{Q((s+1)/m)}{Q(s/m)}
                 \le e^{\varepsilon}.                               \tag{6}
~~~

In particular, for the ordinary counts there are at most $`O_I((1+L)/\varepsilon)`$ exceptions to

~~~math
         \boxed{\displaystyle
         e^{-\varepsilon}\le
           -\frac{s+1-m}{s+1}\frac{U_{s+1}}{U_s}
                        \le e^\varepsilon.}                          \tag{7}
~~~

Undefined ratios count as exceptions. Under failure we can send $\varepsilon$ to zero sufficiently slowly and still have only $o(m)$ exceptions. The ratio is thus determined locally even though the individual values in (3) have a subexponential uncertainty.

To prove (6), work on each short interval $J$ of length $\ell$ as above. We can discard the bounded number of steps crossing partition points. By (4) pick $`t_0\in J`$ with $`|Q(t_0)|\ge e^{-C_JD}`$. The closed disk of radius $3\ell$ centered at $`t_0`$ lies in the bounded neighborhood. Jensen's formula there, or on the circle of radius $5\ell/2$, bounds the number $N$ of zeros in the closed disk of radius $2\ell$ by $O(D)$, counting multiplicity.

For real $t\in J$ away from these zeros $`a_\nu`$,

~~~math
      \frac{d}{dt}\ln|Q(t)|
              =\Re\sum_{\nu=1}^N\frac1{t-a_\nu}+O(D).               \tag{8}
~~~

Indeed, in the coordinate $`w=(z-t_0)/(3\ell)`$ divide $Q$ by the factors $(w-\alpha)/(1-\bar\alpha w)$ for $`\alpha=(a_\nu-t_0)/(3\ell)`$. The quotient $H$ has the same upper bound $M$ by the maximum principle and $`|H(t_0)|\ge|Q(t_0)|`$, viewing $H$ as a function of $z$. The nonnegative harmonic function $`\ln(M/|H|)`$ in the disk of radius $2\ell$ has center value $O(D)$. Its gradient on the disk of radius $\ell$ is $O(D)$ by differentiating the Poisson kernel at radius $3\ell/2$ and using the center mean. The denominators of the factors contribute $O(1)$ each. This proves (8).

Reflect any zeros above the real line to their conjugates $`b_\nu`$, leaving the others unchanged. This preserves the real part in (8). Set $`R(z)=\sum_\nu 1/(z-b_\nu)`$. For $\lambda>0$ we have the length bound

~~~math
       \left|\{t\in\mathbb R:|R(t)|\ge\lambda\}\right|
                          \le 2\pi N/\lambda.                       \tag{9}
~~~

In fact $R$ has nonpositive imaginary part on the upper half plane, so $R/(R-i\lambda)$ is holomorphic there, with removable singularities at real poles of $R$. Its real part on the line is nonnegative and is at least $1/2$ where $`|R|\ge\lambda`$. The integral of this real part is $\pi N/\lambda$, by closing with an upper semicircle and using $`R/(R-i\lambda)=iN/(\lambda z)+O(|z|^{-2})`$ at infinity.

Discard the $O(N)$ grid intervals of length $1/m$ at distance at most $1/m$ from some $`\Re b_\nu`$. On the union of the others we have

~~~math
      \int |R'(t)|\,dt\le
         \sum_\nu\int_{|t-\Re b_\nu|>1/m}
                     \frac{dt}{(t-\Re b_\nu)^2}=2mN.
~~~

If the supremum of $`|R|`$ on a remaining interval exceeds $2\lambda$, either $`|R|\ge\lambda`$ throughout or the variation exceeds $\lambda$. By (9) and the last integral the total number of these intervals is $O(mN/\lambda)$. Take $\lambda=\varepsilon m/4$. We may assume the $O(D)$ term in (8) is at most $\varepsilon m/2$, since otherwise $O(D/\varepsilon)$ covers every step. Off the discarded intervals (8) now bounds the absolute log change by $\varepsilon$, and there is no zero. This proves (6).

## Zero-sum-free subsets and other slopes

For a uniform $j$-set with independent fair signs, let $`w_j`$ be the probability that there is no nonempty signed zero subset. Take $a=1$, $b=1/2$. The upper envelope follows from the [singleton fiber identity (8)](from-positive-weights-to-parity-of-zero-sum-free-sets.md#making-a-signed-list-zero-sum-free). Under failure we have $`w_{m-h}\ge e^{-o(m)}`$ for some $h=o(m)$ by the [single lower coefficient](from-positive-weights-to-parity-of-zero-sum-free-sets.md#applying-the-coefficient-bound), averaging over the signed $2m$-set. Thus we can take $D=o(m)$. Writing $`P_S`$ for the counting polynomial of zero-sum-free subsets as in that note, we obtain

~~~math
        |\mathbb E P_S(-1)|=\binom sm\exp(o(m))
            \qquad\text{at all but }o(m)\text{ sizes }2m\lt s<3m.
~~~

Here $S$ has size $s$. The signed averages themselves have the **same** nonzero sign across all but $o(m)$ adjacent pairs, since $`(-1)^m\mathbb E P_S(-1)/\binom sm=Q(s/m)`$.

There is a direct way to get the needed lower coefficient from $L=o(m)$ alone. Among all pairs of an $m$-set and an attainable value on it, at least half have fiber size at most $2e^L$, by counting all words. In each such fiber isolate a word by fixing $`h=\lceil\log_2(2e^L)\rceil`$ positions. At each step choose a coordinate that varies and keep its smaller nonempty side, padding with arbitrary coordinates after a singleton is reached. The chosen word restricted to the other $m-h$ positions then has a singleton fiber. Count triples of an $m$-set, a word, and $h$ fixed positions with this property. There are at least $`\binom nm\mathbb E_m Y_A/2`$ triples by construction and exactly $`\binom nm 2^m\binom mh w_{m-h}`$ in total. Hence

~~~math
                        w_{m-h}\ge\frac{e^{-L}}{2\binom mh}.
~~~

Finally, with any fixed positive integer $l$ the choice $`w_j=2^{-lm}\mathbb E_j Y_A^l`$ gives $a=2^l$, $b=1$, $h=0$ and $D=1+lL$ by Jensen. Thus the sign and magnitude conclusions for the differences of the $`l`$th powers hold on $`1+2^{-l}<s/m<2`$. At the lower endpoint the [deletion complex argument](the-deletion-complexes-of-ordinary-subset-sums.md#a-test-on-one-sample-size) gives a homological consequence.
