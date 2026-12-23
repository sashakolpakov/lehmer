# How exact maxima control changes of stride

Use the [finite counts](a-simultaneous-lower-bound-on-the-loss-at-every-power.md#two-cutoffs-made-from-finite-counts) at $B=2^n$. Take primes $`2^{B^3}<p\le 2^{B^6}`$ and multipliers $x$ of order at least $`\lceil\log_2p\rceil`$. The number $`Y_r(p,x)`$ counts distinct arrays

~~~math
    \left(\sum_{0\le a+ij\lt B,\ j\ge0}b_{a+ij}x^j\bmod p
                       \right)_{1\le i\le r,\ 0\le a\lt i}
                           \qquad(b\in\{0,1\}^B).
~~~

Let $`t=T_n`$ be the largest $r\le B$ such that $`Y_r(p,x)^{150}\le 2^B`$ for some input, using zero for an empty maximum. Write $`S_l(y)`$ for the log number of ordinary sums of subsets of the first $l$ powers of $y$ starting at one, and put $`S=S_B(x)`$. Define

~~~math
   D_n=\max_{(p,x):\,Y_t(p,x)^{150}\le 2^B}
         \min\left\{\frac{2S-S_{2B}(x)}{S},
                 \ \min_{2\le q\le4t}
                  \frac{qS-S_B(x^q)}{(q-1)S}\right\}.                \tag{1}
~~~

Set $`D_n=0`$ for $t=0$. The maximum uses the original cutoff and the exact largest stride at that cutoff. A lower bound on $`D_n`$ forces both losses simultaneously on one input.

## A bound for every pair of indices

Call $n$ regular when $t>0$ and $`T_{n^+}-t+1\le t^{7/10}`$ for $`n^+=n+\lceil10\log_2(n+2)\rceil`$. Suppose $`T_n\to\infty`$. The [moving increment estimate](ordinary-counts-at-shorter-lengths-and-many-powers.md#reading-the-same-word-at-different-powers) gives regularity on a set of natural density one.

**Theorem.** Let $`m<n`$, with $n$ regular. Write $`v=T_m`$, $g=n-m$ and $j=t-v\ge0$. Uniformly as $m\to\infty$ the following hold.

* If $j=0$ then $`D_n\ge D_m`$.
* If $j\ge1$ then

~~~math
 \boxed{\begin{aligned}
    v(v+1)\max\{D_m,\,2^{g-1}D_n\}
                         &\ge(1-o(1))j,
    \\ (v+1)(v+2)2^{g-1}D_n
                         &\ge(1-o(1))(j-1).
 \end{aligned}}                                                       \tag{2}
~~~

At a change from $v$ to $t$ in one step, the first bound gives a loss of order $j/t^2$ at one of the two exact maxima. If the change skips at least one stride, the second bound requires that order at the new maximum itself. The first conclusion of the theorem then preserves it throughout the new plateau at every regular index.

## The native counts on a regular index

Let $\lambda=(\ln2)/150$. At any input passing at $t$ the [lift](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives a nontorsion algebraic unit $\alpha$ of degree $d\le B$ and log Mahler measure $H$ with $tH\le\lambda$. Write $F(l)$ for its native ordinary log support, and $`h_B`$ for the least positive log measure of units of degree at most $B$. By [the rate and floor estimates (4)–(6)](a-simultaneous-lower-bound-on-the-loss-at-every-power.md#a-uniform-bound-from-the-ordinary-excess),

~~~math
 \begin{gathered}
     h_B\sim H\sim\lambda/t,\qquad
     F(B)/B=H+e,\qquad e=o(H),\qquad d\ln t\ll Be,
     \\ D_n\ge(1-o(1))e/H.                                               \tag{3}
 \end{gathered}
~~~

The [ordinary estimate (3)](ordinary-counts-at-shorter-lengths-and-many-powers.md#finite-consequences) holds at every maximizing input, so the argument here requires no tie rule. For the last inequality the block bound in (5) of the first reference with $q=2$ and the power bound (6) hold on the same input. Reduction preserves the exact partitions at lengths $B$ and $2B$ and at powers through $4t$ of length $B$. For a signed difference whose evaluation at $\alpha$ is nonzero, the norm in its field at these lengths and exponents has log at most $`d\ln(2B)+4tBH<\ln p`$. The same estimates apply at the admissible primes produced by the [prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input).

Put $b=2^m$. By the [preservation of earlier support (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support), for $l\le b$ we have

~~~math
          F(l)-lH\le Be+d\ln64\le Be(1+O(1/\ln t)).                  \tag{4}
~~~

If $d\le b$ we can realize $\alpha$ at an admissible input of width $b$. Summing (4) separately over the $r(r+1)/2$ lists in the array of stride $r$ at that width gives

~~~math
          b^{-1}\ln Y_r
            \le rH+2^{g-1}r(r+1)e(1+O(1/\ln t)).                    \tag{5}
~~~

The right side is an upper bound even though the lists use the same bits.

## The strides skipped between two widths

First prove the second line of (2) for $j\ge2$. If $d>b$, then $2^g e\gg\ln t$ by (3), and $`2^{g-1}D_n\gg t\ln t`$ already suffices since $j\le t$. Otherwise apply (5) with $r=v+1$. This stride fails at width $b$ by the definition of $v$ and $`v\ll m^3<b-1`$ eventually by the [polynomial bound for the passing stride](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts). Thus

~~~math
       (j-1)H\le\lambda-(v+1)H
                \lt 2^{g-1}(v+1)(v+2)e(1+O(1/\ln t)).
~~~

Now (3) gives the desired estimate.

If $j\ge\sqrt v$, this also proves the first line of (2), since $(j-1)/j$ and $v/(v+2)$ then tend uniformly to one. Suppose $`1\le j<\sqrt v`$. Put $a=jH/(v(v+1))$ and $\eta=(\ln t)^{-1/2}$. We may assume

~~~math
                         2^{g-1}e<(1-\eta)a,                         \tag{6}
~~~

since otherwise (3) suffices. Again $d\le b$ by (3). Equation (5) with $r=v$ is strictly below $vH+jH=tH\le\lambda$ for large $t$. Thus the same unit passes at the earlier exact maximum.

At width $b$ its excess $e'=F(b)/b-H$ is nonnegative by the [contracting volume bound](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) and satisfies $e'\le2^g e(1+O(1/\ln t))=o(H)$ by (4) and (6). Moreover $`h_B\le h_b\le H`$, so $`h_b\sim H`$ even without assuming regularity at $m$. If $e'\ge(1-\eta)a$, apply (3) at width $b$ to conclude $`D_m\ge(1-o(1))j/(v(v+1))`$. The only rate hypotheses used in the proof of (3) are $`F(b)/b\sim H\sim h_b`$ and $H\sim\lambda/v$.

If $`e'<(1-\eta)a`$, apply the [dyadic substitution construction (7)–(9)](a-simultaneous-lower-bound-on-the-loss-at-every-power.md#increasing-the-excess-while-retaining-a-pass) at width $b$ with target $a$. Each successive square root doubles the degree and preserves $H$, since a square root in the old field would have log measure $`H/2<h_b`$. By (4) at the current width and the exact splitting into parity lists the excess increases by a factor at most $2(1+O(1/\ln t))$. The degree bound of (3) permits another doubling while below the threshold, so a first crossing occurs. No condition on degree preservation at other exponents is needed for the lower bounds. At the crossing the joint rate is strictly below $vH+v(v+1)a=tH$ by (9) of the reference. The input therefore still passes at $v$, and (3) gives the same bound on $`D_m`$. This proves (2).

## Keeping the loss as long as the stride stays fixed

Suppose $`T_m=T_n=t`$. Choose an input giving $`D_m`$ and use its native unit $\alpha$ of degree at most $b$. Write $u=2^{n-m}$. Adjoin successive square roots to get $\beta$ with $\beta^u=\alpha$. Each step doubles the degree. Indeed the degree after any step is at most $ub=B$, and the first failure to double would give a unit of log measure $`H/2\le\lambda/(2t)<h_B`$ by regularity at $n$. Here $H$ denotes the log measure of this earlier unit. Therefore $1,\beta,\ldots,\beta^{u-1}$ are independent over the field of $\alpha$.

The minimal polynomial at $\beta$ is $P(X^u)$, with $P$ minimal at $\alpha$. The array polynomial is accordingly $`\prod_{i\le t}P(X^{ui})`$. Splitting into residues modulo $u$ gives exactly $u$ independent binary remainder counts of length $b$ modulo $`\prod_{i\le t}P(X^i)`$. Thus the log array count multiplies by $u$ and the pass persists. Realize $\beta$ at width $B$ by the same prime construction.

The log support at $B$ and $2B$ also multiplies by $u$, by independence over the old field. At exponent $q$ the sum splits into $u$ lists with weights $\beta^{qa}$ for $`0\le a<u`$, each reading the powers of $\alpha^q$ over $b$ positions. Their joint log support is at most $u$ times the earlier powered log support, even if their weighted sum loses information. The norm argument for the earlier input uses $d\le b$ and $tH\le\lambda$. Consequently none of the normalized losses in (1) decreases, proving $`D_n\ge D_m`$.

## How often a lower bound is forced

For $`0<c<1`$ put $`\mathcal G_c=\{i:T_i^2D_i\ge c\}`$ and let $\mathcal J$ be the set of indices $k\ge2$ with $`T_k>T_{k-1}`$. At every sufficiently large regular change $k$, one of $k-1,k$ belongs to $`\mathcal G_c`$. Hence

~~~math
          \#(\mathcal J\cap[1,N])
                \le 2\#(\mathcal G_c\cap[1,N])+o(N).                \tag{7}
~~~

Also every sufficiently large regular index on a plateau entered by a change of size at least two lies in $`\mathcal G_c`$. Indeed if $k$ is the first index of that plateau and $n$ is a regular index on it then $k^+\le n^+$ implies regularity of $k$. Apply the second line of (2) at $k$ and then the plateau conclusion. Thus positive upper density of changes, or of indices on plateaux entered by skipping strides, suffices for a positive upper density lower bound at the exact maximum.

There is a further estimate when very small losses occur at new maxima. Let $`\ell_k`$ be the length of the plateau ending at $k-1$ for $k\in\mathcal J$. Put $`j_k=T_k-T_{k-1}`$ and define

~~~math
       r_k=\max\big(\{0\}\cup
             \{1\le g\le\ell_k:
                   2^{g-1}T_{k-1}(T_{k-1}+1)D_k\lt c j_k\}\big).
~~~

For every sufficiently large regular $k\in\mathcal J$, all $`r_k`$ immediately preceding indices are in $`\mathcal G_c`$. This follows from (2) applied to each such index, using $`T_{k-1}/(T_{k-1}+1)\to1`$. The preceding intervals are disjoint. Consequently

~~~math
     \sum_{\substack{k\le N,\ k\in\mathcal J\\k\ \mathrm{regular}}} r_k
                     \le\#(\mathcal G_c\cap[1,N])+O_c(1).           \tag{8}
~~~

The estimates leave open the case where almost all indices are on long plateaux entered by unit changes, with the intervals in (8) of total length $o(N)$. For example, monotonicity and a polynomial upper bound alone allow $`T_n=\lfloor\sqrt n\rfloor`$, with $`D_n=1/(T_n^2\ln(2T_n))`$ except for a final segment of length $`\lceil 2\log_2\ln(3T_n)\rceil`$ on each plateau where $`D_n=1/T_n^2`$. This numerical model satisfies the asymptotic inequalities in (2) and the plateau monotonicity. It makes no assertion of realizability by binary counts.
