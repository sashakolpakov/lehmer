# All the subsets of a random sample of residue classes

## Erasures after the rows are chosen

Let $n=2^{j^2}$, let $`W_j`$ be the least number of binary subset sums of the first $n$ powers over $n$-bit primes and multipliers of order at least $n$, and put $`g=(\ln W_j)/n`$. Work at the [retained changes of length](all-the-short-progressions-at-a-change-of-word-length.md#a-restriction-on-the-original-minimizing-multipliers) with $g\to0$. Take any minimizing $(p,x)$ and the lift of log measure $H\le g$ in that proof. There is a [divergent subseries](completing-a-mask-by-progressions-at-a-change-of-length.md#retaining-changes-where-the-measure-tracks-the-count) with $H/g\to1$ if uniform growth fails. Indeed, for each $k\ge2$ take successive finite blocks of weight at least one from the changes satisfying the stated degree-minimum test with $\lambda=1-1/k$.

Fix $\epsilon>0$ and take a power of two $n^\epsilon\le q\le n$. Put $L=n/q$ and choose $s$ of the $q$ rows

~~~math
                      a+q[0,L),\qquad 0\le a\lt q
~~~

uniformly without replacement. Write $U$ for their union. At each $J\subseteq U$ put

~~~math
       E_x(J)=-\ln\max_y\Pr\left\{\sum_{i\in J}\xi_i x^i=y\bmod p\right\},
~~~

using independent fair bits for this probability. It lower bounds the log number of distinct sums.

**Theorem.** Suppose $s/(qH)\to\infty$. For fixed $`0<b<a\le1`$,

~~~math
 \boxed{\displaystyle
  \limsup\frac1s\ln\Pr\{\exists J\subseteq U:
     |J|\ge a sL,\ E_x(J)\le b nH\}
         \le -D_{\rm KL}(a\Vert b),}                               \tag{1}
~~~

where $`D_{\rm KL}(a\Vert b)=a\ln(a/b)+(1-a)\ln((1-a)/(1-b))`$ with the usual endpoint convention. The probability outside the braces refers only to row selection. The erasures can differ in every row and depend on the entire sample. There is no factor depending on $L$ in the error probability.

In particular, along the subseries with $H/g\to1$, if $s/(qg)\to\infty$, with probability tending to one,

~~~math
 \boxed{\displaystyle
     E_x(J)\ \ge\ \left(\frac{|J|}{sL}-o(1)\right)\ln W_j
                        \quad\text{simultaneously for all }J\subseteq U.}      \tag{2}
~~~

Use (1) on a finite mesh for each fixed tolerance, then let the tolerance tend slowly to zero. The full sample retains $`(1-o(1))\ln W_j`$, even for $s=o(q)$. The matching upper bound follows by padding with zeros. The [small sample bound (4)](completing-a-mask-by-progressions-at-a-change-of-length.md#random-rows-at-the-scale-of-the-log-count) gives the other extreme $s=o(qg)$, where the full sample has $(\ln2-o(1))sL$ with high probability.

## Sorting the surviving positions within each row

For a finite set of integer positions $I$ use the cost at the lifted unit $\alpha$,

~~~math
       C_v(I)=\min_{M\subseteq\Lambda_I}
             \big\{\ln\det M+v(|I|-\mathop{\mathrm{rank}} M)\big\},
       \qquad
       \Lambda_I=\{c\in\mathbb Z^I:\sum_{i\in I}c_i\alpha^i=0\}.
~~~

Use covolumes in the spans and $\det 0=1$. This cost is translation invariant, increasing and [submodular](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). For offsets $A\subseteq[0,q)$ define

~~~math
       f(A)=\lim_{N\to\infty}\frac{C_v(A+q[0,N))}{Nv}.
~~~

The numerator is subadditive in $N$ by translating consecutive rectangles, so this limit exists. It defines an increasing submodular function with $`0\le f(A)\le |A|`$.

If $J$ is any finite mask and row $a$ contains $`r_a`$ of its positions, set $`A_i=\{a:r_a\ge i\}`$. Then

~~~math
                 C_v(J)\ge v\sum_{i\ge1} f(A_i).                    \tag{3}
~~~

Indeed, translate $J$ by $0,q,\ldots,(N-1)q$. For any list of finite sets, the sum of their costs dominates the sum of the costs of the sets of points covered at least $i$ times, over all $i$. Run a sorting network on their indicators, replacing each pair by its union and intersection. Submodularity bounds the cost at every comparison. Translate $J$ initially by a multiple of $q$ so that it fits in $[0,qR)$ for some fixed $R$. For $N>R$, at every time $`R\le t<N`$ the position $a+qt$ occurs exactly $`r_a`$ times. Thus $`N C_v(J)`$ dominates the sum of the costs on $`A_i+q[R,N)`$. Divide by $N$ and pass to the limit with the mask fixed.

## A small set that determines the inexpensive extensions

Here is a general sampling estimate. Suppose the offsets can be partitioned into groups $G$ of the same size $D$, with $f(G)=D$ on every group. Let $S$ be a uniform $s$-subset of the offsets, with $D/s\to0$ and $s\to\infty$. For fixed $t>0$ put

~~~math
     \Phi_t(z,y)=tz-\ln(1+(e^t-1)y),\qquad 0\le z\le1,\quad y\ge0.
~~~

For every fixed $c>0$,

~~~math
   \limsup\frac1s\ln\Pr\left\{\exists A\subseteq S:
            \Phi_t\left(\frac{|A|}s,\frac{f(A)}D\right)\ge c\right\}
              \le-c.                                                 \tag{4}
~~~

Set $\delta=\sqrt{D/s}$. Any witness $A$ has $`f(A)<D`$. Start with $K=\varnothing$ and add any point of $A$ whose increment in $f$ exceeds $\delta$, stopping when no such point remains. Then $`k=|K|\le D/\delta=\delta s`$ and all points of $A$ lie in

~~~math
                  B_K=\{i:f(K\cup\{i\})-f(K)\le\delta\}.
~~~

Within each group every subset has score equal to its size, since increments are at most one. Consequently

~~~math
        |G\cap B_K|\le f(K\cup(G\cap B_K))
                       \le f(K)+\delta |G\cap B_K|.
~~~

Hence $`|B_K|\le q y/(1-\delta)`$ for $y=f(K)/D$. This bound uses all possible extensions, including those never drawn.

Expose an ordered sample, choosing the $k$ slots of $K$ first. There are $\exp(o(s))$ choices of slot sets in all. Conditional on the exposed values, ignore choices with $y\ge1$. The proportion of favorable offsets remaining is at most $y/(1-\delta)$ since $`K\subseteq B_K`$. Write $X$ for the number of hits in $`B_K`$ among the remaining $s-k$ draws. Then

~~~math
 \mathbb E[e^{tX}\mid K]
   \le \left(1+(e^t-1)\frac{y}{1-\delta}\right)^{s-k}.
~~~

Indeed expand the product of $`1+(e^t-1)\mathbf 1_{\rm hit}`$ over the draws. The probability of hits at any specified $i$ draws is at most the $i$-th power of the favorable proportion.

For $K$ to account for the witness we need

~~~math
           t(k+X)\ge s[c+\ln(1+(e^t-1)y)],
~~~

by $`|A|\le k+X`$ and $f(K)\le f(A)$. The conditional probability is at most $`\exp(-cs+O_t(\delta s))`$ by the moment bound. Sum over the choices of slots to obtain (4). In particular this estimates all masks on the chosen rows in one event, regardless of how many different levels occur in (3).

## From the groups of offsets to the prime cycle

Take the first dyadic $h$ with $`H_h=\ln M(\alpha^h)\ge\sqrt{qH/s}`$ and set $`v=H_h`$. Use the [group construction (7) and (8)](completing-a-mask-by-progressions-at-a-change-of-length.md#how-the-groups-are-chosen). The measures stay fixed or double at each step, and $`H_q\ge q H l/n`$ with $`l=\lfloor n_{j-1}/j^{10}\rfloor`$. This tends to infinity since $n/l=n^{o(1)}$ and $1/H$ is at most polynomial in $\ln n$. Thus $h$ divides $q$ and

~~~math
         \sqrt{qH/s}\le v<2\sqrt{qH/s}=o(1),\qquad
         D=\frac{qH}{v}=o(s),\qquad qH\to\infty .
~~~

For clarity, write $`e_h=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]`$, a divisor of $h$, so $`H_h=hH/e_h`$. Group offsets according to which consecutive block of $`e_h`$ residues contains their reduction modulo $h$. Every group has size $`e_h q/h=D`$. The corresponding $`e_h`$ starting powers are linearly independent over $\mathbb Q(\alpha^h)$. Relations therefore separate across those classes, and the Jensen determinant bound at $\alpha^h$ gives cost $v$ per position in their union at every finite time width. In particular $f(G)=D$ exactly. Using the attained value $v$ as the threshold avoids a factor of two.

The modular cost on $J$ at $v$ equals $`C_v(J)`$. Indeed, by [nesting and padding](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) its greatest-rank minimizer lies in the final span in the [lift construction](all-the-short-progressions-at-a-change-of-word-length.md#raising-the-projection-threshold-while-keeping-the-sharp-measure-bound), since $`v<T`$. Its relations vanish at $\alpha$, and conversely relations at $\alpha$ reduce to relations at $x$.

Uniformly on all these masks we have

~~~math
                     E_x(J)\ge (1-o(1)) C_v(J).                     \tag{5}
~~~

In Fourier inversion bound each factor in absolute value by $`|\cos(\theta/2)|\le\exp(-(1-\cos\theta)/4)`$ for the phase $\theta$ at that position. Apply the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with its integer parameter $\lfloor v^{-2}\rfloor$, so its allowed threshold includes $v$ and its Fourier parameter is eventually below $1/4$.

Finally for a witness $J$ in (1) take its $L$ level sets from (3), including the empty ones. They are subsets of the chosen offsets $S$ and satisfy

~~~math
 \frac1L\sum_{i=1}^L\frac{|A_i|}s\ge a,\qquad
 \frac1L\sum_{i=1}^L\frac{f(A_i)}D
       \le\frac{C_v(J)}{LvD}\le b+o(1)
~~~

because $LvD=nH$. The function $`\Phi_t`$ is convex, increasing in its first argument and decreasing in its second. Some level therefore has $`\Phi_t\ge\Phi_t(a,b)-o(1)`$. Apply (4) for every $`0<c<\Phi_t(a,b)`$ and use

~~~math
          \sup_{t>0}\Phi_t(a,b)=D_{\rm KL}(a\Vert b).
~~~

This proves (1), including $a=1$ by letting $t$ tend to infinity after the limit. The normalization $nH$ in (1) still depends on the lift. The result by itself gives no absolute lower bound on $g$.
