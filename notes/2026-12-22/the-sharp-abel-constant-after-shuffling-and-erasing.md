# The sharp Abel constant after shuffling and erasing

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$ and $x$ a nonzero residue of order at least $n$. For $I\subseteq[0,n)$ write $S(I)$ for the natural log of the number of distinct sums of the $x^i$ for $i\in I$ with binary coefficients. Put

~~~math
       E(I)=-\ln\max_y\Pr\left\{\sum_{i\in I}\xi_i x^i=y\bmod p\right\}
             \le S(I),
~~~

where the bits are independent and fair. Write $h(n)$ for the minimum positive log Mahler measure among algebraic units of degree at most $n$.

Shuffle the positions uniformly and let $`I_l`$ be the first $l$ positions. Fix a rate $w>0$ and a retained fraction $`0<\rho\le1`$. Let $J$ be the first $l\ge1$ admitting a set

~~~math
                M\subseteq I_l,\qquad m=|M|\ge\rho l,
                       \qquad E(M)\le wm .
~~~

Set $J=\infty$ if no such set exists. One may instead require $S(M)\le wm$. All conclusions hold for either rule. The erasures can use the whole permutation.

## An early prefix estimate

**Theorem.** For every $`0<\epsilon<1`$ there are $`c_\epsilon,b_\epsilon,w_\epsilon>0`$ such that for all sufficiently large $n$, all $`0<w<w_\epsilon`$ and all $`\rho\ge\exp(-b_\epsilon/w)`$, writing $y=tw/(n h(n))$ gives

~~~math
 \boxed{\displaystyle
     \Pr\{J\le t\}\le y\exp(-c_\epsilon/w)
       \qquad\text{if }1\le t\le n,\quad y\le 1-\epsilon.}           \tag{1}
~~~

If $w\le(1-\epsilon)h(n)$, there is no such nonempty mask even in the entire word. In particular for any rule with $\ln(1/\rho)=o(1/w)$, uniformly in the prime and multiplier,

~~~math
 \boxed{\displaystyle
     \max_{1\le t\le n}\frac nt\Pr\{J\le t\}
                     \le (1+o(1))\frac{w}{h(n)}
                         \qquad(w\downarrow0).}                     \tag{2}
~~~

Indeed for $y>1-\epsilon$ use the probability bound one, and finally let $\epsilon$ decrease to zero. Fixing a small $\epsilon$ in this argument gives a bound $2w/h(n)$ for all sufficiently small $w$ when $\rho=\exp(-1/\sqrt w)$.

## Reducing the set of possible witnesses

Write $u=\ln\sqrt2$. At threshold $v$ let $`B_v(I)`$ be the minimum of

~~~math
                \ln\det L+v(|I|-\mathop{\mathrm{rank}} L)
~~~

over sublattices of the integer relations among the $x^i$ for $i\in I$ modulo $p$, taking covolume in the span and $\det 0=1$. Suppose some nonempty mask in the word satisfies $E(M)\le wm$. By the [lattice comparison (1) and covering argument for (10)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier),

~~~math
        B_u(M)\le48wm,\qquad
        m B_u([0,n))\le (2n-1) B_u(M).
~~~

Thus $`B_u([0,n))/n\le96w`$. The [common lift (2)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a nontorsion unit $\alpha$ of degree at most $n$, of log measure $h(n)\le H\le96w$. For every $I\subseteq[0,n)$ and $0\le v\le u$, $`B_v(I)`$ equals the corresponding cost at $\alpha$. This cost is increasing and submodular in $I$. The lift is fixed for the given prime and multiplier before we draw any positions.

Fix a small $\eta>0$ depending on $\epsilon$. There is a constant $a>0$ with $`2a<u`$ so small that for every $`0<v\le2a`$ and every $I$,

~~~math
                       B_v(I)\le (1+\eta)E(I).                       \tag{3}
~~~

Indeed Fourier inversion with $`|\cos(\theta/2)|\le \exp(-(1-\cos\theta)/4)`$ bounds the largest probability from above. Apply the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) at integer parameter $\lfloor v^{-2}\rfloor$. Its threshold range includes $v$, its Fourier parameter is at most $1/4$ and its relative error tends to zero with $v$.

Take $`96w<a`$ and let $h$ be the first power of two with $v=\ln M(\alpha^h)\ge a$, using $M(\cdot)$ here for Mahler measure. If $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]$, then $e\mid h$ and $v=hH/e$ by the tower of successive squarings and the embedding formula. The measure in logs stays fixed or doubles at each squaring and tends to infinity since $e\le n$. Hence $`a\le v<2a`$.

For $`f(I)=B_v(I)/v`$ we have

~~~math
       f(I)\ge H |I|/v,\qquad
       [0,n)=\bigsqcup_G G,\qquad
       \#\{G\}\le v/H,\qquad f(I)=|I|\quad(I\subseteq G).             \tag{4}
~~~

The first bound is the [Jensen determinant inequality (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit). For the partition, group the residues modulo $h$ in consecutive blocks of $e$ and take the positions in each block, discarding empty groups. Even when $h>n$ this uses at most $h/e=v/H$ groups. The $e$ consecutive starting powers are independent over $\mathbb Q(\alpha^h)$. Relations in a group therefore separate by residue. In each residue, after rescaling, use Jensen at $\alpha^h$. In detail, put an integer basis of a relation sublattice in echelon form ordered first by residue and then by exponent. Every Gram–Schmidt residual retains a nonzero integral leading coefficient in its last occupied residue and is there divisible over the reals by the minimal polynomial of $\alpha^h$. Its norm is at least $e^v$ by Jensen and Parseval. Thus the zero lattice minimizes on every subset of a group. This is the [group construction for sampled rows](completing-a-mask-by-progressions-at-a-change-of-length.md#how-the-groups-are-chosen).

By (3) and (4) a witness requires $H\le(1+\eta)w$, already proving the deterministic assertion for sufficiently small $\eta$. Given any such witness $M$, start with the empty set $K$ and keep adding elements of $M$ whose marginal increase in $f$ exceeds $\eta$. At termination,

~~~math
 \begin{aligned}
       k=|K|&\le f(M)/\eta\le C_\epsilon w m,
         \qquad C_\epsilon=(1+\eta)/(a\eta),
       \\ M&\subseteq U_K=\{i:f(K\cup\{i\})-f(K)\le\eta\}.
 \end{aligned}
~~~

For every group, monotonicity and submodularity give

~~~math
       |G\cap U_K|\le f(K\cup(G\cap U_K))
                            \le f(K)+\eta |G\cap U_K|.
~~~

Summing and using $f(K)\le f(M)$ proves the essential bound

~~~math
           |U_K|\le\frac{1+\eta}{1-\eta}\frac{wm}{H}.                \tag{5}
~~~

This [greedy construction](all-the-subsets-of-a-random-sample-of-residue-classes.md#a-small-set-that-determines-the-inexpensive-extensions) uses the size of the surviving set in both bounds, even when its fraction of the sample is very small.

## Counting the possible slots once for all prefix lengths

For each $m\le t$ only consider the first $`l_m=\min(t,\lfloor m/\rho\rfloor)`$ slots. Every admissible witness of size $m$ by time $t$ is contained there. Also $m\ge(\ln2)/w$ because conditioning on all but one bit bounds its largest atom by $1/2$.

Write $`b=b_\epsilon`$. The number of ways of specifying the slots of $K$ is at most

~~~math
 \sum_{k\le C_\epsilon wm}\binom{l_m}{k}
  \le\exp\left(C_\epsilon wm\ln\frac{\mathrm e\,l_m}{C_\epsilon wm}\right)
  \le\exp\big((C_\epsilon b+o(1))m\big) .                            \tag{6}
~~~

For the first inequality weight the binomial expansion by $`(C_\epsilon wm/l_m)^k`$ and use $`C_\epsilon w<1`$. Expose the values at the specified slots first. Ignore choices failing (5). Conditional on these values the remaining $`l_m-k`$ positions form a uniform sample without replacement. Since $`K\subseteq U_K`$, the number $X$ of remaining hits in $`U_K`$ has mean

~~~math
             \mu=(l_m-k)\frac{|U_K|-k}{n-k}
                 \le \frac{l_m |U_K|}{n}
                 \le\frac{1+\eta}{1-\eta}ym.
~~~

We need $X\ge r=m-k$. For $y\le1-\epsilon$, choosing $\eta$ small and then $w$ small gives $\mu/r\le(1+\epsilon/2)y\le1-\epsilon/2$. For $s>0$ the exponential moment is at most $\exp(\mu(e^s-1))$. Expand the product over the draws and use that the probability of any specified $i$ hits is at most the $i$-th power of the remaining favorable proportion. Optimizing gives

~~~math
 \Pr(X\ge r\mid K)\le
     \exp\big(-r[\ln(r/\mu)-1+\mu/r]\big)
     \le\exp\big(-c'_\epsilon m(1+\ln(1/y))\big).
~~~

Zero mean gives probability zero. For the last estimate the bracket decreases as $\mu/r$ increases toward one. At $(1+\epsilon/2)y$ its ratio to $1+\ln(1/y)$ is positive on $(0,1-\epsilon]$ and tends to one at zero. Now choose $`C_\epsilon b<c'_\epsilon/4`$ in (6). Summing the resulting geometric bound over all $m\ge(\ln2)/w$ gives (1), including the factor $y$.

## The limiting Abel constant

Take $n=2^j$, $j\ge4$, and $`s_j=\min_{p,x}S([0,n))/n`$ at that bit length. Fix $A>1$ and a sufficiently small constant $\lambda>0$. Put

~~~math
    w_j=\min(\lambda,A s_j),\qquad
    C_j=\max_{p,x,\ 1\le t\le n}\frac nt\Pr\{J\le t\},
~~~

using $`w=w_j`$ and $\rho=\exp(-1/\sqrt w)$, or taking any larger retained fraction up to one. All of these coefficients use only finite cyclic groups and uniform permutations.

**If uniform exponential growth fails**, the ordinary Cesàro and Abel limits satisfy

~~~math
 \boxed{\displaystyle
   \lim_{L\to\infty}\left(\frac1L\sum_{4\le j\le L}
                   C_j^{1/3}\right)^3
    =\lim_{z\uparrow1}\left((1-z)\sum_{j\ge4}C_j^{1/3}z^j\right)^3=A.}     \tag{7}
~~~

The logarithmic versions, with weights $1/j$ and $z^j/j$ and normalizations $\ln L$ and $\ln(1/(1-z))$, give the same value.

**If uniform exponential growth holds**, for every sufficiently small $\lambda$ depending on the growth bound, all $`C_j`$ vanish for large $j$ and all the limits are zero. Indeed a witness implies $S([0,n))/n\le192\lambda$ by the covering and lattice comparisons above.

To prove (7), under failure the [fixed-unit argument](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test) gives $`s_j\to0`$. Thus eventually $`w_j=A s_j`$. At a minimizing pair padding by zeros gives $`S(I_t)\le n s_j`$ for every realization. At $t=\lceil n/A\rceil$ the entire prefix qualifies, so $`C_j\ge A-o(1)`$.

Put $`H_j=h(2^j)`$, $`B_j=\ln(1/H_j)`$, $`l_j=\lceil 12\log_2 j\rceil`$ and $`\Delta_j=B_j-B_{j-l_j}`$ for large $j$. By the [degree and prime comparison](the-critical-constant-in-a-single-width-abel-test.md#upper-estimates-at-each-index),

~~~math
     H_j\gg(\ln j/j)^3,\qquad s_j\le H_{j-l_j}+O(j^{-11}).
~~~

The latter uses $`H_{j-l_j}\to0`$, which also follows by applying the common lift at minimizing pairs. Consequently (2) gives

~~~math
     C_j\le (1+o(1))A e^{\Delta_j},\qquad
     C_j\ll j^3/(\ln j)^3.                                         \tag{8}
~~~

Here the cube root is useful for a direct summability argument. There is a finite total error

~~~math
   \sum_{j\ \mathrm{large}}\frac{e^{\Delta_j/3}-1}{j}
     =\sum_{j\ \mathrm{large}}
       \frac{H_{j-l_j}^{1/3}-H_j^{1/3}}{j H_j^{1/3}}
     \ll \sum_{j\ \mathrm{large}}
       \frac{H_{j-l_j}^{1/3}-H_j^{1/3}}{\ln j}<\infty .              \tag{9}
~~~

Indeed each decrement $`H_{i-1}^{1/3}-H_i^{1/3}`$ occurs only for $i\le j\le i+O(\ln i)$, with total weight $O(1)$. The decrements telescope. The same proof allows replacing $`B_j`$ in the difference by $`B_{j+l_j}`$.

To pass from (9) to an ordinary mean, split at a fixed large index $`J_0`$. For $`J_0<j\le L`$ dominate $1/L$ by $1/j$ and then take $`J_0`$ to infinity. Thus the mean of $`e^{\Delta_j/3}-1`$ tends to zero. By (8) and the lower bound from padding, the mean of $`|C_j^{1/3}-A^{1/3}|`$ tends to zero as well. For the Abelian implication, if $`P_L`$ is the partial sum of the absolute errors then $`(1-z)^2\sum_L P_L z^L=o(1)`$ since $`P_L=o(L)`$. Partial summation with $1/j$ gives the logarithmic mean, and Abel summation gives its power series version. This proves (7).

In fact outside the indices with $`\Delta_j>\gamma`$, for every minimizing pair $J\le\lceil n/A\rceil$ deterministically for large $j$. Given any $`0<\tau<1`$, taking $\gamma$ small enough in terms of $\tau$ gives

~~~math
          \Pr\{J\le (1-\tau)n/A\}\le\exp(-c_\tau/w_j)
~~~

by (1). Thus $J/n$ tends to $1/A$ in probability along every subsequence with $`\Delta_j\to0`$. The exceptional indices for each fixed tolerance have natural density zero by (9).

The [progression test](the-critical-constant-in-a-single-width-abel-test.md) uses an ordering determined by a single step modulo a prime. Its unexposed slots need not be uniform after specifying $K$. The argument above establishes the exact critical constant for a uniform shuffle. A strict bound below $A$ for one $A>1$ would exclude failure. No such strict inequality has been shown.
