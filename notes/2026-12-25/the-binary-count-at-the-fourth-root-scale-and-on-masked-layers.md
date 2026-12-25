# The binary count at the fourth root scale and on masked layers

## The prefix estimate

Let $p>2^{N-1}$ be an odd prime and $x$ have multiplicative order at least $N$ in the prime field. Let $N=mt$ with $m\ge2$, and suppose the readings on the first $m$ powers with digits $0,\ldots,m^4$ are distinct. Put

~~~math
  A_v=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln |A_v|,\qquad
  L=\ln(2t),\quad Z=(t/L)^{1/4},\quad X=m Z L,\quad B=X/\sqrt L .
~~~

Suppose $S_N\le KX$ for fixed $K$, with $t$ sufficiently large. This is the range within a constant factor of the [fourth root lower bound](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). The existence of such inputs for unbounded $t$ is open. We prove for every $1\le v\le N$,

~~~math
 \boxed{\displaystyle S_v\gg_K
       \min\left\{v,\ X,\ B(v/B)^{1/7}\ln^{3/7}(2+v/B)\right\}.}         \tag{1}
~~~

Two consequences are

~~~math
 \begin{aligned}
 S_{\lceil X\rceil}&\gg_K X(\ln L/L)^{3/7},
 \\ S_v&\asymp_K X\qquad
                    \left(X(L/\ln L)^3\le v\le N\right).
 \end{aligned}                                                         \tag{2}
~~~

Indeed $X/B=\sqrt L$. At the second threshold $v/B=L^{7/2}/(\ln L)^3$, so the third entry in (1) is $\gg X$. In comparison the [previous bound (5)](../2026-12-24/two-separated-lengths-cannot-both-have-small-binary-counts.md#binary-subsets-in-short-intervals) at $\lceil X\rceil$ gave $X(\ln L/L)^{1/2}$ up to constants. At the second threshold it also gave only order $X(\ln L/L)^{1/2}$ from below.

For (1) take a marked factor of the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) at width $N$. A root $\alpha$ is a nontorsion algebraic unit of degree $d\asymp_K m$ by (1) of that note and the digit-box argument in the fourth root bound. The [log support bound (7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives $S_N(\alpha)\ll_K X$. As $\ln Z\asymp L$, the [inverse root and degree drop theorem](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#the-bound) applies with all scales comparable up to constants.

For transfer back to $x$ one needs an upper bound on the lifted support in terms of the prime support at the **short** length. When $S_v/v$ is small, take the same common lift construction at $v$. Its native polynomial is a multiple of the one at $N$ by [nesting under zero padding](../2026-12-24/two-separated-lengths-cannot-both-have-small-binary-counts.md#what-the-prime-lattice-gives-at-two-widths). Thus the same marked factor works, and (7) of the common lift gives $S_v(\alpha)\ll S_v$. At larger rates the term $v$ in (1) suffices. This proves the claim.

## Different selections in each row

Here is a finite inequality without the digit-box or long-count hypotheses. Let $x,y_1,\ldots,y_h$ be nonzero in any prime field. For each $j$ take a finite set $I_j$ of integer positions in an interval of $V$ consecutive integers, with arbitrary interval origins. Sort rows so that $k_j=|I_j|$ is nonincreasing and put $k_{h+1}=0$. For independent fair bits form

~~~math
 Y=\sum_{j=1}^h y_j\sum_{i\in I_j} B_{ji}x^i,\qquad
 D_W=\sum_{j=1}^h (k_j-k_{j+1})\ln|j A_W| .
~~~

Write $\mathcal H$ for Shannon entropy in nats. For **every** positive integer $W$,

~~~math
 \begin{aligned}
 \mathcal H(Y)&\ge D_W/(96(W+V-1)),
 \\ -\ln\max_z\Pr(Y=z)&\ge D_W/(96^2(W+V-1)).
 \end{aligned}                                                         \tag{3}
~~~

To prove this, move each row into $[0,V)$ by absorbing the origin into its multiplier. Give each cell $(j,i)$ in the full array $1\le j\le h$, $0\le i<W$ weight $y_j x^i$. The entropy of the sum of independent fair bits on a subset of cells is increasing and submodular. Indeed adding one independent summand increases entropy by its mutual information with the new sum, and adding independent noise can only decrease this information.

Order the cells by row and assign each cell its entropy increment when added to the preceding cells. For a subset, its entropy is at least the sum of these assigned increments over its cells by submodularity. Translate all the masks together by each shift $1-V,\ldots,W-1$, intersecting with the full array. Each translated and intersected subset has entropy at most $\mathcal H(Y)$ by common scaling and deletion. Every cell of row $j$ occurs exactly $k_j$ times.

Let $F_j$ be the full entropy through row $j$ and $F_0=0$. Summing the increments gives

~~~math
 (W+V-1)\mathcal H(Y)
 \ge \sum_j k_j(F_j-F_{j-1})=\sum_j(k_j-k_{j+1})F_j .
~~~

By the [Fourier and Hölder comparison](../2026-12-24/short-prefixes-with-large-digits-and-arbitrary-dilations.md#arbitrary-multipliers), the collision probability of the full first $j$ rows is at most $|jA_W|^{-1/96}$. Shannon entropy is at least minus the log collision probability by Jensen. This gives the first line of (3). For the second use the [binary support and peak inequality (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) on the masked sum itself.

## Two applications

Return to the assumptions of (1). Taking $h=1$ and $W=V=\lceil X\rceil$, any $k$ sites in the interval give at least

~~~math
           \exp\left(c_K k(\ln L/L)^{3/7}\right)
~~~

distinct ordinary sums, and the largest atom is at most the reciprocal of this expression for a suitable $c_K>0$. One can use the whole bound (1) at any other $W\le N$ in (3).

For $V\le mZ$ and $h\le t$ take $W=V$. The [digit estimate (2)](../2026-12-24/short-prefixes-with-large-digits-and-arbitrary-dilations.md#where-the-full-binary-count-is-reached) gives $\ln|jA_V|\gg_K V\ln(j+1)$. Thus (3) gives

~~~math
 -\ln\max_z\Pr(Y=z)\gg_K
             \sum_{j=1}^h k_j\ln(1+1/j)\gg\sum_{j=1}^h k_j/j .          \tag{4}
~~~

In particular for arbitrary caps $0\le c_i\le t$ take $`I_j=\{0\le i<V:c_i\ge j\}`$. The first sum on the right is exactly $\sum_i\ln(1+c_i)$. The log support of $Y$ is at least this large up to constants for every choice of multipliers. For equal multipliers it is at most this sum by counting digit vectors. This identifies the minimum over all nonzero row multipliers up to a factor depending only on $K$.

The factor in the first line of (2) still tends to zero. Neither (1) nor (4) establishes a uniform positive exponential rate for the full binary word.
