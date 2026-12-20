# Exact coverage just above the counting limit for geometric dilates

At an odd prime $p$ put $n=\lceil\log_2p\rceil$. Fix $x$ of multiplicative order at least $n$. Form

~~~math
   \begin{aligned}
     S&=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},
     &s&=|S|,& T&=\frac{\ln p}{\ln s},
     \\ A_t(y)&=S+yS+\cdots+y^{t-1}S,
     &N_t(y,z)&=\#\{a\in S^t:\ \sum_{j\lt t}a_j y^j=z\}.
   \end{aligned}
~~~

Each element of $S$ is counted once in a slot. The upper limit on the number of independent slots is $T$. We prove that just beyond $T$, almost every $y$ gives **every residue**, with a lower bound on the number of representations of even the least frequent target. The argument is uniform in $p,x$ and allows the distribution of the fair binary word to differ substantially from the uniform distribution on its support.

## The transition

For sufficiently large $T$ put $L=\ln T$, $\eta=(1+\ln\ln L)/L$. There is an absolute $C$ such that outside a proportion $O(Tn^{-1/4})$ of the $y\in\mathbb F_p^\times$, the following hold simultaneously.

- At every integer $1\le t\le(1-C\eta)T$, the map $S^t\to A_t(y)$ is injective.
- At every integer $t\ge(1+C\eta)T$,

~~~math
       \boxed{\displaystyle
        A_t(y)=\mathbb F_p,\qquad
        p^{-C'\eta}\frac{s^t}{p}\ \le\ N_t(y,z)
                     \ \le\ p^{C'\eta}\frac{s^t}{p}
                         \quad\text{for every }z\in\mathbb F_p.}        \tag{1}
~~~

Here $C'$ is also absolute. The [lower bound on the ordinary count](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#how-much-can-be-proved-without-assuming-growth) gives $T\ll(\ln n/\ln\ln n)^3$, so the exceptional proportion tends to zero. The first assertion is [simultaneous injectivity](independent-geometric-dilates-near-the-counting-limit.md#simultaneous-injectivity-with-varying-digit-ranges). The second strengthens the [density estimate for the image](mixing-ordinary-words-on-a-geometric-list-of-dilates.md#two-thresholds) to exact coverage.

There is also a pointwise result for actual fair words. Write $\mu$ for the law of one fair binary word, $a=-\ln\sum_z\mu(z)^2$, $T_2=(\ln p)/a$ and $\nu_{t,y}$ for the law of $\sum_{j<t}y^j X_j$ with independent $X_j$ of law $\mu$. Outside the same exceptional proportion, after increasing $C$ if necessary,

~~~math
        \boxed{\displaystyle
          \max_z |p\nu_{t,y}(z)-1|\le n^{-1/2}
                      \qquad(t\ge(1+C\eta)T_2).}                       \tag{2}
~~~

We have $T\le T_2\ll T$ by the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the [random mask estimate (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md). For every $y$ we have $p\max_z\nu_{t,y}(z)\ge p e^{-ta}$ by retaining identical tuples in the collision probability. Thus both thresholds are sharp to relative error tending to zero as $T$ grows.

## A product inequality for disjoint sets of positions

Independently at each position choose one of $m\ge3$ colors uniformly. Let $I_c$ be the set of sites of color $c$ and $I$ an independent-site mask of density $1/m$. For arbitrary nonnegative functions $f_c$ of a mask,

~~~math
       \boxed{\displaystyle
          \mathbb E\prod_{c=1}^m f_c(I_c)
                \le\prod_{c=1}^m\left(\mathbb E f_c(I)^2\right)^{1/2}.} \tag{3}
~~~

For a single position we may assume positive values by approximation and normalize the absent values to one. Write $v_c$ for the present values. The required inequality is

~~~math
          \left(\frac{\sum_c v_c}{m}\right)^2
                 \le\prod_c\frac{m-1+v_c^2}{m}.
~~~

Consider the ratio of the left side to the right on the closed positive orthant. At a nonzero finite boundary point increasing a zero coordinate increases the ratio, and the origin has ratio zero. If the largest coordinate tends to infinity, pass to a subsequence where the second largest is bounded or tends to infinity. In the latter case the ratio tends to zero. In the former its upper limit is at most $(m/(m-1))^{m-1}/m<1$. At a positive interior maximum with sum $V$ we have $v_c+(m-1)/v_c=V$ for each $c$. Two distinct values would already sum to $V$, impossible with the remaining positive entries. The common value must be one and the ratio there is one. This proves the inequality. Iterate over positions by conditioning on all but one, replacing each function by the square root of its conditional second moment at the removed position. This proves (3).

## Fourier estimates that use the whole orbit

Use $\widehat\lambda(\xi)=\sum_z\lambda(z)e^{2\pi\mathrm i\xi z/p}$, also for nonnegative measures of mass at most one. Fix a slot count $t$, an integer $0\le h<n$ and $m\ge3$. To each mask $J$ on $[0,n-h)$ assign a measure $\sigma_J$ supported on the corresponding binary readings, of mass at most one, such that

~~~math
              \sum_z\sigma_J(z)^2\le e^{-b}.
~~~

A zero measure is allowed. Let $J$ have independent sites of density $1/m$. Define

~~~math
  \begin{aligned}
       P_y(\xi)&=\mathbb E_J\prod_{j\lt t}
                                 |\widehat\sigma_J(y^j\xi)|^2,
       &W_y&=\sum_{\xi\ne0}P_y(\xi).
  \end{aligned}
~~~

For uniform nonzero $y$ the [polynomial root estimate](mixing-ordinary-words-on-a-geometric-list-of-dilates.md#counting-collisions-in-selected-columns) gives

~~~math
                   \mathbb E_y W_y\le 2t+p e^{-tb}.                    \tag{4}
~~~

Indeed equal tuples cost at most $e^{-tb}$ and unequal tuples collide at at most $t-1$ values of $y$. Multiplication by $p$ accounts for the sum over frequencies. This works conditionally on $J$ even though the same mask is used in every slot.

For a mask $I$ on the full word and $0\le l\le h$ put $`J_l(I)=\{i\in[0,n-h):i+l\in I\}`$. Write

~~~math
       f_\xi(I)=\frac1{h+1}\sum_{l=0}^h
                       \prod_{j\lt t}|\widehat\sigma_{J_l(I)}(x^l y^j\xi)|.
~~~

By Jensen's inequality, for a full independent-site mask $I$ of density $1/m$,

~~~math
 \begin{aligned}
    \mathbb E_I f_\xi(I)^2
      &\le G_y(\xi)=\frac1{h+1}\sum_{l=0}^h P_y(x^l\xi),
    \\ \sum_{\xi\ne0} G_y(\xi)&=W_y,\qquad
           \max_{\xi\ne0}G_y(\xi)\le\frac{W_y}{h+1}.
 \end{aligned}                                                       \tag{5}
~~~

The last inequality uses distinct powers of $x$. No independence between the shifted masks is required. Partition all positions into $m$ random colors as in (3). We get

~~~math
       \boxed{\displaystyle
        \sum_{\xi\ne0}\mathbb E\prod_{c=1}^m f_\xi(I_c)
             \le\sum_{\xi\ne0}G_y(\xi)^{m/2}
             \le W_y\left(\frac{W_y}{h+1}\right)^{m/2-1}.}             \tag{6}
~~~

Disjointness permits addition of legal binary words. Inequality (3) lets the estimate use the shift average on the entire interval for **each** color, even when no color contains a long consecutive block.

## Choosing the masks

Use $m=10$ and $h=\lfloor\sqrt n\rfloor$. In the support argument use $v=\ln s$ and let $v_J$ be the log number of distinct readings on $J$. In the fair word argument use $v=a$ and let $v_J$ be the negative log collision probability on $J$. In both cases

~~~math
                0\le v-\mathbb E v_J\le C_0\eta v .
~~~

For the full length in the first case use the [support retention estimate (5)](independent-geometric-dilates-near-the-counting-limit.md#retaining-the-projected-volume). In the second case use the [peak and entropy estimates (1) and (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) since the collision probability is at most the peak. The lattice cost there is comparable to $\ln s$ and $\ln(n/B)=L+O(1)$ for that cost $B$. Removing the last $h$ positions costs at most $h\ln 2=o(\eta v)$ in either case by the polylogarithmic bound on $T$. Adding a site at most doubles the support, and cannot decrease it. The collision probability decreases weakly by convolution and retains at least half its previous value by agreement at the new site.

Consequently changing the membership of a position changes $v_J$ by at most $\ln2$. The bounded differences inequality gives

~~~math
      \Pr(v_J\lt b)\le\exp(-c\eta^2 v^2/n)\le e^{-n^{1/2}},
                   \qquad b=(1-2C_0\eta)v ,                          \tag{7}
~~~

for large enough $T$. Here $v\gg n/T$ and $T\ll(\ln n)^3$. In a full random coloring require $v_{J_l(I_c)}\ge b$ for every color and every shift. Call this event $E$. Its probability is at least $1-10(h+1)e^{-\sqrt n}\ge1/2$ by (7).

Take $t=\lceil(1+C\eta)(\ln p)/v\rceil$, with $C$ sufficiently large. Thus $tb\ge\ln p$ and $t\ll T$. Set $\sigma_J=0$ for $v_J<b$. Otherwise use the uniform probability on the distinct readings or the law of the fair word, respectively. Both choices satisfy the collision hypothesis for (4). By (4) we have $W_y\le n^{1/4}$ outside a proportion $O(Tn^{-1/4})$ of $y$. At every remaining $y$ the right side of (6) is at most $n^{-3/4}$. Conditioning its left side on $E$ costs at most a factor two.

## From the Fourier sum to all residues

For the support test choose a coloring conditioned on $E$. Independently for each color choose a uniform shift $l_c\in[0,h]$. Use $t$ independent samples $Z_{c,j}$ from $\sigma_{J_{l_c}(I_c)}$, also independent across colors given the coloring and shifts. Form the tuple

~~~math
                    V_j=\sum_c x^{l_c} Z_{c,j}\quad (0\le j\lt t).
~~~

Each $V_j$ belongs to $S$ because the shifted readings use disjoint positions. Write $\lambda_y$ for the law of $\sum_{j<t}y^j V_j$. By the triangle inequality and averaging first over the shifts,

~~~math
           |\widehat\lambda_y(\xi)|
                      \le\mathbb E\left[\prod_c f_\xi(I_c)\mid E\right].
~~~

Thus the sum of absolute values at nonzero frequencies is at most $2n^{-3/4}$. Fourier inversion gives $\lambda_y(z)\ge(1-2n^{-3/4})/p$ for every residue. Given the coloring, shifts and all colors except the first, the tuple has maximum probability at most $e^{-tb}$ by the independent uniform choices of the first color. This bound persists under averaging. Hence

~~~math
          \min_z N_t(y,z)\ge (1-2n^{-3/4})e^{tb}/p
                                   \ge p^{-O(\eta)}s^t/p .
~~~

The last estimate uses $t\ln s=O(\ln p)$. For the upper bound fix all slots beyond $k=\lfloor(1-C\eta)T\rfloor$. By injectivity on the first $k$, each target has at most $s^{t-k}\le p^{O(\eta)}s^t/p$ representations, using $1/T=o(\eta)$. The exceptional proportion for injectivity is absorbed in $O(Tn^{-1/4})$. Each additional independent slot averages the normalized counts $N_t(y,z)/s^t$ over translations, so both bounds persist. This proves (1).

For fair words, at any coloring in $E$ and any choices of shifts, discard every bit outside the shifted masks in each slot. These masks are disjoint. The discarded independent bits contribute Fourier factors of modulus at most one, giving

~~~math
          |\widehat\nu_{t,y}(\xi)|
             \le\prod_c\prod_{j\lt t}
                      |\widehat\sigma_{J_{l_c}(I_c)}(x^{l_c} y^j\xi)|.
~~~

The left side is fixed, even though we are choosing masks after conditioning. Average over independent shifts and then over the coloring on $E$. The same bound (6) yields a sum of absolute values at most $2n^{-3/4}$. Fourier inversion proves (2) at this $t$. Additional slots can only decrease the error.

The estimates identify what happens if $T$ can be arbitrarily large. They do not bound $T$ by a constant. In particular, an argument using a missing residue above the threshold must account for the fact that almost every geometric list already covers the whole field there.

## A smaller exceptional set

The exceptional proportion in (1) and (2) can be taken to be $n^{-1+o(1)}$ as $T\to\infty$, with a change of absolute constants. Set

~~~math
           m=\lfloor\ln L\rfloor,\qquad
           h=\lfloor\eta n/T\rfloor .
~~~

The retention bounds still cost $O(\eta v)$ since $\ln m\le\ln\ln L$ and $h\ll\eta v$. The union bound in (7) now costs $m(h+1)e^{-\sqrt n}=o(1)$. With $b$ adjusted as before, restrict to $W_y\le(h+1)n^{-6/m}$. By (4) the exceptional proportion is at most

~~~math
          O\left(T^2\eta^{-1} n^{-1+6/m}\right)=n^{-1+o(1)}
~~~

as an upper bound, using the polylogarithmic bound for $T$. The right side of (6) is at most $(h+1)n^{-3}$. This is enough for both conclusions, including after conditioning on $E$.
