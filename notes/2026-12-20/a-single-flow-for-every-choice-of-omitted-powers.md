# A single flow for every choice of omitted powers

Let $p$ be an $n$-bit prime, $x$ a nonzero residue, $x_i=x^i$ for $0\le i<n$, and $A$ the set of their ordinary subset sums. Write $m\to\infty$, $L=\ln m=o(n)$ and $D=\ln p/L$. Throughout assume that for every fixed $c>0$,

~~~math
           \ln\frac{|\lfloor cm\rfloor A|}{|mA|}
                                =D\ln c+o(D).                         \tag{1}
~~~

This follows when the [normalized Abel average](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) on eligible powers tends to $\ln2$.

## A pointwise conclusion

There are positive weights $\omega_i$ with

~~~math
      \sum_i\omega_i=d\sim D,\qquad
      \omega_*=\max_i\omega_i=o(1).
~~~

For every sequence $\eta>0$ tending to zero there are functions $f_i:\mathbb F_p\to[0,1]$ on the directed edges $y\to y+x_i$ satisfying the following two properties simultaneously. Write $`\|a\|_\omega^2=\sum_i\omega_i a_i^2`$ for a real vector $a$.

* **Divergence.** For every set $J$ of omitted directions with $\sum_{i\in J}\omega_i\le\eta d$ and every $`y\in mA+\{\sum_i a_i x_i:a\in\mathbb Z^n,\ \|a\|_\omega\le\eta m\sqrt d\}`$,

~~~math
        \boxed{\displaystyle
          \sum_{i\notin J}\big(f_i(y)-f_i(y-x_i)\big)
                         \ge (1-o(1))\,d/m.}                          \tag{2}
~~~

* **Stability.** For every $y\in\mathbb F_p$, every $i$ and every integer vector $a$ of norm $`\|a\|_\omega\le\eta m`$,

~~~math
              \left|f_i\left(y+\sum_j a_j x_j\right)-f_i(y)\right|
                                      =o(1).                         \tag{3}
~~~

All errors are uniform. The weights are fixed before $\eta$ is chosen. In (2) the omitted directions may even depend on the vertex when evaluating the inequality. When using (2) to bound cuts in a fixed graph we take the same $J$ at every vertex.

For example, given any $r$ with $`r\omega_*=o(D)`$, the same functions work after omitting **any** $r$ directions. We may still test on the original domain $mA$ and on its translates by digit vectors in $[-m,m]^n$ supported on any $r$ positions. Indeed take $\eta$ sufficiently slowly decreasing to dominate both $`r\omega_*/d`$ and its square root. The omitted and translating positions need not agree. This includes $r=O(D)$ and some $r$ with $r/D\to\infty$. The [earlier deletion inequality](removing-directions-and-comparing-neighboring-power-lists.md#removing-directions-without-shrinking-the-domain) gives separate minimum boundary estimates for $r=o(D)$.

## A bounded flow on each translate

Use [the projected cube in Lewis coordinates](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) for (1), with $d$ the dimension and $\mathbb T=\mathbb R^d/\Gamma$ the flat torus in those coordinates. We recall exactly the facts used. There is an additive map $\phi:\mathbb F_p\to\mathbb T$ such that $\phi(x_i)=v_i\bmod\Gamma$, where

~~~math
        v_i=\omega_i u_i,\qquad \|u_i\|_2=1,\qquad
        \sum_i\omega_i u_i u_i^{\mathsf T}=I_d .
~~~

The weights satisfy the claimed estimates by (4)–(6) there. Under the maximal Abel assumption the [width estimate (5)](shift-invariance-of-the-directional-profile-at-full-width.md#the-projection-and-the-parameter) further gives $`\omega_*\ll\sigma`$, so the omission range includes every $r=o(D/\sigma)$. In particular

~~~math
                 \left\|\sum_i a_i v_i\right\|_2
                                      \le\|a\|_\omega,               \tag{4}
~~~

by Cauchy–Schwarz against any unit vector. The image of $mA$ is in the image of $Q=\sum_i[0,m]v_i$. Denote the latter image by $Q_0$ and use distance in the flat torus.

For fixed $0<\epsilon<1$ let $Q_\epsilon$ be the closed $\epsilon m\sqrt d$ neighborhood of $Q_0$. Uniformly in $z\in\mathbb T$, for every nonempty $`W\subseteq\{y:z+\phi(y)\in Q_\epsilon\}`$ the [thickened projection estimate (9)](long-gaps-from-lifts-in-lewis-coordinates.md#multiplicity-in-a-thickened-projection) gives

~~~math
         \sum_i |(W+x_i)\setminus W|\ge b|W|,\qquad
         b=\frac dm\left(\frac{\exp(-C\epsilon^{2/3})}{1+2\epsilon}
                                              -o_\epsilon(1)\right).   \tag{5}
~~~

In particular $\phi$ is injective eventually. Otherwise it is zero by primality, so at $z=0$ the full group contradicts (5).

There exist measurable $F_i:\mathbb T\to[0,1]$ such that

~~~math
        \sum_i(F_i(z)-F_i(z-v_i))\ge b
                                  \qquad(z\in Q_\epsilon).           \tag{6}
~~~

In each coset of $\phi(\mathbb F_p)$ use one source edge of capacity $b$ to every vertex inside $Q_\epsilon$, unit capacities for all listed edges starting inside, and a common sink at the exterior vertices. Every cut has capacity at least the total source capacity by (5). Max-flow min-cut gives the flow, extended by zero on edges starting outside. For measurability take the first point of each finite coset in the lexicographic ordering of representatives in a half-open fundamental parallelepiped. Relative to that origin the set of interior vertices has only finitely many possible patterns. Fix one flow for each pattern.

## Cutting off and averaging

Let $\chi$ be one on $Q_{\epsilon/2}$, zero outside $Q_\epsilon$, and linear in the distance to $Q_0$ between them. Put $G_i=\chi F_i$. On the entire torus,

~~~math
     \sum_i (G_i(z)-G_i(z-v_i))
       \ge b\,\chi(z)-\frac{2\sum_i\|v_i\|_2}{\epsilon m\sqrt d}
       = b\,\chi(z)-\frac{2\sqrt d}{\epsilon m}.                      \tag{7}
~~~

Indeed the difference between the left side and $\chi(z)$ times the old divergence is a sum of terms $(\chi(z)-\chi(z-v_i))F_i(z-v_i)$. The cutoff is needed to control the possible negative divergence outside the region.

Let $N$ be a centered Gaussian in $\mathbb R^d$ with covariance $s^2 I_d$, $s=\epsilon m/8$. Define

~~~math
              H_i(z)=\mathbb E G_i(z+N),\qquad f_i(y)=H_i(\phi(y)).
~~~

Shifting this Gaussian by a vector $v$ changes its law in total variation by at most $`\|v\|_2/s`$. For instance integrate the absolute density derivative along the shift and use the one-dimensional Gaussian first absolute moment. Therefore

~~~math
        |H_i(z+v)-H_i(z)|\le \frac{8\|v\|_2}{\epsilon m},
       \qquad |H_i(z)-H_i(z-v_i)|\le\frac{8\omega_i}{\epsilon m}.       \tag{8}
~~~

If $z$ is within $\epsilon m\sqrt d/4$ of $Q_0$, then $\mathbb E\chi(z+N)\ge1-O(1/d)$. Indeed $`\|N\|_2^2/s^2`$ has mean $d$ and variance $2d$, and $`\|N\|_2\le 2s\sqrt d`$ suffices. Use (7) and subtract the missing terms using (8). For these $z$,

~~~math
         \sum_{i\notin J}(H_i(z)-H_i(z-v_i))
             \ge b(1-O(1/d))-\frac{2\sqrt d}{\epsilon m}
                            -\frac{8\sum_{i\in J}\omega_i}{\epsilon m}.
~~~

Finally let $\epsilon$ decrease to zero sufficiently slowly that (5) holds with $o_\epsilon(1)=o(1)$, $\epsilon\sqrt d\to\infty$ and $\eta/\epsilon\to0$. This is a diagonal choice from the fixed-$`\epsilon`$ bounds. Now (4) and the last inequality give (2). Equations (4) and (8) give (3). The averaging takes place on the continuous torus, so there is no cost proportional to the number of generators in the translation bound.

## Consequence for cuts

Write $X_\eta$ for the enlarged domain in (2). Summing over any nonempty $W\subseteq X_\eta$ cancels all internal flows. Thus

~~~math
            \sum_{i\notin J}|(W+x_i)\setminus W|
                           \ge(1-o(1))\frac Dm |W| .                  \tag{9}
~~~

In particular the normalized minimum on $X_\eta$ after any such deletion is asymptotic to $D/m$. The reverse bound uses $W=mA$ and the [whole-set upper bound (1)](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#finite-comparison-at-one-cap). The pointwise properties (2) and (3) also give [simultaneous separation of opposite boundary edges](a-matching-of-opposite-boundary-edges-at-short-distances.md).
