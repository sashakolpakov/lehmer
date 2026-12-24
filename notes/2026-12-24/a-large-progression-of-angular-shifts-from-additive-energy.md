# A large progression of angular shifts from additive energy

## Statement

Let $\alpha$ be a nontorsion algebraic unit of sufficiently small log Mahler measure $H$, and put $L=\ln(1/H)$, $S=L^{3/5}$. Use the [contracting projection and fourth moment](a-uniform-rate-below-the-transition-by-additive-energy.md#the-fourth-moment-and-the-size-of-the-grid)

~~~math
 v=\frac{\Pi e_0}{1-e^{-2H}},\qquad
         \rho=H\sum_{j\ge1}v_j^4,\qquad M=1+\ln(1/\rho).
~~~

Assume $\rho\ge L^{-4}$. We construct positive integer shifts $`m_i`$ and integer lengths $`T_i\ge2`$, $`0\le i<r`$, such that the sums $`\sum_i l_i m_i`$ are distinct over $`0\le l_i<T_i`$ and

~~~math
 \boxed{\displaystyle
        r\ll M^6,\qquad
        \exp(L-O(MS))\le\prod_i T_i\le\exp(L+O(M^7)).}                \tag{1}
~~~

Put $`\epsilon_i=e^{-S}/T_i`$ and number the shifts so that $`m_0/\epsilon_0`$ is maximal. There is a conjugation-invariant set of contracting conjugates, of total log mass $`h=\sum_z-\ln|z|`$, with

~~~math
 \boxed{\begin{aligned}
          h&\ge H\exp(-O(M^7)),
          \\ \mathop{\mathrm{dist}}(m_i\arg z,2\pi\mathbb Z)
                     &\le\epsilon_i\qquad\text{for every selected }z
                            \text{ and every }i,
                \\ m_0\max_b h_b&\le\epsilon_0 .
 \end{aligned}}                                                      \tag{2}
~~~

Here $`h_b`$ is the selected mass nearest the angle $`2\pi b/m_0`$. In particular the product of the lengths is $\exp((1+o(1))L)$, and $h/H\ge\exp(-o(L/\ln L))$. We use turns for the argument on the circle in the proof, converting to radians in (2).

## Many simultaneous approximate periods

Let $B$ be the finite Blaschke product of the contracting conjugates normalized to be positive at zero, and put $`F(x)=|1-B(e^{2\pi\mathrm i x})|^2`$ on $\mathbb R/\mathbb Z$. Take the [set of bins $`B_0`$ from the additive energy argument](a-uniform-rate-below-the-transition-by-additive-energy.md#locating-a-grid-and-returning-to-the-roots). It has the following properties for all positive integers $k$.

~~~math
 \begin{aligned}
      F&\gg\rho\quad\text{on }B_0,\qquad |B_0|\ge H e^{-O(M^7)},
      \\ |kB_0|&\le k(2k+1)^{O(M)}H e^{O(M^{13})} .
 \end{aligned}                                                       \tag{3}
~~~

In fact every bin used meets the original level set and has oscillation at most half the threshold. Here $`kB_0`$ denotes the sumset. Only the argument through (3) is needed from that note.

For the probability density $`f=\mathbf1_{B_0}/|B_0|`$ take $k=\lceil e^{24S}\rceil$. By (3), Parseval and Cauchy–Schwarz,

~~~math
  \sum_{j\in\mathbb Z}|\widehat f(j)|^{2k}
       =\|f^{*k}\|_2^2\ge |kB_0|^{-1}\ge\exp(L-O(MS)),\qquad
  \sum_j|\widehat f(j)|^2\le\exp(L+O(M^7)).
~~~

We used $M\le1+4\ln L$, so $M^{13}=o(S)$. The contribution to the first sum from $`|\widehat f(j)|<1-e^{-20S}`$ is at most $\exp(-(2k-2)e^{-20S})$ times the second sum, hence negligible. Thus at least $\exp(L-O(MS))$ integers $j$ satisfy
$`\|e^{2\pi\mathrm i jx}-c_j\|_{L^2(f)}\le\sqrt2 e^{-10S}`$ for suitable constants $`|c_j|=1`$, by taking phases of the means. Retain a subset with the constants in a common arc of length at most $e^{-10S}$, at a loss of a factor $O(e^{10S})$. Subtract one fixed index of this subset from all its members.

More explicitly, set

~~~math
         \Lambda(t)=\left\{j\in\mathbb Z:
              \|e^{2\pi\mathrm i jx}-1\|_{L^2(f)}\le t\right\}.
~~~

The differences just obtained lie in $\Lambda(e^{-9S})$ by the triangle inequality. Conversely for $t\le1/2$ each $j\in\Lambda(t)$ has $`|\widehat f(j)|\ge1-t`$, giving an upper cardinality bound. Therefore

~~~math
      \exp(L-O(MS))\le |\Lambda(t)|\le\exp(L+O(M^7))
                        \qquad(e^{-9S}\le t\le e^{-7S}).
~~~

Since $\Lambda(t)+\Lambda(t)\subseteq\Lambda(2t)$, among the $\gg S$ successive doublings in this interval there is a set $X=\Lambda(t)$ with $`|X+X|\le e^{O(M)}|X|`$. Indeed the sum of the log cardinality increases is $O(MS)$.

By [Sanders, Theorem 1.1](https://arxiv.org/pdf/1011.0107#page=1) applied to $X,X$ in the integers, $2X-2X$ contains a proper symmetric progression of dimension $O(M^6)$ and cardinality at least $`\exp(-O(M^7))|X|`$. The finite subgroup is trivial. Drop any zero lengths and reflect generators to make them positive. Keep the nonnegative half of each parameter interval, losing at most a factor $2^{O(M^6)}$. Thus (1) holds and every element of the resulting box lies in $\Lambda(4t)$, by symmetry and the triangle inequality. If the progression is given with an overall translate, subtract its center first, replacing $4t$ by $8t$. Both bounds are below $e^{-6S}$.

## From multiples to narrow arcs

For each $i$ all the multiples $`l m_i`$ with $`0\le l<T_i`$ belong to this box. For $T\ge2$ one has

~~~math
   \frac1T\sum_{0\le l\lt T}|e^{2\pi\mathrm i l y}-1|^2
               \gg \min(1,T^2\|y\|_{\mathbb R/\mathbb Z}^2).
~~~

Indeed for $`\|y\|\le1/T`$ use $1\le l\le T/2$ and the chord bound. For $`\|y\|\ge1/T`$ the mean of the exponentials has modulus at most $`1/(2T\|y\|)\le1/2`$ by geometric summation. Average with $`y=m_i x`$ against $f$. It follows that

~~~math
 \int \min(1,T_i^2\|m_i x\|^2) f(x)\,dx\ll e^{-12S}.
~~~

Outside a set of $f$-probability $O(r e^{-6S})=o(1)$ we therefore have simultaneously

~~~math
                      \|m_i x\|\le e^{-3S}/T_i
                               \qquad(0\le i\lt r).                    \tag{4}
~~~

The points in $`B_0`$ satisfying (4) carry $F$-integral at least $H\exp(-O(M^7))$ by (3).

## Transferring the estimates to the roots

Write $`m=m_0`$, $`s=\epsilon_0/100`$ and $`w=e^{-3S}/T_0`$. At each center $b/m$ take the short arc of radius $w/m$ and the longer arc of radius $s/m$. Retain only centers whose short arc meets the simultaneous set (4). This condition respects conjugation. Discard any such center whose longer arc contains contracting roots of total log mass greater than $s/m$. There are at most $mH/s$ discarded centers and their short arcs cost at most $8Hw/s$ in the $F$-integral since $F\le4$. As $w/s=100 e^{-2S}$, the union $I$ of the remaining short arcs still has

~~~math
                           \int_I F\ge H e^{-O(M^7)} .                \tag{5}
~~~

Select all contracting roots with angles in turns in the remaining longer arcs. For each such root choose a point $x$ of (4) in the corresponding short arc. The angular distance in turns between $x$ and the root is at most $(s+w)/m$. By maximality of $`m/\epsilon_0`$,

~~~math
   \mathop{\mathrm{dist}}(m_i\arg z,2\pi\mathbb Z)
        \le2\pi\left(\frac{e^{-3S}}{T_i}
                     +\frac{m_i}{m}(s+w)\right)
        \le 2\pi\epsilon_i(2 e^{-2S}+1/100)\le\epsilon_i .
~~~

The cell mass bound in (2) follows directly from the discarding rule.

Finally factor $B$ as the product for the selected roots and the product for all other roots, normalizing both at zero. The squared distance from one of the first product has integral $2(1-e^{-h})\le2h$. For the other product the [far-factor estimate (5)](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#returning-from-the-boundary-to-the-zeros) bounds that integral over $I$ by $O(Hw/s)$. To see the dependence on these two widths, use the intermediate arcs of radius $s/(2m)$. The total variation of this squared distance there is $O(mH/s)$ by integrating the individual Poisson kernels outside distance $s/(2m)$ from each unselected root angle. Its integral on the full circle is at most $2H$. Comparing the value on each short arc to the mean on its intermediate arc plus the variation there gives the stated bound. Thus $`\int_I F\le4h+O(Hw/s)`$. By (5) this gives the remaining assertion of (2).
