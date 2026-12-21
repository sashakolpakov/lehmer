# A Gaussian upper bound on each slice of the collision integral

## The error after normalizing on each interval

Let $Q$ be a monic integer polynomial of degree $d\ge1$ with unit constant term. For $j\ge d$ let $T_j$ be the lattice of its fitting shifts in width $j$, including all integer combinations. Take $d<m<n$, put $T=T_n$, and assume

* every rank-$`r`$ sublattice of the dual of $T_m$ in its span has determinant at least $e^{-\lambda r}$,
* $\ln(\det T_{m+1}/\det T_m)\le\lambda$.

Take $\lambda>0$ and $m/n$ sufficiently small. For any lattice $T\subseteq\Lambda\subseteq\mathbb Z^n$, let $C$ be the probability that the difference of two independent fair binary words belongs to $\Lambda$. Write $`D=(\mathrm{span}\,T)^\perp`$, $\Pi$ for projection onto $D$, and $\Gamma=\Pi\Lambda$. Define

~~~math
      \mathcal G=\frac{1}{\pi^{d/2}\det T}
                          \sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}.
~~~

**Theorem.** With absolute constants,

~~~math
    \boxed{\displaystyle
            \ln(C/\mathcal G)\le
               O\left(m e^{-c n/m}+n e^{-c/\lambda}\right).}           \tag{1}
~~~

The [previous comparison (5)](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) paid a cost proportional to $d$ from changing the weights on a starting interval and summing over displacements. Here we compare frequencies with each fixed projection onto $`\mathrm{span}\,T`$. We normalize a separate Gaussian for each starting interval before averaging.

## The cost of a single projection

Use the Fourier description in [the Gaussian formula (3)](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#matching-two-gaussian-samples-in-the-same-boxes). Put

~~~math
  R=D\cap\mathbb Z^n,\qquad
  D'=\{v\in D:\langle v,\Gamma\rangle\subseteq\mathbb Z\}.
~~~

Use counting measure in the lattice directions of $D'$ and Euclidean measure on its continuous factor. Write $V$ for the volume of $D'/R$. Then $C$ is the integral of the product of $\cos^2(\pi y_i)$ on $D'/R$ with Haar probability, and

~~~math
       \mathcal G=V^{-1}\int_{D'} e^{-\pi^2\|v\|^2}\,dv.
~~~

The phases in the centered half-open cube have projections $z$ onto $`\mathrm{span}\,T`$ lying in $T^\vee$. In fact $(1-\Pi)\mathbb Z^n=T^\vee$ since $T$ is primitive by monic division, so every integral functional on $T$ extends to $\mathbb Z^n$. For each $z$ choose $l_z\in\mathbb Z^n$ projecting to $z$. The slice is the intersection of the half-open cube with $l_z+D'$. Different choices of $l_z$ differ by $R$. To see the normalization, split a fundamental domain in $D'$ by the integer translates of the centered cube. For a given $z$, translate the pieces with centers in $-l_z+R$ back into the cube. The translated fundamental domains tile $l_z+D'$, so the slice measure is the translate of $dv/V$. The half-open convention includes any atoms on faces.

Put $p(u)=\pi^4u^4/6$ and let

~~~math
    M_z=\min_{\substack{y\in z+D\\|y_i|\le1/2}}
            \left(\pi^2\|y\|^2+\sum_i p(y_i)\right),
~~~

with value infinity on an empty intersection. We claim that

~~~math
                         C/\mathcal G\le\sum_{z\in T^\vee}e^{-M_z}.    \tag{2}
~~~

For $|u|\le1/2$, $\cos^2(\pi u)\le e^{-\pi^2u^2-p(u)}$ by integrating $\tan v\ge v+v^3/3$ on the positive half interval. For a minimizer $y_z$ the objective at any other feasible $y$ is at least $`M_z+\pi^2\|y-y_z\|^2`$ by convexity of the quartic and the first variation along the segment. The integral of this Gaussian on $l_z+D'$ is at most the centered integral on $D'$ since $l_z-y_z\in D$ and translated lattice Gaussian sums are maximal at zero by Poisson summation. This proves (2).

## Enlarging the slices

Set $b=4\pi^2/5$, $q=n/(10m)$ and $\delta=1/500$. Choose $I$ uniformly from the intervals of length $m$. Put $a_i=q$ on $I$ and $a_i=1$ elsewhere. Write

~~~math
  B_I(y)=b\sum_i a_i y_i^2,\qquad
  H_I=\int_D e^{-B_I(g)}\,dg,
  \qquad
  \rho(u)=
  \begin{cases}
   1& |u|<1/2-\delta,
   \\ 1/2& 1/2-\delta\le|u|\le1/2+\delta,
   \\ 0& |u|>1/2+\delta .
  \end{cases}
~~~

Two useful facts are

~~~math
    \sum_{l\in\mathbb Z}\rho(u-l)e^{-b(u-l)^2}
             \le e^{-b\mathrm{dist}(u,\mathbb Z)^2},
 \qquad
    \rho(u+v)\ge e^{-p(u)}
         \quad(|u|\le1/2,\ |v|\le\delta).
~~~

Indeed the two lifts in an overlap each have weight $1/2$, and $p(1/2-2\delta)>\ln2$.

Let $G$ on $D$ have density $e^{-B_I(g)}/H_I$ in Euclidean measure. Uniformly in $I$,

~~~math
                   \Pr(\|G\|_\infty\le\delta)
                      \ge\exp(-O(n e^{-c/\lambda})).                  \tag{3}
~~~

In fact $`\|\Pi e_i\|^2\le1-e^{-2\lambda}\le2\lambda`$. Each position is the endpoint of some interval of length $m+1$ since $n\ge2m+1$. Restricting to that interval and projecting off its fitting shifts bounds the squared projection from above. The endpoint value there is $1-(\det T_m/\det T_{m+1})^2$ by the complementary Gram determinants of the remainder columns. Thus each coordinate variance of $G$ is $O(\lambda)$ since $`B_I(g)\ge b\|g\|^2`$. Round the coordinates of $G/\delta$ to the nearest integers. The entropy of each rounded coordinate is $O(e^{-c/\lambda})$ by the Gaussian tail bound, for instance by comparison with the law proportional to $e^{-|l|/\lambda}$ on the integers. By subadditivity the full label has entropy $O(n e^{-c/\lambda})$. Two independent draws match labels with probability at least the exponential of minus this entropy. Their difference divided by $\sqrt2$ has the original law, proving (3).

For each feasible $z$ integrate on the translate $y_z+D$ and restrict to $y=y_z+g$ with $`\|g\|_\infty\le\delta`$. Pairing $g,-g$ cancels the linear term of $B_I$ in the geometric mean. Hence

~~~math
 \frac1{H_I}\int_{z+D} e^{-B_I(y)}
                     \prod_{i\notin I}\rho(y_i)\,dy
 \ \ge\ \exp\left(-B_I(y_z)-\sum_i p((y_z)_i)-O(n e^{-c/\lambda})\right).
~~~

Each position lies in $I$ with probability at most $2m/n$. Thus $`\mathbb E_I B_I(y_z)\le b(1+2qm/n)\|y_z\|^2\le\pi^2\|y_z\|^2`$. Average the last inequality and apply Jensen to the exponential. By (2) we obtain

~~~math
 \frac C{\mathcal G}\le e^{O(n e^{-c/\lambda})}
    \mathbb E_I\left[
       \frac1{H_I}\sum_{z\in T^\vee}\int_{z+D}
              e^{-B_I(y)}\prod_{i\notin I}\rho(y_i)\,dy\right].        \tag{4}
~~~

The denominator is **inside** the average. There is no comparison between determinants for different intervals.

## Bounding each normalized integral

Write $v_i$ for the remainder columns of the powers modulo $Q$. The map $s\mapsto(v_i^{\mathsf T}s)_i$ identifies $\mathbb R^d$ with $D$ and $\mathbb Z^d$ with $R$ by the first $d$ columns. Its Jacobian cancels in (4). Write each affine space as $l_z+D$ and split $D$ into cells modulo $R$. The translates run over $\mathbb Z^n$ exactly once. By the bound on the periodization of $\rho$, the expression in brackets is at most

~~~math
   \frac{Z_n}{(\pi/b)^{d/2}/\sqrt{\det G_n}},\qquad G_n=\sum_i a_i v_i v_i^{\mathsf T},
~~~

where

~~~math
 Z_n=\int_{\mathbb T^d}
  \prod_{i\in I}\left(\sum_{l\in\mathbb Z}
                     e^{-bq(v_i^{\mathsf T}s-l)^2}\right)
  \prod_{i\notin I} e^{-b\mathrm{dist}(v_i^{\mathsf T}s,\mathbb Z)^2}\,ds.
~~~

Start at $I$ and add neighbors, always keeping an interval. At size $j$ use just the included sites in $G_j,Z_j$. At $m$ Fourier expansion and Poisson summation give

~~~math
   Z_m=(\pi/(bq))^{m/2}\sum_{v\in T_m}e^{-\pi^2\|v\|^2/(bq)}
       =\frac{(\pi/b)^{d/2}}{\sqrt{\det G_m}}
                           \sum_{u\in T_m^\vee}e^{-bq\|u\|^2}.
~~~

Here $\sqrt{\det G_m}=q^{d/2}\det T_m$ since translation acts unimodularly in the power basis. The last sum is at most $\exp(O(m e^{-c q}))$ by the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^\lambda T_m^\vee$.

For a new column $v$, put $u=v^{\mathsf T}G_j^{-1}v$ and $r=\tfrac12\ln(1+u)$. Comparing with the nearest $m$ old columns at weight one gives $u\le e^{2\lambda}-1$ by the same Gram identity. The [truncated comparison (1) and (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) gives

~~~math
                   -\ln(Z_{j+1}/Z_j)\ge\Phi_b(r)
                                     \ge r-O(e^{-c/\lambda}).
~~~

To check the old factors on $I$, move at velocity $G_j^{-1}v/u$ along the new phase $t$. Multiply the old integrand by $\exp(bt^2/u)$. For each fixed choice of lifts on $I$ the result is a supremum of exponentials of affine functions of $t$ over the other lifts. Summing over the choices on $I$ preserves convexity. After integration over the zero fiber there is also evenness, giving the comparison with the truncated density proportional to $e^{-bt^2/u}$ on $[-1/2,1/2]$.

Since $r=\tfrac12\ln(\det G_{j+1}/\det G_j)$, telescoping bounds the normalized integral by $\exp(O(m e^{-cq}+n e^{-c/\lambda}))$. Inserting this into (4) proves (1).
