# The secondary cusp of the polynomial score series

Let $P$ be a monic nonconstant polynomial over $\mathbb C$. Write $H=\log M(P)$ and $L(F)=\sum_i |[X^i]F|$. The polynomial $P^{[j]}$ has the $j$th powers of the roots of $P$ as roots with multiplicities. For $q=e^{2\pi iz}$ consider the [source score series](logarithmic-prime-widths-for-sparse-coefficient-scores.md) with its leading Eisenstein term removed,
~~~math
 R_P(z)=\sum_{31\nmid j} b_j\frac{q^j}{1-q^j},
 \qquad b_j=\log L(P^{[j]})-jH .
~~~
Indeed the nonconstant coefficients subtracted from the score series are those of $H(31E_2(31z)-E_2(z))/24$. The following result holds in arbitrary degree and with arbitrary coefficient support.

Let $u$ be the number of roots on the unit circle, counted with multiplicity. There exists $B_P\ge0$ such that
~~~math
 \lim_{y\downarrow0}\frac{2\pi y}{\log(1/y)}R_P(iy)=B_P .
 \tag{1}
~~~
If $u>0$, then $(30/31)\log2\le B_P\le (30/31)u\log2$. If in addition all the neutral roots are simple and no quotient of distinct neutral roots is a root of unity, the stronger bound is
~~~math
                       B_P\ge \frac{30}{31}\log(u+1).                  \tag{2}
~~~
When $u=0$, the coefficient in (1) vanishes and the exact simple-pole limit is
~~~math
             \lim_{y\downarrow0}2\pi y R_P(iy)
                   =\sum_{31\nmid j}\frac{b_j}{j}.                    \tag{3}
~~~
The right side of (3) is strictly positive for every nonmonomial $P$. Thus the secondary cusp detects the presence of neutral roots. It also bounds their number in the class without torsion quotients.

## The torus average

List the neutral roots as $w=(w_1,\ldots,w_u)$. Put
~~~math
 \phi(v)=\log L\left(\prod_{i=1}^u(X-v_i)\right),\qquad
 K=\overline{\{w^{31j}:j\in\mathbb Z\}}\subset(S^1)^u .
~~~
For $u=0$ take $\phi=0$. With $\mu_K$ normalized Haar measure, the coefficient is
~~~math
          B_P=\frac1{31}\sum_{a=1}^{30}
                      \int_K\phi(w^a h)\,d\mu_K(h).                    \tag{4}
~~~
To see this, normalize $P^{[j]}$ by $M(P)^j$. Each exterior-root factor becomes, up to a scalar of modulus one, $1-X/\alpha^j$ and tends to $1$ exponentially in coefficient length. Each interior-root factor tends to $X$ exponentially. The neutral factors have uniformly bounded coefficient length. Multiplying gives
~~~math
             b_j=\phi(w^j)+O_P(e^{-c_P j}) .
~~~
Factors that are already equal to $X$ cause no error. Both lengths before taking logarithms are at least one, by the Mahler inequality for the first and the leading coefficient for the second. Also $b_j\ge0$. Each progression $j\equiv a\bmod31$ equidistributes in $w^aK$, by the geometric-series identity for characters and uniform trigonometric approximation. The function $\phi$ is continuous. Hence $B_P$ is the Cesàro mean of $\mathbf1_{31\nmid j}b_j$. For $u>0$ the constant and leading coefficients each have modulus one, and multiplication gives the upper length bound $2^u$.

For (2), let $T=K^\circ$ be the identity component of $K$. On every coset $vT$ the coordinates are $v_i\chi_i$ for characters $\chi_i$ of $T$. They are pairwise distinct. Indeed a quotient trivial on $T$ has finite image on $K$, forcing $(w_i/w_j)^{31}$ to be torsion. In a lattice basis of the character group of $T$, choose a primitive integral linear functional taking distinct values on the $\chi_i$. For each $1\le m\le u$, the product of the $m$ characters of largest values is then the unique highest term in the $m$th elementary symmetric polynomial $e_m(v_1\chi_1,\ldots,v_u\chi_u)$. Its coefficient has modulus one. Integrate in the circle direction of that functional first. After a monomial shift, univariate Jensen bounds the mean logarithm from below by the logarithm of the leading coefficient modulus, which is zero for every choice of the other circle variables. Thus each $e_m$ has nonnegative mean logarithm on $T$, as does $e_0=1$. The case $u=1$ needs no functional.

Apply Jensen to the convex function $(t_0,\ldots,t_u)\mapsto\log\sum_m e^{t_m}$ with $t_m=\log|e_m|$. These logarithms are integrable by the preceding Jensen argument and their uniform upper bounds. Directly,
~~~math
              \int_{vT}\phi\,d\mu_{vT}
                \ge \log\sum_{m=0}^{u}\exp
                     \left(\int_{vT}\log|e_m|\,d\mu_{vT}\right)
                \ge \log(u+1).
~~~
Averaging over the finitely many component tori in (4) proves (2).

## Passage to the cusp and obstruction to exact quasimodularity

Put $t=2\pi y$. The sequence $b_j$ is bounded. Uniformly for $tj\le1$ one has $1/(e^{tj}-1)=1/(tj)+O(1)$. The sum over $j>1/t$ is $O_P(1/t)$ by exponential decay of this kernel. Therefore
~~~math
 tR_P(iy)=\sum_{j\le 1/t,\ 31\nmid j} b_j/j +O_P(1).
~~~
Partial summation of the Cesàro mean gives (1). If $u=0$, the $b_j$ decay exponentially, so dominated convergence using $t/(e^{tj}-1)\le1/j$ proves (3). For nonmonomial $P$, the strict triangle inequality holds for $|P(e^{i\theta})|<L(P)$ except at finitely many points, so $b_1>0$.

For nonmonomial $P$ the score series, with any added constant, cannot be a holomorphic quasimodular form of pure weight two on any congruence subgroup. A holomorphic modular form of weight two has at a rational cusp a leading term of order $y^{-2}$, with exponentially small remainder after that term. A holomorphic quasimodular form of weight two is a holomorphic modular form plus a constant multiple of $E_2$. Its additional simple-pole coefficient is the same at every rational cusp, by the transformation formula for $E_2$. These facts apply after intersecting the putative group with $\Gamma_0(31)$ and subtracting the known leading Eisenstein series. When $u>0$, (1) gives a logarithmic factor. When $u=0$, the nonzero simple-pole coefficient at zero from (3) differs from that at $1/31$: there $R_P$ stays bounded, since $31\nmid j$ keeps the denominator uniformly away from zero and $\sum_j b_j<\infty$. [Structure of holomorphic quasimodular forms, Theorem 5.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/455B9F9E5F7B432321DD3B5E26BD73FD/S0008439500003519a.pdf/div-class-title-equivariant-forms-structure-and-geometry-div.pdf#page=10)

These are assertions for an individual polynomial before minimization or thresholding. In the class without torsion quotients the coefficient $B_P$ can certify a large neutral-root population even when the leading coefficient $H$ is small. A uniform comparison forcing a positive lower bound on $H$ from this secondary coefficient remains open.
