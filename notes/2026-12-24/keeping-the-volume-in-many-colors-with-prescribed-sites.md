# Keeping the volume in many colors with prescribed sites

## A partition estimate

Let $`(v_i)_{i\in I}`$ be a finite spanning list of nonzero real columns in dimension $d$. For $A\subseteq I$ put

~~~math
     K_A=\sum_{i\in A}[-v_i/2,v_i/2],
     \qquad V_A=\mathop{\mathrm{vol}}_d K_A,
     \qquad G=\sum_{i\in I}v_iv_i^*.
~~~

Suppose every ordinary leverage $`v_i^*G^{-1}v_i`$ is at most $\eta$, with $\eta$ sufficiently small. In Lewis coordinates write

~~~math
       v_i=\omega_i u_i,\qquad
       \|u_i\|=1,\qquad C_A=\sum_{i\in A}\omega_i u_i u_i^*,
       \qquad C_I=\mathrm{Id}.
~~~

An invertible coordinate change preserves the leverages and all volume ratios. We take

~~~math
   \tfrac12\eta^{1/10}\le p\le 2\eta^{1/10},
       \qquad 1\le r\le\eta^{-1/100},\qquad r\in\mathbb Z .
~~~

Let $F$ be a forbidden set satisfying

~~~math
        \mathop{\mathrm{tr}} C_F\le p^2d,
            \qquad \|C_F\|\le 1/4 .                                  \tag{1}
~~~

Both hold if $`\sum_{i\in F}\omega_i\le p^2`$. A trace bound of $p^2d$ alone can allow the deletion of an entire coordinate direction. Suppose we are supplied with pairwise disjoint prescribed sets $`J_1,\ldots,J_r\subseteq I\setminus F`$ such that

~~~math
       (p/2)\mathrm{Id}\preceq C_{J_c}+p C_F\preceq 2p\,\mathrm{Id}
                     \qquad (1\le c\le r).                            \tag{2}
~~~

**Claim.** There is a partition $`I\setminus F=\bigsqcup_{c=1}^r A_c`$ with $`J_c\subseteq A_c`$ and

~~~math
     0\le \sum_{c=1}^r\big(\ln V_I-d\ln r-\ln V_{A_c}\big)
                       \ll r d\,\eta^{3/50}.                          \tag{3}
~~~

The bound is absolute. The upper bound also holds in expectation when all unprescribed allowed sites choose their colors independently and uniformly. For a partition meeting (3), every color satisfies

~~~math
             \left|\ln V_I-d\ln r-\ln V_{A_c}\right|
                        \ll d\,\eta^{1/40}.                          \tag{4}
~~~

Indeed, for $`y_c=r(V_{A_c}/V_I)^{1/d}`$, Brunn–Minkowski gives $`\sum_c y_c\le r`$ since the sum of the bodies lies in $`K_I`$. Thus

~~~math
    0\le\sum_c(y_c-1-\ln y_c)\le -\sum_c \ln y_c.
~~~

This gives the lower bound in (3). The upper bound implies that each nonnegative summand on the left is $O(r\eta^{3/50})=O(\eta^{1/20})$, which gives (4) by the quadratic minimum at one.

For completeness, Lewis coordinates exist by minimizing $`\sum_i\|T v_i\|`$ over linear maps of determinant one. Spanning bounds the operator norm on each sublevel set, giving compactness. Vary a minimizer on the left by $\exp(tB)$ for each symmetric traceless $B$. Differentiation at zero shows that $`\sum_i (T v_i)(T v_i)^*/\|T v_i\|`$ is scalar, and a common rescaling gives the asserted normalization. In these coordinates $`G\preceq (\max_i\omega_i)\mathrm{Id}`$. Taking a column of maximal length gives

~~~math
                       \max_i\omega_i\le\eta.                       \tag{5}
~~~

## Adding a Euclidean ball

For coefficients $`0\le z_i\le 1`$ let $K(z)$ be the zonotope with columns $`z_i v_i`$, write $V(z)$ for its volume and set $`C(z)=\sum_i z_i\omega_i u_i u_i^*`$. If $`C(z)\succeq a\,\mathrm{Id}`$ with $a>0$ and $`B_d`$ is the Euclidean unit ball, then for any $R\ge0$,

~~~math
      \ln\frac{\mathop{\mathrm{vol}}_d(K(z)+R\sqrt d\, B_d)}{V(z)}
                           \ll d(R/a)^{2/3}.                          \tag{6}
~~~

Write $`D_T`$ for the parallelotope volume on the columns indexed by $T$, using the coefficients $`z_i`$, and set $`D_\varnothing=1`$. With $`\kappa_j`$ the unit $j$-ball volume, we have

~~~math
     \mathop{\mathrm{vol}}_d(K(z)+s B_d)
        =\sum_{j=0}^d \kappa_j s^j \sum_{|T|=d-j}D_T .
~~~

Indeed adding a segment increases volume by its length times the volume of the orthogonal projection of the previous body onto the perpendicular hyperplane, by integration along lines. Iterating gives the formula, since successive projected lengths multiply to the parallelotope volume. In particular $`V(z)=\sum_{|T|=d}D_T`$ is affine in each coefficient.

For each independent $T$ of size $d-j$ project onto the $j$-dimensional orthogonal complement by $P$, written in orthonormal coordinates. The sum of the absolute determinants of all projected $j$-tuples of columns, counting each index set once, is at least

~~~math
     \sum_{|S|=j}\Big(\prod_{i\in S} z_i\omega_i\Big)
                          \det(Pu_i:i\in S)^2
              =\det(PC(z)P^*)\ge a^j .
~~~

Here $`|\det(Pu_i:i\in S)|\le1`$, and we used Cauchy–Binet. Multiply by $`D_T`$ and sum over $T$. Each full minor contributes $\binom dj$ times, so $`\sum_{|T|=d-j}D_T\le\binom dj a^{-j}V(z)`$. With $s=R\sqrt d$ and $`\kappa_j\le(C/\sqrt j)^j`$ the volume ratio is therefore at most

~~~math
      1+\sum_{j=1}^d\big(C(R/a)(d/j)^{3/2}\big)^j
             \le\sum_{j\ge0}\left(\frac{x^j}{j!}\right)^{3/2}
             \le e^{3x/2},\qquad x=(CR/a)^{2/3}d .
~~~

This proves (6). We will also use the radius bound

~~~math
          K(z)\subseteq
          \tfrac12\sqrt{(\mathop{\mathrm{tr}}C(z))\|C(z)\|}\,B_d .       \tag{7}
~~~

It follows by applying Cauchy–Schwarz to the support function in each unit direction.

## Removing the other prescribed sites

Fix a color $c$. Let $`J=J_c`$, let $U$ be the allowed sites with no prescribed color, and let $T=J\cup U$. By (1) and (2),

~~~math
        C_J\succeq(p/4)\mathrm{Id},\qquad
        C_T\succeq (3/4-2rp)\mathrm{Id}\succeq\tfrac12\mathrm{Id}.
~~~

By (7), $`K_F`$ lies in a ball of radius $p\sqrt d$ and so does every $`K_{J_{c'}}`$. Hence (6) gives

~~~math
          \ln V_I-\ln V_T\ll d(rp)^{2/3}\ll d\eta^{3/50}.             \tag{8}
~~~

Put $q=1/r$ and write $V(z)$ from now on with coefficients one on $J$, zero off $T$, and variable on $U$. In particular

~~~math
                \ln V(q\mathbf1)\ge \ln V_T+d\ln q                  \tag{9}
~~~

because $K(q\mathbf1)$ contains $`q K_T`$.

## The logarithmic cost of random choices

For $i\in U$ let $`B_i`$ be independent Bernoulli variables of mean $q$, and let

~~~math
     z_i(t)=q+t(B_i-q),\qquad
     f(t)=\mathbb E\ln V(z(t)),\qquad 0\le t\le1 .
~~~

We prove $f(0)-f(1)\ll d\eta^{1/10}$. The fixed set $J$ guarantees positive volume throughout. At each $t$ define

~~~math
     \alpha_i=\frac{\partial_i V(z)}{V(z\text{ with }z_i=0)},
         \qquad w_i=z_i\partial_i\ln V(z)=\frac{z_i\alpha_i}{1+z_i\alpha_i}.
~~~

By separate affinity $`\alpha_i`$ depends only on the other choices. All these quantities are nonnegative and $`\sum_{i\in U}w_i\le d`$ by homogeneity in the full set of coefficients. Write $`z_-=q(1-t)`$ and $`z_+=q+(1-q)t`$. Differentiating and conditioning on the other choices yields

~~~math
   -f'(t)=tq(1-q)\sum_{i\in U}
        \mathbb E\frac{\alpha_i^2}
                 {(1+z_-\alpha_i)(1+z_+\alpha_i)} .                  \tag{10}
~~~

The same conditioning gives $`\mathbb E(w_i\mid (B_k)_{k\ne i})\ge q\alpha_i/(1+z_+\alpha_i)`$ since $`\mathbb E z_i=q`$. Set $\delta=\eta^{1/10}$ and $`S=\{i\in U:\alpha_i>\delta\}`$. Membership of $i$ in $S$ is determined by the other choices. Using $`\alpha_i/(1+z_-\alpha_i)\le 1/z_-`$ for the large terms in (10) gives

~~~math
         -f'(t)\le \delta d+
                   \frac{1}{q(1-t)}\mathbb E\sum_{i\in S} w_i
                       \qquad (0\le t<1).                            \tag{11}
~~~

We control the large terms together. For each realization $`w_i\ge z_i\delta/(1+\delta)`$ on $S$, whence $`\sum_{i\in S}z_i\le 2d/\delta`$. By (5) the matrix of these weighted columns has trace at most $2d\eta/\delta$ and norm at most one. Their zonotope is contained in a ball of radius $\sqrt{d\eta/\delta}$ by (7). The remaining columns still include $J$. Scaling all coefficients in this realized $S$ together from zero to one gives a concave log volume by Brunn–Minkowski. Its derivative at one is at most the difference of its endpoint values. Applying (6) gives

~~~math
      \sum_{i\in S}w_i
           \le \ln V(z)-\ln V(z\text{ with }z_i=0\text{ on }S)
           \ll d\left(\frac{\sqrt{\eta/\delta}}p\right)^{2/3}
           \ll d\eta^{7/30}.                                       \tag{12}
~~~

Integrate (11) up to $1-\varepsilon$ for $\varepsilon=\eta^{1/4}$. The second term costs $O(d\eta^{7/30}r\ln(1/\varepsilon))=O(d\eta^{1/10})$. For the last interval, $K(z(1-\varepsilon))$ lies in $`K(z(1))+\varepsilon q K_U`$, and $`K_U`$ has radius at most $\sqrt d$ by (7). Another application of (6) to the body containing $`K_J`$ gives

~~~math
       f(1-\varepsilon)-f(1)
              \ll d(\varepsilon q/p)^{2/3}\ll d\eta^{1/10}.
~~~

This proves the claimed logarithmic cost. The marginal law of each color is exactly the law at $t=1$. Summing the estimate together with (8) and (9) over colors proves the expected bound in (3), hence the existence of the required partition.
