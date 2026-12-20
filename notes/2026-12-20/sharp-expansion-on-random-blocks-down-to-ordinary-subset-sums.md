# Sharp expansion on random blocks down to ordinary subset sums

Let $p$ be an $n$-bit prime, $x$ of order at least $n$ modulo $p$, $A$ the set of binary sums of $1,x,\ldots,x^{n-1}$ and $A_I$ the sums using just the positions in $I$. The notation $bA$ denotes repeated addition and $`0A=\{0\}`$. Assume

~~~math
 \begin{gathered}
      m\to\infty,\qquad L=\ln m=o(n),\qquad D=\ln p/L,
      \\ \mathcal A_m=\sum_{l\ge1}(l/m)e^{-l/m}\ln\frac{|(l+1)A|}{|lA|}
                                             =(1+o(1))D .             \tag{1}
 \end{gathered}
~~~

By the [sharp Abel theorem](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime), failure of uniform exponential growth would give such inputs for every prescribed scale $m$ as above. The direction used here is Tauberian. One near-maximal average on the original list forces individual growth bounds on many shorter lists at the same prime.

## The expansion theorem

Use the [Lewis coordinates](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) at $m$, of dimension $d\sim D$, and let $\gamma$ be their largest column length. Thus $d/n\le\gamma=o(1)$. One may bound $\gamma$ above by a constant times the [width parameter](shift-invariance-of-the-directional-profile-at-full-width.md#the-projection-and-the-parameter) $\sigma$.

Partition the positions in advance into arbitrary groups of size at most $a$. Choose two masks $B,I$ by drawing a pair of membership bits independently for each group, keeping the entire group together in each mask. Write $v,u$ for the respective probabilities of inclusion, common to all groups. Any dependence between the two bits is allowed, including $I=B$ or $I=B^c$. Assume

~~~math
                   \frac{\min(u,v)}{a\gamma}\longrightarrow\infty .
~~~

Fix $C_0\ge1$ and $0<\rho<1$. For all sufficiently large inputs, with probability at least

~~~math
                 1-\exp\left(-c_\rho\frac{D\min(u,v)}{a\gamma}\right),
~~~

the following holds **simultaneously** for every integer $b\ge0$, $j\ge1$ with $bv+ju\le C_0m$, and every nonempty $Y\subseteq bA_B$.

~~~math
   \boxed{\displaystyle
     \ln\frac{|Y+jA_I|}{|Y|}\ge
                (1-\rho)D\ln\left(1+\frac{ju}{bv+\gamma}\right).}       \tag{2}
~~~

In particular, for any fixed positive densities, even when the groups have growing size $a=o(1/\gamma)$, the following conclusions hold with probability tending to one.

* For complementary halves sampled with equal probabilities, adding the second to any nonempty subset of the first gives at least $2^{(1-o(1))D}$ times as many sums.
* For $I=B$ the same doubling factor holds for every nonempty subset of $A_I$. At each $b\ge1$ the lower bound is $(1-o(1))D\ln(1+j/b)$, uniformly up to $b+j\le C_0m/u$.
* At $b=0$ even a single copy satisfies $\ln|A_I|\ge(1-o(1))D\ln(1/\gamma)$.

Here and below asymptotics in probability follow by taking the fixed error arbitrarily small. For $B=I$ the [individual upper bound](#sharp-individual-growth-and-the-abel-average-on-the-retained-list) matches the lower bound once $b$ exceeds an input-dependent $m^{o(1)}$.

## A version uniform over arbitrary starting boxes

Let $K_w,J(w)$ be the projected zonotope and its normalized volume to the power $1/d$, as in the [finite torus inequality](rounding-in-the-projected-torus-for-binary-expansion.md#a-finite-inequality). Write $d\mu_i$ for the inclusion probability in an absolute-determinant basis. For any nonnegative integer vector $z$ define

~~~math
         A(z)=\sum_{i=0}^{n-1}[0,z_i]_{\mathbb Z}x^i,\qquad
         V=\sum_i\mu_i z_i .
~~~

With just the added mask $I$ random, $u/(a\gamma)\to\infty$, the same conclusion holds with probability at least $1-\exp(-c_\rho Du/(a\gamma))$ simultaneously for **all** these vectors and all nonempty $Y\subseteq A(z)$, replacing $bv$ by $V$ in both the constraint and the conclusion of (2). The boxes may be chosen after observing the mask. For $I$ the entire list this is a deterministic assertion.

## The only random estimates needed

Use $w=\mathbf1_I$. Write $z=b\mathbf1_B$ and $V=bv$ for (2), retaining the general notation for the other version. Choose a small constant $0<\alpha<1/10$ and let $P=1/\alpha$. We need only

~~~math
 \begin{aligned}
   J(z+qV\mathbf1)&\le(1+\alpha)(1+q)V
                                      &&(q=\alpha,P),
   \\ J(w+Pu\mathbf1)&\le(1+\alpha)(1+P)u,
   \\ \left|\ln\frac{J(w+qu\mathbf1)}{(1+q)u}\right|
                           &\le\alpha &&(q=\alpha,2\alpha).
 \end{aligned} \tag{3}
~~~

In the arbitrary-box version the first line is automatic by the [tangent inequality (2)](directional-boundaries-from-the-bases-of-a-projected-cube.md#the-distribution-of-directions). Otherwise use homogeneity to remove the factor $b$, with $b=0$ trivial. Each remaining estimate follows from the [block concentration inequality (1)](resampling-one-basis-to-control-volumes-on-random-masks.md#a-concentration-estimate-for-blocks) with fixed accuracy $\ln(1+\alpha)$. The mean weights are constant and the ratio of maximum to minimum weight is $O_\alpha(1/u)$ or $O_\alpha(1/v)$. A union bound over these fixed tests gives the claimed probabilities with constants depending on $\alpha$. No union over caps, subsets or scales is required.

A smaller positive weight than any in (3) is needed when the added box is much larger than the starting box. To obtain it, $s\mapsto\ln J(w+ue^s\mathbf1)$ is convex. Indeed its exponential to the power $d$ is a polynomial in $e^s$ with nonnegative coefficients by the [basis formula](directional-boundaries-from-the-bases-of-a-projected-cube.md#the-distribution-of-directions). The slope over $[\ln\alpha,\ln(2\alpha)]$ is at most $C\alpha$ by (3). Hence

~~~math
     \ln\frac{J(w+qu\mathbf1)}u
           \ge -\alpha-C\alpha\ln(\alpha/q)
                                \qquad(0\lt q\le\alpha).                  \tag{4}
~~~

This allows $q$ to tend to zero at any rate. It does not require full rank on the retained positions.

## Rounding, multiplicities and very small increments

Fix a starting box $z$ and an added cap $j$ as in the theorem. Use the variables

~~~math
    S=V+\gamma/\alpha^6,\qquad y=ju/S,\qquad
    h=\lceil\sqrt\alpha/y\rceil,\qquad t=hy .
~~~

Thus $t\ge\sqrt\alpha$ and $t\le y+\sqrt\alpha$. Repeating the addition $h$ times inside the minimizing-set argument will allow a relative error even for a single step on a very large box. For $t$ large, (4) will control the relative error instead.

Apply the [finite inequality (1)](rounding-in-the-projected-torus-for-binary-expansion.md#a-finite-inequality) with its starting height $`b_*=\max(1,\max_i z_i)`$, starting weights $`z/b_*`$ and added weights $w$. The torus map is [injective at these inputs](a-single-flow-for-every-choice-of-omitted-powers.md#a-bounded-flow-on-each-translate). Take scalar multiplier $l=1$ and parameters

~~~math
          \epsilon=\alpha^3 S/b_*,\qquad
          \lambda=\alpha S/b_*,\qquad
          \delta=\frac{\alpha^5 u}{1+t},\qquad r=hj/b_* .
~~~

Here $\lambda\ge3\epsilon$, and the rounding loss satisfies

~~~math
       \theta=\frac{hj\delta+\gamma/2}{\alpha^3 S}
                          \le \alpha^2+\alpha^3/2 .
~~~

By monotonicity and (3), using $S\ge V$ and homogeneity,

~~~math
      J(z+\alpha S\mathbf1)\le(1+\alpha)^2 S.
~~~

Indeed for $V>0$ compare to $(S/V)(z+\alpha V\mathbf1)$, and if $V=0$ then $z=0$ since every nonzero column occurs in a basis. The denominator in the finite bound, after multiplying by $`b_*`$, is therefore at most $(1+O(\alpha))S$, including the factor $\exp(C(\epsilon/\lambda)^{2/3})$. By (4) the numerator after the same multiplication is at least

~~~math
        hj J(w+\delta\mathbf1)
               \ge tS\exp\big(-C\alpha(1+|\ln\alpha|+\ln(1+t))\big).
~~~

The multiplicity loss in that bound is

~~~math
    \eta=\frac1d\ln
        \frac{N\big(2(K_z+hjK_w+(3\alpha^3 S+hj\delta)K+
                               \alpha^3 S\sqrt d\,B_2)\big)}
             {N(2\alpha^3 S K)} .
~~~

Apply the [weighted lattice comparison (6)](lattice-counts-for-weighted-projections-at-every-smaller-scale.md#replacing-a-ball-by-weighted-segments) at radii $S$ and $S(1+t)$. The latter is at most $(1+\sqrt\alpha)S+ju=O_{C_0}(m)$ for large inputs with $\alpha$ fixed. The sizes for $z,hjw$ are $V,hju$, totaling at most $S(1+t)$. Condition (4) of that comparison holds with $\xi=\alpha$ by (3). Thus

~~~math
             \eta\le4\alpha+o_\alpha(1)(1+\ln(1+t)).
~~~

Combining these bounds, and using $\ln(1+te^{-E})\ge\ln(1+t)-E$ for $E\ge0$, yields

~~~math
   \frac h d\ln\frac{|Y+jA_I|}{|Y|}
         \ge\ln(1+t)-
            \big(O(\alpha(1+|\ln\alpha|))+o_\alpha(1)\big)(1+\ln(1+t)).
~~~

Since $t\ge\sqrt\alpha$, the relative error is at most $O(\sqrt\alpha(1+|\ln\alpha|))+o_\alpha(1)$. When $h>1$ we have $t\le2\sqrt\alpha$, so $\ln(1+t)\ge(1-O(\sqrt\alpha))h\ln(1+y)$. For $h=1$ equality holds without error.

Finally one can replace $S$ in $y$ by $V+\gamma$ with relative error $O(\alpha)+o_\alpha(1)$ in the logarithm. If $V\ge\gamma/\alpha^7$, the two denominators are within a factor $1+\alpha$. Otherwise $y\to\infty$ uniformly since $u/\gamma\to\infty$, while the two logarithms differ by at most $6|\ln\alpha|$. This proves (2) and the arbitrary-box version by taking $\alpha$ small depending on $\rho$, then the input large, using $d\sim D$.

## Sharp individual growth and the Abel average on the retained list

Take $B=I$. There exists an input-dependent $b_0=m^{o(1)}$ such that, in probability, uniformly over all $b_0\le b<b+j\le C_0m/u$,

~~~math
     \min_{\varnothing\ne Y\subseteq bA_I}
                \ln\frac{|Y+jA_I|}{|Y|}
       \ \sim\ \ln\frac{|(b+j)A_I|}{|bA_I|}
       \ \sim\ D\ln(1+j/b).                                         \tag{5}
~~~

For the lower bound apply (2), since $\gamma/u=o(1)$. For the upper bound the [individual estimate above a subpower cutoff](from-one-abel-average-to-the-binary-level-by-integer-dilation.md#an-interval-of-sharp-estimates-reaching-below-every-fixed-power) applies to the retained list as well. In detail, the [deletion inequality (1)](an-individual-upper-bound-by-deleting-one-bit-vector.md#a-bound-from-any-earlier-count) for $A_I$ uses only the count at $a=\lfloor b/2\rfloor$. That count is bounded by $|aA|$, so the identical full-list projection bound and the same $b_0$ give an upper bound $(1+o(1))D/(b+1)$ per step. Sum over the steps for (5).

In particular the Abel average at $m$ for $A_I$, divided by $D$, tends to one in probability. For the lower bound sum (5) with $j=1$ on $c m\le b\le C m$ for fixed $0<c<C$, obtaining a normalized contribution tending to $e^{-c}-e^{-C}$, and then exhaust $(0,\infty)$. For the upper bound the terms below $b_0$ contribute at most $(b_0/m)\ln p=o(D)$ and the same individual estimate applies above it without an upper cutoff.
