# A submodular formula for all alphabets

## One chain of polynomial divisors

Let $P$ be monic integral of positive degree $d$ with constant coefficient $\pm1$. Write $`\Lambda_n`$ for the integer multiples of $P$ in $n$ coefficient places and $`S_j`$ for the log number of remainders of words with digits $0,\ldots,j$. Use the [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) with $`S=S_1`$, $s=S/n$ sufficiently small and $u=\ln\sqrt2$. Thus $M$ is the greatest-rank minimizer of

~~~math
        \ln\det R+u(n-\mathrm{rank}\,R),\qquad R\subseteq\Lambda_n,
~~~

$k$ is its codimension, $G$ its primitive polynomial gcd with positive leading coefficient, and $X=S-n\ln M(G)$ where $M(G)$ is Mahler measure. In particular $P\mid G$, $G$ is monic with unit constant term and $d\le\deg G\le k\lt n$ by the [early lattice estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale).

For $P\mid F\mid G$ take $F$ monic, set $`d_F=\deg F`$, and let $`Z_F(n)`$ be the sum of the absolute maximal minors of the matrix of its $`n-d_F`$ fitting shifts in $n$ places. Equivalently it is the volume of the image of $[0,1]^n$ under remaindering in the power basis modulo $F$, by the [complementary minors identity](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width).

**Theorem.** Simultaneously for all integers $j\ge1$,

~~~math
  \boxed{\displaystyle
   S_j=\min_{P\mid F\mid G}\{\ln Z_F(n)+d_F\ln j\}
                          +O(k+s^{1/48}X).}                           \tag{1}
~~~

One can choose trials attaining this accuracy with $`F_b\mid F_a`$ whenever $1\le a\le b$. The choice is the gcd at the **original width** of an optimizer below. The error is uniform even for arbitrarily large alphabets. At an [ordinary minimum](a-summable-doubling-bound-at-every-ordinary-minimum.md) it is $O(s^\delta X)$ for some absolute $\delta>0$.

## A weighted determinant

For a lattice $R\subseteq\mathbb Z^N$ use the same letter for any matrix of basis rows. Set $`r=N-\mathrm{rank}\,R`$. Define

~~~math
 \begin{aligned}
  \Phi(R,x)
    &=\tfrac12\left[\ln\det(R\mathop{\mathrm{diag}}(e^{x_i})R^{\mathsf T})
                          +\sum_{i=1}^N(e^{x_i}-x_i)\right],
  \\ \mathcal H_N(R)&=\inf_{x_i\le0}\Phi(R,x).
 \end{aligned}                                                        \tag{2}
~~~

Use determinant one at rank zero. This is basis independent and additive on disjoint coordinate sums. In particular each padded zero coordinate costs $1/2$ in $\mathcal H$. Let $`E_R`$ have orthonormal rows spanning the orthogonal complement of $R$. With $`w_i=e^{x_i}`$, complementary minors give

~~~math
 \mathcal H_N(R)=\ln\det R+
   \tfrac12\inf_{0\lt w_i\le1}
      \left[\ln\det(E_R\mathop{\mathrm{diag}}(1/w_i)E_R^{\mathsf T})
                     +\sum_i w_i\right].                             \tag{3}
~~~

Consequently $`\mathcal H_N(R)-\ln\det R`$ is nonnegative and nonincreasing under lattice inclusion. Indeed at each fixed weight the matrix in the determinant is a compression of a matrix at least the identity. Compressing further to a smaller space cannot increase its determinant, by eigenvalue interlacing.

Write $Z(R)$ for the absolute minor sum in (1) of the common metric formula. We have

~~~math
                       \mathcal H_N(R)=\ln Z(R)+O(r).                \tag{4}
~~~

For $r=0$ this is exact by sending all weights to zero. Otherwise omit zero columns of $`E_R`$, whose weights tend to zero. On the others the determinant term in (3) decreases by $r\ln t$ under common scaling by $t$. Without the upper constraint on the weights the optimizing sum is therefore $r$. At this sum take the [Lewis weights](one-metric-for-all-alphabets-and-all-images.md#the-common-metric) of $`E_R`$. They satisfy $`w_i\le1`$ because $`w_i u_i u_i^{\mathsf T}\preceq I`$ for the normalized unit directions $`u_i`$. Thus the constrained and unconstrained infima agree. In these normalized coordinates the projected cube has log volume $O(r)$ by (3) of that proof. Reversing the change of variables and using $`Z(R)=\det R\cdot\mathop{\mathrm{vol}}(E_R[-1/2,1/2]^N)`$ gives (4).

## Exact submodularity and shift inclusion

For any two lattices $R,S$ in $\mathbb Z^N$,

~~~math
       \mathcal H_N(R\cap S)+\mathcal H_N(R+S)
                  \le\mathcal H_N(R)+\mathcal H_N(S).                 \tag{5}
~~~

At fixed $x$ this holds for $\Phi$ by the [lattice determinant inequality](one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) after scaling coordinate $i$ by $`e^{x_i/2}`$. At fixed $R$, let $\Pi$ project onto the row span of the scaled matrix. Differentiating (2) yields

~~~math
    2\partial_i\Phi(R,x)=\Pi_{ii}+e^{x_i}-1,\qquad
    2\partial_i\partial_j\Phi(R,x)=-\Pi_{ij}^2\qquad(i\ne j).
~~~

For the mixed derivative use the derivative of the inverse Gram matrix in the formula for $`\Pi_{ii}`$. Thus $`\partial_i\Phi`$ increases under enlarging the lattice at fixed weights and decreases when any other coordinate of $x$ increases.

Write $m=x\vee y$ and $l=x\wedge y$ coordinatewise. Integrating the mixed derivative inequality on the two disjoint sets of changed coordinates gives

~~~math
 \begin{aligned}
   \Phi(S,y)-\Phi(S,x)
   &\ge \Phi(S,m)-\Phi(S,x)+\Phi(S,l)-\Phi(S,x)
   \\ &\ge \Phi(R\cap S,m)-\Phi(R\cap S,x)
        +\Phi(R+S,l)-\Phi(R+S,x).
 \end{aligned}
~~~

The second line uses lattice monotonicity of each derivative with the sign of the corresponding increment. Add the fixed-$`x`$ lattice inequality and take the two infima to obtain (5).

For real $a\ge u$ set

~~~math
    C_a(N)=\min_{R\subseteq\Lambda_N}
                 \{\mathcal H_N(R)+a(N-\mathrm{rank}\,R)\}.
~~~

The minimum exists since (3) bounds the ordinary determinant on each sublevel set, leaving finitely many possible integral exterior products. Their spans are fixed by the products, and at each span saturation in the kernel minimizes the cost. The kernel is saturated by monic division. Every optimizer is saturated, as a proper finite-index enlargement in the same span strictly lowers (3).

Choose the greatest-rank optimizer $`R_a(N)`$. It is unique by (5) and rank additivity, since the sum of two optimizers is again optimal. Increasing $a$ or the ambient lattice preserves inclusion of these chosen optimizers. Indeed use the intersection as trial at the smaller parameter and the sum at the larger one. Rank additivity preserves the inequality in (5) with these penalties, so the larger optimizer contains the smaller one. The same argument applies to every translated shorter interval inside $[0,N)$ by padding with zeros, each costing the constant $a+1/2$. The intersection of $`\Lambda_N`$ with that coordinate block is precisely the translated shorter kernel since $P(0)$ is a unit.

At width $n$ every $`R_a(n)`$ contains $M$. In fact $`C_a`$ adds to the original objective at $u$ the decreasing function $`\mathcal H_n(R)-\ln\det R+(a-u)(n-\mathrm{rank}\,R)`$. The original objective cannot increase on adjoining $M$ to any trial by submodularity and optimality of $M$. The added term cannot increase either. The tie rule gives the inclusion. Thus on restricting to lattices containing $M$ both the correction in (4) and the cost $u$ times codimension are $O(k)$. The [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) gives

~~~math
               S_j=C_{u+\ln j}(n)+O(k+s^{1/48}X).                    \tag{6}
~~~

## Extending one site at any price

Uniformly for $a\ge u$ we claim

~~~math
                  C_a(n)-C_a(n-1)\le C_0\sqrt s                      \tag{7}
~~~

with an absolute constant $`C_0`$. Use the ordinary determinant minimizers at threshold $\lambda=1024s\le u$. At width $\lfloor n/3\rfloor$ their cost is at most $48ns$ by the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and monotonicity. Their codimension there is at most $48n/1024$. They are nonzero and their codimensions do not increase under either shift inclusion. Thus at some consecutive widths $i,i+1$ between $\lfloor n/3\rfloor$ and $\lfloor 2n/3\rfloor$ these codimensions coincide.

At width $i+1$ the last coordinate is active since the minimizing lattice contains both translates of the earlier one and has rank exactly one higher. In detail, each nonzero minimizing lattice has both endpoints active by uniqueness under shifting toward any inactive endpoint. Its last-coordinate kernel therefore equals the padded earlier minimizer by saturation and equality of ranks. The orthogonal quotient has length at most $e^\lambda$ by comparison with this kernel. As $`e^\lambda<2`$, the last coordinate of a generator is one up to sign. Translate into the last $i+1$ places of width $n$. The lower lattice in the first $n-1$ coordinates lies in $`R_a(n-1)`$ by ordinary nesting and the containment argument above at that width.

Adjoin the translated generator to $`R_a(n-1)`$, preserving codimension as the width increases. Use any weights in (2) on the old coordinates and weight $\sqrt s$ on the last coordinate. The new squared orthogonal distance in these weighted coordinates is at most

~~~math
                   \sqrt s+(e^{2\lambda}-1).
~~~

Indeed use the unweighted residual off the translated lower lattice as a trial. Its last coordinate is one and all earlier weights are at most one. The increase in (2), after including the term for the new weight, is at most

~~~math
           \tfrac12\ln(1+(e^{2\lambda}-1)/\sqrt s)+\tfrac12\sqrt s
                       \le C_0\sqrt s .
~~~

Taking the infimum proves (7).

## All shifts of the gcd at the original width

Let $`R=R_a(n)`$ have codimension $`r_a`$. Let $F$ be its primitive gcd with positive leading coefficient, of degree $`d_a`$. Then $P\mid F\mid G$ by $`M\subseteq R\subseteq\Lambda_n`$. In particular $F$ has unit end coefficients. Write $`\mathcal T_F(N)`$ for all fitting multiples of $F$ in $N$ coefficient places. We prove

~~~math
  0\le\mathcal H_n(\mathcal T_F(n))+a d_a-C_a(n)
                 \le C_0\sqrt s\,(r_a-d_a).                           \tag{8}
~~~

Put $`R_h=\sum_{i=0}^h T^i R`$ at width $n+h$, with $T$ the polynomial variable. Apply (5) with the codimension price $a$ to $`R_{h-1}`$ and $T^h R$. Their intersection lies in the overlap of length $n-1$, so the cost of the intersection is at least $`C_a(n-1)`$ plus the padding charge on $h+1$ sites. The two inputs have $1$ and $h$ padded sites respectively. These charges cancel, so adding the next translate raises the cost by at most $`C_a(n)-C_a(n-1)`$.

For some $`0\le h\le r_a-d_a`$ the span of $`R_h`$ is that of $`\mathcal T_F(n+h)`$. To see this divide the rows by $F$ over $\mathbb Q$. Their span has gcd one and contains a polynomial of degree $`n-1-d_a`$ since the last coordinate of $M$ is active. The spans of the successive shift sums have ranks increasing by at least one. Whenever the increase is exactly one, the earlier span $V$ is all polynomials through its maximum degree. Indeed if $\dim(V+TV)=\dim V+1$, then $V$ is spanned by the consecutive shifts of one polynomial. For a direct induction, when $\dim V>1$, the space $U=V\cap T^{-1}V$ has dimension $\dim V-1$ and $U+TU=V$ by dimension and strict growth. Induct on $U$ and use gcd one in $V$. As long as a full span has not been reached, the codimension in the divided polynomial space therefore decreases by at least one per step. Its initial value is $`r_a-d_a`$.

At this $h$ saturation can only decrease the cost and gives $`\mathcal T_F(n+h)`$ by monic division. Shortening this full lattice to $n$ cannot increase $\mathcal H$. For each added top shift the squared weighted orthogonal distance is at least the last weight $w$, since the new leading coefficient is one. Its log contribution together with $(w-\ln w)/2$ is nonnegative. Take infima to get monotonicity. The codimension is unchanged. Together with (7) this proves (8).

Finally (4), (6) and (8) give (1), using the fitting shifts of every other divisor as trials. The selected gcds are nested by divisibility because the lattices are nested.

## Total discrepancy between codimension and degree

The same estimate gives an integrated bound with no alphabet cutoff,

~~~math
             \boxed{\displaystyle
             \int_u^\infty (r_a-d_a)\,da
                      \le4C_0\sqrt s\,(k-d).}                         \tag{9}
~~~

Put $`b=2C_0\sqrt s`$. Test the optimizer at $a+b$ at the lower price and the fitting shifts in (8) at the higher price. This gives

~~~math
       b r_{a+b}\le C_{a+b}(n)-C_a(n)
                 \le b d_a+\tfrac b2(r_a-d_a).
~~~

Hence $`r_a-d_a\le2(r_a-r_{a+b})`$. The function $`r_a`$ decreases weakly from at most $k$ to at least $d$. Integrating and canceling the overlapping intervals proves (9). This controls the extra codimension at the optimizing lattice. It leaves the contribution of the selected polynomial degrees themselves to be bounded.
