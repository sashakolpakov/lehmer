# Higher intersections at many strides

The [single-stride test (14)](the-circle-of-zeros-of-the-row-collision-polynomial.md#one-explicit-test-with-ordinary-bits) compares the collision counts of two walks. Here we count intersections of **distinct supports** across any number of strides. A linear system on the residues can be chosen after seeing the supports. The same estimate controls the size of its image, its largest fiber and its kernel on differences.

At the long lifts used in that test, even disjoint classes of one stride can have almost the same log count after taking a common intersection up to translation. We give an exact cost for putting different dilates in the intersection. For a fixed unit the error in the log count of a line section is bounded independently of the number of dilates. This gives the sharp length scale of arithmetic progressions common to all the classes.

## The experiment

Let $\alpha$ be a nontorsion algebraic unit, $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, $O=\mathbb Z[\alpha]$ and $H=\ln M(\alpha)$. Take a unital homomorphism $`O\to\mathbb F_p`$ sending $\alpha$ to $x$, with $p$ an $n$-bit prime. Put $1\le N\le n$, $S=NH$. For each $1\le i\le r$ take

~~~math
 J_i=[0,N)\cap(a_i+h_i\mathbb Z),\qquad
 B_i=\sum_{j\in J_i}\{0,x^j\},\qquad
 h_i H\le 1/400,\qquad \mathbb Q(\alpha^{h_i})=K ,
~~~

where $`h_i\ge1`$ and $`0\le a_i<h_i`$ are integers. Repetitions are allowed. Write $`B=\prod_i B_i`$. Let $`W\le\mathbb F_p^r`$ be any linear subspace of dimension $k$. Define

~~~math
 F(W)=\max_z|B\cap(z+W)|,\qquad
 D(W)=|(B-B)\cap W|,\qquad
 I(W)=|\{b+W:b\in B\}|.
~~~

For example when $W$ is the kernel of one linear form, $I(W)$ counts a sum of dilates of the $`B_i`$.

Use the following order-dependent height. For a $t$-dimensional $K$-subspace $U\le K^r$ choose a $t\times r$ basis matrix $A$ with some $t$ columns forming the identity. Put

~~~math
 \begin{aligned}
 M_A&=\{v\in K^t:vA\in O^r\}\subseteq O^t,
 \\ m_\sigma&=\max_{|J|=t}|\sigma(\det A_J)|,
 \\ h_O(U)&=\ln[O^t:M_A]+\sum_{\sigma:K\hookrightarrow\mathbb C}\ln m_\sigma .
 \end{aligned}                                                       \tag{1}
~~~

Use zero height for $U=0$. Count both embeddings of a complex pair. The index is finite by clearing denominators. On changing the identity columns to $J$, the new lattice of parameters is $`M_A A_J`$ and its covolume is multiplied by $`|N_{K/\mathbb Q}(\det A_J)|`$. The minor term loses the log of that same number. Thus (1) is well defined and nonnegative. We keep the given order even when it is nonmaximal.

For any $s\ge0$ put

~~~math
 P_s(W)=\sup_{U}\{t s-h_O(U)\},\qquad
       t=\dim_K U\le k,\qquad \overline{U\cap O^r}\subseteq W.       \tag{2}
~~~

The bar denotes coordinatewise reduction at the specified homomorphism. Require also $`\dim_{\mathbb F_p}\overline{U\cap O^r}=t`$. Include the zero space, so $`0\le P_s(W)\le ks`$.

**Theorem.** Suppose

~~~math
            (k+1)\big(S+d\ln(2N(k+1))\big)<\ln p.                    \tag{3}
~~~

With absolute implied constants, simultaneously for all the listed choices,

~~~math
 \boxed{\begin{aligned}
       \ln F(W)&=P_S(W)+O(rd\ln(2n)),
       \\ \ln D(W)&=P_S(W)+O(rd\ln(2n)),
       \\ \ln I(W)&=rS-P_S(W)+O(rd\ln(2n)).
 \end{aligned}}                                                       \tag{4}
~~~

The upper bounds on the first two quantities have error only $O(kd\ln(2n))$, independent of $r$.

For a line spanned by $`c=(1,c_2,\ldots,c_r)`$, $F(W)$ is the largest size of a set $V$ for which

~~~math
                 b_i+c_i V\subseteq B_i\qquad(1\le i\le r)           \tag{5}
~~~

for some $`b_i`$. Here $`c_1=1`$. The allowed lines in (2) with nonzero reduction have a vector with first coordinate one, say $y$. Its term in the supremum is

~~~math
 s-\ln[O:\{v\in O:vy\in O^r\}]
       -\sum_\sigma\ln\max_i|\sigma y_i|.
~~~

Equivalently one takes the positive part of $s$ minus the infimum of the cost in (1) over such lines. The reduction condition on $y$ means there is some $v\in O$ with $vy\in O^r$, $\bar v\ne0$ and $\overline{vy}=\bar v c$. This avoids reducing a possibly nonintegral ratio directly.

For example let $`c_i`$ be ordinary integers, with $`c_1=1`$ as an integer, maximum absolute value $Q\ge1$ and $d\ln Q\le S$. Then

~~~math
               \ln F(W)=S-d\ln Q+O(rd\ln(2n)).                     \tag{6}
~~~

The same holds for $\ln D(W)$. The integer line gives the lower bound in (2). For the upper bound, any vector of native differences reducing into $W$ satisfies $`y_i=c_i y_1`$ in $K$. Indeed the norm of the difference of the two sides is at most $`(2NQ)^d e^S<p`$ by (3). Thus only that line is needed in the upper bound proof. If the masks are disjoint, (5) gives a translate of $`\sum_i c_i V`$ inside the ordinary binary support, with independent choices from the same $V$.

For example, at the long lifts under failure in the [circle construction](the-circle-of-zeros-of-the-row-collision-polynomial.md#a-bound-at-the-critical-point), choose reduced units and $N=qL\sim n$ with $LH\to\ln 2$. We may take $L^2d\ln(2n)=o(S)$ by increasing the starting bit lengths for each fixed unit. Take one mask for **every** class of every stride $h\le L/400$. These are $O(L^2)$ masks and all satisfy the hypotheses eventually. For every $0\le\theta\le1$ and every integer list as in (6) with $Q=\lfloor e^{\theta S/d}\rfloor$, the largest common set in (5) has log size

~~~math
                         (1-\theta)S+o(S).
~~~

In particular the loss depends on the largest scale, even when the scales are prescribed differently for all the classes.

## Counting the lattice points

Use the embedding space with Lebesgue measure on each real coordinate and plane area on each complex pair. Write $\Delta$ for the covolume of $O$. The discriminant formula in the power basis and Hadamard on its embedding matrix give

~~~math
     2^{-d/2}\le\Delta\le d^{d/2}e^{(d-1)H}.
~~~

For positive radii $`R_\sigma`$ equal within each complex pair let $E$ be the box $`|z_\sigma|\le R_\sigma`$. Put $`s=\sum_\sigma\ln R_\sigma`$. In the parameter coordinates of (1) the region $vA\in E^r$ has volume between

~~~math
       t^{-td} \mathcal V\quad\text{and}\quad \mathcal V,\qquad
       \mathcal V=C_K^t\exp\left(ts-\sum_\sigma\ln m_\sigma\right),   \tag{7}
~~~

where $`C_K=2^{r_1}\pi^{r_2}`$ for $`r_1`$ real places and $`r_2`$ complex pairs. Here and in (8)–(9) take $t\ge1$, with the zero space always giving a count of one. At each place use the columns attaining the maximum minor at that place. Keeping just their bounds gives the upper estimate by change of coordinates. In those coordinates every other column has coefficients of modulus at most one by Cramer's rule. Shrinking each radius by $t$ gives the lower estimate.

Let $`L_U=U\cap O^r`$. The number of its points in $E^r$ is at least

~~~math
          \exp\big(ts-h_O(U)-O(td\ln(2dt))\big).                     \tag{8}
~~~

Indeed average the count of $`M_A`$ in translates of the half-sized parameter region over a fundamental cell. The average is the volume divided by $`\Delta^t[O^t:M_A]`$. Subtract one point from all the points in a translate attaining at least the average.

Conversely, suppose $`L_U\cap E^r`$ contains a $K$-basis $`y_1,\ldots,y_t`$ of $U$. Then

~~~math
           \ln|L_U\cap E^r|\le ts-h_O(U)+O(td\ln(2dt)).              \tag{9}
~~~

In the parameter coordinates the $td$ vectors given by $`\alpha^j y_i`$, $`0\le j<d`$, generate a full sublattice of $`M_A`$. A fundamental parallelepiped for it lies in the enlarged region with radii $`td\max(1,|\sigma\alpha|^{d-1})R_\sigma`$. In each coset of that sublattice in $`M_A`$, place disjoint translates of the parallelepiped at the points being counted. Their union lies in the box with factors $`1+td\max(1,|\sigma\alpha|^{d-1})`$ in (7). Sum the resulting volume bound over the cosets. This replaces the sublattice covolume in the denominator by $`\Delta^t[O^t:M_A]`$. The log volume increase is at most $td\ln(2td)+t(d-1)H$, proving (9). This use of a sublattice avoids assuming a free basis over the order.

## Reduction and the two bounds

First put $`R_\sigma=\max(1,|\sigma\alpha|^N)`$, so $s=S$. Native readings in $O$ and their differences belong to $NE$. A nonzero element of $O$ reducing to zero has absolute norm at least $p$, since its principal ideal has index equal to its absolute norm and lies in the reduction kernel of index $p$. Hence the native readings reduce injectively by (3).

Consider all tuples of native differences reducing into $W$. Let $U$ be their $K$-span. For every minor of order $j\le k+1$ on these tuples, the absolute norm is at most

~~~math
                      (jN)^{jd}e^{jS}\lt p .
~~~

Thus a zero minor modulo $p$ vanishes in $K$. It follows that $`t=\dim_K U\le k`$ and some $t$ tuples forming a basis still have rank $t$ on reduction. Every element of $`L_U`$ reduces into their span, since all the augmented minors of order $t+1$ are zero already over $K$. This proves the condition in (2), also for $t=0$. We have $F(W)\le D(W)$ by subtraction. Apply (9) to $NE$ to bound $\ln D(W)$ by

~~~math
                 tS-h_O(U)+O(td\ln(2Ndt)).
~~~

Condition (3) implies $d\le n$ and $k\le n$, giving the asserted upper error. This argument only uses subspaces whose reductions have full dimension.

For the other direction identify $B$ with its native product. For any $U$ in (2) take $`T=L_U\cap E^r`$. Choose one representative in $B$ of each reduced coset modulo $W$. Their translates of $T$ are disjoint in $O^r$, since equality would put the two representatives in the same reduced coset. Thus

~~~math
                   I(W)|T|\le |B+T|\le |O\cap (N+1)E|^r .
~~~

The last one-coordinate count has log at most $S+O(d\ln(2N))$. Distinct order points are separated by at least one in the maximum embedding modulus by their nonzero integral norm. Pack disjoint open boxes of radius $1/2$. By (8) and then the supremum in (2) this gives the upper bound on $\ln I(W)$.

For $`m_i=|J_i|`$, the [binary count (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) at $`\alpha^{h_i}`$ gives

~~~math
               \ln|B_i|\ge m_i h_i H\ge S-h_iH.
~~~

Here degree preservation gives the log measure $`h_iH`$, and shifting the progression only scales its sums. The empty progression also obeys the inequality. Together with the packing bound, $`|B|\le F(W)I(W)`$ now gives the remaining estimates in (4).

## A fixed unit and arbitrarily many rows

Fix $\alpha$ and $k$ with $`(k+1)H<\ln 2`$. Let $N\to\infty$ with $N\le n$ and let $u$ count the conjugates of modulus one, including both members of each complex pair. Put

~~~math
                    A_N=NH+u\ln N .
~~~

For every sufficiently large $N$ there are centers $`b_i\in B_i`$ depending only on the individual progressions and the reduction, with the following property. Write $`b=(b_1,\ldots,b_r)`$. Uniformly in $r$, the progressions, the prime and every $W$ of dimension $k$,

~~~math
 \boxed{\begin{aligned}
       \ln|B\cap(b+W)|&=P_{A_N}(W)+O_{\alpha,k}(1),
       \\ \ln F(W)&=P_{A_N}(W)+O_{\alpha,k}(1),
       \\ \ln D(W)&=P_{A_N}(W)+O_{\alpha,k}(1).
 \end{aligned}}                                                       \tag{10}
~~~

Indeed replace $`R_\sigma`$ by $N$ at the neutral embeddings, leaving the other radii unchanged. Write $E'$ for the new box. All differences are in $`C_\alpha E'`$ by geometric summation. Condition (3) holds eventually, so the same span argument followed by (9) gives the upper bound independently of $r$.

For the lower bound there are an integer $`D_0\ge1`$ and a constant $c>0$, depending only on $\alpha$, such that the native support on each progression contains

~~~math
              b_i+D_0(O\cap cE') .                                  \tag{11}
~~~

Here $`b_i`$ also denotes a native center. To check this write $`h=h_i`$, $`a=a_i`$, $`m=m_i`$, $\gamma=\alpha^h$ and $`O_h=\mathbb Z[\gamma]`$. Only finitely many pairs $h,a$ occur. Apply the exact order-point result [with neutral conjugates](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) or [without them](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) at $\gamma$, with count $j=\lfloor m/2\rfloor$. Since $hH\le1/400$, these results show that every point of

~~~math
                  \alpha^a(j+(\gamma-1)O_h)
~~~

within $`c_1 E'`$ of $`z_i=\tfrac12\sum_{l\in J_i}\alpha^l`$ belongs to the native support, with $`c_1>0`$ uniform over the finitely many pairs. The radii agree up to fixed factors because $hm=N+O(h)$.

Choose $`b_i`$ in this affine lattice within $`(c_1/2)E'`$ of $`z_i`$. For existence round in its translated lattice basis

~~~math
       \alpha^a(\gamma-1)\gamma^{\lfloor m/2\rfloor+j'},
                           \qquad 0\le j'\lt d .
~~~

It is a basis since $\gamma$ is a unit of $`O_h`$. The coordinate errors divided by the radii tend to zero at every embedding, including the neutral ones where the errors stay bounded. Finally take $`D_0 O`$ inside every $`\alpha^a(\gamma-1)O_h`$, possible by finite index and degree preservation. This proves (11) with $`c=c_1/(2D_0)`$, even with the indicated count on each progression.

For $U$ in (2) use $`b+D_0(L_U\cap(cE')^r)`$ in the section. These points reduce injectively since they are native readings. Estimate (8) now gives the first lower bound in (10), and the other two follow.

## Every integer multiple up to the threshold

Keep the fixed unit and take all the allowed residue classes simultaneously, assuming $H\le1/400$. Use the centers just constructed. For an integer $Q\ge1$ let $`V_Q`$ consist of all $`v\in\mathbb F_p`$ such that

~~~math
       b_i+jv\in B_i\qquad\text{for every }i\text{ and }|j|\le Q.
~~~

The same bounds below hold for the larger set of steps when each center may depend on the step. We have

~~~math
 \boxed{\displaystyle
       |V_Q|\asymp_\alpha 1+\frac{e^{NH}N^u}{Q^d},\qquad
       \max\{Q:V_Q\ne\{0\}\}\asymp_\alpha e^{NH/d}N^{u/d}.}         \tag{12}
~~~

Indeed (11) supplies all steps from $`D_0(O\cap (c/Q)E')`$. They are distinct upon reduction by using the first multiple, and (8) gives the lower bound including the transition to a nonzero step for $Q$ below a small fixed multiple of $`e^{A_N/d}`$.

For the upper bound take just one progression and lift a representation of $jv$ as a native difference $`w_j`$ for $0\le j\le Q$. We have $`w_0=0`$ and $`w_{j+1}=w_j+w_1`$ in $O$ because the discrepancy has absolute norm at most $`(3C_\alpha)^d e^{A_N}<p`$. Thus $`w_1\in O\cap(C_\alpha/Q)E'`$. A nonzero step forces $`Q^d\le C_\alpha^d e^{A_N}`$ by its nonzero integral norm. If the box contains a nonzero order point, that point is a $K$-basis in dimension one and (9) gives the upper count. Otherwise only zero occurs.

The estimates determine how much is lost on imposing simultaneous linear constraints at the long lifts. They allow near-equality of the individual log counts across the small strides. They do not give the positive fractional loss required in the single-stride test.
