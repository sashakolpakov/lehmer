# Which second parameters have a sparse four-term solution?

For an odd prime $p$, a multiplier $x$ and a freely varying residue $y$, consider

~~~math
             (1+T^y)F(T)=(1+T)F(T^x),\qquad
             F\in\mathbb C[T]/(T^p-1).
~~~

Let $B_D(p,x)$ consist of the $y$ admitting a nonzero solution on at most $D$ residues. Let $Y_m(z)$ count the distinct subset sums of $1,z,\ldots,z^{m-1}$, including $Y_0=1$. Set $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$ and assume $\mathrm{ord}_p(x)\ge n$. Call the input colliding if $Y_a(x)<2^a$.

At every sufficiently large colliding input choose a nontorsion algebraic unit $\alpha$ of degree $d<a$ and measure $M\le\sqrt a$ reducing to $x$, by taking a marked irreducible factor of a shortest signed return. For every integer $D\ge1$ with $(4^d M)^{D+2}<p$ and $2D<\mathrm{ord}_p(x)$ one has

~~~math
 B_D(p,x)=\{\,\pm x^m: m\ge0,\quad Y_m(\alpha)\le D\,\}.
 \tag{1}
~~~

All displayed residues for the eligible indices and signs are distinct. Thus the full set of sparse parameters consists of two initial geometric progressions, including $1$ and $-1$. In particular the parameter need not be prescribed as a power in the test. The hypotheses hold uniformly for $D\le (\ln p)/(4a)$ at sufficiently large colliding inputs. [Marked factor and binary equality transfer](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## The inverse theorem in characteristic zero

Let $K$ be a field of characteristic zero and $u\in K^\times$ such that **no positive power of $u$ is rational**. This includes every nontorsion algebraic unit. In the complex group algebra of the additive group of $K$, write $\sigma T^s=T^{us}$. The equation $(1+T^v)F=(1+T)\sigma F$ admits a nonzero finite-support solution exactly at $v=\pm u^m$, $m\ge0$. At $v=u^m$ every such solution is a scalar multiple of

~~~math
                     G_m=\prod_{i=0}^{m-1}(1+T^{u^i}).
~~~

At $v=-u^m$ translate $G_m$ by $u^m/(1-u)$. The support has size $Y_m(u)$ in both cases.

To prove necessity iterate the equation $J$ times to give

~~~math
 F\prod_{j\lt J}(1+T^{vu^j})=(\sigma^J F)\prod_{j\lt J}(1+T^{u^j}),
 \qquad 0\le j\lt J .
~~~

For each $J$ work in the Laurent polynomial ring of the finitely generated additive lattice of all exponents involved. Two binomials in different rational directions are coprime. Indeed every irreducible factor of $1+T^w$ in this ring has the form $T^{w_0}-\xi$ up to a unit, where $w_0$ is primitive in its lattice line and $\xi$ a root of unity. Each nonmonomial binomial divisor of $F$ has its direction among the finitely many edge directions of the convex hull of the support of $F$, viewed in the real vector space of the lattice. The Newton polytope of a product is the Minkowski sum of its Newton polytopes, by taking the initial forms for each linear functional; a segment summand contributes its direction as an edge, by exposing along its orthogonal hyperplane with otherwise generic functional. Enlarging the lattice preserves those directions. The same number of directions bounds the binomial divisors of $\sigma^J F$.

All $\mathbb Q u^j$ are distinct. If $v=0$ or $v$ is outside $\mathbb Q^\times u^{\mathbb Z}$, the $J$ binomials on the right force $J$ distinct binomial directions in $F$. Hence $v=q u^m$ for a nonzero rational $q$ and some integer $m$. Along each of at least $J-|m|$ common directions compare $1+T^w$ with $1+T^{qw}$. The former divides the latter exactly when $q$ is an odd integer, allowing negative integers. In a primitive coordinate on their common line this is the ordinary divisibility test for $1+Z^h$ and $1+Z^k$. Failure leaves a nonmonomial factor in each common direction dividing $F$. Interchanging the two binomials gives the same conclusion for $1/q$ using $\sigma^JF$. Thus $q=\pm1$.

Translation by $u^m/(1-u)$ interchanges the positive-parameter solution with the corresponding negative-parameter one. If $m<0$ and $v=u^m$, multiplication of $F$ by $\prod_{i=m}^{-1}(1+T^{u^i})$ produces a $\sigma$-invariant finite-support element. Only constants are invariant, since every nonzero exponent has infinite orbit. A product with a nontrivial segment summand in its Newton polytope cannot be a nonzero constant. For $m\ge0$ the product $G_m$ solves the equation directly. Uniqueness follows since for any other solution $F$ one has $F\sigma^jG_m=G_m\sigma^jF$ for all $j$. If the coefficient vectors were independent, choose sites $s,t$ with $f_s g_t-g_s f_t\ne0$. For each $j$ the vanishing coefficient at $s+u^jt$ forces a different pair at the same site. Each such pair fixes $u^j$, so finitely many pairs cannot suffice. [Earlier uniqueness argument at the prescribed parameter](the-smallest-support-in-a-four-term-equation-for-binary-subset-sums.md)

## Lifting the support without choosing small representatives

Suppose a finite-field witness has distinct support sites $s_1,\ldots,s_k$, $k\le D$. Record the full equality partition of the $4k$ sites

~~~math
                   s_i,\quad s_i+y,\quad xs_i,\quad xs_i+1 .
~~~

The equations and inequations specifying the partition are affine-linear in the unknowns $s_1,\ldots,s_k,y$, with an extra constant column. Treat $x$ first as the indeterminate $X$. Each row is a difference of two site expressions, has degree at most one, and has total coefficient length at most four across its entries. Every $h$-rowed minor has degree at most $h$ and coefficient length at most $4^h$, by the determinant expansion. Here $h\le k+2$. A nonzero such minor evaluated at $\alpha$ has nonzero integral norm of absolute value at most $(4^d M)^h$. Our prime bound ensures that it remains nonzero modulo the chosen prime of the number field. Thus all ranks agree over $\mathbb Q(\alpha)$ and $\mathbb F_p$, for the coefficient and augmented matrices of every selection of these rows.

The equality system is consistent in characteristic zero. No forbidden equality holds everywhere on its affine solution space, by the same rank comparison after adjoining that equality. Over the infinite field $\mathbb Q(\alpha)$ the complement of these finitely many hyperplanes is nonempty. At any such solution use the original complex coefficients of $F$. The equality partition alone decides whether the coefficient at each output vanishes, so these coefficients give a solution upstairs with precisely $k$ support sites. The inverse theorem makes its parameter $\pm\alpha^m$ with $Y_m(\alpha)=k$. A finite set in characteristic zero strictly grows when a translate by a nonzero element is adjoined. Therefore $Y_m(\alpha)\ge m+1$, giving $m<k$.

There are only finitely many possible parameter values upstairs, so the affine solution space has constant $y$. Otherwise one could also avoid the finitely many hyperplanes specifying all these parameter values. Compute any particular solution by setting the free variables to zero and using an invertible pivot minor. Its value of $y$ reduces to the fixed value of $y$ in characteristic $p$, since the pivot ranks, the nonvanishing denominator and the constancy of this coordinate are preserved under reduction. Thus the original parameter is $\pm x^m$ with $Y_m(\alpha)\le D$. Conversely the canonical products and their translates reduce to solutions at the indicated parameters, with at most their native support size and nonzero total mass. Since $m<D$ and $2D<\mathrm{ord}_p(x)$, the indices and signs are distinct. This proves (1).

## Counting the sparse parameters and testing them by moments

Throughout the validity range of (1), there is a bound independent of the original width $a$. As $D\to\infty$ it is

~~~math
               |B_D(p,x)|\ll (\ln D)
                  \left(\frac{\ln\ln D}{\ln\ln\ln D}\right)^3 .
~~~

Indeed $\ln Y_m(\alpha)\ge m(1-M^{-2})/2$ by the native largest-atom estimate. For any qualifying $m<d$ the first $m$ powers are linearly independent over the rationals, so $m\le\log_2D$. For a qualifying $m\ge d$ one has $d\le\log_2D$ by the same argument on the first $d$ sites. Voutier gives $\ln M>\tfrac14(\ln\ln d/\ln d)^3$ for $d\ge3$. The ratio $\ln d/\ln\ln d$ increases for $d\ge16$, and bounded degrees have an absolute positive lower measure bound. Using $1-e^{-2H}\gg\min(1,H)$ for $H=\ln M$ bounds the largest qualifying index and proves the estimate. [Native largest-atom estimate](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Voutier, effective height theorem](https://arxiv.org/pdf/1211.3110#page=3)

Now fix $0<\delta<\ln2$ and take $D=\lfloor e^{\delta a}\rfloor$. The full positive subset-sum conjecture is **equivalent** to the existence of some $\delta>0$ below $\ln2$ and a finite $C$ such that $|B_D(p,x)|\le Ca$ at all sufficiently large colliding inputs. For necessity take $\delta$ smaller than a uniform growth exponent, so $Y_a(\alpha)=Y_a(x)>D$ and at most $2a$ parameters qualify. Conversely choose an integer $q>C/2$. Then (1) implies $Y_{qa}(\alpha)>D$, while splitting the word into $q$ blocks bounds this support by $Y_a(\alpha)^q$. Hence the original support exceeds $D^{1/q}$, and collision-free inputs have full binary growth. Equivalently, a sequence with $\ln Y_a(x)=o(a)$ makes $|B_D|/a$ unbounded for every fixed such $\delta$. [Native largest-atom estimate](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The restriction to colliding inputs matters for this linear count. At $x=2$ every integer $1\le y\le D<p$ gives a solution $F=1+T+\cdots+T^{y-1}$, since both sides are the sum of powers from zero through $2y-1$. Thus $|B_D(p,2)|\ge D$. The original binary sums at this multiplier have full support whenever $2^a\le p$.

There is a finite moment test for each free parameter, even at inputs without a known lift. Assume $4D<\mathrm{ord}_p(x)$ and $4^D<p$. Compute $w_0=1$ and the first $4D-1$ subsequent normalized moments in $\mathbb F_p$ by

~~~math
 2(1-x^j)w_j=\sum_{i\lt j}\binom ji(x^i-y^{j-i})w_i .
~~~

Membership in $B_D(p,x)$ is equivalent to the existence of a monic squarefree polynomial $Q$ of degree $1\le k\le D$ splitting over $\mathbb F_p$ such that its coefficients annihilate these moments, meaning $\sum_{i=0}^k Q_iw_{i+h}=0$ for $0\le h<4D-k$. This can be tested by linear recurrence and root checks. To see the equivalence first compare the restricted equation matrices over $\mathbb C$ and $\mathbb F_p$ on every possible support of at most $D$ sites. Each column has Euclidean norm at most four, so every nonzero minor has absolute value at most $4^D<p$ and the ranks agree. A nonzero modular solution on that support has nonzero mass. Indeed in the variable $T-1$ its first nonzero degree $j$ satisfies $2=2x^j$. A nonzero vector on $k$ sites has vanishing order at most $k-1$ by the binomial Vandermonde determinant. Thus $j=0$.

Normalize the modular solution to mass one and take $Q$ to vanish on its support. The four-term equation implies exactly the moment recurrence, so the claimed annihilations follow. Conversely, on the $k$ roots of any qualifying $Q$, prescribe the unique weights giving the first $k$ moments by Vandermonde inversion. The recurrence with monic $Q$ gives all moments through $4D-1$. The four-term residual has its first $4D$ moments zero by construction and occupies at most $4k$ sites, so another Vandermonde inversion makes it identically zero. The mass is one. This proves the finite test. The uniform linear bound on how many parameters pass remains open. [Moment equation and Vandermonde support argument](shortest-support-and-finite-field-moments-of-binary-subset-sums.md)
