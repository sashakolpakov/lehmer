# A dimension-independent determinant condition for binary self-affine sets

Let $T$ be a real $d$ by $d$ matrix with spectral radius less than one. Let $b$ be a cyclic vector, so $b,Tb,\ldots,T^{d-1}b$ span the space. Write

~~~math
 \mathcal A=\left\{\sum_{i\ge0}s_i T^i b:s_i\in\{-1,1\}\right\},
 \qquad Z=\left\{\sum_{i\ge0}v_i T^i b: |v_i|\le1\right\}.
~~~

**Theorem 1.** In every dimension,

~~~math
       \boxed{\displaystyle |\det T|\ \ge\ \sqrt{48/49}
                   \quad\Longrightarrow\quad
                        \tfrac1{32}Z\subseteq\mathcal A .}               \tag{1}
~~~

In particular zero is in the interior. This gives a positive answer to the question in [Hare and Sidorov, Remark 1.2](https://arxiv.org/pdf/1506.08714#page=1) about a sufficient constant independent of $d$. There is no diagonalizability hypothesis. The [previous rounding argument](../2026-12-18/signed-digit-rounding-for-cyclic-contractions-in-logarithmic-dimension.md) had a logarithmic dimension loss.

For a nontorsion algebraic unit with log Mahler measure $H\le \frac12\ln(49/48)$ this proves that the number of distinct ordinary binary sums at length $n$ is at least $e^{nH}$ for every $n$, with limiting log rate exactly $H$. We give the [count and its fixed-cardinality version](#ordinary-subset-sums) below. Proving a uniform positive lower bound on $H$ remains open.

## The matrix rounding theorem

**Theorem 2.** Let $A$ be any real lower triangular matrix with diagonal one and $N$ rows. Suppose every column satisfies

~~~math
                      \sum_{j>i} A_{ji}^2\le 67/3200 .
~~~

For every $v\in[-1/32,1/32]^N$ there are signs $s$ such that

~~~math
                         \|A^{-1}(s-v)\|_\infty\le50 .                 \tag{2}
~~~

The key is to round from the last column to the first. Each sign already processed contributes a positive rank-one term to a matrix bound. That term pays for the off-diagonal part of an earlier column.

We use the lift, fiber rearrangement and convexity of a variational problem on sections from [Guo, Fang and Lu, Sections 3 and 4](https://arxiv.org/pdf/2609.11189). We work with the Dirichlet energy of a square root of a density. The essential extra estimate comes from **translating a fiber before comparing it with another fiber**. Optimizing that translation produces the rank-one gain in (4) below.

## Energy matrices on convex sets

For a bounded open convex set $K$ in $\mathbb R^N$ and a positive definite symmetric matrix $P$, say that $K$ admits $P$ if there is a nonnegative $f\in H^1_0(K)$ of $L^2$ norm one satisfying

~~~math
                  D(f)=\int \nabla f\,\nabla f^{\mathsf T}
                                  \preceq P^{-1} .
~~~

Use zero extensions throughout. For a positive definite symmetric matrix $Q$ let $\lambda_Q(K)$ be the infimum of $`\mathop{\mathrm{tr}}(QD(f))`$ over these unit functions without the matrix constraint. We will use two facts.

1. The function $\lambda_Q$ is decreasing under set inclusion and convex under Minkowski averages of nonempty bounded open convex sets. Indeed the change of variables by $Q^{1/2}$ gives the first Dirichlet eigenvalue of the Laplacian on $Q^{-1/2}K$. Its inverse square root is concave by the Brunn–Minkowski inequality for the first eigenvalue, so the eigenvalue is convex. See for instance [Crasta and Fragalà, Theorem 1, equation (5)](https://arxiv.org/pdf/1903.06644#page=3) for the Laplacian case. In dimension one this is the interval formula.
2. If $`\lambda_Q(K)\le\mathop{\mathrm{tr}}(QP^{-1})`$ for every positive definite $Q$, then $K$ admits $P$.

For the second fact, the set of symmetric matrices dominating some $D(f)$ as above is convex. For two functions take the square root of the convex combination of their squares. The directional derivative bound follows from Cauchy–Schwarz, or the Sobolev chain rule for the Euclidean norm of the two weighted components. The set is closed since a convergent sequence of upper bounds gives a uniform $H^1_0$ bound, hence a weakly convergent subsequence with strong $L^2$ convergence by compactness. Each directional energy is weakly lower semicontinuous. A strict separating functional if $P^{-1}$ were outside would have the form $`\mathop{\mathrm{tr}}(Q\,\cdot)`$ with $Q$ positive semidefinite by upward closure. Adding $\epsilon I$ to $Q$ retains strict separation for small $\epsilon>0$, since the tested matrices are positive semidefinite. This contradicts the assumed bounds.

## One rounding step

**Lemma.** Suppose $K$ admits $P$ and $v$ is a vector such that

~~~math
                        v^{\mathsf T}P^{-1}v\le1/80 .                  \tag{3}
~~~

There is a bounded nonempty open convex set $K'$ admitting

~~~math
                        \boxed{P'=P+\tfrac{15}8 vv^{\mathsf T}}         \tag{4}
~~~

and satisfying

~~~math
                 K'+[-1/32,1/32]v\subseteq(K+v)\cup(K-v).              \tag{5}
~~~

If $K$ is centrally symmetric about zero, so is $K'$.

For $y\in\mathbb R^N$ put $`J_y=\{s\in(-3,3):y+sv\in K\}`$, an open interval when nonempty. Define $`K_t=\{y:|J_y|>2t\}`$ for $t\ge0$, where the bars denote length. These sets are open by persistence of compact subintervals. They are bounded and nested. Convex combinations of the intervals give

~~~math
              (1-a)K_t+aK_r\subseteq K_{(1-a)t+ar}
                                     \qquad (0\le a\le1).
~~~

They inherit central symmetry from $K$. We use $K'=K_{1+1/64}$. Translating $y$ by $hv$ loses at most $|h|$ in clipped interval length. Any interval in $(-3,3)$ of length greater than two contains $1$ or $-1$. This proves (5). We still have to show nonemptiness and (4).

### A lift and the energy gained by translation

Let $f$ witness the bound for $K$. Define

~~~math
 \begin{aligned}
 g(s)&=5^{-1/2}\min\{1,\tfrac43(3-|s|)_+\},
 \\ F(y,s)&=f(y+sv)g(s).
 \end{aligned}
~~~

Direct integration gives

~~~math
    \int g^2=1,\qquad \int (g')^2=\tfrac8{15},\qquad
    \int |s|g^2=\tfrac{201}{160},\qquad
    \int s^2 g^2=\tfrac{423}{200}.                                    \tag{6}
~~~

Let $`F^*`$ be the symmetric decreasing rearrangement in the variable $s$ separately for each $y$. It has $L^2$ norm one and vanishes almost everywhere outside $|s|<|J_y|/2$. Rearrangement contracts $L^2$ distances between nonnegative functions. Indeed norms are preserved and the inner product only increases by layer cake, since centered intervals maximize the intersection of two sets of given lengths.

For any horizontal direction $u$, scalar $a$ and increment $h$, this gives

~~~math
 \|F^*(y+hu,s)-F^*(y,s)\|_2
               \le\|F(y+hu,s+ha)-F(y,s)\|_2 .
~~~

The norms here integrate over both variables. This holds for **every** $a$ because vertical translation does not affect the rearranged function. Divide by $|h|$ and use the Sobolev difference quotient characterization. Thus horizontal derivatives exist in $L^2$ and

~~~math
 \begin{aligned}
   \|\partial_u F^*\|_2^2
    &\le\|(\partial_u+a\partial_s)F\|_2^2
    \\ &=(u+av)^{\mathsf T}D(f)(u+av)+\tfrac8{15}a^2
    \\ &\le (u+av)^{\mathsf T}P^{-1}(u+av)+\tfrac8{15}a^2 .
 \end{aligned}
~~~

The cross term is zero by $\int gg'=0$. Minimize the last quadratic in $a$. The result is $u^{\mathsf T}(P')^{-1}u$ by the rank-one inverse identity. Hence the integrated horizontal energy matrix of $`F^*`$ is at most $(P')^{-1}$.

### Height retained by rearrangement

The mean absolute height under $`(F^*)^2`$ is

~~~math
      M=\iint |s| F^*(y,s)^2\,dy\,ds
       =\tfrac14\iiint \min\{F(y,s)^2,F(y,r)^2\}\,dy\,ds\,dr .
~~~

Indeed at each positive level of the squared function, an interval of length $l$ centered at zero has absolute first moment $l^2/4$. Integrate this identity over levels and $y$.

Write $q=v^{\mathsf T}P^{-1}v$. The two translates of $f^2$ have overlap at least $1-|s-r|\sqrt q$. In fact half their $L^1$ distance is at most the $L^2$ distance of the translates of $f$, bounded by $`|s-r|\|\partial_v f\|_2`$. Pulling out the smaller of the two $g^2$ factors in the minimum gives

~~~math
 \begin{aligned}
 M&\ge\tfrac14\iint \min\{g(s)^2,g(r)^2\}(1-|s-r|\sqrt q)\,ds\,dr
  \\ &=\int |s|g(s)^2\,ds-\sqrt q\int s^2g(s)^2\,ds
  \\ &\ge\tfrac{201}{160}-\tfrac{423}{200\sqrt{80}}
                                       >1+\tfrac1{64}.
 \end{aligned}
~~~

In the second line use layer cake again. For an interval of length $l$, the integral of $|s-r|$ on its square is $l^3/3$, and the centered second moment is $l^3/12$.

### Selecting the section

The mass $`w(s)=\int F^*(y,s)^2\,dy`$ defines a probability density. Almost every slice of positive mass, normalized by $\sqrt{w(s)}$, belongs to $H^1_0(K_{|s|})$. Indeed it has square-integrable horizontal weak derivatives by slicing, is zero almost everywhere off the section, and a bounded open convex domain is Lipschitz. Equivalently one can shrink its zero extension about an interior point of the section and then mollify inside.

For every positive definite $Q$, $t\mapsto\lambda_Q(K_t)$ is increasing and convex wherever the sections are nonempty, by the Minkowski inclusion and the first energy fact. These parameters form an interval starting at zero. Its upper endpoint is strictly greater than $M$ since it is an upper bound for $|s|$ under a probability density. Consequently $K'$ is nonempty and Jensen gives

~~~math
       \lambda_Q(K')\le\lambda_Q(K_M)
          \le\int w(s)\lambda_Q(K_{|s|})\,ds
          \le\mathop{\mathrm{tr}}(Q(P')^{-1}) .
~~~

The last inequality uses the normalized slices as tests and the horizontal energy estimate. The second energy fact proves (4).

## Backward rounding

Write $a_i=A e_i$ for the columns of the triangular matrix. Start with the open parallelepiped $K_N=A(-50,50)^N$. It admits

~~~math
                      P_N=\tfrac{15}8\,400 AA^{\mathsf T}.
~~~

Indeed take a product of normalized cosines $\cos(\pi x/100)$ on $(-50,50)$, zero outside, and transport the square root of the density by $A$ with its normalization factor. The energy before transport is $(\pi/100)^2 I$. This is at most $I/750$ as required.

Assume we have processed $N,N-1,\ldots,i+1$, so our current set $K_i$ admits

~~~math
          P_i=\tfrac{15}8\left(400 AA^{\mathsf T}
                                 +\sum_{j>i} e_j e_j^{\mathsf T}\right).
~~~

To use the lemma with $e_i$, view the matrix in parentheses as $BB^{\mathsf T}$ where the columns of $B$ are the $20a_j$ for all $j$ together with the $e_j$ for $j>i$. The identity

~~~math
                 e_i=a_i-\sum_{j>i}A_{ji}e_j
~~~

expresses $e_i$ in these columns. The minimum squared coefficient norm is $e_i^{\mathsf T}(BB^{\mathsf T})^{-1}e_i$ by orthogonal projection. Therefore

~~~math
         e_i^{\mathsf T}P_i^{-1}e_i
                 \le\tfrac8{15}(1/400+67/3200)=1/80 .
~~~

The lemma gives a centrally symmetric open convex $K_{i-1}$ admitting $P_{i-1}$ and satisfying (5) with $K=K_i$. After all steps $0\in K_0$ by symmetry and convexity. Adding the reserved intervals in order from $1$ to $N$ gives

~~~math
              [-1/32,1/32]^N\subseteq
                     \bigcup_{s\in\{-1,1\}^N}(s+K_N).
~~~

This proves Theorem 2.

## From a finite matrix to an infinite expansion

Suppose $a(z)=\sum_{j\ge0}a_j z^j$ has real coefficients, $a_0=1$ and $\sum_{j\ge1}a_j^2\le1/48$. At every length use the triangular matrix with entries $a_{j-i}$ for $j\ge i$. By Theorem 2 and a diagonal subsequence, for every infinite input with $|v_i|\le1/32$ one can choose signs and numbers $|u_i|\le50$ satisfying

~~~math
                   s_i-v_i=\sum_{k=0}^i a_{i-k}u_k\quad(i\ge0).        \tag{7}
~~~

Indeed the first $i+1$ errors are determined by the first $i+1$ signs and inputs.

Take the eigenvalues $\lambda$ of $T$ with algebraic multiplicities and set

~~~math
                  a(z)=\prod_\lambda
                     \frac{1-z/\lambda}{1-\overline\lambda z}.
~~~

This function has real coefficients and no poles on the closed disk. By Cayley–Hamilton $a(T)=0$. On the unit circle $|a(z)|=|\det T|^{-1}$, so Parseval gives

~~~math
                \sum_{j\ge1}a_j^2=|\det T|^{-2}-1\le1/48 .
~~~

Multiply (7) by $T^i b$ and sum. Absolute convergence follows from spectral radius less than one and boundedness of both coefficient sequences. The resulting discrepancy equals $a(T)\sum_{k\ge0}u_k T^k b=0$. This proves (1). Cyclicity guarantees that the first $d$ segments alone give an open neighborhood of zero in $Z$.

## Ordinary subset sums

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$ and

~~~math
          Y_n=\left|\left\{\sum_{i=0}^{n-1}b_i\alpha^i:
                                      b_i\in\{0,1\}\right\}\right|.
~~~

For $H\le\frac12\ln(49/48)$ we obtain

~~~math
              \boxed{Y_n\ge e^{nH}\quad(n\ge1),\qquad
                        \lim_{n\to\infty}\frac{\ln Y_n}{n}=H .}        \tag{8}
~~~

Use the embedding space for the conjugates of modulus greater than one, representing a complex pair by one real plane. There is at least one such conjugate by Kronecker's theorem. Take $T$ to be multiplication by the inverse conjugates and $b$ the vector of ones. The Vandermonde determinant gives cyclicity and $|\det T|=e^{-H}$. There are exactly $Y_n$ distinct sign prefixes at $T$, by reversing the positions and changing signs to bits. Equality at one conjugate is equivalent to equality at all. Since $\mathcal A$ has finite positive volume and is covered by $Y_n$ translates of $T^n\mathcal A$, comparison of volumes gives the lower bound. The [algebraic norm packing bound](../2026-12-18/the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width) gives $\ln Y_n\le nH+O_\alpha(\ln(2n))$.

### Fixing the number of chosen sites

Let $Y_{n,k}$ count only sums with exactly $k$ selected positions. For $H\le\frac12\ln(49/48)$ and $|2k/n-1|\le1/64$ we have the degree-independent estimate

~~~math
                 \boxed{\ln Y_{n,k}\ge nH-O(\ln(2n)) .}               \tag{9}
~~~

All implied constants in this lower bound are absolute. The key is to impose a count constraint on every successive block of a prescribed length $l$. For each fixed $l\ge1$ and $|w|\le1/64$ we show that the set of sign expansions subject to

~~~math
            \left|\sum_{i=jl}^{(j+1)l-1}s_i-lw\right|
                          \le C\ln(2l)\qquad(j=0,1,\ldots)             \tag{10}
~~~

has image with interior for one absolute $C$.

In the series used above, $\sum_{j\ge1}a_j^2\le 1/48=67/3200-1/9600$. Put $a_j=0$ for $j<0$. We claim that for every integer $i$,

~~~math
       \sum_{j\in\mathbb Z}\left|\sum_{h=jl}^{(j+1)l-1}a_{h-i}\right|^2
                                                    \ll \ln^2(2l).    \tag{11}
~~~

Indeed these sums are the coefficients in one residue class modulo $l$ of $a(z)(1+\cdots+z^{l-1})$. Project to that class by averaging over the $l$ rotations with unimodular weights. On the unit circle the projection has absolute value at most

~~~math
          \frac{e^H}{l}\sum_{u=0}^{l-1}
              \min\{l,\pi/\mathop{\mathrm{dist}}(t+2\pi u/l,2\pi\mathbb Z)\}
                      \ll\ln(2l)
~~~

at $z=e^{it}$, using the first bound at distance zero. This follows by ordering the distances, since an arc of length $2\pi/l$ contains at most two of the points. Parseval gives (11).

Take a finite length $N$ divisible by $l$. Append $N/l$ rows and columns to the triangular matrix in (7), with identity in the new diagonal block, zero above it and entries in the lower left block

~~~math
         R^{-1}\sum_{h=jl}^{(j+1)l-1}a_{h-i}
            \qquad (0\le j\lt N/l,\ 0\le i\lt N),\qquad
         R=C_0\ln(2l).
~~~

By (11) a sufficiently large absolute $C_0$ ensures the column condition. Use Theorem 2 with all auxiliary inputs zero. The result satisfies

~~~math
            \left|\sum_{h=jl}^{(j+1)l-1}(s_h-v_h)\right|\le51R
~~~

because the additional equation reads that sum divided by $R$ plus a new error of magnitude at most $50$, with value a sign. Discard the auxiliary coordinates and use a diagonal subsequence as before. All block bounds hold in the resulting infinite expansion.

Take every input equal to $w$ except for variations of size less than $1/(64d)$ on the first $d$ positions. The image contains an open set by cyclicity, and the input sum on each block differs from $lw$ by at most one. This proves the interior assertion for (10).

The compact set of expansions in (10) is covered by one translate of its own image under $T^l$ per distinct admissible block sum. It has positive volume. Consequently there are at least $e^{lH}$ distinct admissible sums. In particular for some integer $h$ with $|2h-l-lw|\le C\ln(2l)$ we have $Y_{l,h}\ge e^{lH}/(l+1)$.

Now set $w=2k/n-1$, $r=\lceil C_1\ln(2n)\rceil$ and $l=n-r$ with $C_1$ sufficiently large. If $l\le0$, (9) follows from $Y_{n,k}\ge1$. Otherwise the indicated $h$ satisfies $0\le k-h\le r$, since $k-h$ differs from $r(1+w)/2$ by at most $C\ln(2l)/2$. Append the same $k-h$ selected sites in the reserved positions to every sum. This proves (9).
