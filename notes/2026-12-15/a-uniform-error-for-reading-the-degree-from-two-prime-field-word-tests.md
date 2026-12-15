# A uniform error for reading the degree from two prime-field word tests

Let $\beta$ be a nontorsion algebraic unit with monic irreducible polynomial $P$ of degree $D$ and $H=\log M(\beta)\le1/16$. Let $u$ count its conjugates on the unit circle. Take any two or more distinct roots of $P$ in $\mathbb F_p$. For word width $k$ let $L_k$ be the largest nonnegative integer $b$ such that the partitions of $`\{0,\ldots,b\}^k`$ by evaluation agree at all the selected roots. Put $n=\lceil\log_2p\rceil$ and $m=\lfloor n/2\rfloor$. The estimates below are uniform in the source and the chosen roots as $p$ tends to infinity. In particular they apply to the three roots in the split cube test. [Definition of that test and its connection to a uniform gap](how-many-roots-of-one-residue-have-small-full-width-binary-sums.md#a-test-at-a-single-fixed-index)

If $D^{3/2}\log(2D)+D\log n=o(n)$, then for $k=m,n$ one has

~~~math
          D\log L_k=\log p-kH-u\log k+O(D\log(2D)) .                 \tag{1}
~~~

The implied constant is absolute. With $D$ given, the two caps recover $H$ to error $O(D\log(2D)/n)$. If $D^2\log n=o(n)$, the nearest integer to $\log p/(2\log L_m-\log L_n)$ is **exactly the degree**. If also $D\log(2D)=o(\log n)$, rounding recovers $u$ exactly as well. This gives a growing range of degrees in which integer rigidity is effective. A uniform contraction of the two caps over all slow cube fibers remains open.

## Volume in the integral power basis

Use $1,\beta,\ldots,\beta^{D-1}$ as an integral basis of the order $\mathbb Z[\beta]$. Let $C$ be the real matrix for multiplication by $\beta$ in this basis. Let $Z_k$ be the image in $\mathbb R^D$ of the coefficient box $[-1,1]^k$ under evaluation. For $r_\sigma=|\sigma\beta|$ write $S_k(r)=\sum_{i<k,\ i\ge0}r^i$ and $V_k=\prod_\sigma S_k(r_\sigma)$. For $k\ge D$,

~~~math
       \mathop{\mathrm{vol}}(Z_k)\ \ge
              \ V_k\,\exp[-O(D\log(2D)+DH)] .                         \tag{2}
~~~

In fact, with $a=\lfloor k/D\rfloor$, the body contains the sum of the $a$ sets $C^{jD}[-1,1]^D$ for $0\le j<a$. Use an orthogonal change of basis putting $C$ in real Schur form, upper block triangular with diagonal blocks of dimension one or two. Each rotated cube contains the product of Euclidean balls of radius $1/\sqrt D$ in these blocks. Denote by $J_i$ the diagonal blocks. Each eigenvalue of block $i$ has the same modulus $r_i$.

The volume of the sum of the images of these products is at least the product of the volumes of the diagonal sums $\sum_j J_i^{jD}B_i$, where $B_i$ is the ball in block $i$. Indeed, project off the first block. Over every point of the projected sum, fix one representation using the remaining input blocks. Varying the first input blocks embeds a translate of their diagonal sum in that fiber. Integrate and repeat on the projection. Within a block of dimension $e$, Brunn–Minkowski gives a volume lower bound of $`\mathop{\mathrm{vol}}(B_i)(\sum_{j<a}r_i^{jD})^e`$, since $|\det J_i|=r_i^e$. This step permits a complex block of any condition number. The initial product of ball volumes is at least $(1/\sqrt D)^D$. Finally,

~~~math
    S_k(r)\le S_D(r)\sum_{j=0}^{a}r^{jD}
            \le 2D\max(1,r)^{2D}\sum_{j=0}^{a-1}r^{jD}.
~~~

Multiplying over embeddings proves (2).

## Bounding the contribution of almost neutral roots

The small-measure assumption gives reciprocity by Smyth's nonreciprocal bound. For every exterior root $z$ pair it with the distinct interior root $1/\overline z$. These pairs are disjoint. In the ordinary Vandermonde matrix with columns indexed by powers $0,\ldots,D-1$, subtract the interior row from the exterior one and divide the difference by the root gap. The new row has Euclidean norm at most $D^{3/2}|z|^{D-1}$ by the difference-of-powers identity. Each untouched row has norm at most $\sqrt D\max(1,|z|)^{D-1}$. There are at most $D/2$ changed rows. Since the original absolute determinant is $`\sqrt{|\mathop{\mathrm{disc}}P|}\ge1`$, Hadamard's inequality yields

~~~math
                \prod_{|z|>1}|z-1/\overline z|
                      \ge D^{-D}M(\beta)^{-(D-1)}.
~~~

For $r=|z|>1$ the two geometric sums in its pair lie between $r^{k-1}$ and $r^{k-1}(1-1/r)^{-2}$ in product. Since $(1-1/r)^{-1}=(r+1)/|z-1/\overline z|$ and $r<2$, the preceding product bound gives

~~~math
                  \log V_k=kH+u\log k+O(D\log(2D)).
~~~

This also covers conjugates whose moduli approach one as $D$ grows. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Integer representatives of the separating relation

We record the coefficient cost for rounding. Uniformly at the stated measure cap, $`\log\|P\|_1=O(\sqrt D\log(2D))`$. To verify this let $b=\lceil\sqrt D\rceil$ and append a point $z$ with $|z|=1$ and multiplicity $b$ to the Vandermonde system for the roots of $P$. For size $N=D+b$, use the first $N$ powers, with divided derivatives at $z$. The confluent determinant has absolute value $`\sqrt{|\mathop{\mathrm{disc}}P|}|P(z)|^b`$. The original root rows have norms at most $\sqrt N\max(1,|\sigma\beta|)^{N-1}$. The divided derivative row of order $j<b$ has norm at most $N^{j+1/2}$. Thus $|P(z)|^b\le M(\beta)^{N-1}N^{(D+b^2)/2}$. Integrating on the unit circle bounds every coefficient by the maximum of $|P(z)|$ there, proving the claim. [Confluent determinant identity](which-determinant-runs-persist-at-every-large-degree.md#an-upper-bound-even-when-powers-merge)

The kernel of evaluation at one selected residue root has index $p$ in $\mathbb Z^D$. By (2) and Minkowski's convex body theorem there is a nonzero element $w$ in this kernel and in $R Z_k$ with

~~~math
           R^D=(p/V_k)\exp(O(D\log(2D))),
~~~

where the constant in the upper exponential is chosen large enough. Its absolute norm is at most $R^D V_k<p^2$ for all sufficiently large $p$ here. The distinct evaluation kernels are comaximal ideals in $\mathbb Z[\beta]$. Membership in two would give a principal ideal of index divisible by $p^2$, so $w$ separates the first root from every other selected root.

Take a real representative of $w$ with coefficient magnitudes at most $R$ at width $k$, and its integer representative in the first $D$ positions. The difference is a real polynomial multiple of $P$, since both represent the same vector in the real power basis. Round the coefficients of its cofactor to nearest integers. This produces an integer representative with coefficient magnitudes at most $`R+\|P\|_1/2`$ at the same width. Every such signed coefficient vector is the difference of two nonnegative digit words at the corresponding integer cap.

Conversely, below $(p/V_k)^{1/D}$ any nonzero native word difference has absolute norm less than $p$ and cannot vanish at even one selected root. Native relations vanish at every root. Here $\log(p/V_k)\gg n$ since $H\le1/16$ and $D\log n=o(n)$. The hypothesis $D^{3/2}\log(2D)=o(n)$ makes the rounding cost negligible relative to $(p/V_k)^{1/D}$, uniformly at the two widths. Combining the integer upper and lower bounds proves (1).

## Rounding the measured caps

Write $W=2\log L_m-\log L_n$. Subtraction in (1) gives

~~~math
                 D W=\log p-u\log n+O(D\log(2D)).
~~~

The rounding error in $\log p/W$ is $O(D^2\log n/n)$ since $u\le D$. After recovering $D$, the error in $(\log p-DW)/\log n$ as an estimate for $u$ is $O(D\log(2D)/\log n)$. Finally $D(\log L_m-\log L_n)/(n-m)$ differs from $H$ by $O(D\log(2D)/n)$, since $\log(n/m)=O(1)$. These bounds allow the source, the prime and the residue roots to vary together.
