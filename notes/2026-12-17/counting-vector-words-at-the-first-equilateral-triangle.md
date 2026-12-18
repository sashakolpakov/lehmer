# Counting vector words at the first equilateral triangle

For $`r\ge1`$ let $`u_j=(\mathbf 1_{i\le j})_{1\le i\le r}`$ for $`0\le j\le r`$. A word of width $`N`$ chooses one of these $`r+1`$ letters at each position. For any field element $`x`$ write

~~~math
  C_N(x)=\left\{\sum_{\ell=0}^{N-1}x^\ell u_{j_\ell}:
                         0\le j_\ell\le r\right\}.
~~~

**Theorem.** Let $`\lambda`$ be a Salem number of degree $`d`$ with $`r\lambda(\lambda^2-1)<1`$. Put $`V_N=\lambda^N N^{d-2}`$. Uniformly for $`N\ge1`$, and for every prime $`p`$ and root $`x\in\mathbb F_p`$ of the minimal polynomial of $`\lambda`$,

~~~math
       |C_N(\lambda)|\asymp_{\lambda,r} V_N^r,\qquad
       |C_N(x)|\asymp_{\lambda,r} \min\{p,V_N\}^r.                      \tag{1}
~~~

For $`r=2`$ the three letters are $`(0,0),(1,0),(1,1)`$. The degree-ten Salem number $`\lambda=1.176280818\ldots`$ satisfies $`2\lambda(\lambda^2-1)<1`$, already from $`\lambda<1.18`$. In the first-width argument, the factor $`N^{2(d-2)}`$ in (1) supplies the logarithmic correction. At sufficiently large primes $`p\equiv1\bmod3`$ with a root of its polynomial, the first ordinary binary width containing an affine image of the three cube roots of unity is $`(\ln p)/(2\ln\lambda)-8(\ln\ln p)/\ln\lambda+O_\lambda(1)`$. [First-width proof and lower bound](ordinary-subset-sums-covering-an-additive-basis-of-polygon-vertices.md#the-logarithmic-correction-at-the-degree-ten-benchmark)

## Real coordinates and a simplex covering

Let $`g=(r+1)^{-1}\sum_{i=0}^r u_i`$, $`v_i=u_i-g`$, and $`K=\mathop{\mathrm{conv}}(v_0,\ldots,v_r)\subset\mathbb R^r`$. The vertices are affinely independent, have sum zero, and contain zero in the interior of their convex hull. In particular $`-v_i=\sum_{j\ne i}v_j\in rK`$.

Put $`t=\lambda^2`$, choose $`s\ge1`$, and set $`m=2s+1`$, $`S=\sum_{a=0}^{s-1}t^a`$, $`\rho=\lambda^m`$, $`B=\lambda^{2s}`$. Choose $`s`$ large enough that $`r\rho<S+r`$. This is possible because $`r\rho/t^s=r\lambda<1/(t-1)`$, the limit of $`(S+r)/t^s`$. With $`D=\sum_{a=0}^{s-1}t^a\{v_0,\ldots,v_r\}`$ one has the exact covering

~~~math
                             D+rK=(S+r)K.                                \tag{2}
~~~

Indeed, for $`w>0`$ and $`\gamma\ge rw`$, every point of $`(w+\gamma)K`$ has a barycentric coefficient of size at least $`(w+\gamma)/(r+1)\ge w`$ when the coefficients sum to $`w+\gamma`$. Subtract $`w`$ times that vertex. The remainder is in $`\gamma K`$. The reverse containment follows from convexity. Apply this identity at successive weights $`w=t^a`$ with $`\gamma=r+\sum_{b<a}t^b`$. The required inequality follows from $`\gamma-rt^a=(t^a-1)((t-1)^{-1}-r)\ge0`$ since $`r(t-1)<1`$.

We shall pair two positions at a fixed separation $`M`$. Put $`A=1+\lambda^M`$ and take $`M`$ large enough that $`r\rho+rB/A\le S+r`$. In a block one free letter $`b\in\{v_i\}`$ and $`s`$ paired letters produce the real update

~~~math
                    y'=\rho y+B b+A d_0,\qquad d_0\in D.
~~~

For every $`y\in-ArK`$ and every prescribed $`b`$, some $`d_0`$ gives $`y'\in-ArK`$. In fact $`u=-y/A\in rK`$ and $`-b\in rK`$, so $`\rho u-(B/A)b\in (r\rho+rB/A)K\subset (S+r)K`$. By (2), subtracting a suitable $`d_0`$ leaves $`-y'/A\in rK`$.

## Neutral coordinates and the choice of paired positions

Choose $`z_1,\ldots,z_q`$, one conjugate in each reciprocal pair on the unit circle, so $`2q=d-2`$. Their arguments in turns are rationally independent together with one. Indeed, if $`\prod_i z_i^{a_i}`$ is a root of unity, apply an automorphism of the splitting field carrying $`z_j`$ to $`\lambda`$. Only $`z_j^{-1}`$ can map to $`\lambda^{-1}`$, and it was omitted from the list. All other listed conjugates therefore map to unit-modulus numbers. Taking absolute values gives $`\lambda^{a_j}=1`$ for every $`j`$.

Let $`V=\mathbb C^q`$ as a real Euclidean space, $`W=V\otimes_{\mathbb R}\mathbb R^r`$, and $`R=\mathop{\mathrm{diag}}(z_i^m)`$ on $`V`$. On $`W`$ use the orthogonal action $`U=R\otimes\mathrm{id}`$. Put $`L=d-2`$ and $`D_0=(z_i^{2s})_i`$. The vectors $`R^jD_0`$ for $`0\le j<L`$ span $`V`$. Their complexification has a Vandermonde matrix with bases $`z_i^{m},z_i^{-m}`$, all distinct by angular independence, and nonzero initial coordinates. Consequently

~~~math
 c=\min_{\|w\|=1}\sum_{j=0}^{L-1}
         \left(-\min_{0\le i\le r}\langle w,R^jD_0\otimes v_i\rangle\right)>0.
~~~

Each summand is nonnegative since the vertices have sum zero. If the sum vanished, every displayed inner product would be zero. The vertices span $`\mathbb R^r`$ and the vectors $`R^jD_0`$ span $`V`$, so $`w`$ would be zero. Compactness supplies the positive minimum.

By Kronecker approximation, the vectors $`(z_i^{m\ell+1})_i`$ visit every neighborhood of $`(-1,\ldots,-1)`$ for arbitrarily large $`\ell`$. Choose a single $`M\equiv1\bmod m`$ meeting the real bound above and satisfying

~~~math
 E=(1+z_i^M)_i,\qquad
              Ls\max_i\|v_i\|\,\|E\|\le c/2.                           \tag{3}
~~~

All parameters $`s,m,L,M`$ are now fixed in terms of $`\lambda,r`$.

At index $`j`$, assign the same letter $`a_{j,b}`$ to positions $`mj+2b`$ and $`mj+2b+M`$ for $`0\le b<s`$. Assign a free letter $`b_j`$ to $`mj+2s`$. These classes modulo $`m`$ are respectively the even residues below $`2s`$, the odd residues, and the final residue $`2s`$. Across all indices the positions are distinct. Their real contribution is $`\rho^j(B b_j+A\sum_{b<s}t^b a_{j,b})`$. In the neutral coordinates it is $`U^j`$ times

~~~math
     D_0\otimes b_j+\sum_{b\lt s}(z_i^{2b}E_i)_i\otimes a_{j,b}.
~~~

Thus in descending order of the indices the neutral update sends $`z`$ to $`Uz`$ plus this last displacement. The paired letters perturb it by at most $`s\max_i\|v_i\|\,\|E\|`$ per step. This implements the real update and leaves the free letter available for steering in $`W`$. [Binary paired-position construction](../../research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md#paired-digits-up-to-the-plastic-number)

## A covering of positive volume

Consider $`L`$ steps beginning at neutral state $`z`$. For $`z\ne0`$ set $`w=U^Lz/\|z\|`$, choosing any unit $`w`$ at zero. Choose the $`L`$ free letters separately to minimize their total projection on $`w`$ after the $`L`$ steps. Their projection is at most $`-c`$ by the definition of $`c`$, since their final weights are $`U^j`$ for $`0\le j<L`$ in reverse order. With these free choices fixed, choose the paired letters one step at a time by (2), keeping the real state in $`-ArK`$. By (3) their total neutral projection is at most $`c/2`$. The total displacement from $`U^Lz`$ has norm bounded by a fixed constant $`K_0`$. Hence the final state satisfies

~~~math
                    \|z'\|^2\le\|z\|^2-c\|z\|+K_0^2.                   \tag{4}
~~~

For a sufficiently large fixed $`T`$, (4) decreases the norm by at least $`c/4`$ whenever $`\|z\|\ge T`$. For $`\|z\|\le T`$ the next norm is at most $`T+K_0`$, so the ball of radius $`T+K_0`$ is invariant at block boundaries.

Use $`P=L\lfloor (N-M)/(mL)\rfloor`$ steps for large $`N`$, indexed by $`0\le j<P`$. Every used position is below $`N`$, and $`M\le N-mP<M+mL`$. Prescribe any targets

~~~math
     \vartheta\in\rho^P ArK,\qquad \eta\in W,\quad \|\eta\|\le cP/(8L).
~~~

Initialize the descending recursions at $`y_0=-\rho^{-P}\vartheta\in-ArK`$ and $`z_0=-U^{-P}\eta`$. At the end the states equal the centered word projections minus the two targets. The real error remains bounded. Over $`P/L`$ blocks the neutral state enters and stays in the ball of radius $`T+K_0`$, since a norm above $`T`$ loses at least $`c/4`$ per block. Thus the projected centered words cover both target sets up to a fixed Euclidean error.

Replacing each used $`v_i`$ by $`u_i=v_i+g`$, and taking the letter $`u_0=0`$ on unused sites, adds the same vector $`\sum_{\ell\ \mathrm{used}}\lambda^\ell g`$ to each word and its corresponding conjugate vector at each other embedding. Therefore the ordinary vector words cover a translate of the target product with the same error. Its volume in $`\mathbb R^r\times W`$ is comparable to $`\rho^{rP}P^{r(d-2)}\asymp_{\lambda,r}\lambda^{rN}N^{r(d-2)}`$, since $`K`$ has positive $`r`$-dimensional volume and $`N-mP`$ is bounded. A ball of fixed error radius covers bounded volume there. The number of distinct native words has the claimed lower bound, with a smaller positive constant accommodating the finitely many small widths.

## Matching upper bound and reduction at all widths

Each coordinate of an ordinary word is a binary sum in $`\mathbb Z[\lambda]`$. Its expanding embedding is $`O_\lambda(\lambda^N)`$, its contracting embedding is $`O_\lambda(1)`$ and the unit-circle embeddings have modulus at most $`N`$. A lattice count in the Minkowski embedding of $`\mathbb Z[\lambda]`$ bounds the number of such coordinate values by $`O_\lambda(V_N)`$. One can attach a bounded fundamental cell to every point and enlarge each coordinate range by its fixed diameter. Taking the product over $`r`$ coordinates proves the native upper bound.

At any root $`x`$ modulo $`p`$, a nonzero native coordinate difference $`a`$ reducing to zero has $`p\mid N_{\mathbb Q(\lambda)/\mathbb Q}(a)`$. Indeed the resultant of the minimal polynomial with a signed word representing $`a`$ vanishes modulo $`p`$. The contracting coordinate of $`a`$ is bounded by $`(1-\lambda^{-1})^{-1}`$, and every neutral coordinate has modulus at most $`N`$. The expanding real coordinates of distinct values in one residue class are consequently separated by at least $`p(1-\lambda^{-1})N^{-(d-2)}`$. They lie in an interval of length $`O_\lambda(\lambda^N)`$. Each coordinate has at most $`1+C_\lambda V_N/p`$ native lifts in that residue class.

A modular vector therefore has at most $`(1+C_\lambda V_N/p)^r`$ distinct native lifts. Dividing the native lower bound by this multiplicity gives the second lower bound in (1). Both $`p^r`$ and the native count bound the modular count from above. [Coordinate norm spacing for binary sums](../../research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md#reducing-the-binary-words-in-a-prime-field)
