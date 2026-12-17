# How well can a low-rank matrix predict the XOR of two words in a large fiber?

Let $`T(u)=\sum_{i=0}^{n-1}u_i x^i`$ in $`\mathbb F_p`$, with $`p`$ odd and $`x\ne0`$. Write $`Y`$ for the number of ordinary subset sums and $`F=T^{-1}(y)`$ for a largest fiber, of density $`e^{-r}=|F|/2^n`$. On $`F\times F`$ consider the matrix with entry $`T(u\oplus v)`$, where XOR adds bits modulo two. Let $`\delta_k`$ be the largest fraction of entries on which any matrix of rank at most $`k`$ **over the prime field** agrees with this matrix. The predictor may choose arbitrary functions of the row and column words in a rank factorization. A constant predictor agrees on at least $`1/Y`$ of the entries.

At the natural width $`n=\lceil\log_2p\rceil`$ and order at least $`n`$, put $`g=(\ln Y)/n`$.

* At every such prime along any growing sequence, for fixed $`k\ge1`$, agreement $`\delta_k=\exp(-o(b))`$ forces $`\liminf g\ge(\ln2)/(k+2)`$. Here $`b`$ is the largest number of positions on which all subset sums are distinct. In particular inverse-polynomial agreement suffices.
* For the unrestricted uniform growth conjecture, it suffices to treat multipliers for which **every** predictor of rank at most $`\lfloor\kappa/g\rfloor`$ agrees on at most $`Y^{-1/2}`$ of the entries, for an absolute $`\kappa>0`$. This restriction can be imposed on a density-one set of primes in $`\sqrt p<\mathop{\rm ord}_p(x)\le(p-1)/2`$.

## Sampling columns at one prime

For every $`0<\theta<\ln2`$ there is $`c_\theta>0`$ such that, uniformly in $`k\ge1`$ for sufficiently large $`p`$,

~~~math
 2r+k\ln Y\le\theta n
   \quad\Longrightarrow\quad
 \delta_k^{\,k+1}\le3(k+1)e^{-c_\theta b}.                              \tag{1}
~~~

Write a predictor as $`f(u)\cdot h(v)`$ in $`\mathbb F_p^k`$, and call an edge successful if it agrees. Sample a uniform row and $`k+1`$ independent uniform columns. All edges succeed with probability at least $`\delta^{k+1}`$ by Jensen's inequality, where $`\delta`$ is its agreement. Among $`k+1`$ column vectors some vector belongs to the span of the others. By exchangeability the probability of joint success with the last vector in the span of the first $`k`$ is at least $`s=\delta^{k+1}/(k+1)`$.

Fix the first $`k`$ columns so that the conditional probability is at least $`s`$. Let $`A`$ be their common successful neighbors, and $`B`$ the columns whose vectors lie in their span. Successful edges in $`A\times B`$ have mass at least $`s`$ under the uniform measure on $`F^2`$. Partition $`A`$ by the $`k`$ labels on the fixed columns. There are at most $`Y^k`$ classes. On each class times $`B`$, the predicted value depends only on the column, since its vector is a linear combination of the fixed ones.

On a rectangle of mass $`w`$, the two uniform sources have total min-entropy deficit $`2r-\ln w`$ against the full cubes. Rectangles below $`w=\exp(2r-n(\ln2-\epsilon))`$ contribute at most $`Y^k\exp(2r-n(\ln2-\epsilon))`$ to the successful mass. On each remaining rectangle apply the two-source intersection theorem to the column-dependent prediction, using $`T(u\oplus v)=2y-2\sum_i x^i u_iv_i`$ and exchanging the sources. The conditional agreement is at most $`2e^{-c_\epsilon b}`$. The rectangles are disjoint. Choose $`\epsilon=(\ln2-\theta)/2`$ and use $`b\le n`$ to obtain (1). Since $`r\le\ln Y`$, this proves the first assertion. The all-prime bound $`b\gg n(\ln\ln n/\ln n)^3`$ gives the inverse-polynomial example. [Two-source intersection theorem and dissociated-rank estimate](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md)

## Sampling an entire hypercube

For $`t\ge2`$ the $`t`$-dimensional hypercube graph has $`v=2^t`$ vertices and $`m=tv/2`$ edges. Set $`s_t=\pi^2/(8(4t+2))`$ and

~~~math
 J_p(s)=\frac1p\sum_{a\bmod p}
        \exp\left(-s\sum_{i\lt n}\|ax^i/p\|^2\right),
~~~

where the inner norm is distance to the nearest integer. At every odd prime and every width,

~~~math
 \delta_k\le {t(Y-1)+k\choose k}^{2/t}
                 e^{2r/t}\,J_p(s_t)^{1+2/t}.                            \tag{2}
~~~

Sample a uniform word of $`F`$ independently at every vertex. Even vertices index rows, odd vertices index columns. All edges succeed with probability at least $`\delta^m`$ by the hypercube case of Sidorenko's inequality for a nonnegative bipartite kernel. The predictor can be asymmetric. [Hatami, Theorem 2.9(iii)](https://arxiv.org/pdf/0806.0047#page=6)

To count possible edge labels on success, give each vertex $`k`$ indeterminates and write each edge as the dot product of its two vectors. For each attainable assignment of labels from the ordinary support to the edges, take the product over all edges of the univariate Lagrange polynomial selecting its specified label. After substituting the dot products these polynomials are linearly independent over $`\mathbb F_p`$. Evaluating at one choice of vertex vectors per assignment gives an identity matrix. Each product has total degree at most $`t(Y-1)`$ in the variables at any one vertex. Counting monomials separately at the vertices bounds the number of assignments by $`{t(Y-1)+k\choose k}^{v}`$.

For independent uniform words on the **full** cube at the vertices, the probability of prescribing all $`v`$ ordinary vertex endpoints and all $`m`$ XOR endpoints is at most $`J_p(s_t)^{v+m}`$. At a site the Fourier phase, up to a constant of modulus one, is

~~~math
 \exp\left(-\pi i\left(\sum_j z_j\sigma_j+
                         \sum_{ij\ {\rm edge}}z_{ij}\sigma_i\sigma_j\right)\right)
~~~

for independent fair signs. In an induced matching, condition on the signs off its endpoints. The remaining factors separate, and the operator norm of the two-by-two phase matrix divided by two gives the bound $`\sqrt{(1+|\cos(2\pi z_{ij})|)/2}`$ per selected edge. For vertices with disjoint closed neighborhoods, first integrate their signs, take absolute values, and then integrate the neighbor signs. The mean square of the resulting cosine at vertex $`j`$ is $`(1+\cos(2\pi z_j)\prod_{i\sim j}\cos(2\pi z_{ij}))/2`$. By Cauchy–Schwarz this gives the same bound with $`z_j`$ for each selected vertex. The scalar bound in both cases is at most $`\exp(-\pi^2\|2z\|^2/8)`$. [Two-by-two estimate and Fourier inversion](the-spectral-norm-of-xor-labels-in-a-largest-prime-fiber.md#a-cycle-with-both-the-vertex-and-edge-labels-prescribed)

Partition the edges into $`2t`$ induced matchings by direction and parity of the other bits. Color the vertices by summing over their set bits the distinct nonzero vectors assigned to the $`t`$ coordinates in $`\mathbb F_2^{\lceil\log_2(t+1)\rceil}`$. Vertices at distance one or two have different colors, and at most $`2(t+1)`$ colors suffice. Take the geometric mean of all the bounds, padding with empty classes to $`4t+2`$. This gives exponent coefficient $`s_t`$ at every vertex and edge. Multiply over sites and Fourier invert. Doubling preserves the uniform measure on characters, giving the claimed power of $`J_p`$. Conditioning all vertices to lie in $`F`$ costs $`e^{rv}`$. Sum over assignments and take the $`m`$th root to obtain (2).

## Restricting the full growth question

Failure of uniform positive growth supplies nontorsion algebraic units of arbitrarily small positive log measure $`H`$. Fix such a unit $`\alpha`$. For all sufficiently large scalar reductions at primes of natural width, its complete ordinary endpoint partition agrees with the native one. Every signed difference nonvanishing at $`\alpha`$ has nonzero integral norm of absolute value at most $`n^d e^{(n-1)H}<p`$ eventually for this fixed degree $`d`$ and $`H<\ln2`$. Every specified prime vertex or edge label thus lifts to a unique native endpoint. The count of assignments continues to use the rank over $`\mathbb F_p`$.

Consequently (2) holds here with the native character-torus integral $`J_\alpha`$ of the same Gaussian. Doubling preserves Haar measure also on this torus. For $`0<s\le1`$ and sufficiently small $`H/s`$, one has $`J_\alpha(s)\le\exp[-nH(1-Ce^{-cs/H})]`$ with absolute constants. At small $`H`$, $`H/2\le g\le H+O_\alpha(\ln(2n)/n)`$. Using $`r\le\ln Y`$ and taking logarithms in (2) gives, for fixed $`\alpha,t,k`$ as $`n\to\infty`$,

~~~math
 \frac{\ln\delta_k}{\ln Y}
 \le -1+\frac{2k}{t}
          +C(1+2/t)e^{-c s_t/H}+o_{\alpha,t,k}(1).                     \tag{3}
~~~

The binomial factor contributes at most $`(2k/t)\ln Y+O_{t,k}(1)`$. The endpoint and Gaussian bounds give the other terms. [Gaussian and packing estimates](pinned-binary-cubes-and-the-degree-term-at-width-d-over-height.md#pinning-the-vertices) · [Fixed-unit and prime reduction](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md#a-restricted-case-sufficient-for-the-full-growth-bound)

Choose a sufficiently small absolute $`a>0`$ and $`t=\lfloor a/H\rfloor`$. Then $`H/s_t`$ is sufficiently small and the exponential error in (3) is less than $`1/8`$. Choose an absolute $`\kappa>0`$ small compared to $`a`$. Since $`g\ge H/2`$, all $`k\le\kappa/g`$ have $`2k/t<1/8`$. There are finitely many such ranks for each fixed unit, so their remaining errors tend to zero simultaneously. This proves $`\delta_k\le Y^{-1/2}`$ for all sufficiently large reductions at this unit. Taking $`a`$ and then $`\kappa`$ smaller gives any fixed exponent strictly between zero and one in place of $`1/2`$.

A positive proportion of primes yield scalar reductions in the stated order interval for the fixed small units used in the reduction, after power-stable descent and order selection. Intersect with the proposed density-one set and take $`H`$ below the claimed restricted growth exponent. The upper bound on $`g`$ gives a contradiction. This proves sufficiency of the low-rank agreement restriction. Establishing a positive lower bound for $`g`$ throughout that restricted class remains open.

## A test on determinants of the actual labels

Sample $`h`$ rows and $`h`$ columns independently and uniformly from $`F`$, with replacement. Let $`P_h`$ be the probability that their square matrix of actual XOR labels has determinant zero in $`\mathbb F_p`$. For every $`h\ge1`$,

~~~math
                         P_h\le h\,\delta_{h-1},                          \tag{4}
~~~

where $`\delta_0`$ denotes agreement with the zero matrix. Indeed if the final square is singular, some first leading square is singular. Condition on its preceding nonsingular $`j`$-by-$`j`$ square $`D`$, including its sampled row and column words. Write $`c(u)`$ for the row of its $`j`$ column labels at a new word and $`b(v)`$ for the column of its $`j`$ row labels. By the Schur complement, the next square is singular exactly when $`T(u\oplus v)=c(u)D^{-1}b(v)`$. Over all $`u,v\in F`$ the right side is a predictor of rank at most $`j`$. At $`j=0`$ it is zero. A union bound and monotonicity of $`\delta_j`$ give (4).

In particular, use just four independently drawn words, two per side. If the two diagonal products of their two-by-two XOR label matrix are equal with probability at least $`n^{-C}`$ for fixed $`C`$ along a sequence of eligible primes, then $`\liminf g\ge(\ln2)/3`$. More generally inverse-polynomial singularity probability at fixed size $`h\ge2`$ implies $`\liminf g\ge(\ln2)/(h+1)`$ by (1).

The full uniform growth problem can also be restricted using only these determinants. It suffices to treat marks for which $`P_h\le Y^{-1/2}`$ simultaneously for $`1\le h\le 1+\lfloor\kappa/g\rfloor`$, after choosing $`\kappa`$ sufficiently small. Apply (3) with exponent $`3/4`$ in the final agreement bound. The size factor in (4) is bounded for each fixed unit and is eventually at most $`Y^{1/4}`$. The same positive-proportion reduction applies. A lower bound on $`g`$ for the remaining marks is open.
