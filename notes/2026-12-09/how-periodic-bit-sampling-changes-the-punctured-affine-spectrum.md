# How periodic bit sampling changes the punctured affine spectrum

Let $`p`$ be an odd prime, $`y\in\mathbb F_p^\times`$, and fix a mask $`M\subset\{0,\ldots,L-1\}`$ of $`a`$ active phases per period. At phase $`t`$ the walk takes $`v`$ to $`yv+B-B'`$ if $`t\in M`$, and to $`yv`$ otherwise. Active steps use fresh independent fair bits. The phase always advances by one modulo $`L`$. Let $`\mathscr D`$ be the row transition matrix on $`\mathbb F_p\times\mathbb Z/L\mathbb Z`$, and let $`\mathscr K`$ be its principal submatrix after deleting zero at **every** phase. All eigenvalue counts below include algebraic multiplicity.

## Mean radial loss and sector counts

The punctured clock has $`L(p-1)`$ nonzero eigenvalues in the closed unit disk. Their exact mean radial loss is

```math
 \frac{1}{L(p-1)}\sum_{\zeta\in\operatorname{Spec}\mathscr K}-\log|\zeta|
   =\frac aL\left(\log4-\frac{\log p}{p-1}\right).                    \tag{1}
```

Write $`D_t`$ for the full phase transition on the field and $`K_t`$ for its principal submatrix on $`\mathbb F_p^\times`$. Set $`S=D_0\cdots D_{L-1}`$ and $`T=K_0\cdots K_{L-1}`$ in chronological row order. A closed path in the phase coordinate has length divisible by $`L`$. At length $`Lj`$, cyclicity of trace gives $`\operatorname{Tr}\mathscr K^{Lj}=L\operatorname{Tr}T^j`$ and likewise for $`\mathscr D,S`$. Expanding the log determinants at zero gives the polynomial identities

```math
 \det(I-z\mathscr K)=\det(I-z^L T),\qquad
 \det(I-z\mathscr D)=\det(I-z^L S).                                    \tag{2}
```

An inactive $`K_t`$ is a permutation. At an active step, permuting rows by the dilation gives the Dirichlet path matrix on $`1,\ldots,p-1`$ with diagonal $`1/2`$ and nearest-neighbor entries $`1/4`$. Four times this matrix has leading principal determinants $`d_0=1`$, $`d_1=2`$, $`d_j=2d_{j-1}-d_{j-2}=j+1`$. In particular $`|\det K_t|=p\,4^{-(p-1)}`$ and $`|\det T|=(p\,4^{-(p-1)})^a`$. Equation (2) gives all $`L`$-th roots of each eigenvalue of $`T`$; their product in absolute value is the original modulus. Substochasticity bounds each clock modulus by one. Taking logarithms proves (1).

For $`a>0`$ and $`b>0`$, (1) and Markov's inequality put a fraction at least $`1-(\log4-\log(p)/(p-1))/b`$ in the annulus $`e^{-ba/L}\le |\zeta|\le1`$. If $`a=0`$ all moduli are one. For **any** radial band containing $`N`$ eigenvalues and any half-open angular interval $`I`$ of width $`2\pi u`$, the count in their intersection differs from $`uN`$ by at most $`N/L`$. Indeed the band contains whole packets of $`L`$ equally spaced roots, and a packet contributes either $`\lfloor Lu\rfloor`$ or $`\lceil Lu\rceil`$ points to $`I`$.

Consequently if $`a/L\to0`$ and $`L\to\infty`$, the normalized counting measures converge weakly to uniform arclength on the unit circle. The mass inside each fixed radius $`r<1`$ is at most $`(a/L)\log4/(-\log r)`$, and the angular discrepancy of the full measure is at most $`1/L`$. These bounds are uniform in the prime, multiplier and mask. In particular $`g`$ active steps in a period $`gq`$ have the same mean loss $`(\log4-\log(p)/(p-1))/q`$ for every placement. A near-free lane and any other lane of the same density have identical mean loss.

## The Abel variable and the subset-sum collision

For $`|z|<1`$, take the branch of the log determinant vanishing at zero. The log ratio for killing zero at every phase is

```math
 \log\frac{\det(I-z\mathscr K)}{\det(I-z\mathscr D)}
   =\sum_{j\ge1}\frac{\operatorname{Tr}S^j-\operatorname{Tr}T^j}{j}
       (z^L)^j.                                                         \tag{3}
```

The trace difference counts, with their probabilities, closed paths of $`Lj`$ steps from the starting phase which touch zero at some step. Thus the physical Abel parameter $`z`$ enters the period expansion as $`z^L`$.

To recover the collision of the actual mask after one period, delete **only** the state $`(0,0)`$ from $`\mathscr D`$, obtaining $`\mathscr K_{\rm one}`$. The diagonal resolvent cofactor gives

```math
 \frac{\det(I-z\mathscr K_{\rm one})}{\det(I-z\mathscr D)}
   =[(I-z\mathscr D)^{-1}]_{(0,0),(0,0)}
   =\sum_{j\ge0}(S^j)_{00}(z^L)^j.                                    \tag{4}
```

The coefficient of $`z^L`$ is $`S_{00}=\Pr(\sum_{t\in M}y^{L-1-t}(B_t-B'_t)=0)`$, the fair subset-sum collision on the retained powers. For a mask specified by exponents rather than phases, take the reflected set of phases $`t=L-1-i`$. When the period contains a single active phase, the period update has the form $`v\mapsto y^L v+c(B-B')`$ with $`c\ne0`$, and dilation by $`c^{-1}`$ identifies it with the ordinary difference walk at $`y^L`$. Pure dilations preserve both zero and its complement, so the same identification carries $`T`$ to its punctured matrix. With several active phases a path can hit zero and leave before the boundary, which is precisely the difference between (3) and (4).

These identities apply directly to any high-order multiplier. Sparse periodic sampling by itself forces a uniform unit-circle limit on the clock graph. An estimate for the ordinary affine graph, which uses a fresh pair of bits at every step, requires control of the original return probabilities or its own punctured spectrum. [The ordinary affine annular moment](the-outer-annular-moment-at-the-sum-of-two-affine-multipliers.md#comparing-each-observable-with-the-collision-probability)
