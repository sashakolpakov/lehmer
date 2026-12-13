# How much of the quadratic count can be predicted from prime congruences?

Fix $`0<u<\ln2`$. Let $`S_m(p)`$ be the sum of the Legendre symbols $`\chi_p(x)`$ over $`x\in\mathbb F_p^\times`$ whose first $`m`$ binary powers give fewer than $`e^{um}`$ subset sums and for which $`{\rm ord}(x^2)>p^{1/3}`$. Write $`K_m(\alpha)`$ for the same support size over the algebraic numbers and $`g(\alpha)=\inf_m(\ln K_m(\alpha))/m`$. Prime averages in this note are dyadic with $`m`$ fixed first. [Definition of the signed count and its exact prime mean](quadratic-residues-among-slow-binary-multipliers.md)

Suppose one infinite-order algebraic unit satisfies $`g(\alpha)<u`$. Then for all sufficiently large $`m`$, **every** modulus $`q`$ and every real function $`b`$ of the reduced prime residue class,

```math
 \lim_{X\to\infty}\mathbb E_{X\lt p\le2X}|S_m(p)-b(p\bmod q)|\gg_{\alpha,u}m.    \tag{1}
```

The choice of $`q`$ and $`b`$ can depend on $`m`$. In particular the mean-square error is at least a constant times $`m^2`$. Taking $`b`$ to be the conditional mean gives linear first moments of both the positive and negative residuals. At $`u=(\ln2)/4`$, the degree-ten Lehmer number meets the hypothesis unconditionally. This explains why a sublinear signed *mean* at the rate of the quadratic test cannot follow from a sublinear bound on typical error in the first absolute-moment sense. [Degree-ten width estimate](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md)

There is also a quantitative bound after including nonabelian characters in the predictor. Choose $`a=0,1`$ or $`2`$, and specify any collection of irreducible finite-image Galois characters $`\pi`$ of total cost $`\sum_\pi(\dim\pi)^a\le N`$. Allow arbitrary complex coefficients for these characters and an arbitrary predictor from prime congruences. The least mean-square error of this form satisfies

```math
 \lim_{X\to\infty}\mathbb E_p |S_m(p)-{\rm predictor}(p)|^2
       \gg_{\alpha,u,a}\frac{m^2}{(1+N)^{1/(1+a)}}
       \qquad(0\le N\le c_{\alpha,u,a}m^{1+a}).                            \tag{2}
```

Here Frobenius is evaluated outside the finitely many ramified primes. Cost zero-exponent means the number of chosen irreducible characters. The other two choices count representation dimension and the dimension of the corresponding matrix-coefficient spaces, respectively. The exponent in (2) is attained on the particular subfamily constructed below. Its rate for the full signed count may be slower.

## The representation giving the actual prime count

Let $`G={\rm Gal}(\overline{\mathbb Q}/\mathbb Q)`$ and use Haar probability. At fixed width, the noncyclotomic algebraic bases that qualify are a finite union of conjugacy classes. They are roots of signed word differences. With the order cutoff, the finite-field count agrees outside a set of dyadic prime density zero with the signed count at Frobenius on this finite set. The count is bounded at fixed width even on the exceptional set. These assertions follow by excluding finitely many nonzero resultants and the prime divisors of norms of $`\alpha^{2j}-1`$ for $`j\le(2X)^{1/3}`$. [Fixed-width transfer](quadratic-residues-among-slow-binary-multipliers.md#what-the-prime-average-counts)

Over each conjugate base take the complex-valued functions on its two square roots that change sign under negation. The direct sum of these one-dimensional spaces over all qualifying bases is a genuine representation with character $`s_m`$. The trace on a fixed base is $`+1`$ if Frobenius fixes its square roots and $`-1`$ if it interchanges them. Thus each mean in (1) and (2) equals the corresponding Haar integral by finite Chebotarev. A function on primes modulo $`q`$ corresponds to a linear combination of characters of the finite abelian group $`(\mathbb Z/q)^\times`$.

## One slow algebraic unit supplies many common summands

Let $`d=[\mathbb Q(\alpha):\mathbb Q]`$. Choose $`L`$ so that $`K_j(\alpha)<e^{uj}`$ for all $`j\ge L`$, which is possible by subadditivity. For every odd $`k\le M=\lfloor m/L\rfloor`$, every $`k`$-th root of any conjugate of $`\alpha`$ also qualifies. Indeed partition the positions modulo $`k`$ and multiply the bounds for the block supports. Distinct $`k`$ give disjoint bases since their positive absolute logarithmic heights are $`h(\alpha)/k`$. Put $`K=\mathbb Q(\alpha)`$. The sign representation above these $`k`$-th roots is induced from $`G_K`$. On the $`k`$-point fiber above $`\alpha`$ it is the usual affine permutation action tensored by the fixed character on $`\sqrt\alpha`$. This identification sends each square root $`z`$ to $`z^k`$, with $`(-z)^k=-z^k`$.

There exists an even integer $`B`$ depending only on $`\alpha`$ with the following property. For $`(k,B)=1`$, the action on the $`k`$-point fiber is the full affine group modulo $`k`$ even over a fixed normal field $`F`$ containing all the conjugates of $`\alpha`$ and their square roots. To prove this, take such a finite $`F`$ and include in $`B`$ the primes in a conductor of $`F\cap\mathbb Q^{\rm ab}`$. For each conjugate $`\beta`$, only finitely many primes $`\ell`$ allow an $`\ell`$-th root in $`F`$, by Northcott applied to its height $`h(\beta)/\ell`$. Include them in $`B`$. At any remaining prime $`\ell`$, the polynomial $`T^\ell-\beta`$ is irreducible over $`F`$. A factor of degree strictly between zero and $`\ell`$ would supply a radical whose norm, raised to the power $`\ell`$, equals $`\beta`$ raised to that degree. Bézout would then give a root in $`F`$. The degree-$`\ell`$ radical extension cannot be Galois, as a splitting field would contain the cyclotomic extension of degree $`\ell-1`$. In particular a radical cannot lie in the abelian extension $`F(\mu_\infty)/F`$.

Over $`F(\mu_\infty)`$, the group on the $`k`$-point fiber acts by translations. If its order were $`b<k`$, the $`b`$-th power of a radical would be fixed, giving a forbidden prime radical for a prime dividing $`k/b`$. Hence all translations occur. The conductor choice gives the full unit group modulo $`k`$ over $`F`$, proving the affine assertion. The same proof applies at the least common multiple of any finite collection of good moduli.

For each $`t`$ prime to $`B`$, write $`E_t`$ for the representation induced from the square-root sign times the space of additive Fourier characters of *exact* order $`t`$ on the $`t`$-th roots of $`\alpha`$. Choosing a different origin on a fiber only multiplies these Fourier vectors by scalars. This space is stable under the affine action. At each good multiple $`k`$ of $`t`$, pullback along $`z\mapsto z^{k/t}`$ identifies it with the order-$`t`$ part of the $`k`$-fiber. Distinct orders give disjoint Fourier parts. The genuine subrepresentation obtained by taking all good $`k\le M`$ therefore has character

```math
 A_M=\sum_{\substack{t\le M\\(t,B)=1}}c_{M,t}\,e_t,
 \qquad e_t={\rm tr}(E_t),\qquad
 c_{M,t}=\#\{j\le M/t:(j,B)=1\}.                                          \tag{3}
```

Every constituent of $`E_t`$, for $`t>1`$, is orthogonal to all abelian characters of $`G`$. Indeed on $`G_{F(\mu_\infty)}`$ all its weights have exact order $`t`$, whereas every abelian character is trivial there by Kronecker–Weber. The same argument gives disjoint irreducible constituents at different $`t`$. Over $`G_F`$, the restriction of $`E_t`$ is a sum of $`d`$ representations each of dimension $`\varphi(t)`$ and irreducible there. In each fiber the translation weights have multiplicity one and the units act transitively on weights of exact order $`t`$. In particular each rational Galois constituent of $`E_t`$ has dimension at least $`\varphi(t)`$. Also

```math
                 1\le\|e_t\|_2^2\le d.                                     \tag{4}
```

For the upper bound the underlying character over $`G_K`$ has squared norm one by the same irreducibility, including at $`t=1`$. The trace of its induction at $`g`$ is a sum over fixed cosets. Cauchy–Schwarz costs at most a factor $`d`$. Integration of the sum of the squared terms gives precisely the squared norm over $`G_K`$. This proves (4).

## Lower bounds after prediction and sharpness on one family

For any one fixed good $`t>1`$, choose an irreducible constituent $`\pi_t`$ of $`E_t`$. Its inner product with $`s_m`$ is at least $`c_{M,t}`$, because all remaining sources are genuine representations and multiplicities add. Its inner product with every congruence predictor is zero. Since $`|{\rm tr}\,\pi_t|\le\dim\pi_t`$ and $`c_{M,t}\gg_{t,B}M`$, this proves (1). The centered positive- and negative-part claim follows from their equal integrals.

For large $`Q`$, at least $`c_B Q`$ integers $`Q\le t\le2Q`$ are prime to $`B`$ and satisfy $`\varphi(t)\ge c_B Q`$. The coprime condition holds with fixed positive density. The mean of $`t/\varphi(t)`$ on this interval is bounded absolutely, by expanding it as $`\sum_{j\mid t}\mu^2(j)/\varphi(j)`$ and summing first over $`t\le 2Q`$. Indeed $`\sum_j\mu^2(j)/(j\varphi(j))`$ converges by its Euler product. Markov's inequality now gives the assertion. Choose $`Q`$ of order $`(1+N)^{1/(1+a)}`$ with a sufficiently large implied constant. The budget removes the chosen $`\pi_t`$ at at most half these indices. If $`2Q\le M`$, each remaining one occurs with multiplicity at least $`c_{M,t}\gg_B M/Q`$. Apply Bessel's inequality to these orthogonal characters to get (2). Enlarging the fixed lower cutoff on $`Q`$ accommodates bounded $`N`$.

Conversely, keeping all constituents of $`E_t`$ for $`t\le Q`$ costs $`O_{d,a}(Q^{1+a})`$ by dimension and (4). The squared error for $`A_M`$ is then at most $`dM^2\sum_{t>Q}t^{-2}\ll_d M^2/Q`$. Thus (2) gives the exact order of the best error for this subfamily throughout the stated range of budgets, with constants depending on the source and rate. In particular the slow decay is present even for a single known algebraic source.

## The limiting coefficients of this subfamily

Put $`\rho=\varphi(B)/B`$. Orthogonality, (4), and $`c_{M,t}\le M/t`$ give the convergent character series

```math
            A_M/M\longrightarrow \rho\sum_{(t,B)=1}\frac{e_t}{t}
                      \qquad\text{in }L^2(G).                              \tag{5}
```

The convergence follows by taking a finite set of indices first and then bounding the squared tail by $`d\sum_{t>Q}t^{-2}`$. When the base embedding is marked and primes are averaged as degree-one prime ideals of $`K`$, the corresponding characters over $`G_K`$ have squared norm exactly one. Degree-one primes suffice in the dyadic norm average because higher residue degrees contribute $`O_K(\sqrt X\ln X)`$ prime ideals of norm at most $`2X`$. In this version the squared norm of the limiting tail beyond $`Q`$ is exactly

```math
 \rho^2\sum_{\substack{t>Q\\(t,B)=1}}t^{-2}=\frac{\rho^3}{Q}+O_B(Q^{-2}),  \tag{6}
```

by partial summation of the periodic coprimality condition. Formulas (5) and (6) account for the fluctuations of the selected family. The uniform sublinear estimate for the *signed mean* of the entire deficient set at a positive rate remains open.
