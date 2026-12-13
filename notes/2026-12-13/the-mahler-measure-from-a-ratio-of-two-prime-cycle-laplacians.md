# The Mahler measure from a ratio of two prime-cycle Laplacians

Fix a nontorsion algebraic unit $`\alpha`$ with minimal polynomial $`P`$, degree $`d`$ and Mahler measure $`1<M<2`$. Let $`x`$ be any root of $`P`$ in $`\mathbb F_p`$, and $`n=\lceil\log_2 p\rceil`$. Write $`\|t\|`$ for distance to the nearest integer and let $`u`$ count the conjugates of $`\alpha`$ on the unit circle. Define two statistics of the prime cycle,

```math
 D_n(x)=\min_{h\in\mathbb F_p^\times}
     \frac{\sum_{j=1}^{n-1}\sin^2(\pi h x^j/p)}{\sin^2(\pi h/p)},
 \qquad
 E_n(x)=\min_{h\in\mathbb F_p^\times}
     \frac{\sum_{j=1}^{n-1}\|h x^j/p\|^2}{\|h/p\|^2}.
```

Both have, along **every** sequence of reducing primes and uniformly in the choice of root, the same expansion

```math
      \frac{1}{M^2-1}
        -\frac{u M^2}{(M^2-1)^2 n}+O_\alpha(n^{-2}).                        \tag{1}
```

If $`u=0`$ the error from the limit is exponentially small in $`n`$. The first statistic is the least generalized eigenvalue, off constants, for the sum of the undirected cycle Laplacians with jumps $`x,\ldots,x^{n-1}`$ relative to the ordinary jump-one Laplacian. Indeed each character diagonalizes both, and their individual jump eigenvalues are $`4\sin^2(\pi h x^j/p)`$. The kernels, edges and test functions here are all on the original $`C_p`$.

For the absolute circle distance, the corresponding minimum ratio has a limit $`C_1(\alpha)`$ satisfying

```math
                      C_1(\alpha)\ge\frac1{M-1}.                              \tag{2}
```

Equality holds for every Salem number in this range. The proof also applies at $`n=\lfloor c\ln p\rfloor`$ when $`c\ln M<1`$ and $`M>1`$ is arbitrary. The source $`\alpha`$ is fixed in these limits.

## The stable sequences and the two constants

For $`q=1,2`$ minimize $`\sum_{j\ge1}|s_j|^q`$ over the real sequences
$`s_j=\sum_{|\lambda|<1}a_\lambda\lambda^j`$ with $`s_0=1`$, where $`\lambda`$ ranges over contracting conjugates and the coefficients respect complex conjugation. Denote the minimum by $`C_q`$. It exists by finite dimensionality and injectivity of evaluation on the first $`d`$ sites. Every shifted stable sequence therefore satisfies $`\sum_{j>k}|s_j|^q\ge C_q|s_k|^q`$.

Set $`r=M^{-1}`$. The product of the contracting moduli equals $`r`$ since $`\alpha`$ is a unit. Form the Blaschke product $`B(z)=c\prod_{|\lambda|<1}(z-\lambda)/(1-\overline\lambda z)`$, choosing $`c=\pm1`$ so that $`B(0)=r`$. Its coefficients $`b_j`$ are real, its circle modulus is one, and $`\sum_j b_j s_j=0`$ since $`B(\lambda)=0`$ at every contracting root. Write $`k(z)=1-rB(z)`$. Its coefficient norm squared is $`1-r^2`$ by Parseval and its constant coefficient is $`1-r^2`$. Its numerator over $`\prod(1-\overline\lambda z)`$ has degree strictly less than the number of roots: the top coefficients cancel by the choice of $`c`$. Its coefficients accordingly form a stable sequence by partial fractions. For any stable $`s`$, the coefficient inner product $`\langle s,k\rangle=s_0`$. Cauchy–Schwarz, with equality for $`k/(1-r^2)`$, gives

```math
                    C_2=\frac{1}{1-r^2}-1=\frac1{M^2-1}.                    \tag{3}
```

The same projection determines the best linear predictor of the first random sign. [Stable projection onto the contracting modes](../../solved-conjectures/research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md#the-first-sign-and-its-linear-predictor)

For $`q=1`$, let $`H=(1-B)/(1+B)`$, with $`H(0)=(1-r)/(1+r)`$ and $`H(\lambda)=1`$. It has positive real part in the disk. Each nonconstant Taylor coefficient satisfies $`|H_j|\le 2H(0)`$: integrate $`e^{-ijt}\Re H(\rho e^{it})`$ over the circle, bound by the constant coefficient and let $`\rho\uparrow1`$. Evaluation at the contracting roots gives $`(1-H(0))s_0=\sum_{j\ge1}H_j s_j`$. Thus $`C_1\ge(1-H(0))/(2H(0))=1/(M-1)`$. For a Salem number the sole contracting root is $`1/M`$ and its geometric sequence attains this value. This phase-independent bound concerns the absolute value at every time. [Real Salem zonotope and the signed integer packing](the-best-real-linear-bound-on-disjoint-salem-representations.md)

## Lifting the optimizing characters to real recurrences

For $`n\ge d+1`$ write $`Q_{n,q}`$ for the minimum of $`\sum_{j=1}^{n-1}|t_j|^q`$ over real linear functionals on $`\mathbb R[T]/(P)`$ with $`t_j=\ell(T^j)`$ and $`t_0=1`$. These minima increase to $`C_q`$. Indeed stable sequences are admissible, and the values of minimizers on a basis are bounded. Taking a subsequence and using Fatou gives a summable $`q`$th power in the limit. A sequence solving the recurrence and tending to zero consists solely of contracting modes, by applying the inverse conjugate Vandermonde matrix to successive blocks of length $`d`$.

Now let $`\chi`$ range over characters of the additive order $`\mathbb Z[\alpha]`$, valued in $`\mathbb R/\mathbb Z`$. The ratio of $`\sum_{j=1}^{n-1}\|\chi(\alpha^j)\|^q`$ to $`\|\chi(1)\|^q`$, over nonzero denominators, has infimum **exactly** $`Q_{n,q}`$ for all sufficiently large $`n`$. The upper bound follows by scaling a minimizing functional into a small interval. For the lower bound suppose a sequence of characters violates it as $`n\to\infty`$. If $`\|\chi(1)\|\to0`$, all their centered phases in the given window have magnitude $`O_\alpha(\|\chi(1)\|)`$. Every recurrence defect is an integer of magnitude less than one, hence zero. These centered lifts already give the real lower bound.

Otherwise take a subsequence converging on the power basis with initial distance tending to $`\delta>0`$. Fatou gives a limiting character with finite sum of $`q`$th powers of its forward distances. Its centered phases tend to zero, so all sufficiently late defects vanish. They agree there with a stable real sequence $`s`$. Since $`P(0)=\pm1`$, this identity propagates backwards modulo one. If some $`|s_k|>1/2`$, take the last such $`k\ge0`$. The subsequent terms are unwrapped and their $`q`$th powers total at least $`C_q|s_k|^q>C_q\delta^q`$. If there is no such index, the stable inequality gives at least $`C_q\delta^q`$. The supposed violating sequence forces equality by Fatou and $`Q_{n,q}\to C_q`$. Consequently it has the second type of limit, with $`|s_0|=\delta`$. For each $`j\ge1`$, the term there plus its future costs at least $`(1+C_q)|s_j|^q`$, so $`\sup_{j\ge1}|s_j|\le\delta(C_q/(1+C_q))^{1/q}<1/2`$.

The centered lifts at sites $`j\ge1`$ now converge pointwise to $`s_j`$ without a tie ambiguity. Their total $`q`$th powers converge to the limiting total, by equality in the bounds just established. Padding with zeros beyond each window, convergence is uniform: a finite prefix captures all but arbitrarily little of the limiting norm, and hence all but arbitrarily little of the norms of the approximants. At zero choose a representative tending to $`s_0`$, changing by one if needed at a tie. Its magnitude is at least the centered distance. Uniform convergence makes every integer recurrence defect zero simultaneously through the growing window. Dividing the real recurrence by its initial value disproves the alleged violation.

The infimum of the **sine-squared** ratio over the same characters also equals $`Q_{n,2}`$ for all sufficiently large $`n`$. Infinitesimal scaling gives the upper bound. For a contrary sequence take ratios at most $`Q_{n,2}`$ and pass to a limiting character as before, using $`2\|t\|\le|\sin\pi t|\le\pi\|t\|`$. A nonzero initial limiting distance is impossible. In fact if there is a last wrap, the subsequent sine squares total at least $`4C_2|s_k|^2>C_2`$. Otherwise let $`k`$ maximize $`|s_k|`$ over $`k\ge0`$. Since $`\sin(\pi t)/t`$ strictly decreases on $`(0,1/2]`$ and the nonzero stable sequence has arbitrarily small nonzero terms after $`k`$, its subsequent sine squares total **strictly more** than
$`C_2\sin^2(\pi s_k)\ge C_2\sin^2(\pi s_0)`$.

Thus the initial distance tends to zero, all phases are uniformly small, and the centered values solve the exact recurrence. Normalize by the signed initial phase so that $`t_0=1`$. Taylor expansion uniformly across the window gives $`\sum_{j=1}^{n-1}|t_j|^2\le C_2+o(1)`$. A pointwise subsequential limit is a stable minimizer. Its total squared norm is attained and its later values have modulus at most $`\sqrt{C_2/(1+C_2)}<1`$. By the same finite-prefix argument there is uniform convergence even in the moving window, so eventually every later centered phase has modulus less than the initial one. Monotonicity of $`\sin(\pi t)/t`$ then bounds the sine ratio below by the real squared ratio, itself at least $`Q_{n,2}`$. This proves the claim.

## The actual prime characters

Let $`v_j`$ be the power-basis coordinates of $`\alpha^j`$, set $`G_n=\sum_{j=0}^{n-1}v_jv_j^{\mathsf T}`$, and define $`R=d\sqrt n(M^{n-1}/p)^{1/d}`$. Every real functional on $`\mathbb R[T]/(P)`$ can be approximated, through the full window, by a character from the prime cycle with Euclidean phase error at most $`R`$ in turns. Indeed for the index-$`p`$ reduction kernel $`I`$, every nonzero member has algebraic norm divisible by $`p`$. If its coordinate vector is $`w`$, represent it as $`\sum a_jv_j`$ with least $`\ell^2`$ coefficient norm $`t=\|G_n^{-1/2}w\|`$. At each embedding $`\sigma`$ its modulus is at most $`t\sqrt n\max(1,|\sigma\alpha|^{n-1})`$. Multiplying gives $`t\ge n^{-1/2}(p/M^{n-1})^{1/d}`$. Euclidean covering transference in the dual lattice $`G_n^{1/2}I^*`$ yields the claim; the classes of $`I^*`$ modulo integral vectors are exactly the reduced characters. [Prime character approximation](../../solved-conjectures/research/lehmer-mahler-measure/how-much-of-the-first-bit-a-single-character-detects.md#approximation-by-actual-prime-field-characters) · [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

For the squared circle ratio take a real minimizer and scale by a fixed $`\theta>0`$ small enough that all target phases have modulus at most $`1/4`$. Their Euclidean norm is at most $`\theta\sqrt{1+C_2}`$. The reduced approximant has initial distance bounded below and, by the triangle inequality in the Euclidean norm, perturbs the squared ratio by $`O_\alpha(R)`$. For the absolute ratio the same argument with a real $`q=1`$ minimizer costs $`O_\alpha(\sqrt n R)`$. For the sine ratio use the quadratic minimizer scaled by $`\theta=R^{1/3}`$. Its sine ratio differs from its real ratio by $`O_\alpha(\theta^2)`$ by the uniform Taylor bound. The componentwise sine is $`\pi`$-Lipschitz in real lifts; in absolute value it is also $`\pi`$-Lipschitz on the circle. A displacement of Euclidean norm $`R`$ therefore changes the ratio by $`O_\alpha(R/\theta)`$ since the denominator on the unsquared scale is comparable to $`\theta`$. In particular the approximating characters are nontrivial. For all sufficiently large reducing primes we have proved

```math
         0\le E_n(x)-Q_{n,2}\le O_\alpha(R),\qquad
         0\le D_n(x)-Q_{n,2}\le O_\alpha(R^{2/3}).                           \tag{4}
```

Both errors decay exponentially in $`n`$ in the stated range. This also proves convergence in (2).

## The number of neutral conjugates in the next term

Put $`\ell_n=v_0^{\mathsf T}G_n^{-1}v_0`$. Least squares gives $`Q_{n,2}=\ell_n^{-1}-1`$. Removing the initial column leaves the preceding Gram matrix conjugated by multiplication by the unit, with determinant of modulus one. The rank-one determinant identity gives $`1-\ell_n=\det G_{n-1}/\det G_n`$. We claim that for constants $`a>0`$ and $`b`$ depending on the fixed unit,

```math
       \det G_n=a M^{2n}n^u(1+b/n+O_\alpha(n^{-2})).                        \tag{5}
```

Pass to the row matrix $`(\lambda^j)_{\lambda,\,0\le j\lt n}`$ for all conjugates. This fixed change of basis multiplies the Gram determinant by a positive constant. Divide every expanding row by $`\lambda^{n-1}`$, extracting $`M^{2(n-1)}`$ from the determinant. The stable and rescaled expanding rows localize at opposite ends: the former are $`\lambda^j`$ and the latter are $`(\lambda^{-1})^{n-1-j}`$. Their respective Gram matrices converge exponentially to invertible fixed matrices by the geometric series and independence of the roots. Their mutual inner products decay exponentially, since $`\sum_{j<n}\rho^j\rho^{n-1-j}=n\rho^{n-1}`$ for some fixed $`\rho<1`$ bounding both types of radial factors.

The neutral block of the Gram matrix is $`nI`$ plus a bounded matrix with zero diagonal, by geometric summation at distinct unit-circle roots. After taking the Schur complement of the two localized blocks, it is $`nI+K_n`$ with $`K_n`$ bounded. Moreover $`\mathop{\mathrm{tr}}K_n=b+O_\alpha(e^{-cn})`$ for some $`c>0`$. For each neutral root $`\zeta`$ its vector of inner products with the stable rows converges exponentially. With the expanding rows it is $`\overline\zeta^{n-1}`$ times a fixed vector to exponentially small error. The scalar phase cancels in the diagonal quadratic form against the inverse expanding Gram matrix. The cross term between the two sets decays exponentially. Summing these diagonal entries proves the claim about the trace. Finally $`\det(I+K_n/n)=1+\mathop{\mathrm{tr}}K_n/n+O_\alpha(n^{-2})`$, giving (5). When $`u=0`$ only the exponentially convergent localized blocks remain.

Take the ratio of (5) at successive indices. It is $`1-\ell_n=M^{-2}(1-u/n+O_\alpha(n^{-2}))`$, since the same first-order $`b/n`$ term occurs in numerator and denominator. Substitution into $`Q_{n,2}`$ and (4) proves (1). Each error constant and the onset of exact lifting may depend on the polynomial. A uniform bound for these graph ratios on a class containing the reductions of all small-measure nontorsion units would imply Lehmer's gap. Establishing such a bound for the varying units remains open.

## A limitation of the absolute-distance norm for real recurrences

The upper bound for a quadratic norm in (3) cannot extend to the absolute sum using only the product of the contracting moduli. There are squarefree real polynomials with constant coefficient one, all having product of contracting moduli $`5/6`$, for which the infimum of $`\sum_{j\ge1}|s_j|`$ over normalized stable sequences tends to infinity. The construction imposes real coefficients. An upper bound restricted to integral algebraic units would require additional arithmetic information.

Put $`G_m(z)=m^{-1/2}\sum_{i=0}^{m-1} z^{3^i}`$. Its circle mean square is one and its fourth moment is $`2-1/m`$ because the unordered pair sums $`3^i+3^j`$ are distinct by their ternary digits. Consequently $`|G_m|\ge1/\sqrt2`$ on circle mass at least $`1/8`$ by Cauchy–Schwarz on that set. Averaging $`\ln M(1-aG_m)`$ over $`a=4e^{it}`$ gives $`\int \ln^+(4|G_m|)`$ by the circle integral of the logarithm of a linear factor. This is at least $`\ln(2\sqrt2)/8`$. Hence a positive-measure set of phases has $`M(1-aG_m)^2>6/5`$. Choose a nonreal phase there avoiding the arguments of the finitely many nonzero reciprocal critical values of $`G_m`$ and their conjugates. As $`a`$ moves down this ray toward zero, the real polynomial

```math
      F_m=(1-aG_m)(1-\overline aG_m)
          =1-2\Re(a)G_m+|a|^2G_m^2
```

has continuous Mahler measure, so choose $`a`$ with $`M(F_m)=6/5`$. Each factor is simple by the critical-value choice, and the two factors have disjoint roots. Since $`F_m(0)=1`$, its stable radial product is precisely $`5/6`$. The positive powers in $`G_m`$ and $`G_m^2`$ do not overlap, and the latter has coefficients at most $`2/m`$. Thus every nonconstant coefficient of $`F_m`$ has magnitude at most $`\max(8/\sqrt m,32/m)`$. At its contracting roots, annihilation by $`F_m`$ yields $`1\le\max(8/\sqrt m,32/m)\sum_{j\ge1}|s_j|`$ for every stable sequence with $`s_0=1`$. This proves the stated divergence with fixed radial product.
