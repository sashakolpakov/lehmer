# Ternary rank and the signed lags of actual ordinary collisions

Let $`A`$ be a largest fiber of the ordinary binary subset-sum map on any $`n`$ elements of an abelian group. Let $`Y`$ count its distinct endpoints. Independently sample $`U,V`$ uniformly in $`A`$. Their signed difference $`D=U-V`$ is an actual return. Define its integer autocorrelations

~~~math
 b_j(D)=\sum_{i=0}^{n-j-1}D_iD_{i+j},\qquad 1\le j\lt n.
~~~

The bounds below apply to the first $`n`$ powers of any nonzero multiplier modulo any prime. The auxiliary modulus governs the signed autocorrelations alone.

## A rank bound at all lags

Let $`Q`$ be any homogeneous quadratic form over $`\mathbb F_3`$ on the $`n`$ coordinates. Let $`M`$ represent its polar form $`Q(u+v)-Q(u)-Q(v)=u^{\mathsf T}Mv`$, and put $`r=\mathop{\mathrm{rank}}_{\mathbb F_3} M`$. Then

~~~math
 \left|\mathbb E\exp\big(2\pi i Q(D)/3\big)\right|
 \le Y(\sqrt3/2)^r.                                             \tag{1}
~~~

In particular a missing residue of $`Q(D)`$ implies $`Y\ge (2/\sqrt3)^r/2`$. A distribution supported on two vertices of the equilateral triangle of third roots of unity has barycenter of modulus at least $`1/2`$. If all returns in this fiber satisfy $`Q(D)=0`$, the factor $`1/2`$ can be deleted. For $`Q=\sum_j a_j b_j`$ the test uses the ternary rank of the symmetric matrix with zero diagonal and entry $`a_{|i-j|}`$ off the diagonal. A bias $`\eta`$ on a test of rank at least $`\delta n`$ gives $`\ln Y\ge\delta n\ln(2/\sqrt3)+\ln\eta`$, including when the active lags reach the far end of the list.

To prove (1), work first with uniform words on the whole cube. The phase of $`Q(u-v)`$ factors into two one-word phases and the kernel $`\exp(-2\pi i u^{\mathsf T}Mv/3)`$. Pick an invertible $`r\times r`$ minor. Freeze every other input and output bit. Up to one-word phases the remaining binary kernel is a submatrix of the unnormalized Fourier transform on $`\mathbb F_3^r`$, after an invertible linear change to its character labels. The full transform has Euclidean operator norm $`3^{r/2}`$ by orthogonality. With uniform probability measure on the binary $`r`$-cube and normalized kernel summation this gives norm at most $`(\sqrt3/2)^r`$. This bound also holds on the full binary $`n`$-cube. Indeed apply the minor bound to the sliced input and output functions, average over the frozen bits from both words independently, and use Cauchy–Schwarz on their individual slice norms. Apply that bilinear estimate to the two fiber indicators times the one-word phases. Their squared norms equal the fiber density $`\mu=|A|/2^n\ge 1/Y`$. Dividing by $`\mu^2`$ proves (1). For a nonmaximal fiber the same proof gives $`1/\mu`$ in place of $`Y`$.

If $`Q_1,\ldots,Q_k`$ are ternary quadratic statistics and $`r(a)`$ is the polar rank of $`\sum a_jQ_j`$, Fourier inversion gives, for every target $`z\in\mathbb F_3^k`$,

~~~math
 \left|3^k\Pr\{(Q_j(D))_j=z\}-1\right|
 \le Y\sum_{0\ne a\in\mathbb F_3^k}(\sqrt3/2)^{r(a)}.         \tag{2}
~~~

The resulting criterion uses all the ranks and permits test spaces chosen after seeing the multiplier. A missing vector forces an exponential lower bound whenever the sum on the right without $`Y`$ is exponentially small.

## Simultaneous signed lag counts at every fixed modulus

For any integer $`q\ge2`$ write $`\rho_q=\cos(\pi/(2q))`$. For $`1\le k<n`$ and $`z\in(\mathbb Z/q)^k`$, one has

~~~math
 \left|q^k\Pr\{(b_1(D),\ldots,b_k(D))=z\pmod q\}-1\right|
 \le Y(q^k-1)\rho_q^{n-k}.                                     \tag{3}
~~~

Indeed take a nontrivial character with last nonzero lag coefficient $`a_s`$, $`s\le k`$. In its polar matrix use rows $`0,\ldots,n-s-1`$ and columns $`s,\ldots,n-1`$. This square matrix is lower triangular with diagonal $`a_s`$. Again freeze the other bits. For a lower triangular matrix the normalized binary kernel factors into one-bit maps and diagonal unitary factors. Replace the input bits by output bits from the largest index downwards. When replacing $`v_j`$ by $`u_j`$, the off-diagonal phase involving $`v_j`$ and the already introduced $`u_i`$, $`i>j`$, is a diagonal factor. Then sum in $`v_j`$ with the local binary matrix

~~~math
 \frac12\begin{pmatrix}1&1\\1&e^{-2\pi i a_s/q}\end{pmatrix}.
~~~

Its norm is $`\cos(\pi\|a_s/q\|/2)\le\rho_q`$, with $`\|\cdot\|`$ denoting distance to the nearest integer. Multiplying the norms bounds this character by $`Y\rho_q^{n-s}`$ on the fiber pair. Fourier inversion proves (3). No invertibility of $`a_s`$ is required.

Put $`L_q=-\ln\rho_q`$. If $`\ln Y=o(n)`$ and $`k\le\delta n`$ for fixed $`\delta<L_q/(\ln q+L_q)`$, every vector occurs with probability $`q^{-k}(1+O(e^{-c n}))`$ for some $`c>0`$. Every vector is realized by **distinct** words since the diagonal probability is $`1/|A|\le Y2^{-n}`$, negligible relative to $`q^{-k}`$ in this range. At $`q=3`$ this covers every fixed $`\delta<0.1157`$. The residue distinguishes the two signs of each pair contribution. More generally a missing vector even allowing equal words gives the explicit finite bound $`Y\ge \rho_q^{-(n-k)}/(q^k-1)`$.

For total variation from uniform the same character bounds give $`\tfrac12 Y\sqrt{q^k-1}\,\rho_q^{n-k}`$, by Parseval and Cauchy–Schwarz on the output group. Thus all but an exponentially small fraction of the vectors occur for any fixed $`\delta<2L_q/(\ln q+2L_q)`$ on a slow sequence. For ternary residues this includes $`k\le 0.2075 n`$.

## Automatic mean cancellation over the integers

For this estimate sample two **independent fair words on the whole cube** and condition on equality of their endpoints. Thus a fiber of endpoint probability $`\mu_z`$ now has sampling weight $`\mu_z^2/P`$, where $`P=\sum_z\mu_z^2`$. Work at an odd prime with arbitrary site weights $`y_i`$. Write $`C_j=\mathbb E[b_j(D)\mid\text{equal endpoints}]`$, taking $`b_0(D)=\sum_i D_i^2`$. Whenever $`C_0>0`$ put $`E=\sum_{j>0}|C_j|^2/C_0^2`$. Then

~~~math
                 \frac{\ln Y}{n}\ge \frac{\ln(1/P)}{n}
                      \ge \frac{E}{2(1+E)}.                        \tag{4}
~~~

In particular slow growth forces actual cancellation in squared norm over **all** integer lags. A positive lower bound on $`E`$ at any input gives an explicit exponential lower bound there.

For the proof define a probability on $`t\in\mathbb F_p`$ by $`\omega(t)=(pP)^{-1}\prod_i\cos^2(\pi t y_i/p)`$, using additive character orthogonality. Set $`s_i(t)=\tan(\pi t y_i/p)`$, which is finite at odd primes, and $`T_{ij}=\mathbb E_\omega[s_i s_j]`$. The conditional second moment matrix of the signed difference is exactly

~~~math
       K=\mathbb E[DD^{\mathsf T}\mid\text{equal endpoints}]
         =\tfrac12(I+\mathop{\mathrm{diag}}T)-T .                     \tag{5}
~~~

Here $`\mathop{\mathrm{diag}}T`$ denotes the diagonal matrix formed from $`T`$. At a single site the characteristic function of the difference is $`\phi(a)=(1+\cos a)/2`$. Inserting the factor $`D_i`$ in the characteristic function divides out $`\phi(a)`$ and contributes $`i\tan(a/2)`$. Inserting $`D_i^2`$ contributes $`(1-\tan^2(a/2))/2`$. Multiplication across sites and averaging over additive characters gives (5).

Parseval on the prime cycle also gives $`T_{ii}=P^{-1}\sum_z\mu_z^2 m_i(z)^2`$, where $`m_i(z)=\mathbb E[2U_i-1\mid z]`$. Indeed the signed first-bit Fourier numerator is the ordinary word characteristic function multiplied by $`i s_i(t)`$. On each nonempty fiber the relative entropy of its uniform word law against the whole uniform cube equals $`\ln(1/\mu_z)`$. It is at least the sum of the individual marginal relative entropies by entropy subadditivity. The one-bit relative entropy at bias $`m`$ is at least $`m^2/2`$, by its second derivative $`1/(1-m^2)\ge1`$. Thus $`\sum_i m_i(z)^2\le2\ln(1/\mu_z)`$. Jensen in the squared-fiber law gives $`\mathop{\mathrm{Tr}}T\le2\ln(1/P)`$ because its expectation of $`1/\mu_z`$ equals $`1/P`$.

Write $`u=\mathop{\mathrm{Tr}}T/n`$ and $`v(\theta)_j=e^{ij\theta}`$. The nonnegative trigonometric polynomial $`f=v^*Tv/n`$ has circle mean $`u`$. Positivity of (5) gives $`f\le(1+u)/2`$. Its nonconstant Fourier coefficients are $`-C_j/n`$ at both signs of each lag. Therefore Parseval gives

~~~math
        2\sum_{j>0}|C_j/n|^2=\int f^2-u^2\le u(1-u)/2,
        \qquad C_0/n=(1-u)/2,
~~~

where the integral takes normalized circle measure. Thus $`E\le u/(1-u)`$, proving (4). On any chosen $`k`$ positive lags, the sum of the normalized absolute correlations is at most $`\sqrt{kE}`$. This makes the cancellation simultaneous in summed absolute value whenever $`k\ln Y=o(n)`$ on a slow sequence. Across all $`n-1`$ lags this last conversion can lose a factor of order $`\sqrt n`$. The earlier angular bound for lifted relations uses the summed absolute correlations. [Angular bound for families of relations](angular-energy-of-the-coefficients-in-a-short-prime-cycle-relation.md#combining-relations-before-taking-absolute-values)

The earlier binary argument prescribes low lag counts of the missing-position mask. Equations (1)–(3) concern the products of the signed integer coefficients of an actual return. They give exponential growth from an obstructed ternary quadratic test and force uniform signed residue patterns under any hypothetical slow growth. A uniform obstruction among linear-rank tests, or an exact cancellation of *integer* autocorrelations across all the unwanted lags, remains open. [Earlier parity prescription](../2026-12-15/prescribing-autocorrelations-of-individual-binary-collisions.md#individual-low-lags-without-a-modulus) · [Exact integer cancellation criterion](when-averaging-the-lag-counts-of-short-collisions-forces-exponential-growth.md)
