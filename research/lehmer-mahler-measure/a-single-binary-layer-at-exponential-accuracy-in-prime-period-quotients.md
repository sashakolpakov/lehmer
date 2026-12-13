# A single binary layer at exponential accuracy in prime-period quotients

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit, $`d`$ its degree and $`H=\log M(P)`$. Let $`s`$ count its conjugates of modulus strictly less than one, counting both members of each nonreal pair. For a prime $`p`$ put $`G=\mathbb Z[\zeta_p]/(P(\zeta_p))`$, $`R_p=|G|`$. Take two independent uniform subsets of the $`p`$ powers of $`\zeta_p`$. Let $`C_p`$ be the probability that their sums in $`G`$ agree.

For fixed $`s`$ and sufficiently small positive $`H`$, set $`T=d^2 e^{4/H}`$. All but at most $`d/2`$ primes in $`[T,2T]`$ satisfy

```math
 0\le \frac{\log(R_p C_p)}{p}\ll_s H e^{-c_s/H},
 \qquad
 -\frac{\log C_p}{p}=H+O_s(H e^{-c_s/H}).                         \tag{1}
```

Here $`c_s>0`$. For $`s=1`$, including every Salem input, one can take $`c_1=\pi^2/8`$. For each fixed integer $`r\ge2`$, the smaller window $`[dL^{3r+1},2dL^{3r+1}]`$, $`L=\log(3d)`$, gives error $`O_{r,s}(H^r)`$ at a proportion tending to one as $`d\to\infty`$. The original pair of binary words has one bit per site in each word. These estimates determine its rate even along a hypothetical sequence of Salem numbers tending to one. The absolute lower bound on that rate required for Lehmer remains open. [Earlier comparisons with several bits per site](counting-integer-cube-pairs-in-a-prime-period-ideal.md). [The single-site moment obstruction](biased-binary-differences-and-the-largest-polynomial-residue-class.md).

## Fourier comparison on a block

For a positive definite matrix $`K`$ of size $`s`$, let $`U_K`$ take $`x\in\mathbb Z^s`$ with probability proportional to $`\exp(-x^{\mathsf T}K^{-1}x/2)`$. Poisson summation gives the following estimates for its characteristic function and real moment generating function.

```math
 \psi_K(t)\ge e^{-t^{\mathsf T}Kt/2},
 \qquad \mathbb E e^{u^{\mathsf T} U_K}\le e^{u^{\mathsf T}Ku/2}.       \tag{2}
```

For the first estimate, write the characteristic function as a sum of translates of the Gaussian in frequency space, divided by the same sum at zero. Pair the translates indexed by $`h`$ and $`-h`$. After extracting $`e^{-t^{\mathsf T}Kt/2}`$, their additional factor is a hyperbolic cosine, at least one. For the second estimate complete the square in physical space. A Gaussian theta sum translated by any real vector is at most its value at zero, since its Poisson coefficients are positive. The matrix $`K`$ denotes the covariance of the corresponding continuous Gaussian.

Take a real invertible matrix $`A`$ with the strictly contracting conjugates of $`P`$ as eigenvalues and a cyclic vector $`v`$. One can take the companion of their real product polynomial. Then $`P(A)=0`$ and $`|\det A|=e^{-H}`$ by the unit norm. For $`m\ge s`$ set $`W_j=A^jv`$ for $`0\le j<m`$. Take a random basis of these columns, with matrix $`B`$ in the chosen order. Write $`w_j=\Pr(j\in B)`$. Suppose there are positive definite $`K_B`$ and a common positive definite $`Q_0`$ with

```math
 BK_B B^{\mathsf T}=Q_0,\qquad
 K_B\preceq \mathop{\mathrm{diag}}_{j\in B}(1/(2w_j)).                    \tag{3}
```

For character angles $`t_j\in[-\pi,\pi]`$, the square of the one-bit Fourier modulus is $`f(t_j)=\cos^2(t_j/2)`$. Sites of zero inclusion probability can be discarded because $`f\le1`$. Weighted arithmetic-geometric mean and $`\cos^2(t/2)\le e^{-t^2/4}`$ on this interval give

```math
 \prod_{j\lt m}f(t_j)
 \le \mathbb E_B\prod_{j\in B} f(t_j)^{1/w_j}
 \le \mathbb E_B\,\psi_{K_B}(t_B).                                  \tag{4}
```

Thus one block is bounded by the characteristic function of an actual integer word. Choose $`B`$, put $`U_{K_B}`$ on its sites, and put zeros elsewhere. Choices in successive blocks are independent. This comparison precedes the projection to the contracting real space and holds on every character of the native group.

## Density and atom bounds

Write $`D=A^m`$ and $`\Sigma=\sum_{i\ge0}D^i Q_0(D^i)^{\mathsf T}`$. Replacing the block digit by its continuous Gaussian makes $`Y\mapsto DY+BU`$ preserve the density $`N(0,\Sigma)`$. Given an output $`y`$ in the continuous transition from this density, the conditional law of $`U`$ is Gaussian with some mean and covariance $`J_B`$. It satisfies

```math
 J_B\succeq e^{-2mH}K_B.                                              \tag{5}
```

Indeed $`E=\Sigma^{-1/2}D\Sigma^{1/2}`$ has singular values at most one and singular-value product $`e^{-mH}`$. For $`F=\Sigma^{-1/2}BK_B^{1/2}`$ one has $`I-FF^{\mathsf T}=EE^{\mathsf T}`$, while $`K_B^{-1/2}J_B K_B^{-1/2}=I-F^{\mathsf T}F`$. The two matrices $`I-FF^{\mathsf T}`$ and $`I-F^{\mathsf T}F`$ have the same eigenvalues.

The ratio between the discrete transition density starting at $`N(0,\Sigma)`$ and its continuous counterpart at $`y`$ is the sum of the normalized conditional Gaussian density over $`\mathbb Z^s`$ divided by the sum of the normalized prior Gaussian density over $`\mathbb Z^s`$. The denominator is at least one, and Poisson summation bounds the numerator by its centered value. Thus every one-block density ratio, including their mixture, is at most

```math
 K_* = \sum_{h\in\mathbb Z^s}\exp(-2\pi^2 \gamma |h|^2),
 \qquad \gamma=e^{-2mH}\min_B\lambda_{\min}(K_B).                    \tag{6}
```

Positivity of the transition bounds the density after $`l`$ blocks by $`K_*^l`$ times the stationary continuous density. An atom of mass $`w`$ in the discrete block sum contributes at its own center a density $`w|\det D|^{-l}`$ times the initial maximum. Consequently every atom has mass at most $`\exp(-lm(H-\log K_*/m))`$. Reversing the order of the independent, identically distributed blocks gives the same distribution, so the bound applies to the polynomial with the physical exponents in increasing order.

## Selecting bases without a separation assumption on the roots

Take $`m=\lfloor1/H\rfloor`$ and $`Q=\sum_{j\lt m}W_jW_j^{\mathsf T}`$. It is positive definite by cyclicity. For $`m\ge 8s`$, the normalized column lengths satisfy, with $`J_s=8 e^2s^2 4^s`$,

```math
 W_j^{\mathsf T}Q^{-1}W_j\le J_s/m.                                  \tag{7}
```

For any real linear observable $`g(j)=u^{\mathsf T}A^jv`$, at least one direction from $`j`$ in the interval has length at least $`(m-1)/2`$. For each $`1\le h\le\lfloor m/(4s)\rfloor`$ use Cayley–Hamilton for $`A^h`$ or $`A^{-h}`$ in that direction. Solving for $`g(j)`$ expresses it through $`g(j\pm i h)`$, $`1\le i\le s`$, with absolute coefficient sum at most $`2^s e^{mH}`$. Indeed the normalized coefficients are elementary symmetric functions of the eigenvalues of $`A^{\mp h}`$, and every product of inverse contracting eigenvalues has modulus at most $`e^{hH}`$. On summing the squared bounds over $`h`$ each other index appears at most $`s`$ times. This gives $`|g(j)|^2\le (J_s/m)\sum_{0\le t<m}|g(t)|^2`$, which implies (7).

In the coordinates $`Q^{-1/2}W_j`$, the sum of column outer products is $`I`$. Take $`k=\lfloor m/(2sJ_s)\rfloor`$ disjoint bases in succession, each maximizing absolute determinant among remaining columns. Assume $`m\ge4sJ_s`$. At every stage the remaining covariance is at least $`I/2`$ by (7). In each chosen normalized basis $`B'`$ the coordinates of every then-available column have magnitude at most one by determinant replacement. Summing their outer products gives $`B'^{-1}B'^{-\mathsf T}\preceq 2ms I`$. Also $`B'B'^{\mathsf T}\preceq (sJ_s/m)I`$. Select each detached basis with probability $`1/k`$, set $`Q_0=(k/(4ms))Q`$, and take $`K_B=B^{-1}Q_0B^{-\mathsf T}`$. Then (3) holds and

```math
 \frac{m}{16s^3 J_s^2}I\preceq K_B\preceq \frac{k}{2}I.              \tag{8}
```

The Gaussian sum (6) now has $`\log K_*/m\ll_s H e^{-c_s/H}`$ for an effective $`c_s>0`$. If $`s=o(\log(1/H))`$ as $`H\to0`$, (8) gives $`\gamma\ge H^{-1+o(1)}`$ in (6), and the block loss is bounded by $`H\exp(-H^{-1+o(1)})`$.

## A scalar choice with an explicit exponent

For $`s=1`$ let $`a=e^{-H}`$ and take $`m`$ to be the nearest integer to $`\log(2)/(2H)`$. In scalar coordinates the powers have absolute values $`a^j`$. Set $`S=\sum_{j\lt m}a^{2j}`$ and select a single site $`j`$ with probability $`a^{2j}/S`$. Give its digit continuous variance $`S/(2a^{2j})`$, so (3) holds with $`Q_0=S/2`$ when $`v=1`$. If $`b=a^m`$, the exponent on the first nonzero lattice frequency in (6) is

```math
 2\pi^2\gamma=\frac{\pi^2 b^2(1-b^2)}{1-a^2}
              =\frac{\pi^2}{8H}+\frac{\pi^2}{8}+O(H).               \tag{9}
```

Here $`b^2=1/2+O(H)`$, and the first-order perturbation of $`b^2(1-b^2)`$ vanishes. This proves the scalar block loss $`O(H\exp(-\pi^2/(8H)))`$.

## Native periods

For any prime take $`n`$ to be the largest nonnegative multiple of $`m`$ at most both $`p`$ and $`(\log R_p-d\log(2p^2))/H`$, using $`n=0`$ if the second bound is negative. Drop the remaining binary Fourier factors, use (4) on the prefix, and average over characters. This bounds $`C_p`$ by the zero-atom probability of the comparison word in $`G`$. By (2), (3) and the constructions, each digit has a Gaussian tail at most $`2e^{-x^2/m}`$ in (8), or $`2e^{-c x^2/m}`$ in (9) with an absolute $`c>0`$. Outside a set of probability at most $`2p e^{-c p^2/m}`$ all digit magnitudes are at most $`p`$. If the resulting polynomial $`F`$ vanishes in $`G`$, then $`\Phi_p(\alpha)`$ divides $`F(\alpha)`$ in $`\mathbb Z[\alpha]`$ for a root $`\alpha`$ of $`P`$. Its nonzero norm would have magnitude at least $`R_p`$. The degree and coefficient sum instead bound that norm by $`p^{2d}e^{(n-1)H}<R_p`$ when $`n>0`$. Thus $`P`$ divides $`F`$, which forces its contracting-space word sum to vanish. We have proved

```math
 C_p\le \exp[-n(H-\log K_*/m)]+2p\exp(-c p^2/m).                    \tag{10}
```

The opposite bound $`C_p\ge1/R_p`$ follows by Cauchy–Schwarz. On the large window in (1) discard the at most $`d/2`$ marked orders at cutoff $`2T`$. Applying the subset estimate to each remaining prime separately gives error $`O(\log(3dT)\sqrt{d/T}+d\log(3d)/T)`$ in $`\log R_p/p-H`$ for $`H\le1`$. This and $`d\log p/p`$ are $`o(H e^{-\pi^2/(8H)})`$ in the near-one limit. Rounding costs at most $`mH/p`$. On the smaller polynomial-logarithmic windows, the previous prime-period estimate gives error $`o(H^r)`$ at almost all primes, including the prefix cost. Together with (6)–(10) these estimates prove (1) and its smaller-window counterpart. [Subset estimate (3)](only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md#counting-the-low-norms). [Polynomial-logarithmic windows](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient).

## Every prescribed ordered sign sequence

The comparison (4) applies to any even nonnegative periodic factor $`f(t)\le e^{-\rho t^2/4}`$ on $`[-\pi,\pi]`$ with $`0<\rho\le1`$. Multiply every $`K_B`$ and $`Q_0`$ by $`\rho`$ in (3). The exponent $`2\pi^2\gamma`$ in (6) is multiplied by $`\rho`$.

For a prime $`p`$ fix any ordered sign word of length $`u=2\lfloor p/4\rfloor`$. Place it in order on a uniform $`u`$-subset of the $`p`$ sites. Let $`M_p`$ be its largest atom in $`G`$. Suppose first that the squares of the contracting conjugates are distinct. This holds for a power-reduced input and for every Salem input. On the window in (1), for every prescribed word,

```math
 \frac1{R_p}\le M_p\le \exp\big(-p[H-O_s(H e^{-c'_s/H})]\big),
 \qquad c'_1=\pi^2/64.                                                \tag{11}
```

Take independent fair occupancies conditioned to have total $`u`$, an event with probability $`\gg p^{-1/2}`$. Partition an even prefix into adjacent pairs; expose the counts in each pair and all other occupancies. On the conditioning event, each singleton pair has a determined sign rank and its location is an independent fair flip. Thus the modulus of the character expectation for a target is bounded by the expectation of the product of $`|\cos(t_i/2)|`$ on singleton pairs, with $`t_i`$ the angle on $`(1-\zeta_p)\zeta_p^{2i}`$. To upper-bound this nonnegative quantity, drop the total-size indicator in its numerator. Before conditioning, adjacent pairs are independent and each is a singleton with probability $`1/2`$. This incurs a factor $`O(\sqrt p)`$ and leaves the multiplier $`(1+|\cos(t_i/2)|)/2=\cos^2(t_i/4)\le e^{-t_i^2/16}`$ on the principal interval.

Apply (4) to these pair sites with $`\rho=1/4`$, $`A`$ replaced by $`A^2`$, and initial vector $`(I-A)v`$. This vector is cyclic for $`A^2`$ by the distinct squares assumption and diagonalizability. The contraction parameter per pair is $`2H`$. A comparison word now represents the actual polynomial $`(1-X)F(X^2)`$. Its degree fits in the physical prefix; its coefficient sum is at most $`2p^2`$ off the same negligible tail. Use the largest multiple of $`2m`$ in the native prefix, with the same coefficient budget as in (10). Applying the previous norm and atom bounds gives (11) after division by two to return to physical sites. A stride chosen from finitely many primes removes the distinct-squares hypothesis. [Stride selection for every prescribed sign word](fixing-the-support-or-the-ordered-signs-of-a-prime-period-word.md). In the scalar case (9) receives the factor $`1/4`$ and uses $`2H`$ as input. The size-conditioning cost $`O(\log p/p)`$ is absorbed on the indicated window.

For any signature one can also select a conjugation-stable subcollection of its contracting roots. Write $`h`$ for the sum of their negative logarithmic radii and $`s_0`$ for their number. Using only these roots replaces $`H`$ by $`h`$ in (5)–(9), while the native prefix test continues to use the full $`H`$. In particular, at the good primes of (1) one obtains a rate at least $`h-O_{s_0}(h e^{-c_{s_0}/h})-O(d\log(p)/p+|\log R_p/p-H|+1/p)`$. This applies when a bounded number of conjugates carries almost all of the radial mass.

The [finite replay](verify_single_layer_gaussian_blocks.py) compares native cube counts and prescribed-word target counts to the block comparisons, tests the translated density identity, checks the matrix inequalities of a rank-two block with rational arithmetic, and finds the exact native one-layer collision probability $`1/1024`$ for Lehmer’s polynomial at $`p=31`$.
