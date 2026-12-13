# The Mahler threshold for logarithmic diameter in a prime cycle

Write $`D_n(p,x)`$ for the diameter of the additive Cayley graph of $`\mathbb F_p`$ with generators $`\pm1,\pm x,\ldots,\pm x^{n-1}`$. Repetition is allowed and each signed step costs one. All logarithms without subscripts are natural. Put $`H(Q)=\log M(Q)`$ for the logarithmic Mahler measure of a primitive integer polynomial, and set

```math
 h_{\mathrm M}=\inf\{H(P):P\text{ is the minimal polynomial of a nontorsion algebraic unit}\},
 \qquad A=\frac{2\sqrt e}{\pi}.
```

At width $`n=\lceil C\log p\rceil`$, with $`C>0`$ fixed, call a multiplier eligible if $`\mathop{\mathrm{ord}}_p(x)\ge(\log_2 p)^2`$.

- If $`C h_{\mathrm M}\ge1`$, then at every sufficiently large prime **every eligible multiplier** satisfies $`D_n(p,x)\le A n p^{2/n}`$. This includes equality at the threshold.
- If $`C h_{\mathrm M}<1`$, there is a fixed nontorsion unit and a positive density of primes with an eligible reduction $`x`$ such that, for every fixed $`K>0`$, the ball of radius $`Kn`$ contains $`o(p)`$ residues. The same primes work for all fixed $`K`$.

Consequently the critical coefficient of $`\log p`$ for diameter $`O(n)`$ is exactly $`1/h_{\mathrm M}`$, interpreted as infinity if $`h_{\mathrm M}=0`$. Requiring a fixed positive fraction of the field gives the same coefficient. The argument gives a criterion for the conjectured Mahler gap. The value and positivity of the infimum remain open. Breuillard and Varjú's published criterion concerns positive summands and a polylogarithmic number of steps outside an exceptional set of primes. [Breuillard and Varjú, Theorem 3](https://arxiv.org/pdf/1810.13363#page=2) · [Word balls and binary supports](cayley-balls-and-the-binary-subset-sum-growth-series.md)

## A finite inverse for the diameter

Let $`p`$ be prime, $`x\ne0`$, and $`n\ge2`$. Assume $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n/2`$. If

```math
                         D_n(p,x)>A n p^{2/n},                         \tag{1}
```

there is a primitive, irreducible, noncyclotomic $`Q\in\mathbb Z[T]`$ with $`Q(x)=0\bmod p`$, $`1\le\deg Q<n/2`$, and $`nH(Q)<\log p`$.

For the proof choose $`w>2\log p/n`$ sufficiently close to this value that $`D_n>A e^w n`$. Let $`L_t\subset\mathbb Z^t`$ be the coefficient lattice of polynomials of degree below $`t`$ that vanish at $`x`$ modulo $`p`$. Its determinant is $`p`$. Use the Euclidean stable filtration of $`L_t`$. Its slopes are the successive increments of the lower convex hull of the minimum log covolume at each rank, including the origin. Let $`V_t`$ be the rational subspace through the last slope at most $`w`$ and put $`k_t=t-\dim V_t`$. The sum of slopes is $`\log p`$ and they are nonnegative because nonzero integral exterior vectors have norm at least one. In particular $`k_t\le b=\lfloor(\log p)/w\rfloor<n/2`$. The low lattice $`L_t\cap V_t`$ has maximum slope at most $`w`$. Every positive-rank sublattice in the orthogonal quotient off $`V_t`$ has determinant strictly greater than $`e^{wj}`$ at its rank $`j`$. [Stable filtrations and the padding maps](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

If $`k_t=0`$ then every sublattice of $`e^w L_t^*`$ has determinant at least one, by duality of the filtration. Theorem 1.2 of Letwin, Reis and Rothvoss bounds the covering radius of a lattice with this dual property, in any convex body containing zero in its interior, by $`\sqrt{2e/\pi}`$ times the expected gauge of a standard Gaussian. Apply it to $`e^{-w}L_t`$ with the unit ball of the ordinary coefficient $`\ell^1`$ norm. The expected Gaussian norm is $`t\sqrt{2/\pi}`$. Every vector in $`\mathbb Z^t`$ therefore has a representative modulo $`L_t`$ of cost at most $`A e^w t`$. The representative is integral since the lattice is contained in $`\mathbb Z^t`$. It follows that $`D_n\le D_t\le A e^w t`$ whenever $`t\le n`$ and $`k_t=0`$. Thus all these ranks are positive under (1). The one-dimensional covering bound also follows by rounding to the nearest lattice point. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

The two norm-preserving padding maps are inclusion and multiplication by $`T`$. Both take $`L_t`$ into $`L_{t+1}`$ and $`V_t`$ into $`V_{t+1}`$. Indeed a positive-rank projection from a low lattice into the high quotient would have determinant greater than $`e^{wj}`$, while its source modulo its primitive kernel has determinant at most $`e^{wj}`$ and the map contracts volumes. For $`t>b`$ the low space is nonzero, and $`\dim(V_t+TV_t)\ge\dim V_t+1`$ by the largest degree. Hence $`k_t`$ is nonincreasing from $`t=b+1`$ on. There are $`n-b\ge b+1`$ positive ranks there, each at most $`b`$. If $`b=0`$ positivity is already impossible. Otherwise there is an equal consecutive pair. Take the *last* one at $`t,t+1`$ and denote its common value by $`k`$. There are $`n-t-1`$ later strict drops and $`k_n\ge1`$. Therefore $`n-t\le k`$.

At this equal pair, $`\dim(V_t+TV_t)=\dim V_t+1`$. A space $`V`$ with this property is $`P\mathbb Q[T]_{<\dim V}`$ for a primitive integral polynomial $`P`$. For dimension one this follows by choosing a generator. In higher dimension $`U=\{f\in V:Tf\in V\}`$ has codimension one, and $`U+TU=V`$ by the same dimension bound. Induction gives the claimed form. Here $`\deg P\le k`$. Every integral point of $`V_t`$ vanishes at $`x`$ modulo $`p`$. Otherwise $`L_t\cap V_t`$ has index $`p`$ in the saturated integral lattice there and determinant at least $`p`$. Its complementary high quotient has determinant greater than one, contradicting $`\det L_t=p`$. In particular $`P(x)=0\bmod p`$.

## The determinant at the last equal pair

Write $`l=t-k`$. Gauss's lemma gives $`V_t\cap\mathbb Z^t=P\mathbb Z[T]_{<l}`$, including when $`P`$ is nonmonic. Indeed a rational cofactor of an integral polynomial divisible by primitive $`P`$ is integral. The determinant of this lattice is the Euclidean volume of the $`l`$ shifts of $`P`$. It is at least $`M(P)^l`$. To see this write $`P(T)=a\prod_j(T-\alpha_j)`$. In each factor whose root has modulus below one replace $`T-\alpha_j`$ by $`1-\overline{\alpha_j}T`$. The resulting polynomial $`B`$ has the same modulus as $`P`$ on the unit circle and $`|B(0)|=M(P)`$. Parseval gives identical Gram matrices for the first $`l`$ shifts. The first $`l`$ coefficient rows of the shift matrix of $`B`$ form a triangular minor of determinant $`B(0)^l`$. The Gram determinant is at least the square of its modulus, by Cauchy–Binet. The argument allows repeated roots, zero roots and degrees strictly below $`k`$. [Outer factors and the coefficient norm](an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Factor $`\det L_t`$ over its low and high lattices. The low lattice is the entire saturated lattice just estimated. The high quotient has determinant strictly greater than $`e^{wk}`$. Since $`n-t\le k`$, this gives

```math
 \log p>(t-k)H(P)+wk\ge(n-2k)H(P)+wk.                                \tag{2}
```

If $`H(P)\ge(\log p)/n`$, the last expression is strictly larger than $`\log p`$, since $`w>2(\log p)/n`$ and $`n-2k>0`$. Choose an irreducible factor $`Q`$ of $`P`$ that vanishes at $`x`$. Primitivity makes the reduction of $`P`$ nonzero as a polynomial, and since $`x\ne0`$ the marked factor is not $`T`$. Its degree is at most $`k<n/2`$, and $`0\le H(Q)\le H(P)`$ by multiplicativity. A root of the reduction of $`\Phi_m`$ has order dividing $`m`$, so its order has totient at most $`\varphi(m)=\deg\Phi_m`$. Thus the assumed order rules out cyclotomic factors of this degree, proving the finite inverse.

## The two sides of the threshold

For fixed $`C`$ and eligible $`x`$, the order condition in the finite inverse holds for all large primes, since $`\varphi(j)\gg j^{3/4}`$. If $`C h_{\mathrm M}\ge1`$, then $`(\log p)/n\le h_{\mathrm M}<\log2`$. For instance the golden ratio has Mahler measure strictly below two. An irreducible integer polynomial whose Mahler measure is below two and which has a nonzero root must be a unit polynomial up to sign, since its two nonzero extreme coefficients have modulus at most its measure. Hence the factor in the inverse would contradict the definition of $`h_{\mathrm M}`$. This proves the upper bound, including $`C=1/h_{\mathrm M}`$ whenever $`h_{\mathrm M}>0`$.

If $`C h_{\mathrm M}<1`$, choose a fixed nontorsion unit $`\alpha`$, of degree $`d`$ and minimal polynomial $`P`$, with $`C H(P)<1`$. At every prime where $`P`$ has a residue root, the size of a radius-$`R`$ ball is at most the number of native word values at $`\alpha`$ of cost at most $`R`$. To count them, divide embedding coordinate $`\sigma`$ by $`\max(1,|\sigma(\alpha)|^{n-1})`$. Every scaled word lies in the product of intervals and complex disks of radius $`R`$. The absolute norm of a nonzero integral difference is at least one. Therefore distinct words *with distinct native values* are separated in the scaled maximum norm by at least $`M(P)^{-(n-1)/d}`$. Comparing disjoint balls of half this radius to the enlarged containing ball gives

```math
             |B_R(p,x)|\le\big(1+2R M(P)^{(n-1)/d}\big)^d.             \tag{3}
```

For $`R=Kn`$ this is at most $`p^{C H(P)+o(1)}`$ at all such reductions. The primes splitting completely in the fixed splitting field have positive density by Chebotarev. On a dyadic interval $`[X,2X]`$ remove primes dividing the absolute norms of $`\alpha^j-1`$ through $`j\le(\log_2(2X))^2`$. Their log product is $`O_P((\log X)^4)`$ by the embedding bound, so this deletion preserves the positive density. All remaining roots meet the order cutoff. Equation (3) applies even when $`R`$ varies with the prime. For example, reaching a fixed positive fraction costs $`\gg_{\alpha,\theta}p^{(1-C H(P))/d}`$ steps. [Reduction at primes with an eligible root](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

Unconditionally there is an absolute constant $`D`$ such that the generators through width

```math
 n=\left\lceil D\log p
        \left(\frac{\log\log p}{\log\log\log p}\right)^3\right\rceil
```

give full coverage in at most $`A n p^{2/n}`$ signed steps for every eligible multiplier at every sufficiently large prime. Indeed Dobrowolski bounds $`H(Q)`$ from below by an absolute constant times $`(\log\log(3d)/\log(3d))^3`$ for every nontorsion unit of degree $`d`$, with bounded degrees included by adjusting the constant. For $`d<n/2`$ this exceeds $`(\log p)/n`$ if $`D`$ is large. The totient cutoff still holds at this width. [Dobrowolski's bound and its finite-prime normalization](testing-lehmer-on-the-nonsplit-norm-one-tori.md)

The same threshold argument also gives a positive-step bound. At $`C h_{\mathrm M}\ge1`$, for every $`w>2(\log p)/n`$ there must be a width $`t\le n`$ with $`k_t=0`$, since otherwise (2) supplies the forbidden factor. Apply the covering theorem there with the maximum norm, using $`\mathbb E\max_{i\le t}|G_i|\le\sqrt{2\log(2t)}`$ for independent standard Gaussians. All cosets have signed representatives in the same coefficient cube of radius $`O(e^w\sqrt{\log(2n)})`$. Translating this cube by an integral constant vector makes every digit nonnegative and translates all field values by the same element. Taking $`w=1+2(\log p)/n`$ gives full coverage in $`O_C(n\sqrt{\log(2n)})`$ positive steps. The linear bound above uses the undirected generators.

## Mixing with one use of each consecutive position

Let $`\mu`$ be any probability law on $`\mathbb F_p`$ supported on at least two residues. Put $`\kappa=1-\sum_a\mu(a)^2`$ and let $`\mu_u`$ be the law of $`\sum_{i=0}^{u-1}Z_i x^i`$ for independent digits of law $`\mu`$. Suppose $`k_t=0`$ at a width $`t`$ and level $`w`$. For every positive integer $`j`$,

```math
 p\max_{a\in\mathbb F_p}\left|\mu_{jt}(a)-\frac1p\right|
 \le\left(1-\exp\left(-\frac{2j\kappa}{\pi e^{1+2w}}\right)\right)^{-t}-1.       \tag{4}
```

In particular $`j=O(e^{2w}\kappa^{-1}\log(2t/\epsilon))`$ blocks suffice for relative pointwise error at most $`0<\epsilon<1`$. Fair binary digits then give **all residues as subset sums of distinct positions** through width $`jt`$. Appending independent digits preserves the pointwise error bound.

Let $`D`$ have the law of the difference of two independent $`\mu`$-digits conditional on being nonzero. Write $`\|v\|_{\mathbb R/\mathbb Z}`$ for distance to the nearest integer. From the squared Fourier modulus and $`1-\cos(2\pi v)\ge8\|v\|_{\mathbb R/\mathbb Z}^2`$ we get

```math
 |\widehat\mu(a)|
 \le\exp\left(-4\kappa\,\mathbb E
              \|Da/p\|_{\mathbb R/\mathbb Z}^2\right).
```

The dual lattice is $`L_t^*=\mathbb Z^t+\frac1p(1,x,\ldots,x^{t-1})\mathbb Z`$, using integral lifts. Let $`v_\xi`$ be the centered coordinate representative of its coset modulo $`\mathbb Z^t`$ indexed by $`\xi\in\mathbb F_p`$. Thus $`\|v_\xi\|_2^2=\sum_{i=0}^{t-1}\|\xi x^i/p\|_{\mathbb R/\mathbb Z}^2`$. Apply the Fourier inequality at all $`t`$ positions, using the same auxiliary difference in the expectation of their sum. By convexity of the exponential,

```math
 |\widehat\mu_t(\xi)|^j
 \le\mathbb E\exp\big(-4j\kappa\|v_{D\xi}\|_2^2\big).
```

Multiplication by $`x^{bt}`$ permutes the nonzero frequencies. Hölder over these permutations, followed by the last inequality and the same property for nonzero $`D`$, gives

```math
 \begin{aligned}
 \sum_{\xi\ne0}|\widehat\mu_{jt}(\xi)|
 &=\sum_{\xi\ne0}\prod_{b=0}^{j-1}|\widehat\mu_t(x^{bt}\xi)|
 \\&\le\sum_{\xi\ne0}|\widehat\mu_t(\xi)|^j
 \le\sum_{\xi\ne0}\exp(-4j\kappa\|v_\xi\|_2^2).
 \end{aligned}
```

The centered vectors for $`\xi\ne0`$ are distinct nonzero lattice points. For the weakly stable lattice $`\Lambda=e^w L_t^*`$, the final sum is at most $`\rho_s(\Lambda)-1`$ with $`s^2=\pi e^{2w}/(4j\kappa)`$, using $`\rho_s(\Lambda)=\sum_{v\in\Lambda}\exp(-\pi\|v\|_2^2/s^2)`$. The Gaussian mass bound $`\rho_s(\Lambda)\le(1-\exp(-1/(2e s^2)))^{-t}`$ and Fourier inversion prove (4). For the stated error it suffices to take the exponential inside the parentheses at most $`\epsilon/(4t)`$. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

At $`C h_{\mathrm M}\ge1`$ the preceding proof supplies $`k_t=0`$ at some $`t\le n`$ with $`w=1+2(\log p)/n`$. Thus for each eligible multiplier the binary mixing and full-coverage width is $`O_C(n\log(2n))`$ at fixed accuracy. At the original width $`n`$, the maximum-norm argument gives full coverage with nonnegative digits at most $`2\lceil e^w\sqrt{(4e/\pi)\log(2n)}\rceil`$. Equation (4) obtains its binary conclusion by using disjoint blocks of actual positions.

For the unconditional Dobrowolski width take $`w=1`$, which exceeds $`2(\log p)/n`$ for all sufficiently large $`p`$. The proof of (2) then tests only marked polynomials of degree at most $`\lfloor\log p\rfloor`$. Hence $`\varphi(\mathop{\mathrm{ord}}_p x)>\log p`$ suffices for this mixing bound. This holds whenever $`\mathop{\mathrm{ord}}_p x\ge C_0\log p\,\log\log\log p`$ for a sufficiently large absolute $`C_0`$, by the classical lower bound $`\varphi(m)\gg m/\log\log(3m)`$ and eventual monotonicity of its right side. At fixed relative accuracy every such multiplier at every sufficiently large prime has mixing width

```math
 O_\epsilon\left(
  \frac{\log p}{\kappa}
  \frac{(\log\log p)^4}{(\log\log\log p)^3}
 \right).                                                             \tag{5}
```

For comparison, the Konyagin bound as stated by Breuillard and Varjú gives a mixing-time estimate of order $`\kappa^{-1}(\log p)^2(\log\log p)^5`$ at fixed accuracy and the same order cutoff up to an absolute constant. Their estimates for most multipliers have different quantifiers. [Breuillard and Varjú, Theorems 1 and 5](https://arxiv.org/pdf/1909.09053#page=7)

The near-linear exponent in (5) also follows from the published reverse Minkowski theorem of Regev and Stephens-Davidowitz. They give $`\rho_s(\Lambda)\le3/2`$ at $`s=1/(10(\log t+2))`$. Existence of the width with $`k_t=0`$ followed solely from the filtration, (2), and Dobrowolski. Using their theorem in the Fourier argument gives relative error at most one half after $`O(e^{2w}\kappa^{-1}(\log(2t))^2)`$ blocks. Repeating a fixed number of such blocks gives any fixed smaller error by Hölder and the bound on the sum of Fourier moduli. This version of (5) costs one additional factor of $`\log\log p`$ and uses only published lattice estimates. [Regev and Stephens-Davidowitz, A reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01)
