# Which prime-field Cayley graphs have polynomially small gaps?

Let $`C>1`$, $`e>0`$ be fixed, $`n=\lfloor C\log_2 p\rfloor`$, and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`(\log_2 p)^2`$. On the additive group $`\mathbb F_p`$ give equal weight to the $`2n`$ steps $`\pm x^j`$, $`0\le j<n`$. Write $`\lambda(p,x,n)`$ for the smallest nonzero eigenvalue of its normalized Laplacian. There is an explicit finite list

```math
 \mathcal P(C,e)=\left\{P:\ P\text{ is a monic noncyclotomic irreducible unit polynomial},
 \qquad C\log_2 M(P)+\tfrac e2\deg P\le 1\right\}.
```

Here a unit polynomial has constant coefficient $`\pm1`$. For **every sufficiently large prime**, uniformly in the indicated multipliers,

```math
       \lambda(p,x,n)\le p^{-e}
       \quad\Longleftrightarrow\quad
       P(x)=0\text{ in }\mathbb F_p\ \text{for some }P\in\mathcal P(C,e).
       \tag{1}
```

The list includes equality at the boundary. Its degrees are at most $`2/e`$ and its coefficients are bounded by $`2^{\deg P} M(P)`$. The threshold for all the lists at a fixed $`C`$ to be empty is exactly the assertion that every such polynomial satisfies $`\log_2 M(P)\ge 1/C`$.

## From a low eigenvalue to a bounded recurrence

The characters have eigenvalues

```math
     \lambda_\xi=\frac1n\sum_{j=0}^{n-1}
             (1-\cos(2\pi \xi x^j/p)),\qquad \xi\in\mathbb F_p .
```

Suppose $`\xi\ne0`$ attains a value $`\lambda\le p^{-e}`$. For the centered integer lifts $`z_j=[\xi x^j]_p`$ one has $`|z_j|\le p\sqrt{n\lambda/8}`$, since $`1-\cos(2\pi t)\ge8\,{\rm dist}(t,\mathbb Z)^2`$.

Choose a fixed integer $`s>3/e`$ and put $`b=\lceil p^{1/(s+1)}\rceil`$. Pigeonhole on coefficient strings in $`[0,b]^{s+1}`$ gives a nonzero integer polynomial $`Q`$ with $`Q(x)=0`$, degree at most $`s`$, and coefficients of magnitude at most $`b`$. Divide out the largest power of $`X`$ first. For every window that fits inside the $`n`$ positions the integer $`\sum_i Q_i z_{j+i}`$ is divisible by $`p`$ and has magnitude at most $`(s+1)b p\sqrt{n\lambda/8}<p`$ for all large $`p`$. It vanishes. As both endpoint coefficients of $`Q`$ are nonzero, these $`n`$ terms extend to a bilateral rational recurrence sequence.

Let $`D`$ be its primitive minimal recurrence polynomial in $`\mathbb Z[X]`$, with positive leading coefficient, and write $`r=\deg D`$. Then $`1\le r\le s`$ and $`D(0)\ne0`$. Reducing the recurrence on the initial terms gives $`D(x)=0`$ in $`\mathbb F_p`$. Put $`v_j=(z_j,\ldots,z_{j+r-1})^{\mathsf T}`$. The rational companion matrix $`T`$ sends $`v_j`$ to $`v_{j+1}`$. The matrix $`B=[v_0,\ldots,v_{r-1}]`$ is invertible. A linear dependence would produce a combination of shifts of order less than $`r`$ vanishing for $`r`$ consecutive outputs. That combination obeys the same reversible recurrence and would vanish everywhere, contradicting minimality.

Take $`h=n-2r+1`$. All entries of both $`B`$ and $`B_h=T^hB`$ are among the original $`n`$ centered integers. Modulo $`p`$, all their columns are multiples of $`(1,x,\ldots,x^{r-1})^{\mathsf T}`$. Therefore every determinant of $`r`$ mixed columns is divisible by $`p^{r-1}`$, by subtracting multiples of one column from the others. Expanding by columns shows that

```math
       F_h(Y)=p^{1-r}\det(YB-B_h)\in\mathbb Z[Y],
       \qquad \max_i |[Y^i]F_h|\le c_r p(n\lambda)^{r/2}.
```

Its primitive part, up to sign, is $`D_h(Y)={\rm Res}_X(X^h-Y,D(X))`$. The companion characteristic polynomial is $`D`$ divided by its leading coefficient, so the roots of both sides agree with multiplicities. The power resultant is primitive: modulo each prime the polynomial $`D`$ remains nonzero and has no common root with $`X^h-Y`$ over the rational function field in $`Y`$. The latter polynomial is monic in $`X`$, so specialization works even when the degree of $`D`$ drops. Its leading coefficient in $`Y`$ has absolute value $`|\mathop{\mathrm{lc}}(D)|^h`$, and its roots are the $`h`$th powers of the roots of $`D`$. Consequently $`M(D_h)=M(D)^h`$. Jensen's inequality, followed by the coefficient bound for $`F_h`$, gives

```math
                 M(D)^h\le M(F_h)\le c'_r p(n\lambda)^{r/2}. \tag{2}
```

In particular the degrees and Mahler measures of all possible $`D`$ are bounded independently of $`p,x`$, hence these polynomials belong to a finite set. On any infinite subsequence with the same $`D`$, (2) implies $`C\log_2 M(D)+er/2\le1`$. The same therefore holds for all sufficiently large $`p`$. At least one irreducible factor $`P`$ of $`D`$ vanishes at $`x`$ modulo $`p`$. Its Mahler measure is at most $`M(D)<2`$, and it has nonzero constant coefficient. After fixing its sign its leading and constant coefficients thus make it a unit polynomial. A cyclotomic factor from this fixed finite set could only give roots of bounded order. The chosen $`P`$ satisfies the inequality for the list in (1).

## Constructing the low character at every reduction of a listed polynomial

Fix $`P`$ with degree $`d`$, root $`\alpha`$, and $`H=\ln M(P)>0`$. Write $`u`$ for its number of roots on the unit circle, counting both members of each complex pair. For a root $`x`$ modulo $`p`$, evaluation gives an index-$`p`$ ideal $`I`$ in the order $`O=\mathbb Z[\alpha]`$. Put $`I^\vee=\{\gamma\in\mathbb Q(\alpha):{\rm Tr}(\gamma I)\subseteq\mathbb Z\}`$. This contains $`O^\vee`$ with index $`p`$ and has covolume $`c_P/p`$ in real Minkowski coordinates. Its elements give characters of $`O/I`$ by $`z\mapsto e^{2\pi i{\rm Tr}(\gamma z)}`$, with kernel $`O^\vee`$ in the parameter $`\gamma`$.

For each embedding $`\sigma`$, put

```math
     w_\sigma=\Big(\sum_{j\lt n}|\sigma(\alpha)|^{2j}\Big)^{1/2},
     \qquad V_n=\prod_\sigma w_\sigma\asymp_P e^{nH}n^{u/2}.
```

Take the symmetric box whose real coordinate radii and complex disk radii are $`R/w_\sigma`$, with $`R=c_P'(V_n/p)^{1/d}`$. Its volume is a fixed dimensional constant times $`R^d/V_n`$. For sufficiently large $`c_P'`$, Minkowski's convex body theorem supplies a nonzero $`\gamma\in I^\vee`$ in this box. The trace formula and Cauchy–Schwarz give

```math
       \sum_{j\lt n}|{\rm Tr}(\gamma\alpha^j)|^2
       \le d\sum_\sigma |\sigma(\gamma)|^2 w_\sigma^2
       \le d^2R^2.
```

If $`P`$ is listed then $`C\log_2 M(P)<1`$, so $`R\to0`$. The character of $`\gamma`$ is nontrivial: otherwise its first $`d`$ traces would be integers of magnitude less than one, and nondegeneracy of the trace pairing on the power basis would force $`\gamma=0`$. Using $`1-\cos(2\pi t)\le 2\pi^2 t^2`$ proves

```math
   \lambda(p,x,n)\ll_P n^{u/d-1}
                    \big(e^{nH}/p\big)^{2/d}.                         \tag{3}
```

At equality in the defining list this is $`O_P(n^{u/d-1}p^{-e})`$. A nontorsion unit satisfies $`u<d`$ by Kronecker's theorem. The factor tending to zero establishes the claimed inequality even at this endpoint.

## What uniform spectral estimate would settle Lehmer?

Lehmer's conjecture is equivalent to the existence of some $`C>1`$ such that for **every** $`e>0`$, all sufficiently large primes and all the indicated multipliers have $`\lambda(p,x,n)>p^{-e}`$. The equivalence remains true if a set of primes of density zero may be discarded separately for each $`e`$. Indeed, if a list is nonempty, completely splitting primes of a listed $`P`$ have positive density by Chebotarev. Except on a density-zero set the reductions there have order at least $`(\log_2 p)^2`$. For $`p\in[X,2X]`$ an exception divides one of $`|N(\alpha^j-1)|`$ with $`j\le(\log_2(2X))^2`$. Their total logarithm is $`O_P((\log X)^4)`$. Conversely, a uniform Mahler gap makes every list empty when $`C`$ is sufficiently large.

For fixed $`C,e`$ the natural density of primes admitting a high-order multiplier with gap at most $`p^{-e}`$ is the fraction of elements in the Galois group of the splitting field of the listed polynomials that fix at least one of their roots. This follows from (1), the preceding order estimate applied to the finite list, and Frobenius acting on the roots at unramified primes. For an empty list the density is zero.

The published finite-field criterion uses the positive-step diameter. Theorem 3 asks whether, for some fixed $`C>1`$, at a density-one set of primes, **every** multiplier of order at least $`(\log_2 p)^2`$ reaches every residue in at most $`(\log_2 p)^C`$ positive steps from the first $`\lfloor C\log_2 p\rfloor`$ powers, allowing repetition. Their powers start at $`x`$. Multiplication by $`x`$ identifies this graph with ours. A diameter bound $`D`$ implies $`\lambda\gg1/(nD^2)`$: choose for each nonzero character a target with phase close to $`-1`$, follow its path, and apply the triangle inequality to the step phases. In the opposite direction the lazy directed averaging operator has eigenvalues $`(1+z_\xi)/2`$, where $`{\rm Re}\,z_\xi=1-\lambda_\xi`$ and $`|z_\xi|\le1`$. Each nontrivial modulus is at most $`e^{-\lambda/4}`$. Fourier inversion then gives positive probability to every target in $`O(\log p/\lambda)`$ steps. Thus a polylogarithmic inverse gap implies their diameter bound after enlarging the fixed constant. The classification (1) also gives the weaker sufficient subpower inverse-gap condition at the same logarithmic length. [Breuillard and Varjú, Theorem 3](https://doi.org/10.19086/da.8306). [Their related recurrence analysis, Proposition 24](https://arxiv.org/abs/1810.13360).

The binary cube uses each generator at most once. Its collision probability in $`\mathbb F_p`$ is

```math
   \frac1p\sum_{\xi=0}^{p-1}
        \prod_{j\lt n}\cos^2(\pi\xi x^j/p)
   \le \frac1p\sum_{\xi=0}^{p-1}\exp(-n\lambda_\xi/2).
```

In particular the distribution of eigenvalues controls this collision even when a few characters have small eigenvalues. The same formula holds in the cyclotomic quotient defining the native cube, with its own characters and group order. These are different finite groups. Formula (1) identifies the multipliers giving a polynomially small gap in the prime field and leaves open whether a single $`C`$ works for every $`e`$.

## The largest possible diameter exponent

Let $`D_+(p,x,n)`$ be the maximum over targets of the shortest path length using only positive steps, with repetitions allowed. At these lengths the diameter exponent is half the inverse-gap exponent. More precisely,

```math
     \frac{c}{\sqrt{n\lambda}}\le D_+(p,x,n)
       \le \frac{c' n\log(2p)}{\sqrt\lambda}.
```

For the upper bound put $`K=\lceil2\sqrt{2/\lambda}\rceil`$. For each nontrivial character some generator has angle $`\theta`$ with $`1-\cos\theta\ge\lambda`$. A uniform digit in $`\{0,\ldots,K-1\}`$ on this generator has Fourier modulus at most $`1/(K|\sin(\theta/2)|)\le1/2`$ by the finite geometric sum. Use such independent uniform digits on *all* generators and repeat independently $`\lceil\log_2(2p)\rceil`$ times. The nontrivial Fourier moduli sum to less than one, so every residue is reached within the asserted diameter. The lower bound is the path inequality above.

Let $`E(C)`$ be the upper limit over primes of the maximum of $`-\ln\lambda(p,x,n)/\ln p`$ over the stated high-order multipliers. Then

```math
        E(C)=\sup_P\frac{2}{\deg P}\big(1-C\log_2 M(P)\big)_+ .
```

Here $`P`$ runs over monic noncyclotomic irreducible unit polynomials. This follows from (1) and positive density of splitting primes for any single candidate. The upper limit is at least zero because the normalized Laplacian has spectrum in $`[0,2]`$. The corresponding upper limit for $`\ln D_+/\ln p`$ is $`E(C)/2`$. For example Lehmer's degree-ten polynomial of measure about $`1.17628`$ forces $`E(4)>0`$. Even four times the binary logarithm can leave a polynomially small gap at a positive density of primes. [Lehmer's polynomial](https://mathworld.wolfram.com/LehmersMahlerMeasureProblem.html).

Unconditionally, for all sufficiently large fixed $`C`$ one has $`E(C)\le\exp(-c C^{1/3}\ln C)`$ for an absolute $`c>0`$. Indeed a polynomial contributing a positive term has $`\ln M(P)<(\ln2)/C`$. Dobrowolski's bound then forces $`\ln d\gg C^{1/3}\ln C`$ for $`d=\deg P`$, after excluding bounded degrees by finiteness. Each term is at most $`2/d`$. The unresolved question is whether $`E(C)=0`$ for some finite $`C`$. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401).

At **three times the binary logarithm** the optimal exponent is known exactly from the classification:

```math
          E(3)=\frac{1-3\log_2 M(P_{\rm Lehmer})}{5}
                    =0.05946048\ldots .
```

To contribute, a polynomial must have measure below $`2^{1/3}`$. The complete small-measure table gives no polynomial below this bound in degrees less than ten. Its only primitive entry below $`1.3`$ in these degrees, up to the sign of the variable, has degree eight and measure above $`1.28`$. Substitution $`X\mapsto X^k`$ preserves measure. In degrees ten through 55, the measure is at least Lehmer's by Theorem 1 of Mossinghoff, Rhin and Wu, so the degree-ten value bounds every contribution there. Degrees at least 56 contribute at most $`2/56<0.0594`$. Thus reductions of Lehmer's polynomial attain the worst exponent, even allowing multipliers of arbitrary algebraic origin. In particular over high-order multipliers the worst positive-step diameter has upper-limit exponent $`0.02973024\ldots`$. At **five times the binary logarithm**, one obtains $`\lambda>p^{-1/28}`$ for every eligible multiplier at every sufficiently large prime: a listed polynomial would have degree below 56 and measure below $`2^{1/5}<M(P_{\rm Lehmer})`$. [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872). [Mossinghoff's complete small-degree list](https://github.com/mossinghoff/Mahler-Measure-Database/blob/main/AllSmallMeasures_200.txt).

There is also an exact prime density at this worst threshold. At $`C=3`$ and $`e=E(3)`$, only the degree-ten polynomial of Lehmer and its change of variable $`X\mapsto -X`$ remain in the finite list. The complete degree-ten table has one entry at the minimum up to that change. Existence of a root modulo a prime is identical for the two polynomials. Of the 1,920 elements of the Galois group acting on the ten roots, 756 have a fixed root. It follows that the primes admitting a high-order multiplier with $`\lambda\le p^{-E(3)}`$ have natural density **$`63/160`$**. [Galois action and fixed-point count](the-density-of-very-bad-primes-at-fixed-parameters.md#a-positive-density-obstruction-at-explicit-parameters).

## From a spectral estimate to the number of distinct subset sums

Let $`S`$ be the binary subset-sum support for a list of $`n`$ elements of an abelian group, $`\rho`$ its largest atom, and $`\mathcal C`$ its collision probability. Then $`|S|\ge1/\mathcal C`$ and $`\rho^2\le\mathcal C\le\rho`$. In the other direction Jain, Sah and Sawhney's proof gives

```math
      |S|\le\exp\!\left(O\!\left(\sqrt{n\log(1/\mathcal C)}+1\right)\right).
```

Their Theorem 1.2 is stated for real weights. To apply its proof to the homomorphism $`\phi:\mathbb Z^n\to G`$, choose one binary representative per value, forming $`A`$, and the largest binary fiber $`B`$. For each integer $`k\ge1`$, addition maps $`A\times(kB)`$ injectively into $`\mathbb Z^n`$. In an equality of two such sums applying $`\phi`$ cancels the same $`k`$ times the fiber value on both sides. This identifies the two representatives, and then the two integer vectors from $`kB`$. This is the only use of the real evaluation map in their proof. Their subsequent cube estimate uses this injectivity and $`|B|=2^n\rho`$. Apply it with $`\epsilon=\max(n^{-2},\log(1/\mathcal C)/n)`$. Hence an exponential lower bound on distinct sums and an exponential upper bound on collisions imply each other with absolute changes of rate. [Jain, Sah and Sawhney, Theorem 1.2 and Lemma 2.2](https://arxiv.org/pdf/2101.07726#page=5). [Two-sided comparison with the Cayley heat trace](how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md).
