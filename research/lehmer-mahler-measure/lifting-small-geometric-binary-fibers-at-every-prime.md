# Lifting small geometric binary fibers at every prime

Let $`x\ne0`$ generate a finite field $`\mathbb F_Q`$ over its prime field, and let $`q`$ be its multiplicative order. For $`n`$ independent fair bits $`e_i`$ write

```math
 S_n(x)=\left\{\sum_{0\le i\lt n} e_i x^i:e_i\in\{0,1\}\right\},
 \qquad L_n=-\log\max_y\Pr\!\left(\sum_{0\le i\lt n} e_i x^i=y\right).
```

Fix $`B>0`$ and take $`n\le B\log Q`$. For all sufficiently large $`n`$, with constants depending only on $`B`$,

```math
 \log |S_n(x)|\ \ge\ L_n\ \gg_B
 \ \min\left\{\varphi(q)\log\!\left(2+\frac{n}{\varphi(q)}\right),
       \ n\left(\frac{\log\log n}{\log n}\right)^3\right\}.          \tag{1}
```

In particular the second bound holds whenever $`q\ge n`$. An inverse theorem accounts for the bound. If

```math
                  L_n\le c_B\,n\,\frac{\log\log n}{\log n},         \tag{2}
```

then one algebraic unit $`\beta`$, specified uniquely up to conjugacy among the short factors described below, gives **exactly the same partition of all length-$`n`$ binary words into fibers** as $`x`$. Its primitive minimal polynomial $`D`$ satisfies $`D(x)=0`$ in the finite field. With $`r=\deg D`$ and $`H=\log M(D)`$,

```math
 r\log(2+n/r)\ll L_n,\qquad
 H\le L_n/n+O((L_n/n)^2).                                           \tag{3}
```

Every characteristic is included. For an input given in a larger field, $`Q`$ here is the size of $`\mathbb F_p(x)`$. All logarithms are natural.

Breuillard and Varjú transfer binary partitions to characteristic zero outside a set of primes depending on the prefix length and use the transfer in a criterion equivalent to Lehmer's conjecture. Here a sufficiently large atom gives exact lifting at every prime, with the cutoff (2). Both the cutoff and the exponent in (1) divided by $`n`$ tend to zero. Konyagin's Fourier estimate gives a complementary mixing result for high-order multipliers at longer times. [Breuillard–Varjú, *On the Lehmer conjecture and counting in finite fields*, Theorem 4 and Claim 1](https://arxiv.org/pdf/1810.13363#page=5). [Konyagin's estimate and the resulting mixing bound, Theorem 5 and Lemma 6](https://arxiv.org/pdf/1909.09053#page=7).

## A unique factor for a short prefix with larger digits

Put $`B_0=\max(1,B)`$ and choose

```math
 m=\left\lfloor\frac{n}{100 B_0\log(2n)}\right\rfloor,\qquad
 b=2\left\lfloor\frac{n}{2m}\right\rfloor .
```

For sufficiently large $`n`$ these are positive, $`b\asymp_B\log n`$, and $`mb\le n`$. It suffices to prove the inverse for $`L_n\le\varepsilon m\log b`$, with $`\varepsilon>0`$ a sufficiently small fixed constant. An adjustment of $`c_B`$ gives (2).

Write $`Q=p^f`$. The first $`\min(f,n)`$ powers are linearly independent over $`\mathbb F_p`$, so $`L_n\ge\min(f,n)\log 2`$. If $`p\le b`$, then $`f\ge n/(B\log b)`$, which is already inconsistent with the inverse hypothesis for large $`n`$. We may therefore assume $`p>b`$.

Consider all nonzero integer polynomials of degree $`<m`$ with coefficients in $`[-b,b]`$. No such polynomial has content divisible by $`p`$. Let its factors be primitive irreducibles over the integers, normalized to positive leading coefficient. There is at most one distinct factor $`D`$ in this entire family for which $`D(x)=0`$. Indeed, for any two distinct such factors $`D_1,D_2`$, Jensen's inequality and Parseval give $`M(D_i)\le b\sqrt m`$, since the other integer factors have Mahler measure at least one. The discriminant of the squarefree product is the product of the two nonzero integral discriminants and the squared resultant. The Vandermonde–Hadamard bound on this discriminant gives

```math
 \log|\mathop{\mathrm{Res}}(D_1,D_2)|
       \le m\log(2m)+2m\log(b^2m)<\log Q .
```

If both factors vanish at $`x`$, their reductions have a common factor of degree $`f`$. The Sylvester matrix then has nullity at least $`f`$ modulo $`p`$, so $`p^f`$ divides its determinant. This contradicts the display. The degrees of the two factors are preserved since their leading coefficients divide leading coefficients of size at most $`b<p`$. [Mahler's discriminant inequality](https://ems.press/books/dms/252/4993).

Consequently, if any of the short polynomials vanishes at $`x`$, there is one $`D`$ and **every** polynomial $`W`$ in the family satisfies $`W(x)=0`$ exactly when $`D\mid W`$. This includes the zero polynomial by convention. The converse follows by Gauss's lemma. The constant term of $`D`$ is nonzero, since $`x\ne0`$, and has absolute value at most $`b`$: remove the initial monomial from a polynomial that $`D`$ divides, and compare constant terms. The leading coefficient is also at most $`b`$.

## Concentration forces small degree and controls the height

On the additive character group, bound the largest binary atom by the integral of the modulus of its Fourier transform. Discard the leftover sites after $`b`$ consecutive blocks of length $`m`$ and apply Hölder's inequality with exponent $`b`$ to the blocks. They have the same Fourier integral at power $`b`$ because multiplication by $`x^m`$ is invertible. Since $`b`$ is even, the modulus raised to $`b`$ is itself a characteristic function. The result is

```math
 e^{-L_n}\le T_{m,b}(x)
  :=\Pr\!\left(\sum_{i\lt m} Z_i x^i=0\right),\qquad
       Z_i\ \text{independent with law}
                 \ \mathrm{Bin}(b,1/2)-b/2 .                           \tag{4}
```

If none of the nonzero short polynomials vanishes at $`x`$, this probability is $`(2^{-b}\binom b{b/2})^m`$, which contradicts $`L_n\le\varepsilon m\log b`$. Otherwise (4) holds with $`T_{m,b}(\beta)`$ on the right, by the short prefix result. Conditioning on all but the first $`r`$ coefficients, which multiply independent powers of $`\beta`$, bounds the result by $`(2^{-b}\binom b{b/2})^r`$. In particular $`r\le 4L_n/\log b`$ for large $`n`$.

We next show $`H\le3\log b`$. Write $`A`$ for the real companion matrix with the strictly contracting conjugates of $`\beta`$ as eigenvalues. If $`H>3\log b`$, there is at least one such conjugate and

```math
   a=|\det A|=|D(0)|e^{-H}\lt b^{-2}.
```

The scalar discrete Gaussian comparison gives

```math
             T_{m,b}(\beta)\le (a+\sqrt{2/(\pi b)})^m,                \tag{5}
```

This holds in arbitrary contracting dimension. At an angle $`|t|\le\pi`$ the centered binomial multiplier $`\cos^b(t/2)`$ is at most $`e^{-bt^2/8}`$. A discrete Gaussian on the integers with weights proportional to $`e^{-j^2/(2K)}`$, $`K=b/4`$, has characteristic function at least $`e^{-Kt^2/2}`$ by Poisson summation. Integration over the dual of the additive group generated by the first $`m`$ powers of $`\beta`$ bounds $`T_{m,b}(\beta)`$ by the ordinary zero probability for these Gaussian digits.

Choose a cyclic vector $`v`$ for $`A`$ and start from the stationary Gaussian for the continuous update $`Y\mapsto AY+vU`$ with $`U\sim N(0,K)`$. Its covariance $`\Sigma=K\sum_{j\ge0}A^jvv^{\mathsf T}(A^j)^{\mathsf T}`$ is positive definite. Conditional on the output, the continuous innovation has variance $`Ka^2`$. This follows from $`\Sigma-Kvv^{\mathsf T}=A\Sigma A^{\mathsf T}`$ by the determinant lemma and the scalar conditional variance formula. Replacing the continuous digit by the discrete Gaussian changes the one-step density ratio by at most

```math
      \sum_{h\in\mathbb Z} e^{-2\pi^2Ka^2 h^2}
                 \le 1+(a\sqrt{2\pi K})^{-1}.
```

Indeed, the ratio is the sum of the conditional continuous density on the integers divided by the analogous prior sum. By Poisson summation the denominator is at least one, and the numerator is largest at zero shift. Positivity iterates the bound. At its center a component of mass $`w`$ in the discrete word contributes $`w a^{-m}`$ times the initial maximum density. Ordinary zero implies zero in this companion sum because $`D(A)=0`$. This proves (5), which would imply $`L_n\ge m(\tfrac12\log b-O(1))`$, contradicting the inverse hypothesis. [Discrete Gaussian comparison on a block](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#density-and-atom-bounds).

## Extension to all binary words

For $`H>0`$ set $`j=\min(n,\lfloor(\log Q)/(4H)\rfloor)`$ and for $`H=0`$ set $`j=n`$. The binary partitions at $`x`$ and at $`\beta`$ agree through length $`j`$. In fact if a signed difference $`W`$ vanishes at $`x`$, then $`Q\mid\mathop{\mathrm{Res}}(D,W)`$, whereas

```math
            |\mathop{\mathrm{Res}}(D,W)|
                   \le n^r e^{jH}\lt Q .
```

The bound on $`r`$ gives $`r\log n\le4\varepsilon m\log n\le(\log Q)/4`$ after fixing $`\varepsilon`$. The product over the conjugates includes the leading coefficient of $`D`$ in $`M(D)`$, so this works even before knowing that $`D`$ is monic. The reverse implication again follows from divisibility in the integer polynomial ring.

Suppose $`j<n`$. Then $`H\ge1/(4B)`$, while $`j\gg_B n/\log b`$ since $`H\le3\log b`$. Any nonunit algebraic number has distinct binary evaluations at every length, unless it is zero: a nonzero signed relation, after removing its initial monomial and choosing its sign, would be monic with unit constant term. For algebraic units of height parameter $`H\ge1/(4B)`$ the ordinary largest binary atom is at most $`e^{-c'_B j}`$. This follows from the increasing uniform bound $`I(H)`$ on its negative log rate. Conditioning on the remaining sites gives $`L_n\gg_B j`$ in either case. But $`m(\log b)^2=o_B(n)`$, a contradiction. Thus $`j=n`$. A nonunit lift would now give $`L_n=n\log2`$, so $`\beta`$ is a unit. [Largest binary fiber and its increasing rate function](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber). [Breuillard–Varjú's lower bound for support growth, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1).

The same ordinary bound at length $`n`$ now gives $`I(H)\le L_n/n`$. As $`L_n/n\to0`$ in (2), the expansion $`I(H)=H-\tfrac23 H^2+O(H^3)`$ proves the height assertion in (3). For the degree assertion, perform the Hölder calculation in the ordinary field using blocks of length $`r`$. Each block is a basis for the power order, because $`\beta`$ is a unit. On the dual torus its coordinates are independent uniform angles. With $`k=\lfloor n/r\rfloor`$, the maximum probability is at most $`(\int_0^1|\cos(\pi u)|^k\,du)^r\le(C/\sqrt{k})^r`$. Together with $`L_n\ge r\log2`$ from the independent prefix, this proves (3).

If $`\beta`$ is nontorsion, Dobrowolski's theorem gives $`H\gg(\log\log n/\log n)^3`$ since $`r\le n`$, with bounded degrees covered by Kronecker's theorem and finiteness of the low-height polynomials of bounded degree. If $`\beta`$ is a primitive $`h`$-th root of unity, reduction modulo $`p`$ has order equal to the prime-to-$`p`$ part of $`h`$, so $`r=\varphi(h)\ge\varphi(q)`$. The function $`z\log(2+n/z)`$ increases for $`z>0`$, giving the other term in (1) by (3). When (2) fails, its right-hand scale already dominates $`n(\log\log n/\log n)^3`$. Finally $`q\ge n`$ gives $`\varphi(q)\gg n/\log\log n`$ by the usual lower bound on Euler's totient. This completes (1). [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401).

For an exact instance of partition lifting take $`p=2^{61}-1`$, $`x=1975947453787198142`$ and $`D=X^2-X-1`$. Then $`D(x)=0`$, and the norm bound at length $`14`$ is $`14^2((1+\sqrt5)/2)^{14}<p`$. The $`2^{14}`$ binary words have $`1596`$ distinct evaluations in either characteristic, with largest fiber $`26`$. Starting at $`(0,0)`$ and iterating $`(a,b)\mapsto(b+e,a+b)`$ for $`e=0,1`$ counts them in the basis $`1,\beta`$.

## A positive fraction of the powers in an additive progression

Fix an integer $`r\ge1`$, constants $`0<\kappa_0\le\kappa_1`$ and a proportion $`0<\theta\le1`$. For all sufficiently large primes $`p`$, let $`x\in\mathbb F_p^\times`$ have order at least $`(\log_2p)^2`$ and let $`\kappa_0\log_2p\le n\le\kappa_1\log_2p`$. Suppose a translated generalized arithmetic progression

```math
 \mathcal A=g_0+\left\{\sum_{i=1}^r v_i g_i:\ |v_i|\le N_i,\ v_i\in\mathbb Z\right\},
       \qquad V=\prod_{i=1}^r(2N_i+1)
```

contains at least $`\theta n`$ of the first $`n`$ powers. Its parameter volume satisfies

```math
                  V>p^\eta,\qquad
 \eta=c_{r,\kappa_0,\kappa_1}
      \frac{\theta^{r+2}}{(\log(2/\theta))^{3(r+1)}}.                  \tag{6}
```

The constant is positive, and the threshold on $`p`$ may also depend on $`\theta`$. For a proper progression $`V`$ equals its cardinality. The bound holds for every presentation, every starting exponent (by scaling), and every binary subset-sum support size.

Let $`A=\{a:0\le a<n,\ x^a\in\mathcal A\}`$. Fix $`C>\max(2,\kappa_1)`$ and let $`n_C=\lfloor C\log_2p\rfloor`$. By Bertrand's postulate there is a prime $`m`$ strictly between $`n_C`$ and $`2n_C`$ for large $`p`$. With $`k=\lceil(m-1)/(|A|-1)\rceil`$, Cauchy–Davenport gives $`kA=\mathbb F_m`$. Every $`0\le j<n_C`$ therefore has a representation
```math
         j=a_1+\cdots+a_k-\ell m,\qquad a_i\in A,\quad
          0\le\ell\le\lfloor k(n-1)/m\rfloor .
```
Here $`k\ll_{\kappa_0} C/\theta`$ and $`1+\lfloor k(n-1)/m\rfloor\ll1/\theta`$. [Davenport, *On the Addition of Residue Classes*](https://doi.org/10.1112/jlms/s1-10.37.30).

The product $`x^j=x^{-\ell m}\prod_h x^{a_h}`$ expands in the directions $`x^{-\ell m}\prod_{i=0}^r g_i^{u_i}`$, where $`\sum_i u_i=k`$ and $`u_i\ge0`$. Each integer coefficient has modulus at most $`U=((r+1)V)^k`$: before collecting monomials there are $`(r+1)^k`$ terms, with each coefficient at most $`V^k`$. The number of directions needed simultaneously for all $`j`$ is at most
```math
   R=(1+\lfloor k(n-1)/m\rfloor)\binom{k+r}{r}
             \le R_0,\qquad R_0\ll_{r,\kappa_0,\kappa_1}
                                C^r\theta^{-(r+1)} .
```
Take integer upper bounds $`R_0,k_0`$ with these estimates and $`k\le k_0\ll_{\kappa_0} C/\theta`$, uniformly in $`p`$. For any $`R`$ directions $`g'_i`$, partition $`[0,1)^R`$ into boxes of side $`1/\lfloor(p/2)^{1/R}\rfloor`$. Two of the $`p`$ points $`(\xi g'_i/p\bmod 1)_i`$ occupy one box. Their difference gives a nonzero character $`\xi`$ with $`\|\xi g'_i/p\|_{\mathbb R/\mathbb Z}\ll_R p^{-1/R}`$ for every direction. Hence $`\|\xi x^j/p\|\ll_R RU p^{-1/R}`$ throughout the amplified interval.

If $`V\le p^{1/(4k_0R_0)}`$, then $`U\le(r+1)^{k_0}p^{1/(4R_0)}`$. The character just found and $`1-\cos(2\pi t)\le2\pi^2\|t\|^2`$ give $`\lambda(p,x,n_C)\le p^{-1/R_0}`$ for all sufficiently large $`p`$. The spectral inverse and Dobrowolski give
```math
 \limsup_{p\to\infty}\ \max_{\mathrm{ord}(x)\ge(\log_2p)^2}
       \frac{-\log\lambda(p,x,n_C)}{\log p}
          \le \exp(-c C^{1/3}\log C)
```
for all sufficiently large fixed $`C`$. Take $`C=C_{r,\kappa_0,\kappa_1}(\log(2/\theta))^3`$, with a large enough coefficient that the last bound is less than $`1/R_0`$. This excludes the assumed volume and yields (6) on decreasing its constant. Each parameter is fixed before $`p`$ tends to infinity. [Classification of polynomially small gaps and its unconditional exponent bound](which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#the-largest-possible-diameter-exponent).

The dependence on the captured proportion is necessary even in rank one. For $`x=2`$ the first $`\lceil\theta n\rceil`$ powers lie in an interval of length at most $`2^{\lceil\theta n\rceil}`$, hence at most $`2p^{\kappa_1\theta}`$. This example has the required order at a density-one set of primes: each exceptional prime in $`[Y,2Y]`$ divides $`\prod_{j\le(\log_2(2Y))^2}(2^j-1)`$, whose logarithm is $`O((\log Y)^4)`$. The exclusion (6) concerns concentration in fixed-rank additive progressions. A lower bound proportional to $`n`$ for the unrestricted binary support logarithm remains open.

[Binary support and dissociation after arbitrary coordinate erasures](binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation) gives a criterion for the same full-word lift from one set of retained powers.
