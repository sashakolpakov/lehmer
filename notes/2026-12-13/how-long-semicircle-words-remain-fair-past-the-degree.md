# How long semicircle words remain fair past the degree

Let $`a_0,\ldots,a_{m-1}`$ be nonzero elements of $`\mathbb F_p`$. From a uniform $`h`$, read one bit per site by testing whether $`ha_j/p\bmod 1`$ lies in a prescribed half-open semicircle. The cuts may differ between sites. There is a direct finite-field test for closeness of the **joint law of the whole word** to fair independent bits.

Fix an integer $`K\ge2`$. In $`\mathbb Q^m`$ take the span $`V`$ of all integer vectors $`v`$ satisfying

```math
     \max_j |v_j|\le K,\qquad \sum_j v_j a_j=0\bmod p .
```

Write $`r=\dim V`$ and let $`g`$ be the least support size of a nonzero vector in this rational space, with $`g=\infty`$ if $`r=0`$. Put $`\rho=2/\pi`$. For $`g>r`$ the total variation distance satisfies

```math
 d_{\rm TV}\big(\mathcal L(\text{word}),{\rm Unif}(\{0,1\}^m)\big)
 \le C m\left(\frac{\ln(2K)}K+\frac1p\right)
       +\tfrac12\sqrt{2^r-1}\,\rho^{g-2r}.                              \tag{1}
```

The last term is zero when $`r=0`$. The minimum in this certificate is taken in the entire rational span. It can be computed from the ranks of coordinate projections of a basis matrix. The argument also gives a relative pointwise estimate for the native torus, below. [Earlier binary trace-code constraint](../2026-12-09/the-binary-trace-code-in-the-semicircle-signs-of-an-original-orbit.md#what-the-two-torsion-translations-detect)

## Two disjoint projections of the relation space

Add independent circle displacements of Fejér density $`K^{-1}|\sum_{j=0}^{K-1}e^{2\pi ijt}|^2`$ to the phases before reading them. Their expected distances to zero are $`O(\ln(2K)/K)`$, by bounding the density at distance $`t`$ by $`\min(K,1/(4Kt^2))`$. For fixed displacement the uniform grid marginal changes semicircle labels on at most two intervals of total length at most twice that distance, up to $`O(1/p)`$ in grid mass. Summing over sites costs the first term of (1).

Encode each bit by a sign. A semicircle sign has zero constant Fourier coefficient, coefficients of modulus $`\rho/|k|`$ at odd integers $`k`$ and zero at nonzero even integers. Fejér smoothing truncates these coefficients to $`|k|<K`$ without increasing them. For a nonempty mask $`J`$, expand the expected product of signs. Every surviving frequency vector is in $`V`$, is odd on $`J`$ and is zero elsewhere. Its reduction modulo two is the mask itself. The lattice $`V\cap\mathbb Z^m`$ has a basis of $`r`$ vectors, so at most $`2^r-1`$ nonempty masks can contribute.

For a contributing mask write $`w=|J|\ge g`$ and $`\ell=\dim(V\cap\mathbb Q^J)`$, where the coordinates outside $`J`$ are set to zero. Choose $`\ell`$ coordinate positions on which projection of this space is injective. Deleting those positions still leaves an injective projection, since a relation supported on them would have weight at most $`r<g`$. Extract a second disjoint set of $`\ell`$ positions with injective projection. On the remaining $`w-2\ell`$ sites each coefficient is bounded by $`\rho`$. On each of the two selected sets the sum of squared products of the Fourier coefficients over all contributing vectors is at most one. Indeed its frequency tuples are distinct, and summing over all tuples factors into single-site Parseval sums, each at most one. Cauchy–Schwarz on the two sets therefore bounds the entire parity expectation by

```math
                     \rho^{w-2\ell}\le \rho^{g-2r}.
```

Walsh Parseval gives the squared $`L^2`$ distance of the density relative to uniform as the sum of these squared nonconstant expectations. Cauchy–Schwarz gives (1). The argument permits any integer phases satisfying the displayed finite-field conditions.

## Windows at reductions of a small unit

Let $`\alpha`$ be a nontorsion algebraic unit with monic minimal polynomial $`P`$, degree $`d`$ and $`H=\ln M(\alpha)`$. First read the phases $`\lambda(\alpha^j)`$ using a Haar character of the additive group $`\mathbb Z[\alpha]`$. At $`m=d+r`$, its rational relation space is exactly the coefficient space of the multiples of $`P`$ of degree below $`m`$. It has dimension $`r`$. The projection argument applies with no height cutoff and no smoothing error, by first smoothing and then sending $`K`$ to infinity. If $`g>r`$, Walsh inversion also gives for **every** word $`b`$

```math
          |2^m\Pr(b)-1|\le (2^r-1)\rho^{g-2r}.                         \tag{2}
```

Suppose $`H\to0`$. Put $`s`$ equal to the least positive integer with $`s!\ge 0.31/[2(e^H-1)]`$. Then $`s\sim\ln(1/H)/\ln\ln(1/H)`$. For $`d<m\le 2d`$ every nonzero rational relation cleared of denominators gives an integer multiple $`F`$ of $`P`$. Dobrowolski's sparse-factor inequality gives $`e^H-1\ge0.31d/(|\mathop{\rm supp}F|!\deg F)`$. Hence $`g\ge s`$. Also $`s\le d+1`$ by using $`P`$ itself. For $`r\le s/3`$ the native total variation bound tends to zero exponentially in $`s`$, since $`2^{1/6}(2/\pi)^{1/3}<1`$. For $`r\le s/4`$ the relative error in (2) tends to zero exponentially, since $`2^{1/4}(2/\pi)^{1/2}<1`$. Thus even the probability of the rarest prescribed native word is $`(1+o(1))2^{-m}`$ in the latter range. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

For a reduction $`x`$ of $`\alpha`$, if $`d\ln(mK)+(m-1)H<\ln p`$, each modular relation in the box lifts. A nonzero integral value at $`\alpha`$ has norm at most $`(mK)^d e^{(m-1)H}`$, and vanishing at $`x`$ forces divisibility of this norm by $`p`$. Thus the space in (1) is contained in the native space, and the same bound applies with native $`r,g`$. In particular on growing-degree families with $`H\to0`$ and $`d\ln(2d)=o(\ln p)`$, take $`K=m^2`$. The entire word of length $`d+\lfloor s/3\rfloor`$ at **every** such reduction tends to independent fair bits in total variation. This controls the first windows beyond the degree. The conjectural lower bound concerns widths of order $`\ln p`$.

## The first departure from fairness at Lehmer's number

At $`m=d+1`$ the only rational frequency direction is the vector of coefficients of $`P`$. Start all semicircles at zero and use the sign positive on $`(0,1/2)`$. If a nonzero coefficient is even, or the count $`w`$ of nonzero coefficients is odd, every nonempty parity expectation vanishes. In the remaining case there is one possible nonzero parity, on the support of $`P`$. For coefficients $`a_j`$ on that support its expectation is

```math
        \frac{(-1)^{w/2}\,2^{w+1}(1-2^{-w})\zeta(w)}
             {\pi^w\prod_j a_j}.                                       \tag{3}
```

Indeed the contributing vectors are the odd multiples of the primitive relation. Multiplying the coefficients $`2/(\pi i k)`$ at their coordinates and summing gives (3). Opposite multiples cancel for odd $`w`$.

For Lehmer's polynomial $`P=1+T-T^3-T^4-T^5-T^6-T^7+T^9+T^{10}`$ the first eleven native bits are exactly independent, even though $`P`$ already equates two different binary sums. At twelve sites there are only three possible nonempty masks, the supports modulo two of $`P,TP,(1+T)P`$. The first two have odd weight and vanish by simultaneous sign reversal. The last is $`J=\{0,2,3,8,9,11\}`$. A rational relation supported there must be a multiple of $`(1-T)P`$, since vanishing of the coefficient of $`T`$ in $`(u+vT)P`$ forces $`u+v=0`$. Its six coefficients are $`1,-1,-1,1,1,-1`$. Substitution in (3) gives $`2/15`$. The relative probabilities of the twelve-bit words are therefore $`1+(2/15)(-1)^{\sum_{j\in J}b_j}`$ when a bit of one denotes a negative sign. The total variation distance from fair bits is exactly $`1/15`$. At scalar reductions as $`p\to\infty`$, both fixed-width laws converge to their native laws by the same finite-height norm test and Fejér smoothing.

There is an elementary check of the fraction. Flip signs at the three negative coefficients of the relation. Condition the first five independent phases on lying in their positive semicircles and write them as five independent uniforms on $`[0,1]`$ divided by two. The last phase is the negative of their sum modulo one. Its sign and the three coefficient flips together give the sign $`(-1)^{\lfloor U_1+\cdots+U_5\rfloor}`$. The five interval volumes for this sum, multiplied by $`5!`$, are $`1,26,66,26,1`$ by inclusion–exclusion on the unit cube. Their alternating sum is $`16`$, giving $`16/120=2/15`$. Half-period shifts of the independent phases preserve the product parity.

For a finite check, $`p=1000033`$ is prime and $`x=171719`$ is a root of $`P`$ there. Enumerating every seed gives all 4,096 twelve-bit words and a signed mean of $`133637/1000033`$ on $`J`$, about $`0.13363`$.
