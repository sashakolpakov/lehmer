# How a finite word determinant controls the large Fourier frequencies

Let $`p`$ be an odd prime, $`x\in\mathbb F_p^\times`$, $`n=\lceil\log_2p\rceil`$ and $`0<t<1`$ fixed. Include zero in the count

```math
B_t=\#\left\{h\in\mathbb F_p:\prod_{j\lt n}|\cos(\pi hx^j/p)|\ge t\right\},
\qquad \Delta_t=\log(p/B_t).
```

For a primitive integer polynomial $`F`$ of degree $`1\le a<n`$, let $`D_n(F)`$ be the Euclidean volume of the coefficient vectors of $`F,XF,\ldots,X^{n-a-1}F`$ in $`\mathbb R^n`$. At every prime and every multiplier, uniformly as $`n\to\infty`$,

```math
\Delta_t=
\min\!\left(\log p,\inf_{F(x)=0\bmod p}
        \left[\log D_n(F)+\tfrac12 a\log a\right]\right)
+O_t\!\left(\frac n{\log n}\right).                                  \tag{1}
```

The infimum is over the primitive polynomials just specified, allowing reducible polynomials. No order cutoff is needed. The determinant accounts for the finite width of the word. The earlier inverse gives an irreducible marked factor with a lower bound for the deficit in terms of its degree and Mahler measure. [Measured inverse and exact binary partitions](reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md)

For a specified **irreducible** monic unit polynomial $`P`$, let $`d`$ be its degree and $`H=\log M(P)`$. Suppose $`P(x)=0\pmod p`$. Along any sequence on which

```math
 H=O(1),\qquad d=O(n/\log n),\qquad
 \max\{0,d\log d-\log|\mathrm{disc}P|\}=o(n),
```

there is a simpler formula at every scalar reduction:

```math
                  \Delta_t=\min\{\log p,\ nH+\tfrac12d\log n\}+o(n).   \tag{2}
```

Both the prime and the polynomial can vary. A family below attains the full degree term when it is proportional to $`n`$.

## A lower count from any integral recurrence

Write $`L`$ for the lattice spanned by the $`n-a`$ shifts of $`F`$. It is the full integral lattice in its real span by Gauss's lemma. Its annihilator in $`(\mathbb R/\mathbb Z)^n`$ is therefore the connected torus $`U/\Gamma`$, where $`U=L^\perp`$ and $`\Gamma=U\cap\mathbb Z^n`$. The complementary primitive lattices $`L,\Gamma`$ have equal covolume in their spans. Indeed their primitive exterior vectors are Hodge duals up to sign in the standard integral basis. Thus $`\dim U=a`$ and $`\det\Gamma=D_n(F)`$.

Every frequency gives a distinct point on this torus because $`F(x)=0`$ and the first site is one. In its Euclidean metric the ball of a fixed sufficiently small radius $`c_t`$ injects under the quotient, since nonzero integer vectors have length at least one. Two frequency points in any translate of this ball have a difference with a lift of length at most $`2c_t`$. That difference belongs to the counted set by $`\log|\cos(\pi z)|\ge-Cz^2`$ for $`|z|\le1/4`$. The Haar average over translates of the number of frequency points in the ball equals $`p\omega_a c_t^a/D_n(F)`$, where $`\omega_a`$ is the Euclidean unit ball volume. Fix one frequency point in a maximizing translate and subtract it from the others, counting also its zero difference. Hence

```math
        \Delta_t\le\log D_n(F)-\log(\omega_a c_t^a)
        \le\log D_n(F)+\tfrac12a\log a+O_t(a).                        \tag{3}
```

For a candidate costing at most $`\log p+1`$, $`D_n(F)\ge1`$ implies $`a=O(n/\log n)`$. Together with $`\Delta_t\le\log p`$ this proves one direction of (1).

## Constructing a recurrence from the count

Use the prefix congruence lattices $`L_j=\{b\in\mathbb Z^j:\sum_{i<j}b_ix^i=0\bmod p\}`$ and their Euclidean stable filtration. For clarity, its slopes are increasing, nonnegative, and sum to $`\log p`$. Let the low lattice contain the slopes at most $`w`$, with determinant $`d_0`$, and let its complementary quotient have rank $`k`$. Set

```math
                     g^2=n/\log n,\qquad w=\log g .
```

Uniformly in every nonempty prefix,

```math
             \log d_0+(w-\log K)k\le\Delta_t+O_t(n/\log n),             \tag{4}
```

where $`K=(1-e^{-1/(2e)})^{-1}`$. Here is the refinement in the error. Independent integer digits with weights proportional to $`\exp(-\pi b^2/g^2)`$ have normalized Fourier transform at least $`\exp(-\pi g^2\|\theta\|^2)`$ by Poisson summation and pairing opposite terms. Each frequency in $`B_t`$ has total squared centered phase at most $`2\log(1/t)/\pi^2`$. The return probability of these digits at every prefix is consequently at least $`\exp(-\Delta_t-O_t(g^2))`$.

For its upper bound split the filtration into slopes at most $`w/2`$, slopes in $`(w/2,w]`$, and the high quotient. The middle quotient has rank at most $`2\log p/w`$ by the total slope sum. Successive summation over fibers bounds the Gaussian mass by the product of the three centered masses. If a rank-$`s`$ piece has maximal slope at most $`u`$, Poisson summation and weak stability of its scaled dual bound its Gaussian mass divided by $`g^s`$ by $`\det(\text{piece})^{-1}(1-e^{-g^2/(2e\exp(2u))})^{-s}`$. For the first piece the resulting log error is $`O(n e^{-g/(2e)})`$. For the middle piece it is $`O(\log p/w)`$ even though the exponential inside the parentheses is fixed. The two determinants multiply to $`d_0`$. The high piece contributes at most $`(K e^{-w})^k`$ after division by $`g^k`$. The normalizing one-digit mass is at least $`g`$. Comparison with the lower return probability proves (4). [Gaussian masses on the filtration quotients](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

If $`k=0`$ on some prefix, its low determinant equals $`p`$, proving $`\Delta_t\ge\log p-O_t(n/\log n)`$. Otherwise take the last consecutive pair of prefixes of equal positive high rank, the first of width $`s\le n`$. The shift-invariance argument gives $`n-s\le k`$, $`k\le\log p/w`$, and a primitive marked $`F`$ of degree $`a\le k`$. Its first $`l=s-k`$ shifts span exactly the low lattice of determinant $`d_0`$. In particular $`d_0\le p`$ and $`l\ge n-2k`$. The successive Gram–Schmidt lengths of shifts of a polynomial are nonincreasing, by shifting the best preceding approximation. Therefore

```math
     \log D_n(F)\le\frac{n-a}{l}\log d_0\le\log d_0+O(k).
```

Here $`n-a\ge l`$ and $`k=o(n)`$. Finally $`\tfrac12\log k\le w+O(1)`$ since $`k=O(n/\log n)`$. Equation (4) now proves the other direction of (1). [Construction at the equal prefixes](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

## A specified irreducible factor and its discriminant

For a monic separable $`P`$, write $`V_j=(\alpha_i^s)_{0\le s<j,1\le i\le d}`$ for its conjugate power matrix. The columns of $`V_nV_d^{-1}`$ give all recurrence trajectories with prescribed initial coordinates. They form an integral basis of $`\Gamma`$ since the recurrence is monic and the first $`d`$ coordinates form the identity matrix. Consequently

```math
 D_n(P)^2=\frac{\det(V_n^*V_n)}{|\mathrm{disc}P|}.
```

Hadamard's inequality applied to the conjugate columns and (3) give the following finite bound whenever $`d<n`$:

```math
\Delta_t\le(n-1)H+\tfrac12d\log n+
       \tfrac12\left(d\log d-\log|\mathrm{disc}P|\right)+O_t(d).
                                                                         \tag{5}
```

For the reverse direction of (2), in the polynomial case of (4) choose an irreducible marked factor $`R`$ of the low polynomial $`F`$. The shift determinant lower bound $`d_0\ge M(F)^l`$ and the high determinant bound $`p/d_0>e^{wk}`$ give $`H(F)<(\log p)/n`$ for large $`n`$ since $`w>2\log p/n`$ and $`l\ge n-2k`$. Equation (4) then gives

```math
 nH(R)+\tfrac12(\deg R)\log n\le\Delta_t+O_t(n\log\log n/\log n).
```

We claim $`R=P`$. Indeed $`D=\deg R=O(n/\log n)`$ and $`H(R)=O(1)`$. If they were distinct, $`p`$ would divide their nonzero resultant. In the two-discriminant estimate take $`s=\max(d,D)`$. The reflected energy of $`P`$ is at most $`d\log d-\log|\mathrm{disc}P|+d\log(s/d)+O(s)=o(n)`$, using $`d\log(s/d)=O(s)`$. The energy of $`R`$ is $`O(s\log(2s))=O(n)`$ by its integer discriminant. The estimate bounds the log resultant by $`O(s)`$ plus the geometric mean of the two energies, hence by $`o(n)`$, contradicting $`\log p\sim n\log2`$. It applies also if $`R`$ is cyclotomic. [Two-discriminant resultant inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-the-discriminant-controls-deep-singular-values-at-every-prime.md#a-common-residue-root-and-two-discriminants)

In the full-low case $`\Delta_t\ge\log p-O_t(n/\log n)`$. Together with (5) and the trivial cap this proves (2). It also shows how the simpler degree-and-measure expression can miss a term in general. If the observed deficit exceeds that expression at a proposed mark by $`c n`$, and its degree is $`O(n/\log n)`$, then (5) forces its discriminant deficit to be at least $`(2c-o(1))n`$. Formula (1) uses the full finite shift determinant and has no discriminant condition.

## Moving radicals that attain the degree correction

Fix a nontorsion algebraic unit $`\beta`$ of degree $`d_0`$ and log Mahler measure $`0<H_0<\log2`$, and fix $`\kappa>0`$. On a prime dyad put $`N=\lceil\log_2 X\rceil`$ and choose a prime $`q\sim\kappa N/\log N`$. Let $`\gamma^q=\beta`$. For sufficiently large $`q`$ its degree is $`d_0q`$. In fact, if $`e=[\mathbb Q(\gamma):\mathbb Q(\beta)]<q`$, the relative norm gives $`N(\gamma)^q=\beta^e`$. Since $`q`$ is prime, Bézout would make $`\beta`$ a $`q`$th power in its own fixed field. Such roots would be integral and bounded at every embedding, so this can happen for only finitely many $`q`$. If $`P_\beta`$ is the minimal polynomial, the minimal polynomial of $`\gamma`$ is therefore $`P_\beta(X^q)`$ and $`H(\gamma)=H_0`$. Taking the product of the derivatives over the roots gives

```math
  |\mathrm{disc}(P_\beta(X^q))|
       =q^{d_0q}|\mathrm{disc}P_\beta|^q,
```

since $`\beta`$ is a unit. Its discriminant deficit is $`O_\beta(d_0q)=o(n)`$.

Completely split primes for the fixed normal closure of $`\beta`$ have positive density. The Brun–Titchmarsh bound excludes $`o(X/\log X)`$ primes in the dyad with $`p\equiv1\pmod q`$; here $`q`$ grows logarithmically in $`X`$, up to a logarithmic divisor. At each remaining prime every scalar reduction $`y`$ of $`\beta`$ has a unique $`q`$th root $`x`$. The small-order exclusions for $`y`$ still cost $`o(X/\log X)`$ by taking the norms of $`\beta^j-1`$ up to $`(2X)^{1/3}`$, so the marks can have order greater than $`p^{1/3}`$. Therefore on a positive proportion of each sufficiently large dyad there are such marks with

```math
       \frac{\Delta_t(p,x)}n
            =\min\!\left(\log2,H_0+\tfrac12\kappa d_0\right)+o(1).
```

At the powered mark $`y=x^q`$ the same expression reduces to $`H_0+o(1)`$, since its degree is fixed. This family distinguishes two marks at the same prime and identifies the degree coefficient of (2) on variable-degree units. [Prime selection for fixed-source radicals](../../solved-conjectures/research/lehmer-mahler-measure/when-every-bounded-power-test-has-the-same-binary-growth.md#finding-the-multipliers-at-many-primes)
