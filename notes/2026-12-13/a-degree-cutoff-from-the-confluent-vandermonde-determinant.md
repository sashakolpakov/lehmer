# A degree cutoff from the confluent Vandermonde determinant

Every nontorsion algebraic unit of degree at most $277$ has logarithmic Mahler measure

```math
                         H>\frac{\ln23}{134}.
 \tag{1}
```

Consequently at every eligible prime-field multiplier the maximum dissociated size on the prescribed $a$ sites satisfies $D_a\ge\min(0.01a,278)$. This proves the one-percent fraction at every width $a\le27800$. Indeed, when there is a collision its native unit of degree $d$ has the same binary equalities at this width. If $d\le277$, (1) gives $\lceil(\ln23)/(2H)\rceil\le67$ in the signed-support covering estimate. Otherwise the first $\min(278,a)$ powers are independent. [Signed-support covering and all-width transfer](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## The arithmetic lower bound

We may assume that no two conjugates of the unit $\alpha$ have a root-of-unity ratio. Indeed take $m$ killing all such ratios and put $K_0=\mathbb Q(\alpha^m)$. The relative norm from $\mathbb Q(\alpha)$ to $K_0$ multiplies the conjugates in the class of $\alpha$. If this class has size $e$, its product is a root of unity times $\alpha^e$. Its $`m`$th power generates $K_0$, since distinct classes still have distinct $`em`$th powers. The product has degree $d/e$, has no two conjugates with torsion ratio, and has the original logarithmic Mahler measure by the absolute height identity. Below, $d$ denotes this reduced degree. A degree-one unit is torsion. [Class-product reduction](../../research/lehmer-mahler-measure/how-the-rank-of-the-conjugates-limits-the-low-support-multiplier-count.md#preserving-the-measure-when-the-degree-drops)

Use positive exponents $b$ from the table, taking multiplicity $k_b=Lw_b$ at each conjugate of $\alpha^b$, with $L$ a positive integer.

| $b$ | 1 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 37 | 41 | 43 | 47 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $w_b$ | 1000 | 53 | 99 | 152 | 165 | 174 | 173 | 164 | 136 | 125 | 87 | 60 | 47 | 22 |

All powers generate the same field $K$, and distinct exponents give distinct conjugate sets by their different positive absolute heights. Write $W=\sum_b w_b$ and $n=dLW$. Form the square matrix of the first $n$ monomials, using at each node the derivative rows of orders $0$ through $k_b-1$, divided by the factorial of the order. The confluent Vandermonde product shows that its squared absolute determinant is at least

```math
 |\mathop{\mathrm{disc}} K|^{\sum_b k_b^2}
           \prod_{p>1}p^{2d k_1k_p}.                                   \tag{2}
```

The product runs over the primes in the table. The within-block discriminants are those of orders in $K$. All cross-resultants are nonzero integers. For a listed prime $p$, the minimal polynomial of $\alpha^p$ is congruent to that of $\alpha$ modulo $p$ by Frobenius applied to their coefficients. Evaluating at $\alpha$ and taking norms gives divisibility of the resultant by $p^d$. Use $`\ln|\mathop{\mathrm{disc}}K|/d>R_d=3.108-8.6d^{-2/3}`$. These are the inputs to Voutier’s determinant estimate. We allow a separate multiplicity at each prime and keep each block of derivative rows together in the upper bound. [Voutier, Lemmas 4, 6–8 and equation (1)](https://arxiv.org/pdf/1211.3110#page=8)

## Two Gram determinants for one block

Let $g_k(u)$ be the logarithm of the Gram determinant of the $k$ derivative rows at a node of modulus $e^u$, for the same $n$ monomials. The squared absolute determinant of the full matrix is at most the product of its block Gram determinants by orthogonal projection of each block away from preceding rows. By Cauchy–Binet, $\exp(g_k(u))$ is a sum over $0\le j_1<\cdots<j_k<n$ of

```math
 \left(\frac{\prod_{h\lt i}(j_i-j_h)}{\prod_{i=0}^{k-1}i!}\right)^2
 \exp\!\left(2u\left(\sum_i j_i-\binom{k}{2}\right)\right).
```

In particular $g_k$ is increasing and convex. Reflecting these indices in $n-1$ gives $g_k(u)-g_k(-u)=2k(n-k)u$. If $H\le h=(\ln23)/134$, then the positive and negative parts of the logarithms of the conjugate moduli each sum to $H$, since $\alpha$ is a unit. Convexity therefore bounds the sum for exponent $b$ by $(d-2)g_k(0)+g_k(bh)+g_k(-bh)$. Indeed collecting arguments of the same sign at a single site increases the sum, and $g_k(u)+g_k(-u)$ is even and convex.

At negative argument one has

```math
 g_k(-u)\le -k^2\ln(1-e^{-2u})\qquad(u>0).                              \tag{3}
```

Extend the derivative rows to all nonnegative monomial degrees. Their squared minors are nonnegative, so this increases their Gram determinant. The reproducing kernel of the extended monomial rows is $(1-z\bar w)^{-1}$. For distinct evaluation points its Gram determinant is $\prod_{i<j}|z_i-z_j|^2/\prod_{i,j}(1-z_i\bar z_j)$ by the Cauchy determinant identity. Divide by the squared Vandermonde and let all points tend to $e^{-u}$. Divided differences become the normalized derivatives and give $(1-e^{-2u})^{-k^2}$.

At zero the Gram determinant is exactly

```math
               \exp(g_k(0))=\prod_{i=0}^{k-1}
                     \frac{\binom{n+i}{2i+1}}{\binom{2i}{i}} .
```

For a direct proof set $A_i(x)=\binom{x}{i}\binom{x-n}{i}$ using polynomial binomials, and let $\Delta$ be forward difference. Its zeros at $0,\ldots,i-1$ and $n,\ldots,n+i-1$ permit $i$ summations by parts on $[0,n)$. Thus $\Delta^i A_i$ is orthogonal to all lower-degree polynomials on that grid, and its inner product with $\binom{x}{i}$ is $(-1)^i\sum_{x=0}^{n-1} A_i(x)=\binom{n+i}{2i+1}$ by Vandermonde convolution. Its leading coefficient relative to $\binom{x}{i}$ is $\binom{2i}{i}$. The displayed product follows by Gram–Schmidt on the binomial basis.

Use $\binom{n+i}{2i+1}\le n^{2i+1}/(2i+1)!$, by pairing factors $n-j,n+j$. For $k=Lw_b$, Stirling’s formula in the resulting product gives

```math
      \limsup_{L\to\infty}\frac{g_k(0)}{k^2}
         \le C_b=\frac32+\ln\!\left(\frac{dW}{4w_b}\right).
```

Indeed $\sum_{i<k}\ln((2i+1)(i!)^2\binom{2i}{i}^2)=k^2(\ln(4k)-3/2)+o(k^2)$. Combine the last bound with $g_k(-bh)\le g_k(0)$, (3), and reflection. The resulting upper bound on the sum over conjugates, divided by $dL^2$, is at most

```math
 w_b^2 C_b + 2hb w_b(W-w_b/d)
 -\frac{2w_b^2}{d}\max\{0,C_b+\ln(1-e^{-2bh})\}.
```

Here $(d-2)x+2\min(x,y)$ is increasing in $x$ for $d\ge2$, which permits using the upper bound $C_b$ throughout.

## Arithmetic certificate

Subtract these upper bounds from the logarithm of (2) divided by $dL^2$, and normalize by $\sum_b w_b^2$. The result is bounded below by

```math
 \frac{\sum_b\left(2w_1w_b\ln b +w_b^2(R_d-C_b)
 -2hb w_b(W-w_b/d)
 +\frac{2w_b^2}{d}\max\{0,C_b+\ln(1-e^{-2bh})\}\right)}
 {\sum_b w_b^2}.
```

The certificate bounds this expression from below by $0.00035$ at every degree $2\le d\le277$. It uses rational arithmetic, a geometric remainder for the positive series of $\ln x$, and an eighth-degree lower Taylor bound on the exponential. Thus $H\le h$ contradicts the determinant bounds. The weights were chosen numerically, and only the displayed weights and finite rational inequalities enter the proof. [Run the arithmetic certificate](verify_vandermonde_degree_cutoff.py)

## Degree times measure when the measure is below half the cutoff

Write $h=(\ln23)/134$. For every nontorsion algebraic unit $\alpha$ of original degree $d_0$,

```math
      0\lt H(\alpha)\le h/2\quad\Longrightarrow\quad d_0H(\alpha)>556h .
      \tag{4}
```

The class-product reduction preserves $H$ and may decrease the degree to $d\le d_0$. By (1) this reduced degree is at least $278$. If (4) failed, the reduced unit would have $H\le\min(h/2,556h/d)$. We use this last quantity in place of $h$ in the determinant argument.

For $278\le d<3000$ the certificate groups the degrees into successive intervals $[D,E]$ with $E=\min(\lfloor1.1D\rfloor,2999)$. Within each interval it uses the upper test height $\min(h/2,556h/D)$, bounds $R_d$ below at $D$ and $C_b$ and $W-w_b/d$ above at $E$, and discards the nonnegative radial correction. Its rational lower bound on the normalized margin exceeds $0.19$ on every interval.

For $d\ge3000$ Voutier’s main theorem gives $dH>(d/4)(\ln\ln d/\ln d)^3$. The right side increases there, since the logarithmic derivative with respect to $\ln d$ is $`1-3/\ln d+3/(\ln d\,\ln\ln d)>0`$. At $3000$ the certificate checks $\ln3000\in(8,8.01)$ and $\ln8>2.079$, giving $750(2.079/8.01)^3>556h$. This proves (4) including equality in its height hypothesis. [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=2) · [Rational interval certificate](verify_vandermonde_degree_cutoff.py)
