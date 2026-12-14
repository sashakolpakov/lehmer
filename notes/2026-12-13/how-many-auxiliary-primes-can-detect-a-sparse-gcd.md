# How many auxiliary primes can detect a sparse gcd?

Fix a term bound $k\ge2$, a relative span bound $C\ge1$ and a fraction $0<\eta\le1$. Let $P$ be the monic minimal polynomial of a nontorsion unit $\alpha$ of degree $d$, with $H=\ln M(P)$. A test at a prime $\ell$ succeeds if some nonzero polynomial over $\mathbb F_\ell$ with at most $k$ terms in an interval of length $Cd$ has a gcd with $\bar P$ of degree at least $\eta d$. Span here means the largest exponent minus the smallest.

**There is an explicit finite list of auxiliary primes for this test.** More precisely, either a stated positive fraction of the original positions already has distinct subset sums, or every successful test uses a prime on the list. For trinomials of span at most $d$ detecting half the degree, all primes below **537** suffice in this alternative. The list works for every $d$. The exponents within the interval still vary. The existence of a successful test for every possible slow collision factor is open. [The positive fraction when a test succeeds](a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

## A single determinant bounds the sum over primes

Fix exponent sites $A$ with $\min A=0$, $E=\max A$, and $2\le |A|\le k$. An initial translate can be removed since $\alpha$ is a unit. For each prime $\ell$ let $m_\ell$ be the maximum of $\deg\gcd(\bar P,S)/d$ over nonzero polynomials $S$ supported in $A$ over $\mathbb F_\ell$. Coefficients at some sites may be zero. For an integer $j\ge1$ let $jA$ be the set of sums of $j$ members with repetitions, and take the singleton containing zero for $0A$. Set

```math
 K=|jA|,\qquad q=K-|(j-1)A|,\qquad
 r=\dim_{\mathbb Q}\mathop{\mathrm{span}}\{\alpha^b:b\in jA\}.
```

Then

```math
 \sum_{\ell\ {\rm prime}}\left(m_\ell-\frac qr\right)_+\ln\ell
 \ \le\ \frac12\ln r+\frac{jE}{d}H .                         \tag{1}
```

Here the positive part is $\max(0,\cdot)$. The coefficients of the maximizing polynomial can be chosen independently at every prime.

Take the matrix of the powers indexed by $jA$ evaluated at all $d$ complex conjugates of $\alpha$. Its rank is $r$ by the embedding isomorphism. Fix **one** nonzero minor $\Delta$ of order $r$, and let $I$ be its row set. This is an algebraic integer in the splitting field $L$. Write $G$ for its Galois group. Each row occurs in a proportion $r/d$ of the sets $\sigma I$ for $\sigma\in G$ by transitivity. Hadamard's inequality at the complex place gives

```math
 \frac1{|G|}\ln |N_{L/\mathbb Q}\Delta|
 \le \frac r2\ln r + \frac rd jE H.                           \tag{2}
```

Indeed each row has norm at most $\sqrt r\max(1,|\alpha_i|)^{jE}$, and the sum of the positive logarithmic radii is $H$.

At a prime $\ell$ choose an integer lift $S$ of a maximizing polynomial on $A$. Fix a valuation of $L$ with $v(\ell)=1$ and put $u_i=\min(1,v(S(\alpha_i)))$, allowing $v(0)=+\infty$. Then

```math
 \sum_i u_i\ge d\,m_\ell.                                     \tag{3}
```

For completeness, multiplication by $S$ in the integral power basis has nullity $`d\,m_\ell`$ modulo $\ell$. Integral invertible row operations therefore make that many rows of $`\ell ZI-S(\mathop{\mathrm{companion}}(P))`$ divisible by $\ell$ coefficientwise. The minimum coefficient valuation of its determinant is at least $`d\,m_\ell`$. Factoring the determinant into $\ell Z-S(\alpha_i)$ gives (3) by multiplicativity of the polynomial Gauss norm. This counts gcd multiplicities at ramified primes as well.

In the free coefficient module on $jA$ over $\mathbb Z_\ell$, the columns $X^b S$ for $b\in(j-1)A$ are independent modulo $\ell$ because multiplication by a nonzero polynomial over a field is injective. Complete them to a basis, leaving $q$ additional integral columns. Every original $r$-column minor is an integral linear combination of $r$-column minors in the new basis by Cauchy–Binet. In every determinant term at most $q$ rows use additional columns. Each other row $i$ contributes valuation at least $u_i$. Consequently

```math
 v(\sigma\Delta)\ge \sum_{i\in\sigma I}u_i-q,\qquad
 v(\sigma\Delta)\ge0 .
```

Averaging these inequalities and using (3) bounds the normalized $\ell$-valuation of the norm from below by $(r m_\ell-q)_+$. Summing over the prime divisors of the norm and applying (2) proves (1). The same argument with zero in place of divisibility shows that a nonzero complex polynomial on $A$ vanishes at a fraction at most $q/r$ of the conjugates. The rows of a nonzero $r$-minor remain independent, and at most $q$ of them can annihilate all the columns $X^bS$.

## The prime cutoff and a numerical instance

Choose any $j$ for which $\theta=(k-1)/(j+k-1)<\eta$, and put

```math
 R=\binom{j+k-1}{k-1},\qquad
 H_*=\frac{1}{256jCR^2},\qquad
 B=\exp\left(\frac{(\ln R)/2+1/(256R^2)}{\eta-\theta}\right).
                                                               \tag{4}
```

If $`H\ge H_*`$, at least a fraction $`2/(5\lceil\ln(3)/H_*\rceil)`$ of the positions have distinct subset sums at every width, including at the original short prime list for a marked collision factor. This is the all-width extraction estimate. [Extraction and transfer to the original list](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

Suppose $`H<H_*`$. Then $r=K$. To see this, use the Gram matrix of the columns with entries $\alpha_i^b/(\sqrt d\max(1,|\alpha_i|)^{jE})$. For $U=jCH$ its diagonal is at least $1-4U$ and each off-diagonal entry has modulus at most $(15/2)\sqrt U+6U$. Since $K\le R$ and $U<1/(256R^2)$, the sum of the off-diagonal moduli in each row is less than $1/2$, whereas the diagonal is larger. Thus the matrix is invertible. [Bounds for the damped Gram matrix](a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#two-possibilities-for-the-same-digit-box)

Writing $s=|A|$, the number of distinct sums satisfies $|(j-1)A|/|jA|\ge j/(j+s-1)$. For a proof, use the lexicographically first multiplicity vector for each sum. Removing any occupied site from such a vector gives a first vector at the previous level. Deleting a uniformly chosen ball from a uniform weak composition of $j$ gives a uniform weak composition of $j-1$, since each possible output has the same total incoming weight. Thus the proportion of first vectors among the compositions at level $j-1$ is at least that at level $j$, as required. It follows that $q/r=q/K\le\theta$. Equation (1) now gives $\ell\le B$ whenever $m_\ell\ge\eta$, uniformly in $A$.

For $k=3$, $C=1$, $\eta=1/2$ take $j=10$. Then $R=66$, $\theta=1/6$ and $`H_*=1/11151360`$. Equation (4) gives $B=66^{3/2}\exp(3/(256\cdot66^2))<537$. In particular a successful trinomial test at any prime at least $537$ already forces $H\ge1/11151360$. The primes below $537$ and their projective coefficient patterns form a fixed finite set. Applying a bound to this finite set proves the universal conclusion only if every remaining input is covered.

## Ways to prove a positive bound without specifying a gcd

* A binary endpoint count can produce the sparse polynomial. On $2d$ consecutive powers in the full quotient, a single fiber of at least $2^{d-1}$ words gives a multiple of the entire reduced polynomial supported on at most $26$ sites. Use the quotient modulo $\ell$ at odd primes and modulo four at two. [From a binary count to a sparse polynomial](a-large-binary-fiber-detects-a-sparse-gcd-at-every-prime.md)
* Different residue degrees can be counted together. If at one prime at least half the local degree comes from unramified places where the residue of $\alpha$ generates a field of size at most $d$, then at least one position per $2{,}000$ can be retained. The estimate counts each qualifying place with its full local degree. [Bound from local residue degrees](a-positive-fraction-from-many-local-residue-degrees.md)
* Different scalars and primes can also be pooled at a single stride. A uniform lower bound on a weighted sum of squared binomial gcd fractions, after subtracting pairs of equal conjugates in characteristic zero, yields a positive fraction. This includes ramified primes and powers whose degree drops. [Discriminant bound for the pooled gcds](adding-small-binomial-gcds-across-scalars-and-primes.md)
