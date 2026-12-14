# A uniform fraction from a sparse polynomial modulo any prime

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, let $d=\deg P$, and put $H=\ln M(P)$. Fix $k\ge2$, $C\ge1$ and $0<\eta\le1$. Suppose that at **some** auxiliary prime $\ell$ there is a nonzero polynomial $S$ over $\mathbb F_\ell$ with at most $k$ nonzero terms, exponent span at most $Cd$, and

```math
                  \deg\gcd(\bar P,S)\ge\eta d.                     \tag{1}
```

Then $H$ has a positive lower bound depending only on $k,C,\eta$. At every width a positive fraction of the powers of $\alpha$ have distinct subset sums. At the original prime input the same fraction of its original positions can be retained whenever $P$ is a marked collision factor. The prime $\ell$, its coefficients, the powers in $S$, the irreducible factors in the gcd and their multiplicities may all vary with $d$. In particular no list of scalar return times or residue orders is needed. [Transfer on the original positions and the extraction bound (2)](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

For example a trinomial of span at most $d$ sharing just half the degree gives

```math
                  H\ge 1/464762830848 .
```

This applies also when every scalar gcd in every fixed linear range has vanishing relative degree. Signed seven-term collisions of unbounded degree exhibit exactly that combination, with a trinomial at the prime two. [Boyd's signed family and the bounds on both kinds of gcd](a-trinomial-detects-boyds-seven-term-collisions-at-every-degree.md)

## Finite constants

Choose a positive integer $t$, put $b=\lfloor t\eta/2\rfloor$, and take

```math
 L=\left\lceil\frac{2(k-1)t^2}{b}\right\rceil,\qquad
 R=\binom{L+k-1}{k-1}.
```

Choose $t$ large enough that $b\ge1$ and $(t\eta-b)\ln2\ge 1+\ln R$. This is possible since $L=O_{k,\eta}(t)$ and $\ln R=O_k(\ln t)$ for fixed $\eta,k$. The bounds proved below are

```math
 H\ge \frac{1}{256LCR},\qquad
 \frac{D_a}{a}\ge\frac{2}{5\lceil256LCR\ln3\rceil}.                \tag{2}
```

Here $D_a$ is the largest number of dissociated positions at width $a$. The second inequality follows by taking the amplification parameter $\lceil\ln3/H\rceil$ in the linked extraction estimate. For $k=3$, $\eta=1/2$, take $t=96$, $b=24$, $L=1536$ and $R=1181953$. In particular more than one part in $1.3$ trillion of the positions is guaranteed at $C=1$.

## From modular nullity to divisibility of a norm

Remove the initial monomial of $S$, which is permitted since $P(0)$ is a unit. Lift its nonzero coefficients to integers and write $A$ for its support, containing zero. Let $\alpha_1,\ldots,\alpha_d$ be the roots of $P$ in a splitting field at $\ell$, and use $v(\ell)=1$. Then

```math
       \sum_{i=1}^d\min(1,v(S(\alpha_i)))\ \ge\ \deg\gcd(\bar P,\bar S).
                                                                  \tag{3}
```

Indeed multiplication by $S$ in the integral power basis has a matrix $W$ whose nullity modulo $\ell$ equals the gcd degree $g$. An invertible row operation over $\mathbb Z_\ell$ makes at least $g$ rows of $\ell ZI-W$ divisible by $\ell$ coefficientwise, where $Z$ is indeterminate. Thus every coefficient of its determinant has valuation at least $g$. The minimum coefficient valuation of a product is the sum of those of the factors, by reduction of the normalized polynomials over the residue field. Apply this to the factors $\ell Z-S(\alpha_i)$ of the determinant to get (3). This argument allows arbitrary ramification and arbitrary index of the power basis in the maximal order.

## A lattice on sums of exponents

Write $jA$ for the set of sums of $j$ members of $A$, using repetitions, $K_j=|jA|$, and $V_j$ for the free abelian group of polynomials supported in $jA$. Use $`0A=\{0\}`$. Consider the lattice

```math
              \Lambda=\ell^t V_L+ S^t V_{L-t}\ \subseteq V_L.
```

Multiplication by $\bar S^t$ is injective on polynomials over $\mathbb F_\ell$. Its matrix on the indicated supports has a maximal minor prime to $\ell$. Hence its reduction modulo $\ell^t$ also has an injective projection onto $K_{L-t}$ coordinates. Writing $K=K_L$, we have

```math
 [V_L:\Lambda]\le \ell^{t(K-K_{L-t})}\le B^{K/2},\qquad B=\ell^b.  \tag{4}
```

For the second estimate, represent each element of $LA$ by its lexicographically first vector of multiplicities of total $L$. Every subvector of such a representative is also first at its own total. Otherwise replacing it by an earlier representation gives an earlier vector for the original sum. Take a uniform weak composition of $L$ into $s=|A|$ parts and remove one uniformly chosen ball. The resulting composition of $L-1$ is uniform, since the incoming weights for each vector sum to $(L-1+s)/L$ before dividing by the number of compositions of $L$. Iterating gives

```math
 \frac{K_{L-t}}{K}\ge
 \frac{\binom{L-t+s-1}{s-1}}{\binom{L+s-1}{s-1}}
 =\prod_{j=1}^{s-1}\left(1-\frac{t}{L+j}\right)
 \ge 1-\frac{(k-1)t}{L+1}.
```

The choice of $L$ yields (4), and $K\le R$.

## Two possibilities for the same digit box

Use all polynomials supported in $LA$ with coefficients in $`\{0,\ldots,B-1\}`$. If two in the same coset of $\Lambda$ have different values at $\alpha$, let $Q$ be their difference. Every root of $P$ is integral at $\ell$. From $Q\in\Lambda$ we get $v(Q(\alpha_i))\ge t\min(1,v(S(\alpha_i)))$ at each root. By (1) and (3) the logarithm of the nonzero absolute norm of $Q(\alpha)$ is at least $t\eta d\ln\ell$. The sum of the absolute coefficients of $Q$ is at most $BK$, and its degree is at most $LCd$. Comparison at the complex embeddings now gives

```math
          LC H\ge(t\eta-b)\ln\ell-\ln K\ge1 .                        \tag{5}
```

If every coset meeting the digit box gives only one value at $\alpha$, there are at most $B^{K/2}$ different values by (4). If the powers indexed by $LA$ span a rational vector space of dimension $r$, varying the digits on a basis gives at least $B^r$ values. Therefore $r\le K/2$.

Here that rank loss already forces $H\ge 1/(256LCK)$. Put $E=L\max A$, $U=LCH$, and for $j\in LA$ take the column with entries $\sigma(\alpha)^j/(\sqrt d\max(1,|\sigma(\alpha)|)^E)$ over all complex embeddings. The rank of their Gram matrix equals $r$ by the embedding isomorphism for the number field. The diagonal entries are between $1-4U$ and $1$. Each off-diagonal entry has modulus at most $(15/2)\sqrt U+6U$. Indeed removing the damping and projecting to the unit circle costs at most $2E$ times the mean absolute logarithmic radius, which is $2H/d$. The resulting mean phase at each nonzero frequency of magnitude at most $E$ is bounded by $(15/2)\sqrt U+2U$. [Angular coefficient estimate, including degree drops under powering](../../research/lehmer-mahler-measure/primitive-lattices-from-five-short-powers-of-a-small-mahler-unit.md)

If $U<1/(256K)$, the squared trace divided by the sum of squares of the Gram eigenvalues gives

```math
 r\ \ge\ \frac{K(1-4U)^2}{1+(K-1)((15/2)\sqrt U+6U)^2}> K/2 .
```

For the strict inequality the numerator factor is at least $(63/64)^2$ and the denominator is less than $1+8^2/256$. This contradicts $r\le K/2$ and proves (2). The auxiliary digits in (4) do not change the binary selections in the conclusion.

## The first possible span and extension to an integral basis

Write $w$ for the span of $S$. Taking $C=\max(1,w/d)$ in (2) shows that, once $H<1/(256LR)$, every test (1) must have span at least $d/(256LRH)$. This applies separately at every auxiliary prime, including primes chosen after seeing $P$.

There is also a consequence inside the maximal order $O_{\mathbb Q(\alpha)}$. Use $L,R$ from (2) at $\eta=1$. If $H<1/(256LCR)$, **any $k$ distinct powers in an interval of span $Cd$ extend to an integral basis of the maximal order**. To prove this, a failure of independence over the rationals gives a primitive integer relation, and a failure of saturation for independent powers gives an integer combination with some coefficient prime to $\ell$ lying in $\ell O_{\mathbb Q(\alpha)}$ for a prime $\ell$. In the first case the zero combination also lies in this ideal for every prime, with some coefficient prime to that prime. Translate the exponents by the least one, which multiplies their values by a unit. Choose an integral lift of the nonzero reduction of the combination, supported on the surviving coefficient sites. Its value still belongs to $\ell O_{\mathbb Q(\alpha)}$, so all $d$ local valuations are at least one. The proof from (3) onward uses exactly this sum of truncated valuations, and gives the contradiction $H\ge1/(256LCR)$. A saturated independent list in a free abelian group extends to a basis. [Previous integral-basis bound for five powers](../../research/lehmer-mahler-measure/primitive-lattices-from-five-short-powers-of-a-small-mahler-unit.md)

## How many terms would a vanishing retained fraction require?

At fixed $C,\eta$, allow $k$ to grow. For any fixed $B_0>2/(\eta\ln2)$ take $t=\lceil B_0 k\ln(k+2)\rceil$. Then $L=O_\eta(kt)$, and $\ln R\le(k-1)\ln(e(L+k-1)/(k-1))\le(1+o(1))k\ln k$. The condition on $t$ holds eventually. Thus every modulus and every polynomial satisfying (1) obey

```math
              \ln(1/H)\le(1+o(1))\,k\ln k
```

as $k\to\infty$. In particular if $H\to0$, the minimum number of terms required for (1), **even allowing the choice of auxiliary prime and coefficients**, is at least $(1-o(1))\ln(1/H)/\ln\ln(1/H)$. A vanishing retained fraction forces $H\to0$ by the binary extraction inequality. A degree-independent bound on this number for every possible slow collision factor would prove the positive-fraction conjecture. Such a bound is unproved.
