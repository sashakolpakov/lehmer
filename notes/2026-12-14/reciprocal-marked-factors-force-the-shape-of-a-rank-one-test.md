# Reciprocal marked factors force the shape of a rank-one test

Let $P$ be the monic reciprocal minimal polynomial of a nontorsion algebraic unit and let $d=\deg P$. At an auxiliary prime $\ell$ write $f=\bar P$. Put $F=X^N A/B$ with $N>b\ge\max(\deg A,\deg B)$, where the two polynomials over $\mathbb F_\ell$ have nonzero constant terms. Write $`g=\deg\gcd(f,\mathop{\mathrm{num}}(F-1))`$ using a reduced numerator. Suppose
```math
                    2g-d>2b,\qquad N+b\le C d.                      \tag{1}
```
Take any nonconstant rational function $W$ whose divisor is rationally proportional to the divisor of $F$ on the projective line. In particular this includes every additional test in the rank-one case. Each of the following conditions gives a binomial of span at most $Cd$ detecting all $g$ marked degrees.

* The coprime numerator and denominator of $W$ together have at most three nonzero terms.
* They have at most five in total and $\ell=2$ or $3$.
* They have at most five in total and the coefficients at the two ends of each binomial block agree up to sign.

Thus one selection constant works for all positive gcd denominators in each of these classes, including arbitrary bad primes in the first and third classes. The marked reduction may have any splitting pattern and any multiplicities, and the class requires no observed common root of two tests. The binomial catches more than half the degree by (1), so the same positive selection estimate for two terms, span $Cd$ and detected fraction one half applies in all three cases. [Sparse detection to the fraction retained at each original width](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

For a rational function $H$ put $H^\iota(X)=H(1/X)$. By reciprocity, $F^\iota-1$ also vanishes to total marked multiplicity $g$ at zeros of $f$. At each zero of multiplicity $m$ in $f$, intersect the two vanishing divisors after truncation at $m$. The contribution to the intersection is at least the sum of the two truncated orders minus $m$. Thus the total common degree is at least $2g-d$, and both functions $F,F^\iota$ equal one on this common divisor. The order of vanishing of $FF^\iota-1$ there is at least the common multiplicity. The powers of $X$ cancel in
```math
              F F^\iota-1=(AA^\iota-BB^\iota)/(BB^\iota).
```
The Laurent numerator becomes a polynomial of degree at most $2b$ after multiplying by $X^b$. Condition (1) forces the identity $F F^\iota=1$ over $\mathbb F_\ell(X)$. Reducing the two original blocks can only remove poles at this intermediate step.

Now a nonzero integer power of $W$ is a constant times an integer power of $F$. It follows that $W W^\iota=c$ for some $c\in\mathbb F_\ell^\times$. Remove monomials and write $W=X^t U/V$ with $U(0)V(0)\ne0$ and $U,V$ coprime. The finite nonzero zeros of $U$, counted with multiplicity, are the inverses of the zeros of $V$. Hence $U,V$ have equal degree and are reversed copies up to scalar. Each therefore has the same number of terms. Under the three-term hypothesis both have one term and are constants. Under the five-term hypotheses they have at most two. If $U=u+vX^j$ with $v=\pm u$, its reversal is proportional to $U$. This always holds for two nonzero coefficients in $\mathbb F_2$ or $\mathbb F_3$. Coprimality now also forces both blocks to be constant.

Consequently $W$ is a nonconstant monomial. Divisor proportionality implies that $F$ has zeros and poles only at zero and infinity, and is itself a monomial. Its order at zero is $N$, so $F=c_0 X^N$. The desired test is $c_0 X^N-1$. This proves the conclusions without raising a sparse polynomial to the potentially large gcd denominator. With six total terms at two, nonmonomial reversed cubic blocks $1+X+X^3$ and $1+X^2+X^3$ already occur in a rank-one test at a reciprocal degree-22 factor with denominator three. [A six-term example](when-signed-blocks-force-the-gcd-denominator-to-be-one-or-two.md#all-denominators-when-the-marked-degree-is-twice-a-large-prime)

## A test on self-reciprocal residue factors for larger blocks

Assume (1) and suppose in addition that $f$ divides $`\mathop{\mathrm{num}}(W^e-1)`$ for a known positive integer $e$. This divisibility holds in the common-fiber rank-one setup when the marked reduction divides the first test. Here $W$ can have any fixed total number $k$ of terms. It is regular and nonzero at $X=1$ because $W W^\iota$ is constant. Normalize $S=W/W(1)$, so $S S^\iota=1$. Assume $c^e=1$ for $c=W W^\iota$, as holds if $W^e$ is an integer power of $F$. Put $e=\ell^t e_0$ with $\ell\nmid e_0$.

For an irreducible self-reciprocal residue factor of even degree $2n$, the prime-to-$`\ell`$ order of $S(\xi)$ at one root divides
```math
                      h_n=\gcd(2e_0,\ell^n+1).                       \tag{2}
```
Indeed $\xi^{\ell^n}=\xi^{-1}$, the unique nonidentity involution on its Frobenius orbit. Thus $S(\xi)^{\ell^n+1}=1$. Moreover $W(1)^{2e}=c^e=1$ and $W(\xi)^e=1$. This proves (2). The argument uses only the values at the root so far.

If factors with $h_n\le K$ account, with their multiplicities, for at least $\eta d$ marked degrees, take $`L=\mathop{\mathrm{lcm}}(1,\ldots,K)`$. The numerator of
```math
                      S^{\ell^t L}-1
```
catches all these factors with their full multiplicities. At each indicated root let $\lambda=S(\xi)$. Since $S-\lambda$ differs by a constant factor from $W-W(\xi)$, the local order of $W^e-1$ is $\ell^t$ times that of $S-\lambda$. The local order of $S^{\ell^t L}-1$ is at least this large because $\lambda^L=1$. Writing $S=U_0/V_0$ in reduced form, the numerator has at most $2k^L$ terms, since the $`\ell^t`$th power is Frobenius. Its span is at most $L\ell^t\deg W$. A fixed upper bound on $\ell^t\deg W/d$ suffices for positive selection, with no bound on $e_0$ required.

For example at two, suppose every odd prime $q$ dividing $e$ has $`\mathop{\mathrm{ord}}_q(2)`$ odd. Then none divides $2^n+1$ at any $n$, and all $h_n=1$. The criterion handles every even-degree self-reciprocal factor at once, at every multiplicity and with the original number of terms in $W$. This includes arbitrary products and powers of primes $q\equiv7\pmod8$ by the quadratic-residue criterion. Paired non-self-reciprocal factors and the cases with large orders in (2) require other estimates.

## A binomial directly from a ratio of unequal reflection centers

Let $f$ be the reciprocal reduction of a degree-$`d`$ marked minimal polynomial. Choose any nonzero rational function $W$ over $\mathbb F_\ell$ with
```math
                 W(1/T)=c T^{-h}W(T),\qquad h\ne0.
```
Here $h$ is integral, $c\ne0$, and applying inversion twice shows $c^2=1$. For any $e\ge1$ and $b_0\in\mathbb F_\ell^\times$ put $`g=\deg\gcd(f,\mathop{\mathrm{num}}(W^e-b_0))`$ after reduction of the fraction. Then
```math
    \deg\gcd(f,\mathop{\mathrm{num}}(T^{he}-c^e))\ \ge\ 2g-d .          \tag{3}
```
Indeed the marked divisors of $W^e-b_0$ and $(W^\iota)^e-b_0$ overlap to degree at least $2g-d$, with the full local multiplicities, by the same intersection argument as above. On their intersection $W$ and $T$ are units. Dividing the two congruences gives $T^{he}=c^e$. At a negative exponent one clears the invertible monomial. If $g\ge\eta d$ for fixed $\eta>1/2$ and $|h|e\le Cd$, (3) gives a positive fraction at every marked width from a single binomial. This holds at any rank, with any number of terms and without any restriction on the width of $W$. If $W$ is a ratio of two signed palindromes, the difference of their doubled reflection centers is exactly $h$. Either palindrome may be dense.

### The original prime input at every eligible multiplier

At the original prime $p$, set $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor\ge6$ and take any multiplier $x$ with order at least $\lceil\log_2p\rceil$. Write $D$ for the greatest number of original dissociated sites. Suppose $W=U/V$ over $\mathbb Q$ satisfies the same reflection identity with $h\ne0$ and $c=\pm1$. Remove common factors, use integral blocks, and put $E=\max(\deg U,\deg V)$ and $`J=\max(\|U\|_1,\|V\|_1)`$. Take $s$ to be the exact order of the defined nonzero $W(x)$. For every $j\mid s$ put $`L_j=\|\Phi_j\|_1`$ and $u_j=(s/j)\varphi(j)$. Then
```math
  \frac Da\ge\min\left(\frac1{10},\,
     \max_{j\mid s}\frac{\ln p}{a\ln L_j+u_j(a\ln J+12E\ln 2)}\right).   \tag{4}
```
If the order budget (2) in the linked note holds, every irreducible factor marked at a binary collision must be nonreciprocal. In particular one can retain at least $a/10$ positions. [Norm budget and cyclotomic tests](when-the-order-of-a-rational-function-of-the-multiplier-forces-full-dissociation.md)

To prove this, any reciprocal marked nontorsion unit $\alpha$ admits the involution of its field taking $\alpha$ to $\alpha^{-1}$. Were $W(\alpha)$ a root of unity, both it and its image under this involution would be roots of unity. Their ratio would make $c\alpha^{-h}$ a root of unity, contradicting $h\ne0$. Coprimality of the blocks excludes a common zero. Hence the nonzero resultant estimate (4) in the linked note holds at every reciprocal marked factor. Using $d\le D$ and $H\le12(\ln2)D/a$ for $D<a/2$ proves the second alternative of (4). For a nonreciprocal marked unit, Smyth's bound gives $H\ge\ln\theta$ at the plastic number $\theta$, with $\theta^4>3$. The all-width extraction estimate $2a/(5\lceil\ln3/H\rceil)$ therefore gives $a/10$. The collision-free case already retains all sites. [Smyth's nonreciprocal bound](https://www.research.ed.ac.uk/files/1874954/Smyth240707.pdf#page=8) · [All-width extraction and transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

For any binary palindrome on the original $a$ sites with $t$ occupied positions and nonzero reflection center, one has $J=t$ and $E\le a-1$. In particular the single inequality
```math
  s\big(a\ln t+12(a-1)\ln 2\big)\le 10\ln p-a\ln 2
```
guarantees one site in ten, even for $t$ of order $a$. Choosing $j=s$ in (4) gives the variant with $\varphi(s)$ in the degree cost. The earlier result for palindromic sums uses width $\lceil\log_2p\rceil$ on a density-one set of primes and reaches polynomial order thresholds there. Here the fraction concerns the original double-logarithmic width at every eligible prime input. [Palindromic sums at logarithmic width](../2026-12-13/when-one-palindromic-subset-sum-of-small-order-forces-binary-growth.md)
