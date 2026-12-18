# Positive binary growth from sparse returns at several prime strides

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Let $`Y_n(x)`$ be the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. The span of a nonzero integer polynomial is the difference between its largest and smallest occupied exponents. Put

~~~math
 K(n)=12\left(\frac{\ln(32n)}{\ln\ln(32n)}\right)^3.
~~~

Call an odd prime stride $`k\ge K(n)`$ admissible if some nonzero integer polynomial $`F_k`$ satisfies

~~~math
 F_k(x^k)=0\pmod p,\qquad
 \|F_k\|_1\le16,\qquad k\,\mathop{\mathrm{span}}(F_k)\le32n .
~~~

Here $`\|\cdot\|_1`$ sums the absolute coefficients. Thus a signed return with at most sixteen terms is allowed. Its positions on the original power list can extend to $`32n`$ after a common translation.

**Theorem.** At every such prime choose any finite nonempty set of distinct admissible strides and let $`b`$ be their product. The bound $`Y_n(x)>\exp(n/55)`$ holds if either condition below is satisfied.

* $`b\ge n/316`$.
* $`\mathop{\mathrm{ord}}_p(x^b)\le73n`$.

For example, two distinct admissible primes at least $`\sqrt{n/316}`$ suffice regardless of the order of either powered multiplier. A single admissible $`k`$ suffices when $`\mathop{\mathrm{ord}}_p(x^k)\le73n`$. The common stride cutoff can also be replaced, separately for each witnessed return, by the local cutoff below.

## Lifting every return to one algebraic unit

Suppose $`Y_n(x)\le\exp(n/55)`$. The fixed-scale inverse estimate supplies a nontorsion algebraic unit $`\alpha`$, reducing to $`x`$ under a homomorphism from $`\mathbb Z[\alpha]`$ to $`\mathbb F_p`$. Its monic minimal polynomial $`P`$ is reciprocal. Its degree $`d`$ and logarithmic Mahler measure $`H=\ln M(P)`$ satisfy $`d<n/316`$ and $`H<3/160`$. The same estimate gives $`n>2\,600\,000`$, so $`\ln p>(n-1)\ln2>0.693n`$. [All-prime inverse constants and finite width bound](ordinary-binary-subset-growth-through-2600000-positions.md#the-explicit-prime-range) · [Reciprocity](cross-ratios-of-four-signed-powers-at-a-slow-prime-multiplier.md#the-integral-polynomial-and-its-norm)

Remove the initial monomial from each $`F_k`$, preserving its return and one-norm. If $`F_k(\alpha^k)`$ is nonzero, its absolute norm is a positive integer divisible by $`p`$. Indeed, multiplication by this element on $`\mathbb Z[\alpha]`$ induces the zero map on the quotient given by evaluation at $`x`$ modulo $`p`$. On the other hand its logarithm is at most

~~~math
 d\ln16 + k(\deg F_k)H
 < \left(\frac{\ln16}{316}+\frac{32\cdot3}{160}\right)n
 <0.609n .
~~~

The bound follows by evaluating at every complex conjugate of $`\alpha`$. Thus $`F_k(\alpha^k)=0`$ for every tested $`k`$, with the same $`\alpha`$ for all of them.

## Why the product of the strides divides the degree

Fix one tested $`k`$. Write $`\beta=\alpha^k`$, $`L=\mathbb Q(\beta)`$, and $`e=[L:\mathbb Q]\le\deg F_k\le32n/k`$. Its logarithmic measure is at most $`\ln16`$, by multiplicativity of Mahler measure, integrality of the complementary factor of $`F_k`$, and $`M(F_k)\le\|F_k\|_1`$. If $`\beta=\gamma^k`$ with $`\gamma\in L`$, then $`\mathbb Q(\gamma)=L`$. Both $`\gamma`$ and its inverse are integral. Hence $`\gamma`$ is a nontorsion unit of degree $`e\ge2`$ and logarithmic measure at most $`(\ln16)/k`$.

Voutier's estimates give $`\ln M(\gamma)>2/(\ln(3e))^3`$ and $`\ln M(\gamma)>\tfrac14(\ln\ln e/\ln e)^3`$. For $`2\le e<16`$ the first gives a logarithmic measure greater than $`2/(\ln45)^3`$, whereas $`K(n)\ge12\exp(3)`$ gives $`(\ln16)/k<0.012`$. For $`e\ge16`$ the function $`\ln\ln u/\ln u`$ decreases on $`[16,\infty)`$. The second bound at $`32n`$ exceeds $`(\ln16)/K(n)`$, since $`4\ln16<12`$. Both cases rule out $`\gamma`$. Alternatively the first bound alone rules it out at any odd prime stride satisfying the local test

~~~math
 k\ \ge\ \frac{\ln\|F_k\|_1}{2}\bigl(\ln(3D_k)\bigr)^3,
 \qquad D_k=\max(2,\mathop{\mathrm{span}}(F_k)).
~~~

Here $`\ln M(\beta)\le\ln\|F_k\|_1`$ in the preceding argument. [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

It follows that $`[L(\alpha):L]=k`$. Indeed, if this degree were $`a<k`$, taking the relative norm would give $`N_{L(\alpha)/L}(\alpha)^k=\beta^a`$. Since $`k`$ is prime, Bézout's identity for $`a,k`$ would make $`\beta`$ a $`k`$th power in $`L`$. The minimal polynomial $`Q_k`$ of $`\beta`$ now satisfies $`P(T)=Q_k(T^k)`$, by equality of degrees and the common root $`\alpha`$. Every occupied exponent of $`P`$ is therefore divisible by each chosen prime, hence by $`b`$. In particular $`b\mid d<n/316`$, proving the first assertion.

## The order after taking all the strides

Write $`P(T)=Q(T^b)`$. The polynomial $`Q`$ is the monic irreducible reciprocal polynomial of $`\alpha^b`$, has degree $`e_b=d/b`$, and has log Mahler measure $`H`$ by the root product for $`Q(T^b)`$. Set $`y=x^b`$ and $`R=\mathop{\mathrm{ord}}_p(y)`$. The nonzero absolute resultant of $`Q`$ with $`T^R-1`$ satisfies

~~~math
 \ln|\mathop{\mathrm{Res}}(Q,T^R-1)|\le e_b\ln2+RH .
~~~

It is nonzero since $`\alpha^b`$ is nontorsion. It is divisible by $`p`$ since the two polynomials share $`y`$ modulo $`p`$. If $`R\le2`$, the upper bound is at most $`(n/316)\ln2+2(3/160)<\ln p`$, an impossibility. For $`R>2`$ they share the two distinct roots $`y,y^{-1}`$ by reciprocity. Modulo $`p`$ the cokernel of multiplication by $`T^R-1`$ on $`\mathbb Z[T]/Q`$ maps onto both evaluation coordinates together, by interpolation at the two roots. Two Smith factors are divisible by $`p`$. Consequently $`R\le73n`$ would imply

~~~math
 2\ln p \le e_b\ln2+RH
 < \left(\frac{\ln2}{316}+\frac{73\cdot3}{160}\right)n
 < 1.372n <2\ln p .
~~~

This proves the second assertion, including when the order falls below the cutoff only after combining strides. [Two-root order resultant](the-exact-subset-sum-exponent-as-the-order-cutoff-varies.md#an-unconditional-positive-exponent-on-an-interval-of-orders)

## Composite strides

Allow any positive integer stride $`k`$ with a return obeying the same one-norm and span bounds. For a finite nonempty collection of pairwise coprime such strides, one has the additional all-prime implication

~~~math
 \prod_k \frac{k}{K(n)}\ \ge\ \frac n{316}
      \quad\Longrightarrow\quad Y_n(x)>e^{n/55}.
~~~

For example, at large $`n`$ one may take a power of two and a power of three each between $`\sqrt n(\ln n)^4`$ and $`3\sqrt n(\ln n)^4`$, provided both strides carry the specified returns. Their product after division by $`K(n)^2`$ exceeds $`n/316`$.

To prove this, suppose again that $`Y_n(x)\le e^{n/55}`$. The norm argument still gives $`F_k(\alpha^k)=0`$ and $`H_k=\ln M(\alpha^k)\le\ln16`$ for each witnessed stride. Here the measure of an algebraic number is that of its minimal polynomial. On the set of conjugates of $`\alpha`$, every fiber of the $`j`$th power map has size $`a_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]`$ by Galois transitivity. Multiplying over the conjugates gives $`a_j H_j=jH`$, where $`H_j=\ln M(\alpha^j)`$. The same Voutier bounds used above give $`H>(\ln16)/K(n)`$, since $`2\le d<32n`$. Thus $`a_k>k/K(n)`$. For coprime $`u,v`$, the $`a_u`$ members of one $`u`$th-power fiber belong to distinct $`v`$th-power fibers, since a ratio whose $`u`$th and $`v`$th powers are both one is one. All those $`v`$th-power fibers lie inside the same $`uv`$th-power fiber. Hence $`a_{uv}\ge a_u a_v`$. Iteration gives $`\prod_k (k/K(n))<a_{\prod k}\le d<n/316`$.

There is also an exact divisibility test allowing overlapping strides and repeated prime factors. For each witnessed $`k`$ let $`m_k`$ be its largest divisor all of whose prime factors are at least $`K(n)`$, and take $`b=\mathop{\mathrm{lcm}}_k m_k`$. Both original criteria, $`b\ge n/316`$ and $`\mathop{\mathrm{ord}}_p(x^b)\le73n`$, apply with this $`b`$. Indeed, for every $`j\mid m_k`$ the polynomial $`F_k(T^{k/j})`$ vanishes at $`\alpha^j`$ and has one-norm at most sixteen. Its root $`\alpha^j`$ therefore has log measure at most $`\ln16`$ and degree at most $`d<32n`$. Start at $`j=m_k`$ and successively divide $`j`$ by a prime $`\ell\mid j`$ until reaching one. At each step the Voutier and relative-norm arguments above give

~~~math
 [\mathbb Q(\alpha^{j/\ell}):\mathbb Q(\alpha^j)]=\ell .
~~~

Multiplying all steps gives $`a_{m_k}=m_k`$, including every prime factor with its full multiplicity. Thus $`P(T)`$ is a polynomial in $`T^{m_k}`$ for every $`k`$, hence in $`T^b`$. The degree bound and the two-root resultant apply as before.

The earlier exponent-gcd test uses near-injectivity of short powered words on a density-one set of primes. Here bounded coefficient weight allows integral norms to lift individual returns at every prime, including when a tested stride divides $`p-1`$. Multipliers without enough such returns and with large remaining order are still outside these growth criteria. [Earlier exponent-gcd test](../2026-12-16/how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md)
