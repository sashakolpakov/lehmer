# The sharp weighted mask density at a small Salem number

Fix $K>1$ and put $A=1+1/K$. At a nontorsion algebraic unit $\alpha$, let $b_K(\alpha)$ be the limiting maximum density of positions among consecutive powers on which every binary endpoint has total weight at most one. A representation with $t$ sites contributes $K^{-t}$, including weight one for the empty word. For **any** expanding conjugate of modulus $e^h$, uniformly in its angle and the degree as $h\downarrow0$,
```math
 b_K(\alpha)\ \ge\ \frac{h}{\ln A}
   \left(1-O_K\!\left(\frac{\ln\ln(1/h)}{\ln(1/h)}\right)\right).          \tag{1}
```
There is a periodic mask of at least the stated density. For a Salem number $\beta$ the lattice upper bound is $b_K(\beta)\le\ln\beta/\ln A$. Consequently, along any Salem numbers tending to one,
```math
                   b_K(\beta)\ \sim\ \frac{\ln\beta}{\ln(1+1/K)}.            \tag{2}
```
The same conclusion with the total log Mahler measure in the numerator holds when one expanding place has log modulus asymptotic to that total. At $K=2$, (2) replaces the gap between the lower denominator $\ln((1+\sqrt5)/2)$ and the upper denominator $\ln(3/2)$ by one leading constant. A fixed-width mask passing the full weighted test also passes the test with the empty word omitted. At the short prime prefixes, as the prime tends to infinity through large-order split reductions of each fixed Salem unit first, the attainable density tends to this same $b_K$. Equation (2) describes the decay if arbitrarily small Salem measures occur. Their existence remains open. [Definition and density for exponentially bounded multiplicity](the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md) · [Every-prime prefix and the earlier two-sided bounds](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## Finite integer weights at the required exponential scale

For every sufficiently large $m$ there exist distinct positive integer weights $w_1,\ldots,w_m$ in $[B,2B)$ with $B=O_K(m A^m)$ such that their full weighted fibers all have mass at most one. The total span of the integer subset sums is at most $2mB$. The scale is forced up to a polynomial factor since the total mass is $A^m$.

Choose a prime $A^m\le P\le 3A^m$ by Bertrand's postulate, and draw independent scalars $u_1,\ldots,u_m$ uniformly from $\mathbb F_P$. At cardinality $t$ the number of possible inputs is $N_t=\binom mt$. The binomial distribution with parameter $1/(K+1)$ gives
```math
       N_t/(K^t A^m)\ \le\ C_K/\sqrt m
```
uniformly in $t$, by its adjacent-term ratio and Stirling's formula at its mode.

We claim that, with probability tending to one, every fiber at every cardinality has at most $K^t$ words. Put $k=\lceil C m/\ln m\rceil$ with $C>2\ln A$, and take $T=\lceil(k+2)\max(1,\ln2/\ln K)\rceil$. For $1\le t\le T$ the probability of any pair collision within one layer is at most $\sum_{t\le T}N_t^2/P=o(1)$. Distinct binary words have a nonzero difference vector over $\mathbb F_P$, and the binomial sum at $T=O_K(m/\ln m)$ has logarithm $o(m)$. In particular the $u_i$ are distinct on the retained event.

For $t>T$, suppose $R>K^t$ words in one layer have a common reading. For any affine subspace of dimension $s$ over $\mathbb F_P$, projection onto some $s$ coordinates is injective there. At most $2^s$ binary words belong to it. Thus at least $(R/2)^k$ ordered $k$-tuples in the fiber are affinely independent, by choosing each new word outside the affine span of the preceding choices. Here $K^t>2^k$. Each fixed affinely independent tuple has equal readings with probability $P^{-(k-1)}$, since $k-1$ independent linear equations on the random scalar vector must hold. The expected total number of such tuples with equal readings is at most $N_t^k/P^{k-1}$. Hence the probability of a violating fiber anywhere in that layer is at most
```math
       P\left(\frac{2N_t}{P K^t}\right)^k
       \le 3A^m(2C_K/\sqrt m)^k
       =\exp\!\big((\ln A-C/2+o(1))m\big).
```
The union over all $t>T$ still has probability tending to zero.

Choose a successful scalar vector, use representatives $0\le u_i<P$, take $B=mP$ and put $w_i=B+u_i$. The ranges of integer sums at different cardinalities are disjoint, because $m(P-1)<B$. At a fixed cardinality $t$, equality of integer sums implies equality of the scalar readings, so at most $K^t$ words contribute. Their combined weight is at most one. The zero endpoint consists of the empty word alone. This verifies the claim simultaneously for all endpoints.

## Realizing the integer fiber bound on original exponent sites

Write the chosen conjugate as $z=e^{h+2\pi i\vartheta}$. For $h$ sufficiently small there is an integer $1\le s\le\lceil h^{-1/2}\rceil$ with $`\|s\vartheta\|\le\sqrt h`$, by the elementary pigeonhole proof of Dirichlet approximation. Then $|z^s-1|\le C_0\sqrt h$ with an absolute constant $C_0$. Let $T$ be the smallest nonnegative multiple of $s$ with $|z^T|\ge3$. We have $3\le|z^T|\le4$. Project complex numbers onto the direction of $z^T$ using the real linear map $`\pi(v)=\mathop{\mathrm{Re}}(v\overline{z^T}/|z^T|)`$. On the sequence $1,z^s,\ldots,z^T$ this projection starts at most one, ends at least three and moves by at most $4C_0\sqrt h$ in each step. Monotonicity is unnecessary: the first crossing of each level in $[1,2]$ is within this error of that level.

For each $i$ choose such a crossing exponent $e_i$ for level $w_i/B$. Then
```math
          |B\pi(z^{e_i})-w_i|\le 4C_0B\sqrt h,\qquad |z^{e_i}|\le4.
```
Assume $4 C_0 m B\sqrt h<1/4$. Distinct levels lead to distinct exponents, because the levels are at least $1/B$ apart. For any subset of the chosen exponents, its scaled projected reading differs from the corresponding integer sum by less than $1/4$.

Put $G=\lceil\ln(1+32mB)/h\rceil$. Then $e_i\le T<G$. Use the exponent pattern $`\{jG+e_i:1\le i\le m\}`$ in every block $j\ge0$. Suppose finitely many blocks contribute to one fixed complex endpoint, and let $j$ be the last available block. Divide all terms by $z^{jG}$ before projecting and multiplying by $B$. The absolute value of any earlier contribution at this scale is at most
```math
        4mB\sum_{l\ge1}e^{-hGl}=\frac{4mB}{e^{hG}-1}\le\frac18.
```
Thus every possible integer sum of the current block lies within $1/4+1/8$ of the same real number, the scaled projection of the target. At most one integer sum is possible. The total of the weights of the current-block choices with this integer sum is at most one by the finite construction. For each such choice the remaining choices have a prescribed earlier endpoint and total weight at most one by induction on the block count. Multiplicativity of the weights proves the full bound at every target at every depth. Restricting to a submask preserves the bound. If the powers are evaluated at a conjugate, equality of algebraic readings implies equality of the complex readings used above. Translating any finite pattern by a whole number of periods changes its endpoint by a common nonzero scalar, so the periodic mask works on the full integer line.

The mask has density $m/G$. Choose $m=\lfloor\ln(1/h)/(4\ln A)\rfloor$. Then $B=O_K(m A^m)$ gives $mB\sqrt h=O_K(m^2 h^{1/4})$, fulfilling the error requirement. From $hG\le m\ln A+O_K(\ln m)+h$ the density is at least the right side of (1).

For the upper bound, a mask of size $v$ carries total weight $A^v$. At most one unit of weight per endpoint implies at least $A^v$ endpoints. In the Minkowski embedding of a degree-$`d`$ algebraic unit all binary endpoints of width $n$ lie in a box containing $O_\alpha((n+1)^d M(\alpha)^n)$ lattice points. Consequently $b_K(\alpha)\le\ln M(\alpha)/\ln A$. For Salem numbers $M(\beta)=\beta$, giving (2).
