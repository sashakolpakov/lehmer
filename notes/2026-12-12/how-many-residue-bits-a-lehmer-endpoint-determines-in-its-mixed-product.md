# How many residue bits a Lehmer endpoint determines in its mixed product

Let $`x`$ be any conjugate of Lehmer's degree-ten Salem number and let $`g=xy`$ with $`y`$ a conjugate outside the reciprocal pair containing $`x`$. For a uniformly random binary polynomial $`F`$ of width $`m`$, suppose the exact algebraic integer $`F(x)`$ is given. In the reduction of $`\mathbb Z[g]`$ modulo $`2^k`$, this determines exactly ten linear bits of $`F(g)`$ in the limit. The other $`40k-10`$ bits become uniformly distributed on the permitted coset. An odd modulus has trivial shared quotient. This holds in mean total variation, even for moduli growing as $`\exp(c\sqrt m)`$ with sufficiently small $`c>0`$. [The degree and the native binary separation of the mixed product](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md)

## The shared quotient

Put $`L(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. Let $`Q`$ denote the monic degree-forty minimal polynomial of $`g`$. For an integer $`q\ge2`$, set $`R_q=\mathbb Z[T]/(Q,q)`$, $`t=T\bmod (Q,q)`$ and $`I_q=L(t)R_q`$. Equality of two word values at $`x`$ means that their difference is divisible by $`L`$ in $`\mathbb Z[T]`$. Hence $`F(x)`$ determines $`F(t)\bmod I_q`$. The integral polynomial ideals satisfy

```math
                         (Q,L)=(2,L).
```

To check this with integer arithmetic, take the resultant of $`L(X)`$ and $`X^{10}L(T/X)`$ in $`X`$. It factors as $`(T-1)^{10}A(T)Q(T)^2`$, where $`A`$ has the ten squares as roots and $`Q`$ has the forty mixed products as roots. The remainder of $`Q`$ modulo $`L`$ is $`2B`$. Listed in ascending powers of $`T`$, the coefficients of $`B`$ and an inverse $`C`$ modulo $`L`$ are

```text
B = [-26578, -49106, -41601, -8617, 19387, 43151, 63303, 80375, 68240, 31330]
C = [-25, 2, 3, 12, 17, 2, 27, -1, -2, -23]
```

Ordinary division gives $`BC\bmod L=1`$. It follows that $`|R_q/I_q|=\gcd(q,2)^{10}`$ and $`|I_q|=q^{40}/\gcd(q,2)^{10}`$. At even $`q`$ the shared quotient is the ten-dimensional binary vector space $`\mathbb F_2[T]/(\bar L)`$. Its marginal is exactly uniform at every width $`m\ge10`$, since the lowest ten fair bits already represent each element once.

## Why a binary residue factor is forced by reciprocity

For any reciprocal monic separable unit polynomial $`P`$ whose complex roots split into distinct reciprocal pairs, form the integral monic polynomial $`S_P`$ whose roots are all products from distinct pairs. Count each unordered choice of labels once. At characteristic two, every root $`z`$ of $`\bar P`$ of multiplicity $`t_z`$ with $`z^3\ne1`$ occurs in $`\bar S_P`$ with multiplicity at least $`t_z^2`$. Indeed, reciprocity and Frobenius give the two distinct roots $`z^{-1},z^2`$ of $`\bar P`$, each with multiplicity $`t_z`$. Every pairing of their lifts has residue product $`z`$. No such pair of lifts is reciprocal because $`z\ne1`$. This proves the assertion even at ramified primes above two.

Consequently the factor of $`\bar P`$ away from $`T^3-1`$ divides $`\bar S_P`$. Whenever the mixed labels form a single Galois orbit with distinct values, $`S_P`$ is the minimal polynomial of the mixed product and that factor gives a common quotient for the source and mixed readings. For Lehmer's source the reduction factors as

```math
 \bar L=(T^5+T^3+T^2+T+1)(T^5+T^4+T^3+T^2+1).
```

It is coprime to $`T^3-1`$. Thus the ten shared bits at the first dyadic level already follow from Frobenius, and the integer calculation shows that they account for the shared quotient at every precision.

## Conditional mixing

Write $`Z=F(x)`$, $`Y=F(t)`$ and $`U_Z`$ for the uniform measure on the coset of $`I_q`$ specified by $`Z`$. Constants below depend only on $`L,Q`$. There are $`a,b>0`$ such that for every $`m,q`$

```math
 \mathbb E_Z\,d_{\rm TV}(\mathop{\mathrm{Law}}(Y\mid Z),U_Z)
 \le a q^{40}\exp\!\left(-\frac{b m}{\log(2q)}\right).
```

Choose an additive character $`\chi`$ of $`R_q`$ nontrivial on $`I_q`$. Put $`e^{2\pi i u_j}=\chi(t^jL(t))`$, choosing the centered representative $`u_j\in[-1/2,1/2)`$. These phases are multiples of $`1/q`$. Every forty consecutive $`t^jL(t)`$ generate $`I_q`$ additively since $`Q`$ is monic with constant term one. Thus every forty consecutive phases include a nonzero phase.

Fix $`\delta=1/(2\|Q\|_1)`$. Suppose a run of $`N\ge40`$ phases all have absolute value below $`\delta`$. Their centered integer lifts $`b_j=q u_j`$, reindexed from zero, satisfy the exact recurrence with characteristic polynomial $`Q`$ on that window. Indeed the corresponding sum of unscaled phases is integral and has absolute value at most $`1/2`$. Write $`D=40`$. For the distinct roots $`\xi`$ of $`Q`$, invert the first $`D`$ Vandermonde rows to obtain

```math
 b_j=\sum_{Q(\xi)=0} a_\xi\xi^j,\qquad a_\xi=H(\xi)/Q'(\xi).
```

One can take $`H(X)`$ to be the polynomial part of $`Q(X)\sum_{j=0}^{D-1}b_j X^{-j-1}`$, by partial fractions at infinity. The coefficients of $`H`$ are integers of size $`O_Q(q)`$ and $`\deg H<D`$. At least one of the initial $`D`$ phases is nonzero, so $`H\ne0`$. By irreducibility the algebraic integer $`H(\xi)`$ has nonzero integral norm. Fix an expanding conjugate $`\xi_+`$ of $`g`$. Bounding the other $`D-1`$ factors of the norm gives $`|a_{\xi_+}|\ge c_Q q^{-(D-1)}`$. Inverting the same Vandermonde matrix on the final $`D`$ values gives $`|a_{\xi_+}\xi_+^{N-D}|\le C_Qq`$. Therefore $`N\le C'_Q\log(2q)`$.

Divide the word into disjoint blocks of length $`\lceil C'_Q\log(2q)\rceil+12`$. In each block choose a site $`j`$ with $`|u_j|\ge\delta`$ and with the full translated support of $`T^jL`$ in the block. On the nine nonzero coefficients, two bit patterns differ by $`T^jL`$. Either pattern has the same source endpoint as its partner. Reveal the complete block except that when these two patterns occur, record them as an unordered pair. This coarser observation still determines the source endpoint. Conditional on it, each switched pair contributes an independent fair choice whose conditional character expectation has modulus $`|1+e^{2\pi i u_j}|/2\le\cos(\pi\delta)`$. Each pair occurs with probability $`2/2^9`$, independently between blocks. Taking expectations and using conditional Jensen gives

```math
 \mathbb E_Z |\mathbb E(\chi(Y)\mid Z)|
 \le \left(1-\frac{1-\cos(\pi\delta)}{256}\right)^{\lfloor m/(\lceil C'_Q\log(2q)\rceil+12)\rfloor}.
```

Characters trivial on $`I_q`$ have the same conditional expectation under the actual law and $`U_Z`$. Finite Fourier inversion and the triangle inequality over at most $`q^{40}`$ remaining characters prove the estimate. In particular, for all $`2\le q\le\exp(c\sqrt m)`$ and sufficiently small fixed $`c`$, the error is $`O(\exp(-c'\sqrt m))`$. For each fixed $`k`$, continuity of entropy then gives conditional Shannon entropy tending to $`40k-10`$ bits at $`q=2^k`$.

The argument uses a fixed Salem source and its signed minimal polynomial. It does not give an absolute lower bound for growth of the native endpoint as the Salem source varies.

## All moduli for a source with a separated product

More generally, let $`x,g`$ be nontorsion algebraic units. Suppose that some distinct pair of finite binary words agrees at $`x`$ and that every pair of distinct words of equal width separates at $`g`$. Let $`R=\mathbb Z[g]`$ and let $`J`$ be the ideal of $`R`$ generated by $`U(g)`$ over all signed differences $`U`$ with $`U(x)=0`$. Every nonzero return gives a nonzero principal ideal in $`J`$, so its index satisfies

```math
                [R:J]\mid |N_{\mathbb Q(g)/\mathbb Q}U(g)|.
```

The ideal is generated by a finite list of actual signed returns, since $`R`$ is Noetherian. Write $`D=[\mathbb Q(g):\mathbb Q]`$. For every integer $`q\ge2`$, the conditional law of the mixed endpoint in $`R/qR`$ tends to uniform on its forced coset of $`(J+qR)/qR`$, with mean total variation at most

```math
              C_{x,g} q^D \exp\!\left(-c_{x,g}m/\log(2q)\right).
```

Indeed, a character nontrivial on the image of $`J`$ is nontrivial on at least one generator or one of its first $`D`$ translates by powers of $`g`$. Fix that generator for the character. The same recurrence argument applies with the minimal polynomial of $`g`$, which is irreducible and has an expanding root by Kronecker. Its chosen generator has a fixed signed support that supplies the switch. Taking the worst constants over the finite list gives the estimate. All binary differences at equal endpoints belong to $`J`$, so the specified coset is well-defined. The estimate proves that this is the entire persistent congruence restriction. In particular the residual shared quotient has cardinality at most $`[R:J]`$ for every modulus, and is trivial at all prime powers away from this fixed index.

There is a bound in terms of source degree when $`H=\log M(x)\le B<\log2`$ and $`g`$ is a product of two conjugates of $`x`$. Write $`d=[\mathbb Q(x):\mathbb Q]`$. For some width $`w=O_B(d\log(2d))`$ there is a nonzero signed return $`U`$. To see this, at each archimedean conjugate $`x_i`$ every width-$`w`$ evaluation has modulus at most $`w\max(1,|x_i|)^{w-1}`$. Partition each real coordinate into intervals of width $`1/2`$, and each complex coordinate up to conjugation into squares of side $`1/2`$. Two distinct evaluations in the same box would have nonzero integral norm of absolute value below one. The number of occupied boxes is therefore at most $`(Cw)^d e^{(w-1)H}`$, which is below $`2^w`$ for the stated choice of width. Bounding the norm of $`U(g)`$ in the same coordinates and using $`h(g)\le2H/d`$ for absolute logarithmic height yields

```math
  D^{-1}\log [R:J]\le \log w+(w-1)h(g)\le C_B\log(2d).
```

Thus if a prime $`p`$ carries $`r_p`$ independent source-determined residue coordinates in the limiting mixed reading modulo $`p`$, then $`\sum_p r_p\log p\le C_B D\log(2d)`$. Here $`r_p`$ is the dimension of $`R/(J+pR)`$ over $`\mathbb F_p`$ and the sum inequality follows from the invariant factors of the finite abelian group $`R/J`$. The quantitative mixing time in this theorem still depends on the source and the chosen product.
