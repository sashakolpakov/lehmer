# The golden and plastic minima of finite binary support

For a nontorsion algebraic unit $`x`$ write $`A_n(x)=\{\sum_{j=0}^{n-1}\epsilon_jx^j:\epsilon_j\in\{0,1\}\}`$. Let $`b_n`$ be the minimum of its cardinality over all such units of arbitrary degree. Let $`\varphi>1`$ solve $`T^2-T-1=0`$, and let $`\rho>1`$ solve $`T^3-T-1=0`$. The exact minima satisfy

```math
 b_n=
 \begin{cases}
 |A_n(\varphi)|,&3\le n\le8,
 \\ |A_n(\rho)|,&9\le n\le30.
 \end{cases}                                                            \tag{1}
```

At each indicated width the unit attaining equality is unique up to algebraic conjugacy, sign and inversion. In particular $`b_8=88`$, $`b_9=134`$, $`b_{18}=2864`$ and $`b_{30}=99{,}974`$. At width 21 every unit outside the plastic class has at least 18,202 sums, while the plastic class has only 7,161. The same minima hold among high-order elements of sufficiently large prime fields when the prime is allowed to vary. At every sufficiently large prime any high-order element attaining equality is a reduction of the corresponding algebraic unit. [Finite partition transfer](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier) · [Exact integer certificate](verify_finite_binary_support_minima.py)

## Bounding the degree by counting independent subsets

Let $`d=[\mathbb Q(x):\mathbb Q]`$ and $`n=qd+t`$, $`0\le t<d`$. Every consecutive block of $`d`$ powers forms a rational basis. Thus a subspace of dimension $`i`$ contains at most $`h_i=qi+\min(i,t)`$ of the $`n`$ powers. Set $`h_1=1`$ since a rational power $`x^k`$ would be a rational unit and would make $`x`$ torsion. Greedy extension of an ordered independent subset gives

```math
 |A_n(x)|\ \ge\ 1+\sum_{j=1}^{\min(n,d)}
     \left\lceil\frac{1}{j!}\prod_{i=0}^{j-1}(n-h_i)\right\rceil.       \tag{2}
```

Indeed the number of independent sublists is a lower bound for the number of subset sums. Delete a nonzero vector and partition the existing sums into lines parallel to that vector. Adding it contributes at least one new point on every occupied line. The projected list counts those lines and its independent sublists are precisely the independent sublists containing the deleted vector after that vector is restored. Induction proves the claim, dropping zero vectors wherever they occur. For $`d\ge n`$ the support is $`2^n`$. Comparing (2) against the two proposed examples eliminates every degree above six for all the widths in (1).

## An exhaustive integer certificate in degrees two through six

A competing unit has a binary collision, so a nonzero signed polynomial with leading and constant coefficient equal to a sign vanishes there. Every conjugate of the unit has modulus strictly between $`1/2`$ and $`2`$ by leading-term dominance and reversal. For every $`k\ge1`$ the absolute trace of the $`k`$th power and of the inverse $`k`$th power are both at most $`d(2^k+2^{-k})/2`$. To see this, bound $`e^{ku}`$ on $`[-\ln2,\ln2]`$ by the line through its two endpoint values. The logarithms of all conjugate moduli sum to zero, so the affine terms cancel.

Newton's identities constrain the first $`\lfloor d/2\rfloor`$ coefficients of the monic polynomial. Apply them also to the normalized reciprocal. These two prefixes and the constant coefficient $`\pm1`$ exhaust every coefficient. Keep one representative under sign change and inversion. Both preserve cardinality by complementing the odd digits and by reversing all digits, respectively. Impose the trace bounds through $`k=10`$ in both directions and remove all polynomials divisible by a cyclotomic factor of degree at most $`d`$. Such factors have order at most $`2d^2`$, by $`\phi(v)^2\ge v/2`$ using the prime-power formula. The counts by degree $`2,3,4,5,6`$ are $`1,4,67,431,6489`$. Reducible survivors may be included in the calculation.

For each retained $`P`$ and integer $`t`$, evaluation at $`t`$ modulo $`|P(t)|`$ is a homomorphism out of $`\mathbb Z[T]/P`$. The verifier uses cyclic bit shifts to compute a lower bound on each support. It checks every remaining possibility by reducing the successive powers in the integral basis of the quotient and taking the exact union at each digit. For efficiency it encodes a vector of coefficients as one integer in mixed radix. Each radix strictly exceeds the total variation possible in the corresponding coefficient, so distinct vectors have distinct encodings. This proves (1). [Run the standalone certificate](verify_finite_binary_support_minima.py)

## What equality at one prescribed stride forces at the other

Put $`m=\lceil\log_2p\rceil`$. Let $`u,v`$ in either order be the first two primes above $`\sqrt m`$, and suppose $`w\in\mathbb F_p^\times`$ has order exceeding $`\sqrt p`$. If $`|A_{21}(w^u)|<18{,}202`$ or $`|A_{30}(w^u)|=99{,}974`$, then for **every** sufficiently large prime the opposite multiplier $`w^v`$ has a binary prefix with all sums distinct of length

```math
        (\ln2/\ln\rho-o(1))\sqrt m
                   =(2.464965255\ldots-o(1))\sqrt m.                    \tag{3}
```

On a density-one set of primes every such center also satisfies $`|A_m(w^v)|\gg p/(m^{3/2}\ln m)`$.

Indeed the finite transfer in (1) supplies a scalar reading $`\alpha\mapsto w^u`$ of a signed or inverted plastic conjugate. The order of $`w^u`$ exceeds $`\sqrt p/u`$. Put $`H=\ln M(\alpha)=\ln\rho`$. Over $`K=\mathbb Q(\alpha)`$ the polynomial $`T^u-\alpha^v`$ is irreducible for large $`u`$. If a root $`\beta`$ has relative degree $`e<u`$, taking relative norms makes $`\alpha^{ve}`$ a $`u`$th power in $`K`$. Since the prime $`u`$ divides neither $`v`$ nor $`e`$, this makes $`\alpha`$ itself a $`u`$th power there. Its class is a fixed nonzero element of the finite-rank unit lattice, divisible by only finitely many primes. Thus $`1,\ldots,\beta^{u-1}`$ are independent over $`K`$, and the substitution $`\beta\mapsto w^v`$ extends the scalar reading on $`\mathbb Z[\alpha]`$ by the monic binomial presentation.

Every native binary sum at $`\beta`$ is unique. The residue classes of positions modulo $`u`$ are independent, and words at $`\alpha^v`$ are injective since one conjugate has modulus at least two for large $`v`$. A nonzero difference of two width-$`j`$ words has nonzero integral norm with absolute value at most $`j^{3u}\exp(v(j-1)H)`$ in $`K(\beta)`$. For $`j=\lfloor(\ln p-3u\ln m)/(vH)\rfloor`$ this is strictly below $`p`$. The prime number theorem gives (3). In particular the two prescribed strides cannot both have fewer than 18,202 sums at width 21 once the prime is large enough.

For the density-one assertion fix the ordered strides throughout a dyad $`X=2^{m-1}<p\le2X`$. Two independent fair width-$`m`$ words agree identically with probability $`2^{-m}`$. Otherwise the same norm bound shows that their difference can vanish at a compatible mark at only $`O(\sqrt m)`$ primes of the dyad. There are finitely many source polynomials and two choices of stride order. The sum over the dyadic primes of the maximal extra collision probability is therefore $`O(\sqrt m)`$. Discarding those exceeding $`m^{3/2}\ln m/X`$ costs $`O(X/(m\ln m))`$ primes. The reciprocal of the total collision probability is a lower bound on support, giving the result. [Full-width simultaneous growth at the two strides](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md)

At unbounded widths the minimizing unit can change again. In fact $`\rho`$ has limiting log support per site $`\ln\rho`$, whereas Lehmer's Salem number gives at most $`\ln(1.176281)`$. The global positive lower exponent remains open. [Finite minima and their limiting exponent](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

## A collision-free prefix at one stride for every high-order mark

The following estimate applies without a bound on either full support. With $`m,u,v,w`$ as above and any $`c<2\ln2`$, at least one of $`w^u,w^v`$ has every binary word distinct through $`\lfloor c\sqrt m/\ln m\rfloor`$ sites at every sufficiently large prime.

More precisely, suppose nonzero signed words vanish at $`w^u,w^v`$ with respective degrees below $`k_1,k_2<\min(u,v)`$ and respective numbers of nonzero coefficients $`h_1,h_2`$. Then

```math
 \ln p\ \le\ k_1k_2\ln2+\tfrac12 v k_2\ln h_1+
                                      \tfrac12 u k_1\ln h_2.            \tag{4}
```

Strip initial zeros, make the words monic, and choose an irreducible integral factor of each reducing to zero at the designated mark. Write these factors as $`P_1,P_2`$, with degrees $`d_i<k_i`$. The order of either mark is at least $`\sqrt p/\max(u,v)`$, whereas a cyclotomic factor of degree below $`k_i`$ has order at most $`2k_i^2`$. The selected factors therefore define nontorsion units. Jensen's formula and Parseval give $`M(P_i)\le\sqrt{h_i}`$.

No complex roots $`\lambda,\mu`$ of these two factors satisfy $`\lambda^v=\mu^u`$. In fact, on assuming equality, put $`e=[\mathbb Q(\lambda):\mathbb Q(\lambda^v)]`$ and take the relative norm $`z`$ of $`\lambda`$. Then $`z^v=\mu^{ue}`$ and $`z`$ belongs to $`\mathbb Q(\mu^u)`$. The class of $`\mu`$ in the units of $`\mathbb Q(\mu)`$ modulo torsion is indivisible by $`v`$ for all sufficiently large $`m`$, uniformly in both words. Otherwise $`\mu=\zeta\gamma^v`$ there with $`\zeta`$ torsion, $`\deg\gamma\le d_2`$ and $`\ln M(\gamma)\le(\ln h_2)/(2v)`$ by the absolute height power formula. Dobrowolski's bound for a nontorsion unit of degree at most $`k_2`$ gives $`\ln M(\gamma)\gg1/\ln^3(2k_2)`$, a contradiction since $`v>\sqrt m`$. Thus the identity in the unit lattice forces the prime $`v`$ to divide $`ue`$ and hence $`e`$. This contradicts $`e\le d_1< v`$. [Relative norm argument for prescribed prime powers](../2026-12-09/two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md#a-common-unit-and-the-exact-degrees-of-its-radicals)

The monic polynomials of the powers $`\lambda^v,\mu^u`$, taken over all roots of $`P_1,P_2`$ with multiplicity, have integer coefficients. Both vanish modulo $`p`$ at $`w^{uv}`$, so $`p`$ divides their nonzero resultant. Each factor in this resultant satisfies $`|\lambda^v-\mu^u|\le2\max(1,|\lambda|)^v\max(1,|\mu|)^u`$. Multiplication proves (4). At the claimed common width $`k`$ use $`h_i\le k`$ and $`u,v=(1+o(1))\sqrt m`$. The right side of (4) is at most $`(c/2+o(1))m`$, and $`\ln p=(\ln2+o(1))m`$. This proves the prefix estimate. Its length is sublinear in $`m`$.

## A square-root bound for the two ordinary supports at longer strides

Let $`m=\lceil\log_2p\rceil`$, and take any distinct primes $`r<s\le2m`$ with $`rs>m`$ and $`s\ge m/33`$. For an absolute $`C>0`$, on density-one primes, every $`w`$ of order above $`\sqrt p`$ coprime to $`rs`$ satisfies
```math
  \max\{|A_m(w^r)|,|A_m(w^s)|\}>\sqrt p/(\ln p)^C .
```
Indeed, if both supports were below or equal to the displayed threshold, the two-stride inverse theorem gives a nontorsion source $`\gamma`$ and a lift of $`w^r`$ with full relative degree $`s`$ over $`\mathbb Q(\gamma)`$. Its native binary support is a product of supports at $`\gamma`$ on $`s`$ independent residue classes. All nonempty classes have length at most $`\lceil m/s\rceil\le33`$. The exact minima above, together with $`b_1=2`$ and $`b_2=4`$, give $`\min_{1\le j\le30}(\log_2 b_j)/j=(\log_2 99974)/30>0.5536`$. Cardinality is nondecreasing with width, so at lengths 31 through 33 the rate is at least $`(\log_2 99974)/33>0.5033`$. The native support thus exceeds $`2^{0.5033m}`$, whereas the inverse theorem bounds it by $`(1+o(1))|A_m(w^r)|`$. The contradiction proves the result and extends the earlier range $`s\ge m/13`$. The strides just above $`\sqrt m`$ remain outside this estimate for large $`m`$. [Two-stride inverse theorem and the earlier range](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#recovering-the-common-algebraic-source-from-two-small-supports)

There is an explicit obstruction at a nearby scale. The plastic number first falls below the square-root threshold at **width 48**, where
```math
                     |A_{48}(\rho)|=16{,}479{,}802<2^{24}.
```
Take the first two primes $`r,s>m/48`$. On primes of positive lower proportion in every sufficiently large dyad there exists a center $`w`$ of order above $`\sqrt p`$ coprime to $`rs`$ such that both supports at width $`m`$ are at most $`p^{(\log_2 16479802)/48+o(1)}`$. Indeed take a high-order scalar reading $`y`$ of $`\rho`$ and solve $`w^{rs}=y`$, excluding the density-zero set with $`r\mid p-1`$ or $`s\mid p-1`$. At $`w^r`$ separate the digits by index modulo $`s`$. Every class has at most 48 sites and contributes at most $`|A_{48}(\rho)|`$ choices. There are $`s=(1+o(1))m/48`$ classes. Interchange the two primes to get the other bound. Thus the square-root estimate with a logarithmic saving cannot extend to all pairs with $`s\ge m/48`$.

For the exact width-48 count the certificate counts the lexicographically least binary word in each fiber, reading the most significant digit first. For a given prefix store all differences from lexicographically smaller prefixes that might still give the same final value. Upon reading bit $`x`$, extend each stored difference $`z`$ to $`\rho z+x-y`$ for $`y=0,1`$, and also start difference one when $`x=1`$. A zero difference excludes the prefix and every continuation. A true eventual match has $`|z|\le1/(\rho-1)<4`$, by summing the remaining signed digits after division by the remaining power of $`\rho`$. The certificate only discards differences whose real value is provably outside $`[-4,4]`$. It represents $`z=a+b\rho+c\rho^2`$ in the exact integral basis of the power order and uses rational interval arithmetic for this last pruning step. Counting prefixes with each resulting set of differences gives the exact supports through width 48. The original basis enumeration independently agrees through width 30. [Integer certificate](verify_finite_binary_support_minima.py)
