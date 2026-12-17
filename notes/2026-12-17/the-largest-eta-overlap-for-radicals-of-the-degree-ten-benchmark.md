# The largest eta overlap for radicals of the degree-ten benchmark

Let $`P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$ and let $`\tau=1.1762808\ldots`$ be its positive Salem root. For each prime $`q>293`$ put $`P_q(T)=P_0(T^q)`$. Each $`P_q`$ is the gcd of actual binary collision polynomials on a positive-density set of primes. At every such sufficiently large prime the first $`n=\lceil\log_2 p\rceil`$ powers have at least $`\tau^n`$ distinct ordinary subset sums. Nevertheless the best fractional overlap with an eta product of degree at most $`10q`$ tends to one fifth. [The degree-ten benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Partial eta overlap and the half-degree criterion](how-much-of-an-eta-product-must-a-first-drop-candidate-share.md)

More precisely, take any auxiliary prime $`\ell`$ and any nonconstant $`A(T)=\prod_m(1-T^m)^{e_m}`$ with nonnegative integer exponents of finite support. Its local factor gives the eta product $`\prod_m\eta(mz)^{e_m}`$ after restoring the leading power of the Fourier variable. Count common roots modulo $`\ell`$ with multiplicities. Then

~~~math
 \max_{\ell,\,\deg A\le 10q}\deg\gcd(\bar P_q,\bar A)=2q+8.
~~~

Characteristic three attains the maximum with $`A=(1-T^{4q})(1-T^{82})`$. Even without the degree restriction, $`2\deg\gcd(\bar P_q,\bar A)-\deg A\le0`$ at every auxiliary prime. Thus the positive part used in the effective-weight criterion vanishes.

## Binomial factors under substitution

For a polynomial $`P`$ with nonzero constant term set $`r_{\ell,b}(P)=\deg\gcd(\bar P,T^b-1)`$. If $`g=\gcd(u,m)`$, then

~~~math
 r_{\ell,m}(P(T^u))=g\,r_{\ell,m/g}(P).
~~~

Indeed, substitution of $`T^g`$ multiplies the gcd degree by $`g`$, by Bézout's identity for the coprime quotients. In the ring $`\mathbb F_\ell[T]/(T^{m/g}-1)`$, taking $`T`$ to $`T^{u/g}`$ is an automorphism, with inverse given by a multiplicative inverse exponent modulo $`m/g`$. For $`m/g=1`$ the map is the identity. The dimension of the quotient by $`\bar P`$ is its gcd degree, which the automorphism preserves. This proves the formula also when the binomial has repeated roots. It follows on taking $`m=ub`$ that $`\sup_m r_{\ell,m}(P(T^u))/m=\sup_b r_{\ell,b}(P)/b`$. For a product $`A`$, the overlap is at most $`\sum_m e_m r_{\ell,m}(P(T^u))`$, by comparing multiplicities separately at each root.

Write $`R_b=|\mathop{\mathrm{Res}}(P_0,T^b-1)|`$. For $`b=1,\ldots,20`$ in order the values are

~~~math
 1,1,1,9,1,1,1,9,1,1,1,81,1,169,841,9,1,1,1369,9 .
~~~

A common factor modulo $`\ell`$ requires $`\ell\mid R_b`$. Its degree is at most $`v_\ell(R_b)`$ by the Smith form of multiplication by $`T^b-1`$ on $`\mathbb Z[T]/(P_0)`$. In characteristics $`13,29,37`$ the table gives the upper bound two at $`b=14,15,19`$, respectively. In characteristic three,

~~~math
 \bar P_0=(T^2+1)Q,\qquad Q=T^8+T^7+2T^6+T^5+T^3+2T^2+T+1,
 \qquad T^{41}\equiv-1\pmod Q.
~~~

The first factor has two roots of order four. The second divides the separable polynomial $`T^{41}+1`$, and $`P_0(-1)\ne0\bmod3`$, so its eight roots all have order $`82`$. The two factors are coprime. For $`b>20`$ the ratio $`r_{\ell,b}(P_0)/b`$ is at most $`10/21`$. The table and factorization therefore give $`r_{\ell,b}(P_0)\le b/2`$ for every prime and every $`b`$. The substitution and product bounds prove the assertion without a degree cap.

For the moving characteristic $`\ell=q`$ we also use that all prime divisors of $`\prod_{b=1}^{50}R_b`$ are at most $`293`$. The table and this cutoff can be reproduced in SageMath.

~~~python
R = PolynomialRing(ZZ, "T")
T = R.gen()
P = T^10 + T^9 - T^7 - T^6 - T^5 - T^4 - T^3 + T + 1
values = [abs(P.resultant(T^b - 1)) for b in range(1, 51)]
print(values[:20])
print(sorted({ell for value in values for ell in value.prime_divisors()}))
S = PolynomialRing(GF(3), "z")
z = S.gen()
Q = z^8 + z^7 + 2*z^6 + z^5 + z^3 + 2*z^2 + z + 1
assert S(P.list()) == (z^2 + 1)*Q and (z^41 + 1) % Q == 0
~~~

The sorted prime divisors are $`2,3,5,7,13,23,29,31,37,47,67,71,79,83,173,293`$. Hence at $`\ell=q>293`$ the ratio $`r_{q,b}(P_0)/b`$ is at most $`10/51`$ for every $`b`$. By substitution, any model of degree at most $`10q`$ has overlap at most $`100q/51<2q`$ there, including repeated factors in both polynomials.

## Where the maximum occurs

Now take $`\ell\ne q`$. For each nonzero root $`\beta`$ of $`\bar P_0`$ of multiplicity $`v`$, its $`q`$ preimages under $`z\mapsto z^q`$ are distinct and each has multiplicity $`v`$ in $`\bar P_q`$. Among them at most one has order prime to $`q`$, since the quotient of two distinct preimages has order $`q`$. Thus all model factors with $`q\nmid m`$ together capture at most $`10`$ roots with multiplicity, regardless of their exponents $`e_m`$.

If $`q\mid m\le10q`$, any matching preimage maps to a base root of order dividing $`m/q\le10`$. The first ten resultants show this is possible only in characteristic three. There only the two base roots of order four qualify. All their preimages together have total multiplicity $`2q`$. From each of the eight remaining base roots, only the preimage of order prime to $`q`$ can contribute. So the total at three is at most $`2q+8`$, and at every prime other than $`3,q`$ it is at most ten.

At three, $`1-T^{4q}`$ captures all $`2q`$ preimages above the two order-four roots. Raising to $`q`$ permutes the roots of unity of order $`82`$, since $`q>293`$. The factor $`1-T^{82}`$ therefore captures one preimage above each of the eight order-$`82`$ roots. These eight have orders distinct from those of the previous $`2q`$ roots. The product degree is $`4q+82\le10q`$, proving attainment.

## The original prime-field support

Let $`K_0=\mathbb Q(\tau)`$ and $`\gamma=\tau^{1/q}>0`$. The extension $`K_0(\gamma)/K_0`$ has degree $`q`$. Otherwise its degree $`j<q`$ gives $`v^q=\tau^j`$ for $`v=N(\gamma)`$. Bézout's identity would make $`\tau=w^q`$ for a unit $`w\in K_0`$. Then $`\mathbb Q(w)=K_0`$ and $`\ln M(w)=(\ln\tau)/q<0.001`$. Voutier's bound for a nontorsion unit of degree ten gives $`\ln M(w)>\tfrac14(\ln\ln 10/\ln 10)^3>0.01`$. Thus $`P_q`$ is irreducible, $`M(P_q)=\tau`$ by substitution, and $`N_{K_0(\gamma)/K_0}(\gamma)=\tau`$ by the constant term of $`T^q-\tau`$. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

Write $`Y_k(a)`$ for the number of binary subset sums of $`1,a,\ldots,a^{k-1}`$, including $`Y_0(a)=1`$. If $`s_j`$ counts the indices in $`[0,n)`$ congruent to $`j\bmod q`$, independence of $`1,\gamma,\ldots,\gamma^{q-1}`$ over $`K_0`$ gives the exact identity

~~~math
                    Y_n(\gamma)=\prod_{j=0}^{q-1}Y_{s_j}(\tau).
~~~

At $`1<\tau<2`$, the real subset sums of the first $`k`$ powers, in sorted order, have gaps at most one. Inductively their union with the translate by $`\tau^k`$ retains this property because $`\tau^k\le1+\sum_{i<k}\tau^i`$. Their total span is $`\sum_{i<k}\tau^i`$, so $`Y_k(\tau)\ge1+\sum_{i<k}\tau^i\ge\tau^k`$. For an upper bound these sums are lattice points of $`\mathbb Z[\tau]`$ in the real and complex embeddings. The expanding coordinate ranges over an interval of length $`O(\tau^k)`$, the contracting coordinate stays bounded, and the four complex coordinates lie in disks of radius $`k`$. Enlarging each interval and disk by the diameter of a fixed lattice cell gives $`Y_k(\tau)\le C(1+k)^8\tau^k`$ for a constant $`C\ge1`$ independent of $`q,k`$. Taking the product and using concavity of $`\ln(1+s)`$ yields

~~~math
 n\ln\tau\le\ln Y_n(\gamma)
      \le n\ln\tau+q\ln C+8q\ln(1+n/q).
~~~

Let $`p`$ be an odd prime with a scalar root $`x`$ of $`P_q\bmod p`$ and put $`n=\lceil\log_2 p\rceil`$. Suppose $`n>10q`$ and $`n^{10q}\tau^{n-1}<p`$. For any signed word $`W`$ of degree less than $`n`$ with $`W(\gamma)\ne0`$, the absolute norm of $`W(\gamma)`$ is a positive integer at most $`n^{10q}\tau^{n-1}`$, by bounding each conjugate. A collision $`W(x)=0`$ would make that integer divisible by $`p`$, by the resultant. Conversely $`W(\gamma)=0`$ implies $`P_q\mid W`$ and hence $`W(x)=0`$. Therefore $`Y_n(x)=Y_n(\gamma)`$. Testing $`W=T^j-1`$ for $`1\le j<n`$ gives $`\mathop{\mathrm{ord}}_p x\ge n`$.

The coefficients of $`P_q`$ belong to $`\{-1,0,1\}`$, so $`P_q`$ itself is a difference of two binary words at width $`n>10q`$. Every collision row is a multiple of it in $`\mathbb Z[T]`$. Thus the monic gcd of the nonzero rows is exactly $`P_q`$, and at every auxiliary prime their reduced gcd is exactly $`\bar P_q`$.

For fixed $`q`$, both bounds on $`n,p`$ hold eventually since $`\tau<2`$. The primes splitting completely in the splitting field of $`P_q`$ have positive natural density by Chebotarev and supply scalar roots. At every sufficiently large prime with a scalar root, $`\ln Y_n(x)/n\to\ln\tau`$ as $`p\to\infty`$. One may also choose successively larger primes $`q`$ and split primes $`p`$ with $`q\ln n=o(n)`$, giving the same limit. The density assertion fixes $`q`$ before sending $`p`$ to infinity. [Prime selection for a fixed algebraic source](../2026-12-15/additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#selecting-the-source-before-the-prime)

The construction separates exact lifting of ordinary binary collisions from the half-overlap hypothesis. The roots of $`P_q`$ include $`q`$th-root-of-unity multiples of each other. Their relative norm recovers $`\tau`$, whose conjugates have no such quotients because $`\tau`$ is the unique conjugate of largest modulus. A growing-degree first-drop winner must itself have this latter property. Whether lifting and this additional restriction together force sufficient overlap remains open.
