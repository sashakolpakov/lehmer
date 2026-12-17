# The exact modular approximation error for the winning-degree partition product

Write $`q=e^{2\pi i z}`$. For a product or form $`G`$ set

~~~math
 B_n(G)=[q^n]\,q\frac{d}{dq}\log G,\qquad
 {\cal E}(G)=\inf_F\sup_{n\ge1}\frac{|B_n(G)-B_n(F)|}{\sigma_1(n)},
 \qquad \sigma_1(n)=\sum_{i\mid n}i .
~~~

The infimum ranges over nonzero scalar meromorphic modular forms on congruence subgroups, meromorphic at the cusps, with integral or half-integral weight and finite-order multiplier. The coefficients may be complex and the frequencies after removal of the leading power of $`q`$ must be integral. A nonzero constant factor and a leading power do not affect the positive coefficients $`B_n`$. [Definition and prime coefficient law](how-close-the-winning-degree-partition-product-can-be-to-a-modular-form.md#the-prime-coefficient-of-a-modular-model)

For each $`n`$, let $`d_n`$ be the least degree attaining the minimum of $`2^{\deg P}\lVert P^{[n]}\rVert_1`$ over monic minimal polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ raises each root to the $`n`$th power with multiplicity, and the norm sums the absolute coefficients. At cutoff $`D\ge2`$ let $`d_{D,n}`$ be the least winning degree among candidates of degree at most $`D`$. Define

~~~math
 \Pi(q)=\prod_{n\ge1}(1-q^n)^{-d_n},\qquad
 \Pi_D(q)=\prod_{n\ge1}(1-q^n)^{-d_{D,n}} .
~~~

**The degree-20 product has error exactly four.** If the degree-ten benchmark persists, $`\Pi=\Pi_{20}`$ and $`\mathcal E(\Pi)=4`$. After a first drop, $`\mathcal E(\Pi)\ge27`$. Moreover $`\mathcal E(\Pi)`$ is finite exactly when the infimum of the measures of nontorsion units is attained. At the first degree $`D`$ admitting a measure below the benchmark, $`\mathcal E(\Pi_D)=(D-2)/2`$. Thus a single congruence modular form of error strictly below 27 against the original $`\Pi`$ would rule out a drop. Existence of such a form remains open.

## The optimal approximation to a finite correction

Suppose the integer Euler exponents of $`G=\prod_{n\ge1}(1-q^n)^{-a_n}`$ have the form $`a_n=\ell_n+e_n`$, where $`\ell_n`$ is periodic and even on its residue classes, and $`e_n`$ is finitely supported. Let $`J`$ be the least common multiple of the support indices, with $`J=1`$ for empty support. Then

~~~math
 E_n=\sum_{i\mid n}i e_i,\qquad
 {\cal E}(G)=\frac12\max_{n\mid J}\frac{|E_n|}{\sigma_1(n)} .
~~~

One form attains this error. The product with exponents $`\ell_n`$ is modular up to a power of $`q`$. At period $`b`$, paired nonzero residue classes give the generalized eta units $`[r]_b`$. For the zero residue use $`\eta(bz)`$. If $`b`$ is even, the self-opposite residue $`b/2`$ is accounted for by $`\eta(bz)/\eta((b/2)z)`$. Integral powers supply the prescribed exponents. Multiplication or division by this fixed form preserves the model class on a common congruence subgroup and translates the logarithmic derivatives. It suffices to handle $`\ell_n=0`$. [Eholzer and Skoruppa, equation (1) and Theorem 1](https://arxiv.org/pdf/q-alg/9704004#page=4)

For the lower bound take any finite-error model $`F`$. Its logarithmic derivative has polynomially bounded coefficients because $`B_n(G)=E_n`$ is bounded. Its power series therefore converges throughout $`|q|<1`$ after removing the constant term. Any zero or pole of $`F`$ in the upper half-plane would give a pole of its logarithmic derivative. Hence all its zeros and poles are at cusps.

For such a form there is a level $`L`$ such that, for every $`n\ge1`$ and prime $`p\equiv1\pmod L`$ with $`p\nmid n`$,

~~~math
                       B_{np}(F)=(p+1)B_n(F).
~~~

Raise $`F`$ to a power clearing its multiplier and cancel its weight by dividing by an integral power of the discriminant $`\Delta`$. Up to a constant a positive power of the resulting modular unit is a product of Siegel units for $`\Gamma(L)`$. In $`v=q^{1/L}`$ the coefficient at $`j`$ of its logarithmic derivative $`v\,d\log/dv`$ is $`\sum_{h\mid j}h C(h,j/h)`$ with $`C`$ periodic modulo $`L`$ in both variables. This follows by expanding the factors $`1-\zeta_L^s v^h`$ over prescribed residue classes of $`h`$. At $`j=nL`$ split the divisors of $`jp`$ into $`h`$ and $`ph`$ with $`h\mid j`$. This multiplies the sum by $`p+1`$. The same identity for $`\Delta`$ follows from $`B_n(\Delta)=-24\sigma_1(n)`$, proving the claim for $`F`$. [Siegel generators and their product expansions, Section 6 and Theorem 6.2](https://arxiv.org/pdf/q-alg/9704004#page=20)

Fix $`n`$ and take arbitrarily large primes in this progression avoiding $`nJ`$. Then $`B_{np}(G)=E_n`$ while $`\sigma_1(np)=(p+1)\sigma_1(n)`$. The normalized coefficients of $`G`$ at $`n`$ and along $`np`$ thus take the value $`E_n/\sigma_1(n)`$ and tend to zero, respectively. Those of $`F`$ take the same value at all these indices. The supremum error is at least $`|E_n|/(2\sigma_1(n))`$. Finally $`E_n=E_{\gcd(n,J)}`$ and $`\sigma_1(\gcd(n,J))\le\sigma_1(n)`$, giving the claimed finite maximum.

## A modular form attaining the bound

Choose an integer $`N>2`$ divisible by every prime factor of $`J`$. Define model exponents

~~~math
 w_d=\frac12\sum_{\substack{i\mid d\\d/i\equiv\pm1\bmod N}}e_i .
~~~

Up to a leading monomial the corresponding product is the square root of $`\prod_i [1]_N(iz)^{e_i}`$, where $`i`$ in the argument denotes the positive integer dilation index. Each dilated factor is a modular unit on a congruence subgroup. For example, if the original unit is invariant under $`\Gamma(b)`$, conjugating $`\Gamma(ib)`$ by the dilation gives a subgroup of $`\Gamma(b)`$. The square root can be chosen holomorphically on the upper half-plane because the product has no interior divisor. Its ratio under any substitution fixing the product is a sign. The local expansion at each cusp is a rational power of its cusp parameter times a holomorphic unit, so this gives a meromorphic form with finite-order multiplier. At infinity the series after its leading power has integral frequencies.

Write $`n=a b`$ where every prime factor of $`a`$ divides $`N`$ and $`\gcd(b,N)=1`$. A divisor $`c\equiv\pm1\bmod N`$ of $`n`$ must divide $`b`$. Each index in the support of $`e`$ has prime factors only from $`N`$, hence $`E_{n/c}=E_a`$ for all such $`c`$. Expanding the logarithmic derivative of the model gives

~~~math
 B_n(F)=\frac12\sum_{\substack{c\mid n\\c\equiv\pm1\bmod N}}
             c E_{n/c}=\frac12 E_a S_b,\qquad
 S_b=\sum_{\substack{c\mid b\\c\equiv\pm1\bmod N}}c .
~~~

Now $`B_n(G)=E_a`$ and $`1\le S_b\le\sigma_1(b)`$. Consequently $`|1-S_b/2|\le\sigma_1(b)/2`$. Dividing by $`\sigma_1(n)=\sigma_1(a)\sigma_1(b)`$ bounds the error by $`|E_a|/(2\sigma_1(a))`$, as required.

## The baseline and the first drop

Let $`\tau`$ be the Mahler measure of the degree-ten Salem polynomial $`P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. The first drop in the dyadic scores starting at width 64 exists exactly when some nontorsion unit has measure below $`\tau`$. The low-degree theorem places every such unit in degree at least 56. The established comparison through degree 19 gives least winning degree ten there at every $`n\ge4096`$. [Dyadic equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Ordinary-width comparison](../2026-12-16/the-partition-product-of-the-least-winning-degrees.md) · [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872)

For a degree-$`d`$ competitor of measure $`M`$, its score lies between $`2^dM^n`$ and $`4^dM^n`$ by the coefficient norm bound on measure and multiplication of the linear factors. Thus a degree-20 competitor cannot beat the benchmark upper bound $`2^{20}\tau^n`$ or change the least degree in a tie. In particular $`d_{20,n}=10`$ for every $`n\ge4096`$.

At every width, in fact $`2\le d_{20,n}\le18`$. The two real conjugates of the Salem number and its eight unit-circle conjugates give the sharper benchmark upper bound $`2^{18}\tau^n(1+\tau^{-n})^2`$. One has $`\tau>7/6`$, since $`6^{10}P_0(7/6)=-13481789`$ and $`\tau`$ is its unique root greater than one. Since $`(6/7)^8<1/3`$ and $`(1+1/3)^2<2`$, the bound is strictly below $`2^{19}\tau^n`$ for $`n\ge8`$. Degrees 19 and 20 both have measure at least $`\tau`$. For $`n\le7`$, the quadratic competitor $`T^2-T-1`$, of measure below two, gives score at most $`16\cdot2^7<2^{19}`$. Finally $`d_{20,1}=d_1=2`$ by its width-one score 12, since every allowed polynomial has coefficient norm at least three and degree at least two.

Thus $`e_n=d_{20,n}-10`$ has finite support, $`|e_n|\le8`$ everywhere, and $`e_1=-8`$. Its normalized divisor sums have magnitude at most eight and attain eight at one. The minimax theorem gives $`\mathcal E(\Pi_{20})=4`$. If all measures are at least $`\tau`$, every degree greater than 20 has score larger than the benchmark upper bound $`4^{10}\tau^n`$, proving $`\Pi=\Pi_{20}`$.

After a drop a fixed competitor of measure below $`\tau`$ eventually has score below $`\tau^n`$. Thus every sufficiently late winner has measure below $`\tau`$ and $`d_n\ge56`$. For the unrestricted series $`d_n=O(n)`$ by comparison with any fixed candidate, so finite error again forces the model to have all its zeros and poles at cusps by the power-series argument. For a finite-error model write $`c=B_1(F)`$ and consider arbitrarily large primes $`p\equiv1\bmod L`$ in its prime coefficient law. At index one the normalized target coefficient is 2. At $`p`$ it equals $`(2+p d_p)/(1+p)`$, whose lower limit is at least 56. The model takes the same normalized value $`c`$ at both indices. The triangle inequality gives a supremum error at least $`(56-2)/2=27`$, including for nonreal $`c`$.

## Attainment and record degrees

If the unrestricted infimum of measures is attained in degree $`e`$, the two score bounds give $`d_n\le2e`$ at every width. The constant form then has finite error. Conversely, a finite-error model forces $`d_p`$ to stay bounded on the prime progression above. At each such prime width choose a winner $`P_p`$. Comparison with any fixed competitor $`Q`$ gives $`M(P_p)\le4^{\deg Q/p}M(Q)`$. The bounded degrees and bounded measures put these winners in a finite coefficient box. A single polynomial recurs on an unbounded prime subsequence. Passing to the limit for each $`Q`$ shows that it attains the infimum. Its measure exceeds one by Kronecker's theorem.

Call $`D>2`$ a record degree if the least measure through $`D`$ is smaller than the least measure through $`D-1`$. These bounded-degree minima exist by the same finite coefficient box argument. Suppose a degree-$`D`$ unit has measure $`\mu`$ strictly below the preceding minimum $`\mu_0`$. Eventually $`4^D\mu^n<\mu_0^n`$, so $`d_{D,n}=D`$ at every sufficiently large width. At all widths $`2\le d_{D,n}\le D`$, and $`d_{D,1}=2`$. Applying the finite correction theorem with tail $`D`$ shows that $`\mathcal E(\Pi_D)=(D-2)/2`$ exactly. This applies in particular at the least degree admitting a measure below $`\tau`$ if a drop occurs. If the unrestricted infimum is unattained there are infinitely many such record degrees, so the cutoff products have unbounded best errors along them. [Eventual degree at a record](a-prescribed-rational-cusp-for-the-winning-degree-partition-product.md#a-first-drop-forces-exact-saturation-at-one-degree)

At the least degree $`D`$ admitting a smaller measure than the degree-ten benchmark, the quotient by the degree-20 product has exact error $`(D-10)/2`$. Its exponents lie between zero and $`D-2`$, since any larger-cutoff winner of degree at most 20 also wins at cutoff 20 with the same least degree. The exponents are zero at one and eventually equal $`D-10`$. As $`D\ge56`$, their deviations from that tail have absolute value at most $`D-10`$, with equality at one. The finite correction formula gives the result.
