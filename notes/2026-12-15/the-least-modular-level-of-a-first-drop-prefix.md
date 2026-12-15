# The least modular level of a first-drop prefix

Let $`G_n`$ minimize $`2^{\deg P} L(P^{[n]})`$ over monic irreducible nontorsion integer unit polynomials. Here $`P^{[n]}`$ raises each root to its $`n`$th power with multiplicity and $`L`$ sums absolute coefficients. Use the seeded parities and Euler product

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 V(q)=q^{-30}\prod_{m\ge1}(1-q^m)^{24c_m},\qquad q=e^{2\pi iz}.
~~~

The established dichotomy gives $`c_1=1`$, $`c_{hm}\le c_m`$ and $`c_m=0`$ if $`31\mid m`$. If there is no strict drop below the degree-ten benchmark, $`c_m=\mathbf1_{31\nmid m}`$. If there is a drop, only finitely many $`c_m`$ equal one. [Seeded parities and the first-drop theorem](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

Let $`L_N`$ be the least positive integer $`L`$ admitting a rational modular unit $`f\in\mathbb Q(X_0(L))`$ whose normalized expansion agrees through degree $`N`$,

~~~math
                         f(q)/V(q)=1+O(q^{N+1}).
~~~

A modular unit may have zeros and poles of any order at the cusps and is invertible everywhere else. There is **always** such an approximant. The least level has the following exact values.

* Without a first drop, $`L_N=31`$ for every $`N\ge31`$.
* With a first drop, set $`S=\mathop{\mathrm{lcm}}\{m:c_m=1\}`$. Then for **every sufficiently large** $`N`$,
  ~~~math
                        L_N=S\prod_{\ell\le N,\ \ell\ {\rm prime}}\ell .
  ~~~

Consequently a saving $`\log L_N\le(1-\delta)N`$ at arbitrarily large $`N`$, for any fixed $`\delta>0`$, would prove the sharp benchmark bound. The conclusion also follows if, at arbitrarily large precisions, a rational modular-unit approximant omits a prime $`\ell\le N`$ with $`\ell\to\infty`$ from its level. The criterion allows the approximants and their levels to vary. The saving for the Graeffe minima remains open. [Prime number theorem in Chebyshev form](https://dlmf.nist.gov/25.16)

In particular, **odd level suffices**. If arbitrarily long prefixes have rational modular-unit realizations on odd levels of any size, a first drop is impossible. Indeed in the drop case the forced divisor at two is $`2^{1+v_2(S)}`$. The same argument works by omitting any one fixed prime other than $`31`$. Requiring units matters here. For comparison, arbitrary rational modular functions already interpolate every prefix at level one. The expansion parameter $`t=1/j=q+O(q^2)`$ is invertible under composition, and one can truncate the Laurent expansion of $`V`$ in $`t`$ to obtain the required rational function in $`j`$.

## The divisors forced by a finite prefix

Put $`w_k=\sum_{h\mid k}\mu(k/h)c_h`$ and $`D_N=\mathop{\mathrm{lcm}}\{k\le N:w_k\ne0\}`$. Every admissible level satisfies $`D_N\mid L`$. To prove this for every rational unit, group the cusps of $`X_0(L)`$ by their denominators $`d\mid L`$. For each denominator they form a single Galois orbit. Thus the space of degree-zero Galois-invariant rational linear combinations of cusps has dimension $`\tau(L)-1`$, where $`\tau`$ counts divisors. The divisors of $`\Delta(dz)/\Delta(z)`$ for $`1<d\mid L`$ are linearly independent. Indeed an integral relation would give a constant product $`\prod_{d\mid L}\Delta(dz)^{a_d}`$, with $`\sum_d a_d=0`$. After removing the leading monomial, its normalized Euler product has exponents $`24\sum_{d\mid j}a_d`$ at $`1-q^j`$. If some $`a_d`$ were nonzero, the least such $`d`$ would give a nonzero coefficient at $`q^d`$. Hence these divisors span the rational cusp-divisor space. [Galois orbits of the cusps of standard modular curves, Section 3](https://link.springer.com/article/10.1007/s40687-024-00493-4)

It follows on clearing denominators that $`f^h`$ is a constant times $`\prod_{d\mid L}\Delta(dz)^{a_d}`$ for an integer $`h>0`$ and integer exponents of sum zero. Here $`\Delta(z)=q\prod_{n\ge1}(1-q^n)^{24}`$. The leading coefficient fixes the constant to one. Raising the matching prefix to the $`h`$th power preserves its precision. Comparing the first index of disagreement in the normalized Euler products gives $`\sum_{d\mid j}a_d=h c_j`$ for $`j\le N`$, with $`a_d=0`$ off the divisors of $`L`$. Möbius inversion forces $`a_k=h w_k`$ for $`k\le N`$. This proves the divisibility assertion.

For an upper bound, take exponents $`a_k=w_k`$ for $`k\le N`$. Add exponents at $`k=N+1,N+2`$ so that $`\sum a_k=0`$ and $`\sum k a_k=-30`$. The two consecutive indices make the determinant of these two equations one. The discriminant quotient with those exponents is a rational modular unit on $`X_0(\mathop{\mathrm{lcm}}(1,\ldots,N+2))`$ and has the prescribed prefix. In the benchmark case $`w_1=1`$, $`w_{31}=-1`$, and every other $`w_k`$ vanishes. The exact quotient $`\Delta(z)/\Delta(31z)`$ and the forced divisor $`31`$ give $`L_N=31`$ for $`N\ge31`$.

## Attaining the forced level in the finite-support case

Suppose the active set is finite. If $`\ell^a`$ is the highest power of a prime $`\ell`$ dividing $`S`$, with $`a\ge1`$, closure under divisors gives $`c_{\ell^a}=1`$ and $`c_{\ell^{a+1}}=0`$. Thus $`w_{\ell^{a+1}}=-1`$. For $`\ell\nmid S`$ we have $`w_\ell=c_\ell-c_1=-1`$. Conversely $`w_k\ne0`$ implies that some $`e\mid k`$ has $`c_e=1`$ and $`k/e`$ squarefree. Since $`e\mid S`$, each such $`k\le N`$ divides $`S\prod_{\ell\le N}\ell`$, with the product over primes. Together these bounds give

~~~math
                         D_N=S\prod_{\ell\le N}\ell
~~~

once $`N`$ includes every $`\ell^{a+1}`$ for $`\ell\mid S`$.

For large $`N`$, choose four distinct odd primes in $`(N/2,N]`$. Let $`u`$ be the product of the first two and $`v`$ the product of the other two. Then $`u,2u,v,2v`$ are distinct divisors of $`D_N`$ larger than $`N`$, and $`\gcd(u,v)=1`$. Start with the exponents $`w_k`$ for $`k\le N`$ and use the exponent at $`u`$ to make the weight zero. Multiplying by integer powers of $`\Delta(2uz)/\Delta(uz)`$ and $`\Delta(2vz)/\Delta(vz)`$ then changes the leading order by arbitrary integer combinations of $`u,v`$, preserving the weight. Bézout's identity supplies the required order $`-30`$. All four dilations exceed $`N`$, so the normalized first $`N`$ coefficients stay fixed. The resulting rational modular unit attains level $`D_N`$. This proves the exact formula.

## The least level after reduction at a prime

For a fixed prime $`p`$, let $`L_N^{(p)}`$ minimize the level among rational modular units of leading term $`q^{-30}`$ whose normalized expansions have $`p`$-integral coefficients and agree with $`V`$ through degree $`N`$ modulo $`p`$. Write $`b=p^{v_p(24)}`$ and $`M=\lfloor N/b\rfloor`$. In the drop case,

~~~math
                         \lim_{N\to\infty}\frac{\log L_N^{(p)}}N=\frac1b .
~~~

In particular the exponent is $`1/8`$ modulo two, $`1/3`$ modulo three and one at primes exceeding three. Without a drop $`L_N^{(p)}\le31`$ at every prime.

For the upper bound, use an integral discriminant quotient matching the Euler exponents through $`M`$, as constructed above. Frobenius changes each normalized factor $`(1-q^j)^{24}`$ to $`(1-q^{bj})^{24/b}`$ in characteristic $`p`$. Matching the factors through index $`M`$ therefore gives agreement to the required precision, at level at most $`\mathop{\mathrm{lcm}}(1,\ldots,M+2)`$.

For the lower bound, the power identity for a rational modular unit $`f`$ of level $`L`$ gives its normalized expansion over $`\mathbb Q_p`$ as $`\prod_{m\ge1}(1-q^m)^{e_m}`$ with rational exponents

~~~math
                    e_m=\frac{24}{h}\sum_{k\mid\gcd(m,L)}a_k.
~~~

Each $`e_m`$ belongs to $`\mathbb Z_p`$. Indeed, if all earlier exponents do, divide by their factors. The quotient has $`p`$-integral coefficients because the binomial series of every $`p`$-adic integer exponent does, by approximation with nonnegative integers. The coefficient at $`q^m`$ of the quotient is $`-e_m`$. This proves the claim by induction and includes denominators of $`h`$ divisible by $`p`$.

For each $`d`$ prime to $`p`$ put $`E_d=\sum_{j\ge0}p^j e_{p^j d}\in\mathbb Z_p`$. Modulo $`p`$ the normalized product has a unique expansion with exponent at $`1-q^{p^j d}`$ equal to the $`j`$th base-$`p`$ digit of $`E_d`$. Indeed $`(1-X^p)=(1-X)^p`$ after reduction, so Frobenius combines all factors in this chain into $`(1-q^d)^{E_d}`$. Expanding $`E_d`$ in base $`p`$ and applying Frobenius in reverse yields the digits. The infinite operations are valid coefficientwise since a power divisible by $`p^j`$ starts changing the unit series at degree at least $`p^j`$ after reduction. Uniqueness through degree $`N`$ follows by comparing the first differing digit at an index at most $`N`$.

For any prime $`\ell\nmid pL`$ and integer $`a\ge1`$ the formula for $`e_m`$ gives $`E_{\ell^a}=E_1`$. For the target $`V`$, the corresponding exponents are $`E_d(V)=24\sum_{j\ge0}p^j c_{p^j d}`$. Their digit in position $`v_p(24)`$ is $`(24/b)c_d\bmod p`$. Hence if $`b\ell^a\le N`$ and $`c_{\ell^a}=0`$, the differing digits for $`d=\ell^a`$ and $`d=1`$ force $`\ell\mid L`$. A drop forces all sufficiently large primes $`\ell\le M`$, apart from $`p`$, to divide the level. The product of these primes gives the stated limit together with the upper bound. Each fixed $`\ell\ne p`$ also divides every sufficiently precise level in the drop case, since some $`c_{\ell^a}`$ eventually vanishes. In particular approximating arbitrarily long prefixes modulo two at levels prime to three would suffice.

## Odd levels modulo sixteen and modulo thirty-two

**Every finite prefix has an odd-level modular-unit approximation modulo sixteen. Odd-level modular-unit approximations to arbitrarily high precision modulo thirty-two exist exactly when there is no first drop.** All approximations compare the normalized cusp expansions. The positive construction uses integral discriminant quotients. The obstruction applies to every rational modular unit with a $`2`$-integral normalized expansion and leading term $`q^{-30}`$.

For the construction, start with any integral discriminant quotient realizing the prefix in characteristic zero. The product for the discriminant gives

~~~math
 \frac{\Delta(2z)}{\Delta(z)^2}=
 \prod_{n\ge1}\left(\frac{1+q^n}{1-q^n}\right)^{24}\equiv1\pmod {16}.
~~~

Indeed each ratio inside the power is $`1+2A`$ for an integral series $`A`$, whose eighth power is one modulo sixteen by successive squaring. Iterating with $`z`$ replaced by its dilates allows replacement of $`\Delta(2^a d z)`$ by $`\Delta(d z)^{2^a}`$ modulo sixteen for odd $`d`$. The leading order remains $`-30`$. If the regrouped exponents are $`b_d`$, their sum $`B`$ is even because $`\sum d b_d=-30`$ and every $`d`$ is odd. At two odd dilations $`u,u+2>N`$ add exponents $`e,f`$ solving $`e+f=-B`$ and $`ue+(u+2)f=0`$. These are integers because $`2f=uB`$. This restores weight zero while preserving the leading order and the normalized prefix modulo sixteen.

For the obstruction use the multiplicative Hecke expression

~~~math
               K_F(q)=F(\sqrt q)F(-\sqrt q)F(q^2)/F(q)^3 .
~~~

For a discriminant quotient of odd level and even leading order, the normalized Euler exponents are invariant under doubling their index. Pairing the factors at $`\sqrt q`$ and $`-\sqrt q`$ gives $`K_F=1`$. For any rational unit $`f`$ above at odd level, the power identity gives $`K_f^h=1`$. The even pole order gives constant term one, so $`K_f=1`$ over $`\mathbb Q`$. Agreement of $`f/V`$ with one through degree $`2n`$ modulo thirty-two implies $`K_f/K_V`$ agrees with one through degree $`n`$ modulo thirty-two, by substitution and inversion of unit series. In the drop case there is an index $`j`$ with $`c_{2^j}=1`$ and $`c_{2^{j+1}}=0`$. The proved Hecke coefficient formula gives $`[q^{2^j}]K_V\equiv16\pmod {32}`$. Thus no such unit can realize the prefix of relative precision $`2^{j+1}`$, or any longer one. Without a drop the level-$`31`$ unit works exactly. The open step is lifting odd-level interpolation by this one additional power of two at arbitrarily high precision. [Hecke identity and its first nonzero dyadic coefficient](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-hecke-relation-at-two-that-holds-modulo-sixteen)

## The exact levels at the two dyadic precisions

For $`t=16,32`$, write $`L_N^{(t)}`$ for the least level of a rational modular unit with leading term $`q^{-30}`$ and $`2`$-integral normalized expansion agreeing with $`V`$ through degree $`N`$ modulo $`t`$. In the drop case, for all sufficiently large $`N`$,

~~~math
                   L_N^{(16)}=\frac{D_N}{2^{v_2(D_N)}},
                   \qquad L_N^{(32)}=D_N,\qquad
                   D_N=S\prod_{\ell\le N}\ell .
~~~

The product runs over primes. Without a drop both least levels are $`31`$ for $`N\ge31`$.

To force the odd part, use the normalized Euler exponents $`e_m\in\mathbb Z_2`$ of a rational unit, as above. Apply $`-qF'/F`$ to the normalized series. Its coefficient at $`k`$ is $`\sum_{m\mid k}m e_m`$. At $`k=1`$ this gives $`e_1\equiv24c_1\pmod{16}`$. For any odd prime power $`\ell^a\le N`$ with $`a\ge1`$, subtract the readings at $`\ell^a`$ and $`\ell^{a-1}`$ and divide by $`\ell^a`$. We obtain $`e_{\ell^a}\equiv24c_{\ell^a}\pmod{16}`$. The formula for $`e_m`$ in terms of $`\gcd(m,L)`$ implies $`e_{\ell^a}=e_{\ell^{a-1}}`$ if $`\ell^a\nmid L`$. A transition in the bits at adjacent prime powers therefore forces $`\ell^a\mid L`$, since the difference $`24`$ is nonzero modulo sixteen. These transitions give the whole odd part of $`D_N`$ in the drop case for sufficiently large $`N`$, and give $`31`$ for $`N\ge31`$ in the benchmark case.

In the drop case let $`C`$ be the odd part of $`D_N`$. To attain $`C`$ modulo sixteen, start with the exact approximant at $`D_N`$ and remove all factors of two from its dilations as above, preserving leading order. The new exponent sum $`B`$ is even. Choose coprime odd products $`u,v`$ of disjoint pairs of primes in $`(N/2,N]`$ as before. For large $`N`$, each of $`u,3u,v,3v`$ is a divisor of $`C`$ larger than $`N`$. Use the exponent at $`u`$ to cancel $`B`$, which changes the leading order by an even integer. Ratios $`\Delta(3uz)/\Delta(uz)`$ and $`\Delta(3vz)/\Delta(vz)`$ change that order by $`2u,2v`$ while preserving weight, so we can cancel any even discrepancy. This realizes the prefix modulo sixteen at the exact forced odd level.

To force the two-part modulo thirty-two, put $`H_m=(1+q^m)/(1-q^m)`$. Pairing Euler factors shows that $`K_f`$ has factors $`H_m^{e_m-e_{2m}}`$. One can first raise the identity to the exponent $`h`$ making every Euler exponent integral and then compare series with constant term one over $`\mathbb Q_2`$. If $`f`$ agrees with $`V`$ through degree $`N`$ modulo thirty-two, then for $`m\le N/2`$,

~~~math
                 e_m-e_{2m}\equiv24(c_m-c_{2m})\pmod{16}.
~~~

Indeed $`H_m^{16}\equiv1\pmod {32}`$. At the first differing exponent modulo sixteen in the $`H_m`$ products, the coefficient in degree $`m`$ of their quotient is twice the exponent difference modulo thirty-two, since $`H_m=1+2q^m+O(q^{2m})`$. The argument applies to $`2`$-integral exponents by continuity. Set $`a=v_2(S)`$. At $`m=2^a`$ the target difference is $`24`$, whereas $`e_{2^a}=e_{2^{a+1}}`$ if $`v_2(L)\le a`$. Thus $`2^{a+1}`$ is forced at any precision $`N\ge2^{a+1}`$ in the drop case. The full $`D_N`$ already realizes the expansion in characteristic zero.

## A one-power lifting test at each odd prime

Fix an odd prime $`p\ne31`$ and put $`s=1+v_p(24)`$. Every finite prefix has a prime-to-$`p`$ level modular-unit approximation modulo $`p^s`$. Realizing arbitrarily long prefixes at prime-to-$`p`$ levels modulo $`p^{s+1}`$ is equivalent to absence of a drop. Also, it suffices to realize just the first $`p`$ relative coefficients modulo $`p^2`$ at prime-to-$`p`$ level for infinitely many primes $`p>31`$.

For the first assertion, the quotient $`\Delta(pz)/\Delta(z)^p`$ is one modulo $`p^s`$. Indeed each factor before its twenty-fourth power is $`(1-X^p)/(1-X)^p\equiv1\pmod p`$. For odd $`p`$, raising any $`1+pA`$ to the twenty-fourth power yields one modulo $`p^{1+v_p(24)}`$. Regroup all dilations of the unconditional approximant using this congruence. Restore integer weight zero and leading order $`-30`$ at two successive dilations exceeding $`N`$ and prime to $`p`$, which exist for every odd $`p`$.

For the obstruction let $`\zeta`$ be a primitive $`p`$th root of unity and put

~~~math
 K_{F,p}(q)=\frac{F(q^p)\prod_{a=0}^{p-1}F(\zeta^a q^{1/p})}{F(q)^{p+1}} .
~~~

At prime-to-$`p`$ level the Euler exponents satisfy $`e_{pm}=e_m`$, and $`K_{f,p}=1`$ for every rational modular unit with the prescribed leading term. This follows by multiplying the factors over $`a`$ after passing to the integral power $`h`$ and then taking the root with constant term one. For $`V`$ the same factor calculation gives

~~~math
 K_{V,p}(q)=\prod_{m\ge1}
 \left(\frac{1-q^{pm}}{(1-q^m)^p}\right)^{24(c_m-c_{pm})}.
~~~

Each factor is one modulo $`p^s`$. Modulo $`p^{s+1}`$, products of two nonconstant terms from different factors vanish. At degree $`p^j`$ only factors indexed by a divisor of $`p^j`$ can then contribute. If a drop occurs, the bits at $`1,p,p^2,\ldots`$ have a unique transition at $`p^j,p^{j+1}`$. All other such divisor factors have zero exponent. Hence the coefficient at $`q^{p^j}`$ is $`24p`$ modulo $`p^{s+1}`$, by the linear term of $`(1-X^p)/(1-X)^p`$. If an approximant agreed to precision $`p^{j+1}`$ modulo $`p^{s+1}`$, then its norm expression would agree to precision $`p^j`$, a contradiction. Substitution is legitimate in the power series ring with $`q^{1/p}`$ and coefficients in $`\mathbb Z_p[\zeta]`$, and integral coefficients divisible by $`p^{s+1}`$ there are divisible by $`p^{s+1}`$ in $`\mathbb Z_p`$. For sufficiently large $`p`$ in the drop case $`c_p=0`$, so $`j=0`$ and $`s=1`$. This gives the assertion about infinitely many primes by testing just precision $`p`$ for each.

At each **specified finite precision** $`N`$ there is an exact characterization, including $`p=2`$. Prime-to-$`p`$ level interpolation modulo $`p^{2+v_p(24)}`$ is equivalent to the identities

~~~math
                            c_{pm}=c_m\qquad(pm\le N).
~~~

It is also equivalent to prime-to-$`p`$ level interpolation **over the rationals** to this same precision. Indeed at the least index $`m`$ violating the identities, the norm product above has first nonconstant coefficient $`24p`$ in degree $`m`$, including $`p=2`$ by the formula for $`K_V`$. Conversely the identities give $`w_k=0`$ whenever $`p\mid k\le N`$: writing $`k=p^a d`$ with $`p\nmid d`$, Möbius inversion expresses $`w_k`$ as a sum of differences $`c_{p^a h}-c_{p^{a-1}h}`$ with $`h\mid d`$. The prefix construction therefore uses only prime-to-$`p`$ dilations. For odd $`p`$ restore the weight and pole at two consecutive prime-to-$`p`$ dilations above $`N`$. For $`p=2`$ take two successive odd dilations above $`N`$. Their difference is two, and the required parity holds since the existing order and exponent sum have the same parity and the target order is even. This constructs an exact rational modular-unit approximant. In particular the precision-$`p`$ lift at an odd prime $`p>31`$ amounts precisely to $`c_p=1`$.

For example take $`c_m=\mathbf1_{31\nmid m}\mathbf1_{m\le2^j}`$ for any integer $`j\ge0`$. These divisor-closed bits agree with the benchmark through any desired initial length by choosing $`j`$ large. The construction gives odd-level approximants modulo sixteen at every precision. At $`m=2^j`$ their bits have $`c_m=1`$ and $`c_{2m}=0`$, so already precision $`2^{j+1}`$ precludes odd-level interpolation modulo thirty-two. This example concerns abstract bits. Applying the extra congruence to the actual score requires information about its minimizers.
