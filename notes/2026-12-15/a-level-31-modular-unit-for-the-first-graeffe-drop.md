# A level-31 modular unit for the first Graeffe drop

Let $`G_n`$ be the minimum of $`2^{\deg P} L(P^{[n]})`$ over monic irreducible integer unit polynomials with nontorsion roots. Here $`P^{[n]}`$ raises each root to its $`n`$th power with multiplicity and $`L`$ sums the absolute values of its coefficients. Let $`T_n`$ be the score of the degree-ten Lehmer polynomial $`P_0`$, and write $`\tau_0=M(P_0)`$. The established first-drop theorem says that some dyadic width at least 64 has $`G_n<T_n`$ exactly when some nontorsion unit has measure below $`\tau_0`$. [Score estimates, bounded-degree comparison and persistence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

For $`m\ge1`$ set $`a_m=(G_{4096m}/1024)\bmod 2`$, represented by zero or one. The quotient is integral, as proved below. Put $`q=e^{2\pi i z}`$ and form the Euler product

~~~math
 U(z)=q^{-30}\prod_{m\ge1}(1-q^m)^{24a_m}.
~~~

The product converges locally uniformly in the upper half-plane. We prove the following statements.

1. If there is no first drop, then $`U(z)=\Delta(z)/\Delta(31z)`$, a modular unit on $`\Gamma_0(31)`$.
2. If there is a first drop, $`U`$ is a finite Euler product times $`q^{-30}`$. It cannot be a weight-zero modular function on any congruence subgroup.
3. Unconditionally $`U(i/\sqrt{31})\ge31^6`$. Equality holds exactly when there is no first drop. Even a strict bound below $`60\pi/31`$ on the limiting scaled error in Fricke reciprocity, defined below, would exclude every drop.

The fixed level comes from the benchmark polynomial in characteristic two. The proof gives a modular unit for the score of each individual polynomial before taking the minimum.

## The modular unit of one polynomial

For an integer unit polynomial $`P`$, let $`b_P(n)`$ be the parity of $`L(P^{[n]})`$ represented by zero or one. Absolute values disappear modulo two. Thus $`b_P(n)=0`$ exactly when $`P`$ and $`X^n-1`$ have a common root over the algebraic closure of $`\mathbb F_2`$, by evaluating $`P^{[n]}`$ at one. List the distinct multiplicative orders of the roots of $`P\bmod 2`$ in a set $`\mathcal R`$. They are finite odd integers. For $`S\subseteq\mathcal R`$ put $`m_S=\mathop{\mathrm{lcm}}(S)`$ with $`m_\varnothing=1`$. Inclusion-exclusion gives an identity of ordinary integers,

~~~math
 b_P(n)=\sum_{S\subseteq\mathcal R}(-1)^{|S|}\mathbf 1_{m_S\mid n}.
~~~

Using $`\Delta(z)=q\prod_{n\ge1}(1-q^n)^{24}`$ gives

~~~math
 q^{\sum_S(-1)^{|S|}m_S}\prod_{n\ge1}(1-q^n)^{24 b_P(n)}
 =\prod_S\Delta(m_S z)^{(-1)^{|S|}} .
~~~

The right side is a modular unit on $`\Gamma_0(\mathop{\mathrm{lcm}}(\mathcal R))`$. Each factor has weight twelve on this subgroup and is nonvanishing in the upper half-plane. The signed exponents sum to zero since $`\mathcal R`$ is nonempty. This proves the assertion even when $`1\in\mathcal R`$, in which case the unit is identically one. [The discriminant product and its transformation law, Zagier](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18)

For the benchmark $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$, reduction modulo two gives

~~~math
 (X^5+X^4+X^3+X^2+1)(X^5+X^3+X^2+X+1).
~~~

The first quintic and its reciprocal have no linear factor. The first has remainder $`X`$ modulo $`X^2+X+1`$. Hence it is irreducible: a reducible quintic without a linear factor would have a quadratic factor. Both quintics therefore have roots of order 31, since $`\mathbb F_{32}^{\times}`$ has prime order and neither has the root one. Thus $`b_{P_0}(4096m)=\mathbf1_{31\nmid m}`$, and the benchmark unit is

~~~math
 U_0(z)=q^{-30}\prod_{31\nmid m}(1-q^m)^{24}=\frac{\Delta(z)}{\Delta(31z)}.
~~~

## What the unrestricted minimum preserves

At every ordinary integer width $`n\ge4096`$, the degree-below-20 minimum is the benchmark, up to the sign and reciprocal symmetries that preserve its score. To recall the arithmetic input, a winner in this degree-restricted range is stable under powering by the lower-degree norm argument. All other power-stable orbits in this range have measure above $`59/50`$ by the certified low-degree census. The comparison $`4(59/50)^n>2^{20}(11763/10000)^n\ge T_n`$ holds for every integer $`n\ge4096`$. A winner of degree at least 20 contributes a multiple of $`2^{20}`$. Therefore $`1024\mid G_{4096m}`$ and

~~~math
 0\le a_m\le \mathbf1_{31\nmid m}.
~~~

For $`31\nmid m`$, equality with the upper bound holds exactly when $`G_{4096m}=T_{4096m}`$. [The bounded-degree comparison from width 4096 and its integer certificate](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

If every unit has measure at least $`\tau_0`$, all degree-at-least-20 candidates have score at least $`2^{20}\tau_0^n\ge T_n`$, and hence $`a_m=\mathbf1_{31\nmid m}`$ for every $`m`$. If any fixed polynomial $`Q`$ has $`M(Q)<\tau_0`$, its score is at most $`4^{\deg Q}M(Q)^n<2^{10}\tau_0^n\le T_n`$ eventually. Therefore every winning degree is at least 20 at all sufficiently large widths, and $`a_m`$ is eventually zero.

In the latter case $`U`$ is rational in $`q`$ and is bounded as $`q`$ approaches any root of unity radially. Its pole of order 30 at $`q=0`$ precludes congruence modularity in weight zero. Indeed any congruence subgroup contains the matrix with rows $`(1,0)`$ and $`(c,1)`$ for some $`c>1`$. Along its image of $`it`$ as $`t\to\infty`$, modular invariance would force $`|U|\to\infty`$, although $`q\to e^{2\pi i/c}`$ and the finite product remains bounded.

## One point, and an asymptotic test allowing an error

Discriminant inversion gives

~~~math
 U_0(z)U_0(-1/(31z))=31^{12},\qquad U_0(i/\sqrt{31})=31^6.
~~~

For $`y>0`$ form $`D(y)=\log(U(iy)/U_0(iy))`$. The coefficient comparison gives a convergent positive sum,

~~~math
 D(y)=24\sum_{m\ge1}(\mathbf1_{31\nmid m}-a_m)
                    \log\frac{1}{1-e^{-2\pi my}}\ge0 .
~~~

Equality at any one $`y>0`$ forces every summand to vanish. In the finite-support case there are infinitely many strictly positive summands. This proves the criterion at $`i/\sqrt{31}`$ and gives the unconditional inequality $`U(iy)U(i/(31y))\ge31^{12}`$.

There is also a tolerance independent of how late a first drop could occur. Set

~~~math
 R(y)=y\log\frac{U(iy)U(i/(31y))}{31^{12}} .
~~~

When there is no drop, $`R(y)=0`$ identically. In the finite-product case $`\log U(iy)=O(1+|\log y|)`$ as $`y\downarrow0`$, while $`\log U(i/(31y))=60\pi/(31y)+o(1)`$ from the leading term at infinity. Hence the two possible limits are exactly

~~~math
 \lim_{y\downarrow0}R(y)=
 \begin{cases}
 0 & \text{if no smaller unit exists},
 \\ 60\pi/31 & \text{if a smaller unit exists}.
 \end{cases}
~~~

Any independent upper estimate giving $`\liminf_{y\downarrow0}R(y)<60\pi/31`$ would prove the sharp bound. Equivalently it suffices to show $`\limsup_{y\downarrow0}(-y\log U(iy))>0`$. The branch modularity supplies the benchmark value and one direction of comparison. The opposite estimate for the unrestricted minimum remains open.

## The missing factors count partitions

Write $`J(q)=U(z)/U_0(z)=\sum_{r\ge0}j_r q^r`$. Its coefficients are nonnegative integers. They count partitions with 24 colors for each allowed part size, the allowed sizes being exactly the $`m`$ with $`31\nmid m`$ and $`G_{4096m}<T_{4096m}`$. The preceding cusp calculation gives the exact alternatives

~~~math
 \limsup_{r\to\infty}\frac{\log(1+j_r)}{\sqrt r}
 =
 \begin{cases}
 0 & \text{if no smaller unit exists},
 \\ 4\pi\sqrt{30/31} & \text{if a smaller unit exists}.
 \end{cases}
~~~

Indeed in the second case put $`q=e^{-t}`$. Discriminant inversion for $`U_0`$ and the finite-product estimate for $`U`$ give $`t\log J(e^{-t})\to A=4\pi^2(30/31)`$ as $`t\downarrow0`$. From $`j_r e^{-rt}\le J(e^{-t})`$, take $`t=\sqrt{A/r}`$ for the upper bound. Conversely, if $`j_r\le C_0 e^{C\sqrt r}`$ with $`C<2\sqrt A`$, choose $`0<\eta<1`$ with $`C^2/(4(1-\eta))<A`$. The inequality $`C\sqrt r-(1-\eta)tr\le C^2/(4(1-\eta)t)`$ bounds $`J(e^{-t})`$ by $`C_0 e^{C^2/(4(1-\eta)t)}/(1-e^{-\eta t})`$, a contradiction. In the first case $`J=1`$. A strict saving in the displayed growth constant would suffice for the sharp measure bound.

## A divisibility property that survives minimization

For a fixed polynomial the set of zero parities is a union of sets of multiples. The zero coefficients of the actual minimum are also closed under taking multiples. In terms of the parities this says

~~~math
                        a_{hm}\le a_m\qquad(h,m\ge1).
~~~

To see this, consider $`n=4096m`$ with $`31\nmid m`$ and $`a_m=0`$. Then $`G_n<T_n`$. Any winner has degree $`d\ge20`$ by the comparison above, hence measure strictly below $`\tau_0`$ by comparison with $`P_0`$ through half its degree. Power-stability and the certified low-measure census give $`d\ge56`$. For every monic $`F`$ and integer $`h\ge2`$, the product over the $`h`$th roots of unity of $`F(\zeta X)`$ equals $`F^{[h]}(X^h)`$ up to a unit scalar, giving $`L(F^{[h]})\le L(F)^h`$. Testing the same winner at $`hn`$ and using $`T_n\le2^{20}\tau_0^n`$, $`T_{hn}\ge2^{10}\tau_0^{hn}`$ gives

~~~math
 \frac{G_{hn}}{T_{hn}}\le
 2^{20h-10-d(h-1)}
 \left(\frac{G_n}{T_n}\right)^h
 \le 2^{46-36h}\left(\frac{G_n}{T_n}\right)^h<1 .
~~~

It follows that $`a_{hm}=0`$. When $`31\mid m`$, the coefficient bound already gives $`a_{hm}=0`$. [Power-stability and the low-degree census comparison](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

One missing factor therefore contributes an entire partition product. If $`31\nmid m`$ and $`a_m=0`$, the quotient $`J(q)`$ contains every factor $`(1-q^{mh})^{-24}`$ for $`31\nmid h`$. The remaining factors have nonnegative coefficients and constant term one. Consequently

~~~math
 J(q)\ \succeq\ \prod_{31\nmid h}(1-q^{mh})^{-24},
~~~

Here the comparison is coefficient by coefficient. Evaluating at $`q=e^{-2\pi/(m\sqrt{31})}`$ gives the fixed lower bound $`J(q)\ge e^{60\pi/\sqrt{31}}/31^6>1`$, independently of $`m`$. It uses the Fricke fixed-point value of $`U_0`$ and the divisibility of missing indices. A strict upper bound below this constant at the indicated scale certifies that particular coefficient $`a_m=1`$.

A version with a known initial coefficient uses $`c_m=(G_{64m^6}/1024)\bmod 2`$. At $`m=1`$ the width is 64 and $`c_1=1`$. At $`m\ge2`$ the width is at least 4096, and $`31\mid64m^6`$ exactly when $`31\mid m`$. The same proof, with the width multiplied by $`h^6`$, gives $`c_{hm}\le c_m`$. Call an index a minimal zero if its coefficient is zero and all its proper divisors have coefficient one. Without a smaller unit the only minimal zero is 31. With a smaller unit $`c_m`$ has finite support, so **every sufficiently large prime is a minimal zero**. Establishing that the native minimum has only finitely many minimal zeros would therefore suffice. Each individual polynomial has this finiteness property by the root-order argument above. Its preservation under the unrestricted minimum is open.

## A Hecke relation at two that holds modulo sixteen

Use the seeded parities $`c_m`$ just defined and write

~~~math
 V(q)=q^{-30}\prod_{m\ge1}(1-q^m)^{24c_m},\qquad
 K(q)=\frac{V(\sqrt q)V(-\sqrt q)V(q^2)}{V(q)^3}.
~~~

There is an unconditional exact distribution relation at the prime dividing the benchmark level. If $`\zeta`$ is a primitive $`31`$st root, then

~~~math
 \prod_{a=0}^{30} V(\zeta^a q)=V(q^{31}).
~~~

All active $`m`$ are prime to $`31`$, so the product of their translated factors is $`1-q^{31m}`$. The leading monomials give the same equality. Equivalently, the logarithmic derivative $`qV'(q)/V(q)`$ is fixed by $`U_{31}`$, the operator that takes the coefficient at $`31k`$ as its new coefficient at $`k`$. Indeed its positive-degree coefficient at $`k`$ is $`-24\sum_{m\mid k}m c_m`$, unchanged on replacing $`k`$ by $`31k`$.

At the prime two, the numerator defining $`K`$ is the product over the three index-two sublattices. The benchmark has $`K=1`$. For the unrestricted minimum put $`b_m=c_m-c_{2m}\in\{0,1\}`$. Separating odd and even exponents in the square-root factors gives an exact identity in integer power series,

~~~math
 K(q)=\prod_{m\ge1}\left(\frac{1+q^m}{1-q^m}\right)^{24b_m}.
~~~

Indeed an odd exponent $`m`$ pairs to $`1-q^m`$, and an even exponent $`2m`$ pairs to $`(1-q^m)^2`$. The leading monomials cancel including their sign. Combining with the factors from $`V(q^2)`$ and $`V(q)^{-3}`$ gives the displayed powers.

Every coefficient of $`K-1`$ is divisible by sixteen. More precisely,

~~~math
 \frac{K(q)-1}{16}\equiv
      \sum_{m\ge1} b_m\frac{q^m}{1-q^{2m}}\pmod 2 .
~~~

For one factor write $`(1+X)/(1-X)=1+2A`$ with $`A=X/(1-X)`$. Modulo 32 its twenty-fourth power is $`1+16(A+A^2)`$, and $`A+A^2=X/(1-X^2)`$ in characteristic two. Products add these contributions modulo 32.

In particular the coefficient of $`q^{2^j}`$ on the right equals $`b_{2^j}`$, since the quotient of $`2^j`$ by a divisor is odd only for the divisor $`2^j`$. Along the indices $`1,2,4,\ldots`$, the bits $`c_m`$ decrease from one. If a first drop exists, their support is finite. Hence precisely one dyadic coefficient of $`K`$ is $`16`$ modulo $`32`$. If there is no drop, $`K=1`$. Thus it would suffice to improve the proved congruence by **one power of two, just at the dyadic coefficients**.

## An integrality test at one primitive root of unity

Let $`\zeta`$ be a primitive $`31`$st root of unity and let $`\pi=1-\zeta`$, with its valuation normalized by $`v_\pi(\pi)=1`$. The function $`K`$ always extends rationally to $`\zeta`$. Indeed it is identically one in the benchmark case and is the finite product above in the drop case. Every contributing $`m`$ has $`31\nmid m`$, since $`c_m=0`$ on multiples of $`31`$. Put $`B=\sum_m b_m`$, which is zero in the benchmark case. In the drop case the sum telescopes to the positive integer $`\#\{m\text{ odd}:c_m=1\}`$, since $`c_1=1`$. In either case,

~~~math
 v_\pi(K(\zeta))=-24 B,\qquad
 N_{\mathbb Q(\zeta)/\mathbb Q}(K(\zeta))=31^{-24B}.
~~~

For each active $`m`$, $`1-\zeta^m`$ is an associate of $`\pi`$, while $`1+\zeta^m`$ has norm $`\Phi_{31}(-1)=1`$. The norm of $`1-\zeta^m`$ is $`\Phi_{31}(1)=31`$. Consequently the absence of a first drop is **equivalent to integrality of $`K(\zeta)`$ at this single prime**. Equivalently $`K(\zeta)^{-1}`$ is always an algebraic integer, and its residue modulo $`\pi`$ is one in the no-drop case and zero in the drop case. An independent lower bound on the norm strictly above $`31^{-24}`$ would also suffice.

On the real axis the drop case gives a pole of order $`24B\ge24`$ at $`q=1`$. An upper bound $`K(q)=O((1-q)^{-24+\delta})`$ as $`q\uparrow1`$ for any $`\delta>0`$ would suffice there. The coefficient congruence modulo sixteen does not supply either missing bound. For example the bits $`\mathbf1_{31\nmid m}\mathbf1_{m\le M}`$ respect divisibility and the initial condition. They agree with the benchmark to arbitrarily high prescribed order while giving a pole and a denominator at $`\pi`$. An integrality argument must use another property of the Graeffe minimum.

## A modularity test in characteristic two at unrestricted tame level

Reduce the seeded product $`V`$ coefficientwise modulo two, retaining its leading power $`q^{-30}`$, and call the resulting Laurent series $`v`$. Let $`j`$ denote the reduction of the classical modular invariant. The following are equivalent:

1. There is no first drop.
2. The series $`v`$ is algebraic over $`\mathbb F_2(j)`$ inside $`\mathbb F_2((q))`$.
3. The classical modular polynomial satisfies $`\overline{\Phi}_{31}(j,jv)=0`$.
4. The series $`v`$ is transcendental over $`\mathbb F_2(q)`$.

In particular it would suffice to realize $`v`$ as a meromorphic modular form **modulo two**, of any integral weight and any finite odd level, with its stated expansion at the Tate cusp. There is no required bound on that level or weight. The algebraicity in (2) is the missing assertion for the actual minimum.

To prove the equivalences, first observe that $`j`$ is transcendental over $`\mathbb F_2(q)`$. Indeed $`j=E_4^3/\Delta`$ reduces to $`1/\bar\Delta`$, and the discriminant reduces to $`\bar\Delta=\sum_{k\ge1,\ k\ {\rm odd}}q^{k^2}`$. If $`a_n`$ is its coefficient sequence, consider $`a_{2^e n+1}`$ for $`e\ge4`$. An odd $`k`$ satisfies $`k^2\equiv1\bmod 2^e`$ precisely when $`k\equiv\pm1\bmod 2^{e-1}`$, since one of the consecutive even numbers $`k-1,k+1`$ is twice an odd number. The least such $`k>1`$ is $`2^{e-1}-1`$. Thus the least **positive** $`n`$ in this subsequence with coefficient one is $`2^{e-2}-1`$, including $`n=3`$ at $`e=4`$. These subsequences are pairwise distinct, so the $`2`$-kernel is infinite. Christol's theorem gives the claimed transcendence. [Discriminant modulo two, Nicolas and Serre](https://arxiv.org/abs/1204.1036) · [Christol's theorem, Adamczewski and Yassawi](https://arxiv.org/abs/1906.08703)

In the no-drop case $`v=\bar\Delta(q)/\bar\Delta(q^{31})=j(q^{31})/j(q)`$. This gives (3) directly from the classical modular equation of degree $`31`$ isogenies. It implies (2) because the modular polynomial is monic in the second variable. Since $`v`$ has a pole at zero it is transcendental over the constant field. Every nonzero polynomial relation between $`j`$ and $`v`$ then also makes $`j`$ algebraic over $`\mathbb F_2(v)`$. If $`v`$ were algebraic over $`\mathbb F_2(q)`$ this would force $`j`$ to be algebraic over $`\mathbb F_2(q)`$, proving (2) implies (4) by contradiction. In the drop case $`v`$ is a Laurent polynomial because only finitely many factors are active. This proves (4) implies (1). [The classical modular polynomial](https://math.mit.edu/~drew/MomoseSeminar.pdf#page=2)

For the statement about forms, divide a meromorphic Katz form of weight $`k`$ by the $`k`$th power of the Hasse invariant. In characteristic two this invariant has weight one and expansion one. The resulting meromorphic function on the tame modular curve has the same expansion and belongs to a finite extension of the level-one function field, allowing a finite extension of the constants for the cusp. This gives (2) by algebraicity in towers. The argument uses the entire expansion; agreement with a candidate form to an unspecified finite order does not establish algebraicity. [Katz forms and the Hasse invariant](https://math.mit.edu/nt/Murilo2020-02-26.pdf)

The order of the modular equation's first nonzero term also recovers the first missing parity. In the drop case let $`m`$ be the least index with $`31\nmid m`$ and $`c_m=0`$. Compared with $`v_0=j(q^{31})/j(q)`$, the quotient $`v/v_0`$ has first nonconstant term at degree $`8m`$, since $`(1-q^m)^{-24}=(1-q^{8m})^{-3}`$ modulo two. In the Puiseux expansion over $`\overline{\mathbb F}_2`$, the other $`31`$ roots of $`\overline{\Phi}_{31}(j,Y)`$ are $`j(\zeta^a q^{1/31})`$ for a primitive $`31`$st root $`\zeta`$ and $`0\le a<31`$. Each has order $`-1/31`$, whereas $`jv`$ has order $`-31`$. The remaining factor $`jv-j(q^{31})`$ has order $`8m-31`$. Consequently

~~~math
             \mathop{\mathrm{ord}}_q\overline{\Phi}_{31}(j,jv)=8m-992
~~~

in the drop case, and the expression vanishes identically in the other case. This is an order formula for the seeded parity index; its corresponding ordinary score width is $`64m^6`$.
