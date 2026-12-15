# A measure bound from two parity kernels of a unit polynomial

Let $`P`$ be the monic irreducible integer polynomial of a nontorsion algebraic unit $`\alpha`$, put $`d=\deg P`$, and write $`H=\log M(P)`$ for its logarithmic Mahler measure. For every integer $`k\ge1`$, define $`s(k)=\deg\gcd(\bar P,T^k-1)`$ over the field of two elements. These nullities retain the multiplicities of the eigenvalues modulo two. They can be read from the exponents of the previously constructed modular form of weight $`12d`$. [The parity-kernel modular form](the-modular-form-counting-parity-kernels-of-ordinary-power-blocks.md#an-exact-modular-form-and-its-mean)

For $`u=s(k)/d`$, $`v=s(2k)/d`$, the two readings give the unconditional bound

~~~math
              H\ \ge\ \frac d{4k}\log\frac{2^{4u}+2^{2v}}4 .          \tag{1}
~~~

If all roots of $`\bar P`$ have multiplicative order dividing an odd integer $`r`$, and $`M`$ is the largest multiplicity of any one geometric root in $`\bar P`$, then

~~~math
                    H\ \ge\ \frac{\log 2}{2}\frac d{rM}.             \tag{2}
~~~

In particular every reciprocal first-drop contender with all residue roots of exact order $`31`$ must put over two thirds of its degree in **one** of the three reciprocal pairs of quintics over $`\mathbb F_2`$. At any odd prime power $`r`$ such that $`-1`$ and $`2`$ generate $`(\mathbb Z/r\mathbb Z)^\times`$, the entire reciprocal family with every residue root of exact order $`r`$ is excluded, irrespective of degree or repetition. These conclusions use the nullities of the candidate polynomial. The level-$`31`$ Euler product of its score parities alone can coincide for different profiles of multiplicities. [First-drop benchmark](a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

## An optimized auxiliary polynomial

Multiplication by $`\alpha^k-1`$ on the power basis of $`\mathbb Z[\alpha]`$ has determinant its field norm. Its reduction modulo two acts on $`\mathbb F_2[T]/(\bar P)`$ with cokernel dimension $`s(k)`$. Hence $`2^{s(k)}`$ divides that norm by Smith normal form. The same divisibility holds for $`\alpha^k+1`$, whose reduction is identical. The norm of $`\alpha^{2k}+1`$ is divisible by $`2^{s(2k)}`$.

For nonnegative integers $`a,b`$ with $`N=a+b>0`$, apply this to $`A(Z)=(Z^2-1)^a(Z^2+1)^b`$ at $`Z=\alpha^k`$. Its norm is a nonzero integer divisible by $`2^{2a s(k)+b s(2k)}`$. Write $`t=a/N`$ and $`h(t)=-t\log t-(1-t)\log(1-t)`$, with the endpoint convention $`0\log0=0`$. On the unit circle the absolute value is $`2^N|\sin\theta|^a|\cos\theta|^b`$. Maximizing gives $`\|A\|_\infty=2^N e^{-N h(t)/2}`$. The maximum modulus principle for $`A`$ and its reversal gives $`|A(z)|\le\|A\|_\infty\max(1,|z|)^{2N}`$. Thus

~~~math
 \frac{2kH}{d}\ge (2tu+(1-t)v-1)\log2+\frac{h(t)}2 .
~~~

The rational values of $`t`$ are dense. Maximizing the right side over $`[0,1]`$ gives (1) by the elementary entropy identity $`\max_t\{ta+(1-t)b+h(t)\}=\log(e^a+e^b)`$. The case $`u=v=1`$ recovers $`kH\ge d\log5/4`$, the earlier bound for a full dyadic return. [Full-return auxiliary polynomial, equation RO3](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#a-numerical-gap-when-a-power-returns-modulo-two-everywhere)

For (2), choose $`b`$ the largest power of two at most $`M`$ and put $`k=rb`$. Every root occurs in $`T^k-1`$ with multiplicity exactly $`b`$, and $`2b>M`$. Consequently $`s(2k)=d`$ and $`s(k)\ge bd/M`$ since $`\min(b,m)\ge bm/M`$ for each multiplicity $`m\le M`$. Apply $`1+2^z\ge2^{1+z/2}`$ with $`z=4u-2`$ to (1). This gives $`H\ge (d/(4k))2u\log2`$ and proves (2).

## Primitive order and the distribution of multiplicities

Suppose now that $`P`$ is reciprocal and every geometric root of $`\bar P`$ has exact odd order $`r>1`$. Both squaring and inversion preserve the multiplicities. Every orbit under these two operations has the same size

~~~math
                       E_r=\#\langle 2,-1\rangle,\qquad \langle2,-1\rangle\subseteq
                                  (\mathbb Z/r\mathbb Z)^\times ,
~~~

where $`E_r`$ denotes the cardinality of the generated subgroup. If $`\lambda`$ is the largest fraction of the degree contained in a single orbit, then $`\lambda=E_r M/d`$. In particular (2) says

~~~math
                    H\ge \frac{\log2}{2}\frac{E_r}{r\lambda}.        \tag{3}
~~~

When $`r=31`$ there are three orbits, each of size ten: $`2`$ has order five and $`-1`$ is outside its subgroup. Each orbit is one reciprocal pair of irreducible quintics. Hence $`H\ge 5\log2/(31\lambda)`$. A contender with measure below Lehmer's number $`\tau_0`$ must have $`\lambda>5\log2/(31\log\tau_0)>2/3`$, using the certified upper bound $`\tau_0<1.1763`$. Even the fully concentrated case has $`H>0.11`$. When $`r`$ is an odd prime power and $`E_r=\varphi(r)`$, all primitive roots form one orbit and $`\varphi(r)/r\ge2/3`$. Then $`H\ge(\log2)/3>\log\tau_0`$. All $`r=3^j`$ are examples: $`2`$ has exact order $`2\cdot3^{j-1}`$ modulo $`3^j`$ by $`v_3(4^a-1)=1+v_3(a)`$.

An infinite family of composite orders also clears the sharp benchmark. For
$`r=3^a5^b`$ with $`a,b\ge1`$, the orders of two on the two prime powers are
$`2\cdot3^{a-1}`$ and $`4\cdot5^{b-1}`$. Indeed
$`v_3(4^j-1)=1+v_3(j)`$ and $`v_5(16^j-1)=1+v_5(j)`$ by lifting the exponent.
The two orders have gcd two, so the Chinese remainder theorem makes the subgroup generated by $`2`$
have index two in the unit group modulo $`r`$. An exponent taking two to minus
one must be odd modulo the order at three and even modulo the order at five.
Thus inversion supplies the missing coset. All primitive roots form one orbit
and (3) gives $`H\ge(4/15)\log2>\log\tau_0`$ throughout this family.

## An order carrying only part of the degree

For a reciprocal polynomial allow other residue orders, and let $`0<\eta\le1`$ be the fraction of the degree lying at exactly order $`r`$. Use $`E_1=1`$. If $`M_r`$ is the largest multiplicity among the order-$`r`$ roots, then $`E_r M_r\le\eta d`$. Take $`k`$ equal to $`r`$ times the least power of two at least $`M_r`$. Thus $`k\le2r\eta d/E_r`$, and $`s(k),s(2k)\ge\eta d`$. Equation (1) gives

~~~math
 H\ge \frac{E_r}{r}F(\eta),\qquad
 F(\eta)=\frac{1}{8\eta}\log\frac{2^{4\eta}+2^{2\eta}}{4}.
~~~

When $`F(\eta)\le0`$ the conclusion is immediate from $`H>0`$. The function $`F`$ increases because its numerator before division is a convex function of $`\eta`$ with negative value at zero. This proves a positive estimate even when the other residue orders are unrestricted, provided the indicated logarithm is positive.

A different auxiliary gives a positive estimate for **every** $`\eta>0`$, at variable orders. Use $`V_J(Z)=\prod_{j=1}^{J-1}(1-Z^j)^{J-j}`$. Its degree is $`J(J^2-1)/6`$, and its supremum on the circle is at most $`J^{J/2}`$ by the Vandermonde determinant and Hadamard. At $`Z=\alpha^k`$ each factor $`1-\alpha^{kj}`$ has norm divisible by $`2^{s(kj)}`$, with $`s(kj)\ge s(k)\ge\eta d`$. The same norm comparison gives

~~~math
 H\ge\frac{3E_r}{2r\eta(J+1)}
       \left(\eta\log2-\frac{\log J}{J-1}\right)
 \quad\text{when the parenthesis is positive}.
~~~

Choose $`J=1+\lceil A\log(2/\eta)/\eta\rceil`$ for a large absolute $`A`$. Then $`\log J/(J-1)\le\eta(\log2)/2`$, since $`\log(2+A\log(2/\eta)/\eta)\ll(1+\log A)\log(2/\eta)`$ uniformly. Thus with an absolute constant $`c>0`$,

~~~math
                   H\ge c\,\frac{E_r}{r}\frac{\eta}{\log(2/\eta)} .
~~~

In particular if all the degree is distributed over at most $`K`$ orders satisfying $`E_r/r\ge\delta`$, then $`H\ge c\delta/(K\log(2K))`$ by choosing the heaviest order. This family allows the orders themselves to increase without bound. [Vandermonde norm comparison](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality)

In particular suppose every residue root has order **dividing** $`31`$. If the residue root $`1`$ carries at least two fifths of the degree, $`H\ge F(2/5)>0.05`$. Otherwise the primitive $`31`$st roots carry over three fifths and $`H\ge(10/31)F(3/5)>0.04`$. These simple strict inequalities follow, for example, from $`2^{2/5}>1.319`$, $`2^{1/5}>1.148`$ and the exponential series. Thus $`H>0.04`$ throughout this larger class. An equivalent description of this class is $`s(31\cdot2^j)=d`$ for some $`j\ge0`$. Existence of a residue root of order dividing $`31`$ alone is weaker.

## Reading several lags from the same form

For distinct nonnegative positions $`e_1<\cdots<e_J`$, with $`J\ge2`$, put
$`D=\sum_{i<j}(e_j-e_i)`$. Then the coefficients at all pairwise differences
satisfy the following inequality.

~~~math
 D H \ge (\log2)\sum_{i\lt j}s(e_j-e_i)-\frac{dJ}{2}\log J .
~~~

Indeed form the Vandermonde determinant on
$`Z^{e_1},\ldots,Z^{e_J}`$. After removing its monomial factor, its product
is $`\prod_{i<j}(Z^{e_j-e_i}-1)`$ of degree $`D`$. On the unit circle each
row of the determinant has Euclidean norm $`\sqrt J`$, giving the supremum
bound $`J^{J/2}`$. Applying the maximum modulus principle to the product
and its reversal bounds the logarithm of its absolute norm at $`\alpha`$
by $`DH+(dJ/2)\log J`$, while each factor supplies the indicated two-adic
divisibility.

In particular the entire lower bound can be read from the exponents $`w_h`$
of the discriminant factors of the modular form. If $`m_{h,c}`$ positions
are congruent to $`c`$ modulo $`h`$, then

~~~math
 \sum_{i\lt j}s(e_j-e_i)=\sum_h w_h\sum_{c\bmod h}\binom{m_{h,c}}2 .
~~~

This follows from $`s(u)=\sum_{h\mid u}w_h`$ by counting pairs in each
residue class. Thus any choice of positions for which the weighted pair
count exceeds $`(DH_0+(dJ/2)\log J)/\log2`$ certifies $`H>H_0`$. An
arithmetic progression gives the preceding one-stride Vandermonde estimate.

## Ordinary subset sums at a prime

At an odd prime $`p`$ write $`n=\lceil\log_2 p\rceil`$, let $`x`$ have order at least $`n`$, and let $`Y`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. If $`Y\le e^{n/55}`$, the fixed-scale lift supplies a marked reciprocal nontorsion unit polynomial of degree at most $`(\log p)/12`$ with $`H<19/1000`$ and $`P(x)=0`$ modulo $`p`$. In particular **none** of the polynomials in which every residue root has exact order $`31`$ can supply this lift. More generally any such lift for which the roots of $`\bar P`$ have orders dividing $`r`$ must have $`rM/d>(\log2)/(2\cdot0.019)>18`$. This obstruction can be tested in characteristic two on candidate polynomials, with the original binary width unchanged. Finding one excluded candidate at $`x`$ does not preclude a second marked polynomial; to use this as a positive test for $`Y>e^{n/55}`$ one must rule out **every** eligible lift there by this or another bound. [All-prime fixed-scale lift](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

In the benchmark range this also proves a direct positive result about ordinary sums at the reductions of each fixed source. Suppose $`P`$ is fixed, $`H\le\log\tau_0`$, and every root of $`\bar P`$ has exact order $`31`$. At **every sufficiently large prime** at which $`P`$ reduces to a root $`x`$, the first $`n`$ powers have $`Y>e^{0.08n}`$. Indeed (3) gives $`H\ge5\log2/31`$. The native fair-binary entropy at every width is at least $`n(\log2)(1-\exp[-(e^{2H}-1)/2])`$, which exceeds $`0.08n`$ at this lower bound. This is the entropy estimate before the dissociated-mask extraction in the linked proof. It also lower bounds the log support. If two width-$`n`$ binary words have distinct endpoints at $`\alpha`$, the norm of their difference has absolute value at most $`n^d e^{(n-1)H}<p`$ eventually because $`H<\log2`$. Consequently their endpoints stay distinct at every such reduction. The transfer even holds for varying candidate polynomials of degree at most $`n/(2\log n)`$ once $`n\ge32`$, since $`1/2+\log\tau_0<0.664`$ and $`(n-1)\log2>0.664n`$ there. For the assertion at arbitrary fixed degree, how large $`p`$ must be may depend on $`P`$. [Native fair-binary entropy estimate](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)
