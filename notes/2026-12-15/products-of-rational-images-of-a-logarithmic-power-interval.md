# Products of rational images of a logarithmic power interval

Fix positive integers $`k,D`$ and a real number $`C>0`$. At a prime $`p`$ take $`x\in\mathbb F_p^\times`$ of order $`q`$ and an integer $`1\le m\le\min(q,C\log p)`$. Put $`G=\{1,x,\ldots,x^{m-1}\}`$. Choose any $`k`$ nonconstant rational functions $`R_j\in\mathbb F_p(T)`$ of degree at most $`D`$. Assume each has a zero or pole in $`\overline{\mathbb F}_p^\times`$. Equivalently, none is a scalar times an integral power of $`T`$. The maps can depend on $`p,x`$ and may coincide. Write $`A_j`$ for the finite nonzero values of $`R_j`$ on $`G`$.

Let $`E`$ count the ordered pairs of index tuples $`u,v\in\{0,\ldots,m-1\}^k`$ for which all evaluations are finite and nonzero and

~~~math
                  \prod_{j=1}^k R_j(x^{u_j})
                    =\prod_{j=1}^k R_j(x^{v_j}).
~~~

There is a constant $`K=K(k,D,C)`$ such that at **every prime**

~~~math
             E\le K m^k,\qquad
             |A_1\cdots A_k|\ge \frac{(m-2D)_+^{2k}}{K m^k}.
             \tag{1}
~~~

In particular the product set has at least a constant times $`m^k`$ elements for $`m\ge4D`$. This is the full order permitted by the number of choices. The result holds without any hypothesis on additive subset sums at $`x`$. A previous result treated a projective transformation paired with the original powers and proved near-uniqueness of sparse products for one fixed transformation. [Projective images of a short progression](../../research/lehmer-mahler-measure/how-projective-images-separate-a-short-geometric-progression.md)

## Transferring the incidences in one block

Write $`s=2k`$, $`M=(D+1)^s`$, $`B=M!`$, and choose

~~~math
             \delta=\min\!\left(1,\frac1{4sD},
                                      \frac1{4MsD\log B}\right).
~~~

Partition each index interval into consecutive blocks of length at most $`L=1+\lfloor\delta\min(m,\log p)\rfloor`$. This takes at most $`1+\max(1,C)/\delta`$ blocks per coordinate. Work in one choice of $`s`$ blocks. Absorb their starting powers into their respective rational functions. This gives $`s`$ maps $`f_i(T)=R_j(x^{b_i}T)`$, with potentially different shifts on the two sides. Each still has a zero or pole in the multiplicative group. The local indices $`e_i`$ now lie in $`[0,L-1]`$.

Clear denominators of the product equality to obtain $`F(Z)=\sum_{a\in S}c_a Z^a`$ over $`\mathbb F_p`$, with $`S\subseteq\{0,\ldots,D\}^s`$ and $`|S|\le M`$. The two sides before subtraction are products of polynomials in separate variables. Their difference is nonzero because every $`f_i`$ is nonconstant. Discard index tuples at zeros or poles. For each remaining incidence $`e`$, form the row $`(T^{a\cdot e})_{a\in S}`$ of a matrix $`V(T)`$. An empty incidence list contributes zero. At $`T=x`$ the coefficient vector $`c`$ belongs to its kernel.

Every square minor has integer coefficient one-norm at most $`B`$ and degree at most $`d=MsD(L-1)`$. We have $`2d\log B<\log p`$. There is a characteristic-zero element $`\alpha`$ specializing to $`x`$ for which every minor vanishing at $`x`$ vanishes at $`\alpha`$. If all such minors are identically zero, use a positive integer representative of $`x`$ greater than one. Otherwise select a nonzero vanishing minor $`U`$ and a primitive irreducible factor $`P`$ with $`P(x)=0`$ modulo $`p`$. The content of $`U`$ is prime to $`p`$ since it is a nonzero integer of magnitude at most $`B`$ and, when $`d\ge1`$, $`B<p`$. If $`d=0`$, all rows consist of ones and all minors are $`0`$ or $`1`$, so the first case applies. The measure $`M(P)`$ is at most the coefficient one-norm of $`U`$: Mahler measure is multiplicative, is at least one on nonzero integer polynomials, and is at most the coefficient one-norm. For any other nonzero vanishing minor $`W`$, evaluation at the complex roots of $`P`$ gives

~~~math
           |\operatorname{Res}(P,W)|
            \le M(P)^{\deg W}\|W\|_1^{\deg P}
            \le B^{2d}<p .
~~~

The common reduction root makes $`p`$ divide this integer, so $`P`$ divides $`W`$. Take a root $`\alpha`$ of $`P`$. Its leading coefficient is prime to $`p`$, since it divides the leading coefficient of $`U`$. Thus $`\alpha`$ is integral over $`\mathbb Z_{(p)}`$ and has the specified specialization $`\alpha\mapsto x`$. One may work at a prime of its number field above this specialization. Both $`\alpha`$ and its inverse are units there. A minor nonzero at $`x`$ remains nonzero at $`\alpha`$ and is a unit at that prime.

In particular $`V(x)`$ and $`V(\alpha)`$ have equal rank. Choose a maximal nonzero pivot minor. For the free columns lift the corresponding entries of $`c`$ to local integers. Solving the independent rows for the pivot columns gives $`\widetilde c_a`$ integral at the prime, reducing to $`c_a`$. All rows hold over the number field by the rank equality. Every $`\widetilde c_a`$ is nonzero. We have obtained

~~~math
                    \sum_{a\in S}\widetilde c_a\alpha^{a\cdot e}=0
                    \quad\text{at every retained incidence }e.       \tag{2}
~~~

## How many possible systems of exponent differences occur

For each solution of (2) partition $`S`$ into inclusion-minimal nonempty vanishing subsums. In a block of $`b\ge2`$ terms, divide by the negative of one fixed term. The remaining $`b-1`$ monomial ratios lie in the image of $`\mathbb Z^s`$ under

~~~math
            e\longmapsto(\alpha^{(a-a_0)\cdot e})_{a\ne a_0}.
~~~

This multiplicative group has rank at most $`s`$, including rank zero when $`\alpha`$ is a root of unity. Minimality makes the normalized solution nondegenerate. For $`b>2`$ the unit-equation theorem bounds the number of possible tuples by $`\exp((6(b-1))^{3(b-1)}(s+1))`$. For $`b=2`$ there is at most one. Thus over all partitions there are at most

~~~math
             N=\operatorname{Bell}(M)
                   \exp\!\big(M(6M)^{3M}(s+1)\big)                  \tag{3}
~~~

choices of partition and all its ratio tuples. Here $`\operatorname{Bell}(M)`$ counts set partitions. The bound is uniform in the coefficients. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Fix one such choice realized by $`e^0`$. For every within-block difference $`h=a-a_0`$, all other realizations obey $`\alpha^{h\cdot(e-e^0)}=1`$. If $`\alpha`$ has infinite order, this forces $`h\cdot(e-e^0)=0`$. If it has finite order, that order is a multiple of $`q`$ by specialization. Also $`|h\cdot(e-e^0)|\le sD(L-1)<q`$. The same integer equality follows. Thus every realization lies in $`e^0+\Lambda`$, where

~~~math
                \Lambda=\{v\in\mathbb Z^s:h\cdot v=0
                                  \text{ for all these }h\}.
~~~

## Bounding the dimension after reduction

Let $`r`$ be the rank of $`\Lambda`$ and choose an integer basis $`v_1,\ldots,v_r`$. For each coordinate put $`w_i=((v_1)_i,\ldots,(v_r)_i)`$. In the original residue field substitute $`Z_i=x^{e_i^0}t^{w_i}`$, where $`t`$ has $`r`$ independent multiplicative coordinates. All monomials belonging to a given block in (2) acquire the same character of $`t`$, since their exponent differences annihilate $`\Lambda`$. Their coefficient sum at $`e^0`$ vanishes after reduction. Consequently $`F`$ vanishes identically on this parametrized translate of a torus. This step uses the actual coefficients $`c_a`$ in the residue field. No factorization of the lifted coefficient vector is needed.

The point $`t=(1,\ldots,1)`$ gives the retained incidence, so all the rational factors on this translate are defined and nonzero as rational functions. Their product on one side equals their product on the other. For every $`w_i\ne0`$, the factor $`f_i(x^{e_i^0}t^{w_i})`$ has a nonzero divisor on the torus over $`\overline{\mathbb F}_p`$. Indeed a finite nonzero zero or pole of $`f_i`$ pulls back to one or more translates of the kernel of the primitive character parallel to $`w_i`$, with nonzero multiplicity. A different zero or pole of the same $`f_i`$ has disjoint inverse image. Divisors from nonparallel directions have no common irreducible component. These assertions also hold for inseparable character powers: their multiplicities change while their primitive direction stays fixed.

The divisor of the product identity is zero. Every direction used by a nonzero $`w_i`$ must therefore occur in at least two of the $`s=2k`$ coordinate slots. There are at most $`k`$ directions. The $`w_i`$ span $`\mathbb Q^r`$ because the $`v_j`$ are independent, hence $`r\le k`$.

Projection to some $`r`$ coordinates is injective on $`e^0+\Lambda`$. In the chosen blocks at most $`m^r\le m^k`$ index tuples realize the fixed data. Summing over (3) and over all block choices gives (1) with

~~~math
                     K=N\big(1+\max(1,C)/\delta\big)^{2k}.
~~~

For the product-set inequality, at most $`2D`$ of the $`m`$ distinct inputs are zeros or poles of any one map. There are at least $`(m-2D)_+^k`$ retained tuples. Cauchy–Schwarz applied to the multiplicities of their products gives the claimed lower bound. The nonmonomial condition matters: taking all $`R_j(T)=T`$ uses only $`k(m-1)+1`$ possible exponent sums. The constants here depend on the number of factors. The argument gives no exponential lower bound for ordinary binary subset sums at the original width.

## Ordinary words with exactly a power of two nonzero digits

Let $`n=\lceil\log_2p\rceil`$ and fix $`k\ge1`$. For every sufficiently large $`n`$ and every $`x`$ of order at least $`n`$, at least $`c_k n^k`$ distinct residues have an ordinary binary representation on $`1,x,\ldots,x^{n-1}`$ using exactly $`2^k`$ positions. Each representation counted here contains the constant term and is obtained by expanding one product

~~~math
                         \prod_{j=1}^k(1+T^{i_j}).
~~~

Take $`m=\lfloor(n-1)/k\rfloor`$ and $`1\le i_j\le m`$. The degree is at most $`km\le n-1`$. Two different subsets of the factors produce the same exponent only if $`\sum_{j=1}^k h_j i_j=0`$ for some nonzero $`h\in\{-1,0,1\}^k`$. For each fixed $`h`$, the other $`k-1`$ indices determine the index at any one nonzero coefficient. At most $`(3^k-1)m^{k-1}`$ tuples fail this test. At most $`km^{k-1}`$ more have a vanishing factor at $`x`$, since the powers $`x^1,\ldots,x^m`$ are distinct. When $`m\ge2(3^k+k)`$, at least $`m^k/2`$ tuples remain. Each of their formal products has exactly $`2^k`$ coefficients equal to one.

Apply (1) with all $`R_j(T)=1+xT`$, degree one and $`C=2`$. Evaluating at $`x^{i_j-1}`$ gives the desired factors, and $`m\le n-1<2\log p`$. The number of equal ordered products among the retained tuples is at most $`K(k,1,2)m^k`$. Cauchy–Schwarz gives at least $`m^k/(4K(k,1,2))`$ distinct residues. For all sufficiently large $`n`$, $`m\ge n/(2k)`$, so one may take $`c_k=1/(4(2k)^k K(k,1,2))`$. The prescribed weight refers to the displayed representation. A residue may admit other binary representations.
