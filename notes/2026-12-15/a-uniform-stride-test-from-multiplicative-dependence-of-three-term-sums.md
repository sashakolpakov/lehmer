# A uniform stride test for products of three-term ordinary sums

Write $`F(T)=1+T+T^3`$. At an odd prime $`p`$, let $`x`$ have order $`r\ge n=\lceil\log_2 p\rceil`$. Let $`Y`$ count distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Fix positive integers $`m,Q,B`$ and a positive real number $`C`$. There is a constant $`c=c(m,Q,B,C)>0`$ with the following property at every sufficiently large prime.

Take any stride $`i`$ for which

~~~math
              qi\equiv a\pmod r,\qquad 1\le q\le Q,\qquad 0<|a|\le Cn .
~~~

Suppose either a value $`F(x^{ij})`$ vanishes at $`1\le j\le m`$, or there is a relation

~~~math
          x^u\prod_{j=1}^m F(x^{ij})^{b_j}=1,\qquad
          |u|\le Cn,\qquad 0<\sum_j |b_j|\le B
~~~

among nonzero values. Then **$`Y>e^{cn}`$ at this same multiplier**. At $`q=1`$ this includes every positive stride $`i\le Cn`$ without any primality condition. When $`3mi<n`$ all the tested factors are ordinary three-site subsets of the original word. At $`q=2`$ the theorem also applies around half the order, including strides $`i=(r+a)/2`$ much larger than the word, when this is integral. The width used in $`Y`$ is the same in both cases.

For example, for every $`1\le i<n/3`$, any equality $`1+x^i+x^{3i}=x^u`$ with $`|u|\le 2n`$ gives a uniform positive exponent. At the analogous stride near half the order the conclusion still holds whenever $`0<|2i-r|\le n`$. The first test really occurs at high orders: every residue root of $`x^2-x-1`$ satisfies $`1+x+x^3=x^4`$, and at every sufficiently large such prime its order exceeds $`n`$ by the norm bound for powers of the golden ratio. [Golden-ratio words and the order bound](the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#exact-comparison-at-every-prime-for-small-indices)

## Two independent relations on a curve

For a root of unity $`\eta`$, parametrize a curve in a multiplicative torus by

~~~math
       \Big(t,\big(F(t^j)\big)_{1\le j\le m},
                     \big(F((\eta/t)^j)\big)_{1\le j\le m}\Big),
~~~

restricting to parameters where the coordinates are defined and nonzero. Its closure in the torus is an irreducible algebraic curve defined over the algebraic numbers. It lies in no translate of a proper algebraic subtorus.

Indeed the real cubic $`F`$ is irreducible by the rational root test. Its derivative is positive on the real axis and its real root has modulus $`\rho<1`$. The other two roots have modulus $`\rho^{-1/2}>1`$. Its Galois group is $`S_3`$ since it is transitive and complex conjugation interchanges precisely two roots. No ratio of distinct roots is torsion: a Galois automorphism sends the numerator to the real root and the denominator to a nonreal one, giving modulus different from one. If $`f,g`$ are roots of $`F`$, then $`f^k g^j`$ cannot be torsion at positive integers $`k,j`$. For $`f=g`$ use their moduli. Otherwise take the automorphism fixing $`f`$ and exchanging the other two roots and divide the resulting relation by the original one. This would give a torsion ratio between distinct roots.

The functions $`F(t^j)`$ for different positive $`j`$ have disjoint zeros because the radii $`\rho^{1/j}`$ and $`\rho^{-1/(2j)}`$ do not recur. The same holds after applying $`t\mapsto\eta/t`$. A zero shared by the two lists would give $`f=t^j`$ and $`g=(\eta/t)^k`$, hence $`f^k g^j=\eta^{jk}`$, also impossible. Thus in any multiplicative relation that is constant as a rational function, taking orders at zeros gives zero exponent at every coordinate except possibly $`t`$. Its exponent must then also be zero. This proves the assertion about cosets.

The theorem of Bombieri, Masser and Zannier for a curve over the algebraic numbers outside proper cosets gives only finitely many points lying in the union of algebraic subgroups of codimension at least two. It suffices that two linearly independent integer characters take value one, since saturating the character lattice has finite index and a further power removes torsion. For the stated finiteness one may equivalently use the theorem allowing points close to such subgroups. As $`t`$ is the first coordinate, the set of parameters giving such intersections is finite. Add to this list the finite set of zeros of the coordinate functions in the punctured line. [Habegger, Theorem 1 on the Bogomolov property for curves modulo algebraic subgroups](https://www.numdam.org/item/BSMF_2009__137_1_93_0/) · [Habegger's statement of Maurin's exact-intersection theorem](https://zilberpink-2012.imj-prg.fr/Habegger.pdf#page=4)

## All powers of a small reciprocal unit

Fix $`m,Q`$. There exists $`h_{m,Q}>0`$ such that the following holds for any reciprocal nontorsion algebraic unit $`\alpha`$ with $`H=\log M(\alpha)<h_{m,Q}`$. For every integer $`a\ne0`$, every $`1\le q\le Q`$ and every solution $`z^q=\alpha^a`$, all of $`F(z^j)`$ for $`1\le j\le m`$ are nonzero and they are multiplicatively independent together with $`\alpha`$.

There is an automorphism of the algebraic closure over the rationals sending $`\alpha`$ to $`\alpha^{-1}`$ by reciprocity. It sends $`z`$ to $`\eta/z`$ for some $`\eta^q=1`$. If $`\alpha^u\prod_jF(z^j)^{b_j}=1`$ with some $`b_j\ne0`$, raise to power $`a`$ to obtain a relation involving $`z`$ and the first list. Applying the automorphism to this relation supplies a relation on $`z,F((\eta/z)^j)`$ up to a root of unity, removed by taking a power $`q`$. The two integer characters are independent because their nonzero coordinates off the first are on disjoint lists. A relation supported solely on $`\alpha`$ is excluded by nontorsion. Consequently, if any failure occurs, $`z`$ is on one of the finitely many lists from the curve calculation for $`\eta^q=1`$ and $`1\le q\le Q`$. It is a nontorsion unit since $`\alpha^a=z^q`$ is one.

For each possible $`z,q`$ put $`\gamma=z^q`$ and $`K=\mathbb Q(\gamma)`$. Let $`A`$ be the content of $`\gamma`$ in the free part of the unit group of $`K`$, the positive greatest common divisor of its coordinates in an integral basis of that group. If $`\alpha^a=\gamma`$, take $`e=[\mathbb Q(\alpha):K]`$. The relative norm of $`\alpha`$ is a unit whose $`a`$th power is $`\gamma^e`$, so $`|a|`$ divides $`Ae`$. The height identity gives $`H=e\log M(\gamma)/|a|\ge\log M(\gamma)/A>0`$. Take the minimum of these finitely many bounds or any positive constant if the list is empty. This proves the asserted independence uniformly even as $`a`$ varies. This argument does not compute the constant.

## Cost at a single prime

Suppose along a sequence of eligible primes that $`g=\log(Y)/n\to0`$. The all-prime inverse gives a monic irreducible reciprocal nontorsion unit polynomial $`P`$ marked at $`x`$ of degree $`d`$ and log measure $`H`$, with $`H\le(1+o(1))g`$ and $`d/n\le(1+o(1))g/\log(1/g)`$. Reciprocity for small $`H`$ also follows from Smyth's nonreciprocal bound. These bounds apply to the original binary width. [All-prime inverse, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

If the asserted multiplicative relation occurs, cross multiply its positive and negative parts. At a root $`\alpha`$ of $`P`$ form the product of the resulting differences over all $`z`$ with $`z^q=\alpha^a`$. This is an algebraic integer in $`\mathbb Q(\alpha)`$ by symmetry in the roots of a monic polynomial; negative powers of $`\alpha`$ are integral as well. Every factor is nonzero by the uniform independence theorem. The rational norm of this product is divisible by $`p`$: the homomorphism sending $`\alpha`$ to $`x`$ in the power order also sends $`\alpha^{-1}`$ to $`x^{-1}`$, and $`x^i`$ is one root of the specialized equation where the difference vanishes. For $`t=\sum_j|b_j|`$ we obtain

~~~math
         \log p\le qd(\log2+t\log3)+(q|u|+3m|a|t)H.                \tag{1}
~~~

Indeed $`|F(w^j)|\le3\max(1,|w|)^{3j}`$, while at a conjugate $`y`$ of $`\alpha`$ every root of $`z^q=y^a`$ has modulus $`|y|^{a/q}`$. The sum of the positive logarithms over the conjugates is $`H`$ for $`\alpha`$ and for $`\alpha^{-1}`$. The zero-factor test uses the same argument with the norm of the product of $`F(z^j)`$ itself and the bound at $`t=1,u=0`$. For fixed $`m,Q,B,C`$, the right side of (1) is $`o(n)`$, contradicting $`\log p\sim n\log2`$. This proves the every-prime assertion by contradiction.

There is a growing-length version. For any fixed $`m,Q`$ and $`v=\log(1/g)`$, relations along such a slow sequence must satisfy

~~~math
   \log2\le (1+o(1))
       \left(q(t\log3+\log2)g/v+(q|u|+3m|a|t)g/n\right).
~~~

For instance, with $`q=1`$ and $`|u|=O(n)`$, even at strides $`i=O(n/v)`$ the least relation length $`t`$ is bounded below by a positive constant times $`v/g`$, uniformly for the specified stride range. At strides $`i=O(n)`$ (1) still gives a lower bound of order $`1/g`$. These estimates keep the integer relation length and its stride as separate costs.

## An explicit four-term bound at the ordinary and half-order strides

For the single equation $`F(x^i)=x^u`$ with $`|u|\le 2n`$, the conclusion improves to **$`Y>e^{n/55}`$** whenever $`x^i=\pm x^a`$ with $`0<|a|\le n/2`$. This includes the half-order shifts $`i=r/2+a`$ at even order. Under the opposite support inequality the fixed-scale inverse would give a marked reciprocal unit $`\alpha`$ with $`d\le(\log p)/12`$ and $`H<0.019`$. The equality $`F(\pm x^a)=x^u`$ lifts to $`F(\pm\alpha^a)=\alpha^u`$: after removing a monomial its signed polynomial has coefficient one-norm at most four and span at most $`3|a|+|u|\le3.5n`$. The logarithmic norm of a nonzero native value is at most $`d\log4+3.5nH<\log p`$ for all large $`p`$. Put $`y=\pm\alpha^a`$. Inversion sends $`y`$ to $`1/y`$, so it would give $`F(y)F(1/y)=1`$. But direct multiplication gives

~~~math
                F(y)F(1/y)-1=(1+y)(1+y^2)(1+y^3)/y^3.
~~~

Consequently $`y`$ would be torsion, contrary to $`a\ne0`$. This explicit exponent uses only the fixed-scale inverse and the displayed identity. [Fixed-scale lift and norm bound](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)
