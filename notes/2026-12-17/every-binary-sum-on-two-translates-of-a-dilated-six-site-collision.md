# Every binary sum on two translates of a dilated six-site collision

Let $`n=\lceil\log_2 p\rceil`$ for a prime $`p`$, let $`x\in\mathbb F_p^\times`$ have order at least $`n`$, and let $`Y_n(x)`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$. Write $`qS=\{qi:i\in S\}`$ for dilation of a set of integer exponents. Its span is its largest exponent minus its smallest.

**Theorem.** Fix an integer $`q\ge3`$ and a real $`K>0`$. Suppose six distinct sites $`S`$ admit a relation $`\sum_{i\in S}\epsilon_i x^i=0`$ with all $`\epsilon_i\in\{-1,1\}`$. If two different subsets of $`qS\cup(b+qS)`$ give the same sum at $`x`$ for an integer $`b`$, and both the original relation and the difference of these two subsets have span at most $`Kn`$, then

~~~math
                      Y_n(x)\ge \exp(c(q,K)n)
~~~

for some $`c(q,K)>0`$. In particular, if the whole union has span at most $`Kn`$ and the rate is below this bound, every one of the $`2^{|qS\cup(b+qS)|}`$ sums is distinct. A site in both translates counts once. The displacement may vary with the prime.

We prove the characteristic-zero statement first. For fixed $`q\ge3`$ there is a $`\delta_q>0`$ such that, at a nontorsion algebraic unit $`\alpha`$ with $`\log M(\alpha)<\delta_q`$, the existence of the signed six-site relation on $`S`$ makes every union $`qS\cup(b+qS)`$ dissociated for every integer $`b`$. Here dissociated means that all its binary subset sums are distinct. There is no span restriction in this statement.

## The two triples in a six-site relation

Suppose there were counterexamples with $`H=\log M(\alpha)\to0`$. Translating the six sites and normalizing the constant sign, the six-term factor theorem gives, along the sequence after discarding finitely many terms,

~~~math
 W(T)=A(T)+\sigma T^m A^*(T),\qquad
 A(T)=1+cT^a+eT^D,\qquad A^*(T)=T^D A(T^{-1}).
~~~

Here $`c,e,\sigma`$ are signs, $`0<a<D<m`$, the seed $`A`$ is nonreciprocal up to sign, and $`D\le35\deg(\alpha)`$. Write $`h(\alpha)=H/\deg(\alpha)`$ for the absolute logarithmic height. In particular $`Dh(\alpha)\to0`$. The common zeros of $`A,A^*`$ are torsion, since $`A-eA^*=c(T^a-eT^{D-a})`$ is a nonzero binomial or monomial. Hence $`\alpha^m=R(\alpha)`$, where $`R=-\sigma A/A^*`$. [Six-term factor theorem and degree bound](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md)

Put $`g=\gcd(a,D)`$, $`u=a/g`$, $`v=D/g`$ and $`A_0(Y)=1+cY^u+eY^v`$. This primitive seed is also nonreciprocal up to sign, so it has a nonreciprocal irreducible factor. Take a root $`z`$ of that factor. It is a nontorsion unit and $`M(z)\ge\theta`$, where $`\theta=1.3247\ldots`$ is the real root of $`X^3-X-1`$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

On any circle about zero the primitive seed has at most two roots. Indeed $`cz^u+ez^v=-1`$ prescribes the complex summands up to conjugation from their two lengths, and their powers determine $`z`$ since $`\gcd(u,v)=1`$. The conjugates of $`z`$ over $`\mathbb Q(z^q)`$ have the same modulus, giving $`[\mathbb Q(z):\mathbb Q(z^q)]\le2`$. For $`q=3`$ the degree is one. Otherwise $`z,\xi z`$ both solve the seed equation for a primitive cube root $`\xi`$. If $`\xi^u=\xi^v`$, their common value is nontrivial by coprimality, contradicting the fixed constant term. If they differ, the two linear equations put $`z^u,z^v`$, and hence $`z`$, in $`\mathbb Q(\xi)`$. All units of that imaginary quadratic field are torsion.

The height identity $`h(z^q)=qh(z)`$ now gives $`M(z^q)\ge\theta^{q/2}>\sqrt3`$ for $`q\ge4`$ and $`M(z^3)\ge\theta^3>\sqrt3`$. Every nonzero signed polynomial of at most three terms has measure at most $`\sqrt3`$ by Jensen and Parseval. Consequently, at every $`z_0`$ with $`z_0^g=z`$, each nonempty signed part $`B`$ of either triple on $`\{0,a,D\}`$ or $`\{0,D-a,D\}`$ has $`B(z_0^q)\ne0`$. All its exponents are multiples of $`g`$. Also $`R`$ vanishes at every such $`z_0`$ and has no pole there.

## Removing the displacement

Take a nonzero signed word on the union that vanishes at $`\alpha`$. Assign each occupied site to exactly one translate containing it. After assigning signs, the equality compares two expressions of the shape $`B(T^q)+T^{qm}C(T^q)`$, with a factor $`T^b`$ on the second. Here $`B,C`$ use parts of the lower and upper triples respectively. If an expression uses only its upper triple, take out $`T^{qm}`$ and absorb it into the displacement. Each nonempty expression then has a nonempty first triple. Write the adjusted displacement as $`b'`$ and the corresponding rational functions as

~~~math
             S_i(T)=B_i(T^q)+R(T)^q C_i(T^q).
~~~

For the cubic argument we choose the orientation so that, if either $`C_i`$ is nonzero, both $`B_i`$ lie on the lower support $`\{0,a,D\}`$. Indeed, if both expressions originally use lower sites there is nothing to change. If they both use upper sites, reflect the entire exponent word in $`j\mapsto q(m+D)-j`$ and use $`\alpha^{-1}`$. Reflection interchanges the triples of each copy, sends $`b`$ to $`-b`$, and preserves the normalized six-site support. Its signed relation also holds at $`\alpha^{-1}`$ because $`W`$ is reciprocal up to sign. The only other possibility for two nonempty expressions is that one uses just the lower triple and the other just the upper. In that case both $`C_i`$ vanish after taking out the upper shift.

Each $`S_i`$ from a nonempty expression is nonzero at $`z_0`$. Its numerator over $`(A^*)^q`$ has bounded coefficient one-norm for fixed $`q`$ and degree $`O_q(D)`$. It is also nonzero at $`\alpha`$ for all sufficiently late inputs. We use here the sparse relation bound: a nonzero polynomial of span $`N`$ and bounded coefficient one-norm vanishing at a nontorsion algebraic unit satisfies $`Nh(\alpha)\ge c>0`$, with $`c`$ depending only on that bound. This already excludes a word supported on just one of the two translates. With both expressions nonempty the equality is $`\alpha^{b'}=S_1(\alpha)/S_2(\alpha)`$. [Sparse relation bound and angular mean-square proof](../2026-12-14/when-two-six-term-collisions-force-exponential-growth.md#from-an-equality-at-one-root-to-a-rational-identity)

Use low coordinates $`U=T^a,V=T^D`$. In them the ratios $`R,S_1/S_2`$ are fixed rational functions from a finite list depending only on $`q`$ and the signs and masks: the reversed middle term is $`V/U`$. The closure of their joint graph over the open set where both are defined and nonzero is irreducible of codimension two in the four-dimensional algebraic torus. It contains the rank-one point $`(\alpha^a,\alpha^D,\alpha^m,\alpha^{b'})`$. The Bombieri–Masser–Zannier rank-one theorem supplies a nonzero integer relation among the four exponents with coefficients bounded in terms of the graph. If the relation uses only the first two, the pair $`(a,D)=g(u,v)`$ has bounded primitive direction $`(u,v)`$. Use the joint graph again with $`U=Z^u,V=Z^v`$. The marked point ensures the open set is nonempty; the graph now has codimension two in the three-dimensional torus. A relation involving only $`g`$ is impossible. The finitely many graphs therefore give bounded integers $`h,k`$, not both zero, and

~~~math
 L=hm+kb',\qquad |L|=O_q(D),\qquad
 \alpha^L=R(\alpha)^h(S_1(\alpha)/S_2(\alpha))^k .
~~~

The theorem gives no restriction on the size of $`b'`$ in advance. [Amoroso, Leroux and Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

Clearing the denominators of this last equality, and shifting any negative exponents, gives a polynomial of span $`O_q(D)`$ and bounded coefficient one-norm. The same sparse relation bound turns the equality into a rational identity in $`T`$. Taking its order at $`z_0`$ gives $`h=0`$, because $`R(z_0)=0`$ and both $`S_i(z_0)\ne0`$. Thus $`k\ne0`$, $`L=kb'`$, and $`(T^{-b'}S_1/S_2)^k=1`$. This rational function is constant and has value one at $`\alpha`$. In particular

~~~math
 B_1(T^q)-T^{b'}B_2(T^q)
             =-R(T)^q\big(C_1(T^q)-T^{b'}C_2(T^q)\big).                 \tag{1}
~~~

If both $`C_i`$ vanish, (1) is already equality of the two formal expressions. Otherwise the reflection choice above puts both $`B_i`$ on $`\{0,a,D\}`$. At every $`g`$th root of $`z`$, their evaluations are nonzero and their ratio is the same, since all their exponents are multiples of $`g`$. Equation (1) therefore gives $`g\mid b'`$. Put $`l=b'/g`$. The left side in the primitive variable $`Y=T^g`$ is

~~~math
              F(Y)=U_1(Y^q)-Y^l U_2(Y^q),
              \qquad \mathop{\mathrm{supp}} U_i\subseteq\{0,u,v\}.        \tag{2}
~~~

By (1), either $`F=0`$ or $`z`$ is a root of multiplicity at least $`q`$: the factor multiplying $`R^q`$ is regular at $`z_0\ne0`$, and the change $`Y=T^g`$ is unramified there.

## The multiplicity contradiction

A rational Laurent polynomial with $`k\ge2`$ nonzero terms cannot vanish to order $`k-1`$ or higher at a nontorsion algebraic unit. In fact the first $`k-1`$ Euler derivatives, starting with order zero, give a Vandermonde system on the distinct integer exponents. Its one-dimensional kernel is defined over $`\mathbb Q`$ and the entries of the kernel vector are the nonzero terms evaluated at the root. Their pairwise ratios would be rational, making a nonzero power of the unit a rational unit, hence $`\pm1`$. A monomial has no nonzero root.

For $`q\ge4`$ this excludes every nonzero $`F`$ in (2) with at most five terms. With six terms the supports are disjoint, so $`M(F)\le\sqrt6`$. A root of multiplicity $`q`$ gives $`M(F)\ge M(z)^q\ge\theta^4>\sqrt6`$, also impossible. For Laurent polynomials one first removes a monomial; multiplicity and measure at issue are unchanged.

For $`q=3`$ and $`3\mid l`$, write $`F(Y)=J(Y^3)`$. The unit $`z^3`$ would be a triple root of $`J`$, giving $`M(J)\ge M(z^3)^3\ge\theta^9`$, whereas the triangle inequality in coefficient two-norm gives $`M(J)\le2\sqrt3`$. For $`3\nmid l`$ the two supports in (2) are disjoint. If there are at most five terms, $`M(F)\le\sqrt5<\theta^3`$. In the remaining case both $`U_i`$ use all three sites. Let $`P_z`$ be the monic minimal polynomial of $`z`$. A triple root gives $`P_z^3\mid F`$ in the integer Laurent polynomial ring. In characteristic three, any root $`\tau`$ of $`\bar P_z`$ is nonzero and annihilates $`\bar F`$ and its derivative. The derivative is $`-lY^{l-1}\bar U_2(Y^3)`$. Frobenius thus gives

~~~math
             \bar U_1(\tau)=\bar U_2(\tau)=\bar A_0(\tau)=0 .
~~~

Any full signing of the primitive triple distinct from $`\pm A_0`$ differs from $`A_0`$, up to sign, at just one site. That difference is a monomial with coefficient $`\pm2`$, which cannot vanish at $`\tau`$ in characteristic three. Therefore $`U_i=\pm A_0`$ over the integers. But $`F(z)=\pm A_0(z^3)(1\pm z^l)\ne0`$, since $`3\nmid l`$, $`z`$ is nontorsion, and $`M(z^3)>\sqrt3`$. This excludes the last case.

We have proved $`F=0`$. Equation (1) then forces the upper difference to vanish identically as well. Replacing $`R^q`$ by $`T^{qm}`$ preserves the equality. Restoring any upper shift or reflection makes the original signed word identically zero, contrary to the assignment of its distinct occupied sites. This proves the characteristic-zero assertion.

## Transfer at the original prime

If the asserted exponential bound failed, there would be a sequence with $`v=(\ln Y_n(x))/n\to0`$ and $`p\to\infty`$; bounded primes have $`Y_n(x)\ge2`$. The negative log of the largest fair-word atom divided by $`n`$ is at most $`v`$. The all-prime inverse bound gives a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, with $`d=\deg\alpha=o(n)`$ and $`H=\log M(\alpha)\to0`$. For either signed witness remove its lowest monomial and call the resulting polynomial $`G`$. Its coefficient one-norm is at most twelve, and its degree is bounded by the span of the corresponding witness. A nonzero norm would satisfy

~~~math
  \ln|\mathop{\mathrm{Norm}}_{\mathbb Q(\alpha)/\mathbb Q} G(\alpha)|
             \le d\ln12+KnH=o(n)<\ln p .
~~~

Reduction to $`G(x)=0`$ would make this integer divisible by $`p`$. Thus both relations hold at the same $`\alpha`$, contradicting the characteristic-zero result. The exponent depends only on the dilation and the span constant. The second witness may occupy any subset of the union. [All-prime lift, equation (2)](../2026-12-15/when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md#a-lift-using-the-observed-largest-atom)

The same norm argument gives a span threshold without a fixed $`K`$. Write $`L`$ for the larger of the two witness spans. Along any sequence carrying both witnesses with $`v\to0`$, the inverse estimate gives $`H\le v+O(e^{-c/v})`$ for a common lift with $`d=o(n)`$. The characteristic-zero theorem ensures at least one witness has nonzero norm. For this witness, $`\ln p\le d\ln12+LH`$. Therefore $`\liminf Lv/\ln p\ge1`$. [Joint height and degree estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
