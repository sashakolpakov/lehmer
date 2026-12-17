# Two translates of a doubled six-site collision

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$. A signed collision is a nonzero sum of distinct powers with coefficients in $`\{-1,1\}`$ that evaluates to zero. Its span is the largest occupied exponent minus the smallest.

**Theorem.** Fix $`K>0`$. Suppose a signed collision has six occupied sites $`S`$, and a second signed collision is supported on $`2S\cup(b+2S)`$ for some integer $`b`$, where $`2S=\{2i:i\in S\}`$. If both collisions have span at most $`Kn`$, then $`Y_n(x)\ge\exp(c_K n)`$ for a constant $`c_K>0`$ independent of the prime and the displacement.

Over characteristic zero there is an absolute $`\delta>0`$ with the following property. If a nontorsion algebraic unit $`\alpha`$ with $`\log M(\alpha)<\delta`$ has a signed collision on six sites $`S`$, then all binary subset sums on $`2S\cup(b+2S)`$ are distinct for every $`b\in\mathbb Z`$. Here $`M`$ denotes Mahler measure. A shared site occurs once in the union.

## The rational identity for doubling

Suppose the characteristic-zero assertion fails along a sequence with $`\log M(\alpha)\to0`$. After translation and sign normalization the six-term factor theorem puts the six-site word in the form

~~~math
 W(T)=A(T^g)+\sigma T^m A^*(T^g),\qquad
 A(Y)=1+cY^u+eY^v,\qquad A^*(Y)=Y^v A(1/Y).
~~~

Here $`c,e,\sigma`$ are signs, $`0<u<v`$, $`\gcd(u,v)=1`$, $`g\ge1`$, and $`A`$ is nonreciprocal up to sign. Choose a root $`z`$ of a nonreciprocal irreducible factor of $`A`$. It is a nontorsion unit, $`A^*(z)\ne0`$, and Smyth's theorem gives $`M(z)\ge\theta`$, where $`\theta`$ is the real root of $`X^3-X-1`$. [Six-term reduction and the primitive root](every-binary-sum-on-two-translates-of-a-dilated-six-site-collision.md#the-two-triples-in-a-six-site-relation)

The polynomials $`A(Y)`$ and $`A(-Y)`$ have no common root. Coprimality leaves at least one odd exponent. If exactly one exponent is odd, subtraction gives a nonzero monomial. If both are odd, addition gives the constant two. Consequently $`\mathbb Q(z)=\mathbb Q(z^2)`$, since a second conjugate over $`\mathbb Q(z^2)`$ would be $`-z`$. Thus $`M(z^2)=M(z)^2\ge\theta^2>\sqrt3`$. Every nonempty signed part of either primitive triple has measure at most $`\sqrt3`$ by Jensen and Parseval, so it evaluates nontrivially at $`z^2`$.

This provides the nonvanishing input for the companion proof's displacement argument at dilation two. Each occupied site is assigned to one translate. After reflection or extraction of an upper shift each remaining expression has a nonempty first triple. One expression alone is excluded by its nonzero value over $`z`$ and the sparse relation bound. For two expressions the rank-one torus theorem and that bound identify their quotient with a monomial. Evaluation at every $`g`$th preimage of $`z`$ shows that $`g`$ divides the adjusted displacement. If no upper part remains, the identity already makes the original signed word formally zero. Otherwise in $`Y=T^g`$ it reads

~~~math
 S_1(Y)=Y^l S_2(Y),\qquad
 S_i(Y)=B_i(Y^2)+R(Y)^2 C_i(Y^2),\qquad R=-\sigma A/A^* .
~~~

Both $`B_i`$ are nonempty signed parts of $`\{0,u,v\}`$, and each $`C_i`$ is a signed part of $`\{0,v-u,v\}`$. Each $`S_i(z)=B_i(z^2)\ne0`$. The integer $`l`$ can have either sign. Define $`F(Y)=B_1(Y^2)-Y^l B_2(Y^2)`$. If $`F=0`$ identically, the upper difference also vanishes identically, contradicting the nonzero original signed word. Otherwise $`z`$ is at least a double root of $`F`$, since $`R(z)=0`$. [Displacement and rational-identity proof](every-binary-sum-on-two-translates-of-a-dilated-six-site-collision.md#removing-the-displacement)

## Even displacement

Write $`l=2k`$, so $`z^2`$ is a double root of $`J(X)=B_1(X)-X^kB_2(X)`$. Hence $`M(J)\ge M(z^2)^2\ge\theta^4>\sqrt8`$. Laurent monomial factors preserve measure and multiplicity at a nonzero root. For $`k=0`$, a polynomial on at most three sites cannot have a double root at a nontorsion unit. With three terms its value and first Euler derivative make the three evaluated terms proportional to a rational vector. A nonzero power of the root would be a rational unit. With fewer terms the same equations have zero kernel.

For $`k\ne0`$, two translates of the triple overlap in two sites only if two positive pair distances coincide. The three distances are $`u,v-u,v`$, so this requires $`v=2u`$. Otherwise one overlap contributes at most two beyond the six individual squares in the squared coefficient norm of $`J`$, giving $`M(J)\le\lVert J\rVert_2\le\sqrt8`$. When $`v=2u`$, coprimality gives $`(u,v)=(1,2)`$, and nonreciprocity gives $`A=1\pm Y-Y^2`$. Its root $`z`$ has measure equal to the golden ratio $`\varphi`$, so $`M(J)\ge\varphi^4>2\sqrt3\ge\lVert J\rVert_2`$ by the triangle inequality. This settles even $`l`$.

## Odd displacement

Let $`P`$ be the minimal polynomial of $`z`$. The double root gives $`P^2\mid F`$ in the integer Laurent polynomials. In characteristic two any root $`\tau`$ of $`\bar P`$ is nonzero and annihilates both $`\bar F`$ and its derivative. The derivative is $`Y^{l-1}\bar B_2(Y^2)`$, so Frobenius gives $`\bar B_1(\tau)=\bar B_2(\tau)=0`$. Also $`\bar A(\tau)=0`$. No nonempty proper part of $`1+Y^u+Y^v`$ can vanish there, since either that part or its complement is a monomial. Thus both lower masks use all three sites. If $`v=2u`$, opposite parities give $`M(F)\le\sqrt6<\varphi^2`$, contradicting its double root at $`z`$. Henceforth the three pair distances are distinct.

First suppose both lower masks have mixed signs. For variable $`Y`$ put $`s=cY^u`$, $`t=eY^v`$, and $`r=1+s+t=A(Y)`$. Squaring removes the seed signs, so up to an overall sign the three mixed possibilities for $`B_i(Y^2)`$ have the following exact decompositions $`M+rD`$.

| Mask | $`M`$ | $`D`$ | $`D/M`$ at $`z`$ |
| --- | --- | --- | --- |
| $`1+s^2-t^2`$ | $`-2s`$ | $`1+s-t`$ | $`t/s`$ |
| $`1-s^2+t^2`$ | $`-2t`$ | $`1+t-s`$ | $`s/t`$ |
| $`1-s^2-t^2`$ | $`2st`$ | $`1-s-t`$ | $`1/(st)`$ |

In the last column $`s,t`$ take their values at $`z`$, where $`s+t=-1`$. Restoring the overall signs to each $`M,D`$, the equality $`F(z)=0`$ gives $`M_1(z)=z^lM_2(z)`$. Both monomials have coefficient $`\pm2`$ and $`z`$ is nontorsion, so $`M_1(Y)=Y^lM_2(Y)`$ identically. Hence $`F=r(D_1-Y^lD_2)`$. The zero of $`r`$ at $`z`$ is simple. Otherwise $`us+vt=0`$ together with $`s+t=-1`$ makes $`s,t`$ rational units, impossible for signed positive powers of $`z`$. A double zero of $`F`$ now forces equality of the two last-column values. They are pairwise distinct. Equality of the first two gives $`t=\pm s`$, contrary to $`s+t=-1`$ and integrality. Either other equality forces $`t^2=1`$ or $`s^2=1`$. Thus the rows coincide and the monomial identity gives $`l=0`$, contradicting odd parity.

It remains to treat a lower mask with constant sign. If both have constant sign, they are equal up to sign and $`F(z)=0`$ gives $`z^l=\pm1`$. Otherwise exchange the labels if necessary. Multiply each entire expression by a sign so that $`B_1`$ is all plus and $`B_2`$ has two plus signs and one minus sign. Write the relation after normalization as $`S_1=\eta Y^l S_2`$ with $`\eta=\pm1`$. At $`Y=1,-1`$ the denominator of $`R`$ is an odd sum of signs and $`R(Y)^2=1`$. Thus $`S_i(-1)=S_i(1)`$, and odd parity forces $`S_i(1)=0`$ for both $`i`$.

On the unit circle $`|R|=1`$ wherever defined. The squared moduli of $`B_1(Y^2)-\eta Y^lB_2(Y^2)`$ and $`C_1(Y^2)-\eta Y^lC_2(Y^2)`$ agree there as trigonometric polynomials. Their constant Fourier coefficients count occupied sites because the two supports have opposite parities. Thus both upper masks also use all three sites. Vanishing at one makes $`C_1`$ all minus and $`C_2`$ all minus with one plus sign. Averaging the squared-modulus identity at $`Y`$ and $`-Y`$ removes the cross terms. With $`X=Y^2`$ it gives

~~~math
 |B_1(X)|^2+|B_2(X)|^2=|C_1(X)|^2+|C_2(X)|^2,\qquad |X|=1.
~~~

On each side the only nonzero positive Fourier index is the distance between the two sites whose signs agree in the mixed mask. Pairs involving its exceptional site cancel against the constant-sign mask. Since the three distances are distinct, the exceptional site of $`C_2`$ is the reflection in $`j\mapsto v-j`$ of that of $`B_2`$. Consequently $`C_i(X)=-X^v B_i(1/X)`$ for both $`i`$. Using $`R(1/Y)=1/R(Y)`$ gives

~~~math
 S_i(1/Y)=-Y^{-2v}R(Y)^{-2}S_i(Y).
~~~

Their nonzero quotient is invariant under inversion. Since it equals $`\eta Y^l`$, this forces $`l=0`$. The contradiction proves the characteristic-zero assertion.

## Return to the prime field

Along a hypothetical sequence with $`w=\ln Y_n(x)/n\to0`$, the all-prime inverse estimate supplies a common nontorsion algebraic unit reducing to $`x`$ with degree $`d=o(n)`$ and $`H=\log M(\alpha)\le w+o(w)`$. If a witness of span $`L`$ fails to vanish at that unit, after translating its support its nonzero norm is divisible by $`p`$ and has logarithm at most $`d\ln12+LH`$. Under $`L\le Kn`$ this is $`o(n)<\ln p`$. Both witnesses therefore lift, contradicting the characteristic-zero assertion. More generally, if $`L`$ is the larger of their two spans along any sequence with $`w\to0`$, these inequalities give $`\liminf Lw/\ln p\ge1`$. [Common lift and norm transfer](every-binary-sum-on-two-translates-of-a-dilated-six-site-collision.md#transfer-at-the-original-prime)
