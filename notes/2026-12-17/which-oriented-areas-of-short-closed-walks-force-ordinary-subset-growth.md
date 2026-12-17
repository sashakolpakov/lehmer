# Which oriented areas of short closed walks force ordinary subset growth

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. Choose a stride $`b\ge1`$, put $`y=x^b`$, and assume $`y\ne y^{-1}`$. For an integral word $`u=(u_0,\ldots,u_s)`$ write $`U(T)=\sum_i u_iT^i`$. We use nonzero words trimmed to their first and last nonzero coefficients. Translating a word preserves closure and its area. The two conditions for a closed walk and its normalized doubled oriented area are

~~~math
 U(y)=U(y^{-1})=0,\qquad
 D_y(u)=\sum_{i\lt j}u_i u_j\frac{y^{i-j}-y^{j-i}}{y-y^{-1}} .
~~~

These are the closure and determinant-area formulas for the steps $`u_i(y^i,y^{-i})`$ in their time order. Take a nonempty list of closed words and set

~~~math
 h=\max_u\deg U,\qquad
 K=\sum_u\|u\|_1^2,\qquad B=\sum_u(u_0^2+u_{\deg U}^2).
~~~

**Theorem.** Suppose the total area in the prime field equals $`a/c`$, where $`a,c`$ are coprime integers, $`c\ge1`$ and $`p\nmid c`$. Either of the following arithmetic conditions suffices:

* $`c>1`$, with arbitrary numerator.
* $`c=1`$ and $`|a|\le B`$.

If $`b(h+1)\le32n`$ and $`cK+2|a|\le e^{12}`$, then $`Y_n(x)>\exp(n/55)`$. In particular, total area **zero** suffices. For that value the span bound improves to $`bh\le32n`$. The stride may grow with the prime. For a family of $`k`$ signed words with endpoints of magnitude one the excluded integers include the whole interval $`[-2k,2k]`$.

The theorem concerns the ordinary subset sums at the original multiplier $`x`$. Earlier work certified total area one by a bordered-path matrix. Here the inverse of a finite path matrix gives both the zero and the interval, and also handles nonintegral rationals. [Earlier area-one criterion](a-quadratic-identity-between-ordinary-interval-sums-that-forces-exponential-growth.md#a-condition-on-closed-walks-formed-from-the-powers-themselves)

## The area at an algebraic unit

Consider a complex number $`z`$ with $`|z|\ne1`$ at which every $`U(z)=U(z^{-1})=0`$. Set $`t=z+z^{-1}`$. For a word of degree $`s`$ let $`J`$ be the adjacency matrix of the path on sites $`0,\ldots,s`$. The polynomial

~~~math
 W(T)=\frac{T U(T)}{T^2-tT+1}
~~~

has coefficient vector $`w`$ supported on $`1,\ldots,s-1`$, since the denominator divides $`U`$. Coefficient comparison in $`(T+T^{-1}-t)W=U`$ gives $`(J-tI)w=u`$, with $`w_1=u_0`$ and $`w_{s-1}=u_s`$. Closure implies $`s\ge2`$. For $`A_u(T)=\sum_{i,j}u_i u_j T^{|i-j|}`$ one has

~~~math
 A_u(z)+A_u(z^{-1})=2U(z)U(z^{-1}),\qquad
 A_u(z)=-(z-z^{-1})D_z(u).
~~~

Also $`A_u(z)=(z-z^{-1})u^{\mathsf T}w`$. Indeed on all integer sites convolution with $`z^{|i-j|}`$ sends $`(J-tI)w`$ to $`(z-z^{-1})w`$, by the recurrence away from $`i=j`$ and its single diagonal term. All convolutions against $`w`$ have finite support in the summation variable. Because the real symmetric matrix $`J`$ has spectrum in $`[-2,2]`$ and $`t\notin[-2,2]`$, this proves

~~~math
 D_z(u)=u^{\mathsf T}(tI-J)^{-1}u.                                      \tag{1}
~~~

If $`\Im t\ne0`$, the imaginary part in (1) equals $`-(\Im t)\|(tI-J)^{-1}u\|_2^2`$. Every word contributes the same strict sign. If $`t>2`$ then (1) also equals $`w^{\mathsf T}(tI-J)w`$. Extending $`w`$ by zero gives

~~~math
 D_z(u)=(t-2)\|w\|_2^2+\sum_{i\in\mathbb Z}(w_{i+1}-w_i)^2
        >u_0^2+u_s^2 .
~~~

The two boundary edges contribute the displayed endpoint squares even when $`s=2`$. For $`t<-2`$ conjugate $`J`$ by the alternating-sign diagonal matrix, which sends $`J`$ to $`-J`$. The same argument gives $`-D_z(u)>u_0^2+u_s^2`$. Hence a real total area at such an embedding has absolute value strictly greater than $`B`$.

Finally, if $`z`$ is an algebraic unit, each $`D_z(u)`$ is an algebraic integer. Indeed $`(z^k-z^{-k})/(z-z^{-1})`$ is an integer polynomial in $`t`$ for each positive $`k`$ by the two-step recurrence. Thus a rational total area for an algebraic unit must be an integer. Together these arguments exclude all the targets in the theorem at an off-circle embedding.

## Transfer to the original prime

For $`n\le255`$, adding each nonzero direction gains at least one residue until saturation, so $`Y_n(x)\ge\min(p,n+1)>\exp(n/55)`$. Assume $`n\ge256`$ and $`g=\ln Y_n(x)/n\le1/55`$. The fixed-scale inverse theorem gives a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, $`d=\deg P\le(\ln p)/12`$ and $`H=\ln M(P)<3/160`$. The height bound makes $`P`$ reciprocal by Smyth's theorem. [Fixed-scale inverse and constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Use the integer polynomials $`U(T^b)`$ and $`Q(T^b)`$, where

~~~math
 Q(T)=cT\sum_u A_u(T)+a(T^2-1).
~~~

Every one vanishes at $`x,x^{-1}`$ in the prime field. For $`Q`$ this follows from closure and the area identity at both $`y`$ and $`y^{-1}`$. Each polynomial has degree at most $`b(h+1)`$ and coefficient one-norm at most $`K'=cK+2|a|`$. In the zero case use $`Q=\sum_u A_u`$ and degree $`bh`$. The polynomials cannot all be divisible by $`P`$. Some root $`\alpha`$ of the nontorsion unit polynomial has $`|\alpha|>1`$ by Kronecker's theorem. Divisibility of the words would give closure at $`z=\alpha^b`$ and $`z^{-1}`$ by reciprocity. Divisibility of $`Q(T^b)`$ would then give the excluded characteristic-zero value $`a/c`$ for their total area.

Take a polynomial from the list with nonzero resultant against $`P`$. The two distinct common roots modulo $`p`$ give nullity at least two for multiplication by that polynomial on $`\mathbb F_p[T]/P`$. Thus $`p^2`$ divides the nonzero integral resultant. Evaluation at all conjugates gives, with $`w=b(h+1)`$ or $`w=bh`$ in the zero case,

~~~math
                  2\ln p\le d\ln K'+wH.                                 \tag{2}
~~~

The first term is at most $`\ln p`$ under the fixed cost bound. The second is below $`3n/5<\ln p`$. This proves the theorem.

Along any eligible sequence with $`g\to0`$, every such witness, with arbitrary varying stride and cost, satisfies

~~~math
 g\max\left\{\frac{w}{n},\frac{\ln K'}{\ln(1/g)}\right\}
                 \ge 2\ln2-o(1).                                         \tag{3}
~~~

Indeed the varying-scale inverse theorem gives one reciprocal marked unit polynomial with $`H+(d/n)(v-\ln v-C)\le g+Cg^3`$ for $`v=\ln(1/g)`$. Apply (2), first using $`v-\ln v-C`$ in the second denominator. Since this is asymptotic to $`v`$ and $`(\ln p)/n\to\ln2`$, (3) follows uniformly over the witnesses. [Simultaneous degree and measure bound, (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## How many distinct areas would suffice

Take any nonempty set $`E\subseteq\mathbb F_p`$ of areas obtained from signed closed words of span at most $`h`$ at the same stride, each with one-norm at most $`L`$. Signed words here have coefficients in $`\{-1,0,1\}`$. Multiplicities are allowed when adding areas. If $`b(h+1)\le32n`$, $`k(L^2+4)\le e^{12}`$ and $`g\le1/55`$, the theorem gives

~~~math
                  jE\ \cap\ [-2j,2j]=\varnothing
                  \qquad(1\le j\le k).                                   \tag{4}
~~~

Every word has endpoints of absolute value one. A sum landing at an integer representative of absolute value at most $`2j`$ would give $`B=2j`$ and $`K'\le jL^2+4j`$. The span stays fixed as the number of summands grows.

There is a consequence for dense words at growing widths. Fix $`C>0`$ and $`a\ge0`$. If $`bh\le Cn`$ and at least $`p/n^a`$ different areas occur among the nonzero signed closed words, then along any such sequence with $`g\to0`$,

~~~math
 g\ \ge\ \left(\frac{2\ln2}{a+2}-o(1)\right)
                    \frac{\ln\ln n}{\ln n}.                              \tag{5}
~~~

For $`|E|\ge2`$ the Cauchy–Davenport theorem gives $`kE=\mathbb F_p`$ at $`k=\lceil(p-1)/(|E|-1)\rceil`$. Thus $`0`$ occurs with $`k=O(n^a)`$, $`K'=K\le k(h+1)^2=O_C(n^{a+2})`$ and $`w=bh`$. Equation (3) implies (5) by inversion of $`g/\ln(1/g)`$. Indeed along any subsequence with $`g\le A\ln\ln n/\ln n`$ for fixed $`A`$, one has $`\ln(1/g)\ge(1-o(1))\ln\ln n`$. Larger $`g`$ already meets the bound if $`A>2\ln2/(a+2)`$. [Cauchy–Davenport inequality, Tao and Vu, Theorem 5.4](https://math.bme.hu/~gabor/oktatas/SztoM/TaoVu.AddComb.pdf#page=220)

At stride one, a binary word has joint endpoint $`(U(x),U(x^{-1}))`$ ranging over at most $`Y_n(x)^2`$ possibilities, since reversing the $`n`$ digits identifies the two marginal support sizes. Subtracting a fixed word from every word in a largest joint fiber gives at least $`2^n/Y_n(x)^2`$ distinct signed closed words, including zero. If $`g=o(\ln\ln n/\ln n)`$, these are exponentially many words, yet (5) forces the set of their areas to have density smaller than every fixed power $`n^{-a}`$. Showing sufficient spread of the areas, or uniformly forcing an excluded value at bounded cost, remains open.

## A trace bound for nonreal CM area values

Consider a reciprocal nontorsion algebraic unit $`z`$, and integer words closed at $`z,z^{-1}`$. Put $`t=z+z^{-1}`$ and $`A=\sum D_z(u)`$. Suppose $`K=\mathbb Q(A)`$ is a CM field and $`A`$ is nonreal. A CM field is a totally imaginary quadratic extension of a totally real field. Its involution $`c`$ satisfies $`\tau(ca)=\overline{\tau(a)}`$ at every complex embedding $`\tau`$. With $`k=[K:\mathbb Q]`$ one has

~~~math
                     \ln M(z)\ge k\,\mathrm{arsinh}(1/4).                 \tag{6}
~~~

The number, sizes and spans of the words do not enter (6). For a root-of-unity target of order $`l\ge3`$ the degree in (6) is $`\varphi(l)`$.

Indeed $`A`$ is an integer polynomial in $`t`$, by the recurrence for the normalized differences of opposite powers. Put $`F=\mathbb Q(t)`$ and $`T=\mathop{\mathrm{Tr}}_{F/K}t`$. Every $`\tau(A)`$ is nonreal since $`A\ne cA`$. At each embedding $`\eta`$ of $`F`$ above $`\tau`$, $`\eta(t)`$ must be nonreal. Formula (1) gives its imaginary part the strict opposite sign to $`\Im\tau(A)`$. Thus the terms of the relative trace cannot cancel in imaginary part and $`T-cT`$ is a nonzero algebraic integer. Reciprocity gives $`[\mathbb Q(z):F]=2`$, since exchanging $`z,z^{-1}`$ fixes $`t`$ and $`z`$ satisfies a quadratic over $`F`$.

For each $`\eta`$ choose either preimage $`w_\eta`$ of $`\eta(t)`$ under $`w\mapsto w+w^{-1}`$. Set $`H_\tau=\sum_{\eta\mid\tau}|\ln|w_\eta||`$. The two preimages are reciprocal, so $`\sum_\tau H_\tau=\ln M(z)`$. We have $`|\Im\eta(t)|\le2\sinh(|\ln|w_\eta||)`$. Superadditivity of $`\sinh`$ on the nonnegative axis gives $`|\tau(T-cT)|\le4\sinh H_\tau`$. Taking the norm and applying concavity of $`\ln\sinh`$ on the positive axis gives

~~~math
 1\le |N_{K/\mathbb Q}(T-cT)|
 \le \prod_\tau 4\sinh H_\tau
 \le \big[4\sinh((\ln M(z))/k)\big]^k .
~~~

This proves (6). For example take $`z+z^{-1}=i`$ and the word $`U(T)=T^4+3T^2+1`$. Its area is $`-3i`$: the vector $`w`$ in the division identity above has nonzero coefficient block $`(1,i,1)`$ and gives $`D_z(u)=i\sum_j w_j^2-2\sum_j w_jw_{j+1}=-3i`$. The minimal polynomial of $`z`$ is $`U`$ since $`-5`$ is not a square in $`\mathbb Q(i)`$. Here $`T=i`$, the norm of $`T-cT`$ is four, and the upper bound for that norm is attained.

Consequently a multiplicative-order condition on the area can certify growth. Let $`l\ge1`$ and suppose the total area $`a_p`$ satisfies $`a_p^l=1`$ in $`\mathbb F_p`$. Then $`Y_n(x)>e^{n/55}`$ whenever

~~~math
 b\le24,\qquad bl(h+1)\le32n,\qquad K^l+2^l\le e^{12}.                  \tag{7}
~~~

Use $`C(T)=\sum A_u(T)`$ and the test polynomial $`(-TC(T))^l-(T^2-1)^l`$. Its norm and degree satisfy the same resultant budget as in (2). If the test and all closures lifted, the native total area at $`z=\alpha^b`$ would be a root of unity. The real possibilities $`\pm1`$ are excluded by the endpoint bound at an expanding embedding. A nonreal root of unity is excluded by (6) with $`k\ge2`$, since $`\ln M(\alpha^b)\le bH<24(3/160)<2\,\mathrm{arsinh}(1/4)`$. The conjugate inverse of $`\alpha`$ ensures that $`\alpha^b`$ is reciprocal. Thus one resultant is nonzero and the same two modular roots give the contradiction. For fixed totally real algebraic targets of arbitrary size there is a separate gap from a resolvent estimate at the two ends of the real spectrum. [Totally real target theorem](ordinary-subset-growth-at-every-fixed-real-algebraic-target-for-closed-walk-areas.md)
