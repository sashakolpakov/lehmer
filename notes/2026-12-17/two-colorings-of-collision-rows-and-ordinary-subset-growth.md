# Two-colorings of collision rows and ordinary subset growth

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct ordinary subset sums from $`1,x,\ldots,x^{n-1}`$. Choose distinct integer exponents $`e_1,\ldots,e_k`$ spanning at most $`An`$. Suppose an integer matrix $`R`$ gives simultaneous observed relations

~~~math
 R(x^{e_i})_{i=1}^k=0\quad\text{in }\mathbb F_p,
 \qquad \max_j\sum_i|R_{ji}|\le L,\qquad \dim_{\mathbb Q}\ker R\le t .
~~~

Take any family $`\mathcal H`$ of supports of nonzero vectors in the rational row space of $`R`$. The supports of the observed rows themselves are one choice. Color the sites red and blue. Call the coloring admissible if no set in $`\mathcal H`$ contains exactly one red site or exactly one blue site. Define the rational subspace

~~~math
 U=\mathop{\mathrm{span}}_{\mathbb Q}
    \{\mathbf 1,\ \mathbf 1_{\mathrm{red}}\text{ for all admissible colorings}\}
       \ \subseteq\mathbb Q^k .
~~~

**Theorem.** Fix $`A,L,t`$. If the exponent vector $`e=(e_i)_i`$ lies outside $`U`$, then $`Y_n(x)\ge\exp(c_{A,L,t}n)`$ for some $`c_{A,L,t}>0`$ at every sufficiently large eligible prime. If $`A=24`$, $`L=32`$ and $`t\le4`$, then $`Y_n(x)>\exp(n/55)`$ at every eligible prime. The coefficient bound is required on the observed rows. Rational combinations used to choose $`\mathcal H`$ may have arbitrarily large coefficients.

For example, two distinct sites that have the same color in every admissible coloring certify $`e\notin U`$. There are also certificates for which every two sites can be colored differently.

## Which powers have bounded algebraic degree

Let $`V=\ker_{\mathbb Q}R`$, of dimension $`r\le t`$. Suppose that $`R(\alpha^{e_i})_i=0`$ for a nontorsion algebraic unit $`\alpha`$ conjugate to its inverse. Choose any integer $`b\in U^\perp`$ with $`b\cdot e\ne0`$. Such a vector exists exactly when $`e\notin U`$. We claim

~~~math
 [\mathbb Q(\alpha^{b\cdot e}):\mathbb Q]\le {2r-2\choose r-1}.          \tag{1}
~~~

Here $`r\ge1`$ since the lift has nonzero coordinates. In $`\mathbb P(V_{\mathbb C})\times\mathbb P(V_{\mathbb C})`$ impose $`u_i v_i=u_1v_1`$ for all $`i`$ and take the open part $`X`$ where $`u_1v_1\ne0`$. Both $`(\alpha^{e_i})_i`$ and $`(\alpha^{-e_i})_i`$ satisfy the rows by conjugation. Their projective pair lies in $`X`$.

On an irreducible component of $`X`$, write $`z_i=u_i/u_1`$. Then $`v_i/v_1=z_i^{-1}`$. For any discrete valuation of the component's function field trivial on $`\mathbb C^\times`$, set $`w_i=v(z_i)`$. On each support $`S\in\mathcal H`$ there is a rational linear relation with exactly this support. Applying it to $`(z_i)_i`$ shows the minimum of $`w_i`$ on $`S`$ is attained at least twice, since a unique term of minimum valuation cannot sum to zero. Applying the same relation to $`(z_i^{-1})_i`$ shows the maximum is attained at least twice as well. Thus each set $`\{i:w_i>c\}`$, colored red with the complement blue, is admissible for every real threshold $`c`$. This is the valuation test for linear relations applied in both directions. [Valuations and circuits of a linear space](https://web.ma.utexas.edu/users/sampayne/pdf/Math648Lecture3.pdf#page=7)

If the distinct values of $`w`$ are $`c_1<\cdots<c_m`$, then

~~~math
 w=c_1\mathbf 1+\sum_{j=1}^{m-1}(c_{j+1}-c_j)\mathbf 1_{\{w>c_j\}}.
~~~

Therefore $`b\cdot w=0`$. The function $`\prod_i z_i^{b_i}`$ is constant on this component. Indeed a nonconstant rational function on its normal projective model has a divisor with a pole, giving a discrete valuation with $`b\cdot w<0`$. On a zero-dimensional component constancy holds directly.

The number of components of $`X`$ is at most the degree $`{2r-2\choose r-1}`$ of the Segre embedding. In this embedding each defining equality is linear. In cutting by a hyperplane, a contained component keeps its degree, and the degrees of the components cut properly sum to at most the old degree by Bézout. Iterating and then restricting to the open part gives the assertion, even when components of different dimensions occur. Thus the monomial takes at most that many values on $`X`$. At the marked point its value is $`\alpha^{b\cdot e}`$, since $`b\cdot\mathbf 1=0`$. All Galois conjugates give points of the same rationally defined $`X`$. This proves (1). [Segre degree and the earlier support test](../2026-12-16/how-many-powers-fit-in-a-low-rank-system-of-binary-collisions.md#the-projective-intersection-for-a-reciprocal-unit)

Put $`K=\mathbb Q(\alpha^{b\cdot e})`$. The norm of $`\alpha`$ from $`\mathbb Q(\alpha)`$ to $`K`$ is a nontorsion algebraic unit, because its $`(b\cdot e)`$th power is $`(\alpha^{b\cdot e})^{[\mathbb Q(\alpha):K]}`$. Its log Mahler measure is at most $`\ln M(\alpha)`$ by multiplying conjugates above each embedding of $`K`$. By (1) its degree is bounded in terms of $`t`$. Bounded-degree nontorsion units have a positive log-measure gap, by the coefficient bounds and Kronecker's theorem.

## Transfer at the original prime

If the asserted uniform exponent failed, there would be a sequence with $`n\to\infty`$ and $`\ln Y_n(x)/n\to0`$. The all-prime inverse estimate gives a marked nontorsion unit polynomial $`P`$ of degree $`d=o(n)`$ and log measure $`H=o(1)`$. Its reduction vanishes at $`x`$. Smyth's bound implies $`P`$ is reciprocal eventually. Shift the lowest exponent to zero. If one observed nonzero row polynomial $`Q`$ were not divisible by $`P`$, then

~~~math
 \ln p\le\ln|\mathop{\mathrm{Res}}(P,Q)|\le d\ln L+AnH=o(n).
~~~

Indeed the resultant is a nonzero integer divisible by $`p`$ and can be bounded by evaluating $`Q`$ at each conjugate. Thus all rows lift to a single root $`\alpha`$ of $`P`$. Every rational combination also vanishes there and at $`\alpha^{-1}`$. The bounded-degree unit just obtained contradicts $`H=o(1)`$. [All-prime inverse and resultant bound](../2026-12-16/the-span-of-a-sparse-relation-at-a-large-fair-binary-atom.md#the-arithmetic-cost-of-a-relation) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For the explicit version, $`n\le255`$ gives $`Y_n(x)\ge\min(p,n+1)>\exp(n/55)`$ by adjoining one nonzero power at a time. For $`n\ge256`$ a violation gives a reciprocal marked $`P`$ with $`d\le(\ln p)/12`$ and $`H<3/160`$. With $`A=24,L=32`$ the resultant has log absolute value at most $`(\ln32/12+(24\cdot3/160)\,256/(255\ln2))\ln p<\ln p`$ if nonzero. All rows lift. Here (1) gives degree at most $`20`$, whereas the established minimum through degree twenty exceeds $`e^{3/160}`$. [Explicit finite-prime estimates](../2026-12-16/two-independent-relations-on-five-power-positions-force-ordinary-binary-growth.md) · [Small-degree census](https://doi.org/10.1080/10586458.2008.10128872)

## When the rational nullity grows

With $`A,L`$ fixed, the same hypotheses on the coloring give a quantitative estimate uniform in $`t\ge1`$. Put $`g=(\ln Y_n(x))/n`$. At all sufficiently large eligible primes,

~~~math
 g\gg_{A,L}\left(\frac{\ln(2+t)}{1+t}\right)^3.                         \tag{2}
~~~

It suffices to consider sequences where $`g\to0`$. The all-prime inverse quoted above gives $`H\le g+O(g^2)`$ and $`d/n=O(g)`$ there. All bounded-cost rows still lift simultaneously. The norm unit has degree $`b\le{2t-2\choose t-1}\le4^t`$. Since its log measure is at most $`H\to0`$, its degree and $`t`$ tend to infinity. Voutier's height bound gives log measure greater than $`\tfrac14(\ln\ln b/\ln b)^3`$. The function $`(\ln v)/v`$ is eventually decreasing, hence

~~~math
 \liminf_{g\to0}\ g\left(\frac{t}{\ln t}\right)^3
       \ \ge\ \frac{1}{4(\ln4)^3}
~~~

along every such sequence of certificates. This implies (2) since its right-hand factor stays bounded. [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110) · [Inverse estimate with relative error](../2026-12-16/the-span-of-a-sparse-relation-at-a-large-fair-binary-atom.md#the-arithmetic-cost-of-a-relation)

## Two support patterns

On seven distinct sites $`a,b,h,u,v,s,t'`$, take three rows with supports

~~~math
 \{a,h,u,v\},\qquad \{b,h,s,t'\},\qquad \{u,v,s,t'\}.
~~~

On a four-site row an admissible red count is even. Adding its three parity conditions leaves $`\chi(a)=\chi(b)`$. The rows have rank three because $`a,b`$ occur in only one row each and the last row is nonzero. Their kernel has dimension four, so the explicit exponent applies at the stated span and row cost. Seven sites fall below the earlier sufficient threshold of more than $`2^{4-1}=8`$ sites. Moreover, restricting the kernel to vectors supported on $`\{a,b,h\}`$ leaves two equations in three unknowns, and restricting to the complementary four sites leaves three equations. The kernel therefore has disjointly supported nonzero vectors for every choice of nonzero coefficients. This example satisfies neither of the earlier tests on the full kernel. [Earlier rank and intersecting-support tests](../2026-12-16/how-many-powers-fit-in-a-low-rank-system-of-binary-collisions.md)

For an example using a monomial, take six sites forming three disjoint pairs $`A_1,A_2,A_3`$. Use the three unions of two pairs as four-site row supports. Also use three five-site supports, each omitting one specified site from a different pair. The four-site rows imply that all three red pair counts have the same parity. If odd, each count is one. If even, each pair is monochromatic. In a nonconstant coloring of monochromatic pairs there is a unique minority pair, and omitting one of its sites violates the corresponding five-site row. The admissible red sets are exactly the two constant choices and the eight transversals of the three pairs. Every two distinct sites can be separated, yet the three red pair counts are always equal. Thus unequal sums of the original exponents in any two pairs imply $`e\notin U`$. Two distinct four-site supports already give rank at least two, hence nullity at most four. The same explicit finite-prime bound applies.

The general problem still allows systems for which the exponent vector belongs to the span of the admissible colorings. The argument gives a lower bound for the subset sums at a multiplier admitting the stated certificate.
