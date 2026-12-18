# Ordinary sums on several translated arithmetic progressions

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of sums of subsets of $`1,x,\ldots,x^{n-1}`$, and $`g=(\ln Y_n(x))/n`$. Choose disjoint progressions of exponent positions

~~~math
     s_i,\ s_i+k,\ \ldots,\ s_i+(w_i-1)k
       \quad(1\le i\le r)
~~~

inside $`[0,n)`$, with a common positive integer stride, arbitrary starts, and $`w_i\ge2`$. The progressions may interleave. Set $`m=\sum_i w_i`$ and $`D=\sum_i(w_i-1)`$. Write $`Z`$ for the number of subset sums on their union, allowing contributions from every row at once.

**Theorem.** Suppose $`g\le1/55`$ and $`D<1326`$. Then

~~~math
 Z\ \ge\ (r+1)^{m/r}.
~~~

For two rows of equal length $`w`$ there is a stronger bound

~~~math
 Z\ \ge\ F_w
  =\frac{1+\sqrt2}{2}(2+\sqrt2)^w
   +\frac{1-\sqrt2}{2}(2-\sqrt2)^w
  \ \ge\ (2+\sqrt2)^w.
~~~

In particular two disjoint 663-site progressions of any one stride with fewer than $`(2+\sqrt2)^{663}`$ joint sums force $`Y_n(x)>e^{n/55}`$ at every eligible prime. A collision by itself on the union of two progressions does not imply a violation of the joint bound. For one progression the first inequality gives full dissociation. [Previous one-progression criterion](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md)

For growing $`D`$ there is a uniform consequence of failing the corresponding bound. In either case

~~~math
        g\ \ge\ \left(\tfrac94-o(1)\right)
                    \left(\frac{\ln\ln D}{\ln D}\right)^3
                 \qquad(D\longrightarrow\infty).
~~~

The integer-degree argument below also applies when only selected positions of each row are used, retaining $`D`$ from the containing progressions and replacing $`m`$ in the first inequality by the number of selected sites. The two-row improvement uses the full intervals.

## Keeping all cross-row collisions over a function field

When $`g\le1/55`$, the established all-prime lift supplies a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$. Every signed relation in the original word with coefficient two-norm at most $`e^{12}`$ vanishes at $`\alpha`$. For every positive integer $`k`$, the degree $`e`$ of $`\beta=\alpha^k`$ is at least 1326. Indeed the relative norm of $`\alpha`$ to $`\mathbb Q(\beta)`$ is a nontorsion unit of degree at most $`e`$ and log Mahler measure at most that of $`\alpha`$. The established height bound excludes degrees through 1325. Since $`m\le2D`$, all differences of words on the union have norm at most $`\sqrt{2D}<e^{12}`$ in the indicated finite range. [Relative norm and short collisions](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#dissociation-at-large-strides)

More generally, suppose all differences giving equal endpoints lift to a nontorsion unit $`\alpha`$, and $`D<e`$. Write $`u_i=\alpha^{s_i}`$. A collision gives a vector of signed polynomials $`(P_1(T),\ldots,P_r(T))`$, where $`\deg P_i<w_i`$ for every nonzero entry. Each such vector satisfies $`\sum_i u_i P_i(\beta)=0`$. Let $`V`$ be their span over the rational function field $`\mathbb Q(T)`$.

No coordinate basis vector belongs to $`V`$. Otherwise take a basis of collision vectors and a nonsingular square minor on pivot columns of its matrix. Express the coordinate vector as a combination of the basis rows. Cramer's rule on these columns shows that multiplication by the determinant clears all denominators in this expression, including at columns outside the minor. Each determinant term uses each pivot column once, so the degree of the determinant is at most $`D`$. It cannot vanish at $`\beta`$. Evaluating the polynomial identity at $`\beta`$ and pairing with the $`u_i`$ would make a nonzero multiple of one $`u_i`$ vanish.

The annihilator of $`V`$ consequently contains a vector $`(f_1,\ldots,f_r)`$ all of whose coordinates are nonzero: its intersections with the coordinate hyperplanes are proper subspaces and the field is infinite. Clear denominators to make its weights polynomials. Giving a binary word the formal value $`\sum_i f_i(T)\sum_j b_{ij}T^j`$ sends words with equal scalar endpoints to the same polynomial. Thus $`Z`$ bounds the formal support from above.

At degree $`a`$, group together all sites with $`j+\mathop{\mathrm{ord}}_{T=0}f_i=a`$. The group has $`d_a\le r`$ nonzero leading coefficients. Their subset sums take at least $`1+d_a`$ values, since adding any nonzero rational to a nonempty finite set increases the size of its union with the translate. Choose a single representative per leading sum in each group. The first degree where two representatives differ separates their polynomials, once the contributions from earlier groups have been subtracted. Hence

~~~math
 Z\ \ge\ \prod_a(1+d_a)\ \ge\ (r+1)^{m/r}.
~~~

The second inequality uses concavity of $`\ln(1+t)`$ on $`[0,r]`$ and $`\sum d_a=m`$.

## Two rows and a delayed coefficient

If there is no collision on the union, then $`Z=4^w`$. Otherwise $`r=2`$ and $`V`$ has dimension one, since it is nonzero and contains neither coordinate vector. Choose a nonzero collision $`(P,Q)`$. Both entries are nonzero. Use weights $`(f_1,f_2)=(Q,-P)`$, so their ratio satisfies $`f_2(\beta)/f_1(\beta)=\alpha^{s_2-s_1}`$. The evaluations are nonzero since both degrees are less than $`e`$. A signed monomial ratio $`\pm T^a`$ would imply $`s_2-s_1=ka`$ with positive sign by nontorsion. Disjointness then forces $`|a|\ge w`$, and all $`4^w`$ formal sums are distinct.

For general weights let $`\delta`$ be the absolute difference of their orders at zero. If $`\delta\ge w`$, their intervals of leading degrees are disjoint and all sums are distinct. Otherwise those intervals overlap in $`\ell=w-\delta`$ sites and have $`2\delta`$ single-bit sites. Divide by a common nonzero series and shift the degree origin so that, in the overlap, the two weights at each degree $`j`$ are $`T^j`$ and $`T^j R(T)`$ with $`R(0)\ne0`$. Single-bit sites use their corresponding one of the same two weights. If $`R(0)\ne\pm1`$, all four choices have distinct leading sums in each overlap group, so again $`Z=4^w`$. If $`R(0)=-1`$, complement the bits of the second row, translating the whole support and changing the sign of its weight. The remaining case is

~~~math
                    R=1+cT^h+O(T^{h+1}),\qquad h\ge1,\quad c\ne0.
~~~

The constant series has already been handled by the signed monomial case. Partition the overlap into chains of degrees of common residue modulo $`h`$. At a site $`j`$, denote the bits by $`a,b`$ and their sum by $`s`$. If $`s=1`$, the bit $`b`$ can be left undecided until degree $`j+h`$, since the series $`T^j(a+bR)`$ depends only on $`s`$ below that degree.

Process sites in increasing degree. After subtracting contributions from previously fixed bits and previously known sums, the current coefficient to choose at an overlap site is $`s+c b_{\rm old}`$ when there was an undecided bit at $`j-h`$, and just $`s`$ otherwise. In the former case all other undecided bits from earlier sites have their first unresolved influence at later degrees. In each chain there are two states, according as its preceding site left a bit undecided.

* With no undecided bit, use choices $`s=0,2`$ as two closed children and $`s=1`$ as one child with an undecided bit.
* With an undecided bit, there are at least four distinct available coefficients in $`\{0,1,2\}+c\{0,1\}`$. For the two distinct coefficients $`1,1+c`$, choose $`s=1`$ and fix $`b_{\rm old}`$ accordingly, leaving the new bit undecided. Choose two other coefficients and fix a representative for each with every bit decided.

These choices give the transition matrix

~~~math
 B=\begin{pmatrix}2&1
 \\2&2\end{pmatrix},
 \qquad B\binom{1}{\sqrt2}=(2+\sqrt2)\binom{1}{\sqrt2}.
~~~

When a chain ends, resolve its last undecided bit at the next degree in that chain. If this degree lies beyond the input intervals it has two possible outputs from an undecided bit and one from a closed state. At a single-bit site in the right fringe, the two counts are at least three and two respectively, since the current bit has weight with leading coefficient one. Dividing out the ordinary factor two at such a fringe site, the terminal vector is componentwise at least $`(1,\sqrt2)`$ in both cases. Every other single-bit site contributes a factor two. Different label paths give different series: from their earlier coefficients one recovers the earlier closed choices and the pending status on every chain. At the next chosen degree distinct labels give distinct coefficients; choices still deferred to higher degrees cannot affect this coefficient. The transition and terminal counts are independent of all the fixed earlier contributions, even though their values can depend on other chains. Multiplying the chain bounds gives

~~~math
                        Z\ \ge\ 4^\delta(2+\sqrt2)^\ell
                           \ \ge\ (2+\sqrt2)^w .
~~~

The terminal counts also give the finite-width improvement $`F_w`$. First consider the formal sumset of the weights $`1,1+T`$ on two aligned rows, and split the words at index $`a`$. Writing $`F_w`$ for its support size gives $`F_{a+b}\le F_aF_b`$, since the full support is the sum of the first support and $`T^a`$ times the second. Its exact count is

~~~math
 F_w=(1,0) B^w\binom{1}{2}.
~~~

Indeed, after reading the coefficients through the preceding degree the possible previous bits form either a singleton or the pair $`\{0,1\}`$. These are precisely the closed and undecided states. From a singleton, two coefficients determine the new bit and one permits both values. From the pair, coefficients zero and three determine the new bit and coefficients one and two permit both values. At the end there are one or two possible values for the last coefficient. Diagonalizing $`B`$ gives the displayed formula in the theorem.

For arbitrary weights, each chain of length $`L`$ whose terminal degree is beyond the input contributes at least $`F_L`$. Each chain terminating at a single-bit site contributes at least $`(1,0)B^L(2,3)^{\mathsf T}`$. Match each of the latter terminal sites with a different single-bit site of the left fringe, possible because both fringes have length $`\delta`$. This doubles the corresponding factor and gives at least $`F_{L+1}`$, since $`(4,6)^{\mathsf T}=B(1,2)^{\mathsf T}`$. The remaining single-bit sites pair off, giving a factor $`F_1=4`$ per pair. The subscripts of all factors add to $`w`$. Submultiplicativity proves $`Z\ge F_w`$. Thus the finite-width constant is attained for formal weights. Attainment in an eligible finite field under the small-growth hypothesis is a separate question.

## Growing progressions

If the claimed growing-$`D`$ bound failed along a sequence by a fixed amount in its leading constant, then $`g=O((\ln\ln D/\ln D)^3)`$ and $`g\ln D\to0`$. The moving-cutoff inverse gives a nontorsion unit of log measure $`H\le g+O(e^{-c/g})`$ whose reduction lifts every signed collision of weight at most $`\exp(c'/g)`$ for absolute $`c,c'>0`$. This includes every difference on the union, since $`m\le2D`$. If $`e>D`$, the formal argument proves the relevant support lower bound on that union. A violation forces $`e\le D`$. As above, the relative norm to $`\mathbb Q(\alpha^k)`$ has log measure at most $`H`$ and degree at most $`D`$. Its degree must tend to infinity since its log measure tends to zero and it is a nontorsion unit. Louboutin's degree bound for this norm and eventual monotonicity of $`(\ln\ln D/\ln D)^3`$ give the required contradiction. The result controls the loss when several progressions are added. A uniform positive exponent on the full word remains open. [Moving-cutoff lift](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Louboutin's bound in Voutier's introduction](https://arxiv.org/pdf/1211.3110#page=2)
