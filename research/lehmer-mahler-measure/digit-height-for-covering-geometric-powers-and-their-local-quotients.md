# Digit height for covering geometric powers and their local quotients

For a residue $`x\in\mathbb F_p^\times`$, a word of width $`n`$ and digit height $`q`$ is an integer polynomial $`F`$ with $`\deg F<n`$ and $`\|F\|_\infty\le q`$. Under failure of the marked half-eigenfunction, the full field is covered at digit height $`O(\sqrt r)`$ whenever there is a quinary return of degree $`r<n`$. The implied constant is absolute, even for a varying recurrence. Sparse returns give a second bound depending on their gcd and the number of nonzero coefficients per return. These improve the general $`O(\sqrt n)`$ height when the indicated parameters are small. [The marked link and its return rows](the-half-eigenspace-of-the-binary-subset-sum-link.md). [Coverage from a failed marking](a-single-polynomial-detects-the-marked-obstruction-modulo-p-squared.md).

For geometric powers of a **fixed algebraic integer** the least height can be determined up to a constant, unconditionally and in every signature. Write $`P`$ for its minimal polynomial, $`d=\deg P`$, $`H=\log M(P)>0`$, and $`u`$ for the number of embeddings of modulus one, counting both members of each complex pair. At a simple root of $`P`$ modulo $`p`$, the least digit height for covering the whole ring $`\mathbb Z[X]/(p,X-z)^k`$ on $`n\ge kd`$ sites satisfies

```math
       q_{\min}\asymp_{P,k}
       1+\left(\frac{p^k}{e^{nH}n^u}\right)^{1/d}.
```

Here $`z`$ is any integral representative of the root and $`k`$ is fixed. For each sufficiently large **fixed** digit height, the first complete width is $`(k\log p-u\log\log p)/H+O_{P,k,q}(1)`$. The proof treats every finite-index ideal of $`\mathbb Z[\alpha]`$, including composite ideals and orders which are not maximal.

The degree can also grow. For $`H\le H_0<\log 2`$ and fixed $`k`$, a digit height of order $`(d\log(2d))^{k-1/2}`$ suffices at every root once $`nH+u\log n`$ exceeds $`k\log p`$ by $`O_{k,H_0}(d\log^2(2d))`$, under the size assumptions of the final section.

## Rounding modulo the shifted returns

For a failed marking at width $`n`$ there is an integer polynomial $`T`$ in the rational span of the quinary returns with $`T(x)\ne0\bmod p`$. A quinary return has coefficients in $`[-2,2]`$, degree less than $`n`$, and value zero modulo $`p`$ at $`x`$. The integer multiples of $`T`$ represent all residues. We can subtract integer combinations of returns from each such polynomial.

Suppose $`Q`$ is any nonzero integer return of degree $`1\le r<n`$ and height $`a`$. Let $`W`$ be the real span of its $`n-r`$ fitting shifts, and project the coefficient cube $`[-1,1]^n`$ onto $`Z`$ in $`\mathbb R^n/W`$. This is a full-dimensional zonotope of dimension $`r`$. Every quinary row projects into $`2Z`$. The vector-balancing theorem of Victor Reis gives signs on any family of vectors in $`Z`$ with signed sum in $`C\sqrt r\,Z`$. It also rounds fractional coefficients to integers with error in the same dilation up to an absolute constant. For dyadic coefficients apply the signing bound to odd numerators at each denominator and sum the resulting scaled errors. Approximation and a subsequence give rounding for real coefficients. [Reis, *Optimal Vector Balancing for Zonotopes*](https://arxiv.org/abs/2605.23866).

Express an integer multiple of $`T`$ as a rational combination of quinary rows. After rounding in the quotient and subtracting the corresponding integer rows, the residual is integral and has the prescribed value at $`x`$. Its projection is represented by an actual real word $`f`$ of height $`O(\sqrt r)`$. The difference from $`f`$ is a real linear combination of $`Q`$-shifts. Partition their starting positions into consecutive blocks of size $`r+1`$. Each block contributes at most $`r+1`$ variables and affects at most $`2r+1`$ coordinates. Spencer's bounded-matrix theorem and the same dyadic argument round the shift coefficients in that block with coordinate error $`O(a\sqrt r)`$. Each coordinate receives errors from at most two blocks. Subtracting the rounded combination yields an integer representative of digit height $`O((1+a)\sqrt r)`$ at the original width. Only $`Q(x)=0\bmod p`$ is needed, so $`Q`$ can be nonmonic. [Spencer, *Six standard deviations suffice*](https://doi.org/10.1090/S0002-9947-1985-0784009-0).

For a bound independent of the positions of sparse coefficients, choose any nonempty family of nonzero quinary returns of width at most $`m`$ and arity at most $`b`$. Arity counts nonzero coefficients. Let their monic rational gcd have degree $`g`$. At width $`n\ge2m`$, the span of all fitting shifts has codimension $`g`$. Divide out the gcd, take a maximal-degree cofactor $`u_0`$ of degree $`h`$, and choose a rational linear combination $`v_0`$ of the cofactors coprime to $`u_0`$. For each cofactor target $`Y`$ with $`\deg Y<n-g`$, solve $`Y=A u_0+Bv_0`$ with $`\deg B<h`$ by reduction modulo $`u_0`$. All terms fit because $`2h+g\le n`$. A constant maximal cofactor gives the result by shifts alone. [The finite gcd span](bounded-binary-doubling-recovers-every-native-quinary-relation.md).

Round the original quinary rows into that quotient at cost $`O(\sqrt g)`$, omitting the step if its dimension is zero. The remaining real shift combination has column arity at most $`b`$. Constrain every coordinate with more than $`b`$ still-fractional variables to retain its current sum. There are fewer such coordinates than fractional variables because each variable occurs in at most $`b`$ places. Move along a null direction within the unit box until a variable becomes integral and repeat. Once a coordinate has no constraint, at most $`b`$ entries of magnitude at most two can change there. Thus the whole field is covered at height $`O(\sqrt g+b)`$ whenever the width-$`n`$ marking fails. Bounded gcd degree and bounded arity suffice for a fixed digit alphabet, even for arbitrarily many return patterns of growing width.

The quotient rounding also works on the whole ring $`\mathbb Z[X]/(p,X-z)^k`$. If the marking fails at $`n`$ and $`Q`$ is quinary of degree $`r<n`$, the required digit height at width $`kn`$ is $`O_k(n^{k-1}\sqrt r)`$. Indeed $`T^k`$ is a unit in this ring and any target is $`UT^k`$ there with $`\deg U<k`$, by expansion in $`X-z`$. This integer polynomial is in the span of the products of $`k`$ quinary rows shifted by $`0,\ldots,k-1`$. These columns vanish in the ring and have height $`O_k(n^{k-1})`$ by convolution. Project modulo the shifts of $`Q^k`$, leaving dimension $`kr`$, and round as above. The polynomial $`Q^k`$ has height $`O_k(r^{k-1})`$ and its shifts vanish in the ring, so the local shift rounding also fits the stated bound.

## The real box of words at an algebraic integer

Let $`\alpha\ne0`$ be a fixed algebraic integer, let $`P`$ be its monic minimal polynomial and put $`\mathcal O=\mathbb Z[\alpha]`$. Use one real coordinate for a real embedding and two for one embedding in each complex pair. Define
```math
        w_\sigma(n)=
        \begin{cases}
          1 & |\sigma\alpha|<1,
          \\ n & |\sigma\alpha|=1,
          \\ |\sigma\alpha|^n & |\sigma\alpha|>1 .
        \end{cases}
```
Let $`K_n`$ be the product of intervals and disks with these radii. For $`n\ge d`$ the real word zonotope $`Z_n`$, the image at $`\alpha`$ of $`[-1,1]^n`$, satisfies
```math
                       c_P K_n\ \subseteq Z_n\ \subseteq C_P K_n .
```
The upper inclusion is a geometric-series bound. For the lower one first prescribe the coordinates at conjugates on the unit circle. Every real linear functional there evaluated on the $`j`$th power is a trigonometric sum $`f_j=\sum_\ell c_\ell\lambda_\ell^j`$ on the distinct neutral conjugates, real by conjugate symmetry. Normalize the functional to Euclidean norm one. The coefficient norm is bounded above and below by fixed positive constants if the neutral space is nonempty. Summing geometric series at each off-diagonal ratio gives
```math
        \sum_{j\lt n}|f_j|^2=n\sum_\ell |c_\ell|^2+O_P(1),
        \qquad \sup_j |f_j|\ll_P1 .
```
Hence $`\sum_{j\lt n}|f_j|\gg_P n`$ uniformly in the functional for large $`n`$. This is the support function of the neutral projection of $`Z_n`$. It gives a real word of bounded height for any prescribed neutral coordinates of size at most $`n`$. The case of zero neutral sites needs no first word.

The stable and unstable values of this word already satisfy the upper box bounds. Correct the differences from the targets on the first and last $`d`$ powers. The first power basis represents a vector supported only on the stable embeddings with bounded real coefficients. Divide the unstable correction by $`(\sigma\alpha)^{n-d}`$ at each unstable embedding, keeping all other coordinates zero. This is a bounded vector, so the same basis followed by the shift $`X^{n-d}`$ represents that correction. Both corrections preserve all neutral coordinates. The finitely many smaller widths down to $`d`$ satisfy a lower inclusion by the power basis. [Endpoint representation for the additive diameter](zuks-link-for-geometric-generators-in-a-prime-field.md).

## Lattice covering for all finite ideals

Let $`\mathfrak a`$ be a proper finite-index ideal of $`\mathcal O`$ with index $`A`$. Write $`q(\mathfrak a,n)`$ for the least nonnegative integer digit height representing every coset. Then
```math
         q(\mathfrak a,n)\asymp_P
         1+D,\qquad D=\left(\frac{A}{M(P)^n n^u}\right)^{1/d}
         \qquad(n\ge d).
```
Scale each embedding by $`w_\sigma(n)^{-1}`$, with the same factor on the two real coordinates of a complex place. The scaled lattice of $`\mathfrak a`$ has covolume $`c_P D^d`$. Every $`0\ne y\in\mathfrak a`$ satisfies $`y\mathcal O\subseteq\mathfrak a`$, hence $`A\mid |N(y)|`$. The product of the absolute values of its scaled embeddings, counting both members of each complex pair, is at least $`D^d`$. Its Euclidean length is at least $`D`$. Minkowski's second theorem gives $`d`$ independent scaled ideal vectors of length $`O_P(D)`$. The parallelepiped of their span supplies a covering radius $`O_P(D)`$ for the ideal lattice.

Every coset contains $`y\in\mathcal O`$ in $`O_P(D)K_n`$. The zonotope inclusion gives a real coefficient word $`f`$ of height $`O_P(D)`$ with these exact embeddings. Subtract an integral power-basis polynomial $`h`$ for $`y`$, so $`f-h=P t`$ over the reals. Rounding each coefficient of $`t`$ gives an integer word $`h+P\lfloor t\rceil`$ with height at most $`\|f\|_\infty+\|P\|_1/2`$, with the same width and value. For the converse all height-$`q`$ words take values in $`O_P(q)K_n`$. A fixed mesh of sufficiently small real boxes contains at most one point of the lattice $`\mathcal O`$ per box. Consequently at most $`O_P((q+1)^d M(P)^n n^u)`$ different integral values occur. Any proper quotient needs $`q\ge1`$, giving the matching lower bound.

## All powers of the preimage ideal

Let $`\pi:\mathbb Z[X]\to\mathcal O`$ evaluate at $`\alpha`$ and set $`\mathfrak m=\pi^{-1}(\mathfrak a)`$. The least height for all classes of $`\mathbb Z[X]/\mathfrak m^k`$ satisfies
```math
      q_{\min}(n,k)\asymp_{P,k}
      1+\left(\frac{[\mathcal O:\mathfrak a^k]}{M(P)^n n^u}\right)^{1/d}
      \qquad(n\ge kd).
```
Projection onto $`\mathcal O/\mathfrak a^k`$ proves the lower bound. For the upper bound use $`P\in\mathfrak m`$ and $`\pi^{-1}(\mathfrak a^j)=\mathfrak m^j+(P)`$. Given a polynomial target, first subtract a width-$`n`$ representative for its scalar class modulo $`\mathfrak a^k`$. The remainder is a multiple of $`P`$ modulo $`\mathfrak m^k`$. Repeat on that quotient polynomial with $`\mathfrak a^{k-1}`$ at width $`n-d`$. After $`k`$ steps the representative has the form $`\sum_{j<k}P^j F_j`$, where $`\deg F_j<n-jd`$. At each step $`P^j\mathfrak m^{k-j}\subseteq\mathfrak m^k`$ justifies the discarded terms. The scalar bound for $`F_j`$ is within a factor depending only on $`P,k`$ of the asserted bound, since $`[\mathcal O:\mathfrak a^{k-j}]\le[\mathcal O:\mathfrak a^k]`$ and $`n/(n-jd)\le k`$. Each fixed multiplier $`P^j`$ costs at most its coefficient one-norm.

For $`P(z)=0\bmod p`$ take $`\mathfrak a=(p,\alpha-z)`$. Its preimage is $`(p,X-z)`$. At a simple root, Hensel's lemma splits off a copy of $`\mathbb Z_p`$ from the completed order, in which $`\mathfrak a`$ is $`p\mathbb Z_p`$. On the complementary factor it is the unit ideal. Thus $`[\mathcal O:\mathfrak a^k]=p^k`$. The ring on the polynomial side has order $`p^{k(k+1)/2}`$, by expanding in $`X-z`$. For each fixed digit height exceeding the constant needed when $`D\le1`$, the necessary and sufficient estimates give the first complete width in the opening statement. Widths below $`kd`$ cover only a bounded number of words for fixed $`P,k,q`$. At a multiple root the general covering estimate uses the actual scalar index. For instance $`P=X^2-5`$, $`p=2`$, $`z=1`$, $`k=2`$ give $`P\in(2,X-1)^2`$. Here the scalar index is eight, equal to the full ring order. The [exact finite quotient replay](verify_digit_height_local_quotients.py) checks both simple and multiple roots.

For a fixed monic irreducible return $`P`$, this gives a fixed alphabet even when the starting width is specified only by failure of the marking. If that marking fails at $`n\ge d`$, some quinary return $`F`$ has $`F(\alpha)\ne0`$, since otherwise the power basis of $`\mathbb Z[\alpha]`$ would lift the marking. Its norm is divisible by $`p`$. The geometric-series box gives $`p\ll_P M(P)^n n^u`$. At width $`kn`$ the least digit height for the full ring is therefore $`O_{P,k}(1+n^{(k-1)u/d})`$ at simple roots. A fixed digit height suffices within width
```math
            kn+\frac{(k-1)u}{H}\log n+O_{P,k}(1).
```
When $`P`$ has no unit-circle conjugates, a sufficiently large fixed alphabet already works at $`kn`$.

## Polynomial digit height for growing degrees near measure one

Fix $`k\ge1`$ and $`H_0<\log 2`$. For any nontorsion algebraic unit of degree $`d`$ with $`H\le H_0`$, put $`L=d\log(2d)`$ and $`E=d\log^2(2d)`$. There are constants depending only on $`k,H_0`$ with the following property. Suppose $`\log p>C_{k,H_0}E`$ and $`x`$ is any root of $`P\bmod p`$. Digit height $`C'_{k,H_0} L^{k-1/2}`$ covers the full ring of order $`p^{k(k+1)/2}`$ as soon as
```math
            nH+u\log n\ \ge\ k\log p+C_{k,H_0}E,\qquad n\ge C_{k,H_0}L .
```
Conversely, coverage with that height requires $`nH+u\log n\ge k\log p-O_{k,H_0}(L)`$. Thus for $`d\log^2(2d)=o(\log p)`$ the threshold is determined to an additive $`o(\log p)`$ in this parameter. For the field itself the digit height is $`O_{H_0}(\sqrt{d\log(2d)})`$ at the natural covering scale.

Choose a monic ternary multiple $`Q`$ of $`P`$ of degree $`r\ll_{H_0}L`$. To obtain one, pigeonhole binary words on $`m=C_{H_0}L`$ sites. A mesh of real side $`1/3`$ separates integer values uniformly because every nonzero norm is at least one. Applying it to the radius $`m\max(1,|\sigma\alpha|^m)`$ at each embedding bounds the number of integral values by $`(Cm)^d e^{mH}<2^m`$ for a sufficiently large constant. Trim a colliding difference and normalize its sign. Write $`Q=P^tS`$ taking the full multiplicity, so $`S`$ is monic and coprime to $`P`$. The squarefree part of $`Q`$ has degree at most $`r`$ and measure at most $`M(Q)\le\sqrt{r+1}`$. Its integral discriminant has absolute value at most $`\exp(O(r\log(2r)))`$ by the Vandermonde determinant and Hadamard. Thus the prime-size hypothesis makes $`S(x)`$ a unit and $`x`$ a simple root of $`P`$. This does not require $`P`$ to occur simply in $`Q`$.

For necessity, sharpen the box count uniformly in the field. For each off-circle conjugate write $`\rho_\sigma=\min(|\sigma\alpha|,|\sigma\alpha|^{-1})`$. Its geometric sum costs at most $`(1-\rho_\sigma)^{-1}`$ times the expanding weight or the stable weight. The sum of $`-\log(1-\rho_\sigma)`$ over these embeddings is $`O(d(\log(2d)+H))`$. This follows by taking the disjoint reciprocal-conjugate pairs in the Vandermonde determinant of $`P`$ together with its distinct reciprocal factor, subtracting the two rows of each pair, then applying Hadamard after dividing out every small radial gap. The $`1/3`$-mesh bound on the resulting boxes is therefore $`\exp(nH+u\log n+O(d(\log(2d)+H+\log(q+1))))`$. The scalar quotient of size $`p^k`$ must be covered. Substituting the stated digit height gives the necessary estimate. [Aggregate radial gap estimate and its proof](only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md).

For sufficiency, at stage $`0\le j<tk`$ put $`B_j=S^k P^j`$ and $`e=tk-j`$. Intersect the real width-$`n`$ coefficient cube with the subspace of polynomials divisible by $`B_j`$. Divide by $`B_j`$ and evaluate at the conjugates of $`\alpha`$. Denote the resulting symmetric convex body in the $`d`$-dimensional Minkowski space by $`K_j`$. It is full dimensional since $`n\ge2kr`$ allows the whole power basis after multiplication by $`B_j`$.

We claim that for every finite-index ideal $`I`$ of $`\mathcal O`$, including $`I=\mathcal O`$, its covering radius in $`K_j`$ is at most
```math
        C d^{3/2} (C_k r)^{C_k(t+1)}
        \left(\frac{[\mathcal O:I]}{M(P)^{n-kr}(n-kr+1)^u}\right)^{1/d}.        \qquad (1)
```
For $`0\ne\gamma`$ in the trace dual $`I^\vee`$, let $`h`$ be the support function of $`K_j`$ at the real linear functional $`y\mapsto\mathrm{Tr}(\gamma y)`$. Hahn–Banach extends the associated functional on the coefficient subspace to all real width-$`n`$ words by coefficients $`s_0,\ldots,s_{n-1}`$ with $`\sum |s_a|=h`$. For each conjugate $`\alpha_i`$ use the complex polynomial
```math
         A_i(X)=\frac{Q(X)^k}{(X-\alpha_i)^e},
         \qquad
         \frac{A_i(X)}{B_j(X)}
               =\left(\frac{P(X)}{X-\alpha_i}\right)^e .
```
The latter polynomial evaluates to $`P'(\alpha_i)^e`$ at $`\alpha_i`$ and zero at the other conjugates. By complex linear extension of the real identity, for $`0\le l\le n-kr`$,
```math
          \gamma_i P'(\alpha_i)^e\alpha_i^l
                     =\sum_a (A_i)_a s_{a+l}.
```
All the shifts fit because $`e\ge1`$. The coefficient one-norm of $`A_i`$ is at most $`(C_k r)^{C_k(t+1)}`$. Indeed $`\|Q^k\|_1\le(r+1)^k`$, and each exact division by $`X-\alpha_i`$ increases this norm by at most $`kr+1`$. Synthetic division from the leading end proves this if $`|\alpha_i|\le1`$ and division from the constant end proves it otherwise.

Use $`l=0`$ on a stable site and $`l=n-kr`$ on an expanding site. At a neutral site sum absolute values over all $`l`$ and bound the convolution one-norm by $`\|A_i\|_1 h`$. Multiplying over all conjugates bounds
```math
       |\mathrm{disc}(P)|^e |N(\gamma)|\,
          M(P)^{n-kr}(n-kr+1)^u
               \ \le\ (C_k r)^{C_k(t+1)d} h^d .
```
The inclusion $`\gamma I\subseteq\mathcal O^\vee`$ gives $`|\mathrm{disc}(P)|\,[\mathcal O:I]\,|N(\gamma)|\ge1`$ by covolumes, valid also in nonmaximal orders. Since $`e\ge1`$, this bounds the norm of every nonzero dual vector from below. John's ellipsoid theorem and Euclidean lattice transference give $`\mu(K_j,I)\min_{\gamma\ne0}h_{K_j}(\gamma)\le C d^{3/2}`$, with the minimum over the trace dual. Indeed the inscribed John ellipsoid is within a factor $`\sqrt d`$ of $`K_j`$ and the Euclidean covering-radius and dual-minimum product is $`O(d)`$. This proves (1). [Euclidean transference bound](https://arxiv.org/abs/1907.09020).

Divide the desired class by the unit $`S^k`$ in the local ring. Start with an integral representative $`g`$ of the original class divisible by $`S^k`$ by multiplying an integral lift of this quotient by $`S^k`$. At stage $`j`$ the residual after previously chosen real words is divisible by $`B_j`$. Its scalar value after division by $`B_j`$ can be changed by any element of $`I=\mathfrak a^{\max(k-j,0)}`$: subtract $`B_j\delta`$ from $`g`$, with $`\delta\in\mathfrak m^{\max(k-j,0)}`$ having the specified scalar value. This changes $`g`$ by an element of $`\mathfrak m^k`$. Bound (1) places the adjusted scalar value in that multiple of $`K_j`$. It therefore has a real coefficient representative in the **original** width, divisible by $`B_j`$ before the scalar evaluation, whose height is bounded by (1). Subtracting this real word makes the residual divisible by $`B_{j+1}`$. The construction uses inhomogeneous covering in each stage.

After $`tk`$ stages the sum of these real words is congruent to the adjusted integral $`g`$ modulo $`Q^k`$ over the reals, since $`B_{tk}=Q^k`$. Each index in (1) is at most $`p^k`$. The real sum has height at most one under the sufficient inequality after increasing its constant. Indeed $`t\le r/d\ll_{H_0}\log(2d)`$, $`krH=O_{k,H_0}(L)`$ and $`n/(n-kr+1)\le2`$. The logarithmic costs in (1) and the number of stages total $`O_{k,H_0}(E)`$ after multiplication by $`d`$. Finally reduce $`g`$ to degree below $`kr`$ by monic division by $`Q^k`$. Its difference from the real sum is a combination of fitting shifts of $`Q^k`$. Rounding those shifts in blocks costs $`O_k(r^{k-1/2})`$ in height and preserves the class in the local ring. This proves the sufficient bound.

For a specified short recurrence of bounded multiplicity $`t`$, the same proof gives an additive error $`O_{k,H_0,t}(d\log(2d))`$ in the sufficient inequality. In this version it is enough to require $`S(x)\ne0\bmod p`$ and that $`x`$ be a simple root of $`P\bmod p`$. These are precisely the two prime conditions used by the construction. The proof then applies without the lower bound on $`\log p`$ used to guarantee them simultaneously for all roots.
