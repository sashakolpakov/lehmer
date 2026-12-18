# Ordinary binary masks beyond the width of a proper progression

Let $`A=S_n(x)`$ be the subset sums of the first $`n`$ powers of $`x\in\mathbb F_p^\times`$ and put $`Y=|A|`$. Suppose an additive map $`\pi:\mathbb Z^r\to\mathbb F_p`$ covers $`A`$ on the integer box of half-side $`B`$ and is injective on its dilation by the integer $`D\ge2`$. Write $`u_j`$ for the label of $`x^j`$ in the original box. Assume the hypotheses of the recurrence theorem, which supplies a nontorsion integral unit $`\alpha`$ of degree $`d`$, its monic minimal polynomial $`P`$ with $`P(x)=0`$, and a rational linear map $`\Phi`$ with $`u_j=\Phi(\alpha^j)`$ for $`0\le j<n`$. Put $`s=\mathop{\mathrm{rank}}\Phi`$, $`H=\ln M(P)`$, and $`\rho=\max_\sigma|\sigma\alpha|`$. Here $`1\le s\le d\le n`$, and $`1<\rho\le2`$ since $`P`$ divides a nonzero signed binary difference after its zero ends are trimmed. [Recurrence theorem and hypotheses](the-integer-recurrence-for-the-labeled-powers-of-a-proper-progression.md)

Let $`I`$ be any finite nonempty set of nonnegative sites, $`M=1+\max I-\min I`$ its span, and $`b\ge1`$ an integer digit cap. The field and the prime give exactly the same equalities among words on $`I`$ with digits in $`\{0,\ldots,b\}`$ if

~~~math
                       d\ln(b|I|)+(M-1)H<\ln p.                         \tag{1}
~~~

A second, independent sufficient condition uses the original labels. Put $`L=\max(0,M+d-s-n)`$ and set

~~~math
 C_P(0)=1,\qquad C_P(L)=1+\|P\|_1\binom{L+d-1}{d}\rho^{L-1}\quad(L\ge1).
~~~

Then the same equalities hold if

~~~math
                                 b C_P(L)\le D.                           \tag{2}
~~~

**Separated masks.** In either range, if neighboring sites in $`I`$ are at least $`\lceil4d\log_2(b+1)\rceil`$ apart, the support at $`x`$ has exactly $`(b+1)^{|I|}`$ elements. In particular, for binary digits, every $`4d`$-separated mask is dissociated. An arbitrary mask in the binary range has at least $`2^{\lceil |I|/(4d)\rceil}`$ outputs, by retaining every $`4d`$th site starting at the first. These statements are simultaneous over the masks and permit arbitrary translations of their sites.

For the logarithmic-width progression test, $`n=\lceil\log_2p\rceil`$, $`g=(\ln Y)/n\to0`$, $`r=O(\ln\ln n)`$, $`D=\lfloor p^{1/(2r)}\rfloor`$ and $`(2B+1)^r\le Y^{1+e}`$ for $`0\le e\le1`$. With $`\mathop{\mathrm{ord}}_p(x)\ge n`$, the recurrence theorem gives $`d\le(1+o(1))r`$ and $`H\le (1+o(1))g`$. For each fixed $`0<\eta<1`$, (1) covers every binary mask of span

~~~math
                           M\le (1-\eta)\frac{\ln p}{g}.                 \tag{3}
~~~

In fact Dimitrov gives $`H\ge\ln\rho\ge(\ln2)/(4d)`$. Thus $`\ln M=O(\ln n)`$ in (3) and $`d\ln M=o(\ln p)`$. The digit cap at the original width in (1) can likewise be as large as $`\lfloor e^{(\ln p-(n-1)H)/d}/(2n)\rfloor`$. These estimates follow directly from the field norm. Condition (2) is useful for a given box where the norm budget in (1) may already be exhausted. [Logarithmic-width recurrence estimates](the-integer-recurrence-for-the-labeled-powers-of-a-proper-progression.md#the-slowly-growing-ranks-at-logarithmic-width) · [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975)

## Proving the two ranges

Translate $`I`$ to start at zero. For a difference polynomial $`F`$ supported there, $`\|F\|_\infty\le b`$. A nonzero $`F(\alpha)`$ has integral norm of absolute value at most $`(b|I|)^d e^{(M-1)H}`$. If $`F(x)=0`$, this norm is divisible by $`p`$, which proves (1). Native equalities always reduce.

For (2), the linear map $`z\mapsto(\Phi(z),\ldots,\Phi(\alpha^{d-s}z))`$ is injective. Indeed the span of the coordinate functionals starts in dimension $`s`$ and grows at every shift until it fills the dual field space, by irreducibility of multiplication by $`\alpha`$. Reduce $`T^j F`$, for $`0\le j\le d-s`$, to a polynomial of degree below $`n`$ by subtracting a multiple of $`T^{n-d}P`$. Only the coefficient segment starting at degree $`n-d`$ changes. Its initial degree after shifting the segment down is at most $`d+L-1`$. Divide that segment by $`P`$, retaining its remainder.

When $`L\ge1`$, reversing the coefficients in monic long division shows that each quotient coefficient has magnitude at most $`b\sum_{i=0}^{L-1}|h_i|`$, where $`\sum_{i\ge0}h_i z^i=\prod_\sigma(1-z\sigma\alpha)^{-1}`$. Counting the monomials gives $`|h_i|\le\binom{i+d-1}{d-1}\rho^i`$. The sum is therefore at most $`\binom{L+d-1}d\rho^{L-1}`$. Subtracting the product of the quotient and $`P`$ gives a remainder with maximum coefficient at most $`b C_P(L)`$. For $`L=0`$ the original shifted polynomial already fits.

If $`F(x)=0`$, all the remainders also vanish at $`x`$. Each resulting label sum has coordinates of magnitude at most $`2BbC_P(L)`$, since $`\sum_{j<n}|(u_j)_i|\le2B`$ in every coordinate. The kernel of $`\pi`$ has no nonzero vector in the difference of the two half-side-$`DB`$ boxes. Thus (2) forces each label sum to be zero. Evaluating the same remainders at $`\alpha`$ and applying $`\Phi`$ gives $`\Phi(\alpha^jF(\alpha))=0`$ throughout the required shifts. The joint injectivity proves $`F(\alpha)=0`$.

Finally, Dimitrov's theorem for the reciprocal unit polynomial gives a conjugate of modulus $`\rho\ge2^{1/(4d)}`$. At the stated spacing each successive absolute power grows by a factor of at least $`b+1`$. In any nonzero signed difference the final nonzero term then has magnitude strictly greater than the sum of the magnitudes of the earlier terms, by the finite geometric series. This proves the separated-mask assertion.

The labels also give a one-coordinate consequence inside the measured word. Take any rational functional $`\ell`$ nonzero on $`\mathop{\mathrm{im}}\Phi`$ and a separated mask $`I`$ with $`I+\{0,\ldots,d-1\}\subset[0,n)`$. The $`d`$ shifted readings of $`\ell\Phi`$ are jointly injective on the native field by the same dual-space argument starting at dimension one. Thus, on at least one translate $`I+j`$, the scalar labels $`\ell(u_i)`$ alone give at least $`(b+1)^{|I|/d}`$ distinct digit sums. This scalar conclusion uses the native separated-mask bound and the exact label formula.

## A determinant cost for missing directions

Choose any $`s`$ coordinate axes onto which projection $`J`$ is injective on $`\mathop{\mathrm{im}}\Phi`$. Let $`\Delta`$ be the index in $`\mathbb Z^s`$ of the lattice generated by $`Ju_0,\ldots,Ju_{n-1}`$. The gcd of the absolute $`s`$-rowed minors of **any** consecutive $`d`$ projected columns equals $`\Delta`$. Indeed $`\alpha`$ is a unit in $`\mathbb Z[\alpha]`$, so every $`d`$ consecutive powers form an integral basis of that same order. Applying $`J\Phi`$ gives the same column lattice in every such window, and Smith normal form gives its index. When $`s=d`$, each consecutive square determinant has absolute value $`\Delta`$ and the shift acts unimodularly on the lattice generated by the actual labels.

Take $`h\ge2(d+1)`$ integral so that (1) or (2) applies at cap $`b=h`$ on the full original window. Then

~~~math
 \Delta\,\frac{Y}{d+1}\binom{h-1}{d}
                \le [2B(h+s/2)]^s .                                     \tag{4}
~~~

The native binary endpoints span affine dimension $`d`$. Triangulate their convex hull with every endpoint as a vertex. The triangulation has at least $`Y/(d+1)`$ top-dimensional simplices. Positive integer weights summing to $`h`$ on the vertices of one simplex give $`\binom{h-1}{d}`$ distinct $`h`$-fold sums. Division by $`h`$ puts them in its relative interior, separating them across simplices. The cap hypothesis identifies these sums after reduction. [Native triangulation argument](../2026-12-17/how-many-ordinary-sums-a-progression-of-given-volume-can-capture.md#counting-sums-before-reduction-identifies-them)

All projected labels of these $`h`$-fold sums lie in $`[-hB,hB]^s`$ and in the lattice of index $`\Delta`$. Equal projected labels give equal integer labels by injectivity of $`J`$ on the span, and equal labels have equal residues under $`\pi`$. Take $`s`$ independent projected columns, each of sup norm at most $`B`$, and let $`\Lambda_0`$ be the sublattice they generate. In each coset of $`\Lambda_0`$ the centered fundamental parallelepipeds based at the counted points have disjoint interiors and fit inside $`[-(h+s/2)B,(h+s/2)B]^s`$. Each has volume $`\det\Lambda_0`$, and there are $`\det\Lambda_0/\Delta`$ cosets inside the full projected lattice. The resulting upper count proves (4).

In logarithms (4) gives

~~~math
 \ln\Delta+(d-s)\ln h
  \le \ln\frac{(2B)^s}{Y}+\ln((d+1)d!)+O\!\left(\frac{d^2+s^2}{h}\right).
~~~

At the logarithmic-width marks, the norm choice of $`h`$ following (3) has $`\ln h=(1-o(1))(\ln p)/d`$. Thus each missing native direction costs a factor $`p^{(1-o(1))/d}`$ in the ratio of projected box volume to occupied endpoints, in addition to the index $`\Delta`$ and up to the displayed dimensional factor. The determinant can be read from a single $`d`$-column window. The estimate allows $`d`$ to increase as the support rate decreases.
