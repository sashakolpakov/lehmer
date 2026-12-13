# Which finite quotients does the original binary word fill after folding its powers by two?

Take a prime $p$, $y\in\mathbb F_p^\times$ and $n\ge1$. Let $\mathcal F$ be all polynomials of degree below $n$ with coefficients $0,\pm1$ vanishing at $y$. Every equality of two ordinary $n$-bit endpoint sums is recorded by one of these polynomials. If $\mathcal F=\{0\}$ there are $2^n$ endpoints. Otherwise take one nonzero $F$ from the collection, shifted down to start at exponent zero, with degree $g-1$ and $s$ occupied sites. The shifted polynomial belongs to the same collection.

For $1\le m\le n$ and either $a=2$ or $a=-2$, put
$$
 R=\mathbb Z[T]/(T^m-a),\qquad
 A=R/(W: W\in\mathcal F),\qquad J=|A|.
$$
There is a well-defined surjection from the ordinary endpoint set onto the binary colors attained in $A$, by sending an endpoint to the residue of any representing word. Put $B=2^{\lfloor n/m\rfloor}$ and $L=s\,2^{\lceil(g-1)/m\rceil}$. Then:

- If $B\ge L$, **all $J$ colors occur**, so the ordinary endpoint set has at least $J$ elements.
- For independent fair original bits, every color of $A$ has probability at most $(1+L/B)^m/J$ and at least $(1-L/B)_+^m/J$. In particular the original min-entropy is at least $\ln J-m\ln(1+L/B)$, simultaneously for all $m$ and both signs.
- The same statements hold for every further quotient of $A$ with its corresponding cardinality. In particular they apply to the quotient by $D$ and $T^m-a$ whenever a monic polynomial $D$ divides every original signed relation.

These statements apply at the observed multiplier and use only the bits in its original window. Since $L/B\le4s2^{-(n-g)/m}$, taking $m\le(n-g)/\log_2(8ms/\epsilon)$ for $0<\epsilon\le1$ gives a distribution equal to the uniform law on $A$ up to a multiplicative $1+O(\epsilon)$ at every color. The finite index here can be computed by integer row reduction using the folded relations and their $m$ translates.

## A binary word is uniform on an integer box

In the basis $1,T,\ldots,T^{m-1}$ of $R$, the $j$th coordinate of a word is the signed-base expansion $\sum_{k:j+km<n}b_{j+km} a^k$. For positive base two the coordinates are ordinary uniform binary integers. At negative base two, complementing each negative digit translates the coordinate to the same consecutive interval. Thus the full word gives the uniform distribution on the integer points of a translated, axis-aligned box with side lengths $B_j\in\{B,2B\}$, independently in its coordinates. Each integer point occurs exactly once.

Let $M_F$ be multiplication by $F$ in this basis. It has full rank. The polynomial $T^m-a$ is irreducible by Eisenstein at two, and cannot divide $F$ since its constant coefficient has magnitude two and $F(0)=\pm1$. The lattice $M_F\mathbb Z^m$ lies in the ideal defining $A$, so $J$ is finite. A fixed monomial $T^k$ sends basis vectors to distinct coordinates, with coefficients of magnitude at most $2^{\lceil k/m\rceil}$. Hence each row of $M_F$ has absolute sum at most $L$. Its centered fundamental parallelotope $M_F[-1/2,1/2)^m$ is contained in a cube whose coordinate widths are at most $L$.

When $B\ge L$, put the center of each integer coordinate interval at its midpoint. Every lattice coset has an integer member within $L/2$ of this center in every coordinate by rounding in the basis of $M_F$. This point belongs to the box, since an integer outside coordinate interval $j$ has distance at least $(B_j+1)/2$ from its midpoint. This gives full coverage.

For the probability bounds enclose the integer box in a real half-open box of widths $B_j$ with the same center. Tiles of any fixed lattice coset whose centers belong to the box cover the box with each face moved inward by $L/2$ and are contained in the box with the faces moved outward by $L/2$, up to boundaries of zero volume. Divide volumes by $|\det M_F|$, then sum over the lattice cosets in one $A$-color. This gives the stated bounds, or the sharper products $J^{-1}\prod_j(1\pm L/B_j)$ when every lower factor is nonnegative. This proof allows nonsquarefree $D$ and makes no distributional assumption on the actual subset sums.

## What the test reads at an algebraic unit

For a degree-$d$ algebraic unit $\alpha$ whose minimal polynomial divides every original signed relation, one available quotient has cardinality
$$
 J_m(a)=|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^m-a)|.
$$
Indeed this is the determinant of multiplication by $\alpha^m-a$ on $\mathbb Z[\alpha]$. In particular the larger of the two determinants at $2$ and $-2$ is an explicit min-entropy lower bound after subtracting $m\ln(1+L/B)$ from its logarithm. The same estimate holds directly for native binary words at $\alpha$ whenever $F$ is a signed native relation. For a fixed unit of logarithmic Mahler measure $H<\ln 2$, the required transfer holds at each of its sufficiently large degree-one prime reductions at $n=\lfloor\log_2p\rfloor$: any native nonzero signed difference has absolute norm at most $n^d e^{(n-1)H}<p$.

For a real Salem number $\beta$ with $\beta^m\ge4$, multiplication of the two determinants eliminates the possibility that neutral conjugates close to roots of unity make both tests small. For each such conjugate $z$, $|(z^m-2)(z^m+2)|=|z^{2m}-4|\ge3$. The expanding conjugate supplies at least $3\beta^{2m}/4$, and the contracting one at least three. Thus
$$
 H_\infty(n)\ \ge\ m\ln\beta+\frac{d-1}{2}\ln3
       +\tfrac12\ln(3/4)-m\ln(1+L/B).
$$
The finite-field quotient itself exists even in the absence of an algebraic lift. Proving that one such quotient of the full set of relations has exponential order at suitable $m$ for all eligible slow multipliers would give the desired growth. No uniform lower bound of this size is established here.

In finite checks the relation ideal was computed independently by enumerating all binary words, subtracting one representative within each actual endpoint, rotating the resulting columns after folding, and taking integer Hermite normal form. The volume bounds passed in 136 configurations on 12,096 classified words with $4\le n\le8$. Thirty folded quotients were nontrivial, and all 48 cases meeting the coverage threshold covered the entire computed quotient. For $p=53,y=23,n=7,m=3,a=-2$ one gets $J=5$, $L=B=4$, including equality at the threshold.

## Reading both signs in the same ordinary word

For every fixed Salem number $1<\beta<\sqrt2$ with degree $d$ and $H=\ln\beta$, the complete pair of folded residues has a sharper description. For all sufficiently large original widths $n$, the folded ideal from *all* ordinary relations is exactly the image of the minimal-polynomial ideal $(P)$ for both signs and every $m\le n$. Indeed the integral generation result gives $P$ as a combination of actual signed returns of bounded width depending only on $\beta$. The same is true at its prime reductions at their original widths for sufficiently large primes. [Integral generation from binary returns](when-cyclic-rotations-of-binary-relations-recover-the-entire-salem-period-quotient.md#what-the-integral-span-recovers)

Put $O=\mathbb Z[\beta]$ and $I_\pm=(\beta^m\mp2)O$. The two ideals are comaximal: a maximal ideal containing both would contain $4$, then $2$, then the unit $\beta^m$. Thus all pairs of residue classes are compatible, and their count is $J_m(2)J_m(-2)$. Each individual index is $\asymp_\beta \beta^m$, uniformly for large $m$. Indeed the neutral conjugates give factors in $[1,3]$ at both signs, the contracting conjugate gives a bounded factor separated from zero, and the expanding one supplies the factor of order $\beta^m$.

The earlier coverage theorem applies to every finite-index ideal $I$ of this fixed order. If $D=[O:I]\to\infty$, the first binary width covering the quotient is $(\ln D-(d-2)\ln\ln D)/H+O_\beta(1)$ uniformly in $I$. Apply this first to $I_\pm$ and then to their product. At **every** sufficiently large folding period $m$, the first width covering either specified sign, and the first width covering every pair in a single word, respectively, are
$$
 m-\frac{d-2}{H}\ln m+O_\beta(1),\qquad
 2m-\frac{d-2}{H}\ln m+O_\beta(1).
$$
In this statement the quotient is the fixed algebraic quotient at period $m$ and the input word may have any width. In particular the latest allowable $m$ for full joint coverage at original width $n$ is $(n+(d-2)\ln n/H)/2+O_\beta(1)$. Unlike the quotient by $\beta^m-1$, both signs have bounded neutral factors at every period. The constants depend on the Salem number. [Binary covering at the volume threshold, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)
