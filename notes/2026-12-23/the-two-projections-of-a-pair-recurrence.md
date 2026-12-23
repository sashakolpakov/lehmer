# The two projections of a pair recurrence

## The graph on a quotient

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$. At length $n$ let $s$ be the log number of binary sums at $\alpha$ divided by $n$. Assume $s$ sufficiently small. Use the [weighted lattice functional and price](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant)

~~~math
              \mathcal H_N(R)+u(N-\mathop{\mathrm{rank}}R),
                        \qquad u=\ln\sqrt 2 ,
~~~

always selecting the minimizer of greatest rank. Write $`F_t`$ for the monic gcd of the weighted optimizer in the scalar kernel at width $t\ge n$, and $k$ for the codimension of the **ordinary** optimizer at $n$ at this price. Here the ordinary functional uses $\ln\det R$ in place of $`\mathcal H_N(R)`$. These gcds are monic integer polynomials with unit constant term. Indeed the rate at $t$ is at most $2s$ by concatenation, so the [scalar estimates and inclusion of the ordinary optimizer](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) apply.

Fix a positive integer $q$. At each width $t\ge n$ let $`R_t`$ be the weighted optimizer in $N=2t$ coordinates for the pair kernel

~~~math
       \Lambda_t(q)=\{(f,g)\in\mathbb Z[X]_{\lt t}^2:
                            f(\alpha)+\alpha^q g(\alpha)=0\}.
~~~

For a monic divisor $D$ of $`F_n`$ let $`V_D`$ at width $m\ge n$ be the space of real sequences of length $m$ satisfying the recurrence $D$. Equivalently it is orthogonal to all fitting multiples of $D$. Its elements extend uniquely to bi-infinite sequences since $D(0)$ is a unit. Use $T$ for the forward shift on these sequences, restricted again to the given width. In particular $`V_1=0`$.

**Lemma.** There exists an integer $n\le m\le n+2k$ where $`R_m,R_{m+1}`$ have equal codimension in their respective ambient spaces. At any such $m$ write $`W=R_m^\perp`$ inside $\mathbb R^m\oplus\mathbb R^m$. There are monic integral polynomials $`C\mid A\mid F_m`$ with the following properties.

* Both coordinate projections of $W$ equal $`V_A`$.
* Both intersections with the individual coordinate spaces equal $`V_C`$ in their respective coordinates.
* On passing to the quotient by $`V_C\oplus V_C`$ the image of $W$ is the graph of an invertible map $`L:V_A/V_C\to V_A/V_C`$ commuting with the shift.

For $q\ge m$, put $`B=F_{m+q}`$. Then $B\mid A$ and

~~~math
                   L(v+V_C)=T^q v+V_C\qquad(v\in V_B).               \tag{1}
~~~

In particular if $C$ is a product of cyclotomic polynomials, possibly $1$, the product of moduli of the eigenvalues of $L$ outside the unit circle, counted with multiplicity, is at least $`\exp(q H_B)`$ for $`H_B=\ln M(B)`$. If only $P\nmid C$ is known, the same bound with $`H_P`$ holds, even without $q\ge m$.

## Finding a consecutive equality

By [weighted submodularity (5)](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion), the chosen optimizer contains each optimizer on a subset of the coordinates with the induced kernel. Indeed pad the latter by zeros, adding a constant per new position, and compare the intersection and sum at the two minima. The functional is invariant under coordinate permutations. This proof applies to the pair as well as the scalar kernel.

Each scalar optimizer on a single channel therefore embeds into $`R_t`$, and both translates of $`R_t`$ embed into $`R_{t+1}`$. At $n$ the pair codimension is at most $2k$. Moreover the scalar weighted optimizer is nonzero at each width, since it contains the ordinary one. It uses both endpoints. If an endpoint were inactive, translation toward it would give another optimizer of the same rank with different support, contradicting uniqueness. Consequently the last pair of coordinates of $`R_{t+1}`$ has rank two and so does the first pair. Padding $`R_t`$ and using the last pair shows rank growth at least two. Thus the codimensions are nonincreasing and cannot drop strictly at each of $2k+1$ successive steps.

## The invariant spaces

Put $`W'=R_{m+1}^\perp`$. At a consecutive equality the restrictions to the initial and final $m$ pairs of coordinates give isomorphisms $W'\to W$. Inclusion follows from the two translates of $`R_m`$, and injectivity from the two endpoint ranks. Denote the final restriction composed with the inverse initial restriction by $U:W\to W$. These spaces and maps are rational. As $U$ is invertible, each $w\in W$ extends to a pair of sequences on all integers by sliding the window using $U^j w$. Successive windows agree on the common $m-1$ positions by construction.

Let $a$ denote the linear functional taking the first entry of the first channel in $W$. For every scalar optimizer row $f$ at $m$, the single-channel inclusion gives

~~~math
                        a f(U)=0.
~~~

Consequently $`a F_m(U)=0`$ by the polynomial gcd identity over $\mathbb Q$. The degree of $`F_m`$ is at most $`k<m`$, by nesting of the scalar optimizers, since a lattice of multiples of a degree-$`d`$ polynomial has codimension at least $d$. Both channels therefore extend by the scalar recurrence $`F_m`$. In particular if one is zero in the window it is zero on all integers.

For the first projection let $A$ be the monic generator of the ideal of rational polynomials $f$ satisfying $a f(U)=0$. It divides $`F_m`$, so is integral. The first projection lies in $`V_A`$ and equals it by dimension. Indeed for $r=\deg A$, the first $r$ coordinate functionals $a,aU,\ldots,aU^{r-1}$ are linearly independent over $\mathbb Q$ by minimality, hence over $\mathbb R$ by rationality. The same proof on the invariant rational subspace with zero second channel gives a first-only space $`V_C`$ for some $C\mid A$. These arguments apply with the channels exchanged.

All monic factors of $`F_m`$ are reciprocal up to sign. In fact $`H_{F_m}\le 2s`$ by the [native excess bound](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) for the ordinary gcd, of which $`F_m`$ is a divisor. Apply the [reciprocity argument by Parseval](../2026-12-21/a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#why-the-relations-lift-at-this-prime) to each factor. In particular $P$ is reciprocal. Reversing both channels while swapping them preserves the pair kernel, since the resulting value is $\alpha^{m-1+q}$ times the original pair polynomial evaluated at $\alpha^{-1}$. Therefore it preserves $W$ by uniqueness of the optimizer. Each scalar recurrence space just obtained is itself invariant under reversal by reciprocity. This proves the two equalities between corresponding spaces in the lemma. Removing the two pure spaces leaves a graph with both coordinate maps bijective. Invariance under $U$ on windows is invariance under $(T,T)$ on $`V_A\oplus V_A`$, so the graph map commutes with $T$.

## The action on the scalar modes

If $q\ge m$, embed the two words in the disjoint intervals $[0,m)$ and $[q,q+m)$ of a word of length $q+m$. The induced kernel is exactly $`\Lambda_m(q)`$. The scalar optimizer at $m+q$ contains this copy of $`R_m`$. Thus every row $(f,g)$ of $`R_m`$ satisfies

~~~math
                          B\mid f+X^q g .
~~~

Nesting gives $`B\mid F_m`$. Testing the displayed divisibility against any solution of the recurrence $B$ gives $(v,T^q v)\in W$ for every $`v\in V_B`$. This implies $B\mid A$, since on $`V_B`$ the shift has minimal and characteristic polynomial $B$ by the companion matrix description. It also gives (1). Regardless of overlap, the divisibility by $P$ holds by the definition of the pair kernel, giving the assertion with $P$.

If $C$ has only torsion roots, remove all cyclotomic factors from $B$ to get $`B_*`$, with multiplicities retained on the other roots. The space $`V_{B_*}`$ injects into $`V_A/V_C`$ by coprimality. On its image $L$ has the action of $T^q$, so the eigenvalues there are the $`q`$th powers of the roots of $`B_*`$ with their multiplicities. Their expanding moduli multiply to $`\exp(qH_B)`$. The argument on $`V_P`$ is identical when $P\nmid C$. This proves the lemma.
