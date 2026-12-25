# Realizing all short primitive collisions at one bounded degree

## Which data are preserved

For a nontorsion algebraic unit $\alpha$ and an integer $K\ge3$, take every signed relation
$`\sum_{i=0}^{k-1} c_i\alpha^{t_i}=0`$ with $k\le K$, signs $`c_i=\pm1`$ and integer positions $`0=t_0<\cdots<t_{k-1}`$, having no proper nonempty zero subsum. Take all spans. Let $`U_\alpha`$ be the union of all integer differences $`t_i-t_j`$ in these primitive relations.

Two units have the same data if there is an increasing bijection of their gap sets taking the entire list of relations onto the other, term by term with signs preserved. We also require preservation of the sign, including equality to zero, of every sum of at most $e^K$ signed gaps with repetition.

**Theorem.** Suppose the list is nonempty. There is an absolute $C$ and a nontorsion unit $\beta$ with the same data and

~~~math
                     \deg\beta\le\exp(K^C).
~~~

Moreover either $\ln M(\alpha)\ge K^{-C}$ or there are infinitely many realizations of the same data with pairwise nonproportional gap sets. The degree bound is for one realization.

For fixed $K$ this puts every list in a finite collection. A realizing unit satisfies a monic signed polynomial, so each conjugate has modulus at most two. The sum of the absolute coefficients of its degree-$`d`$ minimal polynomial is at most $3^d$. For each candidate unit the [norm bound on gaps (4)](a-strip-of-distinct-binary-sums-at-a-first-collision.md#normalization-and-the-simultaneous-equations) bounds every span by $K\ln(K)d/\ln M(\beta)$, using only primitivity.

In particular on the [retained bands (4)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) under failure of uniform growth, let $s$ be the minimizing binary log count divided by the bit length $n$. At any sufficiently large such pair take the primitive signed collisions of weight at most $K$ on $[0,n)$, normalized by translating to start at zero. For $3\le K\le s^{-1/C}$, enlarging $C$ if needed, every nonempty such list admits the infinitely many realizations above. In particular **a list determining all gap ratios uniquely is excluded**.

Indeed the lift has log measure $H\sim s$, degree $d$ with $d\ln(4n)\ll ns^{13/12}$ and exact agreement of binary partitions through width $2n$. Taking $C>12$ and larger than the exponent in the alternative makes $H$ smaller than that threshold. Every primitive relation of weight at most $K$ at the lift has span at most $K\ln(K)d/H=o(n)$ by the same norm bound. Thus the two lists coincide, including the subsum tests. The theorem does not exclude flexible lists or give a lower bound when all collisions are heavy.

## A common set of candidate positions

In this proof call a positive quantity bounded if it is at most $\exp(K^{O(1)})$ with absolute constants. This convention allows fixed powers and products of polynomially many bounds. Fix a reference relation $F$ with positions $`0,s_1,\ldots,s_m`$. Write $s$ for the vector of its positive positions in the rest of the proof.

By the [polynomial denominator version of (1)](a-common-progression-for-the-gaps-of-all-primitive-collisions.md#the-union-of-the-gaps), there are bounded integers $D,R$ depending only on $K$, with $R\ge D+e^K$, such that every gap is
$z\cdot s/D$ for some $z\in\mathbb Z^m$ of maximum norm at most $R$. Take $D$ to be the least common multiple through the polynomial denominator bound and enlarge $R$ to absorb this factor. These same $D,R$ work for any unit and any reference relation.

Choose $\theta^D=\alpha$. At $\theta^s$ impose **all** nonzero vanishing integral Laurent equations of coefficient one-norm at most $K$ with exponent vectors of maximum norm at most $R^2$. They include the reference equation with positive labels $`De_i`$. The [simultaneous model](a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) gives a free abelian quotient $\pi:\mathbb Z^m\to J$ of rank $r\ge1$, a functional $\ell:J\to\mathbb Z$ recovering $s$, and a primitive irreducible noncyclotomic Laurent polynomial $P$ over the rationals on $J$. It divides all the imposed equations after projection and vanishes at $Y^g=\theta^{\ell(g)}$. Write $`g_i=\pi e_i`$.

We can choose coordinates on $J$ with bounded $`g_i`$. Indeed independent bounded kernel rows from the model give, by minors, $r$ independent bounded integral forms annihilating the kernel. This embeds $J$ as a full lattice in $\mathbb Z^r$ of bounded index by the determinant of any independent $r$ images. Passing to its triangular Hermite basis keeps the coordinates bounded by Cramer's rule.

For $`\|z\|_\infty\le R^2`$, $\ell(\pi z)=0$ implies $\pi z=0$, since otherwise the imposed binomial would give a cyclotomic factor. Choose the last coordinate so that on all these images its sign agrees with $\ell$. Indeed the inequalities $u(\pi z)\ge1$ for the positive images are feasible and have spanning normals since they include the $`g_i`$. A vertex exists and gives a bounded integral direction after clearing determinants and dividing by the content. Complete this primitive row to a bounded unimodular matrix by reducing two entries at a time to their gcd and zero. Each two-coordinate operation and its inverse have entries at most twice the original maximum absolute entry by Bézout, and at most $r-1$ operations are needed.

Translate the support of $P$ to contain zero. Its differences generate a subgroup $`J_0`$ containing $DJ$. Indeed splitting the reference equation by cosets of $`J_0`$ gives separate multiples of $P$, each vanishing at the mark. Primitivity leaves one coset, containing zero and all $`Dg_i`$. Thus $P$ has positive last span. Its exponents are bounded by additivity of widths in the reference equation. Also $`\ln\|P\|_1`$ is bounded since $m(P)\le\ln K$ by Gauss's lemma and the coefficient bound in each variable costs at most its span times $\ln 2$ in log magnitude. The latter follows from the univariate elementary symmetric functions and integration in the other variables, extracting one coefficient at a time.

## A direction preserving all the tests

Write $`b_i\in[0,D)`$ for the residues of the coordinates of $\ell$ and choose
$`v_i=b_i+D B^{i-1}`$, $1\le i\le r$, for a large positive integer $B$. Every lower threshold on $B$ below is bounded. On all the images in the sign test the last coordinate dominates for sufficiently large $B$. Also $v$ kills no nonzero integer vector up to any prescribed bounded maximum norm if $B$ is taken sufficiently large in terms of that bound, by the highest occupied coordinate.

Suppose $\zeta$ is any nontorsion root of $P(X^v)$, where $Y^g$ is sent to $X^{v(g)}$. It is a unit because the specialized reference relation has distinct exponents and extreme coefficients $\pm1$. For every candidate equation $Q$ in the original box, whether imposed or not,

~~~math
                Q(\theta^s)=0\quad\Longleftrightarrow\quad
                  (\pi Q)(\zeta^v)=0 .                               \tag{1}
~~~

The forward implication holds by construction. For the reverse, if $\pi Q$ is nonzero apply the simultaneous model again to $P,\pi Q$ at $\zeta^v$ in $r$ variables. Their exponent bounds and log coefficient bounds are bounded independently of $B$. The terms of $P$ remain distinct under $v$. The last lattice minimum estimate would give a nonzero bounded kernel row if the model took any proper quotient. Choose $B$ above this obstruction uniformly over the box. Hence $P,\pi Q$ share an irreducible Laurent factor already in $J$, giving $P\mid\pi Q$. Evaluation at the mark proves (1), also immediate if $\pi Q=0$.

Put $\beta=\zeta^D$. Match the integer candidates $\ell(\pi z)/D$ to $v(\pi z)/D$ for $`\|z\|_\infty\le R`$. Integrality agrees since $v\equiv\ell\pmod D$. Equality, ordering and the stated sums of gaps agree by the sign test in the larger box. Equation (1) preserves all signed relations through weight $K$ on the candidates and all their subsum tests. In particular the image of $F$ is primitive. Applying the same candidate bound at $\beta$ with this reference shows that every primitive relation there is included. Differences of positions are matched by the three-term additive comparisons. This proves exact agreement of the data.

## Existence of a nontorsion root

For $r=1$ this follows directly from noncyclotomicity. For $r\ge2$ write $a$ for the positive gcd of the values $v(g)$ on the support of $P$. Define $P^\sharp$ by multiplying each coefficient there by $(-1)^{v(g)/a}$. This character on $`J_0`$ is nonconstant on the support. Every torsion root $\xi$ of $P(X^v)$ is also a root of one of

~~~math
           P^\sharp(X^v),\qquad P(X^{2v}),\qquad P^\sharp(X^{2v}).
~~~

Indeed for $\eta=\xi^a$ a conjugate is $-\eta$ if its order is divisible by four, $\eta^2$ for odd order and $-\eta^2$ for order twice an odd number. Apply this to the equation with exponents $v(g)/a$.

The corresponding three Laurent polynomials before specialization are coprime to $P$. The first has different signs and identical support. For the other two, divisibility would also hold in $`\mathbb Q[J_0]`$ by splitting the quotient into cosets. There $P$ is still irreducible and its hypersurface would map into itself by squaring, possibly followed by the sign character. Translation by that same character conjugates the twisted map to squaring. The inclusion is equality of the image with the hypersurface by finiteness, dimension and rational irreducibility. The [power image criterion](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#when-two-power-images-agree) would make the translated equation cyclotomic. Undoing the sign and passing back to $J$ gives only cyclotomic factors, impossible.

After clearing monomial factors the three resultants with $P$ in the last variable are therefore nonzero. Their exponents are bounded by determinant expansion uniformly in the signs. Substitution of $`X^{v_i}`$ for the first $r-1$ variables keeps them nonzero by the highest occupied coordinate argument. Their total span is at most $`C_1 D B^{r-2}`$ with bounded $`C_1`$. This bounds the number of distinct torsion roots. Each has multiplicity at most $K-1$ in $P(X^v)$ by the specialized reference equation and the Vandermonde determinant on its exponents using $`X\,d/dX`$. But $P(X^v)$ has span at least $D B^{r-1}/2$ for sufficiently large $B$, proving existence. Taking a bounded such $B$ bounds the degree of $\zeta$, hence of $\beta$, as claimed.

For $r\ge2$ all sufficiently large $B$ work. The directions are pairwise nonproportional since their first coordinate is fixed and the second varies. As the reference labels generate $J$, their images cannot be proportional. Proportional gap sets would give proportional reference labels by uniqueness of the increasing bijection of finite ordered sets.

Finally for $r=1$, let $l$ be the gcd of the positive positions of $F$. Then $\ell$ is multiplication by $\pm l$, so $\alpha^l$ has bounded degree by the reference equation in the bounded coordinates. The [norm descent and one-variable measure bound](a-strip-of-distinct-binary-sums-at-a-first-collision.md#normalization-and-the-simultaneous-equations) give $\ln M(\alpha)\gg K^{-O(1)}$. Indeed the relative norm of $\alpha$ down to $\mathbb Q(\alpha^l)$ has degree at most that of $\alpha^l$, is nontorsion and has log measure at most that of $\alpha$. This proves the alternative.
