# How many distinct algebraic word values can merge in one prime residue

Let $R\in\mathbb Z[T]$ be primitive of degree $b\ge1$ and suppose $R(x)=0$ for $x\in\mathbb F_p^\times$. Write $\Delta_j(R)$ for the Gram determinant of the coefficient vectors of $R,TR,\ldots,T^{j-1}R$, with $\Delta_0=1$. Take a word length $t\ge b$ such that

~~~math
                          \sqrt{\Delta_{t-1}(R)}\le p .                  \tag{1}
~~~

**Theorem.** There is a primitive irreducible factor $P$ of $R$ with $P(x)=0\bmod p$ and the following property. Fix a complex root $\alpha$ of $P$. In every residue $z$, the words $W(T)=\sum_{i<t}\eta_i T^i$, $\eta_i\in\{0,1\}$, satisfying $W(x)=z$ take at most

~~~math
                       K=\exp\!\big(Cb\ln(2+t/b)\big)                   \tag{2}
~~~

distinct values $W(\alpha)$, for an absolute constant $C$. The same $P$ works for every residue and every restriction of the allowed words. It requires neither monicity nor a condition on the signs or locations of the coefficients. In particular, for the fair binary word, the greatest endpoint probability at $x$ lies between the greatest endpoint probability at $\alpha$ and $K$ times that probability. The number of residues represented lies between $1/K$ times the number of values at $\alpha$ and the number of such values. The lower bound on probabilities and the upper bound on support follow from Gauss's lemma, since algebraic equality implies equality at $x$.

The simple condition $\|R\|_2^{t-1}\le p$ implies (1) by Hadamard's inequality. If $R$ has a bounded number of terms and bounded Mahler measure then, uniformly for $b=o(n)$ and $n=\lceil\log_2p\rceil$, one may take

~~~math
 t=(1-o(1))\,\frac{\ln p}{\max(\ln2,\ln M(R))},\qquad t\le n .          \tag{3}
~~~

Indeed the sparse determinant bound gives $\ln\sqrt{\Delta_{t-1}}\le (t-1)\ln M(R)+O_s(b\ln(2+n/b))$, where $s$ is the number of terms. Subtracting a sufficiently large constant times $b\ln(2+n/b)$ from the width on the right of (3) suffices, using the denominator $\max(\ln2,\ln M(R))$ also in the upper estimate. [Sparse determinant bound](a-uniform-mahler-estimate-for-the-gram-determinants-of-sparse-relations.md)

## Two coefficient spaces

Work in the rational algebra $V=\mathbb Q[T]/(R)$. For each $m\ge b$, project coefficient space $\mathbb R^m$ onto $V_\mathbb R$, using polynomials of degree below $m$. Give the image the quotient Euclidean norm and write $O_m$ for the image of $\mathbb Z^m$. This is a lattice since the kernel is rational. Evaluation at $x$ gives a well-defined surjection $O_m\to\mathbb F_p$. Every integral polynomial in the rational ideal $(R)$ is an integral multiple of $R$ by primitivity. Denote the evaluation kernel by $L_m$.

Use the two lengths $t$ and $u=t+b-1$. Each shift $T^j$, $0\le j<b$, takes $L_t$ into $L_u$ and has operator norm at most one from the first quotient metric to the second. Shift the coefficient representative of least norm by $j$ sites, padding by zeros. These maps descend with the same bounds on the quotient by any common rational ideal.

The integral kernel in $\mathbb Z^u$ has the basis of $u-b=t-1$ shifts of $R$. Its covolume is $D=\sqrt{\Delta_{t-1}(R)}$. For **every** rational subspace $U\subseteq V$, the inverse image in $\mathbb Z^u$ of $O_u\cap U$ is an integral lattice of determinant at least one. Its determinant is $D$ times the covolume of $O_u\cap U$ in the induced quotient metric. This follows by extending an integral basis of the primitive kernel inside the preimage and projecting the remaining vectors orthogonally. Hence

~~~math
   (O_u\cap U)\text{ has nonzero image modulo }p
      \quad\Longrightarrow\quad
        \det(L_u\cap U)=p\det(O_u\cap U)\ge p/D\ge1.                    \tag{4}
~~~

In particular $\det L_u=p/D$. All volumes at length $u$ use the later metric, even when the subspace was selected using the earlier one.

## Selecting a quotient while preserving the marked root

Start with the zero ideal $U$. Project both lattices $L_t,L_u$ to the quotient $V/U$, using their respective quotient metrics. If every nonzero sublattice of the earlier projected lattice has determinant at least one, stop. Otherwise choose a nonzero sublattice $\Gamma$ minimizing determinant to the reciprocal rank and call its minimum $\lambda<1$. This minimum is attained by discreteness of exterior powers of a lattice.

In $V/U$ the span $W=\sum_{j=0}^{b-1}T^j\operatorname{span}_{\mathbb Q}\Gamma$ is an ideal since the displayed shifts span the algebra. In the **later** projected lattice the saturated intersection with $W$ has determinant at most $\lambda^{\dim W}$. To see this, append the shifted copies of $\Gamma$ in succession. At a step adding $l$ dimensions, the kernel on $\Gamma$ after projecting orthogonally off the previous span has rank $\operatorname{rank}\Gamma-l$. It is primitive by rationality of the spans. Its earlier determinant is at least $\lambda^{\operatorname{rank}\Gamma-l}$. Dividing the earlier determinant of $\Gamma$ by this lower bound gives at most $\lambda^l$ for its orthogonal quotient. The shift followed by projection contracts from the earlier to the later metric. Images of basis extensions therefore add at most $\lambda^l$ to the exterior volume as a multiplicative factor. Saturating can only decrease the determinant. Multiplication of the successive bounds proves the assertion.

Replace $U$ by the inverse image of $W$, and repeat. At each stage the determinant of $L_u$ intersected with the cumulative removed ideal is the product of the later saturated-intersection determinants of the stages. Indeed at each projection the intersection with the new subspace is exactly the image of the intersection with its preimage. Thus every nonzero cumulative removed ideal has this determinant strictly below one. By (4) the entire algebra cannot be removed, and $O_u\cap U$ evaluates to zero. The iteration ends in at most $b$ steps with a nonzero quotient and a weakly stable earlier projected lattice, meaning that every nonzero sublattice has determinant at least one.

Write the surviving algebra as $\mathbb Q[T]/(D_0)$ for a primitive divisor $D_0$ of $R$. If nothing was removed take $D_0=R$. Otherwise $\deg D_0<b$ and its coefficient vector represents an element of $O_u\cap U$. Hence $D_0(x)=0$ in both cases, so some primitive irreducible factor $P$ of $D_0$ vanishes at $x$. This argument permits multiple factors of $R$ to acquire the same root modulo $p$.

In the final quotient each binary word lies in the ball of radius $\sqrt t$ by its literal coefficient vector. The images of all the words of one residue belong to a single translate of the weakly stable earlier lattice. In rank $d\le b$, such a translate meets this ball in at most $\exp(O(d\ln(2+t/d)))$ points. For example, the Gaussian mass at scale one is bounded by $C_0^d$ by the reverse Minkowski bound. Poisson summation bounds a translated Gaussian by the centered one and increasing the scale to $s\ge1$ costs at most $s^d$. Choose $s=\max(1,\sqrt{t/d})$ and use $e^{\pi t/s^2}\le e^{\pi d}$ to count the ball. The bound increases on replacing $d$ by $b$. Finally evaluation at $\alpha$ factors through this quotient and can only reduce the number of values. This proves (2). If only words with at most $m$ occupied sites are considered, the radius becomes $\sqrt m$ and (2) improves to $\exp(Cb\ln(2+m/b))$ for the very same $P$. [Gaussian estimate, Corollary 4.4](https://arxiv.org/html/2610.29238v2#S4.SS4)

## An all-width estimate for reciprocal factors and Salem reductions

When the given relation is itself a primitive irreducible polynomial $P$ of degree $d$, the determinant threshold (1) can be removed entirely. For $t\ge d$ put $D=\sqrt{\Delta_{t-1}(P)}$. Among length-$t$ words with at most $m$ occupied sites, the number of distinct values at a root of $P$ above any one modular residue is at most

~~~math
            \max(1,D/p)\exp\!\big(Cd\ln(2+m/d)\big).                    \tag{5}
~~~

Indeed take the minimizing sublattice in the earlier space before removing any ideal. Its shifted span is already the full field. The exterior-volume argument gives $p/D\le\lambda^d$ even when $\lambda\ge1$ or $D>p$. With $a=\max(1,(D/p)^{1/d})$ the lattice $aL_t$ is therefore weakly stable. Use the ball of radius $a\sqrt m$ and the Gaussian at scale $a\max(1,\sqrt{m/d})$. The increase in centered Gaussian mass from scale one costs at most this scale to the power $d$ by Poisson summation. This produces the single factor $a^d=\max(1,D/p)$ in (5).

One consequence uses just $M=M(P)$ and the polynomial discriminant. Write $\operatorname{rd}(P)=|\operatorname{disc} P|^{1/d}$ and $u=t+d-1$. Then

~~~math
         D\ \le\ M^{u-1}\big(u/\operatorname{rd}(P)\big)^{d/2}.
~~~

For the normalization with nonmonic $P$, let $A$ be its absolute leading coefficient, and let $V$ be the $d$ by $u$ matrix of evaluation at the distinct roots, with columns their powers from $0$ to $u-1$. Its complementary maximal minors agree up to signs and a scalar with those of the $u$ by $t-1$ matrix of coefficient shifts of $P$, by orthogonality under the bilinear pairing. The scalar in the direction from evaluation minors to shift minors has magnitude $A^{t-1}/|\det V_0|$, where $V_0$ is the Vandermonde block of the first $d$ columns. This follows by looking at those columns and the complementary triangular block. Now $|\det V_0|=\sqrt{|\operatorname{disc}P|}/A^{d-1}$. Apply Cauchy–Binet and bound each row norm of $V$ at a root $\alpha_i$ by $\sqrt{u}\max(1,|\alpha_i|)^{u-1}$. The powers of $A$ cancel, giving the inequality also at $t=d$.

In particular take any varying sequence of such $P$, including reciprocal polynomials and Salem polynomials, with $d=o(n)$, $M(P)\le2$, and $\operatorname{rd}(P)\ge c d$ for fixed $c>0$. At every scalar root modulo $p$, each residue contains at most $\exp(O_c(d\ln(2+n/d)))=\exp(o(n))$ different length-$n$ sums from the number field. Indeed $M^{u-1}/p\le 2^{O(d)}$ by $2^{n-1}\le p$. Thus modular reduction preserves the normalized logarithm of support and of peak probability up to $o(1)$, uniformly over these roots. This comparison still requires an independent lower bound for the number of algebraic sums to give a positive growth rate.

## An ordinary pair-sum equality bounds every endpoint probability

Let $\theta>1$ be the real root of $T^3-T-1$, and put

~~~math
 \psi(v)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)],
 \qquad \kappa=\psi\!\left(\sqrt{1-\theta^{-2}}\right).
~~~

At every sequence of primes and marks with $\operatorname{ord}_p(x)\ge n$, suppose two different unordered pairs of powers in an exponent interval of length $b=o(n)$ have the same sum. Repetitions are allowed within a pair. Then at the original width $n$ every individual fair endpoint has probability at most $\exp(-(\kappa-o(1))n)$. In particular there are at least $\exp((\kappa-o(1))n)$ ordinary subset sums. The earlier support bound $e^{n/55}$ permits span up to $32n$. [Longer spans](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

To prove the assertion, translate the smallest exponent to zero. A shared site would force a repeated power in this interval, impossible for large $n$. If both pairs are doubled the equality is also impossible for odd $p$. The remaining polynomial $R$ of the pair-sum equality is primitive with at most four terms. At four distinct sites $M(R)\le\|R\|_2=2$. With one pair doubled, on the unit circle divide by its monomial to obtain $2(1-U)$ up to sign, where $U$ is the average of the other two Laurent monomials. For $0<r<1$, the mean of $\ln|1-rU|$ is nonpositive: expand the logarithm and each constant term of $U^j$ is nonnegative. Let $r\uparrow1$. The integrals converge by continuity of polynomial Mahler measure in its coefficients after clearing the negative powers. Thus again $M(R)\le2$. Take $t=(1-o(1))n$ in (3).

No marked factor is cyclotomic here. At a complex root of unity $\zeta$ giving the pair equality, two chords of the unit circle have the same midpoint. If the midpoint is nonzero their endpoint pairs coincide: their endpoints lie on the intersection of the circle and its reflection in that midpoint, with at most two points. This yields a cross-pair identity $\zeta^h=1$ with $0<|h|\le b$. For midpoint zero each pair is antipodal, giving $\zeta^h=-1$ with $0<|h|\le b$. The corresponding minimal polynomial divides $T^{|h|}-1$ or $T^{|h|}+1$ over $\mathbb Z$, which would force $\operatorname{ord}_p(x)\le2b$ if marked.

A nontorsion reciprocal factor is also impossible. Applying the pair equality at a root $\alpha$ and its inverse shows that the common sum is zero or the two pair products agree. A zero sum forces a root of unity. Equal sums and products force the endpoint multisets to coincide, again forcing torsion. Thus a marked factor is either nonunit (all binary words are distinct there because a trimmed difference has unit leading and constant coefficients) or is the polynomial of a nonreciprocal unit. Smyth's theorem gives $M(P)\ge\theta$ for that unit. Its native largest atom at length $t$ is at most $e^{-\kappa t}$ by the finite determinant and binary fiber bound. Apply (2) and $b\ln(2+n/b)=o(n)$. Adding the remaining independent bits cannot increase the peak. [Smyth's measure bound](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7) · [Native atom estimate](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

The conclusion survives arbitrary erasures. On any $m$ prescribed sites of the full $n$-site interval, with $b=o(m)$, the peak is at most $\exp(-(\kappa-o(1))m)$, uniformly in the mask. Indeed every marked factor $P$ is nonreciprocal by the preceding argument. Set $d=\deg P\le b$. The mixed-conjugate interpolation theorem with the witness $R$ gives at most

~~~math
          \max(1,M(P)^{n+1}/p)\exp\!\big(O(d\ln(2+4\sqrt{m/d}))\big)
~~~

distinct native values per residue, using $\|R\|_1=4$. The first factor is at most four since $M(P)\le M(R)\le2$ and $2^{n-1}\le p$. On a unit the native maximum-atom bound $\exp(-\kappa m)$ holds on arbitrary sites, by applying the stationary Gaussian inequality at each occupied site. On a nonunit all $2^m$ sums are distinct. This gives the assertion, including masks too sparse for an error of order $o(n)$ to suffice. [Mixed-conjugate theorem for masks](binary-word-fibers-at-an-expanding-factor-of-a-bounded-relation.md) · [Native peak estimate on arbitrary sites](../../research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md#a-uniform-factor-in-every-block-at-high-degree)

### A four-site relation with a strictly smaller than full support exponent

One can also bound the best possible support exponent for this whole class from above. At every sufficiently large prime and every root $x$ of $T^3-T-1$ modulo $p$,

~~~math
               1+x^4=x^2+x^3,\qquad Y_n(x)\asymp\theta^n .
~~~

The relation follows by multiplying the cubic by $T-1$. The polynomial is irreducible by the rational root test, and the two conjugates other than $\theta$ form a nonreal pair of modulus $\theta^{-1/2}<1$ by the discriminant and the constant coefficient. At $\theta$, adding $[0,1]$ to the set of length-$j$ sums covers the interval $[0,1+\sum_{i<j}\theta^i]$. This follows by induction since the copy translated by $\theta^j$ starts before the preceding interval ends, using $\theta<2$. Thus there are at least $\theta^n$ distinct native sums. For the upper bound the other conjugate sums stay in a bounded disk and the real sums lie in an interval of length $O(\theta^n)$. The embedding of $\mathbb Z[\theta]$ is a fixed full lattice in $\mathbb R\times\mathbb C$. Cover this cylinder by $O(\theta^n)$ unit boxes, each meeting a bounded number of lattice points. This proves the matching upper bound.

A nonzero native difference has integral norm of magnitude $O(\theta^n)$ by the same three conjugate bounds, strictly less than $p$ for all sufficiently large $p$. It cannot vanish at $x$, so reduction preserves the entire native partition at this width. The same norm bound for $\theta^h-1$ excludes order $h\le n$. There are even a positive proportion of primes on which such a root exists and has order exceeding $(\ln p)^2$. Completely split primes for the cubic have positive density. Among primes up to $X$ the presence of a scalar root of order at most $(\ln X)^2$ requires divisibility of $\prod_{h\le(\ln X)^2}|N(\theta^h-1)|$, whose logarithm is $O((\ln X)^4)$. This removes a zero-density set. [Split primes and reduction of multiplicative orders](https://arxiv.org/pdf/1810.13363#page=4)

Consequently the uniform exponent for the **support** in the short pair-sum class, measured as $\ln Y_n/\ln p$, is at least $\kappa/\ln2=0.337588\ldots$ in the lower limit and at most $\ln\theta/\ln2=0.40568\ldots$. The upper endpoint here describes the support of the cubic example. It does not determine the optimal exponent for the whole class.

### Relations forced at orders above the square root

The bound in terms of the factor degree also applies to pair equalities far outside the original word. At sufficiently large primes let $L$ be any integer with $2\sqrt p\le L\le\operatorname{ord}_p(x)$. Then **at least $cL^3/p$ distinct monic irreducible polynomials** have all of the following properties, for an absolute $c>0$:

* They vanish at $x$ modulo $p$, define nonreciprocal algebraic units, and have measure at most two.
* Each divides the polynomial of a nontrivial pair equality among the first $L$ powers whose common residue is nonzero. In particular each has degree below $L$.
* For each fixed $\delta>0$, if $\ln Y_n(x)\le(\kappa-\delta)n$, **every** marked factor from these equalities has degree at least $c_\delta n$ for all sufficiently large $p$.

Indeed the $L$ powers are distinct. Use only pairs of different sites. Among their $\binom L2$ unordered pairs at most $L/2$ have sum zero, since antipodes are disjoint pairs. The number $N'$ retained is at least $3L^2/8$ for $L\ge8$. Cauchy–Schwarz gives at least $(N'^2/(p-1)-N')/2\gg L^4/p$ unordered collisions of distinct pairs, since $N'\ge3p/2$. Each equality has four distinct sites. Its trimmed polynomial has unit extreme coefficients and coefficient norm two. The earlier reciprocal-factor argument excludes nontorsion reciprocal roots. A cyclotomic factor vanishing at $x$ would give coincident cross-pair sites or a zero pair sum also at $x$, by reducing the identities among the roots of unity. Thus every such polynomial has a marked nonreciprocal unit factor and all have measure at most two.

Fix a nonreciprocal factor and one root $\alpha$, which is nontorsion. The equality at $\alpha$ gives

~~~math
               \alpha^{i-\ell}+\alpha^{j-\ell}-\alpha^{k-\ell}=1 .
~~~

Its solutions here are nondegenerate. Cancellation of two of the displayed terms would identify cross-pair exponents or give antipodal powers of a nontorsion number. The three displayed coordinates lie in the multiplicative group $\langle\alpha\rangle^3$, of rank three. The uniform unit-equation theorem bounds the number of such triples of differences by an absolute constant, and each has at most $L$ choices of $\ell$. So one irreducible factor accounts for $O(L)$ collisions, proving the distinct-factor count. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

For the last assertion use the mixed-conjugate bound for each such factor of degree $d$, with $J=4$, the entire width $n$, and the bounded prefactor as above. The argument gives

~~~math
      \ln Y_n(x)\ge \kappa n-\ln4-Cd\ln(2+4\sqrt{n/d}).
~~~

The last term divided by $n$ tends to zero with $d/n$, uniformly in the exponent span of the relation. This proves the claimed degree floor. For example, at orders at least $\lceil2\sqrt p\rceil$, an exponent below $\kappa-\delta$ forces $\gg\sqrt p$ different marked factors in this linear lower degree range and below $\lceil2\sqrt p\rceil$. Whether this many large-degree factors can coexist with arbitrarily slow growth of the original subset sums remains open.

## Other short sparse relations

For a primitive trinomial $R=A+B T^j+C T^b$ with nonzero coefficients bounded by a fixed constant and $0<j<b=o(n)$, every $x$ of order at least $n$ with $R(x)=0$ satisfies

~~~math
 -\ln\max_z\Pr(W_n(x)=z)
       \ \ge\ (\kappa-o(1))\frac{\ln p}{\max(\ln2,\ln M(R))}.          \tag{6}
~~~

To see why even a reciprocal factor gives enough growth, take a root $\alpha$ of such a factor and set $u=\alpha^j$, $v=\alpha^b$. Multiplying $A+Bu=-Cv$ by its inverted identity gives $u+u^{-1}=(C^2-A^2-B^2)/(AB)$. If $\alpha$ is a unit the rational number on the right is an integer. For torsion $\alpha$ that integer belongs to $\{-2,-1,0,1,2\}$, so $u^{12}=1$. Its minimal polynomial therefore divides $T^{12j}-1$ and cannot be marked once $12b<n$. This torsion argument also follows by complex conjugation.

For a nontorsion reciprocal unit the integer has absolute value at least three, so $K=\mathbb Q(u)$ is real quadratic. The norm $\beta=N_{\mathbb Q(\alpha)/K}(\alpha)$ satisfies $\beta^j=u^{[\mathbb Q(\alpha):K]}$ and is nontorsion. It is a quadratic unit of norm one, since the reciprocal irreducible polynomial of $\alpha$ has constant term one. Hence the absolute trace of $\beta$ is at least three and $M(\beta)\ge(3+\sqrt5)/2$. Grouping conjugates in the norm gives $M(\alpha)\ge M(\beta)>\theta$. The nonreciprocal units satisfy Smyth's bound, and nonunits have distinct native word values. Equations (2) and (3) now give (6).

More generally, fix $s$ and a coefficient bound. Suppose a primitive relation $R$ of span $b=o(n)$ has at most $s$ terms and precisely one distinct noncyclotomic irreducible factor $P$, after removal of any initial monomial. For the orders required in the finite-field conjecture every marked factor must then be $P$. Indeed a cyclotomic factor $\Phi_h$ has $\varphi(h)\le b$, hence $h\ll b\ln\ln(3b)$ by the standard lower bound for the totient. If marked, the order of $x$ divides $h$. This excludes it for $\operatorname{ord}_p(x)\ge(\ln p)\ln\ln\ln p$ at all sufficiently large primes. Dobrowolski's sparse measure theorem gives $M(R)\ge1+\delta_s$ with $\delta_s>0$ independent of the exponents. The multiplicity $e$ of $P$ is at most $s-1$: a zero of multiplicity $s$ would annihilate the first $s$ logarithmic derivatives of $R$ starting with order zero, contradicting the invertible Vandermonde matrix on its distinct exponents. Thus $M(P)=M(R)^{1/e}\ge(1+\delta_s)^{1/(s-1)}$. Equations (2) and (3) again give a positive uniform peak exponent at width $n$. This includes an irreducible sparse relation and allows arbitrarily many cyclotomic factors. The lower bound for $M(R)$ alone does not prescribe which factor is marked when several different noncyclotomic factors are present. [Dobrowolski, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2) · [Finite-field order condition and totient bound](https://arxiv.org/pdf/1810.13363#page=3)

These results use the arithmetic of a relation available at the given multiplier. A uniform exponential bound on the remaining high-order multipliers is open.
