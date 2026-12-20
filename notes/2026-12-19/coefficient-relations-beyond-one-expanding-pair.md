# Coefficient relations beyond one expanding pair

Let $\beta$ be a nontorsion reciprocal algebraic unit of degree $D=2r$. Write $H=\ln M(\beta)$ and assume every positive power still has degree $D$. Choose one root $\gamma_i$ in each inverse pair of conjugates. Write

~~~math
 P_q(T)=\prod_{i=1}^r(T-\gamma_i^q)(T-\gamma_i^{-q})
       =\sum_{j=0}^{2r} c_j(q) T^j .
~~~

Let $\lambda_1(q),\ldots,\lambda_r(q)$ be the successive minima for the maximum norm of the integer kernel of $(c_0(q),\ldots,c_r(q))$. Thus $\lambda_1$ measures the smallest nontrivial relation on the first half of the coefficients, including the middle. We allow any number of conjugates off the unit circle.

**Theorem.** Suppose the inverse pairs are partitioned into $t$ blocks of size $b$, with $r=bt$ and $b\ge\max(6,2t+2)$. Suppose the splitting group permutes the blocks, and contains the ordinary alternating permutations on each block acting independently in the chosen orientations.

1. If the group also contains every even set of inversions within each block, independently in different blocks, then

~~~math
           \boxed{\displaystyle
             \lim_{q\to\infty}q^{-1}\ln\lambda_i(q)=H/r
                         \qquad(1\le i\le r).}                       \tag{1}
~~~

2. Suppose instead every group element takes each oriented block onto an oriented block or its inverse, and the product of the chosen roots in each block is a root of unity. Then, with $l=\lfloor b/2\rfloor$ and $n=b-l$,

~~~math
             \liminf_{q\to\infty}q^{-1}\ln\lambda_1(q)
                \ge \frac{b l}{2n(b-1)}\,\frac H r .                  \tag{2}
~~~

The factor in (2) tends to $1/2$. It improves to $b/(2n)$ if in every oriented block at most $l$ roots have modulus above one and at most $l$ have modulus below one. For even $b$ this recovers (1).

Together these cases cover every sufficiently small **strict degree record**, meaning that $H$ is the smallest positive log measure of a unit through degree $D$ and no smaller degree attains it. We prove this below. The constants in the bounds are uniform. The limits take $q$ to infinity for a fixed unit.

## The coefficient kernel and its first slope

Write

~~~math
    \prod_{i=1}^r (T^2-Z_iT+1)=\sum_{j=0}^{2r} f_j(Z)T^j,
      \qquad Z_i=X_i+X_i^{-1},\qquad f=(f_0,\ldots,f_r).
~~~

In case 1 the $\gamma_i$ are multiplicatively independent modulo torsion. In fact, in any relation modulo torsion, inverting two roots and dividing the two relations makes the product of just those two powered roots torsion. Applying this to three pairs of indices within a triple shows that every exponent vanishes.

In case 2 any multiplicative relation modulo torsion has constant exponents on each block. To see this, put relations in the rational kernel of the map sending coordinate vectors to the root classes in the multiplicative group modulo torsion tensored with $\mathbb Q$. If some relation has unequal coefficients in a block, subtract its average under the alternating group of that block. This produces a nonzero sum-zero vector on the block in the kernel. Its translates span the full sum-zero space. Indeed, average a translate with nonzero first coordinate over the stabilizer of that coordinate. All remaining coordinates become equal, so the translates of this average span every coordinate difference. The kernel would contain a difference of two distinct root classes, contradicting preservation of the degree under powers.

Thus in case 2 all but one chosen root per block give a free basis modulo torsion. On each block $B$ write $\xi_B=\prod_{i\in B}\gamma_i$. Fix a residue class $a$ of $q$ modulo the common order of the $\xi_B$, which are conjugate up to inversion. Use the formal equations

~~~math
                     \prod_{i\in B}X_i=\xi_B^a .                     \tag{3}
~~~

Eliminating one variable per block gives independent Laurent variables. In case 1 all the $X_i$ are independent and there is just one class.

Use the [degree and polygon of the successive minima theorem](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#the-polygon) for the space $V=\ker f$ over the field of rational functions in the independent variables, with algebraic constants. Its specialization $X_i=\gamma_i^q$ is the coefficient kernel over $\mathbb Q$. For clarity, that proof works unchanged with this row in place of the power matrix. The entries are Laurent polynomials, the specialized kernel is rational, and the Galois action with monomial substitutions permutes the inverse pairs and preserves $f$. These are the required inputs for the [rational flag](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#why-the-flag-specializes-to-rational-spaces). The [moving vector bound and covolume calculation](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#from-a-moving-integer-vector-to-a-degree-bound) there apply to arbitrary such subspaces.

In particular the first rate is $d(U)/h$, where $U$ is the unique largest subspace minimizing $d(U)/\dim U$ among nonzero subspaces of $V$, and $h=\dim U$. The sum of all the rates is $d(V)$. For a primitive Laurent tuple $P$ of Plücker coordinates of $U$, this degree $d(U)$ is the average over embeddings of

~~~math
                   h_P(w)=\max_{u\in\mathop{\mathrm{supp}}P}w\cdot u,
                  \qquad w_i=\ln|\sigma\gamma_i|.
~~~

Use only independent coordinates in this pairing. In case 2 full weight vectors have block sums zero, so they give exactly the same pairing on Laurent exponents modulo the block constants. In both cases $\sum_i|w_i|=H$ on the full list. Also $d(V)\le H$ since $f_0=1$ and the exponents in $f$ start in $[-1,1]^r$ before any elimination.

Subtract the barycenter of the finite exponent support from every exponent, and denote the resulting support function by $p$. Such translation does not affect the degree since the weights average to zero. The centered support is invariant under the Galois exponent action. Indeed uniqueness preserves $U$, primitivity makes its transformed tuple differ only by a Laurent unit, and centering removes the resulting translation. Consequently $p$ equals $d(U)$ at **each** Galois translate of $w$ and is at most $d(U)$ on their convex hull.

## Independent inversions

Here $d(V)=H$. Its primitive tuple is $f$ up to permutation and signs, since $f_0=1$. The exponents lie in $[-1,1]^r$, and every vertex occurs in the term $(-1)^r\prod_i Z_i$ of $f_r$. It suffices to prove $d(U)\ge hH/r$.

### Projecting the Plücker tuple under inversion

Every signed permutation arising from the group acts on the variables alone preserving both $V$ and $d$. This follows from the symmetry of the formal row and the permutation of the list of weights. Thus it preserves $U$ even with the constants fixed. The widths of its primitive tuple are the same integer $\mu$ in every direction of the coordinate axes, by transitivity on inverse pairs. Shift the coordinate minima to zero and then multiply by $\prod_i X_i^{-\mu/2}$ to obtain the centered tuple $Q$, allowing formal half powers. Each coordinate interval is now $[-\mu/2,\mu/2]$. The center agrees with the support barycenter because each coordinate is reversed by some even inversion preserving the centered support.

Every such group action sends $Q$ to a scalar multiple of itself. The scalar is a character since the constants are fixed. This character is trivial on the even inversions of each block. All inversions of pairs there are conjugate by alternating permutations. If their common scalar is $z$, composing the inversions on $`\{i,j\}`$ and $`\{j,k\}`$ gives the one on $`\{i,k\}`$ and forces $z^2=z$.

For each coordinate let $I_i$ be inversion of that variable. Decompose $Q$ using the commuting projectors $(1\pm I_i)/2$ for **all** individual inversions. In a nonzero component the signs must be constant on each block, since every pair inversion within that block fixes $Q$. Put $S$ equal to the union of the blocks with negative sign. For even $\mu$ this component has the form

~~~math
                     \prod_{i\in S}(X_i-X_i^{-1})\ C(Z) .             \tag{4}
~~~

For odd $\mu$ it has the form

~~~math
              \prod_{i=1}^r(X_i^{1/2}+\epsilon_i X_i^{-1/2})\ C(Z),
                   \qquad \epsilon_i=(-1)^{\mathbf1_{i\in S}} .      \tag{5}
~~~

Indeed in one variable the symmetric Laurent polynomials are polynomials in $Z$, and the antisymmetric ones are $X-X^{-1}$ times such polynomials. For half powers, $X^{j+1/2}\pm X^{-j-1/2}$ is $X^{1/2}\pm X^{-1/2}$ times a polynomial in $Z$ for $j\ge0$, by the two-term recurrence obtained by multiplying by $Z$. Apply this in each variable.

View $Q$ as an exterior $h$-vector. Contraction with $f$ kills it because $U\subseteq V$. The contraction commutes with every projector since $f$ is invariant under each inversion. Consequently every nonzero component gives a nonzero polynomial $h$-vector $C(Z)$ killed by contraction with $f$. We need no decomposability of $C$.

### The degree cost of a component

We claim that the total degree of $C$ is at least $h$. Substitute $Z_i=Y_i T$ with independent $Y_i$, working over the coefficient field $F=\overline{\mathbb Q}(Y_1,\ldots,Y_r)$. The row $f(YT)$ has entries of distinct degrees $0,\ldots,r$, since the highest homogeneous part of $f_j$ is the signed elementary symmetric polynomial of degree $j$. Hence it has no nonzero constant kernel vector over $F$.

The kernel over $F[T]$ is a direct summand since $f_0=1$. Choose a polynomial basis with independent leading vectors by [row reduction](sharp-integer-relations-on-the-coefficients-and-powers-of-a-salem-number.md#the-weight-saved-by-the-omitted-coordinates). Every basis degree is at least one. The exterior products of $h$ basis rows span the polynomial $h$-vectors killed by contraction, as is seen by adjoining the first coordinate vector to the kernel basis. These products have independent leading vectors by taking exterior powers of the leading vectors, and their degrees are at least $h$. Thus every nonzero polynomial combination has degree at least $h$. This applies to $C(YT)$, whose degree is exactly the total degree of $C$.

Let $A$ be the largest $\ell^1$ norm of an exponent in $Q$. Projection under inversion cannot increase this maximum, since it only combines sign changes. Taking the support maximum in direction $(1,\ldots,1)$ in (4) or (5) gives

~~~math
               A\ge h+|S|\quad(\mu\text{ even}),\qquad
               A\ge h+r/2\quad(\mu\text{ odd}).                      \tag{6}
~~~

Indeed the highest terms of $C(Z)$ in that direction are precisely its highest homogeneous part evaluated at the $X_i$. The displayed prefactors add their highest exponents, without cancellation.

### Averaging the absolute logs

For any target signs $\epsilon_i$ the convex hull of the orbit of $w$ contains

~~~math
                    (1-2/b)(H/r)\epsilon .
~~~

Start with a uniform Galois translate. On each block try to align all signs with the target, assigning signs arbitrarily at zero entries. If the needed set of inversions has odd size, change the choice at one uniform position. If even, change the choice at a uniform pair with probability $1/2$ and leave it unchanged otherwise. The final set is always even. In either case each coordinate misses the target with probability $1/b$ before accounting for zero entries. The absolute log at each coordinate has mean $H/r$ by transitivity. This proves the convex hull assertion. Taking the target signs of a maximizing exponent gives

~~~math
                     d(U)\ge (1-2/b)(H/r) A .                        \tag{7}
~~~

If $\mu$ is odd, (6) and $b\ge6$ give $(1-2/b)A\ge h$ since $h\le r$. If $\mu$ is even and a nonempty $S$ occurs, use $|S|\ge b$ and $b\ge2t+2$ to obtain the same conclusion from $h\le bt$.

In the remaining case the entire tuple is invariant under all individual inversions. Thus its support function is unchanged by arbitrary sign choices on each Galois translate. Align the signs exactly and average to get $d(U)\ge (H/r)A\ge hH/r$. This finishes the lower bound for the first rate. Since the $r$ rates sum to $H$, all equal $H/r$, proving (1).

## Blocks with torsion product

Assume (3). We first show that for every real vector $v$ with zero sums on the blocks,

~~~math
                 p(v)+p(-v)\ge 2h\min_i|v_i| .                       \tag{8}
~~~

By continuity and homogeneity we may assume $v$ is integral with nonzero and pairwise distinct absolute coordinates. Such rational directions are dense in the block sum-zero space since $b\ge3$. Substitute $X_i=Y_i T^{v_i}$, where the $Y_i$ satisfy (3) with one variable eliminated per block. Work over the rational function field in the independent $Y_i$. For $0\le j\le r$, the highest and lowest $T$ exponents of $f_j$ are $m_j,-m_j$, where $m_j$ is the sum of the $j$ largest absolute coordinates of $v$. Both extremes arise uniquely by taking one linear term from each of the corresponding quadratic factors. The specialization of the $Y_i$ subject to (3) therefore cannot cancel them.

Write $m=\min_i|v_i|$. There is no nonzero polynomial kernel vector for $f$ of degree less than $2m$. Indeed take the largest index $j$ with nonzero multiplier. If $j=0$ there is no relation. Otherwise the highest degree of that multiplier must be at most $2m-1-(m_j-m_{j-1})\le m-1$, while its lowest exponent must be at least $m_j-m_{j-1}\ge m$.

The substitution is injective on the rational function field, since the independent $Y_i$ remain indeterminates over the field of rational functions in $T$. Take the saturated polynomial module of the resulting rank $h$ space $U$ in the variable $T$. A row-reduced basis has every degree at least $2m$. As in the [one-variable dimension calculation](sharp-integer-relations-on-the-coefficients-and-powers-of-a-salem-number.md#the-weight-saved-by-the-omitted-coordinates), the width of its primitive Plücker tuple equals the sum of the row degrees. Removing a common factor after substitution can only decrease the width of the substituted tuple. Its original directional width therefore satisfies (8).

Now take $v$ equal to $n$ on $l$ fixed positions and $-l$ on the other $n$ positions in each block. We claim the convex hull of the Galois orbit of $w$ contains

~~~math
                        \pm\frac{H v}{2tn(b-1)} .                    \tag{9}
~~~

For any translate and any block $B$ let $H_B$ be the sum of the absolute logs there. Its logs have sum zero by (3) or directly by the torsion product. The largest $l$ entries sum to at least $lH_B/(2(b-1))$. Indeed if $k\ge l$ entries are positive take the largest $l$ of these $k\le b-1$. If $0<k<l$, the smallest $n$ entries have negative sum of magnitude at least $nH_B/(2(b-k))$. The zero block is automatic.

Move the largest $l$ entries onto the chosen positions and average within the two parts. The alternating group suffices, since it is transitive on $l$-sets and their stabilizers act transitively on each side. Mixing with the uniform block average of zero now gives exactly $H_B v|_B/(2n(b-1))$. The same construction using the smallest $l$ gives its negative. These operations are independent on the blocks. Finally average over the initial translates, using block transitivity to give each $H_B$ mean $H/t$. This proves (9).

By convexity and (8) we obtain $2d(U)\ge 2hlH/(2tn(b-1))$. Dividing by $2h$ gives (2) on each residue class, hence on all strides.

If each oriented block has at most $l$ positive logs and at most $l$ negative logs, this remains true after every Galois translate, since orientations are preserved or inverted blockwise. The largest $l$ entries then sum to $H_B/2$ and the smallest $l$ sum to $-H_B/2$. Thus (9) holds with denominator $`2t\,l\,n`$ in place of $2tn(b-1)$. This gives $d(U)/h\ge H/(2tn)$, the improved factor $b/(2n)$. For even $b$ this is $H/r$, forcing (1) since all rates sum to at most $H$.

## Why these cases suffice at strict degree records

A short argument suffices to reduce to reciprocal units here. Let $A$ be the monic minimal polynomial of a nontorsion unit, $`A^*`$ its reversal and $\epsilon=A(0)=\pm1$. Form $B$ by replacing each linear factor $T-\omega$ with $|\omega|<1$ by $1-\overline\omega T$ and retaining all other factors. Then $B$ has no zero inside the disk, $|B|=|A|$ on its boundary and $|B(0)|=M(A)$. The two functions $A/B$ and $`\epsilon A^*/B`$ have modulus one there after cancelling any boundary factors, and the same constant coefficient of magnitude $1/M(A)$. If the numerators differ, the first nonzero coefficient of their difference after division has magnitude at least $1/M(A)$ by integrality. Parseval and the triangle inequality on the nonconstant coefficients give

~~~math
                   1/M(A)\le 2\sqrt{1-1/M(A)^2}.
~~~

Thus $M(A)\ge\sqrt5/2$ in that case. Otherwise $`A=\epsilon A^*`$ and the negative sign would force $A(1)=0$, impossible. This weaker version of [Smyth's nonreciprocal bound](https://durham-repository.worktribe.com/OutputFile/1124607#page=16) already shows that a unit of sufficiently small positive log measure is reciprocal.

A strict record preserves degree under all powers by [relative norm descent](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#the-trial-unit). Its degree must grow as $H$ tends to zero by finiteness in bounded degree at bounded measure.

Apply the [independent alternating block and sign theorem](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs). It gives $t\ll(\ln(3D))^{212}$ and hence $b\ge\max(6,2t+2)$ eventually. Either the even inversions are present or the two oriented halves of each block are permuted as sets. In the latter case an oriented half containing $\beta$ has stabilizer containing the stabilizer of $\beta$. Its fixed field $F$ has degree $2t$ and lies inside $\mathbb Q(\beta)$. The product on this half is $N_{\mathbb Q(\beta)/F}\beta$ by the transitive alternating action. Grouping embeddings bounds its log measure by $H$. Since $2t<D$, the product must be torsion. Every other half is conjugate to this one, as required.

In fact case 2 has multiplicative rank exactly $r-t$ on the inverse pairs, and the entire torsion subgroup generated by the conjugates has order $M$ equal to the order of one half-product. This follows from the block-constant relation calculation and the common order of all half-products. Since the half-product belongs to $F$, we have $\varphi(M)\mid 2t$. In case 1 the rank is $r$ and the torsion subgroup is trivial.

When $t=1$ in case 2, the quadratic field of the two halves must be imaginary at sufficiently small measure by the [real quadratic gap](../../research/lehmer-mahler-measure/orientation-fields-and-signed-conjugates.md#the-orientation-field-and-its-real-quadratic-gap). Complex conjugation therefore takes the chosen half onto its inverse. Its log multiset is symmetric under negation, so the improved factor applies.

## Consequence for missing positions

For any fixed set of more than $D$ positions, the [graph for the first collision rate](which-positions-preserve-the-first-collision-and-how-the-count-changes-after-it.md#a-graph-for-the-first-rate) now works in both cases. Any $D$ positions give independent powers eventually. Choose a direction with all $2r$ weights $\pm v_i$ distinct, as in (8), using unrestricted directions in case 1. In the determinant on all conjugates the largest term is unique by strict rearrangement. Thus the determinant is a nonzero Laurent polynomial, so its specializations are eventually nonzero on each stride class.

Every relation on powers at stride $q$ is $P_q$ times an integer polynomial, and the fixed-degree norm comparison in the graph proof multiplies its size by $\exp(qH+O(1))$. The graph counts the dimension of quotient polynomials satisfying each missing coefficient equation separately in every $c_j(q)$. Outside that space some missing equation gives a nonzero relation on the coefficients of size at most twice the quotient norm. Thus exactly the graph count of successive rates equal $H$, and all further rates are at least $H+H/r$ in case 1 and $H+blH/(2n(b-1)r)$ in case 2. The statement holds on every stride class of the [general theorem](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md).

These separations scale with $H$. They give no degree-independent lower bound on $H$ itself.
