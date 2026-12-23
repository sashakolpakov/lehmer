# Simultaneous height bounds for modular dilates at the original bit length

## One field for every small dilate

Let $p>2^{n-1}$ be prime, in particular any $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Put

~~~math
 \begin{aligned}
     A&=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad
          s=S/n,\quad \ell=\ln(1/s),
     \\ g(y)&=\ln|A+yA|-S\qquad (y\in\mathbb F_p^\times),\qquad
          Z=S-g(x^n).
 \end{aligned}
~~~

We use any such input with $s$ sufficiently small. In particular we do not assume smallness of $g(1)\ln n/S$ as in the [earlier bound for every dilate](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle). Set $E=C Z/\ell$ for a sufficiently large absolute constant $C$.

An [earlier simultaneous estimate](../2026-12-19/the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#the-height-bound) bounds individual heights from large intersections with error $O(Z\ln(2+\ell)/\ell)$. Here the error is $O(Z/\ell)$, we compare the full support before and after reduction and the proof gives the finer error in (5). All arguments below only use a lower bound on the bit length, as in the [scalar comparison](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients).

**Theorem.** Form the full set of multipliers

~~~math
               Y=\{y\in\mathbb F_p^\times:g(y)+E\lt S\}.                 \tag{1}
~~~

There is a single nontorsion algebraic unit $\alpha$, with a reduction $\alpha\mapsto x$ modulo $p$, and there are elements $`\beta_y\in K^\times`$, $K=\mathbb Q(\alpha)$, reducing to $y$ at this same place, with

~~~math
  \boxed{\begin{aligned}
        H_K(\alpha)&\le s,\qquad [K:\mathbb Q]\ll s^{1/3} Z/\ell,
        \\ H_K(\beta_y)&\le g(y)+E\qquad(y\in Y).
  \end{aligned}}                                                       \tag{2}
~~~

Here $`H_K`$ is the absolute logarithmic height multiplied by the field degree. Equivalently it is log Mahler measure with the multiplicities of the embeddings of $K$, including the leading coefficient in primitive integral normalization. The reductions of the $`\beta_y`$ are quotients of values of integer polynomials at $x$ with nonzero denominators.

With $\mathcal A$ the same binary word at $\alpha$, simultaneously for all $y\in Y$,

~~~math
 \boxed{\begin{aligned}
       0&\le\ln|\mathcal A+\beta_y\mathcal A|-\ln|A+yA|\le E,
       \\ 0&\le\ln|\mathcal A|-S\le g(y)-H_K(\beta_y)+E .
 \end{aligned}}                                                       \tag{3}
~~~

The unit can be selected from $x$ and its scalar relations **before testing any $y$**. Every multiplier either gives at least $\exp(2S-E)$ distinct outputs or has the displayed lift. The same field works regardless of the size of $Y$. We compare log cardinalities, allowing extra collisions on reduction. We also have $`\ln|\mathcal A|\le S+E`$ independently of $y$.

The key is a simultaneous rank drop modulo $p$ in a [minimal family with no common marked factor](#a-single-factor-chosen-before-testing-the-dilates). We apply this to [equations among the multipliers](#lifting-equations-among-the-multipliers) and [fractional powers](#fractional-powers-and-the-whole-power-range).

## The comparison in a number field

First work with any nontorsion unit $\alpha$ of minimal polynomial $P$ in characteristic zero. Use $A,S,s,Z$ as above at $\alpha$, and $K=\mathbb Q(\alpha)$. For every $\beta\in K^\times$ we have

~~~math
  \boxed{\displaystyle
     \ln|A+\beta A|-S\ge
           \min\{S,H_K(\beta)\}-O\big(k+s^{1/48}X\big),}               \tag{4}
~~~

where $k$ and $X$ are the [ordinary codimension and excess (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). In particular the error is $O(Z/\ell)$, and at an ordinary minimum over nontorsion units it is $O(s^\rho Z)$ for some absolute $\rho>0$ by the [rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). This extends the [bound for power dilates (12)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#a-bound-at-every-separation-without-minimizing-over-units).

Here is the linear relation used both for (4) and for the prime theorem. In characteristic zero take the pair kernel $f(\alpha)+\beta g(\alpha)=0$. At the prime use $f(x)+yg(x)=0$. At each width $v$ take the greatest-rank optimizer $`R_v`$ in the pair kernel for the [weighted cost](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) at $u=\ln\sqrt 2$. For a rational row space $U$ use $h(U)$ for the log absolute maximal minor sum of a lattice basis of its integer points. For a monic polynomial $B$ with unit constant term and degree at most $m$ use $`V_B`$ for its space of recurrence sequences in $m$ positions.

For the algebraic pair the [pair cost comparison (4)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-cost-of-the-pair-kernel) works unchanged. Its input kernel for $P(T^2)$ is contained in the pair kernel for every $\beta$. For the modular pair use the [weighted cost (1)–(3)](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate). In either case choose $n\le m\le n+2k$ with equal pair codimensions at $m,m+1$. Use $k$ from the corresponding scalar optimization. Put $`W=R_m^\perp`$. We have

~~~math
 \begin{aligned}
       \dim W&\le 2k,\qquad
       h(W)\le S+g+O(\varepsilon),
       \\ \varepsilon&=k+s^{1/48}X\ll Z/\ell\quad\text{in either setting},
 \end{aligned}                                                        \tag{5}
~~~

where $g$ is the relevant log gain. Indeed padding from $n$ to $m$ costs $O(k)$, and the weighted cost differs from $h(W)$ by $O(k)$ via saturation, complementary minors and [comparison (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant).

In the modular setting $k,X$ are those of the [modular scalar optimizer](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate). The finer error is explicit in the [proof of (1)](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images). Thus the theorem and its consequences also hold with $E=C \varepsilon$ throughout, including the definition of $Y$. The assertions with the larger error follow simply by restricting $Y$.

By the [invariant space argument](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces), **before** using any reversal symmetry, the two projections of $W$ have the form $`V_{A_1},V_{A_2}`$, and the two single-coordinate subspaces have the form $`V_{C_1},V_{C_2}`$. Here $`C_i\mid A_i\mid G`$, where $G$ is the monic polynomial gcd of the scalar ordinary optimizer at $n$, with $\deg G\le k$. In detail the two simultaneous translates of $`R_m`$ lie in $`R_{m+1}`$, since multiplying both channels by the variable preserves the relation. Each endpoint has rank two by the scalar copies. Thus the two restrictions of $`R_{m+1}^\perp`$ are isomorphisms onto $W$. Sliding the windows gives bi-infinite pairs, killed on each channel by $G$ since all translates of the original scalar optimizer at $n$ occur. Taking the minimal annihilating polynomial of the initial coordinate on each projection and pure subspace gives the stated spaces. In particular $W$ is rational and invariant under the simultaneous shift. We do not require $`A_1=A_2`$ or $`C_1=C_2`$.

In characteristic zero $W$ contains the graph on $`V_P`$ of multiplication by $\beta$, in the notation of the [iteration theorem (1)](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space). Indeed the scalar sequence of a rational linear functional applied to the powers of $\alpha$ runs over the rational points of $`V_P`$. Applying the functional to the two channels with multipliers $1,\beta$ gives the desired graph, and we can extend scalars to the reals.

Any recurrence subspace here with polynomial divisible by $P$ has height at least $S-O(k)$. Its height is the log volume of the remainder zonotope, whose double contains a disjoint translated unit cell for each different remainder of a binary word on the first $n$ positions. Those remainders distinguish at least $e^S$ values since $P$ divides the polynomial. The cost of doubling is at most $k\ln 2$. If either $`C_i`$ contains $P$, projection onto the opposite coordinate and the [height bound for the kernel and image (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels) give $h(W)\ge2S-O(k)$. Otherwise put $`D=\mathop{\mathrm{lcm}}(A_1,A_2)`$ and use the iteration theorem to get $`h(W)\ge h(V_D)+H_K(\beta)-O(k)`$. Now (5) proves (4).

## Finding a common marked factor

Return to the prime, using the modular version of (5). Call a monic irreducible factor of $G$ marked when it vanishes at $x$ modulo $p$. The [modular degree estimate (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) shows that each marked factor is the minimal polynomial of a nontorsion unit and satisfies the degree bound in (2). Its log measure is at most $`H_G<s`$.

For any divisor $B$ of $G$ with $B(x)=0$, and at any width $m\ge n$, we have $`h(V_B)\ge S-k\ln2`$ by the same unit cell argument. Indeed the integer remainder modulo $B$ determines the modular value at $x$. Both $`A_i`$ vanish at $x$. To see this, the coefficient vector of $`A_i`$ placed in the corresponding block is perpendicular to $W$, and it fits since $`\deg A_i\le k<n`$. Saturation gives an actual row of $`R_m`$. The multiplier on either block is nonzero.

If $`C_i(x)=0`$ for either $i$, the pure space on this side and the projection to the other give $h(W)\ge2S-2k\ln2$. By (5) this is impossible when $`g(y)+E<S`$ with the constant in $E$ sufficiently large. Thus **neither pure polynomial has a marked factor**. Write $`D_y=\mathop{\mathrm{lcm}}(A_1,A_2)`$, retaining dependence on $y$. It divides $G$ and vanishes at $x$.

### Reading every marked component of this relation

Let $P$ be any marked factor of $`D_y`$. The $P$-primary component of $W$ projects onto the corresponding part of each $`V_{A_i}`$, by polynomial projections in the shift. It has no nonzero pure space. Thus it is the graph of an isomorphism, and the exponents of $P$ in $`A_1,A_2`$ are equal to the same $`a_P\ge1`$. On $`V_P`$ the map commutes with the shift, so equals $`M_{\beta_{y,P}}`$ for a nonzero element of $`K_P=\mathbb Q[T]/(P)`$. Indeed the shift is cyclic with minimal polynomial $P$, so every rational endomorphism commuting with it is a rational polynomial in the shift.

For $`\alpha_P=T\bmod P`$ and every $`(f,g_0)\in R_m`$ we therefore have

~~~math
                   f(\alpha_P)+\beta_{y,P} g_0(\alpha_P)=0.            \tag{6}
~~~

This follows by testing against the graph on $`V_P`$. There is a row with $`g_0(x)\ne0`$. Otherwise both entries of every row would vanish at $x$. Then $`R_m`$ would lie in the direct sum of the two modular scalar kernels. Its cost would be at least twice the scalar minimum at $m$. For clarity, the weighted minimum on a direct sum equals the sum of the minima. Its unique greatest-rank optimizer is invariant under negation of the first block by sign invariance, so its rational span is split. Within the product kernel it is saturated and hence is the direct sum of its two intersections. The weighted cost is additive there. Also the scalar minimum at $m$ is at least $S-O(\varepsilon)$ since its optimizer lies in the scalar modular kernel and has codimension at most $k$. More explicitly, projecting the cube onto the orthogonal complement of this saturated optimizer gives normalized volume at least $e^S/2^k$. The projected lattice has a fundamental region inside the projected centered cube by rounding the ambient coordinates and resolving overlaps measurably. Translate the region by the projections of one word per distinct modular value, adjusting the center of the word cube by a common translation. These sets are disjoint up to null sets, by saturation, and fit in twice the projected centered cube. This proves the lower bound by the weighted comparison. Twice this cost contradicts $`g(y)+E<S`$ and the pair cost estimate. Thus (6) represents $`\beta_{y,P}`$ by the ratio $`-f(\alpha_P)/g_0(\alpha_P)`$ with denominator nonzero at $x$ and with reduction $y$.

Put

~~~math
        L_y=\sum_{\substack{P\mid D_y\\P\ \mathrm{marked}}}
                                a_P H_{K_P}(\beta_{y,P}),
~~~

summing over distinct marked irreducibles. Then, at width $m$,

~~~math
      \boxed{\displaystyle
           h(V_{D_y})+L_y\le S+g(y)+O(\varepsilon).}                            \tag{7}
~~~

For one marked factor of multiplicity one this follows from [iteration (1)](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space). To see why the contributions add, in the [graph argument (5)–(7)](heights-under-iteration-of-a-linear-relation.md#the-graph-of-a-power-on-the-marked-recurrence) restrict the iterated relation to both copies of $`V_B`$ with $`B=\prod_{P\mid D_y,\ P\ \mathrm{marked}}P^{a_P}`$. On these primary spaces the relation is a graph. Its map preserves the filtration by $`V_{P^i}`$ and acts on each successive quotient by $`\beta_{y,P}`$, via the identification induced by $P(T)^{i-1}$ with $`V_P`$. Its characteristic polynomial thus contains all the corresponding conjugates with the indicated multiplicities. The positive leading coefficient in primitive normalization is the product of their leading coefficients with those same multiplicities, by Gauss's lemma. The determinant proof there applies to this full characteristic polynomial, since it uses only its primitivity and its roots with multiplicity. It gives at least $`j L_y`$ for the graph height at iteration $j$. The term for the two fixed copies of $`V_B`$ disappears on division by $j$. The middle space for composition is still $`V_{D_y}`$. This proves (7) by (5).

The first line of (3) also holds for every one of the marked components. In fact (6) shows that words giving distinct pair outputs over $`K_P`$ have distinct images in the projection normalized by $W$. Apply the projected-cube covering argument above to $W$ and $`R_m`$, putting the two words in the first $n$ sites of their respective blocks. Their log count is at most $h(W)+2k\ln2$. Reduction supplies the lower bound. The log count of the single word at $`\alpha_P`$ is at most $`h(V_{D_y})+k\ln2`$, again by the unit cell argument, since $`P\mid D_y`$. This proves the second line of (3) with $`L_y`$ in place of the height of the individual lift. In particular $`L_y\le g(y)+O(\varepsilon)`$.

## A single factor chosen before testing the dilates

All heights in this section are at the original width $n$. Form the family

~~~math
        \mathcal B=\{B:B\mid G,\ B\ \text{monic},
                \ B(x)=0\bmod p,\quad h(V_B)+k\ln3<\tfrac12\ln p\}.      \tag{8}
~~~

It contains $G$ for $s$ sufficiently small. Indeed the [ordinary estimate (5)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) bounds the shift excess through $n$ by $O(X)$, so the [recurrence zonotope upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives $`h(V_G)=O(S)`$. It also contains every $`D_y`$ from (7), because shortening the width to $n$ drops generators of the remainder zonotope and hence does not increase volume. All degrees are at most $k$.

**Claim.** The gcd of the whole family vanishes at $x$ modulo $p$.

Suppose otherwise. Choose an inclusion-minimal failing subfamily $`B_1,\ldots,B_t`$ and put $`Q=\gcd(B_1,\ldots,B_t)`$. We have $t\ge2$. For every $i$ there is a marked irreducible $`P_i`$ dividing all $`B_j`$ with $j\ne i$ and missing from $`B_i`$. Indeed the gcd after omitting $`B_i`$ vanishes at $x$ and $Q$ does not. The factors $`P_i`$ are distinct and coprime to $Q$ over the rationals. Thus for every $j$,

~~~math
                Q\prod_{i\ne j}P_i\mid B_j,\qquad
                   \overline Q(T)(T-x)^{t-1}\mid\overline B_j(T).
~~~

The bar denotes reduction modulo $p$. Multiplicity here is essential. There are $t-1$ independent additional initial values, even if all the reduced factors have the same root.

Use the integral map on $`\bigoplus_{i=1}^t V_{B_i}`$ given by

~~~math
          (v_1,\ldots,v_t)\longmapsto
                    (v_1-v_2,\ldots,v_{t-1}-v_t).
~~~

Over the rationals the kernel is the diagonal copy of $`V_Q`$. Indeed all the sequences extend inside the same recurrence $G$, so their common recurrence is given by the polynomial gcd. Over $`\mathbb F_p`$ the kernel contains the diagonal space of the recurrence $\overline Q(T)(T-x)^{t-1}$. Its dimension is $\deg Q+t-1$, since the monic recurrence fits and has arbitrary initial values. The integer initial-value bases reduce to bases of the corresponding spaces. Thus the rank of this integral map on the input lattice drops by at least $t-1$ modulo $p$. By Smith normal form its image has index at least $p^{t-1}$ in its saturation.

Every column of the ambient difference map has absolute sum at most two. Retaining the image index in the [height estimate (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels) and using nonnegativity of the kernel and image heights gives

~~~math
       (t-1)\ln p\le\sum_{i=1}^t \big(h(V_{B_i})+k\ln3\big)
                        <\tfrac t2\ln p .                              \tag{9}
~~~

This contradicts $t\ge2$ and proves the claim.

Choose any marked irreducible factor $P$ of this common gcd and take $\alpha=T\bmod P$. In particular $P$ divides all $`D_y`$ in (7), proving (2)–(3) after taking $C$ sufficiently large. Evaluation on $\mathbb Z[\alpha]$ at $x$ extends to reduction at a prime ideal over its kernel in the ring of integers. The residue field there can be larger than $`\mathbb F_p`$, but (6) reduces to the required value in $`\mathbb F_p`$ at every such extension.

For the single count apply the weighted estimate at price $u$ in the scalar modular kernel. At some width $w\in[n,n+k]$ with equal consecutive scalar codimension, its saturated optimizer is all fitting multiples of $`F_w`$. This follows from the [same window argument](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces) on one channel. Indeed the restrictions are isomorphisms, the annihilator of the initial entry divides the gcd, and the whole space of multiples lies in the orthogonal complement of the recurrence space. Conversely the optimizer rows are multiples of the gcd. Thus the two perpendicular spaces agree, and saturation gives the lattice assertion. Its cost is at most $S+O(\varepsilon)$ by padding and [scalar comparison (1)](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate). Hence $`h(V_{F_w})\le S+O(\varepsilon)`$ at width $n$. Since $`F_w`$ vanishes at $x$ by the same modular lemma, it belongs to (8). The unit cell argument at this divisor gives $`\ln|\mathcal A|\le S+O(\varepsilon)`$ as claimed.

## Lifting equations among the multipliers

Set $d=[K:\mathbb Q]$. For an integer polynomial $Q$ in variables for $x$ and any finite list of distinct $y\in Y$, let $`\|Q\|_1`$ be its coefficient one-norm. If $Q\ne0$ and

~~~math
      d\ln\|Q\|_1+s\deg_x Q+\sum_{y\in Y}(g(y)+E)\deg_y Q<\ln p,       \tag{10}
~~~

then $Q$ vanishes at the given finite-field inputs **if and only if** it vanishes at the lifts in (2). Indeed the left side bounds the field height of a nonzero evaluation by taking maxima with one at every place and using the coefficient one-norm only at the archimedean places. A nonzero element integral at the selected prime and reducing to zero has height at least $\ln p$ by the product formula applied to its inverse. In particular every addition and multiplication identity among elements of $Y$ holds on their lifts, since $S=o(\ln p)$ as $s\to0$ and $d\ll S/\ell$. More generally all equalities between two sums, or between two products, of at most $\lfloor c/s\rfloor$ terms each lift exactly for a sufficiently small absolute $c>0$. For the sum use $d\ln(2c/s)=O(S)$ and for both use total degree at most $2c/s$ after adding the individual degree bounds for the two sides.

There is a useful converse for a prescribed $\beta\in K^\times$ with nonzero reduction $y$. If

~~~math
                        H_K(\beta)+S+d\ln2<\ln p,                     \tag{11}
~~~

then

~~~math
 \boxed{\begin{aligned}
      g(y)&\ge\min(S,H_K(\beta))-E,
      \\ 0&\le\ln|\mathcal A+\beta\mathcal A|-\ln|A+yA|\le3E .
 \end{aligned}}                                                       \tag{12}
~~~

For $y\in Y$ we must have $`\beta=\beta_y`$, since otherwise the nonzero difference has height at most $`H_K(\beta)+H_K(\beta_y)+d\ln2<\ln p`$ and reduces to zero. For $y\notin Y$, the lower bound on the modular log count is $2S-E$ while the upstairs log count is at most $2(S+E)$. This proves (12). The same uniqueness argument shows the lifts in (2) are independent of the choices of rows once the field and reduction are fixed.

## Fractional powers and the whole power range

Taking $\beta=\alpha^q$ in (12) gives, for all integers $q$ with $`|q|H_K(\alpha)+S+d\ln2<\ln p`$,

~~~math
        \ln|A+x^q A|\ge S+\min(S,|q|H_K(\alpha))-E .                  \tag{13}
~~~

There is no $d\ln n$ cost in this range. In particular the pair count is within $E$ of the largest possible log count $2S$ from $`|q|H_K(\alpha)=S`$ up to the limit in (11). This allows additional collisions on reduction.

For coprime integers $a,t$ with $t\ge1$ and $y^t=x^a$, suppose

~~~math
                tS+|a|s+d\ln2<\ln p .
~~~

If $y\in Y$ then $`\beta_y^t=\alpha^a`$ by the same height test, clearing negative powers if needed. Integers $u,v$ with $ut+va=1$ give $`\gamma=\alpha^u\beta_y^v`$ with $\gamma^t=\alpha$ and $`\gamma^a=\beta_y`$. Since $\alpha$ is a nontorsion unit, so is $\gamma$, and $\mathbb Q(\gamma)=K$. Write $`h_n`$ for the least positive log measure of a nontorsion unit through degree $n$. Then

~~~math
               s\ge H_K(\alpha)=t H_K(\gamma)\ge t h_n,\qquad
                        g(y)+E\ge |a| h_n .
~~~

Consequently whenever $`t h_n>s`$ every such fractional power satisfies $`|A+yA|\ge |A|^2 e^{-E}`$. All these tests apply to the same input at the original bit length.

The field comparison does not supply an absolute lower bound on $s$. It gives a simultaneous obstruction for all directions in which two copies of a slow binary sumset could have substantially fewer than $`|A|^2`$ distinct sums.
