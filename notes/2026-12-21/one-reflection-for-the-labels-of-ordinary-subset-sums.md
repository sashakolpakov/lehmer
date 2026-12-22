# One reflection for the labels of ordinary subset sums

## A restriction on repetitions at the original prime width

Take an $n$-bit prime $p$ and $x$ of order at least $n$. Use the set of ordinary subset sums

```math
                Y=\sum_{0\le i\lt n}\{0,x^i\}\subseteq\mathbb F_p.
```

Call a vector $`w\in\mathbb F_p^n`$ a labeling if every two subsets giving the same sum of powers also give the same sum of labels. These are homogeneous linear equations in the $`w_i`$. Let $R$ be their solution dimension. Write $`S=\ln|Y|`$ and $`K=\ln(|Y+Y|/|Y|)`$. For sufficiently large $n$ put

```math
       D=\frac{\ln\ln n}{1000\ln\ln\ln n},\qquad
       B=\left\lceil\exp(\sqrt{\ln n})\right\rceil .
```

Minimize over the primes and multipliers the single number

```math
                   F_n=\frac Sn+\frac R D+\frac K{\sqrt n}.           \tag{1}
```

The parameters $R$ and $K$ can both be read at the same multiplier. The penalties allow us to compare different degrees without assuming a separation bound for their measures.

**Theorem.** There is an absolute $c>0$ such that if the minimum in (1) is below $c$ at sufficiently large $n$, every minimizing pair has the following properties.

1. For any nonzero labeling there is at most one exceptional index sum $s$. Except for at most $B$ pairs, every equality $`w_i=w_j`$ with $`i<j`$ has $i+j=s$. If there are more than $B$ equal pairs, **all** pairs with that index sum are equal.
2. Every nonzero labeling takes at least $\lceil n/2\rceil-B$ distinct values. At most $B$ positions carry zero.
3. For any family of more than $B$ distinct pairs $`i<j`$ with a single common index sum, imposing their label equalities leaves dimension exactly $R/2$. For two such families with different index sums the only common solution is the zero labeling.

In particular this is a positive lower bound on the minimum whenever some minimizing pair has a nonzero labeling identifying more than $B$ pairs **after removing any one index sum**. It suffices to find such a labeling at arbitrarily large $n$ to prove uniform exponential growth. This last implication follows because under failure the minimum in (1) tends to zero, as shown below. The constant $1/2$ in the distinct-value bound is attained up to rounding at every small minimum by imposing the reflection $i+j=n-1$.

There is also an [exponential lower bound at an individual prime](#a-lower-bound-at-one-prime-without-minimization) if just one nonzero labeling uses few values, under hypotheses on rank and doubling.

## What the penalties enforce

We use a fixed small absolute $c$, taken below $1/1000$ and below the rate threshold in the [lifting argument from one doubling](isolating-the-salem-case-by-two-counts-and-the-additive-rank.md#recovering-a-unit-from-one-doubling). In the range of the theorem we have $K\le\sqrt n=o(n/\ln n)$. That argument supplies a nontorsion algebraic unit $\beta$ with degree $d$ and log measure $H$, reducing to $x$ and preserving the full binary partition, with

```math
                          d\le R,\qquad H\le S/n .
```

Indeed the lifting argument bounds $d$ by the dimension for constraints from differences of sums of two binary words on each side. Those constraints include the ones used here. The rate estimate uses the [converse at small counts](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain).

We record the comparison for **any nontorsion algebraic unit** of degree $e\le D$ and log measure $h'\le c$. At every sufficiently large $n$ it has a reduction of order greater than $p^{1/3}$ at an $n$-bit prime. This is uniform by the [prime ideal count at moving degree](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width), since the log discriminant plus $e\ln e$ is $O(D\ln(2D))=o(n)$. All binary and ternary word equalities at this reduction are exactly the native ones. Indeed the log absolute norm of any nonzero difference is at most $`nh'+e\ln(2n)<\ln p`$. At this input

```math
            R=e,\qquad S=nh'+O(e\ln n),\qquad K=O(e\ln n).            \tag{2}
```

The dimension is the [integral spanning theorem (1)](a-uniform-width-for-the-rank-of-the-binary-relations.md), since $D\ln(2D)=o(\ln n)$. The count follows from the [uniform binary estimate (1)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md). For the doubling, the ternary values in the power basis fit disjoint unit cells in three times the zonotope of the powers, giving log count at most $nh'+O(e\ln n)$ by the [volume estimate (4)](recovering-the-degree-by-rounding-a-single-doubling-ratio.md#counting-the-lattice-points-with-a-relative-error).

At our minimizing input the same dimension argument gives $R=d$. More importantly, **no** nontorsion unit of degree $`e<d`$ can have log measure $h'\le H$. Otherwise (2) gives an input of score at most

```math
             H+(d-1)/D+O(D\ln n/\sqrt n)\lt H+d/D,
```

contradicting (1). Under failure of ordinary growth we have units of arbitrarily small positive log measure by the [ordinary minimum equivalence](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Applying (2) at each such fixed unit proves that the minimum tends to zero.

Write $`\alpha_1,\ldots,\alpha_d`$ for the conjugates of $\beta$. No two have a root of unity as quotient. Otherwise some positive power of $\beta$ generates a smaller field. The relative norm of $\beta$ down to that field is a nontorsion unit, since its corresponding power is the power of $\beta$ raised to the extension degree. Its log measure is at most $H$ by taking positive parts of sums of log radii over the embedding fibers. This contradicts the preceding comparison. Also $\beta$ is reciprocal by [Smyth's nonreciprocal bound (15)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7). Thus inversion defines an automorphism $\iota$ of $\mathbb Q(\beta)$ with $\iota(\beta)=\beta^{-1}$.

## Equal pairs for one rational functional

Let $f$ be a nonzero rational linear functional on $\mathbb Q(\beta)$. For all integer indices put

```math
                  v_i=f(\beta^i)=\sum_{a=1}^d c_a\alpha_a^i .
```

Here $`c_a`$ are all nonzero since $f$ is the trace pairing with a nonzero element. We bound exceptional pairs uniformly in these coefficients.

We use [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2). In a minimal vanishing subsum of at most $2d$ terms from $`v_i-v_j`$, divide through by one term. The variable tuple in the resulting linear equation belongs to a multiplicative group of rank at most two, generated by the two unit increments of $(i,j)$. There is no vanishing proper subsum, so the number of possible tuples of ratios for any specified support is at most

```math
                       J=\exp(4(12d)^{6d}).
```

The same estimate works for $`v_i-z`$ with $z$ fixed, omitting the constant term if zero. A normalized equation in only one variable has at most one solution tuple. In the one-index case any minimal subsum containing a varying term determines $i$ once the ratios are known. Indeed the base of a ratio is either a nontorsion conjugate or a quotient of two distinct conjugates. Consequently each value occurs at most $2^{d+1}J$ times.

For an equal pair, if a minimal vanishing subsum uses two terms from the same side, their ratio fixes that index, and the value bound controls the other. At most $2^{3d+2}J^2$ ordered pairs arise in this way, by choosing the support and the side. All other equalities split into two-term cancellations across the two sides. They yield a permutation $\pi$ with

```math
                       c_a\alpha_a^i=c_{\pi(a)}\alpha_{\pi(a)}^j
                                    \qquad(1\le a\le d).           \tag{3}
```

A permutation occurring just once among pairs $`i<j`$ accounts for at most one further exception. If two different pairs give the same permutation, divide their identities. This gives $`\alpha_a^u=\alpha_{\pi(a)}^v`$ for the two differences of indices $u,v$, both nonzero. Taking maxima of the absolute logarithms of the radii over all $a$ gives $`|u|=|v|`$ since the maximum is positive. If $u=v$, distinctness of the powers forces $\pi$ to be the identity, impossible for $`i<j`$. Thus $u=-v$. Reciprocity and distinctness of powers imply $`\alpha_{\pi(a)}=\alpha_a^{-1}`$ for all $a$.

This permutation is unique. If it occurs, (3) becomes $`c_{\pi(a)}=c_a\alpha_a^{i+j}`$, which fixes $s=i+j$ and yields $`v_l=v_{s-l}`$ for **all** integers $l$. Thus apart from this possible reflection there are at most

```math
                           2^{3d+2}J^2+d!
```

equal pairs. This quantity and the individual value bound are both below $B/4$ eventually. Indeed $d\le D$ gives $6d\ln(12d)\le(6/1000+o(1))\ln\ln n$.

## Returning every rank to the prime field

Let $`V_i`$ be the integral power-basis column of $\beta^i$. The space of labelings consists precisely of the values $`w_i=aV_i`$ for rows $a$ over $`\mathbb F_p`$. These are all labelings by transfer of the binary partition, and the first $d$ columns are the identity, so this accounts for the entire dimension.

Any list of the columns $`V_i`$ and differences $`V_i-V_j`$, with $`0\le i,j<n`$, has the same rank over $\mathbb Q$ and $`\mathbb F_p`$. Complete any independent sublist to a basis using initial columns. Its integer determinant is nonzero and has absolute value at most

```math
                             d!\,2^d e^{nH}\lt p .
```

To see this, apply the embedding matrix, whose absolute determinant is at least one by the discriminant. Each entry in row $a$ is bounded by $`2\max(1,|\alpha_a|)^n`$. Thus independence survives reduction. Dependence survives by the minors.

Given a nonzero labeling, take all its zero positions and all its equal pairs, and impose the corresponding homogeneous conditions on rational functionals. By rank equality there exists a nonzero such functional. The value and pair bounds over the rationals therefore apply to the specified positions and pairs. If there are more than $B$ equal pairs, every nonzero rational solution must have a reflection. Its center is the same for every solution, since deleting fewer than $B/4$ pairs in two ways leaves a common pair. Each further equality at that center is then forced over the rationals, hence also modulo $p$ by applying rank equality with the further column appended. The disjoint reflection pairs reduce the number of distinct values by at most $\lfloor n/2\rfloor$ and the other pairs by at most $B$. This proves the first two assertions.

For more than $B$ equations at a specified index sum $s$, every rational solution is invariant under the linear map $`T_s(u)=\beta^s\iota(u)`$, by the identity at all integer indices. The converse is immediate. This involution has two eigenspaces of equal dimension, since multiplication by $\beta-\beta^{-1}$ is invertible and interchanges them. The invariant functionals thus have dimension $d/2$. A functional invariant for two different sums $s,t$ is invariant under multiplication by $\beta^{s-t}$ and hence vanishes, since $\beta^{s-t}-1$ is invertible. The rank comparison proves the third assertion.

The theorem rules out many repeated labels at unrelated index sums. Whether one can force such repetitions at a minimizing pair, or otherwise bound its score away from zero, remains open.

## How many different labels are needed on a short prefix?

Here the upper length $n$ can be very large relative to $d$. We obtain a polynomial length bound as well. Work at a minimizing pair with (1) below $c$. Fix $4d\le m\le n$ and a nonzero labeling, and let $a$ be the number of distinct values, including zero if present, on its first $m$ entries. Then

```math
               \boxed{\displaystyle
         mH\ll d\big(a\ln(2d)+\ln(2m)\big).}                          \tag{4}
```

One can use the same result on any consecutive $m$ positions. In particular, for each fixed $\epsilon>0$, when $d$ is large and $m\ge d^{1+\epsilon}$,

```math
           a\gg_\epsilon\frac{m}{d}
                           \frac{(\ln\ln d)^3}{(\ln d)^4}.           \tag{5}
```

This uses the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md). In deriving (5), $\ln(2m)$ is negligible compared with $mH/d$ uniformly in this range, since $\ln(2m)/m$ is decreasing.

We prove (4) by allowing a longer recurrence in the [replacement of multiplicities](scattered-positions-and-distinct-multiplicities-in-the-hankel-rank-test.md#replacing-the-multiplicities-without-increasing-rank). In this way only one short multiple of $P$ is needed. The rank increase is by at most a factor of two.

By the rank transfer above, we have a nonzero rational functional $f$ realizing all the equalities of the given labeling on this prefix. Denote its word by $v$. Every $d$ consecutive powers are a rational basis, so $v$ is nonzero. Let $U$ be the $m$-by-$`a`$ matrix whose row at a position is the coordinate selector for the value class of that label. Then $v$ lies in the image of $U$ over the rationals.

There exists a nonzero integral polynomial $Q=P F$ of degree at most $2d-1$ with $`\ln\|Q\|_1=O(\ln(2d))`$, and $P$ can be taken to divide $Q$ with multiplicity one. For the last qualification use the strict degree bound. Indeed the lattice of the first $d$ shifts of $P$ has covolume at most $(2d)^{d/2} e^{2dH}$ by the [complementary minor bound](covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer). Minkowski in its span gives a vector of Euclidean length $O(d e^{2H})$, which suffices.

For a polynomial $R$ let $R(E)$ act on a word by convolution with the displayed coefficients, with $`(Ew)_i=w_{i+1}`$, keeping all complete windows. Solve

```math
                           Q(E) U z=0
```

over the rationals. Every row has absolute coefficient sum at most $`\|Q\|_1`$. By Cramer's rule at a maximal nonzero minor and Hadamard, the solutions are spanned by integer vectors with sup norm at most $\exp(O(a\ln(2d)))$, including the trivial zero-rank system by using coordinate vectors. One such vector supplies a word $v'=Uz$ with $F(E)v'\ne0$. Indeed this holds for $v$ since $F(\beta)\ne0$ and multiplication by it preserves a rational basis.

Write $`l=\deg Q<2d`$. The rectangular Hankel matrix of $v'$ with $l$ rows and $m-l+1$ columns has all its rows of length at most $\sqrt m\exp(O(a\ln(2d)))$. Its rational row space contains the power-basis rows of $\beta$ on those $m-l+1$ positions. To see this, the first $d$ rows of the Hankel matrix of $F(E)v'$ with that column length are combinations of the given rows, since $\deg F+d=l$. They come from a nonzero solution of $P$ whose leading $d$-square pairing is nondegenerate. Thus they span the power-basis rows. This step avoids any bound on the size of the coefficients of $F$.

Every integral column relation is therefore a multiple of $P$. If the rational rank is $r\le l$, the primitive column kernel has log covolume at least $(m-l+1-r)H$ by Jensen on the echelon residuals. Complementary minors and the row norm bound give the upper bound $O(d(a\ln(2d)+\ln(2m)))$. This proves (4) for $m\ge8d$. For smaller $m$ it follows directly from $H\le c$ and $a\ge1$. A translated prefix only changes $f$ by multiplication of its argument by a power of $\beta$.

## The length still needed for growth

The short-prefix obstruction can be tested far below the original length. Suppose uniform growth fails. Then at every minimizing pair in (1) we have $H\to0$ and $d=R\to\infty$. For any fixed $A>0$, set $m=\lceil A d\ln d\rceil$. Eventually $m\le n$. There is a nonzero labeling with at most

```math
                            d^{1/2+o(1)}                              \tag{6}
```

different values on this prefix. Indeed the [short integer recurrence estimate (5)](a-single-hankel-matrix-for-every-bounded-integer-relation.md#a-common-short-integer-word-under-failure) at length $m$ gives a nonzero integral functional with absolute values on this prefix bounded by
$O(\sqrt{m\ln(2m)}e^{mH/d})=d^{1/2+o(1)}$. Extend the functional to all $n$ positions and reduce its values modulo $p$. The first $d$ entries ensure this labeling is nonzero.

Consequently it would suffice to force more than $R^{1/2+\delta}$ values in every nonzero labeling on a prefix of length $\lceil A R\ln R\rceil$, for some fixed $A,\delta>0$ at arbitrarily large bit lengths where the minimum is small. By (5) this number of values is forced at length $\lceil R^{3/2+2\delta}\rceil$ for large $R$. Closing the difference between these lengths remains open.

## A lower bound at one prime without minimization

With $S,K,R,D,B$ as before, take **any** eligible pair at a sufficiently large bit length. Suppose

```math
            R\le D,\qquad K\le c_1 n/\ln n
```

with $`c_1`$ a sufficiently small absolute constant. If even one nonzero labeling uses fewer than $n/(5 R^3)$ distinct values, then

```math
                       \boxed{ S\ge c_2 n }                           \tag{7}
```

for an absolute $`c_2>0`$. One may also use the threshold $`n/(5R^2(1+\log_2 R))`$. No order restriction beyond the first $n$ powers being distinct is needed.

In fact if $`S<c_2 n`$, the same spacing $`L\le\min(2R^3,2R^2(1+\log_2 R))`$ works for **every** labeling. On each residue class of exponents modulo $L$, the labels either vanish identically or satisfy the first two conclusions above with the length of that progression in place of $n$ and with the original error $B$.

For the proof take $`c_1,c_2`$ sufficiently small for the lifting argument before (2), with $`c_2<1/1000`$. We again have a reciprocal nontorsion unit $\beta$ with $H\le S/n$, $d\le R$ reducing to $x$. The same integer spanning theorem gives $d=R$, and the determinant comparison for the $`V_i`$ and $`V_i-V_j`$ is unchanged. What can fail is the condition on quotients of conjugates.

Choose a positive power of $\beta$ generating a field $F$ of smallest possible degree among all positive powers. Write $e=[\mathbb Q(\beta):F]$ and $`\gamma=\mathop{\mathrm{Norm}}_{\mathbb Q(\beta)/F}(\beta)`$. If $F=\mathbb Q(\beta^j)$, then $\gamma^j=(\beta^j)^e$. Thus $\zeta=\beta^e/\gamma$ is a root of unity in $\mathbb Q(\beta)$. Its order $q$ satisfies $\varphi(q)\le d$, so

```math
              q\le 2d^2,\qquad q\le d(1+\log_2 q)
                     \le 2d(1+\log_2 d).
```

The first inequality follows by multiplying $\varphi(l^a)^2/l^a$ over the prime powers, each factor at least one except for the factor $1/2$ at $2$. The second follows by ordering the distinct prime divisors of $q$. Take $L=eq$. Then $\alpha=\beta^L=\gamma^q$ belongs to $F$, and by minimality it and every positive power of it generate $F$. It is reciprocal by restriction of inversion and no two conjugates have torsion quotient.

On a progression starting at $`i_0`$ the power columns represent $`\beta^{i_0}\alpha^l`$. Rational functionals restricted to this progression have the form $g(\alpha^l)$ for rational linear $g$ on $F$. Given a modular labeling nonzero on the progression, impose its zero positions and equal pairs on this progression only. Choose an additional column with nonzero label there. By the rank comparison, it does not belong to the rational span of the imposed columns and differences. Thus there is a rational functional satisfying the constraints and nonzero on that column, so its restriction $g$ is nonzero. The equal-pair and value bounds apply with degree $[F:\mathbb Q]\le d$.

If there are more than $B$ equal pairs, every rational solution nonzero on this progression has the same center by intersection, and those vanishing identically there satisfy every reflection. As before this forces the entire reflection on reduction. At least one progression has nonzero labels, yielding at least $\lfloor n/L\rfloor/2-B$ distinct values. This exceeds both asserted thresholds for all sufficiently large $n$, proving (7).

## A dimension bound up to a power of the prime bit length

Here we allow much larger $R$ and test several labelings together. For a positive integer $a$ let $V(a)$ denote the span over $`\mathbb F_p`$ of **all** labelings which take at most $a$ different values on the powers. The labelings may have unrelated partitions into value classes.

For all sufficiently large $n$, let

```math
                        a=\left\lfloor\frac{n}{R(\ln n)^4}\right\rfloor .
```

When $a=0$ use the zero subspace. The following statements hold.

* At every eligible input, the power vector $(1,x,\ldots,x^{n-1})$ lies outside $V(a)$.
* If $R\le n^{1/127}$ and $`K\le c_1 n/\ln n`$, then
```math
                 \boxed{\displaystyle
                  \dim V(a)>R/2\quad\Longrightarrow\quad S\ge c_2 n .}       \tag{8}
```
* Under the same hypotheses on $R,K$, even one such labeling $w$ with $\Pi(E)w\ne0$ suffices for (7), with
```math
                     \Pi(T)=\prod_{1\le i\le 2R^2}(T^i-1)^R .
```
Here $E$ is the shift and only complete windows are tested. This polynomial has degree $O(R^5)=o(n)$.

* In the second assertion, if $`S<c_2 n`$ and $\sqrt R\ln(2R)=o(\ln n)$ along a sequence, then $V(a)=0$ eventually.

First fix a labeling with at most $a$ different values and assume $a\ge1$. Impose the given equality pattern by using one variable per value class, and impose all the subset equalities on those variables. Each integer row has absolute coefficient sum at most $n$. Thus all minors have magnitude at most $`n^a<p`$, and the rational and modular ranks coincide. At a maximal nonzero minor use Cramer's rule, clearing the determinant. The resulting integer solutions with entries bounded by $n^a$ span the solution space after reduction as well, since their free coordinates form a diagonal matrix with nonzero diagonal modulo $p$. For rank zero just use unit vectors. On duplicating entries within classes, the original labeling therefore lies in the modular span of integer labelings of sup norm at most $n^a$.

If the power vector were in $V(a)$ it would be in the span modulo $p$ of at most $R$ such rows. Their Euclidean log lengths are at most $(a+1/2)\ln n$. The [row budget bound (2)](the-least-number-of-residues-with-a-budget-on-each-summand.md#a-lower-bound-using-just-the-number-of-residues) would give

```math
              R(a+1/2)\ln n\ge(n-R)\min\{(\ln2)/3,h_{3R}\},
```

where $`h_j`$ is the least positive log measure of an algebraic unit of degree at most $j$. The left side is $O(n/(\ln n)^3)$ and $R=o(n)$ since $a\ge1$. The right side exceeds this order by the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md), which gives $`h_{3R}\gg(\ln\ln n/\ln n)^3`$ for $3R\le3n$ by monotonicity. This proves the first assertion with no doubling hypothesis.

For (8) assume $`S<c_2 n`$. Lifting gives the nontorsion unit of degree $d\le R$ as in (7), with $`H\le c_2`$. Set $u=\lfloor n^{126/127}\rfloor\ge d^{126}$. At native width $u$ the [polynomial width bound (5)](the-finitely-many-cyclotomic-factors-of-a-late-rank-defect.md#polynomial-widths) gives a product $C$ of cyclotomic polynomials of total degree $l\le d$, allowing $C=1$, such that the rational span of the signed binary differences contains every fitting multiple of $PC$. This holds for all sufficiently large degrees. For the finitely many remaining minimal polynomials take $C=1$ by the integral spanning theorem. The native and modular binary partitions are identical. A nonzero maximal minor of the signed rows at width $u$ has magnitude at most $`u^{u/2}<p`$. Thus each integral row in their rational span belongs to their modular span after reduction, by clearing that minor. In particular this applies to the fitting multiples of $PC$. Padding and shifting gives all the fitting shifts at width $n$ over both fields. Therefore $R\le d+l$ as claimed.

Take any nonzero integer labeling $w$ furnished by Cramer's rule. Over the rationals $P(E)C(E)w=0$. We claim that $C(E)w=0$ already. Otherwise form the Hankel matrix of $w$ with $d+l$ rows and $n-d-l+1$ columns. Its row span contains the first $d$ shifts of the filtered word $C(E)w$ on this column length. This nonzero solution of $P$ supplies the entire power-basis row space, just as in (4). The primitive kernel covolume and the row bounds then give

```math
                  (n-2(d+l))H\le (d+l)(a+1/2)\ln n .
```

The right side is $O(n/(\ln n)^3)$ since $d+l\le2R$. This again contradicts the degree estimate. Thus every word generating $V(a)$ is annihilated by $C(E)$ modulo $p$.

Each cyclotomic factor of $C$ has order at most $2d^2$ by the totient inequality used above. Its multiplicity is at most $d$. Hence $C$ divides $\Pi$ integrally and every word in $V(a)$ is annihilated by $\Pi(E)$. This proves the single-label test.

On the other hand the solutions of $P(E)w=0$ form a $d$-dimensional subspace of the labelings over $`\mathbb F_p`$, by the power-basis representation and transfer. The reductions of $P,C$ are coprime. Indeed their resultant is a nonzero integer with absolute value at most $`2^{dl} e^{lH}<p`$, by taking the product over the roots of $C$. Hence multiplication by $C(\beta)$ on the reduced power-basis algebra is invertible. It follows that a solution of $P$ annihilated by $C(E)$ must vanish, since $n-l\ge d$. We deduce

```math
                           \dim V(a)\le R-d\le R/2 .
```

This proves (8). In fact the cited degree bound for $C$ gives $\dim V(a)\le l\ll R(\ln(2R)/\ln n)^2$, so for $R=n^{o(1)}$ even a fixed positive fraction of the dimension suffices. Finally, in the indicated smaller range the [rank theorem (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) gives $R=d$ even modulo $p$, so the same argument yields $V(a)=0$.

Under the hypotheses of (8), one labeling can therefore witness exponential growth by failing an explicit recurrence. Forcing such a witness in general remains open.

## Replacing doubling by the change in rank

There is a version using just the original binary equalities at two lengths. Write $`R_j`$ for the labeling dimension using only the first $j$ powers at the same input. Put

~~~math
      u=\left\lfloor\frac n{4\lceil\log_2 n\rceil}\right\rfloor ,
          \qquad b=R_u-R.
~~~

For sufficiently large $n$, in (7), (8) and the single-label recurrence test **delete the condition on $K$** and replace the conclusion by

~~~math
                 \boxed{\displaystyle
                   S\gg \frac n{1+\ln(1+b)} .}                 \tag{9}
~~~

The constants are absolute. In particular a bounded change in rank gives exponential growth in these tests. In their rank range $b$ is nonnegative. The same change of threshold applies to the structural conclusions under slow growth.

Here is the lifting statement behind this. Suppose $`R_u<u`$. Then $b\ge0$. There is an absolute $`c_3>0`$ such that

~~~math
                 S\lt c_3 n/(1+\ln(1+b))
~~~

implies the existence of a nontorsion unit reducing to $x$, with the identical binary partition at length $n$, degree $d\le R$ and log measure $H\le S/n$. This implication itself needs no upper bound on $R$.

Indeed let $G$ be the monic rational gcd of all the nonzero signed relations of width $u$, meaning polynomials of degree less than $u$ with coefficients in $`\{-1,0,1\}`$ vanishing at $x$ modulo $p$. They exist, and the family is closed under removing initial powers of $T$. Thus $G$ is integral with unit constant. It belongs to the rational span of the first $u$ shifts of these relations. In a Bézout expression for $G$, reduce the coefficients of all but one relation modulo that remaining relation, then solve for its new coefficient. All coefficients now have degree less than $u$, by the degree bound on the products. A nonzero maximal minor of the shifted rows in width $2u$ has absolute value at most $`u^u<p`$, by Hadamard. Clearing this minor proves $G(x)=0$ modulo $p$.

Take an irreducible factor $P$ of $G$ reducing to zero at $x$ and a root $\beta$. We have $`d=\deg P\le R_u`$ since every relation is divisible by $P$ and reduction preserves this divisibility. It cannot be cyclotomic, since an order $r\ge n$ has $`\varphi(r)\ge r/(1+\log_2 r)>u`$. With $H=\ln M(P)$,

~~~math
                      H\le\min\{d(\ln2)/2,\,(1+\ln(d+1))/2\}.
~~~

Indeed all the conjugate radii are in $[1/2,2]$ by a signed multiple with unit ends and its reversal. The unit product formula gives the first bound. For the second, let $L$ be that signed multiple with unit constant term. Jensen on the circle of radius $\rho=\sqrt{d/(d+1)}$ gives

~~~math
 H\le -d\ln\rho+\sum_{L(\alpha)=0}\ln^+(\rho/|\alpha|)
   \le -d\ln\rho +\tfrac12\ln(1/(1-\rho^2))\le(1+\ln(d+1))/2.
~~~

For the first inequality write $H$ as the total inward log loss of the roots of $P$. Each such loss is at most $-\ln\rho$ plus its contribution to the sum. The second inequality uses the mean square of $L$ on this circle, bounded by the geometric series since each coefficient has absolute value at most one.

The width-$`u`$ signed rows and all fitting shifts span dimension at least $`n-R_u`$ modulo $p$ at width $n$. In addition to the initial independent rows one can shift a row ending in degree $u-1$ to each new highest degree. Their span is killed by reduction modulo $\bar P$ in $`\mathbb F_p[T]`$, the bar denoting coefficient reduction modulo $p$. The span of all signed rows at width $n$ has dimension $n-R$, so $b\ge0$ and its image modulo $\bar P$ has dimension at most $b$.

For any signed relation $F$ of width $n-b$, the $b+1$ rows $F,TF,\ldots,T^bF$ give dependent images. Thus $\bar P$ divides $A\bar F$ for some nonzero $A$ of degree at most $b$, and

~~~math
                        \deg\gcd(\bar P,\bar F)\ge d-b.
~~~

Multiplication by $F(\beta)$ on $\mathbb Z[\beta]$ consequently has rank at most $b$ modulo $p$, since the kernel dimension after reduction is the displayed gcd degree. By Smith normal form, when $d>b$ its determinant is divisible by $p^{d-b}$. This works also for repeated factors of $\bar P$.

If $d>2b$, a nonzero determinant would have

~~~math
       (d-b)\ln p\le\ln|\mathop{\mathrm{Norm}} F(\beta)|
                    \le d\ln n+nH\le n(\ln2)(1/4+d/2).
~~~

This is impossible since $d-b\ge(d+1)/2$, $\ln p\ge(n-1)\ln2$ and $d\le u=o(n)$. Hence the binary partitions coincide through length $m=n-b$.

If $d\le2b$, put $t=1+\ln(1+b)$ and take $m=\lfloor n/(8t)\rfloor$. Now $H\le t$, so $`d\ln n+mH\le n(\ln2)/4+n/8<\ln p`$. Even one factor of $p$ suffices to force equality of the partitions through $m$.

In both cases $m\ge n/(9(1+\ln(1+b)))$. Apply the [small-count converse and (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) at that length. Since the log count is at most $S$, taking $`9c_3<1/1000`$ gives $`H\le S/m<1/1000`$. Now $`d\ln n+nH<\ln p`$ and all the length-$`n`$ equalities lift. This gives $d\le R$ and the same volume bound gives $H\le S/n$, proving the claim.

Applying this lift in place of the doubling argument proves (9) when $`R_u<u`$. In the remaining case $`R_u=u`$ the $2^u$ binary words on the prefix have distinct readings, so $S\ge u\ln2$. Since $R\le n^{1/127}$ in the tests, here $\ln(1+b)\sim\ln u\sim\ln n$ eventually. This finishes (9).

## A stronger bound when the rank drop diverges

In the same three tests, if $b\to\infty$, the conclusion of (9) improves to

~~~math
             \boxed{\displaystyle
                  S\ge (2\ln2-o(1))\,n\,\frac{\ln\ln b}{\ln b}.}       \tag{10}
~~~

Thus for any rank change one has $S\gg n\ln\ln(10+b)/\ln(2+b)$. For (10) we combine the rank argument with a second polynomial obtained from the size of the ordinary set. The key is to charge the cost of combining the two polynomials at the **sum of their degrees**.

Suppose (10) fails by a fixed positive amount in the leading coefficient. Put $s=S/n$, $L=\ln(1/s)$. We have $s\to0$ and

~~~math
                 \frac{S}{L}\le(2\ln2-\epsilon)\frac n{\ln b}
~~~

for some $\epsilon>0$, since $L\ge(1-o(1))\ln\ln b$.

First suppose $b\ge n/(\ln n)^2$. Now $\ln b\sim\ln n$. The [saturation argument (4)](a-lower-bound-without-the-doubling-condition-in-the-two-count-test.md#adjoining-the-actual-equations) applies. Its determinant bound is $`o(n)+(1+o(1))S\ln n/(2L)<\ln p`$ before any two-count hypothesis is used. It proves that the gcd of the relations with entries in $[-2,2]$ at width $n$ vanishes at $x$. An irreducible factor through $x$ has degree at most $R\le n^{1/127}$, since all binary relations are multiples. As in (9) it gives a nontorsion unit, and the binary partitions agree at width $n$. The small-count converse gives $H\le s$. This is exactly the lift used to prove the three tests, contradicting $s\to0$.

It remains to consider $`b<n/(\ln n)^2`$. Then $`R_u<u`$ since $R\le n^{1/127}$. Take $P,d,H$ from the prefix construction of (9). If $d>2b$ that proof already transfers the partition through $n-b$, giving $H=o(1)$ and then full transfer. We can therefore suppose $d\le2b$, so $d\ln n=o(n)$.

Take the largest-rank minimizing lattices at threshold $v=\ln\sqrt2+L/2$ for the words of powers, using the [cost and codimension estimate (3)](a-lower-bound-without-the-doubling-condition-in-the-two-count-test.md#the-codimension-before-adjoining-the-equations). At width $n$ the cost is $(1+o(1))S$ and the codimension is at most $(1+o(1))S/L$. By the [consecutive-width argument](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#choosing-a-width-for-each-multiplier), at some $w\in[n,2n)$ the minimizer consists of all fitting integral multiples of a monic unit polynomial $Q$ vanishing at $x$. In fact the costs stay below $`3S<\ln p`$, so there is saturation, and codimensions cannot increase by padding and shifting. A pair of consecutive equal codimensions occurs in this range. Thus

~~~math
      j=\deg Q\le(1+o(1)) S/L,\qquad
      V_w(Q)\le 3S,\qquad (w-j)\ln M(Q)\le V_w(Q),
~~~

where $`V_k`$ denotes the log covolume of the fitting multiples at width $k$. In particular $\ln M(Q)=o(1)$.

If $P$ divides $Q$ then $H=o(1)$ and, since $d\ln n=o(n)$, the norm test again gives full transfer. Suppose instead that they are coprime. Put $k=d+j=o(n)$. At width $k$ the lattices of multiples of $P$ and $Q$ have complementary dimensions and disjoint rational spans except at zero. Their sum is contained in the kernel of reading modulo $p$, of index $p$. Projection onto the orthogonal complement of the first span can only decrease the volume of the second basis. Consequently

~~~math
        \ln p\le V_k(P)+V_k(Q)
            \le \tfrac12 d\ln k+kH+V_w(Q).
~~~

Here $`V_k(Q)\le V_w(Q)`$ by adjoining the remaining monic shifts with successive orthogonal lengths at least one. For $P$ we used the [complementary minor bound (4)](recovering-the-degree-by-rounding-a-single-doubling-ratio.md#counting-the-lattice-points-with-a-relative-error), specifically the estimate on the Euclidean volume of the shifts in its proof.

By the inner-circle estimate in (9), $H\le(\ln b)/2+O(1)$. Since $d\ln n=o(n)$ and $S=o(n)$, we get

~~~math
          \ln p\le o(n)+\frac{j\ln b}{2}
                 \le(\ln2-\epsilon/2+o(1))n .
~~~

This contradicts the bit length. This proves (10). It still allows a rate tending to zero when the drop is unbounded.

## A test with no labeling witness

Assume just $R\le n^{1/127}$. There is an absolute $`C_0`$ such that **the rank change alone** gives (9) and (10) whenever

~~~math
                     b>C_0 R\left(\frac{\ln(2R)}{\ln n}\right)^2 .      \tag{11}
~~~

No bound on $K$ or condition on individual labelings is needed. For instance, if $\sqrt R\ln(2R)=o(\ln n)$, any fixed positive drop gives exponential growth. In particular this applies at $b=1$.

Indeed, below the threshold in the proof of (9), or on a contradicting sequence in (10), the argument gave a full lift with degree $d\le R$ and $`H\le S/n<1/1000`$ before using the labeling witness. For (9), if $`R_u=u`$ the desired bound already holds. Now apply the polynomial width theorem used in (8) at $u\ge n^{126/127}\ge d^{126}$ for all sufficiently large $n$. The rank transfer by $`u^{u/2}<p`$ gives

~~~math
        R_u\le d+O\left(d\left(\frac{\ln(2d)}{\ln u}\right)^2\right).
~~~

At bounded degrees the integral spanning theorem gives $`R_u=d`$. Since $R\ge d$, this contradicts (11) for $`C_0`$ large enough.

In the opposite case $b=0$ with $`R_u<u`$, the argument with $d>2b$ gave exact transfer at length $n$ without any hypothesis on the size of $S$. The [first subsequent rank drop](the-first-drop-of-binary-rank-in-one-prime-cycle.md) then measures the growth rate in the small-count range.
