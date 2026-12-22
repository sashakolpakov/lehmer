# The integral lattice and binary sums of one complementary fiber

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)\le1/1000$ and assume that all its positive powers generate $\mathbb Q(\beta)$. This includes [strict degree records](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums) of sufficiently small log measure. Write $P$ for its minimal polynomial and put

~~~math
    R=(X-1)P,\qquad
    \tau=\mathop{\mathrm{ord}}\big(X\bmod (X-1)\overline R\big)
                               \quad\text{over }\mathbb F_2 .
~~~

Use all sufficiently large $n$ divisible by $\tau$. Define a subset of the binary cube by

~~~math
    \mathcal A_n=\left\{a\in\{0,1\}^n:
                     R\mid\sum_{i=0}^{n-1}(2a_i-1)X^i\right\}.
~~~

Thus a single fiber is used. It consists of the subsets having half the size and half the sum of the entire list. Binary vectors are identified with polynomials. Let $q$ be the largest power of two such that $qH\le1/80$, so $q\ge8$ and $`1/q<160H`$. All constants and starting lengths may depend on $\beta$.

## Statements

**Integral differences.** One can delete any set of at most $2^{n-n/q-C}$ members of $`\mathcal A_n`$, for some constant $C$, and the remaining set $\mathcal B$ still satisfies

~~~math
       \boxed{\displaystyle
        \langle b-b':b,b'\in\mathcal B\rangle_{\mathbb Z}
            =\{R V:V\in\mathbb Z[X],\ \deg(RV)\lt n\}.}                 \tag{1}
~~~

The earlier [lattice theorem](../2026-12-21/the-integral-lattice-of-binary-differences-at-a-fixed-unit.md) used differences from all fibers. Equation (1) also retains the count coordinate.

For any abelian group and labels $`u_0,\ldots,u_{n-1}`$ the sum $`\sum_i a_i u_i`$ is constant on $\mathcal B$ exactly when

~~~math
                 \sum_{j=0}^{\deg R}R_j u_{i+j}=0
                         \qquad(0\le i\lt n-\deg R).                   \tag{2}
~~~

Here $`R_j`$ are the coefficients of $R$. In particular this holds simultaneously over every finite coefficient ring, with no restriction on its characteristic or size. If any equation fails, every proposed constant misses more than $2^{n-n/q-C}$ members of the original fiber. The affine span modulo any integer $m\ge2$ is exactly the translate of the multiples of $R$ modulo $m$ through any member, by monic division.

**Addition modulo two.** For a constant $B$ write $I=[B,n-B)\cap\mathbb Z$. Every binary $w$ supported in $I$ and divisible by $\overline R$ over $`\mathbb F_2`$ satisfies

~~~math
  \boxed{\displaystyle
    \#\{(a_1,a_2,a_3,a_4)\in\mathcal A_n^4:
                 a_1+a_2+a_3+a_4=w\bmod2\}
                         \ge 2^{3n-8n/q-O_\beta(1)}.}                \tag{3}
~~~

Divisibility is necessary even without the end condition. There is also a three-word result with no congruence condition on $I$, given below.

## A version of the signing construction

Use the pairs $`v_i=(\beta^i,1)`$ for integer indices and the group

~~~math
        G=\sum_i\mathbb Z v_i,\qquad
        G_{a,s}=\sum_{i\equiv a\bmod s}\mathbb Z v_i .
~~~

Each $`G_{a,s}`$ has finite index in $G$ by the field assumption and the description of $G$ in [the signing theorem](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#reserving-a-small-fraction-of-the-positions). A mask $K$ is compatible if $`\sum_{i\in K}v_i\in2G`$, equivalently $\overline R$ divides its indicator polynomial. The whole interval is compatible by the choice of $n$.

We spell out the flexibility needed from the [proof by reserving progressions](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#reserving-a-small-fraction-of-the-positions). Fix a residue $a\bmod q$ and a center $c\equiv a\bmod q$ in the middle third. For a compatible mask $K$ reserve its available sites in this residue. Available means present and without prescribed signs. There are constants $D,\delta>0$ and finite sets of sites $U,J$ relative to the center, with $U$ even and $J$ odd, such that the following hypotheses suffice.

* In the reserved residue the unavailable positions are at mutual distance at least $D$. In the end strips of length $D$ membership in $K$ is constant on each residue modulo $q$ separately at each end, with the reserved residue present. No signs are prescribed there.
* The translates $c+U,c+J$ are available. The even set $U$ may be chosen with any required fixed minimum spacing.
* On the set $F$ of prescribed sites the specified signs have total charge and sums at all unit-circle conjugates bounded in modulus by $\delta n$.

Under these hypotheses the number of balanced signings of $K$ extending the prescriptions is at least

~~~math
                       2^{|K|-|F|-n/q-O_\beta(1)}.                    \tag{4}
~~~

Indeed the approximation in [box (5)](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#reserving-a-small-fraction-of-the-positions) uses just the available part of the single reserved progression, as the field degree does not drop. Its constants and required separation are chosen first. Use $U,J$ from the [finite correction](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-fixed-finite-correction). In choosing $U$ the even generators recur periodically in $`G/G_{1,2}`$, so successive representatives can be placed as far apart as required. Then choose $J$ for the resulting finite list of errors. The required separation in the reserved progression is independent of these choices.

Set the baseline signs on $c+J$. At each end and each other residue present there use the zero-input rounding on a fixed number of sites as in the [counting step](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#counting-the-choices-outside-the-reserved-set). If a residue is absent there, its contribution at that end already has a geometrically small normalized bound. The contributions from all later positions at that end have the same geometric bound, independently of their availability or signs. This fixes how large to take $D$, independently of $U,J$. We may also require $U$ to have spacing greater than $D$.

Choose all remaining free signs outside the reserved progression fairly. The random contributions to the count and neutral coordinates have second moments at most $n$ each. The fixed ones cost $`\delta n+O_\beta(1)`$, so for $\delta$ small at least half the choices lie within the allowances for the approximation step. Round on the reserved sites and correct exactly on $c+U,c+J$. Only boundedly many distinct choices can coalesce in this last step. This proves (4).

## Generating the integral relations in the interior

A finitely supported signed relation is a vector $w$ with entries $0,\pm1$ and $`\sum_i w_i v_i=0`$. Call a relation usable if on **some** residue modulo $q$ its support has mutual distances at least $D$. The support can miss that residue altogether.

The integral relations on all integer sites are generated by usable signed relations. We prove this claim first. For $s=2,4$ the binary sums on class $a\bmod s$ contain a translate of every finite subset of $`G_{a,s}`$. Indeed the exact centered box at $\beta^s$ applies since $sH\le1/250$. Here we use the [neutral theorem](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) and the [hyperbolic theorem with the larger range](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box). After centering a long interval all the allowed radii grow, so a lattice point within bounded distance of the midpoint and its finitely many translates are attained. In particular any element of $`G_{a,s}`$ is a signed sum there by subtraction.

First take an integral relation on one class $a\bmod4$, writing it as a sequence of signed steps with repetitions. Let $`x_j`$ be its successive partial sums in $G$, from zero back to zero. For each $j$ choose a binary sum $`y_j`$ on the same class avoiding all step sites with

~~~math
                        x_j-y_j\in G_{a+2,4}.
~~~

This follows by repetition in the finite quotient by $`G_{a+2,4}`$, since shifting by four preserves that subgroup. On the other class $a+2\bmod4$ one translate of all the $`x_j-y_j`$ is attained by binary sums. Adding back $`y_j`$ gives binary representatives $`b_j`$ of $`t+x_j`$ for one $t$, avoiding all step sites. Use the same representative at both ends. If the $`j`$th step is $`\epsilon v_i`$, then $`b_j-b_{j-1}-\epsilon e_i`$ is signed and supported on a single parity, hence usable. Summing gives the original relation up to sign.

Now an integral relation on a parity splits between two classes modulo four with opposite values. Represent the common value by signed sums on each of those classes and subtract the representatives. This is a usable signed relation. Subtracting it from the integral relation reduces to the preceding case on each class separately.

Finally split between the two parities with opposite values $z,-z$. Represent $z$ on the odd sites by a signed sum. On the even sites first represent its class modulo $`G_{2,4}`$ by a binary sum on the class $0\bmod4$ with gaps at least $D$, possible by the same finite quotient argument. Represent the remaining value by a signed sum on $2\bmod4$. The difference of the even and odd representatives is usable on $0\bmod q$ because $4\mid q$. Subtraction leaves a separate relation on each parity. This proves the claim.

Apply the claim just once to $R$ to get a fixed finite integral decomposition. When a translate of a member $w$ of the decomposition lies far enough from both ends, prescribe its signs on its support, on the full mask. Use (4) with its witnessing residue and choose the center to avoid this fixed translated support on $c+U,c+J$. The count and neutral contributions of the prescriptions are bounded. This gives at least $`2^{n-n/q-O_\beta(1)}`$ words $`a\in\mathcal A_n`$ for which flipping precisely that support gives $`a'\in\mathcal A_n`$ with $a-a'=w$ in translated coordinates. The pairs are disjoint for fixed nonzero $w$ since the two prescribed sign patterns are opposite.

It follows that all shifts $X^iR$ with $i$ and $n-1-i-\deg R$ larger than a fixed constant are in the span in (1), even after the stated deletion for large enough $C$.

## Two choices at a specified early site

We need a pair of complementary-fiber words agreeing before any fixed position $j$ and differing at $j$. The corresponding assertion from the other end follows by the same argument for $\beta^{-1}$ and reversal. We give the detail since prescribing a whole prefix by (4) is not justified.

Use the approximation and correction proof again with stride $s=q/2$ and center $c\equiv j\bmod s$. Thus $j$ lies on the reserved progression. Use the same choices outside that progression for both words until the correction step. In the half of the reserved progression running from the low end toward the center use the [one-sided rounding construction](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#rounding-past-an-omitted-position) at $\gamma=\beta^{-s}$. We need the same target for both words there. In the real input stage use zero at the index corresponding to $j$, which is allowed by the input construction with one position omitted. Leave this position present for sign rounding.

Write $k$ for the index of that position in the rounding order starting at the low end. The polynomial $A$ in the one-sided construction can have nonconstant coefficient norm below $1/8$ since $\ln M(\gamma)\le1/160$ and $`e^{1/80}-1<1/64`$. Make one triangular matrix on a list that is common before $k$, has one variable at $k$, and has two copies of the subsequent positions. Interpret the sign and error variable at $k$ with the opposite sign on the second copy. Use the following columns.

* For an earlier index $i$ use $`A(z)(1-a_{k-i}z^{k-i})`$ as in the one-hole rule, taking $`a_l=0`$ past the degree of $A$. This column has zero at $k$. Copy all its entries after $k$ into both tails.
* At $k$ use diagonal one and the tail of $A$ on the first copy, with its negative on the second.
* Use ordinary columns of $A$ within each tail.

The off-diagonal squared norm in every column is at most $`2(1/8+1/64)^2<211/5000-1/128^2`$. Thus the [triangular theorem](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) applies, using identical real inputs on both tails. In either word the resulting equations are precisely the original column equations with all required vanishing values. This holds also at $k$ because the input there is zero and earlier columns have zero there. Hence both words reach the target with bounded error, agree before $j$ and differ at $j$. Use ordinary rounding in the other half. The two bounded errors can be corrected separately on the same finite sets near the center, using the larger error bound when choosing those sets. Neither correction touches the fixed prefix for large lengths.

For each of the finitely many early positions needed above, take one such pair at a fixed sufficiently large admissible length $l$. Append any common word from $`\mathcal A_{n-l}`$. This gives $`2^{n-n/q-O_\beta(1)}`$ disjoint pairs by (4) on the full mask. Their difference is fixed, supported in the first $l$ positions and has lowest nonzero coefficient $\pm1$ at $j$. Therefore this difference survives the deletion in (1). It is an integral multiple of $R$, whose constant coefficient is $\pm1$. Solve for $X^j R$ in terms of this difference and the later shifts through degree $l-1$, working downwards in $j$ from the already proved interior. The identical elimination from the high end uses monicity. All fitting shifts are obtained, proving (1) and (2).

## A bounded number of additions at every modulus

For a slightly smaller deletion allowance the number of required differences modulo $m$ can be made independent of the length. Suppose at most $2^{n-2n/q-C'}$ members were deleted, for a sufficiently large fixed $C'$. There is an integer $L$ depending only on $\beta$ such that, simultaneously for every $m\ge2$,

~~~math
  \boxed{\displaystyle
     L(m-1)(\mathcal B-\mathcal B)\bmod m
          =\{R V\bmod m:\deg V\lt n-\deg R\}.}                      \tag{7}
~~~

An integer in front of a set denotes its repeated sum. The inclusion from left to right is immediate. For the other direction take a target multiple of $R$ of degree less than $n$ modulo $m$. At the low and high ends eliminate a bounded number of coefficients using the fixed differences from the preceding section, at cost at most $m-1$ copies per coefficient since their end coefficients are units. The remaining multiple is a sum of interior shifts $X^i R$ with coefficients modulo $m$, by monic division and the unit constant term of $R$. Take the end strips wide enough for all translated supports in the fixed decomposition of $R$ to stay outside the strips of length $D$.

It remains to add arbitrary translates of each fixed usable relation $w$ in that decomposition, with multiplicities from zero to $m-1$. Use $m-1$ layers, taking a shift once in every layer up to its multiplicity. In one layer group the shifts by their residue modulo a sufficiently large fixed multiple $T$ of $q$. In a group all the translated supports are disjoint and have gaps at least $D$. They witness usability on the same residue modulo $q$. Their union has at most $n/q$ sites for large $n$, taking $T>2q$ times the size of the support. Increase $T$ further so there is room for a center in the required residue with its correction neighborhood in a gap. Indeed even using all the shifts in a residue leaves periodic gaps of length at least $T$ minus the width of the support, and the middle third contains whole periods for large $n$.

The sum in this group is a signed relation. Prescribe its signs on the union. Its charge and every neutral contribution are exactly zero. By (4) this yields at least $`2^{n-2n/q-O_\beta(1)}`$ disjoint pairs with the prescribed difference for each nonempty group, so the difference is available after the deletion. Empty groups use zero. There are boundedly many groups and relations per layer. This proves (7), padding with zero differences if necessary.

## Four words on the whole interval

All additions of masks or words in this section are modulo two. A mask $K$ with balanced signings on both $K$ and its complement gives an ordered pair $`a_1,a_2\in\mathcal A_n`$ with $`a_1+a_2=K`$. Combine the two signings, then flip the signs on $K$. This is a bijection.

Given $w$ as in (3), construct a mask $K$ and put $K'=K+w$. Use four distinct even residues modulo $q$, one for each of $K,K^c,K',(K')^c$. Impose that each of the four masks contains its own reserved residue. These conditions determine the bits of $K$ on the four residues without conflict. In the end strips take $K$ constant on each other residue, possible since $w$ vanishes there. Take $B$ large enough for (4).

For each mask choose its own center in the middle third in its required residue, making the four finite correction neighborhoods disjoint and at distance greater than $D$ apart. Include the required sites $c+U,c+J$ in the respective mask by setting the corresponding bits of $K$, overriding earlier choices if necessary. Every $c+J$ is odd, so this does not disturb any reserved residue. The sites $c+U$ are mutually separated by at least $D$ across all four choices. Thus any losses in the four reserved sets meet the separation requirement.

Finally put aside a fixed number of additional sites far apart in the interior, away from the correction neighborhoods, whose vectors span $G/2G$. This is possible by shifting any list of generators individually by multiples of the period in this finite group. After all free bits are set, use these additional bits to make $K$ compatible. The other three masks are automatically compatible. All unavailable sites in the respective reserved residues are still separated as required.

There are at least $`2^{n-4n/q-O_\beta(1)}`$ distinct choices of $K$. By (4) the four independent signing choices contribute at least $`2^{2n-4n/q-O_\beta(1)}`$ ordered quadruples per choice. The first pair recovers $K$. This proves (3).

## Three words on the interior

Write $u$ for the tuple of unit-circle conjugates of $\beta$. Suppose

~~~math
             \overline{\langle u^q\rangle}
                      =\overline{\langle u\rangle}                  \tag{5}
~~~

in the product of circles. This holds with no neutral conjugates and when the closure on the right is connected, since the subgroup on the left has finite index. In particular it holds at a Salem unit. Indeed one member from each neutral pair has no nontrivial product of integer powers equal to a root of unity. Otherwise send a member with nonzero exponent by a field automorphism of the splitting field to the expanding conjugate. No other chosen member can map to the contracting conjugate since that is the reciprocal. Taking absolute values gives a contradiction. Density of the powers on the resulting torus follows by averaging its characters, and adjoining the reciprocal coordinates preserves connectedness.

Under (5), after increasing $B$ by a fixed amount, for **every** binary pattern $w$ on $I$,

~~~math
  \boxed{\displaystyle
     \#\{(a_1,a_2,a_3)\in\mathcal A_n^3:
                    (a_1+a_2+a_3)|_I=w\bmod2\}
                         \ge 2^{2n-7n/q-O_\beta(1)}.}                \tag{6}
~~~

Without (5) the same assertion holds for all but an $`O_\beta(e^{-c_\beta n})`$ fraction of the patterns, for some $`c_\beta>0`$.

Take three distinct even residues for signing the full word $`a_1`$, a mask $K$, and $K^c$ respectively. We want $`K|_I=w+a_1|_I`$. Choose separate correction neighborhoods as above. In the interior prescribe the bits of $`a_1`$ on the two reserved residues for $K,K^c$ to make the required mask contain its assigned residue. Include the correction sites of $K,K^c$ in their respective masks by prescribing the corresponding further bits of $`a_1`$, overriding the previous values where necessary. This can cost only separated losses in the two reserved residues. Leave the correction sites of $`a_1`$ free, allowing another bounded number of separated losses in these residues. These assertions follow as above from the odd parity of the $J$ sites and separation of the $U$ sites. Any prescribed bits of $`a_1`$ on its own reserved residue are likewise separated.

The only remaining condition on $`a_1`$ for (4) is the size of the prescribed charge and neutral sums. For a uniform $w$ the original two residue prescriptions use independent fair signs. By the exponential bound for sums of independent bounded variables applied to their real and imaginary parts, all these sums are smaller than $\delta n/2$ outside an exponentially small fraction of patterns. The bounded changes just made cost $`O_\beta(1)`$, proving the needed condition in this case.

Under (5) the condition can be enforced for every $w$. For each of the two prescribed residues choose a distinct unused residue, different also from the reserve of $`a_1`$. There is a fixed shift $l$ taking the prescribed residue to its new residue and satisfying $`|z^l-1|<\delta/4`$ at every neutral conjugate $z$, by (5). Prescribe opposite signs on its shifted copy. Use the original prescriptions before the bounded changes, skipping any shifted sites in the three correction neighborhoods. Increase $B$ to keep the shifted sites outside the end strips required in (4). The count cancels up to bounded errors, and the total neutral contribution is at most $`\delta n/4+O_\beta(1)`$. The extra prescriptions use at most $`2n/q+O_\beta(1)`$ sites.

In either case (4) now gives at least $`2^{n-5n/q-O_\beta(1)}`$ choices of $`a_1`$. For each one the mask $K$ is determined on $I$. On the two omitted end intervals assign it the required constant membership on residues in the outermost strips. In the rest of these intervals keep its reserved residue in $K$ and the other in $K^c$ except for a fixed list of separated sites spanning $G/2G$, as in the four-word argument. The intervals can accommodate these sites with distance at least $D$ from their boundaries by a fixed increase of $B$, since the vectors in the finite quotient are periodic. Use these sites to make $K$ compatible. Apply (4) to $K,K^c$ and combine their signings. This gives at least $`2^{n-2n/q-O_\beta(1)}`$ choices of the ordered pair $`a_2,a_3`$ and proves (6).

Two words cannot realize every pattern on such an interval, for **any** fixed $B$. Take a single one at $j=\lfloor n/2\rfloor$. A difference of representatives would give

~~~math
            U(\beta)\pm\beta^j+\beta^{n-B}V(\beta)=0
~~~

for ternary polynomials $U,V$ of degrees less than $B$. At an expanding conjugate the finitely many nonzero values of $V$ are bounded away from zero, so the last term would dominate. If it vanishes the middle term dominates. Both are impossible for large $n$.

## Consequence at primes

If uniform growth fails, take strict records with $H\to0$ and arbitrarily large factorial widths $n$ at each record, as in the [constant-term criterion](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-finite-test-using-the-constant-term-alone). Use reductions to $n$-bit primes at order above $p^{1/3}$. For each fixed unit all signed returns at those widths lift by the norm bound $`n^{\deg P}e^{nH}<p`$ for large $n$. In particular the binary fiber of complementary pairs at that prime is exactly $`\mathcal A_n`$. The same fiber then has all the arithmetic properties above, simultaneously over arbitrary finite coefficient rings in (1)–(2).

The number of independent linear conditions at fixed coefficient modulus is only $\deg R$, by monic division. Equation (1) rules out any further affine condition shared by the full family, even after discarding the indicated exceptional set. The exceptional set need not be a fixed fraction of the fiber. No uniform exponential upper bound on the complementary-pair count follows here.
