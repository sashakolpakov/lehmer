# Balanced assignments for short equations and half matchings

## Counting with arbitrary coefficients and varying equations

Fix $u,d\ge1$, put $k=u+d$, and choose nonzero coefficients $`a_1,\ldots,a_u,b_1,\ldots,b_d`$. We use either of two settings.

* Work over $\mathbb C$, with a fixed nonzero algebraic base $\beta$ and integer exponents $`n_i`$. Count distinct ordered tuples of powers $`(\beta^{n_1},\ldots,\beta^{n_u})`$.
* Work over $`\mathbb F_p`$ with $p>2^{N-1}$ prime and $x$ of order at least $N$. Use $\beta=x$, $`0\le n_i<N`$ and count ordered exponent tuples.

For each tuple, allow any system of equations

~~~math
        \sum_{i=1}^u t_i a_i\beta^{n_i}+
        \sum_{j=1}^d w_j b_j=0,\qquad t_i,w_j\in\{0,\pm1\}.          \tag{1}
~~~

Require that for **each** nonempty $I\subseteq[1,u]$, some row of the system satisfies

~~~math
                       \sum_{i\in I}t_i a_i\beta^{n_i}\ne0.            \tag{2}
~~~

The system can change with the tuple. Even the new terms witnessing (2) can be different for different sets $I$.

**Theorem.** In both settings, the number of tuples is at most

~~~math
                         \boxed{(2k)^{C u}}                            \tag{3}
~~~

for an absolute constant $C$. This is simultaneous in the number of terms, the exponent range and the coefficients. There is no height hypothesis on the powers.

For a single equation $`\sum_i a_i\beta^{n_i}=1`$ with no vanishing subsum on the left, take $d=1$. Over the complex numbers this improves the [unrestricted estimate (6)](../2026-12-23/small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#removing-the-height-cutoff) from $\exp(O(u^2\ln(2u)))$ to $\exp(O(u\ln(2u)))$. The order of this last logarithmic exponent is necessary. For instance over the complex numbers take $`a_i=1`$ and replace the target by $`\sum_{i=1}^u 2^i`$, at base two. Permuting the exponents gives $u!$ solutions.

In the prime field this gives a [short equation bound](short-equations-with-arbitrary-coefficients-at-every-prime.md#a-uniform-bound-up-to-translation) of $(2l)^{Cl}$ for $l$ terms, up to translation. Indeed divide by the last power and use the possible differences in $(-N,N)$. Each power has at most two differences representing it. Equivalently, after choosing the signs of the differences, shift each interval of possible exponents to start at zero and absorb its start into the coefficient. This costs at most $2^{l-1}$.

The complex result also holds in [arbitrary multiplicative groups of rank one](#the-same-count-in-a-group-of-rank-one), with no finite generation assumption.

The main device is a balanced assignment of rows to blocks of columns. If every pair of block exponents is too dispersed, a minor obtained from that assignment cannot vanish. The block containing the fixed labels receives almost all the rows. This keeps the exponent in (3) proportional to $u$ even when $d$ is large.

## Reducing to small offsets

First take an algebraic base $\beta$ of infinite order. Work on any finite set of solutions, choosing one witnessing system for each. Write $h>0$ for the absolute logarithmic height of $\beta$. Use the absolute values on $\mathbb Q(\beta)$ extending the usual real or $p$-adic ones and weights $`\lambda_v`$ given by local degree divided by field degree. Thus

~~~math
   \sum_v\lambda_v\ln|z|_v=0\quad(z\ne0),\quad
   h=\sum_v\lambda_v\ln^+|\beta|_v,\qquad
   \sum_{v\mid\infty}\lambda_v=1 .
~~~

Positivity follows from Kronecker's theorem. We give the argument for general algebraic numbers because a lift of short prime-field equations need not be a unit.

Stack all the systems into one matrix of $k$ columns, with entries $`t_i\beta^{n_i}`$ and $`w_j`$, omitting the common coefficients. Whenever a tuple is retained, retain **all** its chosen rows. Partition the columns into a fixed block containing all the $`b_j`$ columns and some further blocks. The fixed block can also acquire moving columns. Its anchor exponent is zero. Each other block is anchored at a moving exponent in that block. Initially each moving column is a separate block.

After $r$ mergers, each moving column in block $c$ has

~~~math
                n_i=m_c+l_i+\delta_i,\qquad
                0\le h\delta_i\le r,                                 \tag{4}
~~~

where $`m_c`$ is the anchor of this tuple and $`l_i`$ an integer common to all remaining tuples. Set $`l_i=\delta_i=0`$ on the old columns. Remove the column factors $`\beta^{l_i}`$. Each block on each row now has entries equal to its common row factor $`\beta^{m_c}`$ times signed powers with the small offsets $`\delta_i`$, allowing zeros.

Let $R$ be the sum of the column ranks of the blocks **other than** the fixed one, over $\mathbb Q(\beta)$. It starts at most $u$. Restriction of tuples and mergers never increase it. We repeat the following steps until only the fixed block remains, writing $m\ge1$ for the number of other blocks.

1. If a subset of at least $1/(100k^2)$ of the tuples lowers the rank of a nonfixed block, pass to it and restart. This costs at most $100k^2$ in count and decreases $R$.
2. If a subset of at least $1-1/(4k)$ of the tuples lowers the rank of the fixed block, pass to it and restart. All such steps together cost at most an absolute factor. Indeed the rank of the fixed block starts at most $d$ and all its gains by mergers total at most $u$.
3. Write $\Delta=4k^2$. If some difference $`h(m_c-m_e)`$ between distinct anchors lies in an interval of length $2\Delta$ on at least $1/(100k^4)$ of the tuples, keep such a family and subdivide the interval into at most $2\Delta+1$ intervals of length at most one. Keep a largest class. Merge the two blocks, retaining the fixed anchor if present. This costs at most $100k^4(2\Delta+1)$. To check (4), add to the constants $`l_i`$ of the absorbed block the smallest value of its anchor minus the retained anchor on this class. Each scaled residual increases by at most one. Restart.

Steps 1 and 3 each occur at most $u$ times. Thus once we show that some step is always possible, the cost of reaching a single block is at most $(2k)^{O(u)}$. At that point all scaled residuals lie in $[0,u]$.

## The assignment and a nonzero minor

Suppose none of the steps applies, and let $M$ count the current tuples. We have $M>100k^4$, by testing a single difference on one tuple. Assign $\lfloor M/(10k^2)\rfloor$ tuples to each nonfixed block and all remaining tuples to the fixed block. Among these assignments maximize the sum of the scaled anchors $`h m_c`$ of the assigned blocks, evaluated at their respective tuples.

There are real prices $`p_c`$ such that on every tuple assigned to $c$,

~~~math
                   h m_c-p_c\ge h m_e-p_e
                      \qquad\hbox{for every block }e.                  \tag{5}
~~~

Indeed give the edge $c\to e$ the maximum of $`h(m_e-m_c)`$ on tuples assigned to $c$. A positive simple cycle would improve the assignment by moving one maximizing tuple per edge. Thus maximal path weights from a common source with zero edges to every block are finite and give prices satisfying (5).

Discard tuples for which some other block is within $\Delta$ of the assigned score. By failure of step 3 the discarded fraction is at most $k^2/(100k^4)$. Each nonfixed block still has at least $M/(100k^2)$ assigned tuples. The fixed block still has at least $(1-1/(4k))M$. Hence, by failure of steps 1 and 2, the rows from the remaining tuples assigned to each block retain its full column rank.

In each block $c$ take a column basis of size $`r_c`$ and $`r_c`$ rows from its remaining assigned tuples giving a nonsingular minor on that basis. Take the square matrix on **all** these selected rows and columns. It is singular. Otherwise the block column spaces in the stacked matrix form a direct sum. The original equation would then vanish separately on every block on every row, contradicting (2) for any nonfixed block. Ranks over $\mathbb Q(\beta)$ and $\mathbb C$ agree, and removing column factors preserves the column spaces.

Expand this zero determinant. Let $E$ be the sum of the assigned unscaled anchors on the selected rows, counting rows of the same tuple separately. Divide by $\beta^E$. The contribution from permutations respecting the blocks is, up to sign, a nonzero product $D$ of the normalized block determinants with both the column and row factors removed. In every other permutation the sum of the anchor exponents drops by at least $\Delta/h$. Indeed (5) holds with this scaled margin for each moved row, and the prices cancel because the numbers of assigned rows and selected columns in each block agree.

At a place with $`|\beta|_v>1`$, use the sum of all the other terms to bound $D$. The sum of offsets in a determinant monomial is at most $ku/h$. At a place with $`|\beta|_v\le1`$, use the block product itself and nonnegativity of the offsets. With $`\epsilon_v=1`$ at infinity and zero elsewhere,

~~~math
       \ln|D|_v\le \epsilon_v\ln(k!)
                   +\frac{ku-\Delta}{h}\ln^+|\beta|_v .
~~~

There are at most $k!$ terms in either expansion, with individual signs or zeros. Summing gives $`0\le\ln(k!)+ku-\Delta<0`$. This proves the required alternative at every step.

## Counting the remaining powers

We record the angular estimate used at the last step. Take $s\le k$ specified nonzero complex coefficients $`A_i`$ and a fixed rational vector space $W\subset\mathbb C$ of dimension at most $k-s$. Count ordered tuples of powers for which

~~~math
               \sum_{i=1}^s A_i\beta^{\delta_i}\in W
~~~

and no nonempty subsum is zero. Use $`0\le h\delta_i\le k`$ for infinite order and all powers for finite order. The number is at most $(2k)^{O(s)}$.

Here are details covering both types of base. On the probability space of uniform complex embeddings of $\mathbb Q(\beta)$ write $`U_j(\sigma)=\mathop{\rm ph}(\sigma(\beta))^j`$, where $`\mathop{\rm ph}(z)=z/|z|`$. For infinite order take $`M_0=16k^4`$, $`\epsilon=(2M_0)^{-48}`$. Then

~~~math
                0<|j|h\le\epsilon
             \quad\Longrightarrow\quad
                |\mathbb E U_j|\le 1/(64k^4).                         \tag{6}
~~~

For units this is [the angular estimate (4)](../2026-12-23/small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#one-angular-moment-at-small-height), applied to $\gamma=\beta^j$ of height $`h'=|j|h`$. The embeddings of $\gamma$ occur with equal multiplicity. For a nonunit, if $D$ is the degree of $\gamma$, then $Dh'\ge\ln2$ by the leading or constant coefficient of its primitive minimal polynomial. The same discriminant estimate (3) there applies. In detail for leading coefficient $a>0$ and conjugates $`z_i`$, we have

~~~math
 \sum_{i\ne j}\ln|z_i-z_j|\ge-2(D-1)\ln a,\quad
 \sum_i\ln^+|z_i|=Dh'-\ln a,\quad
 \sum_i|\ln|z_i||\le2Dh'.
~~~

Thus the leading coefficient loss is covered by bounding the log of the larger radius for each pair by the sum of its two positive logs, exactly giving at most $2D(D-1)h'$ including the loss. The remaining estimates there are unchanged since $1/D\le h'/\ln2$. This proves (6).

For finite order, if $\beta^j$ has order $l$, the mean of $`U_j`$ is $\mu(l)/\varphi(l)$ by summing primitive roots of unity, with $\mu$ the Möbius function. At most $(2k)^{O(1)}$ powers can have absolute mean greater than $1/(64k^4)$ since $\varphi(l)\ge\sqrt{l/2}$ by the prime factor formula.

For infinite order partition each scaled offset interval into intervals of length $\epsilon/2$, absorbing each initial power into $`A_i`$. This costs $(2k)^{O(s)}$. Within a box use [the rational span proof (10)](../2026-12-23/small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#a-target-in-a-prescribed-rational-span). Its only base-dependent estimates are (6) and $`\mathbb E|\ln|\sigma(\beta)||\le 2h`$, just verified also for nonunits. For finite order no partition is needed. To recall the counting argument, project the coefficients and the target space into $\mathbb Q(\beta)$ by a linear functional over this field avoiding the finitely many forbidden zero subsums. Divide the embedded equation pointwise by the largest coefficient magnitude, with the additional factor $`\exp(\epsilon|\ln|\sigma(\beta)||/(2h))`$ in the infinite order case. Each phase now has a fixed multiplier of absolute value at most one. The sum of squared norms of the terms with these phases is at least $1-2\epsilon$, and their sum has squared distance at most $s^2\epsilon$ from the complex span of the divided target space, by (11) there. Both errors are zero for finite order.

Consequently either two terms have absolute inner product at least $1/(4k^2)$ or some term has correlation of that size with a fixed orthonormal basis vector of the target space. Indeed failing the first, the sum has squared norm at least $3/4-2\epsilon$ and hence squared projected norm at least $1/2$. Thus a phase at a difference or at an individual exponent correlates to that extent with a fixed function of norm at most one. There are $O(k^2)$ tests. For a single test, among any $m$ candidates with pairwise absolute phase inner products at most $1/(64k^4)$, aligning the correlations and squaring gives

~~~math
                   m^2/(16k^4)\le m+m(m-1)/(64k^4).
~~~

In the box this bounds the entire list of candidates by (6). For finite order take a maximal such family, then cover the candidates by its translates by the polynomially many exceptional powers above, including the identity. Thus each test has only $(2k)^{O(1)}$ possible powers.

For a fixed difference power merge its two terms, keeping one exponent, which still ranges within the box for infinite order. For a fixed individual power remove its term and enlarge the rational target space by that term. Nonvanishing of all nonempty subsums persists in either operation. In at most $s$ steps the tuple is determined. This proves the angular estimate on counts.

Return to (1)–(2). For infinite order use the single block obtained above, absorbing $`l_i`$ into $`a_i`$. For finite order start here with all powers allowed. Begin with the rational span of the $`b_j`$. For a solution still having undetermined positions, use (2) on their set. A row supplies a nonzero signed sum of some remaining terms belonging to the span of the old labels and determined terms. Delete nonempty zero subsums until none remain. If this uses $s$ remaining positions there are at most $(2k)^s$ choices of them and their signs, and at most $(2k)^{O(s)}$ possibilities for their powers by the angular estimate. Include those terms in the known list. The positive step sizes sum to $u$ and have at most $2^u$ possible compositions. This proves (3) over $\mathbb C$.

## The same count in a group of rank one

In the complex setting one may replace every moving power by an arbitrary member of the same multiplicative subgroup $\Gamma\subset\mathbb C^\times$ of rank at most one. That is, every finitely generated subgroup is finite or cyclic modulo torsion. The count (3) is unchanged, including for groups allowing all roots of their elements.

Indeed take any finite sample. In the infinite-order case write each term as $\xi\beta^n$ for a common generator modulo torsion of the subgroup generated by the sample, allowing $\xi$ to vary over roots of unity. For algebraic $\beta$ work in the field obtained by adjoining all these roots of unity as well. In the assignment argument leave $\xi$ in the normalized entry of the matrix. It has absolute value one at every place, so the determinant estimate is unchanged.

In the angular argument use the phase of $\xi\beta^\delta$ under the embeddings of the enlarged field. The quotient of any two candidates in one box has height at most $\epsilon$. If it has infinite order the bound (6) holds by exactly the same argument applied to that quotient itself. If it is torsion the Möbius estimate gives only $(2k)^{O(1)}$ possible quotients with larger correlation. The maximal separated family argument therefore still gives polynomial cost. Mergers fix a quotient and retain the other entry as before. For finite subgroups the finite-order proof already applies.

For transcendental $\beta$ first specialize to an integer greater than one preserving the ranks of the stacked matrix and the finitely many augmented matrices that test the coordinate rows and the required nonvanishings in (2). Every minor is a Laurent polynomial over a cyclotomic field and every nonzero one rules out only finitely many integers. The argument with the common kernel given in the next section supplies new coefficients preserving the systems. This specialization keeps distinct group entries distinct by their moduli and torsion factors. The algebraic case now bounds the original sample.

## Lifting from the prime field

Set $B=\lceil 8k\ln(2k!)/\ln2\rceil$. For $N\le B$, count all tuples directly. Otherwise partition $[0,N)$ into at most $B$ intervals of lengths at most $\lceil N/B\rceil$. Fix one interval per moving column and absorb its start into the coefficient. This costs at most $B^u$ choices. Put $`w=\lceil N/B\rceil-1<N/B`$.

As in [the rank lift for short matrices](short-equations-with-arbitrary-coefficients-at-every-prime.md#keeping-the-ranks-of-short-matrices), there is a nonzero algebraic $\beta$ preserving the ranks of all matrices with at most $k$ columns and entries zero or $\pm T^j$, $0\le j\le w$, from evaluation at $x$ to evaluation at $\beta$. Indeed each minor has degree at most $kw$ and coefficient one-norm at most $`k!<p`$, including the extra signs. If some nonzero minor vanishes at $x$, take a primitive irreducible factor $P$ vanishing there and any complex root $\beta$ of $P$. Another such minor not divisible by $P$ would have a nonzero integral resultant with $P$ divisible by $p$, yet of magnitude at most $`(k!)^{2kw}<p`$ by $M(P)\le k!$. Conversely every vanishing minor at $\beta$ is divisible by $P$ and vanishes at $x$. The order of $\beta$ if finite is at least $N$ by reducing $T^l-1$ when $\beta^l=1$. If no nonzero minor vanishes at $x$, take an integer $\beta>1$ avoiding the finitely many nonzero minor polynomials.

Stack the witnessing systems of all tuples in the box as before. Their coefficient vector at $x$ is common within the box, including the absorbed interval starts. For each tuple and each required partial sum in (2) choose a row witnessing it. Its restriction to those columns, padded by zeros, is outside the stacked row span at $x$, because it does not annihilate that common vector. The coordinate unit rows are outside for the same reason. Appending one such row at a time preserves these exclusions at $\beta$. Hence in the complex kernel we can avoid every indicated hyperplane at once. The resulting coefficients satisfy all hypotheses of (3) simultaneously within the box. Distinct offsets in each interval give distinct powers. Multiplying by $B^u$ proves (3) at the prime with an absolute adjustment of $C$.

## Completing a prescribed set to a half matching

Take the prime-field setting and a nonzero target $a$ in the field. For sites $J\subseteq[0,N)$, let $`r_J(y)`$ count the subsets of $J$ whose powers sum to $y$. Call $J$ successful if

~~~math
                    2\sum_y\min(r_J(y),r_J(y-a))\ge 2^{|J|}.
~~~

This means at least half the vertices on one copy of the binary cube can be matched to distinct vertices on another copy with the prescribed difference of sums. Success is increasing, by copying a matching to both values of an extra coordinate. Call an inclusion-minimal successful set a witness.

For any prescribed $B$ of size $b$ and $u\ge1$,

~~~math
 \boxed{\displaystyle
  \#\left\{U\subseteq [0,N)\setminus B:\ |U|=u,
       \ U\subseteq\bigcup_{W\subseteq B\cup U,\ W\ {\rm witness}} W\right\}
                         \le (2(b+u+1))^{Cu}.}                        \tag{7}
~~~

There is no need to cover $B$ by witnesses. This strengthens the [completion bound (10)](../2026-12-23/how-often-a-sparse-sample-contains-a-minimal-half-matching.md#absolute-coefficient-bounds-in-the-prime-cycle) to polynomial cost per new site at every rank, even for arbitrary targets.

Indeed list the new positions in increasing order. Use them as moving powers with coefficients one and use the powers on $B$ and the target $a$ as old labels. Take as rows the differences of matched vertices in a chosen half matching for each contained witness, including coefficient $-1$ on the target. This gives (1). If (2) fails for $I$, choose a witness meeting $I$ and erase the $v\ge1$ coordinates in that intersection. The difference condition persists on every edge. Each projected vertex occurs at most $2^v$ times on either side. Grouping the projected vertices by their sums thus bounds the old matching size by $2^v$ times the maximum possible matching size after erasure. This contradicts minimality. Apply (3).

For example, retain each site outside $B$ independently with probability $q$ to give $J$. The following statements also hold upon choosing $J$ uniformly with a prescribed size, taking $q$ equal to its sampling fraction. Write $`F_B`$ for the probability that $B\cup J$ succeeds. Let $K\ge2$ and let $`E_{B,K}`$ be the probability of success **without** any contained witness using at most $K-1$ sites outside $B$. Set

~~~math
 c_j(B)=\sum_{\substack{U\subseteq [0,N)\setminus B\\|U|=j}}
           \sum_{V\subseteq U}(-1)^{j-|V|}\mathbf1_{B\cup V\ {\rm successful}}.
~~~

For the independent sample take $`w_j=q^j`$. For the uniform sample take $`w_j`$ equal to the probability of including a fixed $j$-set. In either case $`w_0=1`$ and $`w_j\le q^j`$. Coefficients beyond the number of available sites are understood to be zero. For a sufficiently large absolute $A$ put $R=q(2(b+2K+1))^A$. Whenever $R\le1/2$,

~~~math
 \boxed{\begin{aligned}
    |c_j(B)|&\le (2(b+j+1))^{Aj} \quad(j\ge1),
    \\ \left|F_B-E_{B,K}-\sum_{j\lt K}c_j(B)w_j\right|&\le 2R^K .
 \end{aligned}}                                                       \tag{8}
~~~

For the coefficient bound, if a site of $U$ belongs to no witness inside $B\cup U$, the inner sum cancels in pairs. Apply (7) and bound each inner sum by $2^j$. For the remainder take the increasing event of containing a witness using fewer than $K$ new sites. Its indicator agrees with success on all sets with fewer than $K$ new sites. By subset inversion the pointwise sum of the inner coefficients over $U\subseteq J$ of size less than $K$ equals this indicator whenever the union of such witnesses uses fewer than $K$ new sites. In fact the event restricted to subsets of $J$ depends only on that union outside $B$.

Otherwise every contributing $U$ extends to a covered set of size between $K$ and $2K-2$ by adjoining these witnesses one at a time, deleting $B$ throughout. The empty set can be extended as well, to pay for the indicator itself. The error per such set of size $l$ is at most $1+3^l$, summing $`2^{|U|}`$ over its subsets. Apply (7) with inclusion probability at most $q^l$ and increase $A$ to absorb this factor. Summing the geometric bound gives (8).

## The remaining probability

For $q\downarrow0$ choose $K=\lfloor q^{-1/(2A)}\rfloor$ and allow $b\le K$. Then $`R\ll_A\sqrt q`$, so the error in (8) is at most

~~~math
                        \exp(-c K\ln(1/q)).
~~~

This extends the [truncation at logarithmic degree (19)](../2026-12-23/how-often-a-sparse-sample-contains-a-minimal-half-matching.md#a-uniform-expansion-with-one-positive-remainder) to a power of $1/q$. The estimates require no auxiliary information about $N$ or the growth rate. When $B$ is empty, $`F_\varnothing-E_{\varnothing,K}=O(q)`$ directly by (7), since a witness of size one has boundedly many choices and the sum for sizes two through $K-1$ is $O(R^2)$.

For the original exponential growth problem, take $`N=\lceil\log_2p\rceil`$, omit the middle position $i=\lfloor N/2\rfloor$ from the available sites and use $a=x^i$, $B=\varnothing$. All upper estimates hold unchanged for the smaller list by restricting the choices. By the [single prescribed sample size test](../2026-12-23/one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-single-prescribed-sample-size), a uniform upper bound strictly below one for $`E_{\varnothing,K}`$ along a sequence of fixed sampling fractions tending to zero would suffice. Here the gap below one should be independent of those fractions, and the starting width may depend on the fraction. Indeed the omitted short-witness probability tends uniformly to zero, so at one sufficiently small fraction the full success probability would be bounded away from one. For a fixed-size sample this lower bound on failure holds also at all smaller sizes by monotonicity. Its average over sizes is then bounded below, which gives the conclusion by (5) of the same reference. The estimate (8) does not bound this remaining probability. In particular, its polynomial dependence per moving site still grows with the total number of sites.

## How far the Gaussian moment count goes at one prime

Work at a prime $p>2^{N-1}$ and $x$ of order at least $N$. Choose any $J\subseteq[0,N)$ with no two opposite powers, put $`m=|J|`$ and let

~~~math
         X_J(h)=\sum_{i\in J} e^{2\pi \mathrm i h x^i/p},
              \qquad h\ \text{uniform modulo }p .
~~~

Such $J$ exist with $m\ge N/2$ by taking one from each opposite pair and every unpaired site. For some absolute $\delta>0$, uniformly as $m\to\infty$,

~~~math
        \boxed{\displaystyle
       \mathbb E |X_J|^{2r}=(1+o(1)) r!\,m^r
                    \qquad(1\le r\le m^\delta).}                      \tag{9}
~~~

By orthogonality this moment counts ordered tuples of $r$ positive and $r$ negative terms summing to zero. It is at least $`r!(m)_r`$, by taking distinct positive sites and permuting them on the negative side. Partition any tuple into minimal nonempty zero subsums. No singleton is possible. A pair must be opposite in sign and use the same site. Pair partitions alone therefore cost at most $r!m^r$.

If $b>0$ positions belong to parts of size at least three, their locations and partition cost at most $(2r)^{2b}$. For a part of size $l\ge3$, choose its first site in $m$ ways. The remaining terms have a prescribed nonzero sum with no vanishing subsum. By (3) there are at most $(2l)^{Cl}$ possibilities. The larger parts together thus cost at most $m^{b/3}(4r)^{Cb}$ after choosing their partition. The remaining pairs cost at most $r!m^{r-b/2}$. Counting every permissible partition yields the upper bound

~~~math
       r!m^r\left(1+\sum_{b=3}^{2r}
                          \big((4r)^{C+2}m^{-1/6}\big)^b\right).
~~~

Choose any $`0<\delta<1/(6(C+2))`$ and use $`(m)_r/m^r=1-o(1)`$ to obtain (9).

### A linear moment criterion

For $`N=\lceil\log_2p\rceil`$ uniform exponential growth is equivalent to the following statement. There exist absolute $c>0$ and $B\ge1$ with $`8Bc<1`$ such that, at every sufficiently large eligible input, **some** opposite-free $J$ of size $m\ge N/2$ has

~~~math
           \mathbb E|X_J|^{2r}\le B^r r!\,m^r,\qquad
                             r=\lfloor c m\rfloor .                   \tag{10}
~~~

In fact (10) implies $`\Pr(|X_J|\ge m/2)\le (4Bc)^r`$. The collision probability of uniform binary sums on $J$ equals

~~~math
    \mathbb E_h\prod_{i\in J}\frac{1+\cos(2\pi h x^i/p)}2
               \le \Pr(|X_J|\ge m/2)+e^{-m/4}
~~~

by bounding each factor by the exponential of its difference from one. Thus the support on $J$ is exponentially large by Cauchy–Schwarz, and the full support contains it.

Conversely, uniform exponential growth gives a set $D$ of at least $\eta N$ sites with all binary sums distinct for some absolute $\eta>0$, by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum). For every nonempty set $A$ with this property,

~~~math
                           \|X_A\|_{2r}\ll \sqrt{r|A|}.
~~~

Indeed for any fixed direction write $`Y_i`$ for the real projection of the corresponding phase. For $`|t|\le1/2`$,

~~~math
 \mathbb E\exp(t\sum_{i\in A}Y_i)\le
                 e^{t^2|A|}\mathbb E\prod_{i\in A}(1+tY_i)
                    =e^{t^2|A|}.
~~~

All nonconstant terms vanish by distinct binary sums, since any nontrivial signed relation would equate two such sums. Optimizing at $`t=u/(2|A|)`$ gives a tail at most $`e^{-u^2/(4|A|)}`$ for a projection exceeding $`0\le u\le |A|`$. Taking both signs and both axes gives $`\Pr(|X_A|\ge v)\le4e^{-v^2/(8|A|)}`$ throughout the possible range, proving the moment bound by integration.

For each integer $`|l|<N`$ the set $`A_l=(D+l)\cap J`$ also has distinct binary sums, by dilation. Each member of $J$ occurs in exactly $`|D|`$ of these sets. The triangle inequality gives

~~~math
       \|X_J\|_{2r}\le |D|^{-1}\sum_{|l|\lt N}\|X_{A_l}\|_{2r}
                         \ll \eta^{-1}\sqrt{rm}.
~~~

Use $r!\ge(r/\mathrm e)^r$ to obtain the bound in (10) at every order with some fixed $B$, then choose $c$ sufficiently small. The estimate (9) reaches a power of $m$. The linear order in (10) remains open.
