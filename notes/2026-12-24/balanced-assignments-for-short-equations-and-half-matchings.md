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

## The walk using the omitted powers

Take an odd prime $p>2^{n-1}$ and $x$ of order at least $n$ in the prime field. Put $F=[0,n)\cap\mathbb Z$. For a set $I\subseteq F$ put

~~~math
 V_I=\sum_{i\in I}\{0,x^i\},\qquad
 d(I)=\max\{|D|:D\subseteq I,\ |V_D|=2^{|D|}\},\qquad d=d(F).
~~~

Use the elements of $V_I$ as vertices. Pick a position **outside** $I$ uniformly, add or subtract its power with equal probabilities, and kill the walk if it leaves $V_I$. Write $K_I$ for its matrix and $`\rho(I)=\|K_I\|_{2\to2}`$. This is the largest eigenvalue by symmetry and nonnegative entries. Explicitly, for $m=|I|$,

~~~math
             K_I f(z)=\frac1{2(n-m)}
                   \sum_{j\notin I}\big(f(z+x^j)+f(z-x^j)\big),
             \qquad z\in V_I,
~~~

where functions are extended by zero. The matrix allows repeated steps, counted with multiplicity.

**Theorem.** For $1\le m\le n/2$ the following bounds hold with absolute constants $c,C>0$.

* For every $I$ of size $m$,
  $\rho(I)^2\le 8m/d$.
* For a uniform $m$-set $I$,

~~~math
      \boxed{\displaystyle
       \mathbb E\exp\big(c m(1-\rho(I))-C d(I)\big)\le1 .}             \tag{11}
~~~

In particular if $\Pr(\rho(I)\le1-\epsilon)\ge a>0$, then

~~~math
        \ln|V_F|\ge d\ln2
              \ge \frac{\ln2}{C}\big(c m\epsilon-\ln(1/a)\big).       \tag{12}
~~~

Thus even an event of probability $e^{-o(m)}$ suffices for growth exponential in $m$ at a fixed gap. The gap controls the norm on every subset of the sampled sums, since further killing can only reduce the norm.

There is a stronger early bound that separates short representations. Write $q=m/n$. For $L\ge1$, obtain $K_{I,L}$ by removing every omitted label $j$ for which $x^j$ is a signed sum of **fewer than $L$ distinct sites of $I$**. Keep the original denominator. Write $`\rho_L(I)=\|K_{I,L}\|_{2\to2}`$, so $\rho_1=\rho$.

For every fixed pair of positive integers $L,B$, there are constants depending only on $L,B$ such that, whenever $m\le d$, for all $u\ge0$,

~~~math
  \boxed{\begin{aligned}
     \mathbb E\rho_L(I)&\ll_{L,B} q^L+(m/d)^B ,
     \\ \rho_L(I)&\ll_{L,B} q^L+(m/d)^B+\sqrt{u/m}
                        \quad\text{except with probability at most }2e^{-u}.
  \end{aligned}}                                                      \tag{13}
~~~

In particular, at order greater than $2(n-1)$ we have $K_I=K_{I,2}$, so the bound for the original walk starts with $q^2$. This includes orders greater than $\sqrt p$ for all sufficiently large $n$.

### Entropy of additional steps

All entropies in the proof are in bits. Take any probability law $\mu$ on $V_I$, and define

~~~math
 a_j=\sum_z\sqrt{\mu(z)\mu(z+x^j)},\qquad
 b_j=\sum_z\min(\mu(z),\mu(z+x^j)).
~~~

Then $a_j^2\le 2 b_j$ by Cauchy–Schwarz on the minimum and maximum. If a fair bit with step $x^j$ is added to independent noise of law $\mu$, its conditional entropy given the result is at least $b_j$. Indeed the two conditional laws have common mass $b_j$ on which the output can be sampled independently of the bit.

For a set $T$ of omitted indices take independent fair bits $B_T$ and an independent $Y$ of law $\mu$. Put $Z=Y+\sum_{j\in T}B_jx^j$. The chain rule, disclosing all other new bits in each lower bound, gives

~~~math
                    \mathsf H(B_T\mid Z)\ge\tfrac12\sum_{j\in T}a_j^2.
                                                                         \tag{14}
~~~

If $T$ has distinct binary sums then $B_T$ is determined by $Z,Y$, so (14) is at most $\mathsf H(Y)\le m$. Take a maximizing $D$ for $d$. Apply this to $T=(D+h)\cap(F\setminus I)$ for $|h|<n$. Dilation preserves distinct sums, and each omitted position occurs exactly $d$ times. Thus $d\sum_{j\notin I}a_j^2\le 2m(2n-1)$. Taking $\mu=f^2$ for a nonnegative unit eigenvector of $K_I$ gives $\rho(I)=(n-m)^{-1}\sum_{j\notin I}a_j$. This proves the deterministic bound.

### After sampling many positions

For $J\subseteq F$ let $h(J)$ be the entropy of the sum of fair bits on $J$. Write $`w_j(J)=h(J\cup\{j\})-h(J)`$ for $j\notin J$. It is the mutual information about bit $j$ after addition to the noise on $J$, so it lies in $[0,1]$ and decreases under inclusion by adding independent noise. Use the noise law on $J$ in the definition of the affinities $a_j$.

If $v$ is the posterior sign mean of the added bit, then $a_j=\mathbb E\sqrt{1-v^2}$ and

~~~math
           \frac{1-a_j}{2\ln2}\le
           \frac{\mathbb E v^2}{2\ln2}\le w_j(J)\le\mathbb E v^2 .
~~~

The middle and upper bounds follow from the even-power series for the binary entropy deficit. The Rayleigh quotient on the square root of this noise law gives

~~~math
          \sum_{j\notin I} w_j(I)
                    \ge (n-m)(1-\rho(I))/(2\ln2).                     \tag{15}
~~~

In the other direction the [total prediction bound (3)](../2026-12-19/binary-entropy-up-to-the-size-of-a-dissociated-set.md#total-predictability) gives $`\sum_{j\in J}w_j(J\setminus\{j\})\le C_0 d(J)`$ for every $J$.

Expose a random permutation up to step $m$. Over its last $m-\lfloor m/2\rfloor$ steps let $G$ be the sum of the realized increments $w_j$, and $P$ the sum of their means conditional on the preceding draws. At every such step the sum over available positions dominates the left side of (15), since every ultimately omitted index is available and its increment can only decrease. Hence $P\ge m(1-\rho(I))/(8\ln2)$. Conditional on the final set $I$, run the order backwards. At size $k$ the next deletion is uniform, so its mean cost is at most $C_0 d(I)/k$. Summing gives $\mathbb E[G\mid I]\le C_1 d(I)$.

For $0\le w\le1$, $e^{-w}\le1-(1-e^{-1})w$. Iterating conditional expectation in forward order gives $\mathbb E\exp((1-e^{-1})P-G)\le1$. Condition on $I$ and apply Jensen to prove (11). The same proof of (11) works for every list in a finite abelian group.

### The steps without short representations

First fix $A\ge4$. For $m\le d/2$ we claim

~~~math
             \boxed{\displaystyle
       \ln\mathbb E \exp(c_A m\rho_{A-1}(I)^2)
                         \le C_A d(m/d)^A.}                           \tag{16}
~~~

Join two positions of $F$ if they occur together in a primitive signed return of size below $A$. A primitive return has sum zero and no proper nonempty zero subsum with the given signs. By (3) there are $O_A(1)$ such returns through each site. Indeed fix its exponent and sign, and apply (3) to the other terms with the negative of that signed power as target. Greedy coloring therefore uses $r_A=O_A(1)$ colors.

Condition on $I$. Among the labels still used by $K_{I,A-1}$ take one uniformly random color, then retain each of its labels independently with probability $q$ to give $T$. Use (14) with $\mu=f^2$ for a nonnegative unit vector attaining $\rho_{A-1}(I)$. By Cauchy–Schwarz, averaging (14) over $T$ gives

~~~math
       \mathbb E_T\mathsf H(B_T\mid Z)
           \ge \frac q{2r_A}\sum_{j\ {\rm still\ used}}a_j^2
           \ge \frac{q(n-m)}{2r_A}\rho_{A-1}(I)^2 .
~~~

Here entropy is computed at fixed $I,T$. To bound it above, at each output $Z$ fix one compatible target pattern. Compare every other compatible pattern with this one, using binary representations on $I$ for the two corresponding noise values. Subtracting gives a signed return on $I\cup T$. Erase zero subsums supported on $I$ until none remain. Its restriction to $T$ still recovers the other target pattern.

Every remaining primitive part of size below $A$ would use a target. Two or more targets contradict the coloring. Exactly one would express its power by fewer than $A-1$ sites of $I$, contrary to retention. Thus the number of possible target patterns is bounded by the number $R(I,T)$ of signed returns on $I\cup T$ with no nonempty returning subword of size below $A$, including the empty word. In particular $\mathsf H(B_T\mid Z)\le\log_2 R(I,T)$.

A fixed support of size $k$ is contained in $I\cup T$ with probability at most $(2q)^k$. For each of at most $2^k$ splits the required $s$ base sites have inclusion probability at most $q^s$, and conditional on $I$ the required target sites have probability at most $q^{k-s}$. Jensen over $T$, followed by the [bound (1) after removing short returns](short-equations-with-arbitrary-coefficients-at-every-prime.md#removing-short-returns-at-every-input-and-every-target) with signed alphabet and weight $2q\le d/n$, gives

~~~math
        \mathbb E_I e^{c_A m\rho_{A-1}(I)^2}
                 \le \mathbb E_{I,T} R(I,T)
                 \le \exp(C_A d(m/d)^A).
~~~

The choice of eigenvector may depend on the entire mask. In particular (16) controls the walk on every subset of $V_I$ simultaneously.

### Restoring steps of intermediate length

Choose $A\ge\max(4,L+2,2B+1)$. Each label counted by $K_{I,L}$ but removed from $K_{I,A-1}$ has a shortest representation of length $l$ with $L\le l<A-1$. Together with the target it gives a primitive signed return. Let $H$ count all such primitive candidates with the $l$ representing sites in $I$, allowing the target to be anywhere in $F$.

There are $O_A(n)$ candidates and each site belongs to $O_A(1)$ of them, by (3) again. Split them into $O_A(1)$ colors with disjoint supports within each color. For one color the probability that any $h$ prescribed candidates all occur is at most $q^{Lh}$. Expanding the product for the exponential moment of the count of that color and using Hölder over colors gives

~~~math
                   \mathbb E H\ll_A n q^L,\qquad
                   \ln\mathbb E e^H\ll_A n q^L .
~~~

Each removed label costs at most $1/(n-m)$ in norm. Use $\rho_L\le\rho_{A-1}+H/(n-m)$, Jensen and (16) to obtain the mean in (13). The two exponential bounds and Markov give the tail, using $u/n\le\sqrt{u/m}$ for $u\le m$ and the trivial norm bound otherwise. For $d/2<m\le d$ the trivial bound suffices as well.

### How long the remaining representations must be

Here we **renormalize** the walk after omitting short steps. This avoids charging their frequency to the gap. Put $q=m/n$. At order greater than $2(n-1)$, take $q$ sufficiently small and set $L=\lfloor q^{-\eta}\rfloor$ for a sufficiently small absolute $\eta>0$. Call a sample good when at least half the omitted labels survive the length cutoff $L$. On a good sample, choose uniformly from those surviving labels and let $\widehat\rho_L$ be the top eigenvalue of this walk killed on leaving $V_I$. Then

~~~math
 \boxed{\begin{aligned}
    \Pr(I\ \text{is good})&\ge 1-O(q^2),
    \\ \mathbb E\left[\exp\left(\tfrac c2 m(1-\widehat\rho_L)-C d(I)\right)
                            \mid I\ \text{is good}\right]&\le 1+O(q^2).
 \end{aligned}}                                                       \tag{17}
~~~

Indeed no omitted step is a single signed sampled power. For any omitted $j$, a shortest signed representation of length $l$ gives a nondegenerate equation with target $x^j$. By (3), including the signs, there are at most $(2l)^{C_2 l}$ choices for an absolute $C_2\ge1$. The expected fraction of omitted labels removed is bounded by

~~~math
                2\sum_{l=2}^{L-1}(2l)^{C_2 l} q^l\ll q^2.
~~~

For example take $\eta=1/(8C_2)$. The term $l=2$ is $O(q^2)$ and for $l\ge3$ the summands are at most $q^{3l/4}$ at small $q$. Markov gives the first estimate.

For any retained fraction $b>0$, the original operator is a convex combination of the retained walk with weight $b$ and a contraction with weight $1-b$. Hence $b(1-\widehat\rho_L)\le1-\rho$. This holds for every selection of labels, even after inspecting the graph. Take $b\ge1/2$ on the good event, restrict (11) to that event and divide by its probability. This proves (17).

If $d/n\to0$ at orders above $\sqrt p$, choose $m=\lceil\sqrt{nd}\rceil$. On a set of masks of probability tending to one, the renormalized walk has gap $O(\sqrt{d/n})$ and **every surviving edge requires at least a constant times $(n/d)^{\eta/2}$ bit changes** between any words representing its endpoints. Indeed $d\to\infty$ by distinctness of the powers and the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail). Apply (17) with a sufficiently large constant times $d/m$ as the gap threshold. Shorter changes would supply a forbidden signed representation.

### The fixed sampling fraction

For all sufficiently small fixed $q_0>0$ take $m=\lfloor q_0 n\rfloor$. If at orders above $\sqrt p$ the conditional probability on good masks of $1-\widehat\rho_L\ge\epsilon$ is at least $e^{-o(n)}$ uniformly, for some fixed $\epsilon>0$, then (17) gives $\ln|V_F|\gg q_0\epsilon n$. Conversely a uniform positive rate implies $d\gg n$ by the binary Sauer bound. Then $\widehat\rho_L\le2\rho\le 2\sqrt{8m/d}$ on good masks, so every sufficiently small fixed sampling fraction works.

This still leaves the fixed-fraction gap open. The [all-prime rank bound (2)](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) gives $\widehat\rho_L\le1/2$ on every good mask of size at most $c_0 n(\ln\ln n/\ln n)^3$ at sufficiently large $n$ and small enough absolute $c_0$. This fraction tends to zero.

## How many translates support a prescribed number of eigenvalues?

Now take $n=\lceil\log_2 p\rceil$. Keep the order assumption and the sets $F,V_I$ above. For a vertex set $U$ let $P_U$ be the walk with **all** $2n$ steps, killed on leaving $U$. Write $N_\lambda(U)$ for the number of eigenvalues of $P_U$ at least $\lambda$, counted with multiplicity. Omitting the labels in $I$ and renormalizing changes the operator norm by at most $2|I|/n$.

Use the [local cutoff](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass)

~~~math
 \gamma=\min\big(\{1/100\}\cup
   \{\ln M(\beta):\ \beta\text{ a nontorsion algebraic unit},
      \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\}\big),
 \qquad 0<\sigma\le\gamma,\quad \sigma\to0,\quad M=n\sigma\to\infty .
~~~

Here $P_\beta$ is the minimal polynomial and $M(\beta)$ its Mahler measure. The letter $M$ alone denotes the scale $n\sigma$. Another allowed setting is a reduction of a nontorsion unit preserving all equalities of binary sums on $F$, with $\sigma=\ln M(\beta)\to0$ and $M\to\infty$.

Fix $0\le a<1$, $0<\lambda<1$ and $h\ge0$. Let $I$ be uniform of size $k=\lfloor aM/\ln2\rfloor$. After seeing $I$ one can choose any nonempty set of translation centers $B$ in the prime field. Define

~~~math
       C_I(\lambda,h)=\min\{\ln |B|: N_\lambda(V_I+B)\ge e^{hM}\},
~~~

with the empty minimum infinite. Then for every fixed $\delta>0$,

~~~math
 \boxed{\displaystyle
    \Pr\left\{C_I(\lambda,h)<
           M\big(\max\{(1-a)\lambda,\ h+\lambda-a\}-\delta\big)\right\}
                \le e^{-\Omega_\delta(M)} .}                         \tag{18}
~~~

Constants may also depend on the fixed parameters. The first term controls even one eigenvalue. The second charges for multiplicity. At $a=0$ this is a deterministic lower bound for **arbitrary vertex sets**.

In particular one can take $M\sim(9/4)n(\ln\ln n/\ln n)^3$ at every eligible prime, by the [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) and positivity in bounded degree. For any fixed $\epsilon>0$ at

~~~math
          k\le (1-\epsilon)\frac{9n}{4\ln2}
                         \left(\frac{\ln\ln n}{\ln n}\right)^3
~~~

the norm on $V_I$ tends to zero in probability. For smaller sizes couple by inclusion, using the full walk first. The same holds for the omitted walk by the norm comparison. This strengthens the constant-gap conclusion at a shrinking sampling fraction.

**Sharpness.** In the reduction setting suppose the unit degree $D$ satisfies $D\ln(6n)=o(M)$. Then $\ln |V_F|\sim M$ and

~~~math
       \boxed{\displaystyle
          \frac{C_I(\lambda,h)}M\ \longrightarrow
                      \ \max\{(1-a)\lambda,\ h+\lambda-a\}
                        \quad\text{in probability}.}                 \tag{19}
~~~

In fact fixed positive errors have exponentially small probability in $M$. [Such reductions would exist if uniform growth failed](../2026-12-20/an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment). Thus even the exact spectral tradeoff at this scale allows a vanishing fraction $M/n$. The estimate needed for uniform exponential growth must exclude that regime.

### A peak estimate with two different digit laws

Sample disjoint uniform sets $I_1,I_2$ of prescribed sizes $k_c=O(M)$ with $K=k_1+k_2\asymp M$. At positions of color $c$ use independent digits of a fixed finitely supported integer law $\mu_c$. Put $u_c=\max_b\mu_c(b)$ and let $L$ be the largest probability of any sum of the digits times their respective powers, conditional on the sets. For every fixed $t>0$,

~~~math
   \ln\mathbb E L^t\le
       \max_{0\le z\le1}
        \left\{\sum_c k_c\ln\big(z+(1-z)u_c^t\big)-tMz\right\}+o(M).
                                                                      \tag{20}
~~~

Consequently, except with probability $e^{-\Omega_\delta(M)}$,

~~~math
              -\ln L\ge \min\left(M,\sum_c k_c\ln(1/u_c)\right)
                                -\delta M .                            \tag{21}
~~~

Indeed expand at small fixed $t$, with error $O(t^2 K)$, then use Markov. The single minimum after adding the two costs matters when the two laws have very different largest atoms.

Here are the changes to the [largest fiber proof (5)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). Fix an integer $q>\max(1,t)$, $\tau=t/q$, tilt the sets by $L^t$ and choose a maximizing target deterministically. Draw $q$ independent words conditioned on this target and order the sites uniformly. Let $W_0$ record the ordered positions with colors and $W$ also record the digit tuples. For each letter write $w=\prod_{j=1}^q\mu_c(b_j)$. With $\mathcal N=(n)_K\binom K{k_1}$ the number of ordered colored samples, the exact identity is

~~~math
  \ln(\mathcal N\,\mathbb E L^t)
    =(1-\tau)\mathsf H(W_0)
          +\tau\left(\mathsf H(W)+\mathbb E\sum_{\rm letters}\ln w\right).
~~~

Entropies here are in nats. Given the sample each conditioned word has log probability equal to its original log weight minus $\ln L$. This gives the identity. Also $\prod_c u_c^{k_c}\le L\le1$, so the tilt costs $O_t(K)$ in entropy with the laws fixed.

Use the same exchangeable prefix of length $b\le\kappa K$, next-letter law $\pi$ given that prefix, and marginal $\nu$ on position and color. Mark letters of conditional mass at least $\alpha/n$. At position $i$ let $d_i$ be the rank of the vectors $(b_2-b_1,\ldots,b_q-b_1)$ of marked letters of either color. The block entropy deduction (6)–(7) in the cited proof applies unchanged. In detail, the conditional letter entropies through half the word are between $\ln n-O_q(1)$ and $\ln n+O_q(1)$ by the sample entropy bound, distinct sites and exchangeability. The block sum uses just the displayed difference vectors times $x^i$, which still sum to zero. Colors are extra finite letter labels and the probe comparison uses one marked representative per direction at a site. Thus the right side of the identity is at most

~~~math
  K\mathbb E\left[(1-\tau)\mathsf H(\nu)
       +\tau(\mathsf H(\pi)+\mathbb E_\pi\ln w)\right]
           -\tau\sigma\mathbb E\sum_i d_i
           +O_q(\kappa K)+\tau\eta M+o(M)
~~~

at arbitrary fixed probe tolerance $\eta>0$ and sufficiently small $\kappa$ for the chosen cutoff $\alpha$. Exchangeability gives the log weight term exactly.

At a fixed position and color the marked tuples lie in a space of dimension at most $d_i+1$. Project injectively to at most that many coordinates. Summing the weights of the projected digits costs at most one and every other coordinate costs at most $u_c$. Hence the marked weight is at most $u_c^{q-1-d_i}$. Given the color, apply the entropy inequality against these weights to the tuples and then optimize over the position. With $f_c=(k_c-b_c)/(K-b)$, where $b_c$ counts the prefix letters of color $c$, the bracket is at most

~~~math
       \mathsf H(f)+\sum_c f_c\ln\sum_i u_c^{\tau(q-1-d_i)}
                         +O_q(\alpha\ln(1/\alpha)).
~~~

The omitted letters have total mass $O_q(\alpha)$, bounded digit entropy given position and color, and nonpositive log weight. The cost of the omission flag is included in the error. Put $z=\sum_i d_i/(nq)$. The chord bound for the exponential gives

~~~math
       n^{-1}\sum_i u_c^{\tau(q-1-d_i)}
                     \le u_c^{-\tau}\big(z+(1-z)u_c^t\big).
~~~

Use $f_c=k_c/K+O(\kappa)$ after taking out the common $\ln n$, and
$\ln\mathcal N=K\ln n+K\mathsf H((k_c/K)_c)+o(M)$.
Maximize over $z$, take the fixed errors arbitrarily small for each $q$, then let $q$ grow to absorb $-\tau\ln u_c$. This proves (20), including an absent color.

### From a largest atom to the first eigenvalue

Write $P$ for the unrestricted walk and $P_j$ for one symmetric step at label $j$. Choose $0<v<1/4$ fixed and sample an additional uniform set $T$ outside $I$ of size

~~~math
            l=\left\lceil\frac{M-k\ln2}{v}\right\rceil,
 \qquad    Q_T=\prod_{j\in T}\big((1-v)\mathrm{Id}+vP_j\big).
~~~

The two laws are fair bits on $I$ and digits $0,1,-1$ of probabilities $1-v,v/2,v/2$ on $T$. Since $-\ln(1-v)\ge v$, (21) bounds the largest atom of their combined sum by $e^{-M+\delta M}$. Except for an exponentially small fraction of $I$, this holds for all but an exponentially small conditional fraction of $T$, by Markov.

Fix such an $I$ and **any** $B$. Take a nonnegative unit top eigenvector $f$ on $U=V_I+B$ with eigenvalue $r$. On the whole group the steps commute and have Fourier symbols in $[-1,1]$. Jensen with the squared Fourier coefficients of $f$ as probabilities gives

~~~math
 \ln\langle f,Q_T f\rangle
       \ge -v\sum_{j\in T}(1-\langle f,P_j f\rangle)-O(lv^2).
~~~

Indeed $\ln(1-v(1-y))\ge-v(1-y)-O(v^2)$ on that interval. The mean over $T$ of the average step quotient is at least $r-O(k/n)$. We may therefore pick a good $T$ with average at least $r-o(1)$. This choice can be made separately for every $B$.

Every row sum of $Q_T$ restricted to $U$ is at most $|B|2^k e^{-M+\delta M}$. Sum over all centers and all binary words representing vertices, allowing overcounting, and use symmetry of the lazy sum. The row bound controls the Rayleigh quotient. Comparing and using $lv=M-k\ln2+O(v)$ gives

~~~math
           (M-k\ln2)r\le\ln|B|+(\delta+O(v)+o(1))M .                \tag{22}
~~~

We can take $v,\delta$ arbitrarily small before the sequence limit.

### Allowing arbitrary information about the translate

In fact, on the same good samples, let $Y,Z$ have any joint law with $Y-Z\in V_I$ almost surely. For $f=\sqrt{\Pr(Y=\cdot)}$ we have, in nats,

~~~math
        \mathsf I(Y;Z)\ge (M-k\ln2)\langle f,Pf\rangle-o(M).
~~~

Here and below an $o(M)$ random error means that exceeding any fixed positive multiple of $M$ has exponentially small probability. The estimate is uniform over the joint laws.

To prove it let $\pi$ be a strictly positive probability on centers and put $r(y)=\pi(y-V_I)$. For a good $T$ as in (22), averaging the one-translate row bound gives $Q_T r\le c\mathbf1$ with $c=2^k e^{-M+\delta M}$. Let $R$ be the diagonal matrix of $r$. The nonnegative matrix $R^{1/2}Q_T R^{1/2}$ takes the positive vector $\sqrt r$ to at most $c\sqrt r$, so its top eigenvalue is at most $c$ by diagonal similarity and the row sum bound. Thus $Q_T\le cR^{-1}$ in quadratic form order. Taking matrix logarithms preserves this order, directly by integrating $(1+u)^{-1}\mathrm{Id}-(A+u\mathrm{Id})^{-1}$ over $u>0$ and using order reversal of the inverse on positive definite matrices.

Choose a good $T$ for $f$ as before. The same Fourier estimate now bounds $\langle f,(\ln Q_T)f\rangle$ from below. The matrix upper bound gives
$(M-k\ln2)\langle f,Pf\rangle\le\mathbb E[-\ln r(Y)]+(\delta+O(v)+o(1))M$.
Take $\pi$ tending to the marginal of $Z$. For each $y$ of positive mass, the relative entropy of the conditional law of $Z$ given $Y=y$ with respect to its marginal is at least $-\ln\Pr(Z\in y-V_I)$ by support. Averaging proves the claim. In the sharpness setting this lower bound for a quotient at least $\lambda$ is attained to $o(M)$ by (19) at $h=0$, choosing one compatible center at each vertex of the squared top eigenvector law.

### Paying for multiplicity

Use the same lazy product with $I$ empty and $l=\lceil M/v\rceil$. Fix an arbitrary vertex set $U$ with $J=N_\lambda(U)>0$. Take an orthonormal family of $J$ eigenvectors with eigenvalues at least $\lambda$. Averaging over $T$ now gives a good $T$ with **family average** step quotient at least $\lambda-o(1)$. Jensen again, also over the family, gives

~~~math
       J\exp\{-lv(1-\lambda+o(1))-O(lv^2)\}
                \le \mathrm{tr}((Q_T)_{U,U})\le |U|e^{-M+\delta M}.
~~~

The full product is positive semidefinite, so the family contributes at most this trace. Each diagonal entry is the return probability. Sending the tolerances to zero proves the deterministic bound
$\ln J\le\ln|U|-\lambda M+o(M)$ uniformly in $U$.
For $U=V_I+B$ use $|U|\le 2^k|B|$ and combine with (22) to get (18).

### Constructing the eigenvalues

Work at the stated reductions with $D\ln(6n)=o(M)$. A block of length $w\sim t n$, for fixed $0<t\le1$, has log binary count at most $tM+o(M)$ by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). On a uniform sample of $j=O(M)$ labels of this block, the negative log peak of a fair sum is at least

~~~math
                  \min(j\ln2,tM)-\eta M
~~~

except with probability $e^{-\Omega_\eta(M)}$, by the [single-law bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) applied to that interval. Translation of the positions is a dilation. This proves $\ln|V_F|\sim M$ by taking $t=1$.

For any fixed $\zeta>0$ take a uniform sample of $\lceil(1+\zeta)tM/\ln2\rceil$ sites of the block. Its binary sums support a nonnegative unit vector of block walk quotient at least $1-\eta$ except with probability $e^{-\Omega_{\eta,\zeta,t}(M)}$. To see this, expose the sites in order. By the peak bound at $\lfloor tM/\ln2\rfloor$ the Shannon entropy in bits is already at least $(t-\xi)M/\ln2-O(1)$ except with exponentially small probability, for any fixed $\xi>0$. From then on its total realized increase $G$ is at most $(\xi+o(1))M/\ln2$. The [forward estimate after (15)](#after-sampling-many-positions) bounds the predictable sum by $O(\xi M)$ except with exponentially small probability. Each conditional mean dominates the final sum of increments over the remaining sites divided by $w$. Thus the square root of the final law has average step quotient at least $1-O_t(\xi/\zeta)-o(1)$ by the affinity estimate preceding (15). The sampled sites are $o(w)$ in number. Choose $\xi$ sufficiently small.

Fix $\lambda<t<1$ and split $F$ after $w=\lfloor tn\rfloor$ sites. Write $I_1,I_2$ for the two parts of $I$. With exponentially small exceptions $\big||I_1|-tk\big|\le\eta M$. This follows by comparing sampling without replacement to independent block labels, at likelihood ratio at most $e^{O_t(k^2/n)}=e^{o(M)}$, then applying the binomial tail bound. The case $k=0$ is immediate. Complete $I_1$ by a random set $T$ up to the sample size of the preceding paragraph. Conditional on the split sizes the completed sample is uniform. For $\eta$ sufficiently small there is room to complete, and with exponentially small exceptions in $I$ at least one completion works. For that completion put $A=V_{I_1\cup T}$ and $E=V_{I_2}$. Then

~~~math
  \begin{aligned}
    \ln|V_T|&\le (t(1-a)+O(\eta+\zeta))M+O(1),
    \\ \ln|E|&\ge ((1-t)a-O(\eta))M-O(1).
  \end{aligned}
~~~

The second inequality uses the single-law bound on the last block. There is a nonnegative unit vector on $A$ with **full** quotient at least $t(1-\eta)-o(1)$, since the other labels contribute nonnegatively. Choose $\eta$ so this exceeds $\lambda$ by a fixed margin.

Each vertex lies in at most $e^{o(M)}$ of the sets $A+e$, $e\in E$. Indeed two representations give an equality of binary words on disjoint blocks, hence an equality at the unit. Subtract one fixed representation. Each possible difference of early sums, divided by $\beta^w$, is an algebraic integer. At an embedding with $|\beta|\ge1$ its modulus is at most $n$ by the early expression, and at $|\beta|<1$ the same holds by the late expression. The embedding count gives at most $(6(n+1))^D=e^{o(M)}$ differences. Each difference fixes the early value and then the late value in the prime field.

Translate the trial vector by every $e\in E$. For their rank-one projections let $R$ be the sum. We have $`\|R\|\le e^{o(M)}`$ by Cauchy–Schwarz on each support and the multiplicity bound. Let $\Pi$ project onto the eigenvalues at least $\lambda$ on $A+E$. Each trial vector has squared projection at least a fixed positive constant, since all eigenvalues are at most one and its quotient exceeds $\lambda$ by a fixed margin. Hence

~~~math
       |E|\ll\mathrm{tr}(\Pi R)
                  \le \|R\| N_\lambda(A+E).
~~~

Finally take $L$ disjoint translates of $A+E$, with no edges between them. We can do this for $\ln L=O(M)$ since each previous copy rules out at most $(2n+1)|A+E|^2=e^{o(n)}$ centers and $\ln p\asymp n$. The counts add. Taking $L=\lceil e^{hM}/N_\lambda(A+E)\rceil$ and using the $L$ translates of $V_T$ as centers gives

~~~math
 \frac{C_I(\lambda,h)}M
    \le t(1-a)+\big(h-(1-t)a\big)_++O(\eta+\zeta)+o(1).
~~~

First choose $t$ close to $\lambda$ from above, then take the two tolerances small. This proves (19). The use of the two blocks accounts for the transition at $h=(1-\lambda)a$. Below it the unused part of the sample already supplies the required multiplicity.
