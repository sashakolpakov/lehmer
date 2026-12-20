# The entropy of arbitrary local polynomial directions

A single multiplier on the whole interval can be divided out of a sum. Here we allow a different polynomial multiplier at every position. The lower bound counts the rank of the polynomials **before evaluation**. In particular at $m$ distinct sites one may use an arbitrary mixture of $1+\beta$ and $1-\beta$ and still count all $m$ sites.

The proof uses translation and submodularity on spaces of coefficient vectors. A space with the largest possible shortfall, chosen to have as large a rank as possible among such spaces, would have nearly the same pivot set as all of its short translates. This makes almost every block nearly full or nearly empty. We use a bounded number of polynomial multipliers to produce a common scalar test on all the nearly full blocks.

## The rank bound

Let $\beta$ be nontorsion algebraic units of degree $d$ with $H=\ln M(\beta)\to0$, $M=nH$ and $d\ln(6n)=o(M)$. Let $\mathcal P$ be a fixed finite list of rational polynomials. At each position $0\le i<n$ take **any** sublist, giving a list $\mathcal V$ of the polynomials $T^i P(T)$ used there. Let $R$ be the dimension of their rational linear span in $\mathbb Q[T]$.

Independently for each list entry $v$ draw a Poisson number $N_v$ of offers of mean $\delta H/p$. Reveal these counts. Accept each offer independently with probability $p=e^{-L/\delta}$, and let $X$ be the sum of $v(\beta)$ over all accepted offers, counted with multiplicities.

**Theorem.** Given $\epsilon>0$, on a further subsequence of every subsequence there is a fixed $L>0$ such that for every sufficiently small fixed $\delta>0$, at all sufficiently late units, uniformly in all the sublists,

~~~math
             \boxed{\displaystyle
             \mathsf H(X\mid N)\ \ge\ HR-\epsilon M .}                \tag{1}
~~~

The error is on the full interval scale. In particular if we take one polynomial per selected site and all have nonzero constant term, the lowest nonzero exponents are distinct. Hence $R$ is the number of selected sites. This also works with a common lowest power or common degree, by taking pivots from the appropriate end.

The [scalar probe theorem](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) gives (1) for monomials. The [integer direction comparison](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) permits rational changes of basis within a fixed list. The issue here is that the number of distinct positions tends to infinity.

## Choosing the scales in a possible counterexample

Suppose (1) fails on a sequence with no further subsequence satisfying the assertion. Apply the scalar probe theorem first, with accuracy $\epsilon_0$ strictly between zero and $\epsilon/4$, and pass to its subsequence. Let $L_0$ be the scalar constant. We may take $0<\epsilon<1$.

For each integer $j$ take $L_j\to\infty$, with $L_j>L_0$, and choose a sufficiently small fixed $\delta_j<1/j$ for which (1) fails infinitely often at $L_j$. Otherwise this subsequence would already work. Put

~~~math
     p_j=e^{-L_j/\delta_j},\qquad
     t_j=\delta_j H_j/p_j,\qquad
     t'_j=(L_0/L_j)t_j .
~~~

Choose a violating unit and assignment at index $j$, successively far enough out that the scalar theorem holds there on **every** subset at offer intensity $t'_j$ and acceptance probability $p_j$. Indeed its sparsity parameter is $\delta'_j=L_0\delta_j/L_j$, and $e^{-L_0/\delta'_j}=p_j$. Here $H_j,n_j,M_j$ refer to the chosen input. We have $M_j\to\infty$. We may take $n_j\to\infty$ as rapidly as needed.

For a scalar probe on one missing axis at rate $t'_j$, the entropy of all its acceptance bits given its count is at most

~~~math
              t'_j h_2(p_j)\le (L_0+1) H_j ,                       \tag{2}
~~~

where $h_2$ is binary entropy in nats. The independence of this constant from the block widths used later is important.

## Entropy of a block subspace

Fix an arbitrary positive integer $w$. Partition the coefficient indices $[0,n_j)$ into intervals of length $w$ starting at zero, allowing a shorter final interval. On each interval take any rational subspace from a **fixed finite collection** on those coordinates, translated to that interval. Their direct sum is denoted by $U_j$. Choose a fixed basis per type. On these basis vectors form the probe experiment at probability $p_j$, with mean count $u$ for each vector and separately for its negative. Write $f_j(U_j,u)$ for its conditional entropy given the counts.

Pass to a subsequence on which the following quantities exist,

~~~math
 \begin{aligned}
       r(U)&=\lim_j \dim U_j/n_j ,
    \\ F(U)&=\lim_{\lambda\downarrow0}\ \lim_j
                    f_j(U_j,\lambda t_j)/M_j .
 \end{aligned}                                                       \tag{3}
~~~

Use positive rational $\lambda$ and diagonal selection. Monotonicity gives the outer limit. Multiply every vector by a fixed common integer to clear denominators, without changing the entropy. Given counts with total $Z$, the sum has integer coefficient norm in $\ell^1$ at most $C Z$ for a fixed $C$. The [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives a log support bound $M_j+d_j\ln(6(1+C Z))$. We choose the violating indices above also with $t_j\le1$, possible since $\delta_j,p_j$ are fixed before the unit is chosen. Then $\mathbb E Z=O_\lambda(n_j)$ and Jensen gives $0\le F(U)\le1$. The same definition works for bounded lists of generators per block drawn from fixed finite collections.

For a signed source list let $f(u)$ be the conditional entropy and let $Z'$ be a probe on a target list at rate $u'$, with the same coin probability. Suppose that after multiplying the entire target list by one nonzero integer, each target vector is a sum of at most $C$ signed source vectors and each signed source vector occurs at most $C$ times in all such expressions. If the targets are rational combinations within fixed finite block types, this holds for some fixed $C$. Then

~~~math
              \mathsf H(Z'\mid N')\le (1+C^2u'/u)f(u).             \tag{4}
~~~

Indeed multiplying the target does not change its entropy. Add its probes independently to the source. The sum has conditional entropy at least that of the target by revealing the source bits. For the increase, charge each target coin at its initial information gain against the source. The sum of these gains, one per target direction, is at most $C f'(u/C)$, where the prime denotes differentiation. Split the source noise into $C$ independent parts, reveal their counts, and use one part per summand of the direction. The separate outputs with the same new coin determine the summed output and are independent given that coin and the counts. Their information gains therefore add to an upper bound. Pooling the counts is sufficient for the law of the total noise. Sum over all directions, using the multiplicity bound and the [Poisson derivative formula](sparse-entropy-after-revealing-the-available-positions.md#charging-the-gains-to-the-list-of-available-positions). This derivative is nonincreasing by independent addition, so $C f'(u/C)\le C^2 f(u)/u$. Multiplying by $u'$ proves (4).

Taking $u=\lambda t_j$, $u'=\lambda' t_j$, then letting $\lambda'$ tend to zero before $\lambda$, proves that (3) is independent of the rational generating lists. It is monotone under inclusion within common blocks. The same comparison applies if the target has just one sign. Conversely if $g(u)$ uses one prescribed sign per entry and $f(u)$ uses both, then

~~~math
                        2g(2u)\ge f(u)+g(u).
~~~

For three independent copies $A,B,C$ of the first experiment, the pair $(A+C,B+C)$ determines $A-B$ and retains at least the entropy of $C$ after this difference is given. Condition throughout on the three lists of counts. Hence the one-sign and two-sign experiments give the same $F$, after further extraction if needed.

For two spaces on common fixed blocks we have

~~~math
        F(U+V)+F(U\cap V)\le F(U)+F(V).                              \tag{5}
~~~

To see this choose a common basis of the intersection and extend it separately to bases of the two spaces. The union of these bases, using the common vectors once, is a basis of the sum. For independent probes the entropy gain of adding the last group of directions decreases under independent addition of the other group. This holds given all counts and proves (5) by the basis invariance. All four spaces still have only finitely many block types. We can also regroup any fixed number of consecutive blocks without changing $F$ or $r$.

## A space of nearly largest shortfall

Consider the closure in $[0,1]^2$ of the pairs $(r,F)$ attained as in (3), allowing arbitrary subsequences of the chosen examples and arbitrary fixed block widths and finite collections. Let $D$ be the largest $r-F$ in this compact set and $`r_*`$ the largest first coordinate among the maximizers. We have

~~~math
                              D\ge 3\epsilon/4 .                   \tag{6}
~~~

Indeed take the violating lists in (1) and drop generators crossing boundaries of blocks of a fixed large width $w$, including the right end. At most $O_{\mathcal P}(n_j/w+1)$ generators are dropped, so the rank fraction decreases by less than $\epsilon/4$ for $w$ sufficiently large. Their removal can only lower the one-sign entropy. The remaining lists use finitely many types. Take subsequences giving (3) for them and use the one-sign identity and monotonicity in $\lambda$ for $0<\lambda\le1$.

Fix a small $\gamma>0$. By compactness choose $\tau>0$, smaller than $\gamma$, such that every pair with $r-F\ge D-3\tau$ has $`r\le r_*+\gamma`$. Choose an actual sequence of spaces $U$ of some fixed width $w$ with

~~~math
                    r(U)>r_*-\gamma,\qquad r(U)-F(U)>D-\tau .
~~~

Write $P_j$ for the pivot set of $U_j$ in order of increasing coefficient index, using the lowest nonzero coordinate for each pivot. For every fixed integer $a\ge1$,

~~~math
             \limsup_j |(P_j+a)\setminus P_j|/n_j\le 3\gamma .      \tag{7}
~~~

To prove this, group the small blocks into blocks of length $B$, a sufficiently large fixed multiple of $w$. Before shifting by $a$, drop the final $\lceil a/w\rceil$ small blocks of each group, also dropping the last partial group if needed. The rank loss divided by $n_j$ is at most $(w+a)/B+o(1)<\tau$ eventually. The shifted space $V_j$ is now supported within the same large blocks as $U_j$. Its entropy does not exceed that of $U_j$ since we deleted whole summands and multiplication by $\beta^a$ is injective. Thus $r(V)-F(V)\ge D-2\tau$ after extraction of limits. By (5) and the dimension identity, the sum of the shortfalls of $U+V$ and $U\cap V$ is at least $2D-3\tau$. Neither can exceed $D$. In particular $`r(U+V)\le r_*+\gamma`$. Every distinct pivot supplied by either space counts towards the dimension of the sum, as vectors with distinct leading coordinates are independent. Restoring the dropped pivots costs at most $\tau$ in normalized size. This proves (7), since we may start with a subsequence attaining its limsup.

We will also use **any fixed rational polynomial** $P\ne0$ in place of $T^a$. Drop enough terminal small blocks to fit its degree as in the proof of (7). The same estimates give, for the image $V$ of this trimmed space,

~~~math
        r(U+V)-r(U)\le2\gamma,\qquad r(V)-F(V)\ge D-2\tau .         \tag{8}
~~~

Indeed the shifted pivot comparison is unnecessary here. Multiplication by $P$ preserves formal dimension and multiplication by $P(\beta)$ preserves entropy. The latter factor is nonzero eventually since $d_j\to\infty$ by finiteness of monic polynomials of bounded degree and bounded measure and the positive log measure assumption. For any fixed finite collection of multipliers, one can use the same large blocks, trimming the same number of terminal blocks. We will need a bound on the **number** of multipliers independent of $w$.

## A finite polynomial spanning lemma

Write $E_b=\mathbb Q[T]_{\lt b}$ for polynomials of degree less than $b$. Fix $w$ and a finite collection of subspaces of $E_w$. There exists a nonzero $Q\in\mathbb Q[T]$ such that for every sufficiently large multiple $b$ of $w$ there are at most **72** nonzero rational polynomials $P_a$ of degree less than $6b$ with the following property. For every direct sum $W\subset E_b$ formed from these subspaces on successive $w$-blocks, if $\dim W\ge 99b/100$, then

~~~math
               \boxed{\displaystyle
                 T^b Q E_b\ \subseteq\ \sum_a P_a W .}             \tag{9}
~~~

The right side denotes a sum of linear spaces. Both $Q$ and the $P_a$ are common across all such $W$. Their degrees and coefficient heights may depend on the block types and sizes.

### Small recurrence factors

For any one block type $V\subset E_w$ of codimension at most $w/10$, consider the monic rational polynomials $C$ of degree $1\le s<w/3$ with $C(0)\ne0$ for which the image of $V$ modulo $C$ has dimension less than $s/4$. Select successively pairwise coprime such polynomials. As long as their total degree $l$ is at most $w$, the remainder map on $E_w$ to the sum of their quotient spaces is onto by the Chinese remainder theorem. Its image on $V$ has dimension at most $l/4$, hence $3l/4\le w/10$. Each next degree is less than $w/3$, so the total cannot jump past $w$ and the selection must stop.

Take $Q$ to be the product of all selected polynomials across all qualifying types raised to the power $w$, using $Q=1$ for an empty list. For every monic rational $C$ of degree $1\le s<w/3$ with $C(0)\ne0$ **coprime to $Q$**, the image of any qualifying $V$ has dimension at least $s/4$. The same holds for $W$ in (9) since it contains a shifted qualifying block and $T$ is invertible modulo $C$.

For $w/3\le s<b$ the image of $W$ modulo any such monic $C$ with $C(0)\ne0$ has dimension at least $s/4$ regardless of $Q$. For $s\le w$ use one qualifying block, losing at most $w/10$ dimensions compared to all its monomials. For $s>w$ put $l=w\lfloor s/w\rfloor>s/2$. Partition the $b$ positions into full intervals of length $l$ and a remainder. The full intervals cover at least half the positions. At least one has rank at least $0.98l$ since their total codimension is at most $b/100$. Its image retains this rank by $l\le s$ and invertibility of $T$.

### Choosing the multipliers over the rationals

We use the following elementary parameter count. Suppose a family of rational matrices on $E_a$ is given by rational functions of $h$ rational parameters on their domains of definition. We may pick $m$ nonzero vectors in $E_a$ that lie in no common kernel of a matrix in this family of rank at least $r$, provided $mr>h$. In fact on each chart with an invertible $r$ by $r$ minor, such tuples in the kernel are given using at most $h+m(a-r)$ parameters, by solving for $r$ coordinates per vector. Their $ma$ coordinates satisfy a nonzero polynomial relation over $\mathbb Q$ by algebraic dependence. To see this directly, take monomials of bounded degree in the rational functions and clear denominators. As the degree bound grows the number of monomials eventually exceeds the dimension of the polynomial space in the parameters of the resulting degree. Avoid the finitely many resulting zero sets by choosing rational coordinates, possible since the rationals are infinite. One can do this simultaneously for finitely many families. All ranks below are integers, so lower bounds on rank can be rounded up.

Take $b>\deg Q$. For a rational linear functional $y$ on $E_{7b}$, consider

~~~math
             E_{6b}\longrightarrow W^*,\qquad
                  P\longmapsto (v\mapsto y(Pv)).
~~~

There are $7b$ parameters for $y$. Choose 40 polynomials in $E_{6b}$ so that if $y$ annihilates all 40 products with $W$, the displayed map has rank less than $b/4$. This is possible by $40b/4>7b$, simultaneously over the finite list of $W$.

In that case the transpose has a nonzero kernel vector $A\in W$, since $\dim W>b/4$. Thus $y(T^i A)=0$ for $0\le i<6b$. Writing $A$ as a power of $T$ times a polynomial of nonzero constant term, we see that the sequence $y_i=y(T^i)$ on $[b,5b)$ agrees with a rational two-sided sequence $u$ satisfying a recurrence of order less than $b$. Indeed start at the lowest exponent of $A$, use the equations forward for $6b$ steps and extend in both directions by the two nonzero end coefficients. For a monomial the stated interval is zero. Write $S$ for shift, $`(Su)_i=u_{i+1}`$.

For a nonzero two-sided sequence $u$ with minimal monic recurrence $C$ of degree $s<b$, consider

~~~math
            E_b\longrightarrow W^*,\qquad
                P\longmapsto \left(v\mapsto(P(S)v(S)u)_b\right).
~~~

Its rank is the dimension of $W$ modulo $C$. Indeed the transpose kills $v$ precisely when $v(S)u$ vanishes for $b$ consecutive entries. This sequence satisfies the same recurrence with nonzero end coefficients, so it vanishes everywhere precisely when $C$ divides $v$. All such matrices are described using $2s$ parameters, the coefficients of $C$ other than the leading one and $s$ initial values. Choose 16 polynomials $P\in E_b$ simultaneously avoiding all these kernels of rank at least $s/4$ over all $1\le s<b$ and all $W$, using $16s/4>2s$.

Add to our initial 40 multipliers both $T^b P$ and $T^b QP$ for each of these 16 choices. Suppose $y$ annihilates every resulting product with $W$. The latter tests apply respectively to $u$ and to $Q(S)u$, since all indices used lie in $[b,5b)$. If $u\ne0$, the first tests force its order $s$ to be less than $w/3$ by the rank bound. Then $Q(S)u$ is either zero or has minimal recurrence $C/\gcd(C,Q)$ of positive degree less than $w/3$ and coprime to $Q$. Indeed $Q$ includes every one of its irreducible factors to multiplicity at least $w$. In the nonzero case the second tests contradict the small recurrence rank bound. Hence $Q(S)u=0$ in every case. This says that $y$ vanishes on $T^b Q E_b$. Rational linear duality proves (9).

## Closing the rank bound

Return to the near maximizer $U$ and take a fixed $b$ as in (9) for its $w$-block types. In each full $b$-block $I$ let $p_I=|I\cap P_j|$, its rank there. By (7),

~~~math
          \limsup_j\frac1{bn_j}\sum_I p_I(b-p_I)\le6\gamma .        \tag{10}
~~~

Indeed the sum counts pairs of a pivot and a missing pivot at distances $1,\ldots,b-1$ within a block. Both signs of each shift have the same full-line count of shifted pivots outside the original pivot set. Thus the rank lost in discarding blocks with $p_I<0.99b$ is at most $600\gamma n_j+o(n_j)$. The choice of $b$ may depend on $U$. The bound in (7) is independent of this choice.

Use (8) for all the multipliers of (9), grouping into common large blocks of fixed length a multiple of $b$. Trim the last six $b$-blocks of each group and the final incomplete group, taking the group size large enough that the lost rank fraction is less than $\tau$. Denote the resulting images by $V_a$ and put $Z=U+\sum_a V_a$. Take common subsequences for all limits including partial sums and their intersections. Then

~~~math
      r(Z)\le r(U)+144\gamma,\qquad
      r(Z)-F(Z)\ge D-145\tau .                                      \tag{11}
~~~

Indeed rank increments decrease under inclusion. For the shortfall, (5) and the dimension identity show that each addition lowers it by at most $2\tau$, since the intersection has shortfall at most $D$ and (8) applies.

By (9), $Z_j$ contains $T^b Q$ times every coordinate monomial on all the retained blocks with $p_I\ge0.99b$. These directions are simultaneously present because the original space is a direct sum over blocks. Their number divided by $n_j$ has lower limit at least $r(U)-600\gamma-\tau$. The scalar theorem on this set of axes applies at intensity $t'_j$, since multiplying by $\beta^b Q(\beta)$ is injective eventually. Compare with the signed probes on $Z_j$ at intensity $\lambda t_j$ by (4). The coefficient $C$ can be large but is fixed, and $t'_j/(\lambda t_j)\to0$ for every fixed $\lambda>0$. Therefore

~~~math
              F(Z)\ge r(U)-600\gamma-\tau-\epsilon_0.
~~~

Combining with (11) gives $D\le\epsilon_0+744\gamma+146\tau$. We could take $\gamma$ arbitrarily small and $\tau<\gamma$, contradicting (6). This proves (1).

Notice that filling each missing pivot separately at a small probe intensity would not by itself justify this argument. In (4) the cost of making a full block basis from those added probes could grow with the block width. The fixed number of images in (9) is what keeps the error in (11) independent of that width.

## Several output coordinates

For any fixed vector dimension $h$, (1) holds as stated for a fixed finite list of rational polynomial vectors, with $R$ their shifted span dimension in $\mathbb Q[T]^h$. To see this in the same contradiction proof, take $\epsilon_0<\epsilon/(4h)$ at the initial extraction. On that sequence every scalar space satisfies $F(U)\ge r(U)-\epsilon_0$ by the maximal shortfall argument, which uses only the scalar probe bound after (6) and gives $D\le\epsilon_0$.

As above drop generators crossing a fixed large block boundary at total rank cost less than $\epsilon n_j/4$. Take a basis in each block by elimination in order of output coordinates, ordering powers within each coordinate. Group its rows by first nonzero output coordinate. For each group the projections to that coordinate are independent as formal polynomials within each block. Read the actual output coordinates in order. In the chain rule at each coordinate reveal also the coins in all earlier groups, which determine the previous outputs. What remains at this coordinate is precisely the scalar experiment on its projected group. Thus the sum of the scalar lower bounds gives at least the retained rank fraction minus $h\epsilon_0$ in (3). The comparison (4) and the change of signs use only addition and hold unchanged for vectors, so this contradicts a violation as before.

The estimate is conditional on the small-measure sequence. It supplies a common rank calculation when local polynomial choices vary arbitrarily between sites. Proving that the sequence itself is impossible remains open.
