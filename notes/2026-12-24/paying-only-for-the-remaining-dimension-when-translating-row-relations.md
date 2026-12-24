# Paying only for the remaining dimension when translating row relations

## How many labels have an equation of bounded height?

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$ its log Mahler measure, and $q\ge2$ an integer. Write $G=\mathbb Z/q$, $K=\mathbb Q(T)$ and $\beta=\alpha^q$. Assume $\ln M(\beta)=qH$. We use labels $0,\ldots,q-1$.

For a row space $U$ over $K$, take its tuple of maximal minors up to common scalar and normalize it to an integral polynomial tuple $`P_U`$ with no common nonunit factor in $\mathbb Z[T]$. Set

~~~math
                 h(U)=\int_{|T|=1}\ln\|P_U(T)\|_2,\qquad h(0)=0
~~~

using normalized circle measure. Call $U$ admissible if every polynomial row $f$ in it satisfies $`\sum_i f_i(\beta)\alpha^i=0`$.

Fix **any** $A\subset G$ of size $m\ge1$ and $u\ge1$. Let $E$ consist of labels $i\notin A$ for which there is an admissible space $`U_i`$ supported on $`A\cup\{i\}`$, with coordinate $i$ occurring, such that

~~~math
       h(U_i)-h(W)\le u(\dim U_i-\dim W)
                           \qquad(W\subseteq U_i).                   \tag{1}
~~~

In particular one may use any single admissible line of height at most $u$ on these coordinates with a nonzero entry at $i$.

**Theorem.** With $`N=|E|`$,

~~~math
                      \boxed{N\le 48mu/H.}                         \tag{2}
~~~

Call a set good if all its nonzero admissible spaces have height greater than $u$ times their dimension. For good $A$, the set $E$ consists of exactly the labels whose addition destroys goodness. Indeed start from any violating space. Whenever (1) fails, pass to a proper subspace with strictly smaller $h(W)-u\dim W$. This remains a nonzero violating space and the dimension decreases, so the process terminates. The final space must use $i$ by goodness on $A$. Thus (2) removes the [remaining square root of a logarithm](the-leading-coordinates-of-two-translated-systems-of-row-relations.md#applying-the-dimension-bound-to-the-height-of-the-relations). It also applies when $A$ is already bad.

At every round, add random translates of the whole family of witnesses. The coordinate labels in the translates of $A$ are the inputs to the equations. Labels in the translates of $E$ are the outputs. An input of a later round can already be an output of an earlier round. The key is to use **all earlier expressions** for these inputs, before charging for disagreements in the new round. The height charge for their common denominators then depends on the dimension left after all earlier equations. Its expectation decreases exponentially.

## The spaces after each round

Assume $N>0$. Fix witnesses as in (1), set $k=\lceil q/N\rceil$ and $b=km$. In each round draw $k$ independent uniform shifts in $G$, independently of all earlier rounds. The row translation by $g$ moves label $i$ to $i+g\bmod q$ and multiplies the entry by $T^{\lfloor(i+g)/q\rfloor}$. The [translation argument](expressing-one-more-residue-class-by-several-translated-relations.md#one-equation-for-each-new-label) preserves admissibility, heights and (1).

Let $`B_j`$ be the union of the translates of $A$ through round $j$ and $`C_j`$ the union of the translates of $A\cup E$. Write $`V_j`$ for the sum of all translated witnesses, and set

~~~math
      R_j=V_j\cap K^{B_j},\qquad
      d_j=|C_j|-\dim V_j=|B_j|-\dim R_j .
~~~

Coordinates off an indicated set are set to zero in a row space. The equality holds since every external output in $`C_j\setminus B_j`$ has a row supported on itself and $`B_j`$ with entry one at the output. Start with empty sets and zero spaces. All these spaces and dimensions are defined without any assumption about successful specialization of the sums.

We first prove

~~~math
                 \mathbb E d_j\le b j e^{1-j}\quad(j\ge1).         \tag{3}
~~~

Take the column kernel of the original family on $A\cup E$. It has dimension at most $m$. Its possible leading coordinates, minimizing $`q\,\mathrm{ord}_{T=0}(y_i)-i`$ on nonzero columns, form a set $S$ of size at most $m$ by the [leading coordinate lemma](the-leading-coordinates-of-two-translated-systems-of-row-relations.md#a-dimension-bound-with-missing-coordinates). In fact the size of this set always equals the dimension, and a shift by $g$ translates it by $g$, since columns have the reciprocal wrap factors.

A leading coordinate in the column kernel on $`C_j`$ belongs to at least one of the $jk$ translated domains. In every such domain containing it, restriction preserves this leading coordinate, so it must lie in the corresponding translate of $S$. For any one label, the probability that one shift either misses that label or allows it as a leading coordinate is at most $1-N/q$. The probability of missing it is $1-(N+m)/q$. Independence therefore gives

~~~math
 \mathbb E d_j\le q\big[(1-N/q)^{jk}-(1-(N+m)/q)^{jk}\big]
              \le jkm(1-N/q)^{jk-1}\le bj e^{1-j}.
~~~

Write $`Z_j=|B_{j+1}\setminus C_j|`$ for the number of entirely new inputs. Each of at most $b$ input occurrences in round $j+1$ misses the old domains with probability at most $e^{-j}$, so

~~~math
                \mathbb E Z_j\le b e^{-j}\quad(j\ge0).            \tag{4}
~~~

## Using all old expressions for new inputs

The new inputs already covered are $`D_j=(B_{j+1}\setminus B_j)\cap C_j`$. First enlarge $`R_j`$ to

~~~math
             R_j^+=V_j\cap K^{B_{j+1}}.
~~~

This adds one row for each $`a\in D_j`$, expressing $a$ on $`B_j`$, and no other independent row. For each $a$ all previous expressions agree modulo $`R_j`$ by definition. The codimension of $`R_j^+`$ on $`B_{j+1}`$ is $`d_j+Z_j`$.

We use the [local costs of one witness](expressing-one-more-residue-class-by-several-translated-relations.md#one-equation-for-each-new-label) and recall the details relevant here. At each integral irreducible $\pi$ other than $T$, the cost $`z_i(\pi)`$ is a nonnegative integer bounding the denominator valuation of some expression normalized to entry one at $i$. At almost every point on the circle, $`z_i`$ is half the log of one plus the squared least norm of the remaining entries, varying the expression at that point. With integration meaning sum with weights $\ln M(\pi)$ at the irreducibles and normalized integration on the circle, (1) gives $`\int z_i\le u`$. These costs are unchanged under translation. The denominator bound comes from a pivot minor containing $i$, and the integral estimate from subtracting the height of the slice of $`U_i`$ with coordinate $i$ zero. Neither requires goodness of $A$.

At each place take $z$ equal to the entry of rank $\lceil N/2\rceil$ among the $`z_i`$, in increasing order. Thus $\int z\le2u$. For a previous output $a$ define $`p_j(a)`$ to be the integral of the positive excess over $z$ of the least cost among previous expressions for $a$. Define it as zero if there are no hits. Put $`P_j=\sum_{a\in D_j}p_j(a)`$. For each fixed $a$, its hit count $X$ through round $j$ has law $\mathrm{Bin}(jk,N/q)$. Conditional on $X=l>0$, the $l$ sources are independent uniform members of $E$. Pointwise the positive excess is at most the first cost times the indicator that the other $l-1$ costs exceed the threshold. Thus

~~~math
   \mathbb E p_j(a)\le 2u\,\mathbb E 2^{-X}
          =2u(1-N/(2q))^{jk}\le 2u e^{-j/2}.
~~~

Summing over the independent new input occurrences before any exclusions gives

~~~math
                      \mathbb E P_j\le2ub e^{-j/2}.                \tag{5}
~~~

Now apply the [height estimate for multiple expressions (9)](expressing-one-more-residue-class-by-several-translated-relations.md#estimating-the-height-from-all-the-available-expressions) with $`R=R_j`$ and outputs $`D_j`$. Its proof only needs the agreement modulo $`R_j`$ already noted and the inclusion of all old slices in $`R_j`$. We get

~~~math
        h(R_j^+)\le h(R_j)+2u d_j+
                 \tfrac{d_j}2\ln(1+b/d_j)+P_j .                   \tag{6}
~~~

Use zero for the logarithmic term at zero. The numerator $b$ in the logarithm is important. Indeed in the wedge calculation each minor can use at most $`d_j`$ old input columns beyond the pivots for $`R_j`$. At each irreducible we therefore pay at most $`d_j`$ times the threshold and the sum of excesses. On the circle the matrix of expressions projected off $`R_j`$ has rank at most $`d_j`$ and **only $`|D_j|\le b`$ rows**. After scaling down by the exponential of the excess on each row its squared Frobenius norm is at most $b e^{2z}$. The arithmetic-geometric mean bound for the volume gives the logarithmic term in (6) and at most $`d_j z`$ beyond the excesses.

## Charging the remaining rank increases

We use the [specialization inequality (4)](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization). Height is submodular under sum and intersection. For a sum of two admissible spaces that fails to be admissible there is an extra charge at least $qH$ on the sum side. Intersecting with a coordinate subspace cannot increase height.

Suppose $`V_j`$ is admissible. Then $`R_j^+`$ is admissible. We can reach $`R_{j+1}`$ from $`R_j^+`$ paying at most

~~~math
                       2u(d_j+Z_j-d_{j+1})                         \tag{7}
~~~

beyond (6), with specialization guaranteed if the resulting total upper bound is strictly below $qH$. To see this, first add the slices of all new witnesses at zero output. If $R$ is the current space and $U'$ the slice of a witness $U$ giving rank increase $t\ge1$, then

~~~math
       h(U')-h(R\cap U')\le h(U)-h(R\cap U')\le u(t+1)\le2ut .
~~~

Next add any witnesses with output in $`B_{j+1}`$. Their slices are present, so each nontrivial addition costs at most $u$ for one new dimension by (1). For any outside output, if two expressions disagree modulo the current space on $`B_{j+1}`$, adjoin both witnesses and intersect back with that coordinate subspace. The two additions cost at most $2u$ in total and the net rank increase is one. The same budget covers the temporary sum before intersecting. Repeat until there is agreement everywhere. We have obtained exactly $`R_{j+1}`$, since the remaining expressions, one per external output, are independent modulo the inputs and complete the span of all witnesses. The rank increase from $`R_j^+`$ is $`d_j+Z_j-d_{j+1}`$, proving (7).

If $qH>u$, each remaining expression can be chosen regular at $\beta$, since the cost bound $`\int z_i\le u`$ forces denominator valuation zero at the minimal polynomial of $\beta$. Thus admissibility of $`R_{j+1}`$ implies admissibility of $`V_{j+1}`$. In any polynomial row subtract the expressions times the output entries. The remainder lies in $`R_{j+1}`$ and is regular at $\beta$, so denominators nonvanishing there may be cleared for specialization.

## Summing the charges

Let $W$ be the sum over all $j\ge0$ of the nonnegative charges on the right of (6) beyond $`h(R_j)`$, together with (7). The latter terms telescope to at most $`2u\sum_j Z_j`$. From (3) and (4),

~~~math
     \sum_j\mathbb E d_j<3b,\qquad
     \sum_j\mathbb E\sqrt{b d_j}<7b,\qquad
     \sum_j\mathbb E Z_j<2b .
~~~

For the second bound use Jensen and sum $b j e^{(1-j)/2}$ over $j\ge1$. As $\tfrac d2\ln(1+b/d)\le\sqrt{bd}$, (5) now gives

~~~math
           \mathbb E W \le 6ub+7b+6ub+4ub\le23ub .
~~~

If $qH>23ub$, then $qH>u$ and with positive probability $`W<qH`$. Along any such realization all $`V_j`$ are admissible by induction. Yet with probability one every shift occurs eventually, so eventually $`C_j=G`$ and no leading coordinate is possible. Indeed every label then belongs to a translate of $(A\cup E)\setminus S$, which is nonempty. Thus $`V_j`$ is then the full space, which is inadmissible. This contradiction proves $qH\le23ub$. Since $k\le2q/N$, it implies (2).

## Random rows at the scale of the log measure

Sample $m$ distinct labels uniformly without replacement and keep each unless it spoils goodness of the kept labels. The number $D$ discarded is stochastically dominated by

~~~math
            \mathrm{Bin}\left(m,\min\left(1,\frac{96mu}{qH}\right)\right)
                                                                    \tag{8}
~~~

when $`0<H\le1`$. Indeed a singleton is good, and for $m\le q/2$ the conditional rejection probability after every history is bounded by (2) divided by at least $q/2$. Couple each decision by a fresh uniform random number. For $m>q/2$ the displayed bound is automatic.

For $`mu<qH`$ the [lattice transfer on a good set](expressing-one-more-residue-class-by-several-translated-relations.md#greedy-sampling-and-the-prime-cycle) gives, simultaneously on every finite subset $J$ of the retained rows of nonnegative positions,

~~~math
    \ln\left|\sum_{i\in J}\{0,\alpha^i\}\right|
       \ge (\ln 2-\epsilon(u))|J|,\qquad
    \epsilon(u)=\tfrac12e^{-u}-\ln(1-\exp(-e^u/(4\pi\mathrm e))).
~~~

Here we used the [explicit Gaussian error](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels). Otherwise we may discard the entire sample consistently with (8).

For example take $u=6$ and $m\le qH/(1000u)$. Except with probability exponentially small in $m$, at least half the sampled labels work together at rate greater than $0.69$ on **every** such subset. The scale $qH$ for a fixed positive rate is optimal up to absolute constants in this infinite-row statement. Indeed, for any $s$ labels supporting rate $c>0$, take the first $w$ sites on each of the $s$ rows. By [embedding packing](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction) the count is at most $e^{qwH}(1+2qw)^{\deg\alpha}$. Divide logs by $w$ and let $w$ tend to infinity to get $cs\le qH$.

## Returning to the original cyclic group

Let $p>2^{n-1}$ be an odd prime and $x$ of order at least $n$ modulo $p$. For $2\le Q\le n/2$ exclude $O(\ln n/\ln Q)$ primes $q$ in $[Q,2Q]$. Use positions in $[0,n)$ and the same random sampling of $m$ rows at any remaining prime stride $q$. We may discard $D$ rows with

~~~math
             \boxed{\displaystyle
             \frac{\mathbb E D}m\ll
                  \frac m q\left(\frac{\ln n}{\ln\ln n}\right)^3.}    \tag{9}
~~~

Every subset $J$ of sites on the retained rows has at least $`2^{|J|/68}`$ distinct ordinary sums modulo $p$.

Indeed use the [common lift and prime exceptions](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle) as in the [previous transfer](the-leading-coordinates-of-two-translated-systems-of-row-relations.md#returning-to-the-prime). If some mask fails the desired bound, the lift has $`0<H\le1`$, $H\gg(\ln\ln n/\ln n)^3$, with transfer loss at most $0.000006$ per site. Thus (8) with $u=6$ gives (9), even with binomial domination using the right side times an absolute constant capped at one as the success parameter. If the full word has log support $o(n)$ the transfer loss tends to zero. In this case the rate in natural logs can be raised to $\ln2-o(1)$ by multiplying the bound (9) by any prescribed factor tending to infinity and letting $u$ increase accordingly.

Under the [additional hypotheses for exact injectivity](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs), use $u=(C+1)\ln n$ with $C\ge1$ fixed. All the sums with digits $0,\ldots,\lfloor n^C\rfloor$ on the retained rows are distinct at the expense of an extra factor $`O_C(\ln n)`$ in (9). This follows by the same [norm test](expressing-one-more-residue-class-by-several-translated-relations.md#greedy-sampling-and-the-prime-cycle), since the length of a nonzero relation on good rows would have to exceed $e^u$.

Estimate (9) still retains only a vanishing guaranteed fraction of all rows when one needs a uniform constant rate. A fixed positive fraction uniformly over the original prime inputs would imply the full exponential growth assertion, which remains open.
