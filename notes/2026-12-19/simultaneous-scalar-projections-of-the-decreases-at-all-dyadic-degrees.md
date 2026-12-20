# Simultaneous scalar projections of the decreases at all dyadic degrees

Take a winner of the [one-stride experiment](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle) separately at every dyadic degree. All the winning collision patterns can be realized together at one larger prime. Whenever a decrease exceeds the uncertainty of the height estimate, its new field has a conjugate of large degree **over the compositum of all the earlier fields**. In fact almost every conjugate works, with summable exceptional fractions.

Consequently ordinary sets of binary readings measuring these decreases add with small fibers for **all scalar coefficients**. The total normalized loss on any selection of scales from $a$ onward is at most $O(a^{214}2^{-a})$, independently of the last scale and the coefficients. This gives an upper bound on the cumulative decrease by the log support of any one such projection. The [same estimate for sums and products](#the-same-estimate-for-arbitrary-sequences-of-sums-and-products) allows the operation to change at every index. No uniform bound on the support after normalization is proved here.

## A common prime for all the lists

For $D_j=2^j$ use the early list and the doubled list of the cited experiment. Explicitly put

~~~math
   w_j=8D_j(j+1),\qquad q_j=\text{first prime greater than }D_j^2,
                 \qquad n_j=32q_j D_j(j+1).
~~~

Use a prime of $n_j$ bits and an element of order at least $n_j$. Require a subset collision on the powers through exponent $w_j-1$. Let $m_j$ be the smallest integer $m$ allowing such a pair with a subset collision also on

~~~math
             (2^l x^{q_j i})_{0\le i\le D_j,\ 0\le l\lt m}.
~~~

Write $T_j=m_j(\ln2)/q_j$. Fix a cap $\tau=(\ln2)/256$ and put

~~~math
        t_j=\min(\tau,T_j),\qquad
        b_j=\max(0,\ln(t_{j-1}/t_j)).
~~~

The cap ensures a native binary lower bound with coefficient one at each positive decrease. Under failure it is eventually inactive.

Fix a sufficiently large absolute starting index $j_0$. At **each** index $j_0\le j\le J$ choose an arbitrary winning pair. Keep the two equality partitions on its early list and its doubled list through $m=q_j$. Put

~~~math
            N=2^{J^2},\qquad L=2^{2J},\qquad
            l_j=\left\lfloor L b_j/t_j\right\rfloor .
~~~

These are finite calculations. Even the floors can use integer comparisons since $t_j/\ln2$ is rational and $t_{j-1}/t_j$ is rational.

**Theorem.** For all sufficiently large $J$, at $2^{N-o(N)}$ different $N$-bit primes there exist multipliers $y_j$ of order at least $N$ realizing all the chosen partitions. Write

~~~math
             A_j=\left\{\sum_{v=0}^{l_j-1}e_v y_j^v:
                          e_v\in\{0,1\}\right\}
~~~

and take $`A_j=\{0\}`$ at length zero. For every nonempty $I\subseteq [j_0,J]$ of integer indices, every $c_j\in\mathbb F_p^\times$ and every $z\in\mathbb F_p$, we have simultaneously

~~~math
 \begin{aligned}
   \ln\max\left(1,\#\left\{(a_j)\in\prod_{j\in I}A_j:
                         \sum_{j\in I}c_j a_j=z\right\}\right)
                  &\ll L\sum_{j\in I} j^{214}2^{-j},
   \\ \left|\frac1L\ln\left|\sum_{j\in I} c_j\cdot A_j\right|
                        -\sum_{j\in I}b_j\right|
                  &\ll \sum_{j\in I}j^{214}2^{-j}.
 \end{aligned}                                                       \tag{1}
~~~

The dot means scalar multiplication and the sets are added independently. In particular for any interval $a\le j\le J$,

~~~math
   \boxed{\displaystyle
      \ln(t_{a-1}/t_J)
           \le \frac1L\ln\left|\sum_{j=a}^J c_j\cdot A_j\right|
                            +O(a^{214}2^{-a}).}                       \tag{2}
~~~

The reverse inequality holds with the same order of error. One may choose different coefficients after seeing the prime and the sets, and separately for every interval. The first estimate also bounds the loss in log count on projecting any subset of the product.

## Growth relative to all previous fields

By the [resultant argument (4)](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#the-lower-estimate-at-each-prime) each chosen pair has a nontorsion unit lift of degree $d_j\le D_j$ and log Mahler measure $H_j$. All equalities on both lists lift since $m_j\le q_j$ eventually. For the early list use the same norm comparison at degree $w_j-1$ with coefficients bounded by one. Every conjugate gives these same partitions in characteristic zero.

Let $h_j$ denote the least positive log measure through degree $D_j$. The [two-sided estimate (3)](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle) and its proof give

~~~math
       |T_j-h_j|+|T_j-H_j|\ll 2^{-j},\qquad
          t_j\gg j^{-3},\qquad b_j\ll\ln j .                         \tag{3}
~~~

Call $j$ active if $b_j>j^4 2^{-j}$. At every sufficiently large active $j$,

~~~math
                       H_j\lt h_{j-1},\qquad d_j>2^{j-1}.                \tag{4}
~~~

Indeed $t_{j-1}-t_j\ge t_j b_j\gg j2^{-j}$, $t_j=T_j$ and $t_{j-1}\le T_{j-1}$. The lift at an active index is reduced in the sense that all its positive powers generate the same field. Otherwise the relative norm to a smaller power field gives a nontorsion unit of degree at most $d_j/2$ and log measure at most $H_j$, contradicting (4). Nontorsion follows by raising the norm to the exponent of the power, and the measure bound by grouping embeddings.

Choose a conjugate $\alpha_j$ of each lift in increasing order of $j$. Put $F_{j-1}=\mathbb Q(\alpha_i:j_0\le i<j)$, $F_j=F_{j-1}(\alpha_j)$. For any earlier choices, at an active index all but an $O(j^{213}2^{-j})$ fraction of the conjugates satisfy

~~~math
                 [F_j:F_{j-1}]\gg d_j/j^{212}.                      \tag{5}
~~~

To see this, the [alternating block theorem](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md) applies by (3)–(4) and reduction. The conjugate lines, in the multiplicative group modulo torsion tensored with the rationals, have a partition into blocks of size $B\gg d_j/j^{212}$. Each line supports at most two conjugates. The action of the setwise stabilizer of each block contains the alternating group on the block.

In the splitting group the image of the absolute Galois group fixing $F_{j-1}$ has index at most

~~~math
                [F_{j-1}:\mathbb Q]\le 2^{j(j-1)/2}.
~~~

Intersect with the stabilizer of any block and then restrict to its action on the block. The index cannot increase. If this subgroup preserves a subset of size $s$, $0<s\le B/2$, then

~~~math
                 \binom Bs\le 2^{j(j-1)/2}.
~~~

Indeed the full stabilizer is transitive on the subsets of that size by its alternating action. Since $\ln B\gg j$, the inequality implies $s=O(j)$. First exclude $s\ge\sqrt B$ using monotonicity of the binomial coefficient and $\binom Bs\ge(B/s)^s$ at $s=\lceil\sqrt B\rceil$. Below this cutoff use the same estimate at $s$. Thus there is an orbit with complement of size $O(j)$. If every orbit had size at most $B/2$, successive unions of orbits would give an invariant set of size between $B/4$ and $3B/4$, impossible.

For a conjugate on this large orbit its orbit over $F_{j-1}$ contains at least as many roots as the orbit has lines. This gives (5). Summing over blocks gives the exceptional fraction claimed. In particular independent uniform choices of conjugates satisfy (5) at every active index $j\ge a$ with probability at least $1-O(a^{213}2^{-a})$, regardless of how many later indices are used. For the construction choose successful conjugates at every active index and choose arbitrarily at the others.

## Reduction preserving all matrix ranks

The field $F=F_J$ has degree $D\le 2^{J(J+1)/2}$ and absolute discriminant with

~~~math
              \ln|\Delta_F|\le D\ln D+2D\sum_j d_j H_j=o(N).
~~~

Indeed take a basis of the rational vector space consisting of algebraic integers chosen from the spanning monomials in the $\alpha_j$ with individual powers below $d_j$. The determinant bound follows by Hadamard in the embeddings, since every conjugate of each unit has modulus at most $e^{H_j}$. The determinant squared in absolute value is a multiple of the absolute field discriminant. Consequently the [prime estimate with trivial extension](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) gives $2^{N-o(N)}$ different $N$-bit primes with a simultaneous degree-one reduction of the chosen units. Each reduced order is at least $N$ since $d_j\ln2+NH_j<(N-1)\ln2$ eventually by (3) and $h_j\le\ln((1+\sqrt5)/2)$. This bounds the log norm for every nonzero power through $N-1$ minus one in the individual field.

At each such prime the reductions preserve the two original partitions. Indeed the log norms of the nonzero differences in the individual fields are $O(2^{4J})=o(N)$ by the same size estimates as in the resultant argument, since $q_j=O(D_j^2)$ by Bertrand's postulate.

More generally for all words of lengths at most $2^{3J}$ consider matrices with one column per index in any subset, and entries in column $j$ differences of readings at $\alpha_j$. Every such matrix and each of its column subsets keeps its rank after reduction. Each nonzero minor is an algebraic integer with log absolute norm at most

~~~math
         D J\left(\ln(J2^{3J})+2^{3J}\max_j H_j\right)=o(N)
~~~

by the determinant expansion. Its norm cannot be divisible by the prime. There is no union bound over matrices or scalar coefficients. In particular values in each column lift uniquely. All $l_j\le 2^{3J}$ by (3).

## Bounding a fiber one coordinate at a time

The log sizes of the individual sets satisfy

~~~math
                    \ln|A_j|/L=b_j+O(j^3(\ln j)2^{-j}).                    \tag{6}
~~~

Indeed for $b_j>0$ we have $H_j\le\tau+O(2^{-j})<(\ln2)/68$. The [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $\ln|A_j|\ge l_j H_j$, while the embedding bound adds at most $d_j\ln(1+2l_j)$ on the upper side. By (3), $H_j/t_j=1+O(j^3 2^{-j})$. Multiplication by $b_j\ll\ln j$ gives the error in (6). The embedding error divided by $L$ is $O(j2^{-j})$ since $J\ge j$. Zero lengths cause no problem by the floor definition.

In a fiber of the projection choose one tuple as origin and lift all coordinate differences to a matrix of rows as above. Its columns have the given dependence over the prime field with every coefficient nonzero. Thus deleting any one column leaves the rank unchanged. By rank preservation this is true over $F$ too.

Take the largest index $j$ still present. If it is inactive, its number of possible values is at most $|A_j|$, with $\ln|A_j|/L\ll j^4 2^{-j}$ by (6). If active, the entries of its column lie in the span of the remaining columns over $F$, with all those columns in $F_{j-1}$. The [dimension and packing argument (3)–(4)](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md#a-dimension-bound-with-arbitrary-coefficients) gives dimension at most $d_j j/[F_j:F_{j-1}]\ll j^{213}$ for the rational span of those entries. Indeed on the embeddings over a fixed embedding of $F_{j-1}$ the rank of their evaluation matrix is at most $j$, and uniform restriction to $\mathbb Q(\alpha_j)$ bounds the full dimension by this rank times $d_j/[F_j:F_{j-1}]$. The argument needs only the one column to be dependent. Its entries have norm at most $l_j$ in the normalized embedding metric and separation at least $\exp(-l_j H_j/d_j)$.

Thus at an active index the log number of possible values divided by $L$ is at most

~~~math
        O\left(\frac{j^{213}}L
                  \left(\ln(1+2l_j)+l_j H_j/d_j\right)\right)
                      \ll j^{214}2^{-j}.
~~~

Fix each such value in turn and remove the coordinate. The remaining tuples again lie in a fiber over the prime field with nonzero coefficients on all remaining coordinates. The rank argument therefore applies afresh at the next index. Multiplying the bounds proves the first line of (1). Dividing the product of the set sizes by this bound gives the lower bound in the second line. The upper bound is immediate from the product and (6).

Finally the total of the negative log changes after index $a-1$ is $O(a^3 2^{-a})$ by (3), the lower bound $t_j\gg j^{-3}$ and monotonicity of $\min(\tau,h_j)$. Telescoping the signed changes proves (2) with its reverse bound.

This argument uses a larger common prime and selects simultaneous reductions of the chosen patterns. It does not require a common reduction at every prime. It also leaves open whether some scalar projection in (2) has log size $O(L)$ uniformly in both endpoints, which would imply a positive gap.

## The same estimate for arbitrary sequences of sums and products

On the same sets in the same prime, choose any indices from $a$ through $J$ with $l_j>0$, in increasing order. Start with the first scaled value $c_j a_j$ and at each later index replace the running value $v$ by either

~~~math
                      v+c_j a_j\qquad\text{or}\qquad v c_j a_j .
~~~

Fix the operations and nonzero coefficients arbitrarily. Retain only tuples for which the running value is nonzero after every step, including the first.

**Both estimates (1) hold for the final value**, with the fibers and image taken on these retained tuples. In particular the upper bound on the cumulative decrease in (2) holds for every such sequence using all indices of positive length in the interval. Missing zero lengths costs at most $O(a^3 2^{-a})$ after normalization, directly by the floor and $t_j\le\tau$. Use a singleton output if the list is empty.

Indeed the number of retained tuples is at least $\prod_j(|A_j|-1)$, by extending each admissible prefix. Each used set has at least two elements, so this changes the product log count by at most $J\ln2$. For the fiber estimate, fix a nonzero final value. At the largest remaining index $j$, the preceding value is a sum of at most $j-1$ monomials in the earlier entries with coefficients in the prime field. Each earlier index appears at most once in each monomial. For an addition, $a_j$ lies in the span of those monomials and the constant one, as functions on the fiber. For a multiplication, $1/a_j$ lies in that span. At the initial step the entry is determined.

Lift the monomial columns by using the individual lifted values. Lift the new column by using the reading itself or its reciprocal. Its dependence survives in characteristic zero. Indeed when it is a reciprocal multiply each row by its denominator before taking minors. The denominators reduce to nonzero values. The resulting entries are products of at most $J$ individual readings, so the log norm bound for nonzero minors is now at most

~~~math
      DJ\left(\ln J+J(3J\ln2+2^{3J}\max_i H_i)\right)=o(N).
~~~

All ranks are therefore preserved. Undo the row scaling. The monomial columns are over $F_{j-1}$, so at an active index the rational span of the new column has dimension $h\ll j^{213}$ by (5) and the same embedding argument. Integrality of this column was not needed for the dimension comparison.

To bound the number of possible reciprocal entries, write $d=d_j$ and

~~~math
                     B=\ln(1+l_j)+l_j H_j/d .
~~~

For a nonzero algebraic reading $x$ at this index, $\sum_\sigma\ln^+|\sigma x|\le dB$. Its absolute norm is at least one, so $\sum_\sigma\ln^+|\sigma(1/x)|\le dB$ also. For distinct $x,x'$ we have

~~~math
           |\mathop{\mathrm{Norm}}(1/x-1/x')|\ge e^{-2dB}
~~~

by the nonzero integral numerator. Group the reciprocals according to the integers $b_\sigma=\lceil\ln^+|\sigma(1/x)|\rceil$. There are at most $(2+dB)^d$ groups. Within each group use the norm $\max_\sigma e^{-b_\sigma}|\sigma v|$. The reciprocals lie in its unit ball and have separation at least $e^{-3B-1}$ by the norm lower bound and $\sum b_\sigma\le d(B+1)$. Volume packing in the $h$-dimensional real span gives log count at most

~~~math
             d\ln(2+dB)+O(h(1+B))\ll L j^{214}2^{-j}.
~~~

Here $d\ln(2+dB)=O(2^j J)$ and $l_jH_j/L\ll\ln j$ by (3). The bound for a direct reading was proved above, and inactive indices still use (6). Fixing the last entry determines the preceding value at either operation. Iterating proves the fiber bound. The retained product lower bound gives the image estimate, as claimed.
