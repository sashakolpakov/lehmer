# Sampling additive relations between labels

## A bound above logarithmic rank

Let $`\alpha`$ be a nontorsion algebraic unit, $q$ a sufficiently large integer and $`b_j=\ln M(\alpha^j)`$, with $M$ taken on the minimal polynomial. Write

~~~math
       H=b_1,\qquad L=\ln q,\qquad k=\lceil\ln L\rceil,\qquad
       Z=L/\ln L .
~~~

For $t$ distinct labels $`A\subseteq[0,q)\cap\mathbb Z`$ take a column space $`W\subseteq\mathbb Q(T)^A`$ of dimension $d$ whose specialization at $`\beta=\alpha^q`$ contains $`(\alpha^i)_{i\in A}`$ after extension of scalars. Equivalently all polynomial rows in its bilinear annihilator are relations on these powers at $`T=\beta`$. Write $h(W)$ for the circle integral of the log Euclidean norm of its primitive integral Laurent tuple of maximal minors, with probability measure. The height of the zero space is zero.

**Theorem.** Fix $`B\ge 1`$. There is a constant $`c_B>0`$ such that

~~~math
 \boxed{\begin{gathered}
   b_q/q\ge L^{-B},\qquad Z\le D\le c_B Z^2/k^3,\qquad
                  d\le D,\qquad h(W)\le Dk^B
                   \\ \Longrightarrow\qquad
                       t\ll_B D^3/Z .
 \end{gathered}}                                                     \tag{1}
~~~

Under the additional restriction $`D\le Z^{4/3}/k^7`$ one has the stronger conclusion

~~~math
                            t\ll_B D^2.                              \tag{1a}
~~~

The stride can be composite. This extends the range of the [logarithmic rank estimate](low-dimensional-sections-and-a-logarithmic-rank-bound.md#the-estimate-for-an-arbitrary-integer-stride). We give the [finite group consequence](#the-bound-for-binary-sums) below.

Here is the strategy. A small rank forces a small sumset of labels at order $k$. We sample a short list of shifts which puts many labels into large groups, each group a translate of sums and differences of these shifts. Only a few of the translating elements can be independent parameters in the column equations. We then compress the shifts and those few elements simultaneously. This avoids an elimination of degree exponential in $d$.

## Rank bounds the size of a sumset

For any divisor $Q$ of $q$ we have $`b_Q/Q\ge b_q/q`$, since absolute logarithmic height scales with the power and the field degree is nonincreasing along divisibility. In particular $`H\ge L^{-B}`$. We use the [height lower bound for admissible row spaces](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization), which follows by saturation and Jensen using only vanishing at $`\alpha`$. It gives

~~~math
          H(t-d)\le h(W),\qquad t\le L^{B+4}.                       \tag{2}
~~~

Assume henceforth that $A$ is nonempty, so $`d\ge 1`$. For the sumset of exactly $k$ labels in $`\mathbb Z/q`$, allowing repetitions, we claim

~~~math
                     |kA|^{1/k}\ll_B D/k.                           \tag{3}
~~~

Indeed write general column entries as $`P_i(T,Y)/P_0(T)`$ using $d$ pivot variables $Y$, where $`P_0`$ is a primitive minor nonzero at $`\beta`$, and each coefficient of each linear form $`P_i`$ is zero or a signed primitive minor. These are the [pivot formulas](lifting-a-small-system-of-row-relations-to-powers-of-one-function.md#compress-the-pivots-and-one-extra-label). For each $`s\in kA`$ choose one representation $`i_1+\cdots+i_k=s+\nu q`$ with $`0\le s\lt q`$. The coefficient vectors in $Y$ of

~~~math
                    T^{-\nu}\prod_{j=1}^k P_{i_j}(T,Y)
~~~

form columns of a matrix of rank $`N\le\binom{d+k-1}k`$. On the circle their one-norms are at most $`(d\rho)^k`$, with $`\rho`$ the norm of the primitive tuple of $W$. The kernel is an admissible relation space on $kA$, by evaluating the forms on the marked pivot powers and canceling $`P_0(\beta)^k`$. Keeping $N$ independent rows, using Hadamard and removing common factors gives

~~~math
       H(|kA|-N)\le N\big(\tfrac12\ln q+k(\ln d+h(W))\big).
~~~

The multiplier on $N$ after solving for $`|kA|`$ is bounded by a fixed power of $L$ depending only on $B$. Its $k$-th root is bounded, and $`N^{1/k}\le \mathrm e(d+k)/k`$. This proves (3).

## Sampling shifts from a law with a small Fourier moment

All sums of labels in this section take place in $`\mathbb Z/q`$. Fix a small positive constant $`\delta`$ depending only on $B$, to be specified below. Let $`R=\lfloor\delta Z/k\rfloor`$. Suppose $`t\ge D^2`$. We will find a set $`\mathcal S`$ of at most $`2\delta Z`$ shifts and a subset $`I\subseteq A`$ of size

~~~math
                       |I|\gg_{B,\delta} tZ/D                    \tag{4}
~~~

partitioned into disjoint groups $`I_c`$ with centers $`c\in I_c`$, such that each $`|I_c|\ge D`$ and every $i-c$ in that group is a sum of at most $4k$ signed members of $`\mathcal S`$, with repetitions allowed.

Minimize over probability measures $`\mu`$ on $A$ with $`\mu(x)\le2/t`$ the quantity

~~~math
   p=\frac1q\sum_{\xi\bmod q}|\widehat\mu(\xi)|^{2k},
       \qquad
       \widehat\mu(\xi)=\sum_{x\in A}\mu(x)e^{2\pi\mathrm i\xi x/q}.
~~~

A minimum exists by compactness. Denote the minimizing measure again by $`\mu`$. Parseval and (3) give

~~~math
                p\ge1/|kA|,\qquad \Lambda=p^{-1/k}\ll_B D/k .       \tag{5}
~~~

Let $`P_x`$ be the probability that the sum of $k$ independent samples of $`\mu`$ minus the sum of $k-1$ further independent samples is $x$. The derivative of the objective with respect to $`\mu(x)`$ is $`2k P_x`$, by expanding it as the probability of equality of two $k$-term sums. Moving mass from any positive coordinate to any unsaturated one shows

~~~math
         P_x\ge\sum_y\mu(y)P_y=p
                         \quad\text{if }\mu(x)\lt 2/t.                 \tag{6}
~~~

At least $t/2$ coordinates of $A$ are unsaturated.

For each of $2k-2$ slots independently draw a list of $R$ independent shifts with law $`\mu`$. Let $`\sigma`$ be the random distribution of the sum of uniform choices from the first $k-1$ lists minus uniform choices from the other $k-1$ lists, given the lists. For an unsaturated $`x\in A`$ put

~~~math
        N_x=\sum_y\mu(y)\sigma(x-y),\qquad
        M_x=\sum_y\mu(y)\sigma(x-y)^2.
~~~

Then $`\mathbb E N_x=P_x`$. We claim

~~~math
       \mathbb E N_x^2\ll_{B,\delta} P_x^2 Dk/Z,\qquad
       \mathbb E M_x\ll_B P_x^2 D/k.                                \tag{7}
~~~

To see this, draw two independent tuples of list indices. The probability of a prescribed pattern of $j$ shared slots is at most $R^{-j}$. Given the indices, first expose the samples of the first tuple and an extra independent $y$ so that its sum plus $y$ is tested against $x$. This succeeds with probability $`P_x`$. In the second test for $`N_x^2`$ there are $2k-1-j$ fresh summands including a fresh $y$. For $`M_x`$ the same $y$ is used, leaving $2k-2-j$ fresh summands. For any $`0\le l\le 2k`$ the largest atom of a sum of $l$ independent samples with arbitrary prescribed signs is at most $p^{l/(2k)}$, by Fourier inversion and the power mean inequality. When $j=0$ the two tests for $`N_x^2`$ are independent. Consequently, by (6),

~~~math
 \begin{aligned}
     \frac{\mathbb E N_x^2}{P_x^2}
       &\le 1+\sqrt\Lambda\big((1+\sqrt\Lambda/R)^{2k-2}-1\big),
     \\ \frac{\mathbb E M_x}{P_x^2}
       &\le \Lambda(1+\sqrt\Lambda/R)^{2k-2}.
 \end{aligned}
~~~

By (5) we have $`2k\sqrt\Lambda/R\ll_{B,\delta} k^{3/2}\sqrt D/Z\le 1`$ upon taking $`c_B`$ sufficiently small for the fixed $`\delta`$. This proves (7).

We sharpen the first estimate to $`\mathbb E N_x^2\ll_{B,\delta} P_x^2D/Z`$. This saves a factor $k$. If $`\Lambda\lt k^{10}`$ the preceding display already gives $`O(P_x^2)`$ because $`k\Lambda/R=o(1)`$. Suppose $`\Lambda\ge k^{10}`$. For a shared pattern of $`j\ge1`$ slots, let $f$ be the conditional probability that a signed sum of $2k-1$ independent samples is $x$ given the values on that pattern. The two tests succeed together with probability $`\mathbb E f^2`$. We have $`\mathbb E f=P_x`$ and $`f\le B_j=p\Lambda^{(j+1)/2}`$. We claim

~~~math
          \mathbb E f^2/P_x^2\ll (j/k)\Lambda^{(j+1)/2}.              \tag{7a}
~~~

This follows from $`\mathbb E f^2\le B_jP_x`$ if $`j\ge k`$ or $`P_x\ge kp`$. Otherwise call a pattern high when $`f\ge B_j/k`$. Its unconditional probability is at most $`kP_x/B_j`$. Use $`N=\lfloor(k-1)/j\rfloor`$ disjoint copies of this pattern, preserving signs, inside the first test. There are at least $k-1$ slots of either sign. Conditional on that test succeeding, the probability of two given copies both being high is at most

~~~math
       (kP_x/B_j)^2\,p\Lambda^{(2j+1)/2}/P_x
               \le k^3/\sqrt\Lambda\le k^{-2}.
~~~

This uses independence before conditioning and the maximal atom bound on the remaining $2k-1-2j$ slots. By exchangeability within each sign the probability that a designated copy is high given success is at most $`(1+\binom N2/k^2)/N=O(j/k)`$, since the number of high copies is at most one plus the number of high pairs. The conditional mean of $f$ given success is therefore $`O(B_j j/k)`$. This mean equals $`\mathbb E f^2/P_x`$, proving (7a).

Summing over the shared patterns, their contribution for $`j\ge1`$ to the first ratio in the preceding calculation is

~~~math
        \ll \frac{\sqrt\Lambda}k\sum_{j=1}^{2k-2}
         j\binom{2k-2}j(\sqrt\Lambda/R)^j
          \ll\Lambda/R\ll_{B,\delta}D/Z .
~~~

This gives the sharper estimate since $`D\ge Z`$. The second estimate of (7) is unchanged.

Let $`A_x=\{y\in A:\sigma(x-y)>0\}`$. On $`|A_x|\lt D`$ we have $`N_x^2\le(2D/t)M_x`$ by the mass cap and Cauchy–Schwarz. Thus

~~~math
    \mathbb E[N_x\,\mathbf 1_{|A_x|\lt D}]
                       \ll_B P_x\,D/\sqrt{tk}=o(P_x).
~~~

Applying Cauchy–Schwarz to the complementary event and using the sharpened estimate gives $`\Pr(|A_x|\ge D)\gg_{B,\delta} Z/D`$. Fix lists attaining at least the resulting expected number of such unsaturated $x$. Their entries provide $`\mathcal S`$. Take a maximal disjoint collection of the sets $`A_x\cup\{x\}`$ for these $x$, with the respective $x$ as centers. Add each uncovered successful $x$ to a group meeting $`A_x\cup\{x\}`$. All group differences from the center then use at most $4k$ signed shifts. This proves (4).

### Leaving one slot free

There is a stronger conclusion when

~~~math
              D\le Z^{4/3}/k^7,\qquad t/D^2\to\infty .
~~~

In (4) we can obtain $`|I|\gg t`$ with all group sizes at least $D/12$. This time sample $2k-1$ lists, one for each slot of the signed sum defining $`P_x`$. We will leave one slot free of the lists, chosen separately for each $x$.

Fix an unsaturated $x$ and condition the original $2k-1$ independent samples on having signed sum $x$. For any prescribed $j$ slots the joint density relative to $`\mu^{\otimes j}`$ is at most $`\Lambda^{(j+1)/2}`$ by (6) and the atom bound on the remaining $2k-1-j$ slots. In each slot mark those values whose one-slot conditional density exceeds $`T_0=R/k^3`$. Their original $`\mu`$-mass is at most $`1/T_0`$. The conditional probability of two or more marked values occurring is bounded by

~~~math
      \binom{2k-1}2\Lambda^{3/2}/T_0^2
                \ll_{B,\delta} D^{3/2} k^{17/2}/Z^2=o(1).
~~~

In particular some fixed slot can be left free so that the event of **no marked value in the other slots** has conditional probability $`a_x\ge 1/(3k)`$. Choose such a slot before drawing any lists. Its sign $`\epsilon_x`$ may be either $+1$ or $-1$.

Given the lists, use a uniform index in each of the other $2k-2$ slots with its prescribed sign, discarding choices with a marked value there. Let $`\sigma_x`$ be the resulting subprobability distribution of their signed sum, without renormalization. Put

~~~math
  N'_x=\sum_y\mu(y)\sigma_x(x-\epsilon_x y),\qquad
  M'_x=\sum_y\mu(y)\sigma_x(x-\epsilon_x y)^2 .
~~~

Then $`\mathbb E N'_x=a_xP_x`$. We claim

~~~math
    \mathbb E(N'_x)^2\le (1+o(1))a_x^2P_x^2,\qquad
    \mathbb E M'_x\ll_B a_xP_x^2D/k.                                 \tag{7b}
~~~

In the two-tuple calculation for $`(N'_x)^2`$, no shared index gives independent tests. The first test has success probability $`a_xP_x`$. With exactly one shared index its value must be unmarked upon success. Given that value the second test, even ignoring its other restrictions, succeeds with probability at most $`T_0P_x`$ by the definition of the conditional density. For $`j\ge 2`$ shared indices use the former bound $`P_x\Lambda^{(j+1)/2}`$. Thus the second moment divided by $`P_x^2`$ is at most

~~~math
     a_x^2+a_x\left(\frac{2k T_0}{R}
              + O\left(\frac{k^2\Lambda^{3/2}}{R^2}\right)\right)
                  =a_x^2+o(a_x^2).
~~~

Indeed the tail starting at $j=2$ uses $`2k\sqrt\Lambda/R\le 1`$, the first term in parentheses is $2/k^2$, and the second is $`O_{B,\delta}(D^{3/2}k^{5/2}/Z^2)`$. For $`M'_x`$ keep the factor $`a_x`$ in the first test and ignore the restrictions in the second, giving the second inequality of (7b).

Now take $`A'_x=\{y\in A:\sigma_x(x-\epsilon_x y)>0\}`$. The expected contribution to $`N'_x`$ from $`|A'_x|\lt D`$ is at most

~~~math
        \sqrt{(2D/t)\mathbb E M'_x}
             \ll_B a_x P_x\, D/\sqrt{t k a_x}=o(a_xP_x).
~~~

Together with (7b) this gives $`\Pr(|A'_x|\ge D)\ge 1-o(1)`$ uniformly in the unsaturated $x$. Fix the lists so that at least $t/3$ such labels succeed and keep at least $t/6$ with one common sign. Take a maximal disjoint collection of their neighborhoods $`A'_c`$ and use the corresponding labels $c$ as centers. Assign each successful label $x$ of that sign to a center $c$ with $`A'_x\cap A'_c\ne\varnothing`$, assigning each center to itself. A common neighbor $y$ gives $`x-c=(x-\epsilon_x y)-(c-\epsilon_c y)`$, a word of length at most $4k$ in the shifts with either sign convention. There are at most $t/D$ centers. Discard groups of size less than $D/12$, leaving at least $t/12$ labels. This proves the stronger conclusion.

## How many centers remain free?

Suppose (1) fails along a sequence with $`tZ/D^3\to\infty`$, or (1a) fails with $`t/D^2\to\infty`$ in its stated range. In either case $`t/D^2\to\infty`$. Use (4) in the first case and the stronger construction in the second. We have $`|I|/D^2\to\infty`$ and each group has size at least $D/12$. Let $`\mathcal C`$ denote the set of group centers. Project $W$ onto $I$, obtaining $`W_I`$ of rank $`d_I\le d`$ with height at most $h(W)$. Write $`U=W_I^\perp`$ for its bilinear annihilator.

We record the height bookkeeping used below. For a space $V$ and projection $`\pi`$ to a set of coordinates,

~~~math
         h(\pi V)+h(\ker(\pi|_V))\le h(V).                           \tag{8}
~~~

In fact the maximal minors of $V$ using exactly $`\dim\pi V`$ coordinates from that set form, up to signs, a common scalar times all products of the primitive maximal minors of the projection and of the kernel. Use a basis starting with the kernel, then lifts of a basis of the projection. For the primitive tuple of $V$ the scalar is integral Laurent by primitivity of the product tuple. Its log measure is nonnegative, proving (8). When $`h(V)\lt b_q`$, every nonzero primitive minor stays nonzero at $`\beta`$, since its log measure is at most $h(V)$. Thus every coordinate projection has unchanged rank there, by extending any independent coordinate set to a basis. The projection and the kernel then commute with specialization, as is seen by pivoting on such a basis. All projections and kernels below satisfy the same height bound by (8).

Take a basis $`u_{ji}(T)`$ of rows of $U$ given by signed primitive minors and zeros, using one nonvanishing pivot minor as common denominator and clearing it. This basis keeps full rank at $`\beta`$. Consider the matrix over $`\mathbb Q(\alpha)`$

~~~math
               M_{jc}=\sum_{i\in I_c} u_{ji}(\beta)\alpha^{i-c}.
~~~

Its kernel contains $`(\alpha^c)_{c\in\mathcal C}`$. Choose a set $`\mathcal C_0`$ of $`a=\dim\ker M`$ free coordinates, so the remaining columns are independent. We claim

~~~math
                           a\lt \delta Z.                               \tag{9}
~~~

For the union of the groups with centers in $`\mathcal C_0`$, the projected $`W_I`$ at $`\beta`$ contains a separate column on each group equal there to $`(\alpha^{i-c})_{i\in I_c}`$ and zero on the other free groups. Indeed choose the corresponding unit vector on the free coordinates and solve $My=0$. Take the annihilator $V$ of this projection over $`\mathbb Q(T)`$. In turn project $V$ to the first free group and replace it by the kernel of that projection, then do the same for the remaining groups in order. Denote the successive projected row spaces by $`V_c`$ and their codimensions on their respective groups by $`d_c`$. Each $`V_c`$ is admissible by the separate columns and specialization above. Dimension bookkeeping and (8) give

~~~math
             \sum_c d_c\le d,\qquad \sum_c h(V_c)\le h(W).
~~~

If $`a\ge\delta Z`$, some group satisfies both $`d_c\le 3D/(\delta Z)`$ and $`h(V_c)\le 3Dk^B/(\delta Z)`$. In particular

~~~math
      d_c=o(Z),\qquad d_c^2=o(D),\qquad
      h(V_c)/|I_c|\le 36k^B/(\delta Z)\longrightarrow 0 .
~~~

This contradicts the [integer stride lift (3)–(5)](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption). To check the conditions, take $`s=\lceil L^{10(B+10)}\rceil`$. Approximate the $`d_c`$ differences from a pivot anchor to the other pivots and one extra label simultaneously. Partition $`[0,q)^{d_c}`$ into $`s^{d_c}`$ equal boxes, and take a difference of two multipliers from $`0,\ldots,s^{d_c}`$ giving the same box of residues. This yields a multiplier at most $q^{1/2}$ for large $q$ since $`d_c=o(Z)`$. Dividing the signed residues and the multiplier by its gcd with $q$ gives the compression in that lift at a divisor $`Q\ge\sqrt q`$. We have $`b_Q/Q\ge L^{-B}`$, and $`8(1+h(V_c)+\ln(d_c+1))/\sqrt s\lt L^{-B}`$. Also $`V_c`$ is nonzero, $`\binom{d_c+1}2=o(|I_c|)`$ and by (2) the group size is at most a fixed power of the reciprocal of $`36k^B/(\delta Z)`$. This proves (9).

## Compressing the shifts and the free centers

Set

~~~math
     E=10(B+10),\qquad s=\lceil L^{10E}\rceil,\qquad
     \delta=1/(200E),\qquad h=h(W_I).
~~~

For a positive integer $j$ write $`\Sigma_j`$ for all sums of at most $j$ signed elements of $`\mathcal S`$, including zero, in $`\mathbb Z/q`$. Put $`J_0=4k(2t+1)`$. If there is a center outside $`\mathcal C_0+\Sigma_{J_0}`$, select one and call it $`c_*`$. Approximate the members of $`\mathcal S`$, the free centers and $`c_*`$ if selected, using the same boxes as above at parameter $s$. There are at most $`3\delta Z+1`$ residues, so $`s^{3\delta Z+1}\le\sqrt q`$ eventually. The resulting positive multiplier $v$ gives

~~~math
   g=\gcd(v,q),\quad Q=q/g\ge\sqrt q,\quad
   b\equiv(v/g)^{-1}\pmod Q,\quad 1\le b\lt Q .
~~~

For every approximated label $y$ choose $`m_y\equiv(v/g)y\bmod Q`$ with $`|m_y|\le Q/s`$, and write $`y=bm_y+Qj_y`$.

If no $`c_*`$ was needed then every $`i\in I`$ lies in $`\mathcal C_0+\Sigma_{J_0+4k}`$. Consequently every difference of these labels, after multiplication by $v/g$, has signed residue modulo $Q$ bounded by $`2(1+J_0+4k)Q/s`$. Use the [integer stride lift](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption) on $`W_I`$ with parameter $`s/(2(1+J_0+4k))`$. Its height condition follows from (2), $`h\le Dk^B`$ and $`b_Q/Q\ge L^{-B}`$. But $`|I|/D^2\to\infty`$, $`h/|I|\le k^B/D`$ eventually, and $`|I|`$ is at most a fixed power of $D/k^B$. This contradicts (5) of that lift.

Suppose now $`c_*`$ was selected. Introduce $S$ with $S^g=T$ and a further variable $X$. For each $`i\in I_c`$ choose a representation of $i-c$ in $`\Sigma_{4k}`$. Take the corresponding signed sum $`m'_i`$ of the $`m_y`$ for shifts $y$. We have

~~~math
          i-c=bm'_i+Qj'_i,\qquad |m'_i|\le4kQ/s .
~~~

Use monomials $`R_i=S^{j'_i}X^{m'_i}`$ and $`L_c=S^{j_c}X^{m_c}`$ for $`c\in\mathcal C_0\cup\{c_*\}`$, with $`R_i`$ defined on all groups. At $`(S_0,X_0)=(\alpha^Q,\alpha^b)`$ their values are $`\alpha^{i-c}`$ and $`\alpha^c`$, respectively.

Form the matrix

~~~math
              \mathcal M_{jc}(S,X)=
                       \sum_{i\in I_c}u_{ji}(S^g)R_i .
~~~

It specializes to $M$. Use the nonfree columns and a fixed set of rows giving an invertible square matrix at the specialization, and denote its determinant by $`D_0`$. On those rows solve the homogeneous system with free entries $`L_c`$ by Cramer's rule. Write the solution as $`N_c/D_0`$, using $`N_c=D_0 L_c`$ on the free centers. On a nonfree center the numerator is a determinant with the column replaced by minus the sum of the free columns times their $`L_c`$. At $`(S_0,X_0)`$ this solution is exactly $`(\alpha^c)_c`$.

The polynomial

~~~math
                          G=D_0 L_{c_*}-N_{c_*}                      \tag{10}
~~~

vanishes at $`(S_0,X_0)`$ and is nonzero. Indeed assign weight $`Qj+bm\bmod q`$ to $S^jX^m$. Coefficients in $S^g$ have weight zero. If there are $l$ nonfree columns, the monomials in $`D_0`$ have weights in $`\Sigma_{4kl}`$, and those in $`N_{c_*}`$ have weights in $`\mathcal C_0+\Sigma_{4kl}`$. These latter weights are disjoint from $`c_*+\Sigma_{4kl}`$ by the choice of $`c_*`$ since $`8kl\le J_0`$. The first term of (10) is nonzero as $`D_0(S_0,X_0)\ne0`$.

## One algebraic function from the compressed matrix

Put $`Y_i=R_i N_c`$ for $`i\in I_c`$. In addition to (10) every row expression

~~~math
                    F_j=\sum_{i\in I} u_{ji}(S^g)Y_i
~~~

vanishes at $`(S_0,X_0)`$, including rows not used in the square matrix. We verify that these vanish on the same irreducible factor of (10), and that all the $`Y_i/D_0`$ become powers of one function up to fractional powers of $T$.

For an integral Laurent polynomial in $S,X$ use $w$ for the maximum absolute $X$-exponent and $`v_1`$ for the circle mean in $S$ of the log of the sum of absolute values of the $X$-coefficients. Each nonzero polynomial among $`G,D_0,Y_i,F_j`$ has

~~~math
                  w\le L^E Q/s,\qquad v_1\le L^E.                   \tag{11}
~~~

In detail, the exponents use at most $l+1$ of the $`m'_i`$ and one compressed center exponent. Write $`\rho_I`$ for the norm of the primitive minor tuple of $`W_I`$. Each entry of $`\mathcal M`$ has coefficient sum at most $`t\rho_I(S^g)`$, and a replacement column has bound $`t^2\rho_I(S^g)`$. Thus the coefficient sums in question are at most

~~~math
                      2t^{2l+2}l!\max(1,\rho_I(S^g))^{l+1}
~~~

by expanding each determinant. For integration use the sharper homogeneous bounds with $`\rho_I(S^g)^l`$ for $`G,D_0,Y_i`$ and $`\rho_I(S^g)^{l+1}`$ for $`F_j`$, with the same numerical factor. The circle mean of $`\ln\rho_I(S^g)`$ is $h$. Now (2), $`l\le t`$ and $`h\le Dk^B`$ give (11).

Take a primitive irreducible integral Laurent factor $P$ of $G$ vanishing at $`(S_0,X_0)`$. Its log Mahler measure in both variables satisfies $`m(P)\le m(G)\le L^E\lt b_Q`$. Hence after shifting to minimum $X$-exponent zero, $P$ has degree $`1\le e\le2L^E Q/s\lt Q`$ in $X$. Take a root $z$ over $`\mathbb Q(S)`$ with simultaneous limits $`S\to S_0`$, $`z\to X_0`$ under embeddings, by [continuity of roots at the marked pair](one-step-for-all-small-algebraic-relations-at-a-prime-stride.md#simultaneous-choices-of-roots). In particular $`D_0(S,z)\ne0`$.

For any nonzero integral Laurent $F$ vanishing at $`(S_0,X_0)`$ we have

~~~math
          2w(F)m(P)+e\,v_1(F)\lt b_Q
                         \quad\Longrightarrow\quad F(S,z)=0.         \tag{12}
~~~

Indeed the resultant in $X$ after shifting away the minimum exponents vanishes at $`S_0`$. If nonzero, its log measure is at least $`b_Q`$ and at most the left side, by [factoring over the roots of the first polynomial and applying Jensen](lifting-a-small-system-of-row-relations-to-powers-of-one-function.md#a-separate-approximation-for-each-remaining-coordinate). Irreducibility then gives (12). By (11) the bound for every $`F_j`$ is at most $`4L^{2E} Q/s\lt b_Q`$. Therefore

~~~math
              y_i=Y_i(S,z)/D_0(S,z),\qquad (y_i)_{i\in I}
                           \in W_I\otimes\overline{\mathbb Q(T)} .
~~~

These entries have simultaneous limits $`\alpha^i`$.

For each $i$ take $`1\le u\le\lfloor\sqrt s\rfloor`$ such that $`ui=b p_i+Q\nu_i`$ with $`|p_i|\le 2Q/\sqrt s`$, by partitioning the residues of multiples of $(v/g)i$ into $`\lfloor\sqrt s\rfloor`$ intervals. The polynomial

~~~math
                       Y_i^u-D_0^u S^{\nu_i}X^{p_i}
~~~

vanishes at $`(S_0,X_0)`$. If nonzero its $w$ is at most $`2L^E Q/\sqrt s`$ and $`v_1`$ at most $`2L^E\sqrt s`$. For the latter bound, the two coefficient sums before taking powers are bounded by the same $`2t^{2l+2}l!\rho_I(S^g)^l`$ as in (11). The left side of (12) is at most $`8L^{2E}Q/\sqrt s\lt b_Q`$, giving $`y_i^u=S^{\nu_i} z^{p_i}`$.

We can now apply the group argument of the [integer stride lift](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption). Explicitly, the group generated by $S,z$ and the $`y_i`$ has no torsion, since the limits of its words are integral powers of $`\alpha`$, and a root of unity with limit one is one. Modulo the subgroup generated by $S$ the rank is one. The power identities give the upper bound, and $z^u=S^j$ for $`u>0`$ would imply $ub=Qj$ by specialization and $`u\mid ej`$ by taking norms to $`\mathbb Q(S)`$ and orders at zero. This would force $`Q\mid e`$ since $`\gcd(b,Q)=1`$.

Choose a generator $`\theta`$ of the saturation of $`\langle S\rangle`$ with $`S=\theta^f`$, $`f>0`$, so $`\theta^{fg}=T`$. The quotient by $`\langle\theta\rangle`$ is free of rank one. Lifting a generator $`w_0`$ gives $`y_i=\theta^{j_i}w_0^{m_i}`$ with no positive power of $`w_0`$ an integral power of $`\theta`$. Ties in $`m_i`$ have distinct $`j_i`$ modulo $fg$, since a ratio in $`\langle T\rangle`$ would specialize to an integral power of $`\alpha^q`$. By the [repeated exponent estimate](repeated-exponents-in-a-column-of-algebraic-powers.md#the-bound-with-a-fractional-power-of-the-parameter) the primitive minimal polynomial of $`w_0`$ over $`\mathbb Q(\theta)`$ has log measure at most

~~~math
                \frac{h}{|I|-\binom{d_I+1}2}\le 2k^B/D
~~~

eventually. Both $`|I|`$ and $h$ are bounded by a fixed power of $D/(2k^B)$ by (2). The second part of that estimate forces $`|I|\le\binom{d_I+1}2`$, a contradiction. This proves (1) and (1a).

## The bound for binary sums

Take an odd prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$ modulo $p$. For a set of sites $`J\subseteq[0,n)\cap\mathbb Z`$ use independent fair bits $`B_i`$ and write

~~~math
    Y_J=\sum_{i\in J} B_i x^i\bmod p,\qquad
    D_J=-\ln\left(\frac1p\sum_{\xi\bmod p}
                              \prod_{i\in J}|\cos(\pi\xi x^i/p)|\right).
~~~

Let $`Z_n=\ln n/\ln\ln n`$ and $`k_n=\lceil\ln\ln n\rceil`$. Use $`F_n(m)`$ from the [logarithmic improvement (9)](arbitrary-rows-at-every-large-integer-stride.md#a-larger-gain-above-the-square-root-range). Define

~~~math
    G_n(m)=\max\left\{\min\left(\sqrt m,\ (m Z_n)^{1/3},\ Z_n^2/k_n^3\right),
                           \min\left(\sqrt m,\ Z_n^{4/3}/k_n^7\right)\right\}.
~~~

Fix $`0\lt \eta\lt 1`$. At any [minimizing multiplier](arbitrary-rows-at-every-large-integer-stride.md#all-strides-on-a-minimizing-multiplier) for the price-$`1/8`$ lattice cost, for **every integer** $`n^\eta\le q\le n`$ and every nonempty set of sites in any $m$ classes modulo $q$, $`1\le m\le q`$, we have

~~~math
 \boxed{\displaystyle
     \ln|\mathop{\mathrm{supp}}Y_J|\ge D_J
          \gg_\eta |J|\,\frac{\ln(2m)}m\max(F_n(m),G_n(m)).}        \tag{13}
~~~

For arbitrary eligible $x$ the same statement holds in the [block formulation](arbitrary-rows-at-every-large-integer-stride.md#all-strides-on-a-minimizing-multiplier). There is a single $`1\le a\le n`$ such that for each $`0\le r\lt a`$ one may choose up to $m$ classes of $j$ modulo $q$ separately for sites $i=r+aj$. For ordinary sites in $m$ classes modulo $q$ it suffices that $`q/\gcd(q,a)\ge n^\eta`$.

In particular (13) gives a rate of order at least $`\ln(2m)/\sqrt m`$ throughout $`m\le Z_n^{8/3}/k_n^{14}`$. When $m$ is of order $`(\ln n)^3`$, the new factor $`G_n(m)`$ is of order $`(\ln n)^{4/3}/(\ln\ln n)^{1/3}`$. The rate in (13) still tends to zero at $m=q$. The full uniform exponential bound remains open.

To prove (13), the [lattice reduction and transfer](arbitrary-rows-at-every-large-integer-stride.md#a-lattice-estimate-with-all-divisors-available) reduce the new term to a lower bound for log covolume per rank at a nontorsion unit with $`b_j/j\gg(\ln n)^{-3}`$ for every $`j\mid q`$. Suppose there are violations at prices

~~~math
                 u=c\,G_n(m)\,\ln(2m)/m,\qquad c\longrightarrow 0.
~~~

Since $`G_n(m)\le\sqrt m`$ we have $`u\to0`$, and $`mu\ll(\ln n)^3\lt b_q`$. By Jensen in an echelon basis of the violating lattice, $`H\lt u`$, so $`m\ll(\ln n)^6`$, using $`H\gg(\ln n)^{-3}`$. The [row estimate (7)](arbitrary-rows-at-every-large-integer-stride.md#a-lattice-estimate-with-all-divisors-available) supplies an admissible annihilator on $t$ labels with column space $W$ satisfying

~~~math
          1\le d\lt t\le m,\qquad d\ln(1/(2u))\le 2h(W)\le 2u(t-d).
~~~

Hence $`t\to\infty`$, $`\ln(1/(2u))\ge(1/2-o(1))\ln m`$, and since $`G_n(m)/m`$ is nonincreasing,

~~~math
            d=o(G_n(t)),\qquad
            h(W)=o(G_n(t)k_n).
~~~

Pass to a subsequence on which $`G_n(t)/Z_n`$ stays bounded or tends to infinity. In the first case $`d=o(Z_n)`$ and $d^2=o(t)$. The [same simultaneous approximation as in (7)](arbitrary-rows-at-every-large-integer-stride.md#a-lattice-estimate-with-all-divisors-available) gives the integer stride lift, impossible by (5) there since $`h(W)\le ut`$ and $`t\le m\le u^{-3}`$ eventually.

In the second case use (1) with $B=4$ and

~~~math
                  D=\max\{Z,d,h(W)/k^4\}.
~~~

Here $Z$ is comparable to $`Z_n`$ up to factors depending on $`\eta`$, and $`k\sim k_n`$. Thus $`D=o(G_n(t))`$, $D=o(Z^2/k^3)$ and $`b_q/q\ge L^{-4}`$ eventually. If the first minimum in $`G_n(t)`$ attains the maximum, (1) gives $`t\ll D^3/Z=o(t)`$ since $`G_n(t)^3\le t Z_n`$. If the second minimum attains it then $D=o(Z^{4/3}/k^7)$, so (1a) gives $`t\ll D^2=o(t)`$. This contradiction proves the lattice estimate. The [transfer at a minimizing multiplier and on separate blocks](arbitrary-rows-at-every-large-integer-stride.md#removing-every-exceptional-stride) gives (13) by the same absolute Fourier inequality, completing the proof.
