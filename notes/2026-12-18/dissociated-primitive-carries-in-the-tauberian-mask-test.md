# Dissociated primitive carries in the Tauberian mask test

The [one-density test](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md) uses the entropy $T_n$ of the first masked half reading given the total and both masks. We give an upper bound by a count of **single primitive relations**, subject to all of the following restrictions.

* After the circuit decomposition we may keep only dissociated families of distinct carry values. Multiplicities are handled by binary places in the same dissociated family.
* The relation crosses an empty interval. Its right reading is nonzero and divisible by a prescribed large integer in the power basis.
* It can be required to have its reading outside a chosen rational subspace. The subspace can even depend on the masks and sampled bits in the probabilistic version.
* Sites can be given arbitrary nonnegative costs. Counting every support representing the same carry is avoidable.

In the contrary direction a failure of positive growth forces many different primitive readings at one weight, simultaneously available by changing bits of **one sampled word**. We give a quantitative version below.

## Parameters and the primitive condition

Use the [long interval and divisibility bound (1)](a-long-empty-interval-and-divisible-coefficients-in-the-ordinary-mask-test.md#bounds-on-the-original-quantities). Thus $u=u_n$ is the maximizing grid density at the selected prime and multiplier, $\alpha$ is the partition-preserving algebraic lift of degree $d$, $H=\ln M(\alpha)$ and $L=\ln 2$. Take sufficiently large $n$ with $u$ sufficiently small. That bound supplies fixed $K$ large and $c>0$ small, with

~~~math
    R=(u\ln(1/u))^{-1/3},\qquad v=Ku,\qquad
    g=\lfloor c dR/v\rfloor\le n/4,\qquad h=n-g .
~~~

Use the positions in $F=[0,h)\cup[n+g,2n)$, an independent Bernoulli mask of density $v$, and independent fair bits on its retained sites. Let $X,Y$ be the two readings with both initial exponents reset to zero. For each **odd** integer $3\le q\le\exp(cR)$ the quoted theorem gives

~~~math
       T_n\le 2\mathsf H(Y\mid X+\alpha^{n+g}Y,[Y]_q,\text{mask}).
                                                                    \tag{1}
~~~

Here $[Y]_q$ is the residue in $\mathbb Z[\alpha]/q\mathbb Z[\alpha]$.

Work in the additive group

~~~math
          G_q=\mathbb Z[\alpha]\times
                          (\mathbb Z[\alpha]/q\mathbb Z[\alpha]).
~~~

For $0\le j<h$ assign steps $(\alpha^j,0)$ at $j$ and $(\alpha^{n+g+j},[\alpha^j]_q)$ at $n+g+j$. A signed pattern has entries $0,\pm1$ on $F$. Its right reading $y$ uses the reset exponents. Count a support $E$ in $\mathcal P_q$ if it admits a signing such that the signed sum of the steps in $G_q$ is zero, $y\ne0$, and no nonempty proper subpattern with the inherited signs sums to zero in $G_q$. Primitivity here includes the residue condition, so smaller ordinary relations crossing the gap are permitted if their right readings are not divisible by $q$. The divisibility can be tested on [consecutive coefficients of one polynomial quotient](a-long-empty-interval-and-divisible-coefficients-in-the-ordinary-mask-test.md#what-has-to-be-divisible-in-an-ordinary-signed-return).

The only possible returning signings of such a support are the given one and its negative. Indeed two different signings other than opposites give a nonempty proper vanishing subpattern by subtraction, since doubling is injective on $G_q$ for odd $q$. Write $y_E$ for either right reading up to sign. With

~~~math
                  D=q\exp(2gH/d),\qquad A=\ln(1+2n/D),
~~~

every $E$ counted has $|E|\ge D$. To see this, at a conjugate of modulus $r\le1$ use the right reading to bound $|y_E|$ by $|E|$. At $r>1$ use the left side of the relation to bound it by $|E|r^{-2g}$. The absolute norm of the nonzero algebraic integer $y_E/q$ is at least one. Multiplication proves the bound.

## An upper bound using only supports

Choose any rational subspace $V\subseteq\mathbb Q(\alpha)$ of dimension $\ell$ and nonnegative costs $a_j$ on $F$. Then

~~~math
 \boxed{\displaystyle
 \frac{T_n}{2}\le
       \ell A+v\sum_{j\in F}a_j+
          2\sum_{\substack{E\in\mathcal P_q\\y_E\notin V}}
                  (v/2)^{|E|}\exp\left(-\sum_{j\in E}a_j\right).}     \tag{2}
~~~

Thus one may remove all the primitive readings in a chosen low-dimensional span before bounding the sum. The last sum counts unlabelled supports once each. All the quantities on the right refer to a fixed finite list, without conditioning on any target.

Here is a sufficient bound for positive growth. For each large $n$ with $u_n$ small, it suffices to find one allowed $q$, one $V$ of dimension $O(n/(\ln n)^5)$ and costs with both $v\sum a_j$ and the last sum in (2) of order $O(n/(\ln n)^4)$. This gives the [sufficient Tauberian estimate](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#a-finite-experiment), since in the failure regime $u_n\to0$. One may use a constant cost of order $1/(v(\ln n)^4)$ per site. The complete sum in (2) need only be evaluated at weights at least $q e^{2gH/d}$.

## A stronger bound counting each carry only once

Fix the mask and a sampled word as a reference. Changing any subset of its retained bits adds the corresponding steps with prescribed signs, positive at a zero bit and negative at a one bit. Call a support available if all its bits are retained and their prescribed signs give one of the two returning signings.

Choose one representative $y$ for each pair $`\{y_E,-y_E\}`$ outside $V$. Let $p_y$ be the minimum cost $\sum_{j\in E}a_j$ of an **available** support with this pair of readings. Omit pairs for which none is available. For the next argument take strictly positive costs. Set $C=\sum_{j\ \mathrm{retained}}a_j$ and let $`B_*`$ be the number of integer vectors $(m_y)$ with both properties below.

* The cost $\sum_y |m_y|p_y$ is at most $C$.
* The following indexed list of algebraic numbers is dissociated, meaning all its binary subset sums are distinct.

~~~math
          \left(2^b y:\quad b\ge0,\quad 2^{b+1}-1\le |m_y|\right).
                                                                    \tag{3}
~~~

The zero vector counts. We claim that the number of compatible right readings at the observed target and residue is at most

~~~math
                             e^{\ell A} B_* .                         \tag{4}
~~~

For any other compatible word its change set returns in $G_q$. Split it into disjoint primitive returning subpatterns by successively removing a minimal nonempty one. Pieces with zero right reading or reading in $V$ do not matter for the increment modulo $V$. Every other piece is available. Collecting their signed readings gives an integer representation of this increment modulo $V$ costing at most $C$ by disjointness.

Now **relax disjointness**. For each represented increment modulo $V$ minimize the cost over all integer vectors representing it, breaking ties lexicographically in fixed coordinates. The search at cost at most $C$ is finite. There cannot be a nonzero integer vector $z$ with

~~~math
             \sum_y z_y y\in V,\qquad |z_y|\le |m_y|\quad\text{for all }y .
~~~

Indeed $m+z$ and $m-z$ represent the same coset and their costs average exactly the cost of $m$. One improves the cost or the tie. This also proves (3) **modulo $V$**. Subtract two equal subset readings of the list. The coefficients at each $y$ have absolute value at most $|m_y|$ by the geometric sum, and at least one is nonzero by uniqueness of binary digits. The relaxation is important because neither change of multiplicity has to be realizable by a new disjoint family.

For each coset the actual possible readings lie in an affine space of dimension at most $\ell$. Use the maximum of embedding magnitudes after multiplying each coordinate at a conjugate of modulus $r$ by $\max(1,r)^{2g}$. Differences of actual readings have norm at most $n$ by the two half expressions and at least $D$ when nonzero by divisibility and the algebraic norm, as above. Balls of radius $D/2$ with disjoint interiors in this affine span fit inside a ball of radius $n+D/2$. This proves (4).

In particular, the log number of compatible readings is at most

~~~math
                 \ell A+C+\sum_y \ln\left(1+\frac{2}{e^{p_y}-1}\right).
                                                                    \tag{5}
~~~

Drop (3), bound the indicator of the cost constraint by $\exp(C-\sum_y p_y|m_y|)$ and sum geometric series. There is a second bound replacing the sum in (5) by $\sum_{E\ \mathrm{available},\ y_E\notin V}\exp(-\sum_{j\in E}a_j)$. Indeed one can enumerate the original disjoint collections, ignoring disjointness only to bound their weighted sum by the product of $1+\exp(-\sum_{j\in E}a_j)$.

Here is how to use **the better bound separately for each pair of readings**. In the enumeration of the original collections, fix one pair $`\{y,-y\}`$. Group subcollections of this pair by their net integer multiplicity and take the minimum actual cost for each such multiplicity. Allow the choices at different pairs to ignore disjointness between pairs. The sum of the exponential weights for this pair is at most both the geometric series in (5) and the product over its available supports. Multiplication over pairs still counts every original coset at cost at most $C$. Therefore each pair may pay the smaller of the two log bounds.

For a constant site cost $\eta>0$, the contribution in expectation of a pair $`\{y,-y\}`$ can in particular be bounded by

~~~math
  \boxed{\displaystyle
     \min\left\{
       \ln\left(1+\frac{2}{e^{\eta D}-1}\right),
        \ 2\sum_{\substack{E\in\mathcal P_q\\ y_E=\pm y}}
                            (v e^{-\eta}/2)^{|E|}
                           \right\}.}                               \tag{6}
~~~

The first term follows from the minimum weight $D$. The second follows since the probability of availability is $2(v/2)^{|E|}$. In general the mean log number of compatible readings bounds the conditional entropy in (1), since this count is constant within a class. Taking expectations in the support bound now gives (2), including zero costs by continuity. At constant cost one may replace its last term, including the factor two, by the sum of the minima (6) over the distinct pairs outside $V$.

## A consequence on a single sampled word

Suppose uniform exponential growth fails. Put

~~~math
        W=n\frac{(\ln\ln n)^3}{(\ln n)^4},\qquad
        \eta=b W/(nv)
~~~

for a sufficiently small absolute $b>0$. Along infinitely many $n$, with probability at least $1-\exp(-\Omega(W^2/n))$ in the masks and sampled bits, the following holds simultaneously for every allowed odd $q$.

Fix any $O(W/\ln\ln n)$ extra sites at their sampled bits and any rational subspace $V$ of dimension at most $b W/\ln n$. The constant in the site allowance must be sufficiently small. Both choices may depend on the sampled word. Count only supports avoiding the fixed sites. Among the available primitive readings outside $V$, let $P_k$ count distinct pairs $`\{y,-y\}`$ of **minimum** available weight $k$. Then for some integer $k\ge D$,

~~~math
       \boxed{\displaystyle
       P_k\ \gg\ W\,
          \frac{\eta\,\exp(\eta k/2)}
                         {1+\ln(1+1/(\eta D))}.}                     \tag{7}
~~~

In particular these different primitive carries are all compatible with the **same** sampled bits on their supports. The supports need not be disjoint from one another.

To prove this, use the [typical class estimate with adaptive deletions](a-long-empty-interval-and-divisible-coefficients-in-the-ordinary-mask-test.md#typical-classes-and-adaptive-extra-deletions). It supplies at least $e^{c_0W}$ distinct compatible readings after these choices of fixed sites, for an absolute $c_0>0$. With the stated probability the mask also has size at most $4nv$ by the binomial tail, since $nv\gg W$ by the [density lower bound (6)](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#consistent-choices-across-widths). Apply (5) on the remaining sites, since increments vanish on the fixed ones. Take cost $\eta$ at each site. The first two terms cost at most $c_0 W/2$ by decreasing $b$. Consequently

~~~math
       \sum_{k\ge D}P_k\ln\left(1+\frac{2}{e^{\eta k}-1}\right)
                                                  \ge c_0 W/2 .
~~~

For $x\ge \eta D$ the log on the left with argument $x$ in place of $\eta k$ is bounded above by an absolute constant times $(1+\ln(1+1/(\eta D)))e^{-x}$. Use the geometric sum $\sum_{k\ge1}e^{-\eta k/2}\le2/\eta$ to obtain (7). This step counts distinct values, so repetitions of a carry by many different signed relations cannot account for (7).

### Independent short changes or very many different primitive readings

The same event gives the following alternative with absolute constants. Put $s=\lfloor W/(\ln n)^2\rfloor$ and $J=\lceil 16 nv/s\rceil$. At every allowed $q$ and after the same adaptive fixes, either

* there are at least $s/(4J)$ pairwise disjoint available primitive changes of weight at most $J$ with their right readings **linearly independent over the rationals modulo $V$**, or
* there are at least $\exp(c_1(\ln n)^2)$ distinct available primitive pairs outside $V$ at a common weight, for some absolute $c_1>0$.

In the first case every subset of these changes may be applied to the sampled word, giving different readings even modulo $V$. The dimension of this binary cube is $\gg W^2/(nv(\ln n)^4)$.

To see the alternative, greedily take a maximal disjoint family of available changes of weight at most $J$ whose right readings are independent modulo $V$. If the first case fails, their union has size at most $s/4$. Adjoin their readings to $V$ to give $V'$ of dimension at most $\ell+s$. Every available primitive change of weight at most $J$ outside $V'$ must meet this union by maximality. Thus a disjoint collection outside $V'$ uses at most $s/4$ short changes and at most $4nv/J\le s/4$ longer ones.

There are at least $\exp(c_0 W/2)$ compatible cosets modulo $V'$ by the same packing argument, since $(\ell+s)A\le c_0 W/2$ for small enough $b$ and large $n$. If $P$ denotes the total number of distinct available primitive pairs outside $V$, every represented coset modulo $V'$ is a sum of at most $s$ members with repetition from at most $2P$ signed choices. Including zeros and ignoring order gives at most $\binom{2P+s}{s}\le(\mathrm e(2P+s)/s)^s$ possibilities. Thus $P\ge\exp(\Omega((\ln n)^2))$. Grouping the pairs by their minimum available weights costs at most a factor $2n$, proving the second case.

In particular if $D>J$ only the second case is possible. This happens at the largest allowed odd $q$ whenever $u_n\le(\ln\ln n)^{-4}$ on the indicated subsequence, because $R/\ln\ln n\to\infty$ in that range while $J=O((\ln n)^6)$.

The remaining problem is to bound (2) or (6) at the required scale, or to exclude both alternatives above. The general positive growth assertion remains open.
