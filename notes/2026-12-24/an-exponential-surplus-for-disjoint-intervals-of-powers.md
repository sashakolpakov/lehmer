# An exponential surplus for disjoint intervals of powers

## A uniform gain in the block length

Let $p$ be an odd prime of bit length $n$, and suppose $x$ has order at least $n$ modulo $p$. Put

~~~math
        A=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
        Y=\sum_{\nu=1}^t x^{b_\nu} A ,
~~~

where the $t$ integer intervals $b_\nu+[0,m)$ are disjoint in $[0,n)$. Suppose the sums on the first $m$ powers with digits $0,\ldots,m^4$ are distinct. This applies in particular at one less than the first length with a collision for this rule.

**Theorem.** For some absolute $c>0$, for all sufficiently large $m$ and **all** $t\ge3$,

~~~math
                   \boxed{|Y|\ge (t+1)^m e^{cm}.}                    \tag{1}
~~~

For two intervals with starts differing by $q>0$, the following equivalence holds along sequences with $m\to\infty$.

~~~math
   \ln|A+x^q A|=m\ln 3+o(m)
       \quad\Longleftrightarrow\quad
       x^q=-x^a\ \text{for integers }a=o(m)
       \ \text{eventually}.                                         \tag{2}
~~~

Thus excluding signed shifts of size below $\delta m$ gives an exponential gain over $3^m$ for each fixed $\delta>0$. In fact for any nonzero $y$ in place of $x^q$ the criterion is $y=\pm x^a$ with $a=o(m)$. We prove this last assertion even for an injective digit box $0,\ldots,L$ with $L\to\infty$, provided the order is at least $4m$. In our original setting $n\ge m\log_2(m^4+1)$ by counting, so this order condition holds eventually.

The [exact bound](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#ordinary-sums-at-every-prime) gave $(t+1)^m$ and characterized equality. Here the new factor is exponential in $m$. The exponent per site in (1) still tends to zero as $t$ grows.

## Two independent lists

Write $I_j$ for the number of linearly independent labelled $j$-subsets of a list of rational vectors. We use three facts from the argument for two bases.

* The [number of distinct binary sums](../2026-12-20/an-exponential-gain-from-two-power-bases-at-equal-ranks.md#independent-sets-and-digit-sums) is at least $\sum_j I_j$.
* For two bases of rank $r$, with relative matrix $T$, put $`R=\mathbb E_J\min_{|K|=|J|}\mathrm{rank}\,T_{K^c,J}`$ for a uniform random subset $J$ of the columns. By [the matrix estimate (5)](../2026-12-20/an-exponential-gain-from-two-power-bases-at-equal-ranks.md#from-coordinate-subspaces-to-one-matrix) and [the counting estimate (7)](../2026-12-20/an-exponential-gain-from-two-power-bases-at-equal-ranks.md#the-gain-in-the-independent-set-counts),

~~~math
     \min_{P,D}\mathrm{rank}(T-PD)\le2240R,\qquad
     I_j\ge\binom rj 2^j 2^{R/32}\quad(2\le j\le r,\ j\ge r/2),      \tag{3}
~~~

where $P$ is a permutation matrix and $D$ diagonal.

* The [weighted independent set polynomial](../2026-12-20/an-exponential-gain-from-two-power-bases-at-equal-ranks.md#averaging-over-consecutive-pairs) of degree $j\ge1$ has concave $j$-th root on nonnegative weights.

Suppose now that each list is independent of size $r$, the combined rank being $r+a$. Quotient by $a$ members of the second list independent modulo the first. The first remains a basis and the remaining second vectors are independent. Every independent set there lifts with **any** subset of the deleted vectors. Each choice of $h$ remaining second vectors can be extended by arbitrary subsets of a suitable list of $r-h$ first vectors. Hence coefficientwise

~~~math
   \sum I_j z^j\ \ge\ (1+z)^a
                \sum_h\binom{r-a}h z^h (1+z)^{r-h}
               =(1+z)^{2a}(1+2z)^{r-a}.
~~~

For $a>0$, divide the coefficient at $j\le r$ by $\binom rj 2^j$. Keeping just the terms with degree at most $a$ from $(1+z)^{2a}$, the ratio on the right is bounded below by

~~~math
  \mathbb E\frac{\binom{2a}H}{2^H\binom aH}
        \ge\exp\left(\frac{\mathbb E H(H-1)}{4a}\right)
        \ge \exp(a/16-O(1))\qquad (j\ge r/2),
~~~

where $H$ counts hits on $a$ specified places in a uniform $j$-subset of $r$. For the first inequality use $\ln((2a-i)/(2a-2i))\ge i/(2a)$ in the product, then Jensen. For the second use $\mathbb E H(H-1)=a(a-1)j(j-1)/(r(r-1))$ for $r\ge2$.

Also complete the second list in the quotient to a basis with $a$ artificial vectors. Label them by the deleted vectors. An independent set for the completed pair injects into one of the same size for the original pair by replacing artificial labels with the deleted vectors and lifting the rest. Thus (3) applies as a lower bound to the original count too.

Consequently if $r=m-o(m)$, $m\to\infty$ and for **one** $r/2\le j\le r$ the count is at most $\binom rj2^j e^{o(m)}$, then $a,R=o(m)$. All but $o(m)$ second vectors match distinct first vectors up to nonzero rational scalars and errors spanning dimension $o(m)$. Indeed the diagonal has at most $2240R$ zeros since the completed matrix is invertible. Undoing the quotient adds at most $a$ error dimensions.

## Lattice estimates

For $N$ columns in the prime group let $\Lambda$ be the integral kernel. At price $u$ choose a sublattice $M$ of largest rank minimizing

~~~math
                 B(u)=\ln\det M + u(N-\mathrm{rank}\,M),
~~~

using Euclidean covolume. Write $V=\mathbb Q^N/\mathrm{span}_{\mathbb Q}M$. Each single prime value of the binary sum comes from at most

~~~math
                          \exp(40Nu e^{-2u})                        \tag{4}
~~~

values in $V$ when $u\ge9$. Indeed subtract a fixed word and project orthogonally off $M$. Every rank-$`j`$ sublattice of the projected kernel has determinant at least $e^{uj}$ by [optimality](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The projected differences have norm at most $\sqrt N$. Apply the [Gaussian count](../2026-12-19/the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#from-a-single-small-class-to-the-whole-word). The same multiplicity bound holds after any further rational quotient.

In one block injective on digits $0,\ldots,L$, any rank-$`k`$ lattice $\Delta$ in the block kernel satisfies

~~~math
                        \ln\det\Delta\ge k\ln L-\tfrac m2\ln2.        \tag{5}
~~~

Project the unit cube off the span of $\Delta$. The volume of this projection is the sum of the absolute maximal minors of an orthonormal row matrix for the projection, hence at most $\sqrt{\binom mk}$ by Cauchy–Binet. The volume formula follows by adding segments in turn, each increasing volume by its length times the volume projected perpendicular to it, and inducting on dimension. By slicing, some parallel $k$-section has volume at least $2^{-m/2}$. After dilation by $L$ it injects modulo $\Delta$ since any nonzero integral difference there in the kernel would contradict the digit box. This proves (5).

Intersecting an integral lattice with a coordinate subspace cannot increase determinant, since projection onto the complementary coordinates has integral image of covolume at least one. We also use $\det(J+K)\le\det J\det K$ for integral lattices. Extend a basis of $J\cap K$ to bases on both sides when the intersection is primitive in both, then project off the common span and use the volume inequality. In general use the saturations of the intersection inside each lattice for computing the projected covolumes. The common part of the sum contains the sum of those saturations, whose determinant is at most that of either one, giving the same inequality.

## How simultaneous shifts force a common displacement

Write $E_i,F_i$ for the two coordinate lists at $x^i,yx^i$ for $0\le i<m$. Let $M_0$ be **any** integral lattice in this kernel with

~~~math
           \mathrm{rank}\,M_0=m+o(m),\qquad
           \ln\det M_0=o(m\ln L),\qquad L\to\infty .
~~~

Suppose there is a matching on $m-o(m)$ indices $i$ with $\sigma$ injective and $c_i\in\mathbb Q^\times$, such that

~~~math
                         F_i-c_i E_{\sigma(i)}
~~~

span dimension $o(m)$ modulo the span of $M_0$. Put $a_i=\sigma(i)-i$. For each fixed $0<\delta<1/2$, except for at most $2\delta m+o(m)$ indices, the pair $(a_i,c_i)$ occurs at least $\delta m/2$ times.

To see this, for every integer $|h|<m$ restrict $M_0$ to the coordinates surviving the shift by $h$ in both blocks and shift this restriction. Its sum with $M_0$ lies in the kernel by multiplication by $x^h$. Its log determinant is at most $2\ln\det M_0$. By (5) the part on either axis has rank $o(m)$, uniformly in $h$. Thus the sum has rank at most $m+o(m)$, so the shifted restriction contributes only $o(m)$ dimensions modulo $M_0$.

Consider the matched $i$ with $i+h$ matched and $\sigma(i)+h$ in range. The span of their error vectors intersects the rational span of the restricted lattice in codimension $o(m)$ within the error span, since all these vectors are supported on surviving coordinates. On shifting them, their images modulo $M_0$ therefore still span dimension $o(m)$. Subtract the errors at $i+h$. The vectors

~~~math
                    c_{i+h} E_{\sigma(i+h)}-c_i E_{\sigma(i)+h}
~~~

have rank $o(m)$ even before quotienting, by (5) on the first axis. Each coordinate occurs in at most two columns. A row basis thus meets at most $o(m)$ nonzero columns, so all but $o(m)$ columns vanish, uniformly in $h$.

Summing over $h$ gives $o(m^2)$ failures of $(a_j,c_j)=(a_i,c_i)$ among matched pairs with $j+a_i$ in range. All but $o(m)$ rows $i$ have $o(m)$ failures. When $|a_i|\le(1-\delta)m$ there are at least $\delta m-o(m)$ eligible $j$. Larger absolute displacements require $i$ within $\delta m$ of an end. This proves the assertion.

## Two blocks at the prime

Take $N=2m$ and $u=\sqrt{\ln L}$. The minimizer has $\ln\det M\le2mu=o(m\ln L)$. By (5) both blocks retain rank $m-o(m)$ in $V$. Trim each to an independent list of the same length $r=m-o(m)$. The coefficient bound for two independent lists and (4) already give $|A+yA|\ge3^{m-o(m)}$.

Suppose $\ln|A+yA|\le m\ln3+o(m)$. Choose a mode $j$ of $\binom rj2^j$, which is at least $r/2$ for large $r$. Its value is at least $3^r/(r+1)$. By the binary sum bound and (4) the independent count is at most $3^m e^{o(m)}$. We obtain the matching above and $\dim V=m+o(m)$, the latter because the trimmed vectors span dimension $r+o(m)$ and only $o(m)$ vectors were removed. Thus $M_0=M$ meets the shift hypotheses.

Quotient $V$ further by the errors and retain $m-o(m)$ matched pairs with independent first vectors there. Each contributes three distinct totals for $c_i=\pm1$, four otherwise. Multiplying the counts and using (4) shows that all but $o(m)$ scalars are signs. Discard the others.

Now fix $\delta$ as above. Suppose a type $(a,c)$ with $c=\pm1$ occurs on $k\ge\delta m/2$ retained indices but $y\ne c x^a$ at the prime. On these indices the four bit choices give three quotient totals, of multiplicities $1,2,1$. At the double choice, switching the bits between the two possible assignments changes the prime reading by $(y-c x^a)x^i$ up to orientation. For any fixed tuple of totals, choose one representative at all other indices. Independent switches at the double choices all give different prime readings, by injectivity of the binary digit box. Distinct tuples give distinct readings in the last quotient, so any single prime reading occurs for at most $e^{o(m)}$ tuples by (4). Summing the multiplicities gives

~~~math
                          |A+yA|\ge e^{-o(m)}4^k3^{m-o(m)-k},
~~~

a contradiction. Hence for each fixed $\delta$ at least $(1-2\delta)m-o(m)$ indices have $y=c_i x^{a_i}$. There is at most one such signed displacement in $(-m,m)$ since the order is at least $4m$. Consequently a single displacement occurs $m-o(m)$ times. It must have $|a|=o(m)$ since there are at most $m-|a|$ pairs with displacement $a$.

Conversely $y=\pm x^a$ gives at most $3^{m-|a|}4^{|a|}$ sums when $|a|<m$, by counting shared powers. This proves the general criterion. For $y=x^q$ with $m\le q\le n-m$ a positive sign is impossible since $0<q-a<n$. This proves (2).

## Bounded numbers of intervals

If (1) fails, pass to a sequence with $m\to\infty$, $t\ge3$ and $\ln|Y|\le m\ln(t+1)+o(m)$. Suppose first that $t$ stays bounded, passing to fixed $t$. Start with any pair and add the other intervals. At each step the current size has bounded $m$-th root. The [cube addition inequality (2)](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#addition-of-a-cube-with-a-large-injective-box) increases this root by at least one, since $L=m^4$. Thus each pair has size at most $(3+o(1))^m$.

Order three starts and write $q_1,q_2$ for the consecutive differences. By (2) we have $x^{q_i}=-x^{a_i}$ with $a_i=o(m)$. Multiplication gives $x^{q_1+q_2}=x^{a_1+a_2}$, impossible since $0<q_1+q_2-a_1-a_2<n$ eventually.

## A growing number of intervals

It remains to rule out such a sequence with $t\to\infty$. Write $N=tm$ and $\rho=N^{-1}\ln|Y|=O(\ln t/t)$. The [bound for separated intervals](separated-intervals-with-few-sums-have-few-generating-shifts.md#a-lower-bound-independent-of-the-gaps) gives $t\le(\ln m)^{10}$ eventually. In particular $(\ln t)^3=o(\ln m)$.

Use a single minimizer on all $N$ positions with $u=\ln t$. By [the support comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) and nonnegativity of log covolumes,

~~~math
    \ln\det M\le B(u)
          \le \frac{u}{\ln\sqrt2} B(\ln\sqrt2)
          \ll u\ln|Y|\ll m(\ln t)^2 .
~~~

By (5) each block retains rank at least $m-O(m(\ln t)^2/\ln m)$ in $V$. Trim each block separately to a common independent size $r=m-o(m/\ln t)$. The log loss in (4) is $O(m(\ln t)/t)=o(m)$.

We need one more property of $V$. The [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) supplies a nontorsion algebraic unit $\beta$ reducing to $x$ with $\ln M(\beta)=o(1)$, where $M(\beta)$ denotes Mahler measure. Its construction makes every row of the full interval minimizer at price $\gg\ln(1/\rho)/\rho$ vanish at $\beta$. This price exceeds $u$, so the [nesting of minimizers](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a rational linear map from $V$ to $\mathbb Q(\beta)$ taking each column to the corresponding power of $\beta$.

The degree $d$ of $\beta$ is at least $m/2$ eventually. Indeed the $(m^4+1)^m$ digit sums retain distinct readings at $\beta$ by reduction. At each embedding $z$ of $\beta$ their absolute values are bounded by $m^5\max(1,|z|)^m$. Partition each real coordinate and each of the two coordinates for one embedding in every complex pair into intervals of length $1/2$. Different readings cannot occupy one box by the nonzero integer norm of their difference. Hence $(m^4+1)^m\le(Cm^5)^d M(\beta)^m$, as required.

**Claim.** Along this sequence, for some $\eta>0$ every pair of trimmed blocks and every $r/2\le j\le r$ has at least $\binom rj 2^j e^{\eta m}$ independent $j$-subsets eventually.

Otherwise pass to a subsequence and choose a bad pair and size on each member with ratio $e^{o(m)}$. The two-list argument gives the matching and rank $m+o(m)$ on the whole pair in $V$. Intersect $M$ with the coordinate space of the pair to get $M_0$. Its rank is $m+o(m)$ and its log determinant is $o(m\ln L)$. Its rational span is the whole kernel of the map on pair coordinates to $V$. Divide the prime readings by the earlier starting power to apply the shift argument. There is one type $(a,c)$ repeated on at least $m/8$ indices, taking $\delta=1/4$.

Under the map to $\mathbb Q(\beta)$ these error vectors have values

~~~math
                      \beta^{b+i}(\beta^q-c\beta^a),
~~~

where $b$ is the first start and $q\ge m$ is the difference. The common factor in parentheses cannot vanish. Otherwise $\beta^{q-a}$ is a rational algebraic unit and hence $\pm1$, contradicting nontorsion. Some interval of at most $d$ consecutive indices contains at least half these indices, as $2d\ge m$. Their images are independent over $\mathbb Q$ by the degree, contradicting the error rank $o(m)$. This proves the claim.

Partition the $t$ lists into pairs and at most one singleton. Choose a part with probability its size divided by $t$. Give the columns in it weight $t$ divided by its size and all others zero. Each expected weight is one. The concavity used in (3) gives, for the total count on the trimmed lists,

~~~math
   I_j^{1/j}\ge\binom rj^{1/j}t
       \left((1-\theta)+\theta e^{\eta m/j}\right)
       \ge\binom rj^{1/j}t e^{2\eta m/(3j)}
       \qquad (r/2\le j\le r),
~~~

where the probability $\theta$ of a pair is at least $2/3$. At a mode of $\binom rj t^j$ the latter coefficient is at least $(1+t)^r/(r+1)$ and $j\ge r/2$. The binary sum bound and (4) therefore give

~~~math
          \ln|Y|\ge r\ln(1+t)+2\eta m/3-o(m)
                    =m\ln(1+t)+2\eta m/3-o(m),
~~~

a contradiction. The sequence argument proves the uniform assertion (1).
