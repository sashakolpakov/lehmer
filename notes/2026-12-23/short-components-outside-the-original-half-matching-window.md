# Short components outside the original half matching window

## Absence of short returns on the original positions

Use the [reserved-position experiment and the two settings](how-primitive-returns-control-the-early-chance-of-a-half-matching.md#a-bound-uniform-in-the-reserved-position). We recall the parameters. We have powers $x^j$ on $[0,N)$. In characteristic zero take $x=\beta$ a nontorsion algebraic unit with $H=\ln M(\beta)\le1/10$. In a prime field take $`N=\lceil\log_2p\rceil`$, the order of $x$ at least $N$, and the log count $s$ per site of distinct subset sums below a sufficiently small absolute constant. Take $\beta$ to be the [common lift on twice the width](how-primitive-returns-control-the-early-chance-of-a-half-matching.md#short-returns-in-the-prime-cycle), with $H=\ln M(\beta)$. Put

~~~math
                  d=\deg\beta,\qquad h=H+d/N.
~~~

For a mask $J$ off $i$, let $`m_i(J)`$ be the overlap of the uniform subset sum law on $J$ with its translate by $x^i$, measured by summing the pointwise minimum. Write $`M_i(q)`$ for its mean under independent sampling of density $q$.

Put

~~~math
        B_K=\min\left\{\max\{K^2/h,3^K\},K^4/h\right\}.
~~~

**Theorem.** Take $K\ge2$ integral and assume that **on the original $N$ positions** every nonempty signed return, with coefficients in $`\{0,1,-1\}`$, has at least $K$ occupied sites. At a prime impose $K\le\exp(c\ln(1/s)/s)$ with $c>0$ sufficiently small. For every $`0<q<1`$,

~~~math
 \boxed{\displaystyle
         \max_{0\le i\lt N} M_i(q)
          \ll \left(C q B_K\right)^{K-1}.}                \tag{1}
~~~

In particular if $3^K h\le K^2$ this recovers the exponent and scale from the doubled interval without needing a gap bound or a condition on returns beyond the list. The estimate applies up to an absolute constant to the probability of matching at least half the words. For a uniform sample of size $b$ use $q=2b/(N-1)$ when this lies in $(0,1)$, by the [prefix coupling](how-primitive-returns-control-the-early-chance-of-a-half-matching.md#from-one-reserved-bit-to-all-signed-returns).

When $d\ge2N$ in the unit setting or $K>N$, the left side is zero by independence of the binary sums. Otherwise $h\le 3$. Enlarging $C$ makes (1) immediate for $`q B_K`$ above a small absolute constant. Assume below that this product is sufficiently small.

## Two bounds for a prescribed sum

Work first at $\beta$ on $W=[0,2N)$. For a signed vector let a subrelation mean a nonempty selection of its signed terms summing to zero, and put $`|v|=|\mathop{\mathrm{supp}}v|`$. For any sublist $I\subseteq W$ and any field value $y$, the weighted count of vectors $`v\in\{0,1,-1\}^I`$ with sum $y$ and no subrelation of cost below $K$ satisfies

~~~math
          \sum_v u^{|v|}\le\exp\big(CNu(CK^2u/h)^{K-1}\big)
                       \quad (0\lt u\le c h/K^2).                      \tag{2}
~~~

Indeed apply the [finite-width change of scalar product](how-primitive-returns-control-the-early-chance-of-a-half-matching.md#a-finite-width-change-to-the-contour-bound) and [extraction of large groups](../2026-12-22/a-two-sided-contour-bound-for-integer-relations.md#extracting-large-groups). Once the extracted groups are fixed the remaining family has a prescribed sum. Its weighted count is bounded by the constant Fourier coefficient of the nonnegative function in that proof, uniformly in the prescribed sum. This is the only step where $y$ enters, so the bound for zero applies unchanged. One can pad the other sites of $W$ by zeros.

We also need a count with a fixed number of terms. For $`1\le m<K`$ and $y\ne0$, the number of representations of $y$ by $m$ signed sites on $W$ with **no** subrelation is at most

~~~math
                              (C K^2/h)^{m-1}.                        \tag{3}
~~~

There is nothing to count unless $y\in\mathbb Q(\beta)$. For $m=1$ use nontorsion. For larger $m$ adjoin a single marked term of label $-y$ at time zero to form a primitive return. Primitivity follows since the complement of any proper returning selection containing the marked term would be a nonempty zero sum of ordinary terms. If reversing the list for the finite-width scalar product, first reverse the ordinary sites and rescale $y$ accordingly.

Here are details of the minor extension of the [shape count (4)](../2026-12-22/a-two-sided-contour-bound-for-integer-relations.md#summing-in-both-directions). Use two types of signed terms with basic labels $1$ and $y$, shifted by powers of $\beta$. Each type can occur once at a position. Shapes are normalized by translation and overall sign, ordering types to break ties at the first occupied position. Keep only shapes of nonzero value. Their embedding vectors are still cyclic, as they are embeddings of nonzero field elements. In the scalar product construction use cutoff $K+1$, and split shapes by partitions of the **terms**, including possible splits of the two types at one position. A pair of normalized children, a relative location and a relative sign determine the parent with its partition. Thus the sum of the shape weights at cost $a$ satisfies the same recurrence, with initial value two. Explicitly, writing this sum as $`N_a`$,

~~~math
      N_1=2,\qquad
      N_a\le \frac{C K^2}{h}
          \sum_{\substack{b+c=a\\b\ge c\ge1}}
                    c^2 N_b(1+N_c) \qquad (2\le a\le K).
~~~

Indeed the frame inequality can be used with the same weights $`\theta_f/(a^2(1+N_a))`$, and the square sum over relative locations is unchanged. The binary tree bound there gives at most $2(CK^2/h)^{a-1}$ good normalized shapes of cost $a$, after raising the absolute constant to absorb the threshold $4^{1-a}$ for goodness.

Starting from the signed terms of the primitive return, combine strong pairs as in that proof. Each proper merge gives a good shape since its label is nonzero. Until two terms or groups remain a strong pair exists, since otherwise the earliest group's shift functional gives one in absolute value on that group and less than one in total on all others. The two remaining groups have nonzero opposite labels. The child bearing the mark has its location fixed by the mark. For the other child of any prescribed shape there is at most one location and sign giving the required opposite value, by nontorsion. The two shape counts for costs $a$ and $m+1-a$ therefore cost at most $4(CK^2/h)^{m-1}$ before summing over $1\le a\le m$. The sign of the marked group is fixed. Absorb the factor $4m$ for $m\ge2$ in the absolute constant. This proves (3).

## A prescribed family of sums

A direct application of (3) to each possible sum can cost an exponential factor. We give a polynomial alternative that also permits an arbitrary common offset.

Let $B=C K^2/h\ge1$ be the base in (3). For integers $`0\le k,m<K`$ let $F(k,m)$ be the maximum number of signed vectors on $W$ of cost $m$, without any subrelation at $\beta$, whose reading belongs to

~~~math
           z+\left\{\sum_{j=1}^k \epsilon_j z_j:
                              \epsilon_j\in\{0,1,-1\}\right\}
~~~

for arbitrary $`z,z_j\in\mathbb Q(\beta)`$. We claim that for an absolute $`C_0`$,

~~~math
                F(k,m)\le D_k^m,\qquad
                D_k=C_0 B\max\{1,k\}^2.                              \tag{4}
~~~

Use induction on $m$, then on $k$. We have $F(k,0)=1$. When $m\ge1$ and $k\le2m$, (3) gives at most $3^k B^{m-1}$ candidates since a nonempty candidate has nonzero reading. Assume $k>2m$ and fix a family with $F=F(k,m)$ candidates. Put $t=\lceil k/(2m)\rceil$, so $`tm\le k<K`$.

For each candidate fix a coefficient vector $`(1,\epsilon_1,\ldots,\epsilon_k)`$ specifying its reading. Form ordered lists of $t$ candidates, each with an additional overall sign, with pairwise disjoint supports and no subrelation in the union of their oriented terms. After any valid prefix occupying $a$ sites we have $`a\le(t-1)m< k/2`$. For either fixed overall sign, a candidate meeting a prefix site has at most $2a F(k,m-1)$ choices by fixing the site and its sign and changing the offset. A disjoint candidate introducing a zero subsum must contribute $r\ge1$ of its terms to this subsum. These terms have at most $F(a,r)$ choices, since they must give the negative of a sum of prefix terms. Once they are fixed the remainder has at most $F(k,m-r)$ choices, again using the freedom in the offset. For $a\ge1$ the fraction of the proposed bound $`D_k^m`$ lost to all such exclusions is at most

~~~math
          \frac{2a}{D_k}+\sum_{r=1}^m (a/k)^{2r}
                   \le \frac{k}{D_k}+\frac13 <\frac25 .
~~~

The term $r=m$ uses the induction at the same $m$ with smaller $k$. With an empty prefix there are no exclusions.

Suppose $`F>D_k^m`$. At least $F/5$ candidates allow both orientations at each step. Choose one uniformly among these and then choose its orientation by an independent fair sign. The conditional probability of any one oriented vector is at most $5/F$, since at most two candidates can produce it.

Let $L$ be the sum of the stored coefficient vectors multiplied by the chosen signs. Its increments have conditional mean zero and squared norm at most $k+1$, so $`\mathbb E\|L\|^2\le t(k+1)`$. With probability at least $1/2$ its squared norm is at most $2t(k+1)$. There are at most $(C\sqrt t)^{k+1}$ integer vectors in that ball, by summing $`\exp(2(k+1)-\|L\|^2/t)`$ over the whole integer lattice and bounding the one-dimensional Gaussian sum by $1+\sqrt{\pi t}$.

Each such vector determines the total reading. By (3) that reading allows at most $B^{tm-1}$ signed unions, and each union admits at most $t^{tm}$ assignments to the ordered list. Counting the probability of the ball gives

~~~math
          \frac12\le (C\sqrt t)^{k+1} B^{tm-1}t^{tm}(5/F)^t ,
          \qquad F\le(C'B k^2)^m .
~~~

Indeed $k/t\le2m$, $t^{1/(2t)}\le2$ and $t\le k$. Taking $`C_0`$ large enough gives the contradiction proving (4).

## Returning vectors after the short returns are removed

Define $`Z_{K,x}(u)`$ to count signed vectors on $W$ of sum zero at $x$, including the empty vector, with no subrelation at $x$ below cost $K$, weighted by $`u^{|v|}`$. We claim that

~~~math
                  \ln Z_{K,x}(u)\ll Nu(CK^2u/h)^{K-1}
                               \quad (0\lt u\le c h/K^2).              \tag{5}
~~~

The unit case follows from (2). At a prime we give the projection argument since the count here excludes short subrelations.

Use the minimizing lattice $L$ and parameter $t\gg\ln(1/s)/s$ from the common lift. Let $\Pi$ be orthogonal projection off its real span and $\Gamma$ the projection of the integer kernel at $x$. Every sublattice of $e^{-t}\Gamma$ has determinant at least one by lifting a basis and adjoining it to $L$ in the minimization. All vectors at the same projection $w$ give the same reading at $\beta$. Any subrelation at $\beta$ would give a subrelation at $x$ by reduction.

For $w\ne0$ set $`z=w/\|w\|`$ and multiply the weights at this projection by $`e^{\tau\langle z,v\rangle}=e^{\tau\|w\|}`$ with $\tau>0$. On the sites $E$ where $`\tau|z_j|>1`$, fix the coefficients first. On the remaining list we can use (2) at activity $\mathrm e u$, since the remaining reading at $\beta$ is now fixed and the prohibition on short returns is inherited. Summing over the exceptional coefficients costs at most

~~~math
          \prod_{j\in E}(1+2u e^{\tau|z_j|})
                     \le \exp(C\tau^2/\ln(1/u)).
~~~

Indeed $\ln(1+2u e^b)\le Cb^2/\ln(1/u)$ for $b\ge1$, by splitting at $b=\tfrac12\ln(1/u)$, and $`\sum_j z_j^2=1`$. Removing the common tilt and optimizing $\tau$ gives a bound at projection $w$ of

~~~math
       \exp\big(CNu(CK^2u/h)^{K-1}-c\ln(1/u)\|w\|^2\big).
~~~

The bound at zero follows from (2) directly. The [Gaussian estimate for weakly stable lattices](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-t}\Gamma$ bounds the log of the Gaussian sum by $-2N\ln(1-u^{c'e^{2t}})$. This is $O(Nu^K)$ under the restriction on $K$, proving (5).

## Components of a random list

Draw $R\subseteq W$ at density $u=2q$. On $R$ use as edges the supports of primitive signed returns at $x$ of cost below $K$. Connected components are formed by joining any two sites in a common edge, including singleton components for isolated sites. Call a component large if it has at least $K$ sites. For any specified $j\in W$, conditional on $j\in R$, we have

~~~math
        \Pr(j\text{ belongs to a large component}\mid j\in R)
         \ll\left(C u B_K\right)^{K-1}.               \tag{6}
~~~

Indeed start with $j$ and add edges meeting the sites already reached and introducing at least one new site. Stop when the reached size is at least $K$, hence at most $2K-2$. Each edge is a primitive return at $\beta$, by the agreement of all short returns in the common lift. At a step introducing $m$ new sites, there are at most $3^K$ choices of coefficients on the old sites since fewer than $K$ sites have been reached. Their contribution is nonzero by primitivity. The new signed sites must give its negative with no zero subsum. By (3) there are at most

~~~math
                3^K(C K^2/h)^{m-1}\le
                       \big(\max\{3^K,C K^2/h\}\big)^m
~~~

choices in all. Alternatively (4) bounds all possible new signed vectors in one step by $(C K^4/h)^m$, since their readings belong to the signed span of the old labels. Each step therefore has at most $`(C B_K)^m`$ choices. For a total of $l$ new sites there are at most $2^l$ compositions into step sizes, and all those sites must be sampled at cost $u^l$. Sum the geometric bound for $l\ge K-1$ to get (6).

For a fixed $R$, let $Y$ be its fair binary sum at $x$ and $`Y_C`$ the partial sum on each component $C$. Put

~~~math
                       \mathcal E(R)=\mathsf H((Y_C)_C\mid Y)
~~~

in nats. Then

~~~math
                      \mathbb E\mathcal E(R)\le\ln Z_{K,x}(u).               \tag{7}
~~~

To see this, fix one reference word in each total fiber. Subtract it from a word realizing each tuple of component readings in that fiber. Peel off primitive subrelations below cost $K$ until none remain. Each peeled subrelation lies within a component, so its removal preserves all component readings of the difference. Distinct tuples must give distinct residual vectors. This bounds the conditional entropy by the log count of residual returns supported on $R$. Apply Jensen and average over $R$ to obtain (7).

## Exposing the components in random order

Fix an original target $i$. For $j=i,\ldots,i+N-1$ use the copy of its window $`W_j=[j-i,j-i+N)`$. For $j\in R$ define $`f_j(R)`$ as the mean overlap at $x^j$ on an independent half sample of $`(R\cap W_j)\setminus\{j\}`$. By thinning and translation,

~~~math
       \mathbb E\sum_{j=i}^{i+N-1}\mathbf1_{j\in R} f_j(R)
                                     =Nu M_i(q).                    \tag{8}
~~~

For fixed $R$ expose small component sums in independent uniform priority order on $[0,1]$, increasing with priority, then all large component sums. The chain rule given $Y$ adds up to $\mathcal E(R)$. Consider any one small component $C$ and any of the targets $j\in C$ of (8). Conditional on the priority $v$ of $C$ being at most $2^{-K}$, the later components can be coupled to cover all sites of the half sample used in $`f_j(R)`$ outside $C$. Indeed each other small component $C'$ is hit independently with probability at most $`1-2^{-|C'|}\le1-v`$, its probability of being later. Include every hit component among the later ones and complete independently on misses to give exactly the required probabilities. Large components are later automatically. The half sample inside $C$ can be drawn independently.

For each such coupled outcome, further disclose all bits outside the sampled sites and $j$. These disclosures determine all the earlier component sums. The remaining bits of $C$ lie in $`W_j`$ and number fewer than $K$. By the hypothesis on the original window they have distinct subset sums, so $`Y_C`$ together with the disclosures determines the bit at $j$. Thus

~~~math
         \mathsf H(Y_C\mid Y,\text{earlier sums})
            \ \ge\ \mathsf H(B_j\mid Y,\text{disclosed bits})
            \ \ge\ (\ln 2)\,m_j(\text{sampled sites}).
~~~

The last inequality is the binary entropy chord applied to the posterior bit probabilities. All priorities and sample choices are independent of the bits. Averaging over priorities and samples shows that the expected chain contribution of $C$ is at least $`2^{-K}(\ln2) f_j(R)`$ for each such $j$. There are fewer than $K$ of these targets per small component. Therefore the sum in (8) over small components is bounded by $K2^K \mathcal E(R)/\ln2$. The large components contribute at most the number of their target sites.

Apply (5) through (8) and divide by $Nu$. The factor $K2^K$ is absorbed in an absolute constant to the power $K-1$, proving (1). This removes the restriction on the larger window but still leaves open a fixed sampling fraction when $h$ becomes small.
