# The critical binary count on random rows with a fixed number of periods

## A statement in the original prime cycle

Suppose uniform exponential growth fails. Use any minimizing pair $(p,x)$ in the [retained dyadic bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Thus $p$ has $n$ bits, $x$ has order at least $n$ and

~~~math
 S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
 s=S/n\to0,\qquad Q=2S-\ln\left|\sum_{i=0}^{2n-1}\{0,x^i\}\right|.
~~~

Take any positive integer stride $q\le n$ and sample a uniform set $A$ of $m$ out of its $q$ residue classes, with

~~~math
                 qs\to\infty,\qquad qs/m\longrightarrow\rho
                                \in(0,\infty).
~~~

Fix a positive integer $B$. Write $`E_x(J;b)`$ for the negative log largest atom of the sum of $`b_i x^i`$ with independent fair bits as coefficients, $i\in J$, where $`b_i\in\{1,\ldots,B\}`$. Let $`\mathsf H_x(J;b)`$ be the Shannon entropy of the same sum in nats. The log number of distinct sums is at least each of these quantities. Put $w=\min(\rho,\ln2)$.

**Fixed number of periods.** For any fixed positive integer $L$, with probability tending to one we can erase $o(m)$ whole rows from $A$, leaving $A'$, so that

~~~math
   \boxed{\displaystyle
       E_x(J;b)\ge (w-o(1))|J|
       \quad\text{for every } J\subseteq
           (A'+q[0,L))\cap[0,n)\text{ and every }b.}                 \tag{1}
~~~

Here all the intervals of exponents are integral. The coefficients can vary from site to site. There is no primality condition on $q$ and no lower bound on $q$ in terms of the degree of a lifted unit.

**All periods.** If also $Q=O(qs)$, with probability tending to one we can erase $o(m)$ whole rows so that

~~~math
   \boxed{\displaystyle
       \mathsf H_x(J;b)\ge (w-o(1))|J|
       \quad\text{for every } J\subseteq
           (A'+q\mathbb Z)\cap[0,n)}                                 \tag{2}
~~~

simultaneously for all coefficients constant on each row. In particular we can take all $`b_i=1`$. The condition on $Q$ holds for $q\ge n s^{33/100}$ by [bound (5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands).

For example take $m$ nearest to $qs/\ln2$ with $q\ge n s^{33/100}$ and $q/n\to0$. Then the retained rows supply $(1+o(1))S/\ln2$ sites. Every nonempty subset of these sites has $`2^{(1-o(1))|J|}`$ different sums. For general $\rho$ in this stride range the rate in (2) for ordinary bits is sharp by using all retained sites and bounding their log count above by both $S$ and their number times $\ln2$. The sample itself occupies a vanishing fraction of the original sites. Uniform growth on all $n$ sites remains open.

## A rank estimate with a varying stride

Work first at nontorsion algebraic units $\alpha$ with $H=\ln M(\alpha)\to0$ and $M=qH\to\infty$. Here $M(\alpha)$ is Mahler measure. At each $`0\le i<q`$ use a sublist of a fixed finite list of integer polynomial vectors $v(T)$ in a fixed output dimension, of degrees below $L$. Give each listed entry the value $\alpha^i v(\alpha^q)$, and let $`d_i`$ be the rational dimension of the span of the polynomial vectors used at $i$, **before evaluation**. Independently offer a Poisson number of copies of each entry with mean $`\delta H/p_0`$ and accept each copy independently with probability $`p_0`$. Let $Z$ be the sum of accepted entries and $N$ the list of offer counts.

For each $\epsilon>0$, on a further subsequence of every subsequence, there is a fixed $C>0$ such that for every sufficiently small fixed $\delta>0$ and $`p_0=e^{-C/\delta}`$, eventually

~~~math
                \mathsf H(Z\mid N)\ge H\sum_i d_i-\epsilon M         \tag{3}
~~~

uniformly in the assignments. Three details are needed to apply the [polynomial direction proof](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) to this varying stride.

First, for every fixed nonzero rational polynomial $P$, $P(\alpha^q)\ne0$ eventually. Otherwise set $\beta=\alpha^q$ in the finite list of roots of $P$. The relative norm of $\alpha$ down to $\mathbb Q(\beta)$ is a unit $u$ with $u^q=\beta^{[\mathbb Q(\alpha):\mathbb Q(\beta)]}$, so it is nontorsion. Its log measure is at most $H$ by taking the products over embeddings above each embedding of the smaller field. Its degree is bounded, impossible by finiteness of monic polynomials of bounded degree and measure.

Second, repeat the list independently on $R$ consecutive intervals of length $qL$, multiplying the values on interval $j$ by $\alpha^{jqL}$. Choose $R\to\infty$ so large that $d\ln(6D)=o(DH)$ for $D=qLR$ and $d=\deg\alpha$. The repeated conditional entropy is at most $R$ times the original by independence and the chain rule. The rank is $`R\sum_i d_i`$ since the separate packets on $i+q[0,L)$ and their repeats have disjoint coordinates. Thus it suffices to apply the rank proof to this list at error $\epsilon DH/L$.

Third, in that proof partition $[0,D)$ into $q$ chains starting at $0,\ldots,q-1$ with step $q$ and length $LR$. Use the variable $T$ for a single step **along a chain**. We spell out why the proof gives the same bound.

* In the [contradiction choice of intensities](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#choosing-the-scales-in-a-possible-counterexample) take the scalar tolerance below $\epsilon/(4L)$ for scalar output. Choose the violating indices after fixing their intensities as there, requiring the offer means at most one. The [scalar estimate](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) is available for all subsets of the actual integer positions at once. Repeating after the choice of index does not affect it.
* Take direct sums of fixed finite types of spaces on consecutive blocks of fixed length along each chain. Discarding the last partial blocks costs $O(q)$ dimensions at any fixed block length, negligible compared with $D$. The original lists already have block length $L$. For the [normalized limits and submodularity (3)–(5)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#entropy-of-a-block-subspace), the full width in the embedding count is $D$ and the total number of entries is $O(D)$. All basis comparisons are within fixed finite types, so the bounds on integer combinations and the numbers of uses are independent of $q$. The normalizations for dimension and entropy are $D$ and $DH$.
* For the [near maximizer and its translates (6)–(8)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-space-of-nearly-largest-shortfall), group blocks separately in each chain. Shifting by $a$ steps multiplies values by $\alpha^{qa}$. The normalized loss in trimming groups of length $b$ for a shift of $a$ or a multiplier of degree $a$ is at most $`(w_0+a)/b+o(1)`$ when the basic blocks have length $`w_0`$. Multiplication by $P(T)$ preserves dimension and preserves entropy of its image by the first observation. Thus the pivot difference bound (7) there holds for shifts by $qa$ in ordinary positions, uniformly in the sense that the same limiting bound applies to every fixed $a$. The sums and intersections used for the maximal shortfall are still direct sums of finite types on the grouped blocks.
* The [72 polynomial multipliers (9)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-finite-polynomial-spanning-lemma) depend only on the finite types and block lengths. Use exactly the same multipliers on every chain. In the [last pivot count (10)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#closing-the-rank-bound) each pair counted is in one chain at a distance $qa$ for $`1\le a<b`$. Sum the counts over all chains before normalizing. The final scalar probes are on one subset of the actual powers with one common nonzero multiplier $`\alpha^{qb}P_*(\alpha^q)`$, where $`P_*`$ denotes the common polynomial in (9) there. Hence the same scalar lower bound contradicts the maximal shortfall. For vector output, [eliminate within each block in order of output coordinates](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#several-output-coordinates), taking the scalar tolerance smaller by the output dimension. These operations use only the same finite types.

This gives (3). In particular the width used to justify the embedding bound can be arbitrarily large even for a test with just two periods.

## The largest atom with weights supplied after sampling

Now let $`\rho_q=M/m\to\rho\in(0,\infty)`$ and fix $L,B$. At each site of $A+q[0,L)$ take independent digits on $`\{0,\ldots,B\}`$ with arbitrary probability laws $`\mu_{it}`$, $i\in A$, $`0\le t<L`$. For every fixed $\epsilon>0$, except on an $`e^{-\Omega_\epsilon(m)}`$ fraction of the samples, simultaneously for all the laws the negative log largest atom of the sum at $\alpha$ is at least

~~~math
     \sum_{i\in A,\,0\le t\lt L}
       \min\big(\rho_q,-\ln\|\mu_{it}\|_\infty\big)-\epsilon m.       \tag{4}
~~~

All fixed parameters and the sequence are allowed in the probability constant. We include the entropy calculation to account for the common sampled row index of the $L$ digits.

Following the [normalization of digit weights](../2026-12-20/the-largest-atom-after-choosing-local-polynomial-multipliers.md#normalizing-the-digit-weights), let $W(A)$ be the maximum weight of one fiber. A word has weight equal to the product over its sites, using arbitrary digit weights in $[0,1]$ at each site summing to at most $`e^{\rho_q}`$ there. Each weight vector can be chosen at a vertex of this polytope, by optimizing one at a time. There are at most $`C_B`$ choices per site since at most one entry is fractional and it must then saturate the sum constraint. We have $W(A)\ge1$. Scaling each probability vector by $`\exp(\min(\rho_q,-\ln\|\mu_{it}\|_\infty))`$ shows it suffices to rule out $\ln W(A)>\epsilon m$.

Suppose that event has probability $e^{-o(m)}$ on a subsequence. Choose $A$ uniformly conditional on it. Fix maximizing weights and target deterministically given $A$. Draw $h\ge2$ independent words from the chosen fiber given $A$, with probabilities proportional to their weights. Give the rows a uniform random order. Denote the resulting sequence of letters by $Y$, its ordered positions alone by $`Y_0`$, and the sum of log weights over all $h$ words by $\ell$. Each letter consists of $i$ and a matrix of $h$ rows of $L$ digits. Then

~~~math
 \mathsf H(Y)+\mathbb E\ell
     =\mathsf H(Y_0)+h\mathbb E\ln W(A)
     \ge m\ln q+h\epsilon m-o(m),                                   \tag{5}
~~~

since $m=o(q)$. Regard each matrix row as a polynomial of degree below $L$. Subtract the first one from each of the other $h-1$ to obtain a polynomial vector $v$. The values $\alpha^i v(\alpha^q)$ sum to zero.

Take a prefix $P$ of length $b$, followed by a block of length $r$, with $b+r\le m/2$. Given $P$ let $\pi$ be the next-letter distribution and $\nu$ its position marginal. Mark each letter with mass at least $\eta/q$ in $\pi$ for small fixed $\eta>0$ and take $`d_i`$ to be the formal rank of the marked vectors at $i$. For the sum $`T_0`$ of the block values, the [exchangeable block and probe comparison (6)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) gives, for any $\xi>0$,

~~~math
 \mathsf H(Y)\le m\mathbb E\mathsf H(\pi)-\mathsf H(T_0\mid P)+O_{h,L,B,\rho}(b),
 \qquad
 \mathsf H(T_0\mid P)\ge H\mathbb E\sum_i d_i-\xi m.                  \tag{6}
~~~

Indeed the letter sequence is exchangeable, the list of possible letters per position is bounded at fixed $h,L,B$, and $\mathsf H(Y)\ge m\ln q-o(m)$ by (5) and $\ell\le0$. Hence the next-letter entropy has bounded total drop through half the list, and the block and suffix determine the same sum given the prefix. The block sum has conditional entropy $`O_{h,L,B}(m)`$ by the first inequality. Choose the probe parameter $C$ from (3) first at the required accuracy, then take the allowed entropy drop $\kappa$ sufficiently small at fixed $\eta,C$. Use the geometrically growing intervals in the cited comparison, giving $b\le\kappa r$ and $r/M$ bounded below at fixed $\kappa$. Only then choose $\delta$ sufficiently small compared with that lower bound. This makes the comparison error arbitrarily small in units of $m$, after passing to the subsequence in (3). In particular $b/m$ can be taken arbitrarily small. There is one type of probe per distinct marked vector at each position, using (3) in dimension $h-1$.

By exchangeability and the chain rule for positions,

~~~math
 m\ln q-o(m)\le\mathsf H(Y_0)\le
      b(\ln q+hL\ln(B+1))+(m-b)\mathbb E\mathsf H(\nu).
~~~

Thus $`\mathbb E\|\nu-\mathrm{Unif}\|_1=O_{h,L,B}(\sqrt{b/m})+o(1)`$ by Pinsker. The marked matrices at a given $i$ belong to a rational subspace of dimension at most $`L+d_i`$ by taking the inverse image of the difference map. Project injectively onto at most $`L+d_i`$ digit coordinates. For each possible choice of the $L$ weight vectors the sum of products of the weights of marked matrices is at most $`e^{\rho_q(L+d_i)}`$, since all omitted factors are at most one. Sum over the at most $`C_B^L`$ choices to dominate the actual weight of each marked letter even when $A$ is unknown.

Use the entropy inequality against these dominating weights at each position given $P$. The expected fraction of unmarked letters is at most $(B+1)^{hL}\eta$. Their flags and digits cost $`O_{h,L,B}(\eta\ln(1/\eta))`$ per letter and their log weights are nonpositive. With $`\ell_1`$ the log weight of the next letter, this gives

~~~math
 \mathbb E[\mathsf H(\pi)+\ell_1]
  \le \ln q+L(\ln C_B+\rho_q)
       +\frac{\rho_q}{q}\mathbb E\sum_i d_i
       +O_{h,L,B,\rho}\big(\eta\ln(1/\eta)+\sqrt{b/m}\big)+o(1).
~~~

Every letter has the same expected log weight. Multiply by $m$ and use (6). The rank terms cancel since $`m\rho_q/q=H`$. In (5) this forces $`h\epsilon\le L(\ln C_B+\rho)`$ after taking all fixed errors arbitrarily small and taking limits. Choosing $h$ larger from the outset gives the contradiction. This proves (4).

## Passing to arbitrarily many periods

Work still at the unit. For integer $v\ge1$ let $D(v)$ denote the log of the largest number of pairs of block values giving the same output $a+\alpha^v b$, where $a,b$ range over readings of $v$ digits in $`\{0,\ldots,B\}`$. In other words, the inputs form a Cartesian square of sets of values, with each pair counted once. A sufficient condition for the infinite-period assertion below is that either

~~~math
 \begin{aligned}
    &d\ln(4q)=O(qH),\qquad\text{or}
    \\ &\text{some }n\ge q\text{ satisfies }\quad
          D(n)=O(qH),\qquad d\ln(4n)=o(nH).
 \end{aligned}                                                       \tag{7}
~~~

For every $v$,

~~~math
                         D(v)\le d\ln(1+4Bv).                         \tag{8}
~~~

Indeed in one fiber subtract a fixed pair from every pair. For the right differences $z$ both $z$ and $\alpha^v z$ have signed representations with coefficients bounded by $B$. At a conjugate $a$ with $`|a|\le1`$ use the first representation and at $`|a|>1`$ the second. Thus all conjugate coordinates of $z$ have modulus at most $Bv$. Distinct differences have sup distance at least one by the integral norm. In real coordinates using real and imaginary parts for one member of each conjugate pair, open cubes of side $1/2$ centered at these points are disjoint. This proves (8) by comparing volumes. Also $D(v)\le D(n)$ for $v\le n$ by padding the first block at its beginning and the second at its end.

Fix a row coefficient $`b_i\in\{1,\ldots,B\}`$ for every label. For a set $V$ of labels let $`f_b(V)`$ be the limit of the Shannon entropy on $V+q[0,k)$ divided by $k$, with independent fair bits and row coefficients $`b_i`$. The limit exists by subadditivity, and $`f_b`$ is increasing and submodular since each entropy increment is a mutual information decreasing under independent addition.

For any fixed $L$, put $P=Lq$. Join $2^j$ blocks of this length in a binary tree and let $j\to\infty$. The entropy loss at a join with child length $v$ is at most $D(v)$ by conditioning the pair of independent readings on their sum. Consequently

~~~math
       L f_b(V)\ge
        \mathsf H_\alpha(V+q[0,L);b)
           -\sum_{j\ge0}2^{-j-1}D(2^jP).                            \tag{9}
~~~

Under the first condition in (7) the sum is $`O(d\ln(4q))+O_B(d\ln(2L))`$ by (8). Under the second, terms with $2^jP\le n$ cost at most $D(n)$ in all. The remaining terms cost $`O_B((P/n)d\ln(4n))`$ for $P\le n$, and $`O_B(d\ln(4P))`$ for $P>n$. In both cases the total is bounded by $`C_* qH+o_L(LqH)`$ with $`C_*`$ independent of $L$, the little-oh taken along the sequence at fixed $L$.

Apply (4) to every subset $V\subseteq A$ at once by fixing all digits outside $V$ to zero, using uniform digits on $`\{0,b_i\}`$ in $V$. Shannon entropy dominates negative log peak. In (9) choose $L$ sufficiently large for any prescribed error tolerance, then the accuracy in (4), then take the sequence limit. Since $qH\asymp m$, with probability tending to one,

~~~math
       f_b(V)\ge w|V|-o(m)
               \qquad(V\subseteq A,\ \text{all row coefficients }b). \tag{10}
~~~

This order of limits only requires (4) for fixed $L$.

## Removing rows once

Suppose the uniform error in (10) is at most $\zeta m$, with $\zeta>0$ tending to zero sufficiently slowly. Take disjoint violating sets of labels $V$ with $`f_b(V)<(w-\sqrt\zeta)|V|`$ for some row coefficients, until no further one can be chosen. The coefficients combine on the union and $`f_b`$ is subadditive there. Thus (10) on the union bounds its size by $\sqrt\zeta m$. Remove this union, obtaining $A'$.

For any finite subset $J$ of $A'+q\mathbb Z$ let $`V_t`$ be the set of labels occurring at least $t$ times in $J$. By the [sorting argument (3)](../2026-12-22/all-the-subsets-of-a-random-sample-of-residue-classes.md#sorting-the-surviving-positions-within-each-row),

~~~math
 \mathsf H_\alpha(J;b)\ge\sum_{t\ge1}f_b(V_t)
                         \ge(w-\sqrt\zeta)|J|.
~~~

Indeed translate $J$ by $0,q,\ldots,(k-1)q$, and replace pairs of sets by their union and intersection according to a sorting network. Shannon submodularity applies since coefficients are constant on rows. The $t$-th level contains $`V_t`$ throughout $`k-O_J(1)`$ consecutive periods after a common shift. Divide by $k$ and let $k\to\infty$ with $J$ fixed. This proves the assertion for all finite sets at the unit.

For the finite number of periods in (1), no hypothesis (7) is needed. Apply (4) to every subset of $A+q[0,L)$ with the other digits fixed to zero. Use the same deletion argument on disjoint sets of **sites** for negative log peak with coefficients varying by site. This quantity is subadditive on disjoint sets since choosing a largest atom for each set gives a lower bound on the probability of their sum. Thus the union of the violating sets has $o(m)$ sites. Delete all rows meeting this union.

## Returning to the prime

The [retained band estimates (4)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) give a unit $\alpha$ minimizing the binary count at $n$, reducing to $x$, with $H\sim s$ and $d\ln(4n)=o(ns)$. The binary partitions agree through $2n$. Also every equality of readings using digits through $B$ on $[0,n)$ agrees at $\alpha$ and at $x$, since a nonzero difference at $\alpha$ would have absolute norm at most $`(Bn)^d e^{nH}<p`$ and reduction to zero implies divisibility of the norm by $p$. For (1) use just the sites in the stated intersection.

For (2), let $U$ be the set of ordinary binary readings of length $n$ at $\alpha$. By the [ordinary rank and excess bounds](../2026-12-23/a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) and [alphabet comparison (2)](../2026-12-23/one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube),

~~~math
                     \ln|(B+1)U|-\ln|U|=O_B(Q)
~~~

with repeated addition. Indeed the fitted excess is $O(Q)$ and the fitted codimension is at most a constant times that excess. Add a pair in a largest fiber on $(BU)^2$ to one representative of each distinct output on $U^2$. The resulting pair in $((B+1)U)^2$ recovers the ordinary output by subtracting the fixed fiber target from its reading. Thus it recovers the chosen representative and the original fiber pair. This [injection](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss) gives

~~~math
              D(n)\le Q+2(\ln|(B+1)U|-\ln|U|)=O_B(Q).
~~~

Hence the second hypothesis of (7) holds if $Q=O(qs)$. Restrict the infinite-period conclusion to $[0,n)$ and use exact agreement of all the required readings.
