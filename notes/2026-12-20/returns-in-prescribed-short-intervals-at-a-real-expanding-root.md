# Returns in prescribed short intervals at a real expanding root

Suppose Salem numbers $\beta$ approach one. One can prescribe **where** the occupied sites have to lie, down to arbitrarily small fixed intervals on the log scale. For example, one can prescribe clusters of $L$ sites with log period arbitrarily close to $L\ln2$ for any fixed $L$. The cost is a vanishing proportion of unused intervals in a limit specified below. There is no need for the prescribed intervals to occupy a large fraction of the ambient line.

The arithmetic consequence for these clustered sets is a family of distributions of neutral traces supported on sets of arbitrarily small Hausdorff dimension. The proof of the counting result uses the real projection of sparse sums. It charges a whole block of exponents when a positive fraction of even one small interval in that block is available.

## Prescribing the intervals

Write $H=\ln\beta=\ln M(\beta)\to0$, $d=\deg\beta$. The counting proof works for any sequence of algebraic units with a positive real conjugate $\beta=e^H$ accounting for the full log measure. Use positive integers $m,D$ with

~~~math
       n=mD,\qquad d\ln(6n)=o(nH),\qquad DH\to L\rho,
                         \qquad 0<\rho<\ln2 ,
~~~

where $L\ge1$ is a fixed integer. Put $k=mL$. Divide $[0,n)$ into $m$ consecutive blocks of length $D$. In each prescribe $L$ disjoint intervals of $2v$ consecutive sites with $vH\to c>0$. The arrangement may vary arbitrarily between blocks. Necessarily $2c\le\rho$. Positions are integer exponents.

A signed return has coefficients in $\lbrace-1,0,1\rbrace$ with both the signed sum of powers of $\beta$ and the sum of coefficients zero. A support is successful if it admits such a signing.

**Theorem.** For every fixed $\epsilon,\eta>0$ and all sufficiently late inputs there are at least

~~~math
                        (2v)^k e^{-\epsilon k}                       \tag{1}
~~~

different full choices of one site per interval from which deleting at most $\eta k$ sites leaves a successful support. Moreover, for each fixed $\eta>0$, a uniform independent choice of one site per interval, with independent fair signs there, can be made into a signed return by changing the contents of at most $\eta k$ intervals except with probability $e^{-\Omega_\eta(k)}$. A change may remove a site, or change its position or sign within the same interval. All constants may depend on the fixed parameters.

In particular one may let $\rho$ increase sufficiently slowly to $\ln2$ and $c$ decrease sufficiently slowly to zero. This does not assert a uniform rate in the size of the log intervals. For $L=1$ and equally placed intervals the position of each surviving site is then known up to $o(1/H)$ about a prescribed grid before choosing the signing. With larger $L$ the gaps may vary sharply within each period.

## The entropy of the real projection

Here is the basic estimate used instead of the full-interval probe bound. In each of some $b$ active blocks let there be at least $\omega/H$ and at most $C/H$ available sites, for fixed $\omega,C>0$. Each site $i$ has one value

~~~math
            z_i=e^{Hi}u_i,
~~~

where $u_i$ comes from a bounded number of real factors, possibly varying with the input, satisfying $C_0^{-1}\le |u_i|\le C_0$. Independently at each available site draw a Poisson count of mean $\delta H/p$, where $p=e^{-A/\delta}$. Reveal the counts $F$, then include each offered copy independently with probability $p$. Call the sum $Y$.

For every $\epsilon>0$ there is an $A$ such that for all sufficiently small fixed $\delta>0$, uniformly over the lists at all sufficiently late inputs,

~~~math
                  \mathsf H(Y\mid F)\ge bDH-\epsilon m.              \tag{2}
~~~

To prove this, reveal in each block the number of included copies. Keep only blocks with exactly one included copy, conditioning further on all chosen copies elsewhere. Given the offers and these counts, the included copy in each retained block is uniform among its offers, independently between blocks. At fixed inclusion count one, before revealing the offers, their total in the block has law

~~~math
       Z=1+\mathop{\mathrm{Pois}}((1-p)\delta H s/p),
~~~

where $s$ is the number of available sites there. Given $Z$, the $Z$ offered labels, in random order, are independent uniform sites in that block's available list. This follows by splitting the Poisson processes into included and unused copies. The included copy has the same uniform label law as every unused copy.

Number the blocks from zero, and write $T=DH$. Normalize values in block $j$ by $e^{-jT}$. They are bounded in absolute value by a constant. A normalized interval of length $u$ contains at most a fraction $C_1(u+H)$ of the available values, counting sites. Indeed for each common factor consecutive values on its geometric progression are separated by at least $H/C_0$. Use the bound on the number of factors and $s\ge\omega/H$.

Read the retained blocks in decreasing order. In the chain rule for the information in the sum, at block $j$ give the choices already read. If the next retained block is $g$ blocks lower, the uncertainty from all lower terms after normalization at $j$ lies in an interval of length at most $C_2 e^{-Tg}$ by the geometric series. For the lowest block use $g=\infty$. Thus the number of possible copies at this step is at most the number of offers whose normalized values are within $C_2 e^{-Tg}$ of the actual value chosen. This comparison allows repeated offers. Given $Z$ its expectation over offers and the chosen copy is at most

~~~math
                1+C_3 Z (e^{-Tg}+H).
~~~

The entropy of the uniform copy index is $\ln Z$. Bounding the conditional entropy given the sum by the log of the number of candidates and using Jensen, the mean information is at least

~~~math
              -\ln\left(\mathbb E(1/Z)+C_3(e^{-Tg}+H)\right).
~~~

All these averages can be taken given the pattern of retained blocks, since it uses only the inclusion counts. For $Z=1+\mathop{\mathrm{Pois}}(\mu)$ one has $\mathbb E(1/Z)=(1-e^{-\mu})/\mu\le 1/\mu$. Here $\mu\ge\omega\delta/(2p)$ for sufficiently small $\delta$. Take $A>0$ large and then $\delta$ sufficiently small. For sufficiently late inputs the information per retained block is bounded below by

~~~math
                  T\min(g,R)-C_4,\qquad
                 R=\left\lfloor\frac{A}{2\delta T}\right\rfloor ,
~~~

since $\mathbb E(1/Z)+H\ll e^{-A/(2\delta)}$. The constant $C_4$ is independent of $A,\delta$. The mutual information of the list of indices with its sum, given the revealed data, is the entropy of that sum. Conditioning on the extra data only lowered the original conditional entropy.

The sum of $\min(g,R)$ counts the union of intervals of $R$ block indices ending at the retained blocks, possibly counting indices before zero. To lower bound it, list the active blocks in increasing order, ignoring inactive ones. Except for the last $R$ active indices, an active index is covered if at least one of it and the following $R-1$ active indices is retained, provided distances are measured in this compressed list. Compression can only decrease the sum of the truncated gaps, including the last contribution $R$. Each active block independently has retention probability $\delta Hs e^{-\delta Hs}$ between $\omega\delta/2$ and $C\delta$. The expected sum of truncated gaps is therefore at least

~~~math
                     b(1-e^{-\omega\delta R/2})-R .
~~~

There are at most $C\delta m$ retained blocks in expectation. First take $A$ large, then $\delta$ small, then the inputs late, to obtain (2).

## Charging the full block

In each of the $k$ intervals take a centre uniformly from its first $v$ positions, independently between intervals. The centre $i$ offers the positions $i,i+v$. We will also use ordinary samples with just one uniform position among all $2v$ in an interval.

We detail two changes to the [exchangeable block argument](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers). Here the geometric blocks of length $D$ stay fixed. The information argument uses a separate short block of letters in an independent random ordering. For the first two applications the ordered position word is uniform on a family of relative size $e^{-o(k)}$, with $u=v$ or $u=2v$ choices per interval. The letters include symbols from a fixed finite alphabet and are exchangeable in this order. Their entropy is at least

~~~math
              \ln(k!u^k)-o(k)=k\ln n-O(k).
~~~

Use a short prefix $P$ of full letters, followed by a short block of letters and then a suffix of length $j$, with $k-j$ an arbitrarily small fraction of $k$. Given the prefix mark next letters with mass at least $\alpha/n$. Each projected sum used below has total zero. Thus its block sum is determined by both the block and the suffix given $P$, and its entropy there is bounded by their conditional mutual information. This entropy is $O(k)$ by the full entropy deficit from the unrestricted alphabet.

For a class of marked letters with values as in (2), call a geometric block active if at least $\omega/H$ **different sites** there carry a marked letter in the class. Select one representative per such site. The entropy of the projected block sum given $P$ is at least

~~~math
                      DH\,\mathbb E b-\xi k,                          \tag{3}
~~~

where $b$ counts the active blocks and $\xi>0$ can be arbitrarily small. For two independent sign directions $(1,1)$ and $(1,-1)$ the same holds with $b$ the sum of the two active block counts, by taking independent probes in these directions and applying an invertible linear map to separate them.

Here are the precise inputs to (3). Use the [probe comparison (5)–(10)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) for the full exchangeable letters, measuring their sums in the chosen projection. The conditional entropy bound needed for the shortened sum follows from the full block sum bound and (5) there. Each representative has conditional mass at least $\alpha/n$. In the comparison replace the lower estimate for the independent probes by (2), independently in each direction given the prefix. The comparison only uses the bounded alphabet, the small entropy drop in the short block, the conditional sum entropy bound and the masses of the chosen representatives. In particular if the block entropy drop is at most $\kappa$ and the short block length is $\theta nH$, the extra error divided by $nH$ is at most a constant times

~~~math
          \kappa\theta+\alpha^{-1}(\delta/\theta+A\sqrt\kappa)+o(1).
~~~

Fix $\alpha,\omega$ small, choose $A$ in (2), take $\kappa$ sufficiently small, then $\delta$ sufficiently small for the resulting positive lower bound on $\theta$. These choices can be made for both projections at once.

The prefix and short block cost at most $(k-j)(\ln n+O(1))$. The suffix position entropy costs at most $\ln(k!/(k-j)!)+j\ln u$ by counting ordered partial choices of intervals. The sum differs from $\ln(k!u^k)$ by at most

~~~math
                   O((k-j)\ln(e k/(k-j))) .
~~~

Finally, the expected number of unmarked suffix letters is $O(\alpha k)$ by exchangeability. For each class the number of marked letters of that class in inactive geometric blocks is at most $m\omega/H$ as a count of sites, which alone is too large. But **the expected number of sampled sites** in all these thin lists is small. We give the needed estimate next.

Given $P$, for each such list use the weight $e$ on its sites and one elsewhere in the suffix position count. Each interval has at most $\omega/H$ listed choices, so the log weight correction to the count is at most $j\ln(1+(e-1)\omega/(Hu))=O_c(\omega k)$. The suffix position entropy given $P$ is within $O((k-j)\ln(e k/(k-j)))+o(k)$ of the log count by the lower bound on full position entropy and the cost of the earlier letters. The entropy bound against these weights gives the same upper error plus $O_c(\omega k)$ on the expected number of listed suffix positions. This applies to any bounded number of classes. Flags and symbols of an expected fraction $a$ of exceptional letters cost $O(ka\ln(1/a))$ by concavity for small $a$. All these errors can be made arbitrarily small on scale $k$.

## From the collision to one choice in a cell

At each centre take independently either zero with probability $p_0>0$ or one of finitely many signed types with values $z_i$ as in (2). Fix the probabilities independently of the input. Let $R$ be the probability of zero sum given the centres, optionally imposing an additional balance equation which the zero word satisfies. For any fixed $\xi>0$,

~~~math
        k^{-1}\ln R\le\max(\ln p_0,-\rho)+\xi                         \tag{4}
~~~

except on an event exponentially small in $k$. Otherwise take a subsequence and condition on a violating family of centres of relative size $e^{-o(k)}$. Sample the symbols given return. In the entropy of the whole ordered word, add the expected sum of original log probabilities of the symbols. This gives $\ln(k!v^k)+\mathbb E\ln R-o(k)$ by the conditional law. Use (3) with all nonzero symbols as a single class, and put $a=\mathbb E b/m$. The weighted symbol cost on the suffix is at most zero in active blocks by the entropy inequality. On inactive blocks only the zero symbol remains after flagging the exceptions from the previous section. Its log weight is $\ln p_0$. All $L$ positions per inactive block are present except for earlier slots and the exceptions. Thus

~~~math
            k^{-1}\mathbb E\ln R
                       \le (1-a)\ln p_0-a DH/L+\text{error},
~~~

contradicting the violation after reducing the errors. This proof allows the factors to depend on the input since the real estimate is uniform over the stated bounds.

Use the [continuation through the two nonnegative products](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#two-nonnegative-products) with a single colour. We spell out why it applies. For the angles of a Haar character at $(\beta^i,1),(\beta^{i+v},1)$ let the cosines be $x,y$ and set

~~~math
                     f=(2+x+y)/4,\qquad
                     g_t=(1-t)f+t(x+y)/2 .
~~~

The integral $P(t)$ of the product of these factors is the probability of a balanced return at real $0\le t\le1$. In each interval use no term with probability $(1-t)/2$, or one site with uniform offset and uniform sign otherwise. At zero we have $P(0)\ge e^{-nH-o(k)}$ by comparing two fair binary words on one independent uniform offset per centre. This uses the same [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) for sums and sizes.

On $0\le s\le1-\tau$, with fixed small $\tau>0$, take

~~~math
       Q_\pm=(1-s)f+s(1+\cos(A_i\pm A_{i+v}))/2,
                \qquad Q'_\pm=(1-\alpha')Q_\pm+\alpha'
~~~

using the angles $A$. For $|t-s|\le\alpha'\tau/2$ the bound $`|g_t|\le\sqrt{Q'_+Q'_-}`$ follows from the half-angle identity and Cauchy–Schwarz just as in the cited proof. Indeed the available slack is at least $\alpha'(1-s)(1-f)$ and the slope has modulus $1-f$. The two products of $Q'_\pm$ use multipliers $1,\beta^v,1\pm\beta^v$ up to sign. Their absolute values are bounded above and away from zero because $vH\to c>0$. The mass at zero is $(1+\alpha')/2$. Choose $\alpha'$ sufficiently small that $-\ln((1+\alpha')/2)>\rho$. By (4) and Cauchy–Schwarz for the two products, $|P(t)|\le e^{-nH+\xi k}$ throughout a fixed complex tube about the segment, except on an event exponentially small in $k$. A finite cover suffices.

The [three-circles argument](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#propagating-through-the-corners) gives $P(1-\tau)\ge e^{-nH-\xi' k}$ for any fixed $\xi'>0$ with exponentially small exceptional probability. Indeed all single-pair probabilities are positive at that endpoint, so a fixed exponential deficit there would persist with half the deficit on a fixed small disk by expanding over returning words. Propagate backwards by overlapping disks using the tube upper bound with $\xi$ sufficiently small to contradict the value at zero. Choosing $\tau$ so small that $2^k(\tau/2)^{\eta k}\le e^{-2k}$, and using the bound $1/4$ on each symbol probability at the endpoint, gives at least

~~~math
                               e^{(2\ln2-\rho-\lambda)k}             \tag{5}
~~~

different signed returns with at most $\eta k$ omissions for every fixed $\lambda,\eta>0$, except on an event exponentially small in $k$.

## Counting distinct choices

We verify that for every fixed $\epsilon',\eta>0$ there are at least $2^k e^{-\epsilon' k}$ distinct successful supports from the offered pairs, with at most $\eta k$ omissions, except on an event exponentially small in $k$. As in the [two-signing argument](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#counting-supports-instead-of-signings), otherwise condition on a violating family of relative size $e^{-o(k)}$ where (5) holds with $\lambda$ small and with at most $\eta' k$ omissions for a much smaller $\eta'\le\eta$. Take a uniform signed return among these and a second uniform signing of its support. In a common random order let $W_1,W_2$ include the centres and respectively one and both signings. For small fixed $0<t<1$, the chain rule gives

~~~math
     (1-t)\mathsf H(W_1)+t\mathsf H(W_2)\ge
            \ln(k!v^k)+k(2\ln2-\rho-\lambda+
                            t(\ln2-\rho+\epsilon'-\lambda))-o(k).
~~~

Use a short prefix of the full letters. In each geometric block count how many of the two directions $(1,1),(1,-1)$ are active on $\omega/H$ sites, using both offsets in testing each direction. Write $d_j\in\lbrace0,1,2\rbrace$ for the count in block $j$, taking it zero if neither direction is active. For the first projection use all nonempty letters, so its active indicator is at least $\mathbf1_{d_j>0}$. The factors in (2) are now among $\pm1,\pm\beta^v$. Applying (3) charges at least

~~~math
           DH\,\mathbb E\sum_{j=1}^m
                 \left(\mathbf1_{d_j>0}+t\mathbf1_{d_j=2}\right)-\xi k.
~~~

On the suffix, flag all omissions, unmarked letters and letters in directions inactive at their block. The discussion after (3) controls their cost. Apart from these flags each slot uses one offset and one sign, costing $2\ln2$, with an additional weighted cost $t\ln2$ for the second sign only if both directions are active there. If neither is active no unflagged symbol is possible. Hence the bound on symbols, including the weighted signs, is

~~~math
           L\ln2\,\mathbb E\sum_{j=1}^m
                      (2\mathbf1_{d_j>0}+t\mathbf1_{d_j=2})
                       +\text{error}.
~~~

Combining these bounds gives at most $\ln(k!v^k)+k(2\ln2-\rho+t(\ln2-\rho))$ plus errors. Take $\lambda$ and the errors small compared with $t\epsilon'$ for a contradiction.

For each good choice of centres, complete every successful partial support by assigning the first offset on each omitted interval. A given completion has at most $\sum_{a\le\eta' k}\binom ka$ preimages if the omission limit is $\eta' k$. Apply the just-proved estimate with this smaller limit. Full choices recover their centres by reducing the within-interval index modulo $v$. Taking $\eta'$ sufficiently small and multiplying by the number of good centre choices proves (1).

## Repairing prescribed signed choices

We use the entropy method of the [distance test](correcting-a-random-signed-set-with-all-gaps-protected.md#conditional-sign-entropy), retaining the sign multiplicity in (5). Take $\lambda$ and the omission tolerance there arbitrarily small. Complete omitted intervals by assigning their first offset and keeping a zero sign there. Since the positions recover the centres and the zero signs identify all omissions, (5) gives a family of signed full choices of log size at least

~~~math
                     k\ln(2v)+k\ln2-nH-\text{error}.
~~~

Here and below the error divided by $k$ may be made arbitrarily small with the fixed parameters $L,\rho,c$. Sample uniformly on this family. Randomly order the letters to form $W$, so the entropy increases by $\ln(k!)$.

We use (3) with all nonzero letters a single class. Now the entropy deficit of the full position word alone relative to $\ln(k!(2v)^k)$ is only bounded by $O(k)$, by dropping the symbols. This suffices for the full entropy deficit hypothesis in (3). In the thin list estimate after (3) replace the weight $e$ by $\omega^{-1/2}$. The log weight correction to the position count is $O_c(\sqrt\omega k)$, and the entropy deficit $O(k)$ gives an expected number of listed suffix positions at most $O_c(k/\ln(1/\omega))$. Thus all but an expected small fraction of the geometric blocks must be active. Indeed in an inactive block every suffix letter is a zero sign, an unmarked letter or on such a list, and there are only $k-j$ slots outside the suffix. The mutual information charge is therefore at least $nH$ minus an arbitrarily small multiple of $k$.

Consequently the **joint** entropy of the ordered suffix positions and symbols is at least

~~~math
       \ln(k!)+k\ln(2v)+k\ln2-(k-j)\ln(3n)-\text{error} .
~~~

This follows by subtracting the prefix and short block cost from the full entropy and adding back their conditional information charge, then dropping conditioning on the prefix. Forgetting the suffix order costs at most $\ln(j!)$. Replacing all suffix zeros by positive signs costs at most the log number of possible omitted subsets, arbitrarily small on scale $k$. In the $k-j$ intervals missing from the suffix draw new independent positions and fair signs. Given the set of missing intervals the new full signed sample recovers the retained suffix and all new choices. Thus the entropy gain in refilling is at least $(k-j)\ln(4v)-\ln\binom kj$. Since $n/v=O_c(k)$ and $k-j$ is arbitrarily small relative to $k$, the full signed sample has entropy at least

~~~math
                              k\ln(4v)-\text{error}.
~~~

In particular the refilling cancels the potentially unbounded cost per erased position. This sample differs on only a small fraction of intervals from an exact return.

Let $F$ be the minimum number of interval changes to any signed return, with at most one site per prescribed interval. Under the independent uniform signed law, $\ln\mathbb E e^{t(F-\mathbb E F)}\le kt^2/8$ by exposing the intervals in order, using that changing one costs at most one. For completeness a centered variable supported on an interval of length one has log moment generating function bounded by $t^2/8$, since its second derivative is a tilted variance, at most $1/4$. Apply this successively to the conditional increments. If the preceding sample has relative entropy at most $\xi k$ from the uniform law, the entropy inequality applied to $-tF$ gives a uniform mean at most its mean under that sample plus $\xi k/t+kt/8$. Take $t$ small and then $\xi$ small. This proves that the uniform mean is $o(k)$ and hence gives the exponential tail by the moment bound.

## An arithmetic restriction for clustered positions

For example at a Salem number fix $L$ and put all $L$ intervals consecutively at the start of each block. Let $\rho$ increase to $\ln2$ and $c$ decrease to zero sufficiently slowly. Choose a signed return using the preceding result. One can ensure that the ordered signs, with zeros for omissions, have empirical distribution on every fixed window converging to independent fair signs. Indeed this holds for the original independent signs by the variance bound for bounded local tests with disjoint windows independent. Changing $o(k)$ coordinates affects $o(k)$ windows of each fixed size. The same proof gives the product law for windows aligned at block boundaries. Use diagonal selection over the finite window lengths and the accuracy parameters, with fixed $L$ throughout.

Write $P$ for the signed polynomial and $P_{<a}$ for its terms of degree below $a$. For a cut $a_j=jD+\lfloor D/2\rfloor$ after the sites of block $j$ set

~~~math
            Y_j=\beta^{-a_j}P_{\lt a_j}(\beta),
              \qquad Z_j=\sum_{|\sigma\beta|=1}\sigma(Y_j)\pmod1 .
~~~

Here $\sigma$ runs over the neutral embeddings. Put $Q=2^L$ and let $B_i$, $i\in\mathbb Z$, be independent sums of $L$ independent fair signs. Then the empirical distribution of the $Z_j$ converges weakly to the law on the circle of

~~~math
                    \frac1{\sqrt Q}\sum_{t\ge0}
                            (B_{1+t}-B_{-t})Q^{-t}\pmod1 .           \tag{6}
~~~

In fact $Y_j$ is an algebraic integer. The neutral trace modulo one is the negative of the sum of its two real embeddings modulo one. In the expanding embedding use the terms below the cut, and in the reciprocal embedding the negative of the terms above it by the exact return. Distances from the cut to the terms in the $t$-th block on each side, multiplied by $H$, converge uniformly at each fixed $t$ to $(t+1/2)\ln Q$ away from the two endpoints. The tails are bounded by a uniform geometric series and the fraction of boundary cuts tends to zero. This proves (6) by first truncating and applying the aligned product law. This is related to the [neutral traces at the golden ratio](a-singular-law-for-neutral-traces-of-spaced-salem-relations.md#from-the-reciprocal-embeddings-to-the-traces).

The support in (6) has Hausdorff dimension at most

~~~math
                            \frac{\ln(2L+1)}{L\ln2}.
~~~

Indeed the difference digit has $2L+1$ possibilities, and fixing $r$ digits leaves intervals of length $O_L(Q^{-r})$. Thus one obtains bounds arbitrarily close to dimension zero by choosing a large fixed $L$. This is an upper bound for the limiting support. The real and reciprocal embeddings make this restriction necessary under a Salem sequence approaching one. It remains open to exclude such algebraic returns.
