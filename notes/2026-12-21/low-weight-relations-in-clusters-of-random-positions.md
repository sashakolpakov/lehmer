# Low-weight relations in clusters of random positions

## Sampling a cluster at each start

Let $\theta$ run through nontorsion algebraic units, with degree $d$ and positive log Mahler measure $H\to0$. Suppose

~~~math
                M=nH\to\infty,\qquad d\ln(6n)=o(M).
~~~

Use $x=\theta$ or **any** reduction $x$ of $\theta$ at an $n$-bit prime $p$. Fix an integer $r\ge1$. Take a uniform $k$-subset $K$ of $[0,n)$ with $k/M\to\rho\in(0,\infty)$. For an integer stride $1\le h\le n$, every start $i\in K$ supplies all $r$ positions

~~~math
                        i,\ i+h,\ \ldots,\ i+(r-1)h .
~~~

Use separate slots at repeated positions. The same $K$ works for **all** strides simultaneously. No condition on degree drops at powers is needed.

At each slot choose an independent digit $B_{ia}$ from a fixed finite integer alphabet, with arbitrary law $\mu_{ia}$ chosen after seeing $K,h$. Write

~~~math
   S_h=\sum_{i\in K}\sum_{a=0}^{r-1} B_{ia}x^{i+ah},\qquad
   e_{ia}=-\ln\max_b \mu_{ia}(b),\qquad
   m_h(j)=\#\{0\le a\lt r:0\le j-ah\lt n\}.
~~~

The multiplicity $m_h$ uses all possible starts. Put $\lambda=M/k$. For each fixed $\epsilon>0$, outside a family of samples of probability $e^{-\Omega_\epsilon(M)}$, simultaneously in $h$ and all the digit laws,

~~~math
 \boxed{\displaystyle
     -\ln\max_y\Pr(S_h=y\mid K)
       \ \ge\ \sum_{i\in K}\sum_{a=0}^{r-1}
            \min\left(e_{ia},\frac{\lambda}{m_h(i+ah)}\right)
                  -\epsilon M.}                                      \tag{1}
~~~

For uniform digits on any $b$-element subalphabet at each slot the corresponding rate is exact. In probability, uniformly over the strides and subalphabets,

~~~math
   -\frac1M\ln\max_y\Pr(S_h=y\mid K)
       =\frac1n\sum_{j=0}^{n+(r-1)h-1}
                \min\{1,\rho m_h(j)\ln b\}+o(1).                    \tag{2}
~~~

The same formula holds for log support divided by $M$ and for collision entropy divided by $M$. In particular for $h=o(n)$ the right side is $\min(1,\rho r\ln b)+o(1)$. A stride of one gives consecutive clusters of digits. Even for the growing strides $h=o(n)$ one may use all $r$ digits of every cluster at the same rate as $rk$ separately sampled slots.

All $o(1)$ statements about the random sample below have exponentially small failure probability at each fixed positive tolerance. Constants may depend on the fixed alphabet, $r$ and $\rho$. To prove uniformity it suffices to argue along arbitrary sequences of strides, passing to a subsequence on which $h/n$ has a limit. Indeed a failure of an exponential bound would give a sequence with failure probability $e^{-o(M)}$, since $\ln n=o(M)$ permits a union bound. Every equality with bounded digits transfers exactly from the unit to the given reduction and back. A nonzero difference has absolute norm at most $(C n)^d e^{rnH}<p$ for large $n$, and could only vanish modulo the prime if its norm were divisible by $p$.

## Consequences for relations

Fix an integer $B\ge1$. Suppose $\rho r\ln(2B+1)\le1$. Then for every stride the number of relations

~~~math
          \sum_{i\in K}\sum_{a\lt r} v_{ia}x^{i+ah}=0,\qquad
                      v_{ia}\in[-B,B]\cap\mathbb Z
~~~

is $e^{o(M)}$ in probability, uniformly in the stride. Indeed apply (1) to the uniform difference alphabet, using $m_h\le r$. The relation count includes the zero word.

For strict inequality **every** such relation has $o(M)$ nonzero entries with high probability. At equality one can delete $o(M)$ entire clusters so that all remaining sums with digits $0,\ldots,B$ are distinct. These deletions can be chosen separately for every stride, or jointly for any fixed finite number of strides.

To see this, take a uniform thinning of the starts from size $k$ to $k'$ with $k'/k\to1-\delta$ for fixed $0<\delta<1$. A relation with $u$ nonzero slots occupies at least $u/r$ starts, so it survives with probability at most $(k'/k)^{u/r}$. Apply the preceding bound on the number of relations with an error much smaller than $\delta\epsilon/r$, then take a union bound over relations with $u\ge\epsilon M$ and all $h$. For the strict case start with a slightly larger sample. At equality, after thinning remove all clusters meeting a longest surviving relation. A further relation would add to it on disjoint support. Now let $\delta$ and $\epsilon$ decrease. This is the [enlarge-before-counting argument](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#enlarge-before-counting-relations) with a cost of at most $r$ in the survival exponent. The distinction about the deletions matters. For $r\ge2$ any two retained starts collide in a slot at the stride given by their difference.

## The rank estimate along residue classes

For this section take $h=o(n)$. We record the extension of the [local polynomial rank theorem](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) needed below. At each $0\le i<n$ take any sublist from a fixed finite list of rational polynomial vectors $P$ of a fixed dimension. Use as formal entries $T^iP(T^h)$, of total span dimension $R$ over $\mathbb Q$. On each entry independently take a Poisson number of offers with mean $\delta H/p_0$, reveal their counts $N$, and accept each with probability $p_0=e^{-L/\delta}$ independently. Denote the sum of accepted entries evaluated at $\theta$ by $X$. Given $\epsilon>0$, on a further subsequence of every subsequence there is a fixed $L$ such that for every sufficiently small fixed $\delta>0$, uniformly over these lists,

~~~math
                 \mathsf H(X\mid N)\ge HR-\epsilon M                 \tag{3}
~~~

eventually. Entropies are in nats.

Here are the changes to the proof of that theorem. Split the formal coefficient indices into the $h$ chains of each residue modulo $h$. A block of $w$ coefficients is now within one chain, with formal variable $U=T^h$. Use the same width $w$ and finite collection of block types on all chains. For fixed $w$, dropping generators crossing block boundaries or the ends of the chains costs $O_P(n/w+h)$ in rank, since each generator occupies a bounded interval of a single chain. Finite terminal blocks of size less than $w$ cost at most $wh=o(n)$ in rank. Thus one can still take $w$ sufficiently large, fixed, in the [maximal shortfall argument](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-space-of-nearly-largest-shortfall).

Specifically, use the same diagonal intensities and normalized limits (3) of the linked proof. For the entropy upper bound the retained coefficients are still in $[0,n)$, so its embedding count applies unchanged. Basis changes, monotonicity and submodularity in (4)–(5) there apply within each block. Regrouping or trimming blocks of any fixed larger width $b$ leaves an extra boundary loss at most $O(bh)=o(n)$ in rank. For a fixed translation by $a$ in the pivot comparison (7) there, use the shift by $ah$ on the original indices. It is injective on the readings and the trimmed lists stay inside their respective chains. Consequently the same bound $3\gamma$ holds for the normalized number of pivots sent outside the pivot set by each such shift. In the count of pivot and missing-pivot pairs within a $b$-block the distances are precisely among $h,2h,\ldots,(b-1)h$, so (10) there has the same bound.

For the polynomial images in (8) and (11) there, any fixed nonzero multiplier $Q(U)$ evaluates to $Q(\theta^h)\ne0$ eventually. Indeed $\deg(\theta^h)\to\infty$ uniformly in positive $h$. Group the conjugates of $\theta$ by equality of their $`h`$th powers. The product within each class gives a conjugate of a nontorsion unit of degree at most $\deg(\theta^h)$ and log measure at most $H$, by transitivity and equality of the moduli within each class. A bounded degree is impossible by finiteness at bounded degree and measure. The [finite polynomial spanning lemma](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-finite-polynomial-spanning-lemma) applies separately in the $U$ variable with the **same** multipliers on every chain. It produces the scalar tests $\theta^i$ on the retained axes, all multiplied by the same $\theta^{bh}Q(\theta^h)$. The [scalar probe theorem](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) applies to this one set of indices at scale $H$ after division by the common factor. This closes the identical shortfall contradiction. The vector extension by elimination in output-coordinate order uses only the block bases and the scalar conclusion, giving (3).

## A weighted fiber on short clusters

We prove (1) first for $h=o(n)$, with the common cap $\lambda/r$. Only $O_r(h)$ possible starts have any smaller multiplicity than $r$ in their cluster. The sample contains $o(k)$ such starts except with probability exponentially small at each fixed tolerance, by the hypergeometric bound. Thus the stated caps follow as well.

For each slot allow weights $0\le w(b)\le1$ on the finite alphabet with $\sum_b w(b)\le e^{\lambda/r}$. For a given sample maximize, jointly over all these weights and targets, the sum of product weights in one fiber. Call the maximum $W(K)$, which is at least one. As in the [weighted fiber proof](../2026-12-20/the-largest-atom-after-choosing-local-polynomial-multipliers.md#a-fractional-moment-of-the-maximum), the maximum is attained with weights at vertices of the polytopes by separate linearity. Each vertex has at most one fractional entry, determined by the other entries and the cap. The number of possible arrays of $r$ vertices on a cluster is bounded by a constant $C_0$ independent of $n$. To prove the desired bound it suffices to exclude $W(K)>e^{\epsilon M}$ outside an exponentially small exception. Use the weights $w(b)=\mu_{ia}(b)\exp(\min(e_{ia},\lambda/r))$.

Suppose there is a violating family of probability $e^{-o(M)}$. Choose $K$ uniformly in that family, choose a deterministic maximizing array and target, and draw $q$ independent words from the fiber given $K$, with probabilities proportional to their product weights. Here $q\ge2$ is a fixed large integer. Order the starts uniformly. Write $W_0$ for the ordered starts, $W_1$ for the ordered full letters consisting of a start and its $q$ digit tuples, and $\ell$ for the sum of all log weights of the drawn digits. Then

~~~math
 \begin{aligned}
       \mathsf H(W_0)&=k\ln n-o(k),
       \\ \mathsf H(W_1)+\mathbb E\ell
          &=\mathsf H(W_0)+q\mathbb E\ln W(K).
 \end{aligned}                                                       \tag{4}
~~~

The first line uses $k/n\to0$ and the probability of the family. The second is the conditional entropy identity. The letter value at $i$ is a vector of $q-1$ differences of whole cluster readings, copies two through $q$ minus copy one. The total sum of values is zero.

Take a short prefix $A$ of full letters and the next block of length $l$ as in the [exchangeable block argument](overlap-at-every-prescribed-translation-below-the-mask-threshold.md#several-prescribed-multipliers-on-one-random-list). For small fixed $\kappa$ one has prefix length $b\le\kappa l$, $b+l\le k/2$, $l/M$ bounded below at fixed parameters, and the drop in conditional next-letter entropy across this block is at most $\kappa$. Indeed these entropies are decreasing by exchangeability and within $O_q(1)$ of $\ln n$ through half the word by (4) and the alphabet size. Take successive intervals with endpoints in geometric progression of ratio greater than $1+1/\kappa$, using more intervals than the bounded variation divided by $\kappa$.

Let $P_A$ be the next-letter law given the prefix, with start marginal $p_A$, and $Z$ the block sum. The block and suffix determine $Z$ given the prefix, so

~~~math
       \mathsf H(W_1)\le k\mathbb E\mathsf H(P_A)
                             -\mathsf H(Z\mid A)+O_q(b).
~~~

In particular $\mathsf H(Z\mid A)=O_q(M)$. Also $`\mathbb E\|p_A-\mathrm{unif}\|_{\rm TV}\le O_q(\sqrt\kappa)+o(1)`$. Indeed revealing the full prefix rather than just its starts costs at most $O_q(b)$ extra information on the remaining starts. Their expected divergence from independent uniform starts is at most $o(k)+O_q(b)$ by (4) and the chain rule. Conditional exchangeability, subadditivity and Pinsker give the assertion.

Fix a small $\alpha>0$ and mark each full letter of conditional probability at least $\alpha/n$. At each position $i$ read the $qr$ digits in copy order, then in increasing offset order within a copy. Call a digit of copies two through $q$ a branch if two marked tuples at that position agree on all preceding digits and differ on this one. Write $d_i$ for the number of branches. Subtract the two witnessing vector values at each branch. Its first nonzero formal coordinate in order of copy and then power is at precisely the corresponding copy and exponent $i+ah$, where $a$ is the offset index. Every such coordinate occurs at most $r$ times among all branches. Vectors of distinct leading coordinates are independent, so the marked formal vectors have rank at least $\sum_i d_i/r$.

Consequently for any prescribed $\xi>0$,

~~~math
                    \mathsf H(Z\mid A)\ge
                  \frac Hr\mathbb E\sum_i d_i-\xi M                 \tag{5}
~~~

for suitable parameters on a further subsequence. In detail, apply (3) to one representative per distinct marked vector at each site. Their polynomials in $U$ come from the fixed alphabet and $q,r$. Apply the [dummy-slot estimates (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) to these representative letters. The entropy of the independent probes given the prefix and offer counts is at most $\mathsf H(Z\mid A)$ plus

~~~math
  M\left[\kappa u+
       O_q\left(\frac{\delta/u+L\sqrt\kappa}{\alpha}\right)+o(1)\right],
                            \qquad u=l/M .
~~~

These estimates need only the drop across the block, the marked mass cutoff, and the $O_q(M)$ bound for the block sum. Fix $\alpha$ first, take $L$ for (3) at a sufficiently small error, choose $\kappa$ small at fixed $L,\alpha$, then take $\delta$ sufficiently small relative to the fixed lower bound for $u$.

At each position the marked tuples are determined by the $r$ first-copy digits and the $d_i$ branch digits. For any one array of vertex weights the sum of product weights of those tuples is at most $\exp(\lambda(r+d_i)/r)$ by dropping the other factors. Dominate the actual product weight by its sum over all $C_0$ possible arrays since the chosen maximizing array may depend on the other starts. Conditional entropy of the digits given the position plus their expected log weight is bounded by the log total dominating weight by the entropy inequality. Revealing the unmarked flag costs $O_q(\alpha\ln(1/\alpha))$ on average since the total unmarked mass is $O_q(\alpha)$. For these letters drop their nonpositive log weights and use the full alphabet bound. Exchangeability gives $\mathbb E\ell/k$ as the mean log weight of the next letter. Averaging and then replacing $p_A$ by uniform in the bounded charges gives

~~~math
  \mathbb E\mathsf H(P_A)+\mathbb E\ell/k
    \le \ln n+\ln C_0+\lambda+\frac{\lambda}{rn}\mathbb E\sum_i d_i
                 +O_q(\sqrt\kappa+\alpha\ln(1/\alpha))+o(1).
~~~

Since $k\lambda/n=H$, (5) cancels the branch term. By (4), after taking the errors arbitrarily small at fixed $q$,

~~~math
                   q\mathbb E\ln W(K)\le k(\ln C_0+\lambda)+o(k).
~~~

The constant $C_0$ is independent of $q$. Choosing $q$ sufficiently large contradicts the assumed violation. This proves (1) for all sequences with $h=o(n)$.

## Macroscopic strides and the exact count

Suppose $h/n$ tends to a positive number. Cut $[0,n+(r-1)h)$ into intervals of length at most $h$ on which $m_h$ is constant. Use the endpoints $ah,n+ah$ of all the translated windows and extra cuts at multiples of $h$. There are boundedly many intervals. Take a further subsequence on which all their normalized lengths converge, fixing the number of intervals and their multiplicities.

For any of these intervals $J$ of length $w$ and multiplicity $m$, its $m$ active offsets have **disjoint** preimages $J-ah$ in the start interval. Hence the number of sampled slots in $J$ is

~~~math
                    kmw/n+o(M) .                                    \tag{6}
~~~

The failure probability at fixed tolerance is exponentially small by concentration for sampling without replacement. For example, expose the $k$ distinct draws in order and compare two choices of the next draw by swapping those two starts in the completion. This bounds each martingale difference by a constant. The same argument shows that $o(M)$ slots in $J$ are lost by keeping only one at each distinct position, since the expected number of colliding pairs is $O_r(k^2/n)=o(M)$ and the number of distinct positions changes by a bounded amount under one swap. The set of occupied positions conditional on its size is uniform by permuting the preimages simultaneously. Independence between intervals is unnecessary.

Drop intervals with $w=o(n)$ and delete the last $g=\lceil 3d\ln(Cn)/H\rceil=o(n)$ positions in every remaining interval, taking $C$ sufficiently large in terms of the alphabet and $r$. This costs $o(M)$ sampled slots with the stated probability by the same argument. Apply the [single-site weighted theorem](../2026-12-20/the-largest-atom-after-choosing-local-polynomial-multipliers.md#the-bound) to the uniform occupied set in each retained interval after shortening, conditioning on its size. If $k_J$ is that size, the cap there is

~~~math
                   (w-g)H/k_J=\lambda/m+o(1)
~~~

by (6). For precision on the exponential probability, one may first restrict each size to a fixed small neighbourhood of its predicted ratio to $(w-g)H$. The theorem is uniform on compact subintervals of positive ratios by taking convergent subsequences if necessary. Then shrink the neighbourhood for the required error. Translation to the beginning of each interval only multiplies its reading by a nonzero scalar. We can fix the choices of digits on all discarded slots, since averaging over their values cannot increase a maximum mass.

Every equality of the retained readings splits into separate equalities on the intervals. Indeed across a gap of length at least $g$, write a difference as $A(T)+T^b B(T)$ with $\deg A<b-g$ and $`\|A\|_1,\|B\|_1\le Cn`$. If the difference vanishes at $\theta$, then $B(\theta)$ has modulus at most $Cn$ in each nonexpanding embedding and at most $Cn|\sigma\theta|^{-g}$ in every expanding embedding. Its absolute norm is at most $(Cn)^d e^{-gH}<1$. Hence both readings are zero. Apply this at each cut, using exact transfer for the prime. The largest mass of the retained sum is therefore the product of the separate largest masses by independence of digits given the sample. This proves (1) in the remaining range.

For uniform digits the right side of (1), before the error and divided by $M$, is the main term of (2) up to $o(1)$ by (6). When $h=o(n)$ use instead the common cap apart from the negligible boundary. For the matching upper bound on log support, use the same partition without deleting gaps for macroscopic strides. On an interval of length $w$, with $l$ slots, log support is at most

~~~math
                      \min\{l\ln b,wH+O(d\ln(6n))\}.
~~~

The second bound follows by removing the common initial power and using the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Add over the intervals and use (6). For $h=o(n)$ use the whole width $n+(r-1)h$ at once. Since both collision entropy and min-entropy are bounded above by log support and collision entropy is at least min-entropy, this proves (2).

## The mean distance after the sample has been fixed

For the prime formulation let $u$ be uniform modulo $p$ and use $`\phi(y)=1-4\|y\|`$ in turns. Define

~~~math
   Y_h(u)=\sum_{i\in K}\sum_{a\lt r}\phi(ux^{i+ah}/p),\qquad
   L(t)=\ln(\sinh(t)/t),\quad L(0)=0 .
~~~

For each fixed $t\ge0$, uniformly in $1\le h\le n$, in probability over the sample,

~~~math
  \boxed{\displaystyle
   \frac1M\ln\mathbb E_u e^{tY_h(u)}
     =\frac1n\sum_{j=0}^{n+(r-1)h-1}
       \max\{\rho m_h(j)L(t),\ \rho m_h(j)t-1\}+o(1).}              \tag{7}
~~~

In particular every $h=o(n)$ has the same limiting value $`\max\{\rho rL(t),\rho rt-1\}`$. Even selecting the stride after seeing the starts cannot improve this leading term among such strides.

Indeed $f(y)=e^{t\phi(y)}$ has absolutely summable nonnegative Fourier coefficients by the [odd cosine expansion](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count). The largest coefficient is the constant term $e^{L(t)}$ by positivity of the function. Take a symmetric finite Fourier truncation $f_D$ keeping indices $|b|\le D$ with $D$ sufficiently large that $f_D$ is strictly positive. Replacing $f$ by $f_D$ costs at most $`rk\|\ln f-\ln f_D\|_\infty`$ in log expectation. Use independent digits of law $\Pr(B=b)=\widehat f_D(b)/f_D(0)$ at every slot. Orthogonality gives

~~~math
 \mathbb E_u\prod_{i\in K,\ a\lt r}f_D(ux^{i+ah}/p)
                   = f_D(0)^{rk}\Pr(S_h=0\mid K).
~~~

Their min-entropy per digit is $\ln f_D(0)-L(t)$. Thus (1) gives the upper bound in (7) with $\ln f_D(0)$ in place of $t$, using (6) or the negligible boundary for short strides.

For the reverse bound use each interval of the support count separately. The probability of returning to zero on an interval of length $w$ with $l$ slots is at least

~~~math
     \max\left\{e^{-l(\ln f_D(0)-L(t))},
                             e^{-wH-O_D(d\ln(6n))}\right\}.
~~~

The first term retains just the all-zero choice. For the second, zero has maximal mass by nonnegativity of the characteristic function $f_D/f_D(0)$, and the embedding count bounds the support. Requiring zero on each interval suffices, and these events are independent given $K$. Use the whole interval for short strides. Let $D$ increase after fixing the desired tolerance to obtain (7).

For the full set of powers, the [short-prefix test](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#two-integer-counts) still needs a fixed proportional gap. Here we separate low-weight relations up to a total of order $nH$ sampled slots even when only $k$ starts are random. If $H$ tends to zero, that number remains a vanishing fraction of $n$. The argument does not give separation up to a fixed positive density.
