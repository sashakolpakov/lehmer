# The multiplicities on both sides of a disagreement at the Abel transition

Consider the prime power list and the [finite Abel deficit](the-degree-between-two-sample-sizes-after-the-abel-transition.md#two-intervals-of-the-weights) $L$ at $h$. We use either statistic from that note,

~~~math
 N(I)=\max_y r_I(y),\qquad
 M(I)=2^{-|I|}\sum_y r_I(y)^2,\qquad
 A(I)=|I|\ln 2-\ln Q(I),\quad A_j=\mathbb E_{|I|=j}A(I).
~~~

Here $Q=N$ or $M$, and $`r_I(y)`$ counts subsets giving the binary sum $y$ on the first $n$ powers of a multiplier of order at least $n$ modulo an $n$-bit prime.

For $V$ uniform of size $2m$, perform the experiment corresponding to $Q$.

* For $N$, fix **any** largest sum fiber after seeing $V$. Draw $X,Y$ independently and uniformly in it.
* For $M$, draw two independent uniform words on $V$ conditioned on their sums agreeing.

Write $`D=\{i:X_i\ne Y_i\}`$. Both $D$ and its complement will be tested using their own binary sums, without imposing a target on either reading.

## A necessary loss on the two new lists

Let $h\to\infty$, $h\le c n$ for sufficiently small absolute $c$, and $L\to0$. The [degree estimate (2)](the-degree-between-two-sample-sizes-after-the-abel-transition.md) gives a nontorsion unit reducing to the multiplier, of degree $d$ and log Mahler measure at most $1/1000$. Put $R=d\ln(2d)$. Assume

~~~math
                   R=o(\sqrt h),\qquad LR=o(1).
~~~

For example these hypotheses hold whenever $hL\ln(2h)=o(\sqrt h)$ since $d\ll hL$. Choose $`m=\lceil A_{2h}/\ln 2\rceil`$. Then with probability tending to one,

~~~math
      \boxed{\displaystyle
       \min\big\{\ln Q(D),\,\ln Q(V\setminus D)\big\}
                             \gg h/R .}                              \tag{1}
~~~

The constant is absolute. The same conclusion holds if the two words are required to agree on an additional uniform set of at most $h/R$ sites, in the following sense. First draw the common sum with its original distribution and draw $X$ as before. Reveal the sites and their digits in $X$. Draw $Y$ from the conditional word law given that sum and those digits. The bound for the second list still holds after discarding the revealed sites.

In particular if $L=O((h\ln(2h))^{-2/3})$, one can take the original transition index

~~~math
                 m=\lceil h\ln(1+e^{-1/h})\rceil
~~~

in (1), allowing the implicit constant to depend on the one in the hypothesis. In this range the required loss is at least of order $h^{2/3}/(\ln(2h))^{1/3}$. In contrast the mean increase $`A_{2m}-A_h`$ is only $O(hL)$. Even on the disagreement list alone, a uniform upper estimate of order $hL$ for the mean log multiplicity would therefore exclude this range.

A main point is that the Gaussian fluctuations used here occur **inside the fixed set of positions**. The cuts will divide its selected sites as evenly as possible. The variations in the numbers of disagreements in these pieces come from the words themselves.

## The entropy available on projections

We give the proof assuming just

~~~math
 \begin{gathered}
 m/h\longrightarrow\ln 2,\qquad
 A_{2m}\le m\ln2+O(h/R),\qquad A_{2m}-A_h=o(h/R),
 \\ R\to\infty,\qquad R^2=o(h)
 \end{gathered}                                                       \tag{2}
~~~

and the stated algebraic lift. The constant in the conclusion may depend on that in (2). For both choices of $m$ above, the [Abel estimates (2), (3) and (6)](the-degree-between-two-sample-sizes-after-the-abel-transition.md#two-intervals-of-the-weights) give $`A_{2h}=h(\ln 2)^2+O(h\sqrt L+1)`$, $`A_{2h}-A_h\ll hL`$ and $R\gg 1/\sqrt L$. Use monotonicity of $`A_j`$ and $h\le 2m\le 2h$. The ceiling of $`A_{2h}/\ln 2`$ gives $`A_{2m}\le m\ln 2`$ directly. For the original transition index under the indicated restriction on $L$, $R\ll hL\ln(2h)$ implies $R\sqrt L=O(1)$, as needed.

Let $Z$ be the common reading. Given $V,Z$, the two words are independent and uniform in the indicated fiber before any extra revelation. On a uniform $(2m-h)$-set $U$ in $V$, the entropy deficiency of the first word satisfies

~~~math
  \mathbb E_{V,U}
      \big(|U|\ln 2-\mathsf H(X_U\mid Z,V,U)\big)
                              \le A_{2m}-A_h .                       \tag{3}
~~~

Here and below entropies under a fixed choice of sites are averaged over the sites. For a largest fiber, each prescribed projection has at most $N(V\setminus U)$ completions, giving (3) by the maximum probability bound. In the collision experiment, let $`I_0(I)=2^{-|I|}M(I)`$. For fixed $V,U$ the mean over $Z$ of the collision probability of $`X_U`$ given $Z$ is exactly

~~~math
                  \Pr(X_U=Y_U\mid V,U)
                  = 2^{-|U|} I_0(V\setminus U)/I_0(V).
~~~

Use Shannon entropy at least collision entropy and Jensen for the negative logarithm. This proves (3) without charging for the entropy of the observed sum.

Let $E$ be the extra uniform set, possibly empty, with $`|E|\le h/R`$. First sample $E$, then complete it to a uniform $U$ as above. Take $W=V\setminus E$. Conditional on $`\mathcal C=(V,Z,E,X_E)`$ draw two independent words on $W$ with the remaining conditional law $\mu$. This realizes the specified experiment. With $T=U\setminus E$ a uniform subset of $W$, the mean deficiency on $T$ given $\mathcal C$ is at most the right side of (3), by the chain rule. The set $T$ contains a fixed positive fraction of $W$ for large $h$.

## A normal limit from the entropy of random projections

We need a fact about laws on a sign cube. Take one or two disjoint blocks of lengths asymptotic to $k\to\infty$. Sample independent sign words $S,S'$ of the same law $\mu$ on these blocks. Retain each coordinate independently at some fixed probability $p\in(0,1)$ to form $J$. Suppose

~~~math
            \mathbb E_J\big(|J|\ln 2-\mathsf H_\mu(S_J)\big)
                                  =o(\sqrt k).                       \tag{4}
~~~

Then the variables

~~~math
               k^{-1/2}\sum_{i\in B} S_i S'_i                       \tag{5}
~~~

on the blocks $B$ converge jointly to independent standard normals. Also the first absolute moments converge. No independence between the coordinates of a word is required.

First consider a law on at most $3k$ signs of density bounded by $e^b$ relative to uniform. For each fixed integer $a\ge1$,

~~~math
     \sum_{|I|=a}
          \left(\mathbb E_\mu\prod_{i\in I} S_i\right)^2
                          \ll_a(1+b)^a .
~~~

Indeed a homogeneous multilinear polynomial $P$ of degree $a$ and sum of squared coefficients one has uniform $L^q$ norm at most $`C_a q^{a/2}`$ for $q\ge2$. To see this color the variables independently with $a$ colors and retain the monomials of distinct colors. Their mean polynomial is $a!/a^a$ times $P$. On each coloring use the linear sign bound $`\|\sum t_i S_i\|_q\le C\sqrt q\|t\|_2`$ for independent fair signs, obtained by integrating the tail from $\cosh u\le e^{u^2/2}$. Apply this bound one color at a time, taking the sum of squares outside the $L^q$ norm by the triangle inequality in $L^{q/2}$. Jensen over the coloring gives the assertion. Now use Hölder against the density with $q=\max(2,b)$, then maximize over coefficients.

If $b=o(\sqrt k)$, every bounded-weight linear combination of the sign products divided by $\sqrt k$ has the same limiting moments as for independent fair products, provided the latter limits exist. In the moment of order $r$, terms whose odd-multiplicity indices form a set $I$ of size $a>0$ involve exactly the square in the last display. Their coefficients for each $I$ are $`O_r(k^{-a/2})`$ for weights of absolute value at most one, by pairing the $r-a$ remaining indices. Thus their total is $o(1)$. The terms with no odd indices agree exactly. This proves normal convergence for blockwise constant weights with convergent normalized sums of squares, by the Gaussian moment criterion and scaling.

A law of entropy deficiency $o(\sqrt k)$ instead of a bounded density gives the same distributional conclusion. For the density $f$ its mean positive log is at most the deficiency plus one, by integrating the negative part with weight $f$ against uniform measure. Truncate at a log density $b=o(\sqrt k)$ sufficiently large to discard probability $o(1)$ by Markov, then renormalize. This costs $o(1)$ in total variation for the two draws.

Apply this conclusion to the projection onto $J$. Its deficiency divided by $\sqrt k$ tends to zero in probability by (4) and the retained proportions approach $p$. For blockwise fixed real weights $`t_i`$, put $`s^2=\lim k^{-1}\sum_i t_i^2`$. The characteristic function at one of the sum with these weights restricted to $J$, divided by $\sqrt k$, tends to $e^{-ps^2/2}$. This follows by taking subsequences with almost sure convergence of the two parameters and using bounded convergence. On the other hand, averaging over $J$ first gives

~~~math
 \begin{aligned}
  \mathbb E \prod_i(1-p+p e^{\mathrm i t_i S_i S'_i/\sqrt k})
   &=e^{-p(1-p)s^2/2}
       \mathbb E \exp\left(\frac{\mathrm i p}{\sqrt k}
                                    \sum_i t_i S_i S'_i\right)+o(1).
 \end{aligned}
~~~

The log expansion has uniform total cubic remainder $O(k^{-1/2})$. Dividing out the nonzero Gaussian factor and varying the weights proves (5).

For the moment assertion, the degree-two sum of squares on a fixed projection is at most $`C(1+D_J)^2`$ with $`D_J`$ its entropy deficiency. In fact the polynomial bound for $a=2$ gives $`\mathbb E_{\rm fair} e^{c|P|}\le C`$ for small absolute $c$ by the exponential series. The entropy inequality gives $`|\mathbb E_\mu P|\ll 1+D_J`$ on that projection. For the full law choose good projections with $`D_J\le 2\mathbb E D_J/p^2`$ (all projections if the mean is zero). Each pair of sites lies in good projections with probability at least $p^2/2$. Summing gives the full degree-two bound $`O_p((1+\mathbb E D_J)^2)`$. Consequently each variable in (5) has second moment bounded by

~~~math
                    O_p\left(1+\frac{(1+\mathbb E D_J)^2}{k}\right).
                                                                        \tag{6}
~~~

This proves the moment assertion. In particular, if the law itself varies randomly and (4) holds only on average over this choice, the conditional normal approximation holds in probability and the conditional first absolute moments converge in mean. For the latter use the square root of (6) to bound the contribution from exceptional choices by a constant times their probability plus $o(1)$.

## The same fluctuations in many pieces

Set $k=\lfloor R^2\rfloor$ and $`r=\lfloor |W|/k\rfloor`$. Divide $W$ in increasing order of exponent into $r$ consecutive blocks $`B_i`$ of sizes as equal as possible. Thus $r\to\infty$ and $`k_i=|B_i|\sim k`$ uniformly. Write

~~~math
                Z_i=\frac{|D\cap B_i|-k_i/2}{\sqrt k}.
~~~

For a uniform distinct pair of blocks, (4) holds on their union on average over the pair and $\mathcal C$. Indeed start with the uniform $T$ after (3). Pair the blocks uniformly, omitting one if necessary. The sum of deficiencies on the intersections with these pairs is at most the deficiency on $T$ by entropy subadditivity. Thus for one random pair the mean deficiency on its intersection with $T$ is at most

~~~math
                 \frac{A_{2m}-A_h}{\lfloor r/2\rfloor}=o(\sqrt k).
~~~

To pass to independent thinning, choose $p$ less than half the limiting fraction of $W$ sampled by $T$. Use a common random ordering of $W$, with the independent mask given by a binomial prefix and $T$ by a deterministic prefix. Except with probability exponentially small in $`|W|`$, the independent mask is contained in $T$. Deficiency increases under inclusion and is at most $O(k)$ on the two blocks, proving (4).

Use sign coding $s\mapsto 2s-1$, so $`Z_i`$ is $-1/2$ times (5). Write $G$ for a centered normal of variance $1/4$. For any subfamily $\mathcal B$ of blocks chosen using $\mathcal C$ and any fixed real $t$, we obtain

~~~math
 \begin{aligned}
   r^{-1}\sum_{i\in\mathcal B} 1_{\{Z_i>t\}}
       &=\frac{|\mathcal B|}{r}\Pr(G>t)+o_{\mathbb P}(1),
   \\ r^{-1}\sum_i |Z_i| &=\mathbb E|G|+o_{\mathbb P}(1).
 \end{aligned} \tag{7}
~~~

Indeed the first line follows by expanding the mean square of the difference. Each off-diagonal error averaged in absolute value tends to zero by conditional convergence for a random pair. The weights specifying membership in $\mathcal B$ are fixed given $\mathcal C$. The argument works also with $`-Z_i`$ or any bounded continuous function in place of the indicator. Truncating the absolute value and applying the first-moment assertion after (6) gives the second line.

## Charging the multiplicities at the unit

The binary partitions on the whole list agree exactly with those at the unit by the [norm estimate (7)](block-count-fluctuations-at-the-critical-peak-split.md#exact-reduction-to-a-prime-cycle). Indeed $d\ln(2n)=o(n)$ by $R^2=o(h)$ and $h\le n$, while the log measure is at most $1/1000$. For the above blocks,

~~~math
                 \sum_i A(B_i)\le A(W)+O(rR).                       \tag{8}
~~~

For $N$ this is the [consecutive cut estimate (4), (6)](block-count-fluctuations-at-the-critical-peak-split.md#the-cost-of-a-cut-at-a-unit). To recall the argument, at fixed total, after the preceding blocks are specified all possible readings on one block differ from a fixed one by values with signed representations on both this block and the later sites. Shifting the cut to zero, every such value is an algebraic integer bounded by $`k_i`$ at conjugates of modulus at least one and by $`(1-|w|)^{-1}`$ at each contracting conjugate $w$. The linked discriminant and packing argument bounds their log count by $`O(d\ln(2d+2k_i))=O(R)`$ deterministically. Multiplying the count bounds and local peak multiplicities gives (8). For $M$, use differences of two independent sums. The possible differences on the block now vary by values with coefficients at most two in absolute value, changing the log count bound by $O(d)$. Each block difference has largest probability at zero, so the probability of total zero is bounded above by the product of these local probabilities times $\exp(O(rR))$, as in the [collision version of the cut estimate](the-degree-between-two-sample-sizes-after-the-abel-transition.md#fluctuations-at-the-change-in-rate).

Both $A(I)$ and $\ln Q(I)$ are increasing under inclusion. For $A(I)$ use independent addition, for $\ln Q(I)$ use the old peak with the extra digit fixed or agreement of the two new digits. Consequently exchanging one site changes $A$ by at most $\ln 2$. Exposing the elements of $V$ successively gives variance $O(m)$ for $A(V)$ by the martingale variance identity, since two possible next choices have completions coupled by one transposition. Thus with probability tending to one,

~~~math
          A(W)\le A(V)\le m\ln2+O(h/R),
~~~

as $\sqrt m=o(h/R)$. By (8), $`|E|\le h/R`$ and $r\sqrt k\asymp h/R$, there is a constant $C\ge1$ such that with probability tending to one,

~~~math
     a_i=\frac{A(B_i)/\ln 2-k_i/2}{\sqrt k},
                   \qquad r^{-1}\sum_i a_i\le C .                    \tag{9}
~~~

On disjoint sets $Q$ is supermultiplicative by combining peaks or simultaneous collisions. Using monotonicity of $A$ on the pieces yields

~~~math
       \ln Q(D)\ge(\ln2)\sqrt k\sum_i (Z_i-a_i)_+ .
~~~

For $W\setminus D$ the same holds with $`-Z_i`$. Put $t=2C+6$ and choose $`\mathcal B=\{i:a_i\le t\}`$. If at least half the blocks belong to this family, (7) at $t+1$ implies both positive-part sums are at least a fixed positive multiple of $r$ with probability tending to one. If fewer do, then $`\sum_{i\in\mathcal B}(-a_i)\ge 3r`$ by (9). Subtracting $`\sum_i|Z_i|`$ still leaves at least $r$ with probability tending to one by (7). These estimates hold on a common high-probability event, proving (1).

Thus the multiplicity loss must be seen even on the two lists selected by one actual collision. This is a lower bound on their multiplicities. It leaves open a uniform positive lower bound for the Abel deficit.
