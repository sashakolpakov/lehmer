# How far to translate cyclic subset sums to lose half their mass

At an odd prime $`p`$ and a nonzero multiplier $`x`$, let $`Y_n`$ be the number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Let $`h_y`$ count the subsets of the **tail** $`x,\ldots,x^{n-1}`$ with sum $`y`$, and set $`f_y=2^{1-n}h_y`$. For integer $`t`$ define the overlap and the first half-overlap distance by

~~~math
 O(t)=\sum_{y\bmod p}\min(f_y,f_{y+t}),\qquad
 w=\min\{t\ge1:O(t)\le1/2\}.
~~~

Use $`w=\infty`$ if the set is empty. The following lower bound holds at every such prime, even when the overlaps increase at some later shifts:

~~~math
                 \log Y_n\ge \frac{n(1-O(t))^2}{2t^2}
                 \quad(t\ge1),\qquad
                 \log Y_n\ge\frac{n}{8w^2}.                            \tag{1}
~~~

For each bit length $`n`$, now select a prime $`2^{n-1}<p<2^n`$ and a multiplier of order greater than $`p^{1/3}`$ by minimizing the number of distinct subset sums on just the first $`\lfloor\log_2 n\rfloor`$ powers, breaking ties by least prime and then least positive multiplier. Write $`w_n`$ for its distance. The **uniform exponential growth conjecture is equivalent to $`w_n`$ being bounded along an unbounded subsequence**. If uniform growth fails, the counts obey the sharper law

~~~math
 w_n\to\infty,\qquad
          w_n^2\frac{\log Y_n}{n}\longrightarrow
             \frac{(\Phi^{-1}(3/4))^2}{2}=0.227468\ldots ,              \tag{2}
~~~

where $`\Phi`$ is the standard normal distribution function. The price of a long half-overlap distance is therefore determined to first order. A bound on $`w_n`$ by an absolute integer remains open. [Prime selection and equivalence to uniform growth](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md) · [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## The bound at one prime and an exact identity for three counts

Set $`\mu_y=(f_{y-1}+f_y)/2`$ and $`m_y=(f_{y-1}-f_y)/(f_{y-1}+f_y)`$, using zero if the denominator vanishes. These are the full-word endpoint law and the conditional mean of the first sign $`2B_0-1`$. Write $`v=\sum\mu_y m_y^2`$ and $`\tau=\sum\mu_y|m_y|=1-O(1)`$. The mutual information of the first bit and the full endpoint is the last increment of its Shannon entropy. The increments decrease as independent suffix bits are added. The relative entropy of a bit of mean sign $`m`$ against a fair bit is at least $`m^2/2`$. Hence $`\log Y_n\ge nv/2\ge n\tau^2/2`$. The triangle inequality for total variation gives $`1-O(t)\le t\tau`$, proving (1).

At each $`y`$ with $`h_y>0`$, form a rational number from three consecutive counts,

~~~math
 C_y=\frac{h_y^2-h_{y-1}h_{y+1}}
              {(h_y+h_{y-1})(h_y+h_{y+1})}.
~~~

Direct subtraction gives $`2C_y=m_{y+1}-m_y`$. Summation by parts gives **exactly** $`\mathbb E_f C=v`$, since $`\sum_y f_y(m_{y+1}-m_y)=\sum_y(f_{y-1}-f_y)m_y`$. This computes the same positive mean using only the tail table.

## The tail on each integer line

At the selected pair there is eventually a nontorsion algebraic unit $`\alpha`$ of degree $`d\le\lfloor\log_2 n\rfloor`$ and measure $`M(\alpha)<\sqrt3`$ giving precisely the same labeled word partition. Put $`H=\log M(\alpha)`$, $`b^2=1-e^{-2H}`$ and $`\epsilon=d\log(8n)/n`$. First work in the native lattice $`\mathbb Z[\alpha]`$, and partition its tail values into cosets of $`\mathbb Z\cdot1`$. The finite-width first-bit comparison supplies an affine function $`L(y)`$ on the lattice, the linear predictor of the signed endpoint after converting back to bit coordinates. It satisfies $`L(y+1)-L(y)=2b^2`$, since the coefficient of the first sign is $`b^2`$. Its sixth moment under $`\mu`$ is at most $`15b^6`$. For $`0<H\le1/4`$ it satisfies

~~~math
       \mathbb E_\mu (m-L)^2\ll b^6+\epsilon,\qquad
                    b^2\le v\le 2(H+\epsilon).                          \tag{3}
~~~

In particular the curvature has $`\mathbb E_f(C-b^2)^2\ll b^6+\epsilon`$: both $`f_y`$ and $`f_{y-1}`$ are bounded by $`2\mu_y`$, and $`2(C_y-b^2)`$ is the difference of two successive predictor errors. [Predictor, degree dependence and transfer](how-often-the-two-first-bit-counts-can-be-exactly-equal.md)

On each occupied integer line give its sites Gaussian weights proportional to $`\exp[-(L(y)+b^2)^2/(2b^2)]`$. Normalize to unit mass on the line, then multiply by the actual tail mass of that line. Denote the resulting probability law on the whole lattice by $`g`$. Then

~~~math
                  \|f-g\|_{\rm TV}\ll b^2+\frac{\sqrt\epsilon}{b}.        \tag{4}
~~~

To prove (4), denote the unit-mass Gaussian on one line by $`q_j`$, indexing its sites consecutively by integers. It is proportional to $`e^{-2b^2(j-a)^2}`$ for some real $`a`$. Its edge bias $`(q_{j-1}-q_j)/(q_{j-1}+q_j)`$ is exactly $`\tanh L(j)`$. Set $`r_j=f_j/q_j`$, interpreting $`f_j`$ as its original unnormalized mass on the line. At every edge,

~~~math
 \mu_j|m_j-\tanh L(j)|=
       \frac{q_{j-1}q_j}{q_{j-1}+q_j}|r_j-r_{j-1}|.
~~~

Averaging $`|r_j-r_l|`$ for two independent $`q`$ samples and telescoping along the segment joining them bounds half the $`q`$-mean deviation from $`\sum q_j r_j`$ by $`\sum_j q(({-\infty},j))q([j,\infty))|r_j-r_{j-1}|`$. The product of these two tail probabilities is at most $`C\min(q_{j-1},q_j)/b`$. Indeed, if $`q_j\le q_{j-1}`$ then $`q_{j+l}/q_j\le e^{-2b^2l^2}`$ for $`l\ge0`$, and reflection covers the other case. Summing over lines now bounds the TV distance by $`C b^{-1}\mathbb E_\mu|m-\tanh L|`$. Cauchy–Schwarz, (3) and $`|z-\tanh z|\le |z|^3`$ prove (4).

The same estimate holds after conditioning on each **maximal occupied run**, with error averaged by its actual mass. Apply the edge proof to the restriction of $`f`$ to each run extended by zero on a separate copy of its integer line. Its edge observations consist of the run and its next site, so these edge sets are disjoint. On each run the Gaussian for comparison is the original $`q`$ on the entire line. In particular choose one run per line maximizing $`q(R)`$. Every other run has $`q(R)\le1/2`$, so its conditional TV error is at least $`1/2`$. Together all those other runs carry at most $`O(b^2+\sqrt\epsilon/b)`$ of the tail mass. This gives a bound on holes that would split a typical line into two runs of substantial mass.

## Reading the translation distance

Overlap with any translate changes by at most $`2\|f-g\|_{\rm TV}`$ when replacing $`f`$ by $`g`$. For a unimodal discrete Gaussian $`q`$, its TV distance from its integer translate by $`t>0`$ equals the mass of the $`t`$ consecutive sites centered as nearly as possible at the mode parameter $`a`$. Uniformly in $`a,t`$ that mass is $`2\Phi(bt)-1+O(b^2)`$. For details, take the normalized continuous density proportional to $`e^{-2b^2s^2}`$. Its midpoint integral error summed over any union of unit cells is at most a constant times the integral of the absolute second derivative, which is $`O(b^2)`$ by scaling. This also controls the discrete normalizer. Moving the center of the continuous interval from the nearest grid center to $`a`$ costs $`O(b^2)`$ because the first derivative of the interval mass vanishes at its symmetric center and the derivative of the density is uniformly $`O(b^2)`$. Mixing over integer lines preserves the overlap formula because translation by $`t`$ preserves every line. Thus, simultaneously for all native integer shifts,

~~~math
                 O(t)=2\Phi(-b|t|)+O\!\left(b^2+\sqrt\epsilon/b\right).  \tag{5}
~~~

For the selected prime, (5) holds for $`|t|\le n`$. An equality of two tail sums up to such a translate lifts to exactly the same integer difference at $`\alpha`$. Otherwise a nonzero norm, bounded by $`(2n)^d e^{nH}<p`$ at large $`n`$, would be divisible by $`p`$. Conversely every native equality reduces. This transfers the exact overlaps, including multiplicities, and the comparison of three consecutive counts under $`f`$.

There is also a bound at every height in the selected range. Under $`f`$ the centered real reading $`L+b^2`$ is a Rademacher sum of variance proxy at most $`b^2`$. Translation by $`t`$ moves it by $`2tb^2`$. Splitting the overlap halfway between the two means and using the subgaussian tail bound gives $`O(t)\le 2e^{-t^2 b^2/2}`$. Consequently $`w_n\le\lceil2/b\rceil`$ whenever the comparison lifts through that shift. This holds eventually since the house bound gives $`H\ge(\log2)/(4d)`$ and $`d\le\log_2 n`$. A uniform positive gap therefore bounds $`w_n`$, while (1) and the selection theorem give the converse.

If uniform growth fails, the selected $`H`$ tends to zero and $`\epsilon=o(H^A)`$ for every fixed $`A>0`$. Thus (5) has error $`O(b^2)`$ throughout the window. Writing $`z=\Phi^{-1}(3/4)`$, monotonicity of the normal tail near $`z`$ bounds the **first** crossing by $`z-O(b^2)\le bw_n\le z+b+O(b^2)`$. Finally $`b^2/2\le v/2\le(\log Y_n)/n\le H+\epsilon`$, by the entropy bound above and the native lattice count. Since $`b^2\sim2H`$, this proves (2). It also shows from (3) that $`C_y/v\to1`$ in squared mean under the fair tail law. A positive proportion of fair tail words with $`h_y^2\le h_{y-1}h_{y+1}`$ along a subsequence would therefore force uniform exponential growth.

There is an unconditional quantitative upper bound on the search distance. With $`k=\lfloor\log_2 n\rfloor`$,

~~~math
 \limsup_{n\to\infty} w_n
     \left(\frac{\log\log k}{\log k}\right)^{3/2}
     \le \frac{\sqrt2}{3}\Phi^{-1}(3/4)<0.318 .
~~~

Indeed a positive gap bounds $`w_n`$. In the other case use $`bw_n\to z`$, $`b^2\sim2H`$, and Louboutin's bound $`H\ge(9/4-o(1))(\log\log k/\log k)^3`$ at degrees $`d\le k`$ with $`H\to0`$. The factor multiplying $`w_n`$ still tends to zero. [Louboutin's asymptotic bound in Smyth's survey](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## An integer obstruction on the occupied runs

Take every maximal consecutive run $`R`$ of positive tail counts on the selected prime cycle. At the selected prime at least one residue is vacant because there are fewer tail words than residues. Write $`F_R=\sum_{y\in R}f_y`$ and $`D_R`$ for the alternating sum of the $`f_y`$ from one end of the run. If growth fails, their exact rational counts must also satisfy

~~~math
          0<\sum_R \frac{D_R^2}{F_R}\ll b^6\asymp w_n^{-6}.            \tag{6}
~~~

To prove the upper bound, index the sites on a run by integers $`j`$ and extend its $`f_j`$ by zero. Over its edges, $`\sum(-1)^j(f_{j-1}-f_j)=-2D_R`$ and $`\sum(-1)^j(f_{j-1}+f_j)L_j=-2b^2D_R`$ since consecutive readings differ by $`2b^2`$. These identities can be read on the lifted integer line, including the outer edges. Hence $`(1-b^2)^2 D_R^2/F_R\le\sum_{\text{edges of }R}\mu_j(m_j-L_j)^2`$ by Cauchy–Schwarz. The edge sets of the runs are disjoint. Summing and applying (3) gives (6), with strict positivity from the singleton below. Thus the arithmetic question includes whether the exact excess of even over odd sites, weighted by their word counts inside each run, can decay this quickly.

For comparison, perfectly constant curvature on a finite occupied run gives a binomial distribution exactly. At the first site $`m=-1`$ and just after the last $`m=1`$. If the run has length $`l`$, constant $`C`$ gives increments $`2/l`$ and hence $`h_{j}/h_{j-1}=(l-j)/j`$ for $`1\le j<l`$, indexing from zero. At a native nontorsion unit there is always a singleton run: choose a real linear functional on the lattice tensor $`\mathbb R`$ vanishing on $`1`$ but on none of $`\alpha,\ldots,\alpha^{n-1}`$. No positive power can be rational, since it is a nontorsion algebraic unit. The maximizing tail word is unique and alone on its integer line. Thus exact constant curvature over all occupied sites would require all runs to be singletons. An absolute lower bound on curvature fluctuations in the regime of (2) remains unproved.

As a finite check, the short-support rule at $`n=8`$ selects $`p=131,x=11`$. The first four overlaps have numerators $`33,14,30,64`$ out of 128 tail words, so $`w=1`$ and the full support has 87 elements. The increases illustrate the need to control every earlier shift in the first-crossing argument. [Exact small-prime selection](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md#why-the-same-pair-works-up-to-the-full-width)
