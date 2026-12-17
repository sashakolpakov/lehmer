# The fraction of cyclotomic directions retained by ordinary binary sums

Let $`X=\sum_i\varepsilon_i a_i`$ for independent fair bits and a finite list in an abelian group. Select $`N=bt`$ positions for integers $`b\ge1,t\ge2`$. Partition them in any way into $`b`$ packets of size $`t`$. In each packet label its positions by the complex $`t`$th roots of unity, once each, in any order. Alongside the group sum, read the sum of the labels in each packet from the same bits. The joint reading $`Z`$ lies in

~~~math
 V=\mathbb Q(\zeta_t)^b,\qquad D=\dim_{\mathbb Q}V=b\varphi(t).
~~~

Let $`W`$ be the rational span of the differences of the $`Z`$ readings of words with equal group sum on the selected positions. Put $`k=\dim W`$. With Shannon entropies measured in nats,

~~~math
 \ln|\mathop{\mathrm{supp}}X|\ \ge\ H(X)
 \ge\left(1-\frac{k}{D}\right)bH_t
 \ge\left(1-\frac{k}{D}\right)\frac{N}{5},
 \qquad
 H_t=H\left(\sum_{z^t=1}\varepsilon_z z\right).
 \tag{1}
~~~

In particular take $`p`$ prime, $`n=\lceil\log_2p\rceil`$, and $`a_i=x^i`$ on the first $`n`$ exponents. If the ordinary growth rate $`g=(\ln|\mathop{\mathrm{supp}}X|)/n`$ tends to zero, then at **every** choice of $`N\ge\gamma n`$ sites for fixed $`\gamma>0`$, and every packet partition and labeling as above, $`k/D\ge1-5g/\gamma`$. In one packet one can take labels $`\zeta_t^i`$ on the first $`t`$ sites. This forces near-full relative rank even at the orders with the smallest totient ratios. Several packets detect joint dependencies even when the individual return spaces fill each field. [Rank bounds for incomplete cyclotomic lists](ordinary-subset-growth-with-a-growing-rank-of-missing-sparse-returns.md#how-many-independent-returns-are-visible-at-a-root-of-unity)

## Entropy under a rationally irreducible symmetry

Suppose a finite-support random vector $`Z`$ in a rational vector space of dimension $`D`$ has a linear symmetry group preserving its law and acting irreducibly over $`\mathbb Q`$. At every rational subspace $`W`$,

~~~math
 H(Z\bmod W)\ \ge\ (1-\dim(W)/D)\,H(Z).
 \tag{2}
~~~

Indeed set $`f(W)=H(Z)-H(Z\bmod W)`$. This function is invariant and supermodular on rational subspaces. For subspaces $`U,W`$, the pair of quotient readings determines and is determined by the reading modulo $`U\cap W`$. Their common reading modulo $`U+W`$ has entropy at most their mutual information, by data processing. Rearranging gives $`f(U)+f(W)\le f(U\cap W)+f(U+W)`$.

Let $`s`$ be the largest ratio $`f(W)/\dim W`$ over nonzero subspaces. The maximum exists because the finite support admits finitely many equality partitions. Two maximizing subspaces have a maximizing sum, by supermodularity, dimension additivity and $`f(U\cap W)\le s\dim(U\cap W)`$, including zero intersection. A maximizer of largest dimension therefore contains every maximizer. It is invariant under the symmetry group and hence equals $`V`$. Thus $`s=H(Z)/D`$, proving (2).

For the packet vector, independent multiplication by $`\zeta_t`$ in each field coordinate and all permutations of the packets preserve the law. Any nonzero common invariant rational subspace contains a vector with a nonzero coordinate. Subtract that vector from its rotation in this one coordinate. The result is supported there and is nonzero. Its rotations span the full field coordinate over the rationals, and permutations then give the entire space. Applying (2), the group sum on the selected positions determines $`Z\bmod W`$. Adding the independent remaining positions cannot decrease Shannon entropy. Finally $`H_t\ge t/5`$ by the entropy bound for distinct complex roots of unity. This proves (1). The retained fraction in (2) is exact for the packet law when $`W`$ is the sum of some entire packet coordinates, by independence. [Entropy bound for distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

## Concentration of colliding pairs on affine subspaces

For $`0<\delta\le1`$ let $`q_\delta\in(0,1/2)`$ solve

~~~math
 h_2(q_\delta)+q_\delta\ln2=\delta/5,\qquad
 h_2(q)=-q\ln q-(1-q)\ln(1-q),
 \qquad c_\delta=2q_\delta^2 .
~~~

Every affine rational subspace of codimension at least $`\delta D`$ contains probability at most $`\exp(-c_\delta N)`$ of the packet vector $`Z`$. The same bound holds for the difference of two independent copies $`Z-Z'`$ by conditioning on the second copy.

To prove the assertion, consider any atom of the quotient by a subspace of the stated codimension. Ignore empty atoms. Let $`\mathcal A`$ be its preimage in the fair $`N`$-bit cube, of probability $`\alpha`$, and let $`R`$ be Hamming distance to this preimage. Changing one bit changes $`R`$ by at most one. The bounded differences inequality at $`R=0`$ gives $`\mathbb E R/N\le\sqrt{\ln(1/\alpha)/(2N)}`$. From each word subtract a nearest word of $`\mathcal A`$, breaking ties deterministically. The signed edit vector determines the quotient value since the subtracted word always gives the chosen atom. If the average nonzero coordinate probability of the edit vector is $`q=\mathbb E R/N`$, its entropy is at most $`N(h_2(q)+q\ln2)`$ by the chain rule, the two possible nonzero signs and concavity. If $`\alpha>\exp(-c_\delta N)`$, then $`q<q_\delta`$, contradicting (2) and $`H(Z)\ge N/5`$. [Bounded differences inequality](https://www.stat.cmu.edu/~larry/=sml/Concentration.pdf#page=6)

Now choose a second independent full word with group sum $`X'`$ and packet vector $`Z'`$. Suppose that conditional on $`X=X'`$, the difference $`Z-Z'`$ belongs with probability at least $`\eta>0`$ to a union of $`L`$ affine rational subspaces of codimension at least $`\delta D`$. The list and its directions may depend arbitrarily on the entire second word, including its group endpoint. Conditional on that word the list is fixed, so the independence of the first word bounds the unconditional probability of this event by $`L\exp(-c_\delta N)`$. Intersecting with the event of a group collision gives

~~~math
 |\mathop{\mathrm{supp}}X|\ge \frac{1}{\Pr(X=X')}
            \ge \frac{\eta}{L}\exp(c_\delta N).
 \tag{3}
~~~

Thus when $`N`$ is a positive proportion of the natural width, a subexponential number of subspaces capturing even $`\exp(-o(N))`$ of the colliding pairs forces exponential ordinary growth. In particular it suffices to enclose the native readings in a single deficient affine subspace in each group fiber that contributes to the required fraction of the collisions. Their directions can vary across fibers. The rank of the span of *all* return readings can equal $`D`$ in (3). A group-independent reason that such concentration must occur for every remaining multiplier has yet to be established.
