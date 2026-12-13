# Primitive switches in the fibers of a binary sum

Let $`a_0,\ldots,a_{n-1}`$ belong to an abelian group in which doubling is injective. This covers the additive group of an odd prime field. A primitive signed zero sum is a nonempty signed set of sites summing to zero with no proper nonempty zero subsum in those signs. Each such support determines its signing up to overall sign.

Two binary words drawn from endpoint fibers can be coupled so that their entire disagreement is a single primitive representation of the endpoint difference. For the geometric list $`a_j=x^j`$ this gives an exact positive decomposition of the conditional covariance and a finite test for exponential growth. All logarithms below are natural.

## A uniform signing is a mixture of independent flips

On a fixed set $`U`$, let $`\mathcal S_U(t)`$ be the set of full signings of sum $`t`$. At a nonzero target call a signing primitive if it contains no nonempty signed zero subsum. A signing is primitive at that target exactly when its fiber has size one. Indeed flipping a subset preserves the sum precisely when the signed sum on that subset vanishes. At target zero on a nonempty set the two opposite orientations always occur, and primitivity is equivalent to the fiber having size two.

A uniform element of any nonempty $`\mathcal S_U(t)`$ has the following mixture law. First choose a partition of $`U`$. When $`t\ne0`$ it has one block with a unique signing of sum $`t`$. Every other block has exactly two opposite primitive zero signings. At $`t=0`$ there are only zero blocks. Conditional on this partition, the zero blocks take their orientations independently with probability one half.

To prove the law, use induction on the support size. The empty and primitive fibers have the asserted law. Otherwise sample an ordered pair of signings with equal sum, excluding identical pairs and, at zero target, opposite pairs. Every first signing has the same positive number of permitted partners, so it is still uniform. On their agreement set $`A`$ the first signing has sum $`t`$, and on the disagreement set $`B`$ it has sum zero, by injectivity of doubling. Both sets are nonempty. For each such split every pair of a target signing on $`A`$ and a zero signing on $`B`$ gives exactly one permitted ordered pair. Thus conditional on the split the two first-signing components are uniform and independent. Apply the induction separately. Forgetting the intermediate splits leaves the same conditional product law, since each terminal support determines its one or two possible orientations. The construction uses only rational probabilities.

For example, at five sites of weight one and target one, a uniform signing has three plus signs. One can first choose a singleton for the target and pair the other four sites, then give each pair opposite fair signs. The induction applies also when the primitive blocks have different lengths.

## Transport between two endpoint fibers

Start with independent binary words $`X,Y`$ drawn from the same product of Bernoulli laws, conditioned respectively on endpoints $`s,t`$. Condition also on their disagreement set $`U`$ and all common bits outside it. On each differing site the product of the two prior probabilities is $`p_i(1-p_i)`$, independent of orientation. The endpoints fix the signed sum of $`Y-X`$ to $`t-s`$. Conversely this equation implies both endpoint equations on the conditioned mask, since the sum of the endpoints is fixed and doubling is injective. The sign of $`Y-X`$ on $`U`$ is therefore uniform on $`\mathcal S_U(t-s)`$.

Sample its primitive partition and replace $`Y`$ by $`X`$ on every zero block. This preserves the endpoint and the complete marginal law of $`Y`$. Conditional on the mask, common bits and partition, this operation just reverses independent fair block orientations in the second word. It leaves $`X`$ unchanged. At $`s\ne t`$ the resulting disagreement is one primitive representation of $`t-s`$. At equal endpoints the two resulting words coincide. In particular the bipartite graph of primitive moves between two nonempty uniform binary fibers carries a coupling with the uniform marginals, even when their sizes differ.

## An exact path cover on the tail cube

At an odd prime $`p`$ and $`n=\lceil\log_2p\rceil`$, take the $`N=2^{n-1}`$ binary words on the positive exponents through $`n-1`$ as vertices. Direct an edge from $`b`$ to $`b'`$ when the endpoint increases by one and the signed difference $`b'-b`$ is primitive. Let $`k`$ be the minimum number of vertex-disjoint directed paths covering every vertex, counting a singleton as one path. If $`h_y`$ counts the tail words of endpoint $`y`$, then

```math
 \frac{k}{N}=\frac1{2N}\sum_{y\in\mathbb F_p}|h_{y+1}-h_y| .
```

Indeed between consecutive nonempty fibers the primitive coupling guarantees a matching saturating the smaller side. For any set of vertices on the smaller side, its uniform marginal mass is no greater than the marginal mass of its neighbors on the larger side, which implies Hall's condition. Choose these matchings independently for each ordered pair of consecutive fibers. Each vertex has at most one predecessor and one successor. A directed cycle would have at least $`p`$ vertices, whereas $`N<p`$. The resulting paths use $`\sum_y\min(h_y,h_{y+1})`$ edges, and no path cover can use more. Subtraction from $`N`$ proves the formula. The earlier unrestricted matching calculation gives the same value even with arbitrary disagreement allowed on the edges. [Matching two bit classes](../2026-12-09/at-what-mask-density-two-classes-of-binary-words-can-be-matched.md)

The same quantity is twice the optimal first-bit guessing accuracy minus one. In particular it gives $`\ln|\Sigma_n|/n\ge J(k/N)`$ with $`J`$ as below: the mean absolute posterior sign is $`k/N`$, its information is the mean of $`J`$ of that absolute sign, and Jensen and the decreasing entropy increments give the bound.

Here is a prime-graph statement equivalent to the full conjecture. Use the additive Cayley graph on the jumps $`\pm x^j`$ for $`0\le j<n`$, retain marks having $`2n`$ distinct neighbors at zero and graph distance greater than $`n^3`$ from zero to $`1/2`$. On these marks the assertion is that **every path cover of the primitive tail graph requires at least a fixed positive fraction of its vertices as paths**, for all sufficiently large primes.

For the forward implication the finite distance estimate supplies a nontorsion unit $`\alpha`$ reducing to $`x`$ with $`(M(\alpha)^{n-1}/p)^{1/d}\le C\sqrt{\ln(2n)}/n^2`$, where $`d=\deg\alpha`$. Thus $`n^d M(\alpha)^{n-1}<p`$ at all sufficiently large primes. Every ternary polynomial of degree below $`n`$ has either zero native value or nonzero absolute norm at most this upper bound. In the second case it cannot vanish at $`x`$. This preserves all first-bit comparisons, including the proper signed subsums in the primitive-edge test. The native first-bit bound therefore gives $`k/N\ge1-M(\alpha)^{-2}`$. A uniform Mahler gap gives the asserted positive fraction.

Conversely every fixed nontorsion unit with $`M(\alpha)<\sqrt2`$ has retained roots at arbitrarily large primes by the distance estimate. At these roots the native partitions agree for all sufficiently large primes by the same elementary norm bound, now with fixed degree. Consequently $`k/N`$ tends to twice the native limiting guessing accuracy minus one. For a hypothetical sequence with $`H=\ln M(\alpha)\downarrow0`$ these limiting fractions are $`2\sqrt{H/\pi}+O(H^{3/2})`$, with the prime limit taken first for each unit. The required uniform lower bound on the path count is open. [Distance estimate and retention of reducing primes](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character) · [Native first-bit accuracy](../../solved-conjectures/research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md)

The power recurrence matters at every step of this statement. In the same width put $`m=\lfloor n/2\rfloor`$ and use the list

```math
 1,2,\ldots,2^{m-1},\qquad 3,3\cdot2,\ldots,3\cdot2^{n-m-1},
```

where the first block consists of consecutive powers of two. The ratio is two except at one join. For sufficiently large primes all $`2n`$ signed jumps are distinct, and a walk of length at most $`n^3`$ has an integer representative of magnitude $`O(n^3 2^{n/2})< (p-1)/2`$. The same graph-distance condition therefore holds. Nevertheless the minimum path fraction is $`\Theta(2^{-n/2})`$. Indeed each tail word has a unique coordinate pair $`(j,l)`$ in the rectangle $`0\le j<A=2^{m-1}`$, $`0\le l<B=2^{n-m}`$ and has endpoint $`2j+3l`$. The injection $`(j,l)\mapsto(j-1,l+1)`$ raises the endpoint by one on $`(A-1)(B-1)`$ vertices. The matching formula gives the same maximum size upon restriction to primitive edges, so the path fraction is at most $`1/A+1/B`$. It is at least $`1/(2A+3B)`$, since on a proper interval of at most $`2A+3B`$ residues the largest multiplicity is at least $`N/(2A+3B)`$ and every directed path visits that residue at most once. The full list still has at least $`2^m`$ distinct binary sums. Thus the failure of the path inequality for a one-break list is exponential even while the neighbor and distance tests hold.

## What the lengths of the paths force

Let the paths in any such cover have vertex counts $`\ell_1,\ldots,\ell_k`$. Put $`E`$ equal to the infimum of the squared norm of the mean over ensembles of primitive directed edge differences. As soon as the cover uses an edge,

```math
 E\ \le\ \frac{3}{N^{-1}\sum_i\ell_i^3-1}.
```

In particular $`k/N\ge\sqrt{E/(3+E)}`$, by convexity of the cube function. If there are no edges, the path fraction is one. This bound is finite-dimensional and uses the coordinates of the binary words.

To see the numerator, on a path of $`\ell`$ vertices give its $`j`$th edge weight $`j(\ell-j)/2`$, for $`1\le j<\ell`$. If $`b_j`$ is its $`j`$th vertex and $`t_j=j-(\ell+1)/2`$, summation by parts gives

```math
 \sum_{j=1}^{\ell-1}\frac{j(\ell-j)}2(b_{j+1}-b_j)
   =\sum_{j=1}^\ell t_jb_j,\qquad
 \sum_{j=1}^{\ell-1}\frac{j(\ell-j)}2
   =\sum_{j=1}^\ell t_j^2=\frac{\ell(\ell^2-1)}{12}.
```

Write $`W=(\sum_i\ell_i^3-N)/12`$ for the total edge weight. Normalize by $`W`$ to obtain a primitive ensemble. The vertex coefficients $`t_j`$ sum to zero on each path. For any unit vector $`u`$, the sum over the entire binary cube of $`\langle u,b-\mathbf1/2\rangle^2`$ is $`N/4`$. Thus the square of the mean paired with $`u`$ is at most $`N/(4W)`$ by Cauchy–Schwarz and the displayed identities. Taking the supremum over $`u`$ proves the bound.

At a faithful reduction of a unit with log Mahler measure $`H`$, the mean polynomial estimate gives $`E\ge e^{2H}-1`$. Therefore every primitive path cover, including ones that use fewer than the maximum possible number of edges, satisfies

```math
 \frac1N\sum_i\ell_i^3\le 1+\frac{3}{e^{2H}-1}.
```

For a minimum cover this statistic is also at least $`(N/k)^2`$. For a fixed native source along its sufficiently large retained reductions and then $`H\downarrow0`$, the previous section bounds the statistic for **every** minimum cover between $`(\pi/4+o(1))/H`$ and $`(3/2+o(1))/H`$. These are estimates for the second moment of the length of the path containing a uniformly sampled vertex. They quantify the distribution of the path lengths in a hypothetical small-measure sequence.

## Conditional covariance from primitive zero sums

Now let $`X`$ have independent fair signs, $`S=\sum a_iX_i`$, and $`X'`$ be an independent copy conditional on $`S`$. Write $`D=(X-X')/2`$, $`m=\mathbb E[X\mid S]`$, and

```math
 C=\mathbb E\,\mathop{\mathrm{Cov}}(X\mid S)
   = I-\mathbb E[mm^{\mathsf T}]
   =2\mathbb E[DD^{\mathsf T}].
```

On the disagreement set the two signs are opposite and their signed sum there is zero. Conditional on the mask, common signs and endpoint, the active signing is uniform. For each primitive support $`B`$ write $`r_B`$ for either of its two signed rows extended by zero. Given the partition of the disagreement, the independent orientations cancel the off-block terms. Hence exactly

```math
 C=\sum_B \lambda_B r_Br_B^{\mathsf T},\qquad
 \lambda_B=2\Pr(B\text{ occurs in the partition}),\qquad 0\preceq C\preceq I.
```

The coefficients satisfy $`\lambda_B\le 2^{1-|B|}`$. Indeed, given $`S`$, the two specified opposite sign patterns on $`B`$ have the same probability $`u(S)\le1/2`$, since either orientation sums to zero there. Selection requires the two copies to exhibit opposite specified patterns. Its probability is at most $`2\mathbb E[u(S)^2]\le\mathbb E u(S)=2^{-|B|}`$.

This gives a test entirely in terms of the signed primitive supports of the finite list. Form the explicit matrix

```math
 L=\sum_B 2^{1-|B|}r_Br_B^{\mathsf T}.
```

If $`\Sigma`$ is the set of binary subset sums, and $`(\cdot)_+`$ retains positive eigenvalues, then

```math
 \ln|\Sigma|\ \ge\ H(S)\ \ge\ \tfrac12\mathop{\mathrm{tr}}(I-L)_+ .
```

Indeed the signed and binary endpoints have equal support size. Independence gives $`\sum_i I(X_i;S)\le H(S)`$, and the binary relative entropy bound gives $`2I(X_i;S)\ge\mathbb E m_i^2`$. Now $`I-C`$ is positive and dominates $`I-L`$. Trace against the projector onto the positive spectrum of $`I-L`$ to finish. One may strengthen the certificate by maximizing $`\mathop{\mathrm{tr}}T`$ subject to $`T=\sum_B q_Br_Br_B^{\mathsf T}\preceq I`$ and $`0\le q_B\le2^{1-|B|}`$: half the difference between $`n`$ and this maximum is also an entropy lower bound.

## A regularized count in each angular sector

Retain each site independently with probability $`0<z\le1`$, with mask $`J`$. Write $`P_J`$ for its diagonal projector. A primitive support survives with probability exactly $`z^{|B|}`$. Consequently the matrix

```math
 L(z)=\sum_B(z/2)^{|B|-1}r_Br_B^{\mathsf T}
```

satisfies the stronger simultaneous bounds

```math
 \frac{F_n}{n}\ \ge\ \frac{z}{2n}\mathop{\mathrm{tr}}(I-L(z))_+
 \ \ge\ \frac z2\int_0^1
 \left(1-\frac1n\sum_B(z/2)^{|B|-1}
      |r_B(e^{2\pi i t})|^2\right)_+\,dt .
```

Here $`r_B(Z)=\sum_j(r_B)_j Z^j`$. Apply the covariance construction to the masked list, padding its matrix $`C_J`$ with zeros. Its sum entropy is at most $`F_n`$ for each mask by independent addition. Hence $`2F_n\ge\mathbb E\,\mathop{\mathrm{tr}}(P_J-C_J)`$. The matrix $`K(z)=\mathbb E C_J/z`$ is positive, is bounded above by both $`I`$ and $`L(z)`$, and has normalized trace at least $`1-2F_n/(nz)`$. This proves the first inequality by projection. For the second, apply convexity of the positive part to the spectral measure of $`I-L(z)`$ at $`u_t=(e^{2\pi i jt})_{j<n}/\sqrt n`$, then integrate using $`n\int u_tu_t^*dt=I`$. All finite-width expressions are polynomials or integrals of bounded functions.

In particular, if for some fixed $`z,\eta,\delta>0`$ the weighted sum divided by the width is at most $`1-\eta`$ on angles of measure at least $`\delta`$, then $`|\Sigma_n|\ge\exp(z\eta\delta n/2)`$. There is also a statement about feasible coefficients. The function $`u_t^*K(z)u_t`$ is a positive weighted sum of these squared primitive polynomials, lies in $`[0,1]`$ everywhere, and has $`L^1`$ distance at most $`2F_n/(nz)`$ from the constant one. Every weight in its matrix representation is at most $`(z/2)^{|B|-1}`$.

This pins down where a spectral proof would have to act. Consider any sequence of native nontorsion units and widths for which $`F_n/n=o(z)`$ and $`z\to0`$. For every fixed $`A`$ the same $`L^1`$ approximation to one persists after deleting all primitive supports of size at most $`A`$. Indeed for each fixed $`w\ge2`$ there are at most $`nD(w)`$ such supports of weight $`w`$, by the nondegenerate unit equation after translating the first site. There are no singleton supports. Their contribution to the normalized trace of $`K(z)`$ is therefore at most $`\sum_{w=2}^A D(w)w(z/2)^{w-1}=O_A(z)`$. This estimate is uniform in the degree. If Lehmer fails, the required sequence of widths exists by the entropy rate bound, for instance with $`z=\sqrt H`$. Thus a putative counterexample must reproduce the constant angular density in $`L^1`$ using long primitive returns alone, with the stated caps on every weight. The actual coefficients in this statement come from the random disjoint partitions; the explicit majorant $`L(z)`$ can have larger mass. [Uniform count at fixed arity](why-small-net-sign-counts-require-many-changes-in-the-representing-rows.md#short-primitive-relations-and-a-localized-linear-functional)

## Primitive representations of the first power

Suppose $`a_j=x^j`$, where $`x`$ is nonzero in an odd prime field or is a nontorsion algebraic unit. Conditional on $`D_0\ne0`$, take the unique block containing zero and orient it as $`w=(1,-v)`$. Then $`\sum_{j>0}v_jx^j=1`$ and $`v`$ contains no nonempty signed zero subsum. The event has probability $`C_{00}/2`$. Keeping its block in the positive covariance decomposition preserves the entire zeroth column, since all discarded blocks vanish at that site. Whenever $`C_{00}>0`$ this gives

```math
 \mathbb E v_j=-C_{j0}/C_{00},\qquad
 \mathbb E[ww^{\mathsf T}]\preceq C/C_{00}\preceq I/C_{00},\qquad
 \|\mathbb E v\|_2^2\le(1-C_{00})/C_{00}.
```

For the last inequality use $`C^2\preceq C`$. Thus passing to primitive rows preserves the posterior mean exactly while controlling every direction of the second moment. Write $`E^{\rm prim}`$ for the infimum of $`\|\mathbb E v\|^2`$ and $`\Lambda^{\rm prim}`$ for the infimum of $`\|\mathbb E[ww^{\mathsf T}]\|_{\rm op}`$ over finite ensembles of primitive representations at any width. At a unit of log Mahler measure $`H`$,

```math
 e^{2H}\le 1+E^{\rm prim}\le\Lambda^{\rm prim}
                         \le e^{2H}+O(H^3)\qquad(H\downarrow0).
```

The first inequality is the circle norm bound on the rational mean polynomial with constant term one. Real ensemble weights give the same infimum by finite rational approximation. The second follows from $`\mathbb E[ww^{\mathsf T}]\succeq(\mathbb E w)(\mathbb E w)^{\mathsf T}`$. For the upper bound the first-sign posterior estimate gives $`\limsup_n(1-C_{00})\le1-e^{-2H}+O(H^3)`$, uniformly in degree and signature. More elementarily the entropy increment gives the upper bound $`1/(1-2H)`$ for $`H<1/2`$. [Mean polynomial and first-sign estimates](one-sided-signed-representations-that-detect-the-full-mahler-measure.md#constructing-the-integer-ensemble-from-binary-fibers)

At a fixed prime and width $`n`$, if every primitive ensemble there has second-moment operator norm at least $`1+c`$, then $`\ln|\Sigma_n|/n\ge J(\sqrt{c/(1+c)})`$, where $`J(t)=((1+t)\ln(1+t)+(1-t)\ln(1-t))/2`$. Indeed the preceding construction forces $`1-C_{00}\ge c/(1+c)`$; the binary entropy increment is at least $`J(\sqrt{1-C_{00}})`$ by convexity in the squared argument. The increments decrease with width by data processing, so the mean increment through width $`n`$ bounds the last from above. If $`C_{00}=0`$, that last increment is $`\ln 2`$. The sparse-row equivalence at width $`\lceil\log_2p\rceil`$ also holds for primitive rows and the operator norm in place of squared mean plus one. For the finite-to-native lower bound the same common factor and mean polynomial suffice. For the reverse implication every fixed native primitive row remains primitive at all sufficiently large reducing primes, by excluding prime divisors of norms of its finitely many nonzero signed subsums. [Quantifiers and exceptional primes](a-sparse-sign-count-test-at-the-original-binary-width.md)

## How many prescribed offsets may be erased

Fix $`T\subset\{1,\ldots,n-1\}`$ of size $`q`$. Let $`I_{n,T}`$ be the mutual information between the first sign and the signed sum on $`[0,n)\setminus T`$. Let $`F_n`$ be the entropy of the full sum. For every such set, regardless of the locations of its offsets,

```math
 I_{n,T}\le (q+1)\,F_n/n .
```

Join two sites if their positive difference lies in $`T`$. Color the sites in decreasing order. Each site has at most $`q`$ already colored neighbors, so there is an independent color class $`J`$ of size at least $`n/(q+1)`$. The entropy of the sum on $`J`$ is at most $`F_n`$ by independent addition. Reveal its signs from the left. Conditional on previously revealed signs, the information about the next sign is the mutual information in the remaining suffix of $`J`$. After translating its exponents to start at zero, this suffix uses only retained positions of $`[0,n)\setminus T`$. The larger list adds independent noise, so the information in each suffix is at least $`I_{n,T}`$. Summing via the chain rule proves the claim. The same proof gives the sharper factor $`n/|J|`$ for any exhibited independent set.

Consequently, if $`\delta=2(q+1)F_n/n<1`$, there is an ensemble of primitive representations avoiding **every prescribed position in $`T`$** with

```math
 \|\mathbb E v\|^2\le\delta/(1-\delta),\qquad
 \|\mathbb E[ww^{\mathsf T}]\|_{\rm op}\le1/(1-\delta).
```

Apply the primitive construction on the pruned list and use $`1-C_{00}\le2I_{n,T}`$. For fixed $`q`$ and a native algebraic unit, $`\limsup_n F_n/n\le H`$, so the same asymptotic bounds hold with $`2(q+1)H`$ in place of $`\delta`$ when that number is below one. The deleted positions may change at every width. For example, if all primitive representations of weight at most $`A`$ can be hit at $`q`$ offsets, this constructs a small-norm ensemble consisting entirely of representations longer than $`A`$. Low entropy would therefore force entire families of primitive returns to survive targeted erasures. A uniform obstruction to those families at eligible prime multipliers is still missing.
