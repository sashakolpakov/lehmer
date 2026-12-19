# Full sparse pressure at one contraction scale

There is no additive structure hypothesis in this result. The number of contracting roots can grow arbitrarily quickly. They need not be separated by any specified distance.

Let $\alpha$ run through nontorsion algebraic units of log Mahler measure $H\to0$. Write its contracting conjugates in turns as

~~~math
       z_i=\exp(-H w_i-2\pi\mathrm i\vartheta_i),
            \qquad w_i>0,\qquad\sum_i w_i=1 .
~~~

For a conjugation-invariant sublist of $r$ roots suppose

~~~math
           c/r\le w_i\le C/r,\qquad h=H\sum_{\rm list}w_i              \tag{1}
~~~

with fixed $c,C>0$. Let $N_R$ be the maximum number of angles of the sublist in an arc of length $RH/r$, counting multiplicities. Assume

~~~math
                   \lim_{R\to\infty}\frac{\limsup N_R}{R}=0.          \tag{2}
~~~

The inner limit superior is along the units with $R$ fixed. For example (2) holds if arcs of length $B H/r$ contain a bounded number of angles, with that same bound for all fixed $B$ and the starting index allowed to depend on $B$. More generally the bound can grow sublinearly in $B$.

**Theorem.** With $y_j$ the angle in radians at $\alpha^j$ of a Haar character of $\mathbb Z[\alpha]$ and $P_\alpha(t)=\lim_{n\to\infty}n^{-1}\ln\int\exp(t\sum_{0\le j<n}\cos y_j)$,

~~~math
     \boxed{P_\alpha(h)=o(H),\qquad
            P_\alpha(t)\le(t-h)_++o(H)\qquad(t\ge0).}                \tag{3}
~~~

In particular if the list carries all but $o(H)$ of the log measure, the [pressure and signed return coefficient bounds](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) hold. The same is true if for every fixed $\delta>0$ one can keep a list of mass $\sum w_i\ge1-\delta$ meeting (1) and (2), with constants allowed to depend on $\delta$. This last assertion follows from the 1-Lipschitz property and letting $\delta\downarrow0$.

There are two ingredients. First we adapt the [mixed Gaussian estimate](adding-comparable-structured-and-diffuse-log-masses-by-gaussian-observation.md) to (2). Then we extract as many pieces as needed **before** choosing which of them to test. This order allows arbitrarily bad dependence on the number and ranks of the progressions.

## Using the weaker local count

Put $Q=\lceil r/H\rceil$ and round each angle to $\lfloor Q\vartheta_i\rfloor\bmod Q$. Use representatives from $0$ through $Q-1$. Multiplicities of these integers are bounded by (2). For any sublist $B$ put

~~~math
 E(B)=\#\{(i,j,k,l)\in B^4:
                  a_i+a_j\equiv a_k+a_l\pmod Q\},
                 \qquad a_i=\lfloor Q\vartheta_i\rfloor .
~~~

We first prove (3) with $h$ replaced by the combined log mass of any fixed number of disjoint conjugation-invariant pieces of sizes $\asymp r$ whose rounded sets have doubling $O(1)$, together with a disjoint conjugation-invariant remainder $B$ with $E(B)=o(r^3)$. Doubling is the ratio of sumset size to set size. It can be measured modulo $Q$ or on the integer representatives, with a factor at most two between them. The pieces need not exhaust the original list.

The remainder has the required diffuse fourth moment by the [Poisson convolution estimate in the mixed theorem](adding-comparable-structured-and-diffuse-log-masses-by-gaussian-observation.md), discarding it if its mass is $o(H)$. The diffuse occupancy hypothesis holds by (2) at $R=1$. We explain the only change on the other pieces, where the mixed theorem initially uses bounded occupancy on a much longer arc of length $c/r$.

Use the **actual rounded sets** $A_i$ of the pieces for merging. Pass to subsequences on which each ratio $|A_i+A_j|/r$ either stays bounded or tends to infinity. In the bounded case the union still has doubling $O(1)$, since the internal sumsets have size $O(r)$ and each set has size $\asymp r$. Merge the pieces and repeat, at most a fixed number of times. For the surviving pieces,

~~~math
                        |A_i+A_j|/r\to\infty\qquad(i\ne j).
~~~

Apply [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) in the integers to each representative set. Enclose it in a symmetric progression $P_i$ of bounded rank with product of side lengths $O(r)$, including a translate as a length-one generator. Symmetrizing the coefficient ranges only costs a bounded factor in volume. Reduce the progressions modulo $Q$. Their pairwise sumsets still have size divided by $r$ tending to infinity.

For a piece with $r_i\asymp r$ members apply the [dual lattice construction](concentration-at-the-contraction-scale-from-a-dual-lattice.md#a-grid-from-a-progression-with-sublinear-local-counts) with generators divided by $Q$, scale $1/Q$, auxiliary mass $r_i/Q$, and product of side lengths $O(r_i)$. Condition (2) is exactly sufficient for its local count assumption since $1/Q\le H/r$. Thus on a subsequence there is a denominator $m_i$ with

~~~math
           m_i/Q\to0,\qquad
              \max_{\text{piece }i}\|m_i\vartheta\|_{\mathbb R/\mathbb Z}
                                                   =O(m_i/Q).
~~~

The nearest grid residues have bounded multiplicity, since angles sharing a residue lie within an arc of length $O(H/r)$. The scaled offsets and weights are bounded since the actual log mass $g_i$ on the piece satisfies $g_i/r_i\asymp1/Q$. One can take all $m_i/Q$ asymptotically equal by using the same target first coordinate in the lattice rounding, tending to zero more slowly than all the short basis lengths.

This supplies the grids in the [structured prefix calculation](adding-comparable-structured-and-diffuse-log-masses-by-gaussian-observation.md#the-structured-prefixes). The subsequent phase approximation uses bounded offsets, a representative rounded angle per occupied grid residue and $|P_i|=O(r)$. Distinct residues give distinct rounded representatives because the angular error is $O(1/Q)$ and $m_i=o(Q)$. The intersection estimate there uses only $|P_i+P_j|/r\to\infty$. Thus (11) there holds, with no further use of the longer arc bound. The Gaussian integrals and relative entropy comparison give the claimed bound at the combined mass. In the absence of a diffuse part, omit its integral and use just the same structured argument. With no structured pieces the [fourth moment theorem](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) suffices.

## Extracting a remainder with vanishing relative energy

Start from any subsequence. For the full list and then each remaining list $B_j$ after $j$ extractions, pass to a subsequence with

~~~math
                        E(B_j)/r^3\to e_j.
~~~

These numbers are bounded by (2) at $R=1$, since any three indices leave only boundedly many choices of the fourth. If $e_j=0$ stop. Otherwise we can extract a conjugation-invariant piece with bounded doubling and size at least $c(e_j)r$, where $c(e_j)$ is bounded below whenever $e_j$ is bounded below.

Indeed the distinct rounded representatives have integer energy $\gg e_j r^3$ by bounded multiplicity and the fact that each modular pair sum has at most two integer lifts. Thus they number $\gg_{e_j}r$. Apply [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) and the [small difference to small sum argument](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#passing-from-additive-counts-to-a-progression) to get a subset $S$ of size $\gg_{e_j}r$ with $|S\pm S|=O_{e_j}(r)$. Keep a root for each element of $S$ and include its conjugate. The extra rounded residues belong to $-S$ or $-S-1$ modulo $Q$, so the resulting set still has doubling $O_{e_j}(1)$. Remove this piece to get $B_{j+1}$. Take a further subsequence on which its removed fraction of the original count has a limit $p_{j+1}$.

In an infinite extraction, $\sum_{i\ge1}p_i\le1$ by disjointness and $e_j\downarrow0$ by the lower size bound. Choose a diagonal subsequence with a depth $J\to\infty$ so that

~~~math
       E(B_J)/r^3=e_J+o(1),\qquad
       \sum_{i\le J}
           \left|\frac{|\text{piece }i|}{r}-p_i\right|=o(1).
~~~

Indeed at depth $J$ take a sufficiently late member of the nested subsequence with the errors at most $1/J$ in total, increasing the original index each time. For each fixed piece the doubling and positive size bounds persist. In a finite extraction, just use all the pieces and the final remainder.

Now for any $\delta>0$ fix $K$ with $\sum_{i>K}p_i\le\delta$. **Keep the first $K$ pieces together with $B_J$, not $B_K$.** The discarded fraction is at most $\delta+o(1)$, hence the log mass discarded is at most $(C\delta+o(1))H$. The remainder has energy $o(r^3)$ even at this fixed $K$. The preceding mixed bound and the pressure Lipschitz estimate give

~~~math
                  \limsup P_\alpha(h)/H\le C\delta .
~~~

Let $\delta\downarrow0$. As every starting subsequence admits this argument, (3) follows.

## Consequences for losses at several scales

Here is one way to identify what is left. Use the full list of contracting conjugates, with weights as above. Say a choice of positive numbers $t=t(\alpha)$ captures mass $m$ at its scale along a subsequence if

~~~math
        \lim_{K\to\infty}\liminf
           \sum_{t/K\le w_i\le Kt} w_i\ge m .
~~~

Suppose $P_\alpha(H)\ge\epsilon H$ along a sequence, for some $0<\epsilon<1$. One of the following must happen after extraction.

* There are disjoint arcs $J$ containing assigned groups of weights of total mass bounded below by a positive constant. For a fixed constant $C'$, if $b_J$ is the mass assigned to $J$, then $|J|\le C'H b_J$ and the largest ratio $w_i/b_J$ over all assigned indices tends to zero.
* A scale captures a positive mass, but **no** scale on any further subsequence captures mass greater than $1-\epsilon$. In particular a positive mass must escape every fixed multiplicative enlargement of the captured scale.

To see this suppose the first conclusion is impossible on every subsequence. The [dual lattice alternatives](concentration-at-the-contraction-scale-from-a-dual-lattice.md#statement) already give a scale carrying positive mass. We show that every captured mass $m>0$ satisfies $m\le1-\epsilon$.

Choose $0<\delta<m/4$ and a fixed $K$ for which the displayed band eventually has mass at least $m-\delta$. Use the [dyadic deletion argument](concentration-at-the-contraction-scale-from-a-dual-lattice.md#selecting-the-mass-to-remove) on the full list, with no initial weight cutoff. In that proof the limiting marked mass must be zero, since any positive value gives the first conclusion here by the maximal cell construction. Thus on a further subsequence we may delete mass at most $\delta$ in conjugate pairs so that for every fixed positive integer $a$, some fixed $K_a$ satisfies

~~~math
          \sum_{\substack{\text{retained }i:\ \vartheta_i\in J\\ w_i\le u}}
                   w_i\ll K_a u+ |J|/(aH)
~~~

for all arcs $J$ and $0<u\le1$ eventually, with absolute implied constant. Retain only the band among these survivors. Its cardinality $r$ satisfies $rt\asymp_{K,m}1$, and (1) holds. In the last estimate put $u=\min(1,Kt)$ and $|J|=RH/r$. Dividing by $t/K$ gives

~~~math
                      N_R\ll_{K,m} K_a+R/a .
~~~

Take the upper limit along the units and then let $R\to\infty$ after dividing by $R$. Letting $a\to\infty$ proves (2). Hence $P_\alpha(H)/H\le1-m+2\delta+o(1)$ by (3). Send $\delta$ to zero. To read the second conclusion with actual limits on every fixed integer enlargement, pass to a diagonal subsequence for those masses.

The argument does not add contributions from scales whose ratios diverge. It also leaves the first alternative open when substantial mass occupies intervals of angles comparable to its own log mass.
