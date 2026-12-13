# Coupling the whole prime arc record to the native torus

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$. Retain the mark if the $`2n`$ signed power jumps are distinct and their additive graph has distance greater than $`n^3`$ from zero to $`1/2`$. At sufficiently large retained marks the native lift supplies a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$. Write $`d=\deg\alpha`$, $`H=\ln M(\alpha)`$ and $`S=\ln p-(n-1)H`$.

At a uniform prime frequency take the phases $`hx^j/p`$, $`0\le j<n`$. On the native side take a Haar-uniform additive character of $`\mathbb Z[\alpha]`$ and its phases on the same powers of $`\alpha`$. Assign each site an arbitrary fixed arc, with centers, sizes and choices of endpoints allowed to vary across sites and marks. Its arc record is the vector of zero-one membership indicators. There is one coupling of the phase vectors that works for every such choice. For any $`m`$ selected sites its Hamming distance $`D_m`$ between the records satisfies

```math
 \mathbb E D_m\le v_m=2\sqrt m\,\Delta+4m/p,\qquad
 \Delta=\tfrac12 d\sqrt n\,e^{-S/d}\ll (n\ln n)^{-1/2}.                  \tag{1}
```

Thus the total variation distance of the entire $`n`$-bit records is $`O(1/\sqrt{\ln n})`$. Their Shannon entropies differ by at most $`m h_2(v_m/m)`$ on the selected sites, hence by $`O(\sqrt{\ln n})`$ even on the full word. Here $`h_2`$ denotes binary entropy in nats.

For $`4\Delta<\eta<1`$ and $`q=\lceil n/d\rceil`$ there is the stronger bound

```math
 \Pr(D_m\ge\eta m)\le\exp[-(m/q)D_{\rm KL}(\eta\Vert4\Delta)].           \tag{2}
```

For $`\eta\ge\sqrt\Delta`$ and large $`n`$, its right side is at most $`\exp[-c\eta m S/n]`$ for an absolute $`c>0`$. All the estimates include masks consisting of scattered sites.

## Rounding the whole character at once

Use the integer power basis in the native order. Its modular evaluation kernel is an index-$`p`$ lattice $`I`$. The characters coming from the prime form the finite subgroup $`I^*/\mathbb Z^d`$ of the character torus. Write $`G_n=\sum_{j\lt n}v_jv_j^{\mathsf T}`$ for the Gram matrix of the native power vectors. Euclidean transference gives covering radius at most $`\Delta`$ for $`G_n^{1/2}I^*`$. The retention estimates also give $`d\ll n/\ln n`$ and $`e^{-S/d}\ll\sqrt{\ln n}/n^2`$. These last two factors together give the degree-uniform upper bound in (1). They also imply $`\ln(1/\Delta)\ge S/(5d)`$ eventually. Indeed $`S/d\ge2\ln n-O(\ln\ln(3n))`$, while the prefactor $`d\sqrt n/2`$ costs at most $`(3/2)\ln n`$ in its logarithm. [Retained lift and dual covering radius, equations (3) and (4)](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)

Draw a native Haar point $`Y`$. Choose a measurable nearest modular point $`r(Y)`$ in this metric, and independently choose a uniform modular point $`U`$. Put $`V=r(Y)+U`$ and $`W=Y+U`$. Then $`V`$ is uniform on the modular subgroup and independent of the displacement $`E=Y-r(Y)`$ modulo the native lattice. The point $`W=V+E`$ is native Haar. Choose a lift of the displacement attaining the covering bound. Writing $`e_j`$ for its phase displacement at site $`j`$ gives

```math
                            \sum_{j\lt n}|e_j|^2\le\Delta^2.
```

The real lift can be chosen as a function of $`Y`$ and is independent of $`V`$. Conditional on it, the modular phase at each selected site is uniform on the $`p`$-point circle grid. A displacement $`e_j`$ changes arc membership only on two intervals of total length at most $`2|e_j|`$, up to their endpoints. The grid probability is at most $`2|e_j|+4/p`$. Summation and Cauchy–Schwarz prove (1). In either direction the conditional entropy of one record given the other is at most the entropy of their bitwise difference vector. Subadditivity and concavity of binary entropy prove the stated entropy bound for large $`n`$, when $`v_m/m<1/2`$. [Coupling by a common modular translation](../2026-12-09/counting-correlated-shifts-of-one-sign-sequence-on-prime-orbits.md)

## Controlling rare changes without smoothing the arcs

A mismatch requires the native phase to be within $`\Delta`$ of one of the prescribed boundary points. Its boundary-neighborhood probability is at most $`4\Delta`$. Partition the full window into $`q`$ consecutive blocks of at most $`d`$ sites. Inside each block the native phases are jointly Haar on the full coordinate torus. Indeed any $`d`$ consecutive powers form a rational basis, making the dual map onto the corresponding torus surjective. This also gives independence on the selected subset of that block.

Let $`B`$ count the selected boundary-neighborhood hits, so $`D_m\le B`$. Applying Hölder across the $`q`$ blocks and independence inside each block gives, for $`t\ge0`$,

```math
 \mathbb E e^{tB}\le[1+4\Delta(e^{qt}-1)]^{m/q}.
```

Optimizing in $`t`$ proves (2). If $`\eta\ge\sqrt\Delta`$, then $`D_{\rm KL}(\eta\Vert4\Delta)\ge\eta[\ln(\eta/(4\Delta))-1]\ge(\eta/3)\ln(1/\Delta)`$ eventually. Now use $`q\le2n/d`$ and the lower estimate on $`\ln(1/\Delta)`$.

In particular, suppose $`H\to0`$ and $`mH\to\infty`$. Take $`\eta=\max(\sqrt H,\sqrt\Delta)`$. The fraction of mismatches exceeds $`\eta=o(1)`$ with probability $`o(e^{-KmH})`$ for every fixed $`K>0`$, since $`S/n\to\ln2`$ and $`\eta/H\to\infty`$. For any event about the selected arc records, its prime probability is at most the native probability of its Hamming neighborhood of radius $`\lceil\eta m\rceil`$ plus this error, and conversely. One coupling controls all partial counts and all macroscopic blocks simultaneously. The exponential cost of a fixed linear occupation deficit for the native torus is still the unresolved quantity for a degree-independent gap. [The fixed-arc criterion](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md#the-exponential-rate-in-a-fixed-arc)
