# A rank term above the measure on every slow mask

For ordinary binary sums, the log measure of a single lift gives a lower bound on every slow mask at the original prime. There is a positive correction for **each independent direction**, even when reduction identifies distinct algebraic sums. On a mask minimal under deletion the correction per direction grows at least as the logarithm of the inverse rate.

## Statement at one prime

Let $p$ be an $n$-bit prime and $x$ a residue of order at least $n$. Write

~~~math
  S(I)=\ln\left|\left\{\sum_{i\in I} b_i x^i\bmod p:
                                      b_i\in\{0,1\}\right\}\right|
~~~

for $I\subseteq[0,n)$. Define $R(I)$ to be the dimension over $\mathbb Q$ of the space of labels $`(c_i)_{i\in I}`$ for which $`\sum_{i\in I} c_i b_i`$ is determined by the binary sum modulo $p$. Thus $R(I)$ is the nullity of the matrix of **all binary differences** with equal readings.

There is an absolute $`w_0>0`$ with the following property for all sufficiently large $n$. Suppose at least one nonempty mask has rate $`S(I)/|I|\le w_0`$. There is one nontorsion algebraic unit $\alpha$ reducing to $x$ that works throughout. Put

~~~math
      H_r=\ln M(\alpha^r),\quad d_r=\deg(\alpha^r),\quad
      b(I)=\max\left(R(I),\dim_{\mathbb Q}
                    \mathop{\mathrm{span}}\{\alpha^i:i\in I\}\right).
~~~

For **every** $`0<w\le w_0`$, every nonempty $I$ of size $m$ with $S(I)\le wm$, and every $r\ge1$ such that $I$ lies in one residue class modulo $r$,

~~~math
 \boxed{\displaystyle
     S(I)\ge m H_r+\big(\ln 2-H_r-e^{-1/(2\sqrt w)}\big)b(I).}         \tag{1}
~~~

In particular $`H_r<w`$. If every proper nonempty subset has rate greater than $w$, then for an absolute $C$,

~~~math
 \boxed{\displaystyle
     S(I)\ge mH_r+\big(\ln(1/w)-C\big)b(I).}                          \tag{2}
~~~

The same conclusions apply to sums at a nontorsion algebraic unit itself, using its own measure, powers and labels.

Here is a consequence with no minimality assumption. Suppose $I$ is contained in an ordinary progression of length $l$ and integer step $r>0$, and $`w=S(I)/m\le w_0`$. Then

~~~math
       \boxed{\displaystyle
           w\ge H_r+\frac{\ln(1/w)-C}{\lceil l/d_r\rceil}.}            \tag{3}
~~~

Indeed choose an inclusion-minimal nonempty subset $J$ of rate at most $w$. Break the progression into $`\lceil l/d_r\rceil`$ consecutive blocks of at most $`d_r`$ terms. In a most populated block the powers at positions of $J$ are independent, so $`b(J)\ge |J|/\lceil l/d_r\rceil`$. Apply (2) to $J$. In particular for all masks of width $n$ one can take $r=1,l=n$.

In particular at a prescribed step $r$ the shortest length $l$ admitting a mask of rate at most $w$ must satisfy

~~~math
         l\ge d_r\left(\frac{\ln(1/w)-C}{w-H_r}-1\right).
~~~

For a mask of rate below $w$ apply (3) at its actual rate and weaken the result. This is a necessary cost even with arbitrary erasures. The inequality holds for the full width of the original prime and does not need a separate injectivity assumption on binary differences.

## A common lifting threshold

Write $`\Lambda_I`$ for the integer kernel of evaluation modulo $p$ at the given positions. Put

~~~math
    B_s(I)=\min_{M\subseteq\Lambda_I}
             \{\ln\det M+s(|I|-\mathop{\mathrm{rank}}M)\},\qquad
      u=\ln\sqrt2,\qquad F=[0,n).
~~~

Use sublattices, with covolume in their span, $\det 0=1$ and greatest rank at ties. We use the following facts from the [lattice profile proof](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

* Under a coordinate embedding of kernels, a minimizer at $s$ maps into the greatest-rank minimizer at any higher or equal threshold. For the projection of the kernel off a minimizing span at $s$ chosen with the tie rule, every rank-$`j`$ sublattice with $j>0$ has determinant greater than $e^{sj}$.
* The cost is increasing and submodular in the mask. The [translated covering argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) works at every threshold. Thus $`|I|B_s(F)\le(2n-1)B_s(I)`$.
* At $u$ we have $`B_u(I)\le48 S(I)`$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

Fix $\epsilon=10^{-3}$. Take $\sigma$ such that $`B_\sigma(F)=\epsilon n`$. This is possible since the cost is continuous, piecewise linear with at most $n+1$ candidate ranks, starts at zero and eventually equals $\ln p$. The assumed slow mask gives $`B_u(F)\le96w_0 n<\epsilon n`$, so $\sigma>u$.

We recall why there is a common nontorsion unit for all minimizing lattices through $\sigma$. At width $n$ the minimizing span is nonzero and has codimension $k\le\epsilon n/\sigma$. Increase the width at fixed threshold. The codimension cannot increase since both the original span and its shift occur at the next width. Each step costs at most $\sigma$ by retaining the old lattice. Through $k$ steps the cost is at most $`2\epsilon n<\ln p`$, so the codimension stays positive. Some consecutive pair of widths therefore has equal codimensions. By the [equal-codimension argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the minimizing lattice at the earlier width consists of the fitting integral multiples of one primitive polynomial $G$ with $G(x)=0$ modulo $p$ and nonzero constant term. By Jensen on its shifted rows, $`\ln M(G)\le 2\epsilon n/(n-k)<\ln2`$, forcing unit extreme coefficients.

Choose an irreducible factor reducing to zero at $x$ and let $\alpha$ be any root. It is an algebraic unit and all modular minimizing lattices through $\sigma$ on every mask vanish at it by nesting. In particular $`B_u(F)`$ is the same at $\alpha$ and at $x$. Torsion would have order at least $n$ and would contradict the [high-order root bound used after (8)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) since $`B_u(F)/n\le96w_0`$.

For the mask in (1), translating the exponents and dividing their differences by $r$ identifies the relations of its minimizing lattice at $u$ with relations at $\beta=\alpha^r$. The lattice has positive rank and log covolume at most $48w$ times its rank, since $`48w<u`$. Hence by [Jensen on the echelon vectors, (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit),

~~~math
                         H_r\le 48w .                                \tag{4}
~~~

## Absorbing the cost of reduction one mask at a time

We construct rational vectors $`v_i`$, $i\in I$, with rank $b\ge b(I)$ and the following properties. Write $\widetilde S$ for log support with weights $`v_i`$.

~~~math
  \begin{aligned}
        &\text{Equality at the vectors implies equality at both }
                                       x\text{ and }\alpha,
        \\ &S(I)\le \widetilde S(I)\le S(I)+\eta b,\qquad
                                      \eta=e^{-1/(2\sqrt w)}.
  \end{aligned}                                                       \tag{5}
~~~

For $s\le\sigma$ write $`k_s`$ for the codimension of the chosen minimizing lattice on $I$. We claim that some $s$ with $1/\sqrt w\le s\le\sigma$ has

~~~math
                     200 m s e^{-2s}\le e^{-s/2} k_s.                \tag{6}
~~~

Indeed the cost at $`s_0=1/\sqrt w`$ is at most $`s_0 B_u(I)/u\le 48\sqrt w\,m/u`$, less than $\epsilon m/4$. The covering inequality at $\sigma$ gives $`B_\sigma(I)\ge\epsilon m/2`$. If (6) fails at $s$, doubling the threshold costs at most $`s k_s<200ms^2 e^{-3s/2}`$. The sum over all doublings from $`s_0`$ is less than $\epsilon m/4$ for small $`w_0`$. This is impossible even if the last doubling stops at $\sigma$.

Use orthogonal projection off this minimizing span for the first coordinates of $`v_i`$, applied to the coordinate unit vectors. The projection is rational. The minimizing lattice is saturated in the full integer lattice since $`B_s(I)\le B_\sigma(F)<\ln p`$ and its saturation index divides $p$. Thus equality of projections implies equality at both $x$ and $\alpha$. The projection has rank $`k_s`$.

In any one modular fiber, subtract the projection of one word from every projected word. The resulting points lie in the projected kernel within radius $\sqrt m$. Its positive-rank subdeterminants satisfy the bound at $s$ above. The [Gaussian projection count (4)](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain) bounds the log number of these points by $200ms e^{-2s}$. This estimate only uses the radius, dimension at most $m$ and the subdeterminants. Append the coordinate evaluations of a basis for the rational labels on $I$ to the projected vectors. This adds no distinctions inside a modular fiber. The joint rank $b$ is at least $R(I)$ and at least the rank of the powers at $\alpha$, since every rational relation on the projections yields a relation on those powers. Now (6) proves (5).

For the native algebraic version use the powers in a rational basis together with all their rational labels. Then (5) holds without loss and (4) follows directly by the same lattice argument at $u$.

## Partitioning the remaining positions

We need the following amplification property. Write $`H=H_r`$ and use the index set in powers of $\beta=\alpha^r$ after translating. For any power of two $a$ such that $`aH\le h_*=\tfrac12\ln(49/48)`$ there is a partition into $a$ classes such that every subset $J$ of a single class satisfies

~~~math
                        \widetilde S(J)\ge aH |J| .                  \tag{7}
~~~

First, the [binary volume estimate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives log support at least $m' H'$ on every interval of length $m'$ at a unit of log measure $`H'\le h_*`$. The same holds on every finite set of positions. To see this, choose a uniform distinct sum on a long interval and take its lexicographically first representation. Its restriction to any subset is the first representation of the restricted sum. Apply the entropy chain rule to the clips of all translates of the given set, as in the [translated cover (2)](../2026-12-16/ordinary-growth-on-every-mask-from-one-colored-partition-coefficient.md#how-a-single-mask-bounds-the-partition-coefficient). For a mask of span $l$ and size $m$ the interval log count at length $N$ is at most $(N+l)/m$ times its mask log count. Send $N$ to infinity.

For a dyadic $Q$ let $e=[\mathbb Q(\beta):\mathbb Q(\beta^Q)]$. The log measure of $\beta^Q$ is $QH/e$. At successive squarings $Q/e$ starts at one and stays the same or doubles, and tends to infinity since $e\le\deg\beta$. Choose $Q$ with $Q/e=a$. Group the residue classes modulo $Q$ into $a$ packets of $e$ consecutive residues. Within a packet the readings on the $e$ residues are independent over $\mathbb Q(\beta^Q)$ in the sense that the initial $e$ powers, after a common translation, form a basis. Thus the number of sums is the product of the individual counts. The preceding mask bound at $\beta^Q$ gives (7), since equality for the vectors implies equality at $\alpha$.

## Keeping one cube at each addition

If $C$ is the set of subset sums of $j$ independent rational vectors and $A,B$ are finite nonempty sets in the same vector space, then

~~~math
             |A+B+C|\ge 2^j\sqrt{|A|\,|B|}.                         \tag{8}
~~~

This is the cube case of the [quasicube inequality](https://publications.hse.ru/pubs/share/direct/809451625.pdf#page=132). For a direct proof, partition $A,B$ by cosets of the lattice generated by the cube vectors. For a pair of parts of sizes $a',b'$ translate to lattice coordinates, thicken each by $[0,1)^j$, and apply Brunn–Minkowski. The sum of the thickened sets is the union of unit cubes at the sums with $C$, since $`[0,2)^j=\{0,1\}^j+[0,1)^j`$. The number of outputs is at least $((a')^{1/j}+(b')^{1/j})^j\ge2^j\sqrt{a'b'}$. Taking the largest part of $A$ of size $`a_*`$ and summing over the parts of $B$ gives $`2^j\sqrt{a_*/b_*}\,|B|`$ since the output cosets are then distinct. Interchange $A,B$ and take a geometric mean. The case $j=0$ is immediate.

Take $a$ leaves in a complete binary tree. Number the $a-1$ internal vertices by increasing depth, starting at one. Before using (7), reserve pairwise disjoint independent sets of the $`v_i`$, one for each internal vertex $j$, of respective sizes $`b_j`$. Use the $a$ classes in (7) for the remaining positions at the leaves. At each internal vertex add the two child sets and the reserved cube. Iterating (8) gives

~~~math
  S(I)\ge mH-\eta b+
       \sum_{j=1}^{a-1}\left(
         \frac{\ln2}{2^{\lfloor\log_2 j\rfloor}}-H
                       \right)b_j.                                   \tag{9}
~~~

Indeed the leaf contributions have weight $1/a$ and the cube gains have weight $2^{-\mathrm{depth}}$. Take $a=2$ and one basis of size $b$. This proves (1).

For (2), choose each successive independent set to be a basis of the vectors still available. Before choosing the $`j`$th basis at most $(j-1)b$ positions have been used. The remaining vectors have rank $`b_j`$. One can complete them to rank $b$ with $`b-b_j`$ of the deleted vectors. Their cube supplies $`2^{b-b_j}`$ disjoint translates of the remaining sumset. By minimality the remaining log count is at least $w$ times the number remaining, for $j>1$, including the empty remainder. By (5),

~~~math
            (b-b_j)\ln2\le \big((j-1)w+\eta\big)b .
~~~

This holds for $j=1$ as well. Choose the largest dyadic $a$ with $`48wa\le h_*`$. By (4) this is admissible and $\ln a=\ln(1/w)-O(1)$. At depth $l$ the average shortfall in rank from $b$ costs at most $(2^{l+1}w+\eta)b$ after weighting. Summing these losses gives $O(b)$, since $wa=O(1)$ and $\eta\ln a=o(1)$. The total subtracted term $`H\sum b_j`$ is at most $Hab=O(b)$. The gain before these losses is $b\ln a$, proving (2).

The argument gives a positive correction at the original prime simultaneously for every slow mask. Its size per position still depends on rank relative to mask size. A degree-independent positive growth rate remains open.
