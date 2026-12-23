# Residue saturation of every long binary row

A uniform choice among the **distinct** sums in a binary row becomes uniform in every fixed finite additive quotient of the order. This holds at every sufficiently large width, and the quotient exponent can grow almost linearly with the width. For two adjacent rows the resulting lower bound retains the full order index even at a positive limiting rate. It applies to all shifts $o(m)$ at once.

## The prime window

Fix $Q\ge2$ and take primes of bit length $2Qm$ and $`x\in\mathbb F_p^\times`$ of order greater than $\sqrt p$. Use natural logs and put

~~~math
       B=\sum_{i=0}^{m-1}\{0,x^{Qi}\},\quad S=\ln|B|,
       \qquad T_j=\ln\frac{|B+x^jB|}{|B|}.
~~~

Consider any sequence with $m\to\infty$,

~~~math
                   m/200\le S\le m/100,\qquad T_1=O(1).
~~~

There is a **finite list** of nontorsion algebraic units $\alpha$ such that, at each sufficiently large input, one of them reduces to $x$ with

~~~math
   \theta=\alpha^Q,\qquad F=\mathbb Q(\alpha)=\mathbb Q(\theta),\qquad
   H=\ln M(\theta)=Q\ln M(\alpha)\in[1/200,1/100).
~~~

Put $L=\mathbb Z[\theta]$, and for every integer $j$ put

~~~math
     P_j=\sum_{\sigma:F\hookrightarrow\mathbb C}
                 \ln(1+|\sigma\alpha|^j),\qquad
     M_j=[L+\alpha^j L:L].
~~~

Uniformly for $`|j|\le m/10`$ we have, for some $\delta>0$,

~~~math
   \boxed{\displaystyle
       T_j\ge P_j+\ln M_j
             -O\left(\frac{|j|+1}{m}+m^{-\delta}\right).}           \tag{1}
~~~

The constants and $\delta$ can depend on $Q$ and the bound for $`T_1`$. In particular

~~~math
          T_1\ge P_1+\ln M_1-o(1),\qquad
          \ln[\mathbb Z[\alpha]:L]\le (Q-1)(T_1-P_1+o(1)).
~~~

For the latter statement, adjoin the modules $\alpha^i L$ in order through $Q-1$. Each step has index at most $`M_1`$ because the preceding sum contains $\alpha^{i-1}L$. This removes the small-rate assumption in the [earlier residue estimate (3)](the-residue-contribution-to-two-adjacent-rows.md#a-gap-of-almost-a-factor-of-two) for bounded $`T_1`$ in this window. A bounded ratio at a fixed stride is still possible under (1).

We also give [an exact finite minimum under a cap](#the-hyperbolic-minimum-under-a-cap) for the hyperbolic part of the prime window.

## The additive quotients

Fix a nontorsion algebraic unit $\theta$ with $H=\ln M(\theta)\le1/100$. Write $d=\deg\theta$, $L=\mathbb Z[\theta]$ and

~~~math
                A_m=\sum_{i=0}^{m-1}\{0,\theta^i\}.
~~~

For every finite-index additive subgroup $I\subset L$ let $q$ be the exponent of $L/I$, the least positive integer with $qL\subseteq I$. Uniformly in all $q=o(m)$, all such $I$ and all cosets,

~~~math
    \boxed{\displaystyle
      \frac{|A_m\cap(a+I)|}{|A_m|}
           =\frac1{[L:I]}
                 \left(1+O_\theta\left((q/m)^\delta\right)\right).}    \tag{2}
~~~

Here $\delta>0$ may depend on $\theta$. It suffices to prove (2) for $I=qL$ and sum over its cosets. When $\theta$ has no conjugate on the unit circle we prove the stronger relative error $`O_\theta(q^d\exp(-c_\theta m/\ln(2q)))`$. In particular the hyperbolic result gives uniformity for $`q\le\exp(c'_\theta\sqrt m)`$ with $`c'_\theta>0`$ sufficiently small.

### With a unit-circle conjugate

Let $b>0$ be the real dimension of the neutral embedding space. Use the [transverse cells](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#a-common-collection-of-transverse-boxes) at width $m$ with zero shift. The [central box](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#coordinates-and-the-central-box) holds since $`1/100<\tfrac12\ln(49/48)`$. We detail the change to the cell count needed for a variable quotient.

In real embedding coordinates, one plane per complex pair, keep the contracting and neutral coordinates unscaled and multiply each expanding coordinate by $(\sigma\theta)^{1-m}$. Denote this map by $`U_m`$ and put

~~~math
       v_m=\frac{e^{(m-1)H}}{\mathop{\mathrm{covol}}(L)},\qquad
       E=\left\{\sum_{i\ge0} e_i R^i\mathbf 1:e_i\in\{0,1\}\right\},
~~~

where $R$ acts by the reciprocal expanding conjugates. The volume of $E$ is positive. Choose $l=\lfloor\sqrt{qm}\rfloor$, so $l\le m/3$ eventually. The cited estimates (6)–(7) give the following facts.

* The transverse cells meeting the projection of $`U_m A_m`$ have total volume $`G+B_0\ll_\theta m^b`$ where $G$ is the good volume and $`B_0\ll_\theta m^b(l/m)^\eta`$ the bad volume for some $\eta>0$. Their side lengths are fixed positive multiples of $`|\sigma\theta|^{m-l}`$ on contracting coordinates and of $l$ on neutral ones.
* Every point of $`U_m L`$ over a good cell and with expanding coordinate in $`Y_k`$ is attained. Here $`k=\lfloor c_1 l\rfloor`$ for fixed $`0<c_1<1/32`$, and $`Y_k\subseteq E`$ is the union of the endpoint patches in [estimate (5)](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#approximating-the-expanding-endpoint). Eroding $`Y_k`$ or enlarging $E$ by a centered error box inside $`R^{k+h}D_0`$ gives volume at least or at most $`|E|+O_\theta(e^{-\tau k})`$, respectively, for a fixed ball $`D_0`$, a sufficiently large fixed $h$ and some $\tau>0$. All expanding endpoints belong to $E$.

Use a bounded fundamental cell of $L$ multiplied by $`q\theta^{m-\lfloor9l/10\rfloor}`$ before applying $`U_m`$. This gives a fundamental cell of $`U_m(qL)`$ since $\theta$ is a unit in $L$. The ratios of the transverse errors to the cell spacings are $`O_\theta(q e^{-c_\theta l})`$ on contracting coordinates and $`O_\theta(q/l)`$ on neutral ones. The expanding errors fit in $`R^{k+h}D_0`$ even doubled, since $\ln q=o(l)$ and $`\lfloor9l/10\rfloor-1-k-h`$ grows linearly in $l$.

Now carry out the [upper and lower cell counts](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#counting-cells-at-two-widths) on the translated lattice. The covolume is $`q^d/v_m`$. Enlarge each transverse cell and $E$ by the errors for an upper bound. For the lower bound use the good cells and erode them and $`Y_k`$ by twice the errors. Thus uniformly in $a$,

~~~math
      \frac{q^d}{v_m}|A_m\cap(a+qL)|
                =|E|G+O_\theta(B_0+m^b q/l).
~~~

Summing gives the same estimate for $`|A_m|/v_m`$. This is comparable to $m^b$ by the [ordinary count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums). Division proves (2) with $\delta=\min(1,\eta)/2$.

### Hyperbolic units and each fixed modulus

Write $\lambda=e^H$. We use the [finite automaton for hyperbolic units](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#a-periodic-limit-for-the-prefix-counts). In this paragraph the digit set may be any fixed finite $\mathcal D\subset F$ containing $0,1$, where $F=\mathbb Q(\theta)$. Write $`A_m(\mathcal D)=\sum_{i=0}^{m-1}\theta^i\mathcal D`$. We will prove

~~~math
         |A_m(\mathcal D)|=\lambda^m
                      \big(c_{\mathcal D}+O(e^{-\epsilon m})\big),
            \qquad c_{\mathcal D}>0,                                 \tag{3}
~~~

where $`c_{\mathcal D}`$ is an effectively computable algebraic number and the positive rate can depend on the unit and digits. We prove the assertion about residues only for the binary alphabet.

Clear a fixed denominator for $\mathcal D$ in $L$. Equality of two words read from high to low is recognized by the carry transitions $v\mapsto\theta v+a-b$ starting and ending at zero. On contracting embeddings all intermediate carries of an equal pair are bounded by geometric summation from the start, and on expanding embeddings by summing backwards from the end. They belong to a fixed lattice and hence to a finite computable set. Choosing one fixed order of digits, the lexicographically first words of each length and value are therefore a regular language, by testing for an earlier equal word and complementing. Every prefix of a first word is first. Take a deterministic automaton with the rejecting sink removed and only reachable states retained, so all remaining states accept.

We have $`|A_m(\mathcal D)|\asymp\lambda^m`$. The lower bound follows from the binary volume bound, the upper bound by packing in the fixed lattice with the geometric bounds at all embeddings. In the binary case adjoin the label in $L/qL$ to the state, updated by $g\mapsto\theta g+a$. In the general case use just the trivial label. The transition count matrix divided by $\lambda$ has bounded powers, since each state has a fixed access word and every continuation extends it to a first word. By Perron–Frobenius on the irreducible diagonal blocks its eigenvalues of modulus one are roots of unity, and they are semisimple by boundedness. Hence normalized counts at each terminal label, also with any fixed prefix, converge exponentially on congruence classes of the length modulo a fixed period $h$. Enlarge $h$ to include the order of $\theta$ modulo $qL$ when labels are used.

The endpoint measures

~~~math
       \lambda^{-m}\sum_{\substack{a\in A_m(\mathcal D)
                             \\ \mathrm{label}(a)=g}}
                 \delta_{\theta_+^{1-m}a_+}
~~~

therefore converge weakly along each such class. Here $+$ denotes expanding coordinates. Indeed fixing the high prefix through length $k$ confines the endpoint to a set of diameter tending to zero as $k$ increases. The limits have bounded densities $`f_j^g`$ for $j\bmod h$, supported on the expanding attractor $`E_{\mathcal D}=\sum_{i\ge0} R^i\mathcal D_+`$, with $R$ as above. For the density bound use the scaled lattice as before with no neutral coordinates. A fixed fundamental cell of the denominator lattice multiplied by $\theta^{\lfloor m/2\rfloor}$ before scaling has diameter tending to zero after scaling, the contracting coordinates are bounded and the covolume is comparable to $\lambda^{-m}$. Thus counting against continuous tests gives the bound.

Appending a new high digit $a$ gives, almost everywhere on $`E_{\mathcal D}`$,

~~~math
             f_{j+1}^{g+\theta^j a}(a_++Rz)\ge f_j^g(z),               \tag{4}
~~~

where the superscript is read as trivial if labels are omitted. Indeed the determinant $\lambda^{-1}$ cancels the change of normalization. The sum of the densities over all classes and labels is constant almost everywhere on the attractor by the [stationary endpoint argument](../2026-12-20/ordinary-overlaps-averaged-over-width.md#stationary-sequences-of-endpoint-measures). To recall why, every positive-measure superlevel set $U$ of this sum is carried into itself modulo null sets by all the digit maps. For $`W=E_{\mathcal D}\setminus U`$ and a fixed bounded ball $`D_0`$ containing $`E_{\mathcal D}-E_{\mathcal D}`$, take at each point of $W$ a prefix decomposition of length $k$. The corresponding cylinder image of $U$ misses $W$ up to a null set. Thus

~~~math
             |W||U|\le \int_{D_0}|W\setminus(W-R^k z)|\,dz\to0
~~~

by translation continuity. Consequently every inequality in (4) is an equality almost everywhere.

Each individual density is constant as well. Choose a maximal disjoint family of length-$`k`$ cylinders. Their number times $\lambda^{-k}$ is bounded below by a positive constant, since enlarging the cylinder body $`E_{\mathcal D}`$ to $`E_{\mathcal D}-E_{\mathcal D}+E_{\mathcal D}`$ covers the attractor. For a fixed vector $z$, the integral of $`|f_j^g(v+z)-f_j^g(v)|`$ over $`E_{\mathcal D}\cap(E_{\mathcal D}-z)`$, times this positive constant, is bounded by

~~~math
         \sum_{i,g'} \int |f_i^{g'}(v+R^k z)-f_i^{g'}(v)|\,dv .
~~~

This follows by iterating (4) on the disjoint cylinders, extending the densities by zero outside. The sum tends to zero by translation continuity. Integrate in $z$ to conclude constancy on the attractor. Digit zero in (4) makes the constants independent of $j$. In the binary case digit one then gives invariance under translation by all $\theta^j$ in the quotient, which generate it. Thus all labels are equally frequent in the limit, with exponential convergence of their normalized counts by the matrix estimate. This proves (2) for fixed $q$ and (3). The generating function of the counts in (3) is rational from the automaton, so $`c_{\mathcal D}`$ is its value after multiplication by $1-\lambda z$ and removal of the singularity at $z=1/\lambda$.

### Uniformity over characters for hyperbolic units

We now use only the binary automaton **without** residue states. For every nontrivial character $\chi$ of the additive lattice $L$ of finite order $q$ we claim

~~~math
         \left|\sum_{a\in A_m}\chi(a)\right|
                  \ll_\theta \lambda^m \exp(-c_\theta m/\ln(2q)).      \tag{5}
~~~

Call a strongly connected component of the automaton maximal if its spectral radius is $\lambda$. There is at least one by the word count. There is no directed path from one such component to a different one, since otherwise the powers of the normalized matrix would be unbounded. Indeed at the two ends of a connecting path one could add returning paths of all sufficiently large multiples of a common period, splitting the added length in a growing number of ways, with normalized counts bounded below by Perron–Frobenius.

Fix a maximal component of period $h$. At each vertex $v$ in it let $`D_v`$ be the additive subgroup of $L$ generated by differences of values of two paths inside the component of equal length with the same start and both ending at $v$. Each edge $v\to v'$ gives $`\theta D_v\subseteq D_{v'}`$.

**Full rank.** Put $`F_0=\mathbb Q(\theta^h)`$ and $`e=[F:F_0]`$. The rational span of $`D_v`$ is an $`F_0`$-space. Indeed it is stable under multiplication by $\theta^k$ for every return length $k$ and hence under its inverse by finite dimension. Return lengths have gcd $h$. Suppose the dimension over $`F_0`$ is $`a<e`$. Choose a basis of this span and extend it to an $`F_0`$-basis of $F$.

For all sufficiently large multiples $m$ of $h$ the returning paths at $v$ have $\gg\lambda^m$ distinct values. They are distinct since a fixed access path followed by any such path is a first word. Subtract one of the values from the rest. Each resulting difference $w$ lies in that span and satisfies $`|\sigma w|\ll_\theta\max(1,|\sigma\theta|)^m`$. Each of its $a$ coordinates over $`F_0`$ belongs to a fixed lattice in $`F_0`$ and at every embedding $\tau$ of $`F_0`$ is bounded by

~~~math
                  C\max(1,|\tau(\theta^h)|)^{m/h}.
~~~

Indeed each coordinate is a relative trace against a fixed dual basis element, and all extensions of $\tau$ give the same modulus for $\theta$. The coordinates have bounded denominators by finite generation of $L$. By packing, each coordinate takes at most $`O(\exp((m/h)\ln M(\theta^h)))=O(\lambda^{m/e})`$ values, using the power rule for height. This contradicts the returning path count since $`a<e`$. Thus $`D_v`$ has full rank. Along every edge we now have $`\theta D_v=D_{v'}`$ because the indices cannot increase along a path and the component is strongly connected. In particular $`\theta^h D_v=D_v`$. Vertices in the same cyclic class have the same subgroup, by taking a connecting path of length divisible by $h$.

**A phase separation in logarithmic time.** At each vertex choose a fixed finite generating set $`W_v`$ of $`D_v`$ from the path differences, with corresponding pairs of paths. If $\chi$ is nontrivial on $`D_v`$, there are $`w\in W_v`$ and $`0\le j\le C_\theta\ln(2q)`$ with

~~~math
                    |1-\chi(\theta^{jh}w)|\ge c_\theta.               \tag{6}
~~~

To see this, represent the restricted character in basis coordinates on the dual torus of $`D_v`$. Iteration by $\theta^h$ on the input induces a hyperbolic integral automorphism $U$ there. If the tests on $`W_v`$ stay sufficiently close to one, the iterates have representatives $`z_i`$ close enough to zero that $`z_{i+1}=U z_i`$ over the reals. This follows by writing the basis in the generators and then making the lifts small enough to exclude an integral jump. For an orbit segment of length $k$ the norm at its midpoint is $`O_\theta(e^{-c_\theta k})`$, using the contracting space from the start and the expanding one backwards from the end. But the representative is nonzero in $q^{-1}\mathbb Z^d$. Taking $k$ a sufficiently large multiple of $\ln(2q)$ proves (6).

**Cancellation on successive blocks.** Assume first that $q$ exceeds the indices of all the $`D_v`$ in every maximal component, so $\chi$ is nontrivial on each. This remains true after precomposition with any power of $\theta$. On the fixed component take a positive right Perron vector $b$. Give each edge $v\to v'$ probability $`b_{v'}/(\lambda b_v)`$. Path probabilities telescope.

Consider the matrix whose entries are sums of the probabilities of paths of length $k$ between the indicated vertices, weighted by $\chi$ evaluated at the path value. Its maximum absolute row sum is at most one. We claim it is at most $`1-c'_\theta`$ when $k$ is a sufficiently large multiple of $\ln(2q)$, rounded up to a multiple of $h$. To prove this for a starting vertex, take a vertex $v$ in its cyclic class. Use (6) and put the chosen pair of paths ending at $v$ just before a suffix of length $jh$. The two paths have the same length $l$ and a common start. The prefix length $k-jh-l$ can be made uniformly large and has the correct congruence modulo $h$ to reach that start. The unweighted probability of arriving there is bounded below by a positive constant by periodic Perron–Frobenius. For every such prefix and every continuation after the pair, the two paths give the same final vertex and have phases separated as in (6). They have equal probabilities and their conditional probabilities within the pair segment are bounded below since the chosen pairs are fixed. Grouping these contributions before taking absolute values proves the claim.

For concatenated paths the character on the earlier block is precomposed by the power of $\theta$ corresponding to the length remaining. Thus successive blocks still give the claimed contraction, by submultiplicativity of the maximum absolute row sum. A segment of length $l$ inside the component has unnormalized character sums bounded by $`O_\theta(\lambda^l e^{-c_\theta l/\ln(2q)})`$ between any fixed vertices, undoing the bounded Perron vector factors. On the subgraph outside all maximal components the unweighted count is $`O_\theta(\lambda^l e^{-c_\theta l})`$ by the smaller spectral radius. A path visits at most one maximal component, in a single segment. Summing over the outside prefix and suffix lengths therefore gives (5), decreasing its exponential constant if necessary.

For the remaining bounded orders there are only finitely many characters. The fixed-quotient result already proved gives (5) for them. Fourier inversion on $L/qL$ now gives the claimed relative error $`O_\theta(q^d e^{-c_\theta m/\ln(2q)})`$ for each coset. This completes (2).

## All short shifts in the prime window

The [one-collision lift (4)](two-adjacent-binary-rows-at-arbitrary-stride.md#when-a-collision-forces-a-common-number-field) applies since $`T_1<S`$ eventually and $`\ln(|B+B|/|B|)\le2T_1`$. It gives $\alpha,\theta$ as above, with $`d\le10T_1`$ and $mH\le S+O(1)$. Bounded degree and measure leave only finitely many possible algebraic units by the elementary coefficient bounds. The row lifts exactly. The [endpoint gain (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) applies since $`H<1/50`$ eventually, so $S\ge mH+\ln2-H$ and $`H<1/100`$. The ordinary count gives

~~~math
                         S=mH+b\ln m+O_\theta(1),                     \tag{7}
~~~

where $b$ counts neutral conjugates. Remove the units occurring only finitely often, so $H\ge1/200$. The counts of $`A_m+\alpha^j A_m`$ agree with the modular ones for $`|j|\le m/10`$, since the norm of a nonzero difference has log at most $`mH+|j|H/Q+d\ln(2m)<\ln p`$. Negative powers are integral since $\alpha$ is a unit.

We record the fixed-unit improvement to [the Gaussian estimate (6)](averaging-gaussian-scales-for-the-growth-of-every-dilate.md#the-number-field-estimate). Take any fixed $\theta$ as in (7) and use $X$ uniform on $`A_m`$. For $\beta\in F^\times$ write $h$ for the log height relative to $F$, equal to the log norm of the denominator ideal plus $`\sum_\sigma\ln^+|\sigma\beta|`$. If $h\le S/8$ then

~~~math
  \ln\frac{|A_m+\beta A_m|}{|A_m|}
       \ge \sum_\sigma\ln(1+|\sigma\beta|)
         +\mathsf H(X\bmod\beta^{-1}L)-O_\theta((h+d)/m).             \tag{8}
~~~

Here $\mathsf H$ denotes Shannon entropy. To verify the change of error, choose embedding radii $`U_\sigma`$ bounding $`A_m`$, given by $m$ on the neutral coordinates and $`C_\theta\max(1,|\sigma\theta|)^m`$ elsewhere by geometric summation. Then $`\sum_\sigma\ln U_\sigma=S+O_\theta(1)`$ by (7). Use

~~~math
             J=\left\lfloor\frac{S}{4(h+d)}\right\rfloor,
                       \qquad T_{\rm Gauss}=\exp(S/(4d)).
~~~

In [the lattice choice and entropy bounds](averaging-gaussian-scales-for-the-growth-of-every-dilate.md#the-lattices-and-the-entropy-range) replace every input radius $`mB_\sigma`$ by $`U_\sigma`$, including in the numerator of the bound on $w$. The logarithm of the product of the proposed radii for $w$ minus the log covolume of the required ideal is now

~~~math
          S-Jh-d\ln T_{\rm Gauss}+O_\theta(1)\ge S/2+O_\theta(1),
~~~

so Minkowski applies for large $m$. The entropy upper bound becomes $`\sum_\sigma\ln U_\sigma+O_\theta(1)=S+O_\theta(1)`$ by the same variance estimates. The lower bound after periodization is unchanged. Thus the common entropy deficit and the integrated cost in (7)–(8) of that argument are $`O_\theta(1)`$. The remaining coupling and label bounds give (8) since $`1/J+1/\ln T_{\rm Gauss}\ll(h+d)/S`$.

Take $\beta=\alpha^j$, so $`h=|j|H/Q\le S/8`$. The quotient of $L$ by $`L\cap\alpha^{-j}L`$ has order $`M_j`$ and exponent bounded by $`[\mathbb Z[\alpha]:L]`$ for **every** $j$, by multiplication by $\alpha^j$ modulo $L$. Equation (2) gives $`\mathsf H(X\bmod\alpha^{-j}L)=\ln M_j+O_\theta(m^{-\delta})`$ uniformly in $j$ for each fixed pair. This proves (1).

## The hyperbolic minimum under a cap

For each fixed hyperbolic $\theta$ as above and any fixed finite list of dilates $`\beta_1,\ldots,\beta_l\in F`$ take the digit set
$`\mathcal D=\{0,1\}+\sum_{i=1}^l\{0,\beta_i\}`$.
Equation (3) gives an algebraic limit with exponential convergence,

~~~math
     \lim_{m\to\infty}
         \frac{|A_m+\beta_1A_m+\cdots+\beta_lA_m|}{|A_m|}
                 =\frac{c_{\mathcal D}}{c_{\{0,1\}}}.                 \tag{9}
~~~

For a precise extremum in the prime window, fix $Q$ and a rational cap $`R_0>1`$. Use $m/200\le S\le m/100$ and optionally restrict the order of $x$ further to be at most $(p-1)/2$. Among inputs with $`e^{T_1}\le R_0`$, the common lift for all sufficiently large $m$ is unique up to conjugacy. Indeed the lift bounds give a finite list, and two different minimal polynomials having a common root modulo $p$ would force $p$ to divide their fixed nonzero resultant. Keep only the inputs whose lift is hyperbolic. Let $`C_m`$ be the minimum of $`e^{T_1}`$ over them together with the cap itself.

Form a finite list $\mathcal U$ of **all** hyperbolic nontorsion algebraic units $\alpha$ with

~~~math
   \deg\alpha\le\lceil 10\ln R_0\rceil,\qquad
   \mathbb Q(\alpha^Q)=\mathbb Q(\alpha),\qquad
               1/200\le Q\ln M(\alpha)<1/100.
~~~

Then

~~~math
       \boxed{\displaystyle
       \lim_{m\to\infty} C_m=
          \min\left(\{R_0\}\cup
            \left\{\frac{c_{\{0,1\}+\{0,\alpha\}}}{c_{\{0,1\}}}
                    :\alpha\in\mathcal U\right\}\right),}             \tag{10}
~~~

with the constants in each ratio computed at $\theta=\alpha^Q$. The convergence is exponential at fixed $`Q,R_0`$. A harmless larger integer degree cutoff such as $`10\lceil R_0\rceil`$ gives the same result. For a finite calculation the coefficient bounds permit enumeration through that degree. Comparisons with the measure endpoints terminate since $M(\alpha)$ is algebraic and exponentials of nonzero rational numbers are transcendental.

Indeed all the qualifying inputs lift into this list eventually, giving the lower bound by (9). Conversely every fixed member gives reductions of $\alpha$ in the indicated order interval at some prime of the required bit length for every sufficiently large $m$, by the [prime ideal count with a square root adjoined](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) since $`2\ln M(\alpha)<1`$. The row and paired partitions survive by the norm bound above. The rate belongs to the window eventually by (7) and the endpoint gain. Each ratio with limit strictly below the cap therefore gives the upper bound at its limit with the stated exponential error. For a minimum at the cap the upper bound holds by definition.

Formula (10) concerns the hyperbolic part alone. In the presence of neutral conjugates, (2) and (8) still give the order contribution without an assumption on a limiting shape.
