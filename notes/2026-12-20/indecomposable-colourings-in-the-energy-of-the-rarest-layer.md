# Indecomposable colourings in the energy of the rarest layer

At an odd prime $p$, take $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$. Use the [rarest even size](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality) $l$ and put

~~~math
           K=2l,\qquad c=(\ln2)/2,\qquad m=\lfloor cn\rfloor .
~~~

We isolate a family of indecomposable relations needed to produce the large additive energy. The test counts colourings once, without multiplicities from signings.

## The finite test

Colour a nonempty subset of $[0,m)$ by pairs of bits $(a_i,b_i)$. Call it admissible if there are signs $\sigma_i,\tau_i$ satisfying the following four equations in the prime cycle,

~~~math
         \sum_{i:a_i=j}\sigma_i x^i
               =\sum_{i:b_i=j}\tau_i x^i=0
                                \qquad (j=0,1).
~~~

Allow empty lines and impose no conditions on line sizes or sign balances. Call the colouring **indecomposable** if the sites cannot be partitioned into two nonempty admissible sets with the inherited colours. The two parts may use completely fresh signs.

For $\eta>0$ count only indecomposable colourings for which **every** choice of witnessing signs has the following property. Each of the sixteen patterns $(a_i,b_i,\sigma_i,\tau_i)$ occurs at a fraction of the sites within $\eta$ of $1/16$. Let $A_s(\eta)$ count such colourings on $s$ sites up to translation, represented with minimum exponent zero.

**Theorem.** Uniform exponential growth is equivalent to the following finite inequality with some fixed $\eta>0$, $\rho>0$ and integer $s_0\ge2$. At every sufficiently large eligible input with $l<\rho n$ require

~~~math
         \boxed{\displaystyle
           (8l)^{s-1} A_s(\eta)\le (15n)^{s-1}
                         \qquad(s_0\le s\le 2l).}                    \tag{1}
~~~

More precisely, on the long prime reductions forced by failure of growth there are sizes $s\to\infty$, $s\le K$ and tolerances $\eta\to0$ with

~~~math
         \boxed{\displaystyle
           A_s(\eta)^{1/(s-1)}
                     \ge (2e\ln 2-o(1))\frac n{2l}.}                 \tag{2}
~~~

The constant $2e\ln 2=3.7683\ldots$ exceeds $15/4$. The latter already satisfies $(15/4)^2/4>7/2$, the base in the [energy test](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality). The upper estimate (1) remains open.

## Almost every site lies in pieces passing the test

Assume growth fails. Use the [long prime sequence for many splits](the-exact-cost-of-many-pairs-with-the-same-union.md#the-threshold-and-the-rate), with lifting unit $\beta$, degree $d$, log measure $H\to0$ and $K\sim nH$. We have $d\ln(6n)=o(K)$ and all binary equalities lift. In particular arbitrary signed zero sums on distinct sites lift, with no balance requirement.

Let $\mathcal Q$ consist of the colourings of $K$ sites in $[0,m)$ where each line has size $l$ and admits a signing with equal numbers of each sign and sum zero. This is the disjoint part of the energy count on this prefix. By the [endpoint estimate (3)](the-exact-cost-of-many-pairs-with-the-same-union.md#lower-bound-from-the-moments-just-above-one), the mean number of successful ordered splits of a uniform $K$-set in the prefix is $2^K\exp(o(K))$. Square and use Cauchy–Schwarz for the two splits. Thus

~~~math
             |\mathcal Q|=\binom mK 4^K\exp(o(K)).                  \tag{3}
~~~

Partition a colouring in $\mathcal Q$ into indecomposable admissible pieces, which is always possible by recursion. For each fixed $\eta,\epsilon>0$, except on a fraction $\exp(-\Omega_{\eta,\epsilon}(K))$ of $\mathcal Q$, **every** such partition has fewer than $\epsilon K$ sites in pieces failing the sixteen-pattern test.

To see what must be proved, suppose a fraction $\exp(-o(K))$ violates this along a subsequence. For each offending colouring choose a violating partition. Give each failing piece a label naming one pattern and specifying an excess or a deficit greater than $\eta$ on that piece for some witness. Choose that witness. Use a single further label for the other pieces, taking any witness there. The label set is fixed. Each individual label has four zero sums because we can add all its pieces. Replace the pattern by the bijectively equivalent vector

~~~math
            v_i=(\sigma_i,(-1)^{a_i}\sigma_i,
                         \tau_i,(-1)^{b_i}\tau_i)\in\{-1,1\}^4 .
~~~

For every label $j$ the vector sum of $v_i\beta^i$ over its sites is zero. The following argument shows that, within every label of positive limiting mass, the pattern distribution must be uniform. This contradicts the chosen excesses and deficits since the failing labels together have mass at least $\epsilon$.

## The entropy argument with separate labels

Use a uniform offending colouring and order its sites uniformly. The word $W$ records the index, label and vector. Its projection $U$ onto indices alone satisfies

~~~math
     \mathsf H(W)\ge K\ln(4m)-o(K),\qquad
     \mathsf H(U)\ge K\ln m-o(K).                                  \tag{4}
~~~

Indeed the word determines the underlying colouring, $\ln((m)_K)=K\ln m-o(K)$ and at most $4^K$ colourings have the same sites. Here $(m)_K=m(m-1)\cdots(m-K+1)$.

Take a prefix $A$ of length $b$ and a following block $B$ of length $q$ by the [exchangeable block argument](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings). For each sufficiently small fixed $\kappa>0$ take $b/q\le\kappa$, $b+q\le K/2$, $q/K$ bounded below at these parameters, and $h_b-h_{b+q}\le\kappa$ for the successive conditional letter entropies $h_i$. The bounded variation needed there follows from (4) and the fixed alphabet at each index. Write $P$ for the next-letter law given $A$, $p_i$ for its position marginal and $P_i$ for its conditional law of label and vector at $i$. At zero-mass positions choose $P_i$ arbitrarily. Then

~~~math
      \mathbb E D(p\Vert\mathrm{Unif}([0,m)))\le O(\kappa)+o(1).
~~~

Indeed the index block has entropy at least $q\ln m-o(K)$ given the earlier indices by (4). Revealing the other prefix data costs $O(b)$. Bound the resulting block entropy by $`q\,\mathbb E\mathsf H(p)`$. Thus in the limit as the tolerances decrease we may replace averages of bounded quantities under $p$ by uniform site averages.

Give each label its own four coordinates. Let $S(B)$ be the sum of the corresponding vector readings on the block. This sum is determined also by the prefix and the suffix after the block. As in the preceding exchangeable block argument, subtract its conditional entropy from the sum of the block and suffix entropy bounds. Using (4) gives

~~~math
     \ln4\le \mathbb E\frac1m\sum_{i\lt m}\mathsf H(P_i)
                    -\frac{\mathsf H(S(B)\mid A)}K+o(1).              \tag{5}
~~~

Here and below the errors can be made arbitrarily small by the parameter choices described below. The prefix term after subtracting $\ln m$ per letter is $O(b)$.

### Four levels in the cube

Identify a vector up to sign by taking its first coordinate positive, giving a vertex of the three-dimensional cube. For site $i$ and label $j$ let $D_{ij}$ be the set of directions of unconditional letter mass under $P$ at least $a/m$ at that site and label, combining the two orientations. Here $a>0$ is a small fixed cutoff. For a subset $D$ of this cube define $r(D)$ as follows.

Take a uniformly random nested vertex, edge and face of the cube. Use four layers consisting of the vertex, the other endpoint of the edge, the rest of the face and the remaining four vertices. Let $r(D)$ be the expected number of layers meeting $D$. Then

~~~math
           \mathsf H(S(B)\mid A)\ge
                      H\,\mathbb E\sum_{i,j} r(D_{ij})-o(K).         \tag{6}
~~~

For a fixed nested choice take one active letter per nonempty layer at each site and label, choosing the heavier orientation. Its mass is at least $a/(2m)$. Apply the [independent probe comparison (4)–(10)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) to the full letters, as in the [three-direction argument (7)](the-real-moments-between-one-and-three-signings.md#what-each-active-direction-contributes). The dummy-slot sum has entropy $O(K)$ by the same embedding bound, since the number of coordinates is fixed. Thus the block entropy dominates the entropy of the independent probes conditional on their counts, up to an arbitrarily small multiple of $K$.

For clarity, the spans of the successive nested sets of directions have dimensions $1,2,3,4$. Modulo the preceding span the vectors of each new layer project to the same nonzero vector up to sign. Indeed a face fixes one sign coordinate relative to the first, and passing out of it changes that difference by two. Inside the face the same reasoning applies to the edge and then to the vertex. Project first onto the last quotient. For the remaining entropy condition on all its probe coins, leaving the earlier independent layers. Continue down the flag. The [flagged sparse entropy theorem](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) charges $H$ per chosen site to within an arbitrarily small relative error on each layer. Different labels use separate coordinates. Averaging the finite list of flags proves (6).

In (5)–(6) first choose $a$ small, then the flagged theorem error small, then $\kappa$ small relative to its constant and $a$, and finally the probe intensity small relative to the resulting lower bound for $q/K$. This is the order in the independent probe comparison. Its subsequence extraction suffices by starting on the alleged violating subsequence. All errors can thus tend to zero by diagonalization.

### Equality forces one label and uniform patterns

Write $s=|D|$. The four layers give

~~~math
  r(D)=\frac{s}{4}
      +\Pr(D\text{ meets a uniform edge})
      +\Pr(D\text{ meets a uniform face}).
~~~

The second term uses the opposite edge in the chosen face, which is uniform by symmetry. For $s\le4$ the edge probability is at least $s/4-\lfloor s^2/4\rfloor/12$, since the cube is bipartite with twelve edges. The face probability is at least $s/8$. For $s\ge5$ the edge probability is at least $1-\lfloor(8-s)^2/4\rfloor/12$ and every face is met. Consequently

~~~math
     r(D)\ge s/2+1/8\quad(1\le s\le4),\qquad
     r(D)\ge s/2+1/4\quad(5\le s\le7),\qquad r(\text{cube})=4.
~~~

Put $S_i=\sum_j |D_{ij}|$, $R_i=\sum_j r(D_{ij})$. Whenever $S_i>0$,

~~~math
                 \ln(2S_i)-cR_i\le\ln4,                             \tag{7}
~~~

with equality only for one active label using the full cube. Indeed for $1\le S_i\le3$ or $S_i\ge9$ use $R_i\ge S_i/2$ directly. At four and eight strictness follows from any nonempty proper cube. At five, six and seven, $R_i\ge S_i/2+1/4$ gives strictness.

The total $P$-mass in inactive directions is $O(a)$. By the position estimate the expected uniform-site mean of the missed conditional masses is $O(a)+o(1)$ in the successive limits. Hence sites with $S_i=0$ have negligible weight and replacing $P_i$ elsewhere by its restriction to the active directions, normalized, costs $o(1)$ in average entropy and total variation by continuity on a fixed finite alphabet. Its entropy is at most $\ln(2S_i)$, with deficit equal to divergence from the uniform law on the active labels and oriented vectors.

Since $mH/K\to c$, (5)–(7) force equality in (7) outside a negligible fraction of sites in mean and vanishing mean entropy deficit there. Indeed there are only finitely many configurations in (7). By Pinsker, the expected joint law of the next label and vector is therefore within $o(1)$ in total variation of its own label marginal times uniform measure on sixteen patterns. Exchangeability makes this the average empirical law. Each failing label contributes at least $\eta$ times its mass to the absolute discrepancy at its named pattern, all with the same sign within the label. This contradicts the failing mass bound and proves the partition assertion.

## Counting the indecomposable pieces

Fix $\eta>0$. By the partition assertion at least half of (3) can be covered by disjoint pieces passing the test except for $o(K)$ positions, using a sufficiently slow diagonal choice of the uncovered fraction. Write $N_s$ for the count of such pieces before identifying translates, so $N_s\le mA_s(\eta)$. For fixed $z/H>0$ count by unions of disjoint pieces and colour the remaining positions freely. This gives

~~~math
   \tfrac12 |\mathcal Q|z^K
        \le \exp\left(\sum_{2\le s\le K}N_s z^s\right)
                           \sum_{j\le o(K)}\binom mj(4z)^j .
~~~

Each subcollection determines at most one union with inherited colours. There is no admissible singleton. The last sum has log $o(K)$ since $mz=O(K)$. From (3), for each fixed $u>0$ we have

~~~math
       \boxed{\displaystyle
         \sum_{2\le s\le K}N_s(uH)^s
                         \ge K\ln(2e\ln 2\cdot u)-o(K).}            \tag{8}
~~~

For every fixed $s$ we have $A_s(\eta)=O_s(1)$ uniformly. In fact decompose each of the four signed line equations into primitive signed returns, meaning no proper vanishing subsum with the inherited signs. The hypergraph of these returns is connected, since a separation would partition the colouring into admissible pieces. Each vertex belongs to only $O_s(1)$ possible primitive returns of size at most $s$ by the [fixed-site unit-equation bound](from-weighted-returns-to-the-full-expansion-on-a-random-set.md#counting-the-intermediate-sizes-by-stopping-the-merges). Starting at zero and adjoining intersecting returns thus gives $O_s(1)$ shapes. There are at most $4^s$ colourings per shape.

Take any $D<2e\ln2$ positive and choose $u$ strictly between $1/(2e\ln2)$ and $1/D$. If $A_s(\eta)\le(D/H)^{s-1}$ for all $s_0\le s\le K$, then the right side of

~~~math
        \frac1K\sum_s N_s(uH)^s
             \le \frac{muH}{K}\sum_s A_s(\eta)(uH)^{s-1}
~~~

tends to zero by the fixed-size bounds and the summable majorant $(Du)^{s-1}$ above the cutoff. This contradicts (8). Let $D$ tend to $2e\ln2$, $s_0$ tend to infinity and $\eta$ tend to zero sufficiently slowly to get (2). Since $H\sim2l/n$, this rules out (1) under failure of growth. Conversely growth forces $l\gg n$ by the [rarest-size criterion](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings), so some $\rho$ works.

The argument excludes an explanation of the large energy by disjoint pieces with biased sign or colour frequencies. Bounding the remaining indecomposable colourings is open.
