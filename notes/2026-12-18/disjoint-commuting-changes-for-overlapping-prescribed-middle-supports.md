# Disjoint commuting changes for overlapping prescribed middle supports

A prescribed change in the [two-interval matching test](matching-one-prescribed-change-across-two-empty-intervals.md) can be strengthened to **whole boxes of word triples**. A different pair of outside subwords implements each elementary change. The subwords are disjoint between changes. Every combination of changes works, even with the label of the full outside representation count required to stay exactly the same.

## What failure would force

Use the [finite test](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test) with $m=k^2$, $N=k\lceil\log_2 k\rceil^2$, $g=k$ and a prime of bit length $m$. The order of $x$ is at least $m$ and the middle binary sums are distinct. Use the three intervals

~~~math
              [-N-g,-g),\qquad [0,k),\qquad [k+g,k+g+N).
~~~

All three words have independent fair bits and each site $j$ has value $x^j$. Write $A,C,B$ for their respective readings. Include in the labels the two values $\lfloor\log_2 a(A)\rfloor,\lfloor\log_2 b(B)\rfloor$, where $a,b$ count the outside representations. We may include arbitrary additional labels on the triple, with $\exp(o(k))$ possible label vectors in total.

**Theorem.** Suppose uniform exponential growth fails. On one sequence of admitted triples $(k,p,x)$ the following holds. Fix a positive integer $q$, constants $\lambda>0$, $0<\rho<1/8$, and any label budget with log size $o(k)$. Independently color every outside site uniformly from $1,\ldots,q$. Except with probability $\exp(-\Omega_{q,\lambda,\rho}(k/\ln^2 k))$ the coloring works for **every** choice of disjoint middle sets $I_1,\ldots,I_q$ of sizes at least $\lambda k$, every choice of the allowed labels, and every prescribed permutation $\pi_j$ of the binary words on each $I_j$.

For each such choice we may pack disjoint $2^q$-vertex boxes covering all but a fraction $\exp(-\Omega_{q,\lambda,\rho}(k/\ln^2 k))$ of the word triples. In one box do the following for each $j$.

* Take two local triples consisting of the two outside subwords of color $j$ and the bits on $I_j$. Denote the local readings by $(A_j^b,C_j^b,B_j^b)$ for $b=0,1$.
* The two local middle words $v_j^0,v_j^1$ are distinct and $v_j^1$ is within Hamming distance $\rho |I_j|$ of $\pi_j(v_j^0)$. The local readings satisfy

~~~math
        A_j^1-A_j^0=B_j^1-B_j^0=C_j^0-C_j^1\ne0 .                    \tag{1}
~~~

Combine these local choices in **all** $2^q$ ways and keep the unused middle sites fixed. The labels are constant throughout this box. In particular $A+C$ and $B+C$ stay unchanged. The same two local triples are used on every parallel edge in one direction. No whole triple is reused in another box. For permutations other than complementation the approximation is in the indicated direction from zero to one.

If desired, for fixed $q$ include the representation count labels on every union of outside colors, using the count tables of the corresponding subwords. Even exact labels on $o(k)$ specified individual bits are allowed.

### One common set of erasures

For complementation, each local change is a fixed bit toggle on its own sites, so the changes commute as operations on words. The middle erasures within a box are fixed at **all** its vertices. At a vertex let $E$ be the set of unused or untoggled middle positions. A union of color moves adds the prescribed signed sum on the corresponding union of middle sets minus $E$ to each outside word. The signs at the starting vertex are $2v_i-1$. The local displacements are dissociated, since their nonempty signed combinations use disjoint middle sets and the middle block has distinct binary sums.

In particular fix any finite number $l$ of prescribed, possibly overlapping, middle supports. Under failure almost every word triple admits simultaneous compatible changes on all of them, with the same $E$ satisfying $|E|\le\rho k$. In fact this works on their whole Boolean algebra of unions, intersections and complements. To see this, partition the middle sites into at most $2^l$ cells by membership in the supports. Omit cells of size less than $\rho k/(2\cdot2^l)$ and apply the theorem to the remaining cells with error $\rho/2$. A move on a union with more than $\rho k$ sites is nonzero. The color for each surviving cell has its own outside coordinates.

An obstruction to these boxes would prove uniform growth. Conversely under uniform growth even boxes with prescribed complementation for a partition of the entire middle interval cannot cover more than $\exp(-\Omega(k/\ln^2 k))$ of the triples for sufficiently small fixed $\rho$, uniformly in the number or choice of colors. Indeed from any vertex move to the diagonally opposite vertex using complementation as the prescribed permutations. This gives a successful full-support change in the [prescribed support upper bound (7)](the-overlap-of-two-translated-binary-count-tables.md#a-prescribed-support-without-any-averaging-over-masks). We give a more selective upper bound below.

## An elementary box estimate on a product of cubes

Here is the needed fact for arbitrary dense, possibly irregular subsets of a product. There are $q$ coordinates. In coordinate $j$ first take a uniform binary word $v$ on $s_j$ bits, then a random auxiliary value from any distribution depending on $v$. The resulting local point has law $\sigma_j$. Write $\sigma=\prod_j\sigma_j$, $`s_*=\min_j s_j`$, and set

~~~math
       b=\lceil 2/\rho^2\rceil,\qquad D=(2b)^q .
~~~

Suppose a set of local tuples of $\sigma$-measure $\delta$ contains no Cartesian box with the distinctness and permutation conditions of the theorem. Then

~~~math
             \delta\le (2q\exp(-\rho^2 s_*/2))^{1/D}.                 \tag{2}
~~~

All corner constraints involving the auxiliary values are enforced by belonging to the set. In particular all choices on parallel edges have to agree.

To prove it, use a pair of uniform bits $X,Y$ with disagreement probability $\rho/2$ and symmetric joint law. For nonnegative functions $f,h$,

~~~math
     \mathbb E f(X)h(Y)\ge
         (\mathbb E f(X)^{1/b})^b(\mathbb E h(Y)^{1/b})^b .           \tag{3}
~~~

Draw two independent lists of $b$ independent fair bits. Match them by a permutation minimizing disagreements, then take a uniform matched pair. The mean disagreement probability is the expected absolute difference of two binomial counts divided by $b$, at most $1/\sqrt{2b}\le\rho/2$. Mixing this matching rule with a uniform random permutation gives exactly the desired probability. Both marginals are fair, so this specifies the joint law. For any realized lists and matching, the arithmetic mean of the $b$ values $f(X_i)h(Y_{\pi(i)})$ is at least their geometric mean. The latter mean is independent of the permutation and its expectation is the right side of (3).

The inequality tensorizes over independent bit pairs. Condition first on the other coordinates, apply (3) to one bit, and apply the remaining inequality to the two conditional power means. It follows for a pair of cube words related by independent bit flips of probability $\rho/2$. It holds also if the first word is permuted by the prescribed cube permutation before the flips, by changing variables on that word.

In each coordinate take this pair of words and generate their auxiliary values conditionally independently. A local set of measure $\alpha$ then contains both points with probability at least $\alpha^{2b}$. Indeed use the conditional probability of membership given a word as the function on each side of (3), and use $u^{1/b}\ge u$ for $0\le u\le1$.

Use independent pairs between coordinates. The probability that **all** corners lie in the given set is at least $\delta^D$. For induction condition on the first $q-1$ pairs and intersect the sections at all their corners. The last pair hits this intersection twice with probability at least its measure to the power $2b$. By Jensen it suffices to average that measure. For each fixed last point apply induction to its section of the original set, then apply Jensen again. This proves the claim, starting with the local estimate.

In coordinate $j$ the chance of more than $\rho s_j$ errors is at most $\exp(-\rho^2s_j/2)$ by the binomial tail. The chance the two words are identical is at most $(1-\rho/2)^{s_j}$ regardless of the permutation. A union bound proves (2).

## The entropy cost of the colors

Let $h_r$ be the Shannon entropy in nats of an ordinary fair binary sum at $r$ consecutive sites. Use the sequence supplied by the [matching proof](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) under failure, with

~~~math
                         h_N/N=o(1).                                  \tag{4}
~~~

For any deterministic coloring consider the local observations and their vector

~~~math
          T_j=(A_j+C_j,B_j+C_j),\qquad T=(T_1,\ldots,T_q).
~~~

All local triples are independent before conditioning. Put $\mathbf A=(A_j)_j$, $\mathbf B=(B_j)_j$, and

~~~math
                    U=\mathsf H(T)-\mathsf H(\mathbf A)
                                      -\mathsf H(\mathbf B).
~~~

This is the information in $T$ about all active middle words together. We claim that a random coloring satisfies, simultaneously for all disjoint middle sets and each given $t>0$,

~~~math
   U\le 2q^2(k+g)\frac{h_N}{N}+t
       \qquad\text{except with probability }
                    \le \exp(-t^2/(4N(\ln2)^2)).                     \tag{5}
~~~

The simultaneity here concerns the middle sets at a given $t$.

For the proof let $f(S)$ be the entropy of the sum of independent bits on any sites $S$. Its marginal gain from a site is the mutual information of that bit with the new sum, and decreases as other sites are added by data processing. Thus $f$ is monotone and submodular, with single-site gains at most $\ln2$. Let $J_j$ be the left sites of color $j$ and $I$ the full middle. The contribution from the left observation at color $j$ to an upper bound for $U$ is at most

~~~math
                     f(J_j\cup I)-f(J_j).
~~~

Indeed bound the entropy of $T_j$ by the sum of the marginal entropies and enlarge its middle from $I_j$ to $I$. Use the corresponding difference for each color on the right. Denote the sum of these $2q$ upper bounds by $`U_*`$.

For an independent middle mask $I'$ of density $1/q$, the expected gain from $I'$ for each fixed $J_j$ is at least $1/q$ times the displayed difference. Add sites in order and use the larger marginal gains when some predecessors are absent. Write $h_r(w)$ for the expected entropy on a Bernoulli mask of density $w$ in an interval of length $r$. The random color class $J_j$ itself has density $1/q$ independently at all sites. Filling the gap with bits at that density now gives

~~~math
  \mathbb E[f(J_j\cup I)-f(J_j)]
     \le q\big(h_{N+g+k}(1/q)-h_N(1/q)\big)
     \le q(k+g)h_N/N .
~~~

In the last step the increments of $h_r(w)$ decrease by the same marginal comparison and translation, and $h_N(w)\le h_N$. Recoloring one site affects at most two of the differences in $`U_*`$ and changes each by at most $\ln2$. Bounded differences on $2N$ colors proves (5).

## Packing whole boxes

Fix a coloring and the disjoint middle sets. Work first with only the active middle bits. The unused ones can be fixed arbitrarily and then averaged over, since they do not enter $T$. Write $s=\sum_j |I_j|$, $M=2N+k$, and $J_0$ for the number of possible label vectors. For $0<t\le k$ we show that the uncovered fraction can be bounded by

~~~math
     6e^{-c_0 t^2/M}
       +J_0\exp(U+3t)
                (2q\exp(-\rho^2s_*/2))^{1/D}.                        \tag{6}
~~~

Here $`s_*=\min_j|I_j|`$ and $c_0>0$ is absolute.

For a random variable $Z$ write $j_Z(z)=-\ln\Pr(Z=z)$. Restrict to good triples for which $j_T(T)\le\mathsf H(T)+t$ and the two informations $j_{\mathbf A}(\mathbf A),j_{\mathbf B}(\mathbf B)$ are each at least their respective entropies minus $t$. Each variable is a sum of independent fair bits times fixed elements of a product group. By the [binary information tail estimate](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) the bad fraction is at most the first term of (6).

Given $T=z$, the probability of a specified middle vector $w$ is zero if infeasible, and otherwise equals

~~~math
            2^{-s}\exp(j_T(z)-j_{\mathbf A}(\mathbf A)
                                      -j_{\mathbf B}(\mathbf B)),
~~~

where the outside readings are determined by $z,w$. On good triples this is at most $2^{-s}\exp(U+3t)$. Given $z,w$, the outside subwords are independent between colors, uniform within the required readings. Consequently on every subset of good triples at $z$ the actual conditional probability is at most $\exp(U+3t)$ times its product measure $\sigma$ of the form in (2). In that product law take each local middle word uniformly and then its two outside subwords with the just described conditional law. For an infeasible local word use a dummy point, excluded from all good sets.

At each $z$ and each label take a maximal packing of disjoint whole boxes of good triples satisfying the permutation conditions. The remaining good set at that label cannot contain another such box, so (2) applies. The local points in the product include the **actual outside words**, ensuring that a Cartesian box gives parallel edges with the same word changes. Multiply by the density bound, sum over labels, average over $z$ and add the bad fraction. This proves (6).

Take $t$ a sufficiently small positive constant times $k$, depending only on $q,\rho,\lambda$. Apply (5) with this $t$. By (4), $`s_*\ge\lambda k`$ and $\ln J_0=o(k)$, the second term in (6) is exponentially small in $k$ for all sufficiently large $k$. This proves the theorem. For every fixed $q$ all error bounds are uniform over the middle sets and the permutations. A diagonal choice therefore also allows the number of middle cells to tend to infinity sufficiently slowly, with sizes differing by at most one.

## A coloring gives larger Gaussian costs at selected positions

There is also a finite upper bound using the disjoint outside changes. Include the labels of the representation counts for each individual color on the left. Fix $q$ and take $k\ge6q$. For **any** outside coloring we can partition the full middle into $q$ sets of sizes at least $k/(3q)$ such that the covered fraction for complementation is at most

~~~math
  \boxed{\displaystyle
     2^{q/2}\left(\sum_{l\le\rho k}\binom kl\right)
         \exp\left(-\frac{k(1/2-\rho)}4
                      \min\{1,q(e^{2H}-1)\}\right).}                 \tag{7}
~~~

Here $H$ is the log Mahler measure of the unit preserving the binary partition on the left through the middle in the [Gaussian overlap calculation](the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle). If that partition is injective already, the covered fraction is zero. The multiplier $q$ in (7) arises by assigning each successive position to a color with a large prediction cost.

Shift the left block to start at zero. Write $v_i$ for the column of power-basis coordinates of the lifted power at index $i$ and put $G_j=\sum_{i<j}v_i v_i^{\mathsf T}$ over nonnegative indices. Distribute the first $\lfloor k/2\rfloor$ middle sites evenly between the colors. At each remaining middle site $j$, let $G_{j,c}$ sum the outer products of earlier columns assigned to color $c$, including the outside sites of that color but excluding the gap. Thus $\sum_cG_{j,c}\preceq G_j$. For any $\varepsilon>0$ put $z=(G_j+\varepsilon I)^{-1}v_j$. Some $c$ satisfies

~~~math
        z^{\mathsf T}(G_{j,c}+(\varepsilon/q)I)z
               \le z^{\mathsf T}(G_j+\varepsilon I)z/q.
~~~

By Cauchy–Schwarz for this positive form that color has

~~~math
       v_j^{\mathsf T}(G_{j,c}+(\varepsilon/q)I)^{-1}v_j
                \ge q\,v_j^{\mathsf T}(G_j+\varepsilon I)^{-1}v_j.
~~~

Assign $j$ to such a color and continue. At fixed $k$ pass to a sequence $\varepsilon\downarrow0$ with the same assignments. The right side in the limit is at least $q(e^{2H}-1)$ by the [monic prediction bound](the-overlap-of-two-translated-binary-count-tables.md#the-prefix-prediction-costs).

Now fix the set of erased middle sites. At each color, the required label preservation costs probability at most $\sqrt2$ times the affinity of that color's left sum with its specified translate by the unerased signed middle terms of the same color. This follows by summing over starting values at which the translated probability is at least half the original one. The labels and translations transfer to the lifted unit because the comparisons all use disjoint subsets of one common interval.

The left subwords and the middle signs are independent across colors at a uniform starting triple. For each color apply the [one-position Gaussian inequalities (4) and (5)](the-overlap-of-two-translated-binary-count-tables.md#a-gaussian-estimate-for-each-new-signed-position) in increasing order. Start with its left matrix plus $(\varepsilon/q)I$. Add each erased assigned position to the matrix for free, weakening the Gaussian. Each unerased assigned site pays one fourth of its prediction cost capped at one in the negative log bound. At least $k/2-\rho k$ such sites were assigned in the second stage. Take the limit and sum over the possible erasures, proving (7).

## Amplification of the joint leverage without a union bound

There is a second upper bound using the [square root erasure estimate (1)](a-square-root-erasure-bound-for-matching-three-binary-readings.md#the-observation). Use the native power columns of that estimate, now in the original coordinates. Let $u_i$ denote the column of the joint observation $(A+C,B+C)$ at site $i$, so it is $(v_i,0)$ on the left, $(v_i,v_i)$ in the middle and $(0,v_i)$ on the right. Let $\lambda_i$ be its leverage, the diagonal entry of the projection onto the row space. Suppose $b_0\ge1$ middle sites have $\lambda_i\ge\lambda_0>0$.

Assume $q\exp(-k/(8q))\le1/8$, as holds eventually for any fixed $q$. For any coloring of the outside sites, there is a partition of the full middle into $q$ sets of sizes at least $k/(2q)$ with the following property. Write

~~~math
        \Lambda=\frac{\lambda_0}{\lambda_0+2(1-\lambda_0)/q}
                    \ge \tfrac13\min(q\lambda_0,1).
~~~

For boxes with prescribed complementation and at most $r$ erasures in total, the covered fraction satisfies

~~~math
       \boxed{\displaystyle
          r\le c_1 b_0\sqrt{\Lambda}
              \quad\Longrightarrow\quad
           \text{covered fraction}\le
                      2\exp(-c_2 b_0\Lambda^2)}                     \tag{8}
~~~

for absolute positive constants $c_1,c_2$. No labels are needed for this upper bound.

Indeed color the middle sites independently and uniformly, keeping the outside colors fixed. For each of the indicated sites take a linear functional $z_i$ on the uncolored observation space with

~~~math
      \sum_j |z_i(u_j)|^2=1,\qquad |z_i(u_i)|^2=\lambda_i .
~~~

This is the variational description of a projection diagonal, obtained by normalizing the projection of the coordinate vector. In the colored observation $T$, use $z_i$ only on the component of the color at $i$. The expected squared mass from all other sites in this component equals $(1-\lambda_i)/q$. This uses independence of the color of $i$ from every other color, including the fixed ones. With probability at least $1/2$ that mass is at most twice its mean. The leverage at $i$ in the colored observation is then at least

~~~math
              \frac{\lambda_i}{\lambda_i+2(1-\lambda_i)/q}
                                                   \ge\Lambda .
~~~

The mean number of such successes is at least $b_0/2$. By the binomial lower tail and a union bound the probability that any middle color has fewer than $k/(2q)$ sites is at most $1/8$. Discarding those colorings loses at most $b_0/8$ from the expected count. Thus a balanced coloring achieves at least $b_0/3$ successes.

From each covered vertex take the opposite vertex in its box. These pairs give a reversible matching preserving the **colored** observation, since (1) holds componentwise. The signed linear observation differs from the bit observation by a deterministic translation and a factor of two, neither affecting a matching. Equality of each colored reading transfers to the unit by the same binary partition as before. The projection argument of the square root estimate applies to this block diagonal observation without change, since it uses only preservation of the linear observation and the diagonal entries of its row-space projection. Apply it on at least $b_0/3$ sites to prove (8).

The upper bounds (7) and (8) use the independent outside changes forced by the boxes. They still depend on the log measure or the leverage scores. The error bound for packing boxes also depends on the number of colors. This leaves open a uniform obstruction when both the log measure and the leverages become small.
