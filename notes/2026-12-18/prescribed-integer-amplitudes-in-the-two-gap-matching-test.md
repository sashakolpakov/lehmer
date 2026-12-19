# Prescribed integer amplitudes in the two-gap matching test

Use the [finite test](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test), with a prime of bit length $k^2$, multiplier $x$ of order at least $k^2$ and injective binary sums on the first $k$ positions. Take independent fair binary starting words on $[-N-k,-k)$ and $[2k,2k+N)$, where $N=k\lceil\log_2 k\rceil^2$. Let $A,B$ be their readings. On each whole outside word, label its reading by the floor of the base-two logarithm of its representation count. Put $b=h_N/N$ for the ordinary fair binary entropy per site in nats.

Give each middle site $i$ a prescribed integer amplitude $a_i\in[1,L]$. Independently of the outside words choose independent fair signs $\epsilon_i$. Let $r$ be the least number of sites that must be erased so that the sum

~~~math
                  \sum_{i\notin E} a_i\epsilon_i x^i
~~~

can be added to **both** outside readings by changing their binary words and preserving both whole-word labels. Erasing everything works. A zero displacement is allowed in the definition.

## Lower cost when entropy is small

For every amplitude profile, including any ordering,

~~~math
      \boxed{\displaystyle
       \mathbb E r/k\ \le
              \ \sqrt{8L^2 b+4\ln(N+1)/k}.}                            \tag{1}
~~~

In particular if uniform exponential growth fails, on the [sequence of degree reductions](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) one has $b\to0$. For any choice of $L$ with $L^2b\to0$ the mean fraction of erasures tends to zero uniformly in the profile. All integer vectors of these magnitudes have distinct readings by the [norm bound](approximating-a-growing-integer-box-by-common-binary-changes.md#a-growing-box-with-distinct-readings), so keeping even one site gives a nonzero displacement there.

Write $V_i=(1+\epsilon_i)/2$, $C=\sum_i a_i V_i x^i$. Observe

~~~math
               T=(A+C,B+C),\qquad
               T'=(T,\text{left label},\text{right label}).
~~~

Give each outside site one color uniformly from $1,\ldots,L$, independently between sites and independently of all bits. For color $j$ let $A_j,B_j$ be its two readings and $C_j=\sum_{i:a_i\ge j}V_i x^i$. The sum of the $L$ observations $(A_j+C_j,B_j+C_j)$ is $T$. Given the coloring and $V$, the observations are independent. Since the coloring is independent of $(T,V)$,

~~~math
           \mathsf I(V;T')\le
                      4L^2kb+2\ln(N+1).                              \tag{2}
~~~

Indeed bound each color's information by the two marginal entropy gains. For each marginal, enlarging its middle support to all $k$ sites only increases the gain. As in the [thinning estimate after (4)](approximating-a-growing-integer-box-by-common-binary-changes.md#each-color-can-use-the-entire-middle), thinning the middle at rate $1/L$ keeps at least that fraction of the full gain on average. Filling the gap at the same rate then bounds the original average gain by $2Lkb$, using decreasing increments of the mean masked entropy in the length. Sum over sides and colors and allow the two whole-word labels at the end.

Given $T'$, couple a posterior row $V$ to a uniform row $U$, one bit at a time with conditional mismatch probability $|p-1/2|$ for posterior bit probability $p$. The expected distance, conditional on the observation, is at most $\sqrt{kD/2}$ where $D$ is the posterior entropy deficit. This follows from $(p-1/2)^2\le(\ln2-\mathcal H(p))/2$, the chain rule and Cauchy–Schwarz. Take two copies of that coupling using complementary uniform rows as inputs. The two posterior rows then agree in at most $\sqrt{2kD}$ positions on average. Agreement erases exactly those positions. The observations are identical, so the remaining terms give the required simultaneous change with both labels preserved. The best feasible replacement is at least as good. Average and apply Jensen with $\mathbb E D=\mathsf I(V;T')$ to prove (1).

There is even a permutation of all starting triples of binary words attaining this mean erasure bound. Within each observation class, complete the coupled rows by sampling outside pairs from their conditional laws. Both marginal triples are uniform on that class. A doubly stochastic matrix is a convex combination of permutations, so one permutation in the class does at least as well. Equivalently, find a perfect matching on its positive entries by the row and column sums, subtract the minimum entry along that permutation and iterate after renormalizing.

## An exponential upper bound uniform in the amplitude range

Let $W=2N+3k$ and let $r_+$ count the least erasures subject to a nonzero displacement, taking $r_+=k$ if none exists. Suppose the amplitudes are nondecreasing and $1\le a_i\le 2^{k^2/(4W)}$. If uniform exponential growth holds, then for some fixed $\rho,c>0$ and all sufficiently large tests

~~~math
                \boxed{\displaystyle
                           \Pr(r_+\le \rho k)\le e^{-ck}.}             \tag{3}
~~~

On tests with a binary collision through width $W$, one can drop the right reading, allow zero displacement and require only that the representation count at the new left reading is at least half the starting count. For nonincreasing profiles use the right side instead. The upper bound costs no factor depending on the ratio between the largest and smallest amplitudes.

### Why a lift is available

If a nonzero change works on both sides, subtract the two outside representations of the change. The resulting nonzero signed relation fits in a consecutive interval of length $W$. Thus when the full interval has no binary collision (3) is automatic.

Otherwise use the [short collision lift](the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle) at width $W$. Its proof applies since $W\ln W=o(k^2)$. It gives a nontorsion unit $\alpha$ of degree below $W$, reducing to $x$, with $H=\ln M(\alpha)\le(\ln W)/2$. Even the weighted comparisons lift. After shifting indices, a polynomial difference at this width of height at most $2^{k^2/(4W)}$ that is nonzero at the unit has absolute norm at most

~~~math
        (W2^{k^2/(4W)})^W \exp((W-1)H)\lt p .
~~~

This also transfers all count comparisons since the individual outside readings have the same binary partition. Use the [all-prime implication](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) to bound $H$ below by a positive constant under uniform growth.

### Scaling the prediction matrix at every step

Shift the left block to start at zero and write $v_j$ for the real power-basis column of $\alpha^j$. Take $G_j=\sum_{0\le l<j}v_l v_l^{\mathsf T}$ and $j_i=N+k+i$ for the middle. Fix the set $E$ of erasures. Put $y=\sum_{i\notin E}a_i\epsilon_i v_{j_i}$. The probability of the weakened left test given this change is at most $\sqrt2$ times the affinity between the left law and its translate by $y$.

For $\lambda>0$ this affinity is bounded by

~~~math
       \exp\left(-\tfrac14 y^{\mathsf T}
                  [a_0^2(G_{j_0}+\lambda I)]^{-1}y\right)
~~~

by [the Gaussian bound (5)](the-overlap-of-two-translated-binary-count-tables.md#a-gaussian-estimate-for-each-new-signed-position), since $a_0\ge1$. Process the middle sites in increasing order. At site $i$ use the matrix $a_i^2(G_{j_i}+\lambda I)$. If the site is kept, integrating its sign by the one-position estimate (4) in that proof gives the factor

~~~math
       \exp\left(-\tfrac14\min\left\{1,
              \ v_{j_i}^{\mathsf T}(G_{j_i}+\lambda I)^{-1}v_{j_i}
                                      \right\}\right) .
~~~

The scalar cancels between $a_i v_{j_i}$ and the inverse matrix. The update adds $a_i^2v_{j_i}v_{j_i}^{\mathsf T}$. At an erased site add this matrix for free with no factor. Before the next step increase the scalar $a_i^2$ to $a_{i+1}^2$. This only enlarges the remaining Gaussian since the matrix increases in the positive semidefinite order. This is where monotonicity is used.

Let $\lambda$ tend to zero and apply the [monic prediction bound](the-overlap-of-two-translated-binary-count-tables.md#the-prefix-prediction-costs). Writing $\gamma=\min(1,e^{2H}-1)$ gives

~~~math
           \Pr(r_+\le \rho k)
                   \le\sqrt2\sum_{s\le \rho k}\binom ks
                                  e^{-\gamma(k-s)/4}.
~~~

This proves (3) for sufficiently small fixed $\rho$. Reverse the indices and the unit for nonincreasing amplitudes.

## A criterion using only increasing staircases

For each integer $L\ge1$ take just the profile $a_i=1+\lfloor iL/k\rfloor$. Uniform growth is equivalent to the existence of constants $0<\rho,\delta<1$ and a fixed integer $L_0$ such that

~~~math
        \Pr(r_+\le\rho k)\le1-\delta
~~~

for all sufficiently large $k$ and all $L_0\le L\le k$. Indeed (3) gives the forward implication. On the failure sequence take any slowly diverging $L$ with $L^2b\to0$. The middle reading is injective on the possible digit vectors there, so (1) and Markov force the probability to tend to one. Thus arbitrarily large fixed lower cutoffs do not weaken the criterion. The necessary uniform probability loss is still open.
