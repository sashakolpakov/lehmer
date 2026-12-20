# The squared mass of cyclic phases on a sparse sample

We give a test for exponential growth using only **sums of squares in individual rows**. Even a small fixed fraction of rows with bounded squared length suffices. The rows that pass may be found after sampling. Their frequencies are prescribed in advance, one per possible site.

The key step is a small probability estimate for independent digits near an integer lattice. The matrix may have arbitrarily large operator norm. We sample a sparse principal submatrix and cover the image of its off-diagonal part by Euclidean balls. The diagonal still separates zero from a nonzero digit.

## A test using differences of exponents

Take $n=\lceil\log_2 p\rceil$ at an odd prime $p$ and $x\in\mathbb F_p^\times$ of order at least $n$. Let $b$ be the least integer such that the first $n$ powers have at most $2^b$ distinct ordinary subset sums. Use

~~~math
        k=2b,\qquad g=\lfloor(1-\delta)n/k\rfloor,\qquad 0<\delta\le1 .
~~~

Consider the sparse range $k\to\infty$, $k/n\to0$. Choose a uniform $k$-set $K$ in $[0,n)$ with gaps greater than $g$, either on a line or including the gap around the circle. All exponents use ordinary integer coordinates. Write $`\|u\|_{\mathbb R/\mathbb Z}`$ for distance to an integer and interpret residues divided by $p$ modulo one.

Before sampling, at each possible $s$ choose a residue $a_s$. Compute

~~~math
     W_s(K)=\sum_{t\in K}
          \left\|\frac{a_s x^{t-s}}p\right\|_{\mathbb R/\mathbb Z}^2 .
~~~

**Theorem.** Under failure of uniform exponential growth there is one sequence of inputs in the sparse range on which, for all fixed $\delta,\epsilon,\gamma>0$ with $\delta\le1$ and each finite $C>0$,

~~~math
 \boxed{\displaystyle
     \Pr\left(\#\left\{s\in K:
        \left\|a_s/p\right\|_{\mathbb R/\mathbb Z}\ge\epsilon,
                  \ W_s(K)\le C\right\}\ge\gamma k\right)
                         \le e^{-ck}.}                              \tag{1}
~~~

The constant $c>0$ is uniform over the prescriptions. The statement holds for the original sampling law without conditioning the set to admit any relation. One can take the best of $e^{o(k)}$ prescriptions, by the union bound.

In particular a proof of the following finite statement would establish exponential growth. For some fixed positive $\epsilon,\gamma,C,\delta$ as above and every sufficiently sparse eligible input with $k$ large, choose the residues so that on at least half the samples a fraction $\gamma$ of the rows satisfy the two tests in (1). Even a probability $e^{-o(k)}$ would suffice. This upper bound on row costs remains open.

For example one can take a common $a_s=a$ with $`\|a/p\|_{\mathbb R/\mathbb Z}\ge\epsilon`$. In that case it suffices to prove on the same fraction of samples, for any fixed $C$,

~~~math
              \sum_{s,t\in K}
                \left\|\frac{a x^{t-s}}p\right\|_{\mathbb R/\mathbb Z}^2
                              \le C k .                              \tag{2}
~~~

Indeed at least half the rows then cost at most $2C$. The [operator norm test](bounded-operators-of-cyclic-phases-on-spaced-sets.md#a-shift-test) works with a smaller sample, of size about $b$, conditioned on success. Here the extra positions allow zero digits as well as both signs.

## A finite estimate for a matrix with a visible diagonal

Let $D$ be a real matrix on a set of $l$ indices, with rows and columns indexed by that same set. Suppose

~~~math
        \|D_{ii}\|_{\mathbb R/\mathbb Z}\ge a>0,\qquad
                        \sum_j D_{ij}^2\le B
~~~

for every $i$. Let $X$ have independent coordinates with probabilities $1/2,1/4,1/4$ on $0,1,-1$. For some $\eta,c>0$ depending only on $a,B$, all large $l$ and every real vector $y$,

~~~math
       \Pr\{\mathop{\mathrm{dist}}_2(DX-y,\mathbb Z^l)
                                     \le\eta\sqrt l\}\le e^{-cl}.     \tag{3}
~~~

Here and below Euclidean distance to the integer lattice is the square root of the sum of squared coordinate distances.

First record a covering estimate. For a real $m$ by $m$ matrix $A$ and $u>0$, the image of the Euclidean ball of radius $\sqrt m$ can be covered by balls of radius $u\sqrt m$ with log count at most

~~~math
                          C_0\|A\|_{\rm F}^2/u^2                    \tag{4}
~~~

for an absolute constant $C_0$, where the squared Frobenius norm is the sum of squares of entries. In singular coordinates discard axes with singular values at most $u/2$, losing at most $u\sqrt m/2$ in distance. In the remaining dimensions take a maximal set of centres separated by $u\sqrt m/2$ in the ellipsoid. The disjoint open balls of half that radius are inside twice the ellipsoid since every retained semiaxis exceeds $u\sqrt m/2$. Volume comparison bounds the count by the product of $8s_i/u$ over the retained singular values $s_i$. Take logs and use $\ln(8v)\ll v^2$ for $v\ge1/2$. With no retained axis one centre suffices.

Choose $u=a/16$ and then a small constant $\lambda>0$. Among uniform subsets $I$ of size $m=\lfloor\lambda l\rfloor$ the expected sum of squares of the off-diagonal entries on $I\times I$ is at most $\lambda Bm$. Fix such an $I$ attaining at most the mean. Condition on all digits outside $I$. Restrict the output to $I$ and cover the contribution of the off-diagonal part on $I\times I$ by (4), with log count at most $C_0\lambda Bm/u^2$.

At any one centre of this cover we are testing the independent diagonal contributions against fixed targets modulo one. Each has probability at most $1/2$ of being within $a/4$ of its target. Indeed such an interval cannot contain both the zero value and either of the two nonzero-digit images. If $\eta\sqrt l\le u\sqrt m$, the event in (3) requires distance at most $2u\sqrt m$ after the replacement. At least $3m/4$ diagonal tests must therefore be within $a/4$. By the independent bit tail bound this has probability at most $e^{-m/8}$. Choose $\lambda$ so that $C_0\lambda B/u^2<1/16$, then choose $\eta$ sufficiently small. Summing over the cover proves (3).

## After erasing a few sites the digits have nearly full entropy

Use the sequence from [counting successful subsets of a nearly equally spaced sample](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#a-finite-test-at-a-prime). A subset of $K$ is successful if it admits signs giving zero sum of powers and zero imbalance. At the lifting unit $\beta$ all the same binary equalities hold, with

~~~math
             H=\ln M(\beta)\to0,\qquad
             nH=(\ln2)k/2+o(k).
~~~

Suppose an event depending only on $K$ has probability $e^{-o(k)}$ along a subsequence. Restrict to this event. For every fixed small tolerance the cited theorem gives at least $2^k e^{-\text{tolerance}\cdot k}$ successful subsets except on an exponentially small fraction of all samples. Taking tolerances to zero sufficiently slowly, retain a family of relative size $e^{-o(k)}$ on each member of which the count is $2^k e^{-o(k)}$.

Draw $K$ uniformly from this family and a successful subset uniformly given $K$. Choose any one valid signing deterministically for each such pair. Let $Z_i$ be the signed digit on the subset and zero on the other sites of $K$. We claim that on a further subsequence there is a deterministic $j=k-o(k)$ such that for a uniform $j$-subset $J$ of $K$ independent of the digits given $K$,

~~~math
        \mathbb E_J D_{\rm KL}\left(\mathcal L(Z|_J\mid J)
                   \ \middle\|\ \mu^{\otimes J}\right)=o(k),        \tag{5}
~~~

where $\mu$ has the probabilities in (3). We condition only on the retained positions in (5). Revealing the deleted positions could have a large entropy cost.

Here are the details of this use of the [exchangeable block bound](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers). Order the positions and digits by an independent uniform permutation. Write $L_t$ for the number of allowed $t$-sets in $[0,n)$ with the same gap requirement. The full word has entropy

~~~math
                \ln(k!L_k)+k\ln2-o(k)\ge k\ln n-O_\delta(k) .        \tag{6}
~~~

Indeed the ordered positions together with the occupancy bits determine the digits. Their joint relative entropy from unrestricted spaced positions with independent fair occupancy bits is $o(k)$.

Take a short prefix $P$ of full letters, a following short block, and a suffix of length $j$. Mark letters with conditional next-letter probability at least $\alpha/n$ given $P$. Let $U=U(P)$ consist of all sites with **no** marked nonzero letter. The conditional entropy of the block sum given $P$ is at least

~~~math
                       H(n-\mathbb E|U|)-o(k).                      \tag{7}
~~~

This is the single multiplier case of the bound preceding (6) in the cited proof. Every site outside $U$ has a marked signed power. The full alphabet has only three symbols per site, (6) supplies the entropy hypothesis, and the zero total makes the block sum common information of the block and suffix given the prefix. In particular its entropy is $O(k)$ by the deficit of the full word from the unrestricted alphabet. As in the [projection argument](independent-signs-on-a-cube-of-neighbouring-positions.md#the-entropy-budget-for-the-box), the small errors mean that on a further subsequence one may take $\alpha$ and $(k-j)/k$ tending to zero sufficiently slowly, fixing the marking threshold before the block parameters at each tolerance.

In fact $\mathbb E|U|=o(n)$. The occupancy bits given the entire ordered positions have entropy $k\ln2-o(k)$. Revealing the prefix digits costs only $o(k)$ further bits. By the chain rule and Pinsker, the expected number of occupied suffix slots in $U$ differs from half the expected number of suffix sites there by $o(k)$. But an occupied slot there has to be unmarked, costing at most $2\alpha$ in probability per slot by exchangeability. Finally [the conditional position comparison (7)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers) for the indicator of $U$ and its negative gives the expected number of suffix sites there as $k\mathbb E|U|/n+o(k)$. This proves the assertion.

Charge the prefix and block together at most $(k-j)\ln(3n)$, and the suffix positions at most $\ln(j!L_j)$. Their sum is at most $\ln(k!L_k)+o(k)$ by the spacing count ratio. The mutual information to subtract is at least (7), hence at least $k(\ln2)/2-o(k)$. Comparing with (6), the entropy of the suffix digits given their ordered positions is at least $3k(\ln2)/2-o(k)$, even if the prefix is given too. The expected number of occupied suffix slots is $j/2+o(k)$ by the occupancy entropy. Thus the cross entropy with respect to $\mu^{\otimes j}$ is $3j(\ln2)/2+o(k)$. Sort the suffix by position and discard the order and prefix to obtain (5).

## Sampling the rows without knowing the erased sites

Suppose (1) fails on an event of probability $e^{-o(k)}$. Use this event in (5). Write $F_{st}$ for the centred representative of $a_s x^{t-s}/p$ and put $r=j/k$. Every signing used in (5) satisfies

~~~math
                        \sum_{t\in K} F_{st} Z_t\in\mathbb Z
                                      \qquad(0\le s\lt n).             \tag{8}
~~~

For any fixed reals $z_t$ on $K$, the variance formula for sampling without replacement gives

~~~math
   \mathbb E\left(\frac1r\sum_{t\in J}z_t-\sum_{t\in K}z_t\right)^2
        =\frac{1-r}{r}\frac{k}{k-1}\sum_{t\in K}(z_t-\bar z)^2
        \le\frac{2(1-r)}r\sum_{t\in K}z_t^2 .                      \tag{9}
~~~

The rescaling by $1/r$ is important for a row with a large signed sum. This identity follows by expanding the square using inclusion probabilities $r$ and $j(j-1)/(k(k-1))$.

Using only $J$, keep the rows

~~~math
      L(J)=\{s\in J: |F_{ss}|\ge\epsilon,
                                   \ \sum_{t\in J}F_{st}^2\le C\}.
~~~

At least $\gamma k-(k-j)$ rows survive, since deleting columns only lowers the sum of squares. We claim

~~~math
        \mathbb E\sum_{s\in L(J)}
         \left\|\frac1r\sum_{t\in J} F_{st}Z_t
                                  \right\|_{\mathbb R/\mathbb Z}^2
                                      =o(k).                         \tag{10}
~~~

Indeed, given $K,Z$, for every row in $K$ with $W_s(K)\le2C$ apply (9) to $z_t=F_{st}Z_t$ and use (8). Restricting to the retained rows only lowers the resulting sum of squared distances. For a row costing more than $2C$, retention requires removal of at least half its squared mass. The expected removed mass is $(1-r)W_s(K)$, so the probability is at most $2(1-r)$. Use the trivial bound $1/4$ for its squared distance. This proves (10).

Under the product reference in (5) condition on the digits in $J\setminus L(J)$. Their contributions are now fixed targets. On $L(J)\times L(J)$ the matrix $F/r$ has row costs at most $4C$, and diagonal distances at least $\epsilon/2$ for large inputs since $r\to1$. Apply (3). The probability that the sum in (10) is at most $\eta^2|L(J)|$ is exponentially small in $k$, uniformly given $J$. Under the actual law its probability tends to one by (10). The binary relative entropy inequality for this event contradicts (5). This proves (1).

The same argument applies to any fixed array of centred real entries for which (8) holds on the chosen signings. No rank condition is needed. The argument relies on the sampling law in (5), and does not establish (1) on every prescribed positive-density subset of the ambient interval.

## A deterministic consequence after deleting positions

The same sequence has a consequence without any sampling in its statement. Delete **any** $o(n)$ positions from $[0,n)$ and write $V$ for the remainder. For each fixed $C,\epsilon>0$ consider all frequencies

~~~math
              \mathcal B_V=
       \left\{\xi\in\mathbb F_p:
           \sum_{t\in V}\left\|\frac{\xi x^t}p\right\|_{\mathbb R/\mathbb Z}^2
                                      \le C n/b\right\}.
~~~

There is one common exceptional set of $o(n)$ sites outside which every phase from $\mathcal B_V$ is small. More precisely,

~~~math
   \boxed{\displaystyle
    \#\left\{s\in V:\ \max_{\xi\in\mathcal B_V}
              \left\|\frac{\xi x^s}p\right\|_{\mathbb R/\mathbb Z}
                                 \ge\epsilon\right\}=o(n).}          \tag{11}
~~~

The frequency in this maximum may vary with $s$. The cost bound ignores all deleted positions, even if a frequency has large phases there. The same conclusion holds with the cost replaced by the deficit

~~~math
                  |V|-\Re\sum_{t\in V}e^{2\pi i \xi x^t/p}
~~~

since $`1-\cos(2\pi u)\ge8\|u\|_{\mathbb R/\mathbb Z}^2`$.

For the proof take gap zero in (1), permitted by the same [subset count (3)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions) and position estimates with $g=0$. If (11) fails, choose a set $P$ of at least $\alpha n$ indicated positions for some fixed $\alpha>0$ on a subsequence. At each $s\in P$ choose one witnessing frequency $\xi_s$ and prescribe $a_s=\xi_s x^s$, using zero elsewhere. For a uniform $k$-set in $[0,n)$,

~~~math
       \Pr(K\subseteq V)
              =\prod_{j=0}^{k-1}\left(1-\frac{n-|V|}{n-j}\right)
              =e^{-o(k)} .
~~~

Given this inclusion and $s\in K$ for a fixed $s\in P$, the expected row cost is at most

~~~math
                   \frac14+\frac{k-1}{|V|-1}\frac{C n}b=O_C(1).
~~~

Thus for a sufficiently large fixed cost limit, the conditional mean number of rows based in $P$ passing that limit, given just $K\subseteq V$, is at least $\alpha k/2$. The count is at most $k$, so with probability at least $\alpha/4$ under this conditioning at least $\alpha k/4$ rows pass. This contradicts (1), proving (11).

Consequently a sufficient positive result would be to find, at every sufficiently sparse input, a common deletion of $o(n)$ sites such that at a fixed positive fraction of the remaining sites **some** frequency under the indicated deficit bound has phase separated from zero. This version allows a different frequency at each of those sites. The existence assertion remains open.
