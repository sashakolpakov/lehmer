# Ordered weighted sums on long windows of one cyclic multiplier

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $n$. Write $`Y_n(x)`$ for the number of distinct binary subset sums of the first $n$ powers. Fix $s\ge2$ and $L\ge1$. It suffices to prove $`Y_n(x)\ge e^{cn}`$ with a uniform $c>0$ on a density-one set of primes among multipliers satisfying the two conditions below. Both hold at the same multiplier, and the order may also be required to exceed $L\sqrt p$.

* Put $t=\lfloor Lp^{1/(2s^2-2s+2)}\rfloor$. For **every** choice of nonzero weights $`a_1,\ldots,a_s\in\mathbb F_p`$, some ordering of the weights makes the map
  $`(i_1,\ldots,i_s)\mapsto\sum_j a_{\pi(j)}x^{i_j}`$
  injective on all strictly increasing index tuples $`0\le i_1<\cdots\lt i_s\lt t`$. In particular the sum of any $s$ nonzero dilates of the power set has at least $\binom ts$ elements. This has the sharp leading constant since at equal weights the unrestricted tuples give at most $\binom{t+s-1}{s}$ sums.
* Put $w=\lfloor Lp^{1/(2s)}\rfloor$. Every square submatrix of size at most $s$ of $`(x^{ij})_{0\le i,j\lt w}`$ has nonzero determinant. Thus a nonzero exponential sum $`\sum_{j\in J}a_j x^{ij}`$ with $J\subset[0,w)$ of size $r\le s$ has at most $r-1$ zero readings in $[0,w)$. The coefficients in this statement are arbitrary field elements with at least one nonzero coefficient.

These are conditions entirely in the prime field. The sufficiency is by contraposition. If the full growth bound fails, arbitrarily slow multipliers passing both conditions occur on a positive proportion of primes in every sufficiently large dyadic interval, with the proportion depending on the target rate. The ordinary sums for the conclusion always have width $n$. The existence of a positive uniform rate for these multipliers remains open. [Related simultaneous sums and products with fixed weights](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md)

## Lifting an arbitrary system of weights

Let $T$ be an indeterminate. For a bounded set $I$ of nonnegative indices, consider rows of length $s$ whose entries are differences $T^u-T^v$ with $u,v\in I$, single signed powers from $I$, or zero. Assume every square minor of these rows of size at most $s$ has the same zero status at $T=x$ over $`\mathbb F_p`$ as over $\mathbb Q(T)$.

Fix a weight vector $`a\in(\mathbb F_p^\times)^s`$. Take all the rows whose evaluations annihilate $a$. Their rank is the same over both fields by the minors hypothesis. A row outside this collection increases the rank over both fields upon adjoining it because over $`\mathbb F_p`$ it has nonzero pairing with $a$. Therefore in the rational function field one may choose a vector $`A=(A_1,\ldots,A_s)`$ annihilating exactly the same rows. Indeed the exceptions in the common annihilator are a finite union of proper linear subspaces over an infinite field. Single-coordinate rows ensure each $`A_j`$ is nonzero. In particular the two weighted sums on $I^s$ over the two fields have exactly the same partition into equal values. The coefficient vector $A$ can depend on $a$.

Order the rational functions by nondecreasing order of vanishing at zero. For a strictly increasing tuple of exponents the orders of $`A_{\pi(j)}T^{i_j}`$ are strictly increasing. The order of the sum recovers the first exponent. Subtract that term and repeat. This recovers the entire tuple from its sum. A modular collision on that ordered chamber would also be a collision over $\mathbb Q(T)$, proving the first assertion from the minors hypothesis.

## How many different minors need to be preserved?

For an $m$-row square minor, $m\le s$, let $U$ bound all input exponents. Its coefficient one-norm is at most $2^m m!$, and its exponent span at most $mU$. After nonzero monomial factors are removed, the number of possible determinants is at most

~~~math
                   C_s(1+U)^{2m^2-2m+1}.
~~~

To count them, make a bipartite graph with vertices for the rows and columns, and one edge for each signed monomial in that entry. The graph is contained in the complete bipartite graph with two parallel edges per pair of vertices. Fix the finite incidence and sign data. Multiplying rows and columns by Laurent monomials changes the determinant by a monomial. Set all exponents on a spanning forest to zero by these operations. Each remaining exponent is an alternating sum around a cycle and has magnitude at most $2mU$. The number of such edges is the cycle rank, which is at most $2m^2-2m+1$ because adding edges cannot decrease it. This count includes singular matrices. Only determinants nonzero over $\mathbb Q(T)$ need to be sieved. Their equality to zero as formal polynomials would already imply equality at every finite-field evaluation.

For the second condition, a minor of $(T^{ij})$ with distinct rows and columns is nonzero. With both index lists increasing the greatest exponent in its determinant occurs only for the order-preserving permutation, by the strict rearrangement inequality. Subtract each list's minimum. The changes factor into row and column monomials, so at most $(1+U)^{2(m-1)}$ possibilities remain on a square of side $U+1$. The coefficient one-norm is at most $m!$ and the exponent span at most $mU^2$. This argument accommodates multipliers of composite order. The prime-field condition here concerns a corner of the Fourier matrix on the multiplicative subgroup. [Finite-field nonvanishing minors for Fourier matrices of prime size](https://arxiv.org/abs/2506.02947)

## Keeping both properties at a slow ordinary multiplier

Under failure there are power-stable units $\beta$ with arbitrarily small positive $H=\log M(\beta)$ such that every nonzero polynomial of coefficient one-norm at most $2^s s!$ is nonzero at $\beta$, at every span. Indeed fixed bounded-arity tests can be removed by taking one fixed power at normalised inputs. Fix this source, of degree $d$, before considering primes. At all large scalar reductions the ordinary support has $`n^{-1}\log Y_n(x)\le H+o_\beta(1)`$ by the archimedean embedding-box count. For prime–root pairs in $X\lt p\le2X$ give each root weight $\log p$. The prime ideal theorem gives total weight $`(1+o_\beta(1))X`$. A nonzero native value of a trimmed polynomial of one-norm $B$ and span $v$ can vanish at scalar pairs of total weight at most $\log|N F(\beta)|\le d\log B+vH$. [Sparse-free sources and the weighted prime norm sieve](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#paying-for-every-polynomial-window-in-the-same-dyad) · [Fixed-power removal](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md)

For the first condition take $U=\lceil L(2X)^{1/(2s^2-2s+2)}\rceil$. The total excluded weight divided by $X$ is at most $`C_{s,L} H+o_{\beta,s,L}(1)`$ by the first count. For the square Fourier minors take $U=\lceil L(2X)^{1/(2s)}\rceil$. The second count gives the same bound since $U^{2(s-1)}U^2=U^{2s}$. Sieving $T^j-1$ up to $L\sqrt{2X}$ costs $`O(L^2H)+o_\beta(1)`$ on the same scale. Choose $H$ small in terms of $s,L$ and of the proposed positive rate, then send $X$ to infinity. At least half the total weight survives. Each prime has at most $d$ scalar roots, giving the claimed positive proportion. A density-one set meets these primes in every sufficiently large dyad.

The Fourier argument also permits preassigned rectangular windows. In each prime dyad $X\lt p\le2X$ suppose the two sides are bounded by fixed envelopes $`U_X,V_X\ge s`$ with $`U_XV_X\le L X^{1/s}`$. For example the sides may be proportional to $p^a$ and $p^{1/s-a}$ for fixed $0\lt a<1/s$, with a change of $L$. The count is $`O_s((U_XV_X)^{s-1})`$ and every determinant has span at most $`sU_XV_X`$. For uniformity over **every** aspect ratio one may require both index spans to have product at most $L(p/\log p)^{1/s}$. Choose both side bounds to be powers of two within a factor two of their respective spans, replacing zero by one. At fixed dyadic product $Z$, at most $O(1+\log Z)$ shapes contribute. There are $`O_s(Z^{s-1})`$ normalized determinants per shape, with span at most $sZ$. Summing up to this product bound contributes $`O_{s,L}(HX)+o_\beta(X)`$. The one-by-one minors are nonzero automatically.

## An exponential growth test at the given prime

There is an unconditional test at every prime, on the unpowered list. For integer $s\ge2$ put

~~~math
 B_s=2^s s!,\quad c_s=\min\big(1/110000000000,1/(44\log B_s)\big),
 \quad D_s=(2s)^2\,2^{2s}(16s)^{12(2s)^5}.
~~~

Take any $s$ nonzero weights in $`\mathbb F_p`$, and a common list of index sites $I\subset[0,t)$, $t\ge2$. Call a tuple in $I^s$ exceptional if another tuple with the same weighted sum has a **different multiset of weighted field elements**. If the exceptional tuples cannot be covered by $`D_s`$ sets of the form $`i_j-i_l=b`$ for distinct coordinates $j,l$ and integer $b$, then the negative log of the largest fair binary atom at width $n$, divided by $n$, satisfies

~~~math
           g>\min\left(c_s,\frac{\log p}{4s(t-1)}\right).
~~~

Since $`Y_n(x)\ge e^{gn}`$, this gives exponential growth of the original binary support. For $t=n$ the test gives $`g>c_s`$ since $`s c_s`$ is smaller than $(\log2)/4$. When $g$ is at most the displayed threshold, a list of $m$ distinct sites has at least $`(m^s-D_s m^{s-1})/s!`$ distinct weighted sums, simultaneously for every choice of coefficients. The diagonal-cover test can still certify growth when the count alone is too small to do so.

For the proof, suppose $g$ is at most the threshold. The all-prime largest-atom lift supplies a nontorsion algebraic unit $\alpha$ at a marked place reducing to $x$, with degree $d\le11g\log p$ and log measure $H\le g+3g^2/2<2g$. In the row collection above regard each coordinate as the contribution from a subset of the two labeled terms $`a_j T^{i_j},-a_j T^{i'_j}`$. Include all such rows, so each retained determinant has one-norm at most $`B_s`$ and span at most $s(t-1)$. The bound $`d\log B_s+s(t-1)H<\log p`$ shows that every determinant has the same zero status at $x$ and at $\alpha$. Vanishing at the marked place forces vanishing at $\alpha$ by the integral norm, and the converse follows by reduction. The linear-algebra argument now produces nonzero weights over $\mathbb Q(\alpha)$ with exactly the same equality pattern on all these rows. In particular every vanishing subsum in the lifted $2s$-term collision is preserved at the prime. [All-prime largest-atom lift, including the bounds for degree and measure](when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md#a-lift-using-the-observed-largest-atom)

Partition a lifted collision into inclusion-minimal vanishing subsums. For a fixed subset of $b$ labels, choose one exponent as origin by dividing by its power. There are at most $(16s)^{12(2s)^5}$ possible relative exponent patterns. Indeed the normalized $b-1$ terms solve a nondegenerate unit equation with coefficients fixed by these labels, in the coordinatewise product of $b-1$ copies of the cyclic group generated by $\alpha$. Its rank is $b-1$ and $b\le2s$. The unit-equation bound counts the tuples of powers, which determine their exponents since $\alpha$ is nontorsion. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

If a block of the partition contains two left labels, their exponent difference belongs to a list determined by that subset and the two labels. Over all subsets and label pairs there are at most $`D_s`$ such diagonals. If there is no such block, each of the $s$ left labels needs its own block and a right label in it, since no singleton vanishes. There are exactly $s$ right labels. Every block is then a single left-right pair. These pairs vanish also at $x$, giving identical multisets of weighted field elements. This proves the covering assertion. On a common $m$-site list each diagonal contains at most $m^{s-1}$ tuples. Each fixed multiset of weighted values can come from at most $s!$ tuples, since the powers on the list are distinct. Indeed $x^b=1$ with $0\lt b\lt t$ would lift by the same norm bound, contradicting nontorsion. These facts give the stated count. More precisely, let $`b_1,\ldots,b_q`$ be the multiplicities of the cosets of $\langle x\rangle$ occupied by the weights. The multiset of weighted values identifies the coset of each element. Within a coset each assignment of those elements to coordinates has at most one index choice per coordinate. Hence the denominator $s!$ can be replaced by $`\prod_{j=1}^q b_j!`$. Pairwise distinct weight cosets yield at least $`m^s-D_s m^{s-1}`$ different sums.

For equal weights, at the same small-rate threshold one can control collisions on the whole mask even where the diagonal cover contains many points. The number of ordered pairs of unequal exponent multisets giving the same $s$-term sum, counted with the order of both tuples, is at most $`C_s m^{s-2}`$ for a constant depending only on $s$. In fact the scalar $2s$-term word also lifts by the norm bound. In any decomposition cancel opposite copies of equal exponents first. Each minimal block that remains has at least six terms: after collecting coefficients a nonempty block with no opposite pair yields a nonzero polynomial, and cost at most five is excluded at this small-measure lift. A pair that cancels has just one translation parameter, while a remaining block of at least six also has just one translation parameter once its relative exponents are fixed by the unit-equation bound. A nontrivial collision therefore has at most $s-2$ blocks. For each fixed partition and relative exponent choice each block has at most $m$ translations on the mask. In particular the $2s$-th Fourier moment differs from its exact equal-multiset contribution by at most $`C_s m^{s-2}`$. This bound concerns the measured multiplier even when its ternary relations include six-term words. [Cost-five exclusion at the marked unit](when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md#reflected-pairs-on-the-longer-interval)

For a finite illustration of the order of the weights, take $p=100003$, $x=3$ and $`I=\{0,1,2,3,4\}`$. The weights $(27,1)$ give nine different readings on the ten strictly increasing pairs. In particular $(0,4)$ and $(1,3)$ have the same reading. With weights $(1,27)$ all ten readings are distinct. These counts follow by computing $a3^i+b3^j$ for the ten pairs. They illustrate the need to allow the permutation in the first assertion.

## Weighted Fourier moments and a path limit at the original prime

Keep the small-rate hypothesis of the actual-prime test at $s,t$ above. For a mask $I\subset[0,t)$ choose deterministic complex amplitudes $`w_i`$ with $`\sum_{i\in I}|w_i|^2=1`$ and put $`\delta=\max_i |w_i|`$. For uniform $`\xi\in\mathbb F_p`$ set $`Z=\sum_{i\in I} w_i\exp(2\pi\mathrm i\xi x^i/p)`$. For independent random variables $`U_i`$ uniform on the unit circle set $`Z_0=\sum_{i\in I} w_i U_i`$. At all nonnegative $r,l$ with $r+l\le 2s$,

~~~math
 \left|\mathbb E[Z^r\overline Z^{\,l}]
             -\mathbb E[Z_0^r\overline Z_0^{\,l}]\right|\le C_s\delta^4 .
~~~

The two expectations agree exactly through total order five whenever that order is covered. Here the original powers are the character frequencies, and the complex amplitudes weight the Fourier sum outside its exponential. The estimate holds uniformly over masks and amplitudes.

In the moment expansion, equal multisets of positive and negative indices contribute identically in both models. Other terms survive in the prime model only when their signed relation vanishes at $x$. This word lifts to $\alpha$ by the same norm estimate, since its coefficient cost is at most $`2s\le B_s`$. Cancel terms at matching opposite indices and partition the remaining relation into minimal vanishing blocks. Every nonempty block left after cancellation has at least six labels. The unit-equation count above bounds the number of partitions and relative exponent patterns by a constant depending only on $s$, also for unequal $r,l$. Extend $w$ by zero off the mask. For one block of $b\ge2$ labels at fixed offsets $`c_1,\ldots,c_b`$, its absolute amplitude products summed over the translation parameter satisfy

~~~math
 \sum_{a\in\mathbb Z}\prod_{j=1}^b|w_{a+c_j}|
       \le\delta^{b-2}\sum_a |w_{a+c_1}w_{a+c_2}|\le\delta^{b-2}.
~~~

Cauchy–Schwarz applies even if the two offsets agree. Each cancelled pair thus costs at most one. A surviving block of at least six costs at most $\delta^4$. Dropping restrictions between the block translations gives an upper bound by the product of these sums. Adding the finitely many patterns proves the estimate. In particular every fourth moment equals its independent-phase value, which is at most $`2(\sum_i|w_i|^2)^2`$ also for unnormalized amplitudes.

One explicit choice in the mixed-moment bound is $`C_s=(2s)^{2s}(16s)^{12(2s)^5}`$. There are at most $(2s)^{2s}$ labeled partitions. For a block of size $b$ the unit-equation count is at most $(16s)^{12b^5}$, and $\sum b^5\le(2s)^5$ across the blocks.

This yields a finite test using near-maximal frequencies at the given prime. For any $m\ge2$ original sites, let $F$ count the frequencies for which the absolute unweighted exponential sum on the mask is at least $m-1$. If $`g\le c_s`$, take $t=n$ and $`w_i=m^{-1/2}`$ on the mask. The independent normalized $2s$-th moment is at most $s!$ by counting the matching permutations. Markov's inequality gives

~~~math
                  \frac{F}{p}\le
             \frac{m^s\big(s!+C_s/m^2\big)}{(m-1)^{2s}}.
~~~

Exceeding that explicit threshold at any one mask certifies $`Y_n(x)>e^{c_s n}`$. In particular, for any fixed $A>0$ and integer $s>\max(A,1)$, finding $F\ge p/m^A$ at sufficiently large $m$ certifies this rate. The limiting question at the near-maximal threshold still asks for an exponential decay in the number of sites.

Suppose a sequence of eligible multipliers has negative log largest atom per original bit $g\to0$. Then $n\to\infty$, since $ng\ge\log2$. For each multiplier choose **any deterministic permutation** $\pi$ of its $n$ original positions. At times $k/n$ define

~~~math
  W_p(k/n)=\frac1{\sqrt n}\sum_{j=0}^{k-1}
                   \exp(2\pi\mathrm i\xi x^{\pi(j)}/p)
~~~

and interpolate linearly. The laws of these paths on $C([0,1],\mathbb C)$ converge to complex Brownian motion with $\mathbb E|W(1)|^2=1$, or equivalently with independent real and imaginary parts of variance $1/2$ at time one.

In fact every fixed moment test eventually applies at $t=n$. Any fixed complex linear combination of finitely many path readings has coefficients of maximum size $O(n^{-1/2})$ and bounded squared norm. The squared norm tends to that of the same combination of Brownian readings, by the overlaps of the initial time intervals. A zero limit gives convergence to zero in mean square. For a positive limit normalize the squared norm to one. In the independent-phase model unequal mixed moments are zero by rotation. The balanced moment of order $(r,r)$ tends to $r!$ because terms with all $r$ positive positions distinct have $r!$ matching permutations. The total squared-amplitude weight of a repeated position among $r$ independent choices with probabilities $`|w_i|^2`$ is at most $\binom r2\delta^2$. The moment estimate transfers these limits to the original frequency. Gaussian moments determine their law, and real parts of the complex linear combinations give joint convergence by the Cramér–Wold theorem.

For $0\le u\lt v\le1$ the deterministic coefficient on each increment in $`W_p(v)-W_p(u)`$ is its cell's covered fraction divided by $\sqrt n$. The sum of squared coefficients is at most $v-u$, since each covered fraction lies between zero and one. The exact fourth-moment bound therefore gives $`\mathbb E|W_p(v)-W_p(u)|^4\le2(v-u)^2`$ for all sufficiently small $g$. This yields tightness of the interpolated paths by the Kolmogorov criterion and finishes the claim. This limit describes fluctuations on their square-root scale. A uniform exponential bound on the original binary endpoint count remains open.
