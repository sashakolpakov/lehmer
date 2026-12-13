# Which secondary prime cycles identify two random ordinary words

Take one of the ordinary primary inputs $p,x$ that agrees on every width-$`n`$ word with its native unit $\alpha$ of degree $d$. Write $H=\ln M(\alpha)$ and $P$ for its monic minimal polynomial. The modular selection can use block length $\lceil\ln n\rceil$, which gives $d\le\sqrt{\lceil\ln n\rceil}$. More generally assume $d\ln(2d)=o(\ln n)$ throughout this note. The selected height satisfies $0<H\le (25/44)\ln 2$. Let $Z,Z'$ be the sums of two independent ordinary words with fair bits, evaluated at $\alpha$, and put
```math
                       B=(n-1)H+d\ln n .
```
Whenever the primary words differ, $F(\alpha)=Z-Z'$ is nonzero, where $F$ is their signed difference polynomial, and $\ln|N(F(\alpha))|\le B$. A degree-one prime ideal of the maximal order dividing the difference gives an actual secondary prime $q$ and root $y$ with $F(y)=0\bmod q$ and $F(x)\ne0\bmod p$. [Primary selection with growing block length](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Norm bound for distinguishing words](when-one-pair-of-binary-words-separates-two-prime-cycles.md#bounds-for-the-smallest-prime-with-the-same-word-partition)

At every sufficiently large selected width,
```math
 \Pr\big\{Z\ne Z',\ \exists\,(q,y): P(y)=F(y)=0\bmod q,                   e^{B/2}\lt q\le e^{2B/3}\big\}\ \ge\ \ln(4/3)-o(1).        \tag{1}
```
The secondary prime may depend on the two sampled subsets. At most one degree-one prime ideal in this interval can divide any nonzero difference. Thus (1) gives a witness for a positive fraction of the actual fair pairs, even when the source changes.

Along a hypothetical selected family with $H\to0$ the entire distribution can be identified. Form the decreasing list of $\ln q/B$ over **distinct rational primes** where the two words agree at some root of $P$ modulo $q$. Take an empty list for pairs equal at the primary input and append zeros after the positive entries. This list converges in distribution, in $\ell^1$, to the Poisson–Dirichlet law with parameter one. In particular if $Q_{\max}$ is the largest such prime, or one for an empty list,
```math
       \Pr\{Q_{\max}\le e^{uB}\}\longrightarrow \rho(1/u)
                   \qquad(0\lt u\le1),                                  \tag{2}
```
where $\rho$ is the Dickman function. Thus a fraction tending to $\ln 2$ of the word pairs have a separating prime above $e^{B/2}$, and a fraction tending to $-\ln(1-\eta)$ have one above $e^{(1-\eta)B}$ for each fixed $0<\eta<1/2$. The median of $\ln Q_{\max}$ divided by $B$ therefore tends to $e^{-1/2}$, since the upper tail equals $-\ln u$ on $[1/2,1]$. The scale $B\sim nH$ can be sublinear in $n$. The equivalent Lehmer test requires primes with logarithm bounded below by an absolute positive multiple of $n$. [Poisson–Dirichlet and Dickman laws for prime factors](https://arxiv.org/abs/1401.1553) · [The fixed-exponent two-prime test](when-one-pair-of-binary-words-separates-two-prime-cycles.md#a-single-collision-in-a-second-prescribed-prime-cycle)

## Prime ideals on the logarithmic scale of the word

Let $K=\mathbb Q(\alpha)$ and consider degree-one prime ideals of its maximal order at rational primes coprime to the discriminant of $P$. These ideals correspond bijectively to pairs $(q,y)$ with $P(y)=0\bmod q$ at those primes. For every fixed $0<a<b$ one has
```math
       \sum_{e^{aB}\lt N\mathfrak p\le e^{bB}} \frac1{N\mathfrak p}
                          \longrightarrow\ln(b/a),                       \tag{3}
```
where the sum uses this list. Indeed $d\ln n=o(nH)$ by the weak consequence $1/H\ll (1+d)^2$ of Dobrowolski, so $B\sim nH=n^{1-o(1)}$. The field and polynomial discriminants are bounded by $d^d e^{(2d-2)H}$ using the power-basis Vandermonde determinant. At $X\in[e^{aB},e^{bB}]$ the ratio $\ln X/\ln(|\Delta_K|d^d)$ tends to infinity uniformly. For a possible real exceptional zero $\beta$, the lower bound $1-\beta\gg\exp[-C d\ln(2d)]$ yields $(1-\beta)\ln X\to\infty$ uniformly. Hence the prime-ideal asymptotic for the trivial extension $K/K$ is $`\pi_K(X)=(1+o(1))\mathop{\mathrm{Li}}(X)`$ uniformly here. Ideals of higher residue degree contribute at most $d\sqrt X$ to that count. The excluded rational primes all divide the polynomial discriminant and lie below $e^{aB}$ eventually. Partial summation gives (3). [Thorner–Zaman, Corollary 1.2 and (1.4)](https://arxiv.org/pdf/1803.02823) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Write $\pi_0=\Pr(Z=Z')$. At each nonzero integral ideal $I$ of norm $Q$, Cauchy–Schwarz on the residue probabilities gives
```math
             \Pr(Z\ne Z',\ Z-Z'\in I)\ge Q^{-1}-\pi_0 .                 \tag{4}
```
This holds for products of distinct prime ideals, including those above the same rational prime. For the fair native word, $\pi_0\le\max_z\Pr(Z=z)\le e^{-n I(H)}$, with $`I(s)=v\mathop{\mathrm{arctanh}}(v)-s`$, $v=\sqrt{1-e^{-2s}}$. Differentiation shows $`I'(s)=(1-v^2)\mathop{\mathrm{arctanh}}(v)/v\ge e^{-2s}`$. Thus $I(H)/H\ge (1-e^{-2H})/(2H)\ge (1-e^{-0.8})/0.8>2/3$, using $H<0.4$ and monotonicity of the last average. It follows that $\pi_0 e^{2B/3}=o(1)$. Apply (4) to each prime ideal with $B/2<\ln N\mathfrak p\le 2B/3$, obtaining at least $(1-o(1))/N\mathfrak p$ uniformly. A nonzero difference can belong to at most one such ideal since distinct ideals on the list are comaximal and their product norm would exceed $e^B$. Summing (3) proves (1). [Native maximum-atom bound](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

There is a stronger lower probability at a smaller fixed fraction of the log scale. Put $H_0=(25/44)\ln2$ and $`b_*=I(H_0)/H_0=0.7748277\ldots`$. For every fixed $`0<a<b<b_*`$,
```math
   \liminf\Pr\{Z\ne Z',\ \exists\,(q,y):\ P(y)=F(y)=0\bmod q,                               e^{aB}\lt q\le e^{bB}\}\ge b-a.          \tag{6}
```
Indeed $`I'(s)=(v^{-1}-v)\mathop{\mathrm{arctanh}}(v)`$ decreases with $v$ and with $s$, since the derivative in $v$ is $`1/v-(1+v^{-2})\mathop{\mathrm{arctanh}}(v)<0`$. Thus $`I(H)/H\ge b_*`$. Weight (4) by $\ln(N\mathfrak p)/B$ over the interval. Partial summation in (3) gives the weight $(b-a)-o(1)$ in expectation. The total weight for each nonzero difference is at most one, proving (6). For example, at least $3/4-o(1)$ of all fair pairs have a separating prime between $e^{0.01B}$ and $e^{0.76B}$. The two constants in this example use only the displayed elementary formula for $`b_*`$.

## From simultaneous collisions to the ranked list

In fact take any common law of two independent native binary endpoints for which $-\ln\pi_0\ge(1-o(1))B$. Fair words satisfy this along $H\to0$ since $I(H)/H\to1$. Include each *distinct* prime ideal from (3) dividing $Z-Z'$ once, if $Z\ne Z'$. Their normalized log norms have sum at most one. For fixed disjoint closed intervals $[a_i,b_i]\subset(0,1]$, $1\le i\le k$, with $\sum_i b_i<1$, let $N_i$ count listed points there. The product $\prod_i N_i$ counts choices of pairwise distinct ideals. Each tuple has product norm $Q\le e^{B\sum_i b_i}$. By (4) its simultaneous appearance has probability at least $(1-o(1))/Q$, uniformly. Hence
```math
              \liminf\mathbb E\prod_{i=1}^k N_i
                       \ \ge\ \prod_{i=1}^k\ln(b_i/a_i).               \tag{5}
```
These are the lower multi-intensities in the Arratia–Kochman–Miller criterion for Poisson–Dirichlet convergence with parameter one. Together with the deterministic total-mass bound they give convergence of the decreasing ideal list in finite-dimensional distributions. The limit sums to one almost surely. Bounded total mass then gives tightness of the $\ell^1$ tails by first retaining a fixed number of leading coordinates and then increasing that number. It follows also that the expected mass missing from the ideal list tends to zero. Missing mass includes repeated ideal factors, higher residue degrees, primes dividing the discriminant, and $1-\ln |N(Z-Z')|/B$ when the difference is nonzero. [Arratia, Kochman and Miller, Lemma 2](https://arxiv.org/pdf/1401.1555)

The limiting positive coordinates are almost surely distinct. Thus at any fixed positive cutoff the probability that two listed ideals above the same rational prime both occur tends to zero, by joint convergence of the finitely many leading coordinates. Below a cutoff tending to zero the expected total mass tends to zero by the same tail argument. Replacing the list of marked prime ideals by one entry per rational prime consequently has vanishing $\ell^1$ cost in probability. At a rational prime dividing the polynomial discriminant, a root at which the words agree still gives a degree-one maximal ideal of the power order containing $F(\alpha)$. Its characteristic divides $N(F(\alpha))$ by the resultant. All such rational primes together contribute at most $`\ln|\mathop{\mathrm{disc}}P|/B=o(1)`$ to the normalized list. This proves (2) for actual prime cycles.

The same proof gives an unconditional fixed-source instance of the full law. For any Salem number $1<\alpha<2$, sample each of the two words by choosing a distinct native endpoint uniformly, then using one binary representative of it. The real subset sums have gaps at most one. The supports at consecutive widths are the union of the previous support and its translate by $\alpha^j$, and their two convex hulls overlap or are separated by at most one since $\alpha^j-\sum_{i<j}\alpha^i\le1$. Thus $\ln |S_n|\ge n\ln\alpha-O_\alpha(1)$. Here $H=\ln\alpha$ and $B=nH+O_\alpha(\ln n)$, so the endpoint collision probability $1/|S_n|$ meets the hypothesis of (5). This applies in particular to Lehmer's degree-ten Salem number, with uniform sampling of distinct primary labels whenever the primary word partition is faithful.

## Joint equidistribution of the original word in random secondary cycles

Under the collision-entropy hypothesis of (5), take any fixed disjoint exponent intervals $[a_i,b_i]\subset(0,1]$ with $\sum_i b_i<1$. In each window independently choose a good degree-one prime ideal with probability proportional to $1/q_i$. This is a distribution on prime and root pairs. Then the law of the **same** ordinary endpoint modulo their product is jointly close to uniform in mean chi-square distance:
```math
      \mathbb E_{(q_i,y_i)}\left[
        (q_1\cdots q_k)\sum_z
             \left(\Pr((Z(y_i))_{i=1}^k=z)-\frac{1}{q_1\cdots q_k}\right)^2
                           \right] \longrightarrow0.                    \tag{7}
```
Here $Z(y_i)$ reads any representative word at that root; the corresponding quotient of the maximal order is the indicated product of prime fields. The same conclusion holds in mean total variation by Cauchy–Schwarz.

Indeed $\prod_i N_i$ is bounded by $\prod_i(1/a_i)$ and its discontinuities have zero probability in the limiting process. Thus its expectation in (5) converges to the Poisson–Dirichlet factorial moment, which is exactly $\prod_i\ln(b_i/a_i)$ in this simplex. For each tuple the exact collision probability, with equality at the primary removed, is $(1+\chi^2)/Q-\pi_0$, where $Q=q_1\cdots q_k$. The summed diagonal correction tends to zero since $Q\pi_0=o(1)$ uniformly and the total weight $\sum 1/Q$ is bounded by (3). Subtract the reciprocal product weights, whose total already tends to that same factorial moment, then normalize to get (7). [Poisson–Dirichlet multi-intensity, equation (20)](https://arxiv.org/pdf/1401.1555)

## Holding the first word fixed

The prime-factor limit also holds for a typical individual first word. More precisely, under the collision-entropy hypothesis, draw $Z_0$ once and keep it fixed while drawing $Z'$ independently. The conditional distribution of the ranked collision-prime list converges in probability over $Z_0$ to the same Poisson–Dirichlet law. In particular for all but a vanishing proportion of first words, the probability over the second word of a separating prime above $e^{B/2}$ approaches $\ln2$ (in the sense of convergence in probability).

For an ideal tuple from (7), let $Q$ be its product norm, let $u$ be uniform on its quotient, and write $R=Q\mu_I$ for the density of the word reading. When the anchor is sampled from the word law,
```math
   \mathbb E_{Z_0}|R(Z_0\bmod I)-1|=\mathbb E_u[R|R-1|]
                     \le \sqrt{\chi^2(1+\chi^2)} .
```
The mean over the ideal tuples tends to zero by (7), using $\sqrt{x(1+x)}\le\sqrt x+x$. After multiplying by the bounded total reciprocal weight, the conditional expected product of counts in (5) differs from $\prod_i\ln(b_i/a_i)$ by a quantity tending to zero in $L^1$ over $Z_0$. In this calculation the diagonal subtraction is $\Pr(Z'=Z_0\mid Z_0)$ per tuple. Its mean is $\pi_0$, so the sum is $o(1)$ by the same strict simplex inequality. Every subsequence has a further subsequence along which these conditional moments converge almost surely for all disjoint rational closed interval tests simultaneously. Inner approximation by rational intervals supplies the lower bounds for all tests. Apply the same convergence criterion to those conditional laws and the bounded-mass tail argument, including the removal of repeated rational primes. This proves convergence in probability of the conditional laws.

For finitely many independent sampled endpoints indexed by the vertices of any fixed finite tree, the ranked lists for all edge differences converge jointly to **independent** Poisson–Dirichlet lists. For a bounded continuous function of the list on a leaf edge, conditioning on all remaining vertices replaces the function by its conditional expectation given the adjacent endpoint. That expectation approaches its constant limit in $L^1$ because it is bounded. Remove the leaves in succession to get factorization for products of bounded continuous functions. Individual tightness gives joint tightness and proves the assertion.

## Prescribing secondary primes before sampling the pair

Fix $\epsilon>0$ and prescribe any product $I$ of distinct degree-one prime ideals at good rational primes, with $\ln N I\le(1-\epsilon)B$. This can be a single preassigned secondary prime and root. Assume the native maximum atom has negative logarithm at least $(1-o(1))B$, as for the fair law along $H\to0$ or uniform distinct endpoints at a fixed Salem source. Draw one word to select its residue $r$ modulo $I$. Then sample two independent words conditional on that same residue. In probability over the choice of $r$, these two words have different primary values with probability $1-o(1)$. The additional rational primes giving separating pairs, excluding rational primes dividing $N I$, have the full limit (2) on the remaining log scale
```math
                               L=B-\ln N I .
```
This conditional convergence holds for every sequence of prescribed ideals meeting the displayed size bound. It applies deterministically in any most probable residue as well.

To prove this, write $m(r)$ for the probability of the joint reading. There are at most $N I$ readings. Those with $m(r)<e^{-\sqrt L}/N I$ have total probability at most $e^{-\sqrt L}$. In any other fiber the conditional maximum atom is at most
```math
                 \frac{e^{-(1-o(1))B}}{m(r)}
                           \le e^{-L+o(L)}
```
since $L\ge\epsilon B$. Every nonzero difference in this fiber is divisible by $I$, and the integral ideal $(Z-Z')I^{-1}$ has log norm at most $L$. Apply (4) in the conditional law to products of additional prime ideals coprime to $I$, whose divisibility of the difference equals divisibility of that residual integral ideal. In (3) with $B$ replaced by $L$ one can omit all prime ideals above rational primes dividing $N I$. At any fixed positive lower cutoff $a$, there are at most $B/(aL)$ such rational primes above $e^{aL}$, each with at most $d$ prime ideals and weight at most $e^{-aL}$. The proof of (5) and the passage to distinct rational primes now apply with $L$ in place of $B$. The estimates are uniform over the indicated fibers. In particular a pair of words already forced to agree at the prescribed readings has an additional separating prime above $e^{L/2}$ with conditional probability tending to $\ln2$.

Finally (6) gives a positively weighted finite formulation. Use the primary selector with block length $\lceil\ln n\rceil$. **Lehmer is equivalent to the existence of a fixed $c>0$ for which at least three quarters of independent fair word pairs have different primary values and share some secondary reading at a prime $q>e^{cn}$, at infinitely many widths.** The secondary tests use roots of the recovered polynomial and are finite, for instance $q\le p$ at large widths by the selected height cap and (2) of the two-prime note. If Lehmer holds then $0.01B\ge cn$ eventually at some $c>0$. Use $a=0.01$, $b=0.765$ in (6) to obtain a strict limiting margin over three quarters. If it fails then on this selector $H\to0$ and $B=o(n)$, which excludes every such prime for every nonzero difference. The moving scale in (1) is unconditional, while the constant positive $c$ remains open.
