# When one pair of centered subset sums uses many sites

Let $n=\lfloor\log_2 p\rfloor$, $x\in\mathbb F_p^\times$, and let $S_n(x)$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$. Suppose two subsets $`A,B\subseteq\{0,\ldots,n-1\}`$ give the identity
```math
          \sum_{i\in B}(1-x^i)=x^q\sum_{i\in A}(1-x^i),
          \qquad  q\ge1,\qquad |A|+|B|\ge\eta n,\quad 0<\eta\le2.       \tag{1}
```
In particular the weights in this test are the actual numbers of occupied sites. On a single density-one set of primes, for all sufficiently large $p$, all such pairs and $1\le q\le n^2$, put $W=q+1/\eta$. There are absolute positive constants $c,C$ such that at least one of the following holds:
```math
    \varphi(\mathop{\rm ord}_p(x))\le C W\ln(2W),\qquad
    \frac{\ln|S_n(x)|}{n}\ge
        c\left(\frac{\ln\ln(4+W)}{\ln(4+W)}\right)^3 .                 \tag{2}
```
In particular, at growing orders and any fixed $q$, a single pair of centered sums using a positive fraction of the sites forces an exponential number of ordinary subset sums. The comparison includes matches at zero. A quantitative consequence is that when the ordinary growth exponent tends to zero, the total number of matching pairs of binary words at fixed $q$ is only $\exp(o(n))$.

The same calculation controls the probability of a match after translating by $k(1-x)$. When $k/n$ is near one half, the fair match probability pays the ordinary binomial deviation cost for both masks, plus a positive term controlled by $\ln|S_n(x)|/n$. A fixed improvement in that rate at any one nearby proportion is equivalent to Lehmer. [Two-sided rate bound and its quantifiers](#a-two-sided-bound-at-and-near-the-middle-layer)

## Directions at contracting conjugates

Let $y$ be a reciprocal algebraic unit of degree $d$ with $M(y)\le2$, possibly a root of unity. Fold each conjugate outside the unit circle to its inverse complex conjugate and call the resulting list $z_j$. Every entry is still a conjugate. Multiplicity is retained. We have $\sum_j-\ln|z_j|=2\ln M(y)$. Write $b_k=\sum_j z_j^k$. The discriminant estimate at radius one gives
```math
                  \sum_{k\ge1}e^{-k/d}|b_k|^2/k\ll d\ln(2d).            \tag{3}
```
Indeed the logarithmic kernel at $e^{-1/d}$ expands into the sum on the left. The folded separation product is bounded below by the discriminant of the monic minimal polynomial divided by a power of $M(y)$, using $|1-u\bar v|\ge|u-v|$ in the disk before accounting for the outside factors. The $d$ diagonal terms cost at most $d\ln(1/(1-e^{-1/d}))$. [Full discriminant inequality, including the infinite sum](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#fold-the-roots-outside-a-variable-circle)

Take $\sigma=\ln(2d)/d$ and $d$ sufficiently large. If $q\le c_1/\sigma$ with a sufficiently small absolute $c_1$, (3) bounds $|b_q|/d$ by $1/8$. Replacing each $z_j^q$ by its unit direction changes their sum by at most $2q\ln M(y)$. Thus the mean cosine of the powered directions is at most $1/4$. A fixed positive fraction of them have cosine at most $3/4$. Removing all indices with $-\ln|z_j|>C_1/d$, for a sufficiently large absolute $C_1$, leaves at least a fixed positive fraction. At every surviving point $|z_j|^q$ is bounded below by an absolute positive constant. Consequently for every $a,b\ge0$,
```math
                         |b-a z_j^q|\gg a+b.                             \tag{4}
```

At least $c_2/\sigma$ of these conjugates have mutually $\sigma$-separated arguments in radians, with absolute $c_2>0$. To see this, use the nonnegative Poisson kernel $P(w)=(1-|w|^2)/|1-w|^2$ and sum over all folded conjugates:
```math
       \sum_{i,j}P(e^{-\sigma}z_i\bar z_j)
          =d^2+2\sum_{k\ge1} e^{-\sigma k}|b_k|^2\ll d^2 .             \tag{5}
```
The last inequality follows from (3) and $\sup_{k\ge1} k e^{-(\sigma-1/d)k}\ll1/\sigma$. Two surviving directions within circular distance $\sigma$ contribute $\gg 1/\sigma$ since their radii are at least $e^{-C_1/d}$. The number of ordered close pairs is therefore $O(d^2\sigma)$. In the graph connecting those pairs, a random ordering selects a mutually separated set by keeping each vertex earliest in its closed neighborhood. Its expected size is the sum of the reciprocals of neighborhood sizes, at least the square of the number of vertices divided by the number of ordered close pairs. This gives the claim.

For $k$ selected points and any polynomial $U=\sum_{i<n}u_i T^i$, one now has
```math
                         \sum_j |U(z_j)|^2\ll n\sum_{i\lt n}|u_i|^2
                         \qquad(n\ge d).                                 \tag{6}
```
The evaluation matrix has entries $z_j^i$. The diagonal of its row Gram matrix is at most $n$. Off the diagonal the geometric sum has modulus at most $2/|1-z_j\bar z_l|$, which is $`O(1/\mathop{\mathrm{dist}}(\arg z_j,\arg z_l))`$ in circular angular distance, uniformly over radii at most one. Summing around a row costs $O(\sigma^{-1}\ln(2/\sigma))=O(d)$ by separation. The maximum absolute row sum bounds the operator norm of the Gram matrix.

## A finite degree bound from the occupied sites

Suppose (1) holds at the algebraic unit $y$ and write $a=|A|$, $b=|B|$. At every selected point the relation reads $b-a z_j^q=U_B(z_j)-z_j^q U_A(z_j)$ for the two ordinary binary polynomials. By (4), (6) and $|z_j|\le1$,
```math
                k(a+b)^2\ll \sum_j (|U_A(z_j)|^2+|U_B(z_j)|^2)
                             \ll n(a+b).
```
Since $k\gg1/\sigma$, either $q>c_1/\sigma$ or $\eta\ll\sigma$. This proves the uniform estimate
```math
                          d/\ln(2d)\ll q+1/\eta .                        \tag{7}
```
Bounded degrees are absorbed by the constant. Here the absence of repeated sites gives the exact coefficient squared norms $a$ and $b$.

## Transfer to the prime field and count of word pairs

It suffices to work below a small fixed cutoff $|S_n(x)|\le p^{\delta_0}$ with $2\delta_0<1$. On a density-one set the exact-partition sieve gives a marked algebraic unit of degree $d<n$ with $|S_n(y)|=|S_n(x)|$. Keep the cyclotomic labels in the sieve. The native atom bound gives $\ln M(y)\ll n^{-1}\ln|S_n(x)|$ on this branch. Choose the cutoff small enough to force $M(y)\le2$ and reciprocity by Smyth's nonreciprocal gap. This includes the possible linear torsion factors, which can also be disposed of directly by the first alternative of (2). [Partition sieve including torsion and two-record transfer](three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#numerical-exponent-for-three-consecutive-ordinary-sums) · [Native atom and measure bound](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support)

At each retained label choose one representative per pair consisting of a native binary value and its cardinality, at most $(n+1)|S_n(y)|$ records. For each two records and each $q\le n^2$, omit the prime divisors of the norm of their nonzero difference as in (1). Each log norm is polynomial in $n$, as follows by bounding the evaluating polynomial's one-norm by $4n$ and its degree by $n+q$. The subexponential bounded-measure catalogue and the support cutoff cost $X^{2\delta_0+o(1)}$ primes on $X<p\le2X$. At every other small-support mark every comparison lifts with both cardinalities preserved. Applying (7) gives $d\ll W\ln(2W)$. At a torsion label $\varphi(\mathop{\rm ord}_p(x))\le d$. At a nontorsion label Dobrowolski's bound on $\ln M(y)$ and the native atom estimate give (2), including bounded degrees. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For fixed $q$ and any sequence on these primes with growing order and $\ln|S_n(x)|=o(n)$, (2) implies uniformly $|A|+|B|=o(n)$ at every match. The number of ordered matching pairs is at most $\sum_{j\le o(n)}\binom{2n}j=\exp(o(n))$ and at least one. For two independent uniform binary words the match probability is consequently $4^{-n+o(n)}$. In contrast, sampling both centered words at the same multiplier gives collision probability at least $1/((n+1)|S_n(x)|)$ by cardinality grouping and Cauchy–Schwarz. These probabilities concern all representations, with site zero counted in the word.

The argument supplies a sufficient test for growth. Whether high-order multipliers whose centered sums avoid all nonzero pairs of a given short gap have a uniform positive ordinary exponent remains open. [Finite-prime families with isolated centered sums and prescribed ordinary growth](isolation-of-centered-subset-sums-without-changing-the-worst-growth-exponent.md)

## The whole profile under translation by an integer multiple of the drift

Write $G_A(x)=|A|-U_A(x)$ and let $N_q(k)$ count the ordered pairs with
```math
                      G_B(x)-x^q G_A(x)=k(1-x^q).                       \tag{8}
```
On the same type of density-one prime set, along any sequence of growing orders with $\ln|S_n(x)|=o(n)$, for each fixed $q\ge1$ and uniformly over integers $0\le k\le n-q$,
```math
           \frac{1}{n}\ln N_q(k)=2H_{\rm bin}(k/n)+o(1),               \tag{9}
```
where $H_{\rm bin}(u)=-u\ln u-(1-u)\ln(1-u)$ with the continuous endpoint convention. The same upper bound holds for $n^{-1}\ln(1+N_q(k))$ through $k=n$.

For the upper bound add the $n+1$ choices of $k$ to the norm sieve. At a surviving pair (4) holds with $a,b$ replaced by $a-k,b-k$ in absolute value on the right. For like signs use powered directions with cosine at most $3/4$ as above. For opposite signs use those with cosine at least $-3/4$, available in the same proportion since the absolute mean cosine is at most $1/4$. With either choice, (6) gives
```math
               (a-k)^2+(b-k)^2\ll n(a+b)\ln(2d)/d
                    \qquad (q\le c_1 d/\ln(2d)).                       \tag{10}
```
The degree tends to infinity: the growing order forces this if the label is torsion, and on nontorsion labels $\ln M(y)\to0$ forces the same conclusion by finiteness in bounded degree. Thus $a=k+o(n)$ and $b=k+o(n)$ uniformly. The number of such binary choices has the required upper exponent by the binomial bound and continuity of $H_{\rm bin}$ on the closed interval.

For the lower bound take any two weight-$`k`$ subsets $A,C$ of the first $n-q$ sites with $U_A(x)=U_C(x)$ and put $B=C+q$. This gives (8). Counting coincident values by Cauchy–Schwarz gives $N_q(k)\ge\binom{n-q}{k}^2/|S_n(x)|$. It proves (9) uniformly through $k=n-q$, including the endpoints.

## A single central collision probability detects subexponential support

This part holds at every prime. Let $q=1$, $k=\lfloor(n-1)/2\rfloor$ and $P=N_1(k)/4^n$. For any sequence of prime-field multipliers,
```math
                     -\ln P=o(n)\quad\Longleftrightarrow\quad
                          \ln|S_n(x)|=o(n).                              \tag{11}
```
One implication follows from the preceding central binomial lower bound. For the reverse direction let $\mu$ be the ordinary word law, $\rho=\sum_t\mu(t)^2$, and $\nu$ the centered word law. Split $\mu$ into the nonnormalized layers $\mu_j$ for weight $j$. Then $\nu(t)=\sum_j\mu_j(j-t)$ and Cauchy–Schwarz gives $\sum_t\nu(t)^2\le(n+1)\sum_{t,j}\mu_j(t)^2\le(n+1)\rho$. Translation and multiplication by $x$ preserve the counting measure, so $P\le(n+1)\rho$. It remains to pass from collision probability to support.

For a direct combinatorial bound, let $s$ be the maximum size of a dissociated sublist of the original powers, so its own binary subset sums are all distinct. Conditioning on the remaining bits gives $\rho\le 2^{-s}$. Choose the lexicographically first binary representative of each endpoint. Any set of positions on which these representatives realize every binary pattern must be dissociated: on a dependent set take a representative realizing the lexicographically later of two equal-sum patterns and replace its restriction by the earlier one. It still represents the same endpoint. The Sauer–Shelah bound for this family therefore gives
```math
          |S_n(x)|\le \sum_{j=0}^s\binom nj,\qquad
             s\le \log_2((n+1)/P).                                      \tag{12}
```
Thus $-\ln P=o(n)$ implies $s=o(n)$ and hence $\ln|S_n(x)|=o(n)$. This proves (11). [Binary representatives, shattering and the cardinality bound](../../solved-conjectures/research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md)

In particular the uniform finite-field growth question can equally be phrased as an exponential upper bound on $P$ on the same eligible primes and multipliers. Equation (9) describes what its failure would force at every other translation on the specified interval. It does not assert that the central upper bound holds.


## Exponential decay away from the central translation

Fix $q\ge1$ and $0<\epsilon<1/2$. On the density-one set above, at sufficiently large primes and orders tending to infinity, there is a uniform $c(q,\epsilon)>0$ such that
```math
       N_q(k)/4^n\le e^{-c(q,\epsilon)n}
       \quad (0\le k\le n,\ |k/n-1/2|\ge\epsilon).                      \tag{13}
```
Equivalently one may require both the prime and the order to exceed a constant depending on $q,\epsilon$. Otherwise take a sequence with prime and order tending to infinity and match probabilities $e^{-o(n)}$. The layer comparison $N_q(k)/4^n\le(n+1)\rho$ applies to all $q,k$, so (12) with that probability in place of $P$ forces $\ln|S_n(x)|=o(n)$. By (9) and its endpoint upper bound, $n^{-1}\ln(1+N_q(k))\le2H_{\rm bin}(1/2-\epsilon)+o(1)<\ln4$, a contradiction. Thus an exponential estimate at every fixed positive distance from the central translation already holds independently of Lehmer's conjecture.

## A two-sided bound at and near the middle layer

Take $q=1$, $h=n^{-1}\ln|S_n(x)|$, $R_k=-n^{-1}\ln(N_1(k)/4^n)$ and $\lambda=k/n$. Put $I(\lambda)=2(\ln2-H_{\rm bin}(\lambda))$. There exist absolute $c,\epsilon_0>0$ and a density-one set of primes such that, for all sufficiently large primes in the set and all $x$ of order greater than $n^2$,
```math
 I(\lambda)+c\frac{h}{\ln(e/h)}
       \ \le\ R_k\ \le\ I(\lambda)+h+O(\ln(n)/n)
       \qquad (|\lambda-1/2|\le\epsilon_0).                             \tag{14}
```
Thus the binomial cost is already a uniform lower bound for the decay rate on an entire fixed interval. The excess above it measures ordinary subset-sum growth.

For the upper bound use the layer construction below (10) with $q=1$ and apply Stirling's bounds uniformly on $1/4\le\lambda\le3/4$. For the lower bound, take the maximum dissociated size $s$ from (12). The binomial bound there gives $s/n\gg h/\ln(e/h)$ when $h>0$, by inversion of the binary entropy bound (and directly if $s\ge n/2$).

First suppose $h$ is at most a sufficiently small fixed constant. The exact unit label exists, is reciprocal, and is nontorsion since the order exceeds $n^2$. At this label $d<n$ and
```math
         h\gg \ln M(y)\gg
             \left(\frac{\ln\ln(4+d)}{\ln(4+d)}\right)^3 .
```
Consequently as $h\to0$ the degree grows faster than every fixed power of $1/h$. Both $\sqrt{\ln(2d)/d}$ and $\ln(n+1)/n$ are then $o(h/\ln(e/h))$, uniformly (use $n\ge d$ for the second term). By (10) every matching pair satisfies $|a+b-2k|\ll n\sqrt{\ln(2d)/d}$.

Change the law of both masks to independent Bernoulli digits of parameter $\lambda$. Their match probability under this law is at most $(n+1)\rho_\lambda$, by the same layer comparison as in (11), now for the biased ordinary collision probability. Conditioning on the other digits, or convolving with their probability law, gives
```math
                       \rho_\lambda\le
                       [\lambda^2+(1-\lambda)^2]^s .
```
Indeed the dissociated sites alone have exactly this squared probability norm, and convolution cannot increase it. The likelihood ratio of the fair pair law to the biased pair law at a given ordered pair is exactly
```math
        \exp[-nI(\lambda)]
             \left(\frac{1-\lambda}{\lambda}\right)^{a+b-2k}.
```
On the matched pairs the log of the second factor is $O(n\sqrt{\ln(2d)/d})$ throughout $1/4\le\lambda\le3/4$. The biased collision bound costs at least a constant times $s$ in the negative log. For sufficiently small $h$ it absorbs both this error and $\ln(n+1)$. This proves the lower estimate on the small-support branch.

For $h$ above that fixed cutoff, the lower bound on $s/n$ and the fair concentration bound $N_1(k)/4^n\le(n+1)2^{-s}$ give a fixed lower bound $c_0>0$ on $R_k$ for all $k$. Choose $0<\epsilon_0\le1/4$ so that $I(\lambda)\le c_0/2$ on the stated interval. Since $h\le\ln2$, reducing $c$ proves (14) throughout the remaining branch.

In particular for any fixed $\lambda_0$ in the interior of this interval, take $k$ nearest to $n\lambda_0$. Lehmer's conjecture is equivalent to the existence of a fixed $\gamma>0$ and a density-one set of primes on which $R_k\ge I(\lambda_0)+\gamma$ for all sufficiently large primes and every $x$ of order above $n^2$. Indeed a uniform positive ordinary growth rate gives that gain by (14). Conversely, the upper inequality forces $h$ uniformly positive. For the arithmetic equivalence, the finite-field theorem implies this ordinary bound under Lehmer (its order cutoff is smaller and the site convention differs by at most one). If Lehmer fails, for each arbitrarily small $H>0$ a fixed nontorsion unit with $\ln M<H$ has at most $O_y(n^{O_y(1)}e^{nH})$ ordinary sums. A positive-density set of its split reductions has order above $n^2$ after discarding prime divisors of the norms of $y^j-1$ through that bound, only polynomially many primes per dyad. This rules out a uniform positive exponent on any density-one set of primes. [Finite-field theorem and fixed-unit count](https://arxiv.org/pdf/1810.13363#page=3)

For moving $\Delta=|k/n-1/2|>0$ tending to zero, (14) gives
```math
             \liminf\frac{-\ln(N_1(k)/4^n)}{n\Delta^2}\ge4 .
```
Here $I(1/2+\Delta)=4\Delta^2+O(\Delta^4)$. If Lehmer holds the ratio tends to infinity. If it fails, on any preassigned density-one set there is a sequence as above with $h\to0$. Taking $k/n$ at distance $h^{1/4}+n^{-1/8}+O(1/n)$ from $1/2$ ensures $h+\ln(n)/n=o(\Delta^2)$. The upper bound in (14) then attains the limiting value four. Neither this equivalence nor the positive, $h$-dependent excess in (14) establishes a uniform gap.
