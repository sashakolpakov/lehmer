# The threshold for a prescribed central bit and its square

## One test using only a multiplier and its square

Take an odd $n$-bit prime $p$ and put $b=\lfloor(n-1)/2\rfloor$. Use the interval $I=[-b,n-1-b]\cap\mathbb Z$. For a set $A$ of nonzero positions in $I$, write

~~~math
       C_y(A,z)=\#\left\{B\subseteq A:
                         \sum_{i\in B}y^i=z\bmod p\right\},\qquad
       O_y(A)=2^{-|A|}\sum_{z\bmod p}\min(C_y(A,z),C_y(A,z-1)).
~~~

Thus $O_y$ is the fraction of subsets that can be paired injectively with subsets having sum greater by one in the prime cycle. Negative exponents use the inverse of $y$. Equivalently, work on the first $n$ powers and test translation by $y^b$.

For $0<q<1/2$ sample each allowed position independently with probability $q$. Use the **same mask** for both multipliers. Let $D_n(q)$ be the maximum

~~~math
               \mathbb E\,[O_x(A)-O_{x^2}(A)]                         \tag{1}
~~~

over $n$-bit primes and $x$ of order greater than $p^{1/3}$, taking zero for an empty list. Optionally impose both restrictions below.

* Disallow every nonzero signed relation on at most $R(q)$ sites of $I$ at either multiplier, where $R(q)$ is any prescribed finite positive integer for each $q$.
* Before sampling, exclude the positions with $0<|i|\le\lfloor C/q\rfloor$, for any fixed $C>0$.

**Theorem.** With or without these restrictions,

~~~math
 \boxed{\displaystyle
 \lim_{q\downarrow0}\limsup_{n\to\infty}D_n(q)
       =\lim_{q\downarrow0}\liminf_{n\to\infty}D_n(q)
       =\begin{cases}
         0 &\text{under uniform exponential growth},
         \\ 1 &\text{if uniform exponential growth fails}.
       \end{cases}}                                                  \tag{2}
~~~

Uniform growth means that at every sufficiently large $n$-bit prime and every multiplier of order at least $n$ the first $n$ powers have at least $e^{cn}$ ordinary binary subset sums for some absolute $c>0$.

The two outcomes can even be distinguished by taking the probability of $O_x(A)>3/4$ and $O_{x^2}(A)<1/4$ in place of the expectation. One may also take a uniform sample of size $\lfloor qn\rfloor$ from the allowed positions. Thus it would suffice to bound this probability by, say, $9/10$ for all eligible inputs at arbitrarily small fixed $q$ and arbitrarily large bit lengths for each of them. The upper bound remains open.

In the [comparison at a growing power](when-one-power-becomes-hard-to-detect-in-random-order.md#a-comparison-on-the-same-permutation) the stride had to grow to separate the two stopping times by more than the unspecified constants. The central location gives an exact threshold and permits the fixed stride two here.

## The individual transition inside a long word

Consider a sequence of nontorsion algebraic units $\theta$ of degree $d$, with

~~~math
    H=\ln M(\theta)\to0,\qquad d\ln(6n)=o(nH),\qquad L=\ln2 .
~~~

Use an interval of length $n$. The test position $i$ is at distance at least $\eta n$ from both ends for some fixed $\eta>0$. Keep the other positions independently with probability $q$ and use the exact sum in the number field. Let $V_i$ be the total variation distance of its binary sum law from the law translated by $\theta^i$, given the mask. This is one minus the overlap. Then, for $q/H\to a\in(0,\infty)$,

~~~math
        V_i\xrightarrow{\Pr}
                \begin{cases}
                    1 & aL<1,
                    \\ 0 & aL>1.
                \end{cases}                                         \tag{3}
~~~

The first case holds even at the endpoints. Both cases transfer to a reduction preserving the labeled binary partition of the original $n$ positions, since all comparisons use binary words there with opposite bits at $i$. In particular the auxiliary intervals used below can be taken in characteristic zero.

### From masked entropy to a derivative

For an interval of length $l$ denote by $F_l(q)$ the expected entropy in nats of the fair binary sum on a density-$`q`$ mask of the whole interval. For any $l\asymp n$,

~~~math
              F_l(q)/(lH)\longrightarrow \min(aL,1).                 \tag{4}
~~~

Indeed, the [largest fiber bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) lower bounds the entropy on a uniform mask of size $k$ by $\min(kL,lH)-o(lH)$ with probability tending to one, uniformly along a permutation. The random mask size divided by $lH$ converges in probability to $a$. The matching upper bounds in expectation are $lqL$ and $lH+d\ln(5l)$, the latter by packing in the embeddings.

Write $J_{l,j}(q)$ for the expected mutual information of a fair bit at offset $j$ in the sum of that bit's contribution and the independent binary sum on the other retained sites, with the mask known. Then

~~~math
                 F_l'(q)=\sum_{0\le j\lt l} J_{l,j}(q).                 \tag{5}
~~~

Indeed differentiating in one inclusion probability gives the entropy gain from the extra bit, equal to this information. Each summand decreases weakly with $q$ by coupling masks and adding independent noise. Thus $F_l$ is concave. Compare the derivative at $q$ with the two secants to $q\pm\delta H$, choosing $\delta>0$ so all three limiting arguments stay on one linear piece in (4). This gives

~~~math
              \frac{F_l'(q)}l\longrightarrow
                  \begin{cases}
                       L &aL<1,
                       \\ 0 &aL>1.
                  \end{cases}                                       \tag{6}
~~~

### Turning an average into a statement at a chosen position

Below the cutoff take $l=2n$. Embed the original interval in this longer one in each of the $n+1$ possible ways. Its site $i$ occurs at $n+1$ different offsets. For each offset the longer experiment has information at most $J_{n,i}(q)$, by rescaling and adding independent noise. The sum of all deficits from $L$ on the longer interval is $o(n)$ by (6). Hence $J_{n,i}(q)\to L$.

Above the cutoff take $l=\lfloor\eta n\rfloor$. Each of the $l$ offsets can be placed at $i$ with the entire shorter interval in the original one, so $J_{n,i}(q)\le F_l'(q)/l\to0$.

For a fixed mask, total variation equals the expected absolute posterior sign mean. The divergence at posterior mean $u$ is

~~~math
      \psi(u)=\tfrac12((1+u)\ln(1+u)+(1-u)\ln(1-u)).
~~~

This even convex function lies between $u^2/2$ and $L|u|$. Thus

~~~math
        \tfrac12\mathbb E V_i^2\le J_{n,i}(q)\le L\mathbb E V_i .
~~~

This proves (3). The estimates hold uniformly in the stated positions. This is a bound on each failure probability, with no assertion that every position passes simultaneously.

### The endpoint retains information

At the first or last position, denoted by $e$, the exact limit is

~~~math
                    J_{n,e}(q)\longrightarrow\min(L,1/a).            \tag{7}
~~~

In fact $F_l(q)-F_{l-1}(q)=qJ_{l,e}(q)$ by conditioning on inclusion at the chosen end. The increments decrease with $l$ by adding sites at the other end. Squeeze the increment at $n$ between the average increments on $[\lfloor n/2\rfloor,n]$ and $[n,2n]$. By (4) both divided by $q$ tend to the claimed limit. In particular at fixed $a>1/L$ the expected distance at an endpoint is at least $1/(aL)-o(1)$, whereas at the center it tends to zero.

### Sampling a fixed size and allowing changes

For a uniform $k$-set with $k/(nH)\to a$ away from the cutoff, (3) still holds. Couple by a common permutation with the two independent-inclusion laws of rates $(a\pm\delta)H$ by drawing their sizes independently of the permutation. With probability tending to one their sizes bracket $k$, and $V_i$ decreases under enlarging the mask. The same squeezing using the continuous right side of (7) proves that endpoint limit at fixed size as well.

Conditioning a density-$`q`$ mask to omit any prescribed $O(1/q)$ sites leaves (3) valid since the conditioning event has probability bounded below. For a fixed size apply the permutation argument on the remaining sites, whose number is still $n-o(n)$.

Above the cutoff one can also delete any fixed number $s$ of sites **after seeing the mask**. Choose a fixed $\epsilon>0$ and thin independently to a slightly smaller density still above the cutoff. If there exists a deletion of at most $s$ sites giving $V_i>\epsilon$, choose one by a fixed rule. With conditional probability at least the thinning removal probability to the power $s$ the thinning removes all these sites, so the thinned mask also has $V_i>\epsilon$. Apply (3) to that mask. This proof permits a uniform original size as well by first coupling from a slightly smaller independent-inclusion mask. Existence of a successful deletion is decreasing under enlargement. Below the cutoff any deletion can only improve (3).

With no exclusions, use the [random stopping time](when-one-power-becomes-hard-to-detect-in-random-order.md#a-stopping-time-in-the-prime-cycle) $T_i$ at this site. The fixed-size result gives

~~~math
                        \frac{T_i}{nH/L}\xrightarrow{\Pr}1 .          \tag{8}
~~~

This convergence holds in every fixed positive moment. Indeed the largest number $m$ of positions with distinct binary sums satisfies $m\le(nH+d\ln(5n))/L$. The exponential late tail of the stopping time gives uniform integrability of all fixed positive powers. In a field the [nonzero translation argument](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) still applies since multiplication by any nonzero scalar is injective, and the late-tail argument only needs translation of intervals and rescaling.

## Proving the two outcomes at the square

Under uniform growth the binary Sauer bound gives $m\gg n$ at $x$ and $x^2$, since both have order at least $n$ for all large $n$. Hence the [any-shift estimate (4)](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) bounds each expected overlap by $O(q)$ uniformly. At fixed sample size use (4) with density $2q$ and monotonicity, since at least $\lfloor qn\rfloor$ positions are then selected with probability tending to one for fixed $q$. This proves the zero alternative in all versions.

If uniform growth fails, fix a small $q>0$. Apply [the prescribed-scale construction](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations) with the desired $R(q)$ and strides one and two. In that construction choose the exponent $t$ so the log measure $H$ of the resulting unit satisfies

~~~math
                  \tfrac23 qL\le H\le\tfrac34 qL .
~~~

This narrower interval still contains $\gg_q 1/h$ candidate exponents at original log measure $h$, whereas only $O_{R(q)}(1/\sqrt h)$ are excluded. The square has log measure $2H$. For each sufficiently large $n$ a positive proportion of the $n$-bit primes admit the required reduction $x$ with both binary partitions preserved. Translating the index interval does not affect a partition. The proportion and required bit length may depend on $q$.

Apply (3) at the center. The densities satisfy $qL/H\ge4/3$ and $qL/(2H)\le3/4$. Hence as $q$ tends to zero after taking large bit lengths, $O_x\to1$ and $O_{x^2}\to0$ in probability. More explicitly, if the lower limit in (2) failed to be one along some $q_j\downarrow0$, choose the units first at each $q_j$ and then arbitrarily large violating lengths $n_j$ such that $d_j\ln(6n_j)\le n_jH_j/j$ and the reductions exist. Pass to a subsequence on which $q_j/H_j$ converges. Equation (3) gives the contradiction, including with the permitted exclusions or a fixed sample size. The same reasoning applies to the probability version and proves (2).

The construction also gives $T_{x^2}/T_x\to2$ in probability at the center, using the same permutation and the same order of limits, by (8). More generally one may require $T_{x^j}/T_x\to j$ for every member of any fixed finite list of strides, by requiring degree preservation and simultaneous reduction on that list as in the prescribed-scale construction. This last conclusion uses the ordinary stopping times with no exclusions.
