# Escape speed and binary growth at growing roots of one unit

Fix a nontorsion algebraic unit $\beta$ of degree $d$ and logarithmic Mahler measure $H<\ln2$. Write $P$ for its monic minimal polynomial and $n=\lfloor\log_2p\rfloor$. In the prime graph the signed generators are $1,y,\ldots,y^{n-1}$ and their negatives. The walk holds with probability one half and otherwise chooses a uniform signed generator.

There is a constant $c_\beta>0$ and a set of primes of relative natural density one on which the following holds simultaneously for every $b\le c_\beta n$ and every root $y$ of $P(T^b)$ modulo $p$. Choose a rational irreducible factor of $P(T^b)$ reducing to zero at $y$, and a complex root $\alpha$ of that factor with $\alpha^b$ conjugate to $\beta$. Every return of coefficient one-norm at most $2n$ at $y$ is also a return at $\alpha$. Consequently the distances of **all** walk endpoints at times through $n$ agree with their distances at the chosen algebraic root.

For full-degree radicals, meaning $[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]=b$, the normalized expected distance therefore tends to the speed $v(\beta)$ whenever $n/b\to\infty$. This permits the algebraic degree to grow faster than $n/\ln n$. For a fixed Salem number $\beta$ below two, the resulting limit has the near-one asymptotic $v(\beta)\sim H/\ln(1/H)$ when the width limit is taken first. [Fixed-source speed theorem](the-leading-escape-speed-at-salem-numbers-near-one.md)

## Counting native values before excluding primes

In the ring $\mathbb Z[\beta][T]/(T^b-\beta)$ group the sites by their indices modulo $b$. Lane $a$ consists of $m_a$ consecutive powers of $\beta$ multiplied by $T^a$, with $\sum_a m_a=n$. This ring maps onto the native word readings at each chosen $\alpha$, after identifying conjugates. Suppose the total coefficient cost in a lane is $l$. At every embedding the corresponding sum has absolute value at most $l\max(1,|\sigma\beta|)^{m_a}$. Packing the fixed lattice $\mathbb Z[\beta]$ in the box of all embeddings gives at most $C_\beta(1+l)^d\exp(Hm_a)$ lane values. To see the uniformity, enlarge each real coordinate radius by the diameter of a fixed fundamental cell and count by volume, using both real coordinates of each complex place.

There are $\binom{2n+b}{b}$ possible lane-cost vectors of total at most $2n$. Also $\prod_a(1+l_a)\le(1+2n/b)^b$. The number of distinct formal readings of cost at most $2n$ is therefore bounded by

```math
      \exp(Hn)\left[eC_\beta(1+2n/b)^{d+1}\right]^b .
```

In each dyad $2^n<p<2^{n+1}$ choose one original representative polynomial for each formal reading. For any factor with root $\alpha$, each nonzero representative value contributes at most $O_\beta(1+b\ln(2n)/n)$ primes in the dyad, since its absolute norm is at most $(2n)^{bd}\exp(nH)$. Here $M(\alpha)\le M(P(T^b))=M(P)$. Reduction to $y$ sends every representative to the same residue as all the original words at its formal reading.

Taking $c_\beta$ small makes the logarithm of the bracketed contribution times $b$ at most $(\ln2-H)n/2$ for all $b\le c_\beta n$. The number of factors and the number of exponents in this range are polynomial in $n$. The exceptions across them total $o(2^n/n)$ per dyad, even after multiplying by any fixed power of $n$. This proves the simultaneous return statement. Both any walk of length at most $n$ and a shortest representation of its prime endpoint have cost at most $n$, so equality of distances follows by subtraction.

For a full-degree radical the native additive order is the direct sum of its $b$ lanes. Shortest-path lengths add exactly over the lanes. Poissonize the total number of steps to have mean $n$, keeping the holding probability and step law. Each lane then has an independent Poisson number of steps of mean $m_a$. If $a_j$ is the expected distance for this Poisson walk at width $j$ on $\beta$, the expected distance at the radical is exactly $\sum_a a_{m_a}$. The subadditive limit $a_j/j\to v(\beta)$ and the $O(\sqrt n)$ cost of restoring fixed time prove the assertion even when $b$ varies. At bounded lane lengths this same formula retains the finite-width expectations. [Limit for the native walk](the-leading-escape-speed-at-salem-numbers-near-one.md#a-limit-and-its-prime-transfer)

## Binary support up to exponents of order a power of the prime

Now let $\beta$ be a real Salem number below two. Write $k$ for the largest positive integer dividing the unit class of $\beta$ in the free abelian group $\mathcal O_{\mathbb Q(\beta)}^\times$/torsion. For each fixed $0<\gamma<1/2$, on a density-one set of primes,

```math
  |S_n(y)|\ \ge\ p^{\,\min\{\log_2(\beta)/k,\,1-2\gamma\}-o(1)}
        \qquad (1\le b\le p^\gamma,\ P(y^b)=0).
```

Here $S_n(y)$ is the original binary support. The error tends to zero uniformly over all the stated $b,y$ for the fixed source. When $P(T^b)$ is irreducible the factor $k$ in the first exponent can be replaced by one. For all $b\ge kn/d$ the lower bound is $p^{1-2\gamma-o(1)}$, also for reducible polynomials.

To see the native estimate, write $\alpha^b=\beta$ up to conjugation, $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$, and $\xi=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}(\alpha)$. Then $\xi^b=\beta^e$, so $b\mid ke$ by taking coordinates of unit classes. The first $e$ lanes are independent over $\mathbb Q(\beta)$. In each lane of length $m$, greedy subtraction of powers of $\beta$ sends every integer in $[0,\beta^m)$ to a binary sum with downward error below one. Each power is used at most once since $\beta<2$. These outputs are distinct. The first $e$ lanes are at least as long on average as the full collection, hence the native support is at least $\beta^{ne/b}\ge\beta^{n/k}$. In the irreducible case $e=b$. If $b\ge kn/d$, the degree $de$ is at least $n$ and all $2^n$ native words are distinct.

For the finite-prime transfer one may work directly with a distribution uniform on one binary representative per distinct native reading, separately at each rational irreducible factor $Q$ of $P(T^b)$. Write $U_Q$ for its native support size and $f=\deg Q$. Two independent draws have native collision probability $1/U_Q$. For two distinct native readings the number of primes in the dyad where their reductions agree at **any** root of $Q$ is at most $O_\beta(1+f\ln(2n)/n)$ by the norm bound. After averaging the pairs, this bounds the sum over primes of the excess collision probabilities, taking the worst root at each prime.

For $b\le kn/d$ the total of these excesses over all $b,Q$ is polynomial in $n$. For the remaining $b\le2^{(n+1)\gamma}$ it is $`O_\beta(2^{2\gamma n}\mathop{\mathrm{poly}}(n))`$, since the factor degrees for a given $b$ sum to $bd$. Markov's inequality, for example with an additional factor $\exp(\sqrt n)$ over the mean per dyadic prime in each range, discards $o(2^n/n)$ primes. At every remaining prime the collision probabilities are bounded by $1/U_Q+2^{-n+o(n)}$ in the small range and $2^{-n}+2^{-(1-2\gamma)n+o(n)}$ in the large range. Their reciprocals bound the original support from below. This argument permits a prime to split in any way.

The rate in the first term depends on the chosen algebraic unit. The count supplies a uniform positive exponent over its growing roots. A positive exponent independent of the source remains the requirement in Lehmer's conjecture.
