# A fixed-distance cube bound for balanced subset sums at each prime

For $m\in32\mathbb N$ take four uniformly random disjoint labeled subsets $A,B,C,D$ of $[0,m)$, each of size $m/16$. At a fixed prime $p$ and $x\in\mathbb F_p^\times$ write $r_m(x)$ for the probability of the two equalities $A(x)=B(x)$ and $C(x)=D(x)$, where $A(x)=\sum_{i\in A}x^i$. Write $C_m(x)$ for the ordinary collision probability of two independent fair binary subset sums on all $m$ positions. For any nonempty set of eligible multipliers $X$, put $M=\max_{x\in X}C_m(x)$ and let $Q(p,X)$ be the probability that the four-set test succeeds at some $x\in X$. With absolute positive constants,

```math
    c(M-Ce^{-c'm})_+^2\le Q(p,X)\le C m^2 M^{1/6}.                      \qquad (1)
```

Here $z_+=\max(z,0)$. The lower bound also holds individually at every multiplier with $M$ replaced by $C_m(x)$. It holds for arbitrary prescribed generators of any abelian group. The upper bound for the search over multipliers uses that a nonzero difference polynomial of degree below $m$ has at most $m-1$ roots. All comparisons hold at the prime in question. In particular a subexponential four-set success probability and a subexponential largest ordinary collision probability are equivalent along any sequence of such prime experiments, including prescribed primes.

## The graph on binary words at fixed distance

Let $U$ be a uniform $n$-bit word and produce $V$ by flipping exactly $k=n/4$ uniformly random positions, with $k$ even. The normalized adjacency operator of this graph has a Walsh eigenvalue $\lambda_j=\mathbb E(-1)^{|J\cap S|}$ at each character supported on $|S|=j$, with $J$ the flipped set. Every eigenvalue is at least $-E_n$ with $E_n\le C e^{-c n}$.

Indeed $\lambda_0=1$, $\lambda_1=1/2$, and the recurrence is

```math
             (n-j)\lambda_{j+1}=(n-2k)\lambda_j-j\lambda_{j-1}.
```

To see it, multiply the character by the sum of the $n$ individual signs of $J$, which equals $n-2k$, and average. Induction keeps $\lambda_j/\lambda_{j-1}\ge1/4$ through $j\le n/15$, since $(n/2-4j)/(n-j)\ge1/4$ there. Evenness gives $\lambda_{n-j}=\lambda_j$. Elsewhere form $\min(j,n-j)$ disjoint pairs straddling $S$ and its complement. If any pair is singly occupied, swapping its positions cancels the conditional parity expectation. Before conditioning independent Bernoulli-$`1/4`$ choices to have total $k$, each pair is unsplit with probability $5/8$. Conditioning costs $O(\sqrt n)$, proving the claimed exponential bound.

For any coloring $f$ of the binary cube, let $\rho_f=\sum_z\Pr(f(U)=z)^2$. Applying the spectrum bound to each fiber indicator, retaining its constant Walsh coefficient and summing the squared norms, gives

```math
                      \Pr[f(U)=f(V)]\ge\rho_f-E_n .                     \qquad (2)
```

The same proof works when $k/n$ stays in a fixed compact subinterval of $(0,1/2)$ and $k$ is even. In the recurrence take a ratio smaller than $1-2k/n$ and a sufficiently short positive linear range. The straddling-pair probability then stays uniformly below one.

## The cost of requiring equal sizes

For arbitrary group elements on these $n$ sites, let $S(U)$ be the binary sum and $W(U)$ its Hamming weight. Take independent fair $U,V$ for the moment, and write $\rho$ for $\Pr[S(U)=S(V)]$. Adding the weight to the endpoint coloring gives

```math
                  \rho_{(S,W)}\ge c\rho/\sqrt n.                       \qquad (3)
```

To prove it put $Z=W(U)-W(V)$. Under the conditional law given equal group sums, $\mathbb E e^{s Z}\le(\cosh s)^n$ for every real $s$. Tilting the two words by opposite exponents makes their bit biases $b=e^s/(1+e^s)$ and $1-b$, with normalization $\cosh^{2n}(s/2)$. Their endpoint laws are reflections of one another. By Cauchy–Schwarz their overlap is bounded by the collision of two independent words of bias $b$. For the latter, each signed difference pattern has probability at most $(1+\tanh^2(s/2))^n$ times its fair probability: the per-site zero has that likelihood ratio, while each nonzero sign has ratio at most one. Multiply the factors and divide by $\rho$ to obtain the claimed moment bound. Consequently the conditional variance of $Z$ is at most $n$ by taking the second derivative at zero. Its atom at zero is largest: conditional also on the matching endpoint $z$, it is a difference of two independent, identically distributed integer weights, and Cauchy–Schwarz bounds every shifted overlap by the unshifted one. Chebyshev now puts at least $3/4$ of the mass within $2\sqrt n$ of zero. The maximal atom is at least $c/\sqrt n$, proving (3).

In the fixed-distance experiment, equal weights have probability $b_k=2^{-k}\binom{k}{k/2}\asymp n^{-1/2}$. Given this event the two oriented differences form a uniform pair of disjoint $k/2$-sets. Apply (2) to $(S,W)$ and divide by $b_k$. Thus the probability that this disjoint pair has equal sums is at least $c(\rho-C e^{-c'n})_+$. The factor $n^{-1/2}$ in (3) cancels the cost of imposing equal weights in the distance experiment.

Split the $m$ sites uniformly into two pools of size $n=m/2$, and independently draw a disjoint pair from each pool as above. This produces exactly the balanced four-set law by permutation invariance. Each pool's ordinary collision is at least $C_m(x)$ since adding the independent other pool convolves the endpoint law and cannot increase its squared norm. Conditional multiplication gives the individual lower bound in (1). More generally, **every** subpool of at least $(1/4+\epsilon)m$ positions contains a fraction at least $c_\epsilon(C_m(x)-C_\epsilon e^{-c_\epsilon m})_+$ of matching disjoint pairs of size $m/16$. Use the compact-range distance bound with $k=m/8$. This is uniform under adversarial deletions at a fixed multiplier. For the distinct $x$ in a search, the sum of the individual lower bounds divided by $m-1$ also lower bounds $Q(p,X)$ by counting the roots of the first difference.

## Searching over all multipliers

For a fixed partition $L,R$ let $q_L(x),q_R(x)$ be the two single-pool balanced matching probabilities and $C_L(x),C_R(x)$ the ordinary collisions. A fair word and its $1/2$-correlated copy differ on each site with probability $1/4$. The two orientations each occur at $n/8$ sites with probability at least $c/n$ by the multinomial formula. Conditional on these counts this is precisely the balanced pair law on the pool. Boolean hypercontractivity bounds the unrestricted noise collision by $\sum_z\mu_z^{4/3}\le(\sum_z\mu_z^2)^{1/3}$, with $\mu_z$ the ordinary endpoint law. The latter inequality is Hölder. Thus $q_L(x)\le Cn C_L(x)^{1/3}$ and similarly for $R$. Using independent ordinary collisions in each pool as a sufficient event for collision on the full word gives $C_L(x)C_R(x)\le C_m(x)$. [Small-set expansion on the Boolean cube](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=264)

For each pool, $\sum_{x\in X}q_L(x)\le m-1$, since each realized nonzero difference polynomial has at most $m-1$ roots, and likewise for $R$. Therefore

```math
 \sum_{x\in X}q_L(x)q_R(x)
   \le\max_{x\in X}(q_L(x)q_R(x))^{1/2}
         \left(\sum_x q_L(x)\sum_x q_R(x)\right)^{1/2}
   \le C m^2 M^{1/6}.
```

The union bound and averaging the partition prove (1). The task left by (1) is to control the largest ordinary collision for powers at an eligible multiplier. The estimates by themselves give no width-independent positive exponent for that quantity. [Four-set Lehmer equivalence](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md)

At a fixed small-measure unit the unrestricted ordinary collision is at least $e^{-mH-O_\alpha(\log(2m))}$ by the native endpoint count. The individual lower bound in (1) therefore gives an upper bound of **exactly $2H$** on the balanced return exponent as long as $H$ is below the absolute exponential floor's rate. Together with the two-lane upper probability estimate, the fixed-source exponent lies in $[2H-C H e^{-c/H},2H]$. The same upper bound on the exponent holds for the original, unbalanced exact quarter-weight two-sign test directly from (2) and Jensen's inequality on the mask.

For numerical checks independent of the recurrence proof, direct summation over the hypergeometric distribution gives least eigenvalues $-1/7,-5/182,-1/279$ at $n=8,16,32$ respectively. For the eight binary powers of $2$ modulo $31$, direct enumeration gives ordinary collision probability $265/8192$, joint sum-and-weight collision probability $55/4096$, and conditional variance $1004/265$ for the weight difference.
