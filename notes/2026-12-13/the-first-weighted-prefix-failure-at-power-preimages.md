# The first weighted prefix failure at power preimages

Fix a nontorsion algebraic unit $\alpha$. A subset $S$ of the positions $0,\ldots,j-1$ has endpoint $\sum_{i\in S}\alpha^i$ and weight $2^{-|S|}$. A prefix passes when each endpoint receives weight at most one from its **nonempty** subsets. Write $D_j(\alpha,2)$ for the greatest size of any subset of the positions that passes, and $B_j(\alpha,2)$ for the same maximum when the empty subset also counts. Write $b_2(\alpha)=\inf_{j\ge1}B_j(\alpha,2)/j$. [Weighted subset test](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

Suppose $b_2(\alpha)<1$. There are integers $`t,r_*>0`$ determined by the word sums at $\alpha$ with the following property. Let $\beta^k=\alpha$ with $[\mathbb Q(\beta):\mathbb Q(\alpha)]=k$. For every $`k>r_*`$ the first prefix that fails the nonempty test at $\beta$ has exactly

```math
                             kt+r_*
```

positions. In particular the offset $`r_*`$ accounts for removing the empty subset at the final endpoint. On the short prime prefixes used for the Mahler gap criterion, this gives linearly many different first failure lengths at the same prime. Each length occurs at linearly many high-order multipliers that fail the density bound.

## Computing the slope and offset

Include the empty subset for the following three masses at $\alpha$ on the whole prefix of length $j$. Let $A_j$ be the weight at zero, $N_j$ the largest weight at a nonzero endpoint, and $M_j=\max(A_j,N_j)$. Let $f$ be the least $j$ with $M_j>1$ and set $t=f-1$. Such an $f$ exists since $b_2(\alpha)<1$, and $f\ge2$. The empty subset gives $A_t=M_t=1$.

Any evaluated word at $\beta$ can be written as $\sum_{i=0}^{k-1}\beta^i W_i(\alpha)$ by grouping positions according to their residue modulo $k$. The $k$ powers of $\beta$ in this sum form a basis over $\mathbb Q(\alpha)$. Two words have equal endpoints exactly when every corresponding pair of components has equal endpoints. Their joint endpoint weights therefore multiply, including the empty subset. Up to width $kt$ all components have at most $t$ positions, so every full endpoint mass is at most one.

At width $kt+r$ with $1\le r<k$, there are $r$ components of length $f$ and $k-r$ of length $t$. The largest **nonempty** endpoint weight is precisely

```math
        V(r)=\max\big\{A_f^r-1,\ N_f M_f^{r-1},\ N_t M_f^r\big\}.
```

The first quantity is the mass at the zero vector after removing the empty subset. To maximize over nonzero vectors, choose one nonzero coordinate, in a long or short component, and maximize independently on the remaining coordinates. Both component lengths occur. Since $M_f>1$ and $N_t\ge1/2$, there is a least $`r_*`$ with $`V(r_*)>1`$. This proves the formula whenever $`k>r_*`$.

For example, take a root of $T^3+T+1$. This polynomial is irreducible by the rational root test. Through degree three the only nonzero signed relations are the two signs of $1+T+T^3$. At length four the bit at position two can be present or absent on both sides of this relation. Hence $t=3$, $A_4=M_4=9/8$, $N_4=9/16$ and $N_3=1/2$. Here $`r_*=6`$, the first $r$ with $(9/8)^r>2$. For every radical of full relative degree $k>6$ the first failing nonempty prefix has length $3k+6$.

## Different failures on the same prime

Fix $0<\delta\le1$ and suppose $b_2(\alpha)<\delta$. Write $X=2^{n-1}$ and $a=\lfloor\log_2 n\rfloor$. For every fixed $0<\epsilon<1$ there is a constant $c_1>0$ such that the following holds in every sufficiently large dyad $(X,2X)$. At least an $\exp(-a^\epsilon)$ fraction of its primes have at least $c_1 a$ different first nonempty failure lengths. **Each** of those lengths belongs to at least $c_1 a$ distinct multipliers $x$ satisfying

```math
         D_a(x,2)<\delta a,\qquad
         \mathop{\mathrm{ord}}_p(x)>\sqrt p\exp(-a^\epsilon).
```

We use the common-prime construction with parameter $\epsilon/2$. It supplies a fixed $c>0$, a fixed $0<s<\epsilon/2$, and a degree-one reduction $y$ of $\alpha$ on each of the retained primes. For every $A^s$-smooth $k\le A=\lfloor ca\rfloor$, all $k$ roots of $x^k=y$ exist and satisfy the stated density and order inequalities. Decreasing $c$ if needed in that construction ensures $ct<1$, so that the predicted first failure falls inside the prefix. [Common primes for smooth dilation indices](realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#smooth-dilation-indices-and-the-frequency-of-quadratic-amplification)

There is a fixed positive integer $q$ such that $P(T^k)$ is irreducible for every $k$ coprime to $q$, where $P$ is the minimal polynomial of $\alpha$. Indeed choose a nonzero coordinate $v$ of $\alpha$ in a basis of the free part of its native unit group and put $q=2|v|$. For every prime $\ell\mid k$ with $(k,q)=1$, an $`\ell`$th root of $\alpha$ in the field would be a unit and would force $\ell\mid v$. Also $4\nmid k$. The binomial irreducibility criterion gives degree $k$ over $\mathbb Q(\alpha)$. [Vahlen–Capelli criterion and passage to the rational field](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md)

There are $\gg_{q,s} A$ smooth $k\in[A/2,A]$ coprime to $q$. For each fixed divisor $h$ of $q$, an $h$-multiple is smooth exactly when its cofactor is smooth, once $A^s$ exceeds every prime factor of $q$. The fixed-parameter smooth-number asymptotic gives $(\rho(1/s)+o(1)) A/(2h)$ such multiples in the interval, with $\rho$ the Dickman function. Inclusion–exclusion multiplies the main term for $h=1$ by $\varphi(q)/q$.

Write $d=\deg P$ and $H=\ln M(P)$. At each of the $k$ scalar roots and for each signed word $W$ of width at most $a$, vanishing modulo $p$ agrees with divisibility by $P(T^k)$ over the integers. Indeed a nonzero resultant has absolute value at most $a^{dk}\exp((a-1)H)<X$ uniformly for $k\le A$, since $d,H$ are fixed and $a=O(\ln n)$. When the resultant is zero, irreducibility gives the divisibility. Binary endpoint partitions and their weights thus agree through width $a$. Every one of the $k$ scalar roots has first failure length $`kt+r_*`$. These lengths distinguish the $\gg_{q,s} A$ retained indices and each $k\ge A/2$ supplies the required multiplicity.

## Fixed multiplicity on a positive proportion of primes

For each prescribed integer $R\ge1$ there exist $c_2,h>0$ such that at least a $c_2$ fraction of the primes in every sufficiently large dyad have $c_2a$ different first failure lengths, each occurring at $R$ or more multipliers of order greater than $p^{1/2+h}$ with $D_a(x,2)<\delta a$. The constants may depend on $R,\delta,\alpha$.

Choose a fixed $m\ge R$ coprime to $q$. The primes splitting completely in the normal closure of $\mathbb Q(\zeta_m,\alpha^{1/m})$ have a fixed positive dyadic density $\lambda$. For these primes fix a reduction $y$ of $\alpha$. All $m$ roots of $z^m=y$ belong to $\mathbb F_p^\times$. Put $J=\lfloor A/m\rfloor$. For every $J/2\le j\le J$ coprime to $q(p-1)$, raising to the power $j$ permutes $\mathbb F_p^\times$. Thus $x^{mj}=y$ has $m$ roots, and each has first failure length $`mjt+r_*`$ by the same irreducibility and resultant arguments. The density bound holds for every available root and every $k=mj\le A$ by the tile estimate. [Density bound for each available radical](realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#quadratically-many-low-density-multipliers-at-the-natural-width)

To count these $j$, fix $z$ above the largest prime factor of $q$. Avoid all primes up to $z$ in the interval for $j$, which leaves $(\eta_z/2+o(1))J$ integers with $\eta_z=\prod_{\ell\le z}(1-1/\ell)$ over primes. The fraction of the initial $J$ positions lost to larger prime divisors of $p-1$ is at most

```math
                     \sum_{z<\ell\le J,\ \ell\mid p-1}\frac1\ell
```

over primes $\ell$. Averaged over all dyadic primes this is $O(1/z)$ by Brun–Titchmarsh, since $J=O(\ln\ln X)$ and the proportion $p=1\bmod\ell$ is $O(1/(\ell-1))$. Also $\eta_z\ge1/(2\sqrt z)$, by replacing the odd primes in the product with all odd integers at least three and using $(2i/(2i+1))^2\ge(2i-1)/(2i+1)$. Markov's inequality now permits a fixed $z$ so large that at most a $\lambda/4$ fraction of all primes have the displayed sum above $\eta_z/8$. For at least a $\lambda/2$ fraction of primes, the splitting and sieving conditions hold and $\gg_z J$ different indices remain. [Brun–Titchmarsh in a dyadic interval](../../research/lehmer-mahler-measure/many-long-period-parameters-in-the-nonsplit-trace-test.md#counting-distinct-trace-parameters)

It remains to impose the order cutoff. The nonzero norm product of $\alpha^i-1$ through $Y=\sqrt X/\ln X$ has log size $O_\alpha(Y^2+Y)$, so reductions of order at most $Y$ cost $o(X/\ln X)$ primes. Each possible order divides $p-1$. By Ford's shifted-prime divisor estimate, for fixed sufficiently small $h>0$, fewer than a $\lambda/4$ fraction of dyadic primes have a divisor of $p-1$ between $Y$ and $(2X)^{1/2+h}$. Indeed the upper limit of this fraction tends to zero with $h$, by Theorems 1(v) and 6 with $u=\ln((2X)^{1/2+h}/Y)/\ln Y\to2h$. Removing those primes leaves a fixed positive fraction, and every resulting root has order at least that of $y$. [Ford, *The distribution of integers with a divisor in a given interval*](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Application to orders of scalar reductions](../../research/lehmer-mahler-measure/weighted-binary-collisions-on-power-strides-in-a-prime-cycle.md)

Consequently the Mahler gap is equivalent to the following assertion for **each prescribed** integer $R\ge1$ and function $e(p)\ge0$ tending to zero. For some $\delta>0$, all but an $o(1)$ fraction of primes in each dyad have only $o(a)$ distinct first failure lengths occurring at least $R$ times among the multipliers with $D_a(x,2)<\delta a$ and order greater than $p^{1/2+e(p)}$. The bound $o(a)$ must hold uniformly on the retained primes. Under a hypothetical gap failure, every fixed $\delta>0$ admits a source as above, and eventually $e(p)<h$. If the gap holds, a fixed positive $\delta$ gives zero such multipliers at all sufficiently large primes by the short-prefix criterion. The required sublinear estimate for the number of first failure lengths remains open. [Worst-multiplier equivalence](realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md)
