# High-order multipliers where no affordable quadratic trace power saves even one addition

Fix a nontorsion algebraic unit $\beta$ with $1<M=M(\beta)<2$. Put $n=\lfloor\log_2p\rfloor$ and write $D_{n,x}(t)$ for the minimum of $\sum_{i<n}|c_i|$ over integer representations $t=\sum_{i<n}c_ix^i$ in $\mathbb F_p$. Let $S_n(x)$ use binary coefficients on the same sites. For each fixed

```math
                    0\lt a<\frac{1-\log_2 M}{2}
```

there is a positive-density set of primes with a multiplier of order greater than $n^2$ satisfying

```math
 |S_n(x)|\le p^{\log_2 M+o(1)},\qquad
 \min\!\big(D_{n,x}((2-x^2)^j),n+1\big)=\min(3^j,n+1)
                    \quad (1\le j\le p^a).                         \tag{1}
```

The same minimum costs hold for $(x^2-2)^j$ by sign symmetry. On this family the metric on integer combinations of the **first $k$ original sites** also has a simple exact description, with any prescribed sequence of odd primes $k=k(n)$ satisfying $n/(\ln n)^2\le k=o(n)$. For a Salem seed the first stride that yields a strict saving is exactly $k$. For all $v,w\in\mathbb Z^k$ of one-norm at most $n$,

```math
 D_{n,x}\!\left(\sum_{i\lt k}(v_i-w_i)x^i\right)=\|v-w\|_1 .        \tag{2}
```

Thus one can use all $n$ original sites and still get the exact original cost on this grid. Equation (1) also rules out affordable representations of the higher powers whose displayed binomial expansions exceed the budget. The constants may depend on the fixed seed.

## Integer targets in independent power lanes

On each dyad $2^n\le p<2^{n+1}$ use the chosen prime $k$. Given any proposed stride cap $g(n)=o(n)$, Bertrand’s postulate lets us take $k>g(n)$ with $n/(\ln n)^2\le k=o(n)$. Put $E=\mathbb Q(\beta)$ and take $\alpha^k=\beta$. For all sufficiently large prime $k$ the extension $\mathbb Q(\alpha)/E$ has degree $k$. Indeed, if its degree were $e<k$, then $w=N_{\mathbb Q(\alpha)/E}(\alpha)$ would satisfy $w^k=\beta^e$. Choose integers $u,v$ with $eu+kv=1$. The nontorsion unit $w^u\beta^v\in E$ would be a $`k`$th root of $\beta$, impossible for unbounded $k$ by Northcott's theorem in the fixed field $E$. Consequently the minimal polynomial of $\alpha$ is $P_\beta(T^k)$, its degree is $d=k[E:\mathbb Q]$, and $M(\alpha)=M$. [The prime-radical degree argument](the-half-width-threshold-for-two-readings-of-one-binary-word.md)

Every polynomial evaluation at $\alpha$ splits uniquely over $E$ into its $k$ coefficients on $1,\alpha,\ldots,\alpha^{k-1}$. For a polynomial $U$, these coefficients are the values at $\beta$ of the polynomials obtained by grouping the exponents of $U$ modulo $k$. If an integer polynomial $V$ of degree below $k$ satisfies $U(\alpha)=V(\alpha)$, then each lane of $U$ evaluates to the corresponding **rational integer coefficient of $V$**. The one-norm of that lane is at least the absolute value of this integer, by evaluating at any conjugate of $\beta$ in the closed unit disk; such a conjugate exists by the unit norm. Summing gives $`\|U\|_1\ge\|V\|_1`$. This argument permits representatives of unlimited degree. In particular for $2j<k$ the native cost of $(2-\alpha^2)^j$ is exactly $3^j$.

For $2j\ge k$ choose a conjugate $b$ of $\beta$ in the closed unit disk. All $k$ roots of $T^k-b$ are conjugates of $\alpha$. Choose one, $u$, with argument within $\pi/k$ of $\pi/2$. Then $|u|=|b|^{1/k}\le1$ and $|2-u^2|\to3$ as $k\to\infty$. In particular $|2-u^2|\ge2$ for large $k$. At this embedding any integer representative has cost at least $2^j\ge 2^{k/2}>n$. Thus every native target in (1) obeys the asserted lower bound, at every representation width. For $3^j\le n$ the direct binomial polynomial has degree $2j<n$ and supplies the upper bound.

## Obtaining high-order prime-field roots

The primes where $P_\beta$ has a root have positive relative natural density by Chebotarev. Remove those with $p\equiv1\pmod k$ at the chosen dyadic $k$. Brun–Titchmarsh bounds their number on the dyad by $O(2^n/(kn))$, which is $o(2^n/n)$. At each remaining prime the power map $x\mapsto x^k$ permutes $\mathbb F_p^\times$. Each root $b_p$ of $P_\beta$ therefore has a unique $`k`$th root $x$, providing a reduction of $\mathbb Z[\alpha]$ to $\mathbb F_p$. Every such $b_p$ has order greater than $n^2$ outside another density-zero set, since otherwise $p$ divides one of the nonzero norms of $\beta^h-1$ for $h\le n^2$, whose total log absolute value is $O_\beta(n^4)$. Then $\mathrm{ord}_p(x)\ge\mathrm{ord}_p(b_p)>n^2$. [Prime selection and order estimates for radicals](the-half-width-threshold-for-two-readings-of-one-binary-word.md)

## Counting words by their total budget

For any $1\le k\le n$, the number of native values of words of cost at most $2n$ and degree below $n$ is bounded by

```math
             M^n\exp\!\left(O_\beta\big(k\ln(1+n/k)\big)\right).       \tag{3}
```

In a lane of length $m_r$, allocate budget $s_r$. At a conjugate $b$ of the seed, the lane value has modulus at most $s_r\max(1,|b|)^{m_r-1}$. Enlarge these real intervals and complex disks by the diameter of a fixed cell of the lattice $\mathbb Z[\beta]$ in its Minkowski space. The number of possible lane values is at most $C_\beta(1+s_r)^{[E:\mathbb Q]}M^{m_r-1}$. There are $\binom{2n+k}{k}$ allocations with $\sum_r s_r\le2n$. Each satisfies $\prod_r(1+s_r)\le(1+2n/k)^k$ by the arithmetic-geometric mean inequality. Multiplying the bounds over the lanes, using $\sum_r m_r=n$, proves (3). For $k=o(n)$ its exponent correction is $o(n)$. In particular (3) bounds the ordinary support at every reduction.

To prove (2), take every integer vector $V$ on the first $k$ sites of cost at most $2n$. There are at most $2^k\binom{2n+k}{k}$ such vectors. For each value in (3), retain one minimum-cost representative $U$ on the $n$ sites. If $`\|U\|_1<\|V\|_1`$, the difference at $\alpha$ is nonzero by the integer lane bound. Its norm has log absolute value at most $d\ln(4n)+(n-1)\ln M$. All dyadic primes dividing any of these norms number at most $`M^n\exp(O_\beta(k\ln(1+n/k)))\,n^{O_\beta(1)}`$. For $k=o(n)$ this is $o(2^n/n)$. Outside that set a shorter modular word would give one of the excluded norm divisors. Taking $V=v-w$ proves (2).

## Excluding modular savings throughout the longer range

From the values counted in (3), keep those attainable at cost at most $n$, with one minimum-cost representative for each. For each $j$ test only the representatives of cost at most $\min(n,3^j-1)$. Their differences from $(2-\alpha^2)^j$ are nonzero by the native lane bound. The absolute norm of this difference has logarithm at most

```math
           d\ln(2n)+dj\ln3+\max(n,2j)\ln M.
```

This follows by comparing the two expressions at each conjugate with $\max(1,|\sigma\alpha|)^{\max(n,2j)}$ times $2n3^j$. Sum the log absolute norms over the representatives and $j\le (2^{n+1})^a$, and divide by $n\ln2$. The number of dyadic primes removed is at most

```math
                  2^{\,n(\log_2 M+2a+o(1))}=o(2^n/n).
```

Outside this deletion, a modular word of cost at most $n$ must respect the native lower bound at every tested target, since any shorter word would give a norm divisible by $p$. The same exclusions cover every root at the prime, and summing dyads gives relative natural density zero for the deletion. This proves (1).

For every Salem seed $\tau$ in $(1,2)$, including Lehmer's degree-ten number with $\log_2\tau=0.2342\ldots$, the ordinary binary supports satisfy $|S_n(x)|=p^{\log_2\tau+o(1)}$. Native lane independence gives the product of the individual width-$`m_r`$ supports at $\tau$. Each has at least $c_\tau\tau^{m_r}$ points (even the one-real-place maximum-gap bound for $1<\tau<2$ suffices). Let $Y$ be the native binary count. Every pair of distinct native endpoints contributes only $n^{O_\beta(1)}$ dyadic prime divisors to its difference norm as above. A prime admitting a root with fewer than $Y/2$ distinct reductions contributes at least $Y/2$ colliding pairs. This excludes $O(Yn^{O_\beta(1)})=o(2^n/n)$ primes by (3), and the modular count at all remaining roots lies between $Y/2$ and $Y$. Thus failure of every strict cost saving at this growing family of marks is compatible with original growth of that size.

## Which strides can give the first strict saving?

There is also an explicit positive construction at a known relation. Suppose $P(x)=0$ modulo $p$, $P\in\mathbb Z[T]$ has degree $m$, and $P(i)\ne0$. The even polynomial $E(T)=P(T)P(-T)$ satisfies $E(i)=|P(i)|^2\ge1$ and $`\|E\|_1\le\|P\|_1^2`$. Take any integer $`j\ge m+\lceil2\log_2\|P\|_1\rceil`$. For $0\le l\le m$ the coefficient of $T^{2l}$ in $(2-T^2)^j$ has sign $(-1)^l$ and absolute value at least $`2^{j-m}\ge\|E\|_1`$. Subtracting $E$ therefore gives an integer polynomial of the same value at $x$, with coefficient cost **exactly** $3^j-|P(i)|^2$. At marks with $x^2\ne-1$ one can first divide all factors $T^2+1$ out of a given nonzero relation, since the quotient is still a modular relation. The constructed witness meets the original budget whenever $2j<n$ and $3^j\le n$. [The integral sign-preserving construction](when-the-binomial-cost-of-a-quadratic-trace-power-can-be-shortened.md#an-integral-word-that-reduces-the-cost)

For the moving radicals above, (1) holds on the same type of positive-density family simultaneously with $2-x^{2v}$ in place of $2-x^2$ for all $1\le v\le k/(4\ln n)$. Indeed $k$ is odd, prime, and larger than $v$. As long as $2vj<k$, the original proof applies to the distinct sites $2vl$ with their literal integer coefficients. This includes every $j$ with $3^j\le n$. If $2vj\ge k$, then $j\ge2\ln n$ by the stipulated range for $v$. Over the inside conjugate $b$ of the seed, the $`v`$th powers of the $k$ roots have equally spaced arguments and common modulus $|b|^{v/k}\le1$. One of them has its square in the closed left half-plane. At that embedding the target modulus is at least $2^j>n$. For the sieve replace $\max(n,2j)$ in the norm estimate by $\max(n,2vj)$ and sum over the polynomially many allowed $v$; the dyadic exponent stays $\log_2 M+2a+o(1)$.

For any fixed Salem seed as above, fix $A\ge1$. On a positive-density set of primes the **least successful stride is exactly $k$**, where success means that for some $1\le j\le p^a$ the value $(2-x^{2v})^j$ has original cost at most $\min(n,3^j-1)$. In fact every successful stride $v\le n^A$ is a multiple of $k$. To see this, suppose $k\nmid v$ and $j<k$. The residues $2vl\bmod k$, $0\le l\le j$, are distinct. The associated lane value is $c_l\beta^{\lfloor 2vl/k\rfloor}$, where $c_l=(-1)^l\binom jl2^{j-l}$. A unit-circle conjugate of the Salem seed gives each lane value absolute value $|c_l|$, so every integral representation costs at least $\sum_l|c_l|=3^j$, even if the literal sites exceed the tested width. If $j\ge k$, the same left-half-plane embedding gives cost greater than $n$. Sieve the nonzero norms against all native representatives costing at most $\min(n,3^j-1)$ for each $v,j$; choose minimum-cost representatives on the tested $n$ sites in (3). The count and polynomial stride factors above still apply. At $v=k$ the fixed polynomial $P_\beta$ vanishes at $x^k$ and $P_\beta(i)\ne0$. The explicit construction gives a saving for a fixed $j=j_\beta$, using original sites no higher than $2j_\beta k<n$ and cost at most $3^{j_\beta}\le n$ eventually.

A first successful stride proportional to the entire original width is possible if one allows an arbitrarily small fixed error $\epsilon>0$ in the growth exponent. More precisely, at a fixed Salem seed of measure $M<2$ choose a sufficiently small fixed $\lambda>0$ and take a prime $\lambda n\le k\le2\lambda n$ in each dyad. Require $4j_\beta\lambda<1$. In the grid sieve and the sieve over $v,j$, all extra exponent errors from (3) and the grid-vector count are $O_\beta(\lambda\ln(1+1/\lambda))$ in base $2$ per $n$. Choose $\lambda$ small enough that the exponent correction for (3) is below $\epsilon/2$ and the total exponent in both sieves stays below one (recall $\log_2 M+2a<1$). Thus on a positive-density set $|S_n(x)|\le p^{\log_2 M+\epsilon}$ and the least successful stride is $k\ge\lambda n$. If the exact exponent $\log_2 M+o(1)$ is desired, the preceding sublinear-$`k`$ version already defeats every prescribed $o(n)$ cap.

The distinction between a fixed seed and its moving radical matters. A single fixed nontorsion algebraic source admits the constructive saving at a fixed exponent as its available width grows. Here $\beta$ stays fixed **but the original source $\alpha$ changes with the prime dyad**, and its degree tends to infinity. At Salem seeds, recovering the saving at stride $k$ uses the fixed relation of $\beta$ inside that larger field. [Choosing a stride at a fixed source and counting the successful strides](forcing-a-quadratic-return-by-choosing-the-stride.md) · [Cost bounds at a fixed source](which-short-dual-characters-detect-the-coefficient-cost-of-a-chosen-residue.md)

## A single-addition version of the finite-field question

Fix any $A>0$. The following assertion is equivalent to Lehmer's conjecture. There exists $c>0$ such that at a density-one set of primes, every $x$ of order greater than $n^2$ with $|S_n(x)|\le p^c$ has some $1\le j\le n^A$ with

```math
                  D_{n,x}((2-x^2)^j)\le\min(n,3^j-1).
```

If Lehmer fails, choose the fixed seed above with $\log_2 M<c$. Such seeds are units because a nonunit algebraic integer has measure at least two, as does a primitive nonmonic minimal polynomial. Equation (1) gives a positive-density family violating the assertion for that $c$. If Lehmer holds, the finite-field theorem supplies $\delta>0$ such that the $\delta$-bad primes have density zero. Outside those primes an $x$ of order greater than $n^2$ has more than $p^\delta$ binary sums on at most $n+1$ sites. Dropping the last site loses at most a factor of two, and $c=\delta/2$ works for all sufficiently large $p$. In this direction the small-support premise is empty. This reformulation isolates what must be proved to obtain a strict binomial saving at all slow multipliers. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363)
