# Reading the native degree from integer boxes on an observed support

Let $\alpha$ be a fixed nontorsion algebraic unit of degree $d\ge2$, with no root-of-unity quotient between distinct conjugates. Write $H=\log M(\alpha)$. At a prime $p$ with a scalar reduction $x$ of $\alpha$, set $m=\lceil\log_2p\rceil$ and take any observed support $`S\subseteq\{0,\ldots,m-1\}`$ of size $N$. It may depend on $p,x$ and the outcomes of collision tests. For $j\ge2$ let $A_j(S;p,x)$ be the fraction of $j$-subsets of $S$ on which the map $a\mapsto\sum_{i}a_i x^i$ is injective on the integer box with all coordinates from zero through

~~~math
                      L=H_j(p)=\left\lfloor
                      \frac{p^{1/j}}{(\log p)\log\log p}
                                     \right\rfloor .
~~~

Fix $j$ and let $N\to\infty$, at any rate. **The last arity for which $A_j$ tends to one is exactly $d$.** More precisely, after excluding $o_\alpha(X/\log X)$ primes from each dyad $(X,2X)$ the following statements hold uniformly for all scalar reductions and all such supports.

* For $2\le j\le d$, $A_j=1-O_d(1/N)$.
* For $j>d$, choose any positive integer $B>jH/((j-d)\log2)$. Then $A_j\le1-B^{1-j}+O_j(1/N)$ at every sufficiently large reducing prime, including the excluded primes. If $j(1-H/\log2)>d$, every $j$-tuple fails the test.

The excluded primes have relative density zero among the reducing primes, since a positive proportion of primes in each large dyad split completely in the fixed normal closure. The result applies in particular to the support of one observed pair of disjoint subsets with equal sums. It complements the existence of frequent collisions whose every subbox passes a fixed arity. [Collision criterion on the actual support](disjoint-equal-sums-with-almost-maximal-integer-boxes-on-their-support.md)

There is also an exact degree test at **every sufficiently large reducing prime** for supports occupying a positive fraction of the window. Put $w=\lfloor\sqrt{\log\log p}\rfloor$. Among all tuples in $S$ of exponent span at most $w$, take the largest arity for which even one tuple passes its box. This largest arity equals $d$. More generally the result holds whenever the largest number of observed sites in an interval of span $w$ tends to infinity. The test requires no degree parameter.

## The finite inequality above the native degree

The following bound holds at each prime and allows the native unit to vary. If one $j$-tuple of span $w=\max i-\min i$ passes a box of integer side parameter $L\ge1$, then

~~~math
                          (L+1)^{j-d}\le (6j)^d e^{wH}.                   \tag{1}
~~~

Subtract the least exponent from every exponent, which rescales both readings by units. Injectivity modulo $p$ implies injectivity of the native sums. At a conjugate $z$ each native sum lies in a disk or real interval of radius at most $jL\max(1,|z|)^w$. Divide the containing real coordinate intervals into cells of length at most $1/2$. Two algebraic integers sharing every cell differ by less than one at each embedding, since a complex square of side $1/2$ has diameter less than one. The nonzero integer norm rules this out. Each real coordinate takes at most $6j(L+1)\max(1,|z|)^w$ cells. Multiplying these bounds once per real embedding and twice per complex pair proves (1).

Suppose now **every** $j$-subset of $S$ passes and $N\ge j>d$. The $N-j+1$ consecutive $j$-tuples in sorted order have total span at most $(j-1)(m-1)$, since each consecutive gap is counted at most $j-1$ times. Using a shortest tuple in (1) gives, whenever the denominator is positive,

~~~math
        N\le j-1+\frac{(j-1)(m-1)H}{(j-d)\log(L+1)-d\log(6j)}.           \tag{2}
~~~

For the displayed $H_j(p)$ the right side tends to $j-1+j(j-1)H/((j-d)\log2)$ at fixed $d,j,H$. Thus even one large support passing all subboxes imposes a lower bound on the possible native degree, using only its size, the coefficient range and an upper bound on $H$.

To bound the fraction of passing tuples, cut the $m$ positions into $B$ consecutive intervals of lengths differing by at most one. At $j>d$, the choice of $B$ gives $H m/B < ((j-d)/j)\log p-O_{\alpha,j,B}(\log\log p)$ for large $p$, because the leading coefficients of $\log p$ differ strictly. For every tuple inside an interval, (1) therefore fails at $L=H_j(p)$. If the intervals contain proportions $u_i$ of the observed support, independent draws with replacement all lie in one interval with probability $\sum_i u_i^j\ge B^{1-j}$. Removing repeated draws changes the probability by at most $\binom j2/N$. This proves the upper bound, and taking $B=1$ gives the last assertion.

## Why almost every tuple through degree $d$ passes

Every proper rational hyperplane in $\mathbb Q(\alpha)$ contains at most $Z_d$ of the distinct powers $\alpha^n$, where $Z_d$ depends only on $d$. To see this, write a defining functional as $`y\mapsto\mathop{\mathrm{Tr}}(by)`$ for some nonzero $b\in\mathbb Q(\alpha)$, using the nonsingular trace pairing. If $`\mathop{\mathrm{Tr}}(b\alpha^n)=0`$, choose a minimal vanishing subsum containing the term from the first embedding. Such a subsum exists by partitioning the terms into minimal vanishing blocks. Its other terms, after division by the first one, solve a nondegenerate unit equation. For a fixed set of embeddings the vector of ratios of conjugate powers lies in the cyclic group generated by $(\sigma(\alpha)/\sigma_1(\alpha))_\sigma$. Every entry is nontorsion by hypothesis, so the vector determines $n$. The characteristic-zero unit-equation theorem bounds the number of these vectors solely in terms of the number of chosen embeddings and the group rank one, uniformly in the coefficients involving $b$. A two-term block gives at most one solution directly. Summing over the finitely many possible blocks gives $Z_d$. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Expose $j\le d$ distinct sites from $S$ successively. Before the first linear dependence the exposed powers span a proper rational subspace. A hyperplane containing it has at most $Z_d$ eligible exponents in the entire window. Hence the chance of any dependence is at most $(j-1)Z_d/(N-j+1)$. This bound is uniform even when $S$ is sparse or chosen after observing the whole prime-field experiment.

Finally one can preserve the boxes on **all** rationally independent tuples in the window at once. In a dyad $(X,2X)$ divide any potential difference relation by its smallest power and drop its zero coefficients. With $u$ coefficients left there are $O_d((\log X)^{u-1}H_u(2X)^u)=O_d(X/[(\log X)(\log\log X)^u])$ resulting polynomials for $2\le u\le d$. The value $H_j(p)$ decreases with $j$, so this list includes all differences from boxes of arity at most $d$. Relations supported on one coefficient are impossible for large $p$. For each polynomial $W$ nonzero at $\alpha$, its nonzero integer norm has log magnitude at most $d\log(uH_u(2X))+(\lceil\log_2(2X)\rceil-1)H=O_\alpha(\log X)$. Only $O_\alpha(1)$ primes in the dyad divide it. Excluding their union over the displayed list costs $o_\alpha(X/\log X)$ primes. At every remaining prime, any modular collision on an independent tuple would have been among the excluded nonzero norms. The same prime set works simultaneously for all $2\le j\le d$, all windows' supports and every reduction of $\alpha$. [Full-width norm sieve](disjoint-equal-sums-with-almost-maximal-integer-boxes-on-their-support.md#preserving-the-boxes-modulo-the-primes)

## The largest passing arity on a short interval

A short interval containing more than $Z_d$ observed powers spans the entire native field, since otherwise a rational hyperplane would contain them all. Choose $d$ independent powers in such an interval of span $w$ and shift their least exponent to zero. For every nonzero box difference the absolute norm is at most $(d H_d(p))^d e^{wH}<p$ for all sufficiently large $p$, since $w=o(\log\log p)$. Thus the box on this tuple passes at every scalar reduction. If $N\ge\theta m$ for a fixed $\theta>0$, partitioning the full window into intervals of length $w+1$ shows some interval has unbounded occupancy.

For $d<j\le w+1$, the chosen box satisfies

~~~math
       (j-d)\log(H_j(p)+1)
       \ge \frac{\log p}{d+1}-(w+1)(\log\log p+\log\log\log p).
~~~

This exceeds $d\log(6j)+wH$ uniformly throughout that range for large $p$. By (1) every such local box fails. Larger arities cannot fit in a span of $w$. This proves the exact local test, even when the global box sieve has excluded that prime.

For example, let $\alpha=(1+\sqrt5)/2$. Every two distinct powers are rationally independent, since the two conjugates have different absolute values. Outside the indicated exceptional primes all pair boxes therefore pass even on the whole window. At every sufficiently large reducing prime, a support on which all triple boxes pass has at most six sites by (2), since its upper bound tends to $2+6\log_2\alpha<7$. Every seven-site box of arity seven fails by (1) on the full window, since $\alpha^7=13\alpha+8<32$. The degree threshold detects the native dimension; controlling which degrees can occur for unrestricted multipliers still requires a separate uniform estimate.
