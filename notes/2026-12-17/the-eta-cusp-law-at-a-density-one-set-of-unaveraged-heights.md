# The eta cusp law at a density-one set of unaveraged heights

For each positive integer $`m`$ and each minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ have as roots the $`m`$th powers of the roots of $`P`$, with multiplicity. Let $`d_m`$ be the least degree attaining the minimum score $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, where the norm sums absolute coefficients. Define

~~~math
 \Pi(q)=\prod_{m\ge1}(1-q^m)^{-d_m},\qquad
 J_\xi(X)=\frac1X\log|\Pi(\xi e^{-1/X})|,\qquad
 C(X)=\frac4{\zeta(2)}J_{-1}(X).
~~~

Write $`h=\inf_P\log M(P)`$ and let $`P_0`$ be the degree-ten Lehmer polynomial, of measure $`\tau`$. A **first drop** is the first width $`m=64,128,256,\ldots`$ with $`G_m<2^{10}\|P_0^{[m]}\|_1`$. Such a width exists exactly when $`h<\log\tau`$. **Attainment** means that some nontorsion unit has log measure $`h`$. A drop allows either an attained smaller minimum or an unattained infimum. [Dyadic first-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

**Theorem.** Suppose $`h`$ is unattained. For every finite $`L`$ the set of integers $`j\ge0`$ for which $`C(X)\le L`$ somewhere on $`[2^j,2^{j+1}]`$ has natural density zero. Moreover, for every primitive $`b`$th root of unity $`\xi`$, and every $`\delta>0`$, the set of $`j`$ with

~~~math
 \sup_{2^j\le X\le2^{j+1}}
 \left|\frac{b^2 J_\xi(bX)}{J_1(X)}-1\right|\ge\delta
~~~

has natural density zero. Both statements use the actual product at each indicated height. A finite list of cusps can be tested on the same shells by taking the union of their exceptional sets.

This gives two sufficient criteria. If $`C(X)\le28`$ somewhere on each of a set of dyadic shells of positive upper density, the degree-ten benchmark is optimal. Any fixed finite ceiling in that test forces attainment and hence a positive gap. In the other direction, a fixed deviation $`\delta`$ from the displayed cusp ratio on a set of shells of positive upper density forces a first drop **and** attainment of a smaller positive minimum. Indeed, under benchmark optimality the winning degree is eventually ten, so all the displayed ratios converge ordinarily to one. Under a smaller attained minimum the established single-cusp limit of $`C`$ exceeds $`28`$. These criteria still require an independent bound or deviation for the actual coefficients. [Single-cusp limits in the attained cases](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md#the-unrestricted-upper-limit-distinguishes-attainment) · [Benchmark winning degrees](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## Controlling the future increase of the minimizing degree

Let $`d(x)`$ be the least degree attaining $`\min_P(x\log M(P)+(\log2)\deg P)`$ and put $`D_j=d(2^j)`$. The sequence is nondecreasing, $`1\le D_j\ll 2^j`$, and $`D_j\to\infty`$ under nonattainment. For fixed $`B>2`$ call a shell exceptional for $`B`$ if some integer $`k\ge1`$ satisfies $`D_{j+k}>B^kD_j`$. The upper density of these shells is at most

~~~math
                   \frac{\log2}{\log B}.
~~~

Indeed $`s_j=B^{-j}D_j`$ tends to zero, and a nonexceptional index is exactly one at which $`s_j=\max_{i\ge j}s_i`$. Such indices occur arbitrarily far out because the positive maximum on every tail is attained. Every maximal consecutive run $`[l,r)`$ of exceptional indices ends at a nonexceptional index $`r`$ with $`s_r>s_l`$: a maximizer on the tail from $`l`$ has index at least $`r`$ and value greater than $`s_l`$. Hence $`(r-l)\log B<\log(D_r/D_l)`$. Sum over completed runs up to a nonexceptional $`N`$. Monotonicity makes the total at most $`\log(D_N/D_0)\le N\log2+O(1)`$. If $`N`$ lies inside a run, the exceptional proportion in $`[0,N)`$ can only increase on extending to the end of that run, where the bound just proved applies. This proves the claimed upper density. [Monotonicity and linear bound for the affine minimizer](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md#the-mean-difference-between-the-actual-degree-and-the-degree-of-the-affine-minimum)

## Replacing the raw exponents on the other shells

Put $`K(u)=-\log(1-e^{-u})`$. For nonattainment the established block estimate gives numbers $`\eta_i\ge0`$ tending to zero such that

~~~math
 \sum_{2^i\le m<2^{i+1}}|d_m-d(m)|\le \eta_i 2^i D_{i+2}
 \qquad(i\ge0).
~~~

For the real logarithmic kernel in any residue class, $`|\log|1-\xi^m e^{-m/Y}||\le K(m/Y)`$. After replacing $`d_m`$ by $`d(m)`$, quadrature on the residue classes modulo $`b`$ gives, for $`Y\ge2`$,

~~~math
 \frac1Y\sum_{m\ge1}d(m)\big(-\log|1-\xi^m e^{-m/Y}|\big)
 = A_b(Y)+O_b(1),\qquad
 A_b(Y)=\frac1{bY}\int_0^\infty d(v)K(bv/Y)\,dv.
~~~

Indeed the variation of each residue kernel on $`[u,\infty)`$ is at most $`K(u)`$ by the geometric series, so the error for each jump of $`d`$ is bounded by its size times $`O_b(K(v/Y)/Y)`$. The total jumps on a dyadic block $`[M,2M]`$ are $`O(M)`$, giving $`O_b(1)`$ upon summation. The product identity over all $`b`$th roots yields the displayed integral. [Block estimate and residue quadrature](ordinary-subset-growth-from-the-unrestricted-product-in-a-short-window-of-heights.md)

Fix $`B>2`$. On the nonexceptional shells for this $`B`$ we claim that for any fixed $`c\ge1`$,

~~~math
 \sup_{2^j\le Y\le c2^j}|J_\xi(Y)-A_b(Y)|=o_{B,b,c}(D_j).
~~~

In fact the replacement error from block $`i`$, divided by $`D_j`$, is bounded by $`\eta_i 2^{i-j}(D_{i+2}/D_j)K(2^{i-j}/c)`$. Write $`t=i-j`$. For $`t\le0`$ the degree ratio is at most $`B^2`$ by monotonicity and the definition of the shell. The upper bound without $`\eta_i`$ is $`O_{B,c}(2^t(1+|t|))`$. For $`t>0`$ the ratio is at most $`B^{t+2}`$, giving the summable majorant $`B^{t+2}2^t K(2^t/c)`$. The $`\eta_i`$ are bounded and $`\eta_{j+t}\to0`$ for every fixed $`t`$. Dominated convergence and $`D_j\to\infty`$ prove the claim, including the quadrature error.

For $`2^j\le X\le2^{j+1}`$ the part of $`A_b(X)`$ with $`X\le v\le2X`$ is at least $`(D_j/b)\int_1^2K(bu)\,du`$. In particular $`C(X)\to+\infty`$ uniformly on the nonexceptional shells for each fixed $`B`$, using $`b=2`$. Also $`b^2 A_b(bX)=A_1(X)`$ exactly. Taking $`c=2b`$ in the approximation and using the lower bound for $`A_1(X)`$ proves convergence of the ratio uniformly on these same shells. For each fixed $`L`$ or $`\delta`$, the upper density of the failures is therefore at most $`\log2/\log B`$ for every $`B>2`$. Sending $`B`$ to infinity proves both density-zero assertions.

## Holomorphic logarithms and a test with the first derivative

On the half-plane $`\Re z>0`$ choose the logarithm that tends to zero as $`\Re z\to+\infty`$ at fixed height. Write

~~~math
 F_\xi(Y,z)=\frac1Y\log\Pi(\xi e^{-z/Y})
  =\frac1Y\sum_{m,\ell\ge1}\frac{d_m}{\ell}\xi^{m\ell}e^{-\ell mz/Y}.
~~~

For any compact set $`S`$ in this half-plane and any fixed integer $`k\ge0`$, nonattainment implies convergence to zero in natural density of $`j`$ of

~~~math
 \sup_{\substack{2^j\le X\le2^{j+1}\\z\in S}}
 \frac{\left|b^2\partial_z^k F_\xi(bX,z)-\partial_z^k F_1(X,z)\right|}
      {J_1(X)}.
~~~

Here $`J_1(X)>0`$ is the real cusp at $`z=1`$, so the normalization works even where a complex derivative vanishes. Set $`\sigma=\min_{z\in S}\Re z>0`$. The kernel $`f_r(u,z)=\sum_{\ell\ge1}\xi^{r\ell}e^{-\ell zu}/\ell`$ has modulus at most $`K(\sigma u)`$, and its variation in $`u`$ on $`[v,\infty)`$ is at most $`(|z|/\sigma)K(\sigma v)`$ by integrating its derivative. Thus the same quadrature and summable block majorants apply uniformly on $`S`$. The sum of the $`b`$ residue kernels is $`K(bzu)`$, now defined by its holomorphic exponential series. The approximating integral

~~~math
 A_b(Y,z)=\frac1{bY}\int_0^\infty d(v)K(bzv/Y)\,dv
~~~

satisfies $`b^2 A_b(bX,z)=A_1(X,z)`$ identically. The error for each logarithm is $`o_{B,b,c,S}(D_j)`$ on nonexceptional shells for fixed $`B`$. Apply the same estimate on a larger compact neighborhood of $`S`$ and use Cauchy's derivative estimate there. Dividing by $`J_1(X)\gg D_j`$ on these shells and sending $`B`$ to infinity proves the assertion.

For example, at the order-two cusp take $`k=1`$ and $`z=1`$. The following **signed Lambert series** then has a positive reference value:

~~~math
 \frac{\displaystyle\sum_{m\ge1}
           \frac{m d_m(-1)^m}{e^{m/(2X)}-(-1)^m}}
      {\displaystyle\sum_{m\ge1}\frac{m d_m}{e^{m/X}-1}}
 \longrightarrow 1
~~~

uniformly on dyadic shells in the same density sense. Indeed $`-\partial_z F_1(X,1)`$ is the denominator multiplied by $`X^{-2}`$. Its integral approximation is at least $`D_j\int_1^2 u/(e^u-1)\,du`$, by keeping $`X\le v\le2X`$. The derivative approximation therefore allows normalization by this first derivative itself.

The numerator minus the denominator is exactly

~~~math
                  \sum_{m\ge1}(-1)^m\frac{m d_m}{2\sinh(m/(2X))}.
~~~

This follows termwise from $`s/(t-s)-1/(t^2-1)=st/(t^2-1)`$ with $`s=(-1)^m`$ and $`t=e^{m/(2X)}`$. Thus a parity imbalance of fixed size relative to the positive denominator on shells of positive upper density would force a smaller attained minimum. Under the benchmark the degrees are eventually ten. For constant degrees the absolute alternating sum is $`O(X)`$ since $`u/\sinh u`$ decreases, and finitely many altered degrees also contribute $`O(X)`$. The positive denominator has order $`X^2`$ by a Riemann sum, so the same ratio tends to one through all heights.
