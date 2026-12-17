# A cubic Mellin test at two rational cusps of the winning-degree product

Let $`d_m`$ be the least degree of a minimal polynomial $`P`$ of a nontorsion algebraic unit minimizing $`2^{\deg P}\|P^{[m]}\|_1`$. The powered polynomial raises each conjugate to its $`m`$th power with multiplicity, and the norm sums absolute coefficients. Put $`h=\inf_P\ln M(P)`$. For a primitive $`b`$th root of unity $`\xi`$ define

~~~math
 \Pi(q)=\prod_{m\ge1}(1-q^m)^{-d_m},\qquad
 \mathcal M_\xi(s)=\int_0^\infty t^{s-1}\log\Pi(\xi e^{-t})\,dt.
~~~

Use the analytic logarithm with value zero at $`q=0`$. The integral converges absolutely for $`\Re s\ge2`$, including the endpoint. For $`u>0`$ put

~~~math
 T_u F=\frac{F(2)-3F(2+u)+3F(2+2u)-F(2+3u)}{u^3}.
~~~

**Theorem.** The difference $`\mathcal M_\xi(s)-b^{-s-1}\mathcal M_1(s)`$ extends holomorphically to $`\Re s>9/5`$. If $`h=0`$, then as $`u\downarrow0`$,

~~~math
 T_u\mathcal M_1\gg(\ln(1/u))^4,\qquad
 \frac{T_u\mathcal M_\xi}{T_u\mathcal M_1}\longrightarrow b^{-3}.
 \tag{1}
~~~

The order-two fraction is **one eighth**. For every $`0<\kappa<4/3`$ the convergence after multiplying the fraction by $`b^3`$ is uniform over all primitive roots of all orders $`b\le(\ln(1/u))^\kappa`$.

For comparison, a fixed inverse power of the Dedekind eta function has leading radial log coefficient at $`-1`$ equal to one quarter of the coefficient at $`1`$, at the same radius. This follows from the eta transformation, or by averaging the even and odd kernels. Equation (1) concerns a different observable, the cubic response of the Mellin transform at $`s=2`$. It gives a test on the actual product. If on any sequence $`u\downarrow0`$ one can prove

~~~math
 T_u(\mathcal M_1-4\mathcal M_{-1})=o((\ln(1/u))^4),
 \tag{2}
~~~

then $`h>0`$. Indeed if $`h=0`$, the left side is asymptotic to $`\tfrac12 T_u\mathcal M_1`$. Even a fixed positive separation of $`T_u\mathcal M_{-1}/T_u\mathcal M_1`$ from $`1/8`$ along a sequence where the ratio is defined gives $`h>0`$. A smaller attained minimum would also have a positive gap. An independent estimate such as (2) for the minimizing degrees remains open. [Dedekind eta transformation](https://dlmf.nist.gov/23.18.E5) · [The radial law at individual dyadic scales](the-eta-cusp-law-at-a-density-one-set-of-unaveraged-heights.md)

## The common singular part at the rational cusps

Write $`D(s)=\sum_{m\ge1}d_m m^{-s}`$. The known degree comparison gives $`D(2)<\infty`$. Expanding the logarithm, integrating each exponential and using absolute convergence gives, for $`\Re s\ge2`$,

~~~math
 \mathcal M_\xi(s)=\Gamma(s)\sum_{m\ge1}\frac{d_m}{m^s}
                         \mathop{\mathrm{Li}}_{s+1}(\xi^m),\qquad
 \mathcal M_1(s)=\Gamma(s)\zeta(s+1)D(s).
~~~

The average of $`\mathop{\mathrm{Li}}_{s+1}(\xi^m)`$ over a period is $`b^{-s-1}\zeta(s+1)`$. Only harmonics divisible by $`b`$ survive. Subtract this average and denote the remaining periodic coefficient by $`a_s(m)`$. On compact subsets of $`\Re s>9/5`$ its magnitude is bounded uniformly in $`b`$ and its partial sums are $`O(b)`$. Both bounds hold for its first three $`s`$-derivatives, by termwise differentiation of the absolutely converging polylogarithm. [Convergence at two and the positive cusp factorization](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md#a-local-mellin-test-for-the-product-itself)

Let $`d(x)`$ be the least degree minimizing $`x\ln M(P)+(\ln2)\deg P`$. It is nondecreasing and $`d(x)=O(1+x)`$. On each dyadic interval the comparison with the actual degree gives

~~~math
 \sum_{N\le m<2N}|d_m-d(m)|\ll N^{9/5}(\ln(2N))^{2/5}.
~~~

Thus the contribution of $`d_m-d(m)`$ to $`\sum_m d_m m^{-s}a_s(m)`$ converges absolutely and locally uniformly for $`\Re s>9/5`$, with a bound independent of $`b`$. For the contribution of $`d(m)`$, sum by parts on each dyadic block. The endpoint size and total variation of $`d(m)m^{-s}`$ there are $`O_s(N^{1-\Re s})`$, so that part converges locally uniformly already for $`\Re s>1`$. Multiplication by $`\Gamma(s)`$ proves the extension. [Degree comparison, equation (3)](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md#the-mean-difference-between-the-actual-degree-and-the-degree-of-the-affine-minimum)

On the real segment $`2\le s\le 2.1`$ the remainder and its first three derivatives are $`O((\ln(2b))^4)`$ uniformly in the order and numerator. For $`d_m-d(m)`$ the same block estimate absorbs three extra logarithms. For $`d(m)`$ sum absolutely through $`m=b`$ using $`\sum_{m\le b}(\ln(2m))^3/m\ll(\ln(2b))^4`$. On each subsequent block $`N<m\le2N`$ starting at $`N=b,2b,4b,\ldots`$, use the bounded partial sums of $`a_s(m)`$ and its derivatives. The total cost is $`O(\sum_N b(\ln(2N))^3/N)=O((\ln(2b))^3)`$. This proves the uniform derivative bound.

At order two the cancellation can be written without a polylogarithm. Its values at $`1`$ and $`-1`$ give the exact identity

~~~math
 \frac{\mathcal M_{-1}(s)-2^{-s-1}\mathcal M_1(s)}
      {\Gamma(s)\zeta(s+1)}
    =(1-2^{-s-1})\sum_{m\ge1}\frac{(-1)^m d_m}{m^s},
    \qquad \Re s\ge2 .
~~~

The alternating series on the right continues through $`s=2`$ by the block argument. A bound on this alternating series alone leaves the common singular part unrestricted.

## The positive third difference

Put $`w_m=d_m/m^2`$, $`x_m=(1-m^{-u})/u`$ and $`W=\sum_m w_m x_m^3=T_u D`$. These are nonnegative. If $`h=0`$, the established degree-height estimate gives $`\sum_{\ln m\ge L}w_m\gg(\ln L/L)^3`$ at all large $`L`$. Since $`x_m\ge (1-e^{-1})\min(\ln m,1/u)`$, integration of this tail against $`3L^2`$ up to $`1/u`$ gives $`W\gg(\ln(1/u))^4`$. Hölder's inequality gives

~~~math
 \sum_m w_m x_m^k \le D(2)^{1-k/3}W^{k/3}, \qquad 0\le k\le3 .
~~~

This separates the cubic term from the lower differences even if the latter diverge. [Degree tail and its cubic moment](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md#a-local-mellin-test-for-the-product-itself)

Set $`B_b(s)=b^{-s-1}\Gamma(s)\zeta(s+1)`$ and $`\delta F(s)=(F(s)-F(s+u))/u`$. Iterating $`\delta(BD)(s)=B(s)\delta D(s)+(\delta B)(s)D(s+u)`$ gives the main term $`B_b(2)W`$ and, for $`k=0,1,2`$, terms bounded by

~~~math
 \binom3k\sup_{2\le s\le2+3u}|B_b^{(3-k)}(s)|\,
                \sum_m w_m x_m^k .
~~~

The derivative bound is $`O(b^{-3}(1+\ln b)^{3-k})`$ for small $`u`$. The third difference of the holomorphic remainder is bounded by the supremum of its third derivative on the segment. Uniformly for $`b\ge1`$, when $`W\ge1`$ this proves

~~~math
 \left|\frac{b^3 T_u\mathcal M_\xi}{W}-\Gamma(2)\zeta(3)\right|
 \ll \frac{b^3(\ln(2b))^4}{W}
       +\sum_{i=1}^3\left(\frac{1+\ln b}{W^{1/3}}\right)^i .
~~~

At $`b=1`$ the limit is $`\zeta(3)>0`$. The stated range of $`b`$ makes every term tend to zero and proves (1).

There is also a derivative version for each fixed order $`b`$. Under $`h=0`$, $`\sum_m w_m(\ln m)^3=\infty`$ by the same tail estimate. Consequently $`-D'''(2+u)\to\infty`$. Each derivative of order below three is smaller in absolute value by a factor tending to zero, by Hölder with weights $`w_m m^{-u}`$ and total mass at most $`D(2)`$. Differentiating the common singular part therefore yields $`\mathcal M_\xi'''(2+u)/\mathcal M_1'''(2+u)\to b^{-3}`$. The logarithmic lower bound in (1) was proved for the finite difference.

## Why the common cusp law permits divergent mass

Consider the comparison product with integer exponents $`e_m=\lfloor m(\ln\ln m)^3/(\ln m)^4\rfloor+1`$ for all sufficiently large $`m`$, and $`e_m=1`$ at the remaining indices. These exponents are eventually nondecreasing. They give the same holomorphic difference on $`\Re s>1`$ by summation by parts, now taking the monotone sequence itself for the comparison. Their mass above $`\ln m=L`$ is asymptotic to $`(\ln L)^3/(3L^3)`$ by the integral test and the substitution $`v=\ln m`$. Their cubic difference $`W`$ diverges at least as fast as $`(\ln(1/u))^4`$, and their limiting order-two fraction is exactly $`1/8`$. The rational-cusp comparison therefore permits this divergence even for a monotone sequence of integer exponents. To prove (2) for the winning degrees one must use more about the score minimization.
