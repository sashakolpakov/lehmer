# Ordinary subset counts from the minimum determinant of relations

Let $g_1,\ldots,g_n$ be elements of an abelian group, let $K$ be the number of distinct sums of subsets of this list, and put $`L=\{v\in\mathbb Z^n:\sum_i v_i g_i=0\}`$. Write $D(U)$ for the Euclidean covolume of a lattice in its own span. Suppose, for some $0<\delta\le1$, that $`D(U)\ge e^{\delta\,\mathrm{rank}(U)}`$ for every sublattice $U\subseteq L$. Then at **every width**,

~~~math
                 \log K\ge\frac{\delta n}{4B},                     \tag{1}
~~~

where the following choices use natural logarithms except in the definition of $B$:

~~~math
 s=\max\!\left(12,e^\delta\sqrt{2e\log(4/\delta)}\right),\quad
 M=\left\lceil s\sqrt{\frac{\log(8/\delta)}\pi}\right\rceil,\quad
 B=\lceil\log_2(2M+1)\rceil .
~~~

In particular $B=O(1+\log\log(4/\delta))$. At $\delta=1/4$ a four-digit estimate gives the stronger $\log K\ge n/18$.

For a prime $p$, let $x\in\mathbb F_p^\times$ have order $q\ge2$. Choose **any $n$ distinct positions** from one period $1,x,\ldots,x^{q-1}$. The determinant hypothesis holds with $\delta=\min(1/4,(\log p)/q)$. Thus throughout $q\le4\log p$ there are at least $e^{n/18}$ distinct ordinary subset sums. For the corresponding list of any $n$ distinct complex $`q`$th roots of unity, $e^{n/18}$ holds for every $q$. [Exact minimum determinant for the full orbit and its restriction to sampled positions](the-exact-minimum-determinant-of-cyclotomic-relations.md)

## Gaussian masses of the successive lattice quotients

For a lattice $T$ put $`\rho_s(T)=\sum_{v\in T}\exp(-\pi\|v\|^2/s^2)`$. A stable lattice has determinant one and every sublattice has determinant at least one. In $L$ take a nonzero sublattice attaining the minimum of $D(U)^{1/\mathrm{rank}(U)}$. A minimum exists since exterior powers of a lattice are discrete. Call this sublattice $\Gamma$, its rank $h$, and its determinant radius $r=D(\Gamma)^{1/h}$. It is primitive, since otherwise saturation lowers its determinant. Then $\Gamma/r$ is stable. The projected lattice $L/\Gamma$ satisfies the same determinant lower bound with radius $r$, by applying minimality to the inverse image of each sublattice of the quotient and multiplying covolumes. Iterate there. Each block has radius $r\ge e^\delta$. The dual of a stable lattice is also stable: for a primitive sublattice of the dual its determinant equals that of its annihilator in the original lattice, by quotient projection and duality. [Stable filtration and duality](https://arxiv.org/pdf/2610.29238#page=2)

Gaussian mass on a translate of a lattice is at most its centered mass by Poisson summation. Summing on fibers of the successive quotient maps bounds $\rho_s(L)$ by the product of the block masses. For any stable block $T$ normalized to determinant one, use $\rho_v(T)\le(1-e^{-1/(2ev^2)})^{-h}$ on $T$ and its dual. For $rT$ this gives, allowing either bound,

~~~math
 \frac{\rho_s(rT)}{s^h}
 \le\min\left\{
 \frac1{s(1-e^{-r^2/(2es^2)})},
 \frac1{r(1-e^{-s^2/(2er^2)})}
 \right\}^{h}.                                                     \tag{2}
~~~

The second term uses Poisson summation. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

For $s\ge e^\delta$, the first term on $r\ge s$ is largest at $r=s$. On $e^\delta\le r\le s$ the denominator in the second term attains its minimum at an endpoint. Indeed the derivative of $r(1-e^{-a/r^2})$ is $1-(1+2z)e^{-z}$, $z=a/r^2$. The function changes from increasing to decreasing just once, since $e^z=1+2z$ has one positive solution. Consequently all blocks in (2) are bounded by $F^h$ for

~~~math
 F=\max\left\{\frac1{s(1-e^{-1/(2e)})},
              \frac{e^{-\delta}}{1-\exp(-s^2/(2e e^{2\delta}))}\right\}.
~~~

If $L$ has rank below $n$, each unused dimension contributes $1/s\le F$ to $\rho_s(L)/s^n$. This proves $\rho_s(L)/s^n\le F^n$, including $L=0$.

## Passing from Gaussian digits to an ordinary subset

Use independent integer digits with probabilities proportional to $\exp(-\pi j^2/s^2)$. Every endpoint probability of their sum on the $g_i$ is at most $F^n$. Indeed the numerator is a translated Gaussian sum on $L$, with a factor at most one for any displacement perpendicular to its span. The denominator $\rho_s(\mathbb Z)^n$ is at least $s^n$ by Poisson summation.

Let $1-\tau$ be the one-digit mass of $[-M,M]$. The cube has mass $(1-\tau)^n$, so its words give at least $((1-\tau)/F)^n$ distinct endpoints. Add $M$ to each digit and express it in $B$ binary places. Every resulting endpoint is a fixed translate of a sum of $B$ dilates of the original binary support. The cube therefore gives at most $K^B$ endpoints, proving

~~~math
              \log K\ge \frac n B\log\left(\frac{1-\tau}{F}\right).
                                                                    \tag{3}
~~~

The displayed choice of $s$ gives $F\le e^{-\delta/2}$. For the second term use $-\log(1-\delta/4)\le\delta/3$. For the first, $12(1-e^{-1/(2e)})>e^{1/2}$. Monotonicity of the Gaussian and the integral tail bound give $\tau\le s\exp(-\pi M^2/s^2)/(\pi M)\le\delta/8$. Hence $1-\tau\ge e^{-\delta/4}$ and (3) proves (1).

For $\delta=1/4$ choose $s=8$ and $M=7$, so $B=4$. The two terms defining $F$ are respectively less than $0.745$ and $0.780$, hence $F<e^{-0.248}$. The Gaussian is convex for arguments at least $7.5$. Bounding its value at each integer $j\ge8$ by its integral on $[j-1/2,j+1/2]$ gives

~~~math
       \tau\le\frac2s\int_{7.5}^\infty e^{-\pi x^2/s^2}\,dx
         \le\frac{s}{7.5\pi}e^{-\pi(7.5/s)^2}<0.022 .
~~~

Thus $1-\tau>e^{-0.023}$ and (3) yields $\log K>(0.248-0.023)n/4>n/18$. The full-orbit determinant formula supplies a positive uniform exponent for fixed $q/\log p$ bounds. Its term $(\log p)/q$ can approach zero when that ratio is unbounded.

Using the sharp cyclotomic constant in the same comparison yields $\log K\ge n/16$ for any $n$ distinct complex roots of unity from one orbit. It also gives this bound in the prime group when $q\le(25/7)\log p$. Indeed the verified minimum normalized determinant exceeds $7/25$. Use $\delta=7/25$, $s=8$ and $M=7$ in (2) and (3). The first term defining $F$ remains below $0.745$, the second is less than $0.758$, and $0.758<e^{-0.276}$. Thus $\log((1-\tau)/F)>0.276-0.023>1/4$, and division by four gives the claim. [Sharp determinant constant](the-prime-prefix-attaining-the-cyclotomic-cut-constant.md)
