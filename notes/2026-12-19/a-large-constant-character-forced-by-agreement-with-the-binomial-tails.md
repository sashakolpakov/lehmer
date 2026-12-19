# A large constant character forced by agreement with the binomial tails

Use the [integer counts and binomial targets](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) at an odd prime $p$ of bit length $n$ with multiplier $y$ of order at least $n$. Set $T_k(j)=0$ for $j>2k^3$. Write

~~~math
   b=\frac{\sum_a L(a)}{p L(0)},\qquad
   S_k=\sum_{j=1}^{2k^3}(T_k(j)-J(j))_+ .
~~~

Here $b$ is the [constant Fourier contribution](the-entire-match-series-in-one-prime-field.md#evaluating-the-tail). Only shortfalls count in $S_k$. In particular it is bounded by either the original discrepancy or the discrepancy after subtracting $b$ at every length.

## A restriction on the first powers and the entire tail

There is an absolute $c>0$ with the following property. Choose $0\le A\le\sqrt k$ and put

~~~math
       R=\left(\frac{k}{1+A}\right)^{2/3},\qquad
       W=\left\lfloor\exp\left(\min\left(cR,
                            \tfrac13 k^{1/3}\ln k\right)\right)\right\rfloor .
~~~

**Theorem.** For every sufficiently large $k$ and $n\ge k^4 W$, if $S_k\le A$ then

* Every nonzero integral polynomial $T$ of degree below $W$ vanishing at $y$ modulo $p$ has coefficient two-norm greater than $e^{cR}$.
* The constant character satisfies

~~~math
                \boxed{\displaystyle
                \ln(pb)\ge W\left(\tfrac12\ln R-O(1)\right).}          \tag{1}
~~~

In particular all sums on the first $W$ powers with coefficients from $0$ through $k$ are distinct. The theorem also gives an unconditional upper endpoint for uncentered agreement. For $M\ge 2k^3$,

~~~math
    \sum_{j=1}^M |J(j)-T_k(j)|\le A
       \quad\Longrightarrow\quad
    M-2k^3\le A p\exp\left[-W\left(\tfrac12\ln R-O(1)\right)\right].
                                                                        \tag{2}
~~~

At the threshold $A=\sqrt k$ we have $W=\exp((c+o(1))k^{1/3})$ and $\tfrac12\ln R=\tfrac16\ln k+o(1)$. For bounded $A$ the second term in the minimum defining $W$ takes over, and the coefficient of $\ln k$ in (1) becomes $1/3$. In both regimes the threshold on $p$ still allows $p$ to be arbitrarily large after $k$ is fixed. The factor multiplying $p$ in (2) depends only on $k,A$, so (2) does not rule out the [conditional examples](the-entire-match-series-in-one-prime-field.md#a-finite-test-for-the-infinite-sum) with small discrepancy through $p^{1-\varepsilon}$.

## From shortfalls to a lifting unit of restricted degree

Write $D=1-L(1)/L(0)$ and $G(u)=2\Phi(-\sqrt u)$ for the standard normal distribution function $\Phi$. By the [binomial comparison (2)](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail),

~~~math
          \sum_{j=1}^{2k^3}(G(j/k)-J(j))_+\le A+O(1).
~~~

By monotonicity $J(j)\le J(1)=1-D/2$ for $j\ge1$. Since $G(u)\ge1-\sqrt{2u/\pi}$, all the indices through $\lfloor kD^2/16\rfloor$ have shortfall against $G$ at least $D/4$. Hence

~~~math
                 D^2\ll 1/R,\qquad
          J(\lfloor vk\rfloor)\ge G(v)-o(1)\quad(v>0\text{ fixed}).    \tag{3}
~~~

For the second assertion average over the next $\lfloor k^{3/4}\rfloor$ indices, using $A\le\sqrt k$.

Suppose a polynomial $T$ violates the first conclusion. We adapt the [endpoint lifting argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#a-polynomial-valid-at-nearly-every-cut) at a threshold growing with $k$. Put $\ell=n+1$ and let $\Lambda_i$ be the lattice of integral coefficient vectors in width $i$ giving zero at $y$ modulo $p$. For $t>0$ take the greatest-rank minimizer $M_i(t)$ of

~~~math
     B_t(i)=\min_{M\subseteq\Lambda_i}
                  \big(\ln\det M+t(i-\mathop{\mathrm{rank}}M)\big).
~~~

Use Euclidean covolumes in the spans. Denote the codimension by $a_i(t)$ and the distance of the last coordinate vector from the span by $\alpha_i(t)$. At a sufficiently large **fixed** absolute threshold $t_0$, the [projection bounds](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes) and [endpoint estimates (10)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-endpoint-norm-and-the-determinant-increase) give, for $\ell/2\le i\le 4\ell/5$,

~~~math
      B_{t_0}(i)\ll \ell D,\qquad a_i(t_0)\ll\ell D^2,\qquad
                            \alpha_i(t_0)\ll D .
~~~

Both endpoint coordinates on these lattices map onto $\mathbb Z$. Increase the threshold to $t=2cR$, which exceeds $t_0$ for large $k$. By inclusion the same endpoint and codimension bounds hold with the same constants. Using the old minimizer as a trial lattice gives

~~~math
        \ln\det M_i(t)\le B_t(i)
             \le B_{t_0}(i)+(t-t_0)a_i(t_0)
             \ll \ell (D+tD^2).
~~~

By (3) we can choose $c$ so small that this is less than $\ell/100$ for large $k$. In particular $M_i(t)$ is saturated in the ambient lattice. It is primitive in $\Lambda_i$ by optimality, so otherwise the index in its saturation would be $p$, impossible since the saturation has covolume at least one. Each nonzero projection of a vector of $\Lambda_i$ perpendicular to the span of $M_i(t)$ has length at least $e^t$ by optimality against adjoining that vector. Consequently $T$, padded with zeros, belongs to every such $M_i(t)$.

The codimension is nonincreasing in this interval by padding and endpoint surjectivity. Since it is $o(\ell)$ we can take a consecutive pair $w,w+1$ with equal codimension. The [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) shows that $M_w(t)$ consists of all fitting multiples of a primitive polynomial $P$ with unit end coefficients. Indeed the two paddings into $M_{w+1}(t)$ together increase the rank by just one. Thus $P(y)=0$ modulo $p$ and $P$ divides $T$. The real minimum length in the span with last coordinate one equals $(1-\alpha_w(t)^2)^{-1/2}$. Jensen's inequality applied to this monic multiple gives

~~~math
                    \ln M(P)\le-\tfrac12\ln(1-\alpha_w(t)^2)\ll D^2.
~~~

A cyclotomic factor vanishing at $y$ would have conductor $v\ge n$ since it divides $X^v-1$. Its degree would be $\varphi(v)\ge v/(1+\log_2 v)>W$ for large $k$, using $n\ge k^4 W$ and $\ln W\le k^{1/3}\ln k/3$. Indeed, order the distinct prime factors $p_i$ increasingly from index one. Then $p_i/(p_i-1)\le(i+1)/i$, and there are at most $\log_2 v$ of them. This contradicts $P\mid T$ and $\deg T<W$. Therefore an irreducible factor vanishing at $y$ gives a nontorsion algebraic unit of degree $d\lt W$ and log measure $0<H\ll D^2$. It is [reciprocal](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) for large $k$.

## The initial slope rules out that degree

We use the [degree lower bound of Louboutin](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) at the upper degree cutoff $U=\exp(k^{1/3}\ln(k)/3)$. The function $\ln\ln x/\ln x$ is eventually decreasing and bounded degrees give a fixed positive gap. Since $d\lt W\le U$,

~~~math
      H\ge (9/4-o(1))\left(\frac{\ln\ln U}{\ln U}\right)^3 ,
                   \qquad kH\ge9/4-o(1)>2 .                           \tag{4}
~~~

For this unit the hypotheses of the [exact match profile (1)–(2)](the-exact-match-profile-through-logarithmically-many-decay-times.md#statement-for-the-finite-counts) hold. Indeed $d\ln(10\ell)/\ell=o(k^{-2})$ by $n\ge k^4 W$ and the upper bound on $\ln W$. Thus $\ell H+d\ln(10\ell)\lt\ln p$, and the [embedding box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) gives $-\ell^{-1}\ln(N_\ell(0)/4^\ell)\le H+o(k^{-2})\le H+H^{5/4}$.

Fix $u>0$ and put $m=\lfloor u/H\rfloor$. In the profile formula the positive semidefinite matrix $K$ is the sum of two Gram matrices with respective eigenvalues $e^{2r_i}-1$ and $1-e^{-2r_i}$, up to zeros, where $r_i\ge0$ and $\sum_i r_i=mH$. This follows from the [two complementary matrices](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-determinant-and-two-complementary-matrices). Hence $`\mathop{\mathrm{tr}} K\ge4mH`$. Keeping the linear term of the determinant gives

~~~math
 \begin{aligned}
     J(m)&\le \frac2\pi\int_0^{\pi/2}
                \left(1+\frac{mH}{\sin^2\theta}\right)^{-1/2}
                          d\theta+o(1)
       \\ &=1-\frac2\pi\arctan\sqrt u+o(1).
 \end{aligned}
~~~

For the integral use $x=\cos\theta$. On the other hand $m\le\lfloor uk/2\rfloor$ by (4), so (3) gives $J(m)\ge G(u/2)-o(1)\ge1-\sqrt{u/\pi}-o(1)$. These bounds are incompatible for a sufficiently small fixed $u>0$, since $2/\pi>1/\sqrt\pi$. This excludes $T$. Differences of the claimed digit words have norm at most $k\sqrt W\le e^{cR}$, proving injectivity.

## High moments of a positive character product

Let $`E_{s,l}=\{x:F_s(x)\ge l\}`$ for positive integers $l$. The [level decomposition](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison) gives

~~~math
   \omega_z=\frac{\sum_{s,l}|\sum_{x\in E_{s,l}}e^{2\pi i zx/p}|^2}{pL(0)},
     \qquad
   J(j)=\sum_z\omega_z K_j(z),\qquad
   K_j(z)=\prod_{i=0}^{j-1}\cos^2(\pi zy^i/p).
~~~

The weights sum to one and $\omega_z\le\omega_0=b$. Put $r=\lfloor R\rfloor$. By convexity,

~~~math
            J(W)^r\le\sum_z\omega_z K_W(z)^r
                       \le pb\left(\frac{\binom{2r}r}{4^r}\right)^W .
                                                                        \tag{5}
~~~

Indeed the uniform average of $K_W^r$ is the probability that the sum of $r$ independent binary differences of width $W$ returns to zero. Each coefficient is between $-r$ and $r$. Since $r\le k$ the first part forces every coefficient to vanish separately, which gives the exact central binomial power.

Finally the [lower bound for ordinary matches (1)](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md) gives $J(W)\gg\exp(-CWD^2)$ since $W\le\ell/8$. We have $rD^2=O(1)$ by (3) and $r=o(W)$. Taking logs in (5) and applying Stirling's formula proves (1). At every length $J(j)\ge b$ by the same positive Fourier representation. Since the target vanishes beyond $2k^3$, (2) follows.
