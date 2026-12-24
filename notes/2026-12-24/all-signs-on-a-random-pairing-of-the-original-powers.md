# All signs on a random pairing of the original powers

## Counting the exceptional pairings

Let $n=2^j$, let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Write

~~~math
       Y(b)=\sum_{i=0}^{n-1} b_i x^i,\qquad
       S=\ln|Y(\{0,1\}^n)|,\qquad s=S/n .
~~~

Let $`s_j`$ be the minimum of $s$ at this bit length. Assume $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s\le(1+O(1/j))s_j`$ and $s\to0$.

For a perfect matching $M$ of the positions, choose whether the bits on each pair are equal or complementary. Choose the first bits of the pairs uniformly subject to at most $h$ independent affine binary equations. Define $`R_h(M)`$ as the **minimum** of $`-\ln\max_y\Pr(Y(b)=y)`$ over all those choices, with consistent equations. Let $`P_n=(n-1)!!`$ be the number of perfect matchings.

Uniformly for $0\le\rho\le1$ and $0\le h\le n/2$,

~~~math
    \boxed{\displaystyle
       \#\{M:R_h(M)\le\rho S\}
          \ \le\ P_n^{\,\rho+8h/n+O(\sqrt{s}+\ln\ln n/\ln n)} .}    \tag{1}
~~~

Thus if $h=o(n)$, the probability that **some** choice loses a fixed fraction $\epsilon$ of $S$ is at most $\exp(-(\epsilon-o(1))n\ln n/2)$ for a uniform pairing. The [bound for every pairing](aligning-two-copies-of-an-arbitrary-signed-matching.md#a-power-gain-without-a-hypothesis-on-the-distances) allows a greater loss.

In particular, with probability tending to one over $M$, the following holds simultaneously for all fibers $\mathcal F$ of $Y$ of size at least $2^n e^{-S-u}$, for any given $u=o(S)$ with $u\ge0$. For $b$ uniform on $\mathcal F$ the vector of pair parities has largest atom at most

~~~math
                              2^{-n/2}\exp(o(S)).
~~~

Indeed take $h=0$ and let $\epsilon$ tend to zero sufficiently slowly. Each prescribed vector allows at most $2^{n/2}\exp(-(1-\epsilon)S)$ elements of any fiber. Divide by the lower bound on $`|\mathcal F|`$.

## A moment of order proportional to the log length divided by the rate

Use the [retained lift and estimates (3)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). There is an algebraic unit $\alpha$ of degree $d$ with $H=\ln M(\alpha)$ such that all equalities of binary readings coincide at $\alpha$ and $x$, and

~~~math
     S=nH(1+O(1/\ln n)),\qquad
     H\gg(\ln\ln n/\ln n)^3 .
~~~

Write $`v_i`$ for the integral power-basis column of $\alpha^i$. Put

~~~math
        k=\left\lfloor nH/(\ln n)^3\right\rfloor,\qquad
        q=\left\lfloor\frac{\ln k}{2H}\right\rfloor .
~~~

Then $\ln k=\ln n-O(\ln\ln n)$ and $kq\ln(3q)=O(n)$. We prove for uniform $M$ that

~~~math
      \boxed{\displaystyle
        \mathbb E_M e^{-qR_h(M)}
          \le\exp\left(-(1-O(\sqrt H))qnH+4h\ln k+O(n)\right).}    \tag{2}
~~~

Indeed this implies (1) by multiplying by $`P_n e^{q\rho S}`$, since $`\ln P_n=(n/2)\ln n+O(n)`$ and $qH=(\ln k)/2+O(H)$.

For each $M$ take signs $`\sigma_{ij}\in\{-1,1\}`$ and checks realizing the minimum. By the [Fourier bound in the proof of (5)](the-exceptional-distances-of-a-signed-matching.md#from-the-projection-to-the-largest-atom), there is a submatching $J$ omitting at most $4h$ edges such that

~~~math
      e^{-R_h(M)}
       \le \int_{\mathbb T^d}
          \exp\left(-\frac12\sum_{\{i,j\}\in J}
                     \|(v_i+\sigma_{ij}v_j)^{\mathsf T}y\|^2\right)dy .
~~~

Here $\mathbb T=\mathbb R/\mathbb Z$ and the norm is distance to zero. On $\mathbb T^q$ use the Euclidean product distance. Take $q$ independent copies of Haar measure and put

~~~math
       t_i=(v_i^{\mathsf T}y_\ell)_{1\le\ell\le q},\quad
       C_{ij}=\min\left\{\ln k,\ \tfrac12\|t_i-t_j\|^2,
                                      \ \tfrac12\|t_i+t_j\|^2\right\},
       \qquad W_{ij}=e^{-C_{ij}} .
~~~

In the $`q`$th power of the integral the sign is shared by all $q$ copies. Allow that sign to be chosen after seeing the phases. Each missing edge costs at most $\ln k$ when restored. Thus, writing $dy$ for product Haar measure,

~~~math
       \mathbb E_M e^{-qR_h(M)}
        \le e^{4h\ln k}\int\mathbb E_M
                           \prod_{\{i,j\}\in M} W_{ij}\,dy .          \tag{3}
~~~

## From a pairing to a short list of centers

Fix the phases and set $`r_i=-\ln(n^{-1}\sum_j W_{ij})`$. The square of the sum of the matching weights is at most the permanent of $W$. In the union of two ordered perfect matchings, each even cycle of length at least four has two alternating assignments to the matchings, corresponding to its two orientations in a permutation. A doubled edge gives a transposition. The weights agree by symmetry, and all remaining terms of the permanent are nonnegative. Bounding the permanent by the product of row sums gives

~~~math
        \mathbb E_M\prod_{\{i,j\}\in M} W_{ij}
                       \le\exp\left(O(n)-\tfrac12\sum_i r_i\right).
~~~

Draw $k$ positions independently and uniformly with replacement, forming a list $A$. Write $`B_i=\min_{j\in A} C_{ij}`$. At least $`e^{-r_i}/2`$ of the positions have weight $`W_{ij}\ge e^{-r_i}/2`$, since the mean weight is $`e^{-r_i}`$ and every weight is at most one. Therefore

~~~math
       \mathbb E_A B_i
          \le r_i+\ln2+(\ln k-r_i)\exp(-ke^{-r_i}/2)
          \le r_i+O(1).
~~~

Use $`0\le r_i\le\ln k`$ and boundedness of $(\ln z)e^{-z/2}$ for $z\ge1$. By Jensen the matching expectation is at most $`e^{O(n)}\mathbb E_A\exp(-\tfrac12\sum_i B_i)`$.

Use a grid in $\mathbb T^q$ with $\lceil\sqrt q\rceil$ equally spaced points per coordinate. Replace each $`t_j`$ for $j\in A$ by a grid point within distance one, and let $D$ consist of these points and their negatives. With $c=1/8$ and $T=(\ln k)/2$, define

~~~math
            V_D(t)=\min\left\{T,\ c\min_{a\in D}\|t-a\|^2\right\}.
~~~

Then $`\tfrac12 B_i\ge V_D(t_i)-1/4`$ by $(u+1)^2\le2u^2+2$. There are at most $\exp(O(kq\ln(3q)))=\exp(O(n))$ possible lists of grid points. Bounding the maximum of the corresponding integrands by their sum **before** integrating removes their dependence on the phases. Consequently the integral in (3) is at most

~~~math
        e^{O(n)}\max_D\int\exp\left(-\sum_i V_D(t_i)\right)dy .      \tag{4}
~~~

## The charge against any fixed list of centers

Fix any $D\subset\mathbb T^q$ with $`1\le|D|\le2k`$. Insert the potentials in increasing order of $i$. Under probability proportional to $`\exp(-\sum_{b<i}V_D(t_b))\,dy`$, for any fixed $a\in D$,

~~~math
             \|t_i-a\|^2\quad\text{stochastically dominates}\quad
                          \sum_{\ell=1}^q X_\ell^2,                   \tag{5}
~~~

where the $`X_\ell`$ are independent with density proportional to $e^{-w x^2}$ on $[-1/2,1/2]$ and $w=c/(e^{2H}-1)$.

Here is the conditional version of the [truncated Gaussian comparison](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) needed for (5). Fix all $`y_j`$ except $`y_\ell`$. Choose $u\in\mathbb R^d$ minimizing $`\kappa=\sum_{b<i}(v_b^{\mathsf T}u)^2`$ under $`v_i^{\mathsf T}u=1`$. Then $\kappa\le1/(e^{2H}-1)$ by the [ordinary power increments](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), with $\kappa=0$ at a rank increase.

Write $`y_\ell=z+(a_\ell+t)u`$, with $z$ Haar on the full kernel of $`v_i^{\mathsf T}`$ on the torus and $-1/2\le t\le1/2$, using a real representative of $`a_\ell`$. Before weighting, this parametrizes Haar measure. At fixed $z$, the old weight times $e^{c\kappa t^2}$ is convex in $t$. Indeed each old factor is the maximum of $e^{-T}$ and the shifted Gaussians from the centers and the integer translates in this coordinate, with the other coordinates fixed. In each product of choices the added quadratic cancels all negative quadratic terms or leaves a nonnegative quadratic coefficient. Taking the supremum and then integrating over $z$ preserves convexity.

If $f$ is the resulting unnormalized density of $t$ before multiplication by $e^{c\kappa t^2}$, then $(f(t)+f(-t))e^{c\kappa t^2}$ is even and convex, hence nondecreasing for $t\ge0$. The density ratio for $`|t|`$ against $`|X_\ell|`$ is therefore nondecreasing since $w\ge c\kappa$. This proves conditional stochastic domination in one coordinate. It persists on conditioning only on earlier coordinates by averaging. Successive conditioning on those coordinates gives (5).

Set $\delta=32\sqrt H$, which is less than one for sufficiently small $H$. Before truncation the Gaussian has variance $(e^{2H}-1)/(2c)\ge H/c$. The probability of truncating a single coordinate is $O(e^{-c'/H})$ for some absolute $c'>0$. Thus for every $a\in D$,

~~~math
       \Pr\{c\|t_i-a\|^2\le(1-\delta)qH\}
          \le \exp\left(-\delta^2 q/4+O(qe^{-c'/H})\right)
          \le e^{-\delta^2 q/8}.
~~~

Indeed the untruncated lower tail follows by applying Markov's inequality to $e^{-\lambda Z}$ for a sum $Z$ of $q$ independent standard normal squares, with mean transform $(1+2\lambda)^{-q/2}$ and $\lambda=\delta/(2(1-\delta))$. Conditioning on all truncations costs the reciprocal of their joint retention probability.

Now $qH\le T$ and $qH\ge(\ln k)/3$ for large $n$. A union bound over $2k$ centers makes the probability that $`V_D(t_i)\le(1-\delta)qH`$ at most $e^{-2qH}$. The conditional weight ratio at this step, namely the expectation of $`e^{-V_D(t_i)}`$ under the preceding tilted measure, is at most $2e^{-(1-\delta)qH}$. Multiplying over $i$ proves (2) from (3) and (4).

The argument bounds the relative abundance of exceptional pairings. It leaves open whether a vanishing ordinary rate $s$ forces even one such pairing.
