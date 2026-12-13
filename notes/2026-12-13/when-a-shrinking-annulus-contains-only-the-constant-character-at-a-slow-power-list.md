# When a shrinking annulus contains only the constant character at a slow power list

For a prime $p$, put $n=\lceil\log_2p\rceil$. Write $Y_n(z)$ for the number of distinct binary subset sums of the first $n$ powers and put
```math
 E(z,r)=\left\{h\in\mathbb F_p:
    \left|n^{-1}\sum_{i=0}^{n-1}e^{2\pi i h z^i/p}\right|\ge1-r\right\}.
```
Let $\alpha$ be any fixed nontorsion algebraic unit with minimal polynomial $P$, degree $d$ and Mahler measure $M$. Its ordinary binary growth rate is $s=\lim_{j\to\infty}j^{-1}\ln Y_j(\alpha)$, which exists by submultiplicativity. Fix $B\ge1$. For **any prescribed radius** $r=r(n)>0$ with $nr=o(\ln n)$ there is a positive density of primes at which the following assertions hold together.

* At every scalar root $y$ of $P$, there are growing prime integers $q=o(n)$ and unique $x$ with $x^q=y$. They satisfy $`\mathop{\mathrm{ord}}_p(x)=\mathop{\mathrm{ord}}_p(y)>\sqrt p/(\ln p)^2`$ and $\ln Y_n(x)=ns+o(n)$.
* At **every** integer stride $1\le a\le n^B$ with $q\nmid a$, the annulus $E(x^a,r)$ consists of zero alone.
* If $\ln(1/r)=o(n)$ and $M<2$, the first stride at which a nonzero frequency reappears is exactly $q$. At that stride the number of frequencies is $p^{1-\log_2 M+o(1)}$.

At the original tolerance $r=1/n$, for example, Lehmer's degree-ten Salem number gives $Y_n(x)=p^{0.23423252\ldots+o(1)}$ with no nonconstant frequency in the annulus. At $x^q$ the same radius contains $p^{0.76576748\ldots+o(1)}$ frequencies. Both multipliers have the same order. A separate kernel proof estimates the number of survivors for a larger range of strides and tracks the first binary relation. [Kernel and first binary relation](the-first-stride-recovering-many-thin-annulus-frequencies-at-a-radical.md) · [Fixed-unit annulus formula](reading-conjugate-moduli-from-two-consecutive-spectral-annuli.md)

## A finite-group equivalent with a spectral assumption

Fix any radius $0<r(n)=o((\ln n)/n)$, for example $1/n$. Lehmer's conjecture is equivalent to the following statement involving only prime cyclic groups.

There exist $\delta>0$ and a relative-density-one set of primes such that for every sufficiently large prime in the set and every $x$ of order greater than $\sqrt p/(\ln p)^2$, if $`E(x,r)=\{0\}`$ then $Y_n(x)\ge p^\delta$.

In one direction, the published finite-field formulation under Lehmer gives this lower bound outside a density-zero set even without the spectral assumption. Its degree cutoff at an odd prime includes binary polynomials on precisely these $n$ sites, and its order cutoff is smaller. In the reverse direction failure of Lehmer supplies a nontorsion unit with $\ln M<\delta\ln2$. The construction here preserves its binary exponent and gives $`E(x,r)=\{0\}`$ on a positive-density set of primes. The packing bound $s\le\ln M$ then contradicts the proposed finite-group assertion. This equivalence uses the exact absence of every nonconstant frequency at a single window. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Choosing all the radicals on the same primes

Work in a dyad $X=2^{n-1}<p<2X$. Choose $\lambda\to\infty$ as slowly as desired with $\lambda\le\ln n$ and $\lambda n r=o(\ln n)$. Take all primes $q$ in $[6n/\ln\lambda,12n/\ln\lambda]$. Eventually $q<n/4$ and $q=n^{1-o(1)}$. The number of choices is comparable to $`n/(\ln\lambda\,\ln n)`$ by the prime number theorem. Remove primes $p\equiv1\pmod q$ for any of them. The fraction removed is $O(1/\ln n)+o(1)$ by the Siegel–Walfisz estimate uniformly in these moduli and the sum of their reciprocals. At every remaining prime taking a $`q`$th root in $\mathbb F_p^\times$ is a bijection preserving the order. Primes splitting in the fixed splitting field of $P$ have positive density. All further exceptions below have density zero among all primes. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html) · [Frobenius density theorem](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

Let $K=\mathbb Q(\alpha)$ and $\beta^q=\alpha$. For all sufficiently large primes $q$, the degree of $\beta$ over $K$ is $q$. Indeed if its degree is $k<q$, its norm $v$ satisfies $v^q=\alpha^k$. Bézout gives a $`q`$th root of $\alpha$ in $K$. Such a root is an algebraic integer and all its conjugate moduli are bounded independently of $q$. Only finitely many elements of $K$ lie in this bounded part of its integer lattice. A nontorsion $\alpha$ therefore has such roots for only finitely many $q$. In particular $P(T^q)$ is irreducible, its Mahler measure is $M$, and each scalar root $x$ defines reduction of $\mathbb Z[\beta]$. For $q\nmid a$, $K(\beta^a)=K(\beta)$, so the first $q$ powers of $\beta^a$ are independent over $K$.

The number of dyadic primes with a scalar root of $P$ of order at most $U$ is bounded by $(dU\ln2+U(U+1)\ln M/2)/\ln X$. This follows by multiplying the nonzero norms of $\alpha^j-1$ for $1\le j\le U$. Taking $U=2\sqrt X/(\ln X)^2$ proves the asserted order on deleting a density-zero set.

## A positive Fourier weight with a small mean

Put $m=\lfloor n/2\rfloor$ and for $z=x^a$ form the weight
```math
 F_z(g)=\exp\left[-\lambda\sum_{i=0}^{m-1}
                         (1-\cos(2\pi g z^i/p))\right].
```
Let the $D_i$ be independent differences of two Poisson random variables, each with mean $\lambda/2$. Fourier inversion gives $p^{-1}\sum_g F_z(g)=\Pr(\sum_iD_i z^i=0)$. Write $Q$ for the corresponding probability at $\beta^a$. Condition on the variables outside the first $q$ positions. Independence of the powers fixes at most one possible vector of the first $q$ integers if the sum is to vanish. The maximum atom of each $D_i$ is at most $C/\sqrt\lambda$ by integrating $\exp[-\lambda(1-\cos(2\pi t))]$ on the unit circle. Thus $Q\le(C/\sqrt\lambda)^q\le e^{-2n}$ for all sufficiently large $n$.

For fixed integer values of the $D_i$, let $W=\sum_iD_i\beta^{ai}$. When $W\ne0$,
```math
 \ln |N(W)|\le dq\ln(1+\textstyle\sum_i|D_i|)+am\ln M.
```
The norm is in $\mathbb Q(\beta)$. Every dyadic prime where $W$ reduces to zero at any marked root divides it. Jensen's inequality bounds the expected first logarithm by $\ln(1+m\lambda)$. Hence for each $q,a$, the sum over dyadic primes of the maximum, over the marked roots, of the modular probability minus $Q$ is at most $(dq\ln(1+m\lambda)+am\ln M)/\ln X$. For primes with no root take this maximum as zero. This argument uses nonnegative extra collision probabilities and works without a ramification assumption.

There are at most $n$ choices of $q$ and $n^B$ choices of $a$. Summing and then applying Markov's inequality removes $o(X/\ln X)$ primes and gives simultaneously, with $C_B=2B+5$,
```math
                        \sum_{g\in\mathbb F_p}F_{x^a}(g)\le n^{C_B}
             \qquad (q\nmid a,\ 1\le a\le n^B).                         \tag{1}
```

## One surviving frequency would give too many terms in the mean

Fix an integer $L>C_B+2$. After deleting polynomially many further primes in $n$, all sums of $L$ distinct members of $1,z,\ldots,z^{q-1}$ are different at every marked $z=x^a$ under consideration. Indeed a difference is nonzero natively by the independence of the first $q$ powers over $K$. There are at most $n^{2L}$ differences per pair $q,a$; each of their norms has logarithm at most $dq\ln(2L)+aq\ln M$. These exclusions still have density zero.

Suppose $h\ne0$ belongs to $E(z,r)$, and set $w=(z-1)h$. The order bound gives $z\ne1$ at all these strides. The unit phases $e^{2\pi i h z^i/p}$ have sum of squared distances to their mean at most $2nr$. Adjacent squared chord lengths therefore sum to at most $8nr$. In particular
```math
        \sum_{i=0}^{n-2}(1-\cos(2\pi w z^i/p))\le4nr .
```
For each $L$-element subset $J$ of $[0,q)$ take $g=w\sum_{t\in J}z^t$. These $g$ are distinct. By the triangle inequality on unit chords and Cauchy–Schwarz, their energy in (1) is at most $4L^2nr$, since all shifted positions $i+t$ lie between $0$ and $n-2$. Each contributes at least $\exp(-4L^2\lambda nr)=n^{-o(1)}$ to (1). There are $\binom qL=n^{L-o(1)}$ of them, contradicting (1). This proves exact extinction.

## Ordinary binary sums and the first stride with a nonconstant frequency

At $\beta$ the $q$ position classes modulo $q$ are independent over $K$. Their lengths are $\lfloor n/q\rfloor$ or $\lceil n/q\rceil$, and their binary supports multiply. These lengths tend to infinity, so $\ln Y_n(\beta)=ns+o(n)$ uniformly over the chosen $q$. Choose one binary representative per distinct native value and use the uniform law on those representatives. Its native collision probability is $1/Y_n(\beta)$. The same norm argument for the difference of two independent representatives bounds the total excess collision probability over the dyadic primes by $(dq\ln(1+n)+n\ln M)/\ln X$ per $q$. Simultaneously for all $q$, outside a density-zero set the modular collision probability of this law is at most $1/Y_n(\beta)+n^5/X$. The reciprocal lower bounds $Y_n(x)$, while reduction gives $Y_n(x)\le Y_n(\beta)\le2^n$. The asymptotic rate follows even when $s=\ln2$.

At stride $q$, the multiplier is the original scalar reduction of the fixed unit. The fixed-unit annulus formula gives the claimed count if $M<2$ and $\ln(1/r)=o(n)$. At a real Salem number $1<\alpha<2$, adjacent gaps among the ordered native binary endpoints are at most one by induction, giving $Y_j(\alpha)\ge\alpha^j$. Packing in the fixed conjugate lattice gives $Y_j(\alpha)\le(1+2j)^d M^j$ for every unit. Thus $s=\ln M$ in the Salem example. [Packing native endpoints](an-every-prime-binary-growth-bound-from-a-short-return-and-an-annulus-count.md)

## What a collection of stride tests must cover

On the same primes, any set of strides in $[1,n^B]$ that detects a nonconstant frequency for each of this family of marks must contain $`\gg_B n/(\ln n\,\ln\lambda)`$ strides. A successful stride for a given $q$ must be divisible by $q$, and any one stride is divisible by at most $B+1$ candidate primes for large $n$. This also holds for a procedure whose choices depend only on earlier annulus counts, up to the first count exceeding one. A separate choice using additional information about the multiplier lies outside this lower bound.

If the binary growth exponent may exceed $s/\ln2$ by any fixed $\epsilon>0$, take $\lambda$ to be a sufficiently large constant in the proof. Then $q$ lies in a fixed small linear range of $n$, so all the block lengths exceed any prescribed threshold depending on $\epsilon$ and $\alpha$. The native support upper bound is $p^{s/\ln2+\epsilon}$ for large primes. The same proof of (1) and extinction works after choosing the constant so that $(C/\sqrt\lambda)^q\le e^{-2n}$ and $q<n/4$. The necessary number of strides then improves to $\gg_{\alpha,B,\epsilon} n/\ln n$.

For any nontorsion unit, packing gives $s\le\ln M$. Consequently a positive uniform exponent from the mere absence of nonzero frequencies at $r=1/n$, even at these large orders on density-one primes, would itself imply Lehmer's conjecture. The proof constructs no nontorsion unit of measure arbitrarily close to one. Its conclusion isolates the need for uniform control of the binary growth of the underlying units.

## Almost a full prime field with wider digits in a short prefix

The equivalent finite-group question can impose a second condition on precisely the same marks. Fix any integer digit cap $b=b(n)\to\infty$ with $\ln b=o(n)$. Take
```math
 m_b=\left\lfloor\frac{(n-1)\ln2-\sqrt n}{\ln(2b+1)}\right\rfloor .
```
One may require that all $(b+1)^{m_b}=p^{1-o(1)}$ sums with digits $0,\ldots,b$ on the first $m_b$ powers of $x$ are distinct. The prefactor $(b+1)^{m_b}$ is below $p$ by construction. One may also require, for any prescribed $f(n)\to\infty$, that all binary sums of the first $\lfloor n/f(n)\rfloor$ powers are distinct. Both conditions hold simultaneously at all the constructed marks, even at every stride $a\le n^B$ not divisible by $q$.

To see this choose $\lambda$ still more slowly with $\ln\lambda=o(\min(f,\ln b))$. Then $m_b<q$ and $\lfloor n/f\rfloor<q$. Each nonzero word of width $m_b$ and height at most $b$ at $\beta^a$ is nonzero by independence over $K$. Its norm has log absolute value at most $dq\ln(1+m_b b)+am_b\ln M$, which is polynomial in $n$ since $\ln b=o(n)$ and $a\le n^B$. There are at most $(2b+1)^{m_b}\le X\exp(-\sqrt n)$ such words. A union bound over these words and the polynomially many pairs $q,a$ excludes $o(X/\ln X)$ primes. This transfers full digit injectivity. The binary words use at most $3^{\lfloor n/f\rfloor}=X^{o(1)}$ differences and the identical argument applies. Finally $m_b\ln(b+1)/\ln p\to1$ by $b\to\infty$ and $\ln b=o(n)$. For example, $b=\lceil\ln n\rceil$ already gives $p^{1-o(1)}$ wider-digit endpoints in about $\ln p/\ln\ln n$ positions. The number of distinct endpoints from the actual binary digits over the entire width still has exponential rate $s$.

## Any prescribed shrinking radius

For the weaker conclusion $|E(x^a,r)|=p^{o(1)}$, the same construction works for **any** prescribed $r\to0$, however slowly. Choose $\lambda\to\infty$ with $\lambda\le\ln n$ and $\lambda r=o(1)$, and keep the same dyadic prime family. For each surviving $h$, its distinct image $g=(z-1)h$ satisfies $F_z(g)\ge\exp(-4\lambda nr)$. Thus (1) bounds the count by $n^{C_B}\exp(4\lambda nr)$. If two disjoint windows at the original multiplier may have an adjustable separation, exact extinction is again available. There are at most $(|E|-1)^2$ ratios of nonzero survivors. Among consecutive starts $t\ge n$ some $x^t$ misses every ratio after at most $(|E|-1)^2+1$ trials, since the order exceeds this number. The two windows at starts zero and $t=p^{o(1)}$ then have only the constant character in common.
