# A short prefix and the mean distance in a prime cycle

## Two integer counts

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. For a residue $y$ let $|y|_p$ be its least absolute distance to zero, an integer in $[0,(p-1)/2]$. Put $m=\lceil n/4\rceil$ and $Q=2^{\lceil n^{2/3}\rceil}$. Use the following two counts of starting points $u$ modulo $p$.

~~~math
 \begin{aligned}
 V&=\#\{u: Q|ux^i|_p\le p\quad(0\le i\lt m)\},
 \\ C&=\#\left\{u:16\sum_{i=0}^{n-1}|ux^i|_p\le3np\right\}.
 \end{aligned}
~~~

Write $a=n^{-1}\ln(p/V)$ and $b=n^{-1}\ln(p/C)$. We prove that for absolute $c,\delta>0$, at every sufficiently large prime,

~~~math
       \boxed{\qquad a\le\delta\quad\Longrightarrow\quad
                 b\le a-ca^2 .\qquad}                                \tag{1}
~~~

Equivalently $C\ge V(p/V)^{ca}$. The remaining question is whether there are absolute $\eta,\delta>0$ with

~~~math
       \boxed{\qquad V\ge p e^{-\delta n}
                   \quad\Longrightarrow\quad C\ge V(p/V)^\eta .\qquad}   \tag{2}
~~~

This is equivalent to uniform exponential growth of the binary subset sums of $1,x,\ldots,x^{n-1}$. For (2) it suffices even to consider order greater than $p^{1/3}$. Both counts include zero. No search over sets of positions, unknown thresholds, auxiliary primes or generating functions occurs in the finite test.

## The observable for the second count

Put $s=1/4$, $`\phi(y)=1-4\|y\|`$, where $`\|\cdot\|`$ denotes distance to the nearest integer. The test defining $C$ is exactly $\sum_{i<n}\phi(ux^i/p)\ge sn$. Integration of the two linear pieces gives the absolutely convergent series

~~~math
           \phi(y)=\sum_{\substack{j\ge1\\j\ {\rm odd}}}
                           \frac8{\pi^2j^2}\cos(2\pi jy).
~~~

Its weights are positive and sum to one by evaluation at zero.

On the character torus of a nontorsion unit $\theta$ of small positive log Mahler measure $H$, put

~~~math
     P_\phi(z)=\lim_{N\to\infty}\frac1N\ln\mathbb E
           \exp\left(z\sum_{i=0}^{N-1}\phi(Y(\theta^i))\right),
   \qquad I_\phi=\sup_{z\ge0}(sz-P_\phi(z)),
~~~

using Haar characters $Y$ in turns. For $z\ge0$ the log integrals are superadditive by positivity of Fourier coefficients, retaining the constant terms on successive blocks. This proves existence. The ordinary [cosine pressure](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#two-scalar-transforms) $P$ satisfies

~~~math
       z-H\le P_\phi(z)\le P(z),\qquad
              P_\phi(z)\ge c_0 z^2\quad(0\le z\le1) .                \tag{3}
~~~

For the first bound use a box around zero of widths proportional to $\epsilon/(d\max(1,|\sigma\theta|^N))$ in degree $d$. Its measure is at least $\exp(-NH-O_{\epsilon,d}(1))$ and every summand is at least $1-O(\epsilon)$. Send $N$ to infinity then $\epsilon$ to zero. The upper bound follows by Jensen over the Fourier weights, since $jY$ is Haar for every positive $j$. For the quadratic bound retain just the constant term from each site. The one-site integral is $\sinh(z)/z\ge 1+z^2/6$ with the continuous convention at zero.

In particular there is an absolute $c_1>0$ such that

~~~math
               sH-o(H)\le I_\phi\le sH-c_1H^2 .                      \tag{4}
~~~

The lower bound uses $z=H$ and $P(H)=o(H)$ by the [critical moment bound](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#bounds-as-the-measure-decreases). If $z\le H/2$ use $P_\phi(z)\ge0$. From $H/2$ to $H+c_0H^2/4$ use $P_\phi(z)\ge c_0H^2/4$. For larger $z$ use $P_\phi(z)\ge z-H$. These bounds give the upper estimate.

If $\theta$ reduces to $x$ at $p$ and $L=d\ln(2n)\le c_2 nH$ for a sufficiently small absolute $c_2>0$, then

~~~math
                           nb=nI_\phi+O(L).                           \tag{5}
~~~

Here are details for this observable. In the [coupling at one prime](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error), the error in the sum of observables is $O(G)$ for exchanging two suffixes and $O(1)$ for rounding to the grid, with $G=\lceil20L/H\rceil$. Indeed $\phi$ is Lipschitz in the unit complex coordinate, since chord length is at least four times distance in turns. Write $L_n(z)$ for the torus log integral. Doubling the length repeatedly as in [the log integral estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#log-integrals-and-a-central-interval-under-the-tilt) gives $|L_n(z)-nP_\phi(z)|\ll zG$. Exponential Markov and rounding give $nb\ge nI_\phi-O(L)$, since (3) restricts the maximum to $z\le H/(1-s)$.

For the reverse bound choose $L_n'(z)=sn+KG$ with $K$ a sufficiently large absolute constant. The derivative starts at zero and at $z=C_1H$ is at least $L_n(z)/z\ge n(1-1/C_1)-O(G)$, so such $z=O(H)$ exists. Under this tilt the sum lies within $C_2G$ of its mean with probability at least $e^{-O(L)}$ by the same suffix exchange argument as for the cosine. Indeed the input and output products of the two tilted densities differ by a factor $e^{O(zG)}$ under the Haar coupling, and changing the cut by one changes a spliced sum by at most two. Thus (5) and (6) of that argument apply unchanged. Taking $K>C_2+1$ and decreasing $c_2$ if needed, the central event rounds into the test for $C$ and costs at most $nI_\phi+O(L)$ in negative log probability. This proves (5).

## Why the prefix gives enough precision

We work along an arbitrary sequence with $n\to\infty$ and $a\to0$. All the bounds below use absolute constants, so this suffices for a uniform statement at sufficiently small $a$ and sufficiently large $n$. The first position alone gives $na\ge\ln Q-O(1)$, since $V\le1+2p/Q$.

Use the alphabet $0,\ldots,U-1$ on the first $m$ positions, with $U=\lfloor Q^{1/2}\rfloor$. Write $S$ for its distinct sums modulo $p$. For each frequency counted by $V$ the corresponding phases on $S$ are within $mU/Q=o(1)$ of zero in turns. Parseval gives

~~~math
                        |S|V\le 4p .
~~~

Set $t=(\ln Q)/4$. The [logarithmic alphabet theorem](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) applies since $U\ge128 e^t\ln(8m)$ eventually. Thus, for the integer kernel of evaluation on $1,x,\ldots,x^{m-1}$,

~~~math
   C_t(m)=\min_M\{\ln\det M+t(m-\mathrm{rank}\,M)\}
                       \le\ln|S|\le na+\ln4 .                        \tag{6}
~~~

Here $M$ ranges over sublattices, with Euclidean covolume in their span. By taking the direct sum with the same lattice shifted by $m$, $C_t(2m)\le2C_t(m)<\ln p$ eventually.

For clarity, take the greatest-rank minimizing lattice at $m$ and write $r$ for its rank. Since $\det M\ge1$,

~~~math
                       m-r\le(na+\ln4)/t=O(a n^{1/3}).
~~~

By the [common factor argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection), the rows have a common primitive irreducible factor vanishing at $x$ modulo $p$. Indeed all shifts by at most $m$ lie in the minimizing lattice at $2m$, which is saturated over the integers since its cost is below $\ln p$. Their rational span contains the polynomial gcd. Its primitive representative therefore vanishes at $x$ and so does an irreducible factor. The factor has degree $d\le m-r$ and its log measure $H$ satisfies $rH\le\ln\det M$ by orthogonalizing an echelon basis and applying Jensen's formula to each residual.

In particular $H=o(1)$ and both extreme coefficients have modulus one eventually, since $x\ne0$. The factor cannot be cyclotomic. Its root would have order at least $\mathrm{ord}_p(x)\ge n$, giving $\ln\det M\ge r(\ln2)/3$ by the [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). Hence it defines a nontorsion unit reducing to $x$. Since $t\ge H$, keeping the codimension term in (6) gives the sharp bound

~~~math
             \boxed{\qquad mH\le na+\ln4,\qquad
                            d\ll a n^{1/3} .\qquad}                  \tag{7}
~~~

## Reading the degree from a second precision

Let $V_j$ denote the same prefix count with $Q^j$ in place of $Q$ for $j=1,2$, so $V_1=V$. In fact

~~~math
       \boxed{\begin{aligned}
           \ln(p/V_j)&=mH+jd\ln Q+O(d\ln(2n)),
                   \\ d&=\mathop{\mathrm{round}}\left(
                           \frac{\ln(V_1/V_2)}{\ln Q}\right).
        \end{aligned}}                                                \tag{8}
~~~

For the first line use the larger alphabet $U_j=\lfloor Q^j/(20m)\rfloor$. Parseval still applies since the phases in turns are at most $1/20$. Now all distinct sums on this alphabet at $\theta$ remain distinct at $x$. Indeed a nonzero difference vanishing after reduction would have absolute integer norm at least $p$, whereas

~~~math
                     (mU_j)^d e^{mH}=\exp(o(n))
~~~

by (7), since $d\ln Q=O(na)=o(n)$. The kernel at the unit has rank $m-d$ by the power basis. Every rank $k$ sublattice has log determinant at least $kH$ by the echelon argument. Apply the alphabet theorem on that kernel at $t_j=\ln(U_j/(128\ln(8m)))=j\ln Q-O(\ln(2n))$. This gives

~~~math
            \ln(p/V_j)+\ln 4\ge mH+d(t_j-H).
~~~

For the reverse bound use a box of half-widths $1/(100d Q^j\max(1,|\sigma\theta|^m))$ in embedding coordinates. Its Haar measure is at least $\exp(-mH-jd\ln Q-O(d\ln(2n)))$ by the [box estimate](energy-at-a-prescribed-band-at-every-prime.md#a-translate-of-a-small-box-inside-the-band). The first $d$ sites already ensure injectivity. In the metric scaling each embedding by $\max(1,|\sigma\theta|^m)$ the grid rounding error is $O(d(e^{mH}/p)^{1/d})$ by the [covering estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error). This is $o(1/(dQ^2))$ since $mH+d\ln Q=o(n)$ and $d\ln(2n)=o(n)$. The box therefore rounds into the prefix count. This proves the first line in (8). Subtract and divide by $\ln Q$. The error tends to zero since $d=O(n^{1/3})$, proving the second line.

## Splitting the gain into two terms

The estimate (5) remains valid if $L>c_2 nH$. In this case use a box throughout all $n$ positions with half-widths $1/(100d\max(1,|\sigma\theta|^n))$. Its rounded points qualify for $C$, since the phases in turns are at most $1/50+o(1)$. This gives $0\le nb\le nH+O(L)=O(L)$ and $0\le nI_\phi\le nsH=O(L)$ as required. Thus

~~~math
 \boxed{\begin{aligned}
    \ln(C/V)&=d\ln Q+n(sH-I_\phi)+O(d\ln(2n))
             \\ &\gg d\ln Q+na^2 .
 \end{aligned}}                                                       \tag{9}
~~~

Indeed (4) gives a lower bound of order $nH^2$ on the second term. The error is $o(d\ln Q)$ and $na\ll nH+d\ln Q$ by (8). Since $d\ln Q=o(n)$ these bounds imply the second line. This proves (1).

In particular a sequence defeating (2), with $a\to0$ and $\ln(C/V)=o(na)$, must satisfy $\ln(V/V_2)=o(na)$ as well. The test (2) can be restricted to $\ln(V/V_2)\le\rho\ln(p/V)$ for **any fixed** $\rho>0$. Outside it (8) and (9) already give a fixed proportional gain.

## Why a fixed gain suffices

If the first $n$ powers have at least $e^{\gamma n}$ distinct binary subset sums with fixed $\gamma>0$, the first $m$ have at least $e^{\gamma n/4}$ since four translates in the exponents suffice to cover the positions. Apply the same Parseval bound with binary digits to obtain $a\ge\gamma/4-O(1/n)$. Thus uniform growth implies (2) with a smaller $\delta$.

Conversely, failure of uniform growth gives [nontorsion units of log measure tending to zero and arbitrarily large reducing primes](one-return-probability-determines-the-scale-of-every-band-energy.md#a-finite-statement) of order greater than $p^{1/3}$ for each fixed unit. In the prime limit at each such unit, the [prefix form of the visit count](the-abel-average-over-dilations-of-a-single-frequency.md#two-counts-with-the-same-exponent) at $\epsilon=1/Q$ and (5) give

~~~math
                     a\longrightarrow H/4,\qquad
                     b\longrightarrow I_\phi .
~~~

By (4), $I_\phi/(H/4)\to1$ as $H\to0$. This contradicts $b\le(1-\eta)a$ in (2), for any fixed $\eta,\delta>0$.

The equivalence in (2) also holds with $V$ replaced by either the unrestricted visit count or the Abel count in the linked result at $s=1/4$. The same prime limits prove sufficiency. For necessity, each counted frequency has at least $(1/4-o(1))n$ visits to a shrinking interval about zero. Use the nonnegative polynomial

~~~math
                 \left|\frac1{16}\sum_{k=0}^{15}e^{2\pi\mathrm i ky}\right|^2 .
~~~

Its constant term is $1/16$, its coefficients are nonnegative and sum to one, and it tends to one at zero. Averaging over the $n$ sites shows that some $1\le j\le15$ has $\Re T(ju)\ge n/8$ for large $n$, with $T$ as in the linked result. Under uniform growth these frequencies are exponentially sparse by the [dissociated cosine bound](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands), since each of the fifteen dilations is invertible. This argument concerns the equivalence. The proof of the uniform finite gain (1) uses the prescribed prefix.
