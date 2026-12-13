# How far apart two slow multipliers must lie in the prime field

Write $n=\lceil\log_2p\rceil$, $S_n(x)$ for the subset sums of the first $n$ powers of $x$ beginning with $1$, and $u_n(x)=e^{-E_n(x)}$ for the fair binary collision probability. Fix $0<\delta<1/10$. On a set of primes of density one, any two distinct nonzero residues of orders greater than $2n^2$ with binary supports at most $p^\delta$ have circular additive distance at least

    p^(1−2δ) / (ln p)^C.                                                     (1)

The constant $C$ can be absolute. The two orders can differ. More generally, on the same primes, uniformly for $z,y\ne0$ whose difference has least absolute representative $j$ with $4\le |j|\le p/2$,

    Eₙ(z)+Eₙ(y) ≥ ln(p/|j|) − O(ln ln p).                                  (2)

The orders are unrestricted in (2). For distances 1, 2 and 3, at orders greater than $2n^2$ the lower bound is $(n/5)\ln 2-O(\ln n)$. This explains the restriction on $\delta$ in (1).

Take independent differences $W,V$ of two independent fair $n$-bit words each. Their coefficients lie in $\{-1,0,1\}$. For a nonzero difference remove its initial monomial factor and normalize it to be monic. Its constant is a unit and every complex root has modulus strictly below 2: outside the open disk the leading term dominates the other terms by the finite geometric series bound. At $|j|\ge4$ the two complex disks for a root $\alpha$ of $W$ and a root $\alpha+j$ of $V$ are disjoint. The resultant of the monic normalized polynomials $W(T)$ and $V(T+j)$ is therefore nonzero and has logarithmic absolute size at most $n^2\ln(|j|+4)$ by the product over all pairs of roots. When $W(z)=V(z+j)=0$ at a nonzero pair of marks, the prime divides the resultant.

On $X<p\le2X$ split the two possible word widths. For a dyadic distance bin $B\le |j|<2B$, $4\le |j|\le X$, each nonzero pair of words permits at most $O(Bn^2\ln(2B+4)/\ln X)$ primes in that dyad summed over all tested distances and either sign. Choose, separately at each prime, the pair maximizing $(u_n(z)-2^{-n})(u_n(y)-2^{-n})$ in the bin. By independence this product is the probability that both words are nonzero and both marks are roots. Averaging the deterministic count over the two words bounds the sum of these maxima. Thus outside $O(X/\ln^3 X)$ primes per bin the maximum is at most $B(\ln X)^7/X$, increasing the constant at small $X$. There are $O(\ln X)$ bins. Adding back the diagonal costs at most $2\cdot 2^{-n}\le2/p$. This proves (2).

## Neighboring residues

For $1\le |j|\le3$ also remove all cyclotomic factors from each of the two words before taking the resultant. This preserves the two modular zeros at the orders under consideration because $\varphi(s)\ge\sqrt{s/2}$ bounds any removed root order by $2n^2$. For $\lambda=23/20$, if all conjugates of an algebraic unit $\alpha$ and of $\beta=\alpha+j$ have moduli in $[1/\lambda,\lambda]$, then at every conjugate $a$ of $\alpha$ one has

    |a²+ja+1| ≤ λ(λ²−λ⁻²)/|j| + λ²−1 < 1.

Indeed $j(a+\bar a+j)=|a+j|^2-|a|^2$ and $a^2+ja+1=a(a+\bar a+j)+1-|a|^2$. The absolute norm is an integer, so $\alpha^2+j\alpha+1=0$. For $|j|\le2$ both roots are roots of unity; for $|j|=3$ the larger and smaller reciprocal roots both fall outside this annulus. Therefore any remaining common root has, on one side, a conjugate of modulus greater than $\lambda$ or less than $\lambda^{-1}$.

For any such fixed algebraic number $\gamma$, the probability that a random original difference word vanishes there is at most $2^{-\lceil n/5\rceil}$. At the large conjugate the sites $0,5,10,\ldots$ have distinct binary subset sums since $\lambda^5>2$. Fix one input word and all remaining bits of the other to get the probability estimate. For a small conjugate reverse the word and take its reciprocal. Conditional on $W$, there are fewer than $n$ candidate roots for $V$ to hit if $\beta$ has the large or small conjugate. Conditional on $V$, the argument is the same if $\alpha$ does. Thus the probability that the two nonzero stripped words have a native common root after translation is at most $2n\,2^{-\lceil n/5\rceil}$. This bound applies separately at every prime, including for marks chosen from that prime.

Outside that event the nonzero resultant has log size at most $n^2\ln7$ as above. Its contribution to the mean on any dyad, after first choosing the maximizing pair at each prime, is $O(n^2/X)$; this gives a uniform bound $(\ln X)^5/X$ outside density-zero exceptions. The two zero-word diagonals again cost at most $2/p$. Hence uniformly at high orders

    uₙ(z)uₙ(z+j) ≤ 2n·2^(−⌈n/5⌉) + O((ln p)^5/p),      1≤|j|≤3.

For two supports of size at most $p^\delta$ the product of collision probabilities is at least $p^{-2\delta}$. This excludes the three smallest distances for $\delta<1/10$. Equation (2) handles every larger distance and proves (1).

The prime count is the two-word [fractional-power uncertainty argument](when-fractional-powers-can-both-have-small-binary-entropy.md) applied to translated signed polynomials. Under a hypothetical failure of Lehmer's conjecture the [linear family of slow generators](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md) must obey (1) at the same near-full order on a positive lower proportion of primes. A circle of size $p$ can accommodate order $\ln p$ points with these spacings, so (1) leaves that possibility open.

For two high-order marks at the same sufficiently small support exponent, the archived affine theorem already gives spacing $p^\theta$ for every fixed $\theta<1-2\rho$, where its catalogue exponent $\rho$ can be substantially smaller than $\delta$. Formula (2) instead measures the two actual collision entropies separately and applies to arbitrary nonzero multipliers at offsets of magnitude at least four. [Archived additive Sidon and affine spacing theorem](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)
