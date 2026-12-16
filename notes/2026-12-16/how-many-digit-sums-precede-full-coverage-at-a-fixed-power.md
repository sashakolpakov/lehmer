# How many digit sums precede full coverage at a fixed power?

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $L=n^4$, and

~~~math
D_n(y)=\left\{\sum_{j=0}^{n-1}a_j y^j:\ a_j\in\{0,\ldots,L\}\right\}
       \subseteq\mathbb F_p .
~~~

Fix an integer $k\ge2$. At every sufficiently large prime and **every** $y\in\mathbb F_p^\times$ such that $D_n(y^k)=\mathbb F_p$, one has

~~~math
\log\frac{|D_n(y)|}{p^{1/k}}
\ \ge\ \frac{4-5/k}{\log 2}\,\log n
       \left(\log\log n+\tfrac12\log\log\log n-O_k(1)\right).             \tag{1}
~~~

In particular $|D_n(y)|/p^{1/k}$ grows faster than every fixed power of $n$, uniformly over these multipliers. The elementary bound $|D_n(y)|^k\ge p$ follows by writing each exponent $kj$ as $bn+i$ with $0\le b<k$ and $0\le i<n$. This embeds $D_n(y^k)$ in the sum of $k$ scalar multiples of $D_n(y)$.

At a multiplier $x$ with $D_n(x^{10})=\mathbb F_p$, (1) applies simultaneously to $D_n(x^5)$ above $\sqrt p$ and $D_n(x^2)$ above $p^{1/5}$. The respective leading constants are $3/(2\log2)$ and $3/\log2$. There is no restriction on the order of $x$.

## A degree term from the original digit box

Write $B=\log|D_n(y)|$ and $Q=\log p$. At a prefix of width $t\le n$ take the lattice $\Lambda_t\subset\mathbb Z^t$ of relations at $y$. Its covolume is $p$. In its Euclidean stable filtration at

~~~math
 w=\log L-2\log\log(2n)
~~~

let $d_0$ be the covolume of the lattice through the last slope at most $w$, in its span, and let $q$ be its codimension. With $K=(1-e^{-1/(2e)})^{-1}$,

~~~math
 B\ \ge\ \log d_0+q(w-\log K)-o(1) .                                    \tag{2}
~~~

For the varying cutoff, take independent integer Gaussian digits with weights $e^{-\pi a^2/g^2}$ and $g=L/\log(2n)$. The Gaussian fiber bound uses Poisson summation on the low lattice and weak stability on its projected complement. The factor from the low dual lattice has logarithm at most $2t\exp(-(g/e^w)^2/(2e))$ for large $n$. The high lattice contributes at most $(gKe^{-w})^q$ to the unnormalized fiber mass. The probability of any digit leaving $[-L/2,L/2]$ is $O(n\exp(-\pi(L/g)^2/8))$. Both $g/e^w$ and $L/g$ equal $\log(2n)$, so the two errors are $o(1)$ uniformly. Divide the probability inside the box by the maximum fiber probability, translate the digits, and append zeros to obtain (2). [Gaussian fiber bounds](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

If $q=0$ at any prefix, (2) gives $B\ge Q-o(1)$, proving (1) there. Otherwise the two isometric padding maps from width $t$ to $t+1$ give a last pair of equal positive codimensions. At its first width, $n-t\le q\le Q/w<n/2$. The low space is spanned by $t-q$ consecutive shifts of a primitive polynomial vanishing at $y$ modulo $p$. Take a marked irreducible factor $P$ of degree $d\le q$ and put $H=\log M(P)$. The shift Gram determinant bound gives $\log d_0\ge(n-2q)H$. The projected lattice has covolume strictly greater than $e^{wq}$, hence $(n-2q)H+wq<Q$. Since $w>2Q/n$, this implies $H<Q/n<\log2$. The nonzero mark excludes the factor $T$. Both endpoint coefficients of $P$ now have absolute value one. Normalize $P$ to be monic. Cyclotomic factors are allowed. [Consecutive prefixes and the shift determinant](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Inserting this determinant in (2), the coefficient $w-\log K-2H$ of $q$ is positive. Replacing $q$ by $d$ therefore gives

~~~math
 B\ge nH+d\big(4\log n-2\log\log(2n)-O(1)\big)-o(1).                  \tag{3}
~~~

For a complex root $\alpha$ of $P$, equalities of digit words at $\alpha^k$ reduce to equalities at $y^k$. The native word count at a unit of degree $d'$ and log measure $H'$ is at most $(1+2nL)^{d'}e^{(n-1)H'}$. Indeed, divide each embedding coordinate of the words by $\max(1,|\sigma(\alpha^k)|^{n-1})$. Distinct values have scaled maximum-coordinate distance at least $e^{-(n-1)H'/d'}$ by the norm of their difference. Packing balls in real dimension $d'$ proves the estimate. Here $d'\le d$ and $H'\le kH$, including when powering reduces the degree. Coverage at $y^k$ gives

~~~math
 Q\le nkH+d\log(1+2nL)\le nkH+d(5\log n+O(1)).
~~~

Subtracting one $k$th of this bound from (3) yields

~~~math
 B-Q/k\ge d\big((4-5/k)\log n-2\log\log(2n)-O(1)\big)-o(1).           \tag{4}
~~~

The coefficient $4$ uses the Gaussian estimate at the original digit cap. The cost $5/k$ comes from packing at the power. [Norm packing under reduction](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)

## Separation from the critical measure

Write $U=M(P)$ and $h_k=(\log2)/k$. Up to sign, $U$ is the product of the $s$ roots outside the unit circle. It is an algebraic unit, even when the product is empty. Each conjugate of $U$ has absolute value at most $U<2$, and its algebraic degree $D$ is at most $\binom ds\ll 2^d/\sqrt{d+1}$. The unit $U^k$ cannot equal $2$. The absolute norm of $U^k-2$ is therefore a positive integer, giving

~~~math
 |U^k-2|\ge(2^k+2)^{1-D},\qquad
 |H-h_k|\ge\frac{(2^k+2)^{1-D}}{k2^k}.                                \tag{5}
~~~

The second bound uses the mean value theorem on $e^{ku}$ for $0\le u\le\log2$. Choose a constant $C_k$ sufficiently large. If

~~~math
 d\le b_n:=\frac{\log\log n+\tfrac12\log\log\log n-C_k}{\log2},
~~~

then $D\log(2^k+2)\le(\log n)/4$ for all large $n$. Indeed $2^d/\sqrt{d+1}$ increases with $d$, and at $b_n$ its order is $e^{-C_k}\log n$. Thus (5) gives $|H-h_k|\gg_k n^{-1/4}$. On the other hand coverage and $Q>(n-1)\log2$ imply $H\ge h_k-O_k((1+d\log n)/n)$. In these degrees only the upper side of (5) is possible. Equation (3) gives $B-Q/k\gg_k n^{3/4}$.

If $d>b_n$, substitute $b_n$ into (4). The loss $O_k((\log\log n)^2)$ is $O_k(\log n)$. This proves (1).

## What a power saving would imply

Suppose for some fixed $k\ge2$ and $\epsilon>0$ that full coverage at $y^k$ always implies $|D_n(y)|\ge p^{1/k+\epsilon}$ for multipliers of order at least $n$ at all sufficiently large primes in a set of relative density one. Then there is a positive absolute lower bound on the log Mahler measures of nontorsion units.

Indeed, if their infimum were zero, take a nontorsion unit of arbitrarily small positive log measure. Choose the field generated by a positive power of this unit having least possible degree, and take the norm of the original unit to that field. Its measure cannot increase. If the chosen power is $j$ and the relative degree is $e$, the $j$th power of the norm is the original unit raised to $je$. Every further power of that element generates the same least-degree field. Hence the norm and every positive power of it also generate that field. Taking a further power gives a fixed unit $\alpha$ with

~~~math
 h_k\le H(\alpha)<h_k+\tfrac12\epsilon\log2,\qquad
 H(\alpha^k)=kH(\alpha)\ge\log2 .
~~~

At a scalar reduction $y$ of $\alpha$, native packing gives $B\le nH(\alpha)+O_\alpha(\log n)<(1/k+\epsilon)Q$ for large $p$. Full coverage at $y^k$ follows from the prefix inverse for a missing residue with cap $n^4$. In detail, use the filtration cutoff $2\log n$. At a prefix of zero high codimension the signed coefficient $\ell^1$ covering radius is $O(n e^{2\log n})<L/2$, so translating the digits covers the whole field. A missing residue would therefore produce a monic irreducible unit polynomial $F$ marking $y^k$ with $\deg F=O(n/\log n)$ and $\log M(F)<Q/n<\log2$. This differs from the fixed minimal polynomial of $\alpha^k$. The nonzero resultant of the two is divisible by $p$ but its log absolute value is $O_{\alpha,k}(1+\deg F)=o(Q)$, by bounding each root difference by twice the product of the roots' absolute values truncated below at one. This proves coverage. Completely split primes have positive relative density. Removing primes on a dyad dividing some nonzero norm of $\alpha^j-1$ for $j\le\lceil\log_2(2p)\rceil$ leaves positive relative density, since the log product of those norms is only $O_\alpha((\log p)^2)$. These reductions contradict the proposed power saving. [Power-field descent, covering and split-prime argument](two-missing-power-sumsets-and-coverage-at-their-common-power.md#producing-the-three-observations-from-a-smaller-unit)

For the pair $(2,5)$ the same proof uses a fixed power-stable unit with $H(\alpha)$ arbitrarily close to $(\log2)/10$ from above. At its high-order scalar reductions, $D_n(y^{10})$ covers, while simultaneously $|D_n(y^5)|<p^{1/2+\epsilon}$ and $|D_n(y^2)|<p^{1/5+\epsilon}$. These conclusions assume the infimum is zero. Consequently a fixed additional power of $p$ on **either** of the two branches at every such covered multiplier on density-one primes would suffice for a positive gap. Bound (1) gives a factor $\exp(\Omega_k(\log n\log\log n))$ on both branches. Establishing the required fixed power of $p$ remains open.
