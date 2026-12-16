# Nearly full multiplicative collision entropy after one prescribed translation

Let $n=\lceil\log_2p\rceil$ and let $x\in\mathbb F_p^\times$ have order at least $n$. Let $K_{n-1}(x)$ be the reciprocal probability that two independent fair binary sums of $1,x,\ldots,x^{n-2}$ agree. The ordinary support $Y_n(x)$ at width $n$ satisfies $Y_n(x)\ge K_{n-1}(x)$. Put

~~~math
          D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},
        \qquad U_n=\exp(n/\ln n).
~~~

There is an absolute constant $C$ and a set of primes of relative density one on which the following hold simultaneously for every sufficiently large prime and every eligible $x$ with $K_{n-1}(x)\le D(p)$. Choose **any** $\xi\in\mathbb F_p^\times$ whose multiplicative order $q$ satisfies $\varphi(q)>n^2$ and $q\le U_n$.

1. All $\xi-x^i$, $0\le i<n$, are nonzero. For every $h\le\lfloor n/10\rfloor$, a product of $h$ such factors determines its index multiset, allowing repetitions.
2. Take independent fair bits $e_i$ and put $Z=\prod_{i<n}(\xi-x^i)^{e_i}$. For an independent copy $Z'$, one has
   ~~~math
                 \Pr(Z=Z')^{-1}\ge p\exp(-Cn/\ln n).                 \tag{1}
   ~~~
   In particular this single scalar product takes $p^{1-o(1)}$ distinct values. The same estimate holds when the ordinary binary sums at the original multiplier are assumed to have small support, $Y_n(x)\le D(p)$.

One shift can be fixed before $x$ is known. At a density-one set of primes the least prime divisor $q$ of $p-1$ exceeding $2n^2$ exists and satisfies $q\le U_n$. Choose, for example, the least positive representative of an element of order $q$. At this prescribed shift, one repeated product of $h\le n/10$ factors, or a loss of any fixed exponent in (1), implies $Y_n(x)\ge K_{n-1}(x)>D(p)$ on the retained primes. This uses linearly growing arity at one scalar argument. Earlier interpolation tests treated several specified scalar arguments and the exact Sidon tests on long windows treated a fixed translated list at prescribed finite arities. [Shifted product interpolation](../2026-12-15/when-shifted-products-of-four-or-six-powers-force-binary-growth.md) · [Additive and multiplicative Sidon conditions](../2026-12-15/additive-and-multiplicative-sidon-conditions-on-long-power-windows.md)

## Why the native products are distinct

Use prime dyads $X=2^{n-1}<p<2X$. Outside $o(X/\ln X)$ primes per dyad, each $x$ under the stated collision bound has a monic irreducible unit polynomial $P$ reducing to zero at $x$, of degree $d<n$ and $\ln M(P)\le C_0$ for an absolute $C_0$. A single list of size $\exp(O(n/\ln n))$ suffices for the dyad. After removing another density-zero set, each order $r\ge n$ dividing $p-1$ has $\varphi(r)>n$, so such a label is nontorsion. [Square-root catalogue and its size](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Cyclotomic exclusion on density-one primes](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Fix a root $\alpha$ of one such $P$ and put $K=\mathbb Q(\alpha)$. Every primitive complex $q$th root $\zeta$ has degree over $K$ at least $\varphi(q)/d>n$. For a multiset $I$ of indices let $F_I(T,Z)=\prod_{i\in I}(Z-T^i)$. If $I,J$ are distinct and each has size at most $n$, then $F_I(\alpha,Z)-F_J(\alpha,Z)$ is a nonzero polynomial of degree at most $n$, since the powers of $\alpha$ are distinct. In particular it is nonzero at every primitive $\zeta$, including when the two multisets have different sizes.

Define the integer polynomial $W(T)=\operatorname{Res}_Z(\Phi_q(Z),F_I(T,Z)-F_J(T,Z))$. Then $W(\alpha)$ is a nonzero algebraic integer. Whenever the two products agree modulo $p$ at any shift of order $q$ and some root $x$ of $P$, $p$ divides the integer $N_{K/\mathbb Q}(W(\alpha))$. For $s=\max(|I|,|J|)\le n$, its absolute norm satisfies

~~~math
 \ln |N_{K/\mathbb Q}W(\alpha)|
        \le\varphi(q)\big(d(s+1)\ln2+s(n-1)\ln M(P)\big)
        \ll q n^2 .                                                    \tag{2}
~~~

Indeed, multiply the difference at each conjugate $z$ of $\alpha$ over primitive $q$th roots on the unit circle. Its modulus in each factor is at most $2^{s+1}\max(1,|z|)^{s(n-1)}$. This one norm covers every primitive shift of the indicated order.

## Counting collisions

First set $h=\lfloor n/10\rfloor$. There are $M=\binom{n+h-1}{h}$ possible multisets. The entropy estimate for binomial coefficients gives

~~~math
       2\ln M\le
       2n\big(1.1\ln(1.1)-0.1\ln(0.1)\big)<0.671n .
~~~

Sieve the norms in (2) for every pair of distinct multisets, every label and every eligible order $q\le U_n$. The total log weight of the discarded primes is at most $M^2\exp(O(n/\ln n))=o(X)$. Thus every indicated $h$-fold product is distinct at every retained mark and shift. A zero factor would give two distinct $h$-multisets producing zero for $n$ large. Any shorter equality persists upon padding both multisets with the same indices. This proves part 1.

For part 2 let $m=n-\lceil An/\ln n\rceil$ with an absolute constant $A$ to be chosen. There are $2^m$ equally likely subsets of the first $m$ positions. For each prime count ordered pairs of distinct subsets whose norm in (2) is divisible by $p$, summing over all candidate labels and orders. Call the total $B_p$. For every eligible actual mark and shift it bounds the number of off-diagonal collisions. Summation of (2) gives an absolute $C_1$ with

~~~math
       \sum_{X<p<2X}\frac{B_p}{2^m}\ln p
                 \le 2^m\exp(C_1 n/\ln n)=o(X)
~~~

on taking $A\ln 2>C_1+1$. Outside $o(X/\ln X)$ primes, $B_p\le2^m$. The collision probability on the first $m$ sites, including identical subsets, is then at most $2^{1-m}$. In the multiplicative group, convolution with any independent probability law contracts the $\ell^2$ norm. Appending the remaining independent nonzero factors thus gives (1), since $(n-1)\ln2<\ln p<n\ln2$.

## Finding one shift and counting its cosets

Fix a constant $L>2$ and on the dyad count the prime divisors of $p-1$ in $[2n^2,n^L]$. The mean of this count tends to $\mu=\ln(L/2)$ by Siegel–Walfisz and Mertens' prime reciprocal sum. The second factorial moment tends to $\mu^2$: the two distinct prime divisors give one progression modulo their product, of size at most $n^{2L}$, and the sum of the squared single-prime weights is $o(1)$. The Siegel–Walfisz error in prime counts, taken with a sufficiently large fixed logarithmic saving depending on $L$, remains negligible upon summing over the polynomially many moduli. Thus the limiting variance is $\mu$, and the upper limit of the fraction with zero such divisors is at most $1/\mu$. For every fixed $L$, $n^L<U_n$ eventually. Letting $L$ increase proves the density-one assertion for $[2n^2,U_n]$. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)

For any multiplicative subgroup $H$ of $\mathbb F_p^\times$, let $m_c$ count the translated sites in coset $c$ of $H$. Every projected subset product is determined by the number of selected sites in each coset. Applying (1) and Cauchy–Schwarz to the support gives

~~~math
        \sum_c\ln(1+m_c)\ge\ln[\mathbb F_p^\times:H]-O(n/\ln n).
~~~

For example, if the index is at least $p^\eta$ and one coset contains $(1-\eta+\epsilon)n$ or more sites for fixed $0<\epsilon<\eta<1$, the growth conclusion $Y_n>D(p)$ follows for all sufficiently large retained primes. Indeed if $k$ sites lie outside that coset, the sum on the left is at most $\ln(n+1)+k\ln2$. More generally a subgroup of index at least $p^\eta$ must have $\gg_\eta n$ occupied cosets at every slow mark, by concavity of the logarithm. This applies in particular with $H=\langle x\rangle$. A proof that every remaining high-order multiplier with this near-full multiplicative entropy has positive ordinary additive growth is open.

At $p=998244353$, take $x=4$, $n=30$ and $\xi=631139161$ of order $2048$, with $\varphi(2048)=1024>n^2$. The triples $(16,17,18)$ and $(0,12,28)$ have the same nonzero translated product $339766979$, while all $465$ unordered pair products are different at that same shift. The original support already contains $2^{15}>\sqrt p$ distinct sums from its first fifteen sites because their integer base-four readings lie below $p$.
