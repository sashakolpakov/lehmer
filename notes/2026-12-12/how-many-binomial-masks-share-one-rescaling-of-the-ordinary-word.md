# How many binomial masks can share an ordinary binary word after one rescaling?

Let $S_n(y)$ be the sums of subsets of $1,y,\ldots,y^{n-1}$, and for a subset $B$ of $`\{1,\ldots,n-1\}`$ put $V_B(y)=\prod_{j\in B}(1+y^j)$. At a prescribed minimizing prime $2^n<p<2^{n+1}$ let $x$ be its marked multiplier, $\alpha$ the lifted nontorsion unit, $d=[\mathbb Q(\alpha):\mathbb Q]\le\log n$, and $H=\log M(\alpha)$. The full labeled ordinary partitions agree at $x$ and $\alpha$. At all sufficiently large marks $H<\log(13/10)$ and $|S_n(\alpha)|\le2^{n/4+o(n)}$. The first bound gives $2H<\log 2$ with a fixed margin. The second follows by concatenating the minimizing prefix into length $n$ and bounding the last block by all its binary words. [Prime and support bounds](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width) · [Improved height cap](counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md)

For every nonzero $c\in\mathbb Q(\alpha)$, with an absolute constant $C$ independent of the field and the scalar,
```math
 \#\{B:cV_B(\alpha)\in S_n(\alpha)\}\le \exp(C\sqrt n).
```
At every sufficiently large minimizing mark the same bound holds on each connected component of the accepted masks $V_B(x)\in S_n(x)$ when edges change one bit. Outside a set of primes of density zero, edges may instead change any number of bits up to $n/16$. Both component statements also hold with any fixed nonzero scalar multiplying the products modulo $p$, simultaneously in that scalar. In particular, if such a scaled product has $\exp(c_0 n)$ accepted masks for some $c_0>0$ on the latter primes, at least $\exp(c_0 n-C\sqrt n)$ of them can be chosen pairwise at Hamming distance greater than $n/16$.

## Primitive ideals charge each optional index to an ordinary output

For $j\ge\sqrt n$ discard at most $d(d+1)$ exceptional indices determined by ramification. Write $D_{2j}$ for the product of the ideal norm contributions to $\Phi_{2j}(\alpha)$ at residue order exactly $2j$. The primitive ideal estimate gives
```math
 \log D_{2j}\ge(1-o(1))\varphi(2j)H
```
uniformly for the remaining $j<n$. Indeed its additive error is at most a constant times $2^{\omega(2j)}d^3\log(2d)\log(2j)+d\log(2j)$. For $d\le\log n$, $j\ge\sqrt n$, use $2^{\omega(2j)}\ll j^{1/4}$, $\varphi(2j)\ge\sqrt j$ and $H\gg 1/d$. Different orders give disjoint sets of prime ideals. At such an ideal, the valuation of $1+\alpha^j$ is at least the valuation of $\Phi_{2j}(\alpha)$, and $1+\alpha^i$ can vanish only for $i$ an odd multiple of $j$. [Primitive ideal and ramification bounds](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#points-of-exact-period-and-primes-of-exact-multiplicative-order)

Let $\mathcal F$ be any nonempty family for which $W_B=cV_B(\alpha)$ belongs to $S_n(\alpha)$ for every $B\in\mathcal F$. Each $W_B$ is a nonzero algebraic integer and satisfies
```math
 \log |N(W_B)|\le(n-1)H+d\log n.
```
Freeze the exceptional bits first. Process the remaining indices in bands $r\le j<2r$, proceeding from the largest indices downward. Fix one choice of the bits higher than the current band that occurs in the family. Let $J$ be the intersection of the selected sets in the band over all extensions of these fixed bits. For each extension $B$ and each $j$ in the band selected by $B$ outside $J$, choose an extension $B'$ omitting $j$. The higher bits agree. At every primitive ideal of order $2j$, all the remaining unfrozen indices below $2r$ other than $j$ have valuation zero on their binomial. Taking the quotient $W_B/W_{B'}=V_B(\alpha)/V_{B'}(\alpha)$ now shows that $W_B$ has at least the full primitive valuation at $j$, since $W_{B'}$ is integral. Each $j$ has its own witness $B'$ and the single word $W_B$ pays for every one of them. Consequently, for each such choice of higher bits,
```math
 \sum_{\substack{j\in B\setminus J\\ r\le j<2r\\ j\ {\rm unfrozen}}}\varphi(2j)
 \le (1+o(1))n .
```
Here $d\log n=o(nH)$. The scalar may have arbitrary denominators, since it canceled from the quotient.

## Counting the conditional choices in a band

For every $r\ge1$ one has $\sum_{r\le j<2r}(j/\varphi(j))^2\ll r$. To see this, expand the multiplicative function as $\sum_{k\mid j}g(k)$, where $g$ is supported on squarefree integers and $g(q)=(1-1/q)^{-2}-1=O(1/q)$ at primes. Summing over $j<2r$ bounds the sum by $2r\prod_q(1+g(q)/q)$, which converges. Since $\varphi(2j)\ge\varphi(j)$, this gives $\sum_{r\le j<2r}\varphi(2j)^{-2}\ll1/r$.

The optional subset in the band has totient weight at most $2n$. The number $A_r$ of all subsets of that weight obeys, for any $u>0$,
```math
 \log A_r\le 2nu+\sum_{r\le j<2r}e^{-u\varphi(2j)}
             \le 2nu+\frac{C_1}{u^2 r}.
```
The last bound follows from $e^{-t}\ll t^{-2}$. Take $u=(nr)^{-1/3}$ to get $\log A_r\ll n^{2/3}r^{-1/3}$. Start with $r_0=\lceil\sqrt n\rceil$ and take $r=2^k r_0$, truncating the final band at $n$. The sum of these bounds is $O(\sqrt n)$ by a geometric series. The bits below $r_0$ and the discarded exceptional bits cost at most $O(\sqrt n+d^2)=O(\sqrt n)$ in logarithm. Multiplication of the bounds on conditional choices gives the claimed scalar-uniform estimate.

## Lifting an entire component at the original prime

Use the ordinary native value $W_B$ of an accepted modular output, chosen through the full labeled partition. Fix any modular scalar $s\ne0$ and require that $sV_B(x)$ be ordinary. The factors are nonzero by the order bound on $x$. For an accepted neighbor obtained by adding bit $j$, the corresponding ordinary values satisfy $`W_{B\cup\{j\}}\equiv(1+\alpha^j)W_B`$ at the reduction. The difference has absolute norm at most $(3n)^d\exp(2nH)<p$ if nonzero. The equality is thus exact, and $W_B/V_B(\alpha)$ is constant throughout each component. The native bound applies. More generally the same direct lifting works for all changes of at most $k$ bits whenever $d\log(2^{k+1}n)+(k+1)nH<\log p$, by clearing the binomials on both sides. This allows a growing radius when $H\to0$.

For the larger radius, enumerate the $n^{O(1)}$ possible irreducible factors of signed hosts of degree at most $\log n$. For each eligible factor with support $K\le 2^{n/4+o(n)}$, fix one ordinary representative for each of its $K$ values. One can use a deterministic cap $K\le2^{n/4+\lceil\log n\rceil}$, since the final block costs at most $\log n$ bits. A comparison of two accepted masks $B,B'$ depends after cancellation only on their signed difference pattern and on the two ordinary representatives. Its cleared difference is
```math
 W_B\prod_{j\in B'\setminus B}(1+\alpha^j)
 -
 W_{B'}\prod_{j\in B\setminus B'}(1+\alpha^j).
```
When nonzero this has log absolute norm $O(n^2+dn)$ for $H\le1$, so has $O(n)$ prime divisors in the dyad. At Hamming distance at most $n/16$, the number of patterns is at most $2^{(h_2(1/16)+1/16)n+o(n)}$, where $h_2$ is binary entropy and $h_2(1/16)+1/16<0.401$. Including the $K^2$ pairs costs at most $2^{n/2+o(n)}$. Thus the number of excluded primes is at most $2^{0.902n}$ for sufficiently large $n$. Off this set all short comparisons lift simultaneously, giving a common native scalar on every component, for every modular scalar.

The stronger condition is compatible with the original deterministic choice of primes by testing the component size at each candidate minimizing multiplier. At each fixed prefix width the original passing primes have positive relative density in sufficiently large dyads, so the additional exclusions still permit arbitrarily large passing widths. The separated-component conclusion gives a constraint on any proposed source of exponential ordinary support. It supplies no lower bound for the number of accepted components.
