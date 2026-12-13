# When erasing initial powers makes a small signed sum detect Lehmer

Let $p$ be an odd prime, $y\in\mathbb F_p^\times$, and $n=\lfloor\log_2p\rfloor$. For $0\le k<n$, let $R_k(p,y)$ be the least nonzero circle distance of a signed sum of $y^k,\ldots,y^{n-1}$. A signed sum has coefficients in $`\{-1,0,1\}`$, so it is a difference of two ordinary subset sums on the retained sites. Write $K_m(y)$ for the number of ordinary subset sums on the first $m$ sites. All densities below are relative to the primes.

**A bounded number of erased sites.** For every $p,y$ and $1\le k<n$,
```math
               R_k(p,y)\le p\,2^{-\lfloor(n-1)/k\rfloor}
               \qquad\text{if }\lfloor(n-1)/k\rfloor\ge1 .
               \tag{1}
```
Consequently, for fixed $k$ one obtains a power saving $R_k\le O_k(p^{1-1/k})$ at every multiplier. For $k=0$ one has $R_0=1$. Using all words whose ones are separated by at least $k$ gives the stronger bound $R_k\le p\exp(-(n-k)t_k)$ with $e^{-kt_k}+e^{-t_k}=1$. [Separated-word proof and exact last integer site for every Salem number](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

**An unbounded number of erased sites.** Fix any integer sequence $k=k(n)$ with $\limsup_n k(n)=\infty$ such that $n-k\ge\eta n$ eventually for some $\eta>0$. Then Lehmer's conjecture is equivalent to the following assertion. There exist $\epsilon>0$ and a density-one set of primes such that, for all sufficiently large primes in that set,
```math
       R_{k(n)}(p,y)\le p^{1-\epsilon}
       \quad\text{for every }y\text{ of order greater than }p^{1/3}.
       \tag{2}
```
The erasures can tend to infinity arbitrarily slowly, or be unbounded only on a subsequence. If $\liminf_n(n-k(n))/n=0$, (2) fails unconditionally. Together with (1), this classifies integer erasure schedules. No lower cutoff on the nonzero distance is required. In particular the fixed-block pigeonhole argument in (1) ceases to give a fixed exponent precisely in a regime where a fixed exponent would prove the conjecture.

## Every multiplier at fixed erasure

Set $q=\lfloor(n-1)/k\rfloor$. Consider binary sums on sites $0,k,\ldots,qk$. If two different words agree, subtract and divide by their lowest nonzero power of $y^k$. The constant coefficient becomes $\pm1$ and the remaining terms represent $\mp1$ on sites $k,2k,\ldots,qk$. Otherwise even the list without its constant site gives $2^q$ distinct residues. Two cyclic neighbors have distance at most $p/2^q$, and their nonzero difference is a signed word on the retained sites. This proves (1).

## Uniform growth and the converse sieve

The finite-field Lehmer criterion at these quantifiers asks for $K_n(y)\ge p^\delta$ for some fixed $\delta>0$ at all the eligible multipliers on a density-one set of primes. The two implications follow from the finite-field criterion and its splitting-prime converse. [Width and order quantifiers](https://github.com/1337isnot1337/solved-conjectures/pull/1319) · [Breuillard and Varjú, Theorem 4 and its proof](https://arxiv.org/pdf/1810.13363)

For $m=n-k$ and $b=\lceil n/m\rceil$, split the full list into $b$ consecutive blocks. Then $K_n\le K_m^b$. Cyclic spacing gives $R_k\le p/K_m$, because the retained ordinary support is $y^k S_m(y)$ and has at least two elements. Thus the forward implication in (2) allows $\epsilon=\delta/\lceil1/\eta\rceil$.

For the converse assume Lehmer fails. Given $0<\epsilon<1$, fix a nontorsion algebraic unit $\alpha$ with $H=\ln M(\alpha)<\epsilon\ln2$. Such a unit has a conjugate of modulus $r<1$ by the unit norm and Kronecker's theorem. At that conjugate every signed sum on the retained sites has absolute value at most $r^k/(1-r)$. Once $k$ is sufficiently large, no such algebraic integer can equal a nonzero rational integer.

At fixed $\alpha$ of degree $d$, the number of distinct algebraic values of all width-$`n`$ signed words is $O_\alpha((n+1)^d e^{nH})$. To see this, embed the ring of integers as a lattice. At an embedding with base of modulus $s$, the absolute value is at most $n\max(1,s)^{n-1}$. Counting fundamental cells in the box enlarged by one fixed fundamental cell gives the bound, counting complex embeddings with their multiplicity. Multiplying by $\alpha^k$ preserves cardinality, so the corresponding bound on retained values even has $e^{(n-k)H}$ in place of $e^{nH}$.

In a dyad $X=2^n\le p<2X$, compare every retained algebraic value $z$ to every integer $0<|u|\le(2X)^{1-\epsilon}$. The norm of $z-u$ is a nonzero integer with logarithmic size $O_\alpha(n)$. Thus only $O_\alpha(1)$ dyadic primes divide any one norm. The union of these primes has size
```math
       O_\alpha\big((n+1)^d X^{1-\epsilon+H/\ln2}\big)=o(X/\ln X).
```
On each dyad with $k$ larger than the fixed threshold determined by $r$, outside this union every reducing root of the minimal polynomial of $\alpha$ violates (2). There is a positive density of completely split primes in its Galois closure. Among primes in a dyad, those having any reduction of order at most $(2X)^{1/3}$ divide the product of the norms of $\alpha^j-1$ over $1\le j\le(2X)^{1/3}$. This nonzero product has logarithmic size $O_\alpha(X^{2/3})$. By the prime number theorem form of Chebotarev, completely split primes have a fixed positive relative proportion in every sufficiently large dyad. Removing the small-order primes and the sieve exclusions thus leaves a fixed positive proportion with a high-order counterexample in each of infinitely many dyads. This contradicts natural density one.

Finally, consider any subsequence of widths with $m=n-k=o(n)$. At each prime in these dyads and every $0<|u|\le p^{1-\epsilon}$, each of the $3^m$ polynomials $T^k G(T)-u$ is nonzero and has degree less than $n$ (eventually $k>0$). Hence at most $2n3^m p^{1-\epsilon}=o(p)$ multipliers can meet (2). There are $O(p^{2/3})$ multipliers of order at most $p^{1/3}$, by summing the degree bounds for $T^j-1$. Thus a $1-o(1)$ fraction of all multipliers have high order and miss the interval, at every prime on those dyads. This proves the third case without any algebraic source.

## The exact last initial site at Lehmer's degree-ten number

For a fixed nontorsion unit $\alpha$, let $b(\alpha)$ be the largest $k\ge0$ for which a finite signed sum using only sites at least $k$ is a nonzero rational integer. The contracting conjugate makes $b(\alpha)$ finite. Equivalently the permitted indices are $0,1,\ldots,b(\alpha)$.

Let $\tau$ be the largest real root of
```math
       P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
```
Then $b(\tau)=11$. In fact the following polynomial evaluates to **one** at $\tau$,
```math
       F(T)=\sum_{j=11}^{21}T^j+T^{23}+T^{26}+T^{27}
                    +T^{29}+T^{30}+T^{31}-T^{36}-T^{37}.
```
An exact certificate is $F-1=-P Q$, where
```math
 Q=T^{27}+T^{24}+T^{22}+T^{20}+T^{18}+T^{16}+T^{15}+T^{13}
      +T^{12}+T^{10}+T^9+T^7+T^5+T^2-T+1.
```
At the reciprocal conjugate every word starting at site 12 has absolute value strictly less than $\tau^{-12}/(1-\tau^{-1})<1$. For the latter bound one may substitute $147/125<\tau$ in the decreasing function $x^{-11}/(x-1)$, obtaining a rational number below $0.956$. The root bound follows from the opposite signs of $P$ at $1.176$ and $1.177$.

At fixed erasure 11 the identity witnesses distance one at every reducing prime of $P$ as soon as $n\ge38$. At fixed erasure 12, on density-one primes restricted to the reductions that exist, the least nonzero distance is
```math
        R_{12}(p,y)=p^{1-\log_2\tau}(\ln p)^{O(1)} .
        \tag{3}
```
Here and below a two-sided polylogarithmic factor permits positive and negative exponents.

More generally, for every fixed Salem number $1<\beta<2$, there is one density-one set on which, at every reducing root and simultaneously for $b(\beta)<k<n$,
```math
    \ln\big(p/R_k(p,y)\big)=(n-k)\ln\beta+O_\beta(\ln(2n)).
    \tag{4}
```
For $m=n-k$, the real binary sums of width $m$ at $\beta$ have gaps at most one. This follows by adjoining each next power, since $\beta^j\le1+\sum_{i<j}\beta^i$ and the two translated supports each have gaps at most one. Consequently there are $\gg_\beta\beta^m$ distinct binary sums. Each nonzero difference has norm $O_\beta((2m)^{d-2}\beta^m)<p$ for all $m\le n$ and sufficiently large $p$, by using the expanding, contracting and unit-circle conjugates. Hence reduction is injective on these binary sums, proving the upper bound for $R_k$ by spacing.

There are $O_\beta((2n)^d\beta^m)$ signed algebraic values after multiplying the width-$`m`$ values by $\beta^k$. For $k>b(\beta)$ no such value is a nonzero rational integer. Apply the preceding norm sieve at $U=X\beta^{-m}/(2n)^{d+5}$, and sum over the at most $n$ choices of $k$. This excludes $O_\beta(X/n^4)$ primes per dyad and proves the other bound. For each $k\le b(\beta)$, the least positive absolute native integer instead equals $R_k$ eventually on this same set after omitting a density-zero family. Indeed a single fixed word realizes it, and comparisons against all smaller nonzero integers have nonzero norms and cost $O_\beta((2n)^d\beta^n)$ exclusions per dyad. For $\tau$ this least native integer is one for all $k\le11$.

There is also an every-prime lower bound in this fixed-source computation. For $b(\beta)<k<n$, let $u$ be a nonzero integer of least absolute value representing a signed tail at a reducing prime. Its signed algebraic witness $z$ differs from $u$, so $p\mid N(z-u)$. The expanding coordinate of $z$ is $O_\beta(\beta^n)$, the contracting coordinate is bounded, and the other coordinates are $O(n)$. Consequently
```math
     p\ll_\beta (|u|+\beta^n)(|u|+1)(|u|+n)^{d-2}.
```
As $\beta<2$, $|u|\le n$ is impossible for large $p$. Splitting at $|u|=\beta^n$ gives, for **every** sufficiently large reducing prime and every such $k$,
```math
 R_k(p,y)\gg_\beta \min\{p^{1/d},(p/\beta^n)^{1/(d-1)}\}.
```
At $\tau$ the first erasure beyond the certificate therefore changes the minimum from one to at least a constant times $p^{(1-\log_2\tau)/9}$ even before any primes are excluded.

For any fixed nontorsion unit $\alpha$, every $k\ge1$ with $k\ln M(\alpha)<\ln2$ allows a signed representation of one using only the sites $k,2k,\ldots$. Indeed the number of algebraic values of width-$`m`$ binary words at $\alpha^k$ is at most $O_{\alpha,k}(m^d M(\alpha)^{km})<2^m$ eventually. Normalize a collision at its first differing site as in (1). For a Salem number $\beta$, this stride criterion is exact. When $\beta^k\ge2$, every finite signed word on positive multiples of $k$ has absolute value strictly below one at the contracting conjugate. In particular at $\tau$, a signed representation of one using positive multiples of $k$ exists exactly for $1\le k\le4$, whereas using arbitrary sites from $k$ onward permits $k$ through 11.

## How the last integer site changes in a radical extension

If $\gamma^j=\alpha$ and $[\mathbb Q(\gamma):\mathbb Q(\alpha)]=j$, then
```math
                         b(\gamma)=j b(\alpha).
```
Group a signed expansion at $\gamma$ by its exponents modulo $j$. Since $1,\gamma,\ldots,\gamma^{j-1}$ are independent over $\mathbb Q(\alpha)$, its value can be an integer only when its residue-zero sum already equals that integer and all other sums vanish. An original word starting at $k$ therefore represents exactly the same rational integers as words at $\alpha$ starting at $\lceil k/j\rceil$. The converse inserts zeros between successive sites. Full-degree prime radicals exist for arbitrarily large $j$ by the binomial irreducibility criterion and the finite generation of the unit group of $\mathbb Q(\alpha)$. In such a radical the minimal polynomial is $P_\alpha(T^j)$, so the Mahler measure is unchanged. In particular the value 11 becomes $11j$ in the full-degree radicals of Lehmer's number.
