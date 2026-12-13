# What all ratios of a translated power list can detect

Let $n=\lceil\log_2p\rceil$, write $S_n(x)$ for the binary subset sums of $1,x,\ldots,x^{n-1}$ in the prime field, and write $b$ for the largest number of these sites with distinct subset sums. There is a single relative-density-one set of primes with the following property. Fix $0<\epsilon,\delta<1$. Suppose $`\mathop{\mathrm{ord}}_p(x)>2n^2`$. For at least a fraction $\delta$ of the integers $2\le a\le n^3$, suppose either some $a+x^i$ is zero or some pair $0\le i<j<n$ has
```math
   \left|S_n\!\left(\frac{a+x^j}{a+x^i}\right)\right|\le p^{1-\epsilon}.
```
Then, at every sufficiently large retained prime,
```math
                     |S_n(x)|\ge \exp\big(c n\min(\delta,\sqrt\epsilon)\big)             \tag{1}
```
with an absolute $c>0$. This tests the original multiplier by counting short integer translations with a deficient ratio. The pair can depend on the integer. Conversely, along any slow sequence $\ln |S_n(x)|=o(n)$ on the same primes, a fraction $1-o(1)$ of these integers simultaneously gives $p^{1-o(1)}$ binary sums at **every** pair ratio. A common translation preserves the cardinality of the subset sums within each fixed weight exactly.

## What is true for an arbitrary list at every prime

For distinct residues $v_0,\ldots,v_{n-1}$, let $S(v)$ consist of their ordinary binary sums. Writing $S_t(v)$ for sums of exactly $t$ sites gives $S_t(a+v)=at+S_t(v)$ and hence
```math
       |S(v)|/(n+1)\le |S(a+v)|\le (n+1)|S(v)| .                                    \tag{2}
```
Usually a full-field shift makes the powers of all the ratios fast. More generally, take $1\le q\le n$ and consider all the rational functions
```math
        R_e(A)=\prod_{j\lt n}(A+v_j)^{e_j},\qquad
                 e\in\mathbb Z^n,\quad 0<\|e\|_1\le q .
```
They are nonconstant by unique factorization. Each has degree at most $q$, and the number of functions is at most $K=\binom{2n+q}{q}$ by counting nonnegative exponent vectors on $2n$ symbols. Denote by $C_n(y)$ the collision probability of two independent fair binary sums of width $n$ at $y$. Exclude at most $n$ shifts where a translated site is zero. For any $L>0$, at most $n+K q(n-1)/L$ shifts are excluded or give any $e$ with $C_n(R_e(a))>2^{-n}+L$.

Indeed for any nonzero difference polynomial $W$ from two such words, the numerator of $W(R_e(A))$ is nonzero and has degree at most $q(n-1)$. The zero polynomial has probability $2^{-n}$. Sum over $a$, average over the difference law, and apply Markov's inequality and the union bound. In particular for $q=o(n)$ choose $L=n^3qK/p$. All but $O(p/n^2+n)$ shifts simultaneously give at least $1/(2^{-n}+L)=p^{1-o(1)}$ sums at every tested product. In the order $v_0,\ldots,v_{n-1}$ every consecutive product of the steps $(a+v_{j+1})/(a+v_j)$ is already a ratio of two sites and is covered at $q=2$.

One can take $v_j=j$. Its subset sums are precisely the integers from zero through $n(n-1)/2$ for large $p$. The translated list still has only $O(n^3)$ sums by (2), even when every tested multiplicative expression satisfies the near-full lower bound. This gives an unconditional obstruction to inferring an exponential subset-sum bound from homogeneous walks at all those expressions. A translated geometric list retains additional structure in its differences, for instance the ratio of consecutive differences recovers its original multiplier.

## Short integer translations at the original geometric list

At every eligible mark with $b\le c_0 n$, the measured-rank lift supplies a monic irreducible nontorsion unit polynomial $P$ reducing to zero at $x$. At a root $\alpha$ let $d=\deg P\ll b$ and $H=\ln M(P)\ll b/n$. All eligible marks of rank at most $r\le c_0 n$ in $2^{n-1}<p<2^n$ can be covered using at most $\exp(K_0(1+r^2/n))$ polynomials with those bounds at ceiling $r$. The constants here and below are absolute. [Measured-rank lift and source count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Put $N_i(A)=N_{\mathbb Q(\alpha)/\mathbb Q}(A+\alpha^i)$. These are monic degree-$`d`$ polynomials with pairwise disjoint sets of complex roots. In fact the absolute logarithmic height of every conjugate of $-\alpha^i$ is $iH/d$, and these heights are distinct for $0\le i<n$. This includes $N_0(A)=(A+1)^d$. For each distinct pair, $N_j(A)-N_i(A)$ and $N_j(A)+N_i(A)$ are both nonzero. Remove at most $2d\binom{n}{2}$ integer shifts where a pair of these norms is equal up to sign. For any other integer $a\ge2$, every ratio $\beta=(a+\alpha^j)/(a+\alpha^i)$ has rational norm different from $1$ and $-1$. Its denominator and numerator are nonzero because every $\alpha^i$ is a unit. Thus $\beta$ cannot be a root of a nonzero polynomial with coefficients $0,1,-1$ and both end coefficients nonzero. Such a root would be an algebraic unit. Trimming initial and terminal zero coefficients proves that the binary powers of every one of these ratios have distinct sums at every width.

It remains to quantify which collisions appear on reduction. Fix one of these native ratios, $a\le n^3$, and put $u=a+\alpha^j$, $v=a+\alpha^i$. A nonzero width-$`n`$ difference word $W$ gives the nonzero algebraic integer $v^{n-1}W(u/v)$. Its log absolute norm is at most
```math
        d\ln n+(n-1)\{d\ln(a+1)+(n-1)H\}=O(n^2\ln(2n)).
```
This follows by bounding both $|\sigma u|$ and $|\sigma v|$ by $(a+1)\max(1,|\sigma\alpha|)^{n-1}$. A collision at any reduction where the denominator is nonzero forces $p$ to divide this norm. There are $O(n\ln(2n))$ possible primes in the dyad and at most $d\le n$ roots per prime (shrinking $c_0$ if needed). After averaging over all nonzero difference words, the sum of $C_n((a+x^j)/(a+x^i))-2^{-n}$ over such prime-root pairs is $O(n^2\ln(2n))$.

Sum these nonnegative quantities over at most $n^5$ triples $(a,i,j)$ per source and the catalogue for rank ceiling $r$, retaining only the native ratios of norm different from $\pm1$. The total is $O(n^8\exp(K_0(1+r^2/n)))$. Markov's inequality, with a threshold enlarged by an absolute constant, removes $O(2^n/n^5)$ primes so every term at a remaining prime is at most
```math
                2^{-n} n^{13}\exp(K_0(1+r^2/n)).
```
Taking the union over the integer ceilings costs $O(2^n/n^4)$ primes per dyad and gives one relative-density-one set by the prime number theorem. At such a prime take $r=b$. Except at $O(bn^2+n)$ shifts, accounting also for the at most $n$ modular zero sites, every pair therefore satisfies
```math
           \ln |S_n((a+x^j)/(a+x^i))|\ge \ln p-K_1(1+b^2/n+\ln n).                   \tag{3}
```
Here the support is at least the reciprocal of collision probability. If the small-rank cutoff fails then (1) follows from $|S_n(x)|\ge2^b$. Below the cutoff, either the exceptional shifts already number at least $\delta(n^3-1)$, forcing $b\gg \delta n$, or one of the deficient ratios satisfies (3), forcing $`b\gg\sqrt\epsilon\, n`$ for sufficiently large $p$. This gives (1). If $\ln |S_n(x)|=o(n)$ then $b=o(n)$, and both the exceptional fraction and the normalized loss in (3) tend to zero. No positive frequency of deficient translations has been proved for a putative slow original multiplier.
