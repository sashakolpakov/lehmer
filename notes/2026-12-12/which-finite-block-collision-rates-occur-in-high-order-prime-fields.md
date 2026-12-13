# Which finite-block collision rates occur in high-order prime fields

Fix any nontorsion algebraic unit $\beta$ and integer $m\ge1$. Enumerate the pairs of subsets of $`\{0,\ldots,m-1\}`$ with the same ordinary sum at $\beta$, and form the explicit polynomial
```math
 F_m(t)=\sum_{U_A(\beta)=U_B(\beta)}t^{|A|+|B|},
 \qquad J_m(\lambda)=\ln4-\frac1m\inf_{t>0}
                    \big(\ln F_m(t)-2m\lambda\ln t\big).                 \tag{1}
```
Write $K_m$ for the number of distinct ordinary sums in this block. On a positive-relative-density set of primes there are multipliers $x$ of order greater than $p^{1/3}$ with the following simultaneous properties at $n=\lfloor\log_2p\rfloor$:
```math
      n^{-1}\ln|S_n(x)|\longrightarrow m^{-1}\ln K_m ;
 \qquad
      R_1(k)\longrightarrow J_m(\lambda)
      \quad\text{if }k/n\to\lambda\in(0,1),\ J_m(\lambda)\le\ln2 .        \tag{2}
```
Here $R_1(k)$ is the negative log per site of the probability that $G_B-xG_A=k(1-x)$, with $G_A=|A|-U_A(x)$ and $A,B$ independent fair subsets of the $n$ sites. There is no support-size cutoff. Where $J_m(\lambda)>\ln2$, the argument bounds the lower limit of the modular rate by $\ln2$ and its upper limit by $J_m(\lambda)$.

For a specific example take $\beta$ the real root of $T^3-T-1$ and $m=4$. The only nonzero signed differences vanishing in the block are the two signs of that cubic. The bit at position two is free in each such collision, giving
```math
                K_4=14,\qquad F_4(t)=(1+t^2)^4+2t^3(1+t^2).
```
The limiting ordinary support exponent in base $p$ is $\log_2(14)/4$. At the center the limiting match rate in natural logarithms per site is $\ln(64/5)/4$. The limiting function has second derivative $80/17$ there. Since the center rate is strictly below $\ln2$, the whole function (1) holds on an open interval about one half. The ordinary exponent here exceeds one half.

## The finite-block pressure in a full-degree radical

On each dyad $X=2^n\le p<2X$ choose two distinct primes $\ell$ just below $n/m$ and asymptotic to it, using the prime number theorem. For $\alpha^\ell=\beta$ the extension over $K=\mathbb Q(\beta)$ has degree $\ell$ for all sufficiently large prime $\ell$. Otherwise the relative norm gives $\beta^s$ an $`\ell`$th power in $K$ for some $1\le s<\ell$, making $\beta$ an $`\ell`$th power in $K$ by Bézout. Such roots have bounded degree and diminishing positive height, impossible by Northcott. The residue classes of the exponents modulo $\ell$ now have independent coordinates in the power basis over $K$. Most lanes have length $m$, the other $o(\ell)$ lanes have length $m+1$; hence the native support is $\exp(n\ln K_m/m+o(n))$. [Lane decomposition](../2026-12-11/splitting-one-prime-power-list-without-losing-a-fixed-fraction-of-its-sums.md)

Write $A_j,B_j$ for the binary polynomials evaluated at $\beta$ on lane $j$. A centered match at $\alpha$ of total cardinalities $a,b$ says
```math
      U_B(\alpha)-\alpha U_A(\alpha)=(b-k)-(a-k)\alpha .
```
Thus all lanes $j\ge2$ satisfy $B_j=A_{j-1}$. The first two satisfy $B_0-\beta A_{\ell-1}=b-k$ and $B_1-A_0=k-a$. Evaluation at a contracting embedding of $\beta$ bounds $|b-k|+|a-k|$ by a constant depending only on $\beta$. The unmatched boundary lanes and all pairs incident to the longer lanes use $o(n)$ bits in total. For each remaining lane pair the generating polynomial is $F_m(t)$. Therefore for every fixed $t>0$ the native match count has upper log rate at most $m^{-1}\ln F_m(t)-2\lambda\ln t$.

For the matching lower bound take $L=\ell-o(\ell)$ interior length-$`m`$ pairs and set all other digits to zero. Choose the same total cardinality $k$ in both words. All native comparisons will then hold if the ordinary sums match in every interior pair. Give each of the finitely many allowed pair types $w=(A',B')$ probability proportional to $t^{|A'|+|B'|}$. The positive tilt $t$ can be chosen so that each mean cardinality is $k/L$, since the empty and full diagonal pairs occur and the total weight has strictly positive variance. It tends to the minimizer in (1) when $k/n\to\lambda\in(0,1)$. Use each type a number of times equal to its mean count rounded down. Swapped types have equal counts, so the two total weights still agree. The resulting deficit relative to $k$ is a nonnegative integer at most $m$ times the number of unfilled lanes. Fill these with diagonal pairs of the necessary sizes. There are only boundedly many such lanes for fixed $m$. The multinomial formula and Stirling now give exactly the claimed lower exponent. This proves the native rate (1) along every sequence in the interior.

At $\lambda=1/2$ the tilt equals one by complementation. If $Z$ counts the sites where the two bits agree in a uniformly chosen equal-endpoint pair from the block, then
```math
            J_m(1/2)= -m^{-1}\ln(F_m(1)/4^m),\qquad
            J_m''(1/2)=4m/\mathbb E Z .                                   \tag{3}
```
Indeed a signed difference fixes all unequal bits. The equal bits remain independent fair common bits, so the total weight has conditional mean $m$ and conditional variance $Z$. Differentiating the strictly convex log generating function in $\ln t$ gives (3). For the cubic example $\mathbb E Z=(16\cdot4+4\cdot1)/20=17/5$. This derivative concerns the limiting rate function. A local difference on just three neighboring integer layers requires a separate estimate. [One-step curvature at radical reductions](../2026-12-11/how-one-bit-switches-control-the-curvature-of-middle-collision-counts.md)

## Transferring probabilities to primes at the inverse-prime scale

For either choice of $\ell$ and each $0\le k\le n$, compare the modular and native centered events. Every extra match at a reduction prime divides the integer norm of a **nonzero** native difference from the displayed cardinality identity. Its log absolute norm is at most $O_{\beta,m}(n\ln(2n))$, since the degree is at most $[K:\mathbb Q]\ell$, $M(\alpha)=M(\beta)$, the coefficient one-norm is at most $6n$, and the degree of the evaluating polynomial is at most $n$. Each pair of binary words therefore contributes to the excess mass at only $O_{\beta,m}(\ln(2n))$ dyadic primes, even allowing any of the reductions at each prime. Average with the fair probability of each pair. The sum over these primes of the largest possible excess probability is at most $O_{\beta,m}(\ln(2n))$ for a given $k$ and label.

For the ordinary support, give one representative of each native value equal probability. The same bound holds for collision probability in excess of the native $1/|S_n(\alpha)|$ under this distribution, by testing ordinary differences. Taking both labels and all $k$, Markov's inequality discards only $O_{\beta,m}(2^n\ln(2n)/n^4)=o(2^n/n)$ primes if the permitted excess in any test is $n^5 2^{-n}$. Thus **all** probabilities at surviving reductions are within $n^5 2^{-n}$ of their native probabilities, including an error of the favorable sign. In particular the modular support is at most the native support and at least $[1/|S_n(\alpha)|+n^5 2^{-n}]^{-1}$ by Cauchy–Schwarz. These bounds give both parts of (2), including exponential rate equality at the inverse-prime threshold. They concern probability mass, and allow individual additional modular matches.

Finally take primes splitting completely in the normal closure of $K$, a set of positive relative density. The dyadic primes where a reduction of $\beta$ has order at most $(2X)^{1/3}$ divide norms of $\beta^j-1$ with $j$ up to that bound. The logarithm of their product is $O_\beta(X^{2/3})$, negligible for prime counting. At most $1+X/(\ell_1\ell_2)=o(X/n)$ integers are one modulo both candidate radical degrees. At any remaining prime take the radical degree coprime to $p-1$ and take the unique $`\ell`$th root of the selected reduction of $\beta$. Its order is the order of that reduction. Removing the exceptional dyadic sets preserves the density of the completely split primes. This proves the assertions simultaneously along that family.

## One-step curvature above the square-root support cutoff

If $m$ is even and the seed admits any two distinct equal-endpoint words of width $m$, then $F_m(1)>2^m$ and hence $J_m(1/2)<\ln2$. On a positive proportion of primes in each dyad with $n=m\ell$ for all sufficiently large prime $\ell$, the single-step log curvature of the match count $N(k)$ actually satisfies
```math
        n\ln\frac{N(n/2-1)N(n/2+1)}{N(n/2)^2}
                         \ \longrightarrow\ -\frac{4m}{\mathbb E Z}.    \tag{4}
```
To see this, choose the one radical degree $\ell$ on these dyads. The native local limit calculation for the sum of $\ell-2$ independent lane weight pairs applies to every seed, with the covariance inverse taken on the span of the lattice they generate. In particular all three native probabilities are $\exp[-nJ_m(1/2)+O_m(\ln n)]$ and their log curvature has the limit in (4). The support restriction in the earlier argument entered only in its prime sieve. The weighted sieve above now gives exponentially small relative errors on each of the three probabilities, which remain negligible after multiplying by $n$. Primes congruent to one modulo this single $\ell$ cost $O(X/(\ell\ln X))$ by Brun–Titchmarsh; the remaining prime and order selections are as before. The cubic example therefore has actual one-step limit $-80/17$ along the indicated high-order reductions. [Native local limit argument and dyadic prime selection](../2026-12-11/how-one-bit-switches-control-the-curvature-of-middle-collision-counts.md#exact-one-step-limit-on-high-order-reductions-of-full-degree-radicals)

## Adjacent layers for the cubic on the same prime family

For the cubic and $m=4$, write $N(k)=4^n\exp(-nR_1(k))$. On the full prime family of (2), for every $k/n\to\lambda\in(0,1)$ with $J_4(\lambda)<\ln2$,
```math
 \ln\frac{N(k+1)}{N(k)}\longrightarrow -J_4'(\lambda),\qquad
 n\ln\frac{N(k-1)N(k+1)}{N(k)^2}\longrightarrow -J_4''(\lambda).
                                                                    \tag{5}
```
In particular the one-step curvature at the middle tends to $-80/17$.

First work at the native radical. The length-five lanes form an initial segment of the residue indices. At most one interior pair has different lengths. Include its two masks, when present, with the four boundary masks. Their number of bits is bounded absolutely. The remaining pairs have lengths four ($L\sim n/4$ pairs) or five ($s=o(L)$ pairs). For a same-length pair satisfying ordinary endpoint equality, let $W=(|A'|,|B'|)$ and weight it by $t^{|A'|+|B'|}$, normalized by $F_4(t)$ or $F_5(t)$. Write $Z$ for the sum of these independent two-weight vectors and $v=(1,1)$. Choose $t=t_n>0$ so that $\mathbb E Z=kv$. Interchanging the masks gives equal coordinate means. Strict increase of the mean total and $4L+5s=n-O(1)$ give existence for large $n$ and $t_n\to t_\lambda$, the tilt in (1).

Each feasible choice of the bounded boundary and mixed masks prescribes $Z=(k+j)v+u$ at layer $k+j$, for a bounded integer vector $u$ independent of $j$. Indeed the mixed pair, if present, must fulfill its ordinary equality, and the two boundary coordinates prescribe the shifts from the two total cardinalities. The empty choice gives $u=0$. Collecting multiplicities $c_u$, the native count divided by $F_4(t)^L F_5(t)^s t^{-2(k+j)}$ is
```math
     M_j=\sum_u c_u t^{-u_1-u_2}\Pr_t(Z=kv+jv+u).
```
Its Fourier integral on $[-\pi,\pi]^2$ has integrand $\Phi(\xi)g(\xi)e^{-ij\xi\cdot v}$, where $\Phi$ is the centered characteristic function of $Z$ and $g(\xi)=\sum_u c_u t^{-u_1-u_2}e^{-i\xi\cdot u}$. Uniformly near zero, $g(\xi)/g(0)=1+O(|\xi|)$, and $g(0)\ge1$.

The length-four weights include $(0,0),(1,1),(1,2)$, using $\beta^3=1+\beta$ for the last. They generate $\mathbb Z^2$ by their differences. Thus their characteristic function has modulus strictly below one away from zero on the torus. Its covariance $\Sigma$ at $t_\lambda$ is positive definite. Both facts are uniform for tilts near $t_\lambda$. At $\xi=w/\sqrt L$, the bounded-step Taylor expansion gives $\Phi(\xi)\to\exp(-w^\top\Sigma w/2)$ since $s/L\to0$. The $L$ length-four factors bound its modulus by $e^{-c|w|^2}$ near zero and by an exponentially small quantity off a fixed neighborhood. Fourier inversion therefore gives $M_0\asymp g(0)/L$. For the first difference multiply the integrand by $e^{\mp i\xi\cdot v}-1$. After scaling by $\sqrt L$ its leading integral vanishes by oddness, so $M_{\pm1}/M_0=1+o(L^{-1/2})$. For the second difference the factor is $2\cos(\xi\cdot v)-2$. Gaussian dominated convergence gives
```math
           L(M_1+M_{-1}-2M_0)/M_0\longrightarrow -v^\top\Sigma^{-1}v.
```
The first-difference bound makes the quadratic errors from taking logarithms $o(1/L)$. Undoing the tilt gives the first limit in (5) since $J_4'(\lambda)=2\ln t_\lambda$. The tilt cancels from the second difference. Exchange symmetry gives $v^\top\Sigma^{-1}v=4/\mathop{\rm Var}_{t_\lambda}(|A'|+|B'|)$. Differentiating (1) and using $n/L\to4$ gives the second limit. Finally the native probabilities at $k$ and $k\pm1$ all equal $\exp(-nJ_4(\lambda)+o(n))$ on the exponential scale. The additive error $n^5 2^{-n}$ of the simultaneous sieve is exponentially small relative to each. This transfers both one-step limits to the same modular family.
