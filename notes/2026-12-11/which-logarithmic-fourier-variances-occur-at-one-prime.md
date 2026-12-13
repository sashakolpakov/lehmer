# Which logarithmic Fourier variances occur at one prime?

Let $`p`$ be an odd prime, $`n=\lfloor\log_2p\rfloor`$, and let $`y\in\mathbb F_p^\times`$ have order greater than $`p^{1/3}`$. Write $`S_n(y)`$ for the distinct ordinary subset sums of $`1,y,\ldots,y^{n-1}`$. With $`e_p(z)=\exp(2\pi i z/p)`$ and $`h`$ uniform in $`\mathbb F_p`$, define

```math
 V_p(y)=\frac1n\mathop{\mathrm{Var}}_h\!
 \left(\sum_{i=0}^{n-1}\ln|1+e_p(hy^i)|\right),
 \qquad V_0=\frac{\pi^2}{12}.
```

On one set of primes of relative natural density one, the set of values $`V_p(y)/V_0`$ converges in Hausdorff distance to $`[0,2]`$. This means that all eligible multipliers have variances within $`o(1)`$ of the interval, and every point of the interval is within $`o(1)`$ of a variance at the **same** prime. For every fixed nonempty open interval $`I\subset(0,2)`$ whose closure excludes $`1`$, the number of eligible multipliers with normalized variance in $`I`$ is $`n^{1+o(1)}`$. Each has at least

```math
           |S_n(y)|\gg_I\frac{p}{n^2(\ln n)^2}                            \tag{1}
```

different ordinary binary sums. Thus a fixed deficit in the support exponent, $`\ln|S_n(y)|\le(1-\delta)\ln p`$ for $`\delta>0`$, forces the variance to converge uniformly to $`V_0`$ on these primes.

## One rational number determines all the short Fourier correlations

Work in a dyad $`X=2^n\le p<2X`$. Put $`B=n^3`$. At a positive lag $`j<n`$, record the reduced signed rational $`r_j`$ of height at most $`B`$ with $`y^j=r_j\bmod p`$, when it exists. Height means the maximum of the absolute numerator and positive denominator. There is at most one reading since $`2B^2<p`$ for large $`n`$. If $`r_j=u/v`$, set $`\epsilon_j=1`$ when $`uv`$ is odd and $`\epsilon_j=-1/2`$ otherwise. The established all-prime covariance formula gives, uniformly,

```math
 \frac{V_p(y)}{V_0}
 =1+2\sum_{j\ {\rm recorded}}
       \left(1-\frac jn\right)\frac{\epsilon_j}{|u|v}+o(1).               \tag{2}
```

This follows from orthogonality of cosine harmonics. At a rational hit the matching harmonic frequencies have absolute values $`l|u|,lv`$. Their signed coefficient products sum to the corresponding term of (2). [Logarithmic Fourier spectrum, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/the-logarithmic-fourier-spectrum-of-binary-power-sums-in-a-prime-cycle.md).

Consider every pair of signed reduced rationals $`r,t`$ of heights at most $`B`$, and $`1\le j,k<n`$. Discard the primes dividing the numerator of $`r^k-t^j`$ when that difference is nonzero. There are $`O(B^4 n^2)`$ choices, and each cleared numerator has log magnitude $`O(n\ln(2B))`$. This discards $`O(B^4 n^2\ln(2B))`$ primes in the dyad, a vanishing relative fraction. Consequently every pair of recorded lags satisfies $`r_j^k=r_k^j`$ over the rationals.

If there is a hit, let $`s`$ be the gcd of all recorded lags and take integers $`c_j`$ with $`\sum c_jj=s`$. Put $`q=\prod_j |r_j|^{c_j}=a/b`$ in positive lowest terms. The pair identities imply $`q^{j}=|r_j|^{s}`$ at every hit, so $`|r_j|=q^{j/s}`$. Also $`y^s=\pm q\bmod p`$. Since $`2n<\mathop{\mathrm{ord}}_p(y)`$, one has $`q\ne1`$. The height of $`q`$ is at most $`B`$, by taking any one hit. Thus the recorded lags are **exactly** the positive multiples $`ls<n`$ for which $`\max(a,b)^l\le B`$. In particular $`s`$ itself is recorded.

Write $`D=ab`$, $`\epsilon(D)=1`$ for odd $`D`$ and $`-1/2`$ for even $`D`$. With $`(x)_+=\max(x,0)`$, the variance satisfies

```math
 \frac{V_p(y)}{V_0}
 =1+2\epsilon(D)\sum_{l\ge1}\left(1-\frac{ls}{n}\right)_+D^{-l}+o(1).    \tag{3}
```

The missing terms of (2) beyond the height cutoff have total absolute weight at most $`2/B`$ before multiplication by $`2|\epsilon(D)|`$, since $`D\ge\max(a,b)\ge2`$. With no recorded hit (2) gives $`1+o(1)`$. For even $`D\ge2`$ the sum in (3) is at most $`1/(D-1)`$, placing the main term in $`[0,1]`$. For odd $`D\ge3`$ the same estimate puts it in $`[1,2]`$. A discrepancy from one bounded below by a fixed positive constant requires $`ab`$ bounded in terms of that constant.

## Realizing the full interval at the same primes

For $`d=2,3`$, exclude primes at which $`d`$ has order at most $`(2X)^{1/3}`$. Such primes divide the product of $`d^k-1`$ over $`1\le k\le(2X)^{1/3}`$. Its log size is $`O(X^{2/3})`$, so the excluded primes have relative density zero. Exclude also primes with $`p=1\bmod s`$ for some prime $`n/\ln n\le s<n`$. By Brun–Titchmarsh their relative dyadic count is at most $`O(\sum_s 1/(s-1))=O(\ln\ln n/\ln n)`$. For the last bound, split this range into $`O(\ln\ln n)`$ dyadic intervals and use $`\pi(t)\ll t/\ln t`$. [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36).

At each retained prime, every such $`s`$ is coprime to $`p-1`$. There is a unique $`y`$ with $`y^s=d`$, and its order equals the order of $`d`$. Since $`d`$ is a positive prime, the rational power formula above forces the first rational lag to be $`s`$ and $`q=d`$. Indeed, $`d=q^{s/s_0}`$ for that first lag $`s_0`$, and the valuation at $`d`$ gives $`s/s_0=1`$. The prime number theorem makes the available ratios $`s/n`$ dense in $`[0,1]`$ in Hausdorff distance. To see uniformity, cover any fixed compact subinterval of $`(0,1)`$ by finitely many fixed positive-length subintervals, each containing eligible prime lags after scaling by every sufficiently large $`n`$, then let the mesh and uncovered ends decrease to zero.

The function $`\sum_{l\ge1}(1-lt)_+d^{-l}`$ is continuous for $`0\le t\le1`$ by uniform convergence. It decreases from $`1/(d-1)`$ to zero. Thus $`d=2`$ realizes the limiting interval $`[0,1]`$ and $`d=3`$ realizes $`[1,2]`$. Every fixed open variance interval lying on either side of one has a preimage containing a fixed open interval of lag ratios. It therefore contains $`\gg_I n/\ln n`$ realizations at each retained prime. Different lags for the same $`d`$ give different multipliers by the order bound.

For the matching exponent, every multiplier in $`I`$ has a hit $`y^s=\pm a/b`$ with $`ab\ll_I1`$. Each such equation has at most $`\gcd(s,p-1)`$ roots. The sum of these gcds through $`n`$ is at most $`n\sum_{t\mid p-1,\,t\le n}1`$, by expanding $`\gcd(s,p-1)=\sum_{t\mid(s,p-1)}\varphi(t)`$. The mean of that last divisor count over the dyad is $`O(\sum_{t\le n}1/\varphi(t))=O(\ln n)`$ by Brun–Titchmarsh. For this last sum expand $`t/\varphi(t)=\sum_{v\mid t}\mu^2(v)/\varphi(v)`$ and use convergence of $`\prod_{\ell\ {\rm prime}}(1+1/(\ell(\ell-1)))`$. Outside a further relative fraction $`O(1/\ln n)`$, there are at most $`O_I(n(\ln n)^2)`$ multipliers. All exclusions are independent of $`I`$. Vanishing relative counts in these dyads also give relative natural density zero by summing the earlier dyads.

## Counting original binary endpoints at a rational return

For any two independent fair binary words, let $`G`$ be their difference polynomial. Its probability of being identically zero is $`2^{-n}`$. Each nonzero $`G`$, after deleting its initial monomial and adjusting the leading sign, is monic with unit constant coefficient. All its nonzero roots are algebraic units. For any reduced signed fraction $`a/b\notin\{0,\pm1\}`$ with $`b>0`$ and lag $`1\le s\le n`$, the integer $`\mathop{\mathrm{Res}}(bT^s-a,G)`$ is nonzero, since a root whose $`s`$-th power is this rational cannot be an algebraic unit. Its log absolute value is at most

```math
        s\ln n+n\ln\max(|a|,b)
```

by multiplying $`|G(z)|\le n\max(1,|z|)^{n-1}`$ over the $`s`$ binomial roots and including the leading coefficient of the binomial. Consequently this resultant has $`O(\ln(n\max(|a|,b)))`$ prime divisors in the dyad. Any $`p`$ where $`G(y)=0`$ for even one solution of $`y^s=a/b\bmod p`$ divides this resultant.

For each fraction let $`P_p(a/b)`$ be the supremum, over $`1\le s\le n`$ and prime-field solutions, of the probability of the event $`G(y)=0,\ G\ne0`$. An empty family gives zero. Sum over primes first for each fixed $`G\ne0`$, taking the union over all $`s`$, then average in $`G`$. The supremum of the probabilities is at most the probability of the union. Thus $`\sum_{X\le p<2X}P_p(a/b)\ll n\ln(n\max(|a|,b))`$. Multiply by $`1/(a^2b^2)`$ and sum over all these fractions. The total is $`O(n\ln n)`$ by absolute convergence. Markov's inequality excludes $`O(X/(n\ln n))`$ primes and gives at every remaining prime, simultaneously for all such rational returns,

```math
 \Pr(G(y)=0)\ \le\ 2^{-n}
       +O\!\left(\frac{a^2b^2 n^2(\ln n)^2}{X}\right).
```

Cauchy–Schwarz bounds the number of ordinary endpoints below by the reciprocal of the collision probability. Since $`X\le p<2X`$ and $`ab`$ is bounded in absolute value at the specified discrepancy, this proves (1). The independent-phase variance $`V_0`$ still allows the small-support regime in the finite-field formulation of Lehmer's conjecture. [Related rational-return estimates](../2026-12-09/uniform-mixing-for-rational-multipliers-of-growing-height.md).
