# Which root indices of one fixed unit can lose exponentially many adjacent endpoint pairs?

Let $`S_w(y)`$ be the set of ordinary binary sums of $`1,y,\ldots,y^{w-1}`$ at a nonzero mark modulo a prime $`p`$. Put $`K_w=|S_w(y)|`$ and $`n=\lfloor\log_2p\rfloor`$. Fix a nontorsion algebraic unit $`\beta`$ and an integer $`C\ge2`$. On a relative-density-one set of primes, the following statements hold for **all** marks such that $`y^s`$ is a root of the minimal polynomial of $`\beta`$ modulo $`p`$ for some $`1\le s\le n^C`$.

There is a finite set $`\Gamma_\beta`$ of algebraic units depending only on $`\beta`$. For each such $`p,y,s`$ there exist $`\gamma\in\Gamma_\beta`$ and $`t\mid s`$ with $`s/t=O_\beta(1)`$ such that, simultaneously at every $`0\le w\le Cn`$,

```math
 \ln K_w
  =\min\!\left\{(t-r)\ln A_j(\gamma)+r\ln A_{j+1}(\gamma),\,\ln p\right\}
       +O_{\beta,C}(\ln n),\qquad w=jt+r,\quad 0\le r\lt t .               \tag{1}
```

Here $`A_j(\gamma)=|S_j(\gamma)|`$ counts native binary endpoints, and $`A_0=1`$. The index can be composite, and the power map modulo $`p`$ can have a kernel. In particular, whenever $`s=o(n)`$ and $`K_n\le p^{1/2-\epsilon}`$ for fixed $`\epsilon>0`$,

```math
                   \ln(K_n^2/K_{2n})=o(n).                                \tag{2}
```

If $`s/n\to\infty`$, the full original support has size $`p^{1-o(1)}`$. Thus the fixed-unit construction can exhibit a positive normalized adjacent loss in a band strictly below the square-root threshold only at indices comparable to $`n`$. At these intermediate indices (1) gives the whole limiting profile, including the effect of saturation at the modulus. The near-product question for unrestricted multipliers in a fixed low band remains open. [The adjacent-block criterion and construction](how-many-ordinary-endpoints-survive-in-widely-spaced-copies-of-one-power-list.md)

## Independent exponent classes for every root index

Put $`K=\mathbb Q(\beta)`$, $`F=K(\mu_\infty)`$ and let $`h`$ denote the absolute logarithmic Weil height. The extension $`F/K`$ is abelian. Amoroso and Zannier give a constant $`c_K>0`$ with $`h(\theta)\ge c_K`$ for all nontorsion $`\theta\in F^\times`$. In particular

```math
 \Gamma_\beta=\{\gamma\in F:\ \gamma^k=\beta\ \text{for some }k\ge1\}
```

is finite, since $`k\le h(\beta)/c_K`$. [Amoroso and Zannier, A uniform relative Dobrowolski's lower bound over abelian extensions](https://academic.oup.com/blms/article-abstract/42/3/489/336314)

Fix any algebraic root $`\alpha^s=\beta`$. The extension $`F(\alpha)/F`$ is Galois because it contains all roots of $`X^s-\beta`$. The map sending an automorphism to $`\sigma(\alpha)/\alpha`$ embeds its group into $`\mu_s`$. Put $`t=[F(\alpha):F]`$. Then $`t\mid s`$ and $`\alpha^t=\gamma\in F`$, with $`\gamma^{s/t}=\beta`$. The polynomial $`X^t-\gamma`$ is the minimal polynomial of $`\alpha`$ over $`F`$ by its degree. It remains irreducible over the subfield $`\mathbb Q(\gamma)`$. In particular $`1,\alpha,\ldots,\alpha^{t-1}`$ are linearly independent over that subfield. Each residue class of exponents modulo $`t`$ contributes independently to native binary sums over $`\mathbb Q`$. For $`w=jt+r`$, precisely $`r`$ classes contain $`j+1`$ sites and the others contain $`j`$. This proves the native product formula in (1).

## Simultaneous comparison with the actual modulus

For each $`s\le n^C`$ take all distinct monic irreducible factors $`P`$ of $`P_\beta(X^s)`$, where $`P_\beta`$ is the fixed minimal polynomial. For each $`P`$ we can choose a root $`\alpha`$ with $`\alpha^s=\beta`$ by conjugation. Every eligible $`y`$ is the reduction of a root of at least one such $`P`$, since the product of the factors vanishes at $`y`$. Here and below reduction means the evaluation map from $`\mathbb Z[\alpha]`$ to $`\mathbb F_p`$. We have $`\deg P\le s\deg P_\beta`$ and $`M(P)\le M(\beta)`$ by multiplicativity of Mahler measure and $`M(P_\beta(X^s))=M(P_\beta)`$.

At each width $`1\le w\le Cn`$ fix one binary representative for every native endpoint of $`P`$. Sample two distinct or equal endpoints independently and uniformly. Charge a dyadic prime $`p`$ when their difference is nonzero and its norm is divisible by $`p`$. Any nonzero difference has log absolute norm at most $`(\deg P)\ln w+(w-1)\ln M(P)`$. Consequently the sum of the charge probabilities over primes of the dyad is $`O_{\beta,C}(n^{C-1}\ln n)`$ for each candidate and width. There are at most $`O_\beta(n^{2C})`$ candidates counted with their indices and $`O_C(n)`$ widths. Discard primes on which the sum of all charges exceeds $`n^{3C+6}/2^n`$. This discards $`O_{\beta,C}(2^n\ln n/n^6)`$ primes. These dyadic bounds give relative density zero even through arbitrary cutoffs.

At any remaining reducing prime, two different native endpoints that become equal at even one of its roots contribute to the charge. If the full native support has $`N`$ elements, the collision probability of the reduced sampled endpoint is therefore at most $`1/N+n^{3C+6}/2^n`$. Its support is $`S_w(y)`$. Cauchy–Schwarz and the trivial upper bound $`K_w\le\min(N,p)`$ give $`\ln K_w=\min(\ln N,\ln p)+O_C(\ln n)`$. The width-zero case is exact. A single chosen factor works for all widths, proving (1).

## Sublinear and intermediate indices

Write $`b_\gamma=\lim_{m\to\infty}m^{-1}\ln A_m(\gamma)`$, which exists by subadditivity. There is the sharper fixed-source estimate

```math
            m b_\gamma\le\ln A_m(\gamma)
                      \le m b_\gamma+O_\gamma(\ln(1+m)) \qquad(m\ge1).
```

For its proof split a native word of length $`2m`$ into two equal halves. Fix one pair of half-endpoints at a given total. Every other such pair gives a different carry, equal to the difference of the right endpoints and also to $`\gamma^{-m}`$ times the opposite difference on the left. It is an algebraic integer because $`\gamma`$ is a unit. Use the first expression at the conjugates of modulus at most one and the second at the others. Every conjugate of the carry has modulus at most $`m`$. Distinct carries differ by a nonzero algebraic integer of absolute norm at least one. In the real embedding space, boxes of side $`1/2`$ each contain at most one carry, since otherwise every real and complex conjugate of their difference would have modulus less than one. There are at most $`(C_1(1+m))^{\deg\gamma}`$ such boxes. This bounds $`2\ln A_m-\ln A_{2m}`$ from above by $`(\deg\gamma)\ln(C_1(1+m))`$. The inequality summed over dyadic widths with weights $`2^{-j-1}`$ gives the stated rate estimate.

Since $`\Gamma_\beta`$ is finite, (1) now yields, for $`w=n,2n`$ and $`s\le n`$,

```math
 \ln K_w=\min(wb_\gamma,\ln p)
                  +O_{\beta,C}(s\ln(1+n/s)+\ln n).
```

Indeed $`t\asymp_\beta s`$. If $`s=o(n)`$, this error is $`o(n)`$. As $`b_\gamma\le\ln2`$ and $`\ln p/n\to\ln2`$, the normalized adjacent loss is $`[2b_\gamma-\ln2]_++o(1)`$, uniformly along such sequences. The bound $`K_n\le p^{1/2-\epsilon}`$ then forces (2). At the other extreme $`s/n\to\infty`$ implies $`t>2n`$ eventually, and the native list is linearly independent at both widths. Formula (1) gives the asserted saturation.

There is an exact description of which limiting pairs $`(n^{-1}\ln K_n,n^{-1}\ln K_{2n})`$ occur on the retained primes. For $`\gamma\in\Gamma_\beta`$ let $`f_\gamma`$ be the piecewise linear interpolation of $`j\mapsto\ln A_j(\gamma)`$ on the nonnegative real axis. For $`0<\rho<\infty`$ and $`\lambda=1,2`$ put

```math
 B_\gamma(\lambda,\rho)
    =\min\{\rho f_\gamma(\lambda/\rho),\ln2\}.
```

Extend to $`\rho=0`$ by $`\min(\lambda b_\gamma,\ln2)`$, and to $`\rho=\infty`$ by $`\ln2`$ at both widths. Take all pairs $`(B_\gamma(1,\rho),B_\gamma(2,\rho))`$. They exhaust the limits, since along a subsequence the chosen $`\gamma`$ is constant and $`t/n`$ converges in $`[0,\infty]`$. These curves are piecewise linear in $`\rho`$, with possible infinitely many breakpoints accumulating at zero.

Conversely fix one $`\gamma\in\Gamma_\beta`$ and $`k`$ with $`\gamma^k=\beta`$. For a finite positive $`\rho`$ choose the two largest distinct primes $`t`$ below $`\rho n`$ in each sufficiently large dyad. They are both asymptotic to $`\rho n`$ by the prime number theorem. For $`\rho=0`$ or $`\rho=\infty`$ use the two largest primes below $`n^{3/4}`$ or $`n^{3/2}`$, respectively. In all cases $`s=kt\le n^C`$ eventually. For large prime $`t`$ the polynomial $`X^t-\gamma`$ is irreducible over $`\mathbb Q(\gamma)`$. A smaller degree $`v`$ would give a relative norm whose $`t`$th power is $`\gamma^v`$, forcing $`\gamma`$ to be a $`t`$th power in that fixed field because $`\gcd(v,t)=1`$. This is excluded for large $`t`$ by the free part of the unit group. Thus a root $`\alpha`$ has the stated $`t`$ independent exponent classes over $`\gamma`$, sufficient for the native product formula. The prime sieve above applies to its factor among those of $`P_\beta(X^{kt})`$.

Use primes splitting completely in the fixed normal closure of $`\mathbb Q(\gamma)`$, a set of positive relative density by Chebotarev. At all but a relative-density-zero set of these primes every reduction of $`\gamma`$ has order greater than $`p^{1/3}`$. Indeed the product of the norms of $`\gamma^i-1`$ for $`i\le 2^{(n+1)/3}`$ has log absolute value $`O_\gamma(2^{2n/3})`$ by its conjugates. Primes where both candidate indices divide $`p-1`$ cost at most $`O(2^n/(t_1t_2)+1)=o(2^n/n)`$ integers per dyad. Choose a coprime index $`t`$ and the unique modular $`t`$th root of any reduction of $`\gamma`$. It reduces the native root just constructed, by the monic irreducible presentation over $`\mathbb Z[\gamma]`$. Its order remains greater than $`p^{1/3}`$. Equation (1) therefore realizes the specified pair on a set of positive relative lower density, even after intersecting with the uniform density-one set.

## An inverse at a completely unrestricted mark from its first binary repeat

Here no fixed unit or radical is prescribed. Suppose two different binary words first give the same reading at width $`\tau\le n`$. Take any nonzero signed return of that width and any monic irreducible factor $`P`$ of its trimmed polynomial with $`P(y)=0`$ modulo $`p`$, writing $`d=\deg P`$. There is a relative-density-one prime set, simultaneous over all such marks, with

```math
 \frac{K_n^2}{K_{2n}}\le (C_1(1+n))^d + n^7\,3^\tau K_n^2/2^n.            \tag{3}
```

To see this, run the native pair-norm sieve at width $`2n`$ on the at most $`\tau3^\tau`$ factors of signed words of width $`\tau`$. Initial monomials and leading signs are removed. All remaining factors are monic unit polynomials and have measure at most $`\sqrt n`$ by Jensen and Parseval. The norm of a nonzero sampled difference costs $`O(\ln n)`$ prime divisors in the dyad. Sum the charge from level $`\tau`$ with weight $`3^{-\tau}`$, and sum over all $`\tau\le n`$. The total expectation over dyadic primes is $`O(n^2\ln n)`$. Discard primes with charge above $`n^7/2^n`$. For any candidate factor, the modular collision probability of the uniformly sampled native width-$`2n`$ endpoints is then at most its native reciprocal support plus $`n^7 3^\tau/2^n`$. The native carry bound above gives native width-$`2n`$ support at least $`K_n^2/(C_1(1+n))^d`$. This proves (3).

In particular the unrestricted near-product conclusion holds when $`\tau=o(n/\ln n)`$ and $`K_n\le p^{1/2-\epsilon}`$. If $`\ln(K_n^2/K_{2n})\ge\eta n`$ for some fixed $`\eta>0`$ in that range of $`K_n`$, then $`\tau\ge(\eta-o(1))n/\ln n`$. Indeed when $`\tau=o(n)`$ the second term of (3) tends to zero exponentially, and otherwise indices below that proposed lower bound are impossible on any subsequence. At $`\tau=o(n)`$ the same lower bound holds for the degree of every marked factor of the first return.

## What exponential adjacent loss forces on every arithmetic progression in the word

There is an absolute constant $`B`$ and a relative-density-one set of primes with the following simultaneous property. Consider any mark of order greater than $`p^{1/3}`$. For each $`1\le s\le n`$ let $`\tau_s`$ be the first width with a binary collision at $`y^s`$. Whenever $`\tau_s\le n`$, take a signed return at this width and any monic irreducible factor $`P`$ of its trimmed polynomial with $`P(y^s)=0`$ modulo $`p`$. Then

```math
 \frac{K_n^2}{K_{2n}}\le
     \exp\!\left(Bs(\deg P)\ln(2+n/s)\right)
                 +\frac{n^{10}3^{\tau_s}K_n^2}{2^n}.                      \tag{4}
```

In particular suppose $`K_n\le p^{1/2-\epsilon}`$ and $`\ln(K_n^2/K_{2n})\ge\eta n`$ for fixed $`\epsilon,\eta>0`$. There is $`c_{\epsilon,\eta}>0`$ such that every arithmetic sublist of $`0,\ldots,n-1`$ of step $`s`$ and at most

```math
                         c_{\epsilon,\eta}\frac{n}{s\ln(2+n/s)}           \tag{5}
```

sites gives entirely distinct ordinary binary sums. All starting positions and strides are covered by the same assertion at the given mark. Indeed translating the exponent list scales its readings. If $`\tau_s`$ were at most (5), then $`\deg P<\tau_s`$ would bound the first term of (4) by $`\exp(Bc_{\epsilon,\eta}n)`$. The second would be exponentially small on choosing $`c_{\epsilon,\eta}`$ small relative to $`\epsilon`$. This contradicts the measured loss for sufficiently large $`n`$.

For the height step in (4), let $`d=\deg P`$ and take a root $`\beta`$. At these marks $`\beta`$ is nontorsion. Indeed $`\mathop{\mathrm{ord}}(y^s)>p^{1/3}/n>2n^2`$ eventually, while the index of a cyclotomic polynomial of degree at most $`n`$ is at most $`2n^2`$. Also $`h(\beta)\le\ln2`$ since every root of the signed return has modulus at most two by leading-term dominance. For each $`\alpha^s=\beta`$ apply the cyclotomic Galois argument above, writing $`t=[F(\alpha):F]`$ and $`\gamma=\alpha^t\in F=\mathbb Q(\beta,\mu_\infty)`$. This time the parent and its field can vary. Proposition 5.2 of Amoroso and Zannier supplies the degree-uniform bound

```math
 h(\gamma)\ge c\frac{(\ln\ln(5d))^3}{d(\ln(2d))^4}.
```

The element lies in some finite cyclotomic extension of $`\mathbb Q(\beta)`$ as required there. Consequently $`k=s/t=h(\beta)/h(\gamma)\le C_2d(\ln(2d))^4`$ with an absolute constant, and $`\deg\gamma\le kd`$ since $`\gamma^k=\beta`$. [Amoroso and Zannier, Proposition 5.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=13)

The native adjacent blocks split into $`t`$ independent lanes over $`\gamma`$. In each lane each half contains at most $`\lceil n/t\rceil`$ consecutive sites, and the two halves join without a gap. The carry-packing proof applies also when the two lengths differ: the same norm argument bounds every fiber by $`(C_3(1+n/t))^{\deg\gamma}`$. The logarithm of the native adjacent loss is therefore bounded by $`sd\ln(C_3(1+nk/s))`$. If $`sd\le n`$ then $`d\le n/s`$, and the polynomial upper bound on $`k`$ makes this at most $`Bsd\ln(2+n/s)`$ for absolute $`B`$. If $`sd>n`$ the trivial bound $`K_n^2/K_{2n}\le2^n`$ already proves (4).

It remains to transfer the native inequality to all eligible marks. For each nonzero signed polynomial $`G`$ of width $`\tau\le n`$, trim its initial zeros and normalize the leading sign. At each $`s\le n`$, use all irreducible factors of $`G(T^s)`$ as candidates $`Q`$. Their degrees are at most $`n^2`$ and their measures are at most $`M(G(T^s))=M(G)\le\sqrt n`$. Sample two uniform native endpoints of width $`2n`$ independently at each factor, and charge the dyadic prime divisors of their nonzero difference norm. For each pair there are $`O(n\ln n)`$ such primes. Weight the sum at each width $`\tau`$ by $`3^{-\tau}`$. With at most $`3^\tau`$ polynomials at that width, at most $`n^2`$ factors per substitution and at most $`n^2`$ pairs $`(\tau,s)`$, the total over all primes in the dyad is $`O(n^5\ln n)`$. Discard primes at which the combined charge exceeds $`n^{10}/2^n`$, losing $`O(2^n\ln n/n^5)`$ primes. For a retained prime and a chosen marked parent $`P`$, at least one factor $`Q`$ of $`P(T^s)`$ reduces to zero at $`y`$. Its roots can be chosen with $`\alpha^s=\beta`$. The modular reciprocal support at width $`2n`$ is at most the reciprocal native support at $`Q`$ plus $`n^{10}3^{\tau_s}/2^n`$ by the normalized pair charge. The native one-block support dominates $`K_n`$. The preceding native carry estimate now gives (4).

## Wide digits on the original short intervals

There is another relative-density-one prime set on which (5) holds with a growing digit alphabet on each progression. For each $`1\le s\le n`$ set

```math
 U_s=\min\{s\ln(2+n/s),\,n/s\},\qquad B_s=\lfloor e^{U_s}\rfloor .
```

Under the same hypotheses $`K_n\le p^{1/2-\epsilon}`$ and $`\ln(K_n^2/K_{2n})\ge\eta n`$, choose $`c=c_{\epsilon,\eta}>0`$ sufficiently small. Then, simultaneously for every original arithmetic interval of step $`s`$ and length $`m\le c n/[s\ln(2+n/s)]`$, *every* digit vector in $`\{0,\ldots,B_s\}^m`$ has a different value modulo $`p`$. In particular on each interval of $`\lfloor c n/\ln(2+n)\rfloor`$ consecutive sites, there are at least $`(n+1)^{\lfloor c n/\ln(2+n)\rfloor}`$ distinct sums with digits from zero to $`n`$. This is $`\exp((c-o(1))n)`$ distinct sums.

More generally for every $`s\le\sqrt{n/\ln(2+n)}`$ the largest indicated integer length gives at least $`\exp((c-o(1))n)`$ wide-digit sums, uniformly in these strides. In that range $`s^2\ln(2+n/s)\le n`$, so $`U_s=s\ln(2+n/s)`$, $`\ln(B_s+1)\ge U_s`$, and the loss from rounding $`m`$ down is at most $`U_s=o(n)`$. These exponential counts use repeated coefficients. Measuring smaller wide-digit support on even one such progression excludes the stated exponential adjacent loss at that mark.

To prove the claim, run the same dyadic prime sieve for all $`(s,m)`$ with $`1\le s,m\le n`$. Use all nonzero integer polynomials $`G`$ of degree below $`m`$ and coefficient magnitudes at most $`B_s`$, weighting their contributions at that pair by $`(2B_s+1)^{-m}`$. Remove the content and initial monomial, then take all primitive irreducible factors $`Q`$ of $`G(T^s)`$, with positive leading coefficients. Uniformly in $`s`$ we have $`U_s\le\sqrt{n\ln(2+n)}=o(n)`$, from the geometric mean of the two defining bounds. In particular the removed content is prime to $`p`$ for sufficiently large dyads. There are at most $`n^2`$ factors and $`\ln M(Q)\le\ln M(G)\le U_s+\tfrac12\ln m`$ by Parseval and Jensen. For each $`Q`$ independently sample two uniform native endpoints of width $`2n`$. If their difference $`V`$ is nonzero at the native root, the nonzero integer $`\mathrm{Res}(Q,V)`$ has log absolute value at most $`(\deg Q)\ln(2n)+(2n-1)\ln M(Q)`$. This includes the leading-coefficient factor even when $`Q`$ is nonmonic. Hence the total normalized charge is again $`O(n^5\ln n)`$ over dyadic primes. Outside $`O(2^n\ln n/n^5)`$ primes, the modular reciprocal support at width $`2n`$ through each marked $`Q`$ is at most the native reciprocal support plus $`n^{10}(2B_s+1)^m/2^n`$.

Now suppose $`G(y^s)=0`$ is a nonzero relation at a passing mark in the stated range. Choose a primitive irreducible factor $`P`$ with $`P(y^s)=0`$ modulo $`p`$ and then a factor $`Q`$ of $`P(T^s)`$ with $`Q(y)=0`$. Let $`\alpha`$ be a root of $`Q`$ and $`\beta=\alpha^s`$. If $`\beta`$ is not an algebraic unit, neither is $`\alpha`$. All $`2^{2n}`$ native binary words then have distinct endpoints, because any returning nonzero signed polynomial after trimming would be monic up to sign with unit constant term. If $`\beta`$ is a unit, the order cutoff again excludes torsion. All its conjugates have modulus at most $`1+B_s`$ by the usual root bound on the original integer polynomial, so $`h(\beta)\le\ln(1+B_s)\le 2n/s`$. Write $`d=\deg P<m`$. Since $`sd\le n`$ in the claimed range, Proposition 5.2 from the preceding section gives

```math
 k=s/t\le C_4 d(\ln(2d))^4\,n/s\le C_5(2+n/s)^5 .
```

The native carry argument therefore bounds the native adjacent loss by $`B' s d\ln(2+n/s)`$ for an absolute constant $`B'`$. In both cases the modular ratio obeys

```math
 \frac{K_n^2}{K_{2n}}\le \exp(B'sm\ln(2+n/s))
                       + n^{10}(2B_s+1)^m K_n^2/2^n .
```

For the nonunit case the native contribution is at most one by $`K_n\le2^n`$. The first term on the right is at most $`e^{B'c n}`$. Since $`U_s\ge1`$, $`\ln(2B_s+1)\le (1+\ln3)s\ln(2+n/s)`$. With $`K_n\le p^{1/2-\epsilon}`$, the second term is exponentially small on taking $`c`$ sufficiently small in terms of $`\epsilon`$. Taking $`B'c<\eta/2`$ gives the contradiction for large enough $`n`$.

## The size of the proper cube in terms of the observed loss

At stride one the leading constant can be recovered and the order and low-band hypotheses can both be dropped. On the same retained primes, for every nonzero mark define

```math
 E_n=\ln\frac{\min(K_n^2,p)}{K_{2n}}\ge0 .
```

There is an absolute constant $`C_6>1`$ such that, if any window of $`m\le n`$ consecutive positions has a collision with digits from zero to $`n`$, then

```math
                  E_n\le m\ln(C_6(n+2))+10\ln n+\ln3.                  \tag{6}
```

Consequently every consecutive interval of the following many positions gives a proper arithmetic progression of rank $`m_0`$ with side length $`n+1`$ in each direction:

```math
 m_0=\max\!\left(0,\left\lfloor
       \frac{E_n-11\ln(n+2)}{\ln(C_6(n+2))}\right\rfloor\right).
```

In particular the logarithm of the cardinality of the progression is at least $`E_n-O(E_n/\ln n+\ln n)`$. If the observed loss after correction for saturation is $`\eta n+o(n)`$, the interval of $`(\eta+o(1))n/\ln n`$ sites realizes at least $`\exp((\eta-o(1))n)`$ wide-digit sums.

For the proof, the sieve at $`s=1`$ above includes the alphabet $`0,\ldots,n`$, with $`B_1=n+2`$ for large $`n`$. The resulting trimmed relation has a marked irreducible factor of degree below $`m`$. If its root is a unit, the direct carry packing at that root gives native loss at most $`(C_1(1+n))^m`$ and also covers roots of unity. Every nonunit has native loss one. Multiply the resulting modular ratio bound by $`\min(K_n^2,p)/K_n^2`$. As $`p<2^{n+1}`$, this yields

```math
 e^{E_n}\le (C_1(1+n))^m+2n^{10}(2n+5)^m .
```

Taking $`C_6`$ larger than $`C_1+3`$ proves (6). Translating a consecutive interval scales every reading by the same nonzero factor. The definition of $`m_0`$ strictly excludes a collision by (6) at positive widths for large $`n`$, and the cardinality claim follows from $`m_0\ln(n+1)`$.

## The collision threshold in the fixed-unit families

There is a relative-density-one set of primes with the following stronger conclusion on the fixed-unit marks from (1). Put $`A=3C+6`$. Suppose $`y`$ is a root of a factor $`Q`$ among those of $`P_\beta(T^s)`$, with $`s\le n^C`$. For all integer digit bounds $`D\ge1`$ and all $`1\le m\le\min(n,\deg Q)`$ satisfying

```math
                     m\ln(2D+1)\le n\ln2-A\ln n,                        \tag{7}
```

every interval of $`m`$ consecutive powers has distinct sums with digits from zero to $`D`$. Indeed for each $`m`$ it is enough to consider the largest permitted $`D`$, if any. There are at most $`2^n/n^A`$ integer words with signed digits of magnitude at most this $`D`$. Each nonzero such polynomial $`G`$ has degree below $`\deg Q`$, so its resultant with $`Q`$ is nonzero. The log absolute resultant is at most $`(\deg Q)\ln(mD)+(m-1)\ln M(\beta)=O_{\beta,C}(n^{C+1})`$. In particular it can cost at most $`O_{\beta,C}(n^C)`$ dyadic primes. Union over the $`O_\beta(n^{2C})`$ candidates and $`n`$ possible widths costs $`O_{\beta,C}(2^n/n^5)`$ primes. At the others no such polynomial has a common modular root with its candidate. This proves (7), including all starting positions by rescaling.

In particular suppose $`s\asymp n`$, and $`D=D_n`$ satisfies $`\ln D\to\infty`$ and $`\ln D=o(n)`$. Since $`\deg Q\ge t\gg_\beta s`$, the widths below are eventually within the native degree. The first width $`m_*\ge1`$ at which two digit vectors give the same sum satisfies

```math
 1+\left\lfloor\frac{n\ln2-A\ln n}{\ln(2D+1)}\right\rfloor
 \le m_*\le
 1+\left\lfloor\frac{\ln p}{\ln(D+1)}\right\rfloor .
```

The upper bound is the pigeonhole principle. Thus $`m_*\sim\ln p/\ln D`$ also on the macroscopic-index examples exhibiting ordinary adjacent loss. For $`D=n`$ the two ends of the displayed bracket differ by $`O(n/(\ln n)^2+1)`$ sites.
