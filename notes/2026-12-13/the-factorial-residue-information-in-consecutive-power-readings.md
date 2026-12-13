# The factorial residue information in consecutive power readings

For a fixed nontorsion algebraic unit $\alpha$ let $E=\mathbb Q(\alpha)$, let $\mathcal O$ be its ring of integers, and put $d=[E:\mathbb Q]$. Read the **same** $n$ independent fair bits $B_i$ at each stride $j$:
```math
                  Y_j=\sum_{i=0}^{n-1} B_i\alpha^{ij}.
```
Given the preceding readings $Y_1,\ldots,Y_{j-1}$, the residue $Z_j=Y_j\bmod j\mathcal O$ is known exactly. Put $d_j=[\mathbb Q(\alpha^j):\mathbb Q]$ and let $\bar d$ be the mean of this periodic degree sequence. With natural logarithms and Shannon entropy $\mathcal H$, there is a finite constant $\kappa(\alpha)\ge0$ such that whenever $T\to\infty$ and $T=o(\sqrt n)$,
```math
 \sum_{j=1}^T\mathcal H(Y_j)-\mathcal H(Y_1,\ldots,Y_T)
 \ \ge\ \sum_{j=1}^T\mathcal H(Z_j)
 \ =\ \bar d\ln(T!)-\kappa(\alpha)T+o_\alpha(T).                         \tag{1}
```
The equality counts the entropy predicted in the modular residues; the inequality permits additional dependence among the full readings. If no two distinct conjugates have a quotient that is a root of unity, then $\bar d=d$. In particular this holds for any Salem number: its positive expanding conjugate is the unique conjugate at its modulus, so the fiber over its $`j`$th power under the embedding restriction map has size one for every $j$.

## Exact prediction and the finite-width error

Apply Newton's identities to the multiset $`\{\alpha^i:B_i=1\}`$. Its first $j-1$ elementary symmetric functions are determined by its first $j-1$ power sums over $E$ and belong to $\mathcal O$. The identity for the next power sum determines it modulo $j\mathcal O$, including when the multiset has fewer than $j$ members. At a prime divisor $\ell$ of $j$ one can also see the prediction from just the one preceding stride $j/\ell$ by $Y_j\equiv Y_{j/\ell}^\ell\bmod\ell\mathcal O$. Data processing and the entropy chain rule give the inequality in (1); $Z_1$ is constant.

Let $G_j$ be the image of the additive group $\mathbb Z[\alpha^j]$ in $\mathcal O/j\mathcal O$. If $n\ge d_j$, then
```math
 0\le\ln |G_j|-\mathcal H(Z_j)\le
 d_j\ln\!\left(1+Cj/\sqrt{\lfloor n/d_j\rfloor}\right)                  \tag{2}
```
for an absolute $C$. Put $\gamma=\alpha^j$. The powers $1,\ldots,\gamma^{d_j-1}$, starting with exponent zero, span this group, and multiplication by $\gamma$ permutes it since $\gamma$ is a unit with unit constant term in its minimal polynomial. For a character $\chi$ of $G_j$ write $\chi(\gamma^i)=\exp(2\pi i u_i(\chi)/j)$. Its squared Fourier coefficient for $Z_j$ is the product of $\cos^2(\pi u_i(\chi)/j)$ over all $n$ sites.

Keep $k=\lfloor n/d_j\rfloor$ successive complete blocks of $d_j$ factors and bound the remaining factors by one. Hölder's inequality for the sum over $\chi$ bounds it by the product of the $k$ block norms with exponent $k$. These norms agree by the character permutation induced by $\gamma^{d_j}$. The evaluation vector $(u_i)_{0\le i<d_j}$ determines the character, so their product is bounded by
```math
          \left(\sum_{u=0}^{j-1}|\cos(\pi u/j)|^{2k}\right)^{d_j}
                         \le (1+Cj/\sqrt{k})^{d_j}.
```
The last estimate follows by bounding the nonzero terms by a Gaussian in the distance to $j\mathbb Z$ and comparing the resulting decreasing series with its integral. Parseval now bounds the collision probability by this expression divided by $|G_j|$. Shannon entropy is at least minus its logarithm, proving (2). At fixed $d$ and $T=o(\sqrt n)$ the total difference in (2) is $o(T)$.

## The size of the predictable residue group

Write $\alpha_1,\ldots,\alpha_d$ for the conjugates in a splitting field. Let $g$ be the least common multiple of the finite orders among their pairwise quotients, with $g=1$ if there are none. The number $d_j$ counts the distinct values of $\alpha_i^j$, so it depends only on $\gcd(j,g)$. Consequently
```math
                 \sum_{j\le T}d_j\ln j=\bar d\ln(T!)+O_\alpha(\ln(2T))
```
by summation by parts. Since $\mathbb Z[\alpha^j]$ has rank $d_j$, its image $G_j$ has size at most $j^{d_j}$. Denote the difference of these logarithms by $\Delta_j$. We show the bounded mean $\sum_{j\le T}\Delta_j/T\to\kappa(\alpha)$.

Use the Chinese remainder theorem to separate the prime powers $\ell^b\parallel j$. The local image is $G_{j,\ell^b}=\mathbb Z[\alpha^j]\bmod\ell^b\mathcal O$. Images can be chosen independently by multiplying the representing polynomials by integer Chinese-remainder idempotents and adding. The local loss is $b d_j\ln\ell-\ln |G_{j,\ell^b}|\ge0$. For each fixed $\ell,b$ its contribution, set to zero outside $\ell^b\parallel j$, is periodic in $j$: the residue of $\alpha^j$ is periodic because $\alpha$ is a unit, the degree $d_j$ is periodic, and the exact divisibility condition is periodic. The terms with $b\ge2$ have summable upper bounds on their means, since
```math
                    \sum_{\ell}\sum_{b\ge2}d b\ln\ell/\ell^b<\infty.
```

For large $\ell$ unramified in the splitting field and coprime to $g$, fix a prime ideal above $\ell$. The rank of the image modulo $\ell$ equals the number of distinct reduced conjugates of $\alpha^j$. Indeed, after extending scalars to $\overline{\mathbb F}_\ell$ the unramified algebra $\mathcal O/\ell\mathcal O$ becomes a product of $d$ copies of the field; the subalgebra generated by a single vector has dimension its number of distinct coordinates by the Vandermonde matrix. Torsion quotients of the conjugates retain their exact order under this reduction. Thus loss at $b=1$ requires a nontorsion quotient $u=\alpha_i/\alpha_k$ whose reduction has order $r_\ell(u)$ dividing $j$. Since $r_\ell(u)$ is coprime to $\ell$, when $\ell\mid j$ it must divide $j/\ell$. For that pair at most $T/(\ell r_\ell(u))$ indices up to $T$ can contribute. The full defect in rank is bounded by $d$.

For each fixed nontorsion quotient the series
```math
                      \sum_\ell\frac{\ln\ell}{\ell r_\ell(u)}
```
converges. In a dyad $X<\ell\le2X$, the primes with $r_\ell(u)\le X^{1/3}$ divide the nonzero integer $\prod_{k\le X^{1/3}}|N(u^k-1)|$, using the norm from the splitting field. Its logarithm is $O_u(X^{2/3})$ since $u$ is an algebraic unit. These primes contribute $O_u(X^{-1/3})$ even when the order in the denominator is replaced by one. The remaining primes contribute $O(X^{-1/3}\ln X)$ by summing over all integers in the dyad. The resulting geometric series converges. This supplies a summable upper bound on the mean loss from all large primes at $b=1$. The finitely many excluded primes contribute periodic terms at $b=1$. Taking means of the finite partial sums and using these uniform tail bounds proves existence and finiteness of $\kappa(\alpha)$. This proves (1).

At the golden ratio $\varphi$ there is a direct count. Write $F_0=0,F_1=1$ for the start of the Fibonacci sequence. The identity $\varphi^j=F_j\varphi+F_{j-1}$ gives $\mathbb Z[\varphi^j]=\mathbb Z+F_j\mathbb Z\varphi$ inside $\mathcal O=\mathbb Z[\varphi]$. Hence $|G_j|=j^2/\gcd(j,F_j)$ exactly. In this example the correction $\kappa(\varphi)$ is the limiting mean of $\ln\gcd(j,F_j)$.

## Scale and transfer to prime cycles

Write $H=\ln M(\alpha)>0$. The individual logarithmic Mahler measures sum to
```math
             \sum_{j\le T}\ln M(\alpha^j)
                =\frac H d\sum_{j\le T}j d_j
                =\frac{H\bar d}{2d}T^2+O_\alpha(T).
```
Thus the guaranteed factorial contribution in (1), divided by the archimedean volume exponent $n\sum_{j\le T}\ln M(\alpha^j)$, is asymptotic to $2d\ln T/(nHT)$ in the stated fixed-source limits. It is subleading there. Competition at varying sources would require $nHT$ of order at most $d\ln T$ in the regime where the mean-degree asymptotic still applies. Neither the error in the arithmetic mean nor its constant is asserted to be uniform across fields. In particular (1) cannot exclude small-measure units simply by comparing the quadratic-in-$`T`$ archimedean exponent with the residue dependence. [Triangular growth at low strides](../2026-12-09/when-the-first-power-readings-attain-the-triangular-growth-rate.md) · [Joint readings of slow multipliers](the-prime-distribution-of-two-slow-powers-at-unequal-strides.md)

For a prime $p$ with a scalar reduction $x$ of $\alpha$, compare these native variables with the finite-group readings $\sum_{i<n}B_i x^{ij}$ in $C_p$. Every individual equality partition, and hence their joint partition on the common input words, is preserved whenever
```math
                          n^d \exp((n-1)TH)\lt p .
```
A nonzero difference at stride $j$ has integral norm of absolute value at most $n^d e^{(n-1)jH}$ in $E$. If the same difference vanished modulo $p$, this norm would be divisible by $p$. One may therefore recover the native reading uniquely on its finite support from each scalar output, and its predicted residue is a function of the preceding scalar outputs. For example, on the short prefix $n=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and $T=o(\sqrt n)$ with $T\to\infty$, the condition holds at all sufficiently large reducing primes of each fixed source. The factorial lower bound on total correlation holds for these finite cyclic groups. [Short-prefix criterion for the uniform gap](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)
