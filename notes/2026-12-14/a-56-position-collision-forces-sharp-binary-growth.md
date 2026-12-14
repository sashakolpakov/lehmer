# A collision on 56 positions forces sharp binary growth

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Write $Y_t(x)$ for the number of different sums of subsets of $1,x,\ldots,x^{t-1}$ in the additive group of the field. Use the same notation for an algebraic number, with equality in characteristic zero. Let $\lambda=1.176280818\ldots$ be the expanding positive root of $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$.

For every sufficiently large prime and every $x$ of multiplicative order at least $n$, the following implication holds. If two different subsets of $1,x^j,x^{2j},\ldots,x^{55j}$ have the same sum for any one integer $1\le j\le\log p/(28\log a)$, then

```math
                         Y_t(x)\ge 2\lambda^{t-1}\qquad(1\le t\le a).
```

The base is sharp even for $j=1$. In particular a multiplier with $Y_a(x)<2\lambda^{a-1}$ must have **all** $2^{56}$ different sums at **every** stride in the displayed interval. Changing the initial exponent of a progression scales all sums by the same nonzero number.

## Binary sums at bounded stable degree

The stable degree of a nontorsion algebraic unit $\beta$ is the minimum of $[\mathbb Q(\beta^m):\mathbb Q]$ over positive $m$. For every such unit of stable degree at most 55, and every $t\ge1$, we have $Y_t(\beta)\ge 2\lambda^{t-1}$. Ordinary degree is unbounded in this assertion.

Write $H(\beta)=\log M(\beta)$ for the logarithmic Mahler measure of the monic minimal polynomial, and $s(\beta)=\inf_{t\ge1}t^{-1}\log Y_t(\beta)$. Concatenating words shows that this infimum equals the limit as $t\to\infty$. The finite Gram bound gives $t^{-1}\log Y_t(\beta)\ge g(H(\beta))$ at every width, where

```math
 g(H)=\psi(\sqrt{1-e^{-2H}}),\qquad
 \psi(v)=\tfrac12((1+v)\log(1+v)+(1-v)\log(1-v)).
```

The function $g$ is increasing. At $T=961/800$ rational estimates give $g(\log T)>203/1250>\log(11763/10000)>\log\lambda$. For the first inequality take the first four positive terms of $\sum_{i\ge1}(1-T^{-2})^i/((2i)(2i-1))$. For the second take the first four terms of the exponential series at $203/1250$. This deals with every $M(\beta)\ge T$ in any degree. [Finite binary Gram bound](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Exact rational checks](verify_stable_degree_binary_cutoff.py)

For $M(\beta)<T$, choose $m$ killing every root-of-unity quotient of two conjugates of $\beta$. Put $E=\mathbb Q(\beta)$, $K=\mathbb Q(\beta^m)$ and $e=[E:K]$. The embeddings giving one value of $\beta^m$ are exactly one class of conjugates modulo roots of unity. In particular $[K:\mathbb Q]$ equals the stable degree. The norm $\gamma=N_{E/K}\beta$ is a root of unity times $\beta^e$. Each conjugate of $\gamma$ is the product of a full class of $e$ conjugates of equal modulus. Products from different classes have nontorsion quotient. It follows that $\mathbb Q(\gamma^h)=K$ for every $h\ge1$ and that $M(\gamma)=M(\beta)$. The minimal polynomial of $\gamma$ has exponent gcd one, since invariance under a nontrivial rotation of the roots would give a torsion quotient.

Through ordinary degree 55, a nontorsion unit of measure less than $T$ whose powers all generate its field has, up to changing the sign of the root, just three possible minimal polynomials. The published enumeration is complete below 1.3 through degree 44 and gives the minima for each even degree through 54 for irreducibles of exponent gcd one. Smyth's lower bound covers nonreciprocal polynomials, and an irreducible reciprocal of odd degree has degree one. The integer comparisons are reproducible from the two checksum-pinned tables. Of the 944 normalized rows through degree 44, 941 have measure strictly above $T$. Each of the five higher even-degree minima exceeds $T$ as well. For the three surviving polynomials, signs of their trace polynomials bracket all conjugate pairs and prove there is one exterior real root. [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169) · [Pinned catalogue](https://github.com/mossinghoff/Mahler-Measure-Database/tree/598fbc5ba96de6094a67e9a928a6f48f4055e02c) · [Verifier](verify_stable_degree_binary_cutoff.py)

| Degree | Coefficients from constant through middle (normalized sign) | Measure, approximately |
| --- | --- | --- |
| 10 | 1, 1, 0, −1, −1, −1 | 1.176280818 |
| 14 | 1, 0, 0, 1, −1, 0, 0, −1 | 1.200026524 |
| 18 | 1, 1, 1, 1, 0, 0, −1, −1, −1, −1 | 1.188368148 |

The same catalogue shows that **every** nontorsion unit of ordinary degree at most 55 has measure at least $\lambda$. Indeed, removing a maximal substitution $B(X^h)$ from its minimal polynomial gives an irreducible polynomial of exponent gcd one, preserves measure, and can only lower degree.

Choose an embedding and sign so that $\gamma$ gives the expanding positive Salem number $u$ from the table. This $u$ is the primitive generator of its line in its real field. Otherwise $u=v^b$ for a positive unit $v$ in that field and $b\ge2$. Every power of $u$ generates the field, so $v$ also generates it and $M(v)=M(u)^{1/b}\le\sqrt{T}<\lambda$, a contradiction. For the exact lower comparison, the degree-ten polynomial $L$ has $6^{10}L(7/6)=-13481789$, so its sole positive exterior root exceeds $7/6>\sqrt T$. Since $\gamma$ is a torsion multiple of $\beta^e$, up to conjugating, $\beta$ belongs to the same rational multiplicative line as $u$. The exact Salem line theorem gives $s(\beta)\ge\log u$ whenever $u\le\sqrt2$, and all three entries satisfy this condition. This and the large-measure estimate give $s(\beta)\ge\log\lambda$. The shared-position inequality $Y_{i+j-1}\le Y_iY_j/2$ gives $Y_{k(t-1)+1}\le 2(Y_t/2)^k$. Taking logarithms and letting $k$ tend to infinity gives $Y_t\ge 2\exp((t-1)s(\beta))$ for $t>1$. The case $t=1$ is equality. The upper rate $s(\lambda)\le\log\lambda$ follows by boxing the conjugates of a binary sum, so equality is attained. [Shared-position inequality](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md) · [Exact Salem line theorem and boxing bound](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md) · [Hare and Sidorov's interior estimate used in that theorem](https://arxiv.org/abs/1506.08714)

## Transfer from a progression of powers in the prime field

If the original $a$ positions already give $2^a$ distinct sums, every prefix is injective. Otherwise trim a nonzero colliding signed difference there, removing powers of $X$ and choosing positive leading coefficient. An irreducible monic factor $P$ vanishes at $x$ modulo $p$. It has constant term $\pm1$, degree $d<a$ and $M(P)\le\sqrt a$ by Jensen's inequality and Parseval. Its root $\beta$ is nontorsion. Indeed a cyclotomic factor of degree $d$ has conductor at most $2d^2<n$ for all sufficiently large primes and all its residue roots have order at most that conductor. Evaluation of $\mathbb Z[\beta]$ at $x$ gives a reduction modulo $p$. Every nonzero signed difference $V$ of width at most $a$ with $V(\beta)\ne0$ has nonzero resultant with $P$ of magnitude at most $a^d M(P)^{a-1}<p$. Thus each original prefix has $Y_t(x)=Y_t(\beta)$. [Natural-width lifting with exact equality partitions](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

Let $W$ be the nonzero signed polynomial of degree at most 55 from the progression collision. If $W(\beta^j)\ne0$, its absolute norm is a positive integer divisible by $p$, since $W(x^j)=0$. At the archimedean places its logarithm is bounded above by

```math
 d\log 56 + 55j\log M(P)
 \le a\log 56 + \tfrac{55}{56}\log p < \log p
```

for all sufficiently large $p$, using $a=O(\log\log p)$. Hence $W(\beta^j)=0$, so $[\mathbb Q(\beta^j):\mathbb Q]\le55$. The stable-degree theorem applies to the original $\beta$.

For sharpness take primes splitting completely in the fixed splitting field of the degree-ten polynomial. They have positive density. In a dyad $(X,2X]$, primes with a root of order below $\lceil\log_2(2X)\rceil$ divide the product of the nonzero norms of $\lambda^i-1$ up to that index. Its logarithm is $O((\log X)^2)$, so this costs $O(\log X)$ primes. At every remaining sufficiently large splitting prime the signed polynomial gives a stride-one collision. The reduction has at most $Y_a(\lambda)\le(5a)^{10}\lambda^{a-1}$ distinct sums by the conjugate-box estimate, and $a$ tends to infinity. Every larger base therefore fails. [Prime-field sharpness for fixed units](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)
