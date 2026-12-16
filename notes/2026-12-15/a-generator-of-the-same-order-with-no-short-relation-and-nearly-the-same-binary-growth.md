# A generator of the same order with no short relation and nearly the same binary growth

For a prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. For $`x\in\mathbb F_p^\times`$ write $`Y(x)`$ for the number of subset sums of $`1,x,\ldots,x^{n-1}`$ and $`g(x)=n^{-1}\log Y(x)`$. Write $`w=\lfloor n/(\log n)^4\rfloor`$. On a density-one set of primes the following holds simultaneously for every subgroup of order $`r\ge n`$.

Suppose a generator $`x`$ has sufficiently small $`g(x)`$. There is a generator $`y`$ of **that same subgroup at that same prime** such that

~~~math
 \begin{split}
 &F(y)\ne0\pmod p\quad\text{for every nonzero }F\in\mathbb Z[T]
       \text{ with }\deg F\le w,\quad \max_j|[T^j]F|\le n^3,\\
 &g(y)\le g(x)+C e^{-c/g(x)}
                 +O\!\left(\frac{\log\log n}{(\log n)^3}\right).
 \end{split}                                                         \tag{1}
~~~

The constants are absolute. If $`x`$ already meets the first condition one may keep $`y=x`$. In particular, let $`g_r`$ minimize the rate over the generators of order $`r`$, and $`g_r'`$ over those satisfying the first condition. On the retained primes, **whenever $`g_r\to0`$, the restricted minimum exists and $`g_r'/g_r\to1`$**. Thus a uniform positive exponent just for generators with the displayed absence of relations suffices. Every block of $`w+1`$ consecutive powers at such a generator admits *distinct* sums with digits from $`0`$ to $`n^3`$. Translation of the exponents only multiplies every sum by a common nonzero scalar.

There are constructions of large-order radicals of a fixed unit on positive-density prime sets with injective short blocks and sharp wide-alphabet coverage. Here the starting generator and its order can be chosen after the prime is given. The replacement works at every order on one prime set. [Earlier prescribed-source constructions](../2026-12-13/exact-coverage-at-the-counting-threshold-for-growing-digit-alphabets.md)

## Locating a small native factor when a short relation occurs

More generally take prescribed positive integer sequences $`w=w(n), b=b(n)`$ such that

~~~math
                   w\big(\log n+\log(2b+1)\big)=o(n).
~~~

Choose any $`L=L(n)\to\infty`$ slowly enough that the displayed quantity times $`L`$ is still $`o(n)`$. Use $`b`$ as the coefficient bound. Then the additive big-O term in (1) may be taken to be $`O(Lw\log n/n)`$. The example (1) uses $`b=n^3`$ and $`L=\log\log n`$.

For $`g(x)`$ sufficiently small the binary inverse theorem gives a monic irreducible nontorsion unit polynomial $`P`$ vanishing at $`x`$, of degree $`d\le n`$ and log Mahler measure $`H\le g(x)+C e^{-c/g(x)}\le1`$. The number of possible $`P`$ with these degree and measure bounds is $`\exp(O(n/\log n))`$. On a dyad $`X=2^{n-1}<p<2X`$ and for each such $`P`$ consider every nonzero integer polynomial $`F`$ of degree at most $`w`$ and coefficients in $`[-b,b]`$. If $`P`$ does not divide $`F`$, its nonzero integer resultant satisfies

~~~math
          \log|\operatorname{Res}(P,F)|\le d\log((w+1)b)+wH .
~~~

The bound follows by taking the product over the roots of $`P`$. The number of $`F`$ is at most $`(2b+1)^{w+1}=\exp(o(n))`$. Deleting primes dividing any of the nonzero resultants costs $`X^{o(1)}`$ in the dyad. At every remaining slow generator, if any of the short relations occurs then $`P`$ divides it and $`d\le w`$. This reduction is simultaneous for all choices at the given prime. [Inverse estimate, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Raising the degree while keeping the prime and subgroup fixed

For a density-one set of primes there exists a prime $`\ell\le L(n)`$ not dividing $`p-1`$. In fact for each fixed $`B`$, failure for sufficiently large $`n`$ implies $`p\equiv1\bmod\prod_{\ell\le B}\ell`$, where the product is over primes. The relative density of this progression among primes is the reciprocal of its totient, tending to zero as $`B\to\infty`$. This argument applies however slowly $`L(n)`$ grows. [Prime number theorem for a fixed reduced residue class](https://dlmf.nist.gov/27.11)

Choose the least such prime $`\ell`$. Taking an $`\ell`$th root in $`\mathbb F_p^\times`$ is a group automorphism, so it preserves each subgroup and the order of each element. Starting with a short relation and the factor $`P`$ just found, write $`P_0=P`$ and $`x_0=x`$. Having defined $`P_j,x_j`$, take the unique $`x_{j+1}`$ with $`x_{j+1}^\ell=x_j`$. Choose a monic irreducible factor $`P_{j+1}`$ of $`P_j(T^\ell)`$ vanishing at $`x_{j+1}`$ modulo $`p`$. Such a factor exists by the product factorization over the integers. Every root $`\beta`$ of this factor is a nontorsion unit whose $`\ell`$th power is a root of $`P_j`$.

Let $`d_j=\deg P_j`$, $`H_j=\log M(P_j)`$. Since $`\mathbb Q(\beta^\ell)\subseteq\mathbb Q(\beta)`$ and the relative degree is at most $`\ell`$, we have

~~~math
        d_j\le d_{j+1}\le\ell d_j,\qquad
        \frac{H_{j+1}}{d_{j+1}}=\frac{H_j}{\ell d_j},\qquad H_{j+1}\le H_j .
~~~

The middle identity follows by taking log moduli over the embeddings, with equal multiplicity for every embedding of the smaller field. The degrees must eventually exceed $`w`$. Otherwise all polynomials would have degree at most $`w`$ and measure at most $`e`$, a finite set by the elementary coefficient bound $`\|P_j\|_1\le 2^{d_j} e`$. Their normalized positive log measures decrease strictly at each step, contradicting finiteness. This argument works for every choice of factor at each step.

Stop at the first degree $`k>w`$. Write $`Q`$ for this last polynomial and $`y`$ for its marked root modulo $`p`$. Then $`k\le\ell w\le Lw`$ and $`\log M(Q)\le H`$. For every tested nonzero $`F`$, the degree inequality makes the resultant nonzero, and

~~~math
             \log|\operatorname{Res}(Q,F)|\le k\log((w+1)b)+wH
                               =o(n)<\log p .
~~~

It cannot be divisible by $`p`$. This proves simultaneous absence of all the short relations at $`y`$.

There is a formulation of the replacement using only the cyclic group. Repeatedly take the unique $`\ell`$th root and stop at the first generator passing the polynomial test. The preceding argument guarantees success by the first native degree exceeding $`w`$. All earlier degrees are at most $`w`$ and all measures at most $`e^H`$, so the binary bound below holds at this earlier stop as well. At most $`O(\log(2w))`$ successive roots are needed: as long as $`d_j\le w`$, Voutier's lower bound and bounded-degree finiteness give $`H_j\gg1/\log^3(2w)`$, while $`H_j=d_j H/(\ell^j d)\le w/\ell^j`$. This establishes a finite-group operation at each order without needing the native label to select the output. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

## Controlling the original binary count after replacement

For any monic irreducible unit polynomial $`Q`$ of degree $`k\le n`$ and root $`\beta`$, the native binary support on $`n`$ sites is at most

~~~math
                      (C_0 n)^k M(Q)^{n-1}                            \tag{2}
~~~

for an absolute $`C_0`$. To see the uniform constant, use all real embeddings and one complex coordinate from each conjugate pair. The order $`\mathbb Z[\beta]`$ has a fundamental cell spanned by $`1,\ldots,\beta^{k-1}`$. Its volume is $`2^{-s}\sqrt{|\operatorname{disc}Q|}\ge2^{-s}`$ for $`s`$ complex pairs, by the Vandermonde determinant. At a root $`z`$, each binary endpoint and each point of this half-open cell have magnitude at most $`n\max(1,|z|)^{n-1}`$. The disjoint cell translates about the distinct native endpoints thus fit in intervals and disks with these radii doubled. Taking volumes gives (2). Every native equality persists on reduction to $`y`$.

Taking logs in (2) and dividing by $`n`$ gives $`g(y)\le H+O(Lw\log n/n)`$. For the specific window in (1), the inverse bound together with Voutier's lower bound and bounded-degree finiteness gives, at all sufficiently small rates,

~~~math
               g(x)\gg\left(\frac{\log\log n}{\log n}\right)^3 .
~~~

Indeed $`d\le n`$ and $`H\le 2g(x)`$ there. Hence the additive big-O in (1) is $`o(g(x))`$, and $`e^{-c/g(x)}=o(g(x))`$ along every vanishing sequence. Applying the construction to a minimizing generator and using $`g_r'\ge g_r`$ proves the ratio statement. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

For the uniform conjecture, any independent absolute lower bound on $`g_r'`$ on density-one primes would now give a positive lower bound on $`g_r`$ on density-one primes. Such an estimate suffices for the Mahler gap: a fixed nontorsion unit of arbitrarily small log measure would have, by (2), arbitrarily small binary rates on a positive density of completely split primes. Its marked roots are eligible there for large $`p`$ because $`|N(\beta^j-1)|\le2^{\deg\beta} M(\beta)^{n-1}<p`$ for $`1\le j<n`$ when $`M(\beta)<2`$. The published exceptional-prime statement for the full gap is Theorem 4, which quantifies separately over the exceptional-prime exponent and the binary-support exponent. The remaining estimate is the growth of the binary sums over the full $`n`$ sites at the generators satisfying the first line of (1). [Published finite-field formulation and fixed-unit obstruction](https://arxiv.org/pdf/1810.13363#page=3)
