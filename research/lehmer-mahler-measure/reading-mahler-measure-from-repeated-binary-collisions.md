# Reading Mahler measure from repeated binary collisions

Let $`x`$ be a nonzero element of a finite field of characteristic $`p`$. Choose independent fair binary words $`U,V`$ on $`k`$ sites, regarded as polynomials. For $`r\ge1`$ define

```math
       J_r(k,x)=-\frac1k\log\Pr\big[(T-x)^r\mid U(T)-V(T)\bmod p\big].
       \tag{1}
```

This observable uses the original binary digits. A site $`j`$ contributes the vector with coordinates $`\binom ja x^{j-a}`$ for $`0\le a\lt r`$, interpreted as zero when $`a>j`$. These are the coefficients of $`(x+Z)^j`$ through degree $`r-1`$. In the nonsplit norm-one group each coordinate can be recorded by its two scalar traces after multiplication by $`1,x`$ when $`x\notin\mathbb F_p`$.

Suppose $`k\to\infty`$, $`k\log(2k)=o(\log p)`$ and $`\varphi(\mathrm{ord}(x))\ge k`$. If there is an ordinary binary collision, there is a distinguished nontorsion unit polynomial $`P`$ of degree $`d\lt k`$ reducing to zero at $`x`$. Write $`H=\log M(P)`$. For **every** depth $`r\ge1`$,

```math
 I(rH)\le J_r(k,x)\le
 \min\!\left(\log2,\ rH+
       \frac{d}{k}\left(r\log8+
                    \frac{r(r+1)}2\log k\right)\right),
 \qquad I(t)=u\,\mathrm{arctanh}(u)-t,\quad u=\sqrt{1-e^{-2t}}.
 \tag{2}
```

The bounds hold at every sufficiently large prime, uniformly in $`x,r`$. Let $`D`$ be the rational codimension of the span of the observed signed returns at width $`k`$, and $`a`$ the first ordinary collision width. One may substitute $`D`$ or $`a-1`$ for $`d`$ in the upper bound. Indeed evaluation at a root of $`P`$ has rank $`d`$ on the $`k`$ coefficients and annihilates every return, so $`d\le D`$. The $`k-a+1`$ translates of a width-$`a`$ return are linearly independent, giving $`D\le a-1`$. In the absence of ordinary collisions $`J_r=\log2`$ at every depth.

## The marked multiplicity of every relation

Fix a nonzero signed collision $`E=U_0-V_0`$. Remove its initial power of $`T`$ and normalize the leading sign. The resulting polynomial is monic with unit constant term. At $`x`$ exactly one of its monic irreducible factors vanishes. To check this simultaneously against every other nonzero signed word $`F`$, normalize $`F`$ in the same way and let $`D`$ be the monic squarefree part of the product of the two normalized polynomials. It has degree $`b\lt2k`$ and $`M(D)\le k`$ by multiplicativity, Parseval and Jensen. The Vandermonde determinant bound gives

```math
        1\le |\mathrm{disc}(D)|\le b^b M(D)^{2b-2}
                                  \le \exp(O(k\log(2k)))\lt p .
```

Every factor of $`D`$ reduces separably and distinct factors remain coprime. Let $`P`$ be the factor marked by $`x`$ in $`E`$. The multiplicity of $`x`$ in $`F\bmod p`$ is exactly the multiplicity of $`P`$ in $`F`$ over the rationals, including multiplicity zero. This holds for each $`F`$ with the same $`P`$ and the same prime-size inequality. A cyclotomic $`P=\Phi_m`$ would imply $`\mathrm{ord}(x)\mid m`$ and $`\varphi(\mathrm{ord}(x))\le d\lt k`$. Thus all partitions in (1) agree simultaneously with the characteristic-zero partitions modulo $`P^r`$ for a nontorsion $`P`$. [Squarefree discriminants and local digit coverage](digit-height-for-covering-geometric-powers-and-their-local-quotients.md).

The logarithmic measure of $`P^r`$ is $`rH`$. The largest fair binary atom modulo any monic unit polynomial $`Q`$ is at most $`\exp(-kI(\log M(Q)))`$, including repeated factors. The collision probability is at most the largest atom. For sufficiently small $`t=rH`$ the fair difference estimate gives the stronger bound

```math
                J_r(k,x)\ge t-\frac{113}{2940}t^3-O(t^4),
                \tag{3}
```

with an absolute error constant. [Finite-word atom estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Fair binary differences at repeated factors](biased-binary-differences-and-the-largest-polynomial-residue-class.md).

For the other direction choose a root $`\alpha`$ of $`P`$. A native class modulo $`P^r`$ is determined by the first $`r`$ coefficients $`U^{[i]}(\alpha)`$ of $`U(\alpha+Z)`$, since divisibility to order $`r`$ at $`\alpha`$ holds also at its conjugates. These coefficients are algebraic integers. At every embedding $`\sigma`$ a binary word satisfies

```math
          |\sigma U^{[i]}(\alpha)|
                 \le k^{i+1}\max(1,|\sigma\alpha|)^{k-1}.
```

Use intervals of length $`1/2`$ in every real coordinate and in the real and imaginary coordinates of each complex place. Two different algebraic integers cannot occupy the same box, as their difference would have absolute norm below one. Each derivative therefore has at most $`(8k^{i+1})^d e^{(k-1)H}`$ possible values. Multiply through $`i=r-1`$. Cauchy–Schwarz bounds the collision probability below by the reciprocal of the support size. Identical words already contribute $`2^{-k}`$. This proves (2).

For example, $`P=T^3-T-1`$ has the signed multiple $`P^2(T^2-T+1)=1+T-T^3+T^4-T^6-T^7+T^8`$. At $`p=27029710861319`$ and $`x=30011`$, exact polynomial division for all $`3^9-1`$ nonzero signed words gives the same counts at $`P`$ and at $`T-x`$ modulo $`p`$. The counts are $`19516`$ words of multiplicity zero, $`164`$ of multiplicity one and $`2`$ of multiplicity two. A signed word with $`z`$ zero digits arises from $`2^z`$ pairs of binary words. Including the diagonal, the collision probabilities in (1) are $`935/65536`$, $`65/32768`$ and $`1/512`$ at depths one, two and three.

## A finite height bound and a prime-field criterion

For $`0\lt\eta\lt\log2`$, the greatest depth $`r`$ with $`J_r(k,x)\le\eta`$ is finite. Use depth zero if none qualifies. Indeed all depths $`r\ge k`$ distinguish all words. A surviving depth $`r\ge1`$ bounds $`H\le I^{-1}(\eta)/r`$ independently of degree. As $`\eta\downarrow0`$, first apply (2) to see $`rH=O(\eta)`$ and then invert (3) to obtain

```math
       H\le \frac1r\left(\eta+\frac{113}{2940}\eta^3+O(\eta^4)\right).
```

Conversely a measured $`J_r(k,x)\ge\eta`$ implies

```math
       H\ge \frac{\eta}{r}
                   -\frac{D}{k}\left(\log8+\frac{r+1}{2}\log k\right)
```

whenever a scalar collision occurs at width $`a\le k`$. For fixed $`r,\eta`$ this gives a positive height bound whenever $`D=o(k/\log k)`$, in particular for $`a=o(k/\log k)`$. For a fixed native unit admitting an ordinary signed return, every depth with $`rH\lt\eta`$ eventually survives at increasing widths and sufficiently large reduction primes, by (2). At small $`\eta`$ the two bounds on the surviving depth therefore differ by a relative $`O(\eta^2)`$ and by integer rounding.

These observations give an every-prime support bound without a conjecture. Fix $`C,\eta,\epsilon>0`$ and a depth $`r`$. Suppose the return codimension satisfies $`D=o(k/\log k)`$, with $`J_r\ge\eta`$ and $`J_1\le\log2-\epsilon`$. Let $`B=I^{-1}(\log2-\epsilon)`$, assuming $`0\lt\epsilon\lt\log2`$. Then $`\eta/(2r)\le H\le B`$ for large $`p`$. At width $`v=\lfloor\min(C,1/(2B))\log p\rfloor`$ a nonzero native signed word has log absolute norm at most $`d\log v+vH\lt\log p`$ since $`d\le k`$ and $`k\log(2k)=o(\log p)`$ imply $`k\log\log p=o(\log p)`$. All native word values of that width remain separated. The support on $`\lceil C\log p\rceil`$ sites therefore has at least $`\exp(vI(\eta/(2r)))`$ values. Both the lower height estimate and the positive support exponent use observed collision frequencies.

Fix any $`0\lt\eta\lt\log2`$ and any $`k(p)\to\infty`$ with $`k(p)\log(2k(p))=o(\log p)`$. **Lehmer's conjecture is equivalent to a uniform bound on the surviving depth at all eligible split multipliers on a density-one set of primes.** The same equivalence holds for nonsplit norm-one multipliers. Here it suffices to test orders exceeding $`\sqrt p`$. Under Lehmer the positive Mahler gap and (2) give a bound at every sufficiently large prime.

If Lehmer fails, fix any depth $`r`$ and take reciprocal nontorsion units with $`rH\lt\eta`$. Arbitrarily many distinct minimal polynomials meet this strict inequality. For each of them the characteristic-zero derivative boxes show that the binary collision exponent at depth $`r`$ is strictly below $`\eta`$ at all sufficiently large widths. Reduction preserves the divisibility of word differences by $`P^r`$. Every reduction therefore has $`J_r\lt\eta`$. The dyadic prime mean number of degree-one roots of each fixed polynomial tends to one. For a reciprocal polynomial the mean number of nonsplit inverse pairs tends to $`1/2`$. Inversion preserves all multiplicities by word reversal. The fixed-source order exclusion removes a density-zero set of primes. These statements and distinctness away from pairwise resultants are proved in the connected-relation count. For each fixed finite family, deleting any further set of primes of density zero costs $`o(1)`$ in its mean, since its number of roots is bounded by the sum of the fixed degrees. Letting the family grow proves divergence of the dyadic prime mean of multipliers surviving depth $`r`$, for every fixed $`r`$. The open arithmetic question is whether any depth has bounded mean. [Connected relations and prime means](connected-binary-relations-in-a-prime-cycle.md#why-failure-contributes-without-a-degree-loss) · [Reciprocal sources under failure](many-long-period-parameters-in-the-nonsplit-trace-test.md).
