# Multiplicative cosets inside quotients of ordinary subset sums

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $S$ for the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$, $Y=|S|$, and $R=S^\times/S^\times$ with $`S^\times=S\setminus\{0\}`$.

**Theorem.** For every $\varepsilon>0$ and $0<\eta\le1$ there are $\delta>0$ and $C_\eta$ such that, outside $O_{\varepsilon,\eta}(X^\varepsilon)$ primes $p\le X$, the following holds simultaneously for every eligible $x$. If $R$ contains at least $\eta|H|$ elements of a coset $zH$ of any multiplicative subgroup with $|H|>C_\eta(\ln(2n))^4$, then $Y>p^\delta$. The density is measured inside the coset. A different subgroup and coset can be chosen for every multiplier.

The prime exception bound has the quantifiers of the ordinary-subset formulation, at a lower order threshold. This proves the growth bound for the multipliers meeting the coset hypothesis. A proof for the remaining multipliers is open. [Breuillard and Varjú, Theorem 4](https://arxiv.org/abs/1810.13363)

## Lifting products of ordinary endpoints

There is an absolute $\delta_0>0$ with the following property. Fix $k\ge2$ and $0<\delta\le\delta_0$. In a dyad $X<p\le2X$, $X=2^{n-1}$, remove at most $X^{4k\delta+O_k(1/\ln n)}$ primes. At every remaining prime and every eligible $x$ with $Y\le p^\delta$, there is a nontorsion algebraic unit $\alpha$ of degree $d\le n$ and bounded log Mahler measure, with a reduction map $\mathbb Z[\alpha]\to\mathbb F_p$ taking $\alpha$ to $x$. For every nonempty $V\subseteq R$, its multiplicative $k$-fold product has size

~~~math
             |V^k|\ \ge\ k|V|-(k-1)|\mu(\mathbb Q(\alpha))|,           \tag{1}
~~~

where $\mu(K)$ is the group of roots of unity in $K$. Products allow repetitions. All subsets and all their product identities are covered on the same exceptional-prime set.

Indeed, the all-prime inverse theorem supplies $\alpha$ with the stated bounds when $\delta_0$ is sufficiently small. The bounded-measure census puts all possible minimal polynomials on a common list of size $\exp(O(n/\ln n))$ for this dyad. For each listed polynomial take one complex root $\alpha$, put $K=\mathbb Q(\alpha)$, and let $A$ be the set of distinct native binary endpoints at $\alpha$. Write $U=\lceil(2X)^\delta\rceil$. The logarithm of the absolute norm of a nonzero difference of two products of $r$ endpoints is at most

~~~math
            d\ln(2n^r)+r(n-1)\ln M(\alpha).                            \tag{2}
~~~

At each embedding, one endpoint has modulus at most $n\max(1,|\sigma\alpha|)^{n-1}$. The product of the resulting bounds proves (2). Any prime identifying the two native products at any reduction root divides that same nonzero integer. [All-prime inverse and degree bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

If $|A|>U$, select $U+1$ distinct endpoints once. At any prime supporting $Y\le p^\delta$, some pair of them coalesces. Exclude the prime divisors of their nonzero pairwise difference norms. If $|A|\le U$, exclude the prime divisors of all nonzero differences of two $2k$-fold products, taking norms as in (2). The second case uses at most $U^{4k}$ norms per polynomial. Since $0,1\in A$, this also treats zeros and shorter products by padding. The number of dyadic prime divisors per norm is polynomial in $n$ for fixed $k$. Summation over the list gives the stated exceptional count.

For a remaining slow mark, nonzero quotients of native endpoints reduce bijectively to $R$. To compare two $k$-fold products of such quotients, clear denominators. Each side is a product of $2k$ nonzero native endpoints. The exclusions show that equality before and after reduction is equivalent. Thus $|V^k|=|\widetilde V^k|$ in $K^\times$, with $|\widetilde V|=|V|$. The stabilizer of a nonempty finite product set in $K^\times$ is finite, so its order is at most $|\mu(K)|$. Kneser's inequality on each product with $\widetilde V$ now proves (1). [Kneser's addition theorem](https://arxiv.org/abs/1303.3539)

## Bounding the stabilizer

Let $w=|\mu(K)|$, $L=\mathbb Q(\zeta_w)\subseteq K$, and $D=[K:L]=d/\varphi(w)$. The relative height bound of Amoroso and Delsinne over the abelian field $L$ gives, with an absolute implied constant,

~~~math
 \ln M(\alpha)=d\,h(\alpha)
     \gg \varphi(w)\,\frac{(\ln\ln(5D))^3}{(\ln(2D))^4}.
~~~

For $1\le D\le d$ the reciprocal of the log factor is at most a constant times $(\ln(2d))^4/(\ln\ln(5d))^3$. To see this, split according as $\ln(2D)\le\sqrt{\ln(2d)}$ or exceeds it. Thus bounded measure implies the same upper bound for $\varphi(w)$. The elementary bound $\varphi(w)\ge\sqrt{w/2}$ first gives $w\ll(\ln(2d))^8$. Inserting this into $w/\varphi(w)\ll\ln\ln(3w)$ and using the saved denominator gives $w\ll(\ln(2d))^4$. All constants are independent of the source field. [Amoroso–Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf) · [Finite abelian case, Theorem 2.2](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1329.pdf)

For $V=R\cap zH$ we have $|V^k|\le|H|$. If $V$ is nonempty, (1) gives

~~~math
           |R\cap zH|\le |H|/k+(1-1/k)w .
~~~

In fact $w$ on the right can be replaced by $\gcd(w,|H|)$. Let $J$ be the stabilizer of $\widetilde V^k$. The stabilizers of all earlier products are subgroups of $J$. Fix $b\in\widetilde V^k$. Each $s\in J$ is $(sb)/b$, a quotient of elements with nonzero reductions. Its reduction belongs to $H$ since both numerator and denominator reduce to $z^kH$. Reduction on $J$ is injective by injectivity on $\widetilde V^k$ after multiplying by $b$. Hence $|J|$ divides both $w$ and $|H|$. At coset density $\eta>1/k$ this yields the divisor constraint $|H|/\gcd(w,|H|)\le(k-1)/(k\eta-1)$.

Choose $k=\lceil2/\eta\rceil$, then $\delta\le\min(\delta_0,\varepsilon/(8k))$. At a slow mark a coset with density at least $\eta$ must have $|H|\le2w/\eta$. The dyadic exception counts sum to $O_{\varepsilon,\eta}(X^\varepsilon)$, proving the theorem. More generally, if two nonempty sets $V,W\subseteq R$ satisfy $|VW|\le |V|+|W|-D_0$, the same lift and Kneser's theorem force $D_0\le w$. No subgroup needs to be specified in this version.

If the source polynomial has a real root, the error term in (1) uses $w=2$. This includes Salem sources. Indeed $K$ then embeds into $\mathbb R$, whose only roots of unity are $1$ and $-1$. In particular a full coset of order three in $R$ precludes any such slow real source on the retained primes: three elements in that coset would have at most three pairwise products, while (1) requires at least four.

## Two quotients of intermediate relative order

For the same exception budget one can also use just two quotients when their relative order is bounded by a small power of the prime. Fix $\kappa,\delta>0$ with $4\delta+2\kappa<\varepsilon$ and $\delta\le\delta_0$. Apart from $O_{\varepsilon,\kappa,\delta}(X^\varepsilon)$ primes up to $X$, every eligible slow $x$ has the following property. For any $v_1,v_2\in R$, the order of $v_1/v_2$ is either a divisor of $w=|\mu(K)|$ or greater than $p^\kappa$.

To prove this independently of $k$, keep the same list of fields and the same sieve for $|A|>U$. Otherwise write each relative quotient as a ratio $a/b$ of two products of two nonzero native endpoints. There are at most $U^4$ pairs $(a,b)$. For every $1\le r\le (2X)^\kappa$ sieve the norm of $a^r-b^r$ when it is nonzero. Its log absolute norm is $O(rn\ln(2n))$ by (2). Summing $r$ through the cutoff costs $O(X^{2\kappa})$. This gives the claimed exceptional count. If the modular order is $r$ in that range then $(a/b)^r=1$ natively. Reduction preserves its exact order here, since a smaller native order would already hold modulo $p$. Thus $r\mid w$.

Taking $v_1=x$ and $v_2=1$ recovers exponential growth outside the stated exceptional set throughout $`n\le\mathop{\mathrm{ord}}_p(x)\le p^\kappa`$, since $n>w$ for large $p$. The two-quotient test also applies to original multipliers of larger order. One relative order between $C(\ln(2n))^4$ and $p^\kappa$ then suffices, with no lower bound on the number of word pairs realizing the quotients.
