# How often two binary words agree at a multiplier and its inverse

Let $F(T)=\sum_{i<a}(u_i-v_i)T^i$ for two independent uniform binary words. For a prime $p>a^a$ and $x\in\mathbb F_p^\times$, let $C_x=\Pr[F(x)=F(x^{-1})=0]$. All sufficiently large primes on the original schedule $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ qualify. For $a\ge2$,

```math
 \sum_{x\in\mathbb F_p^\times}(C_x-2^{-a})\le\frac73.
```

Writing $Y_a(x)$ for the number of distinct binary evaluations, call a mark reflection stable if equality of two evaluations at $x$ implies equality at $x^{-1}$. At such a mark $C_x\ge1/Y_a(x)$. Thus the number of distinct reflection-stable marks with $Y_a(x)\le K<2^a$ is at most

```math
 \frac{7K}{3(1-K/2^a)}.
```

The ordinary degree bound for a single evaluation would place $a-1$ in the numerator in place of $7/3$. The reflection condition is automatic at every sufficiently large original high-order mark with $Y_a(x)\le e^{a/4}$, as shown below.

## Common roots and a uniform binary polynomial

The event $F=0$ has probability $2^{-a}$ and accounts for the subtracted term at every mark. Otherwise strip its initial power of $T$ and change the sign if necessary, obtaining a monic polynomial $P$ of degree $m<a$ and constant term $\pm1$. The joint nonzero roots are precisely the common nonzero roots of $P$ and $`P^*(T)=T^mP(1/T)`$. This normalization also handles either endpoint coefficient of the original word being zero. If $m=0$ there are no common roots.

Each minor of their Sylvester matrix has absolute value at most $a^{m}$ by Hadamard's inequality, since each row has Euclidean norm at most $\sqrt a$ and the matrix size is $2m$. Its rank over $\mathbb F_p$ equals its rational rank and is at least its rank over $\mathbb F_2$. Consequently their gcd modulo $p$ is exactly the reduction of their monic rational gcd, and its degree is at most the gcd degree modulo two. This compares all finite-field roots, including $1$ and $-1$.

Before stripping, $W=F\bmod2$ is a uniform binary polynomial of degree below $a$, since its bits are the independent exclusive-or differences. For $W\ne0$, let $R(W)$ be the degree of its largest monic reciprocal divisor with constant term one. The gcd of the stripped $W$ with its reversal is this divisor. Put $R(0)=0$. The preceding argument bounds the aggregate by $\mathbb ER(W)$.

The generating series of monic reciprocal polynomials over $\mathbb F_2$ with constant one is

```math
 G(z)=\sum_{m\ge0}2^{\lfloor m/2\rfloor}z^m=\frac{1+z}{1-2z^2}.
```

By unique factorization these polynomials form a free multiplicative system. Its generators $A$ are the self-reciprocal monic irreducibles and the products $`QQ^*`$ for unordered pairs of distinct mutually reciprocal monic irreducibles with constant one. A fixed power $A^j$ of degree $k\le a$ divides a uniform $W$ with probability $2^{-k}$, including $W=0$. Counting only nonzero multiples decreases this by $2^{-a}$. For $k>a$ the probability of a nonzero multiple is zero. Hence

```math
 \mathbb E R(W)\le
 \sum_A\sum_{j\ge1}(\deg A)2^{-j\deg A}
 =\left.\frac{zG'(z)}{G(z)}\right|_{z=1/2}=\frac73.
```

The Euler product and its logarithmic derivative converge absolutely here. Each fixed divisibility probability approaches $2^{-k}$ as $a\to\infty$. Dominated convergence shows that $7/3$ is the exact limiting mean for this binary gcd degree.

For every $D\ge1$, uniformly in $a$,

```math
 \mathbb E[R(W)\mathbf1_{R(W)\ge D}]
 \le\sum_{m\ge D}m\,2^{\lfloor m/2\rfloor-m}
 \le 9(D+1)2^{-D/2}.
```

If $R(W)=m\ge D$, one of the $2^{\lfloor m/2\rfloor}$ monic reciprocal polynomials of degree $m$ divides the nonzero $W$. The first inequality sums these possibilities, and the second sums a geometric series. On the original short prefix consider marks with an exact lifted polynomial of degree at least $D$. Each contributing nonzero $F$ at a joint return has that factor in both $P$ and $`P^*`$. Thus the sum of $C_x-2^{-a}$ over these marks is at most the displayed tail. For reflection-stable marks with $Y_a(x)\le K$ this replaces $7/3$ by $9(D+1)2^{-D/2}$ in the count. [Exact lift on the prime prefix](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

## Small support implies reflection stability

At a high-order original mark with a collision, let $g$ be its exact lifted minimal polynomial. If $g$ is reciprocal, $g\mid P$ implies $`g\mid P^*`$, so the mark is reflection stable. If $g$ is nonreciprocal, its measure is at least the plastic number $\theta>1.32$. Use stride two in the native fair binary collision estimate. With $\Theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}$ it gives

```math
 \frac{\ln Y_a(x)}a\ge\frac12\ln\frac{\Theta(1/2)}{\Theta(\theta^4/2)}>\frac14.
```

Indeed $\theta^4>3$, $\Theta(1/2)>49/20$ from its central term and the first two pairs, and $\Theta(3/2)<1.46$ from $j^2\ge1+3(j-1)$ for $j\ge1$. The ratio exceeds $e^{1/2}$. A mark with no binary collision has $Y_a(x)=2^a$. This proves the stated cutoff. [Smyth's bound](https://doi.org/10.1112/blms/3.2.169) · [Native stride estimate, equation (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## The leading contribution in the actual prime group

Uniformly over $p>a^a$, the unrestricted aggregate has the sharper asymptotic

```math
 \sum_{x\ne0}(C_x-2^{-a})
   =2\binom{2a}{a}4^{-a}+O\big((\ln a)^6/a\big).
```

Here $x=1$ and $x=-1$ each give exactly the displayed binomial probability without the initial factor two. At $-1$, complementing every other bit translates a fair binomial sum. For these two marks all possible integer differences have absolute value at most $a<p$.

In fact, for each fixed $A>0$ the expected number of residue roots contributed by nontorsion common factors is $O_A(a^{-A})$, uniformly in $p>a^a$. Truncate the gcd-degree estimate at $D=\lceil 4(A+2)\ln a\rceil$. A rational common factor of degree at least $D$ forces $R(W)\ge D$, and the total expected number of roots on such words is $O((D+1)2^{-D/2})$.

In degrees below $D$ there are at most $\exp(O(D^2))$ possible irreducible factors of a nonzero $P$. Every root has absolute value at most two by the leading-term bound, so a monic factor of degree $d<D$ has absolute coefficients at most $3^d$ by expanding the symmetric products. Its constant term is a unit. Write $R$ for the largest absolute value of its conjugates. For $R\ge\exp(1/\ln a)$, every $`s`$th position is dissociated at a conjugate of modulus $R$, with $s=\lceil(\ln2)\ln a\rceil$. Indeed $R^s\ge2$, so the largest differing power dominates all earlier ones. Revealing the other digits gives collision probability at most $2^{-\lceil a/s\rceil}$. This absorbs the count of candidates and their at most $D$ roots.

When $R<\exp(1/\ln a)$, the first $d$ power sums of the conjugates are integers of absolute value at most $d\exp(D/\ln a)=O_A(d)$. Newton's identities then bound the number of degree-$`d`$ candidates by $(C_A d)^d$. There is a stronger collision bound in terms of $b=\lfloor a/d\rfloor$. Split the first $bd$ sites into $b$ consecutive blocks. For a fixed candidate $g$ with root $\alpha$, Fourier inversion on the additive lattice $\mathbb Z[\alpha]$ expresses the binary collision probability as an integral of a product of squared cosines. Drop the final incomplete block, whose factors are at most one, and apply Hölder to the $b$ complete blocks with exponent $b$. The powers in each block form an integral basis, since multiplying by $\alpha$ is an automorphism. Their character coordinates are therefore independent uniform circle variables. Each resulting integral is the $`d`$th power of $`\int_0^1\cos^{2b}(\pi y)\,dy=4^{-b}\binom{2b}{b}`$. Thus the collision probability is $O(b^{-1/2})^d$. Including the possible polynomials and their $d$ roots costs at most

```math
 d\bigl(C_A d\sqrt{d/a}\bigr)^d .
```

For each fixed degree cutoff, the above bound on the absolute coefficients gives a finite candidate set. Every nontorsion unit has $R>1$: otherwise the monic minimal polynomials of all its positive powers would have bounded degrees and coefficients, forcing two powers to coincide. Hence in the present shrinking range of $R$ the nontorsion candidates have $d>2A+6$ for all sufficiently large $a$. Since $d=O_A(\ln a)$, summing the last bound over those degrees gives $O_A(a^{-A})$.

For a low-degree cyclotomic factor of degree $\varphi(r)<D$ and order $r\ge3$, one has $r\le2\varphi(r)^2\le2D^2$ by the prime-power formula for $\varphi$. The zeroth and first powers of a primitive $`r`$th root are rationally independent. Conditional on all other residue classes mod $r$ in the first word and on the second word, the two selected classes give independent binomials of lengths at least $\lfloor a/r\rfloor$. Their joint peak is $O(r/a)$. There are at most $r$ roots per order, so the total cost is $O(D^6/a)$. Taking $A=3$ gives the claimed asymptotic. The earlier native estimates on an inverse pair give stronger quantitative decay through Mahler measure. [Native reciprocal-pair estimates](../../research/lehmer-mahler-measure/what-a-reciprocal-root-pair-costs-at-a-slow-prime-multiplier.md#the-rate-for-a-random-word-over-the-integers)

At marks of order greater than $2(a-1)^2$, any common root from a cyclotomic factor is impossible: the order would divide some $r\le2\varphi(r)^2\le2(a-1)^2$. For every fixed $A>0$ the aggregate over these marks is consequently $O_A(a^{-A})$. The number of reflection-stable marks in this order range with $Y_a(x)\le K<2^a$ is $O_A(K a^{-A}/(1-K/2^a))$.

## An upper bound for the total number of multipliers at a fixed rate

Let $N_t(p)$ be the count in the [prime-average problem](a-prime-average-using-only-cardinalities-of-subset-sums.md). For every fixed $0<t<\ln 2$ and every sufficiently large prime,
```math
              \ln(1+N_t(p))\ll_t a/\ln(2a).
```
Indeed each counted multiplier lifts at width $a$ to a root of a monic irreducible $g$ of degree $d<a$, and the binary endpoint counts agree. The first $d$ powers are rationally independent, so $d<ta/\ln 2$. Writing $h=\ln M(g)$, the finite entropy bound gives
```math
 t> a^{-1}\ln Y_a \ge J(h),\qquad
 J(h)=\ln2-\ln(1+\exp[-(e^{2h}-1)/2]).
```
Hence $h<\tfrac12\ln(1-2\ln(2e^{-t}-1))$, a constant depending only on $t$. The bounded-measure census counts at most $\exp(O_t(a/\ln(2a)))$ such integer polynomials. Each gives at most $d$ scalar roots. Absorbing this last factor in the exponent gives the claim. The same bound applies with the prime-stride comparisons omitted. Boundedness of the mean for any fixed positive $t$ remains open. [Finite entropy bound, equation (2)](decoding-a-binary-power-cube-from-its-real-relation-space.md) · [Polynomial census, equation (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Full Vandermonde rank can coexist with identical collision partitions

Fix a Salem number $1<\lambda<\theta$ of degree $d$. At all sufficiently large completely split primes the $d$ roots of its minimal polynomial have the same binary collision partition on the original prefix, by exact lifting. All meet the order cutoff $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$ eventually since $M(\lambda)=\lambda<2$ and $`p\le2^d\lambda^{\mathop{\mathrm{ord}}_p(x)}`$. At width $a\ge d$ their Vandermonde evaluation matrix has row rank $d$, yet the joint image of the binary words has exactly as many values as any single coordinate. The degrees $d$ in these examples are unbounded along Salem numbers tending to $\theta$ from below; their binary support exponents are $\ln\lambda$. The concentration estimate above still permits exponentially many marks at a fixed positive support threshold. The bounded-mean question below the plastic cutoff remains open. [Prime mean near the plastic cutoff](the-prime-mean-near-the-plastic-subset-sum-cutoff.md)
