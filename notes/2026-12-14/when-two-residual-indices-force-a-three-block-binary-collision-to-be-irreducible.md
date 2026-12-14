# When two residual indices force a three-block binary collision to be irreducible

Let $b<N$ be odd primes, $b>3$, and put $a=N-b<b$ and $D=N-1$. Write $`u=\mathop{\mathrm{ord}}_N(2)`$, $`w=\mathop{\mathrm{ord}}_b(3)`$, and form the two subgroup indices
```math
 i=D/u,\qquad k=(b-1)/w,\qquad G=\gcd(i,k).
```
Consider any monic integer polynomial $Q$ of degree $D$ with all coefficients odd whose reduction modulo three is divisible by $\Phi_b(T)$ or $\Phi_b(-T)$. If
```math
                         a\,\mathop{\mathrm{lcm}}(i,k)\le b-1,             \tag{1}
```
then **every rational factor has degree divisible by $D/G$**. Thus $Q$ is irreducible when $G=1$. Every nontorsion root $\beta$ satisfies
```math
               \log M(\beta)\ge 0.427800\frac{N-1}{NG}.               \tag{2}
```
For the three-block collision below, both widths $a$ and $N$ can tend to infinity while (1) holds with $G=1$.

## Matching two fractions of the degree

Let $d$ be the degree of a monic rational factor, which is integral by Gauss's lemma. Modulo two the host equals $\Phi_N$, whose irreducible factors all have degree $u$ by Frobenius orbits. Hence $d/u$ is an integer. Modulo three isolate the displayed cyclotomic polynomial, of degree $b-1$ and with all irreducible factors of degree $w$. The remaining multiset of irreducible factors has total degree $a$. Assign the factors of the reduction of the degree-$`d`$ divisor to these two multisets, with multiplicity. For some $0\le e\le a$, $(d-e)/w$ is an integer.

For $0<d<D$, the two fractions below have difference
```math
 \left|\frac{d}{D}-\frac{d-e}{b-1}\right|
     =\frac{|De-ad|}{D(b-1)}<\frac{a}{b-1}.
```
Their denominators divide $i$ and $k$, respectively. Distinct fractions on those two grids differ by at least $`1/\mathop{\mathrm{lcm}}(i,k)`$. Condition (1) therefore makes them equal, and their common denominator divides $G$. This also gives the asserted divisibility for $d=D$. The odd-coefficient height bound gives $h(\beta)\ge0.427800/N$ for a nontorsion root. Multiplication by its degree proves (2). [Garza, Ishak, Mossinghoff, Pinner and Wiles, Theorem 1](https://www.math.ksu.edu/~pinner/LittlewoodPolys.pdf)

## One collision between ordinary binary words

For signs $s,\epsilon$, set
```math
 W(T)=T^N+2sT^b+2s\epsilon T^a+\epsilon,\qquad Q(T)=W(T)/(T+\epsilon).
```
Since $a$ is even and $b,N$ are odd, the division is exact. Modulo two, $Q=\Phi_N$. Modulo three, $W=(T^a-s)(T^b-s\epsilon)$. The second factor contains $\Phi_b(s\epsilon T)$, and the linear factor removed from $W$ does not divide this cyclotomic polynomial modulo three since $b>3$. Thus every sign choice satisfies the hypotheses on $Q$. This works for every even $a$ in the indicated range. [Earlier two-prime criterion for twice a power of three](../2026-12-12/when-two-local-factor-degrees-force-an-irreducible-doubled-binomial-section.md)

For $s=\epsilon=-1$, the coefficients of $Q$ are $+1$ at $0\le j<a$ and $b\le j<N$, and $-1$ at $a\le j<b$. Consequently $Q(x)=0$ in $\mathbb F_p$ is exactly the equality of the two end-block sums with the middle-block sum. Here $Q(1)=3a-b$, so for $b>3a$ this host has a positive real root greater than one.

Fix $C,L,\kappa>0$ and an upper bound $G_0$ on $G$. Let $n=\lceil C\ln p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge\kappa n`$. If (1) holds and $W(x^h)=0$ for a positive stride $h$ with $hN\le Ln$, then for all sufficiently large primes $p$,
```math
       -\log\max_z\Pr\left(\sum_{j=0}^{n-1}\xi_jx^j=z\right)
                \ge c(C,L,\kappa,G_0)n
```
for independent fair bits $\xi_j$. The same lower bound holds for the logarithm of the number of ordinary subset sums. To see this, assume a sequence with largest-atom exponent $o(n)$. The observed-atom lift gives a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $o(n)$ and $\log M(\alpha)=o(1)$. The order hypothesis excludes a cyclotomic label in this range. The norm bound $6^{\deg\alpha}\exp(hN\log M(\alpha))<p$ forces $W(\alpha^h)=0$. Thus $\beta=\alpha^h$ is a nontorsion root of $Q$. At $h=1$ use (2). For all $h$, $W$ gives $\beta$ a four-term relation of span $N\le2G_0\deg\beta$, and $M(\beta)\le M(W)\le\sqrt{10}$ by the coefficient two-norm bound. The sparse division-line bound then gives a positive floor for $\log M(\alpha)$ depending only on $G_0$. [Observed-atom lift and norm separation](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#transfer-at-the-original-prime-and-width) · [Sparse division-line bound](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md)

For example, $a=14$, $b=145487$ and $N=145501$ give $u=1940$, $w=4279$, $i=75$, $k=34$, and $14\cdot2550=35700<145486$. All four degree-$`145500`$ quotients are irreducible. The two multiplicative orders are individually below three percent of their primes. This check uses only integer arithmetic.

```gp
a=14; b=145487; N=b+a; D=N-1;
if(!isprime(b) || !isprime(N), error("prime lengths"));
u=znorder(Mod(2,N)); w=znorder(Mod(3,b)); i=D/u; k=(b-1)/w;
if([u,w,i,k,gcd(i,k)] != [1940,4279,75,34,1], error("residual indices"));
if(a*lcm(i,k) > b-1 || 3*a >= b, error("degree or real-root test"));
```

## Infinitely many prime lengths with coprime residual indices

In every sufficiently large $[X,2X]$ there are $\gg XH/(\log X)^2$ pairs $b<N$ satisfying (1), $G=1$ and $\log X<N-b\le H$, where $H=\lfloor(\log X)^4\rfloor$. All implied constants in this assertion are absolute. Primes of the finite group in the preceding section are separate from these two length parameters.

For $r=2,3$, the order of $r$ modulo $t$ exceeds $\sqrt t(\log t)^3$ for all but $o(X/\log X)$ primes $t\in[X,2X]$. This follows from Pappalardi's unconditional rank-one lower bound $\sqrt t\exp((\log t)^\delta)$ on a density-one set, for some fixed $\delta>0$. Discard both exceptional sets. For any two remaining primes at distance at most $H$, $uw>aD$ for large $X$, which implies (1) even before the gcd is known. [Pappalardi, On the order of finitely generated subgroups modulo primes](https://www.sciencedirect.com/science/article/pii/S0022314X9690044X)

Fix a large absolute $R$, and set $V=8\prod_{3\le\ell\le R}\ell$, with the product over odd primes. Use primes in one reduced class $c$ modulo $V$, chosen to be $3$ modulo eight and $-1$ modulo every odd prime dividing $V$. For fixed $V$ the prime number theorem in progressions leaves $(1+o(1))X/(\varphi(V)\log X)$ retained primes. Partition $[X,2X]$ into intervals of length $H$, with a final possibly shorter interval. Summing $\binom{n_j}{2}$ over their occupancies by Cauchy gives at least $XH/(4\varphi(V)^2(\log X)^2)$ pairs for sufficiently large $X$.

For any prime $\ell>R$ dividing both $b-1$ and $N-1$, the pair lies in one reduced residue class modulo $q=V\ell$, and $N-b=qj$ for $1\le j\le H/q$. Uniformly for even $q\le H$, reduced residue $c'$ modulo $q$, and such $j$, the number of $t\in[X,2X]$ with $t\equiv c'\pmod q$ and both $t,t+qj$ prime is at most
```math
       C\frac{X}{q(\log X)^2}
             \left(\frac q{\varphi(q)}\right)^2
             \left(\frac j{\varphi(j)}\right)^2                       \tag{3}
```
with an absolute $C$. For details, sieve the two forms $c'+qm$ and $c'+q(m+j)$ in an interval of length $Y=X/q$. The local number $\nu(r)$ of forbidden residues is zero at primes $r\mid q$, one at $r\mid j$ with $r\nmid q$, and two otherwise. The Selberg upper-bound sieve at $z=Y^{1/20}$ has error at most $\sum_{d\le z^2}6^{\omega(d)}\le O(z^8)$, since the remainder for a squarefree $d$ is at most $\prod_{r\mid d}\nu(r)$. Its denominator is the sum up to $z$ of the squarefree products of $\nu(r)/(r-\nu(r))$. This sum is at least half the unrestricted Euler product over $r\le z^{1/8}$ for large $X$. Indeed with the product weights normalized to a probability, the expected log of the resulting integer is at most $2\sum_{r\le z^{1/8}}(\log r)/r\le(1/4+o(1))\log z$. Markov's inequality bounds the discarded tail. Mertens' product estimate now bounds this denominator below by a constant times $(\log z)^2(\varphi(q)/q)^2(\varphi(j)/j)^2$. Since $q\le H$, this proves (3). [Selberg's upper-bound sieve with remainder](https://people.math.harvard.edu/~elkies/M229.22/sieve.pdf)

The mean of $(j/\varphi(j))^2$ up to $J$ is bounded by an absolute constant. Expand over squarefree divisors and bound the mean by $\prod_r(1+((1-1/r)^{-2}-1)/r)<\infty$. Summing (3) over $j$ and then over $\ell>R$ therefore removes at most
```math
       C'\frac{XH}{\varphi(V)^2(\log X)^2}
                        \sum_{\ell>R}\frac{1}{(\ell-1)^2}.
```
The constant is independent of $V$. Fix $R$ sufficiently large to make this less than half the lower bound from the boxes. The remaining pairs have $\gcd(N-1,b-1)=2$, since both primes are $3$ modulo eight. Moreover two is a quadratic nonresidue modulo $N$, so $i$ is odd. Hence $G=1$. Pairs with $N-b\le\log X$ number $O(X)$ by counting all possible differences for each prime. Their removal preserves the asserted order of magnitude. This construction gives certified three-block collisions of unbounded polynomial degree. The growth estimate concerns multipliers admitting such a collision.
