# Which multipliers miss residues at logarithmic width

Fix $`D>0`$ and put $`n=\lceil D\log p\rceil`$. Write $`S_n(z)`$ for the binary subset sums of $`1,z,\ldots,z^{n-1}`$ in $`\mathbb F_p`$. The ordinary sumset $`L S_n(z)`$ uses integer digits from zero to $`L`$. A multiplier is eligible when $`\mathrm{ord}_p(z)\ge(\log_2p)^2`$. Write $`H(Q)=\log M(Q)`$ and normalize primitive irreducible integer polynomials to have positive leading coefficient.

## Full coverage at the original digit allowance

For $`L=\lceil\log\log p\rceil`$, at every sufficiently large prime the number of nonzero multipliers missing even one residue is at most

```math
 \exp\!\left[\left(\frac{1}{2D}+o_D(1)\right)
                   \frac{\log p}{\log\log\log p}\right].                 \tag{1}
```

If $`1/D<\log\vartheta`$, where $`\vartheta>1`$ satisfies $`\vartheta^3=\vartheta+1`$, the coefficient improves to $`1/(4D)`$. The estimate includes all multipliers of small order.

To prove this, choose $`w=\log L-\tfrac12\log\log(2n)-\log 10`$. If any prefix through width $`n`$ has zero high codimension in the stable filtration at level $`w`$, every residue has a signed representative at that prefix of radius at most $`\lceil e^w\sqrt{(4e/\pi)\log(2n)}\rceil`$. Twice this radius fits within $`L`$. Translating the signed digit box preserves full coverage. Consequently at any failure the last consecutive pair of equal positive high codimensions gives a marked irreducible factor $`Q`$ of degree $`d\le k`$ with

```math
     (n-2k)H(Q)+wk<\log p,\qquad 1\le k\le(\log p)/w.                  \tag{2}
```

Here $`z\ne0`$ rules out the factor $`T`$. These two alternatives follow from the prefix determinant and the cube covering bound. [Consecutive prefixes and their determinant](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Cube covering bound](https://arxiv.org/pdf/2610.29238#page=4)

Since $`w\to\infty`$, (2) gives $`H(Q)\le1/D+o_D(1)`$ and $`nH(Q)+wd\le\log p+O_D((\log p)/w)`$. The arithmetic–geometric mean inequality yields $`dH(Q)\le(1+o_D(1))\log p/(4Dw)`$. Dubickas and Konyagin bound the number of degree-$`d`$ polynomials at any fixed positive log-measure cap $`s`$ by $`\exp((1+o_d(1))ds)`$, with coefficient one half for $`s<\log\vartheta`$. To use a variable cap, round it up on a fixed mesh of step $`\epsilon`$, count each class at its upper endpoint, then send $`\epsilon`$ to zero. The extra cost in the log count is at most $`O_D(\epsilon\log p/w)`$, while bounded degrees contribute finitely many polynomials. Summing over degrees and charging at most $`d`$ roots per polynomial adds $`O(\log\log p)`$ in the logarithm. Since $`w\sim\tfrac12\log\log\log p`$ this gives (1), including the possible cyclotomic factors. [Dubickas and Konyagin, Theorem (ii), (iii) and (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## Exact relations at every exceptionally small support

There is also a choice of digits for which each small support determines a unique polynomial over the integers. Take $`L=\lceil\exp(\sqrt{\log p})\rceil`$. This still satisfies $`\log L=o(\log p)`$, so at $`D=1`$ the liminf of the smallest eligible exponent is the same Mahler infimum as at the original allowance. For any nonzero $`z`$ put

```math
 V=|L S_n(z)|,\qquad u=\frac{\log V}{\log p},\qquad
 c(Q)=n H(Q)+(\deg Q)\log L,\qquad
 B(z)=\min\big(\{\log p\}\cup\{c(Q):Q(z)=0\bmod p\}\big).            \tag{3}
```

Uniformly at every nonzero multiplier and all sufficiently large primes,

```math
 \log V=B(z)\left(1+O_D\!\left(\frac{\log n}{\sqrt{\log p}}\right)\right).
                                                                            \tag{4}
```

Fix $`0<\epsilon<1`$. If $`V\le p^{1-\epsilon}`$, precisely one primitive irreducible $`Q`$ with $`c(Q)\le\log p`$ vanishes at $`z`$. It is the primitive gcd over the integers of **all** nonzero differences of original digit words that vanish at $`z`$. At an eligible multiplier it is noncyclotomic. If also $`u<D\log 2-\epsilon`$, its leading and constant coefficients have absolute value one. Thus a single prime supplies both the polynomial and the entire collision partition. [Equality of the worst exponents for subpower digit alphabets](the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md)

For the upper bound, take any marked $`Q`$ with $`c(Q)\le\log p`$ and a complex root $`\alpha`$. Equalities at $`\alpha`$ transfer to $`z`$ by Gauss's lemma. In the real and complex embedding coordinates divide coordinate $`i`$ by $`\max(1,|\alpha_i|^{n-1})`$. Distinct native values have scaled maximum-norm distance at least $`M(Q)^{-(n-1)/d}`$. Indeed for their nonzero difference $`F(\alpha)`$ the resultant gives $`|\mathop{\mathrm{lc}}(Q)|^{n-1}\prod_i|F(\alpha_i)|\ge1`$, also for nonmonic $`Q`$. Packing disjoint balls gives $`V\le (1+2nL)^d M(Q)^{n-1}`$. Hence $`\log V\le c(Q)(1+O(\log n/\log L))`$. The field size supplies the cap in (3).

For the lower bound use Gaussian digits of scale $`g=L/n`$ and the stable filtration at $`w=\log L-2\log n`$. At prefix width $`t`$ write $`d_0`$ for the determinant of the low lattice and $`k`$ for the dimension of the high quotient. The Gaussian fiber estimate gives, with $`K=(1-e^{-1/(2e)})^{-1}`$,

```math
       \log V\ge \log d_0+k(w-\log K)-o(1).                             \tag{5}
```

Indeed $`g/e^w=n`$, so the dual low-lattice Gaussian log error is at most $`2n\exp[-n^2/(2e)]`$. The probability of any digit leaving the interval of radius $`L/2`$ is $`O(n e^{-\pi n^2/8})`$ by the Gaussian tail bound, and translating the truncated digits and padding with zeros puts them in the original box. The projected high-lattice bound contributes $`k(w-\log K)`$ as in the fixed-level proof. [Gaussian mass of a fiber and the two projection bounds](the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

At a full low prefix $`d_0=p`$. Otherwise the last equal pair gives (2) and $`\log d_0\ge(n-2k)H(Q)`$. Here $`k=O(\sqrt{\log p})`$ and $`H(Q)=O_D(1)`$. Substitution in (5), using $`k\ge d`$ and $`w-\log K-2H(Q)>0`$, gives $`\log V\ge nH(Q)+d(\log L-O_D(\log n))-o(1)`$. Since $`\log V\ge\log(L+1)`$, these estimates give the relative error in (4).

If $`V\le p^{1-\epsilon}`$ the resulting factor has $`c(Q)\le(1-\epsilon/2)\log p`$ for large $`p`$. Two distinct polynomials of cost at most $`\log p`$ have degrees at most $`\sqrt{\log p}`$ and measures bounded in terms of $`D`$. Writing their resultant as a product of root differences gives

```math
 \log|\mathop{\mathrm{Res}}(P,Q)|
 \le(\deg P)(\deg Q)\log2+(\deg Q)H(P)+(\deg P)H(Q)
 \le(\log 2+o_D(1))\log p .
```

They cannot share a root modulo $`p`$. The elementary symmetric coefficient bound gives $`\|Q\|_\infty\le2^d M(Q)<L`$, and $`d<n`$, so $`Q`$ itself is a difference in the original box. Every nonzero difference $`F`$ there with $`Q\nmid F`$ has $`\log|\mathop{\mathrm{Res}}(Q,F)|\le d\log(nL)+(n-1)H(Q)<\log p`$. It cannot vanish at $`z`$. This proves the gcd assertion. The degree rules out cyclotomic factors under the order cutoff since $`\varphi(\mathrm{ord}_p(z))\gg(\mathrm{ord}_p(z))^{3/4}`$. A factor of measure below two with nonzero constant term is a unit polynomial up to sign.

In fact one obtains all the equalities at much greater width from the same gcd. For each fixed $`0<\eta<1`$, take any positive integers $`m,q`$ satisfying

```math
              m\le(1-\eta)n/u,\qquad q\le L^{(1-\eta)/u}.               \tag{6}
```

At a multiplier with $`u\le1-\epsilon`$, two width-$`m`$ words with digits from zero to $`q`$ agree modulo $`p`$ precisely when their difference is a multiple of $`Q`$. Indeed $`u\ge\log(L+1)/\log p`$ implies $`\log m=O_D(\log n)`$. The nonzero resultant bound is at most $`d\log m+(1-\eta)c(Q)/u<\log p`$ in logarithmic units by (4), uniformly even when $`u\to0`$. Divisibility by $`Q`$ gives the reverse implication directly.

## A finite description when the digit allowance is a fixed power

Fix $`\lambda>0`$ and take $`\log L=(\lambda+o(1))\log p`$. With $`G(Q)=D H(Q)+\lambda\deg Q`$, uniformly at the nonzero multipliers one has

```math
  \frac{\log|L S_n(z)|}{\log p}
  =\min\big(\{1\}\cup\{G(Q):Q(z)=0\bmod p,\ G(Q)\le1\}\big)+o(1).    \tag{7}
```

For $`0<\lambda<1`$ the proof of (5) applies with the same $`g,w`$. The last positive codimension is now bounded in terms of $`\lambda`$, and (2) bounds $`H(Q)`$ in terms of $`D`$. There are only finitely many such primitive polynomials by the coefficient bound. The lower estimate is $`n H(Q)+d\log L-O_{D,\lambda}(\log n)`$ at this pair, and the same norm packing gives the matching upper bound for every marked factor. For $`\lambda\ge1`$ the first digit alone gives the claimed exponent. Minimizing (7) over eligible marks and taking a liminf gives the minimum of one and the costs of all nontorsion sources. Each fixed source splits completely on a positive proportion of primes in every sufficiently large dyad. Primes at which a reduced root has order below the cutoff divide one of the nonzero resultants with $`T^i-1`$ for $`i\le(\log_2(2X))^2`$ on the dyad $`(X,2X]`$. Their log product is $`O_Q((\log X)^4)`$, so their deletion preserves this proportion.

Even **full coverage** has a finite exact test if $`L=\lceil p^\lambda\log(2n)\rceil`$. At every sufficiently large prime a nonzero multiplier misses a residue if and only if it is a root of a polynomial on the fixed list $`G(Q)<1`$. At any listed root the packing bound gives $`o(p)`$ represented residues. Conversely choose the covering level from the proof of (1), so $`w-\lambda\log p\to+\infty`$. At a failure (2) gives $`n H(Q)+k(w-2H(Q))<\log p`$, which implies $`D H(Q)+\lambda d<1`$. Thus even equality is on the covering side. For the eligible multipliers remove cyclotomic polynomials from the list.

In particular the number of eligible multipliers missing a residue has a limiting distribution over primes. Apart from finitely many discriminant and pairwise resultant primes and the density-zero low-order exclusions above, it equals the number of fixed roots of Frobenius on the disjoint union of the roots of the finite nontorsion list. Chebotarev gives exactly the distribution of that count for a uniform element of its splitting-field Galois group. The finite list changes with $`\lambda`$. Equations (1) and (4) leave open a positive lower bound for the least eligible exponent when $`\lambda`$ decreases to zero.

The mean of this limiting distribution has a simpler description. Let $`F_D(\lambda)`$ be the mean number of eligible multipliers missing a residue with this allowance. Each irreducible polynomial supplies a transitive Galois orbit, so Burnside's lemma gives

```math
 F_D(\lambda)=\#\{Q: Q(0)\ne0,\ Q\text{ noncyclotomic},\ D H(Q)+\lambda\deg Q<1\}.
```

This yields a quantitative test for the original gap. Write $`h_{\mathrm M}`$ for the infimum over nontorsion units. If $`D h_{\mathrm M}\ge1`$, the mean is zero at every $`\lambda>0`$, since all nonunits have measure at least two and $`h_{\mathrm M}<\log2`$. If $`D h_{\mathrm M}<1`$, fix any nontorsion unit with minimal polynomial $`P`$, degree $`d`$ and $`D H(P)<1`$. Then

```math
 \liminf_{\lambda\downarrow0}\lambda F_D(\lambda)
                  \ge \frac{1-DH(P)}{d}>0 .
```

Indeed, for each positive integer $`j<(1-DH(P))/(\lambda d)`$, every irreducible factor of $`P(T^j)`$ lies on the list, by $`M(P(T^j))=M(P)`$. The factor lists for different $`j`$ are disjoint. A root $`\beta`$ of $`P(T^j)`$ has absolute logarithmic height $`h_{\mathrm W}(\beta)=h_{\mathrm W}(\alpha)/j`$ for any root $`\alpha`$ of $`P`$, and $`h_{\mathrm W}(\alpha)>0`$. Each $`j`$ therefore supplies at least one distinct polynomial to the mean. Moreover, on primes splitting all these polynomials, all $`d\sum_j j`$ roots occur simultaneously, apart from the low-order exclusions. Thus for every fixed small $`\lambda`$ a positive proportion of primes have at least this many failures. In particular Lehmer's conjecture is equivalent to the existence of a finite $`D`$ with $`\liminf_{\lambda\downarrow0}\lambda F_D(\lambda)=0`$. Controlling the growth of this explicit finite count as $`\lambda\downarrow0`$ is still necessary.

At the original width $`D=1`$, requiring complete coverage at all eligible multipliers would ask too much. Already at $`z=2`$ the represented integers form the interval from zero through $`L(2^n-1)`$, by induction on $`n`$ when $`L\ge1`$. With $`L=\lceil\log\log p\rceil`$ its size is $`p^{\log2+o(1)}`$ and it misses residues at every sufficiently large prime. The order cutoff holds on density-one primes by the same low-order sieve. Lehmer at this width requires a uniform positive exponent for the exceptional multipliers.

Short multiplicative relations among the exceptional multipliers recover the number of underlying algebraic families, with each Galois orbit contributing one half to the prime average in the reciprocal range. At widths from four to five times the natural logarithm, the degree-ten Salem polynomial gives the exact worst digit scale. [Counting unrelated exceptions](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md) · [Explicit digit cutoff](the-exact-digit-cutoff-from-lehmers-degree-ten-polynomial.md)
