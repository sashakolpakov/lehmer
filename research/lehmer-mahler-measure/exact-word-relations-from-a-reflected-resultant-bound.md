# Exact word relations from a reflected resultant bound

Fix $`D>0`$, put $`n=\lceil D\log p\rceil`$, and let $`S_n(z)`$ be the subset sums of the first $`n`$ powers of $`z\in\mathbb F_p^\times`$, starting at one. For an integer $`L\ge1`$, write $`V=|L S_n(z)|`$. A return is a nonzero polynomial $`F`$ of degree below $`n`$, with integer coefficients in $`[-L,L]`$, such that $`F(z)=0\bmod p`$. Write $`G`$ for the primitive gcd of all returns, with positive leading coefficient.

For every fixed $`0<\epsilon<1`$ the following holds at **every sufficiently large prime**, uniformly in $`z`$ and $`L`$. Suppose

```math
 \frac{\log V}{\log p}\le
 (1-\epsilon)\frac{\log(L+1)}{\log(L+1)+\tfrac12\log n}.             \tag{1}
```

There are returns, and $`G`$ has exactly one distinct irreducible factor $`Q`$ vanishing at $`z`$ modulo $`p`$. Two original words with digits from zero to $`L`$ coincide at $`z`$ precisely when they coincide at a complex root of $`Q`$. At marks of order at least $`(\log_2 p)^2`$, $`Q`$ is noncyclotomic.

At $`L=\lceil\log\log p\rceil`$ condition (1) permits every fixed coefficient below two in $`\log V\le(2-\eta)\log p\,\log L/\log n`$. The known unconditional lower bound for eligible marks has exponent of order $`(\log\log n/\log n)^3=o(\log L/\log n)`$. Existence of an infinite eligible sequence satisfying (1) at this allowance would imply failure of Lehmer’s conjecture. For $`L=n^{a+o(1)}`$, $`a>0`$, (1) recovers the entire partition below any fixed exponent $`2a/(1+2a)`$, and every fixed exponent below one is allowed once $`\log L/\log n\to\infty`$. [Unconditional lower bound and finite Gaussian certificate](effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md) · [The binary all-prime criterion](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md)

There is a range in which the integer gcd itself is irreducible. For fixed $`0<\delta<1`$, assume $`V\le p^\delta`$ and

```math
 \frac{\log L}{(\log p)^{1/3}(\log\log p)^{2/3}}\longrightarrow\infty .
                                                                    \tag{2}
```

Then $`G=Q`$ at every sufficiently large prime. At the original allowance we also prove exact transfer for every fixed $`\delta<1`$ after deleting $`X^{\delta+o(1)}`$ marked pairs per dyad. [Previous all-prime gcd at a larger allowance](which-multipliers-miss-residues-at-logarithmic-width.md#exact-relations-at-every-exceptionally-small-support)

## Evaluating a bounded word on a full conjugacy class

Let $`Q`$ be any primitive squarefree integer polynomial of degree $`d\ge1`$ with nonzero constant term. Put $`H=\log M(Q)`$. For $`n\ge2`$, an integral polynomial $`F`$ of degree below $`n`$ and coefficient height at most $`L`$ satisfies, if the resultant is nonzero,

```math
 \begin{aligned}
 \log|\mathop{\mathrm{Res}}(Q,F)|
 &\le (n-1)H+d\log L+\tfrac d2\log n
 \\ &\quad+\tfrac d2\log\!\left[C\left(1+\frac nd(\log(2n)+H)\right)\right]
 \end{aligned}                                                       \tag{3}
```

with an absolute $`C`$. To prove this, reflect the roots $`\alpha_i`$ outside the closed unit disk to $`1/\overline{\alpha_i}`$, keep the other roots in place, and call the resulting points $`w_i`$. Write $`U_j=\sum_i w_i^j`$. For $`0<\rho<1`$ the nonzero integer discriminant gives

```math
 \sum_{j\ge1}\frac{\rho^j|U_j|^2}{j}
 \le 2(d-1)H+d\log\frac1{1-\rho}-\tfrac12d(d-1)\log\rho .          \tag{4}
```

Indeed $`|\alpha_i-\alpha_h|\le\max(1,|\alpha_i|)\max(1,|\alpha_h|)|1-w_i\overline{w_h}|`$. Multiply over distinct ordered pairs and use the discriminant, including the leading coefficient. The inequality $`|1-\rho v|\ge\sqrt{\rho}|1-v|`$ for $`|v|\le1`$ accounts for the last term. Add the diagonal terms and expand the logarithm. [Reflected discriminant energy](prime-trace-congruences-and-cyclotomic-residue-spectra.md#fourier-energy-and-integer-differences)

Choose $`\rho=1-1/(2n)`$. In normalized Haar measure on the circle let $`f`$ be the mean of the Poisson kernels at $`\rho w_i`$. By Parseval, (4), and $`\sup_{j\ge1}j\rho^j\ll n`$,

```math
 \int f^2=1+\frac2{d^2}\sum_{j\ge1}\rho^{2j}|U_j|^2
 \le C\left(1+\frac nd(\log(2n)+H)\right).
```

Put $`m=\deg F`$, $`F^*(Z)=Z^m F(1/Z)`$, and on the unit circle put $`W(Z)=\max(|F(Z/\rho)|,|F^*(Z/\rho)|)`$. Parseval gives $`\int W^2\le 2\rho^{-2m}nL^2\ll nL^2`$. At an interior root apply the Poisson majorant for the subharmonic logarithm of $`|F(Z/\rho)|`$ at $`\rho w_i`$. At an exterior root use $`F^*`$ in the same way, recovering the original absolute value by multiplying by $`|\alpha_i|^m`$. Thus the log resultant is at most $`mH+d\int f\log W`$. Jensen applied to $`W^2/f`$ with density $`f`$ gives $`2\int f\log W\le\log\int W^2+\int f\log f`$. The last integral is at most $`\log\int f^2`$, again by Jensen. Absorbing the absolute factors proves (3).

The coefficient $`1/2`$ of $`d\log n`$ is attained to first order among irreducible tests with $`d\asymp n/\log n`$. Take an odd prime $`l`$, $`Q=\Phi_l`$, $`k=\lceil\log l\rceil`$, $`n=kl`$, and $`F=(\sum_{j<k,\ j\ge0} Z^{jl})\sum_{a=1}^{l-1}\chi(a)Z^a`$ with $`\chi`$ the quadratic character modulo $`l`$. Its coefficient height is one. At each primitive $`l`$th root its absolute value is $`k\sqrt l`$: the squared absolute value of the character sum is $`l`$, by summing first over ratios of nonzero residues. Hence the log resultant is $`(l-1)\log(k\sqrt l)=(1/2+o(1))d\log n`$. This example is cyclotomic.

## An auxiliary alphabet at the same multiplier

Take $`J=\lceil(L+1)\sqrt n\rceil`$. The sharp comparison for digit boxes in any abelian group and (1) imply

```math
 \log|J S_n(z)|\le\log V\,\frac{\log(J+1)}{\log(L+1)}
 \le (1-\epsilon+o_D(1))\log p.
```

Use the finite Gaussian certificate for this auxiliary alphabet with tail parameter $`T=2\log n`$. It gives a primitive marked irreducible polynomial $`Q`$ with $`H<1/D`$. The proof works for every nonzero mark when cyclotomic factors are retained. Its degree $`d`$ is positive and

```math
 nH+d\big(\log J-O_D(\log\log n)\big)
 \le (1-\epsilon+o_D(1))\log p .
```

In particular $`d=O_D(n/\log n)`$. Formula (3) now gives a strict upper bound below $`\log p`$ for the log of each nonzero original resultant. Indeed $`\log L+\tfrac12\log n\le\log J`$, and uniformly in these degrees the last term of (3) is $`O_D(n\log\log n/\log n)=o_D(\log p)`$. This follows from monotonicity of $`d\log(1+A/d)`$ in $`d`$. An original return must therefore be divisible by $`Q`$, since a common modular root makes the resultant divisible by $`p`$. The converse follows by Gauss's lemma. The order condition excludes a cyclotomic $`Q`$, since the order has totient greater than $`n`$ at large eligible primes. [Sharp digit-box comparison](sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Gaussian degree and measure certificate, (3)](effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

The number of words $`(L+1)^n`$ exceeds $`V`$ under (1). Trimming leading zero sites from a return preserves it because $`z\ne0`$, so $`G(0)\ne0`$. All $`(L+1)^{\deg G}`$ initial words through degree $`\deg G-1`$ give different residues, since no nonzero difference of smaller degree is divisible by $`G`$. Consequently, writing $`g=\deg G`$,

```math
 g\le\frac{(1-\epsilon)\log p}{\log(L+1)+\tfrac12\log n}.
```

We also need $`H(G)=O_D(1)`$, including when $`L`$ grows quickly. The lattice of width-$`n`$ polynomials divisible by $`G`$ is the lattice of its $`n-g`$ consecutive shifts. Every rank-$`j`$ sublattice has determinant at least $`M(G)^j`$, by the reflected outer factor and a triangular pivot minor. Set $`s=1/D+2+\log K`$ with $`K=(1-e^{-1/(2e)})^{-1}`$. If $`H(G)\ge s`$, scaling this lattice by $`e^{-s}`$ makes it weakly stable. Its Gaussian mass at scale $`e^s`$, on any coset in its span, is at most $`K^{n-g}`$. The perpendicular displacement of any affine fiber can only decrease this bound. The total mass of $`\mathbb Z^n`$ at that scale is at least $`e^{sn}`$. Truncate the digits to a sufficiently large fixed box depending on $`D`$, with one-coordinate survival probability at least $`e^{-1}`$, and translate to digits $`0,\ldots,L_0`$. This gives more than $`p`$ distinct native values modulo $`G`$. If $`L\ge L_0`$ their number is at most $`V`$, since all modular returns in the original box are divisible by $`G`$. If $`L<L_0`$ the original comparison in the additive group $`\mathbb Q[Z]/(G)`$ bounds their log count by $`\log V\log(L_0+1)/\log(L+1)=O_D(\log p/\log n)`$, another contradiction. [Sublattice determinant bound](the-largest-lattice-slope-of-consecutive-polynomial-shifts.md#the-determinant-of-consecutive-shifts) · [Weakly stable Gaussian mass bound](https://arxiv.org/pdf/2610.29238#page=19)

If two distinct marked irreducibles $`Q,R`$ divide $`G`$, their product is separable, has degree $`h\le g`$, and has log measure at most $`H(G)`$. Its discriminant in absolute value is at most $`h^h\exp(2(h-1)H(G))`$ by the Vandermonde row norm bound. The two individual discriminants are nonzero integers. It follows that

```math
 \log|\mathop{\mathrm{Res}}(Q,R)|
 \le\tfrac12 g\log g+O_D(g)\le(1-\epsilon+o_D(1))\log p .
```

This contradicts their common modular root and proves uniqueness among the factors of $`G`$.

An unmarked factor presents a different finite-width question. For example, if $`Q(1)\ne0`$ and $`|Q(1)|>nL`$, every original multiple $`F`$ of $`Q`$ has $`F(1)=0`$, since $`Q(1)`$ divides this integer and $`|F(1)|\le nL`$. More generally a cyclotomic polynomial $`\Phi_m`$ is forced into every such multiple if $`|\mathop{\mathrm{Res}}(Q,\Phi_m)|>(nL)^{\varphi(m)}`$, by taking the norm at a primitive $`m`$th root. This gives a concrete obstruction to identifying a marked factor with the full gcd from partition equality alone.

## When the gcd equals its marked factor

For bounded $`H`$ and squarefree $`Q`$, (4) also gives

```math
          \log\|Q\|_\infty\le H+O_D\big(\sqrt d\log(2d)\big)
          \qquad (H\le1/D).
```

Take $`\rho=1-1/(2d)`$. On the circle, $`|Q(e^{it})|=M(Q)\prod_i|1-w_i e^{-it}|`$. Replacing $`w_i`$ by $`\rho w_i`$ for an upper bound costs at most $`-(d/2)\log\rho`$ in the logarithm. Expanding and applying Cauchy–Schwarz costs at most the square root of (4) times $`\sqrt{\log(1/(1-\rho))}`$. Finally each coefficient is bounded by the supremum of the polynomial on the circle.

Under (2), the right side of (1) can exceed a fixed $`\delta<1`$ by choosing $`\epsilon`$ sufficiently small. The certificate gives $`d=O_D((\log p)/\log L)`$. Consequently $`\sqrt d\log(2d)=o(\log L)`$, so $`Q`$ itself has coefficient height at most $`L`$ and degree below $`n`$. It is an original return. All returns are divisible by it, proving $`G=Q`$ with multiplicity one.

## An extra unmarked factor at actual prime reductions

Write $`\varphi_0=(1+\sqrt5)/2`$. Fix $`D,\delta`$ with $`0<D\log\varphi_0<\delta<1`$. For $`L=\lceil\log\log p\rceil`$, every sufficiently large dyad $`X<p\le2X`$ contains $`X^{1-o(1)}`$ primes with an eligible mark where the full native partition is exact, $`V\le p^\delta`$, and $`G`$ contains **both** its marked Salem factor and $`Z-1`$. The same holds for $`L=\lceil n^a\rceil`$ for every fixed $`0<a<1`$. In that case one can take $`D\log\varphi_0<\delta<2a/(1+2a)`$ by choosing $`D`$ small, so (1) itself allows a reducible gcd. The original-allowance examples here have a fixed measure limit greater than one.

Indeed take the star-like Coxeter tree with arm parameters $`2,m,m+1`$. Brunotte and Thuswaldner factor its Coxeter polynomial as $`R_m=Q_m C_m`$, where $`Q_m`$ is eventually a Salem minimal polynomial and $`C_m`$ is cyclotomic with uniformly bounded orders and multiplicities. Their formula gives $`R_m(1)=2m(m+1)(1/2+1/m+1/(m+1)-1)=-m^2+3m+2`$. The finite possibilities for $`C_m`$ therefore give $`|Q_m(1)|\asymp m^2`$. Also $`d=\deg Q_m=2m+O(1)`$ and $`M(Q_m)\to\varphi_0`$. [Brunotte and Thuswaldner, Coxeter polynomial formula and Theorems 1–2](https://arxiv.org/pdf/1501.05557#page=1)

Choose $`0<\eta<1`$, with $`(1+\eta)(1+a)<2`$ in the power-alphabet case, and take $`m=\lfloor(\log X)^{1/(1+\eta)}\rfloor`$. Put $`K_m=\mathbb Q(\alpha_m)`$ for a root of $`Q_m`$. Its absolute discriminant is at most $`d^d M(Q_m)^{2(d-1)}`$. The effective prime ideal theorem of Thorner and Zaman, applied to the trivial extension $`K_m/K_m`$, gives a relative error $`o(1)`$ at both dyadic endpoints for the main term $`\mathrm{Li}(x)`$, corrected by subtracting $`\mathrm{Li}(x^\beta)`$ if there is an exceptional zero. Indeed the logarithm of the discriminant–conductor parameter is $`O(m\log m)`$ and $`\log X/m\to\infty`$. Their Stark bound gives $`1-\beta\ge\exp(-O(m\log m))`$. In the exceptional case the main term's dyadic increment is comparable to $`X\min(1/\log X,1-\beta)`$, by integrating $`(1-t^{\beta-1})/\log t`$; the cumulative main term at $`2X`$ is bounded by a constant times this increment, by integrating $`1/\log t`$ from $`(2X)^\beta`$ to $`2X`$. Thus there are $`X^{1-o(1)}`$ prime ideals in the dyad, even after the two relative errors. [Thorner and Zaman, Theorems 1.4 and 3.3](https://arxiv.org/pdf/1803.02823#page=3)

Prime ideals of higher residue degree cost $`O(d\sqrt X)`$, and a rational prime accounts for at most $`d`$ degree-one ideals. Small-order reductions may be removed by the nonzero norms of $`\alpha_m^j-1`$ for $`j\le(\log_2(2X))^2`$: each log norm is at most $`d\log2+j\log M(Q_m)`$, so the total deletion is polynomial in $`\log X`$. This leaves the asserted number of primes with eligible roots. Here $`d\log(nL)=o(\log p)`$; thus the elementary resultant bound $`d\log(nL)+n\log M(Q_m)<\log p`$ proves exact transfer. Native norm packing bounds $`V`$ by $`(1+2nL)^d M(Q_m)^{n-1}\le p^{D\log\varphi_0+o(1)}`$. There are returns since $`(L+1)^n>V`$. Finally $`|Q_m(1)|>nL`$, which forces the extra unmarked factor $`Z-1`$. [Native norm packing, including the leading coefficient](which-multipliers-miss-residues-at-logarithmic-width.md#exact-relations-at-every-exceptionally-small-support)

For **every** fixed $`a>0`$ there are examples under (1) with $`L=\lceil n^a\rceil`$ and a suitable fixed $`D>0`$. Choose an integer $`s\ge3`$ with $`s>1+a`$ and use $`s`$ consecutive arm parameters $`m,m+1,\ldots,m+s-1`$. The numerator $`(Z-1)^s R_m(Z)`$ is the specialization $`F(Z,Z^m)`$ of

```math
 F(Z,Y)=(Z+1-s)\prod_{i=0}^{s-1}(YZ^i-1)
       +(Z-1)\sum_{i=0}^{s-1}\prod_{j\ne i}(YZ^j-1).
```

Here $`F(1,Y)=(2-s)(Y-1)^s`$. Any nonvertical primitive torsion binomial dividing $`F`$ would have the form $`Z^uY^v-\xi`$ in the Laurent ring. Its fiber over $`Z=1`$ forces $`|v|=1`$ and $`\xi=1`$, so it would give the graph $`Y=Z^k`$ for some integer $`k`$. If $`k+i=0`$ for one index, the corresponding single term of the sum survives and is nonzero. Otherwise divide $`F(Z,Z^k)`$ by $`Z\prod_i(Z^{k+i}-1)`$ and let $`Z\to+\infty`$. The limit is one minus the number of negative $`k+i`$. Exactly one negative is impossible among these consecutive nonzero integers. Thus only vertical torsion components are possible. Off those components the curve has only finitely many torsion points. It follows that all cyclotomic factors in the specializations have bounded orders. Their multiplicities are bounded as well: a nonzero polynomial with $`b`$ nonzero terms has order of vanishing at most $`b-1`$ at any nonzero point, by the Vandermonde matrix of its exponents. Here $`b`$ is bounded in terms of $`s`$. [Beukers and Smyth, theorem on cyclotomic points of a plane curve](https://webhomes.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7)

The general Coxeter factorization now gives a Salem factor $`Q_m`$ of degree $`sm+O_s(1)`$. For real $`Z>1`$, the quotient $`F(Z,Z^m)/\prod_i(Z^{m+i}-1)`$ tends locally uniformly to $`Z+1-s`$, showing that $`M(Q_m)\to s-1`$. At one, $`R_m(1)=\prod_i(m+i)\big(2-s+\sum_i1/(m+i)\big)`$, so $`|Q_m(1)|\asymp_s m^s`$. Choose $`\eta>0`$ with $`(1+\eta)(1+a)<s`$. The preceding prime-ideal argument gives $`X^{1-o(1)}`$ eligible root primes on every large dyad, with $`nL=o(m^s)`$, exact native partition, and $`V\le p^{D\log(s-1)+o(1)}`$. Choose $`D\log(s-1)<\delta<2a/(1+2a)`$. These marks satisfy (1) and their gcd contains both $`Q_m`$ and $`Z-1`$. [General Coxeter factorization (1.1)](https://arxiv.org/pdf/1501.05557#page=1)

A finite example satisfies (1) at the original allowance. Take $`p=2^{1279}-1`$, $`D=1/12`$, hence $`n=74`$ and $`L=7`$. For arm parameters $`9,10,11,12`$, put $`Q=R/((Z+1)(Z^2+Z+1))`$. This is irreducible of degree 36, $`Q(1)=-3197`$, and $`(Z-1)^3Q`$ has coefficient height four. Its two roots modulo $`p`$ are reciprocal and have order exceeding $`1279^2`$. The real root greater than one is below three since the displayed Coxeter numerator is positive on $`[3,\infty)`$. Thus $`M(Q)<3`$. The elementary resultant bound gives exact transfer, and $`1037^{36}3^{73}<p^{3/8}`$ gives $`V<p^{3/8}`$. Condition (1) holds with $`\epsilon=1/5`$. The explicit return $`(Z-1)^3Q`$ and the inequality $`3197>74\cdot7`$ certify that every return has both factors. The finite factorization and order test can be replayed in PARI/GP.

```gp
p=2^1279-1; v=[9,10,11,12]; A=prod(i=1,4,(x^v[i]-1)/(x-1));
R=(x-3)*A+sum(i=1,4,A*(x-1)/(x^v[i]-1));
Q=simplify(R/((x+1)*(x^2+x+1))); roots=polrootsmod(Q,p);
print([polisirreducible(Q),poldegree(Q),subst(Q,x,1),vecmax(abs(Vec((x-1)^3*Q))),#roots]);
z=lift(roots[1]); t=1; hit=0; for(j=1,1279^2,t=t*z%p;if(t==1,hit=j;break));
print([hit,1037^(36*8)*3^(73*8)<p^3]);
```

The two output vectors are $`[1,36,-3197,4,2]`$ and $`[0,1]`$.

## Exact partitions on almost all primes at the original allowance

Now fix $`0<\delta<1`$ and $`L=\lceil\log\log p\rceil`$. On $`X<p\le2X`$, outside $`X^{\delta+o(1)}`$ pairs $`(p,z)`$, the nonzero marks with $`V\le p^\delta`$ are exactly the disjoint reduced root sets of the primitive irreducibles of nonzero constant term with **native** support at most $`p^\delta`$. At each such root the full original partition agrees with the native one. Apply the finite Gaussian certificate at $`L`$ itself with $`T=\sqrt{\log L}`$. The possible modular labels have degree $`O_{D,\delta}(\log X/\log L)`$ and height $`H\le1/D`$. Include also every possible native label of support at most $`p^\delta`$. Its degree satisfies the same bound by independence of its first $`d`$ digits, as $`(L+1)^n>p^\delta`$. The fixed-scale native Gaussian argument for $`G`$ applies to this single polynomial, giving $`H\le s=1/D+2+\log K`$ since $`L\ge L_0(D)`$ eventually. Thus all labels lie in a common pool with this fixed measure cap and the stated degree bound. Dubickas–Konyagin gives $`X^{o(1)}`$ polynomials in this pool, including cyclotomics. There are $`O_D(1)`$ possible widths and alphabet sizes on the dyad. [Counting the polynomials](effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#counting-the-polynomials-and-their-marked-roots)

Put $`Y=(2X)^\delta`$. For each label $`Q`$ and width choose the first prefix where native support exceeds $`2Y`$, or the full width if there is no such prefix. In the crossing case sample two native values uniformly from the distinct values at this prefix, retaining one word per value. At a marked reduction of support at most $`p^\delta`$, the probability of a collision of distinct native values is at least $`1/Y-1/(2Y)`$. For each unequal pair its nonzero difference resultant has log absolute value at most $`d\log(nL)+nH=O_D(\log X\log n)`$. It has only $`O_D(\log n)`$ dyadic prime divisors and each prime has at most $`d`$ marked roots. Averaging over pairs costs $`X^{\delta+o(1)}`$ exceptional prime–mark incidences after summing over all labels.

For labels that never cross, the native signed difference set has size at most $`(2Y)^{\log(2L+1)/\log(L+1)}=X^{\delta+o(1)}`$ by digit comparison and central symmetry. One representative for each nonzero native difference has the same resultant budget as above, so all original equalities now transfer in both directions after the stated deletion. Finally each pair of distinct labels shares a reduction only at a divisor of its resultant. The degree and height bounds give log absolute resultant $`O_D((\log X)^2)`$, so deleting all such overlapping incidences costs $`X^{o(1)}`$. Filtering by the actual native cutoff gives both inclusions: every surviving small modular support equals its label's native support, and every reduced root of a qualifying native label has support bounded by that native count. Omitting the underlying rational primes leaves a density-one set on which the conclusion holds simultaneously at all marks of small support.
