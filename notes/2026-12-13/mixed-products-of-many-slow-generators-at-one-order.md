# Mixed products of many slow generators at one order

Let $`A_m(z)`$ be the binary subset sums of $`1,z,\ldots,z^{m-1}`$, set $`m=\lceil\log_2 p\rceil`$, and let $`\sigma`$ be the infimum over nontorsion algebraic units of the limiting binary growth rate in bits per site. Fix $`\epsilon>0`$. On a positive proportion of the primes of each large dyad $`X<p\le2X`$, there is an element $`g`$ of order $`M>\sqrt p`$ with the following properties. Unconditionally one may take $`g`$ to be a reduction of a fixed unit $`\alpha`$. Under GRH for the one-unit residual-index theorem one may instead take $`g`$ primitive with $`g^h`$ a reduction of $`\alpha`$ for a fixed integer $`h`$. Write $`h=1`$ in the unconditional case. [Choice of the unit and the center at exact or primitive order](the-smallest-binary-growth-rate-among-primitive-roots.md)

Write $`Q=\ln X`$. Take a sufficiently small fixed $`0<\rho<1/8`$ and all $`r`$ primes $`\rho Q\le\ell\le2\rho Q`$. They are coprime to $`M`$ on the selected primes. Let $`g_\ell`$ be the unique $`\ell`$th root of $`g`$ in its cyclic subgroup. All the $`g_\ell`$ generate that subgroup and satisfy $`|A_m(g_\ell)|\le p^{\sigma+\epsilon}`$. Nevertheless the box

```math
          z=\prod_\ell g_\ell^{e_\ell},\qquad 0\le e_\ell<\ell
```

has $`D=\prod_\ell\ell=p^{\rho+o(1)}`$ distinct points. At every point with at least two nonzero digits one has

```math
            |A_m(z)|\ge p^{1-2\rho-o(1)}.                                \tag{1}
```

For any fixed number $`j\ge2`$ of nonzero digits the lower bound improves to $`p/(\ln p)^{O_j(1)}`$. It holds also for every one-digit point $`g_\ell^a`$ with $`a\ge a_0`$, for a fixed $`a_0=a_0(\alpha,h)`$. A proportion $`(1+o(1))\varphi(M)/M`$ of the entire box has order exactly $`M`$. All but $`O_{\alpha,h}(r)`$ points, regardless of order, reach every nonzero target by a four-word determinant at the original width $`m`$, with relative error tending to zero for independent fair words. Thus in the primitive case the same box contains $`p^{\rho+o(1)}`$ primitive points with this property. Neither construction establishes $`\sigma>0`$.

## The near-minimizing axes and their native lanes

Choose $`\alpha`$ and a fixed $`J`$ with $`\log_2|A_J(\alpha)|/J\le\sigma+\epsilon/4`$. The center theorem gives the asserted prime proportion and $`h`$. A word at $`g_\ell`$ splits modulo $`h\ell`$ into binary progressions at the reduction of $`\alpha`$. Dividing each into length-$`J`$ blocks and a remainder costs at most $`h\ell(J-1)`$ additional bits in the full word. Choosing $`\rho`$ sufficiently small proves the bound on the axes. The dyadic average number of listed primes dividing $`p-1`$ is $`O(\sum_{\rho Q\le\ell\le2\rho Q}1/(\ell-1))=O_\rho(1/\ln Q)`$ by Brun–Titchmarsh and the prime number theorem. A density-zero deletion therefore makes all axes available. The prime number theorem also gives $`r\sim\rho Q/\ln Q`$ and $`\ln D=(\rho+o(1))Q`$. [Coprime prime indices in a logarithmic interval](../2026-12-09/when-fractional-powers-can-both-have-small-binary-entropy.md)

The rational slope $`\sum e_\ell/\ell=a/b`$ has reduced denominator $`b=\prod_{e_\ell\ne0}\ell`$, since modulo each such prime its cleared numerator has one nonzero term. Each box point satisfies $`z^b=g^a`$. If two points coincide, the difference of their slopes multiplied by $`D`$ is a multiple of $`M`$ of absolute value at most $`rD<M`$. Reducing the resulting equality of integers modulo each prime recovers all digits.

For a nonzero slope take any root $`\beta^{hb}=\alpha_i^a`$ at any conjugate $`\alpha_i`$ of the given unit. Write $`K=\mathbb Q(\alpha_i)`$, $`L=K(\beta)`$, and $`E=K(\beta^b)`$. Write the class of $`\alpha_i`$ modulo torsion in the unit group of $`K`$ as $`t`$ times a primitive vector, $`t\ge1`$. The relative norm of the equation implies $`b\mid t[L:K]`$, since $`(a,b)=1`$. All primes dividing $`b`$ exceed the fixed $`t,h`$ at large dyads. Since $`[E:K]\le h`$, it follows that $`b\mid[L:E]`$ and hence $`[L:E]=b`$. The $`b`$ residue classes of sites at $`\beta`$ therefore lie in independent coefficient directions over $`E`$.

Let $`R=\max_i|\alpha_i|>1`$ and set $`a_0=\lceil h\ln2/\ln R\rceil`$. At $`a\ge a_0`$ a conjugate of $`\beta^b`$ has modulus at least two, so a nonzero signed difference cannot vanish in any lane, by comparison with its highest power. Thus all binary words are distinct natively, at every width. When at least two digits are active, $`a\ge b/\min_{e_\ell\ne0}\ell\ge\rho Q`$ and this conclusion holds automatically.

On any individual axis there is also a finite formula for the smaller digits. At a common place above $`p`$ take $`\theta^h=\alpha_i`$ reading $`g`$ and choose an $`\ell`$th root reading $`g_\ell`$. For $`1\le a<\ell`$, the $`a`$th power of this root again has $`\ell`$ independent lanes now with common multiplier $`\theta^a`$. If $`m=u\ell+v`$ with $`0\le v<\ell`$, put

```math
    R_{\ell,a}=|A_u(\theta^a)|^{\ell-v}|A_{u+1}(\theta^a)|^v .
```

This is the exact native support, and uniformly on the selected primes

```math
       0\le\ln R_{\ell,a}-\ln|A_m(g_\ell^a)|\ll_{\alpha,h,\rho}\ln Q.    \tag{2}
```

Indeed all involved native roots $`\beta`$ on these single axes have degrees $`O_{\alpha,h}(Q)`$ and log measures $`O_{\alpha,h}(Q)`$ by the power rule for absolute height. There are polynomially many of them. For each root and dyadic width choose one word per distinct native endpoint, and draw two uniformly. Every nonzero difference has log absolute norm $`O_{\alpha,h}(Q^2)`$. Summing the probability of a modular merger of different endpoints over dyadic primes, with the maximum over readings at each prime, gives at most a power of $`Q`$. Markov and a union bound give excess collision at most $`Q^C/X`$ simultaneously outside $`o(X/Q)`$ primes for some fixed $`C`$. Cauchy–Schwarz bounds the reduced support below by $`R_{\ell,a}/(1+Q^C R_{\ell,a}/X)`$. Since $`R_{\ell,a}\le2^m\le4X`$, this proves (2). The lengths $`u,u+1`$ stay bounded in terms of $`\rho`$.

## One collision estimate for the entire box

Include widths $`N=m`$ and the two nearest integers bracketing $`(m+5)/2`$. Across a dyad these take only boundedly many values. Let $`\kappa_N(z)`$ be the collision probability of two independent fair words at width $`N`$. For all the natively injective points above with $`j\ge1`$ nonzero digits, the same primes satisfy

```math
    \kappa_N(z)\le 2^{-N}+
              X^{-1} Q^C\binom rj b^2                                   \tag{3}
```

for a fixed $`C`$. To prove this, for a nonzero difference polynomial $`W`$ form the resultant with the monic integer polynomial $`\prod_i(T^{hb}-\alpha_i^a)`$. It is nonzero by native injectivity. Evaluating at the roots, its log absolute size is at most $`dhb\ln(2N)+aN\ln M(\alpha)`$, where $`d=\deg\alpha`$. A merger at any such reading therefore costs a dyadic prime divisor of this integer. For fixed $`b`$ sum over $`1\le a\le jb`$ restricted to the allowed reduced slopes. The total number of dyadic prime divisors with multiplicities across this sum is $`O_{\alpha,h}(Q^3 b^2)`$. Average over random word pairs, omitting the identical event. For each $`j`$ there are $`\binom rj`$ denominators. Dividing their costs by $`b^2\binom rj`$, summing over $`j\le r`$ and applying Markov yields (3) after discarding $`o(X/Q)`$ primes for a large enough $`C`$. This bounds the maximum over every available reading. Since $`2^r=X^{o(1)}`$, (3) proves (1) by Cauchy–Schwarz. For fixed $`j`$ both $`b`$ and $`\binom rj`$ are bounded by powers of $`Q`$.

For a nonzero target $`w`$ the determinant obeys

```math
          p\Pr(AD-BC=w)=1+O(p^{-1/2+4\rho+o(1)}),                       \tag{4}
```

where the four independent word values have law $`\mu`$ at width $`m`$. To see this give each point $`(C,D)`$ weight $`\mu(C)\mu(D)`$. A nonzero row $`(A,B)`$ indexes the line $`AD-BC=w`$ with weight $`\mu(A)\mu(B)`$. This indexing is injective since $`w\ne0`$. Each point lies on $`p+1`$ affine lines and two distinct points share exactly one. Thus the incidence matrix times its transpose on points equals $`pI+\mathbf1\mathbf1^*`$. Subtracting the mean incidence $`1/p`$ bounds the error by $`\sqrt p`$ times the product of the two weight norms, each at most $`\kappa_m(z)`$. The main term is $`(1-\mu(0)^2)/p`$, and $`\mu(0)^2\le\kappa_m(z)`$. Substitution of (3) gives (4). Zero is represented by taking equal columns.

In fact at width $`m+5`$ there is one nonzero row hitting **all** targets. Divide the word into consecutive halves and absorb its nonzero power shift into the second law. For the two collision probabilities $`u_0,u_1`$, (3) gives $`pu_0u_1\le 2^{-5}+o(1)`$, since $`\rho<1/4`$. The fair slope inequality gives a nonzero row whenever $`pu_0u_1<1/10`$. [Fixed row from two fair masks](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#counting-four-fair-words-at-every-target)

## How much of the box has the same exact order

Write $`H_1=\sum e_\ell D/\ell`$ with digits independent and uniform over their full ranges. Order $`M`$ is equivalent to $`(H_1,M)=1`$. For every modulus $`v\le e^{c r}`$ coprime to $`D`$, the distribution of $`H_1\bmod v`$ differs from uniform on any event by $`O(e^{-c r})`$ for a sufficiently small absolute $`c>0`$. Indeed take any nonzero frequency $`k\bmod v`$, put $`R_0`$ equal to the least positive residue of $`kD`$, and let $`v_\ell`$ be a centered representative of $`kD/\ell\bmod v`$. The geometric series for an interval digit bounds its Fourier factor by $`v/(2\ell|v_\ell|)`$, using $`|\sin(\pi v_\ell/v)|\ge2|v_\ell|/v`$. Except when $`|v_\ell|<v/\ell`$, this is at most one half. An exceptional prime divides one of the nonzero integers $`R_0,R_0-v`$, since $`\ell v_\ell\equiv R_0\bmod v`$. These integers have at most $`O(\ln v/\ln(\rho Q))=o(r)`$ such prime divisors in total. The nontrivial Fourier coefficients are thus at most $`2^{-(1-o(1))r}`$. Summing by Fourier inversion proves the assertion.

Let $`T=c' r`$ for sufficiently small absolute $`c'`$, and put $`W=\prod_{q\le T,\ q\mid M}q`$ over primes. Chebyshev's bound gives $`W\le e^{cr/3}`$. The coprimality event modulo $`W`$ has probability $`\varphi(W)/W+O(e^{-c r})`$. For $`T<q\le e^{cr/3}`$ dividing $`M`$, apply the same estimate at $`Wq`$ to the event $`(H_1,W)=1,q\mid H_1`$, obtaining $`\varphi(W)/(qW)+O(e^{-cr})`$. The reciprocal sum over prime divisors of $`M`$ above $`T`$ is $`o(1)`$ uniformly: between $`T\asymp Q/\ln Q`$ and $`Q`$ this follows from the prime number theorem by partial summation, while above $`Q`$ there are at most $`O(Q/\ln Q)`$ prime divisors since $`M\le2X`$. Primes larger than $`e^{cr/3}`$ are at most $`O(Q/r)`$ in number, and each divides $`H_1`$ with probability at most $`1/q+1/(\rho Q)`$ by conditioning on all but one digit. Their combined cost is $`O(1/r)=o(1/\ln Q)`$. Now $`\varphi(W)/W\gg1/\ln Q`$ by Mertens' product estimate. These bounds give the claimed relative asymptotic for $`\varphi(M)/M`$, uniformly in the order.
