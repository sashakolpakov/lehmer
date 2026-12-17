# Dense signed relations counted by binary partitions in a prime cycle

Let $`q`$ be prime, $`n=\lceil\log_2q\rceil`$, and let $`Y_n(x)`$ count the distinct ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_q`$. A signed relation is a nonzero integer polynomial $`W`$ with coefficients in $`\{-1,0,1\}`$ and $`W(x)=0\bmod q`$. Remove the initial power of $`T`$ and normalize the leading coefficient to one. Its degree after this operation is its span.

**One witness, of arbitrary weight.** There is an absolute $`s>0`$ with the following property. Fix $`0<\gamma<1`$ and put $`Q=2^{n-1}`$. Apart from at most $`Q^{\gamma^2+o(1)}`$ primes $`Q<q<2Q`$, the following holds simultaneously for every $`x`$ of order at least $`n`$. If there is even one signed relation of span at most $`2^{\gamma\sqrt n}`$ all of whose roots modulo three have power-of-two order, then

~~~math
                Y_n(x)\ge e^{sn},\qquad
                \max_y\Pr\left(\sum_{i\lt n}B_i x^i=y\right)\le e^{-sn}
~~~

for independent fair bits $`B_i`$. The rate $`s`$ is independent of $`\gamma`$. For span at most $`Cn`$ there are at most $`\exp(O_C(n/\ln n))`$ exceptional primes in the dyad. An estimate at every prime is given below. The proof uses the measured gap for all multiplicities and counts the possible *entire signed words* by an exact generating function. It allows all their coefficients to be nonzero. [Uniform height gap for the residual family](a-measure-gap-for-residual-orders-supported-on-finitely-many-primes.md)

**At every prime**, a second conclusion uses the proportion of ordinary colliding pairs with a specified residual factor. For example, if $`e^{-o(n)}`$ of the colliding pairs have a nonzero difference whose nonzero roots modulo three all have order at most $`n`$ after removing the entire power of two from each order, then $`Y_n(x)\ge2^{n-o(n)}`$. This assertion holds for every multiplier. The last section also allows a positive fraction of roots outside the specified orders.

## The generating function and its dilation

Let $`A_k`$ count monic polynomials of degree $`k`$ over $`\mathbb F_3`$ having nonzero constant coefficient and all roots of power-of-two order. Every such polynomial has exactly one normalized signed lift, since $`-1,0,1`$ are distinct and exhaustive residues modulo three. Frobenius has one orbit on each of the exact orders $`1,2,4`$, of sizes $`1,1,2`$. On primitive roots of order $`2^a`$ for $`a\ge3`$ it has two orbits of size $`2^{a-2}`$. Indeed $`v_2(3^{2^j}-1)=j+2`$ for $`j\ge1`$ by repeated squaring. Each orbit gives one irreducible factor of degree its size, and its multiplicity is arbitrary. Consequently

~~~math
  A(z)=\sum_{k\ge0} A_kz^k
      =\frac1{1-z^2}\prod_{j\ge0}(1-z^{2^j})^{-2},
  \qquad
  (1-z)^2 A(z)=(1+z^2)A(z^2).                                         \tag{1}
~~~

Thus the count comes from two copies of the binary partition generating function and one extra part of size two. The characteristic-zero signed coefficients of the lift need not factor the same way. [Classical binary partition asymptotics, de Bruijn](https://pure.tue.nl/ws/files/4342300/597482.pdf)

For $`D\ge3`$ and $`C(D)=\sum_{k\le D}A_k`$, elementary bounds give

~~~math
 \ln C(D)=\frac{(\ln D)^2}{\ln2}+O(\ln D\ln\ln(3D)),\qquad
 \ln C(D)\le\frac{(\ln D)^2}{\ln2}+O(\ln D).                           \tag{2}
~~~

For the upper bound each of the two multiplicities at $`2^j\le D`$ has at most $`1+\lfloor D/2^j\rfloor`$ choices. The extra part costs at most another $`D+1`$. Summing logarithms gives the second inequality. For the lower bound take $`J=\lfloor\log_2(D/(4(1+\log_2 D)))\rfloor`$ for large $`D`$. Independently choose each of the two multiplicities for $`0\le j\le J`$ up to $`\lfloor D/(2(J+1)2^j)\rfloor`$. Every choice costs degree at most $`D`$, and summing their log counts gives the lower side of (2).

The dilation determines the growth at the real cusp.

~~~math
             \ln A(e^{-t})=\frac{\ln^2(1/t)}{\ln2}
                                  +O(\ln(1/t))\qquad(t\downarrow0).
~~~

For $`t2^j\le1`$ each log Euler factor before doubling is $`\ln(1/(t2^j))+O(t2^j)`$, and the remaining tail is bounded. A nonzero scalar modular form of fixed weight, meromorphic at the cusp zero on a finite-index subgroup, has log modulus on that radius of the form $`a/t+b\ln t+O(1)`$ by its cusp expansion. A leading power of $`z`$ does not change the mismatch. Here the exact dilation (1) supplies the counting bound needed at the prime.

## Why one relation suffices outside the exceptional primes

Use $`a_n(x)=-\ln\max_y\Pr(\sum B_ix^i=y)`$. At any eligible mark with $`a_n(x)\le ns`$ for small fixed $`s>0`$, the finite-prime inverse theorem supplies a nontorsion monic irreducible unit polynomial $`P`$ vanishing at $`x`$. Its degree is $`O(n)`$ and $`H(P)=\ln M(P)\le C_0s`$ for an absolute $`C_0`$. Across the whole dyad the number of possible $`P`$ is at most $`\exp(O(n/\ln n))`$, by the bounded-measure polynomial count. [Inverse theorem and polynomial count](how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

Every nontorsion unit factor of any of the counted $`W`$ belongs to the residual power-of-two family and hence has $`H\ge h_0`$ for a fixed $`h_0>0`$. The general smooth-order theorem covers nonreciprocal factors as well. Fix $`s`$ small enough that $`C_0s<h_0`$. Then $`P`$ cannot divide $`W`$. Their nonzero integral resultant satisfies

~~~math
       \ln|\mathrm{Res}(P,W)|\le (\deg P)\ln(D+1)+D H(P).
~~~

This follows by bounding $`|W(\alpha)|`$ at each conjugate by $`(D+1)\max(1,|\alpha|)^D`$. Each prime with a common root divides this resultant. In fact each distinct common root over a given prime contributes separately to its valuation, by the nullity of multiplication by $`W`$ modulo $`P`$ and Smith normal form. Summing the log bound over all pairs $`P,W`$ and dividing by $`\ln Q`$ bounds the number of exceptional pairs $`(q,x)`$ by

~~~math
     \exp\left(\frac{(\ln D)^2}{\ln2}
                         +O(n/\ln n+\ln(2D))\right).                    \tag{3}
~~~

Substitution of the stated spans proves both bounds. Since the largest atom is at least $`1/Y_n(x)`$, the estimate on that atom proves the support bound.

For any fixed auxiliary prime $`\ell\ge3`$ and any fixed nonempty set $`S`$ of primes different from $`\ell`$, the same argument works when all residual orders are supported on $`S`$. An irreducible of exact root order $`r`$ has degree $`\mathop{\mathrm{ord}}_r(\ell)\gg_{\ell,S} r`$ in this family. Indeed for each $`s^v\parallel r`$, the $`s`$-part of the order modulo $`s^v`$ is at least $`s^{v-c_s}`$ for a fixed $`c_s`$, by binomial lifting at $`s`$, using the square of $`\ell`$ for $`s=2`$. Taking the least common multiple over $`s`$ preserves the product of these lower bounds for distinct primes. Thus each admissible order contributes $`O_{\ell,S}(1)`$ irreducibles, and there are $`O_{\ell,S}((1+\ln D)^{|S|})`$ orders up to the degree cutoff. Arbitrary multiplicities give a log count $`O_{\ell,S}((1+\ln D)^{|S|+1})`$. Since the signed alphabet still injects modulo $`\ell`$, this bounds the number of signed hosts. In particular spans with $`\ln(2D)=o(n^{1/(|S|+1)})`$ give at most $`Q^{o(1)}`$ exceptional primes.

## The bound for one dense relation at every prime

If the span is at most $`Cn`$ and all residual orders are supported on the fixed set $`S`$, a single signed relation gives at every sufficiently large eligible prime

~~~math
       \frac{a_n(x)}n\ \gg_{\ell,S,C}
       \ \frac{(\ln\ln n)^{3/2}}{\ln n\,\sqrt{\ln\ln\ln n}} .             \tag{4}
~~~

Put $`s=a_n(x)/n`$. Rates above a fixed small constant suffice. For smaller rates the marked polynomial has degree at most $`C_1 ns/F(\ln(1/s))`$, with $`F(v)=v^{3/2}/\sqrt{\ln v}`$ and $`H(P)\le C_0s`$. Take the cutoff small enough that $`P`$ cannot divide $`W`$ and $`CC_0s<(\ln2)/4`$. Since $`q`$ divides the resultant,

~~~math
      \ln q\le C_1 ns\,\ln(Cn+1)/F(\ln(1/s))+CC_0 n s.
~~~

For $`s\le1/\sqrt{\ln n}`$ we have $`\ln(1/s)\ge(\ln\ln n)/2`$, and (4) follows by monotonicity of $`F`$ in this range. For larger $`s`$ the bound already holds. [Degree estimate at the observed rate](how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

## Many differences at one pivot, with orders beyond the degree

Fix any auxiliary prime $`\ell`$ and a finite set $`S`$ of other primes. Let $`1\le X_n\le n^{1+o(1)}`$. Call a nonzero residual root eligible here when its multiplicative order, after removing all prime powers supported on $`S`$, is at most $`X_n`$. For a nonzero word difference $`F=u-v`$ define $`k(F)`$ as the degree contributed by its **ineligible nonzero roots** modulo $`\ell`$, counted with multiplicity. Put $`k(0)=0`$. For every fixed pivot $`u\in\{0,1\}^n`$ and every $`0\le k\le n`$,

~~~math
       \#\{v\in\{0,1\}^n:k(u-v)\le k\}\ \le\ 2^{k+o(n)} .              \tag{5}
~~~

The error is uniform in the pivot and in $`k`$. Neither the ambient prime nor the multiplier enters this lemma.

Let $`I_j`$ count eligible monic irreducibles of degree $`j`$ over $`\mathbb F_\ell`$. We have $`I_j\le\ell^j`$ and $`I_j\le X_n\exp(o_{\ell,S}(j))`$ up to a fixed constant. Indeed their roots lie in the group of order $`N=\ell^j-1`$. Its $`S`$-part is at most $`C_{\ell,S}j`$ by prime-power lifting. There are at most $`\tau(N)`$ choices of the prime-to-$`S`$ order $`b\le X_n`$. For fixed $`b`$ there are at most $`\varphi(b)C_{\ell,S}j`$ choices of the element by the direct product decomposition of this cyclic group. Also $`\tau(\ell^j-1)=\exp(o_\ell(j))`$. For each $`\varepsilon>0`$ the elementary bound $`\tau(m)\le C_\varepsilon m^\varepsilon`$ follows by bounding each prime-power divisor count, with constants needed at only finitely many small primes.

There are $`\exp(o(n))`$ monic polynomials of degree at most $`n`$ built entirely from the eligible irreducibles, allowing repetitions. For fixed $`a>0`$, the logarithm of their full Euler product at $`e^{-a}`$ is at most $`(1-e^{-a})^{-1}\sum_j I_je^{-aj}`$. Up to $`j=(\ln n)/(2\ln\ell)`$ the sum is $`O_\ell(\sqrt n)`$. Above that cutoff the second bound on $`I_j`$ makes the sum $`O_{a,\ell,S}(X_n n^{-a/(4\ln\ell)})=o(n)`$. The count is at most the product times $`e^{an}`$. Taking $`a>0`$ arbitrarily small proves the claim.

Over $`\mathbb F_\ell`$ every nonzero $`F`$ with $`k(F)\le k`$ lies in a subspace

~~~math
                     T^h G(T)\{V:\deg V\le k\},
~~~

where $`G`$ is one of those monic polynomials and $`0\le h<n`$ accounts for zeros at zero. Intersect with the space of polynomials of degree below $`n`$ if necessary. There are at most $`n\exp(o(n))`$ subspaces and each has dimension at most $`k+1`$. In each, some set of at most $`k+1`$ coefficient coordinates determines a vector uniquely, by row reduction. In the translated binary cube $`u-\{0,1\}^n`$ each coordinate has two distinct residues, also when $`\ell=2`$. Thus each subspace supplies at most $`2^{k+1}`$ words. Adding the zero difference proves (5).

For a largest fiber of $`v\mapsto v(x)`$ let $`\pi_u(k)`$ be the proportion of its words with $`k(u-v)\le k`$, for any pivot $`u`$ in that fiber. The largest fiber has at least $`2^n/Y_n(x)`$ words, so

~~~math
                   Y_n(x)\ \ge\ \pi_u(k)\,2^{n-k-o(n)} .                \tag{6}
~~~

The same bound holds for the conditional proportion among two independent fair words given $`u(x)=v(x)`$. Sum (5) over all pivots, divide by $`2^{2n}`$, and use $`\Pr(u(x)=v(x))\ge1/Y_n(x)`$. Along any sequence with $`Y_n(x)=e^{o(n)}`$, at every pivot in a largest fiber, all but an exponentially small fraction of differences have more than $`(1-\epsilon)n`$ degrees in ineligible roots, for any fixed $`0<\epsilon<1`$. Taking $`k=0`$ proves the near-maximal growth statement above. The estimate does not guarantee a pivot with many eligible differences, and the single-witness theorem still permits exceptional primes.
