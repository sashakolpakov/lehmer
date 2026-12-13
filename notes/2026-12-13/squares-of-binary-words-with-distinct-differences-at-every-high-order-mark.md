# Squares of binary words with distinct differences at every high-order mark

Let $`p`$ be a sufficiently large prime, $`n=\lfloor\log_2 p\rfloor`$ and $`\mathop{\rm ord}_p(x)>p^{1/3}`$. There is an absolute $`c>0`$ and a prime stride $`q`$ such that $`q(w-1)<n`$ and the following holds for

```math
             w=\left\lfloor c n\,\frac{(\ln\ln n)^3}{(\ln n)^4}\right\rfloor.
```

Take all binary subset sums on the $`w`$ sites $`1,x^q,\ldots,x^{(w-1)q}`$. Their **squares** form a Sidon set in the additive group $`\mathbb F_p`$. In particular the $`2^w(2^w-1)`$ differences of squares from ordered pairs of distinct binary words are all nonzero and distinct. The theorem holds at every such prime and multiplier without assuming an algebraic lift or a small-measure family. The number of sites obtained is $`o(n)`$.

## The polynomial identity modulo four

Write $`\mathcal B_w`$ for the integer polynomials of degree below $`w`$ with coefficients zero or one. For $`s\ge1`$ put $`k=2^s`$. Even the reductions of $`\{U^k:U\in\mathcal B_w\}`$ modulo four have distinct nonzero ordered differences. To see this, suppose

```math
                  U^k-V^k\equiv A^k-B^k\pmod{4},\qquad U\ne V .
```

Reduce first to the polynomial ring $`\mathbb F_2[T]`$. Frobenius is injective there, so $`A-U\equiv B-V`$ modulo two. Write $`S=A-U`$. Replacing $`B`$ by $`V+S`$ preserves its $`k`$th power modulo four since $`k`$ is even. The only interior coefficient of $`(U+S)^k`$ nonzero modulo four occurs at $`k/2`$, where it equals two modulo four. This follows by repeated squaring from the case $`k=2`$. Substitution in the difference equality and division by two now give

```math
                     S^{k/2}(U-V)^{k/2}=0\quad\text{in }\mathbb F_2[T].
```

The distinct binary lifts $`U,V`$ remain distinct modulo two. The ring is an integral domain, so $`S\equiv0`$ there. Uniqueness of binary coefficient representatives gives $`A=U`$, $`B=V`$. The nonzero difference survives already modulo two. This proves the Sidon property.

Odd prime powers give the same conclusion over the integers. For $`k=\ell^s`$ and odd prime $`\ell`$, an equality of differences modulo $`\ell`$ determines $`U-V`$ by Frobenius and the fact that the three signed digits have distinct residues. Write that nonzero signed polynomial as $`D`$. If the original difference equality holds over the integers, evaluate at a positive integer $`z\ge3`$. Then $`D(z)\ne0`$, and $`v\mapsto(v+D(z))^k-v^k`$ is strictly monotone where both bases are nonnegative. Hence $`V(z)=B(z)`$ and uniqueness of the base-$`z`$ expansion gives the same ordered pair.

## Putting the Sidon set on the original power list

For any fixed finite list of prime powers $`k\ge2`$ the same stride works simultaneously, with $`c`$ depending only on the largest exponent. The bounded-height stride argument supplies a prime $`q`$ with $`q(w-1)<n`$ such that no nonzero integer polynomial of degree at most $`k(w-1)`$ and coefficient one-norm at most $`4w^k`$ vanishes at $`x^q`$. Use that argument with its fixed size parameter $`l=k+1`$, so $`4w^k\le 2n^{k+1}`$ for large $`n`$. This is the polynomial nonvanishing test in its proof. It applies to each $`U^k-V^k-A^k+B^k`$ which is formally nonzero, and to the individual nonzero differences. This transfers the Sidon property to the prime field. All inputs are ordinary endpoints of the one original binary word. [Bounded-height test at the selected stride](../2026-12-12/a-prime-stride-preserving-ordinary-binary-product-tables.md#choosing-a-marked-factor-and-a-degree-preserving-prime)

There is a complementary exact count for a complete power-basis block of a unit. Let $`P`$ be monic irreducible of degree $`d`$, $`R=\mathbb Z[T]/P`$, $`R_2=R/2R`$. The width-$`d`$ binary words give a full set of representatives of $`R_2`$. Write $`P\bmod2=\prod_i P_i^{e_i}`$ with distinct monic irreducibles of degrees $`g_i`$, and put $`s=\sum_i g_i\lfloor e_i/2\rfloor`$. The number of distinct **unit** values of $`U^2-V^2`$ modulo $`4R`$ from this one block is exactly

```math
                         2^{2d-s}\prod_i(1-2^{-g_i}).                    \tag{1}
```

Every such value has precisely $`2^s`$ ordered representations. Indeed for a fixed difference $`z=u-v\in R_2^\times`$, the squares of representatives are independent of their lifts modulo four. The possible values are $`\tilde z^2+2\tilde z\tilde v`$ modulo four. They run once through all $`2^d`$ lifts of $`z^2`$ as $`v`$ runs over $`R_2`$. In $`\mathbb F_2[T]/P_i^{e_i}`$ the square-zero ideal consists of multiples of $`P_i^{\lceil e_i/2\rceil}`$. Thus every nonempty Frobenius fiber has size $`2^s`$, and if its square is a unit the entire fiber consists of units. The Chinese remainder count $`|R_2^\times|=2^d\prod_i(1-2^{-g_i})`$ proves (1). In particular if $`P\bmod2`$ is irreducible every unit of $`R/4R`$ occurs exactly once as an ordered difference. The weaker stride theorem above applies regardless of the availability or factorization of $`P`$.

For a small numerical check, $`2`$ has order $`504`$ modulo $`1009`$. At width three, stride one gives only $`50`$ distinct values from the $`56`$ off-diagonal ordered differences of squares. At stride two the eight endpoints are $`0,1,4,5,16,17,20,21`$, and all $`56`$ off-diagonal differences are distinct and nonzero.
