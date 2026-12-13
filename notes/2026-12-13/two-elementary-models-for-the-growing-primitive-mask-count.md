# Two elementary models for the growing primitive mask count

The full-mask multinacci construction gives a Poisson or compound Poisson number of growing primitive returns at high-order prime marks. Two further families give exact partition polynomials by other means. [Full-mask construction and its prime sieve](poisson-many-growing-primitive-relations-in-the-full-masked-binary-word.md)

## Every submask on a fixed half of a high-order prime word

Fix $`0<z<1`$, $`\tau>0`$, let $`s\to\infty`$ and choose an odd prime $`b\sim\tau z^{-(s+2)}`$ by the prime number theorem. Put $`n=b(2s+1)`$ and $`\phi=(1+\sqrt5)/2`$. For the source $`\alpha=\phi^{1/b}`$, the $`b`$ classes of indices modulo $`b`$ are independent over $`\mathbb Q(\sqrt5)`$. Indeed $`\phi`$ is the fundamental unit of this real quadratic field, so it is not a $`b`$th power there and the prime-degree binomial $`T^b-\phi`$ is irreducible. In each class keep positions corresponding to

```math
              D=\{0,1,3,5,\ldots,2s-1,2s\}.
```

The kept positions make up $`(s+2)/(2s+1)`$ of the original geometric list. In this class $`\phi^{2s}=1+\sum_{j=0}^{s-1}\phi^{2j+1}`$, by telescoping $`\phi^{2j+2}-\phi^{2j}=\phi^{2j+1}`$. All lower weights are superincreasing, since the sum of those preceding $`\phi^{2j+1}`$ is $`\phi^{2j}`$. Hence the only nonzero ternary returns on the kept class are the two orientations of this whole identity. On *every* submask of these positions the native partition is precisely the independent full-class partition (3) of the linked note, with $`a=s+2`$.

This holds simultaneously on all these submasks for at least a fraction $`1/2-o(1)`$ of the primes in the dyad $`(2^{n-1},2^n)`$. Start with primes splitting in $`\mathbb Q(\sqrt5)`$, and remove those congruent to one modulo $`b`$. The latter are $`o(2^n/n)`$ by the Brun–Titchmarsh inequality since $`b\to\infty`$ and $`\ln b=o(n)`$. Both roots of the quadratic polynomial then have unique $`b`$th roots in the prime field. A nonzero native ternary word on the kept positions has absolute norm at most $`n^{2b}\phi^{n-1}`$, so at most $`O(\ln n)`$ dyadic prime divisors. The number of candidate words is $`3^{b(s+2)}=\exp((\tfrac12\ln3+o(1))n)`$, below the prime count at exponential order. Removing all these prime divisors prevents every extra relation. Removing primes dividing $`N(\phi^j-1)`$ for some $`j\le2^{n/2}/n^2`$ also costs $`o(2^n/n)`$ by the product bound. Both constructed marks then have order above that threshold. Independent $`z`$-retention on the kept positions makes the number of available primitive moves $`\mathop{\mathrm{Bin}}(b,z^{s+2})\Rightarrow\mathop{\mathrm{Poisson}}(\tau)`$.

## The complete ternary partition at a two-prime root of unity

Let $`r,s`$ be distinct primes, and use one full period of a primitive complex $`rs`$th root. The Chinese remainder theorem arranges these powers as $`\xi^i\eta^j`$ with independent primitive $`r`$th and $`s`$th roots. An integral coefficient matrix gives zero precisely when $`c_{ij}=u_i-v_j`$ with integral row and column potentials. To verify this, subtract the potential matrix agreeing with the last row and column. What remains is a linear combination of the $`(r-1)(s-1)`$ integral basis monomials, so vanishes only if all its coefficients vanish.

In a ternary return the maximum minus the minimum of all row and column potentials is at most two. Distinct potentials on opposite sides differ by at most one and those on the same side by at most two. Normalize the least potential to zero. If all rows have the same potential, each column can independently be constant $`0,1,-1`$, of weight zero or $`r`$. Otherwise a range-one potential has $`i`$ high rows with $`1\le i<r`$: each column contributes either $`i`$ or $`r-i`$ to the weight. A range-two potential with nonconstant rows has both extrema on rows and all columns at the intermediate value. The nonconstant row labels then have both signs. Thus the entire signed-return polynomial is

```math
  Z(w)=(1+2w^r)^s+\sum_{i=1}^{r-1}{r\choose i}(w^i+w^{r-i})^s
                    +(1+2w^s)^r-2(1+w^s)^r+1.                         \tag{1}
```

For fixed $`0<z<1/2`$, take $`r\to\infty`$ and primes $`s\sim\tau z^{-r}`$. The difference $`Z(z)-(1+2z^r)^s`$ tends to zero. The middle term is at most $`2^r(z+z^{r-1})^s`$ by convexity in $`i`$ and the final row term is $`O((rz^s)^2e^{2rz^s})`$. Hence with probability tending to one a Bernoulli-$`z`$ mask supports only independent whole columns, each primitive of weight $`r`$, and $`Z(z)\to e^{2\tau}`$. This follows by counting any non-column-constant ternary word as a possible witness, present with probability $`z^{|\mathop{\mathrm{supp}}W|}`$.

At original width $`n=rs`$, the same conclusion holds at every order-$`n`$ root at all but an exponentially small relative fraction of primes $`p\equiv1\pmod n`$ in the dyad. Siegel–Walfisz gives $`\gg2^n/(n\varphi(n))`$ such primes since $`n\asymp\ln p`$. A nonzero native evaluation has norm at most $`n^{\varphi(n)}`$ and hence at most $`O(\ln n)`$ dyadic prime divisors. The mean extra $`z`$-weight at any reducing root is at most $`O(\ln n)(1+2z)^n`$ divided by this prime count. It is exponentially small. This cyclotomic family's mark order equals the width, whereas the fixed-half construction above supplies order greater than $`2^{n/2}/n^2`$.
