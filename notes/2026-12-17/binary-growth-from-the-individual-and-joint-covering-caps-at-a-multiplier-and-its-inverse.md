# Binary growth from two digit covering caps at a multiplier and its inverse

For a prime $`p`$ put $`n=\lceil\log_2 p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of order at least $`n`$. The first cap $`b`$ is the least nonnegative integer $`t`$ such that every residue is a sum $`\sum_{j<n}a_jx^j`$ with integer digits $`0\le a_j\le t`$. The second cap $`B`$ is the least $`t`$ such that every pair of residues is

~~~math
       \left(\sum_{j=0}^{n-1} a_j x^j,\ \sum_{j=0}^{n-1}a_jx^{-j}\right),
                       \qquad 0\le a_j\le t .
~~~

Both readings use the **same** digits. The two coordinate vectors at sites zero and one span the plane when $`x\ne x^{-1}`$, so $`B`$ exists at all sufficiently large eligible primes. Write $`Y_n(x)`$ for the number of ordinary binary subset sums at $`x`$.

**Theorem.** For each fixed $`\sigma,\delta>0`$, at every sufficiently large eligible prime and mark,

~~~math
 b\ge p^\sigma,\quad B\ge b^{2+\delta}
   \quad\Longrightarrow\quad
 \ln Y_n(x)\ge \frac{1-2^{-2\delta/(1+\delta)}}2\, n .                 \tag{1}
~~~

The exponent is independent of $`\sigma`$. There is an exact remaining question about the two covers. Does there exist one $`\delta>0`$ such that, **for every fixed** $`\sigma>0`$, at every sufficiently large eligible prime and mark,

~~~math
                    b\ge p^\sigma,\quad B\ge b^2
                    \quad\Longrightarrow\quad B\ge b^{2+\delta}?       \tag{2}
~~~

This is equivalent to a uniform positive lower bound on the log Mahler measure of nontorsion units. One may also restrict (2) to any set of primes of relative density one. For each fixed $`\sigma`$ some positive $`\delta_\sigma`$ already works. The uniformity in $`\sigma`$ is open.

## Two quotient sizes for one fixed unit

Let $`P`$ be a fixed monic irreducible unit polynomial with $`0<H=\ln M(P)<\ln2`$, degree $`d`$ and $`\nu`$ conjugates of modulus one. Write $`V=n^\nu e^{nH}`$. For every sufficiently large prime with $`P(x)=0`$, the scalar covering cap satisfies $`b\asymp_P (p/V)^{1/d}`$. The same estimate holds with $`n-d`$ sites since shortening by $`d`$ changes $`V`$ by a bounded factor. The scalar cap is unchanged by inversion at any width, by reversing the digits and rescaling the output. [Scalar cap, native volume and rounding](../2026-12-15/the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md#counts-from-a-fixed-polynomial-up-to-the-covering-cap)

If $`P`$ is reciprocal, then

~~~math
                  B\asymp_P(p^2/V)^{1/d}.                               \tag{3}
~~~

To see this write $`O=\mathbb Z[\alpha]`$ for a root $`\alpha`$ of $`P`$, and $`I`$ for the common kernel of the two evaluations from $`O`$ to the residue field at $`x,x^{-1}`$. The quotient is the full plane since the two roots are distinct and the polynomials of degree at most one interpolate two values. Thus $`[O:I]=p^2`$. The ordinary number of native endpoints at cap $`t\ge1`$ is at most $`C_P(t+1)^dV`$ by the scalar volume estimate, giving the lower bound on $`B`$.

For the upper bound use the embedding body $`\mathcal B`$ made of real intervals and complex disks of radii $`r_i=\sum_{j<n}|\alpha_i|^j`$ at the conjugates. Its volume is comparable to $`V`$. The zonotope $`Z=\sum_{j<n}[-1,1]\alpha^j`$ contains $`c_P\mathcal B`$ by summing the images of the first power basis over disjoint blocks of length $`d`$. The embedded lattice of $`I`$ has covolume $`p^2`$ times that of $`O`$. Set $`s=(p^2/V)^{1/d}`$. Minkowski's theorem gives a nonzero $`w\in I`$ in $`C_Ps\mathcal B`$. The vectors $`w,\alpha w,\ldots,\alpha^{d-1}w`$ are a real basis in the embedding space. All belong to $`I`$ and lie in another fixed multiple of $`s\mathcal B`$. Rounding in this basis modulo its integer span supplies a representative of every class of $`O/I`$ in $`C'_P s Z`$.

Each such representative is an integral polynomial value having a real word of width $`n`$ with coefficients bounded by $`C'_P s`$. Subtract the real word from the integral power-basis representative. The difference polynomial is a real multiple of $`P`$. Rounding the cofactor to integer coefficients keeps the width at most $`n`$ and gives an integral word for the same value of height at most $`C'_P s+\|P\|_1/2`$. Translating this signed digit box to nonnegative digits preserves coverage. Since $`s\to\infty`$ this proves (3). [Scalar lattice argument](../2026-12-15/the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md#counts-from-a-fixed-polynomial-up-to-the-covering-cap)

Thus two covers recover the field degree and the volume term, with errors uniform over all the reducing roots of this fixed polynomial,

~~~math
 \frac{\ln p}{\ln(B/b)}=d+O_P(1/\ln p),\qquad
 (\ln p)\frac{\ln(B/b^2)}{\ln(B/b)}
                   =nH+\nu\ln n+O_P(1).
~~~

Indeed $`d\ln(B/b)=\ln p+O_P(1)`$ and $`d\ln(B/b^2)=\ln V+O_P(1)`$. In particular $`\ln B/\ln b\to 2+H/(\ln2-H)`$.

If $`P`$ is nonreciprocal, then $`b\le B\ll_P b`$. Take $`P^*(T)=T^dP(1/T)`$. It is coprime to $`P`$ over the rationals, so at all sufficiently large reducing primes $`P^*(x)`$ and $`P(x^{-1})`$ are nonzero. To reach arbitrary pair coordinates, use an integer polynomial $`P^*W_1+P W_2`$. Choose the two words $`W_1,W_2`$ of width $`n-d`$ independently at $`x,x^{-1}`$ with caps $`O_P(b)`$. The first summand controls the first coordinate and vanishes in the second. The second controls the second and vanishes in the first. The coefficient height and width of the sum are $`O_P(b)`$ and at most $`n`$, respectively. A fixed translation makes its digits nonnegative. Thus $`B\ge b^2`$ eventually excludes this case whenever $`b\ge p^\sigma`$.

## Extracting the finite list and the exponent

Fix $`\sigma>0`$. If $`b\ge p^\sigma`$, the scalar deficit exponent at digit cap one satisfies $`\ln(p/Y_n(x))/\ln b\le1/\sigma`$. The inverse theorem for this exponent supplies a polynomial from a fixed finite list with $`P(x)=0`$ and $`1<M(P)<2`$, at every sufficiently large eligible prime. [Bounded deficit implies bounded degree, equation (1)](../2026-12-15/the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md)

With $`B\ge b^{2+\delta}`$ any such $`P`$ must be reciprocal by the comparison above. The limit of $`\ln B/\ln b`$ excludes each polynomial with $`H<\delta\ln2/(1+\delta)`$ once the prime is sufficiently large. Finiteness makes the exclusion simultaneous. The full binary partition at $`x`$ lifts to that of the native unit: any nonzero difference has absolute norm at most $`n^d e^{(n-1)H}<p`$ eventually. At every width the native binary support has log size at least $`n(1-e^{-2H})/2`$. This gives (1). [Native support estimate](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md)

If $`h=\inf_P\ln M(P)>0`$ over all nontorsion unit minimal polynomials, choose $`0<\delta<h/(\ln2-h)`$, using the degree-ten benchmark to have $`h<\ln2`$. The same finite-list argument gives (2). For a fixed $`\sigma`$ alone use the positive minimum over its finite list, proving the asserted bound with $`\delta_\sigma`$ even without a uniform gap.

Conversely, if $`h=0`$, choose a fixed reciprocal unit with $`0<H<\delta\ln2/(1+\delta)`$ for any proposed $`\delta>0`$. Such reciprocal units exist by Smyth's nonreciprocal gap. Take $`0<\sigma<(1-H/\ln2)/d`$. A positive proportion of primes split completely in its splitting field. The primes at which some root has order less than $`n`$ have density zero there, since they divide the product of the nonzero norms of $`\alpha^j-1`$ for $`1\le j\le\lceil\log_2(2X)\rceil`$ in the prime dyad $`(X,2X]`$, of total log size $`O_P((\ln X)^2)`$. The cap asymptotics give $`b\ge p^\sigma`$ and $`b^2<B<b^{2+\delta}`$ at every sufficiently large remaining prime. This contradicts (2) even after restricting to any density-one set of primes. [Small-measure reciprocity and prime selection](three-close-positions-in-dependent-power-bases.md#boxes-at-the-same-prime-multiplier)
