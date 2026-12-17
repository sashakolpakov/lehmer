# How many root multiplicities can lag behind the native collision gcd?

At a prime $`p`$ let $`n=\lceil\log_2 p\rceil`$, fix $`x\in\mathbb F_p^\times`$, and let $`Y_n(x)`$ count the distinct ordinary binary sums of its first $`n`$ powers. For each width $`t`$ with a nonzero collision, take all the nonzero differences of two $`t`$-bit words that agree at $`x`$. Strip each initial power of $`T`$ and normalize its leading sign. Write $`D_t`$ for the monic gcd of these signed polynomials over the rationals and $`Q_t`$ for their monic gcd modulo $`p`$. All the normalized words and their rational gcd are monic unit polynomials. The two gcds form divisibility-decreasing sequences in their respective fields, and $`\bar D_t\mid Q_t`$. Multiplicities below are over $`\overline{\mathbb F}_p`$.

Fix $`m`$ with a nonzero collision, $`m\le n`$. Define

~~~math
 B_{m,n}=\#\{(y,j):\ y\ne0,\quad 1\le j\le\mathrm{mult}_y(\bar D_m),
   \quad \mathrm{mult}_y(\bar D_t)\lt j\le\mathrm{mult}_y(Q_t)
              \text{ for some }m\le t\le n\}.
~~~

This counts each pair of a root and a positive multiplicity level just once across the entire interval. A counted level was present in the native reduction at the starting width. It survives in the prime-field gcd after it has disappeared from the native reduction.

**Theorem.** Put $`d=\deg D_m`$, $`H=\log M(D_m)`$, and $`K=\sum_z \mathrm{mult}_z(D_m)^2`$ over its distinct complex roots. With an absolute implied constant,

~~~math
 B_{m,n}\ll
 \frac{d\log(2+d)+dH+K\log(2n)+nH}{\log p}.                           \tag{1}
~~~

In particular, at $`m=\lceil n/2\rceil`$ let $`h=(\log Y_n(x))/n`$. For all sufficiently small $`h`$, there is a collision at $`m`$ and

~~~math
                 B_{m,n}\ll h+\frac{h\log(2n)}{\log(2+1/h)}.            \tag{2}
~~~

Thus $`B_{m,n}\ge\kappa\log(2n)`$ for fixed $`\kappa>0`$ implies $`Y_n(x)\ge\exp(c_\kappa n)`$ for all sufficiently large primes. Even $`B_{m,n}\ge1`$ implies $`\log Y_n(x)\gg n\log\log n/\log n`$. The relevant widths and affected roots may differ for every level. The scalar mark itself can be used: if $`\bar D_m(x)=0`$ whereas $`\bar D_t(x)\ne0`$ at a later width, the level $`(x,1)`$ is counted since $`Q_t(x)=0`$ always.

## Charging a level at its first loss

For each irreducible factor $`P_i`$ of $`D_m`$ put $`a_i=v_{P_i}(D_m)`$, $`d_i=\deg P_i`$, and $`H_i=\log M(P_i)`$. The constant case gives $`B_{m,n}=0`$. Assign each root $`y`$ of $`\bar D_m`$ to a factor reducing to zero there with $`a_i`$ maximal. The sum over $`y`$ of its multiplicity in $`\bar D_m`$ in excess of the assigned $`a_i`$ is at most

~~~math
                   \frac{d\log(2+d)+2dH}{\log p}.
~~~

Indeed the squarefree layers $`\prod_{a_i\ge j}P_i`$ have total degree $`d`$. Each layer of degree $`s`$ loses at most $`v_p(\mathrm{disc})`$ distinct roots upon reduction, by the kernel dimension of multiplication by its derivative. The absolute discriminant is bounded by $`s^s M(D_m)^{2s-2}`$. Adding the losses gives exactly the stated excess before the bound. This charges all possible levels above the assigned exponent, whether they eventually lag or not. [Squarefree layers and discriminants](which-roots-can-occur-in-a-typical-collision-of-ordinary-prime-words.md#bounding-the-effect-of-reduction-on-root-multiplicities)

For $`1\le j\le a_i`$, let $`t_{i,j}`$ be the **first** width at least $`m`$ with $`v_{P_i}(D_t)<j`$, if there is one. Choose a normalized signed collision $`F`$ there with $`\ell=v_{P_i}(F)=v_{P_i}(D_{t_{i,j}})<j`$. Both the width and the witness can be fixed using only the rational factor $`P_i`$ and the level $`j`$, uniformly for every residue root assigned to it.

If the level $`(y,j)`$ assigned to $`P_i`$ is counted at width $`t`$, the rational cutoff satisfies $`t_{i,j}\le t`$. Otherwise $`\bar P_i^j`$ would still divide $`\bar D_t`$. Since $`Q_t\mid Q_{t_{i,j}}`$, the witness $`F`$ already vanishes modulo $`p`$ to order at least $`j`$ at $`y`$ at that first width. Consequently its $`\ell`$th Hasse derivative $`F^{[\ell]}`$ vanishes there. At a complex root $`\alpha`$ of $`P_i`$ this derivative is nonzero, by the exact multiplicity in $`F`$. Its integral norm has logarithmic absolute value at most

~~~math
                    j d_i\log(2n)+nH_i.
~~~

In fact $`F`$ has signed coefficients and degree below $`n`$, and $`\sum_{k<n}\binom{k}{\ell}\le n^{\ell+1}`$. At each embedding one pays additionally at most $`n\log^+|\alpha|`$. Multiplication by $`F^{[\ell]}`$ in $`\mathbb Z[T]/P_i`$ has this nonzero determinant. Each distinct common residue root of $`\bar P_i`$ and $`\overline{F^{[\ell]}}`$ contributes to its kernel dimension after extending the field, so the number of assigned $`y`$ at this level is bounded by the displayed quantity divided by $`\log p`$. Summing over $`i,j`$ costs at most $`K\log(2n)+nH`$ in the numerator since $`\sum_i d_i a_i^2=K`$ and $`\sum_i a_i H_i=H`$. This proves (1).

At the middle width, small $`h`$ precludes injectivity by $`Y_m\le Y_n`$. All scalar collisions there lift to $`D_m`$, so the logarithm of the number of native residues is at most $`nh`$. The native largest-atom bound at width $`m`$ gives $`mI(H)\le nh`$, with $`I`$ increasing and $`I(v)=v+O(v^2)`$ at zero. Thus $`H=O(h)`$. The native collision-entropy inequality gives $`K\log(1+m/K)\ll nh`$, hence $`K\ll nh/\log(2+1/h)`$ for small $`h`$. Indeed this first implies $`K<m`$ and $`K\ll nh`$ and then gives the sharper denominator. Use $`d\le K`$, $`d<m`$, and $`\log p\asymp n`$ in (1) to obtain (2). Its right side is less than one if $`h<c\log\log n/\log n`$ for a sufficiently small absolute $`c`$ and all sufficiently large $`n`$. [Native largest-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Native multiplicity bound](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md)

## A single witness on an arithmetic progression

Retain the middle width $`m`$ and an irreducible $`P_i\mid D_m`$. Take any nonzero signed polynomial of degree below $`n`$ whose support lies in $`s\ge2`$ consecutive sites of one arithmetic progression. Write it as $`F(T)=T^uA(T^b)`$ with $`\deg A<s`$, $`b\ge1`$, $`b\deg A<n`$. For a monomial there is no nonzero root and the assertions are immediate; otherwise $`b<p`$ at the original width. Let $`\ell=v_{P_i}(F)`$. If any nonzero root $`y`$ of $`\bar P_i`$ has multiplicity in $`\bar F`$ strictly greater than $`\ell`$, then

~~~math
 \log p\le d_i\log\binom{s}{\ell+1}+nH_i
       \le d_i\min\{s\log 2,(\ell+1)\log s\}+nH_i .                   \tag{3}
~~~

Indeed the power map $`T\mapsto T^b`$ is unramified at $`\alpha`$ and $`y`$ in the two characteristics. Thus $`A^{[\ell]}(\alpha^b)\ne0`$ and $`A^{[\ell]}(y^b)=0`$ modulo $`p`$. The norm of the former is divisible by $`p`$ using the same integral multiplication determinant. Its coefficient cost at each conjugate is at most $`\sum_{k<s}\binom{k}{\ell}=\binom{s}{\ell+1}`$. The growth from powers of a conjugate of $`\alpha`$ costs at most $`nH_i`$ in total.

With $`\ell<a_i`$, one has $`(\ell+1)d_i\le d`$. Hence a single such extra residue copy forces

~~~math
                   1\ll h+\frac{h\log s}{\log(2+1/h)}
~~~

when $`h`$ is small. In particular at each fixed compressed width $`s`$ it implies exponential ordinary growth, uniformly in the stride and the choice of roots. Without the restriction on $`\ell`$, (3) gives the same assertion with $`s`$ in place of $`\log s`$. This compares every signed test on every such progression, even when the test is chosen after all the collisions have been observed. It also handles a drop in the native gcd witnessed by one such test that is an actual scalar collision. For fixed $`s`$ and sufficiently small $`h`$, each witness with $`\ell<a_i`$ then forces the residue multiplicity in $`Q_t`$ to be at most $`\ell`$ at every reduction of $`P_i`$ at its width $`t`$. Whether sufficiently many multipliers must exhibit a discrepancy of either type remains open.

## Starting at the first relation and counting changes at large orders

Let $`g`$ be the first colliding width and $`W`$ one normalized difference there. Write $`K(W)=\sum_z\mathrm{mult}_z(W)^2`$. Then $`K(W)\ll g\log(2g)`$. To see this, apply the native repeated-zero norm inequality to $`W`$ and its reciprocal. Both have constant coefficient of absolute value one and squared coefficient norm at most $`g`$. Summing the two inequalities bounds the sum of $`\lfloor k/2\rfloor(\lfloor k/2\rfloor+1)`$ over complex roots of multiplicity $`k`$ by $`O(g\log(2g))`$. This term is at least $`(k^2-1)/4`$, and there are fewer than $`g`$ distinct roots. Using $`D_g\mid W`$, $`H(D_g)\le\tfrac12\log g`$, and $`\log p\asymp n`$ in (1) gives

~~~math
       B_{g,n}\ll \log(2g)+\frac{g\log(2g)\log(2n)}n .
~~~

For the levels already missing in $`\bar D_g`$ at width $`g`$ but present in $`Q_g`$, the common-minor bound gives at most $`g\log(g)/\log p`$ additional levels, absorbed here. Thus the union extends to *all* levels that ever occur in $`Q_t`$ in excess of $`\bar D_t`$ on the entire sequence. Since $`Y_n(x)\ge2^{g-1}`$, a union containing $`\kappa(\log n)^2`$ levels, for fixed $`\kappa>0`$, also forces exponential ordinary growth. [Repeated-zero inequality (2)](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md#retaining-each-round-of-a-repeated-zero) · [Common-minor comparison](how-squared-root-multiplicities-bound-ordinary-binary-entropy-in-finite-characteristic.md#transfer-through-a-shorter-prefix)

There is a consequence for the sequence of root multiplicities itself. Return to $`m=\lceil n/2\rceil`$ and small $`h`$. At every $`t`$ between $`m`$ and $`n`$ observe simultaneously the multiplicities in $`Q_t`$ of **all** residue roots $`y`$ with $`\varphi(\mathrm{ord}(y))>d=\deg D_m`$. In particular this includes every root of order above $`2\max(1,d)^2`$. The number of widths at which this joint vector changes is

~~~math
 O\left(\log(2n)+h
     \left(\frac{\log(3+d)}{\log\log(3+d)}\right)^3\right).           \tag{4}
~~~

In counting such a width use a transition from $`t-1`$ to $`t`$ with $`m<t\le n`$. A root of one of the chosen orders cannot be a reduction of a cyclotomic factor of $`D_m`$: its cyclotomic index $`r`$ would have $`\varphi(r)\le d`$, so that $`r\le2d^2<p`$ for large $`p`$ and the reduction has exact order $`r`$. The number of distinct widths at which the corresponding native *reduced* profile changes is at most the total multiplicity of nontorsion irreducible factors of $`D_m`$. Their heights sum with multiplicities to $`H=O(h)`$. The Dobrowolski lower bound for each factor in degrees through $`d`$ gives the second term in (4). If a modular level disappears at any other width, it either was already missing from $`\bar D_m`$ or was present there and subsequently lagged. There are at most $`m\log m/\log p`$ of the former by the common-minor comparison, and at most $`B_{m,n}`$ of the latter. Each can disappear at most once. This proves (4), even when $`D_m=1`$. Consequently the observed high-order profile is constant over a consecutive interval of length at least a constant times $`n`$ divided by the bound in (4). A high-order profile changing at $`\kappa(\log n/\log\log n)^3`$ distinct widths instead forces $`Y_n(x)\ge\exp(c_\kappa n)`$. [Degree-uniform Mahler lower bound](https://doi.org/10.4064/aa-34-4-391-401) · [Nontorsion factor losses in the native gcd](../../research/lehmer-mahler-measure/when-all-signed-returns-in-overlapping-windows-span-one-polynomial-ideal.md#the-common-factor-before-and-after-the-first-failed-native-equality)
