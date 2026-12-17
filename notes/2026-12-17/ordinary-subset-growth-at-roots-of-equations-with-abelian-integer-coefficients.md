# Ordinary subset growth at roots of equations with abelian integer coefficients

Take $`X=2^{n-1}`$ and primes $`X<p<2X`$, so $`n=\lceil\log_2p\rceil`$. Write $`Y_n(x)`$ for the number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Fix $`d\ge1`$, $`0<\beta<1`$, $`\theta\ge0`$ and any function $`w(n)\to\infty`$. Call $`x\ne0`$ eligible if its order is at least $`nw(n)`$. This includes the published application by choosing a sufficiently slowly growing $`w`$ below the ratio of its order cutoff to $`n`$.

For each $`X`$ take a finite Galois-invariant set $`\mathcal P`$ of nonzero polynomials of degree at most $`d`$ with algebraic-integer coefficients in $`\mathbb Q^{\rm ab}`$. It may vary with $`X`$. Its total size is measured in one fixed complex embedding by

~~~math
         \mathcal C=\sum_{P\in\mathcal P}
                         \big(1+\log\max(2,\|P\|_1)\big),\qquad
                       \mathcal C\le X^\theta ,
~~~

where $`\|P\|_1`$ is the sum of its absolute coefficients. Distinct coefficient conjugates are counted separately. A modular equation means $`P(x)=0`$ after reducing the coefficients at any one place over $`p`$; the reduced polynomial itself may be zero.

Outside at most $`O_{d,\beta}(X^{\theta+\beta})`$ primes, simultaneously for all eligible roots of any of these reduced equations, $`Y_n(x)>p^\beta`$ unless $`x`$ is a reduction of a root of a **fixed finite** list of nontorsion monic irreducible integer unit polynomials depending only on $`d,\beta`$. Even for those exceptions $`Y_n(x)\ge p^{c_{d,\beta}}`$ for some $`c_{d,\beta}>0`$ and every sufficiently large prime. At $`\beta=1/2`$ the fixed list can be restricted to measures strictly below 2. If $`\theta+\beta<1`$ the exceptional primes have relative density zero. The catalogue may be chosen using $`X`$ but is fixed before the word draw. There is no prime-by-prime choice of the whole catalogue in the size bound.

## Charging equations which hold only after reduction

Subtract two independent fair binary words of length $`n`$ as polynomials to get $`F`$. Omit $`F=0`$, which has probability $`2^{-n}`$. Trim leading powers of $`T`$ and normalize the leading sign to get the monic unit polynomial $`W`$. For this particular word form the product of the **nonzero** values $`P(\alpha)`$ over $`\mathcal P`$ and the complex roots of $`W`$ counted with multiplicity. Call it $`N(W)`$, taking an empty product as one. Integrality and Galois invariance make it a nonzero rational integer. The set of nonzero factors is itself Galois invariant even when a catalogue polynomial shares a native root with the word. Since $`M(W)\le\sqrt n`$ by Jensen and Parseval,

~~~math
 \log |N(W)|\le
    \sum_{P\in\mathcal P}\left(n\log\max(2,\|P\|_1)+d\log M(W)\right)
       \ll_d n\mathcal C.
~~~

Thus $`O_d(\mathcal C)`$ primes in the dyad can divide this integer for any one word. Let $`e_p`$ be the unconditional probability that $`F\ne0`$ and $`p\mid N(W)`$. Averaging over words gives $`\sum_{X<p<2X}e_p\ll_d\mathcal C`$. Except for $`O_{d,\beta}(\mathcal C X^\beta)`$ primes this probability is at most $`(2X)^{-\beta}/4`$. This one exceptional event takes care of the entire catalogue and every reduction place.

Fix a retained prime, a multiplier, and one $`P`$ and place where its equation holds. Extend this place once to the algebraic closure. If $`F\ne0`$, $`F(x)=0`$, and $`p\nmid N(W)`$, some complex root $`\alpha`$ of the monic $`W`$ reduces to $`x`$, by reduction of its linear factorization at the chosen place. Then $`P(\alpha)`$ reduces to zero, so $`P(\alpha)=0`$ in characteristic zero: otherwise the prime divides $`N(W)`$. Consequently

~~~math
 \Pr(F(x)=0)\le 2^{-n}+e_p+
 \sum_{\substack{\alpha:\ P(\alpha)=0,\ \bar\alpha=x
                  \\ \alpha\text{ an algebraic unit}}}
                         \Pr(F(\alpha)=0).
~~~

There are at most $`d`$ candidates in this sum because $`P`$ is nonzero in characteristic zero. Using the unconditioned native probabilities on the right is an upper bound. The argument permits arbitrary ramification and constant polynomials. Compare the subgroup-sum transfer, which starts from one additive equation for a power. [Abelian powers and subgroup sums](../2026-12-16/an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md)

## The uniform bounds for native roots

Every nontorsion candidate has absolute logarithmic height at least $`h_d>0`$. Indeed it has degree at most $`d`$ over the finite abelian coefficient field of $`P`$, and the relative Dobrowolski theorem gives a degree-uniform bound independent of that field. In particular every such unit has a complex conjugate of modulus at least $`\exp(h_d)`$. On a fixed stride $`a_d`$ with $`\exp(a_dh_d)>2`$, dominance of the largest occupied place separates all choices of digits at stride $`a_d`$. Conditional on the digits at the other sites and the second word, the collision probability is at most $`2^{-\lceil n/a_d\rceil}`$. [Amoroso and Zannier, relative Dobrowolski bound](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

For the stronger conclusion, if $`\alpha`$ has absolute degree $`D`$, then $`\log M(\alpha)=Dh(\alpha)\ge D h_d`$. For any fixed $`A>1`$ the candidates of measure at most $`A`$ therefore lie in a finite list of monic integer unit polynomials, by the degree and coefficient bounds. The largest probability of a native word value at any remaining $`\alpha`$ is at most $`\exp(-nI(\log M(\alpha)))`$, where $`I(s)`$ increases to $`\log2`$ as $`s`$ increases. This also bounds the collision probability. Choose $`\beta<\beta'<1`$ and then $`A`$ so that $`I(\log A)>\beta'\log2`$. For $`\beta=1/2`$ one can instead keep just the polynomials with $`M<2`$: the native inverse collision count to the power $`1/n`$ is at least $`\Theta(1)/\Theta(M^2)`$ for $`\Theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}`$. At $`M\ge2`$ this exceeds the fixed number $`10/7>\sqrt2`$, by the bound already proved even at $`M=5^{1/4}`$. [Native atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Theta bound and rational margin](../2026-12-16/an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md#no-abelian-power-at-a-small-binary-count)

If $`\alpha`$ is torsion its order is at least the order of its reduction, hence its order divided by $`n`$ tends to infinity uniformly on the eligible list. The native maximum atom for the prefix of a root of unity of such order is $`2^{-n+o(n)}`$. For just $`\beta=1/2`$ at the published cutoff, there is also an elementary dimension bound: if a native root of order $`r`$ contributes a nonzero collision then $`\varphi(r)<n`$, so $`r\le2n^2`$. The usual totient lower bound gives $`\varphi(r)\ge(e^{-\gamma_{\rm E}}/\log2-o(1))n`$ there using $`r\ge(\log_2p)\log_2\log_2\log_2p`$. The first $`\min(n,\varphi(r))`$ sites are linearly independent over the rationals, making the largest atom at most $`2^{-\min(n,\varphi(r))}`$. [Near-full native binary entropy uniformly as order divided by width diverges](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

At a nonexceptional multiplier the sum of at most $`d`$ native probabilities is now $`o(p^{-\beta})`$. Together with the prime bound this gives $`\Pr(F(x)=0)<p^{-\beta}`$. Cauchy–Schwarz gives $`Y_n(x)\ge1/\Pr(F(x)=0)`$. Finally consider a reduction of a unit in the fixed finite list even at a prime discarded above. Each such unit $`\alpha`$ has a native separated stride as above. For a width $`t=\lfloor c_0 n\rfloor`$ with fixed $`c_0>0`$ sufficiently small in terms of the list, every nonzero value of a signed difference $`E`$ at $`\alpha`$ has nonzero integral norm of absolute value at most $`t^D M(\alpha)^t<p`$ for all sufficiently large $`p`$. Therefore the prefix word partition transfers exactly to $`x`$, giving exponentially many ordinary sums also on this finite union.

## Full cyclotomic coefficient boxes

For fixed $`d`$ and $`\theta>0`$, take all positive integers $`m,B`$ satisfying

~~~math
                    (d+1)\varphi(m)\log(2B+1)\le\theta\log X .
~~~

For each such pair use all nonzero polynomials

~~~math
              P(T)=\sum_{j=0}^d\sum_{i=0}^{\varphi(m)-1}
                                      a_{ij}\zeta_m^iT^j,\qquad
                             |a_{ij}|\le B ,
~~~

and all their coefficient conjugates. The total complexity is $`X^{\theta+o(1)}`$. Indeed $`m\le2\varphi(m)^2=O_{d,\theta}((\log X)^2)`$. For each $`m`$ the boxes are nested, so only the largest $`B`$ is counted. It gives at most $`X^\theta`$ arrays, each with at most $`\varphi(m)`$ conjugates and log one-norm $`O_{d,\theta}(\log X)`$ under every conjugation. The integral cyclotomic basis is linearly independent, so a nonzero array gives a nonzero polynomial. At sufficiently large $`p`$ every primitive $`m`$th residue root $`\xi\in\overline{\mathbb F}_p`$ lifts to a reduction of $`\zeta_m`$ at some place, because $`p\nmid m`$.

Outside $`X^{\theta+\beta+o(1)}`$ primes in the dyad, take any eligible $`x`$ outside the fixed finite exception list with $`Y_n(x)\le p^\beta`$. For **every** admitted $`m,B`$ and every such $`\xi`$, the map

~~~math
 \{0,\ldots,B\}^{(d+1)\varphi(m)}
       \longrightarrow \overline{\mathbb F}_p,\qquad
            b\longmapsto\sum_{j=0}^d\sum_{i<\varphi(m),\ i\ge0}
                                           b_{ij}\xi^i x^j
~~~

is injective. Any collision gives an evaluated equation in the catalogue by subtracting its digit arrays. This includes collisions in which all the coefficient sums happen to vanish modulo $`p`$. There is no comparison of the order of $`x`$ with $`m`$, and $`\xi`$ need not belong to the prime field. For sufficiently small fixed growth exponent depending on $`d,\beta`$, the finite exceptions are automatically absent by the fixed-list bound. In particular any sequence of eligible multipliers with $`Y_n(x)=p^{o(1)}`$ has all the stated injectivities at retained primes. Establishing that a sufficiently useful box must collide at the remaining multipliers is open.

## A lower bound on the degree of a relation at a slow multiplier

The exponent can also depend explicitly on the degree of the **observed** equation, with one prime set for growing degrees. Put $`\Psi(k)=(\log\log(3+k)/\log(3+k))^3`$. Suppose the catalogue now uses degrees at most $`n`$. Outside $`O_\beta(\mathcal C X^\beta\log(2n))`$ primes the following holds for every eligible $`x`$. If a catalogue equation of degree $`1\le k\le n`$ holds at $`x`$, then

~~~math
                        \frac{\log Y_n(x)}n\gg_\beta \Psi(k).           \tag{1}
~~~

A nonzero constant equation, if it reduces to zero, gives $`Y_n(x)>p^\beta`$ on the same retained primes. The constants in (1) are independent of the abelian fields, $`k`$ and the catalogue.

In the prime-weight estimate the degree term is bounded by $`n\mathcal C\log(2n)`$ since $`\deg P\le n`$, which costs only the displayed logarithmic factor in the exceptional-prime count. Let $`\alpha`$ be a nontorsion native unit root of the chosen polynomial, and write $`D=[\mathbb Q(\alpha):\mathbb Q]`$. The relative Dobrowolski bound recalled above gives $`h(\alpha)\gg 1/[k(\log(2k))^{13}]`$, independently of the abelian coefficient field. If $`D>k^2`$, then $`\log M(\alpha)=D h(\alpha)\gg k/(\log(2k))^{13}`$, which exceeds an absolute positive constant for large $`k`$; bounded $`k`$ are covered by the relative height gap. For $`D\le k^2`$, the ordinary Dobrowolski bound gives $`\log M(\alpha)\gg\Psi(k)`$, decreasing the absolute constant to cover bounded degrees. Hence $`\log M(\alpha)\gg\Psi(k)`$ in either case. The native atom bound has $`I(s)=s+O(s^2)`$ near zero. Each nontorsion candidate therefore contributes at most $`\exp(-c n\Psi(k))`$ to the collision probability. Since $`k\le n`$ and $`n\Psi(k)\gg n/(\log(2n))^3\gg\log(2n)`$, the number of candidates costs less than half that exponent for sufficiently large $`n`$. Combine the torsion and spurious-root estimates to prove (1). [Relative degree bound with the logarithmic power 13](../../research/lehmer-mahler-measure/how-many-digits-distinguish-different-polynomial-labels.md) · [Dobrowolski's absolute degree bound](https://doi.org/10.4064/aa-34-4-391-401)

For the full coefficient boxes one can take all $`k\le n`$, $`m,B`$ simultaneously, with $`(k+1)\varphi(m)\log(2B+1)\le\theta\log X`$. Summing over the at most $`n+1`$ degree choices preserves $`\mathcal C\le X^{\theta+o(1)}`$. If a pair of such arrays collides, (1) applies with the degree of their nonzero polynomial difference, or the constant-equation bound applies. In particular when $`h=\log Y_n(x)/n`$ tends to zero, every colliding box has

~~~math
                         \log(3+k)\gg_\beta h^{-1/3}\log(1/h).
~~~

Indeed (1) first gives $`\log(3+k)\gg h^{-1/3}`$ and then $`\log\log(3+k)\gg\log(1/h)`$. Substituting back gives the assertion. All boxes below this degree scale with a sufficiently small implied constant are injective. The proof uses actual ordinary word collisions throughout.
