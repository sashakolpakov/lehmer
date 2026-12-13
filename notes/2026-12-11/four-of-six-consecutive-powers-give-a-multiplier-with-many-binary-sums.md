# Four of six consecutive powers give a multiplier with many binary sums

Let $`p`$ be prime, $`n=\lfloor\log_2p\rfloor`$, and $`S_n(x)=\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\}`$ in $`\mathbb F_p`$. Write $`K_2(x)`$ for the reciprocal collision probability of two independent fair binary words at $`x`$. Then $`|S_n(x)|\ge K_2(x)`$. Set

```math
   D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},\qquad
   \mathcal B=\left\{\sum_{i\in E}T^i:
                  E\subseteq\{0,1,2,3,4,5\},\quad 1\le |E|\le4\right\}.
```

On a set of primes of relative natural density one, the following holds simultaneously for **every** $`x\in\mathbb F_p^\times`$ and all sufficiently large $`p`$. If $`K_2(x)\le D(p)`$, then for an absolute $`A>0`$,

```math
             \max_{B\in\mathcal B}K_2(B(x))
                   \ge p\exp\!\left(-A\frac{\ln p}{\ln\ln p}\right).       \tag{1}
```

In particular, if the original support has size at most $`D(p)`$, one of its endpoints, using at most four of its first six positions, already has $`p^{1-o(1)}`$ distinct sums as a multiplier. Since $`T\in\mathcal B`$, every nonzero $`x`$, of any multiplicative order, satisfies $`\max_{B\in\mathcal B} K_2(B(x))>D(p)`$ for all sufficiently large retained primes. More generally, (1) holds whenever **any nonconstant** $`G\in\mathcal B`$ has $`K_2(G(x))\le D(p)`$, including $`G(x)=0`$. Under the same hypothesis it also holds with $`B(x^j)`$ on the left simultaneously at all $`1\le j\le\exp(\ln p/\ln\ln p)`$.

## A sharp six-position lemma

For every complex $`z`$ of modulus at least one, some $`B\in\mathcal B`$ satisfies $`|B(z)|\ge2`$. The inequality is strict when $`|z|>1`$.

First take $`z=e^{it}`$ and put $`s=2\cos t`$. The following choices have $`|B(e^{it})|^2-4\ge0`$ throughout their indicated intervals. The factorizations follow from $`z^k+z^{-k}=s(z^{k-1}+z^{1-k})-(z^{k-2}+z^{2-k})`$.

| Range of $`s`$ | Exponents in $`B`$ | $`\lvert B(e^{it})\rvert^2-4`$ |
| --- | --- | --- |
| $`[-2,-9/5]`$ | $`0,2,4`$ | $`(s^2-3)(s^2+1)`$ |
| $`[-9/5,-1]`$ | $`0,2,3,5`$ | $`(s+1)(s^4-s^3-2s^2+4s-4)`$ |
| $`[-1,0]`$ | $`0,1,3,4`$ | $`s(s+1)(s^2+s-4)`$ |
| $`[0,1]`$ | $`0,1,5`$ | $`(s-1)(s^4+2s^3-3s^2-7s-1)`$ |
| $`[1,2]`$ | $`0,1,2`$ | $`(s-1)(s+3)`$ |

In the second row the quartic, written at $`s=-u`$, is convex for $`1\le u\le9/5`$ and its endpoint values are $`-8`$ and $`-844/625`$. In the fourth row use $`s^4+2s^3\le3s^2`$. The signs in the other rows follow directly.

For $`z=re^{it}`$ with $`r>1`$, choose a row and project its unit-circle sum onto the direction of that sum. Discard all terms having nonpositive projection. The remaining at most four terms give a total projection of at least two at radius one. At least one strictly positive projection comes from an exponent greater than zero, since the constant term alone contributes at most one. Increasing the radius multiplies each retained projection by $`r^i`$, so their new sum is strictly greater than two.

Both limits on this geometric lemma are sharp. At a primitive fifth root of unity, the sum over all five positions is zero. By taking complements, the maximum subset modulus is the maximum over sets of at most two sites, namely $`2\cos(\pi/5)<2`$. This persists for some points just outside the unit circle. Also, among six positions, three summands do not suffice. At $`\cos t=-2/5`$ the maximal squared modulus of a two-term sum is $`486/125<4`$. The squared moduli of the triples, up to translation and reversal, with gaps $`(1,1),(1,2),(1,3),(1,4),(2,2),(2,3)`$ are

```math
     1/25,\quad341/125,\quad2461/625,\quad881/3125,\quad81/625,\quad5501/3125.
```

These follow from $`3+2(\cos(at)+\cos(bt)+\cos((a+b)t))`$ for gaps $`a,b`$, and each is less than four. Again continuity gives an example with modulus strictly larger than one. This proves optimality for the geometric modulus test.

## Transfer from a complex conjugate to the finite field

For any nonzero algebraic integer $`\alpha`$ there is a conjugate $`z`$ with $`|z|\ge1`$ by the norm product. At each $`j\ge1`$ apply the lemma to $`z^j`$. Choose one resulting $`B`$ for the pair consisting of the minimal polynomial and $`j`$. Every pair of different binary words gives different values at $`B(\alpha^j)`$, at every width. Indeed at the chosen conjugate the leading differing term dominates the sum of all lower terms even when $`|B(z^j)|=2`$.

On $`X<p\le2X`$ put $`L=\ln X`$. The averaged resultant estimate shows that outside $`O(X/(L\ln L))`$ primes, every nonzero $`x`$ with $`K_2(x)\le D(p)`$ admits a monic irreducible unit polynomial $`P`$ with $`P(x)=0\bmod p`$, degree $`d<n`$, and $`\ln M(P)\le C`$ for an absolute $`C`$. This uses the native collision probability $`\ge1/(2K_2(x))`$ and the native binary atom estimate as in the linked proof. Cyclotomic polynomials are included in this application. The number of eligible labels on the whole dyad is at most $`\exp(C' L/\ln L)`$. [Square-root threshold and catalogue estimate](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold) · [Averaged resultant](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md)

If we know only that $`K_2(G(x))\le D(p)`$, apply the preceding inverse at $`G(x)`$ when it is nonzero. When $`G(x)=0`$, use the additional polynomial $`P(T)=T`$. Since $`G`$ is monic and nonconstant, factor $`P(G(T))`$ over the rationals into monic integral irreducibles. At least one factor $`Q`$ vanishes at $`x`$. It cannot be $`T`$ because $`x\ne0`$. Thus a root of $`Q`$ is a nonzero algebraic integer, and the six-position lemma applies. There are at most $`5n`$ factors per label and finitely many choices for $`G`$. Each $`Q`$ has degree at most $`5n`$ and $`\ln M(Q)=O(n)`$. Indeed, for $`|T|=1`$, the product over roots $`\beta`$ of $`P`$ gives $`|P(G(T))|\le\prod_\beta(4+|\beta|)\le5^{\deg P}M(P)`$. Mahler measure is multiplicative and monic integral factors have measure at least one. This enlarged list therefore still has size $`\exp(O(L/\ln L))`$.

For each candidate polynomial (including those in the enlarged list) and $`j`$, choose $`B`$ as above. Let $`W`$ be the difference polynomial of any two distinct binary words of dyadic width $`n`$. Then $`W(B(\alpha^j))`$ is a nonzero algebraic integer. Each conjugate satisfies $`|B(z^j)|\le4\max(1,|z|)^{5j}`$. The absolute norm of $`W(B(\alpha^j))`$ therefore has logarithm at most

```math
                d\ln n+(n-1)(d\ln4+5j\ln M(\alpha)).
```

Every dyadic prime at which the words coincide at a reduction $`B(x^j)`$ divides this norm and there are at most $`d`$ marked roots at each prime. Divide the norm bound by $`L`$ and multiply by $`d`$. Average over fair word pairs, omitting identical pairs whose probability is $`2^{-n}`$. Sum over labels, the at most two dyadic widths, and $`j\le J=\lceil\exp(\ln(2X)/\ln\ln(2X))\rceil`$. This bounds the sum of the excess collision probabilities $`K_2(B(x^j))^{-1}-2^{-n}`$ over the chosen reductions by $`(1+L)^{O(1)}J^2\exp(C'L/\ln L)`$. The number of primes where even one excess exceeds $`X^{-1}\exp(A_0 L/\ln L)`$ is $`o(X/L)`$ for sufficiently large absolute $`A_0`$. Since $`2^{-n}\le2/p`$, enlarging the constant gives (1) and the assertion for all strides. Summation over dyads gives relative density one.

Powers of $`B(x)`$ count words in a new multiplier. Their expansion at $`x`$ can have coefficients larger than one. To derive a Lehmer gap from (1), one still needs to control the number of original binary sums when an endpoint obtained this way has nearly full binary growth.
