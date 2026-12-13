# Entropy of joint binary evaluations at power preimages

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit, with $`H=\log M(P)`$. Let $`B`$ consist of $`s`$ distinct positive integers such that the polynomials $`P(T^b)`$ for $`b\in B`$ are irreducible. For each $`b`$ choose any root $`\beta_b`$ of that polynomial. Units primitive modulo torsion in their native unit groups satisfy this irreducibility hypothesis for every $`b`$. Use a **single** word of $`n`$ independent fair bits to evaluate $`W(T)=\sum_{j=0}^{n-1}\epsilon_j T^j`$ at all the chosen roots. [Power-preimage irreducibility and modular lifting](binary-sums-at-power-preimages-of-a-fixed-unit.md).

Put $`w=sH`$ and define the binary entropy in nats by $`h(u)=-u\log u-(1-u)\log(1-u)`$. Every fiber of the joint evaluation contains at most
```math
       \exp\{n E(w)\}\quad\hbox{words},\qquad
       E(w)=h\!\left(\frac{1-\sqrt{1-e^{-2w}}}{2}\right).
```
Consequently the number of joint values is at least $`\exp(n(\log 2-E(w)))`$. The same lower bound $`n(\log 2-E(w))`$ applies to the Shannon entropy and to the negative logarithm of the largest atom. All bounds hold for each positive $`n`$, with no restriction on the spacing of $`B`$ or on the signature or degree.

As $`w\to\infty`$ the deficit satisfies
```math
 E(w)=\frac{2w+1+\log4}{4}e^{-2w}
              +O((1+w)e^{-4w}).
```
Thus for any fixed $`0<\varepsilon<1`$, $`O_\varepsilon(1/H)`$ exponents suffice as $`H\downarrow0`$ to produce at least $`2^{(1-\varepsilon)n}`$ joint values at every length. More precisely it suffices to take $`sH`$ at least $`\tfrac12(\log(1/\varepsilon)+\log\log(1/\varepsilon))+O(1)`$ as $`\varepsilon\downarrow0`$.

## Why the masses of the factors add

Let $`Q=\prod_{b\in B}P(T^b)`$. Its factors are distinct monic irreducibles of different degrees. Two word values have identical tuples exactly when their difference polynomial is divisible by $`Q`$. This equivalence uses divisibility over the integers and monicity. Every factor has Mahler measure $`M(P)`$ by the measure-preserving circle map $`z\mapsto z^b`$, so $`\log M(Q)=w`$.

The finite binary word fiber bound for a monic integral polynomial with unit constant term gives maximum probability $`\exp(-nI(w))`$, where $`I(w)`$ is
```math
 \frac{(1+d)\log(1+d)+(1-d)\log(1-d)}2,\qquad
 d=\sqrt{1-e^{-2w}}.
```
This is precisely $`\log2-h((1-d)/2)`$. Applying it to $`Q`$ proves the fiber bound. For the asymptotic, rationalizing gives $`(1-d)/2=e^{-2w}/(2(1+d))`$, and $`h(u)=u(1-\log u)+O(u^2)`$ at zero. The Gaussian estimate used here is the existing unit-polynomial estimate, valid also for reducible hosts. Its stable matrix construction uses the strictly contracting roots and concentrates the determinant cost in one singular value. [Exact finite word fiber estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber). [Stable companion construction](binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy). [Breuillard and Varjú, Proposition 13](https://arxiv.org/pdf/1510.04043#page=14).

The order $`1/H`$ for a fixed positive output rate is necessary when all lengths are required. In each field $`\mathbb Q(\beta_b)`$, embed its integer order in real and complex coordinates. Every word value lies in a product of intervals and disks with coordinate radii at most $`n\max(1,|\sigma(\beta_b)|^n)`$. Adding a fixed bounded lattice fundamental cell and comparing volumes bounds the number of points by $`O_b((n+1)^{\deg P(T^b)}e^{nH})`$ with $`P`$ fixed. Multiplying over the packet gives
```math
 \limsup_{n\to\infty}\frac1n\log
   \#\{(W(\beta_b))_{b\in B}\}\le \min(\log 2,sH).
```
In particular a rate $`(1-\varepsilon)\log2`$ requires $`sH\ge(1-\varepsilon)\log2`$. This comparison applies separately to each fixed source and packet before any variation of $`H`$.

## Consequences for one multiplier and for exact collisions

The theorem transfers at every prime and window where the individual modular word collisions lift exactly to the chosen native evaluations. The joint collision partition is then identical, including all its fiber sizes. A single prescribed multiplier with such a lift has the bound with $`w=H`$. For a packet, subadditivity of Shannon entropy gives at least one coordinate with Shannon entropy at least $`n(\log2-E(sH))/s`$. The larger parameter $`sH`$ controls the tuple. At any fixed coordinate the lattice count above bounds the asymptotic native support rate by $`H`$. [Exact lifting hypotheses](binary-sums-at-power-preimages-of-a-fixed-unit.md).

If $`H<\log2`$, the one-coordinate lattice count gives two distinct binary words of some common length with equal evaluation at a root of $`P`$. Their difference supplies a nonzero multiple $`U`$ of $`P`$ with coefficients in $`\{-1,0,1\}`$. Write $`D=\deg U`$. For any finite sequence of positive exponents satisfying
```math
          b_{j+1}>D\sum_{i=1}^j b_i
```
the product $`\prod_i U(T^{b_i})`$ is again a signed polynomial. Indeed the largest index at which two choices of monomials differ contributes more than all earlier differences combined. Every coefficient therefore comes from at most one choice. This product gives a genuine joint binary collision at some length, even for packets of arbitrarily high cardinality. For the first $`s`$ consecutive exponents a different result follows from radial Jensen bounds. In the Salem case they give injectivity at every length when $`2sH>1+\log(s(s+1))`$. The question whether $`O(1/H)`$ consecutive exponents always give exact injectivity for Salem units remains open here. [Finite packets separating every word](binary-sums-at-power-preimages-of-a-fixed-unit.md#simultaneous-binary-collisions-at-different-exponents).

For example, take $`P(T)=T^2-T-1`$ and words of length fourteen. For exponents $`\{1,2\}`$ all $`16384`$ tuples are distinct. For $`\{2,3\}`$ there are $`16256`$ tuples and the largest fiber contains two words. These counts use integer arithmetic in $`\mathbb Z[T]/Q`$. Starting with one empty word at zero, obtain each new frequency table by adding the old table to its translate by the next reduced power of $`T`$.

## Optimal exponential rate for the largest fiber

The exponent $`2`$ in the decay of $`E(w)`$ cannot be increased uniformly even for a single irreducible unit polynomial. Take $`N=2^j`$ tending to infinity. The flat Littlewood polynomial theorem gives a polynomial of degree $`N-1`$ with every coefficient $`\pm1`$ and modulus at least $`c\sqrt{N-1}`$ everywhere on the unit circle, with absolute $`c>0`$. Its value at one is even. Flip the sign of one interior coefficient if needed to make the value $`2\bmod4`$, and normalize the leading sign. The resulting polynomial $`F`$ has modulus at least $`c\sqrt{N-1}-2`$ there. [Balister, Bollobás, Morris, Sahasrabudhe and Tiba, Theorem 1.1](https://annals.math.princeton.edu/2020/192-3/p06).

Modulo two, $`F(T)=1+\cdots+T^{N-1}=(T+1)^{N-1}`$. Thus $`F(T+1)`$ is Eisenstein at two, and $`F`$ is irreducible with unit constant coefficient. Integrating the modulus lower bound logarithmically and using Parseval for the upper bound gives $`M(F)\asymp\sqrt N`$. Write $`w=\log M(F)`$. The positive and negative coefficient supports of $`F`$ give two distinct binary words with the same evaluation at a root. Concatenating $`k`$ independent choices of those two blocks gives at least $`2^k`$ words in one fiber at length $`kN`$. Its per-digit log cardinality is at least $`(\log2)/N\gg e^{-2w}`$. This establishes the sharp exponential rate for largest fibers over unrestricted irreducible unit inputs. Whether the extra factor $`1+w`$ in the upper bound is necessary remains open.
