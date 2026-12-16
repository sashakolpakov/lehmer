# A modulo-four Hecke test for the first Graeffe drop

Let $`P`$ range over monic irreducible integer polynomials with constant coefficient $`\pm1`$ and nontorsion roots. Form $`P^{[n]}`$ by raising its roots to the $`n`$th power with multiplicity, and let $`L`$ be the sum of absolute values of coefficients. Write $`G_n=\min_P 2^{\deg P}L(P^{[n]})`$. The benchmark is $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$. A first drop is the first dyadic $`n\ge64`$ at which $`G_n<2^{10}L(P_0^{[n]})`$.

Use the bits $`c_m=(G_{64m^6}/1024)\bmod 2`$, represented by zero and one. The established score comparison makes the quotient integral, gives $`c_1=1`$ and $`c_{hm}\le c_m`$, and gives two alternatives. Without a first drop $`c_m=\mathbf1_{31\nmid m}`$ for every $`m`$. With a first drop the bits have finite support. [Score comparison and persistence](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

Form the Euler product of the actual bits and its index-two Hecke quotient,

~~~math
 E(q)=\prod_{m\ge1}(1-q^m)^{c_m},\qquad
 H(q)=\frac{E(\sqrt q)E(-\sqrt q)E(q^2)}{E(q)^3}.
~~~

Both have constant coefficient one. The numerator defining $`H`$ is an integer series in $`q`$, since its first two factors are exchanged by $`\sqrt q\mapsto-\sqrt q`$.

**Theorem.** For every $`j\ge0`$,

~~~math
            [q^{2^j}]H(q)\equiv 2(1-c_{2^{j+1}})\pmod4 .
~~~

Consequently, a first drop occurs exactly when every sufficiently late dyadic coefficient of $`H`$ is two modulo four. Divisibility by four on any unbounded sequence of dyadic indices would establish that the benchmark attains the minimum Mahler measure among the indicated units. Proving this divisibility for the actual minima is open.

## Pairing the Euler factors

Put $`b_m=c_m-c_{2m}\in\{0,1\}`$. For odd $`m`$, the square-root factors at $`m`$ pair to $`1-q^m`$. Those at the even index $`2m`$ pair to $`(1-q^m)^2`$. Combining with $`E(q^2)/E(q)^3`$ gives

~~~math
 H(q)=\prod_{m\ge1}\left(\frac{1+q^m}{1-q^m}\right)^{b_m}
      \equiv 1+2\sum_{m\ge1} b_m \frac{q^m}{1-q^m}\pmod4 .
~~~

The congruence follows from $`(1+X)/(1-X)=1+2X/(1-X)`$, since products of two nonconstant contributions vanish modulo four. At degree $`2^j`$ the contributing indices are exactly $`2^i`$ for $`0\le i\le j`$. Their contributions sum to $`2\sum_{i=0}^j(c_{2^i}-c_{2^{i+1}})=2(1-c_{2^{j+1}})`$. In the benchmark case all $`b_m`$ vanish and $`H=1`$. In the drop case $`c_{2^{j+1}}=0`$ eventually, which proves the theorem and its criterion.

## The modular benchmark and finite prefixes

In characteristic two the benchmark factors into two reciprocal irreducible quintics, and both have roots of order $`31`$. The parity of $`L(P_0^{[n]})`$ equals $`P_0^{[n]}(1)`$ modulo two, which vanishes exactly when one of the powered roots is one. This explains the exponent $`\mathbf1_{31\nmid m}`$ at width $`64m^6`$. With $`q=e^{2\pi iz}`$, the product definition of Dedekind's eta function therefore gives the normalized benchmark

~~~math
 E_0(q)=\prod_{31\nmid m}(1-q^m)
       =q^{5/4}\frac{\eta(z)}{\eta(31z)} .
~~~

In particular $`q^{-5}E_0(q)^4`$ is a weight-zero modular unit on $`\Gamma_0(31)`$. The two congruence sums in the eta-quotient criterion are $`-120`$ and $`120`$, and the character is trivial since $`31^{-4}`$ is a rational square. [Benchmark factorization](a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial) · [Eta-quotient transformation criterion](https://educ.jmu.edu/~webbjj/papers/onspacesetaQ.pdf#page=2)

For each $`B`$ the example $`c_m^{(B)}=\mathbf1_{31\nmid m}\mathbf1_{m\le B}`$ has the same initial bit, divisibility inequalities, and forced zeros at multiples of $`31`$. The resulting $`E`$ agrees with $`E_0`$ through degree $`B`$, and $`H`$ agrees with one through degree $`\lfloor B/2\rfloor`$. Yet all its sufficiently late dyadic coefficients are two modulo four. These examples establish that the listed parity constraints alone cannot decide the alternative from a prescribed finite prefix. Applying a Sturm bound would require an independent modular-form space of bounded weight and level containing the actual series under comparison. [Sturm's theorem](https://wstein.org/books/modform/modform/newforms.html)

## The arithmetic of two special values

Set $`U(q)=q^{-5}E(q)^4`$ and $`q_*=\exp(-2\pi/\sqrt{31})`$. Exactly one of $`E(1/2)`$ and $`U(q_*)`$ is algebraic. The possibilities for the actual minima are

| | $`E(1/2)`$ | $`U(q_*)`$ |
| --- | --- | --- |
| No first drop | transcendental | $`31`$ |
| First drop | dyadic rational | transcendental |

In the first case $`U`$ is the nonconstant modular unit above. Its Fourier coefficients are rational, and it is finite at every point of the upper half-plane. At an algebraic nome such as $`q=1/2`$, its value is transcendental by the special-value theorem for modular functions. Hence $`E(1/2)`$ is transcendental as well. At $`z=i/\sqrt{31}`$ the equality $`31z=-1/z`$ and $`\eta(-1/z)=\sqrt{-iz}\,\eta(z)`$ give $`U(q_*)=31`$ directly. [Bhowmik and Pathak, Theorem 1.6(b)](https://www.cmi.ac.in/~siddhi/TranscModFn.pdf#page=2)

In the second case let $`S=\{m:c_m=1\}`$. Then

~~~math
 E(1/2)=\frac{\prod_{m\in S}(2^m-1)}{2^{\sum_{m\in S}m}}.
~~~

The numerator is odd, so this is the reduced denominator. If it is $`2^J`$ and $`M`$ is the first missing index prime to 31, the score comparison forces every index prime to 31 below $`M`$ to contribute, and none at or above $`bM`$ with $`b=(17/6)^{1/6}`$. Summing the indices gives

~~~math
 \frac{15}{31}M^2-O(M)\le J\le\frac{15}{31}b^2M^2+O(M).
~~~

Thus the denominator would also localize the first missing parity. [Finite transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

The number $`q_*`$ is transcendental by Gelfond–Schneider, taking the value of $`(-1)^{2i/\sqrt{31}}`$ with $`\log(-1)=i\pi`$. The rational function $`q^{-5}\prod_{m\in S}(1-q^m)^4`$ has a pole at zero, so its value at $`q_*`$ is transcendental. Indeed an algebraic value would make $`q_*`$ a root of a nonzero polynomial with algebraic coefficients. [Gelfond–Schneider theorem](https://mathworld.wolfram.com/GelfondsTheorem.html)

Thus it would already suffice to show that the binary expansion of $`E(1/2)`$ does not terminate, using the expansion that ends in zeros for a dyadic rational. This is a criterion for the sharp benchmark assertion. Whether that expansion terminates remains open.
