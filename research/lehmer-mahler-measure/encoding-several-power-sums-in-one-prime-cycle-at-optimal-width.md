# Encoding several power sums in one prime cycle at optimal width

Let $`A_n(x)`$ be the subset sums of $`1,x,\ldots,x^{n-1}`$. To evaluate one binary polynomial $`U`$ at $`x,x^2,\ldots,x^L`$ with a single scalar sum, place the $`L`$ lists of exponents in disjoint intervals, with $`g`$ positions between intervals. Specifically, set
```math
 b_1=0,\qquad b_{j+1}=b_j+j(n-1)+1+g,\qquad
 v_i=\sum_{j=1}^L x^{b_j+ji}\quad(0\le i\lt n).
```
The scalar output is $`\sum_i [T^i]U\,v_i`$. The largest exponent used is $`T_0-1`$, where
```math
              T_0=(n-1)L(L+1)/2+L+(L-1)g .
```
Each of the $`n`$ generators is the sum of powers on a different set of positions. Hence these scalar subset sums belong to the ordinary $`A_{T_0}(x)`$. All shifts are fixed by the widths.

Take $`n=\lceil C\log p\rceil`$ for fixed $`C>0`$, $`g=\lceil n^{2/3}\rceil`$, and $`k=k(p)\to\infty`$ with $`k\le\sqrt n`$. Two consequences have different ranges.

**At the original multiplier.** Fix $`0<\delta<\min(1,C\log2)`$. For all but $`X^{\delta+o(1)}`$ primes $`X<p\le2X`$, the scalar list has more than $`p^\delta`$ subset sums at every $`x\in\mathbb F_p^\times`$ of order greater than $`\sqrt p`$ whose width-$`k`$ binary relation graph is connected. One uses $`L=\lceil B_{C,\delta}(\log k/\log\log k)^{3/2}\rceil`$. The same shifts and the same $`L`$ work for every such $`x`$ at the prime. In particular the bits used still number exactly $`n`$, even as the number of powers increases.

**At every prime.** Suppose there is any binary collision at width $`k`$, at an $`x`$ of order greater than $`\sqrt p`$. Its short irreducible source has degree $`d<k`$ and logarithmic Mahler measure $`H>0`$. If every positive power of the source generates its field, use $`y=x`$. In general the canonical product of conjugates described below gives $`y=\xi x^t`$ in the same prime field, with $`t\le d`$ and $`\xi`$ a root of unity of order having totient at most $`d`$. This normalization preserves $`H`$. Set $`W=H L(L+1)/2`$. For any fixed $`\epsilon>0`$, throughout $`CW\le1-\epsilon`$ the scalar output at $`y`$ recovers the **exact joint equality partition** at $`y,\ldots,y^L`$ at every sufficiently large prime. For one common binary word, if $`W`$ is small, its scalar support $`S`$ satisfies
```math
 n\big(W-O(W^3)\big)\le\log|S|\le nW+Ld\log(3n).
```
Thus along any sequence with $`H\to0`$, a prescribed small positive rate can be reached with $`L`$ of order $`1/\sqrt H`$ by one scalar count. The corresponding $`T_0`$ is of order $`n/H`$. In the regime $`W\to0`$, the width $`T_0`$ is asymptotically minimal for encoding this joint partition into ordinary binary positions at $`y`$.

## Why the scalar distinguishes all coordinate values

Use the same formulas first with a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and log Mahler measure $`H`$. Take even independently chosen words in the $`L`$ coordinates. If two different tuples of coordinate values had equal scalar encodings, take the last differing coordinate $`j`$. Its nonzero difference is $`F_j(\alpha^j)`$ with $`F_j`$ a signed polynomial of degree below $`n`$. At an expanding embedding $`\sigma`$, divide the equality by $`(\sigma\alpha)^{b_j}`$. All preceding terms have exponent relative to $`b_j`$ at most $`-g-1`$ and there are at most $`nL`$ of them. At the other embeddings use the $`n`$ terms of $`F_j`$ itself. Consequently
```math
      1\le |N_{\mathbb Q(\alpha)/\mathbb Q}F_j(\alpha^j)|
                       \le(nL)^d e^{-(g+1)H}.
```
For $`j=1`$ equality of the scalar encodings immediately contradicts the differing coordinate. For all $`j`$, a gap with $`(g+1)H>d\log(nL)`$ suffices. This argument simultaneously separates every pair of coordinate tuples and therefore also the tuples coming from one common word.

A collision at the given short prefix supplies a monic irreducible unit factor $`P`$ vanishing at $`x`$ modulo $`p`$. It has $`d<k`$, $`H\le\tfrac12\log k`$, and is nontorsion since $`\varphi(\mathrm{ord}(x))>k`$. The norm bounds for short words transfer their entire equality partition in both directions. In particular a connected graph prevents $`P`$ from being a polynomial in $`T^\ell`$ for any prime $`\ell`$. Write $`D(k)=(\log k/\log\log k)^3`$. Dobrowolski gives $`H\gg1/D(k)`$, so the prescribed gap works uniformly when $`L=O(\sqrt{D(k)})`$. [Short-source lifting](connected-binary-relations-in-a-prime-cycle.md#an-unconditional-stopping-bound-under-repeated-squaring) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For example, take $`p=1000000000039`$ and $`y=199456541123`$, a root of $`T^2-T-1`$ modulo $`p`$. With $`n=6`$, $`L=3`$ and $`g=4`$, the starts are $`0,10,25`$. The three individual support sizes are $`33,64,64`$. The scalar encoding distinguishes all $`135168`$ independent tuples and gives $`64`$ distinct outputs when one common six-bit word drives all three coordinates. These numbers follow by enumerating the $`64`$ words in each coordinate and checking the weighted sums modulo $`p`$.

## Transfer at the original multiplier

For the connected prefix the joint-power estimate gives, with an absolute $`c>0`$,
```math
              \sum_{j=1}^L\log M(\alpha^j)\ge cL^2/D(k).
```
The minimal polynomials of those powers are pairwise distinct since their absolute logarithmic heights are distinct. Two words have identical tuples exactly when their difference is divisible by the product of these polynomials. The native atom estimate bounds their fair collision probability by $`\exp(-nI(\sum_j\log M(\alpha^j)))`$, with $`I(s)\to\log2`$ as $`s\to\infty`$. The scalar has the same collision probability by the separation just proved. Choose $`B_{C,\delta}`$ so that this is $`o(X^{-\delta})`$ throughout the dyad. [Joint-power estimate](recovering-one-binary-word-from-the-first-powers-of-a-connected-multiplier.md) · [Native atom estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Any unequal native scalar pair has a nonzero integral norm of log absolute value at most

There is a simpler choice if all the generators should be values of one polynomial on consecutive powers. Take $`a=Ln+g`$ and $`f_L(z)=z+z^2+\cdots+z^L`$. The $`n`$ generators are now $`f_L(x^{a+i})`$ for $`0\le i<n`$. The starts $`b_j=ja`$ give gaps of at least $`g`$. The largest exponent is $`L(a+n-1)`$, so the same separation and prime count prove the very same bound $`p^\delta`$ at the original multiplier. The variable gaps in the first construction save up to a factor of two in its required width.
```math
                     d\log(nL)+(T_0-1)H .
```
The blocks are disjoint, so the difference has at most $`nL`$ signed terms. This bound is polynomial in $`\log X`$. If the scalar has at most $`p^\delta`$ reduced values, Cauchy–Schwarz gives collision probability at least $`(2X)^{-\delta}`$. Fixing one witnessing reduction per prime, each unequal native pair can add a collision at only $`(\log X)^{O(1)}`$ primes. Taking expectations bounds the number of bad primes per choice of $`P,k,n`$ by $`X^{\delta+o(1)}`$. The initial polynomials are factors of $`3^{O(\sqrt{\log X})}`$ signed words of degree $`O(\sqrt{\log X})`$, and there are only polylogarithmically many choices of widths. This proves the first assertion.

## Exact transfer and the cost in ordinary positions

Partition the conjugates of $`\alpha`$ by whether their quotient is a root of unity. Transitivity gives a common class size $`t`$. The product $`\beta`$ in the class containing $`\alpha`$ lies in $`\mathbb Q(\alpha)`$ and equals $`\zeta\alpha^t`$ for a root of unity $`\zeta`$ in that field. The class products from distinct classes have nontorsion ratios, since taking a power kills all torsion phases. They are exactly the $`d/t`$ conjugates of $`\beta`$, so every positive power of $`\beta`$ generates its field. Conjugates in a class have equal moduli, whence $`\log M(\beta)=H`$. The discriminant of $`P`$ has log absolute value $`O(k\log k)<\log p`$. Thus the marked root gives a degree-one reduction of the full ring of integers, and $`y=\xi x^t`$ is the reduction of $`\beta`$. The order of $`y`$ can drop under this operation. [Conjugate-class reduction](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line)

Apply the native separation argument to $`\beta`$, whose degree is at most $`d`$. Its $`j`$th power has log measure $`jH`$. For $`CW\le1-\epsilon`$ we have $`L=O_{C,\epsilon}(\sqrt{D(k)})`$ and $`LH=O_C(1)`$. Hence $`d\log(nL)=o(n)`$ and $`T_0H=nW+o(n)`$ uniformly. The log norm bound for an unequal scalar pair is below $`\log p`$. Reduction therefore preserves the entire scalar partition. If two different native tuples became a single modular tuple, their encoded scalar values would also collide. This proves exact transfer, including for independent words.

For one common word the product of the distinct minimal polynomials of $`\beta^j`$ has logarithmic measure $`W`$. The fair-difference bound on this product, followed by Cauchy–Schwarz, gives the asserted lower bound on $`\log|S|`$ with an absolute error constant. The product of the individual native support sizes gives the upper bound, by the uniform embedding estimate $`\log |A_n(\beta^j)|\le(n-1)jH+d\log(3n)`$. Given a small fixed $`w>0`$ with $`Cw<1`$, choose the largest $`L`$ with $`W\le w`$. As $`H\to0`$ one then has $`W\to w`$ and $`L\sim\sqrt{2w/H}`$. [Fair binary collision estimate](biased-binary-differences-and-the-largest-polynomial-residue-class.md) · [Uniform embedding estimate](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

There is also a sharp comparison directly with the original subset count at $`y`$. For any field and any shifts, $`A_n(y^j)\subseteq A_{jn}(y)`$ and concatenation gives $`|A_{jn}(y)|\le|A_n(y)|^j`$. Consequently, writing $`S`$ for the common-word scalar outputs,
```math
           |S|\le \prod_{j=1}^L |A_n(y^j)|
                    \le |A_n(y)|^{L(L+1)/2}.
```
For the prescribed encoding in the exact-transfer range this elementary upper bound is asymptotically attained on a logarithmic scale as $`W\to0`$. In fact $`\log|S|\ge nW(1-O(W^2))`$, while $`\log |A_n(y)|\le nH+d\log(3n)`$ with $`d\log(3n)=o(nH)`$. Hence the ratio of the first logarithm to $`[L(L+1)/2]\log|A_n(y)|`$ tends to one, even for varying $`L`$. This explains why dividing a joint growth bound by the triangular number loses a factor of the actual order predicted by small measure.

For sharpness, any injective encoding of these common-word tuple values into ordinary subset sums at $`y`$ of width $`T'`$ must satisfy
```math
       n\big(W-O(W^3)\big)\le\log |A_{T'}(y)|
                         \le (T'-1)H+d\log(3T').
```
It suffices to consider $`T'\le T_0`$ since larger widths already pay the claimed cost. As $`d\le\sqrt n`$, $`W\ge H\gg1/D(k)`$ and $`\log T_0=O(\log n)`$, the last additive term is $`o(nW)`$. Thus $`T'H\ge nW(1-O(W^2)-o(1))`$. Throughout the same range $`T_0H/(nW)=1+o(1)`$ directly from its formula and $`g=o(n)`$. This proves the asymptotic optimality when $`W\to0`$. It locates the outstanding difficulty for this use of joint powers: obtaining fixed positive growth already at the original width $`n`$ would require a bound on $`1/H`$ independent of the short source.
