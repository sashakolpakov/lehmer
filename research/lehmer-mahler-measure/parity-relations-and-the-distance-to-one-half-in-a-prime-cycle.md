# Parity relations and the distance to one half in a prime cycle

Let $`p`$ be odd, $`x\in\mathbb F_p^\times`$, and let $`d_n(x)`$ be the least number of signed steps from $`0`$ to $`1/2`$ using $`1,x,\ldots,x^{n-1}`$ with repetitions. Write $`D_n(p,x)`$ for the diameter with those same generators. A short route to one half in each of the two orientations gives a direct bound for the full diameter:

```math
 D_{2n-2}(p,x)\le(n-1)\bigl(d_n(x)+d_n(x^{-1})+1\bigr),\qquad n\ge2 .
 \tag{1}
```

At logarithmic width a resultant also forces a tradeoff between the two distances, simultaneously for **every** multiplier at almost every prime. At the information-theoretic width $`n=\lceil\log_2 p\rceil`$, one orientation of the pair $`2,2^{-1}`$ has half-distance one and the other has half-distance $`n/3+O(\sqrt{n\log n})`$ on a set of primes of natural density one.

## One parity class and a square matrix of relations

In the relation lattice $`L_n(x)=\{v\in\mathbb Z^n:\sum_jv_j x^j=0\bmod p\}`$ put $`e_0=(1,0,\ldots,0)`$. Then

```math
 2d_n(x)+1=\min\{\|v\|_1:v\in L_n(x),\ v\equiv e_0\bmod 2\}.
 \tag{2}
```

Indeed a half-word $`F`$ gives the relation $`1-2F`$ of norm at most $`1+2\|F\|_1`$. Conversely a relation vector in the indicated parity class has odd constant. Orient its sign so this constant is positive. Then $`(e_0-v)/2`$ is an integral half-word of cost exactly $`(\|v\|_1-1)/2`$. This proves both directions, including equality for the shortest words.

Put $`a=n-1`$. Choose shortest half-words $`F,G`$ at $`x,x^{-1}`$ respectively and put

```math
 P(T)=1-2F(T),\qquad Q(T)=T^a(1-2G(T^{-1})).
```

Both vanish at $`x`$ modulo $`p`$. In width $`2a`$ take the coefficient columns of $`T^jP`$ and $`T^jQ`$ for $`0\le j<a`$. Modulo two these columns are the first and last $`a`$ coordinate vectors, respectively. The resulting square integer matrix has an odd determinant. Evaluation at $`x`$ annihilates its columns modulo $`p`$, so $`p`$ divides this nonzero determinant. Equivalently it is the Sylvester resultant up to sign, with both polynomials homogenized to degree $`a`$. This convention also covers vanishing leading coefficients.

Hadamard's inequality already gives a pointwise bound, with no exceptional primes,

```math
 \big((2d_n(x)+1)(2d_n(x^{-1})+1)\big)^{n-1}\ge p,
```

since the two groups of columns have Euclidean norms bounded by their respective coefficient costs $`2d_n(x)+1`$ and $`2d_n(x^{-1})+1`$.

To bound the diameter, express any integral coefficient representative in that real column basis and round each coordinate to a nearest integer. Subtracting the integral column combination preserves its value at $`x`$. The cost left over is at most half the sum of the column one-norms, proving (1). In particular a uniform $`p^{o(1)}`$ bound for $`d_n(x)`$ on a family closed under $`x\mapsto x^{-1}`$ gives $`p^{o(1)}`$ diameter at doubled logarithmic width, by ordinary real rounding alone. [The logarithmic diameter criterion](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)

## The two costs cannot both be small

Write $`F_*(c)=\mathop{\mathrm{arsinh}}c+c\mathop{\mathrm{arsinh}}(1/c)`$ for $`c>0`$, with $`F_*(0)=0`$. Fix $`C>0`$ and $`n=\lceil C\log p\rceil`$. Outside a set of primes of natural density zero, every $`x\ne0`$ obeys

```math
 nF_*(d_n(x)/n)+nF_*(d_n(x^{-1})/n)
       \ \ge\ \log p-O_C(\log\log p).                                  \tag{3}
```

The number of length-$`n`$ integer coefficient vectors of one-norm at most $`R`$ is at most $`\exp(nF_*(R/n))`$. In fact the generating series for one absolute digit is $`(1+z)/(1-z)`$. Minimizing $`z^{-R}((1+z)/(1-z))^n`$ over $`0<z<1`$ gives the bound; the optimizing value satisfies $`R/n=2z/(1-z^2)`$. [Counting words at fixed total digit cost](the-full-mahler-rate-at-small-total-digit-cost.md#when-shifts-also-count-toward-word-length)

Consider a dyad $`X<p\le2X`$. If the left side of (3) is at most $`\log X-5\log\log X`$, both integer costs are $`O_C(n)`$ by strict increase and unboundedness of $`F_*`$. There are $`O_C(n^2)`$ cost pairs and $`O_C(1)`$ possible widths. At each pair, at most $`X/(\log X)^5`$ pairs of words need to be considered. Each pair determines a nonzero odd determinant irrespective of the prime. Hadamard bounds its logarithmic absolute value by $`2(n-1)\log(1+2\max(R_+,R_-))`$, where $`R_+,R_-`$ are the two costs. Thus it excludes $`O_C(1+\log n)`$ primes in the dyad. Summing gives $`o(X/\log X)`$ excluded primes and proves (3). The same account for any budgets $`R_+,R_-=o(n)`$ gives $`X^{o(1)}`$ exceptional primes per dyad.

In particular the larger distance is at least $`n(F_*^{-1}(1/(2C))-o_C(1))`$. If one distance is $`o(n)`$, the other is at least $`n(F_*^{-1}(1/C)-o_C(1))`$. The assertion has no multiplicative-order condition.

## The exact constant for the two orientations of base two

Let $`n=\lceil\log_2p\rceil`$. For every odd $`p`$ with $`n\ge2`$ one has $`d_n(2^{-1})=1`$; the designated target is already a generator. We show that, on a set of primes of natural density one,

```math
                    d_n(2)=n/3+O(\sqrt{n\log n}).                      \tag{4}
```

For an integer $`m`$ let $`w(m)`$ be its smallest cost as a signed sum of nonnegative powers of two, with no width limit. Two equal signed steps of one denomination can be combined to one step at the next denomination. Thus a shortest word has coefficients in $`\{-1,0,1\}`$. Its parity gives

```math
 w(2u)=w(u),\qquad w(2u+1)=1+\min(w(u),w(u+1)).
```

In the odd recurrence the even quotient is always a minimizer. For example $`w(2u+1)\ge w(u)`$ and $`w(2u+1)\ge w(u+1)`$ by the recurrence and $`|w(u+1)-w(u)|\le1`$. Choosing the sign at an odd place to leave an even quotient therefore gives the usual minimum-weight nonadjacent form, in which consecutive digits are never both nonzero. For a word with top place $`j`$ in this form, the lower places have total absolute value less than $`2^j/3`$ by the geometric sum. In particular $`|m|>(2/3)2^j`$. [Grabner and Heuberger on minimum signed-binary expansions](https://www.math.tugraz.at/~grabner/Publications/countminimal.pdf#page=1)

Let $`Z_N(z)`$ count all signed nonadjacent strings of length $`N`$, each given the monomial $`z^{\mathrm{weight}}`$. Splitting on the first digit gives $`Z_0=1`$, $`Z_1=1+2z`$, and $`Z_N=Z_{N-1}+2z Z_{N-2}`$. Its positive characteristic root is $`\lambda(z)=(1+\sqrt{1+8z})/2`$. For $`z`$ near one, induction gives $`Z_N(z)\le C_0\lambda(z)^N`$ with an absolute $`C_0`$. Also

```math
            \log\lambda(e^t)=\log 2+t/3+O(t^2).
```

For each fixed $`A>0`$, at most $`O_A(2^N/N^A)`$ strings have weight outside $`N/3\pm B_A\sqrt{N\log N}`$ for a sufficiently large $`B_A`$. Apply the generating bound with $`t`$ of either sign and of magnitude a constant times $`\sqrt{\log N/N}`$. The constant can be chosen in terms of $`A`$. This is the classical one-third density of the nonadjacent form, with a tail estimate strong enough to discard primes. [Heuberger and Prodinger on the nonadjacent-form weight](https://www.math.tugraz.at/~prodinger/nafweight.pdf#page=1)

For the upper bound in (4), the integer $`m=(p+1)/2\le2^{n-1}`$ has its minimum-weight nonadjacent form in the first $`n`$ sites by the top-place bound. On the dyad $`2^{n-1}<p\le2^n`$, different primes give different $`m`$. Taking $`A=5`$ above excludes $`o(2^n/n)`$ primes with weight too high.

For the lower bound, any modular word of cost at most $`n`$ gives an integer $`m`$ of absolute value at most $`n2^{n-1}`$ such that $`p\mid 2m-1`$. Its nonadjacent form has at most $`N=n+\lceil\log_2(2n)\rceil+1`$ positions and weight no higher than the word cost. If the cost is below $`n/3-B\sqrt{n\log n}`$ for a sufficiently large absolute $`B`$, this padded form belongs to the lower tail at width $`N`$. Since $`2^N=O(n2^n)`$, the number of candidate integers is $`o(2^n/n)`$. For each, $`2m-1`$ is a nonzero integer of size at most $`n2^n+1`$ and has $`O(1)`$ prime divisors in this dyad. This excludes all abnormally short modular representatives and completes (4). At this width the binary words at base two already cover the entire field.
