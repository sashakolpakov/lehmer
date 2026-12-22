# How many signed pairs match the entropy of ordinary weights

We compare two experiments at **different deterministic counts**. The estimate uses no degree bound. For $M=o(n)$ the saving before rounding in the number of bits is asymptotic to $M^2/(4n)$, up to a square-root error in the entropy comparison. We show that the leading coefficient $1/4$ is optimal for a comparison valid at every multiplier, even on the ordinary powers of $2$ in prime cycles.

## The finite comparison

Use any list of $n$ elements of a finite abelian group. An ordinary weight is $`y_i`$ and a signed pair is $`y_i+\sigma y_j`$, with independent uniform positions and a fair independent sign. Each weight carries one fair independent bit. The labels, including all signs, are known. Let $G(k,l)$ be the mean entropy in bits of the sum for $k$ ordinary weights and $l$ pairs, using independent draws with replacement.

For $0\le z\le1$ and $0\le A\le n$ put

~~~math
       v(z)=2-\frac{1-e^{-z}}z,\qquad v(0)=1,\qquad
       T(A)=\int_0^A\frac{du}{v(u/n)} .
~~~

For integers $0\le k\le M\le n$ we have with an absolute error constant

~~~math
       \boxed{\displaystyle
        G\big(k,\lfloor T(M)-T(k)\rfloor\big)
                              \ \ge\ G(M,0)-C\sqrt M .}              \tag{1}
~~~

Thus one may replace the last $M-k$ ordinary weights by fewer signed pairs. The number saved before rounding is

~~~math
           (M-k)-T(M)+T(k)
                  =\frac{M^2-k^2}{4n}
                      +O\left(\frac{M^3-k^3}{n^2}\right).           \tag{2}
~~~

In particular with $k=0$ the saving before rounding is $(1+o(1))M^2/(4n)$ bits when $M/n\to0$. The error in (1) is smaller than this saving when $M/n^{2/3}\to\infty$.

## Integrating the parity bound

Poissonize both counts with means $a,b$ and let $g(a,b)$ be the resulting mean entropy, with counts known. Its partial derivatives $`j_1,j_2`$ are the ordinary and pair information increments. The [repeated-direction comparison](repeated-directions-and-information-in-a-signed-pair.md) gives uniformly for $`0<a\le n,b\ge0`$

~~~math
                       j_2(a,b)\ge v(a/n)j_1(a,b)-C/\sqrt a .       \tag{3}
~~~

Here is the argument for the coefficient. Test two fresh bits on ordinary positions $i,j$. Their joint information equals $`2j_1-D`$ with $D\ll a^{-1/2}$ by shifting the ordinary Poisson count by one. Conditional on their parity the remaining bit has the signed-pair law, up to a known translation. Hence $`j_2`$ is the joint information less the information about parity.

To bound that last information from above, also reveal the integer sum of the first bit and the $r$ ordinary noise bits already at $i$. This leaves independent observations on the first bit and the second. The mean squared posterior sign of the first bit is $1/(r+1)$ by symmetry of $r+1$ fair bits. For independent posteriors the two biases multiply for parity. If $`f(u)=1-h_2((1-u)/2)`$ with $`h_2`$ binary entropy, then $f(uv)\le u^2 f(v)$ for $`|u|,|v|\le1`$, by the nonnegative even power series starting at degree two. Thus the mean parity information is bounded by the product of

~~~math
     \mathbb E\frac1{r+1}=\frac{1-e^{-a/n}}{a/n}
~~~

and the mean fresh ordinary information with all ordinary occurrences at a uniform position removed. Independence here uses the independent Poisson counts by position, and the removal leaves the pair noise intact. The latter mean differs from $`j_1`$ by $O(\sqrt a/n)$, since conditioning a uniform position to be empty reweights the list by the fraction of empty positions divided by $e^{-a/n}$. This density has variance $(e^{a/n}-1)/n$ and the information lies in $[0,1]$. This proves (3).

Now consider $g(u,T(M)-T(u))$ for $k\le u\le M$. Its derivative at $u>0$ is

~~~math
                  j_1-j_2/v(u/n)\le C/\sqrt u .
~~~

Integration and continuity at zero bound the loss by $2C(\sqrt M-\sqrt k)$. To remove Poisson averaging, changing either count by one changes entropy by at most one bit. A Poisson variable of mean $w$ is at mean absolute distance at most $\sqrt w$ from its mean. Rounding adds at most one and $T(M)\le M$, proving (1). The Taylor estimate $1/v(z)=1-z/2+O(z^2)$ on $[0,1]$ gives (2).

## A positive gain at equal counts near half overlap

Write $F(k,0)$ for the overlap of the ordinary sum law with a fresh ordinary translate, averaged over the lists and the translate. Suppose $F(M-1,0)\le1/2$. In particular we may use the first count $M$ reaching half overlap. Put

~~~math
                 R=\lfloor T(M)\rfloor,\qquad
                         \kappa=1-h_2(1/4)>0 .
~~~

At **every** deterministic split $0\le k\le R$,

~~~math
   \boxed{\displaystyle
        G(k,R-k)-G(R,0)
         \ \ge\ \kappa\big(T^{-1}(R-k+T(k))-R\big)-C'\sqrt M .}      \tag{4}
~~~

The inverse is taken on $[0,M]$. Indeed the argument is at most $R$ and at least $T(R)$ since $T'\le1$. Let $s$ be the floor of that inverse. Then $R\le s\le M$. Apply (1) with $s$ in place of $M$ and add any missing pairs to reach $R-k$. Each of the ordinary increments up to and including the $`M`$th bit contributes at least $\kappa$ bits. This follows by monotonicity of overlap under convolution and concavity of binary entropy, since the mean posterior error probability is at most $1/4$. Subtract $G(R,0)$ and absorb the rounding to get (4).

For sparse samples $M=o(n)$ the difference inside parentheses in (4) is

~~~math
             \frac{R^2-k^2}{4n}\left(1+O(M/n)\right)
~~~

by (2) and $T'=1+O(M/n)$. In particular if $n^{2/3}=o(M)$ and $M=o(n)$ then

~~~math
                 \frac{G(0,R)-G(R,0)}{R}
                       \ \ge\ \left(\frac{\kappa}{4}-o(1)\right)
                                         \frac{R}{n}.                \tag{5}
~~~

A gain of the same order holds when replacing any fixed positive fraction of the $R$ weights by signed pairs. The count here is **slightly below** the half crossing. We have no lower bound of this order at the exact half crossing from (4).

## The sharp coefficient on one power orbit

Let $p$ be an $n$-bit odd prime and use $`y_i=2^i\bmod p`$ for $`0\le i<n`$. For $1\le M\le n$,

~~~math
         G(M,0)
              =M-\frac{\binom M2}{2n}
                    +O\left(\frac{M^3}{n^2}+\log_2(2M)\right).      \tag{6}
~~~

To prove this, first use the integer sum. Write $`r_i`$ for the number of occurrences at position $i$ and $`S_i`$ for the sum of their fair bits. At fixed counts these variables are independent. When $`r_i\le2`$ the loss $`r_i-\mathsf H(S_i)`$ is exactly $`\binom{r_i}2/2`$, since two fair bits sum to a variable of entropy $3/2$. For $`r_i\ge3`$ the error in this loss formula is $`O(\binom{r_i}3)`$. The sum of the expected pair counts is $\binom M2/n$ and that of the triple counts is $\binom M3/n^2$.

The entropy of the vector $`(S_i)`$ bounds that of the integer sum from above. For a lower bound condition on all bits at positions of multiplicity at least three, as well as those at double positions whose next position is occupied. The average number of bits so revealed is $O(M^3/n^2)$, by the triple count and

~~~math
          \mathbb E\sum_{i=0}^{n-2}\binom{r_i}2 r_{i+1}
                            =\frac{3(n-1)}{n^3}\binom M3 .
~~~

After subtracting the revealed contributions, every remaining double position has an empty position above it. Use the two binary places there to read $0,1,2$ uniquely and one place at each remaining single position. These places are disjoint, including the possible extra top place. The entropy lost on reduction is at most $`\log_2(M+1)`$ since the integer total is in $[0,M2^{n-1}]$ and $p\ge2^{n-1}$. This proves (6).

Thus if $n^{2/3}=o(M)$ and $M=o(n)$, any count $B$ giving $G(0,B)\ge G(M,0)-o(M^2/n)$ must satisfy

~~~math
                          M-B\le(1/4+o(1))M^2/n ,
~~~

simply because $G(0,B)\le B$. This proves optimality of the leading saving in (1) at $k=0$. The example also works with order greater than $p^{1/3}$ for arbitrarily large primes. Indeed primes up to $X$ failing that order condition divide the product of $2^r-1$ over $1\le r\le X^{1/3}$, giving $O(X^{2/3})$ such primes by taking logarithms. The elementary lower bound $\pi(X)\gg X/\ln X$ follows, for instance, by bounding the contribution of each prime in $\binom{2j}j$ by $2j$ using the factorial valuation formula.

The sharpness example concerns a comparison over **all** lists of powers. On a hypothetical sequence violating uniform growth, (5) still has a vanishing right side. To resolve the conjecture, one could instead show that $G(0,R)-G(R,0)\gg R$ in that sparse range on the long prime inputs. Indeed on the [inputs with an ordinary half crossing](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth), the deterministic first half crossing also satisfies $M\sim nH/\ln2$ by monotone comparison with Poisson counts at fixed smaller and larger multiples. Here $H$ is the log Mahler measure. The length can be chosen large enough to ensure $M/n^{2/3}\to\infty$. Then $R\sim M$ and both entropies are $R+o(R)$ by the [independent-positions theorem](the-entropy-of-samples-with-several-independent-positions.md#the-sampling-law). This leaves the uniform positive gain open.
