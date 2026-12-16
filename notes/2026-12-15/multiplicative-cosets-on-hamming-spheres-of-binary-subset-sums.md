# Multiplicative cosets on Hamming spheres of binary subset sums

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. For a uniform binary word $`w`$ of length $`n`$ write $`W(x)=\sum_{j=0}^{n-1}w_jx^j`$. With $`V`$ an independent copy of $`W`$, put $`K=1/\Pr(W(x)=V(x))`$. The support has size at least $`K`$. All unmarked logarithms are natural.

On a set of primes of relative density one, put

~~~math
 \ell=\left\lfloor\left(\frac{\log n}{16\log\log n}\right)^{1/4}\right\rfloor .
~~~

For all sufficiently large retained primes and every eligible $`x`$, let $`E`$ be contained in a union of at most $`n^{\ell/4}`$ multiplicative cosets, each of a subgroup of order at most $`R`$, where $`1\le R\le p-1`$. The subgroups and cosets can all differ, and $`E`$ may depend on $`p,x`$. With an absolute constant $`C`$,

~~~math
 \Pr(W(x)\in E)
 \ \le\ 2n^{-\ell/2}+\frac{K R^{1+1/\ell} n^{C\ell^2}}p .             \tag{1}
~~~

In particular, except for a fraction $`O(n^{-\ell/2})`$ of words, the endpoint is nonzero and $`K\operatorname{ord}_p W(x)>p^{1-2/\ell}`$. The same conclusion holds for the quotient of two independent endpoints, counting either zero endpoint among the exceptions. The bound concerns the original word distribution and allows any fixed power of $`n`$ as the number of cosets. The one-bit estimate has smaller explicit rank constants and gives a polynomial error in $`1/n`$ for the order test. [One-bit coset estimate](multiplicative-orders-of-almost-all-ordinary-subset-sums.md#concentration-in-multiplicative-cosets)

## A bound at any radius

Let $`1\le d,k\le n`$ be integers, let $`B=\binom nd`$ and put

~~~math
 \beta=\frac{4(2^d-1)}{n-d+1},\qquad
 J=1+\big(8(d+1)\big)^{4(d+1)^4(k+2d+3)} .
~~~

On one density-one set of primes, for all these parameters with $`\beta\le1/2`$ and every union of $`m`$ cosets as above, one has

~~~math
 \Pr(W(x)\in E)\ \le\ \frac{2mJ}{B}
         +\frac{K R^{1+1/k} n^{C d k}}p .                            \tag{2}
~~~

The radius-$`d`$ neighbors of a word are obtained by flipping a set of $`d`$ distinct bits. Call an edge from center to output good if its center and output values $`s,y`$ are nonzero and no nonempty subsum of the $`d+1`$ terms on the left of the following equation vanishes in the prime field:

~~~math
       \frac ys-\sum_{i\in I}\frac{\sigma_i x^i}{s}=1,\qquad
       y=s+\sum_{i\in I}\sigma_i x^i .
~~~

Here $`I`$ is the flip set and $`\sigma_i`$ is the output bit minus the center bit at $`i`$. Fix an output word of nonzero value $`y`$ and choose its backward flip set uniformly. The signs $`\sigma_i=2w_i^{\rm out}-1`$ are now fixed at every position. Order the chosen positions uniformly at random. Any bad edge satisfies one of

~~~math
          \sum_{i\in A}\sigma_i x^i=0,\qquad
          \sum_{i\in A}\sigma_i x^i=y
~~~

for a nonempty subset $`A`$ of the $`d`$ coordinate slots. The second equality with all slots includes the zero-center case. For fixed $`A`$, expose all slots except one in $`A`$. Its index is uniform on the $`n-d+1`$ unused positions. At most two choices give the required signed power, since $`1,x,\ldots,x^{n-1}`$ are distinct. A union bound gives bad-edge probability at most $`\beta`$ at each nonzero output. Thus at least a fraction $`(1-\beta)\Pr(W(x)\in E)`$ of all directed edges are good and end in $`E`$, however small the mass of $`E`$ is.

Call a center rich if some coset of a subgroup of size at most $`R`$ contains the outputs of at least $`J`$ good flip sets from that center. A center which is not rich has at most $`m(J-1)`$ good edges into $`E`$. Every center has $`B`$ edges, so it remains to bound the probability of a rich center. This event depends only on the center, $`x,p,d,k,R`$.

## Independent ratios at a rich center

On a dyad $`X<p<2X`$ with $`X`$ a power of two, retain primes for which every divisor $`r\ge n`$ of $`p-1`$ has $`\varphi(r)>n`$. Their complement has relative density zero. Draw an independent pair of binary words and take its difference polynomial $`D`$. If $`D\ne0`$ and $`D(x)=0`$, then an irreducible monic factor $`P`$ of the trimmed, sign-normalized $`D`$ marks $`x`$. Its complex root $`\alpha`$ is an algebraic unit of degree less than $`n`$ and $`M(P)\le\sqrt n`$, by Jensen and Parseval. It is nontorsion since a cyclotomic factor marking $`x`$ would have degree at least $`\varphi(\operatorname{ord}_p(x))>n`$. Polynomial evaluation at $`x`$ gives a homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$. [Prime sieve for the totient of the order](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

For a rich center use $`s=w(\alpha)`$ and $`y_I=s+\sum_{i\in I}\sigma_i\alpha^i`$. Goodness modulo $`p`$ implies every native center, output and relevant subsum is nonzero. Choose one anchor $`y_*`$ among the selected outputs. If their ratios $`y_I/y_*`$ have multiplicative rank $`a`$, the native solutions

~~~math
 \left(y_I/s,-\sigma_{i_1}\alpha^{i_1}/s,\ldots,
                      -\sigma_{i_d}\alpha^{i_d}/s\right),\quad i_1<\cdots<i_d,
~~~

lie in a subgroup of $`(\mathbb C^\times)^{d+1}`$ of rank at most $`a+d+2`$. Use the ratio group in the first coordinate, the anchor in that coordinate, the diagonal $`s^{-1}`$, and $`\alpha`$ in each of the last $`d`$ coordinates. Signs are torsion. The solutions are distinct since their last coordinates recover the indices at a nontorsion $`\alpha`$. Theorem 6.2 of Amoroso and Viada bounds the number of nondegenerate solutions to a unit equation in $`t`$ coordinates in a subgroup of rank $`u`$ by $`(8t)^{4t^4(t+u+1)}`$. With $`t=d+1`$ and $`a\le k-1`$ this number is strictly below $`J`$. The selected outputs therefore supply $`k`$ multiplicatively independent ratios. [Amoroso and Viada, Small points on subvarieties of a torus, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

## Averaging the resultants

Round $`R`$ up to the next power of two $`b`$, allowing $`b=R`$, and put $`T=\lfloor b^{1/k}\rfloor`$. The reduced ratios belong to a group of size at most $`b`$. Two of their $`(T+1)^k>b`$ products with exponents in $`[0,T]`$ coincide. Clearing this relation gives an integer polynomial $`A`$ with $`A(x)=0`$ and $`A(\alpha)\ne0`$. The prime divides the nonzero integer norm of $`A(\alpha)`$.

For fixed center and $`D\ne0`$ one may sum over at most $`n`$ factors, $`B^{k+1}`$ choices of flip sets including the anchor, and at most $`(2T+1)^k\le3^k b`$ choices of exponent differences. Each neighbor is a binary polynomial of degree below $`n`$. Each side of the cleared product uses at most $`2kT`$ factors, including the anchor. Thus $`\deg A\le2nkT`$ and $`\|A\|_1\le2n^{2kT}`$. For a nonzero norm, its log absolute value is bounded by $`(\deg P)\log\|A\|_1+(\deg A)\log M(P)=O(nkT\log(2n))`$. The sum of log norms is at most $`b^{1+1/k}n^{C_0dk}`$ for an absolute $`C_0`$, since $`B\le n^d`$. It covers all primes admitting a marked residue and a rich center for these data, uniformly over the witnessing coset.

Average over the independent center and word difference. For each $`p`$ the probability of the joint event at any fixed $`x`$ is $`(K^{-1}-2^{-n})\Pr(\text{rich at }x)`$. This is bounded by the probability that some eligible $`x`$ witnesses the event with subgroup size at most $`b`$. Outside primes of total log weight at most $`Xn^{-6}`$, Markov's inequality bounds this latter probability by $`b^{1+1/k}n^{C_0dk+6}/X`$. Union over the $`O(n)`$ dyadic values of $`b\le4X`$ and all $`d,k\le n`$ costs $`o(X)`$ log weight. The retained dyads give one density-one set of primes. Restore the identical-word term using $`2^{-n}\le1/p`$ and use $`b<2R`$. Multiplying the rich-center bound by $`1/(1-\beta)\le2`$ and enlarging the absolute constant proves (2).

## Growing radii and zero endpoints

Take $`d=k=\ell`$ from (1). Then $`\beta=o(1)`$, $`\log B=(1-o(1))\ell\log n`$, and $`\log J=(3/16+o(1))\ell\log n`$. The last constant follows from $`\ell^4\sim\log n/(16\log\log n)`$ and $`\log(8(\ell+1))\sim(\log\log n)/4`$. Consequently $`mJ/B\le n^{-\ell/2}`$ for $`m\le n^{\ell/4}`$ eventually, proving (1).

One can also preserve the exponent from the one-bit order estimate. For $`d=\lfloor(\log n)^{1/8}\rfloor`$ and $`k=\lfloor\sqrt{\log n}\rfloor`$ one has $`\log J=O((\log n)\log\log n)=o(d\log n)`$. Hence (2) again gives first term at most $`2n^{-d/2}`$ whenever $`m\le n^{d/4}`$. The same zero-endpoint and order estimates below, with this $`d,k`$ in place of $`\ell,\ell`$, give $`K\operatorname{ord}_p W(x)>p^{1-2/k}`$ outside a fraction $`O(n^{-d/2})`$. The exponential loss $`p^{-1/k}`$ absorbs $`n^{Cdk+d/2}`$.

To bound the atom at zero, put $`A_x=\{\pm x^j:0\le j<n\}`$. Every zero word has $`n`$ one-bit neighbors with values in $`A_x`$. Each word in $`A_x`$ has at most two neighbors of value zero. Counting both ends gives $`\Pr(W(x)=0)\le(2/n)\Pr(W(x)\in A_x)`$. For $`K\le\sqrt p`$, apply (1) with $`R=1`$ and at most $`2n`$ singleton cosets to obtain $`\Pr(W(x)=0)=O(n^{-\ell/2-1})`$. Here $`p^{-1/2} n^{C\ell^2}=o(n^{-\ell/2})`$. For $`K>\sqrt p`$ the squared mass of any one atom is at most $`1/K`$, giving the same conclusion.

Finally, on a further density-one set $`\tau(p-1)\le n^2`$, by the normal order of the divisor count for shifted primes. The nonzero residues of order at most $`R=p^{1-2/\ell}/K`$ are contained in at most $`\tau(p-1)`$ subgroups of order at most $`R`$. If $`R\ge1`$, the second term of (1) is at most $`p^{-1/\ell}n^{C\ell^2}=o(n^{-\ell/2})`$. If $`R<1`$ all nonzero residues exceed it. For an independent quotient, condition on any nonzero denominator, which translates the subgroups into cosets, and add the probabilities of zero inputs. This proves the claimed exceptional fraction for words and for pairs of words. A bound ruling out slow multipliers whose endpoints have these large orders remains open. [Divisor count for shifted primes](multiplicative-orders-of-almost-all-ordinary-subset-sums.md#from-cosets-to-the-order-of-an-individual-endpoint)
