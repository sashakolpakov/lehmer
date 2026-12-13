# The cost of one half at the roots of a fixed polynomial

Fix a primitive irreducible $`P\in\mathbb Z[T]`$ of degree $`d\ge1`$, positive leading coefficient $`a`$, nonzero constant and Mahler measure $`M>1`$. At an odd prime with $`p\nmid aP(0)`$, let $`x\in\mathbb F_p`$ be any root of $`P`$. Write $`s_n(p,x)`$ for the smallest coefficient one-norm of an integer polynomial $`F`$ of degree below $`n`$ with $`F(x)=1/2`$. The corresponding maximum over all target residues is $`D_n(p,x)`$.

At every such prime and every $`n\ge d`$,

```math
 D_n(p,x)\ll_P n+(p/M^n)^{1/d}.
 \tag{1}
```

If $`\overline P\in\mathbb F_2[T]`$ has positive degree, the matching estimate at logarithmic widths is

```math
 s_n(p,x)\asymp_{P,C}\max\{\log p,(p/M^n)^{1/d}\},
 \qquad d\le n\le C\log p.
 \tag{2}
```

For each fixed $`C>0`$, (2) holds simultaneously for all indicated widths and roots outside a set of primes of density zero. Its power lower bound $`2s_n+1\ge(p/M^{n-1})^{1/d}`$ holds at every width and every root prime. When $`\overline P=1`$, the fixed word $`(1-P)/2`$ reaches one half as soon as $`n\ge d+1`$. At $`n=d`$ the power lower bound holds in both cases by degree. [The single-target resultant bound](a-single-rational-target-for-the-mahler-gap.md#the-worst-cost-exponent-at-a-prescribed-width)

## Covering in the space of conjugates

Take a root $`\alpha`$ in characteristic zero and the rank-$`d`$ lattice $`O_n=\sum_{j<n,\,j\ge0}\mathbb Z\alpha^j`$ in the real embedding space of $`\mathbb Q(\alpha)`$, using one complex coordinate for each conjugate pair. For $`m\ge d`$, the order of $`\alpha^m`$ modulo $`O_m`$ is exactly $`a`$. Indeed the relation $`T^{m-d}P`$ gives one inclusion, and every integral relation of degree $`m`$ has leading coefficient divisible by $`a`$ by Gauss's lemma. Hence $`\mathop{\mathrm{covol}}(O_n)=c_P a^{-(n-d)}`$. Evaluation at $`x`$ gives a well-defined surjection $`O_n\to\mathbb F_p`$, again by Gauss's lemma. Denote its kernel by $`I_n`$.

Scale each expanding conjugate coordinate by $`|\sigma\alpha|^{-n}`$ and leave the other coordinates fixed. Counting each complex coordinate twice in the real determinant, the scaled covolume of $`I_n`$ is $`c_P a^d p/M^n`$. Minkowski's first theorem gives a nonzero $`z\in I_n`$ of scaled norm $`O_P((p/M^n)^{1/d})`$. Multiplication by $`a\alpha`$ preserves $`O_n`$ by the shifted leading relation and preserves $`I_n`$ by evaluation. Consequently

```math
                   z,\ (a\alpha)z,\ldots,(a\alpha)^{d-1}z
```

are $`d`$ independent kernel vectors with the same scaled bound up to a constant depending on $`P`$. Rounding coordinates in this basis puts an integral representative $`y\in O_n`$ of any residue in the scaled box of radius $`O_P((p/M^n)^{1/d})`$.

Split the embedding vector of $`y`$ into its expanding and remaining coordinates. Express the latter in the real basis $`1,\alpha,\ldots,\alpha^{d-1}`$. For the expanding part first multiply coordinatewise by $`\alpha^{-(n-d)}`$, use the same basis, and shift the resulting word by $`n-d`$. The two real words together have coefficient one-norm $`O_P((p/M^n)^{1/d})`$. Their sum agrees with an integral word for $`y`$ at every conjugate. The difference is $`P`$ times a real polynomial of degree below $`n-d`$. Subtract $`P`$ times its coefficientwise rounding from the integral word. The cost increases over the real word by at most $`(n-d)\|P\|_1/2`$. This proves (1), also when the first and last $`d`$ positions overlap.

## The logarithmic lower bound

For $`\deg\overline P>0`$, no polynomial $`2F-1`$ is divisible by $`P`$ over $`\mathbb Q`$, by integral division and reduction modulo two. Every successful word therefore satisfies

```math
             p\le |\mathrm{Res}(P,2F-1)|
                 \le (2\|F\|_1+1)^d M^{n-1}.
```

For $`p\in[X,2X]`$ use the single width $`N=\lceil C\log(2X)\rceil`$. The number of words of cost at most $`uN`$ is at most $`\exp(Nh(u))`$, where

```math
 h(u)=\inf_{0\lt t<1}\left(\log\frac{1+t}{1-t}-u\log t\right).
```

This follows by summing $`t^{\|F\|_1}`$ over the integer coefficient vectors. As $`u\downarrow0`$, $`h(u)\to0`$. Choose $`u>0`$ with $`Ch(u)<1`$. Each nonzero resultant has logarithm of absolute value $`O_{P,C}(\log X)`$ and supplies only $`O_{P,C}(1)`$ prime divisors in the interval. The exceptional primes number $`O_{P,C}(X^{Ch(u)})`$. At all other primes the width-$`N`$ cost exceeds $`uN`$, and decreasing width preserves this lower bound. This proves (2).

For completeness, at each of the finitely many widths $`1\le n<d`$, the density-one law is $`s_n(p,x)=p^{1/n+o(1)}`$ in both parity cases. For fixed $`\epsilon>0`$ remove primes dividing a resultant of $`P`$ with any nonzero $`F`$, or with $`2F-1`$, for $`\deg F<n`$, $`\|F\|_1\le X^{1/n-\epsilon}`$ (including $`F=0`$ in the second test). All resultants in these tests are nonzero by degree. The cost of exclusion is $`O_{P,n}(X^{1-n\epsilon})`$ primes when $`0<\epsilon<1/n`$. The first test bounds the Euclidean minimum of the index-$`p`$ kernel in $`\mathbb Z^n`$ below by $`\gg_n X^{1/n-\epsilon}`$. Minkowski's second theorem bounds its last successive minimum above by $`O_n(X^{1/n+(n-1)\epsilon})`$. Rounding with $`n`$ independent vectors at that scale gives the upper bound for every target. The second test gives the lower bound for one half. Taking $`\epsilon=2\log\log X/(n\log X)`$ directly gives a single density-one set with logarithmic factors in these bounds.

## Which multipliers have polynomial cost?

Fix $`n=\lceil C\log p\rceil`$ and $`\delta>0`$. Put $`e_P=(1-C\log M(P))/\deg P`$ and take all polynomials as above up to sign. For $`\delta`$ unequal to every positive $`e_P`$ with $`\deg\overline P>0`$, at every sufficiently large prime and every $`x`$ of order at least $`(\log_2 p)^2`$ one has

```math
 s_n(p,x)>p^\delta
 \quad\Longleftrightarrow\quad
 P(x)=0\ \text{for some }P\text{ with }\deg\overline P>0,\ e_P>\delta.
 \tag{3}
```

The source list on the right is finite: $`\deg P<1/\delta`$, $`\log M(P)<1/C`$, and the coefficients are bounded by $`2^{\deg P}M(P)`$. Each of its roots passes the cost threshold by the resultant lower bound. In the reverse direction use the marked-factor bound for a diameter exceeding $`p^\delta`$, with slope cutoff $`(\delta/2)\log p`$. It confines $`x`$ to a root of a finite list of noncyclotomic $`Q`$ with $`\deg Q\le 2/\delta`$ and $`\log M(Q)=O_{C,\delta}(1)`$. A polynomial reducing to one supplies a bounded-cost word. For every remaining $`Q`$, (1) gives $`s_n(p,x)\ll_{C,Q}\log p+p^{e_Q}`$. This proves (3). At a boundary value $`\delta=e_Q>0`$ the two pointwise bounds give $`s_n(p,x)\asymp_{C,Q}p^\delta`$ at its roots. [The marked-factor inverse](a-single-rational-target-for-the-mahler-gap.md#the-worst-cost-exponent-at-a-prescribed-width)

In particular, at an exponent covered by (3), the prime mean of the number of eligible multipliers above the threshold is exactly the number of polynomials in the list. Distinct polynomials have disjoint residue roots outside finitely many primes. By Chebotarev the mean number of roots of each irreducible polynomial is the mean number of fixed points of a transitive permutation group, which is one. Removing roots of small multiplicative order changes the mean by $`o(1)`$: on each dyadic interval they occur only among prime divisors of the nonzero integers $`\mathrm{Res}(P,T^j-1)`$, $`j\le(\log_2(2X))^2`$, whose total log absolute value is $`O_P((\log X)^4)`$. Thus the finite census concerns every eligible multiplier at the stated threshold, including those originally specified without a characteristic-zero source.
