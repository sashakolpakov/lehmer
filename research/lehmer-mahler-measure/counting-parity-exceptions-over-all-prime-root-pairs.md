# Counting parity exceptions over all prime–root pairs

Put $`m=m_p=\lceil D\log p\rceil`$ and let $`S_j(y)`$ be the set of binary sums on $`1,y,\ldots,y^{j-1}`$, with $`s_j(y)=|S_j(y)|`$. Say that parity **separates** at $`y`$ if

```math
                   s_{2m}(y)=s_m(y^2)^2 .
```

Equivalently every collision at $`y`$ already holds on the even and odd positions separately. Use the same definition in characteristic zero and in the prime field. A mark $`x\in\mathbb F_p^\times`$ is eligible here if it has odd order at least $`(\log_2 p)^2`$. Write $`\mathcal E_p`$ for the eligible marks where parity separates. Each satisfies $`s_m(x^2)\le\sqrt p`$. [The binary parity test](one-binary-collision-tests-the-mahler-gap.md)

For sufficiently large fixed $`D`$ the dyadic interval $`X<p\le2X`$ has an explicit finite list of reciprocal unit polynomials at $`x^2`$. Write $`\sigma=O(\log D/D)`$ for its counting exponent, specified below. **At most $`X^{\sigma+o(1)}`$ pairs $`(p,x)`$, with $`x\in\mathcal E_p`$, lack a lift from that list at which parity itself separates at width $`2m_p`$.** This bound counts individual roots even when several roots of different polynomials occur at the same prime. In particular the mean number of these exceptions per prime tends to zero.

There is a two-sided comparison at smaller support sizes. Fix $`0<\delta<1/(2\log_2 3)`$ and take $`D`$ sufficiently large in terms of $`\delta`$. For each eligible $`x`$ define

- $`b_p(x)=1`$ if $`x\in\mathcal E_p`$ and $`s_m(x^2)\le p^\delta`$, and $`b_p(x)=0`$ otherwise.
- $`v_p(x)`$ counts the **distinct** monic irreducible nontorsion unit polynomials $`R`$ with $`R(x)=0\bmod p`$ such that, at a complex root $`\beta`$, parity separates at width $`2m`$ and $`s_m(\beta^2)\le p^\delta`$. Both conditions are invariant under conjugacy.

Then, with $`\lambda=\log_2 3`$ and $`e=\max(2\sigma,\sigma+2\lambda\delta)<1`$,

```math
 \sum_{X\lt p\le2X}\ \sum_{x\ \mathrm{eligible}}
             |b_p(x)-v_p(x)|\ \le\ X^{e+o(1)}.                         \tag{1}
```

After division by the number of primes on the dyad, even the mean absolute discrepancy, with each repeated label charged, tends to zero. The native count on the right side of the comparison still tests whether each polynomial has the indicated eligible root modulo $`p`$. No estimate for the frequency of splitting in a varying field is required. All limits take $`X\to\infty`$ at fixed $`D,\delta`$.

## One witness for each native failure

Use $`j=\lceil\pi e^3\log(32D)\rceil`$ and $`\sigma=j/(2D)`$. Take $`D`$ large enough that $`D>2j`$ and $`j/D`$ is below the logarithm of the plastic number. On the dyad let $`\mathcal Q_X`$ consist of monic irreducible reciprocal nontorsion unit polynomials of degree at most $`\log(2X)`$ and log Mahler measure at most $`j/D+1/\sqrt{\log X}`$. The all-prime inverse at the square-root support threshold puts a root of this list at every eligible $`z`$ with $`s_m(z)\le\sqrt p`$. Indeed its level-one argument gives degree at most $`\log p`$ and log measure less than $`\log p/\lfloor m/j\rfloor=j/D+O_D(1/\log p)`$. The fixed-cap polynomial count of Dubickas and Konyagin gives $`|\mathcal Q_X|\le X^{\sigma+o(1)}`$. Passing to a fixed cap above $`j/D`$ and then decreasing it justifies this exponent with the displayed varying cap. [All-prime inverse and polynomial count](root-at-the-square-root-support-threshold.md#a-short-list-containing-a-root-at-every-prime)

For $`Q\in\mathcal Q_X`$ take all irreducible monic factors $`R`$ of $`Q(T^2)`$, and denote the resulting list by $`\mathcal R_X`$. For a root $`\beta`$ of such a factor, set $`\alpha=\beta^2`$. Then $`Q`$ is the minimal polynomial of $`\alpha`$, and $`[\mathbb Q(\beta):\mathbb Q(\alpha)]\le2`$. In particular there are at most two factors per base polynomial, $`\deg R\le2\log(2X)`$, and $`H(R)=\log M(R)\le H(Q)`$ by multiplicativity and $`M(Q(T^2))=M(Q)`$. Each $`x\in\mathcal E_p`$ is a root of some $`R`$ on this list since $`z=x^2`$ has the same order as $`x`$.

Fix $`R`$ and a width $`m`$ occurring on the dyad. If parity does not separate natively, choose one pair of signed words $`E,O`$ of width $`m`$ such that

```math
                 E(\alpha)+\beta O(\alpha)=0,\qquad E(\alpha)\ne0 .
```

Whenever $`R(x)=0`$ the full relation reduces at $`x`$. Thus if $`x\in\mathcal E_p`$, the nonzero algebraic integer $`E(\beta^2)`$ must vanish there. Its absolute norm in $`\mathbb Q(\beta)`$ has logarithm bounded by $`(\deg R)\log m+2(m-1)H(R)=O_D(\log X\log\log X)`$. At a fixed prime the distinct reduced roots of $`R`$ give distinct comaximal evaluation ideals of index $`p`$ in $`\mathbb Z[\beta]`$. If the element vanishes at $`a`$ such roots, the product of their ideals contains its principal ideal, so $`p^a`$ divides its norm. Consequently at most $`O_D(\log\log X)`$ prime–root pairs can annihilate this chosen witness on the dyad. This counts roots of the reduction without multiplicity and also applies at ramified primes.

There are $`O_D(1)`$ widths and at most $`2|\mathcal Q_X|`$ factors. Summing proves the stated $`X^{\sigma+o(1)}`$ bound even for incidences $`(p,x,R)`$ with a native failure and a separating reduction. It does not bound the number of reductions of genuinely separating native sources.

If $`Q(T^2)`$ is irreducible, a root $`\beta`$ separates natively at every width by quadratic independence. Otherwise a separating native lift must have $`d=\deg R=\deg Q`$ and $`H(R)=H(Q)/2`$, by the absolute height of a square. In this second case separation forces

```math
          d\log(1+4m)\ \ge\ 2m\big(I(H(Q))-H(Q)/2\big),              \tag{2}
```

where the native binary estimate gives $`\log s_m(\alpha)\ge m I(H(Q))`$ and $`I(t)/t\to1`$ as $`t\downarrow0`$. Indeed at each embedding scale the coordinates of $`S_{2m}(\beta)`$ by $`\max(1,|\sigma'(\beta)|^{2m-1})^{-1}`$. They lie in a product of intervals and disks of radius $`2m`$, with separation at least $`M(R)^{-(2m-1)/d}`$ in the maximum norm by integrality of nonzero difference norms. Packing in real dimension $`d`$ gives $`s_{2m}(\beta)\le(1+4m)^d e^{(2m-1)H(R)}`$. This proves (2). With $`D`$ sufficiently large and Dobrowolski's bound it follows that $`d\gg_D(\log p)(\log\log\log p)^3/(\log\log p)^4`$ for growing primes. Thus the second possibility requires growing degree even after averaging over every prime on the dyad. [Native binary atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Comparing the two counts on the entire dyad

Set $`T=(2X)^\delta`$. Every polynomial counted by $`v_p(x)`$ has base polynomial $`Q\in\mathcal Q_X`$ for all large $`X`$. In fact at $`\alpha=\beta^2`$ the first $`\min(d,m)`$ binary positions give distinct sums, where $`d=\deg Q`$. Since $`2^m>T`$, this gives $`d\le\log T/\log2<\log(2X)`$ in the range of (1). Also $`I(H(Q))\le\log T/m\le\delta/D+o(1)`$, so $`H(Q)<j/D`$ for sufficiently large fixed $`D`$ by monotonicity and $`I(t)/t\to1`$. Smyth's theorem then makes $`Q`$ reciprocal. In particular the native count as defined without a degree restriction is finite. [Native support and log measure](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

First bound the incidences $`(p,x,Q)`$ with $`s_m(x^2)\le p^\delta`$, $`Q(x^2)=0`$, and $`s_m(\alpha)>2T`$ in the preliminary pool. Choose two independent uniform values from $`S_m(\alpha)`$, with one binary representative per distinct value. A pair of unequal values has difference of log norm at most $`d\log m+mH(Q)`$. By the comaximal-ideal argument the sum over marked $`(p,z)`$ of the probability that unequal values coincide at $`z`$ is $`O_D(\log\log X)`$ per $`Q,m`$. Passing from $`z`$ to $`x^2=z`$ costs at most a factor two. At an indicated incidence this extra probability is at least $`1/s_m(x^2)-1/s_m(\alpha)\ge1/(2T)`$, by Cauchy–Schwarz applied to the reduced distribution. The number of these incidences is therefore at most $`X^{\sigma+\delta+o(1)}`$. [Uniform native representatives](root-at-the-square-root-support-threshold.md#comparing-support-sizes-at-the-full-width)

Now fix $`Q,m`$ with $`s_m(\alpha)\le2T`$ and a factor $`R`$ as above. The ordinary width-$`2m`$ native support at $`\beta`$ always has size at most $`s_m(\alpha)^2`$ by splitting a word into even and odd positions. Central symmetry and the sharp binary-to-ternary sumset bound imply that the differences of these native values take at most $`(2T)^{2\lambda}`$ distinct values. Choose one signed representative for each nonzero value. Its log norm is at most $`(\deg R)\log(2m)+2mH(R)`$, so each contributes at most $`O_D(\log\log X)`$ pairs $`(p,x)`$ on the dyad. Across the entire list and the possible widths there are at most $`X^{\sigma+2\lambda\delta+o(1)}`$ incidences $`(p,x,R)`$ where the full partition differs. At every other incidence the full partition and its even-only restriction agree exactly, so both separation and the cutoff $`p^\delta`$ agree. [Sharp digit-alphabet comparison](sharp-comparison-of-digit-alphabets-for-subset-sums.md)

Finally, for distinct $`R_1,R_2\in\mathcal R_X`$, a common reduced root requires $`p`$ to divide their nonzero resultant. Bounded log measures and degrees $`O(\log X)`$ give log absolute resultant $`O_D((\log X)^2)`$ by multiplying the pairwise root differences. Each such prime has $`O(\log X)`$ common roots. Thus the sum over $`p,x`$ of the number of unordered label pairs at that mark is at most $`X^{2\sigma+o(1)}`$.

A modular mark counted by $`b_p`$ has some preliminary label. If it has no native counterpart, this incidence is charged either to the large native support or to a change of the partition. A native label counted without a matching modular mark is itself charged to a change of the partition. At a matching mark with $`v_p(x)>1`$, the excess $`v_p(x)-1`$ is at most the number of unordered pairs of labels there. These three charges prove (1) without discarding any unrelated mark at the same prime.
