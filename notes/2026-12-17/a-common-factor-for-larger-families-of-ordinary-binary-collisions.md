# A common factor for larger families of ordinary binary collisions

Let $`n=\lceil\log_2p\rceil`$ at a prime $`p`$, with $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Let $`Y_n(x)`$ count distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ and put $`g=\ln Y_n(x)/n`$. A collision row $`F`$ is the nonzero signed difference of two binary words with equal sums. Write $`L(F)=\max_{|z|=1}|F(z)|`$. This is at most the number of differing sites. Give a row multiplicity $`r(F)=2`$ if $`F(x^{-1})=0\bmod p`$ as well, and $`r(F)=1`$ otherwise.

Fix $`\epsilon>0`$. On any sequence with $`g\to0`$, at every sufficiently large input there is **one monic irreducible reciprocal nontorsion unit polynomial** $`Q`$ with $`Q(x)=0\bmod p`$ and $`\ln M(Q)\le g+o(g)`$ that divides, simultaneously, every collision row satisfying

~~~math
        \ln L(F)\ \le\ r(F)(\ln2-\epsilon)\frac{\ln(1/g)}{g}.          \tag{1}
~~~

One may use the weight in place of $`L(F)`$. The rows may span all $`n`$ positions. The threshold in (1) also doubles for every reciprocal or antireciprocal row after trimming zeros from the ends. The previous simultaneous conclusion applied up to weight $`\exp(c/g)`$ for an absolute $`c>0`$. [Moving degree and measure estimates](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

Indeed, put $`v=\ln(1/g)`$. The inverse theorem gives $`Q`$ with degree $`D`$, log measure $`h`$, and

~~~math
       h\le g+O(e^{-c/g}),\qquad
       h+\frac Dn(v-\ln v-C)\le g+Cg^3 .
~~~

Thus $`D/n\le(1+o(1))g/v`$. For sufficiently small $`g`$ the polynomial is reciprocal by the lower bound for nonreciprocal units. Consequently $`Q`$ has reduction roots $`x`$ and $`x^{-1}`$, distinct since their order is at least $`n`$. If $`Q`$ does not divide $`F`$ then their resultant is a nonzero multiple of $`p^{r(F)}`$. In fact multiplication by $`F`$ on the integral power basis modulo $`Q`$ has determinant the resultant. Its nullity modulo $`p`$ is the degree of the reduced gcd, at least $`r(F)`$, so the stated divisibility follows from the Smith form. [Smyth, *On the product of the conjugates outside the unit circle of an algebraic integer*](https://doi.org/10.1112/blms/3.2.169)

By the maximum principle for $`F`$ and its reversal, $`|F(z)|\le L(F)\max(1,|z|)^{\deg F}`$. Taking norms over the roots of $`Q`$ shows that every row missed by this particular $`Q`$ satisfies

~~~math
       r(F)\frac{\ln p}{n}\le \frac Dn\ln L(F)+h .
~~~

Here $`(\ln p)/n=\ln2+O(1/n)`$. Under (1) the right side is at most $`r(F)(\ln2-\epsilon)(1+o(1))+o(1)`$, uniformly over all rows. This is a contradiction. A reciprocal or antireciprocal trimmed collision at $`x`$ also vanishes at $`x^{-1}`$ by reversal.

## Growth from a family with no common reciprocal factor

At each input take any nonempty family of collision rows whose gcd in $`\mathbb Q[T]`$ has no reciprocal nontorsion irreducible factor vanishing at $`x`$ modulo $`p`$. For the reduction condition take each factor primitive integral with positive leading coefficient. It suffices, for example, that the gcd after trimming is cyclotomic or constant. Put $`B=\max_F (\ln L(F))/r(F)`$. For any sequence of such prime-field inputs with $`B\to\infty`$,

~~~math
            \liminf \frac{gB}{\ln B}\ \ge\ \ln2 .                       \tag{2}
~~~

For bounded $`B`$ there is a uniform positive exponential rate for the ordinary subset sums on this class. Neither conclusion depends on how many rows are used or on their relative positions.

To prove (2), only subsequences with bounded $`gB/\ln B`$ need consideration. Then $`g\to0`$ and $`\ln(1/g)\ge\ln B-O(\ln\ln B)`$. At least one row is missed by the common $`Q`$, so the resultant bound gives $`gB\ge(\ln2-o(1))\ln(1/g)`$. The same bound precludes $`g\to0`$ if $`B`$ is bounded. In particular for arbitrary families of rows of weight at most $`w\to\infty`$ satisfying the gcd condition, one has $`g\ge(\ln2-o(1))\ln\ln w/\ln w`$. If every row also vanishes at $`x^{-1}`$, the leading constant in this last estimate doubles.

If $`\limsup g\ln n/\ln(1/g)<\ln2`$ along a sequence with $`g\to0`$, (1) covers **every** full-width collision, since its weight is at most $`n`$. On those inputs the entire ordinary binary partition at $`x`$ is the partition at a complex root of $`Q`$. The forward implication follows from (1), and native equality implies modular equality since $`Q(x)=0\bmod p`$. For a single collision within a sufficiently short interval the factor can be identified from that row alone, giving a fixed-level modular reading of the growth rate. [One short row and the Newton slope](the-middle-newton-slope-on-a-fixed-modular-curve-for-binary-collisions.md#reading-the-slope-from-one-ordinary-binary-collision)

## A test using only counts on disjoint masks

Choose disjoint nonempty sets of positions $`D_1,\ldots,D_q`$ in the original word. Write $`U=\bigcup_a D_a`$, $`m=|U|`$, and $`Y(D)`$ for the number of different subset sums on $`D`$ at $`x`$. If

~~~math
        Y(U)<1+\sum_{a=1}^q(Y(D_a)-1)+\sum_{a\lt b}|D_a||D_b|,
~~~

then, along any sequence of these inputs with $`m\to\infty`$,

~~~math
                 \liminf\,g\,\frac{\ln m}{\ln\ln m}\ \ge\ \ln2 .
~~~

For bounded $`m`$ the full binary word has a uniform positive exponential rate on these inputs. Indeed the reverse weak inequality holds for subsets of powers of every nontorsion algebraic unit by the independent-subset theorem for disjoint masks. Native equalities for any candidate $`Q`$ marked at $`x`$ always reduce to modular equalities. If all the modular equalities on $`U`$ lifted, the subset counts on $`U`$ and its masks would be the native ones, contradicting the strict inequality. Thus the family of all collision rows on $`U`$ has no common nontorsion unit factor vanishing at $`x`$. All rows have weight at most $`m`$ and (2) applies in its weight version. This test uses the observed supports and cardinalities of the masks. [Independent subsets and the excess support on disjoint masks](adding-the-surplus-over-independent-subsets-on-disjoint-power-masks.md)

The unrestricted problem still includes multipliers whose collision rows share a small-measure reciprocal factor and whose mask counts satisfy the weak inequality. A uniform positive exponent there remains open.
