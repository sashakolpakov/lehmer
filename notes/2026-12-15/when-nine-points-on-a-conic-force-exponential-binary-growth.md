# When nine points on a conic force exponential binary growth

Let $`n=\lceil\log_2 p\rceil`$ at an odd prime, let $`x\in\mathbb F_p^\times`$ have order at least $`n`$, and let $`Y`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Put $`A_t=\{x^j:0\le j<t\}`$. At **every prime**, if nine distinct points of $`A_{2n}\times A_{2n}`$ lie on a single irreducible conic over $`\mathbb F_p`$ with nonzero coefficients at $`1,U^2,V^2`$, then $`Y>\exp(n/55)`$.

On a set of primes of relative density one, uniformly in $`x`$, nine such points already imply $`Y>p^{3/8}`$ for the much larger grid $`A_t\times A_t`$, with

~~~math
 t=\left\lfloor p^{1/11-1/\sqrt{\log\log p}}\right\rfloor .
~~~

The coefficients of the conic can depend on $`p`$ and $`x`$. The logarithmic window defining $`Y`$ is fixed throughout. The test also works on the grid of ratios of ordinary binary words and their reversals described below. An argument forcing a qualifying incidence at every slow multiplier remains open.

## Inversion of the rank of a monomial evaluation matrix

Fix $`k\ge1`$. Take as columns the $`m=(k+1)(k+2)/2`$ monomials $`U^aV^b`$ of total degree at most $`k`$, and take as rows any chosen grid points $`(x^{i_j},x^{h_j})`$. Replace $`x`$ by an indeterminate $`T`$ in an $`m`$-row determinant and call the result $`D(T)`$. For $`0\le i_j,h_j<t`$ it satisfies

~~~math
 \|D\|_1\le m!,\qquad \deg D\le A_k(t-1),\qquad
 A_k=\sum_{a+b\le k}(a+b)=k(k+1)(k+2)/3.
~~~

The same bounds hold for every square minor of smaller order. A zero determinant poses no problem.

Suppose $`x`$ is marked by a monic, irreducible, reciprocal unit polynomial $`P`$ of degree $`d`$ and log Mahler measure $`H`$, so $`P(x)=0`$ in the prime field. A determinant vanishing at $`x`$ must vanish at a root $`\alpha`$ of $`P`$ if

~~~math
 d\log(m!)+A_k(t-1)H<\log p .
~~~

Indeed otherwise the nonzero norm of $`D(\alpha)`$ is divisible by $`p`$ and bounded above by $`\|D\|_1^d\exp((\deg D)H)`$. The automorphism $`\alpha\mapsto\alpha^{-1}`$ then implies vanishing at $`x^{-1}`$ by reduction. Conversely one can start at $`x^{-1}`$ with the same polynomial $`P`$. Thus evaluation on any row set and any subset of the columns has exactly the same rank before and after inversion of both coordinates. The argument works with a sparse list of monomials as well, with its cardinality in place of $`m`$ and the sum of its total degrees in place of $`A_k`$. Any exponent lists in the two grid coordinates may be used. Translating each list by a fixed integer only scales the columns by nonzero constants.

At $`Y\le e^{n/55}`$ the established all-prime lift gives $`n\ge256`$, $`d\le(\log p)/12`$ and $`H<19/1000`$, with $`P`$ reciprocal. For $`k=2`$, $`m=6`$ and $`A_k=8`$. Taking $`t=2n`$ in the preceding bound costs at most

~~~math
 \frac{\log720}{12}\log p+16n(19/1000)<\log p,
~~~

since $`\log720<6.58`$ and $`n/\log p<256/(255\log2)`$. More generally write $`g=(\log Y)/n`$. For every fixed $`k`$ and $`\eta\in(0,\log2)`$, along any sequence $`g\to0`$ all the rank identities hold for $`t\le ((\log2-\eta)/A_k)n/g`$. The moving inverse bound gives $`d/n=O(g)`$ and $`H\le g+O(e^{-c/g})`$ for the same marked polynomial, which is reciprocal at small $`g`$. Substituting these two bounds gives the strict norm inequality. [Fixed quantitative lift](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts) · [Moving quantitative lift](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

## Intersection with the inverted curve

Let some of the grid points lie on an irreducible polynomial $`F(U,V)`$ over $`\mathbb F_p`$ of degree $`k`$ having all three coefficients at $`1,U^k,V^k`$ nonzero. Their monomial evaluation matrix has rank below $`m`$. Inversion of the rank gives a nonzero polynomial $`Q`$ of degree at most $`k`$ vanishing on the inverted points. The original points thus also lie on

~~~math
 W(U,V)=U^k V^k Q(U^{-1},V^{-1}),\qquad \deg W\le 2k .
~~~

The polynomial $`F`$ cannot divide $`W`$. The exponent polygon (convex hull of occupied sites) of $`F`$ is the full triangle with vertices $`(0,0),(k,0),(0,k)`$. That of $`W`$ is contained in its reflection in $`(k/2,k/2)`$. The width in each coordinate adds under multiplication, since the extremal coefficients multiply in an integral domain. A quotient $`W/F`$ would therefore be a monomial times a scalar. The two coordinate ranges would force this monomial to be constant, while $`(0,0)`$ is outside the reflected triangle. Irreducibility over the prime field now gives coprimality there and over its algebraic closure: a shared geometric component would give a shared factor over $`\mathbb F_p`$ on taking its Frobenius orbit. Plane Bézout bounds the number of these distinct points by $`2k^2`$. For $`k=2`$ the ninth point is impossible at the low-support mark.

## A simultaneous sieve for power windows

In each large dyad $`X<p\le2X`$, use the established catalogue of at most $`\exp(O(\log X/\log\log X))`$ monic irreducible unit polynomials of degree $`O(\log X)`$ and bounded Mahler measure. On a set of primes of relative density one it supplies a reciprocal label $`P`$ for every eligible mark with $`Y\le p^{3/8}`$. In detail, the label has measure below $`13/10`$ and hence is reciprocal by Smyth. The lower-order exceptions are absorbed in the same density-zero set. [Catalogue, degree and threshold for all eligible marks](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes)

For each fixed $`k`$ the whole degree-$`k`$ conclusion holds with

~~~math
 t=\left\lfloor p^{1/(2m-1)-1/\sqrt{\log\log p}}\right\rfloor
~~~

at every sufficiently large prime of a density-one set. To count determinants in the dyad let $`T`$ be the maximum of these widths. Translate both exponent columns so the first row has indices zero. The determinant changes only by a Laurent monomial; the other $`2m-2`$ exponent differences are integers of magnitude below $`T`$. Thus there are $`O_k(T^{2m-2})`$ patterns, including the smaller minors. After trimming a Laurent monomial, each determinant has span $`O_k(T)`$, and its nonzero norm at each candidate source costs $`O_k(\log X+T)`$ on the logarithmic scale. The sum of these costs over the entire catalogue and all patterns is

~~~math
 \exp(O_k(\log X/\log\log X))\,
        O_k(T^{2m-2}(\log X+T))=o(X).
~~~

Apart from $`o(X/\log X)`$ primes every vanishing determinant at any slow mark is therefore zero at its source and vanishes at the inverse mark. Both directions and all row sets are covered. The same proof works for a fixed set of $`m`$ monomial columns of arbitrary fixed degrees. For fixed sparse exponent patterns prescribed per dyad, one may instead count only the $`2m-2`$ differences that can actually occur. If $`B`$ bounds the number of these joint patterns and $`R`$ bounds their exponent spans, the sufficient sieve condition is $`\exp(O_k(\log X/\log\log X)) B(\log X+R)=o(X)`$ with the implied catalogue constant.

## Ratios of actual binary endpoints

Let $`w=\lfloor(1/(2m)-1/\sqrt{\log\log p})n\rfloor`$ and let $`f`$ run over the polynomials with width $`w`$ and coefficients zero or one. Define $`f^*(T)=T^{w-1}f(T^{-1})`$, padding with zero bits. Consider the ordinary endpoint ratios

~~~math
 B_w(x)=\{f(x)/f^*(x): f(x)f^*(x)\ne0\}.
~~~

On a set of primes of relative density one, every eligible $`x`$ with $`Y\le p^{3/8}`$ satisfies the same $`2k^2`$ bound on intersections with the curves above in $`B_w(x)\times B_w(x)`$. In particular nine points in the ratio grid certify $`Y>p^{3/8}`$ for conics at $`w=(1/12-o(1))n`$.

For the sieve, an $`h`$-row square minor, $`h\le m`$, selects at most $`2h`$ words, one numerator word for each coordinate in each row. In each row with numerator words $`f_1,f_2`$, clear the denominators by multiplying the row by $`(f_1^* f_2^*)^k`$. Each matrix entry is then a product of $`2k`$ word polynomials. The resulting determinant has degree $`O_k(w)`$ and length at most $`m!w^{2km}`$. At each catalogue source its nonzero norm has logarithm $`O_k(\log X\log\log X)`$, while the number of choices over the dyad is at most $`O_k((\log X)2^{2m\max w})`$ including all widths and column subsets. The saved power $`p^{-2m/\sqrt{\log\log p}}`$ pays for the catalogue and the remaining logarithmic factors. Consequently all ranks lift simultaneously at the retained primes. The ratio built from a given word at $`x^{-1}`$ is the inverse of its ratio at $`x`$. All denominators at both marks and at the source are nonzero by the defining condition, reciprocity and reduction. This proves the rank symmetry and hence the incidence bound by the same intersection argument.

## A single point for curves given by integer coefficients

A curve with bounded coefficient height admits a stronger conclusion. For fixed $`k`$ there is $`c_k>0`$ with the following property. Fix $`a,b\ge0`$ satisfying $`3a+mb<1`$. Outside a set of primes of relative density zero, simultaneously for every eligible $`x`$, suppose

~~~math
 F(x^i,x^j)=0,\qquad 0\le i,j\le p^a,\qquad (i,j)\ne(0,0).
~~~

Here $`F`$ is any rationally irreducible integer polynomial of total degree $`k`$ with all three full-triangle corner coefficients nonzero and coefficient magnitudes at most $`p^b`$. Then $`Y>p^{c_k}`$. One can replace $`p^b`$ by $`C p^b`$ for any fixed $`C`$. In particular for any fixed coefficient bound the power window reaches $`p^{1/3-1/\sqrt{\log\log p}}`$, at **every fixed curve degree**, and only one nontrivial point on one such curve is required.

Use the moving all-prime lift to choose $`\delta_k>0`$ so small that if $`g\le\delta_k`$ the lift gives $`d\le n`$, an irreducible reciprocal $`P`$, and $`H<h_{2k^2}`$, where $`h_D`$ is the least log Mahler measure of a nontorsion unit of degree at most $`D`$ (or infinity if there are none). This number is positive by the bounded-degree coefficient bound and Kronecker's theorem. Include all monic irreducibles of degree at most $`n`$ and measure at most $`13/10`$ in the dyadic catalogue; shrinking $`\delta_k`$ puts $`P`$ in it.

For each curve in a dyad and each exponent pair form $`D(T)=F(T^i,T^j)`$. Its degree is $`O_k(X^a)`$, its coefficient length is $`O_{k,C}(X^b)`$, and there are $`O_{k,C}(X^{mb+2a})`$ choices. Each nonzero norm at a catalogue root has logarithm $`O_{k,b,C}((1+\log X)^2+X^a)`$. Their total logarithmic cost is $`o(X)`$ for the stated parameters. For bounded coefficients the extra factor $`p^{-1/\sqrt{\log\log p}}`$ in the critical width pays for the subexponential catalogue. At every retained prime a vanishing $`D(x)`$ therefore gives $`D(\alpha)=0`$ for the root $`\alpha`$ of $`P`$.

Now $`(\alpha^i,\alpha^j)`$ belongs to the two curves $`F=0`$ and $`U^k V^k F(U^{-1},V^{-1})=0`$ over the rationals. They are coprime by the exponent polygon argument. Their intersection has at most $`2k^2`$ geometric points, including the entire Galois orbit of this ordered pair. Consequently $`K_0=\mathbb Q(\alpha^i,\alpha^j)`$ has degree at most $`2k^2`$. If $`e=[\mathbb Q(\alpha):K_0]`$ and $`\gamma`$ is the norm of $`\alpha`$ to $`K_0`$, then $`\gamma^s=(\alpha^s)^e`$ for $`s=i,j`$. At least one index is positive, so $`\gamma`$ is a nontorsion unit. Grouping conjugates into norm fibers gives $`\log M(\gamma)\le H`$, contradicting $`H<h_{2k^2}`$. This proves $`g>\delta_k`$ and hence the assertion, with $`c_k=\delta_k/\log2`$. The argument also covers a polynomial $`D`$ identically zero: that would put the entire parametrized power curve in the finite intersection, already impossible.

For conics the lower bound in the single-point criterion can be made explicit: $`Y>e^{n/55}`$ on the same density-one set. The all-prime fixed-scale lift at the opposite inequality supplies $`H<19/1000`$. A nontorsion unit $`\gamma`$ of degree at most eight has $`\log M(\gamma)\ge(\log2)/32>19/1000`$ by Dimitrov's theorem applied to its unit polynomial with constant term normalized to one. A conjugate inside the circle of radius $`2^{-1/(4\deg\gamma)}`$ already forces this Mahler bound since the product of conjugate moduli is one. This contradicts the norm descent above. In addition the explicit conclusion holds at every eligible prime if $`\|F\|_1\le6`$ and $`0\le i,j\le15n`$, not both zero. Indeed the direct norm upper bound for $`F(T^i,T^j)`$ then costs at most $`d\log6+30nH<\log p`$, so no exceptional-prime sieve is needed. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

A power and a binary endpoint ratio may be mixed in a single point. Take $`1\le i\le p^a`$, take any word $`f`$ of width at most $`cn`$ with $`f(x)f^*(x)\ne0`$, and suppose

~~~math
 F\big(x^i,f(x)/f^*(x)\big)=0 .
~~~

Under the same curve hypotheses, $`2a+c+mb<1`$ suffices for the same uniform positive binary exponent on a density-one set of primes. For conics the exponent is again $`Y>e^{n/55}`$. The sieve now has $`O_{k,C}((1+\log X)X^{a+c+mb})`$ choices. Multiplying by $`(f^*)^k`$ gives a polynomial of span $`O_k(X^a+\log X)`$ and length $`O_{k,C}(X^b(1+\log X)^k)`$. Its nonzero norm has logarithm $`O_{k,b,C}(X^a+(1+\log X)^2)`$. At every retained prime a solution therefore lifts to $`(\alpha^i,f(\alpha)/f^*(\alpha))`$. Both coordinates invert under $`\alpha\mapsto\alpha^{-1}`$. Their joint field again has degree at most $`2k^2`$ and contains the nonzero power $`\alpha^i`$, exactly what is needed for norm descent. With a fixed coefficient bound and a fixed word, this gives $`i\le p^{1/2-1/\sqrt{\log\log p}}`$ by the same count. More generally for a fixed $`0<a<1/2`$ and bounded coefficients one may take all words up to $`(1-2a-1/\sqrt{\log\log p})n`$ in the test at once.
