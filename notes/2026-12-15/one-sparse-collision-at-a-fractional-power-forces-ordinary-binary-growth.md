# One sparse collision at a fractional power forces ordinary binary growth

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`Y(x)`$ the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Fix $`c>0`$, $`0<\theta<1/4`$ and a prescribed cap $`U(p)=p^{o(1)}`$. On a set of primes of relative density one, the following implication holds simultaneously for all sufficiently large primes in the set.

Suppose $`x`$ has order at least $`n`$, $`y\in\mathbb F_p^\times`$, and $`x^a=y^b`$ with $`1\le a,b\le U(p)`$. Put $`A=a/\gcd(a,b)`$ and $`B=b/\gcd(a,b)`$. If $`A\ge cn`$ and two different unordered pairs of indices in $`[0,p^\theta]`$ give the same pair sum of powers of $`y`$, then $`Y(x)>p^\delta`$ for an absolute-in-$`p`$ constant $`\delta>0`$. Indices within a pair may repeat. In particular this applies to every $`y=x^k`$ with $`cn\le k\le U(p)`$. It also covers two comparable composite exponents. One collision suffices even if the full binary word at $`y`$ has nearly $`p`$ distinct endpoints.

More generally, fix an integer $`w\ge2`$ and constants $`\kappa,\theta>0`$ with $`3\kappa+w\theta<1`$. Allow $`a,b\le p^\kappa`$. Take any nonzero integer Laurent polynomial $`W`$ of coefficient one-norm at most $`w`$ with $`W(y)=0`$ modulo $`p`$. Denote its exponent span by $`s\le p^\theta`$. For large $`p`$ a monomial cannot vanish. Then either condition

~~~math
                  A\ge cn\qquad\text{or}\qquad B\ge c s
~~~

forces $`Y(x)>p^{\delta}`$ on density-one primes. The prime set can be chosen independently of $`c`$. Taking $`w=4`$ and sufficiently small $`\kappa`$ proves the pair-sum statement after collecting like terms. The known fractional-power entropy estimate applies when the full support at $`y`$ is deficient. The present test uses a single relation of bounded coefficient norm and allows its span to be a power of $`p`$. [Fractional-power entropy estimate](../2026-12-09/how-large-a-fractional-power-of-one-slow-mark-must-be-fast.md) · [Degree test at a power or root](a-degree-bound-for-two-binary-words-related-by-a-growing-power.md)

## A small unit in the common power field

Suppose $`\alpha^a=\beta^b=z`$ for nontorsion algebraic units. Write $`d_\alpha,d_\beta`$ for their degrees, $`K=\mathbb Q(z)`$, $`t=[K:\mathbb Q]`$, $`e_\alpha=d_\alpha/t`$ and $`e_\beta=d_\beta/t`$. For an algebraic number $`u`$ use its absolute logarithmic height $`h(u)`$ and put $`H(u)=\deg(u)h(u)=\log M(u)`$. There is a nontorsion unit $`\lambda\in K`$ of degree $`m`$ with

~~~math
 H(\lambda)\le \min(H(\alpha),H(\beta)),\qquad
 m H(\lambda)\le
 \min\left(\frac{d_\alpha H(\beta)}{A},\frac{d_\beta H(\alpha)}{B}\right).
 \tag{1}
~~~

Indeed write $`z=\zeta\lambda^u`$ in the unit group of $`K`$, where $`\zeta`$ is torsion, $`u\ge1`$, and $`\lambda`$ has primitive coordinates in the free quotient. The norms of $`\alpha`$ and $`\beta`$ to $`K`$ give $`a\mid u e_\alpha`$ and $`b\mid u e_\beta`$. Thus $`u`$ is a multiple of each of $`a/\gcd(a,e_\alpha)`$ and $`b/\gcd(b,e_\beta)`$. Their gcd divides $`\gcd(a,b)`$, so their least common multiple gives

~~~math
 u\ge\frac{ab}{\gcd(a,b)e_\alpha e_\beta}.
~~~

Also $`u\ge a/e_\alpha,b/e_\beta`$. Since $`m\le t`$ and $`h(\lambda)=h(z)/u`$, the respective bounds on $`u`$ prove (1). In particular $`t^2h(z)\gcd(a,b)e_\alpha e_\beta/(ab)`$ equals each of the two quantities inside the minimum. The construction allows a torsion discrepancy between $`\alpha^A`$ and $`\beta^B`$.

## Lifting every sparse test in the indicated ranges

Put $`g=n^{-1}\log Y(x)`$. It suffices to bound $`g`$ away from zero along any proposed sequence violating the conclusion. If $`g\to0`$, the inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0`$ modulo $`p`$, degree $`d_\alpha\le n`$, and log measure $`H(\alpha)\le(1+o(1))g`$ for every root. On a dyad $`X<p\le2X`$ all such $`P`$ eventually belong to a catalogue of $`X^{o(1)}`$ polynomials of degree at most $`\lceil\log_2(2X)\rceil`$ and log measure at most one. [Inverse theorem at the original multiplier](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For any $`P,a,b`$ under consideration use the monic integral polynomial $`L(T)=\prod_{P(\alpha)=0}(T^b-\alpha^a)`$. Its degree is $`b\deg P`$ and its log measure is $`aH(\alpha)`$. We have $`L(y)=0`$ modulo $`p`$ since $`P(x)=0`$ and $`y^b=x^a`$. Shift every test $`W`$ by a monomial to have nonzero constant term and degree $`s`$. There are $`O_w((2X)^{(w-1)\theta})`$ such tests since at most $`w-1`$ positive exponents must be selected and the coefficients are bounded. For each monic irreducible factor $`S`$ of $`L`$ which does not divide $`W`$, the nonzero integer $`\mathop{\mathrm{Res}}(S,W)`$ satisfies

~~~math
 \log |\mathop{\mathrm{Res}}(S,W)|\le (\deg S)\log w+s\log M(S).
~~~

Summing over the distinct factors bounds the total log by $`b(\deg P)\log w+saH(\alpha)`$. All monic factors have nonnegative log measure. Summing over the catalogue, at most $`(2X)^{2\kappa}`$ exponent pairs and all tests costs $`O_w(X^{3\kappa+w\theta+o(1)})`$ in total log. Since the exponent is strictly below one, deleting primes dividing these nonzero integers costs $`o(X/\log X)`$ on the dyad. On every remaining prime, some factor of $`L`$ reduces to zero at $`y`$, and every such factor divides $`W`$ in characteristic zero. For a root $`\beta`$ of that factor we therefore have $`W(\beta)=0`$ and $`\beta^b=\alpha^a`$ for some root of $`P`$. This gives $`d_\beta\le s`$ and $`H(\beta)\le\log w`$ by multiplicativity of Mahler measure and the coefficient one-norm bound for $`W`$, even when $`W`$ itself is nonmonic. These $`\beta`$ are nontorsion units.

## The growth exponent and the remaining cases

By (1) we now have

~~~math
 H(\lambda)\le(1+o(1))g,\qquad
 mH(\lambda)\le \min\left(\frac{n\log w}{A},\frac{s}{B}\right).
~~~

Here the second term uses $`H(\alpha)\le1`$. When $`A\ge cn`$ or $`B\ge cs`$, the right side stays bounded. Voutier's bound $`H(\lambda)\gg1/\log^3(3m)`$ gives bounded degree. At bounded degree and bounded measure the coefficient bounds give only finitely many nontorsion unit polynomials, each with strictly positive log measure. This contradicts $`g\to0`$ and proves the positive exponent. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

More precisely set $`R=\min(n/A,s/B)`$. Along any sequence with a witness as above and $`R\to\infty`$,

~~~math
 \frac{\log Y(x)}n\ge
 \left(\frac94-o(1)\right)
 \left(\frac{\log\log R}{\log R}\right)^3 .
~~~

We may restrict to $`g\to0`$, since the right side tends to zero. Now $`m\to\infty`$ by bounded-degree finiteness, and $`m\ll_w R\log^3(3R)`$ from Voutier and the preceding upper bound. Apply Louboutin's asymptotic degree estimate $`H(\lambda)\ge(9/4-o(1))(\log\log m/\log m)^3`$. The ratio inside the parentheses is decreasing at large $`m`$ and $`\log(R\log^3(3R))=(1+o(1))\log R`$. This proves the claim. The unknown case includes generators whose large fractional powers have distinct pair sums throughout the tested windows. [Louboutin's constant, Dubickas and Konyagin, introduction](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1)
