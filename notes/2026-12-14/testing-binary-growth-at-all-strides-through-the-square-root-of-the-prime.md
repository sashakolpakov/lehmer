# Testing binary growth at all strides through the square root of the prime

At a prime $p$ put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2n\rfloor$. For $x\in\mathbb F_p^\times$ of order at least $n$, let $Y_a(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{a-1}$. Fix $K\ge2$. Call $j$ an exceptional stride if some $A\subseteq\mathbb F_p$ has

~~~math
      T_K\le |A|\le p/T_K,\qquad |A+x^j A|\le K|A|.
~~~

Here $T_K$ is sufficiently large in terms of $K$ alone. The sign of $j$ does not affect exceptionality.

* **At every sufficiently large prime**, the existence of even one exceptional stride with $1\le |j|\le B\ln p$ gives $Y_a(x)\ge e^{c(K,B)a}$ for every fixed $B>0$. The same conclusion holds for two exceptional strides whose difference lies in this range, however large the strides themselves are.
* **On any fixed set of primes of relative density one**, it suffices to prove a uniform positive binary exponent for the eligible multipliers having no exceptional stride with $1\le |j|\le C\sqrt p$, for any fixed $C>0$. A positive exponent in this restricted test implies a positive exponent in the original test at every sufficiently large prime. No such exponent has yet been proved in the restricted test.

These bounds improve the previous ranges $B\ln(p)/a$ at individual primes and $p^s$ on a density-one test for $s<1/4$. The new input is the finite list of all exceptional slopes. The proof of the square-root bound counts degree-one prime ideals, whose asymptotic number has leading coefficient one for each fixed source field. [Previous pointwise range](a-dilate-expansion-bound-at-every-set-size-for-slow-binary-multipliers.md) · [Previous density-one range](when-a-set-with-a-small-sum-of-dilates-forces-binary-growth.md#simultaneous-expansion-at-all-strides-up-to-a-power-of-the-prime)

## The norm estimate on the finite list

Let $\mathcal F$ be the list of primitive irreducible integer polynomials $F$ with positive leading coefficient, nonzero constant term and

~~~math
      |\mathop{\rm lc} F|\prod_{F(\xi)=0}(1+|\xi|)\le K.
~~~

It contains a witness $F(x^j)=0$ modulo $p$ for every exceptional stride when $T_K$ is sufficiently large. Its elements have $`\|F\|_1\le K`$ and degree at most $r=\lfloor\log_2 K\rfloor$, the latter by $1+|\xi|\ge2\sqrt{|\xi|}$. Write $D_K=\sum_{F\in\mathcal F}\deg F$. One could instead use the larger elementary finite list, adjusting these constants. [Sharp list and rectification](the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md) · [Elementary inverse theorem](a-finite-polynomial-list-for-small-sums-of-dilates-in-prime-fields.md)

For a nontorsion algebraic unit $\alpha$ let $d$ be its degree, $H=\ln M(\alpha)$ its logarithmic Mahler measure, and $e$ the number of classes of its conjugates under the equivalence $u/v$ a root of unity. For every $j\ne0$ one has $[\mathbb Q(\alpha^j):\mathbb Q]\ge e$. Moreover $H$ is also the logarithmic measure of a nontorsion algebraic unit of degree $e$. Indeed conjugation permutes the classes transitively. Each class product is a root of unity times a fixed class member raised to the common class size. These products are distinct, nontorsion, and have total exterior logarithmic measure $H$. Thus bounded $e$ gives a fixed positive lower bound for $H$. For instance set $h_r=2/(\ln(3\max(2,r)))^3$; Voutier gives $H>h_r$ if $e\le r$, since a nontorsion rational unit does not exist. [Class-product reduction](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

If $e>r$, then all the $F(\alpha^j)$ are nonzero algebraic integers. For their absolute norms in $\mathbb Q(\alpha)$ one has

~~~math
      \ln |N F(\alpha^j)|\le d\ln K+|j|(\deg F)H.                   \tag{1}
~~~

Take the product of $`|F(\sigma\alpha^j)|\le\|F\|_1\max(1,|\sigma\alpha^j|)^{\deg F}`$ over all embeddings. The measure of the multiset of conjugates of a unit equals that of their inverses, so (1) includes negative strides.

If the width-$`a`$ row has a collision, exact short-row transfer gives a source $\alpha$ reducing to $x$, of degree $d<a$, with

~~~math
           \frac{\ln Y_a(x)}a\ge \frac{1-e^{-2H}}2 .
~~~

If $e>r$ and $j$ is exceptional, $p$ divides one of the norms in (1). Therefore

~~~math
            r |j|H \ge \ln p-a\ln K .
~~~

For $|j|\le B\ln p$ the right side is at least $(\ln p)/2$ at all sufficiently large primes, so $H\ge1/(2Br)$. The case $e\le r$ already has $H>h_r$; a collision-free row has rate $\ln2$. This proves the pointwise statement with $c(K,B)=(1-\exp[-2\min(h_r,1/(2Br))])/2$. [Exact transfer and binary atom bound](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

For exceptional strides $j,\ell$, choose witnesses $F(x^j)=G(x^\ell)=0$. The polynomial

~~~math
        Q_{F,G}(T)=\mathop{\rm Res}_Z(F(Z),G(TZ))
~~~

is nonzero since every root of $F$ and $G$ is nonzero. Its reduction vanishes at $T=x^{\ell-j}$. There are finitely many such polynomials, all of degree at most $r^2$ with bounded coefficient sums depending on $K$. Apply the same norm comparison to this list, replacing $r$ by $r^2$ and $K$ in the logarithmic error by the maximum coefficient sum. This proves the assertion for two distant strides. In fact only $D_K$ residue classes of strides modulo the order of $x$ can be exceptional, since $x^j$ runs injectively over one whole period. On any sequence of rows with vanishing binary rate, distinct exceptional strides have circular spacing growing faster than $\ln p$: the norm argument applies also after shifting by any multiple of the period, and applies directly to the period itself.

## Counting degree-one prime ideals at the square-root endpoint

Fix $\alpha$ with $e>r$, and put $E=\mathbb Q(\alpha)$. For a degree-one prime ideal $\mathfrak p$ of $E$ over $p$ denote by $x$ its reduction of $\alpha$. The upper relative density, among prime ideals of norm at most $X$, of degree-one ideals for which $x$ has an exceptional stride $1\le |j|\le C\sqrt p$ is at most

~~~math
                           \frac{C^2 D_K H}{2}.                     \tag{2}
~~~

There are $(1+o_E(1))X/\ln X$ prime ideals of norm at most $X$ by the prime ideal theorem. Those of residue degree above one lie over rational primes at most $\sqrt X$, so their count is $O_d(\sqrt X)$. The degree-one ideals over $p\le X/(\ln X)^2$ also number $o_d(X/\ln X)$. Every remaining ideal contributes at least $\ln X-2\ln\ln X$ to the log norm of any nonzero algebraic integer divisible by it. [Serre, prime number theorem for a number field](https://www.college-de-france.fr/media/professeurs-honoraires/UPL6386850193290496047_cours_Taiwan_avril__10juin_2011__5.pdf#page=24)

It suffices to count positive strides, since $|A+x^{-j}A|=|A+x^j A|$. Set $J=\lfloor C\sqrt X\rfloor$. Every exceptional ideal is a divisor of one of the $F(\alpha^j)$ with $1\le j\le J$. Each of these algebraic integers is nonzero by $e>r$. Summing (1) over the whole list gives the upper log norm budget

~~~math
              |\mathcal F|\,dJ\ln K + D_K H\frac{J(J+1)}2 .
~~~

The first term is $o_{E,K,C}(X)$. Dividing by the per-ideal cost and then by $X/\ln X$ proves (2). This counts an ideal once or more if several strides fail. The estimate includes all degree-one reductions, without requiring that $p$ split completely.

Among the same ideals, all but $o_{E}(X/\ln X)$ have $`\mathop{\rm ord}_p(x)\ge n`$. Otherwise one of $\alpha^i-1$ for $1\le i\le\lceil\log_2 X\rceil$ belongs to the ideal. Their total log norm is $O_\alpha((\ln X)^2)$ by the same elementary estimate. Consequently, when the right side of (2) is below one, a positive lower proportion of rational primes have at least one eligible reduction with all the required dilations expanding every set in the size band. Each rational prime accounts for at most $d$ degree-one ideals, so dividing the surviving ideal proportion by $d$ suffices. This positive lower proportion survives restriction to any prescribed set of rational primes of relative density one.

Finally failure of uniform positive binary growth gives nontorsion algebraic units with native limiting rate $s(\alpha)=\lim_{m\to\infty}m^{-1}\ln Y_m(\alpha)$ arbitrarily close to zero. The inequality $s(\alpha)\ge(1-e^{-2H})/2$ forces $H\to0$ on such a sequence, and the class-product bound forces $e\to\infty$. Given a proposed restricted exponent $c>0$, choose one fixed source with $s(\alpha)<c$, $e>r$ and $C^2D_KH/2<1$. At all sufficiently large widths its native rate is strictly below $c$. Reduction can only identify more words. The surviving primes above therefore contradict the proposed restricted bound. This proves the equivalence for the existence of a positive exponent. [Native limiting rate and realization of failed exponents](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

In particular, if positivity fails, a single sequence of eligible slow rows can be chosen so that the first positive exceptional stride divided by $\sqrt p$ tends to infinity. At stage $j$ take $C=j$, choose the fixed source as above with native rate below $1/(2j)$, and take a sufficiently large surviving prime. The factor tending to infinity in this diagonal construction depends on the chosen sequence.
