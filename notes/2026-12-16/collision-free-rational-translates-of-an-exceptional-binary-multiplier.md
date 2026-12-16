# Collision-free rational translates of an exceptional binary multiplier

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $Y_n(x)$ the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. A signed relation is a **nonzero** polynomial with coefficients in $\{-1,0,1\}$ that evaluates to zero. Its weight is the number of nonzero coefficients. A reduced rational number $h=u/v\ne0$, with $v>0$, will be tested when $|u|v\le B$ and $p\nmid v$.

There is an absolute $\delta_1>0$ such that on a relative-density-one set of primes, every $x$ of order at least 26 with $Y_n(x)\le p^{\delta_1}$ has the following properties **simultaneously at every shift** $y=x+h$ with $|u|v\le p^{1/4}$.

* All binary words on the first $\lfloor 2n/5\rfloor$ powers of $y$ have distinct sums.
* On the full list of $n$ powers of $y$, every signed relation has weight greater than $\lfloor n/8\rfloor$. In particular, every choice of at most $\lfloor n/8\rfloor$ positions gives distinct subset sums.
* Among the binary words on the first $\lfloor2n/3\rfloor$ powers of $y$, at most a fraction $p^{-1/24}$ share their sum with another word of that width.

Thus one collision of either specified kind at **any** tested neighbor proves exponential growth at the original $x$ on these primes. The shift zero is excluded. The conditions leave a more specific problem with the same positive-gap conjecture.

## The remaining finite-group problem

Use $r_p=(\log_2p)\log_2\log_2\log_2p$ at sufficiently large primes. Is there an absolute $\delta>0$ such that, on a relative-density-one set of primes, every $x$ of order at least $r_p$ whose rational translates satisfy the three conditions above has $Y_n(x)>p^\delta$?

An affirmative answer is equivalent to the full positive gap. One direction follows from Theorem 4(c) of Breuillard and Varjú, which gives a positive exponent on density-one primes under the gap. In the other direction intersect the two density-one sets and take the smaller of the proposed exponent and $\delta_1$. This gives a positive exponent for all eligible $x$ on the intersection. To recall why this suffices, if the gap fails, choose a fixed nontorsion unit $\alpha$ of degree $d$ with $\ln M(\alpha)$ below this exponent times $\ln2$. The native binary count at width $n$ is $O_\alpha((1+n)^d M(\alpha)^n)$, by counting lattice points in the archimedean box of the word. It bounds every reduced count from above. The minimal polynomial has a root at a positive proportion of primes, for instance at the completely split primes of its splitting field. On a dyad $X<p\le2X$, reductions of order below $(\log_2(2X))^2$ divide a product of the nonzero integers $|\operatorname{Norm}(\alpha^j-1)|\le 2^d M(\alpha)^j$ through that bound. This excludes only polynomially many primes in $\ln X$. The remaining reductions contradict the density-one exponent. At odd primes the degree cutoff $\lfloor\log_2 p\rfloor$ gives exactly $n$ binary positions. [Finite-field formulation and splitting-prime argument, Theorem 4 and Lemma 6](https://arxiv.org/pdf/1810.13363#page=3)

## A prime count for any prescribed family of relations

Take $X=2^{n-1}$ and primes in $(X,2X)$. Let $1\le B\le2X$ and let $\mathcal V$ be a prescribed set of nonzero signed polynomials of degree below $n$. There are absolute constants $C$ and $\delta_0>0$ such that for $0<\delta\le\delta_0$ the number of primes in this dyad admitting

~~~math
 \operatorname{ord}_p(x)\ge26,\quad Y_n(x)\le p^\delta,\quad
          V(x+u/v)=0\quad\text{for some tested }u/v\text{ and }V\in\mathcal V
~~~

is at most

~~~math
                    C X^\delta B\,|\mathcal V|\,(1+n)^4.              \tag{1}
~~~

For $s\le n$ one can instead test whether at least a fraction $\theta>0$ of all $s$-bit words at any such shift share their sum with another word. The prime count is then at most

~~~math
                   C X^\delta B\,(2^s/\theta)\,(1+n)^4 .                \tag{2}
~~~

The family $\mathcal V$ is fixed before the prime is inspected. The multiplier, the rational shift and the colliding words may all be chosen after inspecting it. Earlier estimates at rational differences control the product of two full-width counts. Estimates (1) and (2) distinguish a single colliding pair, a low-weight difference, and a positive fraction of ambiguous words, including at shifts chosen from a growing set. [Earlier product estimate](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md) · [Earlier fixed-curve prime sieve](finitely-many-source-pairs-for-slow-ordinary-binary-words-on-a-fixed-curve.md)

## Algebraic factors that can occur on both sides

A nonzero root of a signed polynomial is an algebraic unit whose conjugates have modulus strictly between $1/2$ and $2$. Trim initial zeros and use geometric-series domination from either end. If both $\alpha$ and $\alpha+h$ are such roots, the rational number $h$ is an algebraic integer and hence an integer. For $h\ge3$ all conjugates of $\alpha$ would have real part less than $-1$, since $|\alpha+h|<2$ at each embedding. This contradicts its unit norm. Negation treats $h\le-3$.

There is a constant $c>0$ such that every nontorsion $\alpha$ occurring for one of $h=\pm1,\pm2$ has absolute logarithmic Weil height at least $c$. Indeed, in a sequence of distinct such units of height tending to zero, pass to one shift. Bilu's theorem gives equidistribution of the conjugates of $\alpha$ on the unit circle. For $|h|=1$, an open neighborhood of an arc has $|z+h|<1/2$. For $|h|=2$, one has $|z+h|>2$ on an open neighborhood of an arc. Both contradict the signed-root constraints. Bounded-degree finiteness excludes repetition of a nontorsion unit as height tends to zero. In fact any torsion root here has order at most 25. For $r\ge26$, the primitive $r$th roots include one at distance at most $2\pi/r$ from $1$ and one at distance at most $4\pi/r<1/2$ from $-1$. For the latter take the exponent $(r-1)/2$ at odd $r$, $r/2-1$ at $4\mid r$, and $r/2-2$ at $r\equiv2\pmod4$. Each is coprime to $r$. For a shift of magnitude one the appropriate conjugate moves within $1/2$ of zero. For a shift of magnitude two a conjugate moves within $1/2$ of $3$ or $-3$. Both are impossible. Include also $\pm1$ among the torsion roots to be removed, to handle a zero root on the shifted side. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

Draw two independent fair binary words of width $n$ and take their difference polynomial $U$. For a nonzero draw trim initial zeros and normalize the leading sign. Call a nontorsion factor of this polynomial relevant here if a root $\alpha$ and one of its four stated shifts are both signed roots. Each such factor has logarithmic Mahler measure at most $\frac12\ln n$ by Parseval, Jensen and multiplicativity. Its degree is at most $\ln(n)/(2c)$. The elementary symmetric coefficient bound therefore puts **all** possible such factors over all draws in a list of size $\exp(O((\ln(2n))^2))$.

Each listed factor has an expanding conjugate of modulus at least $e^c$, since the average of the conjugate $\ln^+$ moduli is at least $c$. Choose a fixed positive $k$ with $e^{kc}\ge2$. The binary endpoint at that conjugate is injective on the sites $0,k,2k,\ldots$ by leading-term domination. Conditioning on both words outside these sites and on the second word inside them, the chance of a match is at most $2^{-\lceil n/k\rceil}$. Consequently the total probability of drawing the zero polynomial or any polynomial carrying a listed factor is $O(e^{-c' n})$ for an absolute $c'>0$.

For each remaining draw delete with full multiplicity the finitely many possible torsion factors just described. Write $U_0$ for the resulting monic polynomial. These deletions preserve a modular zero at every eligible $x$ for all sufficiently large $p$, since reductions of each root of unity have order bounded by its fixed order. If $Y_n(x)\le p^\delta$, Cauchy–Schwarz gives $\Pr(U(x)=0)\ge p^{-\delta}$. Choose $\delta_0$ sufficiently small in terms of $c'$ and less than $1/2$. The probability of a retained draw with $U_0(x)=0$ is at least $p^{-\delta}/2$, uniformly for all the indicated $x$. Small dyads can be absorbed into $C$ in (1) and (2).

## Counting nonzero resultants

For each retained draw, each specified $V$ of degree $l<n$, and each tested rational $h=u/v$, the integer

~~~math
       \operatorname{Res}_T\big(U_0(T),\ v^l V(T+u/v)\big)
~~~

is nonzero. A common root would be a compatible pair from the preceding argument. If the root on the shifted side is zero, the original root would be a rational algebraic unit, hence one of the deleted $\pm1$. The log absolute resultant is $O(n^2\ln(2nB))$. In fact the translated polynomial has coefficient one-norm at most $n(2v+|u|)^l$, while $\deg U_0<n$ and $M(U_0)\le\sqrt n$. The product estimate for evaluating this polynomial at the roots of $U_0$ proves the claim. Constant factors and constant polynomials obey the same bound. Thus the number of dyadic prime divisors is $O(n\ln(2nB))$. There are $O(B\ln(2B))$ possible rationals. Their union over the list has at most $C B|\mathcal V|(1+n)^4$ primes for each draw.

At each prime counted in (1), choose a witness. With probability at least $p^{-\delta}/2$ the retained first draw hits its $x$. Then the prime divides the resultant corresponding to that witness. Sum over the dyad and average the bound just proved to obtain (1). For (2), draw $V$ independently as the difference of two fair words of width $s$. If a fraction $\theta$ of words have a partner, their fibers contribute at least $\theta 2^s$ **ordered, unequal** colliding pairs. Thus the probability of a hit by a nonzero $V$ is at least $\theta 2^{-s}$. For each nonzero draw use the same resultant bound with this single $V$ and all allowed shifts. Independence and averaging give (2).

## The tradeoff between shift height and the number of tests

With $B\le(2X)^\kappa$, (1) removes $O(X^{\delta+\kappa+\nu+o(1)})$ primes whenever $|\mathcal V|\le X^{\nu+o(1)}$. For the first $\rho n$ sites one can take $\nu=\rho\log_2 3$ by counting ternary differences. For all vectors on $n$ sites of weight at most $tn$, with $0<t<2/3$, take $\nu=H_2(t)+t$, where $H_2(t)=-t\log_2 t-(1-t)\log_2(1-t)$. This follows by summing $\binom nj2^j$. In (2) a width $\lfloor\rho n\rfloor$ and ambiguous fraction at least $p^{-\sigma}$ cost $\nu=\rho+\sigma$, using $\theta=(2X)^{-\sigma}$.

Each condition therefore holds simultaneously on density-one primes when $\delta+\kappa+\nu<1$. For the three opening statements take $\kappa=1/4$ and respectively $\nu=(2/5)\log_2 3$, $H_2(1/8)+1/8$ and $2/3+1/24$. Each sum with $1/4$ is strictly less than one. Take $\delta_1=\min(\delta_0,1/100)$. Summing the three dyadic prime bounds through $X$ still gives $O(X^{1-\eta})$ for some absolute $\eta>0$.

At a fixed prime the three translate conditions themselves are common. For a list of nonzero signed polynomials the root bound over $\mathbb F_p$ excludes at most $n|\mathcal V|$ centers per shift. For a random difference at width $s$, the expected number of roots of a nonzero draw is at most $s$. Thus at most $s2^s/\theta$ centers per shift have ambiguous fraction at least $\theta$, by the same ordered-pair argument. With the opening parameters the union over shifts and the three tests is $O(p^{23/24+o(1)})$. This distinguishes the count of residues satisfying the conditions from the open growth assertion at those residues.

The tradeoff also preserves the stronger prime-count quantifier directly if shorter tests are desired. For each $0<\epsilon<1$ take $\kappa=\epsilon/8$, $\rho=\epsilon/(8\log_2 3)$. Restrict the usual bad-prime count to witnesses for which all the height-$p^\kappa$ shifts are collision-free through $\lfloor\rho n\rfloor$ positions. For every $\delta\le\min(\delta_0,\epsilon/8)$ the primes removed by this restriction through $X$ are $O_\epsilon(X^\epsilon)$ by (1). Thus proving that same bound for the restricted witnesses for some such $\delta$ for each $\epsilon$ would give it for all bad primes. Establishing a positive exponent for the surviving original multipliers is open.


## How the order of the original multiplier enters

These translate conditions can occur even when the original subset-sum count is subexponential. The following examples quantify the effect of the order assumption.

Take any integer sequence $26\le r=r(n)=o(n)$. On each sufficiently large dyad there are $\gg X/(\varphi(r)\ln X)$ primes congruent to one modulo $r$, by Siegel–Walfisz, uniformly since $r\le n$. Here $\varphi$ is Euler's totient. The $O(X^{1-\eta})$ exceptional primes just bounded are negligible compared with this count. At every remaining prime take any element $x$ of exact order $r$. The positions in each class modulo $r$ have identical powers, hence

~~~math
                    Y_n(x)\le (1+\lceil n/r\rceil)^r=e^{o(n)}.
~~~

Every such $x$ satisfies all three translate conditions. In particular even orders as large as $n/\omega(n)$, rounded down for any sufficiently slowly diverging $\omega(n)$, give more examples per dyad than $X^\epsilon$ for any fixed $0<\epsilon<1$. [Siegel–Walfisz for logarithmic moduli](https://kskedlaya.org/ant/chapter-11.html)

For each fixed $0<c<1$, examples of order at least $n^c$ occur on a **positive proportion** of primes in every sufficiently large dyad. Take $b=(1+c)/2$ and count primes $r\in[n^c,n^b]$ dividing $p-1$. Averaged over the dyadic primes $p$, the first moment of this count tends to $S=\ln(b/c)>0$, and the second tends to $S+S^2$. Indeed Siegel–Walfisz applies to the single moduli $r$ and the products of two distinct such primes, all at most $n^2$. Take a logarithmic saving of arbitrarily high fixed order before summing the errors. The main terms use $\sum_{n^c\le r\le n^b}1/(r-1)\to S$ over primes and $\sum_{r\ge n^c}1/(r-1)^2=o(1)$. Cauchy–Schwarz gives a limiting lower proportion at least $S/(1+S)$. For every one of these primes outside the exceptional set, an element of order $r$ has the required subexponential count and the three translate properties, since $r\le n^b=o(n)$. Thus replacing the high-order hypothesis in the remaining problem by any fixed power $n^c$ with $c<1$ makes its conclusion false even on density-one primes.
