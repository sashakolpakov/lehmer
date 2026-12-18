# Which sums and quotients of short-colliding multipliers can be powers of a slow multiplier?

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $Y_n(x)$ count the sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime field. Assume $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and put $g=(\ln Y_n(x))/n$. In the algebraic closure of the prime field let $Z_m$ consist of nonzero multipliers at which two distinct binary words on the first $m$ positions have the same value. These are the nonzero roots of nonzero polynomials of degree less than $m$ with coefficients in $`\{-1,0,1\}`$. The set is closed under negation and inversion.

**All-prime bound.** Suppose $x^s$ is a sum or product of two short-colliding multipliers, for an integer $s\ge1$. Let $A,B\ge1$ be the degrees of their two signed relations after removing zero end coefficients. At every sufficiently large prime there is the uniform bound

~~~math
              g\gg\min\left\{\frac{s}{n},\frac{n}{AB(n+s)}\right\}.
~~~

In particular a pair at displacement $x^n$ in the additive group, or at ratio $x^n$ in the multiplicative group, proves $Y_n(x)\ge\exp(cn/(AB))$ for an absolute $c>0$. The two tested multipliers can be arbitrary elements of the algebraic closure.

**Linear widths on a density-one set of primes.** Fix positive $\kappa_1,\kappa_2$ and $\delta\ge0$ with

~~~math
                 (\kappa_1+\kappa_2)\log_2 3+2\delta<1.
~~~

Write $m_i=\lfloor\kappa_i n\rfloor$. There is an absolute $`c_*>0`$ such that on a density-one set of primes, for every sufficiently large retained prime and every eligible $x$ with $`g\le c_*`$, one has

~~~math
 x^s\notin (Z_{m_1}+Z_{m_2})\ \cup\ (Z_{m_1}Z_{m_2})
 \qquad (s=n\ \text{or}\ n\le s\le p^\delta).
~~~

Thus a single intersection at the prescribed stride $s=n$ certifies exponential growth at the original multiplier. For example both widths may be $\lfloor3n/10\rfloor$ and every stride through $p^{1/50}$ is allowed. Closure under negation and inversion gives the same assertions for differences and quotients.

## A polynomial for all sums or products of two roots

For small enough $g$ the all-prime marked inverse gives a monic irreducible unit polynomial $P$ of a nontorsion algebraic unit $\alpha$, with $P(x)=0\bmod p$, $d=\deg P\ll ng$, and $H=\ln M(\alpha)\ll g$. In particular $d\le n$ and $H\le1$ if $g$ is sufficiently small. The logarithmic saving in the marked degree estimate is more than needed here. [Marked inverse and degree bound, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Trim and normalize each signed word to obtain monic polynomials $U,V$ of degrees $A,B$ with nonzero constant terms $\pm1$. Every complex root is a unit and has modulus strictly between $1/2$ and $2$. For modulus at least two the leading term dominates the finite geometric sum of the remaining terms. Applying the same argument to the reverse establishes the lower bound. For $F(u,v)=u+v$ or $uv$, form

~~~math
        R(T)=\prod_{U(u)=0}\prod_{V(v)=0}(T-F(u,v)).
~~~

This monic integer polynomial has degree $D=AB$, with multiplicities. Integrality follows from algebraic integrality and Galois invariance. Every complex root has modulus strictly below four. Reduction of the product at a prime over $p$ gives every pair of roots of the reduced polynomials in $\overline{\mathbb F}_p$, since each polynomial is monic. Thus the hypothesized collision pair gives $R(x^s)=0$.

The reciprocal polynomial of $P$, normalized to have constant one, satisfies Dimitrov's disk bound. Hence $\alpha$ has a conjugate of modulus at least $2^{1/(4d)}$. For $s\ge8d$ this shows $R(\alpha^s)\ne0$. The integer

~~~math
       L=N_{\mathbb Q(\alpha)/\mathbb Q}\big(R(\alpha^s)\big)
~~~

is then nonzero and divisible by $p$ if the two collisions occur. Indeed it is the resultant of $P(T)$ and $R(T^s)$, which acquire the common root $x$ modulo $p$. Bounding each of the $D$ linear factors in the product for $R$ gives

~~~math
                  \ln |L|\le D(d\ln5+sH).
~~~

Since $\ln p\asymp n$, this gives $g\gg n/[AB(n+s)]$. When $s<8d$ the marked degree already gives $g\gg s/n$. Together these prove the all-prime assertion when $g$ is small, and the minimum on its right is at most one in the remaining case. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

## Removing the degree loss simultaneously at linear widths

Take $`c_*`$ small enough for $8d\le n$ at each slow mark. On a dyad $X=2^{n-1}<p<2X$ the catalogue of all monic irreducible unit polynomials of degree at most $n$ and log measure at most one has $X^{o(1)}$ members. Keep the nontorsion entries with $8d\le n$. For each such $P$, the two signed words and a stride $s\ge n$, discard the divisors in the dyad of the nonzero norm $L$ for each of the two choices of $F$. This single discard covers every root $x$ of $P\bmod p$ and every phase in the algebraic closure. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

There are at most $3^{m_1+m_2}$ word pairs, and the preceding log norm bound is $O(n^2(n+s))$. For strides from $n$ through $\max(n,(2X)^\delta)$ the number of discarded primes is therefore at most

~~~math
           X^{(\kappa_1+\kappa_2)\log_2 3+2\delta+o(1)} .
~~~

There is a power saving relative to the number of primes in each dyad. This gives the claimed simultaneous density-one result. For a prescribed set of strides $I_n\subseteq[n,\infty)$ the same argument replaces $2\delta$ by any $\eta$ for which $\sum_{s\in I_n}(n+s)\le X^{\eta+o(1)}$. In particular powers of two through $p^\delta$ cost $\delta$ in the exponent.

For equal widths $m_1=m_2=m$ and $\delta>0$, at **every** starting phase $b\ne0$ the indices $i$ in a segment of length $\lfloor p^\delta\rfloor$ for which $bx^i\in Z_m$ have diameter less than $n$. Two such indices at distance $s\ge n$ would put $x^s$ in $Z_m/Z_m$. In particular each such segment has at most $n$ hits, uniformly over all phases.

The finite-group step that would close the uniform gap is now explicit. It suffices, for fixed $\kappa_1+\kappa_2<\ln2/\ln3$ and a fixed small positive rate ceiling, to force $x^n$ to be the sum or product of one element from each $Z_{m_i}$ whenever $x$ is sufficiently slow and $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$, on a density-one set of primes. A hypothetical sequence of nontorsion units of measure tending to one supplies arbitrarily slow reductions of high order on positive-density sets of primes, contradicting the exclusion above. Forcing either representation just from the small original support remains open. [Fixed-unit reduction at high order](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#a-sufficient-problem-about-one-finite-cyclic-group)

## Reading the same binary word twice

On a density-one set of primes, for all sufficiently slow eligible $x$ as above and **every** pair of nonzero phases $b,c$ in the algebraic closure with $x^n=b+c$, $bc$, or $c/b$, encode each fair $n$-bit word by its two sums, using the same bits at both multipliers. The resulting pair has collision probability at most $p^{-1+o(1)}$. Its Shannon entropy is at least $(1-o(1))\ln p$. Thus conditioning on both readings leaves only $o(n)$ bits of conditional entropy in the original word. At least one reading has $p^{1/2-o(1)}$ different sums. The errors are uniform. [Bounds for separate full-width sums at multiple phases](full-width-subset-sums-of-summands-and-factors-of-a-power.md)

Take the difference $W$ of two independent fair $n$-bit words. It is identically zero with probability $2^{-n}$. Otherwise, if the two readings of the words both agree, trimming $W$ produces a signed relation of positive degree at each phase. For addition and multiplication use $U=V$ equal to this trimmed normalized word. For a quotient use its monic reciprocal as $U$ and the trimmed normalized word as $V$. The coincidences require $p$ to divide the corresponding nonzero norm above with $s=n$. A monomial cannot vanish at a nonzero phase.

For each nonzero difference word of positive trimmed degree and each marked catalogue polynomial, charge the probability of the word to every prime divisor in the dyad of the corresponding norm. Each norm has log absolute value $O(n^3)$ and the catalogue has $X^{o(1)}$ entries. Since the word probabilities sum to at most one, the total charge is $X^{o(1)}$, with an absolute factor covering all three operations. Outside at most $X/(\ln X)^2$ primes the charge at each prime is $X^{-1+o(1)}$, by Markov's inequality with threshold equal to the total charge times $(\ln X)^2/X$ (with no exceptions at zero total charge). Adding $2^{-n}$ proves the collision bound. Shannon entropy dominates minus the logarithm of collision probability by Jensen's inequality and is at most the logarithm of the number of joint endpoints.

Two distinct words giving the same pair of readings differ in more than $2n/9$ positions on a density-one set of primes. Indeed there are at most $\exp(n(\ln9-(7/9)\ln7)+O(\ln n))$ nonzero signed differences supported on at most $2n/9$ sites, by the binomial entropy bound including both signs. The exponent is strictly smaller than $\ln2$ since $9^9<2^9 7^7$. Excluding prime divisors of the same nonzero norms for all those words costs a power saving. The argument applies at every fixed $0<\theta<2/3$ satisfying $-\theta\ln\theta-(1-\theta)\ln(1-\theta)+\theta\ln2<\ln2$.

One short collision at $b$ gives a different lower bound for its partner. At the cost of a further density-zero exceptional set, for all $2\le m\le n$ and $b\in Z_m$ one has

~~~math
                 Y_n(c)\ge p^{\,1-(m/n)\log_2 3-o(1)}
            \qquad(x^n=b+c,\ bc,\ \text{or } c/b).
~~~

Let $U$ range over all signed words of width $m$ of positive trimmed degree (or their normalized reciprocals), and sample only the difference word at $c$. For each $m$ weight the charge by $3^{-m}$ to cancel the number of choices of $U$. Summing over $m$ costs at most a factor $n$. The same Markov bound now makes the nonzero collision probability at $c$ at most $3^m X^{-1+o(1)}$ whenever the prescribed $U$ vanishes at the appropriate first root. Cauchy–Schwarz gives the displayed bound after including the zero difference. In particular a single collision in $o(n)$ positions at any phase forces $p^{1-o(1)}$ sums at its partner.

## Two short collisions at neighboring ratios

At the smaller stride $s=1$, restrict the starting phase to the set $R_n(x)$ of ratios of nonzero differences of the original width-$`n`$ sums. Fix $0<\kappa<\ln2/\ln3$, put $m=\lfloor\kappa n\rfloor$, and take any $\delta>0$ with $\kappa\log_2 3+2\delta<1$. On a density-one set of primes the following hold whenever the eligible original growth rate is sufficiently small in terms of $\kappa,\delta$.

* There are at most $\exp(O(\ln(2n)/\ln\ln(5n)))=n^{o(1)}$ values $b\in R_n(x)$ with $b,bx\in Z_m$.
* For some $1\le m_0\le n$ let $y=x^{m_0}$. Its normalized log support is at most $g+Ce^{-c/g}$. There is one set $E\subseteq\mathbb F_p^\times$ of size $O((\ln(3n))^9)$ with the following property. For every $b\in R_n(y)$, if $by^i\in Z_m$ at two or more indices $0\le i\le p^\delta$, then **all** those readings belong to $E$ and their indices have diameter $O((\ln(3n))^5)$. The exceptional set is common to all the starting phases.

For the transfer take the original marked unit $\alpha$ with $Y_n(\alpha)\le\exp(n(g+Ce^{-c/g}))$. Its minimal polynomial has exponent gcd $m_0$, the gcd of the positive exponents of its nonzero coefficients. The unit $\beta=\alpha^{m_0}$ has the same log Mahler measure, has exponent gcd one in its minimal polynomial, reduces to $y$ and satisfies $Y_n(\beta)\le Y_n(\alpha)$. [Removal of the power substitution](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#passing-to-a-power-without-losing-the-original-width)

For either source $\gamma=\alpha,\beta$, list all nonzero native differences $u,v$ from width $n$ and all entries $z\gamma^i$, where $z=u/v$ and $0\le i\le (2X)^\delta$. Reducing $u/v$ at the marked place gives every required starting phase. For each signed word $W$ of width $m$, discard prime divisors of the norm of $v^{m-1} W(z\gamma^i)$ when nonzero. Its log absolute norm is at most $O(n^2\ln n+ni)$, by bounding $u,v$ at each embedding by $n\max(1,|\sigma\gamma|)^{n-1}$. There are at most $Y_n(\gamma)^4$ represented ratios per catalogue entry. Taking the rate ceiling sufficiently small, the discard costs at most $X^{\kappa\log_2 3+2\delta+O(g+Ce^{-c/g})+o(1)}$ primes in each dyad (using the fixed ceiling in the count). Thus every collision lifts to the indicated native reading.

Put $d=[\mathbb Q(\gamma):\mathbb Q]$. A native signed-word root $w\in\mathbb Q(\gamma)$ has $H(w)\ll\ln(3d)$ by Jensen. If $w$ is independent of $\gamma$ modulo torsion, the two-height theorem then bounds its degree by $L(d)=C(\ln(3d))^{37}$. Independence of one reading $z\gamma^i$ implies independence of all. For two neighboring hits, their ratio is $\gamma$ and hence $d\le L(d)^2$. This forces bounded $d$, excluded by reducing the rate ceiling since nontorsion units of bounded degree have a positive gap. [Jensen and two-height bounds](one-ratio-with-a-late-first-binary-collision-and-its-relative-norm.md#a-uniform-bound-on-how-many-ratios-can-collide)

The same argument applies at **any two distinct offsets** when $\gamma=\beta$. Indeed write $B=\mathbb Q^{\mathrm{ab}}$ and $D=[B(\beta):B]$. Exponent gcd one gives $B(\beta^s)=B(\beta)$ for all nonzero $s$, so two independent hits would give $D\le L(d)^2$ by their ratio. The relative height bound gives $D\gg d/(H(\beta)(\ln(3d))^4)$, again forcing bounded degree. [Containment and relative height estimates](testing-neighboring-multipliers-at-an-original-subset-sum.md#two-separated-tests-after-removing-a-power-substitution)

For the remaining dependent phases, take $K=\mathbb Q(\gamma)$ and lift the generator of the saturated line through $\gamma$ in the units modulo torsion to $\rho\in K$. Write $\gamma=\xi\rho^v$, $v\ne0$, and $z=\zeta\rho^u$ with torsion factors. Set $w=|\mu(K)|$, $T=(\ln(2d)/\ln\ln(5d))^4$, and let $M$ be the exponent gcd of the minimal polynomial of $\rho$. The known relative bounds give $w|v|\ll T\ln\ln(10d)$ and $H(\eta\rho^e)\gg |e|/[T\gcd(M,|e|)]$ for any torsion twist $\eta$ and $e\ne0$. A hit at offset zero therefore restricts $|u|$ to zero or a divisor of $M$ times a positive integer $O(T\ln(3d))$. Counting twists and applying the divisor bound with $M\le d\le n$ gives the first assertion. [Line bounds, equations (3) and (4)](testing-neighboring-multipliers-at-an-original-subset-sum.md#two-consecutive-tests-force-multiplicative-dependence)

Finally take $\gamma=\beta$. For any nonzero exponent $e$ and torsion twist $\eta$, the field $B(\eta\rho^e)$ contains $B(\beta^e)=B(\beta)$ by raising to the $`v`$th power, and is contained in $B(\beta)$ since $\rho\in K$. In particular $[B(\rho):B]=D$. Relative height gives $D h(\rho)\gg1/T$ for the absolute logarithmic Weil height $h$. Every hit now has exponent $e=u+iv$ with $|e|\ll T\ln(3d)$, because $H(\eta\rho^e)\ge D|e|h(\rho)$ for nonzero $e$ and Jensen gives its upper bound. All readings at phases with two hits therefore reduce from a **single** set of at most $O(w(1+T\ln(3d)))=O((\ln(3d))^9)$ units, on fixing one prime over the marked place and retaining the reductions in the prime field. Also $|i-j|\le 2\max|e|/|v|\ll(\ln(3d))^5$. This proves both uniform assertions.
