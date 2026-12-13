# What sparse modular collisions determine about their common roots

Let $x$ be nonzero modulo a prime $p$. Let $E$ be minus the natural logarithm of the probability that two independent fair binary sums on the first $n$ powers of $x$ agree. Write $v=E/n$. For $1\le s\le n$, collect the nonzero signed polynomials of degree below $n$, with at most $s$ nonzero coefficients, that vanish at $x$. Remove initial powers of the variable and choose positive leading signs. Let $D_s$ be their monic rational gcd whenever the collection is nonempty. It is an integer polynomial with unit constant term, possibly 1.

Put $b_0=\lfloor E/\ln 2\rfloor$. If $b_0<n$ and $s\ge b_0+1$, the collection is nonempty and

    deg D_s ≤ b₀,       I(log M(D_s)) ≤ n⁻¹ log Σ_{j=0}^{b₀} binom(n,j).       (1)

Here $I(H)=\tfrac12[(1+u)\ln(1+u)+(1-u)\ln(1-u)]$, with $u=\sqrt{1-e^{-2H}}$. In particular the **whole gcd**, with multiplicities, has logarithmic Mahler measure $O(v\ln(2/v))$ as $v\to0$.

There are absolute positive constants $K,c,C$ such that whenever $K(E+1)\le s\le n$ and $v$ is sufficiently small, **every root** $\beta$ of that gcd satisfies

    log M(β) ≤ v [1 + C exp(−c s/E)] + (C/n) exp(−c s).                       (2)

Here the measure of a root means the measure of its minimal polynomial. This estimate is simultaneous across all common roots and requires no exceptional-prime hypothesis. If $s/E\to\infty$ the upper coefficient tends to one. A sieve below detects which of the common roots reduce to the original $x$.

## What the supports alone determine

Call a set of sites dissociated if all its binary sums differ. A dissociated set of $b$ sites contributes a uniform law on $2^b$ points. Conditioning on the other bits bounds every atom of the full word by $2^{-b}$, so its collision probability is at most $2^{-b}$. Thus $b\le b_0$. Every $b_0+1$ sites have a signed return, necessarily among the inputs to $D_s$. The same sites are dependent over the rationals modulo $D_s$. Since the first $\deg D_s$ powers are independent, this proves the degree bound.

For the support bound choose the lexicographically least binary word representing each residue modulo $D_s$. Every site set shattered by those representatives is dissociated modulo $D_s$. Indeed a collision on the set would allow a representative with the lexicographically larger local pattern to replace that pattern while leaving all other bits fixed. No $b_0+1$ sites are dissociated modulo $D_s$. The Sauer–Shelah bound now gives at most the binomial sum in (1) representatives. The native binary largest-atom estimate gives at least $e^{nI(\log M(D_s))}$ representatives. Finally $I(H)=H+O(H^2)$ at zero. [Native atom estimate, including multiplicities](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## A logarithmically shorter cutoff

There is also a shorter cutoff for forcing the entire gcd to have measure tending to one. Fix $\delta>0$, let $v\to0$, and set

    r = ceil((1+δ) E / ln(1/v)),     s = 2r.

The collection is nonempty for sufficiently small $v$, and at this cutoff

    log M(D_s) ≪_δ v^[δ/(1+δ)] ln(2/v).                                      (6)

To prove it, take a dissociated set of $b$ sites modulo $D_s$, provisionally allowing $D_s=0$ if there are no nonzero returns. A modular fiber on those sites is a binary code with minimum Hamming distance greater than $s$. Two different codewords at distance at most $s$ would give a signed return at the prime and hence a dependence on the selected sites modulo $D_s$. The disjoint balls of radius $r$ bound each conditional modular atom by $1/V(b,r)$, where $V(b,r)=\sum_{j=0}^{\min(b,r)}\binom bj$. Including the independent remaining sites preserves this upper bound. Collision probability is at most peak probability, so $V(b,r)\le e^E$. In particular $b\le r e^{E/r}$ by the binomial lower bound when $b\ge r$. Since $E\ge\ln 2$, we have $r/n\ll_\delta v$ and $e^{E/r}\le v^{-1/(1+\delta)}$. Thus $b/n\ll_\delta v^{\delta/(1+\delta)}$ for every such set. This excludes the empty-collection case, in which all $n$ powers are dissociated as formal monomials. The same Sauer and native atom bounds used in (1), now with the new rank bound, give (6). The earlier Hamming-ball elimination result already gives a degree bound at this cutoff. [Sparse pivots inside one fiber](../../solved-conjectures/research/lehmer-mahler-measure/how-far-binary-words-must-move-inside-one-fiber.md)

In fact the bound for the full gcd is linear in $b/n$ when $b/n$ is small. Every monic integral unit polynomial $G$, with multiplicities, has a dissociated set of at least $c n\min(1,\ln M(G))$ among its first $n$ powers modulo $G$. In that result, squaring splits the module into its even subspace and odd quotient. Their logarithmic measures sum to twice the original one, so successive splittings reduce the lower bound to polynomials of measure at least $\mathrm e$. Applying it to $D_s$ removes the logarithmic factor from (6). [Full-polynomial dissociation estimate (5)](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#from-sparse-activity-to-the-full-fair-bridge)

Even the coefficient $1+\delta$ is optional if only convergence to zero is wanted. Put $L=\ln(n/E)$ and $r=\lceil E/L\rceil$. Writing $z=E/r$ gives $b/n\le e^{z-L}/z$, where $z\le L$ and $z$ is bounded below by a positive constant. The maximum of $e^z/z$ on this interval is at one of its endpoints. Thus $b/n\ll1/L$, which also gives $\ln M(D_{2r})\ll1/L$. More precisely, if $a\to\infty$, $a=o(L)$, using $r=\lceil E/(L+\ln L-a)\rceil$ gives $b/n\ll e^{-a}$. In all these bounds $s\le n$ eventually. At $s\ge b_0+1$ the same full-polynomial dissociation estimate also improves (1) to $\ln M(D_s)\ll v$.

## Return probabilities for an algebraic unit

At a nontorsion algebraic unit $\beta$, let $U_n(t)$ be the probability of a zero word with independent digits of law $(t/2,1-t,t/2)$ at $(-1,0,1)$, where $0<t\le1/2$. Write $H=\ln M(\beta)$. Uniformly in the unit, the bias and the width,

    −log U_n(t) ≥ c n min(t,H).                                                (3)

For $H\le1$ and $t/H$ sufficiently large there is the refinement

    −log U_n(t) ≥ nH [1−C exp(−c t/H)].                                       (4)

To prove both, write $k=2^j$, $e=[\mathbb Q(\beta):\mathbb Q(\beta^k)]$, $r=k/e$. Starting at 1, $r$ stays fixed or doubles at each squaring and tends to infinity since $e\le\deg\beta$. The logarithmic measure of $\beta^k$ is $rH$, by counting the $e$ extensions of each embedding. On the additive dual of $\mathbb Z[\beta]$, one digit has the nonnegative Fourier factor $f_t(y)=1-2t\sin^2(\pi y)$.

Arrange the $k$ residue classes of the exponents into $r$ consecutive groups of $e$ classes. Apply Hölder with exponent $r$ to the groups. Within each group the progression characters are independent Haar characters on copies of $\mathbb Z[\beta^k]$. Its $e$ initial powers are a common nonzero multiple of a power basis over $\mathbb Q(\beta^k)$, and restriction of a Haar character to the direct sum of their lattices is Haar. Empty progressions contribute one.

Set $Z_a=\sum_{m\in\mathbb Z}\exp(-m^2/(2a^2))$ and $a^2=4rt/\pi^2$. The inequality $\sin(\pi y)\ge2y$ for $0\le y\le1/2$ gives $f_t(y)^r\le\exp(-2\pi^2a^2\|y\|^2)$. The latter is bounded by the normalized Fourier transform of the integer Gaussian of parameter $a$, by pairing opposite terms in the translated Poisson sum. For $L$ positions on one progression, the integral of the resulting product is at most $(Z_{a e^{-rH}}/Z_a)^L$. Indeed its numerator sums Gaussian weights over integral multiples of the minimal polynomial of $\beta^k$. Reflect the contracting roots to make the constant coefficient have modulus $e^{rH}$, preserving the coefficient two-norm. Echelon elimination of the integral cofactors then spaces each retained pivot by at least $e^{rH}$. A shifted one-dimensional Gaussian sum is bounded by its centered sum. This is the reflected-Gaussian bound on a progression, and also applies to a submask. Multiplication across the groups gives

    −(1/n) log U_n(t) ≥ (1/r) log [Z_a / Z_{a exp(−rH)}].                     (5)

For (3), use the least dyadic $r\ge1/\min(t,H)$. Then $rH\ge1$ and $a\ge2/\pi$. The continuous ratio $Z_a/Z_{a/\mathrm e}$ is strictly greater than one and tends to $\mathrm e$ at infinity, so its log has a positive absolute infimum on this half-line. For (4), choose dyadic $r$ with $1/2\le rH\le1$. Both Gaussian parameters are then at least a constant times $\sqrt{t/H}$. Apply $Z_A=\sqrt{2\pi}A(1+O(e^{-2\pi^2 A^2}))$ for $A\ge1$ to (5). [Progression restriction and reflected Gaussian bound](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## Transfer through the actual modular returns

Take $t=s/(4n)$. The probability of a modular return at bias $t$ is at least $e^{-E}$, since its nonnegative Fourier factors increase pointwise when the bias decreases from $1/2$. The probability of more than $s$ occupied sites is at most $(\mathrm e/4)^s$ by the binomial Chernoff bound. Every remaining modular return vanishes at every root of $D_s$, including the zero word. Thus

    U_n(t) ≥ e^(−E) − (e/4)^s.

After choosing $K$ large enough the negative logarithm of the right side is at most $E+O(e^{-c s})$. Equation (3) and $t=s/(4n)$ imply $H\ll v$ for each nontorsion root, since $E\ge\ln 2$ for $n\ge1$ and nonzero $x$. Now $t/H\gg s/E$, and (4) gives (2), increasing $K$ if necessary. Torsion roots have $H=0$.

## Recovering a marked factor at logarithmic width

Fix $C_0>0$, $X\le p\le2X$, $N=\lceil C_0\ln(2X)\rceil$, $n\le N$, and $s\le\eta N$ with fixed $0<\eta<1/2$. Write $B(\eta)=-\eta\ln\eta-(1-\eta)\ln(1-\eta)+\eta\ln 2$. Outside at most

    X^(2 C₀ B(η) + o(1))

primes in the interval, every nonempty collection above has exactly one monic irreducible factor of its gcd vanishing at $x\bmod p$. To see this list all normalized signed inputs with these budgets, without imposing vanishing at $x$. There are at most $\exp(N B(\eta)+o(N))$. List their monic irreducible factors, at most $N$ per input. For any distinct pair $A,B$ on that list the nonzero integral resultant has log absolute value $O(N^2+N\ln N)$. Indeed $M(A),M(B)\le\sqrt N$ by the coefficient norm of their hosts and multiplicativity, and the product of the pairwise root differences is bounded by $2^{N^2}M(A)^N M(B)^N$. Each resultant removes only polynomially many primes in $N$. At a surviving prime there is a unique factor reducing to zero at $x$ in the entire list of factors of the returns. It must divide each return. For order $>\sqrt p$ this factor is nontorsion for $X$ large, since a cyclotomic factor of degree at most $N$ has order $O(N^2)$ and reduction can only decrease its order. Choosing $2C_0 B(\eta)<1$ gives a density-one statement. This is the sparse-input version of the usual resultant sieve. [Published finite-field reduction](https://discreteanalysisjournal.com/article/8306-on-the-lehmer-conjecture-and-counting-in-finite-fields)

At a slow sequence the budget $s$ can therefore be a large multiple of $E=o(n)$. As $n$ varies, the number of terms allowed per relation can still tend to infinity. A positive absolute lower bound on $E/n$ at the eligible marks remains open.
