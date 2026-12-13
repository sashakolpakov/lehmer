# A sharper collision bound for a failure of digit reversal

For a nontorsion nonreciprocal algebraic unit $\alpha$ let $\rho_n(\alpha)$ be the probability that two independent fair binary words of length $n$ have the same value at $\alpha$. At **every** width $n\ge1$,
```math
             -\log_2\rho_n(\alpha)>0.40361289\,n.                       \tag{1}
```
This improves the earlier $0.40357$ bound on support. The change consists of using the isolated measure cutoff to more digits and varying the Gaussian parameter in the two-group collision estimate. With just the earlier cutoff $1.32497$ the same calculation gives a collision exponent above $0.40360427$. [Previous support estimate and native inverse](../2026-12-11/how-often-a-binary-collision-at-a-prime-survives-reversal.md#what-one-failure-forces-at-the-original-multiplier)

At a prime $p$ let $n=\lfloor\log_2p\rfloor$, let $Y=|S_n(x)|$ count the ordinary subset sums, and let $\nu$ be the largest size of a list of words with distinct readings separately at $x$ and $x^{-1}$. On a set of primes of relative natural density one, at every sufficiently large such prime and every mark of order greater than $n^2$, a single pair agreeing in one reading and disagreeing in the other implies $Y\gg p^{0.40361289}$. If $\nu\le Yp^{-\delta}$ with fixed $\delta>0$, the stronger conclusion is
```math
             Y\gg p^{\min(9/20,\,0.40361289+\delta)}.                   \tag{2}
```
In particular the full gain $+\delta$ holds for $0<\delta\le 0.04638711$. The constants and density-one set in this implication can be chosen independently of $\delta$. In the support range $Y\le p^{9/20}$, even a single reversal failure gives $\nu\ge 2^{0.40361289 n}/2$.

## The temperature and the original fair word

Put $\Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}$, take $0<s<1/2$, and let $q=1/(4s)-1/2$. For $|t|\le\pi$ the normalized discrete Gaussian characteristic function
```math
 g_s(t)=\Theta(s)^{-1}\sum_j e^{-sj^2}e^{ijt}
           \ \ge\ e^{-t^2/(4s)}
```
is positive by the Poisson formula, pairing the two terms at opposite lattice translates with $\cosh v\ge1$. For $u\ge0$ below $\pi/2$ we have $\tan u\ge u+u^3/3+2u^5/15$: start with $\tan u\ge u$, then use $(\tan u)'=1+\tan^2u$ and integrate twice to retain the successive nonnegative terms. Integration of $-\tan$ now gives
```math
             4\ln\cos(t/2)\le -t^2/2-t^4/48-t^6/720.
```
Thus $\cos^4(t/2)\le e^{C_s}g_s(t)$, where
```math
  y=\frac{2q}{1/24+\sqrt{(1/24)^2+q/60}},\qquad
  C_s=qy-y^2/48-y^3/720 .
```
Indeed $y$ maximizes $qz-z^2/48-z^3/720$ over $z\ge0$. Keeping just the quartic term gives the simpler cost $12q^2$. At $s=0.49828$ this quartic comparison alone gives more than $0.40360419$ at measure $1.32497$.

Write $d=[\mathbb Q(\alpha):\mathbb Q]$, $M=M(\alpha)$ and $R=\min(d,n/2)$. The two-group bound with this temperature yields
```math
 -\frac1n\log_2\rho_n(\alpha)
 \ \ge\ \frac{\ln\Theta(s)-\ln\Theta(sM^4)-C_s}{2\ln2}
                 +\frac Rn\log_2\Theta(sM^4).                           \tag{3}
```
For completeness, start with $k=2$ and iterate $k\mapsto2[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Divisibility and stabilization give a fixed $k=2e$ with relative degree $e$. For $\beta=\alpha^k$ we have $M(\beta)=M^2$. The collision integral on the character torus of the additive group $\mathbb Z[\alpha]$ has one $\cos^2(t_i/2)$ per site. Form two products, the first for residue classes $0,\ldots,e-1$ modulo $k$, the second for the remaining classes. Cauchy–Schwarz squares each inside its own integral. Within each such group the $e$ progressions have independent Haar characters because $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$ and the other group is a common nonzero multiple of these. The softened $\cos^4$ estimate applies on each progression.

In a progression of length $l$ the integral of the product of $g_s$ terms is at most $\Theta(s M^4)^{l-b}/\Theta(s)^l$, where $b=\min(l,d/e)$. To see this, the relation lattice consists of integral multiples of the monic minimal polynomial of $\beta$. Reflect its inside roots in the unit circle, preserving its boundary modulus and giving its constant coefficient absolute value $M(\beta)$. Parseval preserves the squared coefficient norm of its multiple by each integral cofactor. In order of ascending powers the first $l-b$ coefficients have pivots of absolute value $M(\beta)$ against the free integral cofactor coefficients. Discarding the remaining nonnegative squares and summing from highest to lowest cofactor index gives at most one centered theta sum $\Theta(s M(\beta)^2)$ per pivot, since a shifted Gaussian lattice sum is largest at zero. Multiplication over the progressions and the Cauchy–Schwarz square roots give (3): the progression lengths differ by at most one, so half the sum of their ranks is $R$. [Power-field grouping and triangular Gaussian proof](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## Applying the isolated Mahler measure

Write $\theta$ for the real root of $T^3-T-1$. If $M\ne\theta$, Dixon and Dubickas' proof of Theorem 15 puts $M$ above the largest real root of $4T^8-5T^6-2T^4-5T^2+4$. This exceeds the rational number $M_0=1.32497826594$, since the polynomial is negative there and positive near infinity. In (3) the coefficient of $\ln\Theta(sM^4)$ is nonpositive, so substitution of $M_0$ gives a lower bound even when the rank term is retained. Using $s=0.49828$ gives
```math
 -\frac{1}{n}\log_2\rho_n(\alpha)>
               0.40361289890+0.52095\min(d/n,1/2).
```
In particular, outside the equality case $M=\theta$, the collision exponent per site is at least $\log_2\theta$ whenever $d\ge n/250$ or $M\ge1.326967$, the latter by direct substitution in (3). For smaller degree and measure, (3) still yields (1). [Dixon and Dubickas, proof of Theorem 15](https://people.math.carleton.ca/~jdixon/Mahler.pdf#page=19) · [Exact enclosures](verify_temperature_reversal_bound.py)

At equality $M=\theta$, Smyth's classification gives $\alpha^h=\pm\theta$ up to conjugation and inversion, with $h$ the relative degree over the power field by equality of the measures. The residue classes modulo $h$ give independent coordinates over that field. Collision probabilities multiply across these lanes. Reversal preserves the collision probability under inversion, and complementing the bits in the odd positions does so under sign change. It remains to estimate the scalar walk at $\theta$. Its 179-state returning matrix with digit weights $1,2,1$ has spectral radius $\lambda_1<3.01951905266$. Its return probabilities thus have asymptotic upper exponential rate at most $\lambda_1/4$, by the exact positive vector certificate. Also $\rho_{l+m}\ge\rho_l\rho_m$ by independent collisions on both blocks. For fixed $l$ this gives $\rho_l\le(\lambda_1/4)^l$ on taking arbitrarily many blocks. The same inequality holds for every lane, giving $-n^{-1}\log_2\rho_n>0.40568122$ throughout the equality case. [Equality classification](https://cmuc.karlin.mff.cuni.cz/pdf/cmuc0404/dubickas.pdf#page=4) · [Certified scalar matrix and prime comparison](../2026-12-11/how-often-a-binary-collision-at-a-prime-survives-reversal.md#counting-both-readings-at-the-plastic-number)

## From a collision exponent to the finite matching

Use the exact-partition sieve at support cutoff $p^{9/20}$. On its density-one prime set, every eligible mark below the cutoff has a marked nontorsion unit giving exactly the same binary partition at the original width. If the minimal polynomial were reciprocal, every modular zero difference would be native by exact transfer, then would vanish at the inverse conjugate and hence at $x^{-1}$. Failure in the other orientation is reduced to this one by reversing the two words. Thus any failure forces a nonreciprocal label, and exact transfer gives the same $\rho_n$ at the prime. The finite support satisfies $Y\ge1/\rho_n$. [Exact-partition sieve at the stated cutoff](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)

The incidence graph on $(U(x),U(x^{-1}))$ has a vertex cover of size $\nu$. If it contains $a$ rows and $b$ columns, the fair-word mass on the rows is at most $\sqrt{a\rho_n}$ by Cauchy–Schwarz. Its mass on the columns is at most $\sqrt{b\rho_n}$ by reversal symmetry. Every word is covered, so $1\le\sqrt{2\nu\rho_n}$. If $\nu<Y$, a reversal failure exists: otherwise every row and column has degree one. It follows at $Y\le p^{9/20}$ that $\nu\ge2^{0.40361289 n}/2$ whenever a failure occurs. When $\nu\le Yp^{-\delta}$ this gives $Y\gg p^{0.40361289+\delta}$, including the constant from the floor in $n$. Above the cutoff the direct $Y>p^{9/20}$ gives (2). [Finite matching and cover identity](reading-ordinary-prime-subset-sums-from-the-matching-spectrum.md#one-common-set-of-ordinary-words)

These estimates leave open the uniform exponential lower bound at marks that preserve the binary partition on reversal.
