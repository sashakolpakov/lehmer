# What short prefixes can detect at the ends of failing squaring runs

Let $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and write $B_a(x)$ for the largest mask of the first $a$ powers of $x$ satisfying the nonempty dyadic weight cap. At an odd squarefree order $R>\sqrt p$ join each generator to its square. Fix $0<\delta<0.67$ and retain the vertices with $B_a(x)<\delta a$. They form paths of at most $\log_2 a+O_\delta(1)$ vertices at every sufficiently large prime. Orient each path by squaring. [Uniform run bound and propagation from a strict failure](the-longest-failing-run-on-a-squaring-cycle.md)

Suppose one strict eligible weighted failure at this threshold exists with a nontorsion unit lift. At a positive proportion of the primes of every sufficiently large dyad there is one order $R$ as above with the following property. Put $m=2^{l-1}$, $A=a/m$, and suppose $2\le m\le c a$ with $A$ sufficiently large in terms of the failure. At least $c' A$ different maximal paths each have $l$ or more vertices. **Every vertex** of these paths has all its subset sums distinct through width $\lfloor c' A\rfloor$. In particular this holds for the last vertex of each maximal path. At the half cutoff $l=1+\lfloor(\log_2a)/2\rfloor$ this gives at least $c''\sqrt a$ maximal endpoints on which every test for a signed collision in an $o(\sqrt a)$ prefix is negative. At $\delta=0.400424$ the degree-ten example realizes the hypothesis. [Example and prime transfer](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md)

The same endpoints admit **all** integer digits from zero through $\lfloor p^{c'''/A}\rfloor$ at width $\lfloor c'A\rfloor$ without collisions, with constants depending on the failure and threshold. This last assertion concerns the endpoints. The obstruction is to detecting failure through shorter single-vertex collision partitions. The argument gives no upper bound on the number of paths for a threshold at which a strict failure is unknown.

## Persistence of the odd denominator

The propagation theorem supplies a fixed nontorsion unit $\tau$ in a field $K=\mathbb Q(\tau)$ of degree $d$, a reduction $y$ of exact order $R$ and a constant $b>0$. Every $y^{1/h}$ in the subgroup fails the weighted test at threshold $\delta$ for $h\le ba$ coprime to $R$. At most an eighth of the integers in each tested initial interval are lost to noninvertibility. Write $V=\lfloor ba/m\rfloor$. There are $\gg V$ odd $j\in[V/2,V]$ coprime to $R$, and each supplies $l$ consecutive failing vertices from index $mj$ through $j$. Different such odd $j$ lie on different maximal paths. A connection would imply $j_1\equiv2^s j_2\pmod R$ in one direction with $2^s=O_\delta(a)$ by the run bound. Both positive integers are smaller than $R$, so comparison of their odd parts gives $j_1=j_2$. [Positive-proportion inverse indices](testing-one-exact-squarefree-order-with-no-small-prime-factors.md) · [Coprimality on initial intervals](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

Choose a homomorphism from the unit group of $K$ to $\mathbb Z$ taking $\tau$ to a nonzero integer $c$. This exists by the structure of the unit group. For $h,v\ge1$, a root $\eta^h=\tau^v$ is an algebraic unit. Its norm from $K(\eta)$ to $K$, in extension degree $e$, has $`h`$th power $\tau^{ve}$. Thus $h\mid c v e$ and
```math
        [\mathbb Q(\eta):\mathbb Q]\ge e\ge\frac{h}{\gcd(h,cv)} .
```
Every vertex $w$ on the path through $y^{1/j}$ satisfies either $w^j=y^{2^s}$ in the forward direction or $w^{2^s j}=y$ in the backward direction, for $2^s=O_\delta(a)$. In both directions all corresponding native roots have degree at least $j/|c|$, since $j$ is odd.

For a word $W$ of width $L\le j/|c|$, its degree is too small to vanish at any of these native roots unless it is the zero polynomial. Let $f_v$ be the minimal polynomial of $\tau^v$. The preceding degree bound also applies above all its conjugates. For coefficients of $W$ of absolute value at most $D$, comparison against the monic polynomial $f_v(X^h)$ therefore gives
```math
  0<\ln|\mathop{\mathrm{Res}}(f_v(X^h),W)|+1
       \le 1+dh\ln(LD)+Lv\ln M(\tau).
```
Here $M(f_v)\le M(\tau)^v$ and substitution by $X^h$ preserves Mahler measure. At any $w$ as above a modular relation would force $p$ to divide this nonzero integer. For signed words take $D=1$. Both $h$ and $v$ are polynomial in $a$, making the upper bound $o(\ln p)$. For the forward endpoint take $h=j\le bA$, $v=O_\delta(a)$, and $D=\lfloor p^{c'''/A}\rfloor$ with $db c'''<1/2$. The same exclusion holds. The difference of two distinct digit words now proves injectivity.

## How many independent residue classes squaring produces

There is a separate exact statement on any one failing run. Let $\alpha$ be the native lift at its start, $\beta=\alpha^m$ the lift $l-1$ steps later, $F=\mathbb Q(\beta)$ and $e=[\mathbb Q(\alpha):F]$. There exists a power of two $q$ equal to $e$ or $e/2$ such that the minimal polynomial of $\alpha$ has the form $f_\gamma(X^q)$, with $\gamma=\alpha^q$ and $f_\gamma$ its minimal polynomial. All original signed relations split into independent relations on the residue classes modulo $q$. If the initial field has a real embedding or $i\in F$, one can take $q=e$.

To prove this, adjoin $i$ to $F$ to form $E$ and take the smallest divisor $q$ of $m$ with $\alpha^q\in E$. For $q>1$, $\gamma=\alpha^q$ is nonsquare in $E$. All polynomials $X^{2^s}-\gamma$ are irreducible there. Induct through the square-root tower. The norm of a root at the preceding irreducible level is $\pm\gamma$, which is nonsquare since $-1$ is a square in $E$. The root itself is therefore nonsquare in that extension and the next degree doubles. Consequently $q=[E(\alpha):E]$, including $q=1$. The quadratic base change reduces $e$ by at most two, and preserves it when $i\in F$ or $i\notin\mathbb Q(\alpha)$. Independence over $E$ implies independence over $\mathbb Q(\gamma)$, and the equation $\alpha^q=\gamma$ gives the reverse degree inequality. This proves the minimal polynomial formula and the splitting, which transfers to signed words at the prime at the prescribed width.

In particular the first $\log_2 q$ degree drops all occur consecutively under squaring. Across the rest of these $l-1$ steps there is at most one further degree drop. If $H_0,H_1$ are the log Mahler measures of $\alpha,\beta$, then $m/q\le2H_1/H_0$. Together with the estimates for the terminal degree in the run bound this gives actual lane widths at most $O_\delta(A\ln^3(2A))$. For the dissociated rank there is an exact sum of the optimum ranks of the $q$ lanes, on consecutive powers of $\gamma$ of lengths $\lfloor a/q\rfloor$ or $\lceil a/q\rceil$.

For the nonempty weighted cap fix any candidate mask in each lane. Include the empty subset when forming its local weight, and let $s_j$ be its weight at zero and $t_j$ its maximum weight at nonzero sums, taking $t_j=0$ for an empty mask. The union passes exactly when
```math
                \prod_j s_j\le2,\qquad
                t_j\prod_{i\ne j}s_i\le1\quad\text{for every }j .
```
Independent coordinates multiply the local weights, with one subtracted at the all-zero coordinate to remove the empty subset. The singleton-coordinate tests imply $t_j\le1\le s_j$, so all further nonzero-coordinate tests follow. Thus the shorter lane partitions completely determine the original optimum, including nonempty zero sums.

## An exact computation at the half cutoff

Form the squarefree native polynomial $G$ whose factors are the minimal polynomials of all nontorsion units failing the width-$`a`$ test at threshold $\delta$. For the strict threshold use the integer bound $\lceil\delta a\rceil-1$. All its factors occur in signed words of degree less than $a$. Use monic rational polynomials given by
```math
 G_1=G,\qquad G_{j+1}=\gcd(G_j,G(X^{2^j})),\qquad H_j=G_j/G_{j+1}.
```
At the half cutoff specified above the number $N_{p,R}(l)$ of Dirichlet eigenvalues at most $1-\cos(\pi/(l+1))$ is exactly
```math
          N_{p,R}(l)=\deg\gcd\big((H_l H_{2l+1})\bmod p,\Phi_R\bmod p\big) .
```
Here $\Phi_R$ is the cyclotomic polynomial. One can extract exact order without writing down $\Phi_R$: first take the gcd with $X^R-1$ by modular powering, then remove roots of $X^{R/r}-1$ for each prime factor $r$ of $R$.

Indeed the signed-word norm test gives the exact list of bad labels at each eligible mark. Distinct labels stay separate and separable modulo $p$ by the individual discriminant and resultant bounds. The rational gcd also transfers through the required powers. For two irreducible labels $f,g$, a nonzero $\mathop{\mathrm{Res}}(f,g(X^{2^j}))$ has log absolute value at most $O(a^2+2^j a\ln a)$, by $\deg f,\deg g<a$, $M(f),M(g)\le\sqrt a$, and the root-product bound. For all the indicated $j$ we have $2^j=O(a)$ and this logarithm is smaller than $\ln p$. Thus the degree of a whole product of labels does not enter the transfer. [Construction of the failure polynomial and individual-label bounds](the-polynomial-of-all-failing-weighted-power-masks.md#one-polynomial-for-all-primes-at-the-prescribed-width)

A root of $H_j$ starts exactly $j$ consecutive failures in the forward direction. Every maximal path of length at least $j$ has one such root. A path of length $s$ contributes $\lfloor(s+1)/(l+1)\rfloor$ eigenvalues up to the cutoff by the path sine eigenvectors. The uniform length bound ensures this integer is at most two for large $a$. Counting the two possible contributions uses the disjoint sets of roots of $H_l$ and $H_{2l+1}$, proving the formula. It gives a finite check at one prime and order. The required averaged upper estimate remains open.
