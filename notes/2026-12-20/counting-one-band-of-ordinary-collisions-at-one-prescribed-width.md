# Counting one band of ordinary collisions at one prescribed width

We can use the same length for every prime and every multiplier in a finite sum. Only a factor of two in the collision probability is tested. We prove a formula for the sum with an error tending to zero in absolute value. If uniform growth fails, the sum has to grow at least linearly in the short length used to select the multipliers.

## A finite inequality in prime cycles

Fix a positive integer $L$. For an integer $r\ge2$ set $N=2^{r^2}$ and use the single length $m=LN$. Write $n=\lceil\log_2p\rceil$ for the bit length of an odd prime. Use the continuous weight

~~~math
             w(t)=\max(0,\min(1,10t-5,10-10t)).
~~~

It vanishes outside $[1/2,1]$ and is one throughout $[0.6,0.9]$. At a nonzero $x\bmod p$ let $C_m(p,x)$ be the probability that two independent uniform subsets of the first $m$ powers have the same sum modulo $p$. Let $B(p)$ count those $x$ satisfying all three conditions below.

1. The multiplicative order of $x$ is at least $n$.
2. Two distinct subsets of the first $r$ powers have the same sum.
3. The length-$`m`$ probability satisfies $N^3\le p C_m(p,x)<2N^3$.

Use the rational number

~~~math
            T_L(r)=\sum_{N/2\lt n\le N} w(n/N)\frac{n}{p}\,B(p),          \tag{1}
~~~

where the sum ranges over primes with the indicated bit lengths. The number $4^m C_m(p,x)$ is just an integer count. All powers start at exponent zero.

**Theorem.** There are two alternatives.

* If ordinary subset sums grow uniformly exponentially at length $n$ for all orders at least $n$, then for every sufficiently large fixed $L$ we have $T_L(r)\le N^{-1+o(1)}$.
* If that growth fails, then for every fixed positive integer $L$ there exists $c_L>0$ such that $T_L(r)\ge c_L r$ for all sufficiently large $r$.

Consequently uniform growth is equivalent to the existence of one integer $L\ge2$ satisfying

~~~math
                  \boxed{\displaystyle
                    \liminf_{r\to\infty} T_L(r)/r=0.}                 \tag{2}
~~~

For every fixed $L\ge2$ the unconditional estimate proved below is $T_L(r)\le\exp(O(r/\ln(2r)))$. The upper bound in (2) remains open. The factor $2^{r^2}$ is for uniformity in an asymptotic argument. Evaluating the finite sum at these sizes would be costly.

## The formula for the sum

Let $\mathcal P_r$ consist of all distinct monic irreducible nontorsion factors over the integers of polynomials of degree below $r$ with coefficients in $`\{-1,0,1\}`$ and both ends nonzero. Here nontorsion excludes cyclotomic polynomials. Every factor has unit ends. For $P\in\mathcal P_r$ and a root $\beta$ let $`C_i^*(P)`$ count the probability of exact equality at $\beta$ in characteristic zero. Set

~~~math
            K_i^*(P)=-\ln C_i^*(P),\qquad
            J(P)=\lim_{i\to\infty} K_i^*(P)/i .
~~~

For **every** fixed $L$ we have

~~~math
       \boxed{\displaystyle
       T_L(r)=\sum_{P\in\mathcal P_r} w\left(\frac{LJ(P)}{\ln2}\right)
                                  +O_L(N^{-1+o(1)}).}                \tag{3}
~~~

Each polynomial in the central range contributes one, regardless of its degree. The estimate includes factors whose rates are close to the ends of the range. The continuous weight removes any need for a separation hypothesis at these ends.

There are at most $r3^r=N^{o(1)}$ candidate factors. They have degree $d<r$ and log measure $H\le(\ln r)/2$ by Parseval and Jensen. Set $`c_P=C_m^*(P)`$. The [overlap estimate (2)](the-hamming-bias-controls-every-shorter-collision-rate.md#the-overlap-of-two-blocks) gives

~~~math
                 0\le-\ln c_P-mJ(P)\le \tfrac r2\ln(32m).            \tag{4}
~~~

One can also obtain an $O(r\ln(2m))$ error directly. At a join of two length-$`m`$ words, the mismatch of two returning differences has modulus at most $m$ in every embedding by reading it from the appropriate side. Distinct mismatches are separated by at least one in the maximum of the embedding moduli by the integer norm. Thus there are at most $(1+2m)^d$ mismatches by packing. Apply Cauchy–Schwarz to each displacement and sum over doubled widths as in the [shorter block argument](a-logarithmic-window-for-the-curvature-of-ordinary-collisions.md#the-length-of-the-shorter-block-controls-the-error).

## The cost of extra modular collisions

For sufficiently large $r$, each eligible $x$ satisfying condition 2 belongs to just one $P\in\mathcal P_r$. Indeed trim the difference of the two words and factor. A cyclotomic factor with conductor $a$ vanishing at $x$ would have degree $\varphi(a)\ge\sqrt{a/2}\ge\sqrt{n/2}$, too large. Conversely every root of a candidate satisfies condition 2. Distinct candidates have nonzero resultant of log magnitude $O(r^2)$ by the product over pairs of roots and the bounds on their log measures. This is below $\ln p$ throughout the sum, so no two candidates share a root there. The same estimate for the discriminants guarantees separability and excludes primes dividing the index of the power basis order.

Write $X=2^{n-1}$. At all the roots of a candidate $P$, we have $C_m(p,x)\ge c_P$. By the [pair count at two widths](a-logarithmic-window-for-the-curvature-of-ordinary-collisions.md#where-to-compare-the-two-counts), here applied just at $m$,

~~~math
          \sum_{X\lt p<2X}\ \sum_{P(x)=0\bmod p}
                         (C_m(p,x)-c_P)\ll_L r\ln(2r).              \tag{5}
~~~

Indeed each pair of distinct exact values has nonzero difference of absolute norm at most $m^d e^{mH}$. Since $\ln X\gg N$, at most $O_L(\ln(2r))$ primes in the dyad divide that norm. Each has at most $r$ roots.

For one $P$ and one bit length the total weight $n/p$ of roots for which $p(C_m(p,x)-c_P)>V$ is therefore at most

~~~math
                        O_L(Nr\ln(2r)/V).                            \tag{6}
~~~

Put $Y_P=N^3/c_P$. If $p<Y_P/2$ an actual hit requires $V=N^3/2$ in (6). Summed over all $n$ and $P$, the cost is $O_L(N^{-1+o(1)})$. At $p\ge2Y_P$ a hit is impossible. For $Y_P/2\le p<2Y_P$ there are at most three relevant bit lengths per $P$. Use $V=N^2$ in (6) for this range at the same total cost. Outside the discarded triples, replacing the actual condition by $Y_P\le p<2Y_P$ makes a difference only in the two strips

~~~math
              (1-1/N)Y_P\le p\lt Y_P,\qquad
                     (2-1/N)Y_P\le p<2Y_P.                         \tag{7}
~~~

We bound their weights below.

## The weight of one polynomial

We only need consider $Y_P$ with $N/3\le \log_2 Y_P\le 2N$. Otherwise the unperturbed interval and both strips miss the primes in (1) and the term of (3) vanishes by (4).

For $Y_P/2\le z\le2Y_P$, the number of roots of $P$ summed over rational primes at most $z$ is

~~~math
                         \mathop{\mathrm{Li}}(z)+O(z N^{-5})             \tag{8}
~~~

uniformly in these candidates. To check this apply the prime ideal theorem in the field generated by one root, using the trivial extension of this field over itself in [Thorner and Zaman, equations (1.2) and (1.4)](https://arxiv.org/pdf/1803.02823#page=1). The degree is at most $r$ and the absolute discriminant has logarithm $O(r\ln(2r))$ by the [power basis bound](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#count-reductions-in-the-field-generated-by-the-multiplier). Hence $\ln z\gg N$ is in the indicated range. The ordinary error is $O(z\exp(-c\sqrt{N/r}))$. If an exceptional zero $\rho$ occurs, then $1-\rho\ge\exp(-O(r\ln(2r)))=N^{-o(1)}$, making its contribution negligible too. Prime ideals of higher residue degree contribute at most $O(r\sqrt z)$ and the finitely many primes dividing the power basis discriminant cost $O(r^2\ln(2r))$. At all other primes the degree-one ideals correspond to the roots, giving (8).

The small orders excluded in (1) cost $O(N^{-5})$ in weight per polynomial. Indeed the offending primes divide one of the nonzero norms of $\beta^i-1$ for $1\le i\le N$, whose product has log magnitude at most $\sum_{i\le N}(d\ln2+iH)$. This bounds their number by a polynomial in $N$, whereas their weights are exponentially small.

By (8) each strip in (7) costs $O(1/N)$ in weight per polynomial. On $[Y_P,2Y_P)$ the sum of $n/p$ over the roots is $1+O(1/N)$ by partial summation. Here we extend $n=\lceil\log_2 p\rceil$ through the whole interval and let the weight $w$ impose the original range. Replacing $n$ by $\ln p/\ln2$ costs $O(1/N)$ and the main integral is

~~~math
                         \int_{Y_P}^{2Y_P}\frac{dt}{t\ln2}=1 .
~~~

By (4), throughout this interval $n/N=LJ(P)/\ln2+O_L(r\ln N/N)$. Apply the Lipschitz bound on $w$ and sum the errors over $N^{o(1)}$ candidates to obtain (3).

## A linear lower bound under failure of growth

Under uniform growth all the $H$ have an absolute positive lower bound. The [Gaussian lower estimate](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) gives $J(P)\ge\Phi_{\pi^2}(H)$, where the function is increasing, strictly positive for $H>0$, and asymptotic to $H$ at zero. Thus all the weights in (3) vanish for sufficiently large fixed $L$. Even without growth, nonzero weight requires $H<1$ when $L\ge2$. In fact $\Phi_{\pi^2}(1)>(\ln2)/2$. In its [integral formula](the-binary-collision-rate-up-to-the-last-fraction-of-the-prime.md#a-lower-bound-at-a-single-length), the numerator at $s=\pi^2/(e^2-1)<2$ is at least $1-s/12>5/6$, and the denominator at $s+\pi^2$ is less than $1/\sqrt\pi$. Thus the [bounded measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives the unconditional upper bound for $L\ge2$.

If uniform growth fails, for every fixed integer $L\ge1$ the [choice of a rate interval](a-logarithmic-window-for-the-curvature-of-ordinary-collisions.md#a-violation-if-growth-fails) supplies a nontorsion unit $\beta$ with

~~~math
                h=\frac{7\ln2}{8L}\lt H<\frac{0.89\ln2}{L}.
~~~

We verify that its rate belongs to the central range even at small $L$. By convexity, $A=\pi^2/(4(e^{2h}-1))\ge L$ since $2^{7/4}-1<\pi^2/4$. The function $`t\mathop{\mathrm{erfc}}(\sqrt t)`$ decreases for $t\ge1$ by the tail bound $`\mathop{\mathrm{erfc}}(\sqrt t)\le e^{-t}/\sqrt{\pi t}`$ obtained by integration. Also $`\mathop{\mathrm{erf}}(1)\ge(2/\sqrt\pi)(1-1/3+1/10-1/42)>5/6`$ by the alternating series. Thus $`\mathop{\mathrm{erfc}}(\sqrt A)\le 1/(6L)`$. The [truncation identity (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
     J(\beta)\ge\Phi_{\pi^2}(h)
              \ge h+\ln(1-1/(6L))
              \ge h+L^{-1}\ln(5/6).
~~~

As $J(\beta)\le H$ by the embedding count, we have $0.6<7/8+\log_2(5/6)\le LJ(\beta)/\ln2<0.89$. Since $J(\beta)<\ln2$, there is a fixed nonzero signed polynomial of degree $a$ with unit ends vanishing at $\beta$. Let $P$ be the minimal polynomial of $\beta$, so for every $k$ with $ak<r$ all irreducible factors of $P(X^k)$ belong to $\mathcal P_r$.

For a positive proportion of the integers $k$, the polynomial $P(X^k)$ is itself irreducible. Here are the details to avoid any assumption on power ratios. Put $F=\mathbb Q(\beta)$. There are only finitely many primes $q$ for which $\beta=\zeta v^q$ with $v\in F$ and $\zeta$ a root of unity in $F$. Indeed $v$ must be a nontorsion algebraic unit with absolute logarithmic height equal to that of $\beta$ divided by $q$. Such units in this fixed field with bounded height form a finite set by bounding all the coefficients of their minimal polynomials.

Take $k$ coprime to the product of these finitely many primes. If $\gamma^k=\beta$, write $e=[F(\gamma):F]\le k$. Taking the relative norm gives $u^k=\beta^e$ with $u\in F$. Put $g=\gcd(k,e)$, $k'=k/g$, $e'=e/g$. Then $u^{k'}=\zeta\beta^{e'}$ with $\zeta$ a root of unity in $F$. By Bézout, $\beta$ is a $`k'`$th power in $F$ times a root of unity. If $k'>1$ this contradicts the choice of $k$. Thus $e=k$, which proves the irreducibility since $F\subseteq\mathbb Q(\gamma)$.

For each such $k$, the basis $1,\gamma,\ldots,\gamma^{k-1}$ over $F$ implies that exact agreement at $\gamma$ is equivalent to separate agreements at $\beta$ in every residue class of positions modulo $k$. In particular $`C_{ki}^*(P(X^k))=C_i^*(P)^k`$, so all these polynomials have the same collision rate. They are distinct by degree. There are $\gg_\beta r$ such $k$ with $ak<r$, and each contributes one in (3). This proves the second alternative and the equivalence (2).

The formula isolates the scale of the remaining estimate. A subexponential upper bound in $r$ still allows the linear family forced by a single rate in the central interval.

## First collisions and the Abel transform

The lower bound can be localized to an arithmetic progression of **first** occurrences. Define $U_L(r)$ by (1) with the extra requirement that all the subset sums on the first $r-1$ positions are distinct. This comparison uses the same prime, multiplier and length $m$ for the long collision count. For any monic irreducible nontorsion polynomial $P$ admitting a signed multiple with unit ends, write $a(P)$ for the least degree of such a multiple. Write $w_P=w(LJ(P)/\ln2)$.

For large $r$ the uniqueness by resultants in the proof of (5) shows that the first modular collision occurs at $r$ precisely when the candidate has $a(P)=r-1$. In one direction, a shorter modular relation would supply a factor already in $\mathcal P_{r-1}$ and it must be the same factor. In the other direction any shorter exact relation gives a modular one. Consequently the proof of (3) gives

~~~math
       U_L(r)=\sum_{a(P)=r-1} w_P+O_L(2^{-r^2+o(r^2)}).              \tag{9}
~~~

In the failure case choose the unit above with $a=a(P)$ minimal. Whenever $P(X^k)$ is irreducible by the coprimality argument, we have **exactly** $a(P(X^k))=ka$. Substitution gives the upper bound. In a shorter nonzero relation at $\gamma$, separate the terms by their exponents modulo $k$. At least one class is nonzero and gives, after trimming, a signed relation of degree less than $a$ at $\beta$, a contradiction. Thus if $D$ is the product of the finitely many excluded primes, with the empty product set to one,

~~~math
           U_L(1+a+iaD)\ \ge\ 1-o(1)\qquad(i\to\infty).             \tag{10}
~~~

Under uniform growth $U_L(r)\le T_L(r)=o(1)$ for all sufficiently large fixed $L$. In particular, **arbitrarily long intervals on which $U_L(r)<1/2$ suffice** at any one fixed positive integer $L$. A sublinear bound on the cumulative count is unnecessary for this version.

For $L\ge2$ and $|z|<1$ put $\mathcal U_L(z)=\sum_{r\ge2}U_L(r) z^{r-1}$. Its coefficients are nonnegative. By (9) and the bounded measure count they are subexponential for $L\ge2$. We obtain

~~~math
       \mathcal U_L(z)=\sum_P w_P z^{a(P)}+E_L(z)
~~~

with $E_L$ entire by (9). Under uniform growth and large fixed $L$, $\mathcal U_L$ is entire. Under failure and any fixed $L\ge2$, the sum over $P$ contains the series $z^a/(1-z^{aD})$ coefficient by coefficient. Hence

~~~math
        \liminf_{z\uparrow1}(1-z)\mathcal U_L(z)\ge \frac1{aD}>0.      \tag{11}
~~~

Conversely, a zero lower limit would imply arbitrarily long intervals below $1/2$ directly by positivity. If every interval of length $B$ beyond some index contained a coefficient at least $1/2$, summing the last power in each successive block would give a lower limit of at least $1/(2B)$.

Thus the unresolved Abel bound can be replaced by finding arbitrarily long gaps in this one explicitly defined count of first collisions. No monotonicity of the first-collision counts is assumed.

## Why the scale starts at two

The restriction $L\ge2$ for the subexponential estimate is sharp. At $L=1$ we have unconditionally

~~~math
                      T_1(r)\ge U_1(r)\gg 2^r/r^2 .                 \tag{12}
~~~

Take $d=r-1$. There are $\gg2^d/d$ monic irreducible polynomials of degree $d$ over $\mathbb F_2$. Indeed the elements of $\mathbb F_{2^d}$ of smaller degree number at most $\sum_{i\le d/2}2^i$, by the proper subfields, and each minimal polynomial has at most $d$ roots. For each polynomial keep the leading coefficient one and replace every other nonzero coefficient independently by $1$ or $-1$. Each lift is irreducible over the integers by reduction. Discard a binary polynomial if any lift has log measure at most one. This removes at most $\exp(O(r/\ln(2r)))$ binary polynomials by the same bounded measure count.

For a remaining binary polynomial with $k$ nonzero coefficients, there are $2^{k-1}$ lifts, each with $a(P)=d$ since the lift itself is a signed relation. By the bound at $H=1$ above, $J(P)/\ln2>0.55$. The two opposite signed relations and the zero difference give

~~~math
          C_r^*(P)\ge 2^{-r}(1+2^{1-k}),\qquad
          1-J(P)/\ln2\ge\frac{\ln(1+2^{1-k})}{r\ln2}.
~~~

For the first inequality a specified signed difference of support $k$ has probability $2^{-r-k}$. For the second use $`J(P)\le K_r^*(P)/r`$. The weight $w(J(P)/\ln2)$ is consequently $\gg 2^{-k}/r$, so the lifts contribute $\gg1/r$ together. Summing over the surviving binary polynomials in (9) proves (12).
