# Two equal binary collisions with a prescribed gcd modulo two

Take four independent uniform binary words of width $`n`$ and view each as a polynomial on exponents $`0,\ldots,n-1`$. Subtract the first pair to get $`A`$ and the second pair to get $`B`$. Let $`E_n`$ be the event that both differences are nonzero and have a common complex root other than zero or a root of unity. Bars denote coefficient reduction to $`\mathbb F_2`$. For any prescribed integer sequence $`D_n\to\infty`$, let $`E_n(D_n)`$ additionally require $`\deg\gcd(\bar A,\bar B)\le D_n`$. The two events have the same exact exponential rate.

For a nontorsion algebraic unit $`\alpha`$ write $`q_n(\alpha)=\Pr(A(\alpha)=0)`$ and $`h_2(\alpha)=\inf_n -\ln(q_n(\alpha))/n`$. Concatenation of independent collisions makes this infimum the limit. Put $`\gamma=\inf_\alpha h_2(\alpha)`$. Then

~~~math
 \lim_{n\to\infty} -\frac{\ln\Pr(E_n)}{n}
   =\lim_{n\to\infty} -\frac{\ln\Pr(E_n(D_n))}{n}=2\gamma .             \tag{1}
~~~

In particular *any one* diverging cap can be used, however slowly it grows. The input consists entirely of ordinary fair binary words of the same length. A positive exponent in (1) is equivalent to a uniform exponential lower bound for ordinary subset sums of consecutive powers at the eligible prime-field multipliers. Indeed, for $`H=\ln M(\alpha)`$ the binary fiber and embedding estimates give $`I(H)\le h_2(\alpha)\le H`$, where $`I`$ increases and $`I(H)/H\to1`$ at zero. The prime-field transfer at the short width uses $`a=\lfloor\log_2\lceil\log_2p\rceil\rfloor`$ and multiplicative order at least $`\lceil\log_2 p\rceil`$. The published logarithmic-width bad-prime formulation has its own order and density conditions. [Short-width transfer and rates](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md) · [Published formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## The upper probability estimate

Every relevant factor of a nonzero signed difference is monic up to sign with constant coefficient of absolute value one, after stripping its initial zero coefficients. Given the first difference there are fewer than $`n`$ factors to consider. Fix $`H_0`$ such that $`I(H_0)>2\gamma`$. Such a fixed choice is available since $`I(H)\to\ln2`$ and $`\gamma\le\ln\lambda<\ln2/2`$ for Lehmer's degree-ten unit $`\lambda`$. The chance of a shared factor of log measure above $`H_0`$ is at most $`n\exp(-nI(H_0))`$, by conditioning on the first difference. There are $`\exp(o(n))`$ possible irreducible polynomials of degree at most $`n`$ and log measure at most $`H_0`$, by the repo's bounded-measure census. For each the two independent tests pass with probability at most $`e^{-2n\gamma}`$. This proves the required exponential upper bound for the unrestricted event. For $`D_n=o(n)`$ the published Dubickas–Konyagin estimate (5) alone gives the needed count at degrees through $`D_n`$ and proves the upper bound for the restricted event. [Subexponential census and proof](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## Keeping the common divisor modulo two fixed

Fix one irreducible nontorsion $`P`$ that divides a nonzero signed word. Let $`g_P`$ be the monic gcd over $`\mathbb F_2`$ of the reductions of **all** nonzero signed multiples of $`P`$. Choose finitely many such multiples $`L_1,\ldots,L_s`$ attaining this gcd. This is possible since the divisors of a fixed nonzero polynomial form a finite set. Normalize each by stripping initial zeros. These are still signed multiples, and one has nonzero constant term, so the gcd over all the multiples is unchanged. Choose offsets $`a_i`$, with $`a_1=0`$, to place the words on disjoint positions in a cell of width $`w`$, a power of two. The gcd of the shifted reductions is still $`g_P`$.

Given two nonzero signed multiples $`A_0,B_0`$ of $`P`$ of width $`n-wk`$, prepend $`k`$ such cells in the low positions. For the first completion use

~~~math
 A=X^{wk}A_0+\sum_{i=1}^s X^{a_i} L_i(X) U_i(X^w).
~~~

Here the $`U_i`$ are independent fair binary words of length $`k`$, deciding which occurrences of $`L_i`$ to insert. Use fresh independent words for $`B`$. All completions are signed, nonzero, divisible by $`P`$, and their reductions are divisible by $`g_P`$. For $`k=\lceil 2\log_2 n\rceil`$, uniformly over these long rows,

~~~math
             \Pr\{\gcd(\bar A,\bar B)=g_P\}\ \ge\ \tfrac12-o(1).     \tag{2}
~~~

To prove (2), fix a monic irreducible $`Q`$ over $`\mathbb F_2`$ of degree $`l`$ and divide both reductions by $`g_P`$. At least one multiplier $`X^{a_i}\bar L_i/g_P`$ is a unit modulo $`Q`$. Because $`w`$ is a power of two, $`U_i(X^w)=U_i(X)^w`$ in characteristic two, and raising to $`w`$ permutes the residue field. Thus the probability that $`Q`$ divides a given quotient is $`2^{-l}`$ when $`l\le k`$, and at most $`2^{-k}`$ for larger $`l`$, by conditioning on the other switches. For any fixed finite collection of $`Q`$, their residue tuples for each $`U_i`$ are independent and uniform as soon as the sum of their degrees is at most $`k`$, by the Chinese remainder theorem. This gives independence across those $`Q`$ for both quotients.

Through degree $`b`$ the probability of avoiding a common factor therefore equals the product of $`1-4^{-\deg Q}`$ over those irreducibles, for all large $`n`$ at fixed $`b`$. The product over all irreducibles equals $`1/2`$, by the generating series $`1/(1-2z)`$ of monic binary polynomials at $`z=1/4`$. The probability of a shared divisor with $`b<l\le k`$ is at most $`\sum_{l>b}2^{-l}/l`$ since there are at most $`2^l/l`$ irreducibles of degree $`l`$. For $`l>k`$ fix the nonzero first completion. Its quotient has at most $`n`$ distinct factors, so their cost is at most $`n2^{-k}`$. Let $`b\to\infty`$. This also gives the matching upper limit $`1/2`$ by using only the fixed finite collection.

For the true word distribution, prescribing any one allowed prefix in a row costs probability at least $`4^{-wk}`$. Allowed switch configurations give distinct prefixes. Thus even the conservative factor $`4^{-2wk}`$ times the success probability in (2) is a lower bound on the cost-weighted success of both prefixes. Each long row is a nonzero return with probability $`q_{n-wk}(P)-2^{-(n-wk)}`$. There is a genuine collision at the width of a signed multiple, so $`h_2(P)<\ln2`$ and subtracting the zero word preserves its exponent. This gives a lower bound $`\exp(-2n h_2(P)-o_P(n))`$ on the probability of a common $`P`$ with parity gcd exactly $`g_P`$. All units with $`h_2<\ln2`$ have a signed multiple, since otherwise the only returning difference is zero. Taking the infimum proves (1), including under any diverging cap.

For a *fixed* monic $`g`$ one can instead require $`\gcd(\bar A,\bar B)\mid g`$. The exact decay rate is

~~~math
            2\min_{P:\,g_P\mid g} h_2(P),                               \tag{3}
~~~

with the minimum over nontorsion factors admitting a signed multiple and value $`+\infty`$ for an empty list. Indeed any accepted shared factor satisfies $`\bar P\mid g_P\mid g`$, and the construction proves the reverse bound. The candidate list of $`P`$ is finite: the degree is at most $`\deg g`$ and the roots of a signed polynomial after stripping monomials have modulus less than two. Hence the coefficient length of $`P`$ is at most $`3^{\deg P}`$. Taking the minimum of $`I(\ln M(P))`$ over the finite superset of nontorsion candidates gives a certified positive lower bound for each fixed $`g`$. This finiteness by itself supplies neither a computation of every $`h_2(P)`$ nor a uniform effective test for membership in (3). For $`g=X^2+X+1`$ the only candidates are $`X^2-X-1`$ and $`X^2+X-1`$, by their possible integer quadratic coefficients and the root bound. Both are signed hosts themselves, and changing signs at odd positions shows their collision rates agree. Thus (3) is $`2\ln(4/\rho)`$, where $`\rho`$ is the largest real root of $`Y^3-2Y^2-2Y+2`$ by the exact quadratic collision generating function. [Quadratic generating function](../2026-12-14/the-exact-exponential-rate-of-a-gcd-with-one-short-random-word.md#an-exact-short-row-rate)

## The unconditional coefficient for equal lengths

Set $`J(t)=(\ln t/\ln\ln t)^3`$ for large $`t`$ and write $`\mathcal D=\liminf_{\deg\alpha\to\infty}J(\deg\alpha)\ln M(\alpha)`$ over nontorsion units. For the unrestricted experiment,

~~~math
 \liminf_{n\to\infty} J(n)\frac{-\ln\Pr(E_n)}{n}=2\mathcal D
      \quad\text{in }[9/2,\infty].                                     \tag{4}
~~~

Fix $`0<c<\mathcal D`$. For all large $`n`$ every candidate degree $`d\le n`$ has $`H\ge c/J(n)`$, by eventual monotonicity of $`J`$ and finiteness of bounded-measure polynomials at bounded degree. If $`H>3c/J(n)`$, conditioning on the first row bounds its class's contribution by $`n\exp(-(3c-o(1))n/J(n))`$. If $`d>3cn/(J(n)\ln2)`$, the same bound follows by fixing all but the first $`d`$ bits of one of the two words defining the second row. The first $`d`$ powers are rationally independent, so the remaining target has probability at most $`2^{-d}`$. For the remaining degrees $`d=O(n/J(n))`$ and $`H\le3c/J(n)`$, the logarithm of the number of candidates is $`o(n/J(n))`$ by Dubickas–Konyagin (5). Indeed its bound at each degree is $`O(d/J(n)+\sqrt d)`$, and summing degrees adds $`O(\ln n)`$. Each individual candidate costs both independent rows and has probability at most $`\exp(-(2c-o(1))n/J(n))`$. This proves one direction, including when $`\mathcal D=\infty`$.

For finite $`\mathcal D`$ take a sequence of degrees $`d`$ realizing it and put $`n=\lceil d(\ln d)^6\rceil`$. The embedding box bound gives $`q_n(P)\ge (8n)^{-d}e^{-nH}`$ by Cauchy–Schwarz. Both nonzero returns suffice. Here $`J(n)/J(d)\to1`$, $`J(n)d\ln(8n)/n\to0`$ and subtracting $`2^{-n}`$ is negligible. This proves (4). In particular the probability is at most $`\exp(-(9/2-o(1))n(\ln\ln n/\ln n)^3)`$. A bound $`\exp(-cn)`$ for one absolute $`c>0`$ remains open. [Embedding box and Louboutin's lower coefficient](the-exponential-rate-of-a-large-gcd-of-random-digit-words.md) · [Dubickas–Konyagin count](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## The same coefficient at any slowly increasing degree cap

Suppose $`1\le D_n\le n`$ is nondecreasing, tends to infinity and eventually increases by at most one at each step. For example it can be the integer part of an iterated logarithm. Then there is a sharper version of (4) for the event with the mod-two test:

~~~math
 \liminf_{n\to\infty} J(D_n)\frac{-\ln\Pr(E_n(D_n))}{n}=2\mathcal D .  \tag{5}
~~~

For the lower bound on the exponent, every common factor has degree $`d\le D_n`$. Repeat the three estimates in (4) with $`J(D_n)`$ throughout. The candidate count from (5) of Dubickas and Konyagin still costs $`o(n/J(D_n))`$, since the remaining $`d`$ are at most $`3cn/(J(D_n)\ln2)`$ and $`J(D_n)\le J(n)`$ eventually. This direction only needs $`D_n\to\infty`$ and $`D_n\le n`$.

For the other direction assume $`\mathcal D<\infty`$ and choose units realizing it in degrees $`d\to\infty`$. Each has a nonzero signed multiple $`L`$ of width $`O(d\ln(2d))`$. Indeed the embedding bound gives at most $`(8m)^d e^{mH}`$ distinct binary values at width $`m`$, which is below $`2^m`$ for $`m=\lceil10d\ln(2d)\rceil`$ and all large $`d`$ since $`H\to0`$. Take $`w`$ to be the next power of two at least the width of $`L`$. Choose $`n`$ with $`D_n=\lceil d(\ln d)^8\rceil`$, so $`n\ge D_n`$ and $`J(D_n)/J(d)\to1`$.

A *single* switch word $`L`$ in each cell now suffices. For any fixed nonzero long $`P`$-returns, the probability that $`\gcd(\bar A,\bar B)`$ divides $`\bar L`$ is at least $`1/3`$ whenever $`k=\lceil2\log_2 n\rceil\ge22`$ and $`n`$ is sufficiently large. To verify the uniformity, for each $`Q`$ with $`b=v_Q(\bar L)`$ exclude simultaneous divisibility by $`Q^{b+1}`$. If a base term is not divisible by $`Q^b`$ that row cannot pass. Otherwise divide by $`Q^b`$ and use the uniform field residue of the switch, as in (2). For $`\deg Q\le4`$ the sum of the degrees is 22, so their avoidance has probability at least $`1/2`$ by the same independent residue calculation. Intermediate and high degrees cost at most $`\sum_{l>4}2^{-l}/l+n2^{-k}`$. These bounds are independent of $`L`$. Every successful completion has parity gcd degree at most $`\deg L\le D_n`$.

For these $`n`$, both $`wk`$ and $`d\ln(8n)`$ are $`o(n/J(D_n))`$. To check this even if the cap increases arbitrarily slowly, use that $`\ln(8n)/n`$ decreases for $`n\ge D_n`$, then insert the chosen value of $`D_n`$. Hence prescribing the low cells, applying the embedding bound to the remaining rows and removing the zero rows has total logarithmic cost at most $`2nH+o(n/J(D_n))`$. This proves (5). Thus the unconditional upper bound has coefficient $`9/2-o(1)`$ on the scale $`n/J(D_n)`$, even when the observed degree cap grows arbitrarily slowly. A fixed cap gives a finite set of candidate polynomials, and (1) explains why every diverging cap retains the unrestricted exponent.

## A positive exponent at unbounded gcd degree

There is a class where an absolute exponential estimate for these two rows follows without a cap on the degree. Require their binary gcd $`g`$ to be squarefree, relatively prime to $`X`$, and suppose the orders of $`X`$ modulo its irreducible factors belong to a union of at most $`K`$ chains under divisibility. Fix a nonempty finite set $`S`$ of odd primes and require every such order to have all prime factors in $`S`$. For fixed $`K,S`$ there is an explicit $`h>0`$ such that every shared nontorsion factor has $`\ln M(P)\ge h`$. Both the degrees and the largest residue orders in these chains can grow without bound.

For each $`\ell\in S`$ let $`c_\ell`$ be the exponent of $`\ell`$ in $`2^{\ell-1}-1`$ and put $`C_S=\prod_{\ell\in S}\ell^{c_\ell}`$. For every $`S`$-smooth odd order $`r>1`$ one has $`r\le C_S\mathop{\rm ord}_r(2)`$. Indeed if $`\ell^a\mid r`$ and $`2^j\equiv1\pmod r`$, expanding the power of $`2^{\ell-1}`$, or lifting its valuation, gives $`a\le c_\ell+v_\ell(j)`$. Multiply over $`\ell\mid r`$. A binary irreducible of order $`r>1`$ has degree $`\mathop{\rm ord}_r(2)`$ by its Frobenius orbit. At order one the same size comparison holds with degree one.

For $`d=\deg P`$, assign the factors of $`\bar P\mid g`$ to the covering chains. At least one chain accounts for $`d/K`$ degrees. Its largest occupied order $`t`$ is at most $`C_S d`$. Squarefreeness gives $`\deg\gcd(\bar P,X^t-1)\ge d/K`$. The short-period resultant bound at two with $`j=K`$ gives

~~~math
            H\ge h=\frac{\ln2}{K\,2^K C_S}.
~~~

For example, if $`g`$ divides $`X^{3^u}-1`$ for *any* $`u`$, one can take the sharper $`h=\ln2/3`$. The largest occupied order $`3^v>1`$ contributes an irreducible of degree $`2\cdot3^{v-1}`$ and all factors divide $`X^{3^v}-1`$; order one alone gives no nontorsion candidate. Use the short-period bound at $`j=1`$. In the general class and in this example the unrestricted two-row probability subject to the stated gcd condition is at most $`\exp(-(2I(h)-o(1))n)`$: below a fixed measure cap use the subexponential census and both independent returns, and above that cap condition on the first row, choosing the cutoff with $`I(H_0)>2I(h)`$. This is possible for these constants because $`I(\ln2/3)<\ln2/2`$. Each corresponding native binary support at width $`t'`$ also has size at least $`\exp(t'I(h))`$. The remaining parity gcds can have repeated factors, arbitrarily many incomparable orders or orders with new prime divisors. [Short-period inequality](a-fixed-prime-period-test-and-its-simultaneous-escape.md) · [Odd counts at prime-power widths](odd-subset-counts-at-prime-power-widths.md)

There is a version one can check on arbitrary multiplicities without specifying any primes $`S`$. For each irreducible $`Q`$ of $`g`$, let $`r_Q`$ be its order and suppose $`r_Q\le C\deg Q`$. Form the integers $`2^i r_Q`$ for $`0\le i\le\lceil\log_2 v_Q(g)\rceil`$. If these integers can be covered by $`K`$ divisibility chains, one may use $`h=\ln2/(2CK2^K)`$, taking $`C\ge1`$. Indeed a factor occurring with multiplicity $`b`$ in $`\bar P`$ divides $`X^{t_Q}-1`$ to that multiplicity at $`t_Q=2^{\lceil\log_2 b\rceil}r_Q\le2C b\deg Q\le2Cd`$. Assign its full degree with multiplicity to a chain containing $`t_Q`$ and apply the same proof. With $`g`$ squarefree the factor two in this margin can be dropped.

## Checking the positive bound on the original subsets in a prime cycle

Let $`p`$ be a sufficiently large prime, $`m=\lceil\log_2 p\rceil`$, $`a=\lfloor\log_2 m\rfloor`$, and $`x`$ of multiplicative order at least $`m`$. For each of any nonempty collection of pairs of **distinct subsets of the first $`a`$ positions with equal sum**, form the binary polynomial of their symmetric difference. Strip its initial power of $`X`$, and take the gcd $`g`$ of the resulting polynomials over $`\mathbb F_2`$. If two pairs are available they already suffice whenever their gcd passes the test. If $`g`$ is squarefree and its orders satisfy the preceding chain condition, then for every $`1\le t\le a`$,

~~~math
 \#\left\{\sum_{i=0}^{t-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\}
             \ge \exp(t I(h)).
~~~

For the ternary-order test one can use the elementary exponent $`(1-2^{-2/3})/2`$. With no collision the support is $`2^t`$ throughout.

Indeed, normalize every signed difference at a collision by stripping its initial zero coefficients and making it monic. Its irreducible factors have unit constant coefficients and roots of modulus less than two. Any two distinct monic factors across all signed differences of width at most $`a`$ have a nonzero integer resultant of magnitude at most $`4^{a^2}<p`$ for all sufficiently large $`p`$. Thus exactly one irreducible factor $`P`$ vanishes at $`x`$ modulo $`p`$ among the factors of all the collisions. It is nontorsion, since a cyclotomic factor of degree at most $`a`$ has order at most $`2a^2<m`$. Evaluation at a complex root of $`P`$ gives exactly the same binary equalities through width $`a`$, in both directions. Further $`\bar P`$ divides every one of the chosen binary polynomials, hence divides $`g`$. The short-period bound gives $`H\ge h`$, and the native atom bound transfers back to every stated width. This proves a degree-independent rate from the observed subsets alone. The existence of suitable pairs at every multiplier with slow growth is unproved.

For example, $`X^{2e}-X^e-1`$ at $`e=3^j`$ has reduction $`\Phi_{3^{j+1}}`$, irreducible over $`\mathbb F_2`$ with order $`3^{j+1}`$. This gives a signed collision whose binary mask passes the ternary test in arbitrarily large irreducible degree. At $`e=1`$, $`p=2^{61}-1`$ and $`x=329895555426495810`$ the order is $`128102389400760775`$. The collision is $`x^2=1+x`$, and the exact first five support sizes are $`2,4,7,12,20`$. For the random-word experiment, exhaustive enumeration at widths $`3,4,5`$ gives unrestricted probabilities respectively $`1/512,17/4096,735/131072`$. Requiring the parity gcd to equal $`X^2+X+1`$ gives $`1/512,3/2048,1/1024`$.
