# Ordinary binary subset counts at the width measured by the ternary cusp

At a prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Fix $`0<u\le\ln(6/5)`$ and $`t=e^u`$. For a monic minimal polynomial $`P`$ of a nontorsion unit put $`d=\deg P`$ and $`H_P=\ln M(P)`$. Let $`G_m=\min_P2^d\|P^{[m]}\|_1`$, where the powered polynomial retains multiplicities. Set $`c_m=\mathbf1_{G_m\ge e^{mu}}`$ and $`J_t=\{1\}\cup\{m:c_m=1,\ c_{2m}=0\}`$. The real leading coefficient at the cusp $`1/3`$ and the normalized theta integral respectively are

~~~math
 C(t)=\sum_{\substack{m\in J_t\\3\mid m}}m^{-1/2},\qquad
 \mathcal P(t)=\sum_{\substack{m\in J_t\\3\mid m}}m^{-1}.
~~~

Both vanish if every unit satisfies $`H_P\ge u`$. [Theta series, cusp normalization and integral](the-fixed-cusp-at-one-third-and-a-positive-period-for-the-first-drop.md)

Consider any sequence $`u\downarrow0`$ on which some unit has $`H_P<u`$. With absolute positive constants $`c,C_0`$ the period satisfies

~~~math
 \left|\mathcal P(e^u)-\frac{\ln2}{3}\right|\le C_0\exp(-c u^{-1/3}\ln(1/u)). \tag{1}
~~~

In particular, proving a deviation at least $`u^A`$ for some fixed $`A>0`$ along a sequence $`u\downarrow0`$ would prove a positive gap. Define $`\kappa=2(1-2^{-1/2})/3`$, $`R=(C(t)/\kappa)^2`$ and $`B(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. On the failing sequence the following hold.

* At every sufficiently large prime of width $`n\le cR B(\ln(1/u))`$, every multiplier of order at least $`n`$ has $`\ln Y_n(x)/n\ge u-C_0e^{-c/u}`$.
* Fix $`\varepsilon>0`$. At every integer width $`n\ge(1+\varepsilon)R\ln R/\ln2`$, put $`X=2^{n-1}`$. At least $`X^{1-O_\varepsilon(u)}`$ distinct primes $`X<p<2X`$ have a multiplier $`x`$ with $`\ln Y_n(x)/n<u`$ and $`\mathop{\rm ord}_p(x)\ge p^{1/2-O_\varepsilon(u)}`$. For a given $`u`$, one polynomial supplies these reductions at every indicated width. Their full binary collision partitions agree with its characteristic-zero partition.

These estimates locate an initial range of universal growth and a later range with many small supports. The two rates differ by $`C_0e^{-c/u}`$. The first prime width violating the lower rate remains undetermined.

## The transition in the actual scores

When the threshold fails put $`T=\min_{H_P<u}d\ln2/(u-H_P)`$ and fix a minimizing $`P`$. Testing one competitor bounds the degrees and integer coefficients of all possible improvements, so the minimum exists. The elementary coefficient inequalities $`mH_P\le\ln\|P^{[m]}\|_1\le mH_P+d\ln2`$ show that $`c_m=1`$ for $`m\le T`$ and $`c_m=0`$ for $`m>2T`$. Put $`H=H_P`$. Along our sequence $`H<u\to0`$, so $`d\to\infty`$ by bounded-degree finiteness and $`T\ge d`$. [Variational cutoff and powered coefficient estimates](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

Set $`\eta=d^{-1/10}(\ln(2d))^{1/5}`$ and $`E_m=\ln\|P^{[m]}\|_1-mH`$. Within any interval of diameter at most $`c_1\eta^7d/H`$, at most $`C_1\eta^{-2}\ln^2(8/\eta)`$ indices satisfy $`E_m>\eta d+\frac12\ln(d+1)`$. This bound comes from angular discrepancy among the conjugates of small-height powers. Its uniformity in the starting index matters because $`T/d`$ can be arbitrarily large. [Local powered-norm bound, (1)](how-many-large-powered-coefficient-norms-fit-near-one-dyadic-width.md)

If $`c_m=1`$ then the score of this particular $`P`$ implies $`E_m\ge(m/T-1)d\ln2`$. For $`m\ge(1+4\eta)T`$ this exceeds the exceptional threshold for large $`d`$. Subdivide the interval up to $`2T`$ into $`O(1+TH/(d\eta^7))`$ intervals of the required diameter. The diameter tends to infinity. Including the first $`4\eta T+1`$ sites above $`T`$, the proportion of survivors above $`T`$, relative to $`T`$, is at most

~~~math
 O\!\left(\eta+T^{-1}+\eta^{-2}\ln^2(8/\eta)
                         (T^{-1}+H/(d\eta^7))\right)=O(\eta).
~~~

Here $`H\le1`$ and $`\eta^{10}=d^{-1}\ln^2(2d)`$. Every transition index other than the adjoined one lies in $`(T/2,2T]`$. Comparing the bits at $`m`$ and $`2m`$ shows that the transition indices differ from the interval $`(T/2,T]`$ on $`O(\eta T)`$ sites, apart from that adjoined one. It contributes to neither sum. Integrating $`1/m`$ and $`1/\sqrt m`$ on the multiples of three in this interval now gives

~~~math
 \mathcal P(e^u)=\frac{\ln2}{3}+O(\eta),\qquad
 C(e^u)=\sqrt T\,(\kappa+O(\eta)),\qquad R=T(1+O(\eta)). \tag{2}
~~~

The Riemann-sum errors after normalization are $`O(1/T)`$. Voutier gives $`H\ge\frac14(\ln\ln d/\ln d)^3`$ for sufficiently large $`d`$. First this gives $`\ln d\gg u^{-1/3}`$. Substituting $`\ln\ln d\ge\tfrac13\ln(1/u)-O(1)`$ back into the same bound gives $`\ln d\gg u^{-1/3}\ln(1/u)`$ and $`\eta\ll\exp(-c u^{-1/3}\ln(1/u))`$, which proves (1). [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

## Bounds at the ordinary prime width

Since $`c_{\lfloor T\rfloor}=1`$, the shorter-width transfer theorem applies with $`m=\lfloor T\rfloor`$. It gives the first claim for $`n\le c_2m B(\ln(1/u))`$. Equation (2) allows replacement of $`m`$ by $`R`$ after reducing the absolute constant. [All-prime binary transfer, (1)](how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md)

For the second claim use a root $`\alpha`$ of the same minimizing polynomial. The conjugate-box or zonotope estimate bounds the logarithm of its ordinary support at width $`n\ge d`$ by $`nH+d\ln(C_2 n)`$ for an absolute $`C_2`$. Every reduction can only coalesce sums. For small $`u`$, our lower bound on $`n`$ gives $`n\ge(1+\varepsilon/2)T\ln T/\ln2`$ by (2). The function $`\ln(C_2 n)/n`$ eventually decreases, and at that lower endpoint it equals
$`\big(1+o(1)\big)\ln2/((1+\varepsilon/2)T)`$. Thus

~~~math
 \frac{\ln Y_n(\alpha)}n\le H+\frac{d\ln(C_2n)}n
             \lt H+\frac{d\ln2}{T}=u .
~~~

The same calculations give $`A=(d+1)\ln(2n)=O_\varepsilon(un)`$. In particular $`A=o(n)`$ uniformly, including at arbitrarily large widths above the cutoff. [Zonotope estimate for binary supports](discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

For completeness, the prime-ideal count used here applies to any minimal polynomial of a nontorsion unit with bounded measure and $`A=o(n)`$. The root field has absolute discriminant at most $`d^d e^{(2d-2)H}`$ by Hadamard on the conjugate Vandermonde. The effective prime-ideal theorem on $`(X,2X]`$, allowing its exceptional real zero, gives at least $`X e^{-C_3 A}`$ prime ideals. Ideals of higher residue degree cost at most $`d\sqrt{2X}`$. To remove degree-one ideals where the order is at most $`L=\lfloor\sqrt{2X}e^{-C_4 A}\rfloor`$, sum the log norms of $`\alpha^j-1`$ for $`1\le j\le L`$. The number removed is at most $`(Ld\ln2+HL(L+1)/2)/\ln X`$. Taking $`C_4`$ sufficiently large makes both losses negligible. At most $`d`$ ideals give each rational prime. This yields the stated number and orders using $`A=O_\varepsilon(un)`$. [Uniform dyadic estimate including an exceptional zero](the-natural-prime-cycle-minimum-at-almost-every-range-of-ordinary-widths.md) · [Thorner and Zaman, Theorem 1.1](https://arxiv.org/abs/1803.02823)

Finally a nonzero difference of two native endpoints has absolute field norm at most $`n^d e^{(n-1)H}`$, by evaluating the signed word at each conjugate. Its logarithm is $`O_\varepsilon(un)<\ln X`$ on these sequences. Such a difference cannot vanish at a prime ideal of norm greater than $`X`$. All equalities that already hold at $`\alpha`$ descend, giving the partition assertion.

The same width calibration can be read from a rational number. At an unattained infimum the log of the reduced denominator of $`\mathcal P(e^u)`$ is asymptotic to $`T/3`$. In the two prime-width statements, one may therefore use $`R=3\ln\mathrm{den}(\mathcal P(e^u))`$ as well, with the same arbitrary upper margin $`\varepsilon`$. [Prime-width estimate and reduced denominator](prime-widths-and-the-reduced-denominator-of-the-ternary-period.md)

In the finite-field formulation with binary polynomials of degree at most $`\log_2p`$, the greatest allowed integer degree is $`n-1`$. Every shorter support lies in $`Y_n(x)`$. For the later range above the order bound eventually exceeds $`(\log_2p)\log_2\log_2\log_2p`$, and $`e^{un}\le p^{2u/\ln2}`$ for $`n\ge2`$. Thus at least $`X^{1-O_\varepsilon(u)}`$ primes in each indicated dyad are $`(2u/\ln2)`$-bad in the published sense. The open growth statement asks that for every $`\eta>0`$ some fixed $`\delta>0`$ have only $`O_\eta(X^\eta)`$ such $`\delta`$-bad primes up to $`X`$. [Finite-field definition and Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## An ordinary generating function in the threshold index

Sample the thresholds at the rational numbers $`t_k=1+1/k`$ for integers $`k\ge5`$, and form the ordinary power series

~~~math
 A(z)=\sum_{k\ge5} a_k z^k,\qquad a_k=\mathcal P(1+1/k)\in\mathbb Q .
~~~

Its coefficients are bounded by $`4/3`$, so it is holomorphic for $`|z|<1`$. A positive gap makes $`A`$ a polynomial. If there is no gap, $`A`$ is differentially transcendental over $`\mathbb C(z)`$. More strongly, every fixed differentially algebraic power series over $`\mathbb C(z)`$ with rational Taylor coefficients disagrees with $`a_k`$ at **every sufficiently large index**. Hence even infinitely sparse exact agreement with such a series would establish a positive gap. A differential equation has yet to be obtained for these actual coefficients.

Here is a finite denominator test. If a threshold fails and $`T\ge72`$, there is a prime $`T/6<q<T/3`$ dividing the reduced denominator of its period. Bertrand's postulate supplies $`q`$ between $`\lfloor T/6\rfloor`$ and $`2\lfloor T/6\rfloor`$. Since $`3q<T`$, a doubling of $`3q`$ occurs in the period. All summands whose denominator contains $`q`$ have widths of the form $`3jq\le2T`$ with $`1\le j\le3`$. Their sum is $`(3q)^{-1}`$ times a nonempty subsum of $`1,1/2,1/3`$. Each inner denominator divides six and each reduced numerator is at most eleven. Since $`q>11`$, that prime survives reduction. All other terms are integral at $`q`$. This argument gives a largest-prime-divisor bound for each failing threshold without the prime asymptotic needed for the full denominator. [Denominator argument for all primes in a fixed interval](prime-widths-and-the-reduced-denominator-of-the-ternary-period.md#the-primes-that-survive-reduction-of-the-period)

For any failure at sufficiently large $`k`$, (2) and the degree bound in its proof give $`T\ge d\ge\exp(c k^{1/3}\ln k)`$ with an absolute $`c>0`$. The largest prime divisor of the reduced denominator of $`a_k`$ therefore exceeds every fixed power of $`k`$ eventually, uniformly at failing indices.

For comparison let $`B(z)=\sum b_k z^k\in\mathbb Q[[z]]`$ satisfy a nonzero polynomial differential equation over $`\mathbb C(z)`$. All prime divisors in the reduced denominators of $`b_0,\ldots,b_k`$ are at most $`C_B(k+1)^{C_B}`$. To see this, put $`\theta=z\,d/dz`$, clear denominators in $`z`$, and express the relation as a polynomial in $`z,B,\theta B,\ldots,\theta^r B`$. A relation descends to $`\mathbb Q`$ since the finitely many monomials give rational coefficient columns and their dependence is determined by finitely many rows. Choose a relation $`P`$ of minimal total degree in the dependent variables and clear rational denominators. At least one evaluated partial $`P_i`$ in those variables is nonzero by minimality. Let $`\mu`$ be the least order in $`z`$ among the nonzero evaluated partials. Then $`Q(k)=\sum_{i=0}^r [z^\mu]P_i\, k^i`$ is a nonzero rational polynomial.

Set $`B_{<k}=\sum_{j<k} b_j z^j`$. For $`k>\mu`$, Taylor expansion at $`B_{<k}`$ through degree $`k+\mu`$ gives

~~~math
 b_k Q(k)=-[z^{k+\mu}]P(z,B_{\lt k},\theta B_{\lt k},\ldots,\theta^r B_{\lt k}).
~~~

The Euler derivative preserves order, the quadratic error starts at $`2k`$, and the partials at the truncation agree with the full partials below degree $`k`$. Thus no later coefficient contributes at degree $`k+\mu`$. Absorb a fixed common denominator into $`Q`$ and the right side. For all sufficiently large $`k`$ the nonzero integer $`Q(k)`$ is the only possible source of new denominator primes beyond those in earlier coefficients. Induction proves the polynomial bound. This proves the asserted disagreement at every sufficiently late index if the gap is zero. The log-measure threshold $`u`$ here varies with $`k`$; the conclusion concerns existence of any positive gap. [General denominator bounds for differential equations and the fixed benchmark series](quadratic-common-denominators-and-differential-transcendence-at-a-first-drop.md#a-common-denominator-for-solutions-of-algebraic-differential-equations)


There is also a single-threshold test with explicit constants. For every integer $`k\ge10^4`$ the following are equivalent.

1. Every nontorsion unit has Mahler measure at least $`1+1/k`$.
2. Every prime divisor of the reduced denominator of $`a_k`$ is at most $`k^2`$.

The holding threshold gives $`a_k=0`$, whose reduced denominator is one. A failure gives $`T\ge2k\ln2>72`$. If the denominator had only primes at most $`k^2`$, the prime in $`(T/6,T/3)`$ would force $`T<6k^2`$. Its minimizing degree would satisfy $`d\le T\ln(1+1/k)/\ln2<9k`$, with $`H_P<1/k`$. Degree two is impossible since the trace and norm of a quadratic unit give measure at least the golden ratio for a nontorsion root. For $`3\le d\le15`$, the function $`\ln\ln d/\ln d`$ is increasing and its value at three exceeds $`3/40`$. Voutier then gives $`H_P>(3/40)^3/4>10^{-4}`$. For $`16\le d<9k`$, the same bound gives $`H_P>1/(4\ln^3(9k))>1/k`$. The last comparison holds at $`k=10^4`$ since $`\ln90000<12`$, and $`k/\ln^3(9k)`$ increases thereafter. This excludes every possible minimizing degree and proves the equivalence.

In particular, proving that the denominator of $`\mathcal P(10001/10000)`$ has no prime divisor above $`10^8`$ would establish the explicit positive gap $`10^{-4}`$. The period is defined from all the actual widths. Its denominator at this threshold has yet to be determined. A finite prefix of score bits alone cannot certify its prime factors.
