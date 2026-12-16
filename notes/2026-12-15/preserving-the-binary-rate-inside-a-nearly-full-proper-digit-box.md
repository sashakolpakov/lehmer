# Preserving the binary rate inside a nearly full proper digit box

Fix a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ with minimal polynomial $`P`$. Let $`Y_j(z)`$ count distinct sums of subsets of $`1,z,\ldots,z^{j-1}`$, over the field containing $`z`$. Concatenating binary words gives the native rate

~~~math
 h(\alpha)=\lim_{j\to\infty}\frac{\log Y_j(\alpha)}j
          =\inf_{j\ge1}\frac{\log Y_j(\alpha)}j\le\log M(P).
~~~

The last bound follows by counting lattice points of $`\mathbb Z[\alpha]`$ in the embedding box for the binary sums at this fixed polynomial. [Native subadditivity and upper bound](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md)

Let $`w=w(n)\ge1`$ and $`B=B(n)\ge1`$ be integers with

~~~math
                w=o(n),\qquad (2B+1)^{w+1}\le 2^n/n^2                 \tag{1}
~~~

for all sufficiently large $`n`$. On a set of primes of relative density one, depending on the fixed source and the two prescribed functions, the following holds simultaneously for every root $`x`$ of $`P\bmod p`$, with $`n=\lceil\log_2 p\rceil`$. There exist $`m\ge1`$ and $`y\in\mathbb F_p^\times`$ such that

~~~math
 \begin{gathered}
 y^m=x,\qquad \langle y\rangle=\langle x\rangle,\\
 F(y)\ne0\quad\text{for all nonzero }F\in\mathbb Z[T],\quad \deg F\le w,\quad \max_i |F_i|\le B,\\
 \frac{\log Y_n(x)}n=h(\alpha)+o(1),\qquad
 \frac{\log Y_n(y)}n=h(\alpha)+o(1).
 \end{gathered}                                                       \tag{2}
~~~

All errors in (2) are uniform over the marked roots of this fixed source. In particular the $`(B+1)^{w+1}`$ words on $`1,y,\ldots,y^w`$ with digits in $`[0,B]`$ give that many distinct elements of the same prime field. At each width $`w=o(n)`$ one can take the largest $`B`$ allowed by (1). Then

~~~math
                      (B+1)^{w+1}\ge\frac{2^n}{n^2 3^{w+1}}
                                     =p^{1-o(1)}.                       \tag{3}
~~~

Indeed maximality gives $`(2B+3)^{w+1}>2^n/n^2`$, and $`3(B+1)\ge2B+3`$. Thus the digit box occupies nearly the entire field on the logarithmic scale. The binary rate at the same multiplier still converges to the selected native rate. The theorem permits arbitrarily slow divergence of $`n/w`$. Its fixed-source quantifier is important for the rate limit.

There is a simultaneous conclusion for integer relations with unequal coefficient sizes. For every $`1\le s\le w+1`$ let

~~~math
 \Lambda_s(y,p)=\left\{a\in\mathbb Z^s:\sum_{j=0}^{s-1}a_jy^j=0\pmod p\right\},
 \qquad r(a)=\prod_{j=0}^{s-1}\max(1,|a_j|).
~~~

At the same mark one can require, for any prescribed fixed $`\tau>1`$,

~~~math
 \min_{0\ne a\in\Lambda_s} r(a)=p^{1-o(1)},\qquad
  \sum_{0\ne a\in\Lambda_s}r(a)^{-\tau}=p^{-\tau+o(1)}               \tag{4}
~~~

uniformly in $`s\le w+1`$. These are respectively the Zaremba index and the dual sum $`P_\tau`$ for the rank-one lattice rule with generating vector $`(1,y,\ldots,y^{s-1})`$ modulo $`p`$. At $`\tau=2`$ the square root of the second quantity is the worst-case integration error for the periodic Hilbert space with squared Fourier norm $`\sum_a r(a)^2|\widehat f(a)|^2`$. Indeed the normalized character average over the lattice nodes is precisely the indicator of $`\Lambda_s`$. [Zaremba index and dual sums, section 1.8](https://www.math.unipd.it/~alvise/PHD_2024/LEZIONI/MONTECARLO/PDF_MONTECARLO/DICK_Lattice%20Rules.pdf#page=58) · [Korobov space integration error for rank-one rules](https://web.maths.unsw.edu.au/~josefdick/preprints/Dick_Pillichshammer_preprint.pdf#page=32)

## Radicals with independent rows

There are only finitely many primes $`\ell`$ with $`\alpha\in K^{\times\ell}`$ for $`K=\mathbb Q(\alpha)`$. An $`\ell`$th root in $`K`$ would have positive absolute logarithmic height $`h_{\rm abs}(\alpha)/\ell`$ and degree at most $`d`$, contradicting Northcott finiteness along an unbounded sequence of such primes.

Choose $`L=L(n)\to\infty`$ with $`L\le\log\log n`$ and $`L(w+d)=o(n)`$. At a density-one set of primes there is an odd prime $`\ell\le L`$ outside the finite list just described with $`\ell\nmid p-1`$. For any fixed $`T`$, failure eventually puts $`p\equiv1\bmod D_T`$, where $`D_T`$ is the product over all eligible $`\ell\le T`$. This progression has relative density $`1/\varphi(D_T)`$, tending to zero as $`T\to\infty`$. [Prime number theorem for arithmetic progressions](https://math.mit.edu/classes/18.785/2015fa/ProblemSet9.pdf#page=5)

Take $`m\in\{1,\ell,\ell^2,\ldots\}`$ least with $`dm>w`$, so $`dm\le L(w+d)=o(n)`$. If $`\beta^m=\alpha`$, then $`P(T^m)`$ is irreducible over the rationals and $`1,\beta,\ldots,\beta^{m-1}`$ are independent over $`K`$. Here is the elementary binomial argument. In characteristic zero, if $`u\notin E^{\times\ell}`$ then $`T^\ell-u`$ is irreducible over $`E`$: otherwise a root has degree $`j<\ell`$, its norm to $`E`$ has $`\ell`$th power $`u^j`$, and Bézout on $`j,\ell`$ puts $`u\in E^{\times\ell}`$. At every preceding radical of degree $`\ell^a`$ over $`K`$, the norm of its generator is $`\alpha`$ since $`\ell`$ is odd. The generator cannot be an $`\ell`$th power in its own field because its norm would also be an $`\ell`$th power in $`K`$. Induction proves the assertion. The case $`m=1`$ is immediate.

Write $`n=ms+j`$, $`0\le j<m`$. Separating the monomials by their exponent modulo $`m`$ gives the exact formula

~~~math
                Y_n(\beta)=Y_{s+1}(\alpha)^jY_s(\alpha)^{m-j}.         \tag{5}
~~~

Every choice of the $`m`$ native row endpoints occurs independently. Two different choices cannot give the same sum by linear independence. The normalized logarithm in (5) is a weighted mean of the rates at $`s,s+1`$. Since $`n/m\to\infty`$ uniformly in the allowed choices, it tends to $`h(\alpha)`$. This removes the degree-times-log-width cost for the fixed source. At a marked prime the unique $`m`$th root $`y`$ of $`x`$ lies in $`\langle x\rangle`$ and has the same order because $`m`$ is invertible modulo $`p-1`$.

## Removing short congruences

Work on $`2^{n-1}<p\le2^n`$. Before examining the primes, use all exponents $`m`$ obtained by the least-power rule from eligible $`\ell\le L`$. There are at most $`L+1`$ candidates, counting $`m=1`$ once. The coarser bound $`O(L\log n)`$ also suffices. For every allowed nonzero $`F`$ in (2), its resultant with $`P(T^m)`$ is a nonzero integer, since $`\deg F\le w<dm`$. Its log absolute value is at most

~~~math
            dm\log((w+1)B)+w\log M(P).
~~~

Indeed $`M(P(T^m))=M(P)`$. By (1) we have $`\log B\le n\log2/(w+1)`$, and the last display is $`O_\alpha(Ln\log n)`$. Each resultant costs $`O_\alpha(L\log n)`$ prime divisors on the dyad. As the number of hosts is at most $`2^n/n^2`$, even the coarser candidate count gives at most $`O_\alpha(2^n(L\log n)^2/n^2)=o(2^n/n)`$ prime deletions. At any remaining marked prime none of the hosts vanishes at $`y`$. This sieve uses the number of hosts and allows individual nonzero norms larger than $`p`$.

## Recovering the native rates after reduction

For each candidate $`m`$ and also for the original source $`m=1`$, let $`N_m`$ be its native width-$`n`$ support size and take one representing binary word for each of

~~~math
                  J_m=\min\{N_m,\lfloor 2^n e^{-\sqrt n}\rfloor\}
~~~

distinct native endpoints. All choices are made before reduction. Every nonzero difference of representatives has a nonzero integer norm with log absolute value at most $`dm\log n+(n-1)\log M(P)=O_\alpha(n\log n)`$. Over all primes on the dyad the number of pairs whose norm is divisible by the prime, counted with multiplicity, is $`O_\alpha(J_m^2\log n)`$. Remove primes at which this number exceeds $`J_m/2`$. Their total number, even across all candidate exponents, is $`O_\alpha(2^n e^{-\sqrt n} L(\log n)^2)=o(2^n/n)`$.

At each surviving prime every marked reduction has at least $`J_m/2`$ of the chosen endpoints. A fiber of size $`k`$ loses $`k-1\le\binom{k}{2}`$ distinct labels. Native equalities persist on reduction, yielding the upper bound $`N_m`$. Since $`N_m\le2^n`$, truncation and collisions change the normalized log count by at most $`O(n^{-1/2})`$. Equation (5) and the case $`m=1`$ now give both limits in (2). The prime exceptions summed over dyads have relative density zero.

## All coefficient shapes in the dual lattice

Write $`X=2^n`$, $`\theta=s/n`$ and set

~~~math
                       U_s=\frac{X}{n^4(6+4n/s)^s}.
~~~

The number of vectors $`a\in\mathbb Z^s`$ with $`r(a)\le U_s`$ is at most

~~~math
 U_s^{1+\theta}\big(1+2\zeta(1+\theta)\big)^s
 \le U_s 2^s(3+2/\theta)^s=X/n^4.
~~~

Here $`U_s\le X`$ and $`\zeta(1+\theta)\le1+1/\theta`$ by the integral test. For each nonzero vector, the associated polynomial $`F=\sum_{j<s}a_jT^j`$ cannot vanish at the native radical, as $`s-1\le w<dm`$. Its coefficient one-norm is at most $`sr(a)`$. Consequently its log absolute norm is $`O_\alpha(n^2)`$ when $`r(a)\le U_s`$. Over all $`s\le n`$ and all $`L+1`$ candidate exponents this excludes only $`O_\alpha(X(L+1)/n^2)=o(X/n)`$ primes. Every remaining nonzero dual vector thus has $`r(a)>U_s`$. Since $`s\log(6+4n/s)=o(n)`$ uniformly for $`s\le w+1=o(n)`$, and $`(p,0,\ldots,0)`$ belongs to the dual lattice, this proves the first part of (4).

For the second part, fix $`\tau>1`$. Eventually $`\theta<\tau-1`$ at all the prescribed dimensions. For each candidate and each $`s`$, sum over all other nonzero vectors with $`r(a)>U_s`$, giving each weight $`r(a)^{-\tau}`$. The number of dyadic prime divisors of the norm of $`F(\beta)`$ is $`O_\alpha(n+\log r(a))`$, by the same one-norm estimate divided by $`\log(X/2)`$. Thus the total weight of divisibilities, summed over dyadic primes, is at most

~~~math
 \begin{aligned}
 &O_\alpha(1)U_s^{1+\theta-\tau}
       \sum_{a\in\mathbb Z^s}\frac{n+\log r(a)}{r(a)^{1+\theta}}\\
 &\qquad\ll_\alpha U_s^{1+\theta-\tau}
       (3+2/\theta)^s(n+s/\theta^2)
 \le X^{1-\tau}\exp\big(C_{\alpha,\tau}D_s\big),\qquad
 D_s=\log n+s\log(2+n/s).
 \end{aligned}
~~~

For the logarithmic sum expand $`\log r(a)`$ over its coordinates and use $`\sum_{k\ge1}(\log k)k^{-1-\theta}\ll\theta^{-2}`$ for $`0<\theta\le1`$. All terms are nonnegative, so summation over the infinite tail is valid. The displayed estimate excludes at most $`O(Xn^{-8})`$ primes per dimension and candidate if the threshold for a prime is $`X^{-\tau}\exp((C_{\alpha,\tau}+8)D_s)`$. Summing these exceptions is still $`o(X/n)`$. At surviving primes the short part is empty and the dual sum is bounded by this threshold, with $`D_s=o(n)`$ uniformly. The contribution from $`(p,0,\ldots,0)`$ supplies the matching lower bound in the exponent. This proves (4).

## A remaining finite-group statement

Fix the prospective widths $`w=o(n)`$ and the maximal heights in (1). It suffices for the positive-gap problem to prove some uniform positive binary rate on the eligible prime-field inputs having this proper digit box, on a density-one set of primes. For each fixed nontorsion source, completely split primes of its splitting field have positive relative density. The subset where a marked root has order less than $`n`$ has density zero: sum the prime divisors of the nonzero resultants of $`P`$ with $`T^i-1`$ for $`i<n`$, whose log absolute values are at most $`d\log2+i\log M(P)`$. Consequently the proposed lower bound applies to the $`y`$ in (2) at arbitrarily large primes, giving the same lower bound for $`h(\alpha)`$ and hence for $`\log M(P)`$. Exact orders also transfer whenever a stricter range is already established for the chosen marks. A positive lower bound on these proper-box inputs remains open. [Fixed-source split primes and order](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md)
