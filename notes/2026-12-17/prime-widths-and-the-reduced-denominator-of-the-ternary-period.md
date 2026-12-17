# Prime widths and the reduced denominator of the ternary period

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Write $`d_P=\deg P`$, $`H_P=\log M(P)`$ for log Mahler measure, and $`h=\inf_P H_P`$. The polynomial $`P^{[m]}`$ raises all roots to their $`m`$th powers, counting multiplicity. Define

~~~math
 G_m=\min_P 2^{d_P}\|P^{[m]}\|_1,\qquad
 T=T(u)=\min_{H_P\lt u}\frac{d_P\log 2}{u-H_P},\qquad
 c_m=\mathbf 1_{G_m\ge e^{mu}}
~~~

for $`h<u\le\log(6/5)`$. The minimum defining $`T`$ exists since any candidate bounds the degree and measure of every better one, leaving a finite coefficient box. The normalized ternary theta period and its reduced positive denominator are

~~~math
 \mathcal P(e^u)=\sum_{\substack{3\mid m\\c_m=1,\ c_{2m}=0}}\frac1m,
 \qquad b(u)=\mathop{\mathrm{den}}\big(\mathcal P(e^u)\big).
~~~

The sum is the integral of the positive Fourier series obtained by applying $`U_3-V_3`$ to the theta series of the active widths. [Theta integral and normalization](the-fixed-cusp-at-one-third-and-a-positive-period-for-the-first-drop.md)

**Theorem.** If $`h`$ is unattained, then as $`u\downarrow h`$,

~~~math
                 \log b(u)=\left(\frac13+o(1)\right)T(u).
~~~

More generally the conclusion holds for any bounded sequence of admissible $`u`$ along which a minimizer for $`T`$ has degree tending to infinity. In particular the asymptotic applies to every sequence $`u\downarrow0`$ under a zero gap. At a positive gap the ternary period is zero and its reduced denominator is one for all sufficiently small positive $`u`$.

## The coefficient norm at prime widths

Fix an integer $`a\ge1`$ and real constants $`0<A<B`$. Along any sequence with $`d=\deg P\to\infty`$, $`H_P/d\to0`$ and $`X\to\infty`$, one has

~~~math
 \frac1{dX}\sum_{AX\lt p\le BX}(\log p)
       \big(\log\|P^{[ap]}\|_1-apH_P\big)\longrightarrow0.             \tag{1}
~~~

Here and below $`p`$ in a sum denotes a prime. The three limiting conditions allow the prime window and the polynomial to vary independently. Logarithmic weights give the interval total mass $`(B-A+o(1))X`$ by the prime number theorem. [Prime number theorem](https://dlmf.nist.gov/27.12.E5)

Put $`e(v)=\exp(2\pi i v)`$. We first give the uniform cancellation used in (1). For every $`\epsilon>0`$ there is $`Q`$ such that the following holds for **every fixed open neighborhood** $`U`$ of the rational points of denominator at most $`Q`$ in $`\mathbb R/\mathbb Z`$.

~~~math
 \limsup_{X\to\infty}
 \sup_{\substack{\beta\notin U\\ AX\le Y\le BX}}
    \frac1X\left|\sum_{AX\lt p\le Y}(\log p)e(p\beta)\right|\le\epsilon.     \tag{2}
~~~

To prove it, take $`L=(\log X)^{20}`$ and choose a reduced $`b/q`$ with $`q\le\lfloor X/L\rfloor`$ and $`|\beta-b/q|\le 1/(q\lfloor X/L\rfloor)`$. If $`q>L`$, the Vinogradov–Vaughan bound for the sum up to $`Y`$ is $`O_{A,B}((X/\sqrt q+X^{4/5}+\sqrt{Xq})(\log X)^4)=o(X)`$, uniformly for $`AX\le Y\le BX`$. Subtract the corresponding sum up to $`AX`$. [Bhakta, Loughran, Rydin Myerson and Nakahara, Lemma 3.13](https://doi.org/10.1112/plms.12520)

For $`q\le L`$, put $`\gamma=\beta-b/q`$. On each invertible class modulo $`q`$, Siegel–Walfisz and partial summation give a log-weighted prime count up to $`v`$ equal to $`v/\varphi(q)+O_{A,B}(X\exp(-c\sqrt{\log X}))`$, uniformly for $`AX\le v\le BX`$ and some $`c>0`$. Partial summation against $`e(\gamma v)`$ on $`[AX,Y]`$ costs a factor $`O_{A,B}(1+X|\gamma|)=O_{A,B}(1+L)`$. Summing over classes introduces a further factor at most $`L`$ in the error. Primes in this interval exceed $`q`$ for large $`X`$. The Ramanujan sum over the classes gives the total main term

~~~math
             \frac{\mu(q)}{\varphi(q)}\int_{AX}^Y e(\gamma v)\,dv .
~~~

Since $`\varphi(q)\to\infty`$, its absolute value is at most $`\epsilon X/2`$ when $`q>Q`$ for a suitable fixed $`Q`$. If $`q\le Q`$, the distance from $`\beta`$ to this finite set of rational points is $`O(L/X)`$, so $`\beta\in U`$ for sufficiently large $`X`$. This proves (2). [Siegel–Walfisz in reduced classes](https://dlmf.nist.gov/27.12.E8)

Write each conjugate as $`|\alpha_i|e(\theta_i)`$ and set $`r_i=\min(|\alpha_i|,|\alpha_i|^{-1})`$. For fixed $`k\ge1`$ let

~~~math
 S_k(m)=\frac1d\sum_i r_i^{km}e(km\theta_i).
~~~

Bilu's theorem and radial projection give Haar measure as the weak limit of the empirical angles. The absolute logarithmic height here is $`H_P/d`$. Taking product measures and pushing forward by $`(v,w)\mapsto ak(v-w)`$ shows that the empirical measure of the $`d^2`$ pair frequencies $`ak(\theta_i-\theta_j)`$ also tends to Haar measure. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

Expand $`X^{-1}\sum_{AX<p\le BX}(\log p)|S_k(ap)|^2`$ over these pairs. For each pair the remaining amplitude $`(r_i r_j)^{kap}`$ is decreasing in $`p`$ and at most one. Partial summation bounds its contribution in absolute value by the supremum over $`Y`$ in (2). Choose $`Q`$ there, then surround its finite rational set by open arcs of total length below $`\epsilon`$. The pair proportion in these arcs tends to their length, since their boundary is finite. The trivial bound on their contribution per pair is $`O_{A,B}(1)`$ after normalization. The complement contributes at most $`\epsilon+o(1)`$. Letting $`\epsilon`$ decrease proves that the weighted second moment tends to zero. Cauchy–Schwarz gives the same limit for the first absolute moment.

Put $`E_m=\log\|P^{[m]}\|_1-mH_P\ge0`$. For every $`0<s<1`$ the reflected-root bound gives

~~~math
 \frac{E_m}{d}\le\frac{\log(d+1)}{2d}+\log\frac2{1+s}
                    +\sum_{k\ge1}\frac{s^k}{k}|S_k(m)|.
~~~

Indeed, on the unit circle, reflect every outside root through the circle and factor out $`e^{mH_P}`$. Bound each factor using $`|1-z|\le 2|1-sz|/(1+s)`$ for $`|z|\le1`$ and expand $`\log|1-sz|`$. Parseval bounds the coefficient norm by $`\sqrt{d+1}`$ times the supremum on the circle. The series has a uniformly summable tail at fixed $`s`$. Take the prime mean, use the moment bounds for each $`k`$, then let $`s`$ increase to one to prove (1). [Reflected-root bound at ordinary widths](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-uniform-estimate-for-an-individual-polynomial)

## The primes that survive reduction of the period

For every candidate, the score at width $`m`$ lies between $`2^{d_P}e^{mH_P}`$ and $`4^{d_P}e^{mH_P}`$. Consequently $`c_m=1`$ whenever $`m\le T`$. Testing a minimizer for $`T`$ gives $`c_m=0`$ whenever $`m>2T`$. If $`h`$ is unattained and $`u\downarrow h`$, the degree of any such minimizer tends to infinity, since $`H_P\in[h,u)`$ and only finitely many bounded-degree polynomials have bounded measure. In the more general hypothesis of the theorem one still has $`H_P/d_P\to0`$ and $`T\to\infty`$.

Fix $`0<\delta<1/3`$ and consider any prime $`\delta T\le p\le T/3`$. For large $`T`$ it exceeds three. The width $`3p`$ survives, while sufficiently many doublings of $`3p`$ give a failed width. The last surviving width before its first failure occurs in the period. All terms of the period whose denominators are divisible by $`p`$ sum to

~~~math
             \frac1{3p}\sum_{k\in K_p}\frac1k,
       \qquad \varnothing\ne K_p\subseteq
                \{1,\ldots,\lfloor 2/(3\delta)\rfloor\}.
~~~

There are finitely many possible inner sums for fixed $`\delta`$, all positive rationals. Once $`p`$ exceeds every numerator and denominator of this finite family in lowest terms, the displayed sum has $`p`$-adic valuation $`-1`$. Every other summand is $`p`$-integral. Thus every prime in this interval divides $`b(u)`$. The prime number theorem gives $`\liminf\log b(u)/T\ge1/3-\delta`$.

Conversely, $`b(u)`$ divides $`3\mathop{\mathrm{lcm}}(1,\ldots,\lfloor2T/3\rfloor)`$. All prime powers beyond their first powers contribute $`O(\sqrt T\log T)`$ to the logarithm, since each such prime is at most $`\sqrt{2T}`$ and contributes $`O(\log T)`$. The first powers through $`(1+\delta)T/3`$ cost at most $`((1+\delta)/3+o(1))T`$. A larger prime $`p`$ dividing $`b(u)`$ can occur only at the width $`3p`$, since $`6p>2T`$. Such a width must survive. For a fixed minimizer $`P`$ of degree $`d`$ at $`T`$, this implies

~~~math
 E_{3p}\ge 3p(u-H_P)-d\log2
        = d(\log2)(3p/T-1)>\delta d\log2 .
~~~

Use (1) with $`a=3`$, $`X=T`$, $`A=(1+\delta)/3`$ and $`B=2/3`$. Positivity bounds the total log weight of these exceptional primes by $`o(T)`$ for each fixed $`\delta`$. This proves $`\limsup\log b(u)/T\le(1+\delta)/3`$. Sending $`\delta`$ to zero in both bounds proves the theorem. It determines the denominator growth conditional on an unattained infimum. A positive lower bound for $`h`$ remains open.
