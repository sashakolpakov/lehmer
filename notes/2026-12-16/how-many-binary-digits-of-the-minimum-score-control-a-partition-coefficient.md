# How much binary precision recovers one cyclic partition coefficient?

At an odd prime $p$ write $n=\lceil\log_2p\rceil$. The subset sums of $2^0,2^1,\ldots,2^{m-1}$ fill $\min(2^m,p)$ residues. Thus their rounded binary logarithm increases exactly at $m=1,\ldots,n$. The corresponding 24-colored partition count at weight $n^2$ is
~~~math
 A_n=[q^{n^2}]\prod_{m=1}^n(1-q^m)^{-24}.
~~~
Every positive integer width $n\ge2$ occurs, by Bertrand's postulate. The multiplier two has order at least $n$ since $p\mid2^r-1$ implies $2^r>p$.

For a monic irreducible polynomial $P$ of a nontorsion algebraic unit, let $P^{[s]}$ raise the roots to the power $s$ with multiplicities, $L$ sum the absolute coefficients, and $G_s=\min_P2^{\deg P}L(P^{[s]})$. Define
~~~math
 D_B(n)=[q^{n^2}]\prod_{m:\ v_2(G_{m+4095})\le B}(1-q^m)^{-24},
 \qquad B(n)=\min\{B\ge0:D_B(n)\ge A_n\}.
~~~
In the minimum $B$ is an integer. It exists since a finite precision retains every part through $n$. The offset starts the scores at width 4096. All logarithms denoted by $\ln$ are natural.

* At precision 19 one has $D_{19}(n)\le e^{-0.002n} A_n$ for all sufficiently large $n$. If the degree-ten benchmark has least measure, $B(n)=20$ eventually. If a smaller measure exists, $B(n)\ge56$ eventually.
* A precision growing with the width can already certify a positive uniform gap. It suffices to prove $D_{B_j}(2^j)\ge A_{2^j}\exp(-o(2^j))$ at every sufficiently large $j$ for integers $B_j\le(45/32)2^j(\ln\ln(2^j))^3/(\ln(2^j))^4$. An exponential lower bound $D_{B_j}(2^j)\ge\exp(\eta2^j)$ with any fixed $\eta>0$ suffices if $B_j=O(2^j/j^4)$.
* A separate comparison holds unconditionally at each slow multiplier. If $g=\ln Y_n(x)/n\to0$, $\operatorname{ord}_p(x)\ge n$, and $A(p,x)$ is its partition count, then $D_B(n)\ge A(p,x)$ at some $B\le(2+o(1))ng/\ln(1/g)$. Here $Y_m(x)$ counts the subset sums of the first $m$ powers. This comparison uses the part sizes from the increases of $\lceil\log_2Y_m(x)\rceil$. The precision for these slow inputs depends on their measured growth. The comparison at the stated dyadic precision for $A_n$ remains open. [Cyclic partition count and its upper bound](a-partition-coefficient-at-the-square-of-the-binary-width.md)

## The comparison at precisions 19 and 20

Put $K(u)=-\ln(1-e^{-u})$. For the model with parts through $n$, the finite colored partition estimate gives
~~~math
 \ln A_n=n\Phi(1)+O(\ln n),\qquad
 \Phi(1)=t_*+24\int_0^1 K(t_*u)\,du,\qquad
 24\int_0^1\frac{u}{e^{t_*u}-1}\,du=1 .
~~~
The last integral decreases strictly with $t_*$. Its left side at 6 is at least $(24/36)(\pi^2/6-7/(e^6-1))>1$, using $\int_6^\infty v/(e^v-1)\,dv\le7/(e^6-1)$. Thus $t_*>6$. [Finite partition estimate, proof of (11)](ordinary-binary-growth-detected-by-sparse-lists-of-large-power-strides.md#a-discriminant-prefix-within-logarithmically-many-widths-of-saturation)

Let $\tau$ be the degree-ten Salem benchmark with minimal polynomial $P_0=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Take one root $z_i$ from each of its four nonreal inverse pairs. Their arguments divided by $2\pi$, together with one, are rationally independent. Indeed, if a product of powers of the $z_i$ is a root of unity, apply an automorphism of the splitting field carrying a specified $z_i$ to $\tau$. Its inverse is carried to $\tau^{-1}$ and every other chosen root still has modulus one. Absolute values force the specified exponent to vanish. By torus equidistribution, among $s$ divisible by 31 the proportion with $\Re(z_i^s)>0$ for all four $i$ tends to $1/16$. The shift $s=m+4095$ preserves the resulting density $1/496$ among part sizes.

At these widths each reciprocal quadratic has alternating signs, so $L(P_0^{[s]})=P_0^{[s]}(-1)$. The latter has 2-adic valuation ten at every multiple of 31. When the benchmark wins, the score thus has valuation 20. At a strict drop in a single width $s\ge4096$ every winner has degree at least 56, hence the score has valuation at least 56. Consequently every part in the indicated set is omitted at precision 19 regardless of the minimizing polynomial. [Valuations, degree exclusion and the finite-part dichotomy](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md#the-benchmark-on-multiples-of-31)

Put $\rho=495/496$. The allowed sizes at precision 19 have upper density at most $\rho$. For fixed $t>0$ this bounds the upper limit of $n^{-1}\sum_{m\text{ allowed}}K(tm/n)$ by $\rho\pi^2/(6t)$. Indeed, for any $\epsilon>0$ their cumulative count through $y$ is at most $(\rho+\epsilon)y+C_\epsilon$ for $y\ge1$. Summation by parts bounds the normalized contribution of the constant by $O_\epsilon(K(t/n)/n)$, and $\int_0^\infty K(u)\,du=\pi^2/6$. Evaluating the product at $q=e^{-t/n}$ and choosing $t=2\pi\sqrt\rho$ gives $D_{19}(n)\le\exp((4\pi\sqrt\rho+o(1))n)$.

The unrestricted pressure $t+4\pi^2/t$ is at least $4\pi$. At $t=t_*$ its excess over the pressure with the parts capped at $n$ is $24\int_1^\infty K(t_*u)\,du\le 24/[t_*(e^{t_*}-1)]$. This follows by expanding $K$ as a positive exponential series. Hence
~~~math
 \Phi(1)-4\pi\sqrt\rho
 \ \ge\ 4\pi(1-\sqrt\rho)-4/(e^6-1)
 \ >\ 0.002.
~~~
This proves the unconditional exponential separation. With an optimal benchmark, precision 20 retains every part. With any smaller unit, the benchmark loses every sufficiently large width by the score inequalities below. Only finitely many part sizes can then be retained even at precision 55, giving $D_{55}(n)\le(n^2+1)^{O(1)}$. Both conclusions about $B(n)$ persist if the comparison allows a factor $\exp(-o(n))$ on the right.

## What a comparison forces on the winning degrees

Suppose $D_B(n)\ge A_n\exp(-o(n))$, where $B$ may depend on $n$. Compare the two pressures at $q=e^{-t_*/n}$. The upper estimate for $D_B$ is the evaluated product times $e^{t_*n}$. For $A_n$ the logarithm of this estimate is exact up to $O(\ln n)$ by the formula for $\Phi(1)$ and a decreasing Riemann sum. Each omitted size at most $n$ costs at least $24K(t_*)$ in log pressure. All potential extra sizes above $n$ contribute at most $24n\int_1^\infty K(t_*u)\,du\le24n K(t_*)/t_*$, since $K(t_*u)\le e^{-t_*(u-1)}K(t_*)$ for $u\ge1$. Therefore
~~~math
 \#\{m\le n:v_2(G_{m+4095})>B\}\le (1/t_*+o(1))n .
~~~
On writing $a=1-1/t_*>5/6$, the largest retained $m\le n$ is at least $(a-o(1))n$. At least $(1/2-1/t_*-o(1))n$ are retained in $[n/2,n]$. Every retained width has all its winning degrees at most $B$, since $2^{\deg P}$ divides its winning score. The same conclusions follow from comparison up to $\exp(-o(n))$ with the actual counts in the high-order families satisfying (11) in the linked partition estimate.

Let $h=\inf_P\ln M(P)$, $\gamma_s=\ln G_s/s$, and $n_j=2^j$. The score inequalities
~~~math
 2^d M(P)^s\le 2^d L(P^{[s]})\le 4^d M(P)^s
~~~
give $\gamma_s\to h$ by comparison with each fixed polynomial. Under the comparison at the dyadic widths choose a retained $m_j$ as large as possible below or equal to $n_j$, and a winner $P_j$ of degree $d_j$ at $s_j=m_j+4095$. Thus $s_j\ge(a-o(1))2^j$ and $d_j\le B_j$. Testing $P_{j+1}$ at $s_j$ gives
~~~math
 \gamma_{s_j}\le\ln M(P_{j+1})+2(\ln2)d_{j+1}/s_j
                \le\gamma_{s_{j+1}}+2(\ln2)B_{j+1}/s_j.
~~~
Suppose $B_j\le (K_0+o(1))n_j(\ln\ln n_j)^3/(\ln n_j)^4$ for a fixed $K_0$. Telescoping to infinity and summing $\sum_{i\ge j}(\ln i)^3/i^4\sim(\ln j)^3/(3j^3)$ yields
~~~math
 \gamma_{s_j}\le h+
 \left(\frac{4K_0}{3a(\ln2)^3}+o(1)\right)\frac{(\ln j)^3}{j^3}.
~~~
If $h=0$, the degrees $d_j$ tend to infinity, since bounded degree and bounded measure leave only finitely many polynomials, each of positive log measure. Louboutin's inequality gives $\ln M(P_j)\ge(9/4-o(1))(\ln\ln d_j/\ln d_j)^3$. Using $d_j\le O(2^j)$ and eventual monotonicity of this function gives a lower bound for $\gamma_{s_j}$ with coefficient $9/(4(\ln2)^3)-o(1)$ in front of $(\ln j)^3/j^3$. Consequently $K_0\ge27a/16>45/32$. This proves the growing-precision sufficient criterion. [Louboutin's constant, recalled on page 2 of Voutier](https://arxiv.org/pdf/1211.3110#page=2)

For the weaker comparison $D_{B_j}(n_j)\ge e^{\eta n_j}$, use $t=\eta/4$ in the simple evaluated upper estimate. Choose fixed $0<u<v$ such that $24\int_0^u K(ty)\,dy+24\int_v^\infty K(ty)\,dy<\eta/2$. If every size in $[un_j,vn_j]$ is omitted, the upper bound gives $\ln D_{B_j}(n_j)/n_j\le3\eta/4+o(1)$, a contradiction. We thus still have $s_j\asymp_\eta 2^j$ with $d_j\le B_j$. The telescoping upper excess over $h$ is $O_\eta(j^{-3})$ for $B_j=O(2^j/j^4)$, again contradicting the degree lower bound when $h=0$.

There is an upper bound in the opposite direction. For each fixed nontorsion unit polynomial with degree $d$ and $H=\ln M(P)$, every part up through $n$ is retained at precision $\lceil2d+(n+4095)H/\ln2\rceil$, by $v_2G_s\le\log_2G_s$ and the upper score estimate. Taking the upper limit first and the infimum over polynomials second gives $\limsup B(n)/n\le h/\ln2$. A vanishing gap would therefore force $B(n)=o(n)$ while requiring the fourth-logarithm scale to be reached at infinitely many dyadic widths.

## A direct coefficient comparison at a slow multiplier

Take $x$ with order at least $n$ and $g=\ln Y_n(x)/n\to0$ at primes tending to infinity. Put $v=\ln(1/g)$. The measured inverse theorem gives one nontorsion unit polynomial of degree $d\le(1+o(1))ng/v$ and log measure $H\le(1+o(1))g$. Here $ng/v\to\infty$, for instance by the inverse height upper bound and Louboutin's lower bound with $d\le n$. [Simultaneous degree and measure estimate (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Fix $C>\pi/(6\sqrt{\ln2})$ and take
~~~math
 L=\left\lceil Cn\sqrt g/v\right\rceil,\qquad
 B=\left\lceil 2d+(L+4095)H/\ln2\right\rceil.
~~~
Every size $m\le L$ is retained. For each of the $24L$ color-and-size choices except one color at size one, use any multiplicity through $\lfloor n^2/(24L^2)\rfloor$. The total weight is at most $n^2$, and filling the balance with the reserved color injects these choices into partitions at weight $n^2$. We obtain
~~~math
 \ln D_B(n)\ge(24L-1)\ln(1+\lfloor n^2/(24L^2)\rfloor)
                 =(24C+o(1))n\sqrt g.
~~~
Indeed $L\sim Cn\sqrt g/v$ and the logarithm on the left is $v+O(\ln v)$. The slow-input upper bound for the cyclic partition coefficient gives $\ln A(p,x)\le(4\pi+o(1))\sqrt{n\lceil ng/\ln2\rceil}$. The chosen $C$ makes $D_B(n)\ge A(p,x)$ for all sufficiently late marks. The required precision satisfies $B\le(2+o(1))ng/v$, and hence is a vanishing fraction of the number of binary threshold crossings through width $n$. [Uniform cyclic coefficient estimate (1)](a-partition-coefficient-at-the-square-of-the-binary-width.md#counting-partitions-from-the-first-crossings)
