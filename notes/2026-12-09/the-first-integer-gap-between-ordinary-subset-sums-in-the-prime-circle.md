# The first integer gap between ordinary subset sums in the prime circle

Let $p$ be an odd prime, $n=\lfloor\log_2 p\rfloor$, and $A$ the set of subset sums of $1,y,\ldots,y^{n-1}$ modulo $p$, where $y\ne0$. Write $K=|A|$, $D=A-A$, $B=|D|$ and $c_n$ for the probability that two independent fair words have the same value. For a residue $u$ let $|u|_p$ be its distance from zero on the integer circle of circumference $p$. Define
```math
       T=\min\{ |u|_p : u\in D,\ |u|_p>n\},
```
using $T=p$ when the set is empty. Every candidate for $T$ is obtained by using each of the original powers with coefficient $-1$, $0$ or $1$.

On a single density-one set of primes, for all sufficiently large $p$ and **all** nonzero $y$,
```math
     \frac{p c_n}{B\,n^C}\ \le\ T\ \le\ \frac{2(n+1)p}{K} .          \tag{1}
```
Here and below $C$ can be taken absolute. The upper bound holds at every prime. In particular, on these primes
```math
    \ln K-O(\ln(2n)) \ \le\ \ln(p/T)
      \ \le\ (1+\log_2 3)\ln K+O(\ln(2n)).                              \tag{2}
```
The last inequality uses $1/c_n\le K$ and the binary support inequality $B\le K^{\log_2 3}$. The elementary $B\le K^2$ also gives (2) with coefficient three. [Signed-difference bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

It follows that the following two assertions are equivalent, allowing different absolute positive constants and density-one sets.

* Every multiplier of order greater than $p^{1/3}$ on a density-one set of primes gives at least $p^\delta$ ordinary binary sums for some fixed $\delta>0$.
* For some fixed $\epsilon>0$, at each such multiplier on a density-one set of primes there is one signed word $F$ of degree less than $n$ with
```math
                       n< |F(y)|_p\le p^{1-\epsilon}.                       \tag{3}
```

The first assertion implies the second for any $\epsilon<\delta$, by the every-prime upper bound on $T$. Conversely (3) implies the first for every $\delta<\epsilon/(1+\log_2 3)$, by (2). This is the original high-order finite-field criterion for Lehmer expressed as an integer hitting problem on the same list. In particular it asks for a single witness at ordinary width, and allows the witness to depend on $p$ and $y$. Its existence at every required multiplier remains open. [Finite-field criterion and the order quantifiers](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

At every sufficiently large prime, the existing shortest-return estimate already gives a signed witness with
```math
 n<|F(y)|_p\le p\exp\!\left[-c n
       \left(\frac{\ln\ln(3n)}{\ln(3n)}\right)^3\right]
```
for every eligible $y$, by the upper bound on $T$. Indeed the collision entropy is at least this exponent before reducing the absolute constant, and $K\ge1/c_n$. The remaining improvement needed in this all-multiplier conclusion is to replace the vanishing logarithmic factor by a fixed positive constant on a density-one set of primes. [Ordinary shortest-return estimate](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

## Circular spacings

If $K\le2(n+1)$ the upper bound in (1) follows from $T\le p$. Otherwise put the elements of $A$ in cyclic order. The forward distances from each element to its $(n+1)$st successor sum to $(n+1)p$. Every distance is at least $n+1$, since the elements are distinct integers modulo $p$. Some distance is at most $(n+1)p/K<p/2$, hence is a candidate for $T$.

## Excluding intermediate signed values on one set of primes

Use dyads $X=2^n\le p<2X$. For each integer $0\le j<n$ there is a catalogue of $O(2^j n^2)$ monic irreducible unit polynomials $P$ of degree at most $n$ and Mahler measure at most $\sqrt{n+1}$. It includes a polynomial vanishing at each nonzero $y$ on this dyad with $c_n(y)\ge2^{-j}$. To construct it, sample $O(2^j n)$ differences of independent fair $(j+1)$-bit words. Each eligible pair is hit by a nonzero difference with probability at least $2^{-j-1}$ per trial, by convolution monotonicity and subtraction of the identical-word probability. A union bound over fewer than $4X^2$ pairs gives a sample hitting them all. Strip initial powers of $T$ and take all irreducible factors. The nonzero end coefficients of a signed difference have absolute value one. The catalogue is fixed before the following tests. [Construction and norm sieve](how-many-subset-sums-a-slow-multiplier-reaches-at-longer-widths.md#bounding-extra-collisions-after-reduction)

Fix a root $\alpha$ of each listed $P$ and form its native signed difference set $D_0$ at width $n$. Let $B_0=|D_0|$. Choose one signed representative per value. At every root $y$ of $P$ modulo $p$, reducing these representatives covers $D$. Give all $B_0$ representatives equal weight. Two independent draws have native collision probability $1/B_0$ and modular collision probability at least $1/B$.

Uniformly outside $o(X/\ln X)$ primes in the dyad, their excess collision probability is at most $2^j n^{10}/X$ for every listed factor and reducing root. Indeed for a fixed pair of representatives distinct natively, the logarithm of the absolute norm of their difference is at most $n\ln(2n)+(n-1)\ln M(P)=O(n\ln(2n))$. There are $O(\ln(2n))$ dyadic prime divisors. One may take the maximum excess over the roots at each prime, since an extra collision at even one root requires this divisibility. Average over the words, apply Markov's inequality, then sum over factors and lists. This proves the uniform estimate. Consequently $B_0\le2B$ whenever $2^j B n^{10}/X\le1/2$.

For each listed factor screen its representatives against the integers $u$ with
```math
                    |u|\le U_P=\left\lfloor\frac{X}{2^j B_0 n^{10}}\right\rfloor .
```
For a representative with native value $z$, skip the comparison if $z=u$ exactly. In all other comparisons the nonzero integer $N_{\mathbb Q(\alpha)/\mathbb Q}(z-u)$ has logarithm of its absolute value at most $n\ln(n+X)+n\ln M(P)=O(n^2)$. It contributes $O(n)$ dyadic prime divisors. If $U_P\ge1$, there are $O(X/(2^j n^{10}))$ comparisons per factor. Summation over $j$ and factors removes $O(X/n^6)$ primes. When $U_P=0$ no exclusions are needed. These exclusions and the collision exclusions over all dyads have relative density zero among the primes.

Since $\alpha$ is an algebraic unit, some conjugate has modulus at most one. Thus any native signed endpoint that is an integer has absolute value at most $n$. On the retained primes any integer $u$ of absolute value at most $U_P$ represented by a signed word at $y$ already occurs as exactly that integer natively. In particular $T>U_P$ when $U_P<p$.

Take $j=\lceil-\log_2 c_n\rceil$. If $j\ge n$, or $2^j B n^{10}/X>1/2$, the claimed lower bound on $T$ follows already from $T\ge1$ after increasing $C$. Otherwise $B_0\le2B$, $2^j\le2/c_n$ and $p<2X$. The lower bound in (1) follows. The argument needs no restriction on the order of $y$.

## What the gap means for the actual endpoint set

Whenever $T>2n$ and $p>4n$, two endpoints are in the same class if their circle distance is at most $n$. This is an equivalence relation by the triangle inequality and the absence of distances in $(n,T)$. Each class lies in an arc of length at most $n$, and any two distinct classes have distance at least $T$. To see the diameter assertion, choose a member of the class and take signed integer representatives of the displacements from it in $[-n,n]$. Differences among the representatives have absolute value at most $2n<p/2$, hence at most $n$.

On any slow sequence $\ln K=o(\ln p)$ in the retained primes, these classes are exactly the ordinary native values modulo $\mathbb Z$ for each chosen marked factor on the collision list at the indicated $j$. Indeed $U_P=p^{1-o(1)}>n$. If two prime endpoints are within $n$, the test above forces their native difference to equal the same integer (including zero), regardless of the representatives. In the other direction every native integer difference is bounded by $n$ and reduces to an actual difference of that size. Thus the endpoints cluster into arcs of logarithmic length with interclass distances at least $p^{1-o(1)}$. The exponents allow a subpower number of classes.

## Keeping prescribed combinatorial data on the two subsets

Give every binary word any label taking at most $L$ different values. Choose one representative of each of the $K$ original endpoints. Some label contains at least $K/L$ of these distinct endpoints. The circular successor argument within that class gives
```math
     n<|W(y)-V(y)|_p\le (n+1)Lp/K
```
for two words with the same label whenever $K>2(n+1)L$. Thus the criterion (3) remains equivalent even when the witness must preserve prescribed data costing $\ln L=o(n)$, uniformly in how those data are chosen. The structural assumptions concern only the forward construction. Any one such witness also qualifies for the reverse implication of (1).

For example one may require the sums of the coefficients of $F=W-V$ on **each** residue class modulo a prescribed $b=o(n)$ to vanish. The at most $(1+\lceil n/b\rceil)^b$ possible histograms cost $o(n)$, and the resulting $F$ is divisible by $T^b-1$ over the integers. One can simultaneously require $(T-1)^m\mid F$ for any prescribed $m=o(\sqrt{n/\ln(2n)})$. Label a word by $\sum_i w_i\binom{i}{j}$ for $0\le j<m$. The $j$th integer lies between zero and $\binom{n}{j+1}$. The total logarithmic cost is $O(m^2\ln(2n))=o(n)$. Equal labels give equality of these Taylor coefficients. In particular the two subsets can have the same size, the same sum of positions and many further matching moments. The witness sum in the prime field must still lie in the stated integer interval.

## A typical starting endpoint sees the same exponent

Sample $a$ uniformly from the distinct endpoints and let $T_a$ be the least circle distance greater than $n$ from $a$ to another endpoint, with default $p$. For each fixed $s>0$, one may retain a density-one set of primes on which, uniformly in $y$, all but an $O_s(n^{-s})$ fraction of the endpoints satisfy
```math
  \ln K-O_s(\ln(2n))\le\ln(p/T_a)
       \le\ln K-\ln c_n+O_s(\ln(2n)).                                  \tag{4}
```
For the first inequality apply Markov's inequality to the forward distances to the $(n+1)$st successor, of mean $(n+1)p/K$, allowing a factor $n^s$. If that threshold exceeds $p/2$, the claimed logarithmic lower bound is trivial after adjusting the constant.

For the second inequality run the uniform representative collision test also on $A_0$, the native binary endpoints, of size $K_0$. This gives $K_0\le2K$ unless $2^j K n^{10}/X>1/2$, where the desired estimate is already trivial. Take $U=\lfloor X/(2^j K_0 n^{s+12})\rfloor$ separately for each factor. For $n<|u|\le U$ count ordered native pairs $(z,z')$ whose difference reduces to $u$ at some root of the factor. Their native difference cannot equal $u$. The sum of these incidences over dyadic primes is at most $O(n K_0^2 U)$ for this factor. Exclude primes with more than $K_0 n^{-s}$ incidences. When $U\ge1$ their count is $O(X/(2^j n^{11}))$, which is summable over the factors and lists with room to spare. For each modular endpoint with $T_a\le U$, choose one offending pair of representatives. Distinct starting endpoints produce distinct ordered native pairs, giving at most $K_0 n^{-s}\le 2K n^{-s}$ such endpoints. This proves (4), again absorbing trivial regimes and constant factors. The typical endpoint here is uniform on values, so a heavily represented value counts once.

## Sharp location and first hitting time at a fixed Salem number

Fix a Salem number $1<\beta<2$, set $h=\ln\beta$ and fix any integer $B_\beta\ge(1-\beta^{-1})^{-1}$. For a root $y$ of its minimal polynomial modulo $p$ and any width $m$, let $R_m$ be the least circle distance greater than $B_\beta$ in $S_m(y)-S_m(y)$, with the same default $p$. For each fixed $C_0>0$, one density-one set of primes, depending on $\beta,C_0$, has
```math
       \ln(p/R_m)=\min(mh,\ln p)+O_{\beta,C_0}(\ln\ln p),
                 \qquad 1\le m\le C_0\ln p,                              \tag{5}
```
simultaneously for all reducing roots and widths. In particular at $m=n$ the same estimate holds for the original cutoff $n$ in place of $B_\beta$. For Lehmer's number the first distance beyond $n$ is $p^{1-\log_2\beta+O_\beta(\ln\ln p/\ln p)}$, with leading exponent $0.765767\ldots$.

Here are the estimates for (5). In the native field a signed integer value has modulus strictly below $(1-\beta^{-1})^{-1}$, by evaluating at the contracting conjugate. The signed native set has cardinality at most $C_\beta(2m)^{d-2}\beta^m$ for $d=\deg\beta$. At the real expanding embedding its image has diameter $O_\beta(\beta^m)$; differences are bounded at the contracting embedding and by $2m$ at every neutral embedding. The nonzero integer norm therefore separates distinct real values by at least $c_\beta(2m)^{-(d-2)}$. The native binary support has size at least $\beta^m$: the one-dimensional binary attractor at contraction $1/\beta$ is an interval, and its distinct width-$m$ cylinders cover it with intervals of $\beta^{-m}$ times its length.

On a dyad $X\le p<2X$, screen nonzero norms $N(z-u)$ for each signed native value $z$ and integer $|u|\le X/(|D_{0,m}|(\ln X)^{8})$, just as above. Skip the tests at widths where this cutoff is below one. For $m\le C_0\ln(2X)$ the logarithm of each absolute norm is $O_{\beta,C_0}(\ln X)$, so the total of all screening exclusions over these widths is $O_{\beta,C_0}(X/(\ln X)^7)$ primes. Where the bound for $u$ is less than one the resulting lower bound on $R_m$ is trivial. It follows that $\ln(p/R_m)\le mh+O_{\beta,C_0}(\ln\ln p)$; also $R_m\ge1$.

In the other direction every width-$m$ binary comparison transfers exactly whenever $C_\beta(2m)^{d-2}\beta^m<p$, by the same norm bound. In that range $|S_m(y)|\ge\beta^m$, and the circular successor bound with cutoff $B_\beta$ gives $\ln(p/R_m)\ge mh-O_\beta(1)$. For later widths use monotonicity of $R_m$ and apply the same bound at a width with $mh=\ln p-O_\beta(\ln\ln p)$ still in the faithful range. At $m=n$ one may instead take the original cutoff $n$, paying $O(\ln n)$ in the successor bound. This proves (5).

For any fixed $0<\epsilon<1$, the first width admitting a signed value in $(B_\beta,p^{1-\epsilon}]$ in absolute least residue is consequently
```math
                    \frac{\epsilon\ln p}{\ln\beta}
                              +O_{\beta,\epsilon}(\ln\ln p).
```
Choose $C_0>\epsilon/h$ in (5). This is a first hitting time for one specified source, conditional only on being at a reducing prime in the retained density-one set. It also gives relative density one among its reducing primes, since all completely splitting primes are reducing primes and have positive density. The every-prime geometric description for the golden ratio gives a stronger constant-factor spacing in that quadratic example. [Golden reduction spacings](the-gaps-between-ordinary-binary-sums-at-every-golden-reduction.md)

## Sharp typical spacings even when the multiplier and field vary

On one density-one set, consider any sequence with $\operatorname{ord}_p(y)>p^{1/3}$ and $\ln K=o(\ln p)$. Put $E=-\ln c_n$. For every fixed $\eta>0$, all but a $K^{-\eta+o(1)}$ fraction of the distinct endpoints have
```math
                   \frac p{K^{1+\eta}}<T_a\le\frac p{K^{1-\eta}}.         \tag{6}
```
The upper tail statement is automatic if the right endpoint exceeds $p$. Further,
```math
           \ln(p/T)\le \ln B+o(\ln K),\qquad
           \ln(p/T_*)=(1+o(1))E,                                         \tag{7}
```
where $T_*$ is the first radius at which the mass of fair differences strictly outside $[-n,n]$ reaches $c_n$. The latter estimate also holds assuming only $E=o(\ln p)$ at the same order cutoff. The probability in (6) samples distinct endpoints uniformly; the second statistic in (7) samples two independent fair words. [Fair difference statistic and every-prime upper bound on its radius](how-much-fair-pair-mass-reaches-the-first-integer-gap.md)

The additional sieve can be applied to all monic irreducible unit polynomials $P$ of each degree $1\le d\le n$ and measure at most two. In each degree order these polynomials by nondecreasing Mahler measure, resolving ties in coefficient order. For the polynomial of rank $r$ use weight $w(P)=(r+1)^2$. Thus $\sum_P 1/w(P)\le n$ across all degrees. If $d\to\infty$ and $\ln M(P)\to0$, then $\ln w(P)=o(d)$. Indeed for every fixed $a\in(0,\ln2)$ the bound of Dubickas and Konyagin gives at most $\exp((a+o_a(1))d)$ integer polynomials of degree $d$ and measure at most $e^a$ with positive leading and nonzero constant coefficient. Apply it eventually for that $a$ and then let $a$ decrease. [Dubickas and Konyagin, Theorem (i)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

On the previous density-one prime set, for $E=o(\ln p)$ a marked factor from the fair collision list with $d\le\lceil E/\ln2\rceil$ has $\ln M(P)\to0$. Briefly, applying the uniform collision comparison to the fair-word law gives native collision probability $\ge c_n-2^j n^{10}/X=(1-o(1))c_n$. The native collision entropy per site is bounded below by a positive increasing function of $\ln M(P)$ vanishing only at zero. The order cutoff excludes cyclotomic factors of degree $\le n$, so the degrees tend to infinity by finiteness at bounded degree and bounded measure. Also $E\gg n(\ln\ln n/\ln n)^3$, in particular $\ln n=o(E)$. These are ordinary-width estimates. Hence the selected label has $w(P)n^C=\exp(o(E))$ for every fixed $C$. If $\ln K=o(\ln p)$, the earlier uniform representative comparisons give $K_0\le2K$ and $B_0\le2B$. [Native entropy and fair collision transfer](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#transferring-collision-probabilities-for-all-factors-of-a-short-return) · [Every-prime lower estimate](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

For (7), repeat the signed-value screening with cutoff $X/(w(P)B_0 n^{10})$ in place of $U_P$. The prime count per factor is $O(X/(w(P)n^9))$. The weight sum now makes the total negligible. This gives the first inequality in (7).

Here is the weighted form of the same count. For a dyadic radius $U\le 4X$ let $Z_P(p,U)$ be the expected number of integers $u$ with $n<|u|\le U$ for which $p$ divides $N(z-z'-u)$. Take either two uniform native binary endpoints or the endpoints of two independent fair words. Regardless of the distribution, every such norm is nonzero and has $O(n)$ dyadic prime divisors, so $\sum_p Z_P(p,U)=O(nU)$. Markov's inequality, summed over the $O(n)$ dyadic radii, the two laws and the label weights, leaves a single density-one set on which
```math
             Z_P(p,U)\le C w(P)n^{8} U/p
```
for all the tested quantities. Enlarging to the next dyadic radius covers every intermediate $U\le p/2$. This majorizes the actual probability of an annular difference at every reducing root of $P$.

For the uniform native law each ordered prime pair has at least one representative among its $K_0^2$ equiprobable pairs. Therefore the fraction of the $K$ prime endpoints with $T_a\le U$ is at most $C(K_0^2/K)w(P)n^8 U/p=K^{1+o(1)}U/p$. Taking $U=p/K^{1+\eta}$ proves the lower tail of (6). For the upper tail use the mean $(n+1)$st-successor distance and Markov's inequality as in (4). For any fixed $0<\eta<1$ the threshold is eventually below $p/2$ and the resulting bound is $(n+1)K^{-\eta}$. For $\eta\ge1$ the upper tail is empty since $T_a\le p$. The lower-tail estimate above still applies, with an empty event when its threshold is below one.

For fair words the same weighted estimate bounds the entire annular mass by $\exp(o(E))U/p$. At $T_*<p$ that mass is at least $c_n=e^{-E}$, giving $\ln(p/T_*)\le E+o(E)$; the sentinel value also obeys the inequality. The every-prime upper bound $T_*\le 8(n+1)p c_n$ gives the other direction of (7).

As a finite check, at $p=10009$, $y=7076$ has order $556$ and width $13$. There are $1882$ ordinary endpoints, and $y^2+y^7+y^8+y^{12}=14\pmod p$ attains the smallest permitted distance. Exhaustive enumeration verified the deterministic bound in (1) in 4384 prime–multiplier cases for $7\le p<220$, including 88 empty test sets. All 112 cases with $T>2n$ and $p>4n$ satisfied the stated cluster decomposition. For the minimum number of sites at typical multipliers and the size of a common testing list, see the [weight threshold and list bound](how-many-powers-the-first-integer-gap-costs-at-a-typical-multiplier.md).
