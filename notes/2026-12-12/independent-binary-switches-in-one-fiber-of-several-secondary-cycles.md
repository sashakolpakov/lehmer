# Independent binary switches in one fiber of several secondary cycles

Let $\alpha$ be a nontorsion algebraic unit with $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$ and $H=\log M(\alpha)$. At the primary multiplier $x\in\mathbb F_p^\times$ suppose the width-$`n`$ ordinary binary words have exactly their native equality partition at $\alpha$. Choose any list of secondary multipliers $y_t\in\mathbb F_{q_t}^\times$ and put $Q=\prod_t q_t$. Each word is evaluated at every multiplier by using the same bits.

For fixed $0<a<1$, suppose $H\to0$, $d\log n=o(nH)$, and $\log Q\le anH$. Then a single fiber of the entire tuple of secondary labels contains $2^r$ words of weight exactly $\lfloor n/2\rfloor$ with different primary labels, where $r\asymp_a1/H$. They are obtained from one word by independently switching between two equal-weight patterns on $r$ disjoint translates of the same mask. Their native increments are independent over $\mathbb Q$. The secondary multipliers can be arbitrary and may come from different polynomials.

## Packing the switches

For $s>0$ put $b_s=\sqrt{1-e^{-2s}}$ and $`I(s)=b_s\mathop{\mathrm{arctanh}}(b_s)-s`$. A fair $j$-digit word at a unit of log measure $s$ has maximum atom at most $\exp(-j I(s))$, and $I(s)/s\to1$ as $s\downarrow0$. Choose $v>0$ with $I(v)/v>a$ and take $r=\lfloor v/H\rfloor$. There is a stride $k=re$ with $e=[K:\mathbb Q(\alpha^k)]$. Starting from $k_0=r$, iterate $k_{i+1}=r[K:\mathbb Q(\alpha^{k_i})]$. Every iterate divides its successor by induction and the tower law, and all are bounded by $rd$. Thus the iteration stabilizes. The absolute-height identity gives $\log M(\alpha^k)=rH$. [Maximum-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Relative bases on power rows](how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions)

Take $j=2\lfloor n/(2k)\rfloor$ and
```math
 A=\{k l+h:0\le l\lt j,\ 0\le h\lt e\}.
```
The translates $A+ie$ for $0\le i<r$ partition the first $jk$ sites. The native fair word on $A$ has maximum atom at most $\exp(-ej I(rH))$. Its $e$ independent rows are words in $\alpha^k$, with their $e$ values uniquely determined by the total since $1,\ldots,\alpha^{e-1}$ are independent over $\mathbb Q(\alpha^k)$. The probability that the strip word has weight $ej/2$ is at least $1/(ej+1)$, by the maximality of the central binomial coefficient. The number of different native values at this exact weight is consequently at least
```math
              \frac{\exp(ej I(rH))}{ej+1}>Q
```
for all sufficiently large $n$. Indeed $ej=n/r+O(e)$ with $e\le d$, so the log of the left side divided by $nH$ tends to $I(v)/v>a$.

Pick one representative per native value in that layer. Two representatives have identical secondary tuples by pigeonhole. Write $F$ for their signed difference and $z=F(\alpha)\ne0$. On each translated strip either orientation has the same secondary readings and central weight. On the final $n-jk$ sites fix any word of weight $\lfloor(n-jk)/2\rfloor$. The resulting $2^r$ complete words all belong to the stated layer and secondary fiber.

The number of switches can still diverge when the secondary capacity approaches the full scale. Suppose $\log Q\le(1-\delta)nH$ where $\delta\downarrow0$, $H\log(1/\delta)\to0$ and $d+\log n=o(\delta nH)$. Then
```math
                    r\gg \frac{1}{H\log(1/\delta)} .
```
Indeed the sharpened native maximum-atom rate is at least $s(1-Ce^{-c/s})$ at every sufficiently small measure $s$. The finite-width bound follows from subadditivity of negative log maximum atom under concatenation. Take $r=\lfloor c_0/(H\log(1/\delta))\rfloor$, with $c_0<c/2$. The loss $Ce^{-c/(rH)}$ is at most $\delta/4$ eventually. The log of the central-layer lower bound is at least $`nH(1-\delta/4)-2d\,rH-\log(n+1)`$, which exceeds $\log Q$ under the hypotheses. The remaining strip and independence arguments apply verbatim. [Degree-independent min-entropy estimate](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

## Independence for every possible power index

For any $m\ge1$ let $K_m=\mathbb Q(\alpha^m)$, $f=[K:K_m]$ and $u=N_{K/K_m}(\alpha)$. Then $u^m=(\alpha^m)^f$. Hence $u$ is a nontorsion algebraic unit, its absolute logarithmic height is $fH/d$, and $\log M(u)=[\mathbb Q(u):\mathbb Q]fH/d\le H$. For any fixed $A>0$, Dobrowolski's lower bound implies that every nontorsion unit of log measure at most $H$ has degree exceeding $H^{-A}$ for all sufficiently small $H$. In fact if its degree $D\to\infty$ were at most $H^{-A}$, the lower bound $c(\log\log D/\log D)^3$ would eventually exceed $H$. Bounded degrees are excluded by finiteness of bounded-height units in bounded degree. Applying this to $u$ shows $[K_m:\mathbb Q]>H^{-A}$ uniformly in $m$. [Voutier's explicit form of the degree bound](https://doi.org/10.4064/aa-74-1-81-95)

In particular $[\mathbb Q(\alpha^e):\mathbb Q]\ge r$. The increments $z,\alpha^e z,\ldots,\alpha^{(r-1)e}z$ are independent over $\mathbb Q$. This proves distinctness of the $2^r$ native words, and width-$`n`$ primary faithfulness gives distinctness at $x$. All $3^r$ native signed combinations are distinct as well. If $x$ is a reduction of $\alpha$ and $p>(2n)^d\exp((n-1)H)$, they remain distinct at $x$. The difference of two such combinations has coefficients of absolute value at most two on the disjoint strips, so any nonzero evaluation has nonzero norm smaller than $p$.

## A stronger packing constant at a positive real conjugate

Suppose $\alpha$ is a Salem number and $\log Q/(nH)\to a\in(0,1)$ under the same hypotheses. Then the lower bound can be increased to $r\sim (\log2)/(aH)$. Let $j$ be the smallest even integer with $\binom j{j/2}>Q$ and put $r=\lfloor n/j\rfloor$. The central binomial estimates give $j=(\log Q)/\log2+O(\log(2+\log Q))$, so $rH\to(\log2)/a>\log2$. Each of the $r$ interlaced strips of width $j$ is therefore a binary word in $\alpha^r>2$. All its bit patterns have distinct sums by domination at the largest differing bit. Pigeonhole on the central layer and translate one switch to each strip as before. Independence holds since $r\le d$ eventually. Under this cardinality argument each strip providing more than $Q$ distinct binary readings must contain more than $(\log Q)/\log2$ positions, so the number of disjoint strips is asymptotically optimal for this particular sufficient condition.

For a finite example let $x=4355\bmod65537$ and $y=16\bmod67$. Both annihilate Lehmer's degree-ten polynomial $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At stride five take the two four-of-eight sets of row exponents $`\{0,2,4,7\}`$ and $`\{0,1,2,5\}`$. Their readings at $x^5$ are $55738$ and $62187$, while both readings at $y^5$ are $31$. Translating to the other four strips gives the secondary fiber over $7$, containing $32$ distinct primary endpoints in the weight-$`20`$ layer; the $243$ signed combinations of the five increments are also different modulo $65537$, as direct modular evaluation verifies.

If the secondary markings are reductions of $\alpha$ at distinct rational primes, the product of these primes must divide $|N_{K/\mathbb Q}(F(\alpha))|$ for every native-nonzero common switch $F$. This bounds their joint capacity by $n^d\exp((n-1)H)$ and explains the scale occupied by the construction. The resulting cube has dimension of order $1/H$; proving a uniformly positive binary exponent at the primary cycle remains open.
