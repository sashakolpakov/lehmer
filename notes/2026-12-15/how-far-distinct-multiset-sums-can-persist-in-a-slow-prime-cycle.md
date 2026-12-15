# How far distinct multiset sums can persist in a slow prime cycle

For a prime $p$ write $n=\lceil\log_2 p\rceil$. For $x\in\mathbb F_p^\times$ of order at least $n$, let $Y_n(x)$ count the distinct sums of subsets of its first $n$ powers, and put $g=\log Y_n(x)/n$. At each arity $j\ge2$ set

~~~math
 T_j=\left\lfloor\frac j{32}(p/g)^{1/(2j)}\right\rfloor,\qquad
 U_j=\left\lfloor\frac j{32}(p/g)^{1/(2j+1)}\right\rfloor.
~~~

Consider the following two tests.

* Sums of $j$ elements of the list $1,x,\ldots,x^{T_j-1}$ determine the multiset of their indices, with repetitions allowed.
* Products of $j$ elements $1-x^i$ with $0<|i|\le U_j$ are equal only when the corresponding Laurent products in an indeterminate are identical. With positive exponents this gives unique multiset products at every arity. With both signs it gives the same uniqueness at arities two and three.

**If the uniform exponential bound fails, then for every sufficiently small prescribed $\delta>0$ and every finite $m\ge2$, a positive proportion of primes in every sufficiently large dyadic interval have a multiplier passing both tests for all $2\le j\le m$ and satisfying**

~~~math
       \delta/2\le g\le4\delta,\qquad
       \mathop{\rm ord}_p(x)>\tfrac14\sqrt{p/g}.
~~~

One can specify $m$ as any finite function of $\delta$ before choosing primes. The constants $1/32$ and $1/4$ and the range of permitted $\delta$ are independent of this choice. The density and the onset in prime size depend on it. In particular any uniform positive rate proved on this restricted set on density-one primes gives the unrestricted bound, by testing stages with $\delta\downarrow0$.

There is a complementary unconditional exponential estimate **at the original binary width**. If the additive test holds just at $j=\lfloor n/20\rfloor$, then

~~~math
      Y_n(x)\ge\binom{n}{\lfloor n/20\rfloor}
         =\exp\big((0.198515\ldots+o(1))n\big).
~~~

Here and below this assertion is for sufficiently large $n$. Indeed $g\le\log2$, $p>2^{n-1}$, and the defining expression for $T_j/n$ has lower limit at least $2^{10}/640>1$. Thus this window contains the original sites. Choosing exactly $j$ of them proves the bound by Stirling's formula. Equality tests at arbitrary fixed arities and tests at arities proportional to the actual bit length have different quantifiers.

## The source can be chosen after its target rate and arity

Assume failure and fix $\delta,m$. There are normalized power-stable units of arbitrarily small positive log Mahler measure. Choose an input of log measure $H_0$ small enough and raise it to a prime between $\delta/H_0$ and $2\delta/H_0$. This prime may be taken larger than the fixed sparse-relation threshold for $k=B=2^{m+1}$. The resulting unit $\beta$ has the same degree, log measure $H\in[\delta,2\delta]$, and no nonzero Laurent relation of that complexity at any span. Fix $\beta$ before taking a dyadic interval $X<p\le2X$. At all sufficiently large scalar reductions the binary endpoint partition agrees with the native one, by the bound $n^d e^{(n-1)H}<p$ on nonzero norms of signed words, where $d=\deg\beta$. The native atom bound and the embedding-box upper bound give $H/2\le g\le2H$ for small $H$ and large $X$. [Prescribed log-measure band with any finite sparse-relation test](a-prime-power-test-for-sparse-relations-in-the-determinant-degree-series.md#a-composite-exponent-with-a-smaller-cost) · [Native endpoint and prime norm bounds](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#selecting-the-source-before-the-prime)

Give each scalar prime–root pair weight $\log p$ as before. All pairs together have weight $(1+o_\beta(1))X$. A nonzero polynomial at this source of span $u$ and coefficient cost $b$ accounts for bad pairs of total weight at most $d\log b+uH$. Put $W_j=(j/32)(4X/H)^{1/(2j)}$ and $V_j=(j/32)(4X/H)^{1/(2j+1)}$. These dominate $T_j,U_j$ respectively. Each difference of formally distinct readings in the tests is nonzero at $\beta$ by the sparse exclusion.

## Counting unordered tuples keeps the total loss bounded at all arities

For an additive collision subtract the smallest index on either side so that at least one side contains zero. With $w=\lceil W_j\rceil$, there are at most

~~~math
          2\binom{w+j-1}{j-1}\binom{w+j}{j}
           =(2+o_j(1))\frac{w^{2j-1}}{(j-1)!j!}
~~~

possible pairs of multisets. The cost is at most $2j$ and span at most $w$. For each fixed stage, after division by $X$ and taking the upper limit as $X\to\infty$, the total excluded weight from all additive arities is at most

~~~math
        8\sum_{j=2}^m\frac{(j/32)^{2j}}{(j-1)!j!}
               \le 8\sum_{j=2}^\infty j(e/32)^{2j}.
~~~

For the signed products the number of ordered pairs of unordered multisets is at most $\binom{2v+j-1}{j}^2$ for $v=\lceil V_j\rceil$. The span after subtraction is at most $2jv$, and the coefficient cost at most $2^{j+1}$. Count only formally different products. The resulting excluded fraction has upper limit at most

~~~math
         8\sum_{j=2}^m j\,4^j\frac{(j/32)^{2j+1}}{(j!)^2}
             \le \frac14\sum_{j=2}^\infty j^2(e/16)^{2j}.
~~~

In both bounds the terms containing $d$ are $o_{\beta,m}(1)$ because the exponent in the count is strictly smaller than the exponent in the denominator defining its window. All limits were taken at fixed $m$. The convergent bounding series are independent of $m$. Their sum is less than $1/16$, for example by $e<3$ and the differentiated geometric series. The multiplicative formal identities are characterized by the absolute exponents, the sum of magnitudes of the negative ones, and the parity of their count. [Proof of the formal identities](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#which-signed-product-identities-survive)

Finally sieve $T^b-1$ in the indeterminate $T$ at all $b\le\lceil\sqrt{4X/H}/4\rceil$. The leading norm cost divided by the dyad size is at most $1/8+o_\beta(1)$, summing $bH$ over these indices. This enforces the order bound and keeps the translated powers nonzero (at every fixed $m$ for all large primes). The combined tests therefore leave more than half the total weight eventually. Each prime supplies at most $d$ roots and the prime number theorem gives the asserted positive proportion.

## Where a slow input must first lose uniqueness

Let $j_0$ be the least failing additive arity in the preceding windows, or infinity if none fails. On any sequence of eligible inputs with $g\to0$ it is finite eventually and satisfies

~~~math
         j_0\le (1+o(1))\frac{ng}{\log(1/g)} .
~~~

Here the uniform, degree-dependent lower bound on the binary rate ensures $ng/\log(1/g)\to\infty$. For instance the all-prime dissociation bound gives $g\gg(\log\log n/\log n)^3$ for the logarithmic width. Fix $\epsilon>0$ and put $j=\lceil (1+\epsilon)ng/\log(1/g)\rceil$. Then $j/n\to0$ and $T_j/n\to\infty$, since for $a=j/n$ the term $a\exp((\log2-o(1))/(2a))/32$ diverges. The first $n$ powers have $\binom nj\ge(n/j)^j>e^{ng}=Y_n(x)$ different $j$-subsets for sufficiently small $g$. Two have the same endpoint, so $j_0\le j$. Send $\epsilon$ to zero. [All-prime dissociation estimate, equation (4)](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

Thus both ends of the arity range are controlled. A putative failure can survive every arity prescribed as a function of the target rate. At each individual slow multiplier a collision must nevertheless occur by the stated fraction of the actual bit length. A uniform exponential lower bound between these conclusions remains open.

## A single numerical band in the original finite group suffices

Here is a sufficient theorem involving only positive integers and residues. Fix $E=10^{100}$. Put $v=\lfloor\sqrt n\rfloor$, $Q=2^v$, and let $S_a$ be the ordinary subset sums of the first $a$ powers of $x$. Write $Z=|Q S_{n+v}|$ for the size of the $Q$-fold sumset. Thus $Z$ counts the reachable residues with digits $0,1,\ldots,Q$ on $n+v$ sites.

**It suffices to prove that there exists a fixed integer $m\ge2$ with the following property on a density-one set of sufficiently large primes.** Whenever $\mathop{\rm ord}_p(x)>\sqrt{8p}$ and

~~~math
       2^{(E-1)n}< |S_n|^{100E}\le Z^{100E}<2^{(E+1)n},
                                                                    \tag{1}
~~~

at least one $j$ with $2\le j\le m$ gives two different $j$-multisets of the first $\lfloor (j/32)(128p)^{1/(2j)}\rfloor$ powers with the same sum. Floors here can also be calculated by taking integer powers and comparing integers. The multiplicative tests above may be added as hypotheses. Even just ruling out (1) at these orders would suffice. No prime-size cutoff or upper bound on $m$ proving this finite-field statement is currently known.

In this version the prescribed support size is about $2^{n/100}$, and even adding together $2^{\lfloor\sqrt n\rfloor}$ expanded blocks preserves that exponent to the displayed precision. For the additive-only statement an effective exponent $t_m$ passing the sparse test at $k=2m,B=m$ gives an explicit consequence: if the proposed finite-field theorem holds for that $m$, then **every nontorsion algebraic unit has log measure at least $10^{-107}/t_m$**.

To prove the implication, normalize any input with smaller positive log measure $H_0$ by multiplying within its torsion-quotient classes, preserving log measure. Put $`H_*=(\log2)/100`$. Choose the multiple $`t=t_m\lceil H_* /(t_m H_0)\rceil`$. The unit $\beta=\alpha^t$ passes the sparse tests because divisibility of a sparse word at any further power would give the same number and size of terms at $\alpha^{t_m}$. Its degree $d$ stays fixed, and $H=\log M(\beta)$ satisfies $`H_*\le H<H_*+10^{-107}`$. For the stronger hypotheses including products use $k=B=2^{m+1}$ instead. [Normalization preserving measure](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Computable exponent and preservation of degree](a-prime-power-test-for-sparse-relations-in-the-determinant-degree-series.md#a-composite-exponent-with-a-smaller-cost)

For every native width $a$ the number $K_a$ of binary endpoints satisfies, at $r=50$,

~~~math
       \frac{\log K_a}{a}\ge H-\frac1r
          \log\frac{\Theta((r/2)e^{-2rH})}{\Theta(r/2)},
       \qquad \Theta(w)=\sum_{l\in\mathbb Z} e^{-2\pi^2 w l^2}.
~~~

Indeed at a width divisible by $r$, split into the $r$ residue classes of sites and apply Hölder to their Fourier transforms in the collision integral. Each $2r$-th moment is the fair collision probability of $r$ copies of the shorter word at the power $\beta^r$, whose log measure is $rH$. The native Gaussian comparison gives the displayed theta quotient, and the reciprocal collision probability bounds the support from below. For a general width use $K_{ra}\le K_a^r$. [Gaussian comparison, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Hölder step and extension to every width](a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate)

Here $e^{-100H}>49/100$, so $\pi^2 r e^{-2rH}>104\log10$ using $\pi^2>9.8$ and $\log10<2.304$. The numerator theta series is at most $1+2z/(1-z)$ with $z=e^{-\pi^2 r e^{-2rH}}<10^{-104}$, and the denominator is at least one. The rate lost in the displayed bound is less than $10^{-105}$. At every sufficiently large reducing prime, $|S_n|=K_n$ as above. For $Z$ the usual native embedding box gives $Z\le (6Q(n+v))^d e^{(n+v)H}$, since its digits have magnitude at most $Q$. Thus $n^{-1}\log Z\le H+o_\beta(1)$ and $n^{-1}\log|S_n|\ge H-10^{-105}$. This proves (1) with room to spare. More generally $Q$ and the number of extra sites $v$ can be prescribed in advance with $\log Q+v=o(n)$.

Since $g$ is in this band it is below $1/128$, and the additive windows and order in the sieve above include those of the proposed theorem. The proof of the sieve applies directly to this single $\beta$, whose $H$ is fixed below $\log2$ and whose orders and additive equalities cost less than half the available weight. It yields a positive proportion of primes satisfying (1) with all the tested sums distinct. This contradicts the density-one assertion, proving the claimed quantitative implication. For comparison a collision in (1) is already guaranteed at $j=\lfloor n/1162\rfloor$ for all sufficiently large $n$. Its $128p$ window contains the original $n$ sites, and the binary entropy of $1/1162$ in bits exceeds $0.0100038$. Thus the $j$-subsets alone outnumber $|S_n|$ by Stirling's formula. Replacing that growing arity by a fixed one in this single numerical band is the outstanding combinatorial step.

## Additional integer counts in the same band

The proposed theorem may also require that, for $A=Q S_n$, the real number $\log_2(|A+A|/|A|)$ lie within $Q^{-1/2}$ of a positive integer. At the constructed witnesses the nearest integer is exactly $d$. To see this let $V_n$ be the volume of the centered power zonotope in the integral power basis, using intervals of length one. The rounding bound at this fixed source is

~~~math
        (Q-C-1)^d V_n\le |Q S_n|\le(Q+1)^d V_n,
             \qquad C=2\lceil\|P\|_1/2\rceil ,
~~~

for $n\ge d$ and $Q>C+1$, where $P$ is the minimal polynomial of $\beta$. Indeed an integral point in the zonotope whose coefficient intervals have a margin $C/2$ has an integral coefficient preimage from the first $d$ powers. Subtract it from a real preimage and round its coordinates in the kernel basis of shifted copies of $P$. This moves each digit by at most $`\|P\|_1/2`$. For lattice counting the fundamental cube lies in one centered zonotope by the first $d$ columns. Adding or removing this cube gives the two volume bounds, including for a translate. Reduction preserves the counts at $Q$ and $2Q$ by the nonzero norm bound $(2Qn)^d e^{(n-1)H}<p$ eventually. Comparing the bounds at both caps gives $|A+A|/|A|=2^d(1+O_\beta(1/Q))$, proving the claim. The admissible integer $d$ can vary between sources. [Digit rounding and degree from two counts](how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#recovering-the-degree-at-a-prime)

There is a fixed return probability at this numerical target as well. Let $`B=Q(S_n-S_n)\setminus\{0\}`$ and consider the fraction of $b\in B$ for which $x^{100}b\in B$. For every prescribed $\epsilon>0$ one may add the hypothesis that this fraction is within $\epsilon$ of $1/2$. At the constructed sources it tends to $e^{-100H}$ as the reducing primes tend to infinity. This follows from the fixed-unit intersection formula at 100 multiplication steps, valid in every signature. Its proof uses the source before taking the prime to infinity and works at the ceiling bit length as well, since the same norm comparison applies. Choose the initial log measure below $\min(10^{-107},\epsilon/200)/t_m$ so that $H$ is close enough to $`H_*`$. The return and the dimension tests then hold at all sufficiently large reducing primes of the selected source, before the sparse collisions are sieved. [Intersection counts for the thickened difference set](../2026-12-12/mahler-measure-from-one-step-on-the-thickened-binary-subset-sums.md)
