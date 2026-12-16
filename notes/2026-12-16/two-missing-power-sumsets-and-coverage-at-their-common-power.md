# Two missing power sumsets and coverage at their common power

At an odd prime $p$, put $n=\lceil\log_2 p\rceil$ and $L=\lceil e^{\sqrt n}\rceil$. Let $S_n(z)$ consist of the ordinary subset sums of $1,z,\dots,z^{n-1}$, including zero. Its $L$-fold additive sumset allows digits $0,\ldots,L$ at every position. For $x\in\mathbb F_p^\times$ write $A_j=L S_n(x^j)$. Fix distinct prime numbers $a,b$, and put $J=\max(a,b)$.

For each fixed pair one may also use $L=n^4$ or the smaller $L=\lceil n(\ln(2n))^2\rceil$ throughout. For each of the three choices the following assertions are equivalent.

* Every nontorsion algebraic unit has Mahler measure at least $2^{1/J}$.
* At every sufficiently large prime and every $x$ of multiplicative order at least $n$,
~~~math
           A_a\ne\mathbb F_p,\quad A_b\ne\mathbb F_p
                   \quad\Longrightarrow\quad A_{ab}\ne\mathbb F_p .    \tag{1}
~~~
* Relation (1) holds for all such $x$ at all sufficiently large primes in a set of relative density one.

A single violation at a prime meeting the explicit conditions below produces a unit of measure strictly below $2^{1/J}$. Conversely, if there is such a unit, a positive proportion of primes in every sufficiently large binary dyadic interval have a violation at the specified pair. The tests use neither a count at $x$ nor a coprimality assumption involving $p-1$.

In particular, it suffices for a positive gap to prove (1) for $a=2$ and **any one fixed odd prime** $b$. The pair $(2,3)$ has violations from the degree-ten Salem number $\tau=1.176280818\ldots$, since $3\ln\tau<\ln2<6\ln\tau$. The pair $(2,5)$ tests the lower bound $2^{1/5}=1.14869835\ldots$. Relation (1) at that pair remains open.

## Explicit conditions for a violation to certify a smaller unit

Write $Q=\ln p$, $w=\ln(L/(4n))$, $R=Q/w$ and $V=\ln(1+2nL)$. The following inequalities suffice:
~~~math
 \begin{gathered}
 w>2\ln2,\qquad  V/2\le w-2\ln2,\qquad
       (R^2+(a+b)R)\ln2<Q,\\
 \min\bigl(\varphi(\operatorname{ord}_p(x^a)),
            \varphi(\operatorname{ord}_p(x^b))\bigr)>R .                \tag{2}
 \end{gathered}
~~~
At $L=\lceil e^{\sqrt n}\rceil$ they hold for every sufficiently large $p$ uniformly for distinct primes $a,b\le n^{1/3}$ and $\operatorname{ord}_p(x)>n^2$. Indeed $Q/n\to\ln2$, $w/\sqrt n\to1$ and $V/\sqrt n\to1$. The left side of the third inequality divided by $n$ tends to $(\ln2)^3<\ln2$. For the last inequality use $\operatorname{ord}_p(x^a)\ge\operatorname{ord}_p(x)/a$ and $\varphi(r)\ge\sqrt{r/2}$. The latter follows by factoring $\varphi(r)^2/r$ at prime powers.

Use the following consequence of the prefix lattice argument. If $L S_n(y)$ misses a residue and $w>2\ln2$, there is an irreducible primitive polynomial marked by $y$ modulo $p$. With degree $d$, log Mahler measure $H$, and an integer $k$ one has
~~~math
 d\le k\le R,\qquad (n-2k)H+wk<Q,\qquad H<Q/n<\ln2.                    \tag{3}
~~~
For the covering step at a prefix of width $m$, if its entire congruence lattice has slopes at most $w$, each residue has an integral representative with sum of absolute digits at most $(2\sqrt e/\pi)e^w m<L/2$. Translating the signed cube gives full coverage. Otherwise at the last two consecutive prefixes of equal positive complementary rank $k$, the common polynomial spans the low subspace by its shifts. Its low determinant is at least $M^{n-2k}$ and its high determinant exceeds $e^{wk}$. Their product is $p$. Taking a marked irreducible factor gives (3). Both endpoint coefficients have absolute value one since $y\ne0$ and $M<2$. A cyclotomic factor would have degree at least $\varphi(\operatorname{ord}_p y)$. Thus under (2) both factors give nontorsion algebraic units. [Prefix, covering and determinant proof](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Apply (3) at $x^a$ and $x^b$ and denote the respective monic polynomials by $P_1,P_2$ with degrees $d_i$ and log measures $H_i$. Raising the roots of $P_1$ to the $b$th power and those of $P_2$ to the $a$th power gives two monic integral polynomials with common root $x^{ab}$ modulo $p$. If their resultant were nonzero, its log absolute value would be at most
~~~math
                  d_1d_2\ln2+b d_2H_1+a d_1H_2<Q .
~~~
This follows by bounding each root difference by twice the product of the two absolute values truncated below at one. Since $p$ divides the resultant, it vanishes. Choose conjugates $\beta,\gamma$ with $P_1(\beta)=P_2(\gamma)=0$ and $\delta=\beta^b=\gamma^a$. Let $E=\mathbb Q(\delta)$, $e=[\mathbb Q(\beta):E]\le b$ and $f=[\mathbb Q(\gamma):E]\le a$. Then $e\ln M(\delta)=bH_1$ and $f\ln M(\delta)=aH_2$. The minimal polynomial of $\delta$ vanishes at $x^{ab}$ modulo $p$, since the powered polynomial from $P_1$ is its $e$th power.

If $e=b$ then $\ln M(\delta)=H_1$ and $[E:\mathbb Q]=d_1/b$. The number of native sums with cap $L$ at a fixed unit of degree $D$ and log measure $h$ is at most $(1+2nL)^D e^{(n-1)h}$. This follows by scaling its conjugate coordinates and packing separated points using their nonzero integral norm. Reduction can only decrease the count. Consequently (2) and (3) bound the log count at $x^{ab}$ by
~~~math
       (n-1)H_1+(d_1/b)V
       \le nH_1+(w-2\ln2)d_1<Q .
~~~
Coverage excludes this case. Using the other factor in the same estimate gives $f<a$. [Norm packing for digit sums](which-finite-list-governs-a-digit-sumset-at-exponential-alphabet-size.md#reading-the-phase-of-a-fixed-source)

Both indices are now coprime to their respective primes. The unit $B=N_{\mathbb Q(\beta)/E}\beta$ satisfies $B^b=\delta^e$. Choose integers $r,s$ with $re+sb=1$. Then $u=B^r\delta^s\in E$ has $u^b=\delta$. Likewise $v\in E$ has $v^a=\delta$. Choose integers $c,d$ with $ac+bd=1$. The unit $\theta=u^c v^d$ satisfies $\theta^{ab}=\delta$, so $E=\mathbb Q(\theta)$. Its measure is
~~~math
           \ln M(\theta)=\frac{\ln M(\delta)}{ab}
                  =\frac{H_1}{ae}=\frac{H_2}{bf}
                  <\frac{\ln2}{J}.                                      \tag{4}
~~~
It is nontorsion because $\delta$ is nontorsion. All the inequalities through (4) concern the single prime tested in (2).

## Producing the three observations from a smaller unit

Start with any nontorsion unit of log measure below $\ln2/J$. Replace it by its relative norm to a field generated by a positive power of least possible degree. This preserves infinite order and can only decrease the measure, by multiplying conjugates over each embedding of the smaller field. The norm generates that field even after any positive power. Indeed if the power defining the minimum is $j$ and the relative degree is $e$, the $j$th power of the norm is the original unit raised to $je$. Its further powers still generate the field of least degree, so every power of the norm does as well.

Put $c_0=\ln2/(ab)$ and let $H_0$ be the resulting positive log measure. Choose the first power of this unit whose log measure is at least $c_0$. Writing $\alpha$ for this power and $H=\ln M(\alpha)$, the choice gives
~~~math
                   c_0\le H<\ln2/J.
~~~
If $H_0<c_0$, the new measure on the logarithmic scale is below $2c_0\le\ln2/J$. Otherwise the first power is the original source. All powers of $\alpha$ have the same degree, so $\ln M(\alpha^i)=iH$ for every $i\ge1$.

At every sufficiently large prime with scalar reduction $x$ of $\alpha$, the native packing bound gives $\ln |A_i|\le(n-1)iH+O_\alpha(\sqrt n+\ln n)<Q$ for $i=a,b$. At $x^{ab}$ a failure of coverage would supply by (3) a monic factor of degree at most $R=O(\sqrt n)$ and measure below two. Its resultant with the fixed minimal polynomial of $\alpha^{ab}$ would be divisible by $p$ and would have log absolute value $O_{\alpha,a,b}(\sqrt n)$ if nonzero. Thus the two irreducibles would coincide, contradicting $abH\ge\ln2$. This proves coverage. The degree-ten example above is stable under every positive power because the conjugate of largest absolute value is unique. A field degree drop would give it a second conjugate of the same modulus.

Completely split primes in the normal closure of $\mathbb Q(\alpha)$ have positive density. In each large dyadic interval, removing prime divisors of the nonzero norms $N(\alpha^j-1)$ through $j=O(n^2)$ costs polynomially many primes in $n$. At the remaining split primes every scalar root has order above $n^2$, and these roots satisfy the stated order condition and the required proportion follows from Chebotarev. [Dyadic splitting and the order sieve](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

## An unconditional range of prime indices

For every fixed $\epsilon>0$, at $L=\lceil e^{\sqrt n}\rceil$ relation (1) holds at every sufficiently large prime for $\operatorname{ord}_p(x)>n^2$ and all distinct primes $a,b\le n^{1/3}$ with
~~~math
                J\ge\left(\frac{\ln2}{18}+\epsilon\right)
                   \left(\frac{\ln n}{\ln\ln n}\right)^3 .              \tag{5}
~~~
Indeed a violating unit from (4) has degree $[E:\mathbb Q]\le R=(\ln2+o(1))\sqrt n$. Louboutin's asymptotic bound for its log measure is $(9/4-o(1))(\ln\ln D/\ln D)^3$ in growing degree $D$. The ratio eventually decreases with $D$, while bounded degrees have a positive minimum. Substituting the upper bound for the degree gives $\ln M(\theta)\ge(18-o(1))(\ln\ln n/\ln n)^3$, contradicting (4) in (5). [Degree bound and its normalization](../../research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md) · [Louboutin's estimate as recorded by Waldschmidt](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=109)

There is freedom to make this range approach the fixed-index question more slowly. Take $f(n)\to\infty$ with $f(n)=o(\sqrt n)$, set $L=\lceil e^{n/f(n)}\rceil$ and retain all three tests at this common cap. Conditions (2) hold uniformly for $a,b\le n^{1/3}$, and more generally for $a,b=o(n/f(n))$ at the indicated orders. One has $R=(\ln2+o(1))f(n)$, and each fixed native source of log measure below $\ln2$ still misses residues because $\ln L=o(n)$. The equivalence for each fixed pair persists. The proved lower threshold for $J$ in (5) becomes $(4\ln2/9+\epsilon)(\ln f(n)/\ln\ln f(n))^3$. For example $f(n)=\ln n$ gives $\ln\ln n$ in the numerator. No fixed pair with $J\ge5$ is settled by this growing threshold.

## A nearly linear digit cap for each fixed pair

The same three-test equivalence holds at every fixed pair with the smaller integer cap
~~~math
                     L=\lceil n(\ln(2n))^2\rceil .
~~~
This time put $w=\ln L-\tfrac12\ln\ln(2n)-\ln10$, $R=Q/w$, and keep $V=\ln(1+2nL)$. At a prefix of width $m\le n$ whose entire coefficient lattice is low at this level, the cube covering bound gives signed digit radius at most $\lceil e^w\sqrt{(4e/\pi)\ln(2n)}\rceil$. Twice this radius is at most $L$ for all sufficiently large $n$. The same determinant argument therefore gives (3) with this larger cutoff $w$. [Cube covering and the marked factor at a missing residue](../../research/lehmer-mahler-measure/which-multipliers-miss-residues-at-logarithmic-width.md#full-coverage-at-the-original-digit-allowance)

For the alignment step, use the monic **minimal** polynomials $F,G$ of $\beta^b,\gamma^a$ separately, before selecting compatible conjugates. Each powered polynomial is a positive power of the corresponding minimal polynomial. Thus $F,G$ have the common residual root $x^{ab}$. If they are distinct, the nonzero discriminant of $FG$ is divisible by $\operatorname{Res}(F,G)^2$. Hadamard's inequality applied to its Vandermonde matrix bounds the log absolute discriminant by $D\ln D+2(D-1)\ln M(FG)$ for $D=\deg(FG)$. We have $D\le2R$ and $\ln M(FG)<(a+b)\ln2$. Consequently in (2) one may replace its resultant condition by
~~~math
                    \ln(2R)+2(a+b)\ln2<w .                              \tag{6}
~~~
Indeed (6) gives $\ln|\operatorname{Res}(F,G)|<Rw=\ln p$, while $p$ divides it. This forces equality of the two minimal polynomials and supplies the same $\delta$. [Vandermonde discriminant bound at moving degrees](how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md#the-degree-of-a-power-at-a-prime-of-residue-degree-one)

For fixed $a,b$, the original order condition $\operatorname{ord}_p(x)\ge n$ suffices for the totient condition in (2) at all three caps. Indeed $\varphi(r)\gg r/\sqrt{\ln(2r)}$. If $r$ has $h$ distinct prime factors in increasing order, the $i$th is at least $2i-1$ for $i\ge2$, giving $r/\varphi(r)\le2\prod_{i=2}^h(1+1/(2i-2))\ll\sqrt h$, and $h\le\log_2 r$. Each secondary order is at least $n/J$. Its totient is therefore $\gg_J n/\sqrt{\ln n}$, greater than $R=O(n/\ln n)$ at these caps.

For $L=n^4$ even the original sum-of-absolute-digits cutoff $w=\ln(L/(4n))$ suffices in (6). It is asymptotic to $3\ln n$, while $V/2\sim(5/2)\ln n$ and $\ln(2R)\sim\ln n$. For the nearly linear cap, $w=\ln n+\tfrac32\ln\ln n+O(1)$, $V/2=\ln n+\ln\ln n+O(1)$ and $\ln(2R)=\ln n-\ln\ln n+O(1)$. Both the packing condition in (2) and (6) thus hold for every fixed pair. The finite-prime implication, the strict threshold in (4), and the positive proportion in the converse all follow as before. In the converse at the common power, use the same discriminant bound for a possible marked factor and the fixed target polynomial. Its degree sum is at most $R+O(1)$, and its total log measure is bounded in terms of the fixed source and the pair. A nonzero resultant would have log absolute value at most $(\tfrac12+o(1))\ln p$. This excludes a new marked factor even at the smaller cap. In particular the equivalence at $(2,5)$ uses sums of only $\lceil n(\ln(2n))^2\rceil$ copies of each ordinary binary sumset at its three indicated powers.

## The pair two and five at every prime above a concrete cutoff

Take $a=2$, $b=5$, $L=n^4$. For **every** prime $p>2^{512}$ and every $x$ of order at least $n=\lceil\log_2p\rceil$, the single pattern in (1) failing implies (4). In particular (1) for all these finite inputs is equivalent to $M\ge2^{1/5}$ for every nontorsion unit. There is no unspecified initial set of primes in this formulation.

Indeed $n\ge513$, $w=3\ln n-2\ln2>2\ln2$ and $R<n/(3\log_2n-2)<n$. The condition $V/2\le w-2\ln2$ is exactly $256\le n^5(n-512)$. For (6), $\ln(2R)+14\ln2<\ln n+15\ln2<3\ln n-2\ln2$ because $n^2>2^{17}$.

For either secondary order $r$, we have $r\ge n/5$. If $r$ has $h$ distinct prime factors, ordering them gives $r/\varphi(r)\le h+1$. When $h\le4$, we obtain $\varphi(r)\ge n/25>R$. For $h\ge5$, the product of the first five primes exceeds $2^{10}$, and every additional prime exceeds $2^{5/3}$. Hence $r\ge 2^{5(h+1)/3}$. Monotonicity of $t/\log_2t$ on $t\ge n/5$ gives
~~~math
 \varphi(r)\ge\frac{5r}{3\log_2r}
             \ge\frac{n}{3\log_2(n/5)}
             >\frac{n}{3\log_2n-2}>R .
~~~
This checks the last condition in (2). The converse proved above supplies such violations at unbounded primes if any smaller unit exists.

This proves (1) unconditionally for the pair $(2,5)$ throughout $513\le n\le1689$, with cap $n^4$, for all the indicated orders. Indeed (4) would give a unit of degree at most $R<n/(3\log_2n-2)<56$ of measure below $2^{1/5}$. The fraction increases on this interval and the last strict inequality at 1689 is the integer comparison $2^{1801}<1689^{168}$. The degree-through-55 census excludes such a unit. [Census through degree 55](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

At the same prime a violation also bounds an ordinary binary count. For $(2,5)$ and $L=n^4$, it gives $\xi\in\mathbb F_p$ with $\xi^{10}=x^{10}$ and
~~~math
                     Y_n(\xi)\le p^{1/4+o(1)} .
~~~
The error tends to zero uniformly as $p$ grows. In particular, when $5\nmid p-1$ this bounds $Y_n(x)$ itself. Indeed take the cube cutoff $w=\ln L-\frac12\ln\ln(2n)-\ln10$. From the hole at $x^5$, (3) and (4) give $5n\ln M(\theta)+(w-2\ln2)D<\ln p$ for $D=[E:\mathbb Q]\le R$. The minimal polynomial of $\delta$ marks $x^{10}$, has degree $D$, and satisfies $\ln M(\delta)=10\ln M(\theta)<2\ln2$. Its nonzero discriminant has log magnitude at most $D\ln D+4D\ln2<\ln p$ for large $n$, since $R=\ln p/w$ and $w\sim4\ln n$. Thus $p$ is prime to the index of the power order, and the map taking $\delta$ to $x^{10}$ defines a degree-one prime of $E$. Reducing $\theta$ there gives $\xi$. Native packing bounds the log binary count by $n\ln M(\theta)+D\ln(1+2n)$, at most $\ln p$ times the larger of $1/5$ and $\ln(1+2n)/(w-2\ln2)$. This gives the exponent $1/4+o(1)$. If $5\nmid p-1$, then $\xi=\pm x$. Changing the sign of the multiplier only translates the binary sumset after complementing all odd-position bits, so the counts agree.

## The sharp cutoff when the digit cap grows exponentially

For fixed $a,b$ and fixed $\sigma>0$ put $L=\lceil n e^{\sigma n}\rceil$ at all three powers. A violation occurs for arbitrarily large primes at orders at least $n$ **if and only if** some nontorsion unit $\theta$ of degree $d$ satisfies
~~~math
                     J\ln M(\theta)+\sigma d<\ln2 .                      \tag{7}
~~~
When this holds violations occur on a positive proportion of primes in every sufficiently large binary dyad. The strict inequality determines the outcome at equality.

To prove this, use the exact finite list for noncoverage at this cap. For each multiplier of order tending uniformly to infinity, missing a residue is equivalent at all sufficiently large primes to reducing a fixed-list unit polynomial with $\ln M+\sigma\deg<\ln2$. The order tending to infinity excludes the finitely many cyclotomic conductors in extraction. For the forward direction take sources $\beta,\gamma$ at the two holes. Their degrees and measures are bounded independently of the prime, so the same resultant aligns $\delta=\beta^b=\gamma^a$. If $e=b$, its cost is $H_1+\sigma d_1/b<\ln2$, forcing a hole at the common power. The argument for $f=a$ is identical. The Bézout construction gives the unit $\theta$ of (4) with $D=\deg\theta$. The two costs are exactly $e(a\ln M(\theta)+\sigma D)$ and $f(b\ln M(\theta)+\sigma D)$. Both are strictly below $\ln2$, proving (7). [Finite-list classification and exact coverage at equality](which-finite-list-governs-a-digit-sumset-at-exponential-alphabet-size.md#exact-coverage-at-the-cap)

Conversely, minimize the degree of a power field by norm descent as before, preserving (7), and write $D$ for the resulting degree. Choose a positive power whose log measure $H$ lies in $[(\ln2-\sigma D)/(ab),(\ln2-\sigma D)/J)$. At the fixed source thus obtained, the two costs lie strictly below $\ln2$, while the cost at the common power is at least $\ln2$. The latter power cannot reduce a *different* member of the finite subcritical list at infinitely many primes, by the nonzero resultant with each member. Thus the exact list and the same splitting argument give all three observations.

For $(2,3)$ this gives the **exact** transition at
~~~math
                \sigma_3=\frac{\ln2-3\ln\tau}{10}
                            =0.0206074\ldots .
~~~
Below $\sigma_3$ the benchmark satisfies (7). At and above it, degrees through nine have measure above $2^{1/3}$. In degrees ten through 55 the bounds $M\ge\tau$ and $d\ge10$ exclude (7). Degrees at least 56 are excluded by $56\sigma_3>\ln2$. Thus the finite-group implication holds at every sufficiently large prime once $\sigma\ge\sigma_3$, including equality. [Census and degree-eight minimum](../2026-12-15/when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md) · [Benchmark through degree 55](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

For $(2,5)$ the implication is proved at all sufficiently large primes whenever $\sigma\ge1/112$. The established bound $\ln M+d/560\ge1/7$ for every nontorsion unit gives $5\ln M+\sigma d\ge5/7>\ln2$. Monotonicity here follows from the source criterion (7); changing the cap at three places at once would not by itself justify it. Closing the implication at the stated cap $n^4$ would remove the positive degree penalty and prove $M\ge2^{1/5}$. [Uniform penalized bound](which-finite-list-governs-a-digit-sumset-at-exponential-alphabet-size.md)

The consequence for the original binary sums can also be quantified without changing the word. If (1) holds at one fixed pair with cap $n^4$ on density-one primes, set $c_J=(1-2^{-2/J})/2$. On a density-one set of primes every multiplier of order above $n^2$ then has $|S_n(x)|\ge e^{c_J n}$. Indeed (4) and its converse imply $M\ge2^{1/J}$ for all nontorsion units. Choose a fixed rational base strictly between $e^{c_J}$ and $\sqrt2$ (here $J\ge3$). A lower binary count lifts exactly at full width off a density-zero set, while the native count obeys $n^{-1}\ln Y_n\ge(1-M^{-2})/2\ge c_J$. For the full range of orders at least $n$, the all-prime inverse likewise gives a positive uniform exponent: a sequence of normalized binary log counts tending to zero would supply nontorsion units with log measures tending to zero. [Full-width binary transfer and native bound](../2026-12-15/the-longest-collision-free-prefix-at-a-first-drop-in-a-prime-cycle.md#transfer-at-the-natural-prime-width) · [All-prime inverse for the original count](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
