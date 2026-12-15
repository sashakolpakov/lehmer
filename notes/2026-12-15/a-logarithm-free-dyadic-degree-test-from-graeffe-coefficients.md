# A logarithm-free dyadic degree test from Graeffe coefficients

For a monic irreducible integer unit polynomial $`P`$ with nontorsion roots $`\alpha_1,\ldots,\alpha_d`$, form the monic integer polynomial $`P^{[n]}(Y)=\prod_i(Y-\alpha_i^n)`$, retaining multiplicities. Write $`L(F)`$ for the sum of the absolute coefficients of $`F`$. For $`n\ge1`$ define

~~~math
 G_n=\min_P 2^{\deg P} L(P^{[n]}),\qquad \gamma_n=\ln(G_n)/n.
~~~

Let $`t_n`$ be the least degree attaining this minimum. These are finite integer calculations. The infimum $`H_*`$ of the log measures of all nontorsion units satisfies $`\gamma_n\to H_*`$. The essential comparison has no logarithm of the width:

~~~math
   \frac{t_n\ln2}{2n}\le\gamma_n-\gamma_{2n}
                       \le\frac{3t_{2n}\ln2}{2n}.
~~~

Thus a bound $`t_{2^k}\le A\,2^k/(k\ln2)^4`$ from an explicit index gives an explicit positive lower bound on $`H_*`$. This concerns the degrees for the coefficient one-norm above. The [dyadic criterion for the shift Gram determinant](the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md#one-minimizing-degree-on-the-dyadic-grid-suffices) uses different minimizing factors.

## The integer minimum and its binary relation

Jensen and the product inequality for coefficient one-norms give

~~~math
    M(P)^n\le L(P^{[n]})\le\prod_i(1+|\alpha_i|^n)\le2^d M(P)^n.
~~~

The degree-ten Lehmer polynomial $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$ supplies the explicit integer benchmark $`W=2^{10}L(P_0^{[n]})`$. For any competitor of cost at most $`W`$ it suffices to check $`d\le\lfloor\log_2(W/3)\rfloor`$, since the monic unit polynomial $`P^{[n]}`$ would have only torsion roots if its one-norm were two. Each coefficient at exponent $`j`$ is bounded in magnitude by $`\binom dj(W/2^d)^{1/n}`$. Factor tests and power resultants on these finite boxes compute the minimum. The same inequalities imply $`\gamma_n\ge H_*`$, and for each fixed $`P`$ they give $`\limsup\gamma_n\le\ln M(P)`$. For every minimizer one has $`d\ln2/n\le\gamma_n-H_*`$, so $`d=o(n)`$. The series $`\sum_{n\ge1}G_n z^n`$ has radius $`e^{-H_*}`$.

A degree estimate connects a winning factor back to the original binary words. For a minimizer at $`n`$, consider the distinct ordinary binary sums at a root through the first $`n`$ powers. The standard norm packing estimate for their count is $`(1+2n)^d M(P)^{n-1}`$. Whenever $`d\ln(1+2n)+(n-1)\ln M(P)<n\ln2`$, two words coincide. This holds in particular for every sufficiently large dyadic winner under the proposed $`n/(\ln n)^4`$ bound, since $`\ln M(P)\le\gamma_n\to H_*\le\ln(1.1763)`$. The proof of the integer minimum itself allows all nontorsion units. [Native binary packing estimate](the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md#why-the-radius-gives-the-unrestricted-infimum)

## The change between two consecutive Graeffe transforms

For any real integer $`F`$ of degree $`d`$, $`F^{[2]}(Y^2)=(-1)^dF(Y)F(-Y)`$ when $`F`$ is monic. Thus $`L(F^{[2]})\le L(F)^2`$. Take any minimizing $`P`$ at $`n`$. Evaluating the same factor at $`2n`$ gives $`G_{2n}\le2^{-d}G_n^2`$, proving the lower bound on the dyadic drop, even with the **greatest** minimizing degree at $`n`$. Next take a least-degree minimizer at $`2n`$ with degree $`d`$ and log measure $`H`$. At $`n`$ this same polynomial gives $`\gamma_n\le H+2d\ln(2)/n`$, whereas $`\gamma_{2n}\ge H+d\ln(2)/(2n)`$. This proves the upper bound. In particular every winning degree at $`n`$ is at most $`3t_{2n}`$. Summation gives

~~~math
 \frac{\ln2}{2}\sum_{j\ge0}\frac{t_{2^j n}}{2^j n}
 \le \gamma_n-H_*\le 3\ln2\sum_{j\ge1}\frac{t_{2^j n}}{2^j n}.
~~~

The sums converge at every starting width, including for the largest degrees on the left. The degree contribution is exactly comparable to the loss still possible along the doubling orbit.

The summability gives an unconditional return to ordinary binary subset sums at the same widths. For each fixed $`\delta>0`$ take the dyadic indices $`k\ge1`$ where some winning degree at $`n=2^k`$ satisfies $`d\ln(1+2n)/n>\delta`$. Their harmonic sum $`\sum_k 1/k`$ is finite, since $`\ln(1+2^{k+1})/k`$ is bounded and the largest winning degrees satisfy the summability inequality. At all other indices, every winning root $`\alpha`$ has at most $`\exp(n(\gamma_n+\delta))`$ distinct ordinary binary sums in the first $`n`$ positions. Since $`H_*\le\ln(1.1763)<\ln2`$, choosing $`\delta<\ln2-\ln(1.1763)`$ shows that, outside one set of indices of finite harmonic sum, **every** winning polynomial divides a nonzero difference of two binary words at that very width. More generally, for every $`\epsilon>0`$, apart from a set of indices of finite harmonic sum, every winning root satisfies $`n^{-1}\ln|\{\sum_{j<n}\epsilon_j\alpha^j:\epsilon_j\in\{0,1\}\}|\le H_*+\epsilon`$. Thus a vanishing gap forces subexponential ordinary growth in logarithmic density on this prescribed family of roots and dyadic widths.

There is also a coefficient test for individual competitors. Write $`P^{[n]}(Y)=A(Y^2)+YB(Y^2)`$ and put

~~~math
  V_n(P)=\ln\frac{(L(A)+L(B))^2}{L(A^2-YB^2)}\ge0.
~~~

For the branch of $`P`$ the normalized drop equals $`(d\ln2+V_n(P))/(2n)`$. Taking a winner at $`n`$ gives a lower bound on the unrestricted drop, and taking one at $`2n`$ gives an upper bound. The denominator is the one-norm of the integer convolution difference displayed above, so this loss can be computed by integer arithmetic before taking its logarithm. If $`p=L(A)/(L(A)+L(B))`$, then $`V_n(P)\ge-\ln(p^2+(1-p)^2)`$ by the triangle inequality. The reverse estimate $`V_n(P)\le2(s-1)\ln2`$ holds when $`P^{[n]}`$ has $`s`$ occupied exponents. Indeed the coefficient bound of Akhtari and Vaaler gives $`L(P^{[n]})\le2^{s-1}M(P)^n`$, while $`L(P^{[2n]})\ge M(P)^{2n}`$. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)

## Every winner improves on all units through half its degree

If $`P`$ wins at **any** width and has degree $`d`$, then $`M(P)<M(Q)`$ for every nontorsion unit polynomial $`Q`$ of degree $`h\le d/2`$. Otherwise the inequality

~~~math
 2^h L(Q^{[n]})\le2^{2h}M(Q)^n\le2^d M(P)^n<2^dL(P^{[n]})
~~~

would exclude $`P`$. The last strict inequality holds for every nonconstant unit polynomial: its boundary modulus is strictly below its coefficient one-norm on an open arc, as follows already from two distinct occupied exponents.

More generally, if $`K=\mathbb Q(\alpha)`$ for a winning root, the norm of $`\alpha`$ to **every proper subfield** $`F\subset K`$ must be a root of unity. Indeed the degree of $`\gamma=N_{K/F}(\alpha)`$ is at most $`[K:\mathbb Q]/2`$, and

~~~math
 M(\gamma)^{[F:\mathbb Q(\gamma)]}
 =\prod_{\sigma:F\hookrightarrow\mathbb C}\max\!\left(1,\prod_{\tau|\sigma}|\tau(\alpha)|\right)
 \le M(P).
~~~

A nontorsion norm would contradict the half-degree inequality. If $`F`$ is totally real this norm is consequently $`1`$ or $`-1`$.

In particular every winning root $`\alpha`$ generates the same number field as $`\alpha^k`$ for **every** positive integer $`k`$. If $`F=\mathbb Q(\alpha^k)`$ were a proper subfield of $`K=\mathbb Q(\alpha)`$, then $`\gamma=N_{K/F}(\alpha)`$ would be a unit of degree at most $`d/2`$. Its $`k`$th power equals $`(\alpha^k)^{[K:F]}`$, so it is nontorsion. The proper-subfield norm result excludes this case. It follows that no quotient of two distinct conjugates of a winner is a root of unity, and no winner is a proper power substitution $`Q(X^r)`$. All degrees contribute to the definition of $`G_n`$, and the minimum is unchanged if only these power-stable inputs are enumerated.

The infimum is attained if and only if there is an unbounded sequence of widths with bounded least minimizing degree. Indeed the winning measures on such a sequence are bounded and tend to $`e^{H_*}`$, so the finite coefficient boxes at bounded degree give an attaining polynomial. Conversely, if some unit of degree $`D`$ attains the infimum, every minimizer at **every** width has degree strictly below $`2D`$. This proves a uniform finite cutoff in the attaining case as soon as a degree of attainment is established.

## Quantitative consequence if the gap vanishes

Set $`g(n)=(\ln\ln n/\ln n)^3`$ for $`n\ge3`$. The explicit competitor gives $`t_n\le20+n\log_2(1.1763)<n`$ from $`n=100`$ onward, also for every other minimizing degree. Hence Voutier's theorem gives $`\gamma_n\ge g(n)/4`$ for $`n\ge100000`$. Indeed $`g`$ is decreasing beyond 16, and the degree range $`2\le d\le15`$ has $`\ln M(P)>2/(\ln45)^3>g(n)/4`$. Louboutin's asymptotic result likewise gives $`\gamma_n\ge(9/4-o(1))g(n)`$. The latter follows uniformly in all $`d\le n`$ by eventual monotonicity of $`g`$ and the positive minimum in bounded degree. [Voutier, theorem and Corollary 2, and the account of Louboutin's estimate](https://arxiv.org/pdf/1211.3110#page=2)

If $`H_*=0`$, the positive dyadic drops sum to at least $`(9/4-o(1))g(n)`$. For $`n=2^k`$, summing $`g(2^jn)/\ln(2^jn)`$ over $`j\ge0`$ gives asymptotic $`g(n)/(3\ln2)`$ by integral comparison on the grid $`\ln n+j\ln2`$. Therefore

~~~math
 \limsup_{k\to\infty}\frac{t_{2^k}(k\ln2)^4}{2^k(\ln(k\ln2))^3}\ge\frac94.
~~~

Indeed if the normalized degree were eventually at most $`a<9/4`$, the upper dyadic inequality would give a total at most $`(a+o(1))g(n)`$, a contradiction. This gives a degree window and the unconditional summability statement above for the same integer counts.

For an effective certificate, assume $`t_m\le A m/(\ln m)^4`$ at all dyadic $`m`$ from a specified index on and enlarge $`A`$ to at least one. Take any dyadic $`n`$ beyond that onset with $`n\ge100000`$ and $`(\ln\ln n)^3\ge12A`$. The positive dyadic drops beginning at $`n`$ sum to at most $`3A\ln2/ (\ln n)^4+A/(\ln n)^3`$, by the integral test. Hence

~~~math
 H_*\ge\frac{\ln G_n}{n}-\frac{A}{(\ln n)^3}-\frac{3A\ln2}{(\ln n)^4}
       \ge \frac{A}{(\ln n)^3}>0.
~~~

A uniform fourth logarithmic power on the dyadic minimizing degrees remains open.

## The unrestricted coefficients through the ninth dyadic width

Up to replacing a root by its negative or inverse, the quadratic $`X^2-X-1`$, the cubic $`X^3-X-1`$ and the degree-ten polynomial $`P_0`$ above give all minimizers in the following rows.

| Width | Minimum | Winning degree |
| ---: | ---: | ---: |
| 1 | 12 | 2 |
| 2 | 20 | 2 |
| 4 | 36 | 2 |
| 8 | 136 | 3 |
| 16 | 776 | 3 |
| 32 | 65976 | 3 |
| 64 | 278459392 | 10 |
| 128 | 39996213953536 | 10 |
| 256 | 6444032952313623512064 | 10 |

For each width let $`W`$ be the least score of those three polynomials. First discard all degrees with $`3\cdot2^d>W`$. Every winner of degree $`d\ge20`$ must improve on $`M(P_0)`$ by the half-degree result. Since its degree is stable under powers, the complete low-measure census and the published degree minima exclude all remaining $`20\le d\le55`$. Thus only width 256 could still have a winner of degree at least 20. There it suffices to consider $`56\le d\le70`$, all at measure below $`1.3`$, so Smyth excludes odd degrees. [Stable-degree census and its certification](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

In the even degrees 56 through 64 the mixed-signature determinant bound gives $`M>21/20`$. The same bound extends to the stable reciprocal degree 66: under $`H\le\ln(21/20)`$ the formula in the cited proof gives a lower bound for $`H`$ in each of the 17 trace signatures, and their least lower endpoint exceeds $`0.0489>\ln(21/20)`$. The verifier runs the original interval-arithmetic formula at this additional degree. This excludes the whole range through 66 at width 256 since $`2^{56}(21/20)^{256}>W`$. At 68 and 70, Voutier gives $`H>1/80`$, and the integer comparison $`2^{68}81^{256}>W80^{256}`$ excludes them. [Mixed-signature determinant proof and formula](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md) · [Finite verifier](verify_weighted_graeffe_minima.py)

In the remaining degrees below 20, if $`2^d(13/10)^n>W`$, all survivors occur in the published complete list below $`1.3`$ through degree 44, up to the indicated symmetries. Its restriction to exponent gcd one applies by power-stability. Otherwise the degree is at most four and direct integer coefficient boxes from the benchmark suffice. Distinct irreducible nontorsion candidates are tested by the exact Graeffe identity. The degree and the value in every row are unrestricted at that width. [Checksum-pinned catalogue](https://github.com/mossinghoff/Mahler-Measure-Database/tree/598fbc5ba96de6094a67e9a928a6f48f4055e02c) · [Verifier and reproducible integer comparisons](verify_weighted_graeffe_minima.py)

## A coefficient below the Lehmer branch certifies a smaller measure

For **every** dyadic width $`n\ge64`$, if $`G_n<2^{10}L(P_0^{[n]})`$, then any polynomial realizing $`G_n`$ has measure strictly less than $`M(P_0)`$. Conversely any unit of measure strictly below $`M(P_0)`$ forces this strict inequality at all sufficiently large widths, since its score grows at its own measure to the power $`n`$, up to a fixed factor. Thus a single strict dip on the stated grid certifies a smaller measure, and equality at infinitely many of these dyadic widths implies $`e^{H_*}=M(P_0)`$.

To prove the first assertion, the degree-below-20 minimum equals the $`P_0`$ score at all these dyadic widths, uniquely up to sign and inverse. The table proves this through 256. At 512, 1024 and 2048 the benchmark already forces $`M<1.3`$ even without the degree penalty. The verifier compares the 61 normalized census rows below degree 20. Any low-degree minimum must be power-stable, since the lower-degree norm competitor is still allowed. For larger widths every other listed orbit has $`M>59/50`$, as the checker certifies by $`L(P^{[q]})>2^d(59/50)^q`$ with an explicit Graeffe exponent for each. Units above the census range already clear that threshold. The known $`M(P_0)<11763/10000`$ and the exact comparison $`11800^{4096}>2^{18}11763^{4096}`$ ensure that $`4(59/50)^n`$ exceeds the $`P_0`$ score for all $`n\ge4096`$. A strict dip must therefore have a winner of degree at least 20, so the half-degree inequality applies to $`P_0`$. [Census, interval and integer checks](verify_weighted_graeffe_minima.py)

## A strict decrease below the benchmark is permanent

Write $T_n=2^{10}L(P_0^{[n]})$ and $R_n=G_n/T_n$. Suppose $n=2^k\ge64$ and $R_n<1$. Every winner then has degree at least 56. The certified comparison below degree 20 excludes a strict decrease there. In degrees at least 20 the half-degree comparison forces a measure below $\tau$, and the low-degree census excludes this through degree 55. Doubling a winning polynomial gives $G_{2n}\le2^{-56}G_n^2$. Also $T_n\le2^{20}\tau^n$ and $T_{2n}\ge2^{10}\tau^{2n}$. Consequently

~~~math
           R_{2n}\le 2^{-26}R_n^2,\qquad
           R_{2^j n}\le2^{-26(2^j-1)}R_n^{2^j}\quad(j\ge1).
~~~

Thus the generating function of all strict decreases below the benchmark has an unconditional rational form:

~~~math
   E(z)=\sum_{k\ge6}{\bf1}_{G_{2^k}\lt T_{2^k}}\, z^k
           \ \in\ \left\{0\right\}\cup
                \left\{\frac{z^K}{1-z}:K\ge9\right\}.
~~~

The zero case is exactly $`M_*=\tau`$. Indeed any unit of smaller measure eventually beats the benchmark by the coefficient one-norm bound. The prefix through 256 gives $K\ge9$ in the other case. Even a tie with a winning polynomial of degree at least 56 would force a strict decrease at the next width. This does not decide which rational function occurs: an upper bound on the first exceptional index is unknown. At the boundary point $-1$, the Abel limit is exactly zero or $(-1)^K/2$. A certified enclosure there of width less than $1/2$ decides the comparison. No such enclosure follows uniformly from a finite initial run of equalities.

The persistence mechanism also works at any prescribed degree cutoff $D\ge2$. Put $q=2\cdot 4^D$, use the score $q^{\deg P}L(P^{[n]})$, and let $U_n,V_n$ be its minimum over all units and over units of degree at most $D$, respectively. Write $M_D$ for the least measure through $D$. A strict improvement $U_n<V_n$ requires a polynomial of degree $d>D$ and measure below $M_D$: otherwise its score is at least $q^{D+1}M_D^n$, whereas $V_n\le q^D2^D M_D^n$. For a restricted winner $Q$ at $2n$, the two one-norm estimates give $V_n^2\le (4q)^D V_{2n}$. Doubling an unrestricted winner at $n$ gives $U_{2n}\le q^{-(D+1)}U_n^2$. Thus $U_{2n}/V_{2n}\le(U_n/V_n)^2/2$ after every strict improvement. On the dyadic grid the indicator of strict improvement is again zero or a single infinite final interval. It is zero exactly when $`M_D=M_*`$. Both scores at any fixed width are finite integer calculations by the degree-weight and coefficient bounds.
