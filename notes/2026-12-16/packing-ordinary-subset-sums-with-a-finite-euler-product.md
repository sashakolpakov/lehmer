# Packing ordinary subset sums with a finite Euler product

Let $p$ be prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Write $S_j$ for the sums of subsets of $1,x,\ldots,x^{j-1}$, $S=S_n$, $Y=|S|$ and $E_L(T)=\prod_{i=1}^L(1-T^i)$.

**A single hit.** Take $L=\lceil n/3\rceil$ and $u=E_L(x)$. On a set of primes of relative density one the following hold simultaneously at every eligible multiplier, with an absolute $C$.

* If some nonzero $a,b\in S$ satisfy $a=ub$, then $Y\ge\sqrt p\,\exp(-Cn/\ln n)$.
* If addition $(a,b)\mapsto a+ub$ identifies two distinct pairs in $S^2$, then $Y\ge p^{\ln2/(2\ln3)}\exp(-Cn/\ln n)$.

The two original subset sums witnessing the first test can coincide. Below the second threshold the set $S+uS$ has exactly $Y^2$ elements. Both tests take place in the additive group of the original prime field.

The same dilation gives a counting law even when neither test finds a collision. For $Y\le\sqrt p/n^4$ and $1\le k\le n$, write $W_k$ for the sums of $k$ independent uniform choices of **distinct endpoint values** with respective multipliers $1,u,\ldots,u^{k-1}$. On a density-one set of primes, uniformly in these inputs and $k$,
~~~math
 0\le \Pr(W_k=W'_k)-Y^{-k}\le p^{-1}\exp(Cn/\ln n),                   \tag{A}
~~~
where $W'_k$ is an independent copy. In particular, for any fixed $\epsilon>0$, when $Y^k\le p^{1-\epsilon}$ a fraction $1-O(p^{-\epsilon+o(1)})$ of all tuples have unique values. Once $Y^k\ge p$ the resulting sumset has at least $p\exp(-O(n/\ln n))$ elements. This applies simultaneously to every eligible multiplier of small support at the retained primes.

**Packing almost to capacity at every prime.** Use $b=\lfloor\log_2 n\rfloor$ and retain inputs with $|S_b|\le e^{b/4}$. Now take the much shorter product
~~~math
 L=\lceil\sqrt{2n}+b^3\rceil,\qquad u=E_L(x),\qquad
 K=\left\lfloor\frac{\ln p}{\ln Y}\right\rfloor.
~~~
For every sufficiently large retained input, let $k_*$ be the largest $k$ such that the map on *distinct endpoint values*
~~~math
 (a_0,\ldots,a_{k-1})\longmapsto\sum_{i=0}^{k-1}u^i a_i,
                    \qquad (a_0,\ldots,a_{k-1})\in S^k
~~~
is injective. Then
~~~math
                       K-1\ \le\ k_*\ \le\ K.                           \tag{1}
~~~
Thus a prescribed field element packs the ordinary subset sums to within one block of the cardinality limit. Along any retained sequence with $\ln Y/n\to0$, these distinct sums fill $p^{1-o(1)}$ residues at $k=k_*$. A uniform positive gap is equivalent to an absolute upper bound on $k_*$ over these inputs. This leaves the uniform upper bound open. The [two theta coefficient counts](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md) measure a determinant at a product length set by the short prefix. Here the product length is chosen to separate the original full-width sums.

## Why the native subset sums are distinct modulo the product

Let $P$ be a monic irreducible polynomial of a nontorsion unit $\alpha$, $d=\deg P$, $H=\ln M(P)>0$. Put $B_L=|N(E_L(\alpha))|$, where the norm is taken to $\mathbb Q$ from $\mathbb Q(\alpha)$. Write $S'$ for the native subset sums at width $n$. Every nonzero difference $D$ of two members of $S'$ has
~~~math
                        |N(D)|\le n^d e^{(n-1)H}.                       \tag{2}
~~~
Indeed its coefficients are signed digits. If $B_L$ exceeds (2), reduction modulo the principal ideal $(E_L(\alpha))$ is injective on $S'$. Consequently any number of blocks with digits from $S'$ is injective at the native base $E_L(\alpha)$. Reduce an equality modulo the ideal to identify its constant digit, cancel and divide, and repeat. Also a nonzero native endpoint cannot equal $E_L(\alpha)$ times another endpoint, since $0\in S'$.

Two estimates will ensure the strict inequality. Write $U_j=|\operatorname{Res}(P,\Phi_j)|$. For $H$ bounded, among the orders $1\le j\le L$ all but at most $d/2+2$ are unmarked in the uniform cyclotomic estimate. On any subset of the unmarked orders the difference between $\sum\ln U_j$ and $H\sum\varphi(j)$ has absolute value $O(L\sqrt d\ln(3d(L+1)))$. The upper bound holds for all subsets. Since $B_L=\prod_{j\le L} U_j^{\lfloor L/j\rfloor}$, applying these bounds in each layer $j\le L/i$, with the same marked orders, also gives
~~~math
 \ln B_L\ \ge\ H L(L+1)/2-H L(d/2+2)
          -O\big(L\sqrt d\ln(3d(L+1))\ln(2L)\big).                     \tag{3}
~~~
Here each missing weighted totient costs at most $L$ and the total reference sum is $L(L+1)/2$. [Uniform subset estimate, equation (4)](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

For $L=\lceil n/3\rceil$ and $d\le n/2+O(1)$, at least $n/12-O(1)$ indices are unmarked. Any such set has totient sum $\gg n^2$, since the number of positive integers with totient at most $t$ is $O(t)$. Keep just those factors once. Then $\ln B_L\gg H n^2$, since $O(n^{3/2}\ln n)=o(H n^2)$ uniformly by $H\gg(\ln(3n))^{-3}$. This exceeds the logarithm in (2). [Shortened product bound and totient estimate](reading-a-square-root-window-of-cyclotomic-resultants-from-the-local-modular-forms.md#a-finite-window-with-one-percent-relative-error) · [Degree-height bound](https://arxiv.org/abs/1211.3110)

For $L=\lceil\sqrt{2n}+b^3\rceil$ and $d<b$, put $Q=L(L+1)/2$. Then $Q-n\gg Lb^3$, $\ln L=O(b)$ and $H\gg(\ln(3b))^{-3}$. The surplus $H(Q-n)$ dominates $HL(d/2+2)$, $d\ln n$ and the error $O(L b^{5/2})$ in (3), uniformly for bounded $H$. This proves the strict inequality for the shorter product as well.

## Counting the exceptional primes for a single hit

Work on a dyad $X=2^{n-1}<p<2X$ with a size threshold $2\le V\le\sqrt{2X}$. We may discard a relative-density-zero set of primes on which some order $r\mid p-1$, $r\ge n$, has $\varphi(r)\le n$. This is the shifted-prime divisor-interval estimate applied to $[n,O(n\ln n)]$, using $r/\varphi(r)\le1+\log_2 r$. A cyclotomic polynomial of degree below $n$ therefore cannot vanish at an eligible $x$ on the remaining primes. Indeed its index is a multiple of the order of $x$, whose totient is already greater than $n$. At order greater than $2n^2$ this exclusion holds at every sufficiently large prime by the elementary bound $r\le2\varphi(r)^2$. [Prime divisor sieve](../2026-12-15/the-typical-binary-collision-exponent-at-every-exact-order.md) · [Ford's shifted-prime estimate, Theorem 6](https://annals.math.princeton.edu/2008/168-2/p01)

There is a list of $O(n^2V)$ irreducible monic unit polynomials covering all roots $x$ with $Y\le V$ across this dyad. For completeness, two independently sampled binary words of width $m=\lceil\log_2 V\rceil+2$ agree at such an $x$ with probability at least $1/V$, whereas identical words cost at most $1/(4V)$. Taking $O(nV)$ independent pairs covers all qualifying $(p,x)$ with positive probability, by the union bound over fewer than $4X^2$ pairs. Keep the irreducible factors of their nonzero differences after removing initial monomials. They have degree below $n$ and $H\le\tfrac12\ln n$ by the coefficient two-norm bound. [Sampling catalogue and prime merger count](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width)

For any such label with at least $\lceil2V\rceil$ native endpoints, choose that many distinct ones. Whenever its reduced set has size at most $V$, at least $V-O(1)$ distinct unordered pairs merge. Each nonzero difference norm has log size $O(n\ln n)$ by (2), so it contributes only $O(\ln n)$ primes in the dyad. Counting pairs and dividing by the number of mergers costs $O(V\ln n)$ primes per label, or $O(n^{O(1)}V^2)$ altogether.

Every remaining label has $|S'|<\lceil2V\rceil$. Its first $d$ positions are independent over the rationals, hence $d\le\log_2(2V+1)\le n/2+O(1)$. Also $H$ is absolutely bounded since $\ln |S'|/n\ge(1-e^{-2H})/2$ and $\ln(2V+1)/n<0.4$ eventually. Only $\exp(O(n/\ln n))$ monic irreducible unit polynomials of degree at most $n$ have this bounded measure (the displayed inequality even gives $M(P)<3$). The preceding native argument applies to every eligible label in this smaller list. [Binary fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

A modular nonzero hit $a=ub$ supplies two native endpoints with $b'\ne0$ and makes $p$ divide the nonzero norm of $a'-E_L(\alpha)b'$. A collision in $S+uS$ instead gives two native differences, the second nonzero, with the same divisibility. There are at most $(2V+1)^2$ choices in the first test. In the second there are at most $(2V+1)^{2\log_2 3}$ because $|S'-S'|\le |S'|^{\log_2 3}$ by the binary-to-ternary digit comparison. Each nonzero norm has logarithm $O(n^2\ln n)$, by the degree bound on $E_L$, its coefficient one-norm at most $2^L$, and the embedding estimate used in (2). The number of primes lost over the small labels is therefore at most $\exp(O(n/\ln n))V^e$, with $e=2$ or $2\log_2 3$. Taking $V=X^{1/e}\exp(-C'n/\ln n)$ for large absolute $C'$ makes both exceptional counts $o(X/\ln X)$. Intersect the resulting two prime sets. [Sharp comparison of digit alphabets](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

## Collision probability at every number of blocks

For (A) take $V=2\sqrt X/n^4$ so that the large-native merger count $O(n^2 V^2\ln n)$ is $o(X/\ln X)$. In the small native catalogue $|S'|<2V+1$ and $d\le n/2+O(1)$. Discard also primes dividing a nonzero native difference between original endpoints. Using the signed digit comparison this costs at most $\exp(O(n/\ln n))(2V+1)^{\log_2 3} n^{O(1)}=o(X/\ln X)$ primes. The reductions in question now identify $S'$ bijectively with $S$.

For one label and one $k\le n$, each pair of distinct tuples of native digits from $S'$ has a nonzero difference at the base $E_L(\alpha)$. Its norm has log absolute value at most
~~~math
 [n+kL(L+1)/2]H+d\big(\ln(kn)+kL\ln2\big)=O(n^3).
~~~
For this pair the number of pairs $(p,x)$ in the dyad where it merges and $P(x)=0$ is at most $O(n^3)d$. Sum over ordered pairs of tuples and divide by $|S'|^{2k}$. The resulting sum over $(p,x)$ of off-diagonal collision probabilities is polynomial in $n$, uniformly in $k$. After summing over $k\le n$ and over the entire small catalogue, it is at most $\exp(C_1 n/\ln n)$. Dropping the primes with any one such probability above $X^{-1}\exp((C_1+2)n/\ln n)$ costs $o(X/\ln X)$ primes by Markov's inequality. Adding back the diagonal probability $Y^{-k}$ proves (A). A tuple with any partner contributes at least one ordered off-diagonal pair, giving the asserted bound on the ambiguous fraction after multiplication by $Y^k$. The reciprocal collision probability bounds the size of the support from below by Cauchy–Schwarz.

## The all-prime block bound

On the retained class $|S_b|\le e^{b/4}$, a short collision supplies a marked nontorsion unit with $d<b$ and $H\le(\ln2)/2$. The partition of the ordinary words at $x$ equals the native partition through width $n$. Indeed at width $b$ the short-factor resultant bound transfers all signed collisions. The native binary fiber estimate and the filter give $H\le(\ln2)/2$, after which (2) is below $p$ at width $n$. In particular $S$ and $S'$ identify bijectively and $g=(\ln Y)/n\ge I(H)\ge(1-e^{-2H})/2$. [Short collision and native partition transfer](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)

Suppose two tuples of $k$ endpoints are different. Their native difference $F(\alpha)$ at the prescribed base $E_L(\alpha)$ is nonzero by (2) and (3). Its norm satisfies
~~~math
 \ln|N(F(\alpha))|\le [n+(k-1)Q]H
            +d\big(\ln(kn)+(k-1)L\ln2\big).                             \tag{4}
~~~
The estimate follows by expanding the polynomial in the indeterminate $T$ with native digit differences and using $\|E_L\|_1\le2^L$. Since $K\le(\ln2)/g=O((\ln(3b))^3)$ and $Q-n=O(L b^3)$, the right side of (4) is at most $knH+o(nH)$ uniformly for $k\le K$.

To account for the integer rounding, $1/g-1/H\le1+\coth H-1/H\le1+H$. The last inequality follows from $(1+H^2)\sinh H\ge H\cosh H$, by differentiation from zero. Hence
~~~math
 \frac{\ln p}{\ln Y}-\frac{\ln p}{nH}
   \le (\ln2)(1+H)\le (\ln2)(1+(\ln2)/2)<0.94 .
~~~
For $k=K-1\ge1$, (4) is strictly below $\ln p$ for all sufficiently large retained inputs. Any modular collision would make $p$ divide this nonzero norm. This proves the lower side of (1), and $Y^{k_*}\le p$ gives the upper side. If $K=1$ the lower bound is automatic. When $g\to0$, $Y^{K-1}\ge p/Y^2=p^{1-o(1)}$.

There is a sharper boundary on sequences with $g\to0$. The native support estimate $g\ge H(1-Ce^{-c/H})$ gives $1/g-1/H\le o(1)$ there. If the $K$-block map has a collision, (4) forces $\ln p/(nH)\le K+o(1)$. Thus $k_*=K-1$ can occur on a slow sequence only when the fractional part of $\ln p/\ln Y$ tends to zero along the terms with this loss. In either case $Y^{k_*}\ge p/Y^{1+o(1)}$. [Exponential error in the all-width native estimate](../2026-12-15/a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate)

The collision estimate (A) has a polylogarithmic error for this shorter dilation on the retained class. On one density-one set of primes the excess over $Y^{-k}$ is at most $O(n^{10}/p)$ simultaneously for every retained $x$ and $1\le k\le n$. Indeed the first $b$ positions give at most $b3^b\le n^3$ candidate factors across a dyad. Keep only the nontorsion ones with $H\le(\ln2)/2$. All have the native injectivity just proved and their original endpoints reduce bijectively by (2). In the off-diagonal counting argument the log norm per tuple pair is $O(n^3)$, and there are at most $d\le n$ roots per prime. Summing the normalized excess over $k$ and the catalogue gives $O(n^8)$ in total. The threshold $n^{10}/X$ discards $O(X/n^2)$ primes. In particular at $k=\lceil\ln p/\ln Y\rceil$ the resulting set contains $\gg p/n^{10}$ residues on these primes.

For any fixed $k\ge2$, a collision among $k$ blocks gives $Y>p^{1/(k+1)}$ on the retained class by (1). Conversely bounded $k_*$ on this class implies a uniform positive lower bound on $g$. To see that this settles the unrestricted gap, fix any nontorsion unit with $H_0<1/4$. On a positive density of sufficiently large primes its reductions have order at least $n$ and pass the short filter, while $\ln Y/n\le H_0+o(1)$ by the native embedding box bound. Thus an absolute bound $k_*\le k_0$ throughout the class implies $H_0\ge\ln2/(k_0+2)$ by (1). A positive height gap in turn implies $g\ge I(H)>c>0$ on the retained class and bounds $k_*$. [Realizing fixed small units on the retained prime inputs](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#taking-the-infimum-and-testing-the-benchmark)

## The five-block question

With the shorter Euler product above, does every sufficiently large retained input have two different five-tuples of ordinary endpoints giving the same value? A density-one set of primes suffices in this question.

* An affirmative answer proves $M(\alpha)\ge 2^{1/5}=1.148698\ldots$ for every nontorsion algebraic unit. Indeed a fixed unit with $H_0<(\ln2)/5$ gives filtered reductions at a positive proportion of primes. Equation (4) at $k=5$ has upper bound $5nH_0+o(n)<\ln p$ there, so every five-tuple has distinct value. Here one can use the fixed minimal polynomial in (2)–(4) directly.
* A retained input at which five blocks are injective forces a marked unit with $M(P)<7/6$, strictly below the degree-ten benchmark. This implication only uses $Y^5\le p$ from injectivity and the exact transfer at the original width. Indeed with $t=1-e^{-2H}$ one has $I(H)\ge t/2+t^2/12+t^3/30$ by its positive-coefficient power series. At $M(P)=7/6$ the right hand side is $982189/7058940>(0.694)/5>(\ln2)/5$. Since $I$ is increasing, $I(H)\le(\ln Y)/n\le(\ln2)/5$ gives the claim. To use this direction at an individual prime it suffices to check $n>2b^2$, $p>b^{3b/2}$ and $p>n^b2^{n/2}$. These inequalities guarantee the cyclotomic exclusion, transfer at width $b$, and transfer at width $n$ in that order.
* Four blocks actually are injective at arbitrarily large retained primes. Take reductions of the degree-ten unit $\tau=1.1762808\ldots$ at eligible splitting primes. Its native box bound verifies the short filter eventually, and $4\ln\tau<\ln2$ gives injectivity by (4). Since $\tau>7/6$, five blocks collide there.

The five-block assertion is stronger than the existence of some positive gap. Its truth for every retained multiplier remains open. [Degree-ten benchmark polynomial and comparisons](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

In the published finite-field equivalence a prime is bad if some multiplier of order at least $(\log_2p)\log_2\log_2\log_2p$ has at most $p^\delta$ binary sums through degree $\lfloor\log_2p\rfloor$. The endpoint sets are nested, so at an odd prime the test is exactly on the $n$ positions used here. The quantifier in Theorem 4(c) is that for every $\epsilon>0$ some $\delta>0$ leaves $O_\epsilon(X^\epsilon)$ bad primes through $X$. The observations above force a bound on the original $Y$ under specified incidence or finite-block hypotheses. They allow $Y=p^{o(1)}$ when the tested blocks keep adding injectively. [Published formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
