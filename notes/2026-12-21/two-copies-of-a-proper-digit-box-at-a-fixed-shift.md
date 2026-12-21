# Two copies of a proper digit box at a fixed shift

## The finite problem

At each sufficiently large integer $n$ take all primes $p$ of bit length $n^6$ and all $x\in\mathbb F_p^\times$ of order at least $n^4$. In the additive group of this field put

~~~math
 B=2^{n^2},\qquad
 A=\left\{\sum_{i=0}^{n-1}a_i x^i:0\le a_i\lt B,\quad a_i\in\mathbb Z\right\}.
~~~

Keep exactly the inputs satisfying

~~~math
                    |A|=2^{n^3},\qquad x^n\in A-A .                  \tag{1}
~~~

The first condition makes the digit box proper, meaning that every element has a unique digit vector. The second requires one more power to be a difference. Equivalently, $A$ is the set of ordinary subset sums of the $n^3$ indexed elements $2^j x^i$ with $0\le i<n$ and $0\le j<n^2$.

**Problem.** Prove that there is an absolute $\delta>0$ such that at every retained input, for all sufficiently large $n$,

~~~math
             \boxed{\displaystyle
                     |A+x^{n^3+n}A|\ge 2^{(1+\delta)n^3}.}           \tag{2}
~~~

Both boxes use the same digits. Their starting positions are prescribed. The assertion has no optimization over matrices, frequencies or shifts.

**Theorem.** This problem is equivalent to uniform exponential growth for the original ordinary binary subset sums. More precisely, put

~~~math
  e_n=\min_{p,x\ {\rm retained}}
         \left(\frac{\log_2|A+x^{n^3+n}A|}{n^3}-1\right)
~~~

with minimum one if the list is empty. Let $`H_*`$ be the infimum of the natural log Mahler measure of a nontorsion algebraic unit. Then

~~~math
        \boxed{\displaystyle
             \liminf_{n\to\infty}e_n
                 =\lim_{j\to\infty}e_{j!}=\frac{H_*}{\ln2}.}          \tag{3}
~~~

Thus it would suffice to prove (2) along **any unbounded subsequence of factorial widths**, uniformly over the retained inputs there. The same conclusion holds with any sequence of widths eventually divisible by every fixed positive integer.

The bounds below give an unconditional exponent $\gg(\ln\ln n/\ln n)^3$. The constant exponent in (2) remains open. A [three-copy variant](three-copies-of-a-digit-box-at-every-multiplier.md#the-test) removes both conditions in (1).

## What one collision forces

Write $r=n^3+n$ and $S=\ln|A|=n^3\ln2$. By (1) a monic integer polynomial $F$ of degree $n$ with coefficients of magnitude at most $B$ vanishes at $x$ modulo $p$. Choose a monic irreducible factor $P$ vanishing there, write $\alpha$ for a root, $d=\deg P$ and $H=\ln M(P)$. Its constant term is nonzero since $x\ne0$. Jensen and Parseval give

~~~math
                 H\le \ln M(F)\le\ln(\sqrt{n+1}B).
~~~

The factor cannot be cyclotomic. If $\Phi_m(x)=0$, then $p\nmid m$ by the degree bound, hence $m$ equals the order of $x$. But $\varphi(m)\ge m/(1+\log_2 m)>2n$ for $m\ge n^4$ and large $n$. The totient bound follows by ordering the distinct prime factors and bounding the $`i`$th factor of $m/\varphi(m)$ by $(i+1)/i$.

All equalities of the tested sums lift exactly to $\mathbb Z[\alpha]$. Indeed each difference $f$ has degree below $r+n$ and coefficient one-norm at most $2nB$. If $f(\alpha)\ne0$ its nonzero integer norm has absolute value at most

~~~math
               (2nB)^d\exp((r+n)H)=\exp(O(n^5))\lt p .
~~~

If $f(x)=0$ this norm is divisible by $p$ by the resultant formula. The converse follows by monic division. In particular the original box stays proper after lifting.

Consider a fiber of the map $(u,v)\mapsto u+\alpha^r v$ on the lifted box squared. The second entries determine the first. For distinct second entries put $z=v-v'$. At an embedding $\sigma$ write $R_\sigma=\max(1,|\sigma\alpha|)$. Applying the digit bound to both $z$ and $\alpha^r z$ gives

~~~math
                  |\sigma z| R_\sigma^{r-n}\le nB .
~~~

Scale the embedding coordinates of the second entries by $R_\sigma^{r-n}$. In the real embedding space of dimension $d$, counting complex coordinates twice in the squared norm, the diameter is at most $`\sqrt d\,nB`$. The distance between distinct points is at least $`\sqrt d\,e^{(r-n)H/d}`$ by the arithmetic-geometric mean inequality and $|N(z)|\ge1$. Disjoint balls of half this separation inside a ball of radius the diameter plus half the separation around one point give

~~~math
     \ln\#\text{fiber}
            \le d\ln(1+2nB e^{-(r-n)H/d})
            \le (d\ln B-n^3H)_+ +d\ln(1+2n).
~~~

There are $e^{2S}$ pairs. Since $d\ln B\le S$,

~~~math
   \frac{\ln|A+x^r A|}{S}-1
       \ge \min(1,H/\ln2)-\frac{\ln(1+2n)}{n^2\ln 2}.                   \tag{4}
~~~

The same bound holds with the negative log collision probability of the output in place of its log support size for independent uniform inputs. Indeed each output probability is at most the multiplicity bound divided by $e^{2S}$.

If $\alpha$ is not a unit then $H\ge\ln2$ from the integral constant term. Otherwise $`H\ge H_*`$. We know $`H_*<\ln2`$, for example by $X^2-X-1$. This proves the lower side of (3). The [degree-dependent height bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives the unconditional exponent stated above since $d\le n$ and the last error in (4) is of smaller order. Bounded degrees with bounded height give only finitely many possible polynomials.

## Realizing a prescribed degree

Take any nontorsion unit $\alpha$ of degree exactly $n$ and log Mahler measure $H\le0.35$. Every coefficient of its minimal polynomial is bounded by $e^H 2^n<B$, by the elementary symmetric functions. There is a prime of bit length $n^6$ with a root $x$ of this polynomial in $\mathbb F_p$. This uses the [uniform prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment), with the prime bit length there set to $n^6$. Its proof applies since the field discriminant is at most $n^n e^{0.7n}$ and $n\ln n=o(n^6)$. In particular the degree-one prime count in that dyadic interval is positive even after the possible exceptional-zero correction, by [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2). No positive power below $n^4$ can be one at $x$, since $0<|N(\alpha^j-1)|\le 2^n e^{jH}<p$ for those exponents.

A collision in $A$ lifts by the same norm test and contradicts the degree. The polynomial relation for $x^n$ has coefficients of magnitude below $B$, so is a difference of digit vectors. Both tests (1) hold.

For an upper bound, lift the output set at $\alpha$. Each embedding has absolute value at most $2nB R_\sigma^{r+n}$. Scale by $R_\sigma^{-(r+n)}$ in each coordinate. The points lie in a ball of radius $`2\sqrt n\,nB`$, and distinct points have separation at least $`\sqrt n\,e^{-(r+n)H/n}`$ by the integral norm. Packing balls as before gives

~~~math
 \begin{aligned}
        \ln|A+x^r A|&\le n\ln B+(r+n)H+n\ln(1+4n),
        \\ e_n&\le (1+2/n^2)H/\ln 2+\frac{\ln(1+4n)}{n^2\ln2}.
 \end{aligned} \tag{5}
~~~

Thus (4) and (5) recover the height to within $O(\ln n/n^2)$ whenever a degree-$`n`$ unit of this size supplies the input.

## Why factorial widths suffice

For any nontorsion unit $\beta$ of log measure at most $0.35$, take a nontorsion unit $\alpha$ of least positive absolute logarithmic height in $\mathbb Q(\beta)$. For a unit, this height is its log measure divided by its degree. A minimum exists by bounded degree and finiteness of the possible integer polynomials of bounded measure. Write $d=[\mathbb Q(\alpha):\mathbb Q]$. Then $H=\ln M(\alpha)\le\ln M(\beta)$ since both degree and absolute height have decreased weakly.

For every positive integer $k$ let $\xi^k=\alpha$. Then $\xi$ is an algebraic unit of degree **exactly** $kd$, of log measure $H$. Indeed if $m=[\mathbb Q(\xi):\mathbb Q(\alpha)]<k$, the relative norm $u$ of $\xi$ is a unit in $\mathbb Q(\alpha)$ satisfying $u^k=\alpha^m$. Its absolute height is $m/k$ times that of $\alpha$, strictly smaller and positive. This is impossible by the choice of $\alpha$. Thus $m=k$. The log measure assertion follows either by multiplying the absolute height by the degree or by using the minimal polynomial $P_\alpha(X^k)$.

Consequently (5) applies at every sufficiently large multiple of $d$ with this same $H$. Taking $\beta$ arbitrarily close to the infimum gives the upper side of (3). Such units of log measure below $0.35$ exist, for example the real root of $X^3-X-1$. Finally [the ordinary binary comparison](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts) gives the asserted equivalence with the original exponential subset-sum question.

## The finite sumset and the minors of a matrix

For a retained input with $H\le0.35$ we necessarily have $d=n$. Otherwise the coefficient bound on $P$ would give a collision inside the proper box. Also $\alpha$ is a unit. Let $T$ be the integral matrix of multiplication by $\alpha$ in the power basis. For a matrix $U$ let $V(U)$ be the sum of the absolute values of **all** its square minors, including one for the empty minor. For some absolute $c>0$,

~~~math
 \boxed{\displaystyle
       \ln\frac{|A+x^r A|}{|A|}
              =\ln V(T^r)+O(e^{-c n^2}),\qquad r=n^3+n .}            \tag{6}
~~~

In particular

~~~math
   \ln\frac{|A+x^r A|}{|A|}
     \ge rH+\sum_\sigma \ln\left(1+e^{-r|\ln|\sigma\alpha||}\right)
                                                -O(e^{-c n^2}).       \tag{7}
~~~

Each conjugate on the unit circle contributes $\ln 2$ in addition to the height term.

Here is the rounding detail needed for (6). Write $K=[-1/2,1/2]^n$ in power coordinates and $U=T^r$. Every real vector can be rounded to an integral one with error $w$ satisfying

~~~math
           \max(\|w\|_\infty,\|Uw\|_\infty)
                \le L=\exp(rH/n+O(n\ln n)).
~~~

Indeed in the embedding space of $\mathbb Z[\alpha]$ find a nonzero $\eta$ in that order with

~~~math
              |\sigma\eta|\le 10\sqrt n\,e^{H+rH/n}R_\sigma^{-r}
                              \quad\text{for all }\sigma .
~~~

The box with half these radii has volume greater than the lattice covolume. In real coordinates using one complex plane per conjugate pair, intervals and disks give volume at least $`(5\sqrt n\,e^H)^n`$ after cancellation of $e^{rH}$. The covolume is at most $n^{n/2}e^{(n-1)H}$ by Hadamard on the embedding rows. Two points differing by a nonzero lattice vector therefore exist by averaging over a cell. The $n$ integral elements $\eta\alpha^j$, $0\le j<n$, form a basis over the reals. Before and after multiplication by $\alpha^r$ their embedding coordinates are bounded by $`10\sqrt n\, e^{nH+rH/n}`$. The inverse of the full complex embedding matrix has entries at most $\exp(O(n\ln n))$ by the same row estimate on cofactors and the absolute determinant at least one, since its square up to sign is the discriminant. Rounding the coefficients in this real basis proves the error estimate. In particular $L/B\le e^{-c_1 n^2}$ for some $c_1>0$.

Translate each digit cube to an integral cube centered within $1/2$ of zero per coordinate. Its integral points contain $(B-2)K\cap\mathbb Z^n$ and lie in $BK$. Every integral point of $(B-2-2L)(K+UK)$ belongs to the sum of these two translated cubes with the second acted on by $U$. Indeed write the point as $a+Ub$ with $a,b$ in $(B-2-2L)K$. Round $b$ by the preceding rule and compensate the first entry by $U$ times the rounding error. Both entries are now integral within the allowed bounds.

A unit cell about each integral point gives the upper volume bound $`(B+1)^n\mathop{\mathrm{vol}}(K+UK)`$. These cells cover $(B-3-2L)(K+UK)$ for the lower bound by the same inclusion. The volume of $K+UK$ is $V(U)$, since the volume of a sum of segments is the sum of the absolute determinants over selections of $n$ generators. This formula follows by adding one segment at a time, using its length times the projected volume for the increment and inducting in dimension. Selecting columns from $[I,U]$ gives the indicated minors. Taking logs proves (6).

On the $`j`$th exterior power the absolute entry sum of $U$ in the induced basis is the sum of absolute minors of order $j$. It dominates the sum of the moduli of the eigenvalues there. Indeed triangularize unitarily and take the trace after multiplying by diagonal phases that align its diagonal entries. In the original basis this is the trace against a unitary matrix, each of whose entries has modulus at most one. Summing over $j$ gives $V(T^r)\ge\prod_\sigma(1+|\sigma\alpha|^r)$, proving (7).

In particular for large $n$ one even has $`e_n\ge H_*/\ln 2`$ with no negative error. For $H>0.35$ use (4) and $`H_*<0.35`$. Otherwise the extra $nH$ in $rH$ absorbs the exponentially small error by the degree-dependent bound. The exact count of minors still requires a degree-independent lower exponent to prove (2).
