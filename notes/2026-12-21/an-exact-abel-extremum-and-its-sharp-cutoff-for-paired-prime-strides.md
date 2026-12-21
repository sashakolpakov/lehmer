# An exact Abel extremum and its sharp cutoff for paired prime strides

## Two counts per pair

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $v=\lfloor\ln n\rfloor$ and $x\in\mathbb F_p^\times$ of order at least $n$. Use the ordinary binary counts

~~~math
   S_w(y)=\left\{\sum_{i=0}^{w-1} b_i y^i:b_i\in\{0,1\}\right\},
   \qquad b_w(y)=\min\left(1,\frac{68}{w}\log_2 |S_w(y)|\right).
~~~

Partition the primes, in their usual order, into pairs $(r,q)=(2,3),(5,7),(11,13),\ldots$. Define

~~~math
     D_{p,x}(r)=
        \begin{cases}
          b_n(x^r)-b_v(x^{q^2}) & q\le v,
          \\ 0 & q>v .
        \end{cases}                                                   \tag{1}
~~~

This changes the [earlier consecutive-integer test](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#a-signed-abel-test-at-minus-one). The short count uses the square of the larger prime. This choice will force a full factor $q$ in one common degree whenever the difference is positive.

For nonnegative summable weights $w_r$ on the first members of the pairs let

~~~math
          F_n(w)=\max_{p,x}\sum_r w_r D_{p,x}(r),
           \qquad F(w)=\lim_{n\to\infty} F_n(w).
~~~

Take the maximum over the stated $n$-bit inputs **after** summing. We prove that the limit exists. Define

~~~math
  \begin{aligned}
     Z(z)&=\sum_r (\ln r)z^r,\qquad
        B(T)=\frac{F\big((\ln r)e^{-r/T}\big)}{Z(e^{-1/T})},
     \\ C(T)&=\frac{F\big((\ln r)\mathbf 1_{\{r\le T\}}\big)}
                       {\sum_{r\le T}\ln r}\qquad (T\ge2).
  \end{aligned}
~~~

Thus $B$ uses Abel weights and $C$ uses a sharp cutoff. In the weight arguments of $F$, the expression displayed is the weight at index $r$.

## The alternatives

Write $H(\alpha)=\ln M(\alpha)$ for log Mahler measure, $h$ for its infimum on nontorsion algebraic units, $u=(\ln2)/68$ and $\lambda=\min(1,h/u)$. The [ordinary growth criterion](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test) identifies $h>0$ with a uniform positive exponential rate for $|S_n(x)|$.

**Theorem.** For both families of weights above, for all sufficiently large $T$,

~~~math
 \boxed{\displaystyle
     F(w)=\max_{\lambda\le s\le1}
                  \sum_r w_r\big(\min(1,rs)-s\big).}                  \tag{2}
~~~

If $h=0$, (2) holds for **every** nonnegative summable family, at every scale. In particular,

~~~math
 \begin{array}{c|cc}
        & 1-B(T) & 1-C(T)\\ \hline
  h>0 & \lambda+O_h(1/T) & \lambda+O_h(1/T)
  \\ h=0 & (\sqrt2+o(1))/\sqrt T & (\sqrt2+o(1))/\sqrt T .
 \end{array}                                                         \tag{3}
~~~

There is also a qualitative distinction. The optimal normalized Abel value as a function of $z=e^{-1/T}$ is real analytic on an interval ending at one if $h>0$. If $h=0$ it has infinitely many explicitly located corners accumulating at one. A [test using just two pairs](#a-test-using-just-two-pairs) detects the same distinction with three integer weight choices.

For an individual multiplier, [the Abel deficit determines the sharp deficit](#a-tauberian-conclusion-for-the-same-multiplier) at the extremal constant. In the other direction [the optimal discrepancy](#the-reverse-implication-and-the-optimal-signed-bound) for orders greater than $p^{1/3}$ is $2(1-\lambda)/\mathrm e$ in the iterated limit.

These results do not decide which alternative holds. In particular the universal lower bound on the deficit of order $T^{-1/2}$ is consistent with failure of uniform growth. A strict improvement of its leading constant on any unbounded sequence would suffice.

## A common bound by partitioning a word

For any tested $r$ and any tested second prime $q'$, pad the powers at stride $r$ to a word of length $rn$ at stride one. Split the positions by their residue modulo $(q')^2$. Partition each resulting list into blocks of length $v$, allowing a shorter last block. A block contributes a dilate of a subset of $S_v(x^{(q')^2})$. There are at most $rn/v+(q')^2$ blocks. Thus if the minimum short reading is $s<1$,

~~~math
           b_n(x^r)\le\min(1,rs)+v^3/n .
~~~

If every short reading is one there is no positive difference. This already bounds the large-$`n`$ extremum by the right side of (2) with left endpoint zero. The inverse theorem bounds $s$ below by $\lambda$. We next give a common algebraic description, including the finite restrictions on positive differences.

## A simultaneous lift at every prime

Write $c(t)=\min(1,t/u)$ and use the same definitions of $S_w,b_w$ over a number field. For a nontorsion unit $\gamma$ of degree $d_\gamma$ one has

~~~math
  c(H(\gamma))\le b_w(\gamma)
       \le c(H(\gamma))+\frac{d_\gamma\ln(5w)}{uw}.                    \tag{4}
~~~

In the lower bound, whenever $b_w(\gamma)<1$ we can add $0.38d_\gamma/(uw)$ on the left. This is the [characteristic-zero inverse estimate](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-precise-measure-cutoff). For the upper bound pack the sums in their embeddings. Each real coordinate or real and imaginary part at $\sigma$ has absolute value at most $w\max(1,|\sigma\gamma|^w)$. Divide each interval into pieces of length at most $1/2$. Two distinct sums in one box would have a nonzero integral difference with absolute norm below one. Counting the boxes gives (4), using one conjugate per complex pair and two coordinates for that pair.

Suppose some tested short reading at $q_0$ is below one. The order of $x^{q_0^2}$ is at least $n/v^2\ge v$ for large $n$. The [inverse theorem at every prime](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit $\beta$ reducing to $x^{q_0^2}$ with degree at most $v/40$ and $H(\beta)<u$. If $P$ is its minimal polynomial, choose an irreducible factor of $P(X^{q_0^2})$ vanishing at $x$ modulo $p$. A root $\alpha$ of that factor has a reduction to $x$ on $\mathbb Z[\alpha]$ and satisfies

~~~math
    d=[\mathbb Q(\alpha):\mathbb Q]\le v^3/40,\qquad H(\alpha)\le H(\beta)\lt u .
~~~

Indeed $H(\alpha^j)=j H(\alpha)/e_j$ with $e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]\le j$, by counting conjugates with multiplicity.

For every $j\le v^2$, reduction preserves **all** equalities and inequalities between binary words at $\alpha^j$ of length at most $\lfloor n/v^2\rfloor$. Any nonzero difference has log absolute norm in $\mathbb Q(\alpha)$ at most

~~~math
             d\ln n + j\lfloor n/v^2\rfloor H(\alpha)
                   \le o(n)+nu <\ln p .
~~~

A difference disappearing in the power order modulo the chosen place would have norm divisible by $p$, by the determinant of multiplication. In particular every short reading equals its native counterpart. For the long readings reduction can only decrease the count. Consequently, simultaneously,

~~~math
 \begin{aligned}
       b_v(x^{q^2})&\ge c(H(\alpha^{q^2})),
       \\ b_n(x^r)&\le c(H(\alpha^r))+\frac{d\ln(5n)}{un}.
 \end{aligned}                                                       \tag{5}
~~~

## The limiting maximum

For every nonnegative summable family there is the exact formula

~~~math
  F(w)=\sup_\alpha\sum_r w_r
      \big(c(H(\alpha^r))-c(H(\alpha^{q^2}))\big),                      \tag{6}
~~~

over nontorsion units. The right side is at least zero by taking a unit of measure above the cutoff, since powering never decreases $H$. For the upper bound use (5), with error $o(1)\sum w_r$ and a missing tail bounded by $\sum_{q>v} w_r$. The case of all short readings equal to one contributes at most zero.

For the reverse bound, fix $\alpha$ and first keep a finite list of pairs. A positive proportion of the primes at every sufficiently large bit length have a reduction $x$ of $\alpha$ of order greater than $p^{1/3}$ by the [fixed-field prime ideal theorem and order estimate](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset). The short counts transfer by the norm bound with fixed data. For each long reading at $\alpha^r$, follow the native counts through length $n$, stopping earlier if the count exceeds $2^{n/68}$. At that stop or endpoint choose a representative word per sum. There are at most $2\cdot 2^{n/68}$ representatives and each nonzero difference has log absolute norm $O_{\alpha,r}(n)$. Excluding their prime divisors costs at most $2^{n/34+o(n)}$ primes for the entire fixed list.

At any remaining reduction the stopped words stay distinct. If the cutoff was passed, padding preserves saturation of the clipped reading. Otherwise the entire count transfers. Now (4) gives convergence to all the desired values. Let the tail weight tend to zero to obtain (6), proving existence of the limit. The same limit holds after deleting any proportion tending to zero of the primes, even if we also require order greater than $p^{1/3}$.

For every unit in (6), put $s=c(H(\alpha))\ge\lambda$. Since $1\le e_j\le j$,

~~~math
               c(H(\alpha^r))\le\min(1,rs),\qquad
               c(H(\alpha^{q^2}))\ge s .
~~~

This proves the upper half of (2).

## Attaining the scalar bound on an entire list

Choose a unit $\theta$ minimizing positive log measure up to some degree cutoff and having least degree among the minimizers. As the cutoff grows these measures $H_0$ tend to $h$. By the [minimality argument for powers and radicals](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation), every positive power of $\theta$ generates $K=\mathbb Q(\theta)$, and $X^m-\theta$ is irreducible over $K$ for every $m\ge1$.

Fix finitely many pairs and let $m$ be the product of their $q^2$. Choose $k\ge1$ coprime to $m$ and put $\alpha^m=\theta^k$. Then $[\mathbb Q(\alpha):K]=m$ by Bézout. More generally, for $g=\gcd(j,m)$ we have $\mathbb Q(\alpha^j)=K(\alpha^g)$, since $(\alpha^j)^m$ generates $K$. The degree of this field over $K$ is $m/g$ by the same radical argument. Hence

~~~math
          H(\alpha^j)=\frac{jkH_0}{\gcd(j,m)},\qquad
          H(\alpha^r)=rkH_0,\qquad H(\alpha^{q^2})=kH_0 .             \tag{7}
~~~

Disjointness of the two lists of prime factors is essential here.

If $h=0$, choose $k\equiv1\bmod m$ with $kH_0\to su$ for any prescribed $s\in[0,1]$. The spacing $mH_0$ tends to zero for each fixed list. Equation (7) attains the scalar expression in the limit on that list. For the infinite family the omitted tail is bounded in absolute value by its total weight. If $h>0$, taking $k=1$ gives the scalar expression at $s=\lambda$ by the same argument.

For $\lambda>0$ the scalar expression is nonincreasing on $[\lambda,1]$ whenever

~~~math
               \sum_{r<1/\lambda} r w_r \le \sum_r w_r .             \tag{8}
~~~

Indeed the left side bounds the slope of the positive part $\sum w_r\min(1,rs)$ throughout this interval. For the two families in the theorem the left side stays bounded and the right side tends to infinity. This finishes (2).

## Why the two deficits agree

Let $W=\sum_r w_r$. The deficit of the normalized scalar expression at $s$ is

~~~math
        E_T(s)=s+\frac1W\sum_r w_r(1-rs)_+ .                           \tag{9}
~~~

The [prime number theorem for the sum of log primes](https://alexkontorovich.github.io/PrimeNumberTheoremAnd/blueprint/corollaries-chapter.html) gives

~~~math
             A(X)=\sum_{r\le X}\ln r\sim X/2,\qquad W\sim T/2
~~~

in both cases. Indeed in a complete list of pairs the difference of the two log sums is at most $\ln X$ by telescoping successive increases. An incomplete pair costs at most another $\ln X$. For the exponential weights integrate $A(t)e^{-t/T}/T$ on the positive half-line.

If $h>0$, take $s=\lambda$ and the correction in (9) is $O_h(1/T)$. In the remaining calculation minimize over $[0,1]$. Uniformly for $s=y/\sqrt T$ with $y$ in a fixed compact subinterval of $(0,\infty)$,

~~~math
        \sum_r w_r(1-rs)_+
            =(1+o(1))s\int_0^{1/s} A(t)\,dt
            =\frac{1+o(1)}{4s}.                                      \tag{10}
~~~

On the support $r\le 1/s$ the exponential factor is $1+o(1)$ and the sharp cutoff has no effect. Thus $\sqrt T E_T(y/\sqrt T)\to y+1/(2y)$ uniformly there.

Every minimizer lies in such a compact scaled interval for large $T$. Indeed the trial $y=1$ gives an upper bound $2/\sqrt T$ on the minimum and $E_T(s)\ge s$. In the opposite direction the sum over $r\le\min(T,1/(2s))$ alone gives $E_T(s)\gg\min(1,1/(Ts))$ in this range, with $E_T(0)=1$. The minimum of the limiting function is $\sqrt2$, uniquely at $y=1/\sqrt2$. This proves (3) and shows that even an additive $o(1/\sqrt T)$ error from the unrestricted minimum forces $s\sqrt{2T}\to1$.

The distinction between the two scales of primes matters. The total weight comes from strides of order $T$. The entire correction to $s$ at a minimizer comes from strides at most $(1+o(1))\sqrt{2T}$. The two weight functions agree to relative error $o(1)$ on this shorter interval. This is why the leading constant survives a sharp cutoff.

## The transition radii

Write $r_1<r_2<\cdots$ for the first members of the pairs. For each $i\ge1$ let $z_i$ be the solution in $(0,1)$ of

~~~math
       \sum_{j\le i}(r_j-1)(\ln r_j)z^{r_j}
                   =\sum_{j>i}(\ln r_j)z^{r_j}.                      \tag{11}
~~~

The ratio of right to left increases strictly from zero to infinity, with strictly positive derivative. Its logarithmic derivative times $z$ is the difference of weighted means of the exponents on the two sides. Thus the solutions are simple and unique. Increasing $i$ moves a term across and increases the left side, so $z_i$ strictly increases. For fixed $z<1$ the right side tends to zero, proving $z_i\to1$.

Let $f(z)=F((\ln r)z^r)/Z(z)$. For $h>0$ we have near one

~~~math
         f(z)=1-\lambda-
          \frac{\sum_{r<1/\lambda} (1-r\lambda)(\ln r) z^r}{Z(z)} .
~~~

This function is real analytic there. For $h=0$, the slope in $s$ of the unnormalized scalar expression on $(1/r_{i+1},1/r_i)$ is the left side of (11) minus its right side. At $z_i$ the entire closed interval maximizes by concavity. Just below $z_i$ the unique maximizer is $1/r_i$, and just above it is $1/r_{i+1}$, since the slopes in the two neighboring intervals are strictly of opposite sign at $z_i$.

The difference of the two endpoint values is the slope times the interval length. The simple zero in (11) therefore gives unequal one-sided derivatives of $f$ at $z_i$. By (10) at $s=1/r_i$ and $T=-1/\ln z_i$,

~~~math
                         (1-z_i)r_i^2\longrightarrow 2 .
~~~

In particular differentiability at **one** of the prescribed $z_i$ would suffice for uniform growth. A positive gap gives differentiability at all sufficiently late ones. The corners here concern the maximum over all inputs taken after weighting. An individual finite generating polynomial is analytic everywhere.

## A test using just two pairs

Choose two first primes $a<b$ from the list with $b\ge2a$. Let

~~~math
          G_n(t)=\max_{p,x}\big(D_{p,x}(a)+t D_{p,x}(b)\big),
       \qquad K_n=G_n(0)+G_n(2a-2)-2G_n(a-1).
~~~

Then $K_n\ge0$ by convexity. The alternatives give

~~~math
 \boxed{\displaystyle
  \lim_{n\to\infty} K_n =
     \begin{cases}
        (a-1)(1/a-1/b)\ge 1/4 & h=0,\ \text{every such pair},
        \\ 0 & h>0,\ a\ge 1/\lambda .
     \end{cases}}                                                     \tag{12}
~~~

Indeed when $h=0$, on $[1/b,1/a]$ the scalar objective is $(a-1)s+t(1-s)$, increasing to the left of this interval and decreasing to its right. It switches endpoints at $t=a-1$. Substitution gives (12). When $a\lambda\ge1$ the value at $\lambda$ attains $(1+t)(1-\lambda)$, the upper bound for every $t\ge0$.

Thus a strict upper bound below $(a-1)(1/a-1/b)$ for the limiting convexity difference of even one choice of $a,b$ suffices. For instance $a=2,b=5$ gives the threshold $3/10$. This is a sufficient test at that particular pair. The equivalence uses the freedom to choose the pair.

## How many positive differences can coexist

The next estimates are unconditional and hold at every sufficiently large prime. For one input let $J$ be the set of second primes $q$ for which $D_{p,x}(r)>0$. If $J$ is nonempty, take the simultaneous lift in (5). Write $m=\prod_{q\in J} q$. We claim

~~~math
    \boxed{\displaystyle
       m\mid d,\qquad
       \prod_{q\in J} q(q-1)\le d,\qquad
       \prod_{q\in J\setminus\{q_0\}} q(q-1)\le v/40
                                     \quad(q_0\in J).}                \tag{13}
~~~

First, for $q\in J$ the short reading is strictly below one. With $\delta_q=[\mathbb Q(\alpha^{q^2}):\mathbb Q]$ we have

~~~math
   u b_v(x^{q^2})\ge H(\alpha^{q^2})+0.38\delta_q/v,\qquad
   u b_n(x^r)\le r H(\alpha)+d\ln(5n)/n .
~~~

Since $d\le q^2\delta_q$ and $v^3\ln(5n)/n\to0$, the second error is smaller than the first. Positivity implies

~~~math
         \frac{q^2}{e_{q^2}}H(\alpha)=H(\alpha^{q^2})\lt rH(\alpha),
                 \qquad e_{q^2}>q^2/r>q.                            \tag{14}
~~~

Write $e_j(\gamma)=[\mathbb Q(\gamma):\mathbb Q(\gamma^j)]$. The two factors of $e_{q^2}=e_q(\alpha)e_q(\alpha^q)$ are at most $q$, so both exceed one. In fact

~~~math
                 e_q(\alpha)=q,\qquad e_q(\alpha^q)>1.               \tag{15}
~~~

Here is a short norm argument for the first equality. Whenever $1<e_q(\gamma)<q$, the relative norm $a$ down to $\mathbb Q(\gamma^q)$ satisfies $a^q=(\gamma^q)^{e_q(\gamma)}$. Bézout produces a $q$-th root of $\gamma^q$ in this smaller field. Its quotient by $\gamma$ is a primitive $q$-th root of unity, so $\mathbb Q(\gamma)$ contains all such roots.

If $e_q(\alpha)<q$, put $\beta=\alpha^q$. We have $\beta=y^q$ for $y\in\mathbb Q(\beta)$. If $e_q(\beta)<q$, then $\mathbb Q(\beta)$ contains all $q$-th roots of unity by the same argument, hence also $\alpha$, a contradiction. If $e_q(\beta)=q$, the polynomial $X^q-\beta^q$ is irreducible over $K=\mathbb Q(\beta^q)$. Taking norms down to $K$ gives $N(y)^q=N(\beta)=\beta^q$ since $q$ is odd, again a contradiction.

Now combine the restrictions. If $e_\ell(\gamma)=\ell$ for a prime $\ell$, all $\ell$ rotations of $\gamma$ by $\ell$-th roots of unity are conjugates. For $j$ coprime to $\ell$ the rotations remain distinct after taking $j$-th powers, so $e_\ell(\gamma^j)=\ell$. Counting the relative degrees down to $\mathbb Q(\gamma^{j\ell})$ in the two orders gives $e_j(\gamma^\ell)=e_j(\gamma)$.

We can therefore remove all the first factors $q$ by replacing $\alpha$ by $\alpha^m$. The degree becomes $d/m$ and each remaining $e_q(\alpha^m)$ equals $e_q(\alpha^q)>1$. Partition $J$ into $J_f$ where this last degree is $q$ and $J_t$ where it lies strictly between one and $q$. Remove the full factors again for $J_f$, giving $\eta=\alpha^{m\prod_{q\in J_f}q}$. For each $q\in J_t$ we still have $1<e_q(\eta)<q$. Hence $\mathbb Q(\eta)$ contains all $q$-th roots of unity for these primes simultaneously. The degree of the resulting cyclotomic field gives

~~~math
              m\prod_{q\in J_f}q\prod_{q\in J_t}(q-1)\ \mid\ d .
~~~

For $q_0\in J_f$ divide by $e_{q_0^2}=q_0^2$. For $q_0\in J_t$ divide by $e_{q_0^2}\le q_0(q_0-1)$. The resulting degree $\delta_{q_0}$ is at most $v/40$. Indeed in the reduction argument for (4) the recurring minimal polynomial has degree at most $v/40$ by the finite inverse theorem. This proves (13).

There is a consequence entirely in the prime cycle. For every $1\le j\le v^2$ coprime to $m$ and $tm\le\lfloor n/v^2\rfloor$, one has

~~~math
                    |S_{tm}(x^j)|=|S_t(x^{jm})|^m .                  \tag{16}
~~~

Indeed the full factors in (15) give $e_m(\alpha^j)=m$ by the coprimality argument. Splitting the positions modulo $m$ gives independent coefficient directions over $\mathbb Q(\alpha^{jm})$. The count factors there, and the reduction preserves the whole word. The shorter sum on the right embeds in the same word by filling the other positions with zeros.

## A strict deficit at every finite width

For any fixed first prime $r$, the finite endpoint is separated from its scalar upper bound. Uniformly in the inputs as $n\to\infty$,

~~~math
      1-1/r-D_{p,x}(r)\ \ge
        \ \left(\frac{0.38}{u}-o_r(1)\right)
                        \frac{\log_2\ln v}{v}.
~~~

It suffices to consider positive differences. Put $\gamma=\alpha^{q^2}$ in the simultaneous lift, $\delta=\deg\gamma$ and $s=H(\gamma)/u<1$. We have $d\le q^2\delta$ and $H(\alpha)\le H(\gamma)$. The two bounds preceding (14) give

~~~math
     1-1/r-D_{p,x}(r)\ge
        |s-1/r|+\left(0.38-o_r(1)\right)\frac{\delta}{uv}.
~~~

Indeed the scalar function $\min(1,rs)-s$ has slopes $r-1$ and $-1$ on opposite sides of $1/r$.

Now $M=M(\gamma)$ is, up to sign, the product of the conjugates outside the unit circle. Hence $M$ is an algebraic unit of degree at most $2^\delta$, and all its conjugates have modulus at most $M$. In particular $M^{68r}-2$ is a nonzero algebraic integer. Its conjugates have modulus at most $2^r+2$ since $M^{68r}=2^{rs}$ and $s<1$. The integral norm and the mean value theorem give

~~~math
        |s-1/r|\ge
         \frac{(2^r+2)^{-2^\delta}}{r\,2^r\ln 2}.
~~~

If $\delta\le\log_2\ln v-C_r$ for a sufficiently large fixed $C_r$, this is at least a positive constant depending on $r$ times $v^{-1/2}$. Otherwise the degree term gives the asserted bound. For $h=0$, (2) with just this one pair would give limiting maximum $1-1/r$. The explicit finite deficit tends to zero and therefore leaves this possibility open.

## A restriction on simultaneous limits

Write $B_n(T)$ and $C_n(T)$ for the normalized expressions at finite $n$, using the same denominators as for $B(T)$ and $C(T)$. As $n,T\to\infty$ jointly,

~~~math
          B_n(T)\le 1-\exp(-\ln v/T)+o(1),                          \tag{17}
~~~

~~~math
        1-B_n(T)=O(T^{-1/2})
             \quad\Longrightarrow\quad
           \ln v\ge (1/2-o(1))T\ln T .                               \tag{18}
~~~

In particular (18) is a restriction on $\ln\ln n$. The limiting extremum (3) takes $n$ to infinity first.

For (17), take a maximizing input and discard nonpositive terms. If $J$ is empty the bound holds immediately. Otherwise omit one prime of $J$ at normalized cost $O(\ln(2T)/T)$, using $\sup_{r\ge2}(\ln r)e^{-r/T}\ll\ln(2T)$. For the rest, $q(q-1)\ge r^2$ and (13) give a budget of at most $(\ln v)/2$ in total $\ln r$ weight. Their cumulative log weight through $t$ is at most $\min(A(t),(\ln v)/2)$. Integrate against $e^{-t/T}/T$ and divide by $Z(e^{-1/T})\sim T/2$. Replacing $A(t)$ by $t/2$ costs $o(1)$ uniformly in the budget since $A(t)=t/2+o(t)$ and the minimum is Lipschitz. The resulting integral gives (17).

For (18) fix $0<c<1/2$ and put $X=cT\ln T$. Every pair missing from $J$ contributes its entire weight or more to the unnormalized deficit, including pairs outside the truncation in (1). Since $e^{-r/T}\ge T^{-c}$ through $X$, the missing log weight there is $O(T^{1/2+c})=o(X)$. The retained weight through $X$ is therefore $(1/2+o(1))X$. Omitting one of these primes costs at most $\ln X$. The same budget gives $\ln v\ge(1-o(1))X$. Let $c$ increase to $1/2$.

For a sharp cutoff the corresponding necessary condition for $1-C_n(T)=o(1)$ is $\ln v\ge(1-o(1))T$, by applying the same budget through $T$. Neither restriction excludes the iterated limits in (3). The unresolved step is a deficit that persists after allowing arbitrarily long words at each fixed scale.

## A Tauberian conclusion for the same multiplier

Let $B_{p,x}(T)$ and $C_{p,x}(T)$ denote the two normalized averages before maximization. Consider any sequence of individual inputs with $n,T\to\infty$. There is a one-sided implication at the leading constant, valid for every fixed $a>0$,

~~~math
 \boxed{\displaystyle
    \sqrt T\big(1-B_{p,x}(T)\big)\longrightarrow\sqrt2
       \ \Longrightarrow
    \ \sqrt T\big(1-C_{p,x}(aT)\big)\longrightarrow
                                \frac{1+1/a}{\sqrt2}.}               \tag{19}
~~~

In particular the same input is asymptotically optimal for the sharp cutoff at $T$. The proof uses positivity of a remainder after subtracting an explicit function of the stride.

Take $s$ equal to the least short reading among the tested pairs. For sufficiently large $n$ the elementary comparison improves to the exact bound

~~~math
        R_r=\min(1,rs)-s-D_{p,x}(r)\ge0
                       \qquad\text{for every first prime }r.         \tag{20}
~~~

This holds outside the truncation since $D=0$ there and is immediate if $s=1$. Otherwise use the lift from a minimizing short reading. By (4) we have $us\ge H(\alpha)+0.38d/v^3$. For every tested $r$ this pays for the entire error $d\ln(5n)/n$ in the upper bound for $u b_n(x^r)$. Hence $b_n(x^r)\le\min(1,rs)$ as claimed.

The Abel deficit is exactly (9) plus the normalized Abel sum of $R_r$. By (10) and uniqueness of the scaled minimizer, the hypothesis of (19) implies

~~~math
        s\sqrt{2T}\to1,\qquad
             \sum_r(\ln r)e^{-r/T}R_r=o(\sqrt T).
~~~

Consequently $\sum_{r\le aT}(\ln r)R_r=o(\sqrt T)$ by multiplying the last bound by $e^a$. For the cutoff $aT$, the two terms of (9) are $s$ and $(1+o(1))/(2aTs)$ by (10). This proves (19).

There is a useful way to see the two contributions. For each continuous compactly supported function $g$ on $[0,\infty)$ the same hypothesis gives

~~~math
 \frac1{\sqrt T}\sum_r(\ln r)(1-D_{p,x}(r))g(r/T)
      \longrightarrow \frac{1}{2\sqrt2}
                  \left(g(0)+\int_0^\infty g(y)\,dy\right).           \tag{21}
~~~

Indeed the constant $s$ contributes the integral by the prime number theorem. The term $(1-rs)_+$ is supported on $r=O(\sqrt T)$ and contributes the point mass at zero by (10). The remainder vanishes by positivity on every compact interval. This identifies the part that would be lost by estimating only strides comparable to $T$.

## The reverse implication and the optimal signed bound

For this section restrict to orders greater than $p^{1/3}$. All tested powers then have order at least $n$ for large $n$. By the finite inverse theorem both readings in every tested pair lie in $[\lambda,1]$.

Take real weights $w_r(T)$ with $\sum_r|w_r(T)|=1$ such that for each fixed $R$ the absolute weight through $R$ tends to zero. Put $U_n(T)=\max_{p,x}\sum_r w_r(T)D_{p,x}(r)$ with this stronger order requirement. Then

~~~math
   \boxed{\displaystyle
      \lim_{T\to\infty}\liminf_{n\to\infty}U_n(T)
     =\lim_{T\to\infty}\limsup_{n\to\infty}U_n(T)=1-\lambda.}          \tag{22}
~~~

The upper bound is immediate from the two reading bounds. For the lower bound it suffices to prescribe **any pattern of signs** on a finite list with $r\ge R$. In (7) change the product $m$. Include $q^2$ for every desired positive sign and $r$ for every desired negative sign. No two pairs share a prime. In the formula for the two heights in units of $kH_0$ this gives

~~~math
  \left(\frac{H(\alpha^r)}{kH_0},
        \frac{H(\alpha^{q^2})}{kH_0}\right)
         =\begin{cases}
               (r,1) & \text{positive sign},
               \\ (1,q^2) & \text{negative sign}.
           \end{cases}
~~~

If $h=0$, let $kH_0/u$ approach $1/R$. Each signed difference then approaches $1-1/R$ in the desired direction. If $0<\lambda<1$, take $R\ge1/\lambda$ and let $H_0/u$ approach $\lambda$ with $k=1$, obtaining $1-\lambda$ in the desired direction. The case $\lambda=1$ is automatic. The fixed-list transfer used for (6) realizes the readings to arbitrary precision at every sufficiently large bit length. For each $T$ truncate to a finite list with arbitrarily small omitted tail before taking $n$ large. Then let $T$ grow and finally let $R$ grow. This proves (22).

Apply (22) to the difference of the two probability weights, normalized by its absolute sum. The prime number theorem gives

~~~math
 \sum_r (\ln r)\left|
     \frac{\mathbf1_{\{r\le T\}}}{A(T)}-\frac{e^{-r/T}}{Z(e^{-1/T})}
                    \right|
       \longrightarrow
     \int_0^\infty |\mathbf1_{\{y\le1\}}-e^{-y}|\,dy
       =\frac2{\mathrm e}.
~~~

On bounded scaled intervals this follows by step approximation, and partial summation bounds the tail uniformly. Therefore

~~~math
 \boxed{\displaystyle
      \lim_{T\to\infty}\limsup_{n\to\infty}
           \max_{p,x}|C_{p,x}(T)-B_{p,x}(T)|
                      =\frac2{\mathrm e}(1-\lambda).}               \tag{23}
~~~

The same holds with the inner lower limit. Thus **any fixed saving below $2/\mathrm e$ in this comparison** suffices for a positive gap. Both averages here use the same prime and multiplier.

Finally, if $h=0$ the reverse of (19) at $a=1$ can fail even at order one. For each large $T$ choose the positive sign through $r\le T$ and the negative sign on $T<r\le T^2$. Put $s=1/\sqrt{2T}$. Choose $|kH_0/u-s|<T^{-6}$ before taking $n$ large and realize the finite list to error at most $1/T$ per reading. This precision suffices since $r\le T^2$ and the second prime is at most $2T^2$ for large $T$ by the prime number theorem. The first range has differences $\min(1,rs)-s+O(1/T)$ and the second has $s-1+O(1/T)$. The Abel tail beyond $T^2$ tends to zero. Equations (9) and (10) for the sharp cutoff and the prime number theorem for the Abel weights now give

~~~math
         \sqrt T\big(1-C_{p,x}(T)\big)\to\sqrt2,\qquad
                         B_{p,x}(T)\to 1-2/\mathrm e .
~~~

Hence the reverse failure attains the largest possible limiting discrepancy. An unconditional saving in (23) remains open.
