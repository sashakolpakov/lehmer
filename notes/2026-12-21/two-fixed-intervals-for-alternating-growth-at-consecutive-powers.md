# Two fixed intervals for alternating growth at consecutive powers

## A question in one prime cycle

For an odd prime $p$ let $n=\lceil\log_2 p\rceil$. For $x\in\mathbb F_p^\times$, a stride $j\ge1$ and a width $w\ge1$ write

~~~math
   S_w(x^j)=\left\{\sum_{i=0}^{w-1} b_i x^{ji}:b_i\in\{0,1\}\right\},
       \qquad L_w(x^j)=\frac{\log_2 |S_w(x^j)|}{w}.
~~~

Use the two fixed intervals

~~~math
               I=\left[\frac1{512},\frac1{384}\right],
         \qquad 2I=\left[\frac1{256},\frac1{192}\right].
~~~

Here $2I$ denotes the interval with both endpoints doubled. Both measurements already certify exponential growth.

**Open question.** Does there exist one prime $r\ge1024$ for which, along an unbounded sequence of bit lengths, a proportion tending to one of the primes admit **no** $x$ of order greater than $p^{1/3}$ satisfying

~~~math
              L_n(x^{r-1})\in I,\qquad L_n(x^r)\in 2I\ ?             \tag{1}
~~~

**Theorem.** An affirmative answer is equivalent to a uniform positive exponential rate for ordinary binary sums $S_n(x)$ at every sufficiently large prime and every $x$ of order at least $n$.

The following version has no exceptional primes. Replace $n$ in (1) by the word length $w=\lfloor n/(\ln n)^2\rfloor$ and require absence at **every** prime at the selected bit lengths. This version is equivalent as well.

## The size of the largest possible jump

Let $h$ be the infimum of positive log Mahler measures of algebraic units, with natural logarithms. Outside at most $2^{(1/192+o(1))n}$ primes of bit length $n$, the following holds simultaneously for all primes $1024\le r\le n$ and all $x$ with $`\mathop{\mathrm{ord}}_p(x^r)\ge n`$.

If (1) holds, there is a nontorsion unit $\xi$ of degree at most $n/40$ with

~~~math
             \boxed{\displaystyle
                    0<\ln M(\xi)<\frac{\ln2}{192r}.}                \tag{2}
~~~

In particular, at all the remaining primes every such jump has

~~~math
           r\le\left(\frac{\ln2}{432}+o(1)\right)
                    \left(\frac{\ln n}{\ln\ln n}\right)^3           \tag{3}
~~~

by [Dobrowolski's bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2). Bounded degrees contribute a bounded $r$ by finiteness and the asymptotic lower bound for the log measure is eventually decreasing in the degree.

We will also show that **if $h=0$**, then for every sufficiently large fixed integer $R$, a positive proportion of primes at every sufficiently large bit length admit $\gg_R n$ distinct $x$ of order greater than $p^{1/3}$ with

~~~math
        L_n(x^j)\in
          \begin{cases}
              I  & j\text{ even},
              \\ 2I & j\text{ odd}
          \end{cases}
                \qquad(R\le j\le 5R/4).                             \tag{4}
~~~

The same band holds even for the individual gains
$\log_2(|S_{v+1}(x^j)|/|S_v(x^j)|)$ at every $n\le v<2n$. The constants may depend on $R$. In particular an upper bound on the lengths of such alternating intervals would suffice. We do not establish that bound.

## Comparing words by their common positions

Let $r$ be prime and $1\le q<r$. Write $y=x^q$, $z=x^r$, $w\le n$ and assume $`\mathop{\mathrm{ord}}_p(z)\ge w`$. Suppose $L_w(z)\le1/192$. The [inverse theorem at the original cutoff](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit $\beta$ reducing to $z$ of degree $d\le w/40$ and log measure

~~~math
           H\le (\ln2)L_w(z)-0.38d/w < (\ln2)/192 .
~~~

If $X^r-\beta$ is reducible over $K=\mathbb Q(\beta)$, the product $b$ of the roots of a proper factor of degree $0<k<r$ gives $b^r=\beta^k$. Since $(k,r)=1$, Bézout gives a unit $\xi\in K$ with $\xi^r=\beta$. It generates $K$ and $\ln M(\xi)=H/r$. This gives (2) with degree at most $w/40$.

Suppose then that $X^r-\beta$ is irreducible. Take $\alpha^r=\beta$. If $P$ is the minimal polynomial of $\beta$, then $P(X^r)$ is irreducible of degree $rd$ and vanishes at $x$ modulo $p$. The order $\mathbb Z[\alpha]$ thus has a reduction sending $\alpha$ to $x$. We claim that, provided reduction preserves the binary count at $\alpha^q$ through width $w$,

~~~math
        \boxed{\displaystyle
          L_w(z)\le\frac qr L_w(y)+1-\frac qr .}                    \tag{5}
~~~

For $j\ge0$ let $a(j)=\log_2 |S_j(\beta^q)|$ be computed in the number field, with $a(0)=0$, and extend by linear interpolation. The function is nondecreasing and $1$-Lipschitz since each extra bit at most doubles the count.

Split the $w$ powers of $\alpha^q$ into classes of positions modulo $r$. The class steps are $\beta^q$. The class multipliers $1,\alpha^q,\ldots,\alpha^{q(r-1)}$ are independent over $K$, since reduction of their exponents modulo $r$ permutes a basis up to nonzero factors from $K$. The log count is therefore $r a(w/r)$ exactly, including incomplete classes. The powers of $\beta$ split into classes modulo $q$ with the same class step. This time the product of the counts is an upper bound. Reduction can only decrease it. Thus

~~~math
       wL_w(y)=r a(w/r),\qquad
       wL_w(z)\le q a(w/q)
                     \le q a(w/r)+w(1-q/r).
~~~

This proves (5). With $q=r-1$, (1) requires a difference at least $1/768$, whereas (5) permits at most $1/r$. This is impossible for $r\ge1024$.

With widths matched exactly to the classes there is no rounding term. For $rm\le n$ and $`\mathop{\mathrm{ord}}_p(z)\ge qm`$, apply the inverse theorem at width $qm$ for $z$ with $L_{qm}(z)\le1/192$. In the irreducible case, provided reduction preserves the count at $\alpha^q$ through width $rm$, one has

~~~math
            |S_{rm}(y)|^q\ge |S_{qm}(z)|^r.                          \tag{6}
~~~

## Keeping the full word at almost every prime

Use all $P$ supplied by the inverse theorem with degree through $n/40$ and measure at most two. Their number is $\exp(O(n/\ln n))$ by the [bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md). Take all $r\le n$ and $1\le q<r$ for which $P(X^r)$ is irreducible, and fix one of its roots $\alpha$.

Follow the binary counts at $\alpha^q$ until width $n$ or until the count first exceeds $2^{n/384}$. At the stopped width it is at most $2\cdot 2^{n/384}$. Choose one representative word per sum. Exclude the prime divisors of the integer norms of the nonzero differences of pairs of these sums. Each log absolute norm is at most

~~~math
                       rd\ln n+qn\ln M(P),
~~~

since $M(P(X^r))=M(P)$. This costs polynomially many primes per pair. Over all choices, at most $2^{(1/192+o(1))n}$ primes are excluded. A merger under reduction at any root would force divisibility of the norm, by the determinant in the power order.

On the remaining primes a modular count at most $2^{n/384}$ at any width through $n$ must equal the native count at that width. Indeed all previous sets embed by padding, and a stop above the cutoff makes any later modular count exceed the cutoff too. This supplies exactly the hypothesis for (5) in (1) and proves (2).

At the shorter width $w=\lfloor n/(\ln n)^2\rfloor$ no sieve is needed for fixed $r$. Every nonzero difference has log absolute norm at most $rd\ln w+qw\ln M(P)=o(n)$ since $d\le w/40$. Thus it cannot vanish in reduction. This proves (2) there at every sufficiently large prime.

## How a vanishing infimum produces alternation

Assume $h=0$. Fix an integer $R\ge1024$. Choose a nontorsion unit $\theta$ with arbitrarily small positive log measure $H_0$, minimizing log measure up to its degree and of least degree among the minimizers. This is possible since bounded degree and bounded measure give a finite list of minimal polynomials. Write $F=\mathbb Q(\theta)$ and $D=[F:\mathbb Q]$. Two properties of this choice are useful.

* Every positive power of $\theta$ generates $F$. Indeed group the conjugates having a common $k$-th power, and multiply all members of each group. The groups have a common size by Galois transitivity. The products form a single orbit, possibly with repetitions. The sum of their positive log moduli with repetitions is $H_0$ because the moduli are equal within a group. A merger would thus give a unit of smaller degree and positive log measure at most $H_0$, a contradiction.
* For any $l\ge1$ the polynomial $X^l-\theta$ is irreducible over $F$. A proper factor of degree $0<f<l$ would give a unit in $F$ with $l$-th power $\theta^f$, by taking the product of its roots. The log measure of that unit is at most $fH_0/l$, again a contradiction.

Take $H_0$ so small that there is a positive odd integer $k$ with

~~~math
             \frac1{250}<\frac{Rk H_0}{\ln2}<\frac1{244}.
~~~

Let $\alpha^2=\theta^k$. Then $[F(\alpha):F]=2$, since $\theta^k$ being a square in $F$ would make $\theta$ a square by Bézout. For even $j$, $\alpha^j$ generates $F$. For odd $j$, its square generates $F$ and $\alpha$ can be recovered from $\alpha^j$ and $\alpha^2$. Thus, writing $H_j=\ln M(\alpha^j)$,

~~~math
        \frac{H_j}{\ln2}=
        \begin{cases}
          jkH_0/(2\ln2)& j\text{ even},
          \\ jkH_0/(\ln2)& j\text{ odd}.
        \end{cases}                                                  \tag{7}
~~~

At every $R\le j\le5R/4$, the odd formula lies strictly between $1/256$ and $1/192$, since $5/(4\cdot244)<1/192$. The even formula is half as large. This gives both intervals with room on each side.

For the fixed unit $\alpha^j$, let $a_j(m)=\log_2 |S_m(\alpha^j)|$. The [pointwise binary count estimate](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate) applies since $H_j<(\ln2)/192<\tfrac14\ln(49/48)$. Thus

~~~math
            a_j(m+1)-a_j(m)\longrightarrow H_j/\ln2,\qquad
                  a_j(m)/m\longrightarrow H_j/\ln2 .
~~~

For the count alone the second limit also follows directly from the [binary self-affine bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and norm packing. Choose $M$ so large that both quantities lie in the indicated open bands for every $m\ge M$ and every one of the finitely many $j$.

## Many multipliers on the same prime cycle

Let $w=n$ or $w=\lfloor n/(\ln n)^2\rfloor$. We will obtain $\gg_R w$ multipliers for each choice of width. Take integers

~~~math
               \frac{w}{2M}\le l\le\frac{w}{M}
~~~

coprime to $2k$ and to every $j$ in (4). Use $\gamma^l=\alpha$. Then $[F(\gamma):F]=2l$. Indeed $\gamma^{2l}=\theta^k$ and $(k,2l)=1$, so $F(\gamma)$ contains a $2l$-th root of $\theta$ by Bézout. Also $F\subseteq\mathbb Q(\gamma)$ since $\gamma^{2l}$ generates $F$. For each $j$, adjoining $\gamma^j$ to $\mathbb Q(\alpha)$ generates $\mathbb Q(\gamma)$ because $(j,l)=1$. Consequently the first $l$ powers of $\gamma^j$ are linearly independent over $\mathbb Q(\alpha)$, hence over $\mathbb Q(\alpha^j)$.

After linear interpolation, the native count at every integer width $v$ is therefore

~~~math
                  \log_2 |S_v(\gamma^j)|=l\,a_j(v/l).
~~~

For $w\le v\le2w$, its quotient by $v$ lies in the required interval. This follows from the endpoint inequalities for the interpolated function. Every one-step difference beginning at $w\le v<2w$ lies in the same interval, since all slopes on this range do. In fact consecutive differences are exactly equal within each block $ml\le v<(m+1)l$.

All these counts through $2w$ transfer at once outside a vanishing proportion of primes. Indeed the count at $2w$ is at most $2^{2w/192}$ for each $j,l$. For each pair of distinct values choose representative words. The log absolute norm of the difference in $\mathbb Q(\gamma)$ is at most $2lD\ln(2w)+2wj\ln M(\alpha)$ by taking the product over embeddings, using $\ln M(\gamma)=\ln M(\alpha)$. Excluding its prime divisors for all pairs and $j,l$ costs at most $2^{4n/192+o(n)}$ primes. The reduction is defined at every $x$ whose $l$-th power is a reduction of $\alpha$, by irreducibility of the minimal polynomial of $\alpha$ after substituting $X^l$.

Finally a positive proportion of primes have a reduction $y$ of $\alpha$ of order greater than $p^{1/3}$ and $\gg_R w$ of the displayed $l$ coprime to $p-1$ as well. This is the [fixed-field prime and coprimality argument](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset). In the small-prime exclusion there take the fixed cutoff larger than all prime factors of $2k$ and the chosen $j$. Count multiples up to $w/M$ in place of a fixed multiple of $n$. The same tail bound applies since $w\le n$ and the bounded inclusion-exclusion error is $o(w)$. At each of these primes take the unique $x$ with $x^l=y$. Its order is that of $y$ and the $x$ are distinct since the order exceeds $n$. This proves (4) and its shorter version.

## Consequences for the open question

If $h>0$, choose a prime $r\ge1024$ with $rh\ge(\ln2)/192$. Then (2) forbids (1) at all sufficiently large bit lengths outside the stated exceptional set, and forbids the short version everywhere. The order of $x^r$ is at least $`\mathop{\mathrm{ord}}_p(x)/r`$, which is enough here.

If $h=0$, for any proposed prime $r\ge1024$ take $R=r-1$ in (4). The required pair occurs on a positive proportion of the primes at every sufficiently large bit length. This disproves the exclusion at every such $r$ in this case.

Finally $h>0$ is equivalent to uniform exponential growth by the [ordinary growth criterion](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test). Thus the two fixed positive intervals suffice. Proving the exclusion for even one prime $r$ remains open.

## A signed Abel test at minus one

There is a test without asking for any specific pair to be absent. Only an upper bound on a single real value is needed at each radius. Use either row of the table.

| Binary width $w$ | Largest stride $N$ | Primes tested at bit length $n$ |
| --- | --- | --- |
| $\lfloor n/(\ln n)^2\rfloor$ | $\lfloor\ln n\rfloor$ | All |
| $n$ | $n$ | A proportion tending to one |

Clip the rates at the top of the second interval and normalize to $[0,1]$. Keep a pair only when its odd member is at or below the original inverse theorem cutoff. For $x$ of order greater than $p^{1/3}$ put

~~~math
 \begin{aligned}
      b_j &=\min(1,192L_w(x^j)),\qquad
         c_r=\mathbf 1_{\{L_w(x^r)\le1/68\}},
      \\ P_{p,x}(z)&=\sum_{\substack{3\le r\le N\\r\ {\rm prime}}}
               c_r(\ln r)\big(b_{r-1}z^{r-1}+b_r z^r\big),
      \\ B_{p,x}(T)&=-\frac1T P_{p,x}(-e^{-1/T})\qquad(T\ge2).
 \end{aligned}
~~~

The prime number theorem gives $\sum_{r\le X,\ r\ {\rm prime}}\ln r\sim X$. Take the maximum $B_n(T)$ over the indicated primes and multipliers. In the full-width row choose one set of primes as specified below. In the short row no selection is needed.

**If $h>0$**, for an absolute $C$, uniformly for sufficiently large $n$ and all $T\ge2$,

~~~math
                B_n(T)\le C\frac{1+h^{-1}+\ln T}{T}.                  \tag{8}
~~~

**If $h=0$**, for both rows, even after deleting any vanishing proportion of the primes at each bit length,

~~~math
 \boxed{\displaystyle
        \liminf_{T\to\infty}\liminf_{n\to\infty} B_n(T)
            \ \ge\ \frac25(1-e^{-5/4})^2\ >\ \frac15 .}            \tag{9}
~~~

Thus in the short row an upper bound of $1/5$ at arbitrarily large $T$, each at arbitrarily large bit lengths depending on $T$, suffices. In the full row the same assertion on a proportion tending to one of the primes suffices. The comparison is one-sided because the coefficients at the two parities have opposite signs after evaluation.

### Upper bound from an irreducible radical

Use the proof of (5) with the hypothesis $L_w(x^r)\le1/68$ and the corresponding bound $H<(\ln2)/68$. For each retained pair with $b_r>b_{r-1}$ and $rh\ge(\ln2)/68$, the radical must be irreducible. The order condition holds for all $r\le N$ at sufficiently large $n$.

For a retained pair with $b_r>b_{r-1}$, the smaller rate $L_w(x^{r-1})$ is below $1/192$. In the full row run the same sieve with stopping cutoff $2^{n/192}$, deleting at most $2^{(1/96+o(1))n}$ primes. This one deletion works for every $T$. In the short row, simultaneously for all $r\le\ln n$, the log norm is at most
$rw(\ln w)/40+rw(\ln2)/68<\ln p$ for large $n$. In either row (5) gives $b_r-b_{r-1}\le192/r$.

Put $\rho=e^{-1/T}$. Each retained pair contributes
$T^{-1}(\ln r)\rho^{r-1}(\rho b_r-b_{r-1})$.
Discard nonpositive terms in the upper bound. The primes below $(\ln2)/(68h)$ cost $O((1+h^{-1})/T)$ by the elementary bound $\sum_{r\le X,\ r\ {\rm prime}}\ln r\ll X$. The others cost $O((1+\ln T)/T)$ by partial summation against $\rho^{r-1}/r$. This proves (8).

### A lower bound with a computable integral

Fix $a>0$, take large $T$ and repeat the degree-minimizing construction before (7), now with $\alpha^2=\theta^k$ and

~~~math
                 k\ \text{odd},\qquad
                     192T k H_0/\ln2 = a_T,\qquad a_T\to a .
~~~

Such choices are possible by first making $H_0$ small compared with $1/T$, then choosing the closest positive odd $k$ to $a\ln2/(192 T H_0)$. Fix these data before sending $n$ to infinity.

For each fixed $D>3$ we can realize the following limits for all odd primes $r\le DT$ simultaneously, at a positive proportion of the primes as $n\to\infty$,

~~~math
        b_r\longrightarrow\min(1,a_T r/T),\qquad
        b_{r-1}\longrightarrow\min(1,a_T(r-1)/(2T)).               \tag{10}
~~~

Indeed take $x$ to be a reduction of $\alpha$ of order greater than $p^{1/3}$. For any fixed $j$ in this finite list, if $H_j<(\ln2)/68$, the native rate converges to $H_j/\ln2$ by self-affine growth and norm packing. If $H_j\ge(\ln2)/68$ the native rate is always at least $1/68$ by the [characteristic-zero consequence of the inverse theorem](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-precise-measure-cutoff). To see both cases in reduction, stop each list of powers upon first exceeding $2^{w/68}$ values or reaching width $w$. The norm sieve for differences at the stopping point excludes at most $2^{(1/34+o(1))n}$ primes since the field and all strides are fixed at this stage. Counts up to the cutoff agree and higher counts still exceed the cutoff. The fixed-field prime argument supplies the claimed proportion. This proves (10) by (7).

If $a_T r/T<192/68$, the gate $c_r$ is one eventually. For every other $r$ in (10), both limiting clipped rates are one for large $T$, since $192/68>2$. The lower limit of the paired contribution before its weight is then at least $\rho-1$, whether the pair is retained or omitted. In particular replacing the gate by one in the limiting finite sum gives a lower bound even at exact equality with the cutoff.

The entire tail $r>DT$ has absolute value $O((1+D)e^{-D})$ uniformly in $n,T$, by the same partial summation as in (8). On $r\le DT$ the difference of the limiting paired coefficients from

~~~math
                  f_a(r/T)=\min(1,ar/T)-\min(1,ar/(2T))
~~~

before the positive weight is $O_D(|a_T-a|+1/T)$ when we use the lower bound just described. The prime number theorem gives

~~~math
 \lim_{T\to\infty}\frac1T
     \sum_{\substack{3\le r\le DT\\ r\ {\rm prime}}}
                      (\ln r)e^{-(r-1)/T} f_a(r/T)
           = \int_0^D e^{-v} f_a(v)\,dv .
~~~

Indeed the normalized prime log weights on every fixed scaled subinterval tend to its length. Approximate the continuous integrand by step functions. The order of limits is important here. At each $T,D$ the positive prime proportion may be small, but survives deletion of any vanishing proportion before $T$ grows.

Sending $D$ to infinity yields a lower bound on the left of (9) of

~~~math
        \int_0^\infty e^{-v}
                   \big(\min(1,av)-\min(1,av/2)\big)\,dv
                    = \frac a2(1-e^{-1/a})^2 .
~~~

Use $`\int_0^\infty e^{-v}\min(1,av)\,dv=a(1-e^{-1/a})`$. Taking $a=4/5$ proves (9). For the strict comparison with $1/5$, the first five Taylor terms give $e^{5/4}>2+\sqrt2$.

### A finite restriction on the scale

In either row, (8) holds unconditionally with $h$ replaced by the minimum positive log measure through degree $\lfloor w/40\rfloor$. Indeed every failure of the irreducibility argument supplies a unit of at most that degree. Thus a value above $1/5$ at sufficiently large $T$ requires

~~~math
                     T\ll\left(\frac{\ln w}{\ln\ln w}\right)^3 .
~~~

The open problem is to bound such $T$ independently of the width. No estimate at a scale tending to infinity faster than this upper bound settles the iterated limit in (9).

## An exact derivative at a fixed interior point

The two interval tests also give a polynomial with coefficients zero or one. Take either row of the table above. List the odd primes in order as $r_1=3,r_2=5,\ldots$ and use **their indices** to define

~~~math
 \begin{aligned}
     U_j &=\mathbf1_{\{L_w(x^{r_j})\in 2I\}},\qquad
     V_j =\mathbf1_{\{L_w(x^{r_j-1})\notin I\}},
     \\ Q_{p,x}(z)&=\sum_{r_j\le N}\big(V_j z^{2j}+U_j z^{2j+1}\big),
     \\ D_{p,x}(m)&=\frac{(-1)^{m+1}}{2^m m!}\, Q_{p,x}^{(m)}(-1/2)
                             \qquad(m\ge1).
 \end{aligned}
~~~

All coefficients can be computed by integer comparisons. For example the test for membership in $I$ of a rate with count $B$ is $B^{384}\le 2^w\le B^{512}$. Each derivative statistic is dyadic rational.

Let $D_n(m)$ be the maximum over the same inputs as for $B_n(T)$. The following bounds hold for an absolute $c>0$.

* If $h>0$, then $D_n(m)\le C m^{-1/2}$ for an absolute $C$ and all sufficiently large $m,n$.
* If $h=0$, then for every sufficiently large $m$ and all sufficiently large $n$ depending on $m$, even with any vanishing prime exclusion,

~~~math
       \boxed{\displaystyle
           1-O(e^{-cm})\le D_n(m)
                     \le 1-\frac{(-1)^m}{3^{m+1}} .}                \tag{11}
~~~

Thus even a deficit as small as $1/m^{100}$ below one, for unbounded orders $m$ and arbitrarily large bit lengths at each such order, would prove the positive gap. This uniform deficit remains open.

### Cancellation and concentration of the binomial weights

Put $w_m(k)=2^{-k}\binom{k}{m}$ for $k\ge m$ and zero for smaller nonnegative $k$. Then

~~~math
 \begin{aligned}
     D_{p,x}(m)&=\sum_{r_j\le N}
                   \big(U_j w_m(2j+1)-V_j w_m(2j)\big),
     \\ \sum_{k\ge0}w_m(k)z^k&=\frac{(z/2)^m}{(1-z/2)^{m+1}} .
 \end{aligned}
~~~

The sum of the odd weights is $1-(-1)^m/3^{m+1}$ by evaluation at $1$ and $-1$. This proves the upper bound in (11) unconditionally.

If $h>0$, (2) excludes $U_j=1,V_j=0$ beyond a fixed prime independent of $n$. This applies simultaneously on the full-width row by the common sieve. On the short row it applies simultaneously through $\ln n$ by the uniform norm estimate used for (8). For $m$ large enough all earlier weights vanish. Thus $D_{p,x}(m)$ is bounded above by

~~~math
           \sum_{k\ge1}|w_m(k)-w_m(k-1)|
                        =2\max_k w_m(k)\ll m^{-1/2}.
~~~

Indeed the ratio $w_m(k-1)/w_m(k)=2(k-m)/k$ on $k\ge m$ gives unimodality with a maximum at $2m$, and the central binomial estimate applies.

Suppose $h=0$. By the prime number theorem, for every large $m$ the primes $r_j$ with $0.95m\le j\le1.05m$ all lie in one interval $[R+1,5R/4]$ with $R\to\infty$. For instance take $R=\lfloor0.92m\ln m\rfloor$, using $r_j\sim j\ln j$. Apply (4) at this fixed $R$ before taking $n$ large. The resulting inputs have $U_j=1,V_j=0$ throughout the indicated range.

The weights outside the corresponding pairs total $O(e^{-cm})$. For clarity, let $K$ have probabilities $w_m(k)/2$. The generating function above gives

~~~math
             \mathbb E e^{t(K-2m)}
               =\frac{e^{-mt}}{(2-e^t)^{m+1}} .
~~~

Its logarithm is $O(|t|+mt^2)$ for small real $t$. Apply Markov's inequality at sufficiently small fixed positive and negative $t$ to deviations of size $0.09m$. All omitted indices are beyond that distance for large $m$. The deficit from the full odd sum is at most this tail, proving (11).
