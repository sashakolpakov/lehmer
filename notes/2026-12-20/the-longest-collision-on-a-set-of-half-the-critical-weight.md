# The longest collision on a set of half the critical weight

At an $n$-bit prime $p$ take any multiplier $x$ of order at least $n$ and any prescribed $m$ positions $I\subseteq[0,n)$. Put $\gamma$ equal to the smaller of $1/100$ and the least log Mahler measure of a nontorsion unit of degree at most $n/20$ reducing to $x$, using the cap if there is no such unit. Fix a positive integer $B$.

Choose a uniform $k$-subset $A$ of $I$. Let $R_B(A)$ be the greatest Hamming distance between two strings on $A$ with digits in $0,\ldots,B$ and equal reading modulo $p$. Equivalently this is the largest support size of a return with coefficients in $[-B,B]\cap\mathbb Z$. Include the all-zero return.

## The probability bound

For $k\to\infty$, $k/m\to0$ and $2Bk\le m\gamma$, at every fixed $0<u\le1$,

~~~math
 \boxed{\displaystyle
       \Pr(R_B(A)\ge uk)
                 \le\exp\{-k[u+(1-u)\ln(1-u)]+o(k)\}.}               \tag{1}
~~~

Use $0\ln0=0$. Consequently one can **delete $o(k)$ positions and make every sum distinct**, in probability and in expectation for the minimum deletion count. All digit choices from $0,\ldots,B$ are protected simultaneously. Indeed take any return of maximum support size and erase that support. Any nonempty return remaining could be added on disjoint sites, contradicting maximality.

In particular at $\gamma\to0$ and $m\gamma\to\infty$ one obtains a subset of size at least $(1-o(1))m\gamma/(2B)$ with all $(B+1)$-ary sums distinct. This gives an explicit factor in the [order-of-magnitude dissociation bound](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). At smaller sizes the [expansion by short returns](from-weighted-returns-to-the-full-expansion-on-a-random-set.md#a-uniform-expansion-at-every-fixed-order) gives the actual leading binary deletion cost.

## The weighted estimate and its converse for a fixed size

Put $\sigma=2Bk/m$. For $Z_{I,B}(v)$ sum $v^{|\mathop{\mathrm{supp}}c|}$ over all returns with coefficients in $[-B,B]\cap\mathbb Z$. We first show

~~~math
                       \ln Z_{I,B}(\sigma/(2B))=o(k).                \tag{2}
~~~

For $B=1$ in the subscript, use the [alphabet theorem (2)](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#collision-moments) with ordinary binary digits, first moment, and independent retention probability $q=2\sigma/(1+\sigma)$. A retained position contributes probability $1/2$ of equal digits and $1/4$ for each signed difference. Thus

~~~math
          (1-q/2)^m Z_{I,1}(\sigma/2)
               =\mathbb E_q C(A)
               \le (1-q/2)^m \exp(o(m\sigma)).
~~~

Here $q\le2\sigma$ as required. For general $B$ write $\theta_i=2\pi\xi x^i/p$ at a uniform frequency $\xi$. By orthogonality, positivity of the individual factors for $\sigma<1$, and Hölder,

~~~math
 \begin{aligned}
   Z_{I,B}(\sigma/(2B))
     &=\mathbb E_\xi\prod_{i\in I}\left(1+\frac{\sigma}{B}
                                 \sum_{l=1}^B\cos(l\theta_i)\right)
     \\ &\le \mathbb E_\xi\exp\left(\sigma\sum_{i\in I}\cos\theta_i\right)
      \le e^{O(m\sigma^2)} Z_{I,1}(\sigma/2).
 \end{aligned}
~~~

Indeed use $1+w\le e^w$ and that multiplication of $\xi$ by any of $1,\ldots,B$ preserves uniformity eventually. The last bound uses $e^w\le(1+w)e^{O(w^2)}$ for small $w$. This proves (2).

For $0\le s\le k$ the probability of seeing a prescribed $s$-set is $(k)_s/(m)_s$. Dividing by $(k/m)^s$ gives a decreasing function of $s$. At $s=\lceil uk\rceil$ its log by Stirling is

~~~math
       -k[u+(1-u)\ln(1-u)]+O(\ln(k+1)+k^2/m).
~~~

Multiplying this ratio by $Z_{I,B}(k/m)$ bounds the expected number of returns of size at least $uk$. This proves (1). The gain at $2Bk=m\gamma$ comes from the falling factorial, even though the power weight alone has no slack there.

## When every sampled position changes

There is equality in the exponential rate of (1) at $u=1$ for binary digits on the [selected inputs under failure of uniform growth](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement). The more general precise assertion is as follows. Put $M$ equal to the log count on the full width $n$ of those inputs. Alternatively take any sequence of units with $H\to0$, degree $d$, $M=nH$ and $d\ln(3n)=o(M)$, testing equality at the unit. Use $I=[0,n)$. For even $k$ with $k/M\to c\in(0,1]$,

~~~math
          \lim \frac1k\ln\Pr(R_1(A)=k)=\ln(2c)-1 .                   \tag{3}
~~~

For the upper bound use $\ln Z_{I,1}(H/2)=o(M)$ from the [pressure limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), with $nH\sim M$ and exact lifting at the selected primes. Divide by $\binom nk (H/2)^k$. In particular the proof of (1) works at $k\sim M/2$ in these settings, since $k/n=(1+o(1))H/2$ costs only $\exp(o(k))$ on supports of size at most $k$.

For the reverse bound let $T(A)$ count the zero signings of the full $A$ with equally many signs of each kind. The [first and second signing moments](fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law) give

~~~math
      k^{-1}\ln\mathbb E T(A)\to\ln(2c)-1,\qquad
      k^{-1}\ln\mathbb E T(A)^2\to\ln(2c)-1 .
~~~

Thus $(\mathbb E T)^2/\mathbb E T^2$ gives the required lower bound by Cauchy–Schwarz. This also proves (3) with the extra balance requirement.

## Tauberian inversion across the corner

There is an exact transition for the **mean number of returns** on a sample with a prescribed size. In the two settings of (3) let $k/M\to c>0$ without a parity restriction. Fix $v>0$ and put $a=1/(2v)$. For a uniform $j$-set $A_j$ put $B_j=\mathbb E Z_{A_j,1}(v)$, including the empty return. Then

~~~math
  \boxed{\displaystyle
   \lim\frac{\ln B_k}{M}=F_v(c)=
         \begin{cases}
         0& c\le a,
         \\ c\ln(c/a)-c+a & a\le c\le a+1,
         \\ c\ln(1+2v)-1 & c\ge a+1 .
         \end{cases}}                                               \tag{4}
~~~

In particular for the unweighted count $v=1$ the two transition points are $1/2$ and $3/2$. The first is sharp for subexponential **mean count**. This does not locate the first typical collision.

To prove it, work at the unit by exact lifting when required. We may use $M=nH$ since the two scales are asymptotic. For $r>0$ form the positive polynomial

~~~math
      Q_n(r)=\sum_{j=0}^n\binom nj B_j (rH)^j
             =(1+rH)^n Z_{I,1}\left(\frac{vrH}{1+rH}\right).
~~~

Each return contributes on precisely the supersets of its support. Thus the [limiting pressure result](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives the Abelian estimate

~~~math
       M^{-1}\ln Q_n(r)\longrightarrow h(r)=r+(2vr-1)_+ .
~~~

By Stirling, $M^{-1}\ln(\binom nk(rH)^k)\to G_r(c)=c(1+\ln(r/c))$. Keeping only that coefficient gives the upper bound $\inf_{r>0}(h(r)-G_r(c))=F_v(c)$. The minimizing $r$ equals $c$, $a$, or $c/(1+2v)$ in the three ranges.

For $c\le a$ the empty word proves equality. For $c>a+1$ fix $a+1<c'<c$ and $r=c'/(1+2v)$. Under the distribution proportional to the terms in $Q_n(r)$, $j/M$ concentrates exponentially near $c'=r h'(r)$. Indeed its exponential moment at parameter $s$ for $j$ is $Q_n(re^s)/Q_n(r)$, and Markov at small fixed $s$ of both signs gives the assertion. Restrict to $|j/M-c'|<\delta<c-c'$. In this window $B_j\le B_k$ by inclusion. Bounding the remaining sum of $\binom nj(rH)^j$ by its largest term times $O(M)$, and then letting $\delta$ decrease to zero, gives

~~~math
       \liminf M^{-1}\ln B_k\ge h(r)-G_r(c')=F_v(c').
~~~

Take $c'\uparrow c$.

The remaining interval $a<c\le a+1$ corresponds to the single corner $r=a$. Choose any $c_2>a+1$, put $c_1=a$, and write $c=(1-w)c_1+w c_2$. Split the width into lengths $n_1,n_2$ with $n_2/n\to w$ and split $k=k_1+k_2$ with $k_i/(n_iH)\to c_i$. Both widths satisfy the degree hypothesis. Since a pair of returns in separate intervals gives a return on their union, translation gives

~~~math
       \binom nk B_k\ \ge
            \ \binom{n_1}{k_1} B_{k_1}^{(n_1)}
            \binom{n_2}{k_2} B_{k_2}^{(n_2)} .
~~~

Multiply by $(aH)^k$ and take normalized logs. The lower bound for $M^{-1}\ln B_k+G_a(c)$ in the limit is

~~~math
      (1-w)(F_v(c_1)+G_a(c_1))+w(F_v(c_2)+G_a(c_2)).
~~~

As $c_2\downarrow a+1$ both parenthesized quantities tend to $h(a)=a$. This completes the inversion. It is important that we can concatenate intervals. A limit for a positive transform alone need not recover intermediate coefficients at a corner.

For arbitrary $I$ at any eligible prime, with $\sigma\le\gamma$, $\sigma\to0$, $M=m\sigma\to\infty$ and $k/M\to c>0$, the **upper bound** in (4) still holds, even with coefficients in $[-B,B]$ upon replacing $v$ by $Bv$ in $F$. Indeed at $z_0=\sigma/(2B)$ the proof of (2) gives $\ln Z_{I,B}(z_0)=o(M)$. At $z=O(\sigma)$ above $z_0$ the positive Fourier factors have ratio at most $(1+2Bz)/(1+2Bz_0)$ pointwise by maximizing over the sum of cosines. Below $z_0$ use coefficient positivity. Thus for the corresponding polynomial with $H$ replaced by $\sigma$ we have $\limsup M^{-1}\ln Q_m(r)\le r+(2Bvr-1)_+$. The same upper optimization applies.

## A finite test without the measure parameter

For each integer $b\ge2$ take $k=\lfloor n/b\rfloor$, $I=[0,n)$, $B=1$. Uniform exponential growth holds exactly when **some** fixed $b$ ensures that every eligible $(p,x)$ at all sufficiently large $n$ satisfies

~~~math
                         \Pr(R_1(A)\le k/2)>0.                        \tag{5}
~~~

One successful set suffices by the maximum-support deletion argument. Conversely uniform growth implies a positive lower bound on $\gamma$ by the [equivalence with the unit gap](../2026-12-18/one-integer-ratio-at-the-full-width-of-a-prime-cycle.md). For a direct proof with fixed sampling fraction, use the [all-prime weighted bound (1)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) at $v=1/b$. As $b\to\infty$ this gives $\ln Z_{I,1}(1/b)=o_b(1)n/b$ uniformly when $\gamma$ is bounded below. The falling factorial correction for $u=1/2$ is $-k(1-\ln2)/2+O(k/b+\ln(k+1))$, which proves (5) with exponentially small failure for large fixed $b$. The estimate (1) still uses a sampling fraction allowed to tend to zero. Proving (5) at one fixed $b$ remains open.

Equivalently one may require a **mean count** bound with the same quantifiers, permitting a different fixed $b$. The required bound is

~~~math
                       \mathbb E Z_{A,1}(1)\le (3/2)^k .              \tag{6}
~~~

Indeed the preceding bound on $Z_{I,1}(1/b)$ implies (6) under uniform growth by inclusion probabilities. Conversely some $A$ then has $Z_{A,1}(1)\le(3/2)^k$. Its number of ordered colliding binary pairs is at most $2^k Z_{A,1}(1)$ by fixing the difference. Cauchy–Schwarz gives at least $(4/3)^k$ distinct sums. Under failure, (4) determines the entire change of the mean at the smaller scale $k\asymp M$ on the selected inputs.
