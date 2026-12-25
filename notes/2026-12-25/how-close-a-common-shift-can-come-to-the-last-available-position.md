# How close a common shift can come to the last available position

## A lower bound for the ordinary count from the shifts

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$ in the prime field. Write

~~~math
 A=\sum_{t=0}^{n-1}\{0,x^t\},\qquad s=\frac{\ln|A|}{n},
 \qquad r=k+1,\qquad M_k=\mathrm{lcm}(1,\ldots,2k).
~~~

Uniform exponential growth means $s\ge c$ for an absolute $c>0$ at every sufficiently large prime and every eligible multiplier. All word lengths and shifts are integers.

For a word of $m$ bits let $Y_i(b)=\sum_{t=0}^{m-1} b_t x^{it}$. Write $D=rm-n$. Let $\mathcal Q_m$ consist of those $1\le q<n$ for which there are $0\le a<n$ and a word $b^0$ such that for **every** $z\in A^k$ some word $b$ gives

~~~math
 Y_i(b)-Y_i(b^0)=
 \begin{cases}
  0&1\le i\le k,
  \\ x^a(1-x^q)z_{i-k}&r\le i\le 2k .
 \end{cases}                                                        \tag{1}
~~~

This is the [common scalar test (11)](the-shortest-common-binary-word-for-independent-copies-of-the-full-sumset.md#a-fixed-number-of-consecutive-powers-with-one-common-scalar). The two choices $a,b^0$ may vary with $q$.

**Upper limit on shifts.** For sufficiently large $k$ and then sufficiently large $n$, suppose $0\le D\le n/\ln n$ and $\mathcal Q_m$ is nonempty. Then $D>0$ and

~~~math
 \boxed{\displaystyle
  \frac{|\mathcal Q_m|\ln(M_k/2)+2\ln(r/4)}{D}
  \ \le\ s\ \le\ \frac{m\ln 2}{kn}.}                                 \tag{2}
~~~

More precisely the greatest common divisor of the successful shifts is at least $d\ln(M_k/2)/s$ for a positive integer $d$ specified below. This bounds every gap from below, including the first gap from zero. At the other end,

~~~math
                  D-\max\mathcal Q_m\ \ge\ \frac{2\ln(r/4)}{s}.      \tag{3}
~~~

The same bounds hold at each larger width through $rm\le 2n$ with $D$ updated, as long as the initial success with $D\le n/\ln n$ occurred at the same $p,x$. The term $2\ln(r/4)$ uses both ends of the word.

**How close the shifts can get.** Suppose uniform exponential growth fails. For every sufficiently large fixed $k$ there are constants $B,L$ and arbitrarily large primes with a multiplier $x$ as above such that, simultaneously at every width with $B+L\le D\le n$,

~~~math
         D-B-L\ \le\ \max\mathcal Q_m\ \le\ D-2\ln(r/4)/s .          \tag{4}
~~~

In fact each interval $[t-L,t]$ for integer $L\le t\le D-B$ contains a successful shift. A single $a$ works throughout, with one center word per width. This conclusion still holds if we require $q$ to be a multiple of any prescribed positive integer fixed in advance, with $B,L$ allowed to depend on it.

Consequently the unused length $D-\max\mathcal Q_m$ need not grow with $n$ under the failure hypothesis. Even the window $D$ between $\sqrt n$ and $\sqrt n+r$ suffices for this conclusion. A proof that the unused length tends to infinity there, uniformly at one fixed large $k$ and counting the empty case as infinity, would prove uniform growth. The converse construction explains why a finite list of divisibility requirements alone cannot provide such a proof.

## Using the expanding root and its inverse

At the initial successful width count the tuples in (1) to get $s\le m\ln 2/(kn)$. Put $`b_*=m-\lceil n/r\rceil`$. The [doubling argument leading to (12)](the-shortest-common-binary-word-for-independent-copies-of-the-full-sumset.md#an-arithmetic-restriction-on-a-short-representation) works here with varying $`b_*`$. Indeed it gives $`|A+A|\le 2^{4(b_*+1)}|A|`$, and $`b_*\le D/r=o(n)`$. The second alternative of the [doubling lower bound (2)](../2026-12-24/a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#the-slope-of-the-digit-counts) is larger than this upper bound in logarithms since $s$ is small. The first gives a reciprocal nontorsion unit $\gamma$ reducing to $x$, with

~~~math
       H=\ln M(\gamma)\le s,\qquad d=\deg\gamma\le 8(1+D/r).
~~~

Here $M(\gamma)$ denotes Mahler measure. Since $D\le n/\ln n$ at this width,

~~~math
          d\ln(16n+4)+4nH<\ln p
~~~

for large $k$ and then large $n$. The integer norm test therefore lifts every identity (1) to $\gamma$, even when the width is increased to any $m$ with $rm\le 2n$. The tested differences have coefficients bounded by four and degree at most $4n$, since $2km<4n$ and $a+q+n<3n$.

For clarity, at every such width and each $\ell^e\le 2k$ with $\ell$ prime choose $k<i\le 2k$ divisible by $\ell^e$. The word difference for the singleton target at $i$ vanishes at $\gamma^{i/\ell^j}$ for $1\le j\le e$. Their distinct minimal polynomials divide it jointly by their different logarithmic heights. Each factor evaluates into $\ell\mathbb Z[\gamma]$ at $\gamma^i$ by taking the $\ell^j$-th power modulo $\ell$. Hence

~~~math
           \gamma^q-1\in M_k\mathbb Z[\gamma].
~~~

Since $\gamma$ is a unit, the same congruence holds for the greatest common divisor $v$ of the shifts by Bézout's identity. We have $M_k^d\le |N(\gamma^v-1)|\le 2^d e^{vH}$, proving the spacing bound with $H$ in place of $s$.

Choose a conjugate of largest modulus $R=e^u>1$. Then $H/d\le u\le H$, so $qu\ge\ln(M_k/2)$. At a conjugate $z$, coordinate $r$ in (1) gives the width comparison

~~~math
         |z|^a|1-z^q|\sum_{j\lt n}|z|^j\ \le\ \sum_{t\lt m}|z|^{rt}.
~~~

Indeed the convex hulls are sums of segments, and their widths integrated over planar directions add a common constant times the segment lengths. Use $|1-z^q|\ge |1-|z|^q|$ at the chosen conjugate and its inverse. Summing the geometric series gives

~~~math
 \begin{aligned}
      e^{(D-a-q)u}&\ge F\sum_{j\lt r} e^{ju},&
      e^{au}&\ge F\sum_{j\lt r}e^{-ju},

      \\ F&=(1-e^{-qu})\frac{1-e^{-nu}}{1-e^{-(n+D)u}}\ \ge\ \frac14 .
 \end{aligned}
~~~

The last bound uses $q<n$ and $e^{-qu}\le2/M_k$. Multiply and apply Cauchy–Schwarz to obtain $(D-q)u\ge 2\ln(r/4)$. This proves (3), even with $u$ in place of $s$. Summing the gaps from zero through the last shift gives (2), with the option of multiplying the first term in its numerator by $d$. The argument proves the upper limit through $D\le n$ once there is an initial short success.

## One fixed construction giving shifts throughout the interval

If uniform growth fails, fix $k$ and take the unit $\alpha$ and the interpolation polynomials in the [proof of (11)](the-shortest-common-binary-word-for-independent-copies-of-the-full-sumset.md#a-fixed-number-of-consecutive-powers-with-one-common-scalar). We give the length calculation because allowing a constant depending on the shift would lose (4).

Write $d=\deg\alpha$, $\beta_i=\alpha^i$, $O=\mathbb Z[\alpha]$. All $\beta_i$ for $r\le i\le 2k$ have degree $d$. The cited construction gives fixed $`c_i^*\ne0`$ and $N$ with $`NO\subset c_i^*\mathbb Z[\beta_i]`$ for all those $i$. Let $h$ be a common multiple of the order of $\alpha$ modulo $NO$ and the prescribed divisor of $q$. Use shifts satisfying

~~~math
           h\mid q,\qquad
           |1-z^q|<\eta\quad\text{for every conjugate }|z|=1.         \tag{5}
~~~

For any fixed $\eta>0$ these have bounded gaps. Indeed let $\zeta$ be the tuple of the $z^h$ on these circles. Finitely many open balls in the maximum norm of radius $\eta$ about $\zeta^j$, $0\le j\le J$, cover the closure of the forward orbit by compactness. Given $t>h(J+1)$ put $l=\lfloor t/h\rfloor$ and choose such a center within $\eta$ of $\zeta^l$. Then $q=h(l-j)$ works in $[t-h(J+1),t]$. With no circles simply use the multiples of $h$.

Set $g=\alpha^a(1-\alpha^q)$ and $`v_i=g/c_i^*\in\mathbb Z[\beta_i]`$. We can choose $a$ and an integer $C$ sufficiently large, and $\eta$ sufficiently small, all independent of $q$, so that $v_i$ has a real polynomial representative at $\beta_i$ of coefficient one-norm at most one and degree below

~~~math
            d+u_i,\qquad u_i=\lceil(a+q)/i\rceil+C .                 \tag{6}
~~~

Indeed interpolate $\sigma v_i$ at the nonexpanding conjugates of $\beta_i$ and zero at the others, using degree below $d$. With $z=\sigma\alpha$, the nonzero data are bounded by $`2|z|^a/|\sigma c_i^*|`$ when $|z|<1$ and $`\eta/|\sigma c_i^*|`$ when $|z|=1$. For the second polynomial interpolate zero on these conjugates and $(\sigma v_i)z^{-i u_i}$ on the expanding conjugates, bounded by $`2|z|^{-iC}/|\sigma c_i^*|`$. Each polynomial can thus have coefficient one-norm at most $1/2$ since all interpolation matrices are fixed. Conjugation symmetry gives real coefficients. Add the first polynomial to $X^{u_i}$ times the second.

By [the interpolation and binary covering in (6) and (9)](the-shortest-common-binary-word-for-independent-copies-of-the-full-sumset.md#exact-interpolation-with-the-remaining-powers-fixed), a representative as in (6) for every requested coordinate suffices as soon as

~~~math
 m\ge C_0+\max_{r\le i\le 2k}\big(\lceil n/i\rceil+u_i\big)
~~~

for a fixed integer $C_0$. In fact the digit polynomial for each residue class modulo $i$ uses $\lceil n/i\rceil$ positions. Multiplication by the representative and the fixed interpolation polynomials adds at most $u_i$ plus a constant. The one-norm bound preserves the small coefficient bound needed for covering. The covering center depends only on the width, so it works simultaneously for all these shifts. The inequality on $m$ holds whenever

~~~math
                      D\ge q+B,\qquad B=a+r(C_0+C+2).
~~~

Reduce at the arbitrarily large primes admitting a root of the minimal polynomial of $\alpha$ as in the cited construction. The order condition holds for all sufficiently large such primes. The identities remain valid for every $m$ and every $q$ satisfying (5) and $1\le q\le D-B$, with $D\le n$. Take $L=h(J+2)$ and apply the bounded gap observation at $t=D-B\ge L$.

For large $n$ there is a width with $B+L\le D<B+L+r\le n/\ln n$. Its success supplies the initial width for the upper limit. This proves (4).
