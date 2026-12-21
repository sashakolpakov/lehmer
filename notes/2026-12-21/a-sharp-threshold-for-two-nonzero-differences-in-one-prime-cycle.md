# A sharp threshold for two nonzero differences in one prime cycle

## A zero intersection test

Fix a positive real number $c$. At width $n\ge2$ take all primes $p$ of bit length $n^4$ and every $x\in\mathbb F_p^\times$ of order at least $n^3$. Put

~~~math
  B=2^n,\qquad
  A=\left\{\sum_{i=0}^{n-1}a_i x^i:0\le a_i\lt B,\quad a_i\in\mathbb Z\right\},
          \qquad D=A-A .
~~~

Keep the inputs with $|A|<2^{n^2}$. This asks for a single collision of digit vectors. Use the integer

~~~math
             r_c(n)=n+\left\lceil c n(n+\lceil\log_2 n\rceil)\right\rceil .
~~~

**Theorem.** Write $`H_*`$ for the infimum of the natural log Mahler measures of all nontorsion algebraic units. For $c\ge1$ the following are equivalent.

1. $`H_*\ge (\ln 2)/c`$.
2. At every sufficiently large width and every retained input,

~~~math
            \boxed{\displaystyle
                         D\cap x^{r_c(n)}D=\{0\}.}                    \tag{1}
~~~

3. At arbitrarily large widths, (1) holds for every retained input.

More precisely, if the first assertion fails, then for **every sufficiently large** $n$ there is one retained input violating (1) simultaneously at every separation $0\le r\le r_c(n)$. One does not have to tune the shift to a particular resonance.

Consequently the original [uniform exponential growth question](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts) is equivalent to (1) for **some fixed positive integer** $c$. For integer $c$ this is a test with just integer arithmetic and no constants hidden in the separation. The equality case of the threshold is included.

A formulation without cardinalities is as follows. Suppose a nonzero vector of $n$ signed digits of magnitude below $2^n$ reads zero at $x$. Prove that two signed digit vectors with those same bounds cannot give nonzero readings $u,v$ with $u=x^{r_c(n)}v$, for a single absolute integer $c$ and all sufficiently large $n$. The first vector and the two later ones need not share any digits. The distinction between a nonzero **vector** and a nonzero **reading** is essential.

## The upper bound for every nonzero meeting

More generally let $n\le r\le n^3/2$ and suppose $D\cap x^r D$ contains a nonzero residue. The short collision gives a primitive irreducible integer polynomial $P$ vanishing at $x$, of degree $d<n$, with positive leading coefficient $a$ and

~~~math
       H=\ln M(P)\le\ln(\sqrt n\, B).
~~~

Indeed the content of the digit difference is prime to $p$, and use Jensen and Parseval on its nonzero polynomial. Its chosen factor is neither $X$ nor cyclotomic. An index divisible by $p$ would have totient at least $p-1$, and an index prime to $p$ must equal the order of $x$ if its cyclotomic polynomial vanishes there. For that order $m\ge n^3$ we have $\varphi(m)\ge m/(1+\log_2 m)>n$ eventually, as in the [order check](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#what-one-collision-forces).

Let $\alpha$ be a root of $P$. There are signed words $f,g$ of length $n$ with digits of magnitude below $B$ satisfying

~~~math
                   f(\alpha)=\alpha^r g(\alpha)\ne0 .                \tag{2}
~~~

Indeed $f-X^r g$ vanishes at $x$ and the resultant with $P$ is bounded in absolute value by

~~~math
    (2nB)^d\exp((r+n)H)
      \le \exp\big((\tfrac12\ln2+o(1))n^4\big)\lt p .
~~~

The resultant must be zero. If either member in (2) were zero, primitivity would give divisibility of that word by $P$ over the integers, contradicting its nonzero reading.

At each embedding $\sigma$ the two words give

~~~math
       |\sigma g(\alpha)|\max(1,|\sigma\alpha|)^{r-n}< nB .
~~~

Furthermore $|N(g(\alpha))|\ge a^{r-n}$. To verify this when $P$ is nonmonic, at every place $w$ over a rational prime $l$ use $|l|_w=1/l$. The two words give $|g(\alpha)|_w\le\max(1,|\alpha|_w)^{-(r-n)}$. The product of $\max(1,|\alpha|_w)$ over $w\mid l$ with local degree exponents is $|a|_l^{-1}$ by the Gauss norm of the primitive polynomial $P$. Now apply the product formula. Multiplying the archimedean inequalities therefore proves

~~~math
                   \boxed{\displaystyle (r-n)H\lt d\ln(nB).}            \tag{3}
~~~

If $`H_*\ge(\ln2)/c`$ then $H\ge(\ln2)/c$ since a nonunit would have $H\ge\ln2$. At $r=r_c(n)$ the left side of (3) is at least $n\ln(nB)$, impossible. The same conclusion holds at every larger $r$ through $n^3/2$.

## A simultaneous converse

Suppose $`H_*<(\ln2)/c`$. Choose a nontorsion unit $\beta$ of log measure below both $(\ln2)/c$ and $0.35$. The latter cutoff is available since the real root of $X^3-X-1$ has log measure below $0.35$. By the [minimum-height argument](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#why-factorial-widths-suffice), there is a fixed positive integer $d_0$ and a fixed $H\le\ln M(\beta)$ realized by a unit of each degree divisible by $d_0$.

Use degree $d=d_0\lfloor(n-1)/d_0\rfloor=n-O_\beta(1)$ and such a unit $\alpha$. Take a reduction $x$ at a prime of bit length $n^4$. The [uniform prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies since $d\ln d=o(n^4)$ and the log measure is below $0.35$. The order is at least $n^3$ since $0<|N(\alpha^j-1)|\le2^d e^{jH}<p$ for $1\le j<n^3$.

Every coefficient of the minimal polynomial has magnitude at most $e^H 2^d<B$ since $d\le n-1$. Its degree is below $n$, so it supplies the required short collision. The first $d$ powers give $B^d$ distinct readings, as a difference of degree below $d$ would lift by the same resultant bound and contradict the degree. Hence

~~~math
                         \ln|A|\ge d\ln B .
~~~

On the other hand the [embedding packing bound](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#realizing-a-prescribed-degree) gives, at all $0\le r\le r_c(n)$,

~~~math
      \ln|A+x^r A|
         \le d\ln B+(r+n)H+d\ln(1+4n)
         \le d\ln B+c n^2 H+O_c(n\ln n).
~~~

Explicitly, scale the conjugate coordinates by $\max(1,|\sigma\alpha|)^{-(r+n)}$. All lifted sums then have norm at most $`2\sqrt d\,nB`$, and distinct ones have distance at least $`\sqrt d\,e^{-(r+n)H/d}`$ by integrality. Counting separated points suffices even if further equalities occur in the prime cycle.

Since $cH<\ln2$ and $d=n-O_\beta(1)$, this upper bound is strictly below $2d\ln B$ eventually. Thus $|A+x^r A|<|A|^2$. Two distinct ordered pairs of **elements** give the same sum. Both coordinate differences are nonzero since $x\ne0$. This proves the simultaneous converse.

## Two finite endpoints have the same limit

For each $n$ test integer separations from zero to $\lfloor n^3/2\rfloor$. Let $R_n$ be the largest separation with a nonzero intersection for at least one retained input. Let $L_n$ be the largest separation through which a **single** input has nonzero intersections at every time from zero onward. Give either statistic value zero for an empty list. Then in the extended nonnegative reals,

~~~math
             \boxed{\displaystyle
                  \lim_{n\to\infty}\frac{L_n}{n^2}
                 =\lim_{n\to\infty}\frac{R_n}{n^2}
                 =\frac{\ln2}{H_*}.}                                \tag{4}
~~~

Indeed $L_n\le R_n$. When $`H_*>0`$ the upper estimate (3) applies to $R_n$ if it is at least $n$. The converse gives $L_n\ge r_c(n)$ eventually for each fixed $`1\le c<(\ln2)/H_*`$. When $`H_*=0`$ this gives divergence to infinity. The ratio $`\ln2/H_*`$ exceeds one even in the finite case.

The [degree-dependent height estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) and (3) give the unconditional bound

~~~math
                    R_n\ll n^2(\ln n/\ln\ln n)^3 .
~~~

The missing estimate is $R_n=O(n^2)$. No logarithmic factor is lost in passing from the height to the intersection threshold. The existing logarithmic factor comes from the lower bound on $H$ itself.

## Linear digit range and many simultaneous meetings

One can make the digit range much smaller if only the existence of a positive gap is at issue. Keep the primes and orders as before. This time let

~~~math
    S_n(x)=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                            \epsilon_i\in\{0,1\}\right\},
   \qquad A=(n-1) S_n(x),\qquad D=A-A .
~~~

Here $A$ is the sum of $n-1$ copies, equivalently the box of digits from zero through $n-1$. Keep inputs with $|A|<n^n$.

**Corollary.** The positive gap is equivalent to the existence of an absolute $C>0$ such that for every retained input at every sufficiently large $n$,

~~~math
      \boxed{\displaystyle
                D\cap x^{\lceil C n\ln n\rceil}D=\{0\}.}                \tag{5}
~~~

In fact if the gap fails, then for each fixed $C>0$ at every sufficiently large width there is one retained input with

~~~math
             |D\cap x^rD|\ge n^{n/5}
                      \qquad(0\le r\le\lceil C n\ln n\rceil).         \tag{6}
~~~

Thus even an upper bound strictly below $n^{n/5}$ at just the last shift, for one fixed $C$ at arbitrarily large widths, would suffice.

To see the upper implication use the proof of (3) with $B=n$. Each nonzero meeting at $r\ge n$ through $n^3/2$ now forces $(r-n)H<2d\ln n$. When the gap is positive, $`C>2/H_*`$ suffices.

For the reverse implication fix $C>0$. If $`H_*=0`$, use the same degree construction and reduction as in the simultaneous converse, now with

~~~math
           d=d_0\lfloor n/(2d_0)\rfloor=n/2-O_C(1),\qquad
           H<\min\{0.35,1/(40C)\}.
~~~

We verify the short collision without any coefficient bound of order $n$ on the minimal polynomial.

For $m=d$ or $m=n$, choose the $m$ digits independently and uniformly from an interval of $n$ consecutive integers centered within $1/2$ of zero. This translates the digit set and leaves all difference sets and cardinalities unchanged. Write $y$ for the value of the word at $\alpha$. With $R_\sigma=\max(1,|\sigma\alpha|)$ we have

~~~math
          \mathbb E\sum_\sigma
                    |\sigma y|^2 R_\sigma^{-2m}
                  \le d(m n^2+m^2/4)\le 2dm n^2 .
~~~

Indeed after scaling, each coefficient of a digit has modulus at most one. The variance contribution at one embedding is at most $mn^2$, and the squared mean is at most $m^2/4$. Keep at least half the words, those with rescaled Euclidean length at most $2n\sqrt{dm}$.

For $m=n$, distinct lifted values at this scale are separated by at least $`\sqrt d\,e^{-nH/d}`$ by the integer norm. Packing as before, the log number of distinct values among the kept words is at most

~~~math
         d\ln(1+4n\sqrt n)+nH
                   =(3/4+o(1))n\ln n .
~~~

There are at least $n^n/2$ words. This proves the required short collision.

For $m=d$, the kept words give a set $E$ of at least $n^d/2$ distinct readings by linear independence and the norm test. Its differences lie in $D$. To count the sums of two such lifts with separation $r$, scale by $R_\sigma^{-(d+r)}$. Both terms then obey the preceding length bound with $m=d$. The log number of distinct modular sums is at most

~~~math
              \ln |E+x^r E|\le d\ln(1+8n\sqrt d)+(d+r)H .
~~~

In a largest fiber of ordered pairs subtract one fixed pair from every pair. The differences of the first entries are distinct and lie in $D\cap x^rD$. Thus

~~~math
 \begin{aligned}
       \ln |D\cap x^rD|
           &\ge 2\ln |E|-\ln |E+x^r E|
           \\ &\ge \tfrac12d\ln n-(d+r)H-O(d)
           \\ &\ge (1/4-1/40-o(1))n\ln n
 \end{aligned}
~~~

uniformly through the indicated shifts, proving (6). The remaining unconditional upper bound from (3) and the degree-dependent estimate is a separation of order $`n\ln n\,(\ln n/\ln\ln n)^3`$ for this digit range.
