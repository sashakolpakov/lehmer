# Zeros in one annulus from the first times the support doubles

There is a polynomial with coefficients zero or one, obtained from ordinary subset sums at a single prime, for which a bounded number of zeros in one annulus would prove uniform exponential growth. We count the zeros there with a square-root error up to a logarithm. The estimate works without regular spacing of the exponents.

## The finite calculation

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order $r\ge n$. Write $A_m$ for the number of distinct sums of subsets of $1,x,\ldots,x^{m-1}$, with $A_0=1$. Use lengths only through $R=\min(r,n^2)$. For $0\le j\le\lfloor n/2\rfloor$ record

~~~math
               \tau_j=\min\{m\le R:A_m\ge2^j\}
~~~

when the set is nonempty. In particular $\tau_0=0$. The recorded indices form an initial interval and their times increase strictly since $A_{m+1}\le2A_m$.

Group the times by $q=\lfloor\tau_j/n\rfloor$ and take the **last** group containing at least

~~~math
                         \frac{n}{100(q+1)^2}
~~~

times. Use $k$ for its group number and $M$ for the largest index in that group. If no group qualifies use $k=M=0$. The polynomial and the zero count, with multiplicity, are

~~~math
      P(z)=\sum_{j=0}^M z^{\tau_j},\qquad
      Z=\#\{z:P(z)=0,\quad 1/n<|z-1|<2/n\}.                           \tag{1}
~~~

Keep every term up to $M$, including those in earlier groups of any size.

**Theorem.** There is an absolute error bound

~~~math
              \boxed{\displaystyle
               Z=\frac{k}{\pi}+O\left(\sqrt{(k+1)\ln(k+2)}\right).}    \tag{2}
~~~

It has the following implications.

* Along any inputs with $\ln A_n=o(n)$,

~~~math
                 Z\ge (1-o(1))\frac{\ln p}{2\pi\ln A_n}.              \tag{3}
~~~

* Along any inputs with $Z\to\infty$ there are nontorsion algebraic units $\beta$ reducing to the **same** $x$ modulo $p$ with

~~~math
        \boxed{\displaystyle
          \ln M(\beta)\le (1+o(1))\frac{\ln2}{2\pi Z},\qquad
          \deg\beta\ll\frac{n}{\ln Z}.}                              \tag{4}
~~~

Here $M(\beta)$ denotes Mahler measure. All the limiting assertions are uniform along the indicated sequences.

Thus **a uniform bound on the count (1) is equivalent to uniform exponential growth** of $A_n$ for orders at least $n$. Indeed (3) gives one direction. For the other, units as in (4) with arbitrarily small log measure contradict growth by reduction at arbitrarily large primes, as detailed below. The same equivalence holds if one asks for bounded counts only at arbitrarily large bit lengths on all but a vanishing fraction of their primes.

The [asymptotic Dobrowolski bound with Louboutin's constant, as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2), gives unconditionally

~~~math
              Z\le\left(\frac{2\ln2}{9\pi}+o(1)\right)
                     \left(\frac{\ln n}{\ln\ln n}\right)^3.            \tag{5}
~~~

In fact for degree $d$ tending to infinity the lower bound is $\ln M(\beta)\ge(9/4-o(1))(\ln\ln d/\ln d)^3$. Along unbounded counts the degrees must tend to infinity by finiteness in bounded degree at bounded measure. Then (4) gives (5). Removing the growing factor in (5) remains open.

## Why the last group works

Two elementary inequalities give control of both ends of the polynomial. Concatenating words gives $A_{u+v}\le A_u A_v$. Therefore for any recorded $j\ge1$ and integer $l\ge1$ with $lj\le M$,

~~~math
                      l(\tau_j-1)<\tau_{lj}\le\tau_M.                 \tag{6}
~~~

Indeed $A_{l(\tau_j-1)}\le A_{\tau_j-1}^l<2^{lj}$. Put

~~~math
        \alpha=\tau_M/n\in[k,k+1),\qquad
        f(w)=P(e^{w/n})/P(1),\qquad
        U(w)=\alpha(\Re w)_+-\ln|f(w)| .
~~~

The triangle inequality gives $U\ge0$. At both real points $6,-6$ we have

~~~math
                          U(\pm6)\ll\ln(k+2).                         \tag{7}
~~~

At $6$, a fraction at least $1/(100(k+1)^2)$ of the terms have $\tau_j/n\ge k$ since $M+1\le n$. This proves the bound when a group qualifies. At $-6$ take $l=k+2$ in (6). A fraction at least $1/l$ of the indices, including zero, satisfy $j\le\lfloor M/l\rfloor$ and give $\tau_j/n\le1/n+\alpha/l\le2$. The constant polynomial is immediate.

## From two real values to a count of complex zeros

Two consequences of (7) are

~~~math
 \begin{aligned}
        \int_{-4}^4 U(x+iy)\,dy&\ll\ln(k+2) &&(|x|\le4),
        \\ \sum_{f(w)=0,\ |w|\le4}|\Re w|&\ll\ln(k+2).
 \end{aligned}                                                       \tag{8}
~~~

Here $x$ in an integral denotes a real coordinate. For $0\le x\le4$ use $e^{-\alpha w}f(w)$, bounded in modulus by one on $\Re w>x$. Map the disk to this half-plane by $w=x+(6-x)(1+z)/(1-z)$. Jensen's formula on concentric disks bounds the circular average of the negative log modulus by $U(6)$. Fatou's lemma at the boundary gives the corresponding integral of $U(x+iy)$ with density $(6-x)/(\pi((6-x)^2+y^2))$, bounded below on the indicated interval. This proves the first bound on the right. For the second, Jensen's zero terms when $x=0$ charge each zero with $\Re w>0$ and $|w|\le4$ by

~~~math
       \ln\left|\frac{6+w}{6-w}\right|
          =\frac12\ln\left(1+\frac{24\Re w}{|6-w|^2}\right)
                         \gg\Re w .
~~~

Use $f(-w)$ on the right half-plane for the reflected bounds. Zeros on the imaginary axis have zero cost in this last sum.

For a smooth test function $\psi$ supported in $|w|<4$, the distributional Laplacian of $\ln|f|$ gives

~~~math
   2\pi\sum_{f(w)=0}\psi(w)
     =\alpha\int_{\mathbb R}\psi(iy)\,dy
                 -\int_{\mathbb C}U(w)\Delta\psi(w)\,dA(w).           \tag{9}
~~~

Here $dA$ is area measure. The first term uses the derivative jump of $(\Re w)_+$ across the imaginary axis. In particular for a fixed smooth radial weight $\psi(w)=\chi(|w|)$ supported on $1<|w|<2$, the sum is

~~~math
              \frac{\alpha}{\pi}\int_1^2\chi(t)\,dt+O_\chi(\ln(k+2)).
~~~

We now count with sharp edges. Suppose $k$ is large and put $\eta=\sqrt{\ln(k+2)/k}$. Since $k\le n$, for bounded $w$ we have

~~~math
                    n|e^{w/n}-1|=|w|+O(1/n)=|w|+o(\eta).
~~~

The exponential change of variable is injective on $|w|<4$ and all points of the annulus in (1) lift there for large $n$ by the principal logarithm. By (8) the zeros outside $|\Re w|\le\eta$ cost $O(\ln(k+2)/\eta)$ in this disk.

In (9) take $\psi(x+iy)=v(x/\eta)g(y)$, where $0\le v\le1$ is a fixed smooth cutoff equal to one through absolute value one and zero from two onwards. For an upper bound take $0\le g\le1$ smooth, equal to one on $1-3\eta\le|y|\le2+3\eta$ and supported on $1-4\eta\le|y|\le2+4\eta$. For the lower bound use one on $1+4\eta\le|y|\le2-4\eta$ and support in $1+3\eta\le|y|\le2-3\eta$. These choices respectively include all required zeros in the narrower strip and count only desired zeros in the wider strip. Rescale fixed smooth transitions so $|\Delta\psi|\ll\eta^{-2}$. The integral of $U$ over the support is $O(\eta\ln(k+2))$ by (8). Since $\int g=2+O(\eta)$, the count is

~~~math
            Z=\frac{\alpha}{\pi}
                  +O\left(k\eta+\frac{\ln(k+2)}{\eta}\right).
~~~

This proves (2) for large $k$. For bounded $k$ use a fixed nonnegative smooth majorant in (9) equal to one for $|w|\le3$ and supported in $|w|<4$. The remaining bounded values of $n$ give bounded degrees.

## From slow growth to many zeros

Write $b=\ln p$, $S=\ln A_n$ and $K_m$ for minus the log probability that two independent uniform subsets at length $m$ have the same sum. Cauchy–Schwarz gives $K_m\le\ln A_m$. We use this consequence of the [single length bound (2)](the-binary-collision-rate-up-to-the-last-fraction-of-the-prime.md#a-lower-bound-at-a-single-length). If $m\le r$, $a=K_m/m\to0$ and $K_m\le(1/2+o(1))b$, there is a nontorsion unit $\beta$ reducing to $x$ with

~~~math
          H=\ln M(\beta)\le(1+o(1))a,\qquad
          d=\deg\beta\ll K_m/\ln(1/a).                               \tag{10}
~~~

Indeed the dimension term in that result is positive for small $a$, and its increasing function $\Phi$ satisfies $\Phi(H)\sim H$ at zero. The nontorsion factor there has measure at most that of the whole polynomial.

Suppose $S=o(n)$. Applying (10) first at $m=n$ shows $r/n\to\infty$. Otherwise on a bounded subsequence of these ratios the nonzero absolute norm of $\beta^r-1$ would be divisible by $p$ and give

~~~math
                      b\le d\ln2+rH=o(n).
~~~

Now all the indices through $J=\lfloor n/2\rfloor$ are recorded for large $n$. Otherwise $\ln A_R<J\ln2$, so (10) applies with $m=R$. If $R=r$ the same norm gives $b\le d\ln2+rH\le(1/2+o(1))b$, impossible. If $R=n^2$, (10) yields $H=O(1/n)$ and $d\ll n$, impossible by the degree bound used in (5).

The sum of the thresholds over all groups is less than $n/50$, so some group qualifies. At most $n/(100(k+1))$ times were discarded after group $k$ by summation of the tail. Thus

~~~math
              J-\frac{n}{100(k+1)}\le M
                  \le\frac{\ln A_{\tau_M}}{\ln2}
                  \le\frac{(k+1)S}{\ln2}.                             \tag{11}
~~~

It follows first that $k\to\infty$ and then that $k\ge(1-o(1))b/(2S)$. This proves (3) by (2).

## From many zeros to a unit at the original prime

If $Z\to\infty$ then $k\to\infty$ by (2). At $m=kn-1<\tau_M$ we have

~~~math
                m\le r,\qquad K_m\le\ln A_m\lt M\ln2\le n(\ln2)/2.
~~~

Consequently (10) applies with $a\le(1+o(1))(\ln2)/(2k)$. Substituting $k\sim\pi Z$ proves (4).

For completeness, fix any nontorsion unit of degree $d$ and log measure $H$. At every sufficiently large bit length a positive fraction of the primes split in its normal closure by the prime ideal theorem in that fixed field. The primes for which any reduction has order below $n$ divide the product of the first $n$ nonzero norms of $\beta^i-1$. Its logarithm is $O_\beta(n^2)$, so their fraction tends to zero. At all remaining reductions the [embedding count](primitive-root-readings-from-independent-units.md#exact-binary-partitions-through-width-kn) gives

~~~math
                          \ln A_n\le nH+d\ln(1+2n).
~~~

An unbounded zero count therefore rules out uniform exponential growth. Conversely, if growth fails, (3) and (4) supply units of arbitrarily small positive $H$. For each fixed bound $B$, (3) gives some $\delta_B>0$ such that for all sufficiently large $n$, $S/n<\delta_B$ implies $Z>B$. Otherwise a sequence with $S/n\to0$ and $Z\le B$ would contradict (3). Fix a unit with $H<\delta_B/2$ and use its reductions. A positive fraction of the primes at every sufficiently large bit length now have an input with $Z>B$. The fraction can depend on $B$.

One may even test just primitive roots by the [primitive root criterion](primitive-root-readings-from-independent-units.md#primitive-root-readings-from-independent-units). Under failure its quantitative converse with growth rate below $\delta_B$ gives at least a constant times $n$ such roots per prime on a positive fraction of the primes in every sufficiently large bit length. This last restriction uses the stronger prime counting input in that note. The unrestricted argument above needs only the fixed-field theorem.

## An Abel value and a Tauberian conclusion

There is also a sharp real-variable estimate. Suppose $M\ge1$, put $N=\tau_M$ and let $0<t<1$. Then

~~~math
        \boxed{\displaystyle
         \frac{P(t)}{P(1)}\ge\frac{1-t}{M+1}+
                          \frac{t(1-t^N)}{N(1-t)}.}                  \tag{12}
~~~

In particular with $B=P(e^{-1/n})/P(1)$, as $Z\to\infty$ we have

~~~math
                         \pi Z B\ge1-o(1).                            \tag{13}
~~~

To see (12), take $b_m=1+\min(M,\lfloor\log_2 A_m\rfloor)$ for $m\le N$ and keep $b_m=M+1$ thereafter. These are the cumulative coefficients of $P$. They are subadditive by concatenation, using $\lfloor u+v\rfloor\le\lfloor u\rfloor+\lfloor v\rfloor+1$. Summing $b_j\le b_i+b_{j-i}$ over $1\le i<j$ shows that

~~~math
                       \frac{\sum_{m=1}^j b_m}{j(j+1)/2}
~~~

is nonincreasing in $j$ and is at least $b_j/j$. Thus the partial sums through every index up to $N$ dominate those of $m b_N/N$ starting at $m=1$. Summation by parts against $t^m$, with the constant tail restored, gives

~~~math
     P(t)=(1-t)\sum_{m\ge0} b_m t^m
          \ge 1-t+\frac{b_N}{N}\sum_{i=1}^N t^i.
~~~

This proves (12). Equation (13) follows since $N/n\sim k\sim\pi Z$.

**Tauberian conclusion.** If $Z\to\infty$ and $\pi Z B\to1$, then for every fixed $0<a<b<\infty$,

~~~math
            \frac{2\pi Z}{n}\log_2 A_{\lfloor nu\rfloor}
                            \longrightarrow u
                   \qquad\text{uniformly for } a\le u\le b.           \tag{14}
~~~

Indeed $r/n\ge k\to\infty$, so the proof after (10) shows that all levels through $J$ are recorded. By (11), $M/n\to1/2$. The functions $G(u)=k b_{\lfloor nu\rfloor}/(M+1)$ are nondecreasing and satisfy

~~~math
         \int_0^\infty e^{-u}G(u)\,du=kB\longrightarrow1 .
~~~

For $m=\lfloor nu\rfloor\ge1$, subadditivity gives $b_N\le\lceil N/m\rceil b_m$. Consequently $G(u)\ge k m/(N+m)$, which tends to $u$ for fixed $u>0$. The same bound holds at zero. The negative part of $G(u)-u$ tends to zero in the weighted integral by domination by $u$. The positive part must then do so too. Monotonicity gives uniform convergence on compact subintervals of $(0,\infty)$, since a fixed discrepancy would persist to one side for an interval of fixed length. On each such interval the cap at $M$ is eventually inactive. The rounding error vanishes since $k=o(n)$ by (2) and (5). This proves (14).

**Sharpness if growth fails.** Fix a nontorsion unit $\beta$ of sufficiently small log measure $H>0$ and work at its large prime reductions of order at least $n^2$, available by the same norm argument as above. Through length $m\le 3(\ln p)/(4H)$ every signed difference of binary words has absolute norm at most $m^d e^{mH}<p$ for large $n$. Hence every equality transfers exactly. The [exact lower bound and packing estimate](primitive-root-readings-from-independent-units.md#choosing-the-size-of-the-support) give $\ln A_m=mH+O_\beta(\ln n)$ throughout this range. In particular all indices through $J$ occur, with

~~~math
                      \tau_j=\frac{j\ln2}{H}+O_\beta(\ln n).
~~~

Take a sequence of such units with $H\to0$ and choose $n$ sufficiently large for each, so the errors divided by $n$ tend to zero and $\ln A_n/n\sim H$. Then $k\to\infty$, $M/n\to1/2$ and $k\sim(\ln2)/(2H)$. Summing the geometric progression for $B$ gives $kB\to1$, hence $\pi ZB\to1$. A strict increase in the limiting lower bound (13) would therefore suffice for growth.

## How many multipliers can have a large count

For each sufficiently large absolute $T$ and every sufficiently large $n$, the number of eligible $x$ at any one $n$-bit prime for which $Z\ge T$ is at most

~~~math
                   \exp\left(\frac{C n}{T\ln T\ln n}\right)           \tag{15}
~~~

with an absolute constant $C$. Indeed by (4) all such $x$ are roots modulo $p$ of polynomials of degree at most $C_1 n/\ln T$ and log measure at most $C_1/T$. By (5) one may assume $T=O((\ln n)^3)$, so the logarithm of this degree cutoff is comparable to $\ln n$. Apply the [linear height bound (1)](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) to the sum of degrees of the candidate polynomials. This proves (15).

Thus the count is bounded outside a set of $p^{o(1)}$ multipliers at each prime. In the primitive-root version, reducing the exceptional count to $o(n)$ for a single fixed $T$ on almost all primes along an unbounded sequence of bit lengths would suffice.
