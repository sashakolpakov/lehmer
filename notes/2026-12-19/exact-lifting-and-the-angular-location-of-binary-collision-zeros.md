# Exact lifting and the angular location of binary collision zeros

Every prime-cycle word that could give a collision zero too close to the origin has an algebraic model preserving **all** polynomial tests with coefficient height through $n^{1.01}$, where $n$ is the bit length. This includes the entire range of cumulants used in the [full-width limit (12)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#recovering-the-exact-gap-from-negative-coefficients-alone). We use the transfer to prove a zero-free region with an explicit degree correction. For each fixed algebraic model we then locate every zero at linear distance from the origin to additive error $O(1/n)$.

## The finite problem and the exact transfer

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $x$ have order at least $n$ modulo $p$. Use the first $n$ powers starting at exponent zero. At a uniform frequency $\xi$ put

~~~math
     X=\prod_{i=0}^{n-1}\cos^2(\pi \xi x^i/p),\qquad
     \mu_j=\mathbb E X^j,\qquad G(z)=\mathbb E e^{zX},\qquad
     \kappa_j=j![z^j]\log G(z).
~~~

Thus $\mu_j$ is the collision probability of a sum of $j$ independent ordinary binary readings. Let $\beta$ satisfy $G(\beta)=2$. Write $\Lambda_w$ for the integer kernel of evaluation at $x$ modulo $p$ at width $w$, put $v=\tfrac12\ln n$, and set

~~~math
       B(w)=\min_{M\subseteq\Lambda_w}
           ((w-\mathop{\rm rank}M)v+\ln\det M),\qquad B=B(n).
~~~

Use covolumes in real spans and $\det 0=1$. In particular **the threshold stays fixed** when changing $w$.

**Theorem 1.** Uniformly for large $n$, either $B>0.17n$, in which case $\beta\ge (0.17-o(1))n$, or there is a monic irreducible integer polynomial $P$ with unit constant term, degree $d<n$ and log Mahler measure $h>0$ such that

~~~math
    \boxed{\begin{gathered}
            P(x)=0\bmod p,\qquad B\ge (n-d)h+\tfrac d2\ln n,
     \\ \deg F\lt n,\quad F\in\mathbb Z[T],\quad\|F\|_\infty\le n^{1.01}
       \quad\Longrightarrow\quad
       \big(F(x)=0\bmod p\ \Longleftrightarrow\ P\mid F\big).
    \end{gathered}}                                                     \tag{1}
~~~

The norm in (1) is coefficient height. In this second case the $\mu_j$ and $\kappa_j$ agree **exactly** with the corresponding numbers on the powers of a complex root of $P$ through $j\le n^{1.01}$. The polynomial and its degree may vary with $n$.

In the first case use [equations (2) and (3) of the first sign theorem](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md). In both cases $G$ has no zeros in $|z|\le\beta$ by $|G(z)-1|\le G(|z|)-1$ and the equality condition for positive Taylor coefficients.

### Saturation at doubled width

Suppose $B\le0.17n$. Take greatest-rank minimizing lattices $M$ at width $n$ and $M'$ at $2n$. We have $M\ne0$. Two disjoint copies give

~~~math
               \ln\det M'\le B(2n)\le 2B <\ln p .
~~~

All shifts of $M$ fitting at width $2n$ lie in $M'$ by the [variational projection argument](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase). In detail, every rank-$`a`$ orthogonal quotient of $M$ by a primitive sublattice has determinant at most $e^{av}$ by comparison with that sublattice. Every nonzero rank-$`a`$ sublattice of the kernel projected off $M'$ has determinant strictly above $e^{av}$ by lifting and using greatest rank. Thus the projection of a shifted copy must vanish. A minimizer is primitive in its kernel by the determinant term. Furthermore $M'$ is saturated in the full integer lattice, since its saturation index divides $p$ and is at most $\det M'<p$.

The primitive polynomial gcd of the rows of $M$ therefore vanishes at $x$. Indeed the shifts used above contain this gcd in their rational span. Divide the rows by the gcd and reduce modulo a divided row of largest degree. The divided rows generate the unit ideal, so their shifts by exponents below that largest degree span the quotient. Multiples of the chosen row itself then remove the excess terms, using shifts by at most $n$ positions. The degree-zero case is immediate. Multiply back by the gcd and use saturation.

Choose a primitive positive-leading irreducible factor $P$ vanishing at $x$. Its constant term is nonzero since $x\ne0$. All rows of $M$ are multiples of $P$, hence its rank $a$ is at most $n-d$. The [outer factor estimate](a-discrete-stam-inequality-for-one-bit-prediction.md#entropy-of-the-polynomial-reading) gives

~~~math
        B\ge(n-a)v+ah,\qquad h\le B/n\le0.17 ,
~~~

where the second inequality follows since $v>B/n$. This proves the degree penalty and makes $P$ monic with unit constant term.

In particular $d\le0.34n/\ln n$. A cyclotomic factor would have conductor $r\ge n$ and degree $\varphi(r)\ge r/(1+\log_2 r)>d$ for large $n$, by ordering the distinct prime divisors of $r$. Thus $h>0$.

If $F$ in (1) vanishes at $x$, its resultant with $P$ is divisible by $p$. If nonzero, its log absolute value is at most

~~~math
  (n-1)h+2.01d\ln n
        \le 4.02 B+O(d)
        \le (0.6834+o(1))n<\ln p.
~~~

Here $4.02\cdot0.17<\ln2$ leaves a fixed margin. This proves (1). Equality of the moments follows by taking differences of the two sums of $j$ binary words, and equality of the cumulants follows from the moment series.

## A degree correction with the Gaussian constant

Suppose we are in the second case of Theorem 1. Write $\mathcal L$ for the lattice of multiples of $P$ of degree below $n$. Its rank is $n-d$. Let $T$ be the large solution of

~~~math
             \boxed{\displaystyle
                T=(n-d)h+\frac d2\ln(\pi T).}                         \tag{2}
~~~

**Theorem 2.** For an absolute $K$ and all large $n$ we have

~~~math
      \beta\ge T-Kd^2/T .
~~~

Moreover for every fixed $A>0$, the region

~~~math
            |z|\le An,\qquad \Re z\le T-Kd^2/T                         \tag{3}
~~~

is free of zeros of $G$ for all sufficiently large $n$. The same $K$ works for every fixed $A$.

By the [degree lower bound in the proof of (7)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md), $h\gg(\ln n)^{-3}$. Also $d\le0.34n/\ln n$. The right side of (2) exceeds the left at $(n-d)h$ and is below it at $n$, by (1). The larger root is unique above $d/2$ by differentiation and satisfies

~~~math
          T\gg n/(\ln n)^3,\qquad d/T=O(1/\ln n),\qquad T\lt n.
~~~

The middle estimate follows by inserting the first one in (2).

### A Gaussian bound without losing a logarithm per dimension

For some absolute $C_0$ and $C_0\ln n\le j\le n^{1.01}$ we claim

~~~math
     \boxed{\displaystyle
       \mu_j\le (1+O(n^{-10}))e^{-(n-d)h}(\pi j)^{-d/2}.}              \tag{4}
~~~

Write $`\rho_s(L)=\sum_{y\in L}e^{-\pi\|y\|^2/s^2}`$. Let $s=\sqrt{\pi j}$. By (1) we can work with the character torus of $\mathbb Z^n/\mathcal L$. For each phase $y$ in turns,

~~~math
    |\cos\pi y|^{2j}\le e^{-\pi s^2\|y\|_{\mathbb R/\mathbb Z}^2}
                  \le\sum_{a\in\mathbb Z}e^{-\pi s^2(y-a)^2}.
~~~

The first inequality follows by integrating $\tan t\ge t$ on $[0,\pi/2)$. The Fourier expansion of the periodic Gaussian and character orthogonality now give $\mu_j\le s^{-n}\rho_s(\mathcal L)$.

Use a minimizer $M_0$ of $(n-\mathop{\rm rank}M_0)\ln8+\ln\det M_0$ inside $\mathcal L$. Write $a=\mathop{\rm rank}M_0$, and let $J$ be the projection of $\mathcal L$ off $M_0$, of rank $b=n-d-a$. As in the [stable Gaussian calculation (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound), all sublattices of $8M_0^\vee$ and $J/8$ have determinant at least one. The dual is taken in the span. By summing over projected cosets and centering each Gaussian by Poisson summation,

~~~math
     s^{-n}\rho_s(\mathcal L)\le
              s^{-d}(s^{-a}\rho_s(M_0))(s^{-b}\rho_s(J)).
~~~

The first parenthesis equals $(\det M_0)^{-1}\rho_{1/s}(M_0^\vee)$ by Poisson summation. It is at most

~~~math
     e^{-ah}\left(1-e^{-s^2/(128e)}\right)^{-a}
                        \le (1+O(n^{-10}))e^{-ah}
~~~

by the outer factor and stable Gaussian bounds, taking $C_0$ large enough. The second parenthesis is decreasing in $s$ by Poisson summation. At $s=4$ it is at most

~~~math
                4^{-b}(1-e^{-2/e})^{-b}\le 2^{-b}\le e^{-bh}
~~~

by the same stable estimate on $J/8$. Multiplying proves (4).

### Returning to the complex series

Set $t=T-Kd^2/T$ with fixed $K$ to be chosen. Then $t/T\to1$. For $|z|\le An$ and $\Re z\le t$ split at $X=n^{-5}$. Below this cutoff the contribution to $G(z)-1$ is $O_A(n^{-4})$. Above it the probability is at most

~~~math
    n^{5j_0}\mu_{j_0}\le e^{-(n-d)h+O((\ln n)^2)},
                         \qquad j_0=\lceil C_0\ln n\rceil ,
~~~

by (4). Thus it suffices to bound the expectation of $e^{tX}$ above the cutoff. In its Taylor series the terms $j<j_0$ together give $e^{-(n-d)h+O((\ln n)^2)}$, and beyond $n^{1.01}$ the factorial gives $o(n^{-10})$. From $j_0$ through $t/(\ln n)^4$ use (4) and $(et/j)^j$ to get total at most

~~~math
      \exp\big(-(n-d)h+O(n\ln\ln n/(\ln n)^4)\big)=o(n^{-10}).
~~~

For the remaining indices use a Poisson random variable $L$ of mean $t$. Put $b=d/2$. Their total by (4) is at most

~~~math
    (1+O(n^{-10}))e^{t-(n-d)h}(\pi t)^{-b}
         \mathbb E\left[(t/L)^b\,1_{\{L>t/(\ln n)^4\}}\right].        \tag{5}
~~~

The expectation is at most $\exp(O(b^2/t))$. Indeed the range below $t/2$ contributes at most $(\ln n)^{4b} e^{-c t}$ by the Poisson tail, exponentially small since $b/t=O(1/\ln n)$. For $|u|\le1/2$ with $u=(L-t)/t$, use $-\ln(1+u)\le-u+2u^2$. Cauchy–Schwarz gives the claimed bound from

~~~math
  \mathbb E e^{-2bu}=\exp(t(e^{-2b/t}-1+2b/t))\le e^{O(b^2/t)},
   \qquad
  \mathbb E[e^{4bu^2}1_{\{|u|\le1/2\}}]\le1+O(b/t).
~~~

For the second estimate integrate $8bv e^{4bv^2}\Pr(|u|\ge v)$ from zero to $1/2$, using $\Pr(|u|\ge v)\le2e^{-c t v^2}$ there. Both Poisson bounds follow by exponential Markov using $\mathbb E e^{aL}=\exp(t(e^a-1))$. Above $3t/2$ the power is at most one and the probability is exponentially small.

The log of the main factor in (5) is $t-T+b\ln(T/t)\le-(1-o(1))Kd^2/T$ by (2). Choosing $K$ sufficiently large gives $|G(z)-1|\le e^{-d^2/T}+O_A(n^{-4})<1$, proving (3). Taking $z=t$ with $A=1$ gives the assertion for $\beta$.

For example, at $n\le j\le2n$ the [normalized cumulant recurrence (3)](a-negative-collision-cumulant-in-every-long-enough-interval.md#normalization-at-a-positive-real-argument) gives $|\kappa_j|\le j!\beta^{-j}$. Thus throughout this range,

~~~math
       \frac n j|\kappa_j|^{1/j}
             \le\frac{n}{e(T-Kd^2/T)}(1+O(\ln n/n)).
~~~

The dimension term in (2) is present even when the original prime reductions vary. In fact let $H_l$ denote the least log measure of a nontorsion unit of degree at most $l$, taking infinity if there is none. Uniformly for **all** eligible multipliers and every $j\ge n$, for large $n$,

~~~math
       \boxed{\displaystyle
          \frac n j|\kappa_j|^{1/j}\le
             \frac1{e\displaystyle\min_{1\le l\lt n}
                      \left(H_l+\frac{2l\ln n}{5n}\right)}.}
~~~

Indeed Stirling gives $(j!)^{1/j}/j\le e^{-1}\exp((1/2+o(1))(\ln n)/n)$ uniformly for $j\ge n$. In the second case of Theorem 1,

~~~math
       \frac{\beta}{n}\ge h+
                (1/2-o(1))\frac{d\ln n}{n}
~~~

by (2) and $T\gg n/(\ln n)^3$. After multiplying by $\exp(-(1/2+o(1))(\ln n)/n)$ the right side still exceeds $h+(2/5)d\ln n/n$, since $h\le0.17$ and $d\ge2$. In the first case the adjusted lower bound on $\beta/n$ is $0.17-o(1)$, whereas the minimum at $l=10$ is at most $0.163+o(1)$ by the [degree-ten example](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#equality-of-the-admissible-exponents). For the numerical comparison, the trace polynomial $Q$ at that link has $Q(2)<0<Q(1177/1000+1000/1177)$ by direct substitution and $\ln(1177/1000)<0.163$. This proves the bound, including for the maximum defining the full-width limit.


## Every zero at linear scale for a fixed unit

Fix a nontorsion algebraic unit with monic minimal polynomial $P$, degree $d$ and log measure $0<h<\ln2$. Take any sequence of its reducing roots modulo primes of bit length $n\to\infty$. Again use the first $n$ powers. The transfer in (1) holds directly by the norm estimate $(n-1)h+2.01d\ln n<\ln p$. This section does not require the cutoff $0.17n$.

Let $U_n$ be the $n$ by $d$ matrix whose row $i$ consists of the coefficients of $T^i\bmod P$ in increasing order, $0\le i<n$. Put

~~~math
      Q_n=U_n^* U_n,\qquad b=d/2,\qquad
      A_n=\tfrac12\ln\det Q_n+b\ln\pi .
~~~

Use the principal logarithm on the right half-plane. Let $s_0$ be the number of complex roots on the unit circle.

**Theorem 3.** For every fixed $A>0$, every zero in $|z|\le An$ lies within $O_{P,A}(1/n)$ of a solution in $\Re w\ge nh/2$ of

~~~math
           \boxed{\displaystyle
           w-b\mathop{\mathrm{Log}} w-A_n=(2k+1)\pi i,\qquad
                                                   k\in\mathbb Z .}   \tag{6}
~~~

Conversely each such solution in $|w|\le An$ has exactly one zero within $C_{P,A}/n$, simple, for a sufficiently large fixed $C_{P,A}$. There is no restriction on the argument within the disk. The solution and the corresponding zero may fall on opposite sides of its boundary.

In particular, if $R$ is the minimum modulus of a zero, then

~~~math
       R=nh+\tfrac{d+s_0}2\ln n+c_P+O_P(\ln n/n),
       \qquad \beta=nh+\tfrac{d+s_0}2\ln n+c_P+O_P(\ln n/n)           \tag{7}
~~~

for the same constant $c_P$. Thus the coefficient of $\ln n$ detects the modes on the circle as well as the degree.

### The recurrence Gram matrix

Write $V$ for the $d$ by $d$ Vandermonde matrix with row $(1,\alpha,\ldots,\alpha^{d-1})$ at each root $\alpha$ of $P$. The matrix $`VU_n^*`$ has rows $(1,\alpha,\ldots,\alpha^{n-1})$. Scale each outside row by $\alpha^{-(n-1)}$, each row on the circle by $n^{-1/2}$ and the others by one. The Gram matrix of these scaled rows converges to a positive definite block matrix $D$.

The inner block has entries $1/(1-\alpha\bar\gamma)$ and the outer block has entries $1/(1-(\alpha\bar\gamma)^{-1})$. These are positive definite by independence of the geometric sequences. The remaining block is the identity by summing the geometric series at distinct unit roots. Errors in these three blocks are $O_P(1/n)$, as are the inner to outer entries by exponential decay from opposite ends. Cross entries involving the circle are $O_P(n^{-1/2})$ and affect the determinant only at second order by the block determinant formula. Consequently

~~~math
     A_n=nh+\tfrac{s_0}2\ln n+c'_P+O_P(1/n),\qquad
     c'_P=-h+\tfrac12\ln\det D-\ln|\det V|+b\ln\pi .
                                                                         \tag{8}
~~~

The constant in (7) is $c_P=c'_P+b\ln h$.

### A single integral near the maximum

On $|z|\le An$, replacing $G$ by its integral on the native torus $\mathbb R^d/\mathbb Z^d$ makes an error $O_A(e^{-n^{1.01}})$ by the shared Taylor coefficients and the factorial tail. For Haar-uniform $\theta$ this integral uses the phases $U_n\theta$ modulo one and the same product $X$ of squared cosines.

Choose a fixed small radius $a>0$ depending on $P$, with $a<1/4$ and $`a\|P\|_1<1`$. The centered phase vector $y$ when $`\|y\|_2\le a`$ satisfies $P(S)y=0$ over the reals, where $S$ is the forward shift. Indeed every such supported row is integral and has modulus below one. Hence $y=U_n\theta$ over the reals for the centered initial coordinates $\theta$. Conversely every real vector $U_n\theta$ of norm at most $a$ arises this way since the first $d$ rows form the identity.

Thus this region is exactly the ball $`\|v\|\le a`$ in variables $v=Q_n^{1/2}\theta$, with density $(\det Q_n)^{-1/2}$. Uniformly in $n$, because $U_n Q_n^{-1/2}$ is an isometry,

~~~math
                 X=1-\pi^2\|v\|^2+O(\|v\|^4)
                       \quad (\|v\|\le a).
~~~

This follows by summing the Taylor expansion of $\ln\cos^2(\pi y_i)$ using $`\sum y_i^4\le\|v\|^4`$. For $t=\Re z\ge nh/2$ and $|z|\le An$, the contribution of $e^{zX}$ on this ball is

~~~math
            e^{z-A_n} z^{-b}(1+O_{P,A}(1/n)).                         \tag{9}
~~~

Indeed $`1-X\gg\|v\|^2`$ on the ball by $`X\le e^{-\pi^2\|v\|^2}`$. After factoring out $e^z$, replacing the integrand by $`e^{-\pi^2 z\|v\|^2}`$ costs at most $`C |z|\|v\|^4 e^{-ct\|v\|^2}`$ pointwise by interpolation of the real exponents. Its integral is $O_{P,A}(n^{-b-1})$. Extending the Gaussian integral to all of $\mathbb R^d$ costs exponentially little and gives $(\pi z)^{-b}$.

Outside the ball $X\le1-\epsilon$ for a fixed $\epsilon>0$. The event $X>n^{-5}$ has probability at most $\exp(-nh+O_P((\ln n)^2))$ by the proof of (4), which applies to the native lattice for every fixed $h<\ln2$. Hence on this event outside the ball the contribution of $e^{zX}-1$ is exponentially small relative to $|e^{z-A_n}z^{-b}|$ when $t\ge nh/2$. The integral of one on the ball is exponentially small by (8). On $X\le n^{-5}$ the contribution of $e^{zX}-1$ is $O_A(n^{-4})$. Therefore

~~~math
     G(z)=1+ e^{z-A_n}z^{-b}(1+O_{P,A}(1/n))+O_A(n^{-4})
                  \qquad(t\ge nh/2,\ |z|\le An).                      \tag{10}
~~~

For $t\le nh/2$ the same probability bound above $n^{-5}$, with the trivial estimate $|e^{zX}|\le e^{nh/2}$, gives $G(z)=1+O_{P,A}(n^{-4})$.

### Locating all the zeros

Set $`f(z)=z-b\mathop{\mathrm{Log}}z-A_n`$. On $\Re z\ge nh/2$ its derivative differs from one by $O_P(1/n)$. For each $y=(2k+1)\pi$ with $|y|\le(A+1)n$ there is a unique solution $w$ there of $f(w)=iy$. In fact $`w\mapsto A_n+iy+b\mathop{\mathrm{Log}}w`$ contracts a closed disk of radius $C_{P,A}\ln n$ about $A_n+iy$ into itself. Uniqueness throughout the half-plane follows by integrating the derivative estimate along a segment.

At any zero covered by (10), $e^{f(z)}=-1+O_{P,A}(1/n)$, so $f(z)=iy+O_{P,A}(1/n)$ for one such $y$. The same derivative estimate gives $z=w+O_{P,A}(1/n)$. Conversely for each solution in $|w|\le An$, on the circle of radius $C_{P,A}/n$ centered at $w$, the modulus of $1+e^{f(z)}$ is at least $C_{P,A}/(2n)$ for large $n$. By (10) applied in the slightly larger disk $|z|\le(A+1)n$, Rouché's theorem gives exactly one zero inside for sufficiently large $C_{P,A}$. This proves (6).

Finally $G(\beta)=2$ and (10) at real arguments give $\beta=A_n+b\ln\beta+O_P(1/n)$ by first bracketing $\beta$ between $nh/2$ and $2nh$. Equation (8) gives (7) for $\beta$. The solution at $y=\pi$ has real part $\beta+O_P(1/n)$ and bounded imaginary part by the fixed point equation, or by one further iteration starting at $\beta+\pi i$. Its corresponding zero has modulus $\beta+O_P(1/n)$. Since $R\ge\beta$, (7) follows.

The fixed-unit expansion uses the size of a carry-free ball depending on $P$. The moving-unit bounds (1)–(4) require no such radius. They do not rule out sequences with $h\to0$ and $d\ln n=o(n)$, which still obstruct an absolute linear zero-free disk.
