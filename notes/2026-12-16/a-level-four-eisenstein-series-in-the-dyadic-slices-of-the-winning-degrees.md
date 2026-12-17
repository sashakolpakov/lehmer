# A level-four Eisenstein series in the dyadic slices of the winning degrees

Let $d_n$ be the least degree minimizing $2^{\deg P}\|P^{[n]}\|_1$ among the monic minimal polynomials of nontorsion algebraic units. Here $P^{[n]}$ raises each root to its $n$th power with multiplicity. The degree-ten benchmark has measure $\tau=1.1762808\ldots$. Use $e_n=0$ for $n<4096$ and $e_n=d_n-10$ thereafter. We use the proved dichotomy for these actual minima. If the benchmark wins at every dyadic width starting at 64, then $e_n=0$ for all $n$. If it first loses, then $e_n\ge46$ at every sufficiently large ordinary width. In either case $e_n\ge0$. A first loss is equivalent to existence of a unit of measure below $\tau$. [Ordinary-width dichotomy and degree floor](the-partition-product-of-the-least-winning-degrees.md#the-leading-term-at-the-positive-real-cusp)

Put $b_n=\min(1,e_n)$ and let $\sigma$ be its eventual value, zero under persistence and one after a drop. Both $b$ and $e$ are taken from the same widths. For a sequence $a$ of at most polynomial growth set
~~~math
 \mathcal L_a(q)=\sum_{n\ge1}n a_n\frac{q^n}{1-q^n},\qquad
 F_j(a;q)=\sum_{\substack{m\ge1\\m\ {\rm odd}}}
                   \left(\sum_{d\mid m}d\,a_{2^j d}\right)q^m
 \qquad (j\ge0).
~~~
The first is $q\,d/dq$ applied to the logarithm of the Euler product with exponents $a_n$. The second extracts a dyadic slice from that same derivative. For $j=0$ take its odd Fourier coefficients. For $j\ge1$ take the odd coefficients of $2^{-j}(U_2^j-U_2^{j-1})\mathcal L_a$, where $U_2(\sum c_mq^m)=\sum c_{2m}q^m$. For odd $m$, the divisor sets for $2^j m$ and $2^{j-1}m$ differ precisely by $2^j d$ with $d\mid m$. This proves the extraction formula.

## A genuine modular form at fixed level

Write $q=e^{2\pi iz}$ and $\sigma_1(m)=\sum_{d\mid m}d$. The modular contribution is
~~~math
     E(q)=\sum_{m\ {\rm odd}}\sigma_1(m)q^m
         =\frac{-E_2(z)+3E_2(2z)-2E_2(4z)}{24}
         =\frac{\eta(4z)^8}{\eta(2z)^4}.
~~~
The first identity follows by removing the even coefficients of $(1-E_2)/24$. The combination is the difference of the holomorphic weight-two Eisenstein form $2E_2(2z)-E_2(z)$ and its pullback by $z\mapsto2z$, divided by 24. This gives weight two on $\Gamma_0(4)$ with no quasimodular term. The eta identity is the classical four-triangular-number formula. [Ono, Robins and Wahl, *On the representation of integers as sums of triangular numbers*](https://uva.theopenscholar.com/files/ken-ono/files/006_8.pdf)

For **every** $j\ge0$ there is the exact identity
~~~math
 F_j(b;q)=\sigma E(q)-
 \sum_{\substack{d\ {\rm odd}\\ b_{2^j d}\ne\sigma}}
               d\,\frac{q^d}{1-q^{2d}}.                                      \tag{1}
~~~
The sum is finite. Indeed the difference is supported on the exceptional Euler exponents in that slice, and the sum over odd multiples of $d$ is $q^d/(1-q^{2d})$. Under persistence the exceptional set is empty. After a drop each exceptional bit is zero. In particular, for all sufficiently large $j$, the entire slice is exactly $\sigma E$ at the same level four. For the **uncapped** winning degrees, persistence gives $F_j(e)=0$ for every $j$, and after a first drop
~~~math
                        F_j(e)\ \ge_{\rm coeff}\ 46E
                  \qquad\text{for every sufficiently large }j.              \tag{2}
~~~
Indeed all sampled indices then satisfy $2^jd\ge2^j$ beyond the degree-floor onset. The level and the factor 46 are independent of that unknown onset.

## What the first slice measures at one cusp

Let $h_j$ count the exceptional odd indices in (1). At $q=e^{-t}$ and $t\downarrow0$,
~~~math
 F_j(b;e^{-t})=\frac{\sigma\pi^2}{16t^2}-\frac{h_j}{2t}+O_j(t).           \tag{3}
~~~
The weight-two transformation for $E_2$ gives $(1-E_2(it/(2\pi)))/24=\pi^2/(6t^2)-1/(2t)+1/24+O(t^{-2}e^{-c/t})$. In the combination of the three scaled Lambert series with coefficients $1,-3,2$, the linear pole and constant cancel, while the double-pole multiplier is $1-3/4+2/16=3/8$. Each exceptional term is $d/(2\sinh(dt))=1/(2t)+O_d(t)$. Thus (3) uses a finite, possibly unknown list only in the error and in the integer $h_j$.

In particular the limit
~~~math
 \lim_{t\downarrow0} t\big(F_0(b;e^{-t})-4F_0(b;e^{-2t})\big)
                       =h_0/2
~~~
is zero under persistence and at least 1024 after a drop. All 2048 odd widths below 4096 then occur in the exceptional set. An upper bound strictly below 1024 along any sequence of positive $t$ tending to zero would prove persistence. This asks for first-order cusp control after the leading modular term cancels.

## Approximate algebraicity in characteristic two suffices

Reduce the coefficients of the fixed first slice $F_0(b)$ modulo two and write the resulting sequence as $f_m$, including $f_0=0$. Under persistence it vanishes. After a drop (1) gives
~~~math
        f_m={\bf1}_{\{m\ {\rm an\ odd\ square}\}}+u_m
                                       \quad\text{in }\mathbb F_2,            \tag{4}
~~~
where $u_m$ is periodic. The odd-divisor sum of an odd $m$ has the parity of its number of divisors, which is odd exactly for square $m$. Each rational correction in (1) contributes the indicator of the residue class $d\bmod 2d$. Thus the finite correction is periodic even though its period is unknown.

Let $A(q)$ be any power series over $\mathbb F_2$ algebraic over $\mathbb F_2(q)$. Write $D_A(X)=\#\{0\le m\le X:[q^m]A\ne f_m\}$. After any first drop,
~~~math
             \liminf_{X\to\infty}\frac{D_A(X)}{\sqrt X}
                         \ \ge\ \frac12.                                    \tag{5}
~~~
The bound is sharp, independently of the degree of the algebraic approximant or the period of the exceptional terms. The periodic correction $u$ in (4) has a rational generating function and differs at precisely the odd squares, numbering $\sqrt X/2+O(1)$. Under persistence take $A=0$. Consequently **one algebraic approximation to this fixed slice with lower limit strictly below $1/2$ would prove benchmark persistence**.

Here is a proof of the uniform constant. Add the periodic correction to the coefficient sequence of $A$ in $\mathbb F_2$, and call its support $B$. Its generating series is algebraic since the correction is rational. Christol's theorem implies that the indicator of $B$ has finite $2$-kernel. This means that the sequences $({\bf1}_B(2^k m+a))_{m\ge0}$, for $k\ge0$ and $0\le a<2^k$, assume only finitely many values as entire sequences. Now $D_A(X)$ counts the symmetric difference of $B$ with the odd squares through $X$. [Christol's theorem, Kedlaya, Theorem 4.1.1](https://www.numdam.org/item/10.5802/jtnb.551/)

If the lower limit is infinite we are done. Otherwise along an unbounded sequence of $X$ we have $|B\cap[0,X]|=O(\sqrt X)$, by adding back the odd squares. For some fixed $C\ge0$, every nonzero sequence in the kernel contains a one at an index at most $C$, by finiteness. Let $P_k$ count the residue classes modulo $2^k$ containing some member of $B$. Each such class then contains a member below $(C+1)2^k$, and hence
~~~math
                    P_k\le |B\cap[0,(C+1)2^k]|.
~~~
Choose $k=\lfloor\log_2(X/(C+1))\rfloor$ along the sparse sequence. Then $P_k/2^k\to0$ along these $k$. For any fixed $k\ge3$ an odd residue has at most four square roots modulo $2^k$. Indeed the kernel of squaring on the units consists of the four solutions of $(v-1)(v+1)=0\bmod 2^k$. Thus the upper natural density of odd integers $v\ge1$ with $v^2\in B$ is at most $4P_k/2^k$ for every such $k$. Its upper density is zero. In particular $B$ meets only $o(\sqrt X)$ of the odd squares through $X$, along the full sequence of $X$. Their count alone gives (5).

## A specified positive gap has the same sharp threshold

Let $G_n$ be the minimum score itself. For every fixed $\lambda>0$ replace $b_n$ by $c_n={\bf1}_{\{G_n<e^{n\lambda}\}}$. No cap or knowledge of a minimizing degree is needed in this version. For a source of degree $d$ and measure $M$ its score at width $n$ lies between $2^dM^n$ and $4^dM^n$. Indeed the coefficient norm dominates the Mahler measure, while multiplying the linear factors bounds that norm by $2^dM^n$. Thus all $c_n$ vanish if every source has $\log M\ge\lambda$. If any source has $\log M<\lambda$, the bits are eventually one. More precisely, if $c_N=1$ first, a winning source has $\log M<\lambda-d\log 2/N$ and gives $c_n=1$ at every $n\ge2N$. This verifies the hypotheses of (1), (3), (4) and (5) for these threshold bits.

For example set $\lambda=(\log2)/128$. Define $f_m^{*}=0$ at even indices and at zero. At each positive odd index set
~~~math
           f_m^{*}=\sum_{d\mid m}{\bf1}_{\{G_d^{128}<2^d\}}\pmod2.
~~~
For this explicit sequence the following equality holds, with $A$ ranging over power series over $\mathbb F_2$ algebraic over $\mathbb F_2(q)$:
~~~math
 \inf_A\ \liminf_{X\to\infty}
  \frac{\#\{0\le m\le X:[q^m]A\ne f_m^{*}\}}{\sqrt X}
   =\begin{cases}
      0,& M(P)\ge2^{1/128}\ \text{for every eligible }P,\\
      1/2,& M(P)<2^{1/128}\ \text{for some eligible }P.
    \end{cases}
~~~
In the second case the periodic correction realizes the infimum. The score inequality defining each bit uses only integers. The same score admits an exact finite cyclic reading at sufficiently large widths by the ordinary binary partition construction. [Finite cyclic calculation of the score](../2026-12-15/reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#a-finite-cyclic-calculation-of-the-dyadic-coefficient)

The projections and error bounds leave a specific arithmetic problem. For this threshold, producing a single algebraic approximation with normalized lower disagreement strictly below $1/2$ would prove the stated positive gap. Existence of that approximation for the actual scores remains open.
