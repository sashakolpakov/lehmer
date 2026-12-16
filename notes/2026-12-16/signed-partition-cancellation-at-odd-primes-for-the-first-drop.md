# Signed partition cancellation at odd primes for the first drop

There is a signed partition count attached to the actual Graeffe minima for which Euler's pentagonal theorem gives a uniform bound of **two** if the degree-ten benchmark always wins. If a first drop occurs, the same count grows at least as a positive power along a subsequence in some residue class at **every sufficiently large prime**. A bound of $N^{o(1)}$ on all classes at any unbounded set of primes would therefore rule out a first drop. The required cancellation for the actual minima remains open.

Write $G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[j]}$ raises the roots to their $j$th powers with multiplicities. Write $S$ for the positive integers $m$ at which $(G_{64m^6}/1024)\bmod 2$ is one. The established score comparison gives two possibilities. If the degree-ten benchmark always attains the minimum at dyadic widths from 64 onward, then $S$ consists of every positive integer prime to 31. After a strict drop, $1\in S$ and $S$ is finite. For the first missing index $M$ prime to 31, all eligible indices below $M$ belong to $S$ and $\max S<bM$, with $b=(17/6)^{1/6}$. [Score comparison and transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## The signed count and the bound of two

For a prime $\ell$ and a set $S$ of positive integers prime to $\ell$, form

~~~math
 F_{\ell,S}(q)=\prod_{j\ge0}\prod_{m\in S}(1-q^{m\ell^j})
             =\sum_{n\ge0}u_nq^n,\qquad
 D_{r,h}(N)=\sum_{\substack{0\le n\le N\\ n\equiv h\bmod r}}u_n .
~~~

The allowed parts $m\ell^j$ are all distinct. Thus $D_{r,h}(N)$ counts partitions into distinct allowed parts, with sign $+1$ for an even number of parts and $-1$ for an odd number. Only finitely many parts enter at any fixed cutoff $N$. The products converge locally uniformly for $|q|<1$.

Take $\ell=31$ for the score problem. Whenever $S$ contains every positive integer prime to $\ell$, unique factorization of each part into $\ell^jm$ gives

~~~math
 F_{\ell,S}(q)=\prod_{n\ge1}(1-q^n)
      =\sum_{k\in\mathbb Z}(-1)^k q^{k(3k-1)/2}.
~~~

In particular $q^{1/24}F_{\ell,S}(q)$ is Dedekind's eta function. For an odd prime $r$ and a residue $h$, the congruence $k(3k-1)/2\equiv h\bmod r$ has at most two solutions modulo $r$, including at $r=3$ where it is linear. The restriction $k(3k-1)/2\le N$ cuts out an interval of integers. Within each solution class the signs alternate because $r$ is odd. Each class therefore contributes at most one in absolute value, proving $|D_{r,h}(N)|\le2$ for every $r,h,N$. [Euler's pentagonal theorem, DLMF 27.14.4](https://dlmf.nist.gov/27.14.E4)

## Exact modularity and growth at the real cusp

For finite nonempty $S$ the same series has the expansion, with $L=\log(1/t)$,
~~~math
 \log F_{\ell,S}(e^{-t})
   =-\frac{|S|}{2\log\ell} L^2
     +\left(\frac{\sum_{m\in S}\log m}{\log\ell}-\frac{|S|}{2}\right)L
     +O_{S,\ell}(1),\qquad t\downarrow0.
~~~
Indeed for each $m$ sum $\log(m t\ell^j)$ over the integers $0\le j\le (L-\log m)/\log\ell$. Replacing these terms by $\log(1-e^{-mt\ell^j})$ costs $O(1)$ by the geometric sum of $mt\ell^j$. The remaining tail also costs $O(1)$ by exponential decay. The arithmetic progression gives the two displayed terms with bounded rounding error.

At a cusp, the logarithm of the modulus of a nonzero meromorphic modular form of fixed weight and finite level has the shape $c/t+O(\log(1/t))$ along this ray. This follows from the leading nonzero term of its local Fourier expansion after inversion. Multiplication by a fixed real power of $q$ changes the logarithm by $O(t)$. The nonzero quadratic term above therefore excludes a meromorphic modular form, including in half-integral weight with the eta multiplier. In the full case $q^{1/24}F_{\ell,S}$ equals $\eta$ exactly. This gives a distinction on the real axis for the same series whose signed coefficients occur in the cancellation test. [Cusp expansions of modular forms, Milne, Chapter I](https://www.jmilne.org/math/CourseNotes/MF.pdf)

## Growth forced by a finite set of parts

Suppose $S$ is finite and nonempty. For every odd prime $r>\max S$ with $r\ne\ell$ put

~~~math
                 B_r=\frac{|S|\log r}{(r-1)\log\ell}>0 .
~~~

At least one class $h\bmod r$ satisfies

~~~math
      \limsup_{N\to\infty}
         \frac{\log(1+|D_{r,h}(N)|)}{\log N}\ \ge B_r .
~~~

To see this, let $\zeta=e^{2\pi i/r}$ and let $O$ be an orbit of multiplication by $\ell$ on the nonzero residues modulo $r$. For $a\in O$, as $t\downarrow0$,

~~~math
 \log|F_{\ell,S}(\zeta^a e^{-t})|
     =\beta_O\log(1/t)+O_{S,r,\ell}(1),\qquad
 \beta_O=\frac{1}{|O|\log\ell}
           \sum_{a'\in O}\sum_{m\in S}\log|1-\zeta^{a'm}|.
~~~

Indeed $P(z)=\prod_{m\in S}(1-z^m)$ has no zero at any $\zeta^{a'}$ in the orbit. The functions $\log|P(\zeta^{a'}e^{-v})|$ on $0\le v\le1$ have bounded first derivatives. For the factors with $v=\ell^jt\le1$, replacing $v$ by zero costs $O(\sum_{\ell^jt\le1}\ell^jt)=O(1)$. For the remaining factors $\log|P(\zeta^{a'}e^{-v})|=O_S(e^{-v})$ for $v\ge1$, and the geometric spacing gives another bounded error. The terms retained at zero are periodic in $j$ with mean $\beta_O\log\ell$.

The average of $\beta_O$ over the nonzero residues, weighting each orbit by $|O|/(r-1)$, equals $B_r$. Indeed multiplication by each $m\in S$ permutes those residues and $\prod_{a=1}^{r-1}|1-\zeta^a|=r$ by evaluating the $r$th cyclotomic polynomial at one. Hence some orbit has $\beta_O\ge B_r$. If every residue-class upper exponent in the claim were less than $B_r$, all the sums $D_{r,h}(N)$ would be $O(N^\gamma)$ at one $0<\gamma<B_r$, since there are finitely many classes. Partial summation at every $\zeta^a$ would then give

~~~math
 |F_{\ell,S}(\zeta^a e^{-t})|
 \le(1-e^{-t})\sum_{N\ge0}\sum_{h\bmod r}|D_{r,h}(N)|e^{-Nt}
 =O(t^{-\gamma}).
~~~

This contradicts the lower bound on the selected orbit. For the first-drop selector the first prime $r>bM$, as $M\to\infty$, gives $B_r\ge(30/(31b)-o(1))\log M/\log31$, since $S$ contains all eligible indices below $M$. [Prime number theorem](https://dlmf.nist.gov/25.16.i)

## A polynomial coefficient bound that would give a positive gap

For $0<\lambda\le\log2$ use $\ell=2$ and the odd indices

~~~math
 S_\lambda=\{m\ge1:\ m\ {\rm odd},\ G_m\ge e^{\lambda m}\}.
~~~

Let $h_*=\inf_P\log M(P)$, with $M(P)$ the Mahler measure. If $h_*\ge\lambda$, every odd index belongs to $S_\lambda$. If $h_*<\lambda$, one smaller competitor excludes every sufficiently large index. Let $M$ be the first missing odd index, and take a winner at width $M$ of degree $d$ and log measure $H$. The score bounds give $M(\lambda-H)>d\log2$ and $G_j\le 4^d e^{jH}$, so every $j\ge2M$ is excluded. The set contains one since $G_1\ge 2$ in the indicated range. [Score inequalities for an ordinary threshold](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#the-two-arithmetic-applications)

Write $u_n(\lambda)=[q^n]F_{2,S_\lambda}$ and put

~~~math
 A(\lambda)=\limsup_{n\to\infty}
       \frac{\log(1+|u_n(\lambda)|)}{\log n}.
~~~

In the full case $A(\lambda)=0$. For finite $S_\lambda$ there are at most $|S_\lambda|(1+\log_2 n)$ allowed parts through $n$, so $A(\lambda)$ is finite. The signed coefficients also have a direct description using the binary digit sum $s_2$. Expanding the factors for each odd $m$ gives

~~~math
 u_n(\lambda)=
     \sum_{\substack{k_m\ge0\\\sum_{m\in S_\lambda}m k_m=n}}
                  (-1)^{\sum_{m\in S_\lambda}s_2(k_m)}.
~~~

For **every finite selector** the first omitted odd index $M$ itself gives

~~~math
                      A(\lambda)+1\ \ge\ \frac{\log M}{2\log2}.
~~~

Indeed $M\ge3$ and no selected index is a multiple of $M$. Take $\xi=e^{2\pi i/M}$. For every primitive root $\xi^a$ the odd integers $m<M$ select exactly one of each pair $k,M-k$ in $1,\ldots,M-1$. The two members have equal $|1-\xi^{ak}|$, so the product over these mandatory parts equals $\sqrt M$. For each additional selected $m$, the product of $|1-\xi^{am}|$ over all primitive residues $a$ is the absolute norm of a nonzero algebraic integer and is at least one. The orbit proof therefore works on the primitive residues modulo the possibly composite $M$. Some doubling orbit has $\beta_O\ge\log M/(2\log2)$. On the other hand, for every $\epsilon>0$ the coefficient bound defining $A(\lambda)$ gives $|F_{2,S_\lambda}(\xi^a e^{-t})|=O_{\lambda,\epsilon}(t^{-1-A(\lambda)-\epsilon})$. Combining the two estimates gives the claim.

If $h_*=0$, these finite thresholds occur at every $\lambda>0$ in the indicated range, and they satisfy

~~~math
 \liminf_{\lambda\downarrow0}
 \frac{A(\lambda)}{\lambda^{-1/3}\log(1/\lambda)}
                 \ \ge\ \frac{(1/12)^{1/3}}{2\log2}.
~~~

For the winning polynomial at $M$, $M>d\log2/\lambda$ and $H<\lambda$. Its degree tends to infinity since at bounded degree there are only finitely many monic integer polynomials of measure at most two, and a nontorsion unit has positive log measure. Louboutin's version of the Dobrowolski bound gives $H\ge(9/4-o(1))(\log\log d/\log d)^3$. Writing $v=\log d$, this gives first $v\gg\lambda^{-1/3}$ and then $v\ge((9/4)^{1/3}-o(1))\lambda^{-1/3}\log v$. Substituting $\log v\ge\frac13\log(1/\lambda)-O(1)$ proves the displayed inequality. [Smyth, §4.2, on Louboutin's asymptotic bound](https://arxiv.org/pdf/math/0701397#page=5)

Consequently a **single polynomial exponent** $K<\infty$ for which $|u_n(\lambda_j)|\le C_j(1+n)^K$ along any sequence $\lambda_j\downarrow0$ would prove $h_*>0$. The same conclusion holds for exponents $K_j=o(\lambda_j^{-1/3}\log(1/\lambda_j))$. Constants $C_j$ may vary freely. A positive gap gives $|u_n(\lambda)|\le1$ at every sufficiently small threshold. Establishing the stated upper bound for the arithmetic selectors remains open.

## A single parity on the gaps of the eta series

Keep $0<\lambda\le\log2$, and put $F_\lambda=F_{2,S_\lambda}$. Write $q=e^{2\pi i z}$. If $h_*\ge\lambda$, then $q^{1/24}F_\lambda(q)=\eta(z)$ and **every** coefficient $u_{24k^2}(\lambda)$, $k\ge1$, is zero. Indeed $24n+1$ is a square at every generalized pentagonal exponent $n$. At $n=24k^2$ it lies strictly between $(24k)^2$ and $(24k+1)^2$. [Euler's pentagonal theorem](https://dlmf.nist.gov/27.14.E4)

If $h_*<\lambda$, the parities of $u_{24k^2}(\lambda)$ have a **positive natural density of ones** as $k$ varies. More precisely let $S=S_\lambda$, $s=|S|$, and $M$ be its first missing positive odd index. The preceding score bounds give $1\in S$ and $S\subset[1,2M)$. Over $\mathbb F_2$ we have the exact identity
~~~math
 F_\lambda(q)=\frac{1}{P(q)},\qquad P(q)=\prod_{m\in S}(1-q^m).
~~~
For each odd $m$ the binary expansion of an integer gives $\prod_{j\ge0}(1+q^{2^j m})=(1-q^m)^{-1}$ in this field. The parity sequence is purely periodic from index zero with least period
~~~math
 T=2^{\lceil\log_2 s\rceil}\operatorname{lcm}_{m\in S}m .
~~~
Indeed a period $v$ requires $P\mid 1-q^v$, and this divisibility suffices since $(1-q^v)/P$ has degree less than $v$. All factors $1-q^m$ have simple roots in characteristic two as $m$ is odd. Their orders require the odd part of $v$ to be divisible by every $m$. The largest root multiplicity in $P$ is $s$, attained at $1$, giving exactly the indicated power of two. This is the odd-parts case of the classical minimum-period formula for restricted partitions. [Kwong's theorem, as stated in Theorem 2.1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/V27i2p58/pdf/#page=4)

The constant coefficient is one. Thus every $k$ divisible by $T$ gives $u_{24k^2}(\lambda)$ odd. The sequence in $k$ is itself periodic, proving the density assertion. In fact, writing $L_j=\operatorname{lcm}(1,\ldots,j)$, **one predetermined coefficient per scale** suffices:
~~~math
 u_{24L_j^2}(\lambda)\bmod2=
 \begin{cases}
 0 & h_*\ge\lambda,\quad j\ge1,\\
 1 & h_*<\lambda,\quad j\ge2M.
 \end{cases}
~~~
For the second line, $s\le M$, so the required power of two is at most $2M$, and all odd factors $m$ are less than $2M$. Hence $T\mid L_j$ throughout this range. Infinitely many even readings at one fixed positive $\lambda$ would prove a positive gap. At $\lambda=\log\tau$, with $\tau$ the degree-ten benchmark, that same assertion would exclude a first drop. This criterion asks for parity and requires no upper bound on the sizes of the signed coefficients.

The index can be reduced to at most $4L_j$ with one square test independent of the scores. Use $n_j=L_j$ if $24L_j+1$ is not a square and $n_j=4L_j$ otherwise. In the latter case $24L_j+1=a^2$ with $a>1$, so $24n_j+1=4a^2-3$ lies strictly between $(2a-1)^2$ and $(2a)^2$. Thus $n_j$ is always in a gap of the eta series and is divisible by $L_j$. The same zero and odd conclusions hold at $n_j$.

There is also a finite certificate in both directions on these scales. An odd reading rules out $h_*\ge\lambda$. An even reading excludes a first missing index $M\le j/2$. If one has a whole coefficient prefix, its first parity disagreement with the eta product occurs exactly at $M$. Indeed their quotient over $\mathbb F_2$ is the product of $1+q^m$ over omitted odd indices, with first nonconstant term $q^M$.

One may instead inspect a distant interval of consecutive coefficients without knowing the earlier ones. Write $a_v=v(3v-1)/2$ and $b_v=v(3v+1)/2$. In the eta case the $v-1$ intervening coefficients all vanish, since $a_v,b_v$ are consecutive generalized pentagonal numbers for $v\ge1$. In the finite case $D=\deg P=\sum_{m\in S}m\le M^2$ and there are never $D$ consecutive even coefficients. Otherwise the recurrence from $P F_\lambda=1$ propagates these zeros forward, contradicting periodicity and $u_0=1$. Thus an all-even gap $(a_v,b_v)$ certifies $M^2>v-1$ if a first omission exists. An upper bound for $M$ independent of the input has yet to be proved.

For an unconditional modular instance one can restrict the score minimum to units whose splitting fields have solvable Galois group. The degree and height estimates in the linked proof give $\log M(\alpha)>10^{-152}$ for every such nontorsion unit. At $\lambda=10^{-152}$ the restricted product therefore equals $q^{-1/24}\eta(z)$ exactly, and the asserted vanishings hold in every degree. Removing the splitting-group hypothesis in this conclusion is open. [Explicit solvable height bound](the-proper-subfields-of-a-reciprocal-graeffe-winner.md)

## A fixed odd Hecke norm with a uniform integral gap

Fix $S=S_\lambda$, $F=F_{2,S}$, an odd prime $r$, and $\zeta_r=e^{2\pi i/r}$. For $t>0$ put $q=e^{-t}$ and use the real logarithm in

~~~math
 \mathcal H_r(t)=
 \log\frac{F(q^{r^2})\prod_{a=0}^{r-1}F(\zeta_r^a q)}{F(q^r)^{r+1}} .
~~~

The product is positive by conjugate pairing. When $h_*\ge\lambda$, this log norm vanishes identically. When $h_*<\lambda$, it is strictly positive at **every** height, and already at $r=3$ it satisfies

~~~math
 \int_0^\infty\mathcal H_3(t)\,dt>\frac{8\zeta(2)}{45},
 \qquad
 \sup_{k\ge0}2^{-k}\mathcal H_3(2^{-k})>\frac1{40}.
~~~

Both bounds are independent of the first omitted odd index $M$. An upper bound at or below either displayed constant for the actual unrestricted scores at some positive $\lambda$ would therefore prove a positive gap.

The selected odd indices are closed under odd divisors. Indeed the polynomial obtained by raising roots to the $k$th power has coefficient one-norm at most the $k$th power of the original norm, by multiplying its $k$ rotations and collecting coefficients at multiples of $k$. Using a winner at width $m$ gives $G_{km}\le G_m^k$. Set $S_r=\{m:rm\in S\}$ and $D=S\setminus S_r$. The set $D$ consists of the last selected terms of the chains $v,rv,r^2v,\ldots$ with $r\nmid v$. At full selection $D$ is empty. At finite selection every element $m$ of $D$ satisfies $M/r\le m<2M$.

The root-of-unity product over $a$ for the factor $1-q^n$ is $1-q^{rn}$ if $r\nmid n$, and $(1-q^n)^r$ if $r\mid n$. Since $r$ is odd, divisibility of $2^jm$ by $r$ is exactly divisibility of $m$ by $r$. Cancellation of the common selector gives the exact positive formula

~~~math
 \mathcal H_r(t)=
 \log\frac{F_{2,D}(q^{r^2})}{F_{2,D}(q^r)^r}
 =r\sum_{m\in D}\sum_{j\ge0}
       \sum_{\substack{k\ge1\\r\nmid k}}\frac{e^{-r2^jmkt}}{k}.
~~~

All products converge absolutely for $t>0$. The same Hecke norm at two vanishes for every selector because its completed exponents are invariant under doubling. At odd primes the formula specializes the general logarithmic Hecke norm to the terminal odd parts. [General Euler-product norm, equation (2)](a-positive-hecke-norm-for-the-first-drop-and-ordinary-binary-growth.md#the-norm-of-an-euler-product)

For finite $S$, summing the integrals of the positive exponentials yields, at every real $s>0$,

~~~math
 \int_0^\infty t^{s-1}\mathcal H_r(t)\,dt
 =\frac{r^{1-s}\Gamma(s)(1-r^{-s-1})\zeta(s+1)}{1-2^{-s}}
       \sum_{m\in D}m^{-s}.
~~~

In particular the integral at $s=1$ equals $2(1-r^{-2})\zeta(2)\sum_{m\in D}1/m$. Every positive odd $v<M$ with $r\nmid v$ starts a distinct chain with a last selected term. For $r=3$ there are at least $M/5$ such starts. This is direct for $M=3,5$ and otherwise follows from $(M-1)/2-(M+2)/6\ge M/5$ for $M\ge7$. Since each terminal term is strictly less than $2M$, the reciprocal sum exceeds $1/10$, giving the integral bound.

For late omissions there is a sharper constant. At $r=3$ the reciprocal sum equals $\sum_{m\in S}1/m-3\sum_{m\in S,\,3\mid m}1/m$. Every odd term below $M$ is present. Above that prefix, the greatest possible decrease comes from including all the odd multiples of three below $2M$ and no other optional terms. Writing $H_o(y)=\sum_{m<y,\,m\ {\rm odd}}1/m$ over positive $m$, this gives

~~~math
 \sum_{m\in D}\frac1m\ge
 H_o(M)-H_o(M/3)-\frac23\big(H_o(2M/3)-H_o(M/3)\big)
 =\frac{\log 3}{2}-\frac{\log 2}{3}+O(M^{-1}).
~~~

Thus if $h_*=0$, so $M\to\infty$ as $\lambda\downarrow0$, the lower limit of the integrals is at least $\tfrac{16}{9}\zeta(2)(\tfrac12\log3-\tfrac13\log2)$.

At $t=1/(rM)$ the size of $\mathcal H_r(t)$ is bounded above and below by positive multiples of $M$ depending only on $r$. The first exponential per terminal term is at least $r e^{-2}$. There are $\gg_r M$ distinct starts by the same count. For the other direction, $m/M\ge1/r$ bounds the entire contribution per terminal term by $r e^{-1/r}(1-e^{-1/r})^{-2}$, using $2^j\ge j+1$ and the geometric series. There are at most $M$ terminal terms. Finally choose a dyadic $t$ in $[1/(6M),1/(3M)]$. With $r=3$ the first exponential at each such term gives $t\mathcal H_3(t)\ge3t e^{-6tM}|D|$. Since $a e^{-a}\ge2e^{-2}$ for $1\le a\le2$, the bound is at least $e^{-2}/5>1/40$. This proves the test on the prescribed dyadic heights.
