# Almost invariant sets for the two binary affine maps

At a prime $p$, let $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and let $x$ have order at least $\lceil\log_2 p\rceil$. Let $Y_j(x)$ count the different ordinary sums of subsets of $1,x,\ldots,x^{j-1}$. On the **original $p$ vertices** use just the two permutations $U(z)=xz$ and $V(z)=xz+1$. For each $m\ge2$ define the minimum

~~~math
 F_m(p,x)=\min\big\{|S|:\varnothing\ne S\subseteq\mathbb F_p,
 |U(S)\setminus S|\le |S|/m,\quad |V(S)\setminus S|\le |S|/m\big\}.
~~~

This is a finite small-set expansion test for the four-regular labeled Schreier graph using the two permutations and their inverses. Each inequality counts a one-sided boundary. The full field always qualifies.

**At $m=a^2$, a uniform lower bound $F_m\ge e^{c m}$ for some $c>0$ is equivalent to the full uniform exponential bound for $Y_a(x)$.** A sequence of slow original binary rows produces small sets at the same primes and multipliers. At each such input the normalized logarithm of the minimum equals $\log M(\alpha)$ to relative error tending to zero, where $\alpha$ is any algebraic unit lifted from a binary collision at this row. The comparison uses uniform finite inequalities below. It also identifies an additional restriction on potential small sets: their additive doubling must tend to infinity. The uniform lower bound for $F_m$ is open.

## Two elementary estimates in the finite field

A word of length $j$ in the two permutations acts as $z\mapsto x^j z+h$, with $Y_j(x)$ different possible translations $h$. If $S$ meets the two boundary tests, each word displaces at most $j|S|/m$ points outside $S$ by the triangle inequality for translated sets. For any fixed $z\in S$, at most $|S|$ of the distinct maps can send $z$ into $S$. Summing the overlap over the maps and taking $j=m-1$ gives

~~~math
                              F_m\ge Y_{m-1}(x)/m .                   \tag{1}
~~~

An upper bound uses the wider-digit sums $`B_Q=\{\sum_{j=1}^m q_j x^{-j}:0\le q_j<Q\}`$ with integer digits, where $Q=m^2$. Whenever $\mathrm{ord}_p(x)>m$ and $(m+1)^2 Q^{2m}<p$, one has

~~~math
                         F_m\le (m+1)|B_Q|.                          \tag{2}
~~~

Take the law of the sum with independent uniform digits. Translating by $x^{-j}$ changes the law in total variation by at most $1/Q$ since only a single uniform digit needs to be changed. Integrating the boundaries of the positive level sets of the law gives the same bound on average for their sum over $j$: some nonempty $B\subseteq B_Q$ satisfies $\sum_{j=1}^m|(B+x^{-j})\setminus B|\le m|B|/Q$. Indeed the integral of the level-set sizes is one and the boundary integral for a translation equals the total variation distance.

Choose $v$ so that the $m+1$ sets $x^k(v+B)$ for $0\le k\le m$ are disjoint. Each pair of different levels and base points rules out at most one $v$, and the hypothesis exceeds the number of such exclusions. Their union has size $(m+1)|B|$. Applying $U$ loses at most the top level. Applying $V$ loses at most that level and the internal translated-base boundaries at $j=1,\ldots,m$. The latter total at most $m|B|/Q$. The fraction lost is at most $(1+m/Q)/(m+1)=1/m$. This proves (2). All hypotheses on $p,x$ hold uniformly for $m=a^2$ at sufficiently large primes.

## Accuracy at a slow row

If the original binary row collides, choose any irreducible unit polynomial marked at $x$ in a trimmed signed return. For one root $\alpha$ write $d=\deg\alpha<a$, $H=\log M(\alpha)\le\tfrac12\log a$. The order condition excludes all cyclotomic factors at $x$. All binary equalities through width $m=a^2$ then agree with the native ones: the norm of any nonzero signed difference at $\alpha$ is at most $m^d e^{mH}<p$. Write $s(\alpha)=\inf_{j\ge1} j^{-1}\log Y_j(\alpha)$. Equation (1) gives the lower side of

~~~math
 (m-1)s(\alpha)-\log m
 \ \le\ \log F_m(p,x)\ \le\ (m-1)H+d\log(Cm^3)+\log(m+1).        \tag{3}
~~~

For the upper side, multiplication by $x^m$ turns $B_Q$ into the wider-digit nonnegative power sums. It is the reduction of a native set of integral sums. Every conjugate coordinate there has magnitude at most $Qm\max(1,|\sigma\alpha|^{m-1})$. Partition the real coordinates and each real and imaginary part of a complex pair into intervals of length $1/2$. Two different integral values in the same box would have all conjugate differences of modulus less than one, contradicting their nonzero integer norm. Counting occupied boxes gives $|B_Q|\le (Cm^3)^d e^{(m-1)H}$ with an absolute $C$, as asserted. [Native rate, finite transfer and measure bounds](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

If $a^{-1}\log Y_a(x)\to0$, the native lower bound $s(\alpha)\ge(1-e^{-2H})/2$ forces $H\to0$. Also $H>2/(\log(3d))^3$ by Voutier. Thus $d\log(Cm^3)=o(mH)$ at $m=a^2$, uniformly in the lift. The two sides of (3) now give $\log F_m/(mH)\to1$. In particular a uniform exponential lower bound for the graph minimum would preclude these slow original rows. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Conversely, if the original all-prime bound holds, the native infimum $\inf_\alpha s(\alpha)$ over nontorsion units is positive by the prime realization theorem. Apply the signed-return transfer directly at width $m-1$: a collision supplies a marked factor of degree below $m$, measure at most $\sqrt m$, and its signed differences have norms bounded by $m^{3m/2}<p$. Cyclotomic factor orders are at most $2m^2<\lceil\log_2p\rceil$. Therefore either $Y_{m-1}=2^{m-1}$ or its rate is at least the positive native infimum. Equation (1) proves the uniform bound on the graph minimum. This direction compares positivity over all primes. The construction of a small set from a slow row above is pointwise.

For example, at a scalar reduction of any fixed Salem number $1<\lambda<2$, the limit of $m^{-1}\log F_m$ is exactly $\log\lambda$ at all sufficiently large eligible reducing primes. The packing bound gives the upper side without requiring an original collision. Since $Y_j(\lambda)$ grows at rate $\log\lambda$ (its real gaps are at most one, and the other conjugate coordinates give the matching packing bound), norm comparison at width $m$ and (1) give the lower side. This shows that the coefficient of $H$ in the upper estimate can be attained.

## How much addition a small set still generates

On a sequence with $a^{-1}\log Y_a(x)\to0$, choose a minimizing $S$ and put $m=a^2$. Then $|S|=e^{o(m)}$ by (3), while $\log|S|\gg m/(\log(3a))^3$ by (1) and the native rate. In particular $|S|\to\infty$ and $|S|=o(p)$. Its overlap $T=S\cap xS$ has size at least $(1-1/m)|S|$. If $D=|S+S|/|S|$, Ruzsa's triangle inequalities give

~~~math
 |S+xS|\le\frac{|S-T|\,|T+xS|}{|T|}
       \le\frac{|S-S|\,|S+S|}{|T|}
       \le\frac{D^3|S|}{1-1/m}.
~~~

Applying the every-size dilate expansion estimate to $S$ gives $\log(2D)\gg d^{1/6}$. Indeed $(\log |S|)^{1/7}\gg (a^2/(\log(3a))^3)^{1/7}$ exceeds $a^{1/6}$ eventually, and $\log(p/|S|)\gg2^a$. The degree $d$ tends to infinity since $H\to0$. Thus any failure of uniform binary growth would give, on the original prime field, an almost invariant set for these two affine maps whose additive doubling diverges at the stated rate. [Expansion of a set plus its dilate at every size](a-dilate-expansion-bound-at-every-set-size-for-slow-binary-multipliers.md)
