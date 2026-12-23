# A fixed repeat count for every cycle of inputs

In the [all-prefix problem](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md#the-question-in-a-cyclic-group) both end states can be chosen freely. We show that under failure of uniform growth, one fixed number of repetitions suffices to close the state path for **every** input word. There is also a criterion in finite quotient rings that uses only a final value, without any state bound. The counting obstruction there is independent of the number of repetitions.

## Closed paths in a prime cycle

Use $`n=\lceil\log_2p\rceil`$ at an odd prime $p$, a multiplier $x$ of order at least $n$, and the sets

~~~math
 \begin{aligned}
     w&=\lceil\log_2\log_2(4n)\rceil,
     \\ C_x&=\left\{\sum_{h\lt w}c_h x^h\bmod p:
                       c_h\in\mathbb Z,\ |c_h|\le n^3\right\},
     \\ B_x&=\left\{\sum_{h\lt w}c_h x^h\bmod p:
                       c_h\in\mathbb Z,\ |c_h|\le n\right\},
 \end{aligned}
~~~

where the exponents start at zero. Given positive integers $q,M,l$ with $q\ge2$ and $q\mid l$, take an input $u$ of length $l$ and repeat it $M$ times. Ask for a closed path

~~~math
   u_{j\bmod l}-b_j=y_j-xy_{j+1}\pmod p
                 \quad(0\le j\lt Ml),\qquad y_{Ml}=y_0,                 \tag{1}
~~~

with all $`y_j\in C_x`$ and $`b_j\in\{0,1\}`$, with $`b_j=0`$ unless $q\mid j$. Thus the vertices can be taken to be $(y,j\bmod q)$, and a letter allows either one or two transitions before restricting to the state set.

**Theorem.** Uniform exponential growth of the ordinary binary subset sums is equivalent to the following statement.

> There is a fixed $q\ge2$ such that for every fixed $M\ge1$, at every sufficiently large prime and every eligible $x$, each multiple $l$ of $q$ in $[n,n+w]$ has some binary input word for which (1) is impossible.

The same assertion works for inputs from $`B_x`$. Under failure, for every fixed $Q\ge2$ a single $M$ and a bound on $l-n$ independent of $n$ work simultaneously for all $2\le q\le Q$ and all choices of allowed residue modulo $q$. Here $l$ is common to these strides and may be chosen separately at each $n$. As in the all-prefix problem, this occurs at a positive lower proportion of the primes in each sufficiently large dyadic interval, with one multiplier of order between $p^{1/2+\beta}$ and $(p-1)/2$ for some fixed $\beta>0$.

Indeed if all binary inputs are accepted, apply (1) on just the first $n$ letters of an arbitrary word extended to length $l$. The log count of binary sums there is at most

~~~math
          \lceil n/q\rceil\ln2+2w\ln(2n^3+1).
~~~

Under a uniform exponential lower bound, sufficiently large fixed $q$ gives a contradiction independently of $M$. We prove the assertion under failure below.

## A finite ring criterion without any carry bound

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$ and put $d=\deg P$, $H=\ln M(P)$, $O=\mathbb Z[\alpha]$. For $l\ge1$ use the finite additive group $`R_l=O/(\alpha^l-1)O`$. For $M\ge1$ there is a natural injection

~~~math
        \iota_{l,M}:R_l\longrightarrow R_{Ml},
         \qquad u\longmapsto (1+\alpha^l+\cdots+\alpha^{(M-1)l})u .
~~~

This is well defined and injective by factoring $\alpha^{Ml}-1$ and cancelling the nonzero geometric sum in $O$.

Consider the condition on $P,q$ that there exists one integer $M\ge1$ such that for every positive multiple $l$ of $q$,

~~~math
    \iota_{l,M}(R_l)\subseteq
       \left\{\sum_{0\le j\lt Ml,\ q\mid j} b_j\alpha^j\bmod(\alpha^{Ml}-1)O:
                                   b_j\in\{0,1\}\right\}.
~~~

Then

~~~math
 \boxed{\begin{aligned}
       qH<1/100,\qquad \mathbb Q(\alpha^q)=\mathbb Q(\alpha)
          &\ \Longrightarrow\ \text{the condition holds},
      \\ \text{the condition holds}
          &\ \Longrightarrow\ qH\le\ln2,\qquad
                         M O\subseteq\mathbb Z[\alpha^q].
 \end{aligned}}                                                       \tag{2}
~~~

The second line uses any $M$ witnessing the condition. In particular, the exponent of the additive quotient $O/\mathbb Z[\alpha^q]$ must divide $M$. The counting bound has no factor $M$, even though the binary word has length $Ml$ and the problem imposes no restriction on intermediate states. The same implications apply if the condition is imposed only for all sufficiently large multiples $l$.

A uniform positive gap in $H$ is therefore equivalent to the existence of one absolute $q$ for which every such $P$ fails the condition. In the vanishing case choose a unit of arbitrarily small measure after grouping conjugates by torsion quotients, as in [the simultaneous choice (2)](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md#choosing-one-unit-for-all-the-strides). This ensures degree preservation through all powers.

## Periodic lifting by repeating one segment

Write $S$ for the backward shift. Let $q$ satisfy the assumptions in the first line of (2). By [the sparse correction construction](sparse-torus-coding-with-nearly-independent-binary-solutions.md#using-a-sparse-set-for-the-correction) in dimension one with step $q$, for every phase sequence $z$ satisfying $P(S)z=0$ modulo one there is a bounded real sequence $v$ with

~~~math
        v\bmod1=z,\qquad P(S)v=b,\qquad |v|\le C
~~~

for a binary sequence $b$ supported on any prescribed residue modulo $q$. Indeed the minimal polynomial of $\alpha^q$ has log measure $qH$ and the relative degree is one. We may increase the constant $C$ to hold for all choices of residue.

Suppose $z$ has period $l$ and $q\mid l$. At the boundaries $jl$ inspect the $d$ entries of $v$ just before the boundary. In each position the fractional part is fixed across all $j$. Thus the number of possible real boundary vectors is at most

~~~math
                    D=(2\lceil C\rceil+1)^d ,
~~~

independent of the period. Among the first $D+1$ boundaries there is a repeated vector. Repeat the segment between them in both directions. The last $d$ values before its two ends agree, so every recurrence equation across the join holds. This also works when the segment has length less than $d$, by iterating the equalities across the join. The phases and allowed residue are unchanged. This gives a solution of period $ml$ with $1\le m\le D$. A single $M=D!$ therefore works for every period and every target.

Now take any integer word $u$ of period $l$. Since $P$ has no root of unity, $P(S)$ on real $l$-periodic sequences is invertible. Solve $P(S)v^0=u$ there. Apply the preceding construction to $z=v^0\bmod1$. It gives an **integer** sequence $c=v^0-v$ of period $Ml$ with

~~~math
                         u-b=P(S)c .                                  \tag{3}
~~~

No bound on $v^0$ was used. Evaluating a word at $\alpha$ identifies the quotient of integer $l$-periodic sequences by $P(S)$ with $`R_l`$. Indeed $S$ is multiplication by $X$ in $\mathbb Z[X]/(X^l-1)$, and further quotienting by $P$ gives $O/(\alpha^l-1)O$. Repeating $u$ corresponds to $`\iota_{l,M}`$, so (3) proves the first line of (2).

## Recovering the cost of a single period

Assume the ring condition and set $N=Ml$. The phases of the periodic real inverses $v^0=P(S)^{-1}u$ of integer words of period $l$ are in bijection with $`R_l`$ by the preceding quotient description. The ring condition is exactly (3) with integer periodic $c$. Thus each phase has a real lift $v=v^0-c$ of period $N$ with $P(S)v=b$ sparse binary.

Use an unbounded sequence of multiples $l$ of $q$ for which, at every unit-circle root $\zeta$ of $P$,

~~~math
                 |1-\zeta^l|\ge c_0,\qquad
                 |1-\zeta^{Ml}|\ge c_0                               \tag{4}
~~~

for fixed $`c_0>0`$. This is elementary. For $l=q(k+j)$ with $j=0,\ldots,2d$, each of the at most $2d$ tests rules out at most one $j$ for a sufficiently small fixed $`c_0`$. The rotations through these finitely many offsets are distinct for each test since $\zeta$ is nontorsion.

The group order is the absolute determinant of multiplication by $\alpha^l-1$ on the power basis. By (4),

~~~math
        |R_l|=\prod_{P(\xi)=0}|1-\xi^l|=\exp(lH+O_{P,M,q}(1)).
~~~

On the other hand $v=P(S)^{-1}b$ on the $N$-cycle has sup norm $`O_{P,M,q}(l)`$. To verify this, decompose $1/P$ into simple fractions. At a unit root $\zeta$ the inverse of $1-S/\zeta$ is

~~~math
             \frac{\sum_{j=0}^{N-1}\zeta^{-j} S^j}{1-\zeta^{-N}},
~~~

of norm at most $`N/c_0`$. Off the circle use the convergent geometric expansion in one of the two directions. This is the only place a large inverse at a neutral root might affect the count.

Fix the first $l$ output bits, with at most $2^{l/q}$ choices. On this first block the differences of the corresponding lifts belong to the real space solving $P(S)v=0$ on the interior equations. This space has dimension $d$ for $l\ge d$. Its ball of radius $O(l)$ in the sup norm admits a cover by $O(l^d)$ balls of any fixed positive radius, by the volume comparison in that normed space. Two distinct $l$-periodic phases in our list are separated on this first block by at least $`1/\sum_j|P_j|`$, where $`P(X)=\sum_j P_jX^j`$. Indeed if they were closer in the sup circle metric, the centered real difference repeated periodically would have $P(S)$-image integral of modulus less than one, hence zero. Invertibility on the cycle forces equality. A sufficiently small covering radius thus gives

~~~math
                 |R_l|\ll_{P,M,q}2^{l/q} l^d .
~~~

Letting $l$ tend to infinity proves $qH\le\ln2$.

For the integral conclusion, fix any integer $k\ge2$. Choose a sufficiently large multiple $l$ of $q$ for which $\alpha^l=1$ modulo $kO$. Such multiples exist since $\alpha$ acts invertibly on the finite group $O/kO$. Then the image of the geometric sum modulo $kO$ is $M$, and the ideal $(\alpha^{Ml}-1)O$ vanishes there. The sparse outputs belong to $\mathbb Z[\alpha^q]$. We obtain

~~~math
                       MO\subseteq\mathbb Z[\alpha^q]+kO .
~~~

Intersect over all $k$. The quotient of $O$ by this additive subgroup is finitely generated, and the intersection of its multiples by all $k\ge2$ is zero. This proves the second assertion of (2), including equality of the two rational fields.

## Closing the paths at the actual prime

Assume uniform growth fails. Choose one unit with no torsion quotient of distinct conjugates and $`H<1/(100Q)`$. Use the [prime reductions of this unit](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md#choosing-one-unit-for-all-the-strides) with the stated order and density. Take the maximum $D$ of the boundary counts over the finitely many pairs of stride and residue, and put $M=D!$.

Let $`q_0`$ be the least common multiple of $1,\ldots,Q$. Choose $l$ a multiple of $`q_0`$ between $n$ and $`n+q_0(d+1)`$ for which $`|1-\zeta^l|\ge c_0`$ at every neutral root. The same finite-offset argument as in (4) gives such a choice, with a possibly different constant. Eventually $l\in[n,n+w]$ since $w\to\infty$. The inverse on the $l$-cycle then has norm $`O_P(l)`$, with the constant also allowed to depend on $Q$.

For $`u_j\in B_x`$ choose coefficients $`a_{j,h}\in[-n,n]\cap\mathbb Z`$ representing them, extended periodically in $j$ with period $l$. Take the integer input $`U_j=\sum_{h<w}a_{j-h,h}`$ on the cycle. It has modulus at most $nw$. The periodic inverse of $U$ therefore has norm $`O_{P,Q}(n^2 w)`$. Applying (3) yields an integer sequence $c$ of period $Ml$ bounded by the same order. Define

~~~math
   y_j=\sum_{h=0}^{d-1}x^h\sum_{k=h+1}^d P_k c_{j+h-k}
          -\sum_{h\lt w}\sum_{i=j-h}^{j-1}a_{i,h}x^{i+h-j}
                            \pmod p .
~~~

The second sum is empty at $h=0$. As in the [all-prefix calculation](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md#getting-the-states-at-all-prefixes-simultaneously), subtracting $`xy_{j+1}`$ gives $`u_j-b_j`$ by $P(x)=0$. All terms are periodic and each coefficient of the state polynomial is $`O_{P,Q}(n^2 w)`$, at most $n^3$ eventually. Since $d\le w$ eventually, the states lie in $`C_x`$. Thus (1) holds for every requested input on that same cycle and with the same number of repetitions. This completes the proof.

The obstruction still needed is to rule out the fixed repeat count for at least one absolute stride.
