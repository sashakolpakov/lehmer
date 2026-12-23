# One multiplier and a fixed cutoff for every stride

The following test only uses ordinary binary sums in a prime cycle. One splits a word into its even and odd positions, then into its three residue classes, and so on. Every list restarts with weight one and uses the **same multiplier**. The cutoff for the joint count is fixed throughout.

## The finite counts

Put $B=2^n$ for $n\ge1$. Choose a prime $`2^{B^3}<p\le 2^{B^6}`$ and $x$ of order at least $`\lceil\log_2 p\rceil`$ modulo $p$. On a binary word $b$ of length $B$ form

~~~math
       U_{i,a}(b)=\sum_{j\ge0,\ a+ij\lt B} b_{a+ij}x^j\bmod p
                 \qquad(1\le i\le t,\ 0\le a\lt i).
~~~

Write $`Y_t`$ for the number of distinct arrays of these readings. They all use the same word. Let $`T_n`$ be the greatest integer $t\in[1,B]$ for which some such input satisfies

~~~math
                          \boxed{Y_t^{150}\le 2^B.}                  \tag{1}
~~~

Use zero if there is no success. Write $`A(s)=(1-e^{-s})\sum_{n\ge1} T_n e^{-sn}`$. These coefficients differ from those of the [test with one reading per column](a-tauberian-jump-for-simultaneous-binary-sums.md).

**Theorem.** Unconditionally $`T_n\ll(n/\ln n)^3`$ as $n\to\infty$. Moreover $`T_n`$ is nondecreasing **at every index**. Of the following two cases exactly one holds.

* Under uniform exponential growth for ordinary binary sums, $`T_n`$ is eventually constant.
* Under failure, $`T_n\to\infty`$. For infinitely many integers $N$, **every** $`N\le n<2N`$ satisfies $`T_{2n+1}\ge T_n+1`$.

At every index $m$ where $`T_m>T_{m-1}`$, set $s=u/m$ for any $u>0$. Then

~~~math
     \boxed{\displaystyle
        -sA'(s)\ge u e^{-u},\qquad
        A(s)-A(2s)\ge e^{-u}(1-e^{-u}).}                             \tag{2}
~~~

Under failure the two upper limits as $s\downarrow0$ are at least $1/e$ and $1/4$, respectively. Under uniform growth both expressions tend to zero. In particular the following purely integer statement suffices and remains open.

> For each sufficiently large $N$ there is at least one $n$ in $[N,2N)$ for which $`T_{2n+1}=T_n`$.

Uniform growth means that for all large primes $p$ and every multiplier of order at least $`m=\lceil\log_2 p\rceil`$ there are at least $e^{cm}$ distinct subset sums of its first $m$ powers, with an absolute constant $c>0$. The auxiliary arrays use only the shorter lengths specified above.

## A strict margin at every passing input

Put $\lambda=(\ln2)/150$. We prove two statements.

1. Every successful input gives a nontorsion algebraic unit of degree $d$ and log measure $H$ with

~~~math
          tH\le\lambda-\frac{\ln2-\lambda}{B-1},\qquad
                    d\,t(t+1)/2\le B/150 .                           \tag{3}
~~~

2. Given any nontorsion unit of degree $d$ with $`H<\ln2`$ and $d\le B$, for $B\ge512$ there exists an admissible input with

~~~math
                 \ln Y_t\le BtH+\frac{d\,t(t+1)}2\ln(8B).           \tag{4}
~~~

A passing input has $B\ge512$. The first two bits alone give four different first readings because the order is greater than two, so (1) gives $B\ge300$ and $B$ is a power of two. The first reading alone has a nonzero ternary collision. Remove initial zero coefficients, normalize the sign and take a monic irreducible factor $P$ vanishing at $x$ modulo $p$. A root $\alpha$ of $P$ is a unit and cannot be torsion, since its degree is below $B$ while the order of $x$ exceeds $B^3$ and a cyclotomic order $r$ satisfies $r\le2\varphi(r)^2$. We have $H=\ln M(P)\le(\ln B)/2$ by Parseval and Jensen. Every ternary polynomial $g$ of degree below $B$ satisfies

~~~math
             g(x)=0\bmod p\quad\Longleftrightarrow\quad P\mid g.
~~~

The forward implication holds because a nonzero norm of $g(\alpha)$ has log at most $`d\ln B+BH<\ln p`$, and the reverse follows by evaluation.

Write a word difference as $`f(X)=\sum_{a<i} X^a f_a(X^i)`$ at stride $i$. Equality at the $i$ readings means exactly that $`P\mid f_a`$ for all $a$, or equivalently $P(X^i)\mid f(X)$. For the reverse direction decompose the quotient into the same residue classes. Thus the array detects divisibility by

~~~math
                            Q_t(X)=\prod_{i=1}^t P(X^i).              \tag{5}
~~~

All roots are simple and different factors are coprime since their roots have distinct absolute logarithmic heights $H/(id)$. Reducibility of a substitution causes no loss here. In particular $`\ln M(Q_t)=tH`$. Since there is a collision, $`\deg Q_t<B`$, and the first $`\deg Q_t`$ bits are independent, giving the second bound in (3).

For completeness use the contracting roots of $`Q_t`$ with conjugate symmetry. Their total log contraction is $tH$ by the unit product formula, and the vector of ones is cyclic by interpolation. The [volume estimate with endpoint gain (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives

~~~math
                        \ln Y_t\ge (B-1)tH+\ln2 .
~~~

Its small contraction condition $tH\le1/50$ follows by the same argument as for [distinct column factors](a-tauberian-jump-for-simultaneous-binary-sums.md#from-a-passing-word-to-distinct-factors). A real root or conjugate pair costing at least $1/100$ gives distinct sums on every 140th bit. Otherwise if $tH\ge1/50$ select blocks of combined loss in $[1/100,1/50)$ and use the volume bound there. Both contradict (1). This proves (3).

For (4) choose a prime as in the [value argument](a-tauberian-jump-for-simultaneous-binary-sums.md#from-a-low-measure-to-one-common-input) using $P$ itself. With $Y=2^{B^3}$ it gives a prime above $Y$ and at most $(3Y^6)^d\le 2^{B^6}$, with a root $x$ of order above $B^{14}$, since $d\le B$. Each list of length $l$ has at most $(8B)^d e^{lH}$ sums at $\alpha$ by packing in the embeddings, hence also at $x$. Multiply over lists, using total length $tB$ and $t(t+1)/2$ lists.

Here the prime argument works for every $B\ge512$. With $Z=Y^6$, the product of the absolute values of $P$ at the integers in $(Z,2Z]$ has log at least $5dZ\ln Y$. The primes through $Y$ contribute at most $dZ(2\ln Y+2)+7d^2Y\ln Y\le3dZ\ln Y$ by the valuation sum at the link. Each larger prime contributes at most $7d^2(Z/Y+1)\ln Y$. This leaves at least $Y/(7d)$ distinct primes above $Y$, whereas the base-two log of the product of the resultants excluding orders through $B^{14}$ is at most $`2B^{28}<Y/(7d)`$. Also $(3Z)^d\le 2^{B^6}$.

## Concatenation removes the delay

Suppose $t$ passes at index $m$. Let $P$ and $`Q_t`$ be the polynomials from (3) and (5) at width $B=2^m$. For any $n\ge m$ put $B'=2^n$ and $l=B'/B$. Choose the new admissible prime and root of $P$ from the proof of (4) at width $B'$. This is possible since $d\le B'$ and $`H<\ln2`$ by (3).

Split the longer word into $l$ consecutive blocks of length $B$. If the old outputs agree on each pair of corresponding blocks, each difference polynomial $`f_j`$ is divisible by $`Q_t`$. Thus

~~~math
                     Q_t(X)\mid \sum_{j=0}^{l-1} X^{jB} f_j(X) .
~~~

By the residue decomposition proving (5), every reading at the new prime agrees. There is no need for a block boundary to be a multiple of any stride. The number of new arrays is at most $`Y_t^l\le 2^{B'/150}`$. This proves monotonicity.

The [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) applied to the minimum through degree $B$ gives the stated estimate on $`T_n`$ by (3). As in the [moving degree comparison](a-tauberian-jump-for-simultaneous-binary-sums.md#a-comparison-with-moving-degree-cutoffs), the minimum can be taken at a unit with no torsion quotients of distinct conjugates by minimizing the degree among ties.

Let $`h_*`$ be the infimum of positive log measures of algebraic units. For each fixed $t\ge1$, (3) and (4) show that passage eventually holds exactly when $`t h_*<\lambda`$. In particular at equality there are no late successes. If $`h_*>0`$ the sequence is eventually constant since (3) bounds all successful $t$. Otherwise $`T_n\to\infty`$. These are the stated growth alternatives by the [ordinary binary equivalence](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums).

In the latter case there are arbitrarily late jumps at indices $m$. For $N=\lfloor m/2\rfloor$ and $`N\le n<2N`$ we have $`n<m\le2n+1`$, giving $`T_n<T_{2n+1}`$. This proves the finite-window assertion.

## The two Abel kernels

Set $`T_0=0`$. Monotonicity gives the exact identity

~~~math
         A(s)=\sum_{m\ge1} J_m e^{-sm},\qquad
         J_m=T_m-T_{m-1}\in\mathbb Z_{\ge0}.
~~~

All differentiated series converge absolutely at positive $s$ by the polynomial bound on $`T_m`$. Retaining a single jump at $s=u/m$ gives

~~~math
         (-s)^j A^{(j)}(s)\ge J_m u^j e^{-u}\quad(j\ge1),\qquad
         A(s)-A(2s)\ge J_m e^{-u}(1-e^{-u}).
~~~

This proves (2). Take $u=1$ for the first derivative and $u=\ln2$ for the difference. Under uniform growth only finitely many jumps occur, giving the zero limits. Conversely even the strict upper bound $`\limsup_{m\to\infty}[A((\ln2)/m)-A((2\ln2)/m)]<1/4`$ would exclude infinitely many jumps. Positivity alone leaves this upper bound open.
