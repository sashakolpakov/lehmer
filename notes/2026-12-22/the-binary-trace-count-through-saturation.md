# The binary trace count through saturation

Let $\alpha$ be a nontorsion reciprocal algebraic unit of degree $2d$ with $H=\ln M(\alpha)\le1/100$. Let $2u$ be its number of conjugates on the unit circle. Write $\tau=\alpha+\alpha^{-1}$, $D=\mathbb Z[\tau]$, and

~~~math
     C_0=2,\quad C_1=\tau,\quad C_{i+1}=\tau C_i-C_{i-1}.
~~~

Thus $`C_i=\alpha^i+\alpha^{-i}`$. For any ideal $I$ of finite index $B$ in $D$, or the zero ideal with $B=\infty$, put

~~~math
    Y_m(I)=\left|\left\{\sum_{i=1}^m b_i C_i\bmod I:
                                 b_i\in\{0,1\}\right\}\right|,
                   \qquad S_m(I)=\ln Y_m(I).
~~~

**Theorem.** Uniformly over the unit, length $m\ge1$ and ideal,

~~~math
       \boxed{\displaystyle
       S_m(I)=\min\{mH+u\ln m,\ln B\}+O(d\ln(2d)).}                   \tag{1}
~~~

In particular the error stays bounded at fixed degree as the group size and the length both diverge. This determines the coefficient of $\ln m$ in the [prime-period trace estimate (8)](a-binary-trace-at-prime-order.md#counting-in-the-trace-field). It applies at each prime divisor separately. The correction counts one coordinate per conjugate pair on the circle.

## An upper bound on every fiber

The trace field has degree $d$ since inversion is a nontrivial automorphism fixing $\tau$, and $\alpha$ satisfies a quadratic over the trace field. Its embeddings correspond to inverse pairs. At each embedding choose a member $\lambda$ of the pair with $`|\lambda|\ge1`$. Count both members of complex conjugate pairs of embeddings. Then $`\sum_\lambda\ln|\lambda|=H`$. At the $u$ neutral embeddings the absolute value of a sum is at most $2m$. At the others it is at most $`2|\lambda|^m/(1-|\lambda|^{-1})`$. The product $V$ of these radii satisfies

~~~math
                 \ln V\le mH+u\ln m+O(d\ln(2d)).                    \tag{2}
~~~

Indeed the [disjoint pair discriminant estimate (3) and (4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) pays for the factors with $`|\lambda|`$ near one.

Distinct native sums in the same fiber have difference of absolute norm at least $B$, by the inclusion of its principal ideal in $I$. Scaling the radii to one gives separation at least $(B/V)^{1/d}$ in the maximum norm. Hence the number of distinct native sums in one fiber is at most

~~~math
       (1+2(V/B)^{1/d})^d
            \le \exp\big((mH+u\ln m-\ln B)_++O(d\ln(2d))\big).       \tag{3}
~~~

The same bound with $B=1$ bounds the entire native count from above. Thus a matching lower bound for the native count proves (1) in every quotient.

## Keeping the reflected term in the rounding error

Work with signs instead of bits, which gives the same native cardinality by affine change. Use the real space of the $a=d-u$ contracting conjugates, with conjugate coordinates paired. Let $T$ be the diagonal operator with entries $\lambda^{-1}$ for $`|\lambda|>1`$. It has absolute determinant $e^{-H}$. With $e$ the vector of ones let

~~~math
       P(v)=\sum_{j\ge0}v_j T^j e,\qquad
       Z=P([-1,1]^{\mathbb N_0}).
~~~

The volume of $Z$ is positive by independence of the first $a$ columns. A trace word with signs $`s_j`$ at positions $m-j$, $`0\le j<m`$, has its expanding readings, normalized by $\lambda^{-m}$, equal to

~~~math
        \sum_{j=0}^{m-1}s_j T^j e+
                       T^m\sum_{j=0}^{m-1}s_j T^{m-j}e .             \tag{4}
~~~

For any extension of the signs the difference from $P(s)$ lies in $2T^m Z$. Both the omitted tail and the reflected term lie in $T^m Z$ up to sign. This permits using the volume of the same body on the two sides of the count.

We use the [slice and rounding estimates (5)–(8) for ordinary sums](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#keeping-the-loss-polynomial-in-each-coordinate). We specify the rows and the dimension loss here. For $m>(200d)^{10}$ retain conjugate pairs of unit roots separated from one another and within each pair by at least $m^{-1/2}$. We can keep $h$ pairs with

~~~math
                      (u-h)\ln m\ll d\ln(2d)                         \tag{5}
~~~

by discarding the endpoints of a maximal disjoint list of close pairs and their conjugates. For one root $\mu$ in each retained pair use the real row on $`0\le j<m`$

~~~math
                 U_{\mu,j}=(\mu^{m-j}+\bar\mu^{m-j})/\sqrt2 ,
~~~

extended by zero afterward. These are exactly the neutral trace readings up to scaling. Each row has a conjugate-symmetric coefficient vector of norm one on the retained frequencies, and the vectors for different rows are orthogonal. Thus every real unit combination has coefficient norm one. The [distance estimate (7)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#separating-every-retained-row-from-the-contracting-rows) applies without a change of error, since its proof only uses this normalization and separation.

In detail, set $`K=(P,U)([-1,1]^{\mathbb N_0})`$. The slice of $K$ over zero contains a Euclidean ball of radius $R\gg m/d^3$ by that distance estimate and duality. Taking midpoints with a lift of each point of $Z$ gives

~~~math
                   |K|\ge 2^{-a}|Z|(R/\sqrt h)^h.
~~~

As in the cited rounding estimate, every point in $K/32$ has an infinite sign word matching $P$ exactly with error $O(d^2)$ on each row of $U$. Indeed the contracting rows are unchanged, and each extra row is bounded by $\sqrt2$, so the same column bound for the triangular rounding applies. Keeping $m$ signs gives (4) in the first coordinates with error in $2T^m Z$ and leaves the extra rows unchanged. The tuple of finite readings is determined by the native sum. Volume comparison gives

~~~math
           32^{-a-h}|K|\le Y_m(0)\, 2^a e^{-mH}|Z|(C d^2)^h.
~~~

For $h=0$ omit the factors involving $h$ and use just $P$, with the same rounding at every length. This also handles $m\le(200d)^{10}$ by taking no extra rows, since (5) then holds automatically. Cancelling $`|Z|`$ proves $`S_m(0)\ge mH+u\ln m-O(d\ln(2d))`$. With (3) this finishes (1).

## A Tauberian bound before reduction

Here is a direct comparison for the native coefficients at arbitrary lengths. Write $`Y_n`$ for $`Y_n(0)`$, or for the number of ordinary binary sums of the first $n$ powers of $\alpha$. In the second case reciprocity can be dropped. Use $T$ diagonal on all contracting conjugates, with $a$ their number counted in real dimensions, and use the same definitions of $P,Z$ with this $T$. In both cases let $`a_n=e^{-nH}Y_n`$, with $`a_0=1`$. We have

~~~math
                   a_{n+j}\ge 160^{-a}a_n\qquad(n,j\ge0).            \tag{5}
~~~

Indeed let $`K_\pm`$ be the image of all infinite sign sequences under $P$. The same rounding with no neutral rows gives $`Z/32\subseteq K_\pm\subseteq Z`$. Among the $j$-sign prefixes in the contracting coordinates choose a maximal set $E$ with differences of distinct elements outside $4T^j Z$. Then $`K_\pm\subseteq E+5T^j Z`$ by maximality and the tail bound. Volume comparison gives $`|E|\ge160^{-a} e^{jH}`$.

Use one word for each member of $E$. For traces, put those signs on the $j$ highest indices of a word of length $n+j$ in decreasing order, using all distinct lower trace readings. In (4) the lower ordinary part and the entire reflected part each lie in $T^j Z$, since $T^n Z\subseteq Z$. Thus different upper choices cannot collide. For a fixed upper choice distinct lower readings remain distinct. For ordinary sums use $E$ on the $j$ lowest indices, with the remaining part in $T^j Z$. This proves (5).

Consequently for any integer $`P_*\ge1`$ the two errors

~~~math
 \begin{aligned}
    E_{\rm coeff}&=\sup_{n\ge0}\left|\ln a_n-
                                \ln\binom{n+P_*-1}{P_*-1}\right|,
    \\ E_{\rm series}&=\sup_{0\lt t<1}\left|\ln\left(\sum_{n\ge0} a_n t^n\right)
                                      + P_*\ln(1-t)\right|
 \end{aligned}
~~~

obey $`E_{\rm series}\le E_{\rm coeff}\ll E_{\rm series}+P_*+a`$. To see this, use the [coefficient comparison (20)](binary-sums-in-every-neutral-direction.md#abelian-and-tauberian-estimates). Each use of the factor two from that proof's regularity estimate becomes $160^a$ by (5). It occurs only once in each direction of the coefficient bound. The appropriate exponent $`P_*`$ is $u+1$ for traces and one plus the total number of neutral conjugates for ordinary sums. Thus the two Abelian growth exponents distinguish the two kinds of readings at the same unit.

## One radius in a finite cyclic group

For a finite quotient take $\ell=\ln B$ and $z=e^{-s/\ell}$ with $s>0$ fixed. Consider the geometric average

~~~math
               A_s=(1-z)\sum_{m\ge0} S_m(I) z^m .
~~~

For each fixed unit, as $B\to\infty$ through any sequence of ideals, we have

~~~math
 \boxed{\displaystyle
       A_s=(1-e^{-s/H})\left(\frac{H\ell}{s}+u\ln\ell\right)
                    +O_{\alpha,s}(1).}                              \tag{6}
~~~

To prove this let $M$ have probabilities $(1-z)z^m$ on nonnegative integers. On $M\ge1$ replace $\ln M$ by $\ln\ell$ in (1) at bounded mean cost, since $`\mathbb E[|\ln(M/\ell)|\,;\, M\ge1]=O_s(1)`$. This follows by summing below $\ell$ with weights at most $s/\ell$ and using $\ln x\le x$ above one. The $M=0$ adjustment costs $`O_{\alpha,s}(\ln\ell/\ell)`$. For $x\ge0$,

~~~math
           \mathbb E\min(M,x)=\int_0^x \Pr(M>t)\,dt
                 =\frac{\ell}{s}(1-e^{-sx/\ell})+O(1),
~~~

by comparing $z^{\lfloor t\rfloor+1}$ with $z^t$. Apply this at $x=(\ell-u\ln\ell)/H$ and expand the exponential to first order in $\ln\ell/\ell$. This proves (6).

In the [prime-period test (1)](a-binary-trace-at-prime-order.md#a-finite-test), compute $`A_s`$ directly with $B=p$ and the recurrence modulo $p$. It is a finite calculation since the sequence is periodic and one nonzero term repeated $p-1$ times covers the group. Uniform exponential growth of the original binary powers is equivalent to

~~~math
        \limsup_{\substack{q\to\infty\\q\ \mathrm{prime}}}
             \ \min_{p,y}\frac{A_1}{\ln p}>0.                        \tag{7}
~~~

Here the minimum uses $p\equiv\pm1\bmod q$, $p\le2^q$, and traces of exact period $q$, with value one for an empty test. Under uniform growth use the variable length version of the prime-period test with $m=\lfloor\ln p\rfloor$. This length tends to infinity uniformly and is below $q$. Monotonicity of $`S_j`$ and $z^m\ge e^{-1}$ give (7). Conversely if growth fails, choose arbitrarily small fixed $H>0$ and the [single trace for every large prime period](a-binary-trace-at-prime-order.md#one-trace-for-each-prescribed-prime-period). Its quotients at any prime divisor have $`A_1/\ln p\to H(1-e^{-1/H})`$ by (6), forcing the limsup to vanish.

## Recovering an integer from two averages at the same radius

For the examples produced by failure we can take $H\le \ln(49/48)/12$. For any fixed reciprocal unit in this smaller range take an odd order quotient and set

~~~math
       J_s=\frac{1-z}{B}\sum_{m\ge0}Y_m(I)z^m,\qquad
                 f(x)=\frac{1-x}{\ln(1/x)}\quad(0\lt x<1).
~~~

Then for fixed $s>0$ we have

~~~math
 \boxed{\begin{aligned}
      -\ln J_s&=\frac{s}{H}\left(1-\frac{u\ln\ell}{\ell}\right)
                             +O_{\alpha,s}(1/\ell),
      \\ \frac{A_s-\ell f(J_s)}{1-f(J_s)}
                       &= u\ln\ell+O_{\alpha,s}(1).
 \end{aligned}}                                                       \tag{8}
~~~

In particular divide the second expression by $\ln\ell$ and round to the nearest integer. For all sufficiently large quotients the answer is exactly the number of pairs on the circle. Neither $H$ nor the degree is needed in that calculation.

Indeed let $T$ be the first width representing a uniform random residue in the quotient. The first width $N$ representing **every** residue is

~~~math
              N=(\ell-u\ln\ell)/H+O_\alpha(1)
~~~

by [exact trace coverage (3)](exact-coverage-by-a-fixed-number-of-traces.md#the-exact-images). Since $`\Pr(T\le m)=Y_m(I)/B`$, summing the geometric series gives $`J_s=\mathbb E z^T`$. For $0\le j\le N$ the native upper bound (1) gives $`\Pr(T\le N-j)\ll_\alpha e^{-Hj}`$. In this bound $m=0$ is covered by $`Y_0=1`$ and $`e^{NH}\ll_\alpha B`$. Thus $`\mathbb E(N-T)=O_\alpha(1)`$ and, more precisely,

~~~math
          J_s=z^N(1+O_{\alpha,s}(1/\ell)),
~~~

by the same exponential tail and $e^x-1\le x e^x$ for $x\ge0$. This proves the first line. Put $x=s/H$ and $h=u\ln\ell/\ell$. Taylor expansion gives

~~~math
       \ell f(J_s)=\ell\frac{1-e^{-x}}x
                 +u\ln\ell\left(\frac{1-e^{-x}}x-e^{-x}\right)
                 +O_{\alpha,s}(1).
~~~

Subtract from (6) and use $`1-f(J_s)\to1-(1-e^{-x})/x>0`$. The error from replacing the limiting denominator by the actual one is $`O_{\alpha,s}((\ln\ell)^2/\ell)`$ in the quotient. This proves (8).

Here is a more restrictive version of the finite problem in (7). At $s=1$ keep only the tests for which

~~~math
         \left|\frac{A_1-\ell f(J_1)}{1-f(J_1)}
                          -k\ln\ell\right|\le\sqrt{\ln\ell}
          \quad\text{for some integer }0\le k\le\sqrt{\ln\ell}.       \tag{9}
~~~

All quantities in this test are computed in a cyclic group, with $\ell=\ln p$. At large prime periods $p$ is odd and $`0<J_1<1`$. The following statement is equivalent to uniform exponential growth.

**For some $c>0$ and infinitely many prime periods, every retained test satisfies $`J_1\ge c`$.**

Under uniform growth, $`A_1/\ell`$ is bounded below on the periods in (7). By (9), $`A_1/\ell=f(J_1)+o(1)`$ uniformly there. Since $f(x)\to0$ as $x\downarrow0$, the asserted lower bound follows. Conversely a fixed sufficiently small unit from failure gives at every large prime period a test obeying (9) with $k=u$ and $`J_1\to e^{-1/H}`$. These limits can be arbitrarily small under failure, excluding the assertion.

In probability terms, a lower bound on $`J_1`$ is equivalent, up to absolute changes in the constants, to covering a fixed positive proportion of residues by a width at most a fixed multiple of $\ln p$. In fact
$`e^{-C}\Pr(T\le C\ell)\le J_1\le\Pr(T\le C\ell)+e^{-C}`$. The existence of the required constants remains open.
