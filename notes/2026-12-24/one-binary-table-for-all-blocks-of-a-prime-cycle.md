# One binary table for all blocks of a prime cycle

## A question about integer polynomials

Fix an integer $q\ge2$. For an integer $k\ge1$ put $t=4k+1$ and $m=qt$. A binary table is any function

~~~math
                 f:\{0,1\}^{m}\longrightarrow\{0,1\}^{t}.
~~~

For each input row $a$ form the integer polynomial

~~~math
 \boxed{\displaystyle
   P_a(T)=T^{qk}(T^{2qk}-1)\sum_{i=0}^{m-1} a_i T^i
            -\sum_{j=0}^{t-1}\big(f_j(a)-f_j(0)\big)T^{2qj}.}        \tag{1}
~~~

Take the monic gcd over the rationals of the nonzero $`P_a`$ and remove all factors $T$. Call the result $`G_f`$. This is well defined. For the input with just bit $1$ set, the two input exponents are not divisible by $q$ and the output exponents are all divisible by $q$. That polynomial is nonzero, with both extreme nonzero coefficients equal to units. Hence $`G_f`$ is monic integral with unit constant term by Gauss's lemma.

**Question.** Does there exist one integer $q\ge2$ for which $`G_f`$ is a product of cyclotomic polynomials, allowing repetitions and the empty product, for **every** $k\ge1$ and every binary table?

This is equivalent to the uniform exponential lower bound for ordinary subset sums of powers in prime cycles. The question is open. For each specified $q,k$ only finite data are involved. There is no bound here on how far the test over $k$ needs to go.

## Why the same table works indefinitely

Let $x$ be a common nonzero root of (1) in a field, with $x^{2qk}\ne1$. Concatenate $l$ input rows $a^{(0)},\ldots,a^{(l-1)}$ and let $U$ be the reading of those $lm$ bits at $x$. Multiply the identities by $x^{bm}$ for $`0\le b<l`$ and add. Then

~~~math
     y_l+x^{qk}(x^{2qk}-1)U
               =\sum_{b=0}^{l-1}\sum_{j=0}^{t-1}
                          f_j(a^{(b)})x^{bm+2qj},                   \tag{2}
~~~

where $`y_l`$ is the sum on the right for all-zero input.

All output positions are multiples of $q$, and **no two coincide**. Equality would give $(b-b')t=2(j'-j)$. Since $t$ is odd, $b-b'$ would be even, and then $`|j'-j|<t`$ forces equality of both indices. After division by $q$, the positions from one row run through every other site in two consecutive blocks of length $t$. Successive rows use opposite parities on their common block. For a two-sided infinite list of blocks every multiple of $q$ occurs exactly once, since for each integer $v$ the congruence $2j\equiv v\bmod t$ determines $`0\le j<t`$, then $b=(v-2j)/t$.

Thus the output in a block of length $m$ is determined by the input in that block and the preceding block. There is one extra block at the end of a finite list. The right side of (2) has at most $2^{lt}$ possible values. For $`A_N(x)=\sum_{i=0}^{N-1}\{0,x^i\}`$, padding the last input with zeros yields

~~~math
                  \ln|A_N(x)|\le \lceil N/m\rceil t\ln2.            \tag{3}
~~~

The same formulas hold with no arithmetic reduction at a complex common root. The disjoint output positions give more than a cardinality estimate. They implement the same binary rule at every block, with no choices depending on the other input rows.

## Equivalence with the prime bound

Call $x$ eligible at the prime $p$ if it has multiplicative order at least $`N=\lceil\log_2p\rceil`$. Suppose $`\ln|A_N(x)|\ge cN`$ at every eligible input for all sufficiently large primes. Choose $q>\ln2/c$. If any $`G_f`$ has a noncyclotomic irreducible factor, choose one root $\alpha$ of that factor. It is a nontorsion algebraic unit. The [fixed-source prime estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source) supplies eligible reductions at arbitrarily large primes. The identities (1) survive every such reduction. With $k$ fixed and $N\to\infty$, (3) contradicts the choice of $q$.

Conversely, suppose uniform growth fails. Fix any $q\ge2$. Use the [simultaneous inclusion (12)](reading-finite-quotients-from-translates-of-binary-sums-in-a-prime-cycle.md#exact-inclusion-with-a-difference-of-two-powers) with maximum stride $2q$. Its proof supplies a fixed nontorsion unit $\alpha$, an integer $K$ and a set of positive lags with bounded gaps, all divisible by $2q$. In the algebraic reading, at every sufficiently large length $N$ and each such lag $l\le N-2K$ one has

~~~math
        y+(\alpha^l-1)
               \sum_{i=K}^{N-K-l-1}\{0,\alpha^i\}
                  \ \subseteq
              \ \sum_{0\le 2qj\lt N}\{0,\alpha^{2qj}\}.                    \tag{4}
~~~

Indeed the proof there constructs the inclusion in the order before reducing it at a prime. Choose $k$ with $l=2qk$ among the allowed lags and take $N=2m=2q(4k+1)$. As soon as $qk\ge K$ the $m$ positions starting at $qk$ lie inside $[K,N-K-l)$. The required right margin follows from $N-l-(qk+m)=q(k+1)$. Exactly $t$ positions occur on the right of (4). For each input on those $m$ consecutive sites choose one binary representation on the right, giving $f(a)$. Subtract the representation of the zero input. This is precisely $`P_a(\alpha)=0`$ for every $a$. Thus $`G_f`$ contains the minimal polynomial of $\alpha$.

In fact one fixed noncyclotomic factor works for a set of $k$ with bounded gaps, with a table chosen separately at each such $k$. Each individual table continues to work at the eligible reductions of that unit, for arbitrarily long concatenations.

## An obstruction from changing one bit

Suppose a table has a nontorsion common root. Write $`C_v`$ for the explicit constants in the [short equation theorem](short-equations-with-arbitrary-coefficients-at-every-prime.md#a-uniform-bound-up-to-translation). For any integer $w\ge1$ put

~~~math
                 E_w=\sum_{j=1}^w 2^j C_{j+1}.
~~~

There is a set of at most $`E_w`$ residue classes modulo $2q$ such that **outside these classes**, flipping input bit $i$ changes more than $w$ output bits at every input row.

Indeed reduce at one prime large enough that the order of $x$ exceeds $2m$ and $p>2^{2m}$. Any flip with at most $w$ changed outputs gives, up to reversing the flip,

~~~math
               x^{qk}(x^{2qk}-1)x^i
                    =\sum_{\nu=1}^j \varepsilon_\nu x^{2q l_\nu},
                \qquad 1\le j\le w,\quad \varepsilon_\nu\in\{-1,1\}.
~~~

Remove vanishing subsums on the right until there are none. The whole equation is now nondegenerate, since a proper vanishing subsum using the left side would leave a nonempty vanishing complement. For fixed $j$ and ordered signs there are at most $`C_{j+1}`$ solutions up to simultaneous translation of the exponents, using the nonzero coefficient on $x^i$ as one fixed coefficient. All right exponents are multiples of $2q$, so a translation relating two solutions preserves $i\bmod 2q$. Taking the union proves the assertion.

For example, for all large $q$ take

~~~math
              w=\left\lfloor\frac{\ln\ln q}
                                    {20\ln\ln\ln q}\right\rfloor .
~~~

Then $`E_w=o(q)`$, since $`\ln\ln E_w\le (3+o(1))w\ln w`$ from the displayed constants in the cited theorem. Each exceptional residue accounts for at most $\lceil t/2\rceil$ input bits. Hence, at **every row**, some output bit changes under at least $(1-o(1))qw$ of the $m$ possible single-bit flips. This follows by summing the numbers of changes and dividing by $t$. In particular a fixed constant times $q$ sensitive positions per output bit cannot suffice.

There is a corresponding degree obstruction. The average, over output coordinates, of the degrees of their real multilinear Boolean polynomials is at least $(1-o(1))qw$. For each output bit use its sign function $`g=(-1)^{f_j}`$. In the orthonormal basis of products of input signs, the mean number of input flips changing $g$ is $`\sum_S |S|\widehat g(S)^2`$ by subtracting the flipped expansion and applying Parseval. This is at most its degree since the squared coefficients sum to one. Sum over output bits and use the row bound on the total changes.

## The algebraic index paid by the table

Let $\alpha$ be any nontorsion common root and write

~~~math
       d=[\mathbb Q(\alpha):\mathbb Q],\quad H=\ln M(\alpha),\quad
       \beta=\alpha^{2q},\quad \theta=\alpha^{qk}(\alpha^{2qk}-1).
~~~

Then $d\le t$, $\mathbb Q(\alpha)=\mathbb Q(\beta)$ and, with $I=[\mathbb Z[\alpha]:\mathbb Z[\beta]]$,

~~~math
                  \boxed{\displaystyle mH\ge d\ln q+2\ln I.}         \tag{5}
~~~

The singleton input rows put $\theta\alpha^i$ in the integer span of $1,\beta,\ldots,\beta^{t-1}$ for $`0\le i<m`$. Since $\theta\ne0$, the dimension of their rational span is $\min(d,m)$, forcing $d\le t$. The ratio of the second to the first gives equality of fields. Writing $O=\mathbb Z[\alpha]$ and $O'=\mathbb Z[\beta]$, we have $\theta O\subseteq O'$.

In fact $I^2$ divides $`|N(\theta)|`$, where $N$ is the field norm. For trace duals the inclusion gives $\theta (O')^\vee\subseteq O^\vee$. For a monic minimal polynomial $`P_\gamma`$ one has $`\mathbb Z[\gamma]^\vee=P_\gamma'(\gamma)^{-1}\mathbb Z[\gamma]`$. To see this, the trace of $`u(\gamma)/P_\gamma'(\gamma)`$ is the coefficient of degree $d-1$ in the remainder of $u$, by Lagrange interpolation. Pairing powers in opposite orders gives a triangular matrix with unit diagonal. Applying the formula to $`1/P_\beta'(\beta)`$ gives $`\theta=P_\beta'(\beta)\eta/P_\alpha'(\alpha)`$ for some $\eta\in O$. The absolute norm of the derivative ratio is the ratio of absolute power-basis discriminants, which equals $I^2$ by change of basis.

At a conjugate $z$ of $\alpha$, write $`\rho=|z|`$. In that embedding (1) gives containment of the scaled input sums in a translate of the output sums. Compare widths of the convex hulls in each planar direction and integrate over directions. A segment contributes a common constant times its length, so

~~~math
       |\theta(z)|
             \le\frac{\sum_{j\lt t}\rho^{2qj}}{\sum_{i\lt m}\rho^i}
             =\frac{1+\rho^m}{\sum_{i<2q}\rho^i}.
~~~

Multiply over all conjugates. The numerator product is at most $2^d e^{mH}$ and the denominator product is at least $(2q)^d$ by the arithmetic and geometric mean inequality and $`|N(\alpha)|=1`$. Together with $`|N(\theta)|\ge I^2`$ this proves (5).

Each of the $`d_0`$ conjugates on the unit circle also satisfies $`|z^{2qk}-1|\le1/q`$. Using $`|\theta(z)|=\rho^{qk}|z^{2qk}-1|`$ and the unit norm gives

~~~math
                 2qkH\ge d_0\ln q+2\ln I-(d-d_0)\ln 2 .
~~~

These restrictions apply simultaneously to every nontorsion irreducible factor. They still allow arbitrarily large tables at a fixed $q$.

## Testing a fixed common divisor

Every polynomial in (1) has degree less than $2m$. For fixed $q,k,f$ the cyclotomic condition is equivalent to the square-free part of $`G_f`$ dividing

~~~math
                      \prod_{a=1}^{8m^2}(T^a-1).
~~~

Indeed if a primitive $a$-th root occurs, $`\varphi(a)<2m`$ and $\varphi(a)^2\ge a/2$. For the last inequality multiply the local factors $p^{e-2}(p-1)^2$ for $p^e$ exactly dividing $a$. Only $2^1$ contributes less than one, and its factor is $1/2$. Conversely all roots of the product are roots of unity.

This finite test leaves the main uniformity in the block size. A bound ruling out a noncyclotomic common factor for a single fixed compression ratio $q$ at every block size would suffice.
