# One rational slope below the square root

## A single finite-field question

For an $n$-bit prime $p$, a multiplier $x$ of order at least $6n$ and a positive integer $C$, let

```math
 B=\sum_{j=0}^{Cn-1}\{0,x^j\},\qquad
 D=B-B,\qquad
 R=\{u/v:u,v\in D\setminus\{0\}\}\subseteq\mathbb F_p^\times .
```

Thus $s\in R$ exactly when some affine map $y\mapsto sy+b$ takes at least two distinct members of $B$ into $B$. Let $L(s)$ be the least $`\max(|a|,b)`$ among coprime integers $a,b$ with $b>0$, $p\nmid b$ and $a\equiv bs\bmod p$.

**Theorem.** Uniform exponential growth of the binary sums at the original width $n$ and orders at least $n$ is equivalent to the following assertion. There are fixed $C$ and $`0<\epsilon<1/2`$ such that for arbitrarily large $n$, at every eligible input, there is one slope $s\in R$ with

```math
                  n\le L(s)\le p^{1/2-\epsilon}.                     \tag{1}
```

One may replace (1) with the **integer** condition
```math
             \boxed{\displaystyle
                    R\cap [n,p^{1-\epsilon}]\ne\varnothing .}          \tag{2}
```
Use the ordinary positive representatives in (2). In either test one may replace the lower endpoint $n$ by any given $w(n)\to\infty$ with $\ln w(n)=o(n)$. Or just ask that the number of slopes in the upper range be unbounded uniformly along a subsequence. One may also exclude a vanishing fraction of the primes, or restrict to multipliers of order greater than $p^{1/3}$.

These reductions allow **one pair** of nonzero signed sums with a quotient in a long interval. They require no estimate for the number of representations of that quotient. The interval hit in (1) or (2) remains open.

## A finite list under failure

Suppose uniform exponential growth fails. Fix $C$ and $`0<\eta<1`$. At each bit length take any prescribed list $`\mathcal L_n`$ of at most $2^{(1-\eta)n}$ nonzero rationals of bit length at most $n^{O(1)}$ in numerator and denominator. The list can vary with $n$ and is chosen before the prime. Ignore entries with zero numerator or denominator on reduction.

There is a **fixed finite set** $F\subset\mathbb Q^\times$, depending only on $C,\eta$, such that at every sufficiently large bit length a positive fraction of the primes admit $x$ of order greater than $p^{1/3}$ with
```math
       \boxed{\displaystyle
        r\in\mathcal L_n,\qquad r\bmod p\in R
                             \quad\Longrightarrow\quad r\in F.}      \tag{3}
```
The conclusion concerns the rational number before reduction. In fact the same assertion holds at each of these primes for $`\gg_{C,\eta} n/\ln n`$ distinct multipliers. They can all be taken to be roots of a common element, with distinct prime exponents proportional to $n$.

Apply (3) to all reduced fractions of height at most $2^{(1/2-\epsilon)n}$ and all positive integers at most $2^{(1-\epsilon)n}$. Their combined count allows $\eta=\epsilon/2$ for large $n$. For (1) use a minimizing fraction, and for (2) use the integer itself. Both ranges above the growing lower endpoint are empty on these examples.

Conversely if uniform growth holds, [coverage in the plane](../2026-12-21/palindromic-sums-and-nonzero-shifts-in-a-prime-cycle.md#full-palindromic-coverage-at-larger-orders) gives $`B=\mathbb F_p`$ for some fixed $C$ at every sufficiently large eligible input, by projection and rescaling. Thus $R$ contains every nonzero slope. An integer $a=\lceil w(n)\rceil$ has $L(a)=a$ for large $n$, since a smaller representation would give a nonzero multiple of $p$ of magnitude less than $a^2+a$. This proves all the implications in the theorem given (3).

## A common field for each number of columns

Under failure the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) and [minimum height construction](../2026-12-21/two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#why-factorial-widths-suffice) give a fixed nontorsion unit $\theta$ of degree $d$ with
```math
                 0\lt H=\ln M(\theta)<\eta(\ln2)/(16C)
```
such that for every $m$, a root $`\beta_m^m=\theta`$ has degree $md$. Indeed one can minimize positive absolute height among units in the initial field. If the relative degree of the radical were $`j<m`$, its relative norm to $\mathbb Q(\theta)$ would have positive absolute height $j/m$ times that minimum. In particular $`1,\beta_m,\ldots,\beta_m^{m-1}`$ are independent over $\mathbb Q(\theta)$.

Choose a small fixed $\delta>0$ after $\theta$. Use all primes $m\in[\delta n,2\delta n]$. At $`\beta_m`$ every signed word $U$ of width $Cn$ reads
```math
                U(\beta_m)=\sum_{i=0}^{m-1}\beta_m^i U_i(\theta),
           \qquad U_i(T)=\sum_{j:\ i+jm\lt Cn}u_{i+jm}T^j.               \tag{4}
```
The columns are signed words at $\theta$ of length at most $`l=\lceil Cn/m\rceil\le l_0=\lceil C/\delta\rceil`$. Their possible values therefore belong to a fixed finite set $E$. Take
```math
                    F=\{a/b\in\mathbb Q^\times:
                                  a,b\in E\setminus\{0\}\}.
```

For a length $l$ column the number of values is at most $e^{lH}(1+2l)^d$. Indeed divide each embedding coordinate by $`\max(1,|\sigma\theta|)^l`$. The resulting points are in a ball of radius $l$ with maximum norm distance at least $e^{-lH/d}$ by the nonzero integer norm of any difference. Packing proves the bound. Thus the number $`N_m`$ of distinct signed word values in (4) satisfies
```math
       \ln N_m\le (Cn+m)H+md\ln(1+2l_0)
                        \le \eta n(\ln2)/4.                            \tag{5}
```
The last inequality holds on making $\delta$ small since $\delta\ln(1+C/\delta)$ tends to zero. Choose $`\delta<1/4`$. The column length is bounded as $n$ grows, while the number of columns is linear in $n$.

## Transferring the whole list at once

For each $r=a/b$ in lowest terms in the list and each ordered pair of values from the signed sums, take
```math
                       bU(\beta_m)-aV(\beta_m).
```
When this number is nonzero, delete the primes dividing its absolute norm. Its log absolute norm is bounded above by
```math
       md\ln\big(Cn(|a|+b)\big)+CnH=n^{O(1)}
```
by the embedding bounds and $`\ln M(\beta_m)=H`$. In this count one needs just one representative per value, since exact equalities are preserved under every reduction. By (5) the total number of deletions, summed also over $m$, is at most
```math
                   n^{O(1)}2^{(1-\eta)n}2^{\eta n/2}
                         =o(2^n/n).
```
Include $1$ in the list as well at no more than a constant factor in cost. Thus all binary readings transfer with their exact partitions.

At a positive proportion of the primes there is a reduction $\theta\mapsto y$ in the prime field by the prime ideal theorem in the fixed field. We can require $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$. Indeed the product of the absolute norms of $\theta^j-1$ for $1\le j\le 2^{n/3}$ has logarithm $`O_\theta(2^{2n/3})`$, bounding the number of further primes lost up to an absolute factor.

The prime number theorem gives $s\sim\delta n/\ln n$ primes in the interval for $m$. At all but $o(2^n/n)$ primes $p$, fewer than half of these divide $p-1$. In fact the product of any $\lceil s/2\rceil$ of them is at least $\exp(\delta n/3)$ for large $n$. For a given such product at most $2^n\exp(-\delta n/3)$ integers $p-1$ are multiples of it. There are at most $2^s=\exp(o(n))$ choices of the product.

For each remaining $m$ the map $z\mapsto z^m$ permutes the nonzero residues. Take the unique $`x_m`$ with $`x_m^m=y`$. It has the same order as $y$, so distinct exponents give distinct multipliers since their differences are smaller than this order. The substitution $`\beta_m\mapsto x_m`$ gives a reduction since the minimal polynomial is $`P_\theta(T^m)`$, writing $`P_\theta`$ for the minimal polynomial of $\theta$.

If $`U(x_m)/V(x_m)=a/b`$ with both readings nonzero modulo $p$, the deletions give $`bU(\beta_m)=aV(\beta_m)`$. Independence in (4) gives $`bU_i(\theta)=aV_i(\theta)`$ in **every** column. At least one denominator column is nonzero. This proves (3).

## Even a fixed slope gives a test

For each fixed integer $C$ write
```math
       U_2(B)=\max_b |B\cap(2B+b)|,\qquad 2B=\{2y:y\in B\}.
```
If growth fails, at the same examples after adding $2$ to the list,
```math
                    \boxed{U_2(B)\le(3/4)^m |B| .}                   \tag{6}
```
Here $m\ge\delta n$. Under growth $`U_2(B)=|B|=p`$ for some fixed $C$ and every sufficiently large input. Consequently the following condition also suffices.
```math
           \text{for some fixed }C,\qquad
               \liminf_{n\to\infty}\max_{p,x}
                      \frac1n\ln\frac{|B|}{U_2(B)}=0.                \tag{7}
```

To prove (6), in the direct product (4) write $`A_i`$ for the set of binary readings in column $i$. We have $`|B|=\prod_i|A_i|`$, by independence and transfer. Fix any intercept with at least one match $`y_0=2z_0+b`$. For every other match $y=2z+b$ the relation $`y-y_0=2(z-z_0)`$ transfers column by column. Thus all possible $y$ have their $`i`$th entries in one class modulo $2\mathbb Z[\theta]$.

For a subset $T$ of $`A_i`$ in one such class, $T$ and $T+1$ are disjoint since $1/2$ is not an algebraic integer. The column includes the bit at $1$, so $`A_i`$ is a union of pairs $`\{a,a+1\}`$. On each coset of $\mathbb Z$ its consecutive components have at least two points. Adjoining the shift by one therefore increases its size by at most half. This proves
```math
             2|T|\le |A_i\cup(A_i+1)|\le 3|A_i|/2.
```
Multiplying gives (6). The same proof works simultaneously for every slope in the list other than $1,-1$, interchanging the two coordinates when needed and using a prime divisor of the numerator in lowest terms.

## Why the square root matters

For every prime and nonzero slope, $L(s)\le\lfloor\sqrt p\rfloor$. In fact take $0,s,\ldots,\lfloor\sqrt p\rfloor s$ on the cycle. Two consecutive points in cyclic order have gap at most $`p/(\lfloor\sqrt p\rfloor+1)<\sqrt p`$. Their index difference supplies the denominator up to sign. Reduce the fraction to lowest terms. Thus the upper cutoff $\sqrt p$ alone would be automatic. Even the number of slopes under this cutoff is at least $n$ from the distinct powers in $B$. Obtaining a fixed saving in the exponent while retaining a slope of growing height is the missing step.

## The first integer hit at the original width

For the integer version one can take **$`C=1`$ and denominator one**, even at orders starting at $n$. There is a quantitative result for this version. Write $h$ for the infimum of positive log Mahler measures of algebraic units and $u=(\ln2)/68$. For $q\ge1$ let $`T_q(p,x)`$ be the first integer in $[n,p-1]$ representable modulo $p$ by
```math
               \sum_{i=0}^{n-1}c_i x^i,\qquad
                           c_i\in\{-q,\ldots,q\}.
```
Such an integer exists since the $n$ powers are distinct and nonzero. Minimize over all $n$-bit primes and orders at least $n$, writing
```math
        G_n(q)=\min_{p,x}\frac1n\ln\frac p{T_q(p,x)} .
```

Then
```math
         \boxed{\displaystyle
         \lim_{n\to\infty}\min(u,G_n(1))=\min(u,h).}                  \tag{8}
```
In particular it suffices that for arbitrarily large bit lengths every input admit one ordinary signed sum with positive representative between $n$ and $p^{1-\epsilon}$ for some fixed $\epsilon>0$. For a logarithmic digit range we can remove the cap entirely,
```math
         \boxed{\displaystyle
         \lim_{n\to\infty}G_n(\lceil256\ln(8n)\rceil)=h.}             \tag{9}
```

Here the original bit length, powers and interval are all prescribed. Compare the [earlier first collision bound](../2026-12-21/the-first-integer-collision-after-rotating-the-binary-sums.md), which also estimates individual inputs and allows rotations.

For the lower bounds put $`A_q=\sum_{i<n}\{0,1,\ldots,q\}x^i`$, $`N_q=|A_q|`$. Both ranges above have $`N_q\ge e^{n\gamma}`$, with $\gamma=\min(u,h)$ for $q=1$ by the [binary bound (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime), and $\gamma=h$ for the larger digits by the [logarithmic alphabet estimate (2)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#consequences-at-a-prime). In the second estimate $`h<(\ln2)/3`$ follows from the [degree-ten example](the-sharp-scale-for-products-in-a-fixed-number-field.md#a-fixed-example). From the circularly ordered set $`A_q`$ take gaps spanning $n$ consecutive steps. Every such gap has length at least $n$ and their mean is $`np/N_q`$, since each elementary gap occurs $n$ times. Here $`N_q\ge n+1`$ by the powers and zero. Thus
```math
                       T_q(p,x)\le np/N_q ,
```
proving both lower bounds with error at most $(\ln n)/n$.

For the upper bounds fix any nontorsion unit $\theta$ of degree $d$ and log measure $`H<(\ln2)/3`$. Take $`0<\xi<\ln2-H`$. The number of distinct native evaluations on the tested signed alphabet is at most
```math
                            e^{nH}(1+2nq)^d
```
by the packing argument of (5). None equals an integer $\ge n$ for large $n$. At a contracting embedding $\sigma$, which exists by the product formula and $H>0$, each evaluation has modulus at most $`q/(1-|\sigma\theta|)=O_\theta(\ln n)`$.

For each distinct evaluation subtract every integer from $n$ through $2^n e^{-n(H+\xi)}$. The resulting nonzero integral norms have log absolute values $`O_\theta(n)`$. Delete their prime divisors. The number of deleted primes is at most
```math
                 2^n e^{-n\xi}(1+2nq)^d O_\theta(n)=o(2^n/n).
```
A positive proportion of the primes still admit degree-one reductions of $\theta$ with order greater than $p^{1/3}$ by the same argument as above. At every one of these reductions $`T_q(p,x)>2^n e^{-n(H+\xi)}`$. Thus $`\limsup_n G_n(q)\le H+\xi`$ for each tested choice of $q$. Let $\xi$ decrease to zero and $H$ approach $h$. This proves (8) and (9).

For $q=1$ one may again allow any integral lower endpoint $w(n)\to\infty$ with $\ln w(n)=o(n)$, assigning the first hit the value $p$ if the interval is empty. When $h>0$, use gaps of $w(n)$ steps, since $`N_1>w(n)`$ eventually. When $h=0$ only the upper bound is needed, since $`G_n`$ is always nonnegative.

In fact (9) holds for every $q=q(n)\to\infty$ with $q=o(n)$. In the upper bound each contracting evaluation has modulus $`O_\theta(q)=o(n)`$ and the packing cost beyond $e^{nH}$ remains polynomial. For the lower bound the [smaller-alphabet estimate (6)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) applies with $t=e^h$ by the determinant estimate used there in the prime-field application. It gives $`\ln N_q\ge nh-O(ne^{-c q})`$ for an absolute $c>0$. Thus the lower bound for $`G_n(q)`$ loses at most $O(e^{-cq})+(\ln n)/n$.

## Finite bounds for the first hit

Let $`H_j`$ be the minimum positive log measure through degree $j$. Uniformly for $2\le D\le n/\ln^5 n$ and $1\le q\le 300\ln(8n)$, at sufficiently large $n$,
```math
 \begin{aligned}
    G_n(q)&\le H_D+O(D(\ln n)/n),
    \\ G_n(1)&\ge \min(u,H_{\lfloor n/40\rfloor})-(\ln n)/n,
    \\ G_n(\lceil256\ln(8n)\rceil)&\ge H_{n-1}-(\ln n)/n .
 \end{aligned}                                                       \tag{10}
```
The lower bounds are the same circular gap estimates, retaining the finite minima in the cited inequalities. For the upper bound take a minimizing unit of degree $d\le D$. Its log measure $`H_D`$ is at most the log of the golden ratio, and $`H_D\gg1/\ln^3(2D)`$ by the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md). Some contracting conjugate has modulus at most $`e^{-H_D/d}`$, since the sum of the negative log moduli in absolute value is $`H_D`$. Thus the contracting evaluations are
```math
                 O(qd/H_D)=O(n/\ln n)< n
```
eventually. Use $\xi=20D(\ln n)/n$ in the same deletion proof. The log norms are $O(n)$ and the count of deleted primes is $o(2^n/n^3)$, since $(1+2nq)^d\le n^{3D}$. By the [uniform degree-one count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) there are $\gg2^n/(nd)$ available primes before deletion, since $`\ln|\Delta|\le d\ln d+2(d-1)H_D`$. Deleting divisors of the first $\lfloor 2^{n/3}\rfloor$ power differences again costs only $`O(d\,2^{n/3}+2^{2n/3})`$ primes. This proves the upper bound.

The remaining uniform estimate can now be stated without a slope, a moment or a field. Prove that $`G_n(1)`$ has positive upper limit. The size of that upper limit is uncontrolled near zero by (10).
