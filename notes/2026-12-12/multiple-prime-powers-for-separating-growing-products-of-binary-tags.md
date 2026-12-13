# Multiple prime powers for separating growing products of binary tags

Fix $0<\theta<1$. At every sufficiently large prime $p$ and every multiplier $x$ of order above $p^{1/3}$, put $n=\lfloor\log_2p\rfloor$, $b=\lfloor n^\theta\rfloor$ and $r=\lfloor c_\theta\sqrt{n/(b\log(2b))}\rfloor$. There is a common stride $h$ with $bh<n$ such that all ordinary binary polynomial tags obtained by lifting the monic degree-$`b`$ irreducibles over $\mathbb F_2$ to integer coefficients have distinct nonzero evaluations at $x^h$, and their products distinguish all multisets of at most $r$ tags. The symmetric walk on these evaluated tags and inverses consequently has, at $s=\lfloor r/2\rfloor$,
```math
          -\log\mu^{*2s}(1)
                \asymp_\theta n^{(1+\theta)/2}/\sqrt{\log n}.
```
Its directions are drawn uniformly from a deterministic polynomial alphabet with $k\sim2^b/b$ labels. The choice of stride can depend on the mark.

## Bounding degree drop across coprime powers

Let $\alpha$ be a nonzero algebraic number, let $E=\mathbb Q(\alpha)$ have degree $d$, and put $e_h=[E:\mathbb Q(\alpha^h)]$. Then $e_a e_b\le e_{ab}$ whenever $a,b$ are coprime. In the normal closure, let $H_h$ be the subgroup fixing $\alpha^h$. Bézout gives $H_a\cap H_b=H_1$. The set of products of elements of $H_a,H_b$ has cardinality $|H_a||H_b|/|H_1|$ and lies in $H_{ab}$. Dividing by $|H_1|$ gives the inequality.

Write $H=\log M(\alpha)>0$ for the log measure of its primitive minimal polynomial. The primitive polynomial of $\alpha^h$ has log measure $hH/e_h$ and inherits a reduction to $x^h$ from any reduction of the original polynomial to $x$, also for a nonmonic polynomial. Choose $t$ distinct rational primes, fixed in advance, with largest $p_t$. For each, take the least power $h_i$ at which the log measure exceeds $L_0\ge H$. The measure grows at most by that prime at each powering, so
```math
         L_0< h_iH/e_{h_i}\le p_tL_0.
```
All these prime powers are coprime and their degree drops have product at most $d$. Hence some $h_i$ is at most $p_t d^{1/t} L_0/H$. The number of primes used is fixed, while the exponent of $d$ in the stride bound may be made arbitrarily small. [Primitive polynomial and norm comparison under powers](short-multiplicative-returns-at-every-high-order-prime-mark.md#raising-the-measure-without-overshooting-the-norm-budget)

## Applying the bounds at the prime

Set $D=br$ and $L_0=\log(2(b+1)^r)$. First test stride two against all nonzero integer polynomials of degree at most $D$ and coefficient one-norm at most $e^{L_0}$. If this fails, its marked irreducible factor at $x$ gives $d\le2D$, $0<H\le L_0$. Nontorsion follows from the order bound as in the polynomial tag comparison. If $L_0/H\ge A\log(2d)$, take a degree-preserving prime between $2L_0/H$ and $4L_0/H$ by the bound on the log sum of degree-dropping primes. The weakened Dobrowolski estimate, or $H\ge\log 2$ for a nonmonic primitive polynomial, gives
```math
            bh\ll b L_0(\log n)^3=n^{(1+\theta)/2+o(1)}\lt n .
```
If $L_0/H<A\log(2d)$, use the coprime powers instead. They give $bh\ll_t bD^{1/t}\log(2d)=n^{\theta+(1+\theta)/(2t)+o(1)}$. Fix $t>(1+\theta)/(2(1-\theta))$. Then this stride also fits the ordinary word. In either case the new measure exceeds $L_0$ and is at most $\max(4,p_t)L_0$. The log norm budget for the resultant is at most $(2+\max(4,p_t))D L_0<\log p$ on taking $c_\theta$ small. Every tested nonzero polynomial therefore survives, including the differences of products of at most $r$ tags, which are distinct already modulo two. [Marked-factor and degree-preserving-prime steps](a-prime-stride-preserving-ordinary-binary-product-tables.md#choosing-a-marked-factor-and-a-degree-preserving-prime)

A return through $2s$ compares two such products, hence agrees exactly with the signed basis walk of rank $k$. Since $k=\exp((\log2+o(1))b)$ and $s$ is polynomial in $n$, its negative log return is $s\log(k/s)+O(s)\sim sb\log 2$. In particular the exponent of $n$ in the return entropy can be taken arbitrarily close to one. If the restricted walk on ordinary nonzero endpoints also satisfies $\rho\ge k^{-1/2+\epsilon}$ for a fixed $0<\epsilon<1/2$, the resulting log product certificate is at least $(2\epsilon-o(1))s\log k$. This hypothesis on the restricted eigenvalue remains open at general slow marks. [Finite-time product inequality](how-short-random-walk-returns-detect-products-with-vanishing-eigenvalues.md)

## A single choice with a polylogarithmic loss

There is also a simultaneous choice approaching the older independent-bits width while the number of factors tends to infinity. Write $L=\log n$, $J=\log\log n$ and take
```math
        b=\lfloor c n J^6/L^6\rfloor,\qquad
        r=\lfloor L^2/J^3\rfloor,\qquad s=\lfloor r/2\rfloor .
```
Then the same polynomial alphabet has free returns through $2s$ and
```math
                      -\log\mu^{*2s}(1)\asymp n J^3/L^4 .
```
Indeed use the same initial test with $D=br$ and $L_0=\log(2(b+1)^r)\ll L^3/J^3$. If the initial stride fails, choose a degree-preserving prime $h\asymp A(\log(2d)+L_0/H)$ with the lower constant chosen large enough. Its new measure is between $L_0$ and $O(L L_0)$ since $H\le L_0$. For $d\le2D\le n$, the degree form of Dobrowolski gives $H\gg (J/L)^3$, also holding in bounded degree by shrinking the constant, and the nonmonic case follows from the leading coefficient bound. Therefore $h\ll L^6/J^6$ and $bh<n$ for small absolute $c$. The entire log resultant costs $O(D L L_0)\ll c n$, less than $\log p$ at the same choice of small constant. The return count follows as above. This reaches a near-linear negative log return on one power progression, without implying a lower bound of this size on the restricted product certificate. [Independent bits on a prime stride and the degree form of Dobrowolski](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md)
