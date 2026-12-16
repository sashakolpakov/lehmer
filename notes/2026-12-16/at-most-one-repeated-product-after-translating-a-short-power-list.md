# At most one repeated product after translating a short power list

At a prime $p$ let $n=\lceil\log_2p\rceil$ and let $x$ have multiplicative order at least $n$. Write $Y_n$ for the number of distinct ordinary subset sums of $1,x,\ldots,x^{n-1}$. For a set $A$ of powers and a shift $b\in\mathbb F_p^\times$, call $w$ a repeated product if two different unordered pairs of elements of $A$ give $(b-u)(b-v)=w$. A pair may use the same element twice.

**At every prime**, if the powers in any interval of at most $9n$ consecutive exponents give two different repeated products at the same shift, then $Y_n>\exp(n/55)$. The shift can be chosen after seeing the powers. In particular, if $Y_n\le\exp(n/55)$, then for every such interval and shift, all but at most one value of $(b-u)(b-v)$ determine their unordered pair exactly. When $A$ has $m$ elements, the exceptional nonzero value has at most $\lfloor(m+2)/2\rfloor$ representations. If the exceptional value is zero, it has exactly $m$. An earlier test used several specified shifts on the same tuple. [Shifted product interpolation](../2026-12-15/when-shifted-products-of-four-or-six-powers-force-binary-growth.md)

There is also a test on two windows separated by almost $\sqrt p$. Put

~~~math
 U_a(p)=p^a\exp\!\left(-\frac{\ln p}{\sqrt{\ln\ln p}}\right),\qquad
 D_n=\left(\frac{\ln n}{\ln\ln n}\right)^3 .
~~~

Consider two intervals of $m\le9n$ exponents starting at $t$ and $t+j$. Suppose that each interval has a repeated product at the same nonzero shift $b$. The following hold simultaneously on a set of primes of relative density one, for every sufficiently large retained prime and every eligible $x$, all intervals, and all shifts. Allow any $0\le j\le U_{1/2}(p)$ and also every power of two $j\le U_1(p)$.

* If the repeated values in the two intervals differ, then $Y_n\ge 2^{s_{\rm nr}n}$, with $s_{\rm nr}\ge0.40361289$ the infimum of the ordinary binary support rate in base two at nonreciprocal nontorsion units.
* If the values differ and $j>3m+9n$, then $K_{n-1}>\sqrt p/(\sqrt{\ln p}\ln\ln p)$, where $K_{n-1}$ is the reciprocal probability of equality of two independent fair binary sums of width $n-1$. The same conclusion holds for any repeated values, equal or different, when $j>CnD_n$ for an absolute $C$. In particular $Y_n\ge K_{n-1}$.

## The exceptional value over a field with inversion

Let $K$ be a field with an automorphism $\sigma$, and suppose all $u\in A\subset K^\times$ satisfy $\sigma(u)=1/u$. Fix $B\in K^\times$. For a pair $u,v$, put $S=u+v$, $P=uv$, $W=(B-u)(B-v)$, and $C=\sigma(B)$. Substituting $S=(B^2+P-W)/B$ into $\sigma(W)=C^2-CS/P+1/P$ gives

~~~math
  P\big(\sigma(W)-C^2+C/B\big)=1-CB+(C/B)W .
~~~

Two distinct pairs at the same $W$ have different $P$, since $P,W$ determine $S$ and the monic quadratic determines the pair. Subtraction therefore kills the left factor in parentheses and forces the right side to vanish. Every repeated product equals $B^2-B/C$. For a nonzero product in a field of odd characteristic the partner $v=B-W/(B-u)$ is unique given $u$, and this involution has at most two fixed points. This gives the bound on its unordered multiplicity. A zero product occurs precisely when the pair contains $B$.

## Recovering the shift from one collision

Translate exponents to set $t=0$, dividing $b$ by $x^t$ and the products by $x^{2t}$. For two distinct pairs in a single block let $T$ be the difference of their sums and $R$ the difference of their products, using the local exponent indices starting at zero. Within the block starting at $j$, equality of the shifted products is equivalent to $bT(x)=x^jR(x)$. At an actual collision both $T(x)$ and $R(x)$ are nonzero, since the sum and product determine the unordered pair and $b\ne0$. Each $T$ has coefficient one-norm at most four and degree at most $m-1$. Each $R$ has one-norm at most two and degree at most $2(m-1)$. Two collisions in the indicated windows imply $F(x)=0$ for

~~~math
                F=R_1 T_2-X^j R_2 T_1 .                          \tag{1}
~~~

Take first $j=0$ and suppose $Y_n\le\exp(n/55)$. The fixed-scale inverse gives $n\ge256$ and a reciprocal nontorsion algebraic unit $\alpha$ specializing to $x$, of degree $d\le (\ln p)/12$ and log Mahler measure $H<3/160$. The norm of any nonzero $F(\alpha)$ would be divisible by $p$, whereas

~~~math
 \ln |N F(\alpha)|\le d\ln16+3mH<\ln p .
~~~

Indeed $\ln p/n>11/16$ and $(\ln16)/12+(27\cdot3/160)(16/11)<1$. Thus $F(\alpha)=0$. Every denominator nonzero at $x$ is nonzero at $\alpha$. The shift $B=R_1(\alpha)/T_1(\alpha)$ lifts both collisions and specializes to $b$. Two different repeated products after reduction would consequently give two different repeated products on the powers of $\alpha$. The preceding identity rules this out, with the automorphism $\alpha\mapsto\alpha^{-1}$. [Fixed-scale inverse and norm inequality](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

For a specified integer shift $b=2$ on the interval starting at zero, a single repeated product other than $3$ already gives $Y_n>\exp(n/55)$. Here the equation $R-2T=0$ itself lifts, by one-norm at most ten and degree less than $2m$. The formula gives $W=2^2-2/2=3$. For $b=1$ it gives $W=0$.

## Two separated windows

On a dyad $X<p\le2X$, outside $o(X/\ln X)$ primes, the inequality $K_{n-1}\le\sqrt p/(\sqrt{\ln p}\ln\ln p)$ supplies an irreducible marked unit polynomial with $d<n$ and $H=O(1)$. The list for the dyad has size $\exp(O(\ln X/\ln\ln X))$. On a density-one set eligible marks have $\varphi(\operatorname{ord}_p x)>n$, excluding cyclotomic labels. If $Y_n<2^{s_{\rm nr}n}$, there is a reciprocal label on a density-one set. Indeed the square-root inverse applies since $s_{\rm nr}<0.406$, and the stopped native support sieve gives a label whose full-width binary support size equals $Y_n$. A nonreciprocal label would give a larger support by the definition of $s_{\rm nr}$. [Square-root catalogue and its size](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Order exclusion and reciprocal label at the nonreciprocal threshold](long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

For a label with root $\alpha$, sieve all nonzero $F(\alpha)$ from (1). Each absolute norm has logarithm $O(n+j)$ by the one-norm bound $16$, degree below $3m+j$, and bounded $H$. There are $O(n^8)$ choices of the two local collision patterns, allowing every $m\le9n$. Absolute starting positions cost nothing after their common translation. On this dyad the ordinary lags have total norm allowance $O(nJ+J^2)$ for $J=U_{1/2}(2X)$. The powers of two through $J'=U_1(2X)$ have total allowance $O(n\ln X+J')$. After multiplication by the catalogue size and $O(n^8)$ their sum is $o(X)$, since $\ln X/\sqrt{\ln\ln X}$ dominates any fixed multiple of $\ln X/\ln\ln X$. Divisibility of any one nonzero norm can therefore affect only $o(X/\ln X)$ primes in the dyad. Every indicated equality (1) lifts at the retained primes.

The two collisions now have one common native shift $B=R_1(\alpha)/T_1(\alpha)=\alpha^jR_2(\alpha)/T_2(\alpha)$. At a reciprocal label the inversion identity forces their two targets to agree. This proves the first assertion for separated windows.

At every nontorsion label, writing $h$ for the absolute logarithmic Weil height, the same equality gives

~~~math
      jH=d h(\alpha^j)
        =d h\!\left(\frac{R_1(\alpha)T_2(\alpha)}
                           {R_2(\alpha)T_1(\alpha)}\right)
        \le 3(m-1)H+d\ln8 .                                    \tag{2}
~~~

Both homogeneous coordinates are algebraic integers and each has degree at most $3(m-1)$ and one-norm at most eight as a polynomial at $\alpha$. Thus the finite places have nonpositive contribution, and at each complex embedding the larger coordinate has magnitude at most $8\max(1,|\alpha|)^{3(m-1)}$. At a nonreciprocal label $H>1/4$ by Smyth, giving $j<3m+9n$. At every nontorsion label Dobrowolski's bound and bounded-degree finiteness give $H\gg1/D_n$, hence $j\ll nD_n$. This proves both claims for $K_{n-1}$. Whether a repeated-product configuration must occur at the remaining multipliers is open. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## An example beyond signed four-term tests

Take $p=1000000007$, $n=30$, $x=4$, and $b=333919975$. The index pairs $(23,13)$ and $(11,0)$ yield product $716738652$. The pairs $(28,25)$ and $(15,6)$ yield $717027563$. Each of the eight sites is in the original word. At this same input there is no nonzero signed relation of coefficient one-norm at most four and span at most $32n=960$.

One can verify the last claim by listing all formal coefficient vectors of one-norm at most two on the $L=961$ sites up to an overall sign. There are $L^2+L+1=924483$ vectors including zero. Evaluate each at $4$ and identify a residue with its negative. The zero vector and the vectors with nonzero constant coefficient have $2L+1=1923$ different images, each with precisely one preimage in the full list. A cost-four relation can be translated to meet site zero and split as the difference of two cost-two vectors. At least one meets that site, so they must be the same up to sign. Opposite signs could agree as residues only at zero, whose only preimage is zero. The arithmetic can also be checked by the exact enumeration below.

~~~python
p, x, L = 1000000007, 4, 961
a = [pow(x, j, p) for j in range(L)]

def up_to_sign(v):
    return min(v % p, -v % p)

def values():
    yield 0
    for i, u in enumerate(a):
        yield u
        for j in range(i + 1):
            yield u + a[j]
            if j < i:
                yield u - a[j]

targets = {0, 1, 2}
for u in a[1:]:
    targets.update((up_to_sign(u + 1), up_to_sign(u - 1)))
assert sum(up_to_sign(v) in targets for v in values()) == len(targets) == 1923
b = 333919975
pairs = [(23, 13), (11, 0), (28, 25), (15, 6)]
observed = [(b - a[i]) * (b - a[j]) % p for i, j in pairs]
assert observed == [716738652, 716738652, 717027563, 717027563]
~~~
