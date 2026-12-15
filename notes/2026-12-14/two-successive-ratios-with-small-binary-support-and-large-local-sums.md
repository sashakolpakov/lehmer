# A two-ratio list with small binary support and large local sumsets

Let $f(a)$ be any real function tending to infinity. There are arbitrarily large primes $p$ and ordered lists $W=(w_0,\ldots,w_{a-1})$ of distinct nonzero residues at the natural width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ with all of the following properties along one sequence.

* The successive ratios take exactly two values. All but at most $f(a)$ of them equal the first ratio. Every quotient of two different sites has order greater than $p^{1/3}$. The product set satisfies $|WW|<4|W|$.
* For every fixed $r\ge1$, eventually every $r$ sites give distinct sums with coefficients in the integer box $[0,\lfloor(p/\log p)^{1/r}/(\log\log p)\rfloor]^r$. Every $r+1$ sites give distinct sums with nonnegative integer coefficients of prescribed total $k$, simultaneously for

```math
                  1\le k\le R_r(p)=
             \left\lfloor\frac{(p/\log p)^{1/r}}
                             {(\log\log p)^{1+1/r}}\right\rfloor .
```

* For each fixed $K\ge1$ and $0<\eta<1$, every set $A$ with $|A+A|\le K|A|$ and $|A|\le p^{1-\eta}$ contains at most $C(K,\eta)$ sites, eventually.
* The number $Y(W)$ of ordinary binary subset sums satisfies $\log Y(W)/a\to0$. Inside each uninterrupted row with the first ratio, all binary sums are distinct.

The local sum and visit bounds match the hypotheses imposed on genuine one-ratio rows in the reduction to sets of small doubling. Their compatibility with subexponential global support already occurs with two multiplicatively independent units before reduction. The example leaves the exponential bound for genuine powers open. [Full-row reduction and the repeated-sum scale](binary-growth-when-small-doubling-sets-contain-only-boundedly-many-powers.md)

## What a bounded number of exceptions guarantees

Whenever at most $b$ adjacent ratios of a nonzero list of length $a$ differ from a common $x$, let $\ell$ denote the longest resulting geometric run. Its length is at least $\lceil a/(b+1)\rceil$. It gives a scaled copy of the ordinary $\ell$-term support. Conversely, partition the ordinary $a$ powers of $x$ into at most $b+1$ blocks of length at most $\ell$. Each block has at most $Y_\ell(x)$ binary sums, so

```math
                   Y(W)\ge Y_\ell(x)\ge Y_a(x)^{1/(b+1)} .
```

Thus for every fixed exception budget $b$ and an eligible common ratio, the positive-exponent conjecture for ordinary powers is equivalent to its extension to these lists. The rectangle gives subexponential support already for any prescribed divergent budget, even with the local bounds above.

## The integral rectangle

At stage $s\ge2$ take distinct odd primes $q,q'$ greater than $2s+3$. For $\zeta_q$ a primitive $`q`$th root of unity, set $u=2+\zeta_q+\zeta_q^{-1}$ and put $v=2+\zeta_{q'}+\zeta_{q'}^{-1}$. These are algebraic units since $u=(1+\zeta_q)(1+\zeta_q^{-1})$ and $\Phi_q(-1)=1$, and likewise for $v$. Their conjugates are distinct positive real numbers below four, including one greater than two at the principal embedding. The two real fields $\mathbb Q(u)$ and $\mathbb Q(v)$ are linearly disjoint because the full cyclotomic fields are, as follows from $\varphi(qq')=\varphi(q)\varphi(q')$. Write $F$ for the compositum of the real fields and $D=[F:\mathbb Q]$.

Any $s+1$ distinct monomials $u^i v^j$ with nonnegative exponents are linearly independent over $\mathbb Q$. In fact any $s+1$ distinct powers of $u$ are independent: a polynomial on at most $s+1$ exponents has at most $s$ positive roots by Descartes' rule of signs, while $u$ has more than $s$ positive conjugates. This independence persists over $\mathbb Q(v)$ by linear disjointness. Group a proposed relation of grid monomials by $i$ and then apply the same argument to the different powers of $v$ in each group. Also $u^i v^j$ is nontorsion for every nonzero integer pair $(i,j)$: all conjugates are positive, and an equality $u^i=v^{-j}$ would put the common value in $\mathbb Q$. Neither element has a nonzero rational power by its distinct positive conjugates.

Keep the integer $h=sD^2$ fixed at this stage; take $a=Lh$ with $L$ arbitrarily large and $f(a)\ge h$. Use the following ordering of the rectangle, with the same reduction map on both units:

```math
                 w_{jL+i}=u^i v^j,
              \qquad 0\le i\lt L,\quad 0\le j\lt h .
```

The common ratio is $u$ and the other $h-1$ steps have ratio $v u^{1-L}$. Pairwise products occupy a rectangle with at most $(2L-1)(2h-1)<4a$ sites.

Every native subset sum has all its conjugates bounded by $a4^{L+h}$. The field is totally real; distinct integral sums cannot lie together in a box of side $1/2$ in all embeddings, by the nonzero integer norm of their difference. Consequently

```math
 \frac{\log Y(W)}a
 \le\frac{D\log(5a)+D(L+h)\log4}{Lh}
 \le\frac{\log4}{sD}+o_s(1).
```

In this estimate the limit is first taken in $L$ with $s$ fixed. On each full row the principal embedding with $u>2$ distinguishes all binary sums, by comparing the largest differing power with the sum of the smaller ones. The primes selected below preserve the whole native binary partition: the absolute norm of any nonzero difference is at most $(2a4^{L+h})^D<p$ there for large $L$.

## Simultaneous reductions of the local boxes

Put $X=2^{2^a}$. At each fixed stage a positive proportion of the primes in $(X,2X]$ satisfy $p\equiv1\pmod{qq'}$ as $L\to\infty$. They have the required natural width $a$, and give scalar reductions of both units. We may exclude $o_s(X/\log X)$ primes from this dyad at each of the following steps. [Prime number theorem for fixed arithmetic progressions](https://kskedlaya.org/ant/chapter-5.html)

The possible differences of grid exponent pairs range over a rectangle of size less than $4a$. After division by one selected monomial, a nonzero dependence of $r$ reduced sites with integer coefficients of magnitude at most $R$ makes the prime divide a norm of a nonzero integral sum of the form

```math
                        c_0+\sum_{i=1}^{r-1}c_i u^{e_i}v^{d_i}.
```

Here $1\le r\le s$ and the pairs are distinct and nonzero. Negative exponents preserve integrality by the unit property, and native linear independence after scaling follows from the preceding proof. For the affine test on $r+1$ sites use instead $\sum_{i=1}^r c_i(u^{e_i}v^{d_i}-1)$, nonzero natively for any nonzero coefficient vector. There are $O_s(a^{r-1}(1+R)^r)$ possible norms for the linear test and $O_s(a^r(1+R)^r)$ for the affine test. Their logarithmic magnitudes are $O_s(\log(2+R)+a)$, since each conjugate of each fixed unit and its inverse has bounded size at this stage. When $R\le2X$ each norm has at most $O_s(1)$ prime divisors in the dyad.

For the first test take $R$ to be the largest proposed box radius there, rounded up. Since $a\asymp\log\log X$, the number of excluded primes is $O_s(X/(a\log X))$. For the affine test use the largest $R_r(p)$ on the dyad; it gives the same cost. After these exclusions a difference of two vectors of coefficients in a linear box cannot vanish. A difference of two nonnegative coefficient vectors of total $k$ has coordinate sum zero and magnitudes at most $k$, giving the affine assertion by subtracting the first site. This also shows that every $E\subseteq W$ with at least $r+1$ sites satisfies $|kE|\ge\binom{k+r}{r}$ throughout that range.

To ensure high orders, for every nonzero exponent difference $(i,j)$ discard divisors of the norms of $(u^i v^j)^m-1$ for all $1\le m\le(2X)^{1/3}$. All these norms are nonzero. The logarithm of their total product in absolute value is $O_s(a^2 X^{2/3})$, by summing the bound $O_s(1+am)$ over $m$ and $O(a)$ pairs. Also exclude divisors of the norm of $v-u^L$ to ensure the two successive ratios differ. These exclusions cost $o_s(X/\log X)$ primes, and high order implies that all grid sites remain distinct. Choose a surviving prime at arbitrarily large $L$ at each stage, large enough that the error $o_s(1)$ in the support bound is less than $1/s$. This gives the single claimed sequence.

Finally a set $A$ as in the visit bound lies in a proper progression of rank at most $b(K)$ and size at most $g(K)|A|$ by the Green–Ruzsa theorem. Its subgroup part is trivial for large $p$ since $g(K)p^{1-\eta}<p$. Thus $|kA|\le k^{b(K)}g(K)p^{1-\eta}$. Choose an integer $r>b(K)/\eta$. If $r+1$ sites belong to $A$, take $k=R_r(p)$ and apply the affine estimate on those sites. It gives $|kA|\ge k^r/r!$, contradicting the progression bound since $k^{r-b(K)}=p^{1-b(K)/r+o(1)}$. In particular one may take $C(K,\eta)=r$ for this example. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/abs/math/0505198)
