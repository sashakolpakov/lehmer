# The first width where scaled copies of one frequency set cover

We compute a necessary width by comparing two cardinalities. If uniform exponential growth fails, that width is within a bounded number of positions of **full coverage** on some inputs at every sufficiently large bit length. Even keeping just one pair of adjacent positions per period gives full coverage within this bounded distance, for any prescribed fixed period.

## A test using a single interval

Take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$ and $m=\lfloor n/2\rfloor$. Write $`\|t\|`$ for distance to the nearest integer. Define

~~~math
    \mathcal B=\{y\in\mathbb F_p:\ \|yx^i/p\|\le n^{-10}
                                     \ (0\le i\lt m)\},\qquad
    D_a=\left\{\sum_{0\le i\lt a}c_i x^i:\ c_i\in\{-1,0,1\}\right\},
                    \qquad 0\le a\le n .
~~~

Call $\xi$ covered by $b\ne0$ if $\xi b\in\mathcal B$. Define

~~~math
       w=\min\left\{0\le a\le n:
              (|D_a|-1)(|\mathcal B|-1)\ge2(p-1)\right\},            \tag{1}
~~~

taking $w=n+1$ for an empty set. For an integer $q\ge2$ put

~~~math
    E_q(a)=\left\{(1-x)\sum_{j=0}^{\lfloor a/q\rfloor-1}
                      c_j x^{qj}:\ c_j\in\{-1,0,1\}\right\}.
~~~

Every nonzero member is a difference of two sums on equally large disjoint subsets of $[0,a)$, with at most $\lfloor a/q\rfloor$ positions on either side.

**Open assertion.** There exists a fixed integer $q\ge2$ such that for every fixed integer $L\ge0$, at infinitely many bit lengths, every eligible input has some $\xi\ne0$ with

~~~math
             \boxed{\displaystyle
                \xi\big(E_q(\min(n,w+L))\setminus\{0\}\big)
                             \cap\mathcal B=\varnothing .}           \tag{2}
~~~

This is equivalent to uniform exponential growth of the ordinary subset sums, with no rate prescribed.

### What is guaranteed at every input

For every $`a<w`$, some nonzero frequency escapes even $`D_a\setminus\{0\}`$. This follows by the union bound, since $b$ and $-b$ cover exactly the same nonzero frequencies and each covers $`|\mathcal B|-1`$ of them. At $a=m$ the uncovered fraction among nonzero frequencies is at least $1/2-o(1)$. Indeed put

~~~math
               F(y)=|D_m|^{-1}\sum_{b\in D_m}e^{2\pi\mathrm i by/p}.
~~~

On $\mathcal B$, $`|F|\ge1-2\pi m n^{-10}`$. The mean of $`|F|^2`$ is $`1/|D_m|`$ by orthogonality. Therefore

~~~math
        \frac{(|D_m|-1)(|\mathcal B|-1)}{2(p-1)}
           \le \frac p{2(p-1)}(1-2\pi m n^{-10})^{-2} .
~~~

In particular $w>m$ eventually. The same argument allows all coefficients of magnitude at most $n^8$ on the first $m$ positions, by putting all such readings in the test set and replacing $m$ by $mn^8$ in the error.

Under uniform growth the ordinary binary count through width $n$ is at least $e^{cn}$ with some $c>0$ at all sufficiently large eligible inputs. Splitting into two intervals of size $m$ and at most one remaining position gives $`|D_m|\ge e^{cn/2}/\sqrt2`$. Thus $`|\mathcal B|/p\le(1+o(1))/|D_m|`$. Take $q$ so large that $`(\ln3)/q<c/2`$. Then $`|E_q(n)|\le3^{n/q}`$ and the same union bound proves (2) even at width $n$.

## The location at a fixed unit

Let $\beta$ be a fixed nontorsion algebraic unit of degree $d$ and log measure $H=\ln M(\beta)>0$. Write $\nu$ for the number of conjugates of modulus one, counting complex pairs twice. Suppose the degree of $\beta^q$ is $d$ and $qH\le1/80000$. Use any $n$-bit prime reduction $x$ of $\beta$ with the stated order. All comparisons below hold for sufficiently large $n$ depending on the fixed unit and period.

Define

~~~math
        a_c=m+\frac{10d-\nu}{H}\ln n,\qquad
        R(a)=e^{(a-m)H} n^{\nu-10d}=e^{(a-a_c)H}.
~~~

**Theorem.** The width $w$ of (1) and the first width at which $`E_q(a)\setminus\{0\}`$ covers every nonzero frequency both equal

~~~math
             \boxed{\displaystyle
                \lfloor n/2\rfloor+\frac{10d-\nu}{H}\ln n
                                      +O_{\beta,q}(1).}              \tag{3}
~~~

More quantitatively for $m\le a\le n$, each frequency has at least $`c_{\beta,q}R(a)-1`$ distinct nonzero covering multipliers in $`E_q(a)`$. The mean number from all of $`D_a\setminus\{0\}`$ on uniform nonzero frequencies is at most $`C_{\beta,q}R(a)`$. The constants are independent of $p,x,n,a$.

### Counting the available sums

Let $`Y_q(a)`$ denote the set of binary sums of $x^{qj}$ for $`0\le j<\lfloor a/q\rfloor`$. For $m\le a\le n$,

~~~math
                    |Y_q(a)|\asymp_{\beta,q}|D_a|
                          \asymp_{\beta,q} e^{aH}n^\nu .              \tag{4}
~~~

Indeed in the embeddings of $\beta$ a signed sum through width $a$ is bounded by a constant depending on $\beta$ times $`|z|^a`$ at an expanding root $z$, by a constant at a contracting root and by $a$ at a neutral root. Cover each real range or complex disk by cells of diameter less than one. Each product cell contains at most one reading, by the nonzero integer norm of a difference. The upper bound persists under reduction.

For the lower bound use the [binary volume inequality (2)](../2026-12-21/two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#transfer-of-the-volume-ratio) at the fixed unit $\beta^q$ of log measure $qH$, with starting width $d$ and final width $N=\lfloor a/q\rfloor$. The degree hypothesis keeps the same number $\nu$ of neutral roots. The log count is at least $`NqH+\nu\ln(N/d)-O_{\beta,q}(1)`$. All binary equalities agree after reduction, since a nonzero difference would have norm at most $`n^d e^{nH}<p`$. This proves (4).

### Counting the aligned frequencies

For $t=1$ or $1/2$ let $`\mathcal B_t`$ be the set obtained from $\mathcal B$ by using radius $tn^{-10}$. We claim

~~~math
                       |\mathcal B_t|/p\asymp_\beta
                                    n^{-10d}e^{-mH}.                 \tag{5}
~~~

First use a uniform additive character on $\mathbb Z[\beta]$, identified by its first $d$ angles in $\mathbb R/\mathbb Z$ in turns. These are independent and uniform by the monomial basis. For radius $r$ between $n^{-10}/4$ and $2n^{-10}$, if all $m$ angles are at most $r$ in absolute value, their centered representatives satisfy the real recurrence of the minimal polynomial $P$ exactly. Each recurrence value is an integer bounded by $`r\|P\|_1<1`$ for large enough $n$ at the fixed unit.

Write the resulting real sequence as $`u_i=\sum_{P(z)=0} b_z z^i`$ with coefficients paired by conjugation. Invert the fixed Vandermonde matrix on the first $d$ and the last $d$ sites separately. This bounds $`|b_z|`$ by $`C_\beta r\min(1,|z|^{-m})`$. Conversely the same bounds with a sufficiently small constant imply $`|u_i|\le r`$ throughout. Such first $d$ coordinates generate the given next angles modulo one by the monic recurrence. The real linear change from the coefficients to the initial coordinates has fixed nonzero determinant. The two boxes therefore bound the desired Haar probability above and below by constant multiples of $r^d e^{-mH}$.

The [uniform phase coupling (3)](../2026-12-13/prime-and-haar-frequencies-after-a-quiet-binary-prefix.md#a-uniform-maximum-error-in-the-orbit-phases) compares Haar angles with those at a uniform frequency modulo $p$, with maximum error at most

~~~math
                          \frac d2(e^{(n-1)H}/p)^{1/d}.
~~~

This is exponentially small in $n$ at fixed $\beta$. Bracketing the prime event by two nearby Haar radii proves (5).

### A mean bound and a bound at every frequency

For a uniform nonzero frequency the expected number of covering multipliers in $`D_a\setminus\{0\}`$ is exactly $`(|D_a|-1)(|\mathcal B|-1)/(p-1)`$. By (4) and (5) it is comparable to $R(a)$, since both cardinalities tend to infinity. This proves (3) for $w$ by monotonicity.

For fixed $\xi$ place translates of $`\mathcal B_{1/2}`$ at the points $(1-x)\xi y$ for $`y\in Y_q(a)`$. Some point lies in at least

~~~math
             |Y_q(a)|\,|\mathcal B_{1/2}|/p\ge c_{\beta,q}R(a)
~~~

translates, counted with their labels. Subtract one center from each of the others. This gives at least $`c_{\beta,q}R(a)-1`$ distinct nonzero covering multipliers $`(1-x)(y-y_0)`$ as claimed. Once $`a\ge a_c+C_{\beta,q}'`$ this is positive. Below $w$ even the larger set of all signed sums misses a frequency. This proves (3) for full coverage.

## A common multiplier at several periods

Fix $Q\ge2$. Suppose all powers $\beta^q$ with $2\le q\le Q$ have degree $d$ and $QH\le1/80000$. The same conclusion holds with $`\bigcap_{q=2}^Q E_q(a)`$ in place of $`E_q(a)`$, with constants depending on $\beta,Q$. Thus even if we require **the same covering multiplier** to have a separate balanced representation at every one of these periods, the extra width is bounded independently of the bit length.

Indeed let $`Y_1(a)`$ denote the ordinary binary sums on $[0,a)$. Choose independent uniform $`t_q\in D_a`$ for $2\le q\le Q$. For any $`y\in Y_1(a)`$ the probability of $`y+t_q\in Y_q(a)`$ is $`|Y_q(a)|/|D_a|`$, because every needed difference belongs to $`D_a`$. By (4) a choice of shifts leaves a set $V$ of at least $`c_{\beta,Q} e^{aH}n^\nu`$ such $y$ satisfying all the constraints. Now $(1-x)(V-V)$ lies in the intersection. Apply the same packing proof with $V$ in place of $`Y_q(a)`$.

## The quantifiers for the growth problem

If growth fails then by the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) there are nontorsion algebraic units of arbitrarily small positive log measure. We can take one with no quotient of distinct conjugates a root of unity, by [multiplying inside torsion classes](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums). Fix $Q$ first and take such a unit with $QH\le1/80000$. Every positive power keeps its degree. At every sufficiently large bit length the [prime selection argument](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) gives a reduction of order exceeding $p^{1/3}$.

By (3) and the common multiplier result there is one finite integer $L$ depending on this unit and $Q$ such that at each of these bit lengths the selected input has every frequency covered at width $`w+L<n`$, simultaneously in the intersection sense. This contradicts (2) for $q=Q$. Together with the positive direction above this proves the equivalence. The same proof permits the intersection in (2) and any prescribed integer allowance $L(n)\to\infty$ in place of the quantifier over constants.
