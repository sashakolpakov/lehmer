# One earlier prime stride against all later indices

For the [prime-stride test](one-binary-collision-and-one-prime-stride-at-the-same-multiplier.md) we give a bound on the number of large upward deviations in the **entire infinite tail** after any given index. The count uses the disjointness of frequency sets for different prime strides. If uniform exponential growth fails, infinitely many drops must then be visible against all the later indices except a polylogarithmic number of them. A second version removes the exceptions by increasing only the length of the second relation.

## The two lists of finite data

Take a prime index $\ell$, primes $p$ of bit length $\ell^4$, and $x\in\mathbb F_p^\times$ of order at least $\ell^4$. Retain a pair only when there is a nonzero $`b\in\{-1,0,1\}^{\ell-1}`$ with $\sum_{i=0}^{\ell-2}b_i x^i=0\bmod p$.

Over the retained pairs minimize the maximum absolute coefficient of a nonzero integer vector $c$ satisfying

~~~math
                         \sum_{j=0}^{m-1} c_j x^{\ell j}=0\bmod p .
~~~

For $m=\ell-1$ write $Z_\ell$ for the minimum as in the linked note. For $m=\ell^2$ write $W_\ell$ for it. Put

~~~math
             b_\ell=\frac{\ln Z_\ell}{\ell},\qquad
             a_\ell=\frac{\ln W_\ell}{\ell}\le b_\ell.
~~~

These minima exist at every sufficiently large index. We use natural logarithms. All constants are absolute.

**Comparison theorem.** For every sufficiently large prime index $k$ and every later prime index $\ell>k$,

~~~math
      a_\ell\le a_k+\frac{\ln k}{k}+\frac C\ell,\qquad
      b_\ell\le a_k+\frac{\ln k}{k}+\frac{k\ln2}{\ell}.              \tag{1}
~~~

The following bounds apply even close to $k$. With $D_\ell=(b_\ell-a_k-(\ln k)/k)_+$,

~~~math
   \boxed{\begin{aligned}
        \sum_{\ell>k\ \mathrm{prime}}D_\ell^2 &\ll(\ln k)^2,
        \\ \#\{\ell>k\ \mathrm{prime}:D_\ell>\epsilon\}
           &\ll\frac{(\ln k)\ln(2/\epsilon)}{\epsilon^2}
                   \qquad(0<\epsilon\le1/2).
   \end{aligned}}                                                     \tag{2}
~~~

The same upper estimates hold with $b_k$ in place of $a_k$. The index $k$ can be chosen after examining the data.

## What would suffice for a positive gap

Write $\eta(X)=(\ln\ln X)^3/(\ln X)^4$. Take sufficiently large powers of two $X$. If uniform growth fails then at infinitely many such $X$, **simultaneously** for every prime index $\sqrt X\le k\le X$,

~~~math
   \begin{aligned}
       a_\ell &\le a_k-c\eta(X)
                            &&(\ell>2X\ \mathrm{prime}),
       \\ b_\ell &\le b_k-c\eta(X)
                            &&(\ell>2X\ \mathrm{prime},
                                             \ \ell\notin\mathcal E_X),
       \\ |\mathcal E_X|&\ll \frac{(\ln X)^9}{(\ln\ln X)^5}.
   \end{aligned}                                                       \tag{3}
~~~

The exceptional set is common to the entire earlier interval. Thus either of these estimates on finite data would imply a positive gap.

* For each sufficiently large dyadic $X$, find one $k$ in that interval and one $\ell>2X$ with $a_\ell\ge a_k-o(\eta(X))$.
* Using only the original short relations, find one such $k$ and at least $\lceil(\ln X)^9\rceil$ distinct prime indices $\ell>2X$ with $b_\ell\ge b_k-o(\eta(X))$.

The little-oh losses must be uniform in the chosen comparisons. There is no requirement on how close the later indices are to one another.

A much sparser test uses only the short relations and just **one pair per scale**. Set $X_j=2^{4^j}$. A sufficient inequality is that for every sufficiently large $j$ there be primes $\sqrt{X_j}\le k\le X_j$, $\ell\ge X_j^8$ with

~~~math
             \boxed{\displaystyle
                       b_\ell\ge (1-j^{-2})b_k .}                     \tag{4}
~~~

In (4) the scale separation permits using the second bound of (1) with no exceptions and a summable relative tolerance. These sufficient inequalities remain open.

## A decreasing quantity independent of the prime index

For an integer $s$ let $h(s)$ be the least log Mahler measure of a monic noncyclotomic irreducible polynomial, different from $T$, dividing a nonzero signed polynomial of degree less than $s$. Here signed means coefficients in $`\{-1,0,1\}`$. Such a factor gives a nontorsion algebraic unit since the signed polynomial after trimming its initial zeros has unit constant and leading coefficients. At all sufficiently large $s$ the list is nonempty, and

~~~math
         h(s)\le0.2,\qquad h(s)\gg(\ln\ln s/\ln s)^3,
            \qquad h(s)\downarrow H_* ,                              \tag{5}
~~~

where $`H_*`$ is the infimum of the log Mahler measures of nontorsion units. Indeed any fixed unit of log measure below $\ln2$ admits a signed relation of finite width by the [embedding count](a-common-injectivity-scale-for-all-later-low-entropy-words.md#comparing-a-unit-at-an-earlier-width-to-its-limiting-rate), including the degree-ten example below $0.163$. The lower estimate in (5) is the [degree bound used in the binary minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md). Uniform growth is equivalent to $`H_*>0`$ by that same minimum theorem.

Every winner for $h(s)$ with $s\le\ell-1$ has a reducing root of the required order at some prime of bit length $\ell^4$, uniformly for sufficiently large $s,\ell$. Indeed the [uniform mean root estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies since the degree $d<s$ satisfies $d\ln(\ell^4)=o(\ell^4)$ and the log measure is below $0.4$. The mean there is strictly positive. A signed relation for the winner reduces to a relation on the required first sites.

We now prove

~~~math
   h(\ell-1)-\frac{\ln\ell}{\ell}\le a_\ell
                    \le h(\ell-1)+\frac C\ell .                       \tag{6}
~~~

The lower bound uses the [degree preservation and norm argument](one-binary-collision-and-one-prime-stride-at-the-same-multiplier.md#why-the-stride-preserves-the-degree). At any retained pair take a marked irreducible factor $P$ from the binary collision, of degree $d\le\ell-2$, and a root $\alpha$ with log measure $H\le\tfrac12\ln\ell$. It is nontorsion, and $\alpha^\ell$ has degree $d$ and log measure $\ell H$. If a second relation polynomial $G$ has coefficient height $h<e^{\ell H}$, then a nonzero norm of $G(\alpha^\ell)$ has log absolute value at most

~~~math
          d\ln(\ell^2 h)+(\ell^2-1)\ell H
                           =O(\ell^3\ln\ell)<\ln p .
~~~

As it is divisible by $p$ this is impossible. Thus $G$ vanishes at $\alpha^\ell$, and $e^{\ell H}\le M(G)\le\ell h$ by the coefficient two-norm bound. The same lower bound is automatic for larger heights.

For the upper estimate choose $P$ attaining $h(\ell-1)=H$. At the unit $\beta=\alpha^\ell$ read $m=\ell^2$ digits from $0$ through $q-1$. The number of native readings is at most

~~~math
                       (C_0 m q)^d e^{(m-1)\ell H}.                    \tag{7}
~~~

Indeed divide each coordinate at a conjugate $z$ by $\max(1,|z|)^{m-1}$. The scaled readings have all coordinates bounded by $mq$. Two distinct readings have at least one scaled coordinate differing by at least $e^{-(m-1)\ell H/d}$ by the norm of the algebraic integer difference. Pack in real coordinates at the real embeddings and two real coordinates at each complex pair to get (7). Now take $q=\lceil e^{\ell H+2}\rceil$. Then $q^m$ exceeds (7) since

~~~math
          2(m-d)>(d-1)\ell H+d\ln(C_0m)
~~~

for large $\ell$ by $d<\ell$ and $H\le0.2$. The difference of two colliding words has height at most $q-1$ and reduces at the chosen pair. This proves (6).

## One polynomial against every later prime

Fix $s$ large, let $P$ attain $H=h(s)$ and let $\alpha_1,\ldots,\alpha_d$ be its roots. For every prime $\ell>s$ the polynomial $P^{[\ell]}$ on their $`\ell`$th powers is an admissible second relation. In fact it has degree $d< s$, and its composition with $T^\ell$ is divisible by $P$. The same $P$ works throughout, although the reducing prime and root can change. Set

~~~math
             E_\ell=\ln\|P^{[\ell]}\|_1-\ell H,
               \qquad 0\le E_\ell\le d\ln2 .
~~~

Here the norm is the sum of the absolute coefficients. The inequalities follow from the measure and the product of the linear factors. Thus

~~~math
                          b_\ell\le h(s)+E_\ell/\ell .                \tag{8}
~~~

Taking $s=k-1$ and using (6) and monotonicity proves (1).

The following bounds apply to the excesses of this one polynomial,

~~~math
   \begin{aligned}
       \sum_{\ell>s\ \mathrm{prime}}(E_\ell/\ell)^2&\ll(\ln s)^2,
       \\ \#\{\ell>s\ \mathrm{prime}:E_\ell>\epsilon\ell\}
          &\ll\epsilon^{-2}\ln(2/\epsilon)\ln s
                                        \qquad(0<\epsilon\le1/2).
   \end{aligned}                                                       \tag{9}
~~~

These prove (2) by (6) and (8).

Fold each root into the closed unit disk by $z_j=\alpha_j/\max(1,|\alpha_j|)^2$ and put $u_n=\sum_j z_j^n$. We use

~~~math
                 \sum_{n\le s^3}\frac{|u_n|^2}{n}\ll d\ln s .          \tag{10}
~~~

Indeed use the [discriminant estimate (3)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) at $T=2s^3$, with weights at least $1/8$ through $s^3$. The discriminant has absolute value at least one and $H\le0.2$.

For $0<r<1$ the [damped coefficient bound](../2026-12-17/how-many-large-powered-coefficient-norms-fit-near-one-dyadic-width.md#from-angular-discrepancy-to-a-count-at-arbitrary-offsets) gives

~~~math
         E_\ell\le \tfrac12\ln(d+1)
              + d\ln\frac2{1+r}
              +\sum_{n\ge1}\frac{r^n}{n}|u_{n\ell}| .                 \tag{11}
~~~

In detail, the modulus on the circle after dividing by $e^{\ell H}$ is a product of distances to the folded powers. Apply $|1-z|\le(2/(1+r))|1-rz|$ on the closed unit disk, expand the logarithm of each damped factor and use Parseval and Cauchy–Schwarz for the coefficient one-norm.

First take $1-r=4\ln s/s$. The terms before the sum in (11) are $O(\ln s)$ and the tail $n\ge s$ is at most $d r^s/(s(1-r))=o(1)$. By Cauchy–Schwarz,

~~~math
 \left(\sum_{n\lt s}\frac{r^n}{n}|u_{n\ell}|\right)^2
       \le \ln\frac1{1-r}\sum_{n\lt s}\frac{|u_{n\ell}|^2}{n}.
~~~

For distinct primes $\ell>s$ the sets $`\{n\ell:1\le n<s\}`$ are disjoint. Consequently

~~~math
       \sum_{s<\ell\le s^2\ \mathrm{prime}}
                    \frac1{\ell^2}\sum_{n\lt s}\frac{|u_{n\ell}|^2}{n}
        \le \frac1s\sum_{a\le s^3}\frac{|u_a|^2}{a}
        \ll \ln s .                                                    \tag{12}
~~~

The $O(\ln s)$ terms in (11) contribute $O((\ln s)^2/s)$ to the squared sum. Above $s^2$ the elementary bound $E_\ell\le d\ln2$ gives total squared cost $O(1)$. This proves the first assertion in (9).

For $0<\epsilon\le s^{-1/2}$ that assertion implies the second directly since $\ln(2/\epsilon)\ge\tfrac12\ln s$. Otherwise no prime above $s^2$ is exceptional. Set $1-r=\epsilon/8$. As before the tail in (11) is $o(1)$, and the terms before the sum and the tail together cost at most $\epsilon\ell/2$ for large $s$ uniformly in this range. Each exceptional prime therefore contributes at least $\epsilon^2/(4\ln(8/\epsilon))$ to the left side of (12). This proves (9).

## The two drop tests

Suppose $`H_*=0`$. For infinitely many dyadic $X$ we have

~~~math
                     h(X)-h(2X)\ge 4c\eta(X)
~~~

with some absolute $c>0$. Otherwise sum the differences over successive doublings from an arbitrarily large dyadic $X$. The tail of $\sum_{j\ge0}\eta(2^j X)$ is at most a constant times $(\ln\ln X/\ln X)^3$ by integral comparison. Taking $c$ sufficiently small contradicts (5).

At any such $X$, all earlier $a_k,b_k$ in (3) are at least $h(X)-O(\ln X/\sqrt X)$ by (6). At every $\ell>2X$, $a_\ell\le h(2X)+O(1/X)$. For $b_\ell$ use (8)–(9) at $s=2X$ with $\epsilon=c\eta(X)$. This proves (3).

For the sparse test, if (4) holds for one pair at each large $j$, then by (8) at $s=X_{j+1}=X_j^4$ and the elementary bound on $E_\ell$,

~~~math
         h(X_{j+1})+O(X_j^{-4})
             \ge b_\ell\ge(1-j^{-2})b_k
             \ge(1-j^{-2})(h(X_j)-O(\ln X_j/\sqrt{X_j})).
~~~

By (5) the errors here are $o(j^{-2}h(X_j))$. It follows that $h(X_{j+1})\ge(1-2j^{-2})h(X_j)$ eventually. The product of these factors over any sufficiently late tail is positive. Thus $`H_*>0`$, proving the sufficiency of (4).

## Excursions over the whole prime sequence

There is also an absolute bound that requires no starting index on the right. Fix a sufficiently large absolute prime index $\ell_0$ so the preceding uniform estimates apply. For $0<\epsilon\le1/2$,

~~~math
   \boxed{\displaystyle
   \#\{\ell\ge\ell_0\ \mathrm{prime}: b_\ell-a_\ell>\epsilon\}
                     \ll\epsilon^{-8}\ln^3(2/\epsilon).}              \tag{13}
~~~

In particular $\sum_\ell (b_\ell-a_\ell)^t$ converges for every $t>8$, over primes starting at $\ell_0$. So do the $`t`$th powers of the absolute successive changes in $b_\ell$, since $h(\ell-1)$ is bounded and monotone and (6) has summable errors to that power. These conclusions allow infinitely many changes of the minimizing factor. They do not give summability of the relative decreases.

### A local bound from the discriminant

We prove for each single polynomial in (8), independently of $s$,

~~~math
           \#\{\ell>s\ \mathrm{prime}: E_\ell>\epsilon\ell\}
                           \ll\epsilon^{-7}\ln^3(2/\epsilon).         \tag{14}
~~~

Use the probability measure $\mu$ on the unit circle obtained by averaging the Poisson measures with centers $z_j$, taking a point mass when $|z_j|=1$. Its moments are $\widehat\mu(a)=u_a/d$ for positive integers $a$, using positive exponents. We first claim

~~~math
     |\widehat\mu(a)|\ll
           \left(\frac ad\ln\frac{2d}a\right)^{1/2}
                                  \qquad(1\le a\le d).                \tag{15}
~~~

Let $D$ be the degree of $\alpha_1^a$, so $D\ge d/a$ since $\alpha_1$ solves a polynomial of degree $a$ over its power field. Its minimal polynomial has log measure $aH D/d$, and its folded first moment divided by $D$ equals $\widehat\mu(a)$ because the conjugates of the power occur equally often. The [discriminant estimate (3)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) at cutoff $2D$ for that polynomial, keeping just the first moment, gives

~~~math
                 |\widehat\mu(a)|^2\ll aH/d+\ln(2D)/D .
~~~

The estimate itself uses just the discriminant and is valid for arbitrary log measure. Since $\ln(2D)/D\le C(a/d)\ln(2d/a)$ and $H\le0.2$, this proves (15).

We use a [local Gram argument for powered coefficients](../2026-12-17/how-many-large-powered-coefficient-norms-fit-near-one-dyadic-width.md#from-angular-discrepancy-to-a-count-at-arbitrary-offsets), working directly with $\mu$ to retain all the radial weights. For $0<\tau\le1$ take any finite nonempty set $J$ of positive integer indices in an interval of length

~~~math
                  W=\frac{c_1\tau^5 d}{\ln(2/\tau)}
~~~

for sufficiently small absolute $c_1$. For each $n\ge1$ the off-diagonal entries of the Gram matrix of the functions $z\mapsto z^{n\ell}$ in $L^2(\mu)$ for $\ell\in J$ are bounded in absolute value by

~~~math
                    C(nW\ln(2d/W)/d)^{1/2}.
~~~

Indeed use (15) at $a=n|\ell-\ell'|\le nW$ if $nW\le d$, and use one otherwise. Bounding the operator norm by the maximum absolute row sum and pairing with the constant function gives

~~~math
     \frac1{|J|}\sum_{\ell\in J}|\widehat\mu(n\ell)|
             \le |J|^{-1/2}+C(nW\ln(2d/W)/d)^{1/4}.
~~~

Suppose every $\ell$ in $J$ has $E_\ell>\tau d$. If $d<\tau^{-2}$ then $W<1$ and there is at most one index. Otherwise the first term of (11) divided by $d$ is at most $\tau/2$ by $\ln(1+d)\le\sqrt d$ for $d\ge1$. Average (11) with $r=1-\tau/16$. Using $\sum_{n\ge1}r^n n^{-3/4}\ll\tau^{-1/4}$ by integral comparison gives

~~~math
     \tau\le\tfrac12\tau+\tfrac1{16}\tau
                +\frac{\ln(16/\tau)}{\sqrt{|J|}}
                +C\left(\frac{W\ln(2d/W)}{\tau d}\right)^{1/4}.
~~~

The final term is at most $\tau/8$ by taking $c_1$ small, since $c_1\ln(2/c_1)$ tends to zero. Thus $|J|\ll\tau^{-2}\ln^2(2/\tau)$.

Apply this to $2^j d\le\ell<2^{j+1}d$ for $j\ge0$ with $\tau=2^j\epsilon$. There are no exceptions once $\tau>1$ since $E_\ell\le d\ln2$. Otherwise the interval is covered by $O(1+2^j\tau^{-5}\ln(2/\tau))$ intervals of length $W$. Summation proves (14).

### Allowing the polynomial to change

Partition the range $[0,0.2]$ of $h(\ell-1)$ into $O(1/\epsilon)$ intervals of diameter at most $\epsilon/4$. For each occupied interval choose the first prime index $\ell\ge\ell_0$ in that interval and a winner for $h(\ell-1)$. At every prime index $j$ in the same interval, including the first, (8) applied to this polynomial and (6) give

~~~math
                b_j-a_j\le\epsilon/4+E_j/j+(\ln j)/j .
~~~

There are $O(\epsilon^{-2})$ positive integers with $(\ln j)/j>\epsilon/4$. For the other indices use (14) at $\epsilon/2$ and sum over the occupied intervals. This proves (13).
