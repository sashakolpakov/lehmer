# Sparse masks on the exceptional coefficient parities

## Conditioning at a slow multiplier

Take a prime $p$ of bit length $n$ and $x$ of order at least $n$
modulo $p$. Write $s$ for the log number of ordinary binary sums on
the first $n$ powers divided by $n$. For a binary vector $\epsilon$
of length $v$ let $`D_v(\epsilon)`$ be the smallest Euclidean norm of
an integer relation on the first $v$ powers with coefficient parities
$\epsilon$, as in the [random parity test](the-cost-of-random-coefficient-parities-at-one-prime.md#a-question-about-finite-cyclic-groups).
Assume

~~~math
 s\to0,\qquad s^{4/3}\ln n/\ln(1/s)\to0,\qquad n\le v\le An
~~~

for fixed $A\ge1$. This includes $s=O((\ln\ln n/\ln n)^3)$.
Take a least degree nontorsion algebraic unit $\alpha$ of log
Mahler measure at most one with minimal polynomial $P$ vanishing at
$x$ modulo $p$. Put $d=\deg P$, $H=\ln M(P)$. By the
[lift used for the missing parity bits](the-cost-of-random-coefficient-parities-at-one-prime.md#the-number-of-missing-parity-bits),
$d=o(n/\ln n)$, $d\to\infty$ and $H=o(1)$. Fix $`0<\eta<1`$ and take

~~~math
         \ln B/\ln n\to\infty,\qquad
         \ln B\le (1-\eta)(\ln p)/d .
~~~

Let $W\ne0$ be a polynomial over $`\mathbb F_2`$ of degree $m\le v-d$,
and take $\epsilon$ uniformly on the coefficient vectors of
$W U$ for binary polynomials $U$ of width $v-m$. Write
$\nu(W)=\deg\gcd(W,\bar P)$ over $`\mathbb F_2`$. Then

~~~math
 \boxed{\displaystyle
 -d-O_A(d\ln n/\ln B)
        \le\log_2\Pr\{D_v(\epsilon)\le B\}\le-d+\nu(W).}             \tag{1}
~~~

The following bounds on $\nu$ hold for **any** nontorsion algebraic
unit with $H\to0$, independently of $p$. Set $\rho=H(1+m/d)$.

* For $W=1+T^m$ with $m\ge1$,

~~~math
                         \nu(W)\ll d\sqrt{\rho}.                     \tag{2}
~~~

* For $W$ with $K\ge2$ nonzero coefficients and $\rho\to0$, take
  $J=\lfloor\rho^{-1/(3(K-1))}\rfloor-1$. Whenever $J\ge2$,

~~~math
                \nu(W)/d\ll K\sqrt{\ln(2J)/J}.                       \tag{3}
~~~

Thus a mask of bounded weight and span $o(d/H)$ still gives probability
$2^{-d+o(d)}$ in (1). The same holds if the weight is
$o(\ln(1/\rho)/\ln\ln(1/\rho))$. A monomial has zero nullity.

The case $1+T^m$ imposes even parity in **every** residue class of
positions modulo $m$, since that is exactly vanishing modulo $T^m-1$.
For a product of $k$ such masks with individual periods at most $C d$
and total degree at most $v-d$, the upper exponent in (1) is at most
$`-d+O_C(kd\sqrt H)`$ by subadditivity of gcd degrees. In particular
$k=o(H^{-1/2})$ such periods together still leave $d-o(d)$ missing
bits. The product imposes multiplicities when factors overlap.

To prove (1), the cited norm argument shows that every relation of
norm at most $B$ is divisible by $P$. The first $d$ coefficients of
$U$ already make its residue modulo $\bar P$ uniform, so multiplication
by $W$ leaves rank $d-\nu(W)$. For the other side, the same reference
constructs a binary **subspace** of codimension at most
$`d+O_A(d\ln n/\ln B)`$ consisting entirely of parities of cost at most
$B$. Intersection with the image of $W$ has at most this codimension
inside the image.

## A determinant for the nullity, including repeated factors

We quantify the [finite-place determinant argument (6)](a-polynomial-divisibility-test-for-one-sparse-relation.md#two-distribution-estimates)
using the distinct sums of the actual exponents. Remove the initial
power of $T$ from $W$, harmless since $\alpha$ is a unit. Use its
zero-one lift $F$ over $\mathbb Z$, and write $`S_j`$ for the sums of
at most $j$ exponents from its support, with repetition and including
zero. Put $`N_j=|S_j|`$. Suppose the numbers $\alpha^s$, $`s\in S_J`$,
are linearly independent over $\mathbb Q$. For $1\le l\le J$, we claim

~~~math
  \frac{\nu(W)}d\le
       1-\frac{N_{J-l}}{N_J}
       +\frac{\tfrac12\ln N_J+JmH/d}{l\ln2}.                         \tag{4}
~~~

At a place above two normalize the valuation by $`v_2(2)=1`$. For
the conjugates $`z_i`$ of $\alpha$,

~~~math
             \sum_i\min(1,v_2(F(z_i)))\ge\nu(W).
~~~

Indeed multiplication by $F$ in the integral power basis has matrix
$M$ of rank $d-\nu(W)$ modulo two. The determinant of $M+2YI$ is
coefficientwise divisible by $2^{\nu(W)}$, by constant invertible
row operations modulo two lifted to integer elementary operations.
It equals $`\prod_i(F(z_i)+2Y)`$. The least coefficient valuation
adds under multiplication, proving the inequality even at ramified
primes.

Take a nonzero square minor $\Delta$ on $`N_J`$ embeddings of the
matrix with columns $`z_i^s`$, $`s\in S_J`$. For every $`s\in S_{J-l}`$
replace the column indexed by $s$ by the evaluations of $T^s F^l$.
This is triangular with diagonal one by the constant coefficient of
$F$. In each determinant term at most $`N_J-N_{J-l}`$ rows miss the
factor $F^l$. Average over conjugates of the determinant in a normal
closure. Each row visits every conjugate equally often, so the mean
valuation is at least

~~~math
             l\big(N_J\nu(W)/d-(N_J-N_{J-l})\big).
~~~

At infinity the original determinant has mean log absolute value at
most $`N_J(\tfrac12\ln N_J+JmH/d)`$ by the row norms. Since $\Delta$
is a nonzero algebraic integer, the product formula proves (4).

## The degree of every power and the period bound

Every nonzero power $\beta=\alpha^a$ has degree $D$ at least the
number $`d_0`$ of classes of conjugates modulo root-of-unity quotients.
The [class product](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights)
has degree $`d_0`$ and log measure $H$. Hence $`d_0\to\infty`$ by
bounded-degree finiteness and the [cubic degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution)
gives, uniformly in $a$,

~~~math
                     (\ln D)/D\le(\ln d_0)/d_0=o(H).                 \tag{5}
~~~

For $1+T^m$ take $D=\deg(\alpha^m)$ and $J=D-1$. Here $`N_j=j+1`$
and independence is automatic through $J$. Taking
$l=\lceil D\sqrt{\rho}\rceil$ in (4) proves (2) by (5) when
$\rho\le1/4$. Above this range the trivial bound suffices.

## Distinct sums and growing masks

For $a\ne0$ we use the phase estimate

~~~math
 \left|\frac1d\sum_i (z_i/|z_i|)^a\right|
               \ll\sqrt{|a|H/d+H}\qquad (|a|H/d\le1).               \tag{6}
~~~

Indeed let $`y_i`$ be the $D$ conjugates of $\beta=\alpha^a$, put
$`u_i=y_i/\max(1,|y_i|)^2`$, $r=1-1/D$ and $`h=|a|H/d`$. For $i\ne j$,

~~~math
 |1-r u_i\bar u_j|\ge\sqrt r\,|1-u_i\bar u_j|
       \ge\frac{\sqrt r\,|y_i-y_j|}
                    {\max(1,|y_i|)\max(1,|y_j|)} .
~~~

The latter inequality follows by squaring. Expand the log kernel,
use the nonzero integer discriminant off the diagonal and bound the
diagonal terms by $\ln D$. This gives

~~~math
   r\left|\sum_i u_i\right|^2
       \le-\sum_{i,j}\ln|1-r u_i\bar u_j|
       \le D\ln D+2D(D-1)h-\tfrac12 D(D-1)\ln r .
~~~

Replacing the folded numbers by their phases costs at most $2h$ in
the mean since $\beta$ is a unit. Each embedding occurs equally
often on taking the power. This proves (6) by (5).

Now take $J$ in (3). The columns indexed by $`s\in S_J`$ with entries
$`z_i^s/\max(1,|z_i|)^{Jm}`$ have normalized Gram matrix with each
entry within $O(\sqrt{J\rho})$ of the identity. Indeed replacing
them by the pure phases costs $O(JmH/d)$ per entry in the mean,
and (6) applies to all nonzero differences of indices. Since

~~~math
        N_J\le(J+1)^{K-1}\le\rho^{-1/3},
~~~

the operator error tends to zero uniformly for $K\ge3$ because
$J\le\rho^{-1/6}$. This proves the independence needed in (4).
For $K=2$ the stronger period estimate already gives (3).

Finally write each sum using the $K-1$ nonzero exponents, choosing
the least coefficient vector in graded lexicographic order. This
set of vectors is downward closed since a better representation
of a subvector would improve the original. If $`a_i`$ counts vectors
of total degree $i$, then $`ia_i\le(i+K-2)a_{i-1}`$ by deleting
one occurrence in all possible ways. Thus $`a_i/\binom{i+K-2}{K-2}`$
is nonincreasing, and so is $`N_j/\binom{j+K-1}{K-1}`$ by summing.
Consequently $`1-N_{J-l}/N_J\le (K-1)l/J`$. Use
$l=\lceil\sqrt{J\ln(2J)}\rceil\le J$ in (4) and
$`\ln N_J\le(K-1)\ln(J+1)`$ to obtain (3).
