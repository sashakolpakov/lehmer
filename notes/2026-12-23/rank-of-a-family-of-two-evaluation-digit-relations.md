# Rank of a family of two-evaluation digit relations

## Exponential growth from overlapping relations

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ in its multiplicative group. As in the [two-evaluation test](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#two-evaluations-of-the-same-short-word), take

~~~math
  s=s(n)\longrightarrow\infty,\qquad
  s\le(\log_2 n)^{1/5},\qquad
  b=\lceil(\log_2 n)/s\rceil,\qquad q=2^b .
~~~

Choose a set $\mathcal T$ of integers between $2$ and $\lfloor\sqrt n\rfloor$. For each $t\in\mathcal T$ let $`F_t`$ be a nonzero integer polynomial of degree at most $2s$ and coefficient magnitudes at most $q$, satisfying

~~~math
                       F_t(x)=F_t(x^t)=0\pmod p .                     \tag{1}
~~~

The digit differences can change with $t$. Let $J$ be the rational rank of their coefficient vectors. Require $\mathcal T$ to contain at least one prime $r\ge 11b/10$. This permits the original choice $r$ equal to the first prime at least $10^7 b$.

**Theorem.** Suppose either of the following holds.

* $\mathcal T$ contains an arithmetic progression of $(2s+1)^J$ distinct terms.
* $`|\mathcal T|>8s\,2^s(2s+1)^J`$.

Then the ordinary binary sums satisfy, with an absolute constant $`c>0`$,

~~~math
 \boxed{\displaystyle
  \ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
       \ge c n\,\omega(J),\qquad
  \omega(J)=\left(\frac{\ln\ln(3J)}{\ln(2J)}\right)^3 .}                \tag{2}
~~~

In particular any fixed bound on the rank gives a **uniform positive exponential rate**. With the prime $r$ from the original test one can replace $`8s\,2^s`$ in the second condition by $`8\mathrm e s\,2^{s/2}`$. Below we give more precise tests using the nonzero minors of the coefficient matrix and the orders of roots modulo two.

The smaller allowed $r$ makes the growth theorem nonvacuous even with known units. For instance take the real root $\alpha$ of $P=X^3-X-1$. Its other roots are a complex conjugate pair of modulus less than one, and $`1<\alpha<4/3`$ by evaluation. Take every $t$ from $2$ through $2\lceil11b/10\rceil$ and $`F_t=P P^{[t]}`$ where $P^{[t]}$ is the monic polynomial on the $`t`$th powers of the three roots. Its constant coefficient is $-1$, and the log measure of $`F_t`$ is $(t+1)\ln\alpha$. Thus the coefficient one-norm is at most $`2^6(4/3)^{t+1}<q`$ eventually, since $`2.2\ln(4/3)<\ln 2`$. The rank is at most three because the leading and constant coefficients of each $P^{[t]}$ sum to zero. The progression condition follows from $b\ge s^4$ and the prime condition from Bertrand's postulate. At all sufficiently large $n$ there is a reduction of $\alpha$ of order at least $n$ at an $n$-bit prime, by the [prime ideal theorem in this fixed field](https://arxiv.org/pdf/1803.02823#page=2). Indeed there are $\gg 2^n/n$ such primes before the order restriction, and all excluded primes divide the nonzero product of the norms of $\alpha^j-1$ for $`1\le j<n`$, of log magnitude $O(n^2)$.

## One factor and its conjugates

There is a single monic irreducible polynomial $P$ of degree $d\le s$ vanishing at $x$ modulo $p$, with nontorsion unit roots, such that

~~~math
    0\lt H=\ln M(P)\le0.64,\qquad
                 P\mid F_t(X),\quad P\mid F_t(X^t)
                         \quad(t\in\mathcal T).                       \tag{3}
~~~

For the original $r$ one has $H\le10^{-6}$. To verify this, apply the [resultant and powering argument](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#passing-to-an-integer-divisibility-test) to $`F_r`$. A primitive irreducible factor $P$ giving the root $x$ divides $`F_r(X^r)`$ over $\mathbb Q$, since otherwise the nonzero resultant divisible by $p$ has log magnitude at most

~~~math
       2sr\ln(q\sqrt{2s+1})+2s\ln((2s+1)q)=o(n).
~~~

This holds even for $r$ as large as $\sqrt n$. The order assumption excludes $X$ and cyclotomic factors. The prime satisfies $`r-1>4s^2`$, so taking $`r`$th powers preserves the degree. The powered polynomial has log measure $rH$ and also divides $`F_r`$. The two factors are distinct since $`H>0`$. Thus $d\le s$ and $H\le\ln(q\sqrt{2s+1})/r\le0.64$ eventually, forcing unit endpoints. Now any nonzero evaluation of $`F_t(X^u)`$ at a root of $P$, with $u=1$ or $t$, has log absolute norm at most $2suH+d\ln((2s+1)q)=o(n)$. It cannot reduce to zero. This proves (3). The factor giving $x$ is unique among those in (3), since two distinct ones sharing this root would have nonzero resultant divisible by $p$ and of log magnitude $O(s^2)=o(n)$ by the coefficient bounds.

Let $\alpha$ be a root. No $\alpha^t$ for $`t>1`$ is a conjugate of $\alpha$. Otherwise iterating a finite-order field automorphism sending $\alpha$ to $\alpha^t$ would give a root of unity. Hence $`U_t=F_t/P`$ is integral and vanishes at the $`t`$th powers of **all** conjugates of $\alpha$. The $`U_t`$ have the same rank $J$.

Group the $d$ conjugates into classes in which quotients are roots of unity. Write $a$ for the number of classes. There is a nontorsion unit of degree exactly $a$ and log measure exactly $H$. Indeed take $T$ divisible by the orders of all the torsion quotients, $\gamma=\alpha^T$ and

~~~math
                \eta=N_{\mathbb Q(\alpha)/\mathbb Q(\gamma)}(\alpha).
~~~

The degree of $\gamma$ is $a$, and no two of its distinct conjugates have a torsion quotient. From $\eta^T=\gamma^{d/a}$ it follows that $\mathbb Q(\eta)=\mathbb Q(\gamma)$, since $\gamma^{d/a}$ retains degree $a$. The norm groups together conjugates of the same modulus. The sum of positive log moduli is unchanged, as claimed. In particular a strict record for smallest positive log measure through its degree has $a=d$.

We will show that the hypotheses of the theorem imply $`a<2J`$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) then gives $H\gg\omega(J)$, absorbing bounded degrees by finiteness at bounded measure. At the original $n$ positions all binary equalities lift, since a nonzero difference has log absolute norm at most $`(n-1)H+d\ln n<\ln p`$. The [first-sign entropy bound (9)](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies) gives a log support of at least $n(1-e^{-2H})/2\gg nH$. This proves (2) once we have the class bound.

## Counting the nonzero minors

Take a basis $`A_1,\ldots,A_J`$ for the rational span of the $`U_t`$. Form its coefficient matrix with $J$ rows, using columns $0,\ldots,2s-d$. Define

~~~math
      N=J!\,\#\{\text{nonzero maximal minors}\}
               \le (2s-d+1)^J.                                       \tag{4}
~~~

For a suitable basis of sparse polynomials with $`h_i`$ terms, one can also use $`N\le J!\prod_i h_i`$ by expanding the minors. One can repeat the argument using $`F_t`$ instead of $`U_t`$, and take the smaller of the two bounds. These refinements can be used directly in place of $(2s+1)^J$ in the theorem.

Suppose $a\ge 2J$. The multiplicative group generated by the conjugates modulo its torsion subgroup is free abelian of finite rank. Order it lexicographically in a basis. None of the conjugates has the identity class. Reversing the order if necessary, choose $J$ conjugates $`\alpha_1,\ldots,\alpha_J`$ with distinct classes strictly above the identity, listed in increasing order. Consider

~~~math
          D(t)=\det\big(A_i(\alpha_j^t)\big)_{1\le i,j\le J}.
~~~

For every $t\in\mathcal T$ the nonzero relation $`U_t`$ makes this determinant zero. Multilinearity in columns gives an expansion

~~~math
             D(t)=\sum_{\lambda} c_\lambda\lambda^t,\qquad
            \lambda=\prod_{j=1}^J\alpha_j^{k_j} .                      \tag{5}
~~~

Only the ordered tuples of distinct exponents $`k_j`$ with a nonzero coefficient minor contribute. Thus there are at most $N$ terms before collecting equal bases.

One term has a **strictly largest class** modulo torsion. To see this, row reduce the basis to have distinct leading degrees $`h_1'<\cdots<h_J'`$. In a determinant term that matches the rows to the conjugates, using a lower power than the leading one in any row strictly decreases the product class because all the selected classes are positive in the order. Among assignments of the leading degrees, any inversion can be swapped to increase the class. Hence the unique maximum uses $`h_i'`$ at $`\alpha_i`$. Its coefficient is nonzero.

On an arithmetic progression of step $`u>0`$ the largest term therefore survives even after grouping equal $\lambda^u$. The first $N$ consecutive zero values on that progression are impossible by the ordinary Vandermonde determinant on the distinct bases after grouping.

## Arbitrary sets of exponents

We give a finite counting argument that avoids any spacing requirement. Let $`T_0`$ be the least common multiple of the multiplicative orders of the roots of $P\bmod 2$, in an algebraic closure. Put

~~~math
       L=2^{1+\lceil\log_2 d\rceil}T_0 .
~~~

Then $`L\le 4d\,2^d`$. Indeed each irreducible factor of degree $f$ contributes an order dividing $2^f-1$. For reciprocal $P$ we have the improved bound

~~~math
                   L\le 4\mathrm e d\,2^{d/2}.                        \tag{6}
~~~

A pair of distinct reciprocal factors of degree $f$ needs only one $2^f-1$. Each self-reciprocal irreducible factor other than $X-1$ has degree $2f$ and order dividing $2^f+1$. In fact inversion on its roots is a nonidentity Frobenius power of order two. For each $f$ include the factor $2^f+1$ only once and use $`\prod_{f\ge1}(1+2^{-f})\le\mathrm e`$. For the original $r$, reciprocity follows from $H\le10^{-6}$ and [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169).

In the ring of integers of a splitting field, $`\alpha_j^L\equiv1\bmod 4`$ for every $j$. Indeed the radical of $P\bmod2$ divides $`X^{T_0}-1`$, and raising this last polynomial to $`2^{\lceil\log_2 d\rceil}`$ includes all multiplicities. Thus $`\alpha_j^{L/2}\equiv1\bmod 2`$ and one more squaring suffices.

**Claim.** In any fixed residue class of $t$ modulo $L$, fewer than $2N$ positive integers give $D(t)=0$. Consequently $`|\mathcal T|<2LN`$ if $a\ge 2J$. This proves the arbitrary-set case of (2).

Fix the class $`t=t_0+Lz`$ with $`0\le t_0<L`$ and $z\ge0$. Clear denominators in (5) and group terms. The sequence in $z$ becomes

~~~math
            \sum_{\nu=1}^h b_\nu(1+y_\nu)^z,\qquad
     1\le h\le N,\qquad y_\nu\in4\mathcal O ,
~~~

with $\mathcal O$ the ring of integers of the splitting field, $`b_\nu`$ nonzero algebraic integers and $`y_\nu`$ distinct. The largest class survives. Put $`A_k'=\sum_\nu b_\nu y_\nu^k`$. Among $`A_0',\ldots,A_{h-1}'`$ at least one is nonzero by Vandermonde. Let $w$ be the largest integer for which they all belong to $2^w\mathcal O$. The recurrence with characteristic polynomial $`\prod_\nu(X-y_\nu)`$ gives

~~~math
           A_k'\in2^{w+2(k-h+1)}\mathcal O
                                      \qquad(k\ge h).                 \tag{7}
~~~

Indeed the coefficient on the term $i$ places back is divisible by $4^i$.

If $2h$ different nonnegative indices $`z_j`$ were zeros, take an integer $K$ at least $2h$ and at least their maximum. The polynomial

~~~math
                 B(Z)=\sum_{k=0}^K A_k'\binom Zk
~~~

vanishes at all the $`z_j`$ by the finite binomial theorem. Work over $\mathcal O$ with odd integers inverted. For $k\ge 2h$, every coefficient in the $`k`$th summand is divisible by $2^{w+1}$ in this ring, by (7) and $`v_2(k!)\le k`$. On division by the monic polynomial $`\prod_{j=1}^{2h}(Z-z_j)`$ these terms still have remainder divisible coefficientwise by $2^{w+1}$. The total remainder vanishes and the sum of the earlier terms has degree below $2h$. Therefore that earlier sum also has coefficients divisible by $2^{w+1}$. Evaluating at $0,\ldots,h-1$ and inverting the lower triangular binomial matrix of diagonal ones gives the same divisibility for $`A_0',\ldots,A_{h-1}'`$. Inverting odd integers cannot change divisibility of algebraic integers by powers of two. This contradicts the choice of $w$ and proves the claim.

For a union of several prescribed subspaces one may group the exponents according to a subspace containing their relation. If their ranks are $`J_i`$ and their respective counts in (4) are $`N_i`$, the same argument gives $`|\mathcal T|<2L\sum_i N_i`$ whenever $`a\ge2\max_i J_i`$. On a progression the product of their determinants has a unique largest class and at most $`\prod_i N_i`$ terms, so that many consecutive terms suffice there. The ordered group can be fixed once with at least $`\max_i J_i`$ positive classes.

## A polynomial-length test using reduction modulo two

Let $\zeta$ be **any** root of $P\bmod 2$ of order $T$. Then

~~~math
            \boxed{\displaystyle
               |\{\zeta^t:t\in\mathcal T\}|
                     \le (2s-d)(2^J-1).}                              \tag{8}
~~~

In fact replace each $`U_t`$ by its primitive part. It belongs to the lattice obtained by intersecting its rational span of dimension $J$ with $\mathbb Z^{2s-d+1}$, where the span is taken over all $t$. Reduction of this lattice has at most $2^J-1$ nonzero vectors. The primitive polynomial still vanishes at the $`t`$th powers of every conjugate, so its substitution at $X^t$ is divisible by the monic $P$. Thus its nonzero reduction vanishes at $\zeta^t$. Counting roots over the algebraic closure proves (8). The same bound applies to the **union** over all $\zeta$. Replacing two by a prime $\ell$ gives the factor $(\ell^J-1)/(\ell-1)$ by counting projective classes.

On a progression of length $K$ and step $u$ the left side of (8) equals $\min(K,T/\gcd(T,u))$. Thus as soon as a reduced root has effective order greater than $(2s-d)(2^J-1)$, a progression with one more site than that bound rules out rank at most $J$. For example $`J\le 2\log_2 s`$ requires at most $2s^3+1$ sites in this large-order case. This criterion is conditional on the order. It does not assert a large order for every factor.

## A logarithmic deadline with growing rank

Return to the original prime $r$ and write $`D_m(x)`$ for the signed differences in the two-evaluation test. Under either rank condition in the theorem we have, for the factor in (3),

~~~math
  \boxed{\displaystyle
      m\ll \frac{d\ln q}{\omega(J)}
            + s(\ln(2s))^6\ln\ln n
      \quad\text{for some }m\text{ with }0\ne u,\quad
                              u,qu\in D_m(x).}                        \tag{9}
~~~

Indeed apply the [simultaneous length estimate (5)](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#the-first-length-including-all-multiplicities) to $G=P$ with $H\gg\omega(J)$. Nonvanishing survives at the prime by the [denominator norm bound](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#the-same-two-words-at-every-prime). The error in (9) is $o(\ln n)$ in the entire allowed range of $s$. In particular $m\ll\ln n$ whenever $`d\le s\,\omega(J)`$.

All the conjugate classes above have size $e=d/a$. Thus the deadline also holds under the sufficient condition $`2eJ\le s\,\omega(J)`$. When $P$ has no torsion quotient between distinct roots, including each strict degree record, we have $`d=a<2J`$. Thus $m\ll\ln n$ under the explicit growing-rank restriction

~~~math
                  J\le s\left(\frac{\ln\ln s}{\ln s}\right)^3 .       \tag{10}
~~~

Here $J/\omega(J)\ll s$ by eventual monotonicity of $\omega$ and $J\le s$. One can also choose a single pair for all eligible roots of the family subject to the same restriction on their factors. Apply the same length estimate to the product of the distinct factors of the original test that divide every $`F_t(X)`$ and $`F_t(X^t)`$ and have the stated degree bound or torsion condition. This product inherits the original total measure and degree upper bounds, and the largest individual $d/H$ controls the deadline.

For an illustration put $s=\lfloor\ln\ln n\rfloor$. For any fixed $`\epsilon>0`$, $`|\mathcal T|\ge\exp(((\ln2)/2+\epsilon)s)`$ implies the arbitrary-set condition with (6) for all ranks in (10), since $J\ln(2s+1)=o(s)$. The range of powers from $10^7 b$ to $2\cdot10^7 b$ has $\exp((1+o(1))s)$ integers. In particular the result applies to a fixed positive density in this interval, with the required prime included. A stable factor of degree $d$ in this density regime must have

~~~math
        J\ge \min\left\{\frac d2,
                   \ \left(1-\frac{\ln2}{2}-o(1)\right)
                                      \frac{s}{\ln s}\right\}
~~~

by $`|\mathcal T|<2LN`$ whenever $d\ge2J$. Here stability means precisely the absence of torsion quotients. The power and rank assumptions concern several input relations. The single-relation deadline of order $\ln n$ in full generality remains open.
