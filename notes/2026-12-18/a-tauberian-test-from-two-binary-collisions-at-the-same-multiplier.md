# A Tauberian test from two binary collisions at the same multiplier

For each $n$ choose a prime uniformly among $2^{n-1}<p<2^n$. At a multiplier $x\in\mathbb F_p^\times$ put $W=\sum_{i=0}^{n-1} B_i x^i$ with ordinary independent fair bits. Use $R=n^4$ and write
~~~math
   q_n(x)=\Pr\left(\sum_{a=1}^R W_a=\sum_{a=1}^R W'_a\right),\qquad
   A_n=\mathbb E_p\sum_{\mathop{\rm ord}_p(x)\ge n}q_n(x)^2 .            \tag{1}
~~~
All samples are independent. Equivalently, take two independent differences of sums of $R$ words, and count the eligible multipliers where **both** differences vanish. The prime and the words are independent. The number $A_n$ is an expectation of a count, with no minimization and no division by the number of multipliers. We take $n\ge3$.

Write $h=\inf_\alpha\ln M(\alpha)$ over nontorsion algebraic units. Associate to each such unit its degree $d$ and number $s$ of unit-circle conjugates, counting both members of each complex pair. Define
~~~math
    m_*=\min_{\alpha:\ \ln M(\alpha)=h}(4d+s),
       \qquad \min\varnothing=+\infty .
~~~
We prove
~~~math
 \lim_{n\to\infty} A_n^{1/n}=e^{-2h},\qquad
 \limsup_{\substack{n\to\infty\\n=2^j}}
           \frac{\ln(A_{2n}/A_n^2)}{\ln n}=m_* .                         \tag{2}
~~~
In particular **any polynomial bound** $A_{2n}\le n^C A_n^2$ on all sufficiently large dyadic widths would prove the positive gap. It would actually prove attainment, with a minimizing degree at most $C/4$. The bound with $C=48$ is equivalent to the degree-ten benchmark never losing. In fact the second limit holds over **all** widths, so a polynomial bound along any unbounded subsequence would suffice. We first prove the displayed version with fixed-field prime counting, then the stronger statement via (15).

The generating series $F(z)=\sum_{n\ge3} A_n z^n$ has radius $\mathcal R=e^{2h}$. At its positive boundary there is a second alternative.

* If the infimum is attained, $`A_n\sim K\mathcal R^{-n} n^{-m_*}`$ for some $K>0$. The derivative of order $`m_*-1`$ diverges logarithmically there and all lower derivatives converge.
* If the infimum is unattained, $A_n\mathcal R^n$ tends to zero faster than every inverse polynomial. All derivatives converge absolutely on the closed disk. Nevertheless the positive boundary point is singular.

The dyadic test removes the unknown radius. In particular any failure of the positive gap would force ratios larger than every fixed power of $n$ along dyadic subsequences. A positive unattained infimum would also give this behavior.

For the goal of proving $h>0$, the [third moment test](#a-weaker-sufficient-estimate-for-a-positive-gap) allows much faster growth of the ratios. The [same-width comparison](#adding-one-word-per-sample) expresses it using only the fractional change in the finite experiment on adding one more word to each sum. An [exact boundary test](#an-exact-boundary-test-for-ordinary-subset-growth) uses that same change divided by a logarithm of the count.

To connect the tests to the original subsets, let $Y_n(x)$ count the distinct values of one word. The [small collision-entropy lifting theorem](a-parity-bound-for-the-collision-entropy-gained-by-doubling.md) produces a nontorsion unit of log measure $O(v)$ whenever $v=-\ln\Pr(W=W')/n$ is sufficiently small at an eligible multiplier of a sufficiently large prime. Since $v\le\ln Y_n(x)/n$, a positive $h$ forces $Y_n(x)\ge e^{c n}$ uniformly for some $c>0$. Conversely every fixed nontorsion unit has eligible reductions in every sufficiently large prime dyad, by the fixed-field argument below. Its native word has at most $(1+2n)^d e^{nH}$ outputs, where $H$ is its log measure. Indeed scale the embedding coordinate at $z$ by $\max(1,|z|)^{-(n-1)}$. The scaled outputs fit in a box of coordinate radius $n$ and distinct outputs have maximum distance at least $e^{-(n-1)H/d}$ by the nonzero integer norm. Packing in the product of intervals and complex disks of real dimension $d$ gives the bound. Reduction can only decrease the count. Thus a uniform positive exponential rate forces $h>0$ too.

## Separating common factors from accidental prime coincidences

Write $F_1,F_2$ for the two random difference polynomials of degree less than $n$. Their coefficients are independent with probabilities $4^{-R}\binom{2R}{R+k}$ at $k\in[-R,R]$. The largest probability $b_R=4^{-R}\binom{2R}{R}$ is $O(R^{-1/2})$ by Stirling. If either polynomial is identically zero the expected root count from this event is at most $2^{n+1} b_R^n$. Otherwise, for sufficiently large $n$, their contents have magnitude less than the prime and each has at most $n$ roots modulo it.

Fix a nonzero $F_1$. Each nonzero root modulo $p$ is marked by a primitive irreducible factor $P\ne T$ with $P(x)=0$. Its measure satisfies $M(P)\le M(F_1)\le R\sqrt n$ by Jensen and Parseval. If $P$ does not divide $F_2$ over $\mathbb Q$, the primes of joint vanishing marked by $P$ divide a nonzero integer with
~~~math
               |\mathrm{Res}(P,F_2)|\le(nR)^{\deg P} M(P)^{n-1}.
~~~
This follows by evaluating at the complex roots, including the leading coefficient of $P$ in the resultant. There are $O(\ln n)$ such primes in the dyad per factor. Summing over at most $n$ factors and counting at most $n$ roots per prime, the prime average of all these contributions is $`O(n^3\ln n\,2^{-n})`$ by the prime number theorem. The bound is uniform in the two difference polynomials.

For a complex root $\alpha$ of $P$, write $q_n(\alpha)=\Pr(F_2(\alpha)=0)$ as in (1) with equality in the number field. Common factors of the following kinds cost $O(ne^{-0.38 n})$ in expectation. Indeed it suffices to bound $q_n(\alpha)$ by $e^{-0.38n}$ for each marked factor of the fixed $F_1$, since the sum of factor degrees is at most $n$.

1. If $\alpha$ is not an algebraic unit, one ordinary binary word is injective there. Otherwise a difference trimmed of monomial factors would have leading and constant coefficients of magnitude one. Conditioning on all other words gives $q_n(\alpha)\le2^{-n}$.
2. For a root of unity of order $r$ marked at an eligible $x$, we have $r\ge n$. Its degree $d=\varphi(r)$ is at least $n/(1+\log_2 n)$ for large $n$ by ordering the prime divisors in the totient product. The first $d$ powers are linearly independent and $d<n$ for a factor under consideration. Thus $q_n(\alpha)\le b_R^d$ by conditioning on all later coefficients. This is at most $\exp(-(2\ln 2-o(1))n)$.
3. For a nontorsion unit with $H=\ln M(\alpha)\ge0.4$ use the estimate below.

For all nontorsion units with $d\le n$, set $\sigma^2=R/2$ and $D_t=\sum_{a\in\mathbb Z}e^{-a^2/(2t^2)}$. We have
~~~math
            q_n(\alpha)\le \frac{D_{\sigma e^{-H}}^{\,n-d}}{D_\sigma^n}.
                                                                         \tag{3}
~~~
This is the [Gaussian inequality with the rank term](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) with one progression and $R$ copies of the word. For clarity, on the character torus of $\mathbb Z[\alpha]$ each squared cosine is raised to the power $R$. Its value at a phase $u$ is at most $`\exp(-R\pi^2\|u\|^2)`$ with distance to the nearest integer. By pairing opposite terms in Poisson summation this is bounded above by the characteristic function of the centered integer Gaussian of width $\sigma$. The integral bounds $q_n$ by the probability of a Gaussian relation. Each relation polynomial is an integral multiple of $P$. Reflect the inside roots of $P$ in the circle, rescaling to preserve the modulus of $P$ on the circle. The new constant coefficient has magnitude $e^H$. By Parseval the squared norm of each product with the same cofactor is unchanged. Retaining the first $n-d$ coefficients leaves a triangular form with diagonal of magnitude $e^H$. Summing each cofactor coordinate from last to first uses the fact that a translated Gaussian sum is maximized at zero. Division by $D_\sigma^n$ proves (3).

The bound decreases with $H$. For $0\le H\le0.4$ Poisson summation gives uniformly
~~~math
         q_n(\alpha)\le (1+o(1))e^{-(n-d)H}(\pi R)^{-d/2},              \tag{4}
~~~
since the relative errors before taking powers are $O(e^{-cR})$ for some absolute $c>0$. At $H=0.4$ this settles case 3 by monotonicity.

## A uniform sum over the degrees

Let $\mathcal P_d$ consist of monic irreducible nontorsion unit polynomials of degree $d$ with $H(P)=\ln M(P)<0.4$. Let $r_n(P)$ be the average number of eligible roots of $P$ at the primes of (1). Always $r_n(P)\le d$. The preceding estimates and independence give
~~~math
    A_n\le O(e^{-0.36n})+
      \sum_{d\lt n}\sum_{P\in\mathcal P_d}r_n(P)q_n(\alpha_P)^2,             \tag{5}
~~~
where $\alpha_P$ is any complex root of $P$. Indeed $P$ divides both polynomials with probability $q_n(\alpha_P)^2$. Conversely the sum over **any fixed finite collection** of these polynomials is a lower bound for $A_n$ once $n$ is large enough. Distinct members have disjoint roots modulo all primes beyond the prime divisors of their pairwise resultants. Exact vanishing at $\alpha_P$ always gives modular vanishing at every root of $P$.

For fixed $P$, we have $r_n(P)\to1$. Outside finitely many primes the roots of $P$ count the degree-one prime ideals over $p$ in the field of $\alpha_P$. The prime ideal theorem in this fixed field gives mean one over the dyad, since prime ideals of residue degree at least two contribute $O_P(2^{n/2})$ through $2^n$. The primes with an excluded root of small order divide
~~~math
          \prod_{j=1}^{n-1}|N_{\mathbb Q(\alpha_P)/\mathbb Q}
                                  (\alpha_P^j-1)|.
~~~
This is a nonzero integer with logarithm $O_P(n^2)$, so costs at most $O_P(n)$ primes in the dyad. No uniform prime ideal theorem is needed.

The crucial uniform bound is
~~~math
                       |\mathcal P_d|\le(12d)^d.                         \tag{6}
~~~
Suppose two distinct members $P,Q$ agree coefficientwise modulo $12d$. Then $Q(\alpha_P)$ is divisible by $12d$ in the ring of integers. Its nonzero norm has magnitude at least $(12d)^d$. On the other hand, the absolute Vandermonde determinant of all $2d$ roots is
~~~math
  |\mathrm{disc}(P)\mathrm{disc}(Q)|^{1/2}|\mathrm{Res}(P,Q)|
      \le (2d)^d (M(P)M(Q))^{2d-1}
      < (2d e^{1.6})^d < (12d)^d .
~~~
The inequality applies Hadamard to the rows of powers from zero to $2d-1$. Both discriminants have magnitude at least one and the resultant is the norm just considered. This contradiction proves injectivity on the $d$ free residues.

Let $\tau=1.1762808\ldots$ be the degree-ten Salem benchmark. In particular $0\le h\le\ln\tau<0.163$. By (4) and (6) the contribution in (5) from degrees at least $L$, multiplied by $e^{2nh}$, is at most
~~~math
      2\sum_{L\le d\lt n}d\left(\frac{C d}{n^4}\right)^d
                     =O_L(n^{-3L})                                      \tag{7}
~~~
for each fixed $L\ge1$, with $C$ absolute. Here $e^{-2n(H-h)}\le1$ and $e^{2dH}\le e^{0.8d}$. The estimate also works with $h$ replaced by the minimum $h_{n-1}$ among nontorsion units of degree at most $n-1$ for $n>10$. Finiteness at bounded degree follows already from (6) below the cutoff. In particular
~~~math
                        A_n\ll n^{-3} e^{-2n h_{n-1}} .                  \tag{8}
~~~
The exponentially small error in (5) is absorbed since $2h_{n-1}<0.326$.

## Fixed polynomials and the boundary of the first series

Fix $P$ of degree $d$ in (5), and write $s$ for the number of its roots of modulus one. We claim that for some $k_P>0$,
~~~math
            q_n(\alpha_P)\sim k_P e^{-nH(P)} n^{-2d-s/2}.               \tag{9}
~~~
Let $\Lambda_n$ be the lattice in $\mathbb Z^n$ of coefficient vectors of multiples of $P$. The [uniform binomial estimate, equation (4)](ordinary-binary-collision-counts-at-two-widths-without-a-prefix-filter.md#a-binomial-estimate-uniform-in-the-relation-lattice) with ambient width $n$ and auxiliary parameter $\sqrt R=n^2$ gives
~~~math
      q_n(\alpha_P)=(\pi R)^{-n/2}\bigl(1+O(n/R)\bigr)
                    \sum_{a\in\Lambda_n}e^{-\|a\|_2^2/R}.
~~~
The columns of the shift matrix $B$ of $P$ are a basis. The map $y\mapsto B^{\mathsf T}y$ takes the dual in the span bijectively onto $\mathbb Z^{n-d}$ and has norm at most $`\|P\|_1`$. Thus Poisson summation replaces the Gaussian sum by $(\pi R)^{(n-d)/2}/\det\Lambda_n$ with relative error bounded by
~~~math
    \left(\sum_{v\in\mathbb Z}e^{-\pi^2 Rv^2/\|P\|_1^2}\right)^{n-d}-1
                 =o_P(1).
~~~

Here $\det\Lambda_n$ denotes covolume. Write the first $n$ powers of $\alpha_P$ in the power basis as columns of $C_n=[I_d\ U]$. The integer kernel has basis matrix $[-U^{\mathsf T}\ I_{n-d}]^{\mathsf T}$. By the determinant identity for $I+U^{\mathsf T}U$,
~~~math
   (\det\Lambda_n)^2=\det(C_n C_n^{\mathsf T})
     =\frac{\det(V_n V_n^*)}{|\mathrm{disc}(P)|},
       \qquad V_n=(z^j)_{P(z)=0,\ 0\le j\lt n}.
~~~
The last equality follows from $V_n=V_d C_n$. Multiply each expanding row by $z^{-(n-1)}$ and each unit-circle row by $n^{-1/2}$. The contracting rows converge in Gram matrix to the sequences of powers of the inside roots. The expanding rows, read backwards, have the analogous limit for the reciprocals of the outside roots. Both Gram blocks are positive definite by Vandermonde independence. Cross terms between them vanish by geometric decay from opposite ends. Each has bounded row one-norm, so cross terms with the normalized circle rows vanish too. The circle block tends to the identity by the geometric sum for distinct phases. This yields
~~~math
                  \det\Lambda_n\sim c_P e^{nH(P)} n^{s/2},
                    \qquad c_P>0 .
~~~
Consequently (9) holds with $k_P=\pi^{-d/2}/c_P$.

Taking a single fixed $P$ arbitrarily close to $h$ in the lower bound and using (8) proves the first limit in (2). If the infimum is attained, choose $L$ with $`3L>m_*`$. The fixed finite collection below $L$ includes every minimizer of $4d+s$ at height $h$. By (7) and (9), using $r_n(P)\to1$ for just that finite collection,
~~~math
  A_n\sim K e^{-2nh}n^{-m_*},\qquad
  K=\sum_{P:\ H(P)=h,\ 4\deg P+s(P)=m_*}k_P^2>0 .                       \tag{10}
~~~
Each polynomial is counted once. If the infimum is unattained, every fixed finite collection is exponentially negligible after normalization. Taking $L$ arbitrarily large in (7) proves decay faster than every inverse power.

For (10), the series for $`F^{(m_*-1)}(t\mathcal R)`$ is asymptotic to $`K\mathcal R^{1-m_*}\ln(1/(1-t))`$ as $t\uparrow1$, by comparison with the harmonic series weighted by $t^n$. The other convergence assertions follow by absolute comparison. In the unattained case, analyticity at $\mathcal R$ would allow summing the Taylor series there at $\mathcal R+\delta$ for some $\delta>0$. Expanding its coefficients by the convergent derivative sums and interchanging nonnegative terms would give convergence of the original series beyond its radius.

## Removing the radius by doubling

Put $B_n=A_{2n}/A_n^2$, $D_n=\ln B_n$ and $f_n=-\ln A_n-2hn$. The averages are positive because primitive roots are eligible and identical inputs always give collisions. We know $f_n=o(n)$, so the identity $D_n=2f_n-f_{2n}$ gives the convergent telescoping sum
~~~math
                    f_n=\sum_{j=0}^{\infty}2^{-j-1}D_{2^j n}.           \tag{11}
~~~
If $D_n\le C\ln n$ at all sufficiently large dyadic widths, then $f_n\le C(\ln n+\ln2)$ there. This contradicts the faster than polynomial decay in the unattained case. In the attained case (10) gives
~~~math
                        B_n\sim\frac{n^{m_*}}{2^{m_*}K}.                 \tag{12}
~~~
This proves the second assertion of (2). Attainment implies $h>0$ by Kronecker's theorem.

In fact the exact bound $B_n\le n^{48}$ eventually on dyads is equivalent to $h=\ln\tau$. In one direction (2) gives an attaining degree at most 12. The [bounded-degree comparison below degree 20](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) excludes a smaller measure, since a fixed polynomial of smaller measure would beat the benchmark score at every sufficiently large width. Conversely the degree-ten polynomial $P_0$ with expanding root $\tau$, contracting root $\tau^{-1}$ and eight circle roots gives $`m_*\le48`$ if $h=\ln\tau$. When equality holds, the two off-circle Gram blocks in the preceding calculation are both the scalar $(1-\tau^{-2})^{-1}$. Hence
~~~math
        K\ge k_{P_0}^2=\pi^{-10}|\mathrm{disc}(P_0)|(\tau-\tau^{-1})^2
                          >2^{-48},
~~~
where even $\tau>1.1$ and $\pi<4$ suffice. Equation (12) proves the claimed bound in both cases.

## A positive series with known radius

Define directly from (1)
~~~math
                         \Phi(z)=\sum_{n\ge3}B_n z^n .
~~~
Its radius is exactly one since $D_n=o(n)$. We have the following alternatives.

* If the infimum is attained, then as $t\uparrow1$,
~~~math
           \Phi(t)\sim\frac{m_*!}{2^{m_*}K}(1-t)^{-m_*-1}.              \tag{13}
~~~
* Otherwise, for every finite $a>0$,
~~~math
                \limsup_{t\uparrow1}(1-t)^a\Phi(t)=+\infty .             \tag{14}
~~~

The Abelian direction (13) follows by comparison of (12) with the coefficients of $`(1-z)^{-m_*-1}`$. In the reverse direction positivity gives $`B_n\le e\,\Phi(e^{-1/n})`$. Thus any polynomial upper bound at the boundary implies attainment by (11). This proves (14). In particular $\Phi(t)=O((1-t)^{-49})$ is equivalent to $h=\ln\tau$, by (13) and the comparison above.

## A median degree in the finite experiment

In fact both limsups in (2) and (14) can be replaced by **limits**, in (2) even over all widths. To see why, retain every triple $(p,F_1,F_2)$ with its original probability and give that weight to each of its successful multipliers. Normalize by $A_n$. For a success, record the least degree of a common primitive irreducible integer factor of the two polynomials that vanishes at the multiplier modulo $p$. Record $n$ if either polynomial is zero or no such factor exists. Write $\ell_n$ for the least median of this integer-valued random variable. Its definition uses just integer factorization and the experiment of (1).

We will show
~~~math
       (2-o(1))\ell_n\ln n\ \le\ D_n
                    \ \le (7+o(1))\ell_{2n}\ln n .                         \tag{15}
~~~
The proof uses uniform prime counting only here. The bounds through (14) do not depend on it.

For any fixed $\epsilon>0$, the contribution of $d\ge\epsilon n/\ln n$ in (5) is at most $e^{-2nh-(3\epsilon-o(1))n}$ by the sum in (7). This is $o(A_n)$ by (2). This bound is also $o(n^{-10}A_n)$. The same conclusions hold at $2n$ with cutoff $\epsilon n/\ln n$. Consequently there is a sequence $b_n=o(n/\ln n)$ tending to infinity such that at both $i=n,2n$ all but $o(n^{-10}A_i)$ of the weight is accounted for by the factors in (5) with $d\le b_n$. One may let $\epsilon$ decrease to zero in steps, taking sufficiently large widths at each step. Distinct factors in this range cannot mark the same multiplier. The Vandermonde estimate of (6) for the union of their roots bounds the log of their nonzero resultant by $O(b_n\ln(2b_n))=o(n)$, less than $\ln p$. Thus with
~~~math
               u_i(P)=r_i(P)q_i(\alpha_P)^2,\qquad i=n,2n ,
~~~
the sum of $u_i$ over these factors is at most $A_i$. On this set the degree distribution weighted by $u_i/A_i$ agrees with the recorded distribution up to total variation $o(n^{-10})$. Indeed the exceptions of (5), including successful multipliers with any additional factor outside the range, have negligible weight. In particular $\ell_i\le b_n$ for both widths eventually.

For every factor in this range we need two comparisons. First, for $i=n,2n$,
~~~math
     (C i^5)^{-d}e^{-2iH}\le q_i(\alpha_P)^2
                         \le (C/i^4)^d e^{-2iH}.                        \tag{16}
~~~
Here and below $C$ is an absolute constant that may increase from line to line. The upper bound is (4). For the lower bound retain the zero dual term in the Poisson formula used in (9). The binomial approximation has uniform relative error $O(i^{-3})$ even for varying $P$. Hadamard applied to $V_i$ gives $\det\Lambda_i\le i^{d/2}e^{(i-1)H}$ since $|\mathrm{disc}(P)|\ge1$. This proves (16) without a bound on the nonzero dual terms.

Second, uniformly for $d\le b_n$,
~~~math
        (Cd)^{-d}\le r_n(P)\le C,\qquad
              C^{-1}r_n(P)\le r_{2n}(P)\le C r_n(P).                    \tag{17}
~~~
Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension of the field $K_P=\mathbb Q(\alpha_P)$ over itself. Its absolute field discriminant $\Delta$ is at most $|\mathrm{disc}(P)|\le d^d e^{0.8d}$ by Hadamard. Thus $\ln(\Delta d^d)=o(n)$ uniformly. At $X=2^i$ and $X/2$, their theorem gives the number of prime ideals through the endpoint with relative error $o(1)$ against
~~~math
          L(X)=\mathrm{Li}(X)-\theta\,\mathrm{Li}(X^\beta),
~~~
where the correction is absent if there is no exceptional zero. Here $\beta$ and $\theta$ depend only on the field. For the possible subtractive correction put $a_X=1-X^{\beta-1}$, and otherwise put $a_X=1$. In either case
~~~math
          L(X)-L(X/2)\asymp a_X X/\ln X,\qquad
                 L(X)\ll a_X X/\ln X .
~~~
Indeed the derivative in the subtractive case is $(1-t^{\beta-1})/\ln t$, whose numerator is increasing and comparable to $a_X$ on $[X/2,X]$. For the bound on $L(X)$ itself integrate $1/\ln t$ from $X^\beta$ to $X$ if $\beta\ge1/2$, and use the ordinary estimate if $\beta<1/2$. The relative errors therefore remain negligible after differencing. Moreover $a_X\le a_{X^2}\le 2a_X$, and the Stark bound (1.4) in that paper gives
~~~math
    a_X\gg\min(1,(1-\beta)\ln X)\gg (d^d\ln\Delta+\Delta^{1/d})^{-1}
           \ge (Cd)^{-d}
~~~
in the subtractive case. Hence $a_X\ge e^{-o(n)}$ uniformly.

Prime ideals of higher residue degree contribute at most $O(d\sqrt X)$, negligible in this range. No prime in the dyad divides the polynomial discriminant. No root has order $j<i$ there, since the nonzero norm of $\alpha_P^j-1$ has magnitude at most $2^d e^{jH}<2^{i-1}$. Division by the number of rational primes in the dyad gives $r_i(P)\asymp a_X$, proving (17).

Combining (16) and (17) yields
~~~math
      (n^3/C)^d u_n(P)^2\le u_{2n}(P)
                         \le (C n^7)^d u_n(P)^2 .                       \tag{18}
~~~
In the first inequality the net power is $8-5$. In the second it is $10-4$ plus at most one from $r_{2n}/r_n^2$. At least $A_n/3$ of the weight lies on the retained factors with $d\ge\ell_n$ for large $n$. By Cauchy–Schwarz,
~~~math
  (A_n/3)^2\le
       A_{2n}\sum_{\ell_n\le d\le b_n} (12d)^d(C/n^3)^d
           \le 2 A_{2n}(C'/n^2)^{\ell_n}.
~~~
Conversely at least $A_{2n}/3$ of the weight at the second width lies on the retained factors of degree at most $\ell_{2n}$. By (18) it is at most $(C n^7)^{\ell_{2n}} A_n^2$, using $\sum u_n^2\le(\sum u_n)^2$. This proves (15).

If the infimum is unattained, $\ell_n\to\infty$ because every fixed bounded range contributes an exponentially small fraction by (2), (5) and (6). Thus $D_n/\ln n\to\infty$ by (15). Combined with (12), this gives the full limit in (2). In (14), taking $n=\lfloor1/(1-t)\rfloor$ and retaining one term now proves divergence to infinity. In particular a polynomial upper bound along **any unbounded subsequence** of widths, or along any sequence of real arguments tending to one, would imply attainment. In the opposite direction, if $h=\ln\tau$ then (12) still gives the sharp eventual comparison with $n^{48}$.

## A weaker sufficient estimate for a positive gap

The preceding polynomial tests would force the infimum to be attained. A weaker test, aimed just at positivity, uses an Abel mean of logarithms. Put $a=\ln2$ and
~~~math
       g_j=-\frac{\ln A_{2^j}}{2^j},\qquad
       w_j=g_j-g_{j+1}=\frac{D_{2^j}}{2^{j+1}},\qquad
       W(z)=\sum_{j\ge2}w_j z^j .
~~~
We have $g_j\to2h$. By (15) the $w_j$ are eventually positive, so $\sum |w_j|<\infty$. In particular the zeroth moment is unconditionally finite. If $h=0$ we claim that
~~~math
  \limsup_{t\downarrow0}
    \frac{\sum_{j\ge2}j^3 w_j e^{-tj}}{\ln^4(1/t)}
     =\limsup_{J\to\infty}\frac{\sum_{2\le j\le J} j^3 w_j}{\ln^4 J}
     \ \ge\ \frac{3}{2(\ln2)^3}.                                        \tag{19}
~~~
Thus an upper bound strictly below this constant for either limsup proves a positive gap. The numerator on the left is $`(z\,d/dz)^3W(z)`$ at $z=e^{-t}$. Neither numerator uses $h$. A finite third moment would more than suffice.

Here is the Tauberian argument. Finitely many terms can be discarded in both limsups. For nonnegative terms let $U(J)$ be the cumulative sum of $j^3w_j$ through $J$ starting at some sufficiently large fixed $j_0$. Taking $t=1/(J\ln J)$ makes the Abel weight at least $1-o(1)$ on this initial segment. In the other direction the Abel sum equals
~~~math
                        \int_0^\infty e^{-y}U(\lfloor y/t\rfloor)\,dy .
~~~
If the partial-sum limsup is finite, bounding $U$ by any slightly larger multiple of $\ln^4 J$ for large $J$ gives the same upper bound for the Abel limsup by dominated convergence after normalization. One can dominate by a constant times $e^{-y}(1+\ln^4(2+y))$. This proves equality, including infinite limsups.

Suppose $h=0$. By (8) and [Dobrowolski's bound in its asymptotic form](https://arxiv.org/pdf/1211.3110#page=2),
~~~math
        g_j\ge(2-o(1))\left(\frac{\ln j}{a j}\right)^3 .                 \tag{20}
~~~
Indeed $H\ge(1-o(1))(\ln\ln d/\ln d)^3$ at large degrees, the function is eventually decreasing, and each bounded range has positive minimum. Now $g_j=\sum_{k\ge j}w_k$, so
~~~math
  \begin{aligned}
   \left(\frac{3}{2a^3}-o(1)\right)\ln^4 J
    &\le \sum_{j=j_0}^{J}\big(j^3-(j-1)^3\big)g_j
    \\ &\le \sum_{k\ge j_0}\min(k,J)^3w_k
    \\ &=\sum_{k\ge J}J^3\big(k^{-3}-(k+1)^{-3}\big)U(k).
  \end{aligned}                                                          \tag{21}
~~~
The first line uses $\sum_{j\le J}\ln^3 j/j\sim\ln^4 J/4$. The last line follows by exchanging nonnegative sums. The weights on $U(k)$ have total one, with mass at most $2^{-3b}$ on $k\ge2^bJ$ for each integer $b\ge0$. Their average of $\ln^4 k$ is therefore $\ln^4 J+O(\ln^3 J)$. If the partial-sum limsup were less than $3/(2a^3)$, the right side of (21) would contradict its left side. This proves (19).

The same argument gives a sufficient bound on medians. By (15) we have unconditionally
~~~math
                       \sum_{j\ge2} j\,\frac{\ell_{2^j}}{2^j}<\infty.
~~~
Using the upper half of (15) and shifting the index in (19), a sufficient estimate for the gap is
~~~math
           \limsup_{J\to\infty}
           \frac{1}{\ln^4 J}\sum_{j=2}^{J}j^4\frac{\ell_{2^j}}{2^j}
                       <\frac{3}{14(\ln2)^4}.                            \tag{22}
~~~
This allows exceptional large medians and requires no bound at each individual width. For example $\ell_n=O(n/(\ln n)^5)$ on dyads would give a numerator of order at most $\ln J$.

## Adding one word per sample

Write $A_n[r]$ for the experiment (1) with $r$ words on each side of each equality. The following statistic compares counts in the same cyclic groups with the same multipliers and the same binary words of length $n$. Set
~~~math
          L_n=R\left(1-\frac{A_n[R+1]}{A_n[R]}\right),\qquad R=n^4 .
~~~
It is nonnegative by convolution, or by the nonnegative Fourier moments below. We prove
~~~math
        (3/2-o(1))L_n\ln n\ \le\ D_n
                    \ \le (7+o(1))L_{2n}\ln n .                            \tag{23}
~~~
In particular
~~~math
 \begin{aligned}
   &\sum_{j\ge2}\frac{j L_{2^j}}{2^j}<\infty,
   \\ &\limsup_{J\to\infty}
     \frac{1}{\ln^4 J}\sum_{j=2}^{J}\frac{j^4L_{2^j}}{2^j}
                <\frac{3}{14(\ln2)^4}\quad\Longrightarrow\quad h>0 .
 \end{aligned}                                                            \tag{24}
~~~
The first line is unconditional. The second follows exactly as (22), using (19) and (23). Even a bound $L_n=O(n/(\ln n)^5)$ on dyads would suffice. Equivalently in this last pointwise test the fractional loss from adding a word is bounded by a constant times $1/(n^3(\ln n)^5)$.

First we can replace the medians in (15) by the **means** $m_i$ of the recorded degrees at $i=n,2n$. For the lower estimate put $v=\ln(n^2/C_1)$ with $C_1$ a sufficiently large absolute constant. By (18) and (6), summing over the retained factors,
~~~math
 \left(\sum_P e^{vd/2}u_n(P)\right)^2
       \le A_{2n}\sum_{1\le d\le b_n}(12d)^d (C e^v/n^3)^d
       \le A_{2n}.
~~~
Jensen's inequality after normalizing by $\sum_P u_n(P)$ gives $D_n\ge v m_n-o(1)$, since the discarded proportion is $o(n^{-10})$ and degrees are at most $n$. For the upper estimate set $T=\sum_P u_{2n}(P)$ over the retained factors, $\lambda_P=u_{2n}(P)/T$ and $w=\ln(Cn^7)$. By (18) and Jensen,
~~~math
    A_n\ge\sqrt{T}\sum_P\sqrt{\lambda_P}\,e^{-wd/2}
      \ge\sqrt{T}\exp\left(-\frac{w}{2}\sum_P\lambda_P d\right).
~~~
Here $\sqrt{\lambda_P}\ge\lambda_P$. Thus $D_n\le w m_{2n}+o(1)$.

We next show
~~~math
                  (1-o(1))m_n\le L_n\le(4/3+o(1))m_n.                   \tag{25}
~~~
For an eligible multiplier let $q_{n,r}(x)$ be its collision probability with $r$ words. Fourier inversion gives
~~~math
    q_{n,r}(x)=\frac{1}{p}\sum_{k\bmod p}
          \left|\mathbb E e^{2\pi i kW/p}\right|^{2r}.
~~~
Hence $q_{n,r}(x)^2$ is decreasing and log-convex in $r$. The statistic $L_n$ is the average of
~~~math
               R\left(1-\frac{q_{n,R+1}(x)^2}{q_{n,R}(x)^2}\right)
~~~
under the success weights of (1). Each value lies between $0$ and $R$, so the discarded part costs $o(1)$.

For a retained $P$ marking $x$ and any integer $r\in[R/2,2R]$, these collision probabilities agree exactly with those at $\alpha_P$. Otherwise a nonzero relation at $x$ of height at most $2R$ would give a nonzero resultant divisible by $p$ but of magnitude at most $(2nR)^d e^{(n-1)H}<p$. In the following uniform estimates abbreviate this common probability to $q(r)$. With $\Lambda=\Lambda_n$ as in (9) and its dual taken in its span, put
~~~math
       Z(s)=\sum_{y\in\Lambda^*} e^{-\pi^2s^2\|y\|_2^2}.
~~~
The binomial estimate and Poisson summation give
~~~math
          q(r)^2=\frac{(\pi r)^{-d}}{(\det\Lambda)^2}
                       Z(\sqrt r)^2(1+O(n/R)).                           \tag{26}
~~~
The same binomial estimate applies to nonsquares $r$ since its proof uses only $n/r=o(1)$. The function $Z$ is decreasing. To bound its change in the other direction we control the dimension occupied by its short vectors.

Take $s_0=C_0\sqrt{\ln n}$ with $C_0$ sufficiently large. The triangular Gaussian estimate in (3), before dividing by the Gaussian normalizer and with width $s_0/\sqrt2$, gives
~~~math
 Z(s_0)=\frac{\det\Lambda}{(\sqrt\pi s_0)^{n-d}}
            \sum_{v\in\Lambda}e^{-\|v\|_2^2/s_0^2}
     \le (1+o(1))\det\Lambda\, e^{-(n-d)H}
     \le (C\sqrt n)^d .
~~~
The first inequality uses one-dimensional Poisson summation with $H<0.4$ so the accumulated error is $o(1)$. The last uses the same covolume bound as (16).

Let $E$ be the span of dual vectors of length at most $\sqrt{n/R}=n^{-3/2}$ and put $b=\dim E$. Any $b$ independent such vectors generate a lattice of covolume at most $n^{-3b/2}$ in $E$. Keeping the zero term after Poisson summation on this lattice yields
~~~math
            (n^{3/2}/(\sqrt\pi s_0))^b\le Z(s_0)
                   \le (C\sqrt n)^d,\qquad b\le(1/3+o(1))d .
~~~
For $r\ge R/2$ the mass outside $E$ at $\sqrt r$ is at most $Z(s_0)e^{-\pi^2(r-s_0^2)n/R}=O(e^{-c n})$ since $d\ln n=o(n)$. On $`\Lambda^*\cap E`$, Poisson summation shows that the Gaussian mass times $s^b$ is increasing in $s$. Consequently, for $R/2\le r_1\le r_2\le2R$,
~~~math
       1\le\frac{Z(\sqrt{r_1})}{Z(\sqrt{r_2})}
             \le (r_2/r_1)^{b/2}+O(e^{-c n}).                            \tag{27}
~~~

For $\Delta_r=n^3$ put $U(r)=-\ln q(r)^2$. By log-convexity $U$ is concave, so
~~~math
   n\big(U(R+\Delta_r)-U(R)\big)
         \le R\big(U(R+1)-U(R)\big)
         \le n\big(U(R)-U(R-\Delta_r)\big).
~~~
By (26) and (27) the left side is at least $nd\ln(1+1/n)-O(n^2/R)$ and the right side is at most $n(d+b)\ln(1/(1-1/n))+O(n^2/R)$. Since $d\le n$, replacing the one-step log difference $u$ by $1-e^{-u}$ has relative cost $o(1)$. Averaging proves (25) and hence (23).

There is also a sharp distinction for bounded losses. For any fixed $P$ the dual mass in (26) equals $1+O_P(e^{-c_P R})$ throughout the indicated range, as in (9). Thus the individual scaled loss at a root of $P$ tends to $d$. If the infimum is attained, (7) makes the contribution from all sufficiently high degrees negligible even after multiplication by $R$ by taking $`3L>m_*+4`$. The fixed-polynomial asymptotics in (10) therefore give
~~~math
          \lim_{n\to\infty} L_n =
       \frac{1}{K}\sum_{P:\ H(P)=h,\ 4\deg P+s(P)=m_*}
                                 k_P^2\deg P .                           \tag{28}
~~~
Otherwise $m_n\to\infty$ by escape from every bounded degree range, and (25) gives $L_n\to\infty$.

In particular $\liminf_{n\to\infty}L_n\le12$ is equivalent to $h=\ln\tau$. If the benchmark is minimal, $`m_*\le48`$ and every degree in (28) is at most 12. Conversely a liminf at most 12 forces attainment with at least one such degree, so the bounded-degree comparison applies. Equivalently the single inequality
~~~math
                A_n[n^4+1]\ \ge
                       \ \left(1-\frac{13}{n^4}\right)A_n[n^4]
~~~
at **infinitely many** $n$ suffices, since a smaller measure would have every attaining degree at least 20. If the benchmark is minimal this inequality holds eventually. The upper bounds needed for the gap in (24), and this sharper benchmark comparison, remain open.

## An exact boundary test for ordinary subset growth

There is a normalization which needs neither attainment nor an a priori value of the growth exponent. In terms of the finite experiment alone put
~~~math
 \begin{aligned}
   b_j&=\frac{j n^4}{\ln(1+1/A_n[n^4])}
                  \left(1-\frac{A_n[n^4+1]}{A_n[n^4]}\right),
                         \qquad n=2^j,
   \\ \mathcal T(z)&=\sum_{j\ge2} b_j z^j .
 \end{aligned}                                                            \tag{29}
~~~
All coefficients are nonnegative. Unconditionally, for $0\le t<1$,
~~~math
    \mathcal T(t)\ll 1+\ln\frac1{1-t}.
~~~
**Boundedness** as $t\uparrow1$ is equivalent to a uniform exponential lower bound for the number of distinct ordinary subset sums at every eligible multiplier of every sufficiently large prime. This is an equivalence for the positive gap, including the possibility of a positive infimum that is never attained.

Indeed $A_n\to0$ by (8), so $b_j\sim j L_{2^j}/(2^j g_j)$. By (23), for $a=\ln2$,
~~~math
  (3a/4-o(1))b_j
    \le\frac{g_j-g_{j+1}}{g_j}
    \le\ln\frac{g_j}{g_{j+1}}
    \le\frac{g_j-g_{j+1}}{g_{j+1}}
    \le (7a+o(1))b_{j+1}.                                                \tag{30}
~~~
We used $g_j\ge g_{j+1}>0$ at large indices. The middle term telescopes. Thus for sufficiently large fixed $j_0$ and $J>j_0$,
~~~math
  \frac{1}{8a}\ln\frac{g_{j_0}}{g_J}
       \le \sum_{j=j_0}^J b_j
       \le \frac{2}{a}\ln\frac{g_{j_0}}{g_{J+1}} .                       \tag{31}
~~~
Since $g_j\to2h$, convergence is equivalent to $h>0$. This proves the assertion by positivity and the ordinary subset comparison after (2). The lower estimate (20) holds regardless of $h$ by the same proof, so (31) is $O(\ln J)$ unconditionally. Summation by parts against $t^j$ gives the claimed radial bound. Explicitly the sum of the partial sums against $(1-t)t^J$ is at most a constant times $1+\ln(1/(1-t))$ by concavity of the logarithm.

The remaining question for (29) is whether the partial sums are bounded. The logarithmic upper bound permits unbounded growth. Neither positivity nor Abel summation alone rules it out.
