# An exact rounding law and the Abel means of power counts

## One calibrating prime for the entire interval

At an $N$-bit prime $p$ take a multiplier $x$ of order at least $N$ minimizing the entropy of the ordinary binary sum over all eligible pairs of that bit length. Only the choice of the input uses entropy. For $t\ge1$ let

~~~math
    S_t=\frac1N\ln\#\left\{\sum_{j=0}^{N-1}\epsilon_j x^{tj}\bmod p:
                                      \epsilon_j\in\{0,1\}\right\}.
~~~

Set $`s=S_1`$. Take the least prime $r\ge s^{-1/3}$ and put

~~~math
       T=\left\lfloor(1-s^{1/4})\frac{\ln 2}{s}\right\rfloor,
       \qquad h=S_r/r,\qquad
       b(t)=\left\lfloor\frac{t h}{S_t}+\frac1{10}\right\rfloor .
~~~

**Theorem.** Suppose uniform exponential growth fails. Use all lengths $`2^k\le N<2^{k+1}`$ outside the [exceptional dyadic indices of finite harmonic sum](a-common-divisor-at-nearly-the-full-joint-depth.md#exact-hasse-readings-for-entropy-minimizers). At every sufficiently large such length and every minimizing input, $s\to0$ uniformly and

~~~math
      \boxed{\displaystyle
          b(t)=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)],\qquad
          b(t)\mid t,\qquad b(t)^2\le t
                       \qquad (1\le t\le T).}                         \tag{1}
~~~

Here $\alpha$ is a root of the minimizing polynomial marked at $x$. In particular, the rounded values come from ordinary counts at one prime. They obey simultaneous divisibility tests. For every $b$ that divides some $b(t)$ the first such $t$ is $`w_b`$, and throughout the interval

~~~math
     b\mid b(t)\quad\Longleftrightarrow\quad w_b\mid t,\qquad
              w_b\ge b^2,\qquad w_b\mid w_c\ \text{if }b\mid c.
                                                                         \tag{2}
~~~

Thus a single violating exponent or a single failed divisibility test at a minimizer in each of a collection of dyadic bands with divergent reciprocal sum would suffice for uniform exponential growth. We have no proof that such violations occur.

To prove (1), use [the algebraic comparison and conductor law (4)–(9)](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#what-minimality-says-about-the-algebraic-unit). Write $u$ for the minimizing entropy per site, $\ell=\ln(1/u)$, $H$ for the log measure of $\alpha$ and $`e_t`$ for the field index in (1). In particular $u\to0$, $H\sim u$, $`e_t\mid t`$ and $`e_t\le\sqrt t`$. We have $s\ge u$, so the interval through $T$ is contained in the one used there. With $`z_t=tH/e_t`$,

~~~math
      \frac{1-e^{-2z_t}}2\le S_t\le z_t+C u^{4/3}\ell/e_t,
                    \qquad tH\le\ln 2.                              \tag{3}
~~~

Indeed the lower bound uses just the quadratic term of the prediction estimate for Shannon entropy, and the upper bound is the embedding packing estimate for support. Thus $s\sim u$. We have $r\asymp u^{-1/3}$ by Bertrand's postulate and $`e_r=1`$ by the two integer conditions. Applying (3) at $r$ gives

~~~math
                 h/H=1+O(u^{2/3}\ell).
~~~

The error from this calibration times $`\max_{t\le T}e_t`$ is $O(u^{1/6}\ell)=o(1)$. The upper bound in (3) gives

~~~math
          t h/S_t\ge e_t-O(u^{1/6}\ell+u^{1/3}\ell e_t/t)
                      \ge e_t-o(1).
~~~

For the other direction use $2z/(1-e^{-2z})=z+z\coth z\le 1+z+z^2/3$ for $z>0$. In fact the derivative of $(1+z^2/3)\sinh z-z\cosh z$ is $z(z\cosh z-\sinh z)/3\ge0$. This gives the uniform margin

~~~math
          t h/S_t\le e_t+\ln 2+(\ln 2)^2/3+o(1)
                     < e_t+0.86 .                                    \tag{4}
~~~

Adding $1/10$ and taking the floor proves (1). Equation (2) follows from the conductor law. The floors defining $b(t)$ can even be evaluated by integer comparisons, by clearing the positive denominators in the log ratios and exponentiating.

## A Lambert series from the ordinary counts

Write $`a_t=t/b(t)`$ and form the finite polynomial

~~~math
                   F_N(z)=\sum_{t=1}^T z^{a_t}.
~~~

For the proof extend $`b(t)=e_t`$ to all positive integers using the algebraic unit. Let $e$ be the largest field index. The [cyclic subgroup description](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#a-cyclic-group-and-the-orders-of-the-conjugate-ratios) gives a conductor $`w_j`$ for every divisor $j\mid e$, including $`w_1=1`$. With $\mu$ the Möbius function put

~~~math
       \mathcal L_N(z)=
         \sum_{j\mid e}\ \sum_{b\mid j}\mu(j/b)
                \frac{z^{w_j/b}}{1-z^{w_j/b}}
                  =\sum_{t\ge1} z^{t/e_t}\qquad (|z|<1).             \tag{5}
~~~

Indeed invert $`j\mid e_t`$ to select $`e_t=b`$, then use (2). Since $`t/e_t\ge\sqrt t`$, every coefficient through degree $\lfloor\sqrt T\rfloor$ agrees exactly with $`F_N`$. At any degree $m$ there are at most $m$ contributions since $t=bm$ requires $b\le m$. Thus the omitted tail tends to zero uniformly on compact subsets of the disk.

We will use the following uniform bound, where $`\sigma_1(j)`$ is the sum of divisors,

~~~math
     \sum_{j\mid e}\frac{\sigma_1(j)}{w_j}\ll1,\qquad
     \sup\sum_{j\mid e,\,j>J}\frac{\sigma_1(j)}{w_j}=o_{J\to\infty}(1).
                                                                         \tag{6}
~~~

Here the supremum is over all the groups in the conductor law. To verify it, use the [prime assignment and sieve (10)–(12)](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#the-cost-of-large-degree-losses). There the prime powers of $e$, apart from a possible unassigned factor two, are partitioned into coprime products $`m_i`$, each assigned a distinct auxiliary prime $`r_i\equiv1\bmod m_i`$. One has $`j\mid w_j`$ and every $`r_i`$ with $`\gcd(j,m_i)>1`$ divides $`w_j`$ and is coprime to $e$. Hence the sum in (6) is at most

~~~math
              3\prod_i(1+A_i),\qquad
        A_i=\frac1{r_i}\sum_{a\mid m_i,\,a>1}\frac{\sigma_1(a)}a.
~~~

For prime $`m_i`$ we have $`A_i\le2/r_i`$ and the cited prime-pair sieve gives uniform summability with vanishing tails. For composite $`m_i`$ we have $`A_i\le\tau(m_i)^2/m_i\ll m_i^{-3/4}`$ using the divisor bound $\tau(m)\ll m^{1/8}$, obtained as in the cited proof by separating the primes below $2^8$. The least primes $`p_i`$ of the $`m_i`$ are distinct. For $`m_i>B`$ use $`m_i^{-3/4}\le B^{-1/8}p_i^{-5/4}`$. This proves summability with uniform tails over the $`m_i`$. Finally $j>2 B!$ requires some active $`m_i>B`$, and the part of the product using any such index is at most the full product times $`\sum_{m_i>B} A_i`$. This proves (6).

In fact, for any fixed $`0<\eta<1`$,

~~~math
         \sum_{j\mid e}\frac{\sigma_1(j)}{w_j}(1+\ln j)^\eta
                                  \ll_\eta 1 .                         \tag{7}
~~~

The dyadic contribution to the prime-pair sieve on $[2^a,2^{a+1})$ is $O((1+\ln a)^3/a^2)$ before weighting, summable even after multiplication by $(1+a)^\eta$. On composite $`m_i`$ the log weight is absorbed by $`O(m_i^{1/8})`$. Thus $`\sum_i A_i(\ln m_i)^\eta\ll_\eta1`$. In the product above, bound $(1+\ln j)^\eta$ by a constant plus the sum of $`(\ln m_i)^\eta`$ over the active indices. Marking one such index gives (7).

## The sharp count and the Abel mean in progressions

For a modulus $q$ denote by $`U_{q,d}`$ the uniform probability on the subgroup of $\mathbb Z/q\mathbb Z$ generated by $d$. Write $`\delta_m`$ for mass one at $m\bmod q$. Define the measure

~~~math
         \nu_q=\sum_{j\mid e}\sum_{b\mid j}
                  \frac{\mu(j/b)b}{w_j} U_{q,w_j/b}.
~~~

At any real scale $Y$ with $`q<Y<T`$ put $R=\min(Y/q,T/Y)$. With the sum of absolute values over **all** residue classes as norm, we have

~~~math
 \boxed{\begin{aligned}
   \left\|\frac1Y\sum_{\substack{t\le T\\a_t\le Y}}\delta_{a_t}
                              -\nu_q\right\|_1
                 &\ll_\eta (1+\ln R)^{-\eta},
   \\ \left\|\frac1Y\sum_{t\le T}e^{-a_t/Y}\delta_{a_t}
                              -\nu_q\right\|_1
                 &\ll_\eta (1+\ln R)^{-\eta}.
 \end{aligned}}                                                       \tag{8}
~~~

This gives a common main term up to growing moduli $q=o(Y)$ when $Y=o(T)$. It is nonnegative since it is the limit of the sharp averages for the infinite sequence at each fixed group. Its mass is

~~~math
                C_\alpha=\sum_{j\mid e}\varphi(j)/w_j\in[1,C].
~~~

All main terms in (8) can also be computed to the indicated accuracy by omitting $`w_j>T`$, using just (2).

Indeed (5) replaces the sum at $(j,b)$ by the positive multiples of $`d=w_j/b`$ up to $T/b$, with sign $\mu(j/b)$. Temporarily remove the cutoff $T/b$. The discrepancy of the first $l$ multiples from $`l U_{q,d}`$ is at most $2q$ in the indicated norm by counting complete cycles. Thus the sharp average up to $Y$ differs from $`U_{q,d}/d`$ by $O(q/Y)$. The same holds with exponential weights, by writing $`e^{-m/Y}=\int_m^\infty e^{-v/Y}\,dv/Y`$ and averaging the sharp discrepancy before division by $Y$. Either error is also $O(1/d)$ by total mass. Restoring the cutoff costs at most $1/d$ in the sharp case, zero if $b\le T/Y$, and at most $2e^{-T/(2bY)}/d$ in the Abel case by summing the longer exponential of scale $2Y$.

Take $J=\lfloor R^{1/4}\rfloor$. For $j>J$ use (7) with the $O(1/d)$ bounds. For $j\le J$ the discrepancies cost $O(J^2q/Y)$, the sharp cutoff costs zero and the Abel cutoff costs $O(e^{-T/(2JY)})$ by (6). This proves (8). Omitting $`w_j>T`$ costs the same tail for $j>J$, and at most $O(J^3/T)$ for $j\le J$ by $`\sigma_1(j)\le j^2`$. Positivity at fixed group follows by the same full-progression argument with no cutoff. The total mass identity uses $`\sum_{b\mid j}\mu(j/b)b=\varphi(j)`$.

Thus the hard cutoff and the Abel weight can be interchanged with an explicit error here. The proof controls individual progressions, so it also covers the signed tests from any character of the residue group.

## Recovering conductors from coefficients

Write $`c_m=[z^m]\mathcal L_N(z)`$, and for every prime power $p^k\mid e$ set $`d_{p,k}=w_{p^k}/p^k`$. In this section $p$ denotes a prime divisor or a test prime, independently of the original prime cycle. We have the inverse formulas

~~~math
  \boxed{\begin{aligned}
   c_m&=\prod_{p\mid e}\left(1+\sum_{k=1}^{v_p(e)}
               \left({\bf1}_{d_{p,k}\mid m}-{\bf1}_{p d_{p,k}\mid m}\right)\right),
   \\ d_{p,k}&=\min\{m\ge1:c_m\ge(k+1)c_{pm}\}.
  \end{aligned}}                                                       \tag{9}
~~~

In the second line use infinity for a missing prime power and for an empty set. In particular **every positive degree occurs**. From the measured polynomial $`F_N`$ the inverse test is exact whenever $pm\le\sqrt T$. The divisibility data are therefore visible even if the labels of the measured exponents are discarded.

Here are details of the local arithmetic. Since the index group is cyclic, $`w_j`$ is the least common multiple of $`w_{p^k}`$ over $p^k$ exactly dividing $j$. Indeed the subgroup of order $j$ is generated by these subgroups. For $p\mid e$ we have

~~~math
               v_p(w_j)=v_p(j) \quad(j\mid e),                        \tag{10}
~~~

with one possible exception when $p=2$ and $2$ exactly divides $e$. In that case $`v_2(w_j)=0`$ for odd $j$ and $`v_2(w_j)=v_2(w_e)`$ for even $j$. To see (10), use [facts 2 and 3 of the subgroup proof](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#a-cyclic-group-and-the-orders-of-the-conjugate-ratios) for the whole group. Outside the exception, its action on the $p$-part of the roots of unity of order dividing $`w_e`$ is trivial and the projected cocycle is a homomorphism onto a cyclic group of order $`p^{v_p(e)}`$. Restricting to a subgroup of order $j$ gives image size $`p^{v_p(j)}`$. In the exception the odd-order subgroup acts trivially on the two-part because its automorphism group has order a power of two. Its cocycle there is consequently trivial. The subgroup of order two then generates the full two-part of the cocycle values.

In particular $`d_{p,k}`$ divides $`d_{p,k+1}`$ when both are defined. No prime of $e$ divides $`d_{p,k}`$ except possibly $p=2$ in the exception. For $b\mid j$ the integer $`w_j/b`$ is the least common multiple of $`w_{p^k}/p^{v_p(b)}`$ over the exact powers $p^k$ in $j$, by checking prime valuations. A multiple of this least common multiple must satisfy every local condition. Thus the coefficient in (5) factors, and at each $p^k$ only $`v_p(b)=k,k-1`$ have nonzero Möbius weights. This proves the product in (9).

For a regular $p\mid e$, multiplying $m$ by $p$ preserves all other factors and makes the $p$-factor one. That factor at $m$ is at least $k+1$ exactly when $p\nmid m$ and $`d_{p,k}\mid m`$. In the exceptional case the two-factor at $m$ is two exactly when $`d_{2,1}\mid m`$ and $`2d_{2,1}\nmid m`$, and then it becomes one at $2m$. For a prime $p\nmid e$, multiplying by $p$ cannot decrease any factor, since the extra condition excluding a multiple in each difference only tests the valuation at the corresponding prime of $e$. These observations prove the inverse test.

## The poles of the model and limits of the measured polynomials

Put $`M=\mathop{\mathrm{rad}}(e) w_e/e`$ with $M=1$ at $e=1$. The rational function (5) has a simple pole at **every** $`M`$th root of unity and no other poles. Consequently the coefficient sequence has least period $M$.

Indeed every denominator exponent $`w_j/b`$ in (5) with nonzero weight divides $M$ by (10) and the least common multiple description. For a root $\zeta$ of exact order $l\mid M$ the radial coefficient is

~~~math
       \lim_{r\uparrow1}(1-r)\mathcal L_N(r\zeta)
           =\sum_{j\mid e}\frac1{w_j}
                    \sum_{\substack{b\mid j\\ l\mid w_j/b}}\mu(j/b)b.
                                                                         \tag{11}
~~~

The part of $l$ coprime to $e$ must divide $`w_j`$. If it does, the inner sum factors. For an ordinary prime $p\mid e$ with $`k=v_p(j)`$, the contribution is $\varphi(p^k)$ if $p\nmid l$. If $p\mid l$ it is zero for $k=0$ and $-p^{k-1}$ otherwise, because $`v_p(l)=1`$ and only the choice $`v_p(b)=k-1`$ survives. For the exceptional prime two, put $`a=v_2(w_e)`$. If $l$ is odd the contribution is one. If $l$ is even we need $2\mid j$ and the contribution is $+1$ when $`v_2(l)<a`$, $-1$ when $`v_2(l)=a`$. All nonzero terms have the same sign, and $j=e$ contributes. This proves the pole assertion. The coefficient period divides $M$ by the progression formula, and a primitive $`M`$th root pole forces the reverse divisibility.

Finally consider any locally uniform subsequential limit of the measured polynomials in the open disk under the hypotheses of (1). Such subsequences exist by the bound $`c_m\le m`$. After passing further, each $`w_j`$ is eventually fixed or tends to infinity, counting a missing conductor as infinite. The finite limiting conductors form a set of indices closed under divisors and least common multiples, by (2) and cyclicity. Formula (5) with just these fixed conductors gives the limit, since $`w_j/b\ge j`$ and the coefficients stabilize at each fixed degree. Bound (7) passes to the limit on finite subsums. It justifies radial limits term by term in (11), since $(1-r)r^d/(1-r^d)\le1/d$.

If there are finitely many fixed conductors, their indices are the divisors of one integer, and the limit is rational. Otherwise infinitely many distinct primes have fixed conductors. In fact for $p^k\mid e$ with $p^k>2$ the [faithful prime assignment](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#the-cost-of-large-degree-losses) forces a prime $r\equiv1\bmod p^k$ dividing $`w_p`$, by using the full Sylow power containing $p^k$. Thus the power of any one prime with fixed $`w_p`$ is bounded. At each of the infinitely many fixed odd primes $p$, (11) is strictly negative at every primitive $`p`$th root. All terms with $p\mid j$ are negative, including $j=p$, and all others vanish by (10). These singularities are dense, so the unit circle is a natural boundary.

This dichotomy concerns limits of the **power-count** polynomials. In particular the simple geometric series $z/(1-z)$ is permitted. These statements give no lower bound independent of $N$ on the original rate $s$.

## A finite Fourier test using all the powers

For an odd prime $q$ there is a one-sided inequality with no remainder. Let $`D_q`$ count the $`a_t`$ divisible by $q$ for $1\le t\le T$. Then

~~~math
      \boxed{\displaystyle
         \lfloor T/q\rfloor-D_q=
            \sum_{k\ge1,\,q^k\mid e}
                 \left(\left\lfloor\frac T{w_{q^k}}\right\rfloor
                      -\left\lfloor\frac T{q w_{q^k}}\right\rfloor\right).}    \tag{12}
~~~

Indeed a multiple $t$ of $q$ is lost precisely when $q^k\mid b(t)$ for $`k=v_q(t)`$. By (10) these are exactly the multiples of $`w_{q^k}`$ whose quotient by $`w_{q^k}`$ is prime to $q$. Thus $`D_q<\lfloor T/q\rfloor`$ holds exactly when $q\mid e$ and $`w_q\le T`$. The mean of $`F_N(\zeta)`$ over the primitive $`q`$th roots is $`(qD_q-T)/(q-1)\le0`$.

For each such root separately,

~~~math
       \frac{F_N(\zeta)}T
           =-\sum_{k\ge1,\,q^k\mid e}\frac1{w_{q^k}}
                       +O\left(\frac{q\ln(2T)}{\sqrt T}\right).       \tag{13}
~~~

In the expansion (5) cut off the multiples at $T/b$ as before. The geometric sum at $(j,b)$ divided by $T$ equals $`\mathbf1_{q\mid w_j/b}/w_j+O(q/T)`$, and the error is also $`O(1/w_j)`$ by counting. Use the first bound for $j\le\sqrt T$, the second for larger $j$, and sum by $`\sum_{j\le X}\tau(j)\le X(1+\ln X)`$ and $`w_j\ge j^2`$. When $q\nmid e$ the condition $`q\mid w_j/b`$ is independent of $b$, and the Möbius sum is zero, including the empty contribution from $j=1$. When $q\mid e$, (10) forces $q\mid j/b$ and summation over the other primes cancels unless $j$ is a power of $q$. Each positive power contributes $`-1/w_j`$. This proves (13). The weights differ from (11) because the cutoff here is on the original label $t$.

## Exact inversion from the finite histogram

In fact **the unlabeled coefficients of $`F_N`$ determine the entire ordered list $b(1),\ldots,b(T)$**. The same holds if the measurements are restricted to any known subset $I\subseteq[1,T]$ and only the histogram of those outputs is provided.

Let $`f_m`$ count occurrences of $m$ in the restricted histogram. The active primes form the set

~~~math
          A=\left\{q\text{ prime}:
             \sum_{t\in I}v_q(t)-\sum_m f_m v_q(m)>0\right\},
~~~

since the difference is $`\sum_{t\in I}v_q(b(t))`$. Removing all prime factors in $A$ from $m$ leaves its part $m^\circ$ coprime to $A$. Thus $`t^\circ=a_t^\circ`$. Group both inputs and outputs by this common part $n$.

**In each group, sort separately at each active prime.** Sort the inputs by $`v_q(t)`$ and assign the sorted list of output valuations $`v_q(m)`$ in the same order. These assigned valuations together with $n$ recover $`a_t`$ and hence $b(t)$.

To prove the sorting rule, fix $n$ and $q\in A$. If $`v_q(w_q)=1`$, the numbers $`d_{q,k}`$ are coprime to all active primes by (10). For $t^\circ=n$ the conductor law and nesting of $`d_{q,k}`$ give

~~~math
   v_q(a_t)=\max(0,v_q(t)-K_q(n)),\qquad
   K_q(n)=\max(\{0\}\cup\{k:q^k\mid e,\ d_{q,k}\mid n\}).
                                                                         \tag{14}
~~~

The remaining case is an active two with $`v_2(w_2)>1`$. Then $2$ exactly divides $e$ by (10). Write $`w_2=2^a d`$ with $d$ odd. Again $d$ is coprime to all active primes. Within this group the output valuation equals $`v_2(t)`$ if $d\nmid n$ and $`v_2(t)-\mathbf1_{v_2(t)\ge a}`$ otherwise. In all cases the output valuation is a nondecreasing function of the input valuation alone at this prime, so ties are harmless and the sorting rule is exact.
