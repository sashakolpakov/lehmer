# All strides at the first binary crossing

At the first width where a binary sumset becomes small, can one separate a chosen residue class of a signed zero sum? We prove that if uniform growth fails, there are arbitrarily long intervals of thresholds where **every stride** admits many such sums, at **every** first crossing. At short prime strides only two classes are needed, and the logarithm of the number of distinct answers is asymptotically maximal. The width used for the signed relation is the original crossing width. A [simultaneous version](#one-answer-common-to-many-strides) supplies the same value on two prescribed classes with opposite signs, across a growing list of strides.

## Statement in prime cycles

For an integer $k\ge68$ define $v_k$ as follows. At width $m$ take any prime $p$ of bit length $m^2$ and any $x\in\mathbb F_p^\times$ of order at least $m^2$. Write

~~~math
  A_m(x)=\left\{\sum_{j=0}^{m-1}a_jx^j:a_j\in\{0,1\}\right\},
  \qquad S_m(x)=\ln |A_m(x)|,\qquad u_k=(\ln2)/k.
~~~

Take the first $m$ for which some such pair gives $S_m(x)<m u_k$, using infinity if none exists. Equivalently the integer test is $|A_m(x)|^k<2^m$. The enlarged prime size ensures that short comparisons lift exactly. The [width with the binomial condition](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#the-width-that-fixes-the-scale) is denoted by $w_k$.

**Theorem.** If the infimum of positive log Mahler measures is zero, there exist arbitrarily large integers $K$ such that the following holds simultaneously for every integer

~~~math
                       K-K^{2/3}\le k\le K .
~~~

We have $v_k=w_k<\infty$. Write $w=v_k$ and take **any** pair $p,x$ crossing at $w$. Put $S=S_w(x)$, so $(w-1)u_k\le S<wu_k$. For $2\le q\le w$ set

~~~math
 T_q=\left\{\sum_{\substack{0\le j\lt w\\ q\mid j}}b_j x^j:
      b_j\in\{-1,0,1\},\quad \sum_{j=0}^{w-1} b_jx^j=0\right\}.
~~~

For each stride there is a positive integer $e_q$ with

~~~math
 e_q\mid q,\qquad e_q\mid 2\varphi(\mathop{\rm rad}(q/e_q)),\qquad
 e_q\le\sqrt{2q}.
~~~

Here $\varphi$ is the totient, and $\mathop{\rm rad}$ takes the product of distinct prime factors. The factor two can be removed if $4\nmid q$. In particular $e_q=1$ at **all primes and all odd prime powers**. With absolute constants,

~~~math
 \boxed{\displaystyle
         \ln |T_q|\asymp \min\{S/e_q,w/q\}
                     \quad\text{for every }2\le q\le w .}              \tag{1}
~~~

More precisely,

~~~math
 \boxed{\displaystyle
          \ln |T_q|=(1+o(1))S/e_q
                       \quad\text{when }q/e_q\le k/68 .}               \tag{2}
~~~

When $e_q=1$ the lower bound in (2) still holds if the word is supported on just the classes zero and one modulo $q$ and both class sums must be nonzero. The error is uniform as $K$ tends to infinity. In particular every prime stride through $k/68$ admits $\exp((1-o(1))S)$ distinct nonzero answers on two classes.

A restriction on these first crossings would therefore suffice for a positive gap. For example, it suffices to show that at **each** large $k$ with a finite crossing there is **one** crossing pair and **one** prime $q$ between $3$ and $k/68$ at which the two-class count is at most $\exp((1-\epsilon)S)$ for a fixed $\epsilon>0$. This remains open. The argument for (1)–(2) does not imply that nonzero answers must exist at arbitrary inputs of the [one-class problem](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#finite-group-question).

## The unrestricted width and its realization

Use the same counts $A_m,S_m$ at a nontorsion algebraic unit. For all sufficiently large $k$, the minimum $v_k$ equals the first width for which some such unit satisfies $S_m<m u_k$, **without** any binomial condition. We give the details of both directions. Any crossing has $m>k$ since there are at least two binary sums.

A finite crossing gives a signed relation, hence, after removing a power of the variable, a monic integer polynomial of degree below $m$ with unit constant term vanishing at $x$ modulo $p$. Choose an irreducible factor vanishing there, and a complex root $\beta$ of the factor. It is a unit of degree $d<m$. A cyclotomic factor of order $r$ would give $r\ge m^2$ but $\varphi(r)<m$. This is impossible for large $m$, since $\varphi(r)\ge r/(1+\log_2 r)$ by ordering its prime factors.

Write $H(\gamma)=\ln M(\gamma)$ for the log Mahler measure. Jensen and Parseval give $H(\beta)\le(\ln m)/2$ using the signed relation. For every polynomial $P$ of degree below $m$ with integer coefficients of magnitude at most two and $P(\beta)\ne0$ we have

~~~math
   \ln |N_{\mathbb Q(\beta)/\mathbb Q} P(\beta)|
                   \le d\ln(2m)+m H(\beta)<\ln p.
~~~

Thus $P(x)=0$ holds exactly when $P(\beta)=0$. This also preserves distinct values among all signed class sums under consideration.

In the other direction a native crossing at $\beta$ gives $d<m$ by a collision and $0<H(\beta)\le S_m(\beta)/m<u_k$ by the [Gaussian and binary estimates](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff). Take prime bit length $n=m^2$. The [uniform mean root estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies to the minimal polynomial, since $d\ln n=o(n)$ and $H(\beta)<0.4$. This gives a root modulo some such prime, of order at least $n$. Indeed the norm of $\beta^i-1$ has log magnitude at most $d\ln2+iH(\beta)<\ln p$ for $1\le i<n$. The previous norm comparison again preserves all the required equalities.

Under failure of a gap the first widths are finite. For any nontorsion unit $\gamma$ of degree $d$ and every $m\ge1$, embedding boxes give

~~~math
                      S_m(\gamma)\le m H(\gamma)+d\ln(Cm).            \tag{3}
~~~

In each embedding the modulus of a sum is at most $m\max(1,|\sigma\gamma|)^m$. Separate the values in real and complex coordinates by boxes of side $1/3$, using the nonzero integer norm of every nonzero difference. Thus taking a unit with $H(\gamma)<u_k$ eventually gives a crossing.

## Selecting entire intervals of thresholds

For arbitrarily large $K$ and some absolute $B>0$ we have

~~~math
   \boxed{\displaystyle
       H(\gamma)\ge(1-B K^{-1/3})u_K
           \quad\text{for every nontorsion unit of degree }\le v_K .} \tag{4}
~~~

This is a comparison against **all degrees up to the width**, regardless of the degree of an actual crossing. By the [degree bound for log measure](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) a crossing requires

~~~math
                       \ln v_k\ge c_0 k^{1/3}\ln k                    \tag{5}
~~~

for all large $k$, with $c_0>0$ absolute. Indeed $H(\beta)<u_k$ and $H(\beta)\gg(\ln\ln d/\ln d)^3$ for growing degree $d<v_k$. Bounded degree is excluded by coefficient finiteness.

Suppose (4) fails at all large $k$ in place of $K$, with $B$ a large fixed constant. Set

~~~math
      k'=k+\lfloor (B/2)k^{2/3}\rfloor,\qquad L_k=\ln v_k .
~~~

The cheaper unit has degree at most $v_k$ and log measure below $u_{k'}$ by at least $(B/2)k^{-1/3}u_k$, since $1/(1+a)\ge1-a$ for $a\ge0$. In (3) take $m=\lceil v_k k^2 L_k\rceil$. For large $k$, $L_k\ge\ln k$ and $\ln(Cm)\le 5L_k$. Thus the error per site is at most $5/k^2$, giving

~~~math
               L_{k'}\le L_k+3\ln k+\ln L_k .                        \tag{6}
~~~

Here is an explicit comparison to iterate (6) even if the starting width is very large. Set $b=c_0/2$ and $F(k)=b k^{1/3}\ln k$. Then $F(k')-F(k)\ge bB(\ln k)/10$ eventually, by the mean value theorem. Choose $B$ so large that this exceeds $8\ln k$. Dividing (6) by $F(k')$ and writing $R_k=L_k/F(k)\ge2$, we have $\ln L_k\le \ln k+\ln R_k$ eventually. Hence

~~~math
    R_{k'}\le R_k-
       \frac{8 R_k\ln k-4\ln k-\ln R_k}{F(k')}
         \le R_k(1-c_1 k^{-1/3})
~~~

for an absolute $c_1>0$. On iterating, $k^{1/3}$ increases by a bounded amount at each step, so the sum of $k^{-1/3}$ diverges. This contradicts $R_k\ge2$, proving (4).

For $K-K^{2/3}\le k\le K$ we have $v_k\le v_K$, and $u_K/u_k=k/K$. Thus (4) gives, uniformly throughout the interval,

~~~math
        H(\gamma)\ge(1-O(k^{-1/3}))u_k
                       \qquad(\deg\gamma\le v_k).                     \tag{7}
~~~

Every unit here and below is assumed nontorsion when using (7).

## The possible degrees of powers at a first crossing

Fix $k$ in the selected interval and take any native witness $\beta$ at $w=v_k$. Write $L=\mathbb Q(\beta)$, $d=\deg\beta$ and $H=H(\beta)$. Then $H\sim u_k$. Every $X^m-\beta$ for $m\ge1$ is irreducible over $L$. Otherwise a proper monic factor of degree $0<a<m$ would have a root product $v\in L$ with $v^m=\beta^a$. Take integers $b,c$ with $ab+mc=g=\gcd(a,m)$. The unit $\gamma=v^b\beta^c$ satisfies $\gamma^m=\beta^g$ and has degree at most $d$. Hence $H(\gamma)\le(g/m)H\le H/2$, contrary to (7). In particular $v_k=w_k$.

The gcd of the positive exponents of the minimal polynomial of $\beta$ is one. Otherwise write that polynomial as $P(X^r)$ with $r>1$. Then $[L:\mathbb Q(\beta^r)]=r$ by degrees. Splitting the first $w$ powers into classes modulo $r$ gives

~~~math
                S_w(\beta)=\sum_{j=0}^{r-1} S_{\ell_j}(\beta^r),
          \qquad \ell_j=\#\{0\le i\lt w:i\equiv j\bmod r\}.
~~~

Indeed the first $r$ powers are linearly independent over $\mathbb Q(\beta^r)$. Some shorter positive width must cross the threshold, impossible by minimality of the unrestricted width.

For any $q\ge2$ put $e=e_q=[L:\mathbb Q(\beta^q)]$. The [divisor-list factorization (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) with exponent gcd one gives positive integers $a,f$ and a nontorsion unit $\gamma$ of degree $d/(ef)$ satisfying

~~~math
        a\mid e,\qquad a\mid q,\qquad
        a\mid 2\varphi(\mathop{\rm rad}(q/a)),\qquad
                         H(\gamma)=\frac{a}{ef}H .
~~~

The factor two in the divisibility is unnecessary when $4\nmid q$. Now (7) forces $a=e$ and $f=1$, since otherwise $H(\gamma)\le H/2$. This proves the asserted divisibilities. In particular $e\le 2q/e$, and $e=1$ at any odd prime power, as well as at two. Writing $r=q/e$ we always have $r\ge2$ since $e=q$ is a full substitution, ruled out above. Grouping embeddings yields

~~~math
                         H(\beta^q)=rH .                              \tag{8}
~~~

## Counting the possible sums in the marked class

Work at the lifted $\beta$ and put $A=A_w(\beta)$. For $0\le j<q$ put

~~~math
      \ell_j=\#\{0\le i\lt w:i\equiv j\bmod q\},\qquad
      U_j=A_{\ell_j}(\beta^q),\qquad S_j'=\ln|U_j|.
~~~

Readings from these classes sum to $A=\sum_j\beta^j U_j$. Since $S/w\to0$ the [digit enlargement bound (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) gives $\ln |A-A|\le(1+o(1))S$, using that $-A$ is a translate of $A$. The first $e$ powers of $\beta$ are independent over $\mathbb Q(\beta^q)$. Therefore

~~~math
           \prod_{j\lt e}|U_j-U_j|\le |A-A|.
~~~

Their lengths differ by at most one, and adding a site to a signed reading multiplies the count by at most three. Since $T_q\subseteq U_0-U_0$, it follows that

~~~math
        \ln |T_q|\le \min\{(1+o(1))S/e+\ln3,\ \lceil w/q\rceil\ln3\}.
                                                                         \tag{9}
~~~

We identify $T_q$ with the corresponding set at $\beta$ by the norm comparison. As $e\le\sqrt{2w}$, $S/e\gg\sqrt w/k\to\infty$ by (5). This proves the upper estimates.

For a first lower bound,

~~~math
                      (q-1)\ln|T_q|\ge\sum_{j\lt q} S_j'-S .           \tag{10}
~~~

Indeed fix a value of the total and reveal class readings successively. With the previous ones fixed, differences between possible readings in class $j$ belong to $T_q$ after taking off the common power $\beta^j$ from the two remaining words. Their difference is a signed zero sum and fits in $w$ sites after shifting. The last class is determined. Thus a fiber has size at most $|T_q|^{q-1}$ and there are $\exp(S)$ totals.

A second bound retains only the first $e+1$ classes,

~~~math
                      \ln|T_q|\ge\sum_{j=0}^e S_j'-S .               \tag{11}
~~~

For these classes some fiber has size at least $\exp(\sum_{j=0}^e S_j'-S)$ since its totals belong to $A$. Each first coordinate determines its remaining $e$ coordinates, by independence of $\beta,\ldots,\beta^e$ over $\mathbb Q(\beta^q)$. Subtract a fixed tuple of that fiber. These signed zero sums give distinct first coordinates. When $e=1$ each nonzero answer has both class sums nonzero.

### Short effective strides

For $r\le k/68$ we have $rH<(\ln2)/68<\tfrac12\ln(49/48)$. The [binary estimate (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and (8) above give $S_j'\ge\ell_j rH$. By (10),

~~~math
     \frac{e\ln|T_q|}{S}
         \ge \frac{e(rwH-S)}{(q-1)S}
         \ge 1-O(k^{-1/3})-\frac1r ,
~~~

using $wH/S\ge1-O(k^{-1/3})$ and $q=er$. This proves the matching lower asymptotic when $r\to\infty$. For bounded $r$ we have bounded $e,q$ and (11) gives

~~~math
               \ln |T_q|\ge (e+1)(w/q-1)rH-S=(1-o(1))S/e.
~~~

This proves the lower estimate uniformly, since any sequence would otherwise have a countersequence with $r$ bounded or tending to infinity. For $e=1$ the same argument from (11) works throughout $r\le k/68$, because $rH\le(\ln2)/68$ and $S\to\infty$. Deleting the zero answer has negligible effect on this log estimate.

### All larger effective strides

If $r> k/68$, (7) gives $H(\beta^q)>(\ln2)/136$ eventually. Hence $S_j'\ge ((\ln2)/136)\ell_j$ at every length. Indeed a lower rate would by the [same Gaussian and binary estimates](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) imply $H(\beta^q)\le S_j'/\ell_j$. By (10) we obtain $\ln|T_q|\gg w/q$ since $S<wu_k$. Together with (9), this proves (1).

Thus at the selected first widths there is a uniform supply of nonzero answers even if the stride is chosen after the multiplier. Both the selection of the threshold interval and the equality of the two notions of first width were needed to obtain this conclusion under the hypothesis of vanishing infimum.

## One answer common to many strides

For the same selected intervals and the same crossing pair, specify $h$ requests. Each request consists of a stride $2\le q\le k/68$ with $e_q=1$, and two distinct residues $i,j$ between zero and $q-1$. In particular one may use any prime or odd prime power in this range. The same stride may occur several times. Let $N$ count residues $t$ for which **every** request admits signed coefficients, chosen separately for that request, satisfying

~~~math
    \sum_{\substack{0\le a\lt w\\a\equiv i\bmod q}}b_a x^a=t,\qquad
    \sum_{\substack{0\le a\lt w\\a\equiv j\bmod q}}b_a x^a=-t,\qquad
              b_a=0\quad(a\not\equiv i,j\bmod q).
~~~

There is an absolute constant $C>0$ such that, for $h\ge1$,

~~~math
                  \ln N\ge (1-C h k^{-1/3})S .                        \tag{12}
~~~

Consequently any $o(k^{1/3})$ requests have $\exp((1-o(1))S)$ common **nonzero** answers. If all the first residues are zero these answers lie simultaneously in all the requested sets $T_q$, with just one other specified class used for each stride.

Indeed let $A=A_w(x)$ in the prime field. Each requested class $i$ supplies the binary set $V=x^i A_{\ell_i}(x^q)$, **including** the factor $x^i$. Its log count equals the native one. The short-stride bound gives

~~~math
      \ln|V|\ge (w/q-1)qH\ge (1-O(k^{-1/3}))S ,
~~~

by (5), (7) and $qH\le(\ln2)/68$. Also

~~~math
                         \ln|A-A|\le S+o(k^{-1/3}S).
~~~

For the last estimate use the [volume and codimension comparison (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $\beta$. Its polynomial $F$ vanishes at $\beta$, so $H_F=\ln M(F)\ge H$. Thus $X=S-wH_F\le S-wH=O(k^{-1/3}S)$ and $\deg F=o(X)$. The [digit enlargement estimate (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) gives the asserted bound, which transfers by reduction.

List the $2h$ binary sets, with repeats, as $V_1,\ldots,V_{2h}\subseteq A$. Map their product to the differences $v_i-v_1$ for $2\le i\le2h$. Some fiber has size at least

~~~math
                      \frac{\prod_i |V_i|}{|A-A|^{2h-1}} .
~~~

Subtract one fixed tuple of this fiber from all tuples in the fiber. Each resulting tuple has all entries equal to a single $t$, and distinct tuples give distinct $t$. Subtracting the binary words on the corresponding class represents $t$ by signed digits there. For each request negate the digits on its second class and join the two disjoint words to obtain the required zero sum. This proves (12). The upper estimate follows from $N\le |A-A|$, and removing zero does not affect the asserted asymptotic when $h=o(k^{1/3})$.
