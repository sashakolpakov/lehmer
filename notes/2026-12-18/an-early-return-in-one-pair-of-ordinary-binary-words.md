# An early return in one pair of ordinary binary words

The experiment here uses two independent fair binary words, each sampled once. It needs no polynomial search, no large digit weights and no repeated convolutions.

Let $j$ be a sufficiently large integer, $n=2^j$ and $u=\lfloor n/j^6\rfloor$. Choose a prime uniformly from $2^{n-1}<p<2^n$. Use either of these rules for a cut $v$ and a multiplier $x\in\mathbb F_p^\times$.

* Cut at $v=n/2$ and use orders greater than $n^2$.
* Cut at $v=\lfloor n/(2j)\rfloor$ and use **all** orders at least $n$.

For a fixed nonzero multiplier the sum of a word on an interval $I$ is $\sum_{i\in I}B_i x^i$ in $\mathbb F_p$. Call a match **nontrivial** when the sums agree but the two bit strings on the interval differ. Count a success for every eligible multiplier with nontrivial matches on both $[0,v)$ and $[v,n)$. Let $A_j$ be the expected number of successes. Let $B_j$ be the expected number with a further nontrivial match on $[0,u)$. Write
~~~math
               Q_j=B_j/A_j,\qquad c_j=\frac1n\ln\frac1{Q_j}.
~~~
Thus $Q_j$ is the probability of an early return when each successful multiplier receives the weight of its prime and pair of words. Equivalently, sample $x$ uniformly on $\mathbb F_p^\times$ after biasing the prime weight by $p-1$, and condition on success. A repeated initial string makes no contribution to the early return.

At a successful multiplier let $T(x)$ be the greatest width $t$ for which all $2^t$ binary sums of its first $t$ powers are distinct. Then $T(x)<v$. An unconditional estimate for the number of late first collisions is
~~~math
     \mathbb E\sum_{x\ \mathrm{successful}}\exp(T(x)/100)
                    \le C\exp(-n b(n)),                                  \tag{A}
~~~
where $b(n)$ is the optimal ordinary collision entropy rate among nontorsion units of degree at most $n$, defined below. In particular if there is no positive gap, the estimate still has an exponential penalty in $T(x)$.

**Sufficient bound.** If for some constant $C$ and every sufficiently large $j$ we have
~~~math
                  Q_j\ge\exp(-C n/j^4),                                  \tag{1}
~~~
then for some $\delta>0$, at every sufficiently large prime $p$ and every $x$ of order at least $m=\lceil\log_2p\rceil$, the first $m$ powers have at least $e^{\delta m}$ distinct ordinary subset sums. Either rule suffices. In (1) the allowed negative logarithm exceeds the test length $u$ by a factor of order $j^2$.

**Unconditional bounds and the remaining estimate.** In both experiments $A_j,B_j$ are positive eventually, $Q_j=e^{-o(n)}$ and
~~~math
                      \sum_{j\gg1}\frac{c_j}{\ln j}<\infty .              \tag{2}
~~~
For the gap it would suffice to prove the averaged estimate
~~~math
             \sum_{j_0\le j\le J}\frac{j^3c_j}{\ln j}
                         =o\big((\ln J)^4\big).                          \tag{3}
~~~
This allows exceptions to (1). We also obtain an exact test. Let
~~~math
            Z_J=\sum_{j_0\le j\le J}
                  \frac{1}{\ln j}\ln\left(\frac{\ln(1/B_j)}
                                                   {\ln(1/A_j)}\right).    \tag{4}
~~~
Here $j_0$ is any sufficiently large fixed index. Unconditionally $Z_J=O(\ln J)$. The partial sums are bounded if and only if the stated uniform exponential growth holds. We have not proved boundedness or (3).

## Overlap for collision probabilities

For a finitely supported random variable $U$ in an abelian group put $R_U(t)=\Pr(U-U'=t)$ and $q(U)=R_U(0)$, where the prime denotes an independent copy. Let $X,D,Y$ be mutually independent with $D$ a fair subset sum on $d$ weights. Write $K$ for the largest number of binary masks giving the same value of $D$. Then
~~~math
            q(X+D+Y)\ge\frac{(3/2)^d}{K}\,q(X+D)q(D+Y).                 \tag{5}
~~~
This is a collision analogue of the [overlap inequality for numbers of distinct sums](../../research/lehmer-mahler-measure/bounded-degree-at-the-critical-binary-growth-rate.md#counting-the-ways-to-split-two-binary-masks). In particular $K=1$ requires only that ordinary subset sums be distinct. Different signed sums can coincide.

For each signed pattern $`\epsilon\in\{-1,0,1\}^d`$ with $k$ nonzero digits giving a sum $t_\epsilon=t$, prescribe those $k$ bit differences in $D-D'$ and require all remaining sites together with $Y$ to give difference zero. Removing independent terms can only increase collision probability, so this event has probability at least $4^{-k}q(D+Y)$. For a fixed $t$ its multiplicity over all patterns is at most $K$. Indeed, for a given outcome write $\eta_i$ for the actual bit differences. Every compatible pattern selects a subset of the nonzero positions of $\eta$ whose signed weights sum to $t$. Complementing the selections on positions with $\eta_i=-1$ sends these subsets injectively to binary masks of a single value, namely $t$ plus the sum of the weights at the negative positions. Thus
~~~math
          K R_{D+Y}(t)\ge q(D+Y)
                   \sum_{\epsilon:\,t_\epsilon=t}4^{-|\mathrm{supp}(\epsilon)|}.
~~~
Multiply by $R_X(t)$ and sum over $t$. The weights $4^{-k}$ sum to $(3/2)^d$. After division by this total they describe independent digits of probabilities $1/6,2/3,1/6$ at $-1,0,1$. At any character with angle $\theta$ on a site the factor $2/3+\cos(\theta)/3$ is at least $(1+\cos(\theta))/2\ge0$, the factor for a difference of two fair bits. Multiply over the sites and integrate against the nonnegative Fourier transform of $R_X$. The normalized weighted average of $R_X(t_\epsilon)$ is therefore at least $q(X+D)$. Fourier inversion can be taken on the dual of the finitely generated subgroup of the supports. This proves (5).

For a nontorsion algebraic unit $\alpha$ with monic minimal polynomial $P$ of degree $d$, put $q_m(P)$ for the ordinary fair collision probability in its number field at width $m$. Let
~~~math
    e(P)=\lim_{m\to\infty}\frac{-\ln q_m(P)}m
        =\inf_{m\ge1}\frac{-\ln q_m(P)}m,\qquad H(P)=\ln M(P).
~~~
The limit follows by concatenating two independent collisions. Since any consecutive $d$ powers are linearly independent over $\mathbb Q$, (5) joins two words with $d$ common sites. For $m>d$ iteration gives
~~~math
     q_{d+r(m-d)}(P)\ge (3/2)^{(r-1)d}q_m(P)^r .
~~~
Taking $r$ to infinity gives the left inequality below, also valid for $m=d$ by independence,
~~~math
 (m-d)e(P)+d\ln(3/2)\le -\ln q_m(P)
             \le m e(P)+d\ln(2+4m),\qquad m\ge d.                      \tag{6}
~~~

For the upper bound use balanced cuts. At a split of length $2l$ the two differences $z,y$ obey $z+\alpha^l y=0$. The carry $y=-\alpha^{-l}z$ has modulus at most $l$ in every embedding, using the first block outside the circle and the second elsewhere. Distinct carries have maximum distance at least one by the nonzero integer norm of their difference. Packing in the product of real intervals and complex disks bounds their number by $(1+2l)^d$. The probability of each fixed difference of any word is bounded by its collision probability by Cauchy–Schwarz. Therefore $q_{2l}(P)\le (1+2l)^d q_l(P)^2$. Iteration gives
~~~math
   -\ln q_m(P)\le m e(P)+d\sum_{r\ge0}2^{-r-1}\ln(1+2^{r+1}m)
                 \le m e(P)+d\ln(2+4m).
~~~
This proves (6).

## Two rates with different degree cutoffs

Let $b(D)$ be the least $e(P)$ over nontorsion units of degree at most $D$, with $D\ge10$, and $`b_*=\lim_{D\to\infty} b(D)`$. To check this definition and the constants, put
~~~math
 D_s=\sum_{a\in\mathbb Z}\exp(-a^2/(2s^2)),\qquad
 \sigma=1/\sqrt2,\qquad I(H)=\ln(D_\sigma/D_{\sigma e^{-H}}).
~~~
For every such $P$,
~~~math
                I(H(P))\le e(P)\le H(P).                               \tag{7}
~~~
The [triangular Gaussian bound (3)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#separating-common-factors-from-accidental-prime-coincidences) applies to one pair by taking repetition count one in its proof. It gives $q_m(P)\le e^{-m I(H(P))}$ for $m\ge d$, proving the lower estimate. For the upper estimate, in each embedding at a root $z$ scale the first $m$ powers by $\max(1,|z|)^{-(m-1)}$. Distinct subset sums then have maximum distance at least $e^{-(m-1)H(P)/d}$ by the integer norm, and all scaled outputs have coordinate magnitudes at most $m$. Packing as above gives at most $(1+2m)^d e^{mH(P)}$ outputs. The reciprocal of this count is a lower bound on $q_m(P)$.

We have $I(0.4)>0.34$. Indeed $D_\sigma\ge\sqrt\pi$ by Poisson summation, and $D_{\sigma e^{-0.4}}\le 1+2/(e^{2.2}-1)<1.25$. The degree-ten benchmark gives $b(D)<0.163$, so it suffices to minimize among $H(P)<0.4$, a finite set in bounded degree by the coefficient bounds. By (7), $`b_*>0`$ is equivalent to a uniform positive log-measure gap. This in turn is equivalent to the stated all-prime exponential growth by the [ordinary subset comparison following (2)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md). For later use, since $I$ is increasing with strictly positive derivative at zero, [Dobrowolski's theorem](https://arxiv.org/pdf/1211.3110#page=2) gives
~~~math
                  b(D)\gg(\ln\ln D/\ln D)^3                             \tag{8}
~~~
for sufficiently large $D$, absorbing bounded degrees by their positive minimum.

Write $a_j=-\ln A_j/n$ and $D_j=\lfloor n/j^5\rfloor$, $E_j=\lfloor n/(16j^7)\rfloor$. We will show
~~~math
 \begin{aligned}
 b(n)-O(1/n)&\le a_j\le b(D_j)+O(j^{-4}),
 \\ b(u)-O(1/n)&\le a_j+c_j\le b(E_j)+O(j^{-6}).
 \end{aligned}                                                            \tag{9}
~~~
In particular both normalized negative logarithms converge to $`b_*`$. The crucial point is that $u$ is smaller than $D_j$ by a factor asymptotic to $j$.

### Upper bounds on the counts

Split the difference of the words at the specified cut points, starting the exponents at zero in each block. This gives independent signed polynomials of lengths $v,n-v$ for $A_j$ and $u,v-u,n-v$ for $B_j$. The first and last polynomials must be nonzero. In the three-block case the middle polynomial may be zero. Every block must vanish at the multiplier.

Mark a root of the first polynomial by a primitive irreducible factor $P\ne T$ vanishing there. It is a unit polynomial since the first polynomial is signed, after trimming any initial power of $T$. No marked factor is cyclotomic. Indeed for an order $r$ root of unity marking $x$, $\mathrm{ord}_p(x)$ divides $r$ and the degree is $\varphi(r)$. In the first experiment $\varphi(r)\ge\sqrt{r/2}>n/2$, using $r\le2\varphi(r)^2$ from the prime factorization. In the second $\varphi(r)\ge r/(1+\log_2 r)\ge n/(1+j)>v$, by ordering the distinct prime divisors and bounding the $`i`$th below by $i+1$. Both contradict $\deg P<v$.

If one of the other blocks $V$ is not divisible by $P$, joint vanishing requires the prime to divide a nonzero resultant of magnitude at most $n^{\deg P}M(P)^{n-1}$, where $M(P)\le\sqrt n$ by Parseval and Jensen on the first block. Per realization this costs at most $O(\ln n)$ primes in the dyad per factor and per other block. Summing over at most $n$ factors and at most $n$ roots per prime, the prime number theorem bounds the expected contribution by $`O(n^3\ln n\,2^{-n})`$.

For a common marked factor with $H(P)\ge0.4$, condition on the first block. The last block vanishes at a complex root of $P$ with probability at most $e^{-0.34(n-v)}$ by the Gaussian bound. The degrees of the marked factors sum to at most $v$, so these contributions are $O(n e^{-0.17n})$ in total.

For the remaining factors let $s$ be the length of the first block, and write $m_i$ for all block lengths. Each is at least $s$. For a given $P$ of degree $d<s$, independence gives a contribution bounded by
~~~math
          d\prod_i q_{m_i}(P)
           \le d\exp\left(-n b(s)-2d(\ln(3/2)-0.163)\right).             \tag{10}
~~~
Here (6) was applied to each block with $e(P)\ge b(s)$ and $b(s)<0.163$. By [Dubickas and Konyagin, Theorem (iii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) with $T=e^{0.4}$, at most $\exp((0.4+o(1))d)$ polynomials have to be summed at each degree. Since $2(\ln(3/2)-0.163)>0.48$, the sum is $O(e^{-nb(s)})$. In fact the part from degrees at least $L$ is $O(e^{-nb(s)-0.07 L})$, apart from the previous errors. This proves the lower bounds in (9) by $s=v$ or $s=u$ and $b(v)\ge b(n)$.

For (A) the preceding argument improves because (5) allows ordinary binary independence. Fix a common factor $P$ as in (10) for the two-block count. Let $t_P$ be the largest width up to $v$ with all binary sums at $\alpha$ distinct. Then $d\le t_P$, and $T(x)\le t_P$ for every marked success, since every collision at $\alpha$ also holds at $x$. In the proof of (6) we can use overlap $t_P$ in place of $d$ on the left, by (5) with $K=1$. This works even when $t_P=v$, by injectivity at the endpoint. Thus the weighted upper bound in (10) is
~~~math
      d\exp\left(-n b(v)-
          \big(2(\ln(3/2)-0.163)-0.01\big)t_P\right).
~~~
The coefficient of $t_P$ still exceeds $0.47$, so the degree sum converges as before. In the accidental and high-measure terms the extra weight costs at most $e^{0.005n}$, leaving an exponent of at least $0.165$ before polynomial factors. This proves (A).

### Lower bounds on the counts

Choose a polynomial achieving $b(D_j)$ for $A_j$, and one achieving $b(E_j)$ for $B_j$. In either case $H(P)<0.4$ and $d\ln n=o(n)$. The mean number of eligible roots over the prime dyad is at least $(C d)^{-d}$ by the [uniform prime bound (17)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment). For the first rule with its higher order threshold, primes admitting a root of order at most $n^2$ divide
~~~math
                  \prod_{r=1}^{n^2}|N(\alpha^r-1)|.
~~~
This nonzero integer has logarithm at most $\sum_{r\le n^2}(d\ln2+rH)=O(n^4)$, costing at most $O(n^3)$ primes. The loss in mean root count is still negligible compared to $(Cd)^{-d}$, so the same bound holds after increasing $C$.

At any reducing root it suffices to impose nontrivial native matches in every block. In the three-block case nontriviality of the first block alone already guarantees that of the whole prefix of length $v$. Each block of length $m$ has nontrivial match probability $q_m(P)-2^{-m}$. In the two-block case $d\ln(2+4m)=o(m)$. In the three-block case $d\le n/(16j^7)$ and $m\ge u$ give $d\ln(2+4m)/m\le(\ln2)/16+o(1)<0.05$. By (6) and $e(P)<0.163$, the nontrivial probability is at least
~~~math
                    \tfrac12 e^{-m e(P)}(2+4m)^{-d}.
~~~
Multiplying the independent probabilities and the mean root count costs $O(d\ln n)$ beyond $n e(P)$ in the negative logarithm. This proves (9).

## Summing the losses across widths

Let $r_k=b(2^k)$ and $\delta_k=r_k-r_{k+1}\ge0$. Put $l_j=\log_2 j$. From (9) and monotonicity, for a fixed sufficiently large $C$,
~~~math
 \begin{aligned}
 \sum_{i=\lceil j-6l_j\rceil}^{\lfloor j-5l_j\rfloor-1}\delta_i
           - C j^{-4}
        &\le c_j
        \\ &\le \sum_{i=\lfloor j-7l_j\rfloor-4}^{j-1}\delta_i+Cj^{-6}.
 \end{aligned}                                                            \tag{11}
~~~
Indeed $2^{\lceil j-6l_j\rceil}\ge u$, $2^{\lfloor j-5l_j\rfloor}\le D_j$ and $2^{\lfloor j-7l_j\rfloor-4}\le E_j$.

For fixed large $i$ the sum on the right involves $\delta_i$ for at most $O(\ln i)$ indices $j$, all with $j=i+O(\ln i)$. The sum on the left involves it for at least $c\ln i$ such indices, for some absolute $c>0$. For example every integer $j$ in
~~~math
                  i+5.25\log_2 i\le j\le i+5.75\log_2 i
~~~
works eventually. Thus (2) follows from the upper bound and $\sum_i\delta_i<\infty$. Also $c_j\to0$ by (9), proving the subexponential assertion.

Conversely (3) and the lower bound in (11) imply
~~~math
                 U(J)=\sum_{i=i_0}^J i^3\delta_i=o((\ln J)^4).
~~~
Indeed sum the lower bound with weights $j^3/\ln j$ through $2J$, which counts each $i\le J$ with weight at least a constant times $i^3$, apart from bounded initial terms. The error is $O(\ln\ln J)$. If $`b_*=0`$ then $r_k=\sum_{i\ge k}\delta_i$. By (8),
~~~math
  (\ln J)^4\ll
       \sum_{k=i_0}^J k^2 r_k
         \ll U(J)+J^3\sum_{i>J}\delta_i .
~~~
But the last term is bounded by $\sum_{b\ge0}2^{-3b}U(2^{b+1}J)=o((\ln J)^4)$, by geometric summation. This contradiction proves that (3) suffices. In (1) we have $c_j\le C/j^4$, which makes the sum in (3) just $O(\ln\ln J)$.

For the exact test (4), use the same comparison with $s_i=\ln(r_i/r_{i+1})\ge0$ in place of $\delta_i$. By (8) both main rates in each line of (9) are $\gg (\ln j/j)^3$. Taking logarithms changes the $O(j^{-4})$ error to $O(1/(j\ln^3 j))$, which is summable. Thus the summand before division by $\ln j$ in (4) lies between the two sums in (11) with $s_i$ in place of $\delta_i$, up to absolutely summable errors. The same coverage bounds give
~~~math
       c\ln(1/r_{\lfloor J/2\rfloor})-C
               \le Z_J\le C\ln(1/r_J)+C                                \tag{12}
~~~
for absolute $c,C>0$ and fixed sufficiently large starting indices, with the additive constants allowed to depend on those indices. This gives $Z_J=O(\ln J)$ unconditionally and proves the equivalence to $`b_*>0`$. By positivity the power series with the summands of (4) as coefficients is bounded at the positive boundary exactly in this case. Unconditionally it grows at most logarithmically there by summation by parts.

## What must happen at a successful multiplier

Let $P_j$ denote the conditional probability that $T(x)<u$, with the same success weights as for $Q_j$. Then
~~~math
                 4^{-u}P_j\le Q_j\le P_j .                               \tag{13}
~~~
The upper bound is immediate. At any eligible $x$ with $T(x)<u$, fix one pair of different length-$`u`$ words with equal sum. Prescribe this pair and impose equality on $[u,v)$. Its probability is $4^{-u}$ times the unrestricted match probability at width $v-u$. The latter is at least the unrestricted match probability at width $v$ by convolution. We have forced a nontrivial match of the whole first block. The independent suffix test is unchanged. Summing proves (13). Thus in (1) or (3) one can equivalently use the probability of **any** binary collision through $u$ at the successful multiplier. In fact substituting $P_j$ for $Q_j$ changes $c_j$ by at most $O(j^{-6})$.

The early return condition concerns **distinct** prefixes. Identical prefixes can be forced just by spending $u$ binary choices. That event would have a negative logarithm on a scale already permitted in (1) and would provide no nonzero polynomial of degree below $u$.

The overlap estimate gives a bound even on the conditional **mean** first collision length. Write $\mathbb E_{\rm suc}$ for expectation under the success weights. By Jensen, (A) and (9),
~~~math
   \frac{\mathbb E_{\rm suc} T}{100n}
       \le \frac1n\ln\mathbb E_{\rm suc} e^{T/100}
       \le a_j-b(n)+O(1/n)
       \le b(D_j)-b(n)+O(j^{-4}).
~~~
Summing the degree increments as in (11) gives the unconditional estimate
~~~math
                 \sum_{j\gg1}\frac{\mathbb E_{\rm suc} T}{2^j\ln j}<\infty .
~~~
It bounds the average length but still allows the conditional distribution to concentrate beyond the test prefix.

## How long the injective prefix would have to be

In fact the sufficient condition (1) can use a longer prefix. There exist absolute $c,c'>0$ such that **if the gap vanishes**, then in either experiment infinitely many $j$ satisfy
~~~math
      \Pr\left(T(x)\lt c\,\frac{n(\ln j)^3}{j^5}
                         \ \middle|\ \mathrm{success}\right)
                \le \exp\left(-c'\frac{n(\ln j)^3}{j^4}\right).          \tag{14}
~~~
For example, (1) suffices even with $u$ replaced by $\lfloor n(\ln j)^2/j^5\rfloor$. The assertion holds for the probability of any collision there as well as the observed prefix match.

To prove this, suppose $`b_*=0`$. The tail identity $r_i=\sum_{k\ge i}\delta_k$ and (8) give infinitely many $i$ with
~~~math
                   \delta_i\ge c_0(\ln i)^3/i^4
~~~
for some absolute $c_0>0$. Otherwise the tail of this comparison series, asymptotic to $c_0(\ln i)^3/(3i^3)$, contradicts (8) for sufficiently small $c_0$.

Take $j$ minimal with $`n=2^j\ge K\,2^i i^5/(\ln i)^3`$, where $K$ is a fixed large constant. Thus $j=i+O(\ln i)$. At this width test the prefix $w=2^i$ and write $P_j(w)$ for its probability of noninjectivity under the success weights. The upper count estimate in (10) applies to the three-block count with this $w$, since $2w\le v$. Use the lower count estimate for $A_j$ with $D=2^{i+1}$, since $D\ln n=o(v)$. By (13) with the new prefix this gives
~~~math
              \ln P_j(w)\le w\ln4 - n\delta_i + O(2^i\ln n).
~~~
The error constant is absolute. The negative term has magnitude at least $`c_0 K\,2^i i`$. Fixing $K$ sufficiently large leaves at most $-n\delta_i/2$ on the right. Minimality of $j$ gives $w\ge c n(\ln j)^3/j^5$ for some fixed $c>0$. This proves (14).

Thus a failure would force almost every successful multiplier at these scales to have all binary sums distinct through a long initial segment. The estimate (A) limits the unconditioned weight of precisely such multipliers. Its normalization by $e^{-n b(n)}$ currently leaves open whether those multipliers can dominate after conditioning.
