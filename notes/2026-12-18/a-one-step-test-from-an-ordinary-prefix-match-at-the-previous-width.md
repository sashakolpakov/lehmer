# A one-step test from an ordinary prefix match at the previous width

At each width we test one pair of ordinary binary words. The extra test at the next width asks for a match on exactly the previous short block. This gives a series whose partial sums agree with a telescoping logarithm up to a convergent error. Each summand has weight one.

## The experiment

For a sufficiently large integer $j$ put
~~~math
 n=2^j,\qquad v_j=\lfloor n/j^5\rfloor,\qquad
 N_j=n+\lfloor n/j^4\rfloor,\qquad m_j=N_j-v_j .
~~~
Choose a prime uniformly from $2^{n-1}<p<2^n$ and two independent fair binary words of length $N_j$. For a multiplier $x$ in $\mathbb F_p^\times$ the value of a word on an interval $I$ is $\sum_{i\in I}B_i x^i$ modulo $p$. A **nontrivial match** means that the values agree and the two strings on that interval differ.

Count one success per multiplier of order at least $n$ with nontrivial matches on both $[0,v_j)$ and $[v_j,N_j)$. Let $A_j$ be the expected number of successes. Let $B_j$ count in expectation the successes with a further nontrivial match on $[0,v_{j-1})$. Both expectations use the same experiment at index $j$. Write
~~~math
 Q_j=\frac{B_j}{A_j},\qquad
 a_j=\frac{\ln(1/A_j)}{2^j},\qquad
 c_j=\frac{\ln(1/Q_j)}{2^j}.
~~~
We will have $0<B_j\le A_j<1$ eventually. The conditioning in $Q_j$ weights each successful multiplier by the probability of its prime and pair of words.

Write $T(x)$ for the greatest $t$ for which all $2^t$ ordinary subset sums on $1,x,\ldots,x^{t-1}$ are distinct. Success forces $T(x)<v_j$. For fixed
~~~math
 0<\kappa<\frac{\ln(3/2)-0.4}{2}
~~~
let $M_j$ be the mean of $e^{\kappa T(x)}$ under the success weights, so $M_j\ge1$.

**One-step comparison.** For some constant $C\ge1$ depending only on $\kappa$, eventually
~~~math
             C^{-1}M_j^2 A_j^2
            \le B_{j+1}\le \exp(Cv_j\ln n) A_j^2 .                     \tag{1}
~~~
In particular
~~~math
 c_{j+1}+\frac{\ln M_j}{n}-\frac{\ln C}{2n}
       \le a_j-a_{j+1}\le c_{j+1}+O(j^{-4}).                           \tag{2}
~~~
Thus $a_j+2^{-j}\ln C$ is eventually decreasing and $\sum_j c_j<\infty$. If the infimum of the native collision entropy rates defined below is unattained, then $M_j\to\infty$. In that case $B_{j+1}>A_j^2$ and $a_j$ itself is strictly decreasing eventually.

**Exact logarithmic test.** For every sufficiently large fixed $j_0$ and some finite constant $C_0$,
~~~math
 \begin{aligned}
 Z_J&=\sum_{j=j_0+1}^J
       \ln\left(\frac{\ln(1/B_j)}{\ln(1/A_j)}\right)
    \\ &=\ln\frac{a_{j_0}}{a_J}+C_0+O((\ln J)^{-2}).
 \end{aligned}                                                        \tag{3}
~~~
In particular $Z_J\le 3\ln J-3\ln\ln J+O(1)$. Boundedness of $Z_J$ is equivalent to the following uniform growth assertion. There exists $\delta>0$ such that for every sufficiently large prime $p$ and every multiplier of order at least $l=\lceil\log_2p\rceil$, the first $l$ powers have at least $e^{\delta l}$ distinct ordinary subset sums.

For a sufficient test using just $Q_j$, it would be enough that
~~~math
              \sum_{j=j_0+1}^J j^3 c_j=o((\ln J)^4).                   \tag{4}
~~~
For example, $Q_j\ge\exp(-C'2^j/j^4)$ for all sufficiently large $j$ with a fixed $C'$ would suffice. Neither boundedness in (3) nor (4) is established here.

## The common factors at the two widths

For a monic minimal polynomial $P$ of a nontorsion algebraic unit let $d=\deg P$, $H=\ln M(P)$, and let $q_l=q_l(P)$ be the collision probability for two independent fair words of length $l$ evaluated at a complex root. Put $`q_l^*=q_l-2^{-l}`$ and write $T_P$ for the greatest injective binary width there. We use $T_P$ only at polynomials having a binary collision. In that case $T_P\ge d$. Write $e(P)=\lim_l(-\ln q_l)/l$, $b(D)=\min_{\deg P\le D}e(P)$ for $D\ge10$, and $`b_*=\inf_P e(P)`$.

We recall the [overlap and carry estimates (5)–(6)](an-early-return-in-one-pair-of-ordinary-binary-words.md#overlap-for-collision-probabilities). For $l\ge d$,
~~~math
 (l-d)e(P)+d\ln(3/2)\le-\ln q_l
       \le l e(P)+d\ln(2+4l),\qquad
 q_{2l}\le(1+2l)^d q_l^2 .                                             \tag{5}
~~~
Moreover $q_{2l-T_P}\ge(3/2)^{T_P}q_l^2$ when $l\ge T_P$, by overlapping two length-$`l`$ words on $T_P$ positions. By the [rate comparison (7)–(8)](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), $e(P)\le H$, $b(D)<0.163$, and it suffices to minimize among $H<0.4$. We have $b(D)\gg(\ln\ln D/\ln D)^3$ for large $D$, and $`b_*>0`$ is equivalent to the stated all-prime growth.

For the comparison from $j$ to $j+1$ abbreviate $v=v_j$, $m=m_j$ and set
~~~math
 h=2v-v_{j+1}=(10+o(1))n/j^6,\qquad
 k=2m-m_{j+1}=(8+o(1))n/j^5 .
~~~
Consequently $0<h<v$ and $v\le k=O(v)$. The extra $\lfloor n/j^4\rfloor$ positions in the word give the second inequality, allowing the full overlap on the long block.

Use the same list $\mathcal P_j$ for both counts, consisting of the polynomials above with $H<0.4$ and $T_P<v$. For $i=n,2n$, let $r_i(P)$ be the mean number of eligible reductions of $P$ in the $i$-bit prime interval, with order at least $i$. Since $d<v$ implies $d\ln n=o(n)$, the proof of the [uniform prime comparison (17)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies uniformly on the list and gives
~~~math
        (Cd)^{-d}\le r_n(P)\le C,\qquad
        C^{-1}r_n(P)\le r_{2n}(P)\le Cr_n(P).                            \tag{6}
~~~
Constants denoted by $C$ may increase below.

At a reduction of any listed polynomial, all binary equalities through the full word length agree with the native equalities. Indeed for $i=2^s$ with $s=j,j+1$, a nonzero native difference has absolute norm at most $N_s^d e^{(N_s-1)H}<2^{i-1}$. Distinct listed polynomials cannot share a reduction in these intervals. The discriminant of their product is the product of their nonzero integral discriminants times the square of their resultant. Hadamard on the Vandermonde of the union bounds the logarithm of its absolute discriminant by $O(v\ln(2v))=o(n)$, so the resultant cannot have such a prime divisor. In particular $T(x)=T_P$ at these roots.

Define
~~~math
 U_P=r_n(P)q_v^*q_m^*,\qquad
 V_P=r_{2n}(P)q_v^*q_{v-h}q_{2m-k}^* .
~~~
At the second width a nontrivial match on the previous prefix of length $v$ ensures distinct strings on the whole new short block. The next $v-h$ positions must match in value and may have identical strings. This explains the unrestricted middle factor in $V_P$. Independence of the disjoint blocks gives
~~~math
 \begin{aligned}
 A_j&=\sum_{P\in\mathcal P_j}U_P+O(e^{-0.3n}),
 \\ A_j M_j&=\sum_{P\in\mathcal P_j}e^{\kappa T_P}U_P+O(e^{-0.3n}),
 \\ B_{j+1}&=\sum_{P\in\mathcal P_j}V_P+O(e^{-0.6n}).
 \end{aligned}                                                        \tag{7}
~~~
Here is the error estimate. In either experiment the first $v$ positions give a nonzero signed polynomial. A nonzero root modulo $p$ is marked by a monic irreducible unit factor, since the signed polynomial can first be trimmed of any initial power of the variable. A cyclotomic factor of order $r$ marking this root would have $r\ge i$ and $\varphi(r)\ge r/(1+\log_2 r)>v$, which is impossible. If the marking factor fails to divide another block, joint vanishing requires a prime divisor of a nonzero resultant. Its logarithm in absolute value is $O(i\ln i)$ by the coefficient bound on that block and the first polynomial's Mahler measure at most $\sqrt v$. As in the [accidental prime count](an-early-return-in-one-pair-of-ordinary-binary-words.md#upper-bounds-on-the-counts), the resulting expected contribution is at most $`O(i^3\ln i\,2^{-i})`$.

For a common marking factor of $H\ge0.4$, condition on the first block. The last block must vanish at a native root, costing at most $e^{-0.34m_s}$ by the one-word Gaussian bound in the rate comparison. Summing the degrees of all marking factors costs at most $v$. Since $m_s=(1+o(1))i$, even the extra weight $e^{\kappa v}=e^{o(i)}$ leaves the claimed errors. Every other common marking factor belongs to the list.

## The rate of the success count

Let $D_j=\lfloor n/(16j^6)\rfloor$. We have
~~~math
 \frac{N_j}{n}b(v_j)-O(1/n)\le a_j\le
             \frac{N_j}{n}b(D_j)+O(j^{-5}).                             \tag{8}
~~~
Indeed by (5) the contribution $U_P$ is at most
$d\exp(-N_j b(v)-2d(\ln(3/2)-0.163))$. At degree $d$ the number of candidates is at most $\exp((0.4+o(1))d)$ by [Dubickas–Konyagin, Theorem (iii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) at measure bound $e^{0.4}$. Since $2(\ln(3/2)-0.163)>0.48$, summing and using (7) proves the lower bound on $a_j$.

For the opposite bound, choose a polynomial attaining $b(D_j)$. Both $l=v,m$ satisfy $d\ln(2+4l)/l\le(\ln2)/16+o(1)<0.05$. Thus by (5), $`q_l^*\ge q_l/2`$ for large $j$, in particular $T_P<v$. Its contribution alone, using (6), gives the upper bound in (8) since $d\ln n=O(n/j^5)$.

It follows that $`a_j\to b_*`$ and $a_j\gg(\ln j/j)^3$. In particular $A_j\to0$ and the errors in the first two lines of (7) are $o(A_j)$. The last error is $o(A_j^2)$. If $`b_*`$ is unattained then each fixed range of degrees in (7) has exponentially small success probability after normalization. Indeed it contains finitely many listed candidates, each with rate strictly above the limit. Since $T_P\ge d$, this proves $M_j\to\infty$ in that case.

## Comparing a single factor before and after doubling

Throughout the list $`q_l^*=(1+o(1))q_l`$ uniformly for $l=m,2m-k$. This follows from (5) with $e(P)\le H<0.4$ and $d\ln n=o(n)$. The short block obeys $`q_{v-h}\ge q_v\ge q_v^*`$ by convolution. For the long block, $k\ge v>T_P$, so the overlap inequality gives
~~~math
                  q_{2m-k}\ge q_{2m-T_P}\ge(3/2)^{T_P}q_m^2 .
~~~
Together with (6) this yields $V_P\gg(3/2)^{T_P}U_P^2$. Now
~~~math
 \left(\sum_P e^{\kappa T_P}U_P\right)^2
    \le \left(\sum_P(3/2)^{T_P}U_P^2\right)
           \left(\sum_P e^{-(\ln(3/2)-2\kappa)T_P}\right).
~~~
The last sum is bounded independently of the width. Indeed $T_P\ge d$ and the exponent $\ln(3/2)-2\kappa$ exceeds the degree-count exponent $0.4$. This proves the lower half of (1) by (7).

For the upper half, $`q_v^*\ge4^{-v}`$ because at least one distinct pair matches. Appending $k$ identical bits to any matching pair and then using carry packing gives
~~~math
              q_{2m-k}^*\le q_{2m-k}\le 2^k q_{2m}
                    \le 2^k(1+2m)^d q_m^2 .
~~~
By (6) we have $r_{2n}/r_n^2\le C(Cd)^d$. Since $q_{v-h}\le1$, $k=O(v)$ and $d<v$, this proves $V_P\le e^{Cv\ln n}U_P^2$. Sum over the list using $\sum_P U_P^2\le(\sum_P U_P)^2$ and (7) to obtain (1). Taking logarithms gives (2).

## The logarithmic and weighted tests

Equation (2) gives $a_{j+1}+c_{j+1}=a_j+O(j^{-4})$. As $a_j\gg(\ln j/j)^3$, the difference
~~~math
       \ln\left(\frac{a_{j+1}+c_{j+1}}{a_{j+1}}\right)
                         -\ln\left(\frac{a_j}{a_{j+1}}\right)
~~~
is $O(1/(j\ln^3 j))$. The sum of these differences converges absolutely with tail $O((\ln J)^{-2})$, proving (3). Since $`a_J\to b_*`$, boundedness is equivalent to $`b_*>0`$. The series having the nonnegative summands of $Z_J$ as coefficients is therefore bounded on approach to one from below exactly when the uniform growth assertion holds.

Finally let $f_j=a_j+2^{-j}\ln C$, with $C$ from (1). Then $f_j-f_{j+1}\ge c_{j+1}$, which proves the claimed summability. If (4) holds, (2) gives
~~~math
       U(J)=\sum_{j=j_0+1}^J j^3(f_{j-1}-f_j)=o((\ln J)^4)
~~~
since the errors contribute $O(\ln J)$. If $`b_*=0`$, the decreasing $f_i$ are the tails of their successive drops. By (8) and a split into dyadic intervals,
~~~math
 \begin{aligned}
 (\ln J)^4&\ll\sum_{i=j_0}^J i^2 f_i
    \\ &\ll U(J)+\sum_{b\ge0}2^{-3b} U(2^{b+1}J)
     =o((\ln J)^4).
 \end{aligned}
~~~
For the second inequality a drop at $j\le J$ has weight at most $j^3$, and one later has weight at most $J^3$. The geometric series absorbs the growth of $(\ln J+(b+1)\ln2)^4$, giving the final estimate. This contradiction proves that (4) suffices.
