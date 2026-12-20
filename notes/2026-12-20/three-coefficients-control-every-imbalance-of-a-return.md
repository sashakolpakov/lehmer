# Three coefficients control every imbalance of a return

Consider a list sampled with replacement. At each visit choose a fair sign, requiring the total sign and the signed sum of the labels both to vanish. Three scalar return probabilities control the variance of **every** bounded sum over the visited positions under this conditioning. The three sizes are the original even size and the even integers at equal distances from it nearest to half and three halves of that size.

The estimate applies at the first factorial crossing with the two end quarters weighted by $3/4$. In this case a small enough logarithmic ratio of the three probabilities gives an exponential upper bound for at least one of the two opposite one-eighth tails.

## Return coefficients

Take an odd prime $p$, labels $g_i\in\mathbb F_p$ for $0\le i<n$, and probabilities $p_i\ge0$ summing to one. Visit independent positions $I_1,\ldots,I_m$ with these probabilities. For each visit choose an independent uniform sign $\sigma_s$ and require

~~~math
          \sum_{s=1}^m\sigma_s=0,\qquad
          \sum_{s=1}^m\sigma_s g_{I_s}=0\bmod p .
~~~

Let $M_m$ be the probability of success, with $M_0=1$. One may also impose these conditions on **two** independent signings of the same list. Write $j=1$ or $2$ for the number of signings required and keep it fixed in all three probabilities. Repeated positions have independent signs at each visit.

For even $k\ge4$ set

~~~math
          r_0=2\lceil k/4\rceil,\qquad
          B=\frac{M_{k-r_0}M_{k+r_0}}{M_k^2},\qquad b=\ln B .
~~~

Here $B$ is a ratio across sizes. Use $\mathbb P_k$ for the law conditioned on success at size $k$. For arbitrary real $|h_i|\le1$, put

~~~math
               H=\sum_{s=1}^k h_{I_s}
~~~

and let $H'$ be an independent copy under that law.

**Theorem.** If $M_k\ge e^{-1.18k}$, then $b\ge0$ and there are absolute constants $C,c>0$ such that

~~~math
 \begin{aligned}
       \ln\mathbb E_k e^{u(H-H')}&\le C(1+k u^2+b^2/k)
                                                   &&(u\in\mathbb R),
    \\ \mathbb P_k(|H-\mathbb E_k H|\ge y)
                &\le 2\exp\big(C(1+b^2/k)-c y^2/k\big) &&(y\ge0),
    \\ \mathop{\mathrm{Var}}_k H&\le C(k+b^2).
 \end{aligned} \tag{1}
~~~

In particular $B\le\exp(O(\sqrt k))$ suffices for variance $O(k)$. We also give an explicit tail estimate. If $b\le k/1000$, then for all sufficiently large $k$,

~~~math
     \boxed{\displaystyle
       \min\{\mathbb P_k(H>k/8),\mathbb P_k(H<-k/8)\}
                                        \le e^{-k/2000}.}            \tag{2}
~~~

A symmetry exchanging the two events makes this an upper bound for each. Without such a symmetry the smaller tail is the one controlled by (2).

## Comparing two copies

Use $j$ independent uniform pairs of a frequency $\xi_v\bmod p$ and an angle $\phi_v\bmod 2\pi$, collectively denoted by $\chi$. Write

~~~math
 \begin{aligned}
      c_i(\chi)&=\prod_{v=1}^j
                 \cos(2\pi\xi_v g_i/p+\phi_v),
    \\ F_u(\chi)&=\sum_i p_i e^{u h_i}c_i(\chi),\qquad F=F_0 .
 \end{aligned}
~~~

Fourier inversion gives $M_m=\mathbb E F^m$ and $M_k\mathbb E_k e^{uH}=\mathbb E F_u^k$. Each $c_i$ is an average of cosines of characters, by expanding the product. Adding $\pi$ to one angle negates all $c_i$. Hence $F_u$ is symmetric about zero and $M_m=0$ for odd $m$.

For independent copies $\chi_1,\chi_2$ and $u\ge0$ we have

~~~math
 \begin{aligned}
  (\mathbb E F_u^k)(\mathbb E F_{-u}^k)
    &\le 4\mathbb E\left(
             \frac{F_u(\chi_1)+F_{-u}(\chi_2)}2\right)^{2k}
    \\ &\le 4\mathbb E\left(
             \frac{e^u F(\chi_1)+e^{-u} F(\chi_2)}2\right)^{2k}.
 \end{aligned} \tag{3}
~~~

For the first inequality restrict both variables to positive values, multiplying the expectation of the product by four. The zero values contribute nothing to that product. Use the arithmetic-geometric mean inequality and then drop the restriction on the even power.

For the second inequality write $\chi_1=Y+Z$, $\chi_2=Y-Z$ with $Y,Z$ independent uniform points on the same product group. This preserves the joint law since doubling is onto. For each character angle $\theta$ in $c_i$, the half-sum on the first line uses

~~~math
   \cosh(u h_i)\cos\theta(Y)\cos\theta(Z)
             -\sinh(u h_i)\sin\theta(Y)\sin\theta(Z).
~~~

In the expansion, each product of trigonometric factors integrates to a square. Taking absolute values of its scalar coefficients and using $\cosh(u h_i)\le\cosh u$, $|\sinh(u h_i)|\le\sinh u$ bounds the integral from above. Terms with an odd number of sine factors in one copy integrate to zero by negating that copy. Thus the minus sign on the sine term may be restored, giving exactly the second line. This is the two-copy cosine correlation argument applied to a fixed even power.

For even $0\le r\le k$ put $R_r=M_{k-r}M_{k+r}/M_k^2$. Expanding the last power in (3) now gives

~~~math
  \boxed{\displaystyle
    \mathbb E_k e^{u(H-H')}
       \le 4\sum_{\substack{-k\le r\le k\\r\ {\rm even}}}
             4^{-k}\binom{2k}{k+r}\,R_{|r|} e^{2ur}.}               \tag{4}
~~~

The bound holds for either sign of $u$ by symmetry. No conditioning on a central binomial outcome was used.

## Interpolating the scalar coefficients

The function $m\mapsto\ln\mathbb E|F|^m$ is convex for real $m\ge0$ by Hölder, with value zero at zero. On even integers it equals $\ln M_m$. Thus $R_r\ge1$, and the chord from $0$ to $r_0$ for the log ratio gives

~~~math
                \ln R_r\le (r/r_0)b\le 2rb/k
                                \qquad(0\le r\le r_0).              \tag{5}
~~~

For $r>r_0$ take the chord from moment zero to moment $k-r_0$ and use $M_{k+r}\le M_{k+r_0}$ since $|F|\le1$. This gives

~~~math
 \begin{aligned}
     \ln R_r
         &\le b+\frac{r-r_0}{k-r_0}(-\ln M_{k-r_0})
    \\   &\le b+1.18 k(2r/k-1).
 \end{aligned} \tag{6}
~~~

Here $M_{k-r_0}\ge M_k$ and $r_0\ge k/2$. All ratio inequalities refer to even indices.

The binomial mass in (4) is at most $e^{-k I(|r|/k)}$ with

~~~math
                I(x)=(1+x)\ln(1+x)+(1-x)\ln(1-x),
~~~

using continuity at $x=1$. This follows by the binomial exponential bound, or by optimizing $2tx-2\ln\cosh t$ in $t$. In particular, taking $t=1.18$ gives

~~~math
        I(x)-1.18(2x-1)\ge1.18-2\ln\cosh(1.18)>0.02 .
~~~

For the last numerical inequality, $\cosh(1.18)<1.781$ by its series through degree eight with the tail bounded geometrically, while the series of $e^{0.58}$ through degree four exceeds $1.785$.

Consequently (6) makes the total contribution in (4) from $|r|>r_0$ at most $4(2k+1)e^{b+(2|u|-0.02)k}$. For the remaining terms use (5), drop the parity constraint and sum both signs of the exponent against the full binomial law. Since $\ln\cosh v\le v^2/2$, this proves

~~~math
       \mathbb E_k e^{u(H-H')}
           \le 8e^{k(|u|+b/k)^2}
                     +4(2k+1)e^{b+(2|u|-0.02)k}.                    \tag{7}
~~~

For $|u|\le1/200$ and $b\le k/1000$ the last term is bounded by an absolute constant. This proves the first part of (1) in this range. Outside it, $2k|u|$ bounds the log moment and is $O(k u^2+b^2/k)$, proving the claim everywhere.

By Jensen the same upper bound holds for the log moment of $H-\mathbb E_k H$. Exponential Markov bounds on both sides, optimized at $|u|=y/(2Ck)$, give the second part of (1). Integrate the tail of $(H-\mathbb E_k H)^2$, using probability at most one until the exponential bound drops below one. This gives the variance estimate.

For (2) the product of the two probabilities is at most $e^{-uk/4}$ times the right side of (7) for positive $u$. At $u=1/200$ and $b\le k/1000$ this is at most

~~~math
        e^{-k/800}\left(8 e^{0.000036k}+4(2k+1)e^{-0.009k}\right)
                              \le e^{-k/1000}
~~~

for all sufficiently large $k$. Take the square root to bound the smaller probability.

## Two quarters at the factorial crossing

Now let $p$ be an $n$-bit prime, $g_i=x^i$ with $x$ of order at least $n$, and let $q$ be the first positive integer $h\le n/2$ with

~~~math
        (2h)^{2h}\mathbb E_{2h}T(W)\ge(2h)!\binom{2h}h .
~~~

Here the expectation is uniform on sets of $2h$ **distinct** positions and $T(W)$ counts the balanced zero signings of all the positions of $W$. Put $w(W)=2^{-|W|}T(W)$.

Take $k=2jq$, $l=\lfloor n/4\rfloor$ and $|t|\le1/100$. Choose the visit probabilities proportional to the following site weights.

~~~math
   z_i=\begin{cases}
            (3/4)e^t & i\lt l,
         \\ (3/4)e^{-t} & i\ge n-l,
         \\ 1 &\text{otherwise}.
        \end{cases}
       \qquad A=n^{-1}\sum_i z_i,\qquad p_i=z_i/(nA).
~~~

For all sufficiently large eligible inputs with $k/n$ sufficiently small, $M_k\ge e^{-1.18k}$ uniformly in $t$. In particular (1) applies to the difference $H=X-Y$ of the **visit counts** in the two quarters.

To see the lower bound, first take $j=1$ and $m=2q$. The factorial inequality and Stirling's bounds give $\mathbb E_m w(W)\ge c e^{-m}$. Restricting the visits to distinct positions gives

~~~math
           M_m\ge\frac{(n)_m}{n^m}
              \left(\frac{\min_i z_i}{A}\right)^m
                            \mathbb E_m w(W),
~~~

where $(n)_m=n(n-1)\cdots(n-m+1)$. The log of the first factor is $-O(m^2/n)$ for $m/n$ small. Moreover $A\le0.876$ for large $n$ and $\min_i z_i\ge(3/4)e^{-1/100}$, giving $\ln(A/\min_i z_i)<1/6$. We have $q\to\infty$ since at any bounded size, revealing all but the last position of a disjoint pair leaves at most one possible completion. Thus we may achieve the stronger $M_m\ge e^{-1.17m}$ by making $m/n$ sufficiently small and $n$ sufficiently large.

For $j=2$ the product-to-sum identity and the same surjectivity of doubling express $F$ as the mean of two independent copies of the single-signing $F$. In the power $k=2m$ all terms surviving integration are nonnegative. The middle term alone gives $2^{-2m}\binom{2m}m$ times the square of the preceding single-signing probability. This proves the desired bound also for $j=2$.

## Consequence for uniform exponential growth

It suffices to prove the following three-coefficient inequality at $t=0$ for **one** choice of $j$. One can in particular use just $j=1$ and $k=2q$. For some absolute $\delta>0$, at every sufficiently large eligible input with $k\le\delta n$ require

~~~math
       \boxed{\displaystyle
            M_{k-r_0}M_{k+r_0}\le e^{k/1000} M_k^2.}                 \tag{8}
~~~

The return probabilities in (8) all use the same independent sampling with replacement. This inequality is open. We verify the implication by comparing sampling with and without replacement at the original size only.

If uniform growth fails, take the [inputs with a small finite error](zeros-of-the-prefix-count-at-the-factorial-crossing.md#checking-the-finite-parameters). In particular $D=o(k)$, $k/n\to0$ and

~~~math
                \ln\sum_W (k/n)^{|W|} w(W)^j=o(k).
~~~

Write $\tau=3/4$, $d=l/n$ and $`r_*=(1-2d)/3`$. Under the law on distinct sets with weights $T(W)^j\tau^{X+Y}$, both probabilities in (2) are at least $e^{-o(k)}$ by the [imbalance estimate (9)](the-sharp-lower-tail-and-variance-of-a-prefix-at-the-crossing.md#every-imbalance-between-the-two-extremes). We show that conditioning the repeated list on distinct positions costs only $o(k)$ in the logarithm after imposing success.

Indeed the contribution of distinct positions to $M_k$ is

~~~math
           \frac{(n)_k}{n^k A^k}\mathbb E_k^{\rm set}
                           \left[w(W)^j\prod_{i\in W} z_i\right].
~~~

The [matching bounds (4) and (5)](the-sharp-lower-tail-and-variance-of-a-prefix-at-the-crossing.md#a-comparison-that-also-works-on-fixed-fractions) and $\ln\mathbb E_k^{\rm set}w(W)^j=-k+o(k)$ give the logarithm of this contribution as

~~~math
                k\left(-1+\ln(\tau/A)+r_*\right)+o(k),               \tag{9}
~~~

because $`A/\tau-1=r_*`$ and $`0<r_*<d`$ for large $n$.

For the upper bound on all lists let $a=k/n$. By the same character formula and sign symmetry,

~~~math
       \mathbb E\exp\left(a\left|\sum_i c_i\right|\right)
               \le 2e^{O(na^2)}\mathbb E\prod_i(1+a c_i)
               =2e^{O(na^2)}\sum_W a^{|W|} w(W)^j=e^{o(k)} .
~~~

The inequality uses $e^{a c_i}\le(1+a c_i)e^{O(a^2)}$ for small $a$. Orient all $c_i$ together so that $\sum_i z_i c_i\ge0$ and put $v=n^{-1}\sum_i(1-c_i)$ for this orientation. Then

~~~math
            |F|\le 1-(\tau/A)v,\qquad
            \ln |F|\le \ln(\tau/A)+A/\tau-1-v ,
~~~

by the tangent at $\tau/A$, allowing $\ln0=-\infty$. The preceding exponential moment bounds $\mathbb E e^{k(1-v)}$ by $e^{o(k)}$. Thus the log of $M_k$ is at most (9). Conditional on success and distinct positions, the set of visited positions has precisely the weighted law on distinct sets above. Both one-eighth tails for the repeated list are therefore at least $e^{-o(k)}$, contradicting (2) under (8).

## What the three coefficients would have to equal

On the long reductions in the previous proof we can compute the ratio in (8) to exponential precision, giving a stronger threshold for a sufficient bound. In fact at $t=0$, for any even $m$ with $m/k\to\lambda>0$, put $A_0=7/8$. Then

~~~math
 \boxed{\displaystyle
    \frac{\ln M_m}{k}\longrightarrow
                 \lambda\ln(U/A_0)-v,\qquad
 (U,v)=
 \begin{cases}
   (\lambda,\lambda),&0<\lambda\le 1/2,
   \\ (1/2,1/2),&1/2\le\lambda\le 2/3,
   \\ (3\lambda/4,\lambda-1/6),&2/3\le\lambda\le 7/6,
   \\ (A_0,1),&\lambda\ge 7/6 .
 \end{cases}}                                                       \tag{10}
~~~

To see the upper bound, for fixed $s>0$ put $b_i=\min(1,z_i/s)$. The same exponential bound as before applies to $|\sum_i b_i c_i|$, since the product expansion has nonnegative expectations and $0\le b_i\le1$. We have

~~~math
     \left|\sum_i z_i c_i\right|
       \le s\left|\sum_i b_i c_i\right|+\sum_i(z_i-s)_+ .
~~~

Apply the tangent bound for $\ln |F|$ at $ms/(kA)$. It gives

~~~math
       \limsup\frac{\ln M_m}k\le
        \lambda\ln(\lambda s/A_0)-\lambda+
          \frac12(1/s-1)_++\frac12(3/(4s)-1)_+ .
~~~

Take $s=1,1/(2\lambda),3/4,A_0/\lambda$ respectively on the four ranges.

For the lower bound take a centered interval $I$ of length $vn+O(1)$. Its total weight divided by $n$ tends to $U$. By the [support estimate on long reductions](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) the log number of binary sums on it is at most $v k/j+o(k)$, since $k\sim jnH$ and the embedding count on any fixed positive fraction has error $O(d_\beta\ln(6n))=o(k)$ with $d_\beta$ the degree of the lifting unit. Translation preserves the counts. Thin $I$ independently with retention probabilities $z_i$ and call the result $J$. With probability tending to one it has size $(U+o(1))n$. On every such set, the [fixed distance estimate](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) bounds the uniform mean of $w$ on $m$-subsets below by $\exp(-vk/j-o(k))$. Indeed the negative spectrum error $(Cm/|J|)^{m/2}$ is smaller than every fixed exponential in $k$, and requiring balance costs only a polynomial factor. Jensen gives the lower bound $\exp(-vk-o(k))$ for the mean of $w^j$.

The distinct contribution to $M_m$ is exactly

~~~math
          \frac{m!}{(nA)^m}
                \mathbb E\sum_{W\subseteq J,\ |W|=m} w(W)^j
~~~

when restricted to visits in $I$. This gives the lower bound in (10), since $m=o(n)$ and $A\to A_0$.

In particular at $\lambda=1/2,1,3/2$ the three rates give

~~~math
     \frac{\ln B}k\longrightarrow
        \frac16+\frac12\ln(4/7)-2\ln(6/7)
                  =0.1951601323\ldots .                             \tag{11}
~~~

Thus a universal upper bound of $0.19k$ on $\ln B$ in the sparse range of (8) would already suffice for uniform growth. The smaller constant in (8) has the additional finite consequence (2) for arbitrary labels. Formula (11) is conditional on the long reductions and gives no such universal bound.
