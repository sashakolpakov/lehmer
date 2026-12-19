# The exact cap at a fixed Abel value with public signs

Take $n=\lceil\log_2p\rceil$ at an odd prime and a multiplier $x$ of order at least $n$. Use independent fair bits $B_i$ and independent uniform signs $\epsilon_{iq}$, revealed to the observer. Write

~~~math
 \begin{aligned}
 a&=\frac1n\ln\#\left\{\sum_{i=0}^{n-1} b_i x^i:b_i\in\{0,1\}\right\},
 & L&=\ln 2,\qquad T_M=M(M+1)/2,
 \\ V_M&=\left(\sum_{i=0}^{n-1}\epsilon_{iq}B_i x^{iq}\right)_{q=1}^M,
 & J_M&=\mathsf I(B_0;V_M\mid\epsilon).
 \end{aligned}
~~~

Set $J_M=0$ beyond $n$. For the [public sign experiment](the-first-bit-at-the-cap-with-public-signs.md) put

~~~math
 \begin{aligned}
 D_{\ast}&=1-\frac1{8a}\sum_{M\ge1}2^{1-M}J_M,
 &D_{\rm cap}(a)&=\frac18\sum_{M\ge1}2^{1-M}(T_M-L/a)_+,
 \\ W(a)&=a^{-1/2}\exp(-L\sqrt{2L/a}),
 &s(a)&=\frac{\sqrt{1+8L/a}-1}{2}.
 \end{aligned}
~~~

Uniform growth means that some absolute $c>0$ satisfies $a\ge c$ for all such multipliers at all sufficiently large primes. The real transition index $s(a)$ satisfies $aT_{s(a)}=L$. The one-bit bound and the individual support counts give $J_M\le\min(L,aT_M)$, hence $D_{\ast}\ge D_{\rm cap}(a)\asymp W(a)$.

**Theorem.** If the ordinary subset count has no uniform exponential lower bound, then at **every sufficiently large bit length** there is a choice of $p,x$, with $a\to0$ along the choices, satisfying

~~~math
 \boxed{\displaystyle
      0\le D_{\ast}-D_{\rm cap}(a)\ll W(a)\frac{a^{1/8}}{\ln(1/a)} .}       \tag{1}
~~~

In particular $D_{\ast}/D_{\rm cap}(a)\to1$. Any fixed positive relative improvement on the lower bound at all sufficiently small rates along an unbounded sequence of bit lengths would prove uniform growth. Such an improvement remains open.

The proof estimates the initial-bit information on both sides of $s(a)$, with a transition of width $O(1/\ln(1/a))$ in the index $M$. The power saving in (1) comes from locating $s(a)$ close to a half-integer. We also give a bound for the entire polynomial counting signed collisions by the number of disagreements.

## A Gaussian estimate at arbitrary variances

For $z,v>0$ write

~~~math
         D_z=\sum_{j\in\mathbb Z}e^{-j^2/(2z^2)},\qquad
         \theta(v)=\sum_{j\in\mathbb Z} e^{-v j^2}.
~~~

Let $\gamma$ be an algebraic unit of log measure $l=\ln M(\gamma)$. Take any $u$ distinct nonnegative exponents $a_i$ and put

~~~math
 \Lambda=\left\{c\in\mathbb Z^u:\sum_i c_i\gamma^{a_i}=0\right\},
 \qquad W_0=\mathrm{diag}(1/\sigma_i),\qquad \sigma_i>0.
~~~

Then

~~~math
 \frac{\sum_{c\in\Lambda}\exp(-\|W_0 c\|^2/2)}{\prod_i D_{\sigma_i}}
       \ \le\ \prod_i\frac{D_{\sigma_i e^{-l}}}{D_{\sigma_i}} .       \tag{2}
~~~

Neither the dimension of the field nor a bound on $l$ appears as an error in (2).

First, $F(u)=\ln\theta(e^u)$ is convex. At $v=e^u\ge\pi$, give the integer $N$ weights proportional to $e^{-vN^2}$. Then $\mathbb E N^2\le 2\sum_{j\ge1} j^2e^{-\pi j}\lt 1/4$ and

~~~math
 F''(u)=v^2\mathop{\mathrm{Var}}(N^2)-v\mathbb E N^2
     \ge v\mathbb E N^2\,\big(v(1-\mathbb E N^2)-1\big)\ge0 .
~~~

The identity $`\theta(v)=\sqrt{\pi/v}\,\theta(\pi^2/v)`$ extends convexity to all $u$.

Order an integer echelon basis of $\Lambda$ by increasing leading degree. Let $\ell_j v_j$ be its ordinary Gram–Schmidt vectors, for $`1\le j\le b=\mathop{\mathrm{rank}}\Lambda`$, with $v_j$ unit vectors. The minimal polynomial of $\gamma$ divides every basis polynomial, so it also divides their real linear combinations in $\mathbb R[T]$. Each orthogonalization preserves the nonzero integral leading coefficient since previous polynomials have smaller degree. Jensen and Parseval therefore give $\ell_j\ge e^l$.

Complete the $v_j$ to an orthogonal matrix $Q$. Write $W_0 Q=UR$ with $U$ orthogonal and $R$ upper triangular with positive diagonal $\mu_1,\ldots,\mu_u$. The Gram–Schmidt lengths for the transformed basis are $\ell_j\mu_j$ for $j\le b$, by multiplying the two triangular factors. Summing over integer coordinates successively, each translated Gaussian sum is at most the centered sum by Poisson summation. Thus the numerator in (2) is bounded by

~~~math
      \prod_{j\le b}D_{1/(\ell_j\mu_j)}
         \le \prod_{j\le u}D_{e^{-l}/\mu_j}.
~~~

The vector $(\ln\mu_j)$ is majorized by $(\ln(1/\sigma_i))$. Indeed any product of $r$ chosen diagonal entries of $R$ is a principal minor. Its absolute value is at most the norm of the $`r`$th exterior power of $R$, the product of the $r$ largest singular values of $W_0$. Equality holds for the full determinant. Apply the convex sum inequality for majorization to

~~~math
        y\longmapsto \ln D_{e^{-l-y}}=F(2l+2y-\ln 2).
~~~

This gives (2), including the empty product when $u=0$.

## A polynomial counting disagreements

Let $\beta$ be a nontorsion algebraic unit of log measure $H$ with no quotient of distinct conjugates a root of unity. Thus $\ln M(\beta^j)=jH$ for every positive integer $j$. At width $w$ define

~~~math
 \begin{aligned}
 P_q(I)&=\Pr\left(\sum_{i\in I}\eta_i\beta^{qi}=0\right),
 \\ Z_w(\tau)&=\sum_{I\subseteq\{0,\ldots,w-1\}}
                          \tau^{|I|}\prod_{q=1}^M P_q(I),
                  \qquad 0\le\tau\le1 ,
 \end{aligned}
~~~

where the $\eta_i$ are independent fair signs. As in the [conditioning argument](controlling-the-public-sign-deficit-by-ordinary-counts.md#conditioning-on-the-positions-of-disagreement), $2^{-w}Z_w(1)$ is the averaged collision probability for two words using the same public signs in the algebraic experiment.

For any positive integer $k$ set $l_q=qkH$ and

~~~math
 A_q(0)=1,\qquad
 A_q(r)=\frac{D_{\sqrt r\, e^{-l_q}/2}}{D_{\sqrt r/2}}\quad(r\ge1).
~~~

At **every** width we have

~~~math
 \boxed{\displaystyle
        Z_w(\tau)\le
       \left(\sum_{r=0}^k \binom{k}{r}\tau^r
                       \prod_{q=1}^M A_q(r)\right)^{w/k}.}            \tag{3}
~~~

For the proof take independent Haar characters of the additive groups $\mathbb Z[\beta^q]$ with phases $y_{iq}$ at $\beta^{iq}$ in turns. Fourier inversion writes $Z_w(\tau)$ as the integral of the product over sites of $1+\tau\prod_q\cos(2\pi y_{iq})$. Apply Hölder with exponent $k$ to the products on the $k$ residue classes of sites modulo $k$. In each integral expand the $`k`$th power at every site after bounding cosines by their absolute values. A choice of integers $r_i$ in this expansion separates the coordinates.

In coordinate $q$ discard $r_i=0$. For $r_i>0$ use the [periodic Gaussian majorant](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) for $|\cos(2\pi y_{iq})|^{r_i}$ at phase $2y_{iq}$ with parameter $\sqrt{r_i}/2$. Upon integration the integer digits must give a relation on the retained powers. In residue class $b$ cancel the common factor $2\beta^{qb}$ to obtain a relation on powers of $\beta^{qk}$. Estimate (2) bounds this integral by the product of $A_q(r_i)$ over sites in the class. The expansion now factors by site. Taking the Hölder roots proves (3).

There is also a lower bound. With $h=HT_M$,

~~~math
 Z_w(\tau)\ge\max\left(1,(1+\tau)^w e^{-wh-O_{\beta,M}(\ln(w+1))}\right). \tag{4}
~~~

For each sign table partition the binary cube into output fibers $C$. The matrix $`K_{b,b'}=\tau^{\mathop{\mathrm{dist}}(b,b')}`$, using Hamming distance, is positive semidefinite by its two-by-two tensor factors and has constant eigenvector of eigenvalue $(1+\tau)^w$. Thus

~~~math
     2^{-w}\sum_C\mathbf 1_C^{\mathsf T}K\mathbf 1_C
          \ge 2^{-2w}(1+\tau)^w\sum_C |C|^2
          \ge (1+\tau)^w/\#\{C\}.
~~~

The sign average of the left side is $Z_w(\tau)$, by grouping ordered pairs according to their disagreement set. Each individual support is a translate of the unsigned support, bounded by $\exp(wqH+O_{\beta,q}(\ln(w+1)))$ by the [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md). Multiply these bounds and retain the empty set term to obtain (4).

## At the transition

Write $m=\sqrt{2L/H}$ and assume $m$ sufficiently large. In the window $|M-m|\le 10\ln m$ use

~~~math
          t=\tfrac12\ln m-5,\qquad k=\lfloor t/(MH)\rfloor,
          \qquad k\sim \frac{m\ln m}{4L}.
~~~

Uniformly over this window and $0\le\tau\le1$ we have

~~~math
 Z_w(\tau)\le
 \left(1+e^{-M/20}+(1+\tau)^k\exp(-kh+Mm^{-100})\right)^{w/k}.       \tag{5}
~~~

Indeed, put $A=\pi^2/2$. Poisson summation gives, for $r>0$,

~~~math
      A_q(r)\le\min\left(1,e^{-l_q}\theta(A r e^{-2l_q})\right).
~~~

For $r\ge k/100$ we have $A r e^{-2l_q}\ge Ae^{10}k/(100m)>110\ln m$ for large $m$. The log theta term is at most $m^{-100}$. These terms of (3) give at most $(1+\tau)^k\exp(-kh+Mm^{-100})$ inside the parentheses since $\sum_q l_q=kh$.

For $q>M/2$ we have $l_q\ge(\ln m)/4-O(1)$, hence $l_q\ge1$. By reflection, for every positive $r$ in these coordinates,

~~~math
    A_q(r)\le e^{-l_q}\theta(A e^{-2l_q})
       =\sqrt{2/\pi}\,\theta(2e^{2l_q})\le e^{-1/5}.
~~~

Consequently the terms $1\le r\lt \sqrt m$ contribute at most $e^{-M/10+O(\sqrt m\ln k)}$. For $\sqrt m\le r\lt k/100$ and the same upper half of the coordinates, compare the Gaussian sum with its integral to get

~~~math
            A_q(r)\le e^{-l_q}+\sqrt{2/(\pi r)}\ll m^{-1/4}.
~~~

The sum of the binomial coefficients through $k/100$ is at most $\exp(0.06k)$ by the binary entropy bound. Thus the intermediate terms contribute at most $\exp(0.06k-(M/8)\ln m+O(M))$. The two contributions together are at most $e^{-M/20}$ for large $m$. The term $r=0$ is one. This proves (5).

Let $J^{\rm alg}_M(w)$ be the conditional first-bit information in the algebraic experiment. Then

~~~math
    \min(h,L)-J^{\rm alg}_M(w)
      \le \frac{\ln(1+e^{-k|L-h|})+Mm^{-100}+e^{-M/20}}{k}.          \tag{6}
~~~

In fact Shannon entropy conditional on the signs is at least $wL-\ln Z_w(1)$ by the collision bound and Jensen. The conditional first-bit information is the entropy increment as one site is added, and the [increments decrease](the-first-bit-at-the-cap-with-public-signs.md#first-bit-information-and-the-cap). Every increment therefore bounds the limiting entropy per site from above. Insert (5) and extract $\max(1,e^{k(L-h)})$ from the parentheses.

## Summation and passage to the prime

For each fixed unit as above take [reductions to eligible pairs](the-first-bit-at-the-cap-with-public-signs.md#summing-up-to-the-one-bit-bound) at every sufficiently large bit length. We may assume

~~~math
         a=H(1+O(e^{-c/H})),\qquad
         J_M=J^{\rm alg}_M(n)\quad(1\le M\le m+10\ln m)               \tag{7}
~~~

for an absolute $c>0$. The estimate on $a$ is (7) of the linked proof. The same norm comparison applies throughout the enlarged window since $(m+10\ln m)H=o(1)$ as $H\to0$. Explicitly, at fixed $\beta$ a nonzero coordinate difference has log absolute norm at most $(\deg\beta)\ln n+nMH\lt \ln p$ for all sufficiently large $n$. We take $n>m+10\ln m$.

We claim that for these pairs, with $`\rho=\mathop{\mathrm{dist}}(s(H),\mathbb Z)`$,

~~~math
             0\le D_{\ast}-D_{\rm cap}(a)
                  \ll W(a)\frac{m^{-\rho/2}}{\ln m}.                 \tag{8}
~~~

The difference is exactly $\sum_{M\ge1}2^{1-M}(\min(L,aT_M)-J_M)/(8a)$. Replacing $a$ by $H$ in this expression costs $O(e^{-c/H})$, by (7), $J_M\le L$ and $\sum_{M\ge1}2^{-M}T_M\lt \infty$, decreasing $c$ if necessary. Also $W(a)\sim W(H)\asymp m e^{-Lm}$.

For $M>m+10\ln m$ the trivial bound $L$ in the numerator costs $O(W(H)m^{1-10L})$. For $M\lt m-10\ln m$ use the [earlier sum (8)](the-first-bit-at-the-cap-with-public-signs.md#summing-up-to-the-one-bit-bound) with its original parameter $t_0=3/4$ and $k_0=\lfloor t_0/(MH)\rfloor$. Its first error has

~~~math
           ML+k_0(L-h)\ge Lm+(t_0-L)(m-M)-O(1),
           \qquad 1/(k_0H)\ll m.
~~~

This part thus costs $O(W(H)m^{-10(t_0-L)})$ by geometric summation. The other two errors in that sum have exponential savings relative to $W(H)$, by the two strict arithmetic-geometric mean estimates there. In particular both tails together cost $O(W(H)m^{-1/2})$.

In the window the last two errors in (6) are negligible even after multiplication by $2^{m-M}\le m^{10L}$. For the first one write $s=s(H)=m-1/2+O(1/m)$. Then

~~~math
 \begin{aligned}
          k|L-h|&=kMH\frac{M+s+1}{2M}|M-s|
                       \ge(\tfrac12\ln m-6)|M-s|,
 \\ \sum_{|M-m|\le 10\ln m}2^{m-M}\ln(1+e^{-k|L-h|})
                &\ll m^{-\rho/2}.
 \end{aligned}
~~~

The first line uses $kMH\ge t-MH$ and $(M+s+1)/(2M)=1+O(\ln m/m)$. For the second, use $\ln(1+v)\le v$ and sum geometric series starting at the two integers bracketing $s$. Each initial distance is at least $\rho$ and at most one. Since $1/(kH)\ll m/\ln m$ in the window, (8) follows.

Finally if uniform growth fails, the [ordinary growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) and [removal of torsion quotients](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) give units $\alpha$ with $H_0=\ln M(\alpha)\to0$ and no quotient of distinct conjugates a root of unity. Choose $\beta=\alpha^j$ with

~~~math
              H_0^{-1/2}\le j\le 2H_0^{-1/2},\qquad H=jH_0.
~~~

This preserves the condition on conjugates. The values $s(jH_0)$ decrease through an interval of length $\asymp H_0^{-1/4}$ with steps $O(H_0^{1/4})$ by the mean value theorem. Thus we may choose $j$ with $s(H)$ within $O(H_0^{1/4})=O(1/m)$ of a half-integer. Then $\rho=1/2-O(1/m)$ and $m^{-\rho/2}\ll m^{-1/4}\asymp a^{1/8}$. Apply (8) at all sufficiently large bit lengths for each such fixed $\beta$. Assign successively increasing bit-length thresholds to these units and use the last one whose threshold has been reached. This proves (1).
