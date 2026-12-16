# Reading a square-root window of cyclotomic resultants from the local modular forms

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit $\alpha$. Write $d=\deg P$, $H=\ln M(P)$ and $c_m=\ln|\operatorname{Res}(P,\Phi_m)|$, where $\Phi_m$ is the $m$th cyclotomic polynomial. All $c_m$ are nonnegative. With $D=\sqrt{d\ln d}$ define

~~~math
                       A(T)=\sum_{1\le m\le T}\frac{c_m}{m}.
~~~

**Every sequence with $H\to0$ satisfies $A(CD)=o(D)$ for every fixed $C>0$.** The following quantitative version applies to all sequences of degrees tending to infinity. If $T/D\to t\ge0$ and $\liminf A(T)/D\ge a>0$, then

~~~math
                  \liminf H\ \ge\ \frac{3a^2}{4at+2}.                  \tag{1}
~~~

For example, in any window $T=o(D)$, a lower limit for $A(T)/D$ strictly greater than $\sqrt{2\ln\tau/3}=0.3289960\ldots$ rules out a strict Graeffe-score improvement in all sufficiently large degrees of that family. Here $\tau=1.1762808\ldots$ is the degree-ten benchmark. The same bounds hold if only a selected part of the prime factorization of each resultant is known.

## Reading the nonnegative weights

For a prime $\ell$, let $R_n=|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^n-1)|$, $V_\ell(n)=v_\ell(R_n)$ and $a_{\ell,m}=v_\ell(|\operatorname{Res}(P,\Phi_m)|)$. The previously constructed meromorphic modular form of weight $12d$ has a finite discriminant quotient

~~~math
 \mathcal F_{\ell,P}(z)=\prod_t\Delta(tz)^{b_{\ell,t}},\qquad
 b_{\ell,t}=a_{\ell,t}-\mathbf1_{\ell\mid t}a_{\ell,t/\ell}.
~~~

Thus $a_{\ell,m}=\sum_{j=0}^{v_\ell(m)}b_{\ell,m/\ell^j}$ and $c_m=\sum_\ell a_{\ell,m}\ln\ell$. The first $T$ normalized Fourier coefficients of the form suffice to read its $a_{\ell,m}$ through $T$. Indeed, remove its leading monomial. Its Euler exponents are $24\sum_{t\mid n}b_{\ell,t}$ and are determined successively through the same degree by formal power-series division. Ordinary divisor inversion then gives $b_{\ell,t}$. Neither the finite level nor all its prime-power divisors have to fit in the observation window. [Local modular form and the least-level formula](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#the-finite-discriminant-quotient)

There is also a coefficient formula using $L_\ell(q)=\sum_{n\ge1}V_\ell(n)q^n$. Factoring $T^n-1$ gives $V_\ell(n)=\sum_{m\mid n}a_{\ell,m}$, whence the exact dilation equation

~~~math
           L_\ell(q)-L_\ell(q^\ell)=
                         \sum_t b_{\ell,t}\frac{q^t}{1-q^t}.
~~~

The right-hand side is rational and has zero constant term. The equation therefore recovers the unique solution of zero constant term degree by degree. In the bound below, the contribution of $\ell$ through width $J-1$ is exactly $\ln\ell$ times the single coefficient $[q^{J-1}]L_\ell(q)/(1-q)^2$.

## The finite inequality

Choose finitely supported real weights $0\le w_m\le c_m$. In particular one may choose or discard prime powers separately at each index. Put

~~~math
               A=\sum_m w_m/m,\qquad B=\sum_m w_m .
~~~

For every integer $J\ge2$,

~~~math
            (J^2-1)H\ \ge\ 3\big(JA-B-d\ln J\big).                    \tag{2}
~~~

To prove it, use $V_J(Z)=\prod_{k=1}^{J-1}(1-Z^k)^{J-k}$, of degree $J(J^2-1)/6$. On $|Z|=1$, its absolute value equals that of the Vandermonde determinant on $1,Z,\ldots,Z^{J-1}$. Each row has length $\sqrt J$, so Hadamard gives $|V_J(Z)|\le J^{J/2}$. Apply the maximum principle in the disk to the polynomial and to its reversal. Multiplying the bound over the conjugates gives

~~~math
        \sum_{k=1}^{J-1}(J-k)\ln R_k
              \le \frac{J(J^2-1)}6H+\frac{dJ}2\ln J .                \tag{3}
~~~

On the other hand, $\ln R_k=\sum_{m\mid k}c_m$. The left side of (3) is $\sum_m c_m K_J(m)$ with $K_J(m)=\sum_{i\ge1}(J-im)_+$. Writing $\theta=\{J/m\}$ gives

~~~math
            K_J(m)=\frac{J^2}{2m}-\frac J2+
                                      \frac m2\,\theta(1-\theta).
~~~

This identity includes $m\ge J$. Nonnegativity of $K_J$ permits replacing $c_m$ by $w_m$. Dropping the last, nonnegative term now proves (2). The earlier least-level bound used this same determinant with the entire local degree contributed at multiples of the level. The partial weights above also retain the contribution of a single index below that level and can pool those contributions across primes. [Earlier least-level sum](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#a-level-bound-that-excludes-a-first-drop) · [Earlier Vandermonde bound for one residue order](../2026-12-15/a-measure-bound-from-two-coefficients-of-the-parity-kernel-form.md#an-order-carrying-only-part-of-the-degree)

For a finite test, fix any integer $T\ge1$ and $J>T$. If

~~~math
           A(T)>\frac{(J^2-1)\ln\tau/3+d\ln J}{J-T},                 \tag{4}
~~~

then $H>\ln\tau$, since $B\le T A(T)$ for the stated window. At $d\ge20$, $2^d\|P^{[j]}\|_1\ge 2^d e^{jH}$ for every width $j\ge1$, while the degree-ten benchmark has score at most $2^{20}\tau^j$. Thus (4) excludes this competitor at every width, including before an asymptotic comparison of the scores would apply. Positive partial weights meeting (4) suffice by the same proof. [Score inequalities for each powered polynomial](the-width-of-the-first-drop-for-units-of-small-measure.md#the-first-and-last-comparisons)

## Optimizing the window

More generally suppose $\liminf A/D\ge a>0$ and $\limsup (B/A)/D\le t<\infty$. The number $B/A$ is the mean index with weights $w_m/m$, so a few large indices are allowed. For any fixed $s>t$, take $J=\lceil sD\rceil$. Then $d\ln J/D^2\to1/2$. In (2) the positive first term is $A(J-B/A)$, giving

~~~math
             \liminf H\ge \frac{3}{s^2}\big(a(s-t)-1/2\big).
~~~

The maximum occurs at $s=2t+1/a$ and gives (1). Weights in a window of length $T$ satisfy $B/A\le T$ whenever $A>0$. If $H\to0$, bounded-degree finiteness forces $d\to\infty$. Any subsequence with $A(CD)\ge aD$ would contradict (1). For all $T\ge1$ and $0<H\le1$ the same inequality gives the uniform bound

~~~math
             A(T)\ll HT+\sqrt{dH\ln(2d/H)} .                         \tag{5}
~~~

Take $J$ to be the larger of $2T$ (rounded up) and $J_0=\lceil\sqrt{d\ln(2d/H)/H}\rceil$, increasing $J_0$ to at least three. Equation (2) gives $A(T)\le(2/3)HJ+2d\ln J/J$. The last ratio decreases for $J\ge3$, and $\ln J_0\ll\ln(2d/H)$. This proves (5). Voutier's $H>2/\ln^3(3d)$ gives $\ln(2d/H)\sim\ln d$ when $d\to\infty$ and $H\le1$. Even for some cutoffs below $D$, (5) forces $A(T)/T\to0$ whenever $H\to0$ and $T/\sqrt{dH\ln d}\to\infty$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The bound supplies a necessary condition on candidate modular coefficients. A degree-uniform positive lower bound for this weighted sum at the indicated scale would still be required to deduce a Mahler-measure gap this way.

## How close the resultant series is to a level-two Eisenstein series

There is a two-sided comparison at a single height determined by the degree. It applies to each competitor before taking any minimum. For $t>0$ put

~~~math
 f_t(n)=\frac1{e^{nt}+1},\qquad
 Z(t)=\sum_{n\ge1}n f_t(n),\qquad
 Q_P(t)=\frac{\sum_{n\ge1}f_t(n)\ln R_n}{Z(t)} .
~~~

The numerator uses the original positive integers $R_n$, so it can also be assembled from the local forms by $\ln R_n=\sum_\ell V_\ell(n)\ln\ell$. For $z=it/(2\pi)$ the denominator is the nonconstant part of a weight-two Eisenstein series on $\Gamma_0(2)$, given by

~~~math
                     Z(t)=\frac{2E_2(2z)-E_2(z)-1}{24}.
~~~

Indeed $q^n/(1+q^n)=q^n/(1-q^n)-2q^{2n}/(1-q^{2n})$ for $q=e^{-t}$. Fix $u>0$ and a ceiling $B>0$. Uniformly as $d\to\infty$ among competitors with $0<H\le B$,

~~~math
 \left(1-\frac{6u\ln2}{\pi^2}-o_{B,u}(1)\right) H
                 \le Q_P(u/d)\le H+O_u\!\left(\frac{\ln d}{d}\right).       \tag{6}
~~~

In particular at $u=1/50$ the ratio $Q_P(1/(50d))/H$ lies between $0.99$ and $1.01$ for all sufficiently large degrees, even along a hypothetical sequence with $H\to0$. At $u=1$ the lower factor is still greater than $0.57$ for large degrees. Thus a positive uniform lower bound for $Q_P(1/d)$ among all sufficiently large-degree competitors with $H\le1$ is equivalent to a positive Mahler-measure gap. The denominator and the comparison constants are specified independently of any winning polynomial. [Level-two Eisenstein series and its Fourier expansion](https://wstein.org/books/modform/modform/eisenstein.html)

For the upper bound let $D_J=f_t(J-1)-2f_t(J)+f_t(J+1)$ for $J\ge2$. The function $1/(1+e^x)$ is convex on $x>0$, and its second derivative is bounded above by $e^{-x}$ there. Hence $0\le D_J\le t^2 e^{-t(J-1)}$. Telescoping gives $f_t(n)=\sum_{J>n}(J-n)D_J$. Multiply (3) by $D_J$ and sum. The coefficient of $H$ is exactly $Z(t)$ since $\sum_{n<J}(J-n)n=J(J^2-1)/6$. For $0<t\le1$ this yields

~~~math
  0\le\sum_n f_t(n)\ln R_n\le H Z(t)+\frac d2\sum_{J\ge2}J\ln J\,D_J
                               \le H Z(t)+O\big(d\ln(2/t)\big).
~~~

The last sum is bounded by splitting at $J=1/t$ and summing the exponentially decaying dyadic tails. The bounded-variation Riemann sum for $x/(e^x+1)$ gives $Z(t)=\pi^2/(12t^2)+O(t^{-1})$ as $t\downarrow0$. Its integral is $\sum_{k\ge1}(-1)^{k-1}/k^2=\pi^2/12$. This proves the upper estimate without a ceiling on $H$.

For the lower bound write $K_t(m)=\sum_{r\ge1}f_t(mr)$. This is decreasing in $m$ and is bounded by $(\ln2)/(tm)$ by integral comparison. Let $N=d^2$. The cyclotomic resultant estimate (4) in the linked note gives a single set $\mathcal J$ of at most $d/2+2$ orders such that, for every $1\le v\le N$,

~~~math
 \left|\sum_{m\le v,\ m\notin\mathcal J}(c_m-H\varphi(m))\right|
               \ll_B v\sqrt d\ln(3d(N+1)).
~~~

Indeed $\varphi(m)\le N$ throughout and the total degree of the cyclotomic factors up to $v$ is at most $v^2$. Partial summation against $K_t$ bounds the weighted discrepancy on these unmarked indices by $O_B(\sqrt d\ln(3d(N+1))\sum_{m\le N}K_t(m))$. This is $O_B(t^{-1}\sqrt d\ln^2(3d))$. On the marked indices use $c_m\ge0$. Their total possible deficit is at most $H(d/2+2)(\ln2)/t$, since $\varphi(m)\le m$. The reference tail beyond $N$ is bounded by $H\sum_{n>N} n f_t(n)$, using $\sum_{m\mid n}\varphi(m)=n$. It is exponentially small in $d$ up to a polynomial factor for $t=u/d$. The actual tail is nonnegative. Finally $\sum_n f_t(n)\ln R_n=\sum_m c_m K_t(m)$. Dividing by $Z(t)$ proves the claimed lower estimate with additive error $O_{B,u}(\ln^2(3d)/\sqrt d)$. This error is $o(H)$ uniformly by the degree-height lower bound. [Simultaneous estimate for subsets of cyclotomic orders](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders) · [Voutier's height estimate](https://arxiv.org/abs/1211.3110)

The fixed-height test leaves a specific arithmetic question. Prove that the positive sum $\sum_{n\ge1}\ln|N(\alpha^n-1)|/(e^{n/d}+1)$ is at least $c d^2$ for some absolute $c>0$ in all sufficiently large degrees with $H\le1$. Estimate (6) proves both implications between this assertion and the gap. Exact transformation of the reference Eisenstein series gives its normalization, while the positive constant for the arithmetic numerator remains unknown.

## A finite window with one-percent relative error

Both sums in $Q_P(u/d)$ may instead be stopped at $L=\lfloor Cd\rfloor$, with fixed $C,u>0$. Denote their ratio by $Q_{P,C}(u/d)$ and put $f(x)=1/(1+e^x)$. The two estimates in this case are

~~~math
 \left(1-\frac{\int_0^C f(ux)\,dx}{2\int_0^C x f(ux)\,dx}-o_{B,C,u}(1)\right)H
       \le Q_{P,C}(u/d)\le (1+o_{B,C,u}(1))H .                       \tag{7}
~~~

Indeed the new kernel $K(m)=\sum_{1\le r\le L/m}f(umr/d)$ is decreasing, and $mK(m)\le\int_0^L f(ux/d)\,dx$ by integral comparison. The denominator is $d^2\int_0^C x f(ux)\,dx+O_{C,u}(d)$. The previous partial summation proof gives the lower bound. For the upper bound the same cyclotomic subset estimate holds on *all* the orders in its one-sided direction, so summation against $K$ gives the upper error $O_{B,C,u}(\ln^2(3d)/\sqrt d)=o(H)$ after normalization.

For example, take $C=128$ and $u=1/1024$. The displayed loss fraction is at most $(1+e^{1/8})/256<0.009$, by bounding $f$ above by $1/2$ and below by $1/(1+e^{1/8})$ throughout the integral. Thus the first $128d$ cyclic resultants determine this finite ratio within one percent of $H$ throughout the bounded-measure family for sufficiently large $d$. More generally, at any fixed $C>1$ the loss fraction tends to $1/C<1$ as $u\downarrow0$. A single fixed window of that length, with a sufficiently small fixed $u$, therefore gives an equivalent uniform positivity question. The number of degrees in the original problem remains unbounded.

At the input degree itself the finite sum even admits an integer version. Put

~~~math
 B_d(P)=\prod_{n=1}^d R_n=\prod_{m=1}^d |\operatorname{Res}(P,\Phi_m)|^{\lfloor d/m\rfloor}.
~~~

Equivalently, with $E_d(X)=\prod_{n=1}^d(1-X^n)$ one has $B_d(P)=|\operatorname{Res}(P,E_d)|$. These are the first $d$ factors of the Euler product defining the Dedekind eta function. Writing $w=\beta/\max(1,|\beta|)^2$ for each conjugate $\beta$ of $\alpha$ gives the exact factorization $B_d(P)=M(P)^{d(d+1)/2}\prod_{\beta}|E_d(w)|$, by reflection in the unit circle. This identity uses a finite polynomial even for conjugates on the circle. [Dedekind eta product and transformation law](https://dlmf.nist.gov/27.14.iv)

Uniformly for $0<H\le B$ as $d\to\infty$,

~~~math
 \left(\frac19-o_B(1)\right) H
     \le \frac{2\ln B_d(P)}{d(d+1)}\le (1+o_B(1))H.                 \tag{8}
~~~

This is the $q\uparrow1$ limit of the finite ratio in (7) with $C=1$, for each fixed $d$. Take $K(m)=\lfloor d/m\rfloor$ directly. The positive reference sum is $\sum_{m\le d}\varphi(m)K(m)=d(d+1)/2$. The one-sided cyclotomic estimate again applies to every prefix and the two-sided estimate to every unmarked prefix. Partial summation costs $O_B(d^{3/2}\ln^2(3d))$ in either use, since $\sum K(m)\ll d\ln(2d)$. To estimate what the marks can remove, at most $d/3+O(1)$ integers through $d$ are coprime to six. All remaining integers have $\varphi(m)/m\le2/3$. Hence among any $d/2+2$ orders the sum of $\varphi(m)/m$ is at most $(4/9)d+O(1)$. Since $mK(m)\le d$, the marked part of the reference costs at most $(4/9)d^2+O(d)$. This leaves the stated $1/9$ after normalization, and the additive discrepancy is $o_B(H)$ after normalization by the degree-height bound.

Consequently the positive gap is equivalent to the existence of an absolute $c>0$ with $B_d(P)\ge \exp(c d^2)$ for every sufficiently large $d$ and every competitor with $H\le1$. A uniform lower bound on this explicitly specified integer product remains open. The estimates transfer between the two questions without selecting an unknown test width or a winning polynomial.

There is already an unconditional lower bound on that same integer. Combining (8) with Louboutin's asymptotic degree-height estimate gives

~~~math
 \ln B_d(P)\ge\left(\frac18-o_B(1)\right)d^2
                     \left(\frac{\ln\ln d}{\ln d}\right)^3.
~~~

Here $1/8=(1/2)(1/9)(9/4)$. The factor depending on $d$ still tends to zero. Moreover, for *every* fixed $u>0$ one has $\liminf Q_P(u/d)/H\ge 2u^2/(3\pi^2(1+e^u))>0$, by keeping just $n\le d$ in the numerator and applying (8). This also covers the heights where the first lower estimate in (6) gives no positive factor. [Louboutin's refinement, as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

The integer product can also be shortened. Fix $C>1/2$, set $L=\lfloor Cd\rfloor$ and let $A_0=\zeta(2)\zeta(3)/\zeta(6)$. Then

~~~math
 \left(\frac{(1-1/(2C))^2}{A_0}-o_{B,C}(1)\right)H
 \le \frac{2}{L(L+1)}\ln\prod_{n=1}^{L}R_n
 \le (1+o_{B,C}(1))H .                                                \tag{9}
~~~

At least $s\ge (C-1/2)d-O(1)$ orders up to $L$ are unmarked. Bateman's estimate $\#\{m:\varphi(m)\le v\}\sim A_0v$ implies that any $s$ distinct positive orders have total totient at least $(1/(2A_0)-o(1))s^2$, by summing the $s$ smallest totients with repetitions from distinct orders. Keep only the individual $c_m$ for these unmarked orders in the logarithm of the product. The simultaneous estimate gives their sum at least $H\sum\varphi(m)-O_{B,C}(d^{3/2}\ln d)$. For the upper bound use the one-sided estimate on all prefixes with kernel $\lfloor L/m\rfloor$ exactly as in (8). This proves (9). Thus even the product up to $\lfloor(1/2+\epsilon)d\rfloor$, for any single fixed $\epsilon>0$, is enough for an equivalent uniform positivity question. [Bateman, *The distribution of values of the Euler function*](https://doi.org/10.4064/aa-21-1-329-345)

There is full relative convergence when the fraction of conjugates on the unit circle tends to zero. Write $s(P)$ for their number. For each fixed $\epsilon>0$, all but $s(P)/2+o_\epsilon(d)$ of the positive orders satisfy $c_m\ge(1-\epsilon)\varphi(m)H$. At $t=u/d$ each exceptional order costs at most $H\ln2/t$ in the numerator of $Q_P$. With $s(P)=o(d)$ their combined cost is $o_{\epsilon,u}(d^2H)$. Take the lower limit, then let $\epsilon\downarrow0$ and use (6) on the upper side. This proves $Q_P(u/d)/H\to1$ for every fixed $u>0$ in that family. With $K(m)=\lfloor L/m\rfloor$, each exceptional order instead costs at most $HL$, which proves the same relative convergence for the integer product in (9) at every fixed $C>0$ in this family. [Uniform count of exceptional orders](../../research/lehmer-mahler-measure/only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md)
