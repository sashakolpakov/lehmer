# Which multiplicative returns cost a power in a shrinking Fourier annulus

At an odd prime $p$ let $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$ and $g(u)=-\log|\cos\pi u|$. For $h\in\mathbb F_p$ set

```math
    L_x(h)=\sum_{i=0}^{n-1}g(hx^i/p),\qquad
    A_x=\{h:a\log p\le L_x(h)\le a\log p+n^{-b}\}.
```

All tests use the full length $n$ at the indicated frequency. Let $`a_*=1-1/(2\log2)`$ and fix $`a_*<a<1`$. Write $m(s)=\int_0^1 e^{-sg}$, choose the unique $s=s_a\in(0,2)$ with $-(\log m)'(s)=a\log2$, and put $I(a)=-\log_2 m(s)-as$. The original single-band result gives the exponent $1-I(a)$ at each sufficiently large prime outside a power-saving exceptional set of multipliers. The following two estimates describe returns to the same band. [Single-band theorem and its independent-coordinate comparison](the-typical-number-of-frequencies-in-the-prescribed-annulus-at-every-prime.md)

1. Fix an integer $d\ge2$ and $b>0$. There are $\kappa,c>0$ such that outside $O(p^{1-c})$ multipliers, simultaneously for all integers $|j|\le\kappa n$,

   ```math
         \#\{h:h\in A_x,\ d x^j h\in A_x\}\le p^{1-I(a)-c}.          \tag{1}
   ```

   The same estimate holds with $d^{-1}$ modulo $p$ in place of $d$.

2. Fix $b,c_1>0$ with $b+c_1<1$. Given any $\delta>0$, there is $\zeta>0$ such that outside $O(p^{1-\zeta})$ multipliers,

   ```math
      p^{1-I(a)-\delta}\le
      \#\{h:x^j h\in A_x\text{ for every }0\le j\le\lfloor n^{c_1}\rfloor\}
                  \le p^{1-I(a)+\delta}.                              \tag{2}
   ```

   This also gives the single-band exponent for every $0<b<1$. At $a=1/2$, $1-I(a)=0.842577439630\ldots$. The exceptional sets are counted separately at each prime, with constants depending on the fixed parameters. No order restriction is used.

## A test for a short arithmetic dilation

Let $f_s=e^{-sg}$ and denote its real, even Fourier coefficients by $b_k$. They are all nonzero. Their recurrence $(s+2k+2)b_{k+1}=(s-2k)b_k$ for $k\ge0$ shows that $b_k$ has sign $(-1)^{k+1}$ for $k\ge1$, that $|b_k|$ strictly decreases for $k\ge0$, and that $|b_k|\asymp_s(1+|k|)^{-1-s}$. Let $\mathbb E_s$ be expectation against density $f_s/b_0$ on the circle. The loss at the dilated coordinate has mean

```math
     \mathbb E_s g(du)=\log 2+
               \sum_{k\ge1}\frac{(-1)^k b_{kd}}{k b_0}
                       >\mathbb E_s g(u)=a\log2.                      \tag{3}
```

The series follows by pairing the $L^2$ Fourier series of $g$ with $f_s$. For odd $d\ge3$ every correction term is negative and has smaller magnitude than at $d=1$. For even $d$ the correction is alternating with strictly decreasing magnitudes and positive first term. At $d=1$ it is negative. [Coefficient recurrence and Wiener norm](the-typical-number-of-frequencies-in-the-prescribed-annulus-at-every-prime.md#a-comparison-with-independent-coordinates)

The even trigonometric polynomials $P_N(u)=\tfrac12\sum_{k=1}^N\sin^{2k}(\pi d u)/k$ increase to $g(du)$. Fix one $P=P_N$ with $B=\mathbb E_s P>a\log2$. For each fixed sufficiently small $t>0$, put $F=f_s(1-tP)>0$ away from the cosine zero. The Fourier coefficient of $f_sP$ at $k$ is $O_{s,P}(|b_k|)$ uniformly in $k$, because $P$ has finite spectrum and every bounded translate of $|b_k|$ is $O(|b_k|)$. Consequently the coefficients of $F$ have the same signs as $b_k$, including at zero. Evaluation at $1/2$, where $F$ vanishes, now gives the exact equality

```math
     \sum_{k\in\mathbb Z}|\widehat F(k)|=2\widehat F(0),
             \qquad \widehat F(0)=m(s)(1-tB).
```

This equality also holds for $f_s$. On the grid, aliasing bounds the discrete Wiener norms by their circle values, and the grid means differ from the circle means by $O_{s,P}(p^{-1-s})$.

For $|j|<n$, use $F$ at the $n-|j|$ exponents common to $[0,n)$ and $[j,j+n)$, and $f_s$ on the other $|j|$ exponents of the first interval. If $h,d x^j h\in A_x$, then $L_x(h)\le a\log p+n^{-b}$, and the sum of $P(hx^i/p)$ over the common exponents is at most $a\log p+n^{-b}$, since $0\le P(u)\le g(du)$. The product of the test weights is therefore at least

```math
        \exp\big(-(s+t)(a\log p+n^{-b})-O_P(nt^2)\big)
```

by $\log(1-tP)\ge-tP-O_P(t^2)$. Averaged over $x,h$, that product is $O(n)m(s)^n(1-tB)^{n-|j|}$. Indeed the nonconstant frequency tuples are nonzero polynomials modulo $p$ of degree less than $n$ and have fewer than $n$ roots. Their absolute contribution is at most $n/(p-1)$ times the product of the grid Wiener norms. Here $2^n/p\le2$. The gain in the exponent per site over the single-band first-moment upper bound is at least

```math
        t\big[(1-|j|/n)B-a\log2\big]-O_P(t^2).
```

Choose $\kappa$ small enough that the bracket is positive uniformly for $|j|\le\kappa n$, then take $t$ small. Markov's inequality and the $O(n)$ choices of $j$ give (1) on decreasing $c$. Exchanging the two frequencies replaces $dx^j$ by $d^{-1}x^{-j}$. For $a=1/2,d=2$ even $P_2$ suffices. Its mean is $11/32-3b_2/(8b_0)+b_4/(32b_0)=0.36991\ldots$, exceeding $(\log2)/2=0.34657\ldots$.

## Preparing a long run of shifts by the multiplier

Put $M=\lfloor n^{c_1}\rfloor$, $e=n^{-b}/(4M)$ and $R=\lfloor n^\lambda\rfloor$ with $b+c_1<\lambda<1$. We use a path of at most $R$ shifts to locate the run. Fix $A>0$. On each of the first $R$ sites use a nonnegative smooth bump bounded by one, requiring $g\in[A,A+e/8]$ on a fixed positive local branch of $g$. At each of the $R$ sites immediately after the original word require $g\in[A+e/2,A+5e/8]$. Take the bumps equal to one on the middle third of their intervals. Their individual grid means are $\asymp e$, and their Wiener norms are polynomial in $n$ by scaling smooth functions on this branch. At all starts with positive bump product the successive increments of $L_x$ lie in $[3e/8,5e/8]$, since each shift deletes one initial reading and adds one final reading.

Let $F_v=e^{-vg}+\eta$ on the first $n$ sites with $\eta>0$ small and fixed. Multiply by the $2R$ bumps just described to give the full weight $W$. The independent reference takes $n+R$ independent uniform grid coordinates before weighting. Denote its normalized weighted expectation by $`\mathbb E_*`$ and its normalizing mass by $Z$. With $v$ in a fixed small compact neighborhood of $s_a$ (enlarged slightly to include its perturbation below), every unaffected site has Wiener-norm to grid-mean ratio at most $2-c_\eta$ for a fixed $c_\eta>0$. All altered and extra sites together cost $\exp(O(R\log n))=\exp(o(n))$ in these ratios. [Positive weights, their entropy and the shift construction](the-typical-number-of-frequencies-in-the-prescribed-annulus-at-every-prime.md#the-positive-weight-and-its-entropy-cost)

Use the smoothed loss

```math
     g_r(u)=\log2-\log|1+r e^{2\pi i u}|,\qquad r=1-n^{-8},
      \qquad S=\sum_{i\lt n}g_r(u_i).
```

Its grid Wiener norm is $O(\log n)$, by the circle Fourier series with absolute coefficients $r^{|k|}/(2|k|)$ away from zero. It obeys $0\le g_r\le g-\tfrac12\log r$, from $|1+r e^{2\pi i u}|^2=(1-r)^2+r|1+e^{2\pi i u}|^2$. On the odd grid the first three moments of $g$ are bounded uniformly, with uniformly integrable tails, by ordering the distances from $1/2$. Also $|g-g_r|=O(n^{-4})$ when the distance from $1/2$ exceeds $n^{-4}$, by comparing $1+r e^{2\pi i u}$ and $1+e^{2\pi i u}$.

Write $q_{v,\eta}=F_v/(m(v)+\eta)$ on the circle and let $v_\eta$ near $s_a$ solve $\int q_{v_\eta,\eta}g=a\log2$. This solution exists for sufficiently small $\eta$, since the derivative of that mean converges locally uniformly to the negative variance under $f_v/m(v)$ as $\eta\downarrow0$. The cost $D_\eta=\int q_{v_\eta,\eta}\log q_{v_\eta,\eta}$ tends to $I(a)\log2$. Fix $\eta$ so that $|D_\eta-I(a)\log2|<\delta\log2/4$. For any fixed constant $B_0>0$ to be specified, choose $v=v_p\to v_\eta$ so that

```math
                    \mathbb E_*S=a\log p-2B_0\log n.                 \tag{4}
```

The mean per unaffected site converges uniformly in $v$ to $\int q_{v,\eta}g$ by uniform integrability and local uniform convergence off $1/2$. The $o(n)$ altered original sites have bounded losses. Continuity and the strict local derivative of the limit yield the required $v_p$. The variance $`\sigma^2=\mathop{\mathrm{Var}}_* S`$ is $\asymp n$. All sites in $S$ have bounded absolute third moments under the independent tilt, since the bumps are away from the singularity and $F_v$ is bounded above and below. The lower variance bound follows from the nonconstant limiting loss at the unaffected sites.

## Comparing a logarithmic-width interval with the independent model

Set $r_n=c_0/\log n$ with $c_0>0$ sufficiently small in terms of the fixed Wiener slack. The following comparison holds outside $O(p^{1-\zeta})$ multipliers for some $c',\zeta>0$,

```math
  \sup_{|z|\le r_n}\left|
     \mathbb E_h[W e^{zS}]- Z\mathbb E_*e^{zS}\right|
                               \le Z e^{-c'n}.                        \tag{5}
```

Here the actual word always substitutes $u_i=h x^i/p$. To justify the supremum, let $H_i$ denote an unperturbed grid weight at a single site, including any bump there. For each original site the sum of coefficientwise upper bounds for the Fourier expansion of $H_i e^{zg_r}$, uniform in that disk, is at most $`\|H_i\|_A\exp(r_n\|g_r\|_A)`$. Expand the exponential into its power series and majorize each grid convolution by the convolution of the absolute coefficient lists. The remaining sites carry only their bump. After subtracting the independent product, the nonzero frequency tuples each give a polynomial of degree below $n+R$, with at most $n+R$ roots. Taking absolute values before summation bounds the average supremum relative to $Z$ by

```math
    \frac{n+R}{p-1}(2-c_\eta)^{n-O(R)}
                       \exp(O(R\log n)+O(c_0 n)).
```

This decays exponentially for $c_0$ small. Markov gives (5), including its value at zero. For real $|u|\le r_n$, the characteristic functions of $S$ in the actual and reference normalized weighted laws then differ by $O(e^{-c'n})$, since $`|\mathbb E_* e^{iuS}|\le1`$.

Normalize both distributions by the reference centering in (4) and by $\sigma$. The distribution function of the actual normalized $S$ differs uniformly from the standard normal one by $O(\log n/\sqrt n)$. Indeed use Esseen's smoothing inequality with cutoff $T=r_n\sigma$. For the independent law, on $|t|\le T$ a third-order characteristic-function estimate gives

```math
  \left|\phi_*(t)-e^{-t^2/2}\right|
       \ll \frac{|t|^3}{\sqrt n}e^{-c t^2}.
```

The centered summands are independent with uniformly bounded third absolute moments, so the logarithm of their product at $t/\sigma$ is $-t^2/2+O(|t|^3/\sqrt n)$. The error in the exponent is $o(t^2)$ on this interval. For the actual law use (5) for $e^{-c'n/2}\le|t|\le T$. At smaller $|t|$, the difference of the two characteristic functions is $O(|t|\sqrt n\log n)$ since both normalized variables are bounded by $O(\sqrt n\log n)$ and their characteristic functions agree at zero. Hence the smoothing integral of the extra difference divided by $|t|$ is exponentially small. The independent term costs $O(n^{-1/2})$ and the cutoff costs $O(1/T)$. These constants can be chosen uniformly over $v_p$ in the fixed compact neighborhood and consequently before fixing $B_0$.

Take $B_0$ sufficiently large. The interval $`|S-\mathbb E_*S|\le B_0\log n`$ has normalized weighted probability $\gg\log n/\sqrt n$: its normal probability has leading order $B_0\log n/\sqrt n$ and dominates the two endpoint errors. To replace $S$ by $L_x$, discard starts for which any of the first $n$ coordinates is within $n^{-4}$ of $1/2$. Their reference weighted probability is $O(n^{-3})$ by the grid marginal bound at each unaffected site, and the affected sites lie outside the arc. Inserting its indicator at one site costs $O(\log p)$ in Wiener norm by the geometric series. Summing the $n$ transfer errors therefore costs $Ze^{-c'n}$ outside a possibly larger exceptional set of the same claimed order, by the comparison at $z=0$. On the remaining starts $|L_x-S|=O(n^{-3})$.

For unweighting also put $T_0=\sum_{i<n}\log F_v(u_i)$. Its reference mean is $n\int q_{v_\eta,\eta}\log F_{v_\eta}+o(n)$, its variance is $O(n)$ and $\log Z=n\log(m(v_\eta)+\eta)+o(n)$, including the $O(R\log n)$ cost of the bumps. Inserting one or two bounded-variation factors $\log F_v$ into the root comparison transfers the first two moments to exponential accuracy outside the same type of exceptional set. Each insertion has grid Wiener norm $O(1+\log p)$ by summation by parts. Chebyshev bounds the weighted probability of $`T_0>\mathbb E_* T_0+n^{3/4}`$ by $O(n^{-1/2})$. Thus the preceding interval still contains $\gg\log n/\sqrt n$ of the weighted probability after both deletions. Since $W\le e^{T_0}$, the number of surviving starts is at least $p\exp[-nD_\eta-o(n)]$. [Moment insertion and entropy unweighting](the-typical-number-of-frequencies-in-the-prescribed-annulus-at-every-prime.md#transferring-the-loss-and-the-number-of-starting-points)

These starts lie below $a\log p$ and within $4B_0\log n$ of it. Each path first crosses the target within $O((\log n)/e)$ steps, which is $o(R)$ by the choice of $\lambda$. The crossing overshoots by at most $5e/8$. The next $M$ steps add at most $5Me/8$, so the crossing and all $M$ successors lie in the required interval of width $n^{-b}$. These steps fit within the prescribed $R$ increments. The shifted starting frequency of the run has at most $R+1$ preimages. This proves the lower bound of (2). Its upper bound follows from the unmodified single-band Markov estimate, which uses only the lower amplitude threshold and holds for every $b>0$. [Single-band moment upper bound](the-typical-number-of-frequencies-in-the-prescribed-annulus-at-every-prime.md#a-comparison-with-independent-coordinates)

## How narrow the band can be for a prescribed run length

More generally, replace $n^{-b}$ by $0<w_n\le1$ and prescribe an integer $M_n\ge1$ of successive shifts. The same generic lower and upper exponents hold whenever

```math
                 \frac{n w_n}{M_n(\log n)^2}\longrightarrow\infty .
```

Take $e=w_n/(4M_n)$ and $R=\lfloor\sqrt{n/e}\rfloor$. Then $R\log n=o(n)$, $Re/\log n\to\infty$ and $M_n=o(R)$. The individual bump costs stay polynomial since $1/e\le n$ eventually. These are exactly the bounds used to transfer the logarithmic interval and leave room for all successors. For example a single prescribed annulus of width $(\log n)^3/n$ has the same typical exponent as in (2).

There is also a conditional obstruction at exceptional multipliers. If Lehmer's conjecture fails, fix $0<a<1$, $b,c_1>0$ with $b+c_1<1$, and any $\delta>0$. On a positive proportion of primes in each sufficiently large dyad there is an eligible multiplier whose count of complete runs on the left of (2) exceeds $p^{1-\delta}$. Use the radical construction at increment scale $e=n^{-b}/(4\lfloor n^{c_1}\rfloor)$, for which $ne/\log n\to\infty$. Its tilted comparison puts sufficiently many starts below the target at loss distance between fixed positive multiples of $Re$, with upper multiple $3/16$, and forces every one of the first $R$ increments to lie in $[3e/8,5e/8]$. Thus the crossing occurs by $R/2+1$, and $Re\to\infty$ leaves the required successors. The construction simultaneously gives subpower counts at fixed amplitude thresholds for all strides $j=o(n)$ at those marks. The conditional statement concerns selected multipliers. Estimate (2) concerns the bulk of multipliers at every prime. [Radical construction at the required increment scale](a-single-shrinking-annulus-for-the-binary-sum-problem-in-a-prime-field.md#thinner-prescribed-intervals) · [Simultaneous stride bounds at the selected marks](how-far-a-slow-binary-multiplier-can-hide-its-large-fourier-amplitudes.md)

## Consecutive doublings at an arbitrary multiplier

For every odd prime and every $x\ne0$ there is an order-free upper bound for long runs under arithmetic doubling. Fix $0<t<1$ and let $D,L_0>0$ with $D$ an integer. Then

```math
  \#\{h\ne0:L_x(2^k h)\le L_0\ (0\le k\lt D)\}
         \ll_t p\exp[-tD(\log2-L_0/n)].                              \tag{6}
```

Indeed $\prod_{k<D}|\cos(2^k\pi u)|=|\sin(2^D\pi u)|/(2^D|\sin\pi u|)$. Multiplying over the sites shows that a run forces $\sum_{i<n}-\log|\sin(\pi hx^i/p)|\ge D(n\log2-L_0)$. Hölder bounds the mean over nonzero $h$ of the exponential of $t/n$ times that sum by the grid mean of $|\sin(\pi h/p)|^{-t}$, uniformly bounded for $t<1$ by comparison with $p^{t-1}\sum_{k\le p/2} k^{-t}$. Markov proves (6). In particular $D\asymp\log p$ and $L_0\le a\log p+1$ for fixed $a<1$ give a power saving at every multiplier. The bound concerns frequencies returning at every doubling in the stated run. A large isolated annular population alone does not supply such a run.
