# Removing the largest spacing ranks by rotating the capped density

The [spacing theorem](the-abel-sum-of-spacings-at-dyadic-ranks.md) allows deletion of the first ranks. An arithmetic argument allows us to discard **both ends at once**. The key is to apply integer resultants to the measure after imposing the density bound. This gives an estimate on the mean squared deviation of the angles from a regular grid relative to the Gram excess at the chosen width.

## A shorter range of ranks

Let $Q$ be the minimal polynomial of a nontorsion unit of degree $d$. Suppose no two distinct roots have quotient a root of unity. For the positive gap this restriction is available by [taking products within the classes of torsion quotients](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). Put
~~~math
       H=\ln M(Q)>0,\qquad U=H^{-1/3},\qquad L=\ln(1/H)
~~~
and suppose $H$ sufficiently small. Sort the angles in turns and take any one representative per equal block of ranks, as in [the square root test](the-abel-sum-of-spacings-at-dyadic-ranks.md#a-test-with-square-roots). Write $t_{i+N}=t_i+1$ and
~~~math
       u_{i,k}=\frac Nk(t_{i+k}-t_i),\qquad
       h_k=1-\frac1N\sum_{i=0}^{N-1}\sqrt{u_{i,k}} .
~~~
There are absolute constants $C,c,\beta>0$ such that for **every** $C d/U\le N\le d$ and every such choice,
~~~math
 \boxed{\displaystyle
     \sum_{\substack{k=2^j,\ j\ge0\\ c NU/d\le k\le N H^\beta}}k h_k
                             \gg NU/d .}                               \tag{1}
~~~
In particular, with all $d$ angles the only ranks needed lie between $cH^{-1/3}$ and $d H^\beta$. The upper endpoint is a vanishing fraction of the list. The exponent $\beta$ is absolute and the proof makes no attempt to optimize it. By (2) of the spacing theorem the generating function already satisfies
~~~math
                  \sum_{k\ge1}e^{-k/(NH^\beta)}h_k\gg NU/d .
~~~
We also give the corresponding truncation in the equivalent Abel criterion at the end. The upper bound needed to exclude this much spacing error remains open.

## Resultants after imposing the density bound

Write $\mu_f$ for the folded measure of mass $d$, with one Poisson probability measure at each root angle, of radius $\exp(-|\ln|\alpha||)$ for the root $\alpha$. Radius one denotes a point mass. Write $E(n)=D_Q(n)-nH$ where $D_Q(n)$ is the log volume of the first $n$ coefficient shifts. Define
~~~math
          V(t)=-\ln|2\sin\pi t|,\qquad
          \mathcal E(\nu)=\sum_{l\ge1}|\widehat\nu_l|^2/l .
~~~
For $b=n+d$ with $n/d$ sufficiently large we use a density $0\le\nu\le b$ of mass $d$ and a function $h\ge0$ with
~~~math
 \begin{aligned}
     V*(\mu_f-\nu)&=h-\bar h,\qquad \bar h=\int h,
     \\ E(n)&\le n\bar h+\mathcal E(\nu)/2\le E(n)+d/2,\qquad
             n\bar h\ll \mathcal E(\nu)/\ln(n/d).
 \end{aligned} \tag{2}
~~~
These are the [potential and component estimates (4)–(6)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). To take the limit from contracted roots, extract a weakly convergent subsequence of the bounded densities and a convergent subsequence of the bounded means. The potentials converge in $L^2$ by their uniformly square-summable Fourier majorant $O(d/l)$ and coefficient convergence. Thus the limiting $h$ is nonnegative. The energy of the densities converges since the tail above frequency $K$ is at most $bd/K$ by Parseval. This proves (2) including roots on the circle.

For a measure $\sigma$ let $B_t(\sigma)$ denote the double integral of $V(x-y-t)$ against two copies of $\sigma$. Write $c_q(l)$ for the Ramanujan sum over reduced numerators modulo $q$. For $q>1$ we have
~~~math
 \boxed{\displaystyle
    \sum_{l\ge1}\frac{|\widehat\nu_l|^2}{l}c_q(l)
       \le 2d(H+\bar h)\phi(q)-d\Lambda(q).}                           \tag{3}
~~~
Here $\Lambda(p^j)=\ln p$ for primes $p$ and $j\ge1$, and $\Lambda$ is zero elsewhere. Indeed summing $B_{a/q}(\mu_f)$ over reduced $a$ costs at most $2dH\phi(q)-d\Lambda(q)$ by the [rotated resultant argument](rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#the-arithmetic-inequalities). Explicitly, folding the two roots gives the potential $-\ln|1-e^{2\pi i a/q}\bar x_i x_j|$ with $x_i$ in the closed disk. The rotated root distance is at most the corresponding absolute value inside this log times the two factors $\max(1,|\alpha_i|)$ and $\max(1,|\alpha_j|)$. The product of off-diagonal distances over rotations is the modulus of a nonzero rational integer, and the diagonal product is $\exp(d\Lambda(q))$.

Replacing either input $\mu_f$ by $\nu$ increases the pairing by at most $d\bar h$ by (2). For point masses this uses $`V*(\mu_f-\nu)\ge-\bar h`$ at each point. The convolution with $\nu$ is continuous by boundedness and $L^1$ translation continuity of $V$. The folded potential is continuous except for upward logarithmic singularities, so the almost everywhere inequality holds everywhere. This proves (3) by the absolutely convergent Fourier series of $B_t(\nu)$.


## A bound for the low frequencies

Set $A=\mathcal E(\nu)>0$ and $\delta=2d(H+\bar h)$. Take any integer $X\ge4$ with $\delta X^2\le A$. We show
~~~math
              \sum_{l\ge1}\frac{|\widehat\nu_l|^2}{l^2}
                         \ll \frac{A}{\ln X}.                          \tag{4}
~~~
Give $l\ge1$ probability $p_l=|\widehat\nu_l|^2/(lA)$. For every real polynomial in Ramanujan sums $F(l)=\sum_{q\le X} a_q c_q(l)$, the [square comparison (7)](rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#comparing-squares-of-divisor-tests) gives
~~~math
                    \sum_l p_l F(l)^2\le4\sum_{q\le X}\phi(q)a_q^2.
~~~
Its proof uses only (3) without the negative term. For nonnegative coefficients the products expand with nonnegative coefficients, and the extra cost is at most $\delta F(0)^2/A$. Cauchy–Schwarz and $\sum_{q\le X}\phi(q)\le X^2$ absorb this. Splitting the signs costs the other factor two.

For fixed $k\le\sqrt X$ choose $a_q=c_q(k)/\phi(q)$. The right hand side is $4F(k)$, so $p_k\le4/F(k)$. Restricting to $q=km$ with $m$ squarefree and coprime to $k$ gives
~~~math
       F(k)\ge\phi(k)\sum_{\substack{m\le\sqrt X\\(m,k)=1
                                    \\ m\ {\rm squarefree}}}1/\phi(m)
               \gg \frac{\phi(k)^2}{k}\ln X.
~~~
Indeed $c_{km}(k)=\phi(k)c_m(1)$ by the Chinese remainder theorem. For the last inequality group the harmonic sum through $\sqrt X$ by the product $m$ of the distinct prime factors outside $k$. The full reciprocal sum in each group after dropping the size limit is $k/(\phi(k)\phi(m))$ by geometric series. Hence
~~~math
             \sum_{k\ge1}p_k/k
              \ll X^{-1/2}+(\ln X)^{-1}\sum_{k\ge1}\phi(k)^{-2}
              \ll(\ln X)^{-1},
~~~
since the Euler factors of the last sum are $1+O(p^{-2})$. This proves (4).

### Returning to the angles

Write $J(\sigma)=\sum_{l\ge1}|\widehat\sigma_l|^2/l^2$ and let $\mu$ put one atom at each raw direction. Then
~~~math
          J(\mu_f-\nu)\ll d\bar h,\qquad J(\mu-\mu_f)\ll d H.          \tag{5}
~~~
For the first inequality each Fourier coefficient in absolute value is at most $\min(2d,2l\bar h)$ by (2) and $h\ge0$. Sum its square with weight $1/l^2$, splitting at $d/\bar h$, with the zero-mean case immediate. For the second inequality use $\min(2d,2lH)$ since $\sum_i |\ln|\alpha_i||=2H$. Thus (4)–(5) give $J(\mu_f)+J(\mu)\ll A/\ln X$.

There is also the absolute upper bound $J(\mu_f)+J(\mu)\ll d\ln(2d)$ when $H\le1$. Indeed [the discriminant comparison (3)](two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) at cutoff $2d$ bounds the sum with weight $1/l$ up to $d$ by $O(d\ln(2d))$, since the minorant weights are bounded below through half the cutoff. Above $d$ use $|\widehat\mu_f(l)|\le d$. Then apply (5).

Let $\sigma_N=(d/N)\sum_i\delta_{t_i}$ sample one representative per equal quantile block of either $\mu$ or $\mu_f$. The discrepancy of the sampling on initial arcs is at most $d/N$, so Parseval applied to its periodic primitive yields
~~~math
       J(\sigma_N)\ll
         \min\left(\frac A{\ln X},\,d\ln(2d)\right)+\frac{d^2}{N^2}.   \tag{6}
~~~
Write $v_i=t_i-i/N$, $\bar v=N^{-1}\sum_i v_i$. The exact identity
~~~math
      \frac{J(\sigma_N)}{2\pi^2 d^2}
          =\frac1N\sum_i (v_i-\bar v)^2+\frac1{12N^2}                  \tag{7}
~~~
follows by summing $\sum_{l\ge1}\cos(2\pi l x)/l^2=\pi^2(x^2-x+1/6)$ over pairs. Indeed for a cyclic step $k$ the distances are $k/N+v_{i+k}-v_i$ in $[0,1]$, of mean $k/N$. The quadratic expansion adds twice the variance on averaging over $k$, and the regular grid contributes $\pi^2/(6N^2)$ to $J/d^2$. The Fourier identity follows by integrating the polynomial twice by parts.

The bound $v_{i+1}\ge v_i-1/N$ implies
~~~math
       \max_i |v_i-\bar v|\ll (J(\sigma_N)/d^2)^{1/3}.                 \tag{8}
~~~
Indeed a positive maximum of height $t$ persists at height at least $t/2$ for at least $Nt/2$ terms going forward. Use the backward direction for a negative minimum. Here $t\le1$ by the cyclic spacing condition.

## Removing the high ranks

Let $g_k$ be the spacing cost of the [Abel comparison (2)](the-abel-sum-of-spacings-at-dyadic-ranks.md#abel-averaging-and-recovery-from-dyadic-ranks) at $\epsilon=d/b$. Suppose $1\le R\le N$ and $R/N\ge4\max_i|v_i-\bar v|$. Then $|u_{i,k}-1|\le1/2$ for $R\le k<N$. The quadratic bound for $\Phi$ on this interval and (7) give
~~~math
        \frac{d^2}N\sum_{\substack{R\le k\lt N\\ k=2^j}} k g_k
                   \ll \frac NR J(\sigma_N).                           \tag{9}
~~~
Indeed $u_{i,k}-1=(N/k)(v_{i+k}-v_i)$ and the mean square of the difference is at most four times the variance. Summing $1/k$ over the indicated powers costs $O(1/R)$.

### Separating the lowest modes before sorting

A direct application of (9) would give a cutoff of order $N/\ln X$. We improve this to $N$ divided by a power of $X$. The individual probability bound in the proof of (4) gives
~~~math
     \sum_{k\le Y}p_k\ll\frac{\ln(2Y)}{\ln X}
                  \qquad(2\le Y\le\sqrt X).                           \tag{9a}
~~~
Indeed $\sum_{k\le Y} k/\phi(k)^2\ll\ln(2Y)$. Expand $(k/\phi(k))^2=\sum_{m\mid k}a_m$ with $a_m$ supported on squarefree integers and multiplicative, $a_p=(1-1/p)^{-2}-1$. Then $\sum_m a_m/m<\infty$ by the Euler product, and summing $1/k$ over multiples of $m$ proves the estimate.

In the two applications below $X\to\infty$, $\ln X=o(\ln d)$, $A\gg d$, $H\le1$ and $d^2/N^2\le d^{o(1)}$. Take integer $2\le Y\le\sqrt X$ and $R=N/\sqrt Y$. We prove, uniformly,
~~~math
 \boxed{\displaystyle
    \frac{d^2}N\sum_{\substack{R\le k\lt N\\ k=2^j}} k g_k
        \ll A\left(\frac{\ln(2Y)}{\ln X}+Y^{-1/2}\right).}             \tag{9b}
~~~
By (6) and (8) the spacings in this sum are within $1/2$ of one after normalization. We can again use the quadratic bound.

Let $f$ be the trigonometric polynomial retaining the modes $|l|\le Y$ of $\nu$, including the mean $d$. We have $J(\nu)\ll d\ln(2d)$ by (5) and the absolute estimate following it. Indeed $\bar h\ll\ln(2d)$ since $n\bar h\le E(n)+d/2$ and the [Vandermonde upper bound](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) gives $E(n)\le dH+(d/2)\ln(n+d)$ by integrality of the discriminant. Define
~~~math
       W(t)=\frac1d\int_0^t f(x)\,dx=t+P(t),\qquad
       \omega=\|P'\|_\infty\ll Y^{3/2}\sqrt{J(\nu)}/d=d^{-1/2+o(1)} .
~~~
Here $P$ is periodic and the derivative bound is Cauchy–Schwarz. Thus $W$ is increasing and maps $`f(x)\,dx`$ to constant density $d$ for sufficiently large $d$.

Write $y_i=W(t_i)$ and $\tau_N=(d/N)\sum_i\delta_{y_i}$. The variance of a periodic primitive of a zero-mass measure $\sigma$ is $J(\sigma)/(2\pi^2)$ by Parseval. Composing the primitive of $`\sigma_N-f(x)\,dx`$ with $W^{-1}$ gives a primitive of $`\tau_N-d\,dx`$, whose variance increases by at most $1+\omega$ by change of variable and minimizing over constants. Hence
~~~math
       J(\tau_N)\ll J(\sigma_N-f(x)\,dx)
             \ll d^2/N^2+\delta + A/Y\ll A/Y .
~~~
The second estimate uses the sampling discrepancy, (5), and $\sum_{l>Y}|\widehat\nu_l|^2/l^2\le A/Y$. Recall $\delta\le A/X^2$.

Now split the centered displacement in the original spacings via
~~~math
      t_i-i/N=(y_i-i/N)-P(\bar v+i/N)+e_i,\qquad
                   |e_i|\le\omega|v_i-\bar v| .
~~~
For the first term the quadratic calculation of (9) using (7) costs $O((N/R)J(\tau_N))$. The last term similarly costs $O((N/R)\omega^2 J(\sigma_N))$. Together these are $O(A/\sqrt Y)$ by (6).

For the middle term use $2Y<N$. Parseval on the shifted $N$-grid evaluates the mean square of $P(x+k/N)-P(x)$ exactly. For $l\ne0$ its multiplier has magnitude at most $2\pi\min(1,|l|k/N)$, and
~~~math
    \sum_{\substack{1\le k\lt N\\k=2^j}}\frac Nk
              \min(1,|l|k/N)^2\ll |l|
~~~
by splitting at $N/|l|$. Since $\widehat P_l=\widehat f_l/(2\pi i l d)$, the total cost is $O(\sum_{l=1}^Y|\widehat\nu_l|^2/l)$, which is $O(A\ln(2Y)/\ln X)$ by (9a). Squaring the three-term decomposition with a factor three proves (9b).

### Applying the rank bound

To prove (1), use $\mu$, $n=\lceil d/H\rceil$ and $b=n+d$. By [the lower estimate at intermediate widths](the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces) and (2),
~~~math
         A\asymp E(n)\gg d U L,\qquad
         \delta/A\ll H .
~~~
Indeed here $n$ lies below the fine width used there, $\ln(b/d)\asymp L$ and $d\bar h/A\ll d/(n\ln(n/d))$. Take $X=\lfloor H^{-1/4}\rfloor$. The [degree estimate (9)](two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations) gives $\ln d\gg U L$. Thus $d^2/N^2\le U^2=o(d)$, and (6)–(8) give $\max_i|v_i-\bar v|=o(1/L)$.

The sum in (9) over **all** dyadic ranks below $N$, with the same normalization, is $\gg A$. Indeed $L_b(\mu)\ge E(n)-dH$ and (5), (8) of the spacing theorem cost only $O(d^2L/N)$ in sampling and the diagonal. Increase $C$ to absorb these errors. Fix a sufficiently small absolute $0<\beta<1/16$. Take $Y=\lceil H^{-2\beta}\rceil\le\sqrt X$. The ranks above $NH^\beta$ contribute $O((\beta+o(1))A)$ by (9b), since $N/\sqrt Y\le NH^\beta$. This is less than a quarter of the available lower bound for small enough $\beta$ and then small enough $H$. The lower tail $k<cNU/d$ costs $O(c dUL)$ since $g_k\le\ln(b/d)$, so choose $c$ small enough to retain a fixed fraction of $A$.

Finally
~~~math
                     g_k\ll \ln(b/d)\, h_k .
~~~
Pointwise, for $u<1/2$ bound $\Phi(\epsilon+(1-\epsilon)u)$ by $\ln(1/\epsilon)$ and $(\sqrt u-1)^2$ below by an absolute constant. For $u\ge1/2$ use $\Phi(\epsilon+(1-\epsilon)u)\le\Phi(u)\ll(\sqrt u-1)^2$. This proves (1).


## The range needed in the Abel criterion

At $n=2^j$ minimize $D_Q(n)+(\deg Q)\ln2$ over the same nontorsion units with **no torsion quotients**. Let $a$ be the minimum divided by $n$ and let $Q$ attain it. Put
~~~math
  d=\deg Q,\quad b=n+d,\quad L_b' = 1+\ln(b/d),\qquad
  L_a=1+\ln(1/a),\qquad U_a=a^{-1/3}.
~~~
We work at sufficiently large $j$ so $a<1$. Use the folded measure and $N=\lceil d L_b'\rceil$ quantile representatives as in [criterion (10)](the-abel-sum-of-spacings-at-dyadic-ranks.md#an-equivalent-series-at-the-actual-dyadic-minima). Define
~~~math
 B'_j=\frac{d^2}{N}
       \sum_{\substack{1\le k\lt N,\ k=2^l
                   \\ c U_a L_a\le k\le N a^\beta}} k g_k .
~~~
For sufficiently small absolute $c$ and $\beta$, the necessary and sufficient condition for the positive gap is still
~~~math
         \boxed{\displaystyle
          \sup_{0\lt z<1}\sum_{j\ge j_0}\frac{B'_j z^j}{2^j a_j}
             <\infty ,\qquad a_j=a.}                                  \tag{10}
~~~
This is a rank restriction in a test for the full conjecture. A uniform bound in (10) remains open.

The [consecutive minima argument and degree summability](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) are unchanged on the restricted class. Indeed the class is fixed across widths, its infimum of $H$ is unchanged by the class-product argument, and the fourth-root estimate holds for every member. In particular $a_j$ decreases to the same infimum, and $\sum d/(n a_j)<\infty$. If the gap holds, the original series converges on this class, so deletion preserves convergence.

If the gap fails then $a\to0$, $H\le a$, $d/n\le a/\ln 2$. Equation (7) of the consecutive minima argument and the [Gram comparison (6)](the-two-boundary-conditions-for-a-binary-shift-minimum.md#selecting-a-finite-grid) give
~~~math
              A\asymp E(n)\gg d U_a L_a.
~~~
Thus $\delta/A\ll a$ by (2), so take $X=\lfloor a^{-1/4}\rfloor$. Also $\ln d\gg U_a L_a$ by the degree bound at $H\le a$. Now (6)–(8) give $J(\sigma_N)\ll A/L_a$ and $\max_i|v_i-\bar v|=o(1/L_a)$. Apply (9b) with $Y=\lceil a^{-2\beta}\rceil$. The upper deletion costs $O((\beta+o(1))A)$ with an absolute constant. The lower deletion costs $O(c d U_a L_a)$ by $g_k\le L_b'$ and $N\ge dL_b'$. The entire normalized dyadic sum is comparable with $A$ since the $O(d)$ error in the original criterion is now negligible. Thus $B'_j\gg A$ eventually. The original series diverges, so the restricted one does as well.

Alternatively take
~~~math
                N=\max\left(2,\left\lceil
                         \frac{C d L_b'}{U_a L_a}\right\rceil\right)
~~~
for a sufficiently large absolute $C$ and keep every dyadic rank through $N a^\beta$, including rank one. This also gives (10). When the gap fails the error from (5) and (8) of the spacing theorem is $O(d U_a L_a/C)$ and can be absorbed. The term $d^2/N^2=O(U_a^2 L_a^2)$ is still $o(d)$ in (6), so the upper deletion works unchanged. When there is a gap, the new sampling and diagonal errors are $O(d)$ with a constant depending on the gap, and hence summable after normalization.

## Adjacent spacings inside a single short arc

The comparison with a regular grid can be removed. Under the hypotheses of (1), for a dyadic $k$ put
~~~math
   q_{i,k}=\left(\frac{t_{i+2k}-2t_{i+k}+t_i}{t_{i+2k}-t_i}\right)^2,
       \qquad q_{i,k}=0\quad\text{if }t_{i+2k}=t_i .
~~~
These numbers are in $[0,1]$ and use only the ratio of two adjacent angular gaps. Translating and scaling the whole arc leaves them unchanged. Let $K$ be the greatest power of two at most $NH^\beta$, with $\beta$ decreased if necessary. For some run of $4K+1$ consecutive representatives, beginning at an index $a$ in the cyclic lift, we have
~~~math
 \boxed{\displaystyle
     \frac1{4K}\sum_{\substack{k=2^j,\ j\ge0\\ cNU/d\le k\le K}}
              k\sum_{i=a}^{a+4K-2k} q_{i,k}
                        \gg \frac{NU}d .}                              \tag{11}
~~~
The length of every such arc is $(1+o(1))4K/N\asymp H^\beta$ turns by (6)–(8). In particular for $N=d$ the test uses only triples of directions in one shrinking arc and only ranks above $cH^{-1/3}$. A uniform $o(H^{-1/3})$ upper estimate over these arcs would prove the gap. The existence assertion alone gives no such bound.

For the proof use the regularization of (1), and let $k_0$ be the least dyadic rank in its range. The range is nonempty for sufficiently small $H$ by $\ln d\gg UL$. For $x=\epsilon+(1-\epsilon)u_{i,k}$ and $y=\epsilon+(1-\epsilon)u_{i+k,k}$,
~~~math
    g_k-g_{2k}=\frac1N\sum_i \ln\frac{x+y}{2\sqrt{xy}} .
~~~
Write $S=\sum_{k_0\le k\le K} k g_k$ over dyadic ranks. By the proof of (1), $S\gg NA/d^2$, and (9b) bounds $K g_{2K}$ by $O((\beta+o(1))NA/d^2)$ since $2K>NH^\beta$ and $2K<N$. Thus, choosing $\beta$ small enough,
~~~math
       \sum_{k_0\le k\le K} k(g_k-g_{2k})
                = S/2+k_0 g_{k_0}/2-K g_{2K}\ge S/3 .
~~~

For every fixed $\eta>0$ we have the pointwise estimate
~~~math
        \ln\frac{x+y}{2\sqrt{xy}}
              \le C_\eta L q_{i,k}+\eta\big(\Phi(x)+\Phi(y)\big).
~~~
Indeed $r=|x-y|/(x+y)\le\sqrt{q_{i,k}}$. For $r\le1/2$ the left side is $-\frac12\ln(1-r^2)\ll r^2$. Otherwise $q_{i,k}>1/4$. Since $x,y\ge\epsilon$ the left side is at most $\ln(1/\epsilon)+\ln_+((x+y)/2)$, with $\ln_+ t=\max(0,\ln t)$. The first term is $O(L)$, and the second is at most a constant depending on $\eta$ plus $\eta(\Phi(x)+\Phi(y))$ by linear growth at infinity.

Taking $\eta=1/24$, the last terms after averaging and summing cost at most $S/12$. Therefore the global mean of $\sum_k k q_{i,k}$ is $\gg S/L\gg NU/d$. Average the left side of (11) over the cyclic starting index $a$. Each $k$ retains the fraction $(4K-2k+1)/(4K)\ge1/2$ of its global contribution. Some starting index gives at least the average, as required.

### One rank in that arc

In particular the same arc contains a **single** dyadic rank $k_0\le k\le K$ with
~~~math
       k\left(\frac1{4K-2k+1}
           \sum_{i=a}^{a+4K-2k}q_{i,k}\right)^{1/2}\gg NU/d.           \tag{12}
~~~
Indeed if the maximum of the left hand side is $M$, the sum in (11) is at most $M^2\sum_{k\ge k_0,\ k=2^j}1/k=2M^2/k_0$. Use $k_0\ge cNU/d$. With all the angles this shows that a uniform bound on the rank times the root mean square relative gap difference in this range would suffice. The selected arc and rank can depend on the polynomial.
