# The total variation of a Jacobi period for the first drop

One can read the score Lambert series on a single elliptic curve. Its coefficients select Fourier modes in the elliptic variable of the logarithmic derivative of Jacobi's theta function. At the degree-ten benchmark the omitted modes give the uniform probability measure on the horizontal subgroup of order 31. A first drop forces the corresponding measure to have total variation at least $1+4/\pi$. For a late drop the total variation grows at least logarithmically in its first missing index.

Throughout, $dx$ is Lebesgue probability measure on $\mathbb R/\mathbb Z$, and $\|\nu\|_{\rm TV}=|\nu|(\mathbb R/\mathbb Z)$. In particular a probability measure has norm one. Fix $\tau=i$ if desired. The identities hold for every $\Im\tau>0$.

## The elliptic variable and its boundary value

Write $Q=e^{2\pi i\tau}$. For $S\subset\mathbb Z_{>0}$ let $P_S$ retain the angular Fourier modes with indices in $\pm S$. Differentiating the Fourier expansion of the logarithmic derivative of $\theta_1$ gives

~~~math
 B(u;\tau)=\frac{\partial_u^2\log\theta_1(\pi u\mid\tau)
                     +\pi^2\csc^2(\pi u)}{8\pi^2}
    =\sum_{m\ge1}\frac{mQ^m}{1-Q^m}\cos(2\pi m u).
~~~

Here the trigonometric term removes the double pole at each integer. The expansion converges on $|\Im u|<\Im\tau$, including at $u=0$ by removal of the pole. In particular the score series with selector $S$ is exactly $5/4+(P_SB)(0;\tau)$. At $S_0=\{m:31\nmid m\}$ the projector is the identity minus the average of the 31 translations $u\mapsto u+j/31$. At this selector the score series is the holomorphic modular form $(31E_2(31\tau)-E_2(\tau))/24$ on $\Gamma_0(31)$. [Jacobi's expansion, DLMF 20.5.10](https://dlmf.nist.gov/20.5.E10) · [Level-31 modular form of the score selector](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md)

Define the one-sided series

~~~math
 J_S(u;\tau)=\sum_{m\in S}\frac{Q^m}{1-Q^m}e^{2\pi i m u},
                  \qquad \Im u>-\Im\tau .
~~~

It is the angular antiderivative of the positive modes, with normalization $(2\pi i)^{-1}\partial_u J_S=2(P_SB)_+$, where the subscript retains strictly positive frequencies. The vertical translation by one lattice period has a boundary value obtained by Abel regularization. For $\epsilon>0$ and $r=e^{-2\pi\epsilon}$, its difference is exactly

~~~math
 J_S(x+i\epsilon-\tau;\tau)-J_S(x+i\epsilon;\tau)
                     =\sum_{m\in S} r^m e^{2\pi i m x}.               \tag{1}
~~~

This follows coefficient by coefficient since the shift multiplies the $m$th term by $Q^{-m}$. As $r\uparrow1$ the right side converges in periodic distributions by the rapid decay of the Fourier coefficients of a smooth test function. Subtract twice the real part of this distribution from $\delta_0$, calling the result $\nu_S$. Its Fourier coefficients are

~~~math
       \widehat\nu_S(0)=1,\qquad
       \widehat\nu_S(k)=1-\mathbf1_{\{|k|\in S\}}\quad(k\ne0).         \tag{2}
~~~

In each arithmetic application below $\nu_S$ is a finite signed measure. A completely smooth regularization replaces $\delta_0$ by the Poisson kernel of radius $r$ in the same difference. It gives $\nu_S$ convolved with that kernel. The resulting $L^1$ norms tend to $\|\nu_S\|_{\rm TV}$ by contraction and weak convergence against continuous tests.

## Total variation in the two alternatives

For $S_0$, (2) is the Fourier transform of $31^{-1}\sum_{j=0}^{30}\delta_{j/31}$, so $\|\nu_{S_0}\|_{\rm TV}=1$. For every finite nonempty $S$ we instead have the exact norm and the estimates

~~~math
 \begin{aligned}
 D_S(x)&=2\sum_{m\in S}\cos(2\pi m x),\\
 \|\nu_S\|_{\rm TV}&=1+\int_0^1|D_S(x)|\,dx
             \ \ge\ 1+\max\{4/\pi,\ c\ln(2|S|)\}.                    \tag{3}
 \end{aligned}
~~~

Indeed $\nu_S=\delta_0-D_S(x)\,dx$, whose two parts are mutually singular. Pair $D_S$ with $\operatorname{sgn}\cos(2\pi m_* x)$ for $m_*=\max S$. Every smaller frequency is orthogonal to that test by its period $1/m_*$, and the top frequency contributes $2\int_0^1|\cos(2\pi m_*x)|\,dx=4/\pi$. The Littlewood theorem of McGehee–Pigno–Smith and Konyagin applied to the $2|S|$ distinct frequencies in $\pm S$ gives the logarithmic lower bound with an absolute constant $c>0$. [McGehee, Pigno and Smith, Hardy's inequality and the L¹-norm of exponential sums](https://annals.math.princeton.edu/1981/113-3/p09)

The logarithmic growth can also be seen before taking the boundary limit. If $S\subset[1,2T)$, taking $r=e^{-1/T}$ weights every frequency in $\pm S$ by at least $e^{-2}$. The weighted Littlewood estimate, which bounds the norm below by a constant times $\sum_j |a_j|/j$ for coefficients in increasing order of frequency, gives $\|\nu_S*\mathcal P_r\|_1\ge c e^{-2}\ln(2|S|)-1$. Here $\mathcal P_r$ is the Poisson kernel, of integral one.

For the original score let $G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1$, over the minimal polynomials of nontorsion algebraic units, where $P^{[j]}$ raises the roots to power $j$ with multiplicity. The selector is given by the original congruence $c_m=(G_{64m^6}/1024)\bmod2$ with values in $\{0,1\}$, and $S=\{m:c_m=1\}$. If the degree-ten benchmark always wins at dyadic widths starting at 64, then $S=S_0$. After a first drop let $T$ be the first missing positive index prime to 31. Every eligible index below $T$ belongs to $S$, while every member is less than $(17/6)^{1/6} T$. Thus $|S|\asymp T$ and (3) gives $\|\nu_S\|_{\rm TV}\ge 1+c'\ln T$. The universal bound $\|\nu_S\|_{\rm TV}<1+4/\pi$ would exclude every drop. The kernel identity (1) applies to every selector, so the bound requires information about the minimizing polynomials. [Arithmetic alternatives and finite transition](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## A sufficient bound for a positive gap

For $0<\lambda\le\ln2$ put

~~~math
        S_\lambda=\{m\ge1:31\nmid m,\ G_m\ge e^{\lambda m}\},
             \qquad V_\lambda=\|\nu_{S_\lambda}\|_{\rm TV}.
~~~

At any **one fixed threshold**, $V_\lambda<1+4/\pi$ is equivalent to every nontorsion unit having log Mahler measure at least $\lambda$. A weaker sufficient estimate for some positive gap is

~~~math
 V_{\lambda_j}=o\!\left(\lambda_j^{-1/3}\ln(1/\lambda_j)\right)
              \quad\text{along some sequence }\lambda_j\downarrow0.    \tag{4}
~~~

Indeed for a unit of degree $d$ and log measure $H$, its score at $m$ is between $2^d e^{mH}$ and $4^d e^{mH}$. Thus the selector is full if all $H\ge\lambda$. A unit with $H<\lambda$ makes the selector finite. At its first missing eligible index $T$ a winner has $T(\lambda-H)>d\ln2$, so this same unit keeps every $j\ge2T$ out of the selector. The index $1$ belongs to it by monicity and the unit constant term, and $|S_\lambda|\asymp T$. This proves the fixed-threshold result and the lower bound $V_\lambda\gg\ln T$ in the finite case. [Proof of the ordinary-width score comparison](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#the-two-arithmetic-applications)

If the infimum of $H$ is zero, all these selectors are finite. Their first missing indices have winning degrees $d\to\infty$ as $\lambda\downarrow0$, by finiteness of the bounded-degree, bounded-measure catalogue. The Dobrowolski bound with Louboutin's constant gives $H\ge(9/4-o(1))(\ln\ln d/\ln d)^3$. Writing $v=\ln d$ gives first $v\gg\lambda^{-1/3}$, then $\ln v\ge\frac13\ln(1/\lambda)-O(1)$. Substitution back yields

~~~math
 \ln T\ge\ln d\ge\big((1/12)^{1/3}-o(1)\big)
                            \lambda^{-1/3}\ln(1/\lambda).
~~~

Consequently the gapless alternative contradicts (4). Conversely any positive gap gives $V_\lambda=1$ at all sufficiently small thresholds. An upper bound as in (4) for the actual selectors remains open. [Louboutin's degree bound, as stated by Voutier](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=2)

## The sharp logarithmic coefficient for a prime cyclic group

Let $p$ be prime, $x\in\mathbb F_p^\times$, and $Y_m$ the number of distinct subset sums of $1,x,\ldots,x^{m-1}$. Fix $0<\delta<1$ and let $w$ be the first width with $Y_w\ge p^\delta$. Such a width exists because adjoining any nonzero term increases every proper nonempty subset of the additive prime cyclic group by at least one under addition of its two-element digit set. Apply (1) to $S=\{1\le m<w:31\nmid m\}$. At every such mark, uniformly as $w\to\infty$,

~~~math
               \|\nu_S\|_{\rm TV}=\frac{240}{31\pi^2}\ln w+O(1).      \tag{5}
~~~

Write $N=w-1$, $K=\lfloor N/31\rfloor$, and $\mathcal D_N(x)=\sum_{|j|\le N}e^{2\pi ijx}=\sin((2N+1)\pi x)/\sin(\pi x)$. The density $D_S$ in (3) equals $\mathcal D_N(x)-\mathcal D_K(31x)$. Take fixed small disjoint neighborhoods of the 31 points $j/31$. Outside them both Dirichlet kernels are uniformly bounded. Near a nonzero $j/31$, the first is bounded, while the second, in coordinates $v=x-j/31$, equals $\sin((2K+1)31\pi v)/(31\pi v)+O(1)$. Each such neighborhood contributes $4\ln N/(31\pi^2)+O(1)$ to the norm. Here $\int_1^X|\sin t|\,dt/t=(2/\pi)\ln X+O(1)$, by the bounded primitive of the mean-zero periodic function $|\sin t|-2/\pi$.

At zero, $(2N+1)-(2K+1)31$ is bounded independently of $N$. Thus the two numerator sines differ by $O(|x|)$ there. Their difference after division by the respective denominators is $(30/31)\sin((2N+1)\pi x)/(\pi x)+O(1)$. This neighborhood contributes a further $(30/31)(4/\pi^2)\ln N+O(1)$. Summing all the contributions and restoring the point mass proves (5).

For a specified family of prime multipliers, a uniform exponential lower bound on $Y_n$ at $n=\lceil\log_2p\rceil$ is therefore equivalent to

~~~math
              \|\nu_S\|_{\rm TV}\le
                 \frac{240}{31\pi^2}\ln\ln p+O_\delta(1)              \tag{6}
~~~

for some fixed $\delta>0$. In the forward direction take $\delta$ small enough that $w\le n$. Conversely (5) and (6) imply $w=O_\delta(\ln p)$. Splitting the word into blocks of length at most $n$ gives $p^\delta\le Y_w\le Y_n^{\lceil w/n\rceil}$ and hence the exponential rate. The additive error in (6) matters. Only a bound with that precision would recover a bounded ratio $w/\ln p$ from (5).

## The first loss of positivity in the Fourier moments

There is also a finite-dimensional consequence with a dimension-independent margin. Write $\ell=31$, or use any prime level with the same full-or-finite alternatives. Form $A_N=(\widehat\nu_S(i-j))_{0\le i,j<N}$. At the full selector all these matrices are positive semidefinite. Let $M>\ell$ be the first missing positive index prime to $\ell$. Then the *first* matrix with a negative eigenvalue is $A_{M+1}$. It has exactly one negative eigenvalue. Writing $k=\lfloor M/\ell\rfloor$, that eigenvalue is
~~~math
                    \frac{k-\sqrt{k(k+4)}}{2}.
~~~
In particular its magnitude is at least $(\sqrt5-1)/2$ and tends to one for late drops. This statement concerns the Fourier moments of the boundary measure in (2).

Indeed the full matrix consists of all-ones blocks on the residue classes of $i$ modulo $\ell$. These entries remain the same through size $M$. At size $M+1$, only the two symmetric entries joining $0$ to $M$ increase by one. Their two distinct residue classes have the same size $k+1$. Order each class from its distinguished endpoint and identify the coordinates of the classes. On their symmetric and antisymmetric subspaces the respective matrices are $J+ee^*$ and $J-ee^*$, with $J$ the all-ones matrix and $e$ the endpoint basis vector. The first is positive semidefinite. The second vanishes away from the span of the endpoint and the sum of the other $k$ coordinates. In the orthonormal basis of that span its matrix has rows $(0,\sqrt k)$ and $(\sqrt k,k)$. All other residue-class blocks remain positive semidefinite.

A nonnegative trigonometric polynomial using just the two frequencies $\ell$ and $j$ before multiplication already witnesses the failure. Define
~~~math
 Q_j=\int (1-\cos(2\pi\ell x))(1+\cos(2\pi jx))\,d\nu_S(x)
     =\widehat\nu_S(j)
      -\tfrac12\big(\widehat\nu_S(j+\ell)+\widehat\nu_S(j-\ell)\big).
~~~
The identity uses the real even moments and $\widehat\nu_S(0)=\widehat\nu_S(\ell)=1$. At the benchmark $Q_j=0$ for every $j$. At the first missing $M>\ell$ the test at $j=M-\ell$ gives exactly $-1/2$. Even for an early drop it suffices to test the single progression $j=1+\ell t$, $t\ge0$. Its first moment $\widehat\nu_S(1)$ is zero since $1\in S$. After a drop its moments eventually all equal one. Taking the last zero immediately before its first one in that progression gives $Q_j\le-1/2$. Hence the bound $Q_{1+\ell t}>-1/2$ for every $t$ at one ordinary positive threshold would already establish a gap. The Fourier identities provide the signed witness once an omission occurs. Proving the bound directly for the unrestricted scores requires an arithmetic argument.

## One fixed nonnegative test

There is even a single real-analytic test on the real circle, independent of the first omission and of the ordinary threshold. Put $\theta=2\pi x$, fix $0<r<1$, and take
~~~math
 f_r(x)=\frac{(1-\cos(\ell\theta))(1+\cos\theta)}
                       {1-2r\cos(\ell\theta)+r^2}\ge0 .
~~~
For instance $r=1/2$ suffices. Its integral against $\nu_S$ vanishes at the full selector and is strictly negative at every finite selector with $1\in S$ supported on the eligible indices. For a quantitative formula,
~~~math
 \int f_r\,d\nu_S
   =-\frac{1-r}{2(1+r)}\sum_{t\in\mathbb Z\setminus\{0\}}
                   r^{|t|-1}\widehat\nu_S(1+\ell t).
~~~
Indeed the Fourier coefficients of $(1-\cos u)/(1-2r\cos u+r^2)$ are $1/(1+r)$ at zero and $-(1-r)r^{|t|-1}/(2(1+r))$ at every $t\ne0$, by the Poisson expansion. They are absolutely summable. The unshifted contribution vanishes since every moment at a multiple of $\ell$ equals one and the function in $u$ vanishes at zero. The shifts by $\pm1$ from $\cos\theta$ contribute equally by symmetry, and $\widehat\nu_S(1)=0$. This proves the identity. For finite $S$ the moments in the sum are eventually one in both directions, so its sign is strict. Removing their finitely many zeros also gives $\lim_{r\uparrow1}\int f_r\,d\nu_S=-1/2$ in that case.

Thus the single inequality $\int f_{1/2}\,d\nu_{S_\lambda}\ge0$ at one fixed $\lambda>0$ in the ordinary threshold range would suffice for a positive gap. At fixed $r$ a very late drop can produce an exponentially small negative integral. Inferring the sign from the minimization over polynomials is the open arithmetic step.

A continuous test with a corner gives a larger signal. Let $\{t\}$ denote fractional part and define the fixed nonnegative function
~~~math
       F_\ell(x)=6\{\ell x\}(1-\{\ell x\})(1+\cos(2\pi x)).
~~~
The Fourier series of the periodic quadratic, or two integrations by parts, gives
~~~math
 -\int F_\ell\,d\nu_S =
    \frac3{\pi^2}\sum_{j\ge1}
       \frac{\widehat\nu_S(1+j\ell)+\widehat\nu_S(1-j\ell)}{j^2}.
~~~
Indeed the integral of $(1-\cos(2\pi j\ell x))(1+\cos(2\pi x))$ is minus half the two displayed moments. Sum these identities with weights $6/(\pi^2j^2)$. This integral also vanishes at the benchmark. For a first missing index $M$ with the last survivor below $2M$, its negative lies between $c_\ell/M$ and $C_\ell/M$ for positive constants depending only on the fixed level. The lower bound keeps both tails with $j\ell-1\ge2M$, and the upper bound drops the terms with $j\ell+1<M$ and fills in all later terms. For a strict eligible prefix below the first binary reaching width $w$, summing the two tails exactly from $\lceil(w\mp1)/\ell\rceil$ gives
~~~math
         -\int F_\ell\,d\nu_S=\frac{6\ell}{\pi^2w}+O_\ell(w^{-2}).
~~~
This holds as $w\to\infty$. It gives reciprocal precision in the width from one fixed observable. The unknown sign for the unrestricted scores is the same as for the real-analytic test.
