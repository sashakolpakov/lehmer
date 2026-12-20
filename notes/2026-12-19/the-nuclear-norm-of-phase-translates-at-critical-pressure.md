# The nuclear norm of phase translates at critical pressure

Small pressure at the critical weight and a large coefficient there have a consequence for a **single** frequency. If the frequency loses only $O(1/h)$ in total cosine over four consecutive windows, its phases on the middle window must be uniformly small. In fact their tapered Fourier series has vanishing $L^1$ norm. Here $h$ is the critical activity, and the estimate is uniform in the frequency.

For algebraic units we obtain a logarithmically growing lower bound on the total cosine loss times the log measure, subject to the critical pressure estimate. The bound applies both to nonzero bilateral orbits of finite action and to nonconstant orbits of sufficiently large prime period. The latter case includes Salem units. Angles are in radians and circle integrals use probability measure.

## A matrix bound for arbitrary characters

Let $g_0,\ldots,g_{N-1}$ belong to a discrete abelian group. On its compact dual with Haar probability take the density

~~~math
       \frac{\exp(t\sum_j\Re\chi(g_j))}{F_N(t)},\qquad
       F_N(t)=\int \exp\Big(t\sum_j\Re\chi(g_j)\Big)\,d\chi,\qquad t>0 .
~~~

Write $\mathbb E_t$ for expectation under this law and put

~~~math
 m_j=\mathbb E_t\chi(g_j)\in[-1,1],\qquad
 d=1-\frac1N\sum_j m_j=1-\frac{(\ln F_N)'(t)}{N}.
~~~

The expectations are real by inversion symmetry. Take an arbitrary finite list of characters $\psi_b$ and define a matrix $U$ and row costs $\Delta_b$ by

~~~math
           U_{bj}=\psi_b(g_j)-1,\qquad
           \Delta_b=\sum_j(1-\Re\psi_b(g_j)) .
~~~

**Theorem.** With $`\|\cdot\|_*`$ denoting the sum of singular values,

~~~math
        \boxed{\displaystyle
        \|U\,\mathrm{diag}(m_j)\|_*^2
                 \le 2Nd\sum_b\big(e^{2t\Delta_b}-1\big).}           \tag{1}
~~~

Let $L_b$ be the density ratio of the law of $\psi_b\chi$ to that of $\chi$. Then $\mathbb E_t L_b=1$ and $\mathbb E_t L_b^2\le e^{2t\Delta_b}$. Indeed, at each coordinate the identity

~~~math
       2\cos(y-\phi)-\cos y
        =\cos(y-2\phi)+2(1-\cos\phi)\cos(y-\phi)
~~~

bounds the numerator integral for the second moment by the stated factor times the original normalizing integral translated by $\psi_b^2$. Moreover,

~~~math
         U_{bj}m_j=\mathbb E_t[(L_b-1)(\chi(g_j)-1)] .
~~~

This expresses the matrix in (1) as a mean of rank-one matrices. Their nuclear norms are the products of the Euclidean norms of the two vectors. The triangle inequality and Cauchy–Schwarz give (1) since $\sum_j\mathbb E_t|\chi(g_j)-1|^2=2Nd$.

## Four windows in the prime cycle

Let $x\in\mathbb F_p^\times$, $g_j=x^j$, and take any frequency $\xi\in\mathbb F_p$. Set

~~~math
   \phi_k=\mathop{\mathrm{Arg}}\exp(2\pi i\xi x^k/p),\qquad
   u_k=e^{i\phi_k}-1,\qquad
   \Delta=\sum_{-2N\le k<2N}(1-\cos\phi_k).
~~~

Use principal arguments and put $`w_R(k)=(1-|k|/R)_+`$. For a finitely supported sequence $v$ write $\widehat v(s)=\sum_k v_k e^{iks}$. We have, for $d<1$,

~~~math
 \boxed{\displaystyle
       \|\widehat{w_N u}\|_1
              \le \frac{\sqrt{6d(e^{2t\Delta}-1)}}{1-d}=B.}            \tag{2}
~~~

Take the rows indexed by $-N\le b<2N$, using frequencies $\xi x^{-b}$, so that $U_{bj}=u_{j-b}$. All row costs are bounded by $\Delta$. Define

~~~math
        c_k=N^{-1}\sum_{j-b=k}u_k m_j .
~~~

The Fourier series $\widehat c$ is the pairing of the matrix in (1) with the two vectors of phases $e^{ibs}$ and $e^{ijs}$, divided by $N$. Its $L^1$ norm is at most the nuclear norm divided by $N$. Indeed for a rank-one matrix the claim follows by Cauchy–Schwarz on the circle and Parseval, then sum the singular value decomposition. For $|k|\le N$ all columns occur and $c_k=(1-d)u_k$. Multiplication by $w_N$ in the sequence variable is convolution by the nonnegative Fejér kernel of integral one in the circle variable. This proves (2).

Thus when $B$ tends to zero, $\max_{|k|\le N/2}|\phi_k|=O(B)$. The real phases themselves satisfy, for $N\ge 2$ and $3B<1$,

~~~math
            \|\widehat{w_{\lfloor N/2\rfloor}\phi}\|_1
                              \le -\ln(1-3B).                        \tag{3}
~~~

Indeed take $R=\lfloor N/2\rfloor$ and use
$v=(Nw_N-Rw_R)u/(N-R)$. Then $v=u$ on $|k|\le R$ and $`\|\widehat v\|_1\le 3B`$ by the same estimate for each smaller triangular cutoff. The logarithm series for $1+v$ converges in the norm $`\|\widehat{\ \cdot\ }\|_1`$, since pointwise products become convolutions. Each coordinate has $|v_k|<1$, so the series gives $i\phi_k$ for $|k|\le R$. Multiply the result by $w_R$ to obtain (3).

To apply this at the [critical signed weight](local-independence-of-signed-returns-at-the-critical-weight.md#a-single-weight-in-a-prime-cycle), suppose $h\to0$, $M=Nh\to\infty$, $\ln Z_N(h/2)=o(M)$, and at some $k\sim M$ we have at least $(2/h)^k e^{-o(M)}$ signed returns of weight $k$. Then at $t=2h$ we have $d=o(1)$. Indeed $F_N(h)\le e^{o(M)}$ by comparing $e^{h\cos y}$ with $1+h\cos y$ up to factors $e^{O(h^2)}$. For any fixed $0<\eta<1$, the weight-$`k`$ coefficient gives

~~~math
       \ln F_N((1+\eta)h)\ge k\ln(1+\eta)-o(M).
~~~

By convexity the derivative of $\ln F_N$ at $2h$, divided by $N$, has lower limit at least $\ln(1+\eta)/\eta$. Send $\eta$ to zero. This proves the uniform assertion about frequencies with $h\Delta$ bounded, by (2) and (3). The estimate applies also to any translated window by changing $\xi$.

## The logarithmic cost of translating a phase orbit

Suppose now that the group is $\mathbb Z[\alpha]$ for an algebraic unit $\alpha$, with $g_j=\alpha^j$. Write $\phi_j$ for the principal angles of a fixed character at $\alpha^j$ for all integer $j$ and $u_j=e^{i\phi_j}-1$. Every shift is again a character orbit. We consider two cases.

* In the periodic case $\phi$ is periodic of period $N$. Use the finite Fourier transform $\widehat u(r)=\sum_{j=0}^{N-1}u_j e^{2\pi ijr/N}$ and average over $r\bmod N$. Write $\Delta$ for the sum of $1-\cos\phi_j$ over that period.
* In the bilateral case sum $1-\cos\phi_j$ over $\mathbb Z$ to define $\Delta$, assuming it is finite. Then $\phi,u\in\ell^2$ and we use their $L^2$ Fourier series. In this case $N$ will tend to infinity at fixed unit, orbit and $t$.

Write $`L=\|\widehat u\|_1`$ in either convention. Suppose $L\ge c_0>0$. We give a sharper dependence on $d$ than a direct second-moment estimate yields. If $d\le b$ for a sufficiently small $b>0$, then

~~~math
               \boxed{\displaystyle
              t\Delta\ge (1-Cb)\ln(1/b)-C .}                         \tag{4}
~~~

The constant depends only on $c_0$. In the bilateral case take $N$ sufficiently large for the given orbit and $b$.

Let the Toeplitz matrix $A_{ij}=a_{j-i}$, $0\le i,j<N$, use periodic differences in the periodic case. Choose the coefficients by pairing the Fourier series of $u$ against its conjugate phase, taking phase zero at zeros. Explicitly, with normalized integration or averaging,

~~~math
            a_k=\int e^{iks}\frac{\overline{\widehat u(s)}}{|\widehat u(s)|}\,ds .
~~~

Then $\sum_k a_k u_k=L$ over the full period or line. In the bilateral case the sum converges absolutely by Cauchy–Schwarz. The matrix $A$ has operator norm at most one by Parseval. The matrix $`A'_{ij}=a_{j-i}u_{j-i}`$ has operator norm at most $L$ since multiplication of coefficients corresponds to convolution of the bounded symbol with the integrable symbol of $u$, up to reflection. In the bilateral case these are compressions of the operators on the full line.

Take an index $i$ uniformly in the window, independent of the random character $\chi$ under the tilted law. Put $X_j=\chi(g_j)-1$. The statistic $`G=(AX)_i`$ has second moment at most $2d$. Change the joint law by translating $\chi$ at index $i$ by the character with phases $\phi_{j-i}$. On the original probability space the new statistic is

~~~math
                    G+(A'X)_i+\sum_{0\le j\lt N}a_{j-i}u_{j-i}.
~~~

The last sum is $L$ for a periodic orbit. In the bilateral case it tends to $L$ in mean square over $i$ as $N\to\infty$, by absolute convergence and the vanishing proportion of indices near either end. The middle term has second moment at most $2dL^2$. Thus the event $|G|\ge L/2$ has probability at most $Cb$ originally and at least $1-Cb$ under the translated law. For the bilateral case choose $N$ large enough that the mean square boundary error is at most $bL^2$.

The relative entropy of the new joint law with respect to the original one is

~~~math
        \frac tN\sum_{i,j}m_j(1-\cos\phi_{j-i})\le t\Delta .
~~~

This follows directly by subtracting log densities before and after translation. Restricting to the displayed event and its complement only decreases relative entropy, by convexity. For probabilities $q$ under the new law and $p$ originally the binary relative entropy is at least $q\ln(1/p)-\ln 2$. This proves (4).

## An arithmetic lower bound on the Fourier norm

Let $P$ be the minimal polynomial of $\alpha$, let $D$ be its degree and let $H=\ln M(\alpha)>0$ be its log Mahler measure. Write $S$ for the shift $`(S\phi)_j=\phi_{j+1}`$. The entries of $z=P(S)\phi/(2\pi)$ are integers because the recurrence holds on characters. We claim that, for $H\le1$, the lower bound $L\ge c_0$ used in (4) holds with an absolute constant in the following cases.

1. The bilateral orbit is nonzero and has finite $\Delta$.
2. The orbit is nonconstant of prime period $N\ge\max(2,D)$.

Indeed, if $L<1$, the same pointwise logarithm series as in (3) gives

~~~math
                        \|\widehat\phi\|_1\le-\ln(1-L).               \tag{5}
~~~

This also holds for the finite transform with counting measure on the sequence variable and probability measure on the frequency variable.

In the bilateral case $z$ is finitely supported since it is integral and square summable. It is nonzero since multiplication by $P(e^{-is})$ on $L^2$ is injective. The geometric mean of its Fourier modulus is at least one by Jensen's formula for a nonzero integral Laurent polynomial. Thus

~~~math
             \|\widehat\phi\|_1\ge
         \exp\int\ln\left|\frac{2\pi\widehat z(s)}{P(e^{-is})}\right|\,ds
                             \ge 2\pi e^{-H}.
~~~

If $P$ has a root on the circle, this case is empty. Square integrability forces the numerator to vanish at that root in the Laurent variable. Irreducibility and monicity then give an integral Laurent quotient, forcing all principal angles to be zero.

In the periodic case $P(S)$ is invertible since $P$ has no root of unity, so $z$ is nonconstant. The polynomial $\sum_{j<N}z_j T^j$ cannot vanish at any primitive $N$-th root of unity since its degree is below $N$ and the cyclotomic polynomial is $1+T+\cdots+T^{N-1}$. Hence the product of $|\widehat z(r)|$ over $1\le r<N$ is at least one by the integer norm. Moreover, for $\zeta=e^{2\pi i/N}$,

~~~math
  \prod_{r=1}^{N-1}|P(\zeta^r)|
       =\frac{\prod_{P(\beta)=0}|\beta^N-1|}{|P(1)|}
       \le 2^D e^{NH}.
~~~

The arithmetic–geometric mean inequality on these nonzero frequencies gives

~~~math
       \|\widehat\phi\|_1\ge
            \frac{2\pi(N-1)}{N}\exp\left(-\frac{NH+D\ln2}{N-1}\right).
~~~

Both lower bounds combined with (5) give the claim.

## The bound for units and the Salem case

Write $\mathcal P_\alpha(t)=\lim_{N\to\infty}N^{-1}\ln F_N(t)$ for the exponential pressure. Along a sequence with $H\to0$ put

~~~math
    \epsilon_N=\frac{\mathcal P_\alpha(H)}{H}
                   +H+\frac{D\ln(6N)}{NH},\qquad
    \epsilon_\infty=\frac{\mathcal P_\alpha(H)}{H}+H.
~~~

For every nonconstant orbit of prime period $N\ge D$ with $\epsilon_N\to0$, and for every nonzero bilateral orbit of finite action with $\epsilon_\infty\to0$, respectively, we have

~~~math
                   \boxed{\displaystyle
               H\Delta\ge(1-o(1))\ln(1/\epsilon),}                    \tag{6}
~~~

using $\epsilon_N$ or $\epsilon_\infty$ as appropriate. The errors can be taken uniform in the orbit.

Indeed, supermultiplicativity bounds $\ln F_N(H)$ above by $N\mathcal P_\alpha(H)$. For $t=(1+\delta)H$ with $0<\delta\le1$ the [binary collision inequality](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) gives

~~~math
   \ln F_N(t)\ge \ln Z_N(t/2)
          \ge N\big(\ln(1+t)-H\big)-D\ln(6N).
~~~

Here $e^{t\cos y}\ge 1+t\cos y\ge0$ pointwise for small $H$. By convexity we obtain $d\le C\epsilon_N/\delta$. For a bilateral orbit take $N$ sufficiently large that $\epsilon_N\le2\epsilon_\infty$ and the boundary error in (4) is small enough. Choose $\delta=1/\ln(1/\epsilon)$ and $b=C'\epsilon/\delta$ with $C'$ large. Then (4) proves (6).

## A sharper estimate at a Salem unit

Along any hypothetical sequence of Salem numbers with $H\to0$, at every prime period $N$ with

~~~math
            E=H+\frac{D\ln(6N)}{NH}\longrightarrow 0
~~~

every nonconstant orbit satisfies

~~~math
 \boxed{\displaystyle
       H\sum_{j=0}^{N-1}(1-\cos\phi_j)
           \ge \ln(1/E)-2\ln\ln(1/E)-O(1).}                          \tag{7}
~~~

Indeed apply the [real-conjugate estimate](the-critical-pressure-at-one-real-expanding-conjugate.md) just above the transition. Put $\delta=1/\ln(1/E)$, $t_1=(1+\delta)H$ and $t_2=(1+2\delta)H$. Using the upper bound at $t_1$, the pointwise comparison of the two integrands up to $e^{O(NH^2)}$, and the collision lower bound at $t_2$ gives

~~~math
       \frac{\ln F_N(t_1)}{NH}\le\delta+O(H/\delta),\qquad
       \frac{\ln F_N(t_2)}{NH}\ge2\delta-O(E).
~~~

Consequently $d$ at $t_2$ is at most $CE/\delta^2$. Applying (4) with this choice of $b$ proves (7), since dividing by $1+2\delta$ costs $O(1)$ in the lower bound.

In particular at all prime periods with $D\ln(6N)\le NH^2$ the leading lower bound is $(1-o(1))\ln(1/H)/H$ for the action. With $D\ln(6N)\le NH^{3/2}$ the leading constant is at least $1/2$. This includes the additive characters of $\mathbb F_p$ on powers of a reducing root $x$ of order $N$, for every nonzero frequency.

For prime periods with $D\ln(6N)\le NH^2$, (7) gives a necessary condition in the [weighted prime-cycle Laplacian test](a-periodic-character-minimum-and-a-weighted-prime-cycle-laplacian.md#the-two-finite-tests). Its minimum squared distance in turns satisfies, by $`1-\cos(2\pi v)\le2\pi^2\|v\|_{\mathbb R/\mathbb Z}^2`$,

~~~math
     \tau_N(P)\ge (1-o(1))\frac{\ln(1/H)}{2\pi^2 H}.
~~~

Whenever the resultant condition in that test gives $\tau_N(P)\le L_N(P)$, this is also a lower bound for the first nonconstant eigenvalue. Equivalently, for each integer $1\le a<N$,

~~~math
            \frac1N\sum_{j=1}^{N-1}
                   \frac{|1-\zeta^{aj}|^2}{|P(\zeta^j)|^2}
                        \ge (1-o(1))\frac{\ln(1/H)}{2\pi^2 H}.
~~~

The lower bound (7) does not supply an orbit of smaller action. To exclude such a Salem sequence by this comparison, it would suffice to construct a nonconstant orbit at one prime period with $D\ln(6N)\le NH^2$ and action at most $c\ln(1/H)/H$ for a fixed $c<1$. This upper bound is open.

## Composite periods

For arbitrary $N$, (6) and (7) still hold in their respective settings if the principal angle vector has at least $c(D+NH)$ nonzero Fourier coefficients for a fixed $c>0$. This includes all orbits of least period $N$ a prime power when $N\ge D$. Indeed for $N=l^s$ with $l$ prime, some primitive frequency must be present or the orbit would have period dividing $N/l$. Then all primitive frequencies are present by integrality of $z$ and invertibility of $P(S)$, giving at least $N/2$ frequencies.

Here is the general lower bound that replaces the prime-period argument. Let $\Omega$ consist of the $m$ nonzero modes, the same for $z$ and $\phi$. It is invariant under the Galois group of the $N$-th roots of unity. Factor

~~~math
       T^N-1=A(T)B(T),\qquad
       A(T)=\prod_{r\in\Omega}(T-\zeta^r),\qquad
       \sum_{j\lt N}z_jT^j=B(T)C(T)
~~~

over the integers, where $\zeta=e^{2\pi i/N}$. Since $C$ is nonzero at every root of $A$, the absolute resultant is at least one. Therefore

~~~math
      \prod_{r\in\Omega}|\widehat z(r)|
          \ge\prod_{r\in\Omega}|B(\zeta^r)|
          =\frac{N^m}{|\mathrm{disc}(A)|}\ge (N/m)^m .
~~~

The equality follows by differentiating $T^N-1$ at these roots, and the last inequality is Hadamard's determinant bound on the Vandermonde matrix. The product of $|P|$ over $\Omega$ is at most $2^D e^{NH}$ since the omitted product is a nonzero absolute integer resultant. Thus the arithmetic–geometric mean bound now gives

~~~math
                \|\widehat\phi\|_1\ge
                     2\pi\exp(-(D\ln2+NH)/m).
~~~

This and (5) suffice even when the fraction of nonzero modes tends to zero.
