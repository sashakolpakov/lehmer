# First position prediction and translated characters in the positive Cayley walk

## A finite bound from one observation

Take any list $g_0,\ldots,g_{n-1}$ in a finite abelian group $G$. Use uniform characters $a$ written additively, and put

~~~math
   z_i(a)=a(g_i),\qquad
   \mu(a)=n^{-1}\sum_i z_i(a),\qquad
   \lambda_a=|\mu(a)|^2,\qquad \epsilon_a=1-\lambda_a .
~~~

Here each character value is on the complex unit circle, so $z_i(a+b)=z_i(a)z_i(b)$. Take independent uniform positions $I,J$ at each step of the walk with step $g_I-g_J$. Write $M_r$ for the probability of return to zero after $r$ steps. For **any** integer $r\ge2$ define

~~~math
          M_r=\mathbb E_a\lambda_a^r,\qquad
          \nu_r(a)=\lambda_a^r/(|G|M_r),\qquad
          \Delta=1-M_{r+1}/M_r=\mathbb E_{\nu_r}\epsilon_a .
~~~

Fourier inversion gives the first equality. Since the trivial character contributes, $0\le\Delta<1$.

For a character $h$ put $u(h)=(z_i(h)-\mu(h))_i$, and let $`Q=\mathbb E_{\nu_r}u(a)u(a)^*`$. Then $`\mathop{\mathrm{tr}}Q=n\Delta`$ and

~~~math
  \boxed{\displaystyle
     \frac{u(h)^*Q u(h)}{n^2}
          \ \ge\ (1-|\mu(h)|)^2(1-\Delta)^2
                \left(1-\frac{\epsilon_h}{1-\Delta}\right)_+^r .}    \tag{1}
~~~

There is a second inequality in which a **different** testing character may be used for each pair of positions. Write $b_{ij}(h)=z_i(h)\overline{z_j(h)}$. Then

~~~math
  \boxed{\displaystyle
       \Delta\ \ge\ \frac{(1-\Delta)^2}{4n^2}\sum_{i,j}\max_h
                (1-\Re b_{ij}(h))
                  \left(1-\frac{\epsilon_h}{1-\Delta}\right)_+^r .}    \tag{2}
~~~

In particular, (2) tests characters with $\epsilon_h\le A/r$ for any fixed $A$ when $\Delta\to0$ and $r\to\infty$, with a constant depending only on $A$. Neither bound uses an a priori choice of relation lattice.

## The exact first position posterior

Generate two independent lists of $r+1$ positions and condition on equality of the sums of their entries $g_i$. Given the common sum $Z$, let $P_Z(i)$ be the conditional probability that the first list begins at $i$. Then

~~~math
       \boxed{\displaystyle
          Q=(1-\Delta)
              \mathbb E\big[(nP_Z-\mathbf1)(nP_Z-\mathbf1)^*\big].}    \tag{3}
~~~

In particular $\mathbb E\sum_i(nP_Z(i)-1)^2/n=\Delta/(1-\Delta)$. The law of $Z$ is weighted by the square of its unconditioned mass. Indeed, write $f_j$ for the probability mass function of one sum of $j$ steps $g_I$. Then $Z$ has masses $f_{r+1}(z)^2/M_{r+1}$ and $nP_z(i)=f_r(z-g_i)/f_{r+1}(z)$ on the support. Off the support all numerators vanish. By Fourier inversion, the expected matrix on the right of (3) before multiplication by $1-\Delta$ equals

~~~math
         M_{r+1}^{-1}\mathbb E_a|\mu(a)|^{2r}u(a)u(a)^*.
~~~

This proves (3). Thus (1) gives a lower bound on the collision-weighted prediction of the character $z_I(h)$ of the first entry from the common sum.

## Reflection of the character weight

Put $f(a)=\lambda_a^{r/2}$ and use uniform averages over characters in this section. For each $h$, define

~~~math
      T=\mathbb E_a f(a)f(a-h),\qquad
      A=\mathbb E_a f(a)f(a-h)\lambda_a .
~~~

By the reflection $a\mapsto h-a$, replacing $\lambda_a$ by $\lambda_{a-h}$ in $A$ leaves it unchanged. Also $T\ge A$. We claim

~~~math
    \frac T{M_r}\ge    \frac A{M_r}\ge(1-\Delta)
           \left(1-\frac{\epsilon_h}{1-\Delta}\right)_+^{r/2}.         \tag{4}
~~~

In fact, $\lambda_a$ is the mean of $\Re b_{ij}(a)$ over pairs. By the cosine addition formula,

~~~math
          (\lambda_{a+h}+\lambda_{a-h})/2
                         \ge\lambda_a-\epsilon_h .
~~~

By convexity of $t\mapsto(t_+)^{r/2}$ and symmetry between $h$ and $-h$ we obtain

~~~math
     \frac A{M_r}\ge \mathbb E_{\nu_r}
              \lambda_a(1-\epsilon_h/\lambda_a)_+^{r/2}
        \ge (1-\Delta)(1-\epsilon_h/(1-\Delta))_+^{r/2}.
~~~

The last step is Jensen with weights proportional to $\lambda_a$ under $\nu_r$, using $\mathbb E_{\nu_r}\lambda_a=1-\Delta$.

By the centering of $u$, $`u(h)^*u(a)/n=\mu(a-h)-\overline{\mu(h)}\mu(a)`$. Therefore

~~~math
 \begin{aligned}
       \left|\mathbb E_a f(a)f(a-h)\overline{\mu(a-h)}
                                   \frac{u(h)^*u(a)}n\right|
          &\ge A(1-|\mu(h)|),
       \\ \left|\mathbb E_a f(a)f(a-h)\overline{\mu(a-h)}
                                   \frac{u(h)^*u(a)}n\right|^2
          &\le M_r^2\, u(h)^*Q u(h)/n^2 .
 \end{aligned}
~~~

The first line uses Cauchy–Schwarz under the reflected weight to bound the mixed product of the two means by $A$. The second uses Cauchy–Schwarz under the uniform measure, separating $`f(a)u(h)^*u(a)`$ from $f(a-h)\overline{\mu(a-h)}$. Equations (4) and these two bounds prove (1).

For (2), the identity $b_{ij}(h)=b_{ij}(a)\overline{b_{ij}(a-h)}$ gives

~~~math
    |1-b_{ij}(h)|\,T
     \le 2\mathbb E_a f(a) f(a-h)|1-b_{ij}(a)|
     \le 2 M_r\left(\mathbb E_{\nu_r}|1-b_{ij}(a)|^2\right)^{1/2}.
~~~

Here the two terms in the triangle inequality have the same mean by reflection. Square, apply (4), and optimize $h$ before averaging over $i,j$ to get (2).

## An operator test with arbitrary fixed energy constant

Fix $0<A_0<A_1$. Let $\pi$ be any probability on the characters with $A_0/r\le\epsilon_h\le A_1/r$, and set

~~~math
     B_\pi=\mathbb E_{h\sim\pi}
                   \frac{u(h)u(h)^*}{n\epsilon_h},
                     \qquad R_\pi=\|B_\pi\|_{\rm op}^{-1}.
~~~

This is an average of projections onto unit vectors, so its trace is one. For $r\ge 4A_1$,

~~~math
                \boxed{\displaystyle
               \Delta\ge\min\{1/2,A_0 e^{-4 A_1} R_\pi/(16r)\}.}       \tag{5}
~~~

Indeed if $\Delta<1/2$, the right side of (1) is at least $\epsilon_h^2 e^{-4A_1}/16$. Thus $`\mathop{\mathrm{tr}}(B_\pi Q)/n\ge A_0 e^{-4A_1}/(16r)`$. Bounding the trace by the operator norm times $`\mathop{\mathrm{tr}}Q`$ proves (5). This criterion needs sufficiently many directions with little overlap. It does not require integral lifting of the chosen phases.

## A peak on a translated orbit

In the prime cycle take $g_i=x^i$. A character is indexed by $a\bmod p$ with $z_i(a)=e^{2\pi\mathrm i a x^i/p}$. For any character $h$ and complex unit $\zeta$ put

~~~math
           B=\sum_{j=0}^{2n-2}|z_j(h)-\zeta|^2,\qquad
           V=|z_{n-1}(h)-\zeta|.
~~~

The same definitions work on the powers of a unit in a free abelian ring of finite rank, using the character torus with Haar probability in place of a finite average throughout. For each $i<n$ take $h_i$ to be the character with $z_j(h_i)=z_{n-1-i+j}(h)$ for $j<n$. Then

~~~math
    \epsilon_{h_i}\le B/n,\qquad
    |z_i(h_i)-\mu(h_i)|\ge V-\sqrt{B/n}.
~~~

The first assertion holds by least squares and the second by the triangle inequality. Since

~~~math
        n^{-1}\sum_j (1-\Re b_{ij}(h_i))
                  =\tfrac12(|z_i(h_i)-\mu(h_i)|^2+\epsilon_{h_i}),
~~~

formula (2) gives

~~~math
      \boxed{\displaystyle
       \Delta\ge \frac{(1-\Delta)^2}{8}
          (V-\sqrt{B/n})_+^2
            \left(1-\frac{B}{n(1-\Delta)}\right)_+^r .}               \tag{6}
~~~

In particular, whenever $B\le n/4$,

~~~math
        V\le \sqrt{B/n}+ \sqrt{32\Delta}\,e^{2rB/n}.                  \tag{7}
~~~

For $\Delta\le1/2$ this follows from $(1-2B/n)^r\ge e^{-4rB/n}$, and otherwise from $V\le2$. If the orbit has length $n+m-1$ with $1\le m\le n$, (6) holds for its position $k$ with $m-1\le k\le n-1$, using the full shorter sum for $B$, the corresponding $V=|z_k(h)-\zeta|$ and multiplying the right side by $m/n$. Indeed use the $m$ positions $i=k-m+1,\ldots,k$ in the average, testing by the translations $k-i$.

## Consequences for the first crossing

For $p$ of bit length $n$ and $x$ of order at least $n$ take $r$ to be the first positive integer with $4^rM_r\ge1$. If uniform exponential growth of the ordinary subset sums fails, the [first crossing theorem for the walk](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#the-return-ratio) supplies a sequence with $r\to\infty$, $r\sim S/\ln4=o(n)$ and $\Delta\to0$, where $S$ is the log number of ordinary sums.

Consequently on that same sequence every $R_\pi$ in (5) is $o(r)$, uniformly in $\pi$ at each fixed pair $A_0,A_1$. Also, for any fixed $A>0$, **every** character and phase with $B\le A n/r$ has $V=o(1)$. For example, this applies to every centered row with total squared norm at most $A n/S$ on $2n-1$ positions, by using $\zeta=1$ and $|e^{2\pi\mathrm i t}-1|\le2\pi |t|$. It allows any fixed energy constant at the cost of requiring the observation away from the endpoints. More generally, (7) shows that a fixed lower bound $V\ge v>0$ requires $B\gg_v(n/r)\ln(1/\Delta)$ when $\Delta\to0$ and $r\to\infty$ at these crossings. Indeed $\Delta\gg 1/r$ by the [eigenvalue estimate (3)](counting-eigenvalues-near-one-at-the-first-cayley-return-crossing.md#the-part-of-the-trace-close-to-one), so $\ln(1/\Delta)=o(r)$, and on $B/n=o(1)$ the result follows directly by taking logs in (7).

Thus it would suffice to find, at every sufficiently large eligible input with $r\le\delta n$, **one** orbit at the stated energy scale that has a fixed nonvanishing deviation in the middle. This construction remains open. The [common real recurrence](one-real-recurrence-at-energy-inverse-to-the-binary-growth-rate.md#the-bound-at-the-original-width) for sufficiently small energy constants does not by itself supply such an orbit.

## Clipping the phases at the tested position

The energy restriction can be removed from the last test. For an arbitrary common phase $\theta$ in turns and a character $h$, write

~~~math
       t_j=\|h x^j/p-\theta\|,\qquad
       L=\sum_{j=0}^{2n-2}\min\{1,t_j^2/t_{n-1}^2\},
~~~

using distance to the nearest integer and assuming $t_{n-1}>0$. On the sequence with $\Delta\to0$ just described,

~~~math
    \boxed{\displaystyle
          L\gg\frac{n}{r}\ln(1/\Delta),\qquad
          \frac{t_{n-1}^2}{\sum_{j<2n-1}t_j^2}
                 \ll \frac{r}{n\ln(1/\Delta)}
                 =o(S/n) .}                                         \tag{8}
~~~

Both estimates hold uniformly over **all** $h,\theta$. Indeed use the [integer amplification of one position](../2026-12-18/the-largest-fraction-of-square-phase-energy-at-an-ordinary-power.md#sampling-bits-and-allowing-a-different-character-at-each-site). Put $k=\lceil1/(4t_{n-1})\rceil$. Then $k t_{n-1}\in[1/4,3/4]$ and $k\le1/t_{n-1}$. At the character $kh$ with reference phase $e^{2\pi\mathrm i k\theta}$, we have $V\ge\sqrt2$ and $B\le4\pi^2 L$. The lower bound on $B$ proves the first assertion, and $L\le\sum_j t_j^2/t_{n-1}^2$ gives the second.

For any fixed $0<\eta<1$, one can use an orbit of length $n+\lfloor\eta n\rfloor-1$ throughout (8), testing **any** position from $\lfloor\eta n\rfloor-1$ through $n-1$ and changing the absolute constants to constants depending on $\eta$. This follows from the shorter version of (6), since $\ln(\eta/\Delta)\sim\ln(1/\Delta)$. The restriction to interior positions matters, as the [maximum over all positions](../2026-12-18/the-largest-fraction-of-square-phase-energy-at-an-ordinary-power.md) can already have size proportional to the growth rate at the two endpoints.

## Removing the extra positions on the selected sequence

For a fixed $0<\eta<1/2$ one can take **exactly the first $n$ powers**, including any testing site $k$ with $\eta n\le k\le(1-\eta)n$, on the sequence in the [sharp Fourier transition proof](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition). On this sequence if $t_k>0$,

~~~math
       \inf_{h,\theta,k}\ \frac Sn
            \sum_{j\lt n}\min\{1,t_j^2/t_k^2\}\longrightarrow\infty,
       \qquad
       \sup_{h,\theta,k}\frac{t_k^2}{\sum_{j\lt n}t_j^2}
                                                    =o(S/n).           \tag{9}
~~~

Here is a direct proof. Write $H$ for the log measure there, so $S\sim nH$, $H\to0$, and the unit of degree $d\le\sqrt n$ used in that proof has $d\ln(3n)=o(nH)$. Take $m=\lfloor\eta n/2\rfloor$, and replace the walk by the one on its first $m$ positions, with $M_j^{(m)}$ denoting its returns. We claim

~~~math
        \ln M_j^{(m)}=-mH+o(mH)
            \qquad (j=\lceil mH\rceil,\ \lceil2mH\rceil).
~~~

For the lower bound, a sum of $j$ independent powers has log support at most $mH+O(d\ln(3n))$ by counting before reduction at the unit. Indeed, each conjugate $z$ gives modulus at most $j\max(1,|z|^m)$, and two distinct sums cannot lie together in a box of side $1/4$ in the real and complex embedding coordinates since the resulting absolute norm would be below one. Use the collision probability bound from Cauchy–Schwarz.

For the upper bound put $R=|m^{-1}\sum_{i<m}z_i(a)|$. Then $R^{2j}\le e^{-mH(1-R)}$. The normalized integral of $\exp(H\sum_{i<m}\Re(e^{\mathrm i \phi}z_i(a)))$ over $\phi$ is at least $c e^{mH R}/\sqrt{mH}$ by using angles within $(mH)^{-1/2}$ of the maximum. After averaging over $a$ this same integral is at most $\exp(o(nH))$. Indeed the expansion of the exponential before integration has nonnegative coefficients in characters, so omitting $\phi$ and adjoining all positions through the first $3n$ only increases the average. Now apply the moment bound in the sharp Fourier transition proof. This gives the claimed upper bound.

Log convexity of the moments therefore implies $1-M_{j+1}^{(m)}/M_j^{(m)}\to0$ at $j=\lceil2mH\rceil$. Every tested $k$ is the center of a segment of length $2m-1$ inside the original word. Use (7) for that segment at this exact walk time, after the integer amplification in (8). A bounded value of $`H\sum_{i<n}\min\{1,t_i^2/t_k^2\}`$ would give bounded $j B/m$ and $B/m\to0$ there. Formula (7) would force the amplified deviation to vanish, contradicting $V\ge\sqrt2$. This proves (9).

There is a test which eliminates $S$ from the comparison. Set $\theta=0$ and maximize $t_k^2/\sum_{j<n}t_j^2$ over nonzero frequencies and all $k$, obtaining $\Lambda_n$. Write $\Lambda_n^\eta$ for the maximum restricted to the interior range above. Then on this same sequence

~~~math
                  \Lambda_n^\eta/\Lambda_n\longrightarrow0 .          \tag{10}
~~~

Indeed the [lower bound at a reducing prime (4)](../2026-12-18/the-largest-fraction-of-square-phase-energy-at-an-ordinary-power.md#the-lower-bound-at-a-reducing-prime) gives $\Lambda_n\ge(2-o(1))H$. In that formula the endpoint projection is at least $1-e^{-2H}$ and the approximation cost is $`O(d\sqrt n\,e^{-(\ln p-(n-1)H)/d})=o(\sqrt H)`$ since $d\le\sqrt n$ and $d\ln(3n)=o(nH)$. Equation (9) now gives (10). It would suffice for uniform growth to prove $\Lambda_n^\eta\ge c\Lambda_n$ for one fixed pair $c,\eta>0$ at every sufficiently large eligible input with $\Lambda_n$ small.
