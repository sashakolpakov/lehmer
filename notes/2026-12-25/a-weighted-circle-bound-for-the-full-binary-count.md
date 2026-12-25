# A weighted circle bound for the full binary count

## An explicit correction at every multiplier

Take an odd prime $p$, $1\le n\le\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Use natural logarithms. Put

~~~math
 g=\frac1n\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|,\qquad
 t=\ln n,\quad Z=t/\ln t,\quad L=\ln Z,\quad
 Y=\tfrac43 Z^2 L,\quad \rho_*=\tfrac4{27}t Z^3 .
~~~

Use the [finite prime maxima](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier). Explicitly, give $1$ weight $u_1=1$ and primes $q\le 2Y$ weights $u_q\ge0$. Let $j$ run over these indices, with zero weights contributing zero. Set

~~~math
 \begin{aligned}
  c&=\tfrac32-\ln4,\qquad B=\sum_j u_j,\qquad
  S=\sum_j u_j^2,\qquad \rho=2B\sum_j j u_j/S,
  \\ \lambda&=\frac{2\sum_q u_q\ln q+\sum_j u_j^2\ln(u_j/B)}S-c,
  \qquad F_i(t)=\max_u\frac{\lambda-t+i(\ln(\rho t/2)+1)}{\rho}
               \quad (i=0,1).
 \end{aligned}
~~~

**Theorem.** Uniformly as $n\to\infty$, with $C_{\rm tr}=\ln(4\pi)+\gamma+1$ and $\gamma$ Euler's constant,

~~~math
 \boxed{\displaystyle
  \rho_*(g-F_1(t))\ \ge
       \ \frac8{135}\sqrt L+C_{\rm tr}+0.0154-o(1).}                     \tag{1}
~~~

The bound also holds with the log support replaced by minus the log maximum point mass for independent fair bits, hence by any Rényi entropy of nonnegative order. One may replace $x$ by any nontorsion algebraic unit and take the sum in its number field. For such a unit of degree $d$ and log Mahler measure $H$, set $t=\ln d$ and use the parameters at this $t$. Then uniformly as $d\to\infty$,

~~~math
 \boxed{\displaystyle
  \rho_*(H-F_0(t))\ \ge
       \ \frac8{135}\sqrt L+C_{\rm tr}+0.0154-o(1).}                     \tag{2}
~~~

The change from the [prime square bound](the-prime-square-term-in-the-ordinary-binary-count.md#a-bound-for-the-whole-word) is in the constant after $\sqrt L$. The proof replaces the [close-pair loss in the Taylor rows](../2026-12-24/a-strict-loss-in-the-confluent-vandermonde-bound.md#passing-to-the-prime-weights) by a finite inequality on the circle. The weights on the prime lists enter through their entire distribution. No hypothesis on dissociated positions is needed. Both maxima are still asymptotic to $(9/4) Z^{-3}$, so this does not give a uniform positive rate.

## A finite inequality for two sets of weights

Consider distinct points $z_i$ on the unit circle of weights $w_i>0$. Partition them into two groups $I,J$ and write $N=\sum_i w_i$, $Q=\sum_{i\in J} w_i^2>0$. For $i\in I$ suppose $N/w_i$ is sufficiently large. Let $K\ge2$ be an integer with $KQ\ge N^2$. Define

~~~math
 \begin{aligned}
 b&=2/9,\qquad f_j=\min\{1,j/(bK),(K-j)/(bK)\}\quad(0\le j\le K),
 \\ D&=\sum_{j=0}^K f_j^2,\qquad
 M=\frac{(\sum_{j=0}^K f_j)^2}{D},\qquad
 C_K=\frac K{12(6/5)b^2D}.
 \end{aligned}
~~~

For arbitrary $0\le v_i\le w_i$ on $J$ put

~~~math
 \mathcal D=
 \frac{M\sum_{i\in J}(2w_i v_i-v_i^2)-2N\sum_{i\in J}v_i+
                  (\sum_{i\in J}v_i)^2}{2C_K K}.
~~~

We prove

~~~math
 \boxed{\displaystyle
 \sum_{i\ne j} w_i w_j\ln|z_i-z_j|
 \ \le\ \sum_{i\in I} w_i^2(\ln(N/w_i)+c)
             + Q\ln K-Q+\frac{N^2}{K}-\mathcal D .}                  \tag{3}
~~~

The sum is over ordered pairs. The choice $v_i=0$ is allowed. By the [folding argument](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) the same bound applies at nonzero complex nodes with the distance replaced by $|z_i-z_j|/\max(|z_i|,|z_j|)$. The right side depends on the weights alone.

### Spreading the first group on the circle

On $\mathbb R/\mathbb Z$ let $e(s)=\exp(2\pi i s)$, $V(s)=-\ln|1-e(s)|$, and $`\mathcal E(\nu)=\int(V*\nu)\,d\nu`$. We first replace each point in $I$ by a bounded density of the same mass. For an individual weight $w$ set $T=N/w$. We need a probability density $\nu$ and a number $\delta\ge0$ such that

~~~math
        V*\nu\le V+\delta,\qquad
          \mathcal E(\nu)+2(T-1)\delta\le\ln T+c+o(1).                \tag{4}
~~~

Here the error may be made arbitrarily small for each fixed input.

Apply the [circle maximum formula (5)](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap) to $P=(1-X)^m$ and $k=\lceil(T-1)m\rceil$ shifts. Divide the optimizing density and the nonnegative error constant by $m$, calling the results $\nu,\delta$. The potential identity gives the first inequality, holding everywhere by continuity away from zero. The second left side is bounded by $(2\ln T_P(k)+m)/m^2$, where $T_P(k)$ is the Euclidean volume of the $k$ fitting shifts. The log measure of $P$ is zero.

For completeness, this volume equals the volume of the $m$ rows $(\binom{j}{a})_{0\le j<k+m}$ for $0\le a<m$. The two families are orthogonal complements by the vanishing Taylor coefficients at one, and both have a unit minor on complementary sets of columns by triangularity. On the rows use the [Chebyshev bound](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) to obtain

~~~math
             2\ln T_P(k)\le m^2(\ln((k+m)/m)+c)+O(m\ln(2m)).
~~~

Letting $m\to\infty$ proves (4).

Translate $w\nu$ to the position of the point being replaced. Its interaction in both directions with the other mass increases by at most $2w(N-w)\delta$, and its new self interaction is $w^2\mathcal E(\nu)$. This applies successively even when some of the other mass has already been spread out. Write $\mu$ for the resulting measure of mass $N$, and $\mathcal E^\circ(\mu)$ for its $V$ interaction with only the atomic self terms omitted. Thus the original off-diagonal $V$ interaction is at least

~~~math
       \mathcal E^\circ(\mu)-\sum_{i\in I}w_i^2(\ln(N/w_i)+c)-o(1).
~~~

The subsequent bounds are uniform in the replacement densities.

### A minorant on the remaining atoms

Put $W(z)=\sum_{|j|<K}(K-|j|)z^j$, so $W(e(s))=|\sum_{j=0}^{K-1}e(js)|^2$. For $0<r<1$ write

~~~math
   P_r(s)=\frac{1-r^2}{|1-re(s)|^2},\qquad
   Q_r(s)=P_r(s)\left(1-\frac{W(e(s))}{W(r)}\right),
   \qquad A(s)=\int_0^1 (Q_r(s)-1)\frac{dr}{2r}.
~~~

The analogous integral with $P_r$ equals $V(s)$ by the logarithmic series. Thus $A\le V$, with equality at all nonzero multiples of $1/K$ modulo one. For $n\ge0$ the Fourier coefficient of $Q_r$ is

~~~math
       \frac1{W(r)}\sum_{j=n+1}^{K-1}(K-j)(r^{n-j}-r^{j-n}).
~~~

Indeed the coefficients of $P_r$ are $r^{|n|}$, so all terms with $j\le n$ cancel. These formulas give a finite trigonometric polynomial

~~~math
             A(s)=-\kappa+\sum_{n=1}^{K-2} a_n\cos(2\pi n s),
                        \qquad a_n\ge0 .
~~~

For the constant term, summing the geometric series in $(1-\widehat Q_r(0))/(2r)$ gives

~~~math
 \kappa=\int_0^1
     \left(\frac{d}{dr}\frac{(1-r^2)r^{K-1}}{2(1-r^K)}
            +\frac{(1-r)^2r^{K-2}}{2(1-r^K)}\right)\,dr
           \ \ge\ 1/K.                                               \tag{5}
~~~

Summing $A$ over the $K$ grid points gives $A(0)=\ln K-K\kappa$ since $\prod_{j=1}^{K-1}|1-e(j/K)|=K$. Consequently

~~~math
 \begin{aligned}
  \mathcal E^\circ(\mu)
    &\ge -\kappa N^2-Q A(0)+\sum_{n=1}^{K-2}a_n|\widehat\mu(n)|^2
    \\ &\ge -Q\ln K+Q-N^2/K+\sum_{n=1}^{K-2}a_n|\widehat\mu(n)|^2 .
 \end{aligned}                                                       \tag{6}
~~~

For $1\le n<K$ put $s=K-n$, interpreting $a_{K-1}=0$. We have

~~~math
               a_n\ge 2\zeta(3)(s^3-s)/K^4.                          \tag{7}
~~~

Indeed $a_n$ is the integral of $\widehat Q_r(n)$ against $dr/r$. With $r=e^{-u}$ one has $W(r)=(\sinh(Ku/2)/\sinh(u/2))^2$. Bound $\sinh((j-n)u)$ and $\sinh(u/2)$ below by their arguments. Now $\sum_{j>n}^{K-1}(K-j)(j-n)=(s^3-s)/6$ and

~~~math
                 \int_0^\infty\frac{u^3\,du}{\sinh^2(Ku/2)}
                                      =24\zeta(3)/K^4
~~~

by expanding the denominator in exponentials. This proves (7).

### Extracting the contribution from unequal weights

Use the nonnegative trigonometric polynomial

~~~math
   F(s)=\frac1D\left|\sum_{j=0}^K f_j e(js)\right|^2
                    =1+2\sum_{n=1}^{K-2} k_n\cos(2\pi n s).
~~~

It has $F(0)=M$. With $s=K-n$, the coefficient $k_n=D^{-1}\sum_{j=0}^{s}f_j f_{j+n}$ satisfies

~~~math
             0\le k_n\le\frac{s^3-s}{6b^2 K^2 D}\le C_K K a_n ,
~~~

using $f_j\le j/(bK)$, $f_{j+n}\le(s-j)/(bK)$ and $\zeta(3)>6/5$ by the first ten terms and integral comparison for the tail. Hence

~~~math
     2C_K K\sum_{n=1}^{K-2}a_n|\widehat\mu(n)|^2
                           \ge \iint F(x-y)\,d\mu(x)d\mu(y)-N^2 .
~~~

For a sharper estimate let $\nu$ be the atomic submeasure of $\mu$ with weights $v_i$. The $F$ interaction of $\mu-\nu$ is at least $(N-\sum v_i)^2$ by nonnegative Fourier coefficients. The difference between the interactions of $\mu$ and $\mu-\nu$ is at least $M\sum(2w_i v_i-v_i^2)$ by pointwise nonnegativity and the atomic diagonal alone. Subtraction of $N^2$ proves that the Fourier sum in (6) is at least $\mathcal D$. Combining with (4) and letting the replacement errors tend to zero proves (3).

## Applying the bound at the prime maximum

We use the [precision estimates (3)–(7) for the prime and prime square weights](the-prime-square-term-in-the-ordinary-binary-count.md#precision-of-the-maximizing-weights). In either (1) or (2) it suffices to work on sequences where the left side is at most $(8/135)\sqrt L+O(1)$. Write $d_0$ for the degree after multiplying each class of conjugates with torsion ratios, and use maximizing weights for the relevant $F_i$. Include the prime square weights from [the additional lists](the-prime-square-term-in-the-ordinary-binary-count.md#the-new-powers-in-the-determinant). Each list has $d_0$ nodes. Denote the resulting sums of weights and squared weights per list index by $B',S'$ respectively, so $N=d_0B'$.

In (3) use group $I$ for the original roots, including any representatives of pairs obtained by [combining reciprocal points](../2026-12-24/the-unit-circle-at-the-finite-prime-bound.md#combining-charges-at-nearby-nodes). Their weights are one or two. Use group $J$ for all prime and prime square lists. Thus $Q=d_0(S'-1)$, where $S'$ refers to the weights before combining. We have

~~~math
             B'\sim Z/2,\qquad S'\to3/2,\qquad Q\sim d_0/2 .
~~~

For continuous $\psi$ on a fixed interval containing the scaled light weights, with $\psi(0)=0$,

~~~math
        \frac1{d_0 Z^2}\sum_{i\in J}\psi(Zw_i)
                          \ \longrightarrow
                     \ \frac49\int_0^{3/2}\psi(x)\,dx .                 \tag{8}
~~~

Indeed $Zu_q$ is bounded and differs by $o(1)$ from $\tfrac32(1-q/Y)_+$ uniformly for $q/Y\ge L^{-2}$. The omitted primes and the added prime squares number $o(Z^2)$. The limiting density of $q/Y$ after division by $Z^2$ is $2/3$ on $[0,2]$ by the prime number theorem. The change of variables gives (8), including for $\psi(x)=x^2\ln x$ continued by zero.

Take

~~~math
       \xi=17/16,\qquad K=\lceil\xi N^2/Q\rceil,\qquad
       h=19/20,\qquad v_i=(w_i-h/Z)_+ .
~~~

Compare (3) with $\sum_i w_i^2(\ln(N/w_i)+c)$, evaluated with the same representatives. From $K\sim \xi d_0 Z^2/2$ and (8), the saving divided by $d_0S'$ before including $\mathcal D$ tends to

~~~math
 \begin{aligned}
  &\lim\frac{Q}{d_0S'}
      \left(\ln(NZ/K)+c+1-\frac{N^2}{KQ}
           -\frac1Q\sum_{i\in J} w_i^2\ln(Zw_i)\right)
  \\ &\hspace{18mm}=\frac{c-\ln(3/2)+1/3-\ln\xi+1-1/\xi}{3}.
 \end{aligned}                                                       \tag{9}
~~~

The two moments for the Fourier contribution follow from (8),

~~~math
 \begin{aligned}
     \frac{\sum v_i}{d_0 Z}&\longrightarrow
                \frac49\int_h^{3/2}(x-h)\,dx=\frac{121}{1800}=a_1,
     \\ \frac{\sum(2w_i v_i-v_i^2)}{d_0}&\longrightarrow
                \frac49\int_h^{3/2}(x^2-h^2)\,dx=\frac{2057}{13500}=a_2 .
 \end{aligned}
~~~

Integrating the piecewise linear function defining $f_j$ and its square gives $\sum f_j/K\to1-b$ and $D/K\to1-4b/3$. Thus $M/K\to49/57$ and $C_K\to1215/608$. Consequently

~~~math
 \lim\frac{\mathcal D}{d_0 S'}=
     \frac{(49/57)(\xi/2)a_2-a_1+a_1^2}{(3/2)(1215/608)\xi}
                       =\frac{6778904}{3136978125}.                   \tag{10}
~~~

The sum of (9) and (10) is greater than $0.0154185$. For a rational check combine the logs as $-\ln(51/8)$ in the numerator of (9). Use the first 32 terms of $2\sum_{j\ge0} y^{2j+1}/(2j+1)$ at $y=43/59$, with remainder at most $2y^{65}/(65(1-y^2))$.

## Returning to the growth rate

The savings (9)–(10) are independent of all choices of the original pair representatives. They therefore remain in addition to the reciprocal pair saving on averaging over representatives. In [the determinant estimate (8)](the-prime-square-term-in-the-ordinary-binary-count.md#the-new-powers-in-the-determinant) we can take $\delta=0.0154$, since that estimate divides the log squared determinant by $d_0$ and uses the saving $S'\delta$. This replaces its earlier close-pair estimate and does not count that estimate a second time.

Explicitly, write $\Delta$ for the absolute discriminant of the reduced polynomial and $\eta$ for the fraction of its roots off the unit circle. Applying [the prime square evaluation (9)–(10) and the degree correction](the-prime-square-term-in-the-ordinary-binary-count.md#evaluating-the-gain) gives, for $(r,i)=(g,1)$ or $(H,0)$,

~~~math
 \rho(r-F_i(t))\ge \frac8{135}\sqrt L+\frac{\ln\Delta}{d_0}
       +\frac{\eta}{S}\ln_+\frac{e^{-c}\eta}{B'\ln M(P)}
       +0.0154-o(1),
~~~

where $P$ is the reduced polynomial and $\ln_+ x=\max(0,\ln x)$. Here $`\rho/\rho_*=1+O((\ln L)/L)`$, so we can replace $\rho$ by $`\rho_*`$ at cost $o(1)$ on the sequences under consideration. Since $\Delta\ge1$ and $B'\ln M(P)\asymp Z^{-2}$, the upper bound on those sequences forces $\eta=O(1/L)$. The [trace field estimate (6)](../2026-12-24/the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field) gives $\ln\Delta/d_0\ge C_{\rm tr}-\eta-o(1)$. This proves (1) and (2).
