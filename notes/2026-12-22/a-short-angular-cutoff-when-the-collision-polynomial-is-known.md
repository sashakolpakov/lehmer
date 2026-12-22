# A short angular cutoff when the collision polynomial is known

## One sum below the degree

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Put $d=\deg P$, $H=\ln M(P)$, and suppose $H\to0$. As in the [all-prime degree bound](a-degree-constraint-on-every-slow-prime-cycle.md#the-bound-at-an-individual-prime), put

~~~math
 Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad X=dZL,\qquad
 n=\lceil dZ^4 L^2\rceil .
~~~

For **any real cutoff** $0\lt k\le d$ use the finite sum

~~~math
 \begin{gathered}
    s_j=\sum_{P(z)=0}\left(\frac z{\max(1,|z|)^2}\right)^j,\qquad
    Q_P(k)=\sum_{1\le j\lt k}(1-j/k)^2\frac{|s_j|^2}{j},
    \\ A=1+Q_P(k)/X,\qquad R=L+d/k .
 \end{gathered}
~~~

**At every prime.** Take an $N$-bit prime $p$ and $x$ of order at least $N$ modulo $p$. Write $u$ for minus the natural logarithm of the probability that two independent fair subsets of $`\{0,\ldots,N-1\}`$ have equal sums of the powers $x^i$. Suppose $u=o(N)$. Then one can take $P$ with $P(x)=0\bmod p$, $H\ll u/N$ and, simultaneously for all the cutoffs,

~~~math
 \boxed{\displaystyle
     u\gg dZ\min\left\{
             \sqrt{\frac{L\ell}{A}},\,
             \left(\frac{L^2\ell^2}{R}\right)^{1/3}
                       \right\},\qquad
     \ell=\min(L,\ln(N/u)).}                                         \tag{1}
~~~

In fact (1) holds for every nontorsion irreducible factor of the collision polynomial in [the lift (2)](a-degree-constraint-on-every-slow-prime-cycle.md#the-polynomial-at-the-given-prime), including those that do not vanish at $x$. At least one vanishes there. All constants in (1) are absolute.

**On every mask.** At a complex root of $P$ let $F(I)$ be the largest number of subsets of $I$ giving the same sum of powers. Use

~~~math
      M=d Z\min\left\{
               \sqrt{\frac L A},\,
               \left(\frac{L^2}{R}\right)^{1/3}
             \right\}.
~~~

Uniformly for every nonempty $`I\subseteq\{0,\ldots,N-1\}`$,

~~~math
 \boxed{\begin{aligned}
     N=o(M)&\quad\Longrightarrow\quad \ln F(I)=o(|I|),
     \\ N\le C M&\quad\Longrightarrow\quad
            \ln F(I)\le(\ln 2-c_C)|I|
                  \qquad(C>0\text{ fixed})
 \end{aligned}}                                                       \tag{2}
~~~

for some $`c_C>0`$. The same holds at any root of $P$ modulo a prime $p$ if $M/d\to\infty$ and for some fixed $\eta>0$,

~~~math
                   \ln p\ge Q_P(k)/2+\eta M(1+d/k).                   \tag{3}
~~~

Here the positive constant in (2) may also depend on $\eta$. The prime assertion in (1) has no condition (3). In (2) the number of distinct sums is at least $`2^{|I|}/F(I)`$, and the collision entropy is at least $`|I|\ln 2-\ln F(I)`$.

For example take $k=d/L$. If $`Q_P(d/L)=O(X)`$, then

~~~math
        u\gg dZ L^{1/3}\ell^{2/3},\qquad
                          M\asymp dZ L^{1/3}.                         \tag{4}
~~~

Indeed $R=2L$ and $\ell\le L$. In particular $u\gg dZL$ if also $u/N\le H^\epsilon$ with fixed $\epsilon>0$. For the mask scale in (4) one can even allow $`Q_P(d/L)=O(X L^{1/3})`$. This test uses only frequencies below $d/L$. The [earlier mask bound](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#the-positive-rate) gives a longer range $dZ\sqrt L$ under the hypothesis $`J_P(n)=O(X)`$ on the full determinant. There is no general upper bound of order $X$ proved here for the shorter sum.

## Comparing a factor and its multiple

For any monic integer polynomial $B$ with unit constant coefficient let $`m_B`$ be the sum of the Poisson probabilities at the folded roots $`z/\max(1,|z|)^2`$, using atoms on the boundary. Let $`D_B(W)`$ be the log volume of the first $W$ coefficient shifts and $`J_B(W)=D_B(W)-W\ln M(B)`$. The key comparison holds for arbitrary such polynomials $P\mid G$ of degrees $1\le d\le D$. Use any $k>0$ and any integer $`W\ge C_0D`$ with a sufficiently large absolute $`C_0`$. Then

~~~math
 \boxed{\displaystyle
   2J_P(W)\le Q_P(k)+2J_G(W+d)+D+\frac{2d(D-d)}k .}                  \tag{5}
~~~

For $`W\ge C_0d`$, without $G$, we also have

~~~math
                       J_P(W)\le Q_P(k)/2+dW/k .                     \tag{6}
~~~

Both estimates use $`V(t)=-\ln|2\sin\pi t|`$ on the circle of length one, with pairing $`\mathcal B(a,b)=\int (V*a)\,db`$ and energy $\mathcal E(a)=\mathcal B(a,a)$. The Fourier expansion of $V$ has cosine coefficients $1/j$ for $j\ge1$ and mean zero. Split the pairing into $`\mathcal B_0,\mathcal B_1`$ by inserting respectively the weights $`w_j=(1-j/k)_+^2`$ and $`1-w_j`$, and use the same subscripts for energies. Thus $`\mathcal E_0(m_P)=Q_P(k)`$.

Two kernel facts give the estimate. First, $`w_{|j|}`$ for integer $j$ are the Fourier coefficients of a nonnegative density $U$ of integral one. Second, the kernel for $`\mathcal B_1`$ becomes nonnegative after adding the constant $1/k$. Indeed for either of the decreasing convex functions on the nonnegative half-line

~~~math
  a(t)=(1-t/k)_+^2,\qquad
  a(t)=
  \begin{cases}
      2/k-t/k^2&0\le t\le k,
      \\ 1/t&t>k ,
  \end{cases}
~~~

the series with coefficients $`a(|j|)`$ is a nonnegative mixture of Fejér kernels. The weight at order $r\ge1$ is $r(a(r-1)-2a(r)+a(r+1))$. Summation by parts against $`(1-|j|/r)_+`$ recovers $`a(|j|)`$, and the weights sum to $a(0)$, giving convergence in $L^1$. For the second function divide this mixture by two, since the cosine coefficients are twice the positive Fourier coefficients. These facts work also for nonintegral $k$.

Use the [density formula (6)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant). At width $W$ it supplies a density $\rho$ for $P$, with mass $d$ and $0\le\rho\le W+d$, such that

~~~math
           J_P(W)\le\mathcal B(m_P,\rho)-\tfrac12\mathcal E(\rho).
~~~

Completing the square gives $`\mathcal B_0(m_P,\rho)-\mathcal E_0(\rho)/2\le Q_P(k)/2`$. For (6), the nonnegative kernel for $`\mathcal B_1`$ after adding $1/k$ has integral $1/k$. Its pairing with $`m_P,\rho`$ is at most $d(W+d)/k$. Subtracting the constant contribution $d^2/k$ proves (6).

For (5) use $`m_P\le m_G`$ in the same nonnegative kernel to obtain

~~~math
       \mathcal B_1(m_P,\rho)
             \le \mathcal B_1(m_G,\rho)+d(D-d)/k .
~~~

Take the optimizing density $\nu$ for $G$ at width $W+d$. The density formula gives

~~~math
 \begin{gathered}
     V*(m_G-\nu)=h-\delta,\qquad h\ge0,\qquad\int h=\delta,
   \\ (W+d)\delta+\tfrac12\mathcal E(\nu)
                               \le J_G(W+d)+D/2 .
 \end{gathered}
~~~

Consequently

~~~math
    \mathcal B_1(m_G-\nu,\rho)=\int h(\rho-U*\rho)
                           \le (W+d)\delta .
~~~

The Fourier pairings with the bounded densities converge absolutely by Cauchy–Schwarz, and convolution with $U$ gives the low weights exactly. Completing the other square gives $`\mathcal B_1(\nu,\rho)-\mathcal E_1(\rho)/2\le\mathcal E_1(\nu)/2\le\mathcal E(\nu)/2`$. Combining the bounds proves (5).

## Proof at an individual prime

Take the collision polynomial $G$ in the lift cited above. It satisfies $D\ln(N/u)\ll u$, $`J_G(N-D)\ll u`$, and $\ln M(G)\ll u/N$. Let $P$ be any of its nontorsion irreducible factors. Use the [degree estimate (1)](a-degree-constraint-on-every-slow-prime-cycle.md#the-bound-at-an-individual-prime), which includes pure substitutions. In its notation

~~~math
    B=1+J_P(n)/X,\qquad
    y=\frac u{dZ},\qquad y^2 B\gg L\ell .                             \tag{7}
~~~

We can suppose $u\le X$, since otherwise (1) is immediate. Then $n/D\to\infty$. We have

~~~math
                         J_G(n+d)\ll u L/\ell .
~~~

Indeed if $n+d\le N-D$ use monotonicity. Otherwise apply the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) starting at $N-D$, where $\ln((N-D)/D)\gg\ell$ and $`J_G(N-D)+D\ll u`$. At the upper width $\ln((n+d)/D)=O(L)$ since $D\ge d$. Applying (5) at $W=n$ gives

~~~math
                  B\ll A+\frac{yR}{L\ell},
            \qquad L\ell\ll y^2 A+\frac{y^3 R}{L\ell}.
~~~

At least one of $y^2 A$ and $y^3R/(L\ell)$ is $\gg L\ell$. Solving each inequality for $y$ proves (1).

## The determinant estimate for a large class on a mask

First work at a complex root and suppose $P$ has no representation $`P=P_0(T^r)`$ with integer $r>1$. If the first conclusion of (2) fails, pass to a sequence with $N=o(M)$ and $`\ln F(I)\ge\epsilon |I|`$ for some fixed $\epsilon>0$. In particular $N>d$, since powers through exponent $d-1$ are independent. By [the mask lattice construction (4)–(5)](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#a-large-class-supplies-a-common-polynomial) there is a monic unit polynomial $G$ of degree $D$ with

~~~math
        P\mid G,\qquad D\lt N,\qquad
       D_G(aN)\ll_\epsilon N,\qquad H_G=\ln M(G)\ll_\epsilon 1 ,
~~~

where $a$ is a sufficiently large fixed integer. We have $N=o(dZ\sqrt L)$ and $n/D\to\infty$. The width comparison from $aN$ now gives $`J_G(n+d)\ll_\epsilon NL`$, since $\ln(aN/D)\ge\ln a$. Use (5) with $W=n$, $B$ as in (7) and $y=N/(dZ)$ to get

~~~math
             B\ll_\epsilon A+\frac{yR}{L},\qquad
     \frac{y^2 B}{L}\ll_\epsilon
             \frac{y^2 A}{L}+\frac{y^3 R}{L^2}=o(1).                 \tag{8}
~~~

The last equality uses exactly $N=o(M)$.

We give the contradiction for this form of (8) since $B$ can grow and the collision cost need not be small relative to $N$. The [powered list estimates (3)–(5)](a-degree-constraint-on-every-slow-prime-cycle.md#choosing-the-number-of-primes-using-the-determinant) apply with the parameter $\ell$ set to one, $N$ in place of $u$ and width $m=aN$. Here are the hypotheses and errors explicitly. We have

~~~math
        N=o(dZ\sqrt{L/B}),\qquad D\lt N,\qquad B=o(Z^2 L)
~~~

by (8) and $N>d$. Take $Y=Z^2\sqrt{LB}$, $w=\lceil dZ^2L^4\sqrt B\rceil$ and $T=\lceil dZ\rceil$. The powered lists in that proof for primes $Y/2\le q\le Y$ use only $P$, with $w/(dq)\gg L^3$, $qw/d$ bounded by a fixed power of $Z$, and $qH\ll\sqrt{LB}/Z=o(L)$. Thus their vectors $`v_q`$ satisfy

~~~math
         \|v_q\|^2\ll B ZL,\qquad
             \langle v_q,v_r\rangle\le C_1 YH\qquad(q\ne r).
~~~

For $G$ the only density estimates needed are energy $`O_\epsilon(N)`$, cap $aN+D$, and mean potential error $`O_\epsilon(1)`$. They follow from $`D_G(aN)\ll_\epsilon N`$ and the density formula since $aN/D\ge a$ is sufficiently large. Thus its vector $z$ satisfies $`\|z\|^2\ll_\epsilon N/d`$.

Discard primes for which $G$ shares a degree $d$ factor with the powered list. The number discarded is at most $D/d=o(Y/L)$ by disjointness. After this deletion the [correlation estimate (5)](a-degree-constraint-on-every-slow-prime-cycle.md#simultaneous-correlations) gives

~~~math
 \begin{aligned}
 \langle z,v_q\rangle \le {}&
       -(1-1/q)\ln q+(D/d)qH+H_G
       \\ & + O_\epsilon\left(
       1+\frac D T+\frac{D\sqrt B}{d Z L^2}
       +\frac{\sqrt{N B X}}{d\sqrt q}+\frac{B X}{d q}
                         \right).
 \end{aligned}
~~~

Indeed the bound for a shared factor of lower degree uses $`J_P(2qm)\ll BX`$ by width comparison since $m/d$ is bounded by a fixed power of $Z$, and the density bound just verified. The error $(D/d)qH$ is $o(L)$ by (8). We have $D/T=o(\sqrt L)$, $D\sqrt B/(d Z L^2)=o(1)$, $\sqrt{N B X}/(d\sqrt q)=o(\sqrt L)$ and $B X/(dq)\ll\sqrt{BL}/Z=o(L)$. Thus the inner products are at most $-(2-o(1))L$.

The average $v$ over the retained primes satisfies

~~~math
         \|v\|^2\ll B Z L^2/Y+YH\ll\sqrt B\,L^{3/2}/Z .
~~~

Here the number of primes retained is comparable to $Y/L$, as in the powered list estimate. It follows that $`\|z\|^2\|v\|^2\ll_\epsilon y\sqrt B L^{3/2}=o(L^2)`$ by (8). This contradicts Cauchy–Schwarz.

## Substitutions, primes and the positive rate

If $`P=P_0(T^r)`$ with $r$ maximal, take $\alpha$ a root. The $r$ classes of positions modulo $r$ give independent readings at $\alpha^r$ because the first $r$ powers of $\alpha$ are linearly independent over the field of $\alpha^r$. Thus the largest class sizes multiply. A violation with $`\ln F(I)\ge\epsilon|I|`$ gives the same bound per position on some nonempty class, at width at most $\lceil N/r\rceil$.

The log measure stays $H$. Folding commutes with taking powers, so $`s_j(P)`$ is zero unless $r\mid j$, and $`s_{rj}(P)=r s_j(P_0)`$. Hence $`Q_P(k)=r Q_{P_0}(k/r)`$. At degree $d/r$ and cutoff $k/r$ both $A$ and $R$ are unchanged, and the new scale is $M/r$. Since $r\le d\lt N$ in any complex violation, $\lceil N/r\rceil=o(M/r)$. This contradicts the preceding case.

At a prime under (3), suppose again $N=o(M)$ and $`\ln F(I)\ge\epsilon|I|`$. Increase $N$ to at least $d$ if needed, preserving $N=o(M)$ since $d=o(M)$. The same mask lattice construction gives a subclass of at least $`\exp(\epsilon |I|/2)`$ words whose pairwise differences, after trimming a common initial power, are divisible by $G$. Here $D\lt N$ and $`D_G(aN)\ll_\epsilon N`$ as before. The [saturation argument after (5)](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#a-large-class-supplies-a-common-polynomial) gives $G(x)=0\bmod p$ because the saturation index is at most $`\exp(O_\epsilon(N))\lt p`$ by (3). If $P$ and $G$ were coprime, the [shift index inequality (8)](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) at common width $aN$ would give

~~~math
 \begin{aligned}
   \ln p\le\ln|\mathop{\mathrm{Res}}(P,G)|
       &\le D_P(aN-d)+D_G(aN-D)
       \\ &\le Q_P(k)/2+O_\epsilon\big(N(1+d/k)\big).
 \end{aligned}
~~~

For the second line use (6) with $a$ sufficiently large and $H=o(1)$. This contradicts (3). Therefore $P\mid G$ and the subclass agrees at a complex root too, which we have excluded.

Finally the first line of (2) gives a fixed $b>0$ such that $`\ln F(I)\le |I|(\ln2)/2`$ for all $N\le bM$ eventually. Otherwise a diagonal sequence violates that line. At $N\le C M$ divide the interval into a bounded number of intervals of length at most $\max(1,\lfloor bM\rfloor)$ and choose one containing a largest number of the selected positions. Conditioning on the other digits preserves the bound on the conditional atom there, since shifting an interval multiplies the weights by a nonzero scalar. Single positions have two distinct readings. The selected interval contains at least a fixed positive proportion of $I$, proving the second line of (2).

The remaining issue is the possible concentration of angular energy below the chosen cutoff. Neither (1) nor (2) yields a uniform positive rate for arbitrary lengths.
