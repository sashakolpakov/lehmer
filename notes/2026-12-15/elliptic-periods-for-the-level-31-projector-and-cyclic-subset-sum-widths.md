# Elliptic periods for the level-31 projector and cyclic subset-sum widths

The generating function of the level-31 Hecke iterates after a first drop belongs to the span of five periods of one elliptic family and two elementary algebraic functions. Both the family and the seven functions are independent of the first missing index. At the ordinary point $z=1$, three fixed real periods and a rational number suffice. The value there determines the logarithm of the first missing index to bounded additive error. The same three periods give an exact formula for a statistic of ordinary subset sums in a prime field.

## The elliptic family

For rational input weights $c_m$, set $a_n=\sum_{m\mid n}m c_m$ and $(T_q a)_n=a_{qn}+q a_{n/q}$, interpreting the second term as zero if $q\nmid n$. Define

~~~math
 K=(2T_2+T_3)/10,\qquad
 D_c(z)=\sum_{k\ge0}(K^k a)_1 z^k.
~~~

Assume only that finitely many $c_{2^r3^s}$ are nonzero. Put $v=10/z$, $a=\sqrt8$, $b=\sqrt3$, $t=(v-4)/2$, and

~~~math
 Q_v(X)=(8-X^2)((v-2X)^2-12),\qquad
 J_f(v)=\frac1\pi\int_{-a}^{a}\frac{f(X)\,dX}{\sqrt{Q_v(X)}} .
~~~

Use the positive square root for large positive $v$. As an identity of germs there, $D_c(10/v)$ lies in the $\mathbb Q(v)$-span of

~~~math
 1,\quad\sqrt{(v-4)^2-32},\quad
 J_1,\quad J_X,\quad J_{X^2},\quad J_{1/(X-3)},\quad J_{1/(X-t)}.       \tag{1}
~~~

Thus the drop can change the rational coefficients but all finite drops use the same elliptic family. The four branch points in increasing order for large $v$ are $-a,a,v/2-b,v/2+b$. A cross-ratio taking these points to a Legendre configuration is $\lambda=4ab/((v/2)^2-(a-b)^2)$. Putting $H=(v/2)^2-(a-b)^2$, the Legendre substitution gives $J_1(v)=K_{\rm ell}(\sqrt\lambda)/(\pi\sqrt H)$, where $K_{\rm ell}$ uses the modulus convention. This modular parametrization concerns the holomorphic period. The other periods allow meromorphic differentials with poles. [NIST on the elliptic modular function and nome](https://dlmf.nist.gov/23.15)

To prove (1), write $V_{q,-1}=0$, $V_{q,0}=1$, $V_{q,1}=X$, $V_{q,r+1}=XV_{q,r}-qV_{q,r-1}$. Put $U_{q,r}=V_{q,r}-V_{q,r-1}$ and let $d\omega_q(X)=\sqrt{4q-X^2}\,dX/(2\pi q)$ on its real interval. In the basis $V_{q,i}$, the functional with moments $q^r\mathbf1_{i\ge r}$ has density $qU_{q,r}/(q+1-X)$ relative to $\omega_q$. This follows by subtracting the two cumulative moment formulas through $r$ and $r-1$, taking the latter to be zero for $r=0$. The recurrence identifies the operator $T_q$ on these moments with multiplication by $X$. [Local moment formula, equation (1)](the-local-hecke-spectral-measure-of-the-first-drop-generating-function.md#one-prime-and-one-signed-measure)

Taking the product gives the exact resolvent

~~~math
 D_c(10/v)=6v\iint\frac{P(X,Y)\,d\omega_2(X)d\omega_3(Y)}
                      {(3-X)(4-Y)(v-2X-Y)},\qquad
 P=\sum_{r,s} c_{2^r3^s}U_{2,r}(X)U_{3,s}(Y).
~~~

Indeed the moments in the product basis are precisely $a_{2^i3^j}$. For the inner integration use the semicircle Cauchy transform $G_q(w)=(w-\sqrt{w^2-4q})/(2q)$, with $wG_q(w)\to1$ at infinity. This formula also follows by expanding in the orthogonal polynomials $V_{q,i}$. Polynomial division in $Y$ and the identity

~~~math
 \frac{1}{(4-Y)(w-Y)}=
 \frac{1}{w-4}\left(\frac1{4-Y}-\frac1{w-Y}\right),
 \qquad w=v-2X ,
~~~

leave two kinds of terms. The rational terms have only possible simple poles in $X$ at $3,t$, and their $\omega_2$ integrals belong to the span of $1,\sqrt{(v-4)^2-32}$ by $G_2(3)$ and $G_2(t)$. Here $G_3(4)=1/3$, and all polynomial semicircle moments are rational. The remaining terms carry $\sqrt{(v-2X)^2-12}$. On multiplying by the density of $\omega_2$ they are $1/\pi$ times $F(X)dX/\sqrt{Q_v(X)}$, with $F$ rational in $v,X$ and only possible simple finite poles at $3,t$.

For the polynomial part of $F$, subtract multiples of the exact differentials

~~~math
 d(X^h\sqrt{Q_v})=
 \left(hX^{h-1}Q_v+\tfrac12 X^h Q'_v\right)\frac{dX}{\sqrt{Q_v}},
 \qquad h\ge0 .
~~~

Their numerators have degree $h+3$ with nonzero leading coefficient and their integrals vanish at the two branch endpoints. This leaves exactly the five possible numerators in (1).

The space in (1) is stable under $v$-differentiation. For each period differentiate under the integral for large $v$. The numerator acquires at most double poles at $3,t$ and simple poles at the moving roots of $Q_v$. The two fixed branch roots introduce no poles because $\partial_v Q_v$ is divisible by $8-X^2$. At a nonbranch pole $s$, $d(\sqrt{Q_v}/(X-s))$ removes a double pole with nonzero leading coefficient $-Q_v(s)$. At a moving branch root $s$ it removes a simple pole with leading coefficient $-Q'_v(s)/2$. All these primitives vanish at the fixed endpoints. Perform the removals at conjugate moving roots together so the coefficients remain rational in $v$, then reduce the polynomial part as above. The two elementary functions are also closed under differentiation in their rational span. Consequently every such $D_c$ satisfies a scalar linear differential equation over $\mathbb Q(v)$ of order at most seven. The coefficient degrees can depend on the finite support.

## A single elliptic curve at the ordinary point

At $z=1$ the resolvent is regular since $2\sqrt8+\sqrt{12}<10$. Now $v=10$ and $t=3$. In the integral above the possible double pole at $3$ in the rational part uses only $G_2(3)$ and $G'_2(3)$, both rational. For the radical part $Q_{10}(3)=-4$, so subtracting a multiple of $d(\sqrt{Q_{10}}/(X-3))$ removes the double pole.

An exact identity eliminates its remaining simple-pole period. Set $Z=i\sqrt{Q_{10}(X)}/2$, $C=X^2-5X+7$ and $A=(C+Z)/(5(X-3))$. Then

~~~math
 Z^2=(X^2-8)((X-5)^2-3),\qquad C^2-Z^2=25(X-3)^2.
~~~

Along the integration interval $|A|=1$ and $\Re A<0$ since $C>0$ and $X<3$. The endpoints both give $A=-1$. A continuous logarithm in the open left half-plane therefore has zero change between the endpoints. Differentiating the norm identity gives

~~~math
  d\log A=\left(C'-\frac{C}{X-3}\right)\frac{dX}{Z}
          =\left(X-3-\frac1{X-3}\right)\frac{dX}{Z}.
~~~

Consequently $J_{1/(X-3)}(10)=J_X(10)-3J_1(10)$, so the entire specialization satisfies

~~~math
 D_c(1)\in\mathbb Q+\mathbb Q J_1(10)+\mathbb Q J_X(10)
                         +\mathbb Q J_{X^2}(10).                      \tag{2}
~~~

All the rational coefficients in (2) can be computed by the divisions just given. The curve has $j=22^6/15000=14172488/1875$, obtained by substituting $v=10$ in $256(1-\lambda+\lambda^2)^3/(\lambda^2(1-\lambda)^2)$. This specializes to the same curve for every input.

The remaining differential $X\,dX/Z$ has opposite nonzero residues at the two points at infinity. Their difference has infinite order. Indeed put $Q_0=X^2-5X-11/2$, $T=Z+Q_0$, $x=2T$ and $y=4TX-10T+25$. The identity $Z^2-Q_0^2=25X-825/4$ gives the birational model

~~~math
                   y^2=x^3+47x^2+575x+625 .
~~~

At one infinity $x$ has a pole, and at the other $x\to0$, $TX\to-25/2$, giving $(0,-25)$. The tangent formula at this point gives $x(2P)=341/4$. The integral short Weierstrass model with coordinates $(9x+141,27y)$ still has a nonintegral first coordinate at $2P$. Nagell–Lutz implies that $P$ has infinite order. Thus no rational function has divisor a nonzero multiple of the difference of the two infinities. This explains which third-kind differential survives the elementary logarithmic reduction above, without asserting independence of the three real period values. [Nagell–Lutz integrality for rational torsion](https://math.mit.edu/classes/18.783/2025/ProblemSet3.pdf#page=1)

## Locating a finite transition by its value on the curve

Suppose the weights on the indices $2^i3^j$ lie in $[0,1]$, equal one below $M$ and vanish at and above $BM$, for fixed $B\ge1$ and $M\ge1$. Then

~~~math
             D_c(1)=\frac{5}{\log6}\log M+O(1+\log B).                  \tag{3}
~~~

The implied constant is absolute. For the actual score bits $c_m=(G_{64m^6}/1024)\bmod2$ after a first drop, $M$ can be taken as the least zero prime to 31 and $B=(17/6)^{1/6}$. If the benchmark persists, all smooth-index weights equal one, giving the exact pole $D_c(z)=1/(1-z)$. [Score transition and reflected walk](a-positive-hecke-projector-for-the-first-drop-generating-function.md#a-gaussian-transition-at-the-first-missing-score)

For (3), use the reflected walk $I_k,J_k$ on nonnegative pairs starting at zero with attempted steps $+e_1,-e_1,+e_2,-e_2$ of probabilities $4/10,2/10,3/10,1/10$. A negative step at zero stays in place. Conjugating $K$ by the two divisor partial sums gives $(K^k a)_1=\mathbb E c_{2^{I_k}3^{J_k}}$. Write $I_k\log2+J_k\log3=S_k+R_k$, where $S_k$ sums the unrestricted log increments of mean $u=(\log6)/5$ and $R_k$ is the weighted sum of the depths of the two running coordinate minima. It is increasing and $\mathbb E\sup_k R_k\le\log2+\tfrac12\log3$: the coordinate hitting probabilities at depth $j$ are bounded by $2^{-j}$ and $3^{-j}$ by the exponential martingales.

For $L>0$, let $T$ be the first time $S_k+R_k\ge L$. It has finite mean since $\Pr(T>k)\le\Pr(S_k<L)$ decays exponentially for $k\ge 2L/u$, by the bounded increments and positive drift. The overshoot at $T$ is at most $\log3$. Wald's identity gives $u\mathbb E T=\mathbb E S_T=L+O(1)$. At each of the times $k<T$ the reflected size is below $L$. For $j\ge1$ a return below $L$ at time $T+j$ implies $S_{T+j}-S_T<0$, since $R_{T+j}\ge R_T$. The probability of this event is $O(e^{-cj})$ by independence after $T$ and positive drift. The expected total number of visits below $L$ therefore equals $L/u+O(1)$. At $L=0$ it vanishes. Squeeze $D_c(1)$ between the occupation counts at $\log M$ and $\log(BM)$.

## Ordinary binary subset sums in a prime cycle

For a prime $p$, $x\in\mathbb F_p^\times$ and $0<\delta<1$, take the finite-support input

~~~math
 A_m=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:
                        \epsilon_i\in\{0,1\}\right\},\qquad
 c_m=\mathbf1_{|A_m|<p^\delta},\qquad
 M=\min\{m\ge1:|A_m|\ge p^\delta\}.
~~~

Each proper support grows by at least one at the next step, since a nonzero translate cannot preserve a proper nonempty subset of a prime cycle. Hence $M$ exists and (2)–(3) give a rational number plus a rational combination of three fixed periods with value $(5/\log6)\log M+O(1)$, uniformly in $p,x,\delta$.

Put $n=\lceil\log_2 p\rceil$. On any prescribed family of primes and eligible multipliers, a uniform bound $|A_n|\ge p^\eta$ for some $\eta>0$ is equivalent to the existence of $\delta>0$ such that

~~~math
              D_c(1)\le\frac5{\log6}\log\log p+O(1)
~~~

uniformly on that family. In the forward direction choose $0<\delta\le\eta$, giving $M\le n$. In the other direction (3) implies $M\le Cn$. Partition the first $M$ sites into at most $\lceil C\rceil$ blocks of at most $n$ positions. Each contributes at most $|A_n|$ endpoints, giving $p^\delta\le |A_M|\le |A_n|^{\lceil C\rceil}$. Thus a uniform period estimate would give the required positive exponent. The period dimension is fixed. Bounding the rational combinations arising from the actual supports remains open.
