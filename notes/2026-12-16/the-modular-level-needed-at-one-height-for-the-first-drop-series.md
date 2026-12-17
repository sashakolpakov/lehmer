# Which modular weight fits the first-drop series at a single height

Let $G_k=\min_P 2^{\deg P}\|P^{[k]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[k]}$ raises all roots to the $k$th power with their multiplicities, and the norm sums absolute coefficients. Put $q=e^{2\pi iz}$ and
~~~math
 S=\{m\ge1:G_{64m^6}/1024\text{ is odd}\},\qquad
 L(z)=\frac54+\sum_{m\in S}\frac{m q^m}{1-q^m}.
~~~
When the degree-ten benchmark persists at all dyadic widths from 64, $S$ consists of all nonmultiples of 31. Then $L=(31E_2(31z)-E_2(z))/24$ is holomorphic of weight two on $\Gamma_0(31)$. A strict drop makes $S$ finite with $1\in S$. The level 31 comes from the orders of the roots of the benchmark polynomial modulo two. [Arithmetic alternatives](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Benchmark modular unit](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Weight-two Eisenstein transformation](https://websites.math.leidenuniv.nl/algebra/modularforms.pdf#page=41)

For any such finite $S$ fix a height $y>0$. Let $P_N(y)$ be the squared norm of the orthogonal projection of $L(x+iy)$ onto the restrictions of $M_2(\Gamma_1(N))$, divided by the squared norm of $L(x+iy)$. The norm is in $L^2(0,1;dx)$. Thus $P_N(y)$ is the fraction of Fourier energy captured, with the whole fitting form chosen afresh at each height. For $1/2<b<1$ let $N_b(y)$ be the least positive level with $P_N(y)\ge b$. Then
~~~math
                  N_b(y)\asymp_{S,b} y^{-1}\qquad(y\downarrow0).
                  \tag{1}
~~~
With persistence $N_b(y)\le31$ for every height. The lower bound in (1) holds simultaneously for all choices of forms and levels with $Ny\to0$. The upper bound comes from weight-one Eisenstein series at torsion points. In particular, unrestricted modular approximations at individual heights can fit either branch. An independent construction capturing more than half by a fixed margin along any sequence $y\downarrow0$ with $N=o(1/y)$ would prove persistence. The [fixed-form half bound](../2026-12-15/how-much-of-the-first-drop-series-can-any-fixed-modular-form-capture.md) gives the sharp half constant over fixed scalar directions.

At the explicit common level proportional to $(1+\ln(1/y))^4$, a first drop also gives a near-perfect **weight-one** fit. The benchmark has weight-one captured fraction at most one half in the limit. The two-weight test (8) therefore distinguishes both outcomes at a single prescribed sequence of levels.

## The parabolic substitution at each pole

We prove that for every fixed nonempty finite $S$,
~~~math
              \limsup_{j\to\infty}P_{N_j}(y_j)\le\tfrac12
              \quad\text{if }y_j\to0,\ N_j y_j\to0.                 \tag{2}
~~~
Write $C_r(z)=1/(1-e^{2\pi i(z-r)})$ for $r\in\mathbb Q/\mathbb Z$. Partial fractions give $L=b_0+\sum_r A_r C_r$, where $A_r=\#\{m\in S:mr=0\bmod1\}$ and the sum is over the finitely many $r$ with $A_r>0$. Indeed $\sum_{j=0}^{m-1}C_{j/m}=m/(1-q^m)$. Write $\langle f,g\rangle_y=\int_0^1 f(x+iy)\overline{g(x+iy)}\,dx$. Fourier orthogonality gives
~~~math
 \langle f,C_r\rangle_y=f(r+2iy),\qquad
 y\|L\|_y^2\longrightarrow \frac{1}{4\pi}\sum_r A_r^2.             \tag{3}
~~~
For the second formula distinct kernels have bounded inner product, and the squared norm of one kernel is $(1-e^{-4\pi y})^{-1}$.

Choose any sequence $f_j\in M_2(\Gamma_1(N_j))$ with $\|f_j\|_{y_j}=1$ and suppress $j$ in $y,N$. The constant term of each form has modulus at most one. Around every pole let
~~~math
                 F_{r,j}(w)=\sqrt y\,f_j(r+yw),\qquad \Im w>1.
~~~
Cauchy–Schwarz on the Fourier expansion bounds its modulus by $[y/(1-e^{-4\pi y(\Im w-1)})]^{1/2}$. Passing to a common subsequence gives locally uniform limits $F_r$. For any $s>1$,
~~~math
                  \sum_r\int_{\mathbb R}|F_r(t+is)|^2\,dt\le1.       \tag{4}
~~~
In fact the intervals $r+y[-A,A]$ are disjoint on the period circle for small $y$ and fixed $A$. The full horizontal norm at $sy$ is at most the norm at $y$ by Parseval. Take the limit on those intervals, then let $A$ increase.

For $r=a/c$ reduced with $c>0$, use the integer matrix with rows $(1-ac kN,a^2 kN)$ and $(-c^2 kN,1+ac kN)$, for any $k\in\mathbb Z$. It belongs to $\Gamma_1(N)$, fixes $r$, and its weight-two equation becomes
~~~math
 F_{r,j}\left(\frac{w}{1-vw}\right)=(1-vw)^2 F_{r,j}(w),
 \qquad v=c^2 kNy.                                                    \tag{5}
~~~
If $Ny\to0$, the parameter $v$ can approximate every fixed real number. For each $w$ with $\Im w>1$, take limits for real $v$ in a neighborhood of zero, so both arguments stay in this half-plane. Differentiation at zero gives $w^2F_r'(w)=-2wF_r(w)$. Thus $F_r(w)=B_r/w^2$. As $s\downarrow1$, (4) and $\int_{\mathbb R}(t^2+s^2)^{-2}dt=\pi/(2s^3)$ give $\sum_r|B_r|^2\le2/\pi$. By (3),
~~~math
 \lim y|\langle f_j,L\rangle_y|^2
     =\frac1{16}\left|\sum_r A_rB_r\right|^2
     \le \frac1{8\pi}\sum_r A_r^2.
~~~
Dividing by the second limit in (3) gives (2) for a sequence realizing the limsup, including a normalized best projection at each height where it is nonzero. This proves the lower half of (1) by contradiction.

There is a stronger necessary bound for fits whose captured fraction tends to one. They require $\liminf Ny\ge1$. Otherwise (2) handles any subsequence with $Ny\to0$. On a subsequence $Ny\to\lambda\in(0,1)$ choose phases so that $f_j$ differs from $L/\|L\|_y$ in horizontal norm by $o(1)$. The same Fourier bound transfers this to locally uniform convergence after rescaling. At $r=0$, where $A_0=|S|$, partial fractions and (3) give $F_0(w)=B/w$ for some $B\ne0$. Equation (5) with $c=k=1$ still holds in the limit on the open set where $\Im w>1$ and $\Im(w/(1-\lambda w))>1$. This open set is nonempty: in the coordinate $u=-1/w$ it is the intersection of two open disks of radius $1/2$ with centers separated horizontally by $\lambda$. The function $B/w$ violates (5) there. This proves the bound.

## A fit at level proportional to the inverse height

For $B\ge5$ and $0<m<B$, use the weight-one Eisenstein series
~~~math
 H_{m,B}(z)=\frac12-\frac mB+
       \sum_{d\ge1}\big(\mathbf1_{d\equiv m\bmod B}
                    -\mathbf1_{d\equiv-m\bmod B}\big)\frac{q^d}{1-q^d}
       \quad\in M_1(\Gamma_1(B)).
~~~
These are the explicit forms of Borisov and Gunnells. They also arise by taking the elliptic logarithmic derivative of the odd Jacobi theta function at the torsion section $u=mz$ for the period lattice $\mathbb Z+Bz\mathbb Z$. Grouping the displayed terms by their Fourier index gives precisely the authors' divisor-sum expansion. [Borisov and Gunnells, §2.1](https://sites.math.rutgers.edu/~borisov/pubs/pdf/highweight.pdf#page=2) · [Jacobi product](https://dlmf.nist.gov/20.5.E1)

Take $B>2\max S$. On $By\ge1$, uniformly in $x$,
~~~math
 H_{m,B}(z)=\frac12-\frac mB+\frac{q^m}{1-q^m}
                     +O(e^{-2\pi(B-m)y}).                              \tag{6}
~~~
Indeed the tails have part sizes $hB\pm m$ with $h\ge1$ and their denominators are bounded below. Consequently $A(z)=\sum_{m\in S}mH_{m,B}(z)$ differs from $L$ by $O_S(1)$ on this line, including its constant term.

Take $4\mid B$. The same series at $m=B/4$ gives $4H_{B/4,B}=1+O(e^{-\pi By/2})$ for $By\ge1$. Thus $f=4H_{B/4,B}A$ is holomorphic of weight two on $\Gamma_1(B)$ and (3) gives
~~~math
              \frac{\|L-f\|_y}{\|L\|_y}
                    \le C e^{-\pi By/2}+O_S(\sqrt y).                  \tag{7}
~~~
Here $C$ is absolute. Take $B=4\lceil K/(4y)\rceil$ with fixed $K$ large enough that the right side is eventually below $\sqrt{1-b}$. Orthogonal projection gives $P_B(y)\ge b$, proving (1). Taking $By\to\infty$ gives relative error tending to zero however slowly $By$ diverges.

## The two weights at the same prescribed level

Write $P_B^{(k)}(y)$ for the captured fraction in weight $k$ with group $\Gamma_1(B)$. For $0<y<1$ prescribe a single level in advance,
~~~math
        T=1+\ln(1/y),\qquad B(y)=31\left\lceil T^4/31\right\rceil .
~~~
Then the arithmetic alternatives give the following opposing estimates.
~~~math
 \begin{array}{c|cc}
       & P_{B(y)}^{(1)}(y) & P_{B(y)}^{(2)}(y)\\ \hline
 \text{benchmark persists} & \limsup_{y\downarrow0}\le1/2 & =1 \\
 \text{finite first drop} & 1-O_S(T^{-1}) & \limsup_{y\downarrow0}\le1/2
 \end{array}                                                          \tag{8}
~~~
Thus one weight captures asymptotically all the squared norm, unconditionally. A strict upper bound below one on the *best weight-one fit* along any sequence $y\downarrow0$ would already exclude a first drop. A weight-one capture above one half by a fixed margin along such a sequence would establish that a first drop exists.

For the finite branch the weight-one approximation is explicitly $A=\sum_{m\in S}mH_{m,B}$. Although $By\to0$, its Fourier error is small in mean square. For fixed $m$ let $\mathcal D$ be the positive integers $d\equiv\pm m\bmod B$ with $d\ne m$. After removing the constant, the $n$th coefficient error for this one Lambert term is bounded by $e(n)=\sum_{d\mid n,\ d\in\mathcal D}1$. Put $\tau(n)=\sum_{d\mid n}1$. For every real $X\ge2$ and $B>2m$,
~~~math
 \sum_{n\le X}e(n)^2
    \le X(1+\ln X)\sum_{\substack{d\le X\\d\in\mathcal D}}\frac{\tau(d)}d
    \ll_m X\left(\frac{(1+\ln X)^3}{B}+\frac{1+\ln X}{\sqrt B}\right). \tag{9}
~~~
Indeed $e(n)^2\le\tau(n)e(n)$, and summing first over $d$ uses $\tau(dj)\le\tau(d)\tau(j)$ and $\sum_{j\le u}\tau(j)\le u(1+\ln u)$. For the last bound count pairs $vk=d\le u$ in either residue class with $v\le\sqrt u$, allowing a factor two for exchanging the divisors. If the congruence $vk\equiv\pm m\bmod B$ is soluble, then $\gcd(v,B)\le m$ and it has at most $mu/(Bv)+1$ solutions up to $u/v$. Hence the divisor count is $O_m(u(1+\ln u)/B+\sqrt u)$. Since every $d\in\mathcal D$ is at least $B/2$, partial summation from $B/2$ gives (9), with zero on the left for $X<B/2$.

Partial summation of (9) against $e^{-4\pi yn}$, or integration with $X=v/y$, bounds the squared Fourier error of $A$ by $O_S(1+y^{-1}(T^3/B+T/\sqrt B))$. Cauchy–Schwarz handles the fixed finite sum over $m$. Equation (3) now proves the weight-one lower estimate in (8). The finite-branch weight-two upper estimate is (2). In the persistent case the exact fit follows from $31\mid B$.

For the remaining weight-one upper bound, put $D_r(z)=e^{2\pi i(z-r)}/(1-e^{2\pi i(z-r)})^2$. First take any nonzero finite combination $D=\sum_r a_rD_r$ at distinct rationals mod one. Then
~~~math
 y^3\|D\|_y^2\longrightarrow \frac{\sum_r|a_r|^2}{32\pi^3},
 \qquad \langle f,D_r\rangle_y=\frac{f'(r+2iy)}{2\pi i}.
~~~
The distinct kernel cross terms stay bounded by summing $\sum n^2v^n=v(1+v)/(1-v)^3$ at unequal phases. For a normalized weight-one fit with $Ny\to0$, equations (4) and (5) apply with exponent one in the transformation law. They give $F_r(w)=C_r'/w$ and $\pi\sum_r|C_r'|^2\le1$. Local uniform convergence also gives convergence of derivatives. Evaluating at $w=2i$ and applying Cauchy–Schwarz bounds the limiting squared capture by
~~~math
  \frac{(64\pi^2)^{-1}|\sum_r\overline{a_r}C_r'|^2}
       {(32\pi^3)^{-1}\sum_r|a_r|^2}\le\tfrac12 .
~~~

Finally the benchmark equals $5/4+\sum_{j\ge1}(D_0(jz)-31D_0(31jz))$ by grouping its Lambert coefficients. Each $D_0(jz)$ is $j^{-2}\sum_{h=0}^{j-1} D_{h/j}(z)$, and $\|D_0(jz)\|_y\ll(jy)^{-3/2}$ by its positive Fourier expansion. Truncation at $j\le J$ therefore costs $O(J^{-1/2})$ in the norm multiplied by $y^{3/2}$, uniformly in $y$. The scaled norm of the benchmark is bounded below because its coefficients at $31\nmid n$ are at least $n$. The finite-combination bound passes to the benchmark as $J\to\infty$, completing (8).

## The positive-gap version

For any fixed $1<t\le2$, replace $S$ by $S_t=\{m\ge1:31\nmid m,\ G_m\ge t^m\}$. It contains one. If every eligible unit has $M(P)\ge t$, then $G_m\ge t^m$ for every $m$, and the level-31 form fits exactly. If one unit has $M(P)<t$, then $G_m\le4^{\deg P}M(P)^m<t^m$ for all sufficiently large $m$, making $S_t$ finite. Equations (2) and (8) apply to this threshold unchanged. It suffices to find one $t>1$, one $b>1/2$, and forms capturing fraction $b$ along some sequence $y\to0$ at levels $N=o(1/y)$. Alternatively, any fixed upper bound strictly below one for the optimal weight-one captured fraction at the prescribed levels along a sequence approaching zero would suffice. Proving either estimate from the arithmetic of the unbounded-degree competitors remains open. Formula (7) shows precisely why allowing levels of order $1/y$ would lose that implication. [Bounds for the powered scores](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)
