# The logarithmic level needed in weight one for the first-drop series

Write $G_k$ for the minimum of $2^{\deg P}\|P^{[k]}\|_1$ over minimal polynomials of nontorsion algebraic units, with $P^{[k]}$ raising all roots to the $k$th power with multiplicity. The selector $S=\{m\ge1:G_{64m^6}/1024\text{ is odd}\}$ contains one and has no multiples of 31. Persistence of the degree-ten benchmark gives all nonmultiples of 31. A first strict dyadic drop makes $S$ finite. Put $q=e^{2\pi iz}$ and
~~~math
 L(z)=\frac54+\sum_{m\in S}\frac{m q^m}{1-q^m},\qquad
 \|h\|_y^2=\int_0^1 |h(x+iy)|^2\,dx,\qquad T=\log(1/y).
~~~
For each positive integer $N$, write $P_N(y)$ for the squared norm of the orthogonal projection of $L/\|L\|_y$ onto the restrictions of the holomorphic weight-one forms $M_1(\Gamma_1(N))$ on this line. Both the form and the level may vary with the height. [Arithmetic alternatives](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Horizontal projections in weights one and two](the-modular-level-needed-at-one-height-for-the-first-drop-series.md)

**Theorem.** For every nonempty finite $S$ and fixed $0<b<1$, the least level capturing fraction $b$ satisfies
~~~math
 \min\{N:P_N(y)\ge b\}\asymp_{S,b} \log(1/y)\qquad(y\downarrow0). \tag{1}
~~~
The same holds for the least level of the form $31\ell$, with $\ell$ prime, if $S$ has no multiples of 31. A fraction tending to one requires $N/T\to\infty$. Conversely, for the arithmetic selector, if $h(T)\to\infty$ arbitrarily slowly, a prime $\ell\in[h(T)T,2h(T)T]$ gives $P_{31\ell}(y)\to1$. In the persistent case the exact weight-two form survives at these levels, and if $Ny\to0$ the weight-one capture has upper limit at most $1/2$. At $N=o(T)$ weight-one capture tends to zero in **both** cases.

The estimates behind (1) apply to the full space of fitting forms. For $y$ sufficiently small,
~~~math
 \begin{aligned}
 P_N(y)&\ll_S N/T &&(1\le N\le T),\\
 1-P_N(y)&\gg_S\min(1,T/N) &&(1\le N\le y^{-1/24}),\\
 1-P_B(y)&\ll_S y+\frac{T+(\log B)^2}{B}
      &&(B>2\max S,\ B\ge5,\ \gcd(B,m)=1\text{ for all }m\in S).
 \end{aligned}                                                        \tag{2}
~~~
In particular, at admissible levels $T\le B\le\exp(\sqrt T)$ the best squared relative error is comparable to $T/B$. Constants can depend on $S$. These estimates do not decide which set $S$ the unrestricted score selects.

## An approximation using cancellation between residue classes

For each $m\in S$ use the weight-one form on $\Gamma_1(B)$
~~~math
 H_{m,B}=\frac12-\frac mB+
  \sum_{d\ge1}(\mathbf1_{d\equiv m\ (B)}
              -\mathbf1_{d\equiv-m\ (B)})\frac{q^d}{1-q^d}.
~~~
We approximate $L$ by $A=\sum_{m\in S}mH_{m,B}$. For each $m$ the Fourier error of positive index $n$, before multiplication by $m$, equals $\sum_{d\mid n}s(d)$, where
~~~math
 s(d)=\mathbf1_{d\equiv m\ (B)}-\mathbf1_{d\equiv-m\ (B)}-\mathbf1_{d=m}.
~~~
The signs of the two residue classes allow a sharper estimate than their absolute values. [Borisov and Gunnells, §2.1](https://sites.math.rutgers.edu/~borisov/pubs/pdf/highweight.pdf#page=2)

Set $X=(4\pi y)^{-1}$ and $K(v)=(e^v-1)^{-1}$. Writing $[d,e]$ for the least common multiple, Parseval gives the exact squared error from positive indices for this $m$ as
~~~math
 \sum_{d,e\ge1}s(d)s(e)K([d,e]/X)
   =\sum_{g,j\ge1}\mu(j)\sum_{a,b\ge1}
          s(gja)s(gjb)K(gj^2ab/X).                                    \tag{3}
~~~
Indeed write $d=gu,e=gv$ with $g=\gcd(d,e)$ and insert $\sum_{j\mid u,v}\mu(j)$ to impose coprimality after dropping it from the summation domain. Each series is absolutely convergent at fixed $X$, by exponential decay in the product indices on the right.

Assume $\gcd(gj,B)=1$, since otherwise all its terms vanish. As $a$ increases, the nonzero terms of $s(gja)$ alternate. The two allowed classes of $a$ occur once each per period. If the deletion at $gja=m$ occurs, it deletes the first occupied site since $0<m<B/2$. Every partial sum starting at one therefore has modulus at most one. For the first nonzero site $a_0=a_0(gj)$ we have $gja_0\ge B-m>B/2$. The mixed partial derivative of $K(uab)$ in $a,b$ is nonnegative for $u>0$. Its sign is that of $(v-1)e^v+v+1$ at $v=uab$, which is zero at zero and increases for $v>0$. Discrete mixed differences are consequently nonnegative. Twice summing by parts bounds the absolute value of the inner sum in (3) by $K(gj^2 a_0^2/X)$, since the mixed differences telescope over $a,b\ge a_0$.

The bound $K(v)\ll v^{-1}e^{-v/2}$ now bounds (3), divided by $X$, by
~~~math
 C\sum_{j\ge1}\frac1{j^2}
       \sum_{\substack{g\ge1\\(gj,B)=1}}
          \frac{e^{-gj^2/(2X)}}{g\,a_0(gj)^2}.                         \tag{4}
~~~
For fixed invertible $j$, in any complete block of $B$ consecutive $g$ the residues $m/(gj)$ for invertible $g$ are distinct modulo $B$. Their least absolute positive representatives each occur at most twice. Since $a_0$ is at least the absolute representative, the block sums of $a_0^{-2}$ and $a_0^{-1}$ are respectively $O(1)$ and $O(1+\log B)$. The same bounds hold on a subinterval of a block.

For $g\ge B$, use the first block estimate and sum $e^{-kj^2 B/(2X)}/(kB)$ over $k\ge1$. This contribution to (4) is $O((1+\log(1+X))/B)$. For $g<B$ and $j\le B$, use $1/(g a_0^2)\le 2j/(B a_0)$ and the second block estimate. After summing over $j$ the result is $O((1+\log B)^2/B)$. For $j>B$ and $g<B$, discard $a_0^{-2}$ and sum $g^{-1}$ and $j^{-2}$ to get $O((1+\log B)/B)$.

For $r\in\mathbb Q/\mathbb Z$ put $C_r(z)=(1-e^{2\pi i(z-r)})^{-1}$. The finite series has a partial-fraction expansion $L=b_0+\sum_{r\in R}A_r C_r$, with $A_r=\#\{m\in S:mr=0\bmod 1\}$ and $R$ the support of these numbers. Orthogonality of Fourier modes gives
~~~math
 \langle f,C_r\rangle_y=f(r+2iy),\qquad
 y\|L\|_y^2\longrightarrow V_S=\frac1{4\pi}\sum_{r\in R}A_r^2>0.    \tag{5}
~~~
Indeed each squared kernel norm is $(1-e^{-4\pi y})^{-1}$ and each cross term between distinct kernels stays bounded. Cauchy–Schwarz for the finite sum over $m$ and the bounded constant-term error of $A$ give the last inequality of (2).

## How a weight-one form distributes its norm over equivalent cusps

Fix a reduced rational $r=a/c$, $c>0$. Suppose $\|f\|_y\le1$, $f\in M_1(\Gamma_1(N))$, and $1\le N\le y^{-1/24}$. Take $\gamma\in\mathrm{SL}_2(\mathbb Z)$ with first column $(a,c)$ and second column $(b,d)$. Write
~~~math
 F(w)=(cw+d)^{-1}f(\gamma w)=\sum_{j\ge0} b_j e^{2\pi i j w/N}.
~~~
The principal congruence subgroup of level $N$ contains $\gamma\left(\begin{smallmatrix}1&N\\0&1\end{smallmatrix}\right)\gamma^{-1}$, and holomorphy at the cusp gives nonnegative indices. For $\Im z>y$, Fourier Cauchy–Schwarz bounds $|f(z)|$ by $(1-e^{-4\pi(\Im z-y)})^{-1/2}$. At $\Im w=N$ use periodicity to choose $|\Re w+d/c|\le N/2$. Then $\Im(\gamma w)\asymp 1/(c^2N)>2y$ for sufficiently small $y$. Hence $|F(w)|\ll_c N^{-1/2}$ there and $|b_j|\ll_c N^{-1/2}e^{2\pi j}$.

Put $W=y^{-1/9}$ and $Z=y^{-1/6}$. Use all reduced fractions $r'=a'/c'$ modulo one satisfying
~~~math
 W\le c'\le Z,\qquad c'\equiv c\pmod N,\qquad
 a'\equiv a\pmod{g_0},\qquad g_0=\gcd(c,N).
~~~
For each of these fractions an element of $\Gamma_1(N)$ sends $(a,c)$ to $(a',c')$ as integer columns. First an integral translation makes their residues agree modulo $N$, since $a'-a$ is divisible by $g_0$. Two primitive columns congruent modulo $N$ differ by an element of $\Gamma(N)$. To see this, complete each to a determinant-one integer basis. Modulo $N$ their second columns differ by a multiple of the common first column, by expressing both in one of the bases. Adding an integer multiple of the first column to one second column makes the bases congruent. Thus we can choose a completion $\gamma'$ of $(a',c')$ with $f|_1\gamma'=F$.

At $z=r'+y(u+i)$, $|u|\le1$, the inverse cusp height $\Im(\gamma'^{-1} z)$ is at least $1/(2c'^2y)$. The Fourier coefficient bound and $N\le y^{-1/24}$ show uniformly for these $z$ that
~~~math
 f(r'+y(u+i))=-\frac{b_0^{\rm cusp}+O_c(e^{-y^{-1/2}})}
                       {c'y(u+i)},\qquad b_0^{\rm cusp}=b_{j=0}.       \tag{6}
~~~
Here $b_0^{\rm cusp}$ is a constant coefficient of the form at $r$, distinct from the constant in the partial-fraction expansion of $L$. The same estimate holds at $r+yw$ for $w$ in any fixed compact subset of the upper half-plane, with denominator $cyw$.

The intervals $[r'-y,r'+y]$ are disjoint on the circle for small $y$ by the separation $Z^{-2}$ of reduced fractions. Their denominators satisfy the uniform estimate
~~~math
 \sum_{r'}\frac1{c'^2}
  =\frac1{\varphi(g_0)}
          \sum_{\substack{W\le h\le Z\\ h\equiv c\ (N)}}\frac{\varphi(h)}{h^2}
  \gg_c \frac{T}{N}.                                                   \tag{7}
~~~
Reduction of the units modulo $h$ onto the units modulo $g_0\mid h$ accounts for the factor $1/\varphi(g_0)$. For a dyadic block $U<h\le2U$ in the range, the Euler product gives
~~~math
 \frac{\varphi(h)}h\ge\frac{\varphi(c)}c
           \left(1-\sum_{p\mid h,\ p\nmid N}\frac1p\right)
       \quad(h\equiv c\bmod N).
~~~
Each prime $p\nmid N$ divides at most $U/(Np)+1$ terms of the progression. The sum of the losses in parentheses is at most $(\zeta(2)-1)U/N+O(1+\log U)$ over the block, whereas the number of terms is $U/N+O(1)$. Since $\zeta(2)-1<1$ and $U/N\ge y^{-1/9+1/24}$, each block contributes $\gg_c 1/N$ to (7). There are $\gg T$ disjoint full blocks. This proves (7) uniformly.

Integrating (6) over this union $I$ gives
~~~math
 \|f\|_{L^2(I+iy)}^2\gg_c
 y^{-1}\big(\max\{|b_0^{\rm cusp}|-C_c e^{-y^{-1/2}},0\}\big)^2\,T/N.
                                                                         \tag{8}
~~~
The full norm is at most one. Equations (6) and (8) give $\sqrt y\,|f(r+2iy)|\ll_c\sqrt{N/T}$ when $N\le T$. By (5), each normalized inner product with $L$ is $O_S(\sqrt{N/T})$, including the scalar constant term of size $O_S(\sqrt y)$. This proves the first bound in (2).

For the second bound, write $g=L/\|L\|_y$ and take $f$ to be its orthogonal projection. Its squared error is $1-P_N(y)$. Since $A_0=|S|$, (5) implies $\sqrt y\,g(2iy)\to A_0/(4\pi\sqrt{V_S})>0$. If $\|f-g\|_y$ is smaller than a sufficiently small fixed $S$-dependent constant, Fourier Cauchy–Schwarz forces $\sqrt y\,|f(2iy)|\gg_S1$. Use (6) at $r=0$ to get $|b_0^{\rm cusp}|\gg_S\sqrt y$. The union $I$ for this cusp consequently has $\|f\|^2_{L^2(I+iy)}\gg_S T/N$ by (8). For small $y$ every center of these intervals is distinct from every pole of $L$ and its distance from the closest such pole is $\gg_S 1/Z$. The same distance bound holds on $I$. The partial fractions thus give $|g|\ll_S\sqrt y\,Z$ throughout $I+iy$. Its squared norm there is $O_S(yZ^2)=o(T/N)$ uniformly for $N\le y^{-1/24}$. The triangle inequality proves $1-P_N(y)\gg_S T/N$ when the original error was small. A fixed positive lower bound on that error otherwise proves the second assertion of (2).

## Consequences for the two arithmetic alternatives

The first bound in (2) proves the lower half of (1) for every $b>0$. A prime level $B$ between $KT$ and $2KT$ gives the upper half for sufficiently large $K=K(S,b)$, by the third bound and Bertrand's postulate. If $31\nmid m$ throughout $S$, take instead $B=31\ell$ with $\ell$ prime between $KT$ and $2KT$. The constants absorb the fixed factor 31. The second bound in (2) forces $N/T\to\infty$ for every sequence with $P_N(y)\to1$, since a subsequence of bounded $N/T$ lies in the permitted range. The third bound gives convergence to one at any admissible levels with $B/T\to\infty$ because $(\log B)^2/B\to0$.

With persistence, $L=(31E_2(31z)-E_2(z))/24$ lies in $M_2(\Gamma_0(31))$ and the previous comparison gives weight-one capture at most $1/2$ in the limit when $Ny\to0$. For the sharper conclusion when $N=o(T)$, (6) and (8) give $\sqrt y\,f(r+yw)=O_{r,K}(\sqrt{N/T})$ on compact sets $K$ in the upper half-plane. Cauchy's derivative estimate implies $y^{3/2}|f'(r+2iy)|\ll_r\sqrt{N/T}$. Each kernel $D_r=e^{2\pi i(z-r)}/(1-e^{2\pi i(z-r)})^2$ satisfies $\langle f,D_r\rangle_y=f'(r+2iy)/(2\pi i)$. The persistent form has positive-index part $\sum_{j\ge1}(D_0(jz)-31D_0(31jz))$. Its truncation at $j\le J$ is a finite combination of $D_r$, by $D_0(jz)=j^{-2}\sum_{h=0}^{j-1}D_{h/j}(z)$. The omitted part has norm $O(y^{-3/2}J^{-1/2})$ by $\|D_0(jz)\|_y\ll(jy)^{-3/2}$. The full norm is $\gg y^{-3/2}$ since at every positive Fourier index $n$ prime to 31 its coefficient is at least $n$. Taking $y\downarrow0$ at fixed $J$, then $J\to\infty$, proves vanishing weight-one capture. [Weight-two identity, kernel truncation and upper limit in weight one](the-modular-level-needed-at-one-height-for-the-first-drop-series.md#the-two-weights-at-the-same-prescribed-level)

For the positive-gap version fix $1<t\le2$ and take $S_t=\{m:31\nmid m,\ G_m\ge t^m\}$. It contains one. If a unit has measure below $t$, then $S_t$ is finite. If every unit has measure at least $t$, the entire benchmark persists for $S_t$. Thus any independent upper bound strictly below one for its optimal weight-one capture along a sequence at the common levels $31\ell$ with $\ell/T\to\infty$ would give that gap. The logarithmic threshold specifies the levels at which the two outcomes can be distinguished. Deriving a bound for the actual minimizing scores remains open.

## A positive fit at one fixed logarithmic level bounds the first missing index

Fix $K\ge1$. At each sufficiently small height choose $B=31\ell$ with $\ell$ prime and $KT\le B\le2KT$. If the arithmetic selector has a finite first missing index
$M=\min\{m:31\nmid m,\ m\notin S\}$, then
~~~math
 \limsup_{y\downarrow0}P_B(y)\le
          10^5\,\frac{\log(2+K)}{\log(2+M)}.                            \tag{9}
~~~
Consequently an independently proved lower bound $\limsup P_B(y)\ge b>0$ for the actual scores at one fixed $K$ would leave only
~~~math
             2+M\le (2+K)^{10^5/b}                                      \tag{10}
~~~
to check. The benchmark satisfies such a lower bound with an absolute $b>0$ for all sufficiently large fixed $K$. This establishes the benchmark side of the proposed test and gives an explicit degree-independent cutoff conditional on the lower bound for the actual scores. The index $M$ counts selector positions, with score width $64M^6$. The proof uses only the initial interval and the bound on $\max S$ relative to $M$. The same two properties for $S_t$ are proved below.

Write $A_c=\#\{m\in S:c\mid m\}$. At denominator $c$ there are $\varphi(c)$ poles, all with coefficient $A_c$. For fixed finite $S$, all $c$ with $A_c>0$ are coprime to $B$ and distinct modulo $B$ once $y$ is small. Indeed each $c$ divides some $m\in S$, and $\ell$ eventually exceeds $\max S$. The cusp orbit argument gives one common constant coefficient $b_c$ for all pole numerators over $c$, using completions related by $\Gamma_1(B)$. Apply it simultaneously at these finitely many denominator classes. Take norm-one forms attaining the projection supremum along a sequence realizing the upper limit, omitting heights with zero capture. By integration over the original pole intervals in (6) the numbers $b_c/\sqrt y$ are bounded for each $c$. Pass to a subsequence with limits $v_c$.

The original intervals $[a/c-y,a/c+y]$ are disjoint from one another and from all the distant intervals in (7) for small $y$. The latter intervals from different denominator classes are disjoint because the classes are distinct mod $B$ and the rational separation is at least $1/Z^2$. In (7) the lower bound can now be taken to be $T/(200B)$ for every $c$ involved. Indeed $g_0=1$, and no prime of $B$ divides any $h\equiv c\pmod B$. The Euler-product lower bound can therefore use the prefactor one. On each full dyadic block the sum of $\varphi(h)/h$ in the progression is at least $U/(4B)$ for small $y$, since $2-\zeta(2)>1/4$. This contributes at least $1/(8B)$ for $\varphi(h)/h^2$. The range $[W,Z]$ contains at least $T/20$ full blocks for sufficiently large $T$. Integrating (6) on both families of intervals and using $\int_{-1}^1(1+u^2)^{-1}du=\pi/2$ now gives
~~~math
 \frac{\pi}{2}\sum_{c:A_c>0}|v_c|^2
         \left(\frac{\varphi(c)}{c^2}+\frac1{400K}\right)\le1.          \tag{11}
~~~
For the distant intervals, integrate the lower bound using $(|b_c|-O_c(e^{-y^{-1/2}}))_+$ before taking limits. The estimates at the original poles have the same common coefficient, by the chosen completions. Substituting the limiting evaluations of (6) at $u+i=2i$ into (5) and applying (11) yields
~~~math
 \limsup P_B(y)\le
 2\frac{\displaystyle\sum_c\frac{\varphi(c) A_c^2}
                       {1+c^2/(400K\varphi(c))}}
        {\displaystyle\sum_c \varphi(c) A_c^2}.                         \tag{12}
~~~
Here the constant 2 allows for the portion of each simple pole captured by an interval of radius $y$.

For the actual selector, every $m<M$ prime to 31 belongs to $S$ and $\max S<(17/6)^{1/6}M<2M$. In particular $M\ge2$. For $c\le M/2$ prime to 31 there are at least $(30/31)\lfloor(M-1)/c\rfloor\ge M/(5c)$ multiples of $c$ in $S$. Writing $X=\lfloor M/2\rfloor$ and $H_X=\sum_{j\le X}1/j$, the Euler product gives
~~~math
 \sum_{\substack{c\le X\\31\nmid c}}\frac{\varphi(c)}{c^2}
 \ \ge\ H_X\left(1-\frac1{31}-\sum_{p\text{ prime}}p^{-2}\right)
 \ \ge\ 0.3H_X .
~~~
Indeed removing the multiples of 31 from the full harmonic sum costs at most $H_X/31$. The loss from $p\mid c$ in $\varphi(c)/c\ge1-\sum_{p\mid c}1/p$ costs at most $H_X/p^2$. Since $H_X\ge\tfrac12\log(2+M)$, the denominator in (12) is at least $M^2\log(2+M)/250$. For the numerator use $A_c\le 2M/c$ and $\varphi(c)\le c$. Including the factor 2 in (12), it is at most
~~~math
       8M^2\sum_{c\ge1}\frac1{c(1+c/(400K))}
       \le 80 M^2\log(2+K).
~~~
For the last inequality split at $400K$ and use $\sum_{c>400K}c^{-2}\le1/\lfloor400K\rfloor$. These constants imply (9) with room to spare. [Location of every possible selector coefficient after the first failure](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For persistence, write $E$ for the level-31 benchmark. Its coefficients are nonnegative and at least $n$ for $31\nmid n$. Thus $E(2iy)\gg y^{-2}$ by summing such $n$ between $1/y$ and $2/y$. The kernel decomposition above gives $\|E\|_y\ll y^{-3/2}$. Using $\|C_0\|_y\asymp y^{-1/2}$ and (5), the scalar correlation $|\langle E,C_0\rangle_y|/(\|E\|_y\|C_0\|_y)$ is bounded below by an absolute $\eta>0$. The construction (3)–(5) for $S=\{1\}$ shows $\|H_{1,B}-C_0\|_y/\|C_0\|_y\ll K^{-1/2}+o(1)$ at these same levels, since $L$ and $C_0$ differ by a constant for this $S$. For sufficiently large fixed $K$ this relative error is eventually below $\eta/2$. The normalized correlation with $H_{1,B}$ is then at least $\eta/(2+\eta)$. Its square supplies a positive lower bound on $P_B$ in the persistent case.

## A quantitative positive-gap test as the threshold approaches one

For $S_t$ let $P_{B,t}(y)$ denote the projection fraction. If a unit of measure below $t$ exists, then $S_t$ is finite. Its first missing index $M_t$ prime to 31 satisfies
~~~math
       \max S_t<2M_t,\qquad M_t>\frac{\log 2}{\log t}.                  \tag{13}
~~~
Indeed $G_{M_t}<t^{M_t}$ has a minimizing unit $Q$ of degree $d$ and measure $\mu$ with $2^d\mu^{M_t}\le G_{M_t}$. Thus $(\mu/t)^{M_t}<2^{-d}$. At every integer $s\ge2M_t$ the same unit gives $G_s\le 2^{2d}\mu^s<t^s$. Also $t^{M_t}>2^d\mu^{M_t}\ge2$. By definition $S_t$ contains every $m<M_t$ prime to 31, so (9) applies with $M_t$. [Bounds on each powered score](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

It follows that a zero infimum of the positive logarithmic measures would imply, simultaneously for every $1<t\le2$ and every fixed $K\ge1$,
~~~math
 \limsup_{y\downarrow0}P_{B,t}(y)
 \le \frac{10^5\log(2+K)}{\log(2+\log 2/\log t)}.                      \tag{14}
~~~
A violation at a single $t,K$ already proves that every eligible unit has measure at least $t$. In particular, keeping $K$ fixed, it suffices to prove that
~~~math
 \log(2+\log 2/\log t)\,\limsup_{y\downarrow0}P_{B,t}(y)
~~~
is unbounded as $t\downarrow1$. This allows the necessary lower bound for the projection fraction to tend to zero. With a positive gap the displayed expression is indeed unbounded for every sufficiently large fixed $K$, by the benchmark correlation above. At each fixed height the selectors tend coefficientwise to the benchmark as $t\downarrow1$, but (14) takes the limit in height first. Controlling that order of limits for the arithmetic selectors remains the open estimate.

Louboutin's refinement of Dobrowolski sharpens the rate. Put $\lambda=\log t$. At a first omission, the winning degree $d$ satisfies $M_t\lambda>d\log2$ and its log measure $H$ is less than $\lambda$. With zero infimum these degrees tend to infinity as $\lambda\downarrow0$, by bounded-degree finiteness at bounded measure. Louboutin gives $H\ge(9/4-o(1))(\log\log d/\log d)^3$. Set $v=\log d$. First $v\gg\lambda^{-1/3}$, then $\log v\ge\tfrac13\log(1/\lambda)-O(1)$. Inserting this last bound back into the degree inequality gives
~~~math
 \log M_t\ge\log d\ge
    \big((1/12)^{1/3}-o(1)\big)\lambda^{-1/3}\log(1/\lambda).
~~~
Thus in the gapless case (9) gives the stronger estimate
~~~math
   \limsup_{y\downarrow0}P_{B,e^\lambda}(y)
       \ll \log(2+K)\,\frac{\lambda^{1/3}}{\log(1/\lambda)}
                  \qquad(\lambda\downarrow0).                            \tag{15}
~~~
Any lower bound larger by an unbounded factor along a sequence approaching zero, at one fixed $K$, therefore proves a positive gap. The published degree estimate controls the right-hand side in (15). The lower bound for the actual projections is still open. [Smyth's survey, p. 5, on Louboutin's constant](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5) · [Degree inversion for the selector](the-total-variation-of-a-jacobi-period-for-the-first-drop.md#a-sufficient-bound-for-a-positive-gap)

## A matching lower bound at fixed logarithmic level

For either finite arithmetic selector, write $M$ for its first missing index prime to 31. At $KT\le B=31\ell\le2KT$ for every fixed $K\ge1$,
~~~math
 \frac{c_*}{\log(2+M)}\le\liminf_{y\downarrow0}P_B(y)
 \le\limsup_{y\downarrow0}P_B(y)
 \le\frac{10^5\log(2+K)}{\log(2+M)}                                   \tag{16}
~~~
with an absolute $c_*>0$. The single series $H_{1,B}$ attains the lower order. Thus at a fixed logarithmic level the optimal weight-one capture measures the reciprocal logarithm of the first omission up to constant factors.

For every fixed pole $r=a/c$ of $L$, eventually $\gcd(c,B)=1$. We claim
~~~math
             y\big(H_{1,B}(r+2iy)-C_0(r+2iy)\big)\longrightarrow0.
~~~
The difference is a bounded constant and the Lambert series with weights $s(d)$ above for $m=1$. Restrict $d$ to any one residue class modulo $c$. The two signed classes modulo $B$ each occur once per period there, so the nonzero signs alternate. If the deleted $d=1$ belonged to this class, it was the first occupied site. Thus the partial sums of $s$ on each class are bounded by one. For $c\mid d$ the positive kernel $(e^{4\pi yd}-1)^{-1}$ decreases, and the first remaining nonzero term has $d\ge B-1$. Partial summation bounds this contribution by $1/(4\pi y(B-1))$. On each other class $\xi=e^{2\pi i rd}$ is fixed and distinct from one, and $v\mapsto(\xi^{-1} e^v-1)^{-1}$ is bounded with finite total variation on $[0,\infty)$. Its derivative is bounded near zero and decays exponentially at infinity. Partial summation bounds all these other contributions by $O_c(1)$. Multiplication by $y$ proves the claim.

The evaluation formula (5) now yields $y\langle H_{1,B},L\rangle_y\to A_1/(4\pi)$, where $A_1=|S|$ denotes the coefficient at denominator one. All other finitely many poles give zero in this limit. The construction (3)–(5) for the singleton selector also gives $\limsup y\|H_{1,B}\|_y^2\ll 1+1/K$ with an absolute constant. Finally $|S|\gg M$ by the initial interval and $\sum_c\varphi(c)A_c^2\ll M^2\log(2+M)$ by $A_c\le2M/c$. Substituting into the squared scalar correlation with $H_{1,B}$ proves (16).
