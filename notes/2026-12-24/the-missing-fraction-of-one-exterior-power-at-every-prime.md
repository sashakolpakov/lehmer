# The missing fraction of one exterior power at every prime

## A bound proportional to the deficit

Let $p>2^{n-1}$ be an odd prime, $`r=\mathop{\mathrm{ord}}_p(x)\ge n`$, and $I\subseteq[0,n)$ any set of positions. For an integer $k\ge n$ put

~~~math
 Q=
 \frac{\displaystyle\sum_{\sum_{i\in I}a_i x^i=x^k}t^{|\mathop{\mathrm{supp}}a|}}
      {\displaystyle\sum_{\sum_{i\in I}a_i x^i=0}t^{|\mathop{\mathrm{supp}}a|}},
 \qquad a_i\in\{0,1,-1\},\qquad
       0\lt t<1/2,\qquad \xi=1-Q .
~~~

The equalities are modulo $p$. The same estimates hold for the cosine mean at $x^k$ using either of the [geometric and exponential weights](a-sharp-transition-for-the-weighted-middle-power.md#a-test-using-only-the-slope-in-a-fixed-range-of-correlations) at parameter $t$. In all cases $`0\le Q<1`$ by Fourier inversion and positivity of the densities.

**Theorem.** Fix $C\ge1$ and $\eta>0$. Along any sequence with $n\le k\le Cn$, $Q\ge\eta$ and $t\to0$, there is a reciprocal nontorsion algebraic unit reducing to $x$, of degree $D$ and log Mahler measure $H$, satisfying

~~~math
        \boxed{\displaystyle
          H\le(2+o(1))t(1-Q),\qquad
          D\ll_{\eta,C} n t^{4/3}\ln^{1/3}(1/t).}                     \tag{1}
~~~

The error is relative even if $Q\to1$ at an arbitrary rate. The argument uses exterior targets. Interior targets in the critical range have a [different behavior](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction).

Put $t=1/B$. Two consequences as $B\to\infty$ with $Q\ge\eta$ are

~~~math
 \boxed{\begin{aligned}
   \frac{B}{1-Q}
        &\le\left(\tfrac89+o(1)\right)
                    \left(\frac{\ln n}{\ln\ln n}\right)^3,
   \\ r\frac{\varphi(q)}q
        &\ge(1-o(1))\frac{B}{1-Q}\ln p
                    \qquad(q\mid r,\ 1\le q\le B).
 \end{aligned}}                                                      \tag{2}
~~~

Indeed the [degree and cyclotomic estimates](one-ratio-of-three-digit-counts-shared-by-many-generators.md#two-numerical-consequences) give $H\ge(9/4-o(1))(\ln\ln n/\ln n)^3$ and $2\ln p\le\varphi(q)(D\ln2+rH/q)$. Here $n\to\infty$ by the rank bound below and $BD=o(n)$. Thus **no** ratio exceeds $1/2$ once

~~~math
                 B\ge\left(\tfrac49+\epsilon\right)
                         \left(\frac{\ln n}{\ln\ln n}\right)^3
~~~

for any fixed $\epsilon>0$ and sufficiently large $n$.

There is also a **fixed** $B$ result. For $k=n$ put

~~~math
            L=\tfrac12\ln\frac{B+2}{B-2},\qquad
            A=\frac2{B-2}.
~~~

Take $m=\ln2$ if $r\ge3n$ and $m=(\ln2)/3$ for unrestricted $r\ge n$. For any fixed $B>2$ such that $`L<m`$, as $Q\to1$ we obtain a reciprocal nontorsion unit reducing to $x$ with

~~~math
           \boxed{\displaystyle
             H\le\left(\frac{m}{m-L}+o(1)\right) A(1-Q),
                       \qquad D=o(n).}                               \tag{3}
~~~

This applies for integral $B\ge4$ at $r\ge3n$ and for $B\ge9$ in general. In particular for these fixed values of $B$,

~~~math
       1-Q\ge\left(\frac{9(m-L)}{4m A}-o(1)\right)
                       \left(\frac{\ln\ln n}{\ln n}\right)^3.
~~~

For **signed counts** the [positive semidefinite comparison](#a-sharper-comparison-that-reaches-three-zero-colors) below gives (3) and the last bound with improved constants $L',A'$. It applies already at $B\ge3$ for $r\ge3n$. By [counting across repeated cycles](#repeating-short-cycles-to-cover-all-orders), the numerical lower bound for $1-Q$ with $m=\ln2$ and $L',A'$ holds at **all** orders $r\ge n$ for every fixed $B\ge3$. At $`n\le r<3n`$ the deficit is bounded below by a positive constant for fixed $B\ge5$. Even at $B=3$ it satisfies

~~~math
                     1-Q\gg \frac1{\ln\ln n\,\ln\ln\ln n}
                                    \qquad(n\le r<3n)
~~~

for large $n$. Thus for $B\ge5$ the lift in (3) for signed counts applies with $m=\ln2$ and $L',A'$ at every order along $\xi\to0$. For the geometric and exponential weights the corresponding assertions with $L,A$ hold from $B\ge4$ for the numerical bounds and from $B\ge7$ for the lift at every order.

This still allows $Q\to1$. The [fixed-color multiplicity test](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-integer-test-at-the-next-power) remains open.

## Extending the estimate to every later length

For uniform $y$ modulo $p$ put $`\theta_i=2\pi y x^i/p`$ and, for $`0<u<1`$, set

~~~math
 \begin{aligned}
  P_u(\theta)&=\frac{1-u^2}{1-2u\cos\theta+u^2},\quad
    a(u)=\frac{2u}{(1-u)^2},\quad
    \ell(u)=\ln\frac{1+u}{1-u},
  \\ D_j(u)&=-\ln\mathbb E_y\prod_{i=0}^{j-1}
                       \frac{P_u(\theta_i)}{P_u(0)},\qquad
  \rho=\frac{2t}{1+\sqrt{1-4t^2}} .
 \end{aligned}
~~~

Each normalized factor equals $`(1+a(u)(1-\cos\theta_i))^{-1}`$. Thus $`D_j`$ increases with $u$. Also $`D_j(u)\le j\ell(u)`$ since the original factors have constant term one and nonnegative Fourier coefficients. At $t=1/B$ we have $a(\rho)=A$ and $\ell(\rho)=L$.

For every $j\ge k$, shift $I$ by $j-k$ and translate the target to $x^j$ by the same multiplication. The translated mean is unchanged. The [two-copy comparison](one-central-target-for-geometric-digits-in-a-prime-cycle.md#fourier-comparison) bounds this mean above by the mean of $`\cos\theta_j`$ with density proportional to the product of $`P_u`$ on $[0,j)$, whenever $u\ge\rho$. Indeed completion adds nonnegative log cosine coefficients. The absolute log cosine coefficients for the signed weight are $2\rho^l/l$ at harmonics $l\ge1$, and the other two choices have no larger coefficients.

Adding the next normalized factor and using Jensen on its reciprocal affine denominator gives

~~~math
      D_{j+1}(u)-D_j(u)\le\ln(1+a(u)\xi)\le a(u)\xi .
~~~

In particular for arbitrary $w\ge k$,

~~~math
           D_w(u)\le k\ell(u)+(w-k)a(u)\xi
                             \qquad(\rho\le u<1).                      \tag{4}
~~~

The possibility of choosing $w$ much larger than $k/\xi$ will remove the initial cost in (1).

## A lift on a length adapted to a tiny deficit

For the first $w$ powers let

~~~math
      C_v(w)=\min_M\big(\ln\det M+v(w-\mathop{\mathrm{rank}} M)\big),
~~~

where $M$ ranges over sublattices of the integer relations modulo $p$, with covolume taken in the real span. We first work along $\xi\to0$. Set $h=\lfloor \xi^{-1}\rfloor$, $v=\sqrt \xi$ and take any $u\ge\rho$ with $\ell(u)\ge(\ln h)^{-6}$. The [scalar estimate (3) for arbitrary lists](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) yields

~~~math
                  C_v(w)\le(1+o(1))D_w(u).                            \tag{5}
~~~

Indeed $v\le h^{-1/2}$ and $\ln(1+a(u)z)\ge\ell(u) z$ for $0\le z\le2$ by concavity and $\ln(1+2a(u))=2\ell(u)$. Repetitions in this list are allowed.

Suppose the choices satisfy

~~~math
        \limsup D_w(u)/n\lt m,\qquad D_w(u)=o(wv) .                      \tag{6}
~~~

Here $n\to\infty$ is understood. For fixed $B$ it follows from $Q\to1$ even if $p$ has many more than $n$ bits. Indeed the normalized factors are uniformly bounded below by a positive constant, and the unweighted mean of $`1-\cos\theta_k`$ is one.

Let $b$ be the codimension of the greatest-rank minimizer at $v$. By the [active-coordinate estimate (11)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field),

~~~math
                b\ll C_v(w)/\ln(1/\xi)=o(n).
~~~

In particular $`C_1(w)\le C_v(w)+b<mn`$ with a fixed proportional margin by (5)–(6). We must have $`w<r`$. Otherwise monotonicity in width and the [full-cycle bound (1), (5)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) would give

~~~math
         C_1(w)\ge C_1(r)\ge \min(r(\ln2)/3,\ln p)\ge mn-O(1).
~~~

Now $`C_v(w)+18 b<\ln p`$. The [lifting lemma (12)–(13)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) gives a nontorsion unit reducing to $x$ with

~~~math
                    D\le b,\qquad H\le C_v(w)/w.                     \tag{7}
~~~

Every minimizing lattice on every subset of these positions through price nine is the same at the unit and modulo $p$. The unit is reciprocal for sufficiently small $H$ by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169).

This already proves (3). For fixed $`L<\beta<m`$ take $u=\rho$ and

~~~math
                  w=\left\lfloor\frac{(\beta-L)n}{A\xi}\right\rfloor .
~~~

Then (4) gives $`D_w(u)\le\beta n`$, verifying (6), and (5), (7) give $H\le(1+o(1))\beta A\xi/(\beta-L)$. Let $\beta$ approach $m$ sufficiently slowly. The stated fixed-$`B`$ lower bound on $1-Q$ follows from the same degree estimate used in (2), since along any violating sequence $Q\to1$.

## A sharper comparison that reaches three zero colors

For the signed count there is a direct alternative to dominating the absolute coefficients of the logarithm. It suffices to make a kernel on **two** copies positive semidefinite. Let $t=1/B$ with $B\ge3$ and define

~~~math
       c=\frac{1+\sqrt{1-4t^2}}2,\qquad \rho=t/c,\qquad R=2t\rho^2,
       \qquad f_0=1,\quad f_j=\rho R^{|j|-1}\quad(j\ne0).
~~~

Consider the functions

~~~math
      F(\theta)=\sum_{j\in\mathbb Z} f_j e^{ij\theta}
               =1+\frac{2\rho(\cos\theta-R)}{1-2R\cos\theta+R^2},
              \qquad W(\theta)=1+2t\cos\theta .
~~~

The minimum of $F$ is $1-2\rho/(1+R)>0$, since $`\rho\le(3-\sqrt5)/2<1/2`$. We claim that

~~~math
               K(v,w)=F(v-w)W(v+w)
~~~

is a positive semidefinite kernel on the circle. In the basis $e^{ijv}e^{-ilw}$ its coefficient matrix has diagonal $`f_j`$ and entries $`t f_j`$ at $(j+1,j-1)$ and $(j-1,j+1)$, with all other entries zero. Scale the rows and columns by $`f_j^{-1/2}`$ at index $j$. The matrix separates into odd and even chains, each with diagonal one. Consecutive entries along a chain have coupling $t$, except for the following central edges,

~~~math
     (-1,1)\ \text{has coupling}\ t/\rho=c,\qquad
     (-2,0),\ (0,2)\ \text{have coupling}
                      \ t\sqrt{\rho/R}=\sqrt{c/2}.
~~~

In any symmetric finite truncation through at least index two, eliminate from both outer ends towards these edges. Every ordinary elimination leaves diagonal at least $c$ at the next vertex since $1-t^2/c=c$. The remaining odd pair has diagonals at least $c$ and coupling $c$. On the even chain, eliminating indices $\pm2$ leaves the center with diagonal at least $1-2(c/2)/c=0$. Thus each truncation is positive semidefinite. Absolute summability passes positivity of the resulting kernels to the limit.

Consequently the mean of $`\cos\theta_j`$ on the full prefix $[0,j)$ weighted by $F$ is at least the original signed mean $Q$ for each $j\ge k$. Indeed multiply the difference of means by their two positive normalizers and set the two frequencies equal to $v-w,v+w$ in the prime field. The cosine difference is

~~~math
               2\sin\theta_j(v)\sin\theta_j(w).
~~~

The other factors on each translated site of $I$ form the kernel $K$ pulled back by the site angle. Each added site has just the kernel $`F(\theta_i(v)-\theta_i(w))`$, positive semidefinite because $`f_j\ge0`$. Their product is positive semidefinite by the Schur product theorem. Summing against the two sine factors therefore yields a nonnegative quadratic form. This argument does not require monotonicity of the signed ratios.

Define

~~~math
      L'=\ln\left(1+\frac{2\rho}{1-R}\right),\qquad
      A'=\frac{2\rho(1+R)}{(1-R)^2(1-R+2\rho)}.
~~~

For $z=1-\cos\theta$ we have

~~~math
        1-\frac{F(\theta)}{F(0)}
             =\frac{2\rho(1+R)z}{(1-R+2\rho)((1-R)^2+2Rz)} .
~~~

Thus this difference is between $`c_B z`$ and $A'z$ for some $`c_B>0`$. Write $`D_j^F`$ for the negative log mean using the factors $F/F(0)$. Since $`f_0=1`$ and $`f_j\ge0`$, $`D_k^F\le kL'`$. The comparison at each subsequent site gives

~~~math
             D_{j+1}^F-D_j^F\le-\ln(1-A'\xi)
                               =(A'+o(1))\xi
                   \qquad(j\ge k,\quad \xi\to0).
~~~

The upper bound $`F(\theta)/F(0)\le\exp(-c_B z)`$ gives (5) with $`D_w^F`$ in place of $`D_w(u)`$ because $`c_B`$ is fixed. Thus at $k=n$ the proof of (3) works with $L',A'$ in place of $L,A$ whenever $`L'<m`$.

At $B=3$ we have $`\rho<0.382`$ and $`R<0.098`$, giving $`\exp L'<2`$. At $B=8$ we have $`\rho<0.128`$ and $`R<0.0041`$, giving $`\exp L'<1.258<2^{1/3}`$. Both $\rho$ and $R$ decrease with $B$. This proves the stated ranges for the signed count.

## Repeating short cycles to cover all orders

For the signed **numerical bound** on $1-Q$ we can take $m=\ln2$ in the improved constants at every order $r\ge n$, including $B=3$. In fact when $`n\le r<3n`$ there is a stronger bound. Along any sequence in this order range with fixed $B\ge3$, $k=n$ and $\xi\to0$, where $\gamma$ denotes Euler’s constant,

~~~math
 \boxed{\displaystyle
      \frac r n\frac{e^{-\gamma}}{2}+
      \frac{\varphi(r)}{2n}\ln(1/\xi)\le L'+o(1) .}                    \tag{8}
~~~

This uses the fixed-$`B`$ signed comparison but does not assert a nontorsion lift at short orders.

Put $J=\ln(1/\xi)$, $l=\lfloor1/(\xi J)\rfloor$ and $w=lr$. Use $v=\sqrt\xi$. By the comparison with $F$,

~~~math
        D_w^F\le nL'+O_B(w\xi)=n(L'+o(1)),\qquad D_w^F=o(wv).
~~~

Thus (5) for $F$ and the active-coordinate bound give

~~~math
                  C_1(w)\le n(L'+o(1))<\ln p .
~~~

Consider a greatest-rank minimizer $M$ at price one. It contains every difference of coordinate vectors in the same position of two repeats. Indeed adjoining a missing difference of length $\sqrt2$ either enlarges the lattice at the same rank or adds one rank at log cost at most $`\ln\sqrt2<1`$. Hence for the summation map $\pi:\mathbb Z^{lr}\to\mathbb Z^r$ across repeats, $M=\pi^{-1}(M')$ with $M'=\pi M$ a lattice of modular relations on the original cycle. Put $b'=r-\mathop{\mathrm{rank}} M'$. The kernel has determinant $l^{r/2}$ since each block of $l$ copies of one site gives the zero-sum lattice of determinant $\sqrt l$. The projection of a lift of a vector $a$ onto the orthogonal complement of the kernel has all $l$ copies equal to $a/l$, scaling lengths by $l^{-1/2}$. Taking a kernel basis and lifts of a basis of $M'$ gives the exact identity

~~~math
             C_1(lr)=\ln\det M'+b'\big(1+\tfrac12\ln l\big).
~~~

The greatest-rank minimizer is unique by determinant submodularity. Simultaneous cyclic rotation within all repeats preserves the objective and the modular kernel, so $M'$ is cyclically invariant. Since $`\det M'<p`$, the [cyclic ideal argument in the proof of (5)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) places $M'$ in the relations of a complex primitive $r$-th root. Indeed otherwise its saturated span would contain a monic divisor of $T^r-1$ not vanishing at $x$ modulo $p$. The index in that saturation would then be at least $p$.

Consequently $b'\ge\varphi(r)$. Since $b'\ln l=O(n)$ and $\ln l\sim J\to\infty$, we have $b'=o(r)$. This permits a stronger estimate than the uniform cycle bound. We claim

~~~math
                     \ln\det M'\ge
                         \left(\tfrac12 e^{-\gamma}-o(1)\right)r .
~~~

Here $\gamma$ is Euler's constant. Use the [divisor graph and flow proof](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-determinant-on-the-divisor-graph) on the saturation of $M'$, which can only decrease its determinant. The invariant span corresponds to a set $E$ of divisors of $r$, excluding $r$, of total weight $r-b'$ with vertex weights $\varphi(d)$. Twice the log determinant is at least the capacity of the cut of $E$, with edges $d,dq^j$ of capacity $\varphi(d)\ln q$ for primes $q$ and $j\ge1$.

Fix $\epsilon>0$ small. Choose a large fixed $P$ so that for all primes $q>P$,

~~~math
              \ln q\ge(e^{-\gamma}-\epsilon)
                                \prod_{\ell\lt q,\ \ell\ {\rm prime}}
                                                \frac{\ell}{\ell-1}
~~~

by [Mertens' product theorem, equation (1.4.18)](https://assets.press.princeton.edu/chapters/s8585.pdf#page=17). Write $r=ab$, with $a$ the full part on primes through $P$ and every prime factor of $b$ larger than $P$. Keep just vertices $ad$ for $d\mid b$. Their total weight $\varphi(a)b$ is a fixed positive fraction of $r$ or larger, since $a/\varphi(a)$ is bounded in terms of $P$. All but $o(r)$ of this weight belongs to $E$.

Starting at each retained vertex other than $r$, send its weight times $(e^{-\gamma}-\epsilon)a/\varphi(a)$ to $r$ by raising the exponents of the primes of $b$ to their full values in increasing prime order. For a step at $q$ from $ad$, the load divided by $\varphi(ad)$ is at most

~~~math
     (e^{-\gamma}-\epsilon)\frac a{\varphi(a)}
                    \prod_{\ell\mid b,\ \ell\lt q,\ \ell\ {\rm prime}}
                               \frac{\ell}{\ell-1}
                    \le\ln q .
~~~

Indeed earlier exponents are free at the starting vertex, and $`\sum_{i=0}^j\varphi(\ell^i)=\ell^j`$. All flow starting in $E$ must cross the cut. Its total is at least $(e^{-\gamma}-\epsilon)(r-o(r))$ for fixed $P$. Letting $\epsilon$ decrease proves the claim. Combining with the exact identity for $`C_1(lr)`$ proves (8).

### Opposite pairs and the missing small primes

We obtain an **absolute positive lower bound** for $\xi$ when $`n\le r<3n`$ at any fixed $B\ge5$ for the signed count, and at any fixed $B\ge7$ for the geometric and exponential kernels. We argue by contradiction along $\xi\to0$.

If a fixed prime $`p_0`$ is missing from $r$, the determinant lower bound just proved improves by a factor $`p_0/(p_0-1)`$. Indeed take $`P>p_0`$ and increase every starting weight in the flow by that factor. The product in Mertens' bound includes the missing prime whereas neither of the products in the edge load does.

In particular at odd $r$ the leading coefficient in (8) doubles to $e^{-\gamma}>0.56$. This contradicts (8) for $B\ge5$, since $`L'(5)<0.355`$ and $L'$ decreases. The argument for the other two weights uses $`D_w(\rho)`$ and $L$ instead of $`D_w^F`$ and $L'$, and works since $`L(7)<0.294`$.

At even $r$, pair opposite sites in the full cycle. The original Fourier series of both $F$ and $`P_\rho`$ have first coefficient $\rho$. Thus the constant coefficient for a pair is at least $1+2\rho^2$. All other coefficients are nonnegative. This gives

~~~math
         D_r^F\le r\left(L'-\tfrac12\ln(1+2\rho^2)\right)
~~~

and the corresponding estimate with $`D_r(\rho),L`$. For $w=lr$ as before, the remaining increments cost $o(r)$ in total. The coefficient on the right is less than $0.27$ at $B=6$ for $F$, and less than $0.274$ at $B=7$ for $`P_\rho`$. Both decrease with $B$. Indeed $R$ increases with $\rho$, so the derivatives of both $L'$ and $L$ in $\rho$ are at least $2/(1+2\rho)>2\rho/(1+2\rho^2)$. Since $e^{-\gamma}/2>0.2805$ (use $`\gamma\le\sum_{j=1}^{1000}1/j-\ln 1000`$), this gives a contradiction throughout these two ranges.

### An explicit comparison for five zero colors

For the remaining signed case take $r$ even and $B\ge5$. We compare at once with a product on the $r/2$ opposite pairs. Put

~~~math
  g_0=1,\qquad(g_1,g_2,g_3,g_4)=
               (0.3706,0.038,0.00124,0.00026),
  \qquad g_j=g_4(g_4/g_3)^{j-4}\quad(j>4),
~~~

with exact decimal values and $`g_{-j}=g_j`$. Write $`G(\theta)=\sum_j g_j e^{ij\theta}`$. We have $`G(0)<1.82034`$ by summing the series, so $G(\theta)\ge2-G(0)>0$.

**Kernel check.** For each $`a\in\{0,1,2\}`$ the kernel $G(v-w)W(v+w)^a$ is positive semidefinite. The assertion at $a=0$ follows from $`g_j\ge0`$. Since $1+2t\cos\theta$ is a convex combination of $1$ and $1+(2/5)\cos\theta$, it suffices to check the other two cases at $t=1/5$. After dividing the power of $W$ by its constant coefficient, its first two Fourier coefficients $`(u_1,u_2)`$ are $(1/5,0)$ and $(10/27,1/27)$ respectively. The coefficient matrix as before has diagonal $`g_j`$, entries $`u_d g_{j+d}`$ at $(j,j+2d)$ and the transpose for $d=1,2$, and zeros elsewhere.

Scale rows and columns at index $j$ by $`g_j^{-1/2}`$. Along every edge incident to $`|j|>10`$ the scaled entry is exactly $`u_d`$ by the geometric tail. Charge each such edge to its endpoints at cost $`u_d`$ apiece using $`2|xy|\le |x|^2+|y|^2`$. The exterior diagonal of one covers all charges there since $`2(u_1+u_2)<1`$. On $[-10,10]$, returning to the original scaling, it suffices to check the matrix with diagonal replaced by

~~~math
         g_j\left(1-\tfrac{10}{27}\mathbf1_{\{|j|\ge9\}}
                       -\tfrac1{27}\mathbf1_{\{|j|\ge7\}}\right).
~~~

For reproducibility the following are the floors of $10^4$ times each elimination pivot divided by the original $`g_j`$. The rows give even and odd indices for $a=1$, then even and odd for $a=2$, each in increasing order.

~~~text
5925 8954 9553 9581 9935 8544 8308 9925 9596 9212 5491
5925 8954 9553 9581 8688 6647 8109 9506 9208 5491
5925 7314 8328 8486 9766 5039  268 2195 6026 7856 4338
5925 7314 8328 8486 4986    7 1449 2284 5789 4064
~~~

These finite rational calculations use only $`A_{ij}\gets A_{ij}-A_{ih}A_{hj}/A_{hh}`$ for $i,j>h$ after recording pivot $`A_{hh}`$ in each parity block. This proves positivity on every finite support, hence for the kernel by absolute convergence.

**All targets at once.** Give frequencies density proportional to the product of $G$ on one representative of every opposite pair. The mean of each $`\cos\theta_j`$ is at least $Q$. Indeed translate the original mask to this target by multiplying by $x^{j-n}$, then use the two-copy comparison above. The translated mask uses zero, one or two members of each pair and the cosine is unaffected by sign. The kernel check therefore applies separately on each pair.

Write $U$ for this product normalized by dividing each factor by $G(0)$, and $\mathcal D=-\ln\mathbb E U$. The quantity $-\ln(G(\theta)/G(0))$ is bounded above and below by positive constants times $1-\cos\theta$ by the positive minimum of $G$, the positive first coefficient and the finite second moment of the coefficients. Jensen in the density proportional to $U$ gives

~~~math
             -\ln\mathbb E U^{2l}
               \le\mathcal D+(2l-1)\frac{\mathbb E U(-\ln U)}
                                             {\mathbb E U}
               \le\mathcal D+O(lr\xi)=\mathcal D+o(r).
~~~

Here $U^{2l}$ is exactly the normalized product on $lr$ sites. If $`\mathcal D<0.3r`$ the preceding scalar bound gives $`C_1(lr)\le\mathcal D+o(r)`$, using the same active-coordinate argument since $r=o(lr\sqrt\xi)$. To obtain the required inequality $`C_1(lr)<\ln p`$ even when $r$ is close to $3n$, also recall the earlier bound $`C_1(lr)\le n(L'+o(1))`$.

Fourier positivity gives $`\mathcal D/r\le\tfrac12\ln G(0)<0.29952`$. If either 3 or 5 is missing from $r$, the improved determinant coefficient is at least $5e^{-\gamma}/8>0.35$, impossible. Thus we need only consider $30\mid r$.

Divide the full cycle into cosets of the subgroup of order 30. Up to a common multiplier the fifteen pairs in each coset have representatives

~~~math
                      \eta^j\{1,\omega^2,\omega\}
                           \qquad(0\le j<5)
~~~

where $\eta$ has order five and $\omega$ has order six. Since $\omega=1+\omega^2$, the product of the three unnormalized factors at fixed $j$ has contributions with formal coordinates $(a,b)$ on $1,\omega^2$ of weight

~~~math
                          d_{a,b}=\sum_i g_{a-i}g_{b-i}g_i .
~~~

Use the same coordinates at all five values of $j$. These terms sum to zero modulo $p$ as $`\sum_{j=0}^4\eta^j=0`$. We have $`d_{0,0}\ge1+2g_1^3>1.101`$, and at each of $(1,0),(0,1),(1,1)$ and their negatives the weight is at least $`g_1+g_1^2+g_1^2g_2>0.512`$ by the summation formula. Keeping just these terms independently on the cosets yields

~~~math
            \mathcal D/r
              \le\tfrac12\ln G(0)
                      -\tfrac1{30}\ln(1.101^5+6(0.512)^5)
              <0.2795\lt e^{-\gamma}/2.
~~~

This contradicts the determinant lower bound. It completes the proof of the absolute gap for short orders. Therefore along $\xi\to0$ the lift (3) with $m=\ln2$ applies for signed counts with $L',A'$ at $B\ge5$, and for the other two weights with $L,A$ at $B\ge7$.

### Comparing a single cycle with several copies

Even when $L'\ge e^{-\gamma}/2$ we obtain for every fixed $B\ge3$ and $k=n$ the stronger numerical bound

~~~math
  \boxed{\displaystyle
    1-Q\gg_B \frac{\varphi(r)}{r\ln(2r/\varphi(r))}
          \gg \frac{1}{\ln\ln n\,\ln\ln\ln n}
                              \qquad(n\le r<3n).}                      \tag{8a}
~~~

The second comparison is for large $n$. Indeed Mertens' theorem gives $\varphi(r)/r\gg1/\ln\ln n$ by including all primes through $\ln n$ in the product. The larger prime factors of $r$ give a factor $1-o(1)$ since there are at most $\ln(3n)/\ln\ln n$ of them.

It suffices to work along $\xi\to0$. Take a large fixed price $s$ depending only on $B$, and a greatest-rank minimizer $N$ at width $r$ and price $s$, of codimension $d$. With $w$ as in the proof of (8), the active-coordinate estimate gives

~~~math
              C_s(r)\le C_s(w)\le C_v(w)+o(n)
                                   \le n(L'+o(1))<\ln p.
~~~

Here the cost of raising the price is at most $s$ times the codimension at $v$, which is $o(n)$ by (5) and the active-coordinate estimate at width $w$. Thus $`\det N<p`$. The cyclic ideal argument again gives $d\ge\varphi(r)$.

First we have

~~~math
                      D_r^F\le \ln\det N+C_B d                       \tag{8b}
~~~

with $`C_B`$ independent of $s$. Indeed $F(\theta)/F(0)$ is the squared modulus of a characteristic function. Its denominator is proportional to $`|1-Re^{i\theta}|^2`$ and its numerator is proportional to $1-2\rho R+R^2+2(\rho-R)\cos\theta$. The latter is strictly positive with positive cosine coefficient, hence a positive multiple of $`|1+\lambda e^{i\theta}|^2`$ for some $`0<\lambda<1`$. The digit is a sum of independent Bernoulli and geometric digits with generating function

~~~math
                   \frac{1+\lambda z}{1+\lambda}\frac{1-R}{1-Rz}.
~~~

Consequently $`D_r^F`$ is the collision entropy of the modular sum of independent such digits. It is at most Shannon entropy. Apply the [projection entropy bound](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side), which uses only a variance bound on the digits. Explicitly $N$ is saturated in $\mathbb Z^r$ since it is primitive in the modular relations and $`\det N<p`$. Projection off its span determines the reading. The projected integer lattice has determinant $1/\det N$. Smoothing by its centered Voronoi cell costs second moment at most $d/12$ by projecting the centered unit cube and choosing a shortest representative. The projected digits have covariance trace $`O_B(d)`$, so the smoothed differential entropy is at most $`C_B d`$. This gives (8b).

For an integer $h$ sufficiently large in terms of $B,s$ we have the complementary bound

~~~math
              D_{hr}^F\ge \ln\det N+(s-C_0)d
                                -O_{B,s}(r e^{-c_{B,s}h}) ,          \tag{8c}
~~~

where $`C_0`$ is absolute and $`c_{B,s}>0`$. To see this, repeat each factor $h$ times and use $`F(\theta)/F(0)\le e^{-c_B(1-\cos\theta)}`$. By the [normalized Gaussian comparison](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters), for $`\sigma=2\sqrt{c_B h}/\pi`$,

~~~math
          e^{-D_{hr}^F}\le
            \frac{\Theta_N(\sigma)\Theta_\Gamma(\sigma)}
                       {\Theta_{\mathbb Z}(\sigma)^r},
 \qquad \Theta_U(\sigma)=\sum_{z\in U}e^{-\|z\|^2/(2\sigma^2)},
~~~

where $\Gamma$ is the projection of the modular relations off $N$. Both $e^{-s}\Gamma$ and $`e^s N^*`$ are weakly stable by optimality, with dual taken in the span. By the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at width one and monotonicity of the normalized Gaussian sum by Poisson summation, $`\Theta_\Gamma(\sigma)\le (C\sigma e^{-s})^d`$ for $\sigma\ge e^s$. Also by Poisson summation and the same estimate at width $e^s/(2\pi\sigma)$,

~~~math
       \Theta_N(\sigma)=
        \frac{(\sqrt{2\pi}\sigma)^{r-d}}{\det N}
           \Theta_{e^s N^*}\big(e^s/(2\pi\sigma)\big)
        \le\frac{(\sqrt{2\pi}\sigma)^{r-d}}{\det N}
                        \exp(O_{B,s}(r e^{-c_{B,s}h})).
~~~

Use $`\Theta_{\mathbb Z}(\sigma)\ge\sqrt{2\pi}\sigma`$ to obtain (8c).

Choose $`s>C_0+C_B+2`$ and then $`h=\lceil K_B\ln(2r/\varphi(r))\rceil`$ with $`K_B`$ so large that the error costs at most $\varphi(r)$. Subtracting (8b) from (8c) cancels the **same determinant** and gives

~~~math
              \varphi(r)\le D_{hr}^F-D_r^F\ll_B hr\xi
~~~

by the one-site upper bound starting at $r\ge n$. This proves (8a). The argument also works with $`P_\rho/P_\rho(0)`$ at fixed $B\ge4$ since this is the squared modulus of the geometric characteristic function, and $`L<\ln2`$.

Together with (3) at $r\ge3n$ this gives at **every** order for fixed $B\ge3$ and $k=n$

~~~math
        \boxed{\displaystyle
          1-Q\ge\left(\frac{9(\ln2-L')}{4(\ln2) A'}-o(1)\right)
                            \left(\frac{\ln\ln n}{\ln n}\right)^3 .}   \tag{9}
~~~

The same argument with $`D_w(\rho)`$ and $L,A$ gives the corresponding bound for the geometric and exponential weights at fixed $B\ge4$.

## The relative error for arbitrarily small weights

Return to $t\to0$ with $Q\ge\eta$. If $\delta$ is the largest fraction of positions with distinct binary subset sums, the [sparse estimate (3)](one-central-target-for-geometric-digits-in-a-prime-cycle.md#sparse-activity) gives $`\delta\ll_\eta t`$. Indeed it applies at every nonzero target with both exponents one when $t\le\delta$. For the exponential kernel first use comparison with the geometric one. In particular $n\to\infty$, and by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) the original log support divided by $n$ satisfies

~~~math
                    s\ll_\eta t\ln(1/t).
~~~

We choose $w$ and a nontorsion unit reducing to $x$ such that $H=o(1)$ and

~~~math
 \frac{k}{w\xi}=o(1),\qquad C_9(w)<\ln p,\qquad
 \text{all minimizing lattices through price nine agree on all masks}.  \tag{10}
~~~

It suffices to treat sequences on which $\xi$ tends to zero or stays bounded below.

If $\xi\to0$, take

~~~math
     u=\max\{\rho,(\ln h)^{-5}\},\qquad
     w=\left\lfloor\frac{n}{\xi\sqrt u}\right\rfloor .
~~~

Then $u\to0$, $\ell(u)\ge(\ln h)^{-6}$ eventually, $`k/(w\xi)=O_C(\sqrt u)`$ and (4) gives $`D_w(u)\ll_C n\sqrt u`$ with $`D_w(u)/w\ll_C u\xi`$. Thus (6) holds and (7) and (10) follow, using $`C_9(w)\le C_v(w)+9b`$.

If $\xi$ stays bounded below, take $w=\lfloor n/\sqrt t\rfloor$. By the [lattice profile theorem (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), the normalized minimum at price $\ln\sqrt2$ is $O(s)$ at width $n$. Its simultaneous lift covers width $w$ and price nine for sufficiently small $t$ since $s=o(\sqrt t)$. It has $H\ll s$. The proof of the profile theorem through (4) uses only $\ln p>(n-1)\ln2$ and $r\ge n$. Taking at most $\lceil w/n\rceil$ copies of the original width-$`n`$ minimizer at price $\ln\sqrt2$ gives $`C_9(w)\ll w s=o(n)`$ by monotonicity in width.

In both cases the minimal polynomial is a marked factor of the gcd of the greatest-rank minimizing lattice on the first $n$ sites at price $\ln\sqrt2$, by (10). The [degree estimate (1) for every marked factor](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives

~~~math
         D\ll n s^{4/3}/\ln(1/s)
                         \ll_\eta n t^{4/3}\ln^{1/3}(1/t).
~~~

We need a lower bound on $`D_w(\rho)`$ that retains its size even if $\xi$ tends to zero. Put $z=\min(\rho,H/2)$ and write $`Z_{w,y}(z)`$ for the weight of signed zero returns at $y$ on all $w$ sites. For a greatest-rank price-nine minimizer $M$ at width $w$, all its rows vanish at the chosen unit $\alpha$. The [projection comparison (5)](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#a-derivative-estimate-for-one-finite-word) with parameter $2z$ therefore gives

~~~math
           \ln Z_{w,x}(z)\le\ln Z_{w,\alpha}(z)+O(wz^3).
~~~

Only saturation and the minimization at price nine are needed for that comparison, as in the [double-length argument](one-ratio-of-three-digit-counts-shared-by-many-generators.md#comparing-the-return-counts-at-twice-the-length). Saturation follows from $`C_9(w)<\ln p`$.

By the [limiting pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), the log mean of $`\exp(H\sum_{i<w}\Re\chi(\alpha^i))`$ over uniform characters of $\mathbb Z[\alpha]$ is at most $`w P_\alpha(H)`$, with $`P_\alpha(H)=o(H)`$. Bound the signed factors $1+2z\Re\chi(\alpha^i)$ by exponentials and use Hölder with $2z/H\le1$ to obtain

~~~math
            \ln Z_{w,\alpha}(z)
                     \le w\frac{2z}{H}P_\alpha(H)=o(wz).
~~~

Finally $`\ln P_z(\theta)=\ln(1+2z\cos\theta)+O(z^2)`$ uniformly. Integrating the product and using $\ell(z)\ge2z$ gives

~~~math
              D_w(\rho)\ge D_w(z)
                \ge (1-o(1))w\min(2\rho,H).
~~~

But by (4) at $\rho$ and (10),

~~~math
          D_w(\rho)\le k\ell(\rho)+w a(\rho)\xi
                             =(2+o(1))wt\xi .
~~~

Since $\xi\le1-\eta$ and $\rho\ge t$, the minimum must be $H$ eventually. This proves (1).

## Attainment on long rows if growth fails

If uniform growth fails, choose nontorsion units $\alpha$ with $H\to0$ as in the [single row construction](one-ratio-of-three-digit-counts-shared-by-many-generators.md#finding-a-single-row-length). At each unit prescribe a fixed number of positive weights $t=t(H)$ tending to zero at arbitrary rates. The number of choices stays bounded as $H\to0$. For arbitrarily large row lengths $j$ at that unit we can require simultaneously

~~~math
      \boxed{\displaystyle
           1-Q_{j,\alpha}(t)=(1+o(1))\min\{1,H/(2t)\}.}              \tag{11}
~~~

Here $`Q_{j,\alpha}`$ is the signed ratio on the full row with target $\alpha^j$. The error in (11) tends to zero as $H\to0$. In particular choosing $t$ the reciprocal of an integer nearest $1/H$ makes this ratio tend to $1/2$.

To see this, use (4) on the character torus of $\mathbb Z[\alpha]$ starting at length $k=j$. Translation preserves Haar measure since $\alpha$ is a unit. The two-copy comparison uses that sum and difference of two independent uniform characters are independent uniform characters, by surjectivity of that map on the torus. The lower bound on $`D_w(\rho)`$ just proved holds there without projection, for **every** $w$. Divide by $w$ in (4) at $\rho$, then let $w$ tend to infinity at fixed $j,\alpha,t$. This gives

~~~math
       1-Q_{j,\alpha}(t)\ge(1-o(1))\min\{1,H/(2t)\}
~~~

uniformly in $j$. Conversely the [signed defect bound and consecutive ratio formula](one-ratio-of-three-digit-counts-shared-by-many-generators.md#finding-a-single-row-length) give

~~~math
  \begin{aligned}
   \frac{2t}{1+2t}\sum_{j=0}^{N-1}(1-Q_{j,\alpha}(t))
     &\le\sum_{j=0}^{N-1}\ln\frac{1+2t}{1+2tQ_{j,\alpha}(t)}
      \\&\le NH+D\ln(1+2N).
  \end{aligned}
~~~

The empty row has ratio zero. Choose $N$ sufficiently large that the last term is $o(NH)$. The mean deficit is at most $`(1+o(1))\min\{1,H/(2t)\}`$ using also the trivial bound one. After normalization by this minimum, the mean absolute difference from one is $o(1)$ by the uniform lower bound. Summing over the prescribed weights proves (11), with $j$ in the upper half of the range if desired.

After fixing such a row, the [product construction (7)–(9)](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-exact-product-on-many-residue-classes) and [prime selection](one-ratio-of-three-digit-counts-shared-by-many-generators.md#choosing-the-same-subgroup-at-a-positive-fraction-of-primes) preserve the entire rational function of $t$. Thus all these values occur together at a positive fraction of primes at every sufficiently large bit length $n$, each time for $\gg n$ generators of one subgroup of order in $(\sqrt p,(p-1)/2]$. The fraction and implied constant depend on the chosen row. The $H$ in (11) refers to the starting unit, with no minimality claim among units reducing at those primes.
