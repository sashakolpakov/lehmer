# The binary count between the first and second powers of the angular scale

## Closing the interval above one

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$ with $H=\ln M(P)\to0$. Put

~~~math
 \begin{gathered}
  Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad X=dZL,\quad
   \gamma=4^{-1/3},\quad K=\lfloor d/(\gamma Z)\rfloor,
  \\ s_j=\sum_{P(z)=0}\left(\frac z{\max(1,|z|)^2}\right)^j,\qquad
  \mathcal A=\frac K{d^2}\sum_{j\ge1}\frac{|s_j|^2}{j}2^{-j/K}.
 \end{gathered}
~~~

Use the first $N$ powers starting at one, at $\alpha$ or at any root of $P$ modulo any prime of bit length at least $N$. Let $`W_N`$ denote either the log number of ordinary binary sums or minus the log probability that two independent fair binary sums agree.

**Theorem.** Suppose $\mathcal A\to\ln 2$, the [lower limit allowed by the Abel bound](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound). Then

~~~math
 \boxed{\displaystyle
  W_N=NH+\left(\frac{\gamma\lambda}{2}+o(1)\right)X,\qquad
   \frac{\ln(N/d)}{L}\to\lambda,\qquad 1<\lambda\le4.}                \tag{1}
~~~

Thus the formula with $\ln(N/d)/L$ in place of $\lambda$ is uniform on closed subintervals of $(1,4]$. The [earlier calculation (1)–(3)](the-binary-count-across-an-interval-of-widths.md#a-count-from-one-angular-measurement) proves this for $2\le\lambda\le4$. The new range is $`1<\lambda<2`$. All assertions are conditional on the Abel limit. The result gives no absolute lower bound for $`W_N/N`$ as $N/d$ grows.

Two different uses of the powers $3^i$ are central. The degree of the marked unit falls by at most a factor two after pure substitutions are removed. Also the polynomials obtained by raising all the roots of an integral polynomial to these powers agree modulo high powers of three. The first fact allows us to count groups of close roots. The second bounds the number of distinct images contributed by the other factors.

## The first slope at this width

Fix $`1<\lambda<2`$. Work first at the complex root. Use the notation of the [sorted list criterion (3)–(8)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#a-single-list-of-all-incoming-powers) with $n=N$. Thus $t$ is the minimum log covolume per rank of a nonzero relation lattice, $G$ the first slope gcd, $D=\deg G$, $h=\ln M(G)$, $Y=N(t-h)$ and $\ell=\ln(1/t)$. Use $`E_F(v)`$ for log shift volume minus $`vH_F`$ where $`H_F=\ln M(F)`$ and write $`E_F=E_F(N)`$.

The [bounds (3) at this width](the-binary-count-across-an-interval-of-widths.md#a-count-from-one-angular-measurement) put the collision entropy $`u_N`$ between two fixed positive multiples of $X$. Also $`E_P=(\gamma\lambda/2+o(1))X`$ by [the cutoff computation](the-binary-count-across-an-interval-of-widths.md#equality-throughout-the-interval), so the fitting shifts of $P$ give $t=O(X/N)=o(1)$. The [first slope comparison](../2026-12-21/the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) now gives

~~~math
      Nt\sim u_N\asymp X,\quad
      \ell\sim(\lambda-1)L,\quad Y=O(X),\quad D\ll Y/\ell\ll dZ.
                                                                         \tag{2}
~~~

We will prove $D=o(dZ)$.

Until the last section assume $P$ has exponent gcd one. Choose

~~~math
   m=\left\lfloor\frac{\ell}{10\ln3}\right\rfloor,\quad q_i=3^i
           \quad(m\le i\le2m),\qquad Q=3^{2m}\le t^{-1/5}.
~~~

In particular $m\asymp L$ and $Q\le Z^{1/4}$ eventually. Write $`P_i`$ for the minimal polynomial of $`\alpha^{q_i}`$. The [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) gives $`e_i=d/\deg P_i\le2`$, since the squarefree radical is three. The $`P_i`$ are pairwise coprime by their distinct positive absolute logarithmic heights $`q_iH/d`$.

## A positive cost for each marked image

Suppose $A$ is a monic unit polynomial of degree $b=O(mdZ)$ containing $r\ge1$ of the different $`P_i`$. We claim

~~~math
                  E_A(N)+b\gg r X.                                  \tag{3}
~~~

The constant may depend on $\lambda$ and the degree bound. It suffices to consider $`E_A(N)+b\le mX`$, since $r\le m+1$. At $W=\lceil dZ^6\rceil$ the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_A(W)+b\ll E_A(N)+b`$, since $\ln(N/b)\gg L$. For its [optimizing density (6)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant) write $\nu$ for the density, $`\mu_A`$ for the folded measure and $\delta$ for the mean error. We have

~~~math
     W\delta+\tfrac12\mathcal E(\nu)\le E_A(W)+b/2,\qquad
     \mathcal E(\nu)=\sum_{j\ge1}\frac{|\widehat\nu(j)|^2}j .
~~~

Let $`\Pi_s`$ be the Poisson kernel with coefficients $`e^{-s|j|}`$ and take $s=1/(dZ^{5/2})$. The [differentiated Poisson estimate above (17)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#energy-forced-by-the-extra-roots-above-the-long-cutoff) gives

~~~math
     \|\Pi_s*(\mu_A-\nu)\|_1\ll\delta/s
                       \ll mX/(Ws)=o(d).                              \tag{4}
~~~

Here we keep the folded measure for all unmarked roots. Their distances from the circle need no bound.

For each marked $`P_i`$, the pushforward of $`\mu_P`$ by $`q_i`$ is $`e_i\mu_{P_i}`$. Replacing this pushforward after smoothing by the smoothed counting measure on the powered root directions has $L^1$ cost $`O(q_iH/s)=o(d)`$, by the same Poisson derivative estimate. By [angular rigidity for the actual roots](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#clusters-of-the-actual-conjugates) with $\epsilon=1/4$, all but $o(d)$ original labels lie in $O(d/Z)$ groups of size $O(Z)$, of diameter $O(1/(dZ^{11/4}))$. After powering each group has diameter $O(s)$ in turns.

It follows that $`\Pi_s*\nu`$ contains submeasures of total mass $\gg rd$ in $O(rd/Z)$ groups, each supported on an arc of length $O(s)$. Indeed add the marked counting measures after smoothing and dividing each by $`e_i`$. They have mass at least $rd/2$. The positive part of their excess over $`\Pi_s*\nu`$ has mass $o(rd)$ by (4), the individual replacement errors and $`\sum_{\text{marked }i}\mu_{P_i}\le\mu_A`$. Retain only the grouped labels within distance $10s$ of their centers, keeping a fixed positive fraction by the Poisson formula. Where necessary reduce these densities pointwise in proportion to their contributions to fit below $`\Pi_s*\nu`$. This costs at most the same $o(rd)$, even if different groups overlap.

Let $`b_j`$ denote the masses of the resulting groups. Cauchy–Schwarz gives $`\sum_j b_j^2\gg rdZ`$. For $dZ^{3/2}\le U\le dZ^2$, integrate the Fejér kernel of order $\lfloor U\rfloor$ against two copies of $`\Pi_s*\nu`$ at their difference. Its value within any one group is $(1-o(1))U$ since $Us=o(1)$, and its value elsewhere is nonnegative. Hence

~~~math
       b^2+2\sum_{j\ge1}(1-j/U)_+|\widehat\nu(j)|^2\gg UrdZ .
~~~

We dropped the damping factors for an upper estimate on the left. The zero mode is $o(UrdZ)$ since $m=O(L)$. Integrate with $dU/U^2$ on the indicated range. Each positive frequency has total weight at most $1/j$ and the logarithmic length is $L/2$. This proves $\mathcal E(\nu)\gg rX$ and (3).

## The initial cut

The powered layers of $G$ at $`q_m`$ put at $y$ the decreasing list of multiplicities of its $`q_m`$ preimages. By [interleaving and the cut estimates (3)–(6)](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-two-divisors-at-one-cut), valid for integer strides up to $1/t$, the sum of the layer excesses plus degrees is $O(Y)$. Choose a rank

~~~math
             m^{1/20}\le a\le m^{1/10}
~~~

at which the layer $J$ satisfies $`a(E_J+d_J)\ll Y/\ln m`$, using the harmonic sum over this interval. By (3), $J$ cannot contain $`P_m`$ since $`E_J+d_J=o(X)`$. Consequently

~~~math
             B=G/\gcd(G,J(T^{q_m}))
~~~

contains $P$. The linked cut estimates give

~~~math
                 E_B\le Y+o(Y),\qquad d_B\ge D-o(Y/\ell).            \tag{5}
~~~

Every fiber of the $`q_m`$th power on the distinct roots of $B$ contains fewer than $a$ roots. Only preimages whose multiplicity exceeds the old $`a`$th largest can survive.

## Congruences along one sequence of powers

Let $`F_i`$ be obtained by raising all the roots of $B$ to $3^i$ with multiplicities **added**, and $`B_i`$ the first layer, with maximum multiplicity. Put $`F=F_m`$. Then

~~~math
               F_i\equiv F\pmod {3^m}\quad (m\lt i\le2m).               \tag{6}
~~~

For an integer matrix $C$, $\mathop{\mathrm{tr}} C^{3^s}\equiv\mathop{\mathrm{tr}} C^{3^{s-1}}\pmod {3^s}$ for $s\ge1$. Indeed group the cyclic index words in the trace by least period $3^j$. A full orbit at $j=s$ contributes a multiple of $3^s$. For $`j<s`$ the difference contributes $3^j(b^{3^{s-j}}-b^{3^{s-1-j}})$ for the integer product $b$ around the shortest word. Cubing increases by at least one the power of three in a congruence modulo three or higher, and $b^3\equiv b\bmod 3$. Apply this trace calculation to every exterior power of the companion matrix of $B$. The traces of their powers are the signed coefficients of $`F_i`$, proving (6).

For a polynomial $R$ write $`f_R(v)=vH_R+E_R(v)`$ for its log shift volume. Put $V=\lfloor N/Q\rfloor$. Then

~~~math
                   f_F(V)\ll a X,\qquad f_{B_i}(V)\ll X.             \tag{7}
~~~

In fact the sum of $`E_R(V)+d_R`$ over the layers $R$ at any $`q_i`$ is $O(X)$ by [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2V$ and (5). Here $`d_B=o(V)`$ by (2), and $`E_B(2q_i V)\le2 E_B(N)`$ by subadditivity. The linear terms sum to $`Vq_iH_B\le Nt=O(X)`$. This proves the second bound. At $`q_m`$ there are at most $a$ nonconstant layers and their product is $F$. For any $a$ monic polynomials $`R_j`$,

~~~math
     f_{\prod R_j}(V)
        \le \frac1a\sum_j f_{R_j^a}(V)
        \le a\sum_j(f_{R_j}(V)+d_{R_j}/2).
~~~

The first inequality is Hölder for the Gram determinant. Its square-volume integral is the average of $`\prod_{\ell=1}^V|R(z_\ell)|^2`$ against the squared Vandermonde times product probability on the unit circle divided by $V!$, by expanding both determinants. The second is the [finite power estimate (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial). Padding by ones proves (7).

## The size of the union with maximum multiplicities

We claim

~~~math
        \deg\mathop{\mathrm{lcm}}_{m\lt i\le2m}B_i
                                \ll \sqrt{ma}\, X/L.                 \tag{8}
~~~

We give the modification of the [successive resultant proof (5)–(7)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#charging-the-degree-at-each-step) since the modulus in (6) is composite.

Start with $C=F^b$ for $b=\lceil\sqrt{m/a}\rceil$. Adjoin each $`B_i`$ to $C$ by lcm. Every resulting degree is at most $(m+b)D=o(V)$ by (2). At a step write

~~~math
       J'=\gcd(C,B_i),\quad C'=\mathop{\mathrm{lcm}}(C,B_i),\qquad
                  U=B_i/J',\quad g=\deg U=\deg C'-\deg C.
~~~

Remove from $F$ the full powers of each irreducible factor whose multiplicity in $J'$ exceeds $b/2$ times its multiplicity in $F$. Denote the removed polynomial by $R$. Since $F^b\mid C$,

~~~math
      d_R\le 2D/b,\qquad (F/R)^{\lfloor b/2\rfloor}\mid C/J'.
~~~

By $`U\mid B_i\mid F_i`$ and (6), multiplication by $F$ on $\mathbb Z[T]/(U)$ has all entries divisible by $3^m$. If $`g>d_R`$, the $`g-d_R`$ elements $`R,TR,\ldots,T^{g-d_R-1}R`$ extend to an integral basis by adding the powers of degree below $`d_R`$, since $R$ is monic. Multiplication by $F/R$ sends these elements into $3^m$ times the lattice. Its determinant is the resultant up to sign and is nonzero by coprimality. Thus even without a gcd theory over $\mathbb Z/3^m\mathbb Z$,

~~~math
       \ln|\mathop{\mathrm{Res}}(C/J',U)|
          \ge\lfloor b/2\rfloor (g-2D/b)m\ln3 .
~~~

For $`g\le d_R`$ the inequality follows from integrality.

Sum over the steps. The linked shift index bound telescopes at common width $V$. By (7) and the finite power estimate the sum of the left sides is at most

~~~math
    f_{F^b}(V)+\sum_{i=m+1}^{2m} f_{B_i}(V)
                      \ll (b^2a+m)X\ll mX .
~~~

As $m\asymp L$, the final degree is bounded by $`bD+2mD/b+O(mX/(bL))\ll\sqrt{ma}\,X/L`$. This proves (8).

## Sorting all the later layers

Suppose $D\gg dZ$ on a subsequence, so $Y\asymp X$ by (2). Use the [sorted list construction (4)–(6)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#a-single-list-of-all-incoming-powers) with the $m$ strides $`q_i`$, $`m<i\le2m`$, and input $B$ at every stride. The estimate (5) there holds unchanged with $Q$ our maximum stride. Indeed it uses interleaving for integer strides, $8Q(2mN)\le8N/t$ eventually and $mQt=o(1)$. Our (5) gives the required input bounds. At $w=2mN$ choose the common rank by harmonic averaging,

~~~math
        m^{1/5}\le j\le m^{1/3},\qquad A=V_j(B),\qquad
               j(E_A(w)+d_A)\ll mY/\ln m.                            \tag{9}
~~~

By (3), since $`d_A\le mD`$ and $`E_A(N)\le E_A(w)`$, at most $O(m/(j\ln m))=o(m)$ marked images can occur in $A$.

Apply [the splitting proof (7)–(10)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#splitting-at-the-common-rank) at the remaining strides. We specify both changes since the number of strides is now much smaller. For $`S_i=B/\gcd(B,A(T^{q_i}))`$ there are fewer than $j$ nonconstant outputs from sorting the powered layers of $`S_i`$. Each divides the lcm in (8). Thus the first change is

~~~math
            \sum_i d_{S_i}\ll j\sqrt{ma}\,X/L=o(mY/\ell),
~~~

since $`1/3+1/2+1/20<1`$. For the second, in the estimate (10) there, the square root term becomes $`O(\sqrt{Z_0mY/\ln m})`$ and the other term is $O(mD\cdot mY/(wj\ln m))$, by (9). Both are $`o(Z_0)`$ since $`Z_0=\sum_i E_{S_i}\ge(1-o(1))mY`$. All pushforward identities use only multiplication by an integer on the circle. The errors $m^2DQt$ and $`mDQZ_0/N`$ are still $`o(Z_0)`$. The same variational comparison therefore gives

~~~math
            \sum_i E_{B/S_i}=o(mY),\qquad
            \sum_i d_{B/S_i}=o(mY/\ell).
~~~

Adding the two degree bounds contradicts (5) at the $(1-o(1))m$ retained strides. This proves $D=o(dZ)$.

## Recovering the count

Write $G=PC$ with $l=\deg C=o(dZ)$. We have $`H_C\le t=O(X/N)`$, $`E_G=Y+o(Y)=O(X)`$ and $`E_C=O(X)`$ by the [signed sum estimate used in (4)](the-binary-count-across-an-interval-of-widths.md#identifying-a-polynomial-at-the-shorter-width). These are the hypotheses for the [separation and prime comparison (5)–(7)](the-binary-count-across-an-interval-of-widths.md#separating-the-two-widths). The collision identity for the polynomial used there is unnecessary for those estimates. We detail why the new degree saving removes the loss at shorter widths.

In that notation $`t_N=2E_P(N)/X\to\gamma\lambda`$, $\sigma\to\gamma$ and the long determinant parameter $`t_{\rm long}=2E_P(\lceil dZ^4L^2\rceil)/X\to4\gamma`$. Thus $`s=\min(t_N,\sigma)\to\gamma=1/\sqrt{4\gamma}`$. In (7) there choose $c=4\sqrt{4\gamma}/3$ and $a'=2/(c\sqrt{4\gamma})$. For the short central vector $z$, weighted prime sum $v$ and vector $y$ of the cofactor optimizer $`\nu_C`$ this gives

~~~math
    \|z+a'v\|^2=o(ZL),\qquad
    a'd\langle y,v\rangle\le lL/2+o(X)=o(X),\qquad
    \|y\|^2=O(ZL).
~~~

Consequently $`\mathcal B(\mu_P,\nu_C)\ge d\langle z,y\rangle-o(X)\ge-o(X)`$ by Cauchy–Schwarz. The first line of (5) there yields $`E_G\ge E_P-o(X)`$. Now

~~~math
          u_N=Nt+o(X)=Nh+E_G+o(X)
                     \ge NH+E_P-o(X).
~~~

The [projected cube estimate](recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) for $P$ gives the matching upper bound for the log support up to $O(dL)=o(X)$.

If $`P(T)=P_0(T^b)`$ with maximal $b$, use $\alpha^b$ at the two rounded widths $N/b$. Its degree is $d/b$, its log measure is unchanged and $X$ divides by $b$. Its cutoff $`K_0`$ is $\lfloor K/b\rfloor$. Its Abel measurement is at most the original one, since $`s_j(P)=0`$ unless $b\mid j$ and $`s_{bj}(P)=b s_j(P_0)`$, with $`bK_0\le K`$. The Abel lower bound gives the same limit for $`P_0`$. The first $b$ powers are independent over $\mathbb Q(\alpha^b)$, so both counts in logarithmic units add over the residue classes. This proves (1) at every complex reading.

Finally the [prime transfer through (4)](the-binary-count-across-an-interval-of-widths.md#identifying-a-polynomial-at-the-shorter-width) gives collision entropy at least its complex value minus $o(X)$ at every stated reduction. Its proof uses the original collision polynomial at the prime and only the upper bound on $`E_P(N)`$ and the growth of the width. Reduction cannot increase the support. The two counts therefore have the same formula at the prime.
