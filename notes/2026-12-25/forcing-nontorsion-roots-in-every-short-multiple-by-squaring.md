# Forcing nontorsion roots in every short multiple by squaring

## The bound on the short polynomial

Let $\alpha$ be a nontorsion algebraic unit of degree $d$. Suppose

~~~math
 S_N(\alpha)=\ln\left|\sum_{i=0}^{N-1}\{0,\alpha^i\}\right|\le Y,\qquad
 L=\ln(N/Y),\quad Z=\sqrt{NdL}/Y,\quad X=dZL .
~~~

For monic integral $F$ with unit constant term let $d_F$ be its degree, $f_F$ the number of its roots which are not roots of unity, with multiplicities, and $H_F=\ln M(F)$. Write $t_v(F)$ for the log Euclidean volume of the coefficient vectors of $F,TF,\ldots,T^{v-d_F-1}F$.

**Theorem.** Fix $\delta>0$. For sufficiently large $L$ with $Z\ge e^{\delta L}$, every such $F$ with $F(\alpha)=0$ at every width $2d_F\le v\le N$ satisfies

~~~math
 \boxed{\displaystyle
      t_v(F)\gg_\delta \min\left\{v,\ X,\ \frac{X^2}{L f_F}\right\}.}     \tag{1}
~~~

In particular, if $t_v(F)\le S=o(\min(v,X))$, then $f_FS\gg_\delta X^2/L$. Even with arbitrarily many cyclotomic factors, such an $F$ must have many nontorsion roots beyond the conjugates of $\alpha$. The conclusion holds for every multiple, including ones chosen after comparing different widths.

For example, the [binary kernel bounds (5)](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#setting-up-a-failed-bound) at rate $s=S_v(\alpha)/v$ supply an $F$ with $t_v(F)\ll S_v(\alpha)$ and $f_F\ll S_v(\alpha)s^{1/3}/\ln(1/s)$ for small $s$. Thus (1) recovers the [short prefix estimate (1a)](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#the-bound). The proof below uses only the initial determinant estimates from that note. It replaces the argument about many prime exponents and simultaneous degree drops by an iteration at the single prime $2$.

## Initial bounds

Suppose (1) fails along a sequence with $L\to\infty$. Put $S=t_v(F)$ and $f=f_F$. Then

~~~math
       S/v\to0,\qquad S/X\to0,\qquad f S L/X^2\to0 .                    \tag{2}
~~~

The [degree bound (3)](../2026-12-24/a-two-width-bound-from-all-the-nontorsion-roots.md#parameters-for-a-contradiction) and Jensen's inequality give $d_F\ll S$ and $v H_F\le 2S$. By the [bound on all binary remainders](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width), $S_v(\alpha)\ll S$.

Here are the details of the [initialization with nested polynomials](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#setting-up-a-failed-bound). Use the two native polynomials $`G_*,F_*`$ for $\alpha$ at $N,v$ with budgets $Y,CS$. They satisfy $`G_*\mid F_*`$, both have $\alpha$ as a root, their volumes in logarithms are $O(Y),O(S)$, and their degrees are $o(N),o(v)$ respectively. We keep the given $F$ for the subsequent iteration. With $`f_*=f_{G_*}`$ we have

~~~math
 d\le f_*\ll Ye^{-L/3}/L,\qquad
 Z^2=e^L dL/Y\ll e^{2L/3},\qquad X\ll Y,\qquad
 \ln(N/d)\asymp L .
~~~

Here and below the constants may depend on $\delta$. Set $\lambda=\ln(v/S)$. Since $S\gg d$, we have $\lambda=O(L)$. The [two-width bound (2)](../2026-12-24/a-two-width-bound-from-all-the-nontorsion-roots.md#the-inequality) on $`G_*\mid F_*`$ with parameter $`U\asymp Z\sqrt{f_*/d}`$ gives

~~~math
              S\gg(f_*/d)^{3/2} d Z\sqrt{L\lambda}.
~~~

Indeed $\ln U\gg L$, so the term $U^{4/3}\lambda$ exceeds $U\sqrt{L\lambda}$. Consequently $\lambda=o(L)$, $v/d=Z^{1+o(1)}$ and $`f_*/d\ll L^{1/3}`$. Apply [torsion removal with a marked divisor](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#the-degree-after-removing-torsion) keeping the minimal polynomial of $\alpha$. Its cost factor is bounded since $`(f_*/d)\ln(2f_*/d)\ll L`$ and $`N/d_{G_*}\gg e^L`$. This gives a nontorsion polynomial $G$ with

~~~math
               G(\alpha)=0,\qquad d_G\ll dL^{1/3},\qquad t_N(G)\ll Y .
~~~

No assumption on pure substitutions in the minimal polynomial is needed.

## What is kept in the iteration

Allow the budgets $Y,S,f$ and widths $W,v$ to change, initially $W=N$. Use a common root $\beta$ of $G,F$ of degree $n$, initially $\beta=\alpha$, $n=d$. The polynomial $G$ stays purely nontorsion. All polynomials are monic integral with unit constant term. Take $g=dL^{1/3}$ initially as a degree budget for $G$. Keep $L,Z$ fixed from the original data. Write $u=\lfloor v\rfloor$, and track

~~~math
 \Phi=\frac{t_u(G)+W H_G}{Y}+\frac{d_G}{g},\qquad
 \Psi=\frac{t_u(F)+d_F}{S}+\frac{f_F}{f}.                              \tag{3}
~~~

These sums are initially bounded, using $N H_G\le 2t_N(G)$. Using the short width in both sums will avoid repeated losses in comparing widths. Define the current quantities

~~~math
 U=\frac{\sqrt{WnL}}Y,\qquad
 b=\frac{S^2}{n^2U^2 L},\qquad
 \Delta=\frac{f S}{n^2 U^2 L}.
~~~

Initially $b=o(L)$, $\Delta=o(1)$ and $S/(nUL)=o(1)$ by (2). We give steps which never increase any of these three quantities or $S/Y$, and leave $S/v$ unchanged. A strict step multiplies $b$ by at most $18/25$. A neutral step halves $n$ and every budget and width. We need only

~~~math
                  k=\lceil 10\log_2 L\rceil
~~~

strict steps. In this range, with any number of neutral steps, each of $W,Y,g,v,S,f$ divided by $n$ changes from its initial value by at most powers of $L$ in either direction. This follows from the updates below, each of which multiplies these ratios by bounded factors bounded away from zero. Consequently throughout the iteration

~~~math
 \begin{gathered}
   \ln(W/Y)=L+O(\ln L),\qquad \ln(W/n)\asymp L,\qquad
   U=Z^{1+o(1)},\qquad v/n=Z^{1+o(1)},\qquad g/n=Z^{o(1)},
   \\ S/n,\ f/n\le Z^{1+o(1)},\qquad S/Y=o(1),\qquad v=o(W).
 \end{gathered}                                                        \tag{4}
~~~

For the last comparison use $\ln(N/d)=2L+\ln L-2\ln Z$ and $\ln Z\le L/3+O(1)$. In particular floors are harmless in estimates, since $n\ge1$. We take them exactly when updating (3).

## The comparison at any state

Assume (3) stays bounded, as verified below. Then $d_G=o(v)$, $d_F=o(v)$. For any monic integral $A$ with unit constant term, $A(\beta)=0$, $d_A=o(v)$ and $t_u(A)\ll S$, we have

~~~math
 \min\{U,U^2 n/d_A\}\ll \sqrt{S/n}+S/(nL),\qquad
                         b\gg1 .                                      \tag{5}
~~~

To check this put $J=\gcd(G,A)$. By the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) we have $t_u(J)\ll Y$. Also $n\le d_J\le d_G$ and $WH_J\ll Y$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) now gives

~~~math
      t_{\lfloor W\rfloor}(J)\ll t_u(J)+d_J+WH_J\ll Y .
~~~

Indeed $\ln(u/d_J)\gg L$ and $\ln(W/d_J)\ll L$ by (4), and $d_J\ll g\ll Y$. Apply the [two-width inequalities (1) and (2)](../2026-12-24/a-two-width-bound-from-all-the-nontorsion-roots.md#the-inequality) to $J\mid A$ with degree decreased to $n$. The quadratic multiplicity sum of $A$ is $O(S)$ by (3) of that reference. This gives the first part of (5). For the second, $\ln(u/(CS))\to\infty$ and $U$ is exponentially large in $L$. Each entry of the minimum in the second inequality gives at least $S\gg nU\sqrt L$. We may always apply this to $A=F$.

In particular **no** such $A$ can satisfy $d_A\ll f$. Otherwise both entries on the left of (5) are at least $Z^{1-o(1)}$, whereas $\sqrt{S/n}\le Z^{1/2+o(1)}$. The ratios of $S/(nL)$ to those entries are $S/(nUL)=o(1)$ and $O(\Delta)=o(1)$.

## Detecting the next step

For a polynomial $P$ form $P_1,P_2$ by placing at each $y$ the larger and the smaller of the multiplicities at its two square roots. The layers are monic integral by conjugacy and integrality. Degrees, and separately nontorsion degrees, add to those of $P$. Also $H_{P_1}+H_{P_2}=2H_P$. We use [interleaving (7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
              t_h(P_1)+t_h(P_2)\le t_{2h}(P)\qquad(h>d_P).             \tag{6}
~~~

Write $P^\sigma(T)=\sigma^{d_P}P(\sigma T)$ for $\sigma=\pm1$. This sign change preserves all costs. Form

~~~math
  D=F_2(T^2)=\gcd(F,F^-),\quad
  I=\gcd(F,\mathop{\mathrm{lcm}}(F_1,F_1^-,D)),\quad A=F/I .
~~~

Each polynomial here, as well as $F/D$, has cost $O(S)$ at $u$. Indeed (6) bounds the costs of $F_i$ at $\lfloor u/2\rfloor$, then subadditivity in the number of shifts bounds them at $u$. The gcd and lcm inequality bounds $D,I$, since all intermediate degrees are $O(d_F)=o(v)$. For the two quotients use the [quotient estimate](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#bounding-the-quotient) at $u-d_F$ shifts, followed by subadditivity. Its degree error is $O(d_F)=O(S)$.

Every root of unity in $F$ is covered in $I$ with full multiplicity. For odd order, take a square root of that same order in $F$. For order twice an odd number, the negative of the root has a square root of the original order in $F$. In both cases use conjugacy of primitive roots of the same order. For order divisible by four both signs have that order, so $D$ covers the root. Thus $d_A\le f_F\ll f$, and (5) rules out $A(\beta)=0$. It follows that $I(\beta)=0$. This leaves the following moves.

## The three moves

**Both signs at the marked root.** If $D(\beta)=0$, both layers of $F$ vanish at $\beta^2$. Put $e=[\mathbb Q(\beta):\mathbb Q(\beta^2)]$, either $1$ or $2$. The first $e$ layers of $G$ also vanish at $\beta^2$, by conjugacy over $\mathbb Q(\beta^2)$. Change the mark to $\beta^2$ and update

~~~math
 (v,S,f)\mapsto(v,S,f)/2,\qquad
 W\mapsto W/2,\qquad (n,Y,g)\mapsto(n,Y,g)/e .
~~~

Choose for $F$ the layer minimizing the new $\Psi$, and for $G$ the one among the first $e$ layers minimizing the new $\Phi$. Both sums are nonincreasing by averaging, using (6) with $h=\lfloor v/2\rfloor$, the degree identities and the sum of the two measures in logarithms. The new $U$ is $U\sqrt{e/2}$. Both $b,\Delta$ are multiplied by $e/2$. The case $e=2$ is neutral.

**Two square roots above a sign.** Otherwise $F_1(\sigma\beta)=0$ for some sign $\sigma$. If $F_2(\sigma\beta)=0$ as well, replace the mark by $\sigma\beta$, take $G^\sigma$ and keep $W,n,Y,g$. Halve $v,S,f$ and choose the layer of $F$ minimizing the new $\Psi$. Again both sums are nonincreasing, using monotonicity in the number of shifts for $G$. Both $b,\Delta$ are divided by four.

**One square root above a sign.** In the remaining case there is a unique root $\gamma$ of $F$ with $\gamma^2=\sigma\beta$. It has degree $n$, since a nontrivial conjugate over $\mathbb Q(\beta)$ would give the other square root in $F$. Change the mark to $\gamma$. Keep the entire short side $F,v,S,f$. Set

~~~math
   J_0=F/D,\qquad R=G^\sigma(T^2),\qquad
   K=\gcd(J_0,R),\qquad B=\mathop{\mathrm{lcm}}(J_0,R).
~~~

Take $K$ for the new long polynomial. It contains $\gamma$. Above each $y$, $J_0$ occupies at most one of the two positions, so $B_2=G^\sigma$, $d_K\le d_G$ and $2H_K\le H_G$. The last inequality uses $\ln^+|\sqrt y|=(\ln^+|y|)/2$ and the multiplicity bound from $R$.

Put $V=2\lceil u/2\rceil$. We have $V/2>d_B$ by (4) and boundedness of (3). The exact identity $t_V(R)=2t_{V/2}(G)$ follows by separating the even and odd shifts. By the gcd and lcm inequality and (6),

~~~math
 \begin{aligned}
      t_u(K)&\le t_V(K)\le t_V(J_0)+2t_{V/2}(G)-t_V(B)
            \\ &\le O(S)+t_{V/2}(G)\le O(S)+t_u(G).
 \end{aligned}                                                         \tag{7}
~~~

Here one extra shift of $J_0$ costs at most $t_u(J_0)$ by subadditivity. Double $W$ and multiply $Y,g$ by $6/5$. The new $\Phi$ is at most $(5/6)(\Phi+O(S/Y))$, while $\Psi$ is unchanged. Thus $U$ increases by $5\sqrt2/6$, and $b,\Delta$ are multiplied by $18/25$.

## Termination

In each move $S/Y$ and $S/(nUL)$ do not increase. The bounds on (3) follow by induction. Fix a bound on $\Psi$ from the initial state, then one on $\Phi$ larger than its initial bound and at least one. In (7) the constant on $S$ depends only on the bound for $\Psi$, and $S/Y=o(1)$ uniformly. Thus the factor $5/6$ absorbs that error. The width conditions used to prove (7) and the other moves follow from (4) with these fixed bounds.

Neutral moves in succession must terminate since each halves the positive integer $n$. Hence we can make $k$ strict moves unless (5) already gives a contradiction. After those moves $b\le(18/25)^k o(L)=o(1)$, contradicting (5) for $F$. This proves (1).
