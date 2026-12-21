# The squared multiplicities at a minimum shift volume

## A bound for every factor at once

Use the [fitting minimum and parameters](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum). Thus $T_P(v)$ is the volume of the first $v$ coefficient shifts of $P$, $H_P=\ln M(P)$, $E_P(v)=\ln T_P(v)-vH_P$ and $E_P=E_P(n)$. The candidates are monic integer polynomials of degree $d_P<n$ with unit constant term and a nontorsion root. At a candidate $G$ put

~~~math
 \begin{aligned}
 D&=d_G,\qquad h=H_G,\qquad t=\frac{\ln T_G(n-D)}{n-D},
 &t_n&=\min_G t,\qquad \Delta=n(t-t_n),
 \\ Y&=n(t-h),\qquad \Lambda=\ln(n/D),
 &\sigma&=h+(t-h)/\Lambda,\qquad L=\ln(1/\sigma).
 \end{aligned}
~~~

Write $S$ for the noncyclotomic part of $G$, keeping all repetitions. For any monic polynomial put

~~~math
                  R(P)=\sum_z \mathop{\mathrm{ord}}_z(P)^2 ,
~~~

with the sum over distinct complex roots. Thus an irreducible factor of degree $d$ appearing $u$ times contributes $du^2$.

**Theorem.** For sufficiently small $t$,

~~~math
              \boxed{\displaystyle R(G)L\ll\Delta+\sigma^{1/3}Y.}   \tag{1}
~~~

If $t\to0$ and $\Delta=o(Y)$ then $E_S=(1+o(1))Y$. In particular the exponents of the irreducible factors of $S$ have gcd one eventually. In the exact case we will also show

~~~math
     E_S=Y+O(\sigma^\kappa Y)                                        \tag{2}
~~~

for some absolute $\kappa>0$. This compares the excess before and after deleting *all* cyclotomic factors.

Suppose $t_n\to0$. Outside a single set of indices $\mathcal X$ with

~~~math
                   \sum_{n\in\mathcal X}\frac{1}{n\ln n}<\infty ,
~~~

**every** exact minimizer has just one noncyclotomic irreducible factor with multiplicity one. A weighted version below counts the exceptional factors with their squared exponents. This does not exclude cyclotomic factors or settle the positive lower bound for $t_n$.

## The cuts with squared multiplicities

We give the changes to the [cube root proof](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#parameters-for-the-proof). For every divisor $P$ of $G$,

~~~math
                         R(P)L\ll E_P .                               \tag{3}
~~~

Indeed take $v=d_P\lfloor\sigma^{-1/6}\rfloor$ for $P\ne1$. The [quadratic multiplicity estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at total width $d_P+v$ gives $\ln T_P(v)\gg R(P)L$. These shifts fit within $n$ and $v H_P=o(d_P)$. Thus (3) follows by monotonicity of the excess. In particular $R(G)L\ll Y$, so for (1) it suffices by contradiction to work on sequences with $\Delta=o(Y)$.

Take the primes of [that proof, (4)–(5)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#parameters-for-the-proof), so with $z=DL/Y$,

~~~math
  Q=cL\min\{(z\sigma)^{-1/2},\sigma^{-2/3}\},\qquad
  Q\le q\le4Q,\qquad m=\#\{q\}\asymp Q/L,\qquad
  \Gamma=\Delta+D+Y/\sqrt Q .
~~~

Here $c$ is a sufficiently small absolute constant. We use $mQD\sigma\ll Y$ and $\ln Q\asymp L$. In particular by the degree bound $z\ll\Delta/Y+\sigma^{1/3}$,

~~~math
          \Gamma+Y/\sqrt m\ll\Delta+\sigma^{1/3}Y .                   \tag{4}
~~~

Indeed $1/\sqrt m\ll (z\sigma)^{1/4}+\sigma^{1/3}\ll z+\sigma^{1/3}$.

If for some such prime the maximum number $r$ of distinct nontorsion roots in one fiber of powering is at least two, use the [rotation estimate (7)–(9)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#the-rotation-estimate-with-a-separate-width-for-each-layer). It excludes $r=q$. For $2\le r<q$ the argument there gives

~~~math
             nh+\sum_{i\ne r}R(G_i)L\ll \Gamma ,                     \tag{5}
~~~

where $G_i$ are the powered layers in decreasing order of multiplicity. To see the strengthening, retain the $nh/2$ in the lower bound for $E_B$ there. Replace each disjoint block lower bound on $E_{G_i}$ by the quadratic estimate used in (3). The shifts $d_i\lfloor\sigma^{-1/6}\rfloor$ are available on each retained layer, including the first, and $H_{G_i}\le qh\ll L\sigma^{1/3}$ makes their linear term $o(d_i)$. As in the rotation estimate the first layer absorbs its own error of relative order $1/\Lambda$ before applying this lower bound. The layers preserve the multiset of positive multiplicities, and $R(G_1)\ge R(G_r)$. Thus (5) gives (1) via (4).

Suppose instead every prime acts injectively on the distinct nontorsion roots. We use the [cuts (10)–(11)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#extracting-the-nontorsion-part) and the [middle rank construction](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#the-remaining-degree-and-the-choice-of-scale). Precisely, there are $M\ge3m/4$ retained primes on which the powered copies of $S$ have overlap at most an absolute constant $j$, counting the primes at each root. At the first cut the retained divisor $F_q$ contains $S$, with

~~~math
            E_{F_q}\le Y+O(\Gamma),\qquad E_{G/F_q}\ll\Gamma .
~~~

For the second estimate retain the removed term on the left of (10) there and use $E_{F_q}\ge Y-Dt-\Delta$. Hence $R(G/F_q)L\ll\Gamma$. Sort the retained $F_q$ in descending order of multiplicity at each root to form $T_1,\ldots,T_M$. At each root this just permutes the multiplicities of the quotients $G/F_q$. Consequently

~~~math
               \sum_i R(G/T_i)L\ll M\Gamma .
~~~

The summands are nondecreasing, so each middle third rank has $R(G/T_i)L\ll\Gamma$. Take the rank $T_i=SA$ from the middle rank construction, and $C_q=\gcd(SA,F_q)=SA'_q$. Since the multiplicity in $G/C_q$ is the maximum of the two removed multiplicities,

~~~math
          R(G/C_q)L\ll\Gamma,\qquad E_{C_q}\le Y+O(\Gamma),
                  \qquad E_A\ll Y .
~~~

In the last application of (10) there the retained term is $Z=M E_S$. Keeping both terms on its left and using $E_S\ge Y-Dt-\Delta$ gives

~~~math
        |E_S-Y|+\frac1M\sum_q E_{A'_q}\ll\Gamma+Y/\sqrt m .           \tag{6}
~~~

Indeed the square root error after $Z=O(MY)$ is $`O(\sqrt{jM}\,Y)`$ and the common polynomial $A$ is cyclotomic. By (3), choose a prime with $R(A'_q)L\ll\Gamma+Y/\sqrt m$. Using $G=(G/C_q)A'_q S$, it remains to bound $R(S)$.

## Charging the increase in a sum of squares

Put $N=\lceil Y/\sigma\rceil$, $W=\lfloor N/(4Q)\rfloor$ and $R=R(S)$. We have $\ln T_S(N)\ll Y$ by (6), $Nh\le Y+h$ and the width comparison from $n$ to $N$ if $N>n$, since $S\mid G$ and $N\le n/\sigma^2$. Take $b\asymp m$ retained primes with

~~~math
                     (b+\lceil\sqrt b\rceil)d_S\le W .
~~~

A sufficiently small absolute fraction works by $mQD\sigma\ll Y$. Let $B_q$ be the polynomial on the $`q`$th powers of all roots of $S$ retaining multiplicities. Powering is injective at each prime, so $R(B_q)=R$ and the restriction argument in [successive resultants (3)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
                  V(B_q)\le\ln T_S(N),\qquad
                  V(P)=\ln T_P(W-d_P).
~~~

Set $a=\lfloor\sqrt{b/(4j)}\rfloor$. Start with $C=S^a$. At each prime put $J=\gcd(C,B_q)$, replace $C$ by $`C'=\mathop{\mathrm{lcm}}(C,B_q)`$ and charge

~~~math
          \ln|\mathop{\mathrm{Res}}(C/J,B_q/J)|
                      \le V(C)+V(B_q)-V(C').
~~~

All degrees fit. This is the [shift lattice index inequality (5)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#charging-the-degree-at-each-step). By the [finite Toeplitz inequality (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial), $V(S^a)\le a^2(\ln T_S(N)+d_S/2)$. Thus all charges sum to $O(bY)$.

For the reverse estimate write $S=\prod_P P^{u_P}$ over its distinct irreducible factors. The powered polynomial $P_q$ of each $P$ is irreducible of degree $d_P$ by injectivity, and the $P_q$ are pairwise distinct for this prime. Also $P_q\ne P$ since $H_{P_q}=qH_P>H_P$. Frobenius gives $P_q\equiv P\bmod q$, so $q^{d_P}$ divides $`\mathop{\mathrm{Res}}(P,P_q)`$ by evaluating at a root of $P$ and taking the norm. Put

~~~math
        g_P=\mathop{\mathrm{ord}}_{P_q}(B_q/J),\qquad
        j_P=\mathop{\mathrm{ord}}_{P}(J).
~~~

The multiplicity of $P$ in $C/J$ is at least $(a u_P-j_P)_+$. The ordered pairs $(P,P_q)$ are distinct, so multiplicativity and integrality give

~~~math
 \begin{aligned}
  \frac{\ln|\mathop{\mathrm{Res}}(C/J,B_q/J)|}{\ln Q}
      &\ge \sum_P d_P(a u_P-j_P)g_P
      \\ &\ge \frac a2\big(R(C')-R(C)\big)-R .
 \end{aligned}
~~~

Indeed $\sum_P d_P j_Pg_P\le R$ by Cauchy since $R(J)\le R$ and $g_P\le u_P$. When $g_P>0$, the multiplicity at $P_q$ increases from $u_P-g_P$ to $u_P$, whose squared increase is at most $2u_Pg_P$.

The final polynomial has squared multiplicity sum at least $bR/j$, because at each root the maximum square is at least the sum of the contributing squares divided by $j$. Initially the sum was $a^2R\le bR/(4j)$. Summing the last inequality gives

~~~math
                  b^{3/2} R\ln Q\ll bY
~~~

for sufficiently large $b$ since $j$ is absolutely bounded. Thus $R(S)L\ll Y/\sqrt m$, completing (1).

## Removing the cyclotomic part even when a power has collisions

If the original range is injective, (6) and (4) suffice. Otherwise (5) gives $nh=o(Y)$, and in the exact case $nh\ll\sigma^{1/3}Y$. For a sufficiently small absolute $\delta\in(0,1/6)$ use the shorter prime range

~~~math
               Q'=\min\{\sigma^{-\delta},\sqrt{Y/(nh)}\},
                      \qquad Q'\le q\le4Q' .
~~~

Here $Q'\to\infty$ and $nqh=o(Y)$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
        E_G(2qn)\le E_G+
             O\left(D+\frac{1+\ln(2q)}{\Lambda}(E_G+D)\right)
                        \le \tfrac32Y
~~~

for small enough $\delta$, since $L\le(1+o(1))\Lambda$. If a prime has two distinct nontorsion roots over one output then the first two layers both have a nontorsion root. By testing each in the minimum, then using [interleaving (5)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials),

~~~math
    2nt-nqh-2Dt-2\Delta
           \le E_{G_1}+E_{G_2}\le E_G(2qn)+Dqh .
~~~

This is impossible since the left side is at least $(2-o(1))Y$. Thus all primes in the new range act injectively.

Repeat just the cuts through (6), now with $m'\asymp Q'/\ln Q'$ and $\Gamma'=\Delta+D+Y/\sqrt{Q'}$. To check the parameters, the estimates in [the cut inequality (10)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#different-errors-for-the-two-kinds-of-cut) use upper bounds for $Q,m,mQD\sigma$ and $mQD/(n\Lambda)$, all preserved on decreasing the range. Also $\sqrt\sigma\ll1/\sqrt{Q'}$, the layers $2,\ldots,q-1$ are identical and cyclotomic, and $m'\to\infty$ permits the same fixed rank cutoff. No lower bound on $\ln Q'/L$ is needed in these cuts. We obtain

~~~math
                |E_S-Y|\ll\Delta+D+Y/\sqrt{m'}=o(Y).
~~~

For exact minima $Q'=\sigma^{-\delta}$ eventually, proving (2) with $\kappa=\delta/3$.

If $S=P^a$ for an integer $a\ge2$ and monic integral $P$, then $E_S\ge a E_P$. Indeed with probability Haar measure on each circle, $T_P(n)^2$ is the expectation of $\prod_i |P(z_i)|^2$ under the probability density $\prod_{i<j}|z_i-z_j|^2/n!$ on $n$ circles. Expanding the two Vandermonde determinants and integrating gives the Gram determinant, including the normalization by taking $P=1$. Apply Jensen to the $`a`$th power and subtract the linear term. Since $P$ has a nontorsion root, $E_P\ge Y-Dt-\Delta$, contradicting $E_S=(1+o(1))Y$. This proves the gcd assertion.

## How often several noncyclotomic factors are possible

Suppose $t_n\to0$ and let $G$ be an exact minimizer at $n$. Set $U(G)=\sum_P u_P^2$ over the noncyclotomic factors as above. Choose

~~~math
          B_n=\max_{G}\big(U(G)\mathbf 1_{\{U(G)>1\}}\big)
~~~

over all exact minimizers at this width. For each fixed $0\le a<1/3$,

~~~math
            \boxed{\displaystyle
           \sum_{n\ge3}\frac{B_n|\ln t_n|}{n\ln n\,t_n^a}<\infty .}    \tag{7}
~~~

Indeed test each $P$ separately. The [embedding Vandermonde bound](entropy-above-the-limiting-rate-and-a-stationary-carry.md#a-comparison-at-two-finite-lengths) gives

~~~math
      (n-d_P)t_n\le \ln T_P(n-d_P)
                          \le nH_P+\tfrac12d_P\ln n .
~~~

The last inequality uses the absolute discriminant at least one and bounds each squared embedding row norm by $n\max(1,|z|)^{2n}$. Multiply by $u_P^2$ and sum. Since $\sum_Pu_P^2 H_P\le h\max_Pu_P$ and $h\le t_n$,

~~~math
          nt_n(U(G)-\max_P u_P)\ll R(G)\ln n .
~~~

For $U(G)>1$ the parenthesis is at least $U(G)/2$. Take a maximizing $G$ and put $l_n=\ln(1/t_n)$. By (1) and the [last shift estimates (3)–(5)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#the-cost-of-changing-the-minimizer),

~~~math
       \frac{B_n l_n}{n\ln n\,t_n^a}
             \ll t_n^{1/3-a}\frac{Y}{n^2t_n}
             \ll e^{-(1/3-a)l_n}(l_{n+1}-l_n).
~~~

This is summable by integral comparison since the increments are nonnegative and $O(1/n)$. This proves (7) and the claim with $`\mathcal X=\{n:B_n>0\}`$. The same argument on powers of two gives $\sum_j B_{2^j}|\ln t_{2^j}|/(j t_{2^j}^a)<\infty$. In fact the [dyadic trial](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#summing-over-widths) gives $Y/n\le3(t_n-t_{2n})$, and the resulting bound is a constant times $`\int_{t_{2n}}^{t_n}u^{1/3-a-1}\,du`$.

In particular on all widths outside $\mathcal X$ one can test a single irreducible polynomial $S$ and pay at most $O(\sigma^\kappa Y/n)$ above $t_n$. This follows from (2), $H_S=h$, $E_S(n-d_S)\le E_S$ and $D/n\ll\sigma^{1/3}t_n/L$. The exceptional set estimate is on the scale $1/(n\ln n)$. It gives no summable upper bound for the full loss $Y/(n^2t_n)$.

## A finite support bound with increasing digit ranges

Take any exact minimizer $G$. This time include its cyclotomic factors and write $G=\prod_P P^{v_P}$ and $u=\max_P v_P$. For $0\le i<u$ set

~~~math
                       J_i=\prod_P P^{\min(i,v_P)} .
~~~

Choose each word $A_i$ separately as an integer polynomial of degree below $n$, divisible by $J_i$, with all coefficients of magnitude at most $B^{i+1}$ for a real $B\ge2$. In particular $A_0$ is unrestricted apart from its digit range. The later words leave successively more Taylor coefficients unchanged at each root. Let $\mathcal A$ be the set of remainders modulo $G$ of $\sum_i A_i$. Then

~~~math
 \boxed{\displaystyle
   \ln|\mathcal A|
     \le(n-D)t_n+\frac{R(G)+D}{2}\ln B
                       +O\big(D\ln(en/D)+R(G)\big).}                \tag{8}
~~~

Consequently if $t_n\to0$ then

~~~math
       \ln|\mathcal A|\sim nt_n
               \quad\text{whenever}\quad
                      \ln B=o(t_n^{-1/3}\ln(1/t_n)).
~~~

In particular this holds for the ordinary digit sums with alphabet $`\{0,\ldots,\lfloor B\rfloor\}`$ at **each** nontorsion root of $G$.

For (8) project orthogonally off the span of the fitting shifts of $G$. As in the [projected cube bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), the projected integer lattice has covolume $\exp(-(n-D)t_n)$, and projection separates distinct remainders. A cell from the first $D$ projected coordinate vectors lies in the ball of radius $\sqrt D$ by contraction. In the quotient let $V_i$ be the projected subspace of real polynomials divisible by $J_i$ at width $n$. Then $V_u=0$ on defining $J_u=G$. The orthogonal difference $V_i\ominus V_{i+1}$ has dimension

~~~math
       d_i=\deg J_{i+1}-\deg J_i=\sum_{P:v_P>i}d_P,\quad
       \sum_i d_i=D,\qquad
       \sum_i(i+1)d_i=(R(G)+D)/2 .
~~~

The translated cells at all remainders in $\mathcal A$ have disjoint interiors. On the $`i`$th orthogonal difference they lie in a ball of radius at most $\sqrt D+\sqrt n\sum_{j\le i}B^{j+1}\le3\sqrt n B^{i+1}$, since later words project to zero there. Taking the product of ball volumes gives (8) since the unit ball in dimension $d$ has volume at most $(C/\sqrt d)^d$ and

~~~math
          \sum_i d_i\ln(D/d_i)
             \le (\ln2)\sum_i(i+1)d_i
~~~

by comparison of the probabilities $d_i/D$ with $2^{-i-1}$. Finally (1) bounds $R(G)$ by $O(nt_n^{4/3}/\ln(1/t_n))$, giving $D\ln(en/D)=O(nt_n^{4/3})$ by monotonicity. For the matching lower bound take ordinary binary sums at any nontorsion root. Their log support is at least $(1-o(1))nt_n$ by the [global binary comparison](the-global-binary-minima-agree-to-first-order.md#the-comparison) and [passage from the fitting minimum](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts).
