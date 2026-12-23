# The relative drops carried by two ordinary readings

The [change of minimizer argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#a-test-using-only-ordinary-subset-sums) gave arbitrarily large widths with joint log count approaching the sum of the two least log counts. Here we cover **every significant relative drop** along a prescribed sequence. We also bound the deficit by a positive power of the rate, simultaneously after either sign change.

## Counts in prime cycles

At each width $m\ge2$ take the $m^3$-bit primes $p$ and the multipliers of order at least $m^3$ in $`\mathbb F_p^\times`$. Put

~~~math
 \begin{aligned}
 R_x(b)&=\sum_{i=0}^{m-1}b_i x^i,\qquad
 A_m(x)=\{R_x(b):b\in\{0,1\}^m\},
 \\ Y_m(x,y)&=\#\{(R_x(b),R_y(b)):b\in\{0,1\}^m\},
 \\ D_m&=\min_{p,x}|A_m(x)|,\qquad r(m)=m^{-1}\ln D_m .
 \end{aligned}
~~~

Use the same word for both readings at a single prime. Call a pair admissible when

~~~math
 \min(|A_m(x)|,|A_m(y)|)=D_m,\qquad
 \max(|A_m(x)|,|A_m(y)|)^2\le 2D_m^2,\qquad
 x^a\ne y^b\quad(1\le |a|,|b|\le m^{24}).
~~~

The two original multipliers must meet the order requirement. Measuring the following deficit uses also their negatives, with no further order test. The marginal counts are preserved by complementing the odd bits. Put

~~~math
   e_m(x,y)=\max_{\epsilon,\nu=\pm1}
       \frac{\ln(|A_m(x)|\,|A_m(y)|/Y_m(\epsilon x,\nu y))}
            {\ln D_m}.
~~~

Set $`N_j=2^{j^2}`$, $`s_j=r(N_j)`$ and use $j\ge2$. Define

~~~math
   a_j=(1-s_{j+1}/s_j)_+,\qquad
   b_j=\min\big(\{1\}\cup
       \{e_m(x,y):N_{j-1}\le m\le N_{j+1},\ (x,y)\text{ admissible}\}\big).
~~~

Ignore any initial empty prime tests. Each coefficient uses only finite counts.

**Theorem.** If uniform exponential growth for ordinary binary sums at the full bit length fails, $`s_j\to0`$. For some absolute $\gamma>0$, at every sufficiently large $j$ with $`a_j\ge j^{-2}`$ there is an admissible pair in the indicated interval with

~~~math
      \boxed{\displaystyle
          e_m(x,y)\ll r(m)^\gamma\ll s_{j-1}^\gamma .}                \tag{1}
~~~

Thus on the contributing intervals the pair can be required to have a very small deficit even for the **worst** sign choice. The unilateral change of sign prevents explaining this by taking a single partition of the words and complementing the odd bits.

**Abel consequence.** For every fixed $q>0$, unconditionally,

~~~math
           \boxed{\displaystyle
             \sum_{j\ge2}a_j b_j^q<\infty .}                          \tag{2}
~~~

If growth fails, then for every fixed $\epsilon>0$,

~~~math
 \sum_{j\ge2}a_j=\infty,\qquad
 \sum_{\substack{j:\ a_j\ge j^{-2}\\ b_j\le\epsilon}}a_j z^j
       =\sum_{j\ge2}a_j z^j+O_\epsilon(1)\qquad (0\lt z<1).              \tag{3}
~~~

There is a single remaining uniformity question. Growth is equivalent to

~~~math
     \boxed{\displaystyle
       \liminf_{q\downarrow0}\ \sup_{0\lt z<1}
                    \sum_{j\ge2}a_j b_j^q z^j <\infty .}             \tag{4}
~~~

We prove strict positivity of $`b_j`$ for large $j$ below. The estimates for fixed positive $q$ do not prove (4). Another sufficient result would be a lower bound for $`e_m`$ that decays more slowly than every power of $r(m)$, for example $1/\ln^2(1/r(m))$, at small rates for all sufficiently large admissible pairs. We have no such lower bound.

## Finding a short interval with little decrease

Use $`S_P(m)`$ for the log count modulo a monic unit polynomial $P$, $`H_P=\ln M(P)`$ and $`d_P=\deg P`$. The [finite transfer](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) identifies $m r(m)$ for large $m$ with the minimum of $`S_P(m)`$ over irreducibles of nontorsion units. This identification also holds without assuming failure. A fixed golden ratio trial has log rate tending to at most $`\ln((1+\sqrt5)/2)<\ln2`$ by norm packing. Thus each minimizer has a collision, degree below $m$ and log measure at most $(\ln m)/2$ by the ternary word difference. The [degree-one prime argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings) for one root still applies, with log discriminant $O(m\ln m)$ and nonzero ternary evaluations of log absolute norm $O(m\ln m)$. The converse lift is unchanged.

Consequently $r(2m)\le r(m)$ for large $m$ by concatenation. Under failure $r(m)\to0$ and $r(m)\gg(\ln\ln m/\ln m)^3$ by [the same comparison (3)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). In particular throughout $`N_{j-1}\le m\le N_{j+1}`$ we have $r(m)\gg j^{-6}$. Conversely uniform growth implies a positive lower limit by the [unit criterion](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) and the lower bound $`S_P(m)\ge mH_P`$ at small rates.

Assume failure and fix a large $j$ with $`a_j\ge j^{-2}`$. Put $`h=\lceil 48\log_2 j\rceil`$. Between $`N_{j-1}`$ and $`N_j`$ we can fit $\gg j/\ln j$ successive intervals $[n,2^h n]$ with dyadic endpoints. The sum of their log rate decreases is $O(\ln j)$, by the lower bound and monotonicity on powers of two. Thus some $n$ with $`v=2^h n\le N_j`$ has

~~~math
            0\le \ln(r(n)/r(v))\ll\rho,\qquad \rho=(\ln j)^2/j .      \tag{5}
~~~

This selection uses the **preceding** interval, so the drop at $j$ can have any size.

For every nontorsion unit of degree $d\le n j^{24}$ its log measure is at least

~~~math
            r(v)-O(j^{-22})\ge s_j-O(j^{-22}).                      \tag{6}
~~~

Indeed the norm packing bound on its log count at $v$ has error $O(d\ln(2v))$ before division by $v$, with $\ln v=O(j^2)$.

## An exchange before the end of the drop

Take an irreducible minimizer $P$ at $n$. Its degree is less than $n$, and $`H=H_P`$ satisfies

~~~math
              (1-O(\rho))r(n)\le H\le r(n).
~~~

Here the upper bound is the [native estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), and the lower one follows from (5)–(6). The gcd at threshold $\ln\sqrt2$ there has measure in logarithms at most $r(n)$, so its only nontorsion factor is $P$, once, by (6) and $r(v)\sim r(n)$.

Call two irreducibles members of one line when some nonzero powers of suitable roots coincide up to torsion. By [the reduced class product argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line), every member of this line has log measure an integer multiple of $H$. Indeed the only possible obstruction would give a unit of degree at most $`d_P`$ and positive log measure at most $H/2$, excluded by (6).

Since $`s_{j+1}\le(1-j^{-2})s_j<H`$ by (6), the line cannot still minimize at $`N_{j+1}`$. At the first width from $n$ through $`N_{j+1}`$ with a minimizer on a different line, choose two competing irreducibles $U,V$ by the [one-position comparison](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line). Here $U$ belongs to the initial line. At an initial tie use $U=P$. Otherwise the losses from using the new winner one site earlier and the old winner one site later sum to at most $\ln2$. Taking the smaller of these losses gives a width $`n\le m\le N_{j+1}`$ with

~~~math
    S=m r(m)=\min(S_U(m),S_V(m)),\qquad
                        \max(S_U(m),S_V(m))\le S+\tfrac12\ln2.        \tag{7}
~~~

Write $`E_F(m)=f_F(m)-mH_F`$ for the log volume of the first $m$ coefficient shifts less its linear term. We claim

~~~math
  H_U=H,\qquad S=mH+O(\rho S),\qquad d_U+E_U(m)\ll\rho S .             \tag{8}
~~~

Indeed $`S_P(n)-nH\ll\rho nH`$. The [comparison at every later width (1)–(2)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants), using the gcd at $n$ with the same log measure $H$, gives

~~~math
             S_P(m)\le mH+O(\rho nH(1+\ln(m/n)))\le mH+O(\rho mH).
~~~

Since $`mH_U\le S_U(m)\le S_P(m)+O(1)`$, the integer multiple must be one. This proves the first two assertions of (8) as $1=o(\rho S)$. For $m\le n j^{24}$, apply the same comparison at $U$. Its fitted gcd has degree plus shift excess $O(\rho S)$ and log measure $H+O(\rho H)$. Thus its quotient by $U$ is cyclotomic by (6). The [cyclotomic removal bound (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) gives the last part of (8).

For $m>n j^{24}$ the [degree bound on the initial line (4)](one-residue-class-after-disclosing-the-other-reading.md#no-full-substitution-near-the-minimum) applies to $U$ by (7), giving $`d_U\ll n\ln^3(3n)\ll n j^6`$. The [Vandermonde estimate (4)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) gives $`E_U(m)\ll d_U\ln(2m)\ll n j^8`$. This suffices since $S\gg m j^{-6}$. Thus no restriction on the distance from the chosen flat interval to the exchange is necessary.

## The cost of the joint reading

Write $s=r(m)$. For a sign change on the first multiplier replace $U(T)$ by $`(-1)^{d_U}U(-T)`$, and likewise for the second. We keep the letters $U,V$. Their counts and measures are unchanged, and the orthogonal sign changes on coefficient space preserve $`E_U`$. They are still coprime by the different lines. Let $`J=S_{UV}(m)`$. This is exactly the joint log count. We have $S\le J\le2S+O(1)$.

Apply the [growing penalty bound (3)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-polynomial-multiple-at-the-full-width) at $UV$. It gives a monic unit multiple $F=UR$ of degree at most $m$, where $V\mid R$, with

~~~math
                     f_F(m)\le J+O(s^{1/20}S).                       \tag{9}
~~~

Here the excess in that bound is at most $J$. We compare $`f_F(m)`$ with the cost for $R$. Let $`\mathcal L_B`$ denote the [capped variational cost](removing-one-factor-from-a-joint-binary-reading.md#the-shift-determinant-with-coefficient-one) at width $m$. The inequalities there give

~~~math
 E_B(m)\le\mathcal L_B\le E_B(m)+d_B/2,\qquad
 \mathcal L_F\ge\mathcal L_R-
       2\sqrt{\mathcal L_R\mathcal L_U}-3\mathcal L_U .
~~~

In fact $`d_F\ll S/\ln(1/s)`$ by the penalty in (3). Now $`\mathcal L_F=O(S)`$ by (9) and $`\mathcal L_U=O(\rho S)`$ by (8), so $`\mathcal L_R=O(S)`$. The error $`d_F/2`$ in passing back to $`E_F`$ can be paid **directly** by the degree penalty in (3). Therefore

~~~math
          J\ge m H_U+f_R(m)-O((\sqrt\rho+s^{1/20})S).
~~~

Since $V\mid R$, the second polynomial has a nontorsion root. Hence $`f_R(m)\ge m t(m)`$ for the global shift minimum. The [comparison of the minima (4)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#comparing-two-global-minima) gives $m t(m)\ge S-O(s^\delta S)$ for some absolute $\delta>0$. This is where minimality among **all** single readings enters. It needs no assumption that the log measure of the incoming unit is close to $s$.

By $s\gg j^{-6}$ we have $\sqrt\rho\ll s^{1/20}$. Taking $\gamma=\min(\delta,1/20)$ yields

~~~math
                 J\ge 2S-O(s^\gamma S)
~~~

for each pair of signs. The [simultaneous reduction at one prime](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings) transfers the two partitions and the short power exclusions. The signed versions transfer by complementing odd bits. This works at each of at least $2^{m^3-O(m^2\ln m)}$ primes. Equations (5), (7) and (8) give $`s\ll r(n)\le s_{j-1}`$. This proves (1).

## Summation and the endpoint

For large widths $`e_m(x,y)>0`$ at every admissible pair. Indeed lift the partition of an exact minimizing multiplier to an algebraic unit. There is a real linear functional on its real coefficient space nonzero on each of the $m$ power vectors, by avoiding finitely many hyperplanes. Its maximum over binary sums comes from exactly one word. Thus one row or column of the joint table has just one occupied entry, while the other marginal has at least two values. The joint count is strictly below the product even before the sign changes. Since all searches are finite, $`b_j>0`$ eventually.

If the rates have a positive limit, the sum of the relative drops converges by telescoping the log ratios. Otherwise they tend to zero, and $`\sum_j a_j`$ diverges by the product of the ratios. In the latter case the terms $`a_j<j^{-2}`$ have bounded total mass. On the others (1) gives, for $`0<q\le1`$ and $\alpha=\gamma q$,

~~~math
       a_j b_j^q\ll a_j s_{j-1}^{\alpha}
         \le (s_{j-1}-s_{j+1})s_{j-1}^{\alpha-1}
         \le \int_{s_{j+1}}^{s_{j-1}} t^{\alpha-1}\,dt .
~~~

Each interval is counted at most twice up to endpoints. This proves (2), in fact with a bound $O(1+1/q)$ as $q\downarrow0$. Larger exponents follow from $`b_j\le1`$. The removed terms with $`b_j>\epsilon`$ in (3) have total weight at most $`\epsilon^{-1}\sum a_j b_j`$. Finally monotone convergence, first as $z\uparrow1$ and then as $q\downarrow0$, gives $`\sum a_j`$ up to finitely many terms. This proves (4).

In particular, for complex $q$ the series $`\sum a_j b_j^q`$ with the initial zero bases omitted is holomorphic on $`\mathop{\mathrm{Re}} q>0`$ by local normal convergence. A removable singularity or even boundedness along a sequence of positive real $q$ tending to zero would settle the question. The available $O(1+1/q)$ bound allows divergence there.

## What a pole would force

Discard finitely many initial terms so $`b_j>0`$ and the rates on the chosen sequence are nonincreasing. Set

~~~math
   L_j=\ln(1/s_j),\qquad \tau_j=\ln(1/b_j),\qquad
   U(T)=\sum_{\tau_j\le T}a_j,\qquad F(q)=\sum_j a_j e^{-q\tau_j}.
~~~

The cutoff $U(T)$ retains the intervals where **every** admissible pair has normalized shortfall at least $e^{-T}$, including empty searches. Directly from (2), $U(T)\le e F(1/T)\ll 1+T$ for $T\ge1$. Uniform growth is equivalent to $U(T)=O(1)$.

For every $c\ge0$ one has the two implications

~~~math
      \boxed{\displaystyle
      \lim_{q\downarrow0}qF(q)=c
          \quad\Longleftrightarrow\quad
      \lim_{T\to\infty}\frac{U(T)}{T}=c.}                             \tag{10}
~~~

The Abelian implication from right to left follows by integrating $e^{-v}qU(v/q)$ over $v\ge0$ and using the linear bound. For the Tauberian implication, place mass $`a_j e^{-\tau_j/T}/T`$ at $`e^{-\tau_j/T}`$ in $[0,1]$. The $`k`$th moment for integer $k\ge0$ is $F((k+1)/T)/T$, which tends to $c/(k+1)$. Polynomial approximation on the compact interval and bounded total mass therefore give convergence on continuous functions to integration against $`c\,dx`$. Sandwich $`x^{-1}\mathbf1_{[e^{-1},1]}(x)`$ between continuous functions with integrals arbitrarily close, assigning value zero at zero. Its integral against the discrete measure is $U(T)/T$ and its limiting integral is $c$.

Consequently if $F$ extends meromorphically across zero and growth fails, zero must be a **simple pole of positive residue** $c$. The upper bound excludes any higher pole, and (4) excludes removability. In that case for every fixed $`0<\alpha<\beta`$,

~~~math
       \sum_{e^{-\beta T}\le b_j\lt e^{-\alpha T}}a_j
                         \sim c(\beta-\alpha)T .
~~~

This conclusion also rules out concentration of the whole log rate change in a few very large jumps. Indeed for $i\ge j+1$ with $`a_i\ge i^{-2}`$ we have $`\tau_i\ge\gamma L_j-O(1)`$ by (1). Taking $`T=\gamma L_j/2`$ at large $j$, we obtain

~~~math
       \sum_{i\le j}a_i\ \ge\ U(T)-O(1/j)
              \ \ge\ (c\gamma/2-o(1))L_j .
~~~

Thus a sequence with $`\liminf_j (\sum_{i\le j}a_i)/L_j=0`$ in the failure regime precludes even meromorphic continuation at zero. Neither continuation nor the existence of such a sequence is assumed in (1)–(4). In particular, knowing $qF(q)\to0$ alone would give $U(T)=o(T)$ and still allow unbounded $U(T)$.
