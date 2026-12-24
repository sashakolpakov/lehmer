# Separating the cyclotomic part with an individual correction at each prime

## Large digits at one multiplier

Take $p>2^{n-1}$ prime and $`x\in\mathbb F_p^\times`$ of order at least $n$. Write

~~~math
  A_v=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S=\ln|A_n|,\quad
  s=S/n,\quad L=\ln(1/s),\quad T=2S-\ln|A_{2n}|.
~~~

The set $`bA_v`$ adds $b$ copies, so its independent digits run from $0$ through $b$. Use sufficiently large $n$. We obtain the following estimate throughout the range

~~~math
        s\le c\frac{(\ln\ln\ln n)^6}{(\ln\ln n)^4}                    \tag{1}
~~~

for a sufficiently small absolute $c>0$. Simultaneously for every integer $b\ge1$ and $1\le v\le n$,

~~~math
 \boxed{\displaystyle
         \ln|bA_v|\le vs+O\left(T+
                  \frac{T s^{1/3}}{L}\ln(b+1)\right).}              \tag{2}
~~~

In particular, if $`bA_n`$ covers the prime cycle, then

~~~math
                 \ln b\gg\frac{L\ln p}{T s^{1/3}}
                          \ge\frac{L\ln p}{n s^{4/3}} .              \tag{3}
~~~

In (2) one can also replace $T$ by three times $`S-k^{-1}\ln|\sum_{i<n}\{0,x^{ki}\}|`$ at any integer $k\ge2$ by the [two-block comparison](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md).

The [earlier doubling estimate](../2026-12-23/a-logarithmic-factor-between-power-loss-and-doubling.md#the-finite-statement) controls even the ratio $`|kbA_n|/|bA_n|`$ in a smaller range of rates. Here the main point is the larger range in (1) together with control of the polynomial after deleting **all** roots of unity. There is still no absolute positive lower bound for $s$.

## A polynomial estimate

For a monic polynomial $U$ let $`d_U=\deg U`$, $`H_U=\ln M(U)`$ and let $`E_U(v)`$ be the log Euclidean volume of its first $v$ coefficient shifts less $`vH_U`$. At ambient width $W$ write $`t_W(U)=(W-d_U)H_U+E_U(W-d_U)`$. Constant unit polynomials have zero cost.

Take a monic integral polynomial $G=FC$ with constant term $\pm1$. All roots of $F$ are nontorsion and all roots of $C$ are roots of unity, retaining multiplicities. Write $`f=d_F`$, $`a=d_C`$ and let $r$ count the distinct positive absolute logarithmic Weil heights among the roots. Suppose $s\to0$, $L=\ln(1/s)$, $X\to\infty$ and integer $g\ge X/s$ satisfy

~~~math
         f+a\ll X/L,\qquad H_F\ll s,\qquad E_G(g)\ll X .
~~~

**Theorem.** For $`c_1>0`$ sufficiently small in terms of the implied constants,

~~~math
 \boxed{\displaystyle
     \ln(2+r)\le c_1 s^{-1/4}L^{3/2}
   \quad\Longrightarrow\quad E_F(g)+E_C(g)\ll X .}                 \tag{4}
~~~

We do not require a minimizing property of $G$. We may assume $a,f>0$. The [total nontorsion degree bound](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) at ambient width $f+a+\lfloor X/s\rfloor$ gives

~~~math
                         f\ll Xs^{1/3}/L .                            \tag{5}
~~~

Indeed the log volume there is $O(X)$ since excess is nondecreasing. In particular all the auxiliary widths below that are rounded to integers tend to infinity.

## The circle estimates

Use the [optimizer and increment formulas (5)–(9)](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap). On the unit circle in turns let $`V(t)=-\ln|2\sin\pi t|`$, $`\mathcal B(y,z)=\int(V*y)\,dz`$ and $`\|y\|^2=\mathcal B(y,y)`$. Let $`\mu_U`$ sum the Poisson measures of the roots of $U$ folded into the closed disk, using atoms on the boundary. At shift width $l$ let

~~~math
 \begin{aligned}
 \mathcal L_U(l)&=\max_{0\le z\le l+d_U,\ \int z=d_U}
        \left(\mathcal B(\mu_U,z)-\tfrac12\|z\|^2\right)
                        \in[E_U(l),E_U(l)+d_U/2],
 \\ \mathcal L_U(l)&=l\delta_U+\tfrac12\|\eta_U\|^2 ,
 \end{aligned}
~~~

where $`\eta_U`$ is the optimizer. All applications have width sufficiently large compared with degree. We will keep the logarithm in the [saturated interval bound (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals), also valid at boundary roots by the [limiting formulas](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials),

~~~math
               \delta_U\ll \mathcal L_U(l)/(l\ln(l/d_U)).           \tag{6}
~~~

Split an optimizer into increments by adding factors successively at fixed cap $`l+d_U`$. For a factor $M$ its increment $z$ has mass $`d_M`$, is nonnegative and has error $e\ge0$. The increments and their errors sum to the full optimizer and $`\delta_U`$ respectively. For any nonnegative bounded density $y$,

~~~math
      -e\int y\le\mathcal B(\mu_M-z,y)\le e\|y\|_\infty .             \tag{7}
~~~

The lower inequality holds against positive measures. For $P$ coprime to $M$, the folded resultant bound gives

~~~math
    \mathcal B(z,\mu_P)\le d_P(H_M+e)+d_M H_P
                                -\ln|\mathrm{Res}(M,P)| .            \tag{8}
~~~

Use $\langle\cdot\rangle$ for the mean over embeddings of a common number field. For monic factors with algebraic integer coefficients the last term in (8) has nonpositive mean. Each full optimizer can itself be used as one increment.

## Fitting the primes at a shorter width

Set

~~~math
 \begin{gathered}
 N=\lceil s^{-1/2}L\rceil,\quad Q=C_0 N\ln N,\quad
 v=\lfloor g/2\rfloor,\quad w=\lceil X\sqrt N/L^2\rceil,\quad
 b_0=\lceil X/L\rceil,
 \\ J=1+\frac{\ln(2+r)}L,\qquad \theta=J/\sqrt N,\qquad
              Z=\mathcal L_F(v),\quad Y=E_C(g).
 \end{gathered}                                                       \tag{9}
~~~

Here $\ln N\asymp L$ and $`\theta\le c_1+o(1)`$. We take $`c_1`$ small after the other constants. The disjoint unimodular bases from the powers give $Y\gg aL$ since $g/a\gg L/s$. Choose $N$ primes $q\in[Q,2Q]$ using a sufficiently large absolute $`C_0`$.

The [expansion of height sets (1)](../2026-12-23/expansion-of-height-sets-by-distinct-primes.md#expansion-of-height-sets-by-distinct-primes) gives at least a constant times $N/J$ distinct output heights per input on average for **every** subset of the heights in $F$. Indeed $\ln(2r)\ll\sqrt N\ln N$ so $\ln(2+N/\ln(2r))\gg L$. Apply Hall's theorem to $K\asymp N/J$ copies of each input, choosing a sufficiently small constant and rounding down. Assign $K$ primes to each height $h$ with all assigned products $qh$ distinct. For each $q$ let $`F_q`$ contain the factors at its assigned heights, retaining multiplicities. These polynomials are integral and $`\prod_q F_q=F^K`$.

Write $\nu$ for the optimizer of $F$ at $v$. Split $K\nu$, the optimizer of $F^K$ at cap $K(v+f)$ by rescaling the maximum, into increments $`\nu_q,e_q`$ for the $`F_q`$. Thus

~~~math
               \sum_q\nu_q=K\nu,\qquad
               \sum_q e_q\ll K Z/(g L).                             \tag{10}
~~~

For each prime sort the powered roots of $F$ and $`F_q`$ with the same rotations as in the [sorted construction (1)](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#one-polynomial-for-a-prime), through the largest $q$-adic valuation of a cyclotomic order in $C$. Denote the two outputs by $`R_q,U_q`$. We have $`U_q\mid R_q`$ by monotonicity in the input. All the $`U_q`$ are pairwise coprime by the height assignment, since absolute heights are multiplied by $q$. Consequently

~~~math
 \prod_q U_q\mid R=\mathop{\rm lcm}_q R_q,\quad
             d_R\le Nf,\qquad H_R\le 2NQH_F
~~~

at every embedding. In particular, by (5),

~~~math
      \frac{d_R}{w}\ll L\sqrt N s^{1/3},\qquad
      \frac{Qw}{X/s}\ll s N^{3/2}/L .
~~~

Both bounds decay at least as a positive power of $s$. Hence $w$ fits the full list with $`\ln(w/d_R)\gg L`$ when nonempty, and $2qw\le v$.

Let $\tau$ optimize $R$ at $w$ and split it into increments $`\tau_q,e'_q`$ for $`U_q`$, followed by the remaining factor. Also let $`\sigma_q`$ optimize the individual $`R_q`$ at $w$. The [lcm comparison](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations), sorting and (6) give

~~~math
 \begin{aligned}
   \langle\mathcal L_R(w)\rangle
      &\le\langle t_{2w}(R)\rangle+d_R/2
       \le\sum_q t_{2qw}(F)+d_R/2\ll N(X+Z),
   \\ \sum_q\langle e'_q\rangle
      &\le\langle\delta_R\rangle\ll N(X+Z)/(wL),
   \\ \langle\|\sigma_q\|^2\rangle
      &\ll X+Z,\qquad
     \langle\delta_{R_q}\rangle\ll (X+Z)/(wL).
 \end{aligned}                                                        \tag{11}
~~~

Indeed $`qwH_F\ll X`$ and $`E_F(2qw)\le Z`$. The last line treats just one prime.

## The transfer and its correction

Use the [cyclotomic completion and transfer (12)–(14)](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#one-cap-for-all-the-cyclotomic-orders) with the width of the completed list equal to $g$. Explicitly, with $`C=\prod_l\Phi_l^{c_l}`$ and $`D_j=\prod_{q\nmid l}\Phi_l^{c_{q^j l}}`$ define

~~~math
         C_q^+=\prod_{j\ge0} D_j(T^{q^j})=C C_q^- .
~~~

The completion estimate gives

~~~math
        d_{C_q^-}\ll a/Q,\qquad
      \mathcal L_{C_q^-}(g)\ll Y/Q,\qquad
      \mathcal L_{C_q^+}(g)\ll Y .                                  \tag{12}
~~~

The comparison of widths used there applies since $\ln(g/a)\gg L$ and $\ln q\asymp L$. The transfer now reads

~~~math
 \mathcal B(\nu_q,\mu_{C_q^+})
    \ge\langle\mathcal B(\tau_q,\mu_{C_q^+})\rangle
      -O\left(g e_q+a\langle e'_q\rangle+
                    a Qs+\frac{QwY}{gL}\right).                    \tag{13}
~~~

To see the logarithm explicitly, add the completed factors in decreasing order of $j$ at cap $`g+d_{C_q^+}`$. By (6), (12) the errors of these increments sum to $O(Y/(gL))$. In the [levelwise transfer](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#transfer-through-the-assigned-outputs) the coefficient of this sum is $`O(q(w+d_R)+qf+f)=O(Qw)`$. The other costs are the input and output errors against mass or cap, and the height of the extra quotient, at most $`q^{j+1}H_F`$ paired against mass $`d_{D_j}`$. Summing the latter costs at most $`qH_F d_{C_q^+}`$. This proves (13) for the present parameters.

On the input side (8) gives $`\mathcal B(\nu_q,\mu_{C_q^-})\ll (a/Q)(s+e_q)`$ as an upper bound. On the output side we use a separate small width for each correction. Let $`\chi_q`$ optimize $`C_q^-`$ at $`b_0`$, with error $`\delta_q^-`$. If the correction is empty take both zero. From (12), monotonicity of excess and (6),

~~~math
        \|\chi_q\|^2\ll Y/Q,\quad
        \|\chi_q\|_\infty\ll b_0,\quad
        \delta_q^-\ll Y/(Q b_0 L),
~~~

since $`b_0/d_{C_q^-}\gg Q`$. At a fixed embedding, (7) gives

~~~math
   \mathcal B(\tau_q,\mu_{C_q^-})
      \ge \mathcal B(\mu_{U_q},\chi_q)
                  - O(w\delta_q^-+b_0 e'_q).
~~~

Here a direct use of the full output could cost $\sqrt N$ in the bound for each correction. Instead subtract the complement inside $`R_q`$ alone. The roots of $`R_q/U_q`$ are nontorsion, so by (8) the mean pairing of this complement with $`\chi_q`$ is at most $`O(f\delta_q^-+(a/Q)Qs)`$. Replace $`\mu_{R_q}`$ by $`\sigma_q`$ in the lower bound, losing at most $`O((a/Q)\delta_{R_q})`$ by (7). Cauchy–Schwarz and (11) now yield

~~~math
 \langle\mathcal B(\tau_q,\mu_{C_q^-})\rangle
 \ge -O\left(
   \sqrt{(X+Z)Y/Q}+\frac{wY}{Q b_0 L}
       +b_0\langle e'_q\rangle+as+
            \frac{a(X+Z)}{Q w L}\right).                            \tag{14}
~~~

The same correction has been estimated using the increment of the combined list in the error term and the optimizer of one list in the square root.

## Summing the estimates

For the part common to all primes, the complementary increments in $R$ give by (8)

~~~math
  \sum_q\langle\mathcal B(\tau_q,\mu_C)\rangle
     \ge \langle\mathcal B(\tau,\mu_C)\rangle
                      -a\langle H_R+\delta_R\rangle .
~~~

Using the optimizer for $C$ at $g$, the first term on the right is at least $`-O(\sqrt{N(X+Z)Y}+d_R Y/g)`$ by (7), (11). Divide the sum of (13) by $K$, apply (14) and use $N/K\ll J$. We obtain

~~~math
 \begin{aligned}
 -\mathcal B(\nu,\mu_C)\ll{}&
    \left(\frac J{\sqrt N}+\frac J{\sqrt Q}\right)\sqrt{(X+Z)Y}
       +\frac ZL+\frac{(a+b_0)J}{wL}(X+Z)+aJQs
   \\ &+\left(\frac{J Qw}{gL}+\frac{Jw}{Qb_0 L}
                            +\frac{J f}g\right)Y .
 \end{aligned} \tag{15}
~~~

For example the height of the full output costs $aNQs/K$, and the correction on the input costs at most $O(aJs/Q+aZ/(QgL))$ using (10). The latter is covered by (15).

The expression in (15) is $O((\theta+o(1))(X+Z+Y))$. Indeed $`(a+b_0)J/(wL)\ll\theta`$, $JQs/L=o(1)$ and

~~~math
       \frac{JQw}{gL}\ll\theta\,\frac{sN^2}{L^2}\ll\theta,\qquad
       \frac{Jw}{Qb_0L}\ll \theta/L^3,\qquad
       \frac{J f}{g}=o(1).
~~~

These constants are independent of $`c_1`$ for $\theta\le1$.

Test the maximum for $G$ at $g$ with $\nu$ plus the optimizer for $C$ at $g-v$. The masses and caps add. As in the [comparison of the two energies (17)](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#comparing-the-two-energies), the mixed term other than $`\mathcal B(\nu,\mu_C)`$ is at least $`-a\delta_F`$ by (7), and $`\mathcal L_C(g-v)\ge c_2 Y`$ for an absolute $`c_2>0`$ by the width comparison and disjoint bases. Hence

~~~math
       Z+c_2 Y\le O(X)-\mathcal B(\nu,\mu_C)+O(aZ/(gL)).
~~~

Take $`c_1`$ sufficiently small in (4) and absorb the terms in $Z,Y$. We get $Z+Y\ll X$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_F(g)\ll Z+f`$, completing (4).

## Back to the prime cycle

Take $G$ from the [common lift and its proof (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). With the notation of (1)–(3), let $g=n$ and $`X=S-nH_G`$. Then

~~~math
      0\lt X\le S,\quad X\ll T,\quad (f+a)L+E_G(n)\ll X,\qquad F(x)=0 .
~~~

Here $X\to\infty$ since $f\ge1$, and the evaluation is modulo $p$. Each nontorsion irreducible factor has log Mahler measure $\gg(\ln\ln n/\ln n)^3$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and bounded-degree finiteness. Since $`H_F=H_G<s`$, this gives $\ln(2+r)\ll\ln\ln n$. Under (1), $s^{-1/4}L^{3/2}\gg c^{-1/4}\ln\ln n$. Thus (4) applies for small enough $c$. We have obtained

~~~math
            E_F(n)\ll X,\qquad f\ll Xs^{1/3}/L.                     \tag{16}
~~~

The [zonotope upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) now gives (2) since $`H_F<s`$. For $`v<f`$ use $v\ln(b+1)$ directly. For any $v>n$ the same proof with the width comparison gives

~~~math
       \ln|bA_v|\le vH_F+
               O\left(X\left(1+\frac{\ln(v/n)}L\right)+f\ln(b+1)\right).
~~~

For $v=n$, $S+O(T)=o(\ln p)$ so (3) follows. At that width (16) also gives a bound directly on the logarithmic scale defined using marked polynomials,

~~~math
      \frac{\ln p-t_n(F)}f
                  \gg\frac{L\ln p}{T s^{1/3}} ,                    \tag{17}
~~~

since $`t_n(F)\le nH_F+E_F(n)\ll S`$. This is a lower bound by a single polynomial, with no optimization over the digit alphabet.
