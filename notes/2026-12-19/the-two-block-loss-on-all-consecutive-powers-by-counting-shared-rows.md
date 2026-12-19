# The two-block loss on all consecutive powers by counting shared rows

Take a nontorsion algebraic unit $\alpha$ of degree $d$ whose distinct conjugates have no root of unity as a quotient. This includes [every strict degree record in the rounded-ratio experiment](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#every-degree-is-a-strict-record). Let $Q$ be its minimal polynomial and write

~~~math
 H=\ln M(Q),\qquad U=H^{-1/3},\qquad L=\ln(1/H).
~~~

For a monic polynomial $R$ let $E_R(n)$ be the log volume of the first $n$ coefficient shifts of $R$ minus $n\ln M(R)$. For one binary word $W$ of width $n$ let $S_m(n)$ be the natural log of the number of possible vectors

~~~math
             (W(\alpha),W(\alpha^2),\ldots,W(\alpha^m)).
~~~

The bits are the same in all coordinates. Define the two-block loss $B_m(n)=2S_m(n)-S_m(2n)$ and $h_m=m(m+1)H/2$.

**Theorem.** There are absolute constants $c_2,C>0$ such that for sufficiently small positive $H$, every integer $1\le m\le c_2 H^{-1/2}$ and every integer

~~~math
            n\ge n_\star=\left\lceil C m d
                          \frac{(\ln d)^4}{(\ln\ln d)^3}\right\rceil
~~~

satisfy

~~~math
 \boxed{\displaystyle
      B_m(n)\asymp S_m(n)-nh_m\asymp m E_Q(n)
            \asymp m B_1(n)\gg m d U L.}                             \tag{1}
~~~

All comparison constants are absolute. There is also a uniform Abel estimate. For $0\lt r\lt 1$ with $T=\lceil1/(1-r)\rceil\ge n_\star$,

~~~math
 \boxed{\displaystyle
  (1-r)\sum_{n\ge1} B_m(n)r^n
    \asymp (1-r)\sum_{n\ge1}\big(S_m(n)-nh_m\big)r^n
    \asymp m E_Q(T).}                                                 \tag{2}
~~~

The [previous consecutive-powers bound](the-cost-of-the-degree-at-consecutive-powers-of-one-multiplier.md) gives an additional term of order $m d h_m^{-1/3}\ln(1/h_m)$ over the measure term at long widths. Here the gain for unrestricted binary words is linear in $m$, including the composite exponents, with the full factor $U L$ even when the joint log measure approaches a small positive constant.

We first prove the result for $1\le m\le c U L^{1/4}$ with $c>0$ sufficiently small. The proof works with a multiplication table in which the same product may occur in many rows. The key is to count factorizations that another product cannot share. The [last section](#longer-lists-up-to-a-small-total-log-measure) proves the full range by weighting the rows and estimating a random divisor distribution by Fourier analysis.

## Energy of the consecutive list

Write $P_j$ for the minimal polynomial of $\alpha^j$. Its roots are the $`j`$th powers of the roots of $Q$, all distinct. The polynomials have degree $d$, log measure $jH$ and are pairwise coprime by their different absolute logarithmic heights. Put $`I=\{1,\ldots,m\}`$ and let $J$ be either $I$ or the set obtained from $I$ by deleting all multiples of three. Write $P(J)=\prod_{j\in J}P_j$. We first prove

~~~math
      \boxed{\displaystyle E_{P(J)}(n)\gg m E_Q(n)}
      \qquad(n\ge C_0 m d U^4 L).                                     \tag{3}
~~~

Here $C_0$ is an absolute constant. The width condition in (3) does not require the degree-dependent cutoff in (1).

Use normalized arclength on the circle with kernel $V(x)=-\ln|2\sin\pi x|$ and energy inner product

~~~math
        \langle v,w\rangle
          = \sum_{\ell\ge1}\frac{\mathop{\mathrm{Re}}
              (\widehat v_\ell\overline{\widehat w_\ell})}{\ell}.
~~~

This form ignores constants. Let $\mu$ be the folded root measure of $Q$, one Poisson probability at the argument of each root $z$ with radius $\exp(-|\ln|z||)$, using an atom at radius one. Use its optimizing density $\nu$ at width $b=\lfloor n/m\rfloor$. The [density estimates (1)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#the-hypotheses-and-the-new-upper-bounds) and [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
 \begin{gathered}
  0\le \nu\le b+d,\qquad \int\nu=d,\qquad V*(\mu-\nu)\ge-\bar h,
   \qquad b\bar h\ll A/\ln(b/d),
  \\ A=\|\nu\|^2\asymp E_Q(b)\asymp E_Q(n)\gg d U L,\qquad
  \delta=2d(H+\bar h)\ll A/(U^4L).
 \end{gathered}                                                       \tag{4}
~~~

Indeed $b\ge c_0dU^4L$ for the small fixed $c_0$ in the [fourth-root lower bound at this width](../2026-12-18/transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers). Use monotonicity of the excess and $\ln(n/d)\ll\ln(b/d)$.

Denote push by multiplication by $j$ on the circle by $U_j$ and put $z_j=U_j\nu$, $`F_j=\|z_j\|^2`$. We use the [rotated resultant bound (4)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices) and the [coprime inequality (3)](../2026-12-18/transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers). In this notation they give

~~~math
 \begin{aligned}
  \langle z_t,z_u\rangle &\le \delta(t+u)/2 \qquad(t\ne u),
  \\ F_t+F_u &\ge A-\delta(t-1)(u-1)\qquad(\gcd(t,u)=1),
  \\ \left\|\sum_{j\in J}z_{ij}\right\|^2
      &\le \left\|\sum_{j\in J}z_j\right\|^2+
                     (i-1)\delta |J|\sum_{j\in J}j .
 \end{aligned}                                                       \tag{5}
~~~

For the last inequality expand each $\langle z_{ij},z_{ik}\rangle$ as the sum of the twisted pairings for $j,k$ over all denominators $q\mid i$. The Fourier multiplier is $`\sum_{q\mid i}c_q(\ell)=i\,1_{i\mid\ell}`$ with $c_q$ the Ramanujan sum. Keep the $q=1$ term exactly and bound every other term by $\delta(j+k)\phi(q)/2$. This applies also to $j=k$ because the conjugates have no torsion quotient.

## Factoring a product in two rows

Use all rows $1\le i\le m$ and columns $j\in J$, with entry $z_{ij}$. For each distinct product label $t$ write

~~~math
 R_t=\{i\le m:t=ij\text{ for some }j\in J\},
 \quad a_t=|R_t|,\qquad
 e_t=\#\{(i,j):i,j\in J,\ m/2\lt i\lt j,\ ij=t,\ \gcd(i,j)=1\}.
~~~

For two distinct labels $t,u$ the number $c_{tu}$ of rows they share satisfies

~~~math
          c_{tu}\le a_t-e_t,\qquad
          c_{tu}\le \sqrt{(a_t-e_t)(a_u-e_u)}.                        \tag{6}
~~~

In fact, for every pair counted in $e_t$, both rows $i,j$ contain $t$. If they both contained $u$ then $ij\mid u$ by coprimality. But $u\le im\lt 2ij$, forcing $u=t$. Each pair therefore loses at least one row from the intersection. The pairs associated to a fixed $t$ have disjoint rows since one factor determines its partner. This proves the first inequality, and symmetry gives the second.

Set $w_t=\sqrt{a_t-e_t}$. Subtract the nonnegative squared norm $`\|\sum_t w_t z_t\|^2`$ from the sum of squared row norms. The remaining diagonal coefficients are $e_t$. Every off-diagonal coefficient in the ordered sum is $c_{tu}-w_tw_u\le0$, so the one-sided upper bounds in (5) give

~~~math
   \sum_{i\le m}\left\|\sum_{j\in J}z_{ij}\right\|^2
     \ge \sum_t e_t F_t-\delta m^2\left(\sum_t w_t\right)^2
     \ge \sum_t e_t F_t-\delta m^6.                                   \tag{7}
~~~

Here $\sum_t w_t\le\sum_t a_t=m|J|$. This generalizes the [unordered prime-pair argument](aggregating-the-conditional-growth-of-powers.md#charging-all-unordered-pairs) without an upper bound on the number of factorizations of any individual label.

For all sufficiently large $m$, there are $\gg m^4$ quadruples of pairwise coprime, distinct members of $J$ in $(m/2,m]$. For example take all four numbers congruent to one modulo the fixed product $D$ of primes through $100$. The progression has $v=m/(2D)+O(1)$ members. For each pair of positions and each prime $p>100$ up to $m$, the fraction divisible by $p$ in both positions is at most $(1/p+1/v)^2$. Summing over the six pairs gives at most $6\sum_{k>100} k^{-2}+o(1)\lt 1/2$.

Pair the first two and last two entries of such a quadruple to form products $t,u$. They are coprime, so $F_t+F_u\ge A-\delta m^4\ge A/2$ by (4) if $c$ is sufficiently small. Each pair of factors is used at most $O(m^2)$ times. Thus $\sum_t e_t F_t\gg m^2 A$. Decrease $c$ once more so the error in (7) is at most half this bound. Summing the last inequality of (5) over $i$ now gives

~~~math
            \left\|\sum_{j\in J}z_j\right\|^2\gg m A,                  \tag{8}
~~~

since the total error in the upper estimate is $O(\delta m^5)$.

For completeness, (8) holds for every fixed $m$ as well. Otherwise take a sequence with $H\to0$ and the squared norm $o(A)$. Pass to a subsequence on which each $F_j/A$ for $j\in J$ converges, using $`\|U_j v\|^2\le j\|v\|^2`$ from the Fourier series. Retain just the indices with positive limits. They include $1$. Let $k$ be their largest element. The retained sum still has squared norm $o(A)$, which rules out $k=1$. Its push by $k$ also has squared norm $o(A)$. The two lists of labels overlap only at $k$. Subtract from their two squared norms the squared norm of the sum over their union with each label used once. This leaves $F_k$ minus twice the cross pairings between the disjoint remainders. By (5) it is at least $F_k-O_m(\delta)$, a contradiction. There are only a bounded number of $m$ below the quadruple-count threshold, so (8) holds with absolute constants.

Use $\sum_{j\in J} z_j$ to test the [variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) for $P(J)$ at width $n$. The mass is $d|J|$ and the density is at most $|J|(b+d)\le n+d|J|$. The pushed potential satisfies $`V*(U_j\mu-z_j)\ge-j\bar h`$ by the product formula over the $j$ inverse images. Thus

~~~math
    E_{P(J)}(n)+d|J|/2
       \ge \tfrac12\left\|\sum_{j\in J}z_j\right\|^2
                             -d|J|\bar h\sum_{j\in J}j .
~~~

The last cost is $O(m^3\delta)=o(m A)$ and $d=o(A)$. This proves (3).

## The integer kernel and its extra factors

Take $n\ge n_\star$. The [degree bound (7)–(8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $H\gg(\ln\ln d/\ln d)^3$, so $U^4L\ll(\ln d)^4/(\ln\ln d)^3$. This verifies the width condition of (3) by increasing $C$. Also $h_m=o(1)$.

For each $j\le m$, [interleaving and the angular width comparison](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#the-sharper-joint-bound) give

~~~math
       E_{P_j}(n)\le E_Q(2jn)+djH\ll E_Q(n).
~~~

Indeed $\ln(2jn/d)\ll\ln(n/d)$, and $E_Q(n)\gg d$. Sum the [binary remainder upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) over the coordinates and apply the [discriminant estimate](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds) to $Q$. This gives

~~~math
                 S_m(n)\le nh_m+C_1 m E_Q(n)
                           \le nh_m+C_2 m d\ln(n+d).                  \tag{9}
~~~

Consequently $S_m(n)/n=o(1)$.

Apply the [full gcd comparison and two-block estimate (1), (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) to remainders modulo $P(I)$. The proofs apply to this joint reading. Its target $\mathbb Z[X]/(P(I))$ is free abelian, shifts act invertibly because the constant coefficient is a unit, and the kernel consists of the fitting multiples of $P(I)$ by monic division. In particular it is saturated, and the repeated-block argument uses the dual automorphism of this free group. All projection and determinant estimates there use just these properties and divisibility by the gcd.

Explicitly, in the kernel at width $n$ minimize $`(n-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M`$ over sublattices, using Euclidean covolume and greatest rank at ties. Its rows have monic gcd $F$ with unit constant coefficient and $P(I)\mid F$. With $f=\deg F$, $h_F=\ln M(F)$ and $X=S_m(n)-nh_F$, the estimates give

~~~math
    0\lt h_F\le S_m(n)/n,\qquad f+E_F(n)\ll X,\qquad
                        B_m(n)\gg X.                                 \tag{10}
~~~

Any nontorsion root of $F/P(I)$ has degree at most $n$, so its log measure is at least $c_1(\ln\ln n/\ln n)^3$. This would imply

~~~math
          c_1 n(\ln\ln n/\ln n)^3
                    \le n(h_F-h_m)\le C_2 m d\ln(n+d).
~~~

This is impossible with $C$ sufficiently large. Indeed $\ln n_\star\sim \ln d$ since $m=O(\ln d)$, and $n(\ln\ln n)^3/(\ln n)^4$ is eventually increasing. Therefore $F/P(I)$ is cyclotomic with arbitrary multiplicities and $h_F=h_m$.

## Keeping the exponents prime to three

The cubic cancellation identity can remove the extra factors even when powers of the original roots are related by cubing. For each $w$ sort the multiplicities in $F$ of the three cube roots of $w$ in decreasing order, padding with zeros. Let $G_i$ have the $`i`$th multiplicity at $w$. Use the [cubic identity (5)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#three-residue-classes-remove-the-cyclotomic-contribution). Its proof cancels every cyclotomic multiplicity in

~~~math
     \frac{G_1(X)G_3(X)G_2(X^3)}{F(X)G_2(X)^2}
            =\frac{\prod_{j\in I} P_{3j}(X)}
                    {\prod_{j\in I} P_j(X)}.                          \tag{11}
~~~

Indeed cubing is injective on the nontorsion roots by the degree hypothesis within each index and by the distinct heights across indices. Thus they contribute only to $G_1$ among the three powered layers. The denominator on the right after reduction is precisely $P(J)$ for $J=I\setminus 3I$.

By the interleaving step of the same proof, $\sum_{i=1}^3 E_{G_i}(n)\le 6E_F(n)+3fh_F$ and $E_{G_2(X^3)}(n)\le3E_{G_2}(n)$. The factors on the left in (11) all have degrees $O(f)$ and log measures $O(h_F)$. The [coprime quotient estimate (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) now shows $E_{P(J)}(n)\ll E_F(n)+f$, since $h_F=o(1)$ and $f=o(n)$. Combining (3) and (10) proves

~~~math
                 B_m(n)\gg X\gg m E_Q(n).
~~~

Finally $S_m(2n)\ge 2nh_m$ by (10) at twice the width, hence $B_m(n)\le 2X$. The upper bound for $X$ follows from (9). Taking $m=1$ as well proves (1).

## Abel means

In every width $v\ge1$ we have $S_m(v)\ge v h_m$. Indeed if the rate is below the fixed small cutoff for the full gcd comparison, use its measure bound in (10) and divisibility by $P(I)$. Otherwise use $h_m=o(1)$. Thus $0\le B_m(v)\le 2(S_m(v)-v h_m)$ by subadditivity and the measure bound.

For $v\le T$ the excess $S_m(v)-v h_m$ is at most $O(m E_Q(T))$. This follows from the coordinate remainder bounds used for (9) by monotonicity of each $E_{P_j}$, using the trivial $v\ln2$ when $v\lt 2d$. For $v>T$ use (9) and $E_Q(v)\le\lceil v/T\rceil E_Q(T)$ by subadditivity. The geometric weights satisfy $\sum_{v\ge1}(1-r)r^v(1+v/T)\le2$. This gives both upper bounds in (2). On $T\le v\le 2T$ use (1) and monotonicity of $E_Q$. These indices carry an absolute positive fraction of the total weight, proving the lower bounds.

## A finite correction at the rounded doubling ratios

Use the [one-prime experiment](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#a-finite-experiment) with index $J$, word length $n=8^J$ and a minimizing multiplier $x_k$ at any of its levels. Thus $d_k$ is the rounded doubling dimension and $I_k=s_k-kd_k\ln2$. In this section $m$ still counts powers, so the bit length of the prime is written $2^n$. Set

~~~math
       y=I_k/n,\qquad
       m=\left\lfloor c' y^{-1/3}(\ln(1/y))^{1/4}\right\rfloor,
       \qquad a_m=m(m+1)/2
~~~

with a sufficiently small absolute $c'>0$. Compute $S_m(v),B_m(v)$ as above using $x_k$ in the same prime cycle. For all sufficiently large $J$ and sufficiently small $y>0$,

~~~math
 \boxed{\displaystyle
   I_k-\frac{S_m(n)}{a_m}
       \asymp \frac{B_m(n)}m
       \asymp \frac{1}{nm}\sum_{v=1}^{2n} e^{-v/n} B_m(v)
       \gg d_k y^{-1/3}\ln(1/y).}                                     \tag{12}
~~~

All the expressions displayed in (12) can be evaluated in that cycle using the original choice of multiplier. In particular, the correction to the intercept can be estimated with relative error $O(1/m)$.

To see this, take the [unit lift at the minimum](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#lifting-a-single-minimum), of degree $d=d_k\le 2^J$, and denote its log measure by $H$. Its conjugates have no torsion quotients by the strict record argument. The [volume formula (6)](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#the-doubling-ratio-recovers-an-integer) gives $I_k=nH+O(d\ln n)$, so $y/H\to1$ uniformly by the degree bound. Thus $m$ fits the theorem and is $O(J)$, with $n\ge n_\star$. Every binary partition used in (12) agrees with the native one. Indeed a nonzero difference at any coordinate through width $4n$ has log absolute norm $O(dmn)$ by the conjugate modulus bound of two. This is less than $\ln p$ at the chosen prime. Conversely every native equality reduces to the given equality in the prime cycle.

More precisely, let $Z$ be the orthogonal projection of the unit cube onto the row space of the matrix taking remainders modulo $Q$ in width $n$. The volume formula and complementary minors give

~~~math
             I_k-nH=E_Q(n-d)-dH+\ln\mathop{\mathrm{vol}}_d Z
                                  + O(2^{-4^J/2}).
~~~

The projected volume is at least one by comparing the sum of the absolute maximal minors of orthonormal rows with the square root of their squared sum. Its log is $O(E_Q(n)+d)$ by the [projection bound (7)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). Therefore $I_k-nH\asymp E_Q(n)$ by subadditivity and (4). By (1),

~~~math
    0\le \frac{S_m(n)}{a_m}-nH\ll\frac{E_Q(n)}m
                             \ll \frac{I_k-nH}{m}.
~~~

This proves the relative error assertion and the first comparison of (12). The second follows by the same argument as (2), retaining just $n\le v\le 2n$ for the lower estimate. The final lower bound is (1).

## Longer lists up to a small total log measure

We now prove (1) and (2) throughout the larger range

~~~math
             \boxed{1\le m\le c_2 H^{-1/2}}                            \tag{13}
~~~

for a sufficiently small absolute $c_2>0$, with the same width cutoff. In (12) one can therefore use $m=\lfloor c' y^{-1/2}\rfloor$ and obtain relative error $O(\sqrt y)$ for the correction $I_k-nH$.

The point is to prove (8) with much smaller row indices. Weight a row $i$ by $b_i\ge0$ and suppose the rows are supported on $i\le R=m^{1/5}$. Put $W=\sum b_i$. Define $a_t,c_{tu}$ as before using the **weight** of the rows containing $t$, respectively containing both $t,u$. We will construct weights and numbers $0\le e_t\le a_t$ such that

~~~math
      c_{tu}\le a_t-e_t\quad(t\ne u),\qquad
              \sum_{\gcd(t,u)=1} e_t e_u\gg (m W)^2.                 \tag{14}
~~~

All labels satisfy $t\le mR$ and $\sum a_t\le mW$. From (5) and $\delta(mR)^2=o(A)$ we get $\sum_t e_t F_t\gg m W A$ by summing $F_t+F_u$ with weights $e_t e_u$ over the coprime pairs. Here and below (4) still holds in the larger range since $\ln m=O(L)$. With $w_t=\sqrt{a_t-e_t}$ we have $(\sum w_t)^2\le m^2 R W$ by Cauchy–Schwarz. The weighted version of (7) gives

~~~math
  \sum_{i\le R} b_i\left\|\sum_{j\in J}z_{ij}\right\|^2
       \ge \sum_t e_t F_t-\delta m^3 R^2 W\gg m W A.
~~~

The total cost of the last inequality of (5) is at most $\delta R m^3 W=o(m W A)$. Indeed $m^2R^2\ll U^{18/5}$ and $\delta/A\ll1/(U^4 L)$. This proves (8) from (14). We construct (14) for all sufficiently large $m$. Bounded $m$ are covered by the first argument.

### Splitting the small prime factors

Fix an integer $K\ge7$ and then $P\ge 10$, both to be chosen sufficiently large. Put $B=\ln Y$ for $Y\to\infty$. Take a random squarefree integer $u$ by including each prime $P\lt p\le Y$ independently with probability

~~~math
               \pi_p=\frac{K+1}{p+K+1}.
~~~

Conditionally on $u$, choose a divisor $v$ with probability $K^{\omega(v)}/(K+1)^{\omega(u)}$, where $\omega$ counts distinct prime factors. Thus each prime of $u$ enters $u/v$ independently with probability $\theta=1/(K+1)$. The following fact holds for sufficiently large fixed $K$, all sufficiently large fixed $P$ and then all sufficiently large $Y$.

With probability at least $3/4$ over $u$, we have $\ln u\le C K B$ and a measurable set $D_u\subset[0,C]$ of length at least $c_3$ such that for every $s\in D_u$,

~~~math
 \Pr\{|\ln(u/v)-Bs|\le 1/100\mid u\}\ge c_3/B.                        \tag{15}
~~~

The same bound holds conditional on $p\mid v$ for **each** $p\mid u$. All constants here can be taken absolute. This uniformity in the prime is what prevents another product from sharing almost all the weight of the rows.

Take a fixed smooth probability density $\psi$ supported on $[-1/100,1/100]$. Let $g_u$ be the density obtained by smoothing the law of $\ln(u/v)/B$ with $B\psi(Bx)$, and $g_{u,p}$ the same after conditioning on $p\mid v$. We claim

~~~math
   \limsup_{Y\to\infty}\mathbb E\|g_u\|_2^2\ll1,\qquad
   \limsup_{Y\to\infty}\mathbb E\sum_{p\mid u}\|g_{u,p}-g_u\|_2^2
                           \ll 1/K,                                  \tag{16}
~~~

with constants independent of the fixed $K,P$.

Use the Fourier transform with kernel $e^{itx}$ and write

~~~math
 D_B(t)=\sum_{P\lt p\le Y}\frac{1-\cos(t\ln p/B)}{p+K+1},
 \qquad
 \phi_u(t)=\prod_{p\mid u}(1-\theta+\theta e^{it\ln p/B}).
~~~

Before smoothing, the expected squared Fourier magnitude is

~~~math
       \mathbb E|\phi_u(t)|^2=
       \prod_{P\lt p\le Y}
        \left(1-\frac{2(1-\theta)(1-\cos(t\ln p/B))}{p+K+1}\right)
                \le e^{-2(1-\theta)D_B(t)} .
~~~

Conditioning on $p\mid v$ removes its factor in $\phi_u$. In the squared difference this contributes $2\theta^2(1-\cos(t\ln p/B))$ times the other squared factors. Averaging over $u$ contributes $\pi_p$ and omitting one factor of the expected product costs at most two. Summing gives at most

~~~math
       4\theta D_B(t)e^{-2(1-\theta)D_B(t)}
                   \ll \theta e^{-3D_B(t)/2}.
~~~

For each fixed $t$, partial summation by the prime number theorem gives

~~~math
     D_B(t)\longrightarrow
          \int_0^1(1-\cos(tx))\,\frac{dx}{x}\ge\ln(1+|t|)-O(1).
~~~

Indeed the part $\ln p/B\le \eta$ is $O(t^2\eta^2)$ and the lower estimate follows by integrating the cosine by parts beyond argument one. For clarity we give a uniform bound justifying passage under the Fourier integral. With $\sigma=1+1/B$ the sum $D_B(t)$ differs from

~~~math
       \ln\zeta(\sigma)-\ln|\zeta(\sigma-it/B)|
~~~

by $O_{K,P}(1)$. Use the absolutely convergent Euler product, the bounded contribution of prime powers of exponent at least two, and

~~~math
     \sum_{p\le Y}(p^{-1}-p^{-\sigma})+\sum_{p>Y}p^{-\sigma}\ll1
~~~

by partial summation with $\pi(x)\ll x/\ln x$. Also $\zeta(\sigma)\ge B$ and $`|\zeta(s)|\le |s|/|s-1|+|s|/\mathop{\mathrm{Re}}s`$ on $`\mathop{\mathrm{Re}}s>1`$ by integrating $\lfloor x\rfloor=x+O(1)$. Consequently

~~~math
   e^{-D_B(t)}\ll_{K,P}\frac{(1+|t|/B)^2}{1+|t|}.
~~~

After multiplication by $|\widehat\psi(t/B)|^2$ the bounds for both moments are dominated by $O_{K,P}((1+|t|)^{-3/2})$ by rapid decay. The limit bound for each fixed $t$ has absolute constants. Integrating the bounds by dominated convergence and applying Plancherel proves (16).

We have $\mathbb E\ln u\ll K B$ and $`\mathbb E\int |x|g_u(x)\,dx\ll 1`$ by the prime sum for $(\ln p)/p$. Thus with probability at least $3/4$ the bound on $\ln u$ holds and the first absolute moment, squared norm and sum of squared differences in (16) are bounded by sufficiently large absolute constants times $1,1,1/K$, respectively. On this event a fixed positive mass of $g_u$ lies in $[0,C]$ for sufficiently large $C$. The negative half-line costs $O(B^{-1/2})$ by the support of the smoothing kernel and Cauchy–Schwarz. Hence $g_u\ge 2c_4$ on a set of absolute positive length there, by taking $c_4$ small and using the squared norm bound. Remove every point where $|g_{u,p}-g_u|>c_4$ for any $p\mid u$. The total length removed is $O(1/(K c_4^2))$. Choose $K$ sufficiently large to leave a fixed positive length. On the remaining set every density is at least $c_4$. The kernel is bounded by $`B\|\psi\|_\infty`$, giving (15).

### Choosing the rows

Fix $K$ as above, then choose $P$ so large that $\sum_{p>P}\pi_p^2\lt 1/8$. Put $Y=m^\epsilon$ with a sufficiently small fixed $\epsilon>0$, so $B=\epsilon\ln m$ and $\exp(C K B)\le m^{1/100}$. Take the rows

~~~math
   i=qv,\qquad m^{0.16}\le q\le m^{0.17}\ \text{prime},\qquad
   v\le m^{0.01}\ \text{squarefree with primes in }(P,Y],
   \qquad b_i=\frac{K^{\omega(v)}}{qv}.
~~~

There is no ambiguity since $Y\lt m^{0.16}$. Each row is at most $m^{0.18}\le R$. By the prime reciprocal sum and Mertens' product estimate,

~~~math
 W\ll_K B^K,\qquad
 Z=\prod_{P\lt p\le Y}(1+(K+1)/p)\asymp_{K,P} B^{K+1}.
~~~

These product estimates also follow by comparing the prime sum with $\ln\zeta(1+1/B)$ as above. In the random model the probability of $u$ is $(K+1)^{\omega(u)}/(u Z)$.

For each good $u$ from (15) we construct labels $t=u q_1\cdots q_7$ with distinct primes $q_a$ in the row prime interval. The logs of these primes can be chosen to satisfy, for some $s_a\in D_u$,

~~~math
        \left|\sum_{b\ne a}\ln q_b
                   -(\ln m-\tfrac12\ln2-Bs_a)\right|\le 1/10
                             \qquad (1\le a\le7).                    \tag{17}
~~~

Moreover, summing $1/(q_1\cdots q_7)$ over such tuples gives at least a fixed positive constant, uniformly in $u$ and even excluding any seven specified primes.

To prove the count, first impose equality in the seven real log coordinates. The coefficient matrix has zero diagonal and ones elsewhere, with determinant of modulus six. Thus the region swept out by $D_u^7$ has volume $B^7 |D_u|^7/6$ in log coordinates. It lies strictly inside the row prime interval in each coordinate with margin tending to infinity, since the coordinates are $(\ln m)/6+O(1+B C)$ and $\epsilon$ is sufficiently small. Tile log space by half-open boxes of side $1/100$. At least a constant times $B^7$ boxes meet the region. Every point in such a box satisfies (17) since the six errors sum to at most $6/100$. In each coordinate the primes in a box have reciprocal sum $\gg1/\ln m$ by the prime number theorem in a fixed ratio interval, even after omitting fourteen primes. Choose the coordinates successively, excluding the previous choices. Multiplication and summation give the asserted lower bound since $B=\epsilon\ln m$.

For each resulting distinct product $t$ put

~~~math
                  e_t=c_5\,\frac{m}{t}\frac{(K+1)^{\omega(u)}}{B},
~~~

with a sufficiently small absolute $c_5>0$. For other labels use zero. The part $u$ is determined by $t$. To verify the first inequality of (14), fix $a$ in (17) and take divisors $v$ satisfying (15) for $s_a$. They give rows $q_a v$ in which the column of $t$ is

~~~math
              j=(u/v)\prod_{b\ne a}q_b\in(m/2,m].
~~~

Indeed its log differs from $\ln m-\tfrac12\ln 2$ by at most $0.11$. Every such $j$ is prime to three by the choice of $P$, so the rows work for both versions of $J$. Since $1/(q_a v)=j/t\ge m/(2t)$, (15) gives total row weight at least $e_t$. This remains true if one prescribes that any one prime $p\mid u$ divide $v$, since its conditional probability of inclusion before prescribing it is $1-\theta$. Thus for **every** prime dividing $t$, rows divisible by that prime with column in $(m/2,m]$ carry weight at least $e_t$. If another label is missing a prime of $t$, it misses these rows. Otherwise it is a multiple of $t$ by squarefreeness, and a proper multiple misses every row of $t$ with column above $m/2$. This proves the first inequality of (14).

For the second, take two independent choices of the small factor. Both are good and coprime with probability at least $1-2/4-1/8$ by the union bound. Choose prime tuples for the first, then tuples avoiding all its large primes for the second. The reciprocal sums just proved apply to each, and each label is counted at most $7!$ times by ordering its large primes. Thus

~~~math
          \sum_{\gcd(t,u)=1}e_te_u
                 \gg (m Z/B)^2\gg (mW)^2 .
~~~

This completes (14) and the proof of (8) throughout (13).

For the remaining steps the density error in (3) is still $O(m^3\delta)=o(m A)$. The degree bound now gives $m=O((\ln d)^{3/2})$, still sufficient for $\ln n_\star\sim\ln d$. In (9) the rate is bounded by $h_m+o(1)$, below the fixed cutoff for (10) on choosing $c_2$ small enough. The factor-exclusion and cubic arguments are unchanged, with $h_F$ bounded and $f=o(n)$ by (9) and (10). This proves (1) and (2) in the stated range. The proof of (12) then applies with the larger choice of $m$ since $y/H\to1$. The bound $m=O((J/\ln J)^{3/2})$ in place of $m=O(J)$ still suffices for both the width and the norm comparisons.

The Abel estimate keeps the full scale of the loss over the consecutive list. It does not bound the losses accumulated when the minimizing unit changes, or give a positive lower bound on $H$ independent of $d$.
