# A residue test for slow binary growth throughout dyadic bands

## A statement using only ordinary sums in prime cycles

For each width $n$ minimize the number of ordinary binary subset sums over all $n$-bit primes $p$ and multipliers $x$ of order at least $n$. Take **any** minimizing pair and put

~~~math
 S_v=\ln\left|\sum_{i=0}^{v-1}\{0,x^i\}\right|,
       \qquad s=S_n/n,\qquad L=\ln(1/s).
~~~

Consider all $A\subseteq[0,n)$ for which the sum on $A$ has a value with at least

~~~math
                              2^{|A|}e^{-S_{|A|}}                   \tag{1}
~~~

binary representations. In particular all sets with at most as many sums as an interval of the same length qualify. Write $D$ for **any fixed Boolean combination** of such sets and their cyclic translates on $[0,n)$, and let $I$ be any interval in the word. Write

~~~math
     Z_q(D,I)=\frac1n\sum_{b\bmod q}
             \left|\#\{i\in D\cap I:i\equiv b\bmod q\}
                                   -\frac{|D\cap I|}q\right|.
~~~

**Theorem.** Suppose there is no uniform exponential growth bound. On a set of band indices $j$ of lower logarithmic density at least $1-\epsilon$ for any fixed $`0<\epsilon<1`$, the following holds for **all** $`2^j\le n<2^{j+1}`$, with constants depending only on $\epsilon$ and the Boolean expression,

~~~math
  \boxed{\displaystyle
        Z_q(D,I)\ll
             \frac{s^{1/3}}{L}\sqrt{(1+qs)\ln(2+qs)}
                      \qquad (1\le q\le s^{-2}).}                    \tag{2}
~~~

Lower logarithmic density here is the lower limit of the sum of $1/j$ over the indicated indices through $J$, divided by $\ln J$. Thus the discrepancy tends to zero uniformly for every cutoff

~~~math
                            q_0=o(s^{-5/3}L).
~~~

In particular a fixed discrepancy at **any** modulus up to $s^{-5/3}$, for some width in each of a positive upper logarithmic density of bands, would suffice for uniform exponential growth. The Boolean expression must be fixed and the sets must meet (1). Indeed one can intersect those bands with the bands of (2) by taking $\epsilon$ smaller than that upper density. This is a sufficient test. No such sets are constructed here.

For the original sets $A$ with $`|A|\ge\kappa n`$, a stronger one-sided estimate holds on these same bands. Fix $\kappa,\eta>0$ and $`0<\tau<1`$. Then for $q\le s^{-5/3+\eta}$ we have

~~~math
   \boxed{\displaystyle
      \frac1q\#\left\{b\bmod q:\#\{i\in A:i\equiv b\bmod q\}
                             \le(1-\tau)\frac{|A|}{q}\right\}
      \ll_{\epsilon,\kappa,\eta,\tau}
               \frac{s^{1/3}}L+\frac{q s^{5/3}}{L^2}.}              \tag{3}
~~~

The estimates contain no parameter of an auxiliary number field.

## Selecting the bands

Use the [dyadic minima and retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Write $`\sigma_j`$ for the minimum log count per position over nontorsion algebraic units at length $2^j$, and $`z_j=1-\sigma_{j+a}/\sigma_j`$ with the fixed integer $a$ there. Under failure of uniform growth, $`\sigma_j\downarrow0`$ and $`\sigma_j\gg(\ln j/j)^3`$ for large $j$. Outside a set with finite sum of $1/j$, at **every** width and minimizing pair in the band, there is an algebraic unit $\alpha$ with the same binary partitions through width $2n$. For $H=\ln M(\alpha)$,

~~~math
               s\sim\sigma_j\sim H,\qquad
                  0\lt S_n-nH\ll n\sigma_j z_j .                       \tag{4}
~~~

Indeed the native gcd has log measure $H$ by the retained band argument. The [nearby-width estimates (4)–(7)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) give (4) and also $`S_v\le vH+O(n\sigma_j z_j)`$ for $v\le n$. The lift has the exponent gcd and height properties required in the [binary mask theorem](how-many-residue-classes-can-a-low-cost-binary-word-miss.md#the-bound-for-arbitrary-positions). The proof of [these properties](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs) uses only algebraic minimality at width $n$, degree $d$ with $d\ln n=o(ns)$, and (4). All hold throughout the retained bands.

Summing $1-u\le-\ln u$ for $`u=\sigma_{j+a}/\sigma_j`$ gives

~~~math
                     \sum_{j\le J} z_j\le(3a+o(1))\ln J .
~~~

Consequently the indices with $`j z_j>C`$ have upper logarithmic density at most $3a/C$. Take $C>3a/\epsilon$. On the remaining retained indices

~~~math
                   z_j\ll_\epsilon 1/j\ll s^{1/3}/L,                \tag{5}
~~~

using the lower bound for $`\sigma_j`$ and $L\ll\ln j$. The constants and the selection are independent of the minimizing pair.

## Applying the binary estimate

Write $f$ for the [submodular integral bound](how-many-residue-classes-can-a-low-cost-binary-word-miss.md#one-fourier-coefficient-with-no-period-loss) at the lift, taking $R=1$. Its nonnegative excess $`f(U)-H_*|U|`$, with $`H_*=H(1-C_1 H)`$, is at most

~~~math
                         O(ns(z_j+s))
~~~

on every $A$ in (1) and every interval, by (4), the upper bound for $`S_v`$ and agreement of the binary partitions. Submodularity and nonnegativity give the same upper bound with a constant depending on the expression for unions and intersections of boundedly many such sets. This includes cyclic translates by cutting at the wrap and translating each piece. For an intersection $U$ including $I$, the [total variation estimate (1) for the integral](how-many-residue-classes-can-a-low-cost-binary-word-miss.md#the-bound-for-arbitrary-positions) gives

~~~math
              Z_q(U,[0,n))\ll
                      (z_j+s)\sqrt{(1+qs)\ln(2+qs)} .
~~~

The empty case is immediate. Expand Boolean combinations by inclusion–exclusion and use the triangle inequality and (5). This proves (2).

For $`|A|\ge\kappa n`$ the normalized excess is $`O_{\epsilon,\kappa}(s^{1/3}/L)`$. By the [two occupancy estimates (12)](how-many-residue-classes-can-a-low-cost-binary-word-miss.md#underrepresented-classes-in-the-prime-cycle) the fraction in (3) is first at most a fixed positive power of $s$ by the mean square estimate and $q\le s^{-5/3+\eta}$. Thus $`L_{a_\tau}`$ there is bounded in terms of $\eta$ whenever the fraction is nonzero. The first inequality of (12) now gives (3).

## A version with summable exceptions

For any fixed $\nu>0$, outside a set of indices with finite sum of $1/j$, the bounds (2) and (3) hold with every occurrence of $s^{1/3}/L$ in their right sides replaced by $s^{1/3}L^\nu$, and $q s^{5/3}/L^2$ in (3) replaced by $q s^{5/3}L^{2\nu}$. In particular the discrepancy tends to zero through $`q_0=o(s^{-5/3}/L^{1+2\nu})`$.

To prove this variant put $`T_j=\ln(1/\sigma_j)`$. At a failure of $`z_j\le\sigma_j^{1/3}T_j^\nu`$ one has
$`1/j\ll z_j/T_j^{1+\nu}`$ by the same degree bound. The latter series converges. Indeed $`z_j\le\min(1,T_{j+a}-T_j)`$, so for $`T_j\ge1`$,

~~~math
                 z_j/T_j^{1+\nu}
                      \ll_\nu\int_{T_j}^{T_{j+a}}
                                        \frac{dt}{t^{1+\nu}} .
~~~

Use only the first unit of length for jumps greater than one. The integrals sum to a finite quantity by monotonicity, splitting $j$ into classes modulo $a$. This proves the replacement for (5), and the preceding argument applies unchanged.
