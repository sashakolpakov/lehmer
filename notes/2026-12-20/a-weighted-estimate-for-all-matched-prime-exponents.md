# A weighted estimate for all matched prime exponents

## Statement

Fix an $n$-bit prime $p$ and put

~~~math
       R=\ln n,\qquad L=\ln R,\qquad \rho=L/R,\qquad D=n\ln2/R .
~~~

Use the $u(y)$ from the [deficit estimate at the same prime](a-weighted-bound-for-the-abel-averages-at-prime-powers.md). Explicitly, for $y$ of order at least $n$, let $A_y$ be the binary subset sums of $1,y,\ldots,y^{n-1}$, and write

~~~math
 \begin{aligned}
     g_j(y)&=\ln\frac{|(j+1)A_y|}{|jA_y|},
     \\ 1-u(y)&=\max_{n/(2R)\le b\le n}\frac{\ln b}{n\ln2}
       \max\left\{\sum_{j\ge1}\frac jb e^{-j/b}g_j(y),
             \ \log_2\frac{|2bA_y|}{|bA_y|},
             \ b\min_{b-\lceil b/\ln b\rceil\le j\lt b}g_j(y)\right\}.
 \end{aligned}
~~~

All indices are integers. Set $u(y)=1$ at smaller orders. We use only inputs with $u(y)\le1/20$. For example, suppose every nonempty $Y\subseteq mA_y$ satisfies $|Y+A_y|\ge2|Y|$ at $m=\lfloor(1-\varepsilon)n/R\rfloor$ with $0\le\varepsilon\le1/25$ and $y$ has order at least $n$. Then $u(y)\le\varepsilon+O(\rho)$ by taking $b=m$ and using the last count.

At a maximizing $b$ use the [optimal relation and its marked irreducible](a-weighted-bound-for-the-abel-averages-at-prime-powers.md#one-polynomial-for-each-large-value), denoted by $F_y$ and $P_y$ respectively. Use the notation

~~~math
     V_y=\ln M(F_y),\qquad H_y=\ln M(P_y),\qquad
     \Delta_y=u(y)-V_y/\ln2+C_0\rho ,
~~~

where $M$ denotes Mahler measure and $C_0$ is a sufficiently large absolute constant. The full relation may have repeated factors. The deduction from $u(y)$ uses its **entire** log measure $V_y$, while $H_y$ sets the range of exponents for transferring the marked polynomial.

Fix $x$ with $u(x)\le1/20$. At every sufficiently large prime take

~~~math
       I=\{q\text{ prime}: qH_x\le R/16,\ u(x^q)\le1/20\}.
~~~

**Theorem.** Uniformly for every real $T>0$, with absolute constants,

~~~math
  \boxed{\displaystyle
     \sum_{q\in I}
       \frac{(2T\ln q-T^2-C R\Delta_x V_{x^q})_+}{\Delta_{x^q}}
                   \ll R^2\Delta_x .}                                \tag{1}
~~~

Here $a_+=\max(a,0)$. In particular for any fixed $a>0$,

~~~math
   \boxed{\displaystyle
     \rho^2\sum_{\substack{q\in I\\q\ge R^a}}
       \frac{\big(1-C_a R\Delta_x V_{x^q}/L^2\big)_+}{\Delta_{x^q}}
                    \ll_a\Delta_x .}                                  \tag{2}
~~~

This follows with $T=aL$. There is no restriction on the number of prime exponents or their ratio. In particular, on the part with $V_{x^q}\le L^2/(2C_a R\Delta_x)$ the sum of the reciprocals of the remaining deficits is $O_a(\Delta_x/\rho^2)$. The [earlier estimate (1)](a-weighted-bound-for-the-abel-averages-at-prime-powers.md#a-bound-at-the-same-prime) uses the entire deficit on a prescribed interval of primes and has no weight involving $V_{x^q}$.

At a single input we also have

~~~math
      \boxed{\displaystyle
        V_y\Delta_y^3\gg
           \left(\frac{\ln(1/V_y)}{R}\right)^3 .}                     \tag{3}
~~~

Thus $V_y\Delta_y^3\gg_a\rho^3$ if $V_y\le R^{-a}$ for any fixed $a>0$. In particular, whenever $u(y)=O(\rho^{3/4})$, both $V_y$ and $\Delta_y$ are of order $\rho^{3/4}$ with constants allowed to depend on the upper bound. Indeed each is at most a constant times $\rho^{3/4}$ by the definition of $\Delta_y$ and the positivity proved below. Then $V_y\le R^{-1/2}$ for large $n$, so their product with the displayed exponents is at least a constant times $\rho^3$. This does not require any control on the number or multiplicities of the extra factors. The [separate bound for the marked factor](the-cost-of-a-matching-when-the-marked-height-is-small.md#determinant-excess-of-the-relation-and-of-its-marked-factor) is important here since (3) can charge those factors too.

## The angular part of the cost

For a monic polynomial $J$ write $H(J)=\ln M(J)$ and let $T_J(k)$ be the Euclidean volume of its first $k$ coefficient shifts starting at $J$. Write $E_J(k)=\ln T_J(k)-kH(J)$. At a given input drop $y$ from subscripts, and put $f=\deg F$, $d=\deg P$. With $t=\ln b-10\ln\ln b$, take the width $w$ from the [large-value construction](a-weighted-bound-for-the-abel-averages-at-prime-powers.md#one-polynomial-for-each-large-value). We recall its bounds,

~~~math
 \begin{gathered}
   t=R-O(L),\qquad n-f\le w\le n,\qquad
      (1-u-O(\rho))D\le f\le1.02D,\qquad 0.60D\le d\le f,
   \\ \ln T_F(w-f)+ft\le\ln p,
   \\ \ln T_F(w-f)+ft\le \ln T_J(w-j)+jt
                    \quad(P\mid J\mid F,\ j=\deg J).
 \end{gathered}                                                       \tag{4}
~~~

All divisors are monic integral polynomials. The last bound holds because the shifts of each divisor containing $P$ belong to the kernel at $y$ and are an admissible trial lattice. The degree bounds make $P$ a simple factor, and each $F$ contains none of the other marked polynomials of a list with distinct marks.

Since $E_F(w-f)\ge0$ by Jensen on orthogonalized shifts, (4) gives $0<H\le V\le u\ln2+O(\rho)<0.04$ eventually. Also

~~~math
    E_F(w-f)\le n(u\ln2-V+O(\rho)),\qquad
    Z_y=\frac{E_F(w-f)+f}{n}\ll\Delta_y,\qquad
    \Delta_y\ge\rho .                                                \tag{5}
~~~

We keep $Z_y$ in the proof. Both (1) and (3) hold also with every $\Delta$ replaced by $Z$, adjusting the absolute constants.

The [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives, for every fixed $B>0$,

~~~math
         E_F(k)+f\ll_B n Z_y\qquad(1\le k\le nR^B).                  \tag{6}
~~~

Indeed up to $w-f$ use monotonicity of the excess. Above it the ratio of $\ln(k/f)$ to $\ln((w-f)/f)$ is bounded in terms of $B$.

## A single full relation

We prove (3) with $Z_y$. We have $\ln(1/V)\ll L$ by $V\ge H$ and the [degree estimate at the marked factor](four-powers-with-a-fixed-saving-and-the-threshold-for-fixed-exponents.md#passing-from-one-large-value-to-the-next), which gives $H\gg\rho^3$. For $V$ bounded below by a fixed positive constant the claim follows from $nZ_y\ge f\gg d$ and $d\asymp n/R$.

For sufficiently small $V$ put $J=\ln(1/V)$ and $k=\lfloor c d V^{-4/3}J\rfloor$ with $c>0$ a sufficiently small fixed constant. Then $k/d$ is large and $\ln(k/d)\asymp J$ once the upper cutoff on $V$ is sufficiently small after choosing $c$. The [fourth-root determinant bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applies to the entire multiple $F$ of $P$. Thus

~~~math
      f+E_F(k)+kV
          \gg d(k/d)^{1/4}\big(\ln(k/d)\big)^{3/4}
          \gg c^{1/4}d V^{-1/3}J .
~~~

The last constant can be taken independent of $c$ by the choice of the cutoff on $V$. Since $kV\le c d V^{-1/3}J$, absorb this term. Now $k\le nR^5$ by $V\gg\rho^3$. Apply (6) to get $R Z_y\gg V^{-1/3}J$, proving (3).

## Reoptimizing at a longer width

Use the common width $W=\lceil nR^3\rceil$. As in the [continuous choice of multiples](resultants-of-arbitrarily-many-matched-polynomials.md#choosing-multiples-by-the-continuous-functional), write $\mu_J$ for the sum of Poisson measures of the roots, folding $\alpha$ outside the unit disk to $1/\bar\alpha$ and retaining boundary atoms. Use the energy pairing $\langle\ ,\ \rangle$ with kernel $K(z)=-\ln|1-e^{2\pi i z}|$ on the unit circle. Its squared seminorm on real bounded densities is $\sum_{l\ge1}|\widehat v(l)|^2/l$. Put

~~~math
      \mathcal L_W(J)=\sup_{0\le v\le W,\ \int v=\deg J}
                  \big(\langle\mu_J,v\rangle-\|v\|^2/2\big).
~~~

By the [variational comparison (4)](resultants-of-arbitrarily-many-matched-polynomials.md#choosing-multiples-by-the-continuous-functional), this lies between $E_J(W-j)$ and $E_J(W-j)+j/2$ for $j=\deg J$ in the range here. Choose $G\mid F$ divisible by $P$ minimizing

~~~math
                    \mathcal L_W(G)+\tfrac34 R\deg G .
~~~

We have $\mathcal L_W(F)\ll n Z_y$ by (6). If $g=\deg G$, (4) and monotonicity give

~~~math
   (t-V)(f-g)
        \le E_G(w-g)-E_F(w-f)
        \le \mathcal L_W(G)
        \le \mathcal L_W(F)+\tfrac34 R(f-g).
~~~

It follows that $R(f-g)\ll nZ_y$ and $\mathcal L_W(G)\ll nZ_y$. For its optimizing density $\nu_y$ there is a number $\eta_y\ge0$ such that

~~~math
 \begin{gathered}
        K*\nu_y\le K*\mu_G+\eta_y,\qquad
        (W-g)\eta_y+\|\nu_y\|^2/2=\mathcal L_W(G),
        \\ \|\nu_y\|^2\ll n Z_y,\qquad \eta_y\ll Z_y/R^3 .
 \end{gathered}                                                       \tag{7}
~~~

For any monic irreducible $Q\mid G/P$ the [single-factor deletion estimate](resultants-of-arbitrarily-many-matched-polynomials.md#removing-one-extra-factor) still gives $\langle\nu_y,\mu_Q\rangle\le0$. In detail, smoothing $\mu_Q$ at radius $e^{-1/W}$ gives a signed error in pairings against densities bounded by $W$ of size $O(\deg Q)$, and the smoothed squared norm is at most $(\ln W+O(1))\deg Q$. By the same completion of the square there,

~~~math
 \tfrac34 R\deg Q\le\mathcal L_W(G/Q)-\mathcal L_W(G)
       \le-\langle\nu_y,\mu_Q\rangle+
                      (\tfrac12\ln W+\eta_y+O(1))\deg Q .
~~~

Since $\ln W=R+O(L)$ this proves the sign, even if $Q$ occurs repeatedly.

Consequently for any two inputs $y,z$ in the list with distinct marks,

~~~math
     \langle\nu_y,\nu_z\rangle
        \le 1.02D(V_y+V_z+\eta_y+\eta_z)
                      -\ln|\mathop{\mathrm{Res}}(P_y,P_z)| .         \tag{8}
~~~

Indeed replace $\nu_z$ by $\mu_{G_z}$ using (7) with penalty $g_y\eta_z$. Omit every copy of every factor shared with $G_y$ by the sign just proved. This leaves a polynomial $J$ still divisible by $P_z$ and coprime to $G_y$. Replacing $\nu_y$ by $\mu_{G_y}$ costs at most $g_z\eta_y$. Use the [folded distance bound (7)](resultants-of-arbitrarily-many-matched-polynomials.md#the-common-gram-matrix) for $G_y,J$, with $H(G_y)\le V_y$, $H(J)\le V_z$. The nonzero resultant contains that of the two marked polynomials as a divisor. This proves (8).

## Testing all prime exponents together

For every $q\in I$ let $\alpha$ be a root of $P_x$. Its power $\alpha^q$ has a minimal polynomial reducing to zero at $x^q$, of degree at most $1.02D$ and log measure at most $qH_x\le R/16$. By the [uniqueness and transfer calculation (4)](a-weighted-bound-for-the-abel-averages-at-prime-powers.md#one-polynomial-for-each-large-value) it is $P_{x^q}$. The degree remains $d_x$, since a drop would give degree at most $0.51D$. Thus $H_{x^q}=qH_x$ and all the marks are distinct. Frobenius on the elementary symmetric functions gives $P_{x^q}\equiv P_x\bmod q$, hence

~~~math
         \ln|\mathop{\mathrm{Res}}(P_x,P_{x^q})|\ge d_x\ln q .
~~~

Indeed $P_{x^q}(\alpha)$ is a multiple of $q$ in the algebraic integers, and its norm is nonzero. As $d_x\ge0.60D$, $q\ge2$ and $V_y<0.04$, equations (7)–(8) give

~~~math
           \langle\nu_x,\nu_{x^q}\rangle\le -cD\ln q                  \tag{9}
~~~

for an absolute $c>0$ at all sufficiently large $n$.

For a probability vector $b$ on any nonempty subset of $I$, put $v=\sum b_q\nu_{x^q}$. By (7) and (8), using the nonnegative log resultants between distinct powers,

~~~math
        \|v\|^2\ll D\left(R\sum_q Z_{x^q} b_q^2+
                           \sum_q V_{x^q} b_q+R^{-3}\right).
~~~

Pair with $\nu_x$ using (9) and Cauchy–Schwarz. The contribution $O(R Z_x R^{-3})$ is negligible since $Z_x\ll1$ and every $\ln q\ge\ln2$. Therefore

~~~math
   \left(\sum_q b_q\ln q\right)^2
        \le C R Z_x\left(R\sum_q Z_{x^q} b_q^2+
                                     \sum_q V_{x^q} b_q\right).       \tag{10}
~~~

For a fixed $T>0$ bound the left side below by $2T\sum b_q\ln q-T^2$. Take the indices where $2T\ln q-T^2-C R Z_x V_{x^q}>0$. If none exist we are done. Otherwise on just this set take $b_q=1/(S Z_{x^q})$ where $S$ is the sum of the reciprocals there. Then $\sum Z_{x^q} b_q^2=1/S$. Multiplying by $S$ proves (1) for $Z$. The replacement by $\Delta$ follows from (5), increasing the constants.

The same argument counts every prime exponent for which $P_{x^q}$ is known to be the minimal polynomial of $\alpha^q$ of unchanged degree. In particular fix $c=24/25$. On the [primes retained for the common lift (4)](the-polynomial-for-a-matching-and-its-powers.md#bounds-at-one-prime-and-along-one-list-of-powers), if $x$ admits a matching at $\lfloor cn/R\rfloor$ and has order at least $n$, one may take all prime exponents through the upper cutoff there for which $x^q$ has the same two properties. These properties imply $u\le1/20$ eventually. The marked polynomials agree with those used there by uniqueness, so the common lift gives exactly the required degree and power statement.

The estimate leaves open a uniform positive deficit at the original multiplier. In particular, a large total log measure in auxiliary factors can suppress terms in (1) even when the marked factor has small log measure.
