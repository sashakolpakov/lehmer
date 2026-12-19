# Sampling all integral numerators on a cycle with a short unused interval

An integer numerator of arbitrarily large height cannot make the sampled inverse of a small-measure unit small, provided its coefficients leave a suitable gap in the cycle. The needed gap can be a vanishing fraction of the period. This applies to ordinary real lifts before reduction modulo one. The gap for a recurrence is measured on its **integer errors**.

## The discrete estimate

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Put

~~~math
            d=\deg P,\qquad H=\ln M(P),\qquad U=H^{-1/3}.
~~~

Assume $H$ sufficiently small. There are absolute constants $A,C,c>0$ such that for every real $A\le T\le U^4$, integer period $q$ and integer polynomial $R$ with $P\nmid R$, writing $a=\deg R$, the conditions

~~~math
                a\le c dT\ln T,\qquad q-a\ge C dT
~~~

imply, simultaneously for every $|\omega|=1$ and $\zeta=\exp(2\pi i/q)$,

~~~math
 \boxed{\displaystyle
    \left(\frac1q\sum_{j=0}^{q-1}
       \left|\frac{R(\omega\zeta^j)}{P(\omega\zeta^j)}\right|^2
    \right)^{1/2}
    \ \ge\ |\mathrm{Res}(P,R)|^{1/d}\exp(cU\ln T).}                   \tag{1}
~~~

A sampled pole gives infinity. At $\omega=1$ there are no poles. For the same bound with the point $1$ deleted one may impose the conditions on $a+1$ and decrease $c$. Indeed apply (1) to $(X-1)R$, using $|P(1)|\ge1$ and $|X-1|\le2$ on the circle.

There is a useful range of the form $a\le(1-o(1))q$. For $v=q/d$ sufficiently large and $v\le c_0 U^4\ln U$, take $T=L v/\ln v$ with a sufficiently large absolute $L$ and sufficiently small absolute $c_0$. Then $T\le U^4$, $c dT\ln T\ge q$, and it suffices to leave $C_0 q/\ln v$ unused coefficients. The exponential in (1) is at least $\exp(c_1 U\ln v)$.

## Sampling with a bounded angular density

Use $e(t)=\exp(2\pi i t)$ and normalized Lebesgue measure on $\mathbb R/\mathbb Z$. Let $0\le \nu\le b$ be any measurable density with $b\ge1$. Write

~~~math
       V(t)=-\ln|1-e(t)|,\qquad W(t)=\exp((V*\nu)(t)).
~~~

We show that for every complex polynomial $R$ of degree $a$ and $q-a\ge 4$, uniformly in $\beta$,

~~~math
 \left|
   \left(\frac1q\sum_{j=0}^{q-1}
      |R(e(\beta+j/q)) W(\beta+j/q)|^2\right)^{1/2}
       -\|R(e(\cdot))W\|_2
 \right|
 \ \le\ \frac{C b}{q-a}\|R(e(\cdot))W\|_2.                           \tag{2}
~~~

Here the coefficient of $a$ in the denominator is exactly one. The proof uses an analytic function and the phase of its boundary values.

Define in the open disk

~~~math
       f(z)=\exp\left(-\int_0^1\log(1-ze(-t))\,\nu(t)\,dt\right)
~~~

with the logarithm zero at $z=0$. The exponent extends continuously to the closed disk. Indeed the logarithm kernel converges in $L^2$ on approaching the circle radially by its series with coefficients $-1/k$ for $k\ge1$. Convolution with $\nu$ gives uniform convergence. On the boundary $|f(e(x))|=W(x)$. Put $\eta=f/\bar f$ there. This function is Lipschitz with constant $O(b)$. To see it, the imaginary part of the boundary logarithm kernel is $\pi(x-1/2)$ for $0<x<1$, extended periodically. Its translate by $h$ differs in $L^1$ by at most $2\pi|h|$. Convolve with $\nu$ and use the Lipschitz bound for the complex exponential on imaginary arguments.

Let $`R^*(z)=z^a\overline{R(1/\bar z)}`$, $F=fR$ and $`G=fR^*`$. They have only nonnegative frequencies, have equal boundary norms and satisfy

~~~math
                 F(e(x))=e(ax)\eta(x)\overline{G(e(x))}.
~~~

For each integer $K\ge1$, there is a trigonometric polynomial $\eta_K$ of degree at most $K$ with $`\|\eta-\eta_K\|_\infty\le Cb/K`$. Indeed convolve with the normalized square of the Fejér kernel of degree $\lfloor K/2\rfloor$. On $[-1/2,1/2]$ this probability kernel is bounded by $C K(1+K|x|)^{-4}$ by the sine formula, hence has first absolute moment $O(1/K)$. The product with $\eta_K$ in place of $\eta$ has no frequency above $a+K$. Orthogonal projection therefore gives

~~~math
                    \|F_{>a+K}\|_2\le (Cb/K)\|F\|_2.                \tag{3}
~~~

The same tail bound, up to a constant, holds on the grid when $K\le q$. A block of $l$ consecutive frequencies has sampled norm at most $\sqrt{1+l/q}$ times its circle norm. This follows by grouping its coefficients modulo $q$, with the phases of the grid rotation included, and using Cauchy–Schwarz in each group. Split the tail into blocks $(a+2^jK,a+2^{j+1}K]$ and sum their estimates using

~~~math
              \sum_{j\ge0}2^{-j}\sqrt{1+2^jK/q}\ll1.
~~~

These blocks converge uniformly when summed, since a block also has supremum at most $\sqrt{2^j K}$ times its circle norm. This justifies sampling the series at every point. Finally take $K=\lfloor(q-a)/2\rfloor$. The part through $a+K$ has exactly equal grid and circle norms by orthogonality. Removing the two tails proves (2).

## The arithmetic lower bound

We use the [arithmetic estimate at the optimizing density](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density). At $n=\lfloor Td\rfloor$ that proof gives a density $0\le\nu\le b=n+d$ of mass $d$ and a number $\bar h\ge0$. With $`B=\int \nu(V*\nu)`$ one has

~~~math
 \begin{aligned}
   B&\gg dU\ln T,\qquad H+\bar h\ll B/(dT\ln T),
   \\ \ln|P(e(x))|&\le H+\bar h-(V*\nu)(x),
   \\ \int \nu(x)\ln|R(e(x))|\,dx
      &\ge \ln|\mathrm{Res}(P,R)|-a(H+\bar h).
 \end{aligned}                                                       \tag{4}
~~~

The potential bound holds pointwise by continuity off the zeros of $P$. The second and third lines allow us to replace the singular denominator by $W$ **before** sampling. In fact Jensen under the probability density $\nu/d$ and its upper bound $b/d$ give

~~~math
 e^{-H-\bar h}\|R W\|_2
 \ \ge\ \sqrt{d/b}\,|\mathrm{Res}(P,R)|^{1/d}
            \exp\left(\frac{B-(a+d)(H+\bar h)}d\right).
~~~

Choose $c$ sufficiently small and $A$ sufficiently large so that the numerator in the exponent is at least $B/2$. By (2) the sampled norm of $R W$ is at least half its continuous norm. The pointwise inequality in (4) makes the sampled norm of $R/P$ at least $e^{-H-\bar h}$ times that of $R W$. Absorb the factor $\tfrac12\sqrt{d/b}$ using $U$ sufficiently large. This proves (1).

## Integer errors on a shorter interval

Let $F$ be **any** monic integer multiple of $P$ with unit constant term. Write

~~~math
         m=\deg F,\qquad h=\ln M(F),\qquad u=h^{-1/3}.
~~~

Let $`d_*`$ be the least degree of any irreducible nontorsion factor of $F$. In particular $`d_*=d`$ if $F/P$ is cyclotomic. Assume $h$ sufficiently small. Take a prime $q$ with $q/m$ sufficiently large and

~~~math
                q\le c_2 d_* u^4\ln u.                               \tag{5}
~~~

Let $t$ be a real word of period $q$, nonconstant modulo one, with $P(S)t$ integral, where $`(St)_j=t_{j+1}`$. Suppose that the class of $t$ modulo integral and constant words has order divisible by some prime other than $q$. This is automatic if $q\nmid P(1)$, since $\det P(S)\equiv P(1)^q\bmod q$ by the identity $X^q-1=(X-1)^q$ in characteristic $q$. Then

~~~math
 \boxed{\begin{gathered}
      F(S)t\ \text{vanishes on at least}\ C_2 q/\ln(q/m)
                       \ \text{consecutive sites}
      \\ \Longrightarrow\qquad
      \ln\|t\|_2\ \ge\ c_4\max\{1,d_*u/m\}\ln(q/m).
 \end{gathered}}                                                     \tag{6}
~~~

The norm is the square root of the **sum** of squares over the period. There are no assumptions on the other factors of $F$ or on the sizes of the remaining errors. The constants are absolute. For $F=P$ the implication follows directly from (1), and the restrictions on primality and the order of the class can both be removed. Indeed the integer error polynomial rotated away from the gap cannot be divisible by $P$, since $P(S)$ is invertible and division would give an integral word.

### Cancelling before sampling

Identify the word $t$ with $\sum_{j=0}^{q-1}t_j X^{-j}$ modulo $X^q-1$, so $S$ acts by $X$. Rotate $t$ so that its integral error $F(S)t$ has an ordinary representative $R$ of degree at most $q-1-C_2 q/\ln(q/m)$. Write $t$ in these coordinates as $Y$. Then $P(S)t$ has an integral representative $Z$ and

~~~math
     R\equiv (F/P) Z\equiv F Y\pmod {X^q-1}.
~~~

In particular $F\nmid R$. Otherwise $Y$ would agree at every nontrivial $q$-th root with an integer polynomial, since $m<q-1$ and $\Phi_q$ is irreducible. This makes $t$ constant modulo one by Fourier inversion.

Divide $R,F$ by their monic gcd and denote the results by $A,D$.
At every nontrivial $q$-th root $z$,

~~~math
                  Y(z)=A(z)/D(z).
~~~

Thus $D(S)t$ is integral up to a constant. We cannot assume that $P$ survives cancellation. However $D$ has a nontorsion factor. Otherwise every factor is a cyclotomic polynomial $\Phi_l$ with $q\nmid l$ since $\deg D<q-1$. The operator $D(S)$ on words modulo constants has determinant $\prod_{j=1}^{q-1}D(\zeta^j)$ in the quotient lattice. Its absolute value is a power of $q$. Indeed each $1-X^l$ with $q\nmid l$ has product $q$ there, and $\Phi_l$ is an integral divisor of $X^l-1$. The adjugate on the quotient would then make the order of the class of $t$ a power of $q$, contrary to hypothesis.

### The volume at two widths

Put $r=\deg D$, so $`d_*\le r\le m`$, and $h_D=\ln M(D)\le h$. Write $E_D(k)$ for the log volume of the first $k$ coefficient shifts minus $kh_D$. Put

~~~math
        v=q/r,\qquad k=\lfloor Lq/\ln v\rfloor,\qquad b=k+r,
        \qquad N=\lfloor c_5 d_*u^4\ln u\rfloor ,
~~~

where $L$ is a sufficiently large absolute constant. Choose $c_5$ small and $c_2$ still smaller so $k\le q\le N$. We use the density in (4) for $D$ at width $k$. The [density construction and component estimates (4)–(6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) apply to any monic polynomial, including repeated roots. Thus, with $`B=\int \nu(V*\nu)`$ for this density of mass $r$,

~~~math
             E_D(k)\le k\bar h+B/2,\qquad
                  k\bar h\ll B/\ln(k/r).
~~~

The pointwise and resultant lines of (4) also apply, with $A,D,h_D$ in place of $R,P,H$. Their proofs use the folded distance inequality for each pair of roots, with multiplicities, and $\gcd(A,D)=1$.

First suppose $`r\le \delta d_* u`$ for a sufficiently small absolute $\delta>0$. The [fourth-root estimate for a multiple (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applied to the surviving nontorsion factor of degree $`d'\ge d_*`$ gives

~~~math
      r+E_D(N)+Nh_D
         \gg (d')^{3/4}N^{1/4}\ln^{3/4}(N/d')
         \gg c_5^{1/4} d_* u\ln u.
~~~

Here $`d'\le r\le d_* u`$ gives $\ln(N/d')\gg\ln u$. Absorb $`Nh_D\le c_5 d_*u\ln u`$ and $r$. By the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
       E_D(k)+r\gg E_D(N)\frac{\ln(k/r)}{\ln(N/r)}
                    \gg d_*u\ln v.
~~~

The last constant is independent of $\delta$ and $c_2$ after $c_5$ is fixed. This gives $`B\gg d_*u\ln v`$.

For $`r>\delta d_*u`$ we need the coefficient of the logarithm. For every $k$,

~~~math
                E_D(k)+kh_D\ \ge
                 \ \frac r2\ln\lfloor(k+r)/r\rfloor .                   \tag{7}
~~~

Indeed take the $r$ by $(k+r)$ integer matrix of the remainders of consecutive powers modulo $D$. Its first $r$ columns form the identity, and the integral kernel has the shifts of $D$ as basis by monic division. Its row volume therefore equals the shift volume, by complementary minors. Each full block of $r$ columns has determinant of modulus one by the unit constant term. The Gram matrix is a sum of the block Gram matrices and a positive semidefinite remainder. Concavity of log determinant on their average gives (7). It follows that

~~~math
             B\ge (1-o(1))r\ln v-O(kh_D),
~~~

as $q/m$ grows, since $\ln(k/r)=\ln v-O(\ln\ln v)$ for fixed $L$.

In both cases the height loss can be made arbitrarily small compared to the main term. Indeed $v/\ln v$ is increasing for $v>\mathrm e$, so

~~~math
     \frac{qh_D}{\ln v}\le
      \frac{c_2 d_*u\ln u}{\ln(c_2 d_*u^4\ln u/r)}
                      \ll c_2 \max\{r,d_*u\}.
~~~

For $`r\le d_*u`$ bound the denominator at $`r=d_*u`$. For larger $r$ use that $`r\ln(c_2d_*u^4\ln u/r)`$ increases up to the upper endpoint divided by $\mathrm e$. Thus by first fixing $\delta$ small and then $c_2$ small, for sufficiently large $q/m$ and $u$ we have

~~~math
    B\ge 0.95 r\ln v,\qquad B\gg d_*u\ln v,\qquad
                    (q+r)(h_D+\bar h)\le B/10 .                      \tag{8}
~~~

For the last bound take $L$ sufficiently large in the estimate of $k\bar h$, before imposing the lower cutoff on $q/m$.

### Removing the constant frequency

We may have $D(1)=0$. Apply (2) to $(X-1)A$ with $C_2$ sufficiently large compared to $L$. Its degree leaves at least $C_2 q/\ln(q/m)$ frequencies unused, which suffices since $b\ll Lq/\ln v$. The extra factor costs at most

~~~math
   (V*\nu)(0)\le
       \sqrt{B(1+\ln b)}+O(\sqrt r)=o(B).
~~~

Indeed split the Fourier series at $b$, using Cauchy–Schwarz with the energy through $b$, and $\sum_l|\widehat\nu_l|^2\le br$ above $b$. This series converges absolutely. The last estimate follows from (8), $b\le 2rv$ and $`r\ge d_*\to\infty`$. Bounded degree would leave just finitely many monic integer polynomials of bounded measure, by the elementary symmetric functions.

At the other frequencies the second line of (4) for $D$ bounds $e^{-h_D-\bar h}|(z-1)A(z)|W$ by $2|Y(z)|$. At $1$ the weighted numerator vanishes. Parseval, (2), and Jensen under $\nu/r$ now give

~~~math
 \ln(4\|t\|_2)
   \ge \frac{B-(q+r)(h_D+\bar h)-(V*\nu)(0)}r-\frac12\ln(b/r).
~~~

Here the resultant of $A,D$ is a nonzero integer. By (8) the right side is at least $c B/r$, since $\ln(b/r)\le \ln v+O(1)$. This proves (6).

The gap hypothesis in (6) is substantive. A period with small total squared norm might have integer errors distributed throughout the period. The estimate alone provides no bound independent of the degree for the ordinary binary rate.
