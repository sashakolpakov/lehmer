# Signed overlap on the surviving angular prime bands

The [two lower bounds on the surviving frequencies](iteration-of-the-angular-prime-averages.md#what-is-forced-on-the-surviving-bands) controlled two separate norms. Here one common polynomial gives a **negative scalar product** on the high frequencies, simultaneously for every prime in the test. Its construction uses the initial folded moments and adds only cyclotomic factors. The prime columns are unchanged.

For a list of primes of size $t$, we can also delete the centers divisible by any prime on the list, with an explicit bound on the number of primes that lose the sign. For example, take $J=\ln d$, $L=\ln J$ and all primes between $J^2/L$ and $4J^2/L$. Then either the log measure is $\gg L^4/J^3$, or all but an $O(1/L)$ fraction have the required negative overlap on these distinct frequencies. The first alternative would improve the usual degree bound by a factor $L$. We prove the alternative and a criterion using averages over the bands.

## One polynomial for all the tests

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$ of sufficiently large degree $d$ with no quotient of distinct conjugates a root of unity. Put $H=\ln M(P)$. Assume $H\le1$. For each monic real polynomial $F$ write

~~~math
    s_n(F)=\sum_{F(z)=0}x_z^n,\qquad
     x_z=\begin{cases}z&|z|\le1,\\1/\bar z&|z|>1,\end{cases}
    \qquad a_n=\frac{s_n(P)}{\sqrt{dn}},\qquad
          v_p(n)=\frac{s_{pn}(P)}{\sqrt{dn}},
~~~

counting multiplicities. The moments here are real. Use absolute constants $\delta,c>0$, with $\delta$ sufficiently small, and put

~~~math
     Y=2^{\lfloor\delta\log_2 d\rfloor},\qquad
      k=\lceil 16d/L\rceil,\qquad
      J^2/L^2\le X\le J^3 .
~~~

Use the [minorant weights](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients)

~~~math
      w_n(k)=n\int_0^1\frac{r^{n-1}-r^{2k-n-1}}{(1+r^k)^2}\,dr
               \qquad(1\le n\lt k).
~~~

**Theorem 1.** There is a monic integer polynomial $A=P D$ with $D$ a product of cyclotomic polynomials, allowing repetitions, such that

~~~math
  \begin{gathered}
       \ln M(A)=H,\qquad \deg D\ll d^{19/32},\qquad
                        z_n=\frac{s_n(A)}{\sqrt{dn}},
       \\ \sum_{n\lt Y}|z_n|^2\ll d^{-3/4},\qquad
                    \sum_{n\lt k}|z_n|^2\ll J .
  \end{gathered}                                                       \tag{1}
~~~

The choice of $D$ uses only $d$ and the $s_n(P)$ for $n\lt Y$. For **every** $X$ in the stated range with $XH\le L/128$, and every prime $p\in[X,4X]$,

~~~math
        \boxed{\displaystyle
               \sum_{Y\le n\lt k} w_n(k) z_n v_p(n)
                                        \le -3L/2 .}                 \tag{2}
~~~

Now take any nonempty set $\mathcal Q$ of $t$ primes in this interval. Let $I(\mathcal Q)$ consist of the centers $Y\le n\lt k$ divisible by none of them. If also $tJH\le c L^2$, then

~~~math
 \boxed{\displaystyle
  \#\left\{p\in\mathcal Q:
       \sum_{n\in I(\mathcal Q)}w_n(k) z_n v_p(n)>-L\right\}
                       \ll \frac{t J^2}{XL^2} .}                      \tag{3}
~~~

Under the same two restrictions on $XH$ and $tJH$, the **mean** of the scalar products in (3) is at most $-L$ if $X\ge C J^2/L^2$ for a sufficiently large absolute $C$. The indices $pn$ in this test are all distinct across the primes and centers.

For a singleton $`\mathcal Q=\{p\}`$ the extra hypothesis on $tJH$ follows from $XH\le L/128$ for large $d$. Thus at $X=CJ^2/L^2$, enlarging $C$ if necessary, a single failure of the sign test on $p\nmid n$ would give $H\gg L^3/J^2$. For the entire interval at this $X$, failure of the **mean** bound would give $H\gg L^5/J^3$ since $t\asymp X/L$. At $X=J^2/L$ the same prime count gives the alternative in the introduction from (3). The proof does not exhibit such failures.

## Building the cyclotomic factors

Let $Q=\lfloor d^{1/32}\rfloor$. Write $c_q(n)$ for the Ramanujan sum over the primitive $`q`$th roots, $\phi$ for Euler's totient, and form the real matrices

~~~math
   U=\left(\frac{c_q(n)}{\sqrt{\phi(q)n}}\right)_{q\le Q^3,\ n\lt k},
         \qquad
   V=\left(\frac{c_q(n)}{\sqrt{\phi(q)n}}\right)_{q\le Q,\ n\lt Y}.
~~~

Indices start at one. We have

~~~math
      \|U\|_{\rm op}^2\ll J,\qquad
                  V^{\mathsf T}V\ \succeq\ c_1 J\,\mathrm{Id}           \tag{4}
~~~

by [the upper estimate (6)](iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound) and [the lower estimate (7)](iteration-of-the-angular-prime-averages.md#the-lower-bound-on-the-low-frequencies). Here $k-1\ge Q^6$ and $\delta$ is chosen so that $Y\le Q^{c_2}$ as required there. Also $\sum_{n\lt k}|a_n|^2\ll J$ by [the diagonal bound (5)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs). For the column $a_{\lt Y}$ of initial entries take

~~~math
             b=-V(V^{\mathsf T}V)^{-1}a_{\lt Y}.
~~~

Then $V^{\mathsf T} b=-a_{\lt Y}$ and $`\|b\|^2\ll1`$.

Convert this signed solution to a nonnegative column $f$ on $q\le Q^3$. Put $f_q=\max(b_q,0)$ on $q\le Q$. For $q\le Q$ and $Q\lt r\le Q^2$ prime put

~~~math
     f_{qr}=\frac{\max(-b_q,0)}{\sqrt{r-1}\,Z},
          \qquad Z=\sum_{Q\lt r\le Q^2,\ r\ {\rm prime}}\frac1{r-1}\gg1 ,
~~~

and take zero elsewhere. As in the [sign reversal by one more prime](iteration-of-the-angular-prime-averages.md#reversing-the-negative-coordinates-by-one-more-prime), these rows are distinct and $c_{qr}(n)=-c_q(n)$ on $n\lt Y$. Thus $`\|f\|^2\ll1`$ and $U^{\mathsf T} f$ equals $-a$ there.

Round $f_q\sqrt{d/\phi(q)}$ to the nearest integer $m_q$ with ties rounded down, and set

~~~math
       D=\prod_{q\le Q^3}\Phi_q^{m_q},\qquad
        f'_q=m_q\sqrt{\phi(q)/d}.
~~~

Since $\sum_{q\le Q^3}\phi(q)\le Q^6$, we have $`\|f'-f\|^2\le Q^6/d`$ and

~~~math
       \deg D=\sqrt d\sum_q f'_q\sqrt{\phi(q)}
                      \ll\sqrt d\, Q^3 .
~~~

The new column is exactly $z=a+U^{\mathsf T} f'$. The initial squared norm is $O(JQ^6/d)=O(d^{-3/4})$ by (4). This proves (1).

### The cost of multiples for the same choice of factors

Uniformly in the list $\mathcal Q$, let $E$ denote the integers divisible by at least one prime on the list, and put $\gamma=\sum_{p\in\mathcal Q}1/p\le t/X$. Restrict notation such as $z_E$ to the index range of the relevant column. When $XH\le L/128$,

~~~math
                         \|z_E\|^2\ll J\gamma .                        \tag{5}
~~~

Indeed $`\|a_E\|^2\le\sum_{p\in\mathcal Q}\|v_p\|^2/p\ll J\gamma`$ by the [diagonal estimate (7)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs). Here and for the sum of prime columns below, the cited proof of (7) applies unchanged down to $X=J^2/L^2$. It uses only the discriminant and resultant upper bounds (5) there, $XH\le L/128$, and $t\le4J^3$. We must retain the bound after cancelling low frequencies, since $D$ was chosen before $\mathcal Q$.

In $U$ each of the two rectangular parts with one index in $E$ and the other outside $E$ has squared operator norm $O(J\gamma)$. For the columns divisible by a given $p$ and the rows prime to $p$, use $c_q(pn)=c_q(n)$, giving a factor $1/\sqrt p$ in operator norm after restriction. For rows divisible by $p$ and columns prime to $p$, the rows divisible by $p^2$ vanish. A row $pr$ with $p\nmid r$ is $-1/\sqrt{p-1}$ times row $r$ on these columns. Sum the squared bounds over disjoint parts by assigning each multiple to one of its prime divisors from the list. The bounds also apply to $V$.

Consequently the off-diagonal block of $M=V^{\mathsf T}V$ for the index sets $E,E^c$ has norm $O(J\sqrt\gamma)$. Write $h=M^{-1}a_{\lt Y}$. Then $`\|h\|\ll1/\sqrt J`$ and by the $E$ rows of $Mh=a_{\lt Y}$,

~~~math
         c_1 J\|h_E\|
             \le \|a_E\|+O(J\sqrt\gamma)\|h\|
             \ll\sqrt{J\gamma}
~~~

using the lower bound in (4) for the principal block. Hence $`\|b_E\|\ll\sqrt\gamma`$ by the rectangular bounds for $V$. The additional prime $r$ in the construction of $f$ is larger than every eligible $p$. This gives $`\|f_E\|\ll\sqrt\gamma`$ and the rounding error is smaller, since $\gamma\ge 1/(4J^3)$. Applying the rectangular bounds once more to $U^{\mathsf T} f'$ proves (5).

## The signed pairing

Let $P_p$ be the minimal polynomial of $\alpha^p$. Our hypotheses give degree $d$ and log measure $pH$. The product $A$ is coprime to $P_p$, since the nontorsion factors have different log measures. Frobenius gives $P_p\equiv P\pmod p$, so $|\mathrm{Res}(P,P_p)|\ge p^d$ by taking the norm of $P_p(\alpha)$. The extra resultant with $D$ is a nonzero integer. Apply [the two-polynomial minorant (2)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) to $A,P_p$, with the normalization $d$ in both columns. This gives

~~~math
  \sum_{n\lt k}w_n(k)z_n v_p(n)
      \le H+\frac{\deg A}d pH+\frac{(\deg A)\ln2}{k}-\ln p .
~~~

Here $pH\le L/32$, $\deg A/d=1+o(1)$ and $\ln p\ge(2-o(1))L$. The deleted part below $Y$ costs $O(d^{-3/8}\sqrt J)$ by (1) and the diagonal bound. This proves (2).

Let $\mathcal S$ be the set counted in (3), with $s=|\mathcal S|>0$. For every member the omitted multiples contribute at most $-L/2$ in (2). Thus by (5) and the [long-cutoff norm estimate (7)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs),

~~~math
         s^2 L^2\ll J\gamma\left\|\sum_{p\in\mathcal S}v_p\right\|^2
              \ll \frac{tJ}{X}(sJ+s^2 XH).
~~~

The last term can be absorbed when $tJH\le c L^2$. This proves (3). The same argument works with $\mathcal S=\mathcal Q$ if the mean scalar product exceeds $-L$, giving a contradiction for $X\ge C J^2/L^2$.

## A directional test on the high bands

For each $X$ take the whole prime list $\mathcal P$ in $[X,4X]$, of size $b\asymp X/L$. Use the [angular bands](prime-dilations-in-a-band-of-angular-frequencies.md#the-matrices-and-the-gain-in-the-degree-bound) restricted to $Y\le n\lt k$. Thus each band fixes the part of $n$ supported on $\mathcal P$ and a dyadic interval for the remaining factor. For each nonempty band $I$ define

~~~math
   \begin{aligned}
      W_I&=\sum_{n\in I}\frac1n+\frac1b\sum_{n\in I,p\in\mathcal P}|v_p(n)|^2,
      \\ C_I&=\left(-\sum_{n\in I}w_n(k)z_n\sum_{p\in\mathcal P}v_p(n)\right)_+,
      \\ D_X(\mathcal I)&=\frac1J\sum_{I\in\mathcal I}\frac{C_I^2}{b W_I}.
   \end{aligned}
~~~

Write $D_0$ for the maximum of one and $D_X$ on bands prime to the whole list, over $J^2/L\le X\le J^2$. Write $D_1$ for the analogous maximum using all bands, over $J^2/L\le X\le J^3$. Integers $X$ suffice.

**Theorem 2.** With absolute constants,

~~~math
       \boxed{\displaystyle
          H\gg\max\left\{\frac{L^3}{J^3},
                        \frac{L^4}{J^3D_0},\frac{L^2}{J^2D_1}\right\}.}  \tag{6}
~~~

Indeed the first term follows from the [ordinary angular bound (11)](prime-dilations-in-a-band-of-angular-frequencies.md#turning-localization-into-a-lower-bound-on-the-measure). Whenever $XH\le L/128$, summing (2) gives $\sum_I C_I\ge bL$ on all bands. The same holds on just the bands prime to the list if $XH\le c_2 L^3/J$ for a sufficiently small $c_2$ by the mean bound in Theorem 1. In either case $\sum_I W_I\ll J$, so Cauchy–Schwarz yields

~~~math
              b^2 L^2\le bJ D_X(\mathcal I)\sum_I W_I
                          \ll bJ^2 D_X(\mathcal I).
~~~

Hence $D_X(\mathcal I)\gg XL/J^2$. Taking respectively $X=\lfloor c_3 L^3/(JH)\rfloor$ and $X=\lfloor c_3 L/H\rfloor$ with sufficiently small $c_3$ gives the last two bounds of (6). The first term ensures the upper endpoints and a choice below $J^2/L$ gives the relevant bound immediately.

Only the **negative component along one explicit direction** is tested. With $`R_I=\|(\sum_p v_p)_I\|^2/(bW_I)`$ denoting the squared ratio from the earlier criterion on the restricted band, Cauchy–Schwarz gives

~~~math
           D_X(\mathcal I)\le\frac1J
                  \sum_{I\in\mathcal I} \|z_I\|^2 R_I .
~~~

By (1) the total weighting is bounded, and by (5) the weight of bands meeting the active prime divisors is $O(1/L)$ whenever $XH\le L/128$. The upper bound $D_0=o(L)$ would give an unbounded improvement on the first term in (6). We do not have that upper estimate. The center polynomial in (2)–(3) includes the prescribed cyclotomic factors, so these results also leave open the corresponding high-frequency sign assertion with $P$ alone.
