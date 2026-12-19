# Averaging all strides to bound the cyclotomic correction

A composite stride can miss the cyclotomic factors whose orders share a prime with it. One extra polynomial for each such prime covers the missing orders. At a prime $p$ the degree and determinant excess of this polynomial both decrease by a factor of order $p$. This permits another average at a shorter scale. The resulting recursion has a summable coefficient.

## The bound at the first crossing

Assume failure of uniform exponential growth and take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). At the original prime of bit length $n=2^j$ let $B$ be the binary sums on the first $n$ powers of the selected multiplier $y$. Use natural logs and put

~~~math
  S=\ln|B|,\qquad \rho=S/n,\qquad T=\ln(1/\rho),\qquad
  Q=2S-\ln|B+y^n\cdot B|.
~~~

Let $P$ be the minimal polynomial of the lifting unit $\beta$, $d=\deg P$ and $H=\ln M(P)\sim\rho$. Write

~~~math
       \Xi=d+Q\rho/T,\qquad
       \Omega=d+Q\rho/T+\sqrt{dQ\rho}.
~~~

Use the [cyclotomic congruence count (1)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement) and its notation. Thus $H_0$ counts points in the dual of the kernel of reduction from the auxiliary polynomial $J=PC$ to $P$, in the ball of radius $\sqrt{\deg C}$ for the dual of the induced Lewis metric. Write $m$ for the first positive $l$ with $f(l)=\ln|B+2^l\cdot B|-S\ge S/2$. Set $N=2m$ and let $A_N$ be the sum of $f(l)-lf(N)/N$ with weights $(1-1/N)^{l-1}/N$ for $1\le l<N$.

**Theorem.** With the same auxiliary polynomial from the short suffix as in the [dimension estimate (5)](the-dimension-cost-at-the-four-digit-crossing.md#enlarging-the-test-primes-in-the-volume-estimate),

~~~math
   \boxed{\displaystyle
   \ln H_0\ll\Omega,\qquad \deg C\ll\Omega/T,\qquad
      0\le A_N\ll\Omega.}                                              \tag{1}
~~~

In particular $\ln H_0=O(\Xi)$ holds if $Q\rho/d=O(1)$ or $Q\rho/d\gg T^2$. For all values the loss over $\Xi$ is at most a factor of order $\sqrt T$. The previous bound was $O(d+Q\rho+\sqrt{dQ\rho T})$.

The bound for $A_N$ uses only prime-field quantities if $d$ in $\Omega$ is replaced by

~~~math
     d_0=(n/8-S)/\ln b_0,\qquad
           b_0=\min\{b\ge2:\ln|bB|\ge n/8\},
~~~

where $bB$ denotes repeated addition. Indeed $d_0/d\to1$ by the [larger alphabet calibration](the-dimension-cost-at-the-four-digit-crossing.md#calibration-and-abel-average).

## The quantities at the suffix

For a monic polynomial $F$ write $D_t(F)$ for the log covolume of the fitting coefficient shifts in width $t$. Put

~~~math
      E_F(v)=D_{v+\deg F}(F)-v\ln M(F).
~~~

This is the excess for $v$ shifts. Use the [pair of equal minimizing codimensions](the-dimension-cost-at-the-four-digit-crossing.md#the-determinant-at-a-pair-of-equal-codimensions) at a suffix width $t$ between $W/2$ and $W$, $W=2\lceil Q\rho^{-9/8}\rceil$. The minimizing lattice consists of all fitting shifts of $J=PC$. Here $C$ is cyclotomic, allowing repetitions. Write $X=Q$, $h=\deg C$, $k=d+h$ and $Y=E_C(t)$. We use the bounds

~~~math
 \begin{aligned}
   &d\ll X\rho^{1/3}/T,\quad E_P(2n)\ll X,\quad k\ll XT^8,
       \quad D_t(PC)\le D_t(P),
   \\ &t=o(n),\quad X/t=o(H),\qquad
      \ln(t/k)\ge(9/8-o(1))T .
 \end{aligned}                                                       \tag{2}
~~~

The first line comes from the degree estimate and the trial with $P$. The second follows from the width and $Q\ll n\rho/j$ with $j\gg\rho^{-1/3}$. If $h=0$ the count $H_0$ is one and the conclusion follows directly from the [Abel formula (3)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement). Hence suppose $h>0$.

For a small fixed absolute $c>0$ take

~~~math
       R=c\min\left\{T/H,\sqrt{X/(dH)}\right\},
       \qquad b=\lfloor(t-k)/R\rfloor,\qquad v=t-k-b .
~~~

Thus $(2/3-o(1))T\le\ln R\le(1+o(1))T$. In particular $\ln(b/h)\gg\ln(t/h)$. By the [disjoint block and width bounds](the-dimension-cost-at-the-four-digit-crossing.md#the-determinant-at-a-pair-of-equal-codimensions),

~~~math
                Y\gg hT,\qquad E_C(b)\gg Y.                            \tag{3}
~~~

These comparisons have absolute constants for any fixed $0<c\le1$ once $T$ is sufficiently large.

## Pairing with the powered densities

Use the kernel $V(x)=-\ln|2\sin\pi x|$ on the circle in turns, the bilinear form $`\mathcal B(\lambda,\mu)=\int(V*\lambda)\,d\mu`$ and the energy $\mathcal E(\lambda)=\mathcal B(\lambda,\lambda)$. Write $\mu_F$ for the sum of the Poisson measures at the roots of $F$, with moduli folded into the disk and point masses for roots on the circle. Use the [optimizer (6)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) $\nu$ for $P$ at $v$ shifts. Its mass is $d$ and its potential satisfies

~~~math
                  V*\nu\le V*\mu_P+\delta,\qquad \delta\ll X/t.
~~~

Denote the pushforward by multiplication by an integer $s\ge1$ on the circle by $\nu_s$. For all $s\le R^{5/4}$, and distinct $s,s'$ in this range,

~~~math
 \begin{aligned}
 V*\nu_s&\le V*\mu_{P_s}+s\delta,\qquad
      \mathcal E(\nu_s)\ll X,
 \\ \mathcal B(\nu_s,\nu_{s'})&\le C_1 d(s+s')H .
 \end{aligned}                                                       \tag{4}
~~~

Here $P_s$ has the $`s`$th powers of the roots of $P$ as roots. Indeed $R^{5/4}\le e^{13T/10}$ eventually, so [degree preservation (5)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) holds throughout. Distinct powers give coprime polynomials by their different heights. The [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) and [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
              E_{P_s}(t)\le E_P(2st)+dsH\ll X .
~~~

In fact $\ln(n/d)\gg T$ and $dsH\ll X\rho^{1/30}/T$. The potential inequality follows by summing over the preimages. Testing the variational formula for $P_s$ with $\nu_s$ gives $\mathcal E(\nu_s)\ll E_{P_s}(v)+d+ds\delta\ll X$. The last line in (4) follows by applying the two potential bounds and the integral resultant inequality as in [the powered energy calculation](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides).

For an arbitrary cyclotomic product $A$ with $h_A=\deg A\le h$, put $Y_A=E_A(t)$ and

~~~math
                   L_s(A)=-\mathcal B(\nu_s,\mu_A).
~~~

All three quantities vanish for the constant product. If $\mathcal I$ consists of $r$ distinct indices at most $U\le R^{5/4}$, then

~~~math
 \frac1r\sum_{i\in\mathcal I} L_i(A)
    \le O\left(\sqrt{Y_A(X/r+dUH)}+dY_A/t\right).                      \tag{5}
~~~

Indeed the average density has energy $O(X/r+dUH)$. Replace $\mu_A$ by the optimizing density at $t$. Its energy is $O(Y_A)$ and the potential comparison costs $O(dY_A/t)$ since $Y_A\gg h_A T$ for nonconstant $A$. Apply Cauchy–Schwarz in Fourier energy. Also, for any cyclotomic product $F$,

~~~math
                   \mathcal B(\nu_s,\mu_F)\le s(H+\delta)\deg F .
~~~

This follows by testing the potential in (4) against $\mu_F$ and using the nonzero integral resultant with $P_s$.

## Correcting a composite stride

Write $A=\prod_l\Phi_l^{m_l}$. For a prime $p\ge5$ define $`A'_p=\prod_l\Phi_l^{m_{pl}}`$. The [interior powered layers](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part) give, for $p\le R$,

~~~math
                   h_{A'_p}\le h_A/(p-1),\qquad
                   Y_{A'_p}\ll Y_A/p .                               \tag{6}
~~~

Indeed the second through the penultimate layers all equal $`A'_p`$. Thus $`(p-2)E_{A'_p}(t)\le E_A(2pt)\ll Y_A`$ by interleaving and width comparison, since $\ln(t/h_A)\gg T\gg\ln p$ for nonconstant $A$.

Take a positive integer $q$ with all prime factors at least five and $q\le R$, $sq\le R^{5/4}$. The key divisibility is

~~~math
             A(Z)\ \mid\ A(Z^q)\prod_{p\mid q} A'_p(Z^p),             \tag{7}
~~~

where $p$ runs over the distinct prime divisors. A root of order coprime to $q$ is covered with its full multiplicity by the first factor on the right. Every other root is covered by the factor for any prime dividing both its order and $q$. That factor uses only the stride $p$. The quotient is cyclotomic of degree $O(qh_A)$ by (6). Since the potential for $A(Z^q)$ is the potential for $A$ at the multiplied angle, the quotient bound after (5) gives

~~~math
           L_s(A)\le L_{sq}(A)+\sum_{p\mid q} L_{sp}(A'_p)
                                      +O(sqh_A H).                    \tag{8}
~~~

## A contracting recursion

For $1\le s\le R^{5/4}$ put

~~~math
 R_s=R/s^{4/5},\qquad
 \Psi_s(A)=\sqrt{Y_A(X/R_s+dsR_sH)}+sR_s h_A H+dY_A/t .
~~~

In particular $R_s\ge1$ and $sR_s\le R^{5/4}$. We claim, with one absolute constant $K$,

~~~math
                          L_s(A)\le K\Psi_s(A).                       \tag{9}
~~~

The factor $4/5$ leaves room in both (4) and the following bound. For every prime $5\le p\le R_s$, formula (6) gives

~~~math
                     \Psi_{sp}(A'_p)\le C_0 p^{-1/10}\Psi_s(A)
~~~

with $C_0$ absolute. Inside the square root the diagonal term decreases by a factor $O(p^{-1/5})$ and the other term by $O(p^{-4/5})$. Outside the square root the factors are $O(p^{-4/5})$ and $O(p^{-1})$.

Fix a sufficiently large absolute integer $P_0$ and let $M$ be the product of all primes at most $P_0$. For $R_s\le M^2$, (5) with the single index $s$ proves (9) with a constant depending only on $P_0$. Otherwise average (8) over

~~~math
                      1\le q\le R_s,\qquad q\equiv1\bmod M .
~~~

The number of choices is at least $R_s/(2M)$. For $P_0<p\le\sqrt{R_s}$ the probability of $p\mid q$ is at most $1/p+2M/R_s\le3/p$, by counting a residue in the progression. Each $q$ has at most one prime divisor larger than $\sqrt{R_s}$. Thus

~~~math
     C_0\,\mathbb E_q\sum_{p\mid q}p^{-1/10}
        \le C_0\left(3\sum_{u>P_0}u^{-11/10}+M^{-1/10}\right)
        \le 1/2
~~~

by the choice of $P_0$. This progression has fixed positive density among the integers.

Now prove (9) by descending induction on $s$. The average of the first term in (8) is bounded above by $C_M\Psi_s(A)$ by (5), since all $sq$ are distinct. The final error has the same bound. The average sum of corrections is at most $K\Psi_s(A)/2$ by the induction hypothesis and the preceding inequality. Increasing $K$ once proves (9) at every index. In particular,

~~~math
       \mathcal B(\nu,\mu_C)\ge
              -O\left(\sqrt{Y(X/R+dRH)}+RhH+dY/t\right).             \tag{10}
~~~

All constants here are absolute, independent of the small fixed $c$ in $R$.

## Returning to the word

Use the [variational comparison (10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#comparing-the-two-determinants-at-the-same-width) with the optimizer $\nu$ at $v$ and the optimizer for $C$ at $b$. Their sum is admissible at $t-k=v+b$. It gives

~~~math
 E_{PC}(t-k)\ge E_P(v)+E_C(b)+\mathcal B(\nu,\mu_C)-h\delta-k/2 .
~~~

By concavity $E_P(t-d)-E_P(v)\ll X(h+b)/t$. The linear terms in the log covolumes differ by $hH$. Hence (3) and (10) imply

~~~math
 D_t(PC)\ge D_t(P)+c_1Y
       -O\left(d+X/R+\sqrt{Y(X/R+dRH)}+RhH\right)
~~~

for an absolute $c_1>0$. Here $h=o(Y)$, $X/t=o(H)$ and $dY/t=o(Y)$. The term $RhH\le chT$ is absorbed using (3) by choosing $c$ sufficiently small. Absorb the square root by the arithmetic-geometric mean inequality. We obtain

~~~math
    D_t(PC)\ge D_t(P)+c_2Y-O(d+X/R+dRH)
              \ge D_t(P)+c_2Y-O(\Omega)                              \tag{11}
~~~

for an absolute $c_2>0$, by the choice of $R$. The trial in (2) gives $Y\ll\Omega$, hence $h\ll\Omega/T$.

For completeness write $V_n(P)$ for the log volume of the image of $[-1/2,1/2]^n$ in the power basis modulo $P$, and $S_b(P)$ for the log count of remainders of words with digits zero through $b$ in this integral basis. In particular $S_1(P)=S$ by the lift. The [suffix and prefix estimates](the-dimension-cost-at-the-four-digit-crossing.md#retaining-the-suffix-polynomial) before determinant replacement give

~~~math
              S\ge V_n(P)+D_t(PC)-D_t(P)-O(\Xi)
                 \ge V_n(P)-O(\Omega).
~~~

Indeed the negative log largest atom on the suffix is at least $D_t(PC)-O(\Xi)$ for the independent bit laws used in [prefix rounding](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#completing-the-word-with-ordinary-digits), which subtracts $D_t(P)$ from the projected log volume and adds the suffix entropy. The original dimension bounds already give the $O(\Xi)$ error for both short codimensions.

The [native threshold formula (9)](the-dimension-cost-at-the-four-digit-crossing.md#a-lattice-retaining-the-extra-dimensions) gives for every positive integer $b$,

~~~math
            S_b(P)=S+d\ln b+\sum_i\min(\gamma_i,\ln b)+O(\Xi).
~~~

Here $b$ is a new digit bound, independent of the auxiliary width used above. By the [cell estimate](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection), $S_b(P)\le V_n(P)+d\ln(b+1)$. Take $b$ larger than all $e^{\gamma_i}$ to obtain

~~~math
          \sum_i\gamma_i\le V_n(P)-S+O(\Xi)\ll\Omega .
~~~

This uses the integral reading, so arbitrarily large digits are permitted. The [dual count identity (5)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#the-two-parts-of-the-lattice-calculation) gives $\ln H_0=\sum_i\gamma_i+O(h)$. The Abel estimate now follows from [the cancellation at the crossing](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#cancellation-at-the-first-crossing) and [nonnegativity](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#one-finite-inequality).

The remaining loss in (11) is largest relative to $\Xi$ around $Q\rho/d=T$. There the terms $X/R$ from the diagonal and $dRH$ from pairs of distinct powers are of the same order at the chosen scale. The argument gives no uniform $O(\Xi)$ estimate in this middle range and leaves uniform exponential growth open.
