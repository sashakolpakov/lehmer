# A single-frequency lower bound on the variance of representation counts

## A test in a prime cycle

Take any prime $p$, any $`x\in\mathbb F_p^\times`$ and any $n\ge1$. Use independent fair bits $`B_j`$ to form

~~~math
  Y=\sum_{0\le j\lt n} B_j x^j,\qquad
  R(y)=2^n\Pr(Y=y),\qquad V=\mathop{\mathrm{Var}}(\ln R(Y)).
~~~

Thus each representation has equal sampling weight. Write $\mathsf H$ for Shannon entropy and $\mathsf I$ for mutual information in nats. The average information supplied by the reading about a single digit is

~~~math
  U=\frac1n\sum_{i=0}^{n-1} u_i,\qquad
  u_i=\mathsf I(B_i;Y)=\mathsf H(Y)-\mathsf H(Y-B_i x^i).
~~~

At frequency $`a\in\mathbb F_p`$ let $`t_k(a)`$ be $\pi$ times the centered representative of $`a x^k`$ divided by $p$, for signed integers $k$. Either choice at a tie works. Define

~~~math
  B(a)=|\sin t_0(a)|\prod_{|k|\lt n}\cos t_k(a),
  \qquad L(a)=\sum_{0\lt |k|\lt n}\sin^2 t_k(a).
~~~

Then

~~~math
 \boxed{\displaystyle
    \max_{a\in\mathbb F_p}\frac{(B(a)-U)_+^2}{1+L(a)}
                \ \le\ \frac Vn\ \le\ U .}                          \tag{1}
~~~

For any probability weights $\nu$ on the frequencies this gives

~~~math
    \sum_a\nu(a)B(a)\le U+
            \sqrt{\frac Vn\left(1+\sum_a\nu(a)L(a)\right)} .         \tag{2}
~~~

One may replace $U$ on the right in (2) and throughout (1) by any upper bound for it. For example, for any divisor $s\ge2$ of $n$,

~~~math
    U\le\frac{s}{n(s-1)}
         \left(\mathsf H(Y)-\mathsf H\left(
               \sum_{j=0}^{n/s-1}B_j x^{sj}\right)\right).           \tag{3}
~~~

Below we also give a simultaneous test with signed weights, which accounts for correlations between frequencies. The proof applies to any additive group of readings with commuting generators.

## Splitting the variance among sites

In an abelian group put $`Y=\sum_{j=0}^{n-1}B_j a_j`$, now with arbitrary $`a_j`$. Use the same definitions of $`R,V,u_i,U`$ with these generators. Set $`X_j=2B_j-1`$, $`\mu=\mathop{\mathrm{law}}(Y)`$ and

~~~math
    I=-\ln \mu(Y)=n\ln2-\ln R(Y),\qquad b_i=\mathbb E[X_i\mid Y].
~~~

Define $\phi,d$ by

~~~math
 \begin{aligned}
  \phi(b)&=\tfrac12((1+b)\ln(1+b)+(1-b)\ln(1-b)),
  \\ d(b)&=\tfrac12((1+b)\ln(1+b)-(1-b)\ln(1-b)).
 \end{aligned}
~~~

Take $0\ln0=0$ and analogous endpoint values by continuity. The conditional probabilities of the signs are $`(1\pm b_i)/2`$. Thus $`u_i=\mathbb E\phi(b_i)`$. If $`I_{-i}`$ is the information of the sum with bit $i$ deleted, Bayes' formula on the realized points gives

~~~math
              I=I_{-i}+\ln(1+X_i b_i).                              \tag{4}
~~~

For real functions of the signs use the orthonormal Walsh basis $`X_A=\prod_{j\in A} X_j`$ and put

~~~math
   \widehat f(A)=\mathbb E[fX_A],\qquad
   \mathcal D(f)=\sum_A |A|\widehat f(A)^2,\qquad
   V_i=\sum_{A\ni i}\frac{\widehat I(A)^2}{|A|}.
~~~

In particular $`\sum_i V_i=V`$. If a test $G$ has conditional mean zero given all signs except $`X_i`$, only sets containing $i$ contribute to its expansion. Cauchy gives

~~~math
           |\mathbb E[IG]|\le\sqrt{V_i\mathcal D(G)}.                \tag{5}
~~~

For the upper bound use the symmetry under changing all signs. This replaces $Y$ by $`\sum_j a_j-Y`$, preserving its probability. The odd Walsh levels of $I$ vanish. Hence

~~~math
   2V\le\mathcal D(I)
        =\sum_i\mathbb E\mathop{\mathrm{Var}}(I\mid (X_j)_{j\ne i})
        \le\sum_i\mathbb E\ln^2(1+X_i b_i)
        \le2\sum_i u_i.                                              \tag{6}
~~~

The equality counts a Fourier square once at each site in its support, and the next step uses (4). For the last inequality, the even function

~~~math
  2\phi(b)-\tfrac12((1+b)\ln^2(1+b)+(1-b)\ln^2(1-b))
~~~

vanishes at zero and has derivative $`-\tfrac12\ln((1+b)/(1-b))\ln(1-b^2)\ge0`$ for $0\le b\lt1$. This improves the [binary variance bound](../2026-12-17/varentropy-and-support-size-for-sums-of-independent-binary-choices.md#variance-of-the-information) by the factor two from parity.

## Pairing the information with a character

For a character $\chi$ choose $`t_j\in[-\pi/2,\pi/2]`$ so that $`\chi(a_j)=e^{2\mathrm i t_j}`$. Set

~~~math
  T=\sum_j t_j X_j,\qquad C_\chi=\prod_j\cos t_j,\qquad
  G_{i,\chi}=X_i\sin(T-t_i X_i).
~~~

The phase $`e^{\mathrm iT}=e^{-\mathrm i\sum_j t_j}\chi(Y)`$ is determined by $Y$. The test satisfies the hypothesis of (5). We claim

~~~math
     \boxed{\big|\mathbb E[I G_{i,\chi}]-C_\chi\sin t_i\big|
                      \le u_i.}                                      \tag{7}
~~~

Indeed the term $`I_{-i}`$ in (4) pairs to zero. Expand the test as $`X_i\cos t_i\sin T-\sin t_i\cos T`$ and condition on $Y$. This gives

~~~math
   \mathbb E[I G_{i,\chi}]
       =\cos t_i\,\mathbb E[\sin T\,d(b_i)]
          -\sin t_i\,\mathbb E[\cos T\,\phi(b_i)].
~~~

Replacing $`d(b_i)`$ by $`b_i`$ and omitting the last term gives exactly $`C_\chi\sin t_i`$, since $`\mathbb E[b_i\sin T]=\mathbb E[X_i\sin T]=\sin t_i\prod_{j\ne i}\cos t_j`$. The error is bounded by $`\mathbb E\phi(b_i)`$ because

~~~math
 \phi(b)\pm(d(b)-b)=(1\pm b)\ln(1\pm b)\mp b\ge0,
 \qquad |\cos t_i\sin T|+|\sin t_i\cos T|\le1 .
~~~

This proves (7). For any $f$, the contribution to $\mathcal D(f)$ at a site is the expectation of the squared half-difference between its two values there. Therefore

~~~math
 \begin{aligned}
    \mathcal D(G_{i,\chi})
      &=\mathbb E\sin^2(T-t_i X_i)
        +\sum_{j\ne i}\sin^2 t_j\,
                      \mathbb E\cos^2(T-t_i X_i-t_j X_j)
      \\ &\le1+\sum_{j\ne i}\sin^2 t_j .
 \end{aligned}
~~~

By (5) and (7),

~~~math
   V\ge \sum_i\sup_\chi
           \frac{(C_\chi|\sin t_i|-u_i)_+^2}
                {1+\sum_{j\ne i}\sin^2 t_j}.                         \tag{8}
~~~

In the prime cycle choose $`\chi_i(y)=\exp(2\pi\mathrm i a x^{-i}y/p)`$ at site $i$. Its phases use only the indices $-i\le k\le n-1-i$ of the original orbit. Thus $`C_{\chi_i}|\sin t_0(a)|\ge B(a)`$ and its denominator is at most $1+L(a)$. Convexity of the squared positive part proves (1) with (6). Averaging $B(a)\le U+\sqrt{(V/n)(1+L(a))}$ gives (2).

## Simultaneous tests

Allow real weights $`w_{i,\chi}`$ on finitely many characters at each site. Write $`t_j(\chi)`$ for the angles in (7) and $`G_i=\sum_\chi w_{i,\chi}G_{i,\chi}`$. The triangle inequality in (7) and then (5) give

~~~math
  V\ge\sum_i
       \frac{\left(\left|\sum_\chi w_{i,\chi} C_\chi\sin t_i(\chi)\right|
                            -u_i\sum_\chi|w_{i,\chi}|\right)_+^2}
            {\mathcal D(G_i)}.                                       \tag{9}
~~~

At zero denominator take the term as zero, since then the numerator also vanishes. The denominator is a quadratic form obtained directly from the angles. For $S$ excluding $i$ with $`|S|`$ odd,

~~~math
  \widehat G_{i,\chi}(\{i\}\cup S)=
       (-1)^{(|S|-1)/2}\prod_{j\in S}\sin t_j(\chi)
                       \prod_{j\notin S\cup\{i\}}\cos t_j(\chi).
~~~

All other coefficients vanish, by expanding the sine. Thus (9) uses only the angles and the single-site information penalties. In a prime cycle the characters are precisely $y\mapsto\exp(2\pi\mathrm i ay/p)$.

## Paying for the information by changing the stride

Partition the sites into $s\ge2$ groups $`D_1,\ldots,D_s`$ and denote the individual group sums by $`Y_1,\ldots,Y_s`$. Write $`F_j`$ for the entropy of the sum on a $j$-element subset of the groups, averaged uniformly over such subsets. The increments of $`F_j`$ decrease. Indeed adding one group increases the entropy by the mutual information between its bits and the augmented sum. Adding other independent groups to the latter sum reduces this information by data processing. Average over a random ordering of the groups, comparing the gain of the same new group before and after one other group.

The bits are independent before observation. Conditional entropy subadditivity within each group now gives

~~~math
  nU\le\sum_{\ell=1}^s \mathsf I((B_i)_{i\in D_\ell};Y)
       =s(F_s-F_{s-1})
       \le\frac{s\mathsf H(Y)-\sum_{\ell=1}^s\mathsf H(Y_\ell)}{s-1}.
                                                                        \tag{10}
~~~

Here $`F_s-F_{s-1}\le(F_s-F_1)/(s-1)`$ by the decreasing increments. Use the residue classes modulo $s$ for the prime cycle. If $s$ divides $n$, all group sums have the same entropy by invertible scaling, proving (3).

## All powers of a fixed unit

Take a nontorsion algebraic unit $\alpha$. For each $r\ge1$ use the generators $`a_j=\alpha^{rj}`$ and write

~~~math
    H_r=\ln M(\alpha^r),\qquad
    h_r=\lim_n\mathsf H(Y)/n,\qquad
    v_r=\lim_n V/n,\qquad U_r=\lim_n U .
~~~

The [native word theorem](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word) gives the first two limits and $`h_r\le H_r`$. For the last one, extend the bit tape in both directions. Then

~~~math
   U_r=\inf_{l,m\ge0}
       \mathsf I\left(B_0;\sum_{j=-l}^m B_j\alpha^{rj}\right).
~~~

In fact the information decreases when either side is extended. Each $`u_i`$ equals the displayed expression for $l=i$, $m=n-1-i$ by scaling. For fixed $l,m$, all but at most $l+m$ sites have information bounded above by this expression. The infimum bounds all sites below, proving the limit.

For every $r$,

~~~math
  \boxed{\displaystyle
     v_r\le U_r\le\inf_{s\ge2}\frac{s h_r-h_{rs}}{s-1}.}              \tag{11}
~~~

This follows from (6) and (10) along lengths divisible by the integer $s$, with the same residue partition as in (3).

There is a second bound independent of the other rates. For each integer $t\ge2$, put $`A=\pi^2(t-1)e^{-2tH_r}`$. Then

~~~math
      U_r\le t(h_r-H_r)+\frac{2}{e^A-1}\le\frac{2}{e^A-1}.             \tag{12}
~~~

Indeed the [erasure estimate (5)](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group), applied to $`\beta=\alpha^r`$, gives a partition into $t$ groups at lengths divisible by a fixed $`q=t[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$. Each group consists of $q/t$ consecutive residue classes modulo $q$. The conditional entropy of $Y$ given the bits of any one group is at least $`nH_r-2n/(t(e^A-1))`$. Use the first inequality of (10) and take the limit. Thus for $`H_r`$ sufficiently small,

~~~math
       v_r\le U_r\le\frac{2}{\exp(\kappa/H_r-8)-1},
             \qquad\kappa=\frac{\pi^2}{2\mathrm e}.                   \tag{13}
~~~

Here $`t=1+\lfloor1/(2H_r)\rfloor`$ gives $`A\ge(\kappa/H_r)(1-2H_r)e^{-2H_r}\ge\kappa/H_r-8`$.

## Lower bounds from one bilateral orbit

Take an additive character $\chi$ of $`\mathbb Z[\alpha,\alpha^{-1}]`$ with $`\chi(\alpha^j)=e^{2\mathrm i t_j}`$, $`|t_j|\le\pi/2`$ and $`\sum_{j\in\mathbb Z}\sin^2 t_j\lt\infty`$. For every $r\ge1$ and $a\in\mathbb Z$ define

~~~math
    C_{r,a}=\prod_{j\in\mathbb Z}\cos t_{a+rj},
    \qquad B_{r,a}=|\sin t_a|C_{r,a},
    \qquad L_{r,a}=\sum_{j\ne0}\sin^2 t_{a+rj}.
~~~

The products converge since $`1-\cos t\le\sin^2t`$ on the selected interval. In particular $`\prod_{a=0}^{r-1}C_{r,a}=C_{1,0}`$. Simultaneously,

~~~math
  \boxed{\displaystyle
       \frac{(B_{r,a}-U_r)_+^2}{1+L_{r,a}}\le v_r.}                  \tag{14}
~~~

Indeed at site $i$ apply (8) using $`y\mapsto\chi(\alpha^{a-ri}y)`$. Every finite product here is at least the full product, and the sum of squares off site $i$ is at most $`L_{r,a}`$. Average over the sites by convexity and let $n$ increase. One may also average over characters as in (2), at fixed $r$.

For instance, let $\varepsilon$ be any positive upper bound for $`U_r`$ from (11) or (12). If $`B=B_{r,a}\ge2\varepsilon`$, then

~~~math
              v_r\ge\frac{B^2}{4(1+2\ln(1/(2B)))}.                    \tag{15}
~~~

This uses $`B\le\tfrac12\exp(-L_{r,a}/2)`$, since $`|\sin t_a|\cos t_a\le1/2`$ and $`\cos^2t=1-\sin^2t`$.

At a hyperbolic unit, meaning one without conjugates on the unit circle, the [trace construction (9)](positive-information-variance-from-a-bilateral-character.md#constructing-the-character-for-a-hyperbolic-unit) supplies such a character with $`C_{1,0}>0`$ and infinitely many nonzero $`B_{1,a}`$. Explicitly the turns modulo one are the sums of the $j$-th powers of the contracting conjugates. For negative $j$ these are congruent to minus the sums over expanding conjugates by integrality of the trace. The two tails therefore decay exponentially in centered turns, and the values before centering are algebraic integers, excluding nonintegral half-turns. For a unit with a conjugate on the circle, the [bilateral recurrence](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#the-bilateral-recurrence) instead forces every square-summable orbit of centered turns to be trivial. The finite inequalities (1) and (9) have no such restriction.

The [Abel variance formula (3)](the-variance-from-a-power-of-the-abel-difference.md#the-exact-limit-at-a-fixed-unit) converts (14) into a lower bound for the limiting rescaled Abel difference at reducing primes outside its stated exceptional set when $`H_r`$ is sufficiently small, by multiplying the left side by $`(\ln2)^2/h_r`$. The remaining quantitative issue is the size of the orbit product relative to the penalty $`U_r`$. Positivity of the product alone does not give the required uniform bound.
