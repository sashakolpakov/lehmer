# An Abel inequality for the degrees of the predictions

## The finite inequality

Select a subset of $`a_1,\ldots,a_n`$ uniformly in an abelian group. Use independent signs $`X_i`$ for membership, with $+1$ meaning included. Write $Y$ for the sum and $`b_i=\mathbb E[X_i\mid Y]`$ for the prediction of sign $i$ from the sum. With $`X_A=\prod_{j\in A}X_j`$, form the **nonnegative** coefficients

~~~math
             p_m=\frac1n\sum_{i=1}^n\sum_{|A|=m}
                       (\mathbb E[b_i X_A])^2,\qquad
             P(z)=\sum_{m\ge1} p_m z^m.
~~~

Only odd $m$ contribute by complementation. There is a counting interpretation. Draw the subset, then independently draw a second subset uniformly from its fiber of equal sums. If $`X_i'`$ is its sign at site $i$, then $`\mathbb E[b_i X_A]=\mathbb E[X_i'X_A]`$. Thus even in a prime cycle we need only the original binary partition for these coefficients. Alternatively, $P(z)$ is the mean correlation of predictions on two words obtained by independently keeping each sign with probability $z$ and resampling it otherwise.

Independently offer each position an extra fair bit with probability $\theta$. Let $l(\theta)$ be the expected entropy in nats of the resulting sum divided by $n$. The positions of the extra bits are disclosed, their values are hidden. Then

~~~math
 \boxed{\displaystyle
  0\le l'(\theta)\le(\ln2)P(1-\theta/2),\qquad
  l(t)-l(0)\le 2\ln2\sum_{m\ge1}
                    p_m\frac{1-(1-t/2)^{m+1}}{m+1} .}               \tag{1}
~~~

In particular for any integer $D\ge1$ and $`0<t\le1`$,

~~~math
 \boxed{\displaystyle
          \sum_{m\le D}p_m
             \ge \frac{l(t)-l(0)}{t\ln2}
                      -\frac{2P(1)}{t(D+2)} .}                       \tag{2}
~~~

This is a one-sided Tauberian estimate. A measured entropy increase forces prediction energy at bounded degrees. If the gain is at least $\eta t P(1)$, the cutoff $\lceil4\ln2/(\eta t)\rceil$ suffices to recover at least $\eta P(1)/(2\ln2)$. In (1) the mask average takes account of the original bits that remain in the experiment.

To prove (1), use the [derivative calculation (4)](how-the-first-word-controls-the-entropy-of-all-its-copies.md#integrating-over-the-positions-of-the-extra-bits). At site $i$ force the extra bit to be present and fix the remaining mask for the moment. Write $T$ for the resulting sum. The entropy increment at this site is bounded by $\ln2$ times the squared norm of $`\mathbb E[X_i\mid T]`$ by exchangeability. But

~~~math
              \mathbb E[X_i\mid T]=\mathbb E[b_i\mid T],
~~~

because the extra noise is independent of the first word. Project $`b_i`$ first onto functions invariant under exchanges at each duplicated site, then onto functions of $T$. The first projection replaces each sign in a Walsh product at a duplicated site by the average of two independent signs. The resulting products are orthogonal, and a duplicated site in the product contributes a factor $1/2$ in squared norm. Averaged over masks the squared norm multiplier on $`X_A`$ is at most $`(1-\theta/2)^{|A|}`$, since the factor at $i$ when present is $1/2$. The second projection is a contraction. Sum and integrate to get (1). Bound the integrated multiplier by $t$ through degree $D$ and $2/(D+2)$ thereafter to obtain (2).

## The effect of a fraction of an extra word

Take $`a_i=\alpha^{i-1}`$ for a nontorsion algebraic unit and $H=\ln M(\alpha)$. Let $h(t)$ be the limit of $l(t)$ at this unit. It exists by subadditivity of the expected entropy, splitting into consecutive blocks. Put $h=h(0)$. For every integer $r\ge1$ and $0\le t\le1$,

~~~math
       \boxed{\displaystyle
        0\le H-h(t)\le
         \frac{2}{r\left(\exp\big((1+t)\pi^2 r e^{-2rH}\big)-1\right)}.}       \tag{3}
~~~

There is no rounding of the density to a multiple of $1/r$. The estimate concerns the entropy averaged **after** the mask is specified. It also holds with $h(t)$ replaced by the limiting negative log of the mean collision probability per position. Indeed concatenating independent collisions gives subadditivity of this negative log, and Jensen gives the comparison with Shannon entropy.

Here is the scalar bound behind (3). For $`|y|\le\pi/2`$,

~~~math
          \cos^2 y\,(1-t\sin^2 y)\le e^{-(1+t)y^2}.                    \tag{4}
~~~

Put $s=\sin^2 y$. The coefficient at $s^m$ in $-\ln(1-s)-\ln(1-ts)$ is $(1+t^m)/m$. In $(\arcsin\sqrt s)^2$ it is $4^m/(2m^2\binom{2m}m)$, as one sees by substituting into $2s(1-s)f''+(1-2s)f'=1$ with $f(0)=0$. The required comparison is

~~~math
       \frac{1+t^m}{1+t}\ge c_m=\frac{4^m}{2m\binom{2m}m}.
~~~

We have $`c_1=1,c_2=2/3,c_3=8/15,c_4=16/35`$ and $`c_{m+1}/c_m=2m/(2m+1)`$. At $m=2$ the assertion follows from $1-2t+3t^2>0$, at $m=3$ use $1-t+t^2\ge3/4$, and from $m=4$ on the left is at least $1/2$. This proves (4), including the endpoints by continuity.

For a fixed mask the collision probability is the Haar integral on the character torus of $\mathbb Z[\alpha]$ of the product of one squared cosine for each bit. If $`\chi(a_i)=e^{2\mathrm i y_i}`$ with $`|y_i|\le\pi/2`$, averaging the mask gives the left side of (4) at site $i$. Use the [progression and reflection argument](translation-cost-and-the-entropy-deficit.md#adding-a-fraction-of-a-word) with $r$ groups. More explicitly, choose $q=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$, so $\ln M(\alpha^q)=rH$. Along multiples of $q$, group the residue classes modulo $q$ into $r$ lists of $e$ consecutive classes. Apply Hölder with exponent $r$ to the groups. Within each group the progressions use independent Haar characters by power-basis independence.

After raising to the $r$-th power the upper bound in (4) is $`e^{-2\sigma^2 y_i^2}`$ with $\sigma^2=(1+t)r/2$. This is bounded by the Fourier transform at $`2y_i`$ of the centered integer Gaussian with parameter $\sigma$, by pairing opposite translates in Poisson summation. Write $`D(u)=\sum_{k\in\mathbb Z}e^{-k^2/(2u^2)}`$. The [Gaussian return estimate](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) thus bounds the integral per progression by $(D(\sigma e^{-rH})/D(\sigma))^{n/q}$. Taking the product within groups and the geometric mean across groups gives exponent $n/r$. Poisson summation now gives (3), since $2\pi^2\sigma^2 e^{-2rH}=(1+t)\pi^2r e^{-2rH}$. The support has log size at most $`nH+O_\alpha(\ln(2n))`$ even for the whole doubled alphabet by the embedding bound. This proves the other side.

## A cutoff at the reciprocal of the log measure

Set

~~~math
                   \kappa=\frac{\pi^2}{2\mathrm e},\qquad
                   E=\exp(-\kappa/H).
~~~

Use $`p_m,P`$ now for the limits of the finite coefficients and their sum at a fixed unit. They exist including at $z=1$. Indeed, after moving the observed sign to the origin, its posterior converges in $L^2$ on the two-sided tape as both ends recede by [the interior projection argument](variance-and-the-information-in-several-superposed-words.md#the-exact-walsh-formula-at-an-interior-site). Hence the Walsh coefficients converge in $\ell^2$ and their squares in $\ell^1$. Averaging the rows, whose squared norms are bounded by one, gives the assertion. With $U$ the limiting information about one interior bit, the [erasure estimate (13)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#all-powers-of-a-fixed-unit) gives

~~~math
           P(1)\le 2U\le C_0 E,\qquad 0\lt H\le 1/100                  \tag{5}
~~~

for an absolute $`C_0`$. The first inequality follows from $\phi(b)\ge b^2/2$ for the binary divergence $\phi$.

**Theorem.** Fix any $\delta>0$. For some positive $`c_\delta,C_\delta`$, whenever $H$ is sufficiently small depending only on $\delta$,

~~~math
 \boxed{\displaystyle
 H-h\ge\delta H E
       \quad\Longrightarrow\quad
        \sum_{1\le m\le C_\delta/H}p_m\ge c_\delta E,\qquad
               P(1-H)\ge c_\delta E .}                              \tag{6}
~~~

The cutoff applies for every signature. It is independent of the degree of the unit and the length of the binary word. For example, along a hypothetical sequence with $H\to0$, the single estimate $P(1-H)=o(E)$ would force $H-h=o(HE)$.

To prove this, take $r=\lfloor1/(2H)\rfloor$ in (3). Then $\pi^2 r e^{-2rH}\ge\kappa/H-\pi^2/\mathrm e$. This gives an absolute $`C_1`$ with

~~~math
            0\le H-h(t)\le C_1 H E\exp(-\kappa t/H).
~~~

Choose a fixed $R\ge1$ with $`C_1 e^{-\kappa R}\le\delta/2`$ and put $t=RH\le1$. The hypothesis in (6) gives $h(t)-h\ge\delta HE/2$. Pass to the limit in (2) and take $`D=\lceil 8 C_0\ln2/(\delta H)\rceil`$. We get

~~~math
           \sum_{m\le D}p_m\ge \frac{\delta E}{4R\ln2}.
~~~

On these degrees $(1-H)^m\ge e^{-2HD}$. Adjusting the constants proves (6).

## What the same hypothesis forces in the original word

There is a more specific alternative at this scale. Let $`m_0`$ be the posterior sign mean at the origin on the two-sided tape. For the finite word put $`I=-\ln\Pr(Y=y)|_{y=Y}`$ and define for $j\ge1$

~~~math
              w_j=\lim_{n\to\infty}
                 \frac1n\sum_{|A|=j}(\mathbb E[I X_A])^2 .
~~~

These are the even-degree contributions to the variance rate $v$. The [Walsh formula (10)](variance-and-the-information-in-several-superposed-words.md#the-exact-walsh-formula-at-an-interior-site) gives the limits and $`\sum_j w_j=v`$ with the constant term excluded. We use only $j\ge1$. Under the hypothesis of (6), at least one of the following holds after changing $`c_\delta,C_\delta`$.

~~~math
 \boxed{\displaystyle
      \sum_{2\le j\le C_\delta/H} w_j\ge c_\delta H E
           \quad\text{or}\quad
      \Pr(|m_0|\ge c_\delta)\ge c_\delta E .}                         \tag{7}
~~~

To prove this, let $`B=\mathbb E\phi(m_0)^2`$. The [first gain in (1)](how-the-first-word-controls-the-entropy-of-all-its-copies.md#a-quantitative-inverse-estimate) and (3) at $t=1$ imply

~~~math
       \delta H E
          \le C\left(v+\frac{B}{1+\ln(B/U^2)}+HE^2\right) .
~~~

If $B\le E^{3/2}$ its term is $o(HE)$. Otherwise $`U\le C_0 E`$ gives $1+\ln(B/U^2)\ge\kappa/(3H)$ for all sufficiently small $H$. Hence either $`v\gg_\delta HE`$ or $`B\gg_\delta E`$. In the first case $`\sum_{j\ge1} j w_j\le 2U`$ by the [finite parity estimate (6)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#splitting-the-variance-among-sites) and Fatou. This bounds the tail above $`C_\delta/H`$ by $`2HU/C_\delta`$, giving the first conclusion of (7) for sufficiently large $`C_\delta`$. In the second case, for $`0<\eta<1`$,

~~~math
       B\le (\ln2)\eta^2 U+(\ln2)^2\Pr(|m_0|\ge\eta)
~~~

by splitting at $\eta$. Taking $\eta$ sufficiently small depending on $\delta$ proves the second conclusion. Its upper bound at fixed $\eta$ is also $`O_\eta(E)`$ by (5).

## Localizing the exceptional predictions to a band

In the alternative (7) the second conclusion can be strengthened. Put $`f=\phi(m_0)`$ and take its Walsh levels on the two-sided tape,

~~~math
        b_j^*=\sum_{|A|=j}(\mathbb E[f X_A])^2,\qquad
        \sum_{j\ge0}b_j^*=B .
~~~

For any fixed $`0<a<\kappa/2`$, either the first conclusion of (7) holds or, for sufficiently small $H$ depending on $\delta,a$,

~~~math
          \boxed{\displaystyle
             \sum_{a/H\le j\le C_{\delta,a}/H} b_j^*
                                \ge c_{\delta,a} E .}                \tag{8}
~~~

This is a positive fraction of the whole second moment since $B\le(\ln2)U\ll E$. It also implies the exceptional probability in (7).

The extra ingredient is a positive kernel. For any real $g$ on the finite cube and $0\le z\le1$ write

~~~math
       Q_z(g)=\sum_A z^{|A|}\widehat g(A)^2
             =\mathbb E[g(X)g(\widetilde X)] ,
~~~

with independent resampling of each sign with probability $1-z$. Consequently $`|g|\le f`$ implies $`Q_z(g)\le Q_z(f)`$. In the [integrated swap proof](how-the-first-word-controls-the-entropy-of-all-its-copies.md#integrating-over-the-positions-of-the-extra-bits), the two errors at site $i$ are bounded after squaring and averaging by $`Q_z(g_i)`$ and $`2Q_z(f_i)`$ with $z=1-\theta/2$, $`f_i=\phi(b_i)`$ and $`|g_i|\le f_i`$. Both are thus controlled by $`Q_z(f_i)`$ up to a constant. Integrating the powers of $z$ before bounding the coefficients gives

~~~math
      l(1)-l(0)
        \ll \frac{\mathrm{Var}(I)}n+
            \frac1n\sum_i\sum_A\frac{\widehat f_i(A)^2}{1+|A|}.
~~~

Pass to the limit by the same interior convergence as in (5), now for the bounded continuous function $\phi$ of the posterior. We obtain

~~~math
          H-h\ll HE^2+v+\sum_{j\ge0}\frac{b_j^*}{1+j}.               \tag{9}
~~~

Under the hypothesis of (6), either $`v\gg_\delta HE`$, giving the first conclusion of (7) as before, or the sum in (9) is at least a fixed positive multiple of $HE$ depending on $\delta$. Terms above $C/H$ cost at most $HB/C\ll HE/C$.

For the lower end take any fixed $`0<z<1`$. The [cube inequality (7)](variance-and-the-information-in-several-superposed-words.md#the-two-error-terms) gives

~~~math
       \sum_{j\le a/H} b_j^*
            \le z^{-a/H}\|f\|_{1+z}^2
            \le z^{-a/H} U^{2/(1+z)}
            \ll E\exp\left(-\frac{\kappa(1-z)/(1+z)-a\ln(1/z)}H\right).
~~~

Here $0\le f\le1$ and the cube inequality passes to the two-sided tape by conditional expectation onto finite windows and $L^2$ convergence. Since $(1-z)/((1+z)\ln(1/z))\to1/2$, choose $z$ sufficiently near one for the numerator to be positive. These low levels cost $o(HE)$ even without the denominator in (9). Choose $C$ sufficiently large for the upper tail. On the remaining band $1/(1+j)\le H/a$, proving (8).

## Reduction to a prime cycle and the missing inequality

All the finite-word experiments above transfer unchanged to any reducing root at an $n$-bit prime for every sufficiently large $n$ at the fixed unit. The [norm argument](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime) applies also to the duplicated words, since the absolute differences of their digits are at most two, and $`(2n)^{\deg\alpha}e^{nH}<2^{n-1}`$ eventually.

The premise in (6) is a lower bound at the scale of the known upper bound. We do not know that it holds. In particular the argument allows the entropy rate to equal $H$ and gives no unconditional uniform exponential lower bound for ordinary subset sums.
