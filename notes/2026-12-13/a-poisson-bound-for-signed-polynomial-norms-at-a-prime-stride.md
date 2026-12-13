# A Poisson bound for signed polynomial norms at a prime stride

At every eligible prime-field multiplier, at least one percent of the first $a$ powers have all their binary sums distinct whenever
```math
                          a\le55600,
        \qquad a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor .
```
Here eligibility means that the multiplier has order at least $\lceil\log_2p\rceil$. In the degrees where the first power basis is too short and the measure bound alone is insufficient, one can take the first $\lceil a/100\rceil$ sites of stride 97. In characteristic zero the same argument gives a norm estimate at arbitrary degrees, widths and measures.

## Norm from the folded conjugates

Let $\alpha$ be an algebraic unit of degree $d\ge2$ and logarithmic Mahler measure $H$. Write $K=\mathbb Q(\alpha)$. For positive $u,\lambda$, put $t=e^{-u}$, $r=t e^{-\lambda}$. Define
```math
 A=-\ln(1-t^2)+(d-1)u+2H-\frac{\ln |\mathop{\mathrm{disc}}K|}{d}.
```
For a nonzero signed polynomial $W$ of degree $m$, let $s$ be its number of nonzero coefficients. Then
```math
 |N_{K/\mathbb Q}W(\alpha)|^{2/d}
 \le s\,e^{2mH/d}\left(\frac{2}{1+r}\right)^{2m}
       \left(1+\frac{A}{e d\lambda}\right).                            \tag{1}
```
In particular the central factor $(2/(1+r))^{2m}$ is at most $e^{m(u+\lambda)}$ by the arithmetic-geometric mean inequality.

To prove this, fold each conjugate $\alpha_i$ to $z_i=\alpha_i$ when $|\alpha_i|\le1$, and to $z_i=1/\overline{\alpha_i}$ otherwise. On the unit circle with normalized Lebesgue measure let $\rho$ be the mean of the Poisson kernels with centers $rz_i$. Its squared integral is
```math
                  \int \rho^2=1+\frac2{d^2}\sum_{k\ge1}
                            r^{2k}\left|\sum_i z_i^k\right|^2.
```
Expanding the logarithmic kernel instead gives
```math
 \sum_{k\ge1}\frac{t^{2k}}k\left|\sum_i z_i^k\right|^2
       =-\sum_{i,j}\ln|1-t^2z_i\bar z_j|\le d A .
```
The diagonal costs at most $-d\ln(1-t^2)$. For the other terms use $|1-t^2w|\ge t|1-w|$ on the disk, by squaring, and
```math
 |1-z_i\bar z_j|\ge\frac{|\alpha_i-\alpha_j|}
                  {\max(1,|\alpha_i|)\max(1,|\alpha_j|)} .
```
For points on opposite sides the last inequality is an equality, and on the same side it follows from $|1-z\bar w|\ge|z-w|$ on the disk. The product over ordered distinct pairs in the numerator is the absolute polynomial discriminant, at least $`|\mathop{\mathrm{disc}}K|`$. The total denominator costs $2(d-1)H\le2dH$. Finally $\sup_{k>0}k e^{-2\lambda k}=1/(2e\lambda)$, so $\int\rho^2\le1+A/(ed\lambda)$. [Related folded-kernel estimate](../2026-12-11/how-many-independent-additive-coordinates-many-slow-multipliers-require.md#the-gram-estimate)

Form $Q$ from $W$ by replacing each factor $Z-\gamma$ with $1-\bar\gamma Z$ when $|\gamma|<1$, keeping the leading scalar in the product. Then $Q$ has the same boundary modulus as $W$ and has no zeros in the open disk. Both $W$ and its reversal $`W^*(Z)=Z^mW(1/Z)`$ have modulus at most $|Q|$ on the closed disk. This follows by the maximum principle for their ratios to $Q$, with common boundary zeros canceled. Since $W$ is real, $|W(\alpha_i)|/\max(1,|\alpha_i|)^m\le |Q(z_i)|$ in both cases of the fold.

Every nonconstant factor of $Q(z)$ can be written up to a constant as $1-wz$ with $|w|\le1$. The inequality $|1-b|/|1-rb|\le2/(1+r)$ for $|b|\le1$ follows by maximizing on the unit circle, where the maximum occurs at $b=-1$. Thus $|Q(z)|\le(2/(1+r))^m |Q(rz)|$ throughout the disk. The logarithm at $rz_i$ is the Poisson integral of $\ln|W|$ on the unit circle, by the factorization of $Q$. Boundary zeros have integrable logarithms. For any positive density $\rho$ of mass one and any integrable $G\ge0$, Jensen gives
```math
 \int\rho\ln G\le\ln\int G+\int\rho\ln\rho
                       \le\ln\int G+\ln\int\rho^2 .
```
Apply this with $G=|W(e^{i\theta})|^2$, whose integral is $s$ by Parseval. This proves (1), with the zero-norm case immediate.

## The finite stride test

Put $h=(\ln23)/134$. The [confluent determinant bound](a-degree-cutoff-from-the-confluent-vandermonde-determinant.md) gives $H>h$ through degree 277. At any $H\ge h$, the [signed-support covering inequality](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md) already gives $D_a\ge0.01a$. Thus for a multiplier with a collision it suffices to treat a native label with $H<h$ and $d\ge278$. For $d\ge\lceil a/100\rceil$ its first $\lceil a/100\rceil$ powers are independent. For the remaining degrees at $a\le55600$ we have $278\le d\le555$.

In this range **every positive power of the unit still generates $K$**. If $F=\mathbb Q(\alpha^j)$ were a proper subfield, the relative norm $v=N_{K/F}(\alpha)$ would be a root of unity times $\alpha^{[K:F]}$, since all relative conjugates have the same $`j`$th power. This nontorsion unit has degree at most $\lfloor d/2\rfloor\le277$ and log measure at most $H$, by its absolute height. This contradicts the degree cutoff.

Use $u=1/3500$ and $\lambda=1/700$ in (1). For every $d\ge278$, $H<h$, $m\le555$ and $s\le556$, the right side is less than $94^2<97^2$. Indeed the field discriminant satisfies $`d^{-1}\ln|\mathop{\mathrm{disc}}K|>3.108-8.6d^{-2/3}`$. This makes $A/d$ at most $u+C/d+8.6d^{-5/3}$ with a positive constant $C=-\ln(1-e^{-2u})-u+2h-3.108$. This upper bound decreases with $d$. At $d=278$ one has $A<4.70$, using $-\ln(1-e^{-2u})\le\ln1751<7.47$. Consequently $1+A/(ed\lambda)<5.4$, and the square root of the right side of (1) is at most $\sqrt{556\cdot5.4}\exp(555(h/278+(u+\lambda)/2))<94$. [Rational arithmetic certificate](verify_folded_signed_norm.py) · [Voutier, Lemma 4](https://arxiv.org/pdf/1211.3110#page=6)

The minimal polynomials $f_{\alpha^{97}}$ and $f_\alpha$ are distinct of degree $d$ and agree modulo 97. Indeed positive absolute height distinguishes their roots, and Frobenius preserves the reductions of the elementary symmetric coefficients. If $W(\alpha^{97})=0$, the monic $f_{\alpha^{97}}$ divides $W$, so $W(\alpha)\in97\mathbb Z[\alpha]$. Its norm must be zero by (1). Then both polynomials divide $W$, which requires degree at least $2d\ge556$. This is impossible for a nonzero signed word of width 556. Thus all 556 sites at stride 97 are dissociated in characteristic zero. At original width $a$, take only $b=\lceil a/100\rceil$ of them. Their last exponent $97(b-1)$ is less than $a$, so the original signed transfer brings every binary inequality back to the specified prime. The cutoff uses the fixed parameters above. The uniform positive-fraction problem at unbounded widths and degrees remains open. [All-width prime-field transfer](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Two failures cannot be separated by an intermediate power

For every sufficiently large prime $p$ on the prescribed schedule and **every integer**
```math
                   \frac{a}{55600}\le m\le\frac{4000\ln p}{a},           \tag{2}
```
take $z,y\in\mathbb F_p^\times$ with $z^m=y$ and both orders eligible. At least one of $z,y$ admits $0.01a$ positions with distinct subset sums. In particular, if $y$ fails the one-percent test for distinct sums, every available inverse power with an index in (2) passes. The exponent may be composite.

Suppose both distinct-sum ranks are less than $0.01a$. Each multiplier has a signed lift, of degree less than $0.01a$ and log measure less than $h$. Let $f_z,f_y$ be the two monic labels. The resultant of $f_z(T)$ and $f_y(T^m)$ is divisible by $p$. Its log absolute value if nonzero is at most
```math
       (0.01a)(0.01a\ln2+h)+m(0.01a)h<\ln p .
```
Indeed $`\ln\|f_y\|_1\le(\deg f_y)\ln2+h`$ by the root product, $40h<1$, and $a^2=o(\ln p)$. Thus the resultant is zero and for a root $\alpha$ of $f_z$, $\beta=\alpha^m$ is a root of $f_y$. Write $F=\mathbb Q(\beta)$, $d=[F:\mathbb Q]$, and $e=[\mathbb Q(\alpha):F]\le m$.

If $e=m$, the $m$ index classes modulo $m$ are independent over $F$. Their lengths are at most 55,600 by (2). On each nonempty class the above finite-width argument at $\beta$ gives at least one percent of its sites with distinct sums, since the argument applies at every characteristic-zero width up to 55,600. Combining the classes contradicts the failure at $z$.

If $e<m$, set $g=\gcd(m,e)$, $b=m/g\ge2$, $c=e/g$. Let $v=N_{\mathbb Q(\alpha)/F}(\alpha)$. Then $v^m=\beta^e$ and $v$ differs from $\alpha^e$ by a root of unity. In the unit group of $F$ modulo torsion, written additively, $b[v]=c[\beta]$. Choose integers $i,j$ with $ic+jb=1$, and put $w=v^i\beta^j$. Then $[v]=c[w]$ and $[\beta]=b[w]$. Write $h_{\rm abs}$ for absolute logarithmic height and $d'=\deg w\le d$. The nontorsion unit $w$ has
```math
 H(w)=d'h_{\rm abs}(w)\le H(\beta)/b\lt h/2,\qquad
 H(\alpha)=d h_{\rm abs}(v)=cd h_{\rm abs}(w).
```
The [small-measure degree bound](a-degree-cutoff-from-the-confluent-vandermonde-determinant.md#degree-times-measure-when-the-measure-is-below-half-the-cutoff) gives $d'H(w)>556h$, hence $dH(\alpha)\ge d'H(w)>556h$. Since $H(\beta)/H(\alpha)=m/e$, it follows that
```math
       \frac{m}{a}=\frac{\deg\alpha}{a}\,
                    \frac{H(\beta)}{dH(\alpha)}<\frac{1}{55600},
```
contrary to (2).

For an eligible multiplier of odd order, squaring preserves this order. Put $i_0=\lceil\log_2(a/55600)\rceil$ and $i_1=\lfloor\log_2(4000\ln p/a)\rfloor$. Within **any $i_1+1$ successive squarings**, the first and last failing positions, if any, are fewer than $i_0$ steps apart. Otherwise their separation $j$ would give the forbidden power $m=2^j$. Thus at most $i_0$ of these positions fail even if successful positions are interspersed among them. Here $i_1=a+O(\ln a)$ and $i_0=\log_2 a+O(1)$. For the inverse test one may use the single index $2^{i_0}<2a/55600$ whenever the starting vertex fails. These conclusions constrain the positions of failing vertices on each squaring cycle. They leave open how many separate groups of such vertices occur at one order.

## Longer power steps on a density-one set of primes

There is a single set of primes of relative natural density one on which the conclusion of (2) holds simultaneously for all eligible pairs $z^m=y$ in both ranges

```math
 \frac{a}{55600}\le m\le\frac{\sqrt p}{\ln p}\quad(m\in\mathbb Z),
 \qquad
 \frac{a}{55600}\le 2^j\le\frac{p}{\ln p}\quad(m=2^j,\ j\ge0).
```

In particular, on every eligible odd-order squaring cycle the same bound of $i_0$ failing positions holds in every window of $1+\lfloor\log_2(p/\ln p)\rfloor$ successive positions, for all sufficiently large primes in this set.

To see this, take $X<p\le2X$ and let $B$ be the maximum of $\lceil a/100\rceil$ on this interval. Each failing multiplier has a binary collision already within its first $\lceil a/100\rceil$ sites. Its native minimal polynomial therefore divides a nonzero signed polynomial of degree below $B$. The set of possible native labels of log measure below $h$ has size at most $B3^B$, by counting signed words and their distinct monic irreducible factors. Since $B\le (\log_2\ln X)/100+O(1)$, the number of ordered pairs of these labels is at most $(\ln X)^{\eta+o(1)}$ with $\eta=(\log_2 3)/50<0.032$.

For any such pair $f,g$ and positive $m$, put $`R_m=\mathop{\mathrm{Res}}(f(T),g(T^m))`$. When nonzero it has $\ln|R_m|\ll B^2+mB$, by the same root-product bound used in (2). It has at most $\ln|R_m|/\ln X$ prime divisors above $X$. Take all integers $1\le m\le\sqrt{2X}/\ln X$ and all powers of two $m\le2X/\ln X$ in one set $J$. The integers contribute $O(X/(\ln X)^2)$ to $\sum_{m\in J}m$, and the powers of two contribute $O(X/\ln X)$ by the geometric sum. Also $|J|=O(\sqrt X/\ln X)$. The number of primes removed by all nonzero resultants is thus at most

```math
 \frac{(\ln X)^{\eta+o(1)}}{\ln X}
       \left(B^2|J|+B\sum_{m\in J}m\right)
 \le \frac{X}{(\ln X)^{2-\eta-o(1)}}.
```

This is $o(X/\ln X)$, giving relative natural density one after summing over dyadic prime intervals. At each remaining prime a pair of failing endpoints would give $p\mid R_m$, hence $R_m=0$. The irreducible $f$ then divides $g(T^m)$ over $\mathbb Q$, so every root $\alpha$ of $f$ has $\alpha^m$ a root of $g$. This lifting holds for all steps in $J$, including those below $a/55600$. The lower cutoff enters when the two relative-degree cases above rule out a pair of failures. The longer range $p/\ln p$ uses the geometric sum over powers of two.
