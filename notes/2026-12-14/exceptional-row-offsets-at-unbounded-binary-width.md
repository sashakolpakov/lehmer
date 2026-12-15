# Exceptional row offsets at unbounded binary width

Fix a nontorsion algebraic unit $\alpha$ and a stride $b\ge2$. Write $y=\alpha^b$ and let $S_k(y)$ be the binary subset sums on $1,y,\ldots,y^{k-1}$. Put $j$ in $J$ if $1\le j<b$ and two distinct pairs of row **values** have the same sum $u+\alpha^j v$ at some finite width $k$. Widths may be arbitrarily large and may differ between offsets. Equivalently, there are polynomials $P_j,Q_j$ with coefficients in $`\{-1,0,1\}`$ such that
```math
          \alpha^j=R_j(y),\qquad R_j=P_j/Q_j,\qquad P_j(y)Q_j(y)\ne0 .
```

For nonempty $J$, let $g=\gcd(b,J)$, $B=b/g$, $\gamma=\alpha^g$, $d=\deg y$, and $H=\ln M(\gamma)$. Write $s$ for the smaller of the numbers of conjugates of $y$ strictly inside and strictly outside the unit circle. Both are positive by Kronecker's theorem. With $h=\lceil B/|J|\rceil$,
```math
 BH\le {s\over2}\ln(1+2h/s)+h\ln(2+s/h)
    \le h[1+\ln(2+s/h)],\qquad
 |J|H\le 2[1+\ln(2+s)].                                      \tag{1}
```
In particular even the union of the exceptional offsets over **all** row widths satisfies this bound. If $J$ is the full set of offsets, then
```math
 b\ln M(\alpha)\le
 \begin{cases}
  1+\ln(1+s),& b\text{ even},\\[2pt]
  \tfrac32[1+\ln(2+2s/3)],& b\text{ odd}.
 \end{cases}                                                  \tag{2}
```
In fact, if $D=\deg\alpha$ then $[\mathbb Q(\alpha):\mathbb Q(\gamma)]\le g$, so $H\ge\ln M(\alpha)$ by the height power rule. Thus **every fixed source** has at most $2[1+\ln(2+D)]/\ln M(\alpha)$ exceptional offsets at every stride and every row width. Whenever $b\to\infty$ and $\ln(2+D)=o(b\ln M(\alpha))$, the fraction of permanently injective offsets tends to one. Voutier's degree bound in (1) gives $|J|\ll\ln^4(2D)/(\ln\ln(4D))^3$ uniformly in both $k$ and $b$. [Voutier's effective measure estimate](https://arxiv.org/abs/1211.3110)

A sequence of complete profiles with $b\to\infty$ and $\ln M(\alpha)\ge c>0$ would therefore need exponentially many conjugates on **each** side of the circle. The estimates also apply to any prescribed subset of the exceptional offsets, using its own $g,B,h$. [Width-dependent estimate and the four-offset theorem](four-exceptional-offsets-for-two-rows-of-binary-powers.md)

## A polynomial with unequal initial exponents

Bézout applied to $B$ and the $j/g$ shows $\gamma\in\mathbb Q(y)$, and $y=\gamma^B$. Hence $\mathbb Q(\gamma)=\mathbb Q(y)$ and $\ln M(y)=BH$. Set $`t_j=\mathop{\mathrm{ord}}_0R_j`$ and form the integer set
```math
 E=\{0\}\cup\{j/g-Bt_j:j\in J\}.
```
Its elements are distinct modulo $B$. The sum of $h$ copies of $E$ has at least $h|J|+1>B$ distinct integers, since $|E_1+E_2|\ge|E_1|+|E_2|-1$ for nonempty finite integer sets. Two different sums are congruent modulo $B$. Subtracting their multiplicities gives integers $n_j$ with $\sum|n_j|\le2h$ and $\sum n_j j/g=Bv$. Thus $\prod R_j(y)^{n_j}=y^v$, while $\sum n_jt_j\ne v$.

Strip the individual row polynomials of monomials and signs. After clearing the displayed identity we obtain a polynomial $W(y)=0$ of the form
```math
        W(T)=\prod_{i=1}^{m}U_i(T)\ \pm\ T^e\prod_{i=1}^{m}V_i(T),
        \qquad e\ge1,\qquad m\le2h .                            \tag{3}
```
Each factor is ternary with constant coefficient one; pad with factors one if necessary. In particular $W(0)=1$. Let $0<r<1$. With circle averages normalized to mass one, Parseval gives $`\|U_i(re^{it})\|_2,\|V_i(re^{it})\|_2\le(1-r^2)^{-1/2}`$. For $m\ge2$, apply Hölder to each product raised to power $2/m$ and use subadditivity at that power. Jensen's inequality for the logarithm gives
```math
 \int\ln |W(re^{it})|\,{dt\over2\pi}
     \le {m\over2}\ln{1+r^{2e/m}\over1-r^2}.                    \tag{4}
```
Jensen's formula bounds $\sum_{\sigma}\ln^+(r/|\sigma y|)$ by this circle mean because $W(0)=1$. Adding the number of interior roots times $\ln(1/r)$ bounds $\ln M(y)$ by the unit norm. The same proof applies to $y^{-1}$ and $\alpha^{-1}$: invert each exceptional ratio and reverse its numerator and denominator to a common degree to obtain ternary witnesses at $y^{-1}$. Thus one may use $s$ in place of the number of interior roots. Take $m=2h$, bound $1+r^{2e/m}\le2$, and choose $r^2=s/(s+2h)$. This gives (1), using $h\le 2B/|J|$.

For a complete profile take $R_0=1$, $t_0=0$. The $b$ identities at $y$
```math
        R_1R_j=y^{\lfloor(j+1)/b\rfloor}R_{(j+1)\bmod b},
        \qquad 0\le j\lt b,
```
cannot all have matching monomial orders, since summation would yield $bt_1=1$. At a mismatch (3) holds with $m=3$. This gives the odd line of (2). For even $b$, put $z=\alpha^{b/2}$. A midpoint collision makes $z$ a root of the single ternary polynomial $P(T^2)-TQ(T^2)$, whose even and odd sites are disjoint. Remove its initial monomial to get absolute constant one. Its circle log mean is at most $-\frac12\ln(1-r^2)$ by Parseval. Since $\mathbb Q(\alpha)=\mathbb Q(y)$ in the complete case, $z$ has the same degree and radial signature and $\ln M(z)=(b/2)\ln M(\alpha)$. Reversing the polynomial treats $z^{-1}$. The choice $r^2=s/(s+1)$ gives $b\ln M(\alpha)\le s\ln(1+1/s)+\ln(1+s)$.

Take $m=2h$, or $m=3$ for a complete profile. The construction (3), applied separately at $y$ and $y^{-1}$, bounds the whole distribution of radial departures. Write $(u)_+=\max(u,0)$. For either sign and all $t>0$,
```math
 \sum_{\sigma}(\pm\ln|\sigma y|-t)_+
 \le \ln(1+e^{-t})-m\ln(1-e^{-t}).                              \tag{5}
```
Indeed the pointwise triangle inequality in (3) gives $(1+r)(1-r)^{-m}$ at $r=e^{-t}$, and the preceding argument applies to either $y$ or its inverse. Integrating over $t$ gives
```math
       \sum_{\sigma}(\pm\ln|\sigma y|)_+^2\le{(2m+1)\pi^2\over6}.
```
This uses $`\int_0^\infty-\ln(1-e^{-t})\,dt=\pi^2/6`$ and $`\int_0^\infty\ln(1+e^{-t})\,dt=\pi^2/12`$. For a complete profile $m=3$ works in every degree. In particular the sum of squares of all expanding logarithms of $\alpha$ is at most $7\pi^2/(6b^2)$, and the same holds for the contracting logarithms. A fixed positive lower bound for either square sum rules out large complete strides independently of degree.

There is an elementary cutoff for seeing **any** exception at a fixed degree $D=\deg\alpha$. Take an exterior conjugate of modulus $v>1$ and put $Q=v^b$. If $Q>2$, the modulus of a ternary polynomial of degree $n$, evaluated at this conjugate of $y$ and divided by $Q^n$, lies strictly between $(Q-2)/(Q-1)$ and $Q/(Q-1)$ by the geometric series. A ratio of two such polynomials gives
```math
        \min(j,b-j)\ln v<\ln(Q/(Q-2)).
```
Indeed the distance from $j\ln v$ to any integral multiple of $\ln Q$ is at least its distance to the two nearest multiples, zero and $\ln Q$. Consequently $Q\ge2v/(v-1)$ excludes every offset. Dimitrov's house theorem supplies $v\ge 2^{1/(4D)}$. Since $2/(1-1/v)\le2+8D/\ln2<16D$, **every** two-row sum is injective at every width once $b\ge4D\log_2(16D)$. This applies equally to complex exterior conjugates. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975) · [Sharper thresholds at positive Salem numbers](the-first-injective-two-row-stride-at-a-positive-salem-number.md)

## Two offsets in the ratio three

Suppose $j$ and $j'\equiv3j\pmod b$ are exceptional and $1\le j,j'<b$. They may coincide. Put $g_0=\gcd(j,b)$, $B_0=b/g_0$ and $H_0=\ln M(\alpha^{g_0})$. Then
```math
 B_0H_0\le\ln32+{s\over2}\ln(1+4/s)+2\ln(1+s/4)
      \le\ln32+2+2\ln(1+s/4).                                   \tag{6}
```
Indeed $R_j(y)^3=y^{\lfloor3j/b\rfloor}R_{j'}(y)$. Unequal monomial orders give (3) with $m=4$. If the orders agree but the signs differ, the cleared polynomial has constant $\pm2$, which also suffices. Otherwise normalize the four factors $a_i,b_i$ of the two ratios to have constant one, where indices $i=1,3$ refer to $j,j'$. The equality becomes $a_3 b_1^3-b_3 a_1^3=0$ at $y$. Neither $a_i-b_i$ vanishes identically, since a pure signed monomial ratio would force $\alpha$ to be torsion. Set $`e_i=\mathop{\mathrm{ord}}_0(a_i-b_i)`$ and $e=\min(e_1,e_3)$. Write the cleared polynomial after division by $T^e$ as
```math
 T^{-e}(a_3-b_3)b_1^3-
 b_3T^{-e}(a_1-b_1)(a_1^2+a_1b_1+b_1^2).
```
Its constant is nonzero. For unequal orders just one term contributes. For equal orders the constant is $c_3-3c_1$, with $|c_i|$ either one or two. Each of the four products has three ternary factors and one factor with coefficients of magnitude at most two. Hölder and subadditivity as in (4) bound the circle average of the square root of its absolute value by $4\sqrt2/(1-r^2)$. The resulting upper bound on the log mean is $\ln32-2\ln(1-r^2)$; it covers the unequal-orders and unequal-signs cases as well. Use $r^2=s/(s+4)$ and $\mathbb Q(\alpha^{g_0})=\mathbb Q(y)$ to obtain (6).

## A fixed rational expression and all row widths

Suppose $\alpha=A(y)/B(y)$ for two fixed integral polynomials with $|A(0)|=|B(0)|=1$ and nonconstant quotient. Normalize their signs at zero, keeping the outside sign of the ratio. Write $h_0\ge1$ for the first index at which the normalized coefficients differ and
```math
      I=\int_0^{2\pi}\ln\max(|A(e^{it})|,|B(e^{it})|)\,{dt\over2\pi}.
```
For every exceptional offset with $u=\min(j,b-j)\ge3$,
```math
         b\ln M(\alpha)\le uI+1+\ln(2(d+h_0+1)).                  \tag{7}
```
A witness for $j$ produces one for $b-j$ by multiplying the inverse ratio by $Y$, allowing the row width to increase by one. Thus some ternary row differences $P,Q$ give $\alpha^u=P(y)/Q(y)$. Remove their common lowest monomial. The polynomial $F=P B^u-Q A^u$, with the appropriate outside sign, has order at most $h_0$ at zero. If both initial constants match, then the first nonconstant term of the normalized ratio $(A/B)^u$ has index $h_0$ and integral coefficient of magnitude at least three. The ratio of two ternary polynomials with constant terms one has first nonconstant coefficient of magnitude at most two, so the two series must differ at or before $h_0$. Unequal initial constants already give order zero.

On the circle of radius $r$ the triangle inequality bounds $|F|$ by $2\max(|A|,|B|)^u/(1-r)$. The circular mean of the subharmonic function $\ln\max(|A|,|B|)$ is nondecreasing in $r$, hence bounded by $I$. Divide by the initial monomial of $F$; its remaining constant coefficient has magnitude at least one. Jensen then bounds $\ln M(y)$ by $uI+\ln(2/(1-r))+(d+h_0)\ln(1/r)$. Since $\alpha\in\mathbb Q(y)$ and $y=\alpha^b$, the left side is $b\ln M(\alpha)$. Take $r=(d+h_0)/(d+h_0+1)$.

For fixed coprime $A,B$ and unit-ended sections of $XB(Y)-A(Y)$, the degree of $\alpha$ is $O_{A,B}(b)$. Thus $\ln M(\alpha)>I/2+\epsilon$ excludes every $u\ge3$ for all sufficiently large $b$, uniformly in the row widths. Under the fixed-curve arithmetic-share theorem's hypotheses with $I>0$, the conclusion applies to every factor occupying more than $1/2+\epsilon$ of the section degree, since Jensen in $X$ gives planar log measure $I$. [Hypotheses and uniform factor estimate](how-the-factors-of-a-plane-section-share-its-mahler-measure.md)

### Exactly four offsets in the Selmer family

For the positive root $\alpha^b=1+\alpha$, every $b\ge162$ and every $k\ge4$, the exceptional offsets are **exactly** $1,2,b-2,b-1$. All other offsets remain injective at arbitrarily large row widths. This strengthens the direct comparison for $k\le b/2$. [The four signed witnesses](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md#exactly-four-exceptions)

Here $y-1=\alpha$, $d\le b$, $h_0=1$, and
```math
   I=\int\ln^+|1-e^{it}|\,{dt\over2\pi}
      ={2\over\pi}\int_0^{\pi/3}\ln(2\cos t)\,dt\le\tfrac23\ln2 .
```
The minimal polynomial of $\alpha>1$ is nonreciprocal: its inverse cannot satisfy the same equation. Smyth's theorem gives $\ln M(\alpha)\ge\ln\theta$ where $\theta^3=1+\theta$ is the plastic number. Also $\alpha$ is power-stable: the triangle inequality in $z^b=1+z$ shows that every root distinct from $\alpha$ has strictly smaller modulus. Hence no positive power identifies $\alpha$ with a different conjugate. [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

Since $\theta>13/10$,
```math
 \ln\theta-\tfrac13\ln2=\tfrac13\ln((1+\theta)/2)>1/23.
```
The last inequality uses $\ln(1+x)\ge x/(1+x)$. At $b=162$ we have $b/23>7>1+\ln(2(b+2))$, since $e>8/3$; the difference $b/23-1-\ln(2(b+2))$ increases thereafter. Thus (7) contradicts $3\le u\le b/2$. At offsets one and two the nonzero ternary witnesses are $\alpha=y-1$ and $\alpha^2(1+y)=1-y-y^2+y^3$; multiplying their inverses by $y$ gives the complementary offsets already at width four.

For each fixed $b\ge162$ the same four offsets occur simultaneously through all original prime-field widths $4\le k\le\lfloor a/b\rfloor$, with $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, at all sufficiently large primes with a scalar reduction of this source. The native nonzero word differences in that prefix have integral norms at most $a^dM(\alpha)^a<p$. The fixed-source splitting and order sieve realizes these partitions at eligible multipliers on a positive fraction of primes in every large dyad. The constants and dyadic fraction here can depend on $b$. [Prime reduction and eligible orders](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md#sharpness-at-reciprocal-sources)
