# Rectifying short additive intervals along consecutive multiplicative powers

Let $p$ be prime, $Q=\ln p$, $r=\operatorname{ord}_p(x)$ and $n=\lceil\log_2 p\rceil$. Take $1\le W\le r$ consecutive exponents and any translate and nonzero dilation of $\{0,1,\ldots,K\}$ in $\mathbb F_p$, with $1\le K<p$. Let $M$ count the powers $x^j$ in this progression over those exponents, and put $B=\ln(2K+2)$. For every integer $2\le h\le Q/(4\ln2)$ there is an absolute bound

~~~math
 M\ \ll\ h(hW+1)^{1/h}+ B\left(1+\frac{hW}{Q}\right).                \tag{1}
~~~

In particular, uniformly for $W\le C Q$,

~~~math
 M\ \ll_C\ B\left(1+\frac{\ln(2W)}{\ln(2+B)}\right).                 \tag{2}
~~~

If $W\ln(2W)\le C Q$, the bound improves to $M\ll_C B+\ln(2W)$. At the original width $W=n\le r$, already $h=2$ bounds $M$ by $O(\sqrt n+B)$. For any fixed $\delta>0$ and all sufficiently large primes, an arc containing $\delta n$ powers therefore has length at least $\exp(c\delta n)$ with an absolute $c>0$. The exponential scale is attained by $x=2$: its first $m\le n$ powers are already covered by $[0,2^{m-1}]$ and its order is at least $n$. The concentration estimate applies individually at every prime and multiplier. It does not require a bound on an ordinary word's entropy.

For a square with $K=W$ and $W\ln(2W)\le C\ln p$, (1) gives $M\ll_C\ln(2W)$. This order is sharp by the same multiplier $2$. Díaz, Garaev and Hernández obtained $W^{1/4+o(1)}$ in squares throughout the larger range $W<p^{4/51}$ using fourfold multiplicative congruences of translated intervals. The logarithmic estimate here uses the smaller side length to lift the ratios among consecutive selected sites to a rank-one group. [Díaz, Garaev and Hernández, Corollary 1](https://matmor.unam.mx/~stgo/DiGaHer-2.pdf#page=4)

There is a positive result for that entropy itself. Suppose $W\to\infty$, $W\ln(2W)=o(Q)$, $B\le A M$ for a fixed $A$, and

~~~math
                       M\ge 4\lceil\log_2(2W)\rceil .                   \tag{3}
~~~

The bound in (3) can also be replaced by $M\ge(1+\varepsilon)\log_2 W$ for any fixed $\varepsilon>0$ and sufficiently large $W$. Then the largest atom of the fair binary sum of $1,x,\ldots,x^{n-1}$ is at most $e^{-c_A n}$, and at least $e^{c_A n}$ ordinary subset sums occur. In particular, logarithmically many readings can suffice when $K$ is polynomial in $W$. Both the progression and the exponent window can be chosen after seeing the multiplier. The known orbit estimate for numbers of bounded algebraic height treats the centered readings directly. Here the additive translation is arbitrary in $\mathbb F_p$. [Bounded-height readings and min-entropy of the original word](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md)

## A polynomial for the unknown translation

Absorb the dilation and starting index into $b\in\mathbb F_p^\times$. For the occupied sites $i\in[0,W)$ let $y_i\in[0,K]\cap\mathbb Z$ be the distinct integer readings with $bx^i=y_i-a$ in the field, where $a\in\mathbb F_p$ is the unknown translation. Distinctness follows from $W\le r$. If $M<h$ or $\binom Mh\le hW+1$, the first term in (1) suffices, using $\binom Mh\ge(M/h)^h$ for $M\ge h$. Otherwise there exist distinct $h$-subsets $S,T$ of occupied sites with the same ordinary integer sum of indices. Hence the polynomial

~~~math
          F(X)=\prod_{i\in S}(X-y_i)-\prod_{i\in T}(X-y_i)
~~~

vanishes at $a$ modulo $p$. It remains a nonzero polynomial modulo $p$: the two monic products have different multisets of distinct roots. Its degree is at most $h-1$ and $\|F\|_1\le 2(K+1)^h$. Choose an irreducible primitive factor with a root $\beta$ reducing to $a$ at a place over $p$. Such a root exists even if the leading coefficient drops modulo $p$: over $\overline{\mathbb Q}_p$ write a primitive polynomial as a unit times linear factors $X-\beta_i$ for integral roots and $1-X/\beta_i$ for nonintegral roots, by the multiplicativity of the Gauss norm. The zeros of its nonzero reduction therefore come from integral roots.

Put $d=[\mathbb Q(\beta):\mathbb Q]\le h$, $v_i=y_i-\beta$ and $H=\max_i h(v_i)$, where $h(\cdot)$ denotes absolute logarithmic Weil height. All $v_i$ are nonzero, have the required reductions at the same place and lie in the same number field. By the Mahler measure bound $d h(\beta)\le\ln\|F\|_1$ and the height inequality for a sum, one has $dH\le 3hB$.

## The heights of the ratios inside one block

Take two sites $u,u+s$ realizing the least positive gap. Put $w=v_{u+s}/v_u$, so that $w$ reduces to $x^s$, $h(w)\le2H$ and $(M-1)s\le W$. If $2sH\ge Q/(4d)$ then $M\le1+8dHW/Q$. Otherwise $J=Q/d-\ln2-2sH\ge Q/(2d)$. For any selected $i<j$ with $(j-i)h(w)<J$ one has

~~~math
                         (v_j/v_i)^s=w^{j-i}.                           \tag{4}
~~~

Their quotient reduces to one in the common field. If it differs from one, applying the product formula to its difference from one gives $Q/d\le\ln2+2sH+(j-i)h(w)$. This proves (4). Split the sites at each consecutive gap of length at least $J/h(w)$, using one block if $h(w)=0$. There are at most $1+W h(w)/J$ blocks and (4) holds for all pairs within each, by multiplication. For positive $h(w)$, a block has at most $1+2H/h(w)$ sites: the height identity in (4) bounds its span by $2sH/h(w)$, and successive sites are at least $s$ apart. [Block decomposition from the least observed gap](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md#spacing-inside-a-block)

There is a sharper estimate because the $y_i$ are rational integers. If $\beta$ is irrational, take two embeddings $\sigma,\tau$ of its field with $\sigma\beta\ne\tau\beta$. Fix a site $i_0$ in a block. The elements $v_i/v_{i_0}$ in this block generate a multiplicative group of rank at most one by (4), including the torsion case. Their pairs of images under $\sigma,\tau$ also generate a group of rank at most one. Since each $y_i$ is rational,

~~~math
 \sigma(v_{i_0})\,\sigma(v_i/v_{i_0})-
       \tau(v_{i_0})\,\tau(v_i/v_{i_0})=\tau\beta-\sigma\beta\ne0.
~~~

After division this is a two-term unit equation. Its solutions are nondegenerate because neither summand is zero. The rank-one unit-equation bound gives an absolute bound $C_0$ for their number, independently of $d$ and $h$. Different sites give different solutions. Hence in the irrational case $M\le C_0(1+4dHW/Q)$. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Suppose instead that $\beta$ is rational. If $w$ is torsion then (4) puts every rational $v_i/v_{i_0}$ in $\{1,-1\}$, so $M\le2$. Otherwise write $w=A_0/A_1$ in lowest terms, $A_1>0$, and $h(w)=\ln\max(|A_0|,A_1)$. Consider a block of $b'\ge3$ sites. For each prime $l\mid A_0$ the valuations $v_l(v_i)$ strictly increase along the block, with increment $(j-i)v_l(A_0)/s$ from $i$ to $j$. At its first two sites the valuation of the nonzero integer difference $y_j-y_i=v_j-v_i$ is the lower valuation, so this initial valuation is nonnegative. At the last two sites, the same argument shows that their difference has valuation at least $(b'-2)v_l(A_0)$. Multiplying over $l$ gives $K\ge |A_0|^{b'-2}$. Reversing the order proves $K\ge A_1^{b'-2}$. Thus the block contains at most $2+B/h(w)$ sites, regardless of the rational translation's height. Combining the two bounds for a block size gives

~~~math
 M\ \le\ 2+B/h(w)+(W h(w)/J)(1+2H/h(w))
    \ \le\ 2+B/h(w)+8dHW/Q .                                         \tag{5}
~~~

Since $h(w)\ge\ln2$ for a nontorsion rational number, all cases now imply (1). For (2) take $h=\max(2,\lceil\ln(2W)/\ln(2+B)\rceil)$. Then $(hW+1)^{1/h}\ll 2+B$. For the shorter windows use $h=\max(2,\lceil\ln(2W)\rceil)$. These choices meet the bound on $h$ at sufficiently large primes; bounded exceptions for fixed $C$ are absorbed by the constants.

## Recovering an actual rational power at the observed multiplier

Under (3) take $h=\lceil\log_2(2W)\rceil$. Then $\binom Mh\ge4^h>hW+1$ and $hB W/Q=o(M)$. The large-minimum-gap case and the irrational translation each give $M\le O(1)+o(M)$, so the constructed translation is rational. The torsion case is likewise excluded. From (5) and $dH\le3hB$ we obtain $h(w)\le 2B/M\le2A$ for large $p$. Thus at the given prime some $s\le W/(M-1)$ has $x^s$ equal to a rational residue of height at most $2A$, whose rational lift is nontorsion.

For a rational power mark of height $h(w)$, the established min-entropy estimate divided by $n$ is bounded below by an absolute constant times $\min\{1,n/s,\ln(2+h(w))/(1+h(w))\}$. Since $s\le W=o(n)$ and $h(w)\le2A$, this gives the claimed $c_A>0$. For example, take $x=2$, choose $W\to\infty$ with $W\ln W=o(Q)$, and take an arc through its first $4\lceil\log_2(2W)\rceil$ powers. Its log length is $O(M)$ and (3) applies. The argument supplies no upper bound on the number of dilations that concentrate in an arc with length comparable to $p/\sqrt{\ln\ln p}$ at double-logarithmic word width. [Rational power and fair-word min-entropy, equation (6)](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md#binary-probabilities-from-the-selected-ratio)

For the improved threshold, restrict the construction of $F$ to any $t=\lceil(1+\varepsilon/2)\log_2 W\rceil$ occupied sites and use $h=\lfloor t/2\rfloor$. For sufficiently large $W$, $\binom{t}{h}\ge2^t/(t+1)>hW+1$. All the other occupied sites still give readings at the single lift. Since $h=O_\varepsilon(\ln W)$, the estimates just proved apply unchanged. In particular, whenever $W\to\infty$, $W\ln W=o(\ln p)$ and $K\le W^D$ for fixed $D$, a sequence with $\ln Y_n=o(n)$ has at most $(1+o(1))\log_2 W$ hits uniformly over the location and dilation of the arc. A fixed positive proportional excess over this count gives a positive full-width growth exponent.

## A full progression of observation times

There is a sharper threshold for $m\ge4$ occupied positions themselves in arithmetic progression, of positive stride $s$, with $x^s\notin\{1,-1\}$. Whenever $2K^2<p$, $x^s$ is the reduction of a nontorsion rational number $w$ satisfying

~~~math
                          h(w)\le\frac{\ln K}{m-2}.                     \tag{6}
~~~

In fact let $z_i=y_{j_0+(i+1)s}-y_{j_0+is}$ for $0\le i\le m-2$. These nonzero integers have magnitude at most $K$ and consecutive ratios $x^s$ modulo $p$. Each difference $z_{i+1}z_{i-1}-z_i^2$ vanishes modulo $p$ and has absolute value at most $2K^2<p$. Thus the $z_i$ form an ordinary rational geometric progression. Write its ratio $w=A_0/A_1$ in lowest terms. The denominator $A_1^{m-2}$ divides $z_0$ and $A_0^{m-2}$ divides $z_{m-2}$, proving (6). In particular $m\ge c\ln(2K)$ and $s\le Cn$ force a positive min-entropy exponent depending only on $c,C$ even at arc sizes of order $\sqrt p$.

## Counting near-maximal Fourier frequencies at the same multiplier

Suppose $r\ge n$, let $a_*=\lfloor\log_2 n\rfloor$, and write

~~~math
 N(p,x)=\#\bigg\{\xi\in\mathbb F_p:
     \bigg|\sum_{j=0}^{a_*-1}e^{2\pi i\xi x^j/p}\bigg|\ge a_*-1\bigg\}.
~~~

If $r\ge n$, $W\le n$, $K\le p^{2/a_*}$ and the occupied indices realize the same positive difference twice, then **at every sufficiently large prime**

~~~math
                            N(p,x)\le p(5/6)^{a_*}.                    \tag{7}
~~~

Thus three occupied sites in arithmetic progression suffice. The proof uses the previously recorded finite Fourier inverse (B2): writing $c_0=\ln(6/5)$, a violation of $N\le p e^{-c a_*}$ for $0<c\le c_0$, $a_*\ge512$ gives a marked monic irreducible unit polynomial $P$ with $0<\ln M(P)<c$ and degree $d_P<\lceil(ca_*+4)/\ln2\rceil$. [Fourier inverse and the small-totient estimate](../2026-12-14/near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

Indeed suppose the two pairs start at distinct $i,j$ and have common gap $s$. The nonzero differences $y_{i+s}-y_{j+s}$ and $y_i-y_j$ have magnitude at most $K$ and their ratio $A_0/A_1$ in lowest terms reduces to $x^s$. For any nontorsion unit root $\alpha$ of $P$, the rational number $A_0/A_1$ cannot equal $\alpha^s$: the only rational algebraic units are $\pm1$, and these force torsion. Hence $\operatorname{Res}(P,A_1T^s-A_0)$ is a nonzero integer divisible by $p$, giving

~~~math
               Q\le d_P\ln(2K)+s\ln M(P).
~~~

Taking $c=c_0$, the upper bound divided by $Q$ is at most $3c_0/\ln2+o(1)<1$, since $s\le n$ and $a_*\to\infty$. The contradiction proves (7), also for torsion rational ratios.

More generally fix $h\ge2$, $A,C>0$, assume $r\ge n$, and take $W\le\min(r,Cn)$ and $K\le p^{A/a_*}$. If $M>1+T_h W/r$ and $\binom Mh>hW+1$, where $T_h=\max\{t:\varphi(t)\le h\}$, then $N(p,x)\le p\exp(-c_{h,A,C}a_*)$ with $c_{h,A,C}>0$ uniformly at all sufficiently large primes. As above, construct the center $\beta$ and let $w=v_{u+s}/v_u$ for the least selected gap $s$. It has degree at most $h$ and reduces to $x^s$. A torsion $w$ would have order at most $T_h$ and imply $r\le s T_h$, contradicting $M>1+T_h W/r$. Its primitive integer minimal polynomial $R$ satisfies

~~~math
             \ln\|R\|_1\le h\ln2+d h(w)\le h\ln2+6hB .
~~~

The height estimate for radicals of bounded-degree algebraic numbers gives a constant $\kappa_h>0$ such that every $\gamma$ with $\gamma^s$ conjugate to this nontorsion $w$ satisfies $\ln M(\gamma)\ge\kappa_h$, uniformly in $s$ and $w$. It follows by applying the relative abelian height theorem to a suitable power of $\gamma$ over $\mathbb Q(w)$. [Power substitutions at bounded-degree readings](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md#binary-probabilities-from-the-selected-ratio)

If the Fourier inverse supplied $P$ with $c<\kappa_h$, its resultant with $R(T^s)$ would therefore be nonzero and divisible by $p$. Consequently

~~~math
                  Q\le d_P\ln\|R\|_1+sh\ln M(P).
~~~

The right side divided by $Q$ has limit superior at most $c h(6A+C)/\ln2$, using the degree bound above. Taking $c>0$ smaller than $c_0$, $\kappa_h$ and $\ln2/[2h(6A+C)]$ proves the claim. These Fourier estimates concern multipliers selected by the observations in a short progression; the universal frequency count remains open.
