# Ordinary binary growth from signed windows with large dyadic periods

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Let $Y_j$ be the number of binary subset sums of $1,x,\ldots,x^{j-1}$ and put $g=(\ln Y_n)/n$. A window of length $L$ and positive stride $h$ admits a signed return if $\sum_{j=0}^{L-1}\epsilon_j x^{hj}=0$ for some $\epsilon_j\in\{-1,1\}$. Any common shift of its exponents is allowed. Write $w=hL$ for the exponent at the site immediately beyond the window.

Take any nonempty collection of returning windows and let $u$ be the odd part of the gcd of their $w$'s. The gcd and every individual $w$ can grow with $n$. At a window we allow two signings $\epsilon,\epsilon'$ giving zero and any $\sigma\in\{\pm1\}$. The number of discrepancies is
~~~math
           B_i=\#\{1\le j<L:\epsilon_j\ne\sigma\epsilon'_{j-1}\}.
~~~
Put $B=\max_i B_i$. The same signing may be used twice, in which case $B_i$ counts changes from a constant or alternating sign pattern. Using distinct signings permits arbitrarily many changes in the individual patterns.

* **At every eligible prime**, if $w_i\le2n$, $u\le9$ and $B\le32767$, then $Y_n>e^{n/55}$. More generally for fixed $C,u_0,B_0$, whenever $w_i\le Cn$, $u\le u_0$ and $B\le B_0$, one has $Y_n\ge e^{c(C,u_0,B_0)n}$ with a positive constant throughout sufficiently large primes.
* With fixed $C,u_0$ but arbitrary signings, any sequence of such marks with $g\to0$ satisfies
~~~math
       \ln(2+B)\ge(\ln 2-o(1))\frac{\ln(1/g)}g,\qquad
       g\ge(\ln 2-o(1))\frac{\ln\ln(2+B)}{\ln(2+B)}.                  \tag{1}
~~~
  In particular a single signed dyadic-length interval of arbitrary sign complexity, of length $L\to\infty$ with $L\le Cn$, gives the latter lower bound with $L$ in place of $2+B$. This improves the degree-based cubic logarithmic scale on this class of individual inputs.
* If $b=\lfloor\log_2 n\rfloor$ and $Y_b\le e^{b/4}$, the collection with $w_i\le Cn$ and $u\le u_0$ gives a **positive original-width exponent at every sufficiently large prime**, with no sign-complexity restriction:
~~~math
       g\ge \tfrac12(1-e^{-2H_*})-o(1),\qquad
       H_*=\min\left(\frac{\ln2}{4u_0},\frac{\ln2}{C}\right).           \tag{2}
~~~
  Only one signing per window is needed for this conclusion.
* At every prime one local collision of bounded weight and span at most a fixed small multiple of $n/\ln n$ also removes the sign-complexity restriction at full width. Without such a local collision every prefix through this range already has positive exponential growth. The quantitative versions are (6)–(8).
* On a density-one set of primes the sign-complexity restriction can instead be removed simultaneously for all eligible multipliers and all windows of $L\le(1-\delta)n$ sites and $w\le Cn$, for any fixed $0<\delta<1$. A probabilistic version below permits $L\ge n$.

The earlier cyclic-cut argument uses the unipotent reduction at two in a special case. The obstruction here uses several arbitrary odd parts through their gcd, compares potentially unrelated signings on an overlap, and quantifies how many discrepancies a slow multiplier would need. [Cyclic-cut and exchange criteria](which-support-exchanges-and-cyclic-cuts-can-both-return.md#exchanges-determine-a-common-period)

## A matrix congruence at two

Suppose $P$ is the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg P$ and $H=\ln M(P)$. If $\bar P=P\bmod2$ divides every $T^{w_i}-1$, then
~~~math
                             H>\frac{\ln2}{4u}.                         \tag{3}
~~~
Indeed every residual root has odd order dividing $u$, and each root multiplicity is at most $d$. Taking $2^k$ to be the least power of two at least $d$, we get $\bar P\mid (T^u-1)^{2^k}$. The companion matrix $A$ over the integers satisfies $A^{u2^k}\equiv I\pmod2$, and hence $A^{2u2^k}\equiv I\pmod4$. The determinant of $A^{2u2^k}-I$ is nonzero since the roots are nontorsion. Its absolute value is at least $4^d$ and at most $2^d e^{2u2^kH}$ by taking the product at the conjugates. Since $2^k<2d$, (3) follows, including repeated residual roots.

For each pair of signings at a window define $E(T)=\sum_{j<L}\epsilon_j T^{hj}$, define $E'$ using $\epsilon'$, and use the integer polynomial
~~~math
               F(T)=E(T)-\sigma T^h E'(T).
~~~
Its span is $w=hL$, its two endpoint coefficients are signs, all internal coefficients are zero or $\pm2$, and its coefficient one-norm is exactly $2+2B_i$. Thus $F(x)=0$ and $F\bmod2=1+T^w$. Alternatively, a single signing gives the polynomial $(1-T^h)E$ with the same reduction, regardless of the signing's complexity.

## Lifting the return at its actual cost

At $g\le1/55$ and $n\ge256$, the all-prime inverse supplies a nontorsion unit $P$ vanishing at $x$ mod $p$, with $d\le(\ln p)/12$ and $H<3/160$. If $P\nmid F$, then its nonzero resultant with $F$ is divisible by $p$ and has log absolute value at most $d\ln(2+2B_i)+w_iH$. For $B\le32767$ and $w_i\le2n$ this is at most
~~~math
  (\ln p)\left(\frac{16\ln2}{12}
                 +\frac{2(3/160)}{(255/256)\ln2}\right)<\ln p .
~~~
Therefore $P\mid F$ for every window, while (3) gives $H>\ln2/36>3/160$ if $u\le9$. For $n\le255$ the lower bound $Y_n\ge n+1$ gives the claim directly. Indeed adding a nonzero direction grows any proper nonempty set in the prime group by at least one. [Fixed-scale inverse with constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

On a sequence with $g\to0$, the height- and degree-sensitive all-prime inverse provides a marked $P$ with
~~~math
                 H\le (1+o(1))g,\qquad
                 d/n\le (1+o(1))g/\ln(1/g).
~~~
If $u$ is bounded, (3) rules out $P$ dividing all the $F$'s. A nonzero resultant at one window must then give
~~~math
      \frac{\ln p}{n}\le (d/n)\ln(2+2B)+C H .
~~~
Since $\ln p/n\to\ln2$, bounded $B$ is impossible and the first inequality of (1) follows. To invert it put $v=\ln(2+B)$. If $g\ge 2\ln v/v$ the asserted bound is immediate. Otherwise $\ln(1/g)\ge\ln v-\ln(2\ln v)$, proving the second inequality. The function $\ln\ln t/\ln t$ decreases for sufficiently large $t$, so it also gives the stated conclusion for a single window using $B\le L-1$. With $u$ growing, the same proof gives a dichotomy: either $ug\ge(\ln2-o(1))/4$ along the indices with $P$ dividing every $F$, or the resultant lower bound and (1) hold along the remaining indices. [All-prime degree and height budgets, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For (2), the short-prefix theorem gives a nontorsion marked $P$ with $d<b$, $H\le(\ln2)/2$, exact transfer of the full $n$-site binary equality partition, and $g\ge(1-e^{-2H})/2$. At a window we now use $E$ itself. Its coefficient one-norm is $L\le Cn$. If $P\nmid E$ then $\ln p\le d\ln(Cn)+CnH$, giving $H\ge\ln2/C-o(1)$. Otherwise, if all $E$ are divisible by $P$, then $(1-T^h)E\equiv1+T^w\pmod2$ shows that (3) applies. These alternatives prove (2). [Short-prefix mark and exact transfer](a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md#two-consequences-for-the-original-prime-cycle)

## When many signings return at an individual prime

Write $\rho_i$ for the probability that independent fair signs give zero at the $i$th window. If $\rho_i>0$ and $L_i\ge2$, two returning signings for that same window can be chosen with
~~~math
      B_i\le 1+\sqrt{2(L_i-1)\ln(1/(2\rho_i))}.                       \tag{4}
~~~
No sign pattern is prescribed. The reduction in cost comes from comparing an admissible prefix to an admissible suffix, even when both are highly variable.

Indeed project the $2^{L_i}\rho_i$ returning words either to their first or to their last $L_i-1$ signs. Both projections preserve their cardinalities, since fixing $L_i-1$ signs leaves at most one successful choice of the last sign in an odd prime field. These two sets have density $a=2\rho_i$ in the $(L_i-1)$-cube. For a uniform cube point the distance to the first set is 1-Lipschitz in each independent coordinate. The lower-tail bounded differences inequality applied at distance zero bounds the mean by $\sqrt{(L_i-1)\ln(1/a)/2}$. The upper-tail bound at that mean plus $\sqrt{(L_i-1)\ln(1/a)/2}+1$ leaves a fraction strictly below $a$ beyond that distance. Some point of the second set lies within the claimed distance of the first. Lift the two points to returning words, take $\sigma=1$, and apply (1). The case $a=1$ gives distance zero directly.

For example suppose $C,u_0$ are fixed, $J=\max_i L_i\to\infty$ and every window has $\ln(1/\rho_i)\le J^{\theta+o(1)}$ for fixed $0\le\theta<1$. Then at these individual primes
~~~math
      g\ge\left(\frac{2\ln2}{1+\theta}-o(1)\right)
                   \frac{\ln\ln J}{\ln J}.                              \tag{5}
~~~
In fact (4) gives $B\le J^{(1+\theta)/2+o(1)}$ and (1) gives (5) on any sequence on which $g$ tends to zero. A subsequence on which $g$ stays bounded below also satisfies (5) eventually. In particular polynomially small signing probabilities give the coefficient $2\ln2$. This conclusion concerns full signed returns, allowing all coefficient changes.

## Arbitrary sign complexity with one local collision

Continue to assume $w_i\le Cn$ and $u\le u_0$, but allow the signs in all the returning windows to be arbitrary. Suppose at the same mark two ordinary words agree on the powers in a consecutive interval of at most $j\le\gamma n/\ln n$ positions and differ on at most $K$ sites. Fix $0<\gamma<\ln2$ and $K\ge2$. Then at the **full** original width
~~~math
  g\ge \min\left(1,\frac{2(\ln2-\gamma)}{\ln K}\right) I(h_0)-o(1),
  \qquad
  h_0=\min\left(\frac{\ln2}{4u_0},\frac{\ln2-\gamma}{C}\right),       \tag{6}
~~~
where $v(H)=\sqrt{1-e^{-2H}}$ and
~~~math
 I(H)=\tfrac12\big((1+v(H))\ln(1+v(H))+(1-v(H))\ln(1-v(H))\big).
~~~
The binary words in this condition are distinct and their equality is restricted to the indicated sites. For example a signed dyadic interval with $w\le2n$, together with a local collision of at most 256 sites in an interval of width $(\ln2)n/(4\ln n)$, forces $Y_n>e^{n/40}$ for all sufficiently large primes. There is no bound on the number of sign changes in the dyadic interval. Indeed $I(H)\ge(1-e^{-2H})/2$, and in this example (6) is at least $(3/16)(1-2^{-1/2})/2-o(1)$.

There is also a positive result at shorter widths without assuming any local collision. For every fixed $0<\gamma<(2/3)\ln2$, and all $1\le j\le\gamma n/\ln n$, one has
~~~math
                 \frac{\ln Y_j}{j}\ge I(h_0)-o(1).                    \tag{7}
~~~
This includes $j=\lfloor\log_2 n\rfloor$ at each individual prime. If $g\to0$, in fact the **fair min-entropy** at all these prefixes satisfies
~~~math
 -\frac1j\ln\max_z\Pr\left(\sum_{i<j}U_i x^i=z\right)
      \ge\ln2-\exp\left(-\frac{2(\ln2-\gamma)\ln2-o(1)}{g}\right).   \tag{8}
~~~
Every signed collision on such an interval then has at least $\exp((2(\ln2-\gamma)\ln2-o(1))/g)$ occupied sites. Thus in the unresolved full-width case the initial words are nearly injective in the quantitative sense of (8). The bound also applies to a translated interval since multiplying every power by the same nonzero scalar preserves the equality partition.

To prove these estimates take any signed local collision, remove its initial monomial and normalize its leading sign. It supplies a monic integer host of degree below $j$ with constant coefficient a sign. Choose a marked irreducible factor $P$ whose reduction vanishes at $x$. It has $d<j$ and $H\le\tfrac12\ln K$ by Parseval and Jensen if the collision has at most $K$ occupied sites. With no imposed weight use $K=j$. The marked factor is nontorsion: if $P=\Phi_s$ then $R=\operatorname{ord}_p(x)$ divides $s$ and $d=\varphi(s)\ge\varphi(R)$. The elementary estimate $R/\varphi(R)\le1+\log_2 R$ follows by ordering the prime divisors of $R$. As $R\ge n$, this forces $d\ge(\ln2-o(1))n/\ln n>j$.

For this factor, either it divides every returning window polynomial $E$, giving (3), or one nonzero resultant gives $\ln p\le d\ln(Cn)+CnH$. Hence $H\ge h_0-o(1)$ uniformly. Put $a_n=\ln2-\gamma-(\ln n)^{-1/2}$ and $t=\lfloor n\min(1,a_n/H)\rfloor$. All binary partitions at width $t$ agree at $x$ and at a complex root of $P$, since
~~~math
                    d\ln t+(t-1)H\le n(\gamma+a_n)<\ln p .
~~~
The native largest atom at any width $t$ is at most $e^{-t I(H)}$, so $g\ge(t/n)I(H)$ by restriction to the first $t$ bits. With fixed $K$ this proves (6). The native estimate holds for every nontorsion algebraic unit and $I(H)$ increases to $\ln2$. [Native estimate for the largest binary fiber](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For (7), an interval with no collision has $Y_j=2^j$. Otherwise $K=j$ gives $H\le\tfrac12\ln j$. At $\gamma<(2/3)\ln2$ the partitions also coincide at $j$ because $d\ln j+(j-1)H\le\tfrac32j\ln j<\ln p$. This proves (7), with the same lower bound for the min-entropy per bit. For (8), on a sequence with $g\to0$, $g\ge(t/n)I(H)$ and $H\ge h_0-o(1)$ force $H\to\infty$ uniformly over all these possible factors. In particular $gH\ge a_n I(H)-O(H/n)=(\ln2-\gamma)\ln2-o(1)$. The loss $\ln2-I(H)$ is the binary entropy at $(1-v(H))/2$, bounded by $O((1+H)e^{-2H})$. This proves (8). Finally $K\ge e^{2H}$ gives the support claim.

## Arbitrary signings throughout almost all primes

Fix $C,u_0$ and $0<\delta<1$. On a dyad $X=2^{n-1}<p<2X$ use the common arithmetic catalogue for all eligible marks with $g\le s$, where $s>0$ is fixed sufficiently small in terms of $\delta,u_0$. It has at most $e^{\kappa(s)n}$ nontorsion unit polynomials, $\kappa(s)\to0$ as $s\downarrow0$. Each mark is covered by a catalogue entry of degree at most $n$ and height at most $s+O(e^{-c/s})<\ln2/(4u_0)$. Discard entries outside these degree and height bounds. Take $\kappa(s)<\delta\ln2/4$. [Common slow-source catalogue, equation (3)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For each window parameter pair $h,L$ with $hL\le Cn$ and $L\le(1-\delta)n$, list all $2^L$ signings. There are only polynomially many parameter pairs. For each signing $E$ and each catalogue entry $P$ with $P\nmid E$, exclude the primes in this dyad dividing the nonzero resultant. Its log absolute value is at most $n\ln(Cn)+O_C(n)$, so this costs $O_C(\ln n)$ primes. Over the whole list at most $X^{1-\delta/2}$ primes are excluded for sufficiently large $X$. At every retained prime all the returning windows must therefore be divisible, for their actual signings, by the same marked $P$ whenever $g\le s$. Formula (3) contradicts its height bound if $u\le u_0$. Thus $g>s$ at those primes.

More generally choose **any one probability distribution on the signings at each parameter pair** in advance for each dyad. We permit all $L$ with $hL\le Cn$, including $L\ge n$. Outside at most $X^{1-\delta/2}$ primes, the following implication holds simultaneously at all eligible multipliers. Suppose windows with odd gcd part at most $u_0$ each have probability at least $X^{-1+\delta}$ of a signed return under their respective distributions. Then $g>s$. To prove this, for each $P$ and window sum over dyadic primes the probability of drawings $E$ with $P\nmid E$ and $p\mid\operatorname{Res}(P,E)$. This sum is $O_C(\ln n)$ by the same resultant estimate and linearity. Exclude primes where any such probability reaches $X^{-1+\delta}$. Markov's inequality, the polynomial number of windows and the catalogue bound give the claimed exception count. If $g\le s$, at least one returning draw at each specified window would then have $P\mid E$, giving (3) as before. The choice of the windows can depend on the mark, while the distributions cannot. These results still leave open the case in which the necessary signed returns do not occur.
