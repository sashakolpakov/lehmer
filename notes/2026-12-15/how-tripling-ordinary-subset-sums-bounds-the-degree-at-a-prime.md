# How tripling ordinary subset sums bounds the degree at a prime

At an odd prime $p$ put $n=\lceil\log_2p\rceil$ and let $x$ have multiplicative order at least $n$. Write $A$ for the binary subset sums of $1,x,\ldots,x^{n-1}$ and $sA$ for the sum of $s$ copies of $A$. Thus the latter set allows digits $0,\ldots,s$. Let $\tau=1.176280818\ldots$ be Lehmer's number. For each fixed integer $s\ge2$, at every sufficiently large prime one has

~~~math
 |A|<\tau^n \quad\Longrightarrow\quad
              \frac{|sA|}{|A|}>
                  \left(1+\frac{s-1}{\tau}\right)^{56}.                \tag{1}
~~~

The fixed-degree discrete Brunn–Minkowski estimate below strengthens (1) to every fixed factor $\kappa<s^{56}$. In particular for all sufficiently large primes doubling multiplies the support by more than $7.2\cdot10^{16}$ and tripling by more than $5.23\cdot10^{26}$ whenever $|A|<\tau^n$. These are increases at the original width and with the same multiplier. The absolute growth of the binary support on the unrestricted list remains open.

## An inverse using one observed support ratio

Put $L=\log p$, $\ell=\log2$, $g=(\log |A|)/n$, $K=|sA|/|A|$, and $m=\lceil16(1+\log_2 K)\rceil$. Assume

~~~math
           g\le \ell/2,\qquad L>m(m+1)\log(8sn).                    \tag{2}
~~~

There is then a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, of degree $d\le m$, such that the equality partitions of all words with digits $0,\ldots,s$ at the original width lift exactly to its algebraic root. The measured data further bound $d$ by

~~~math
    K\ge \left(1+(s-1)\exp\left[-\min\!\left(
                    \log2,\frac{ng}{d\lfloor n/d\rfloor}\right)
                               \right]\right)^d.                        \tag{3}
~~~

In particular $d\le\lfloor\log K/\log((s+1)/2)\rfloor$. The inequality uses the ratio observed at the prime. The preliminary cutoff $m$ only sets the range of (2).

Write $f(j)=|jA|$ and write $2\cdot S$ for scalar dilation. The exact digit identity $(2j-1)A=A+2\cdot((j-1)A)$ gives

~~~math
                   f(2j-1)\le \frac{f(3)}{f(1)}f(j) \quad(j\ge2).
~~~

Indeed Ruzsa's triangle inequality with the intermediate set $2\cdot A$ has first factor $|A-2\cdot A|=f(3)$, since $-A$ is a translate of $A$ and binary digits with weights one and two give all four digits. Its second factor is $|2\cdot(jA)|=f(j)$. Iterating yields $f(2^k+1)\le f(2)(f(3)/f(1))^k$. Plünnecke's inequality gives $f(3)/f(1)\le(f(2)/f(1))^3\le K^3$. [Petridis on Plünnecke's inequality](https://arxiv.org/abs/1101.2532)

Set $T=p^{1/m}$ and $k=\lceil\log_2 T\rceil$. Using $f(2)\le K f(1)$ gives

~~~math
   \log f(\lfloor T\rfloor)
       \le ng+4\log K+\frac{3L\log K}{m\ell}\lt L.
~~~

Here $ng\le(L+\ell)/2<9L/16$, $4\log K\le m\ell/4<L/16$, and the final summand is at most $3L/16$. Consequently the capped sum misses a residue. A signed binary collision of degree at most $\lfloor ng/\ell\rfloor\le n/2$ and a second collision of degree at most $m$ give a common unit factor at $x$. For the second collision use digits through $J=\lfloor\lfloor T\rfloor/(4n)\rfloor$, so $(J+1)^{m+1}>p$ by (2). The shifts of the two relations fit inside width $n$ since $n>4m$. If their common factor were unmarked, rounding in the real basis of these shifts would cover every residue with digits up to $\lfloor T\rfloor$. The common irreducible factor $P$ has $d\le m$, and its conjugates have modulus less than two because it divides the signed monic collision. A cyclotomic factor of conductor $q$ would have $q\le2\varphi(q)^2\le2m^2<n$, contrary to the order assumption. [Two-relation proof with explicit widths](a-finite-degree-cutoff-when-capped-subset-sums-miss-one-residue.md#a-degree-cutoff-that-grows-with-the-prime)

Put $H=\log M(P)$. The ideal and zonotope argument in the same proof bounds the least digit cap covering the group by $3d(pe^{-(n-2d+1)H})^{1/d}+3^d+2$. It also gives $e^{2H}\le4^d$. If $L-nH\le d\log(sn)$, that cap would be at most $3dsn4^d+3^d+2<(8sn)^{m+1}-1<T-1$. We have proved $(sn)^d e^{nH}<p$. Every nonzero algebraic difference between two words of width $n$ and digits through $s$ has absolute norm at most $(sn)^d e^{(n-1)H}$, so cannot vanish at $x$. Algebraic equalities always reduce to modular ones. This proves the full lifting assertion.

## What deleting one power basis costs

We prove (3) over the number field. The argument applies whenever the endpoints of the binary word lie in a rank-$`d`$ lattice and each of the indicated blocks is a basis of that lattice. Identify the order $\mathbb Z[\alpha]$ with its integral power lattice. Any $d$ consecutive powers of the unit form a basis. Take $q=\lfloor n/d\rfloor$ disjoint consecutive blocks of that size.

Choose the lexicographically first binary word for each algebraic endpoint. Draw a word $W$ uniformly from these representatives, so its Shannon entropy is $\log|A|$. Its projection on any set of sites is lexicographically first for its own partial sum among words on those sites. A lexicographic improvement there, keeping the other sites fixed, would improve the original word. Thus each projected word is determined by its partial sum. This is also the representative construction in the projection inequality for sumsets. [Gyarmati, Matolcsi and Ruzsa on sumset size](https://arxiv.org/abs/0707.2707)

For a basis block $J$, let $C$ be the projection on all complementary bits. Summing $H(W_J\mid C)$ over the disjoint blocks costs at most $H(W)$ by the entropy chain rule and the fact that conditioning decreases entropy. Choose a block with $H(W_J\mid C)\le (\log |A|)/q$. In its site order put $h_i=H(W_i\mid C,W_{J,<i})$. These nonnegative numbers sum to $H(W_J\mid C)$ and each is at most $\log2$.

For every vector $`e\in\{0,\ldots,s-1\}^d`$ consider the subset of $sA$ made by using the fixed digit $e_i$ on every nonzero site of $e$ and using $s$ times a binary digit at every remaining site, including all of the complement. Distinct $e$ give disjoint sets modulo $s\mathbb Z[\alpha]$ because the block is a basis. Within a slice, subtraction of its fixed vector and division by $s$ recovers the partial sum on $C$ and the sites with $e_i=0$. It thus recovers the projected canonical word. Its entropy is at least $H(C)+\sum_{e_i=0}h_i$ by the chain rule, so the slice contains at least the exponential of that quantity. Summing over $e$ gives

~~~math
      \frac{|sA|}{|A|}\ge\prod_{i=1}^d
                  \left(1+(s-1)e^{-h_i}\right).
~~~

The function $u\mapsto\log(1+(s-1)e^{-u})$ is decreasing and convex. Jensen's inequality and the cost of the selected block prove (3). At $n=d$ all binary words are distinct, and (3) is an equality for every $s$.

## Lower bounds for the original binary count

For (1), a sequence violating the conclusion has bounded $K$ at the fixed $s$, hence bounded $m$ and eventually satisfies (2). The factors $P$ of bounded degree with all roots of modulus below two form a finite list by their integer coefficient bounds. Pass to a fixed member along a subsequence. Since the native binary growth at every width is at least $\tau^n$ for stable degree at most 55, this member has $d\ge56$. Its native growth rate $h=\lim_n n^{-1}\log|A_n(\alpha)|$ is the infimum over widths by submultiplicativity. The observed strict binary inequality at one lifted width gives $h<\log\tau$. Thus $ng/(d\lfloor n/d\rfloor)\to h$ at this fixed source. Formula (3) yields a lower limit at least $(1+(s-1)e^{-h})^d>(1+(s-1)/\tau)^{56}$, a contradiction. [Native binary bound through stable degree 55](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

Replacing $\tau^n$ by $\exp(n/2002)$ gives the same implication with the larger lower bound $(1+(s-1)e^{-1/2002})^{10^{19}+1}$. Indeed every unit with degree at most $10^{19}$ has $H>1/2000$, and its native binary growth rate is at least $I(H)=(1-e^{-2H})/2>1/2002$. [Powered-discriminant and native estimates](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md)

For a quantitative estimate allowing $K$ to vary, put $h(g)=-\frac12\log(1-2g)$ for $0<g\le\ell/2$. At every such mark and every $s\ge2$ one has

~~~math
 \log K\ \ge\ \min\left\{
 \frac{\ell}{16}\left(\sqrt{\frac{L}{\log(8sn)}}-18\right),
 \ \frac{\log((s+1)/2)}{3}
                    \exp\!\left((2/h(g))^{1/3}\right)\right\}.
~~~

If (2) fails, $\sqrt{L/\log(8sn)}\le m+1\le18+16\log K/\ell$. Otherwise full binary lifting and the native estimate give $g\ge I(H)$ and $H\le h(g)$. Voutier's explicit bound $H>2/\log^3(3d)$, followed by (3), gives the second term. In particular for fixed $s$, subexponential binary growth forces the factor $|sA|/|A|$ to grow without bound. Its logarithm can still be sublinear in $n$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## A longer range for the same observed ratio

The cube covering theorem for weakly stable lattices gives an absolute $C_1$ for which the conclusions of the inverse and (3) already hold under the weaker hypotheses

~~~math
              g\le\ell/2,\qquad L>C_1 m\log(8sn).                    \tag{4}
~~~

In particular the first term in the preceding lower bound for $\log K$ may be replaced by

~~~math
             \frac{\ell}{16}\left(\frac{L}{C_1\log(8sn)}-17\right).
~~~

This gives a ceiling of order $n/\log n$ on the lower estimate for $\log K$ at fixed $s$. The elementary square-root version above has explicit constants and uses only the two-polynomial and Minkowski arguments.

Indeed the Ruzsa iteration still gives $f(\lfloor p^{1/m}\rfloor)<p$ under (4), by the same three upper bounds for its logarithm. Write $C>1$ for the absolute constant in the [single-width inverse, equation (3)](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap). Take $C_1=32(1+\log(2C))$ and put $w=L/(2m)$. Then $w>2L/n$, $w>2\ell+\log(sn)$ and $\lceil C e^w\sqrt{\log(2n)}\rceil< e^{2w}=p^{1/m}$. The missing residue is therefore within the scope of that inverse. It supplies a primitive integral polynomial $F$ vanishing at $x$ and an integer $k$ with

~~~math
    \deg F\le k\le 2m,\qquad
    L>(n-2k)\log M(F)+wk .
~~~

Here $2m<n/4$. Since $w>2L/n$, the displayed inequality gives $\log M(F)<L/n\le\ell$. An irreducible factor $P$ marked at $x$ has nonzero constant term. Its leading and constant coefficients have magnitude one, since each is at most $M(P)\le M(F)<2$. Write $d=\deg P$ and $H=\log M(P)$. A cyclotomic factor of conductor $q$ would have $q\ge n$ and $d=\varphi(q)\ge q/(1+\log_2 q)\ge n/(1+\log_2 n)>2m$. The totient bound follows by sorting the prime divisors of $q$ and multiplying $p_i/(p_i-1)\le(i+1)/i$. The last strict inequality uses $L\le n\ell$ and (4). Thus $P$ is nontorsion, and

~~~math
              L>nH+k(w-2H)>nH+d\log(sn).
~~~

All the cap-$`s`$ equalities lift. Applying (3) now gives $d\le\log K/\log((s+1)/2)<m$. When (4) fails, $L/(C_1\log(8sn))\le m\le17+16\log K/\ell$, giving the replacement first term. [Letwin, Reis and Rothvoss, cube covering bound](https://arxiv.org/abs/2610.29238)

## The full asymptotic factor at fixed degree

Write $A_n(\alpha)$ for the native binary endpoints. At any fixed degree $d$ and every $s\ge2$ there is the additional estimate

~~~math
 \left(\frac{|sA_n(\alpha)|}{|A_n(\alpha)|}\right)^{1/d}
        \ge s-\frac{(s-1)c_d}{\lfloor n/d\rfloor}\qquad(n\ge d),    \tag{5}
~~~

where $c_d$ depends only on $d$. To see the nondegeneracy needed for discrete Brunn–Minkowski, take any nonzero real linear functional on the power basis. In each of the $q=\lfloor n/d\rfloor$ disjoint basis blocks it is nonzero on some column. Its image on the binary sums of these $q$ selected columns has at least $q+1$ values. Indeed a finite set of real values and its translate by a nonzero number together have at least one more value. Thus $A_n(\alpha)$ cannot be covered by $q$ parallel hyperplanes. Apply Theorem 1.2 of van Hintum, Keevash and Tiba to $B=A_n(\alpha)$ and each $jB$ with $1\le j<s$, using $|jB|\ge|B|$. Each addition increases the $`d`$th root of the cardinality by at least $(1-c_d/q)|B|^{1/d}$. This proves (5) and in particular gives $\liminf_n |sA_n(\alpha)|/|A_n(\alpha)|\ge s^d$. [Discrete Brunn–Minkowski, Theorem 1.2](https://arxiv.org/pdf/2306.13225#page=1)

Consequently for every fixed $s$ and $\kappa<s^{56}$, all sufficiently large eligible primes satisfy $|A|<\tau^n\Longrightarrow |sA|>\kappa|A|$. To prove this, a violating sequence has bounded $K$, and the same finite-source extraction as in (1) gives $d\ge56$ and exact lifting at cap $s$. Apply (5). More generally, whenever $g\le\ell/2$ and $\liminf K$ is finite on a sequence of increasing primes, a subsequence attaining that lower limit lifts to one fixed source with $d\le\lfloor\log_s(\liminf K)\rfloor$. In the corresponding assertion at $g<1/2002$ one can use any $\kappa<s^{10^{19}+1}$.

Bounded $K$ gives a second restriction on that same source. Along the extracted subsequence one has

~~~math
             |A_n(\alpha)|\asymp_{P,\sup K}
                  n^{u}e^{nH},\qquad
       \lim_{j\to\infty}\frac1j\log|A_j(\alpha)|=H,                 \tag{6}
~~~

where $u$ counts conjugates on the unit circle. Indeed, choose a fixed even integer $`J>\|P\|_1+4`$ and let $Z_n$ be the real power zonotope with each coefficient in $[-1,1]$. For $n\ge d$ it contains the coordinate unit cube centered at zero. Round each point in $Z_n$ to its nearest point of the integer power lattice. The difference lies in the half-unit cube and the rounded point has a real width-$`n`$ representative of height at most $3/2$. Rounding the cofactor of $P$ gives an integer word of height at most $`(3+\|P\|_1)/2`$, as in the proof of the cap bound (2) in the [missing-residue theorem](a-finite-degree-cutoff-when-capped-subset-sums-miss-one-residue.md#how-a-fixed-source-fills-the-cyclic-group). Thus unit-volume cubes about the attainable signed endpoints cover $Z_n$. Translating the signed digits to the nonnegative cap $J$ proves $|J A_n(\alpha)|\ge\mathrm{vol}(Z_n)$. Conversely disjoint half-unit-radius cubes about the integral binary endpoints fit in $(3/2)Z_n$, giving $|A_n(\alpha)|\le(3/2)^d\mathrm{vol}(Z_n)$. Plünnecke gives $|J A_n(\alpha)|\le K^J |A_n(\alpha)|$, since the measured binary and cap-$`s`$ partitions both lift. This argument at the larger cap $J$ takes place entirely over the number field. At fixed $P$ the volume is comparable to $n^u e^{nH}$, by the product of geometric sums over conjugate moduli and the fixed embedding change of basis. Submultiplicativity gives the limit on all widths, proving (6). [Zonotope volume bound](a-uniform-error-for-reading-the-degree-from-two-prime-field-word-tests.md#volume-in-the-integral-power-basis)

Finally, if $g\to0$ along eligible primes, then for every fixed $s\ge2$ the following unrestricted asymptotic holds:

~~~math
   \liminf\frac{g^{1/3}\log\log(|sA|/|A|)}{\log(1/g)}
                                         \ge 12^{-1/3}.               \tag{7}
~~~

In the range (4), the source satisfies $H\le h(g)=g+O(g^2)$ and $\log K\ge d\log((s+1)/2)$. Louboutin's asymptotic height bound gives $H\ge(9/4-o(1))(\log\log d/\log d)^3$, since $H\to0$ forces $d\to\infty$ by the bounded-degree coefficient census. Consequently $\log d\gg g^{-1/3}$, $\log\log d\ge\tfrac13\log(1/g)-O(1)$ and $\log d\ge(12^{-1/3}-o(1))g^{-1/3}\log(1/g)$. This proves (7) in that range. Outside (4), the linear lower bound for $\log K$ gives $\log\log K\ge\log n-O_s(\log\log n)$. Independently the ordinary binary inverse gives a marked nontorsion unit of degree $d_0\le n$ and log measure at most $g+O(e^{-c/g})$. Applying the same height calculation to $d_0$ gives the required lower bound for $\log n$. The constant in (7) uses the established height theorem. A positive lower bound for $g$ itself is still needed. [Ordinary inverse, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Louboutin's estimate as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

## A finite search for any fixed observed doubling or higher sumset ratio

Fix integers $s\ge2$, a real bound $K_0\ge1$ and $1<T<2$. If every nontorsion algebraic unit of degree at most $D=\lfloor\log_s K_0\rfloor$ has measure at least $T$, then at every sufficiently large eligible prime

~~~math
             |sA|\le K_0|A|\quad\Longrightarrow\quad |A|\ge T^n .     \tag{8}
~~~

The number-field hypothesis is a finite search. In degrees $d\le D$ a candidate below threshold is monic with constant coefficient $\pm1$ and absolute coefficients at most $T\binom di$ at index $i$. For a rational or real algebraic $T$, irreducibility, exclusion of roots of unity and the comparison $M(P)<T$ can all be decided exactly.

To include thresholds above $\sqrt2$, use the same single-width inverse at $w=\log(8sn)$. Put $Q=\lceil C e^w\sqrt{\log(2n)}\rceil$ with its absolute constant $C$. There are two possibilities. If $QA$ covers the group, the Ruzsa iteration with $k=\lceil\log_2 Q\rceil$ gives

~~~math
    |A|\gg_{s,K_0}\frac{p}{(n\sqrt{\log(2n)})^\theta},\qquad
    \theta=
     \begin{cases}3\log_2 K_0,&s=2,
                    \\ \log_2 K_0,&s\ge3 .
     \end{cases}                                                       \tag{9}
~~~

Indeed $f(2)\le K_0 f(1)$, and $f(3)/f(1)$ is at most $K_0^3$ for $s=2$ and at most $K_0$ for $s\ge3$. The right side of (9) exceeds $T^n$ eventually for every fixed $T<2$.

If $QA$ misses a residue, $w>2L/n$ and the inverse supplies $k\le L/w$, a nonzero marked polynomial $F$ and $L>(n-2k)\log M(F)+wk$, at all large $n$. One has $k<n/(1+\log_2 n)$ from $L\le n\log2$. Its marked irreducible factor $P$ is a nontorsion unit of log measure $H<\log2$, by the same totient argument as in (4). Since $w>2H+\log(sn)$, the full cap-$`s`$ partition lifts. The unconditional native estimate (3) thus bounds $d$ in terms of $s,K_0$. The coefficient boxes at $M<2$ now give a fixed finite list. On any sequence of these marks at increasing primes extract one fixed $P$. Equation (5) gives $s^d\le K_0$, and (6) gives native binary rate $h=H$. A strict inequality $|A|<T^n$ at any lifted width on that subsequence implies $h<\log T$, since the native rate is the infimum over widths. This contradicts the assumed degree list, even if one of its measures equals $T$. This proves (8).

For $K_0<s^3$, the degree cutoff is at most two and (8) holds at the endpoint $T=(1+\sqrt5)/2$. Indeed every quadratic unit polynomial is $X^2-tX\pm1$. In the negative-constant case the smallest nontorsion measure is the golden ratio, at $|t|=1$. In the positive-constant case the nontorsion cases have $|t|\ge3$ and measure at least $(3+\sqrt5)/2$. The assertion uses the golden ratio itself as a lower bound. For $K_0<s^2$ there are no nontorsion units in the remaining degrees zero and one. The missing-residue alternative then cannot occur infinitely often, even without prescribing a $T$, so (9) holds at every sufficiently large eligible prime. In particular $|A|\ge p^{1-o(1)}$ in that class.

## Positive density or one of finitely many algebraic sources

For fixed $s\ge2$ and $K_0\ge1$, there is a constant $c(s,K_0)>0$ with the following property at all sufficiently large eligible primes with $|sA|\le K_0|A|$. Either $|A|\ge c(s,K_0)p$, or $x$ is a root of a monic irreducible nontorsion unit polynomial $P$ satisfying

~~~math
 \deg P\le\lfloor\log_s K_0\rfloor,\qquad
 \|P\|_1\le2K_0,\qquad 1\lt M(P)<2,qquad
 \lim_{j\to\infty}j^{-1}\log|A_j(\alpha)|=\log M(P)                 \tag{10}
~~~

at a root $\alpha$ of $P$. Every digit-word equality through cap $s$ at width $n$ agrees at $x$ and $\alpha$. Thus $K_0<s^2$ gives **positive density** for all such marks. For $K_0<s^3$ the only polynomials that can occur on a sequence of vanishing density are $X^2-X-1$ and $X^2+X-1$. The finite search in (8) can still use the larger list specified there.

Suppose the dichotomy fails and take an increasing prime sequence of such failures with $|A|/p\to0$. We have $|A|\ge n$, since the powers at the first $n$ sites are distinct. Also $`A+xA\subseteq2A+\{0,x^n\}`$, so $|A+xA|\le2K_0|A|$. The inverse for sums of dilates therefore gives a fixed finite list of primitive irreducible polynomials $P$ accounting for these $x$. Their leading coefficients are positive, their constant coefficients are nonzero, and $`\|P\|_1\le f_d\prod_{P(\alpha)=0}(1+|\alpha|)\le2K_0`$, with $f_d$ the leading coefficient. Pass to one $P$ of degree $d$ along a subsequence. [Finite catalogue for a small sum of dilates](../2026-12-14/the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md)

Let $W$ be the binary sums on $n+d-1$ sites. Then $|W|\le2^{d-1}|A|=o(p)$ and $|2W|\le3^{d-1}|2A|\le3^{d-1}K_0|W|$. By the diameter theorem of Green and Ruzsa, for every fixed $\epsilon>0$ and all sufficiently large primes in this subsequence some nonzero scalar $t$ sends $W$ into a cyclic interval of length at most $\epsilon p$. Choose $`\epsilon<1/(4s+4\|P\|_1+8)`$. Since $0\in W$, use an integer lift of the interval containing zero, and lift $t x^i$ to $y_i$ in this interval. Every binary subset sum of the $y_i$ is its ordinary integer representative in that interval. Induct on the number of included sites: the sum of the preceding representative and the next $y_i$ differs from the representative of the new modular sum by a multiple of $p$ of absolute value at most $3\epsilon p<p$. [Green and Ruzsa, Theorem 1.2](https://arxiv.org/pdf/math/0403338#page=2)

Write $P=\sum_{j=0}^d f_jX^j$. For $0\le i<n-1$, the integer $\sum_j f_j y_{i+j}$ is a multiple of $p$ of absolute value at most $`\epsilon p\|P\|_1<p`$, so it vanishes. Consequently $w_i=(y_i,\ldots,y_{i+d-1})$ satisfies $w_{i+1}=Cw_i$ for the rational companion map $C$ of $P/f_d$. Its characteristic polynomial is irreducible, and $w_0\ne0$. Therefore $U(C)w_0=0$ if and only if $P$ divides $U$ over the rationals. Indeed a polynomial coprime to $P$ gives an invertible map by Bézout.

For the difference $U$ of two digit words through cap $s$, each coordinate of $U(C)w_0$ has magnitude at most $2s\epsilon p$, by writing the digits as sums of $s$ binary words on the corresponding shifted sites. Modulo $p$ these coordinates are $tx^j U(x)$, $0\le j<d$. Thus $U(x)=0$ in the field if and only if $U(C)w_0=0$ over the integers, giving exact lifting. Since $|A|<2^n$, one nonzero signed binary difference occurs; after removing its initial monomial and choosing its sign, it is monic with constant coefficient $\pm1$. The primitive factor $P$ also has these endpoint coefficients by Gauss's lemma. Its reduction orders are unbounded, so it is noncyclotomic.

We can now apply (5) and (6) along this subsequence with $K\le K_0$. They give the degree and rate in (10). Since the native binary rate is at most $\log2$, one has $M(P)\le2$. Equality would give $|A|\gg_{P,K_0}2^n$ by (6), contrary to the vanishing density. This proves (10) and contradicts the choice of failures. The classification at $K_0<s^3$ follows from the quadratic trace and norm calculation above. [Sharp threshold in the quadratic case](the-first-two-doubling-thresholds-for-ordinary-cyclic-subset-sums.md)

## A degree cutoff at any sparse digit scale

The digit scale at which doubling is observed may itself vary without bound. Fix $s\ge2$ and $K_0\ge1$. For every sufficiently large eligible prime and every integer $t\ge1$, put $B=tA$. If $|sB|\le K_0|B|$, then either $|B|\ge c'(s,K_0)p$ or every equality at width $n$ through digit cap $st$ lifts to one algebraic unit $\alpha$ on a finite list independent of $t$. Its monic irreducible polynomial $P$ satisfies

~~~math
         \deg P\le\lfloor\log_s K_0\rfloor,qquad
         \|P\|_1\le K_0^4,\qquad 1\lt M(P)<2 .                           \tag{11}
~~~

This allows the original ratio $|2A|/|A|$ to grow. In particular, if $\log |A|=o(n)$ on an increasing prime sequence, then $|s(tA)|/|tA|\to\infty$ for **every** choice of positive integers $t$ along which $|tA|/p\to0$. Otherwise (11) gives one fixed nontorsion source on a subsequence. Its native binary rate is at least $(1-M(P)^{-2})/2>0$, contradicting exact binary lifting.

To prove (11), it suffices as before to handle sequences with $|B|/p\to0$. Since $2^n>p$, two distinct binary words of width $n$ always collide. Strip the initial monomial of their difference, and choose the leading sign. The resulting monic signed polynomial $F$ with $F(x)=0$ has degree $f<n$. Multiply the relation by $x^{n-f}$ to express $x^n$ as a signed sum of powers on sites $0,\ldots,n-1$. Therefore $jx^n\in S=B-B$ for every $0\le j\le t$: its signed coefficients have magnitude at most $t$. It follows that $xB\subseteq B+S$ and $xS\subseteq3S$. Since $B$ is centrally symmetric up to translation, $|B+xB|\le|3B-B|=|4B|\le K_0^4|B|$. The finite dilate catalogue applies to $B$, whose size is at least $n$. After passage to a subsequence $x$ is a root of a single primitive irreducible $P$ of bounded degree and coefficient sum at most $K_0^4$.

Use the common set $W=\bigcup_{j=0}^d x^jB$. Since $0\in B\subseteq S$ and $xS\subseteq3S$, one has $W\subseteq3^d S$. Plünnecke and symmetry give $|W|,|2W|\le K_0^{4\cdot3^d}|B|$, so $W$ has vanishing density and bounded doubling uniformly in $t$. Take $`\epsilon<1/(4s+4\|P\|_1+8)`$ and rectify $W$ into the same type of interval as in (10). Use the common scalar there for all $y_i$, the integer representatives of the powers through site $n+d-1$. Each partial digit sum at cap $t$ on a shifted width-$`n`$ window still lies in $W$ modulo $p$. Adding one copy of a power at a time, the same $3\epsilon p$ argument gives its integer sum in the interval, uniformly in the number of additions. Words through cap $st$ are sums of $s$ such words. The companion argument from (10) thus gives exact lifting of the cap-$`st`$ partition, and the signed collision again shows that $P$ is a nontorsion unit polynomial. The native $tA$ contains the native binary $A$, so the same $\lfloor n/d\rfloor+1$ parallel-hyperplane test applies to $tA$ itself. Discrete Brunn–Minkowski gives $\liminf |sB|/|B|\ge s^d$, proving the degree bound. For a fixed sufficiently large even $J$, the native sets satisfy $|JB|\le K_0^J|B|$ and $JB\supseteq JA$. The zonotope lower bound for $JA$ in (6) forces $H<\log2$ on this sparse sequence. This proves (11).

At varying scales one can compute the entire catalogue for thresholds between successive powers of $s$. For any *fixed* monic irreducible nontorsion unit polynomial $P$ with $1<M(P)<2$ and $d=\deg P$, the least possible lower limit of $|s(tA)|/|tA|$ over its eligible reduction sequences with $|tA|/p\to0$ is exactly $s^d$. To see the lower bound, on a subsequence with finite lower limit use (11) and its proof. Any other fixed irreducible polynomial accounting for infinitely many of the same reductions must equal $P$, since otherwise their nonzero integer resultant would have infinitely many prime divisors.

For the upper bound take $t=n$. In the power basis the native digit count has the uniform large-cap estimate

~~~math
 |tA_n(\alpha)|= (t/2)^d\,\mathrm{vol}(Z_n)
                    \big(1+O_P(1/t)\big)\qquad(n\ge d).
~~~

For even $t$ translate to signed digits of cap $t/2$. Unit-volume cubes about the integral endpoints fit in $((t+1)/2)Z_n$. Conversely round each point in $`((t-\|P\|_1-1)/2)Z_n`$ to the nearest integer power-basis point. It has a real word of height at most $`(t-\|P\|_1)/2`$ since the initial columns form the identity. Cofactor rounding gives an integer word of height at most $t/2$. The cubes about these attainable points cover that inner body. Odd caps lie between the two adjacent even caps, which changes the additive error by at most one. This proves the estimate, so the native ratio at $t=n$ tends to $s^d$.

For this fixed $P$ and $t=n$, the norm bound $(sn^2)^d M(P)^{n-1}<p$ holds at all sufficiently large primes. Both digit counts lift at every residue root and $|nA|=o(p)$ by the native volume upper bound $\mathrm{vol}(Z_n)\ll_P n^u M(P)^n$. Completely split primes have positive density. In any dyad $(X,2X]$, primes with some residue root of order less than $n$ divide the product of the nonzero integer norms of $\alpha^i-1$ for $i\le\lceil\log_2(2X)\rceil$. This product has logarithmic magnitude $O_P((\log X)^2)$, so only $O_P(\log X)$ primes are removed. Thus there is an eligible sparse sequence attaining the claimed lower limit.

Consequently for $K_0$ strictly between two successive integer powers of $s$, the fixed monic irreducible nontorsion sources admitting infinitely many sparse reductions with $|s(tA)|\le K_0|tA|$ at some positive digit scales are **exactly all** such units of degree $d\le\lfloor\log_s K_0\rfloor$ and measure below two. Summing one $z^d$ per polynomial gives a finite generating polynomial computable by the coefficient boxes at threshold two. At an endpoint $K_0=s^d$, the lower-limit test and the exact inequality at finite primes can differ. In the quadratic case the explicit golden-ring counts settle this distinction even at $t=1$: both golden polynomials pass at $K_0=s^2$. Replacing $x$ by $-x$ translates each digit set by reversing the digits on all odd sites, and roots of order at most $2n$ can be removed by the same norm-product estimate. The exact generating polynomial for sparse sources is zero for $1\le K_0<s^2$ and $2z^2$ for $s^2\le K_0<s^3$, both for the ordinary binary scale and when the scale is chosen freely. [Golden-ring count at the endpoint](the-first-two-doubling-thresholds-for-ordinary-cyclic-subset-sums.md)

For $s^3<K_0<s^4$, the generating polynomial **with freely chosen digit scale** is

~~~math
                            2z^2+16z^3 .
~~~

Here is an exact enumeration. An irreducible cubic unit cannot have a conjugate on the unit circle. A real one would be $\pm1$, and a nonreal pair there would force the third conjugate to be $\pm1$ by the norm. After inversion if necessary, there is just one conjugate outside the unit circle. It is real. Choose its sign so that this conjugate is $\beta>1$. The measure bound gives $\beta<2$. These sign and inversion choices are unique.

Write its polynomial as $Q=X^3-aX^2+bX+c$, with $c=\pm1$. The sum of the other two conjugates has absolute value less than two, hence $-1<a<4$. Since both are inside the unit circle, $Q(-1)<0$, $Q(1)<0$ and $Q(2)>0$. Thus

~~~math
           \max(c-1-a,\,2a-4-c/2)\lt b\lt a-1-c .
~~~

For $a=0,1,2,3$ these integer inequalities give exactly $(a,b,c)=(0,-1,-1),(1,-1,-1),(1,0,-1),(2,1,-1)$. Their cubic discriminants are respectively $-23,-44,-31,-23$. Each has a single real root in $(1,2)$ and a conjugate pair of modulus $\beta^{-1/2}<1$. The only possible rational roots $\pm1$ have already been excluded by the strict sign tests, proving irreducibility. Each representative yields four distinct polynomials by sign and inversion, giving sixteen cubics. At $K_0=s^3$ their optimal lower limit equals the threshold, and the enumeration leaves open which cubics satisfy the exact inequality infinitely often. The cubic count on the open interval also leaves the ordinary scale $t=1$ undetermined.
