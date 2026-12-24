# Retained ordinary minima at arbitrarily slow rates

## A test at one length and its double

Put $`A_v(z)=\sum_{i=0}^{v-1}\{0,z^i\}`$ and $`S_v(z)=\ln|A_v(z)|`$. Write $`\mathfrak m_n`$ for the minimum of $`S_n`$ over nontorsion algebraic units. For large $n$ this is also the log minimum using $n^3$-bit primes and orders at least $n^3$ by the [ordinary minimum formula](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial).

Take a prime $p>2^{n-1}$ and a multiplier $x$ of order at least $n$ modulo $p$. Put

~~~math
 A=A_n(x),\quad S=\ln|A|,\quad s=S/n,\quad L=\ln(1/s),\quad J=\ln n,
 \qquad T=2S-S_{2n}(x).
~~~

Let $n\to\infty$ and $s\to0$ at any rate. Fix $`0<\epsilon<1`$. Assume

~~~math
         S\le(2-\epsilon)\mathfrak m_n,\qquad
         \frac{T}{S}\left(1+\frac{J s^{1/3}}{L}\right)=o(1).          \tag{1}
~~~

In particular this allows $T\ll S/J$. The restriction on $T$ can be checked at the input itself. We give the application to minima below.

**Theorem.** The native gcd of the [common lift](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) has exactly one nontorsion irreducible factor $P$, of multiplicity one. It vanishes at $x$ modulo $p$. Let $\alpha$ be a root, $d=\deg P$, $H=\ln M(P)$ and

~~~math
     X=S-nH,\qquad W=Xs^{1/3}/L,\qquad R=Xs/L,
     \qquad E=(d+R)\left(s^{1/6}+\sqrt{X/S}\right).
~~~

Then

~~~math
      0\lt X\asymp T,\qquad H\sim s,\qquad d\ll W,\qquad X\ll dJ .
                                                                         \tag{2}
~~~

Every partition of words by equality of evaluations at $\alpha$ agrees with the one at $x$ for digits $0,\ldots,h$ in width $v$ whenever $`vH+d\ln(hv)<\ln p`$. This includes $v=n,2n$ and all integers $h\le\exp(cn/d)$ for an absolute $c>0$.

There is a nonnegative integer $a$ with

~~~math
       \boxed{\displaystyle
        a\ll \frac dL+\sqrt{dR}+R,\qquad d+a\ll d+R\ll W.}            \tag{3}
~~~

For $v\ge n/2$ let $B$ be the image of $`A_v(\alpha)`$ under any additive homomorphism from $\mathbb Z[\alpha]$, and $r$ the free rank of the image of that ring as an additive group. Uniformly for integers $b\ge h\ge1$,

~~~math
      r\ln(b/h)-O(E)\le \ln\frac{|bB|}{|hB|}
                 \le (d+a)\ln(b/h)+O(E).                              \tag{4}
~~~

One can take $r=d$ whenever the two counts lift exactly, including the stated range at $x$. Thus at every integer stride $t\ge2$ and for every $k\ge2$, $h\ge1$,

~~~math
 \begin{aligned}
     \ln\frac{|khA|}{|hA|}&\ll (d+Xs/L)\ln k\ll \frac{Ts^{1/3}}{L}\ln k,
      \\ S-\frac1t S_n(x^t)&\gg\frac{L}{s^{1/3}}\ln\frac{|2A|}{|A|}.
 \end{aligned}                                                         \tag{5}
~~~

The second bound follows from $`S_n(x^t)\le S_{tn}(x)\le tS-\lfloor t/2\rfloor T`$. This removes the rate cutoff of the [general power-loss estimate](a-logarithmic-factor-between-power-loss-and-doubling.md#the-finite-statement) under (1).

In particular $Xs=o(dL)$ implies $a=o(d)$ and $E=o(d)$. In this case

~~~math
      \ln\frac{|khA|}{|hA|}=(1+o(1))d\ln k
                    \qquad(k\ge2,\ kh\le\exp(cn/d)).                 \tag{6}
~~~

By (2) this holds whenever $s=o((\ln\ln n)/\ln n)$. The [earlier retained-length estimate](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) has error $O(W/L)$ for doubling. Here the extra degree in (3) is $O(W/L)$ and can be smaller when $d$ is small compared with $W$. All implied constants may depend on $\epsilon$.

## Excluding the other nontorsion factors

Write $`H_F=\ln M(F)`$ and let $`E_F(w)`$ denote the log covolume of the first $w$ coefficient shifts of $F$ less $`wH_F`$. Use the native gcd $`G_*`$ and $`X_*=S-nH_{G_*}`$ of the [common lift (1), (6), (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). That argument gives

~~~math
   0\lt X_*\ll T,\quad E_{G_*}(n)\ll X_*,\quad
   (\deg G_*)L\ll X_*,\qquad
   (\deg\beta)L\ll X_*s^{1/3}
~~~

for **every** nontorsion root $\beta$ of $`G_*`$. For the last assertion its proof uses the binary support modulo $`G_*`$ in width $`\lceil X_*/s\rceil`$ as an upper bound for the support at any such root. The polynomial is monic with unit constant term, and every factor marked at $x$ is nontorsion.

For any nontorsion unit $\beta$ of degree $d'$ and log measure $H'$ with $d'J=o(S)$, minimality and [norm packing](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) give

~~~math
       S/(2-\epsilon)\le\mathfrak m_n\le S_n(\beta)
                       \le nH'+d'\ln(8n),\qquad
       H'\ge \left(\frac{1}{2-\epsilon}-o(1)\right)s.                \tag{7}
~~~

By (1) this applies to all the indicated factors. Two of them, counting multiplicity, would give $`H_{G_*}>s`$. Thus $`G_*=P C_*`$ with $`C_*`$ cyclotomic, allowing products and the empty product. In particular $`X=X_*`$ and $dJ=o(S)$. By [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison),

~~~math
                            E_P(n)\ll X .                               \tag{8}
~~~

For a nonzero difference at $\alpha$ of two words of width $v$ on digits through $h$, the absolute norm is at most $e^{vH}(hv)^d$ by the product over conjugates. If the difference vanishes at $x$ modulo $p$ this norm is divisible by $p$. This proves the partition claim. Now (7) at $\alpha$ gives $X\ll dJ$. The [native lower bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $`S_{2n}(\alpha)\ge 2nH`$ since its rate is at most $s$. Consequently $T\le2X$, proving (2).

## Choosing a stable multiple

Write $`P(T)=P_0(T^u)`$ with $u$ maximal. Put $\theta=\alpha^u$, $`d_0=d/u`$, $`X_0=X/u`$. Then $`P_0`$ is the minimal polynomial of $\theta$ with degree $`d_0`$ and log measure $H$. Each prime power map $z\mapsto z^q$ with $q$ prime preserves the degree of $\theta$. Indeed let $e=[\mathbb Q(\theta):\mathbb Q(\theta^q)]$. If $e=q$, the minimal polynomial of $\theta^q$ composed with $T^q$ equals $`P_0`$, contradicting maximality. If $`1<e<q`$, the relative norm $z$ of $\theta$ satisfies $z^q=(\theta^q)^e$. Bézout gives a $q$-th root $\gamma$ of $\theta^q$ in the smaller field. This is a nontorsion unit of degree at most $`d_0/e`$ and log measure at most $H/e$ by absolute height, contradicting (7).

The residue classes modulo $u$ are orthogonal for the shifts of $P$, so $`E_{P_0}(\lfloor n/u\rfloor)\le E_P(n)/u\ll X_0`$. Also $`d_0 L\ll X_0 s^{1/3}`$, whence $`X_0\to\infty`$. Take

~~~math
          M=\lceil C X_0/s\rceil,\qquad \lambda=\sqrt s
~~~

with a sufficiently large fixed $C$. We have $2M=o(n/u)$. At widths $M\le w\le2M$ minimize $`\ln\det V+\lambda(w-\mathrm{rank}\,V)`$ among sublattices of fitting shifts of $`P_0`$, choosing greatest rank at ties. The full lattice costs at most $`wH+O(X_0)`$ by (8). Thus the initial codimension is $O(M\sqrt s)=o(M)$. The [consecutive width argument](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) gives equal codimensions at some $m,m+1$ in this interval and a primitive multiple $`G=P_0 C_0`$ with nonzero constant term whose fitting shifts are the optimizer at $m$. Write $`a_0=\deg C_0`$, $`D_0=d_0+a_0`$, $`g=m-D_0\sim m`$. Optimality gives

~~~math
       E_G(g)+(\lambda-H)a_0+gH_{C_0}\le E_{P_0}(m-d_0)\ll X_0 .     \tag{9}
~~~

Hence $`H_{C_0}\ll s/C`$ with constant independent of $C$, so $G$ has unit ends and we take it monic. The $m$ power columns modulo $G$ contain $`\lfloor m/D_0\rfloor`$ disjoint unimodular bases. The [complementary Gram identity and determinant bound](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length) give $`D_0\ln(m/D_0)\ll X_0`$ with constant allowed to depend on $C$. As $`D_0/m\ll\sqrt s`$, this gives $`D_0\ll X_0/L`$.

Every nontorsion root $\beta$ of $G$ has $`S_m(\beta)\ll X_0`$ by the [binary bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) using the fitting shifts of $G$ and the codimension just proved. The [degree bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) gives $`(\deg\beta)L\ll X_0 s^{1/3}`$, so (7) applies. Choosing $C$ large enough makes $`H_{C_0}<s/2`$. Thus $`C_0`$ is cyclotomic. This argument only uses (7) for factors of small degree.

## Optimizing the two widths in the mixed estimate

Suppose $`a_0>0`$. Put $`Y=E_{C_0}(g)`$. By (9), cyclotomic removal and the disjoint bases bound,

~~~math
        a_0\ln(g/a_0)\ll Y\ll X_0,\qquad \ln(g/a_0)\ge L-O(1).
~~~

Choose the prime interval $[Q,2Q]$ with

~~~math
          Q=\min\left\{c_0 L/s,\sqrt{X_0 L/(d_0s)}\right\},
          \qquad Z_0=X_0 L/Q+d_0 Qs ,
~~~

where $`c_0>0`$ is sufficiently small. Since $`d_0L\ll X_0s^{1/3}`$, we have $\ln Q\asymp L$, $`Qs\le c_0 L`$ and $`Z_0\ll X_0s+\sqrt{X_0d_0sL}`$. Put $v=g-b$ with $1\le b\le g/2$ and $`\ln(b/a_0)\ge\tfrac15\ln(g/a_0)`$. We use

~~~math
    E_G(g)\ge E_{P_0}(v)+c_1Y
           -O\left(\sqrt{Z_0Y}+a_0 Qs+d_0Y/v+d_0+a_0\right).         \tag{10}
~~~

Here are the parameters for the [mixed term and degree comparison](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#a-mixed-term-at-all-the-needed-widths). They also verify the estimate when $Qs$ grows with $L$.

* The [angular width bound (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_{C_0}(b)\gg Y`$, $`E_{C_0}(2qv)\ll Y`$ and $`E_{P_0}(2qv)\ll X_0`$ throughout the prime interval. Indeed $`\ln(v/d_0)\gg L`$ and the additive degree error for $`C_0`$ is absorbed by disjoint bases at $b$.
* Use the [density comparisons (6)–(10)](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors) with source $`P_0`$. Its potential error is $`O(X_0/v)=O(s)`$. All primes preserve degree and the powers are pairwise coprime by their different measures. Each pushed density has squared norm $`O(X_0+d_0Qs)=O(X_0)`$ and distinct pairings are at most $`O(d_0 Qs)`$. The average over $\gg Q/L$ primes has squared norm $`O(Z_0)`$.
* The [cyclotomic correction (8)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides) has excess $O(Y/q)$ at $v$, so its individual pairing costs $`O(\sqrt{X_0Y/q})`$. The average pairing costs $`O(\sqrt{Z_0Y})`$. The quotient and potential errors are $`O(a_0 Qs+d_0Y/v)`$. Testing the density maximum for $G$ by the sum of the two optimizers at $v,b$ gives (10), including its degree errors. The constants are uniform for small fixed $`c_0`$ and sufficiently large $n$.

Absorb the $`a_0 Qs`$ term by choosing $`c_0`$ small, since $`Y\gg a_0L`$. Also $`d_0/v=o(1)`$. Using (9), the square inequality and concavity yields

~~~math
          Y\ll Z_0+d_0+X_0(a_0+b)/v .                               \tag{11}
~~~

First take $b=\lfloor g\sqrt{s}\rfloor$. This meets the logarithmic requirement and yields $`a_0\ll X_0s^{1/3}/L`$ since $`Z_0\ll X_0s^{1/3}`$ and $`a_0/g\ll s/L`$. Now $`\ln(g/a_0)\ge4L/3-O(1)`$, so $b=\lfloor gs\rfloor$ also meets the requirement. It gives

~~~math
      a_0\ll \frac{d_0}{L}+\sqrt{\frac{d_0 X_0 s}{L}}+
                                     \frac{X_0s}{L}.
~~~

This holds also for $`a_0=0`$. Multiplication by $u$ proves (3) for $`a=ua_0`$.

## The same error for all alphabets and additive images

Return to $G(T^u)$, of degree $D=d+a$, at width $`m_*=um\asymp X/s`$. By [optimality and orthogonal sums](a-longer-starting-width-for-doubling-at-small-measure.md#returning-to-all-residues), every rank-$`i`$ sublattice of the dual of its fitting shifts at $`m_*`$ has determinant at least $e^{-i\lambda}$. The log covolume increments from this width onward are at most $\lambda$. At width $N\ge n/2$ let $V$ consist of the first $N$ powers in the integral power basis modulo $G(T^u)$ and put

~~~math
      Z=V[-1/2,1/2]^N,\qquad \mu=V\mathbf 1/2,\qquad
      \mathcal A=V\{0,1\}^N.
~~~

Let $\Lambda\subseteq\mathbb Z^D$ be the kernel of the map to the given additive image through reduction modulo $P$. It has rank $D-r$. Denote by $`V_\Lambda(K)`$ the volume of the image of $K$ in $\mathbb R^D/\Lambda$, measured on a fundamental domain. For a symmetric convex body $K$ and $t\ge1$ the [quotient scaling bound (8)](an-upper-bound-on-doubling-at-the-retained-lengths.md#volume-on-the-quotient) is

~~~math
              t^r V_\Lambda(K)\le V_\Lambda(tK)\le t^D V_\Lambda(K).
~~~

We prove uniformly for $h\ge1$ that

~~~math
           \ln|hB|=\ln V_\Lambda(hZ)+
                    O\left(D\left(s^{1/6}+\sqrt{m_*/N}\right)\right). \tag{12}
~~~

Use the [two-sided rounding argument (2)–(3)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#an-interval-that-can-absorb-both-rounding-errors) with $\xi=e^{2\lambda}-1$, $\gamma=1-4.5\xi^{1/3}$ and $\tau=1/100$. For any interval $I$ of length $`b_*=\lceil C_1m_*\rceil`$ write $`Z=Z_I+Z_{\rm out}`$ for the sums of the segments inside and outside it. Every integral point of

~~~math
                h\mu+h\gamma Z_{\rm out}+2h\tau Z_I
~~~

belongs to $h\mathcal A$. Indeed the rounding uses only the two lattice bounds at $`m_*`$, $\lambda\to0$ and the [covering estimate (3)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) on the interval. The latter holds for sufficiently large fixed $`C_1`$ since $`m_*/b_*`$ is sufficiently small. Also $`b_*/N=o(1)`$. The [projected cell construction](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#choosing-the-interval-by-volume) gives a fundamental cell of $\mathbb Z^D$ inside $2\omega Z$ with $\omega=\pi\sqrt{2\lambda}$.

Put $`K=Z_{\rm out}+\tau Z_I`$ and $`U=(1-\tau)Z_I`$. For $\rho=\gamma-2\omega=1-O(s^{1/6})$,

~~~math
             V_\Lambda(\rho hK)\le |hB|\le V_\Lambda((h+2\omega)Z).
~~~

For the lower bound round points of $h\mu+\rho hK$ by subtracting the cell. They land in the displayed region of integral readings since $2\omega\le\tau$ eventually. The translated cells at those readings cover the smaller region. For the upper bound attach the cells directly to the readings. Cells of distinct classes remain disjoint up to null sets modulo $\Lambda$ and each has volume one there.

Choose $I$ with expected number of selected sites inside it at most $`2Db_*/N`$ when $D$ columns are sampled proportionally to their absolute minor. This follows by averaging the starting point. By the [minor volume formula](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#choosing-the-interval-by-volume) and Jensen,

~~~math
  \ln\frac{\mathop{\mathrm{vol}}Z}{\mathop{\mathrm{vol}}K}\ll Db_*/N,
  \qquad
  \ln\frac{\mathop{\mathrm{vol}}(Z+tU)}{\mathop{\mathrm{vol}}Z}\ll tDb_*/N
                      \qquad(t\ge0).
~~~

The second inequality follows by differentiating at zero and using concavity of log volume along the Minkowski sum. To transfer these estimates to the quotient let $`\eta=\sqrt{b_*/N}`$. For any point of $hZ=hK+hU$ with a representation $z+w$ and $y$ uniform in $hU+\eta hK$, the difference $z+w-y$ belongs to $(1+\eta)hK$ whenever $y\in w+\eta hK$. Integrating on the quotient, using translation invariance, gives

~~~math
      V_\Lambda(hZ)\le V_\Lambda((1+\eta)hK)
                  \frac{\mathop{\mathrm{vol}}(K+\eta^{-1}U)}
                       {\mathop{\mathrm{vol}}K}
                \le V_\Lambda(hK)\exp(O(D\eta)).
~~~

Together with quotient scaling this proves (12). Taking the difference at $b,h$ now gives (4).

## Which minima satisfy the test

Take an exact minimizing algebraic reading at $n$, with $`s=\mathfrak m_n/n`$. Its two-block loss is at most

~~~math
                 2n\left(s-\mathfrak m_{2n}/(2n)\right).
~~~

Thus (1) applies if the relative decrease on doubling is $O(1/J)$, with no comparisons at later lengths. The proof applies directly over the algebraic unit, or one may realize its binary partition through width $2n$ at a sufficiently large reducing prime by the [prime realization and norm argument](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide). To see that this gives the same unit up to conjugation, use the algebraic version of the native estimates in the [two-block theorem (1), (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). The native gcd contains the given minimal polynomial. For every nontorsion factor the same short-width proof as in the common lift gives its degree bound, so (7) again leaves just that polynomial.

For the [retained comparisons at the original prime size](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), the cited theorem gives a lift with $H\sim s$, $S-nH\ll S/J$ and $dJ=o(n)$. Its proof shows that every nontorsion unit of degree at most $n$ has log measure at least $(1-o(1))s$. An algebraic minimizer has degree below $n$ by a collision, since $`\mathfrak m_n\le S=o(n)`$ by the exact lift. The native measure bound gives $`\mathfrak m_n\ge(1-o(1))S`$. The norm test at $2n$ and $`S_{2n}(\alpha)\ge 2nH`$ give $T\ll S/J$. Thus (1) holds also for those near-minimizers. The estimates allow the rate to tend to zero and do not rule out such a sequence.
