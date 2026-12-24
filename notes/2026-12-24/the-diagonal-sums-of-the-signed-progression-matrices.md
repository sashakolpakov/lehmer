# The diagonal sums of the signed progression matrices

## A test in the original prime group

For an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, put

~~~math
 A_v=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln|A_v|,\qquad s_v=S_v/v .
~~~

At each even $N\le n$ with $`A_N`$ proper, let $K$ be the largest integer $k$ for which some $w\ne0$ has the following property. For every $`0\le i<N`$ there is a progression of $k+1$ terms in $`A_N`$ with step $x^i w$. The starts can vary. This maximum is finite and at least one.

At any such $k,w$ form a signed matrix $R$ by subtracting a binary word for the first term from one for the last term in each progression. Use the difference as column $i$, with entries $`R_{a,i}`$ for $`0\le a<N`$, extended by zero outside this range. For $k\ge3$ set

~~~math
 b=\lfloor N/\ln k\rfloor,\qquad
 I_+=\{0,\ldots,b-1\},\qquad I_-=\{N-b,\ldots,N-1\}.
~~~

For $b\ge1$ define the normalized sum of squared diagonal sums by

~~~math
       \mathcal E_I(R)=\frac1{Nb}
           \sum_{t=1-N}^{N-1}\left|\sum_{i\in I}R_{i+t,i}\right|^2 .
~~~

These are coefficients on the exact diagonal $XY=1$ of the [Fourier polynomial](common-large-fourier-entries-of-the-signed-progression-matrices.md#a-matching-on-every-translated-grid) restricted to the indicated columns.

**Theorem.** Suppose uniform exponential growth fails. At arbitrarily large [retained lengths](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons) $n=2^j$, every minimizing input has an even $N\le n$ with $N\to\infty$, $`s_N\to0`$, and $K\to\infty$. At $k=K$, for **every** witnessing direction, one of the two windows $I$ satisfies

~~~math
 \boxed{\displaystyle
      \mathcal E_I(R)\gg \frac{k^2 s_N}{(\ln k)^2}
             \gg \frac{k^2(\ln\ln k)^3}{(\ln k)^5}.}                  \tag{1}
~~~

The same window works for every choice of starts and endpoint words at that direction. In fact there is a real unit vector $u$ indexed by $1-N\le t\le N-1$, fixed before the endpoint choices, with

~~~math
 \boxed{\displaystyle
      \sum_t u_t R_{i+t,i}\gg k\sqrt{\frac{s_N}{\ln k}}
             \gg \frac{k(\ln\ln k)^{3/2}}{(\ln k)^2}
                   \qquad (i\in I).}                                \tag{2}
~~~

Thus it would suffice to prove, for some fixed $\delta>0$, that at one minimizer per sufficiently late retained length, at every such even prefix with small rate and large $K$, one can choose a witness and endpoint words with both normalized sums $O(K^{2-\delta})$. This upper bound remains open. The elementary estimate $`\mathcal E_I\le b`$ can be much larger.

## Two averages of aligned columns

Suppose a nontorsion algebraic unit $\alpha$ of degree $d\le N$ and log Mahler measure $H$ reduces to $x$ and satisfies

~~~math
                    (N+1)H+d\ln(4N)<\ln p .
~~~

Write $`U_v`$ for the first $v$ power columns in the integral power basis of $\mathbb Z[\alpha]$ and $`g(v)=\tfrac12\ln\det(U_v U_v^{\mathsf T})`$. At a given direction, all choices satisfy

~~~math
              \sum_t R_{i+t,i}\alpha^t=kz
~~~

for the same nonzero $z\in\mathbb Z[\alpha]$. Indeed differences of first steps representing the same residue agree by the norm test, and the steps at successive shifts differ by multiplication by $\alpha$. Each progression lifts one addition at a time, as in the [one-step argument](long-progressions-in-many-directions-in-the-original-binary-sums.md#requiring-all-shifts-of-a-direction).

For any $1\le b\le N$, let $`B_+,B_-`$ be arbitrary convex combinations of the aligned columns $`\sum_t R_{i+t,i}T^t`$ in the respective windows. The combinations may use different endpoint choices. Each has value $kz$ at $\alpha$, with evaluation in the real power space. Their supports lie in $[1-b,N-1]$ and $[1-N,b-1]$, respectively. We claim

~~~math
  N(\|B_+\|_2^2+\|B_-\|_2^2)
      \ge d k^2 \exp\left(-\frac{2(g(2N+2b)-g(2N))}{d}\right),        \tag{3}
~~~

where the norms are on coefficients.

Form a matrix $J$ with columns $`T^{i+b} B_+`$ for $`0\le i<N`$ and $`T^{i+b} B_-`$ for $`N\le i<2N`$. All columns fit in $2N+2b$ positions. With $`V=U_{2N+2b}`$ and $`M_y`$ multiplication by $y$ in the power basis,

~~~math
                    VJ=kM_{\alpha^b z}U_{2N}.
~~~

The matrix $(VV^{\mathsf T})^{-1/2}V$ has orthonormal rows. After applying it to $J$, the product of the $d$ singular values is at least $k^d \exp(g(2N)-g(2N+2b))$, since the nonzero integral determinant of $`M_{\alpha^b z}`$ has modulus at least one. The sum of their squares is at most $`\|J\|_F^2`$, the left side of (3). This proves (3) by the arithmetic-geometric mean inequality.

In particular if $g(2N+2b)-g(2N)=O(d)$, at least one convex hull has distance $\gg k\sqrt{d/N}$ from zero. Take the unit vector toward its closest point. Its inner product with every vector in that hull is at least this distance by the minimizing property. Using equal weights in that window also gives $`\mathcal E_I(R)\gg b k^2 d/N^2`$.

## Choosing a shorter ordinary word

Under failure the [record argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) gives arbitrarily late retained lengths with minimum rate tending to zero. Work at any such minimizing input. The [retained lift](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift) gives $\alpha$ as above with minimal polynomial $P$, $`H\sim s_n`$, $d\ln n=o(n)$ and $`S_n-nH=o(nH)`$. Binary counts through $2n$ agree at $x$ and $\alpha$ by the norm test. Every nontorsion unit of degree at most $n$ has log measure at least $(1-o(1))H$.

Take a sufficiently small **fixed** $\eta>0$, chosen below. Let $m$ be the first width with $`S_m/m\le(1+\eta)H`$ and put

~~~math
                 N=2m,\qquad X=S_m-mH,\qquad R_0=X/d,\qquad L=\ln(1/H).
~~~

We have $m\le n/2$ by the [half-length estimate (4)](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#the-projected-volume-at-the-half-length), using $d=o(nH)$. The positive count at each fixed width gives $m\to\infty$. Monotonicity and the preceding width give

~~~math
             \eta mH-(1+\eta)H\lt X\le\eta mH.
~~~

In particular $X\sim\eta mH$ and $`s_N\asymp H`$ by $`S_m\le S_N\le2S_m`$. The [degree bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) applies since the negative logarithm of the largest atom is at most $`S_m`$. Thus

~~~math
              d\ll mH^{4/3}/L,\qquad R_0\gg_\eta H^{-1/3}L .         \tag{4}
~~~

For a monic unit polynomial $F$ write $`E_F(t)`$ for the log volume of its first $t$ coefficient shifts minus $t\ln M(F)$. The [ordinary minimizing gcd](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at width $m$ over $\alpha$ contains $P$ and has log measure at most $(1+\eta)H$. Hence all remaining factors are cyclotomic by the degree-$`n`$ lower bound. By (3) there, [cyclotomic removal](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) and the [full loss estimate (21)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width),

~~~math
                 E_P(m)\ll X,\qquad 2S_m-S_{2m}\ge(1-o(1))X.          \tag{5}
~~~

The first constant is absolute for $`0<\eta<1/4`$. By complementary minors $`g(v)=(v-d)H+E_P(v-d)`$. Concavity of $`E_P`$ and (5) bound each increment of $g$ from $2N$ on by $H+O(X/m)=O(H)$.

## Keeping only the original degree in the packing

We give the details ensuring that the shorter word has a direction with

~~~math
                              \ln K\gg R_0 .                         \tag{6}
~~~

We need a monic multiple $G=PC$ with $C$ cyclotomic, allowing the empty product, such that

* the log number of length-$`m`$ binary readings modulo $C$ is $o(X)$,
* in the integral power coordinates modulo $G$, with power columns $`V_N`$, some integer center $y$ satisfies

~~~math
   (y+V_N[-0.01,0.01]^N)\cap\mathbb Z^{\deg G}
                          \subseteq V_N\{0,1\}^N .                  \tag{7}
~~~

Here is how to use the [stable multiple construction](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#choosing-a-stable-multiple) at this first width. We do not assume a retained comparison at $m$. Write $`P(T)=P_0(T^u)`$ with $u$ maximal, $`d_0=d/u`$, $`X_0=X/u`$. Then $`P_0`$ has log measure $H$ and $`E_{P_0}(\lfloor m/u\rfloor)\ll X_0`$ by orthogonal splitting and (5). Raising $\alpha^u$ to any prime exponent preserves degree. Otherwise the argument at the start of the cited construction gives a further substitution or a unit of degree at most $n$ with log measure at most $H/2$.

Take $`M=\lceil C_0 X_0/H\rceil`$ and penalty $\sqrt H$. First choose $`C_0`$ sufficiently large using the absolute constant in (5), then take $\eta$ so small that $2uM/N$ is below the fixed covering threshold in the [oblique cube estimate (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) and $`2uM<m`$. This is possible since $`X_0\ge R_0\to\infty`$ and $`uM/m\sim C_0\eta`$.

At each width $M\le v\le 2M$ minimize log covolume plus $\sqrt H$ times codimension over sublattices of the fitting shifts of $`P_0`$, choosing greatest rank at ties. The full lattice costs at most $`vH+O(X_0)+d_0\sqrt H`$. Thus the minimizing codimension is $o(M)$, giving adjacent equal codimensions at some $`j_0,j_0+1`$. By the cited construction the optimizer at $`j_0`$ consists of fitting shifts of $`P_0 C_1`$. For $`a_1=\deg C_1`$, $`g_1=j_0-d_0-a_1\sim j_0`$, its estimate (9) gives

~~~math
 E_{P_0 C_1}(g_1)+(\sqrt H-H)a_1+g_1\ln M(C_1)
                  \le E_{P_0}(j_0-d_0)\ll X_0 .
~~~

In particular $`\ln M(C_1)\ll H/C_0`$ with implied constant independent of $`C_0,\eta`$. This is less than $H/2$ by the choice of $`C_0`$. Hence $`C_1`$ has unit ends and is cyclotomic by the same degree-$`n`$ comparison. The disjoint power bases in that construction give $`a_1\ll X_0/L`$.

If $`a_1>0`$, apply the [mixed estimate (10)–(11)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#optimizing-the-two-widths-in-the-mixed-estimate) with $s$ there replaced by $H$, and its shorter width equal to $`\lfloor g_1\sqrt H\rfloor`$. Its inputs are the preceding optimality inequality, $`d_0L\ll_\eta X_0 H^{1/3}`$ from (4), degree preservation at primes and $`\ln(g_1/a_1)\ge L-O(1)`$. In particular the shorter width has log ratio to $`a_1`$ at least a fifth of $`\ln(g_1/a_1)`$. It yields

~~~math
   a_1\ln(g_1/a_1)\ll E_{C_1}(g_1)
       \ll X_0 H+\sqrt{X_0 d_0 H L}+d_0+
                         X_0(a_1/g_1+\sqrt H)=o(X_0).
~~~

Set $`C(T)=C_1(T^u)`$. Then $`E_C(m)=o(X)`$ by orthogonal splitting and subadditivity since $`m/(ug_1)=O_\eta(1)`$. Also $a=\deg C$ satisfies $a\ln(\mathrm e m/a)=o(X)$, interpreted as zero at $a=0$. The log count modulo $C$ is at most $`E_C(m-a)+a\ln2+\tfrac12\ln\binom ma`$ by the [unit cell and minor bound](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths). This gives the first property. At width $`uj_0`$ the [dual determinant and increment bounds after substitution](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#the-same-error-for-all-alphabets-and-additive-images) hold with penalty $\sqrt H$ for $G$. The [integer center argument](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) gives (7) since $\sqrt H\to0$ and $`uj_0/N`$ is sufficiently small.

Now group pairs $`(b_0,b_1)\in A_m^2`$ by $`x^m b_0-b_1`$, using one binary representative of each entry. These labels lie in a translate of $`A_N`$ by complementation. By (5) a class has log size at least $(1-o(1))X$. Also fix the two readings modulo $C$, losing $o(X)$. Subtract a fixed lifted pair in this class from the others, using coordinates modulo $G$. The differences belong to twice the central section of

~~~math
             \big(V_m[-1/2,1/2]^m\big)^2
~~~

by the equations that both entries vanish modulo $C$ and the second equals $T^m$ times the first modulo $P$. The latter equation lifts by the norm test for the label difference. The section has dimension $d$ by coprimality and is full in that subspace, since $`\deg G<m`$.

Call the section $Z$. Put $`k_0=\lfloor e^{R_0/2}\rfloor`$ and $\rho=1/1000$. Pack interior-disjoint translates of $`(\rho/k_0)Z`$ centered at the differences in $2Z$. A maximal family has size at most $`(1+2k_0/\rho)^d`$ by volume. One center therefore has at least $\exp((1/2-o(1))X)$ differences within $`(2\rho/k_0)Z`$. Subtract this center. The first entries give distinct steps $w$ modulo $p$ since the first entry determined the original pair in the class. The second entries give $x^m w$. Both components have real preimages with coefficient modulus at most $`\rho/k_0`$ on $m$ sites, and integral power coordinates modulo $G$.

Shifting each component through $m$ further sites covers every shift $0,\ldots,N$. Thus any signed combination of these shifts and steps with total absolute coefficient sum at most $`k_0`$ has an integral lift in $`V_N[-\rho,\rho]^N`$. Apply (7) and reduce at $x$. In particular any nonzero step works through the required shifts, proving (6).

## The finite bounds

Take $k=K$ and $b=\lfloor N/\ln k\rfloor$. We have $k\le N/\sqrt d$ by the [single-direction inequality (9)](long-progressions-in-many-directions-in-the-original-binary-sums.md#ruling-out-a-last-nonzero-direction) through $N-1$ shifts, or by applying its Gram argument directly to $R$. Thus $b\asymp N/\ln k$. By (4) and (6),

~~~math
    bH/d=O(1),\qquad
    d/N\gg H/\ln k\gg(\ln\ln k)^3/(\ln k)^4 .
~~~

Indeed $\ln k\gg H^{-1/3}\ln(1/H)$ implies $H\gg(\ln\ln k/\ln k)^3$ by monotonicity of $\ln t/t$ at large $t$. Since $`s_N\asymp H`$, the increment estimate after (5) and the conclusion after (3) give (1) and (2). The same proof works at every integer $`k_0\le k\le K`$ for any witnesses at that length.
