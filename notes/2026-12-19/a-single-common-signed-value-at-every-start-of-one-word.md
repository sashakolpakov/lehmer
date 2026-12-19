# A single common signed value at every start of one word

At a minimizing multiplier of width $w$, require a signed value to be representable in **every** translate starting at $0,1,\ldots,w$. Count these values once, with no multiplicity. We give an upper bound by the decrease of the ordinary rate on any short interval immediately to the right of $w$. A corresponding lower bound uses the decrease immediately to the left. The relative interval lengths can shrink with the rate as specified below. Neither bound requires the rate to change slowly on doubling.

The proof of the upper bound passes through the polynomial of a slightly longer word. Consecutive representations in our intersection agree at the multiplier. Their discrepancies in the polynomial quotient are few enough to fix them simultaneously. This permits a volume bound using the contracting directions of multiplication in that quotient.

## The count at one width

For each sufficiently large integer $w$, choose a prime $p$ of bit length $w^2$ and a multiplier $x$ of order at least $w^2$ minimizing the number of subset sums on $1,x,\ldots,x^{w-1}$ over these pairs. With $A$ the set of these sums in the prime field, put

~~~math
 \begin{aligned}
    S(w)&=\ln|A|,\qquad s(w)=S(w)/w,\qquad u(w)=\ln(|3A|/|A|),
    \\ M(w)&=\ln\left|\bigcap_{i=0}^{w}x^i(A-A)\right|,\qquad
    Z(w)=[M(w)-2u(w)]_+ .
 \end{aligned}
~~~

Here $3A=A+A+A$. The test uses the same $A$ for all starts. All results hold for arbitrary choices at ties. For $a<b$ write

~~~math
       P(a,b)=\frac{s(a)-s(b)}{1/a-1/b},\qquad
       E(T)=\frac{\ln(2+T)}{1+T}.
~~~

The [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) identifies $S(w)$ with the minimum log support at width $w$ over nontorsion algebraic units. Thus $S(w)$ is nondecreasing and $s(2w)\le s(w)$. Write $s_j=s(2^j)$ and $T_j=\ln(1/s_j)$. We have $s_j\gg j^{-3}$, and uniform exponential growth in the prime problem is equivalent to a positive limit of $s_j$.

**Theorem 1.** Put $T=\ln(1/s(w))$ and assume $T$ is sufficiently large. For integers $w/2\le a<w<t\le 2w$, let $0<\theta\le1/2$ satisfy $w-a,t-w\ge\theta w$ and $\theta/E(T)$ sufficiently large. Then

~~~math
  \boxed{\displaystyle
      \left(1-O\left(\frac{E(T)}{\theta}\right)\right)P(a,w)
        \ \le\ M(w)\ \le
      \ \left(1+O\left(\frac{E(T)}{\theta}\right)\right)P(w,t).}        \tag{1}
~~~

Also $0\le M(w)-Z(w)\ll E(T)P(w,t)$.

**Theorem 2.** Fix any sufficiently large starting band $j_0$. Using the counts at individual integer widths, put

~~~math
                 B_j=\sum_{2^j\le w<2^{j+1}}\frac{Z(w)}{w S(w)} .
~~~

Uniform exponential growth is equivalent to $\sum_j B_j<\infty$. If $s_j\to0$, we have

~~~math
 \boxed{\displaystyle
     \sum_{j=j_0}^N B_j
        =T_{N+1}+O\left(1+\sqrt{T_{N+1}\ln(2+T_{N+1})}\right) .}      \tag{2}
~~~

Consequently in this case $\sum_{j\ge j_0}B_j z^j$ is asymptotic to $\sum_{j\ge j_0}\ln(s_j/s_{j+1})z^j$ as $z\uparrow1$. The scale in (2) includes the full contribution of large decreases.

## Intercepts at one multiplier

Choose a minimizing lift $\alpha$ at $w$ reducing to the chosen $x$. At this fixed unit write $L_b$ for the log binary support of width $b$, and $P_\alpha(a,b)$ for the same intercept as $P(a,b)$ but with $L_v$ in place of $S(v)$ at both widths. In particular

~~~math
              P(a,w)\le P_\alpha(a,w),\qquad
              P_\alpha(w,t)\le P(w,t).
~~~

All binary counts through $2w$ agree with the finite ones. In fact any integer relation of width at most $2w$ with coefficients bounded in absolute value by two that holds at $x$ holds at $\alpha$. The [norm estimate in the ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives an upper bound $(4w)^w(\sqrt w)^{2w}<p$ on the absolute norm if the value is nonzero, whereas reduction makes that norm divisible by $p$.

Use $X_b=L_b-b\ln M(F_b)$ where $F_b$ is the full gcd at threshold $\ln\sqrt2$ at the unit and $M(F_b)$ denotes Mahler measure. In the range $w/2\le b\le 2w$ we have $L_b/b\le 2s(w)$ by inclusion and concatenation. Thus the [support and interpolation estimates (2)–(7)](ordinary-decreases-persist-at-every-later-width.md#two-estimates-at-a-single-unit) give

~~~math
 \begin{aligned}
      P_\alpha(b,c)&\ge
           X_b\left(1-O\left(\frac{E(T)}{\eta}\right)\right),
      \\ P_\alpha(a',b)&\le
           \left(1+O\left(\frac{E(T)}{\eta}\right)\right)
                       P_\alpha(b,c)
 \end{aligned}                                                        \tag{3}
~~~

when all three widths are in this range, both gaps are at least $\eta w$ and $\eta/E(T)$ is sufficiently large. The first bound uses only the last two widths. The second follows by keeping $L_{a'}$ in the first line of (6) there, before comparing with the minimum. We also have

~~~math
            \ln |3A_b|-L_b\ll E(T)X_b                                \tag{4}
~~~

for the set $A_b$ of binary sums at $\alpha$, by the [tripling estimate (13)](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut). This upper bound also holds at $x$ by reduction. In particular $2u(w)\ll E(T)P(w,t)$ by (3).

## Lower bound by overlapping intervals

Take $r=\lceil 4/\theta\rceil$, $h=\lceil w/r\rceil$, $b=w-h$. We have $h\asymp\theta w$, $a<b$, $b-a\gg\theta w$ and $0\le rh-w<r$. Here $wE(T)\to\infty$ since $S(w)\ge\ln2$. By (3) and the fact that $P_\alpha(a,w)$ is a weighted average of $P_\alpha(a,b)$ and $P_\alpha(b,w)$ with positive weights from the reciprocal widths,

~~~math
            P_\alpha(b,w)\ge(1-O(E(T)/\theta))P(a,w).
~~~

For $1\le i\le r$ use the binary sets $A_i'$ on intervals $[ih,ih+b)$ at $x$. For every integer start between $(i-1)h$ and $ih$ its width-$`w`$ interval contains this entire shorter one. Each adjacent pair spans exactly $w$ sites. We claim

~~~math
         \ln|A_i'-A_{i+1}'|\le S(w)+O(E(T)X_b).
~~~

Up to translation and scaling the difference set equals the sumset, which is $A+B$ for the full width-$`w`$ set $A$ and the binary set $B$ on the overlap. Write $A=C+D$ where $C$ is the first width-$`b`$ set and $D$ is the remaining width-$`h`$ set, so $B\subseteq C$. For each $z\in A+B$ fix a representation $z=c+d+b'$ and for each $y\in C$ output $(d+y,c+b'-y)$. This pair determines $z$ and then $y$, so

~~~math
                 |A+B|\,|C|\le|A|\,|C+B-C|\le |A|\,|3C|.
~~~

Use (4). In particular the error is controlled at the shorter width.

Map a tuple $z_i\in A_i'$ to its adjacent differences $(z_{i+1}-z_i)_{i<r}$. Subtract one fixed tuple in a largest fiber from all tuples in that fiber. Each resulting tuple has the same value in all its coordinates, and these common values are distinct. They are representable at every required start. Therefore

~~~math
 \begin{aligned}
       M(w)&\ge rL_b-(r-1)S(w)-O(rE(T)X_b)
            \\ &=P_\alpha(b,w)
                -\left(\frac{rh}{w}-1\right)
                     (S(w)-P_\alpha(b,w))-O(rE(T)X_b).
 \end{aligned}                                                        \tag{5}
~~~

The rounding term is at most $r s(w)$. Since $X_b\gg T$ by the [codimension bound (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), this is $O(rE(T)X_b)$. By (3) we have $X_b\ll P_\alpha(b,w)$. This proves the lower bound in (1).

## A quotient for recording the discrepancies

We need a quantitative form of the [polynomial construction (3)–(4)](what-one-common-root-forces-at-two-minimizing-widths.md#the-radial-term-in-the-support-count). We raise its threshold slightly to control many successive discrepancies. Let $w\le v\le 3w/2$ and let $D$ be the codimension at threshold $\ln\sqrt2$ in width $v$. In the integer kernel of evaluation at $\alpha$, use the greatest-rank minimizer of log covolume plus threshold times codimension at

~~~math
                    \tau=\tfrac12\ln(v/D)+\ln T .
~~~

Take the first width $z\ge v$ where the codimensions at $z,z+1$ agree. By the [nearby width argument (3)](crossing-at-an-ordinary-minimum.md#choosing-a-nearby-width), which works for every threshold above $\ln\sqrt2$, $v\le z\le v+D$ and the minimizing lattice consists of all fitting multiples of a monic integer polynomial $G$ with unit constant term vanishing at $\alpha$. Write $d=\deg G$, $H=\ln M(G)$ and $Y=L_v-vH$. Then $1\le d\le D$, $G\mid F_z\mid F_v$ and $D\ll X_v/T\le Y/T$ up to an absolute factor.

For a monic polynomial $R$ with unit constant term, let $\mathcal Z_j(R)$ be the image of the centered unit cube on $j$ sites in the power basis of remainders modulo $R$. We claim

~~~math
 \begin{aligned}
     \ln\mathop{\mathrm{vol}}\mathcal Z_j(G)
          &\le (j-d)H+Y+O(E(T)Y) \qquad (w\le j\le2w),
     \\ L_j &\le jH+Y+O(E(T)Y) \qquad (w\le j\le2w).
 \end{aligned}                                                        \tag{6}
~~~

Also the number of distinct remainders modulo $G$ of integer polynomials of width $v$ with coefficients bounded by two in absolute value and vanishing at $\alpha$ has logarithm

~~~math
                              O(D/T).                                 \tag{7}
~~~

### The error in the volume bound

We detail the dependence on $\tau$. For a polynomial $R$ of degree $d_R$ let $E_R(k)$ be the log volume of the first $k$ shifts minus $k\ln M(R)$, and let

~~~math
 \begin{aligned}
   D_j^R&=(j-d_R)\ln M(R)+E_R(j-d_R),
   \\ U_R(j)&=\tfrac12\sum_{R(\xi)=0}
       \ln^+\left(\min(j,1/|\ln|\xi||)/d_R\right).
 \end{aligned}
~~~

Use multiplicities and $1/0=\infty$. Put $F=F_z$ and $f=\deg F\le D$. Write $\Pi$ for the orthogonal projection off the fitting multiples of $F$ at width $z$, $J$ for the projection of the integer relation lattice at $\alpha$ and $K$ for the projection of the fitting multiples of $G$. As in [the saturation argument](crossing-at-an-ordinary-minimum.md#saturation-of-the-extra-directions),

~~~math
      \ln\det K=D_z^G-D_z^F,\qquad
      \mathop{\mathrm{rank}}K=f-d .
~~~

The dual $e^\tau K^\vee$ in its span and the orthogonal quotient $e^{-\tau}(J/K)$ are weakly stable, meaning every sublattice has determinant at least one. This follows from the threshold comparisons for orthogonal quotients and projected sublattices of the minimizing lattice at $\tau$.

The maximum number of points of a translate of $J$ in $\Pi[-1/2,1/2]^z$ has logarithm at most

~~~math
                     (f-d)\tau-\ln\det K+O(D).
~~~

Indeed use the [centered Gaussian, slicing and weak stability estimates (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at width $e^\tau$. Removing the weight costs $O(ze^{-2\tau})=O(D)$ in the logarithm. Slice along $K$ and use Poisson summation there. The resulting factor is $(\sqrt{2\pi}e^\tau)^{f-d}/\det K$ times Gaussian sums on the two weakly stable lattices at fixed widths, each of log size $O(f)$.

We have $z\le 2w$ for large $T$ by $D\ll L_v/T$ and $v\le 3w/2$. Also $L_z=L_v+O(D)$ and $X_z\le Y+O(D)$ as $G\mid F$. The [projected support formula following (12)](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) at $z$, with error $O(E(T)Y)$, and the [ordinary projection volume bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) now give

~~~math
       L_v\ge D_z^G+U_F(z)-(f-d)\tau-O(E(T)Y).
~~~

In fact the ordinary projected log volume is at least $U_F(z)-O(f)$, and one divides the volume by the preceding multiplicity bound before using the projected support formula.

Replacing $f$ by $d$ in the denominator for the roots of $G$ costs at most $(d/2)\ln(f/d)=O(D)$. Each remaining root $\xi$ contributes at least
$\tau-\ln T-\tfrac12\ln(1+z|\ln|\xi||)$ since $z/f\ge v/D$. Their absolute log radii sum to $2\ln M(F/G)$ and $v\ln M(F/G)\le Y$ by $F\mid F_v$. Thus for $a=f-d$ the total cost of this removal is at most

~~~math
         a\ln T+\tfrac a2\ln(1+2zY/(va))=O(E(T)Y),
~~~

with zero cost at $a=0$, by $a\le D\ll Y/T$. Consequently

~~~math
                        E_G(z-d)+U_G(z)\le Y+O(E(T)Y).
~~~

Here $z-d-v=O(D)$ and $H\le L_v/v$. On all the widths in (6), $U_G$ varies by $O(d)$ and the angular comparison of [shift volumes (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_G(j-d)\le E_G(z-d)+O(Y/T)$ since $\ln(w/d)\gg T$. The log volume of $\mathcal Z_j(G)$ equals $D_j^G$ plus the log volume of the ordinary projected cube, by the [remainder determinant identity (5)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum). By (23) cited above its latter term is at most $U_G(j)+O(d(1+\ln(1+Y/d)))$. This proves the first inequality of (6). For the second, thicken distinct integer remainders by unit cells in the first $d$ power coordinates, costing at most $d\ln 2$ in log volume. Evaluation at $\alpha$ cannot increase the count.

### Small discrepancies

Pad the coefficient vectors in (7) to width $z$ and project off the fitting multiples of $G$. Distinct remainders have distinct projections by monic division. These projections belong to the orthogonal quotient of the integer relation lattice at $\alpha$ by its minimizer at $\tau$. After scaling by $e^{-\tau}$ this lattice is weakly stable and its rank is at most $d$. The scaled vectors have norms at most $`2\sqrt v\,e^{-\tau}=2\sqrt D/T`$. Apply the weak stability bound at Gaussian width $1/\sqrt T$. The log Gaussian sum is $O(d e^{-cT})$ and removing the weight costs $O(D/T)$, proving (7).

## Upper bound by slicing two convex bodies

Fix a sufficiently large absolute constant $`C_*`$ and put $`l=\lceil C_* E(T) w\rceil`$, $v=w+l$. Assume $\theta/E(T)$ sufficiently large that $t-v\ge\theta w/2$. Use $G,d,H,Y$ from (6)–(7) at this $v$. In the quotient by $G$ let $B$ be multiplication by the variable in the power basis. It is unimodular.

Fix one chain of starts from $0$ to $w-d$, with gaps at most $l$ and at most $\lceil w/l\rceil$ steps. For each value in the intersection defining $M(w)$ take one signed representative at each of these starts. At consecutive starts $i,i+h$ the two signed words, measured relative to their starts, give polynomials $f_i,f_{i+h}$ with coefficients in $`\{-1,0,1\}`$. Their discrepancy

~~~math
                         f_i-T_0^h f_{i+h}
~~~

in the polynomial variable $T_0$ has width at most $v$ and coefficients of magnitude at most two. It vanishes at $x$ and therefore at $\alpha$ by the norm estimate above. By (7) the log number of lists of these discrepancies modulo $G$ is

~~~math
             O\left(\frac{wD}{lT}\right)=O(E(T)Y).
~~~

Within each class having the same list subtract one fixed tuple of words from every tuple. The resulting words, shifted to their actual starts, now agree exactly modulo $G$. Their common remainders are distinct for distinct initial values, since reduction at $x$ factors through the quotient by $G$. Indeed the minimal polynomial of $\alpha$ divides $G$ and vanishes at $x$ modulo $p$.

Put $k=w-d$ and $\mathcal Z=\mathcal Z_w(G)$. Every common remainder lies in

~~~math
                            4\mathcal Z\cap 4B^k\mathcal Z .
~~~

The factor four allows digits from $-2$ to $2$ in a centered cube. The powers in the $d$ overlapping positions $k,\ldots,w-1$ are a unimodular basis. Thicken each common remainder by the centered half-open unit cell in that basis. The cells are disjoint and lie in $5\mathcal Z\cap 5 B^k\mathcal Z$.

For every symmetric convex body $Z$ of full dimension $d$ we have

~~~math
              \mathop{\mathrm{vol}}(Z\cap B^k Z)
                    \le 2^d e^{-kH}\mathop{\mathrm{vol}}(Z).             \tag{8}
~~~

Let $W$ be the real invariant subspace spanned by generalized eigenvectors for eigenvalues of modulus less than one, taking conjugate pairs together. The absolute determinant on $W$ is $e^{-H}$ by the unit constant term of $G$. Let $V$ be the volume of the orthogonal projection of $Z$ onto $W^\perp$ and $F_0$ its largest section volume parallel to $W$. Then $`VF_0\le 2^d\mathop{\mathrm{vol}}Z`$. Indeed take the midpoint of a largest section with a lift of each point in the projected body. These give sections scaled by $1/2$ over a translated half-sized projection. Since $B^k$ takes the family of parallel affine spaces bijectively to itself, the largest section of $B^k Z$ has volume $e^{-kH}F_0$. The intersection projects into the original projection of volume $V$, proving (8). This also works for repeated roots and eigenvalues of modulus one.

By (6) and (8) the log size of each class is at most

~~~math
        \ln\mathop{\mathrm{vol}}\mathcal Z-(w-d)H+O(d)
                              \le Y+O(E(T)Y).
~~~

Adding the log number of classes proves $M(w)\le(1+O(E(T)))Y$. The second line of (6) gives

~~~math
       P_\alpha(v,t)
              =L_v-v\frac{L_t-L_v}{t-v}
                 \ge (1-O(E(T)/\theta))Y.
~~~

Finally $P_\alpha(w,v)\ge0$ by (3) for our choice of $`C_*`$. In the weighted average expressing $P_\alpha(w,t)$ the weight at $P_\alpha(v,t)$ is
$(1/v-1/t)/(1/w-1/t)=1-O(E(T)/\theta)$. This proves the upper bound in (1).

## Summing the single-word counts

First suppose the limiting rate is positive. For every width the two extreme starts and the [injection into two triple sumsets](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) give

~~~math
         0\le Z(w)\le 2S(w)-L_{2w}
                       \le 2w(s(w)-s(2w)).
~~~

There is a positive lower bound for $s(w)$ by containment from the previous dyadic width. Also $|s(v+1)-s(v)|=O(1/v)$ since $S(v+1)-S(v)$ lies between zero and $\ln2$. For all $w$ put $a_w=s(w)/w$. Then $2s(2w)/(2w)=a_{2w}+a_{2w+1}+O(1/w^2)$. Thus the partial sums of $\sum_w (s(w)-s(2w))/w$ are bounded above by cancellation, with only the initial terms and a summable error left. This proves convergence of $\sum_j B_j$.

Suppose now $s_j\to0$. Use the [mesh from Theorem 2 of the persistence estimate](ordinary-decreases-persist-at-every-later-width.md#taking-the-minimum-on-an-arbitrarily-long-run), solely to analyze the sum. In band $j$ round $2^j 2^{k/r_j}$ for $0\le k\le r_j$, $r_j=\max(8,\lceil E(T_j)^{-1/2}\rceil)$. Use shared endpoints only once and denote the consecutive mesh points by $g_i$. Write

~~~math
      p_i=P(g_i,g_{i+1}),\qquad
      q_i=\frac{1/g_i-1/g_{i+1}}{s(g_i)},\qquad
      a_i=\ln\frac{s(g_i)}{s(g_{i+1})}.
~~~

For a late cell in band $j$ each nearby mesh spacing is comparable to $g_i/r_j$ and $\ln(1/s(w))=T_j+O(1)$ for $g_i\le w<g_{i+1}$ by monotonicity of $S$. As in that proof $p_i>0$, $0<a_i\ll 1/r_j$ and $q_{i+h}/q_i=1+O(1/r_j)$ for $|h|\le 2$. Also $q_i p_i=1-e^{-a_i}$.

At any comparable widths $b_1<b_2<b_3$ within a factor two, separated by at least a fixed positive multiple of $g_i/r_j$ near this cell, we have

~~~math
                P(b_1,b_2)\le(1+O(1/r_j))P(b_2,b_3).
~~~

Indeed apply (3) at a minimizing lift of $b_2$, comparing the counts at the outer endpoints with their minima. For $g_i\le w<g_{i+1}$ apply (1) with $a=g_{i-1}$, $t=g_{i+2}$ and $\theta$ a sufficiently small absolute multiple of $1/r_j$. Using the preceding comparison before and after this interval gives

~~~math
   (1-O(1/r_j))p_{i-2}-O(E(T_j))p_{i+2}
       \le Z(w)\le(1+O(1/r_j))p_{i+2}.
~~~

Here we used the bound for $M(w)-Z(w)$ after (1). The total weight in the cell satisfies

~~~math
       \sum_{g_i\le w\lt g_{i+1}}\frac1{wS(w)}
                            =(1+O(1/r_j))q_i,
~~~

since $S(g_i)\le S(w)\le S(g_{i+1})\le(g_{i+1}/g_i)S(g_i)$. Hence the cell contributes between $a_{i-2}-O((a_{i-2}+a_{i+2})/r_j)$ and $a_{i+2}+O(a_{i+2}/r_j)$. Summing the two bounds over consecutive cells costs $O(1)$ at the ends. As $T_{j+1}-T_j=\ln(s_j/s_{j+1})\le\ln 2$, the remaining error through band $N$ is

~~~math
       O\left(1+\sum_{j=j_0}^N\frac{T_{j+1}-T_j}{r_j}\right)
          =O\left(1+\int_0^{T_{N+1}}\sqrt{E(t)}\,dt\right)
          =O\left(1+\sqrt{T_{N+1}\ln(2+T_{N+1})}\right).
~~~

This proves (2). Multiplying the series of partial sums by $1-z$ gives the asserted Abel comparison as the positive denominator diverges. The upper estimate in (1) limits how much can be hidden in redundant representations of a single signed value. Summability of the normalized counts themselves remains open.
