# Ordinary decreases persist at every later width

When the limiting binary rate is zero, a fall of the minimum forces a loss at **every** sufficiently separated later minimizing multiplier. We measure the fall per unit change of reciprocal width. In these units the lower bound has coefficient one up to a vanishing relative error, even for arbitrarily distant later widths. The proof uses overlapping words at a single unit, including words shorter than its minimizing width.

On a fine geometric mesh, replace each loss by the smallest one over an arbitrarily long interval of later widths, all minimizing ties and all sufficiently long extensions through doubling. Under failure of uniform exponential growth these minima still account for the entire divergent Abel sum to leading order.

## The ordinary experiment

For a nonzero residue $x$ modulo a prime $p$ let $Y_v(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{v-1}$, using positions as labels. Write

~~~math
    S(v)=\min_{2^{v^2-1}\lt p<2^{v^2},\ \mathop{\mathrm{ord}}_p(x)\ge v^2}
                       \ln Y_v(x),\qquad s(v)=S(v)/v .
~~~

Call a minimizing pair a winner at $v$. Write $n_j=2^j$, $s_j=s(n_j)$, $T_j=\ln(1/s_j)$ and $\delta_{j+1}=\ln(s_j/s_{j+1})$. We use sufficiently large starting widths throughout.

By the [ordinary lifting argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), $S(v)$ is also the minimum of $L_v(\alpha)=\ln Y_v(\alpha)$ over nontorsion algebraic units. Every winner has the identical partition through width $2v$ as a minimizing unit. These arguments apply at each integer width, as in the [two finite experiments](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Thus $S(v)$ is nondecreasing, $S(2v)\le2S(v)$ and $s_j$ is nonincreasing. The desired uniform exponential bound is equivalent to a positive limit of $s_j$. We have $s_j\gg j^{-3}$.

For $a<b$ and a winner $(p,x)$ at $w<m$ put

~~~math
   P(a,b)=\frac{s(a)-s(b)}{1/a-1/b},
   \qquad
   P_x(w,m)=\frac{s(w)-(\ln Y_m(x))/m}{1/w-1/m}.
~~~

In particular $P_x(w,m)\le P(w,m)$ for $m\le2w$ by lifting. The quantity $P(a,b)$ is the intercept at zero of the line through $(a,S(a))$ and $(b,S(b))$. Hence $P(a,b)\le S(a)\le S(b)$.

**Theorem 1.** Suppose $s_j\to0$. Let $a<b<w<m$ be integers, $a\ge b/2$, $m\le2w$. Put $T=\ln(1/s(b))$ and $E(t)=\ln(2+t)/(1+t)$ for $t\ge0$. Let $0<\theta\le1/2$ with $\theta/E(T)$ sufficiently large. Assume

~~~math
                   b-a\ge\theta b,\qquad
                   w-b\ge\theta w,\qquad m-w\ge\theta w .
~~~

Then for every winner at $w$,

~~~math
 \boxed{\displaystyle
       P_x(w,m)\ \ge
          \ \left(1-O\left(\frac{E(T)}{\theta}\right)\right)
                              P(a,b)>0 .}                              \tag{1}
~~~

All constants are absolute for large $b$. There is no upper bound on $w/b$. For example, at $b=n_j$, $a=b/2$, all $w\ge 2b$ and every $m$ between $(1+\sqrt{E(T_j)})w$ and $2w$, the right hand side is $(1-O(\sqrt{E(T_j)}))n_j(s_{j-1}-s_j)$.

## Two estimates at a single unit

Work at a nontorsion unit $\alpha$ with $L_z=L_z(\alpha)$, $\sigma=L_z/z$ small and $U=\ln(1/\sigma)$. Let $F$ be the full gcd at threshold $\ln\sqrt2$ in the [two-block theorem](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Write $f=\deg F$, $H=\ln M(F)$, $X=L_z-zH$. Let $A_v$ be the ordinary set of readings of width $v$. We use

~~~math
 \begin{aligned}
   L_t-tH &\le X+C E(U) X(1+\ln(t/z)) &&(t\ge z),
   \\ \kappa_z&=\ln|A_z+A_z|-L_z\le C E(U)X,
   \\ L_v&\le vH+CX &&(1\le v\le z).
 \end{aligned}                                                        \tag{2}
~~~

Here $0<X\le L_z$. For the first two bounds insert the [quantitative projected volume formula following (12)](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) in the proofs of the [later support and sumset estimates (22)–(25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). In detail, $f\ll X/U$, the angular excess at $z$ is $O(X)$, and $\ln(z/f)\gg U$. The increase of the angular excess in that comparison is at most $O((X/U)(1+\ln(t/z)))$. The increase of log projected volume after taking residues is at most
$O(f(1+\ln(t/z)+\ln(1+X/f)))$ by (22)–(23) there. This is $O((X/U)(1+\ln U+\ln(t/z)))$ by monotonicity of $y\ln(1+X/y)$. For the sumset use the dilation cost $f\ln 3$. These errors fit inside (2). The final bound is the [earlier recurrence estimate (5)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime).

For $t>z$ write $P_\alpha(z,t)$ for the intercept calculated at this unit at both widths. Thus

~~~math
 P_\alpha(z,t)=L_z-z\frac{L_t-L_z}{t-z}
        \ \ge\ X\left(1-C E(U)\left(1+\frac z{t-z}\right)\right).
                                                                         \tag{3}
~~~

This follows from (2) and $\ln(t/z)\le(t-z)/z$. At a winner we have $P(z,t)\ge P_\alpha(z,t)$ for all $t>z$ in the native model.

## Interpolation on the earlier widths

Suppose $q<z$ and $L_v/v\le C_0 e^{-T}$ for all $q\le v\le z$, with fixed absolute $C_0$ and large $T$. The estimates just proved imply

~~~math
                     \max_{q\le v\le z}\kappa_v
                               \le C E(T) X =: K.                 \tag{4}
~~~

Indeed the [nesting of the minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) embeds the minimizing rows at $v$ in the minimizing lattice at $z$ by padding. Their gcd is divisible by $F$. Its log measure $H_v$ therefore satisfies $H_v\ge H$, so $X_v=L_v-vH_v\le CX$ by (2). Apply the second estimate of (2) at $v$.

The [overlap injection (10)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts) gives, at this same unit,

~~~math
      L_{\ell+h}-L_\ell\le L_v-L_{v-h}+\kappa_v
                       \qquad(0\lt h\lt v,\ \ell\ge v).                   \tag{5}
~~~

Here $A_{v-h}\subseteq A_v$ and $-A_v$ is a translate of $A_v$. Taking $\ell=v$ gives approximate midpoint concavity throughout $[q,z]$. If $B$ is the straight line interpolating $L_q,L_z$, then

~~~math
                     L_v\ge B(v)-K \qquad(q\le v\le z).
~~~

To see this maximize $B(v)-L_v$ at an integer $v$. If it is interior, express $v$ as the midpoint of the nearer endpoint and another integer in the interval. Twice the maximum is then at most the maximum plus $K$ by (5).

Put $d=z-q$. For $1\le h\le d$ and $\ell\ge z$ use (5) at $v=z$ and the interpolation at $z-h$. This gives

~~~math
                   L_{\ell+h}-L_\ell
                       \le h\frac{L_z-L_q}{d}+2K .
~~~

Tile $[z,t]$ with steps of size $d$ and at most one shorter step. We get, at any unit winning at $z$,

~~~math
 \begin{aligned}
    P_\alpha(z,t)
     &\ge L_z-z\frac{L_z-L_q}{d}
                 -2K\left(\frac z{t-z}+\frac z{z-q}\right)
     \\ &\ge P(q,z)-2K\left(\frac z{t-z}+\frac z{z-q}\right).
 \end{aligned}                                                         \tag{6}
~~~

The second line uses $L_q\ge S(q)$. The error in (6) is relative to $X$ at the **same** winner as the left side. In particular, if $z-q\ge\theta z$ and $t-z\ge\theta z$, (3) gives $P_\alpha(z,t)\ge X/2$ for $\theta/E(T)$ sufficiently large. Thus (6) implies

~~~math
        \left(1+C E(T)/\theta\right)P_\alpha(z,t)\ge P(q,z).       \tag{7}
~~~

## Passing between two different winners

For any $v\ge b$, concatenating copies of a winning native word at $b$ and padding the final shorter block gives $s(v)\le 2s(b)$. For $b/2\le v\le b$ use $S(v)\le S(b)$. These comparisons also show $T\to\infty$ in Theorem 1. By (3) at $a$ we have $P(a,b)>0$.

Use (7) first at a winner at $z=b$ with $q=a$ and $t=w$. Throughout this initial interval $L_v/v\le S(b)/a\le 2s(b)$. Hence

~~~math
             (1+C E(T)/\theta)P(b,w)\ge P(a,b).
~~~

Next lift the specified winner at $w$ and use its $X$ at $z=w$. If $X\ge2S(b)$, then (3) alone gives $P_x(w,m)\ge X/2\ge P(a,b)$. Otherwise for every $b\le v\le w$, (2) gives

~~~math
                L_v/v\le H+CX/b\le 2s(b)+2C s(b).
~~~

So (7) applies at $q=b$, $z=w$, $t=m$. Since lifting preserves the partition through $2w$, this proves (1).

## Taking the minimum on an arbitrarily long run

The next test uses finitely many widths at each index. Put $r_j=\max(8,\lceil E(T_j)^{-1/2}\rceil)$ and subdivide $[n_j,2n_j]$ by rounding $n_j 2^{k/r_j}$ to the nearest integer for $0\le k\le r_j$, using the lower integer in ties. Concatenate these meshes, listing a shared endpoint just once, to get $g_0<g_1<\cdots$. A cell $[g_i,g_{i+1}]$ belongs to band $j$ when $n_j\le g_i<2n_j$. There are $r_j$ such cells. Let $W_i\ge 2g_i$ be any integer, as large as desired, and define

~~~math
 \begin{aligned}
   D_i&=\min\left\{P_x(w,m):
       \begin{array}{l}
       g_i\le w\le W_i,\quad (p,x)\text{ wins at }w,
       \\ (1+1/(3r_j))w\le m\le2w
       \end{array}\right\},
   \\ q_i&=\frac{1/g_i-1/g_{i+1}}{s(g_i)} .
 \end{aligned}
~~~

The widths $w,m$ here are **all integers** in the indicated ranges. Let $Q_j=\sum_{i\text{ in band }j}q_i D_i$ if $s$ is nonincreasing along the mesh of this band and all its $D_i$ are nonnegative. Put $Q_j=0$ otherwise.

**Theorem 2.** Uniformly in the choices of $W_i$, we have $0\le Q_j\le\delta_{j+1}$ and

~~~math
 \boxed{\displaystyle
     0\le\sum_{j=j_0}^N(\delta_{j+1}-Q_j)
                            \ll 1+\sqrt{T_{N+1}\ln(2+T_{N+1})}.}                     \tag{8}
~~~

In particular a positive limiting rate is equivalent to $\sum_j Q_j<\infty$. When $s_j\to0$ we have both

~~~math
    \sum_{j=j_0}^N Q_j\sim T_{N+1},\qquad
    \sum_{j\ge j_0}Q_j z^j \sim
               \sum_{j\ge j_0}\delta_{j+1}z^j
                           \qquad(z\uparrow1).                       \tag{9}
~~~

Here $j_0$ is a sufficiently large fixed starting band. Thus allowing even a single width, extension or minimizing tie with a small loss to reduce the test value on a whole cell preserves the leading coefficient of the divergent sum.

### Proof

We have $T_j=O(\ln j)$ and $0\le T_{j+1}-T_j\le\ln2$ by the ordinary lower bound and containment. Hence rounding preserves strict mesh ordering at late indices and, for a cell in band $j$,

~~~math
     \frac{1}{2r_j}\le \frac{g_{i+1}}{g_i}-1\le\frac1{r_j},
     \qquad
     1-\frac{g_i}{g_{i+1}}
                =\frac{\ln2}{r_j}(1+O(1/r_j)).
~~~

Choosing $w=g_i$, $m=g_{i+1}$ in the minimum gives $D_i\le P(g_i,g_{i+1})$. In every band kept by the rule defining $Q_j$,

~~~math
      0\le q_iD_i\le 1-\frac{s(g_{i+1})}{s(g_i)}
                    \le \ell_i:=\ln\frac{s(g_i)}{s(g_{i+1})}.
~~~

The $\ell_i$ telescope, proving the upper bound. If the limiting rate is positive, (8) follows immediately.

Suppose now $s_j\to0$. For any $v$ in band $j$, including its right endpoint, $S(n_j)\le S(v)\le S(2n_j)\le2S(n_j)$, so $\ln(1/s(v))=T_j+O(1)$. By (3), $P(g_i,g_{i+1})>0$ eventually. Each $\ell_i$ is then positive and at most $\ln(g_{i+1}/g_i)\le1/r_j$ by monotonicity of $S$.

For each cell in band $j$, use Theorem 1 with $a=g_{i-2}$ and $b=g_{i-1}$. Whenever $w\ge g_i$, the intervening full cell supplies the gap between $b$ and $w$. The mesh bounds and $r_{j-1}\le r_j\le r_{j-1}+1$ eventually allow $\theta=1/(4r_j)$ in (1). It follows that

~~~math
        D_i\ge (1-O(1/r_j))P(g_{i-2},g_{i-1})>0 .                      \tag{10}
~~~

Here $E(T)/\theta=O(1/r_j)$. Every sufficiently late band is therefore kept. Moreover $q_i/q_{i-2}=1+O(1/r_j)$, since $q_i=(1-g_i/g_{i+1})/S(g_i)$ and
$1\le S(g_i)/S(g_{i-2})\le g_i/g_{i-2}=1+O(1/r_j)$ by the two monotonicities. Consequently

~~~math
       q_iD_i\ge (1-O(1/r_j))(1-e^{-\ell_{i-2}})
                      \ge(1-O(1/r_j))\ell_{i-2}.
~~~

Sum this inequality across the consecutive mesh cells through band $N$. Only two terminal cells of ordinary loss are omitted, contributing $O(1)$ in total. The accumulated errors are bounded by an absolute multiple of

~~~math
    1+\sum_{j=j_0}^N\frac{\delta_{j+1}}{r_j}
       \ll 1+\int_{T_{j_0}}^{T_{N+1}}\sqrt{E(t)}\,dt
       \ll 1+\sqrt{T_{N+1}\ln(2+T_{N+1})}.
~~~

The integral comparison uses $T_{j+1}-T_j\le\ln2$. Bound the numerator in $E(t)$ by $\ln(2+T_{N+1})$ before integration. This proves (8) and the first part of (9). For the second, multiply the series of partial sums by $1-z$. Given any fixed relative error, the partial sums have smaller relative error eventually, while finitely many initial terms contribute $O(1-z)$ to this comparison. The denominator in (9) diverges by positivity.

## Keeping the local packing inequality

There is also a bound for arbitrary sparse selections, with no additive error from the size of the initial segment. Put

~~~math
      Q'_j=\sum_{i\text{ in band }j} q_{i+2}D_{i+2},
~~~

omitting a summand if the band containing cell $i+2$ was discarded when defining $Q$. Each retained cell is used at most once. When $s_j\to0$ the proof of (10) and the next estimate yield, eventually,

~~~math
       \boxed{\displaystyle
         (1-O(1/r_j))\delta_{j+1}
                          \le Q'_j\le Q_j+Q_{j+1}.}                   \tag{11}
~~~

In particular, use the notation of the [packing bound (4) before a first doubling](the-rate-before-a-doubling-of-the-relation-length.md#packing-into-earlier-decreases). For every finite set $\mathcal A$ of sufficiently late indices $h\ge H_0$ let $\mathcal J=\bigcup_{h\in\mathcal A}J_h(c)$. Then

~~~math
   \sum_{h\in\mathcal A}\ln\frac{1-c u_h}{1-u_h/2}
      \le (1+o(1))\sum_{j\in\mathcal J} Q'_{j-1}
                         + O_{\eta,\rho}(\mathcal E(H_0)).
~~~

Indeed $j>i(h)\ge h-O(\ln h)$ in those sets, so the error in (11) tends to zero uniformly as $H_0$ tends to infinity. Thus a summable bound on the shifted run minima over just the indicated union suffices to pay for the selected doublings. A bound proving summability for the full remaining selection is still open.

## Recovering the same series from disjoint signed words

Here is a version in which the test at a winner of width $w$ never counts binary sums at any width larger than $w$. It uses **one signed value representable in every color**, and counts how many such values there are. The groups of positions can be chosen adversarially.

Use the mesh above with $r_j$ replaced throughout by

~~~math
       k_j=\max(8,\lceil E(T_j)^{-1/3}\rceil),
             \qquad c_j=2^{\lfloor\log_2 k_j\rfloor}.
~~~

In band $j$ take a candidate $w,m$ and a winner as in the definition of $D_i$ with this new mesh. Set $v=m-w$, so $w/(3k_j)\le v\le w$. In this paragraph write $A_t$ for the ordinary set at **this multiplier** in width $t$ and $L_t=\ln|A_t|$. Use $A_t(I)$ to restrict the sites to $I$. Number the sites of each interval from zero. In each of the two intervals of lengths $w,v$, separately, group the sites arbitrarily into groups of $c_j$, allowing a last shorter group. Color each group injectively using $c_j$ colors. With $I_a,J_a$ the two sets of color $a$, put

~~~math
 \begin{aligned}
  R_a={}&\big(A_w(I_a)-A_w(I_a)\big)
                        \cap x^w\big(A_v(J_a)-A_v(J_a)\big),
  \\ Z={}&\min_{\text{groupings}}\max_{\text{colorings}}
                         \ln\left|\bigcap_{a=1}^{c_j} R_a\right|,
  \\ u_t={}&\ln|3A_t|-L_t,
  \\ C_x(w,v)={}&\frac{w}{v}
          \left[Z-u_w-u_v-L_v+\frac vw L_w\right]_+ .
 \end{aligned}                                                        \tag{12}
~~~

Here $3A_t$ is a triple sumset, and the positive part is taken after subtracting the two tripling costs. The subtraction of $L_v-(v/w)L_w$ accounts for unequal block lengths. These are finite counts in the same cyclic group.

Form $\widehat D_i$ by taking the minimum of $C_x(w,m-w)$ in place of $P_x(w,m)$, then $\widehat Q_j$ by the same rule as $Q_j$, with the new mesh. In particular omit a band if the ordinary rate increases along any of its cells. The endpoints $W_i\ge2g_i$ are again arbitrary.

**Theorem 3.** We have $0\le\widehat Q_j\le\delta_{j+1}$ and

~~~math
 \boxed{\displaystyle
   0\le\sum_{j=j_0}^N(\delta_{j+1}-\widehat Q_j)
          \ll 1+T_{N+1}^{2/3}\big(\ln(2+T_{N+1})\big)^{1/3}.}          \tag{13}
~~~

In particular (9) holds with $\widehat Q_j$ in place of $Q_j$ when $s_j\to0$. Uniform exponential growth is equivalent to boundedness of the positive Abel sums of $\widehat Q_j$.

### Proof of the return test

Let $R=(A_w-A_w)\cap x^w(A_v-A_v)$. The two injections in the [shared return argument](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) work without equal block lengths. A largest fiber gives the lower bound. For the upper bound add the pairs $(y,-x^{-w}y)$ with $y\in R$ to one chosen representation of each total in $A_w+x^w A_v$. The images are distinct and lie in a translate of $3A_w\times 3A_v$. Thus

~~~math
          L_w+L_v-L_m\le\ln|R|\le L_w+L_v-L_m+u_w+u_v .
~~~

Since $Z\le\ln|R|$, we have $`C_x(w,v)\le[P_x(w,m)]_+`$. At $w=g_i$, $m=g_{i+1}$ in a retained band this is at most $P(g_i,g_{i+1})$. This gives the asserted upper bound by telescoping.

Suppose $s_j\to0$. Lift at $w$ and write $X=X_w$ for its excess. We have $L_w/w\le 2s_j$ by concatenation, and $L_v/v\le 6k_js_j$ by inclusion. Thus $\ln(t/L_t)\ge T_j-O(\ln k_j)$ for $t=w,v$. The nesting argument proving (4) gives $X_v\ll X$. Apply [the coloring estimate (12) and the sumset estimate (13)](common-signed-returns-after-splitting-every-group-of-sites.md#from-volume-to-ordinary-words-in-a-color) in each interval at the lift. Both apply since the number of colors is polynomial in $T_j$, and the bounds for $u_t$ transfer by reduction. Each $u_t$ and each loss in log support per color is $O(X E(T_j))$ uniformly in both lengths. Here we use the estimates in terms of $X_t$ before replacing it by a two-block loss.

Starting with $R$, intersect successively with a suitable translate of each of the $2c_j$ colored sets $A_w(I_a),x^w A_v(J_a)$. At each step the difference of the current set and the colored set lies in a translate of $3A_t$ up to the corresponding scaling. Averaging over translations loses at most $O(X E(T_j))$ in log size. The differences of the final set belong to every $R_a$. Hence

~~~math
      Z\ge L_w+L_v-L_m-O(c_j X E(T_j)).
~~~

Substituting in (12) uses the exact identity
$P_x(w,m)=L_w+(w/v)(L_w-L_m)$. By (3), $P_x(w,m)\ge X/2$ for all these candidates once $j$ is large. Since $(w/v)c_j E(T_j)\ll 1/k_j$, we obtain the uniform estimate

~~~math
         (1-O(1/k_j))P_x(w,m)\le C_x(w,v)\le P_x(w,m).                \tag{14}
~~~

In particular it survives the minimum over all later widths in the test. The proof of (10) now gives $\widehat D_i\ge(1-O(1/k_j))P(g_{i-2},g_{i-1})$, since $k_j E(T_j)=O(1/k_j)$ and consecutive mesh sizes still differ by at most one eventually. The same summation bounds the total error by

~~~math
        O\left(1+\int_0^{T_{N+1}} E(t)^{1/3}\,dt\right),
~~~

proving (13). Abel summation gives the assertion on generating functions. If the limiting rate is positive, the upper bound by $\delta_{j+1}$ suffices.

For example, take $w\ge 2n_j$ and $v=w$, with any winner at $w$ and any grouping of each block into groups of $c_j$. The estimates above apply to any such $w$ irrespective of the mesh endpoints. By (1) at $a=n_j/2,b=n_j$ and (14), if the uniform bound fails then eventually there are colorings with

~~~math
       \ln\left|\bigcap_a R_a\right|
                \ge (1-O(1/k_j))\,n_j(s_{j-1}-s_j).
~~~

Thus a single decrease has a consequence at every later width, even when the sites supporting the simultaneous representations are required to be disjoint. We still lack a summable upper bound on the counts in (12) after the stated normalization and minimization.
