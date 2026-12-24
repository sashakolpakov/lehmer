# Many disjoint binary sets retaining the two-block loss

## A common set of directions at the original prime

Assume uniform exponential growth fails. We can omit a set of dyadic bands whose indices have finite sum of reciprocals, with the sharper tail bound (7) below. For **every** sufficiently large width $n$ in the retained bands, minimize the log binary count among $n$-bit primes $p$ and elements $x$ of order at least $n$. Use any winner. In the additive group modulo $p$ write

~~~math
 A_I=\sum_{j\in I}\{0,x^j\},\quad A=A_{[0,n)},\quad
 S=\ln|A|,\quad s=S/n,\quad Q=2S-\ln|A+x^n A|,\quad
 D_*=(A-A)\cap x^n(A-A).
~~~

A scalar in front of a set denotes dilation. Write $A^{(+m)}$ for a sum of $m$ copies.

**Theorem.** There are absolute constants $C,\gamma>0$ such that on putting

~~~math
           r=\lfloor s^{-\gamma}\rfloor,\qquad
           m_*=\lfloor Qs^{-1+2\gamma}\rfloor ,
~~~

there are disjoint sets of positions $`I_0,\ldots,I_{r-1}`$ in $`[m_*,n)`$ with

~~~math
        |I_i|\le CS,\qquad
        \sum_{i\lt r}(S-\ln|A_{I_i}|)\ll s^\gamma Q .                    \tag{1}
~~~

There is a set $V$ with $`\ln|V|\ge S-O(s^\gamma Q)`$ and translations $`b_i`$ such that $`b_i+2^i V\subseteq A_{I_i}`$ for each $i$. In particular

~~~math
         b+\sum_{i\lt r}2^i V\subseteq A,\qquad b=\sum_{i\lt r}b_i.           \tag{2}
~~~

The choices from $V$ in the sum are independent. There is also $B\subseteq V$ with

~~~math
        \boxed{\displaystyle
        \ln|B|\ge (1-O(s^\gamma))Q,\qquad
        \sum_{i\lt r}2^i(B-B)\subseteq\bigcap_{j=0}^{m_*}x^jD_* .}                             \tag{3}
~~~

In particular for every $y\in B-B$ we have

~~~math
           k x^{-j} y\in D_*
         \qquad(0\le k<2^r,\quad 0\le j\le m_*).
~~~

Each nonzero $y$ gives a progression of length $2^r$ at **every** one of these shifts. In (3) one may even use a different difference at each binary place.

The previous [partition into disjoint masks](../2026-12-19/disjoint-binary-masks-retaining-the-entire-common-measure.md) allowed loss on the scale of the excess over the linear term. That can use up the entire quantity $Q$ in (3). We keep the **sum** of the losses smaller by a power of $s$. The main tool is an extension of one short mask in many colors, with a volume estimate independent of the length of the extension.

## From the disjoint sets to the directions

The [alphabet bound](../2026-12-23/a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) applied to the minimizing lift gives $`\ln|A^{(+3)}|\le S+O(s^\rho Q)`$ for an absolute $\rho>0$. Reduction can only decrease the enlarged count. Decrease $\gamma$ so that $2\gamma\le\rho$. For a tuple $`a_i\in A_{I_i}`$ record the $r-1$ values

~~~math
                       a_{i+1}-2a_i,\qquad 0\le i\lt r-1 .
~~~

Each record lies in a translate of $A^{(+3)}$, by complementing the subtracted words. By (1) one list of records occurs for at least $\exp(S-O(s^\gamma Q))$ tuples. Its first entries form $V$, since every subsequent entry then has the form $`b_i+2^i a_0`$. This is the [recurrence argument for disjoint positions](../2026-12-22/long-progressions-in-the-binary-sums-from-disjoint-masks.md) using the enlarged count. Disjointness gives (2).

Take a largest fiber of $(v,w)\mapsto v+x^n w$ on $V^2$. Since $`V\subseteq A_{I_0}`$, the first coordinates form a set $B$ of size at least $`|V|^2/|A+x^n A|`$. Also $B-B$ is contained in both $V-V$ and $x^n(V-V)$. Write $`A'=A_{[m_*,n)}`$. In (2) the containing set can be taken to be $A'$ by disjointness and the location of the masks. Subtract (2) from itself to put the sum in (3) inside both $A'-A'$ and $x^n(A'-A')$. Multiplication by $x^{-j}$ for $`0\le j\le m_*`$ moves all positions of $A'$ into the original word. This proves (3). For each difference use either that value or zero at every place. We have $`2^r<p`$ eventually, for instance by the [lower bound on the rate](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands).

## An extension independent of the final width

Let $G$ be monic integral of degree $D\ge1$ with constant term $\pm1$. Write $`T_m`$ for the lattice of its multiples in $m$ positions and $`F_m=\ln\det T_m`$. Assume

~~~math
        N\ge 2w,\qquad D\le w/2,\qquad F_w\le C_0 wt,
                  \qquad 0\lt t\ll_{C_0}1 .
~~~

A mask on the last $w$ sites has $`K_0`$ distinct binary sums modulo $G$. We prove that the first $N-w$ positions can be divided into $`R\asymp_{C_0}1/t`$ colors, each of size $`O_{C_0}(Nt+1)`$, with the following property. Combine **any** one color with that suffix mask. In **every additive quotient** of the reading modulo $G$ the resulting log count is at least the full log count in that quotient minus

~~~math
               F_w-\ln K_0+O_{C_0}\big(D\ln(\mathrm e w/(Dt))\big).
                                                                         \tag{4}
~~~

The coloring uses only $G,w,N,t$. Different suffix masks can be assigned to different colors. In particular the error has no term $D\ln(N/w)$.

Use an orthonormal row matrix $`P_m`$ projecting off the real span of $`T_m`$. Denote the columns of $`P_N`$ by $`f_i`$. The last $w$ columns are $`R_0P_w`$ with $`\ln|\det R_0|=F_w-F_N`$. With $`Q_j=\sum_{i\ge j} f_i f_i^{\mathsf T}`$ we have

~~~math
        f_j^{\mathsf T} Q_{j+1}^{-1} f_j
          =\exp(2(F_{N-j}-F_{N-j-1}))-1=O_{C_0}(t)
                        \qquad (j\lt N-w).
~~~

These are the [suffix identities](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#enlarging-one-suffix). The bound uses concavity of log covolume in the number of shifts and $`F_D=0`$.

### A simultaneous volume and rounding estimate

Use [Lewis coordinates](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#the-common-metric) for these columns, so $`v_i=T f_i=\omega_i u_i`$ with $T$ invertible and

~~~math
          \|u_i\|=1,\qquad \sum_i\omega_i u_i u_i^{\mathsf T}=I_D,
                      \qquad 0<\omega_i\le1 .
~~~

Let $`H_0`$ consist of prefix sites with $`\omega_i>t`$. For a set $E$ put
$`L(E)=\sum_{i\in E}\omega_i u_i u_i^{\mathsf T}`$, and let $U$ be the full suffix. Choose the largest power of two $R$ with $`Rt\le c_0`$ for a sufficiently small constant $`c_0`$ depending only on $`C_0`$. We can give the prefix $R$ colors, each with at most one site per consecutive group of $R$ prefix positions in a fixed partition, so that each color $J$ satisfies

~~~math
 \begin{aligned}
      Q_{N-w}/R+\sum_{i\in J,\ i\ge j} f_i f_i^{\mathsf T}
              &\succeq Q_j/(2R)                    &&(0\le j\le N-w),
      \\ L(J\setminus H_0)+ L(H_0\cup U)/R
              &\succeq I_D/(2R).
 \end{aligned} \tag{5}
~~~

Here are details of the simultaneous use of the [partition proof at every cut](../2026-12-19/disjoint-binary-masks-retaining-the-entire-common-measure.md#a-partition-with-one-of-every-color-per-group). In its second system use the prefix in reverse order with artificial starting covariance $`Q_{N-w}`$. In its first system use the rows $`\sqrt{\omega_i}u_i^{\mathsf T}`$ off $`H_0`$ on the prefix, zero on $`H_0`$, with artificial covariance $`L(H_0\cup U)`$. At a stage with $q$ parts each part has $1/q$ of both artificial covariances. While the lower bounds in (5) hold at $q$, the reversed linear fit has squared real row norms $`O_{C_0}(qt)`$ by the suffix identities. Normalizing the first system by the inverse square root of its current Gram matrix including its artificial contribution gives real rows of squared norm at most $2qt$ and operator norm at most one. Neither artificial block is signed.

As in that proof, pad the last group and pair the remaining members of each group within each part. Concatenate the two systems for both members in separate input spaces and sign the pairs, with opposite signs inside each pair. The row signing bound gives relative errors $`O_{C_0}(\sqrt{qt})`$ in the first system and, by the linear fit through the cut, $`O_{C_0}((qt)^{1/4})`$ at every suffix cut. Split both artificial contributions exactly in half. These errors sum to $`O_{C_0}((Rt)^{1/4})`$ over the dyadic stages, closing the induction for small $`c_0`$.

Put $E=J\cup U$. The first inequality at $j=0$ gives

~~~math
 L(E)\succeq\sum_{i\in E}v_i v_i^{\mathsf T}
    \succeq \frac1{2R}\sum_i v_i v_i^{\mathsf T}
    \succeq \frac{t}{2R} L(H_0).
~~~

The second inequality in (5) gives $`L(E)+L(H_0)/R\succeq I_D/(2R)`$. Therefore $`L(E)\succeq tI_D/(6R)`$.

For the unit-side projected cube $`Z_E=\sum_{i\in E}[-1/2,1/2] f_i`$ the sum of absolute maximal minors of the $`v_i`$ is $`\mathop{\mathrm{vol}}(TZ_E)`$. Replacing each absolute minor of the unit directions by its square only decreases this sum, giving $`\mathop{\mathrm{vol}}(TZ_E)\ge\det L(E)`$ by Cauchy–Binet. The corresponding full volume is at most $D^D/D!\le e^D$ by Hadamard and $`\sum_i\omega_i=D`$. Undoing $T$, and writing $Z$ for the full projected cube, gives

~~~math
                    \ln\mathop{\mathrm{vol}}Z_E
             \ge\ln\mathop{\mathrm{vol}}Z-O_{C_0}(D\ln(1/t)).              \tag{6}
~~~

### Counting after rounding

At any site of $J$, its squared cost of representation by later columns in $E$ is at most $`O_{C_0}(Rt)`$ by (5) at the next cut. Choose $`c_0`$ small enough that this is below $67/3200$. The [triangular rounding argument](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#enlarging-one-suffix) now applies to each $`y\in Z_E/16`$. It gives signs on $J$ with projection $z$ satisfying

~~~math
                  \|R_0^{-1}(z-y)\|\le51\sqrt D+\sqrt w .
~~~

Indeed the prefix center has coefficients bounded by $1/32$, and the full suffix part costs at most $\sqrt w$ in these coordinates. Adding any of the $`K_0`$ distinct sign readings on the actual suffix mask changes the error by at most another $\sqrt w$. Sign and binary counts agree modulo $G$ since on a fixed mask they differ by an affine change with linear part two in a torsion-free group.

Each $y$ is thus covered at least $`K_0`$ times, with each full output covering volume at most $`e^{F_w-F_N}(C\sqrt{w/D})^D`$. Integrate and use (6) to bound the log binary count modulo $G$ from below by

~~~math
          \ln K_0 + F_N-F_w +\ln\mathop{\mathrm{vol}}Z
                   - O_{C_0}\big(D\ln(\mathrm e w/(Dt))\big).
~~~

On the other hand the log count of **all ternary** words modulo $G$ is at most $`F_N+\ln\mathop{\mathrm{vol}}Z+D\ln3`$. Indeed the projected integer lattice has covolume $`e^{-F_N}`$ and a fundamental cell in $Z$ by rounding before projection. Its translates by ternary outputs fit in a translate of $3Z$.

Now use binary readings. In any further quotient, add any one fiber of full binary readings modulo $G$ to one representative for each quotient output. All the sums are distinct modulo $G$ since the quotient recovers the representative, and they are ternary. This bounds the fiber size by the ternary count divided by the full binary count in the quotient. Applying this bound to the retained readings proves (4), also for quotients with two-torsion.

## Intermediate widths on the retained bands

We first specify the exceptional set. Fix $`0<\varepsilon<1/3`$. Write $`s_j`$ for the minimum log count divided by the length among nontorsion units at length $2^j$. The result holds outside a set $\mathcal E$ with

~~~math
               \sum_{j\in\mathcal E,\ j\ge J} 1/j
                       \ll_\varepsilon s_J^{1/3-\varepsilon}.         \tag{7}
~~~

Here the constants $C,\gamma$ may depend on $\varepsilon$. Taking $\varepsilon=0.1$ gives absolute constants.

Use the [band selection and lifting proof](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), with $`\Delta_j=s_j-s_{j+a}`$ for the same fixed integer $a$ as there and $`z_j=\Delta_j/s_j`$. Use the two retained inequalities

~~~math
                 z_j\le s_j^\varepsilon,\qquad
                  jz_j\le s_j^{-1/3+\varepsilon}.
~~~

Failure of either implies $`1/j\ll z_js_j^{1/3-\varepsilon}`$ since $`1/j\ll s_j^{1/3}`$. Summing gives (7) by the same telescoping integral. For $`2^j\le n<2^{j+1}`$ in the retained bands the lifting proof applies since $`j\Delta_j s_j^{1/3}\le s_j^{1+\varepsilon}`$ and $`z_j=o(1)`$. Every winner lifts to a minimizing unit $\alpha$ of degree $d$. We have

~~~math
          s\sim s_j,\qquad d\ln(2n)=o(S),\qquad
                   1\ll Q,\qquad Q/S\ll s^\varepsilon .
~~~

For the lower bound use $1\ll Y\ll X\ll Q$ in the [native lattice estimates](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#the-data-at-two-lengths). All binary equalities through $2n$ agree with their reductions at $x$.

Choose an integer $h>2/\varepsilon$ and put $`t_i=s^{i/h}`$ for $1\le i\le h$. Let $`M_v`$ denote the greatest-rank optimizer at price $u=\ln\sqrt2$ among lattices of relations at $\alpha$ of width $v$. Thus $`C(v)=\ln\det M_v+u(v-\mathop{\mathrm{rank}}M_v)`$ is the minimum cost. Take integer widths $`w_i\in[Q/t_i,2Q/t_i]`$ with equal codimensions at $`w_i,w_i+1`$. By the [intermediate degree bound](iterating-residue-class-projections-inside-the-optimizing-lattice.md) these widths exist and $`M_{w_i}`$ consists of all fitting multiples of a monic unit polynomial $`G_i`$ of degree $`D_i`$. For some $\eta>0$,

~~~math
     C(w_i)\ll Q,\qquad D_i\ln(\mathrm e w_i/(D_i t_i))\ll s^\eta Q .
                                                                         \tag{8}
~~~

Here is the short justification of the saving without any upper bound on $j$ in terms of $1/s$. Apply the [collision comparison (1)–(2)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md#the-two-estimates) at width $`w_i`$ itself. Its negative log collision probability is between $\ln2$ and the log binary count, which is at most $`2C(w_i)\ll Q`$ by the [binary lattice comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). Thus its collision rate $\tau$ is $`O(t_i)`$. Every nontorsion unit in $\mathbb Q(\alpha)$ has log measure at least $s-d\ln(2n)/n\sim s$ by minimality at $n$ and the [embedding upper bound](../2026-12-19/a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact). This exceeds $\exp(-\tau^{-c})$ eventually for every fixed $c>0$. The comparison bounds the codimension at price $\sqrt\tau$ by $O(\tau^c Q/\ln(1/\tau))$ for an absolute $c>0$. Raising the price to $u$ only decreases the codimension. Since the list of exponents is fixed and $`w_i\ll Q/t_i`$, monotonicity of $`z\ln(\mathrm e w_i/(zt_i))`$ for $`0<z\le w_i`$ gives (8), decreasing $\eta$ as necessary.

By padding, $`G_{i+1}\mid G_i`$. We can therefore use (4) from each chosen width to the next with the new polynomial as quotient. At the final step we use evaluation at $\alpha$. The ratios of successive widths tend to infinity, including $`n/w_h\gg S/Q`$.

## Separating the short masks

For $`m=w_i`$ or $`m=\lfloor(1-s^{1/(4h)})w_i\rfloor`$, the log count of **all** words at width $m$ modulo $`G_i`$ is at least

~~~math
                    \ln\det M_{w_i}-O(s^\eta Q).                      \tag{9}
~~~

Here and below we may decrease $\eta$ finitely many times. Indeed the [submodularity of the lattice cost](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) applied to an interval and its unit translate makes $C$ concave. The proof uses just translation invariance and holds at $\alpha$. Thus $`C(m)\ge(m/w_i)C(w_i)`$. For the binary reading modulo $`G_i`$ the log count at $m$ is at most $`2C(w_i)`$ by padding and the binary lattice comparison at $`w_i`$, where $`M_{w_i}`$ is admissible for this polynomial. Its rate is $`O(t_i)`$. Its lattice cost at price $u$ is at least $C(m)$ since $`G_i(\alpha)=0`$. Apply the [growing penalty bound (1)](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence) with parameter the inverse twentieth power of that rate. The price there exceeds $u$ eventually and its excess term is at most the log count. This proves (9).

Start with **all** positions at $`w_1`$. Put $`m=\lfloor(1-s^{1/(4h)})w_3\rfloor`$. Extend first to $`w_2`$ and then to $m$, choosing just one color at each step. At each incoming width $`w_i`$ the determinant $`F_{w_i}`$ in (4) is exactly $`\ln\det M_{w_i}`$. Thus (4), (8) and (9) give a mask $I$ of width $m$ with

~~~math
          |I|\ll w_1+w_2 t_1+m t_2\ll Qs^{-1/h},
          \qquad
          \ln|\text{binary readings on }I\bmod G_3|
                           \ge\ln\det M_{w_3}-O(s^\eta Q).
~~~

Let $`\ell=w_3-m`$. Translate $I$ independently and uniformly $r$ times by integers in $[0,\ell]$. All copies fit at width $`w_3`$, and their individual counts modulo $`G_3`$ are unchanged because the variable is a unit. The expected sum of pairwise intersection sizes is at most

~~~math
          \binom r2\frac{|I|^2}{\ell+1}
                  \ll r^2 Q s^{3/(4h)} ,
~~~

since $\ell\asymp Qs^{-11/(4h)}$. Take a choice no worse than this expectation. Delete repeated sites, keeping one copy of each. Each deletion loses at most $\ln2$ in log count. We obtain $r$ disjoint masks with total positive deficit relative to $`\ln\det M_{w_3}`$ at most $O((rs^\eta+r^2s^{3/(4h)})Q)$.

## Reaching the full width

At every remaining step use (4) with different colors for the $r$ suffix masks. There are enough colors for small $\gamma$ since the number at step $i$ is comparable to $`1/t_i`$. Put the previous masks on the last $`w_i`$ sites, so the new masks stay disjoint. Use (9) at each new intermediate width. As there are only $h$ widths, after passing from $`w_h`$ to $n$ the total deficit from $S$ is

~~~math
                       O((rs^\eta+r^2s^{3/(4h)})Q).
~~~

Each mask uses $`O_h(Qs^{-1/h}+ns)=O_h(S)`$ sites since $`1/h<\varepsilon`$. Take $`0<\gamma<\min(\eta/2,1/(4h),1/4)`$ sufficiently small. We still need the empty initial interval in (1).

In the last extension the prefix has length $`n-w_h\sim n`$, while $`m_*/n\le (Q/S)s^{2\gamma}=o(1)`$. Each color there uses at most one site per consecutive group of $R\asymp1/s$ sites by (5). Delete the first $`m_*`$ sites of the word from every mask. The total extra loss is at most

~~~math
                     O(r(1+m_*s))=O(s^\gamma Q),
~~~

since $1\ll s^\eta Q$ by (8) and $`D_h\ge1`$. This proves (1) at $\alpha$ and therefore at the prime.

## A test using only integer multiples and orbit segments

Let $`b_*=\ln|D_*|`$. For an actual minimizing input in the theorem define

~~~math
  T_*=\{y\in D_*: k x^{-j}y\in D_*
        \text{ for } 0\le j\le\lfloor b_*/\sqrt s\rfloor,\quad
             0\le k\le\lfloor 1/s\rfloor\}.
~~~

Then $`\ln|T_*|\ge (1-O(s^\gamma))b_*`$. Indeed $`|D_*||A+x^n A|\le |A^{(+3)}|^2`$. Add $(d,-x^{-n}d)$ for each $`d\in D_*`$ to one representative per two-block output. All resulting pairs are distinct and belong to $(A+A-A)^2$. The alphabet bound gives $`b_*\le Q+O(s^\rho Q)`$. Thus the test ranges fit inside the rectangle in (3) eventually, and $`T_*`$ contains $B-B$. The same proof allows every fixed power of $1/s$ as the upper limit for $k$.

This combines the [orbit requirement](../2026-12-23/a-common-orbit-in-the-two-block-overlap-at-every-prime.md#no-assumed-speed-of-decay) with simultaneous integer multiples. Consequently a uniform inequality $`|T_*|\le |D_*|^{0.99}`$ at the minima for sufficiently large widths and sufficiently small $s$ would imply uniform exponential growth. That inequality remains open.

These results put many independent choices inside the ordinary sumset and its common differences. The number of choices in (3) is measured relative to $Q$. No bound here forces $S$ to be proportional to $n$.
