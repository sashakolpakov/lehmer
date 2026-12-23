# Periodic subset sums of short blocks at every spacing

## A finite theorem at the same primes

Suppose uniform exponential growth of ordinary binary subset sums fails. Use the [block theorem](the-overlap-and-every-other-block-in-one-prime-cycle.md#a-necessary-configuration-for-failure) and its entire family of primes and multipliers. Thus $N=m\lceil\ln m\rceil$, $p$ has $N$ bits, $x$ has order at least $N$ and

~~~math
    A_l=\sum_{i=0}^{l-1}\{0,x^i\},\qquad S_l=\ln|A_l|,\qquad
    \eta=S_N/N\to0,\qquad E_0=m\eta\sim S_m/2 .
~~~

Take $l$ consecutive binary positions every $h$ sites. For $h\ge l$ these are ordinary subset sums on a periodic set of positions. For $`h<l`$ each copy uses its own digits.

**Theorem.** There is an absolute $\beta>0$ such that the following holds simultaneously for

~~~math
     \eta^\beta m\le l\le m,\qquad 1\le h\le C m,\qquad
     1\le k\le\eta^{-\beta},\qquad 1\le r\le\exp(\eta^{-\beta})
~~~

with any fixed $C\ge1$. Put $`Y=r(A_l-A_l)`$, using repeated sumsets. The log of the largest fiber of

~~~math
         Y^k\longrightarrow\mathbb F_p,\qquad
               (y_j)\longmapsto\sum_{j=0}^{k-1}x^{jh}y_j
~~~

is at most

~~~math
        \boxed{(k-1)(S_l-h\eta)_++O_C(\eta^{2\beta} E_0).}            \tag{1}
~~~

Write $`F_k`$ for the log number of distinct outputs on $`A_l^k`$. Then

~~~math
 \boxed{\begin{aligned}
     S_l+(k-1)\min(S_l,h\eta)-O_C(\eta^{2\beta}E_0)
       &\le F_k
       \\ &\le \min\{kS_l,\ ((k-1)h+l)\eta+O_C(E_0)\}.
 \end{aligned}}                                                        \tag{2}
~~~

The same bounds hold for the output Shannon entropy with **independent fair binary digits**, or with independent uniform draws from the distinct elements of $`A_l`$.

For example, whenever $`h\eta\ge S_l`$ the **total** loss from independence is $`O_C(\eta^{2\beta}E_0)`$ through the entire range of $k$. The transition between the two rates occurs at the spacing $`S_l/\eta`$, even for blocks shorter than $m$ whose own growth profile can have [additional slopes](the-piecewise-linear-profile-before-the-block-length.md). The [Abel and one-step estimates](abel-means-and-one-step-gains-of-periodic-subset-sums.md) describe how the two rates can be recovered.

The proof needs an estimate for many quotients of the **same** short block. At short lengths one can no longer assume the auxiliary polynomial has only one nontorsion factor. We bound the combined loss from all the extra factors by comparing two shift lattices.

## Parameters and short lengths

Work first at the unit $\alpha$ in the [selection of the block](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length), with minimal polynomial $P$, degree $d$, $H=\ln M(P)$ and $E=mH$. Use the same letter $b$ as there, decreasing it in the estimates below if needed. We use $d\ll H^{200b}E$, $`S_m\le2E`$ and

~~~math
                     H\le\eta\le H+O(H^{200b}H)                      \tag{3}
~~~

by the [norm bound at length N](the-overlap-and-every-other-block-in-one-prime-cycle.md#transfer-to-the-prime-cycle). We prove estimates with $H^b m\le l\le m$, $1\le k\le H^{-b}$ and $\ln r\le H^{-b}$. We can take $\beta=b/2$ in the theorem.

Use $`B_u(P,j)`$ for the minimum of log covolume plus $u=\ln\sqrt2$ times codimension among lattices of multiples of $P$ fitting in $j$ sites. Use $`k_u`$ for the codimension at the greatest-rank optimizer. For $H^b m/4\le j\le m$ we have

~~~math
       k_u(P,j)\ll H^{150b}E,\qquad
       B_u(P,j)=S_j+O(H^{150b}E),\qquad
       \ln |R A_j|=S_j+O(H^{130b}E)\quad (\ln R\le H^{-5b}).         \tag{4}
~~~

Indeed $`S_j/j\le8H^{1-b}`$, which also bounds the collision log rate $t$. The least log measure along powers in the marked field is $H$. Thus $H\ge\exp(-t^{-c})$ and the [power comparison (2), (3), (9) and (10)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md) applies with $`200b<\min(c,1/48)`$. It also shows that the negative log collision probability differs from $`S_j`$ by $O(H^{150b}E)$. For the last estimate use the [dilation inequality (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube). Here and below alphabet sizes are positive integers.

Choose the greatest-rank optimizer for $P$ at $\lceil H^b m/3\rceil$, and let $`G_0`$ be the primitive gcd of its rows. It is nonzero by (4). The gcd has degree at most the codimension, and Jensen on independent rows in echelon form gives

~~~math
                \deg G_0\ll H^{150b}E,\qquad
                H_{G_0}:=\ln M(G_0)\ll H^{1-b}.
~~~

Indeed, after integer row reduction by leading position, orthogonalization in order of increasing degree gives each distance at least $`M(G_0)`$ by the leading coefficient and Jensen. Some row has nonzero constant term. Otherwise dividing the whole optimizer by the variable preserves the kernel, rank and cost, contradicting uniqueness of the greatest-rank optimizer by the decrease of the maximum row degree. The bound on measure now makes both endpoints units. By the degree choice in the block theorem, each nontorsion irreducible contributes at least $(1-H^{1/8})H$. Thus $`G_0`$ has $O(H^{-b})$ such factors with multiplicities. Every later optimizer for $P$ contains the earlier rows by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

At the other end we use the polynomial $G$ from the [last equal pair at length m](the-overlap-and-every-other-block-in-one-prime-cycle.md#lengths-from-one-block-to-any-fixed-multiple). For a polynomial $B$ let $`f_B(n)`$ be the log covolume of its first $n$ coefficient shifts. We have

~~~math
         P\mid G,\qquad G/P\text{ cyclotomic or }1,\qquad
         \deg G\ll H^{150b}E,\qquad f_G(m)\ll E.                      \tag{5}
~~~

Here a cyclotomic product may have repeated factors.

## Choosing nearby evaluations

Let $B=\lceil H^{-20b}\rceil$ and $`\mathcal A=\{2,\ldots,B+1\}`$. Given any spacing $h$ in the theorem, there is an integer $h'$ with

~~~math
 \begin{gathered}
       0\le h'-h\ll d B\ll H^{180b} E,\qquad
       J_a=(\alpha^{h'}-a)\mathcal O,\qquad \mathcal O=\mathbb Z[\alpha],
       \\ \ln[\mathcal O:J_a]\ge h'H-O_C(H^{140b}E)
                      \qquad (a\in\mathcal A).
 \end{gathered}                                                        \tag{6}
~~~

To see this, use the first $\lceil10d B\rceil$ integers starting at $h$. For each exterior root $z$ of $P$ and each $a$, delete a candidate nearest to $`\ln a/\ln|z|`$. The fraction left is at least $9/10$. In the absolute resultant for $P,T^{h'}-a$, the factors at nonexterior roots are at least one. For an exterior root divide its factor by $`|z|^{h'}`$. If $`(h+\lceil10d B\rceil)\ln|z|<(\ln2)/2`$, this ratio is bounded below by a positive absolute constant. Otherwise at distance $i\ge1$ sites from the deleted candidate it is at least $`c_C\min(1,i/m)`$, by the reverse triangle inequality. Summing the negative parts of the logs and averaging over survivors gives $`O_C(1+\ln(m/d))`$ per root and evaluation. Since $Bd\ln(e m/d)\ll H^{140b}E$, some candidate has the required total bound. This also works when the spacing is smaller than the number of candidates.

## A common bound for all extra divisors

For any $a\in\mathcal A$ consider the ideal $I=(P,T^{h'}-a)$, and the same lattice cost on its fitting part $`I_j`$. Its codimension is bounded by (4) throughout $l/2\le j\le l$, by nesting. In that interval the codimensions are nonincreasing by the two shift inclusions. At the last equal pair $j,j+1$ with $`j<l`$ we have $l-j\ll H^{150b}E$. By the [consecutive-width argument for ideals](one-recurrence-for-linear-readings-over-every-field.md#passing-to-the-last-equal-codimensions), the optimizer consists of the elements of $`I_j`$ divisible by a primitive polynomial $F$ of degree equal to its codimension. The variable is invertible modulo $I$ and the optimizer contains the earlier rows used to define $`G_0`$. Consequently $`F\mid G_0`$, and we take $F$ monic.

If $P\mid F$, monotonicity in width and padding at cost at most $u$ per position give

~~~math
                 B_u(I_l)\ge B_u(P,j)\ge S_l-O(H^{150b}E).           \tag{7}
~~~

Otherwise the optimizer has index $`|F(\alpha)(\mathcal O/J_a)|`$ in the full lattice of fitting multiples of $F$. Indeed $j-\deg F\ge d$, so the available shifts generate that entire image. In particular

~~~math
 \begin{aligned}
    B_u(I_l)&\ge \ln[\mathcal O:J_a]
                    -\ln|\mathcal O/(J_a,F(\alpha))|,
    \\ f_F(j-\deg F)&\le B_u(I_j)\le B_u(P,m)\ll E .
 \end{aligned}                                                         \tag{8}
~~~

We bound the subtracted term **summed over the evaluations**, even when $F$ changes. For each nontorsion irreducible $R$ occurring in any of these $F$ with $P\nmid F$, choose just one witnessing $F$. Then

~~~math
                         \ln|\mathrm{Res}(P,R)|\ll E.                \tag{9}
~~~

In fact write $D=\gcd(G,F)$, $U=G/D$, $V=F/D$. The common factor $D$ is cyclotomic or one. We have $P\mid U$ and $R\mid V$. Stack the first $\deg V$ shifts of $G$ over the first $\deg U$ shifts of $F$ in their common coefficient space. Their volume is

~~~math
           |\mathrm{Res}(U,V)|\,\exp f_D(\deg U+\deg V)
~~~

by factoring the Sylvester matrix through multiplication by $D$. It is at most $`\exp(f_G(\deg V)+f_F(\deg U))`$ by orthogonal projection. The two log volumes are $O(E)$ by (5), (8) and monotonicity, since both degrees are $O(H^{150b}E)$. The integral shift volume of $D$ is at least one. Multiplicativity of the resultant and coprimality give (9).

Put $`L_R=\mathcal O/R(\alpha)\mathcal O`$. For this single factor,

~~~math
    \sum_{a\in\mathcal A}\ln|L_R/J_a L_R|
        \le \ln|L_R|+d\sum_{a\lt a'}\ln|a-a'|\ll E.                    \tag{10}
~~~

For the first inequality map $`L_R`$ diagonally to the product of the quotients. Its image contains, separately in each coordinate $a$, the multiples by $`\prod_{a'<a}(a-a')`$ with all **earlier** coordinates zero, by using the polynomial $`\prod_{a'<a}(T^{h'}-a')`$. In the successive coordinate projections the loss is at most the absolute value of this integer to the power $d$, since all groups have at most $d$ generators. The second inequality uses (9) and $dB^2\ln B\ll E$.

For a product of factors the log cokernel on a finite group is at most the sum of the log cokernels. This follows by bounding the kernel of a composition. The cyclotomic part $`C_F`$ of $F$ costs at most

~~~math
           \ln|\mathrm{Res}(C_F,T^{h'}-a)|
                       \le (\deg F)\ln(1+a)
~~~

at each evaluation, by quotienting first by $`C_F,T^{h'}-a`$. Summing (10) with the multiplicities allowed by $`G_0`$ therefore gives

~~~math
       \sum_{a:\ P\nmid F}\ln|\mathcal O/(J_a,F(\alpha))|
                            \ll H^{-b}E .                            \tag{11}
~~~

This is where using the two widths in (9) avoids any dependence on the discriminant or the number of cyclotomic divisors.

## Interpolation and the original spacing

By (11), all but $O(H^{-9b})$ evaluations have the subtracted term in (8) at most $H^{8b}E$, or satisfy (7). For each of these good evaluations, (6)–(8) imply

~~~math
               \ln |A_l\bmod J_a|
                    \ge\min(S_l,h'H)-O_C(H^{8b}E).                  \tag{12}
~~~

Indeed in the [one-metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) every trial for $`I_l`$ contains the original optimizer for $P,l$, so its codimension is $O(H^{150b}E)$. Its absolute minor sum dominates its covolume. This gives the lower bound $`B_u(I_l)-O(H^{130b}E)`$ for the log support. For any $\ln R\le H^{-4b}$ a single coset contains at most

~~~math
         \exp\{(S_l-h'H)_++O_C(H^{8b}E)\}
~~~

elements of $`R(A_l-A_l)`$. Add a representative of each occupied residue of $`A_l`$ to that fiber. The translates are disjoint and fit in a translate of $`(2R+1)A_l`$, so (4) and (12) apply.

Now fix the total at spacing $h'$ and use $k-1$ distinct good evaluations. Each value $`\sum_{j<k}a^j y_j`$ is known modulo $`J_a`$, and belongs to $`R(A_l-A_l)`$ with $R=r k (B+1)^k$, within the preceding range. Once the values are specified, these $k-1$ evaluations and the total at $\alpha^{h'}$ recover the whole input by interpolation over the field. This proves (1) at $h'$ with error $`O_C(H^{7b}E)`$ and with $H$ in place of $\eta$. In particular there are at least $`\exp\{kS_l-(k-1)(S_l-h'H)_+-O_C(H^{7b}E)\}`$ different totals for binary blocks at $h'$.

For each such total choose one tuple and multiply entry $j$ by $\alpha^{j(h'-h)}$. These new tuples have distinct totals at the **original** spacing $h$ and lie in $`A_{l+w}^k`$ for $w=k(h'-h)$. Add all of them to a fixed fiber on $Y^k$. The translates are disjoint and their union lies in a translate of $`((2r+1)A_{l+w})^k`$. The log size per coordinate is at most $`S_l+O_C(H^{120b}E)`$ by (4) on the first $l$ positions and $w\ln(2r+2)$ on the rest. This proves (1) at $h$ using (3), with room in the error exponent.

Dividing the number of inputs by the maximum fiber gives the lower bound of (2). For uniform distinct readings the same argument bounds negative log peak. For fair digits the entropy of each input is at least its negative log collision probability. Apply (4) and subtract at most the log maximum fiber from the joint input entropy.

For the upper bound, put $n=(k-1)h+l$. Every output on $`A_l^k`$ belongs to $`kA_n`$. At $`n<m`$ use (4) at $m$. For $n\ge m$, (5) and the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
   f_G(n)-nH\ll E\left(1+\frac{\ln(n/m)}{\ln(m/\deg G)}\right).
~~~

Here $`\ln(n/m)=O_C(\ln(1/H))`$. The [projection bound (5)](the-piecewise-linear-profile-before-the-block-length.md#one-lower-envelope) gives $`\ln|kA_n|\le nH+O_C(E)`$. The other upper bound is the log number of input tuples.

Finally (1) and (2) pass to every prime selected with this $m$. The [norm test](the-overlap-and-every-other-block-in-one-prime-cycle.md#transfer-to-the-prime-cycle) preserves every equality of inputs and outputs used in the conclusions. The degree is $`O_C(mH^{-b})`$ and the log coefficient one-norm is $`O_C(\ln m+H^{-b})`$. All evaluations by auxiliary integers took place before reduction. This completes the proof.
