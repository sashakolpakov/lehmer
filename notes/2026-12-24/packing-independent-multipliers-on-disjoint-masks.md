# Packing independent multipliers on disjoint masks

## An upper bound with no lattice density assumption

At an odd prime $p$, let $`n=\lceil\log_2p\rceil`$ and let $x$ have order at least $n$. For $J\subseteq[0,n)$ use $`A_J=\sum_{i\in J}\{0,x^i\}`$, writing $`A_j`$ for the first $j$ sites and $`A=A_n`$. Put

~~~math
              S=\ln|A|,\qquad k=\ln(|A+A|/|A|).
~~~

Use $m=n-w$ input sites, $0\le w\le n/4$. Suppose $r\ge2$ pairwise disjoint masks $`J_a\subseteq [0,n)`$ admit a common nonempty alphabet $`\mathcal C\subseteq\mathbb F_p^\times`$ with independent choices at every position. More precisely, for an integer $L\ge1$ there are centers $`y_a`$ such that

~~~math
       y_a+\sum_{i\lt m}\sum_{c\in\mathcal C} e_{c,i} c x^i\in A_{J_a}
             \quad\text{for every }a,\qquad
       e_{c,i}\in\mathbb Z,\quad\sum_c |e_{c,i}|\le L
                                  \quad\text{for every }i .            \tag{1}
~~~

Write $`M=1+|\mathcal C|`$. For all sufficiently large $n$ assume

~~~math
                            k\ln n\le c_0 n
~~~

with a sufficiently small absolute $`c_0>0`$. This holds automatically for $w\le n/\ln^4 n$, since (1) implies $k\le w\ln3$.

There is a nontorsion algebraic unit $\alpha$ reducing to $x$, of degree $d\ll k$ and log Mahler measure $H$, with identical binary and ternary partitions through width $n$. Write $O=\mathbb Z[\alpha]$ and form the ideal and its index

~~~math
     \mathfrak a=\left\{z\in O:zO\subseteq
           \bigcap_a\sum_{j\in J_a}\mathbb Z\alpha^j\right\},
             \qquad J=[O:\mathfrak a].
~~~

This is the largest ideal inside the intersection, and $J$ is finite. For the complete set of progressions modulo $r$ this gives $J=[O:\mathbb Z[\alpha^r]]^2$. For arbitrary masks one may replace $J$ by one for a weaker bound.

Use the groups of embeddings in the [volume estimate (1)–(2)](volume-of-a-common-multiplier-alphabet.md#the-additional-loss-from-independent-choices). The neutral embeddings form one group. On each side of the unit circle separately group the embeddings by
$`2^j/d\le |\ln|\sigma\alpha||<2^{j+1}/d`$. Write $`b_G`$ for the size of a nonempty group $G$ and put

~~~math
     \mathcal H=\sum_G\frac{b_G}d\ln\frac{d}{b_G},\qquad
     Q=\frac{\exp((wH-\ln J)/d+\mathcal H/2)}{rL}.
~~~

**Theorem.** With absolute constants,

~~~math
   \boxed{\displaystyle
        \ln M\le \min\left\{C Q^2,\,
                       d\ln\left(1+\frac{C Q}{\sqrt d}\right)\right\},
                 \qquad e^{\mathcal H}\ll\ln(2d).}                    \tag{2}
~~~

In particular the single estimate

~~~math
   \boxed{\displaystyle
       wH\ \ge\ \ln J+d\ln(rL)+\ln M+
              \frac d2\ln\min(d,\ln M)-\frac d2\mathcal H-O(d) }      \tag{3}
~~~

holds even for sparse alphabets. For $\ln M\ge c d$ with fixed $c>0$ this gives

~~~math
    wH\ge \ln J+d\ln(rL)+\ln M+
                    \frac12d\ln d-O_c(d\ln\ln(3d)).                  \tag{4}
~~~

In particular, put $s=S/n$. Uniformly for $1\le w\le n/\ln^4 n$, if $`\ln M\ge c\,ws`$ with any fixed $c>0$, necessarily

~~~math
        \boxed{\displaystyle
         d\ll_c\frac{ws}{\ln(2+ws)},\qquad
         w\gg_c\frac{d\ln(2d)}{H}.}                                   \tag{5}
~~~

Thus the degree is smaller than the available log count by a logarithmic factor. This includes the entire range up to $n\exp(-\sqrt{\ln n\ln\ln n})$ for large $n$. This leaves open the exclusion of such alphabets at bounded degree and a single large fixed $r$. The estimates do not require a small fundamental cell relative to the alphabet.

## A common lift for all the masks

Fix $c\in\mathcal C$. Two disjoint masks and the two choices $0,c$ give a translate of $`c(A_m+A_m)`$ inside $A$. Since $`A=A_m+x^m A_w`$ and $`|A_w+A_w|\le3^w`$, we get $k\le w\ln3$. Using only the smallest mask gives

~~~math
              S\le (n/r+w)\ln2\le (3n/4)\ln2 .                       \tag{6}
~~~

Apply the [digit lifting proof (5)–(7)](../2026-12-22/the-order-forced-by-a-universal-difference.md#lifting-the-whole-containment) to $A$ at width $n$. Here are the parameters. Fix the sufficiently large absolute exponent $`C_2`$ of that proof and take $`K=2^{\lceil C_2\log_2 n\rceil}`$. The binary digit-place bound gives
$`\ln|K\cdot A|\le S+O_{C_2}(k\ln n)`$ for the sum of $K$ copies, so this is at most $0.8n\ln2$ upon decreasing $`c_0`$. The fiber estimate at price $\ln(K/n^3)$ and last equal codimensions then give a primitive polynomial $F$ of degree $D=o(n)$ vanishing at $x$, satisfying

~~~math
          n\ln M(F)+4D\ln n\le 0.8n\ln2+O(\ln n).                    \tag{7}
~~~

Here $M(F)$ denotes Mahler measure. Indeed the estimate there before moving $2D\ln M(F)$ uses only the upper bound for $`\ln |K\cdot A|`$ and its fixed linear gap below $\ln p$. It gives $\ln M(F)\le 0.8\ln2+o(1)$ in this range, sufficient both for unit endpoints and for moving that term.

Choose an irreducible factor vanishing at $x$, with root $\alpha$, degree $d$ and log measure $H$. Every equality with coefficients of absolute value at most four on powers through exponent $n$ lifts since $`nH+d\ln(4(n+1))<\ln p`$ by (7). The binary and ternary set sizes therefore agree at $x$ and $\alpha$. The [basis cube estimate after (7)](../2026-12-22/the-order-forced-by-a-universal-difference.md#lifting-the-whole-containment) gives $(3/2)^d\le e^k$ by reserving the first $d$ positions. A root of unity of order $v$ would have $v\ge n$ and degree at least $v/(2(1+\ln v))$. Indeed
$`v/\varphi(v)\le \prod_{p\mid v}(1-p^{-2})^{-1}\sum_{j\mid v}1/j\le 2(1+\ln v)`$.
This contradicts the degree bound if $`c_0`$ is small. Thus $\alpha$ is nontorsion.

With the original exponents in each mask, lift one binary output for each choice in (1). Differences along unit coefficient edges at the same site and letter agree across all choices and masks. At the next site the corresponding difference is multiplied by $\alpha$. All these statements follow by the coefficient comparison just proved, since each tests at most four outputs and exponents at most $n$. The arrays are connected through zero by such edges, so the full affine identity holds with each letter $c$ replaced by an integral lift $`q_c`$. The $`q_c`$ are distinct and nonzero. The first $d$ sites give $`q_c O\subseteq\sum_{j\in J_a}\mathbb Z\alpha^j`$ for every $a$. Thus $`q_c\in\mathfrak a`$ and the index is finite since $\mathfrak a$ contains a nonzero principal ideal. For all residue classes modulo $r$, class zero gives $`q_c O\subseteq\mathbb Z[\alpha^r]`$ and forces equality of fields. Each mask has at least $d$ sites by rank, so its span is $\alpha^a\mathbb Z[\alpha^r]$. The ideal is the conductor, since multiplication by $\alpha$ is invertible on $O$. Its index follows from the [trace dual formula (3)](the-conductor-and-the-density-of-binary-table-lags.md#the-conductor-and-the-two-norm-bounds).

The geometry below works directly for any lift satisfying these identities, with $m\ge d$, $n/2\le m\le n$ and $H\le1$.

## Averaging all the output widths

Use the real embedding space with squared norm $`\sum_\sigma |v_\sigma|^2`$ counting both complex conjugates. Divide expanding coordinates of $`q_c`$ by $(\sigma\alpha)^w$, leaving other coordinates unchanged. Let $B$ be the convex hull of the resulting letters, their negatives and zero, and $`B_G`$ its projection to group $G$. Write $`h_B`$ for the support function and $`g_G`$ for a standard real Gaussian vector on that group. We claim

~~~math
                 \mathbb E h_{B_G}(g_G)\ll\frac{\sqrt{b_G}}{rL}.      \tag{8}
~~~

Write $\tau$ for the lower endpoint of the dyadic interval, taking $\tau=0$ on the neutral group. On a contracting or neutral group set $`T=\mathop{\mathrm{diag}}(\sigma\alpha)`$ there. On an expanding group set $`T=\mathop{\mathrm{diag}}((\sigma\alpha)^{-1})`$, reverse the input and output exponents and divide the output coordinates by $(\sigma\alpha)^{n-1}$. In the scaled letter coordinates this changes the input to $`T^i B_G`$ in reversed order since $m+w=n$.

Take widths in the lifted identity in each mask, testing only the chosen group. The independent choices make the left side the sum of the individual maxima. Sum the inequalities over the disjoint masks to get

~~~math
        2rL\sum_{i\lt m} h_{B_G}((T^*)^i g_G)
                     \le \sum_{j\lt n}|\langle g_G,T^j\mathbf1\rangle|,
                                                                         \tag{9}
~~~

where unused output sites were added to the right. The right side has expectation $`O(\sqrt{b_G}\min(n,1/\tau))`$, interpreting $1/0$ as infinity. On the left the covariance of $`(T^*)^i g_G`$ dominates $e^{-4\tau i}\mathrm{Id}$. Adding independent centered Gaussian noise increases expected support by convexity, so each expected summand is at least $`e^{-2\tau i}\mathbb E h_{B_G}(g_G)`$. Summing gives (8) since $m\ge n/2$.

Now scale each group further by $`\sqrt{b_G/d}`$. Let $Y$ consist of the resulting points including zero, one for each letter plus zero, and $B'$ be their symmetric convex hull. Summing (8) gives

~~~math
                 \mathbb E h_{B'}(g)\ll\frac{\sqrt d}{rL}              \tag{10}
~~~

for a standard Gaussian in dimension $d$. The product of coordinate moduli of every difference of distinct points of $Y$ is at least $J\exp(-wH-d\mathcal H/2)$. Indeed the original difference generates a principal ideal inside $\mathfrak a$, and the product of the last scaling factors is $`\prod_G (b_G/d)^{b_G/2}`$. Thus the Euclidean separation is at least

~~~math
              \epsilon=\sqrt d\,J^{1/d}\exp(-wH/d-\mathcal H/2)
                            =\frac{\sqrt d}{rLQ}.                     \tag{11}
~~~

The estimate $e^{\mathcal H}\ll\ln(2d)$ follows from the [paired Vandermonde bound and the group entropy computation](volume-of-a-common-multiplier-alphabet.md#the-number-of-effective-groups). That argument uses only $H\le1$, since it also treats a polynomial distinct from its reciprocal.

## Packing at two scales

For completeness, the expected supremum of the Gaussian process $\langle g,y\rangle$, $y\in Y$, is at least $c\epsilon\sqrt{\ln M}$. Compare with $M$ independent centered Gaussians of variance $\epsilon^2/2$. Their pairwise difference variances are at most those of the process by (11). The comparison follows by interpolating the two independent vectors $X,Z$ of Gaussian readings as $\sqrt t X+\sqrt{1-t}Z$ and taking the expectation of $`s^{-1}\ln\sum_i e^{s u_i}`$. Gaussian integration by parts gives derivative

~~~math
            \frac{s}{4}\sum_{i,j}\mathbb E[p_i p_j]
                  \left(\mathbb E(X_i-X_j)^2-\mathbb E(Z_i-Z_j)^2\right),
        \qquad p_i=\frac{e^{s u_i}}{\sum_j e^{s u_j}} .
~~~

Take $X$ to be the process and let $s\to\infty$. The independent maximum has the indicated lower bound, for example by the elementary normal tail estimate at $\tfrac12\sqrt{\ln M}$ standard deviations, bounding the expected negative part by that of one variable and using the two-variable bound for bounded $M\ge2$. Together with (10) this gives $\ln M\ll Q^2$.

For the other estimate pack disjoint open balls of radius $\epsilon/2$ around $Y$. Their union lies in $`B'+(\epsilon/2)\mathbb B_d`$ where $`\mathbb B_d`$ is the Euclidean unit ball. By averaging rotations and applying Brunn–Minkowski, a convex body has volume at most that of the ball with radius its spherical mean support. The spherical mean support of $B'$ is $`\mathbb E h_{B'}(g)/\mathbb E\|g\|\ll1/(rL)`$ by (10). Thus

~~~math
                 M^{1/d}\le1+\frac{C}{rL\epsilon}
                           =1+\frac{C Q}{\sqrt d}.
~~~

This proves (2). When $\ln M\le d$ use the first bound of (2), absorbing $\ln M$ into $O(d)$ on the right of (3). When $\ln M>d$ use the second bound and $M^{1/d}-1\ge(1-e^{-1})M^{1/d}$. This proves (3) and (4).

## The cost in omitted positions

First take a single lifted letter $`q_c`$. At each embedding let $`R=|\sigma\alpha|`$. Restrict the choices at each input position to $`\pm Lq_c`$. Sum widths over the masks and average over directions of projection in the complex plane. The common factor $2/\pi$ in the mean absolute projections cancels, giving

~~~math
           2rL|\sigma q_c|\sum_{i\lt m} R^i\le \sum_{i\lt n}R^i .
~~~

The ratio of geometric sums is at most $(n/m)\max(1,R)^w$ by comparing decreasing averages, reversing the two lists when $R>1$. Multiplying over the embeddings and using $`|\mathop{\mathrm{Norm}}(q_c)|\ge J`$ gives

~~~math
                wH\ge\ln J+d\ln(2rL m/n)\ge d\ln3                    \tag{12}
~~~

for $m\ge3n/4$.

We also have $nH\le S+20 k$ by the [all-length estimate for digits zero through twenty](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md) and Plünnecke's inequality, since $21>2\pi e^H$. In the other direction $S\le nH+d\ln(2n+1)$ by packing. Indeed divide each embedding by $\max(1,R)^n$. Distinct binary sums in the resulting maximum modulus ball of radius $n$ have separation at least $e^{-nH/d}$ by the nonzero integer norm. Use disjoint balls of half that radius of separation.

Now suppose $1\le w\le n/\ln^4 n$. The [all-prime estimate](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) give $s\gg(\ln n)^{-3}$. Since $k\le w\ln3$, we obtain

~~~math
         wH\le ws+20wk/n=(1+o(1))ws,\qquad
         ws\le wH+d(w/n)\ln(2n+1)\le (1+o(1))wH
~~~

uniformly, using (12) in the last step. Thus if $`\ln M\ge c\,ws`$ then $`\ln M\gg_c d`$. In particular (4) gives

~~~math
         wH\ge\ln M+\ln J+d\ln(rL)+\tfrac12 d\ln d
                                  -O_c(d\ln\ln(3d)).
~~~

Together with (12) this gives $`d\ln(2d)\ll_c wH`$, which also gives $`d\ll_c ws/\ln(2+ws)`$ by monotonicity and $wH\sim ws$. This proves (5). The gain uses a large simultaneous alphabet. For only one nonzero letter the estimate leaves the uniform growth question unresolved.
