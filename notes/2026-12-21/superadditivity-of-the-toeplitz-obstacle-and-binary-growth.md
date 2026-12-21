# Superadditivity of the Toeplitz obstacle and binary growth

## Radial and angular contributions

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$ and log Mahler measure $H$. Write its roots as $`\alpha_i=|\alpha_i|e^{2\pi\mathrm i\theta_i}`$ and put $`u_i=|\ln|\alpha_i||`$. Let $`S_j(N)`$ be the natural log of the number of distinct binary remainders of length $N$ modulo $P^j$, with the powers starting at zero. Set

~~~math
     J=j^2 d,\qquad B_j=j(j+1)/2,\qquad
     R(m,N)=\sum_{i=1}^d
        \ln\frac{\min(N,1/u_i)}{\min(m,1/u_i)}
                       \qquad (1/0=+\infty).
~~~

For a sufficiently small absolute $`c_0>0`$ define $`p_P(b)`$ as the number of unordered pairs of distinct indices satisfying

~~~math
              \max(u_i,u_k,\|\theta_i-\theta_k\|_{\mathbb R/\mathbb Z})
                         \le c_0/b .
~~~

Let $`p_P^*(b)`$ be the maximum number of disjoint such pairs. Put

~~~math
       A_P(m,N)=\sum_{8m\lt b\le N/4}\frac{p_P(b)}b,
       \qquad A_P^*(m,N)=\sum_{8m\lt b\le N/4}\frac{p_P^*(b)}b .
~~~

All sums over caps $b$ are over integers. Empty sums are zero.

**Theorem.** For $N\ge m\ge jd$ with $`S_j(m)\le m/10000`$, we have

~~~math
 \boxed{\displaystyle S_j(N)-S_j(m)\ge
        (N-m)jH+B_j R(m,N)+c j^2 A_P(m,N)-O(J).}                     \tag{1}
~~~

If $jH$ is sufficiently small and $N\ge m\ge J$, without any smallness assumption on the earlier count,

~~~math
 \boxed{\displaystyle S_j(N)-S_j(m)\ge
        (N-m)jH+B_j R(m,N)+c j^2 A_P^*(m,N)-O(J).}                   \tag{2}
~~~

All constants are absolute. In particular if $\nu$ roots are neutral, the increase beyond $(N-m)jH$ is at least $`B_j\nu\ln(N/m)-O(J)`$ throughout the latter range. The [earlier triangular estimate](the-triangular-exponent-for-repeated-binary-readings.md) has an error $O(J\ln(2jd))$ and also gives an upper bound. Here the lower bound retains the readings at the earlier width and gains from actual pairs of close directions at all the displayed scales. For $j=1$ these are ordinary subset sums.

The determinant result behind the proof applies to arbitrary monic complex polynomials, including products with repeated factors. It compares increments with the **same total number of positions** across the factors.

## Comparing the obstacles at a common cap

For monic $F$ of degree $D$ write $`H_F=\ln M(F)`$ and, for $b\ge D$, let $`E_F(b)`$ be the log volume of the first $b-D$ coefficient shifts of $F$ minus $`(b-D)H_F`$. Thus $b$ counts all positions. For any factorization $`F=\prod_i F_i`$ into nonconstant monic factors and $N\ge m\ge D$,

~~~math
      \boxed{\displaystyle E_F(N)-E_F(m)\ge
          \sum_i\big(E_{F_i}(N)-E_{F_i}(m)\big)-O(D).}                \tag{3}
~~~

No coprimality is needed. Use the [circle potential and determinant estimates (3)–(5)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential). Fold each root into the closed disk by reflection in the circle and multiply all the resulting points by the same $`s<1`$. Use the sum $\mu$ of their Poisson densities, of mass $D$. At real cap $`b>D`$ there are $h\in H^1$ and a density $\nu$ such that

~~~math
      2|D_\theta| h=\mu-\nu,\quad
      h\ge0,\quad 0\le\nu\le b,\quad \int\nu=D,\quad
      \nu=b\ \text{a.e. on }\{h>0\}.                                 \tag{4}
~~~

Here the multiplier of $`|D_\theta|`$ is $`|k|`$ at frequency $k$. The [density minimization giving (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-circle-potential-and-a-density-of-prescribed-mass) works at every positive real mass $b-D$. Only the comparison with a finite determinant needs integral mass. With $`V(\theta)=-\ln|1-e^{2\pi\mathrm i\theta}|`$, write $`\mathcal B(f,g)=\int(V*f)g`$ and

~~~math
 L_\mu(b)=\sup_{0\le v\le b,\ \int v=D}
          \big(\mathcal B(\mu,v)-\tfrac12\mathcal B(v,v)\big).
~~~

The quadratic form $\mathcal B$ is positive semidefinite by the Fourier coefficients of $V$. The maximizer is $\nu$, since $`V*(\mu-\nu)=h-\bar h`$, where $\bar h=\int h$, and $(v-\nu)h\le0$ for any competitor. For an integer cap the [finite variational comparison (4) and (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
       E_{F,s}(b)\le L_\mu(b)\le E_{F,s}(b)+D/2,
       \qquad
       L_\mu(b')-L_\mu(b)\le (b'-b)\bar h_b \quad(b'>D).               \tag{5}
~~~

The last inequality in either direction also follows by expanding at $\nu$ and using $v-\nu\le b'-b$ where $`h>0`$. The subscript $s$ denotes the smoothed symbol. Its excess tends to $`E_F(b)`$ as $s\uparrow1$ by uniform convergence of the squared moduli.

Use $`h_i,\nu_i,\mu_i`$ for the factors at the **same** $b$. Then

~~~math
                              h\ge\sum_i h_i .                       \tag{6}
~~~

Indeed on the set where $`g=\sum_i h_i-h>0`$, at least one $`\nu_i=b`$, so $`2|D_\theta|g=\nu-\sum_i\nu_i\le0`$ there. Pair with $`g_+`$. By the positive Poisson kernel and symmetrization,

~~~math
      \langle g_+,|D_\theta|g\rangle
              \ge \langle g_+,|D_\theta|g_+\rangle\ge0 .
~~~

This follows by using the Poisson difference quotients and $`(a_+-b_+)(a-b)\ge(a_+-b_+)^2`$. Consequently $`g_+`$ is constant. A positive constant would give $`\sum_i\nu_i\ge b`$ almost everywhere, contradicting its mass $`D<b`$. The same argument in both directions proves uniqueness of $h$ in (4).

Suppose first $`m>D`$. Summing (5) and (6) gives the more precise comparison

~~~math
 \begin{aligned}
 L_\mu(N)-L_\mu(m)
 &\ge \sum_{m\lt b\le N}\bar h_b
 \\ &\ge\sum_i\big(L_{\mu_i}(N+1)-L_{\mu_i}(m+1)\big)
          +\sum_{m\lt b\le N}\int\!\left(h_b-\sum_i h_{i,b}\right).
 \end{aligned}                                                       \tag{7}
~~~

Use (5) at the endpoints and let $s\uparrow1$. Shifting an excess by one position costs at most $`(\deg F_i)\ln 2`$, since shift increments are nonincreasing, are at least the log Mahler measure by Jensen, and the initial coefficient norm is at most $`2^{\deg F_i}M(F_i)`$. For $m=D$ start at $D+1$ and use the same bound or take the trivial case $N=m$. This proves (3). We next retain the nonnegative last sum in (7).

## Gains from close directions

Consider a list of individual roots at cap $t$ with $t\ge 8d$ and $d$ roots in total, allowing $t$ real. For any sublist write $`h_I`$ for its obstacle and $`h_i`$ for singleton obstacles. In the following argument $s$ can be arbitrarily close to one, depending on the largest cap under consideration.

For a singleton, $`\int h_i\ll 1/t`$. Indeed the components of $`\{h_i>0\}`$ have total length at most $1/t$ by (4). A component of length $l$ contributes $O(t l^2)$ by the [endpoint estimate (6)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#controlling-the-intervals-where-the-density-vanishes), whose proof uses only (4).

Let $I$ be a cluster of $r\ge2$ roots, with log radii $`u_i\le c_1/t`$ and angles within $`c_1/t`$ of one point. For a sufficiently small absolute $`c_1`$ we claim

~~~math
               \int\!\left(h_I-\sum_{i\in I}h_i\right)
                            \gg r^2/t .                               \tag{8}
~~~

First consider two of the roots. For a singleton, $`V*\nu_i\le\ln t+C`$ since $`\nu_i`$ has mass one and density at most $t$. Indeed the integral of $`(V-\ln t)_+`$ is $O(1/t)$. But $`V*\mu_i`$ is the negative log distance from the smoothed folded point to the unit circle argument. On an arc of length $`c_1/t`$ about the cluster center it is greater than $\ln t+C$ for small enough $`c_1`$ and $`1-s\le c_1/t`$. Thus $`h_i=V*(\mu_i-\nu_i)+\bar h_i>0`$ on this common arc. For the pair, $`g=h_{\{i,k\}}-h_i-h_k\ge0`$ and $`2|D_\theta|g\ge t`$ on the arc by (4). Test with a nonnegative smooth bump supported there and equal to one on its middle half. Its image under $`|D_\theta|`$ has sup norm $`O(t/c_1)`$ by scaling the Fourier coefficients, as in the [factor comparison (8)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width). This gives $\int g\gg1/t$, enough for every bounded $r$ by (6).

For large $r$ use instead a smooth bump $0\le\phi\le1$ supported on the arc of length $r/(4t)$ with the same center, equal to one on its middle half. Each Poisson kernel puts at least $3/4$ of its mass there, since its radial distance to the boundary is at most $`2c_1/t`$ and its mass at angular distance above $a$ is $`O((1-s e^{-u_i})/a)`$ by the kernel formula. Thus

~~~math
    2\int h_I |D_\theta|\phi
          =\int\phi(\mu_I-\nu_I)\ge r/2.
~~~

The sup norm of $`|D_\theta|\phi`$ is $O(t/r)$, so $`\int h_I\gg r^2/t`$. Subtracting the singleton bound costs $O(r/t)$. This proves (8) with absolute constants.

Partition the circle into $`\lceil t/c_1\rceil`$ equal arcs and keep the roots of log radius at most $`c_1/t`$. By averaging the origin of the partition, at least half the pairs at angular distance at most $`c_1/(4t)`$ and satisfying this radial cutoff can be placed within common arcs. Apply (6) to the groups, leaving all other roots single, then (8) within groups. Thus the integral of the defect over the singletons is at least a constant times the number of such pairs divided by $t$.

For the roots of $P$, each repeated $j$ times, use cap $b$ and group the $j$ copies into one factor per root. Equation (4) and uniqueness show that multiplying the source and cap by $j$ multiplies the obstacle by $j$. The preceding bound at $t=b/j$ therefore gives for $b\ge8jd$

~~~math
        \int\!\left(h_b-\sum_i h_{i,b}^{(j)}\right)
                           \gg \frac{j^2}b\, p_P(b),                  \tag{9}
~~~

where $`h_{i,b}^{(j)}`$ is the obstacle of the $j$ copies. Here and below $`c_0`$ is taken at most $`c_1/4`$. In fact (9) counts the larger list with cutoff $`c_0j/b`$. The smaller cutoff is useful when projecting to a factor.

## The contribution of a repeated root

Write $`V_F(w)`$ for the matrix of the first $w$ power remainders modulo $F$ and $`G_F(w)=\tfrac12\ln\det(V_F(w)V_F(w)^*)`$. The [complementary minors identity](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) gives

~~~math
              G_F(w)=(w-\deg F)H_F+E_F(w).
~~~

It applies to complex coefficients as well, using the complex conjugates of the shift rows for the Hermitian orthogonal complement.

For $F=(T-\alpha)^j$ and $w\ge j$, if $`w|\ln|\alpha||\le1`$, then

~~~math
                    E_F(w)=\tfrac12 j^2\ln(w/j)+O(j^2).              \tag{10}
~~~

Indeed the rows in Taylor coordinates have entries $\binom{a}{r}\alpha^{a-r}$ for $`0\le r<j`$, $`0\le a<w`$, with determinant-one basis change. In any maximal minor the powers of $\alpha$ give a factor of log modulus $O(j)$. The measure term has the same bound. The remaining absolute minor for positions $`a_1<\cdots<a_j`$ equals

~~~math
                    \prod_{h\lt k}\frac{a_k-a_h}{k-h}.
~~~

Its log is at most $\binom j2\ln(w/j)+O(j^2)$ since $`\sum_{l=1}^{j-1}(j-l)\ln(j/l)=O(j^2)`$. There are at most $(\mathrm e w/j)^j$ minors. For $w\ge4j$ split the positions into $j$ consecutive blocks of length $\lfloor w/j\rfloor$ and choose one position in the first half of each block. There are at least $(c w/j)^j$ choices and each difference is at least $c(w/j)(k-h)$ for an absolute $`c>0`$. Cauchy–Binet proves (10), with the lower bound for $`w<4j`$ following from nonnegativity.

It follows for every $N\ge m\ge j$ that

~~~math
      E_F(N)-E_F(m)\ge
             \frac{j^2}2\ln\frac{\min(N,1/u)}{\min(m,1/u)}-O(j^2),
              \qquad u=|\ln|\alpha||.                               \tag{11}
~~~

If $`m u>1`$ use monotonicity. Otherwise apply (10) at $m$ and $\lfloor\min(N,1/u)\rfloor$.

Now use (7)–(9) and (11), taking the product over all roots of $P$, each repeated $j$ times. The argument gives for $N\ge m\ge jd$

~~~math
 \boxed{\displaystyle E_{P^j}(N)-E_{P^j}(m)
      \ge \frac{j^2}2 R(m,N)
          +c j^2\sum_{8m\lt b\le N}\frac{p_P(b)}b-O(J).}                 \tag{12}
~~~

The lower cutoff leaves room for starting at $m+1$ if $m=jd$. The same estimate holds for any sublist of the roots, with only its own radial terms and pairs, using the same $m,N$. The argument also permits repeated entries in the original list.

## From the Gram increment to the volume increment

For monic real $F$ write $`Z_F(w)=\mathop{\mathrm{vol}}(V_F(w)[0,1]^w)`$. We show

~~~math
       \ln\frac{Z_{P^j}(N)}{Z_{P^j}(m)}
       \ge (N-m)jH+B_j R(m,N)+c j^2 A_P(m,N)-O(J).                    \tag{13}
~~~

If $`N<8m`$, the angular sum is empty and $`B_jR(m,N)=O(J)`$. The [invariant quotient inequality (3)](two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#increasing-the-volume-in-each-invariant-quotient) with two half-weight blocks starting at $0,N-m$ gives the result.

Take $N\ge8m$. Let $Q$ be the factor of $P^j$ consisting of all copies of roots with $`u_i\le1/m`$, of degree $D$. Its complementary factor is $B$. Both are real and the two are coprime. All pairs contributing to $`A_P(m,N)`$ and all nonzero radial terms belong to $Q$. Write $L=N-2m$.

When $`D>0`$ the needed estimate on this projection is

~~~math
               \ln\frac{Z_Q(L)}{Z_Q(m)}
                  \ge (L-m-1)H_Q+B_j R(m,N)+c j^2 A_P(m,N)-O(J).      \tag{14}
~~~

Let $`M_Q(L)`$ be the largest absolute maximal minor of $`V_Q(L)`$. With $r=\lfloor L/2\rfloor$ we use

~~~math
 \ln M_Q(L)\le G_Q(L+r)-(r-1)H_Q
             -\tfrac12\sum_{\beta\text{ in } Q}
                   \ln(\min(L,1/u_\beta)/D)+O(D),
                  \qquad u_\beta=|\ln|\beta|| .
~~~

This is the [translated minor estimate (6)](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) before replacing the log by a positive log. For clarity, take a maximizing square submatrix $U$ and the operator $A$ of multiplication by $T$ modulo $Q$. In $[U,AU,\ldots,A^{r-1}U]$ each exponent occurs at most $D$ times. Multiply on the left by $U^{-1}$ and triangularize $U^{-1}AU$ unitarily, changing basis also on the right of each block. In Cauchy–Binet select column $i$ from a freely chosen block for each $i$. The sum of squared determinants of these selections gives

~~~math
           D^D e^{2G_Q(L+r)}
                 \ge M_Q(L)^2\prod_{\beta\text{ in }Q}
                          \left(\sum_{a=0}^{r-1}|\beta|^{2a}\right).
~~~

Geometric summation gives the claimed estimate, with no diagonalizability requirement.

Since $`Z_Q(L)M_Q(L)\ge e^{2G_Q(L)}`$, we obtain

~~~math
 \ln Z_Q(L)\ge (L-D-1)H_Q+E_Q(\lfloor L/2\rfloor)
           +\tfrac12\sum_{\beta\text{ in }Q}
                    \ln(\min(L,1/u_\beta)/D)-O(D).
~~~

Here $`2E_Q(L)-E_Q(L+r)\ge E_Q(\lfloor L/2\rfloor)`$ by concavity of the shift volumes in log form. At the earlier width Cauchy–Schwarz on the maximal minors gives

~~~math
             \ln Z_Q(m)\le(m-D)H_Q+E_Q(m)
                         +\tfrac D2\ln(m/D)+O(D).
~~~

In the sum of log ratios after subtraction, each root of $Q$ has $`\min(m,1/u_\beta)=m`$. Replacing $L$ by $N$ there costs $O(D)$. Apply (12) on $Q$ at $\lfloor L/2\rfloor\ge N/4$, noting that the radial change to $N$ costs $O(J)$ after the factor $j^2$. The two half-coefficients $j/2$ and $j^2/2$ prove (14).

Finally work in the direct sum of the $B$ and $Q$ remainder spaces, using centered zonotopes, which only translate the original bodies. Passing to these coordinates multiplies both volumes by the same constant. Let $K$ be the section of the length-$`m`$ body over zero in the $Q$ projection. The short volume in these coordinates is at most $`|K| Z_Q(m)`$ since the central section has largest volume by symmetry and Brunn–Minkowski.

Use the first and last $m$ positions of the longer word to supply the sum of $K$ and its translate in time by $N-m$ inside the $B$ space. By the invariant quotient inequality cited above this has volume at least $`e^{(N-m)H_B}|K|`$. The middle $L$ positions project onto a body of volume $`|Q(0)|^m Z_Q(L)`$ in the $Q$ space. Above each point of that projection the long body contains a translate of the sum just constructed. Thus

~~~math
          \frac{Z_{P^j}(N)}{Z_{P^j}(m)}
              \ge e^{(N-m)H_B}|Q(0)|^m\,\frac{Z_Q(L)}{Z_Q(m)} .
~~~

Replacing $`(L-m-1)H_Q`$ in (14) by $`(N-m)H_Q`$ and dropping $`m\ln|Q(0)|`$ together cost $O(D)$ since every $`u_\beta\le1/m`$ there. This proves (13), with volume one in an empty factor.

## Returning to ordinary binary words

By the [two-endpoint volume transfer (1)](two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#transfer-of-the-volume-ratio) applied to $P^j$, equation (13) proves (1).

For (2) put $\tau=1/10000$ and assume $jH\le\tau/8$. We use

~~~math
                  S_j(v)-vjH\ge S_j(l)-ljH-O(jd)\qquad(v\ge l).
                                                                    \tag{15}
~~~

Indeed the [preservation argument (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) applies on the contracting generalized eigenspaces of multiplication by $T$ modulo $P^j$. The vector of the constant polynomial one is cyclic there by projection, and the absolute determinant is $e^{-jH}$. Equality of integer readings in this projection implies vanishing to order $j$ at a contracting conjugate and hence divisibility by $P^j$, so this projection detects all the readings. The [self-affine inclusion](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#from-a-finite-matrix-to-an-infinite-expansion) allows arbitrary Jordan blocks. Integrating the appended readings as in the preservation argument gives (15).

Take the first $l\in[m,N]$ with $`S_j(l)\le\tau l`$, or put $l=N$ if there is none. Apply (1) from $l$ to $N$, retaining disjoint pairs only. For $l=N$ the comparison holds trivially. Starting there instead of at $m$ loses at most $O(J(1+\ln(l/m)))$ in the radial and angular terms together, since $`p_P^*(b)\le d/2`$. If $l/m$ is bounded by a large absolute constant, (15) absorbs the loss. Otherwise $`S_j(l)\ge S_j(l-1)>\tau(l-1)`$. Since $J\le m$ and $`S_j(m)\le m\ln2`$, we have

~~~math
       S_j(l)-ljH\ge S_j(m)-mjH+C J(1+\ln(l/m))
~~~

for any prescribed absolute $C$ once $l/m$ exceeds a sufficiently large absolute constant. This proves (2).

## A gain at ordinary strides

For $q\ge2$ put $`F(T)=\prod_i(T-\alpha_i^q)`$, retaining multiplicities. For $`b>qm`$ call an ordered pair $(i,k)$ admissible if both log radii in absolute value are at most $`c_0/b`$ and

~~~math
      \|\theta_i-\theta_k-a/q\|_{\mathbb R/\mathbb Z}\le c_0/b
                      \quad\text{for some }1\le a\lt q .
~~~

Let $`L_q(b)`$ be the largest size of a list of such pairs with the angles $`q\theta_i`$ of their first entries pairwise separated by at least $q/b$ on the circle. For $N\ge m\ge d$,

~~~math
 \boxed{\displaystyle
       E_F(N)-E_F(m)\ge E_P(qN)-E_P(qm)
                 +c\sum_{8qm\lt b\le qN}\frac{L_q(b)}b-O(d).}           \tag{16}
~~~

Indeed $F(T^q)$ is a product of $q$ monic rotations of $P$. Using residue classes of the coefficient shifts modulo $q$ gives $`E_{F(T^q)}(qN)=q E_F(N)`$, and the same at $m$. Every rotation has the same excess as $P$. Thus (3) gives (16) without the sum.

For the sum use (7) with the rotations as factors. At each admissible pair there are roots of two distinct rotations within $`c_0/b`$ of the first direction, and likewise around each of its $q$ translates by multiples of $1/q$. For small enough $`c_0`$, the singleton argument in (8) gives a common arc of length $`c_0/b`$ at each such center where both singleton obstacles are positive. By (6) the two corresponding rotation obstacles are positive as well. These $`q L_q(b)`$ arcs are mutually disjoint by separation and $`b>8qm`$. The function $`g=h_b-\sum h_{i,b}`$, with the sum now over rotations, is nonnegative everywhere and satisfies $`2|D_\theta|g\ge b`$ on each arc. Test with the sum of the arc bumps of (8). The image under $`|D_\theta|`$ of this sum is bounded **above** by $O(b)$ independently of the number of arcs, because the image of each bump is nonpositive outside its support by Poisson positivity. We obtain $`\int g\gg q L_q(b)/b`$. Insert in (7) and divide by $q$.

In particular when $\alpha^q$ has degree $d$, let $`I_q=[\mathbb Z[\alpha]:\mathbb Z[\alpha^q]]`$. Then

~~~math
 \boxed{\displaystyle
   \ln I_q+c\sum_{b>8qm}\frac{L_q(b)}b
             \le E_P(qm)-E_F(m)+(q-1)dH+O(d).}                      \tag{17}
~~~

In fact the columns with indices divisible by $q$ in $`V_P(qN)`$ are the columns of $`V_F(N)`$ in a changed basis of absolute determinant $`I_q`$. Retaining just their maximal minors in Cauchy–Binet gives $`G_P(qN)\ge G_F(N)+\ln I_q`$. Subtract the linear terms using $`H_F=qH`$, apply (16), and then take the supremum over $N$.

To see the contribution to ordinary readings, still in the degree-preserving case, write $`s_l(y)`$ for the log number of ordinary binary sums on the first $l$ powers of $y$. If $`s_m(\alpha^q)\le m/10000`$, then

~~~math
 \begin{aligned}
 s_N(\alpha^q)-s_m(\alpha^q)
     \ge{}& (N-m)qH+E_P(qN)-E_P(qm)
       \\ &+c\sum_{8qm\lt b\le qN}\frac{L_q(b)}b
                         -\tfrac d2\ln(m/d)-O(d).
 \end{aligned} \tag{18}
~~~

Use the two-endpoint volume transfer on $F$, with $`\ln Z_F(N)\ge G_F(N)`$ by the minor formula and $`\ln Z_F(m)\le G_F(m)+\tfrac12\ln\binom md`$ by Cauchy–Schwarz. Equation (16) proves the assertion. This detects close directions in different rotations on the actual stride. It does not establish the [ordinary product inequality](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#the-remaining-inequality), which requires control on the excess already present at the earlier width.
