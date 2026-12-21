# The cost of every powered order in the ordinary product test

Use the [exact radius test](the-exact-radius-test-for-a-product-of-ordinary-counts.md). For a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$ of degree $d$ write $`Y_v(\alpha)`$ for the number of distinct binary sums on its first $v$ powers, starting at one. Take $`K\in J\subseteq\{2,\ldots,K\}`$, $n=(K+1)m$ and

~~~math
 R_m=\min_{j\in J}\frac{Y_m(\alpha)Y_m(\alpha^j)}{Y_{(j+1)m}(\alpha)},
 \qquad s=\frac{\ln R_m}{m},\qquad \delta=\ln2-s.
~~~

The exponent $\sigma$ in that test is the supremum of $`s_+`$ over $m,\alpha$ at fixed $K,J$. Trivially $s\le\ln2$. Write $H=\ln M(P)$.

**Theorem.** Suppose $s>0$. For all sufficiently large $K$, with absolute implied constants,

~~~math
     KmH+d\ln K\le
         \left(1+O\left(\frac{\ln\ln K}{\ln K}\right)\right)\delta m . \tag{1}
~~~

For each $j\in J$ put $`e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]`$. One always has $`s\le(\ln2)/e_j`$. When $`e_j=1`$ put
$`I_j=\ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^j]]`$.

For every fixed $\gamma>0$, if $s\ge(2/3)\ln2+\gamma$ and $K$ is sufficiently large depending on $\gamma$, then **simultaneously** for every $j\in J$,

~~~math
 \boxed{\displaystyle
    I_j+\tfrac d2\ln j
     \le b_j\delta m+
       O\left(\frac{\ln\ln K}{\ln K}\right)(\delta+\epsilon_K)m ,
       \qquad b_K=1,\quad b_j=2\ (j\lt K),}                            \tag{2}
~~~

where $`\epsilon_K=\exp(-c(\ln K)^2)`$ with an absolute $c>0$. In particular these indices are the full indices even when their largest invariant factors grow without bound. The [earlier estimate (1)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#the-index-of-a-powered-order-in-ordinary-binary-sums) uses truncated indices and requires a small rate at the powered input. At $j=K$ alone the hypothesis in (2) can be weakened to $s\ge(\ln2)/2+\gamma$.

We prove a more general estimate for **all** $s>0$ below. The restrictions for the high values come from the cost of a second copy of the same powered sum. The bounds permit large positive $s$ if the heights and index costs are sufficiently small. They do not prove $\sigma=0$.

## The direct degree and measure bounds

Write $`S(v)=\ln Y_v(\alpha)`$ and $`S_j=\ln Y_m(\alpha^j)`$, including $`S_1=S(m)`$. By inclusion and the definition of the minimum,

~~~math
 \begin{aligned}
 m\ln2-\delta m&\le S_1,S_j\le m\ln2,\qquad
                   S(n)\le m\ln2+\delta m,
 \\ S(n)-S_1&\le\delta m,\qquad S(n)-S_j\le b_j\delta m .
 \end{aligned}                                                       \tag{3}
~~~

For the bound involving $`e_j`$, the first $`e_j`$ classes of positions modulo $j$ in the $jm$-word have independent readings over $\mathbb Q(\alpha^j)$. Thus $`S((j+1)m)\ge e_j S_j`$, so $`ms\le S_1-(e_j-1)S_j\le m\ln2-(e_j-1)ms`$.

We have $m\ge d$ for all sufficiently large $K$. Indeed $`S(n)<2m\ln2`$ first forces $`d<2m`$. The [uniform fourth root estimate (1)](an-explicit-fourth-root-constant-at-every-degree.md) then gives $m/d\gg K^{1/3}\ln K$. Also $H\le 2\ln2/(K+1)$ by the [small support argument following (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). In particular the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) implies $d>K$, so $m\ge K$ as well.

For any $1\le l\le K+1$ use $l$ consecutive blocks of $m$ sites. Reserve the last $d$ sites of each as a cube on a basis of $\mathbb Z[\alpha]$, since multiplication by $\alpha$ is unimodular. The other sites of each block give at least $`Y_m(\alpha)2^{-d}`$ values. Merging two sets $A,B$ using one fresh basis cube $C$ gives

~~~math
             |A+B+C|^{1/d}\ge |A|^{1/d}+|B|^{1/d}.
~~~

This follows by adding the corresponding half-open basis cell to each set and applying Brunn–Minkowski, as in [the coset inequality (4)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#adding-a-row-while-counting-occupied-cosets). After $l-1$ mergers $`S(lm)\ge S_1+d\ln l-d\ln2`$. Use [preservation of an earlier support (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) to get

~~~math
         \delta m\ge S(n)-S_1
           \ge (K+1-l)mH+d\ln l-O(d).
~~~

Taking $l=1,K+1$ separately shows $d\ll\delta m/\ln K$ and $KmH\ll\delta m$. Now take $l=\max(1,\lfloor K/(1+KmH/d)\rfloor)$. Then $(l-1)mH\le d$ and $\ln l\ge\ln K-\ln(1+KmH/d)-\ln2$. This proves (1), using $\ln(1+x)\le\ln\ln K+x/\ln K$ for $x\ge0$ and $K$ large.

## The determinant of the successive residue classes

For a monic integer polynomial $G$ of degree $D$ with unit constant term let $`V_v(G)`$ be the log volume of its $v-D$ fitting coefficient shifts in width $v\ge D$. Equivalently, by [complementary minors (4)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality), it is half the log determinant of the Gram matrix of the rows of the matrix of remainders of $1,T,\ldots,T^{v-1}$ in the monomial basis modulo $G$. Put $`V_v(1)=0`$.

For a positive integer $j\le K$ let $`G_i`$, $1\le i\le j$, be the powered layers. At each $y\ne0$, the multiplicity in $`G_i`$ is the $`i`$th largest among those in $G$ of the $j$ roots of $x^j=y$, including zeros. Put $`d_i=\deg G_i`$, so $`\sum_i d_i=D`$. The following determinant is taken in the integral power basis of $\mathcal O=\mathbb Z[T]/(G)$.

~~~math
 L_j(G)=\left|\det
    [\,T^{i-1+jr}\bmod G:\ 1\le i\le j,\quad 0\le r\lt d_i\,]\right| .
~~~

By the [interleaving proof (6)–(7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), the indicated columns form a rational basis and $`L_j(G)`$ is a positive integer. In detail, adding residue classes in order, the first $`d_i`$ powers of class $i-1$ are independent modulo all preceding classes. Since these counts sum to $D$, the resulting quotient has dimension exactly $`d_i`$. The polynomial relations in $T^j$ on the new class modulo the preceding ones are precisely the multiples of $`G_i`$.

If $m\ge D$ and $n\ge jm+j-1$ then

~~~math
 \boxed{\displaystyle
    V_n(G)\ge \ln L_j(G)+\sum_{i=1}^j V_m(G_i)
                    +\frac{d_1}{2}\ln\frac{jd_1}{D}.}                \tag{4}
~~~

To prove this, write $`v_t`$ for the power columns in $\mathcal O$, $`C=\sum_{0\le t<n}v_t v_t^{\mathsf T}`$ and $`w_t=C^{-1/2}v_t`$. Then $`\sum w_t w_t^{\mathsf T}=I_D`$. For some $`0\le a<j`$ the matrix with columns $`w_{a+jr}`$, $`0\le r<m`$, has squared Frobenius norm at most $D/j$. Its rank is $`d_1`$ by invertibility of multiplication by $T$. Thus the product of its nonzero singular values is at most $`(D/(jd_1))^{d_1/2}`$ by the arithmetic-geometric mean inequality.

Use the $j$ consecutive starting positions $a,\ldots,a+j-1$ and $m$ columns at step $j$ from each. These are distinct and all lie before $n$. When adding each class project its columns orthogonally off the preceding ones. For every class after the first the projected matrix has norm at most one, by the identity for the normalized columns, so its product of nonzero singular values is at most one. Count the empty product as one.

For each class $i-1$ after the common shift by $a$, its projected matrix is the product of its first $`d_i`$ projected columns with the remainder matrix at $`G_i`$ of width $m$. Its nonzero singular values therefore have product equal to the volume of those first columns times $`\exp V_m(G_i)`$. Multiplying the volumes over the classes gives $`e^{-V_n(G)} L_j(G)`$ by orthogonalization and unimodularity of the common shift. This proves (4). In particular at $j=1$ the inequality merely retains the shorter volume.

## A common polynomial at the price of the deficit

Let $`\rho_K=(\ln\ln K)/\ln K`$. For every $s>0$ as above, there is **one** monic integer polynomial $G$ divisible by $P$, with unit constant coefficient and degree $D\le m$, satisfying

~~~math
 \begin{aligned}
     KmH_G+\tfrac12D\ln K
         &\le \delta m+O(\rho_K(\delta+\epsilon_K)m),
     \\ \ln L_j(G)+\tfrac{d_1}{2}\ln\frac{jd_1}D
                       +\sum_{i=2}^j V_m(G_i)
         &\le b_j\delta m+O(\rho_K(\delta+\epsilon_K)m)
                                                   \qquad(j\in J).
 \end{aligned}                                                       \tag{5}
~~~

Here $`H_G=\ln M(G)`$ and the layers and their degrees in the second line use the displayed $j$. The proof uses the short length and the large stride simultaneously. Keeping only an error $o(m)$ in (5) would lose precision as $s$ approaches $\ln2$.

First, by (3) the negative log ordinary collision probability $u$ at $n$ satisfies $`t=u/n\le S(n)/n<2\ln2/(K+1)`$. We claim there is $G$ as above with

~~~math
    D\ll m/\ln K,\qquad V_n(G)\le S(n)+O(D\ln\ln K)+O(m\epsilon_K^2).
                                                                         \tag{6}
~~~

Use the [projected-lattice proof of (11)](the-second-term-in-the-fourth-root-bound.md#keeping-the-collision-error-below-the-second-term) up to the estimate for $`V_n(G)`$, with $`L_0=\ln K`$. We spell out the parameters, since there is no hypothesis on $m/d$ here beyond the consequences of (3). The early fitting polynomial $Q$ has degree $d'\ll u/\ln(1/t)\ll m/\ln K$. Project relations off its fitting shifts, minimizing log determinant plus $`-\ln L_0`$ times deficiency. At the last pair of consecutive widths with unchanged projected rank the lift at the smaller width $v$ consists of all fitting shifts of $G$, with $P\mid G\mid Q$, $D\le d'$ and $n-v\le D+1$. As in the cited proof, $`V_v(G)\ll u`$ by comparison with the minimizer at $\ln\sqrt2$, and the [slice estimate (5)](the-quadratic-collision-exponent-to-within-one-integer.md#the-three-projected-lattices) and the two weakly stable Gaussian estimates give

~~~math
 u\ge V_v(G)-O(D\ln L_0+d'e^{-c' L_0^2}+n e^{-c'/\sqrt t}).
~~~

These steps need only small $t$ and $`\ln L_0\ll\ln(1/t)`$. Orthogonalization gives decreasing increments of the fitting volume, so $`V_n(G)-V_v(G)\ll Dt`$. Taking $c>0$ sufficiently small in $`\epsilon_K`$ gives (6).

We also need an estimate for **distinct** words. Suppose the remainder reading at a monic unit polynomial $F$ of degree $b\le m$ distinguishes a set of $e^A$ binary words of length $m$ and $A\ge m\ln2-\delta m$. Then

~~~math
        A\le V_m(F)+O(b)+\tfrac b2\ln(1+\delta m/b).                \tag{7}
~~~

Indeed, let $W$ be uniform on those words, $`W_0`$ uniform on all binary words, and let $\Pi$ be orthogonal projection off the fitting shifts of $F$. For $`0<a<2`$ and a standard Gaussian $g$ on the image of $\Pi$,

~~~math
 \begin{aligned}
 \mathbb E\exp(a\|\Pi(W_0-\tfrac12\mathbf1)\|^2)
 &=\mathbb E\exp\big(\sqrt{2a}\langle g,W_0-\tfrac12\mathbf1\rangle\big)
 \\ &\le\mathbb E\exp(a\|g\|^2/4)=(1-a/2)^{-b/2}.
 \end{aligned}
~~~

The inequality uses $\cosh y\le e^{y^2/2}$ on each independent bit. Conditioning on the chosen set costs at most $e^{\delta m}$. Jensen at $a=1$ now gives $`\mathrm{tr}\,\mathrm{Cov}(\Pi W)\le\delta m+O(b)`$. By monic division the projected first $b$ coordinate vectors form a basis of the projected integer lattice of covolume $`e^{-V_m(F)}`$. Add an independent uniform point of their half-open cell to $\Pi W$. The translates are disjoint and the added covariance has trace at most $b/12$, since the basis vectors have norm at most one. The differential entropy is $`A-V_m(F)`$, so comparison to a spherical Gaussian with the same covariance trace proves (7).

Choose one representative per distinct ordinary value and use (7) at $G$. They remain distinct since $P\mid G$. For $j\in J$ the minimal polynomial $`P_j`$ of $\alpha^j$ divides the first layer $`G_1`$, so we can also apply (7) to representatives of the $`S_j`$ count at $`G_1`$. Since $b\ln(1+\delta m/b)$ is increasing in $b$, (3) and (6) give

~~~math
 \begin{aligned}
 V_n(G)-V_m(G)&\le\delta m+E,
 \\ V_n(G)-V_m(G_1)&\le b_j\delta m+E,
 \\ E&\ll D\ln\ln K+D\ln(1+\delta m/D)+m\epsilon_K^2.
 \end{aligned}                                                       \tag{8}
~~~

For $1\le l\le K+1$, splitting $lm$ columns into $l$ blocks and using the Minkowski determinant inequality gives $`V_{lm}(G)-V_m(G)\ge (D/2)\ln l`$. Indeed each block is the image of the first by a unimodular map. Each further shift contributes at least $`H_G`$ by Jensen and Parseval. Therefore

~~~math
        V_n(G)-V_m(G)\ge (K+1-l)mH_G+\tfrac D2\ln l .
~~~

First take $l=K+1$ in (8). Using $\ln(1+x)\le\ln\ln K+x/\ln K$ again, we get $`D\ln K\ll(\delta+\epsilon_K)m`$ by absorption. Thus $`E\ll\rho_K(\delta+\epsilon_K)m`$. Taking $l=1$ gives $`KmH_G\ll(\delta+\epsilon_K)m`$. Choosing $l$ as in (1) with $`D,H_G`$ in place of $d,H$ proves the first line of (5). The second line follows from (4) and (8).

## Recovering the actual index of the unit

Fix a tested stride $j$. Suppose $`P_j`$ divides the second layer $`G_2`$. Then (7) applies at $`G_2`$ to the same representatives, giving $`V_m(G_2)\ge S_j-O(\rho_K(\delta+\epsilon_K)m)`$ by the bounds after (8). The second line of (5) would imply

~~~math
          s\le b_j(\ln2-s)+O(\rho_K(\delta+\epsilon_K)).
~~~

This is impossible under the respective size hypotheses in (2). Hence no root of $G$ distinct from a given conjugate of $\alpha$ has the same $`j`$th power as that conjugate. Multiplicities at one root are still allowed.

Write $G=A C$ with $A=P^\nu$ for the exact multiplicity $\nu$ of $P$ in $G$. The sets of $`j`$th powers of roots of $A$ and $C$ are disjoint. Moreover distinct roots of $A$ have distinct $`j`$th powers. Write $`C_i`$ for the layers of $C$. Thus $`G_1=P_j^\nu C_1`$ and $`G_i=C_i`$ for $i\ge2$. We claim the exact identity

~~~math
 L_j(G)= L_j(A)L_j(C)
           \left|\mathrm{Res}\left(A,\frac{C_1(T^j)}{C(T)}\right)\right| .
                                                                         \tag{9}
~~~

The quotient is integral by the definition of the first layer and monic division. Take $`L_j(1)=1`$. To prove (9), pass from the monomial basis modulo $G$ to the remainders modulo $A,C$ separately. This linear map has absolute determinant $`|\mathrm{Res}(A,C)|`$. Indeed one can use the integral basis of monomials of degrees below $\deg C$ followed by $C$ times the monomials of degrees below $\deg A$. The second diagonal block after ordering the outputs by $C,A$ is multiplication by $C$ modulo $A$.

In the first group of columns defining $`L_j(G)`$ keep the first $`\deg C_1`$ columns. Replace the rest of this group by $`T^{jr} C_1(T^j)`$ for $`0\le r<\deg A`$. The change is unimodular by monicity. The new columns vanish modulo $C$. Modulo $A$ they have absolute determinant $`L_j(A)|\mathrm{Res}(A,C_1(T^j))|`$. The other columns modulo $C$ give exactly $`L_j(C)`$. Dividing by the determinant of the remainder map proves (9).

Finally $`L_j(A)`$ is the index of $\mathbb Z[T^j]$ inside $\mathbb Z[T]/(A)$, with the subring understood by its image. Only the first layer occurs since distinct roots have distinct $`j`$th powers. Reduction modulo $P$ maps the corresponding additive quotient onto $\mathbb Z[\alpha]/\mathbb Z[\alpha^j]$. Consequently $`I_j\le\ln L_j(A)\le\ln L_j(G)`$. In (5) we have $`d_1\ge d`$ and $`d_1\ln(d_1/D)\ge-D/\mathrm e`$. The resulting $O(D)$ is absorbed in the error of (2), proving the theorem.

## The total cost of small prime powers

For a tested $j$ satisfying the hypotheses of (2), one can charge all its prime power divisors together. For $r\mid j$ define $`I_r`$ as above, also when $r\notin J$. Then

~~~math
 \boxed{\displaystyle
 \sum_{p\mid j,\ p\ \mathrm{prime}} I_{p^{v_p(j)}}
                  +\tfrac d2\ln j
    \le b_j\delta m+O(\rho_K(\delta+\epsilon_K)m).}                   \tag{10}
~~~

In particular take $j=K=\mathrm{lcm}(1,\ldots,t)$. This controls at once the log indices at the largest power of every prime through $t$, equivalently the sum of all successive log indices along these prime power chains. It uses only the inequality at $K$.

Indeed $`e_j=1`$ implies $`e_r=1`$ for each divisor. Let $`\alpha_1,\ldots,\alpha_d`$ denote the conjugates and $`\Phi_l(X,Y)`$ the homogeneous cyclotomic polynomial. The ratio of the Vandermonde determinants for the power bases at $\alpha^r$ and $\alpha$ gives

~~~math
       I_r=\sum_{l\mid r,\ l>1}
             \ln\left|\prod_{a\lt b}\Phi_l(\alpha_a,\alpha_b)\right|.
~~~

This is the off-diagonal version of the [discriminant identity (3)](the-average-index-of-a-powered-order.md#two-estimates-on-the-same-divisor-coefficients). Each inner product is a nonzero integer by degree preservation and symmetry, since $`\Phi_l(X,Y)`$ is symmetric for $l>1$. Thus the costs are nonnegative and the prime power chains on the left of (10) use disjoint parts of the sum for $`I_j`$. Apply (2).
