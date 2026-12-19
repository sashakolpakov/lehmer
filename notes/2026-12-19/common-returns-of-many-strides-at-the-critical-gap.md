# Common returns of many strides at the critical gap

In a simultaneous reading one binary or signed word supplies **all** coordinates. At a single stride the log count of common signed returns agrees up to a small error with the positive part of a linear function of the gap. For many strides we find a maximum over all sublists. The two predictions can be quite different. At the zero of the line determined by the full joint count, the common returns can retain almost the entire adjacent-block log count. One can require the fastest coordinate to vanish throughout.

We work at the [ordinary minimizing prime cycle](controlling-the-joint-excess-on-growing-lists.md#finite-counts-and-range). For $n=2^j$ minimize the log binary count $S=\ln Y_n(x)$ over primes $p$ of $n^2$ bits and $x\in\mathbb F_p^\times$ of order at least $n^2$. Here $Y_w(x)$ counts the distinct values of binary polynomials in $x$ of degree less than $w$, including the zero polynomial. Write

~~~math
 \begin{aligned}
 s_j&=S/n,\qquad b=1-\frac{\ln Y_{2n}(x)}{2S},\qquad
 Q=2\ln Y_{n/2}(x)-S,
 \\ \Lambda&=\ln(1/s_j),\qquad L=\min(\Lambda,1/b),\qquad
 K=L^{1/10000},\qquad m=2\left\lfloor\frac{n}{8K}\right\rfloor .
 \end{aligned}
~~~

Use any sequence with $s_j\to0$ and $b\to0$. This includes $s_j\to0$ with $`s_{j+1}/s_j\to1`$ by testing the same multiplier at double width via the [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). All estimates are uniform over minimizing choices satisfying these assumptions.

## A finite formula for all the sublists

Take $I\subseteq[1,K]\cap\mathbb Z$ and $B\subseteq I$. For any sublist $J\subseteq I$ let $V_w(J)$ be the log number of vectors $(W(x^i))_{i\in J}$ given by a single binary polynomial of width $w$. Put

~~~math
 \begin{aligned}
 z_J&=2V_{m/2}(J)-V_m(J),\qquad
 h'_J=\frac{2}{m}\big(V_m(J)-V_{m/2}(J)\big),
 \\ f_J(g)&=z_J-g h'_J .
 \end{aligned}
~~~

The empty list has all three quantities zero. For an integer $0\le g\le m$ take any set of integer starts $\mathcal D$ containing the endpoints of $[0,m+g]$ and contained in that interval. Let $C^x_{I,B}(g)$ be the set of vectors $y\in\mathbb F_p^I$ such that $y_i=0$ on $B$ and, for each $u\in\mathcal D$, there is a polynomial $W_u$ of width $m$ with coefficients in $`\{-1,0,1\}`$ satisfying

~~~math
                       y_i=x^{iu}W_u(x^i)\qquad(i\in I).
~~~

**Theorem 1.** Uniformly in the lists, starts and gaps,

~~~math
 \boxed{\displaystyle
   \ln |C^x_{I,B}(g)|=
       f_I(g)-\min_{B\subseteq J\subseteq I} f_J(g)
                                      +O(Q/K^{30}).}                  \tag{1}
~~~

The option $J=I$ makes the main term nonnegative. Moreover if the entries of $I$ are pairwise coprime, all coprime to six and $\sum_{i\in I}\ln i=o(\ln L)$, then

~~~math
 \begin{aligned}
    W_{I,B}(g)&=\sum_{i\in I\setminus B}
                  \left(Q-gi\,\frac{S-Q}{n}\right)_+,
 \\ W_{I,B}(g)-(1+o(1))Q&\le \ln |C^x_{I,B}(g)|
                                      \le W_{I,B}(g)+o(Q).
 \end{aligned}                                                        \tag{2}
~~~

Thus the total error in adding the individual profiles is bounded on the scale of **one** original excess, even when the number of powers tends to infinity.

### What survives at the zero of the joint line

For such a pairwise coprime list of size $a\to\infty$, use the gap
$`g_*=\lfloor z_I/h'_I\rfloor`$. Below we show that the denominator is positive, $`0\le g_*\le m`$ and $`0\le f_I(g_*)=o(Q)`$. Nevertheless, writing $\bar i=a^{-1}\sum_{i\in I}i$, we get

~~~math
 \boxed{\displaystyle
 \frac{\ln |C^x_{I,B}(g_*)|}{a Q}
       = \frac1a\sum_{i\in I}\left(1-\frac{i}{\bar i}\right)_+ +o(1)}
       \qquad (B\subseteq\{i\in I:i\ge\bar i\}).                     \tag{3}
~~~

This is an absolute error after division by $aQ$. For instance choose $a=\lfloor(\ln L)^{1/3}\rfloor$ and take $`I=\{1+j a!:1\le j\le a\}`$. A common prime divisor of two entries would divide the difference of their indices, impossible since each entry is coprime to $a!$. The sum of the logarithms is $O(a^2\ln a)=o(\ln L)$. The average in (3) tends to

~~~math
                        \int_0^1(1-2v)_+\,dv=1/4 .
~~~

Thus a quarter of the adjacent log count survives even when the top half of the coordinates are required to be zero. Alternatively adjoin $1+6\prod_{i\in I}i$. The enlarged list still satisfies all hypotheses, and now the average tends to **one**. The ratio to the log count with no zero restrictions at $g=0$ tends to one, even with the added coordinate forced to zero at $`g_*`$. These conclusions hold when every intermediate start is required. The critical gap here is for the **joint** line. At the zero of a singleton line (1) gives only $o(Q)$ on the log scale.

## A simultaneous law for all ideal quotients

Use the minimizing unit $\alpha$ from the ordinary lift and let $P$ be the nontorsion part, with multiplicities, of the full gcd at threshold $\ln\sqrt2$. Write $D=\deg P$, $H=\ln M(P)$ for its log Mahler measure and $X=S-nH$. For any monic integral polynomial $A$ with unit constant term write $d_A=\deg A$, $h_A=\ln M(A)$ and $E_A(w)$ for the log Euclidean volume of the first $w$ coefficient shifts of $A$ minus $w h_A$. Write $`E_A=E_A(n)`$. For the polynomial $G_i$ on the $i$-th powers of the roots of $P$, take the maximum multiplicity in each fiber. The [growing-list estimates (4), (9), (11)](controlling-the-joint-excess-on-growing-lists.md#estimates-with-room-for-growing-powers) give

~~~math
 \begin{aligned}
 &0\lt X\le3bS,\quad D\ll X/\Lambda,\quad E_P\ll X,\quad
                     Q=X+O(X/K^{40}),
 \\ &d_{G_i}=D/r(i),\quad h_{G_i}=iH/r(i),\quad E_{G_i}\ll X
                                               \qquad (1\le i\le K).
 \end{aligned}                                                        \tag{4}
~~~

Here the fibers have common size $r(i)\mid i$, with constant multiplicity in each fiber. The $G_i$ are pairwise coprime. In particular $X\gg\Lambda$, $H\sim s_j$ and $m/2\ge n/K^2$ eventually. Define

~~~math
 \begin{aligned}
 A_J&=\prod_{i\in J}G_i,\qquad R_J=\mathbb Z[T]/(A_J),
             \qquad h_J=h_{A_J},
 \\ U&=\frac12\sum_{P(z)=0}\ln^+
                  \frac{\min(n,1/|\ln|z||)}{D},\qquad
 Z_J=E_{A_J}+U\sum_{i\in J}1/r(i),
 \\ a_J(g)&=Z_J-g h_J .
 \end{aligned}
~~~

The sum uses multiplicities and $1/0=\infty$. Empty products give the zero ring and zero costs. Let $\mathcal A_w(J)$ be the set of binary remainders in $R_J$ at width $w$. By the [uniform joint count formula (9) and its transfer](controlling-the-joint-excess-on-growing-lists.md#uniform-joint-count-formula), both $V_w(J)$ and $\ln|\mathcal A_w(J)|$ equal

~~~math
                  w h_J+Z_J +O(X/K^{40})
                                  \qquad (m/2\le w\le m).             \tag{5}
~~~

In particular $`a_J(g)=f_J(g)+O(X/K^{40})`$ for $0\le g\le m$. The [signed combination estimate (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) shows $E_{A_J}\ll K^2 X$, so $0\le Z_J\ll K^2 X$ using $U\le X+O(X/K^{40})$ from the singleton formula.

Allow any integer $g\ge0$ in the integral rings and take the same starts from zero to $k=m+g$. Put

~~~math
            C_I(g)=\bigcap_{u\in\mathcal D}
                          T^u(\mathcal A_m(I)-\mathcal A_m(I)).
~~~

For $J\subseteq I$ let $`\pi_J:R_I\to R_J`$ be the remainder map and $`\Gamma_J=\ker\pi_J`$. Given any ideal $\mathfrak b$ of $R_I$ set

~~~math
 \lambda_J=\ln |\Gamma_J/(\Gamma_J\cap\mathfrak b)|,\qquad
 F_{\mathfrak b}
      =\max_{J\subseteq I}\big(a_I(g)-a_J(g)-\lambda_J\big).
~~~

Use $\lambda_J=\infty$ for infinite index. The option $J=I$ gives zero. Write $F=F_{R_I}$ for the unrestricted version.

**Theorem 2.** Uniformly in all these choices, with $\rho$ reduction modulo $\mathfrak b$,

~~~math
 \boxed{\begin{aligned}
 \ln |C_I(g)\cap\mathfrak b|
   &=F_{\mathfrak b}+O(X/K^{30}),
 \\ \ln \max_y|C_I(g)\cap \rho^{-1}(y)|
   &=F_{\mathfrak b}+O(X/K^{30}),
 \\ \ln |\rho C_I(g)|&=F-F_{\mathfrak b}+O(X/K^{30}).
 \end{aligned}}                                                       \tag{6}
~~~

For $\mathfrak b=\Gamma_B$ we have $\lambda_J=0$ when $B\subseteq J$ and $\lambda_J=\infty$ otherwise, by divisibility over $\mathbb Q$. For arbitrary ideals the formula uses the actual indices in the integral ring. It requires no integral Chinese remainder decomposition.

## Volume estimates

Fix a nonempty $I$ and abbreviate $A=A_I$, $d=d_A$. Use power basis coordinates in $R_I$. For $m\le w\le m+d$ let $V_w(A)$ denote the remainder matrix with columns $v_i=T^i\bmod A$ for $`0\le i<w`$. We distinguish the matrix indexed by a polynomial from the log count indexed by a set. Take the [Lewis metrics (5)–(7)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word)

~~~math
 B_w=\sum_{i\lt w} v_i v_i^{\mathsf T}/\omega_i,\qquad
 \omega_i^2=v_i^{\mathsf T}B_w^{-1}v_i,\qquad
 \|z\|_w^2=z^{\mathsf T}B_w^{-1}z,\qquad D_w=\tfrac12\ln\det B_w .
~~~

The proof there uses only the powers of an invertible map for the metric identities. Both the identity and multiplication by $T$ contract from width $w$ to $w+1$, $`0<\omega_i\le1`$ and $`\sum_i\omega_i=d`$. Thus any reading with coefficients in $[-c,c]$ has norm at most $c\sqrt d$ by least squares. For $`\mathcal Z_w=V_w(A)[-1/2,1/2]^w`$ we have

~~~math
         D_w\le\ln\mathop{\mathrm{vol}}\mathcal Z_w
                 \le m h_I+Z_I+O(X/K^{40}).                          \tag{7}
~~~

Indeed the first inequality is the Cauchy–Binet estimate in that proof. For the second use the [projected cube estimate (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). It bounds the log volume by

~~~math
 (w-d)h_I+E_A(w-d)+\frac12\sum_{A(z)=0}\ln^+
            \frac{\min(w,1/|\ln |z||)}d
          +O\big(d(1+h_I+\ln(1+E_A(w-d)/d))\big).
~~~

Here $E_A(w-d)\le E_A\ll K^2 X$ by monotonicity, $h_I\le K^2 s_j$ and $D/K\le d\le KD\ll K X/\Lambda$. Thus the last error is $O(K X(1+\ln\Lambda)/\Lambda)$. Changing the radial term to $U\sum_{i\in I}1/r(i)$ costs $O(KD\ln K)$ since the widths, denominators and radial distances each change by factors at most $O(K)$. This proves (7). Adding unit cells to the remainders in $3\mathcal A_m(I)$ puts disjoint interiors in a translate of $4\mathcal Z_m$, since the first $d$ columns form the identity. In particular

~~~math
            \ln|3\mathcal A_m(I)|\le m h_I+Z_I+O(X/K^{40}).           \tag{8}
~~~

## Lower bound by four simultaneous fibers

Fix $J\subseteq I$ giving $`a_I(g)-a_J(g)-\lambda_J>0`$. Otherwise zero suffices. Since $`h_I-h_J\ge H`$,

~~~math
               gH\le Z_I\ll K^2 X,\qquad g=o(m)
~~~

by (4). Put $q=\lceil k/4\rceil$, $\ell=m-q$, so $m/2\le\ell\le m$. As in the [single-stride argument](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#lower-bound-for-all-intermediate-starts), use the four intervals $[vq,vq+\ell)$, $v=1,2,3,4$. For each interval choose a largest fiber $\mathcal U_v$ of $\pi_J$ on $T^{vq}\mathcal A_\ell(I)$. Its log size is at least

~~~math
                 \ell(h_I-h_J)+Z_I-Z_J-O(X/K^{40})
~~~

by (5), since $T$ is a unit. On the product of these fibers take the map

~~~math
              (u_1,u_2,u_3,u_4)
                     \mapsto(u_2-u_1,u_3-u_2,u_4-u_3).
~~~

After shifting back by $vq$, each possible $v$-th difference belongs to $\mathcal A_m(I)-\mathcal A_m(I)$ and has a fixed remainder in $R_J$. The number of possibilities is at most

~~~math
                         |3\mathcal A_m(I)|/|\mathcal A_m(J)|.
~~~

Indeed add a representative from $\mathcal A_m(I)$ for each element of $\mathcal A_m(J)$. The translates are disjoint by their remainders and lie in a translate of $3\mathcal A_m(I)$ by binary complementation. By (5) and (8), the largest joint fiber therefore has log size at least

~~~math
            (4\ell-3m)(h_I-h_J)+Z_I-Z_J-O(X/K^{40})
                         \ge a_I(g)-a_J(g)-O(X/K^{40}).
~~~

Here $0\le4q-k\le3$ and $h_I\le K^2s_j$. The first entries in this fiber lie in a single coset of $\Gamma_J$. Keep a largest class modulo $\mathfrak b$, losing at most $\lambda_J$ in log size. Subtract one of its tuples from all the tuples kept. The four entries in each difference agree, their common values are distinct and belong to $\mathfrak b$. Every interval $[u,u+m)$ with $(v-1)q\le u\le vq$ contains $[vq,vq+\ell)$. Hence these values work for all integer starts through $k$, proving the first lower bound of (6).

## Upper bound by selecting whole powered factors

In the metric

~~~math
                   |z|_{w,k}^2=\|z\|_w^2+\|T^{-k}z\|_w^2
~~~

both contractions persist. A difference of two points of $C_I(g)$ has squared norm at most $8d$ for $w=m$ by the extreme representations. For sublattices $N\subseteq\mathfrak b$ let

~~~math
                  F_w=\max_{N\subseteq\mathfrak b}
                                      (-\ln\det_{w,k}N)
~~~

where the determinant is covolume in this metric and rank zero gives zero. The [Gaussian bound at threshold zero](lifting-masks-at-the-actual-log-support.md#counting-a-single-fiber) gives

~~~math
       \ln|\{z\in\mathfrak b: |z|_{m,k}^2\le8d\}|\le F_m+O(d).        \tag{9}
~~~

Only the absolute constant changes on using this radius. Subtracting a point in the same coset therefore reduces the upper bound in each fiber of (6) to bounding $F_m$.

Take a maximizer $N_w$ of greatest rank. The [rank comparison](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) gives $N_w+T N_w\subseteq N_{w+1}$ and $F_w\le F_{w+1}$. Indeed any orthogonal quotient of the old maximizer by a primitive sublattice has covolume at most one, while every nonzero sublattice of the projection of the ideal off the new maximizer has covolume strictly greater than one. The contractions thus have zero projection. At some $m\le w\le m+d$ the span of $N_w$ is invariant, by a plateau of ranks or by reaching full rank.

This rational invariant subspace is the kernel of projection $\pi_G$ to remainders modulo a monic integral divisor $G$ of $A$, including $1$ and $A$. Indeed it is an ideal over $\mathbb Q$ and we may use Gauss's lemma. Put

~~~math
 \Gamma(G)=R_I\cap\ker\pi_G,\qquad
 D_{w,G}=\tfrac12\ln\det(\pi_G B_w\pi_G^{\mathsf T}),
 \qquad \lambda(G)=\ln|\Gamma(G)/(\Gamma(G)\cap\mathfrak b)|.
~~~

Use $D_{w,1}=0$. The index here is finite because $N_w$ spans the kernel. In the original width metric the log covolume of $\Gamma(G)$ is $`-D_w+D_{w,G}`$ by surjectivity on integral remainders. Multiplication by $T$ on its span has characteristic polynomial $A/G$. Passing to the two-start metric increases that log covolume by at least $`k(h_I-h_G)`$ by the [exterior power bound (2)](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#upper-bound-from-the-two-extreme-blocks) applied to this restriction. Concretely, in an orthonormal basis the volume factor is the square root of $\det(1+U_0^{\mathsf T}U_0)$ for the restriction $U_0$ of $T^{-k}$. It dominates the product of all eigenvalue moduli larger than one by the singular value bound on the corresponding exterior power. Since $A/G$ has unit constant term this product is $`\exp(k(h_I-h_G))`$. Consequently

~~~math
     0\le F_m\le F_w\le
            D_w-D_{w,G}-k(h_I-h_G)-\lambda(G).                       \tag{10}
~~~

### A partial factor would split the original minimum

Since the Lewis weights are at most one, the quotient matrix dominates $`V_w(G)V_w(G)^{\mathsf T}`$. The [determinant identity (5)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum) gives

~~~math
                D_{w,G}\ge(w-d_G)h_G+E_G(w-d_G).
~~~

Using (7), (10) and $k\ge m$ yields $`E_G(w-d_G)\le Z_I+d_G h_G+O(X/K^{40})\ll K^2 X`$. By subadditivity and $w-d_G\gg n/K$, we get $E_G(n)\ll K^3 X$.

For each $i\in I$ put $`U_i=\gcd(G,G_i)`$. The [gcd and signed quotient estimates (5)–(6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) give $E_{U_i}\ll K^3 X$. Suppose $U_i$ is nonconstant and proper in $G_i$. The polynomial $U_i(T^i)$ has degree at most $KD$, log measure at most $K s_j$ and excess at most $i E_{U_i}\ll K^4 X$ by splitting the shifts into orthogonal residue classes. Then

~~~math
                           W=\gcd(P,U_i(T^i))
~~~

is nonconstant and proper in $P$. Every root of $U_i$ is a powered root, and divisibility of $U_i(T^i)$ by $P$ would force every maximum multiplicity of $G_i$ into $U_i$ since the roots are nonzero. The same gcd and signed quotient estimates show $`E_W+E_{P/W}\ll K^4 X`$. All degrees used here sum to $O(KD)=o(n)$ and the log measures are $o(1)$. Both factors have a nontorsion root. Applying the [ordinary minimum comparison (4)](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) to both gives

~~~math
                         2S\le nH+O(K^4 X),
~~~

impossible since $K^4 X=o(S)$. Thus the divisor selected in (10) has the form $G=A_J$ for some $J\subseteq I$.

### Recovering the radial cost in the quotient

In the quotient norm with matrix $`(\pi_G B_w\pi_G^{\mathsf T})^{-1}`$, all points of $\mathcal A_m(J)$ have norm at most $\sqrt d$ by lifting their binary words. Adding the unit cells in its power basis puts them in the ball of radius $2\sqrt d$, since the first $d_G$ columns give the identity in the quotient. For $`d_G>0`$ the resulting volume estimate gives

~~~math
            \ln|\mathcal A_m(J)|
                  \le D_{w,G}+d_G\ln(C\sqrt{d/d_G})
                  \le D_{w,G}+O(d).
~~~

For $d_G=0$ use zero on both sides. By (5), $`D_{w,G}\ge m h_J+Z_J-O(X/K^{40})`$. Now (7) and (10) imply

~~~math
               F_m\le a_I(g)-a_J(g)-\lambda_J+O(X/K^{40})
                        \le F_{\mathfrak b}+O(X/K^{40}).             \tag{11}
~~~

This and (9) prove both fiber estimates. In particular the total count is $F+O(X/K^{30})$ on the log scale, by taking $\mathfrak b=R_I$. Dividing by the maximum fiber size gives the image lower bound. For the reverse bound choose $J$ attaining $F_{\mathfrak b}$. Projection to $R_J$ maps the common values into $C_J(g)$, and each projected fiber has at most $\exp(\lambda_J)$ images modulo $\mathfrak b$. Thus

~~~math
 \begin{aligned}
 \ln |\rho C_I(g)| &\le \lambda_J+a_J(g)-\min_{B'\subseteq J}a_{B'}(g)
                           +O(X/K^{30})
 \\ &\le \lambda_J+a_J(g)-\min_{B'\subseteq I}a_{B'}(g)+O(X/K^{30})
                         = F-F_{\mathfrak b}+O(X/K^{30}).
 \end{aligned}
~~~

This proves (6), with the empty-list case immediate.

## Agreement after reduction

For the lower bound of (1) repeat the four-interval proof in $\mathbb F_p^I$ with coordinate projection to $J\supseteq B$. Multiplication by the shifts is invertible, (5) holds for the vector counts and (8) is still an upper bound for the triple sumset. Indeed $P(x)=0$ modulo $p$ by the ordinary lift and $G_i(T^i)$ is divisible by $P$, so the vector reading factors through $R_I$. The tuple differences vanish on $J$, hence on $B$, with no index loss.

For the upper bound choose signed representatives at starts zero and $k$ for each modular vector in question, with readings $z,z'$ in $R_I$ including the shifts. Each of

~~~math
                               z-z',\qquad \pi_B z
~~~

has at most $\exp(O(KX/\Lambda))$ possibilities. To see this, examine each relevant coordinate $i$ separately. Substitute $T^i$ into the difference word or the first word. Its width is at most $K(2m+g)\le n$, its coefficients are bounded by two and its value at $x$ vanishes modulo $p$. The substituted word also vanishes at $\alpha$. Indeed its value there has absolute field norm at most $(2n)^D\exp(nH)\lt p$ for large $n$, since the degree and log measure of $\alpha$ are at most $D$ and $H$. This integral norm is divisible by $p$ by reduction at $x$.

There are at most $\exp(O(X/\Lambda))$ possible remainders of these substituted words modulo $P$ by the [higher threshold transfer (8)–(9)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#recovering-the-full-measure-from-the-projected-volume). Its hypotheses hold at the lift by minimality and $b\to0$. To see the bounded coefficient version, let $D_0\ll X/\Lambda$ be the codimension of the minimizing lattice at $\ln\sqrt2$. Project off the minimizing lattice at $\tfrac12\ln(n/D_0)$, whose gcd contains $P$ by (8) there. The projected relation lattice scaled by $\sqrt{D_0/n}$ has all sublattice determinants at least one and dimension at most $D_0$. The words have scaled projected norm at most $2\sqrt{D_0}$. The same Gaussian bound as in (9) of that proof counts at most $\exp(O(D_0))$ such lattice points. Equal projections give equal remainders modulo $P$. Agreement modulo $P$ after substitution is equivalent to agreement modulo $G_i$ before substitution by the maximum multiplicity rule. Agreement for every relevant $i$ determines the remainder modulo the product by coprimality.

Group the modular vectors by the displayed pair. Subtract one chosen pair of representatives in each group from all pairs in that group. The resulting differences of first readings are distinct, lie in $\Gamma_B$ and equal the respective differences of second readings. Their squared norms in the metric of (9) are at most $8d$. Apply (9) and (11) to $\mathfrak b=\Gamma_B$. Summing over the groups costs $O(KX/\Lambda)=O(X/K^{40})$ in log size. Replacing $a_J(g)$ by $f_J(g)$ and $X$ in the error by $Q$ proves (1).

## Summing many individual profiles

Under the hypotheses of (2), the [growing-list estimates (1), (14)](controlling-the-joint-excess-on-growing-lists.md#finite-counts-and-range) imply for all $J\subseteq I$ that

~~~math
 \begin{aligned}
  h_J &= H\sum_{i\in J}i,\qquad
  Z_J=|J|X-\mathcal L(J)+O(X/K^{39}),
  \\ \mathcal L(J)
   &=\sum_{i\in J}\big(S-\ln Y_{\lceil n/i\rceil}(x^i)\big)
        +\sum_{i\in J}\ln Y_m(x^i)-V_m(J),
                    \qquad \mathcal L(I)\le(1+o(1))Q .
 \end{aligned}
~~~

Indeed the least common multiple is at most $K$ eventually and is coprime to six, so every required powering is injective. The loss $\mathcal L(J)$ is nonnegative and nondecreasing under inclusion. For its first sum insert zeros between sites and for its second part bound the gain in joint support by the new coordinate's support. Therefore for any $B\subseteq J\subseteq I$,

~~~math
       a_I(g)-a_J(g)=\sum_{i\in I\setminus J}(X-giH)
                      -\big(\mathcal L(I)-\mathcal L(J)\big)
                      +O(X/K^{39}).
~~~

Maximizing with and without the loss gives (2), since replacing $X$ by $Q$ and $H$ by $(S-Q)/n$ costs $O(X/K^{38})$ in total for $0\le g\le m$.

Finally, when $a=|I|\to\infty$, (4)–(5) give

~~~math
       z_I=aQ+O(Q),\qquad
       h'_I=H a\bar i+O(X/(m K^{40})).
~~~

Here $X/(mH)\ll K b=o(1)$ and $K^2H=o(Q)$. Thus $`h'_I>0`$, $h'_I=o(Q)$ and $`z_I/h'_I=o(m)`$. Rounding to $`g_*`$ gives $`0\le f_I(g_*)<h'_I`$ and

~~~math
                  g_*\,\frac{S-Q}{nQ}\,\bar i=1+o(1).
~~~

Using this in (2) costs $o(aQ)$, by the Lipschitz bound for the positive part and the identity $\sum i/\bar i=a$. The removed coordinates in (3) all have zero positive part, proving that formula.

The surviving mass in (3) comes from the slower coordinates. This argument does not bound the sum of the original single-stride losses over dyadic widths.

## Forcing many other powers to vanish in a single ordinary return

For $2\le i\le K$ let

~~~math
        c_i=V_m(\{1\})+V_m(\{i\})-V_m(\{1,i\})\ge0 .
~~~

These are pairwise dependence costs of binary readings at the original multiplier. For **every** $B\subseteq[2,K]\cap\mathbb Z$ we have

~~~math
 \boxed{\begin{aligned}
    \ln|C^x_{\{1\}\cup B,B}(g)|
       &=\left(Q-g\,\frac{S-Q}{n}-\sum_{i\in B}c_i\right)_+
                                                     +O(Q/K^{30}),
    \\ \sum_{2\le i\le K}c_i^2 &\ll Q^2 .
 \end{aligned}}                                                       \tag{12}
~~~

In particular this holds without any product or coprimality condition. For $0\le g\le m$ the first formula holds also for the integral count $`\ln|C_{\{1\}\cup B}(g)\cap\Gamma_B|`$. Thus the vanishing requirements on the other powers can be imposed before reduction.

To prove (12), the minimum in (1) has just two options. By the [angular estimates (5), (7), (13)](controlling-the-joint-excess-on-growing-lists.md#angular-errors) there are vectors $w_i$ in a real inner product space with $`\|w_i\|^2\ll X`$ for $1\le i\le K$ and $`\langle w_i,w_j\rangle\le O(X/K^{2000})`$ for distinct indices. For every sublist $J$,

~~~math
 \sum_{i\in J}V_m(\{i\})-V_m(J)
       =-\sum_{\substack{i,j\in J\\i>j}}\langle w_i,w_j\rangle
                                               +O(X/K^{39}).
~~~

In particular $`c_i=-\langle w_1,w_i\rangle+O(X/K^{39})`$. Subtract the list identity for $B$ from that for $`\{1\}\cup B`$ and use (4)–(5). The difference of the two intercepts is $`X-\sum_{i\in B}c_i+O(X/K^{38})`$, proving the first assertion by (1) and (6). For $`R^2=\sum_{2\le i\le K}c_i^2`$,

~~~math
 \left\|\sum_{i=2}^{\lfloor K\rfloor} c_i w_i\right\|^2\ll X R^2,
 \qquad
 R^2=-\left\langle w_1,\sum_{i=2}^{\lfloor K\rfloor}c_i w_i\right\rangle
                                               +O(XR/K^{38}).
~~~

The first estimate uses nonnegativity of the coefficients and $(\sum c_i)^2\le K R^2$. Cauchy–Schwarz gives $R\ll X$, proving (12).

For instance discard the $O(K^{3/4})$ indices with $`c_i>Q/K^{3/8}`$. For **any** choice of at most $K^{1/4}$ of the remaining indices, the ordinary count with those powers zero has log size at least

~~~math
             Q-g\,\frac{S-Q}{n} - K^{-1/8}Q-O(Q/K^{30}).
~~~

At the gap $\lfloor (1-2K^{-1/8})nQ/(S-Q)\rfloor$ this gives at least $\exp((1-o(1))K^{-1/8}Q)$ distinct values. This gap is within $[0,m]$ by (4), and $K^{-1/8}Q\to\infty$. The exceptional set was chosen once for every gap and all these requirements.

There is an arithmetic restriction on the integral representatives. Choose the required indices to be primes $q\ge5$. There are enough such primes through $K$ by the [elementary prime count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). At every start $u$ the corresponding signed word $W_u$ can be chosen divisible in $\mathbb Z[T]$ by the full product $`\prod_{q\in B}G_q`$ since $T$ is a unit. Injectivity of these powers gives $G_q\equiv P\bmod q$ by Frobenius on the elementary symmetric functions of the roots. More explicitly the congruence holds in a residue field of the splitting field above $q$ and both sides have integral coefficients. Hence all the ordinary values $T^uW_u\bmod P$ belong to $(\prod_{q\in B}q)\mathbb Z[T]/(P)$. They are distinct for different elements of $`C_{\{1\}\cup B}(g)\cap\Gamma_B`$ because agreement modulo $P$ and zero modulo $A_B$ determine the joint remainder. This supplies a lower bound near the ordinary cutoff with simultaneous divisibility conditions. It leaves the count at the exact ordinary cutoff unresolved.
