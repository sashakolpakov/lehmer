# A Gaussian integral and a finite ring for the full product probability

We separate the optimized product probability into a real integral and a finite count. The two factors use the same scalar. The real integral is over a space of twice the field degree and the finite count is the probability of a zero product. There are no binary words in either factor.

We also eliminate the dependence of the shifts on the second input. At the precision of the estimate, one common translate suffices, and the shifts of the two factors can be chosen among the original binary readings.

## Statement

Use the [selected widths with an irreducible polynomial](selecting-an-irreducible-polynomial-at-the-original-prime-width.md). Let $B$ be the binary set of width $n$ in the prime field, $C=B+x^n\cdot B$, $S=\ln|B|$, and $Q=2S-\ln|C|$. Let $A,C_0$ be their native sets in $O=\mathbb Z[\alpha]$, $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$. Recall that $Q=o(S)$, $d=o(Q)$ and $d\ln n=o(S)$.

Write $V=K\otimes_{\mathbb Q}\mathbb R$. Use multiplication in this real algebra and the [Lewis norms](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) $`\|\cdot\|_n,\|\cdot\|_{2n}`$ for the first $n,2n$ powers. Let $U,V'$ be independent Gaussian vectors with density $`\exp(-\pi\|u\|_n^2)`$ in orthonormal coordinates for the first norm. For any $\beta\in K^\times$ and $L\ge1$ define

~~~math
 \begin{aligned}
   J_\beta&=\{a\in O:\beta a\in O\}, \qquad R_\beta=O/J_\beta,
   \\ Z(\beta)&=\Pr_{a,b\ {\rm uniform\ in}\ R_\beta}(ab=0),
   \\ I_L(\beta)&=\mathbb E\exp\left(-\pi\|\beta U V'\|_{2n}^2/L^2\right).
 \end{aligned}                                                         \tag{1}
~~~

The two draws in the ring are independent. For $\beta\in O$ the quotient has one element and $Z(\beta)=1$.

For a positive integer $L$ put

~~~math
 \Pi(L)=\max_{\substack{u,v,z\in\mathbb F_p\\\lambda\ne0}}
       \Pr_{a,b\in B}\big((a-u)(b-v)\in z+\lambda\cdot(LC)\big).
~~~

Here $LC$ denotes additive sums and the dot denotes scalar multiplication. The inputs are independent and uniform on distinct values. Let $`P_*(L)`$ be the same maximum allowing $z$ to depend on $b$. Write $\Pi^{\rm in}(L)$ for the maximum with one common translate and $u,v\in B$.

**Theorem 1.** Uniformly for $1\le L\le n^2$,

~~~math
 \boxed{\displaystyle
    \ln\Pi^{\rm in}(L)=
              \ln\left(\sup_{\beta\in K^\times} Z(\beta) I_L(\beta)\right)+o(Q),
        \qquad
    \ln P_*(L)-\ln\Pi^{\rm in}(L)=o(Q) .}                             \tag{2}
~~~

In particular the formula holds for $\ln\Pi(L)$ as well.

**Theorem 2.** At integer scale $\lambda=r$, maximize over $u,v\in B$ and one translate and call the resulting probability $\Pi_r(L)$. For $1\le rL\le n^2$,

~~~math
 \boxed{\displaystyle
      \ln\Pi_r(L)=\ln Z(1/r)+\ln I_{rL}(1)+o(Q)
                  =\ln Z(1/r)+\ln\Pi_1(rL)+o(Q).}                   \tag{3}
~~~

Here $J_{1/r}=rO$. The identity applies also **below** the range $rL\ge n/\sqrt d$ of the [finite ring computation](counting-zero-products-at-the-original-prime-width.md#the-formula). Above that cutoff it gives $\ln I_{rL}(1)=o(Q)$. It implies that the entire additional cost at smaller $rL$ is given by the real integral at the combined alphabet size.

## The graph of a single multiplier

For $y\in V$ let $M_y$ be multiplication by $y$ from the width-$`n`$ space to the width-$`2n`$ space, with the adjoint taken between these two metrics. Set

~~~math
    D_L(y)=\det(1+M_y^* M_y/L^2)^{-1/2}
            =\mathbb E\exp(-\pi\|yU\|_{2n}^2/L^2).
~~~

The second equality follows by Gaussian integration. For $y\in K$ let
$k_L(y)=[O:J_y]^{-1}D_L(y)$, including $k_L(0)=1$. If

~~~math
             N(y)=\max_{z\in K}\#\{a\in A:ya\in z+LC_0\},
~~~

then uniformly in $y$,

~~~math
       e^{-o(Q)}k_L(y)\le N(y)/|A|
              \le e^{o(Q)}k_L(y)+e^{-S+O(d)} .                     \tag{4}
~~~

For the upper bound use the [full graph calculation](the-price-of-multiplying-into-a-longer-word.md#a-lattice-of-full-rank), retaining the exact index in $O$ and the full graph determinant. Here and below a useful consequence of that calculation applies to **any** nonzero ideal $J$ of $O$ and any $y\in V$. On the real graph parametrized by $v\mapsto(v,yv)$ use the first norm together with $1/L$ times the second. Its lattice for $v\in J$ has covolume

~~~math
                e^{-D_n}[O:J]/D_L(y),\qquad
           D_w=-\ln\det_{\|\cdot\|_w}O,\quad D_n=S+o(Q).
~~~

The $D_w$ here have an integer width as subscript and no argument. The graph formula follows by the Gram determinant. For fixed $c>0$, its Gaussian sum satisfies

~~~math
 \begin{aligned}
  \frac{e^{S-o(Q)}}{[O:J]}D_L(y)
      &\le \sum_{v\in J}
          \exp\big(-\pi(c\|v\|_n^2+\|yv\|_{2n}^2/L^2)\big)
      \\ &\le e^{O_c(d)}+\frac{e^{S+o(Q)}}{[O:J]}D_L(y).
 \end{aligned}                                                        \tag{5}
~~~

For the lower bound keep the zero dual term in Poisson summation. Scaling the first norm by $\sqrt c$ changes graph volume by at most $\exp(O_c(d))$ in either direction. For the upper bound apply the [Gaussian bound (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) at a sufficiently large fixed threshold and bound its functional by the threshold-zero one plus $O(d)$. If the threshold-zero maximizer is zero, the first term suffices. Otherwise advance both widths together by $d$. The identity and multiplication by $\alpha$ are contractions at each step, including for real $y$, since multiplication commutes. In the parameter space $J\otimes\mathbb Q=K$ every nonzero invariant span is the whole space. Thus the final maximizer is full, as in the cited graph proof. The change of minus log volume on the graph is at most

~~~math
               D_{n+d}-D_n+D_{2n+d}-D_{2n}=o(Q).
~~~

Indeed the ambient map contracts and hence the induced map on the quotient by the graph contracts. Use [the two volume estimates (5)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#volumes-at-both-widths). This proves (5). The upper bound in (4) follows at $J=J_y$ by subtracting one successful input from all the others. The differences contribute at least $e^{-O(d)}$ each to (5), by the digit bounds for the two norms.

For the lower bound in (4) use the lattice $O+yO$ in the width-$`2n`$ space. It contains $O$ with index $[O:J_y]$. The number of points of $yA-LC_0$ is at most

~~~math
                 e^{D_{2n}+O(d)} L^d [O:J_y]/D_L(y).
~~~

Indeed thicken by a fundamental cell of $O+yO$ contained in the centered power basis cell of $O$. Such a domain is obtained by taking one representative per orbit of the finite subgroup on the torus modulo $O$. After translating the center, the thickened set lies in the image of a ball of radius $O(\sqrt d)$ under $(v,w)\mapsto yv+Lw$ in the two norms. The volume of a radius-$`O(\sqrt d)`$ ball in dimension $d$ is $\exp(O(d))$, and the volume multiplier from the orthogonal complement of the kernel is $L^d/D_L(y)$. This proves the count. By [the digit estimate (3)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#extra-digits), $\ln|LC_0|=D_{2n}+d\ln L+o(Q)$. Averaging $`|A|\,|LC_0|`$ pairs over the possible differences proves the lower bound in (4).


## Removing the independent translates

The function $k_L$ on the additive group of $K$ is nonnegative and positive definite. Its real factor is an average of Gaussian kernels by the formula for $D_L(y)$. On any finite list of arguments and their differences choose an integer $m$ clearing all denominators. The finite factor is the mean of $\mathbf 1_{ya\in O}$ over $a\in O/mO$. For each fixed representative $a$ this is an indicator of an additive subgroup in the variable $y$, hence positive definite. This proves the claim by the product rule.

Fix $\beta\in K^\times$. Write $M=|A|$ and

~~~math
             T(\beta)=M^{-2}\sum_{b,b'\in A} k_L(\beta(b-b')) .
~~~

Let $P_\beta$ denote the largest probability for
$\beta(a-u)(b-v)\in z+LC_0$ with $a,b$ independent and uniform in $A$, $u,v\in A$ and one $z\in K$. Let $`P_\beta^*`$ allow arbitrary $v\in K$ and an independently chosen translate for each $b$. We claim

~~~math
      e^{-o(Q)} T(\beta)\le P_\beta\le P_\beta^*
                         \le e^{o(Q)}T(\beta)+e^{-S+O(d)}.           \tag{6}
~~~

Here we use $|3A|/M=\exp(o(Q))$ and $|3LC_0|/|LC_0|=\exp(o(Q))$ by the digit estimate.

For the upper bound use unit vectors $e_v$ whose inner products are $k_L(v-w)$. Simultaneous translation acts isometrically on their span. Put $V_D=\sum_{b\in D} e_{\beta b}$ for finite $D$. By nonnegativity, for any $\gamma\in K$,

~~~math
 \begin{aligned}
 M\sum_{b\in A} k_L(\beta b+\gamma)
     &\le \sum_{u\in 2A,\ v\in A} k_L(\beta(u-v)+\gamma)
        \le \|V_{2A}\|\,\|V_A\|,
 \\ M\|V_{2A}\|&\le
       \left\|\sum_{u\in 3A,\ v\in A}e_{\beta(u-v)}\right\|
                    \le |3A|\|V_A\| .
 \end{aligned}
~~~

For the second line each element of $2A$ occurs at least $M$ times as $u-v$, and increasing nonnegative coefficients cannot decrease the norm. The last bound uses translation and reflection. Since $`\|V_A\|^2=M^2T(\beta)`$, averaging (4) proves the upper bound.

For the reverse bound fix $y$ and a set $D\subseteq A$ of $N(y)$ successful inputs. The number of equalities $a+c=a'+c'$ with $a,a'\in A$ and $c,c'\in D$ is at least $M^2 N(y)^2/|2A|$. Each pair $a,a'$ participates at most $N(y)$ times, and participation implies $y(a-a')\in LC_0-LC_0$. Hence for independent $a,u\in A$ this event has probability at least $N(y)/|2A|$. Average at $y=\beta(b-v)$ over independent $b,v\in A$. The lower bound of (4) gives a probability at least $e^{-o(Q)}T(\beta)$ of a product landing in $LC_0-LC_0$. Fix $u,v$ attaining at least this average. Each such product belongs to $|LC_0|$ translates of $LC_0$ with translating parameter in $LC_0-2LC_0$, a translate of $3LC_0$ by digit complementation. Averaging once gives one common translate and proves (6).

## Passing to a continuous Gaussian and a uniform residue

Let $`g_c(v)=\exp(-\pi c\|v\|_n^2)`$ on $O$, and write $Z_c=\sum_{v\in O}g_c(v)$. For each fixed $c>0$, $\ln Z_c=S+o(Q)$ by (5) at $y=0$ and $J=O$. The following comparison uses only positivity, the power basis, and the size and radius of $A$,

~~~math
 e^{-S-o(Q)}\sum_{v\in O}g_{2}(v) k_L(\beta v)
     \le T(\beta)\le
 e^{-S+o(Q)}\sum_{v\in O}g_{1/4}(v) k_L(\beta v).                     \tag{7}
~~~

For the upper bound use $\mathbf 1_A\le e^{\pi d}g_1$ in the double sum. In the convolution $`(g_1*g_1)(v)`$, use half the exponent to obtain $g_{1/4}(v)$ by the triangle inequality and bound the remaining sum by $Z_{1/2}$.

For the lower bound, $`g_1\le e^{O(d)}(\mathbf 1_A/M)*g_{1/2}`$ pointwise since $`\|a\|_n\le\sqrt d`$ on $A$ and $`\|v-a\|_n^2/2\le\|v\|_n^2+d`$. Nonnegative inner products and the triangle inequality for translates give

~~~math
     \left\|\sum_{v\in O}g_1(v)e_{\beta v}\right\|^2
                       \le e^{O(d)} Z_{1/2}^2 T(\beta).
~~~

Expand the square and use $`(g_1*g_1)(v)\ge g_2(v)Z_3`$, from $`\|v-u\|_n^2+\|u\|_n^2\le2\|v\|_n^2+3\|u\|_n^2`$. This proves (7).

To evaluate either sum in (7), take $a$ uniform modulo $J_\beta$, using any fixed system of representatives, independently of $U$. The finite factor in $k_L(\beta v)$ equals $\Pr(\beta va\in O)$. Hence

~~~math
 \sum_{v\in O}g_c(v)k_L(\beta v)
       =\mathbb E_{a,U}\sum_{v\in J_{\beta a}}
          \exp\left(-\pi(c\|v\|_n^2+\|\beta U v\|_{2n}^2/L^2)\right).
~~~

Apply (5). Its real determinant factor depends only on $U$, and the reciprocal ideal index only on $a$. Their means are $I_L(\beta)$ and $Z(\beta)$ respectively, the latter by counting the annihilator of $a$ in $R_\beta$. This yields

~~~math
     e^{-o(Q)}Z(\beta) I_L(\beta)\le T(\beta)
          \le e^{o(Q)}Z(\beta) I_L(\beta)+e^{-S+O(d)+o(Q)} .          \tag{8}
~~~

All error terms are uniform in $\beta$. In particular no lower bound on the shortest vector of the ideal, or on an eigenvalue of multiplication, has been used.


## Returning to the prime

For fixed $\beta=1/r$ as in (3) we have $P_\beta=\Pi_r(L)$. Indeed maximizing over the translation just asks for the largest fiber of
$(a-u)(b-v)-rc$, with $c\in LC_0$. For each pair there is at most one $c$ giving a prescribed value. All equalities of these expressions lift and reduce by the polynomial bounds in the selection theorem. Also $P_\beta\ge\exp(-o(S))$ uniformly in this range. With $u=v=0$, all products are sums of length $2n$ with digits at most $n$ by ordinary convolution, so the number of fibers is at most $|(n+rL)C_0|$ by complementation. Use the digit count and $d\ln n=o(S)$ to compare with $|LC_0|$. Thus all additive errors in (6) and (8) can be absorbed in the log estimate. We obtain (3) since $I_L(1/r)=I_{rL}(1)$ and $Z(1)=1$.

For the unrestricted upper bound take a maximizing family for $`P_*(L)`$. Its probability is at least $\Pi_1(L)\ge\exp(-o(S))$. Slopes contributing fewer than two inputs may be dropped at cost at most $e^{-S}$. There are at least two remaining slopes. By [interpolating the slopes](the-price-of-multiplying-into-a-longer-word.md#lifting-all-the-slopes-in-one-affine-family), they lift simultaneously to $\beta b+\gamma$ with $\beta\ne0$ and all the successful differences lift. Taking $v=-\gamma/\beta$ bounds the retained probability by $`P_\beta^*`$. Equations (6)–(8) give the desired upper bound.

For the unrestricted lower bound, every native $P_\beta$ exceeding $3/M$ gives a permitted finite configuration with at least that probability. Indeed fix maximizing shifts and a translate. There must be some $b\ne v$ with two distinct successful $a,a'$. For their output words $c,c'\in LC_0$ we have

~~~math
                \beta=\frac{c-c'}{(a-a')(b-v)} .
~~~

The numerator and denominator have nonzero reductions, since the inputs are distinct and the nonzero output difference lifts exactly. Therefore $\beta$ is a unit at the chosen prime of reduction. The translating parameter, determined by any one successful pair and output, also reduces. Use $\lambda$ equal to the inverse reduction of $\beta$ and reduce every successful pair. This proves the lower bound upon taking a sequence approaching the supremum in (2), since $\beta=1$ already gives $\exp(-o(S))$ there by (3). This finishes both theorems.

## What an integral bound would have to beat

Already the single multiplier $\beta=1$ gives a positive test without any arithmetic factor. Write $P_1^{\rm field}$ for the probability at scale one when separate translates are permitted as in the price estimate. We have $\Pi_1(L)\le P_1^{\rm field}(L)$. By [the discriminant bound (1)](the-price-of-multiplying-into-a-longer-word.md#the-estimate) for $P_1^{\rm field}$ and (3) here,

~~~math
      \ln I_L(1)\le -(Q+g_P-d\ln L)_+
                          +o\big(Q+(Q+g_P-d\ln L)_+\big),
                   \qquad g_P=\tfrac12\ln|\mathop{\mathrm{disc}}P|,
                   \quad 1\le L\le n .
~~~

For instance with $L=1$ a uniform lower bound $\ln I_1(1)\ge -(1-\epsilon)(Q+g_P)$ for some fixed $\epsilon>0$ on the selected configurations would exclude the vanishing-rate case. The [unconditional covering](combinatorial-coverings-for-products-of-binary-sums.md#the-consequence-at-the-original-prime-width) and (3) give $\ln I_1(1)\ge-d\ln(n/\sqrt d)-o(Q)$. Neither this lower bound nor the separation (2) gives the required improvement.

## Two positive operators without integration

One can test the required lower bound on the integral using the spectrum of either of two explicit real positive operators. The first acts on the input space and the second on the output space. Define

~~~math
       C_{\rm in}=\mathbb E\, M_U^* M_U,\qquad
       C_{\rm out}=\mathbb E\, M_U M_U^* .
~~~

Both are positive definite since $U$ is invertible almost surely in the real algebra. For either operator $C'$ we have, for any real $L>0$,

~~~math
              I_L(1)\ge \det(1+C'/L^2)^{-1/2}.                        \tag{9}
~~~

Indeed integrate first over $V'$, giving the mean of $`\det(1+M_U^*M_U/L^2)^{-1/2}`$. The two orders of multiplication have the same determinant. Use Jensen's inequality for the convex function minus log determinant and for the exponential.

Write $v_i=\alpha^i$, let $\omega_i$ be the Lewis weights at width $n$, and let $\lambda_k$ be those at width $2n$. Then

~~~math
 \begin{aligned}
       C_{\rm in}
          &=\frac1{2\pi}\sum_{i=0}^{n-1}
                          \frac{M_{v_i}^*M_{v_i}}{\omega_i},
       \\ C_{\rm out}
          &=\frac1{2\pi}\sum_{0\le i,j\lt n}
                     \frac{v_{i+j}\otimes v_{i+j}}{\omega_i\omega_j},
       \\ \mathop{\mathrm{tr}} C_{\rm in}
          &=\mathop{\mathrm{tr}} C_{\rm out}
            =\frac1{2\pi}\sum_{0\le i,j\lt n}
                        \frac{\lambda_{i+j}^2}{\omega_i\omega_j}
                 \le\frac{n^2}{2\pi}.
 \end{aligned}                                                        \tag{10}
~~~

A tensor $v\otimes v$ acts by $w\mapsto\langle v,w\rangle v$ in the given space. By the [Lewis identities](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word), $\sum_{i<n}(v_i\otimes v_i)/\omega_i$ is the identity on the input space. Thus $U$ has the law of a linear combination of $v_i/\sqrt{\omega_i}$ with independent real Gaussians of variance $1/(2\pi)$. Expanding the expectation gives the first line. Insert the identity between the two maps in the output operator to get the second. The output length of $v_{i+j}$ is $\lambda_{i+j}$. Both multiplication by $\alpha^i$ and by $\alpha^j$ contract from the input to the output metric, so $\lambda_{i+j}\le\min(\omega_i,\omega_j)$. This proves (10).

Put $R=Q+g_P$. Failure of uniform growth forces, along the selected sequence,

~~~math
   \boxed{\displaystyle
       R\le \tfrac12\min_{C'=C_{\rm in},C_{\rm out}}\ln\det(1+C')
                    +o(R)
          \le \tfrac d2\ln\left(1+\frac{n^2}{2\pi d}\right)+o(R) .}     \tag{11}
~~~

The first bound uses (9) at $L=1$ and the discriminant estimate just proved. The second uses concavity of the scalar logarithm. The test can ignore an explicit spectral tail. For either operator order its eigenvalues $\mu_1\ge\cdots\ge\mu_d$. For $1\le k\le d$,

~~~math
           2R\le k\ln\left(1+\frac{n^2}{2\pi k}\right)
                        +\sum_{i>k}\mu_i+o(R).
~~~

In particular if the sum beyond $k$ is $o(R)$ on a subsequence, then $k\ge(2-o(1))R/\ln n$. Indeed the first bound gives $k\gg R/\ln n$ and hence $\ln k=\ln n-O(\ln j)$ by the lower bound on $Q$ and $n=2^j$. Substituting back gives the assertion. The next calculation explains why this necessary tail condition alone has no arithmetic force.

## Which part of the spectral bound is automatic?

There is an independent lower bound for both determinants in (11) which holds for **arbitrary Euclidean metrics** on the input and output of coordinatewise multiplication. This distinction matters for attempts to prove the gap by estimating the tail. We give the exact formula, including a correction for correlations between the embeddings.

Let $F,G$ be the matrices of all $d$ embeddings in orthonormal real input and output bases, respectively, extended to complex coordinates. The conjugate embeddings are separate rows. Write

~~~math
      A_0=FF^*,\qquad B_0=GG^*,\qquad
      R_0=\ln\det A_0-\tfrac12\ln\det B_0,\qquad
      \mathcal A(H)=\ln\frac{\prod_i H_{ii}}{\det H}.
~~~

The functional $\mathcal A$ on positive definite matrices is nonnegative by Hadamard's inequality. In the power basis the absolute embedding determinant is $e^{g_P}$, so in our metrics

~~~math
          R_0=2D_n-D_{2n}+g_P=Q+g_P+o(Q).
~~~

For the entrywise product $\circ$ one has the exact identities

~~~math
 \begin{aligned}
      2\pi C_{\rm out}&=G^{-1}(A_0\circ A_0)(G^{-1})^*,
      \\ 2\pi C_{\rm in}&=F^*(\overline{A_0}\circ B_0^{-1})F .
 \end{aligned}                                                        \tag{12}
~~~

Indeed $`M_U=G^{-1}\mathop{\mathrm{diag}}(FU)F`$ and
$`\mathbb E[(FU)(FU)^*]=A_0/(2\pi)`$. The conjugation in the second line accounts for the order of the two factors.

If $H,J$ are positive definite, then
$\det(H\circ J)\ge\det H\prod_i J_{ii}$. To see this take Gram vectors $h_i,j_i$ and use the vectors $h_i\otimes j_i$. Their successive distances to the spans of their predecessors are at least the corresponding distances for $h_i$ times $`\|j_i\|`$, by projecting off the full tensor product of the preceding first span with the second space. Interchanging $H,J$ is allowed. Thus (12) gives

~~~math
 \begin{aligned}
    \tfrac12\ln\det(2\pi C_{\rm out})
          &\ge R_0+\tfrac12\mathcal A(A_0),
    \\ \tfrac12\ln\det(2\pi C_{\rm in})
          &\ge R_0+\tfrac12\max\{\mathcal A(A_0),\mathcal A(B_0^{-1})\}.
 \end{aligned}                                                        \tag{13}
~~~

In particular (11) up to $O(d)+o(Q)$ is already forced once the volume ratio $R_0$ is specified. A bare lower bound on the positive spectrum cannot distinguish the hypothetical sequence. The useful additional restriction from the actual power columns is obtained by keeping the exact trace from (10). Put

~~~math
         \chi=\frac1{n^2}\sum_{0\le i,j\lt n}
                      \frac{\lambda_{i+j}^2}{\omega_i\omega_j}
                          \in(0,1].
~~~

Applying arithmetic-geometric mean to the input determinant gives

~~~math
 \boxed{\displaystyle
  R_0+\tfrac12\max\{\mathcal A(A_0),\mathcal A(B_0^{-1})\}
               +\tfrac d2\ln(1/\chi)\le d\ln(n/\sqrt d).}           \tag{14}
~~~

There is no asymptotic error in (14). For example, if $d\ln(n/\sqrt d)=Q+g_P+o(Q)$, both correlation costs and $d\ln(1/\chi)$ must be $o(Q)$. The restriction simultaneously concerns the input Gram matrix and the **inverse** output Gram matrix.

## A direct obstruction to a purely real integral argument

Even the leading integral upper bound at scale one has a real-variable proof. For arbitrary metrics as in (12), let $N(v)=\prod_\sigma \sigma v$ on the real embedding algebra and put $D=R_0+\ln|N(\beta)|-d\ln L$. Then for every $0<t<1$,

~~~math
       \ln I_L(\beta)\le -t D+d\ln\left(\frac{C}{1-t}\right)          \tag{15}
~~~

with an absolute $C$. In the integrated determinant formula the product of all singular values of $M_{\beta U}/L$ is
$`|\det F|\,|N(\beta)N(U)|/(L^d|\det G|)`$. Since $\sqrt{1+s^2}\ge s^t$ for $s\ge0$, it remains to show

~~~math
             \mathbb E |N(U)|^{-t}
                 \le |\det F|^{-t}\left(\frac{C}{1-t}\right)^d .
~~~

Replace each complex pair by its real and imaginary parts. The resulting real matrix has absolute determinant $2^{-r_2}|\det F|$ for $r_2$ pairs. For a complex coordinate with parts $a,b$, $|a+ib|^2\ge2|ab|$, canceling the factor from this basis change. Orthogonally triangularize the real rows by Gram–Schmidt. Conditional on preceding coordinates, the next linear form is a translated one-dimensional Gaussian scaled by the next diagonal length. Its negative moment of order $t$ is bounded by that length to the power $-t$ times $C/(1-t)$, uniformly in the translation, by splitting the normalized integral at absolute value one. Integrating in reverse order proves the moment estimate and (15).

For $D>2d$ take $t=1-d/D$ and otherwise use $I_L(\beta)\le1$. Hence

~~~math
        \ln I_L(\beta)\le -D_+
                        +O\big(d\ln(2+D_+/d)\big).
~~~

This recovers the scale-one obstruction for $\beta=1$ directly. Proving a stronger lower bound from the size of the real spaces and their volumes alone is therefore impossible. A proof along these lines would have to use additional conditions on the multiplication and the metrics coming from a minimizing integral polynomial. Excluding those polynomials remains open.
