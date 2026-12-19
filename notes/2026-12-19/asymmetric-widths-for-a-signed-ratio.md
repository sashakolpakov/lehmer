# Asymmetric widths for a signed ratio

At a selected prime with $n^2$ bits, allow the numerator of a ratio to use **all $n^2$ sites**. The length of the denominator alone still obstructs a solution. For example, in the small-rate case, with $d$ the selected degree and $H$ the log measure of the selected lift, each of these two requirements forces $cH\ge(1/4-o(1))d\ln n$.

1. There is one nonzero equality $U(x)=n^3 V(x)$ with signed digits and $\deg U<n^2$, $\deg V<c$.
2. At the original scalar $n$ there are at least $n^{3d/4}$ distinct common values $U(x)=nV(x)$ with the same widths.

In the first test the lower coefficient increases to $1/2$ if the numerator uses at most $n$ of the $n^2$ sites. In the second test the same $1/4$ bound then needs only $n^{d/2}$ distinct values. At widths bounded by $d$ times a fixed power of $\ln n$, $n^{\eta d}$ values force $cH\ge(\eta-o(1))d\ln n$ for every fixed $\eta>0$.

The proof tracks the expanding conjugates and gives a determinant formula for the additive energy at two different widths in the regular range of the [ratio count](the-ratio-count-at-a-decrease-of-the-selection-score.md).

## How much can a longer numerator help?

For a nontorsion algebraic unit $\alpha$ of degree $d$ let $H$ denote its log Mahler measure, $O=\mathbb Z[\alpha]$ and $P$ its minimal polynomial. In the power basis let $V_w$ be the matrix of the columns of $\alpha^i$ for $0\le i<w$, and for $w\ge d$ put

~~~math
         G_w=V_w V_w^{\mathsf T},\qquad J_w=\tfrac12\ln\det G_w .
~~~

Take widths $b\ge c\ge1$ and a positive integer $m$. Let $U,V$ be integer polynomials of degrees below $b,c$ respectively with

~~~math
                      \sum_i U_i^2\le R_U,\qquad
                      \sum_i V_i^2\le R_V .
~~~

Write $C$ for the set of **distinct** common values $U(\alpha)=m V(\alpha)$. Use $R_U,R_V>0$ with $M=m\sqrt{R_V/R_U}\ge1$. Define

~~~math
   \mathcal R(g,M)=
         \sum_{P(z)=0}\min\{g\ln^+|z|,\ln M\},\qquad
   \mathcal L(u,v,M)=
         J_u+J_v-\tfrac12\ln\det(G_u+M^2G_v)
                               \quad(u\ge v\ge d).
~~~

**Theorem 1.** We have the upper bound

~~~math
     \ln |C|\le
       \left(\mathcal L(b+2d,c+2d,M)+
                   \frac d2\ln\frac{2R_V}{d}\right)_++O(d).           \tag{1}
~~~

If there is even one nonzero value, for every integer $t\ge d$,

~~~math
            0\le \mathcal L(b+t,c+t,M)-J_t+
                              \frac d2\ln\frac{2tR_V}{d}.             \tag{2}
~~~

In both inequalities we can use

~~~math
       \boxed{\displaystyle
        \mathcal L(u,v,M)
             \le J_u-(u-v)H-d\ln M+\mathcal R(u-v,M) .}              \tag{3}
~~~

For a reciprocal polynomial we also have

~~~math
       \boxed{\displaystyle
         \mathcal L(u,v,M)
              \le \frac{J_u+J_v-(u-v)H-d\ln M}{2}.}                  \tag{4}
~~~

For fixed shift excess, the credit in (3) from lengthening the numerator is at most $r\ln M$ if $r$ roots are outside the unit circle. Estimate (4) splits the shift excess between the two widths, which matters when the numerator is much longer.

### The radial estimate

Let $\lambda_1\ge\cdots\ge\lambda_d\ge0$ be half the logarithms of the eigenvalues of $G_v^{-1/2}G_uG_v^{-1/2}$. For any $k$ outside roots $z_i$ let $B$ consist of their evaluation rows in the power basis. Thus $`B G_w B^*`$ is the Gram matrix on the first $w$ powers evaluated at these roots. Reversing the columns shows

~~~math
       \det(B G_w B^*)=\prod_{i=1}^k |z_i|^{2(w-1)}\det K_w ,
~~~

where $K_w$ is the corresponding row Gram matrix at $1/z_i$. Since $K_u\succeq K_v\succ0$, we get

~~~math
       \sum_{i=1}^k\lambda_i
             \ge \tfrac12\ln\frac{\det(BG_uB^*)}{\det(BG_vB^*)}
             \ge (u-v)\sum_{i=1}^k\ln|z_i| .
~~~

The first inequality is the bound for a compression by the largest $k$ eigenvalues, using the orthonormal rows of $`(BG_vB^*)^{-1/2}B G_v^{1/2}`$. Choose all roots with $(u-v)\ln|z|>\ln M$, allowing the empty set. Then

~~~math
 \begin{aligned}
  J_v-\mathcal L(u,v,M)
     &=\tfrac12\sum_{i=1}^d\ln(1+M^2 e^{-2\lambda_i})
     \\ &\ge d\ln M-\sum_{i=1}^d\lambda_i+
                            \sum_{i=1}^d(\lambda_i-\ln M)_+
     \\ &\ge d\ln M-\mathcal R(u-v,M)
                -\big(J_u-J_v-(u-v)H\big).
 \end{aligned}
~~~

This proves (3). The last parenthesis is the change in the shift excess.

### Reflection about the short interval

Use power columns on the two intervals $[0,u)$ and $[v-u,v)$ with common interval $[0,v)$. Denote their respective Gram matrices by $A,B$ and that of the common interval by $G=G_v$. The first two are interchanged and the third preserved by congruence under the linear map $z\mapsto\alpha^{v-1}\bar z$ on $O$, where the bar denotes the field automorphism $\alpha\mapsto\alpha^{-1}$. This map is unimodular by reciprocity and the unit property. Thus $\det(A+M^2G)=\det(B+M^2G)$.

For positive definite $Z$ and positive semidefinite $A,B$,

~~~math
    \ln\det(Z+A)+\ln\det(Z+B)
         \ge \ln\det Z+\ln\det(Z+A+B).
~~~

Indeed the derivative of $\ln\det(Z+tA)$ in $t$ decreases when $B$ is added to $Z$, by the inverse matrix order. Use $Z=M^2G$. The last matrix dominates the Gram matrix of the union, whose determinant is $\det G_{2u-v}$ by translation. Hence

~~~math
   \tfrac12\ln\det(G_u+M^2G_v)
                     \ge \tfrac12(J_v+d\ln M+J_{2u-v}).
~~~

The radial compression for all outside roots gives $J_{2u-v}\ge J_u+(u-v)H$ since every $\lambda_i$ is nonnegative. Substitution proves (4).

### Counting and one nonzero value

In the metric of squared matrix

~~~math
          B_i=G_{c+i}^{-1}+M^2 G_{b+i}^{-1}
~~~

the negative log covolume of $O$ is $\mathcal L(b+i,c+i,M)$ by taking determinants. Use these metrics for $d\le i\le 2d$, padding both polynomials at the right by zeros. Both the identity and multiplication by $\alpha$ contract from one metric to the next, since the longer column matrices contain the original and shifted columns. By least squares the element $V(\alpha)$ at a solution has squared norm at most $R_V+M^2 R_U/m^2=2R_V$ initially. Apply the [varying norm rank estimate (3)](a-determinant-price-for-signed-representations-at-every-start.md#a-rank-estimate-for-varying-norms). This proves (1).

For a nonzero witness let $N$ be the matrix of multiplication by $V(\alpha)$. Then $N V_t=V_{c+t} C_V$ and $m N V_t=V_{b+t} C_U$ with columns of $C_V,C_U$ the shifted coefficient vectors. Since $G_w^{-1/2}V_w$ has orthonormal rows,

~~~math
      \|B_t^{1/2} N G_t^{1/2}\|_{\rm F}^2
        =\|B_t^{1/2} N V_t\|_{\rm F}^2
        \le t(R_V+M^2 R_U/m^2)=2tR_V .
~~~

The determinant of $N$ is a nonzero integer. Apply the arithmetic-geometric mean inequality to the squared singular values to get (2).

## The entire original prime width

Use the [degree-priced selection](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) at every sufficiently large $j$. Thus $n=2^j$, the selected prime $p$ has $n^2$ bits, $x$ is the selected multiplier and $d$ is its selected degree. Put $Y=d\ln n$. For a width $w$ let $A_w$ denote the binary sums starting at one and $D_w=A_w-A_w$. We will specify whether the readings are at $x$ or the lifted unit $\alpha$. Use

~~~math
       t_j=2\ln(2n),\qquad f_j=\frac{\ln|A_n(x)|+t_j d}{n},\qquad
       u_j=\frac{t_j d}{n f_j}.
~~~

Suppose $f_j\to0$. By the [selection and lifting estimates](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling) we have $d\le n$, $H\to0$, $H\le f_j$ eventually and $H\gg j^{-3}$ by the [degree bound](the-ratio-count-at-a-decrease-of-the-selection-score.md#proof). The minimal polynomial is reciprocal eventually. For completeness, if it were nonreciprocal, the quotient of $P$ by its reversal, normalized to constant coefficient one, would have a first nonconstant Taylor coefficient of absolute value at least one by integrality. This quotient is a ratio of two finite Blaschke products with constant coefficients both $e^{-H}$ after cancellation of the common unit-circle factors and adjustment of phases. Indeed each zero inside the disk contributes the factor $(T-z)/(1-\bar zT)$ and each pole gives its inverse, and the products of the respective interior moduli equal $e^{-H}$ by the unit property. At the first differing coefficient the difference therefore has magnitude at least $e^{-H}$, contradicting the bound $2\sqrt{1-e^{-2H}}$ from Parseval for small $H$.

Let $a\in[1,2]$, let $m$ be an integer with $1\le\gamma=\ln m/\ln n\le 4$, and take $1\le c\le n$. The numerator $U$ may use all $n^2$ sites, subject only to $\sum U_i^2\le n^a$. The denominator $V$ uses signed digits on the first $c$ sites. Write $C_x$ for the set of distinct common values $U(x)=m V(x)$.

**Theorem 2.** Uniformly in the data, including ties,

~~~math
 \begin{aligned}
    \ln|C_x|&\le
       \left(cH+\frac{2+a-2\gamma}{4}Y\right)_++o(Y),
            && c\le d j^9,
    \\ C_x\ne\{0\}&\quad\Longrightarrow\quad
            cH\ge\left(\frac{2\gamma-a-3}{4}-o(1)\right)Y .
 \end{aligned}                                                        \tag{5}
~~~

The first estimate implies the many-value assertions in the introduction since $c>d j^9$ implies $cH/Y\to\infty$.

All tested equalities and distinctions transfer exactly. Every nonzero native difference involved has log absolute norm at most

~~~math
                 d\ln(4mn^2)+n^2 H<\ln p
~~~

by Cauchy-Schwarz on the coefficients. The same bound applies in comparing two outputs. Any spurious zero after reduction would make this nonzero integral norm divisible by $p$.

For $w\ge d$ we use

~~~math
 (w-d)H\le J_w=(w-d)H+E_P(w-d)
                         \le (w-1)H+\tfrac d2\ln w .                 \tag{6}
~~~

Here $E_P(l)$ is the log volume of $l$ consecutive coefficient shifts of $P$ minus $lH$. The identity and upper bound are [the remainder determinant and embedding estimate (4)](the-ratio-count-at-a-decrease-of-the-selection-score.md#proof). This excess is concave on the integers with $E_P(0)=0$, since each new orthogonalization distance cannot increase when the preceding shifts are included. The distances are at least $e^H$ by Jensen and Parseval on the monic residuals.

For the first assertion put $b=n^2$, $R_U=n^a$ and $R_V=c$ in (1), (4). The effective scalar $M\ge1$. By (6),

~~~math
    \ln |C_x|
        \le\left((c+2d)H+
           \frac d4\ln\frac{4(b+2d)(c+2d)R_U R_V}{d^2m^2}
             \right)_++O(d).
~~~

Since $c\le d j^9$, this proves the first estimate.

For the second assertion we may also assume $c\le d j^9$. Increase $R_V$ to $n$ and set $t=d j^{10}$. Then

~~~math
             J_{c+t}-J_t\le cH+O(d),\qquad
             J_{b+t}-J_t\le bH+Y+O(d).
~~~

In the first bound concavity limits the change of the excess to $c E_P(t-d)/(t-d)=O(d)$ by (6). The second follows directly from (6). Combining (2) and (4) yields

~~~math
       0\le cH+\tfrac12 Y-\tfrac d2\ln M
                            +\tfrac d2\ln(2tn/d)+O(d).
~~~

Use $\ln M=(\gamma+(1-a)/2)\ln n$ to finish (5).

Using (3) in place of (4) gives another bound for one witness. If $r$ roots lie outside the circle then

~~~math
      cH\ge \left(\gamma-1-\tfrac a2
                 -(\gamma+(1-a)/2)\frac rd-o(1)\right)Y .
~~~

Indeed the first excess term now costs at most $Y+O(d)$ and the radial term at most $r\ln M$. For $r=o(d)$ and a numerator using at most $n$ signed sites, the scalar $n^2$ already forces $cH\ge(1/2-o(1))Y$ even over the full prime width.

### Numerators on the scale of the degree

Take any fixed $K\ge1$ and signed digits on both sides with $1\le c\le b\le d j^K$. Now (1)–(3) give

~~~math
 \begin{aligned}
     \ln|D_b(x)\cap mD_c(x)|
       &\le \left(cH+\tfrac d2\ln d-d\ln m+
                               \mathcal R(b-c,m)\right)_++o(Y),
     \\ D_b(x)\cap mD_c(x)\ne\{0\}
       &\quad\Longrightarrow\quad
               cH\ge d\ln m-\tfrac d2\ln d-\mathcal R(b-c,m)-o(Y).
 \end{aligned}                                                        \tag{7}
~~~

Indeed use $R_U=R_V=d j^K$, rounding up if necessary. In the first bound use (6) at $b+2d$. In the second use $t=\lceil d j^{K+1}\rceil$ so $J_{b+t}-J_t\le bH+O_K(d)$ as before. All these widths stay below $n^2$ for large $j$.

For $m=n$, reciprocity gives $\mathcal R(b-c,n)\le Y/2$, so $n^{\eta d}$ common values require $cH\ge(\eta-o(1))Y$ for every fixed $\eta>0$. With $o(d)$ expanding conjugates we have $\mathcal R(b-c,n)=o(Y)$, and even a single nonzero common value requires $cH\ge(1/2-o(1))Y$.

### A consequence for the widths in the series

At each index take either test in the introduction and call $r_j$ its least successful denominator width, using $n$ if there is no success through $n$. One may also use either sparse variant. The series $\sum_{j\in K_0} r_j/n_j$ converges exactly under uniform exponential growth at the original prime bit length, where $K_0$ consists of the [first doublings](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). One may sum over all sufficiently large indices instead.

Indeed under failure (5) gives $r_j/n_j\gg u_j$ also with the cap, so the series diverges. Under uniform growth, $\sum_j u_j<\infty$ and eventually $H\ge f_j/2$ by the power basis bound. Both tests already succeed at $w=\lceil 100Y/H\rceil\le n$ using equal signed widths. In fact the [pair map argument for (8)](the-ratio-count-at-a-decrease-of-the-selection-score.md#an-exponential-number-of-values-at-the-original-ratio) gives

~~~math
          \ln|D_w(x)\cap mD_w(x)|
                    \ge 0.08 wH-d\ln m-d\ln(5w).
~~~

Here one uses the log binary support lower bound $0.54wH$ and packs the image of $(u,v)\mapsto u-mv$ on two copies of the binary support at the native unit. The selected lift agrees on binary readings through $n$. The estimate suffices for both $m=n$ and $m=n^3$. Since $w/n\ll u_j$, the series converges in this case. Its unconditional convergence remains open.

## Additive energy at the two widths

Return to $f_j\to0$. Use signed digits, $d\le c\le b\le d j^K$ with fixed $K$, and suppose

~~~math
    J_w=\ln|A_w(x)|+o(Y),\qquad J_{w+2d}-J_w=o(Y)
                                 \qquad(w=b,c).                      \tag{8}
~~~

Let $X,Z$ be independent uniform draws from the sets of distinct binary readings $A_b(x),A_c(x)$, with $X',Z'$ independent copies. Put $L=\mathcal L(b,c,m)$. Then

~~~math
 \boxed{\begin{aligned}
   \ln|D_b(x)\cap mD_c(x)|&=L_++o(Y),
   \\ -\ln\Pr(X+mZ=X'+mZ')&=J_b+J_c-L_++o(Y),
   \\ \ln|A_b(x)+mA_c(x)|&=J_b+J_c-L_++o(Y).
 \end{aligned}}                                                       \tag{9}
~~~

In particular (7) bounds the extent to which this energy can increase when just one of the two widths increases.

Indeed in (1) take $R_U=R_V=b$. By (8) and monotonicity of the summed Gram matrix, the result is at most $L_++o(Y)$. Each fiber of $(X,Z)\mapsto X+mZ$ has cardinality at most the signed intersection by subtracting one pair, using invertibility of $m$. Conversely the image at the native unit lies in the ellipsoid with matrix $(G_b+m^2G_c)^{-1}$ and radius $\sqrt{b+c}$. Add disjoint half-open unit cells, each contained after translation to the origin in the radius $\sqrt d$ ellipsoid since $G_b\succeq I$. The Euclidean ball bound on volume then gives log size at most

~~~math
         \tfrac12\ln\det(G_b+m^2G_c)+O(d\ln(2+b/d))
                       =J_b+J_c-L+o(Y).
~~~

The trivial product bound is $J_b+J_c+o(Y)$. Comparing these upper bounds with the fiber bound proves the first and third lines of (9). The collision probability lies between the reciprocal image size and the largest fiber divided by the input size. This proves the second line.

For example (8) holds when $\rho_j=f_{j+\lceil 8\log_2 j\rceil}/f_j\to1$ and $cH\ge(1/2+\epsilon)Y$ with fixed $\epsilon>0$. The second part of (8) follows by concavity in (6). If $\ln d<\sqrt j$, then (6) and the [small-measure binary lower bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) give the first part by $d\ln w=o(Y)$ and the same ellipsoid upper bound for one word. Otherwise $w\le d(\ln d)^{2K}$ and $w/(d\ln d)\to\infty$. The [determinant support estimate (1)](the-determinant-at-the-onset-of-many-signed-ratios.md#statement) applies since the selected unit [preserves degree at all powers](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree). Its loss $(E_P(w)-wg)_+$ vanishes eventually by (6) and the [score comparison (3)](the-ratio-count-at-a-decrease-of-the-selection-score.md#proof), which gives $g/H\ge1-o(1)$. The change from $wH+E_P(w)$ to $J_w$ costs $o(Y)$ by (6) and concavity. This verifies (8) throughout this range.

In this example suppose also $r=o(d)$ and $b/c=O(1)$. Then

~~~math
          \ln|D_b(x)\cap mD_c(x)|=(J_c-d\ln m)_++o(Y).
~~~

Indeed $J_b-J_c-(b-c)H=o(Y)$ by the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since the excesses are $O(Y)$ and $c/d\to\infty$. Thus (3) bounds $L$ above by $J_c-d\ln m+o(Y)$. The inclusion $G_c\preceq G_b$ gives $L\ge J_c-(d/2)\ln(1+m^2)$. Apply (9). This includes Salem units and shows that increasing just the numerator width by any constant factor has no leading effect on the log count in this range.
