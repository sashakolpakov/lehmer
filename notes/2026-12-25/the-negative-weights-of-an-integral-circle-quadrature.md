# The negative weights of an integral circle quadrature

## A fixed positive gap from the circle roots

Let $P$ be the monic reciprocal minimal polynomial of a nontorsion unit of degree $d$. Put $H=\ln M(P)$, let $b$ be the number of roots off the unit circle, and put $D=d+1=2N-1$. For either sign $\epsilon$ write

~~~math
    Q=(1+\epsilon X)P=A+\epsilon X^N A^*,\qquad
    \deg A\lt N,\qquad A^*=X^{N-1}A(1/X).
~~~

Thus $A$ is simply the lower half of $Q$. All roots $z$ of $Q$ are simple. Define

~~~math
   w_z=-\frac{A(z)}{zQ'(z)},\qquad
   W_\epsilon=\sum_{\substack{Q(z)=0,\ |z|=1\\w_z<0}}
                                  \ln(1+4D|w_z|).
~~~

The weights on the circle are real. The extra root $-\epsilon$ is included in $W_\epsilon$. Write $W^\circ_\epsilon$ for the sum with this one root omitted. There is no bound on the coefficients of $P$.

**Theorem.** Put $c_0=\ln(5/4)/8$. For $H\le1$ and **each** sign,

~~~math
       \boxed{\displaystyle
             c_0D\le W^\circ_\epsilon+2DH+16 (b+1)\sqrt D\ln(2D)}               \tag{1}
~~~

In particular, along any sequence with $b=o(\sqrt D/\ln(2D))$ and $\min_\epsilon W^\circ_\epsilon\le c_0D/2$ one has $\liminf H\ge c_0/4$ as $D\to\infty$. This includes Salem polynomials, with $b=2$, subject to the weight condition. The estimate needs no lower bound on distances between roots.

Charging all the off-circle roots individually gives a second estimate.

~~~math
        \boxed{\displaystyle
         c_0 D\le W_\epsilon+4DH+
               \sum_{Q(z)=0,\ |z|\ne1}\ln(1+4D|w_z|).}             \tag{2}
~~~

For a circle root with $A(z)\ne0$, let $v_z$ be the derivative in $\theta$ of the argument of
$`\epsilon X^N A^*(X)/A(X)`$ at $X=e^{i\theta}=z$. The quotient has modulus one there, and differentiating $Q/A$ gives $w_z=1/v_z$. Thus the test counts the crossings of $-1$ in the decreasing direction with an explicit penalty for small speed. At $A(z)=0$ the weight is zero.

For example, suppose $H\to0$ and $b=o(\sqrt D/\ln(2D))$. With $r$ negative weights among the circle roots of $P$, (1) implies $r>0$ eventually and

~~~math
        \max_{P(z)=0,\ w_z<0,\ |z|=1}D|w_z|
                 \ge \frac{\exp((c_0-o(1))D/r)-1}{4}.              \tag{3}
~~~

For either sign, polynomially bounded weights force at least a constant times $D/\ln D$ negative ones. If their magnitudes are at most $K/D$ for fixed $K$, a positive fraction must be negative. This complements the [test counting exterior roots of the half polynomial](../../research/lehmer-mahler-measure/periods-and-exterior-roots-of-reciprocal-end-blocks.md). No sparsity of the half polynomial is assumed.

## An integer moment matrix

Consider the rational function

~~~math
   f(X)=\frac{2A(X)}{Q(X)}-1
         =\sum_{Q(z)=0}w_z\frac{z+X}{z-X}
         =1+2\sum_{j\ge1}s_j X^j .
~~~

Indeed $f(1/X)=-f(X)$, the residues agree and the difference from the partial fractions is a constant. Evaluating at zero and infinity shows that it vanishes and $\sum w_z=1$. Inversion pairs weights equally and complex conjugation conjugates weights. This proves reality on the circle. The moments $s_j=\sum_z w_z z^{-j}$ are integers by formal division, and are zero for $0<j<N$. Set $s_0=1$ and $s_{-j}=s_j$. The first nonzero positive index $t$ is at most $D$ since $`A-Q=-\epsilon X^N A^*`$.

Put $L=2D$, and form the real symmetric matrix $M=(s_{i-j})_{0\le i,j<L}$. For **any** positive semidefinite $R$ such that $M+R$ is positive semidefinite we claim

~~~math
               \boxed{\ln\det(I+2R)\ge c_0 D.}                       \tag{4}
~~~

Write $K=M+2R$. Since $-K\le M\le K$, for any matrices $U,V$ with the same number of columns,

~~~math
      |\det(U^* M V)|^2\le\det(U^* K U)\det(V^* K V).               \tag{5}
~~~

Indeed $M$ factors through a contraction between two copies of $K^{1/2}$ on the range of $K$, and taking exterior powers proves (5).

Use the two consecutive intervals of length $t$ starting at zero and $t$. Each diagonal block of $M$ is the identity. The cross block $B$ has entries $s_{t+j-i}$ for $0\le i,j<t$, so it is upper triangular with diagonal $u=s_t$. Apply (5) to left and right orthonormal singular frames of $B$ for the singular values above one, placed on the respective intervals. Each determinant on the right is at most $\det(I+2R)$ by compression. Hence

~~~math
             \prod_i\max(1,\sigma_i(B))\le\det(I+2R).               \tag{6}
~~~

For $|u|\ge2$ the determinant of $B$ proves (4). Otherwise $u=\pm1$. Put $a=\deg A$. Then $t=D-a\ge N$ and
$Q=A+\epsilon X^t A^\natural$ with $A^\natural=X^a A(1/X)$. We have $u=-\epsilon A^\natural(0)$. The polynomial

~~~math
                  A^\natural-A^\natural(0)A
~~~

is nonzero, since otherwise $Q$ would be $A$ times a binomial with only torsion roots, impossible because $P$ has degree greater than $a$. It is symmetric or antisymmetric in degree $a$ since $A^\natural(0)=\pm1$. Its first nonzero coefficient therefore has index $1\le j\le a/2<t/2$. Since $s_{t+i}$ for $0\le i<t$ is the coefficient of $X^i$ in $-\epsilon A^\natural/A$, the first nonzero superdiagonal of $B$ has offset $j$ and integer entry $v=s_{t+j}\ne0$.

Apply Gram–Schmidt to the columns of the vertical stack of $I$ and $B$ in order. Column $i$ has two new coordinates $1,u$ giving squared distance at least two. For $i\ge j$, on the two coordinates indexed by $i-j$ the previous columns span just the line $(1,u)$, whereas the current column has entries $(0,v)$. This adds at least $1/2$ to the squared distance. Therefore

~~~math
     2^t(5/4)^{t-j}\le\det(I+B^*B)
                  \le 2^t\prod_i\max(1,\sigma_i(B))^2 .
~~~

Use (6) and $t\ge D/2$.

## Separating the circle from the other roots

Write $a(z)=(z^{-i})_{0\le i<L}$ as a column vector. Each circle root contributes $`w_z a(z)a(z)^*`$ to $M$. Let $R_0$ be the sum of these rank-one matrices with coefficient $|w_z|$ over the negative circle weights. Then

~~~math
           \ln\det(I+2R_0)\le W_\epsilon
~~~

by adding the rank-one terms one at a time and using $`\|a(z)\|^2=L`$. The off-circle contribution is Hermitian of rank at most $b$. Each pair $z,1/\bar z$ with $|z|>1$ contributes
$`w_z a(z)a(1/\bar z)^*`$ and its adjoint. A positive correction is obtained by adding

~~~math
       |w_z|\left(
          \frac{\|a(1/\bar z)\|}{\|a(z)\|}a(z)a(z)^*
          +\frac{\|a(z)\|}{\|a(1/\bar z)\|}a(1/\bar z)a(1/\bar z)^*
               \right).
~~~

Each summand has trace at most $L|w_z||z|^{L-1}$. Adding these to $R_0$ in (4) proves (2), since $\sum_{|z|>1}\ln|z|=H$.

To avoid the off-circle weights altogether, let $\mu_i$ be the eigenvalues of the negative part of $M$ in decreasing order, padded with zeros. Omit the possible term at $-\epsilon$ from $R_0$ to form $R_1$. Put $l=b+1$. The off-circle poles and the extra pole together have rank at most $l$. By rank interlacing, $\mu_{l+i}\le\lambda_i(R_1)$ for $1\le i\le L-l$, with eigenvalues also decreasing. Apply (4) with $R$ equal to the negative part. Since $\ln\det(I+2R_1)\le W^\circ_\epsilon$, it remains to bound

~~~math
              \sum_{i\le l}\ln(1+2\mu_i).                            \tag{7}
~~~

### Bounding the first singular values together

For a series $g$ regular at zero let $T(g)$ denote its lower triangular multiplication matrix modulo $X^L$ in the monomial basis. Then $`M=(T(f)+T(f)^*)/2`$, so $\mu_i\le\sigma_i(T(f))$ by the min–max principle on the negative eigenspaces. For
$B_0(X)=\prod_{|z|<1}(X-z)/(1-\bar zX)$ we have
$`\|T(B_0)\|\le1`$ by circle Parseval and $|\det T(B_0)|=e^{-LH}$. Since $T(B_0 f)=T(B_0)T(f)$, exterior powers give, for $0\le j\le l$,

~~~math
          \prod_{i=1}^j \sigma_i(T(f))
                         \le e^{LH}\max(1,\|T(B_0 f)\|)^l .           \tag{8}
~~~

Indeed the product of any number of leading singular values of $T(B_0)^{-1}$ is at most its determinant in absolute value. Taking $j$ to count those above one among the first $l$ singular values of $T(f)$ bounds (7) by $`l\ln3+LH+l\ln^+\|T(B_0 f)\|`$.

We include the needed estimate on the last factor. Map each root $z$ to $a_z=1/z$ for $|z|\ge1$ and to $\bar z$ otherwise. Then
$|Q(X)/B_0(X)|=e^H\prod_z|1-a_z X|$.
The elementary inequality

~~~math
    |1-a_z\overline{a_w}|
       \ge\frac{|z-w|}{\max(1,|z|)\max(1,|w|)}
~~~

is an equality for roots on opposite sides of the circle. On the same side it follows from $|1-u\bar v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)$. With $r=1-1/D$, use $|1-rv|\ge\sqrt r|1-v|$ for $|v|\le1$. Since $Q$ has nonzero integral discriminant and leading coefficient of magnitude one,

~~~math
   \sum_{k\ge1}\frac{r^k}k\left|\sum_z a_z^k\right|^2
      =-\sum_{z,w}\ln|1-r a_z\overline{a_w}|
      \le D\ln D-\tfrac12D(D-1)\ln r+2(D-1)H .
~~~

For $|X|=r$, Cauchy–Schwarz in the logarithm series now gives
$|\ln|Q(X)/B_0(X)|-H|\ll\sqrt D\ln(2D)$
when $H\le1$. On the unit circle, use $|1-v|\le r^{-1/2}|1-rv|$ on every factor to get the same upper estimate with an added $O(1)$ for $\ln|Q|$. Hence all coefficients of $A$ have absolute value at most $\exp(O(\sqrt D\ln(2D)))$. On the radius $r$ we can bound
$B_0 f=2A/(Q/B_0)-B_0$ by the same exponential. This function is analytic inside the disk. Cauchy's coefficient bound through order $L-1$ costs at most $r^{-L}=O(1)$, giving

~~~math
                     \ln^+\|T(B_0 f)\|\ll\sqrt D\ln(2D).
~~~

For explicit constants, the energy above is at most $4D\ln D$ for $D\ge3$. The Cauchy–Schwarz bound is then $2\sqrt D\ln D$. In particular $`\ln\|Q\|_\infty\le2+2\sqrt D\ln D`$ on the unit circle. Bounding $A$ by $D$ times this supremum and using $r^{-L}\le e^3$ gives

~~~math
   \ln 3+\ln^+\|T(B_0 f)\|
      \le \ln 3+\ln L+3+\ln(3D)+2+4\sqrt D\ln D
      \le16\sqrt D\ln(2D).
~~~

Combining (7)–(8) proves (1). No separation of individual poles was used.

### Discarding the largest contributions

There is a useful joint version of both bounds. Let $\mathcal B$ consist of all off-circle roots of $Q$ and all circle roots with negative weight. Omit **any** $l$ of these roots, in a set $J$ closed under $z\mapsto1/\bar z$. For $H\le1$,

~~~math
       c_0 D\le \sum_{z\in\mathcal B\setminus J}\ln(1+4D|w_z|)
                     +6DH+16l\sqrt D\ln(2D).
~~~

Indeed the omitted matrix has rank at most $l$. For the rest, the correction used for (2) has log determinant cost at most the displayed sum plus $4DH$. By rank interlacing this pays for all but the first $l$ negative eigenvalues in absolute value. Equations (7)–(8) bound their remaining cost by $2DH+16l\sqrt D\ln(2D)$. In particular, a few poles with individually enormous weights cannot by themselves supply the required product.

## One test selected by binary coincidences in the prime cycle

Fix $0<\eta<c_0$. Take an odd prime $p$, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$. For **ordered pairs** of distinct binary words $u,v$ of length $n$ with the same sum at $x$, factor the polynomial

~~~math
                       \sum_{j=0}^{n-1}(u_j-v_j)X^j
~~~

over the integers. Give one vote to each different monic irreducible factor vanishing at $x$ modulo $p$, ignoring multiplicities. Choose any factor $P$ with the most votes. This choice uses no algebraic heights or root locations.

**Prime criterion.** Accept the input if the list is empty or the winner is cyclotomic or nonreciprocal. For a reciprocal nontorsion winner accept if for **at least one** sign there is a set $J\subseteq\mathcal B$ closed under $z\mapsto1/\bar z$ such that

~~~math
       |J|\le\frac{\eta\sqrt D}{32\ln(2D)},\qquad
       \sum_{z\in\mathcal B\setminus J}\ln(1+4D|w_z|)\le(c_0-\eta)D .
~~~

The empty omission is allowed. For a Salem winner of sufficiently large degree one may omit both real roots and the extra root if it has negative weight. Only the original circle roots then enter the sum.

For some $c(\eta)>0$, at every accepted input with sufficiently large $p$,

~~~math
      \boxed{\displaystyle
        -\ln\max_y\Pr\left\{\sum_{i=0}^{n-1}\xi_i x^i=y\right\}
              \ge c(\eta)n,\qquad
        \left|\sum_{i=0}^{n-1}\{0,x^i\}\right|\ge e^{c(\eta)n},}      \tag{9}
~~~

where the bits are independent and fair. This is a finite selection rule with potentially exponential work.

To prove this, suppose a sequence has prime negative log peak $E=o(n)$. For a marked factor $U$ let $\mu_U$ be the law of the same word at a complex root of $U$. All such roots are units since the word differences have extreme nonzero coefficients $\pm1$. Crucially the number of votes is **exactly**

~~~math
                  4^n\sum_y\mu_U(y)^2-2^n .
~~~

Every equality at the root is divisibility by $U$, so automatically holds at $x$, and the subtraction removes identical words. The [lift with the observed atom](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) supplies a marked factor $U$ with $\max\mu_U\ge e^{-2E}$. In particular it receives votes, since $e^{-4E}>2^{-n}$ eventually. Thus for **every** winner $P$,

~~~math
               \max\mu_P\ \ge\ \sum_y\mu_P(y)^2\ \ge\ e^{-4E}.
~~~

A cyclotomic winner has root order at least the order of $x$, hence at least $n$. This contradicts the [uniform cyclotomic prefix estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) applied to a sufficiently short fixed fraction of the word, conditioning on the rest. The [native atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) forces $H\to0$.

For clarity, nonreciprocity alone precludes this last limit. If $`P^*`$ is not proportional to $P$, the multiplication matrix of $`P^*/P`$ modulo $X^{2d}$ has diagonal $\pm1$ and first nonzero subdiagonal at offset at most $d$. By the Gram–Schmidt bound following (6) above applied to its transpose, the product of its singular values above one is at least $(5/4)^{d/2}$. Multiplying the ratio by the Blaschke product on the interior roots of $P$ gives an analytic function of boundary modulus one. As in (8) with length $2d$, the product is at most $e^{2dH}$. A proportional reversal with negative sign forces a root at one. Thus the winner is eventually reciprocal. The joint bound after omissions now gives $6H\ge\eta/2$, contradicting $H\to0$. This proves the first inequality of (9), and the support bound follows by summing the probabilities.

## A separating line on an inner circle

There is a second way to obtain (9) which uses no quadrature weights and no count of roots off the unit circle. It works for arbitrary signatures. The key fact is that a long common coefficient prefix makes a matrix of angular averages have small rank.

Use polynomials $Q,A$ with constant coefficient one and $Q-A$ divisible by $X^t$, $t\ge1$. Here they may have complex coefficients. Write $H=\ln M(Q)$, $s=\ln M(A)$, $a=\deg A$. For $\delta>0$ put

~~~math
    r=e^{-\delta/t},\qquad
    \Delta=\mathop{\mathrm{dist}}\left(0,\mathop{\mathrm{conv}}
       \left\{\frac{Q(z)}{A(z)}:|z|=r\right\}\right),
    \qquad g=s-\frac{a\delta}{t}-H .
~~~

Take a radius on which neither polynomial vanishes. If $H<\delta$ and $g>0$, then

~~~math
             \boxed{\displaystyle
                   \Delta\le\frac{12H}{\delta g\min(g,1)}.}            \tag{10}
~~~

Thus if $s$ stays positive and $a/t$ stays bounded, separation by a line at a fixed distance on just one suitable circle forces a positive lower bound on $H$. The quotient may have arbitrarily large modulus.

### The rank bound

Let $V$ be rational with no pole at zero or on the unit circle, with $m$ poles inside it counted with multiplicity. Assume $V(X)=O(X^T)$ at zero. Write $\widehat V(h)$ for Fourier coefficients of the boundary values, with the sign convention $\widehat{X^j}(h)=\mathbf1_{h=j}$. Then

~~~math
    \mathop{\mathrm{rank}}\big(\widehat V(i-j)\big)_{0\le i,j\lt T}\le m,
          \qquad
       \left|\int V\right|\le\frac mT\max_{|z|=1}|V(z)|.             \tag{11}
~~~

All circle integrals are normalized angular averages. To see the rank, subtract the principal parts at the interior poles. The remainder is analytic on the closed disk and its first $T$ Taylor coefficients cancel those of the subtracted terms. For a term $c(X-\lambda)^{-j}$ the resulting contribution at every signed index $h<T$ is

~~~math
        (-1)^{j+1} c\binom{h+j-1}{j-1}\lambda^{-h-j}.
~~~

For nonnegative $h$ this is the negative Taylor coefficient. For negative $h$ it follows from the exterior expansion, taking the binomial as a polynomial in $h$. At a pole of order $b$ the contributions together are $\lambda^{-h}$ times a polynomial of degree at most $b-1$. Its matrix has rank at most $b$ by expanding in the row index. This proves the first assertion. The matrix is a compression of multiplication by $V$ on the circle, and its trace is $T\int V$. This proves the second.

### Proof of the separating line bound

Suppose $\Delta>0$ and let $u$ be the closest point of the convex hull to zero. With $\lambda=2u$ define

~~~math
             Y(X)=A(rX)/Q(rX),\qquad F(X)=1-\lambda Y(X),
                  \qquad c=1-\lambda .
~~~

The supporting line gives $\Re(\bar u/Y)\ge |u|^2$, so $|F|\le1$ on the unit circle. The number $m$ of roots of $Q$ inside radius $r$ satisfies $m\delta/t\le H$ by Jensen at zero. In particular $m<t$. Since $F-c$ vanishes to order at least $t$, (11) shows that the length-$`t`$ compression of $F$ equals $cI$ on a nonzero subspace. Its norm is at most one, hence $|c|\le1$ and $\Delta\le1$.

For $k\ge1$ apply (11) to $F^k-c^k$, with at most $km$ interior poles and the same delay $t$. This gives $|\int F^k-c^k|\le 2km/t$. For $0<\rho<1$, use $|1-F|\le 2|1-\rho F|/(1+\rho)$ on the closed unit disk in the $F$ variable. This inequality follows by the maximum principle, with the largest ratio attained at $F=-1$. Expanding the logarithm with $\rho<1$ gives

~~~math
 \begin{aligned}
       \int\ln|Y|
        &\le \ln\frac{2}{1+\rho}
            +\ln\frac{|1-\rho c|}{|\lambda|}
            +\frac{2m}{t}\frac{\rho}{1-\rho}
        \\ &\le \frac{3(1-\rho)}{2\Delta}
                         +\frac{2H}{\delta(1-\rho)} .
 \end{aligned}
~~~

For the last step use $|c|\le1$ and $|1-c|=2\Delta$. On the other hand the left side is at least $g$ by Jensen, since shrinking the radius costs $A$ at most $a\delta/t$ and cannot increase the log mean of $Q$. Choose $1-\rho=\Delta\min(g,1)/3$ to obtain (10).

### A sharper test for domination in modulus

Use the same circle and put $R=(Q-A)/A$. If $q=\max_{|z|=r}|R(z)|<1$, then

~~~math
          \boxed{\displaystyle
           H\left(1+\frac{\ln(1/(1-q))}{\delta}\right)
                       \ge s-\frac{a\delta}t .}                     \tag{12}
~~~

Indeed $A$ and $Q$ have the same number $m$ of roots inside by Rouché's theorem. The function $R(rX)^k$ has delay $kt$ and at most $km$ poles. Thus $|\int R(rX)^k|\le(m/t)q^k$. Integrating the log series of $1+R$ and using Jensen proves (12). In particular, when $g>0$ and $H>0$, the maximum modulus is at least $1-\exp(-\delta g/H)$ even if it is less than one.

The trace bound also works without a strict margin. Suppose $|R|\le1$ on the circle. Order $|R|$ in decreasing order as $R^\downarrow$ on $(0,1)$ for normalized angular measure. Then

~~~math
    s-\frac{a\delta}{t}-H
           \le \int_0^{\min(1,H/\delta)}
                       \ln\frac{1}{1-R^\downarrow(v)}\,dv .          \tag{13}
~~~

Indeed the $m$ roots of $A$ inside the radius still give at least $m$ roots of $Q$ in the closed disk, by using $A+\rho(Q-A)$ and letting $\rho$ increase to one. In the trace argument for $R(rX)^k$, take an orthonormal basis of the range of the compression and complete it orthonormally. Only the first set contributes to the trace. The sum of squared moduli of the corresponding basis polynomials divided by $kt$ is bounded by one pointwise, since the complete sum divided by $kt$ equals one. Its integral is at most $m/t$. Thus the absolute mean of the power is at most the integral of $(R^\downarrow)^k$ on $(0,\min(1,m/t))$. Sum with weights $\rho^k/k$ and pass to the limit using nonvanishing of $Q$ on the circle. This proves (13), allowing an infinite right side. For instance, a uniform bound $C u^\beta$ with $\beta>0$ on the fraction where $|R|>1-u$ for $0<u<1$ bounds the integral by $v(1+\ln(C/v))/\beta$ at $v=\min(1,H/\delta)$, taking $C\ge1$.

## Applying the circle tests to equal sums

Take the [factor chosen by the binary pairs](#one-test-selected-by-binary-coincidences-in-the-prime-cycle). As before the empty, cyclotomic and nonreciprocal cases already give exponential growth. For a reciprocal winner $P$, fix $K\ge1$ and $0<\kappa\le1$, and put $s_0=\ln(5/4)/4$. Allow

* $Q=P U$ with $U$ any integral polynomial of constant coefficient one and Mahler measure one, including $U=1$,
* any integral $A$ agreeing with $Q$ in its first $t$ coefficients, of degree $a\le Kt$, whose ordinary reversal is not proportional to $A$.

For the second condition, $s\ge s_0$ by the same triangular matrix proof used for nonreciprocity above, or by the leading coefficient if it has magnitude at least two. No irreducibility of $A$ is required.

**If one such choice has $\Delta\ge\kappa$ for some $s_0/(8K)\le\delta\le s_0/(4K)$, then (9) holds with a positive constant depending only on $K,\kappa$.** Indeed $H=\ln M(P)$, and (10) gives

~~~math
                  H\ge \kappa\delta s_0^2/48 .
~~~

Otherwise $H<\delta$ and $g\ge s_0/2$, contradicting (10). The voting argument in (9) now applies. Only one circle and one separating direction are needed. Neither the degree nor the signature enters the rate.

For a finite family of choices, take every odd $1\le j<d$, either sign and $Q=(1\pm X^j)P$. Take $t=(d+j+1)/2$ and $A$ its first $t$ coefficients. Then $a<t$ and $Q=A\pm X^{d+j-a} A^\natural$. Proportional reversal of $A$ would again force $P$ to divide $A$ or a torsion binomial, both impossible. Hence we may take $K=1$ throughout.

### A condition on the angular distribution of the half polynomial

In the preceding finite family let $0<\epsilon<1$. An alternative sufficient condition for (9), with a constant depending only on $\epsilon$, is

~~~math
       \boxed{\displaystyle
          \sup_{|\zeta|=1}\sum_{\substack{A(\alpha)=0\\|\alpha|<1}}
                 \frac{1-|\alpha|^2}{|\zeta-\alpha|^2}
                          \le(1-\epsilon)t .}                       \tag{14}
~~~

Count roots with multiplicity. To prove this choose $\delta=\min(s_0/4,\epsilon/8)$. Each interior root has $1-|\alpha|\ge1/t$ by taking its own direction in (14). For $|z|=r=e^{-\delta/t}$, exterior roots of $A$ give factors of modulus at most one in $A^\natural/A$, pairing by complex conjugation. Circle roots give modulus one. For an interior root, at $z=r\zeta$ the logarithm of its factor satisfies

~~~math
 \ln\left|\frac{1-\bar\alpha z}{z-\alpha}\right|
   =\tfrac12\ln\left(1+
       \frac{(1-r^2)(1-|\alpha|^2)}{|z-\alpha|^2}\right)
   \le \frac{\delta}{t(1-\delta)^2}
                   \frac{1-|\alpha|^2}{|\zeta-\alpha|^2} .
~~~

Here $|z-\alpha|\ge(1-\delta)|\zeta-\alpha|$. Since the power prefactor has exponent at least $t$, (14) implies $q\le e^{-\epsilon\delta/2}$. In particular neither polynomial vanishes on this circle. Use (12). The condition controls clustering as well as the number of roots. The [comparison for widely separated blocks](../2026-12-09/following-the-exterior-roots-of-a-moving-reciprocal-packet.md) does not require (14) when the power prefactor is a sufficiently large multiple of the block degree. Here the two degrees can differ by just one.

### An exact check of the radius test

For $P=1+X-X^3-X^4-X^5-X^6-X^7+X^9+X^{10}$ take

~~~math
       Q=(1-X)P=A-X^8 A^\natural,\qquad A=1-X^2-X^3 .
~~~

At $r=599/600$ the ratio in (12) has $q<999/1000$. Indeed put $z=r e^{i\theta}$ and $y=1-\cos\theta$. The expression

~~~math
             10^4\left(|A(z)|^2-
                   (1000/999)^2 r^{16}|A^\natural(z)|^2\right)
~~~

is a cubic in $y$. Rounding its coefficients **down** gives $13+y(6216-6926y+1941y^2)$, a lower bound since $y\ge0$. The coefficients follow by substituting $\cos(2\theta)=2(1-y)^2-1$ and $\cos(3\theta)=4(1-y)^3-3(1-y)$. The quadratic is positive since $4\cdot1941\cdot6216-6926^2=291548$. The identical calculation applies on replacing $X$ by $X^k$ throughout and taking radius $r^{1/k}$, with $t=8k$ and $\delta=-8\ln r$ independent of $k$.

## What the vote can and cannot exclude

Every fixed monic irreducible nontorsion unit polynomial $P$ with $H=\ln M(P)<\ln2$ occurs as the **unique** winner at arbitrarily large eligible primes. In fact this holds at every sufficiently large prime with a root $x$ of $P$, for each such root. The threshold may depend on $P$.

Take a complex root $\alpha$. Primes dividing values of $P$ are unbounded, since at multiples of any finite product of primes the values are $\pm1$ modulo each listed prime and unbounded in magnitude. At any resulting mark, if $x$ has order $l<n$, the nonzero norm of $\alpha^l-1$ is divisible by $p$ and bounded by $2^d e^{lH}<p$ for large $n$. Likewise a binary difference not vanishing at $\alpha$ has absolute norm at most $n^d e^{(n-1)H}<p$. Thus every vote pair gives an identity at $\alpha$.

Choose one fixed nonzero binary difference $F$ vanishing at $\alpha$. It exists because the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) bounds the log number of sums at length $m$ by $mH+d\ln(6(m+1))<m\ln2$ for large $m$. At sufficiently large primes this pair fits. Any other tied factor must divide $F$ and vanish at $x$, making the prime divide one of finitely many fixed nonzero resultants with $P$. This proves uniqueness.

Consequently a general argument cannot assume extra favorable properties just from winning the vote. Along any sequence with prime negative log peak $o(n)$ the winning factors must satisfy $\Delta\to0$ for **all** the bounded-ratio choices above with fixed $K$, at all allowed radii where the quotients are defined. In particular both signs at every odd shift in the finite family would have to fail (14) for every fixed $\epsilon>0$ eventually. Proving that at least one choice escapes these constraints remains open.
