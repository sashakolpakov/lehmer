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

## Counting the negative weights without measuring them

Use any odd $1\le j<d$ and either sign. Write $D=d+j$, $t=(D+1)/2$,
$Q=(1\pm X^j)P$, and let $A$ be the lower $t$ coefficients of $Q$.
Put $Y=A/Q$, $s=\ln M(A)$ and $H=\ln M(P)$. As proved above,
$s\ge s_0=\ln(5/4)/4$. Form a set $\Lambda$ from

* the roots of $Q$ in the open unit disk,
* the unit roots $\zeta$ of $Q$ with $w_\zeta=-A(\zeta)/(\zeta Q'(\zeta))<0$.

All roots of $Q$ are simple. Put $m=|\Lambda|$. Then

~~~math
    \boxed{\displaystyle
       m=\#\{\alpha:A(\alpha)=0,\ |\alpha|<1\},\qquad
       s-H\le 5m^2/t .}                                             \tag{15}
~~~

Count the roots of $A$ with multiplicity. There is also a bound sensitive to the distribution of $\Lambda$. For any $L\ge1$ put $\rho=e^{-L/t}$. Then

~~~math
    \boxed{\displaystyle
    \sup_{|\zeta|=1}\sum_{\lambda\in\Lambda}
           \frac{1-|\rho\lambda|^2}{|\zeta-\rho\lambda|^2}
            \le t/10
            \quad\Longrightarrow\quad s-H\le 24Lm/t .}              \tag{16}
~~~

In particular (9) holds with an absolute positive constant if **one** split has $5m^2/t\le s_0/2$, or satisfies the hypothesis of (16) with $24Lm/t\le s_0/2$. Either gives $H\ge s_0/2$. The weights in this test can be arbitrarily large. For a Salem polynomial just one root in $\Lambda$ is inside the circle.

### The exact count

Write $F=(Q-A)/A$. Its numerator is $\pm X^D A(1/X)$, so $|F|=1$ on the circle after cancellation. The circle roots of $A$ are simple because their multiplicities also occur in $Q-A$ and $Q$ is squarefree. At each of these $h$ roots, $F$ after cancellation cannot equal $-1$ since that would give a multiple root of $Q$. The winding number of $F$ is $D-h-2m_A$ by counting numerator and denominator roots in the disk, with $m_A$ the interior count for $A$.

All other circle roots of $Q$ are simple preimages of $-1$. At such a point the angular derivative of the argument of $F$ equals $1/w_\zeta$. Thus the same winding number is $D-h-2m$ by the signed count of preimages, using reciprocity of $Q$ for the off-circle roots. This proves the equality in (15), in particular $m\le\deg A<t$.

### Cancelling only the adverse poles

Let $W$ be a nonzero Laurent polynomial of degree less than $t$ in both directions with $0\le W\le1$ on the circle, vanishing on $\Lambda$. We claim

~~~math
                     s-H\le -\int\ln W .                            \tag{17}
~~~

Indeed $G=1+W(Y-1)$ is analytic in the open disk and $G(0)=1$ by the common prefix of length $t$. On the circle $\Re Y=1/2$ away from the poles, so $\Re G=1-W/2$. The rational function

~~~math
     G(z)-\frac12\sum_{w_\zeta>0} W(\zeta)w_\zeta
                                      \frac{\zeta+z}{\zeta-z}
~~~

is regular on the closed disk by the residues. Its real part on the circle is at least $1/2$ by continuity. The subtracted terms have nonnegative real part inside. Thus $G$ has no zero in the disk, and $\int\ln|G|=0$ by Jensen, valid also for boundary poles by factoring. On the circle $|G|^2-W^2|Y|^2=1-W$. Integrating the log inequality proves (17).

### A bound with no spacing requirement

For $m=0$ take $W=1$. Otherwise set $q=\lceil t/m\rceil\ge2$ and

~~~math
     K_q(z)=q^{-2}\left(\sum_{i=0}^{q-1} z^i\right)
                        \left(\sum_{i=0}^{q-1} z^{-i}\right),\qquad
     W(z)=\prod_{\lambda=a e^{i\phi}\in\Lambda}
                  \left(1-\frac{K_q(e^{-i\phi}z)}{K_q(a)}\right).
~~~

Here $a>0$, $K_q(a)\ge1$ by Cauchy–Schwarz, and $0\le K_q\le1$ on the circle. The degree is at most $m(q-1)<t$. The log cost of each factor is at most $\int-\ln(1-K_q)<5/q$. In detail, for $0\le\theta\le\pi/q$, average $1-\cos((i-j)\theta)\ge 2(i-j)^2\theta^2/\pi^2$ over the two indices to get

~~~math
        1-K_q(e^{i\theta})\ge (q^2-1)\theta^2/(3\pi^2)
                               \ge q^2\theta^2/(4\pi^2) .
~~~

For $\pi/q\le\theta\le\pi$, the geometric sum gives $K_q(e^{i\theta})\le\pi^2/(q\theta)^2$. After substituting $x=q\theta/\pi$, the two integrals are bounded in sum by

~~~math
    \frac1q\left(\int_0^1\ln(4/x^2)\,dx+
              \int_1^\infty -\ln(1-x^{-2})\,dx\right)
        =\frac{2+2\ln4}{q}<\frac5q .
~~~

Now (17) gives (15). This construction also gives $\int(1-W)\le m/q$ by the union bound and the constant coefficient of $K_q$.

### A bound that accounts for clusters

We prove the estimate on $W$ for any multiset of $m$ nonzero nodes in the closed disk satisfying the hypothesis of (16). In particular $m\le t/10$ by integration. Take an orthonormal basis $p_i$ of the polynomials of degree less than $t$ vanishing at the nodes, with multiplicities, using the circle norm. Take $W$ to be the Laurent extension of

~~~math
               W(\zeta)=t^{-1}\sum_i|p_i(\zeta)|^2 .
~~~

It vanishes at the nodes with at least the required orders. Completing the basis gives $0\le W\le1$ and $\int(1-W)=m/t$. We prove $-\int\ln W\le24Lm/t$ in three steps.

**Contract the nodes.** For the nodes $\mu=\rho\lambda$ denote the corresponding function by $W_\rho$. We show $W_\rho\ge1/2$. We can assume $m>0$. Put

~~~math
   B(z)=\prod_\mu\frac{z-\mu}{1-\bar\mu z},\qquad
   \mathcal K=\left\{\frac{R(z)}{\prod_\mu(1-\bar\mu z)}:
                                              \deg R\lt m\right\}.
~~~

Truncations to the first $t$ coefficients of functions in $\mathcal K$ span the orthogonal complement of the constrained polynomials for these nodes. Indeed the representers of evaluation and successive derivatives are truncations of $l!z^l/(1-\bar\mu z)^{l+1}$, and the $m$ conditions are independent by polynomial division. For $g\in\mathcal K$ one has

~~~math
                 |g(\zeta)|^2\le |B'(\zeta)|\,\|g\|_2^2
                                  \le (t/10)\|g\|_2^2 .
~~~

For the first inequality, the evaluation kernel at $u$ inside the disk is $(1-\overline{B(u)}B(z))/(1-\bar u z)$. It belongs to $\mathcal K$ by cancellation and reproduces since $B$ times an analytic polynomial is orthogonal to the derivative representers. Its squared norm is its value at $u$. Let $u$ tend radially to $\zeta$. The second inequality follows by logarithmic differentiation, since $|B'|$ on the circle is the sum in (16).

On the circle $`h=B\bar\zeta\,\bar g`$ belongs to $\mathcal K$ by reversing the numerator. Differentiating there and integrating gives

~~~math
       \sum_{n\ge0}n(|g_n|^2+|h_n|^2)
                =\int (|B'|-1)|g|^2\le(t/10)\|g\|_2^2 ,
~~~

where subscripts denote Taylor coefficients. Indeed the angular derivative divided by $i$ counts the powers, with the two terms from differentiating $g$ and its conjugate cancelling after integration. Thus the tail $v=\sum_{n\ge0}g_{n+t}z^n$ has norm at most $`\|g\|_2/\sqrt{10}`$ and still belongs to $\mathcal K$ by invariance under $(g-g(0))/z$. For the truncation $u=g-z^tv$ we obtain

~~~math
     |u(\zeta)|^2\le (t/10)(1+1/\sqrt{10})^2\|g\|_2^2
                         \le (t/2)\|u\|_2^2 .
~~~

This bounds the squared norm of evaluation on the complementary space by $t/2$, as required.

**Transfer the bound to a log average.** Write $\mathcal P_r$ for convolution with the Poisson kernel of radius $r$ and $f=-\ln W$. If $p_i'$ denotes a basis for the contracted nodes, the map sending $p_i'$ to $p_i'(\rho z)$ is a contraction into the original constrained space. Therefore evaluation at $\zeta/\rho$ gives

~~~math
          t^{-1}\sum_i|p_i(\zeta/\rho)|^2\ge W_\rho(\zeta)\ge1/2 .
~~~

Reverse and conjugate the $p_i$ in degree $t-1$. At $\rho\zeta$ their sum of squares divided by $t$ is at least $\rho^{2(t-1)}/2$, and on the circle it equals $W$. The log of this sum is subharmonic, so

~~~math
                    \mathcal P_\rho f\le 2L+\ln 2 .                 \tag{18}
~~~

At any endpoint $\zeta$ with $W(\zeta)=1/5$ there is also a short-scale bound. Choose a unit polynomial in the original space attaining squared value $t/5$ there. Reflect its interior roots to obtain a polynomial $p$ with no interior zeros and the same boundary modulus. Then $|p|^2/t\le W$ on the circle. For $0<r<1$, $|p(r\zeta)|^2\ge r^{t-1}|p(\zeta)|^2$ by $|1-ra|^2\ge r|1-a|^2$ for $|a|\le1$. The Poisson formula for $\ln|p|$ gives

~~~math
              (\mathcal P_r f)(\zeta)\le (t-1)\ln(1/r)+\ln5 .
~~~

**Integrate on the exceptional arcs.** For $h>0$ and $|\theta|\le h$ the Poisson kernel of radius $e^{-h}$ is at least $1/h$. Indeed $h\sinh h\ge\cosh h-\cos h$ by the series, and for $h\ge\pi$ use $h\tanh(h/2)\ge1$. Thus a bound $C$ on the Poisson average at a point gives an upper bound $hC$ on the integral of $f$ with normalized measure within angular distance $h$ of that point.

For a component of $`\{W<1/5\}`$ of length $\ell<L/t$ in radians, the endpoint bound with $r=e^{-\ell}$ costs at most $\ell(L+\ln5)$. For $\ell\ge L/t$ cover the component by at most $\lceil\ell t/(2L)\rceil\le\ell t/L$ arcs of radius $L/t$. By (18) the cost is at most $\ell(2L+\ln2)$, which also bounds the short case. These components have total length at most $(5\pi/2)m/t$. On the rest $f\le(5\ln5/4)(1-W)$. Hence

~~~math
      \int f\le\left(\frac{5\pi}2(2L+\ln2)+\frac{5\ln5}4\right)
                   \frac mt\le24L\frac mt .
~~~

This proves (16).

### What a sparse set of negative weights must look like

Along a sequence with $H\to0$, (15) implies

~~~math
                   \liminf m/\sqrt t\ge\sqrt{s_0/5}.
~~~

Suppose also that the number of roots off the circle is $o(\sqrt t)$ and $m=o(t)$. Then **even after deleting any $\lfloor c\sqrt t\rfloor$ negative weights, some arc of length $C/m$ contains at least $c' t/m$ remaining negative weights**, with positive absolute constants. In particular a bound of $O(1)$ negative weights in every arc of that length rules out this regime. The extra roots from the multiplier are included.

To see this, split $t=t_1+t_2$ as evenly as possible. Put all the interior nodes and the deleted nodes in a first group of size $k$, choosing $c$ so small that $5k^2/t_1\le s_0/4$ eventually. Use the product of the two Laurent polynomials constructed above, with respective lengths $t_1,t_2$. For the remaining circle nodes take

~~~math
                L=\frac{s_0 t_2}{96m},\qquad h=L/t_2 .
~~~

Here $L\ge1$ eventually. If their Poisson sum at radius $e^{-h}$ is at most $t_2/10$, the combined cost is at most $5k^2/t_1+24Lm/t_2\le s_0/2$, impossible by (17). If every arc of length $h$ contains at most $B$ remaining nodes, the Poisson sum is at most $100 B/h$. Indeed for $0<h\le1$ the kernel at angular distance $|\theta|\le\pi$ is bounded by $10h/(h^2+\theta^2)$ from its hyperbolic formula. Sum over the two sides in intervals of length $h$ using $\sum_{j\ge0}(1+j^2)^{-1}<3$. Thus some arc has more than $L/1000$ nodes, proving the assertion.

## An inner circle needs many crossings in one direction

There is a version of (15) on inner circles which dispenses with any separation margin. In the same finite family take $r=e^{-\delta/t}$ with $0<\delta\le s_0/4$ avoiding the root moduli of $A$ and $Q$. Write $Y_r(z)=A(rz)/Q(rz)$. Fix $\gamma\ge0$ and a real angle $\beta$. Count

* the interior poles of $Y_r$ with multiplicity,
* points on the circle where $V=1+e^{i\beta}(Y_r-1)$ is real and less than $-\gamma$ and its imaginary part changes from positive to negative as the angle increases.

Let the sum of these counts be $k$. If $k<t$, put $u=5k^2/t$. Then

~~~math
      \boxed{\displaystyle s-H-\delta\le u+\ln(1+\gamma)
               +3\ln\left(1+(u+\gamma+|\beta|)^{1/3}\right).}       \tag{19}
~~~

In particular for any sequence with $H\to0$, at **every** such radius and for all $|\beta|,\gamma$ below a sufficiently small absolute constant, $k\gg\sqrt t$. For a Salem factor at most one of these is a pole. Taking $\beta=0$ counts just the downward crossings of the real axis below $-\gamma$. A bounded number of arbitrarily large excursions cannot supply this count.

**Proof.** The imaginary part of $V$ on the circle is not identically zero. Otherwise reflection would pair its poles by inversion in the circle, giving product of pole moduli one. The poles of $A/Q$ have product of moduli one since only unit roots of $Q$ can cancel, and at least one pole remains since $\deg P>\deg A$. Scaling by $r$ makes their product strictly greater than one. Hence there are only finitely many real-axis contacts.

Apply the product construction in (15) to the $k$ points, using repetitions as needed, to obtain $W_0$. Take $W=W_0/(1+\gamma)$ and

~~~math
              G=1+W(V-1)=1+e^{i\beta}W(Y_r-1).
~~~

Again $G$ is analytic on the closed disk and $G(0)=1$. At a circle point with $G<0$ we have $W>0$ and $V<-\gamma$, so no such point crosses the real axis downwards. For any negative target outside the finite set of real boundary values of $G$, the winding number around it is nonpositive by counting crossings of the ray to its left. Tangencies give zero. By the argument principle this number is nonnegative, hence zero. The open mapping theorem now excludes every nonpositive value in the open disk, including the exceptional targets. The constant case is immediate.

Consequently $\int\ln|G|=0$, and the analytic branch $G^{-1/2}$ taking value one at zero has positive real part. Put $b=|1-e^{i\beta}W|$ and $v=\int b\le u+\gamma+|\beta|$. Almost everywhere, for any $q>0$,

~~~math
       \frac{W|Y_r|}{|G|}\le 1+\frac b{|G|}
                \le (1+b/q)|1+\sqrt q\,G^{-1/2}|^2 .
~~~

The last factor has log mean at most $2\ln(1+\sqrt q)$ by the mean value formula inside the disk and Fatou's lemma for the nonnegative log. The first factor on the right costs at most $\ln(1+v/q)$ by concavity. Take $q=v^{2/3}$, using a limit for $v=0$. Finally $-\int\ln W\le u+\ln(1+\gamma)$ and $\int\ln|Y_r|\ge s-\delta-H$ by Jensen. This proves (19).

The same proof allows any construction of $W_0$ with $0\le W_0\le1$, the prescribed zeros and degree less than $t$, replacing $u$ by an upper bound on $-\int\ln W_0$ since $1-W_0\le-\ln W_0$. Thus (16) can be used for these points too.

These estimates prove (9) for inputs passing the indicated count or distribution bounds. They do not exclude a growing, concentrated set of adverse crossings for every split of the same polynomial.

## What the vote can and cannot exclude

Every fixed monic irreducible nontorsion unit polynomial $P$ with $H=\ln M(P)<\ln2$ occurs as the **unique** winner at arbitrarily large eligible primes. In fact this holds at every sufficiently large prime with a root $x$ of $P$, for each such root. The threshold may depend on $P$.

Take a complex root $\alpha$. Primes dividing values of $P$ are unbounded, since at multiples of any finite product of primes the values are $\pm1$ modulo each listed prime and unbounded in magnitude. At any resulting mark, if $x$ has order $l<n$, the nonzero norm of $\alpha^l-1$ is divisible by $p$ and bounded by $2^d e^{lH}<p$ for large $n$. Likewise a binary difference not vanishing at $\alpha$ has absolute norm at most $n^d e^{(n-1)H}<p$. Thus every vote pair gives an identity at $\alpha$.

Choose one fixed nonzero binary difference $F$ vanishing at $\alpha$. It exists because the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) bounds the log number of sums at length $m$ by $mH+d\ln(6(m+1))<m\ln2$ for large $m$. At sufficiently large primes this pair fits. Any other tied factor must divide $F$ and vanish at $x$, making the prime divide one of finitely many fixed nonzero resultants with $P$. This proves uniqueness.

Consequently a general argument cannot assume extra favorable properties just from winning the vote. Along any sequence with prime negative log peak $o(n)$ the winning factors must satisfy $\Delta\to0$ for **all** the bounded-ratio choices above with fixed $K$, at all allowed radii where the quotients are defined. In particular both signs at every odd shift in the finite family would have to fail (14) for every fixed $\epsilon>0$ eventually. Proving that at least one choice escapes these constraints remains open.
