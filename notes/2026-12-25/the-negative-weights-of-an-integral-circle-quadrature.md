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

The unresolved step is to exclude simultaneous failure for both signs along a sequence of slow multipliers. Even in the Salem case the proof gives no general upper bound on the negative circle weights.
