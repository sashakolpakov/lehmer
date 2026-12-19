# The cost of a torsion jump at the cut

A bounded-energy character jump at the cut would give a lower bound on a masked parity bias. There is a restriction on that strategy. For **every fixed Salem number**, even allowing reductions modulo one at every site, the minimum energy tends to infinity with the word length. We give an explicit upper limit on the lengths at any fixed energy budget. We also construct trajectories of logarithmic energy and obtain the exact leading term for an optimization in which only a central interval is allowed to wrap.

## The distinction between fixed and moving polynomials

Let $\alpha$ be a nontorsion algebraic unit, $P$ its minimal polynomial of degree $d$, $H=\ln M(P)>0$ and $s$ the number of conjugates of modulus one. Write $v_i$ for the column of integral power basis coordinates of $\alpha^i$. For the [character test at a cut](every-parity-of-the-first-half-given-the-total-and-all-lower-digits.md#a-bound-on-two-character-sequences-at-the-cut) at modulus two define

~~~math
 \mathcal E_n(P)=
 \min_{\substack{w\in\mathbb Z^d\setminus 2\mathbb Z^d\\ t\in\mathbb R^d}}
 \left(\sum_{i=-n}^{-1}\|(w/2-t)^{\mathsf T}v_i\|_{\mathbb R/\mathbb Z}^2
        +\sum_{i=0}^{n-1}\|t^{\mathsf T}v_i\|_{\mathbb R/\mathbb Z}^2\right).
~~~

The minimum exists by taking $w$ modulo two and $t$ modulo one. The energies are nondecreasing in $n$.

**Theorem.** For $n\ge d$ and every integer $0\le r\le n-d$,

~~~math
       \boxed{\displaystyle
        \mathcal E_n(P)\le \frac r2+
                \frac{d(n-r)}4\exp\left(-\frac{2(2r+1)H}{d}\right).}   \tag{1}
~~~

For each fixed $P$ we have

~~~math
 \begin{aligned}
     \sup_n\mathcal E_n(P)\lt \infty &\quad\Longleftrightarrow\quad s=0,
     \\ \mathcal E_n(P)&\le \frac{s}{8H}\ln n+O_P(1).
 \end{aligned} \tag{2}
~~~

We prove the divergence in (2) by a finite bound depending on $P$ and the proposed energy. The upper bound in (1) works for varying $P$. The constants in (2) need not be uniform in the degree.

## Paying for a central interval

Let $h=n-r$. Charge $1/4$ on each of the $2r$ central sites. On the remaining sites upper bound the distances to integers by ordinary absolute values. Set

~~~math
      A=\sum_{-n\le i\lt-r}v_iv_i^{\mathsf T},\qquad
      B=\sum_{r\le i\lt n}v_iv_i^{\mathsf T},\qquad
      C_r=(A^{-1}+B^{-1})^{-1}.
~~~

Each block contains a basis. Completing the square in $t$ gives the upper bound

~~~math
        J_n(r)=\frac r2+\frac14\min_{0\ne w\in\mathbb Z^d}
                                              w^{\mathsf T} C_r w .   \tag{3}
~~~

Every shortest nonzero vector has an odd coordinate, since otherwise division by two shortens it.

Here is a bound keeping the short Gram determinant. Write $G_h=\sum_{0\le i\lt h}v_iv_i^{\mathsf T}$ and let $U$ denote multiplication by $\alpha$ in the chosen basis. Then $\det A=\det B=\det G_h$ by unimodularity, and $B=U^{n+r} A (U^{n+r})^{\mathsf T}$. With $T=A^{-1/2} U^{n+r} A^{1/2}$,

~~~math
   \frac{\det(A+B)}{\det A}=\det(I+TT^{\mathsf T})
                                \ge \exp(2(n+r)H).
~~~

Indeed take the exterior power of order equal to the number of expanding conjugates. Its spectral radius is $\exp((n+r)H)$ and its norm is the product of the corresponding largest singular values. The determinant on the left bounds the square of that product.

By the determinant formula for $C_r$ and the lattice bound for the shortest vector,

~~~math
 \boxed{\displaystyle
    J_n(r)\le\frac r2+
        \frac d4\left(\sqrt{\det G_h}\,e^{-(n+r)H}\right)^{2/d}.}     \tag{4}
~~~

For the lattice bound, a cube of side just larger than the $d$-th root of the covolume of $C_r^{1/2}\mathbb Z^d$ has two different points agreeing modulo that lattice by integrating over a fundamental domain. Subtract and pass to the limit.

Let $V$ have rows $(1,\beta,\ldots,\beta^{d-1})$ over the conjugates $\beta$. Hadamard on the rows of $(Vv_i)_{0\le i\lt h}$ gives

~~~math
  \sqrt{\det G_h}\le |\det V|^{-1}
             \prod_{\beta}\left(\sum_{i=0}^{h-1}|\beta|^{2i}\right)^{1/2}
        \le h^{d/2} e^{(h-1)H}
~~~

since $|\det V|^2$ is the absolute nonzero discriminant. This proves (1). At fixed $P$ the geometric sums instead give $\sqrt{\det G_h}\ll_P h^{s/2}e^{hH}$.

### The exact cost for this optimization

For $0\le r\le n-d$,

~~~math
                 J_n(r)-r/2\asymp_P h^{s/d} e^{-4rH/d}.              \tag{5}
~~~

The upper bound follows from (4). To prove the lower bound write

~~~math
      w^{\mathsf T}v_i=\sum_\beta a_\beta\beta^i,\qquad
      t^{\mathsf T}v_i=\sum_\beta b_\beta\beta^i .
~~~

For $w$ nonzero integral,

~~~math
                   \prod_\beta |a_\beta|\ge|\mathrm{disc}(P)|^{-1}.
~~~

Indeed $F(T)=\sum_\beta a_\beta P(T)/(T-\beta)$ has integer coefficients. It is the polynomial part at infinity of $P(T)\sum_{i\ge0}(w^{\mathsf T}v_i)T^{-i-1}$. It is nonzero of degree below $d$ by invertibility of $V$, and $F(\beta)=a_\beta P'(\beta)$. Take the algebraic norm.

For any complex coefficients $c_\beta$, on a block of $d$ sites starting at $j$ the squared norm of $\sum c_\beta\beta^i$ is at least $\sigma_{\min}(V)^2\sum_\beta|c_\beta|^2|\beta|^{2j}$. Take $\lfloor h/d\rfloor$ disjoint blocks on each side starting nearest the cut and moving out. For a neutral root both sums of weights are $\lfloor h/d\rfloor$. For every other root each sum is at least a constant depending on $P$ times $\exp(-2r|\ln|\beta||)$ by just the nearest block. Apply this with $c_\beta=a_\beta/2-b_\beta$ on the left and $c_\beta=b_\beta$ on the right. The sum of the two squared coefficients is at least $|a_\beta|^2/8$. The arithmetic-geometric mean inequality now gives (5), since $\sum_\beta|\ln|\beta||=2H$.

In particular the upper bound in (2) holds, with the sharper identity

~~~math
             \min_{0\le r\le n-d}J_n(r)=\frac{s}{8H}\ln n+O_P(1).     \tag{6}
~~~

For the upper bound take $r$ within one of $(s/(4H))\ln n$ for large $n$. For the lower bound it suffices to consider $r\le n/2$. Subtract $(s/(8H))\ln n$ from (5) with the central charge restored. Writing $u=r-(s/(4H))\ln n$, the result is bounded below by $u/2+c_P e^{-4Hu/d}$, which has a finite minimum. Equation (6) concerns the optimization (3). Reducing modulo one throughout the exterior may lower the cost.

## An explicit obstruction even with all reductions allowed

Suppose $s>0$, and fix an energy budget $K>0$. Put $L=\sum_a|P_a|$ and

~~~math
 \begin{aligned}
    J&=\max(1,\lceil4K L^2\rceil),\qquad R_0=d,
    \\ M(R)&=1+\left\lceil 8K d^2 L^2 J^{2(d-s)/s}
                                       \exp(4RH/s)\right\rceil,
    \\ R_{j+1}&=R_j+M(R_j).
 \end{aligned}
~~~

Then

~~~math
                 n\ge d+R_J\quad\Longrightarrow\quad
                             \mathcal E_n(P)>K.                      \tag{7}
~~~

The iterated bound can be very large. It only uses the polynomial and the energy budget.

Suppose instead $\mathcal E_n(P)\le K$. On the left take $y_i$ twice the centered representative of $(w/2-t)^{\mathsf T}v_i$ and on the right twice that of $-t^{\mathsf T}v_i$. Thus $\sum y_i^2\le4K$. On all supported rows form the integer carries

~~~math
                     c_i=\sum_{a=0}^d P_a y_{i+a}.
~~~

Indeed modulo two the common term $-2t^{\mathsf T}v_i$ contributes zero to the recurrence, leaving only the integer half-word $w^{\mathsf T}v_i$ restricted to the left. Hence odd carries are confined to $[-d,0)$ and at least one is odd. Otherwise the restricted word would be a solution modulo two vanishing on $d$ consecutive right sites. The unit constant coefficient would propagate these zeros backwards, contradicting the odd coordinate of $w$ since the last $d$ left columns form a basis modulo two. Also

~~~math
               \sum_i |c_i|\le\sum_i c_i^2\le4K L^2\le J
~~~

by integrality and the triangle inequality in the Euclidean norm.

For $d\le R\le n-d$ form $F_R(T)=\sum_{|i|\le R}c_i T^{R-i}$. Modulo two its nonzero coefficients lie in $d$ consecutive positions and it is nonzero. Since $P$ has odd constant term and is monic of degree $d$, $P$ cannot divide $F_R$ even modulo two. Thus the absolute norm of $F_R(\alpha)$ is at least one. Bounding all nonneutral factors by the coefficient sum and degree, some neutral conjugate $\beta$ satisfies

~~~math
                   |F_R(\beta)|\ge J^{-(d-s)/s} e^{-2RH/s}.           \tag{8}
~~~

Suppose there is no nonzero carry with $R\lt |i|\le R+M(R)$ where $R+M(R)\le n-d$. At every $m$ in this range of radii, $|F_m(\beta)|=|F_R(\beta)|$. But expanding $c_i$ in $F_m(\beta)$ cancels every $y_k$ with $-m+d\le k\le m$ by $P(\beta)=0$. Only the two strips $[-m,-m+d)$ and $(m,m+d]$ remain. Each coefficient has magnitude at most $L$. By Cauchy-Schwarz and summing over $m$,

~~~math
             M(R)|F_R(\beta)|^2
                          \le 2d^2 L^2\sum_i y_i^2\le 8K d^2 L^2 .
~~~

Each site is used at most $d$ times. This contradicts (8) and the choice of $M(R)$. Thus each of the $J$ successive disjoint annuli contains a nonzero carry, besides the odd one in the central interval. This contradicts the bound on $\sum_i|c_i|$ and proves (7). Together with (6) this proves both claims of (2).

## Consequence for the parity test

Let $A,B$ now denote the random binary readings on $[-n,0)$ and $[0,n)$ at the unit, and let $\mathcal M$ reveal an independent fair mask and all bits on sites of label zero. Set

~~~math
    D_n^{\rm mask}=\max_{w\notin2\mathbb Z^d}
            \mathbb E\left|\mathbb E\left[
                 (-1)^{w^{\mathsf T}A}\mid A+B,\mathcal M\right]\right|,
~~~

using power coordinates in the character. Then

~~~math
                    D_n^{\rm mask}\ge \exp(-\pi\mathcal E_n(P)).        \tag{9}
~~~

Indeed use a minimizing pair $w,t$ and multiply the sign by the known phase of $-t^{\mathsf T}(A+B)$. Dropping the total from the conditioning can only decrease the mean absolute value. Averaging over the mask gives the product of $(1+|\cos\pi x|)/2$ over the arguments in the energy. Each factor is at least $`\exp(-\pi\|x\|_{\mathbb R/\mathbb Z}^2)`$ by integrating $\tan u\le4u/\pi$ on $[0,\pi/4]$.

Thus at fixed $P$ this masked parity test always has at least inverse polynomial bias, even for Salem numbers. The [Abel argument for the radius of the parity series](abel-means-of-failed-tests-and-the-radius-of-the-parity-series.md#from-a-parity-coefficient-to-the-integral) works just as well for these masked biases at the selected dyadic minima. Its only use of the parity bound is an upper bound by $C\exp(-c/b)$ at entropy rate $b$, and the [masked parity theorem](every-parity-of-the-first-half-given-the-total-and-all-lower-digits.md#the-estimate) gives this with retention probability $1/2$. In particular, under the Abel hypothesis there, it would suffice to have $\mathcal E_{2^j}(P_j)=O(j)$ along an unbounded subsequence of the selected units. This requires control as $P_j$ varies. The upper bounds here do not give it.

## Lower bounds without a mask

Write $D_n^{\rm plain}$ for the bias in (9) with no mask, conditioning on the total alone. For every allowed $w,t$, this bias is at least the product of $|\cos\pi x|$ over the arguments of the energy. Indeed multiply the sign by the same known phase and take the absolute value of the unconditional expectation. Here a single half-integer argument can make the product zero.

### A neutral conjugate supplies a perturbation

If $s>0$, with an absolute $C$ we have

~~~math
       D_n^{\rm plain}\ge
           \exp\big(-C(1+\mathcal E_n(P)\ln(2n))\big).                \tag{10}
~~~

For a neutral conjugate $\beta$, take real vectors $b_1,b_2$ with $b_1^{\mathsf T}v_i=\Re\beta^i$ and $b_2^{\mathsf T}v_i=\Im\beta^i$ by evaluating the power basis. At a minimizing pair perturb $t$ by $u_1b_1+u_2b_2$, where $(u_1,u_2)$ is uniform in a disk of radius $a=1/(8\sqrt n)$. At every site the argument changes by a variable supported on $[-a,a]$ with density bounded by $2/(\pi a)$ by rotational invariance. Independence across sites is unnecessary.

For an original argument at distance at most $1/4$ from the integers the new negative log cosine has expectation at most $`C(\|x\|_{\mathbb R/\mathbb Z}^2+a^2)`$ by the quadratic bound on $[-3/8,3/8]$. At each other site the expected loss is at most $C\ln(2n)$. Indeed the chance of loss greater than $v\ge0$ is at most $\min(1,C e^{-v}/a)$ by the linear lower bound for the absolute cosine in the distance to the nearest half-integer. There are at most $16\mathcal E_n(P)$ such sites. Add the expected losses and choose one perturbation attaining at most the mean. This proves (10). In particular the unmasked bias at fixed $P$ here is at least $\exp(-O_P((\ln n)^2))$ as $n$ grows.

### No neutral conjugate

If $s=0$, there is a fixed parity with prediction bias bounded away from zero for all lengths. Let $F$ be the real projection onto the expanding modes of $U$ along the contracting modes. Both subspaces are nonzero since $\alpha$ is a nontorsion unit. Put $t=(I-F)^{\mathsf T}w/2$. The cosine arguments are $w^{\mathsf T}u_i/2$ with

~~~math
             u_i=Fv_i\quad(i\lt0),\qquad
             u_i=(I-F)v_i\quad(i\ge0).
~~~

The vectors $u_i$ decay exponentially at the corresponding ends. Every $u_i$ has an irrational coordinate. Indeed $v_i$ is cyclic for $U$, so neither projection is zero. A nonzero rational vector is also cyclic by irreducibility, hence cannot lie in either proper invariant subspace.

Choose integral $w$ in $[-R,R]^d$ for a large integer $R$. Only $O_P(\ln R)$ sites can have $|w^{\mathsf T}u_i|\ge1$ anywhere on this box. For each such site at most $(2R+1)^{d-1}$ vectors in the box have $w^{\mathsf T}u_i$ an odd integer. Fix all coordinates except one having irrational coefficient, and at most one integer choice remains. Thus for sufficiently large $R$ we can choose $w$ with an odd coordinate avoiding every forbidden value. The bilateral product of absolute cosines is then positive, by exponential decay and absence of zero factors. This lower bound applies to every finite subproduct. It depends on $P$.
