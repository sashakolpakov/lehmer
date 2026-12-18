# Interlaced quantile grids and the Cauchy determinant

Sampling a circle distribution at equally spaced ranks gives a lower estimate for its logarithmic energy after averaging over one common offset. The loss has an exact Cauchy determinant formula and is at most $\ln(1/\epsilon)/N$ at $N$ ranks. The same comparison works on **every finite grid** split into interlaced subgrids. No randomness in the directions or arithmetic hypothesis is needed.

## The rank grids

Let $T$ be a nondecreasing lift on the line, with
~~~math
 T(s+1)=T(s)+1,\qquad T(t)-T(s)\ge\epsilon(t-s)
                    \quad(t>s),\qquad 0<\epsilon\le1 .
~~~
Jumps are allowed. Write $e(x)=e^{2\pi ix}$, $V(x)=-\ln|1-e(x)|$ and $L=\ln(1/\epsilon)$. Let $\lambda$ be the image on the circle of $`d\,ds`$ for $s$ uniform on $[0,1)$. Its density is at most $d/\epsilon$. Put
~~~math
 \mathcal E(\lambda)=\iint V(x-y)\,d\lambda(x)\,d\lambda(y).
~~~
For integer $N\ge1$ and real offset $u$ write
~~~math
 t_i(u)=T((i+u)/N),\qquad x_i(u)=e(t_i(u))\quad (0\le i\lt N),
 \qquad A_N(u)=\sum_{i=0}^{N-1} t_i(u).
~~~
The sum $A_N$ is itself a lift with the same lower slope. Define the normalized log ratio of squared chord products by
~~~math
 \begin{aligned}
 D_N(u)
   &=\frac1{N^2}\ln
        \frac{N^N}{\prod_{0\le i\lt j\lt N}|x_i(u)-x_j(u)|^2}
    =\frac1{N^2}\left(N\ln N+\sum_{i\ne j}V(t_i(u)-t_j(u))\right),
   \\ \overline D_N&=\int_0^1 D_N(u)\,du .
 \end{aligned}
~~~
The numerator is the squared chord product of the regular grid by the derivative of $z^N-1$. Hadamard on the Vandermonde matrix gives $D_N(u)\ge0$, with equality exactly for a rotated regular grid. Indeed orthogonality of the rows requires every ratio of distinct points to be a nontrivial $`N`$th root of unity.

**Theorem.** For all integers $M,N\ge1$ and every offset $u$,
~~~math
 \boxed{\displaystyle
 0\le D_{MN}(u)-\frac1M\sum_{j=0}^{M-1}D_N((j+u)/M)
             \le\left(1-\frac1M\right)\frac{L}{N}.}                   \tag{1}
~~~
For $M>1$ the lower bound is an equality only for a regular $MN$-point grid. In particular the averages increase along divisibility, and
~~~math
 \boxed{\displaystyle
 0\le\frac{\mathcal E(\lambda)}{d^2}-\overline D_N
                         \le\frac{L}{N}.}                              \tag{2}
~~~
Both differences are explicit averages of log Cauchy determinants below. The final section gives an almost exact correction for a list of $d$ directions at $N=d$.

## Two interlacing grids

For $u<v<u+1$ abbreviate $x_i=x_i(u)$ and $y_i=x_i(v)$. The points strictly interlace since
$t_i(u)<t_i(v)<t_{i+1}(u)$ with the cyclic lift at the endpoint. Set
~~~math
 C(u,v)_{ij}=\frac1{x_i-y_j},\qquad
 P(z)=\prod_i(z-x_i),\qquad R(z)=\prod_i(z-y_i).
~~~
We use the pair of bounds
~~~math
 \boxed{\begin{aligned}
 N\ln N+N V(A_N(v)-A_N(u))
    &\le \ln|\det C(u,v)|
    \\ &\le N\ln N+N V(v-u)+NL .
 \end{aligned}}                                                       \tag{3}
~~~
They also apply in reversed order by symmetry.

For the upper bound, if two ranks differ by $r\in(0,1)$ modulo one, their image gap is in $[\epsilon r,1-\epsilon(1-r)]$. Concavity of the sine on $[0,\pi]$ gives an image chord of length at least $2\epsilon\sin(\pi r)$. Hence each row of $C$ has squared norm at most
~~~math
 \frac1{4\epsilon^2}\sum_{j=0}^{N-1}
          \csc^2\!\left(\frac{\pi(j+v-u)}N\right)
          =\frac{N^2}{4\epsilon^2\sin^2(\pi(v-u))}.
~~~
The equality follows by differentiating the logarithmic derivative of the product formula for $\sin(\pi(v-u))$ over these $N$ shifted sines. Apply Hadamard.

For the lower bound put
~~~math
 \rho_i=\left|\frac{R(x_i)}{P'(x_i)}\right|,\quad
 \sigma_i=\left|\frac{P(y_i)}{R'(y_i)}\right|,\quad
 \gamma=\frac{R(0)}{P(0)}=e(A_N(v)-A_N(u)).
~~~
The difference of the two lifted sums lies strictly between zero and one by interlacing. We have
~~~math
 \sum_i\rho_i=\sum_i\sigma_i=|1-\gamma|,\qquad
       \prod_i\rho_i\sigma_i=|\det C(u,v)|^{-2}.                       \tag{4}
~~~
For the first assertion the complex numbers $R(x_i)/(x_i P'(x_i))$ have a common phase. Indeed in each difference use
$e(a)-e(b)=2i e((a+b)/2)\sin(\pi(a-b))$. The exponential factors in the ratio are independent of $i$, and the numerator has exactly one more negative sine than the denominator by interlacing. Evaluating the partial fractions for $R/P$ at zero gives sum $1-\gamma$. Interchanging the roles gives the other identity in absolute value. The product follows from the Cauchy determinant formula
~~~math
          |\det C|=\frac{\prod_{i\lt j}|x_i-x_j||y_i-y_j|}
                           {\prod_{i,j}|x_i-y_j|}.
~~~
For example, clearing denominators gives a polynomial alternating in each list of variables, of exactly the degree of the two Vandermonde products. The remaining constant has modulus one by taking the residue as $x_{N-1}$ approaches $y_{N-1}$ and inducting from $N=1$.

The arithmetic–geometric mean inequality on the two lists in (4) gives the lower bound in (3). More precisely let $U$ be the uniform probability vector on $N$ positions, $r_i=\rho_i/|1-\gamma|$, $s_i=\sigma_i/|1-\gamma|$, and $\mathrm{KL}(U\Vert r)=\sum_i U_i\ln(U_i/r_i)$. The excess over that lower bound is exactly
~~~math
       \frac N2\big(\mathrm{KL}(U\Vert r)+\mathrm{KL}(U\Vert s)\big).
                                                                         \tag{5}
~~~
In case of equality both lists are constant. Partial fractions then give
~~~math
 R=\gamma P+(1-\gamma)zP'/N,\qquad
 P=\gamma^{-1}R+(1-\gamma^{-1})zR'/N .
~~~
For every $0<j<N$ the composed multiplier on the coefficient of $z^j$ is
$|\gamma+(1-\gamma)j/N|^2<1$. Thus both grids are regular. Conversely two interlacing regular grids give equality on the lower side of (3).

## Every finite refinement

Define the symmetric function
~~~math
          F_N(u,v)=\ln|\det C(u,v)|-N\ln N-NV(v-u)
~~~
for offsets distinct modulo one. For $u_j=(j+u)/M$ the large grid is the union of the $M$ grids at these offsets. The exact difference in (1) is
~~~math
 D_{MN}(u)-\frac1M\sum_j D_N(u_j)
                 =\frac{1}{M^2N^2}\sum_{j\ne k}F_N(u_j,u_k).           \tag{6}
~~~
Indeed the log Cauchy determinant is the cross sum of $V$ between the two grids minus half the sum of their two internal ordered sums. Adding over ordered pairs of different grids gives the full ordered sum minus $M$ times the sum of the internal ordered sums. For the normalization use $\sum_{j\ne k}V(u_j-u_k)=-M\ln M$.

The upper bound of (3) gives $F_N\le NL$, proving the upper estimate in (1). For the lower estimate use
~~~math
 \sum_{j\ne k}V(A_N(u_j)-A_N(u_k))\ge-M\ln M
                      =\sum_{j\ne k}V(u_j-u_k),
~~~
again by the Vandermonde bound. The lower side of (3) now proves (1). For equality when $M>1$, each pair of grids has zero excess in (5), and the $M$ points $e(A_N(u_j))$ are regular. Each small grid is regular and its common $`N`$th power equals $(-1)^{N-1}e(A_N(u_j))$ by the product of its points. Thus the full grid is regular. Integrating (1) gives
~~~math
           0\le\overline D_{MN}-\overline D_N
                             \le (1-1/M)L/N .
~~~

## The exact integral

Let $u,v$ be independent uniforms on $[0,1)$. The integral version of (6) is
~~~math
 \boxed{\displaystyle
  \frac{\mathcal E(\lambda)}{d^2}-\overline D_N
       =\frac{\mathbb E F_N(u,v)}{N^2}
       =\frac{\mathbb E\ln|\det C(u,v)|-N\ln N}{N^2}.}                \tag{7}
~~~
In fact the expected cross sum is $N^2\mathcal E(\lambda)/d^2$ by splitting the two rank integrals into $N$ intervals apiece. The expected internal sum is $N^2\overline D_N-N\ln N$, and $\mathbb E V(v-u)=0$. All integrals converge by the chord bound and integrability of $V$.

The image of uniform measure under $A_N$ has a bounded density $f$ since the lower slope is $\epsilon$. Its log energy is nonnegative by the Fourier formula
~~~math
                 \mathbb E V(A_N(v)-A_N(u))
                      =\sum_{j\ge1}|\widehat f(j)|^2/j .
~~~
For example, expand $-\ln|1-r e(x)|$ and then let $r$ increase to one by $L^1$ convergence of the kernels. Consequently (3) and (7) prove (2). More precisely, the right side of (7) equals the energy of $f$ divided by $N$, plus the expectation of (5) divided by $N^2$.

## Spreading a list of directions

Take an integer $d\ge1$ and ordered real lifts $\theta_i$ with $\theta_{i+d}=\theta_i+1$. Repeated directions are allowed. Use
~~~math
         T(s)=(1-\epsilon)\theta_{\lfloor ds\rfloor}+\epsilon s,
             \qquad \epsilon=d/b,\qquad b\ge d .
~~~
Then $\lambda$ spreads one unit of mass uniformly over each interval
~~~math
      [(1-\epsilon)\theta_i+i/b,\ (1-\epsilon)\theta_i+(i+1)/b].
~~~
At $N=d$ changing $u$ merely rotates all points by a common angle. Thus $D_d(u)=D_d(0)$, computable from one product. We have the explicit two-sided error
~~~math
 \boxed{\displaystyle
 0\le d^2 D_d(0)+d\ln(b/d)-\mathcal E(\lambda)
                        \le d\big(\ln(2\pi)-3/2\big).}                 \tag{8}
~~~
In particular the term $d\ln(b/d)$ in this comparison cannot in general be dropped.

The lower inequality in (8) follows from (2). To prove the other side expand the energy using two independent offsets in the $d$ rank cells. For distinct cells $i<j$, the gap $t_j(v)-t_i(u)$ is in $(0,1)$ almost surely and has mean $t_j(0)-t_i(0)$. Since $V$ is convex on $(0,1)$, the expected contribution is at least that for the fixed grid. Each same-cell term has expectation
~~~math
 \mathbb E V(\epsilon(v-u)/d)
       \ge \ln(d/\epsilon)-\ln(2\pi)-\mathbb E\ln|u-v|
       =\ln(d/\epsilon)-\ln(2\pi)+3/2.
~~~
There are $d$ such terms. Adding them to the ordered cross sum $d^2 D_d(0)-d\ln d$ proves (8).

Finally for any divisor $N$ of $d$, put $m=d/N$. At offset $u=r/m$ the $N$ points use exactly the original indices $im+r$ for $0\le i<N$. Thus (1) gives
~~~math
         0\le d^2 D_d(0)-\frac{d^2}m\sum_{r=0}^{m-1}D_N(r/m)
                           \le d(m-1)\ln(b/d).                         \tag{9}
~~~
This permits keeping every $`m`$th rank and averaging only over the $m$ possible starts. For at least one start the loss is no larger than the same upper bound.
