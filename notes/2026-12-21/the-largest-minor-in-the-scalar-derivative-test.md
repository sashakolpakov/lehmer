# The largest minor in the scalar derivative test

## A sampling estimate for the two counts

In the [scalar observation test](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-prime-cycle-and-the-change-of-coordinates) take $B=2^k$, $m\le k$, $r=mk$ and a retained input with polynomial $Q$, roots $\alpha_i$ and $H=\ln M(Q)$. Assume $2H\le\ln 2-\delta$ for some fixed $\delta>0$. This holds with an absolute margin at the maximizers of either count for all sufficiently large $k$ by [the scalar estimates (5)–(6)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position).

Let $v_j$ be the column of coefficients of $X^j$ modulo $Q$ in the power basis. The first $m$ observations form the initial state $z$ and observation $j$ is $v_j^{\mathsf T} z$. Put

~~~math
 \begin{aligned}
 M_t&=\max_{0\le j_1<\cdots\lt j_m\lt m+t}
                |\det(v_{j_1},\ldots,v_{j_m})|,
 \\ G_Q(t)&=\frac{\ln M_t-tH}{m},\qquad
 D_Q=\ln m-\frac1m\ln|\mathop{\mathrm{disc}}Q|.
 \end{aligned}
~~~

Uniformly for $0\le t\le 2r$ and all sufficiently large $k$ depending on $\delta$,

~~~math
 \boxed{\displaystyle
     \frac{1}{\sqrt{\ln(3+t/m)}}\ \ll
      \frac{|Y_t|^{1/m} M_t^{1/m}}{B}\ \ll 1 .}                      \tag{1}
~~~

In particular, take any respective maximizing inputs $Q_b,Q_d$ for the coefficients $b_k,d_k$, each with its own $m$ and $r$. Write $R_k=\ln(d_k/b_k^2)$. With absolute implied constants,

~~~math
 \begin{aligned}
 R_k &\le G_{Q_d}(r)+\tfrac12\ln\ln(3+k)+O(1),
 \\ R_k &\ge 2G_{Q_b}(r)-G_{Q_b}(2r)-\tfrac12\ln\ln(3+2k)-O(1),
 \\ R_k &\ge G_{Q_b}(s)-O(1)
      \qquad (0\le s\le r/\ln k).
 \end{aligned}                                                       \tag{2}
~~~

Thus the short observation determinant already gives a lower bound up to an absolute additive error. A second estimate below expresses the loss in this determinant through close pairs of roots.

## Optimizing the weights of the observations

Let $K_t$ be the real body $`\{|v_j^{\mathsf T}z|<1:0\le j<N\}`$ with $N=m+t$. The [lattice comparison (4)](the-discriminant-in-the-scalar-trajectory-count.md#passing-between-integer-and-real-lists) gives $`|Y_t|^{1/m}\asymp B\mathop{\mathrm{vol}}(K_t)^{1/m}`$. Enforcing just the $m$ constraints attaining $M_t$ gives volume at most $2^m/M_t$.

Choose nonnegative weights $c_j$ of sum $m$ maximizing the determinant of

~~~math
                     W=\sum_{j\lt N}c_jv_jv_j^{\mathsf T}.
~~~

The matrix is positive definite since the first $m$ columns are a basis. Moving the weights towards mass $m$ at any one index gives nonpositive first derivative of the log determinant. Hence $v_j^{\mathsf T}W^{-1}v_j\le1$ for every $j$. Cauchy–Binet gives

~~~math
 M_t^2\le\det W\le M_t^2 \sum_{|I|=m}\prod_{j\in I}c_j
                         \le M_t^2\,m^m/m!\le e^m M_t^2 .             \tag{3}
~~~

The first inequality uses the competitor with unit weights on a maximizing minor.

For a centered real Gaussian of covariance $W^{-1}$ all scalar observations have variance at most one. The probability of exceeding $C\sqrt{\ln(3+t/m)}$ in absolute value at any specified position is at most $m/(2N)$ for sufficiently large absolute $C$. The [Gaussian strip inequality](the-discriminant-in-the-scalar-trajectory-count.md#a-gaussian-estimate-in-root-coordinates) now gives simultaneous success with probability at least $(1-m/(2N))^N\ge e^{-m}$. Its density is bounded by $(2\pi)^{-m/2}\sqrt{\det W}$. Rescaling the resulting volume bound proves (1).

To see the upper bound of (2) with only one logarithmic loss, write $U$ for the shift on initial states and let $V_+$ be its real expanding subspace. We have

~~~math
 \mathop{\mathrm{vol}}(K_r+U^rK_r)
       \ge e^{rH}\mathop{\mathrm{vol}}K_r .
~~~

Indeed over every point of the orthogonal projection of $K_r$ onto $V_+^\perp$, the sum contains a translate of $U^r(K_r\cap V_+)$. The latter section has volume $e^{rH}$ times that of $K_r\cap V_+$, and the central parallel section of a centrally symmetric convex body is maximal by Brunn–Minkowski. Integrate over the projection. The [volume inequality (5)](the-discriminant-in-the-scalar-trajectory-count.md#passing-between-integer-and-real-lists) therefore gives $`\mathop{\mathrm{vol}}K_{2r}\le 4^m e^{-rH}\mathop{\mathrm{vol}}K_r`$. Use (1) for the remaining factor of $|Y_r|^{1/m}$ in the denominator, all at the maximizing input for $d_k$. Ceilings cost a bounded factor.

For the first lower bound in (2) apply (1) directly to both counts at the maximizing input for $b_k$. For the last one put $F(t)=m^{-1}\ln(|Y_0|/|Y_t|)$. The [joining inequality (8)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-loss-that-survives-doubling-the-time) gives

~~~math
 R_k\ge 2F(r)-F(2r)-O(1)
     \ge F(s)-(s/r)F(r)-O(1).
~~~

Now (1) gives $F(s)\ge sH/m+G_{Q_b}(s)-O(1)$. The upper bound $F(r)\le rH/m+O(\ln k)$ follows from (1), the [first minor bound in (9)](the-discriminant-in-the-scalar-trajectory-count.md#the-loss-from-joining-two-intervals-increases-up-to-a-constant) and $D_Q\le\ln m$. This proves (2).

## The deficit from pairs of roots

The following estimate uses only a monic separable unit polynomial with $H\le1/2$. It applies independently of the prime and the box. For an integer $J\ge2$ with $J\le m$ and $mJ\le m+t$, put

~~~math
    u_i=\ln|\alpha_i|,\qquad \rho_i=J^{-1}+|u_i|,\qquad
    P_Q(J)=\frac1{2m}\sum_{i\lt j}
       \ln\left(1+\frac{C\rho_i\rho_j}{|\alpha_i-\alpha_j|^2}\right)
~~~

where $C$ is a sufficiently large absolute constant. Then

~~~math
 \boxed{\displaystyle
       \frac{D_Q}{2}-P_Q(J)-O(1+m/J)
        \ \le\ G_Q(t)\ \le\ \frac{D_Q}{2}+O(1).}                      \tag{4}
~~~

The coefficient of each very small log distance in $P_Q(J)$ matches its coefficient in $D_Q/2$. In fact their difference is

~~~math
 \frac12\ln m-\frac1{2m}\sum_{i\lt j}
             \ln\big(|\alpha_i-\alpha_j|^2+C\rho_i\rho_j\big).
~~~

The upper estimate in (4) is Hadamard as in [the first bound of (9)](the-discriminant-in-the-scalar-trajectory-count.md#the-loss-from-joining-two-intervals-increases-up-to-a-constant).

Here are two consequences for (2), using $m$ at $Q_b$. For $m\ge2$,

~~~math
 \begin{aligned}
 R_k &\ge \tfrac12 D_{Q_b}-2P_{Q_b}(m)-\tfrac12\ln\ln(3+2k)-O(1),
 \\ R_k &\ge \tfrac12 D_{Q_b}-P_{Q_b}(J)-O(1+m/J)
        &&\left(2\le J\le \min\{m,k/\ln k\}\right).
 \end{aligned}                                                       \tag{5}
~~~

For the first take $J=m$ at duration $r$, possible since $m\le k$. For the second use duration $s=m(J-1)$. For example if $m\le k/\ln k$ and $P_{Q_b}(m)=O(1)$, the full half defect at the first maximizer is a lower bound for $R_k$ up to a bounded additive loss. The estimates do not control the defect or the pair sum uniformly at the maximizing inputs.

## Local polynomials on the disk

We prove (4). We will interpolate one root at a time, first arranging the roots in decreasing order of $\rho_i$. Write $\theta_i=\arg\alpha_i$, let $\delta_{ij}$ be their angular distance modulo $2\pi$, and use

~~~math
        c_{ij}=\frac{\rho_i\rho_j}
                    {(\rho_i+\rho_j)^2+\delta_{ij}^2},
        \qquad Z_i=1+\sum_{j\ne i}c_{ij}.
~~~

All root moduli and reciprocals lie in $[e^{-1/2},e^{1/2}]$. In particular if $x_{ij}=\rho_i\rho_j/|\alpha_i-\alpha_j|^2$ then $c_{ij}\ll x_{ij}/(1+x_{ij})$.

Define

~~~math
 L(w)=\sum_{a=0}^{J-1}l_a w^a,\qquad
 l_a=\frac{(J-a)^2}{\sum_{b=1}^J b^2}
 \quad(0\le a\lt J),\qquad l_a=0\quad(a\ge J).
~~~

On $|w|\le1$ one has

~~~math
 \begin{aligned}
 |1-L(w)|&\le1,\qquad |1-L(w)|\gg\min(1,J|1-w|),
 \\ |L(w)|&\ll\min(1,1/(J|1-w|)),
 \\ |L'(w)|&\ll \min(J,1/(J|1-w|^2)).
 \end{aligned}                                                       \tag{6}
~~~

For the first inequality consider $2\Re L-|L|^2$ on the circle. Its Fourier coefficients at frequencies $\pm a$, $a>0$, are $d_a=l_a-\sum_{b\ge0}l_bl_{a+b}$. Its constant coefficient is $d_0+l_0$. The sequence $d_a$ has nonnegative second forward differences since the second differences of $l_a$ are nonincreasing. A finitely supported sequence with that property is a nonnegative sum of the sequences $(s-a)_+$ for positive integers $s$. Their symmetric Fourier series are $|1+w+\cdots+w^{s-1}|^2$ on the circle. This proves the claim by the maximum principle.

The next bounds used below follow by differencing the coefficients once and twice. In detail the total variation of the $l_a$ extended by zero is $O(1/J)$, and their second differences away from the starting jump have total absolute value $O(1/J^2)$. Thus

~~~math
          L(w)=\frac{l_0}{1-w}
                    +O\big(1/(J^2|1-w|^2)\big).
~~~

The second differences of the coefficients $(a+1)l_{a+1}$ of $L'$ extended by zero have total absolute value $O(1/J)$, directly from the cubic formula. These estimates give the last two lines of (6) together with the trivial absolute sums.

For the remaining lower bound of (6), near $w=1$ use $L'(1)\asymp J$ and $\sup |L''|\ll J^2$, and for large $J|1-w|$ use the bound on $|L|$. On any compact intermediate range $0<c\le J|1-w|\le C'$ a contradiction sequence with $J\to\infty$ has $J(1-w)\to z$ after passage to a subsequence, with $\Re z\ge0$, $z\ne0$. Then $L(w)$ tends to $`\int_0^1 3(1-y)^2 e^{-zy}\,dy`$, of modulus strictly less than one. For each bounded $J$ compactness suffices since $L(w)=1$ requires $w=1$.

For a target index $i$ set $\beta_j=\alpha_j$ for all $j$ if $|\alpha_i|\le1$, and $\beta_j=1/\alpha_j$ for all $j$ otherwise. Thus $a=\beta_i$ lies in the closed disk. For $j<i$ use the polynomial

~~~math
      f_j(z)=
       \begin{cases}
          1-L(z/\beta_j), &|\beta_j|\ge1,\\[2mm]
          \displaystyle\frac{z-\beta_j}{1-\overline{\beta_j}z}
                         (1-L(\overline{\beta_j}z)), &|\beta_j|<1 .
       \end{cases}
~~~

The denominator cancels since $L(1)=1$. Each polynomial has degree at most $J-1$, vanishes at $\beta_j$ and has modulus at most one on the unit disk. We claim, for an absolute $C_1$,

~~~math
      -\ln |f_j(a)|\le O(1/J)+\tfrac12\ln(1+C_1 x_{ij}).              \tag{7}
~~~

Indeed let $w$ denote the argument of $L$ at $a$ in the applicable formula. If $|1-w|\le C_2/J$ for a fixed large absolute $C_2$, then (6) gives $|f_j(a)|\gg J|\alpha_i-\alpha_j|$, with cancellation of $|1-w|$ in the second case. This suffices since $\rho_i,\rho_j\ge 1/J$. Otherwise $|L(w)|\le1/2$. Using the expansion for $L$ above and $2\Re(1/(1-w))=1+(1-|w|^2)/|1-w|^2$ gives

~~~math
   -\ln|1-L(w)|\le \Re L(w)+O(|L(w)|^2)
     \ll \frac1J+\frac{1-|w|+J^{-1}}{J|1-w|^2}
     \ll \frac1J+c_{ij}.
~~~

Here $|w|=\exp(-|u_i|-|u_j|)$ and $|1-w|^2\asymp(\rho_i+\rho_j)^2+\delta_{ij}^2$ in this range. The reciprocal squared modulus of the extra factor in the second case is

~~~math
          1+\frac{(1-|a|^2)(1-|\beta_j|^2)}{|a-\beta_j|^2}
                \le 1+O(x_{ij}).
~~~

This proves (7), since for fixed $A,B>0$ one can choose $C_1$ with $\ln(1+Ax)+Bx/(1+x)\le \ln(1+C_1x)$ on $x\ge0$. For instance, bound $\exp(By)$ by its chord on $0\le y\le1$.

On the unit circle write

~~~math
 K_j(\theta)=\frac{\rho_j}
                {\rho_j^2+\mathop{\mathrm{dist}}(\theta,\arg\beta_j)^2}
~~~

with distance modulo $2\pi$. There we also have

~~~math
                         |f'_j(e^{i\theta})|\ll K_j(\theta).          \tag{8}
~~~

For the derivative of $L$ use (6). For the derivative of the extra factor, putting $b=\beta_j$, the product to bound is

~~~math
   \frac{1-|b|^2}{|1-\bar b e^{i\theta}|^2}
            |1-L(\bar b e^{i\theta})|
   \ll\frac{(1-|b|)\min(1,J|1-\bar b e^{i\theta}|)}
              {|1-\bar b e^{i\theta}|^2}.
~~~

At distance $|1-\bar b e^{i\theta}|\le1/J$ this is $O(J)$ and otherwise it is $O(K_j(\theta))$, proving (8).

## Sampling the initial and final observations together

Put $\ell_i=\lfloor 1/\rho_i\rfloor$, between one and $J$. Let $g_i(z)$ be the polynomial $L(e^{-i\arg a}z)$ with length $\ell_i$ in place of $J$, using the constant one for length one. Then $g_i(a)\ge e^{-1}$, since every power used at the target has modulus at least $e^{-1}$. On the unit circle $|g_i|^2\ll \rho_i K_i$ by the bound on $L$ in (6). With normalized angular integration we have $\int |g_i'|^2\ll1/\rho_i$ by summing squared coefficients of the derivative. Form

~~~math
               p_i(z)=g_i(z)\prod_{j\lt i} f_j(z)
                        =\sum_{h\lt N} b_{ih}z^h .
~~~

Indeed its degree is at most $m(J-1)<N$. All these factors have supremum at most one. The following two norm estimates will keep the cost of sampling under control,

~~~math
 \begin{aligned}
       \sum_h |b_{ih}|^2 &\ll \rho_i,
       \\ \sum_h h^2|b_{ih}|^2 &\ll
            \frac1{\rho_i}\left(1+\sum_{j\lt i} c_{ij} Z_j\right).
 \end{aligned}                                                       \tag{9}
~~~

The first follows by integration using $\int K_i\ll1$. For the second apply the product rule, (8) and Parseval. In addition to the derivative of $g_i$ the cost is at most a constant times

~~~math
         \int \rho_i K_i\left(\sum_{j\lt i}K_j\right)^2.
~~~

For all $j,l$, including equal indices, the triangle inequality gives

~~~math
             K_j K_l\ll c_{jl}(K_j/\rho_j+K_l/\rho_l).
~~~

Indeed the sum of the two kernel denominators dominates $(\rho_j+\rho_l)^2+\delta_{jl}^2$ up to a constant. Thus $\int K_iK_j\ll c_{ij}(1/\rho_i+1/\rho_j)$. Since $\rho_j,\rho_l\ge\rho_i$ for all the terms of the square, applying these two inequalities proves (9).

Choose a probability distribution on $0\le h<N$ proportional to

~~~math
       \frac1J\left(\frac1{1+(h/J)^2}
                     +\frac1{1+((N-1-h)/J)^2}\right)
~~~

and write $w_h$ for its weights. The sum before normalization is bounded above by an absolute constant. Therefore, with $A_i=\sum_h |b_{ih}|^2/w_h$, equation (9) gives

~~~math
                A_i\ll J\rho_i\left(1+\sum_{j\lt i} c_{ij} Z_j\right).
~~~

The weights are symmetric under reversal. We claim

~~~math
                   \sum_i\ln^+ A_i\ll m+\sum_{i\lt j}c_{ij}.            \tag{10}
~~~

First, $\sum_i \ln(J\rho_i)\le J\sum_i|u_i|=2JH\le m$. To handle the other factor use kernels $K_i$ with their original centers $\theta_i$ for every $i$. This only undoes a simultaneous reflection of all centers in some of the integrals above. Set $D=\sum_i K_i$ and $T=\sum_i Z_i K_i$. On the arc of radius $\rho_i$ about $\theta_i$ we have $c_{ij}\ll\rho_i K_j$ whenever $j<i$, since $\rho_i\le\rho_j$. Consequently on that arc

~~~math
        \ln\left(1+\sum_{j\lt i}c_{ij}Z_j\right)
            \le O(1)+\ln(J\rho_i)+\ln(1+T/J).
~~~

Average over the arc, whose probability density is bounded by an absolute constant times $K_i$, and sum in $i$. The remaining integral is bounded by

~~~math
       \int D\ln(1+T/J)\ll \int D^2/J+\int T
                           \ll m+\sum_{i\lt j}c_{ij}.
~~~

For the first step use $\ln^2(1+x)\ll x$ and the arithmetic-geometric mean inequality. For the second use the bound on $\int K_i K_j$ with $1/\rho_i,1/\rho_j\le J$. This proves (10).

Finally let $V$ have columns $`(\sqrt{w_h}\alpha_i^h/R_i^{N-1})_{h\lt N}`$, with $R_i=\max(1,|\alpha_i|)$. For the $`i`$th column use the linear functional with entries $b_{ih}/\sqrt{w_h}$ when $|\alpha_i|\le1$. Otherwise use the reversed entries, which evaluate the polynomial $z^{N-1}p_i(1/z)$ before the column normalization. In both cases the functional has norm $\sqrt{A_i}$, vanishes on all previous columns and takes absolute value $|p_i(a)|$ on its target. Orthogonalizing the columns, (7) and (10) imply

~~~math
 \begin{aligned}
   \tfrac12\ln\det(V^*V)
     &\ge \sum_i(\ln|p_i(a)|-\tfrac12\ln A_i)
     \\ &\ge -O(m+m^2/J)-\tfrac12\sum_{i\lt j}\ln(1+C x_{ij}).
 \end{aligned}
~~~

Here $a$ is the target for each $i$ separately. We increased $C$ to absorb $O(\sum_{i<j}c_{ij})$, just as in (7). On the other hand Cauchy–Binet gives

~~~math
     \det(V^*V)
       \le \frac{M_t^2|\mathop{\mathrm{disc}}Q|}{m!}\,e^{-2(N-1)H}.
~~~

Indeed each selected unweighted power determinant factors into a Vandermonde and the determinant of the selected $v_h$, and $\sum_{|I|=m}\prod_{h\in I} w_h\le1/m!$. Comparing the two estimates with $\ln(m!)\ge m\ln m-m$ proves (4).

## A sum of squared angular observations

For any absolute constant $\lambda$ sufficiently large, define

~~~math
 \mathcal A_Q(J)=\frac{1}{2m}\sum_{n\ge1}
       \frac{e^{-2\lambda n/J}}{n}
        \left|\sum_i e^{-\lambda n|u_i|+in\theta_i}\right|^2.
~~~

Then (4) also gives

~~~math
                 G_Q(t)\ge\mathcal A_Q(J)-O_\lambda(1+m/J).         \tag{11}
~~~

Indeed take $\lambda$ so large that for $i\ne j$

~~~math
 \begin{aligned}
 |\alpha_i-\alpha_j|^2+C\rho_i\rho_j
 &\le 2 e^{u_i+u_j}
       \big(\cosh(\lambda(\rho_i+\rho_j))-\cos(\theta_i-\theta_j)\big)
 \\ &=e^{u_i+u_j+\lambda(\rho_i+\rho_j)}
      \left|1-e^{-\lambda(\rho_i+\rho_j)+i(\theta_i-\theta_j)}\right|^2 .
 \end{aligned}
~~~

The inequality follows by writing the squared distance with $\cosh(u_i-u_j)$ and using $\cosh b-\cosh a\ge(b^2-a^2)/2$ for $b\ge a\ge0$. In the lower bound on $D_Q/2-P_Q(J)$ the linear $u_i$ sum to zero and the linear $\rho_i$ cost $O_\lambda(1+m/J)$ since $\sum_i\rho_i=m/J+2H$. Expand the negative log modulus of the last factor in its absolutely convergent Fourier series. Including the diagonal gives $\mathcal A_Q(J)$ and the diagonal cost is at most $\tfrac12\ln J+O_\lambda(1)$, absorbed by the initial $\tfrac12\ln m$. This proves (11).

In particular at $Q_b$, uniformly for $2\le J\le m$, combining the joining bound in the proof of (2) at $s=m(J-1)$ with (1) and (4) gives

~~~math
    R_k\ge \mathcal A_{Q_b}(J)
       -\frac{J-1}{2k}\big(D_{Q_b}+\ln\ln(3+k)\big)
       -O_\lambda(1+m/J).
~~~

This estimate tests any number of angular frequencies at once, since every summand is nonnegative. It leaves a loss from shortening the interval when the degree is close to $k$.
