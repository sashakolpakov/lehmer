# The Abel series of the delay at an intrinsic width

## Two minima and a positive series

For a nontorsion algebraic unit $\alpha$ let $Y_n(\alpha)$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. For $j\ge0$ take

~~~math
          s_j=2^{-j}\min_\alpha\ln Y_{2^j}(\alpha),\qquad
          t_j=\ln(1/s_j).
~~~

For all sufficiently large $j$, $s_j$ equals the [ordinary minimum in a prime cycle](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) at prime bit length $2^{2j}$. Having $\lim s_j>0$ is equivalent to uniform exponential growth of ordinary subset sums at all sufficiently large primes at their own bit length, for multipliers of order at least that length.

For a monic integral polynomial $F$ with unit constant term write $d_F=\deg F$, $H_F=\ln M(F)$, and

~~~math
      E_F(w)=\tfrac12\ln\det\mathop{\mathrm{Gram}}(F,TF,\ldots,T^{w-1}F)
                                -wH_F
~~~

in the Euclidean coefficient metric. Allow products and repeated factors. For $0<H_F<1$ set

~~~math
 w(F)=\min\{w\ge d_F:E_F(w)\le w\},\qquad
 \lambda_i=\min\big(\{1\}\cup\{H_F:w(F)\le2^i\}\big),\qquad
 a_i=\ln(1/\lambda_i) .
~~~

Here $w$ is integral and $i\ge0$. The cutoff $w(F)$ exists by the width comparison below. Each minimization is finite since the coefficient at position $k$ has magnitude at most $e\binom{d_F}k$ and $d_F\le2^i$.

At each integer $r\ge1$ measure the length $u_{i,r}$ of the part of the level interval $[r,r+1]$ reached by the second minimum but still ahead of the first. Put

~~~math
 \begin{aligned}
    u_{i,r}&=(\min(a_i,r+1)-\max(t_i,r))_+,
    \qquad L_r(u)=r+\ln(1/u)\quad (0\lt u\le1),
    \\ B_r&=(\ln2)\sum_{i\ge0}\frac{u_{i,r}}{L_r(u_{i,r})},
    \qquad \mathcal A(z)=\sum_{r\ge1}\frac{B_r}{r}z^r .
 \end{aligned}
~~~

Zero lengths contribute zero throughout. The logarithm of the reciprocal length matters when an interval is traversed in many small steps.

**Theorem.** Each $B_r$ is finite. Put $t_\infty=\lim_j t_j$, allowing infinity, and $P_r=(\min(t_\infty,r+1)-r)_+$. With an absolute implied constant,

~~~math
      \boxed{\displaystyle B_r=P_r\left(1+O\left(\frac{\ln r}{r}\right)\right)
                                    \qquad (r\to\infty).}             \tag{1}
~~~

Under uniform exponential growth $\mathcal A$ is a polynomial. If uniform growth fails, $P_r=1$ for every $r$ and

~~~math
      \mathcal A(z)=-\ln(1-z)+G(z),\qquad
          \sum_{r\ge0}|[z^r]G(z)|<\infty .                            \tag{2}
~~~

The identity holds on $|z|<1$. In particular $\mathcal A(x)+\ln(1-x)$ has a finite limit as $x\uparrow1$ in the second case. A strict upper bound below one for the liminf of $B_r$, or for the liminf of $\mathcal A(x)/\ln(1/(1-x))$, would prove uniform growth. We do not establish such an upper bound. The estimates do not assume any particular speed at which the minima might tend to zero.

## Comparing the two widths

Concatenation and inclusion of prefixes give

~~~math
               0\le t_{j+1}-t_j\le\ln2.
~~~

We use two inequalities. First, for every $i,k\ge0$,

~~~math
                 s_{i+k}\le\lambda_i+C(1+k)2^{-k}.                    \tag{3}
~~~

Indeed the [width comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test), taking its frequency cutoff equal to its smaller width, gives for $N\ge b\ge A d_F$ with $A$ a sufficiently large absolute integer,

~~~math
      E_F(N)+d_F\ll
       \frac{\ln(N/d_F)}{\ln(b/d_F)}(E_F(b)+d_F).
~~~

Taking $b=A d_F$ proves existence of $w(F)$. The excess is nonnegative, nondecreasing and subadditive. Indeed each new orthogonal residual is a monic multiple of $F$, so has norm at least $M(F)$ by Jensen, and restricting the preceding shifts to a final block gives the subadditive bound. If $w(F)\le2^i$, take $b=A2^i$. Subadditivity and monotonicity give $E_F(b)\le\lceil b/w(F)\rceil w(F)\le2b$. Thus $E_F(2^{i+k})\ll (1+k)2^i$, also when $2^{i+k}<b$ by monotonicity.

Take $F$ attaining $\lambda_i<1$ and a nontorsion root of $F$. At width $N=2^{i+k}$ the [remainder bound (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) bounds the log number of its binary readings by $NH_F+O(E_F(N)+d_F)$. This proves (3), which is immediate when $\lambda_i=1$.

Second, when $s_j$ is sufficiently small, there is a polynomial $F$ with

~~~math
      H_F\le s_j,\qquad
      w(F)\ll 2^j(s_j-s_{j+1}).                                      \tag{4}
~~~

Use a minimizing unit at width $n=2^j$. For its polynomial $F$ from the [two-block bounds (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), put $X=n(s_j-H_F)$. Then $0<H_F\le s_j$ and

~~~math
           d_F+E_F(n)\ll X\ll n(s_j-s_{j+1}).
~~~

The last inequality uses that the cost of the minimizing unit read at $2n$ is at least $2n s_{j+1}$. Taking $w=\lceil C_0 X\rceil$ with sufficiently large fixed $C_0$ gives $d_F\le w\le n$ for small $s_j$, and $E_F(w)\le E_F(n)\le w$. This proves (4).

## Splitting the delay among the steps of the first minimum

Fix $r$ and abbreviate $u_i=u_{i,r}$. For $j\ge1$ let

~~~math
   v_j=|[t_{j-1},t_j]\cap[r,r+1]|,\qquad
   m_{ij}=|[t_{j-1},t_j]\cap[r,r+1]\cap(-\infty,a_i]|\quad(j>i).
~~~

Here $|\cdot|$ denotes length. By (3), $a_i\le t_\infty=\lim_j t_j$ for every $i$. Hence

~~~math
             u_i=\sum_{j>i}m_{ij},\qquad 0\le m_{ij}\le v_j,
                   \qquad\sum_j v_j\le1 .                             \tag{5}
~~~

In fact $\sum_j v_j=P_r$ since $t_0=\ln(1/\ln2)<1$. Endpoint equalities have zero length. These formulas allow jumps of $a_i$ across entire levels. For fixed $r$ we have $u_i\to0$, also when $t_\infty$ is finite.

For $k\ge0$ the row tail has the uniform bound

~~~math
       \sum_{j>i+k}m_{ij}
          \le(\min(a_i,r+1)-t_{i+k})_+
          \le e^{r+1}(s_{i+k}-\lambda_i)_+
          \ll e^r(1+k)2^{-k}.                                       \tag{6}
~~~

The middle bound follows by integrating $e^{-y}$ up to $\min(a_i,r+1)$. The last bound is (3).

## An upper estimate at one level

Use $L_i=L_r(u_i)$ and $M_j=L_r(v_j)$ on positive lengths. First consider only rows with $L_i$ larger than a sufficiently large absolute constant. Put

~~~math
                 K_i=\left\lceil\frac{L_i+3\ln L_i}{\ln2}\right\rceil .
~~~

In (5) discard $j>i+K_i$. This costs $O(u_i/L_i^2)$ by (6). Among the remaining columns discard those with $M_j>L_i+3\ln L_i$. Each costs at most $v_j<u_i/L_i^3$, so the same total error suffices.

For a fixed $j$ consider the remaining entries. Those with $L_i\le M_j+3\ln M_j$ also satisfy $L_i\ge M_j-3\ln M_j$. Thus

~~~math
                1\le j-i\le\frac{M_j+O(\ln M_j)}{\ln2}.
~~~

Since $m_{ij}\le v_j$, their total contribution to $\sum_i(\ln2)m_{ij}/L_i$ is at most $(1+O(\ln M_j/M_j))v_j$. For the other entries group by $b=\lfloor L_i-M_j\rfloor\ge\lfloor3\ln M_j\rfloor$. In each such group $m_{ij}\le u_i\le e^{-b}v_j$, $L_i\ge M_j+b$, and there are $O(M_j+b)$ choices of $i$ since $j-i\le K_i$. Summing over $b$ costs $O(v_j/M_j^3)$.

For large $r$, all positive lengths satisfy $L_i,M_j\ge r$. Apply these estimates to any finite collection of rows. The discarded row errors after division by $L_i$ cost at most $O(r^{-2})$ times the original sum over that collection and can be absorbed. By (5) and monotone convergence,

~~~math
                    B_r\le P_r(1+O(\ln r/r)).                        \tag{7}
~~~

For any remaining fixed $r$, omit finitely many initial rows so that $L_i$ is sufficiently large and every column $j>i$ with $v_j>0$ has $M_j$ sufficiently large. This is possible since $u_i\to0$ and $\sum_j v_j\le1$. The same absorption and column bounds give finiteness. If uniform growth holds, $t_\infty<\infty$, so $a_i\le t_\infty$ makes every level above it empty.

## A lower estimate preserving the first and last steps

Take $r$ sufficiently large and $P_r>0$. For each $j$ with $v_j>0$, we have $s_j\le e^{-r}$. Take $F$ from (4) and $i_j=\lceil\log_2 w(F)\rceil$. Put $\delta_{j+1}=t_{j+1}-t_j$, which is positive by (4). Using $s_j-s_{j+1}\le e^{-t_j}\delta_{j+1}$ gives

~~~math
          (j-i_j)\ln2
             \ge r+\ln(1/\delta_{j+1})-O(1)
             \ge M_j-\ln^+(\delta_{j+1}/v_j)-O(1).                  \tag{8}
~~~

Here $\ln^+ x=\max(0,\ln x)$. For $i_j\le i<j$ we have $a_i\ge t_j$, so $m_{ij}=v_j$ and $L_i\le M_j$. These entries contribute at least $v_j(j-i_j)\ln2/M_j$ to $B_r$.

The total error from (8) is $O(P_r/r)$. Indeed $v_j\ln^+(\delta_{j+1}/v_j)\le\delta_{j+1}$, and

~~~math
            \sum_{j:v_j>0}\delta_{j+1}\le(1+2\ln2)P_r.
~~~

For the last bound let $j_0$ be the first index with $v_j>0$. If $t_\infty\le r+1$, the sum is at most $t_\infty-t_{j_0}\le P_r$. Otherwise $P_r=1$ and there is a last index $j_1$ with $v_j>0$. The sum is at most $t_{j_1+1}-t_{j_0}$, where $t_{j_0}\ge r$ and $t_{j_1+1}\le r+1+2\ln2$. Thus no assumption on the size of the clipped first or last step is necessary. Since $\sum v_j=P_r$, we obtain $B_r\ge P_r(1-O(1/r))$. This and (7) give (1). Dividing the error by $r$ gives the absolute summability in (2).

## A one-sided estimate with the doubling slopes themselves

Let $c_k$ be the [limiting progression length per bit](../2026-12-20/the-longest-geometric-progression-in-a-set-of-small-doubling.md#the-formula) for doubling at most $2^k$. Put

~~~math
     a_i'=\ln\frac{2c_{2^i}}{\ln2},\qquad
     u'_{i,r}=(\min(a_i',r+1)-\max(t_i,r))_+ .
~~~

Under failure of uniform growth we have

~~~math
      \boxed{\displaystyle
       (\ln2)\sum_{i\ge0}
         \frac{u'_{i,r}}{4r/3+\ln r+\ln(1/u'_{i,r})}
                         \ge 1-O(1/r).}                              \tag{9}
~~~

Only finitely many rows at each $r$ are nonzero in this case, since $t_i\to\infty$. Under uniform growth all sufficiently high levels are empty by boundedness of $c_k$.

Indeed the [degree estimate (8) at a minimizing unit](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) gives its degree $d$ at $2^j$ as

~~~math
              d\ll X\,s_j^{1/3}/t_j
                   \ll 2^j e^{-4t_j/3}\delta_{j+1}/t_j .
~~~

Its log measure is at most $s_j$ by the common polynomial in (4). The slope formula gives $a_i'\ge t_j$ whenever $2^i\ge d$. Thus replacing $i_j$ by $\lceil\log_2 d\rceil$ in (8) gives the same inequalities with $r$ in the first lower bound replaced by $4r/3+\ln r$, and with the same replacement in $M_j$. Counting the full column entries and the endpoint errors as before proves (9). No upper bound matching (9) for the doubling slopes is asserted.

## A bounded difference and its Tauberian converse

Put $D_a(y)=\mathcal A(e^{-y})-\mathcal A(e^{-ay})$ for $a>1$, $y>0$. For the coefficients above, as $y\downarrow0$,

~~~math
    D_2(y)=
       \begin{cases}
         O(y) & \text{under uniform growth},
         \\ \ln 2+O(y\ln^2(1/y)) & \text{if uniform growth fails}.
       \end{cases}                                                    \tag{10}
~~~

In the first case the series is a polynomial. In the second case the logarithm contributes $\ln(1+e^{-y})$. For the remainder use $|[z^r]G(z)|\ll \ln(2r)/r^2$ from (1), multiply by $\min(ry,1)$, and split at $r=1/y$. In particular it would suffice to prove

~~~math
      \liminf_{y\downarrow0}\ \sum_{r\ge1}
           \frac{B_r}{r}\, e^{-ry}(1-e^{-ry})<\ln 2.                  \tag{11}
~~~

A strict saving along one sequence is enough. The sharp sum $\sum_{N\le r<2N}B_r/r$ has the same two possible limits by (1). We do not prove the saving.

Here is the precise converse for general nonnegative coefficients $b_r$ in place of $B_r$, assuming convergence in the open disk. If $D_2(y)\to b\ln 2$ and $D_3(y)\to b\ln 3$ for some finite $b$, then for each $0<A<B<\infty$,

~~~math
                \sum_{A\le ry\lt B}\frac{b_r}r\longrightarrow b\ln(B/A).
                                                                         \tag{12}
~~~

To prove it allow $a>0$ in the definition of $D_a$. The identity $D_{ac}(y)=D_a(y)+D_c(ay)$ gives $D_a(y)\to b\ln a$ for every $a=2^j3^k$ with $j,k$ integers, including negative exponents by inversion. These $a$ are dense in the positive reals since $\ln2/\ln3$ is irrational. Indeed pigeonholing the fractional parts of multiples of this ratio supplies arbitrarily small positive spacings in the additive group of the logarithms. Monotonicity of $D_a(y)$ in $a$ now gives this limit for every positive $a$.

Place mass $(b_r/r)e^{-ry}(1-e^{-ry})$ at $u=e^{-ry}$ on $[0,1]$. The moment of order $k\ge0$ of this measure is $D_{(k+2)/(k+1)}((k+1)y)$, which converges to $b\ln((k+2)/(k+1))$. These are the moments of the image of

~~~math
                   b\, e^{-v}(1-e^{-v})\,dv/v,\qquad v>0
~~~

under $u=e^{-v}$. This follows by integrating $e^{-tv}$ first over $k+1\le t\le k+2$, then over $v>0$. The masses are bounded by the zeroth moment estimate. Polynomial approximation therefore gives weak convergence. On the interval with endpoints $e^{-B},e^{-A}$ the weight $1/(u(1-u))$ is bounded and the limiting measure has no atoms at either endpoint. Integrating with this weight proves (12).

The converse recovers sums over fixed ratios of levels. The individual estimate (1) uses the two width inequalities (3) and (4) as additional input. That extra information is why the single dilation in (10) suffices here.
