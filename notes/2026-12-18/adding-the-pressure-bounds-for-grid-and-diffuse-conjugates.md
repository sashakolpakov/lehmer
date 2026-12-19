# Adding the pressure bounds for grid and diffuse conjugates

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, and use Haar probability on the character torus of $\mathbb Z[\alpha]$. Write $y_j$ for the angle in radians at $\alpha^j$ and set

~~~math
 F(\mathbf s)=\int\exp\left(\sum_j s_j\cos y_j\right),\qquad
 P(t)=\lim_{n\to\infty}\frac1n\ln F(t\mathbf1_{[0,n)}).
~~~

We give an additive bound for two disjoint conjugation-invariant lists of contracting conjugates, of respective log masses $h,g\asymp H$ as $H\to0$. The mass of a list is the sum of $-\ln|z|$ over its elements. The width limit defining $P$ is taken at each fixed unit.

* The **grid list** has $r$ elements

~~~math
 z_i=\exp(-2\pi\mathrm i k_i/m)\exp(-(a_i+\mathrm i w_i)h/r),
 \qquad k_i\in\mathbb Z,\qquad a_i>0,\quad w_i\in\mathbb R,
 \qquad\sum_i a_i=r ,
~~~

with a positive integer $m$, a fixed $C\ge1$, and

~~~math
       \Delta=mh/r\to0,\qquad
       \max_{b\bmod m}\sum_{i:k_i\equiv b\bmod m} a_i\le C.
~~~

* For the **diffuse list**, let $V$ be the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of the sequences $(z^j)_{j\ge0}$ for its elements. Let $u_i=\Pi_V e_i$ and $v=u_0/(1-e^{-2g})$. Assume

~~~math
                            g\sum_{j\ge1} v_j^4=o(1).                  \tag{1}
~~~

* Assume the two lists have separated time scales in the following sense. There exists $D_0\to\infty$ such that

~~~math
 \ln(2+\max_i |w_i|)=o(D_0),\qquad
 D_0\le\frac{\ln(1/\Delta)}{20(C+1)},\qquad
 \left\|\sum_{0\le i< D_0 r/h}u_i u_i^*\right\|=o(1).                 \tag{2}
~~~

The last norm is the largest fraction of the squared norm of a nonzero vector in $V$ lying in the indicated prefix. For bounded $w_i$ it suffices that this fraction tend to zero at length $Lr/h$ for every fixed $L$. We give a spacing criterion at the end.

**Theorem.** Under these assumptions,

~~~math
          \boxed{P(h+g)=o(H),\qquad
                 P(t)\le(t-h-g)_++o(H)\quad(t\ge0).}                \tag{3}
~~~

In particular, if $h+g=H-o(H)$ this gives $P(H)=o(H)$, and [the pressure and signed-return estimates](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) follow. Applying the two earlier estimates separately only gives the threshold $\max(h,g)$.

A [degree criterion](#a-degree-criterion-with-no-spacing-hypothesis) gives the full sum with no separation assumption on individual angles. For example, assume there are no torsion quotients of distinct conjugates, the grid errors are bounded, $r=o(d/\ln(2d))$ at degree $d$, and all other contracting rates are $O(H/d)$. Then $P(H)=o(H)$.

The [arbitrary-angle corollary](#adding-the-largest-rates-to-the-light-roots-at-arbitrary-angles) adds the mass of the largest $`R_*`$ contributions to the mass of the light roots, with $`R_*\to\infty`$ and no hypotheses on angular spacing or grid approximation.

The idea is to retain the probability law of the prefix given a return. Its relative entropy against a product law pays for expansion on the grid list. The Fourier coefficient of the tail at the target specified by that prefix pays a further cost on the diffuse list. The second cost is needed to recover the full sum in (3).

## A boundary profile for the diffuse list

Fix $0<\lambda<1$, put $t=\lambda(h+g)$ and assume along a subsequence that $P(t)/t\ge2b$ for fixed $b>0$. Fix $\epsilon>0$ so that $T=t(1+\epsilon)<h+g$. Choose the greatest maximizer on $[0,n)$ of

~~~math
             \ln F(\mathbf s)
                   -\sum_{i\lt n}\frac{(s_i-t)^2}{2\epsilon t}
~~~

over nonnegative couplings, extended by zero elsewhere. In sums over sites the indices start at zero. Write $s_{n,i}$ for these couplings and $m_{n,i}=\partial_i\ln F(\mathbf s_n)$ for the corresponding cosine means. By the [variational construction](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#couplings-chosen-by-a-variational-problem), $s_{n,i}=t(1+\epsilon m_{n,i})$ on the interval. The means increase to a nondecreasing profile $b\le m_i\le1$ as $n\to\infty$, for small enough $H$. We will use maximality also for negative increments. Whenever $\mathbf s_n+\boldsymbol\delta$ is admissible,

~~~math
  \ln\frac{F(\mathbf s_n+\boldsymbol\delta)}{F(\mathbf s_n)}
          \le\sum_{i\lt n}m_{n,i}\delta_i+
                      \sum_{i\lt n}\frac{\delta_i^2}{2\epsilon t}.      \tag{4}
~~~

Define on $V$ and on sequence indices respectively

~~~math
 K=\sum_{i\ge0}m_i u_i u_i^*,\qquad
 L_{ij}=\langle u_i,K^{-1}u_j\rangle,\qquad d_i=L_{ii}.
~~~

The [weighted projection estimate](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections) and [one-column contour shift](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#the-determinant-pays-for-the-boundary) give uniformly in $i$

~~~math
    |L_{ij}|=O(H),\qquad\sum_{j\ge0}L_{ij}^4=o(H^3),\qquad
             \frac{d_i}{2T}\le-\ln m_i+o(1).                         \tag{5}
~~~

Indeed, the Blaschke product there can be formed with just this list, giving $`\|u_i\|^2\le\|u_0\|^2=1-e^{-2g}`$ and the fourth moment estimate from (1). Every vector in $V$ is an available contour shift. The proof of the cosine bound uses $t\asymp g$ and the lower bound $m_i\ge b$. It requires no other conjugates.

Let $A_d$ be the adjoint of the left shift on $V$, so $u_{i+1}=A_d u_i$ and $|\det A_d|=e^{-g}$. For $m_{-1}=0$ we have

~~~math
       K-A_d K A_d^*=\sum_{i\ge0}(m_i-m_{i-1})u_i u_i^*\succeq0 .
~~~

Thus $B_d=K^{-1/2}A_d K^{1/2}$ is a contraction. The product of its squared singular values is $e^{-2g}$, which gives

~~~math
  1-e^{-2g}\le\mathrm{tr}(I-B_d B_d^*)
       =\sum_{i\ge0}(m_i-m_{i-1})d_i\le 2g .                           \tag{6}
~~~

Here $1-\prod x_i\le\sum(1-x_i)\le-\ln\prod x_i$ for $0<x_i\le1$. Also $`S=K^{-1}-A_d^*K^{-1}A_d=K^{-1/2}(I-B_d^*B_d)K^{-1/2}`$ is positive semidefinite with trace at most $2g/b$.

Use a prefix of length $N\le D_0 r/h$ to be specified below. The numbers $d_i$ decrease, and by (2)

~~~math
          d_0-d_N=\mathrm{tr}\left(S\sum_{i\lt N}u_i u_i^*\right)=o(H).
~~~

Put $x=m_N$ and $\psi(y)=y(1-\ln y)$. Compress the first $N+1$ terms in (6) to $x d_N+o(H)$ and apply (5) to the others. Right endpoints for the decreasing integrand give

~~~math
      g\le \frac{x d_N}{2}+ T\int_x^1-\ln y\,dy+o(H)
        = \frac{x d_N}{2}+T(1-\psi(x))+o(H).                         \tag{7}
~~~

We will prove the complementary estimate

~~~math
                P(t)+h\le T\psi(x)-\frac{x d_N}{2}+o(H).             \tag{8}
~~~

## The law of a prefix conditioned on a return

At each site $i<n$ take a Poisson count of mean $s_{n,i}$ and give the points independent uniform signs. Write $X_i$ for their signed sum. Use $\mathbb P$ for the law of the whole process conditioned on $\sum_i X_i\alpha^i=0$, and $\mathbb E$ for its expectation. The normalizing mass of the return, with the factors $\exp(-s_{n,i})$ omitted, is $F(\mathbf s_n)$ by Fourier inversion. Extra uniform random times introduced below stay independent given the counts and signs.

The expected number at site $i$ under $\mathbb P$ is $s_{n,i}m_{n,i}$ by differentiation. For signed counts, differentiating instead with a factor $e^{z_i X_i}$ inserts $\cos(y_i-\mathrm i z_i)$ in place of $\cos y_i$ in the integral. With angle expectations taken under the normalized integrand of $F(\mathbf s_n)$ this gives

~~~math
 \mathbb E X_i X_j
    =\mathbf1_{i=j}s_{n,i}m_{n,i}-U_{ij},\qquad
 U_{ij}=s_{n,i}s_{n,j}\langle\sin y_i\sin y_j\rangle,\qquad U\succeq0.
                                                                         \tag{9}
~~~

In particular $`\mathbb E XX^*\preceq TI`$. For any real vector $c$, taking absolute values in the same integral gives

~~~math
       \mathbb E\cosh(c\cdot X)
          \le F((s_{n,i}\cosh c_i)_i)/F(\mathbf s_n).                \tag{10}
~~~

In what follows take $n>N$ and then $n\to\infty$ at fixed unit. Denote by $\mathbb P_N$ the prefix marginal and by $\mathbb Q_N$ the independent signed Poisson process on the prefix with intensities $s_{n,i}m_{n,i}$. We take $n$ large enough that $m_{n,i}\ge b/2$ there. Let $F_{\rm tail}=F(\mathbf s_n\mathbf1_{[N,n)})$. For a specified prefix write

~~~math
 q(X)=\frac1{F_{\rm tail}}
   \int\exp\left(\mathrm i\sum_{i\lt N}X_i y_i+
                               \sum_{N\le j\lt n}s_{n,j}\cos y_j\right).
~~~

This is the relative Fourier coefficient for the remaining target, nonnegative by expansion and strictly positive almost surely under $\mathbb P_N$. Taking the logarithm of the density of $\mathbb P_N$ relative to $\mathbb Q_N$ and integrating gives the identity

~~~math
 \ln\frac{F(\mathbf s_n)}{F_{\rm tail}}
   =\sum_{i\lt N}s_{n,i}\psi(m_{n,i})
      -D_{\rm KL}(\mathbb P_N\Vert\mathbb Q_N)+\mathbb E\ln q(X).     \tag{11}
~~~

Indeed, each point in the prefix contributes $-\ln m_{n,i}$ to the log density, besides the Poisson normalization and the relative tail coefficient. The entropy is finite since $q\le1$ and the expected counts are finite. Adding auxiliary times with the same conditional law on both sides preserves the identity.

The left side of (11) has lower limit at least $NP(t)$. Insert the prefix couplings in reverse order. By [monotonicity of cosine means](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations), each gain is bounded below by the corresponding gain at constant coupling $t$, and the latter tends to $P(t)$ at the width limit. We estimate the two costs in (11) separately.

## Shifting the tail by the random prefix

We claim that

~~~math
       \mathbb E\ln q(X)\le
                -\frac1{2T}\sum_{i\lt N}s_{n,i}m_{n,i}d_i+o(NH).        \tag{12}
~~~

All errors here are uniform in $n>N$. For a given prefix put

~~~math
    w=K^{-1}\sum_{i\lt N}X_i u_i/T\in V,\qquad
             w_j=\sum_{i\lt N}c_{ij} X_i,\qquad c_{ij}=L_{ij}/T .
~~~

Shift by $\mathrm i w$ in the numerator of $q(X)$ and take absolute values. The cost from the tail is bounded by the ratio for increments $\delta_j=s_{n,j}(\cosh w_j-1)$ on $[N,n)$ with the original prefix couplings restored, by monotonicity of the means. Apply (4). Write $L_N=(L_{ij})_{i,j<N}$ and let $X^{(N)}$ be the prefix vector. The linear term from the target is $`-(X^{(N)})^*L_N X^{(N)}/T`$. The quadratic cost is at most

~~~math
         \frac T2\sum_{j\ge0}m_j w_j^2
                      =\frac1{2T}(X^{(N)})^*L_N X^{(N)}
~~~

because $m_{n,j}\le m_j$ and $K$ uses the limiting profile. The remaining error is bounded by

~~~math
                  O_\epsilon\left(T\sum_{j\ge0}
                         (\cosh(2w_j)-1-2w_j^2)\right),              \tag{13}
~~~

by the power series of $\cosh$ and $(\cosh w-1)^2$. We show that the expectation of this error is $o(NH)$.

Put $`\eta=\|\sum_{i<N}u_i u_i^*\|=o(1)`$ and let $`C_*`$ be the matrix $(c_{ij})_{i<N,j\ge0}$. We have

~~~math
 \|L_N\|\le\eta/b,\qquad
 \|C_* C_*^*\|\le\eta/(b^2 T^2),\qquad
         |c_{ij}|=O(1).
~~~

Indeed $`\sum_{j\ge0}u_j u_j^*=I_V`$. Set $V_j=T\sum_{i<N}c_{ij}^2$, $W_j=T\sum_{i<N}c_{ij}^4$. Then

~~~math
      \sup_j V_j=O(\eta),\qquad
      \sum_j V_j=O(N),\qquad \sum_j W_j=o(N).
~~~

The first follows from $`V_j\le\eta\|K^{-1}u_j\|^2/T`$, the second by the identity on $V$ and the third by (5). For a column $c_j$ of $`C_*`$, apply (10) to $2c_j$ extended by zeros and then (4). Taylor expansion in the bounded coefficients gives

~~~math
  \mathbb E\cosh(2w_j)\le
   \exp\left(2\sum_{i\lt N}s_{n,i}m_{n,i}c_{ij}^2+O_\epsilon(W_j)\right)
   \le 1+2\sum_{i\lt N}s_{n,i}m_{n,i}c_{ij}^2+O_\epsilon(W_j+V_j^2).
~~~

Subtract $1+2\mathbb Ew_j^2$ using (9). On summing over $j$ the covariance correction is bounded by

~~~math
  2\,\mathrm{tr}(U_N C_* C_*^*)\le
                     2NT^2\|C_* C_*^*\|=o(N)
~~~

where $U_N$ is the prefix submatrix. The two other sums are $o(N)$ as well. This proves the required bound on (13). Finally (9) also gives

~~~math
 \mathbb E (X^{(N)})^* L_N X^{(N)}
   =\sum_{i\lt N}s_{n,i}m_{n,i}d_i-\mathrm{tr}(U_N L_N)
   =\sum_{i\lt N}s_{n,i}m_{n,i}d_i+o(NH^2),
~~~

proving (12).

## The entropy cost on the grid

First assume $a_i\ge c>0$ for a fixed $c$. We prove, for a suitable prefix length $N$,

~~~math
           D_{\rm KL}(\mathbb P_N\Vert\mathbb Q_N)\ge hN-o(hN).      \tag{14}
~~~

We use the [angular grid proof](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md). We detail the changes for a process conditioned on a return. We use its symbols $A,B$ and write $p_b$ for its channel vectors, to distinguish them from $u_i$ in the diffuse list. By the [coordinate construction](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points), each point of sign $\sigma$ at site $j$ contributes

~~~math
                  \sigma A^{-1} e^{-sA}p_b,\qquad
                    s=jh/r,\quad b=j\bmod m ,
~~~

to a vector sum that vanishes on a return. The contracting list here already has the desired signs of the exponents. The $p_b$ are unit vectors in a real Euclidean space of dimension $r$ with $`(r/m)\sum_b p_bp_b^*=B=(A+A^*)/2`$, $0\preceq B\preceq CI$, $\mathrm{tr}(B)=r$. The same construction gives $`\|A^{-1}\|=O(1)`$, $`\ln(2+\|A\|)=o(D_0)`$ and $`\|e^{-sA}\|\le C'e^{-cs/2}`$ for $s\ge0$ with a fixed $C'$.

Take $K_0=\lfloor\sqrt{D_0/2}\rfloor$ chunks of length $T_0=\Delta\lceil K_0/\Delta\rceil$, and put

~~~math
       D=K_0 T_0,\qquad N=rD/h,\qquad R=rD=hN .
~~~

Then $N$ is a multiple of $m$, $D\sim D_0/2$ and $\Delta e^{CD}$ decays exponentially in $D$. In each channel jitter each prefix time independently and uniformly in its cell $[\ell\Delta,(\ell+1)\Delta)$, where the original site was $j=\ell m+b$. In a channel let $\mu$ have intensity $`(r/m)\,ds`$ times uniform probability on signs. Its total mass over all channels is $R$. Both the original unconditioned intensity and that of $\mathbb Q_N$ are bounded by $`A_*\mu`$ with $`A_*\ge1`$ a fixed upper bound on $T/h$.

### Consequences of conditioning

Under $\mathbb P_N$, any prefix event has probability bounded above by $`e^{A_* R}`$ times its probability for a Poisson process of intensity $`A_*\mu`$. Indeed the unnormalized prefix weights are bounded pointwise by those of that process with its normalization omitted, and the remaining factor is $q(X)F_{\rm tail}/F(\mathbf s_n)\le1$.

Consequently with probability $1-o(1)$ under $\mathbb P_N$, the prefix has at most $`10 A_* R`$ points and one can freeze a list of at most $`J=\lceil4 A_* R/\ln D\rceil`$ of them so that

~~~math
          \left\|\sum_{\rm unfrozen} p_b p_b^*\right\|
                             \le(1+40 A_* C)D^3 .                     \tag{15}
~~~

Indeed the [rank-one deletion proof](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#keeping-a-bounded-operator-after-discarding-few-events) applies under the dominating Poisson law. Conditionally on the count the channels are independent uniform. Its barrier increment $4CD^2/r$ still bounds the conditional freezing probability by $D^{-2}$. The count tail and the bound $`\binom{\lfloor10 A_* R\rfloor}{J}D^{-2J}`$ give failure probability at most $`\exp(-3 A_* R)`$ eventually.

There is also a bound on the tail in the coordinates at time $D$. Its vector is

~~~math
              \sum_{N\le j\lt n} X_j A^{-1} e^{-(jh/r-D)A}p_{j\bmod m}.
~~~

By (9) its expected squared norm is at most $O(T\sum_{j\ge N}e^{-c(j-N)h/r})=O(r)$. Thus it lies in the ball of radius $D\sqrt r$ with probability $1-o(1)$ under $\mathbb P$. This estimate avoids making assumptions about the future after conditioning on a prefix.

We need one more estimate for point lists under the conditioned law. Fix disjoint marked lists integrated with their original intensity measures divided by the factorials of their lengths. After specifying them, suppose all remaining prefix points must lie in a measurable set $\mathcal T$ independent of sign, determined by the marked lists alone. The residual factor in this list integral is at most

~~~math
                         e^{-\kappa\mu(\mathcal T^c)}                 \tag{16}
~~~

for some fixed $\kappa>0$. To see this, expand by the counts and sum over choices of lists. The factorial denominators split into factorials for the lists and the remaining points. With $f_i$ the fraction of the cell excluded at site $i<N$, the remaining mass is a Fourier coefficient at the target from the marked points with prefix couplings $s_{n,i}(1-f_i)$, divided by $F(\mathbf s_n)$. Bound it by the zero coefficient and increase those couplings to $s_{n,i}(1-\rho f_i)$ for a fixed small $\rho>0$. By (4) its log is at most

~~~math
    -\rho\sum_{i\lt N}s_{n,i}m_{n,i}f_i
             +\frac{\rho^2}{2\epsilon t}\sum_{i\lt N}s_{n,i}^2 f_i^2
      \le -\frac{\rho b}{4}\sum_{i\lt N}s_{n,i} f_i ,
~~~

taking $\rho$ sufficiently small since $m_{n,i}\ge b/2$. Use $\mu(\mathcal T^c)=h\sum_{i<N}f_i$ and $t\asymp h$ for (16).

### A prefix event with a large derivative volume

On (15) and the count and tail bounds, the [ball and polynomial approximation](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#the-box-containing-one-block) applies to the unfrozen prefix. There is a real operator polynomial $p$ of degree $d$ with $\ln(d+1)=o(D)$ approximating $A^{-1}e^{(D-s)A}$ and its first derivative to error $e^{-4D}$. At the jittered times we have

~~~math
       \left\|\sum_{\rm unfrozen}\sigma_j p(s_j)p_{b_j}-y\right\|
                      \le W\sqrt r,\qquad \ln W=o(D),\quad W\ge1 .    \tag{17}
~~~

Here $y$ is the negative of the sum of the original frozen contributions transported to time $D$, determined by just the frozen list. The tail costs $D\sqrt r$ in the radius. The time and polynomial errors are $o(\sqrt r)$ by (15) and the subset and derivative bounds of the grid proof, since $`D^2(1+D\|A\|)\Delta e^{CD}=o(1)`$.

For the unfrozen points use the [selection rule](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#selecting-times-and-measuring-their-volume) and the [witness construction](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#certifying-the-allowed-unselected-events). These are deterministic results on a configuration with distinct times. They produce disjoint lists of $k\le r$ selected points and at most $3rK_0$ witnesses and a number $0\le G\le R$ such that

* the selected derivative columns $\sigma_j p'(s_j)p_{b_j}$ have $k$-dimensional volume at least $\exp(G-o(R))$,
* all other unfrozen nonwitness points outside the selected list are in a sign-independent set $\mathcal T$ specified by the witnesses, of measure $\mu(\mathcal T)\le G+o(R)$.

The error bounds use $CT_0=o(D)$ and $\ln D=o(T_0)$ as in the grid proof. In particular, for any fixed $\delta>0$, existence of these lists with $G<(1-\delta)R$ has probability $o(1)$ under $\mathbb P_N$. Indeed $\mu(\mathcal T^c)\ge\delta R/2$ eventually. Apply (16) marking the frozen, selected and witness lists. All three list sizes are $o(R)$, so their integrated masses together are $\exp(o(R))$ by the factorial bound $`\sum_{l\le o(R)}(A_*R)^l/l!=\exp(o(R))`$. This is dominated by $\exp(-\kappa\delta R/2)$.

Thus with $\mathbb P_N$ probability $1-o(1)$ there exist a frozen list of length at most $J$ and a disjoint selected list of length at most $r$ satisfying (17) and having selected derivative volume at least $\exp((1-2\delta)R)$. Call this prefix event $E_\delta$, with $0<\delta<1/4$. The witness condition is no longer imposed.

Under $\mathbb Q_N$ the same event has probability at most $\exp(-(1-2\delta)R+o(R))$. Indeed use Poisson list integration for the two lists and fix the frozen list, all other points and the selected channels and signs. The selected times may be integrated against the dominating intensity $`A_*\mu`$. The [minor and change-of-variables argument](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#integrating-the-selected-times) bounds their Lebesgue volume by $\exp(-(1-2\delta)R+o(R))$. More explicitly, some $k$ rows have determinant at least $\exp((1-2\delta)R)/\sqrt{\binom r k}$. The projected ball volume is bounded by $(C'' W\sqrt{r/k})^k$, the number of nonsingular preimages is at most $(d+1)^k$, and summing over row choices costs at most $2^r$. All these losses have log $o(R)$. The case $k=0$ cannot meet the volume requirement. Normalizing the times by $D^k$ and putting back both list masses preserves the exponential bound.

The two-point relative entropy inequality now gives

~~~math
       D_{\rm KL}(\mathbb P_N\Vert\mathbb Q_N)
          \ge \mathbb P_N(E_\delta)\ln(1/\mathbb Q_N(E_\delta))-\ln2
          \ge (1-2\delta)R-o(R).
~~~

Taking $\delta\downarrow0$ proves (14). The estimates apply for all sufficiently large $n$ at each unit.

## Adding the two costs

From (11), (12), (14) and $d_i\ge d_N$ for $i<N$,

~~~math
  NP(t)+hN\le
   \limsup_{n\to\infty}\sum_{i\lt N}s_{n,i}
         \left(\psi(m_{n,i})-\frac{d_N}{2T}m_{n,i}\right)+o(NH).
~~~

On $0<y\le x$ the derivative of $\psi(y)-y d_N/(2T)$ is $-\ln y-d_N/(2T)\ge-o(1)$ by (5) at $i=N$. The function tends to zero at zero. Thus the parenthesis is bounded above by $\psi(x)-x d_N/(2T)+o(1)$, which we may take nonnegative. Using $s_{n,i}\le T$ gives (8). Adding (7) yields

~~~math
                    P(t)+h+g\le T+o(H),
~~~

contradicting $T=\lambda(1+\epsilon)(h+g)$ and $P(t)\ge0$. This proves $P(\lambda(h+g))=o(H)$ for every fixed $0<\lambda<1$. The pressure is increasing and 1-Lipschitz, giving (3).

To remove the lower bound $c$, discard the grid roots with $a_i<\delta$ for fixed $0<\delta<1/2$. Their total mass is at most $\delta h$. The retained number $r'$ is at least $(1-\delta)r/C$ and its mass $h'$ is at least $(1-\delta)h$. Renormalize $a_i,w_i$ by $(r'/r)(h/h')$. The new lower bound is $\delta(1-\delta)/C$, the cap is at most $2C$, and the new $\Delta$ differs by a bounded factor. Condition (2) persists with $D_0/5$ since $r'/h'\le2r/h$. Apply the result to the retained list and use Lipschitz continuity, then send $\delta\downarrow0$.

## A spacing criterion for the time scales

Suppose the diffuse list has $q$ elements with angular separations at least $\gamma/q$ in circular distance for fixed $\gamma>0$, and all $-\ln|z|\le C_2 g/q$ for a fixed $C_2$. Then for any length $N\ge1$

~~~math
                 \left\|\sum_{i\lt N}u_i u_i^*\right\|
                            \ll_{\gamma,C_2} g(1+N/q).                \tag{18}
~~~

In particular for bounded grid errors $w_i$, $r/q\to0$ suffices for (2). This criterion concerns the time scales. Condition (1) is still required.

To prove (18), take $L=\lceil C_3 q\rceil$ with $C_3$ large depending on $\gamma$. For all complex coefficients $b_z$,

~~~math
       \sum_{j=0}^{L-1}\left|\sum_z b_z z^j\right|^2
                                \asymp L\sum_z|b_z|^2.               \tag{19}
~~~

First replace $z$ by its phase. For a triangular weight $`(1-|j-j_0|/M)_+`$ centered at an integer $j_0$ the diagonal Gram entries are $M$ and the off-diagonal entries are bounded in modulus by $1/(M\sin^2(\theta/2))$ at angular difference $\theta$. This follows by squaring a geometric sum. Spacing bounds each off-diagonal row sum by $O_\gamma(q^2/M)$. A triangle with $M=\lfloor L/2\rfloor$ centered at $\lfloor L/2\rfloor$ gives the lower bound. Twice a triangle with the same center and $M=2L$ gives the upper bound. To restore the radii expand $e^{j\ln|z|}$ in powers of $j\ln|z|$. The phase upper bound controls the norm of the change by $`O(\sqrt L\|b\|_2)(e^{L C_2 g/q}-1)=o(\sqrt L\|b\|_2)`$, proving (19).

Apply (19) to consecutive blocks, replacing $b_z$ on block $k$ by $b_z z^{kL}$. Each block has energy $`O(L\|b\|_2^2)`$ and each of the first $\lfloor1/g\rfloor$ has energy at least a fixed positive multiple of $`L\|b\|_2^2`$. Comparing the prefix with the full sequence gives (18).

## A degree criterion with no spacing hypothesis

Suppose no quotient of distinct conjugates is a root of unity. Let $d$ be the degree and $B\ge1$ a rate cutoff. Assume a grid list as above, of mass $h\asymp H$, and take any disjoint conjugation-invariant list of contracting roots of total mass $g\asymp H$ satisfying $-\ln|z|\le BH/d$. Put $L=\ln(2+\max_i|w_i|)$. The following three numerical conditions suffice for (3), without (1) or (2) as additional hypotheses.

~~~math
          \frac{HB^3}{\ln(2B)}=o(1),\qquad
          L=o(\ln(1/\Delta)),\qquad
          B^2 r L\ln(2d)=o(d).                                        \tag{20}
~~~

In particular for bounded $B$ and bounded grid errors it suffices that $r=o(d/\ln(2d))$. The second list may include arbitrarily close angles. We discard a set of mass $o(H)$ from it.

Choose $D_0\to\infty$ so slowly above $L$ that $L=o(D_0)$, $D_0\le\ln(1/\Delta)/(20(C+1))$ and $B^2 r D_0\ln(2d)=o(d)$. Let $`n_*=\lceil D_0 r/h\rceil`$. For each member of the second list put $h_z=-\ln|z|$. We have $`n_* h_z\le n_* BH/d=o(1)`$.

Partition the circle into equal arcs of length comparable to $`1/n_*`$ and at most $`1/n_*`$, symmetrically under conjugation, taking boundaries away from the list or assigning boundary points symmetrically. Let $l_a$ count the members of the second list in arc $a$. We claim

~~~math
             \sum_a l_a^2\ll d^2/n_* +d\ln(2d).                     \tag{21}
~~~

For all conjugates fold each exterior root $z$ to $1/\bar z$ and keep the others, writing $\xi_j$ for the mean of their $`j`$th powers. The [discriminant mean square bound (2)](the-cusp-profile-of-the-original-first-drop-product.md#mean-square-of-powers-of-the-conjugates-on-an-arbitrary-interval) gives $`\sum_{j=1}^{n_*}|\xi_j|^2\ll1+n_*\ln(2d)/d`$. Apply the Fejér kernel with coefficients $`(1-|j|/n_*)_+`$ to pairs of independent points from the mean of the folded Poisson measures, using a point mass on the unit circle for a boundary root. The integral is at most $`1+2\sum_{j=1}^{n_*}|\xi_j|^2`$. All root pairs contribute nonnegatively. Each pair counted by $\sum l_a^2$ contributes $`\gg n_*/d^2`$, since the corresponding cosines of the angular differences multiplied by $j$ are at least $\cos(1)$ for $`j<n_*`$ and the radial factors are at least $`\exp(-2n_* BH/d)`$. This proves (21).

Write $M_a=\sum_{z\text{ in }a}h_z$ over the second list. Then

~~~math
       \frac{n_*}{H}\sum_a M_a^2
           \ll B^2 H+B^2 D_0 r\ln(2d)/d .
~~~

The right side tends to zero by (20). Choose $\beta\to0$ sufficiently slowly and remove all arcs with $`M_a>\beta/n_*`$. Their total mass is at most $`(n_*/\beta)\sum_a M_a^2=o(H)`$. For the retained list any interval of length $`1/n_*`$ has mass $`O(\beta/n_*)`$. The [fourth moment bound for the mass below a cutoff](the-fourth-moment-from-products-of-conjugates.md#a-pressure-bound-for-the-mass-below-the-cutoff) gives (1). Indeed its nonnegative function $f_I$ in (4) there only decreases on passing to a sublist, the Blaschke estimate (5) applies to that sublist, and the retained mass is still comparable to $H$. The bound for the left side of (1) is $O(HB^3/\ln(2B))$.

To verify (2), let $\mathcal B$ be the Blaschke product of the retained list. Take $`\rho=e^{-\sqrt\beta/n_*}`$. All the zeros have modulus greater than $\rho$ since each retained $`h_z\le\beta/n_*`$. Uniformly in $y=\rho e^{\mathrm i\theta}$ we have

~~~math
  1-|\mathcal B(y)|^2
      \le\sum_z\frac{(1-|z|^2)(1-|y|^2)}{|1-\bar z y|^2}
      \ll\sum_z\frac{h_z\sqrt\beta/n_*}
                {\beta/n_*^2+\mathop{\mathrm{dist}}(\theta,\arg z)^2}
      \ll\sqrt\beta .
~~~

For the last step, the angles within $`1/n_*`$ have total mass $`O(\beta/n_*)`$, and the successive strips of that width have the same bound with an extra summable inverse square in the estimate.

Let $M$ be multiplication by $\mathcal B$ truncated to the first $`n_*`$ Taylor coefficients. Its inverse is truncated multiplication by the Taylor series at zero of $1/\mathcal B$. Conjugating by the diagonal with entries $\rho^j$ for $`0\le j<n_*`$ gives truncated multiplication by $`1/\mathcal B(\rho\,\cdot)`$, of norm at most $\sup_{|y|=\rho}|1/\mathcal B(y)|$. Consequently

~~~math
                 \|M^{-1}\|\le \rho^{-n_*}
                      \sup_{|y|=\rho}|1/\mathcal B(y)|=1+o(1).
~~~

For a polynomial $f$ supported on the prefix, $`M^* f=P_+(\overline{\mathcal B}f)`$ and $`\|\Pi_V f\|^2=\|f\|^2-\|M^*f\|^2`$ by the Hardy space projection formula. Thus the squared norm of the map from this prefix to $V$ is $o(1)$, exactly the last bound in (2). Apply (3) to the retained list and use the Lipschitz bound to restore the discarded $o(H)$.

## Adding the largest rates to the light roots at arbitrary angles

Assume again that distinct conjugates have no torsion quotient. Let $Y=\ln(1/H)$ and

~~~math
           R_*=\left\lfloor\frac{\ln Y}{100\ln\ln Y}\right\rfloor .
~~~

For a cutoff $B\ge1$ with $HB^3/\ln(2B)\to0$, let $J$ be the union of the $`R_*`$ largest contracting contributions, or all of them if fewer, and all contracting contributions at most $BH/d$. Write $G$ for the mass of this union, counting each root just once. **There is no angular assumption in the bound**

~~~math
              \boxed{P(G)=o(H),\qquad P(t)\le(t-G)_++o(H)
                                  \quad(t\ge0).}                     \tag{22}
~~~

In particular $P(H)=o(H)$ follows if only $o(H)$ mass lies above the light cutoff outside the largest $`R_*`$ contributions.

We first record the uniformity of the grid argument needed here. In (2) we can allow a growing cap $C$ if also $C\ln D_0=o(D_0)$. The arithmetic proof after (20) then works whenever such a $D_0$ exists and $B^2 r D_0\ln(2d)=o(d)$. Its only other numerical assumption is $HB^3/\ln(2B)=o(1)$. We detail the changes.

* First assume $a_i\ge c_0/C$ with fixed $0<c_0\le1$. The [grid coordinate bounds](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points) give $`\|A^{-1}\|=O((1+C)^6)`$, $`\|A\|\le\max|w_i|+O(C^3)`$ and $`\|e^{-sA}\|\le1`$ with the stronger bound $e^{-c_0 s/(2C)}$ for $s\ge C'(1+C)^6$. Here $C'$ depends only on $c_0$. Thus the tail second moment in the proof of (15) is $O(r(1+C)^{18})$ by (9) and summing this decay bound. A radius $D(1+C)^9\sqrt r$ suffices with probability tending to one.
* Use $K_0=\lfloor\sqrt{C D_0/\ln D_0}\rfloor$ and $T_0=\Delta\lceil D_0/(2K_0\Delta)\rceil$. Then $D=K_0 T_0\sim D_0/2$, $C T_0=o(D)$ and $\ln D=o(T_0)$. The deletion proof still gives (15), since $2C/D^3+1/(2D^2)\le D^{-2}$ eventually. The operator and radius factors polynomial in $1+C$ are polynomial in $D$, so the jitter and polynomial errors remain $o(\sqrt r)$, with $\ln(d_{\rm poly}+1)=o(D)$ for the polynomial degree and $\ln W=o(D)$. The witness count is $O(rK_0)=o(rD)$ and the determinant loss is $O((1+C)rT_0)=o(rD)$ as in the growing-cap grid proof. The constants involving $`A_*,b,\epsilon`$ in the Poisson estimates are unchanged.
* Deleting the roots with $a_i<\delta$ again gives a cap $2C$ and lower bound $\delta(1-\delta)/C$. We may use $D_0/5$ as before. Indeed the loss in $\ln(1/\Delta)$ is at most $\ln(2C)=o(D_0)$. The diffuse prefix condition only becomes weaker. This verifies the asserted uniformity.

For (22) pass to a subsequence on which the normalized masses of the largest list and the remaining light list converge. Omit a last member of a split conjugate pair and remove contributions below $`H/R_*^2`$ from the largest list as in the [growing-list selection](the-sparse-pressure-from-a-growing-list-of-conjugates.md#selecting-the-list). This loses $o(H)$. Take all light roots outside the retained largest list for the second list. If either normalized mass tends to zero, the [growing-list bound](the-sparse-pressure-from-a-growing-list-of-conjugates.md) or the [light-list bound](the-fourth-moment-from-products-of-conjugates.md#a-pressure-bound-for-the-mass-below-the-cutoff) suffices. We may therefore assume both masses $h,g\asymp H$.

Use the [simultaneous angle estimate (2)](the-sparse-pressure-from-a-growing-list-of-conjugates.md#a-power-with-controlled-arguments) on the reciprocals of the retained largest list. There is no loss of degree on taking powers, by the torsion assumption. With $`r\le R_*`$ retained roots, it gives an integer $m$ and a number $M\ge2$ such that the principal logarithms of the $`m`$th powers of their reciprocals have modulus at most $mh M$, with

~~~math
         mh\to0,\qquad R_*^{17}(R_*^3+\ln M)=o(\ln(1/(mh))).
~~~

Consequently the grid hypotheses hold with $`C=R_*`$ and $|w_i|\le rM$ by lifting these logarithms. Take

~~~math
            D_0=\frac{\ln(1/\Delta)}{20(C+1)},
                               \qquad \Delta=mh/r .
~~~

Then $\ln(2+\max_i|w_i|)=o(D_0)$ and $C\ln D_0=o(D_0)$, since $`\ln(1/\Delta)\le Y+\ln R_*+O(1)`$ and $`\ln(1/\Delta)/R_*^{20}\to\infty`$. Finally $B^2rD_0\ln(2d)=o(d)$. Indeed [Dobrowolski's bound in the form (4)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights) gives $1/H\ll\ln^3(2d)$ and $B^2\ll1/H$, while $`rD_0=O(Y+\ln R_*)`$. The arithmetic proof above now applies and gives (22) by Lipschitz continuity.

The remaining possible loss in (22) is the mass of rates larger than $BH/d$ outside the largest $`R_*`$ contributions. The proof gives no general estimate making that mass negligible.
