# Adding the sparse pressure at separated contraction scales

Let $\alpha$ run through nontorsion algebraic units with $H=\ln M(\alpha)\to0$. Consider a fixed finite number of disjoint conjugation-invariant families of contracting conjugates

~~~math
            z_i=\exp(-h_i-2\pi\mathrm i\vartheta_i),\qquad h_i>0 .
~~~

Angles are in turns. Within each family of size $r$ assume

~~~math
           cH/r\le h_i\le CH/r,\qquad
           \lim_{R\to\infty}\frac{\limsup_{H\to0} N_R}{R}=0,        \tag{1}
~~~

where $N_R$ counts the maximum number of angles of that family in an arc of length $RH/r$. The constants $c,C>0$ are fixed. There is **no bound on the ratio of the sizes of different families**. Let $h$ be the sum of all their $h_i$.

**Theorem.** With $y_j$ the angle in radians of a Haar character of $\mathbb Z[\alpha]$ at $\alpha^j$, the pressure satisfies

~~~math
  P(t)=\lim_{n\to\infty}\frac1n
           \ln\int\exp\left(t\sum_{0\le j\lt n}\cos y_j\right),\qquad
  \boxed{ P(h)=o(H),\qquad P(t)\le (t-h)_++o(H)\quad(t\ge0). }       \tag{2}
~~~

In particular this gives $P(H)=o(H)$ if for every fixed $\epsilon>0$ these families can be chosen to carry all but $\epsilon H$ mass, with their number and constants allowed to depend on $\epsilon$.

The difficulty in repeating a short block is that each new reading must include **all earlier sites** to vanish on a return after adjoining the tail. In the coordinates at the end of a later block, the earlier columns can be exponentially large. We keep all those columns. In the Gaussian integral we reveal the short blocks in reverse order. The columns from later tests then enter as known phases in the current block, however large the columns were. A noisy observation of the slow Gaussian controls the change in the prediction of its phases when each fast block is revealed.

## Predicting phases from a small observation

Use Euclidean vectors $a_j$ for $0\le j<N$, partitioned into consecutive blocks $I_b$ in any order. Suppose along a sequence that for a parameter $H>0$,

~~~math
        \sup_j\|a_j\|=O(1),\qquad
          H\max_b\left\|\sum_{j\in I_b}a_j a_j^*\right\|=o(1).      \tag{3}
~~~

Let $G$ be any random vector with $`\mathbb E\|G\|^2=O(NH)`$ and let $B_1,\ldots,B_k$ be arbitrary random Euclidean vectors jointly distributed with it. There is one vector per block, in the order of revelation. For any fixed $\delta>0$ observe

~~~math
           Y=\delta G+\sqrt\delta\, Z,\qquad
              \mathcal F_b=\sigma(Y,B_1,\ldots,B_b),
~~~

where $Z$ is an independent standard Gaussian. Then

~~~math
   \frac1N\sum_b\sum_{j\in I_b}
      \mathbb E\left|
       \mathbb E(e^{\mathrm i\langle a_j,G\rangle}\mid\mathcal F_b)
       -\mathbb E(e^{\mathrm i\langle a_j,G\rangle}\mid\mathcal F_{b-1})
                \right|=o(1).                                      \tag{4}
~~~

This holds uniformly in the joint law with the stated bounds, even with a growing number of blocks.

To see this, write $m_b(y)$ for the conditional mean given $B_1,\ldots,B_b$ and $Y=y$, leaving the $B$ arguments implicit. At $y=Y$ the means form a martingale. Put $d_b(y)=m_b(y)-m_{b-1}(y)$. By orthogonality and (3),

~~~math
    \frac1N\sum_b\sum_{j\in I_b}
               \mathbb E|\langle a_j,d_b(Y)\rangle|^2
       \le \frac1N\max_b\left\|\sum_{j\in I_b}a_j a_j^*\right\|
                       \mathbb E\|G\|^2=o(1).                     \tag{5}
~~~

We transfer this to exponentials. Let $U_j=\langle a_j,G-Y/\delta\rangle$, which has a centered Gaussian distribution of uniformly bounded variance. For a real $s$ put $M_{b,j}(s)=\mathbb E(e^{sU_j}\mid\mathcal F_b)$. The posterior at $Y=y$ given the first $b$ revealed vectors is proportional to its law before the observation times

~~~math
                 \exp(\langle y,G\rangle-\delta\|G\|^2/2).
~~~

In particular the means can be taken smooth in $y$ by Gaussian damping. Differentiate the log moment in $s$ under this formula and subtract the corresponding formula before revealing $B_b$. For $j\in I_b$ we get

~~~math
   \ln M_{b,j}(s)-\ln M_{b-1,j}(s)
         =\int_0^s \langle a_j,d_b(Y+x a_j)\rangle\,dx .            \tag{6}
~~~

The common term $-\langle a_j,Y/\delta\rangle$ in the derivatives cancels. Uniformly for bounded $x$, replacing $Y$ by $Y+x a_j$ in the joint law with the revealed vectors costs a bounded $L^2$ density ratio. Indeed condition first on $G$ and all $B$ and use the Gaussian shift with covariance $\delta I$. The second moment of the ratio is $`e^{x^2\|a_j\|^2/\delta}`$ and projection to fewer variables only decreases it. By Cauchy–Schwarz and (5), the right side of (6) tends to zero in averaged $L^1$ over the sites and randomness for each fixed $s$.

The two conditional moments have bounded second moments by Jensen and the Gaussian law of $U_j$. Their averaged absolute difference is therefore $o(1)$, by the inequality $|u-v|\le(u+v)\min(1,|\ln u-\ln v|)$ for positive $u,v$. Finite complex linear combinations of $e^{sU_j}$ for real $s$ approximate $e^{\mathrm iU_j}$ in $L^1$ uniformly over the variances in question. First truncate the Taylor series using Gaussian exponential moments, then approximate $u^m$ by $((e^{a u}-1)/a)^m$ as $a\downarrow0$ using the same domination. Conditional expectations contract $L^1$. Multiplying by the known phase $e^{\mathrm i\langle a_j,Y/\delta\rangle}$ proves (4).

## An integral inequality for blocks

Use independent standard Gaussians $G,B_1,\ldots,B_k$ under a reference law $\pi$, with $\dim G=O(NH)$. On block $I_b$ take phases

~~~math
        f_j=e^{\mathrm i\langle a_j,G\rangle},\qquad
        l_j=e^{\mathrm i\langle v_j,B_b\rangle},\qquad
           p_j=p_j(B_1,\ldots,B_{b-1}),\qquad |p_j|\le1 .
~~~

The $p_j$ are arbitrary measurable functions. The columns $v_j$ need no bound. For $g,h'=O(H)$ nonnegative, set

~~~math
    S_b=\sum_{j\in I_b}\Re(f_j l_j p_j),\qquad S=\sum_b S_b,\qquad
    Z_{\rm s}=\mathbb E_\pi \exp\left(g\sum_{j\lt N}\Re f_j\right),
    \quad
    Z_b=\mathbb E_\pi \exp\left(h'\sum_{j\in I_b}\Re l_j\right).
~~~

Under (3),

~~~math
        \boxed{\displaystyle
        \ln\mathbb E_\pi e^{(g+h')S}
                 \le\ln Z_{\rm s}+\sum_b\ln Z_b+o(NH).}             \tag{7}
~~~

Let $\mu$ be the tilt of $\pi$ by the exponential on the left, normalized to probability. Since $|S|\le N$, the relative entropy $D_{\rm KL}(\mu\Vert\pi)$ is $O(NH)$. Comparing it with the tilt by $`e^{\|G\|^2/4}`$ gives $`\mathbb E_\mu\|G\|^2=O(NH)`$ by the Gaussian square moment. Add the independent noise defining $Y$ under $\mu$. If $\mathbf B$ denotes all block vectors together, then

~~~math
              I_\mu(\mathbf B;Y)\le I_\mu(G;Y)
                       \le \tfrac12\delta\mathbb E_\mu\|G\|^2 .
~~~

The first inequality follows from the conditional independence of the observation given $G$, and the second by comparing the output to the centered Gaussian of covariance $\delta I$.

For a standard Gaussian and fixed vectors $x_j$, the integral of
$\exp(t\sum_j\Re(c_j e^{\mathrm i\langle x_j,G\rangle}))$ at $t\ge0$ and $|c_j|\le1$ is bounded above by the integral with all $c_j=1$. Expand the two conjugate terms in each real part. All Gaussian characteristic values are nonnegative and taking absolute values of coefficients gives the assertion.

Conditioning on $\mathbf B$ and using this fact in the entropy inequality gives

~~~math
       \mathbb E_\mu D_{\rm KL}(\mu_{G\mid\mathbf B}\Vert\pi_G)
                           \ge g\mathbb E_\mu S-\ln Z_{\rm s}.      \tag{8}
~~~

For the block entropies we have

~~~math
 D_{\rm KL}(\mu_{\mathbf B}\Vert\pi_{\mathbf B})+ I_\mu(\mathbf B;Y)
     =\sum_b\mathbb E_\mu
            D_{\rm KL}(\mu_{B_b\mid\mathcal F_{b-1}}\Vert\pi_{B_b})
~~~

by the chain rule. At block $b$ use the test
$h'\sum_{j\in I_b}\Re(l_j p_j\mathbb E_\mu(f_j\mid\mathcal F_{b-1}))$.
Its log integral conditionally under the reference Gaussian is at most $\ln Z_b$ by the same positivity. The sum of the expectations of the tests under $\mu$ differs from $h'\mathbb E_\mu S$ by $o(NH)$ by (4), since $l_jp_j$ is measurable after revealing $B_b$. Thus

~~~math
 D_{\rm KL}(\mu_{\mathbf B}\Vert\pi_{\mathbf B})
       \ge h'\mathbb E_\mu S-\sum_b\ln Z_b-O(\delta NH)-o_\delta(NH).
~~~

Adding (8) gives the desired estimate by the identity
$\ln\mathbb E_\pi e^{(g+h')S}=(g+h')\mathbb E_\mu S-D_{\rm KL}(\mu\Vert\pi)$.
Take the sequence limit at fixed $\delta$ and then let $\delta\downarrow0$. This proves (7).

## The columns at a single scale

We collect the exact output needed from the [one-scale proof](full-sparse-pressure-at-one-contraction-scale.md). Pass to any subsequence, fix a loss allowance $\epsilon>0$ and take a further subsequence. For a family satisfying (1) one can keep mass $g$ within $\epsilon H$ of its log mass, with $g\asymp H$, and for each fixed positive integer $D$ take

~~~math
            N=D\lceil r/H\rceil,\qquad a_j\in\mathbb R^m,\quad
               m\le r,\qquad j\ge0 ,
~~~

such that the following hold. Here and below the upper limits take $H\to0$ at fixed $D$, then $D\to\infty$.

* Each coordinate sequence is a real linear combination of real and imaginary parts of the retained conjugate sequences $(z_i^j)_{j\ge0}$. In particular it annihilates every signed return at $\alpha$.
* The tail satisfies $`\sum_{j\ge N}\|a_j\|^2=O(r/H)`$ with constant independent of $D$.
* For a standard Gaussian $G$ of dimension $m$,

~~~math
    \limsup_{D\to\infty}\limsup_{H\to0}
       \frac1{NH}\ln\mathbb E
           \exp\left(g\sum_{j\lt N}\cos\langle a_j,G\rangle\right)=0 .  \tag{9}
~~~

* For each fixed $D$, $`\sup_{j<N}\|a_j\|=O_D(1)`$ and for every $L=o(r/H)$,

~~~math
      H\max_{\substack{I\subset[0,N)\ {\rm interval}\\ |I|\le L}}
             \left\|\sum_{j\in I}a_j a_j^*\right\|=o_D(1).          \tag{10}
~~~

To justify these assertions, use the [diagonal extraction](full-sparse-pressure-at-one-contraction-scale.md#extracting-a-remainder-with-vanishing-relative-energy) to keep finitely many structured pieces and the final diffuse remainder, discarding pieces of total mass at most $\epsilon H$ including any negligible terms. The [sublinear local count argument](full-sparse-pressure-at-one-contraction-scale.md#using-the-weaker-local-count) gives the bounded grid errors and occupancies. For each piece take the columns from [the mixed Gaussian proof](adding-comparable-structured-and-diffuse-log-masses-by-gaussian-observation.md#combining-the-integrals), stacking those for different pieces into one vector. In that notation the diffuse columns are unchanged and the grid columns $V_{i,j}$ are divided by $D$ to make the reference Gaussian standard. The coordinate assertion and tail bound follow from [the return comparison there](adding-comparable-structured-and-diffuse-log-masses-by-gaussian-observation.md#return-pressure). Formula (12) there gives (9), with (8) there for a wholly diffuse list and the structured integral alone for a wholly structured one. Jensen gives the lower bound zero in (9).

We check the additional property (10). As there are only finitely many stacked pieces, it is enough to check it on each, by Cauchy–Schwarz in the sum of their scalar readings.

### Grid pieces

On a grid with denominator $m_0=o(r/H)$ and piece size $r'\asymp r$, the columns take the form $M(j/N)p_{j\bmod m_0}$, with unit vectors $p_b$ and

~~~math
        \left\|\sum_{b\bmod m_0}p_b p_b^*\right\|=O(m_0/r),
        \qquad
        \sup_{0\le x\le1}(\|M(x)\|+\|M'(x)\|)=O_D(1).
~~~

These follow from the [grid frame identity and matrix bounds](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points), since the offsets, cap and rescaled rates are bounded, with the rates bounded away from zero. For an interval of length at most $L$, each residue occurs at most $1+L/m_0$ times. Against a unit vector, write $M(j/N)$ as $M(0)$ plus the integral of $M'(x)$ times $1_{x\le j/N}$. Apply the triangle inequality in the unnormalized Euclidean norm over $j\in I$ and use the frame bound at each $x$, dropping the indicator. This bounds the operator in (10) before multiplication by $H$ by $O_D((L+m_0)/r)$. This proves both required estimates.

### Diffuse piece

Write $V,u_j,A$ for its projection space, columns and shift as in [the finite Gaussian estimate](adding-comparable-structured-and-diffuse-log-masses-by-gaussian-observation.md#a-finite-gaussian-estimate-on-the-diffuse-list). The columns here are $H^{-1/2}A^{-N}u_j$ with $`\|A^{-N}\|=O_D(1)`$, $`\|u_j\|^2\le2H`$, $u_{j+1}=Au_j$ and $`\|A\|\le1`$. It suffices to show

~~~math
                   \left\|\sum_{j\lt L}u_j u_j^*\right\|=o(1)
~~~

for positive integer $L=o(r/H)$, since starting later only conjugates the sum by a contraction.

Every arc of length $1/L$ has log mass $o(1/L)$ uniformly. Indeed for fixed $R$ it can be covered by at most $1+r/(LRH)$ arcs of length $RH/r$. After multiplying by $L$ the log mass is at most $C N_R(LH/r+1/R)$. Take the limits in (1). Write $\beta=o(1)$ for the maximum log mass of such arcs times $L$, omitting an empty piece.

For completeness use the [truncated Blaschke argument](adding-the-pressure-bounds-for-grid-and-diffuse-conjugates.md#a-degree-criterion-with-no-spacing-hypothesis) at radius $\rho=\exp(-\sqrt\beta/L)$. Every retained zero $z$ has $-\ln|z|\le\beta/L$, so its modulus exceeds $\rho$. For the Blaschke product $\mathcal B$ at $|y|=\rho$,

~~~math
     1-|\mathcal B(y)|^2
       \le\sum_z\frac{(1-|z|^2)(1-\rho^2)}{|1-\bar z y|^2}
       \ll\sum_z\frac{(-\ln|z|)\sqrt\beta/L}
                  {\beta/L^2+\mathop{\mathrm{dist}}(\arg z,\arg y)^2}
       \ll\sqrt\beta .
~~~

The last bound sums first on the nearest arc and then on strips of width $1/L$ with summable inverse squares, allowing fixed factors for radians. Inverting multiplication by $\mathcal B$ truncated to the first $L$ coefficients costs at most $\rho^{-L}\sup_{|y|=\rho}1/|\mathcal B(y)|=1+o(1)$ in operator norm by diagonal rescaling. For a polynomial supported on this prefix its squared projection norm onto $V$ equals its squared norm minus the squared norm after the adjoint of that truncated multiplication. This proves the claimed estimate and hence (10).

## Repeating the fast tests without resetting their readings

Pass to subsequences so that family sizes have limiting pairwise ratios in $[0,\infty]$. Merge families with comparable sizes. The size and local count bounds in (1) persist, by summing the counts of finitely many families and adjusting constants. Order the remaining sizes $r_1,\ldots,r_q$ with $r_i/r_{i+1}\to0$. Apply the preceding one-scale construction to each, with error at most $\epsilon H/q$ per family. Write $g_i$ for its retained mass and $N_i=D\lceil r_i/H\rceil$.

We prove by induction on $i$ a Gaussian integral estimate on $[0,N_i)$ at coupling $s_i=\sum_{l\le i}g_l$. A test consists of an endpoint $e\le N_i$ and real vector columns $v_j$ on the integer line, each coordinate a linear combination of real or imaginary parts of conjugate powers. Negative indices make sense because all conjugates are nonzero. On the prefix the test contributes the angle $\langle v_j,B\rangle$ for $0\le j<e$, and zero for $e\le j<N_i$, with a fresh independent standard Gaussian $B$ per test. Write $\theta_j$ for the sum of the test angles. We require

~~~math
 \begin{aligned}
      &\sum_{\text{tests}}\sum_{j\ge e}\|v_j\|^2
                          \le C_i N_i/D,
      \\ &\limsup_{D\to\infty}\limsup_{H\to0}
          \frac1{N_i H}\ln\mathbb E
                 \exp\left(s_i\sum_{j\lt N_i}\cos\theta_j\right)\le0,
 \end{aligned}                                                       \tag{11}
~~~

with $C_i$ independent of $D$. At $i=1$ use one test with endpoint $N_1$ from (9).

For the induction step take one new slow test with endpoint $N_i$, columns $a_j$ and standard Gaussian $G$ from (9) at scale $i$. Divide $[0,N_i)$ into full blocks of length $N_{i-1}$ and a possible final remainder. On each full block starting at $a$ copy all the previous tests, replacing each endpoint $e$ by $a+e$ and each column $v_j$ by $v_{j-a}$. In particular, the copied angle includes **every** site $0\le j<a$ and may have very large coefficients there. Its tail squared norm cost is unchanged, since $j\ge a+e$ corresponds exactly to the old tail. Summing over full blocks and adding the new slow test proves the first part of (11).

Reveal blocks from right to left, using a dummy block vector for a remainder. Let $B_b$ collect all new copies of the previous Gaussians belonging to block $I_b$. On each full block the angles contributed by its own copies have exactly the old form on $[0,N_{i-1})$. Every copy belonging to a block strictly to its left contributes zero here by the endpoint convention. Every copy to its right is already revealed. Thus the exponential of the total angle times $\mathrm i$ has precisely the form $f_j l_j p_j$ in (7), with $p_j$ the product of phases from blocks to the right. On the remainder set $l_j=p_j=1$.

By (10) the new slow columns satisfy (3) on these blocks since $N_{i-1}=o(r_i/H)$ at fixed $D$. Apply (7) at $g=g_i$, $h'=s_{i-1}$. The slow log integral has the bound (9), each full-block log integral has the preceding bound in (11), and the remainder costs at most $s_{i-1}N_{i-1}=o_D(N_iH)$. After division by $N_iH$, the factor multiplying the previous normalized log bound is at most one. The error in (7) divided by $N_iH$ tends to zero at every fixed $D$. This proves the second part of (11) and completes the induction.

## Passing to the pressure

Put $N=N_q$ and $s=s_q$. Take an independent signed Poisson process on $[0,n)$ of intensity $s$ per site with fair signs, $n>N$, and write $X_j$ for its signed counts. Let $\mathbb Q_N$ be its prefix law and $\mathbb P_N$ the prefix law after conditioning on $\sum_{j<n}X_j\alpha^j=0$. For the final collection of tests define

~~~math
       W=\tfrac12\sum_{\text{tests}}
                    \left\|\sum_{0\le j\lt e}X_j v_j\right\|^2 .
~~~

Taking the expectation of the Poisson characteristic function over the independent test Gaussians, (11) gives

~~~math
         \ln\mathbb E_{\mathbb Q_N} e^{-W}\le -Ns+o(NH)
~~~

in the iterated limits. On a return, each inner vector in $W$ is minus its tail from $e$ to $n-1$. This holds even for the shifted copies, since the negative-index extension simply multiplies each conjugate reading by a nonzero power of that conjugate. The [signed second moment identity](adding-the-pressure-bounds-for-grid-and-diffuse-conjugates.md#the-law-of-a-prefix-conditioned-on-a-return) bounds the whole matrix of signed second moments conditioned on the return by $sI$. Consequently

~~~math
   \mathbb E_{\mathbb P_N}W\le
              \tfrac{s}{2}\sum_{\text{tests}}\sum_{j\ge e}\|v_j\|^2
                        =O(NH/D).
~~~

By the entropy inequality $D_{\rm KL}(\mathbb P_N\Vert\mathbb Q_N)\ge-\ln\mathbb E_{\mathbb Q_N}e^{-W}-\mathbb E_{\mathbb P_N}W$. The density ratio is at most $e^{Ns} F_{n-N}(s)/F_n(s)$, where $F_n$ is the torus integral in (2). Indeed the probability of any tail target is at most that of zero by Fourier inversion, and the shift by $N$ preserves the zero target probability. Combining the estimates gives $\ln F_n(s)-\ln F_{n-N}(s)\le o(NH)+O(NH/D)$ uniformly in $n>N$. Iterate at a fixed unit and take the width limit first, followed by the unit and $D$ limits. This gives $P(s)=o(H)$.

The loss $h-s$ is at most $\epsilon H$. By the increasing 1-Lipschitz property of pressure, along the extracted sequence $\limsup P(h)/H\le\epsilon$. The extraction works from every subsequence for every fixed $\epsilon>0$, proving (2).

This argument covers every fixed finite number of separated scales, including two arbitrary families meeting (1). It does not require progressions at different scales to have independent angles. It leaves open the contribution of mass spread over indefinitely many scales outside every fixed collection, and of families failing the sublinear local count.
