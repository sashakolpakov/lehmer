# The entropy and the first two differences at ordinary cuts

For the square roots of ordinary omitted return probabilities, take the mean squared second difference and divide by the square of half the mean squared first difference. Both differences use translation by one. The [final corollary](#one-ratio-at-one-displacement-with-no-auxiliary-checks) gives a lower limit of **12** as the first differences tend to zero, with no regularity hypotheses. If uniform exponential growth fails, the lower limit is exactly 12. Thus a strict improvement for this one ratio would prove growth.

We compare the conditional digit means at a cut with two linear projections. The error is controlled by the **change in dimension** across a range of widths. The dimension itself can be of order $ND^2$. Under the condition below this gives the coefficients $\pi/2$ for the sum of the two entropies and $\pi/4$ for the squared difference of square roots divided by two. Both bounds are local at typical cuts of the given prime.

## Notation and result

Take an odd prime $p$, put $N=1+\lceil\log_2 p\rceil$, and suppose $y$ has order at least $N-1$ in the field. Take $v_i=y^{N-i}$, $1\le i\le N$. Start with independent digits $\xi_i$ of probabilities $1/4,1/2,1/4$ at $-1,0,1$. Write $X_i=\sum_{j\le i}v_j\xi_j$ and $X_0=0$. Denote conditioning on the return $X_N=0$ by $\mathbb Q$ and the original return probability by $R$. Use

~~~math
 \mu_i=\mathcal L_{\mathbb Q}(X_i/v_i\mid\xi_i=0),\quad
 w_i=\frac{\mathbb Q(\xi_i=0)}{\sum_j\mathbb Q(\xi_j=0)},\quad
 D_i=\tfrac12\sum_x|\mu_i(x+1)-\mu_i(x)|,\quad D=\sum_i w_iD_i .
~~~

Write $g_i^+,g_i^-$ for the conditional means of digit $i$ under $\mathbb Q$ given its past and future respectively. They are functions of $X_{i-1},X_i$ respectively. Use $h_i^+,h_i^-$ for the corresponding expected relative entropies of the digit law against its original law. For $f_i=\sqrt{\mu_i}$ put

~~~math
 e_i=\tfrac12\sum_x(f_i(x+1)-f_i(x))^2,\qquad
 b_i=\sum_x(f_i(x+1)+f_i(x-1)-2f_i(x))^2 .
~~~

At width $j$ let $\Lambda_j$ be the integer kernel of the reading on the first $j$ positions. For a threshold $\tau$ choose the greatest-rank minimizing lattice $M_j$ for

~~~math
 B_\tau(j)=\min_{M\subseteq\Lambda_j}
      \big\{\ln\det M+\tau(j-\mathop{\mathrm{rank}}M)\big\},\qquad
 k_j(\tau)=j-\mathop{\mathrm{rank}} M_j ,
~~~

with Euclidean covolumes in the spans. Let $P_j$ be projection off the real span of $M_j$. In this note $\mathbf e_j$ is a coordinate vector. Put

~~~math
 \alpha_i=\|P_i\mathbf e_i\|,\qquad
 U_i^-=\langle P_i\mathbf e_i,\xi_{\le i}\rangle .
~~~

Use a prime for reversal of the whole list and put $U_i^+$ equal to the analogous quantity on the reversed list at position $N+1-i$. Both orders give the same dimensions, since any consecutive interval of the same length gives the same kernel after scaling its weights.

**Theorem.** Take any sequence with $D\to0$. Write $K=ND^2$. Suppose for arbitrarily large fixed $\tau$ we have

~~~math
     k_{\lfloor cN\rfloor}(\tau)-k_N(\tau)=o(K)
                       \qquad\text{for every fixed }0\lt c<1.            \tag{1}
~~~

Then on $I=[\delta N,(1-\delta)N]\cap\mathbb Z$ for each fixed $0\lt \delta<1/4$,

~~~math
 \boxed{\begin{aligned}
   \sum_{i\in I}\big(h_i^++h_i^--\tfrac\pi2 D_i^2\big)_+&=o(K),

   \\ \sum_{i\in I}\big(e_i-\tfrac\pi4 D_i^2\big)_+
                       +\sum_{i\in I} b_i&=o(K).
 \end{aligned}}                                                       \tag{2}
~~~

The result applies in particular when the codimensions at each fixed fraction of the word are $o(K)$ at one sufficiently large fixed threshold, by inclusion at larger thresholds. We give the error with no assumption (1) in (5) below. We do not establish (1) in general.

## Inputs and the estimate with changes in dimension

We use the [projection and entropy bounds (3)–(10)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms). We recall the facts needed. With any sufficiently large fixed threshold $\tau$,

~~~math
 \begin{gathered}
  K\gg1,\quad -\ln R=\sum h_i^+=\sum h_i^-\ll ND,\quad
  \mathbb E_{\mathbb Q}\exp(a\cdot\xi)\le e^{\|a\|^2/2},
  \\ \alpha_i,\alpha_i'\ll ND/i,\qquad k_i\ll (ND)^2/i,\qquad
  \mathsf H(P_i\xi_{\le i}\mid X_i)\le\eta k_i,\qquad
  \sum_{i>l}\mathsf I(\xi_i;P_i\xi_{\le i}\mid X_i)\le\eta k_l
                       \quad(l\ge C_0ND).
 \end{gathered}                                                       \tag{3}
~~~

Here and below $\eta=C\exp(-c_0 e^{2\tau})$ allows changes in absolute positive constants. Information and entropy use $\mathbb Q$. The constants in (3) are uniform as the threshold increases, by inclusion for the endpoint and dimension bounds. The exponential moment bound holds also under each omitted return. We have $\mathbb Q(\xi_i=0)\ge1/2$. We use also the [interior entropy bound](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#what-has-to-be-estimated)

~~~math
                  \sum_{i\in I}(h_i^++h_i^-)\ll_\delta K.            \tag{4}
~~~

For a general $\delta$ take the repeated template there on intervals of length at least $\delta N/2$ with its width reduced in proportion.

The lattices are nested by padding at either end and primitive in their kernels. For $i>C_0ND$ the last coordinate maps $M_i$ onto $\mathbb Z$ and $k_i\le k_{i-1}$. Every sublattice of $\Gamma_i=P_i\Lambda_i$ of rank $a$ has covolume at least $e^{\tau a}$. Every orthogonal quotient of $M_i$ by a primitive sublattice has determinant at most $e^{\tau a}$ in rank $a$. These facts come from the same projection bounds.

Write $l=\lfloor\delta N/2\rfloor$. Fix $0\lt \varepsilon\lt \delta/100$. Put $a=\lfloor\varepsilon N\rfloor$, $A=C_1\tau e^{2\tau}$ and $b=\lfloor a/(16 A)\rfloor$ with $C_1$ a sufficiently large absolute constant. We prove for either order, displayed for the reverse predictors in the original order,

~~~math
 \begin{aligned}
 &\sum_{i>l}\left(h_i^--\mathbb E_{\mathbb Q}(g_i^-)^2+
                   \mathbb E_{\mathbb Q}(g_i^--U_i^-)^2\right)
 \\ &\qquad\ll_\delta
     \big(\varepsilon+\varepsilon^{-1}e^{-\tau}+o_{\tau,\varepsilon,\delta}(1)\big)K
                          + (1+\tau)(k_b-k_N).
 \end{aligned}                                                       \tag{5}
~~~

Each term is nonnegative. Indeed, writing $g$ for a conditional mean, tilt the original digit by $\exp(2g\xi)$. The normalizing factor $\cosh^2(g)$ is at most $e^{g^2}$. Thus relative entropy is at least $g^2$ plus the divergence to the tilted law. Under (1) we can send the right side divided by $K$ to zero by first fixing $\varepsilon$ small and then choosing a sufficiently large threshold. Equivalently take a diagonal choice with $\tau\to\infty$ slowly. All uses of this choice below follow by fixed-parameter limits.

The proof compares a projected atom at width $l$ with the full return. Keeping the factor $\pi^{-k/2}$ at both widths and the tilt of the projected atom is important for cancellation.

## A lower bound for the full return

We first have

~~~math
           -\ln R\le\ln\det M_N+\tfrac12 k_N\ln\pi+o(K).              \tag{6}
~~~

Indeed $M_N$ is saturated in the integer lattice. Its index in the saturation is either one or $p$ by primitivity in $\Lambda_N$, and $\ln\det M_N\ll_\tau ND=o(\ln p)$ by the [binary atom estimate used in the projection argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes). The probability that $\xi$ belongs to $M_N$ is a lower bound for $R$. It is the integral of $\prod_j\cos^2(\pi z_j)$ against normalized Haar measure on the torus of $`W=\mathop{\mathrm{im}}P_N`$ modulo $W\cap\mathbb Z^N$. Indeed its characters test orthogonality to $W$. The covolume of $W\cap\mathbb Z^N$ is $\det M_N$ by complementary primitive minors, or by duality with the projected integer lattice.

Fix a small $s>0$. The box in $W$ with $`|z_j|\le s`$ maps injectively to that torus. The integrand there is at least $`\exp(-(\pi^2+O(s^2))\|z\|^2)`$. A centered isotropic Gaussian of this density on $W$, after normalization, has coordinate variances $O(D^2)$ since every position is an endpoint of a padded interval of length at least $N/2$. By the Gaussian strip inequality the probability of the box is at least $\exp(-O(N e^{-c_s/D^2}))$. Integrate and then let $s$ decrease to zero, using $k_N\ll K$, to obtain (6).

For clarity, the Gaussian strip inequality used here and below bounds the probability of simultaneous centered intervals below by the product of their marginal probabilities. For a standard Gaussian and a centered symmetric convex set, condition on one linear coordinate. The conditional probability is even and nonincreasing in the absolute coordinate. Indeed write the perpendicular Gaussian density as an integral of centered ball indicators. For each ball the section volumes of the convex set intersected with the corresponding cylinder have this property by Brunn–Minkowski and symmetry. Conditioning on a centered interval therefore increases the probability. Iterate with intersections of strips, representing any centered Gaussian as a linear image of a standard one.

## An upper bound for tilted atoms

For real $u\in\mathbb R^l$ we claim that uniformly in $x$,

~~~math
 \begin{aligned}
 \ln\mathbb E\left[e^{u\cdot\xi_{\le l}}\mathbf1_{\{X_l=x\}}\right]
 &\le \tfrac14\|u\|^2+C\sum_j u_j^4
              -\ln\det M_r-\tfrac12 k_r\ln\pi
 \\ &\quad+O_\delta\left((\varepsilon+\varepsilon^{-1}e^{-\tau}
                    +o_{\tau,\varepsilon,\delta}(1))K
                    +(1+\tau)(k_b-k_r)\right),\quad r=l-2a .
 \end{aligned}                                                       \tag{7}
~~~

This expectation is under independent digits. We prove (7) in detail.

### The Fourier template

For positions $1,\ldots,r$ take the exponents

~~~math
   q_i=\begin{cases}
           A(1+\ln(b/i)) & i\le b,
           \\ 1/2 & b\lt i\le a,
           \\ 1 & a\lt i\le r ,
        \end{cases}
           \qquad S=\mathop{\mathrm{diag}}(s_i),\quad s_i=\sqrt{q_i}.
~~~

The average exponents of the $2a+1$ consecutive translates within width $l$ are at most one at every site. Indeed $\sum_{i\le b}q_i\le2Ab\le a/8$ and hence the first $a$ exponents have total at most $a$. A window of $2a+1$ indices meeting this initial segment either starts at the left edge after truncation, or an omitted part from the left removes large exponents first. More explicitly any suffix of the first $a$ has mean at most one by monotonicity there, and any proper initial segment has sum at most $a$.

At angle $\theta$ with $`|\theta|\le\pi/2`$ the normalized tilted digit has Fourier modulus

~~~math
  F(\theta,u)=\frac{\cos^2\theta+\sinh^2(u/2)}{\cosh^2(u/2)}
                       \le \exp(-\theta^2+C u^4).
~~~

Indeed at zero the log is $-\theta^2-\theta^4/6+O(\theta^6+u^2\theta^2)$, and away from zero the inequality at $u=0$ is strict. Compactness and increasing $C$ give the estimate everywhere. On $`|\theta|\ge0.49\pi`$ one may include a factor $1/4$ on the right, by the same argument since $`\cos^2\theta\,e^{\theta^2}<1/4`$ there.

The normalizing factors together cost at most $`\exp(\|u\|^2/4)`$. Apply Fourier inversion, take absolute values and use $F\le1$ to dominate the product by the geometric mean of the translated products with these exponents. Apply Hölder across translates. In the geometric mean the fourth power errors just proved cost at most $\exp(C\sum_j u_j^4)$ by the bound on average exponents. After their removal the frequency averages are the same by permutation of frequencies.

At positions $i\le b$ periodize the Gaussian majorant. For a representative $`|t|\le1/2`$,

~~~math
 e^{-\pi^2 q_i t^2}
 \le \sum_{m\in\mathbb Z}e^{-\pi^2 q_i(t+m)^2}\Big/H_i,
         \qquad H_i=\sum_{m\in\mathbb Z} e^{-\pi^2 q_i m^2},
~~~

by pairing opposite integers. At all later positions keep the principal representative and the extra factor $1/2$ near the boundary, allowed since $q_i\ge1/2$. The remaining frequency average is bounded above by

~~~math
 \frac1{p\prod_{i\le b}H_i}
       \sum_{z\in S\Lambda_r^\vee} e^{-\pi^2\|z\|^2}
                 \prod_{i>b} L_i(z_i),\qquad
 L_i(v)=\begin{cases}
             1 & |v|<0.49s_i,
             \\ 1/2 & 0.49s_i\le |v|\le s_i/2,
             \\ 0 & |v|>s_i/2 .
          \end{cases}                                               \tag{8}
~~~

Here $\vee$ denotes dual in the span. Indeed the phase vectors modulo one are exactly $\Lambda_r^\vee/\mathbb Z^r$ and have no half-integral coordinates since $p$ is odd.

### Principal representatives in orthogonal coordinates

Let $L^{(j)}=S^{-1}M_j$ padded to width $r$. For $j>b$ let $d_j$ be the unit vector along the projection of $\mathbf e_j$ onto the span of $L^{(j)}$, with positive last entry $\beta_j$. It is orthogonal to the preceding span. In fact, uniformly for these indices,

~~~math
               1-\beta_j^2\le 2\alpha_j^2\ll_{\varepsilon,\tau} D^2.
~~~

Indeed approximate $\mathbf e_j$ by the unscaled projection onto $M_j$ transformed by $s_j S^{-1}$, of norm as an operator at most $\sqrt2$. The $d_j$ are orthonormal. Define $C$ as the matrix of rows $`\mathbf e_j^*-d_j^*`$ for $j>b$, where the star denotes transpose. In particular

~~~math
    z_j=\langle d_j,z\rangle+(Cz)_j,\qquad
    \|C\|\le2,\qquad
    \mathop{\mathrm{tr}}(CC^*)^{1/2}\ll_{\varepsilon,\tau} K\ln(2/D).
                                                                         \tag{9}
~~~

For the trace bound take first just columns $j>b$. Their square matrix $C_0$ is lower triangular, with trace $O_{\varepsilon,\tau}(K)$, and $I-C_0$ is a contraction. Thus $`C_0+C_0^*`$ is positive semidefinite. For $t>0$,

~~~math
 \det(I+t^2 C_0^*C_0)\le\det(I+t C_0)^2
                              \le e^{2t\mathop{\mathrm{tr}} C_0}.
~~~

Taking $t=1/u$ bounds the number of singular values above $u$ by $O_{\varepsilon,\tau}(K/u)$. Integrate up to two, using the bound $N$ through $u=D^2$. The early columns have rank at most $k_b=O_{\varepsilon,\tau}(K)$ since $C$ annihilates the span of $L^{(b)}$. Their norm is at most two. The trace norm triangle inequality proves (9).

Let $`V=(CC^*)^{1/2}`$, $m=D^{-1/2}$ and take a centered Gaussian $G$ with covariance $mV$. Define $`T=m^{-1} C^* V^\dagger G`$ using the inverse on the image and zero on the kernel. Then

~~~math
  \mathop{\mathrm{Cov}}(G,T)=C,\qquad
  \mathop{\mathrm{Cov}}(T)=m^{-1}(C^*C)^{1/2},\qquad
            \ln\mathbb E e^{\|T\|^2/(4\pi^2)}=o_{\varepsilon,\tau}(K).
~~~

The last bound follows by diagonalizing and using (9). Each diagonal entry of $V$ is bounded by the corresponding row norm of $C$ by Cauchy–Schwarz. Thus $`\mathop{\mathrm{Var}}G_j\ll_{\varepsilon,\tau}\sqrt D`$. With $u_0=10^{-3}$ we have for every $z$,

~~~math
 \mathbb E\left[e^{\langle T,z\rangle}
        \mathbf1_{\{\|G-Cz\|_\infty\le u_0\}}\right]
       =e^{\mathop{\mathrm{Var}}(\langle T,z\rangle)/2}
                 \Pr(\|G\|_\infty\le u_0)\ge e^{-o_{\varepsilon,\tau}(K)}.
~~~

This is Gaussian tilting and the strip inequality. It lets us replace $`(Cz)_j`$ by the fixed $G_j$ at an error of at most $u_0$ in each coordinate. More precisely insert the expectation on the left into the sum (8) at cost $\exp(o(K))$, replacing $L_j(z_j)$ inside by

~~~math
              \sup_{|h|\le u_0}
                   L_j\big(\langle d_j,z\rangle+G_j+h\big)
~~~

and dropping the indicator. The weight of $z$ is now Gaussian centered at $T/(2\pi^2)$, with the factor $`\exp(\|T\|^2/(4\pi^2))`$ already estimated.

For fixed $G,T$ sum over orthogonal fibers. First project to the span of $L^{(b)}$, then add each next span through $r$ and finally the orthogonal complement. Projection to a given span has image in the dual of the corresponding lattice. Given previous projections, the newly added coordinates lie in a translate of the dual of the orthogonal quotient. This follows by pairing differences with the larger lattice. We may sum over the entire translate for upper bounds, working from last fiber to first.

In the step at $j>b$ first project the new coordinates onto the span added by the part of $L^{(j)}$ with last coordinate zero, then include the coordinate along $d_j$. Given all the preceding projections, the latter coordinate lies in a translate of a lattice of step $s_j\beta_j$. Indeed the primal quotient in that last direction has length $1/(s_j\beta_j)$ by endpoint surjectivity. For $D$ small we have $\beta_j>0.999$ for all $j>b$. The supremum above allows at most two points in this fiber, and if two are allowed both factors are at most $1/2$. To verify this, the two arguments including the same $G_j$ lie in $[-s_j/2-u_0,s_j/2+u_0]$ at separation at least $0.999s_j$. Their absolute values even after perturbation exceed $0.49s_j$ since $s_j\ge1/\sqrt2$. Consequently **the sum on this fiber is at most one** for every center of the Gaussian.

### The other fibers

Centering a Gaussian on each remaining lattice gives an upper bound by Poisson summation. We use the [stable Gaussian bound in the unequal exponent argument](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#the-change-of-metric-in-the-lattice-estimate). For a lattice in rank $d$ whose sublattices of rank $j$ have determinant at least $v^j$, the log of the sum of $`e^{-\pi^2\|z\|^2}`$ is at most $-d\ln(1-e^{-c v^2})$ for an absolute $c>0$. Fixed changes of Gaussian width only change $c$.

The extra directions at $j>b$ cost $O((1+\tau)(k_{j-1}-k_j))$ in the logarithm. Indeed every orthogonal quotient of the full added primal lattice has determinant at most $(\sqrt2 e^\tau)^h$ in rank $h$, since $S^{-1}$ has norm at most $\sqrt2$. For a quotient of its last-coordinate-zero part of positive rank $h$, quotienting the full lattice by the same sublattice adds the remaining orthogonal length $1/(s_j\beta_j)\ge1$. Thus the determinant bound $(\sqrt2 e^\tau)^{h+1}$ holds for that part. By duality its dual sublattice lower bounds suffice for the stated cost, since that part has rank $k_{j-1}-k_j$.

On the initial span through $b$ the centered dual sum divided by $\prod_{i\le b}H_i$ has logarithm at most $O(\varepsilon^{-1}e^{-\tau}K)$. Here are details to track dependence on the threshold. Split this dual sum in order of the spans $L^{(j)}$ for $j\le b$. Put $k_0=0$ and $m_j=1+k_{j-1}-k_j$. Every orthogonal quotient of the primal increment has determinant at most $(e^\tau/s_j)^h$ in rank $h$ by monotonicity of the first $b$ scales. Thus the log cost at step $j$, discarding $H_j$, is at most $C m_j\exp(-c e^{-2\tau}q_j)$ by the stable estimate. If $j>C_2 ND$ and $k_{j-1}=k_j$, for a sufficiently large absolute $C_2$, the cost after division by $H_j$ is at most $C\alpha_j^2\exp(-c q_j)$. In fact the unscaled primal increment has length $1/\sqrt{1-\alpha_j^2}$ by primitivity, equal codimensions and endpoint surjectivity. Thus the dual step is at least $s_j\sqrt{1-\alpha_j^2}$. Apply the mean value theorem to the log sum $\ln\sum_m e^{-\pi^2 q_j t m^2}$ on $1/2\le t\le1$, as in the [two prefix estimates](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#estimating-the-dual-gaussian-one-prefix-at-a-time).

Both exponential factors are at most $e^{-5\tau}(j/b)^2$ for large enough $C_1$. With $i_0=\lceil C_2ND\rceil$ the corresponding sum before the factor $e^{-5\tau}$ is bounded by

~~~math
  C b^{-2}\left(i_0^3+\sum_{j\le b}j^2\alpha_j^2+
                      \sum_{i_0\lt j\le b}j^2(k_{j-1}-k_j)\right)
                   \ll (ND)^2/b.
~~~

Indeed the early $m_j$ sum to at most $i_0$, and at subsequent drops $m_j\le2(k_{j-1}-k_j)$. Sum by parts and apply (3), with $i_0\le b$ for small enough $D$. This gives the claimed cost by the choice of $b$.

It remains to sum in the complement of the span of $L^{(r)}$. Put $`W_r=\mathop{\mathrm{im}}P_r`$, $`V_r=(P_r S^2 P_r)|_{W_r}`$ and let $J$ map $W_r$ by $S^{-1}$ followed by projection onto $S W_r$. Then $`J^*J=V_r^{-1}`$ since $J$ is the inverse adjoint of $`S|_{W_r}`$ with target $S W_r$. The final primal quotient is $J\Gamma_r$. By Poisson summation the centered dual sum is

~~~math
       \pi^{-k_r/2} \det(J\Gamma_r)
           \sum_{z\in J\Gamma_r}e^{-\|z\|^2},\qquad
       \det(J\Gamma_r)=\frac{p}{\det M_r\sqrt{\det V_r}}.
~~~

In the sum one may first drop all expansion factors of $J$, and then bound the effect of contractions by the reciprocal product of their singular values using Poisson summation. The original sum on $\Gamma_r$ has log at most $\eta k_r$. After combining with $(\det V_r)^{-1/2}$ only eigenvalues of $V_r$ below one can increase the bound. They are at least $1/2$, so their log cost is at most

~~~math
       C\mathop{\mathrm{tr}}(I-V_r)_+
          \le C\sum_{j\le a}\|P_r\mathbf e_j\|^2
          \ll_\delta \varepsilon K .
~~~

Use the variational description of the positive trace, then (3) by padding from either end at width at least $r/2$. This proves (7) after dividing by $p$ and combining all the fiber estimates. All estimates with $o(K)$ in this calculation are for fixed $\tau,\varepsilon,\delta$.

## The entropy of the returning digits

For the remainder write $\mathbb E_Q$ for expectation under $\mathbb Q$. Apply (7) to $Y=P_l\xi_{\le l}$ at a possible value $z$, using $u=2z$. The event $Y=z$ implies a fixed value of $X_l$ since $M_l$ is saturated as in (6). Also $`u\cdot\xi_{\le l}=2\|z\|^2`$ there. Thus the negative log independent probability of $Y=z$ is bounded below by

~~~math
         \ln\det M_r+\tfrac12 k_r\ln\pi+\|z\|^2-C\sum_j z_j^4
                             -\mathcal E,
~~~

where $\mathcal E$ denotes the order of the right side of (5). Under $\mathbb Q$ the expectation of the fourth power sum is $O_\delta(ND^4)$ by (3) and the column norm bound at width $l$. The law of $Y$ conditional on $X_l$ is unchanged by conditioning on return. Consequently the mean negative log independent probability of the observed $X_l$ is that of the observed $Y$ less $\mathsf H(Y\mid X_l)$, costing at most $\eta k_l$. This first quantity equals $\sum_{i\le l} h_i^-$ by the reverse chain rule, since the remaining prefix must achieve its prescribed value and otherwise follows the original conditional law. Subtracting from (6) gives

~~~math
 \sum_{i>l} h_i^-
    \le \ln\frac{\det M_N}{\det M_r}-\mathbb E_Q\|Y\|^2+O_\delta(\mathcal E)
    \le \tfrac12\sum_{i>l}\alpha_i^2-\mathbb E_Q\|Y\|^2+O_\delta(\mathcal E).
                                                                         \tag{10}
~~~

Here $k_r\ge k_N$. At equal successive codimensions the log determinant increases by $-\tfrac12\ln(1-\alpha_i^2)$, bounded by $\alpha_i^2/2+O_\delta(D^4)$. At drops it increases by at most $\tau(1+k_{i-1}-k_i)$ by the quotient bound. Use also $l-r=2a$.

For a lower estimate write $u_i=(I-P_i)\mathbf e_i/\sqrt{1-\alpha_i^2}$ at $i>l$, embedded by zero padding. These form an orthonormal system perpendicular to the span of $M_l$. Bessel's inequality gives

~~~math
 \begin{aligned}
 \sum_{i>l}\mathbb E_Q(2\xi_i U_i^--(U_i^-)^2)
  &=\sum_{i>l}\mathbb E_Q\big(\xi_i^2-(1-\alpha_i^2)
                                      \langle u_i,\xi\rangle^2\big)
  \\ &\ge -\mathbb E_Q\|Y\|^2
             +\sum_{i>l}\alpha_i^2\mathbb E_Q\langle u_i,\xi\rangle^2
  \\ &\ge -\mathbb E_Q\|Y\|^2+\tfrac12\sum_{i>l}\alpha_i^2-o_\delta(K).
 \end{aligned}
~~~

The last step uses $`\|u_i-\mathbf e_i\|=O_\delta(D)`$ with (3) and $`\sum_i|\mathbb E_Q\xi_i^2-1/2|\ll N\sqrt D`$ by Pinsker and (3). We may replace $\xi_i$ in the first product by $g_i^-$ at total cost $O_\delta(\sqrt\eta K)$. Indeed given $X_i$, the predictor is $\mathbb E_Q(\xi_i\mid X_i)$ by conditional independence. Revealing $P_i\xi_{\le i}$ in addition changes it in squared mean by at most twice the conditional mutual information by Pinsker. Use Cauchy–Schwarz, (3) and $\mathbb E_Q(U_i^-)^2\le\alpha_i^2$. Combining with (10) proves (5).

## From the predictors to the two differences

From here assume (1) and take the slow diagonal choice following (5), so both predictor errors in (5) sum to $o(K)$ on $I$. We show

~~~math
 e_i=\tfrac12 \mathbb E_Q\big[(U_i^+-U_i^-)^2\mid \xi_i=0\big]
                         +\text{error},\qquad
               \sum_{i\in I} b_i=o(K),                               \tag{11}
~~~

where the sum of absolute errors is $o(K)$.

Work with the unscaled reading, $v=v_i$. For independent digits let $A(x)$ be the probability of $X_{i-1}=x$ and $B(x)$ that of the suffix after $i$ equaling $-x$. For $s=0,\pm1$ set

~~~math
            F_s(x)=\sqrt{A(x)B(x+sv)/R},\qquad F=F_0.
~~~

Write $a(x),c(z)$ for $g_i^+$ at $X_{i-1}=x$ and $g_i^-$ at $X_i=z$ respectively, using zero at null arguments. Use $\simeq$ between arrays in $(i,x)$ to mean that the sum of squared differences over $i\in I,x$ is $o(K)$. We have

~~~math
        F_s(x)\simeq F(x)(1+s a(x)),\qquad
        F_s(x)\simeq F(x+sv)(1+s c(x+sv)).
                                                                         \tag{12}
~~~

For the first identity compare the conditional digit law with the exponential tilt in (5) at its mean $a(x)$. The squared distance of their square roots is at most the relative entropy. The square root of the tilted likelihood relative to the original digit law is $e^{sa(x)}/\cosh(a(x))$. Multiply by the square root of the true past reading mass and use the comparisons for both $s$ and zero. Since each original digit probability is at least $1/4$, this gives $F_s\simeq Fe^{sa}$. The Taylor error uses $\sum_{i\in I}\mathbb E_Q(g_i^+)^4=o(K)$, which follows by comparing with $U_i^+$ via (5), boundedness of $g_i^+$ and the fourth moment $O_\delta(D^4)$ of $U_i^+$ from (3). Specifically split at $`|U_i^+|\ge |g_i^+|/2`$. The other identity is the reverse calculation.

We may replace $F(x+sv)c(x+sv)$ by $F(x)c(x)$ up to $\simeq$. First replace $F(x+sv)$ by $F_s(x)$ against $c(x+sv)$ by (12) and the fourth moment bound. Let $Z(x)$ be the mean of $\langle P_i\mathbf e_i,(\xi_{\lt i},0)\rangle$ given $X_{i-1}=x$ under the independent law. Given that reading and $\xi_i=s$ the past has the same conditional law on a return. Hence

~~~math
     F_s(x)c(x+sv)\simeq F_s(x)(Z(x)+s\alpha_i^2)\simeq F_s(x)Z(x)
~~~

by Jensen, (5) and $\alpha_i=O_\delta(D)$. The sum of $(F_s^2+F^2)Z^4$ is $O_\delta(ND^4)$ by (3) and Jensen. Since $\sum(F_s-F)^2=O_\delta(K)$ by (12) and (4), we have $F_s Z\simeq F Z$ by Cauchy–Schwarz. The case $s=0$ now proves the replacement.

Subtract the relations (12) to get $F(x+sv)-F(x)\simeq s F(x)(a(x)-c(x))$. Adding the two signs proves the assertion about second differences after division by $`\|F\|_2=\sqrt{2\mathbb Q(\xi_i=0)}\ge1`$. Squaring the first difference gives (11) by (4), (5) and Cauchy–Schwarz, since the normalized $F^2$ is the omitted law before division of the reading by $v$.

## Bounding the variances and testing the shift

Put $\lambda_i^2=\alpha_i^2+(\alpha_{N+1-i}')^2$. We claim

~~~math
 \begin{aligned}
  \sum_{i\in I}(h_i^++h_i^--\lambda_i^2/2)_+
           +\sum_{i\in I}(e_i-\lambda_i^2/4)_+ &=o(K),
               \\ \sum_{i\in I}(\lambda_i/\sqrt\pi-D_i)_+ &=o(ND).
 \end{aligned}                                                       \tag{13}
~~~

The following rounding of widths permits using the Fourier calculation with varying projection vectors. Partition widths in $I$ into intervals of length at most $\gamma N$ with $O(1/\gamma)$ intervals for fixed small $\gamma>0$. Round each width up to the right endpoint of its interval. Use the same procedure on the reflected interval for the reversed widths. At a width $i$ rounded to $j$ replace $P_i\mathbf e_i$ by the restriction of $P_j\mathbf e_j$ to its last $i$ entries. This is still a functional of $P_i$ by padding, and the squared norm of the change is at most $\alpha_i^2-\alpha_j^2$ by nested projections. Its sum over $I$ is $O_\delta(\gamma K)$ by monotonicity. Thus in linear forms the change costs $O_\delta(\gamma K)$ in summed mean square by (3), including for omitted returns. Each rounded row has norm $O_\delta(D)$ and the sum down any column of squared coefficients is $O_{\delta,\gamma}(D^2)$ since on each interval we use translates of a single list.

For the full return, Fourier inversion gives for any real vector $t$

~~~math
      \mathbb E_Q(t\cdot\xi)^2
       \le \tfrac12\sum_j t_j^2(1+\epsilon_j),
            \qquad \epsilon_j=2\mathbb Q(\xi_j=0)-1.
~~~

Indeed give frequencies mass proportional to $\prod_j\cos^2\theta_j$, where $\theta_j=\pi z v_j/p$ at frequency $z$. Then $\epsilon_j$ is the expectation of $\tan^2\theta_j$ by removing a cosine factor. Differentiating twice the product with arguments $\theta_j+s t_j/2$ at $s=0$ and negating gives the displayed expression less the expectation of $(\sum_j t_j\tan\theta_j)^2$. All cosines are nonzero since $p$ is odd. The same upper bound holds under an omitted return at $i$, summing over $j\ne i$, with $\epsilon_j$ replaced by $2\mathbb Q(\xi_j=0\mid\xi_i=0)-1$. For either expression an upper bound at $j\ne i$ is $C(\sqrt{h_j^+}+\sqrt{h_j^-})$. For the conditional one, use Pinsker in the order in which $i$ comes before $j$ and $\mathbb Q(\xi_i=0)\ge1/2$. These upper bounds sum over $j$ to $O(N\sqrt D)$ by (3).

Apply the full estimate to the two rounded predictors separately and the omitted estimate to their difference, whose two parts have disjoint support after removing $i$. The column bounds make the total variance error $o_{\delta,\gamma}(K)$. Undo the rounding at cost $O_\delta(\sqrt\gamma K)$ by Cauchy–Schwarz and let $\gamma$ decrease to zero. Equations (5) and (11) now give the first line of (13).

For the second line use the joint projected translation in [the proof of (15)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#two-fixed-coefficient-lists). Let $\widetilde U_i^\pm$ denote the rounded forms, and $\widetilde\lambda_i^2$ the sum of the two squared endpoint norms at rounded widths. Under the omitted return put $V_i=(\widetilde U_i^--\widetilde U_i^+)/\widetilde\lambda_i$ when the denominator is positive, and zero otherwise. Its law has total variation from translation by $\widetilde\lambda_i$ at most

~~~math
       D_i+C(h_i^++h_i^-+\sqrt{I_i}+\sqrt{I_{N+1-i}'}),
       \qquad I_i=\mathsf I(\xi_i;P_i\xi_{\le i}\mid X_i).
~~~

Indeed the joint transfer shifts the two projections by $P_i\mathbf e_i$ and the negative of its reverse counterpart. The rounded functionals are valid on these projections and their endpoint entries are the squared norms at the rounded widths. Thus the scalar shift is as claimed. The errors sum to $o(ND)$ by (3)–(5) with the slow choice of thresholds.

The coefficient rows of $V_i$ after deleting the omitted entry have squared norms at most one, column square sums $O_\gamma(1)$ by the grid, and maximum absolute entry $O_\delta(D)$. The last bound uses $`|\langle P_j\mathbf e_j,\mathbf e_t\rangle|\le\alpha_j\|P_j\mathbf e_t\|`$ and padding. The [paired frequency estimate (16)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#a-gaussian-lower-bound-at-the-origin) therefore gives, for each fixed $t$ and the characteristic functions $\phi_i$,

~~~math
          \sum_{i\in I}\big(e^{-t^2/4}-\phi_i(t)\big)_+=o(N).
~~~

Indeed the individual lower estimates there lose at most a constant depending on $t$ times $D^2+\epsilon_i+\sum_j t_{ij}^2\epsilon_j$ for row entries $t_{ij}$. Smooth by an independent centered Gaussian of fixed standard deviation $s>0$. The sum of the positive deficits of the densities at zero from $1/\sqrt{\pi(1+2s^2)}$ is $o(N)$ by dominated convergence. Their derivatives are bounded in terms of $s$, so testing on a half-line and using $\widetilde\lambda_i=O_\delta(D)$ gives

~~~math
           \sum_{i\in I}\left(\frac{\widetilde\lambda_i}
                                  {\sqrt{\pi(1+2s^2)}}-D_i\right)_+
                      =o(ND).
~~~

Undo the rounding at cost $O_\delta(\sqrt\gamma ND)$ by the endpoint telescoping above. Let $\gamma,s$ decrease to zero to prove the second line of (13). Since $\lambda_i=O_\delta(D)$, this gives $`\sum_{i\in I}(\lambda_i^2-\pi D_i^2)_+=o(K)`$. Combining the two lines proves (2).


## The shape of the first difference and the lower bound on the second

Under (1) we in fact have, on all but $o(N)$ indices of $I$,

~~~math
 \boxed{\displaystyle
       D_i=\lambda_i/\sqrt\pi+o(D),\qquad
       e_i=\lambda_i^2/4+o(D^2),\qquad
       b_i\ge12 e_i^2-o(D^4).}                                      \tag{14}
~~~

Here $\lambda_i$ is for the diagonal choice in (5). The lower bound improves the coefficient $100/9$ for general arrays in the [second difference inequality](a-second-difference-bound-at-the-minimum-match-count.md#a-second-difference-inequality-with-a-sharp-constant) for these cuts and this one translation.

Take any sequence of good cuts, meaning that each squared error per cut in (5), (11), (12) and the replacement following (12) is $o(D^2)$, and $I_i,I_{N+1-i}'=o(D^2)$ for the two information terms. Here (11) uses absolute error in its first assertion and $b_i=o(D^2)$ in its second. These choices discard $o(N)$ cuts by the summed estimates, taking the bounds to zero slowly. In particular $h_i^++h_i^-=O_\delta(D^2)$. If $\lambda_i=o(D)$ then (11), (3) and $D_i\le\sqrt{2e_i}$ prove (14). By passage to subsequences it remains to consider $\lambda=\lambda_i\gg D$.

Set $f=f_i$, $\mu=\mu_i$. Let $V=(U_i^--U_i^+)/\lambda$ under the omitted return, with conditional law $Q_x$ at the scaled reading $x$. The law of $V$ has uniformly bounded moments of all orders by (3) since the coefficient vector after omission has norm at most one. Write $z(x)=(c(v_i x)-a(v_i x))/\lambda$ using the two conditional means in (12). By (5) and the first difference calculation,

~~~math
       \mathbb E(V-z(x))^2=o(1),\qquad
       \|f(x+1)-f(x)+\lambda z(x) f(x)\|_2=o(\lambda).
                                                                         \tag{15}
~~~

Consequently $\mu(x)-\mu(x+1)=2\lambda z(x)\mu(x)+o_{\ell^1}(\lambda)$. We also have

~~~math
 \sum_x\min(\mu(x),\mu(x+1))
                 \mathop{\mathrm{TV}}(Q_x+\lambda,Q_{x+1})=o(\lambda).
                                                                         \tag{16}
~~~

Indeed this is the conditional part of the joint projection transfer used in (13), now without rounding. The cost on common mass is bounded by the two entropy terms and the square roots of the information terms times an absolute constant, as in [the comparison (9)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#transferring-a-match-to-the-projected-reading). Use any probabilities for null bins.

The same estimate holds with weight $\mu(x)$ in (16). In fact the distances $d(x)$ there have $\sum\mu d=O(\lambda)$ by (16) and $D_i=O(\lambda)$. Thus $`\sum\mu |z|d=o(1)`$ by Cauchy–Schwarz, which gives the assertion by the expansion of $\mu(x)-\mu(x+1)$. For bounded smooth $\psi$ with bounded first two derivatives we obtain

~~~math
 \begin{aligned}
   \lambda\mathbb E\psi'(V)
     &=\sum_x\mu(x)\big(Q_{x+1}\psi-Q_x\psi\big)+o(\lambda)
     \\ &=2\lambda\sum_x\mu(x)z(x)Q_{x+1}\psi+o(\lambda)
       =2\lambda\mathbb E[V\psi(V)]+o(\lambda).
 \end{aligned}
~~~

Here $Q_x\psi$ denotes integration. The second equality shifts the sum. In the last one we can replace $Q_{x+1}\psi$ by $Q_x\psi$ by (16), the bounded derivative and the same Cauchy–Schwarz argument, and then use (15). The identity characterizes the centered Gaussian $Z$ of variance $1/2$. Indeed on each weakly convergent subsequence the exponential tests $\psi(v)=e^{\mathrm i t v}$ give the characteristic function equation $\phi'(t)=-t\phi(t)/2$, and the moment bounds give tightness and convergence of all moments. Thus $V$ tends to $Z$. Equations (15) and the expansion of $\mu(x)-\mu(x+1)$ prove the first two asymptotics in (14), since $`\mathbb E|Z|=1/\sqrt\pi`$.

For the last bound we may assume $b_i=O(\lambda^4)$ by passage to a subsequence. Use the periodic step function with value $f(j)$ on $[j,j+1)$ along the cycle of addition by one. Average twice over a unit interval starting at the argument to give a periodic $C^1$ piecewise quadratic function $g$. Then

~~~math
 \int(g'')^2=b_i,\qquad
 \|g-f\|_2=O(\lambda),\qquad
 \|g'-(f(\cdot+1)-f)\|_2=O(\lambda^2).
~~~

The differences on the right here refer to step functions. These estimates follow by averaging, since the derivative after the first average is the first difference and the second derivative after both averages is the forward second difference. We may add an arbitrarily small positive constant to $g$ to ensure positivity, at $o(\lambda^2)$ cost in the second estimate.

Write $W=g'/(\lambda g)$. Under the measure $`g^2\,dx`$, of total mass tending to one, $W$ converges in law and second moment to $Z$. Indeed $g'/\lambda$ differs in $L^2$ by $o(1)$ from the step function $-zf$ by (15). For a bounded Lipschitz test $\psi$ first replace the weight $g^2$ by $gf$ at $o(1)$ cost, then compare $\psi(W)$ with $\psi(-z)$ under this weight by

~~~math
   \int gf|W+z|
      \le \|f\|_2\|g'/\lambda+zf\|_2+\|zf\|_2\|g-f\|_2=o(1).
~~~

Finally replace $gf$ by $f^2$ and use symmetry of the limiting Gaussian. The second moment follows by the same norm approximation of $g'/\lambda$.

For each smooth compactly supported $\psi$ take a bounded antiderivative $\Psi$. Integrate the derivative of $g^2\Psi(W)$ over a period. This gives

~~~math
     \int \frac{g''}{\lambda^2g}\psi(W)g^2
           =\int \big(W^2\psi(W)-2W\Psi(W)\big)g^2
           \longrightarrow \mathbb E[(Z^2-1)\psi(Z)].
~~~

The limit follows by Gaussian integration by parts. Cauchy–Schwarz on the left gives

~~~math
     \liminf b_i/\lambda^4
       \ge \frac{\mathbb E[(Z^2-1)\psi(Z)]^2}{\mathbb E[\psi(Z)^2]}.
~~~

Approximate $z^2-1$ by smooth cutoffs in Gaussian $L^2$ to get $3/4$. Since $e_i\sim\lambda^2/4$ this proves the coefficient $12$. Truncation here avoids any assumption on the fourth moments of a logarithmic derivative at small values of the probability.

## A criterion using a reducing unit

Suppose $y$ lifts to an algebraic unit of degree $d$ and log measure $H>0$ with $H\to0$. Let $E(t)$ denote the log covolume of $t$ successive shifts of its minimal polynomial $P$, less $tH$. Suppose

~~~math
       d+E(N-d)=o(NH),\qquad d\ln N=o(N).                             \tag{17}
~~~

Then (1) holds and

~~~math
 \boxed{\displaystyle
          D\sim2\sqrt{H/\pi},\qquad
          \sum_i w_i e_i\sim H,\qquad
          \sum_i w_i b_i\ge (12-o(1))H^2.}                            \tag{18}
~~~

For $j>d$ let $L$ be the lattice of fitting integer polynomial multiples at width $j$. We have for $\tau>H$,

~~~math
                   k_j\le d+\frac{E(j-d)}{\tau-H}.                     \tag{19}
~~~

Indeed put $`t=\mathop{\mathrm{rank}}L-\mathop{\mathrm{rank}}(M_j\cap L)`$, at least $k_j-d$. Comparing $M_j$ with $M_j+L$ and projecting onto the orthogonal complement gives

~~~math
     e^{\tau t}\le \frac{\det(M_j+L)}{\det M_j}
             \le \frac{\det L}{\det(M_j\cap L)}
             \le e^{t H+E(j-d)} .
~~~

For the last step, any integral lattice of polynomial multiples of $P$ has log determinant at least its rank times $H$. Use a basis with distinct lowest nonzero positions by integral elimination. Orthogonalize from highest such position to lowest. Each residual still has a nonzero integer first coefficient and is a real polynomial multiple. Its coefficient norm is at least $e^H$ by Jensen and Parseval after removing initial zeros, since the quotient has constant of absolute value at least one. The same argument shows $E(t)$ nondecreasing.

By the [projected entropy bound](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#entropy-of-the-transitions-at-interior-cuts) with $L$ at width $N$,

~~~math
        -\ln R\le (N-d)H+E(N-d)+O(d)\le (1+o(1))NH .
~~~

The [single-site square comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-two-chain-rules) gives $e_i\ll h_i^++h_i^-$ individually. Thus $D^2=O(H)$ by $D_i^2\le2e_i$ and $w_i\le2/N$. Conversely the [norm and projection test (9)–(11)](resampling-one-leg-of-an-ordinary-return-to-count-matches.md#a-translation-bound-at-each-individual-cut) gives $D_i\gg\sqrt H$ at each cut. Indeed $NH+d\ln(4N)\lt \ln p$ eventually. This proves $K\asymp NH$, so (19) and (17) give $k_j=o(K)$ throughout the interior, proving (1).

We need the sharp version of that lower bound,

~~~math
      D_i\ge (2/\sqrt\pi-o(1))\sqrt H
                                  \quad\text{outside }o(N)\text{ cuts}.
                                                                         \tag{20}
~~~

Use [the two Blaschke lists for the polynomial and its reverse](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#two-fixed-coefficient-lists), normalized with common entry $\alpha=\sqrt{1-e^{-2H}}$ at distance zero and squared norm one on each side. Their difference divided by $\sqrt2$ on omitted digits changes by $\sqrt2\alpha$ under every positive-mass match. Indeed all congruences identifying two prefix readings, two suffix readings, or a pair differing by one at the omitted site are polynomial identities at the unit by the norm test. The two lists annihilate those polynomial multiples. The scalar translation thus costs at most $D_i$ directly. The individual row and column bounds used in (13) hold here with maximum entry $O(\sqrt H)$ and column square sums at most one. The same paired frequency and smoothing argument proves (20).

By (14) and (20), $\lambda_i^2\ge (4-o(1))H$ at typical interior cuts. To sum these bounds sharply, the Bessel calculation following (10) gives

~~~math
    \sum_{i>l} h_i^-\ge
          \tfrac12\sum_{i>l}\alpha_i^2-o(K)
~~~

since $h_i^-\ge\mathbb E_Q(g_i^-)^2$,
$`\mathbb E_Q\|Y\|^2\le k_l=o(K)`$ and the information cost is $o(K)$. The same estimate holds **on $I$ alone** by starting the orthonormal system at its first index and stopping at its last one, subtracting only the projected energy at the preceding width. Apply both orders to get

~~~math
    (2+o(1))NH\ge \sum_i(h_i^-+h_i^+)
      \ge\sum_{i\in I}(h_i^-+h_i^+)
      \ge \tfrac12\sum_{i\in I}\lambda_i^2-o_\delta(K)
      \ge (2-o_\delta(1))|I|H .
~~~

For each fixed $\delta$, $\lambda_i^2\ll_\delta H$ on $I$, and (11), (13), (14) give
$\sum_{i\in I} e_i=\tfrac14\sum_{i\in I}\lambda_i^2+o_\delta(NH)$ and
$\sum_{i\in I} D_i=\sum_{i\in I}\lambda_i/\sqrt\pi+o_\delta(N\sqrt H)$, using $D_i^2\le2e_i$ on exceptional cuts. The total $e_i$ outside $I$ is $O(\delta NH)+o_\delta(NH)$ by the entropy bound just proved. Passing to weights costs $o_\delta(H)$ for the mean of $e_i$ and $o_\delta(\sqrt H)$ for the mean of $D_i$ on $I$, since $`\sum_i|w_i-1/N|=o(1)`$ by Pinsker, $w_i\le2/N$ and the same exceptional set estimates hold. Apply Cauchy–Schwarz for the upper bound on the mean of $D_i$, (20) for the lower bound, and then let $\delta$ decrease to zero. For the second difference sum keep only typical cuts of $I$ in (14) with $e_i\ge(1-o(1))H$. This proves (18).

Both the [selected near-minima at the original prime](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) and the [independent copies at sufficiently large admitting primes](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies) satisfy (17). In the first case (5) at the link gives $d+E(N-d)\ll NH/\ln N$ and $d\ln N=o(N)$. In the second case first fix the unit including the root extension and only then take the prime sufficiently large depending on it. For a fixed unit $E(N-d)=O_P(\ln N)$. Indeed the orthogonal complement of the fitting multiples is spanned over the complex numbers by the rows $(1,z,\ldots,z^{N-1})$ over the roots $z$ of $P$. The integer multiple lattice is primitive, with minor one on its first $N-d$ columns by the unit endpoint. Thus its determinant is the row volume of this evaluation matrix divided by the absolute minor on the last $d$ columns, by complementary minors. That minor is fixed in absolute value since the product of root moduli is one. Hadamard on the rows gives the claimed bound. Consequently the thresholds on the primes can be raised so that both little-oh conditions in (17) hold along the sequence.

These results concern displacement one. Using the second difference bound for many directions in the same prime requires control of the other translations. Also the fraction $b/N$ in (5) decreases as $\tau$ increases. Controlling the dimension drop above one fixed fraction while increasing the threshold would not by itself give (1).

## One ratio at one displacement with no auxiliary checks

The extra conditions can be eliminated from a sharp lower bound on a single finite ratio. For the original prime and multiplier put

~~~math
                e=\sum_i w_i e_i,\qquad B=\sum_i w_i b_i .
~~~

These need only the omitted return counts and the displacements one and two. In fact $B=8e-2e(2)$ by expanding the squares, where $e(2)$ uses displacement two throughout the definition of $e$. We have $e>0$ by the first cut.

**Corollary.** Along every sequence of eligible primes and multipliers with $e\to0$,

~~~math
             \boxed{\displaystyle \liminf \frac{B}{e^2}\ge12.}        \tag{21}
~~~

If uniform exponential ordinary subset growth fails, there are such sequences with $B/e^2\to12$. Therefore uniform growth is equivalent to the existence of constants $\epsilon,c>0$ such that at every eligible prime and multiplier

~~~math
                      0\lt e\le\epsilon\quad\Longrightarrow\quad
                                  B\ge(12+c)e^2.                      \tag{22}
~~~

Both (21) and the question (22) are free of lifting, lattice or additional regularity hypotheses. We do not prove the strict gain in (22).

### The dimension bound follows from a bounded ratio

For (21) it suffices by passage to subsequences to suppose $B=O(e^2)$. On the edge from $x$ to $x+1$ put $u=f_i(x)+f_i(x+1)$ and $`v=|f_i(x+1)-f_i(x)|`$. Use the measure giving each edge weight $w_i u^2$ and the function $Z=v/u$, with value zero at zero denominator. The first two moments are $2D,2e$ and the fourth moment is at most $C B$ by [the discrete fourth power estimate (4)](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#a-discrete-second-difference-estimate). Consequently

~~~math
                   (2e)^3\le (2D)^2 C B,\qquad
                   D^2\asymp e ,
~~~

by Hölder and $D^2\le 2e$. In particular $D\to0$ and $K\asymp Ne$.

By the [single-site comparison (1)](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) the log number of binary readings on the whole word is $O(\sum_i e_i)=O(Ne)$, using $w_i\ge1/(2N)$. Hence at each fixed large threshold $\ln\det M_j\le B_\tau(j)\ll_\tau K$ for every width, by the [binary atom comparison](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes). For $j=\lfloor cN\rfloor$ at fixed $c>0$, every column of $P_j$ has norm at most $C_c D$ by (3) and padding. Select $k_j$ independent columns. Their volume is at least the covolume of $P_j\mathbb Z^j$, which is the reciprocal determinant of the saturation of $M_j$, hence at least $1/\det M_j$. Hadamard gives

~~~math
           k_j\ln(1/(C_c D))\le\ln\det M_j\ll_\tau K .
~~~

This proves $k_j=o(K)$ and (1). In particular the conclusions (2) and (14) about typical interior cuts hold throughout this bounded ratio regime.

### A shorter proof of the predictor estimate for this ratio

In this regime the interior part of (5) can also be obtained without the tilted atom comparison. Fix one large threshold $\tau$. Write $F_j=\max(\alpha_j,\alpha_j')$. We have
$\sum_j F_j^2\ll K$. Indeed $B_\tau(N)=O(K)$ and the increment at $j$ dominates $\alpha_j^2/2$. If the last coordinate is inactive the increment is $\tau$. Otherwise intersect the minimizer with the hyperplane of last coordinate zero. The orthogonal quotient length is at least $1/\sqrt{1-\alpha_j^2}$ by integrality, and the intersection cost at the preceding width is at least the minimum there. Repeat in reverse order.

For $l$ a fixed fraction of $N$ let $r=\lfloor l/(100 A_0)\rfloor$ with $A_0$ the sufficiently large fixed constant in the [unequal exponent atom bound in the proof of (4)](a-square-root-bound-for-the-loss-of-all-matches.md#entropy-at-a-variable-distance-from-both-ends). Before comparison with the cost at width $N$, that estimate gives

~~~math
   \ln\max_x\Pr(X_l=x)
      \le -B_\tau(r)+O\left(k_r+(ND)^3/r^2+
                                   \sum_{j\le r}(j/r)^2 F_j^2\right).
~~~

Specifically the first $O(ND)$ sites cost $O((ND)^3/r^2)$ in the dual sum. The remaining drops are summed by parts using $k_j\le j F_{\lceil j/2\rceil}^2$, as at the link. Also $B_\tau(l)-B_\tau(r)\ll k_r+\sum_{r\lt j\le l} F_j^2$ by the equal-codimension increments.

Take $M$ lengths $l$ decreasing by a fixed factor larger than $200 A_0$ from $\lfloor\delta N/2\rfloor$, rounding down. The intervals $(r,l]$ are disjoint, while for each fixed $j$ the weights $(j/r)^2$ over $r\ge j$ sum to $O(1)$. The terms $k_r$ and $(ND)^3/r^2$ are $o(K)$ at each of these fixed scales. Thus at some such $l$,

~~~math
     \sum_{i\le l}h_i^-\ge-\ln\max_x\Pr(X_l=x)
                       \ge B_\tau(l)-O(K/M)-o_{M,\delta}(K).
~~~

Subtract this from $-\ln R\le B_\tau(N)+O(k_N)$. As in (10),
$B_\tau(N)-B_\tau(l)\le\tfrac12\sum_{i>l}\alpha_i^2+o_{M,\delta}(K)$,
since $k_l=o(K)$. Now the Bessel calculation following (10) has initial cost at most $k_l$ and information error $o_{M,\delta}(K)$. This bounds the left side of (5) restricted to $I$ by $O(K/M)+o_{M,\delta}(K)$. Let $M$ increase and repeat in the other order. Thus (11)–(14) apply directly for this ratio at a single fixed threshold, with information errors in (13) negligible by $k_l=o(K)$.

### Summing (14)

Testing the second difference of $f_i$ against $f_i$ gives $b_i\ge4 e_i^2$. Thus any set of cuts of total weight $q$ contributes at most $`\sqrt{qB}/2=O(\sqrt q\,e)`$ to the mean of $e_i$. Keep the cuts in $I$ satisfying (14). Those discarded have weight $O(\delta)+o_\delta(1)$, by the bounds on $w_i$. Cauchy–Schwarz and (14) now imply

~~~math
      B\ge12\left(\sum_{\text{kept }i}w_i e_i\right)^2-o_\delta(D^4)
         \ge\left(12-O(\sqrt\delta)-o_\delta(1)\right)e^2
~~~

for small fixed $\delta$. Let $\delta$ decrease to zero to prove (21).

We obtain additional restrictions throughout the regime $B=O(e^2)$, $e\to0$,

~~~math
 \begin{aligned}
    -\ln R&\sim Ne,\qquad \tfrac\pi4\sum_i w_i D_i^2\sim e,
     \\ B&\ge12e^2+4\sum_i w_i(e_i-e)^2-o(e^2).
 \end{aligned}                                                       \tag{23}
~~~

Indeed the Bessel calculation following (10) applies just to $I$ by starting immediately before its first cut and stopping at its last. The initial mean squared projection is at most the codimension there, which is $o(K)$ by the dimension bound. Use $h_i^-\ge\mathbb E_Q(g_i^-)^2\ge\mathbb E_Q(2g_i^-U_i^--(U_i^-)^2)$ and the reversed estimate for $h_i^+$. Together with the first line of (13) this gives $\sum_{i\in I}(h_i^++h_i^-)=\tfrac12\sum_{i\in I}\lambda_i^2+o_\delta(K)$. This last expression equals $2\sum_{i\in I}e_i+o_\delta(K)$ by (14), the bound on $\lambda_i$ and the estimate on discarded sets. Outside $I$ the single-site square comparison gives $h_i^++h_i^-\ll e_i$, hence a total $`O(\sqrt\delta\,Ne)+o_\delta(Ne)`$. Replacing the uniform weights by $w_i$ in the mean of $e_i$ costs $o(e)$ by Cauchy–Schwarz since $\sum_i w_i e_i^2=O(e^2)$, $`\sum_i|w_i-1/N|=o(1)`$ and $1/(2N)\le w_i\le2/N$. Letting $\delta$ decrease proves the entropy assertion by the two chain rules. The mean of $D_i^2$ follows from (14) and $D_i^2\le2e_i$ by the same discarded set bound.

For the last line keep $4e_i^2$ in the lower estimate for $b_i$ at every cut and use (14) for the remaining $8e_i^2$ on the kept cuts. Cauchy–Schwarz as above proves (23). In particular $B/e^2\to12$ forces $e_i/e\to1$ in weighted mean square and $D\sim2\sqrt{e/\pi}$ by (14), since $D_i/\sqrt e$ stays bounded in weighted mean square.

### Equality if growth fails

Use the [ordinary construction under failure of growth](a-second-difference-bound-at-the-minimum-match-count.md#computing-the-coefficient-for-ordinary-returns-under-failure-of-growth), with base unit of log measure $H\to0$, prime root extension of degree $k$ and arbitrarily large admitting primes after fixing the unit and extension. We only need the translation by one. At each cut this acts solely on the class containing the omitted digit in the [product of cut laws](a-square-root-test-for-matches-at-every-large-block-length.md#what-a-cut-sees). There is no change of class for this displacement or its double. All other factors have total probability one and drop out of the squared norms. Within a fixed class the weights of the successive cuts are proportional to the conditional zero probabilities $q_t$. Thus it suffices to compute the norms for the omitted law including its clock at either of the two possible class lengths.

In the [expansion (5) for this law](a-second-difference-bound-at-the-minimum-match-count.md#the-change-of-density-and-the-second-difference), $\phi$ is its square root, $T$ translates the argument by one and

~~~math
       T^{\pm1}\phi=\phi\big(1\pm\sqrt H A_0+H(A_0^2/2-2)\big)
                                  +o_{\ell^2}(H).
~~~

Under $\phi^2$ the second and fourth moments of $A_0$ tend to $2$ and $12$ respectively by the same result. Hence $`\tfrac12\|T\phi-\phi\|^2\sim H`$ and

~~~math
          \|(T+T^{-1}-2I)\phi\|^2
                    = H^2\mathbb E_{\phi^2}(A_0^2-4)^2+o(H^2)
                    \sim 12H^2 .
~~~

Averaging the classes gives $e\sim H$, $B\sim12H^2$, proving the sharpness assertion. Conversely uniform growth bounds $e$ away from zero by the single-site comparison and $w_i\ge1/(2N)$, so (22) follows by taking $\epsilon$ small enough. This proves the equivalence.
