# A single squaring for two binomial comparisons

Use the [two comparisons (1)](recovering-a-power-substitution-from-two-match-series.md#a-pair-of-multipliers) with just $m=2$. Thus $x=y^2$, both multipliers have order at least the bit length $n\ge k^8$ of the prime $p$, and

~~~math
                E=\mathcal E_k(p,x)+\mathcal E_k(p,y)=o(k).
~~~

The [power equation argument](recovering-a-power-substitution-from-two-match-series.md#why-the-power-equation-lifts-exactly) gives lifts $\alpha,\beta=\alpha^2$ with $P_\alpha(X)=P_\beta(X^2)$ and common log Mahler measure $H\asymp 1/k$.

**Theorem.** There is an absolute $b>0$ such that, writing $\delta=k^{-b}+(1+E)/k$, we have

~~~math
  \boxed{\begin{aligned}
      |kH-1|&\ll\delta,
      \\ \sup_{1\le l\le Ck}\sum_i r_i(l)^2&\ll_C\delta,
      \\ \sup_{|I|\le C/k}\frac1H
             \sum_{\substack{|\lambda|>1\\\arg\lambda\in I}}
                         \ln|\lambda|&\ll_C\sqrt\delta .
  \end{aligned}}                                                       \tag{1}
~~~

Here $C>0$ is fixed. For either lift use its conjugates $\lambda$, arcs $I$ in radians and the negative logs $r_i(l)$ of the singular values of its [contraction](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) raised to power $l$. Thus even a cluster of expanding roots in one arc of length $C/k$ carries a vanishing fraction of the measure.

## Two independent copies of a quadratic form

Let $K_{\beta,j}$ denote the [profile matrix](the-exact-match-profile-through-logarithmically-many-decay-times.md#statement-for-the-finite-counts) and $S_j$ the upper shift of size $j$. For the Blaschke product $B_\beta$ with constant term $e^{-H}$ and zeros reciprocal to the expanding roots, [identity (18)](the-exact-match-profile-through-logarithmically-many-decay-times.md#the-exact-threshold-when-each-singular-value-stays-near-one) reads

~~~math
       K_{\beta,j}=T^*T-(T^{-1})^*T^{-1},\qquad T^{-1}=B_\beta(S_j).
~~~

The expanding roots of $\alpha$ occur in opposite pairs, so $B_\alpha(z)=B_\beta(z^2)$. Permuting even and odd sites together makes $S_{2j}^2$ the direct sum of two copies of $S_j$. Therefore $K_{\alpha,2j}$ is the direct sum of two copies of $K_{\beta,j}$ in this ordering.

Put $G(v)=2\Phi(-\sqrt v)$ for the standard normal distribution function $\Phi$. At each fixed $u>0$ and $j=\lfloor uk\rfloor$, let $`X=Z^*K_{\beta,j}Z/4`$ for a standard real Gaussian vector $Z$ and let $X'$ be an independent copy. By the [profile comparison for the lifts](the-low-degree-lift-for-a-long-binomial-comparison.md#reading-the-scale-back-from-the-profile),

~~~math
           \mathbb E G(X)\to G(u),\qquad
           \mathbb E G(X+X')\to G(2u).
~~~

For a quantitative version take one $k\le j\le 2k$ and set $u=j/k$. We can arrange

~~~math
       |\mathbb E G(X)-G(u)|+|\mathbb E G(X+X')-G(2u)|\ll\delta .     \tag{2}
~~~

Indeed the [binomial approximation (2)](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail) gives total error $O(1+E)$ for $J_x(j),J_y(2j)$ against the two targets in this range. Average over $j$ and use the [additive profile error](the-exact-match-profile-through-logarithmically-many-decay-times.md#two-gaussian-replacements) $O(H^b)$ for bounded $jH$.

## The strict Jensen inequality

For $v>0$ put $F_v(q)=G(G^{-1}(q)+v)$ on $[0,1]$, extending continuously at zero. At $t=G^{-1}(q)$ in the interior,

~~~math
       F_v'(q)=e^{-v/2}\sqrt{t/(t+v)},\qquad
       -F_v''(q)=\frac{v\sqrt{2\pi}\,e^{(t-v)/2}}{2(t+v)^{3/2}} .
~~~

Thus $F_v$ is concave, with $-F_v''$ bounded below by a positive constant when $v$ ranges over a compact subinterval of $(0,\infty)$. Also $F_0$ is the identity. Put $w=G^{-1}(\mathbb E G(X))=u+O(\delta)$. Apply Jensen first at fixed $X'$ and then to $F_w$ to obtain

~~~math
    \mathbb E G(X+X')\le\mathbb E G(w+X')
                   \le G(2w)-c\mathop{\mathrm{Var}}G(X).
~~~

It follows from (2) that $`\mathop{\mathrm{Var}}G(X)\ll\delta`$. Write $r_i=r_i(j)$ for $\beta$. The [two Gram matrices](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-determinant-and-two-complementary-matrices) give

~~~math
     \mu=\mathbb E X=\tfrac12\sum_i\sinh(2r_i)\asymp1,\qquad
     \sigma^2=\mathop{\mathrm{Var}}X=\tfrac18\mathop{\mathrm{tr}}(K_{\beta,j}^2)
                         \ge\tfrac12\sum_i r_i^2 .
~~~

Indeed $\sum_i r_i=jH\asymp1$ and one summand has eigenvalues $e^{2r_i}-1$. We have $`\sigma^2\ll\mathop{\mathrm{Var}}G(X)`$. To see this, $\mathbb E(X-X')^4\ll\sigma^4$ by diagonalization and expansion in independent centered normal squares. By Markov and Cauchy–Schwarz, at least half the second moment of $X-X'$ lies where $\max(X,X')\le R$ for a large absolute $R$. On that interval $|G'|$ is bounded below.

Now $\mu-jH\ll\sum r_i^3\ll\delta$, and $\mathbb E G(X)=G(\mu)+O(\sigma^2)$. For the latter, the tangent remainder at $\mu$ is bounded by $C(X-\mu)^2$ by Taylor expansion above $\mu/2$ and boundedness below $\mu/2$. This proves $|jH-u|\ll\delta$ and the first assertion of (1).

For lengths $l\le j$ the matrices $K_{\beta,l}$ are principal submatrices, so their squared Hilbert–Schmidt norms are $O(\delta)$. To extend to $l\le Ck$, the quantity $`\|I-A^l(A^l)^*\|_{\rm HS}`$ for the contraction $A$ is subadditive in $l$ by telescoping. Its square is $\sum_i(1-e^{-2r_i(l)})^2\asymp_C\sum_i r_i(l)^2$ since $lH=O_C(1)$. Split into boundedly many pieces of length at most $j$. The two Gram matrices then give $`\|K_{\beta,l}\|_{\rm HS}^2\ll_C\delta`$ by the triangle inequality. The direct sum at $2l$ and restriction to $l$ give the same bound for $\alpha$, proving the second assertion.

## Testing the angular moments

For either lift write $a_\lambda=\ln|\lambda|>0$ and $\theta_\lambda=\arg\lambda$ for its expanding conjugates. Put $\mu_d=H^{-1}\sum_\lambda a_\lambda e^{-\mathrm i d\theta_\lambda}$. Take $l=\lfloor c k\rfloor$ with $c>0$ sufficiently small depending on $C$, so $lH\le1$ and $cC\le1$. We show

~~~math
          K_l=4H(\mu_{t-s})_{0\le s,t\lt l}+O_{\rm HS}(\delta).         \tag{3}
~~~

Indeed for $U=B(S_l)$ we have

~~~math
   \|U-I\|_{\rm HS}^2=2l(1-e^{-H})-\sum_i(1-e^{-2r_i(l)})
                         \le 2\sum_i r_i(l)^2\ll\delta .
~~~

Thus $D=-\log U$ has Hilbert–Schmidt norm $O(\sqrt\delta)$. In $`K_l=e^{D^*}e^D-e^{-D^*}e^{-D}`$ the even orders cancel, leaving $`2(D+D^*)+O_{\rm HS}(\delta^{3/2})`$. The Taylor series of $-\log B$ at zero gives diagonal $H$ in $D$ and superdiagonal $d\ge1$ equal to

~~~math
       2\sum_\lambda a_\lambda e^{-\mathrm i d\theta_\lambda}
                    \frac{\sinh(d a_\lambda)}{d a_\lambda}
                  =2H\mu_d+O(H\delta).
~~~

Here $`l a_\lambda\le\ln\|A^{-l}\|=\max_i r_i(l)\ll\sqrt\delta`$ by the spectral radius bound. The sum is real by conjugation. The entry errors cost $O(lH\delta)$ in Hilbert–Schmidt norm, proving (3).

Test (3) on the unit vector with entries $e^{\mathrm i t\theta}/\sqrt l$ at the midpoint $\theta$ of $I$. The main quadratic form is

~~~math
          \frac4l\sum_\lambda a_\lambda
                    \left|\sum_{t=0}^{l-1}
                           e^{\mathrm i t(\theta-\theta_\lambda)}\right|^2
                    \gg l\sum_{\theta_\lambda\in I}a_\lambda .
~~~

The left side is $O(\sqrt\delta)$ by (3) and the matrix bound. Since $lH\asymp_C1$, this proves the arc estimate. In fact squaring the Hilbert–Schmidt norm of the main matrix in (3) gives

~~~math
    16\sum_{\lambda,\eta}a_\lambda a_\eta
             \left|\sum_{t=0}^{l-1}e^{\mathrm i t(\theta_\lambda-\theta_\eta)}\right|^2
                       \ll\delta .
~~~

Thus two independent expanding roots drawn with probabilities $a_\lambda/H$ have angular distance at most $C/k$ with probability $O_C(\delta)$. The argument requires both comparisons and leaves open whether the exceptional pairs exist.
