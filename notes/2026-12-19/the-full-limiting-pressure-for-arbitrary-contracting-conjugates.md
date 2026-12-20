# The full limiting pressure for arbitrary contracting conjugates

We combine two estimates for **one observation of one walk**. A Gaussian comparison accounts for the contracting roots on a finite union of angular grids. Conditional entropy accounts for the remaining roots. Interleaving the two kinds of steps is important. Applying two entropy lower bounds separately to the same observation would only give their maximum.

## Statement

Let $\alpha$ run through nontorsion algebraic units and let $H=\ln M(\alpha)\to0$. Thus the total mass $\sum_{|z|<1}-\ln|z|$ of the contracting conjugates equals $H$. Write $d$ for the degree. For a Haar character $\chi$ of the additive group $\mathbb Z[\alpha]$, put

~~~math
  B_n(t)=\mathbb E_\chi\exp\left(t\sum_{i\lt n}\Re\chi(\alpha^i)\right),
  \qquad P_\alpha(t)=\lim_{n\to\infty}n^{-1}\ln B_n(t).
~~~

The indices start at zero. Write $Z_n(z)$ for the sum over words in $`\{0,\pm1\}^n`$ reading zero at $\alpha$, with one factor $z$ per occupied site. The limits defining the pressure at each unit exist by supermultiplicativity, by the nonnegative Fourier expansions.

**Theorem.** Without any condition on the angles, contraction rates or number of contracting roots, locally uniformly for $\lambda\ge0$,

~~~math
 \boxed{\displaystyle
    \frac{P_\alpha(\lambda H)}H\longrightarrow(\lambda-1)_+,\qquad
     0\le\frac{\ln Z_n(\lambda H/2)}{nH}
                          \le(\lambda-1)_++o(1)\quad(n\ge1).}        \tag{1}
~~~

The normalized log signed series has the same limit when $d\ln(6n)=o(nH)$.

It suffices to prove $P_\alpha(H)=o(H)$. Indeed the pressure is nondecreasing by Fourier positivity and is 1-Lipschitz. Also for $0\le t\le1$,

~~~math
       n(\ln(1+t)-H)-d\ln(6n)
           \le\ln Z_n(t/2)\le\ln B_n(t)\le nP_\alpha(t)
~~~

by the [biased binary lower bound (6)](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit), the pointwise comparison $1+t\cos y\le e^{t\cos y}$ and supermultiplicativity. The empty word gives the lower bound zero.

Suppose, towards a contradiction, $P_\alpha(H)\ge bH$ along a sequence for some fixed $0<b<1$. Below we always take the walk length $n\to\infty$ first at the given unit. In particular every degree, grid denominator and polynomial shift at that unit can be absorbed in an additive width cost independent of $n$.

## Selecting the two sets of roots

For a conjugation-invariant set $U$ write $h(U)$ for its log mass. We use the [grid parameter](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test)

~~~math
   \beta_m(U)=\max_{z\in U}\mathop{\mathrm{dist}}(m\arg z,2\pi\mathbb Z)
                 +3m\max_{j\bmod m}h(U_j),
~~~

where $U_j$ is the part nearest angle $2\pi j/m$. Set the parameter of the empty set to zero. For an integer $k\ge1$ and a real $a>0$ let $C(k,a)$ be the largest fraction of $H$ covered by $k$ conjugation-invariant sets each satisfying $\beta_m\le H^a$ at its own denominator. Define

~~~math
              \theta=\sup_{k,a}\limsup_{H\to0} C(k,a) .
~~~

The upper limits are along the sequence under consideration. The supremum can be taken over $a=1/j$ for positive integers $j$. Fix $0<\epsilon<1/10$. Pass to a subsequence and choose a fixed number $K$ of grids with a fixed exponent $a>0$ covering a set $U$ of mass $h\ge(\theta-\epsilon)H$. In the complement of $U$ every fixed number of grids with any fixed positive exponent can cover at most $\epsilon H+o(H)$. Otherwise adjoining the two lists, with the smaller exponent, contradicts the definition of $\theta$.

After passing to a further subsequence, we can keep a conjugation-invariant subset $Z$ of that complement of mass $g$ with

~~~math
     h+g\ge(1-2\epsilon)H,\qquad
     \sum_{i\ge0} c_i^4=o(H^3),
       \quad c_i=\langle \Pi e_i,\Pi e_0\rangle .                    \tag{2}
~~~

Here $\Pi$ is the orthogonal projection in real $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of $`(z^i)_{i\ge0}`$ for $z\in Z$. We use zero for the empty projection.

To verify (2), first fix a small $\eta>0$. As long as the remaining mass is at least $\eta H$ and its [normalized fourth moment](a-grid-piece-from-a-large-fourth-moment.md#statement) is at least $\eta$, extract the grid piece in that theorem. Each extraction takes at least $c_\eta\eta H$ mass. All the grid parameters are at most $H^{a_\eta}$ with a fixed positive exponent after absorbing constants. This takes at most a fixed number of pieces, so the discarded mass is at most $\epsilon H+o_\eta(H)$. For the remainder either $g<\eta H$ or its normalized fourth moment is below $\eta$. Since

~~~math
       c_0=\sum_i c_i^2=1-e^{-2g},\qquad |c_i|\le c_0,
~~~

the fourth sum is $O((\eta+H)H^3)$ in both cases. In the second case use $g\sum_{i\ge1}(c_i/c_0)^4<\eta$. Take a diagonal subsequence with $\eta\downarrow0$. The discarded pieces need never be included in the original $K$ grids. In particular the number of filters used below stays bounded independently of this diagonal choice.

## Labels for the walk

Apply the [integer polynomial separation](separating-finitely-many-grids-with-integer-polynomials.md#grid-assumptions-and-the-separation-estimate) to $U$ at $t=H$ with the chosen $b$. Use an internal tolerance small enough in terms of $K,\epsilon$ to lose at most $\epsilon H$ mass and have squared error at most $\epsilon$ in (3) below. There are disjoint retained parts indexed by masks $M$, of masses $h_M$ and total mass $h'\ge h-\epsilon H$. On each part use [its grid coordinates](grid-transfer-for-the-continuous-covariance.md#statement) $A_M,S_M,v_M(s)$ at its largest assigned denominator $m_M$. The grid parameters are at most $`H^{a_*}`$ for fixed $`a_*>0`$. There are polynomials $F_M$ and commuting observation operators $-L_M$ with

~~~math
 \begin{aligned}
    G_M&=L_M A_M F_M(S_M),\qquad \|G_M\|\le2,\qquad
              \|(G_M-I)v_M(s)\|^2\le\epsilon,
    \\ \|L_M F_N(S_M)\|&\le H^2\quad(M\ne N),\qquad
    \|L_M\|\le H^{-C_0}.
 \end{aligned}                                                       \tag{3}
~~~

All constants can be fixed along the subsequence and the estimate holds for every residue $s$. All polynomials here and below are integral with bounded sums of absolute coefficients, although their degrees can grow.

On the remaining part $Z$ use $u_i=\Pi e_i$ and $S$ the adjoint of the left shift restricted to its range, so $S^i u_0=u_i$. The [avoidance estimate](avoiding-resonances-on-the-remaining-conjugates.md#statement) applies by the complement property of $U$. Use the updated grid denominators from the separation step and enough factors that $`3a_*P/4>C_0+2`$. It gives another polynomial $F$ and an operator $R$ on this range with

~~~math
 \begin{aligned}
   T&=R F(S),\qquad \|T\|\le1+\epsilon,\qquad
             \|(T-I)u_0\|^2\le30\epsilon H+o(H),
   \\ \|L_M F(S_M)\|&\le H^2\qquad\text{for every retained part}.
 \end{aligned}                                                       \tag{4}
~~~

In addition $R$ is a power series in $S$ with bounded sum of absolute coefficients, by its product of geometric series with fixed regularization. If $Z$ is empty we omit its steps and all assertions involving $F$, including its mean in (5). If there are no retained parts one may simply take $F=1,R=I$.

There is a constant $b_0>0$ independent of the unit such that, for all $n$, a single tilted character mean $f$ satisfies

~~~math
       f(\alpha^j F_M(\alpha)),\ f(\alpha^j F(\alpha))\ge b_0
                         \qquad(0\le j\lt n).                           \tag{5}
~~~

Here $f(x)$ is the mean of $\Re\chi(\alpha^{k_0}x)$ under the weight defining $B_W(H)$, with common shift $k_0$ and $W=n+O(1)$ at the given unit. Both polynomial constructions allow the common translation. The [two-copy inequality and Fourier normalization](the-critical-pressure-and-the-decay-of-a-character.md#a-finite-inequality) give

~~~math
   f\ge0,\quad f(0)=1,\quad
   \sum_x f(x)=e^{WH}/B_W(H),\quad
   \max_\pm f(x\pm y)\ge f(x)f(y).
~~~

A common shift preserves the sum since $\alpha$ is a unit.

## A deterministic schedule for random steps

Fix $L>1$ and a large number $\delta>2$ with $\epsilon\delta^2>e^2$. These are **fixed** when $H\to0$. Use the real direct sum of the grid spaces and, for time $u$ measured in original positions, put

~~~math
       D(u)=\bigoplus_M e^{-u A_M/m_M}e^{-u A_M^*/m_M},
       \qquad \ln\det D(u)=-2u h'.
~~~

Use the joint covariance construction of [the finite grid estimate](adding-the-masses-of-finitely-many-angular-grids.md#a-joint-covariance-in-the-original-exponent-variable) with two changes. The interval of random times has length $\delta$ in the grid coordinates. We also insert a small covariance update at each integer position. We give the details so the information from these choices can be counted separately.

Start at $U_0=n-2\delta\max_M m_M>0$, with the maximum set to one if necessary, and move backwards to zero. Maintain $V=D(u)$ plus all the positive semidefinite updates already made. Let $N=\lfloor U_0\rfloor$. For each $0\le i<N$ include one coin at time $i$ of mean $p=H/L$ if $Z$ is nonempty. For empty $Z$ take $p=0$ and skip all coin estimates. On the grid spaces the transformed step for this coin, before its sign, is the vector $y_i$ with components

~~~math
                   -(L_M F(S_M)) S_M^i v_M(0).
~~~

At time $i$, $`\|y_i\|^2,\|V^{-1/2}y_i\|^2\ll_K H^4`$ by (4) and $V\succeq D(i)$. Add $`W_i=H^{-2}y_i y_i^*`$ whether or not the coin will be used. For centered Gaussian densities this gives the pointwise comparison

~~~math
           \varphi_V(z-Y)\le e^{O_K(H^2)}\varphi_{V+W_i}(z)
                           \qquad(Y=0,y_i,-y_i).                     \tag{6}
~~~

Indeed the log determinant increase is $O_K(H^2)$ and the shift has squared cost at most $H^2$ in the added rank-one covariance. Equivalently use the splitting $z=(z-Y)+Y$ in the quadratic form for $(V+W_i)^{-1}$.


For a grid part $M$ and residue $s$ put $w=e^{-uA_M/m_M}v_M(s)$ on that part and zero elsewhere. Whenever $`\|V^{-1/2}G_M w\|\ge\sqrt\epsilon`$, insert a grid step. Round $u/m_M+\delta x$ up to $j/m_M$ in residue $s$, with $x$ uniform on $[0,1]$. Then $u\le j<n$ and at most $\lceil\delta\rceil+2$ exponents can occur. The original label is $\alpha^j F_M(\alpha)$. For either sign $\sigma$, evaluate the signed label on all parts, apply their operators $-L_B$, and add the translation $\sigma L_M F_M(S_M)w$ on part $M$ only. Denote this transformed step by $Y$. On part $M$ it equals

~~~math
                \sigma\int_0^{(j-u)/m_M}e^{-z A_M}G_M w\,dz .
~~~

The [joint density estimate (5)](adding-the-masses-of-finitely-many-angular-grids.md#the-density-comparison) gives a common deterministic update $W'$ satisfying

~~~math
   \begin{aligned}
      \mathbb E_x\varphi_V(z-Y)&\le C\varphi_{V+W'}(z)
                           &&\text{for either fixed sign},
      \\ \mathop{\mathrm{tr}}W'&\le C\delta^2,\qquad
      \ln\det(V+W')-\ln\det V\ge\ln(1+\epsilon\delta^2).
   \end{aligned}                                                     \tag{7}
~~~

The constant $C$ stays bounded as $\delta$ increases, taking $H\to0$ first. Indeed the Taylor error there costs $`O(H^{2a_*}(\delta+1)^4)`$ and the other parts cost $O_K((\delta+2)H^4)$ in the two trace estimates. The update includes $`\delta^2(G_M w)(G_M w)^*`$.

Make choices at the same time until all grid norms are below threshold, and process integer updates once each, with a fixed tie rule. Move to the next triggering time, integer update or endpoint. The schedule depends only on the deterministic covariance, never on the sampled values. For a prefix with $l$ grid steps the [log determinant argument](adding-the-masses-of-finitely-many-angular-grids.md#accounting-for-every-part) in grid dimension $r$ gives

~~~math
 l\ln(1+\epsilon\delta^2)
      \le 2U_0 h'+r\ln\left(1+\frac{C l\delta^2+O_K(nH^2)}r\right).
~~~

This proves termination. For fixed unit the bound first gives $l=O(n)$, so the last term is $o_n(n)$ and

~~~math
             \limsup_{n\to\infty}\frac l{nH}
                        \le\frac{2}{\ln(1+\epsilon\delta^2)}.          \tag{8}
~~~

Between updates the continuous increase of log determinant per unit of backward time is at most $4\epsilon h'$. Indeed the derivative is the sum over parts of $h_M$ times the residue average of $`\|V^{-1/2} w\|^2`$. This norm is at most $2\sqrt\epsilon$ by (3), $V\succeq D(u)$ and the trigger rule. If there are no parts use zero grid steps, unit Gaussian density in dimension zero, and no determinant costs.

## One observation and two information sums

Now run the schedule **in reverse**, with time increasing. At a grid step choose the exponent independently under its rounding law, then take the better sign for $f$ at the current partial sum. At coin $i$ choose the better sign $\sigma_i$ for the label $\alpha^i F(\alpha)$ before tossing an independent Bernoulli coin $\zeta_i$. Add $\sigma_i\zeta_i\alpha^i F(\alpha)$. Fix the tie rule for signs. Let $X$ be the final reading in $\mathbb Z[\alpha]$. Observe

~~~math
                  \mathcal O=(X,\text{all grid signs}).
~~~

By (5), $f(X)\ge b_0^{l+\sum_i\zeta_i}$. Nonnegativity of relative entropy against $f/\sum f$ and then the cost of recording the signs give the upper bound

~~~math
    \mathsf H(\mathcal O)\le WH-\ln B_W(H)
                    +(l+Np)\ln(1/b_0)+l\ln2 .                        \tag{9}
~~~

The observation is a deterministic function of the successive independent choices (using the rounded exponents). Its entropy is the sum of their mutual informations with $\mathcal O$ conditional on the earlier choices. Write $I_{\rm grid}$ and $I_{\rm coin}$ for the two sums. Conditioning on the past here always includes both kinds of earlier choices.

### Grid information

Given $\mathcal O$ and the past we know the residual $z$ of the transformed sum, including the translations in (7). Indeed the linear evaluation of $X$ gives the full unshifted vector and all translations are determined by the observed signs and the deterministic schedule. Subtract the past steps.

Track the potential $\ln\varphi_V(z)$ in forward order, starting with the final comparison covariance of the backward construction. At a grid step with backward update from $V$ to $V+W'$ the forward potential change is

~~~math
        \Psi=\ln\varphi_V(z-Y)-\ln\varphi_{V+W'}(z).
~~~

Given the past and observation, sum $e^\Psi$ over the **prior** rounding law with $z$ held fixed. The actual sign rule can depend on the rounded exponent. The sum is at most $2C$ by (7), bounding the two sign choices separately. Thus the conditional relative entropy of the posterior rounding law against its prior is at least its posterior mean of $\Psi$ minus $\ln(2C)$. This follows by comparison with the prior reweighted by $e^\Psi$ and normalized. Only the actual posterior needs to be supported on choices consistent with the observed signs.

The forward potential gain at a coin is at most $O_K(H^2)$ pointwise by (6). On the continuous segments the covariance decreases in forward time, so the potential gain is at most half the log determinant decrease. At the start the covariance dominates $I$. At the end the residual is zero and the covariance is $D(U_0)$. The total gain is at least $U_0 h'$. Summing the relative entropies over grid steps therefore gives

~~~math
          I_{\rm grid}\ge (1-2\epsilon)U_0 h'
                           -O_K(nH^2)-l\ln(2C).                     \tag{10}
~~~

This bound uses no information term from a coin.

### Coin information

Assume $Z$ nonempty. Set $`a_0=\|u_0\|^2=1-e^{-2g}`$ and

~~~math
       w_k=p^{-1}\langle T u_k,u_0\rangle,\qquad
       w_{M,k}=p^{-1}\langle R F_M(S)u_k,u_0\rangle\qquad(k\ge0).
~~~

For a coin $i$ we know the remaining original sum from $X$ and the past. Divide by $\alpha^i$, evaluate a polynomial by sending $\alpha^k$ to $u_k$ for $k\ge0$, then apply $`p^{-1}\langle R\,\cdot\,,u_0\rangle`$. The evaluation is well defined since every polynomial vanishing at the unit vanishes at all the selected conjugates, so its coefficient vector projects to zero. Each future grid exponent $j$ is at least its scheduled time and hence at least $i$. We conclude that

~~~math
     D_i+\sum_{j=i}^{N-1} w_{j-i}\sigma_j\zeta_j
        \quad\text{is known given the past and }\mathcal O,\qquad
     D_i=\sum_{\text{future grid steps }(M,j,\sigma)}
                                      \sigma w_{M,j-i}.              \tag{11}
~~~

The moment bounds for the coin coefficients are

~~~math
 \begin{aligned}
    p w_0 &\ge a_0-O(\sqrt\epsilon H)-o(H),
    \\ Q=p\sum_k w_k^2&\le(1+\epsilon)^2 a_0/p,\qquad
              \sup_k|w_k|\le(1+\epsilon)a_0/p,
    \\ p\sum_k w_k^4&=o(1),\qquad p\sum_k |w_k|^3=o(1).
 \end{aligned}                                                       \tag{12}
~~~

The first line follows from (4) and $a_0\le2H$. For the second use $`\sum u_k u_k^*=I`$ on the projection space, contractivity of $S$ and (4). For the third, each of $T$ and $R F_M(S)$ is a series $\sum_{j\ge0}b_j S^j$ with $\sum_j |b_j|$ bounded by a constant independent of the unit. Thus the corresponding sequence of inner products is $\sum_j b_j c_{k+j}$. Its $\ell^4$ norm is at most $\sum_j |b_j|$ times the $\ell^4$ norm of $c$. By (2) the fourth power is $o(H^3)$, which suffices since $p=H/L$ at fixed $L$. The third absolute moment follows by Cauchy–Schwarz. The same argument gives

~~~math
                p\sum_k w_{M,k}^2\le Q_*,\qquad
                p\sum_k w_{M,k}^4=o(1)                              \tag{13}
~~~

for a fixed $`Q_*>0`$ that can depend on $L$ and the filter bounds but is independent of $\delta$.

Apply the [interleaved entropy inequality](entropy-of-a-sparse-walk-with-predictable-signs.md#a-finite-entropy-inequality) to (11). For $R_i=\sigma_i(\zeta_i-\mathbb E[\zeta_i\mid\text{past},\mathcal O])$ it gives

~~~math
       I_{\rm coin}\ge
           Np\big((1-p)w_0-Q/2-o(1)-\sqrt Q\big)
                         +\sum_i\mathbb E[R_i D_i] .
~~~

Here $o(1)$ comes from (12) with $L$ fixed. For each grid step the vector of its contributions to the $D_i$ is chosen, up to a sign, from at most $\lceil\delta\rceil+2$ deterministic vectors. Entries following that step are zero. The remaining entries are portions of the sequence in (13), read backwards. The [maximum estimate for posterior sums](the-cost-of-future-labels-in-a-sparse-entropy-estimate.md#application-with-interleaved-labels) therefore bounds the absolute correction by

~~~math
         l\left(4\sqrt{Q_*\ln(2\lceil\delta\rceil+4)}+o(1)\right) .
~~~

This step permits all dependence of the realized labels and signs on the other choices and on the observation. The error is uniform in $n$ at fixed $\delta,L$. By (12), $a_0=2g+O(H^2)$ and $p\sqrt Q\ll H/\sqrt L$. Consequently

~~~math
 \begin{aligned}
       I_{\rm coin}\ge {}&
           N\left(g-O(\sqrt\epsilon H+H/\sqrt L)-o(H)\right)
          \\ &-l\left(4\sqrt{Q_*\ln(2\lceil\delta\rceil+4)}+o(1)\right).
 \end{aligned}                                                       \tag{14}
~~~

The constants in the first big-O are absolute. If $Z$ is empty this lower bound is automatic with $g=0$.

## Taking the limits

Combine (9), (10) and (14) using $\mathsf H(\mathcal O)=I_{\rm grid}+I_{\rm coin}$. The factors $N/n,U_0/n,W/n$ tend to one as $n\to\infty$ at the fixed unit. Recall $h'+g\ge(1-3\epsilon)H$. Divide by $nH$, take the width limit using (8), then let $H\to0$ along the subsequence. Since $P_\alpha(H)\ge bH$, we obtain

~~~math
    b\le C_1(\sqrt\epsilon+1/\sqrt L)+\frac{\ln(1/b_0)}{L}
       +\frac{2\big(\ln(4C/b_0)+4\sqrt{Q_*\ln(2\lceil\delta\rceil+4)}\big)}
                    {\ln(1+\epsilon\delta^2)} .
~~~

Here $C_1$ is absolute. For fixed $\epsilon$ the grids, tolerances, filter bounds and $b_0$ are chosen before $L$ or $\delta$. The coefficient $`Q_*`$ may grow with $L$. First let $\delta\to\infty$ with $L$ fixed. The last fraction vanishes. Then let $L\to\infty$, and finally $\epsilon\downarrow0$. This contradicts $b>0$ and proves (1).

The theorem determines the pressure **if** log measures tend to zero. It does not exclude such a sequence. In particular it does not supply an absolute positive lower bound for the log measure or a fixed exponential rate for binary sums.
