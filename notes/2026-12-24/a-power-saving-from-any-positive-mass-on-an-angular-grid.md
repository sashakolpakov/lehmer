# A power saving from any positive mass on an angular grid

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$ and $L=\ln(1/H)$. Select any conjugation-invariant set of contracting conjugates of total log mass $`h=\sum_z-\ln|z|`$. For a positive integer $m$ let $`h_b`$ be the selected mass nearest angle $2\pi b/m$.

**Theorem.** Fix $\eta,\kappa>0$ and $`0<\lambda<1`$. Assume that $H$ is sufficiently small and

~~~math
        h\ge\eta H,\qquad
        \beta=\max_z\mathop{\mathrm{dist}}(m\arg z,2\pi\mathbb Z)
                     +3m\max_b h_b\le H^\kappa .                    \tag{1}
~~~

For the [exponential integral and signed count](a-power-saving-below-the-transition-from-random-blocks.md#one-expanding-root-carrying-a-positive-share) there exists $\delta=\delta(\lambda,\eta,\kappa)>0$ such that for every finite set $I$ of positions,

~~~math
   \boxed{\displaystyle
      0\le\ln Z_I(\lambda H/2)\le\ln F_I(\lambda H)
                 \ll |I|H^{1+\delta}.}                              \tag{2}
~~~

The same holds on expanding conjugates using their reciprocals, by reversing the positions. The fraction of occupied cells can go to zero. The number of conjugates in a cell and the ratios of their log moduli are unrestricted. The unselected conjugates are arbitrary. In particular $\lambda$ may be larger than $h/H$.

The proof selects occurrences in an actual returning word by following the covariance of a sum of random powers. Each selected occurrence reduces a point probability. At the same time the total change of log determinant bounds the number of possible sites for all the other occurrences. Hölder's inequality on the character torus lets us use both estimates together.

## Sites and bins

Take $n$ a multiple of $mD$, where $D=\lfloor H^{-\kappa/4}\rfloor$. On $[0,n)$ the exponential integral $`F_n(t)`$ is the sum of

~~~math
         W_t=\prod_{j,\sigma}\frac{(t/2)^{k_{j,\sigma}}}{k_{j,\sigma}!}
~~~

over nonnegative integer tables of occurrences of $\sigma\alpha^j$, $\sigma=\pm1$, with total sum zero. Put $`P(t)=\lim_n n^{-1}\ln F_n(t)`$. We use the following two bounds.

* On any finite mask $J$, $`\ln F_J(t)\le |J|P(t)`$ by [monotonicity of the single-site increment](a-power-saving-below-the-transition-from-random-blocks.md#the-cost-of-omitting-a-random-half-of-the-blocks).
* At $`t_*=\lambda_*H`$ with $`\lambda_*=(1+\lambda)/2`$, we have $`P(t_*)=o(H)`$ by the [unconditional pressure limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement).

Use the [grid coordinates (3)](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing) in a real Euclidean space, with transpose denoted by $`*`$. Thus for $\mu=mh$,

~~~math
  \begin{gathered}
     \|A\|\le\beta,\qquad A+A^*=\mu\,\mathbb E_s v_s v_s^*,
      \qquad \|v_s\|^2=2,
     \\ u_s(a)=e^{-aA}v_s,\qquad B(a)=e^{-aA}e^{-aA^*},
     \qquad -B'(a)=\mu\,\mathbb E_s u_s(a)u_s(a)^* .
  \end{gathered}                                                     \tag{3}
~~~

The average is over all $m$ residues. The semigroup is contractive, $A$ is invertible, and $`\alpha^j\mapsto u_s(j/m)`$ is an additive reading for $s=j\bmod m$.

Each bin is specified by a time $a=0,D,2D,\ldots,n/m-D$ and residue $`0\le s<m`$. It contains the $D$ sites $j=m(a+l)+s$ for $`0\le l<D`$. The following estimate uses an occurrence whose site is drawn uniformly in this bin. Given a covariance $V\succeq B(a)$ and either fixed sign, put

~~~math
             Y=-\sigma A^{-1}(u_s(j/m)-u_s(a)).
~~~

There is an update $W=W(a,s)$ independent of the sign and the draw such that, writing $`\varphi_V`$ for centered Gaussian density,

~~~math
 \begin{aligned}
    \mathbb E_j\varphi_V(z-Y)&\le C_0\varphi_{V+W}(z),
    \\ W&\succeq D^2u_s(a)u_s(a)^*,\qquad
    \mathop{\mathrm{tr}}(V^{-1}W)\le 2D^2+C_0 .
 \end{aligned} \tag{4}
~~~

This is the [one-exponent comparison](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#one-random-exponent) with $l=\lfloor Dx\rfloor$ for a continuous uniform $x\in[0,1)$. For clarity, $j/m-a$ differs from $Dx$ by at most one. For $`u=u_s(a)`$ set

~~~math
 b_i=\frac{(D+1)^{i+1}}{(i+1)!}A^i u,\qquad
 E=2uu^*+\sum_{i\ge1}2^{i+1}b_i b_i^*,\qquad W=D^2 uu^*+E .
~~~

Integrating the exponential series gives $`ee^*\preceq E`$ for $e=Y-\sigma Dxu$ by weighted Cauchy–Schwarz. Since $`\|V^{-1/2}A^i u\|\le\sqrt2\beta^i`$ and $\beta D^2=o(1)$, $`\mathop{\mathrm{tr}}(V^{-1}E)=O(1)`$. Splitting $z=(z-e)+e$ gives $`\varphi_V(z-e)\le \sqrt{\exp(1)}\det(I+V^{-1}E)^{1/2}\varphi_{V+E}(z)`$. Integrate after translation by $\sigma Dxu$, dominating the uniform density by a constant times the standard normal density, to get (4).

## Choosing occurrences and bounding the remaining sites

Run time backwards starting at $T=n/m$. Begin with $V=B(T)$ and maintain $V=B(a)+\sum W$ using updates already made. At each bin time process all occurrences there in a fixed order of residues and signs, selecting an occurrence and adding (4) precisely when

~~~math
                  u_s(a)^*V^{-1}u_s(a)\ge 1/D .
~~~

This needs only counts per signed bin. An update increases $\ln\det V$ by at least $\ln(1+D)$ and at most $\ln(1+2D^2)+O(1)$, by the determinant lemma on the rank-one term and the trace estimate on $E$. Let $d$ count the selected occurrences and $`J_0`$ be the sum of these log determinant jumps. Thus

~~~math
                d\ln D\le J_0\le C d\ln D .                          \tag{5}
~~~

Retain only the list of selected signed bins, including multiplicity. We can reconstruct $V$ everywhere by applying its specified updates. Two facts hold for every such list.

**First, the selected terms have small point probabilities.** Draw their sites independently and uniformly in their specified bins. Then at any prescribed sum their probability is at most

~~~math
                     C_0^d e^{-J_0/2}\le(C_0/\sqrt D)^d .             \tag{6}
~~~

Indeed compare the density of the sum of the corresponding $Y$'s plus an independent Gaussian of covariance $B(T)$ to the moving density $`\varphi_V`$. At each update pay $`C_0`$ by (4). Between updates $V$ increases, so pay at most the square root of the determinant ratio. At the end the supremum of $`\varphi_V`$ cancels all these latter ratios, leaving $`C_0^d e^{-J_0/2}\varphi_{B(T)}(0)`$. An atom before smoothing gives at least its mass times $`\varphi_{B(T)}(0)`$ at its center. The sum of the signed powers determines the sum of the $Y$'s because the same linear map and the specified translations are used throughout.

**Second, every unselected occurrence lies in a common small set of sites.** Use the mask $J$ consisting of entire bins where the quantity in the selection rule is at most $1/D$ **after** all updates at their time. Inverse quadratic forms decrease at the updates, so this includes all unselected occurrences, even in bins with several selected terms. We claim

~~~math
                         |J|\le J_0/h .                              \tag{7}
~~~

For this, set $`Q(a)=e^{aA}V e^{aA^*}\succeq I`$ and extend the backward motion to $-D$, still using $V=B(a)+\sum W$. At jumps the log determinant of $Q$ has the same increases as for $V$. Between jumps its decrease per unit of backward time is

~~~math
         \mu\,\mathbb E_s\left(2-v_s^*Q(a)^{-1}v_s\right)\ge0 .       \tag{8}
~~~

This follows by differentiating (3) and using $`\mathop{\mathrm{tr}}(A+A^*)=2\mu`$. Since $Q(T)=I$ and $Q(-D)\succeq I$, the integral of (8) is at most $`J_0`$.

For a bin included at time $a$, use the whole interval immediately **before** it in numerical time. For $`0<r<D`$,

~~~math
       Q(a-r)\succeq e^{-rA}Q(a)e^{-rA^*},\qquad
       \|Q(a-r)^{-1/2}v_s\|\le D^{-1/2}+\sqrt2 r\beta .
~~~

Indeed take $Q(a)$ after the updates and transport $`v_s`$ by the contraction, which moves it by at most $\sqrt2 r\beta$. The right side is less than one. Thus this bin contributes at least $\mu D/m=hD$ to the integral of (8). Each interval is used at just one bin time, with residues counted separately in the average. This proves (7).

## Fourier comparison at a fixed list

Fix the selected list as above. With selected sites drawn as in (6), let $\nu$ be the law of the selected sum and $\widehat\nu$ its Fourier transform on the character torus. Put

~~~math
        \theta=\min(1/2,1-\lambda/\lambda_*),\qquad t=\lambda H .
~~~

By Parseval, $`|\widehat\nu|\le1`$ and (6),

~~~math
       \int|\widehat\nu|^{1/\theta}\le\sum_y\nu(y)^2
                                  \le C_0^d e^{-J_0/2} .
~~~

Write $G(t)$ for the expected total weight at $t$ of tables on $J$ returning to the negative of the selected sum. Drop every restriction on this remaining table except its sum and mask. Hölder's inequality on the torus gives

~~~math
 \begin{aligned}
    G(t)
      &=\int\widehat\nu(\chi)
                    \exp\left(t\sum_{j\in J}\Re\chi(\alpha^j)\right)d\chi
      \\ &\le \left(C_0^d e^{-J_0/2}\right)^\theta
                          F_J(t/(1-\theta))^{1-\theta}
      \\ &\le C_0^{\theta d}
            \exp\left(\left(-\theta/2+P(t_*)/h\right)J_0\right)
            \le D^{-\theta d/4} .
 \end{aligned}                                                       \tag{9}
~~~

Here $`t/(1-\theta)\le t_*`$. For the last line use (7), (5), $`P(t_*)/h\le\theta/8`$ and $`\ln C_0\le(\ln D)/8`$. These hold eventually under (1).

For each signed bin with $l$ selected occurrences the total selected factor is $(tD/2)^l/l!$ times expectation over the independent draws there. Splitting a table into its selected and remaining terms can only increase its weight when the factorials are split, by the binomial formula. Every returning table admits the indicated split. The order used for the list is determined by signed bin counts, so summing over all possible selected counts and using (9) at $t=\lambda H$ gives

~~~math
              F_n(t)\le\sum_{d\ge0}\frac{(nt)^d}{d!}D^{-\theta d/4}
                             =\exp(ntD^{-\theta/4}).
~~~

Taking the limit over multiples of $mD$ gives $P(t)\ll H^{1+\kappa\theta/16}$. The single-site increment bound and $1+t\cos y\le\exp(t\cos y)$ prove (2).

## Allowing the fraction of mass to tend to zero

The comparison actually gives, for any chosen roots and sufficiently small grid parameter $\beta$,

~~~math
 \boxed{\displaystyle
    P(\lambda_* H)\le\frac{\theta h}{8}
       \quad\Longrightarrow\quad
    P(\lambda H)\le \lambda H \lfloor\beta^{-1/4}\rfloor^{-\theta/4}.}
                                                                        \tag{10}
~~~

Indeed take $D=\lfloor\beta^{-1/4}\rfloor$ throughout. No other step requires a lower bound on $h/H$. In particular the exponent of the saving in $\beta$ is independent of the selected fraction of log mass.
