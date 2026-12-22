# Retaining the rank cost after thinning to a power of the rate

Let $F=[0,n)\cap\mathbb Z$, $n\ge2$, and let $`y_i=T^iy_0`$ for an automorphism $T$ of a finite abelian group. This includes ordinary powers of any nonzero multiplier in a prime cycle. Write $S$ for the log number of distinct binary sums on $F$. For $I\subseteq F$ use the integer relation lattice $`\Lambda_I`$ of the $`y_i`$ on $I$ and the cost

~~~math
   B_t(I)=\min_{M\subseteq\Lambda_I}
       \left(\ln\det M+t(|I|-\mathop{\mathrm{rank}}M)\right),
   \qquad u=\ln\sqrt2,\quad B=B_u(F),\quad b=B/n .
~~~

Determinants are covolumes in the real spans, with $\det0=1$. The [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $S\le2B\le96 S$. Write $A(I)$ for the negative log peak probability of the binary sum with independent fair bits on $I$.

For every fixed $`0<\alpha<1/(2\ln2)`$, if $I$ retains each site independently with probability $q\ge b^\alpha$, then

~~~math
         \boxed{\quad\mathbb E B_u(I)\gg_\alpha B,
                     \qquad \mathbb E A(I)\gg_\alpha B.\quad}         \tag{1}
~~~

In particular $\alpha=0.70$ is admissible. This gives a constant fraction even for polynomial thinning in $b$. For $\ln(1/q)=o(\ln(1/b))$ the [earlier random mask estimate](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) gives asymptotically the full cost.

Here is an application to frequency sets. Give the character group its normalized uniform measure $\mu$ and set $`f_i(\chi)=|1-\chi(y_i)|^2/4`$. In the prime cycle this is $\sin^2(\pi \xi x^i/p)$ at frequency $\xi$. For every probability law $\pi$ on the character group and every fixed $`1\le r<2\ln2/(2\ln2-1)`$,

~~~math
          \boxed{\quad S\ll_r D(\pi\Vert\mu)
                    +\mathbb E_\pi\sum_{i\in F} f_i^r.\quad}        \tag{2}
~~~

In particular $r=2$ and $r=3$ both work. For a uniform law on a band the first term is the negative log density. Thus even a bound on the sixth powers of the distances of the phases to zero can suffice in a band argument. These estimates do not give a positive lower bound on $b$ alone.

## A mesh of deletion thresholds

We first work with an arbitrary list in a finite abelian group. We prove for all $`0<q\le1`$ and $\kappa>2\ln2$ the estimates

~~~math
 \begin{aligned}
  \mathbb E B_u(I)&\gg_\kappa B_{q^\kappa}(F),
  \\ -\ln\int\exp\left(-q\sum_{i\in F}f_i\right)d\mu
                       &\gg_\kappa B_{q^\kappa}(F).
 \end{aligned} \tag{3}
~~~

We use the [deletion estimates (4) and (5)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Fix a current set $J$ of sites. At threshold $s$ take the largest-rank minimizer on $J$ and let $`E_s`$ consist of the sites used by at least one member of that lattice. The sets $`E_s`$ increase with $s$. Let $`\rho_i`$ be the first threshold of activity of $i$, or infinity if there is none. For $`i\in E_s`$, let $`p_i(s)`$ be the squared distance of its coordinate unit vector from the minimizing span. For $`0<s\le t`$ sufficiently small the cited bounds give

~~~math
 \begin{aligned}
    p_i(s)&\le1-e^{-2s},\qquad
    \sum_{i\in E_s}p_i(s)
                \le \frac{2 B_s(J)}{\ln(1/(1-e^{-2s}))},
    \\ d_i(t)&:=B_t(J)-B_t(J\setminus\{i\})
                  \le \max\{-\tfrac12\ln(1-p_i(s)),\ 2s-t\}
                           \qquad(i\in E_s).
 \end{aligned}
~~~

Always $`0\le d_i(t)\le t`$. Also $`B_s(J)`$ has right derivative equal to the codimension of the chosen minimizer, in particular at least $`|J\setminus E_s|`$.

Fix $`0<\lambda<1/2`$ and a finite mesh $\mathcal M$ of $[1/2,1]$ containing both endpoints with gaps at most $1/2-\lambda$. For each site active at $t$, use the **first** mesh point $v$ with $`i\in E_{vt}`$. If $v=1/2$ only the projection term is needed. Otherwise $`2vt-t\le2(\rho_i-\lambda t)`$. For an inactive site $t\le2(t-\lambda t)$. Thus in every case

~~~math
     d_i(t)\le 2(\min(t,\rho_i)-\lambda t)_+
          +\sum_{v\in\mathcal M:\,i\in E_{vt}}
                        -\tfrac12\ln(1-p_i(vt)).
~~~

Summing the first term amounts to integrating twice the number of inactive sites from $\lambda t$ to $t$. At each mesh point the sum of the projection terms is $`O(B_t(J)/\ln(1/t))`$. We obtain

~~~math
       \sum_{i\in J}d_i(t)
          \le 2(B_t(J)-B_{\lambda t}(J))
                         +\frac{C_\lambda B_t(J)}{\ln(1/t)}.        \tag{4}
~~~

This replaces the threshold ratio $1/4$ in the earlier deletion argument by any fixed ratio below $1/2$. Keeping the **current** cost in the error makes the loss multiplicative.

## The range of thinning

Choose $`\lambda<1/2`$ close enough to $1/2$ and $\eta>0$ sufficiently small that

~~~math
                     \eta+2\ln(1/\lambda)<\kappa .
~~~

Put $L=\ln(1/q)$ and first take $L$ sufficiently large in terms of these choices. For $j\ge0$ let $`t_j=e^{-\eta L}\lambda^j`$, and let $`J_*`$ be the largest $j$ with $`t_j\ge q^\kappa`$. Then $`t_0\le u`$ and

~~~math
        J_*=\left\lfloor\frac{(\kappa-\eta)L}{\ln(1/\lambda)}
                  \right\rfloor\ge (2+c_\kappa)L
~~~

for some $`c_\kappa>0`$. Let $`I_z`$ retain each site with probability $e^{-z}$ independently. Write $`G_j(z)=\mathbb E B_{t_j}(I_z)`$. Differentiating the finite expectation by deletion at rate one and using (4) gives, for $`0\le j<J_*`$,

~~~math
           G_j'(z)\ge -(2+C_\lambda/(\eta L))G_j(z)+2G_{j+1}(z).
~~~

For $`j\le J_*`$ we have $`G_j(0)\ge B_{q^\kappa}(F)`$. Starting from $`G_{J_*}\ge0`$ and integrating successively with the common integrating factor gives

~~~math
  G_0(L)\ge e^{-C_\lambda/\eta} B_{q^\kappa}(F)
                e^{-2L}\sum_{j=0}^{J_*-1}\frac{(2L)^j}{j!}.
~~~

The Poisson probability here tends to one by the variance bound. This proves the first part of (3) at small $q$. For $q$ bounded below, monotonicity in the mask gives the estimate at a fixed small $`q_0`$ instead. We use $`B_{q_0^\kappa}(F)\ge q_0^\kappa B_1(F)`$ by concavity in the threshold and $`B_0(F)=0`$.

For completeness, the heat integral at a fixed large coefficient $a$ satisfies for every $J$

~~~math
          -\ln\int\exp\left(-a\sum_{i\in J}f_i\right)d\mu
                                \gg B_u(J).                           \tag{5}
~~~

Indeed let $`g_s`$ be the discrete Gaussian on $\mathbb Z$ of weights proportional to $e^{-j^2/(2s^2)}$, with $s$ a sufficiently large absolute constant. Its characteristic function in turns is at least $`e^{-2\pi^2s^2\|v\|^2}`$, with distance to the nearest integer denoted by $`\|v\|`$. Hence for $a=\pi^2s^2/2$ it dominates $e^{-a\sin^2(\pi v)}$. By Fourier inversion the integral in (5) is at most $`g_s^{\otimes |J|}(\Lambda_J)`$. The [Gaussian lattice estimate (5)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) at $\tau=e^4$ bounds the negative log of this probability below by a fixed multiple of $`B_u(J)`$.

The negative log integral is concave in the vector of coefficients by Hölder. Average (5) over $J=I$ to see that the cost with constant coefficient $aq$ is at least a fixed multiple of $`\mathbb E B_u(I)`$. Scaling back by $1/a$ loses at most that factor by concavity and the value zero at the origin. This proves (3).

## Returning to powers and to the band

Assume $b>0$, since otherwise $S=0$. At all sufficiently small $b$ the [full-interval activity estimate (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate) gives $`B_{4b}(F)\ge (1-O(1/\ln(1/b)))B`$. This is the step requiring successive images under an automorphism. A minimizer at threshold $4b$ on the first half is nonzero by its cost. Both ends are active by shifting and maximality. All positions are then active on the full interval, giving the needed codimension estimate.

Choose $`2\ln2<\kappa<1/\alpha`$. If $q\ge b^\alpha$, then $q^\kappa\ge4b$ for all sufficiently small $b$. When $b$ is bounded below in terms of $\alpha$, $q$ is also bounded below and concavity gives the same constant-factor comparison $`B_{q^\kappa}(F)\gg_\alpha B`$. This proves the first part of (1), and the second follows from $`B_u(I)\le48 A(I)`$.

Finally choose $`1-1/r<\alpha<1/(2\ln2)`$ with $\alpha>0$ and put $q=b^\alpha$. For any probability law $\pi$ the nonnegativity of relative entropy with respect to the tilted measure gives

~~~math
 c_\alpha B\le -\ln\int e^{-q\sum_i f_i}d\mu
       \le D(\pi\Vert\mu)+q\mathbb E_\pi\sum_i f_i
       \le D(\pi\Vert\mu)+b^\alpha n^{1-1/r}
                         \left(\mathbb E_\pi\sum_i f_i^r\right)^{1/r}.
~~~

As $`b\le u<1`$, the last term is at most $`B^{1-1/r}(\mathbb E_\pi\sum_i f_i^r)^{1/r}`$. Either the relative entropy is at least $`c_\alpha B/2`$ or the moment is at least $`(c_\alpha/2)^r B`$. Using $S\le2B$ proves (2).
