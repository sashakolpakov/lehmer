# An exponential error at the exact quadratic exponent

## Two finite collision probabilities

Let $x$ be a multiplier of order at least $N$ at a prime of bit length at least $N$. Let $U$ be the probability that two independent fair binary polynomials of length $N$ agree at $x$. Let $W$ be the probability for length $kN$ and agreement modulo $(T-x)^k$. Include identical pairs and start at degree zero. Alternatively take agreement modulo $P$ and $P^k$ over the integers, for any monic integer polynomial $P$ with unit constant term and a nontorsion root. Write $u=-\ln U$, $`w_k=-\ln W`$, $t=u/N$, $L=\ln(1/t)$.

**Theorem.** For every sufficiently large $k$ in both models,

~~~math
                    \boxed{\displaystyle
                  \frac{w_k}{u}\le k^2+C e^{-ck}.}                    \tag{1}
~~~

The constants are absolute. In the integer model $`w_k>k^2u`$ requires $N/\deg P\gg e^{ck}$. The estimate allows an excess at the square. It does not give the saving below the square needed for uniform exponential growth.

More precisely for all sufficiently small $t$ and $k\ge L$ there is a monic integer unit polynomial $B$ of degree $b\ge1$ vanishing in the ordinary reading, with

~~~math
                    w_k/k^2\le u-0.03 b+C N e^{-c/t}.                 \tag{2}
~~~

We combine the [fixed point for the weights](a-fixed-point-for-the-weights-at-the-square.md) with a bound on how much the log determinant changes between two comparable widths. A volume term proportional to degree times $L$ can be large in this argument. It cancels when we pass to the change of volume.

## The final two lattices

Use the [first interval construction](a-varying-gaussian-weight-for-the-error-at-the-square.md#the-lattice-at-each-width) at a sufficiently small **fixed** positive threshold $\lambda$. It gives an initial monic integer unit polynomial $Q$ of degree $d$ with fitting lattices $`T_m,T_{m+1}`$ minimizing at these two widths. Here $m,d\ll u$, by the first width bound $`(r_0-1)\lambda\le48u`$ and $`m\le(2+4\lambda)r_0`$, using $u\ge\ln2$. The increasing sequence of fitting volumes has log increments at most $\lambda$ after width $m$.

On widths from $m$ through $N$, minimize log determinant plus threshold times codimension among ordinary relations containing all fitting shifts of $Q$. Use the greatest rank minimizers at

~~~math
                        v=-L/2+C_0,\qquad 3
~~~

with a sufficiently large fixed $`C_0>0`$. The lifts have log determinant at most $48u+(L+3)d=o(N)$ by testing the minimizer at $\ln\sqrt2$. Thus [saturation and the last tie argument](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection) apply. At the last common tie $`n<N`$ the minimizers are the fitting shifts of monic unit polynomials $A,B$ with $B\mid A\mid Q$ and both vanish in the ordinary reading. Let $a=\deg A$, $b=\deg B$, $\ell=a-b$. Then $1\le b\le a\le d$ and $N-n\le3a$.

Write $`F_R(r)`$ for the log covolume of the fitting shifts of $R$ at width $r$. The trials just used and testing $B$ at $v$ give

~~~math
 \begin{aligned}
       F_A(n)+va&\le48u,\qquad F_B(n)\le48u+3d,
       \\ F_A(n)-F_B(n)&=(L/2-C_0)\ell-E,\qquad E\ge0 .
 \end{aligned}                                                        \tag{3}
~~~

In the second line $E$ is the slack of that trial.

## The volume change and the two density bounds

For $R=A,B$, let $`d_R`$ be the degree. At $r=\lfloor n/4\rfloor$ disjoint unimodular power bases give

~~~math
             F_R(r)\ge \tfrac12 d_R\ln\lfloor r/d_R\rfloor
                           \ge \tfrac12 d_R L-O(u),
~~~

since $`d_R\ll u=Nt`$. By (3) we have $`F_R(n)-F_R(r)\ll u`$. The log volume increments are nonincreasing. Thus at $\lfloor n/2\rfloor$ and later each is $O(t)$. In particular

~~~math
          F_R(N)-F_R(n)=O(at),\qquad F_R(N)-F_R(r)=O(u).              \tag{4}
~~~

On the perpendicular space to the fitting shifts in width $n$, every coordinate has squared projection norm $O(t)$. Indeed use the shift orthogonalized at an endpoint of a half-width interval as in the [terminal leverage bound](a-deterministic-choice-of-the-sites-with-larger-gaussian-weights.md#application-to-the-terminal-lattice-at-the-square). The constants in these estimates are independent of $`C_0`$ for sufficiently large $L$.

The [mixed determinant estimate (1)](a-saving-for-products-of-two-different-recurrences.md#a-determinant-bound-at-the-same-total-width) remains valid at width $N$ and rate $t$ here, even though $`F_A(N)`$ can exceed a constant times $Nt$. To check this use its [density identities (2)](a-saving-for-products-of-two-different-recurrences.md#comparing-the-two-optimizing-densities). At cap $N$ let $`\nu_R`$ be the optimizer, $`h_R\ge0`$ the potential correction with mean $`\bar h_R`$, and $`\mathcal L_R(N)`$ the optimized value. For any density $w$ of the same mass at cap $r$ the value of the functional there is at most

~~~math
                \mathcal L_R(N)+\int h_R(w-\nu_R)
                        \le\mathcal L_R(N)-(N-r)\bar h_R .
~~~

Indeed expansion about $`\nu_R`$ drops a nonpositive squared distance, and $`\int h_R\nu_R=N\bar h_R`$ by those identities. With $`H_R=\ln M(R)`$ this proves

~~~math
       (N-r)(H_R+\bar h_R)
                  \le F_R(N)-F_R(r)+d_R/2=O(u).
~~~

Thus $`H_R,\bar h_R\ll t`$ for both $R$. These and $`d_R\ll Nt`$ are the only uses of the size hypothesis in the separation and product estimates there. In particular the separation still uses $L-O(1)$, with an absolute constant independent of $`C_0`$.

## The signed comparison

Apply the [fixed point lemma](a-fixed-point-for-the-weights-at-the-square.md) to the terminal fitting lattice $`M_*`$ of $A$. The bounds on $m$, the cost at $v$ and the projection are exactly the hypotheses by (3)–(4) and $n\sim N$. The initial $`T_m`$ minimizes at $\lambda$ even among all ordinary relations. The terminal $`M_*`$ minimizes at $v$ among all intermediates from $`T_n`$ to $`M_*`$. This gives the [binary slice estimate (12)](a-varying-gaussian-weight-for-the-error-at-the-square.md#returning-to-the-binary-integral) at $n$ with error $O(N e^{-c/t})$ in the logarithm.

Use the [two-threshold Gaussian estimate](a-varying-gaussian-weight-for-the-error-at-the-square.md#controlling-the-loss-between-the-two-thresholds) with intermediate threshold $-L/4$. It takes place in the **original unweighted** projected lattice at $n$. The rank of the part above the intermediate threshold and below $3$ is at most $8E/L$. The remaining rank within the difference costs $O(\ell e^{-c/\sqrt t})$ on the dual. Because the ordinary collision cost is nondecreasing in the width, we obtain by (4)

~~~math
     u\ge F_B(N)+(\kappa-0.001)b-C_1 E/L
              -O(at+\ell e^{-c/\sqrt t}+N e^{-c/t}),\qquad
                   \kappa=\tfrac12\ln\pi .                            \tag{5}
~~~

Here $`C_1`$ is independent of $`C_0`$ for sufficiently small $t$.

Take $`D_0>C_1+1`$ and $`\theta=\lceil kD_0/L\rceil/k`$. Then $`D_0\le\theta L\le D_0+1`$ since $k\ge L$. Use $A^{k\theta}B^{k(1-\theta)}$ as an order-$`k`$ relation. The mixed determinant bound just checked, the [lattice upper bound for the collision cost](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) and (3)–(4) give

~~~math
 \begin{aligned}
   w_k/k^2
     &\le F_B(N)+\theta(F_A(N)-F_B(N))
               +\left(\tfrac12+\tfrac{\ln2}{k}\right)(b+\theta\ell)
               -\tfrac12\theta(1-\theta)\ell(L-O(1))
     \\ &\le F_B(N)+\left(\tfrac12+\tfrac{\ln2}{k}\right)b-\theta E
         +\theta\ell(-C_0+\theta L/2+O(1))+O(at).
 \end{aligned}
~~~

Choose $`C_0`$ large enough after $`D_0`$, both for the fixed point lemma and to make the coefficient in parentheses multiplying $\theta\ell$ at most $-1$. The term $-\theta E$ covers the $E$ loss in (5). The margin on $b$ is greater than $0.05$, and the costs in $at$ and $\ell e^{-c/\sqrt t}$ are $o(b+\ell/L)$. This proves (2).

If $t>1/k$, identical pairs suffice for (1) with a strict saving. If $t\le 1/k$ and $k\ge L$, apply (2), using $k^2 t^{-1} e^{-c/t}\ll e^{-c'k}$. If $`k<L`$ use the [earlier signed bound (1)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths), since $1/\sqrt t>e^{k/2}$. In either signed estimate the saved degree is at least $\deg P$ in the polynomial model, which proves the length requirement.

## The original series in the order

Write $`s_{k,r}`$ for the [rates in the original length ratio](an-abel-test-one-collision-below-the-square.md#the-rate-at-a-real-exponent) at exponent $k^2-r$. Its supremum formula and (1) give $`s_{k,0}\ll e^{-ck}`$. In particular $`\sum_{k\ge3}s_{k,0}z^k`$ has radius strictly greater than one.

For a sufficiently large fixed integer $q$ take $`r_k=2^{-\lceil k/q\rceil}`$. As for the [nearby lengths](a-collision-error-exponential-in-the-order-at-nearby-lengths.md#a-series-with-a-gap-in-its-radius), put

~~~math
       G(z)=\sum_{k\ge3}\frac{k}{r_k}s_{k,0} z^k,\qquad
       D(z)=\sum_{k\ge3}\frac{k}{r_k}(s_{k,r_k}-s_{k,0})z^k .
~~~

Then $G$ has radius greater than one and $D$ has bounded nonnegative coefficients. In fact a positive trial in the supremum at $`r_k`$ needs $`t\le k(\ln2)/(k^2-r_k)`$ by identical pairs. Its increase before taking the positive part is $`r_k t`$. Under growth both series terminate. Under failure the [uniform lower bound (14)](a-uniform-collision-error-at-small-total-log-measure.md#consequence-for-the-abel-test) gives $`k^2 s_{k,r_k}/r_k\to\infty`$. Thus

~~~math
                     D(z)/\ln(1/(1-z))\to\infty
                                         \qquad(z\uparrow1).
~~~

The required upper bound on this perturbation remains open.

## An exact radius under failure

In fact for every fixed $`1<\rho<e^c`$, with $c$ as in (1), consider the unweighted series

~~~math
                   H_\rho(z)=\sum_{k\ge3}s_{k,\rho^{-k}} z^k .
~~~

Under growth this is a polynomial. Under failure its radius is **exactly** $\rho$, and on the positive radius

~~~math
          \lim_{z\uparrow\rho}
            \frac{H_\rho'(z)}{\ln(1/(1-z/\rho))}=+\infty.
~~~

Indeed the two estimates just used give

~~~math
       k^2\rho^k s_{k,\rho^{-k}}\longrightarrow\infty,\qquad
       s_{k,\rho^{-k}}\le C e^{-ck}+C\rho^{-k}/k .
~~~

The root test gives the radius. For every fixed $A>0$ the tail of the derivative dominates $A\sum (z/\rho)^k/(kz)$ starting at some fixed index. This proves the boundary assertion. The same conclusions hold for $`r_k=2^{-\lceil k/q\rceil}`$ at $\rho=2^{1/q}$ since the perturbations are within a factor two of each other. In particular a finite radial derivative for any one of these series at its indicated point would suffice. Analyticity at that point for the reference series follows from (1) alone.
