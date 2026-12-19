# The original binary count at the one in sixty-eight cutoff

Let $p$ be an odd prime, $1\le m\le\lceil\log_2 p\rceil$ and $y\in\mathbb F_p^\times$ of order at least $m$. Put

~~~math
       A=\left\{\sum_{i=0}^{m-1} b_i y^i:b_i\in\{0,1\}\right\},
       \qquad S=\ln |A|,\qquad u=(\ln 2)/68 .
~~~

We use no information on the size of any sum of $A$ with a dilate.

## A bound at every prime

**Theorem.** If $|A|^{68}\le 2^m$, there is a nontorsion algebraic unit $\beta$ reducing to $y$, of degree $d\le m/40$, such that

~~~math
         \boxed{\displaystyle S\ge m\ln M(\beta)+0.38d .}             \tag{1}
~~~

Consequently if $H_j$ is the least log Mahler measure of a nontorsion unit of degree at most $j$, with infinity for an empty class, then

~~~math
        \frac S m\ge\min\left\{u,
            \ \min_{1\le j\le m/40}\left(H_j+\frac{0.38j}{m}\right)\right\}.
                                                                         \tag{2}
~~~

In particular this raises the cutoff in the [full small-measure constant](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) from $10^{-14}/144$ to $u$. It also retains an additive degree term. To get a positive constant independent of $m$ from (2), the behavior of $H_j$ at unbounded degrees remains decisive.

The proof uses the [projection and window overlap argument](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#raising-the-threshold-until-the-error-is-smaller-than-the-dimension). To start it from just the original binary count, we can afford a fixed number of extra binary layers. The estimates below track the constants.

## Twenty-two binary layers

Use the modular kernel at $y$ on the first $w$ powers and minimize

~~~math
 C_s(w)=\min_{L\subseteq\Lambda_w}\big(\ln\det L+s(w-\mathop{\rm rank}L)\big).
~~~

Write $D_s(w)$ for the codimension of the greatest-rank minimizer. We claim

~~~math
                   C_9(m)\le22 S+10^{-5}m<0.225m .                    \tag{3}
~~~

Take $Q=2^{22}$ and let $A_Q$ be the same set as $A$ with digits from $0$ through $Q-1$. Each digit splits into 22 bits. Therefore $A_Q$ is the sum of the 22 scalar dilates $2^j\cdot A$ with $0\le j<22$, so $\ln|A_Q|\le22S$.

Here are the constants in the [Gaussian alphabet estimate (6)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets). Put $T=e^9$, $U=8T$, $R=\sqrt{QU}$. Take the minimizing split at threshold $\ln U$, with minimizing lattice $L$ of codimension $k$ and projected kernel $J$. Each sublattice of the scaled dual $U L^\vee$ or of $J/U$ has determinant at least one, by comparison with smaller and larger lattices. Use $\rho_a$ for Gaussian mass with weights $`\exp(-\pi\|v\|^2/a^2)`$.

For independent integer coordinates with these weights at scale $R$, the peak probability of a reading is at most $R^{-m}\rho_R(L)\rho_R(J)$, by the translated Gaussian bound, projection and Poisson summation. By the [stable Gaussian bound (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) and Poisson summation,

~~~math
 \begin{aligned}
 R^{-(m-k)}\rho_R(L)
     &=\frac{\rho_{1/R}(L^\vee)}{\det L}
       \le\frac{(1-e^{-Q/(2\mathrm e U)})^{-(m-k)}}{\det L},
 \\ R^{-k}\rho_R(J)
     &\le(2/U)^k\rho_{U/2}(J)
       \le(2/U)^k(1-e^{-2/\mathrm e})^{-k}
       \le T^{-k}.
 \end{aligned}
~~~

For the second line $R\ge U/2$ and the Gaussian mass divided by the scale to the power $k$ is nonincreasing by duality. The peak is therefore at most $\exp(-C_9(m))(1-e^{-Q/(2\mathrm e U)})^{-m}$.

The interval $[-Q/2,Q/2)$ in every coordinate has joint probability at least $(1-2e^{-\pi Q/(4U)})^m$ by square completion and the translated Gaussian bound. Its readings are a translate of $A_Q$. Dividing by the peak gives

~~~math
      C_9(m)\le\ln|A_Q|+m\left(
        -\ln(1-e^{-Q/(2\mathrm e U)})
        -\ln(1-2e^{-\pi Q/(4U)})\right).
~~~

Since $Q/U>64$ and $\mathrm e<2.72$, the parentheses are below $10^{-5}$. This proves (3).

## Adjusting the projection

The hypothesis implies $m\ge68$ since $|A|\ge2$. Thus $0.53m<\ln p$. Start at threshold $s=9$ and width $m$. We have $D_9(m)\le0.025m$ by (3). By the [minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), increasing the width until the first equality $D_s(w)=D_s(w+1)=f$ takes at most $D_9(m)$ steps, since the codimension decreases at each preceding step. The cost increases by at most $s$ per step. Thus $w\le1.025m$ and $C_s(w)\le0.45m$.

Put $\epsilon_s=200ms e^{-2s}$. While $\epsilon_s>f/100$, double $s$ and increase $w$ until the next equality, starting at the current width. The cost increases by at most $3sf$ using the old $s,f$, since raising the threshold costs at most $sf$ and there are at most $f$ width steps costing at most $2s$ each. The total extra cost is therefore bounded by

~~~math
                  60000m\sum_{s=9,18,36,\ldots}s^2e^{-2s}<0.075m.
~~~

Indeed the first term including its multiplier is below $0.0741m$ and successive ratios are at most $4e^{-18}$. The total extra width is below $0.003m$ by the corresponding sum of $20000ms e^{-2s}$. Throughout the construction the cost is below $0.53m<\ln p$. The codimension is therefore positive, and the process stops with $1\le f\le m/40$ and

~~~math
                  \epsilon_s\le f/100,\qquad
                  \epsilon_s/m\le 1800e^{-18}<0.000028 .              \tag{4}
~~~

At this equality the final minimizing lattice is the full lattice of fitting multiples of a primitive polynomial $F$ of degree $f$, with $F(0)\ne0$ and $F(y)=0\bmod p$. This uses saturation by the cost bound. The shift determinant gives $(w-f)\ln M(F)\le C_s(w)$ by Jensen. Since $w-f\ge0.975m$ and $0.53/0.975<\ln2$, $F$ can be taken monic with unit constant term.

Choose an irreducible factor vanishing at $y$ and let $\beta$ be a root. It is a unit. Every vector of the initial minimizer at width $m$ is divisible by this factor by nesting and padding. If $\beta$ had order $r$, then $r\ge m$ by reduction. The [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give the initial lattice log determinant at least $0.975m(\ln 2)/3>0.225m$, contradicting (3).

## Keeping the gain from overlapping windows

Let $B_m$ be the number of distinct length-$`m`$ binary readings in $\mathbb Z[Y]/(F)$. We have

~~~math
                       \ln B_m\le S+\epsilon_s .                       \tag{5}
~~~

Indeed, in a single modular fiber project differences from one word orthogonally off the final minimizing span after padding to width $w$. Distinct remainders have distinct projections. As in the [projection count](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain), the projected kernel scaled by $e^{-s}$ has every subdeterminant at least one, and the needed scaled vectors have norm at most $2\sqrt m e^{-s}$. The Gaussian at scale $(4\mathrm e s)^{-1/2}$ bounds the log count by $`16\pi\mathrm e\,ms e^{-2s}-2m\ln(1-e^{-2s})\le\epsilon_s`$ even at $s=9$.

The binary support at $\beta$ is at most $B_m$. Thus the [triangular Gaussian estimate](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) gives $I(H)\le u+0.000028$ for $H=\ln M(\beta)$, with $I$ increasing. At $h_0=\tfrac12\ln(49/48)$ we have

~~~math
 I(h_0)\ge0.994 h_0\ge\frac{0.994}{2}
       \left(\frac1{48}-\frac1{2\cdot48^2}\right)
           >0.694/68+0.000028 .
~~~

It follows that $H<h_0<0.011$. Hence the [binary volume bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) applies at all widths at $\beta$. By [joining overlapping windows](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#recovering-more-than-the-projection-error-by-overlap) on $f$ shared positions in the full remainder ring, $\ln B_m\ge(m-f)H+f\ln(3/2)$. Combining with (4) and (5) gives

~~~math
         S\ge mH+f(\ln(3/2)-0.011-0.01)\ge mH+0.38f .
~~~

Since $d\le f$, this proves (1). For (2), either $S>mu$ or apply (1) with $j=d$ in the minimum.
