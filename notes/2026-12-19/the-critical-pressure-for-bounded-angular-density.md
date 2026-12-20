# The critical pressure for bounded angular density

We treat arbitrarily many contracting conjugates at one radial scale. A grid cell can hold a growing number of roots spread over its **whole angular interval**, including an approximately uniform distribution there.

## The precise hypotheses

For a nontorsion algebraic unit $\alpha$ take a conjugation-invariant selection of $r$ contracting roots of total log mass $h=\sum_z -\ln|z|\to0$. Assume, with fixed positive constants, that

* $c h/r\le-\ln|z|\le C h/r$ for every selected root.
* Every arc of length $h/r$ in radians contains at most $C$ selected roots.
* For some integer $m$, assign the roots to $J$ distinct occupied residues modulo $m$. Each root has angular distance at most $C h/J$ from its assigned grid angle $2\pi b/m$, and $\Delta=mh/J\to0$.

The assignment is eventually unique and respects conjugation, since distinct grid angles are separated by $2\pi/m$. There is no bound on $m/J$ or $r/J$.

**Theorem.** Given $\epsilon>0$, for every sufficiently late unit and all sufficiently large $n$ at that unit, there is a random list of at most $\epsilon nh$ exponents in $[0,n)$, allowing repetitions, such that **for every prescribed list of signs**

~~~math
         \boxed{\displaystyle
          \max_x\Pr\left(\sum_i\sigma_i\alpha^{j_i}=x\right)
                             \le \exp(-(1-\epsilon)nh).}             \tag{1}
~~~

As in [the sparse walk implication](the-critical-pressure-in-narrow-angular-clusters.md#statement), for the exponential cosine pressure $P_\alpha$ on the character torus of $\mathbb Z[\alpha]$ and the signed return series $Z_n$,

~~~math
       P_\alpha(h)=o(h),\qquad P_\alpha(t)\le(t-h)_++o(h)
                         \quad(t\ge0),\qquad
       \frac{\ln Z_n(\lambda h/2)}{nh}\le(\lambda-1)_++o(1)            \tag{2}
~~~

for every width, locally uniformly in $\lambda\ge0$. When $h\sim\ln M(\alpha)$ the [biased binary lower bound (6)](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) gives equality up to $o(1)$ for the normalized log signed series in the infinite-width limit. At finite widths the same conclusion holds if $d\ln(6n)=o(nh)$, with $d$ the degree of $\alpha$. Expanding roots can be handled by inversion and reversal.

For a **bounded** number of moving arcs of length $O(h)$ covering the roots, the grid hypothesis is automatic. In particular one arc about zero allows $J=m=1$. For the general finite case pass to subsequences as in [the rotation argument](the-critical-pressure-in-narrow-angular-clusters.md#several-clusters), using the arc centers. One may merge centers within $O(h)$ and move centers by $O(h)$. For any fixed $\eta>0$ take a sample with $\eta/2<mh<\eta$ whose phases at all adjusted centers are within $\eta$ radians of zero. Such samples exist eventually by the stated weak convergence since the identity is in the limiting compact group. Use a diagonal choice with $\eta\to0$. Dividing the angular errors by $m$ gives $O(h)$, as required since $J$ stays bounded. The subsequence argument suffices for (1) and (2).

The [earlier one-scale theorem](../2026-12-18/full-sparse-pressure-at-one-contraction-scale.md) does not assume a grid and asks for sublinear occupancy as the inspected arc grows in units of $h/r$. Here we assume the grid and permit **linear** occupancy. The [earlier narrow grid theorem](../2026-12-18/binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md) allows arbitrary individual log masses under a bound per cell, with angular offsets of the small roots concentrated in a bounded number of shrinking intervals in units of $h/J$. Here we replace that concentration condition by the one radial scale and the smallest-arc count above. In particular we allow an absolutely continuous limit of the rescaled angles within a cell.

## Continuous coordinates

Write $L=r/J\ge1$, $g=h/J$ and

~~~math
          z=e^{2\pi\mathrm i b/m}e^{-g(a_z+\mathrm i w_z)} .
~~~

Thus $c/L\le a_z\le C/L$, $|w_z|\le C$, $\sum_z a_z=J$. In each cell at most $C$ offsets lie in an interval of length $1/L$, so the number of roots is $O(L)$ and $\sum_{z\text{ in the cell}}a_z=O(1)$.

In each cell separately use the [continuous Gram coordinates](the-critical-pressure-in-narrow-angular-clusters.md#one-cluster-and-its-covariance) with diagonal entries $a_z+\mathrm i w_z$. Thus for the diagonal matrix $D$, $`G=\int_0^\infty e^{-tD}\mathbf1\mathbf1^*e^{-tD^*}dt`$, $A_b=G^{-1/2}DG^{1/2}$ and $v_b=G^{-1/2}\mathbf1$. Use the direct sum $A$ of the $A_b$ on conjugation-compatible vectors, a real Euclidean space of dimension $r$. Then

~~~math
       A_b+A_b^*=v_bv_b^*,\qquad
       \|A\|=O(1),\qquad
       \|v_b\|^2=2\sum_{z\text{ in cell } b} a_z=O(1).
~~~

The norm bound follows by triangularization as in the linked proof. An exponent $j$ in residue $s$ modulo $m$ gives the vector

~~~math
       u_s(gj)=e^{-gj A}v(s),\qquad
       v(s)=J^{-1/2}\big(e^{2\pi\mathrm i bs/m}v_b\big)_b .
~~~

We use the same definition of $u_s(t)$ at real time $t\ge0$. Equal readings imply equal vector sums by evaluation at the conjugates. A shift by $N$ positions multiplies the vector by

~~~math
      T=U_N e^{-gNA},\qquad
      U_N=\mathop{\mathrm{diag}}_b(e^{2\pi\mathrm i bN/m}I_b),
            \qquad |\det T|=e^{-Nh} .
~~~

The rotation is orthogonal and commutes with $A$.

## Growth and decay at time scale L

There are uniform constants such that

~~~math
     \boxed{\displaystyle
       \|e^{tA}\|\le C_1e^{C_1t/L},\qquad
       \|e^{-tA}\|\le C_1e^{-c_1t/L}\quad(t\ge0).}                      \tag{3}
~~~

The estimate includes roots that nearly coincide. Work on one complex cell, writing $B=A_b$, $v=v_b$. For $s=\sigma+\mathrm i y$, take either $\sigma=2C/L$ or $\sigma=c/(2L)$, increasing the original $C$ if necessary. The rank-one determinant formula gives

~~~math
      d(s)=1-v^*(sI+B^*)^{-1}v
                =\frac{\det(sI-B)}{\det(sI+B^*)}.
~~~

On either line $|d(s)|^{-1}=O(1)$. Indeed

~~~math
       \ln |d(s)|^{-2}
           =\sum_z\ln\left(1+
               \frac{4\sigma a_z}{(\sigma-a_z)^2+(y-w_z)^2}\right)
           \ll \sum_z \frac1{1+L^2(y-w_z)^2}=O(1)
~~~

by the occupancy bound in this cell. The inverse formula gives

~~~math
           v^*(sI-B)^{-1}=\frac{v^*(sI+B^*)^{-1}}{d(s)} .
~~~

On the larger line Plancherel applied to both sides acting on $x$ yields

~~~math
    \int_0^\infty e^{-2\sigma u}|v^*e^{uB}x|^2 du
                \ll \int_0^\infty |v^*e^{-uB^*}x|^2du=\|x\|^2 .
~~~

The transform exists since $\sigma$ exceeds all the real parts of the eigenvalues. Integrate the derivative of $`\|e^{uB}x\|^2`$ from zero to $t$ to get the growth bound.

On the smaller line the inverse on the left comes from **negative** times. Precisely,
$(sI-B)^{-1}=-\int_0^\infty e^{su}e^{-uB}du$ since every eigenvalue has real part larger than $\sigma$. Thus Plancherel now gives

~~~math
     \int_0^\infty e^{2\sigma u}|v^*e^{-uB}x|^2du\ll\|x\|^2 .
~~~

Integrating the negative derivative of $`\|e^{-uB}x\|^2`$ from $t$ to infinity proves the decay bound. Both derivative identities use $`B+B^*=vv^*`$ and the decaying exponential tends to zero at every fixed unit. The direct sum proves (3).

## A bounded frame with O(r) columns

For $s$ modulo $m$ let $`b_s=J^{-1/2}(e^{2\pi\mathrm i bs/m})_b`$ in $\mathbb C^J$ on the occupied cells. There is a set $\mathcal S$ of $O(J)$ residues with

~~~math
                 c_2 I\preceq\sum_{s\in\mathcal S} b_s b_s^*
                                 \preceq C_2 I .                     \tag{4}
~~~

Here is the selection argument. The full sum equals $(m/J)I$. Whenever the current sum $V$ has least eigenvalue $\lambda$ above a sufficiently large fixed threshold, whiten by $V^{-1/2}$ and apply [Marcus, Spielman and Srivastava, Corollary 1.5](https://arxiv.org/pdf/1306.3969#page=3) with two parts. Each whitened vector has squared norm at most $1/\lambda$, so each part has operator bound $(1/\sqrt2+1/\sqrt\lambda)^2$. Subtracting the other part from the identity also gives a lower bound. Thus either new sum lies between $(1/2-C_3/\sqrt\lambda)V$ and $(1/2+C_3/\sqrt\lambda)V$. Choose the threshold so both factors lie in $[1/4,3/4]$. Iterating until first below threshold keeps the condition number bounded, since the sum of the inverse square roots of the successive least eigenvalues is bounded by a geometric series read backwards. The last least eigenvalue is bounded above and below by positive constants, also if no split was required. Taking traces proves the cardinality bound.

Choose a fixed $D_1$ large enough that $`\|e^{-D_1L A}\|\le1/2`$ by (3). On $0\le t\le D_1L$ use a uniform partition of step length $\tau$ between $\tau_0/2$ and $\tau_0$ for a sufficiently small fixed $\tau_0>0$. Take one column $u_s(t)$ per left endpoint and each $s\in\mathcal S$. Denote the resulting matrix by $B_0$ and its column count by $l=O(JL)=O(r)$. Then

~~~math
                         c_4 I\preceq B_0 B_0^*\preceq C_4 I.          \tag{5}
~~~

Indeed (4) after applying the map sending each cell basis vector to $v_b$ in its own block compares $`\sum_{s\in\mathcal S}v(s)v(s)^*`$ above and below with $`A+A^*`$ up to constants. The comparison restricts to the real space. Integrate after conjugating by $e^{-tA}$ to obtain bounds by constant multiples of $`I-e^{-D_1L A}e^{-D_1L A^*}`$, between $3I/4$ and $I$. The same integral is exactly

~~~math
                   \int_0^\tau e^{-tA} B_0B_0^* e^{-tA^*}\,dt .
~~~

Its difference from $`\tau B_0B_0^*`$ in operator norm is $`O(\tau^2)\|B_0B_0^*\|`$ by the norm bound on $A$. Absorb this error first in the upper bound and then use that bound in the lower one, proving (5).

## From the frame to discrete exponents

Use a block of $N=\lceil Dr/h\rceil$ sites for a sufficiently large fixed $D>D_1+2$. Thus $gN\ge DL$, and for the block map $T$ in the first section

~~~math
                    \|T\|\le1,\qquad \|T^{-1}\|\le C_5 e^{C_5 D}
~~~

by (3), independently of $r$. Index the columns of $B_0$ by $i$, with residue $s_i$ and time $t_i$. Fix any signs and for $x$ uniform on $[0,1]^l$ put

~~~math
               Y(x)=\sum_i\sigma_i
                  \int_{t_i}^{t_i+\gamma x_i}u_{s_i}(t)\,dt
~~~

for a small fixed $\gamma>0$. This has a density bounded by $e^{O(r)}$ and $`\|Y(x)\|=O(\sqrt r)`$ uniformly. To see this, $DY(0)$ is $\gamma B_0$ with signed columns, and

~~~math
             \|DY(x)-DY(0)\|\le\gamma\|B_0\|(e^{\gamma\|A\|}-1).
~~~

Expand each exponential as a series. The degree $j$ term is $(-A)^jB_0$ times a diagonal matrix of norm at most $\gamma^{j+1}/j!$. By (5) the error is at most half the least of the $r$ singular values at zero for small fixed $\gamma$. Integration along segments gives the norm bound and a uniform lower Lipschitz bound on slices parallel to the row space at zero. The change of variables on these slices gives the density bound since the perpendicular projection of the cube has volume at most $2^{l/2}$, as in [the proof of (6)](the-critical-pressure-in-narrow-angular-clusters.md#varying-the-selected-times).

Round each upper endpoint **up** to $g j_i$ with $j_i\equiv s_i\bmod m$ and $0\le j_i<N$. The error is at most $\Delta=gm=o(1)$ and there is room at the end by the choice of $D$. The rounded variable is

~~~math
              Y'=-\sum_i\sigma_i A^{-1}
                    \big(u_{s_i}(g j_i)-u_{s_i}(t_i)\big).
~~~

This implements the exact integrals with the new endpoints. All eigenvalues have positive real part so the inverse exists. Its norm does not enter the error estimate. In fact

~~~math
            \|Y'-Y\|\le \Delta\sqrt l\,\|B_0\|
                                   e^{(\gamma+\Delta)\|A\|}.
~~~

To verify this, vary all the upper endpoints linearly from their original to their rounded times. At every intermediate point the columns $u_{s_i}$ have operator norm at most $`\|B_0\|e^{(\gamma+\Delta)\|A\|}`$ by the same series expansion. Their velocities in the integral are multiplied by the signed changes in time, of joint norm at most $\Delta\sqrt l$.

Consequently $`\|Y'\|\le C_6\sqrt r`$ and $`\|T^{-1}(Y'-Y)\|\le\sqrt r`$ at every sufficiently late unit for this fixed $D$. All constants in these final bounds are independent of $D$. With $Z$ a standard independent Gaussian in the real space we obtain

~~~math
                       \mathcal L(Y'+TZ)\le e^{C_7r}\mathcal L(2Z).
~~~

Indeed for $`V=TT^*`$ and centered Gaussian densities $\varphi_V$,

~~~math
        \varphi_V(y-Y')\le e^{O(r)} e^{-\|y\|^2/8}
                                           \varphi_{4V}(y-Y).
~~~

Use half the exponent with $V\preceq I$ and $`\|Y'\|=O(\sqrt r)`$ and the other half with $`\|V^{-1/2}(Y'-Y)\|\le\sqrt r`$. Averaging the last density costs at most the density bound for $Y$. This proves the comparison with an absolute cost per dimension depending only on the original constants.

Use independent copies in $b=\lfloor n/N\rfloor$ blocks with arbitrary signs. The [Gaussian iteration](the-critical-pressure-in-narrow-angular-clusters.md#smoothing-without-a-cost-for-the-ambient-dimension) gives negative log peak at least

~~~math
                            b(Nh-C_7 r).
~~~

Indeed $2Z$ in law is $Z$ plus an independent Gaussian, so the density peak of $\sum_{i<a}T^iY_i'+T^a Z$ increases by at most $e^{C_7r}$ per step. At the last step an atom before smoothing contributes its mass times $|\det T|^{-b}$ times the starting Gaussian peak. This bounds the original atoms because the same transform $-A^{-1}$ commutes with $T$ and the translations are fixed given the signs. The number of proposed exponents is $bl=O(br)$. Taking $D$ large in terms of $\epsilon$, then the unit sufficiently late and $n$ sufficiently large proves (1). The construction actually suffices whenever $nh/r\to\infty$ in the limiting statement.

The one-scale hypothesis and the bound on the number of roots per smallest arc remain important here. Weak convergence to an absolutely continuous measure alone does not give that finite-scale count.
