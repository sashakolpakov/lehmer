# A grid for any bounded doubling piece

Use angles in turns and write $`\|x\|`$ for distance to the nearest integer. A single denominator makes an entire bounded-rank progression small modulo one. For an application to high additive energy the only size condition is that the selected bins occupy a vanishing fraction of the circle.

## The grid for a progression

Let $\mathcal T$ be any collection of angles within distance $t>0$ of the progression

~~~math
       \left\{\sum_{i=1}^k u_i\beta_i\bmod1:
                 u_i\in\mathbb Z,\quad |u_i|\le L_i\right\},
                    \qquad L_i\ge1 .
~~~

The $\beta_i$ are arbitrary reals. A translate can be included as one more generator with $L_i=1$. Write $D=t\prod_i L_i$. Whenever $\eta=2D^{1/(k+1)}<1$, there is an integer $m\ge1$ satisfying

~~~math
      \boxed{\displaystyle
          mt\le\eta,\qquad
          \sup_{\theta\in\mathcal T}\|m\theta\|\le(k+1)\eta .}         \tag{1}
~~~

Indeed the lattice of points
$(mt,L_1(m\beta_1-p_1),\ldots,L_k(m\beta_k-p_k))$
for integral $m,p_i$ has determinant $D$. A cube of side $\eta$ has volume larger than $D$. Two of its points therefore coincide modulo the lattice, by integration over a fundamental domain. Their nonzero difference has all coordinates of magnitude at most $\eta$. Its $m$ must be nonzero since each $L_i\ge1$. Change sign if necessary. Multiplying the approximation of each angle by $m$ costs at most $mt$ plus the sum of the other coordinate bounds.

This conclusion requires no separation, multiplicity or density assumption inside the progression. In particular for bounded $k$ and $D\to0$ both upper bounds go to zero. The [earlier dual lattice argument](../2026-12-18/concentration-at-the-contraction-scale-from-a-dual-lattice.md#a-grid-from-a-progression-with-sublinear-local-counts) imposes a sublinear local count to obtain the stronger angular accuracy $O(t)$ and bounded occupancy per grid cell. Here the angular error can exceed $t$.

**Cyclic consequence.** Suppose $\varnothing\ne A\subseteq\mathbb Z/N\mathbb Z$ with $\delta=|A|/N\to0$. If $|A+A|\le K|A|$ for fixed $K$, set $S=A$. Alternatively suppose for fixed $0<c\le1$,

~~~math
 E(A)=\#\{(a,b,c',d)\in A^4:a+b=c'+d\bmod N\}
                      \ge c|A|^3 .
~~~

Then one can take $S\subseteq A$ with $`|S|\ge\sqrt c\,|A|/2`$. In both cases there are constants $C,\kappa>0$ depending only on the respective fixed parameter and an integer $m\ge1$ such that

~~~math
    \boxed{\displaystyle
        \frac mN+\max_{a\in S}\|ma/N\|\le C\delta^\kappa .}           \tag{2}
~~~

In particular all angles in the bins $[a/N,(a+1)/N)$ for $a\in S$ satisfy the same bound on $`\|m\theta\|`$. The statement allows composite $N$.

In the energy case apply [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) in the cyclic group with parameter $1/c$ and error $1/3$. It gives the asserted size and $|S-S|\ll_c|S|$. The [small difference to small sum argument](../2026-12-18/from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#passing-from-additive-counts-to-a-progression) applies in the same group and gives $|S+S|\ll_c |S|$.

Now take representatives in $[0,N)$. As an integer set its doubling constant increases at most twofold, since each modular sum lifts to at most two integer sums. Apply [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) in the integers. The finite subgroup there is trivial, so the representatives lie in a translated progression of bounded rank and volume $O(|S|)$. Divide the generators and offset by $N$, allow negative coefficients, and include the offset as above. Equation (1) with $t=1/N$ and $\prod_i L_i=O(|S|)$ gives (2).

## Controlling the mass in a cell

Give the angles nonnegative masses, with at most $B t$ total mass on every arc of length $t$. Their masses can be counted with arbitrary multiplicities. Under (1), assign each angle to the nearest multiple of $1/m$. If $b_{\max}$ is the largest total mass assigned to one multiple, then

~~~math
         m b_{\max}\le B\big(2(k+1)\eta+mt\big).
~~~

Indeed each cell's assigned angles lie in an arc of length at most $2(k+1)\eta/m$, which takes at most $1+2(k+1)\eta/(mt)$ arcs of length $t$ to cover. At fixed $B,k$ this proves $m b_{\max}\to0$ together with the angular conclusion. In the cyclic case it suffices, for example, to assign $O(1/N)$ mass per bin before selecting $S$.

One can use any larger value of $t$ covering the approximation errors if that gives a better local mass bound. Some control of the mass is necessary for the cell conclusion. A single angle carrying mass one satisfies arbitrarily fine progression approximations, while $m b_{\max}\ge1$ for every denominator.
