# A cube of dilates inside the ordinary binary support

Let $x$ be a nontorsion algebraic unit, or a nonzero residue of order at least $n$ at an odd prime $p$ with $n\le\lceil\log_2 p\rceil$. Write $A(I)$ for the subset sums of the powers with indices in $I$, and use integer sites throughout. Set

~~~math
 \begin{gathered}
 A=A([0,n)),\qquad S=\ln |A|,\qquad R=n/S,\qquad
 L=\ln R,\qquad J=\ln(3n),
 \\ Q=2S-\ln|A+x^n A|.
 \end{gathered}
~~~

Assume $R$ sufficiently large. All constants below are absolute. For sets, $b\cdot T$ denotes scalar multiplication, whereas repeated sums of independently chosen elements use plus signs.

## Progressions with many directions

**Theorem 1.** Let $k\ge2$ be a power of two. In either of the following ranges there are a set $T\subseteq A$ with $\ln|T|\ge S/2$ and a translate

~~~math
          \boxed{\displaystyle z+T+\sum_{i=0}^{k-2}2^i\cdot T
                                \ \subseteq\ A .}                    \tag{1}
~~~

There are $k$ summands, with coefficients $1,1,2,\ldots,2^{k-2}$. For a sufficiently small absolute $c$, the two ranges are

~~~math
    k \le c\min\{R,S/Q\},                                             \tag{2}
~~~

~~~math
    k \le c\min\{(R/L)^{1/4},\ R(\ln J)^2/(L J^2)\}.                 \tag{3}
~~~

The second range needs **no hypothesis on the loss** $Q$. More precisely the log cost $S-\ln|T|$ is $O(kQ)$ in (2) and $O(kS(kL/R)^{1/3})$ in (3). For every $k\le R^{1/1000}$ the construction also gives (1) with $\ln|T|\ge S-O(k Q\ln(kL)/L)$, whether or not this last bound reaches $S/2$.

For every $t\in T$ the point $z+2^{k-1}t$ starts a progression of length $1+2^{k-1}$ in **every** nonzero direction in $T-t$. Indeed the subset sums of the coefficients in (1) contain all integers from zero through $2^{k-1}$. Use either $t$ or $t'$ in each summand for direction $t'-t$. The points are distinct, also at a prime since $k\le cR<n-1$ for large $R$. There are at least $|T|-1$ such directions for each of $|T|$ distinct starts.

For example at $R\ge J^{8/3}$ the first term in (3) suffices, giving lengths at least $\exp(c'(R/L)^{1/4})$ even if the two-block loss is comparable to $S$. Here and below the constants may be decreased to round down to a power of two. Compare the [single-direction bound at a prime](../2026-12-11/arithmetic-progressions-in-the-ordinary-subset-sums-of-a-prime-power-list.md) of order $R$.

## An additive construction with no sumset loss

Suppose $I_0,\ldots,I_{k-1}$ are disjoint masks, $A_i=A(I_i)$, and write

~~~math
                     \Delta=\sum_i(S-\ln |A_i|).
~~~

On $\prod_i A_i$ consider the map with coordinates

~~~math
                         a_i-\sum_{j\lt i}a_j,\qquad 1\le i\lt k .
~~~

Each coordinate belongs to a fixed translate of $A$. Indeed complement the bits on the negative masks and use disjointness. Therefore some fiber contains at least $\exp(S-\Delta)$ tuples. On this fiber $a_0=t$ determines the tuple and induction gives $a_i=z_i+2^{i-1}t$ for $i\ge1$. Take $T$ to be the set of first coordinates in the fiber. All choices from the coordinate projections can be added independently, proving (1) with $\ln|T|\ge S-\Delta$. The proof charges the mask deficits only.

More generally one can use any $k-1$ equations with coefficients $0,1,-1$ determining the other coordinates from the first. For instance with $k=2r$ write the tuple as $a,b$ of length $r$ each. Use a sign matrix $H$ with $H^\top H=rI$, obtained by iterating the two-by-two Hadamard matrix. Keep fixed the values of

~~~math
                b-Ha,\qquad a_{i+1}-(H^\top b)_i
                                  \quad(0\le i\lt r-1),
~~~

where the first expression is a full vector. On this fiber $a_i$ is $r^i t$ plus a fixed translation. Thus a possibly different set of the same guaranteed size has

~~~math
                z'+ T+r\cdot T+\cdots+r^{r-1}\cdot T\subseteq A .
~~~

In particular the signed readings on disjoint masks realize all those dilations of the **same** differences in $T-T$.

## Using the two-block loss

For native units the [disjoint mask theorem (1)](disjoint-binary-masks-retaining-the-entire-common-measure.md) gives $\ln |A_i|\ge nH$ in (2), where $H$ is the log measure of the full common polynomial at threshold $\ln\sqrt2$. Here the positive logarithm in that theorem absorbs its constant by choosing $c$ small. The [two-block estimate (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives $S-nH\ll Q$. For $k\le R^{1/1000}$ use instead the [sharper disjoint estimate (1)](common-signed-returns-after-splitting-every-group-of-sites.md), proved there first for arbitrary native units and widths. Both arguments allow any prescribed grouping into groups of $k$, with one site per color per full group and at most one in a final shorter group.

Here are details of the transfer to **every** eligible prime. For a mask $I$ let $\Lambda(I)$ be its integer relations and use

~~~math
           B_v(I)=\min_{M\subseteq\Lambda(I)}
                  ((|I|-\mathop{\mathrm{rank}}M)v+\ln\det M),
~~~

where covolumes are in the spans, and use the greatest-rank minimizer. A width denotes an initial interval. At $u=\ln\sqrt2$ write $D$ for the codimension at width $n$. We have $1\le D\le 48S/u$ by [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), since full rank would cost at least $\ln p$. Put $U=(\ln p)/(5D)\gg R$. The [lifting proof and fiber estimate (9)](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) give a nontorsion unit reducing to $x$, with the same minimizer at $u$ and with log support on **every mask** exceeding the modular one by at most

~~~math
                         E=C n(1+U)e^{-2U}.
~~~

Indeed that step only uses $B_u(n)\le48S=o(n)$, $B_u(n)+2DU<\ln p$ and the order condition. It precedes the comparisons to a minimum in the cited argument. Use primes on symbols to denote native counts. Then $S\le S'\le S+E$, and $Q'\le Q+2E$ by reduction at width $2n$. By the [native codimension estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $D L\ll Q'$ because $S'/S=1+o(1)$. Since $n\ll DU$, we have $E=o(D)$, hence $Q'\ll Q$ and $E=o(Q/L)$. This proves the stated mask losses by reducing the native masks. At the upper endpoint $k\le R^{1/1000}$, if $k$ exceeds $(n/S')^{1/1000}$, the first mask estimate already suffices since $\ln(kL)/L$ is then bounded below.

## Masks from separate starting intervals

We now prove the following bound in (3), with no assumption on $Q$. There are disjoint masks each satisfying

~~~math
          \boxed{\displaystyle \ln|A_i|\ge S-O(S/V^{1/3}),
                   \qquad V=R/(kL).}                                 \tag{4}
~~~

This implies (1) since $k/V^{1/3}=(k^4L/R)^{1/3}$. The masks here need no externally specified groups.

Use a power of two $q\ge4$ with $C_0 L\le q<2C_0 L$ where $C_0$ is a sufficiently large absolute constant. Take

~~~math
 m_0=\left\lfloor n/(2kq)\right\rfloor,\qquad
           \lambda=2000 S/m_0,\qquad B(w)=B_\lambda(w).
~~~

Write $M_w$ for the minimizing lattice and $d_w$ for its codimension. In particular $m_0\asymp S V$, $\lambda\asymp1/V$ and $\ln V\asymp L$. All implicit constants may depend on the fixed $C_0$. There is $m\in[m_0,2m_0]$ at which $M_m$ consists of all fitting multiples of a monic polynomial $P$ of degree $d=d_m$ with unit constant term. To recall the [consecutive-shifts argument](the-whole-codimension-of-a-small-binary-word.md#taking-a-plateau-inside-the-word), $B(w)\le 48S$ through $n$, so the minimizing lattice is nonzero from $\lfloor m_0/2\rfloor$ onward. All these lattices are saturated, since a saturation index in the prime case is at most $\exp(48S)<p$. The codimension decreases weakly from that point by nesting both translates. It is at most $48S/\lambda<m_0$ at $m_0$, giving two consecutive equal codimensions. The cited argument gives $P$ at the first of these two widths.

Apply the [whole codimension estimates (2)–(3)](the-whole-codimension-of-a-small-binary-word.md#bound-at-every-threshold) at $m$ and $n$. Indeed $S_m=\ln|A([0,m))|\le S$, $m/S_m\gg V$, and by (3) we have $V\ge c^{-1}J^2/(\ln J)^2$. The function $y^2/(\ln y)^2$ is eventually increasing. Taking $c$ small enough and using $\lambda\ge1000S_m/m$ gives

~~~math
          d\ll S/(V^{1/3} L),\qquad
                 S\le B(n)+O(S/R^{1/3}).                              \tag{5}
~~~

### A partition inside each interval

Use successive blocks of $m$ sites with a possible last shorter block. There are at least $kq$ complete blocks. Give each mask $q$ distinct complete blocks of its own, with no block given twice. We will start the Fourier estimate for this mask separately at each of these blocks. A sparse set of sites in **every** block is reserved for each mask, so it can continue through all the other blocks.

Let $r$ be a power of two with $r\asymp kV^{1/3}$ and take $t=q$. Then

~~~math
                  rt\lambda\ll kL/V^{2/3}=o(1)
~~~

by $k\le(R/L)^{1/4}$. Use orthonormal row coordinates for projection off the span of all fitting multiples of $P$ at width $n$, and denote the resulting matrix by $`P_*`$ and its columns by $v_j$. For an interval $E$ write $G(E)=\sum_{j\in E}v_jv_j^\top$. On every complete block each squared leverage $v_j^\top G(E)^{-1}v_j$ is at most $2\lambda$. Indeed the restriction is an invertible linear transform of the width-$`m`$ projection, by the kernel and dimension. At width $m$ every site is active by padding from $\lfloor m_0/2\rfloor$, so the [coordinate quotient bound](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost) applies.

Partition each block into $rt$ parts, independently between blocks, with these simultaneous properties for each part $D$.

* On a complete block $E$, $`rt\,G(E\cap D)`$ is between fixed positive constant multiples of $G(E)$.
* On any prefix $F$ of a block with preceding full block $E$, the matrix $`G(E)+rt\,G(F\cap D)`$ is between fixed positive constant multiples of $G(E)+G(F)$. Require the same for a suffix with a following full block.

Here $G$ on a subset means the same column sum. These are the [simultaneous static and prefix comparisons (5)](disjoint-binary-masks-retaining-the-entire-common-measure.md#a-partition-with-one-of-every-color-per-group). Use the neighboring full covariance as the artificial starting block, splitting its mass exactly equally between children. For clarity, on a partial cut the inclusive leverage is at most $2\lambda$ as the interval contains a length-$`m`$ subinterval through the new site. Thus at the stage of $a$ parts it is $O(a\lambda)$ as long as comparisons hold. Concatenate the static rows and the two least-squares fit rows on separate input spaces, omitting unavailable systems. The signing in the cited proof controls each system on its own space with relative error $O((a\lambda)^{1/4})$ through all cuts. Summing over dyadic $a<rt$ costs $O((rt\lambda)^{1/4})=o(1)$. This applies also to the last short block, using just its preceding neighbor.

Group the $rt$ parts into $r$ bundles of $t$ parts. Select $k$ different bundles in each block, one for each mask, and assign the unused sites to the block's owner when there is one. On an owned block $E$ the retained sites $I$ of its owner can be chosen to satisfy

~~~math
                        B_\lambda(I)\ge(1-k/r)B(m).                   \tag{6}
~~~

Indeed a uniform selection leaves every site outside the selected bundles with probability $1-k/r$. The cost is monotone submodular with value zero on the empty set by the [mask calculation](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits). Sum its marginal gains in a fixed order, using that the gain at a retained site is at least the gain there for the full order. This proves (6) in expectation and hence for some choice on that block. Relabeling the parts within blocks leaves all matrix estimates intact.

### Hölder's inequality over the starting blocks

Fix a mask. For each of its $q$ starting blocks use $I$ from (6) and let $D$ now be the union of the mask's selected bundles **outside** this block. Use the character group of the group generated by the full list, with normalized Haar measure. Write $\Phi_E$ for the absolute characteristic function of the fair-bit reading on sites $E$. By Hölder,

~~~math
   \int\Phi_{\rm mask}
           \ \le\ \prod_{\rm starts}
                \left(\int\Phi_I^{q/2}\Phi_D^{1/2}\right)^{1/q}.      \tag{7}
~~~

Indeed a site gets at most $1/2$ from its own start and at most $1/2$ from all other factors after taking roots. This is the [averaging over starts](averaging-the-start-of-a-gaussian-block-in-the-binary-word.md) with disjoint private intervals.

Since $q/2$ is even, $\Phi_I^{q/2}$ is the characteristic function of $q/4$ independent differences of fair words on $I$. Call the resulting initial reading $Y$. The [Gaussian high-moment estimate (10)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#keeping-the-codimension-term-in-the-gaussian-estimate) gives

~~~math
            -\ln\max_y\Pr(Y=y)\ge (1-Ce^{-cq})B_\lambda(I)
                                \ge B(m)-O(S/V^{1/3}),                \tag{8}
~~~

since $u\ge\lambda$ and $B(m)\le48S$. At a single angle $a$ in radians, $|\cos(a/2)|^{1/2}\le 1-\tfrac14\sin^2(a/2)$. The right side is the nonnegative characteristic function of a variable with mass $1/16$ at each of $1,-1$ and the remaining mass at zero. Thus each integral on the right of (7) is at most the return probability of $Y$ plus independent such variables on $D$, weighted by the corresponding powers. Call this later reading $Z$.

### Extending a sparse reading in both directions

We spell out the changes to the [constrained Fourier calculation (5)](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#fourier-inversion-with-the-congruences-imposed-in-order). Let $E_0$ be the starting block, $G_0=G(E_0)$ and

~~~math
        \mathcal J=P_*\Lambda([0,n)),\qquad
              \Gamma=P_* M_n .
~~~

Write $\widetilde Z$ for the projected coefficient vector of $Z$ and $N_G$ for an independent Gaussian vector of covariance $G$. With quotient volume we claim

~~~math
 \ln\|\mathop{\mathrm{density}}(\widetilde Z+N_{G_0}
                    \bmod\mathcal J)\|_\infty
        \le -\ln\det\Gamma+O(d\ln(2r)+n e^{-ct}) .                    \tag{9}
~~~

Starting at $E_0$, extend to the right through all remaining complete blocks, then to the left down to zero, then right through the final short block if present. All accumulated sets are intervals. Identify each width-$`w`$ lattice with the corresponding interval by translation, valid since $x$ is invertible. For each interval $E$ the lattice $`\Gamma_E=P_*M_w`$ in these positions is primitive in the next one and starts at zero. This follows as in the [shrinking spaces proof](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#the-shrinking-spaces-for-the-frequencies) because the kernel consists of the fitting shifts and each minimizing lattice is saturated. Both directions work since $P$ has unit coefficients at both ends. In particular each new endpoint can be eliminated by a shift of $P$. Write $W_E$ for the orthogonal complement of $\Gamma_E$.

Split $D$ into $t$ classes by taking one part per selected bundle. For each such class $D'$ and every cut $E$, we have

~~~math
             G_0+t G(D'\cap E)\succeq c_1 G(E)/r.
~~~

Indeed sum the full-block lower comparisons, keeping the initial covariance. At the one possible partial block include its full neighbor by spending a fixed fraction of the previous lower bound. The order of expansion ensures this neighbor has already been processed.

Apply Hölder to the absolute inversion integral over the $t$ classes, keeping the full initial Gaussian for each class. The characteristic function at a later site is bounded above by $`\exp(-\kappa\,\mathop{\mathrm{dist}}(a,2\pi\mathbb Z)^2/2)`$ for an absolute $\kappa>0$. Replace it after taking the $`t`$th power by the sum over all integer targets of the corresponding Gaussians. In a class the quadratic matrix on the current free space dominates $c_2 G(E)/r$ by the cut estimate.

As in the cited calculation impose each new lattice constraint before inserting its bit term. For precision, if $j$ is the new site, $`E'=E\cup\{j\}`$, the new targets on a basis extension lie after whitening in a translate of $2\pi$ times the dual of

~~~math
   (G(E)|_{W_E})^{-1/2}\mathop{\mathrm{proj}}_{W_E}\Gamma_{E'} .
~~~

The whitened lattice is isometric to the orthogonal quotient by $M_w$ of the vectors in $M_{w+1}$ with zero new coordinate. The whitened projection of the old columns has orthonormal rows and kernel the span of $M_w$, which proves the isometry. Its dual has every rank-$`h`$ sublattice of determinant at least $e^{-2\lambda h}$, by the [quotient calculation preceding (3)](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#the-shrinking-spaces-for-the-frequencies). Indeed quotienting $M_{w+1}$ by a primitive subgroup of that zero-coordinate kernel contributes at most one extra rank and its extra length is at least one. Thus the cost of summing over these targets, with quadratic coefficient at least $c_2/r$, is $\exp(O(h_0\ln(2r)))$ where $h_0$ is the increase of lattice rank. This follows by Poisson centering and the [stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at width $O(\sqrt r)$ after constant scaling.

When $j\in D'$ the next quadratic term has coefficient $\kappa t$. On $W_{E'}$ the squared leverage of $v_j$ relative to $G(E)$ is at most $e^{2\lambda}-1$, by the endpoint residual of length at most $e^\lambda$ and last coordinate one. Thus completing the square gives coefficient at least $\kappa t/(1+Crt\lambda)$ on the distance of its integer target from the previous optimum. Summing over that target costs at most $1+C e^{-ct}$. Omitted bits require only the lattice constraints.

At the final cut the quadratic form dominates $c_2/r$ times the identity on the free directions. The integral over translated dual frequencies there costs $\exp(O(d_n\ln(2r)))$ by continuous Gaussian integration and Poisson centering as in the cited calculation. Here the projection of $\mathcal J$ off $\Gamma$ has all sublattice determinants at least one by optimality of $M_n$. The frequency measure carries the remaining factor $1/\det\Gamma$ by primitive basis extension. Summing the target costs in reverse order uses $\sum h_0+d_n=d$ and proves (9).

### Finishing the mask bound

Let $\widetilde Y$ denote the projected coefficient vector of $Y$. For any value $y$ of $Y$ let $\rho_y$ be the least $G_0^{-1/2}$-norm of a representative of the corresponding coset modulo $\mathcal J$. Since the initial columns whitened by $G_0$ have orthonormal rows, Hoeffding's inequality and a half-net of size $5^d$ give

~~~math
            \Pr(Y=y)\le\Pr(\|G_0^{-1/2}\widetilde Y\|\ge\rho_y)
                         \le \exp(Cd-c\rho_y^2/q).
~~~

Interpolate this with (8), putting weight $d/(d+S)$ on this last estimate. Since $B(m)\le48S$, the result is

~~~math
         \Pr(Y=y)\le \exp(-B(m)+O(S/V^{1/3}+d))
                             \exp(-\rho_y^2/(2a)),
            \qquad a=C q(1+S/d)\ge1 .
~~~

Given the later variables there is only one required initial reading for a return. Bound the Gaussian at the nearest representative by the sum over the coset and average as in the [initial atom argument following (20)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#inserting-the-initial-bits-into-the-fourier-estimate). The resulting factor is at most

~~~math
          (2\pi a)^{d/2}\sqrt{\det G_0}\,
             \|\mathop{\mathrm{density}}(\widetilde Z+N_{G_0}
                                \bmod\mathcal J)\|_\infty
~~~

by further Gaussian convolution. Write $T_n$ for the lattice of fitting shifts of $P$. In the power basis the first $m$ columns at the chosen start are shifted by a unimodular power of the variable, and consequently

~~~math
       \sqrt{\det G_0}=\frac{\det M_m}{\det T_n},
                   \qquad \det\Gamma=\frac{\det M_n}{\det T_n}.
~~~

The first identity follows by comparing the volume of the first $d$ projected columns of a block with that at width $n$, using the shifts and the first $d$ coordinate vectors as a unimodular basis. The second is orthogonal projection along the primitive shift sublattice. Inserting (9) gives

~~~math
  -\ln\Pr(Y+Z=0)
       \ge B(n)-O\left(S/V^{1/3}+d\ln(2ra)+n e^{-ct}\right).
~~~

Here $d_n\le d$ permits dropping the favorable threshold difference. The logarithmic term is $O(S/V^{1/3})$ by (5), $\ln(rq)=O(L)$ and monotonicity of $y\ln(1+S/y)$. Choose $C_0$ sufficiently large to absorb the exponential term too. This proves (4) by (5), (7) and Fourier inversion. It gives progressions inside the ordinary set itself. No upper bound excluding these configurations in a sequence of vanishing rates has been proved.
