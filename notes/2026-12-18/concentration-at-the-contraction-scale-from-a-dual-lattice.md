# Concentration at the contraction scale from a dual lattice

Write $H=\ln M(\alpha)\to0$ for nontorsion units and use the [sparse pressure](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md) $P_\alpha$. For each contracting conjugate write

~~~math
        z_i=\exp(-H w_i-2\pi\mathrm i\vartheta_i),
                \qquad w_i>0,\qquad \sum_i w_i=1 .
~~~

Angles and lengths are in turns. Mass denotes the sum of the $w_i$. We strengthen the [alternatives for a pressure loss](one-structured-scale-or-concentration-in-short-arcs.md#the-alternatives) in two ways. The short arcs can have length proportional to the **actual log mass** of their group, with a single proportionality constant while the number of roots needed in every group tends to infinity. The structured list has bounded errors in units of its mean contraction rate.

## Statement

Suppose $P_\alpha(H)\ge\epsilon H$ with fixed $0<\epsilon<1$. For each fixed $0<\delta<\epsilon$, pass to a subsequence. At least one of the following holds.

**One grid.** There is a conjugation-invariant list of $r$ roots of mass bounded below by a positive constant, with $w_i\asymp1/r$ on this list. Put $h=H\sum_{\rm list} w_i$. There is an integer $m>0$ with

~~~math
   \sqrt h/2\le\Delta=mh/r\to0,\qquad
        \max_{\rm list}\|m\vartheta_i\|_{\mathbb R/\mathbb Z}=O(\Delta). \tag{1}
~~~

The nearest residues modulo $m$ occur with bounded multiplicities.

**Concentration.** There are disjoint arcs $J$ with assigned nonempty groups of roots inside them and a **fixed** $C<\infty$ such that, writing $b_J$ for their respective masses,

~~~math
     \boxed{\displaystyle
        \sum_J b_J\ge\delta,\qquad |J|\le C H b_J,\qquad
        \max_J\max_{i\ {\rm assigned\ to}\ J} \frac{w_i}{b_J}
                                      \longrightarrow0.}              \tag{2}
~~~

In particular the total arc length in (2) is $O(H)$. If no quotient of distinct conjugates is a root of unity, both alternatives may be restricted to $w_i>B/d$ at degree $d$ for any specified $B\ge1$ with $HB^3/\ln(2B)\to0$.

The first assertion gives $P_\alpha(h)=o(h)$ by the [grid theorem](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md). Suppose $x$ is nonzero at an odd prime, $r\ln(1/H)=o(NH)$ and the words in $`\{0,\pm1\}^N`$ returning at $x$ have at most $\exp(o(NH))$ readings at $\alpha$. Then a uniform random mask of $\lfloor Nh/\ln2\rfloor$ of the first $N$ powers of $x$ has $\exp(Nh+o(Nh))$ distinct ordinary subset sums with probability tending to one, by the [optimal mask theorem](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md). A lower bound $2\epsilon NH$ on the log signed partition at activity $H/2$ on all $N$ sites forces the pressure hypothesis under this same reading assumption, by the [finite transfer](one-structured-scale-or-concentration-in-short-arcs.md#the-alternatives).

## A grid from a progression with sublinear local counts

For this step put $t=h/r$, where $h\to0$ and the positive integer $r$ can vary arbitrarily. Suppose the $r$ angles lie within $B_0 t$ of the progression

~~~math
   \left\{\boldsymbol n\cdot\boldsymbol\beta\bmod 1:
                n_j\in\mathbb Z,\quad |n_j|\le L_j,\quad 1\le j\le k\right\},
           \qquad L_j\ge1,\qquad \prod_j L_j\le A_0 r
~~~

for fixed $A_0,B_0,k$. Include any translate as a generator with length one. Let $N_R$ count the maximum number of angles, with multiplicity, on an arc of length $Rt$. Our assumption is

~~~math
                  \lim_{R\to\infty}\frac{\limsup N_R}{R}=0,           \tag{3}
~~~

where the inner limit superior is along the sequence at fixed $R$. In particular each fixed $R$ gives a bounded count. This allows spacing only a growing multiple of $t$, however slow the growth, and even bounded groups of coincidences. We prove (1) and bounded residue multiplicity on a subsequence.

Use the lattice of dimension $k+1$

~~~math
    \Lambda=\left\{\left(qt,\ (L_j(q\beta_j-p_j))_j\right):
                              q\in\mathbb Z,\ p\in\mathbb Z^k\right\}.
~~~

Its determinant is $t\prod_j L_j\le A_0 h\to0$. The dual consists exactly of vectors

~~~math
            \left(\frac{p-\boldsymbol n\cdot\boldsymbol\beta}t,
                        (n_j/L_j)_j\right),
                  \qquad p\in\mathbb Z,\quad\boldsymbol n\in\mathbb Z^k .
~~~

For each fixed $D$ the number of dual vectors with first coordinate of magnitude at most $R$ and other coordinates of magnitude at most $D$ satisfies

~~~math
           \#\{\text{these vectors}\}\ll_{D,k,A_0} N_{2(R+B_0)}        \tag{4}
~~~

for fixed $R$ and all sufficiently late terms. Indeed $2Rt<1$, so $\boldsymbol n$ determines $p$. Choose one coefficient vector $\boldsymbol a_i$ representing each angle to the required accuracy. There are only $O_{D,k,A_0}(r)$ possible vectors $\boldsymbol a_i+\boldsymbol n$ by the side lengths. For a fixed sum vector, the angles of all contributing $i$ lie within $(R+B_0)t$ of its value in the circle. Each $i$ determines $\boldsymbol n$ for that sum vector. Count pairs and divide by $r$.

Take a lattice basis $b_1,\ldots,b_{k+1}$ by successively choosing a shortest nonzero vector in the lattice projected orthogonally away from the previous span, and lifting it. Each shortest vector is primitive, hence extends to a basis by the integer Euclidean algorithm. Inductively the chosen lifts are part of a basis and the projected image is a lattice. Subtract integer combinations of previous vectors in reverse order to reduce all Gram–Schmidt coefficients to $[-1/2,1/2]$. If $\lambda_i$ are the lengths of the orthogonal parts, then

~~~math
             \lambda_i^2\le\lambda_{i+1}^2+\lambda_i^2/4
~~~

by comparing the projection of $b_{i+1}$ away from the first $i-1$ vectors with the shortest length there.

Pass to a subsequence on which all lengths have limits in $[0,\infty]$. Those tending to zero form a nonempty initial segment of length $l$ by the last inequality and the determinant. Thus $b_i\to0$ in norm for $i\le l$. Put $`U=\mathop{\mathrm{span}}_{\mathbb R}(b_1,\ldots,b_l)`$. The complementary space $U^\perp$ is spanned by bounded dual lattice vectors. Indeed in the orthonormal Gram–Schmidt frame the basis matrix is $`\mathop{\mathrm{diag}}(\lambda_i)T`$ with $T$ upper unitriangular with bounded entries. Its dual basis matrix is $`\mathop{\mathrm{diag}}(1/\lambda_i)T^{-\mathsf T}`$. The inverse of $T$ is bounded in fixed dimension, and the columns after $l$ of the dual matrix vanish in the first $l$ rows.

Let $e$ be the first coordinate vector and $c$ the length of its projection onto $U$. We claim $\liminf c>0$. Otherwise pass to $c\to0$. Every point of $U^\perp$ can be rounded to a dual vector within a fixed error $D_0$ by rounding the coefficients in the bounded basis. For any fixed large $R$, do this to the projections onto $U^\perp$ of points $se$ with $0\le s\le R/2$ spaced by $4(D_0+1)$. Eventually $Rc\le1$. The dual points are then within $D_0+1$ of the original points, hence distinct. Their number is $\gg R$, contradicting (4) and (3) on letting $R\to\infty$ at fixed $D=D_0+1$.

Put $E=\sum_{i\le l}|b_i|\to0$ and $\omega=\sqrt{h+E}$. Scale the projection of $e$ onto $U$ to have first coordinate $\omega$. Its norm is $\omega/c$. Round in the basis of $U$ to get a lattice vector within $E=o(\omega)$. Its first coordinate $\Delta=mt\sim\omega$ satisfies $\Delta\ge\sqrt h/2$ eventually. All its coordinates are $O(\omega)$, giving

~~~math
   \|m\vartheta_i\|_{\mathbb R/\mathbb Z}
       \le B_0\Delta+\sum_j L_j\|m\beta_j\|_{\mathbb R/\mathbb Z}
       =O(\Delta).
~~~

All angles at the same residue lie in one arc of length $O(t)$, so the multiplicity bound follows from (3).

## Selecting the mass to remove

Start with the full list $S$, or in the refinement just the roots with $w_i>B/d$. Fold the circle to $[0,1/2]$ by $`\varphi_i=\|\vartheta_i\|_{\mathbb R/\mathbb Z}`$. Use nested dyadic partitions of this interval, half open with the last cell including the right endpoint. For a cell $I$ put $u_I=\sum_{i\in S:\varphi_i\in I} w_i$.

For positive integers $a,K$ mark the indices in the following set

~~~math
  \mathcal B_{a,K}=\{i\in S:\ \exists I\ni\varphi_i,\quad
                   |I|\le aH u_I,\qquad w_i\le u_I/K\}.
~~~

These sets are conjugation invariant, increasing in $a$ and decreasing in $K$. For fixed $a$ it suffices to test maximal cells satisfying the length bound. They are disjoint and replacing a qualifying cell by a larger one satisfying that bound only increases its mass.

Pass to a diagonal subsequence so that all marked masses converge, say to $p_{a,K}$. Define

~~~math
              p_a=\lim_{K\to\infty} p_{a,K},\qquad
              p_*=\lim_{a\to\infty}p_a .
~~~

If $`p_*\ge\epsilon`$, choose a fixed $a$ and $\tau>0$ with $p_a>\delta+2\tau$. Let $K$ tend to infinity slowly enough that the marked mass stays at least $\delta+\tau$. In each maximal cell retain just its marked indices and discard cells where their mass $u'_I$ is less than $\tau u_I$. The cost is at most $\tau$. Take the two reflected copies of each remaining cell on the circle and close them, preserving the original assignment of indices. If the two copies touch, use their union with mass $u'_I$. Otherwise they carry equal masses $u'_I/2$ by conjugation. Thus each arc of assigned mass $b$ has length at most $2aHb/\tau$ and individual weights at most $2b/(\tau K)$. Merge touching arcs across cells and combine their assignments. The bounds persist by summation, and the total length is at most $2aH$, so no component fills the circle. This proves (2).

Suppose then $`p_*<\epsilon`$. Choose $\epsilon'$ strictly between $`p_*`$ and $\epsilon$, and choose fixed $K_a$ with

~~~math
          p_{a,K_a}\le p_a+(\epsilon'-p_*)2^{-a-2}.
~~~

For every fixed $n$, the limiting upper mass of $\bigcup_{a\le n}\mathcal B_{a,K_a}$ is at most $`p_*+(\epsilon'-p_*)/4`$. Indeed for any fixed $K\ge\max_{a\le n}K_a$ this upper mass is at most

~~~math
              p_{n,K}+\sum_{a\le n}(p_{a,K_a}-p_{a,K})
~~~

by inclusion of every $\mathcal B_{a,K}$ in $\mathcal B_{n,K}$. Now let $K\to\infty$. We may therefore take $n\to\infty$ slowly while the union costs at most $\epsilon'$. Delete this union and denote the surviving list by $S'$.

For every fixed $a$, eventually for every arc $J$ and every $0<b\le1$ we have

~~~math
       \sum_{\substack{i\in S',\ \vartheta_i\in J\\ w_i\le b}} w_i
                   \ll K_a b+\frac{|J|}{aH} .                        \tag{5}
~~~

The constant is absolute. The folded image of $J$ has length at most $|J|$, so meets at most three cells of a dyadic length between $|J|$ and $2|J|$ when $0<|J|\le1/2$. Use the full interval for longer arcs. If a cell contains a contributing root, either $u_I<|I|/(aH)$ or $u_I<K_a b$ since that root survived. This proves (5), with zero lengths following by limits.

## Forcing the progression

For $j\ge0$ let $S'_j$ denote the part of $S'$ with $2^{-j-1}<w_i\le2^{-j}$, and $W_j$ its mass. Use $Q_j=\lceil2^j/H\rceil$ and let $E_j$ count quadruples of indices in $S'_j$ giving equal pair sums of the integers $\lfloor Q_j\vartheta_i\rfloor$ with angles represented in $[0,1)$. Put

~~~math
   \eta=\max_j 2^{-3j}E_j,\qquad
   f_j(x)=\frac1H\sum_{i\in S'_j}\sinh(Hw_i)P_{Hw_i}(x-2\pi\vartheta_i),
   \quad P_s(x)=\frac{\sinh s}{\cosh s-\cos x},\qquad f=\sum_j f_j.
~~~

On the circle with normalized measure, for fixed positive integers $D,a$ and all sufficiently late terms,

~~~math
       H\|f*f\|_2^2
           \le C(K_1)D^2\eta^{1/3}+C_0(K_a2^{-D}+1/a),              \tag{6}
~~~

where $C_0$ is absolute. The separate use of (5) with two different values of its parameter makes the order of limits possible.

For the part with $|j-k|<D$, use (5) with $a=1$ in the [nearby-scale estimate](one-structured-scale-or-concentration-in-short-arcs.md#estimating-interactions-between-scales) with $\rho=H$. This gives

~~~math
    U_j=\sqrt H\|f_j*f_j\|_2\ll_{K_1}
             \min(W_j^{3/2},\sqrt\eta)\le W_j\eta^{1/6}.
~~~

By Fourier Cauchy–Schwarz the sum over such pairs has $L^2$ norm times $\sqrt H$ at most $2D\sum_j U_j$. For the other pairs we bound the entire tail at once. Fix a root in $S'_j$ and convolve with all roots of weights at most $b=2^{-j-D}$. After convolution the Poisson parameters are comparable to $s=H2^{-j}$. On successive doubled arcs of radii $2^l s$ starting at $l=0$, the kernels on the new parts are $O(2^{-2l}/s)$. By (5) the weight there is $O(K_a b+2^l s/(aH))$. Summing and including the first root weights gives

~~~math
        \left\|f_j*\sum_{k\ge j+D} f_k\right\|_\infty
                 \ll (W_j/H)(K_a2^{-D}+1/a).
~~~

Sum over $j$ and both orders, then use the absolute $O(1)$ bound for the $L^1$ norm by positivity. This proves (6).

If $\eta\to0$ on a subsequence, take limits in (6) first along the sequence, then as $D\to\infty$ and finally as $a\to\infty$. This yields $`H\|f*f\|_2^2=o(1)`$. In the refinement add back the initially omitted light roots, whose corresponding function $g$ satisfies

~~~math
               H\|g*g\|_2^2\ll HB^3/\ln(2B)=o(1)
~~~

by the [arithmetic convolution estimate](the-fourth-moment-from-products-of-conjugates.md#passing-to-the-contracting-roots-below-a-cutoff). The Fourier $\ell^4$ triangle inequality preserves the vanishing estimate. The combined list has log mass $h_+\ge(1-\epsilon')H$. Replacing $H$ in the normalization by $h_+$ costs a bounded factor. The [sublist projection bound](the-fourth-moment-from-products-of-conjugates.md#a-pressure-bound-for-the-mass-below-the-cutoff) and [fourth moment theorem](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) give $P_\alpha(h_+)=o(H)$. The 1-Lipschitz property implies $P_\alpha(H)\le\epsilon'H+o(H)$, a contradiction.

Thus $\liminf\eta>0$. Take $j$ with $E_j\gg2^{3j}$. Each rounded integer has bounded multiplicity by (5) with $a=1$. The set of distinct integers therefore has energy $\gg2^{3j}$ and size $\asymp2^j$, since energy is at most the cube of the size. The [energy-to-progression argument](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#passing-from-additive-counts-to-a-progression) puts $\gg2^j$ of them in a translated progression of bounded rank and volume $O(2^j)$. Keep a representative root for each of these integers and include the conjugate roots. Divide the progression by $Q_j$ and allow both signs on coefficients, including the translate. This approximates all selected angles modulo one with errors at most $1/Q_j$. Their number $r$ is comparable to $2^j$, and $h\asymp H$, so these errors are $O(t)$ for $t=h/r$.

For every fixed $R,a$ we have $N_R\ll K_a+R/a$ by (5) with $b=2^{-j}$ and the lower weight bound at this scale. Divide by $R$, take the limit superior along the sequence, let $R\to\infty$ and then let $a\to\infty$. This proves (3). The lattice argument gives (1), as claimed.

The bounded width in (2) still allows a continuous distribution of offsets after rescaling by $Hb_J$. The [narrow cluster estimate](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md) requires additional control on those offsets and on the positions of the clusters. The alternatives alone leave the uniform positive growth problem open.
