# The singular part of the angle distribution at the contraction scale

We allow clusters whose angular width is proportional to their log mass. The normalized angular distribution may be singular continuous and may have full topological support. All its singular mass counts in the following bound.

Let $\alpha$ run through nontorsion units of log Mahler measure $H\to0$. Write the contracting conjugates as $z_i=e^{-H b_i-2\pi\mathrm i\vartheta_i}$ in turns, so the positive weights $b_i$ sum to one. Take a conjugation-invariant sublist partitioned into a fixed finite number of groups $G_j$. Suppose that for centers $\theta_j$ allowed to move with the unit,

~~~math
    \vartheta_i=\theta_j+H x_i\pmod1\quad(i\in G_j),
    \qquad |x_i|\le B,\qquad \max_{i\ \mathrm{in\ list}} b_i\to0 .
~~~

Here $B$ is fixed. Suppose the finite measures $\nu_j=\sum_{i\in G_j} b_i\delta_{x_i}$ converge weakly to $\nu_j^\infty$ on $[-B,B]$. Such limits always exist after passing to a subsequence. Let $\sigma$ be the sum of the masses of their singular parts with respect to Lebesgue measure.

## The conclusion

For the [sparse pressure](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md), locally uniformly for $\lambda\ge0$,

~~~math
           \boxed{\displaystyle
           P_\alpha(\lambda H)/H\le(\lambda-\sigma)_++o(1).}          \tag{1}
~~~

For a nonzero multiplier in an odd prime cycle, let $NH\to\infty$ and suppose that all signed returns of length $N$ have at most $\exp(o(NH))$ readings at $\alpha$. Then on the first $s$ sites $I_s$ of a uniform random permutation, with the usual independent fair binary collision probability $q(I_s)$,

~~~math
         -\ln q(I_s)\ge\min(s\ln2,\sigma NH)-\epsilon NH              \tag{2}
~~~

simultaneously for all $s$, with probability at least $1-e^{-c_\epsilon NH}$ for every fixed $\epsilon>0$. This also lower bounds the log number of distinct binary sums. The result holds directly for sums at the unit without the reading hypothesis.

In particular, if a bounded number of these groups carries mass $1-o(1)$ and $P_\alpha(H)\ge\epsilon H$, then the limiting distributions have at least $\epsilon$ total mass **absolutely continuous** with respect to length. A distribution supported on a null set, or even a countable dense atomic distribution, cannot give that pressure loss.

We give the geometric estimate first. It works with a growing number of grid cells, provided one denominator works for all of them.


## A grid estimate using only covering numbers

Use the [narrow-cluster notation and proof](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md). The log mass is $h$, there are $r$ occupied residues modulo $m$, $s=jh/r$ is scaled time, and

~~~math
   z_i=e^{-2\pi\mathrm i k_i/m}e^{-(a_i+\mathrm i w_i)h/r},\qquad
   \sum_i a_i=r,\qquad \Delta=mh/r\to0,\qquad
       \max_q\sum_{i:k_i\equiv q}a_i\le C .
~~~

The $a_i$ are positive with $\max a_i\to0$, and the $w_i$ are uniformly bounded. Let $n_q(u)$ be the least number of intervals of radius $u$ covering the offsets $w_i$ in cell $q$. Instead of requiring a fixed number of intervals to suffice down to vanishing radii, assume

~~~math
          \lim_{u\downarrow0}\limsup
                  \frac u r\sum_q n_q(u)=0.                         \tag{3}
~~~

Then $P_\alpha(h)=o(h)$, and the binary mask conclusion (2) holds with $Nh$ in place of $\sigma NH$ and tolerance $\epsilon Nh$, provided $r=o(Nh)$ and the log count of lifted readings is $o(Nh)$. The probability bound in this version is $1-e^{-c_\epsilon Nh}$.

Choose $D_0\to\infty$ sufficiently slowly that

~~~math
     D_0\le \frac{\ln(1/\Delta)}{20(C+1)},\qquad
        rD_0=o(Nh),\qquad
        \max_i a_i\le (2D_0)^{-1/2},
~~~

and

~~~math
       e(S)=\frac{1}{r\sqrt S}\sum_q n_q(S^{-1/2})=o(1)
                \quad\text{whenever}\quad S\to\infty,\quad S\le2D_0.
                                                                    \tag{4}
~~~

This follows by diagonalization in (3) on dyadic radii, with intervening radii controlled to a factor two by monotonicity. For pressure alone take widths as large as needed.

Keep the coordinates $A,B,u_b$ of the narrow-cluster proof. At either approximation scale $S$ in (4), two estimates hold with a fixed $C_1\ge1$ and with any fixed $L_0>0$.

~~~math
 \begin{aligned}
   \max_{0\le s\le S}\|e^{sA}\|&\le e^{C_1\sqrt S},
   \\ \sup_{|s|\le S,b}\mathrm{dist}(e^{sA}u_b,V_S)
              &\le e^{-L_0\sqrt S},
        \qquad \dim V_S=O_{L_0}(r S e(S)).
 \end{aligned}                                                      \tag{5}
~~~

Indeed all rates are at most $S^{-1/2}$. Use the [triangular resolvent estimate](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md#two-approximation-scales) on the boundary of disks of radius between $4/\sqrt S$ and $5/\sqrt S$ around the covering centers on the imaginary axis. In a given block the total perimeter is $O(n_q(S^{-1/2})/\sqrt S)=O(1)$ since the offsets are bounded. On this boundary $\Re\zeta\le5/\sqrt S$ and the resolvent norm is at most $\exp(O(\sqrt S))$, proving the first estimate. For the second, integrate separately over the boundary pieces belonging to each original disk, expanding $e^{s\zeta}$ at **that disk's center**. No diameter bound on a connected union is needed. The tail from degree $C_{L_0}\sqrt S$ onward gives the stated accuracy. Each disk thus needs only $O_{L_0}(\sqrt S)$ vectors since all channels in a given block are multiples of one input vector. Sum the dimensions over blocks and include complex conjugates.


## The error terms with slowly growing dimension

Here are the changes needed in the [slot and derivative argument](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md#blocks-slots-and-a-conditional-second-moment). They are important because (4) need not have any prescribed rate.

* Set $T_0=\min(D_0^{1/4},e(D_0)^{-1/2})$, $K=\lceil D_0/T_0\rceil$, $T=\Delta\lceil D_0/(K\Delta)\rceil$ and $D=KT\sim D_0$. Then $T\sim T_0\to\infty$. Write $R=rD$. Since $D\le2D_0$ and halving a radius costs at most two intervals, $e(D)=O(e(D_0))$.
* Take $\epsilon_1=e^{-20C_1\sqrt T}$ and $\eta=e^{-100C_1\sqrt T}$. Use the regularized inverse $F=(A+\eta I)^{-1}$ and project onto $V_D+FV_D$ with $L_0=30C_1$ in (5). Its dimension $d$ satisfies $dT=o(R)$ by the choice of $T_0$. The polynomial degree in the approximation of $PFe^{(D-s)A}$ can be taken to be $O(D)$ since $`\|A\|=O(1)`$. The transported derivative error is still at most $\epsilon_1$ by (5), the regularized inverse bound and the series truncation.
* The conditional second moment for the projected future is $O(d/\eta^2)$. Use a ball of radius $T^2\sqrt d/\eta$ in place of $W_1\sqrt r$ in the local test. For precision one can include at least one direction per occupied residue in the projection, so $d\ge r$ and the current rounding and polynomial errors $o(r)$ in mean square remain negligible. Both $dT=o(R)$ and $d=o(R)$ persist after this enlargement.
* The selected columns have log volume at least $G-o(R)$ since $d\ln(1/\epsilon_1)=o(R)$. In the [witness construction](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md#selecting-derivatives-in-the-projected-space) use $V_T$ with $L_0=30C_1$, of dimension $d'=o(rT)$. Take $\xi=e^{-5C_1\sqrt T}$ and $\zeta=e^{-2C_1\sqrt T}$. The determinant comparison still gives fewer than $3d'$ witnesses per chunk. Enlarge by the eigenspaces above $\xi^2 e^{C_1\sqrt T}$. Their count is at most $2d'e^{-C_1\sqrt T}$. By (5) the transport back to the event time costs at most $e^{C_1\sqrt T}$, so the distance error remains $o(1)$. The summed excess trace is $O(CdT+CDd'e^{-C_1\sqrt T})=o(R)$ and the total number of witnesses is $o(R)$.

Consequently the sampling test still uses $e^{o(R)}$ label sets. The equal bits on excluded slots cost $\exp(-R+\mu(\mathcal T)+o(R))$ with the notation of the [local integration argument](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md#the-cost-of-a-collision). For the selected slots we must keep the time normalization explicitly. If there are $k\le d$ such slots, the multiplicity bound times the density of their independent times is at most

~~~math
                     (1+\deg p)^k D^{-k}\le O(1)^k=e^{o(R)}.
~~~

The image ball factor for $k>0$ is at most

~~~math
                \left(\frac{C'T^2}{\eta}\sqrt{d/k}\right)^k=e^{o(R)}
~~~

in the sense of an upper bound, because $d\sqrt T=o(R)$ and $k\ln(d/k)=O(d)$. The $2^d$ minor choices also cost $e^{o(R)}$. This gives the same selected-time cost $\exp(-\mu(\mathcal T)+o(R))$, including $k=0$ by the volume requirement. In particular there is no need for $d\ln D=o(R)$. The block multiplication, passage between the two laws on slots and bits, coupling to a uniform mask and pressure bound now apply exactly as in the [narrow-cluster proof](binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md#from-slots-to-pressure).


## Extracting the singular mass

Suppose $\sigma>0$. Fix $0<\delta<\sigma/2$. For each limiting measure choose a compact set $F_j$ of length zero so the total mass captured over the groups is at least $\sigma-\delta$. This uses inner regularity on null sets supporting the singular parts. By weak convergence we can keep the roots with $x_i$ in neighborhoods of $F_j$ shrinking to them sufficiently slowly to retain total mass at least $\sigma-2\delta$. Include their complex conjugates in the original list. Denote the retained log mass by $h$, so $(\sigma-2\delta)H\le h\le H$.

The [dual lattice argument for a progression](concentration-at-the-contraction-scale-from-a-dual-lattice.md#a-grid-from-a-progression-with-sublinear-local-counts) applied to the fixed number of centers $\theta_j$ gives, after passage to a subsequence,

~~~math
              mH\to0,\qquad \max_j\|m\theta_j\|_{\mathbb R/\mathbb Z}
                                                      =O(mH).
~~~

Indeed for $r_0$ centers use the auxiliary mass $h_0=r_0 H$ and take one generator of length one per center, so the scale in that argument is $t=h_0/r_0=H$. The angle count is bounded independently of radius, so its local count condition holds. Negatives of the centers satisfy the same estimate.

The nearest residues are constant within each group and its reflected copy separately, since all the scaled errors after multiplication by $m$ are $O(mH)=o(1)$. Thus $r$ is bounded. In the grid coordinates using the retained mass, the offsets $w_i$ are bounded and $\max a_i\to0$. Within each group the offsets are a translate of the retained $x_i$ multiplied by $2\pi r H/h$, with a possible reflection for the conjugates. The multipliers are bounded for fixed $\delta$.

For any compact null set $F$ on the line, its interval covering number satisfies $u n_F(u)\to0$. A maximal $u$-separated set gives disjoint intervals of radius $u/2$ in the $u$-neighborhood, whose length tends to zero. This also bounds the covering numbers of shrinking neighborhoods in the order of limits in (3), by covering $F$ first at half the requested radius. The bounded affine changes and finite union preserve that conclusion. This proves (3) for our retained grid.


The grid result gives $P_\alpha(h)=o(H)$ and the mask estimate at $Nh$. Monotonicity and the 1-Lipschitz property give (1) by letting $\delta\downarrow0$. For (2) first fix $\delta$ small relative to $\epsilon$ and use the mean estimate at $\lfloor\sigma NH/\ln2\rfloor$, losing at most $2\delta NH+O(1)$ from the desired lower bound by monotonicity from $\lfloor Nh/\ln2\rfloor$ if this is smaller, or the one-bit bound if it is larger. Subsequences cause no uniformity issue. Every subsequence has a further one giving the limiting mean lower bound to this tolerance, so the bound holds in lower limit on the original sequence. Let $\delta\downarrow0$ and apply bounded differences at that single size followed by monotonicity and the one-bit bound. If $\sigma=0$ both assertions are immediate.

What remains uncovered by this argument is the absolutely continuous mass at the contraction scale. For a growing number of groups the grid estimate additionally requires a common denominator and the averaged covering condition (3).
