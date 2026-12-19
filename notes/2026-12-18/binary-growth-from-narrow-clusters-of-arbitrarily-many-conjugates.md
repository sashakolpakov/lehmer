# Binary growth from narrow clusters of arbitrarily many conjugates

The number of directions one needs to measure in a block can be much smaller than the number of conjugates. We use this to treat clusters with arbitrarily many roots in one grid cell, including roots whose individual log moduli are negligible compared with the mass of that cell.

## Result

Let $\alpha$ be a nontorsion unit. Take any conjugation-invariant list of distinct contracting conjugates of total log mass $h\to0$. Represent them as

~~~math
  z_i=\exp(-2\pi\mathrm i k_i/m)\exp(-(a_i+\mathrm i w_i)h/r),
  \qquad a_i>0,\quad w_i\in\mathbb R,\quad \sum_i a_i=r,                \tag{1}
~~~

where $m$ is a positive integer and $r$ is the **number of occupied residues** $k_i\bmod m$. Write $\Delta=mh/r$, $Y=\ln(1/\Delta)$, $W=2+\max_i|w_i|$. Suppose $\Delta\to0$ and there is a scale $D_0\to\infty$ such that

~~~math
 \begin{gathered}
   \max_{q\bmod m}\sum_{i:k_i\equiv q}a_i\le C,\qquad
   D_0\le Y/(20(C+1)),\qquad \ln W=o(\sqrt{D_0}),
   \\ \text{within each residue the }w_i\text{ lie in at most }J
        \text{ intervals of radius }D_0^{-1/2}.
 \end{gathered}                                                       \tag{2}
~~~

Here $C,J$ are fixed. The interval condition can omit rates $a_i$ bounded below by a fixed positive constant, still subject to the bound on $W$. Indeed these are included in the initial coordinate space at both approximation scales below. The number of roots per cell, their separation and the minimum $a_i$ are unrestricted. One can reverse the sites and invert the unit for an expanding list.

For $x\ne0$ at an odd prime, take a width $N$ with $M=Nh$, $rD_0=o(M)$, and suppose

~~~math
  \#\left\{\sum_{j\lt N}v_j\alpha^j:
         v\in\{0,\pm1\}^N,\ \sum_{j\lt N}v_j x^j=0\right\}\le e^{o(M)}.    \tag{3}
~~~

For the first $s$ sites $I_s$ of a uniform permutation of $[0,N)$, let $q(I_s)$ be the collision probability of two independent fair binary sums on the mask, and $Y_{I_s}$ the number of distinct sums. For each fixed $\epsilon>0$, simultaneously for all sizes, with probability at least $1-e^{-c_\epsilon M}$,

~~~math
       \boxed{\ln Y_{I_s}\ \ge\ -\ln q(I_s)
                              \ \ge\min(s\ln2,M)-\epsilon M.}            \tag{4}
~~~

This holds also for sums at the unit without (3). In particular, for the [sparse pressure](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md) we have, under (1) and (2) alone,

~~~math
                       P_\alpha(h)=o(h).                              \tag{5}
~~~

Consequently at every width $n$ and bounded $\lambda\ge0$,

~~~math
        \frac1{nh}\ln\sum_{\sum_{i\lt n}v_i\alpha^i=0}
            (\lambda h/2)^{|v|}\le(\lambda-1)_++o(1)
                     \qquad(v_i\in\{0,1,-1\}).
~~~

For example, all the mass of a list whose arguments lie within $o(h)$ of the positive real axis counts in (4) and (5). Use $m=r=1$ and let $D_0$ grow sufficiently slowly. More generally this works with $r$ grid cells of masses at most $Ch/r$ and angular errors $o(h/r)$ provided $mh/r\to0$. In these examples it suffices for the width that $r=o(Nh)$, since $D_0$ can be chosen slowly. If the number of conjugates is much larger than $r$, the [previous grid bound](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md) at the scale of the individual roots need not apply.


## Coordinates and a bounded inverse substitute

Use the [change of coordinates by the continuous Gram matrix](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points), now with the normalization $r$ in (1). The dimension of the real space is the total number of roots. The construction uses $\sum_i a_i=r$, which makes the trace $r$ even in this larger dimension. Conjugation is respected since $\Delta W=o(1)$ and the grid labels are unique. Before applying an inverse, a site $j$ gives the column

~~~math
       e^{-sA}u_b,\qquad s=jh/r,\quad b=j\bmod m,\qquad
       \|u_b\|=1,\qquad B=\frac{A+A^*}2=\frac r m\sum_b u_bu_b^* .
~~~

The complexified matrix $A$ is block diagonal over residues $q$. The block of $B$ is $`v_qv_q^*`$ with $`\|v_q\|^2=\sum_{i:k_i\equiv q}a_i\le C`$, and the component of $u_b$ there is $e^{-2\pi\mathrm i qb/m}v_q/\sqrt r$. These facts follow from the same Gram matrix identity since the coordinate change is block diagonal. In particular

~~~math
     \|e^{-sA}\|\le1,\quad \|e^{sA}\|\le e^{Cs}\quad(s\ge0),\qquad
       2\int_0^\infty e^{-sA} B e^{-sA^*}\,ds=I.                    \tag{6}
~~~

For the integral differentiate $`e^{-sA}e^{-sA^*}`$ and use positive real parts at each fixed unit.

Triangularize each block unitarily with arbitrary prescribed eigenvalue order. The diagonal of $A$ consists of $a_i+\mathrm i w_i$. In this basis the coordinates of $v_q$ have modulus $\sqrt{a_i}$ because the Hermitian part has diagonal $a_i$. Strictly upper entries of $A$ have modulus $2\sqrt{a_i a_j}$. Hence $`\|A\|\le W+3C`$ by the Hilbert–Schmidt norm of the strictly upper part in each block.

For $\eta>0$ put $F=(A+\eta I)^{-1}$. Accretivity gives $`\|F\|\le1/\eta`$. More importantly

~~~math
    FBF^*=\frac{F+F^*}2-\eta FF^*\preceq\eta^{-1}I,\qquad
              \|\eta Fu_b\|\le\sqrt\eta .                            \tag{7}
~~~

Indeed $`\|Fv_q\|^2\le1/\eta`$ on each block. Sum over the $r$ occupied residues with the factor $1/r$. Thus $AFu_b$ differs from $u_b$ by at most $\sqrt\eta$, irrespective of the smallest rate.


## Two approximation scales

For $S\to\infty$ with $S\le 2D_0$, consider the vectors $e^{sA}u_b$, $|s|\le S$. There is a fixed subspace of dimension $O(r\sqrt S)$ approximating all of them to error $e^{-\sqrt S}$. For any fixed $L_0>0$ there is also a subspace of dimension $O_{L_0}(r S/\ln S)$ giving error $e^{-L_0 S}$. The subspaces may depend on $S$.

To prove these assertions order each triangular block with rates $a_i>S^{-1/2}$ first. Include that whole initial coordinate space in the approximation, at dimension cost at most $C\sqrt S$ per block. The lower coordinates evolve by the remaining triangular matrix $A_1$ alone. Its eigenvalues lie in at most $J$ disks of radius $c_1/\sqrt S$ around points on the imaginary axis, with $c_1$ fixed. The same reasoning works if the distance of $w_i$ from the nearest of $J$ centers in its residue is bounded by $O(a_i+D_0^{-1/2})$ instead of $D_0^{-1/2}$ in (2).

Use the boundary of the union of disks of radius between $2c_1/\sqrt S$ and $3c_1/\sqrt S$ at the same centers, avoiding tangencies. On this contour,

~~~math
                \|(\zeta I-A_1)^{-1}\|\le\exp(O(\sqrt S)).
~~~

Indeed the diagonal resolvent has norm at most $d_1=\sqrt S/c_1$. In the finite inverse expansion the entries with $l\ge1$ strictly upper factors are bounded by

~~~math
    d_1^{l+1}2^l\sqrt{a_i a_j}\,\frac{C^{l-1}}{(l-1)!}.
~~~

The intermediate indices increase strictly, so their weight products sum to at most the indicated elementary symmetric bound. The matrix with entries $\sqrt{a_i a_j}$ has norm at most $C$. Summing proves the estimate independently of the number of nodes.

In each connected component choose a center $\zeta_0$ from that component. There $|\zeta-\zeta_0|=O_J(S^{-1/2})$. In the contour formula for $e^{s A_1}$ expand

~~~math
          e^{s\zeta}=e^{s\zeta_0}\sum_{l\ge0}
                          \frac{s^l(\zeta-\zeta_0)^l}{l!}.
~~~

This formula follows by scalar Cauchy integration on the eigenvalues since the original matrix, and hence its quotient by the initial invariant space, is diagonalizable. The prefactor has modulus one and the total contour length is $O_J(S^{-1/2})$. With $A_2$ a sufficiently large fixed constant the tail starting at $\lceil A_2\sqrt S\rceil$ has norm after integration at most $e^{-\sqrt S}$, by $l!\ge(l/\mathrm e)^l$ and geometric summation. Starting instead at $\lceil A_3 S/\ln S\rceil$ gives $e^{-L_0 S}$ by the same estimate, since $\ln(l/O_J(\sqrt S))\ge(\ln S)/3$ there for large $S$ and $A_3$ may depend on $L_0$.

On each block all input channel vectors are scalar multiples of the same vector. Thus each integrated term needs only one vector per component for all $s,b$. The errors stated above are operator errors on the lower coordinates, so summing their squares over blocks preserves the error for each unit vector $u_b$. Include the conjugate subspace as well to take real coordinates, at most doubling the dimension. This proves both assertions.


## Blocks, slots and a conditional second moment

Set $K=\lceil D_0^{3/4}\rceil$, $T=\Delta\lceil D_0/(K\Delta)\rceil$, $D=KT$, $R=rD$, so $D\sim D_0$, $T\sim D^{1/4}$. Write $C_1=C+1$, $\epsilon_1=e^{-20C_1 T}$, $\eta=e^{-100C_1T}$. Take $P$ to be orthogonal projection onto the sum of the first approximating subspace at $S=D$ and its image under $F$. Write $d=\mathrm{rank}(P)=O(r\sqrt D)$. On $0\le s\le D$ put

~~~math
                       f(s)=F e^{(D-s)A}.
~~~

Use an operator polynomial $p$ obtained by projecting the truncated exponential on the left by $P$, with

~~~math
     \|p-Pf\|+\|p'-Pf'\|\le e^{-4D},\qquad
                       \ln(1+\deg p)=o(\sqrt D).
~~~

Indeed cut the exponential at degree $`\lceil 30D(1+\|A\|)\rceil`$, and use the series remainder bound, $`\|F\|\le e^{100C_1 T}`$ and (2). For every channel the transported derivative satisfies

~~~math
            \|-e^{-(D-s)A}p'(s)u_b-u_b\|\le\epsilon_1 .               \tag{8}
~~~

Without the projection or truncation the vector is $AFu_b$. Its error is bounded by (7). Projection before transport loses at most $2e^{-\sqrt D}$ since $AF=I-\eta F$ and $P$ contains both approximating spaces used for this identity. The backward transport is contractive.

Take full blocks of scaled length $D$ and chunks of length $T$. Use [independent slots as in the binary grid proof](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md#scales-and-sampling-with-replacement). In every full block take $l=\lfloor R/\ln2\rfloor$ independent uniform times and independent uniform channels, independently between blocks, omitting the remainder. The time cell of length $\Delta$ and channel identify a uniform discrete site with original time in that cell. Let $\mu$ be $r/m$ times Lebesgue time measure in each channel, of mass $R$ in a block. Each slot gets two independent fair bits with difference $X_i$, where $i$ now indexes slots. Let $\mathcal C$ be the event of a collision of the sums at $\alpha$ using the original sites.

For **any fixed slots** including repetitions, under conditioning on $\mathcal C$ we have

~~~math
                      \mathbb E[XX^*\mid\mathcal C]\preceq I.          \tag{9}
~~~

To prove it let $g(y)=(1+\cos y)/2$. Conditional expectation is computed by integrating the product of $g(y_i)$ over Haar characters of $\mathbb Z[\alpha]$, with $y_i$ the angle at the original site. To insert $(\sum c_i X_i)^2$ take minus the second derivative after shifting $y_i$ by $t c_i$. The resulting expression is bounded above by

~~~math
           \sum_i c_i^2\left(\frac{(g'(y_i))^2}{g(y_i)}-g''(y_i)\right)
                       \prod_{j\ne i}g(y_j)
                     =\frac12\sum_i c_i^2\prod_{j\ne i}g(y_j).
~~~

One drops a nonpositive square and extends by continuity. Each omitted-factor integral is at most twice the full integral by nonnegativity of the Fourier coefficients. Division proves (9).

We shall sample the slots first with their **original** law and only then condition the differences on $\mathcal C$ at those fixed slots. This distinction lets us average (9) over uniform locations.


## Controlling the future without a minimum rate

In the coordinates at the end of a given block consider the sum of all later terms

~~~math
              PF\sum_{i\ \mathrm{later}} X_i e^{-s_i^0 A}u_{b_i},
~~~

where $s_i^0$ is the original time measured from that end. Its expected squared norm, under the sampling and conditioning just specified, is $O(d/\eta^2)$.

Indeed (9) bounds the conditional second moment by the sum of squared column lengths. In the continuous time and channel variables,

~~~math
    \int_{[0,\infty)} |\langle v,e^{-sA}u_b\rangle|^2\,d\mu(s,b)
                                =\|v\|^2/2
~~~

by (6). Replacing $s$ by the designated time in its cell increases the upper bound to $`\|v\|^2+\Delta^2\|A^*v\|^2`$. Use the fundamental theorem of calculus on each cell, Cauchy–Schwarz and the same integral with $`A^*v`$ for the derivative. This is $`O(\|v\|^2)`$ by (2). The expected slot count measure is at most $2\mu$. Sum over rows of $PF$ to obtain the assertion.

For the current block, multiply the reading equations by the transport to its end and apply $PF$. Replace $Pf$ evaluated at the original times by $p$ at the sampled times. The expected squared norm of the change is at most

~~~math
             l(2\Delta e^{CD}+e^{-4D})^2=o(r),
~~~

by (9), the bound $`\|AF\|\le2`$ and (2). Thus, under this law, in each block with probability $1-o(1)$ a collision forces

~~~math
       \sum_{i\ \mathrm{current}} X_i p(s_i)u_{b_i}
                  \in y+\mathcal B(0,W_1\sqrt r),\qquad
       W_1=D^2/\eta,\quad \ln W_1=o(\sqrt D).                        \tag{10}
~~~

Here $s_i$ is the sampled time relative to the block start. The center $y$ uses only original sites and differences of earlier blocks. The bound follows from Markov's inequality, because $d=O(r\sqrt D)$. We will eventually impose (10) on all but a vanishing fraction of the blocks. We do not claim that the future is independent after conditioning.


## Selecting derivatives in the projected space

Fix one block. Scan just the slots with nonzero differences in order of sampled time. For a slot at $s$ in channel $b$ form the direction

~~~math
                         v_b(s)=-e^{-(D-s)A}p'(s)u_b .
~~~

Let $P_s$ project onto all earlier selected directions transported by $e^{(s-s_i)A}$ from their times to $s$. Select this slot if the distance of $v_b(s)$ to the current span exceeds $\epsilon_1$. At the end every selected column lies in the range of $P$, up to the invertible transport used to define the direction. Thus the number selected is at most $d$. Every other nonzero slot has channel within $2\epsilon_1$ of the current span by (8).

Write $`G=\int_0^D\mathrm{tr}(BP_s)\,ds`$. The final volume of the selected derivative columns is at least

~~~math
                \epsilon_1^d e^G = \exp(G-o(R)).                     \tag{11}
~~~

Indeed the derivative of transported log volume is $\mathrm{tr}(BP_s)$, by differentiating the Gram determinant. Each selection multiplies that volume by at least $\epsilon_1$. Here $`dT=O(r\sqrt D\,T)=o(R)`$.

We also need a way to describe almost all unselected nonzero slots without the selected times. In each chunk starting at $a$, use the second approximating subspace at $S=T$ with $L_0=30C_1$, and denote its projection by $P'$, of rank $d'=O(rT/\ln T)$. For $s$ in this chunk write

~~~math
                  x=P'e^{-(s-a)A}u_b,\quad
          \xi=e^{-5C_1T},\qquad \zeta=e^{-2C_1T}.
~~~

On this subspace start at $U=\xi^2 I$ and successively mark an unmarked unselected nonzero slot as a witness whenever $`x^*U^{-1}x>(\zeta/\xi)^2`$, adding $`xx^*`$ to $U$. There are fewer than $3d'$ such choices. The determinant increases by a factor at least $e^{6C_1T}$ per choice but the ratio after $3d'$ choices would be at most $(1+3/\xi^2)^{d'}$ by the trace bound. Let $\mathcal T$ in that chunk be all time-channel pairs with $`x^*U^{-1}x\le(\zeta/\xi)^2`$ at the end. This set uses the witnesses alone. It contains every unselected nonzero slot except possibly witnesses.

In the full ambient space let $V$ be the span of all selections through the chunk end transported to $a$, and $Q$ projection onto its perpendicular space. For all unselected nonzero slots in the chunk, $`\|Qx\|\le3\epsilon_1`$, by contractivity backwards and the approximation error. Extend $U$ by zero on the perpendicular space of $P'$. Then $\mathrm{tr}(QUQ)\le2d'\xi^2$. Enlarge $V$ by the eigenspaces of $QUQ$ above $\xi^2 e^{C_1T}$. This adds at most $2d'e^{-C_1T}$ dimensions. For a candidate in $\mathcal T$, Cauchy–Schwarz with $U$ on its range bounds the distance of $x$ to the enlarged space by $\zeta e^{C_1T/2}$. Restore the unprojected vector at cost at most $e^{-30C_1T}$ and transport to time $s$. The channel vector is now at distance $o(1)$ from the transported enlargement, since forward transport costs at most $e^{CT}$.

This space contains the current selected span with excess dimension at most $k_a+2d'e^{-C_1T}$, where $k_a$ counts selections in the chunk. By the frame identity for $B$,

~~~math
   (1-o(1))\frac r m\#\{b:(s,b)\in\mathcal T\}
       \le\mathrm{tr}(BP_s)+C(k_a+2d'e^{-C_1T}).
~~~

Integrate and sum over the chunks. Since $\sum k_a\le d$, we have

~~~math
                 \mu(\mathcal T)\le G+o(R),\qquad
           \#\text{witnesses}\le3Kd'=o(R).                           \tag{12}
~~~

The second, shorter approximation was needed to make the witness count sublinear even after summing over all chunks.


## The cost of a collision

Call a block typical if for every subset of at most $3Kd'$ witness labels, the set $\mathcal T$ computed from them has at least

~~~math
                l(1-\mu(\mathcal T)/R)-o(R)
~~~

slots outside it, with a common deterministic error. This holds with probability tending to one. Indeed there are $e^{o(R)}$ label sets. For each, condition on just those slots. The number outside among the rest is binomial with the indicated success probability. Take a deviation $o(R)$ tending to zero in relative terms sufficiently slowly that its square divided by $R$ dominates the log number of sets plus $\ln R$, and allow the witness count itself in the error. Goodness here uses all the slots independently of the bits.

Under the **unconditioned** sampling of slots and differences, the probability that a block is typical and satisfies (10) for any given center is at most $\exp(-R+o(R))$, uniformly in that center. We detail how the two costs in the [binary grid argument](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md#paying-for-the-entire-block) now combine.

Fix the selected and witness labels. There are $e^{o(R)}$ choices because $d+3Kd'=o(R)$. Reveal the witness slots and locations of all unlisted slots. Even after omitting selected and witness slots, there must be at least $l(1-\mu(\mathcal T)/R)-o(R)$ unlisted slots outside $\mathcal T$. Test only this consequence of typicality. Every such slot must have equal bits, giving probability at most

~~~math
                         \exp(-R+\mu(\mathcal T)+o(R)).
~~~

Fix the unlisted and witness digits, then the selected signs and channels. Integrate the selected times with the original independent uniform law. By (11) and (12), the derivative volume must be at least $\exp(\mu(\mathcal T)-o(R))$. This and (10) are the only conditions retained in this integral.

For $k\le d$ selected columns some $k$ rows in an orthonormal basis of the range of $P$ give a minor of absolute value at least this bound divided by $\sqrt{\binom dk}$. The projected ball volume is at most $(C'W_1\sqrt{r/k})^k$ for $k>0$. Its positive log part is $o(R)$ since $k\le O(r\sqrt D)$, $\ln W_1=o(\sqrt D)$ and $k\ln(r/k)\le O(r)$. The number of nonsingular preimages under the polynomial map is at most $(1+\deg p)^k=e^{o(R)}$ by the [polynomial multiplicity bound](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#integrating-the-selected-times). Thus change of variables, union over at most $2^d$ row choices and normalization of times by $D^k$ give a factor at most

~~~math
                          \exp(-\mu(\mathcal T)+o(R)).
~~~

If $k=0$, the volume bound itself forces $\mu(\mathcal T)\le o(R)$. Multiplying cancels the two terms involving the set measure. This proves the block estimate.

Under the law sampling slots first and then conditioning the bits on collision, (10) and typicality hold on all but a vanishing fraction of the blocks with probability tending to one. This follows from the per-block error estimates by Markov's inequality with a slowly vanishing tolerance. Denote this event by $E$. Under unconditioned sampling, take a union over patterns of successful blocks, costing at most $2^{\lfloor M/R\rfloor}=e^{o(M)}$. For a fixed pattern, each required test uses only the earlier slots and bits for its center. Hence the uniform block bounds multiply by sequential conditioning. As $R=o(M)$,

~~~math
                        \Pr(\mathcal C\cap E)\le e^{-M+o(M)}.
~~~

Write $q_\alpha$ for the collision probability given the sampled slots. With probability tending to one over these slots, $\Pr(E\mid\mathcal C,\text{slots})\ge1/2$ by the conditioned estimate. On this set the integral of $q_\alpha$ is at most $2e^{-M+o(M)}$ by the unconditioned estimate. It follows that $-\ln q_\alpha\ge M-o(M)$ with probability tending to one and in mean as a lower bound.


## From slots to pressure

The [coupling to a uniform mask](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md#from-the-sample-to-a-uniform-mask) applies with this same block length and slot count. The expected number of repeats is $O(Mh)$, and adjusting block counts to a uniform mask of size $\lfloor M/\ln2\rfloor$ costs $O(M/\sqrt R+R)$ further changes in expectation. Each changes collision entropy by at most $\ln2$. For distinct sites (3) costs $o(M)$ in collision entropy since the probability of any specified difference at the unit is bounded by that of zero by Cauchy–Schwarz. The mean lower bound $M-o(M)$ at this one size now gives (4) by bounded differences for a uniform permutation, monotonicity above the size and the one-bit bound below it.

For pressure, (4) at the unit gives expected collision entropy at least $M-o(M)$ on independently retained sites of density $h/\ln2$ by the binomial variance bound. The finite-group [one-site interpolation](a-finite-interpolation-from-biased-bits-to-random-masks.md#the-extremal-inputs) uses only sums of finitely supported probabilities and applies verbatim to the discrete group $\mathbb Z[\alpha]$. The mean loss at these random fair sites is $o(M)$, so the loss at constant input collision entropy $h$ is at most $o(M)$. By the signed expansion this gives

~~~math
                  \ln Z_N(h/2)\le \ln Z_N((e^h-1)/2)=o(Nh),
~~~

where $Z_N$ counts signed returns at the unit by weight. Since $e^{h\cos y}\le(1+h\cos y)e^{O(h^2)}$, this bounds the exponential cosine integral at width $N$ by $e^{o(Nh)}$. For each unit one may take $N$ arbitrarily far out to approximate its limiting pressure to error $o(h)$ and ensure $rD_0=o(Nh)$. This proves (5). The all-width conclusion follows by [monotonicity, the Lipschitz estimate and the finite-width inequality](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients).

The proof uses concentration within a bounded number of intervals per residue at the scale in (2). A cluster of width comparable with its log mass can still have a continuous range of normalized offsets, for which the approximation ranks used here need not suffice.
