# Linear additive dimension in an ordinary power window

## One algebraic lift controls all choices of positions

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ a multiplier of order $r$ modulo $p$. For $W\ge1$ let $m_x(W)$ be the largest number of positions among $0,\ldots,W-1$ on which all binary sums of the powers of $x$ are distinct. Use the same definition for algebraic numbers. Let $\mathcal A_x$ be the set of nontorsion algebraic units whose monic minimal polynomial vanishes at $x$ modulo $p$. Minima over empty sets are infinity.

**Theorem.** With absolute comparison constants,

~~~math
       \boxed{\displaystyle
       m_x(W)\asymp\min\left(n,r,W,\min_{\alpha\in\mathcal A_x}
                                                 m_\alpha(W)\right).} \tag{1}
~~~

In particular write $H(\alpha)$ for the logarithm of the Mahler measure of the minimal polynomial of $\alpha$ and $d(\alpha)$ for its degree. Then

~~~math
       \boxed{\displaystyle
       m_x(W)\gg \min\left(n,r,W,\min_{\alpha\in\mathcal A_x}
                              \big(d(\alpha)+W H(\alpha)\big)\right).} \tag{2}
~~~

This gives a linear number of positions with every binary sum distinct among the first

~~~math
             W=\left\lceil n(\ln n/\ln\ln n)^3\right\rceil
~~~

powers, at every sufficiently large prime when $r\ge n$. Indeed for degrees below $n$ the [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $H(\alpha)\ge(9/4-o(1))(\ln\ln n/\ln n)^3$. One may use any fixed positive multiple of this window length with the implied constant adjusted. This also gives the [full orbit bound](linear-additive-dimension-on-every-multiplicative-subgroup.md) at every order by taking $W$ arbitrarily large at fixed $p$ and using positivity in bounded degree, since at most one occurrence of each power can be selected. A [binary coverage theorem](binary-coverage-from-blocks-of-ordinary-powers.md#a-missing-residue-at-one-prime) uses a window of the same order for large orders. Coverage alone has a [loss on arbitrary lists](selecting-one-bit-length-of-sites-from-any-binary-cover.md#the-selection-bound) when selecting a short sublist.

In (1) the easy direction follows by reduction of integer polynomial identities. Also $2^{m_x(W)}\le p$ and $m_x(W)\le\min(r,W)$. For the other direction consider any sequence with $m=m_x(W)=o(\min(n,r,W))$. We prove that one $\alpha\in\mathcal A_x$ satisfies $m_\alpha(W)\le2000m$ and preserves every relation on these sites with coefficient one-norm at most $\exp(n/(1000m))$. This suffices for (1), since a failure of the lower comparison would give such a sequence with $m$ negligible compared with the minimum in (1).

Write $m(W)=m$ and $h=\min(n,r,\lfloor\sqrt{mW}\rfloor)$. Then $m(W)=o(h)$ and $W/h\to\infty$.

The proof first imposes an exact recurrence on short representatives using the [translation of recurrence errors](localizing-the-primitive-fourier-intersection-by-an-edge-recurrence.md#translating-just-the-error). It then tests every subset of positions in one metric, charging dimensions only when they are removed. This gives the exponentially small error in (6) for the lattice costs on all subsets at once.

## Two margins and a lattice of small rank

Put $t=\lfloor h/16\rfloor$, $N=W$ and $J=[-t,N+2t)$, with integer indices throughout. Translation scales all readings by a common nonzero scalar. The slightly longer list on $J$ has additive dimension at most $2m(W)$, by cutting into two intervals of length at most $W$. Write $[v]=[0,v)$. Use the [ordinary lattice cost](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons)

~~~math
     C(E)=\min_{L\subseteq\Lambda_E}
                  \big(\ln\det L+u(|E|-\mathop{\mathrm{rank}}L)\big),
       \qquad u=\ln\sqrt2,\qquad
     \Lambda_E=\left\{z\in\mathbb Z^E:\sum_i z_i x^i=0\bmod p\right\}.
~~~

Use the greatest-rank minimizer $L_E$ and projection $\Pi_E$ off its span. On any $O(h)$ sites of $J$ this cost is $o(h)$ by the [binary estimate and Sauer bound](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound), since $m(W)=o(h)$. The minimizer then has codimension $o(h)$ and is saturated in the ambient integer lattice. Indeed it is primitive in $\Lambda_E$, so its saturation index divides $p$ and is at most its covolume.

In particular by the [two shift embeddings](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), for some $h/4\le w_0\le h/2$ the minimizer on $[w_0]$ is the lattice of all shifts that fit of a primitive polynomial $G$ with nonzero constant term and degree $a=o(h)$. Indeed the codimensions are nonincreasing and must agree at some consecutive widths. Write $V(F,l)$ for the log volume of the $l-\deg F$ shifts of a polynomial $F$ in width $l$. Then

~~~math
          (w_0-a)\ln M(G)\le V(G,w_0)\le C([w_0])=o(h).                \tag{3}
~~~

The first inequality follows by orthogonalizing successive shifts. Each new residual is $G$ times a monic polynomial, with coefficient norm at least its measure by Jensen. Thus $G$ can be taken monic with unit constant term. Its degree is positive since $G(x)=0$.

Apply the [ordinary greedy construction](dissociated-subsets-of-a-multiplicative-subgroup-by-translating-one-mask.md#a-short-mask-with-integral-representations) on $J$, obtaining $B$ of size $O(m(W))$ and integer representatives $b_i$ on $B$ with reading $x^i$, equal to $e_i$ on $B$, and with $`\|\Pi_B b_i\|<1/4`$ elsewhere. This construction only needs the estimate on $C(E)$ and the lattice comparisons. Enlarge $B$ to $D$ by including both length-$`h`$ margins of $J$. Put

~~~math
           \Lambda=\Pi_D\mathbb Z^D,\qquad A_i=\Pi_D b_i\quad(i\in J)
~~~

with zero padding. This lattice has rank $o(h)$, inherits the reading and every independent family has volume at least $\exp(-o(h))$ by lifting and appending a basis of $L_D$. All columns of $A$ have norm at most one. At each $i\in D$ we have $A_i=\Pi_D e_i$. In fact the difference is a projected relation of norm at most $1+1/4<\sqrt2$, so vanishes by minimality. Every row function of $A$ therefore satisfies $G$ on both margins, by inclusion of every translated $L_{[w_0]}$ that fits there. Satisfying $G$ means $\sum_{\ell=0}^a G_\ell f(i+\ell)=0$ at all fitting shifts.

## One metric for all short translations

A solution of $G$ extends uniquely in both directions. On the real $a$-dimensional space of such solutions there exist weights $c_j\ge0$, $j\in[N]$, summing to $a$, with

~~~math
                  |f(i)|^2\le\sum_{j\in[N]} c_j|f(j)|^2
                                  \quad(i\in[N]).
~~~

Indeed, in any coordinates write the evaluation functionals as columns $v_j$. Maximize the determinant of $M=\sum c_j v_j v_j^{\mathsf T}$ on that simplex. It is positive at the maximum since the evaluations span. Moving towards mass $a$ at $i$ gives one-sided log determinant derivative $a v_i^{\mathsf T}M^{-1}v_i-a\le0$, which proves the claim.

Extend $c$ by zero. Define

~~~math
      d_j=\frac1{2t+1}\sum_{l=-t}^{t}c_{j-l},\qquad
      d'_j=\frac1{2t+1}\sum_{l=-t}^{2t}c_{j-l}.
~~~

Then $d'$ is supported on $J$, has mass at most $2a$ and satisfies $d'_{j+s}\ge d_j$ for $0\le s\le t$. Use $`\|f\|_d^2=\sum_j d_j|f(j)|^2`$. This is a norm on the solution space. At each $i\in[N]$, at least $t+1$ of the $2t+1$ translates of $[N]$ contain $i$. Hence $`|f(i)|^2\le2\|f\|_d^2`$ by applying the design inequality to translates.

Let $R$ map solutions with this norm to their restrictions on $[N]$. For the source list of length $N$ take the metric

~~~math
             Q=\mathrm{Id}+(\epsilon/2) R R^*,\qquad \epsilon=10^{-3}.
~~~

Its diagonal is at most $1+\epsilon$. On the target lattice $\Lambda$ use the contraction

~~~math
             S=(\mathrm{Id}+A\mathop{\mathrm{diag}}(d')A^{\mathsf T})^{-1/2}.
~~~

By the [projection and volume rules](a-short-mask-in-a-modified-metric.md#projecting-successive-families) this costs at most $a=o(h)$ in log volume. We will project the target successively off families of kernel vectors. Denote the current projection by $\Pi$. For a row $f(i)=\langle y,\Pi S A_i\rangle$ that satisfies $G$ on $J$, the restriction to any $s+[N]$, $0\le s\le t$, satisfies

~~~math
   \begin{aligned}
       \|(f(i+s))_{i\in[N]}\|_{Q^{-1}}^2
         &\le (2/\epsilon)\sum_j d_j |f(j+s)|^2
         \\ &\le (2/\epsilon)\sum_{j\in J}d'_j |f(j)|^2
          \le (2/\epsilon)\|y\|^2 .
   \end{aligned} \tag{4}
~~~

The first inequality uses $`\|Q^{-1/2}R\|_{\rm op}\le\sqrt{2/\epsilon}`$ on the translated exact solution. The last uses $`\|SA\mathop{\mathrm{diag}}(d')^{1/2}\|_{\rm op}\le1`$.

## Halving the rank of the recurrence errors

Fix a prime $q$ with $2N<q<4N$. On any row of the current target define the length-$`q`$ error sequence

~~~math
        E(f)(i)=\sum_{\ell=0}^a G_\ell f(i+\ell)\quad(0\le i\lt N-a),
        \qquad E(f)(i)=0\quad\text{elsewhere}.
~~~

Let $V$ be the space of these errors and $e=\dim V$. Since the two margins already satisfy $G$, this counts exactly the codimension in the row space of the solutions on all of $J$. All possibly nonzero errors are supported strictly inside $[t,N-a-t)$. By (4) and the minimax principle, the translated column map $e_i\mapsto\Pi S A_{i+s}$ from the $Q$ metric has at most $e$ singular values above $\sqrt{2/\epsilon}$.

Use the [modified metric lemma](a-short-mask-in-a-modified-metric.md) on the source powers in $[N]$, with the bound $b=10^6m(W)$ enlarged if necessary to dominate the initial target rank, so $b=o(h)$. The space $U$ of the lemma is rational since it is defined by integer representatives and a lattice annihilator. Let $V_0=E(U)$ using the same formula. Its dimension is at most $b$. With $\tau_s$ denoting cyclic translation forward by $s$ modulo $q$, we have

~~~math
      \sum_{s=0}^{q-1}\dim(V\cap\tau_s V_0)
                    \le \frac q{q-1}\,e b .
~~~

Indeed deleting the constant Fourier coordinate is injective on each error space since each vanishes somewhere fixed. The remaining coordinates are a single Galois orbit since $q$ is prime. Apply the [balanced Fourier intersection inequality (8)](dissociated-subsets-of-a-multiplicative-subgroup-by-translating-one-mask.md#balancing-the-primitive-fourier-coordinates) with rational comparison space $V_0$. Thus some $0\le s\le t$ gives intersection dimension at most $e/2$, since $b=o(h)$.

Apply the [volume estimate (1)](a-short-mask-in-a-modified-metric.md#applying-the-mask-to-another-list) to this translated column map. It takes relations into the reading kernel since translation multiplies the reading by $x^s$. After adjoining $j$ kernel vectors at log volume cost $O(j+e\ln(2b/e))$, every surviving row $f$ restricts on $s+[N]$ to an element of $U$ after undoing the shift. Consequently its error lies in $V\cap\tau_s V_0$. This uses equality on the overlap and vanishing on the margins for all other indices, including those introduced by zero padding. No cyclic identity for $x$ is used.

Repeat until the error rank is zero. The $j$ sum to at most the initial rank. Since $e$ halves, the logarithmic terms sum to $O(b)$ as well. Every projection inherits the reading, since a nontrivial reading on the saturation would give $\ln p=o(h)$ by the [index comparison (2)](a-short-mask-in-a-modified-metric.md#projecting-successive-families). At termination the projected lattice still has every independent volume at least $\exp(-o(h))$, by appending lifts to the accumulated family. Its rank is $o(h)$. We have thus obtained columns $Y_i$ in this lattice, of length at most one and reading $x^i$, satisfying $G$ exactly on $J$.

## Testing every subset simultaneously

We have $a\le(96+o(1))m$. Indeed (3), the [block determinant bound](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) and Sauer on $[w_0]$ imply

~~~math
       \tfrac a2\ln\lfloor w_0/a\rfloor
           \le 48m\big(1+\ln(1+w_0/m)\big).
~~~

Since $a,m=o(w_0)$, use monotonicity of $y\ln(w_0/y)$ below $w_0/\mathrm e$ and compare with $y=(96+\delta)m$ for each fixed $\delta>0$.

The span of the current columns has dimension at most $a$ since they satisfy $G$. This gives room to demand exponentially small errors. Put

~~~math
         T_0=\frac{n}{1000m},\qquad
         \eta=e^{-2T_0},\qquad Q'=\mathrm{Id}+(\eta/2)R R^* .
~~~

Here $T_0\to\infty$ and eventually $\eta<\epsilon$. For **each** $E\subseteq[N]$ and every threshold $0\le v\le T_0+1$ take the greatest-rank minimizer $M_{E,v}$ in the metric $Q'$ on $E$, with the relations at $x$ and with $u$ replaced by $v$. At fixed $E$ there are finitely many such lattices. In each rank that occurs the determinant must be minimal among lattices of that rank, and the greatest-rank rule gives uniqueness whenever that rank is selected.

Write $C_x(E,v)$ for the ordinary cost with threshold $v$ and $C_{Q'}(E,v)$ for the modified one. By the [trace comparison](a-short-mask-in-a-modified-metric.md#greedy-construction),

~~~math
              C_{Q'}(E,v)\le C_x(E,v)+(\eta/2)|E| .                  \tag{5}
~~~

For every $0\le s<a$ we have $s\le t$ eventually. Use the map $e_i\mapsto Y_{i+s}$ on $E$. By the proof of (4) with $\eta$ in place of $\epsilon$, its operator norm from $Q'$ is at most $\sqrt{2/\eta}$ since every row now solves $G$. Further orthogonal projections preserve this estimate. The image of $M_{E,v}$ is in the reading kernel. After any earlier projections its rank-$`j`$ image has covolume at most $(e^v\sqrt{2/\eta})^j$, by factoring through an orthogonal quotient of $M_{E,v}$. The image is discrete in the current projected lattice.

Go through all these finitely many lattices and shifts, adjoining a basis of each projected image and projecting off it. The **sum** of the image ranks is at most $a$ since the images are all obtained from the same columns. Thus the total log volume cost is at most

~~~math
                a(2T_0+1+u)\le (0.192+o(1))n
~~~

regardless of the number of subsets. This plus the earlier $o(h)$ is strictly below $\ln p$, so the reading survives by the [index comparison (2)](a-short-mask-in-a-modified-metric.md#projecting-successive-families).

In particular this includes every relation $z$ at $x$ in width $W$ with $`\|z\|_1\le e^{T_0}`$. Indeed $`\|z\|_{Q'}\le\sqrt{1+\eta}\|z\|_1\le e^{T_0+1}`$, so $z$ belongs to the greatest-rank minimizer on $[N]$ at threshold $T_0+1$ by the strict lower bound on nonzero projected lengths.

Write $Z_i$ for the final columns. They still have readings $x^i$ and satisfy $G$. Extend them to a bi-infinite sequence by $G$. For $z\in M_{E,v}$, the sequence

~~~math
                        s\longmapsto\sum_{i\in E}z_i Z_{i+s}
~~~

vanishes for $0\le s<a$. It too satisfies $G$, so vanishes everywhere. In particular, the ideal in $\mathbb Q[T]$ of polynomials annihilating $Z$ contains $G$ and every such $z(T)$. Its monic generator $F$ divides $G$, so is integral with unit constant term. Since it annihilates the sequence, reading its relation starting at zero gives $F(x)=0$ modulo $p$. This uses only sites through degree $a$.

Choose an irreducible factor $P$ of $F$ vanishing at $x$ and a root $\alpha$ of $P$. Every $M_{E,v}$ consists of relations at $\alpha$. Thus the ordinary lattice costs at this single $\alpha$ satisfy, simultaneously,

~~~math
       0\le C_\alpha(E,v)-C_x(E,v)\le \tfrac12 e^{-2T_0}|E|
                     \quad(E\subseteq[N],\ 0\le v\le T_0+1).           \tag{6}
~~~

Indeed the lower bound follows from reduction and the upper bound from $C_\alpha(E,v)\le C_{Q'}(E,v)$ and (5). Return to $v=u$, abbreviating $C_\alpha(E,u)$ by $C_\alpha(E)$. If $\alpha$ had finite order $j$, then $x^j=1$, hence $j\ge r\ge h$. The [distinct roots of unity bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give $C_\alpha([h])\ge h(\ln2)/3$, contradicting (6). Thus $\alpha\in\mathcal A_x$.

If $E$ is dissociated at $\alpha$, meaning all binary sums are distinct, then $C_\alpha(E)=u|E|$ by the [projected cube bound (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) and the zero lattice. Thus by (6) and Sauer,

~~~math
            (u-\epsilon/2)|E|\le48m\big(1+\ln(1+|E|/m)\big).
~~~

This implies $|E|\le2000m$ since the ratio of the right side to $|E|$ decreases and is already too small at $2000m$. This proves (1).

## A stride and its independent residue classes

We prove for every nontorsion unit of degree $d$ and log measure $H$ that

~~~math
                    m_\alpha(W)\gg\min(W,d+WH).                       \tag{7}
~~~

The first $\min(W,d)$ powers are independent over $\mathbb Q$. For $q$ a power of two put

~~~math
       e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad
                       H(\alpha^q)=qH/e_q .
~~~

The identity follows by grouping conjugates with the same power. On doubling $q$, the index $e_q$ stays fixed or doubles, since the new extension step has degree at most two. As $e_q\le d$, take the first $q$ with $H(\alpha^q)\ge u$. If $q>1$ then $u\le qH/e_q<2u$. Thus in all cases $e_q/q\gg\min(1,H)$.

If $W<q$, the first $\min(W,e_q)$ powers already show $m_\alpha(W)\ge W e_q/q$. Otherwise take the positions

~~~math
                 i+qj,\qquad 0\le i\lt e_q,\quad
                              0\le j<\lfloor W/q\rfloor .
~~~

The different residue classes are independent over $\mathbb Q(\alpha^q)$ by the definition of $e_q$. In a single class of length $l$ the lattice cost at threshold $u$ equals $ul$. Indeed each rank-$`k`$ sublattice of relations has volume at least $\exp(k H(\alpha^q))$ by the [echelon and Jensen argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). Orthogonalize an integer echelon basis in order of increasing degree. Each residual remains divisible by the minimal polynomial and has nonzero integer leading coefficient. The binary Sauer and cost bounds imply a dissociated subset of size $\gg l$ there, since $y(1+\ln(1+1/y))\to0$ as $y\downarrow0$. Combine the selections independently across classes to obtain $m_\alpha(W)\gg W e_q/q$. Together with the degree bound this proves (7) and hence (2).

For a further restriction, when $m=m_x(W)=o(\min(n,r,W))$, the simultaneous construction in (1) chooses an $\alpha$ with $m_\alpha(W)\ll m$. The [fourth root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) and Sauer then give, at the **same** factor,

~~~math
        W H(\alpha)\ll m,\qquad
         d(\alpha)\ll m\left(\frac mW\ln\frac Wm\right)^{1/3}.
~~~

Indeed $d=d(\alpha)\ll m$ and the log support is at most $O(m\ln(W/m))$ but at least a constant times $d^{3/4}W^{1/4}\ln^{3/4}(W/d)$. Rearranging gives the stated estimate.

At $W=n$ and $r\ge n$, exponential growth of ordinary binary sums and $m_x(n)\gg n$ are equivalent by Sauer. The problem there is still to exclude the simultaneous small degrees and measures, or prove large additive dimension at the lifts despite them.
