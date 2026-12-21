# The first slope on an arbitrary set of active positions

## The interval theorem

For a nontorsion algebraic unit $\alpha$, let $\Lambda_n$ consist of the integer polynomials of degree below $n$ vanishing at $\alpha$, in coefficient coordinates with the Euclidean metric. Use covolumes in the span. At a width with nonzero kernel put

~~~math
   C_a(n)=\min_{M\subseteq\Lambda_n}
           \{\ln\det M+(n-\mathop{\mathrm{rank}}M)a\},\qquad
   t=\min_{0\ne M\subseteq\Lambda_n}\frac{\ln\det M}{\mathop{\mathrm{rank}}M}.
~~~

Here $\det0=1$. Take the greatest-rank minimizing lattice $M$ at the first slope $t$, so $C_t(n)=nt$. Use $G$ for the primitive gcd with positive leading coefficient of its rows. For a monic integer polynomial $P$ with unit constant term write $d_P=\deg P$, $H_P=\ln M(P)$ for log Mahler measure, $E_P(v)$ for log volume of the first $v$ shifts minus $vH_P$, and $D_P(\ell)=(\ell-d_P)H_P+E_P(\ell-d_P)$ for the log covolume of all fitting multiples. All these quantities are zero at $P=1$.

**Theorem.** Along every sequence with $t\to0$, $G$ is eventually monic with unit constant term and $0<h=H_G<t$. Set $\tau=t-h$ and $Y=n\tau$. Then

~~~math
   \boxed{\begin{aligned}
        D_G(n)&=nt+o(Y),
        \\ C_a(n)&=\min\{na,nt\}+o(Y)
                        \quad(0\le a\le1).
   \end{aligned}}                                                    \tag{1}
~~~

The error in the second line is uniform in $a$. In particular $E_G(n)=(1+o(1))Y$, even if $t-h$ is arbitrarily small relative to $t$. There is no restriction on how many gaps separate the positions occupied by $M$, their relative sizes, or the number of factors acquired at shorter widths.

We extend the [one-gap calculation](filling-one-gap-in-the-active-set-at-the-first-slope.md#the-second-largest-gap). Each time two runs meet we keep the relation between their endpoints as a separate cyclic module. A cost estimate after **each prefix of mergers** lets us divide the angular cost of each relation by the length of its own gap. The run lengths and these gap lengths then supply the weights in a single Cauchy–Schwarz inequality.

## Shifting the minimizing lattice

Let $A\subseteq[0,n)$ be the support of $M$, using integer positions throughout. For the shift $T$ and $0\le i\le n$ put

~~~math
 \begin{aligned}
 U_i&=A+[0,i],\qquad m_i=|U_i|,\qquad
 N_i=\mathop{\mathrm{sat}}\left(\sum_{j=0}^i T^j M\right)\subseteq\mathbb Z^{U_i},
 \\ k_i&=m_i-\mathop{\mathrm{rank}}N_i,\qquad D_i=\ln\det N_i,\qquad
 \delta_i=t(m_i-k_i)-D_i.
 \end{aligned}
~~~

Saturation takes all integer points of the real span. We recall the [active coordinate and shift bounds (3)–(6)](the-first-slope-and-the-extra-factors-at-shorter-widths.md#covolume-on-the-active-coordinates).

* Both endpoints occur, $nt\ge1/2$, $G$ has the stated end coefficients, $0<h<t$, $d_G\ln(1/t)\ll Y$ and $E_G(n)\le2Y$.
* We have $k_i\le2t m_i$. Every rank-$`q`$ orthogonal quotient of $N_i$ by a primitive sublattice has log covolume at most $tq$. Indeed project the shifted copies of $M$ successively into that quotient and off the previous images. Each increase in rank costs at most $t$ per new dimension by the quotient inequality for $M$. Saturation can only decrease the resulting covolume.
* The numbers $\delta_i$ are nonnegative, nondecreasing and at most $2Y$. In fact $N_i$ is primitive in $N_{i+1}$, so the second fact bounds $D_{i+1}-D_i$ by $t$ times the rank increase. Also $D_i\ge h(m_i-k_i)$ by adding relations in order of leading position. Each orthogonal residual still has a nonzero integer leading coefficient and is divisible by $G$ over the reals, so Jensen and Parseval give the bound.

We work first on $\epsilon n\le i\le n/2$ with $\epsilon>0$ fixed. All $O$ and $o$ estimates below may depend on $\epsilon$, with limits taken as $t\to0$. Let $r_i$ denote the number of runs of $U_i$. Each has length at least $i+1$, so $r_i=O_\epsilon(1)$. Call a step regular if $k_i=k_{i+1}$ and the number of runs does not change. All but $o(n)$ steps in the range are regular. Indeed the increments of $m_i$ are $r_i$ and decrease weakly. The rank increments also decrease weakly, since the shift induces a surjection of each successive quotient of spans onto the next. On each interval of constant $r_i$, the increments of $k_i$ are nondecreasing integers. Their negative and positive portions each last $O(tn+1)$ steps by the bound on $k_i$.

At a regular step abbreviate $r=r_i$, $m=m_i$, $k=k_i$, $W=n+i$ and $V=\mathbb Z^{U_i}/N_i$. Write the columns given by the sites of $U_i$ in integral coordinates on $V$. There is a unimodular map $B$ on $V$ carrying every column to the next within each run. Moreover the columns for $U_{i+1}$ are obtained by extending all these orbits one place to the right. Here is the [integral shift argument](filling-one-gap-in-the-active-set-at-the-first-slope.md#taking-enough-shifts-to-leave-at-most-two-runs) with $r$ runs. Each of the two copies of $U_i$ in $U_{i+1}$ omits $r$ positions. Projection of $N_{i+1}$ onto these positions has full rank, since the sum of squared lengths of their projections off its span is at most $2rt<1$. This last estimate follows from the coordinate bound on a translated copy of $M$ using each site. The omitted-coordinate image has covolume at most $e^{rt}<2$ by the quotient inequality and contraction. Its integer index is therefore one. Both embeddings give isomorphisms on the free quotients by surjectivity and equality of ranks, and their comparison gives $B$.

There is a surjection of modules $\pi:V\to\mathbb Z[T]/G$ sending each site to its power of $T$. Indeed all the relations are divisible by $G$ and the first run is longer than both $k$ and $d_G$. Intertwining follows since the sites with a successor in their run span rationally by Cayley–Hamilton. The gcd of the rows of $N_i$ remains $G$, since these rows include the original ones. The [basis estimate (4) on runs](the-first-slope-and-the-extra-factors-at-shorter-widths.md#a-basis-argument-on-runs) applies since $\lceil t^{-1/2}\rceil k=o(n)$. In particular

~~~math
                             k\ll Y/\ln(1/t)=o(Y).                   \tag{2}
~~~

All later module subspaces and quotients are rational, with lattices obtained by intersection and projection. Write $H(V)$ for the log Mahler measure of the characteristic polynomial of $B$ on $V$. It is additive in invariant exact sequences. Characteristic polynomials here are monic integral with unit constant term, since both $B$ and its inverse preserve the lattice.

## Extending several orbits at once

For columns spanning a space with a specified integral basis let $\mathcal D$ be half the log determinant of their row Gram matrix. This equals the log kernel covolume plus the log index of the image. We use the [column determinant identities](filling-one-gap-in-the-active-set-at-the-first-slope.md#determinants-of-lists-of-columns). In particular the initial $\mathcal D$ equals $D_i$. A single orbit of length $\ell$ spanning a cyclic module of polynomial $P$ has log kernel covolume $D_P(\ell)$.

Suppose a bounded list of orbits spans a current module $V'$ of rank at most $k$. The orbits occupy disjoint intervals of sites and map to the corresponding powers modulo $G$ under an intertwining map. Their lengths are at least $\epsilon n$. For $m'$ columns in total assume $\mathcal D_{\rm old}\le m'h+O_\epsilon(Y)$. We extend each orbit to the right by the same $u\le 2n$ positions, allowing overlaps for this estimate. Then

~~~math
      uH(V')\le\mathcal D_{\rm new}-\mathcal D_{\rm old}
                         \le u H(V')+o(\tau)u.                           \tag{3}
~~~

The lower bound only needs that the initial list spans. For its Gram matrix $Q$, the new Gram dominates both $Q$ and $`B^u Q B^{*u}`$, since it contains both lists. Normalize $Q$ to the identity. By eigenvalue monotonicity the gain is at least the sum of the positive log singular values of the conjugated $B^u$. This is at least the sum of the positive log moduli of the eigenvalues, by comparing the norm with the spectral radius on the corresponding exterior power.

For the upper bound first keep the runs in independent copies of their cyclic spans, with map onto $V'$ by addition. Let $U$ be the invariant kernel of this map. In the direct sum the gain is the sum of the individual gains for the cyclic polynomials $P$. Each $P$ is divisible by $G$, since any single site maps to a power of the invertible residue $T$. We have

~~~math
      D_P(\ell)+(m'-\ell-k)h\le \mathcal D_{\rm old}.
~~~

Indeed, starting with that run add the other sites one at a time at either extreme. There are at most $k$ additions with no rank gain in the kernel. Each kernel rank gain costs at least $h$ by the leading-position argument or its reversal, since all relations map to zero modulo $G$. The same argument applies to any sublist extended at its extremes. Consequently $0\le H_P-h=O_\epsilon(\tau)$ and $E_P(\ell-d_P)=O_\epsilon(Y)$, using $k=o(Y)$. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) from half the shift count and (2),

~~~math
      E_P(\ell-d_P)-E_P(\lfloor(\ell-d_P)/2\rfloor)=o(Y).
~~~

Concavity, obtained by shifting each monic trial in the orthogonalization, makes every further increment $o(\tau)$. The image lattice of the individual orbit is unchanged on extension by the monic recurrence. Hence the independent gain is $u(H(V')+H(U))+o(\tau)u$.

Write $Q,Q'$ for the old and new Grams in the independent space. On passage to the quotient the log gain changes by

~~~math
                \tfrac12\ln\frac{\det(Q'^{-1}|_U)}{\det(Q^{-1}|_U)} .
~~~

This is the complementary minor identity in a basis starting with $U$. The new inverse form on $U$ is bounded above by the old form and by its pullback under the restriction of $B^{-u}$ to $U$, by the two Gram inequalities. After normalizing the old form, the determinant ratio is at most the product of the smaller of one and each squared singular value of that inverse operator. Its half logarithm is at most $-u H(U)$ by the exterior power comparison for the restriction of $B^u$ to $U$. This proves (3). For $r'$ orbits we also obtain $H(V')\le r'h+O_\epsilon(\tau)$ by summing over their cyclic spans. Thus the assumed upper bound on $\mathcal D$ relative to the number of sites persists on disjoint extension.

## Choosing the shift

Let $\zeta>0$ be arbitrarily small. After passing to a subsequence we can choose regular steps such that

~~~math
       r_i i/n\le\zeta,\qquad
       i(r_i t-H(V))-\delta_i\le\zeta i\tau .                           \tag{4}
~~~

The lower cutoff $\epsilon$ may depend on $\zeta$ and the subsequence. For this claim pass to a subsequence on which each decreasingly ranked original gap length divided by $n$ has a limit $\beta_j$, padding by zero. Since $\sum_j\beta_j\le1$, $`y(1+\#\{j:\beta_j\ge y/2\})\to0`$ as $y\downarrow0$ by cutting off a finite initial segment. Choose $b_0<1/2$ sufficiently small. For any fixed $\epsilon\in(0,b_0)$ and eventually throughout $\epsilon n\le i\le b_0 n$, we have $r_i i/n\le\zeta$. Indeed all surviving gaps had original length greater than $i$, so they are among the first $\lceil1/\epsilon\rceil$ and their limiting fractions are at least $i/(2n)$ for large $n$.

At a regular step (3) with $u=1$ and the isomorphisms above give

~~~math
                  \delta_{i+1}-\delta_i\ge r_i t-H(V)-o(\tau).
~~~

Choose $\epsilon$ sufficiently small that $\zeta\ln(b_0/\epsilon)>10/b_0$. If the second inequality in (4) always failed on these regular steps, then there

~~~math
       \frac{\delta_{i+1}}{i+1}-\frac{\delta_i}i
                   \ge\frac{\zeta\tau-o(\tau)}{i+1}.
~~~

On the $o(n)$ irregular steps monotonicity of $\delta_i$ and $0\le\delta_i\le2Y$ bound the total negative contribution by $o(\tau)$ for fixed $\epsilon$. Summation contradicts the upper bound $3\tau/b_0$ for the final ratio. This proves (4). We will use the consequence

~~~math
                   H(V)=r_i h+O_\epsilon(\tau).
~~~

The upper bound follows from the individual orbits and the lower bound from (4) and $\delta_i\le2Y$.

## The costs attached to the runs

At the selected step order the runs by decreasing length $\ell_1\ge\cdots\ge\ell_r$. Let $R_j$ be the polynomial of the cyclic module of run $j$ modulo the rational span of earlier runs. These spans are invariant since all runs are longer than $k$. The characteristic polynomial of $V$ is $\prod_j R_j$. Set $b=\lceil n\exp(-\sqrt{\ln(1/t)})\rceil$, so $k=o(b)$ and $b=o(n)$.

For every suffix of the ordered list,

~~~math
     \sum_{j\ge a} D_{R_j}(\ell_j)\le t\sum_{j\ge a}\ell_j .           \tag{5}
~~~

Indeed project $N_i$ onto the positions of the suffix. Its image has log determinant at most $t$ times the image rank by the quotient property and contraction. The saturation of this image consists exactly of the relations on the suffix in the quotient by the earlier spans, by rational linear algebra. Its log determinant is at least the sum on the left. This follows by restricting the relation lattice successively to prefixes of this suffix and projecting to the last run. At each step the projection is contained with full rank in the relations of the new run modulo the preceding spans, and coordinate projection contracts the orthogonal quotient.

Each $R_j$ divides the polynomial of its individual orbit. Hence $H_{R_j}\le h+O_\epsilon(\tau)$, and equality up to $O_\epsilon(\tau)$ follows for each term because they sum to $H(V)=rh+O_\epsilon(\tau)$. Using (5) for the whole list gives $E_{R_j}(b)=O_\epsilon(Y)$ for each $j$. Use $D_{R_j}(\ell_j)\ge \ell_j H_{R_j}+E_{R_j}(b)-d_{R_j}H_{R_j}$ in (5). Since $1/\ell_j$ is increasing, summation by parts using the suffix inequalities gives

~~~math
        \sum_j E_{R_j}(b)/\ell_j
                  \le r t-H(V)+o(\tau).                                \tag{6}
~~~

Here $\sum d_{R_j}=k$ and $\ell_j\ge\epsilon n$. This is the first set of weights needed in the proof.

## The costs attached to the gaps

Now use the order of increasing gap lengths in $U_i$, say $g_1\le\cdots\le g_{r-1}$, breaking ties arbitrarily. Start at time zero with the runs in their actual positions. Extend all runs to the right at unit speed. At time $g_j$ the two current runs separated by the indicated gap touch. We merge them into a single orbit in a quotient module. At a tie process each touching pair in the prescribed order with no time increase.

If the left run starts with column $v$ and now has length $l$, and the right starts with column $w$, quotient by the cyclic span of

~~~math
                             w-B^l v .
~~~

Let $K_j$ be the polynomial of this cyclic span, allowing $K_j=1$. The current map to the residue module modulo $G$ factors through the quotient since the columns compared have the same position. Thus the remaining columns still map to their prescribed powers and the two runs form one orbit. After $a$ mergers denote the current module by $V_a$, starting with $V_0=V$. After the last merger there is one orbit. Its polynomial divides every relation of $N_i$, since all original columns still occur at their original positions. It therefore divides $G$, and the map onto residues modulo $G$ forces equality. We have the identities

~~~math
            \prod_{j=1}^r R_j=G\prod_{j=1}^{r-1}K_j,\qquad
            H(V_a)=H(V)-\sum_{j\le a}H_{K_j}.                        \tag{7}
~~~

First we have $H_{K_j}=h+O_\epsilon(\tau)$ for every $j$. The least common multiple of the individual orbit polynomials at time zero annihilates $V$ and all subsequent subquotients. Each polynomial contains $G$ and has log measure at most $h+O_\epsilon(\tau)$ by the individual estimate in the proof of (3). Thus the least common multiple has log measure at most $h+O_\epsilon(\tau)$, giving this upper bound for each $K_j$. By (7) their log measures sum to $(r-1)h+O_\epsilon(\tau)$, so each has the required lower bound as well. In particular $H(V_a)=(r-a)h+O_\epsilon(\tau)$.

The merger decreases the log determinant by at least $E_{K_j}(b)-o(Y)$. Suppose that just before contact the $m'$ columns have $\mathcal D\le m'h+O_\epsilon(Y)$. Temporarily add the next $b$ columns of the left orbit. Their cost is at most $bh+o(Y)$ by the individual cyclic estimate in (3). Indeed in the independent direct sum only the left orbit grows, and the complementary minor correction on passing to the quotient is nonpositive by monotonicity of the inverse form. Replace these columns by their differences with the first $b$ right columns. This change can increase $\mathcal D$ by at most $k\ln 2=o(Y)$, since the elementary operations act on disjoint pairs with operator norm at most two. The differences span the removed cyclic module and contribute at least $D_{K_j}(b)$ in its saturated lattice. The other columns project to the merged list. Taking all minors using a basis of differences and a complementary basis in the quotient gives the desired lower bound for the determinant before merging. More precisely,

~~~math
        \mathcal D_{\rm before}+bh+o(Y)
           \ge\mathcal D_{\rm after}+D_{K_j}(b)
           =\mathcal D_{\rm after}+bh+E_{K_j}(b-d_{K_j})+o(Y),
~~~

using $b\tau=o(Y)$ and $d_{K_j}\le k=o(Y)$. The merged list still maps to the correct powers, so $\mathcal D_{\rm after}\ge(m'-k)h$ by the leading-position bound. Thus $E_{K_j}(b-d_{K_j})=O_\epsilon(Y)$, and the [width comparison](filling-one-gap-in-the-active-set-at-the-first-slope.md#determinants-of-lists-of-columns) from $b-d_{K_j}$ to $b$ changes this by $o(Y)$. This gives the claimed decrease.

These estimates apply successively. Initially $\mathcal D=D_i\le mt$. At each step all run lengths are at least $\epsilon n$, and extending between contacts keeps $\mathcal D\le m'h+O_\epsilon(Y)$ for the current number $m'$ of columns by (3). Each merger preserves this bound and gives $E_{K_j}(b)=O_\epsilon(Y)$. The number of steps is bounded for fixed $\epsilon$.

At time $s=g_a$ just after the first $a$ mergers, the number of columns is $m+\sum_{j\le a}g_j+(r-a)s$. Summing (3) with the costs of the mergers gives

~~~math
     \mathcal D_a\le D_i+sH(V_a)
              +\sum_{j\le a}\big(g_j H_{K_j}-E_{K_j}(b)\big)+o(Y).   \tag{8}
~~~

Each removed direction is charged for extension only through its own time of removal.

### Returning to the original width after every merger

Trim $s+i-b$ columns from the right end of **each** surviving run. Each run still has at least $b$ columns, since its length before trimming was at least $s+i+1$. Thus they still span $V_a$ by Cayley–Hamilton, since $b>k$. The lower bound of (3) shows that the trimming saves at least $(s+i-b)H(V_a)$ in log determinant.

The trimmed list ends at $n+b$ with at least $b$ sites on its last run. Drop the final $b$ sites to get a list inside $[0,n)$ with exactly $m+\sum_{j\le a}g_j-(r-a)i+(r-a-1)b$ columns. Its relations are relations at $\alpha$, since the columns still map to the corresponding powers modulo $G$. Its log kernel covolume is at least $t$ times its rank of relations by the definition of **the original first slope**. This rank is at least the shortened length minus $k$. Restoring the final $b$ sites increases log kernel covolume by at least $(b-k)h$ by the extreme-site estimate, even if the deletion reduced the dimension spanned. Thus

~~~math
 \begin{aligned}
  \mathcal D_a&\ge
       t\left(m+\sum_{j\le a}g_j-(r-a)i+(r-a-1)b-k\right)
       \\ &\qquad +(b-k)h+(s+i-b)H(V_a)
       \\ &\ge t\left(m+\sum_{j\le a}g_j-(r-a)i-k\right)
                        +(s+i)H(V_a)-o(Y).
 \end{aligned}
~~~

The last step uses $H(V_a)=(r-a)h+O_\epsilon(\tau)$, $b\tau=o(Y)$ and $k=o(Y)$. Together with (7), (8) and (4), this yields for **every** prefix

~~~math
 \begin{aligned}
     \sum_{j\le a}\big((g_j+i)(H_{K_j}-t)-E_{K_j}(b)\big)
       &\ge \delta_i-i(rt-H(V))-o(Y)
       \\ &\ge -\zeta i\tau-o(Y).
 \end{aligned}                                                        \tag{9}
~~~

Now sum by parts with the decreasing weights $1/(g_j+i)$. The first weight is at most $1/i$, and $i\ge\epsilon n$. Therefore

~~~math
       \sum_{j=1}^{r-1}\frac{E_{K_j}(b)}{g_j+i}
           \le H(V)-h-(r-1)t+\zeta\tau+o(\tau).                           \tag{10}
~~~

For a single run the sums are empty and $H(V)=h$, so the inequality still holds.

## Combining the weights

By the [angular triangle argument (12)](filling-one-gap-in-the-active-set-at-the-first-slope.md#combining-the-angular-costs) applied to (7),

~~~math
       \sqrt{E_G(n)}\le
             \sum_j\sqrt{E_{R_j}(b)}+\sum_j\sqrt{E_{K_j}(b)}
                                                  +o(\sqrt Y).      \tag{11}
~~~

We detail the uniformity here. For $P=G,R_j,K_j$ we have $d_P\le k$ and $E_P(b)=O_\epsilon(Y)$. The width comparison gives $E_G(n)=E_G(b)+o(Y)$ since $\ln(n/b)=o(\ln(b/k))$ by our choice of $b$ and (2). At width $b$ the [circle variational formula](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) supplies nonnegative densities $\nu_P$ bounded by $b+d_P$ with

~~~math
 \begin{aligned}
    -\ln|P(e^{2\pi i x})|+H_P&=V_0*\nu_P+q_P-\bar q_P,
    \\ \mathcal E(\nu_P)&=2E_P(b)+o(Y),\qquad b\bar q_P=o(Y),
 \end{aligned}
~~~

where $V_0(x)=-\ln|2\sin\pi x|$, $`\mathcal E(\rho)=\int\rho(V_0*\rho)`$, $q_P\ge0$ and $\bar q_P$ is its mean. The last estimate is the [saturated-interval bound (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). The signed combination $\rho=\nu_G+\sum\nu_{K_j}-\sum\nu_{R_j}$ has supremum norm $O_\epsilon(b)$ and $`\|V_0*\rho\|_1=o(Y/b)`$ by (7). Thus $\mathcal E(\rho)=o(Y)$. The Fourier representation of $\mathcal E$ makes its square root a seminorm, proving (11).

The sum of all the denominators in (6) and (10) is

~~~math
               \sum_j\ell_j+\sum_j(g_j+i)=n+ri\le (1+\zeta)n .
~~~

The sum of the two right sides is $(1+\zeta)\tau+o(\tau)$. Cauchy–Schwarz in (11) gives

~~~math
             E_G(n)\le (1+\zeta)n\big((1+\zeta)\tau\big)+o(Y).
~~~

The parameter $\zeta$ was arbitrary. Applying this argument on a subsequence of any proposed counterexample gives $D_G(n)\le nt+o(Y)$. Conversely the fitting multiples of $G$ are relations at $\alpha$, so $D_G(n)\ge(n-d_G)t$. This proves the first line of (1). Below $t$ the zero lattice minimizes. At and above $t$, monotonicity gives $C_a(n)\ge nt$, and the fitting multiples give $C_a(n)\le D_G(n)+a d_G$. Since $d_G=o(Y)$ this proves the second line.
