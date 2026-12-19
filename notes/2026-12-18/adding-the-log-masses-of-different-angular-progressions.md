# Adding the log masses of different angular progressions

Let $\alpha$ be a nontorsion algebraic unit of log Mahler measure $H\to0$. Take a conjugation-invariant list of $r$ distinct contracting conjugates

~~~math
             z_i=e^{-h_i-2\pi\mathrm i\vartheta_i},\qquad
        cH/r\le h_i\le CH/r,\qquad h=\sum_i h_i ,
~~~

where $c,C>0$ are fixed. Write $Y=\ln(1/H)$, $Q=\lceil r/H\rceil$. Assume the following two properties.

1. Each arc of length $\rho/r$ contains at most $C$ of the angles in turns, for $0<\rho\le1$ with $\ln(1/\rho)=o(Y)$.
2. In $\mathbb Z/Q\mathbb Z$, the integers $\lfloor Q\vartheta_i\rfloor$ lie in a union of a bounded number of progressions of bounded rank, **each** of cardinality at most $r\exp(o(Y))$.

Here a progression is a translate of the sums of bounded integer intervals times fixed generators. Its cardinality counts distinct outputs. There is no bound on the doubling of the union and no compatibility condition on the generators. For example the second property holds if the rounded integers are covered by a bounded number of sets of size $O(r)$ each of bounded doubling, by the [progression theorem in the integers](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#passing-from-additive-counts-to-a-progression) when using ordinary integer doubling and then reducing modulo $Q$.

With $y_j$ the angle in radians of a Haar character on $\mathbb Z[\alpha]$ at $\alpha^j$, put

~~~math
     F_n(t)=\int\exp\left(t\sum_{0\le j\lt n}\cos y_j\right),\qquad
     P_\alpha(t)=\lim_{n\to\infty}\frac1n\ln F_n(t).
~~~

**Theorem.** For the whole union,

~~~math
             \boxed{P_\alpha(h)=o(H),\qquad
               P_\alpha(t)\le(t-h)_++o(H)\quad(t\ge0).}             \tag{1}
~~~

In particular if $h/H\to1$ we obtain the [full pressure and uniform signed coefficient bounds](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) at every width. The theorem also holds for expanding lists by inversion and reversal. We prove a pressure bound here. The [typical binary mask estimate](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md) for one grid does not automatically add across the lists by this proof.

The idea is to merge progressions with small mutual sumsets. Each remaining family has its own grid. We test the same prefix against all the grids using Gaussian factors and Fourier inversion. Large mutual sumsets let us approximate the interaction with one grid using only a short list of possibilities for the other factors. The number of possibilities contributes $o(NH)$ to log probability on a prefix of length $N$. The individual grid estimates then multiply.

## Merging and a counting estimate

We can use symmetric progressions

~~~math
             P=\left\{\sum_{\nu=1}^k n_\nu b_\nu:
                     n_\nu\in\mathbb Z,\quad |n_\nu|\le L_\nu\right\},
                  \qquad L_\nu\in\mathbb Z_{\ge1}.                    \tag{2}
~~~

Indeed a translate can be treated as a generator of length one. Enlarging the intervals symmetrically increases cardinality at most by a fixed factor, by covering each enlarged interval by a bounded number of translates. Add the generator one of length one as well to take care of the rounding of opposite angles. Thus we can assign conjugate pairs to the same progression. For any integer $l\ge1$ the $l$-fold sum $lP$ has size at most $(2l+1)^k|P|$, by the same covering.

Pass to subsequences as needed. Assign disjoint lists to the progressions and discard lists of size $o(r)$, at cost $o(H)$ in (1) by the 1-Lipschitz bound for pressure. Each remaining list has size comparable with $r$, so each progression has at least a constant times $r$ elements by the arc assumption. For each pair of progressions pass to a limit of $Y^{-1}\ln(|P_i+P_j|/r)$, possibly infinite. When this limit is zero, merge them by replacing the pair by their sumset. This is again a symmetric progression of bounded rank containing both, of size at most $r\exp(o(Y))$. Iterate a bounded number of times. Write $P_1,\ldots,P_q$ for the resulting progressions, with list sizes $r_i\asymp r$ and log masses $g_i\asymp H$, and $t=\sum_i g_i=h-o(H)$. For some fixed $\beta>0$,

~~~math
                    |P_i+P_j|\ge r e^{\beta Y}\quad(i\ne j).          \tag{3}
~~~

The pair condition is empty if $q=1$. It suffices to prove $P_\alpha(t)=o(H)$ on every such extracted subsequence.

For (2) define the following set of residues for $0<u<1/10$,

~~~math
       B(P,u)=\left\{v\bmod Q:
              L_\nu\|v b_\nu/Q\|_{\mathbb R/\mathbb Z}\le u
                           \quad(1\le\nu\le k)\right\}.
~~~

We will use the lower bound

~~~math
                |B(P,u)|\ge \frac{Q}{|P|}(u/C_k)^{C_k}.             \tag{4}
~~~

To prove it, let $\eta=c_k u^2$ with a sufficiently small constant. For some $1\le l\le (C_k/u)^{C_k}$, $|(l+1)P|\le(1+\eta)|lP|$. Otherwise iterating would exceed the polynomial growth bound above. Write $E=lP$. Translation by any $a\in P$ changes $1_E$ on at most $2\eta|E|$ sites. Under the probability on dual residues proportional to $|\sum_{x\in E}e^{2\pi\mathrm i vx/Q}|^2$, Parseval gives

~~~math
                 \mathbb E|e^{2\pi\mathrm i va/Q}-1|^2\le2\eta .
~~~

Average over $a=nb_\nu$, $1\le n\le L_\nu$. The corresponding average at a frequency of distance $`x=\|v b_\nu/Q\|`$ is at least a constant times $\min(1,L_\nu^2 x^2)$. Indeed when $L_\nu x\le1$ sum squared distances on the first half of the interval, using the term itself for $L_\nu=1$. Otherwise use the geometric sum bound $1/(2x)$ on the modulus of the sum of phases. Thus the probability of $B(P,u)$ is at least $1/2$ for small enough $c_k$. Each atom is at most $|E|/Q$, proving (4).

## Choosing all the grids at a common scale

We need a common block length for the different denominators. We modify the [progression denominator argument](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#a-denominator-for-a-progression-of-angles) by using (4) in place of the volume of a progression and choosing one gap for all the lattices.

For each $P_i$ as in (2), in dimension $d=k+1$ take the lattice of

~~~math
     \left(j/Q,\ \big(L_\nu(j b_\nu/Q-p_\nu)\big)_{1\le\nu\le k}\right)
                           \quad(j\in\mathbb Z,\ p\in\mathbb Z^k).
~~~

Choose $\sigma=c'\rho$ for a sufficiently small fixed $c'>0$. Every nonzero lattice vector of norm at most $\sigma$ has $j\ne0$ and $`\|j\vartheta\|\le(k+1)\sigma`$ on its whole list, by (2) and the rounding error. Thus the list lies on $|j|$ arcs of length at most $2(k+1)\sigma/|j|$ each. Subdivision into arcs of length $\rho/r$ bounds its size by $C(|j|+2(k+1)\sigma r/\rho)$. This forces $|j|\gg r$ by the choice of $c'$, since $r_i\asymp r$.

The ball of radius $\sigma/3$ contains at least $\exp(Y-o(Y))$ points of this lattice. Indeed take $u=\sigma/(10d)$ in (4). Group the residues there, represented between zero and $Q-1$, by the values of $j/Q$ in intervals of length $u$. Subtract one representative in the largest group from the others, with the corresponding differences of nearest integers $p_\nu$. This gives the bound since $\ln(1/u)=o(Y)$ and $|P_i|\le r\exp(o(Y))$. The points have first coordinates separated by $\gg H$ by the previous paragraph applied to differences.

Write $E_l=\max(0,\ln(1/\mu_l))$ for the successive Euclidean minima $\mu_l$ of a lattice. Its first $E_1$ lies between $c''Y$ and $Y+O(1)$ for an absolute positive lower factor depending only on the fixed data. For the lower bound pack disjoint balls of radius $\mu_1/2$ about the many points just obtained. The upper bound follows from first-coordinate separation and $\ln(1/\sigma)=o(Y)$.

Take $F\to\infty$ with $F=o(Y)$ large enough that all the ball counts above are at least $\exp(Y-F)$, and $F\ge 1+\ln(1/\sigma)$. There are common numbers $F\le B=o(A)$, $A\le c''Y$ with no $E_l$ from any lattice strictly between $B$ and $A$. Indeed the bounded number of entries between $F$ and $c''Y$ leaves two successive endpoints with ratio tending to infinity, using the largest ratio. Each lattice has at least one entry at or above $A$.

For each lattice take the span $V$ of as many independent vectors of norm at most $e^{-A}$ as possible. Distinct translates of $V$ containing lattice points in the small ball are represented by points at distance at least $e^{-B}$, by the gap in the minima. Thus there are at most $\exp(O_d(1+B))$ such translates. If $c_V$ is the length of the projection of the first coordinate vector onto $V$, each translate gives first coordinates in an interval of length at most $2c_V$. The separation gives

~~~math
               \exp(Y-F-O_d(1+B))\le1+O(c_V/H),
               \qquad \ln(1/c_V)=O_d(1+B)=o(A).
~~~

Rescale the projected vector to have first coordinate $e^{-A/2}$ and norm $e^{-A/2}/c_V$. Round its coefficients in the short basis to integers at error at most $d e^{-A}$. If the first coordinate of the resulting lattice vector is $m_i/Q$ then $m_i>0$ and

~~~math
       m_i/Q\sim e^{-A/2},\qquad
       \max_{\vartheta\ {\rm in\ list}\ i}\|m_i\vartheta\|
                                  \le e^{-A/2+o(A)}.
~~~

For each list use the nearest grid residues modulo $m_i$. Each grid cell has bounded occupancy, since the error in turns is $Q^{-1}e^{o(A)}=o(\rho/r)$. In the [angular grid notation](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md) this gives

~~~math
 z_{i,l}=e^{-2\pi\mathrm i k_{i,l}/m_i}
              e^{-(a_{i,l}+\mathrm i w_{i,l})g_i/r_i},\qquad
 a_{i,l}\asymp1,\quad
 \Delta_i=m_i g_i/r_i\asymp e^{-A/2},\qquad
             \max_{i,l}\ln(2+|w_{i,l}|)=o(A).
~~~

The grid choices respect conjugation. Choose a common integer $D\to\infty$ with $D=o(A)$ and $\max_{i,l}\ln(2+|w_{i,l}|)=o(D)$. Set

~~~math
                N=DQ,\qquad D_i=N g_i/r_i\asymp D.
~~~

## A Gaussian integral on each grid

For the $`i`$th list use the [real grid coordinates](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points). Write $A_i$ for the matrix on the real space of dimension $r_i$ and $u_{i,b}$ for the unit vector attached to residue $b\bmod m_i$. The contribution at site $j$ transported to time $D_i$ is the column

~~~math
      v_{i,j}= A_i^{-1} e^{(D_i-jg_i/r_i)A_i} u_{i,j\bmod m_i},
                           \qquad j\ge0 .
~~~

These coordinates are linear transformations of the conjugate readings, so every signed return at the unit gives zero in each list. We recall a few bounds from the cited construction. Uniformly for $s\ge0$,

~~~math
 \|A_i^{-1}\|\ll1,\quad \ln(2+\|A_i\|)=o(D),\qquad
       \|e^{s A_i}\|\le e^{C' s},\qquad
       \|e^{-s A_i}\|\le C'e^{-c's}
~~~

with fixed positive constants. In the complexification, $A_i$ is block diagonal over occupied residues $b'$ of the grid. In each such block the dependence of $u_{i,b}$ on $b$ is a scalar factor $e^{-2\pi\mathrm i b'b/m_i}$. The squared norm of its component is $\sum_{l:k_{i,l}=b'\bmod m_i}a_{i,l}/r_i\ll1/r_i$ by the rank-one frame identity there.

Take independent centered real Gaussian vectors $G_i$ of covariance $D^{-2}I$ in these spaces and write

~~~math
       f_i(j)=e^{\mathrm i\langle G_i,v_{i,j}\rangle},\qquad 0\le j\lt N .
~~~

We claim

~~~math
   Z_i=\mathbb E_{G_i}\exp\left(g_i\sum_{j\lt N}\Re f_i(j)\right)
                                      \le\exp(o(NH)).                  \tag{5}
~~~

For this, take an independent Poisson count of mean $g_i$ at each site, with fair signs for the points, and let $X_j$ be the signed count. Expansion and Gaussian integration give

~~~math
         Z_i=e^{Ng_i}\mathbb E\exp\left(-\frac1{2D^2}
                                 \left\|\sum_{j\lt N}X_jv_{i,j}\right\|^2\right).
~~~

Outside the ball of radius $D^3\sqrt{r_i}$ the total contribution is negligible. The probability of the ball is at most $\exp(-Ng_i+o(NH))$ by the single-block argument in the [grid volume proof](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#the-box-containing-one-block). We give the exact parameter and boundary details.

Shorten the block to the largest multiple $N'$ of $m_i K$ at most $N$, for $K=\lfloor\sqrt{D_i}\rfloor$. Then $D'_i=N' g_i/r_i$ differs from $D_i$ by at most $K\Delta_i=o(1)$. Freeze the omitted sites and multiply by $e^{-(D_i-D'_i)A_i}$, a contraction. This leaves a translated ball of the same radius as an upper test at time $D'_i$. The block proof works with chunk length $T=D'_i/K$ since $\ln D'_i=o(T)$, $T=o(D'_i)$, $`\ln(2+\|A_i\|)=o(D'_i)`$ and $\Delta_i e^{C'D'_i}$ decays exponentially in $D'_i$. In detail the count and column deletion bounds give bad probability at most $e^{-3r_iD'_i}$. The choices of frozen lists have integrated mass $\exp(o(r_iD'_i))$. The polynomial approximation and jitter of the other events cost $o(\sqrt{r_i})$ in radius, so the test (8) there has $\ln W=o(D'_i)$ uniformly in the frozen list and center. The [selected-time integral (12)](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#integrating-the-selected-times) gives $\exp(-r_iD'_i+o(r_iD'_i))$ for this test under the original law on the other events in the list integral. The argument requires no hypothesis about later blocks since the center is fixed after freezing. This proves the ball bound and (5).

For any deterministic complex coefficients $|b_j|\le1$ one also has

~~~math
          \mathbb E_{G_i}\exp\left(g_i\sum_{j\lt N}\Re(b_j f_i(j))\right)
                                                        \le Z_i.      \tag{6}
~~~

Expand each exponential into powers of $b_j f_i(j)$ and their conjugates. Taking expectations of products of the phases gives nonnegative real numbers by the Gaussian characteristic function. Taking absolute values term by term and bounding all coefficients by one proves (6).

## Approximating the phase vectors

Write $\mathbb E_j$ for average over $[0,N)$ and use the corresponding normalized norms. For $`\|G_i\|\le\sqrt{r_i}`$, we approximate $f_i$ in $L^1$ to error $o(1)$ by a function $F_i$ of modulus one constant on the cells of a deterministic partition $\mathcal P_i$. The partitions will satisfy

~~~math
 \begin{aligned}
      |\mathcal P_i|&\le r e^{o(Y)},
      \\ \frac{|U\cap V|}{N}&\ll \frac{e^{-\beta Y}}r
          \qquad (U\in\mathcal P_i,\ V\in\mathcal P_{i'},\ i\ne i').
 \end{aligned}                                                      \tag{7}
~~~

To construct them, fix one $i$. Choose one member for each occupied grid residue, indexed by $b'$, and take its rounded integer $a_{b'}\bmod Q$ in $P_i$. These rounded integers are distinct because $m_i/Q\to0$ and the errors of the multiples tend to zero. The phase angle before exponentiation can be written as

~~~math
      \langle G_i,v_{i,j}\rangle
             =\sum_{b'} c_{b'}(j/N)e^{-2\pi\mathrm i a_{b'}j/Q},
      \qquad
      \sup_{0\le u\le1}\big(\|c(u)\|_2+\|c'(u)\|_2\big)\le e^{O(D)},   \tag{8}
~~~

where these coefficient norms are ordinary Euclidean norms. Indeed split into residue blocks as described above. The matrix factor $A_i^{-1}e^{(1-u)D_i A_i}$ and its derivative have norms at most $e^{O(D)}$. The factor from $u_{i,0}$ on each block has norm $O(1/\sqrt{r_i})$, cancelling the bound on the total norm of $G_i$ after summing squares. The replacement of $b'/m_i$ by $a_{b'}/Q$ introduces in $c_{b'}(u)$ a phase with derivative of magnitude at most $`2\pi N\|b'/m_i-a_{b'}/Q\|\le D e^{o(D)}`$ by the bound on $w_{i,l}$. This proves (8).

Use a small $`\tau=e^{-C_*D}`$ with a sufficiently large fixed $`C_*`$. Group the sites so that within one cell the time fractions $j/N$ differ by at most $\tau$ and the residue differences belong to $B(P_i,\tau)$. More explicitly, take a maximal collection of disjoint translates of $B(P_i,\tau/4)$ in $\mathbb Z/Q\mathbb Z$. Every residue is within $B(P_i,\tau/2)$ of some center, by maximality. Assign to one such center and subdivide by time intervals of length at most $\tau$ using $\lceil1/\tau\rceil$ intervals. This gives the first bound in (7) by (4).

For the second bound, the differences between any two members of an intersection satisfy

~~~math
       \|(j-j')x/Q\|\le O_k(\tau)\qquad(x\in P_i+P_{i'}).
~~~

Thus for fixed $j'$ in that intersection the character sum on $P_i+P_{i'}$ has magnitude at least half the cardinality at every such difference. Parseval implies that the fraction of residues giving this is at most $4/|P_i+P_{i'}|$. Each residue occurs exactly $D$ times in the full interval. Use (3).

We verify the approximation without multiplying the error by the number of frequencies. Choose one representative site $j_0$ per cell and put $F_i(j)=f_i(j_0)$ in that cell. The functions $e^{-2\pi\mathrm i a_{b'}j/Q}$ are orthonormal under $\mathbb E_j$. Thus for any fixed multipliers $|\lambda_{b'}|\le1$,

~~~math
     \left\|\sum_{b'}\lambda_{b'}c_{b'}(j/N)e^{-2\pi\mathrm i a_{b'}j/Q}
                         \right\|_2\le e^{O(D)}.
~~~

Indeed integrate from zero to $j/N$ using (8), moving the norm inside the integral and dropping the time cutoff for the upper bound at each integration point.

For each $a_{b'}$ fix a representation (2) with coefficients $n_{b',\nu}$. Replacing $j$ by $j_0$ in the characters alone multiplies each by

~~~math
            \exp\left(2\pi\mathrm i
                   \sum_\nu \frac{n_{b',\nu}}{L_\nu}\delta_\nu(j)\right)
       \qquad\text{with }|\delta_\nu(j)|\le\tau.
~~~

Here the $\delta_\nu$ are the scaled representatives of the phase differences for the generators. Expanding the exponential gives the preceding multiplier bound at each monomial, now multiplied by the appropriate power of $\tau$. The total $L^2$ change is at most $e^{O(D)}(e^{2\pi k\tau}-1)$.

Changing $c(j/N)$ to $c(j_0/N)$ as well costs at most $`e^{O(D)}\sqrt{2\tau+2/N}\,e^{2\pi k\tau}`$ in $L^1$. To see this integrate $c'(u)$ between the two times and use the same expansion for the characters at $j_0$. For fixed $u$, the indicator of being between the times is supported on a fraction at most $2\tau+2/N$ of the sites. Apply Cauchy–Schwarz and orthogonality to each monomial. Since $D=o(Y)$, choosing $`C_*`$ large enough makes both errors $o(1)$. Exponentiation of the real angles is 1-Lipschitz, giving the claimed approximation.

## A short list for each interaction

The next argument only uses (7). For a fixed $i$ and arbitrary functions $F_l$ of modulus at most one on their respective partitions define

~~~math
      G(U)=\frac1{|U|}\sum_{j\in U}\prod_{l\ne i}F_l(j)
                             \qquad (U\in\mathcal P_i).
~~~

There is a predetermined set $\mathcal L_i$ of at most $\exp(o(r))$ functions constant on $\mathcal P_i$, all of modulus at most one, such that every such $G$ is within $o(1)$ in normalized $L^1$ of some member. For $q=1$ use just the constant one.

For $q\ge2$ round each $F_l$, $l\ne i$, to a mesh in the unit disk of precision $1/Y$ and cardinality $O(Y^2)$. This costs $O_q(1/Y)$ in the average. For each of those partitions retain each cell independently with probability $p=e^{-\beta Y/(2q)}$. Multiply its rounded value by $1/p$ on retention and by zero otherwise. Let $\widetilde G(U)$ be the new average of the products. It is unbiased for the rounded average $G_0(U)$. Products at two sites have zero covariance unless the sites agree on a cell of at least one other partition. Their absolute covariance is at most $2p^{-(q-1)}$ by independence of the retention decisions across lists. Hence

~~~math
 \begin{aligned}
   \mathbb E\sum_{U\in\mathcal P_i}\frac{|U|}N
                   |\widetilde G(U)-G_0(U)|^2
     &\le 2p^{-(q-1)}\sum_{l\ne i}\sum_{U\in\mathcal P_i}
           \frac{\sum_{V\in\mathcal P_l}|U\cap V|^2}{N|U|}
     \\ &\ll_q p^{-(q-1)}|\mathcal P_i| e^{-\beta Y}/r=o(1).
 \end{aligned}
~~~

In the second line use (7) on one factor and sum the other over $V$. With positive probability the error is $o(1)$ and the number of retained cells is at most twice its expectation. If $m$ is the total number of other cells, at most $2pm$ labels and rounded values suffice. Their log count is $O(pm(1+\ln(1/p)+\ln Y))=o(r)$, by the binomial sum bound (if $2pm<1$ there is only the empty choice). Form the list from these data, projecting the computed averages back onto the closed unit disk. This cannot increase their distances to $G_0$. The asserted $L^1$ approximation follows from the mean square bound.

On the event $`\|G_i\|\le\sqrt{r_i}`$ for all Gaussian vectors, we thus have, for **each** $i$, some $b_i\in\mathcal L_i$ with

~~~math
     \mathbb E_j \Re\prod_{l=1}^q f_l(j)
                \le \mathbb E_j\Re(b_i(j)f_i(j))+o(1),               \tag{9}
~~~

uniformly. Indeed use the cell approximations first, average all other factors on the cells of $\mathcal P_i$, use the list, then restore $f_i$. Multiply (9) by $Ng_i$, sum over $i$ and exponentiate. Bound the maximum over choices of $b_i$ by their sum. Independence of the Gaussian vectors and (6) give

~~~math
   \mathbb E_{\boldsymbol G}
           \exp\left(t\sum_{j\lt N}\Re\prod_i f_i(j)\right)
                               \le \exp(o(NH)).                      \tag{10}
~~~

Here the number of choices is $\exp(o(r))$ and (5) bounds the product of the integrals. We have included the exceptional Gaussian vectors, whose probability is at most $\exp(-c' rD^2)$ by the square exponential moment since $r_i\asymp r$. Their contribution is negligible even at the trivial upper bound $\exp(tN)$.

## The prefix conditioned on a return

Take an independent signed Poisson process of rate $t$ on $[0,n)$ for $n>N$. Write $X_j$ for its signed counts, $\mathbb Q_N$ for the prefix law and $\mathbb P$ for the full law conditioned on $\sum_{j<n} X_j\alpha^j=0$. Let $\mathbb P_N$ denote the resulting prefix marginal. Define

~~~math
        W(X)=\frac1{2D^2}\sum_i\left\|\sum_{j\lt N} X_jv_{i,j}\right\|^2 .
~~~

Expanding the Poisson process and integrating the Gaussians in (10) gives

~~~math
                  \mathbb E_{\mathbb Q_N}e^{-W}
                                      \le e^{-Nt+o(NH)}.             \tag{11}
~~~

On a return each inner sum in $W$ is the negative of the sum from $N$ through $n-1$. The [signed covariance identity (9)](adding-the-pressure-bounds-for-grid-and-diffuse-conjugates.md#the-law-of-a-prefix-conditioned-on-a-return) gives $`\mathbb E_{\mathbb P}XX^*\preceq tI`$. Indeed insertion of $e^{s_jX_j}$ shifts the character angle to $y_j-\mathrm i s_j$ in the Poisson expansion. Differentiating twice gives a diagonal term at most $tI$ minus the positive semidefinite matrix of sine products times $t^2$. Thus the decay of the grid coordinates yields

~~~math
   \mathbb E_{\mathbb P_N}W\le\frac{t}{2D^2}\sum_i\sum_{j\ge N}\|v_{i,j}\|^2
           \ll\frac{t}{D^2}\sum_i r_i/g_i=O(r/D^2)=o(NH).
~~~

Comparing $\mathbb P_N$ with the probability proportional to $e^{-W}d\mathbb Q_N$ and using nonnegativity of relative entropy gives

~~~math
       D_{\rm KL}(\mathbb P_N\Vert\mathbb Q_N)
         \ge-\ln\mathbb E_{\mathbb Q_N}e^{-W}-\mathbb E_{\mathbb P_N} W
         \ge Nt-o(NH).
~~~

On the other hand the conditional density is bounded by $e^{Nt} F_{n-N}(t)/F_n(t)$. Indeed the required tail target has probability at most the zero-target probability by Fourier inversion, and translation of the index multiplies by a unit. Comparing the upper and lower bounds gives $\ln F_n(t)-\ln F_{n-N}(t)\le o(NH)$ with error uniform in $n>N$. Iterate at the fixed unit and take the width limit. This gives $P_\alpha(t)=o(H)$, as needed in (1).

The proof uses comparable rates to test every list on the same prefix. The partitions also use bounded rank and the arc occupancy assumption. No general estimate here deals with components separated by arbitrary ratios of their rates, a remaining set of angles lacking progression structure, or clusters of unbounded occupancy.
