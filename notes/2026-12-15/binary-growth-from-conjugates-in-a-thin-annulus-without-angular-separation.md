# Binary growth from conjugates in a thin annulus

Let $1<\beta\le\sqrt2$ be a real algebraic integer, let $n$ be a positive integer, and let $K_n(\beta)$ count the distinct sums of subsets of $1,\beta,\ldots,\beta^{n-1}$. Choose any conjugation-invariant list of $s$ distinct conjugates, $1\le s\le n$, in the annulus $e^{-1/n}\le|z|\le e^{1/n}$. Put $t=n/s$ and $k=\lfloor\log 2/\log\beta\rfloor$. There is an absolute constant $c>0$ such that

~~~math
             K_n(\beta)\ge\beta^n
                    \left(c\sqrt{t\min(t,k)}\right)^s .                 \tag{1}
~~~

All logarithms are natural. The constant works at every degree and for arbitrary angular spacings, including conjugates with exactly the same argument and different radii. For a Salem number of degree $d$ we may take $s=d-2$ at every $n\ge d-2$. For $n\ge k(d-2)$ the extra factor over $\beta^n$ is at least $(c\sqrt{kn/(d-2)})^{d-2}$. A previous estimate uses eigenvalues of a frame of neutral powers on the complement of one arithmetic progression. The argument below controls all selected dimensions at once. It uses a different digit progression on each of at most $s$ consecutive intervals. [Earlier estimate and the real digit covariance](../2026-12-09/how-many-neutral-directions-add-to-real-binary-growth-at-a-finite-width.md)

The same bound holds for subset sums in $\mathbb F_p$ at **every** reducing root $x$ of the minimal polynomial of $\beta$ if

~~~math
              d\log n+(n-1)\log M(\beta)<\log p,
              \qquad d=[\mathbb Q(\beta):\mathbb Q].                    \tag{2}
~~~

Indeed a difference polynomial $F$ of two words has $|F(z)|\le n\max(1,|z|)^{n-1}$ at each conjugate. If the endpoints are distinct over $\mathbb Q$, their difference has nonzero integer norm of magnitude at most the exponential of the left side. A collision at $x$ would make that norm divisible by $p$. In particular (2) covers $n=\lceil\log_2p\rceil$ for any fixed Salem source $\beta\le\sqrt2$ and all sufficiently large reducing primes. For a family of growing degrees, (1) and (2) use the individual $n,d,M$ directly. When $n/s$ tends to infinity, the added log cardinality in (1) can be sublinear in $n$. A uniform positive rate on all eligible prime multipliers remains open.

Here is a consequence for the first-drop generating function. For any Salem source $\beta\le\sqrt2$ and $\beta<\lambda<2$, write $\delta=\log(\lambda/\beta)$. Every width with $K_n(\beta)<\lambda^n$, including the first passing dyadic width, satisfies

~~~math
 \frac{n\delta}{d-2}>
       \frac12\log\!\left(\frac1\delta\min\!\left(k,\frac1\delta\right)\right)-C
~~~

with an absolute $C$. To check the starting scale, a crossing requires $n>d$ since the first $d$ powers are independent. The real sums on $n-d$ sites have gaps at most one for $1<\beta<2$. Select greedily with separation strictly greater than $(1-\beta^{-d})/(\beta-1)$. After multiplication by $\beta^d$ their translates of the first $2^d$ endpoints are disjoint. The span divided by the maximum distance between selections, allowing the last unfinished interval, gives at least $(\beta^{n-d}-1)/\beta$ selections. Together with one selection this is at least $\beta^{n-d}/(1+\beta)$. Therefore $n\delta>d(\log2-\log\beta)-\log(1+\beta)>d/10$, using $d\ge4$. With $s=d-2$ we have $t>1/(10\delta)$; substitution in (1) gives the assertion. All constants here are independent of the Salem number, its degree and the target.

In particular, let the target move with the polynomial as $\lambda_d=\beta\exp(1/\log d)$. For every fixed $a<1/2$, all sufficiently large Salem degrees and every $1<\beta\le\sqrt2$ in those degrees satisfy

~~~math
    K_m(\beta)\ge\lambda_d^m
    \qquad\text{for every integer }1\le m\le a\,d\log d\log\log d .
~~~

Indeed $\lambda_d<2$ uniformly for large $d$. The preceding inequality with $\delta=1/\log d$ forces every crossing to have $`m>(d-2)\log d\,(\tfrac12\log\log d-C)`$. Thus the ordinary-degree series counting Salem polynomials with any crossing in this early window is a polynomial. Each coefficient is finite by the bounded measure and degree. The extra $\log\log d$ is relevant even for $\beta$ bounded away from one, where using just the first $d$ independent sites and the real growth gives the starting bound of order $d\log d$. The target here depends on the source through $\beta$.

## A finite Fourier estimate for the chosen annulus

Let $a_i$ be the column of real evaluations at time $i$, using the real and imaginary parts for each nonreal pair. Normalize the columns by $v_i=(\sum_{h<n}a_ha_h^{\mathsf T})^{-1/2}a_i$. The matrix inverted here is positive definite by the first $s$ Vandermonde columns. The numbers $`L_i=\|v_i\|^2`$ are the diagonal entries of the orthogonal projector on the row space. They obey

~~~math
    L_i\le\frac{C s}{\sqrt{(i+1)(n-i)}},\qquad
    \sum_{i\lt n}L_i=s,\qquad \sum_{i\lt n}L_i\sqrt{t L_i}\le C's .         \tag{3}
~~~

The last inequality follows by summing the first to power $3/2$, splitting at the midpoint and using $\sum_{j\le n}j^{-3/4}\le4n^{1/4}$. For unit nodes the first inequality is McBee's finite-grid theorem. Here is the proof of the estimate used here, including the contribution from nodes inside the disk. [McBee, *Sharp leverage bounds for sparse Fourier sums*, finite-grid theorem and outer polynomial lemma](https://github.com/coracle-us/conjectures/blob/04442267c78c83e0ec7be1f8d4512ab30784c0f7/preprints/fourier-leverage/manuscript.pdf)

By reversing indices we can assume $j=i\le(n-1)/2$. Reversal replaces each nonzero node by its inverse and preserves the annulus condition. Put $N=n-j$, identify coefficient vectors with polynomials using Parseval's inner product on the unit circle, and let $P_N$ project onto the orthogonal complement of polynomials divisible by the node polynomial. This is the complexification of the row space on $N$ sites, since it is spanned by the vectors of conjugate node powers. If $s\ge N/4$, (3) at $i=j$ follows from $L_j\le1$. Otherwise form $v(u)=(1,e^{-iu},\ldots,e^{-i(N-1)u})$ and

~~~math
             \psi(u)=\|P_N v(u)\|^2/N,\qquad w=1-\psi .
~~~

These are nonnegative trigonometric polynomials, and $`\int\psi\,d\mu=s/N`$ for normalized circle measure $\mu$. Write $w=|B|^2$ on the circle, where $B$ is a polynomial of degree less than $N$ with no zeros in the open disk. This spectral factor is obtained by pairing reciprocal-conjugate roots of the Laurent polynomial for $w$ and taking half the multiplicity of each unit-circle root. Write $H=-\log w$. For $0\le\rho<1$ the Poisson integral $`P_\rho*H`$ equals $-\log|B(\rho e^{iu})|^2$, by the formula for each linear factor, including a boundary zero by a radial limit.

To estimate the integral of $1-|B(\rho e^{iu})|^2$, select the components $I$ of $`\{\psi>1/2\}`$ that meet $`\{\psi>3/4\}`$ and let $b_I$ be their lengths in radians. Their lengths sum to at most $4\pi s/N$. Off these arcs $H\le4\psi$. Each selected arc has $b_I\ge1/(8N)$ since $|\psi'|\le2N$ by differentiating $v$. At an arc endpoint the boundary modulus of $B$ is $1/\sqrt2$. The polynomial and its reversal give $|B(z)|\le\max(1,|z|^{N-1})$ everywhere. Cauchy's estimate gives $|B'|\le eN$ on the closed disk, so at that endpoint moved to radius $1-1/(16N)$ its modulus exceeds $1/2$. The Poisson kernel from this point is at least $c/(N b_I^2)$ on $I$. Consequently $`\int_I H\,d\mu\le C N b_I^2`$.

For $h=1-\rho$, $\rho=0$ or $1/2\le\rho<1$, the Poisson kernel at nonzero angular distance $x\le\pi$ is at most $C h/x^2$. For $H$ on an arc of length $b$ and mass $M$, integrate $`\min(1,P_\rho*(H\mathbf1_I))`$. The arc costs at most $b/(2\pi)$, and the complement costs at most $`C\int_0^\infty\min(1,hM/x^2)\,dx\le C'\sqrt{hM}`$. Use subadditivity of $\min(1,u)$, the bounds on $M$ and $\sum b_I$, and the integral of $H$ off the arcs. For $h\ge1/N$ this proves

~~~math
                  \int (1-|B(\rho e^{iu})|^2)\,d\mu
                          \le C s\sqrt{h/N}.
~~~

There exists a spectral factor $A$ with the same boundary modulus that vanishes at all the prescribed nodes. Indeed $Nw$ is the sum of the squared moduli of an orthonormal basis of the polynomial kernel. Each basis member is divisible by the node polynomial. Factor out its squared boundary modulus and take an outer spectral factor of the remaining sum of squares. Thus $A$ is obtained from $B$, up to constant phase, by inserting one Blaschke factor for each prescribed node $\lambda$ inside the open disk, reflecting the corresponding exterior zero. Both $A$ and $B$ have modulus at most one in the disk. For each flip, the added radial deficit in the integral is at most

~~~math
   \int\left(1-\left|\frac{\rho e^{iu}-\lambda}{1-\bar\lambda\rho e^{iu}}\right|^2\right)d\mu
      =\frac{(1-|\lambda|^2)(1-\rho^2)}{1-\rho^2|\lambda|^2}\le 2/n .
~~~

Finally, with $A_l$ the coefficients, put $Q(z)=\sum_{l\le j}\bar A_l z^{j-l}$. The polynomial $AQ$ lies in the kernel on $n$ sites, its $`j`$th coefficient is $`\|Q\|_2^2`$, and its norm is at most $`\|Q\|_2`$. Hence $`L_j\le\|z^j-AQ\|_2^2\le1-\sum_{l\le j}|A_l|^2`$. Multiplying by $1-\rho^{2j+2}$ bounds this by the radial deficit $1-\sum_l|A_l|^2\rho^{2l}$. Choose $\rho=1-1/(j+1)$, including zero at $j=0$. The multiplier is bounded below by $1-e^{-2}$. The resulting upper bound $Cs/\sqrt{(j+1)N}+Cs/n$ proves (3).

## Reserving real digits while retaining volume

Write $V$ for the matrix of the $v_i$. For an $s$-element index set $I$, let $p_I=|\det V_I|^2$. Cauchy–Binet gives $\sum_I p_I=1$, and under these probabilities the chance of selecting site $i$ is $L_i$ by differentiating the determinant at the identity in the column weights. Let $q=\min(k,t)$ and set $w_i=\min(1,1/(qL_i))$, using one when $L_i=0$. For $D=\sum w_i v_i v_i^{\mathsf T}$, Jensen's inequality and (3) give

~~~math
 \det D=\sum_I p_I\prod_{i\in I}w_i
       \ge \exp\left(\sum_i L_i\log w_i\right)\ge e^{-C s}.
~~~

For any prescribed constant $a>0$ one can choose an absolute $C_a$ so that the total $p_I$ mass with $|\det V_I|>(C_a/\sqrt t)^s$ is at most $e^{-as}$. Indeed Hadamard gives $t^{s/2}|\det V_I|\le\prod_{i\in I}\max(1,\sqrt{tL_i})$. Its product majorant has mean at most $C^s$ by Cauchy–Binet and the arithmetic-geometric mean of the eigenvalues, since its weighted matrix has trace $\sum_i L_i\max(1,\sqrt{tL_i})\le Cs$.

Use $v'_i=D^{-1/2}\sqrt{w_i}v_i$, whose outer products sum to the identity. On a line arrange the masses $`\|v'_i\|^2`$ in increasing site order. Split at the integers into $s$ pieces of mass one, permitting a fractional split at a site. At most $s-1$ sites are split. The sum of the apportioned outer products in each piece is a positive semidefinite $s$-by-$`s`$ matrix $C_g$ of trace one, and $\sum_g C_g=I_s$. Gurvits's mixed discriminant theorem gives

~~~math
              [z_1\cdots z_s]\det\left(\sum_g z_g C_g\right)
                          \ge s!/s^s\ge e^{-s}.
~~~

The coefficient counts nonnegative squared-determinant terms with one site assigned to each piece. For a fixed basis the sum of the fractional assignment weights is at most one, since they count disjoint possibilities when each site chooses its piece independently with its apportioned probabilities. [Gurvits, *Van der Waerden conjecture for mixed discriminants*](https://arxiv.org/abs/math/0406420)

On the consecutive unsplit sites of each piece independently choose a uniform residue modulo $k$. Let $A$ contain the positions in the chosen class after omitting the first $k$ unsplit sites of that piece, and put all other sites in $B_0$. Split sites are always in $B_0$. Given a single term of the mixed coefficient, its sites all lie in $B_0$ with probability at least $(1-1/k)^s$, since at most one residue is excluded per piece. Conditional on that event each site has probability at most $1/(k-1)$ of being in $A$. Thus the conditional expected value of $\sum_{i\in A}L_i$ is at most $s/(k-1)$. Markov's inequality leaves at least half of the expected surviving mass in choices where this sum is at most $2s/(k-1)$. Select such a choice retaining at least half the unconditional lower estimate for the surviving mass. Converting from the primed columns to the original ones multiplies the squared determinants by $\det D$ when the weights $w_i$ are retained. Remove the exceptional determinants from the previous paragraph using sufficiently large $a$. For the resulting set $\mathcal I$ of bases in $B_0$ this proves

~~~math
 \sum_{I\in\mathcal I} p_I\prod_{i\in I}w_i\ge e^{-C s},
 \quad |\det V_I|\le (C'/\sqrt t)^s,
 \quad \sum_{i\in A}L_i\le 2s/(k-1).                                 \tag{4}
~~~

The zonotope $\sum_{i\in B_0}[0,v_i]$ has a tiling with one parallelotope for each nonsingular basis. To see this, give the columns generic extra heights and project the lower facets of the lifted zonotope. For each basis there is a unique slope agreeing with the heights on that basis, with strict comparisons at all other columns. Those other comparisons fix their binary values. On the tile of $I\in\mathcal I$ keep each free coordinate within $w_i/2$ of zero or one. The total retained volume is

~~~math
        \sum_{I\in\mathcal I}|\det V_I|\prod_{i\in I}w_i
                      \ge(c\sqrt t)^s
~~~

by (4). Rounding each free coordinate independently to a bit with that mean costs expected squared Euclidean error at most $\sum_{i\in I}w_i L_i/2\le s/(2q)$. Every retained point is therefore within $\sqrt{s/(2q)}$ of a genuine binary $B_0$-sum.

## Counting the sums on the reserved sites

Write $\gamma=\beta^k\in[\sqrt2,2]$. On each nonempty piece's $m$ reserved sites, place an independent stationary greedy digit path in base $\gamma$, using its first $m$ digits in reverse order. The stationary real coordinate $X$ in $[0,1)$ has density at most an absolute constant, and the covariances of the digits at distance $h$ are at most $Ce^{-c h}$ in magnitude, uniformly for $\gamma$ in this interval. At $\gamma=2$ the fair binary path has these properties. [Proof using the renewal process for greedy digits](../2026-12-09/how-many-neutral-directions-add-to-real-binary-growth-at-a-finite-width.md#accounting-for-the-expanding-real-coordinate)

Before the factor $\beta^a$ of its starting site, the real endpoint in that piece is $\gamma^m X-T_\gamma^m X$ for $T_\gamma(x)=\gamma x-\lfloor\gamma x\rfloor$. Every real interval of bounded length has endpoint probability $O(\gamma^{-m})$. All reserved sites are at least $k$ positions apart, including across successive pieces. At a last nonempty piece starting at $a$, the entire earlier real sum divided by $\beta^a$ thus ranges over an interval of length at most $1/(1-\beta^{-k})$. For a fixed final real target the last piece must hit a bounded interval in its own scale. Independence then bounds the final atom by $C\gamma^{-m}$ times the maximum earlier atom. Induction gives a maximum atom at most $C^s\beta^{-n}$, since the guards, split sites and end fragments leave $k|A|\ge n-O(ks)$. This bound also holds when some pieces have no reserved sites.

For the corresponding normalized projected sum the trace of its covariance is at most $C\sum_{i\in A}L_i\le Cs/k$. Indeed different pieces are independent, and within each one the covariance bound and $2|v_i\cdot v_j|\le L_i+L_j$ sum to this estimate. At least half the probability therefore lies in a single ball of radius $C\sqrt{s/k}$. The atom bound supplies at least $c^s\beta^n$ distinct real sums there.

Take a maximal set of retained steering points separated by more than a sufficiently large absolute multiple of $\sqrt{s/q}$. Balls of that radius cover all retained points, and each ball has volume at most $(C/\sqrt q)^s$ by the unit-ball volume formula. There are at least $(c\sqrt{tq})^s$ centers. Round each using its tile. The sums obtained by adding the real-digit packet at one rounded center all have projected coordinates in a ball disjoint from the balls at the other centers. Distinct projected sums imply distinct native endpoints, since every coordinate is a linear function of conjugate evaluations. Within one translate the real sums distinguish the packet. Multiplication of the two counts proves (1).

## A complex expanding conjugate

For an arbitrary algebraic integer with an expanding conjugate $z$, put $b=|z|>1$ and $k'=\max(2,\lceil\log 2/\log b\rceil)$. With the same assumptions on the $s$ annular conjugates, the preceding construction gives

~~~math
             K_n(z)\ge 2^{n/k'}
                      \left(c\sqrt{t\min(t,k')}\right)^s .
~~~

Use $k'$ in the choice of pieces and residues, then take independent fair bits on the reserved sites. Their complex sums are distinct, since the largest differing power has modulus strictly greater than the sum of the smaller powers available when successive sites are spaced by at least $k'$ and $b^{k'}\ge2$. Their probability per endpoint is $2^{-|A|}\le C^s 2^{-n/k'}$, and their projected covariance trace is at most $\tfrac14\sum_{i\in A}L_i$. The remainder of the packing proof applies verbatim. This gives a bound in every signature when suitable conjugates lie in the annulus, with (2) again transferring it to reducing primes. For a unit, the sum over all conjugates of the absolute log radii equals $2\log M$, so at least $d-2n\log M$ conjugates lie in the indicated annulus.
