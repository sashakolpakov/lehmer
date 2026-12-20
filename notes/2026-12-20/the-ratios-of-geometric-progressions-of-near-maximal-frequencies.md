# The ratios of geometric progressions of near-maximal frequencies

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ have order at least $n$ modulo $p$. Write $S$ for the log number of distinct subset sums of the first $n$ powers of $x$. Use the set of frequencies

~~~math
      A=\left\{\xi\in\mathbb F_p:
              \left|\sum_{i=0}^{n-1}e_p(\xi x^i)\right|\ge n-1\right\},
          \qquad e_p(u)=\exp(2\pi\mathrm i u/p).
~~~

How many different ratios $a$ occur in geometric progressions of length $k$ in $A$? Let

~~~math
       R_k=\{a\in\mathbb F_p^\times:\text{some }\xi\ne0
                           \text{ has }\xi a^j\in A\ (0\le j\lt k)\}.
~~~

Repetitions are allowed. The common starting point can depend on $a$. This differs from [testing powers of the frequency itself](../2026-12-13/simultaneous-outer-eigenvalues-at-powers-of-one-primitive-frequency.md). It lets us use the additive structure of the starting points as well as the geometric progression.

## The transition at the field size

* For every fixed $k$ and $\epsilon>0$ there is a $\delta>0$ such that $kS\ge\ln p+\epsilon n$ implies $|R_k|\le p^{1-\delta}$ at all sufficiently large eligible inputs. There is also a version for growing $k$ below.
* If uniform exponential growth fails, there are inputs with $S\to\infty$, $S=o(n)$ on which the following holds for **every** sequence of lengths with $kS/\ln p\to\alpha$ a positive finite constant. For $\alpha<1$, every nonzero ratio belongs to $R_k$. For $\alpha>1$,

~~~math
       \boxed{\displaystyle
       |R_k|\le p^{\Theta(\alpha)+o(1)},\qquad
       \Theta(\alpha)=
         \begin{cases}
           (1+\sqrt{\alpha(2-\alpha)})/2,&1<\alpha\le2,
           \\ (\alpha-1-\sqrt{\alpha(\alpha-2)})/2,&\alpha\ge2 .
         \end{cases}}                                                \tag{1}
~~~

In fact let $N_a$ count the nonzero starts, with $k$ as above and $a\ne0$. On these same inputs,

~~~math
 \boxed{\displaystyle
      \frac{\ln\sum_a N_a^q}{\ln p}=
      \begin{cases}
          \max(q,1+q(1-\alpha))+o(1), & 0<\alpha<1,\quad q>0,
          \\ q+o(1), & \alpha=1,\quad q\ge1,
          \\ q+o(1), & \alpha>1,\quad q\ge\Theta(\alpha).
      \end{cases}}
~~~

Here $q$ is fixed. The same moment exponents hold when restricted to ratios of order at least $k$, so the progressions can be required to have distinct entries. Indeed the excluded ratios number at most $k^2=p^{o(1)}$, and the lower bound above the transition already holds at $a=x$. In particular the number of ratios with at least $p^\nu$ starts is at most $p^{(1-\nu)\Theta(\alpha)+o(1)}$ for $\alpha>1$, and at most $p^{(1-\nu)/\alpha+o(1)}$ for $0<\alpha\le1$, by taking $q=\Theta(\alpha)$ and $q=1/\alpha$ respectively.

For example the upper exponent at $\alpha=3$ is $1-\sqrt3/2$. It tends to zero as $\alpha$ grows. Thus on these inputs the first length for which even one ratio is missing is asymptotic to $\ln p/S$. So is the first length for which half the ratios are missing. We make no claim of sharpness of the upper exponent in (1).

In particular, it would suffice for uniform growth to prove that for one fixed $k$, at every sufficiently large eligible input **one ratio is missing**. In the reverse direction uniform growth leaves only a polynomially small proportion of ratios by taking $k$ large enough in the first assertion. The arguments below do not use the real pressure limit.

## A finite bound at every prime

Choose $1\le l\le n$ and put $m=n-l+1$. Let $S_m$ denote the log binary support on the first $m$ positions. Suppose $d\ge1$ of the first $l$ powers are dissociated, meaning all their binary sums are distinct. For every $k\ge1$, $\sigma>0$ and integer $0\le b\le d$,

~~~math
     \boxed{\displaystyle
      |R_k|\le \frac{p}{\binom db}\exp(\pi^2 \sigma^2 b k/4)
         \left(p\exp(-k S_m+km/(8\sigma^2))+k\right).}                \tag{2}
~~~

Take integer digits with probability proportional to $\exp(-y^2/(2\sigma^2))$. Their characteristic function in turns satisfies

~~~math
       \phi(t)=
       \frac{\sum_{h\in\mathbb Z}\exp(-2\pi^2\sigma^2(h+t)^2)}
            {\sum_{h\in\mathbb Z}\exp(-2\pi^2\sigma^2 h^2)}
                 \ge\exp(-2\pi^2\sigma^2 t^2)
~~~

by periodizing the Gaussian and pairing terms with opposite indices. In particular all values are positive.

For independent such digits $Y_i$, the probability $Q$ that $\sum_{i<m}x^i Y_i=0$ is at most $\exp(-S_m+m/(8\sigma^2))$. Indeed choose one binary word $e$ per subset sum. Translate the set of returning integer vectors by each $e-\tfrac12\mathbf1$. The translated sets are disjoint on the common half-integer lattice by the choice of representatives. Each has Gaussian mass at least $Q\exp(-m/(8\sigma^2))$ with the original normalization, by pairing each vector with its negative before translating. The total mass of the half-integer lattice is at most one by the Gaussian Fourier series with positive coefficients.

For a ratio $a$ take independent digits of the same law in

~~~math
    V_a=\sum_{j\lt k}a^j\sum_{i\lt m}x^i Y_{ij},
                         \qquad Q_a=\Pr(V_a=0).
~~~

The polynomial in $a$ vanishes identically with probability $Q^k$. Otherwise it has at most $k-1$ roots. Thus

~~~math
                \sum_{a\ne0}Q_a\le p\exp(-k S_m+km/(8\sigma^2))+k.     \tag{3}
~~~

Fix $a\in R_k$ and a witnessing $\xi$. Write $\theta_j$ for the direction of the exponential sum at $\xi a^j$ in turns. Choose centered representatives $v_{js}\equiv \xi a^j x^s/p-\theta_j$ modulo one. For each $j<k$,

~~~math
                       \sum_{s=0}^{n-1}v_{js}^2\le1/8.              \tag{4}
~~~

Indeed the sum of squared distances of the $n$ circle points to the direction of their sum is at most two, and each chord is at least four times the absolute centered turn.

Let $I$ be the dissociated positions. Take a uniform $b$-subset $J$ of $I$ and put $U=\sum_{t\in J}x^t$. All $\binom db$ values are distinct. For each $i,j$ define

~~~math
     q_{ij}=b\theta_j+(b/d)\sum_{t\in I}v_{j,i+t},
     \qquad
     w_{ij}=\sum_{t\in I}(\mathbf1_J(t)-b/d)v_{j,i+t}.
~~~

Weight each outcome defining $V_a$ by the phase $\exp(-2\pi\mathrm i\sum_{i,j}q_{ij}Y_{ij})$ and project to the sum. This gives a complex measure $\nu$ independent of $J$, with $|\nu(y)|\le\Pr(V_a=y)$. All its Fourier values are positive, since

~~~math
     \widehat\nu(z)=\sum_y\nu(y)e_p(zy)=
             \prod_{i,j}\phi(za^jx^i/p-q_{ij}),\qquad
     \widehat\nu(\xi U)=\prod_{i,j}\phi(w_{ij}).
~~~

The variance formula for sampling without replacement gives $\mathbb E_J w_{ij}^2\le(b/d)\sum_{t\in I}v_{j,i+t}^2$, also valid at $d=1$. By (4) the sum of these expectations over $i,j$ is at most $bk/8$. Thus by positivity, orthogonality and Jensen,

~~~math
        pQ_a\ge p\nu(0)
           =\sum_z\widehat\nu(z)
           \ge\binom db\mathbb E_J\widehat\nu(\xi U)
           \ge\binom db\exp(-\pi^2\sigma^2 bk/4).
~~~

Summing proves (2).

### How long a progression does the bound exclude?

For fixed $\eta>0$, suppose $k S\ge(1+\eta)\ln p$. Choose

~~~math
     l=\left\lceil\frac{\eta\ln p}{2k\ln2}\right\rceil,\quad
     \sigma^2=\frac{kn}{4\eta\ln p},\quad
     b=\left\lfloor d\exp(-1-\pi^2\sigma^2 k/4)\right\rfloor .
~~~

Then $l\le n$ since $S\le\ln p$. Also $S_m\ge S-(l-1)\ln2$, so (2) gives $|R_k|\le p(k+1)e^{-b}$ using $\binom db\ge(d/b)^b$ when $b>0$.

One can take $d\gg_\eta n/(k^2\ln(2k))$ when $k\le\sqrt{\ln n}$ and $n$ is large. Indeed the first $l$ positions have log support at least $S/\lceil n/l\rceil\gg_\eta n/k^2$ by concatenation. Choose the lexicographically first word at each sum. A shattered set must be dissociated since otherwise a nonfirst partial representative could be replaced by an earlier one. Thus a maximum dissociated size $d$ satisfies $d\ln(e l/d)\gg_\eta n/k^2$ by the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support), giving the claim since $l\ll_\eta n/k$.

This proves the fixed-length assertion and gives $|R_k|/p\le\exp(-n^{1-o(1)})$ whenever $k=o(\sqrt{\ln n})$ and $kS\ge(1+\eta)\ln p$.

### The first moment with no dissociativity input

Take $m=n-1$. For each $a$, the Fourier value of the untwisted sum at $(x-1)\xi$ is at least $\exp(-\pi^2\sigma^2 k)$ for every witnessing $\xi$. Indeed the first differences of $v_{js}$ give these phases modulo one and their squared sum per row is at most $1/2$ by (4). These frequencies are distinct. By positivity and (3), taking $\sigma^2=\sqrt n$ gives at every prime

~~~math
          \sum_a N_a
             \le p\exp(O(k\sqrt n))\big(p\exp(-k S)+k\big)
~~~

since $S_m\ge S-\ln2$.

## Choosing long reductions and proving the lower side

Under failure of growth use the [small-support lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) to obtain nontorsion units $\beta$ with $H=\ln M(\beta)\to0$. At each fixed unit choose a prime $p$ as large as needed with a root $x$ of its minimal polynomial $P$. Such primes exist by taking prime factors of polynomial values at multiples of any finite product of primes, since $P(0)=\pm1$. Avoid primes dividing the discriminant. The order condition follows from $`\ln p\le d\ln2+H\mathop{\mathrm{ord}}_p(x)`$ by the norm of $`\beta^{\mathop{\mathrm{ord}}_p(x)}-1`$, where now $d=\deg P$.

Write $M=nH$ and $L=(\ln p)/M\sim(\ln2)/H$. Choose the reductions long enough that $M\to\infty$, $d\ln n=o(M)$ and $S\sim M$. For the last comparison the embedding box bound gives $S\le M+d\ln(6n)$, and binary equalities lift by the norm bound $n^d e^{nH}<p$ for a nonzero difference. The [truncated Gaussian estimate (2)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) at the unit gives $S\ge n\Phi_{\pi^2/2}(H)\sim M$, using [the Gram increment and its error](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment). We may absorb any fixed constants depending on $P$ and $k$ before going to the next unit. More precisely require the errors below to be $o(\ln p)$ uniformly over all $1\le k\le H^{-2}$, a finite range at each unit and eventually containing every length in (1).

For any $a$ consider the normalized phases $\xi a^j x^i/p$ in turns, $i<n$, $j<k$. Use the product over these sites of $\cos^{2t}(\pi \xi a^j x^i/p)$ with $t=n^3$. Its average over $\xi$ is the collision probability of the corresponding sum with independent binomial digits of order $t$. A single row has support of size at most $\exp(M+O(d\ln n))$ by covering the embedding boxes by cells of diameter below one at each embedding. Distinct native sums differ at some embedding by at least one, by the integral norm. Thus the product average is at least $\exp(-kM-O(kd\ln n))$. If one row has modulus of the exponential sum below $n-1$, its sum of squared sines is at least $1/2$, so the product is at most $e^{-t/2}$. For $k/L\to\alpha<1$ this leaves at least $p^{1-\alpha+o(1)}$ nonzero choices of $\xi$ for every $a$.

Take $n$ so large at each unit that $k=o(\sqrt n)$ throughout the chosen range. The first moment above is at most $p^{\max(1,2-\alpha)+o(1)}$. Thus concavity and the lower bound just proved give the stated moments for $\alpha<1$ and $0<q\le1$. Also $N_x\ge p^{1-o(1)}$ throughout this range. In the product argument take one row of length $n+k-1$, which costs at most $(n+k-1)H+O(d\ln n)=o(\ln p)$ in the log support. If any of its $k$ overlapping windows of length $n$ fails the cutoff then the squared sines already sum to at least $1/2$. The ratio $x$ has order at least $n$, so its progression has no repetitions. This gives the result for all $q\ge1$ when $\alpha\ge1$ by $N_a\le p$. It also gives the lower exponent $q$ below the transition, complementing the lower exponent $1+q(1-\alpha)$ from all ratios. We next handle $q>1$ below the transition and $\Theta(\alpha)\le q<1$ above it.

## One denominator for the whole Hankel matrix

Work first at fixed $P,k$, with $H<1/2$ and $n$ sufficiently large depending on $P,k$. Let $K=\mathbb Q(\beta)$, $\mathcal O$ its ring of integers and $\mathfrak p$ the prime ideal of residue size $p$ corresponding to $x$. Since the discriminant of $P$ is prime to $p$, the order $\mathbb Z[\beta]$ has index prime to $p$ and reduction extends to $\mathcal O$ by clearing that index.

For a witness $\xi$ at $a\in R_k$, the [exact real solution on one window](constructing-small-prime-frequencies-at-the-hankel-determinant-threshold.md#forcing-an-exact-real-solution) gives $b_j\in K$ such that the first differences of the rotated turns of row $j$ are

~~~math
                 \mathop{\mathrm{Tr}}(b_j\beta^i)
                   \equiv\omega a^j x^i/p\pmod1,\qquad i\lt n-1,
                    \qquad \omega=(x-1)\xi\ne0.
~~~

Those differences are bounded by one. Write $u_j=P'(\beta)b_j$, and let $\tilde a$ be any integer representative of $a$. We have

~~~math
 \boxed{\begin{aligned}
               u_j&\in\mathfrak p^{-1},\qquad
               u_j-\tilde a^j u_0\in\mathcal O,\qquad
               \mathop{\mathrm{ord}}_{\mathfrak p}(u_0)=-1,
               \\ |\sigma(u_j)|&\le C_P\max(1,|\sigma\beta|)^{-n}
                        \qquad\text{for each embedding }\sigma .
 \end{aligned}}                                                       \tag{5}
~~~

Indeed the trace dual of $\mathbb Z[\beta]$ equals $P'(\beta)^{-1}\mathbb Z[\beta]$. Thus $u_j-\tilde a^j u_0$ lies in that order by the first $d$ congruences. For any element $v$ in the reduction kernel of the order and any element $w$ in the order, $`\mathop{\mathrm{Tr}}(b_0 v w)`$ is integral by the congruences since $vw$ has zero residue. Thus multiplication by $u_0$ sends that kernel into the order. Extending the kernel ideal to $\mathcal O$ gives $\mathfrak p$ since the index is prime to $p$. The value $u_0$ cannot be integral at $\mathfrak p$, since otherwise it would be integral everywhere and its trace after division by $P'(\beta)$ would be integral at $p$, contradicting the congruence at $i=0$. For the archimedean bounds invert the Vandermonde matrix on the first $d$ or last $d$ consecutive differences, respectively.

Form the $s$ by $t$ Hankel matrix $B_s$ with entries $u_{i+j}$ starting at index zero, where $s+t=k+1$. Every square minor of order $b$ belongs to $\mathfrak p^{-1}$, since the matrix is an integral matrix plus one rank-one matrix with entries in $\mathfrak p^{-1}$ by (5). Thus a nonzero minor has absolute norm at least $1/p$, while its absolute norm by (5) is at most $\exp(-bM+O_{P,k}(1))$. In particular

~~~math
                        \mathop{\mathrm{rank}} B_s\le L+O_{P,k}(1/M).
                                                                         \tag{6}
~~~

If $B_s$ has full row rank, the same argument bounds the projective logarithmic height of its vector of maximal minors by

~~~math
                         h(B_s)\le\ln p-sM+O_{P,k}(1).              \tag{7}
~~~

We use unnormalized height over $K$. For a nonzero vector $v$ it is the sum over the $d$ embeddings of the log maximum absolute coordinate, minus the log norm of the fractional ideal generated by the coordinates. This is invariant under common scaling by the product formula.

Any nonzero vector $f$ in the kernel gives a nonzero polynomial modulo $\mathfrak p$ having $a$ as a root. Precisely, first scale its coefficients in $K$ to be integral at $\mathfrak p$ with minimum valuation zero. Multiply the equation from the first row by $1/u_0$ and reduce using (5). Thus each projective vector supplies at most $t-1$ ratios, whether or not the reduction loses degree.

## Counting polynomials from the kernel

Here are two elementary height estimates used in the count. Constants may depend on $K,k$, with matrices and vectors having at most $k$ rows and columns.

* A full row rank $s$ by $t$ matrix $B$ over $K$, $t>s$, has a nonzero kernel vector in $\mathcal O^t$ with every embedding of every coordinate bounded by $\exp(h(B)/(d(t-s))+O_{K,k}(1))$. In particular for matrices with $h(B)\le D$ a list of at most $\exp(tD/(t-s)+O_{K,k}(1))$ integral vectors suffices to supply one such vector per kernel.
* There are at most $\exp(tD+O_{K,k}(1))$ projective vectors of length $t$ over $K$ of height at most $D$.

To see the first estimate embed the ring of integers as a lattice of covolume $c_K$ with one complex coordinate per conjugate pair. The image $B\mathcal O^t$ has covolume $c_K^s N\mathfrak g$, where $\mathfrak g$ is the fractional ideal generated by the maximal minors. Indeed after clearing denominators the local elementary divisors give the index at each prime, and their product generates the ideal of maximal minors locally. Undoing the scaling gives the formula. The real Jacobian of the map on the orthogonal complement of its kernel is

~~~math
           \prod_\sigma \sqrt{\det(B_\sigma B_\sigma^*)},
              \qquad B_\sigma=\sigma(B),
~~~

with both embeddings of each complex pair included. Each factor is at most a constant times the maximum absolute minor by Cauchy–Binet. Thus the kernel lattice has covolume at most $\exp(h(B)+O_{K,k}(1))$, since its covolume is $c_K^t$ times this Jacobian divided by the image covolume. Apply Minkowski in real dimension $d(t-s)$ and count the possible integral vectors in the resulting box by lattice packing.

For the second estimate let $\mathfrak c$ be the fractional ideal generated by the coordinates of a representative $v$. The lattice $\mathfrak c^{-1}$ has covolume $c_K/N\mathfrak c$. Use the box of radii $C_K e^{D/d}/\max_i|\sigma(v_i)|$ at each embedding. Its volume is at least a constant times $C_K^d/N\mathfrak c$ by the height bound. Taking $C_K$ large, Minkowski supplies a nonzero scalar in this box and lattice, so its product with $v$ is integral with all embedding sizes at most $C_K e^{D/d}$. Again count the box.

## The number of starts in a subspace

For fixed $a$ and $1\le t\le k$ consider the lattice

~~~math
  \Lambda_a=\{y\in(\mathfrak p^{-1})^t:
                    y_j-\tilde a^j y_0\in\mathcal O,\ 0\le j\lt t\}.
~~~

Every consecutive length-$`t`$ row of a witness $(u_0,\ldots,u_{k-1})$ belongs to this lattice by (5). Let $W\subseteq K^t$ have dimension $R$ and be spanned by such rows, possibly from different witnesses for this $a$. Write $h(W)$ for the height of the vector of maximal minors of any basis matrix. The number of different starts with first row $(u_0,\ldots,u_{t-1})\in W$ is at most

~~~math
               \boxed{\displaystyle
                 \exp(\ln p-RM-h(W)+O_{P,k}(1)).}                    \tag{8}
~~~

Indeed the first coordinate determines the frequency by the trace congruence. The index of $W\cap\mathcal O^t$ in $W\cap\Lambda_a$ is at most $p$ by mapping the first coordinate to $\mathfrak p^{-1}/\mathcal O$. The former lattice has covolume $\exp(h(W)+O_{K,k}(1))$ in the embedded subspace. To check this use a basis matrix with integral entries. The lattice generated by its rows over $\mathcal O$ has covolume given by $c_K^R$ times the same archimedean Jacobian as above, and its index in $W\cap\mathcal O^t$ equals the norm of the ideal of maximal minors by local elementary divisors.

Choose $R$ independent spanning rows as in the hypothesis and multiply by an integral basis of $\mathcal O$. This gives $dR$ independent lattice vectors in $W\cap\Lambda_a$ with the embedding bounds (5) up to fixed factors. Their fundamental parallelepiped also fits inside a constant enlargement of that box. Within each coset of the lattice they generate, translates of the parallelepiped by points in the box have disjoint interiors and fit in another such enlargement. Its volume in the subspace is at most $\exp(-RM+O_{P,k}(1))$ by (5), as each real embedding has dimension $R$ and each conjugate pair has real dimension $2R$. Summing over cosets gives (8). In particular if there is a start then $R\le L+O_{P,k}(1/M)$.

## All moments below the transition

Suppose $k/L\to\alpha<1$. For each ratio $a$ take $W$ spanned by all length-$`k`$ rows of its witnesses. Group ratios by $R$ and $D=\lfloor h(W)\rfloor$. If $R=k$, (8) bounds each $N_a$ by $p^{1-\alpha+o(1)}$. Otherwise a nonzero kernel vector of a basis matrix gives a polynomial having $a$ as a root. By the first height estimate the log count of ratios in the group is at most

~~~math
             \min\left(\ln p,\frac{kD}{k-R}\right)+O_{P,k}(1).
~~~

Hence for any fixed $q>0$ the log contribution to $\sum_a N_a^q$ is at most

~~~math
         q(\ln p-RM-D)+\min\left(\ln p,\frac{kD}{k-R}\right)+O_{P,k,q}(1).
~~~

As a function of $D\ge0$ this is maximal at zero or at $D=(1-R/k)\ln p$. The first case gives at most $q\ln p$ up to the error. The second gives $(1+q(R/k)(1-k/L))\ln p$, bounded above by $(1+q(1-\alpha)+o(1))\ln p$. There are at most $O(k\ln p)$ groups by (8) and the chosen growth of $n$, proving the claimed upper bound.

## Splitting according to Hankel rank

Choose $1\le s\le k/2$, $t=k+1-s$, with $t/L$ bounded away from one on the high side. First count witnesses for which $B_s$ has full row rank. For each $a$ with any such witnesses let $W$ be the span of all their rows, of dimension $R\ge s$. Then $R<t$ eventually by (8). Each nonzero kernel vector of a basis matrix of $W$ supplies a polynomial having $a$ as a root, by orthogonality to the first row of any such witness. Group by $R$ and $D=\lfloor h(W)\rfloor$. The first height estimate and the root bound give

~~~math
        \ln\#\{a\text{ in this group}\}
            \le \frac{tD}{t-R}+O_{P,k}(1).
                                                                      \tag{9}
~~~

Each such $a$ contributes at most $\exp(\ln p-RM-D+O_{P,k}(1))$ starts by (8).

If $B_s$ is deficient, let $r+1$ be the least number of rows for which $B_{r+1}$ has dependent rows. Here $1\le r<s$ since $u_0\ne0$. A dependence $f=(f_0,\ldots,f_r)\ne0$ gives

~~~math
                  \sum_{i=0}^r f_i u_{i+j}=0,\qquad 0\le j\lt k-r.
~~~

Hence the coefficient rows of $X^b f(X)$ for $0\le b\le k-2r$, padded to length $k+1-r$, belong to the kernel of $B_r$. They are independent by polynomial multiplication and form a basis by dimension. The vector of maximal minors of this shift matrix is therefore proportional, up to complementary indexing and signs, to that of $B_r$ by exterior duality. Its height is at least

~~~math
                            (k+1-2r)h(f)-O_{K,k}(1).
~~~

Indeed at each finite prime normalize $f$ to be locally primitive. Its shifts are still independent after reduction, so some maximal minor is a unit. At each embedding normalize to maximum coefficient modulus one. The maximum modulus of a maximal minor is bounded below by a positive constant by compactness and independence everywhere on this normalized set. Restoring the scalars gives the stated height bound.

Choose one such projective dependence per deficient witness. All witnesses with the same $r,f$ have the same row span $W$ for $B_r$, since its kernel is specified by the shifts of $f$. Group these pairs $(a,f)$ by $r$ and $D=\lfloor h(W)\rfloor$. The second height estimate now gives

~~~math
       \ln\#\{(a,f)\text{ in this group}\}
           \le\frac{(r+1)D}{k+1-2r}+O_{P,k}(1),                    \tag{10}
~~~

since reducing $f$ at $\mathfrak p$ gives at most $r$ roots as before. Each such pair contributes at most $\exp(\ln p-rM-D+O_{P,k}(1))$ starts by (8) with row length $k+1-r$.

## Optimizing the moment bound

Let $k/L\to\alpha>1$, $s/L\to z$ with $0<z<\min(\alpha/2,\alpha-1)$. Fix $0<q\le1$. We may split contributions to a given ratio by subadditivity of the $q$-th power. The number of rank and integer height groups costs $o(\ln p)$ on the logarithmic scale by (8). Take subsequential limits $R/L\to w$ or $r/L\to w$ and $D/\ln p\to y$ in the largest contributing group. In either case $0\le w\le1$, $0\le y\le1-w$. By (8) and (9) or (10), the upper exponent of $\sum_a N_a^q$ is at most

~~~math
            q(1-w-y)+c y,\qquad
            c=\begin{cases}
                (\alpha-z)/(\alpha-z-w),&\text{full rank},
                \\ w/(\alpha-2w),&\text{deficient}.
               \end{cases}
~~~

Maximizing over $y$ bounds this by $\max(q,c(1-w))$. In the full rank case $w\ge z$, and $c(1-w)$ is decreasing in $w$ since $\alpha-z>1$. In the deficient case $w\le z$. Thus we need to bound

~~~math
      F_\alpha(z)=\frac{(\alpha-z)(1-z)}{\alpha-2z},
              \qquad
      G_\alpha(w)=\frac{w(1-w)}{\alpha-2w}.
~~~

For $1<\alpha<2$, take $z=(\alpha-\sqrt{\alpha(2-\alpha)})/2$. Then $F_\alpha(z)=\Theta(\alpha)$ and $G_\alpha$ is increasing up to $z$, with $G_\alpha(z)\le F_\alpha(z)$. At $\alpha=2$ take $z<1$ and let it increase to one. For $\alpha>2$ take $1<z<\alpha/2$. Full row rank is impossible by (6), and $G_\alpha$ attains its maximum on $[0,1]$ at $w=(\alpha-\sqrt{\alpha(\alpha-2)})/2$, giving $\Theta(\alpha)$. This proves the upper exponent $\max(q,\Theta(\alpha))$. Since $N_x\ge p^{1-o(1)}$, it gives the asserted equality for $q\ge\Theta(\alpha)$, and (1) follows by taking $q=\Theta(\alpha)$.

The transition identifies the scale a counterexample would require. The missing estimate is to force at least one absent ratio at an absolute length.
