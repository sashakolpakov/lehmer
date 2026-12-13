# How the spectrum of the ordinary count changes under dilation and inversion

Fix a nontorsion algebraic unit $y$ of degree $d$ and small positive $H=\ln M(y)$. At a reducing prime $p$ write $x$ for its reduction and $n=\lfloor\log_2p\rfloor$. The Fourier intensity of the ordinary fair binary word and its probability law on the additive frequencies are
```math
 F(h)=\prod_{i=0}^{n-1}\cos^2(\pi h x^i/p),\qquad
 \rho=p^{-1}\sum_h F(h),\qquad \nu(h)=F(h)/(p\rho).
```
Extend $\nu$ by mass zero at infinity. For two probability laws write $O(P,Q)=\sum\min(P,Q)$ for their overlap and $B(P,Q)=\sum\sqrt{PQ}$ for their Hellinger affinity. Let $K$ stand for either $O$ or $B$. There are absolute constants $c,C>0$ such that with $A=C H e^{-c/H}$ the following hold.

* Fix $0<\eta<1/2-H/\ln2$. On a positive-density family of completely split primes, simultaneously for every $0\le j\le p^\eta$,
```math
        -\ln K\bigl(\nu,(x^j)_*\nu\bigr)
              = H\min(j,n)+O(nA+d\ln(2n)).                              \tag{1}
```
Here the action is multiplication by $x^j$. One can require $\mathop{\rm ord}_p(x)>n^2$. At every sufficiently large reducing prime the same bound holds uniformly for $j\ge0$ with $(n+j)H+ d\ln(4n)<\ln p$, without deleting primes.
* At **every** sufficiently large reducing prime, uniformly for every projective fractional linear map $J$ with $J(\infty)\ne\infty$,
```math
                  -\ln K(\nu,J_*\nu)=nH+O(nA+d\ln(2n)).                 \tag{2}
```
* On the prime family of (1), sample a frequency $h$ from $\nu$. Its lazy Cayley energy $L(x^j h)=n^{-1}\sum_{i=0}^{n-1}\sin^2(\pi h x^{i+j}/p)$ follows $\min(j,n)/(2n)$ to any fixed accuracy $\tau>4A$, simultaneously through $p^\gamma$ steps with probability tending to one. Here $\gamma$ may be any sufficiently small positive constant times $\min(\eta,\tau^2H/\ln(e/H))$, and the error is at most $2\tau+o_y(1)$.
* After passing through the original window and a buffer of $O_y(\ln n)$ sites, the first return of this orbit to $L\le4A$ lies between $e^{n(H-6A)}$ and $e^{n(H+A)}$ with probability tending to one, on a positive-density family of split primes. On a separated time grid, for almost every fixed threshold between $4A$ and $5A$, the waiting time for an actual return to the band obeys an exponential law with error at most $\lambda^r/r!$ at time $\lambda$ in units of its inverse stationary probability. Here $r=\lfloor c_0/H\rfloor$.
These estimates concern the actual probability weights from the endpoint counts. For lags comparable to $n$, (1) detects the length of overlap of the two original windows to leading order as $H\to0$ after the large-prime limit.

## Return bounds for an arbitrary selection of sites

Put $s_i(h)=\sin^2(\pi h x^i/p)$ and let $G_I=\prod_{i\in I}(1-s_i/2)$ for a finite mask $I$. Each factor is the characteristic function of a signed digit with probabilities $1/8,3/4,1/8$ on $-1,0,1$. For native frequencies the same product is defined on the compact dual of $\mathbb Z[y]$. The integral there satisfies
```math
                \langle G_I\rangle_{\rm native}\le e^{-|I|(H-A)}.        \tag{3}
```
Indeed at an angle $|t|\le\pi$ the factor is at most $e^{-t^2/(2\pi^2)}$. The Gaussian progression estimate for any mask applies with its parameter $b=4/\pi^2$ in the majorant $e^{-bt^2/8}$. The proof by Hölder and the Gaussian relation lattice uses any $b>0$ once the pointwise majorant is supplied. Take the progression parameter nearest to $1/(2H)$ and discard the nonnegative rank term. Poisson summation in its theta quotient gives $A=CH e^{-c/H}$ with absolute constants for this fixed $b$. [Arbitrary-mask Gaussian estimate and theta quotient](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

If a modular signed word supported on $I$ returns only when its native word returns, the prime average of $G_I$ equals the native average. For $I=[0,n)$ this holds at every sufficiently large reduction: the nonzero norm of a signed word is at most $n^d e^{nH}<p$. Conversely the native support of ordinary binary or signed words on an interval of length $m\ge d$ has size at most $(C m)^d e^{mH}$. To see this, translate the fundamental parallelepiped of the integral power basis by each distinct value. In each embedding the whole union lies in an interval or disk of radius at most $(m+d)\max(1,|z|)^{m-1}$. Each tile has real covolume at least $2^{-d/2}$ by the discriminant, giving the claim. Consequently
```math
           e^{-nH-D}\le \rho\le e^{-n(H-A)},\qquad D=C d\ln(2n).      \tag{4}
```
The upper estimate follows from $F\le G_{[0,n)}$, the lower from Cauchy–Schwarz on the ordinary support. The same box argument allows any fixed digit cap after increasing $C$. [Embedding-box count with degree-independent constants](../../solved-conjectures/research/lehmer-mahler-measure/the-leading-collision-exponent-at-exactly-balanced-composition.md#the-ordinary-collision-and-its-support-tilts)

## Counting overlap along multiplicative orbits

For an integer $j\ge0$, write $I=[0,n)\cup[j,j+n)$ on the integers and $m=|I|=n+\min(j,n)$. Pointwise,
```math
 F(h)F(x^jh)\le\min(F(h),F(x^jh))\le\sqrt{F(h)F(x^jh)}\le G_I(h).
```
The last comparison uses $\sqrt{1-s}\le1-s/2$ for a site appearing once; a repeated site costs $1-s\le1-s/2$. The mean of the first product is the collision probability of two independent ordinary words added on the two windows, with separate bits even where sites overlap. Its support has size at most $e^{mH+2D+O(d)}$: for $j<n$ use the single interval with digit cap two; for $j\ge n$ take the product of the separate support bounds. This lower estimate needs no transfer. Dividing both inequalities by $\rho$ and using (3)–(4) proves (1) once the signed returns on $I$ transfer.

At every prime the norm test through degree $n+j-1$ suffices in the displayed length range. For the longer simultaneous range use dyads $X=2^n\le p<2X$. Every signed word on $I$ has form $D_1(y)+y^jD_2(y)$ with $D_1,D_2$ signed word values on $[0,n)$. Where the windows overlap, partition the common sites arbitrarily between the two terms. Use one native polynomial per signed value. The total number of pairs across the fixed label is at most $e^{2nH+O(D)}$. The log absolute norm of any nonzero difference is at most $d\ln(2n)+(n+j)H$. Through $j\le(2X)^\eta$ the sum, over all tests, of the numbers of their dyadic prime divisors is at most
```math
                          X^{2H/\ln2+2\eta+o_y(1)}=o(X/\ln X).
```
At all remaining primes a modular zero of the two-window word lifts. Removing these exceptional primes from the completely split primes leaves their original positive natural density. One may also delete primes dividing the norms of $y^j-1$ through $n^2$ at polynomial cost per dyad.

We may extend the same tests through $j\le(2X)^\eta+n$ without changing the exceptional-prime estimate. For $g=\lceil d\ln(4n)/H\rceil$ and $j\ge n+g$, any native equality $D_1(y)+y^jD_2(y)=0$ forces both terms to vanish. Indeed at each expanding conjugate $z$ one has $|D_2(z)|\le n|z|^{n-1-j}$, and at every other conjugate $|D_2(z)|\le n$. Thus $|N(D_2(y))|\le n^d e^{(n-1-j)H}<1$. As a result the long-lag product has **exact** mean $\langle F(h)F(x^jh)\rangle=\rho^2$ throughout $n+g\le j\le p^\eta$. More generally, if a signed probe $Q$ of width at most $n$ has $Q(y)\ne0$, then
```math
                  \mathbb E_\nu e^{2\pi i h x^j Q(x)/p}=0
                       \quad(n+g\le j\le p^\eta+n).
```
The additive Fourier coefficients of $F$ are supported on the signed word values $D_1(x)$. The separation just proved excludes $-x^jQ(x)$ from that support. For a single site $Q=1$, the conclusion already holds for $j\ge n+C_y$ with fixed $C_y$: choose an expanding conjugate of modulus $r>1$ and an integer $C_y\ge0$ with $r^{C_y}\ge1/(r-1)$. The geometric-series estimate at this conjugate forbids a signed representation of $y^j$.

At short lags $j\le n$ the overlap has the additional pointwise lower bound $\rho_{n+j}/\rho_n$, where $\rho_m$ denotes the fair collision probability at width $m$ and the same prime. Indeed the minimum of the two products is at least the product with every site in their union included exactly once.

The short-lag bound gives near invariance at many bit lengths. For the fixed native source let $E_m=-\ln\rho_m^{\rm native}$ and $a_m=E_{m+1}-E_m\ge0$. On $N\le n<2N$ a proportion bounded below by an absolute constant have $E_{n+j}-E_n\le C_0 jH$ simultaneously for all $1\le j\le n$, for $C_0$ an absolute constant and $N$ sufficiently large at the fixed source. Indeed the total of the increments through $4N$ is at most $4NH+O_y(\ln N)$. For each failing $n$ take an interval $[n,n+j)$ with average above $C_0H$. Greedily select disjoint intervals in decreasing length. Tripling each selected interval about its center covers all the failing starts, and their total untripled length is at most the sum of all increments divided by $C_0H$. Taking $C_0$ large proves the claim. For sufficiently small $H$ the norm transfer holds through width $2n$. Hence along those dyads the total variation distance of $\nu$ from its rotation by $x^j$ is at most $1-e^{-C_0jH}$. Selecting bit lengths this way supplies positive upper relative density of primes after restricting to split primes; no natural density assertion about this extra selection is needed.

## Incidence with inversion and other fractional linear maps

For functions $f,g$ on $\mathbb F_p$ whose additive Fourier algebra norms are at most one, and a nonaffine projective map $J$, one has
```math
 \frac1p\sum_{h:\ J(h)\ne\infty} f(h) g(J(h))
                    =\langle f\rangle\langle g\rangle+O(p^{-1/2}).      \tag{5}
```
Write $J(h)=a+b/(h-c)$ with $b\ne0$. In the Fourier expansion any term with both indices nonzero is a complete Kloosterman sum up to a unit-modulus factor, of modulus at most $2\sqrt p$. With exactly one nonzero index, omission of the pole or the missing finite image leaves modulus at most one. The constant term loses one sample. Summing the Fourier moduli proves (5). The functions $F$ and $G_{[0,n)}$ both have nonnegative additive Fourier coefficients summing to one. [Complete character-sum estimate, including arbitrary distinct poles](../../solved-conjectures/research/lehmer-mahler-measure/when-products-of-nearly-lossless-frequencies-are-uniform-at-every-residue.md#counting-lists-of-fractional-linear-maps)

With zero mass assigned to infinity, the projective sums for $O$ and $B$ are bracketed by the average of $F(h)F(J(h))$ and that of $G_{[0,n)}(h)G_{[0,n)}(J(h))$, divided by $\rho$. Formula (5) makes these bounds respectively $\rho+O(p^{-1/2}/\rho)$ and $e^{-2n(H-A)}/\rho+O(p^{-1/2}/\rho)$. For small fixed $H$ with $2H<(\ln2)/2$, (4) gives (2). Applying $J$ or $J^{-1}$ gives the same overlap comparison.

## Decoding the image of infinity using the Laplacian energy

The lazy Cayley graph on the original power list has eigenvalue
```math
                            L(h)=n^{-1}\sum_{i\lt n}s_i(h).
```
Under the actual Fourier weights one has
```math
             \Pr_\nu(L>4A)\le e^{-nA+D},\qquad
             \Pr_\nu(L(J(h))\le4A)\le 2e^{-n(H-5A)}                   \tag{6}
```
for every nonaffine $J$, where a pole is counted as failing the low-energy test. For the first bound, $(1-s)e^{s/2}\le1-s/2$ on $[0,1]$ by taking logarithms and differentiating. Thus $F(h)e^{nL(h)/2}\le G_{[0,n)}(h)$ and Markov's inequality with (3)–(4) applies. For the second bound use $e^{-s}\le1-(1-e^{-1})s\le1-s/2$ on $[0,1]$, then (5) with $f=F$, $g=G_{[0,n)}$. The resulting upper bound on the expectation of $e^{-nL(J(h))}$ away from the pole is $e^{-n(H-A)}+O(p^{-1/2}/\rho)$. At a sufficiently large prime the second term is absorbed as in (2). These estimates improve the first-moment bound for the probability of leaving the band to an exponential in the width. [Origin of the small Laplacian energy for the actual count vector](how-many-bits-an-ordinary-subset-sum-collision-can-reveal.md#what-the-ordinary-endpoint-law-contributes-to-the-graph-spectrum)

For any list $J_1,\ldots,J_r$ whose images of infinity are distinct, sample $h$ from $\nu$ and observe $v=J_i(h)$ with the index $i$ unknown. A decoder tests whether $L(J_j^{-1}(v))\le4A$, returning the unique passing index when there is one. For $i\ne j$ the composite $J_j^{-1}J_i$ is nonaffine. The error probability for **each** index is at most $e^{-nA+D}+2(r-1)e^{-n(H-5A)}$. In particular every such list of size at most $e^{n(H-6A)}$ admits vanishing maximal error. For the converse, give the indices equal prior probabilities. For any decoder its mean success is at most $(p+1)\max_h\nu(h)/r\le 2e^{nH+D}/r$ by summing the largest possible contribution over every observation. Thus the achievable rate in nats per site is between $H-6A$ and $H$ for each fixed small-measure source. For example the maps $J_i(h)=b_i+1/h$ permit any list of distinct messages $b_i$ of this size; the low-energy test involves inversion after subtracting each candidate message.

The calculations cover arbitrary sufficiently small fixed positive $H$. They do not supply a uniform positive lower bound on such $H$ or on the ordinary subset-sum exponent.

## Following the energy of one frequency through its multiplicative orbit

On the prime family of (1), the expected energy at lag $0\le j\le p^\eta$ satisfies
```math
            \mathbb E_\nu L(x^jh)=\frac{\min(j,n)}{2n}
                                   +O\bigl(A+(D+C_y)/n\bigr).
```
At $j\ge n+C_y$ this expectation equals $1/2$ exactly. Indeed $\mathbb E_\nu s_i=1/2$ for each $i\ge n+C_y$ in range by the single-site vanishing. The original sites together contribute at most $\mathbb E_\nu nL(h)\le2nA+2D$ by the exponential-moment estimate in (6). At most $C_y$ intermediate sites remain.

There is also concentration for the observed trajectory. For every $0<\tau<1$ and $0\le j\le p^\eta$ one has
```math
 \Pr_\nu\left(\left|L(x^jh)-\frac{\min(j,n)}{2n}\right|>2\tau+g/n\right)
       \le e^{-n\tau/2+nA+D}
           +2\exp\left(-c\tau^2 n H/\ln(e/H)\right).                    \tag{7}
```
To see this, divide the shifted interval into sites before $n$, sites between $n$ and $n+g-1$, and a remaining far interval of length $m$. The original sites together cost at most $nL(h)$, and at most $g$ sites occur in the intervening interval. It suffices to bound the probability that the cosine sum on the far interval has absolute value greater than $n\tau$.

Any native interval of length $m$ has at least $\exp(m(H-A))$ binary endpoints by (3) and Cauchy–Schwarz. It contains a dissociated set $B$ of $b\ge c mH/\ln(e/H)$ sites, meaning that its powers satisfy no nonzero signed relation. Indeed take the lexicographically least representative for each endpoint. Coordinates shattered by these representatives are dissociated, since a signed relation would let one improve a representative agreeing with the later partial word. Sauer–Shelah bounds the number of representatives by $\sum_{i\le b}\binom mi$. The standard binomial entropy bound now gives the claimed $b$ for small $H$. [Dissociated sites among binary endpoints](../../solved-conjectures/research/lehmer-mahler-measure/how-concentrated-can-binary-sums-on-an-arbitrary-set-of-powers-be.md)

Identify the far interval with $[0,m)$ by translation. The translates of $B$ through offsets $1-m,\ldots,m-1$, clipped to this interval, cover each site exactly $b$ times. On each resulting set $T$, the product of $1+u\cos(2\pi h x^i/p)$ over its original far-site indices $i$ has $\nu$-mean one for every real $u$. Every nonconstant term is a combination of nontrivial signed probes on a dissociated translate. The far interval begins at or beyond $n+g$, so their Fourier moments vanish exactly. If $S_T$ is the sum of these cosines, convexity of $v\mapsto e^{tv}$ on $[-1,1]$ gives
```math
 \mathbb E_\nu e^{tS_T}\le(\cosh t)^{|T|},
 \qquad \mathbb E_\nu \exp\left(\frac{tb S}{2m-1}\right)
                 \le(\cosh t)^{mb/(2m-1)},
```
where $S$ is the sum on the full far interval. The second inequality follows by Hölder over all the translates. For $m\ge n\tau$ the estimate $\ln\cosh t\le t^2/2$ at $t=n\tau/m$ bounds both tails by $2\exp(-c b n^2\tau^2/m^2)$. For $m<n\tau$ the deviation is impossible. Using $m\le n$ and the bound on $b$ proves the second term of (7). The first follows from the exponential moment in (6).

For a fixed tolerance $\tau>4A$ the right side of (7) decays exponentially in $n$, uniformly over the lag. A union bound through $p^\gamma$ gives the simultaneous assertion above. Thus typical frequencies under the ordinary collision measure spend the first window moving from low to ordinary Cayley energy and then stay close to $1/2$ for polynomially many steps.

## How long before the orbit returns to low energy

Write $F_j(h)=F(x^jh)$, $L_j(h)=L(x^jh)$, and $G_j(h)=G_{[0,n)}(x^jh)$. For the return estimates suppose $H$ is sufficiently small, take $\eta_0=2H/\ln2$, and let $r=\lfloor c_0/H\rfloor\ge2$ with $c_0>0$ a small absolute constant. Put $g_r=\lceil d\ln(2(r+1)n)/H\rceil$ and $\ell=n+g_r$. After discarding a zero-density set of primes, at every list of times
```math
 0=j_0\lt j_1<\cdots\lt j_k\le p^{\eta_0},
       \qquad j_i-j_{i-1}\ge\ell,\qquad 1\le k\le r,
```
one has $\mathbb E_\nu\prod_{i=1}^k F_{j_i}=\rho^k$. One may replace any factor $F_{j_i}$ by $G_{j_i}$ by using its prime mean in place of $\rho$.

Indeed use the previous sieve on sums of the form $\sum_{i=0}^k y^{j_i}D_i(y)$, where each signed word has width $n$. The number of lists of word values is at most $e^{(k+1)nH+O((k+1)D)}$. The number of lists of times is $O(X^{k\eta_0})$, and the log norm in each test is $O_y(X^{\eta_0}+n)$. Thus the dyadic exceptional-prime count is at most $X^{(k+1)(H/\ln2+\eta_0)+o_y(1)}$. Our choice of $c_0$ makes the exponent less than one for every $k\le r$. At a native zero the final word is individually zero: in an expanding embedding the prior words sum to at most $kn|z|^{j_{k-1}+n-1}$ in modulus, and the last word has modulus at most $n$ at the other embeddings. Its integer norm therefore has modulus at most $((k+1)n)^d e^{(j_{k-1}+n-1-j_k)H}<1$. Removing the final term and iterating proves the same for each word. On averaging a product of translates of $F$ or $G$, exactly the separate zero Fourier coefficients survive, proving the factorization. Intersecting these good primes with the primes in (1) still leaves the original density of completely split primes.

For $h$ sampled from $\nu$, let $R$ be the first $j\ge\ell$ with $L_j\le4A$, with value infinity if there is no such time. Then
```math
          \Pr_\nu\left(e^{n(H-6A)}\le R\le e^{n(H+A)}\right)
                         \ \longrightarrow\ 1.                          \tag{8}
```
For each far lag, $\Pr_\nu(L_j\le4A)\le e^{4nA}\mathbb E_\nu G_j\le e^{-n(H-5A)}$, since $e^{-nL_j}\le G_j$. Summing up to the first endpoint in (8) proves the lower bound. Take $M=\lfloor e^{n(H+A)}/\ell\rfloor$ times $j_i=i\ell$ and form $V=\sum_{i=1}^M F_{j_i}$. Exact two-factor independence gives $\mathbb E_\nu V=M\rho$ and $`\mathop{\mathrm{Var}}_\nu V\le M\rho`$, because $F_{j_i}^2\le F_{j_i}$. Also $F_j e^{nL_j/2}\le G_j$, so the expected contribution to $V$ from sites with $L_{j_i}>4A$ is at most $M\rho e^{-nA+D}$. If there is no low-energy site, then either $V\le M\rho/2$ or the high-energy contribution is at least $M\rho/2$. Chebyshev and Markov bound their probabilities by $4/(M\rho)$ and $2e^{-nA+D}$. Both tend to zero by (4).

For a more precise statement about the weight $F$, sample the same $h$ and mark grid step $i$ with probability $F_{i\ell}(h)$ independently conditional on $h$. Distinct sets of at most $r$ marks have joint success probability exactly $\rho^k$ throughout the time range. For each fixed $\lambda>0$ take $M=\lfloor\lambda/\rho\rfloor$. Since $M\ell\le p^{\eta_0}$ eventually, the Bonferroni inequalities bound the probability of no marks on the first $M$ steps between successive partial sums of $\sum_{k=0}^r(-1)^k\binom Mk\rho^k$, ending at $r-1$ and $r$. Since $\rho\to0$, these sums tend to the corresponding partial sums for $e^{-\lambda}$. It follows that
```math
 \limsup_{p\to\infty}
 \left|\mathbb E_\nu\prod_{i=1}^{\lfloor\lambda/\rho\rfloor}
                       (1-F_{i\ell})-e^{-\lambda}\right|
         \le \frac{\lambda^r}{r!}.                                      \tag{9}
```
The error tends to zero for fixed $\lambda$ along any hypothetical sequence $H\to0$ after taking the prime limit.

## Waiting time for an actual energy-band return on a grid

For Lebesgue-almost-every fixed $t\in[4A,5A]$ the corresponding waiting law holds for the actual band. Write $`q_p(t)=p^{-1}\#\{h:L(h)\le t\}`$. There is a grid spacing $\ell'=n+O_y(\ln n)$ and a positive-density family of completely split primes such that, for $M=\lfloor\lambda/q_p(t)\rfloor$ and every fixed $\lambda>0$,
```math
 \limsup_{p\to\infty}
 \left|\Pr_\nu\{L_{i\ell'}>t\text{ for all }1\le i\le M\}
                         -e^{-\lambda}\right|\le\frac{\lambda^r}{r!}.    \tag{10}
```
The same bound holds if the starting frequency is sampled uniformly from the band itself. Thus (10) can be read as a return law for the stationary measure of the grid rotation conditioned on the initial hit.

Let $\pi_n(t)$ denote the Haar measure of the native event $L\le t$, using the same width and powers of $y$ on the compact dual. For $3A\le t\le6A$ one has
```math
       e^{-nH-D}(1-o_y(1))\le\pi_n(t)\le e^{-n(H-A-t)}.                \tag{11}
```
For the lower bound the native $F$-weighted mass outside the band, before normalization, is at most $e^{-nt/2}\langle G\rangle_{\rm native}$, whereas $\langle F\rangle_{\rm native}\ge e^{-nH-D}$ and $F\le1$. The upper bound follows from $e^{-nL}\le G$. Set $\delta=n^{-4}$. The nondecreasing function $\ln\pi_n$ thus has variation $O_y(n)$ on the enlarged interval. Integrating $\ln\pi_n(t+2\delta)-\ln\pi_n(t-2\delta)$ from $4A$ to $5A$ gives at most $O_y(n\delta)$. This is summable in $n$. Hence, for almost every fixed $t$ in the claimed interval,
```math
                      \pi_n(t+2\delta)/\pi_n(t-2\delta)\longrightarrow1. \tag{12}
```

Use digit cap $B=n^{10}$ in the multiwindow tests, and use $\ell'=n+\lceil d\ln(2(r+1)nB)/H\rceil$ as the grid spacing. The native support box for a word gains only a factor $O(B)^d$, the logarithmic norm estimate increases by $d\ln B$, and the previous sieve still discards density zero. The larger spacing makes the native norm of any putative last nonzero word less than one as before. It follows that products of arbitrary polynomials of degree at most $B$ in the energies at up to $r+1$ separated times starting at zero factor in prime mean into their native means. Indeed the Fourier monomials at a single time use coefficients of absolute value at most $B$, since each occurrence of $L$ uses at most one power with sign $+1$ or $-1$. In the same factorization the first factor may instead be $F$. It has digit cap one.

For $0\le s\le1$ put $`P_u(s)=\Pr\{\mathop{\mathrm{Bin}}(B,s)\le Bu\}`$. This polynomial is between zero and one and approximates $\mathbf1_{s\le u}$ to error $\epsilon=e^{-2B\delta^2}$ whenever $|s-u|>\delta$, by Hoeffding's inequality. On any $k$ energies the product of their band indicators is bounded below by the product of $P_{t-\delta}$ minus $k\epsilon$ and above by the product of $P_{t+\delta}$ plus $k\epsilon$. The native means of the two bounding polynomials are $(1+o(1))\pi_n(t)$ by (11)–(12), since $\epsilon=e^{-2n^2}$. The finite-prime single-factor identity therefore gives $q_p(t)=(1+o(1))\pi_n(t)$. By the product identity, at every list of $k\le r$ positive separated grid times in range the probability of simultaneous band hits under $\nu$ is $(1+o(1))q_p(t)^k$, uniformly in the time list. For the law conditioned on an initial band hit use $k+1$ indicators including time zero and divide by $q_p(t)$. The absolute errors $O(r\epsilon)$ in these sandwiches are negligible even relative to $\pi_n(t)^{r+1}$.

By (11) one has $M\ell'\le p^{\eta_0}$ eventually. The order-$`r`$ Bonferroni argument on the $M$ actual band-hit events now proves (10). Exponential accuracy in the degree of the polynomial sandwich and relative stability of the band mass are used because the typical stationary probability of the band is exponentially small in $n$.
