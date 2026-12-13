# Which fiber tests survive on a triangle-free list in the additive prime group?

Fix $0<\varepsilon<1/3$, put $n=\lfloor\log_2p\rfloor$ and $M=\lfloor p^{1/3-\varepsilon}\rfloor$. There are lists $a_0,\ldots,a_M$ in $C_p$ with all the following properties at every sufficiently large prime.

* The signed generators contain no additive triangle, even when a generator can be used twice. The unsigned list has distinct elements and no nonconstant three-term arithmetic progression.
* The equality partition of the full binary cube on any translated $n$-window is the same; each window has only $p^{o(1)}$ endpoints. Every constant-endpoint fiber has minimum nonzero Hamming distance greater than $2(\ln n)^2$. Every $n$-site arithmetic progression in the full interval likewise has the same partition.
* A single vector-valued model reproduces **every** binary equality on the union of any three independently translated full windows. The statement includes interactions involving all $3n$ sites and every Hamming distance. The same holds after simultaneous translation. All proper alternating Hilbert-cube sums fitting in a single $n$-window are nonzero, with no fixed bound on their dimension.
* Some signed pattern of width at most $\lceil(\ln n)^6\rceil$ has a nonzero sum on each translate and gives **the same** nonzero sum on all of them. Its support has more than $2(\ln n)^2$ sites.

The last property identifies a specific missing law. At actual powers $a_i=y^i$, the translates of any nonzero signed sum have distinct endpoints at all shifts within a single multiplicative period. Thus such a pattern is impossible there. In particular the examples bound what can be deduced from ordinary Hamming packing, proper alternating cube tests, and sharing the entire fiber partition across translates alone. The scalar finite-prime problem remains open. [The remaining high-order regime after the additive triangle test](when-an-additive-triangle-among-long-powers-forces-short-binary-growth.md#from-a-long-triangle-to-the-original-prime-width)

## A faithful one-coordinate observation on each union of windows

Use $V_i=(1,i,\ldots,i^d)$ over $\mathbb F_p$, where $\log_2 n<d\le\lceil(\ln n)^6\rceil$. We choose $d$ below so as to witness the last assertion. Translation of $i$ gives an invertible triangular change on these coordinates, by the binomial formula. The affine change $i\mapsto h+si$ is likewise invertible for $s\ne0\bmod p$. A signed word on the initial $n$-window has at most
\[
       U=\prod_{r=0}^d(2n^{r+1}+1)=\exp(O(d^2\ln n))=p^{o(1)}
\]
possible vector sums, by bounding its integer coordinates. The same bound holds on every translated window and on every nonconstant arithmetic-progression window.

Choose one uniform random linear form $L$ on $\mathbb F_p^{d+1}$ and put $a_i=L(V_i)$. On any union of three specified $n$-windows there are at most $U^3$ signed sum vectors, by assigning sites in their intersections to just one window. There are $O((M+1)^3)$ choices of windows. Each nonzero vector is killed by $L$ with probability exactly $1/p$. Since $(M+1)^3U^3=o(p)$, there is a choice killing none of these nonzero vectors. Simultaneously require the same on every single progression window, at an extra cost of $O((M+1)^2U/p)=o(1)$. Thus equality means exactly equality of the moments on each tested set. The maximal single-window fiber has size at least $2^n/U$. If words from any such window differ in $k$ positive and $k$ negative sites, then $k>d$: their sizes agree by the zeroth coordinate, and the first $k$ power sums determine their two multisets by Newton's identities when $k\le d<p$. This proves the minimum-distance bound after the choice of $d$.

For the long triangle, any sum of three signed vectors $\pm V_i$ has nonzero zeroth coordinate at $p>3$. For the three-term progression or equality $V_i=V_j$, their first two moments already exclude all nontrivial choices: $i+k=2j$ and $i^2+k^2=2j^2$ imply $(i-k)^2=0$. The same assertions must be required in the projection, since a repeated site in a three-term progression or repeated-generator triangle may produce a coefficient of magnitude two or three. There are only $O((M+1)^3)$ additional specified vectors, still with probability cost $o(1)$. This also ensures all $a_i$ are nonzero and no two are negatives after adding the $O((M+1)^2)$ such tests.

For a proper Hilbert cube in a single window with distinct sites $h+\sum_{j\in J}t_j$ for all subsets $J\subseteq[r]$, one has $2^r\le n$. Each step $t_j$ is nonzero modulo $p$. The alternating signed sum of the degree-$r$ coordinate is $(-1)^r r!\prod_jt_j\ne0$, by successive finite differences. The selected form $L$ preserves its nonvanishing. This even holds for cubes supported in three arbitrary translated windows if $d\ge\log_2(3n)$.

## A high-arity violation of the scalar multiplication law

Set $w=\lceil(\ln n)^6\rceil$ and $d_0=\lceil(\ln n)^2\rceil$. Binary tapes of length $w$ have fewer than $2^w$ distinct integer moment vectors through $d_0$, by the displayed count with $n,d$ replaced by $w,d_0$. Subtract two distinct equal-moment tapes, and call their nonzero signed polynomial $R(T)$. It has a zero of order at least $d_0+1$ at one because its power moments vanish; the falling-factorial powers give the equivalent derivatives. Let $d$ be the **exact** order. Then $d_0<d<w$ and $\sum_i i^d[T^i]R\ne0$ in the integers. Its magnitude is at most $w^{d+1}<p$ at large $p$, so it is nonzero modulo $p$ as well.

The vector attached to $R$ has only its degree-$d$ coordinate nonzero. Its value is unchanged on every translate by the binomial formula. It lies in a single window at each translate, so the projection above preserves its nonzero value. Newton's identities on the first $d_0$ moments force more than $2d_0$ sites in $R$. In the scalar power list one instead has
\[
         \sum_i [T^i]R\,y^{h+i}=y^h R(y).
\]
If $R(y)\ne0$, all these values differ for $0\le h<\operatorname{ord}_p(y)$. Equivalently the polynomial $(T^h-1)R(T)$ cannot vanish for $0<h<\operatorname{ord}_p(y)$. This tests an arbitrary signed pattern, including one that requires all its many positions.

## Long-window Fourier cancellation can hold at the same time

The same list can simultaneously satisfy, for every interval $I\subseteq[0,p)$, every nonzero $b\in\mathbb F_p$, and every signed width-$n$ template $R=\sum c_iT^i$ of exact vanishing order $v\le d-\lceil\sqrt d\rceil$ at $1$,
\[
        \left|\sum_{t\in I} e_p\!\left(b\sum_i c_i a_{t+i}\right)\right|
               \le p^{O(1/\sqrt d)}\sqrt{|I|}.                         \tag{1}
\]
Here extend $a_i=f(i)=L(V_i)$ periodically to all of $\mathbb F_p$ and $e_p(x)=\exp(2\pi i x/p)$. This includes all single-site statistics and all templates with fewer than $d-\lceil\sqrt d\rceil$ nonzero coefficients by the Vandermonde bound on their vanishing order. It gives a power saving on every interval of length at least $p^\delta$ for each fixed $\delta>0$, even after multiplying by an arbitrary nonzero frequency.

Indeed $f$ is a uniform polynomial of degree at most $d$. The map $f(t)\mapsto\sum_i c_i f(t+i)$ gives a uniform polynomial of degree at most $d-v$: on the monomial $t^j$ for $j\ge v$ it has leading coefficient $\binom jv\sum_i c_i i^v\ne0$ in degree $j-v$, while smaller degrees map to zero. All moments of the tested templates through $d$ have integer magnitude below $p$ at large $p$. Evaluations at up to $d-v+1$ distinct sites of this new polynomial are independent uniform variables, by Vandermonde interpolation. Set $l=\lfloor\sqrt d/2\rfloor$. Expanding the $2l$th moment of the displayed sum, its expectation is at most $l!|I|^l$: the two sampled multisets must match for the mean to be nonzero. The possible templates give at most $U=p^{o(1)}$ distinct maps. There are at most $p^2$ intervals and $p$ frequencies. Markov's inequality at $p^{3/l}\sqrt{|I|}$ and $l!=p^{o(1)}$ show that the probability of violating (1) anywhere is $o(1)$, compatible with all previous requirements.

One can further prohibit all three-site relations of coefficient height $\lfloor p^{\varepsilon/2}\rfloor$ anywhere on the full long interval. Every nonzero coefficient vector on at most three distinct sites has nonzero $V$-sum by its first three coordinates. The extra hyperplane count $O((M+1)^3p^{3\varepsilon/2})$ is $o(p)$. On the unions of three windows the equality tests themselves may allow all integer coefficients of magnitudes up to $H=\lfloor\exp(n/(\ln n)^7)\rfloor$: the number of moment vectors per window rises to at most $\prod_{r=0}^d(2Hn^{r+1}+1)=p^{o(1)}$. In particular no odd closed walk of fewer than $H$ steps using just the generators from such a union exists, since its signed zeroth moment is a nonzero odd integer of absolute value below $p$.

## Exact independence at most spacings for scalar powers

For actual scalar powers let $A=S_n(y)$, $D=A-A$, and take $2\le k$, $1\le h\le H'<\operatorname{ord}_p(y)$. At all but at most $(k-1)(|D|^k-1)$ spacings $h$, the endpoint map on $k$ window endpoints is injective:
\[
           A^k\longrightarrow C_p,\qquad
           (z_0,\ldots,z_{k-1})\longmapsto\sum_{j=0}^{k-1}y^{hj}z_j .
\]
A new collision gives a nonzero polynomial in $y^h$ of degree at most $k-1$ with coefficients in $D$. Each polynomial excludes at most $k-1$ spacings because the sampled powers are distinct. Thus if $g=\ln|A|=o(n)$ and $\operatorname{ord}_p(y)>p^{1/3}$, take $k=\lfloor\ln M/(3g)\rfloor\to\infty$. Almost every $h\le M/k$ gives a Cartesian product of all $k$ binary-window equality partitions in the long interval (discard $h<n$ to keep windows disjoint). Indeed $|D|\le e^{2g}$ bounds the exceptional count by $k M^{2/3}=o(M/k)$. The translation-fixed nonzero pattern above makes this independence fail at every spacing of the moment model, already for two disjoint windows. This distinction uses the field product law at unrestricted word arity. The independent windows can lie outside the original width $n$.
