# Cyclic subset sums with forbidden pairs of positions

Let $G$ be a graph on the $m$ positions of a list. An independent set $J$ gives a set of positions on which all bits may be chosen freely while respecting the forbidden pairs. For the geometric list $1,x,\ldots,x^{m-1}$ consider the largest probability $A_x(J)$ of any endpoint under independent fair bits on that *one* set. At a prime the endpoint is in the additive group $\mathbb F_p$. At an algebraic unit we take the sum in its number field.

If $\alpha$ is any nontorsion algebraic unit of logarithmic Mahler measure $H$ and $G$ has maximum degree $\Delta$, there exists an independent $J$ such that
```math
 -\log A_\alpha(J)\ge mH\left(1-C\exp\!\left(-\frac{c}{(1+\Delta)H}\right)\right)
 \tag{1}
```
whenever $(1+\Delta)H$ is sufficiently small. The constants are absolute. There is no lower bound on the width in terms of the algebraic degree. The log of the number of distinct subset sums on $J$ is at least the left side of (1). For example, one may require all chosen sites to have mutual distance greater than $s$ by using a graph of maximum degree at most $2s$. Even when $s$ grows, the estimate retains $(1-o(1))mH$ if $sH\to0$ and $H\to0$.

The finite cyclic comparison underlying (1) applies to arbitrary lists, primes and widths. One application is a generating-function test on a path: the full finite-field growth conjecture reduces to counting the nonzero coefficients of a Fibonacci recurrence in $\mathbb Z[C_p]$. Near zero measure, these path sums attain the same leading exponent as ordinary binary sums in every algebraic signature.

## The independence polynomial bounds a cyclic collision

For arbitrary labels $g_i\in\mathbb F_p$, let $\nu_J$ be the distribution of the random subset sum, and let $K(J)=\sum_v\nu_J(v)^2$. For $\lambda>0$ draw $J$ with probability $\lambda^{|J|}/Z_G(\lambda)$ on the independent sets, where
```math
 Z_G(\boldsymbol t)=\sum_{J\ {\rm independent}}\prod_{i\in J}t_i .
```
The scalar argument assigns that value to every site. Put $u=\lambda/(\lambda+(1+\lambda)^\Delta)$ and $w_i(k)=\sin^2(\pi k g_i/p)$. Fourier inversion and the independence polynomial give the exact mean and an upper bound
```math
 \mathbb E_J K(J)
 =\frac1p\sum_{k\bmod p}
   \frac{Z_G((\lambda(1-w_i(k)))_i)}{Z_G(\lambda)}
 \le \frac1p\sum_{k\bmod p}\prod_i(1-u w_i(k)).
 \tag{2}
```
The right side is the mean collision probability when positions are kept independently with probability $u$. For the mean largest atom $\mathbb E_J\max_v\nu_J(v)$ the same upper bound holds with $u/2$ in place of $u$.

Here is the pointwise estimate. In any induced subgraph $B$ containing a vertex $v$, the odds of occupying $v$ equal $\lambda Z_{B-N[v]}(\lambda)/Z_{B-v}(\lambda)$, where $N[v]$ is its closed neighborhood in $B$. Each independent set off that neighborhood has extensions on the neighbors of total relative weight at most $(1+\lambda)^\Delta$. Hence the probability that $v$ is occupied is at least $u$. Conditioning on previously specified sites being vacant gives exactly the same model on the remaining induced graph. Therefore the probability of avoiding any prescribed set $S$ is at most $(1-u)^{|S|}$. Now sample $S$ independently with site probabilities $w_i\in[0,1]$. Averaging first over $S$ and then in the reverse order proves
```math
                 \mathbb E_J\prod_{i\in J}(1-w_i)\le\prod_i(1-u w_i).
```
For a fair digit, the squared absolute Fourier coefficient is $1-w_i(k)$. For the largest atom, the triangle inequality in Fourier inversion uses its absolute coefficient $\sqrt{1-w_i(k)}\le1-w_i(k)/2$. This proves both assertions. The identical proof works with normalized Haar measure on the dual torus of the additive lattice $\mathbb Z[\alpha]$. [Hard-core model and occupation probabilities](https://arxiv.org/abs/1508.04675)

For the powers of an algebraic unit, the mean collision for independent retention with probability $t$ is at most $\exp[-mH(1-Ce^{-ct/H})]$ for $H\le1/4$ and $H\le t\le1$. This finite Gaussian Fourier estimate holds in every signature, including when a power of $\alpha$ has smaller degree. Use $\lambda=1/(1+\Delta)$. Since $(1+\lambda)^\Delta\le e$, we have $u\ge 1/(1+e(1+\Delta))$. Apply the largest-atom version of (2) and select one mask at or below its mean bound. This proves (1). On a disjoint union of cliques of size $\Delta+1$ with $m$ divisible by that size, every individual independent mask has at most $m/(\Delta+1)$ bits. Its log support is at most $m\log 2/(\Delta+1)$, so in the regime $(\Delta+1)H\to\infty$ one fixed allowed mask cannot retain order $mH$. [Independent-retention estimate, including its power-field argument](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

At the short prime width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, assume $x$ has order at least $\lceil\log_2p\rceil$. If there is a collision, every signed relation on these positions holds at $x$ exactly when it holds at a root $\alpha$ of the marked irreducible unit polynomial, for sufficiently large $p$. Consequently (1) holds on the original prime list with this $H$, also for a graph selected after observing $x$. If there are no collisions, every mask has exactly $2^{|J|}$ endpoints. Equation (2) itself requires no lift at any width. [Short-width resultant transfer](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## One separated set that works at all primes of a given width

Let $n=\lceil\log_2p\rceil$ and $f=(\ln n/\ln\ln n)^3$. There are absolute constants $K,c_0>0$ such that for each sufficiently large $n$ and every prescribed graph on these $n$ positions with maximum degree at most $c_0 f$, there is **one** independent set $J_n$ of $m=\lceil Kn/f\rceil$ positions satisfying
```math
         \log|S_{J_n}(x)|\ge-\log K_x(J_n)\ge \frac{n}{16f}
         \tag{2a}
```
simultaneously at every prime of width $n$ and every $x$ of order at least $n$. Here $S_J(x)$ is the ordinary subset-sum set and $K_x(J)$ its fair collision probability. In particular the successive retained indices can be more than $\lfloor c_0 f/2\rfloor$ apart. The graph and the resulting set are chosen before seeing the prime or multiplier. The exponent per retained position is bounded below by a positive constant. The fraction of all $n$ positions retained tends to zero.

For the proof, the simultaneous sparse-mask theorem with $A=1/8$ and $\epsilon=1/16$ gives fixed $K,c_1>0$ for which a *uniform* $m$-set fails (2a) at any of these primes or multipliers with probability at most $\exp(-c_1m)$. Its stated order screen $CAn/f$ is below $n$ eventually. The choice of $A$ lies below the height lower limit already by Voutier's estimate. [Simultaneous sparse-mask theorem](../2026-12-12/one-sparse-set-of-positions-retains-the-full-prime-cycle-entropy-floor.md) · [Voutier's height bound](https://arxiv.org/abs/1211.3110)

Draw the $m$ sites successively without replacement. If the first $j$ sites are independent, at most $\Delta j$ of the $n-j$ remaining sites are forbidden. Thus independence has probability at least
```math
     \prod_{j=0}^{m-1}\left(1-\frac{\Delta j}{n-j}\right)
             \ge \exp(-2\Delta m^2/n)
```
when $m\le n/2$ and $\Delta m/(n-m)\le1/2$. The logarithmic estimate uses $\log(1-t)\ge-2t$ on this range. Choose $c_0$ small enough in terms of $K,c_1$ that the two conditions hold and $2\Delta m/n<c_1/2$. Independence then has larger probability than failure at even one eligible mark. In fact a uniform independent $m$-set fails somewhere with probability at most $\exp(-c_1m/2)$. Taking the graph of index gaps at most $\lfloor c_0 f/2\rfloor$ gives the stated spacing.

## A path recurrence at the logarithmic prime width

Let $I_m(y)$ denote the distinct sums using binary words of length $m$ with no two consecutive ones. Write $z^b$ for the basis element indexed by $b\in C_p$ in $\mathbb Z[C_p]$. Then $I_m(y)$ is the support of
```math
 F_0=1,\qquad F_1=1+z^1,\qquad
 F_m=F_{m-1}+z^{y^{m-1}}F_{m-2}\quad(m\ge2).
 \tag{3}
```
The last bit is zero, or it is one with a preceding zero. The coefficients count words at each residue and are nonnegative. The sum of the coefficients is always Fibonacci. It is their **support size** that detects collisions.

There is an exact bounded-height interpretation. Take even $N\ge4$, start a path at zero, encode a one by a step up and a zero by a step down, require every height to lie in $[0,3]$, and end at zero. Evaluate these binary words at $x\ne0,1$, writing $D_{N,3}(x)$ for the resulting set. Then
```math
 D_{N,3}(x)=C_N(x)+x(x-1)I_{N-3}(-x),\qquad
 C_N(x)=1+\sum_{1\le j\le N-3,\ j\ {\rm odd}}x^j.
 \tag{4}
```
For the proof, at even interior time $j$ record $v_j=1$ for height zero, and at odd interior time $j$ record $v_j=1$ for height three. All other interior bits are zero in this recording unless their indicated extreme is reached. The initial and final interior heights are both one, so $v_1=v_{N-1}=0$. At each interior time the parity and $v_j$ uniquely determine the height. Consecutive extremes would jump between zero and three, and every other transition is allowed. Thus $v_2,\ldots,v_{N-2}$ range over precisely the no-adjacent-ones words. For the all-zero recording the up-step word evaluates to $C_N$. At time $j$ changing the interior height changes it by $-2(-1)^jv_j$. Summing the up-step bits $(1+h_{i+1}-h_i)/2$ times $x^i$ gives (4). With ceiling two all odd-time heights are one, so the free choices occur at times $2,4,\ldots,N-2$ only. Writing $Y_k(y)$ for the size of the ordinary length-$`k`$ subset-sum set gives $|D_{N,2}(x)|=Y_{N/2-1}(x^2)$.

For the published finite-field formulation put $b=\lfloor\log_2 p\rfloor+1$, $N=2\lfloor b/2\rfloor$. For sufficiently large $p$ and every $x\ne0,1$ we have
```math
        |I_{N-3}(-x)|\le Y_b(x)\le8\,|I_{N-3}(-x)|^2 .                 \tag{5}
```
Indeed (4) gives the first bound. Splitting the $N$ positions by parity gives $Y_N(x)\le Y_{N/2}(x^2)^2\le4|D_{N,2}(x)|^2$. One possible extra position doubles support at most, and the height-two paths are among the height-three paths.

Specifically, the following is equivalent to the unrestricted conjecture. For every $\epsilon>0$ there exists $\delta>0$ such that the number of primes $p\le X$ at which some $x$ of order at least $(\log_2p)\log_2\log_2\log_2p$ has $|I_{N-3}(-x)|\le p^\delta$ is $O_\epsilon(X^\epsilon)$. Breuillard and Varjú's Theorem 4(c) uses $Y_b(x)$ at the same order cutoff: the ordinary sets are nested as the width grows. Inclusion and the square bound in (5) transfer the quantifiers in both directions, shrinking the exponent to absorb the factor eight. This is a positive-exponent equivalence. At a given $p,x$ the numerical exponents need not coincide. [Published definition of bad primes and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

On the shorter width with its exact lift, apply (1) at $-\alpha$ with $m=N-3$ and the path graph of maximum degree two, where $N$ is now the largest even integer at most $a$. Alternating the signs of a signed relation preserves its coefficient alphabet, so the lift at $x$ also transfers the needed comparisons at $-x$. The resulting height-three endpoint count is at least $\exp[(N-3)H(1-Ce^{-c/H})]$ for small $H$. At a fixed native unit the ordinary length-$`N`$ count is at most $\exp(NH+O_\alpha(\log N))$ by embedding-box counting. Taking widths to infinity first, the normalized logarithmic height-three count therefore recovers $H$ to relative error $O(e^{-c/H})$ as $H\downarrow0$, with no degree-stability hypothesis. [Ordinary embedding-box estimate](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## A strict difference between heights two and three

Let $\beta$ be a positive Salem number with $\beta^3\le2$, and suppose its minimal polynomial $P$ has $P(X^q)$ irreducible for a given $q\ge1$. Take $\alpha^q=\beta$. At *every* even width $N\ge4$,
```math
                     |D_{N,3}(\alpha)|\ge\beta^{N-3}.
```
In a period of $3q$ sites select one site $j+qt_j$ over each $j\in[0,q)$ with $`t_j\in\{0,1,2\}`$. Choose colors on the chain so adjacent internal colors differ and $t_{q-1}\ne t_0-1\pmod3$, which prevents adjacency across a period of $q$ residue classes. For $q=1$ this constraint holds automatically. For $q\ge2$, choose $t_0$, alternate two colors until the final site, and there avoid the at most two forbidden colors. This gives an independent periodic mask on the integer line. Some translate retains at least $(N-3)/3$ of the $N-3$ interior positions, by averaging.

Within a single residue modulo $q$, the selected powers form one consecutive row with ratio $\alpha^{3q}=\beta^3$. Signs from the evaluation at $-\alpha$ can be absorbed by complementing individual free bits, up to translation. Rows in different residues add uniquely by independence of $1,\alpha,\ldots,\alpha^{q-1}$ over $\mathbb Q(\beta)$. For $1<t\le2$, the ordinary $k$-site row at $t$ has at least $t^k$ values. Indeed its ordered values have successive gaps at most one by induction, since the gap between the hulls of the two copies after appending a site is at most one, and its full span is $(t^k-1)/(t-1)$. Multiplying the row counts gives the lower bound by (4). The ordinary upper rate is $\log\beta$ since $M(P(X^q))=\beta$. Thus height three has exactly this limiting rate for every indicated radical.

For the degree-ten Lehmer polynomial $P$ and $q=2$, $P(X^2)$ is irreducible and $\beta^3<2$. Height two has limiting rate $(\log\beta)/2$ by its exact single-row formula and the ordinary rate at $\beta$. Height three recovers the full $\log\beta$ at the same input. This example and (1) explain the effect of the path restriction. The absolute positive exponent for (3) across all eligible multipliers remains open. The normalized largest coefficient of (3) also gives an equivalent test and controls the multiplicities of the uniform height-three paths. [Largest-coefficient theorem](the-largest-fibonacci-coefficient-in-a-cyclic-subset-sum.md)

```gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
if(!polisirreducible(subst(L,x,x^2)) || polsturm(L,[1,5/4])!=1 || polsturm(L,[5/4,+oo])!=0 || (5/4)^3>=2,error("radical"));
```

## More than half the ordinary exponent at each positive rate

Put $n=N-2$, so that $n$ is even, $m=n-1=N-3$, and $b-n$ is two or three at the logarithmic prime width in (5). Write $y=-x$, $Y=Y_n(x)=Y_n(y)$ and $I=|I_m(y)|$. Complementing the odd bits translates the two ordinary supports. Suppose that the order of $x$ exceeds $n$. For every integer $2\le R\le n/2$, put

```math
 B_R=\sum_{j=0}^R\binom{n+1}{2j},\qquad
 \tau_R=\frac{(R-1)^2}{2n(2n-1)}.
```

Then the following comparison counts distinct pairs of path endpoints:

```math
                     I^2\ge (Y-B_R)_+\,Y^{\tau_R}.                    \tag{6}
```

Color each run of ones in an ordinary word of length $n$ alternately with two colors. The first color is allowed on positions $0,\ldots,n-2$, the second on $1,\ldots,n-1$. A run touching either boundary has its orientation prescribed. The all-ones word obeys both prescriptions since $n$ is even. The two resulting path endpoints $(u,v)\in I_m(y)^2$ give the original endpoint $u+yv$. The $j$ runs of any given word are specified by $2j$ boundaries among $n+1$ choices. Hence at least $(Y-B_R)_+$ endpoints have a representative with more than $R$ runs.

Fix such a representative. At least $q=R-1$ of its runs avoid both boundaries. Among any $q$ of them let $L$ be the maximum number of runs of a common length. Their total length is at least $\sum_{h\ge0}(q-hL)_+\ge q^2/(2L)$ and at most $n$. Thus a single length $\ell$ occurs at a set $T$ of at least $q^2/(2n)$ starting positions. Switch the orientations of these runs independently, initially assigning each first position to the same color. Their changes to the first endpoint are a common nonzero scalar times $y^j$ for $j\in T$. The scalar is, up to sign, $(1-(-y)^\ell)/(1+y)$, which is nonzero by the order assumption. This produces at least $|S_T(y)|$ distinct pairs for the given endpoint, where $S_T$ denotes ordinary sums on the indicated sites.

The translation form of Shearer's inequality gives $\log|S_T(y)|\ge |T|\log Y/(2n-1)$. It applies to every nonempty mask and every nonzero multiplier. Pairs assigned to different endpoints are disjoint because $u+yv$ specifies the endpoint. This proves (6). [Subset sums on arbitrary masks, inequality (1)](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

In particular take any sequence of eligible primes with $b\to\infty$ and $\liminf b^{-1}\log Y_b(x)\ge s>0$. Choose $0<\eta<1/4$ so that the binary entropy $h(t)=-t\log t-(1-t)\log(1-t)$ satisfies $h(2\eta)<s$. Use $R=\lfloor\eta n\rfloor$. Then $B_R\le\exp(nh(2\eta)+o(n))$, whereas $Y\ge 2^{-(b-n)}Y_b(x)$. Consequently (6) gives

```math
 \liminf\frac{\log|I_{N-3}(-x)|}{b}
       \ge \frac{s}{2}\left(1+\frac{\eta^2}{4}\right).
```

As $s$ decreases to zero one may take $\eta$ of order $s/\log(1/s)$, giving an additive gain of order at least $s^3/\log^2(1/s)$ over $s/2$. This uses only sums in the original prime field.
