# The prime mean of long squaring paths from a fixed group of units

At a prime $p$ put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. On each squaring cycle of odd squarefree order $R>\sqrt p$, retain the vertices with nonempty weighted rank $B_a<\delta a$, where $0<\delta<1/2$. Fix a finite-dimensional Galois-stable rational subspace $V$ of $\overline{\mathbb Q}^{\times}/\mu_\infty$. Let $P_{p,V}(l)$ count maximal retained paths with at least $l$ vertices whose last vertex has its native algebraic label in $V$, summed over these orders. All vertices of such a path have labels in $V$ by the lifting of adjacent squarings. Use prime dyads $2^{n-1}<p<2^n$, in which $a$ is constant. [Squaring paths and their spectral cutoff](the-longest-failing-run-on-a-squaring-cycle.md)

Put $m=2^{l-1}$ and $A=a/m$. For every sequence with $m,A\to\infty$,
```math
 \mathbb E_p P_{p,V}(l)=C(V,\delta)A+O_{V,\delta}(1).
 \tag{1}
```
The sum of the Dirichlet eigenvalue counts at $1-\cos(\pi/(l+1))$ on these paths has the same leading term with error $o(A)$. At the half-logarithmic cutoff below, its error is also bounded. At rational $\delta$, the coefficient is a nonnegative rational multiple of
```math
                    \mathfrak S=\prod_{q>2,\ q\ {\rm prime}}
                                  \left(1-\frac{1}{q^2-1}\right).
```
It is positive precisely when $V$ contains the class of a nontorsion unit of intrinsic full weighted density below $\delta$. Thus at $l=1+\lfloor\frac12\log_2 a\rfloor$ the order $\sqrt a$ is sharp for each fixed $V$ with $C(V,\delta)>0$. The question for all sources is whether some positive threshold excludes every such contribution.

## The last native seed on a path

The finite-list argument cited below uses only a fixed upper bound on the log measure of a failing label. Throughout the range here the signed-support estimate gives that bound as $(\ln23)\delta/(2(0.67-\delta))$. Use a fixed normal number field $K$ containing representatives for a basis of $V$, and put $D=K(\mu_\infty)$. Every failing native label $x$ in $V$ has a unique seed $\gamma=x^j\in D$, where $j=[D(x):D]\le a$. As $\gamma$ ranges over a fixed finite list the allowed $j$ are coprime to $g_\gamma$, the largest radical exponent of $\gamma$ in $D$. Every such radical has degree $j$ over $\mathbb Q(\gamma)$. Write $b_\gamma=\inf_k H_k(\gamma)/k$, where $H_k$ is the largest passing mask size with the empty word included at zero. The lane profile $F_\gamma(u)$ is $u$ times the linear interpolation of $H_k(\gamma)$ at $k=1/u$. When $b_\gamma<\delta$, the set $I_\gamma$ where $0<u<1$ and $F_\gamma(u)<\delta$ is a finite union of intervals containing an initial interval. For nonempty ranks, all $j/a$ in a sufficiently small initial interval fail. On each compact interval away from zero the full and nonempty ranks differ by $O(1)$, and the slopes at the cutoff are nonzero. For $b_\gamma\ge\delta$ every such radical has nonempty rank at least $\delta a$. [Finite list, lane formula and endpoint estimates](counting-failing-weighted-multipliers-in-a-fixed-multiplicative-group.md)

For a run starting at $x$, its last vertex lifts to $y=x^m$. If $x^j=\gamma$ is the first canonical seed then the last seed and index are
```math
 s=\frac{j}{(j,m)},\qquad \eta=y^s=\gamma^{m/(j,m)}.
```
Indeed over $D$ the radical conjugates of $x$ differ by exactly $\mu_j$ and their $m$-th powers give exactly $s$ distinct conjugates. Both displayed seeds belong to the fixed list. The ratio $h(\eta)/h(\gamma)=m/(j,m)$ of their positive absolute heights is bounded. Hence $s\ll_V A$, with the threshold understood as fixed. A coarse upper bound for the mean number of endpoints, including those inside longer paths, is $O_{V,\delta}(1+A)$ for every $l$. Each of the $O(1+A)$ irreducibles $P_\eta(T^s)$ has prime-mean root count $1+o(1)$ uniformly here by effective Chebotarev and the orbit-counting lemma. [Prime averaging on polynomial-size radical levels](prime-moments-of-the-failing-weighted-masks-in-a-fixed-multiplicative-group.md#quantitative-prime-averaging-at-this-width)

For a maximal path, $s$ is odd when $m\to\infty$. If $s$ were even, the successor under squaring would have seed $\eta$, index $s/2=o(a)$, and would still fail since $b_\eta<\delta$. For odd $s$, the successor has seed $\eta^2$ and the same index $s$. Thus the possible terminal seeds are exactly those with
```math
                         b_\eta<\delta\le b_{\eta^2}.
```
The native test also detects the successor when it passes. For these seeds its polynomial has degree $O(s)$ and bounded measure. The nonzero resultants against all signed words of width $a$ have log size $O(s\ln a+a)=o(\ln p)$, so its binary fibers agree with the native ones.

## Recovering a whole path from one odd radical index

For a terminal seed $\eta$, write $v=v_2(g_\eta)$ and take the finitely many branches $\lambda$ in $D$ with $\lambda^{2^v}=\eta$. Retain pairs $(\eta,\lambda)$ up to simultaneous Galois conjugacy. The integer $g_\lambda$ is odd, and it has the same odd prime divisors as $g_\eta$, by Bézout and the availability of roots of unity in $D$. The intrinsic densities satisfy $b_z\le b_{z^k}$ for every fixed positive integer $k$. Indeed a passing full mask restricts to passing full masks in all $k$ residue classes. Thus every branch and intermediate root down to $\eta$ has density strictly below $\delta$.

Fix odd $s$ coprime to $g_\eta$. Work in the subgroup $H_p$ of all elements of odd squarefree order in $\mathbb F_p^\times$. Squaring permutes this subgroup. Its endpoints at seed $\eta$ and index $s$ correspond bijectively to the scalar roots $z\in H_p$ of the branch equations $z^s=\lambda$ by $y=z^{2^v}$. Indeed the unique inverse of $y$ under the $2^v$-power map has $s$-th power equal to the unique corresponding inverse of $\eta$. All choices of conjugates are included once. The prime reductions distinguish the canonical pairs, since different irreducible polynomials here have nonzero resultants of log size $O(a^2)\ll\ln p$.

After these $v$ inverse steps, the remaining inverse steps have canonical seed $\lambda$ and indices $s,2s,\dots,ms/2^v$. The finite bridges before them have bounded seed and index $s=o(a)$, so all fail. For the remaining steps observe
```math
                      F_\lambda(u/2)\le F_\lambda(u)\qquad(0\lt u\le1).
```
Split a lane of length $k$ into two contiguous parts of lengths $\lfloor k/2\rfloor,\lceil k/2\rceil$. Subadditivity bounds its full optimum by the sum of theirs. Applying this to the two adjacent lengths interpolating $2/u$ gives the displayed inequality, since the resulting half lengths are the adjacent lengths interpolating $1/u$. Consequently the first vertex of the forward path determines the profile test for all those steps. Up to $O(1)$ possible indices $s$ per branch, the path has length at least $l$ exactly when
```math
                         \frac{s}{2^v A}\in I_\lambda .
 \tag{2}
```
For details, if the largest radical index is at least $a$, that vertex has full rank. Otherwise only boundedly many halvings of its index lie outside the initial interval where all ranks fail. At these steps a discrepancy requires the profile to be within $O(1/a)$ of $\delta$. The finitely many nonzero slopes confine $s$ to finitely many intervals of bounded length. At a positive candidate in (2), the polynomials of the proposed radicals through the $l$ vertices have degrees $O(a)$ and bounded measures. Their signed resultants give the same native fibers after reduction. The exception of order at most $\sqrt p$ affects $o(A)$ in the mean as shown below.

## The local density for odd squarefree order

For a single branch $\lambda$ take Haar-random elements of the absolute Galois group fixing $\lambda$. On compatible radicals of $\lambda$ they act by $t\mapsto Ut+b$ in profinite affine coordinates. This image is open. Choose a finite set of primes $S$ containing $2$, the prime divisors of $g_\eta$, and the primes dividing a principal congruence level contained in the image. Outside $S$ the local coordinates are independent and Haar-uniform. At an odd $q$ write $d=v_q(U-1)$ and $w=v_q(b)$. The local contribution to the number of $s$-th preimages in the permitted subgroup is one for $d=0$. For $d\ge1$ it is
```math
 \begin{cases}
  \mathbf1_{w\ge d-1},&q\nmid s,
  \\ q\,\mathbf1_{w\ge d},&q\mid s .
 \end{cases}
```
Indeed the local subgroup has order $q$ and consists of the $q^{d-1}$-th powers of the $q$-primary component. When $q\mid s$ the target must have trivial component and there are $q$ choices. At $q=2$ the component must be trivial, giving $\mathbf1_{w\ge d}$ since $s$ is odd. In these tests $w\ge k$, for $k\le d$, means the target has a scalar $q^k$-th root. Conditioning on one branch label being fixed gives the correct expectation for the sum over its conjugates, since the fixed-label condition has probability the reciprocal of its degree. [Openness for one unit](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#choosing-the-fixed-factor-independently-of-the-ramified-primes)

For $q\notin S$, conditional on $d\ge1$, averaging over $b$ gives $q^{1-d}$ in **both** cases. The probability that $d=k\ge1$ is $q^{-k}$. The unconditional local factor is therefore
```math
                 1-\frac1{q-1}+\sum_{k\ge1}q^{1-2k}
                       =1-\frac1{q^2-1}.
```
Let $W=\prod_{q\in S}q$. For $t\bmod W$ define $c_\lambda(t)=0$ when $(t,2g_\eta)>1$. Otherwise let it be the expectation of the product of the above local contributions at the primes of $S$, using $s=t$ for the divisibility tests. Every such expectation is positive and rational. To see this, partition the open affine image at $S$ into finitely many cosets of a principal congruence group. In each coset the coordinates $U,b$ are independent uniform on their respective local balls, independently across $S$. The probabilities for the finitely many valuations below the level are rational, and the higher-valuation tails are geometric. In the identity coset choose $v_q(U-1)$ exactly the congruence exponent and $b$ divisible by that power at every $q\in S$ to get strict positivity. Enlarge the level at two to at least two if necessary. The contribution per branch to $C(V,\delta)$ is
```math
       2^v |I_\lambda|\,
       \frac1W\sum_{t\bmod W}c_\lambda(t)
       \prod_{q\notin S}\left(1-\frac1{q^2-1}\right).
 \tag{3}
```
The interval lengths are rational at rational thresholds. If one subcritical seed exists in $V$, repeated squaring eventually raises its intrinsic density to at least $\delta$: its absolute height doubles each time, while the extraction bound gives a fixed upper measure for every subcritical seed. The last subcritical seed is terminal and (3) is positive. Conversely a nonzero summand requires a subcritical seed.

## Passing the local calculation to the dyad

The squarefree-order test can be truncated with an error smaller than any inverse power of $a$. For each scalar root $z^s=\lambda$ and each odd prime $q$, a failure at $q$ is possible only if $k=v_q(p-1)\ge2$. For $q=2$ allow $k\ge1$. Expand the indicator that no local test fails by inclusion–exclusion over the failing prime powers $q^k$, always imposing the exact valuation. Only one $k$ can contribute for each $q$. The terms are indexed by integers $d$ in the set $\mathcal D$ whose exponents at odd primes, when nonzero, are at least two, with arbitrary exponent at two. A nonzero term requires $d\mid p-1$.

For every fixed $0<t<1/2$, in dyads $X<p\le2X$ one has
```math
       \mathbb E_p\sum_{\substack{d\in\mathcal D\\d\mid p-1}}d^t\ll_t1 .
```
For $d\le\sqrt X$ apply Brun–Titchmarsh and the convergence of $\sum_{d\in\mathcal D}d^t/\varphi(d)$ by its Euler product. For $d>\sqrt X$ count all multiples, which costs $O((\ln X)\sum_{d\in\mathcal D,\ d>\sqrt X}d^{t-1})=o(1)$. To see this, replace $t$ in the convergent series by any $t'$ between $t$ and $1/2$. The same moment bound holds in the Haar model since the probability of $U\equiv1\bmod d$ is $1/\varphi(d)$ before conditioning on a label, and conditioning costs at most its degree. The absolute expected tail of the inclusion–exclusion beyond $d=B$ is therefore $O_\lambda(sB^{-t})$, using the trivial bound $\deg(P_\lambda)s$ for the number of roots. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Take $B=a^J$ with $J$ fixed. A term at $d\le B$ is determined in a fixed-seed radical splitting field at level dividing $`s d\,\mathop{\mathrm{rad}}(d)`$. The factor $`d\,\mathop{\mathrm{rad}}(d)`$ detects the exact valuations, and radicals of $z$ of exponent dividing $d$ decide whether its corresponding component passes. These fields have degree and root discriminant bounded by powers of $a$ depending on $J$ and the fixed seed. The uniform effective Chebotarev estimate gives an error $O_N(a^{-N})$ for each conjugacy-invariant root count at these polynomial levels, for arbitrarily large fixed $N$. In particular the $a^J$ terms can all be summed with an error smaller than any prescribed inverse power of $a$. Summing over at most $O(a)$ indices and then choosing $J$ sufficiently large controls the two truncation tails to the same precision. At every unrestricted good prime the ordinary root count averaged over translations is one, even when $q\mid s$. This justifies evaluating the full Haar mean by the local factors of (3). [Effective prime averaging in the radical fields](prime-moments-of-the-failing-weighted-masks-in-a-fixed-multiplicative-group.md#quantitative-prime-averaging-at-this-width) · [Thorner and Zaman, Theorem 1.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=3)

For the order restriction the fixed branch seeds have a reduction of order at most $Y=\sqrt X/\ln X$ on at most an $O_\lambda((\ln X)^{-2})$ fraction of the primes, by the norm product. An order in $(Y,\sqrt{2X}]$ supplies a divisor of $p-1$ there. Ford's Theorems 1(v) and 6 give a dyadic exceptional proportion $O(u^\kappa)$, where $\kappa=1-(1+\ln\ln2)/\ln2>0$ and $u=\ln(\sqrt{2X}/Y)/\ln Y=O((\ln\ln X)/\ln X)$. The hypotheses $Y\le\sqrt{2X}$ and $2Y\le\sqrt{2X}\le Y^2$ hold for large $X$. As $\ln X\asymp 2^a$, both exceptional proportions remain $O_N(a^{-N})$ after multiplication by the $O(a^2)$ trivial root-count bound. Each radical has order at least its seed order. [Ford, Theorems 1(v) and 6](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf)

Finally count the indices in (2) by residue classes modulo $W$. There are finitely many intervals and exceptional boundary indices. Each such index has bounded prime mean by irreducibility and effective Chebotarev. The rounding and boundary cost is therefore $O_{V,\delta}(1)$, proving (1).

For the spectrum, a path of length $h$ contributes its $k$-th eigenvalue below or at the specified cutoff precisely when $h\ge k(l+1)-1$. Its maximal length is $\log_2 a+O_{V,\delta}(1)$ by the seed ratio and $s\ge1$. For $k\ge2$ sum the coarse bounds $O_{V,\delta}(1+a/2^{k(l+1)-2})$ over the possible $k$. The difference between the eigenvalue mean and the first-mode mean is thus $O_{V,\delta}(a/2^{2l}+1+(\log a)/l)=o(A)$ as $m,A\to\infty$. In particular it is bounded at the stated half-logarithmic cutoff.
