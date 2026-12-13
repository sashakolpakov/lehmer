# Escape speed with one pair of nonreal expanding conjugates

Let $\alpha$ be an algebraic unit whose only conjugates outside the unit circle are a nonreal pair $z,\overline z$. Put $z=R e^{i\theta}$, $H=\ln M(\alpha)=2\ln R$ and $L=\ln(1/H)$. Use the additive walk that holds half the time and otherwise takes a uniformly chosen signed power from the first $n$ sites. Its limiting expected word distance per step $v(\alpha)$ exists by the same Poissonization and subadditivity argument as for a real Salem number. For fixed $\alpha$ with $H<\ln2$, reduction at every sufficiently large admitting prime gives the same distances at $n=\lfloor\log_2p\rfloor$. [Limit and prime transfer](the-leading-escape-speed-at-salem-numbers-near-one.md#a-limit-and-its-prime-transfer)

Here is a condition on just one finite rotation orbit. Set $k=\lceil H^{-1/2}\rceil$. Assume that the largest angular gap, in radians, among the $k$ points $e^{ij\theta}$, $0\le j<k$, is at most $A/k$ for some $A$. For $H$ sufficiently small in terms of $A$,

```math
        \frac{H}{L+\ln L+O(1)}
        \ \le\ v(\alpha)\ \le
        \ \frac{H}{L-4\ln L-O_A(1)}.
```

In particular the leading constant is one along any such family with $H\to0$ and fixed $A$, taking the width limit first at each source. The hypotheses place no bound on the degree or the number of conjugates on the unit circle. The result is conditional on the specified conjugate configuration and angular gap. A two-power construction gives an upper leading coefficient of $3/2$ for every expanding angle. Existence of units in this class with measures tending to one remains open. [All expanding angles](a-two-power-alphabet-for-all-complex-expanding-angles.md)

## A square covering by single powers

Choose $m=\lfloor\ln(H^{-1/2}L^{-2})/\ln R\rfloor$ and $B=R^m$. Use the square $Q=[-a/2,a/2]^2$ in the expanding plane with $a=6/5$. There is a set $`D\subseteq\{0,1,z,\ldots,z^{m-1}\}`$ with

```math
        z^m Q\subseteq D+Q,\qquad |D|\le B^2(1+C_A/L^2).
```

First consider any complex point $u$ with $1.1\le|u|\le0.9 B$. Take $k$ consecutive exponents in $[0,m)$ containing $\lfloor\log_R|u|\rfloor$. Their radii are within a multiplicative factor $R^{k+1}=1+O(\sqrt H)$ of $|u|$. Their phases form a rotation of the orbit in the hypothesis. One power therefore approximates $u$ to absolute Euclidean error at most $C_A B\sqrt H\le C_A/L^2$.

Tile the plane by axis-aligned squares of side $\ell=a-2C_A/L^2$ centered on $\ell\mathbb Z^2$. Keep the centers of the squares meeting $z^mQ$. Each nonzero center has radius at least $1.1$ and at most $a B/\sqrt2+O(1)\le0.9B$ once $H$ is sufficiently small. Replace it by one approximating power and keep zero for the central tile. Every retained tile then lies inside the translate of $Q$ by its replacement. Their union is contained in a fixed-radius neighborhood of the rotated square of side $aB$. Its area is at most $a^2B^2+O(B+1)$. Dividing by $\ell^2$ bounds the number of centers as claimed.

Iterating the square inclusion gives an approximation within $Q$ for every target in $z^{mM}Q$ using a single digit from $D$ per block of $m$ sites. For each element of $D$ fix its actual power word. These choices define its readings at the other conjugates as well.

## Counting atypical approximations

For small $H$ the peak of the native $n$-step law is at most $\exp[-nH(1-Ce^{-c/H})]$ with absolute constants. The Gaussian integral proof for the real case also gives this for an arbitrary nontorsion algebraic unit. In detail, for any integer $r$ use the stride $s=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]$. Such a stride exists by the increasing divisibility iteration starting at $r$, stopping by $r\deg\alpha$. Then $\ln M(\alpha^s)=rH$. Use Hölder on the $r$ groups of arithmetic progressions described in the power-field proof, with Gaussian parameter $\sigma^2=2r/\pi^2$ for this walk. The $e$ progressions within each group have independent Haar characters on their direct-sum lattices. The integrated bound is at most $(A_{\sigma e^{-rH}}/A_\sigma)^{n/r}$, where $A_s=\sum_{\ell\in\mathbb Z}\exp(-\ell^2/(2s^2))$. Poisson summation with $r$ nearest to $1/(2H)$ gives the peak estimate. Counting signed multiplicity vectors in a word ball gives the displayed lower bound for $v(\alpha)$. [Power-field decomposition and Gaussian determinant bound](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Application to this walk and the ball count](the-leading-escape-speed-at-salem-numbers-near-one.md#concentration-at-a-single-native-endpoint)

Take $M=\lfloor n/m\rfloor-1$. A walk endpoint $X$ may first be reduced into $z^{mM}Q$ by subtracting integer multiples of the two powers at indices $mM-j_0$ and $mM-j_0+1$. Indeed $1,z$ span the real plane. Round coefficients in the basis $z^{-j_0},z^{1-j_0}$ of the normalized plane, taking $j_0$ large enough that the centered rounding cell is inside $Q$. The sum of the absolute coefficients has bounded expectation at fixed $\alpha$, since $\mathbb E|X|/B^M=O_\alpha(1)$ in the expanding plane by geometric summation of the step sizes. There are $O_\alpha(n^2)$ possible coefficient pairs, using the deterministic bound $|X|\le nR^n$.

In the neutral coordinates let $U$ be the closed symmetric convex hull of all the neutral power vectors. Use its norm on their real span. Choose the $M$ digits independently and uniformly from $D$. Against each functional of dual norm one, the digit summands are bounded by one. Their mean sum is $O_\alpha(1)$ uniformly in $M$ by geometric summation at each neutral conjugate $\zeta$, since $\zeta^m\ne1$. Hoeffding's inequality and a fixed finite half-net of the dual unit sphere give at most

```math
        C_\alpha |D|^M\exp(-c\epsilon^2 M)
```

digit strings whose neutral sum has norm above $\epsilon M$, for all large $M$. The constant $c>0$ is absolute. When there are no neutral conjugates every string satisfies the desired norm bound.

For each such string and fixed top coefficient pair, the walk endpoints it can approximate within $Q$ lie in a translated bounded square at the expanding complex place and in boxes of side $O_\alpha(n)$ in all remaining real coordinates. The order lattice has only polynomially many such points in $n$ at fixed $\alpha$. Multiplying by the peak bound shows the probability of admitting even one bad approximation tends to zero if

```math
       c\epsilon^2>\ln(|D|/B^2)+CmH e^{-c'/H}.
```

One can take $\epsilon=C'_A/L$. Every target has an approximation after the top adjustment. The exceptional targets contribute $o(n)$ to expected distance since a walk of $n$ steps has distance at most $n$.

## Restoring the other conjugate readings

On good targets the residual has neutral norm at most $\epsilon M$ plus a random term of expectation $O_\alpha(\sqrt n)$ from the original walk and its top adjustment. Take finitely many powers at late but fixed indices whose neutral vectors and their negatives have convex hull containing $\tfrac12 U$. This is possible by compactness, since a rotation orbit has the same closure after any finite segment is removed. Correct the residual in neutral coordinates with at most twice its neutral norm plus $O_\alpha(1)$ signed steps, by rounding real coefficients from that finite list. At all contracting conjugates this creates an arbitrarily small multiple of the step cost by taking the starting indices late enough. Prior contracting readings have bounded expected norm, by geometric summation and the single-use digits.

The new expanding error is $O_\alpha(n)$ deterministically. The same square covering corrects it to bounded size using $O_\alpha(\ln(2n))$ low blocks, contributing only $O_\alpha(\ln(2n))$ to the other coordinates. Finally use the integral power basis of the order to remove the residual exactly. Its coefficient one-norm is bounded by a source-dependent constant times the sum of its embedding norms. Taking the fixed neutral correction indices late enough first absorbs that constant on every contracting coordinate. Thus the total expected cost is at most $M(1+O(\epsilon))+o_\alpha(n)$, with an absolute constant in the $O(\epsilon)$ term. Since $mH=L-4\ln L+O(H)$, this proves the upper bound. Terms that depend on $\alpha$ disappear only after taking the width limit at that source.
