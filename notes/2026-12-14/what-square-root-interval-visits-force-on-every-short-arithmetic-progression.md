# What square-root interval visits force on every short arithmetic progression

Let $w$ tend to infinity with $w\le C\ln p$ at a prime $p$. Suppose $x\in\mathbb F_p^\times$ has order at least $w$ and some nonzero scalar multiple of at least $\eta w$ of the powers $1,x,\ldots,x^{w-1}$ lies in a translated interval of diameter $R$. Here $C>0$ and $0<\eta\le1$ are fixed. The interval can wrap around zero. A dilation of the interval can be absorbed into the common scalar.

* If $R\le\sqrt p$, then for every positive stride $k$ with $m=\lfloor w/k\rfloor$ sufficiently large, the first $\lfloor\exp(c_\eta\sqrt{\ln m})\rfloor$ powers of $x^k$ have **all their binary subset sums distinct**.
* If $R\le p^\theta$ for a fixed $0<\theta<1/2$, the same holds for the first $\lfloor m^{\kappa}\rfloor$ powers of $x^k$, for some $\kappa=\kappa(\eta,\theta)>0$.

These conclusions hold simultaneously for all strides at every sufficiently large prime under the hypotheses. Translating a progression of exponents preserves distinctness. The exponent in the second assertion can always be taken below $1/4$. Both assertions allow arbitrarily small fixed visit density. They exclude such relations on progressions lying anywhere within either the doubly logarithmic or the full logarithmic window. A positive rate on the entire original window for every eligible multiplier remains open. [Earlier every-prime tests on visit patterns](which-square-root-interval-visit-patterns-force-binary-growth-at-every-prime.md) · [Earlier density-one square-root estimate](../2026-12-13/dense-visits-to-a-square-root-interval-force-distinct-binary-sums.md)

## The algebraic exclusion and its consequence for binary sums

In fact no nontorsion algebraic unit $\alpha$ of degree $d$ and logarithmic Mahler measure $H\le\ln(2w)$ can reduce to $x$ if
```math
 d\le\exp(c_\eta\sqrt{\ln w})\quad(R\le\sqrt p),\qquad
 d\le w^{\kappa}\quad(R\le p^\theta).
```
Reduction means that the minimal polynomial of $\alpha$ vanishes at $x$ modulo $p$. We prove this assertion below.

To deduce the first two claims, take a residue class of the visit indices modulo $k$ with visit density at least $\eta$. In its own coordinates it is a window of length $m$ or $m+1$ with multiplier $x^k$ and a new common scalar. Its order is at least $\lceil w/k\rceil$. A binary collision on the indicated prefix gives a nonzero signed polynomial vanishing at $x^k$. Remove an initial monomial and adjust the sign to make it monic with constant term $\pm1$. At least one monic irreducible factor vanishes at the mark. Its degree is below the prefix length and its log measure is at most half the logarithm of that length by Jensen and Parseval. A root of unity of degree $d$ has order at most $2d^2$, because $\varphi(q)\ge\sqrt{q/2}$. Such a root cannot reduce to the required order for these lengths. The factor therefore contradicts the algebraic exclusion in its lane.

## Two short differences and a common divisor

First change to powers with no torsion quotients of distinct conjugates. Choose $u\ge1$ minimizing $e=[\mathbb Q(\alpha^u):\mathbb Q]$, set $E=\mathbb Q(\alpha^u)$, $g=d/e$ and let $\nu$ be the relative norm of $\alpha$ to $E$. All the $g$ factors of $\nu$ differ from $\alpha$ by roots of unity. Thus $\alpha^g/\nu$ is a root of unity in $\mathbb Q(\alpha)$ of order $h\le2d^2$. Put $b=gh\le2d^3$. Since $\beta=\alpha^b=\nu^h\in E$, minimality gives $\mathbb Q(\beta^j)=E$ for every $j\ge1$. Write $H_0=\ln M(\beta)=beH/d\le bH$. [Relative norm and stable degree](the-rational-degree-series-at-bounded-stable-degree.md#the-finite-list-of-polynomials-before-substitution)

Pass to a lane modulo $b$ of visit density at least $\eta$. Its length $M$ differs from $w/b$ by at most one. In both degree ranges $M$ tends to infinity and $b=o(w)$. The multiplier is now $y=x^b$. Subdivide the original interval into at most four pieces and retain visits to one piece of diameter at most $\sqrt p/3$ and at most $R$. Integer representatives $z_i$ of the retained visits lie in this one interval and satisfy $z_i\equiv c y^i\pmod p$ for the same nonzero $c$.

There are positive integers $t,l$ bounded solely in terms of $\eta$ and a set $I\subset[0,M)$ of size at least $\delta_\eta M$ such that $i,i+t,i+l,i+t+l$ are retained for every $i\in I$. Indeed in a set of density $\delta$ partition into blocks of length $\lceil4/\delta\rceil$. The total number of within-block pairs is at least the number of sites minus the number of blocks, hence at least $\delta M/2$ for large $M$. Some bounded positive difference thus has a positive density of starting sites. The new density is at least $\delta^2/10$. Apply this observation twice, first to the visits and then to the starting sites. One may take $\delta_\eta=\eta^4/256000$. The bounded differences are smaller than the order of $y$ for large $w$.

Write $u_i=z_{i+t}-z_i$ wherever the pair exists. The nonzero integers $u_i$ have magnitude at most $\sqrt p/3$. For $i\in I$, the ratios $u_{i+l}/u_i$ agree modulo $p$. They are equal as rational numbers because two cross products differ in absolute value by less than $p$. Write their common value as $A/B$ in lowest terms, $B>0$, and $D=\max(|A|,B)$. The norm of $B\beta^l-A$ is a nonzero multiple of $p$. Indeed a rational power-value $\beta^l$ would be a rational algebraic unit, hence $\pm1$, and evaluation modulo $p$ gives $B y^l=A$. Bounding each conjugate gives
```math
                    p\le (2D)^e\exp(lH_0).
```
For each $i\in I$, both $u_i=Bv_i$ and $u_{i+l}=Av_i$ with the same integer $v_i$. Hence $|v_i|\le R/D$. All $v_i$ reduce to one common nonzero scalar times $y^i$. In particular every $j\in I+I$ gives a representative of a common scalar times $y^j$ of magnitude at most $W=R^2/D^2$, by multiplying the two appropriate $v_i$. This divisor saving is used twice at the square-root endpoint. [Square-root cross products and rational slopes](which-square-root-interval-visit-patterns-force-binary-growth-at-every-prime.md#ratios-determined-by-differences-of-indices)

## The finite comparison on an arithmetic progression in the index sumset

Suppose $a_0+sj\in I+I$ for $T$ members of $0\le j<e$, with $s\ge1$. Their scalar multiples of $y^{sj}$ have integer representatives of magnitude at most $W$. The corresponding native powers of $\beta^s$ are linearly independent since $\beta^s$ has degree $e$. Put
```math
   Z=\frac{p^{1/e}}{2e}\exp\!\left(-\frac{(e-1)sH_0}{e}\right),
   \qquad h_0=\lfloor Z\rfloor .
```
Assume $T,h_0\ge1$. Assign each power an integer digit from zero through $h_0$. Distinct assignments have a nonzero native difference of absolute norm at most $(e h_0)^e\exp((e-1)sH_0)<p$, by bounding the maximum exponent at each embedding. All their residues are therefore distinct. The integer representatives of their scaled sums have spread at most $2T h_0 W$, which gives $(h_0+1)^T\le2T h_0 W+1$. Each $v_i$ is nonzero, so $W\ge1$. Combining this with $h_0+1>Z$ and the height bound for $D$ gives
```math
 2\ln R\ \ge\ \frac{T+1}{e}\ln p-\frac{2lH_0}{e}
       -\frac{(T-1)(e-1)sH_0}{e}
       -(T-1)\ln(2e)-\ln(12T).                                    \tag{1}
```
All that is needed from additive combinatorics is a progression with enough represented indices and a sufficiently short step.

At $R\le\sqrt p$, the Croot–Łaba–Sisask theorem on arithmetic progressions in sumsets gives a complete progression in $I+I$ of length $L\ge\exp(c_0\sqrt{\ln M})$, for a $c_0>0$ depending only on $\delta_\eta$. The common difference is at most $2M/(L-1)$. Choose $c_\eta>0$ small enough that $L/(d^2\ln(2w))$ tends to infinity whenever $d\le\exp(c_\eta\sqrt{\ln w})$. This is possible since $b\le2d^3$ gives $\ln M=(1-o(1))\ln w$. Take the first $e$ terms, giving $T=e$. Here $e^2sH_0\ll d^2 wH/L=o(\ln p)$, $e^2\ln(2e)=o(\ln p)$ and $lH_0=o(\ln p)$. These bounds also ensure $Z\to\infty$. The right side of (1) exceeds $\ln p$ for all large $w$, since its main term is $(1+1/e)\ln p$ and its error is $o((\ln p)/e)$. This contradiction proves the first exclusion. [Croot, Łaba and Sisask, Theorem 1.1](https://arxiv.org/abs/1103.6000)

The same proof gives a uniform upper bound for the fraction of powers of a marked unit that can be captured, even when the degree varies. At $R\le\sqrt p$ and $H\le\ln(2w)$ it gives
```math
  \eta\ \ll_C
    \left(\frac{\ln(2d)+\ln\ln(3w)}{\sqrt{\ln(2w)}}\right)^{1/4}.      \tag{2}
```
Indeed suppose this bound fails with a sufficiently large implied constant. Then $d=\exp(O(\sqrt{\ln w}))$, $\ln M=(1-o(1))\ln w$, and $\eta^{-1}\ll(\ln w)^{1/8}$. The two pair selections still apply uniformly, with $t\ll\eta^{-1}$ and $l\ll\eta^{-2}$. The cited sumset theorem gives $\ln L\ge c\eta^4\sqrt{\ln M}-\ln\ln M$. Increasing the implied constant in (2) makes this at least $3\ln(2d)+4\ln\ln(3w)$. All three endpoint error estimates above follow, including $lH_0=o(\ln p)$, giving the same contradiction.

The argument can also be applied directly in a stride lane when the original marked polynomial is a high-degree substitution. For example, if $Q(T^k)$ is irreducible and marked, $x^k$ is marked by $Q$. The window to use in (2) has length $\lfloor w/k\rfloor$ or $\lceil w/k\rceil$, and the degree to use is $\deg Q$. This gives a quantitative obstruction even if $k\deg Q$ exceeds the degree range for a direct application.

## Below the square-root endpoint

Here an almost full progression suffices. Fix $\xi=(1-2\theta)/2>0$. For any fixed $\delta>0$ there is $\lambda=\lambda(\delta,\xi)>0$ with the following property. If $I\subset[0,M)$ has size at least $\delta M$ and $L=\lfloor M^\lambda\rfloor$, there is a positive step $s\le M/L$ such that for every integer $1\le E'\le L$ some $E'$-term progression of step $s$ has at least $(1-\xi)E'$ of its entries in $I+I$.

For a proof work in $\mathbb Z/(4M)$. Write $g=1_I$, $\gamma=|I|/(4M)$, and $`f=g*g`$ using normalized convolution. Then $0\le f\le\gamma$, its mean is $\gamma^2$, and the set where $f\ge\gamma^2/2$ has density at least $\gamma/2$. For a parameter $\tau>0$ the frequencies with $|\widehat g|\ge\tau$ number at most $r\le1/\tau^2$. The remaining part of $f$ has squared normalized $L^2$-norm at most $\tau^2\gamma$ by Parseval. Take $\lambda=1/[4(1+\lceil1/\tau^2\rceil)]$. By simultaneous Dirichlet approximation to the large frequencies divided by $4M$, there is $1\le s\le\lceil M^{2\lambda}\rceil^r$ such that each moves by at most $M^{-2\lambda}$ modulo one. Thus $sL=o(M)$ and
```math
   \max_{0\le j\lt L}\|f(\cdot+js)-f\|_2
       \le 2\pi L M^{-2\lambda}+2\tau\sqrt\gamma .
```
For the large frequencies one uses $\sum|\widehat g|^2=\gamma$, and for the others the triangle inequality. On a point where $f\ge\gamma^2/2$ and $f(\cdot+js)=0$ the absolute difference is at least $\gamma^2/2$. Taking $\tau=(\delta/4)^2\sqrt\xi/16$ gives an upper bound $72\tau^2/\gamma^4<\xi$ on the mean fraction of missing shifts, averaged over that set of starting points and $0\le j<E'$, for all sufficiently large $M$. This proves the assertion by averaging. A positive starting point for $f$ has an integer representative in $[0,2M)$, and $sL=o(M)$ ensures there is no wrap around the group.

Apply the lemma with $\delta=\delta_\eta$ and take $\kappa=\lambda/16$. In particular a numerical exponent for the polynomial length is determined entirely by $\eta$ and $\theta$. For $d\le w^\kappa$ we have $M\gg w^{1-3\kappa}$, so $L/(d\ln(2w))\to\infty$. Set $E'=e$, giving $T\ge(1-\xi)e$. Now $e sH_0\ll dwH/L=o(\ln p)$, $e\ln(2e)=o(\ln p)$ and $H_0\le2d^3 H=o(\ln p)$. Also $Z\to\infty$. The main term in (1) is at least $(1-\xi)\ln p$, which strictly exceeds $2\theta\ln p$ by a fixed proportion. This proves the second exclusion.

At the square-root endpoint the full progression supplies the additional $1/e$ in (1). Below square root the fixed margin $1-\xi-2\theta$ permits a polynomial progression length.
