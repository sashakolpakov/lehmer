# The longest failing run on a squaring cycle

For a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$. At a nonzero multiplier $x$, let $D_a(x)$ be the largest number of positions in its first $a$ powers on which all binary subset sums are distinct. Let $B_a(x)$ be the maximum size under the nonempty weight cap, so $D_a(x)\le B_a(x)$. Squaring permutes the generators of every fixed cyclic subgroup of odd order. On each cycle, the reverse direction takes the unique square root within that subgroup.

**At every sufficiently large prime**, for each $y$ of odd order at least $n$, one of its successive square roots $z=y^{1/j}$ in its subgroup satisfies
```math
 D_a(z)\ge 0.01a,\qquad j=2^i\le\max(1,0.00075a).
```
The coefficient $0.00075$ improves to $0.000563$ using the published degree-54 computation below. Index one means $z=y$. The fraction and the index in this statement are independent of the prime and the order. At any sufficiently small fixed $\delta>0$, the same conclusion holds with threshold $\delta a$ and index at most $\max(1,6\delta e^{-w}a)$, where
```math
 b=0.67,\qquad s=\tfrac12\ln23,\qquad
 U=\frac{s\delta}{b-\delta},\qquad w=(2/U)^{1/3}.
 \tag{1}
```
The explicit estimate applies whenever $0<\delta<b$ and $w\ge3$.

A sublinear bound on $j$ at **one fixed** positive threshold would solve the uniform problem. It would suffice to establish it on a set of primes of relative density one, for the weighted rank, only at odd squarefree orders above $\sqrt p$. The run length in squaring steps is logarithmic in the index $j$.

## Lifting the two ends of a run together

Take $0<\delta<b$ and any run of $\ell\ge1$ multipliers $x_i=x_0^{2^i}$, $0\le i<\ell$, with orders at least $n$ and $D_a(x_i)<\delta a$. At each vertex there is a binary collision. Its nontorsion unit label has monic irreducible polynomial $f_i$, degree $d_i\le D_a(x_i)<\delta a$ and logarithmic Mahler measure $H_i<U$. The latter inequality is (1) of the signed-support covering estimate rearranged using $\lceil s/H_i\rceil\le 1+s/H_i$. The signed lift also gives $M(f_i)\le\sqrt a$. [Covering estimate](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md) · [Prime-field signed lift](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Choose any root $\alpha$ of $f_0$. Then $\alpha^{2^i}$ is a root of $f_i$ for every $i$ in the run. At each adjacent pair $p$ divides the resultant of $f_i(T)$ and $f_{i+1}(T^2)$. Its absolute value is bounded above by
```math
  \|f_{i+1}\|_1^{d_i}M(f_i)^{2d_{i+1}}\le
       (2^a\sqrt a)^a(\sqrt a)^{2a}\lt p
```
for all sufficiently large $p$, since $\ln p\asymp2^a$. The coefficient bound follows by expanding the product over roots. The resultant therefore vanishes and irreducibility proves the assertion inductively. Only a single squaring is transferred at each step. The prime threshold is independent of the length of the chain.

Write $m=2^{\ell-1}$, $\beta=\alpha^m$, $F=\mathbb Q(\beta)$, $d=[F:\mathbb Q]$ and $e=[\mathbb Q(\alpha):F]=d_0/d$. Write $h$ for absolute logarithmic Weil height, so $H_0=d_0h(\alpha)$ and $H_{\ell-1}=d m h(\alpha)$. The relative norm $v=N_{\mathbb Q(\alpha)/F}(\alpha)$ is a root of unity times $\alpha^e$, since all conjugates over $F$ have the same $m$-th power. Thus $v$ is a nontorsion unit in the field at the **end** of the run and $d h(v)=H_0$. Voutier's bound applied to $v$, of degree at most $d$, gives $H_0>2/\ln^3(3d)$. It applies to $\beta$ itself as well. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

It follows that
```math
 \frac{m}{a}=\frac{d_0}{a}\frac{H_{\ell-1}}{dH_0}
       < \frac{\delta U}{2}\frac{\ln^3(3d)}{d}. \tag{2}
```
In particular $m=O_\delta(a)$ on every run. If $w\ge3$, the bound for $\beta$ gives $d>e^w/3$. The function $\ln^3(3d)/d$ is decreasing in this range, so (2) yields $m/a<3\delta e^{-w}$. Given $y$, start at $y$ and continue backwards on its squaring cycle until the first passing vertex. A whole cycle cannot fail: repetition would give arbitrarily long runs, contradicting (2). If the first $\ell$ vertices fail, read them in the forward direction and apply (2); the first passing root then has index $2^\ell=2m$. At $\delta=0.01$, (1) gives $U=0.023753744\ldots$ and $6\delta e^{-w}=0.00074931189\ldots$. Using $D_a$ for success also supplies a passing weighted mask.

At $\delta=0.01$ one can sharpen the numerical constant in two steps. Exact inversion of $0.01>b/\lceil s/H_i\rceil$ gives $H_i<s/67$. The unit $v$ consequently has $\ln M(v)\le H_0<s/67$. The exhaustive even-degree minima through degree 54, together with the nonreciprocal lower bound, give $\deg v\ge56$: the minimum through degree 54 is greater than $1.176$, whereas $\exp(s/67)<1.024$. A reciprocal irreducible nontorsion polynomial has even degree. Substituting $T^k$ in a primitive polynomial preserves its Mahler measure. Thus $d\ge56$, and (2) with $U=s/67$ gives $2m/a<0.01(s/67)\ln^3(168)/56<0.000563$. [Mossinghoff, Rhin and Wu, *Minimal Mahler Measures*, Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

## Only finitely many endpoints at each fixed fraction of the index scale

Fix $\tau>0$. If $2^{\ell-1}\ge\tau a$, inequality (2) bounds $d$ by a constant depending only on $\delta,\tau$, since $\ln^3(3d)/d\to0$. The endpoint has $M(f_{\ell-1})<e^U$. There is an effective finite list of possible endpoint polynomials: enumerate monic integer polynomials of the allowed degrees with coefficient norm at most $2^d e^U$. Each has at most its degree in roots modulo $p$. Hence at each prime the number of distinct vertices ending such a run is bounded independently of $p$. The list grows as $\tau$ decreases.

There is an additional divisibility test inside the endpoint field. The successive degree drops in the chain are one or two, so $e\mid m$. From $v^m=\beta^e$ it follows that $v^{m/e}/\beta$ is a root of unity in $F$. Thus $m/e$ divides the largest integer by which the class of $\beta$ is divisible in the free unit group modulo torsion. For an endpoint which is not a square modulo torsion, every squaring step in the run halves the degree.

There is also a quantitative count when the cutoff moves. Write $L$ for the minimum run length in vertices and $A=a/2^{L-1}$. For fixed $\delta$ and $A\to\infty$, the number of vertices ending an $L$-vertex run at a prime, summed over all eligible odd orders, is at most
```math
   \exp\big((1+o(1))\delta U A\big).
```
The constant one in the exponent can be replaced by $1/2$ if $e^U$ is below the plastic number. Indeed the endpoint degree satisfies $d=O_\delta(A\ln^3(2A))$ by (2). For the relative norm of degree $d'\le d$, its logarithmic measure $H(v)=d'h(v)$ is at most $H_0$. The exact identity before (2) gives $d'H(v)\le dH_0<\delta U A$. In each degree $d'$ apply the Dubickas–Konyagin count (5) with $T=\exp(\min(U,\delta U A/d'))$. Its logarithm is at most $(1+o(1))\delta U A+O(\sqrt d)$, with bounded degrees contributing only finitely many labels. For $T$ below the plastic number their Theorem (ii) has leading constant $1/2$, and in the smaller range of part (i) the logarithmic count is $O(\sqrt d)$. Here $\sqrt d=o(A)$. To reconstruct $\beta$ from $v$, the possible exponents $m/e=H_{\ell-1}/H_0$ are $O_\delta(\ln^3(3d))$, and the possible roots of unity in a degree-$`d`$ field have orders at most $2d^2$. Summing over the possible degrees, exponents and roots, including conjugacy and reduction, costs only a polynomial in $d+2$. [Dubickas and Konyagin, Theorem and (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## A test on one-dimensional cycles

At each prime form the cycles of squaring on elements of odd squarefree order $R>\sqrt p$. Keep the vertices with $B_a(x)<\delta a$ and kill the walk when it leaves them. Its normalized Dirichlet Laplacian is the restriction of $I-(S+S^{-1})/2$, with $S$ the cyclic shift. For sufficiently large primes each nonempty retained component is a path: its order is eligible and $D_a\le B_a$, so (2) excludes a full cycle. At the degree-ten threshold below, and throughout $0<\delta<b$, the same reasoning applies.

An $l$-vertex path has eigenvalues $1-\cos(k\pi/(l+1))$, $1\le k\le l$, by the sine eigenvectors with zero boundary values. For fixed $\tau>0$ and large $a$, put $t_a=1+\lceil\log_2(\tau a)\rceil$. The number of eigenvalues at most $1-\cos(\pi/(t_a+1))$ is bounded independently of the prime. Only paths of length at least $t_a$ contribute. Each has a different last vertex on the finite endpoint list, and its length is $\le\log_2 a+O_\delta(1)<2t_a-1$, so only its first eigenvalue contributes.

Conversely, a single strict admissible **weighted** failure at threshold $\delta$ forces, on a positive proportion of primes in every sufficiently large dyad, one such path of length at least $1+\lfloor\log_2(ca)\rfloor$ for some $c>0$ depending on the failure. Indeed the squarefree-order transfer gives one reduction $y$ of odd order $R>\sqrt p$ and makes every inverse power of index $j\le ca$ coprime to $R$ fail. All powers of two are coprime to $R$. In particular, at $\delta=0.400424$ the degree-ten example realizes this lower path length. On those primes the longest path has length $\log_2 a+O(1)$ and the smallest eigenvalue times $(\ln a)^2$ tends to $\pi^2(\ln2)^2/2$. [Positive-proportion transfer](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices) · [Degree-ten example](testing-one-exact-squarefree-order-with-no-small-prime-factors.md#a-numerical-threshold-where-the-configuration-occurs)

Thus the desired uniform positive fraction is equivalent to the following vanishing test. For some fixed $0<\delta<b$ and every fixed $\tau>0$, the lower limit of the mean count of these eigenvalues over the primes in $(X,2X]$ is zero as $X\to\infty$. An empty retained graph contributes zero. If the uniform bound holds at that threshold, all sufficiently large primes contribute zero. If a strict failure exists, some $\tau<c/2$ gives a positive lower mean by the path construction. The uniform bound on the number of eigenvalues at each cutoff leaves this vanishing question open.

## A single cutoff that allows a growing number of eigenvalues

One strict failure forces **many separate paths** at the same order on the same positive proportion of primes. There are $c_1,c_2>0$ such that at every one of these primes there is one odd squarefree order $R>\sqrt p$ with
```math
 N_{p,R}(l)\ge c_1\frac{a}{2^l}
      \qquad(1\le l\le \log_2(c_2a)). \tag{3}
```
Here $N_{p,R}(l)$ counts eigenvalues at most $1-\cos(\pi/(l+1))$ on the failing vertices **only of exact order $R$**, with multiplicity. All integer lengths in (3) work simultaneously.

Apply the positive-proportion transfer with $\varepsilon=1/8$. For a chosen $l$, take odd indices $j\le ca/2^{l-1}$ coprime to $R$. At most an eighth of that initial interval is lost to noninvertibility, giving $\gg ca/2^{l-1}$ choices whenever the interval is at least eight, as ensured by decreasing $c_2$. Each of the $l$ inverse indices $j,2j,\ldots,2^{l-1}j$ then works. The vertex $z_j$ lies on a failing path of length at least $l$.

In fact the induced graph on these prescribed inverse indices has an exact description. Put $U_0=\lfloor ca\rfloor$. Since $2U_0<R$, two retained indices $i,j\le U_0$ are adjacent precisely when $i=2j$ or $j=2i$ as integers. Thus the graph on all the prescribed vertices is a union of paths indexed by their odd parts. The path beginning at odd $j$ coprime to $R$ has $1+\lfloor\log_2(U_0/j)\rfloor$ vertices. Extend its first sine eigenvector by zero to the full bad set. Eigenvectors from different paths have disjoint support with no edge joining their supports. The min–max principle now gives (3), even in the presence of additional failing vertices. For fixed $\delta<b$ the paths for distinct odd parts also lie in different full components: a connection in a full path would imply $i\equiv2^v j\bmod R$ for the two odd parts in some order, with $2^v=O_\delta(a)$ by (2). This is an equality of positive integers since their sizes are $O_\delta(a^2)<R$, forcing $v=0$ and $i=j$.

When all indices are invertible, the embedded paths have an explicit limiting eigenvalue count per prescribed vertex. This occurs for the full inverse runs at $\gg X/(\ln X)^2$ primes in the earlier sieve. For each fixed $h\ge1$, the odd indices in $(U_0/2^h,U_0/2^{h-1}]$ give $U_0/2^{h+1}+O(1)$ paths of length exactly $h$. The fraction of vertices on paths longer than $H$ is $O((H+1)2^{-H})$ in the limit, by summing the dyadic counts. For $0<\lambda\le1$ and $\theta=\arccos(1-\lambda)$ the limiting fraction is therefore
```math
 F(\lambda)=\sum_{h\ge1}2^{-h-1}
        \#\{1\le k\le h:k\pi/(h+1)\le\theta\}
      =2\sum_{k\ge1}2^{-\lceil k\pi/\theta\rceil}.
```
The geometric series comes from summing first over $h\ge\lceil k\pi/\theta\rceil-1$. In particular $F(1-\cos(\pi/(l+1)))=2/(2^{l+1}-1)$, and $\sqrt\lambda\ln F(\lambda)\to-\pi\ln2/\sqrt2$ as $\lambda\downarrow0$. This formula describes the prescribed subgraph; its Dirichlet counts are lower bounds for the larger failing graph. The finite inequality (3) applies at moving cutoffs on the positive-proportion family.

In particular, set $l_a=1+\lfloor\tfrac12\log_2 a\rfloor$. To obtain the uniform positive fraction it suffices to show, for one fixed $0<\delta<0.67$, that
```math
   \liminf_{X\to\infty}
   \ \mathbb E_{X\lt p\le 2X}\!
    \left[\frac{1}{\sqrt a}\max_{R}N_{p,R}(l_a)\right]=0, \tag{4}
```
where $R$ runs over odd squarefree divisors of $p-1$ exceeding $\sqrt p$, and an empty maximum is zero. If a strict weighted failure exists, (3) bounds this mean below by a positive constant in every sufficiently large dyad. Conversely the uniform bound at the proposed threshold empties these graphs at every sufficiently large prime. Thus (4) is an equivalent test with an explicit spectral cutoff and room for $o(\sqrt a)$ eigenvalues per prime on average. More generally $l_a=1+\lfloor(1-\eta)\log_2 a\rfloor$ allows the scale $o(a^\eta)$ for any fixed $0<\eta<1$. At the stated half-logarithmic length, each path counted contributes at least one and at most two eigenvalues for sufficiently large $a$, by the uniform length bound (2). Thus one can equivalently count maximal failing runs of at least that length on the cycles. The required upper estimate is open.
