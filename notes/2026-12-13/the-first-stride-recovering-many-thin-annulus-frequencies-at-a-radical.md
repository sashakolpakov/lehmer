# The first stride recovering many thin-annulus frequencies at a radical

For $n=\lceil\log_2 p\rceil$ and a multiplier $z$, put

```math
  E_p(z,r)=\left\{h\in\mathbb F_p:
        \left|n^{-1}\sum_{i=0}^{n-1}\exp(2\pi i h z^i/p)\right|\ge1-r\right\}.
```

Let $\alpha$ be any fixed nontorsion algebraic unit with $M(\alpha)<2$. For every sufficiently large fixed integer $T$ there is a set of primes of positive density and, at each such prime, a multiplier $x$ of order greater than $\sqrt p/(\ln p)^2$ and a prime integer $m\sim n/T$ with the following properties.

* Simultaneously on $1\le a\le n^A$ with $m\nmid a$, for every fixed $A>0$ and shrinking radius $r=r(p)$, one has $|E_p(x^a,r)|=p^{o(1)}$. The prime set can be chosen for any prescribed $A$, or for all fixed $A$ as described below.
* At the first multiple of $m$, the count at radius $1/n$ is $|E_p(x^m,1/n)|=p^{1-\log_2 M(\alpha)+o(1)}$. Thus the first stride with at least $p^\kappa$ surviving frequencies is **exactly** $m$ for every fixed $0<\kappa<1-\log_2 M(\alpha)$.
* Write $Y_j(\alpha)$ for the number of binary subset sums of the first $j$ powers of $\alpha$ in characteristic zero. Then $\ln Y_n(x)/n\to (\ln Y_T(\alpha))/T$. If $s$ is the least degree of a nonzero signed polynomial vanishing at $\alpha$, the first binary collision at $x$ has span **exactly** $ms+1$. The condition $M(\alpha)<2$ ensures that $s$ exists. One may take any sufficiently large fixed $T>s$.

The proof uses a bounded-degree nonnegative kernel on the circle. Its prime sieve excludes all small integer-coefficient relations on a block of prescribed length. The annulus is the unsigned site-addition annulus, which averages the phases themselves. The radical construction also has a separate binary-product Fourier estimate. [Binary supports and binary-product peaks on growing radicals](when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#ordinary-binary-growth-without-nontrivial-peaks)

## A kernel on a block with bounded-coefficient independence

Take any $z\ne0,1$ of the prime field, and integers $2\le B$, $1\le D\le(n-1)/2$. Suppose no nonzero polynomial of degree less than $D$ with integer coefficients in $[-B,B]$ vanishes at $z$ modulo $p$. For $t$ in the circle write $e(t)=\exp(2\pi i t)$, $q=\exp(-1/B)$ and put

```math
 f_B(t)=
 \left|\frac{\sum_{j=0}^{B-1}q^j e(jt)}{\sum_{j=0}^{B-1}q^j}\right|^2 .
```

Its Fourier support lies in $[-(B-1),B-1]$. Its constant coefficient is $\sum q^{2j}/(\sum q^j)^2\le C/B$. Also $|1-q^B e(Bt)|\ge1-q^B$. Summing the geometric series gives

```math
   f_B(t)\ge \frac{(1-q)^2}{|1-qe(t)|^2}
        \ge \frac1{1+C B^2\|t\|^2}\ge \exp(-C B^2\|t\|^2).
```

For any $D$-block with start $b$, Fourier orthogonality and the independence assumption give the exact mean

```math
   \frac1p\sum_{h\in\mathbb F_p}\prod_{i=b}^{b+D-1}
      f_B((z-1)h z^i/p)=\widehat f_B(0)^D .
```

The nonzero factor $(z-1)z^b$ cancels in the vanishing test of every Fourier term. A surviving $h$ has $`\sum_{i=0}^{n-2}\|(z-1)hz^i/p\|^2\le nr/2`$. Indeed the sum of squared distances of its unit phases to their complex mean is $n(1-|\Phi|^2)\le2nr$. The sum of consecutive squared chord lengths is at most four times this sum, and a squared chord bounds the squared circular distance from below with factor 16. Partition the internal positions into full disjoint $D$-blocks and discard the remainder. At least one full block has energy at most $CDr$. On that block the product is at least $\exp(-C B^2 Dr)$. Summing over blocks proves

```math
      |E_p(z,r)|\le p\frac nD\exp(CB^2Dr)(C/B)^D.                 \tag{1}
```

This estimate holds for every mark satisfying the bounded-coefficient condition, at every prime.

## A common sieve for every early stride and radius

Write $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$ and $K=\mathbb Q(\alpha)$. Use dyads $X=2^{n-1}<p<2X$. Choose one prime $m\sim n/T$ per dyad by the prime number theorem, and let $\beta^m=\alpha$. For all sufficiently large prime $m$, $[K(\beta):K]=m$. Indeed the finitely generated unit group shows $\alpha\notin K^m$ eventually. A relative degree $0<j<m$ would give $N(\beta)^m=\alpha^j$, and Bézout would put $\alpha$ in $K^m$. The conjugates of $\beta$ give $M(\beta)=M(\alpha)$. For every positive $a$ coprime to $m$, Bézout also gives $K(\beta^a)=K(\beta)$, so the degree of $\beta^a$ over $\mathbb Q$ is at least $m$.

Allow all positive $a\le \exp((\ln n)^2)$ with $m\nmid a$. For each dyadic integer $2\le B\le\sqrt n$ define

```math
        D=\left\lfloor\frac{\ln X-4(\ln n)^2}{\ln(2B+1)}\right\rfloor.
```

Use those $B$ for which $1\le D\le\min(m,(n-1)/2)$. For every nonzero integer polynomial $F$ of degree below $D$ and height at most $B$, the norm of $F(\beta^a)$ in $\mathbb Q(\beta)$ is a nonzero integer, with

```math
      \ln |N(F(\beta^a))|\le dm\ln(BD)+a(D-1)H .
```

This follows by bounding each conjugate by $BD\max(1,|\sigma\beta|)^{a(D-1)}$. There are at most $(2B+1)^D\le X\exp(-4(\ln n)^2)$ such polynomials. Each norm costs at most $O_\alpha(\ln n+a)$ dyadic prime divisors. Summing over $a$ and the $O(\ln n)$ choices of $B$ deletes $o(X/\ln X)$ primes. Thus all usable heights, all the strides under consideration and **all** scalar roots of the radical at the retained primes satisfy the required bounded-coefficient independence.

For a prescribed shrinking $r$, choose $B$ as the largest dyadic integer no greater than $\min(\sqrt n,1/\sqrt r)$. Then $B\to\infty$, $B^2r\le1$ and $D=o(n)$, so this height is eventually usable whenever $T$ is fixed. The bound (1) on $z=x^a$ gives, uniformly over those strides,

```math
       \ln|E_p(x^a,r)|\ll
       \frac{n}{\min(\ln n,\ln(1/r))}+(\ln n)^2 .                 \tag{2}
```

Indeed $D\ln B\ge \ln X-O(D+(\ln n)^2+\ln B)$, and $p\le2X$. The sieve is independent of the radius schedule. The range $a\le\exp((\ln n)^2)$ contains every prescribed polynomial range and is smaller than the multiplicative orders proved below.

## Exact collisions and the first stride with a large annulus

Let $P$ be the minimal polynomial of $\alpha$. Primes admitting a scalar root of $P$ have a positive density by Chebotarev. Remove the finitely many ramified primes and the primes with $m\mid p-1$, costing a dyadic fraction $O(1/m)$ by Brun–Titchmarsh. Outside another set of dyadic fraction $o(1)$ every scalar root $y$ has order greater than $\sqrt p/(\ln p)^2$. Indeed if its order equals $j$, then $p$ divides $N(\alpha^j-1)$ of log absolute value at most $d\ln2+jH$. Summing over $j\le\sqrt{2X}/(\ln X)^2$ gives $O_\alpha(X/(\ln X)^4)$ in log norm. The unique $`m`$th root $x$ of $y$ modulo $p$ has its same order and reduces the minimal polynomial $P(T^m)$ of $\beta$. The fixed-source annulus estimate at $x^m=y$ now proves the asserted first stride. [Fixed-source annulus estimate](reading-conjugate-moduli-from-two-consecutive-spectral-annuli.md#what-the-two-windows-detect)

Write the $n$ native positions at $\beta$ in their $m$ residue classes modulo $m$, of lengths $L_i=\lfloor n/m\rfloor$ or $\lceil n/m\rceil$. Their native endpoints form exactly the product of the $m$ individual endpoint sets at $\alpha$ since $1,\beta,\dots,\beta^{m-1}$ are independent over $K$. In particular the log native binary support is $\sum_i\ln Y_{L_i}(\alpha)$. For $m\sim n/T$ the fraction of sites in lanes whose length differs from $T$ tends to zero, giving the asserted limit.

Here the **whole binary partition** transfers. In one lane of length $L$, the signed sums at $\alpha$ occupy at most $\exp(LH+C_\alpha\ln(2+L))$ lattice points in the conjugate box, by a fixed fundamental-cell cover. Thus the number of native signed differences is at most $\exp(nH+O_\alpha(m\ln(2+n/m)))$. For $T$ sufficiently large this is at most $X^{1-\epsilon_\alpha}$ since $H<\ln2$. Choose one signed polynomial representative for each nonzero difference. Its nonzero norm has log magnitude at most $dm\ln n+nH$, and removing the dyadic primes dividing any of these norms costs $o(X/\ln X)$. All remaining scalar roots preserve both equality and inequality of every pair of complete binary words. These deletions on the binary dyads form a set of prime density zero, including on general dyadic intervals.

Since $H<\ln2$, the same box bound yields a native binary collision at $\alpha$ at some finite width. If $s$ is the least signed relation degree there, substituting $T^m$ gives a relation at $\beta$ of degree $ms$. Conversely in any signed relation at $\beta$ each of the $m$ lane polynomials must vanish at $\alpha$. A nonzero lane therefore forces degree at least $ms$. Shifting a relation to start at its first differing position preserves its vanishing. For $T>s$ the complete word contains a relation of that minimum degree, and full transfer proves the exact first span $ms+1$ modulo $p$.

## The separated strides for Lehmer's Salem number

Take Lehmer's degree-ten Salem number $\tau$. The signed minimal polynomial has degree ten, so $s=10$. For fixed positive $b$, the only expanding conjugate of $\tau$ is $\tau$ itself. A conjugate taking the same $`b`$th power as $\tau$ would have to equal $\tau$ by its modulus. This implies $[\mathbb Q(\tau):\mathbb Q(\tau^b)]=1$ and $M(\tau^b)=\tau^b$. At the multiples $a=bm$ the fixed-source formula therefore gives

```math
       \frac{\ln|E_p(x^{bm},1/n)|}{\ln p}\longrightarrow
                         [1-b\log_2\tau]_+ .
```

For every fixed positive $J$, across the first $Jm$ strides the only positive limiting exponents occur at the multiples with $1\le b\le\min(J,4)$. At every intervening stride (2) gives a uniform $o(1)$ exponent. The same ordinary mark has first binary collision span $10m+1$.

Alternatively, for any prescribed shrinking radius, one may let $T=T(n)\to\infty$ slowly enough that $T=o(\min(\ln n,\ln(1/r)))$. For an irregular radius within a dyad take its maximum there when choosing $T$. Then (2) still applies, and $\ln Y_n(x)/n\to g(\alpha)$, where $g(\alpha)=\lim_j(\ln Y_j(\alpha))/j$ exists by submultiplicativity. For $\tau$, $g(\tau)=\ln\tau$. The upper bound is the native box count. For the lower bound, its real binary sums have gaps at most one by induction on adding the next power, since $1<\tau<2$, and their span is $(\tau^j-1)/(\tau-1)$. Thus the original support exponent can be exactly $\log_2\tau$ along this construction while even a single unsigned annulus has subpower size.

A sequence of units with $M(\alpha)\to1$ would yield, for each $\delta>0$, positive prime density of individual high-order marks with $Y_n(x)\le p^\delta$ and with (2) on every original stride below $m$. Indeed choose $H<\delta\ln2$ first and a sufficiently large fixed $T$ to absorb the single-lane box error. Proving that a one-window thin-annulus count forces a fixed exponential support at all such marks would itself imply Lehmer's conjecture. The construction at $\tau$ is unconditional and has a fixed positive support exponent.

## Two frequency dilations at marks of the same order and binary growth

The comparison also applies to frequency dilations of the original operator. If $`E_*=E_p(x,r)\setminus\{0\}`$ is nonempty, its ratio set has at most $`|E_*|^2`$ elements. The distinct powers $`1,x,\ldots,x^{|E_*|^2}`$ cannot all lie in it, since (2) and the lower order bound give $`|E_*|^2<\mathop{\rm ord}_p(x)`$ for large $p$. Thus for some $`t\le |E_*|^2=p^{o(1)}`$ one has

```math
            E_p(x,r)\cap x^{-t}E_p(x,r)=\{0\}.
```

When $`E_*`$ is empty the conclusion already holds at $t=0$. The two tests use the original operator on the windows starting at $0$ and $t$.

At the same prime $y=x^m$ has exactly the same multiplicative order. For $\alpha=\tau$, the ordinary log supports at both marks divided by $n$ tend to $\ln\tau$ in the slowly growing $T$ construction. At $y$ this follows because each native signed difference has norm at most $n^{10}\tau^n<p$ for large $p$. Yet for every two nonzero frequency dilations at $y$ the simultaneous annulus count at radius $1/n$ is at least $p^{1-2\log_2\tau+o(1)}$. Indeed the normalized moment with $s=n^2$ independent uniform site draws has zero Fourier coefficient at least $\exp(-n\ln\tau-O(\ln n))$ by fixed-source norm packing. The mean of the product of its two dilations is at least the product of the zero coefficients by Fourier nonnegativity. Outside the two annuli the product is at most $e^{-2n}$. This contrasts literal extinction at $x$ with exponentially many survivors at $y$ for equal order and equal limiting ordinary support exponent. [Positive multivariate moment at a fixed unit](an-every-prime-binary-growth-bound-from-a-short-return-and-an-annulus-count.md#what-the-spectral-count-forces-on-every-factor-of-the-return)
