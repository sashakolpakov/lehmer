# A dilate expansion bound at every set size for slow binary multipliers

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $x\in\mathbb F_p^\times$ of order at least $n$. Let $Y_a(x)$ count the binary subset sums on $1,x,\ldots,x^{a-1}$. There are absolute constants $C,c>0$ with the following property at every sufficiently large prime. Fix any $K\ge1$ and put $u=\log(2K)$. If even **one** set $A\subseteq\mathbb F_p$ satisfies

~~~math
       e^{C u^7}\le |A|\le p e^{-C u^7},
       \qquad |A+xA|\le K|A|,
~~~

then either the whole binary row is injective or its signed collision lifts to an algebraic unit of degree at most $C u^6$. In particular

~~~math
          \frac{\log Y_a(x)}a\ge \frac{c}{(1+\log(1+u))^3}.
~~~

The constants are uniform in $K$, the set and the multiplier. The inverse formulation gives an expansion estimate at **every size**. If there is a binary collision, take $d$ to be the degree of any irreducible factor of a trimmed signed return vanishing at $x$. For every nonempty $A$, putting $m=|A|$, one has

~~~math
 \log\!\left(2\frac{|A+xA|}{m}\right)\gg
 \min\big\{d^{1/6},\ (\log m)^{1/7},\ (\log(p/m))^{1/7}\big\}.
~~~

The upper size cutoff in the positive criterion is a fixed fraction of the field for each fixed $K$. Some restriction on that fraction is necessary: as soon as $m\ge p/K$, every set satisfies $|A+xA|\le Km$ at every multiplier. The previous argument gave the positive conclusion at every prime for $m\le p^{1-\eta}$ with fixed $\eta>0$. We use its progression and a second polynomial relation obtained from the Fourier transform of that progression. [Progression construction and the first relation](when-a-set-with-a-small-sum-of-dilates-forces-binary-growth.md) · [Conlon and Lim on sums of dilates](https://www.its.caltech.edu/~dconlon/dilates-Zp.pdf#page=6)

## A bounded-degree relation from the dual progression

This part applies to every $x\ne0$, with no binary assumption. Put $B=2A-2A$, and write $D_K=2(3K^2)^{12}$. The progression result supplies a proper coset progression $P\subseteq B$ of size at least $\gamma m$ and rank bounded by $R\ll u^6$, where $\log(1/\gamma)\ll u^6\log\log(3K)$. Also $|\sum_{i=0}^{t-1} x^iB|\le D_K^t m$ for every $t\ge1$. Assume $\gamma m>1$ and $D_K^{R+1}m<p/2$. Then $B$ is proper in the field, so the subgroup in the progression is trivial. Discard sides of length one. Write $v_1,\ldots,v_r$ for the nonzero steps and $k_1,\ldots,k_r$ for the side lengths, with $1\le r\le R$ and $\prod k_j=|P|$. Translating $P$ changes none of the Fourier magnitudes below. [Sanders' progression theorem](https://msp.org/apde/2012/5-3/apde-v5-n3-p05-s.pdf#page=1) · [Iterated-dilate bounds](when-a-set-with-a-small-sum-of-dilates-forces-binary-growth.md#a-progression-inside-four-copies)

Take $t=r+1$ and let $f(\xi)=|P|^{-1}\sum_{v\in P} e^{2\pi i\xi v/p}$. Convolving the uniform laws on $P,xP,\ldots,x^{t-1}P$ gives a probability measure supported on at most $D_K^t m$ points. By Cauchy–Schwarz and Parseval,

~~~math
 \sum_{\xi\ne0}\prod_{i=0}^{t-1}|f(x^i\xi)|^2
 \ge\frac{p}{D_K^t m}-1\ge\frac{p}{2D_K^t m}.
~~~

If every nonzero frequency has some factor with magnitude below $\epsilon$, assign it to such an $i$. On that part, bound the product by $\epsilon^2 |f(x^j\xi)|^2$ for any fixed $j\ne i$. Summing costs at most $t\epsilon^2 p/|P|$. With $\epsilon^2=\gamma/(4tD_K^t)$ there must therefore be a nonzero $\xi$ for which all $t$ factors are at least $\epsilon$.

The Fourier transform of a proper progression factors into normalized geometric sums, each of magnitude at most one. The geometric series bound at this frequency gives

~~~math
 \left\|\frac{\xi x^i v_j}{p}\right\|_{\mathbb R/\mathbb Z}
 \le \frac{1}{2\epsilon k_j}\qquad (0\le i\lt t,\ 1\le j\le r),
~~~

where residues in the numerator are taken modulo $p$. For an integer $Q\ge1$ form the $(Q+1)^t$ expressions $z=\xi\sum_{i<t} b_i x^i$ with $0\le b_i\le Q$. For all of them $`\|zv_j/p\|\le tQ/(2\epsilon k_j)`$. Retain the initial $k'_j=1+\lfloor\epsilon(k_j-1)/(4rtQ)\rfloor$ points on each side of $P$, producing a proper subprogression $P'$. From its common initial vertex the phases of every point of $P'$ at $z$ deviate by at most $1/8$ of a turn. Thus the Fourier transform of its uniform law has magnitude at least $1/2$ at $z$. As $k'_j\ge\epsilon k_j/(8rtQ)$, Parseval bounds the number of distinct expressions by

~~~math
             4p/|P'|\le \frac{4}{\gamma}
                       (8rt/\epsilon)^r Q^r\frac{p}{m}.
~~~

Since $t=r+1$, taking $Q$ to be the ceiling of the last prefactor times $p/m$ (the prefactor is $(4/\gamma)(8rt/\epsilon)^r$) forces two expressions to coincide. Cancelling $\xi$ gives a nonzero integer polynomial $L$ with

~~~math
 L(x)=0\pmod p,\qquad \deg L\le r,\qquad
 \|L\|_\infty\le C_K p/m,\qquad
 \log C_K\ll (1+u)^{13}.
~~~

Indeed $r\ll u^6$, $\log(1/\epsilon)\ll(1+u)^7$ and rounding can at most double the prefactor. This dual relation has bounded degree even for a dense set. Its coefficient cost decreases as the size of the set increases.

## Combining the two relations at the same multiplier

At a short binary collision let $\alpha$ be a root of the indicated irreducible factor, of degree $d<a$ and measure $M\le\sqrt a$. Its reduction at some prime above $p$ is $x$. Take the absolute constant $C$ in the size range large enough to ensure $m\ge N_K$ of the progression construction and $D_K^{R+1}m<p/2$. Both follow from $\log N_K\ll (1+u)^7$ and $\log D_K\ll 1+u$, as $u\ge\log 2$.

Suppose $d$ exceeds a sufficiently large absolute constant times $u^6$. Then $d\ge2R$, $u\ll a^{1/6}$, and the primal relation of degree below $d$ gives

~~~math
               \log(p/m)\le d\log(2dD_K)+(d-1)\log M .
~~~

In particular $\log(p/m)\ll a(1+\log a+u)$. The dual polynomial has degree at most $r<d$, so $L(\alpha)$ is nonzero. Its integer norm is divisible by $p$, hence

~~~math
 \log p\le d\big(\log(r+1)+\log C_K+\log(p/m)\big)+r\log M .
~~~

The preceding bounds make the right side $O((1+a)^4)$, with an absolute constant. But $\log p\ge (2^a-1)\log2$. This is impossible at all sufficiently large primes, uniformly in $K$. Thus $d\ll u^6$. The every-size estimate follows by taking $K=|A+xA|/m$: failure of either size condition already gives the corresponding term in the minimum.

By Voutier, $\log M>2/(\log(3d))^3$. The binary rate at the original width is at least $(1-M^{-2})/2$ by the exact signed-return transfer. These inequalities give the claimed exponent. In the collision-free case the rate equals $\log2$. [Height lower bound, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Original-width transfer and binary rate](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

For every fixed $K$, it now suffices to prove the full binary estimate on those multipliers which expand *all* sets in the displayed size band by a factor greater than $K$. The positive criterion handles all the other multipliers. Along any sequence with binary rate tending to zero, the every-size estimate forces $|A+xA|/|A|\to\infty$ whenever both $|A|$ and $p/|A|$ tend to infinity: the native degrees must tend to infinity as well. A uniform binary exponent under this expansion hypothesis remains open.

## A single test at any one of many powers of the multiplier

Fix $K\ge1$ and $B_0>0$. In the positive criterion one can replace $|A+xA|\le K|A|$ by

~~~math
        |A+x^k A|\le K|A|\quad\text{for some integer }k\text{ with }
        1\le |k|\le B_0\frac{\log p}{a}.
~~~

The set size has the same lower and upper limits depending only on $K$. The resulting exponent for $Y_a(x)$ depends only on $K,B_0$, regardless of which power gave the test. Thus a single failed dilation-expansion test among these powers suffices at the original row, even when its positions contain no two exponents $k$ apart.

To see this, write $y=x^k$, $\beta=\alpha^k$, $b=[\mathbb Q(\beta):\mathbb Q]\le d$, and $H'=\log M(\beta)\le |k|\log M(\alpha)$. Negative powers remain integral since $\alpha$ is a unit. Work with $y$ in the progression estimates, which impose no order condition on their dilation. If $b>2R$, the primal inequality now says

~~~math
              \ell:=\log(p/m)\le b\log(2bD_K)+(b-1)H'.
~~~

If $D_K^b m>p/2$, then already $\ell\le b\log D_K+\log2$. The bounded-degree dual relation of the preceding section, evaluated at $\beta$, gives $\log p\le O_K(a^2)+rH'$.

If $D_K^b m\le p/2$, use $t=b$ common Fourier factors in the dual argument. There are now $(Q+1)^b$ candidate expressions, while the truncated progression bounds their number of distinct values by $C_{K,b}Q^r p/m$ where $C_{K,b}=(4/\gamma)(8rb/\epsilon)^r$ and $\epsilon^2=\gamma/(4bD_K^b)$. Here $\log C_{K,b}=O_K(b+\log(2b))$. Choose $Q=\lceil(C_{K,b}p/m)^{1/(b-r)}\rceil$. The resulting relation at $y$ has degree less than $b$ and hence is nonzero at $\beta$. Taking the norm and using $b/(b-r)<2$ gives

~~~math
             \log p\le b\log(bQ)+(b-1)H'
                    \le 2\ell+O_K(a\log(2a))+bH'.
~~~

In both cases the primal inequality now yields $\log p\le O_K(a^2)+3bH'$. Put $\rho=(\log Y_a(x))/a$. The first $d$ native powers have distinct binary sums, so $b\le d\le a\rho/\log2$. If $H=\log M(\alpha)\le1/2$, the binary rate bound gives $H\le2\rho$; otherwise the rate already exceeds $(1-e^{-1})/2$. For all sufficiently large $p$, the stride bound in the statement thus gives $\rho^2\ge(\log2)/(12B_0)$ whenever $b>2R$ and $H\le1/2$.

Finally, if $b\le2R$, the conjugates of $\alpha$ fall into at most $b$ classes modulo roots of unity: representatives of different classes have distinct $`k`$th powers. The products of the conjugates in each class form a single Galois orbit of nontorsion units of degree at most $b$. Their common minimal polynomial has measure $M(\alpha)$, since members of a class have the same modulus and the products from different classes remain distinct modulo roots of unity. Voutier's bound at this bounded degree gives a positive exponent depending only on $K$. This includes choices of $k$ for which powering lowers the degree drastically. [Class-product reduction](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

There is also a finite catalogue for the unpowered test $k=1$: the marked degree is bounded and each marked factor divides a signed polynomial, all of whose roots have modulus less than two. Its coefficient one-norm is therefore less than $3^d$. For other strides the bounded degree in this argument belongs to $\beta$ or the class product; the lower bound on the original binary rate holds in either case. [Finite catalogue and signed-root bound](when-a-set-with-a-small-sum-of-dilates-forces-binary-growth.md)
