# Which powers can preserve the binary subset-sum rate at one prime?

For an odd prime $p$, put $n=\lceil\log_2p\rceil$. Write $A_n(y)$ for the set of subset sums of $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$, and $g_h=n^{-1}\log|A_n(x^h)|$ for each positive integer $h$. All logarithms without a subscript are natural. Fix $0<\eta<1$. Assume that $x$ has order at least $n$ and that, for the ordinary sumset $S=nA_n(x)$,

~~~math
                       |S|\le p^\eta,\qquad |S+S|\le n|S|.
~~~

This test recovers a nontorsion algebraic unit $\alpha$ marked at $x$, meaning evaluation at $x$ defines a map $\mathbb Z[\alpha]\to\mathbb F_p$. Its minimal polynomial is the unique monic polynomial of least degree among the nonzero width-$`n`$ relations at $x$ with coefficients of magnitude at most $2n$. Its degree is $`d=\mathop{\mathrm{round}}(\log_2(|S+S|/|S|))`$. The original binary counts agree at $x$ and $\alpha$. These assertions apply at every sufficiently large passing prime. Every fixed nontorsion unit with $\log M(\alpha)<\eta\log2$ supplies passing data at its sufficiently large eligible scalar reductions. [Proof of the counting test, (6)–(7)](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

**Theorem.** Put $g=g_1$, $H=\log M(\alpha)$, $e_h=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]$ and $t_h=\log M(\alpha^h)=hH/e_h$. Along any sequence of passing marks with $p\to\infty$ and $g\to0$, one has $H/g\to1$. For any choice of positive integers $h$ along the sequence the following bounds hold. The order of $x^h$ is unrestricted.

~~~math
\begin{aligned}
 t_h\to0 &\quad\Longrightarrow\quad g_h/t_h\to1,
 \\ 0\lt u\le t_h\le U<\infty
     &\quad\Longrightarrow\quad \liminf g_h>0,
 \\ t_h\to\infty
     &\quad\Longrightarrow\quad
               \liminf\frac{t_h g_h}{\log t_h}\ge\log2 .
\end{aligned}                                                        \tag{1}
~~~

Fix $B\ge1$ and $0<b<(\log2)/B$. Set $v=\log(1/g)$. Every exponent in the following finite test satisfies, uniformly as $g\to0$,

~~~math
       1\le h\le b v/g^2,\qquad g_h\le B g
       \quad\Longrightarrow\quad
       \frac{g_h}{g}=\frac{h}{e_h}(1+o(1)),\qquad h\le(B+o(1))d.       \tag{2}
~~~

In particular, if no quotient of distinct conjugates of the recovered $\alpha$ is a root of unity, **every** integer $B<h\le b v/g^2$ has $g_h>B g$ eventually. The index $e_h$ then equals one at every power. This condition is on the source marked at the actual $x$. Replacing conjugates by products within torsion classes can preserve $H$ while changing the marked multiplier. [Torsion-class product and degree-cutoff reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## A small single-scalar count and the degree of a relation

For any $y\in\mathbb F_p^\times$ with $s=n^{-1}\log|A_n(y)|\to0$, the lattice lifting estimate gives a monic irreducible unit polynomial $Q$ marked at $y$. For a root $\beta$ of $Q$, write $D=\deg Q$, $J=\log M(Q)$ and $K_n(\beta)=|A_n(\beta)|$, counting over the number field. With absolute constants,

~~~math
          D=O(ns),\qquad J=O(s),\qquad
          n^{-1}\log K_n(\beta)\le s+O(e^{-c/s}).                      \tag{3}
~~~

Here cyclotomic $Q$ is allowed. Indeed the maximum dissociated rank $r$ is at most $ns/\log2$. The slope construction before cyclotomic exclusion gives a marked factor with $D\le3r$, and the projected fiber estimate has error $O((1+w)e^{-2w})$ with $w\gg n/r\gg1/s$. The native binary bound $n^{-1}\log K_n(\beta)\ge(1-e^{-2J})/2$ gives the height bound, including $J=0$. [Order-free part of the lift](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) · [Binary fiber estimate (4)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Native binary bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md)

Multiplication by $\beta$ is an automorphism of the additive lattice $\mathbb Z[\beta]$. Each block of $D$ consecutive powers therefore forms a basis of this same lattice. Let $C$ be the binary cube on any such basis and $U$ its half-open unit parallelepiped. For a finite nonempty set $T$ of lattice points, $T+U+U=T+C+U$. The left side has volume at least $(|T|^{1/D}+1)^D$ in units of the lattice covolume, by Brunn–Minkowski. On the right the translates by $T+C$ are disjoint. Starting with one point and adding disjoint blocks gives

~~~math
               K_n(\beta)\ge(1+\lfloor n/D\rfloor)^D,\qquad
           D/n\le(1+o(1))\frac{s}{\log(1/s)} .                         \tag{4}
~~~

For the second inequality use $1+\lfloor n/D\rfloor\ge n/D$, $D/n=O(s)$ and (3). Its error is uniform in the choice of $p,y,Q$ as $s\to0$. This elementary degree estimate applies unchanged when $\beta$ is a root of unity.

## Identifying the relation at a power

For a unit $z$ of degree $m$ and log measure $T$, a nonzero signed word of width $n$ at $z$ has absolute norm at most $n^m e^{(n-1)T}$. When this bound is less than $p$, the binary partitions at $z$ and its marked reduction agree. In characteristic zero the upper bound $\log K_n(z)\le nT+O(m\log(2n))$ follows by covering each archimedean coordinate with cells of diameter less than one. Distinct algebraic integers in the same product cell would have nonzero difference of norm less than one. The native lower bound in (3) applies at $z$.

At $h=1$ the counting test already gives exact binary partitions, so the native lower bound implies $H\to0$. We have $d\le\log_2 n+1/2$, and $d\log(2n)/n=o(H)$ by the effective height bound $H\gg1/\log^3(3d)$ for nontorsion units. The two native bounds thus give $g/H\to1$. The identity for $t_h$ follows by powering the absolute logarithmic Weil height. The polynomial $Z^h-\alpha^h$ gives $e_h\le h$, so $t_h\ge H$. Whenever $t_h\to0$, the norm test holds with $m=d/e_h\le d$ and $T=t_h$. The same native bounds give $g_h/t_h\to1$, proving the first line of (1). [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Write $s=g_h$ and suppose $s\to0$. Use (3) at $y=x^h$. If $Q(\alpha^h)\ne0$, it has nonzero integral norm in $\mathbb Q(\alpha^h)$ divisible by $p$, since $Q(x^h)=0$ in the marked reduction. Taking the product over its embeddings gives

~~~math
            \log p\le (d/e_h)\log\|Q\|_1+D t_h .                       \tag{5}
~~~

The coefficient length satisfies $`\log\|Q\|_1=O(\sqrt D\log(2D))`$ for irreducible $Q$ of bounded measure, by Mignotte's one-variable estimate and Cauchy–Schwarz. Since $D=O(n)$ and $d=O(\log n)$, the first term in (5) is $o(n)$, independently of $h$. If $Q(\alpha^h)=0$, irreducibility instead gives $t_h=J=O(s)$. [Amoroso and Mignotte, p. 2](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2)

For $u\le t_h\le U$ the second alternative is impossible as $s\to0$, and the right side of (5) is $o(n)$ by (4). This proves the middle line of (1). For $t_h\to\infty$ it suffices to treat subsequences where $t_h s/\log t_h$ stays bounded. Then $s\to0$ and $\log(1/s)\ge\log t_h-\log\log t_h-O(1)$. Equation (5) must hold. Dividing by $n$, applying (4) and using $\log p/n\to\log2$ proves the last line of (1).

Under the hypotheses of (2), (4) gives $D/n\le(B+o(1))g/v$. Also $t_h\le hH\le(b+o(1))v/g$. If (5) held, it would imply $\log2\le Bb+o(1)$, contrary to the choice of $b$. Thus $Q$ is the minimal polynomial of $\alpha^h$ and $t_h=O(s)\to0$. The first line of (1) now yields (2). The bounds are uniform because the proof applies to any selection of exponents from the indicated interval along any such sequence.

## How many prime exponents can preserve the rate?

Fix $0<a<b<(\log2)/B$. Suppose that along a sequence as above at least a fixed fraction $\lambda>0$ of the primes $q$ with $a v/g^2\le q\le b v/g^2$ satisfy $g_q\le B g$. Then

~~~math
               \liminf \frac{g^2\log d}{\log(1/g)}
                         \ge\lambda(b-a).                              \tag{6}
~~~

Indeed (2) forces $e_q>1$ for each such prime once $g$ is small. The product of $q-1$ over all primes at which a generator of this number field can lose degree is at most $d$. Writing $V=v/g^2$, the interval contains $(b-a+o(1))V/\log V$ primes by the prime number theorem, and each contributes $\log(q-1)=\log V+O_{a,b}(1)$ to that product's logarithm. This proves (6). [Proof of the field-degree product inequality (2)](../2026-12-12/which-prime-strides-can-keep-the-original-binary-word-slow.md#a-degree-bound-shared-by-all-generators-of-one-number-field)

Consequently such a family obeys $g\gg_{a,b,\lambda}\sqrt{\log\log d/\log d}$ as $g\to0$. For example, if $g<(\log d)^{-1/4}$ then $v>\tfrac14\log\log d$ and (6) gives the assertion directly. Larger $g$ satisfies it already. At a given mark the degree test is finite and exact. Equation (6) gives a **lower** bound on the degree needed for many slow prime powers, of size $\exp((\lambda(b-a)-o(1))v/g^2)$. There is no degree ceiling independent of the prime in this estimate. Establishing a uniform positive lower bound for the rate of the original scalar remains open.
