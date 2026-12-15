# A prescribed almost arithmetic list for the three-site interval test

For a prime $p$ put $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Call $x\in\mathbb F_p^\times$ eligible if its order is at least $n$. For a set $I$ of nonnegative indices write $Y_I(x)$ for the number of distinct binary subset sums of the powers $x^i$ at $i\in I$. Write $Y_a$ for the full set of indices from zero to $a-1$.

Fix any integer $K>64C_4$, where $C_4=(24^{24}\exp(48\cdot138^{69}))^5$. For $a\ge2$ use the following list, which depends only on $a$.

~~~math
 \ell=\lfloor\log_2 a\rfloor,\qquad
 \tau_a=K+\ell/a,\qquad
 I_a=\{\lfloor j\tau_a\rfloor: j\in\mathbb Z_{\ge0},\ j\tau_a\lt a\}.
~~~

It has $m=\lceil a/\tau_a\rceil\sim a/K$ sites. Consecutive gaps are $K$ or $K+1$, and exactly $\lfloor(m-1)\ell/a\rfloor\le\ell/K$ of them are $K+1$.

**The following statements are equivalent.**

1. There is a constant $c>0$ such that $Y_a(x)\ge\exp(ca)$ at every eligible $x$ for all sufficiently large primes.
2. There is a constant $c'>0$ such that $Y_{I_a}(x)\ge\exp(c'm)$ for all sufficiently large primes and all eligible $x$ satisfying the following test. Every set $`b+t\{0,\ldots,\lfloor p^{3/5}\rfloor-1\}`$, with $b\in\mathbb F_p$ and $t\in\mathbb F_p^\times$, contains at most three of the sampled powers.

The same equivalence holds for any fixed interval exponent $0<\theta<2/3$ in place of $3/5$. One can also use the length $L(p)$ in the last section, closer to $p^{2/3}$. At exponents greater than $1/2$ the number three is the smallest possible for a list of at least three sites. For any three residues, take their two differences from the first one. Partition the pairs of their $p$ simultaneous scalar multiples into $\lfloor\sqrt{p-1}\rfloor^2$ boxes of side $O(\sqrt p)$. Subtracting two pairs in one box puts both differences into such a box about zero after one nonzero dilation. The three residues belong to an interval of length $O(\sqrt p)$ after that dilation. The exponential lower bound in statement 2 remains open.

## Choosing the width before reduction

For any $I\subseteq[0,a)$, the translate-cover estimate gives $\log Y_I(x)\ge |I|\log Y_a(x)/(2a-1)$. Indeed, take the lexicographically first word for each full sum and apply Shearer's inequality to the $2a-1$ translates of $I$ restricted to the full row. Each index is covered $|I|$ times. The partial word on each translate is itself first for its partial sum and therefore has at most $Y_I(x)$ possible values. This proves the first implication with $c'=c/2$. [Translate-cover estimate](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

Suppose statement 1 fails. The exact transfer for the full row gives reciprocal nontorsion algebraic units whose native binary rates tend to zero. The bound $s(\alpha)\ge (1-M(\alpha)^{-2})/2$ makes their logarithmic Mahler measures tend to zero. Replace each unit by the product of the conjugates in one class modulo root-of-unity quotients. All classes have equal size. Their distinct products are conjugate, have pairwise nontorsion quotients, and together give the same Mahler measure. The result is a sequence of reciprocal units $\alpha$ with $H=\log M(\alpha)\to0$ and degrees $d\to\infty$, since bounded degree and bounded measure give finitely many minimal polynomials. Only $H$ and $d$ of these new units enter the estimates below. [Full-row transfer and binary rate](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint) · [Class products](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

At these units there are at most $C_4$ normalized patterns of four distinct powers in a rational affine plane. Let $S$ be the span of any such pattern. A rational affine dependence, translated to start at exponent zero and cleared of denominators, gives a nonzero integral polynomial with at most four terms and degree at most $S$ divisible by the minimal polynomial of $\alpha$. Dobrowolski's sparse-factor bound gives $e^H-1\ge 0.31d/(4! S)$. In particular $S\gg d/H$ uniformly along the sequence. [Uniform pattern bound](an-absolute-bound-for-four-coplanar-power-patterns.md) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Let $A$ be the least power of two at least $d\log(2d)/\sqrt H$. We have $A\asymp d\log d/\sqrt H$ and $\log A\asymp\log d$. The second comparison follows, for example, from Voutier's lower bound $H>\tfrac14(\log\log d/\log d)^3$ for $d\ge3$. For real $u\in[A,2A)$ keep $\ell=\log_2 A$ fixed and let $J$ be the interval traced by $f(u)=1/(K+\ell/u)$. Its length is comparable to $\ell/A$ with constants depending only on $K$. Hence every recorded span $S<2A$ satisfies $S|J|\gg_K 1/\sqrt H$. [Voutier, Theorem](https://arxiv.org/abs/1211.3110)

For each such $S$, discard the points $w\in J$ with $`\|Sw\|_{\mathbb R/\mathbb Z}\le2/K`$. Complete periods and the two end pieces bound their combined length by $4|J|/K+2/S$. Summed over at most $C_4$ spans, the discarded fraction is at most $4C_4/K+O_K(C_4\sqrt H)<1$ eventually. Take a remaining $w=f(u)$ and round down to $a=\lfloor u\rfloor$. Since $f'(u)=\ell/(Ku+\ell)^2$, this rounding changes $Sf(u)$ by $O_K(\ell/A)$ for every $S<2A$. Thus $`\|Sf(a)\|_{\mathbb R/\mathbb Z}>1/K`$ for all these spans.

Each sampled index $i=\lfloor j\tau_a\rfloor$ satisfies $i f(a)\in(j-f(a),j]$. Any difference $S'$ of two sampled indices must therefore have $`\|S'f(a)\|_{\mathbb R/\mathbb Z}\le f(a)\le1/K`$. Spans at least $2A$ exceed the width as well. Consequently every four sampled powers of $\alpha$ are affinely independent over $\mathbb Q$.

The full native count at this width satisfies

~~~math
 \log Y_a(\alpha)\le (a-1)H+d\log(Ca)
~~~

for an absolute $C$. Under an embedding $\sigma$, every sum has absolute value at most $a\max(1,|\sigma\alpha|)^{a-1}$. Use intervals of length $1/3$ on each real coordinate and on the two coordinates of each complex place. Two sums in the same box would differ by an algebraic integer of absolute value less than one at every embedding, hence would coincide. Multiplying the numbers of intervals gives the bound. In particular $\log Y_{I_a}(\alpha)/m=O_K(\sqrt H)$.

## Primes whose natural width is the selected width

Put $X=2^{2^a}$. Every prime in $(X,2X]$ has $n=2^a+1$ and the desired natural width $a$. We count prime ideals in $F=\mathbb Q(\alpha)$ before passing to rational primes. Its absolute discriminant $D$ satisfies $\log D\le d\log d+2(d-1)H$ by the Vandermonde determinant and Hadamard's inequality for the minimal polynomial.

The unconditional prime ideal theorem gives $\gg X/\log X$ degree-one prime ideals of $F$ with norms in $(X,2X]$, uniformly along this sequence. To check the field dependence, apply Lagarias–Odlyzko to the trivial extension $F/F$. Its degree parameter over $\mathbb Q$ is $d$, and $\log X\ge10d(\log D)^2$ eventually. At either endpoint $y=X,2X$ the error is bounded by $C y\exp(-c\sqrt{\log y/d})$ plus $`\mathop{\mathrm{Li}}(y^\beta)`$ if the exceptional zero exists. Their Theorem 1.4 bounds $(1-\beta)^{-1}$ by $\max(4d!\log D,C D^{1/d})$. Since $a/(d\log d)\to\infty$ and $\log\log X=a\log 2+O(1)$, both errors are $o(X/\log X)$. Prime ideals of higher residue degree in the dyad lie over rational primes at most $\sqrt{2X}$ and number at most $d\sqrt{2X}$. This proves the count. [Lagarias and Odlyzko, Theorems 1.3 and 1.4](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf#page=5)

A degree-one prime ideal gives a scalar $x$ by reduction. Exclude those dividing $\prod_{1\le j\le n}(\alpha^j-1)$. The logarithm of its absolute norm is at most $nd\log2+n(n+1)H/2$. Dividing by $\log X$ bounds the number of excluded ideals by $O(d+\log X)$ since $H\le1$. Every remaining $x$ is eligible.

Let $L$ bound the permitted interval lengths in this dyad. If four sampled powers reduce into one such interval, factor out the power with the smallest exponent. Their three differences from that site become $v_i=\alpha^{j_i}-1$ with $0<j_i<a$. They are linearly independent over $\mathbb Q$ and their reductions lie in one multiple of $[-L,L]$. For $h=\lceil4\sqrt L\rceil$, the $(h+1)^3$ sums of these reductions with coefficients from $0$ through $h$ have at most $6hL+1$ possible values. Thus the prime ideal divides a nonzero algebraic integer $\sum c_i v_i$ with $|c_i|\le h$ and not all $c_i$ zero.

There are $O(a^3L^{3/2})$ choices of offsets and coefficients. Each resulting nonzero norm has logarithmic absolute value at most $d\log(6h)+aH$. Each degree-one prime ideal dividing the corresponding element contributes at least $\log X$ to that bound, even when several ideals lie over the same rational prime. For $L=\lceil(2X)^\theta\rceil$ the exclusions therefore total $O(d a^3 X^{3\theta/2})=o(X/\log X)$ if $\theta<2/3$. There are still degree-one primes passing every test. Reduction can only identify binary sums, so their normalized sampled counts are at most $O_K(\sqrt H)\to0$. This contradicts statement 2 and proves the reverse implication.

For the same reason one may take

~~~math
 L(p)=\left\lfloor\frac{p^{2/3}}{(\log p)^{2/3}(\log\log p)^{8/3}}\right\rfloor .
~~~

Indeed $a\asymp\log\log X$, and the excluded proportion of the available prime ideals is then $O(d/a)=o(1)$.

## One sufficiently short interval with three sites forces positive growth

Fix $B>0$. Suppose some three of the original $a$ powers lie in a single translated and dilated interval of length at most $p^{B/a}$. At every sufficiently large eligible prime the full row and the prescribed sample then satisfy

~~~math
 \min\!\left(\frac{\log Y_a(x)}a,\frac{\log Y_{I_a}(x)}m\right)
 \ge \min\!\left(\frac{1-\rho^{-2}}2,\frac{\log2}{B}\right)-o_{B,K}(1),
~~~

where $\rho$ is the positive root of $T^3-T-1$. Thus one can restrict statement 2 further by requiring every interval of this shorter length to contain at most two original sites.

If all full-row words are distinct, both rates equal $\log 2$. Otherwise the short-width transfer identifies their full partition with that of a nontorsion unit $\gamma$ of degree $d<a$ whose minimal polynomial vanishes at $x$. All masked partitions then also agree. Write $s(\gamma)$ for its limiting binary support rate. At the native unit any mask $I$ has $\log Y_I(\gamma)\ge |I|s(\gamma)$. Apply the translate-cover proof above to $N$ consecutive positions with at most $N+a-1$ translates of $I$, then let $N$ tend to infinity. If $M(\gamma)\ge\rho$, the binary rate bound $s(\gamma)\ge(1-M(\gamma)^{-2})/2$ suffices. The remaining unit is reciprocal by Smyth's theorem. [Short-width transfer, Smyth bound and binary rate](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

Let $h_1,h_2,h_3$ be the distinct integer interval coordinates for the three sites and $j_1,j_2,j_3$ their exponents. The polynomial with coefficients $h_2-h_3,h_3-h_1,h_1-h_2$ at these exponents has coefficient sum zero, coefficient norm at most $2p^{B/a}$ in the sum of absolute values, and vanishes at $x$. Its value at $\gamma$ is nonzero. Otherwise the corresponding three points $(\gamma^{j_i},\gamma^{-j_i})$ would be collinear, contrary to the Vandermonde determinant obtained by multiplying the columns $(1,\gamma^{j_i},\gamma^{-j_i})$ by $\gamma^{j_i}$. Taking the nonzero norm therefore gives

~~~math
 p\le (2p^{B/a})^d M(\gamma)^{a-1}.
~~~

Since $d<a$ and $M(\gamma)<\rho$, this forces $d/a\ge 1/B-o_B(1)$ uniformly in $x$. All words on exponents below $d$ are distinct at $\gamma$. The prescribed sample contains $\lceil d/\tau_a\rceil$ such exponents, a fraction at least $d/a-O(1/m)$ of its sites. This gives both asserted rates.
