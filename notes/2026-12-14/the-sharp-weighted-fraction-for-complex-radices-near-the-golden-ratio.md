# Sharp fractions for weighted subset sums of complex powers

For a complex number $z$ and positions $0,\ldots,a-1$, let $B_a(z)$ be the greatest number of positions one can keep such that, at every target $y$, the sum of $2^{-|I|}$ over nonempty retained subsets $I$ with $\sum_{j\in I}z^j=y$ is at most one. For each $L\ge2$ define $b_L>1$ by
```math
            \sum_{j=0}^{L-1} b_L^{-(2j+1)}=1,\qquad
            d_L=\frac{2L-1}{2L+1}.
```
These thresholds increase to the golden ratio $\varphi$. For **every complex** $z$ of modulus at least $b_L$ and every width $a$,
```math
                         B_a(z)\ge\lceil d_L a\rceil .
```
The same selection passes if the empty subset contributes one at zero. For nonreal $z$ the selected positions actually have **all subset sums distinct**. The limiting fraction is exact even for the weaker test excluding the empty subset:
```math
    \lim_{a\to\infty}\inf_{|z|\ge b_L}\frac{B_a(z)}a=d_L .
```
In particular the first two sharp fractions are $3/5$ and $5/7$. If $z$ is nonreal and $|z|\ge200/127$, **all** positions have distinct sums. For either sign of a real radix of magnitude at least $\varphi$, all positions pass the weighted test. The exact worst limiting weighted deficit over $|z|\ge r$ is asymptotic to $2\ln\varphi/\ln(1/(\varphi-r))$ as $r\uparrow\varphi$. The same first-order deficit holds even if the marks are restricted to negatives of Salem numbers. [Real selections and matching zero words](full-weighted-subset-sums-for-alternating-real-powers.md)

## A two-root estimate on a periodic selection

For a period $P$ and retained residues $W$, a collision at nonreal $z$ would give a difference of two binary words. Reverse the difference about its largest nonzero site and normalize its leading sign. The resulting polynomial $F(X)=1+\sum_{j>0}f_jX^j$ has coefficients in $`\{-1,0,1\}`$ and vanishes at $w=1/z$ and $\bar w$. If the largest site has residue $i$, only offsets with $(i-j)\bmod P\in W$ occur. For $0<u<1$, Jensen's formula at radius $\sqrt u$ and the arithmetic-geometric mean inequality give
```math
 |z|^4 u^2\le \int_0^{2\pi}|F(\sqrt u\,e^{it})|^2\,\frac{dt}{2\pi}
     \le S_i(u),\qquad
 S_i(u)=\frac{\sum_{h\in W}u^{(i-h)\bmod P}}{1-u^P}.
```
Indeed the two distinct roots contribute at least $`2\log(\sqrt u\,|z|)`$ to the mean of $\log|F|$, with nonnegative contributions from the remaining roots. Orthogonality gives the last inequality. The rule also applies to a polynomial times $F$ whose constant is one, using the actual squared norm of the product.

At $L=2$ use $`W=\{0,1,3\}`$ modulo five and $u=2/3$. For $i=0,3$ the bounds $S_i/u^2$ are $3591/844$ and $3807/844$. For $i=1$ the possible offsets are $0,1,3\bmod 5$ and $S_i=477/211$. If $f_1=0$, replace $S_i$ by $S_i-u$. Otherwise put $A(X)=F(\sqrt u X)$, $`E=\|A\|_2^2`$ on the unit circle and $C=\langle A,XA\rangle$. Only adjacent pairs $(5j,5j+1)$ contribute. Their first term has magnitude $\sqrt u$, so $|C|\ge\sqrt u(1-2u^5)/(1-u^5)$. The squared norm of $(1-(C/E)X)A$ is $E-C^2/E$. Applying the same two-root lower bound on the unit circle gives
```math
  |z|^4\le
  \frac{S_i-u(1-2u^5)^2/((1-u^5)^2 S_i)}{u^2}
  =\frac{618505}{134196}.
```
Each of the bounds in this case is less than $(2931/2000)^4$, and $2931/2000<b_2$.

* At $L=3$ use $`W=\{0,1,2,4,5\}`$ modulo seven with $u=7/10$. The largest $S_i/u^2$ equals $2598170000/449646393<(39/25)^4$, with $39/25<b_3$.
* At $L=4$ use $`W=\{0,\ldots,6\}`$ modulo nine and $u=2/3$. Each $S_i/u^2<(8/5)^4$, with $8/5<b_4$.
* For $L\ge5$, keep every position. At $u=2/3$ the unmasked bound is $|z|^4\le27/4$ and $(27/4)^{1/4}<16119/10000<b_5$.

For each periodic mask a direct count over one period gives at least $\lceil |W|a/P\rceil$ positions in every prefix. The estimates therefore prove the nonreal selection. For real $z$ use the real selection with the same fraction. At the negative real radix $-b_L$, distinct translates of a binary zero word give $B_a(-b_L)\le d_L a+O_L(1)$. This proves sharpness. The same upper and lower bounds hold on unbounded eligible prime inputs with this mark. The asymptotic deficit follows by squeezing between successive $b_L$, using $(\varphi-b_L)(b_L+1/\varphi)=b_L^{-(2L-1)}$. The reciprocal palindrome examples in the real proof give the matching first-order upper obstruction for Salem marks. [Zero-word packing, prime realization and reciprocal examples](full-weighted-subset-sums-for-alternating-real-powers.md)

## Exact angle certificate for the full nonreal list

Here allow all real coefficients $|f_j|\le1$ after the unit constant. Write $w=r e^{i\theta}$ and $c=|\cos\theta|$. Let $D_0=0$, $D_1=1$ and $D_{j+1}(c)=2cD_j(c)-D_{j-1}(c)$. If $F(w)=0$, the imaginary part after rotation by $e^{-ik\theta}$, divided by $\sin\theta\ne0$, requires
```math
       |D_k(c)|\le \sum_{j\ge1} r_0^j |D_{|j-k|}(c)|
       \qquad (r\le r_0,\quad 1\le k\le10).
```
The absolute values remove the sign of $\cos\theta$. At the single rational radius $r_0=127/200$, these ten conditions have **no common solution** in the closed interval $0\le c\le1$.

The linked rational certificate subdivides that interval dyadically. On each subinterval it proves a strict reverse inequality for at least one $k$. It computes $D_j$ at the rational midpoint through $J=40$. The tail of the right side is at most
```math
       r_0^{J+1}\frac{(J+1)-Jr_0}{(1-r_0)^2}.
```
Indeed $|D_j|\le j$. The derivative bound $\lvert D_j^{(1)}\rvert\le M_j=j(j^2-1)/3$ follows by writing $D_j(\cos\theta)$ as the sum of the exponentials with frequencies $j-1,j-3,\ldots,1-j$. Pair conjugates and use $\lvert T_v^{(1)}\rvert\le v^2$ for the Chebyshev cosine polynomials. The sum of those squared frequencies is $M_j$. The absolute value has the same Lipschitz bound. A midpoint margin after deducting the tail thus suffices if it exceeds the interval's half-width times $M_k+\sum_{j=1}^J r_0^jM_{|j-k|}$. All comparisons use integers after scaling. The resulting partition has 944 intervals with maximum depth 15. The proof covers every angle, radius and finite word length in the stated range. [Rational certificate for both the periodic and full masks](verify_complex_periodic_masks.py)

Beaucoup, Borwein, Boyd and Pinner studied the minimum root modulus on a prescribed ray for coefficients in a real interval. For coefficients in $[-1,1]$ they reported a radius of approximately $0.63560642$ at angle $203\pi/684$. The exact lower radius $127/200=0.635$ above applies simultaneously to all nonreal rays. [*Power series with restricted coefficients and a root on a given ray*](https://doi.org/10.1090/S0025-5718-98-00960-0)

## Removing the exponent gcd without losing the percentage

At an eligible prime take the marked irreducible polynomial $P$ for the short prefix. Every binary equality at the prime lifts to an equality at a root $\alpha$ of $P$, and conversely. If there is no signed relation, simply keep the whole list. [Original-prime equality transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Let $h$ be the gcd of the positive exponents with nonzero coefficients in $P$ and write $P(X)=Q(X^h)$. Put $\beta=\alpha^h$. Since $P$ is irreducible, $Q$ is irreducible and $[\mathbb Q(\alpha):\mathbb Q(\beta)]=h$. Therefore $1,\alpha,\ldots,\alpha^{h-1}$ are linearly independent over $\mathbb Q(\beta)$. Each subset sum specifies its $h$ subtotals on the exponent classes modulo $h$ uniquely. Within each class the powers form a prefix with multiplier $\beta$. For any fixed family of selections the fiber masses **including the empty word** multiply over the classes. Thus any fraction guaranteed at every width for the inclusive test on $Q$ passes to $P$ with exactly the same fraction, independently of $h$. The same argument applies to ordinary distinct sums. It requires no multiplicative order assumption on the residue $x^h$.

In particular, if **any conjugate of the compressed root** $\beta$ has modulus at least $b_L$, at least $\lceil d_La\rceil$ positions pass the weighted test at the original prime. If that conjugate is nonreal the retained sums are distinct. If it is nonreal of modulus at least $200/127$, all $2^a$ original sums are distinct. These conclusions allow $h$ to grow arbitrarily and the largest modulus of the original conjugates of $\alpha$ to tend to one. The sharp examples with $h$ a power of two attain $d_L$ even in that regime. [Irreducible substituted examples](full-weighted-subset-sums-for-alternating-real-powers.md#a-nonreal-family-whose-maximum-conjugate-modulus-tends-to-one)

There is also a uniform positive percentage for *every* nontorsion compressed polynomial of degree at most $D$, with all exponent gcds allowed. The reciprocal of its monic polynomial has constant one, so Dimitrov's house bound gives a conjugate $\beta'$ with $|\beta'|^{4D}\ge2$. On every exponent class keep every $4D$-th position starting with the first. At this stride the largest magnitude strictly exceeds the sum of all earlier magnitudes on a finite prefix, giving distinct sums. Summing the prefix counts retains at least $\lceil a/(4D)\rceil$ original positions. For the weighted test the same argument gives the larger fraction $\lceil a/k\rceil$, with $k=\lceil4D\log_2\varphi\rceil$. At this stride $|(\beta')^k|\ge\varphi$. Apply the inclusive real bound or the nonreal distinct-sums bound at this powered conjugate in each exponent class. A uniform percentage for unbounded compressed degree and compressed conjugate moduli tending to one remains open. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)
