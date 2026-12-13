# What addition and multiplication recover from reciprocal progression starts

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, $r=2^{-1-\lceil n^{2/3}\rceil}$, and $x,y\in\mathbb F_p^\times$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$. For $s>0$ define the symmetric set

```math
 B_m(s)=\{h\in\mathbb F_p:\|hx^j/p\|_{\mathbb R/\mathbb Z}\le s
                    \text{ for }0\le j\lt m\}.
```

Let $C_m$ consist of the nonzero $h$ for which both $hx^j$ and $y/(hx^j)$ have centered representative of magnitude at most $pr$ for $0\le j<m$. Writing $u_m=yx^{1-m}$ gives $`C_m=B_m(r)\cap (u_m/(B_m(r)\setminus\{0\}))`$, by reversing the reciprocal progression. Thus $-C_m=C_m$ and $u_m/C_m=C_m$. Put $B=B_n$ and $C=C_n$. At this one ratio the following hold uniformly in the hyperbola parameter $y$.

- If $|C|\ge p^{1/2+\delta}$ for fixed $\delta>0$, take any fixed integer $k\ge3$ with $(2k-3)\delta>1/2$. For all sufficiently large $p$,

  ```math
                B(r/8)\subseteq kC\subseteq B(kr).
  ```

  Here $kC$ denotes an ordinary $k$-fold sumset. For even such $k$ the products of pairs from $kC$ give the entire prime field.
- If $|C|\ge p^{3/5+\delta}$, then $`|C+C|=\sqrt{p|C|}\,p^{o(1)}`$. If $|C|\ge p^{2/3+\delta}$, already $B(r/2)\subseteq C-C$. If $|C|\ge p^{3/4+\delta}$, every nonzero field element occurs both as a quotient and as a product of two starts.
- At a fixed nontorsion unit of small Mahler measure there are sets of starts $A\subseteq C$ on which multiplication by $x$ retains a proportion at least $\exp[-(2\log M+o(1))j]$ through **every** one of the first $j$ shifts, simultaneously over a linear range of $j$. The final section gives the range and shows that these subsets retain the exponent of $|C|$.

The estimates concern the starts at a specified ratio. The total number of progressions after summation over ratios and its relation to the infimum of Mahler measures are given by the hyperbola count. [Count of progressions and small doubling at each aperture](counting-long-geometric-progressions-on-one-modular-hyperbola.md#reciprocal-pairs-at-each-active-ratio)

## A Fourier approximation on the reciprocal intersection

Use normalized Fourier transforms and normalized additive convolution in this section. With $D=B(r/2)$, $\eta=|D|/p$, put

```math
        W=(\mathbf1_D*\mathbf1_{-D})/\eta,\qquad
        f(h)=W(h)W(u_n/h)\quad(h\ne0),\qquad f(0)=0.
```

The function $W$ has mean $\eta$, values in $[0,1]$, support in $B(r)$, and nonnegative Fourier coefficients of sum $W(0)=1$. Consequently $0\le f\le\mathbf1_C$. Throughout the proof $p^{o(1)}$ in comparisons between apertures can be taken as $\exp(O_k(n^{1/3}))$ for each fixed number of doublings or halvings. Indeed a modular pigeonhole relation of degree $O(n^{1/3})$ and coefficient one-norm less than $1/(8r)$ annihilates the centered phase vectors at aperture $2r$ as real vectors. Packing their subspace in the maximum norm bounds $|B(2s)|/|B(s)|\le\exp(O(n^{1/3}))$ for $0<s\le r$. The same relation with a smaller digit bound gives the comparison through $s=kr$ for fixed $k$. [Pigeonhole relation and packing](counting-long-geometric-progressions-on-one-modular-hyperbola.md#how-many-ratios-occur)

For every Fourier index $\xi$ one has

```math
 \widehat f(\xi)=\eta\,\widehat W(\xi)+E_\xi,\qquad
                         |E_\xi|\le3p^{-1/2}.                            \tag{1}
```

In the expansion of $W(u_n/h)$ its constant coefficient gives $\eta\widehat W(\xi)$ up to the omitted point $h=0$. For each other coefficient expand $W(h)$ as well. The resulting complete additive character sum on $h\ne0$ is either a Kloosterman sum bounded by $2\sqrt p$ or a single reciprocal harmonic with sum $-1$. The total coefficient cost is at most one. In particular $\mathbb E f=\eta^2+O(p^{-1/2})$. [Complete reciprocal sum estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#individual-frequencies-and-every-prescribed-nonzero-product)

For an upper bound on $|C|$, majorize $\mathbf1_{B(r)}$ by $`(\mathbf1_{B(2r)}*\mathbf1_{-B(r)})/(|B(r)|/p)`$. Its mean is $|B(2r)|/p$ and its Fourier absolute sum is at most $\sqrt{|B(2r)|/|B(r)|}$. Applying the same complete sum to the product of this majorant at $h$ and $u_n/h$ gives

```math
           |C|\le p^{o(1)}(p\eta^2+\sqrt p).
```

If $|C|\ge p^{1/2+\delta}$, it follows from this and the minorant that $\eta\ge p^{-1/4+\delta/2-o(1)}$ and $p\eta^2=|C|p^{o(1)}$. Parseval applied to $f-\eta W$ now gives $\sum_\xi|E_\xi|^2\ll\eta^2$, since $f^2\le f$.

## Recovering the smaller interval by bounded addition

For $k\ge3$ the normalized $k$-fold convolution satisfies

```math
 \| f^{*k}-\eta^k W^{*k}\|_\infty
    \ll_k p^{-1/2}\eta^{2k-3}+p^{-(k-2)/2}\eta^2.                     \tag{2}
```

Indeed sum the Fourier bound $|(b+e)^k-b^k|\ll_k |e||b|^{k-1}+|e|^k$, with $b=\eta\widehat W(\xi)$ and $e=E_\xi$. Use $\widehat W\le\eta$ and $\sum\widehat W=1$ for the first term, and the two bounds on $E$ for the second.

On $B(r/4)$ the autocorrelation $W$ is at least $|B(r/4)|/|D|=p^{-o(1)}$. For any $z\in B(r/8)$, let $k-1$ summands range over $B(r/(8k))$; the remaining summand is in $B(r/4)$. Hence $`\eta^k W^{*k}(z)\ge \eta^{2k-1}p^{-o(1)}`$. Dividing (2) by this lower bound costs at most

```math
           p^{o(1)}\big(p^{-1/2}\eta^{-2}
                  +p^{-(k-2)/2}\eta^{-(2k-3)}\big)=o(1)
```

under $(2k-3)\delta>1/2$. Thus every $z\in B(r/8)$ has at least $p^{k-1-o(1)}\eta^{2k-1}$ ordered representations by starts. The inclusion $kC\subseteq B(kr)$ follows from the triangle inequality for every phase. At the smaller aperture $r/8$ the reciprocal minorant estimate still has positive main term at every prescribed nonzero product, because $|B(r/16)|/p\ge\eta p^{-o(1)}$. Thus $`B(r/8)\,B(r/8)=\mathbb F_p`$, including zero. This proves the product conclusion, in fact for every $k$ satisfying the stated hypotheses.

This has a direct consequence for the ordinary subset sums $S_n(x)$. For every $h\in kC$, the phase $hz/p$ lies within $nkr=o(1)$ of an integer for every $z\in S_n(x)$. Thus the Fourier sum over the distinct endpoints has modulus at least $(1-o(1))|S_n(x)|$ on $kC$. Parseval gives $|S_n(x)|\le(1+o(1))p/|kC|\le p^{o(1)}\sqrt{p/|C|}$ in the square-root range above. The first bound also uses the actual size of the measured sumset.

For two summands the support alone has a stronger estimate than (2) gives. From (1),

```math
             \sum_\xi|\widehat f(\xi)|^4\ll\eta^7+p^{-1}\eta^2 .
```

Here $\sum \widehat W^4\le\eta^3$ and $\sum|E|^4\ll p^{-1}\eta^2$. Cauchy–Schwarz on the support of $`f*f`$ gives

```math
       |C+C|/p\gg\frac{(\mathbb E f)^4}{\eta^7+p^{-1}\eta^2}
                     \gg\min(\eta,p\eta^6).
```

When $|C|\ge p^{3/5+\delta}$ one has $p\eta^5\to\infty$ by a power. The lower bound is then $\gg p\eta$ for $|C+C|$. The upper bound $|B(2r)|\le p^{1+o(1)}\eta$ proves the stated exponent.

There is an ambient lower bound even without a progression hypothesis. For any $A\subset\mathbb F_p^\times$ satisfying $A=u/A$, put $s=|A|$, $b=|A+A|$. Majorize $\mathbf1_A$ by $`(\mathbf1_{A+A}*\mathbf1_{-A})/(s/p)`$, which is one on $A$ and has Fourier absolute sum at most $\sqrt{b/s}$. The reciprocal sum bound gives $`s\le b^2/p+2\sqrt p\,b/s`$. Thus $b\ge(1-o(1))\sqrt{ps}$ if $s/p^{2/3}\to\infty$, by first taking the case $b\le\sqrt{ps}$ in the error term. The progression starts attain this ambient lower exponent in that range.

## Prescribing shifts and ratios of starts

For every nonzero $z\in B(r/2)$, count $h,h+z\in C$. Require $h\in B(r/2)$, $u_n/h\in B(r)$ and $u_n/(h+z)\in B(r)$. These conditions suffice since $h+z\in B(r)$. For the first condition use an autocorrelation minorant at aperture $r/2$, of mean $|B(r/4)|/p$. For the other two use $W$. The two different simple poles at $0,-z$ ensure that any active reciprocal harmonic in the product gives a complete rational character sum of size $O(\sqrt p)$, even with an arbitrary linear harmonic from the first test. All three tests have Fourier absolute sum one. Removing the two poles affects the constant term by $O(1)$. Hence the number of such pairs is at least $p^{1-o(1)}\eta^3-O(\sqrt p)$, which is positive for $|C|\ge p^{2/3+\delta}$. The zero difference occurs as soon as $C$ is nonempty. [Distinct simple pole bound](../../solved-conjectures/research/lehmer-mahler-measure/when-products-of-nearly-lossless-frequencies-are-uniform-at-every-residue.md#counting-lists-of-fractional-linear-maps)

For arbitrary $v_1,\ldots,v_t\in\mathbb F_p^\times$, the two functions $\prod_i W(v_i h)$ and $\prod_i W(v_i^{-1}h)$ have nonnegative Fourier coefficients of sum one, and their means are each at least $\eta^t$ by taking all constant terms. Testing these functions at $h,u_n/h$ shows that

```math
   \#\{h:v_i h\in C\text{ for every }i\}
                  \ge(p-1)\eta^{2t}-2\sqrt p.                           \tag{3}
```

This bound is simultaneous over all prescribed multiplicative patterns and allows repeated multipliers. For $t=2$ it gives all quotients under the stated $p^{3/4+\delta}$ threshold. Since $C=u_n/C$, all nonzero products occur as well.

## The number retained under the action of the progression ratio

Fix a nontorsion algebraic unit $\beta$ of degree $d$ with $H=\log M(\beta)<(\log2)/4$. Choose $0<\theta\le1$ with $(1+\theta)H<(\log2)/4$. Such a $\theta$ exists, for example, for Lehmer's degree-ten Salem number. Work at any sufficiently large prime reducing $\beta$ to $x$, using the *same* $r$ as above throughout this argument. Uniformly over $n\le m\le\lfloor(1+\theta)n\rfloor$, and at each fixed positive multiple $r'$ of $r$,

```math
     |B_m(r')|\asymp_\beta p(r')^d M^{-(m-1)},\qquad
     |C_m|\asymp_\beta p r^{2d} M^{-2(m-1)},\qquad M=M(\beta).          \tag{4}
```

For the first estimate, the centered readings satisfy the minimal recurrence of $\beta$ exactly over the reals once $`r'\|P_\beta\|_1<1`$. The error is an integer of absolute value less than one. The first and last $d$ readings and inverse Vandermonde give trace coefficient bounds $O_\beta(r'\min(1,|\sigma\beta|^{-(m-1)}))$ at every embedding. Conversely a sufficiently small constant times this box satisfies all the inequalities. The modular trace lattice, after rescaling by these box widths, has covolume comparable to $M^{m-1}/(p(r')^d)$ and covering radius at most a fixed constant times its $`d`$th root; the norm bound also separates distinct points on this scale. The covolume tends to zero uniformly here. Counting lattice cells gives the estimate, with bounded multiplicity since the periods form a fixed lattice. For the second estimate use the majorant and minorant at apertures $2r,r/2$ as above. Their errors are $O_\beta(\sqrt p)$ by the first estimate. The main term exceeds this by a fixed power since $(1+\theta)H<(\log2)/4$ and $\log(1/r)=o(n)$. [Trace representation and covering radius](how-narrow-a-prescribed-fourier-annulus-can-be-at-a-fixed-unit.md#the-lattice-for-one-reducing-root)

Set $\epsilon_n=n^{-1/2}$. Choose $m$ minimizing $\log |C_t|+(2H+\epsilon_n)t$ over the indicated integer interval. By (4) this function is a constant independent of $t$ plus $\epsilon_n t+O_\beta(1)$, so $m=n+O_\beta(\sqrt n)$. Put $A=C_m$. It is a subset of the original starts with $|A|=p^{1-2\log_2 M-o(1)}$. For every $0\le j\le\lfloor(1+\theta)n\rfloor-m$ the exact overlap is

```math
 |A|e^{-(2H+\epsilon_n)j}
 \ \le\ \#\{h:h,xh,\ldots,x^j h\in A\}
       =|C_{m+j}|
 \ \le\ C_\beta |A|e^{-2Hj}.                                            \tag{5}
```

The equality follows because the consecutive windows cover every position from $0$ to $m+j-1$ on the same hyperbola $y$. The lower bound is the minimizing inequality, including at the first shift. The upper bound is (4). In particular $|A\mathbin{\triangle}xA|/|A|\le2(1-e^{-2H-\epsilon_n})$. Split primes supply the required high order on a positive proportion of primes in each large dyad by excluding the divisors of the short nonzero norms $N(\beta^j-1)$. [Fixed-unit prime selection](counting-long-geometric-progressions-on-one-modular-hyperbola.md#matching-lower-count)

If Lehmer fails, $H$ in (5) can be fixed arbitrarily small. The same $A$ then has sumset of size $`\sqrt{p|A|}\,p^{o(1)}`$, contains a translate in the multiplicative group of every prescribed pattern of any given fixed size by (3), and loses an arbitrarily small fraction under multiplication by $x$. Indeed (1)–(3) apply to $C_m$ with the fixed-unit aperture comparisons (4), also at this selected width. Thus small boundary under the ratio, minimum possible additive doubling in this size range at the level of exponents, and full multiplicative expansion can coexist in the original reciprocal-interval construction. A positive absolute lower bound on the loss rate $2H$ would require a uniform Mahler gap.
