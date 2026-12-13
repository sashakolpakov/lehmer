# Which orders can come from a cyclotomic factor of a binary return?

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have order $q$. Suppose two binary words agree at $x$. Trim the zero ends of their nonzero signed difference $F\in\mathbb Z[T]$. Write $m=\deg F$, $W$ for its number of nonzero coefficients, and $B=F\bmod 2$ for the polynomial recording the differing sites. A cyclotomic factor is marked if it divides $F$ over the integers and vanishes at $x$ modulo $p$.

At every prime, a marked cyclotomic factor forces each of the following order bounds when its stated hypothesis applies.

* For arbitrary support, $q\le m K(W)$, where $K(W)$ is the largest squarefree integer $r$ with $\sum_{\ell\mid r,\ \ell\ {\rm prime}}(\ell-2)\le W-2$. In particular $\ln K(W)\le(1+o(1))\sqrt{W\ln W}$ as $W\to\infty$.
* If $B$ divides $\prod_j(T^{a_j}-1)$ over $\mathbb F_2$, then $q\le 2\sum_j a_j$. For one binomial the stronger divisibility $q\mid 2a_1$ holds. The weight is unrestricted.
* If $u$ and $v$ are the positive and negative coefficient counts and $u\ne v$, then $q\le\pi m\sqrt{W/(2|u-v|)}$. For coefficients of one sign the stronger bound $q\le2m$ holds.

Consequently the torsion case by itself gives an unconditional **exponential original binary support** at every prime if $q\ge\epsilon n$, $m\le Cn$ and $W$ is bounded. The same conclusion holds with arbitrary $W$ when $\sum_j a_j\le Cn$, or when $|u-v|\ge\epsilon W$ and $m\le Cn$. Indeed the order is between two positive fixed multiples of $n$. In this range the largest atom of the fair binary word is at most $\exp(-c n)$, so at least $\exp(c n)$ endpoints occur. For $q/n\to\infty$ these same hypotheses exclude the marked torsion factor outright. [Every-prime binary growth from the order](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#separating-a-power-return)

## Three order bounds at an individual prime

If $\Phi_t$ is marked then $q\mid t$. Indeed $\Phi_t$ divides $T^t-1$. In fact $q=t$ whenever $m<p-1$. Otherwise $p\mid t$ would force $\varphi(t)\ge p-1$; if $p\nmid t$ the factors of $T^t-1$ are pairwise coprime modulo $p$, so any root of $\Phi_t$ has exact order $t$.

Evaluate $F$ at a primitive complex $`t`$th root $\zeta$ and choose a minimal nonempty vanishing block of its terms. The block has at least two distinct exponents. Its reduced exponent $r$ is the least common multiple of the orders of all ratios $\zeta^{e_i-e_j}$ within the block, keeping the signs as rational coefficients. The theorem of Conway and Jones makes $r$ squarefree and gives $\sum_{\ell\mid r}(\ell-2)\le W-2$ over its prime divisors. For any pair in the block, $t\mid r(e_i-e_j)$, hence $t\le rm$. For the asymptotic bound on $K(W)$, a maximizing set of primes costs $\sum(\ell-2)\le W$. For $y=\sqrt{W\ln W}$ and $c=\ln y/(y-2)$, monotone decrease of $\ln v/(v-2)$ at $v>2$ gives

```math
 \ln r\le cW+\sum_{\ell\le y}(\ln\ell-c(\ell-2))
       =(1+o(1))\sqrt{W\ln W}.
```

Here the sums are over primes. The prime number theorem gives $\sum_{\ell\le y}\ln\ell\sim y$ and $\sum_{\ell\le y}(\ell-2)\sim y^2/(2\ln y)\sim W$. [Conway and Jones's conductor bound, Lenstra's survey, Theorem 2.6](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1979d/art.pdf#page=11)

For the second assertion, write $t=2^b s$ with $s$ odd, and put $e=1$ for $b=0$, $e=2^{b-1}$ for $b\ge1$. In characteristic two, $`\overline{\Phi_t}=\overline{\Phi_s}^{\,e}`$. Choose a primitive $`s`$th root $z$ in $\overline{\mathbb F}_2$. Its multiplicity in $T^{a_j}-1$ is zero unless $s\mid a_j$, in which case it is $2^{v_2(a_j)}$. Divisibility by $\overline{\Phi_t}$ gives

```math
 t\le 2se\le 2\sum_{j:\,s\mid a_j}s2^{v_2(a_j)}\le2\sum_j a_j.
```

In the one-factor case also $s\mid a_1$ and $2^b\mid2a_1$. A full interval of $m+1$ differing sites has $B\mid T^{m+1}-1$, giving $q\mid2(m+1)$. More generally the sites of a cube $`\{\sum_j\epsilon_j a_j:\epsilon_j\in\{0,1\}\}`$ with unique representations have $B=\prod_j(1+T^{a_j})$, so $q\le2m$ for every assignment of signs to all its sites. The factor $2$ in the span bound is attained by $F=1+T^m$ at conductor $2m$. [Full-interval order bound for polynomials with odd coefficients](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.721/)

For the imbalance bound choose $\zeta=\exp(2\pi i/t)$ and center the exponents at $m/2$. Taking real parts in the vanishing sum and subtracting from $F(1)$ gives

```math
 |u-v|\le \sum_{i:\, F_i\ne0}\big(1-\cos(2\pi(i-m/2)/t)\big)
       \le W\pi^2 m^2/(2t^2).
```

When all signs agree, the rotated terms have positive real part if $t>2m$, which precludes vanishing.

## A height bound for every nontorsion factor from the same mask

Suppose $B$ divides $\prod_{i=1}^k(T^{a_i}-1)$ over $\mathbb F_2$, and put $D=\sum_i a_i$. If $P$ is any nontorsion monic irreducible factor of $F$ of degree $d$, then

```math
              \ln M(P)\ge \frac{d\ln2}{2^kD} .                         \tag{1}
```

Thus with bounded $k$ and $D\le Cn$, a factor of degree at least $\epsilon n$ has a uniform positive log Mahler measure. Along a sequence of factors of decreasing positive log measure tending to zero, their degrees must be $o(n)$ under the same hypotheses.

Let $\alpha$ be a root of $P$ and $O$ the ring of integers of its field. Since $\overline P\mid B$, the product $\prod_i(\alpha^{a_i}-1)$ belongs to $2O$. For any prime ideal above $2$, write $v$ for its normalized valuation and $e=v(2)$. For an algebraic integer $u$, the identity $u^2-1=(u-1)(2+u-1)$ shows that squaring raises $v(u-1)$ by at least $\min(v(u-1),e)$. When the sum of the valuations over the $k$ factors is at least $e$, the sum of these increases is also at least $e$. Induction at every prime above $2$ gives

```math
              \prod_i(\alpha^{2^ja_i}-1)\in 2^{j+1}O\qquad(j\ge0).
```

The product is nonzero. Its absolute norm is at least $2^{(j+1)d}$ and at most $2^{kd}M(P)^{2^jD}$, by the archimedean bound on each factor. Taking $j=k$ gives (1).

## Excluding all coefficient patterns on a set of primes of density one

Let $a(n)\ge0$ and $b(n)\ge0$ tend to zero. Outside a set of primes of relative density zero, **simultaneously** every mark of order $q\ge n^{1-a(n)}$ has no marked cyclotomic factor of degree at most $n^{1+b(n)}$. The polynomial containing the factor can have arbitrary coefficients and degree. In particular this excludes every such factor of a signed relation of span $O(n)$ at all the orders in the finite cyclic formulation of Lehmer's problem.

On the dyad $X<p\le2X$ take $N=\lceil\log_2 X\rceil$. A qualifying factor has degree below $p-1$ for large $X$, hence its conductor equals $q$. From $\varphi(q)\gg q/\ln\ln(3q)$ we deduce $q\le N^{1+o(1)}$ uniformly. For example, the elementary bound $\varphi(q)\ge\sqrt{q/2}$ first gives $q\le N^{2+o(1)}$. Thus every exceptional $p$ has a divisor of $p-1$ in an interval $(y,z]$ with $y=N^{1-o(1)}$ and $z=N^{1+o(1)}$. Enlarge the interval by fixed endpoint factors so $2y\le z$. Ford's Theorems 1(v) and 6 give an exceptional proportion

```math
 \ll \frac{v^{\nu}}{\ln^{3/2}(2/v)}=o(1),\qquad
 v=\frac{\ln(z/y)}{\ln y},\qquad \nu=1-\frac{1+\ln\ln2}{\ln2}>0 .
```

Indeed $y\le\sqrt{2X}$, $2y\le z\le y^2$ and $v\to0$. This estimate counts primes having even one offending divisor. It requires no enumeration of signed relations. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

At higher orders there is a separate, faster bound. Fix $C>0$ and let $f=f(X)\to\infty$. Among dyadic primes admitting a mark of order $q\ge Nf$ with a marked cyclotomic factor of degree at most $CN$, the exceptional proportion is

```math
            \ll_{C,\epsilon}
              \exp\!\left(-\exp\big((e^{-\gamma}-\epsilon)f/C\big)\right)
              \qquad(0<\epsilon\lt e^{-\gamma}),                         \tag{2}
```

where $\gamma$ is Euler's constant. There are no eligible orders once $Nf$ exceeds the largest $q$ with $\varphi(q)\le CN$.

To see this, consider $Q\le q<2Q$ starting at $Q=Nf$. Write $A(q)=q/\varphi(q)$ and $R=Q/(CN)$. A contributing order has $A(q)\ge R$ and $q\ll_C N\ln\ln(3N)$. Brun–Titchmarsh bounds its prime count by $O(X/(\varphi(q)\ln X))$. For each positive integer $h$, expansion as a nonnegative divisor sum gives

```math
 \sum_{q\le2Q}A(q)^h\le 2Q\prod_\ell
       \left(1+\frac{(1-1/\ell)^{-h}-1}{\ell}\right) .
```

The product to the power $1/h$ is at most $(e^\gamma+o(1))\ln h$ as $h\to\infty$. For $\ell\le h$, bound each factor by $(1-1/\ell)^{-h}$ and use Mertens' product theorem. For $\ell>h$ the logarithms sum to $O(\sum_{\ell>h}h/\ell^2)=O(1)$. Thus the sum of $1/\varphi(q)$ over eligible orders in the interval is at most $2R[((e^\gamma+o(1))\ln h)/R]^h$. Choose $h=\lfloor\exp((e^{-\gamma}-\epsilon/2)R)\rfloor$. The bracket is bounded strictly below one for large $R$. Summing over the doubling values of $Q$ and absorbing the constant in the exponential proves (2). The usual prime number theorem gives the denominator for the relative dyadic proportion.

## A sharp obstruction if only degree and measure are prescribed

Take $t$ to be the product of all primes up to $z$, put $m=\varphi(t)$, and consider the dyad $X=2^m$. Here $t\le(\ln X)^2$ for large $z$. The Siegel–Walfisz theorem gives $(1+o(1))X/(\varphi(t)\ln X)$ primes $X<p\le2X$ with $p\equiv1\pmod t$. At each there is a mark $x$ of order exactly $t$. The polynomial $\Phi_t$ has degree $m=n-1$ and Mahler measure one. Mertens' product theorem and $\ln t\sim z$ give

```math
              q=t=(e^\gamma+o(1))n\ln\ln n .
```

This exceeds the finite cyclic order threshold $(\log_2p)(\log_2\log_2\log_2 p)=(1/\ln2+o(1))n\ln\ln n$. It shows explicitly that the every-prime exclusion can fail at that threshold for marked unit polynomials of degree below $n$ and measure one. The construction does not prescribe the coefficients of $\Phi_t$. [Siegel–Walfisz theorem](https://openmaths.org/courses/NT-DIRL/NT-DIRL-11.html) · [Finite cyclic order threshold, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

It also shows why $e^{-\gamma}$ occurs in (2). Set $C=1$, $N=m$ and $f=t/m$. The actual relative exceptional proportion along these dyads is at least $(1+o(1))/m$. Replacing $e^{-\gamma}-\epsilon$ by a fixed number larger than $e^{-\gamma}$ in (2) would bound it by $\exp(-(\ln m)^{1+\delta})$ for some $\delta>0$, a contradiction.

The remaining possibility at a mark where the cyclotomic factors have been excluded is a nontorsion factor of small positive Mahler measure. The parity bound restricts its degree relative to the span for the stated masks. A uniform gap for the remaining factors would require a further argument.
