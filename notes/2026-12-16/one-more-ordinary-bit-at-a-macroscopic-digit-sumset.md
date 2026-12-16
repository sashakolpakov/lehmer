# The entropy of one more digit at a macroscopic subset sumset

For an odd prime $p$, put $n=\lceil\log_2p\rceil$ and $B=\lceil\exp(n^{3/4})\rceil$. For $a=1,B$ and $x\in\mathbb F_p^\times$, let $E_j^{(a)}(x)$ be the Shannon entropy in nats of $\sum_{i=0}^{j-1}U_i x^i$, where the digits are independent and uniform on $\{0,\ldots,a\}$. Write $V_j^{(a)}(x)$ for its support and $e_j^{(a)}=E_{j+1}^{(a)}-E_j^{(a)}$. The set $V_j^{(B)}$ is exactly the $B$-fold sumset of the original binary endpoints. Use the fixed window

```math
        \operatorname{ord}_p(x)\ge n,\qquad
        p^{1/4}\le |V_n^{(B)}(x)|\le p^{1/3}.                         \tag{1}
```

For a nontorsion algebraic unit $u$, write $H(u)=\ln M(u)$ and $s(u)=\lim_{j\to\infty} E_j^{(1)}(u)/j$, using the same native sums in characteristic zero. Define $H_*=\inf_u H(u)$ and $s_*=\inf_u s(u)$. The minima below range over pairs $(p,x)$ in (1) with $2^{n-1}<p<2^n$. Then

```math
       \lim_{n\to\infty}\min_{p,x}e_n^{(B)}(x)=H_*,\qquad
       \lim_{n\to\infty}\min_{p,x}e_n^{(1)}(x)=s_* .                 \tag{2}
```

In each sufficiently large dyad a positive proportion of primes attains either upper bound within any prescribed fixed error, separately for the two bounds. At every sufficiently large prime, for every $x$ satisfying (1), the unconditional bound for the gain of the next original bit is

```math
          e_n^{(1)}(x)\ge (144-o(1))
                    \left(\frac{\ln\ln n}{\ln n}\right)^3 .           \tag{3}
```

Fix any function $\eta(p)\ge0$ tending to zero. Both limits and the positive-proportion assertion hold after restricting (1) to

```math
                p^{1/2+\eta(p)}<\operatorname{ord}_p(x)\le(p-1)/2 .       \tag{7}
```

A positive absolute lower bound for either digit gain in (1) on a density-one set of primes is equivalent to a positive uniform Mahler gap. Its existence remains open. Only the upper size constraint in (1) is needed for the all-prime estimates. The lower constraint ensures the positive-density realizations in (2) occur at genuinely macroscopic sets. An earlier criterion uses the change in cardinality over a second block of half-logarithmic length. [Two-block cardinality criterion](../2026-12-12/a-fixed-power-expansion-test-on-macroscopic-subset-sums.md)

## A source at every selected prime

Put $Q=\ln p$. Apply the growing-alphabet prefix estimate with alphabet cap $B$, width parameter $D=1/\ln2$, and Gaussian precision $T=\ln n$. In its full-rank case $\ln |V_n^{(B)}|\ge Q-8$, contradicting (1) for large $p$. Its other case constructs a primitive irreducible polynomial $P$ vanishing at $x$, with degree $d$ and log measure $H$ satisfying

```math
  d\le Q/(\ln B-O(\ln\ln n))=O(n^{1/4}),\qquad H<Q/n<\ln 2,
  \qquad nH+d\ln B\le Q/3+O(d\ln\ln n+1).                            \tag{4}
```

The order condition in the cited proof serves to exclude a cyclotomic factor after the degree bound has been established. If $P=\Phi_m$, then $r=\operatorname{ord}_p(x)$ divides $m$ and $d=\varphi(m)\ge\varphi(r)\ge\sqrt{r/2}\ge\sqrt{n/2}$, impossible here. For the elementary totient inequality, each prime-power factor of $\varphi(r)^2/r$ is at least one except the factor from $2^1$, which is $1/2$. Since $x\ne0$, the constant coefficient is nonzero. The leading and constant coefficients have modulus at most $M(P)<2$, so a root $u$ is a nontorsion algebraic unit. [Growing-alphabet prefix estimate, (3)–(4)](../../research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

For $j\le 2n$, a difference of two words with digits bounded by $B$ that is nonzero at $u$ has nonzero integral norm of modulus at most $(Bj)^d e^{(j-1)H}$. Its logarithm is at most $2nH+d\ln B+O(d\ln n)\le 2Q/3+o(Q)<Q$. Therefore reduction at $x$ preserves the complete partition of words into equal endpoints at all those widths. This also holds for binary words. Each corresponding entropy is identical in the two settings.

## Uniform entropy of a wide integer digit

More generally, suppose $u$ has monic unit polynomial $P$, $d=O(n^{1/4})$, $H=O(1)$, and $nH+d\ln B=O(n)$. Uniformly for $n/2\le j\le 2n$,

```math
      E_j^{(B)}(u)=jH+d\ln B+O(d\ln n+1),\qquad
      \ln |V_j^{(B)}(u)|=jH+d\ln B+O(d\ln n+1).                     \tag{5}
```

For the common upper bound, embed $\mathbb Z[u]$ into real coordinates, separating real and imaginary parts at complex places. A cell of side $1/2$ contains at most one point by the integral norm of the difference. At the embedding taking $u$ to $v$, the coordinate radii are at most $Bj\max(1,|v|)^j$. The cell count gives $jH+d\ln(6Bj)$ as an upper bound on log support. At cap one the same argument gives $jH+d\ln(6j)$.

For the entropy lower bound, let $C$ be the integral kernel of word evaluation. Its basis is given by the consecutive coefficient shifts $P,TP,\ldots,T^{r-1}P$, where $r=j-d$, by monic division. Each Gram–Schmidt length is at least $e^H$. In fact it is the minimum coefficient $\ell^2$ norm of $P$ times a real monic cofactor of prescribed degree. Parseval and Jensen bound this norm below by the product of their Mahler measures, at least $e^H$. [Gram–Schmidt and Gaussian comparison for the coefficient shifts](a-two-sided-theta-bound-for-the-mahler-measure-of-one-polynomial.md#the-two-gaussian-comparisons)

Take independent discrete Gaussian digits of mass proportional to $e^{-\pi t^2/g^2}$ on $\mathbb Z$, with $g=B/n^6$. Each fiber of their evaluation is a translate of $C$. Orthogonal projection to its span and Poisson summation bound its Gaussian weight by the weight of $C$ itself. Write $\rho_g(C)$ for that weight. Sum over the shift coefficients in increasing order. At each step the translated one-dimensional Gaussian sum is largest at zero, and its Gram–Schmidt length is at least $e^H$. Write $\vartheta(t)=\sum_{z\in\mathbb Z}e^{-\pi t z^2}$. Jacobi's modular inversion gives

```math
  \rho_g(C)\le\vartheta(e^{2H}/g^2)^r
       =g^r e^{-rH}\vartheta(g^2e^{-2H})^r
       =(1+o(1))g^r e^{-rH}.
```

The last estimate follows from $r\le2n$, $H=O(1)$ and $\ln g=n^{3/4}-O(\ln n)$. In particular the transformed theta-series tail is bounded independently of the coefficients of $P$. [Jacobi inversion](https://dlmf.nist.gov/20.7.E32)

Since $\rho_g(\mathbb Z)\ge g$, the largest endpoint mass is at most $(1+o(1))g^{-d}e^{-rH}$. Truncate each digit to $[-R,R]$ with $R=\lfloor B/n^4\rfloor$. This conditions the entire word on an event of probability $1-O(j e^{-c n^4})$, so the same peak bound holds. Denote a truncated digit by $G$.

Let $U'$ be independent and uniform on $\{R,\ldots,B-R\}$. The law of $W=U'+G$ is supported on $\{0,\ldots,B\}$ and has atom masses at most $1/(B-2R+1)$. A uniform digit of cap $B$ is therefore a mixture containing this law with weight $b=(B-2R+1)/(B+1)$. With probability $b^j=1-O(n^{-3})$ all digits are taken from that component. By concavity of Shannon entropy the full entropy is at least $b^j$ times the word entropy for $W$, itself at least that for $G$ by independence of $U'$. The negative logarithm of the peak for $G$ gives $d\ln g+(j-d)H-o(1)$. This quantity is $O(n)$, so multiplying by $b^j$ costs $o(1)$. Replacing $g$ by its value proves (5).

## Passing from blocks to one digit

At either $x$ or $u$, and for any fixed digit law, the increment $E_{j+1}-E_j$ equals $I(U_0;\sum_{i=0}^j U_i x^i)$, with $u$ substituted in the native law. This follows by conditioning on $U_0$ and using injectivity of multiplication. Adding a further independent last summand is a stochastic channel, so data processing makes the increments nonincreasing and nonnegative. They converge to the entropy rate by Cesàro averaging. Applying the secant slopes of (5) over $[\lceil n/2\rceil,n]$ and $[n,2n]$ cancels $d\ln B$ and gives, in view of the preserved partitions,

```math
       e_n^{(B)}(x)=H+O(n^{-3/4}\ln n),\qquad
       s(u)\le e_n^{(1)}(x)\le H+O(n^{-3/4}\ln n).                   \tag{6}
```

For the binary upper bound use $e_n^{(1)}(u)\le E_n^{(1)}(u)/n$. The native largest-atom estimate gives $s(u)\ge J(H)=(1-e^{-2H})/2$. Indeed, its exponent is $v\operatorname{arctanh}v+\frac12\ln(1-v^2)$ with $v=\sqrt{1-e^{-2H}}$, whose derivative with respect to $v$ is $\operatorname{arctanh}v\ge v$. Thus $s_*>0$ exactly when $H_*>0$. Louboutin's degree bound, $d=O(n^{1/4})$, and $J(H)\sim H$ as $H\to0$ give (3), since $(9/4)4^3=144$. Bounded degrees have a positive gap by finiteness of bounded-degree, bounded-measure polynomials. [Native largest-atom exponent](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Louboutin's estimate, Smyth §4.2](https://arxiv.org/pdf/math/0701397#page=5)

## Sharpness on a positive proportion of primes

Put $\tau=(5/16)\ln2$, strictly between $\ln2/4$ and $\ln2/3$. Fix a nontorsion unit $u_0$ of degree $d_0$ with $H_0=H(u_0)<\tau$. In dyad $n$, choose a prime $k\sim(\tau-H_0)n/(d_0\ln B)$ as $n\to\infty$, using the prime number theorem. The polynomial $T^k-u_0$ is irreducible over $K=\mathbb Q(u_0)$ for all sufficiently large $k$. Otherwise a root of degree $t<k$ has norm $b$ to $K$ satisfying $b^k=u_0^t$. Bézout makes $u_0$ a $k$th power in $K$, and any such root in $K$ is a unit. Finite generation of the unit group excludes all sufficiently large prime $k$ since $u_0$ is nontorsion. Consequently a root $v$ of $T^k-u_0$ has minimal polynomial $P_0(T^k)$, degree $d=kd_0$, and $H(v)=H_0$.

To realize the order restriction (7), take $F$ to be the fixed normal closure of $K(\sqrt{u_0})$ over $\mathbb Q$. A positive proportion of primes in each large dyad split completely in $F$ by Chebotarev. At every such odd prime each reduction $z$ of $u_0$ is a nonzero square, hence $\operatorname{ord}_p(z)\mid(p-1)/2$. Also discard primes $p\equiv1\pmod k$. Their dyadic relative proportion is $O(1/k)$ by Brun–Titchmarsh, since $k=O(n^{1/4})$ and the dyad endpoints grow exponentially in $n$. The unique $k$th root $y$ of $z$ is obtained by an automorphism of $\mathbb F_p^\times$, so its order equals that of $z$. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf) · [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)

For the strict lower order bound, put $X=2^{n-1}$, $Y=\sqrt X/\ln X$ and $Z=(2X)^{1/2+\sup_{X<p<2X}\eta(p)}$. A prime with a reduction of $u_0$ of order at most $Y$ divides $\prod_{m\le Y}N_{K/\mathbb Q}(u_0^m-1)$. This product is nonzero with absolute logarithm $O_{u_0}(Y^2+Y)$, by the termwise bound $d_0\ln2+mH_0$ on the log absolute norm. At most $o(X/\ln X)$ primes in the dyad are removed. An order in $(Y,Z]$ is a divisor of $p-1$. Here $Y\le\sqrt{2X}$, $2Y\le Z\le Y^2$ eventually, and $w=\ln(Z/Y)/\ln Y\to0$. For shifted primes $p-1$, Ford's Theorems 6 and 1(v) bound their number over this interval by

```math
       O\!\left(\frac{X}{\ln X}\,
         \frac{w^{\delta}}{(\ln(2/w))^{3/2}}\right)=o(X/\ln X)
```

with an absolute $\delta>0$. This removes a vanishing fraction even after splitting in the fixed field $F$, and gives (7) for every remaining $y$. [Ford, Theorem 6](https://arxiv.org/pdf/math/0401223#page=12) · [Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5) · [Order exclusion in a shrinking divisor interval](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#excluding-the-orders-of-nontorsion-reductions)

At $v$ and $y$, partitions for digits capped by $B$ agree through $2n$ by the same norm inequality, as $2nH_0+d\ln B+O(d\ln n)=(\tau+H_0+o(1))n<Q$. From (5) we have $n^{-1}\ln |V_n^{(B)}(y)|\to\tau$, so (1) holds. The secant estimate gives $e_n^{(B)}(y)\to H_0$. For fair bits, collect powers according to their residues modulo $k$. The $k$ coordinates are independent over the underlying probability space and $1,v,\ldots,v^{k-1}$ are linearly independent over $K$. Adding position $n$ extends exactly one native $u_0$-word, of previous length $\lfloor n/k\rfloor$. Thus $e_n^{(1)}(y)=e_{\lfloor n/k\rfloor}^{(1)}(u_0)\to s(u_0)$.

Sources with $H_0<\tau$ suffice for both infima. The degree-ten Lehmer example has $H<0.163$, so $s_*\le H_*<0.163$. For the fair-bit infimum, $J(\tau)=(1-2^{-5/8})/2>0.17$, so every unit with $s(u)<0.17$ already has $H(u)<\tau$. Choosing a fixed source sufficiently close to the relevant infimum and combining these realizations with (6) proves (2).

## Varying the number of copies

The same limits (2) hold with any fixed sequence of integer digit caps $B=B_n$ such that $\ln n=o(\ln B)$ and $\ln B=o(n)$. Put $D_n=n/\ln B\to\infty$. In this case the error for the wide-digit gain in (6) is $O(\ln n/\ln B)$, and (3) reads

```math
            e_n^{(1)}(x)\ge(9/4-o(1))
              \left(\frac{\ln\ln D_n}{\ln D_n}\right)^3 .
```

Indeed (4) gives $d=O(D_n)=o(n/\ln n)$. To exclude a cyclotomic source at this degree, observe that $\varphi(r)/r\ge1/(1+\omega(r))\ge1/(1+\log_2 r)$ by bounding the $i$th distinct prime divisor below by $i+1$ and telescoping. Thus $\varphi(r)\gg n/\ln n$ for $r\ge n$. The transferred norm cost $d\ln n$ is $o(n)$, and the Jacobi error is still $o(1)$ because $g=B/n^6$ dominates every fixed power of $n$. In the upper realization choose $k\sim(\tau-H_0)D_n/d_0$, which tends to infinity and is $O(n)$, so the Brun–Titchmarsh exclusion is still $O(1/k)$ of the dyadic primes. This proves the extension with all other estimates unchanged. In particular the effective degree $D_n$ in the unconditional fair-bit bound may tend to infinity arbitrarily slowly by the prescribed choice of digit cap. The quantified marks still have a positive dyadic prime proportion for every fixed admissible source.

## A boundary test on the ordinary circle

For a pair satisfying (1), let $R(z)$ count the ordinary subsets of $x,x^2,\ldots,x^n$ summing to $z$, with positions distinguished. For each positive integer $j$ decompose $\{z:R(z)\ge j\}$ into its maximal intervals along addition by one in $\mathbb F_p$. Each level set is proper since its support has size at most $p^{1/3}$. Choose an interval from this list, counting intervals at different levels separately, with probability its length divided by $2^n$. This gives a probability measure because the sum of the lengths is $\sum_z R(z)=2^n$. Denote the selected length by $L$. Then
~~~math
 v:=\mathbb E(1/L)
   =\frac1{2^{n+1}}\sum_{z\in\mathbb F_p}|R(z)-R(z-1)|,\qquad
                 \tfrac12 v^2\le e_n^{(1)}(x)\le(\ln 2)v .            \tag{8}
~~~
Every proper interval has exactly one incoming boundary edge. Summing the two-sided boundary over levels counts twice the number of intervals and proves the identity, including levels crossing the residue zero. For the inequalities condition the width-$(n+1)$ word on its first bit. The two conditional laws are $P(z)=2^{-n}R(z)$ and $P(z-1)$. Under their equally weighted mixture let $V=|P(z)-P(z-1)|/(P(z)+P(z-1))$, ignoring sites of mass zero. Then $\mathbb E V=v$ and the mutual information is $\mathbb E f(V)$ with
~~~math
 f(w)=\tfrac12\big((1+w)\ln(1+w)+(1-w)\ln(1-w)\big).
~~~
On $[0,1]$ one has $w^2/2\le f(w)\le(\ln2)w$, by $f''(w)=1/(1-w^2)$ in the interior and by the endpoint chord. Jensen gives (8).

Consequently a positive gap is equivalent to the following statement involving intervals in a prime cycle alone. There are an integer $K\ge1$ and $\epsilon>0$ such that $\Pr(L\le K)\ge\epsilon$ for every pair satisfying (1) and (7) at all sufficiently large primes in a set of natural relative density one. Indeed
~~~math
 \frac{\Pr(L\le K)}K\le v\le \Pr(L\le K)+\frac1{K+1}.
~~~
Together with (8) these give both directions by the one-bit criterion. For instance a lower bound $e_n^{(1)}\ge c>0$ permits any $K$ with $1/(K+1)\le c/(2\ln2)$ and gives $\epsilon=c/(2\ln2)$. In the gapless case, for every fixed $K$ and $\epsilon$ a positive proportion of primes in each sufficiently large dyad admit a pair in both windows with $\Pr(L\le K)<\epsilon$: apply the positive-proportion upper realization for the bit gain and use $\Pr(L\le K)\le K\sqrt{2e_n^{(1)}}$. The all-prime bound (3) gives $v\ge(144/\ln2-o(1))(\ln\ln n/\ln n)^3$ at the original choice of $B$. Producing fixed $K,\epsilon$ is the remaining combinatorial estimate.
