# First signed relations and ranks at a small square deficit

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let the order of $x$ modulo $p$ be at least $n$. Write
~~~math
   S_w(y)=\left\{\sum_{i=0}^{w-1} b_i y^i\bmod p:
                       b_i\in\{0,1\}\right\},\qquad
   S=\ln|S_n(x)|,\quad a=S/n,\quad R=2S-\ln|S_n(x^2)|.
~~~
Thus $R$ is the logarithmic saving at the square, in nats. Let $t(y)$ be the largest width $w$ for which $|S_w(y)|=2^w$. It equals the least degree of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ vanishing at $y$ modulo $p$. Write $r_w(y)$ for the codimension in $\mathbb Q^w$ of the span of all those signed relations of degree below $w$.

## What a violation at the square would require

Assume $a$ is sufficiently small and $R\le S/4$. Set $L=\ln(1/a)$. With absolute positive constants there is a nontorsion unit $\alpha$ with a reduction to $x$, of degree $d$, for which
~~~math
  H=\ln M(\alpha)\ll a,\qquad
  \exp(ca^{-1/3}L)\le \deg(\alpha^s)\le d
                 \ll \frac{Ra^{1/3}}L\qquad(s\ge1).                   \tag{1}
~~~
The lower bound is simultaneous for **every power**. At sufficiently short widths it gives an injectivity test even for large digits. For any integer $s\ge1$, integer $w\ge1$ and integer $B\ge1$ with
~~~math
             sw\le c_0 n/a,\qquad \ln(wB)\le c_0 n/d,                 \tag{2}
~~~
the digit words with coefficients in $`\{0,\ldots,B\}`$ at $x^s$ have exactly the same partition into equal sums as at $\alpha^s$. In particular they are all distinct when $w\le\deg(\alpha^s)$. For all the widths in (2),
~~~math
                    r_w(x^s)\ge\min(w,\deg(\alpha^s)).                \tag{3}
~~~
There is also a bound on how far the rank has to drop. For $as$ sufficiently small put $m_s=\lceil R/(as)\rceil$. Then
~~~math
      t(x^s)\ll R,\qquad
      r_w(x^s)\ll\frac R{\ln(1/(as))}\qquad (w\ge m_s).              \tag{4}
~~~
This upper bound concerns the actual signed differences of binary words. Their rational span can be larger than the span of a lattice minimizing a covolume objective.

For instance a violation of the [integer square test (5a)](one-abel-value-at-a-prescribed-ordinary-binary-growth-rate.md#just-the-original-multiplier-and-its-square) at sufficiently large $K$ has
~~~math
      \frac{\ln 2}{2K}\le a\le\frac{\ln2}K,\qquad R<4^{-K}S .
~~~
Hence, with absolute positive constants,
~~~math
  n\gg 4^K K^{4/3}(\ln K)\exp(c K^{1/3}\ln K).                        \tag{5}
~~~
More precisely for
~~~math
    W=\lfloor\exp(c_1 K^{1/3}\ln K)\rfloor,\qquad
    B=\lfloor\exp(c_1 4^K K^{4/3}\ln K)\rfloor,
~~~
all $(B+1)^W$ words of width $W$ are distinct at **each** $x^s$ with $1\le s\le 4^K$, for $c_1$ sufficiently small. Indeed $n/d\gg4^K K^{4/3}\ln K$ by (1), and (5) ensures $4^K W\le c_0 n/a$. This gives a lower bound on the first signed relation length, in addition to the upper bound from the short prefixes. The estimates allow larger bit lengths and leave a uniform proportional saving at the square open.

## A single factor from a short interval

By the [two-block inequality (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two),
~~~math
                   \ln|S_j(x)|\le aj+5R\qquad(0\le j\le n).             \tag{6}
~~~
At $j=1$ this gives $5R\ge\ln2-a$. Set $m=\lceil R/a\rceil$. Then $m\le n$ and $\ln|S_m(x)|\ll R$. For $u=\ln\sqrt2$ minimize
~~~math
           B(j)=\min_M\big((j-\mathrm{rank}\,M)u+\ln\det M\big)
~~~
over integer sublattices of the relation kernel at $x$ of width $j$, using Euclidean covolume and $\det0=1$. The [general binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $B(j)\le48\ln|S_m(x)|\ll R$ through width $m$.

At widths from $\lceil m/2\rceil$ through $m$ the greatest-rank minimizers are nonzero, with codimensions $O(R)=o(m)$ as $a\to0$. Their costs are below $\ln p$ since $R\le na/4$. As in the [consecutive-width argument](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field), they are therefore saturated in the ambient integer lattice. The two zero paddings lie in the next minimizer and increase rank by at least one. Thus two consecutive codimensions agree somewhere in this range. At the smaller width $j$ the minimizing lattice has as basis all the shifts that fit of a primitive integer polynomial $G$ of degree its codimension $k$, with $G(0)\ne0$ and $G(x)=0\bmod p$.

Jensen and Parseval on the orthogonalized shifts give $(j-k)\ln M(G)\le B(j)$, so $\ln M(G)\ll a$. Hence both extreme coefficients have magnitude one. Choose an irreducible monic factor vanishing at $x$ and a complex root $\alpha$. It cannot be torsion since its order would be at least $n$ by reduction. Then the shifts of $G$ would be relations among distinct roots of unity, costing more than $(\ln2)/3$ per rank by the [cycle bound (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), a contradiction.

These same shifts are relations at $\alpha$. Applying the binary comparison in that direction gives
$\ln |S_j(\alpha)|\le 2B(j)\ll R$, now evaluating in the number field. Thus the [fourth-root degree estimate (11)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) gives
~~~math
                 d\ll j a^{4/3}/L\ll Ra^{1/3}/L.
~~~
To see the lower bound in (1), group the conjugates by torsion quotients and take the product in each class. By [the power-stable reduction](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) these products form the conjugates of one nontorsion unit of log measure $H$ and degree $d_0$ equal to the number of classes. Distinct classes cannot merge under any power, so $\deg(\alpha^s)\ge d_0$. The [degree bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $H\gg(\ln\ln d_0/\ln d_0)^3$ for large $d_0$. Here $d_0$ tends to infinity as $a\to0$ by bounded-degree finiteness. First this implies $\ln d_0\gg a^{-1/3}$ and then $\ln\ln d_0\gg L$. Substitution proves (1).

For a digit difference $Z$ at width $w$, the log absolute norm of a nonzero value $Z(\alpha^s)$ in $\mathbb Q(\alpha)$ is at most $swH+d\ln(wB)$. By (2) this is less than $\ln p$ for sufficiently small absolute $c_0$, so a modular zero forces a native zero. The converse follows from reduction. This gives (2) and (3). Combining the two degree bounds in (1) with $R<4^{-K}na$ gives (5).

## The rational span of the signed differences

Take $as$ sufficiently small. The lower bound on $R$ after (6) gives $sm_s\le R/a+s\le n$ and $m_s\asymp R/(as)$. Thus
~~~math
            \ln|S_{m_s}(x^s)|\le\ln|S_{sm_s}(x)|\ll R .                \tag{7}
~~~
The interval $[\lceil m_s/2\rceil,m_s]$ therefore starts after the first signed relation, and $t(x^s)\ll R$.

Let $U_j$ be the rational span of signed differences at $x^s$ through width $j$. Projection of the binary words to $\mathbb Q^j/U_j$ has at most $|S_j(x^s)|$ distinct values because equality modulo $p$ implies equality in that quotient. By selecting independent coordinate images it has at least $2^{r_j(x^s)}$ values. Consequently $r_j(x^s)\ll R$ through width $m_s$. Each nonzero $U_j$ uses both end coordinates by shifting a signed relation to either end. Both its paddings lie in $U_{j+1}$ and their joint span grows by at least one dimension. Hence the codimensions are nonincreasing from the first nonzero span onward.

At some consecutive widths in the interval the codimensions agree since $R=o(m_s)$ as $as\to0$. Let $j$ be the smaller width and $r=r_j(x^s)$. If $r=0$ we are done. Otherwise the [consecutive-shift lemma](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) shows that $U_j$ consists of all multiples over $\mathbb Q$ fitting in width $j$ of a polynomial of degree $r$ with nonzero constant term. Thus every consecutive block of $r$ coordinate images in the quotient is a basis, by invertibility of the shift modulo that polynomial.

There are $b=\lfloor j/r\rfloor$ disjoint such bases. The projected binary support has at least $b^r$ points. Start with the empty set. After selecting $i<r$ independent vectors, each of the $b$ bases offers at least $r-i$ choices outside their span. Thus there are at least $b^r r!$ ordered independent selections, giving $b^r$ independent sublists. The number of subset sums dominates the number of independent sublists by the [projection induction preceding (5)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-for-every-partition).

Now $r\ll R$ and $j\gg R/(as)$ give $\ln b\gg\ln(1/(as))$. Using (7) yields $r\ln b\ll R$, which proves (4) by monotonicity of the codimension after the first signed relation.
