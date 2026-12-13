# Which short relations and arithmetic progressions a large phase ball forces

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and $n\ge2$. Write $`\|z\|`$ for distance to the nearest integer and put

```math
B=\left\{h\in\mathbb F_p:\sum_{i=0}^{n-1}\|hx^i/p\|^2\le1\right\},
\qquad \Delta=\log(p/|B|).
```

At every prime, if $1\le w<m\le n$, $m-1\ge4\pi^2w$, and $\binom mw>4e^\Delta$, there is a nonzero polynomial $F$ of degree less than $m$ with $F(x)=0\pmod p$. Its coefficients are $0,1,-1$, and the numbers of positive and negative coefficients are equal and at most $w$. The shifts of this **one** polynomial give at least $n-m+1$ independent real vectors of modular relations in the original word.

In particular, if $n\to\infty$ and $\Delta=o(n)$, fix any $\epsilon>0$ and take

```math
w=\max\left(1,\left\lceil\frac{(1+\epsilon)\Delta}
                 {\log(n/(1+\Delta))}\right\rceil\right).
```

Then $m=o(n)$ suffices. Thus $n-o(n)$ independent relations each use at most $2w$ sites. The bound allows $w$ to grow. In the other direction, even at a fixed positive exponent for $|B|$, the largest proper progression of a prescribed rank inside $B$ can have an arbitrarily small exponent relative to $|B|$.

## A collision on one layer of the binary words

Take any $m$ positions and let $J$ be a uniform set of $w$ of them. For $h\in B$ let $\theta_i$ be centered real representatives of the selected phases. The variance of $Y=\sum_{i\in J}\theta_i$ is

```math
\frac{w(m-w)}{m(m-1)}\sum_i(\theta_i-\bar\theta)^2\le \frac{w}{m-1}.
```

The real part of $\mathbb E e^{2\pi i(Y-\mathbb EY)}$ is at least $1-2\pi^2 w/(m-1)$ by the quadratic bound on cosine. If all $w$-subset endpoints were distinct, the sum over all $p$ frequencies of the squared modulus of this characteristic function would be $p/\binom mw$ by Parseval. The frequencies in $B$ alone contribute at least $|B|/4$. This proves the collision under the displayed hypotheses. Taking the first $m$ positions and cancelling common sites gives $F$. Its first $n-m+1$ shifts have distinct degrees and fit in the word.

For the asymptotic assertion, choose $m=\lceil 100w\exp((\Delta+\log 4)/w)\rceil+1$. Then $\binom mw\ge(m/w)^w>4e^\Delta$. Write $R=n/(1+\Delta)\to\infty$. We have $w\le 1+(1+\epsilon)\Delta/\log R$ and $e^{\Delta/w}\le R^{1/(1+\epsilon)}$. These bounds give $m/n\to0$. The same layer estimate works in any window or any specified collection of $m$ sites, and requires no multiplicative order assumption. The constant-weight collision adds a sparsity estimate to the earlier comparison using the span of all bounded-cost relations. [Support bounds from the codimension of bounded-cost relations](../../solved-conjectures/research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#a-linear-support-bound-from-short-integer-relations-at-the-same-prime)

## A long progression forces a small step on the entire original word

Suppose $h_0+kg\in B$ for $0\le k<L$ with $g\ne0$ and $L\ge2$. There is an absolute $C$ such that

```math
\sum_{i\lt n}\min\{1,L^2\|gx^i/p\|^2\}\le C.                         \tag{1}
```

For real $a,t$, the average of $`\|a+kt\|^2`$ dominates a fixed multiple of $1-|D_L(t)|$, where $D_L=L^{-1}\sum_{k<L}e^{2\pi ikt}$. If $`\|t\|\ge1/L`$, the geometric sum gives $|D_L|\le1/2$. For $`\|t\|\le1/L`$, expand $1-|D_L|^2$ into terms $1-\cos(2\pi(j-k)t)$ and keep differences between $L/4$ and $L/2$. This gives $`1-|D_L|\gg L^2\|t\|^2`$, with the finitely many small $L$ covered directly. Sum in $i$ and use the definition of $B$ to obtain (1).

Now fix a monic irreducible unit polynomial $P$ of degree $d$ and a reduction $P(x)=0\pmod p$. For all sufficiently large $n$, (1) gives the stronger estimate

```math
\sum_{i\lt n}\|gx^i/p\|^2\ll_P L^{-2}.                                \tag{2}
```

Indeed all but at most $C$ sites are good, meaning $`\|gx^i/p\|<1/L`$, and the sum of squares at the good sites is at most $C/L^2$. Long good runs have length at least $d$. The complement of their union has total length at most $C+(C+1)(d-1)$, so every remaining site is within a bounded distance of one such run. Propagate the centered phases from $d$ consecutive good sites at the adjacent end of that run. The recurrence holds modulo one, and its end coefficients are units, so in either direction the distance to zero after this bounded number of steps is $O_P(1/L)$. There are only $O_P(1)$ sites to fill, proving (2).

## The rank of the progressions inside the ball

Take $n=\lfloor\log_2p\rfloor$ and fix a unit $\alpha$ of minimal polynomial $P$ with $1<M=M(P)<2$. Write $d_0$ for the number of its conjugates on the unit circle, with complex conjugates counted separately, and put

```math
 W=p M^{-n}n^{-d_0/2}.
```

At every sufficiently large prime admitting a reduction $\alpha\mapsto x$, the longest nonconstant arithmetic progression inside $B$ has length $\asymp_P W^{1/d}$. More generally, for $1\le r\le d$ the largest cardinality of a proper generalized arithmetic progression of rank at most $r$ inside $B$ is

```math
                            \asymp_P W^{r/d}.                            \tag{3}
```

Here a proper progression is a translate of $\sum_{i=1}^r[0,L_i)g_i$ with integer parameters giving distinct residues. The whole ball has $\log |B|=\log W+O_P(\log(2n))$.

For the lattice facts, let $O=\mathbb Z[\alpha]$, let $I$ be the kernel of reduction, and let $\Lambda=I^\vee$ and $\Gamma=O^\vee$ be the trace-dual lattices. Their quotient represents the $p$ frequencies. Give the real Minkowski space the norm

```math
 q_n(c)^{1/2}=\left(\sum_{i\lt n}\mathop{\mathrm{Tr}}(c\alpha^i)^2\right)^{1/2}.
```

In this norm the covolume of $\Lambda$ is $\asymp_P 1/W$, and every nonzero lattice point has length $\gg_P W^{-1/d}$. In detail, $q_n$ is comparable to the embedding norm with squared weights $\sum_{i<n}|\sigma\alpha|^{2i}$. One direction is Cauchy–Schwarz and the other follows by inverting the fixed Vandermonde matrix in every consecutive window of length $d$ and summing. For $`c\in\Lambda\setminus\{0\}`$, the inclusion $cI\subseteq\Gamma$ gives $|N(c)|\gg_P 1/p$ by covolumes. Multiplying the embedding estimates proves the length bound. Minkowski's second theorem now gives $d$ linearly independent lattice vectors of length $O_P(W^{-1/d})$. These estimates apply in the order $O$ at every degree-one reduction. [Trace-dual packing and the Gram norm](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

For the upper bound on a progression side, (2) makes every centered phase of its step $O_P(1/L)$. Once $L$ is sufficiently large in terms of $P$, each integer given by applying the recurrence to these phases has absolute value less than one. The phases therefore obey the real recurrence exactly and have the form $`\mathop{\mathrm{Tr}}(c\alpha^i)`$ with $`c\in\Lambda\setminus\{0\}`$. Indeed the first $d$ phases specify a rational functional on $O$ whose values modulo one agree with the character of $g$, so it takes integer values on $I$. Now $W^{-1/d}\ll_P q_n(c)^{1/2}\ll_P1/L$. Applying this to every nontrivial side gives the upper bound in (3).

For the lower bound take $r$ independent short lattice vectors and allow each coefficient to range from $0$ to $\lfloor c_P W^{1/d}\rfloor$. Choose $c_P>0$ small enough that every resulting point has Gram norm below $1/3$. Each represents an element of $B$, and the reduction is injective on the box. Indeed a difference in $\Gamma$ would give integer initial traces of absolute value below $2/3$, so all of its first $d$ traces would vanish.

In particular $|B|\gg_P W$. For the upper bound, applying $P$ to the centered phases of any element in $B$ gives an integer carry sequence with bounded squared norm, by the triangle inequality for the shifted phase vectors. It has $n^{O_P(1)}$ possible values. Within each class, differences satisfy the real recurrence with Gram norm at most two and belong to $\Lambda$. Separation by $\gg_P W^{-1/d}$ permits $O_P(W)$ points. This proves the logarithmic ball count. An earlier fixed-unit estimate gives the growth of sumsets of an energy annulus, and a separate rank bound concerns progressions containing powers. Formula (3) controls progressions contained in the frequency set. [Sumsets of an energy annulus](when-two-dilates-of-a-low-energy-annulus-add-to-every-residue.md) · [Progressions containing the powers](the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md)

A progression **containing** $B$ also pays for the lost dimensions. In the Gram norm, the covering radius of $\Lambda$ is $O_P(W^{-1/d})$, by its independent short vectors. The same norm and determinant argument for $\Gamma$ gives covering radius $O_P((p/W)^{1/d})$, since $[\Lambda:\Gamma]=p$ and nonzero elements of $\Gamma$ have norm bounded away from zero in the field-norm inequality. Represent any residue by a vector $v\in\Lambda$ of Gram length $O_P((p/W)^{1/d})$ by subtracting an element of $\Gamma$. Take $k=\lceil C_P(p/W)^{1/d}\rceil$ and approximate the intermediate points $jv/k$ by lattice points of $\Lambda$, retaining the exact endpoints. Each successive difference then has Gram norm below one and represents a point of $B$. Thus $kB=\mathbb F_p$. If a translated rank-$`r`$ progression of presentation volume $V$ contains $B$, its $k$-fold sum has at most $k^r V$ distinct residues, giving

```math
                                 V\gg_P p^{1-r/d}W^{r/d}.                \tag{4}
```

Properness of the containing progression is optional here.

## A family of unbounded degree at the same density exponent

Let $\theta>1$ be the plastic number, the root of $X^3-X-1$. Its remaining two conjugates have modulus $\theta^{-1/2}$, so its Mahler measure is $\theta$. For every sufficiently large prime $q$, $\alpha=\theta^{1/q}$ has degree $3q$ and measure $\theta$. Indeed, if $k=[\mathbb Q(\alpha):\mathbb Q(\theta)]<q$, taking norms of $\alpha^q=\theta$ would make $\theta^k$ a $`q`$th power in $\mathbb Q(\theta)$. Since $\gcd(k,q)=1$, $\theta$ itself would be such a power. Its putative roots would be algebraic integers in the same fixed field, bounded at all embeddings. There are finitely many, and each can serve for at most one $q$ since $\theta$ is nontorsion. Thus the minimal polynomial is $X^{3q}-X^q-1$ and its measure is $\theta$.

For each fixed $q$, completely split reducing primes have positive density. Removing primes with a reduction of order $\le p^{1/3}$ keeps that density, by taking norms of $\alpha^j-1$ up to $(2X)^{1/3}$ on a dyad. The ball has size $p^{1-\log_2\theta+o(1)}$, while (3) gives at most $p^{(r/(3q))(1-\log_2\theta)+o(1)}$ for a proper progression of fixed rank $r$. The prime limit is taken after fixing $q$. The same radical construction applies to any fixed nontorsion unit of measure below two. If Lehmer's conjecture fails, the exponent of $|B|$ can consequently be arbitrarily close to one while the exponent available at bounded rank is arbitrarily close to zero. The balanced-relation theorem still holds in this regime. A degree-independent Mahler gap does not follow just from the growing number of sites allowed in each relation. [High-order reductions of a fixed unit](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks)
