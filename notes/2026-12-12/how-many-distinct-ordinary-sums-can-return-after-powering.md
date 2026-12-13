# How many distinct ordinary sums can return after powering

For a multiplier $x$ write $S_t(x)$ for the sums of subsets of $1,x,\ldots,x^{t-1}$. Count distinct inputs, once each, by

```math
 R_{t,k,N}(x)=\#\{z\in S_t(x):z^k\in S_N(x)\}.
```

For nontorsion algebraic units $\alpha$ of arbitrary degrees and signatures, let $H=\log M(\alpha)$. If $H\to0$, $t\to\infty$, $k/\log(2t)\to\infty$, and $1\le N\le A kt$ for fixed $A$, then

```math
                    \log(1+R_{t,k,N}(\alpha))=o(t).
```

Even an injective input cube of $2^t$ distinct sums can have only $\exp(o(t))$ inputs returning in this regime. The proof gives a quantitative bound with leading term $O_A(H\log(e/H))$ after the width and power losses decrease to zero. It applies to one observed power and permits a different output word for every successful input.

There is a consequence for arbitrary prime-field multipliers. Let $n=\lfloor\log_2p\rfloor$, $t=\lfloor n^{1/3}\rfloor$, $k=\lceil\log^2(2t)\rceil$, $N=kt$. For every $\epsilon,\eta>0$ there is a $c>0$ such that outside $O_{\epsilon,\eta}(X^\epsilon)$ primes in each large dyad $X<p\le2X$, simultaneously for every $x\in\mathbb F_p^\times$ of order greater than $2n^2$,

```math
        R_{t,k,N}(x)\ge e^{\eta t}
       \quad\Longrightarrow\quad |S_n(x)|\ge e^{c n}.
```

The conclusion also holds for the reciprocal of the collision probability of two independent fair width-$`n`$ words. The input statistic, output widths and order condition are all finite-field data. The unresolved step for Lehmer is to force exponential growth on the slowest multipliers, including those where few powers return.

## A common bound on the conjugates of the inputs

Put $d=[\mathbb Q(\alpha):\mathbb Q]$, $\omega=(\log N)/k$ and $B=(N-1)H/k$. At each of the $d$ embeddings put

```math
 T_\sigma=N^{1/k}\max(1,|\sigma\alpha|)^{(N-1)/k},\qquad
 L=d^{-1}\sum_\sigma\log T_\sigma=\omega+B/d .
```

For every accepted input $z$, the ordinary output gives $|\sigma z|\le T_\sigma$. The absolute logarithmic Weil height of $z$ is therefore at most $L$. The product of the bounds is $\exp(d\omega+B)$. Norms of nonzero differences in the order are nonzero integers. Thus boxes of radius $1/2$ about distinct order points have disjoint interiors, using intervals at real embeddings and disks at one embedding from each complex pair. They fit into the box of radii $T_\sigma+1/2$. Volume comparison gives

```math
             R_{t,k,N}(\alpha)\le 3^d \exp(d\omega+B).
```

This suffices if $d=o(t)$ in the qualitative assertion. In larger degree we use the fact that the inputs lie in the span of the first $t$ powers.

## A rank bound using the phases of the embeddings

For nonzero accepted $z$ form vectors in $\mathbb C^d$ with coordinates

```math
       a_z(\sigma)=\frac{\sigma z}{\sqrt d\,T_\sigma},\qquad
       v_z(\sigma)=\frac{\sigma z}{\sqrt d\,|\sigma z|}.
```

The $a_z$ belong to one complex subspace of dimension at most $r=\min(d,t)$. All $v_z$ have norm one. Since $|N_{\mathbb Q(\alpha)/\mathbb Q}z|\ge1$, the mean of $-\log(|\sigma z|/T_\sigma)$ is at most $L$. Using $(1-u)^2\le-\log u$ on $0<u\le1$ gives $`\|a_z-v_z\|\le\sqrt L`$ uniformly. For $L$ small, the normalized vectors $`a_z/\|a_z\|`$ are within $2\sqrt L$ of $v_z$.

The inner product of two phase vectors is the mean phase of the conjugates of $z/z'$, counting each conjugate equally. The ratio has absolute height at most $2L$. Consequently the vectors are close to orthogonal as $L\to0$ after discarding pairs whose ratios have bounded degree. Qualitatively this follows from Bilu's theorem for small points. The following elementary estimate supplies an explicit error. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf).

For a nonzero algebraic number $\gamma$ of degree $D\ge2$ and height $h$, let $z_i$ be its conjugates. Then

```math
 \left|\frac1D\sum_i\frac{z_i}{|z_i|}\right|
 \le 2h+
 \sqrt{\frac{2h+(1+\log D)/D}{1-1/D}} .
```

Here is a proof. Write $w_i=z_i/\max(1,|z_i|)^2$, so all $w_i$ lie in the closed disk. We have

```math
 |z_i-z_j|
 \le \max(1,|z_i|)\max(1,|z_j|)\,|1-w_i\overline{w_j}|.
```

For points on opposite sides of the circle this is equality. For points on the same side it follows from the disk inequality $|u-v|\le|1-u\bar v|$ after inversion if necessary. For $0<s<1$ and $|v|\le1$ we also have $|1-v|\le 2|1-sv|/(1+s)$ by the maximum modulus principle. The primitive minimal polynomial of $\gamma$, with positive leading coefficient $b$, has nonzero integer discriminant. Hence summing these bounds over ordered pairs gives

```math
 -\sum_{i\ne j}\log|1-s w_i\overline{w_j}|
 \le 2D(D-1)h+D(D-1)\log(2/(1+s)),
```

since $Dh=\log b+\sum_i\log^+|z_i|$. The diagonal terms cost at most $D\log(1/(1-s))$. The full left hand side is $\sum_{l\ge1}s^l|\sum_i w_i^l|^2/l$ by the absolutely convergent logarithm series. Keep the first term and put $s=1-1/D$, with $\log(2/(1+s))\le 1/D$. The mean error in replacing $w_i$ by the unit phase is at most $D^{-1}\sum_i|\log|z_i||\le 2h$, using the heights of both $\gamma$ and $\gamma^{-1}$. This proves the estimate.

For an integer $b_0\ge2$ there are at most $\exp(O(b_0^2))$ algebraic numbers of height at most one and degree at most $b_0$. Indeed their primitive polynomials have all coefficients bounded by $2^{b_0}e^{b_0}$. If $2L\le1$, greedily select the nonzero accepted inputs with no two distinct selected ones having a ratio in this list. The operation loses a factor of at most $\exp(O(b_0^2))$. The remaining normalized $a_z$ have pairwise inner products of absolute value at most $\delta$ with $\delta^2=O(L+\log(2b_0)/b_0)$, by the phase estimate and the vector approximation.

For $m$ unit vectors in complex dimension $r$ with such a bound, take their $`l`$th symmetric tensor powers. The Gram matrix has diagonal one, off-diagonal entries of modulus at most $\delta^l$, and rank at most $D_l=\binom{r+l-1}{l}$. Cauchy–Schwarz on its eigenvalues gives $m^2\le D_l(m+m^2\delta^{2l})$. For $\delta$ small, choose $l=\max(1,\lceil 16r\delta^2\rceil)$. The bound $D_l\le[e(r+l)/l]^l$ gives $D_l\delta^{2l}<1/2$. It follows that

```math
 \log m\ll\log(2r)+r\delta^2\log(e/\delta^2).
```

With $b_0=\max(2,\lceil t^{1/3}(\log(2t))^{2/3}\rceil)$, the cost of discarded ratios and the $\log(2b_0)/b_0$ error together contribute $O(t^{2/3}(\log(2t))^{4/3})$ to the log count. For small $L$ the remaining term is $O(rL\log(e/L))$. Write $V=\omega+B/t$. When $d\le t$ we have $L\ge V$ and $rL/t\le V$. When $d>t$ we have $L\le V$ and $r=t$. In both cases, for small $L,V$, this bounds the remaining term by $O(tV\log(e/V))$. If $V$ is small and $L$ exceeds the fixed small threshold needed for the code estimate, then $d/t=O(V)$ from $L=\omega+B/d$, and the elementary box count applies. Including zero gives the uniform quantitative statement

```math
 \frac{\log(1+R_{t,k,N}(\alpha))}{t}
 \ll V\log(e/V)+\frac{(\log(2t))^{4/3}}{t^{1/3}},
 \qquad V=\frac{\log N}{k}+\frac{(N-1)H}{kt},
```

for $V$ below an absolute constant, with the continuous value at zero. In particular a fixed positive log count per input position forces $H$ bounded below when $N\le Akt$ and $\omega\to0$. The proof uses neither a degree restriction nor a bound on the number of conjugates on the unit circle.

## Independent choices of different factors

The same bound controls a product built in $k$ stages, even when every stage has different choices. Take nonempty $`A_i\subset S_t(\alpha)\setminus\{0\}`$ for $1\le i\le k$. Suppose one nonzero scalar multiple of the entire product set $A_1\cdots A_k$ consists of ordinary sums of width $N$. Then, for $V$ and the width error above,

```math
 \frac{1}{kt}\sum_{i=1}^k\log|A_i|
 \ll V\log(e/V)+t^{-1/3}(\log(2t))^{4/3}.
```

This counts all independent choices before any collisions among their products. Signed output digits $0,1,-1$ obey the same bound. If the inclusion also uses an additive translation, there is an additional loss of at most $O(1/k)$ in the normalized inequality.

For the proof use the absolute logarithmic projective height of a nonempty tuple $A$ of nonzero field elements,

```math
 L(A)=\frac{1}{d}\sum_v n_v\log\max_{z\in A}|z|_v .
```

Here the usual local-degree weights implement the product formula and complex places count twice. The height is nonnegative, unchanged by any common nonzero scalar, and additive on Cartesian products under multiplication, because every place can maximize the factors independently. In particular $\sum_i L(A_i)\le \log N+(N-1)H/d$ under the stated containment. The sum at the finite places for the signed output is nonpositive since all outputs are integral.

Apply the preceding vector proof separately to each $A_i$, now taking $T_v=\max_{z\in A_i}|z|_v$ at all places. For each nonzero $z$ the total normalized local slack $\sum_v n_v\log(T_v/|z|_v)/d$ equals $L(A_i)$, and each slack is nonnegative. The archimedean part alone bounds the squared phase replacement error. The height of each ratio $z/z'$ is at most $L(A_i)$ because its height is the projective height of $[z:z']$. For the box bound, the scaled archimedean difference of two distinct inputs has product of absolute coordinates at least $\exp(-d L(A_i))$. Indeed $|z-z'|_v\le T_v$ at the finite places. Disjoint scaled balls of sup radius $\frac12\exp(-L(A_i))$ in the unit box now give $|A_i|\le (1+2e^{L(A_i)})^d$ for every value of $L(A_i)$.

Let $f(v)=v\log(e/v)$ for $0<v\le1$, extended by $f(0)=0$ and $f(v)=1$ for $v\ge1$. This function is nondecreasing and concave. Put $v_i=\min(d,t)L(A_i)/t$. For small $L(A_i)$ the phase bound gives $\log|A_i|/t\ll f(v_i)+t^{-1/3}(\log(2t))^{4/3}$. For larger $L(A_i)$ this follows from the box bound if $d\le t$ and the trivial count $|A_i|\le2^t$ in all cases, since the smaller of these bounds costs $O(\min(1,v_i))$. The mean of the $v_i$ is at most $V$. Jensen's inequality proves the claim.

For an affine inclusion, fix two different choices in one factor and subtract the two translated outputs with all other coordinates held the same. This puts a common nonzero scalar multiple of the product of the other factors in the signed window. If no factor has two choices the assertion is immediate. The discarded factor costs at most $t\log2$ in the log count. Apply the preceding estimate with $k-1$ factors, which changes the normalized bound only by an absolute factor for $k\ge2$.

If the translated outputs already have signed digits, the subtracted digits range from $-2$ to $2$. This replaces $\log N$ by $\log(2N)$ in the remaining factors, absorbed by an absolute factor for $N\ge2$. At $N=1$ the translated signed output has at most three points and fixing all but one nonzero input gives $|A_i|\le3$ directly.

## Passing from one prime-field observation to the original count

Fix a large prime dyad and either possible value of $n$. List all nonzero integer polynomials $F^k-G$ with $F,G$ ordinary polynomials of widths $t,N$. Their number is at most $2^{t+N}=X^{o(1)}$, their degrees are $O(N)$ and the logs of their coefficient sums are $O(k\log(2t)+\log(2N))$. The list of primitive irreducible factors has the same count up to a polynomial in $\log X$. Each factor's log Mahler measure is at most the log coefficient sum bound by multiplicativity and Jensen's inequality. Exclude primes dividing leading coefficients of these primitive factors or the resultants of any two distinct factors. There are $X^{o(1)}$ exclusions, since each nonzero integer in question has logarithm polynomial in $\log X$. This last estimate follows from the usual coefficient bound $2^{\deg P}M(P)$ on a factor $P$ and the determinant formula for the resultant.

If exponentially many distinct inputs pass, some input has a representation with at least two bits. For such a word $F$, the coefficient just above the bottom term of $F^k$ at the first possible positive displacement is $k$. Thus $F^k-G$ is nonzero and has a factor $P$ marked at $x$. The only identically zero test polynomials arise from zero or a monomial. Every other witnessed test shares the same marked irreducible factor at a retained prime, by the resultant exclusions. Let $\alpha$ be a characteristic-zero root of $P$. Choosing one passing word for each distinct modular input yields distinct native inputs at $\alpha$, since a polynomial identity at $\alpha$ also holds at $x$ by Gauss's lemma. All these native inputs pass. The root $\alpha$ is nonzero and nontorsion: a cyclotomic polynomial of degree at most $N=o(n)$ has order at most $2N^2$ by $\varphi(q)^2\ge q/2$.

Write $u_n(y)$ for the probability that two independent fair binary words agree at $y$. For each factor $P$ and each pair of tape words with signed difference $U$, the primes where a modular equality at a root of $P$ is new divide the nonzero integer $`\mathop{\mathrm{Res}}(P,U)`$. Its log absolute value is polynomial in $\log X$ from the bounds above. Summing first over its prime divisors and then averaging the pair of tapes proves

```math
 \sum_{X\lt p\le2X}\ \max_{x:P(x)=0\bmod p}
                     (u_n(x)-u_n(\alpha))\le(\log X)^{O(1)}
```

with maximum zero for an empty root set. One may take the maximum outside the pair average since the union of the prime divisors for each fixed pair is already bounded. Summing over factors and applying Markov shows that outside $X^{\epsilon/2+o(1)}$ further primes all the errors are at most $X^{-\epsilon/2}$.

If $\alpha$ is not an algebraic unit then $u_n(\alpha)=2^{-n}$, since any nonzero signed binary collision polynomial, after removing initial zeros, has leading and constant coefficient $\pm1$. For units the proved binary-fiber bound gives $u_n(\alpha)\le\exp[-n I(H)]$ where $I$ is positive and increasing on $(0,\infty)$. Alternatively, the published exponential growth comparison suffices after transferring representatives rather than collision pairs. [Binary-fiber bound and the explicit function](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Published comparison, Theorem 1](https://arxiv.org/pdf/1810.13363).

For the chosen widths, $\omega\to0$ and $N/(kt)=1$. The native lower bound $R\ge e^{\eta t}$ therefore forces $H\ge c_\eta>0$ in the unit case by the quantitative estimate. Thus $u_n(x)$ is exponentially small in $n$ in either case. Cauchy–Schwarz gives $|S_n(x)|\ge1/u_n(x)$, proving the assertion at every retained high-order mark.

At the canonical minimizing prime and multiplier, the same implication holds without removing any primes. Their unit has degree $O(\log n)$, bounded $H$, and the full width-$`n`$ equality partition transfers. For the extra powered equalities here, a nonzero native difference $F(\alpha)^k-G(\alpha)$ has absolute norm at most $(t^k+N)^d\exp((N-1)H)$, below the selected prime at these widths. Thus exponential return counts at infinitely many canonical widths would suffice for the original conjecture. [Construction and transfer at the minimizing marks](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width).

The prime-field implication also applies if a single affine image of $A_1\cdots A_k$ lies in $S_N(x)$ with $\prod_i|A_i|\ge\exp(\eta kt)$. Take the $A_i$ to contain only nonzero inputs and the affine slope to be nonzero. Eliminate the translation by discarding one factor as above. For every remaining tuple choose a signed output $G$, and choose a binary representative for each allowed input. Fix one reference tuple of these representatives $F_i^0$ and its output $G_0$. Then for every remaining tuple the integer polynomial

```math
                     G_0\prod_i F_i-G\prod_i F_i^0
```

vanishes modulo $p$ at $x$. Here both sides are nonzero at $x$. The list of possible polynomials has size at most $3^{2N}2^{2kt}=X^{o(1)}$, and degrees and logarithmic coefficient bounds are polynomial in $\log X$. The same resultant exclusions therefore force all nonzero polynomials in a witnessed family to share one marked factor $P$. At a root $\alpha$ the input representatives remain distinct within each factor, and $G_0$ and every input stay nonzero, since native vanishing would imply modular vanishing. The identities yield the required scaled native product containment with common scalar $G_0(\alpha)/\prod_i F_i^0(\alpha)$. The order cutoff rules out cyclotomic marked factors for large primes because their degrees are at most $2N=o(n)$.

There is a second possibility in this elimination: all the displayed identities could hold as polynomial identities. This possibility is excluded for large $t$ by evaluating the identities at a root of unity of degree greater than $2N$. All distinct input representatives stay distinct and the scalar is defined. The independent-factor estimate applies also to cyclotomic units with $H=0$ because it used the absolute norm, the product formula and the explicit phase inequality. It gives $\sum_i\log|A_i|=o(kt)$, a contradiction. Thus the same binary collision comparison at $P$ proves the prime-field assertion for affine images.

## An estimate at every prime on a scale set by its ordinary count

Here the observed exponent itself fixes the scale and there are no prime exclusions. Let $n=\lfloor\log_2p\rfloor$, assume $`\mathop{\mathrm{ord}}_p(x)>2n^2`$, and put $h=\log|S_n(x)|/n$. Along any sequence with $h\to0$, use a sufficiently small absolute $a>0$ and set

```math
 t=\left\lfloor\min(h^{-6},\sqrt n)\right\rfloor,\qquad
 k=\lfloor a/h\rfloor,\qquad N=kt .
```

Then at every such prime both $\log(1+R_{t,k,N}(x))/t$ and the maximum of $\sum_i\log|A_i|/(kt)$ over all the preceding nonzero factor sets with an affine product inclusion are at most

```math
 O\!\left(h\log^2(2+1/h)+n^{-1/6}\log^{4/3}(2n)\right).
```

Indeed the maximum fair-word probability is at least $|S_n(x)|^{-1}$. The inverse estimate for this observed probability gives a marked monic unit with $H\le C h$ and $d\le Cnh/\log(2+1/h)$ for an absolute $C$. Its degree and the order assumption exclude torsion. The inverse theorem is stated at widths $\lceil C_0\log p\rceil$ for fixed $C_0$. Moving from the present width to $\lceil\log_2 p\rceil$ costs at most $\log2$ in the negative log maximum probability, which is absorbed using $|S_n(x)|\ge n+1$ by successive nonzero translations in the prime cycle. [Observed-probability inverse and its proof](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom).

All witnessed identities transfer to this particular root. The signed cross products used to eliminate the affine map have coefficient sum at most $2Nt^k$ and degree at most $2N$. A nonzero value at this unit has log absolute norm at most $d\log(2Nt^k)+2NH$. We have $\log t\le6\log(2+1/h)$ and $\log(2N)=O(\log(2+1/h))$. The norm bound is consequently at most $6Ca n+O(nh)+O(a\sqrt n)$, strictly below $\log p$ for small enough $a$, so a modular zero is an actual identity. The single-power test obeys the same bound. The distinct inputs survive lifting as above, and at least one nonzero reference output exists for the scaled product whenever the factor choices are nontrivial.

The native theorem applies with $V=O(h\log(2+1/h))$ and the possible discarded factor costs $O(1/k)=O(h)$. The width remainder obeys $t^{-1/3}\log^{4/3}(2t)\ll h^2\log^{4/3}(2+1/h)+n^{-1/6}\log^{4/3}(2n)$. This proves the estimate. In particular even an affine rescaling of all the products cannot support a positive normalized log number of independent choices along such a sequence.

In fact the single-power count on this first adaptive scale is **exactly** $t+1$ eventually. Dobrowolski's bound implies that as $h\to0$, the marked nontorsion unit with $H\le Ch$ has $d>h^{-8}$ eventually. Otherwise the lower bound $H\gg(\log\log d/\log d)^3$ would exceed $Ch$, and bounded degrees are excluded by finiteness. Thus $d>2N$ on this scale. The modular test already transfers. Every nonmonomial power with an ordinary output would give a nonzero polynomial of degree below $d$ vanishing at the marked unit, which is impossible. The zero word and the $t$ monomials have distinct modular readings here. In the affine-product test all the transferred cross products must likewise vanish formally. [Voutier's degree bound](https://doi.org/10.4064/aa-74-1-81-95).

A larger scale gives a bound beyond this polynomial-degree argument. At every sufficiently large prime along the same slow sequence take

```math
 t=\left\lfloor\min\{\exp(h^{-2/5}),\sqrt n\}\right\rfloor,\qquad
 k=\lceil h^{-3/5}\rceil,\qquad N=kt .
```

The two normalized log counts are now at most

```math
       O\!\left(h^{1/5}\log(2+1/h)+n^{-1/6}\log^{4/3}(2n)\right).
```

Indeed $k\log t=O(1/h)$, hence $d k\log t=O(n/\log(2+1/h))=o(n)$. Also $d\log(2N)=o(n)$ and $`NH=O(\sqrt n\,h^{2/5})`$. This transfers every witnessed identity at the very same prime, regardless of how many factors or output words are chosen. Now $V=O(h^{1/5})$. The width remainder from the exponential branch of the minimum is $o(h)$, and the other branch gives the stated $n$-term. The degree lower bound alone does not place the entire output interval below $d$ at this larger scale.

## Examples and scope of the test

For $p=1000000007$ the fixed test has $n=29$, $t=3$, $k=4$, $N=12$. Direct enumeration gives $R=8$ at $x=2$. At $x=5$ it gives precisely the four inputs $0,1,5,25$. Both marks have eight distinct inputs and 4096 distinct width-twelve outputs. Their orders are $500000003$ and $1000000006$ respectively. [Exact asymptotics for fixed Salem sources, including the order-index factor for affine products](the-order-index-from-products-of-ordinary-sums-in-a-prime-cycle.md).

At $x=2$ every one of the $2^t$ inputs passes, and every product of $k$ nonzero input choices is an ordinary output. Their integer representatives are below $2^t$, so their products are below $2^{kt}$. For a fixed Salem number $1<\beta<\sqrt2$, the return count at the fixed widths $t=\lfloor n^{1/3}\rfloor$, $k=\lceil\log^2(2t)\rceil$, $N=kt$ on every reducing root has exponent $\log\beta$. The ordinary input bound gives the upper exponent. For the lower bound use nonmonomial Pisot inputs of width $t-C_\beta$, of which there are $\asymp_\beta\beta^t$. Their $`k`$th powers and all mixed products of $k$ of these inputs use at most $k(t-C_\beta+\log L_\beta/\log\beta)+O(1)$ positions for large $k$, uniformly in the inputs, and hence fit in $kt$ for a large enough fixed $C_\beta$. Norm transfer applies since $t^k$ contributes only $k\log t$ to the log bound. [Classification, widths and count of Pisot inputs](which-ordinary-salem-sums-have-ordinary-binary-powers.md#counting-these-sums-in-every-residue-class).

At every prime, all but $p^{o(1)}$ residues at the fixed widths give exactly $t+1$ accepted inputs. Each nonmonomial acceptance puts $x$ at a root of a nonzero test polynomial. Their combined degrees are at most $N2^{t+N}=p^{o(1)}$, and the second nonzero coefficient of $F^k$ ensures the necessary test polynomial stays nonzero modulo $p$. Exclude also the $O(t^2)$ roots of unity of order below $t$ and zero. The remaining distinct passing inputs are precisely zero and the $t$ single-site words. The same argument by itself cannot turn few returns into an upper bound on ordinary growth: averaging the full-width fair collision probability over all $x$ at a fixed prime gives at most $2^{-n}+n/p$ from the polynomial root bound on distinct tapes. Consequently a $1-o(1)$ proportion of all multipliers has $|S_n(x)|\ge p/(4n^2)$ as well as exactly $t+1$ passes. The sufficient condition singles out a particular way ordinary sums can multiply.
