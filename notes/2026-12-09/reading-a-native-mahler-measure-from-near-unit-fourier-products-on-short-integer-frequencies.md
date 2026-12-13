# Reading a native Mahler measure from near-unit Fourier products on short integer frequencies

For a prime in a dyadic interval $X<p\le 2X$, take $X$ a power of two and put
\[
 w=\lceil\ln\ln X\rceil,\qquad T=\lfloor\sqrt w\rfloor,\qquad s=w^2,\qquad M=\lceil(\ln X)^8\rceil.
\]
For a nonzero residue $x$ define
\[
 F_x(t)=\prod_{i=0}^{w-1}\cos^2(\pi t x^i/p),\qquad
 B_p(x)=\#\{1\le h\le M: F_x(hx^s)\ge 1-e^{-\sqrt w}\}.
\]
The measured sites are the single consecutive interval from $s$ through $s+w-1$. Say that $x$ passes the preliminary test if a nonzero polynomial on the first $T$ sites with coefficients in $\{-1,0,1\}$ vanishes at $x$. This amounts to an equality between two different binary inputs on those sites.

There is one density-one set of primes with the following properties.

* For every fixed nontorsion algebraic unit $\alpha$ of logarithmic Mahler measure $0<H<\ln2$, and every reduction $x$ of $\alpha$ in $\mathbb F_p$, one has, along these primes as $p\to\infty$,
\[
           \frac1w\ln\frac{M}{B_p(x)}\longrightarrow H .                 \tag{1}
\]
* Lehmer's conjecture is equivalent to the existence of an absolute $c>0$ and a density-one set of primes such that $B_p(x)\le M e^{-cw}$ for every $x$ of order $>2w^2$ passing the preliminary test. The equivalence still holds for the smaller set of marks of order $>\sqrt p$.

The precision in the fixed-source limit may depend on the source. The forward direction of the conjectural uniform estimate will use a separate source-uniform largest-atom theorem. The gap conjecture concerns all algebraic integers, as a nonunit of positive measure has measure at least two, and the standard reduction to monic unit polynomials applies.

## The finite-prime sampling estimate

For $r\ge1$ let $W$ be the difference of two independent sums of $r$ fair binary words of width $w$. Write $u_{w,r}(\alpha)=\Pr(W(\alpha)=0)$. For an integer $m$ set
\[
 Z_{m,r}(x)=\frac1m\sum_{|h|<m}(1-|h|/m)F_x(hx^s)^r.
\]
On a single density-one prime set, whenever $x$ passes the preliminary test and has order $>2w^2$, every irreducible monic factor $P$ of a trimmed signed witness for which $P(x)=0$ is a unit polynomial and is noncyclotomic. If $\alpha$ is any root of $P$, simultaneously for $1\le r\le w$ and every $m\ge M$,
\[
         0\le Z_{m,r}(x)-u_{w,r}(\alpha)\le e^{-2w}.                    \tag{2}
\]
Here and below, signs of leading coefficients are normalized after trimming zero end coefficients. The unit property follows from the two end coefficients. For a cyclotomic factor $\Phi_a$, one would have $\operatorname{ord}_p(x)\mid a$ and $a\le2\varphi(a)^2\le2T^2$. For instance the first inequality follows prime power by prime power, with only the prime $2$ needing the factor two.

Across a dyad there are at most $T3^T$ candidates $P$, with $d=\deg P\le T$ and $H=\ln M(P)\le\tfrac12\ln T$, by Jensen and Parseval for the signed witness. By the product formula some conjugate has modulus $\le e^{-H/d}$. The usual Dobrowolski bound for nontorsion units gives $H\gg(\ln\ln(5w)/\ln(2w))^3$, after decreasing the constant for bounded degrees. Consequently if $W(\alpha)\ne0$ and $r\le w$, the algebraic integer $\alpha^sW(\alpha)$ is not a rational integer. Its modulus at the contracting conjugate is at most $rw e^{-sH/d}<1$. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

The normalized Fejér kernel is $K_{m,p}(a)=|m^{-1}\sum_{j=0}^{m-1} e^{2\pi ija/p}|^2$. Expanding gives $Z_{m,r}=\mathbb E K_{m,p}(x^sW(x))$. Every native zero contributes one. For a nonzero native value and an integer $|a|\le X$, reduction to $a$ at any marked root implies
\[
 p\mid |N(\alpha^sW(\alpha)-a)|,\qquad
 \ln |N(\alpha^sW(\alpha)-a)|\le d\ln(2X+2rw)+(s+w)H.
\]
The norm is nonzero, so for each such centered integer $a$ there are $O(d+1)$ possible dyadic primes, simultaneously covering every choice of root of $P$ modulo each prime. For every $m\ge M$ the kernel at $a\ne0$ is at most $\min(1,X^2/(M^2a^2))$ by the finite geometric series. The sum of this majorant over $|a|\le X$, counting $a=0$ with weight one, is $O(X/M)$. Weight the resulting prime bound by the probability of each $W$, then sum over the candidates and the $w$ choices of $r$. Positivity allows a maximum over all $x$, and the kernel majorant already covers all $m$. Markov's inequality bounds the number of exceptional dyadic primes by
\[
 O\!\left(e^{2w}w(T+1)^2 3^T X/M\right)=o(X/\ln X).
\]
This proves (2), with no averaging over marks in its conclusion. At these small widths $W(\alpha)\ne0$ also has $|N(W(\alpha))|\le(rw)^d e^{wH}<p$, so $u_{w,r}(\alpha)$ is the full modular collision probability. For a fixed $P$ of measure below two, a fixed signed multiple exists: the $2^v$ binary inputs have at most $C_\alpha(v+1)^d e^{vH}$ distinct endpoints by the lattice count below. Thus $T\to\infty$ includes this particular factor eventually. The same sieve applies to every reduction of this fixed $P$ irrespective of its order, since its noncyclotomicity is already known.

## Counting peaks for a fixed source

An $r$-stacked binary sum at $\alpha$ ranges over at most $C_\alpha(rw+1)^d e^{wH}$ values. In the Minkowski embedding, each coordinate is bounded by $rw\max(1,|\sigma\alpha|)^w$. Enlarge the resulting real box by a fixed fundamental parallelepiped for $\mathbb Z[\alpha]$ and compare volumes, counting a complex coordinate in two real dimensions. The collision probability is at least the reciprocal of this support count. For the lower bound in (1) take $r=\lceil w^2 e^{2\sqrt w}\rceil$. For any prime reduction, the nonnegative kernel identity gives $Z_{M,r}(x)\ge u_{w,r}(\alpha)$ even at this much larger $r$. Off the peak set $F_x^r\le \exp(-re^{-\sqrt w})$, while the zero frequency has weight $1/M$. Therefore
\[
       2 B_p(x)/M\ge e^{-wH-O_\alpha(\sqrt w+\ln w)}-1/M
                                   -\exp(-re^{-\sqrt w}).
                                                                    \tag{3}
\]
In particular this side needs no exceptional primes.

For the reverse estimate at a fixed $P=\sum_{i=0}^dP_iT^i$ we give a native stacked collision bound. On the dual torus of $\mathbb Z[\alpha]$, write $y_j$ for the centered real lift of the argument of a Haar character at $\alpha^j$, in turns. Its initial $d$ coordinates are uniform in $[-1/2,1/2)^d$. For $0\le j<w-d$, the carries $c_j=\sum_iP_i y_{j+i}$ are integers in a fixed finite set. Choose $0<\eta<1/(2\|P\|_1)$. If just $b$ of the $w$ coordinates have $|y_j|>\eta$, all but at most $(d+1)b$ carries vanish. For each given set of these $b$ sites the number of possible carry strings is at most $C_\alpha^b$, because the rows that could meet those sites are specified.

Each fixed carry string has Haar measure at most $C_\alpha e^{-wH}$ for $w\ge d$. Indeed, fixing any point in a nonempty cell, the difference from it of the first $d$ real coordinates at any other point is in $[-1,1]^d$. The difference of the final $d$ coordinates is in the same box and equals $A^{w-d}$ applied to that vector, where $A$ is the real companion acting on consecutive coordinates. Split into contracting, neutral and expanding eigenspaces over $\mathbb R$, grouping conjugate pairs. The projection of the difference vector to the sum of the contracting and neutral spaces stays in a bounded initial box. Its projection to the expanding space belongs to the inverse image under $A^{w-d}$ of a fixed bounded projected box. The real determinant on that space is $e^{(w-d)H}$. The change of basis and $e^{dH}$ cost only a fixed-source constant. This volume bound is uniform over the forcing string, including arbitrary carry signs.

By Fourier inversion the native collision is the Haar integral of $\prod_j\cos^{2r}(\pi y_j)$. Each of the $b$ exceptional coordinates costs a factor at most $e^{-c_\alpha r}$. Summing over their sets gives
\[
 u_{w,r}(\alpha)\le C_\alpha e^{-wH}(1+C_\alpha e^{-c_\alpha r})^w.    \tag{4}
\]
Now use $r=\lceil\sqrt w\rceil$. The triangular weights in $Z_{2M,r}$ are at least $1/(4M)$ on $1\le h\le M$. On peaks, $(1-e^{-\sqrt w})^r=1-o(1)$. Equations (2) and (4) give $B_p(x)/M\le \exp(-wH+o_\alpha(w))$, since $H<\ln2<2$. Together with (3) this proves (1).

## Uniform upper bound and scope of the test

If Lehmer holds, $H\ge h_0>0$ for every nontorsion marked unit. The native fair largest-atom theorem gives $u_{w,1}(\alpha)\le \exp(-wI(h_0))$ with $I(h_0)>0$. Apply (2) with $m=2M,r=1$ and the same weight lower bound. Conversely, failure of Lehmer supplies fixed nontorsion units with arbitrarily small positive $H$. Each such unit has reductions of order above $\sqrt p$ on a positive proportion of primes in every sufficiently large dyad. Its fixed signed witness passes the preliminary test eventually. Formula (3), or the exact limit (1), contradicts any proposed source-independent $c>H$ on a density-one set. [Largest binary word fiber](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [High-order reductions of a fixed source](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

The preliminary short return has a genuine role. At $x=2$ all $w$-site binary endpoints are distinct for large $p$, yet $M2^{s+w}=p^{o(1)}$, so every tested frequency is a peak for all sufficiently large $p$. Its order exceeds $2w^2$ for all such primes, and exceeds $\sqrt p$ off a density-zero set by the same elementary order sieve and shifted-prime divisor bound. Also, without the physical shift the short Fejér sample counts native integer differences. At fixed $\alpha$, the native mass of these differences is at least $2u_{w,1}(\alpha)$: discard the independent first digit difference, which is always an integer and whose largest atom is $1/2$. For the integer differences the contracting conjugate gives an absolute value at most $w$ and hence $K_{M,p}=1-o(1)$ uniformly. Thus an unshifted short sample can overcount even at the scale of the entire native collision probability.

## The original prefix and a uniform estimate for moving sources

A less stringent peak cutoff permits a quantitative estimate on the original sites $0,\ldots,w-1$, at the actual integer frequencies $1,\ldots,M$. Define
\[
 B^0_p(x)=\#\{1\le h\le M:F_x(h)\ge1-w^{-2}\},\qquad
 J_p(x)=\min\{1,w^{-1}\ln(M/\max(1,B^0_p(x)))\}.
\]
For this result allow any signed witness on the first $w$ sites, and take $P$ to be any irreducible unit factor of its trimmed polynomial with $P(x)=0$ at a mark of order $>2w^2$. On one density-one set of primes, uniformly in every such $x,P$, there is an absolute $C$ such that
\[
 \begin{split}
 J_p(x)&\ge\min\big\{1,(1-d/w)H+(d/w)\ln w\big\}
                                      - C(d+\ln w)/w,\\
 |J_p(x)-\min(1,H)|&\le C d\ln(2w)/w.                                  \tag{5}
 \end{split}
\]
In particular the truncated estimate has relative error $o(1)$ simultaneously for all these sources with $d\le w/(\ln w)^5$. The right side of the absolute error estimate is then $O((\ln w)^{-4})$, smaller than the Dobrowolski lower bound. The degree contribution in the first line already gives a positive peak decay exponent when $d\ge c w/\ln w$ for any fixed $c>0$ and $w$ sufficiently large.

For the upper bound on the peak count use $r=w^2$ and the unshifted triangular sample $Z^0_{2M,r}$, replacing $F_x(hx^s)$ by $F_x(h)$. In the proof of (2), all noninteger native values $W(\alpha)$ have nonzero norm differences from every integer $a$. The same prime count applies, also at this $r$ and with at most $w3^w$ candidates, because $d\ln(2X+2rw)+wH=O((d+1)\ln X)$ and $2+\ln3+1<8$. Native integer values have modulus at most $rw$ by a contracting embedding. The difference of two iid laws has its maximum atom at zero by Cauchy–Schwarz. Consequently outside a density-zero prime set,
\[
 Z^0_{2M,r}(x)\le (2rw+1)u_{w,r}(\alpha)+e^{-2w}.                      \tag{6}
\]
The same argument with $r=\lceil\sqrt w\rceil$ in the fixed-source proof above shows that the unshifted near-one peak count at cutoff $1-e^{-\sqrt w}$ also satisfies (1). The obstruction for the unshifted first moment thus incurs a subexponential price in measuring the peak count.

For clarity, the Gaussian estimate giving a uniform substitute for (4) is recalled here. Set $D_v=\sum_{j\in\mathbb Z}e^{-j^2/(2v^2)}$ and let $\psi_v$ be the characteristic function in turns of these normalized weights. By pairing opposite translates in the Poisson formula, $\psi_v(t)\ge e^{-2\pi^2v^2\|t\|^2}$. Taking $v=\sqrt{r/2}$ gives $\cos^{2r}(\pi t)\le\psi_v(t)$, by $\ln\cos y\le-y^2/2$ on $|y|<\pi/2$. On integrating the product over the native dual, its value is at most $D_{v e^{-H}}^{w-d}/D_v^w$. Indeed its numerator is the Gaussian mass of the relation lattice with basis $P,TP,\ldots,T^{w-d-1}P$. Each Gram–Schmidt length is at least $e^H$ by Jensen and Parseval applied to $P$ times a real monic polynomial. Successive summation starting with the earliest basis coordinate costs at most $D_{ve^{-H}}$ per vector, since shifted Gaussian mass peaks at an integer. [Gaussian test on the native relation lattice](a-uniform-punctured-spectral-gap-for-bounded-measure-polynomials-with-arbitrary-leading-coefficient.md#a-gaussian-test-for-all-the-true-relations)

Here $v=w/\sqrt2$, $e^{2H}\le w$, and $D_t=\sqrt{2\pi}t(1+O(e^{-c t^2}))$ uniformly for $t\ge1$. Thus
\[
 \ln u_{w,r}(\alpha)\le -(w-d)H-d\ln w+O(d+w e^{-cw}).
\]
On each counted peak, $F_x(h)^r\ge(1-w^{-2})^{w^2}\gg1$. The unshifted triangular weights give $B^0_p(x)/M\le C Z^0_{2M,r}(x)$. This gives the first line of (5), including the harmless floor at $1/M$. Since $H\le\tfrac12\ln w$, it also gives $J_p(x)\ge\min(1,H)-C(d+\ln w)/w$.

For the reverse direction use $r=w^4$ and nonnegativity of the unshifted kernel, which requires no prime exclusions. The native stack support bound can be taken as $(C r w)^d e^{wH}$ with an absolute $C$ for $w\ge d$. Indeed the powers $1,\ldots,\alpha^{d-1}$ have a fundamental parallelepiped of coordinate radii at most $d\max(1,|\sigma\alpha|)^{d-1}$, already inside the stack bounding box up to an absolute scaling. The covolume is $2^{-r_2}\sqrt{|\operatorname{disc}P|}\ge 2^{-d/2}$. Off the counted peaks $F_x^r\le e^{-w^2}$. As in (3),
\[
          2B^0_p(x)/M\ge e^{-wH}(C w^5)^{-d}-1/M-e^{-w^2}.
\]
When $H+w^{-1}d\ln(Cw^5)\le1$, the last two terms are negligible compared to the first. Otherwise the upper truncation in $J_p(x)$ suffices directly. This proves (5).

In particular, Lehmer's conjecture is equally equivalent to $B^0_p(x)\le M e^{-cw}$ on density-one primes for every order $>\sqrt p$ and every mark having at least one signed return on the first $w$ sites; one can also impose order $>2w^2$ instead. In the forward direction, (6) and the Gaussian bound give a source-independent exponent at every tested degree: $\ln w\ge H$, so $(w-d)H+d\ln w\ge wH$, and the $O(d)$ term is absorbed in $d(\ln w-H)$ for large $w$. In the reverse direction fix a small positive $H$ and use the support bound and the fixed-source high-order reductions as before. No source-independent bound on these counts is known here as $H\to0$.

## The longest gap between peaks

For this last result change the parameters to $w=\lceil(\ln\ln X)^2\rceil$, $s=w^2$ and $T=\lfloor w/(\ln w)^5\rfloor$. In the circular order of the ordinary residues $h=0,\ldots,p-1$, retain those with $F_x(hx^s)\ge1-w^{-2}$. Let $G_p(x)$ denote the largest forward distance between successive retained residues, taking it to be $p$ for a singleton. Zero is always retained. On one density-one set of primes, for every $x$ of order $>2w^2$ with a signed witness on its first $T$ sites and every marked irreducible factor as above,
\[
 \begin{split}
 (w-d)H+d\ln w-O(d+1)\ &\le\ln G_p(x)\\
 &\le wH+O\big(d\ln(2w)+T+\ln\ln X\big).                             \tag{7}
 \end{split}
\]
In particular $\ln G_p(x)/(wH)=1+o(1)$ uniformly, by the same Dobrowolski lower bound and the choice of $w,T$. Thus a single peak-free interval on this specified physical block is sufficient for a Lehmer criterion: there exists an absolute $c>0$ such that every screened high-order mark on a density-one set has a peak-free interval of length $\ge e^{cw}$ if and only if Lehmer holds. The order condition can again be raised to $>\sqrt p$. Distances and lengths of intervening empty intervals differ by one.

For the lower bound in (7) the complete prime-frequency mean of $F_x(hx^s)^{w^2}$ is exactly $u_{w,w^2}(\alpha)$. Every nonzero native difference has log absolute norm at most $d\ln(w^3)+wH<\ln X$; there can be no additional modular zero. The native Gaussian bound in (5) gives a proportion of retained points at most $\exp(-(w-d)H-d\ln w+O(d+1))$. Their mean forward spacing, and thus their largest spacing, is at least its reciprocal.

For the upper bound put $r=w^4$. The native support count gives $u_{w,r}(\alpha)\ge a_P=e^{-wH}(C_0w^5)^{-d}$ with an absolute $C_0\ge2$. For each candidate $P$ choose
\[
 m_P=\big\lceil a_P^{-1} 3^T (w+1)^4 (\ln X)^2\big\rceil .
\]
All these lengths are $p^{o(1)}$. For an arbitrary residue $t$, center the shifted triangular sample at $(t+h)x^s$ instead of $hx^s$. Expanding gives $\mathbb E[e_p(tx^sW(x))K_{m_P,p}(x^sW(x))]$, where $e_p(v)=\exp(2\pi iv/p)$. A native zero contributes exactly one at every center. The absolute error uniformly over centers is bounded by the same nonnegative kernel mass on nonzero native differences as at center zero. Such a difference, multiplied by $\alpha^s$, cannot be an integer because $rw e^{-sH/d}<1$. The norm count used in (2), with $\ln(2rw+2X)=O(\ln X)$ and $(s+w)H=o(\ln X)$, bounds the sum of the absolute-error majorants over the dyad by $C(d+1)X/m_P$ for each candidate. Delete primes where some majorant exceeds $a_P/2$. Summing $O((d+1)X/(a_P m_P))$ over the at most $T3^T$ candidates costs $o(X/\ln X)$. This pays for all additive centers at once.

On every remaining prime, the triangular sum at every center is at least $a_P/2$. If its entire interval had no peak, the sum would instead be at most $(1-w^{-2})^{w^4}\le e^{-w^2}<a_P/2$. Each interval of length $2m_P-1$ therefore contains a retained point. Taking logarithms proves (7). Under Lehmer the lower estimate gives the stated empty interval after decreasing $c$. If Lehmer fails, fix any unit of sufficiently small $H>0$ with $H<\ln2$. Its short signed witness eventually passes the test, and it has high-order reductions on a positive proportion of primes in every large dyad. The upper estimate at this fixed unit contradicts the proposed interval condition for any $c>H$.

## Removing the preliminary test from the gap criterion

At this same $w,s$, Lehmer is equivalent to a peak-free interval of length $\ge e^{cw}$ for some absolute $c>0$, at **every** multiplier of order $>2w^2$ on a density-one set of primes. Under Lehmer this conclusion holds at every sufficiently large prime. The same equivalence holds with order $>\sqrt p$. Indeed, if there is no signed return on the first $w$ sites then the complete prime-frequency mean of $F_x$ equals $2^{-w}$. The reciprocal of the peak density lower bounds the maximum spacing. Otherwise any marked irreducible factor of a trimmed $w$-site return has degree $d\le w$, $H\le\frac12\ln w$ and is noncyclotomic by the order bound. The native and prime partitions on these $w$ sites agree by the ordinary nonzero norm estimate. Under the conjecture the complete prime-frequency first moment is therefore at most $e^{-I(h_0)w}$ by the native largest-atom estimate. Both alternatives give the required spacing. Conversely the upper bound at any fixed small source in (7) still contradicts such a condition, on a positive proportion of primes in every large dyad.

There is also an unconditional degree-sensitive version: on a density-one set, whenever $P$ is any marked nontorsion monic unit polynomial irreducible over $\mathbb Q$, of $d\le w$ and $H\le1$, one has
\[
 \begin{split}
 wH+d(\ln w-H)-O(d+1)\ &\le \ln G_p(x)\\
 &\le wH+O(d\ln(2w)+\ln\ln X).                                      \tag{8}
 \end{split}
\]
No signed witness or order hypothesis is needed when the marked nontorsion unit $P$ is given. To see this, the number of candidates of degree $d$ and $H\le1$ is at most $\exp(C_1 d\ln(2d))$ with an absolute $C_1$. In fact the native box count for digits $0,\ldots,8$ at width $v\ge d$ is at most $(C v)^d e^{vH}$. At $v=\lceil C' d\ln(2d)\rceil$ there are more inputs than endpoints, giving a nonzero $\{-8,\ldots,8\}$-coefficient multiple. Count these polynomials and their irreducible factors. In (7) take $m_P=\lceil a_P^{-1}\exp(2C_1d\ln(2d))(w+1)^4(\ln X)^2\rceil$. The same sum over $P$, now by degree $d\le w$, costs $o(X/\ln X)$. The contracting-conjugate test still works since $rw\exp(-sH/d)\le w^5\exp(-wH)<1$. The complementary lower bound uses the same Gaussian test and exact modular transfer. This proves (8).

Thus $\ln G_p(x)\asymp wH+d\ln w$ uniformly across these low-measure factors, since $wH\gg\ln\ln X$. Conversely, at every sufficiently large prime a mark of order $>2w^2$ with $\ln G_p(x)=o(w)$ along a sequence must have a signed return by the injective alternative. For every marked factor of that return, the reciprocal density and the native $w^2$-stack upper bound give the lower line of (7), valid for $H\le\frac12\ln w$ even if $d$ is as large as $w$. In particular $H=O(\ln G_p(x)/w)=o(1)$ and $d=O(\ln G_p(x)/\ln w)$. The upper comparison (8) on the density-one set then applies to all these factors.
