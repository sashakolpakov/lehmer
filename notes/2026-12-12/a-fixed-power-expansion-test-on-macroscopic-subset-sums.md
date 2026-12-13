# A fixed-power expansion test on macroscopic subset sums

Put $n=\lfloor\log_2p\rfloor$, $m=\lfloor n/2\rfloor$, and take the even integer $B=2\lceil\exp(m^{3/4})/2\rceil$. For $y$ of odd order $L>p^{1/3}$, let $x=y^{(L+1)/2}$ and form the $B$-fold sumset $S=B A_m(y)$ of the ordinary binary endpoints at $y$. Call a mark eligible in this note when
```math
              e^{0.18m}\le |S|\le e^{0.20m},\qquad
                            |S+xS|=|S|^2 .
```
These sizes are between $p^{0.129+o(1)}$ and $p^{0.145+o(1)}$ (the exact exponents are $0.18/(2\log2)$ and $0.20/(2\log2)$). Let
```math
                G_p(y)=\frac1m\log\frac{|S+y^m S|}{|S|},
             \qquad H_*=\inf_{u}\log M(u),
```
where the infimum ranges over nontorsion algebraic units.

* Outside $O(X^{0.81})$ exceptional primes in each sufficiently large dyad $[X,2X)$ with $X=2^n$, all eligible marks satisfy $`G_p(y)\ge H_*-O(m^{-1/2}\log(2m))`$.
* For every $\epsilon>0$, in every sufficiently large dyad a positive proportion of primes has an eligible mark with $`G_p(y)\le H_*+\epsilon`$. The proportion can depend on $\epsilon$.

Consequently Lehmer's conjecture is equivalent to the existence of a fixed $\delta>0$ such that, on a density-one set of primes, every eligible mark satisfies
```math
                            |S+y^mS|\ge |S|^{1+\delta}.
```
Here the size window and the number of repetitions $B$ are prescribed independently of $\delta$. For example, if $`H_*>0`$ one can use $`\delta=H_*/0.4`$ eventually. If $`H_*=0`$, an arbitrarily small expansion exponent occurs on a positive fraction in each large dyad. This differs from asking for an unknown small size cutoff on the ordinary binary endpoints. The test uses a growing number of copies of those same endpoints.

## The loss and the degree at an individual prime

We construct one nontorsion unit $u$ reducing to the measured $y$, with degree $d$, for which
```math
       mG_p(y)=m\log M(u)+O((d+1)^2\log(2m)),\qquad
       \log\frac{|S|^2}{|S+y^m S|}
                     =d\log B+O((d+1)^2\log(2m)).
```
In particular $d$ is the nearest integer to $\log(|S|^2/|S+y^m S|)/\log B$ for all sufficiently large retained primes. The lower bound and degree formula hold even without the far injectivity assumption.

Write $N=e^{0.20m}$. Since $|A_m(y)|\le |S|\le N$, a nonzero signed binary difference of degree at most $\lceil\log_2 N\rceil$ vanishes at $y$ (use one more site than this degree). Trim and normalize it to a monic signed polynomial with constant term $\pm1$. An irreducible factor marked at $y$ is noncyclotomic by the order condition, has degree $O(n)$ and log measure $O(\log(2n))$. Enumerate all the $O(3^{\lceil\log_2 N\rceil})$ possible hosts. For each factor choose one native representative per distinct width-$`2m`$ endpoint with digits $0,\ldots,B$, retaining up to $\lceil N^2\rceil+1$ endpoints. Exclude prime divisors of the norms of all nonzero pair differences. Each norm has logarithmic size $O(n(\log B+\log(2n))+n\log(2n))$, polynomial in $n$. Hence the number of excluded primes is at most
```math
       3^{\lceil\log_2N\rceil}N^4\mathop{\mathrm{poly}}(n)
             =X^{0.20(4+\log_2 3)/(2\log 2)+o(1)}
             =O(X^{0.81}).
```
At a retained mark the native list injects, and the number of distinct modular endpoints at width $2m$ is $|S+y^mS|\le N^2$. The list must therefore exhaust all native endpoints. Both widths $m,2m$ have exactly the native digit partition. Since the first $\min(m,d)$ power columns are independent in characteristic zero, $(B+1)^{\min(m,d)}\le N$, so $d\le0.20m/\log(B+1)=O(m^{1/4})$.

## Volume at two widths

For the preceding source with $H=\log M(u)$ and $l=m,2m$ we have
```math
        \log |B A_l(u)|=d\log B+lH+O((d+1)^2\log(2m)).
```
The upper bound follows by putting each real Minkowski coordinate of an endpoint in intervals of length $1/2$. One cell contains at most one point of the order, by the norm of a nonzero difference. The coordinate radii are at most $B l\max(1,|\rho|)^l$ at a conjugate $\rho$.

For the lower bound, shift the digits to $[-B/2,B/2]$. The matrix of the first $d$ real power columns (real and imaginary coordinate rows for each complex pair) has determinant of magnitude $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}\ge2^{-d/2}`$. Every cofactor has magnitude at most $d^{d/2}e^{dH}$ by Hadamard applied row by row. Thus the image of the real coefficient cube $[-1,1]^d$ contains a centered product of coordinate intervals and complex discs of radii $R=\exp[-C d(\log(2d)+H)]$ for an absolute $C$. For $l\ge2d$ take this box at the first $d$ sites on nonexpanding places, setting expanding coordinates to zero. Use the last $d$ sites for its image under $u^{l-d}$ at the expanding places, setting other coordinates to zero. The two blocks have disjoint sites. Their sum contains a box of local radii $R\max(1,|\rho|)^{l-d}$.

Use coefficient cap $B/4$ on this continuous box. Every order point inside has an integer digit representative of height at most $B/2$. To see this, subtract its degree-below-$`d`$ integer representative from a continuous representing polynomial and divide by the monic minimal $P$ over the reals. Rounding the quotient coefficientwise and reconstructing changes each coefficient by at most $`\|P\|_1/2\le 2^{d-1}e^H<B/4`$. Divisibility is in the full Minkowski algebra. The centered fundamental cell of the power basis has coordinate radii at most $d e^{dH}$. This fits inside half the scaled box, since $\log B\gg d(\log(2d)+H)$ uniformly here. Translates of the cell centered at points of the box cover its concentric half. The covolume is at most $d^{d/2}e^{dH}$, again by the row norm bound. Dividing the half-box volume by the covolume proves the lower bound. For a fixed source the same argument gives the sharper error $O_u(\log(2l))$ whenever $l\ge2d$ and $B$ is sufficiently large depending on $u$. Subtracting the two finite-width estimates gives the two measurement formulas. Their errors are $o(\log B)$ uniformly, which proves the degree rounding rule.

## Realizing a prescribed interior size

Choose a fixed unit with $`H<\min(H_*+\epsilon/2,0.18)`$. Such a choice exists since the degree-ten Salem number gives $`H_*<0.163`$. Extract square roots inside the seed field until the seed is no longer a square there. This preserves the field and decreases $H$, so the final $H$ is still between $`H_*`$ and the chosen upper bound. Let $d$ be its degree and $u$ the final seed.

For each large dyad take the largest prime $q$ below $(0.19-H)m/(d\log B)$. This quantity tends to infinity and the prime number theorem gives $qd\log B/m\to0.19-H$. Take a radical $z$ with $z^{2q}=u$. The degrees of $z$ and $z^2$ over the seed field are $2q$ and $q$ for all large $q$, by the fixed-seed binomial argument. For $j$ equal to $m$ or $2m$, splitting $B A_j(z^2)$ into its $q$ independent coordinate sets gives a product of the fixed seed supports at widths $\lfloor j/q\rfloor$ and $\lceil j/q\rceil$. Applying the fixed-source volume estimate in each coordinate gives
```math
             \log |B A_j(z^2)|=qd\log B+jH+O_u(q\log(2m)).
```
The error is $o(m)$. Thus the log size divided by $m$ tends to $0.19$ at the shorter width and the relative expansion $G$ tends to $H$. The far sum is direct by the quadratic field extension.

Use the same odd-order prime selection as for the binary pair. Reductions with odd order above $p^{1/3}$ have positive lower proportion in each large dyad, and one discards $p\equiv1\pmod q$ at cost $o(X/\log X)$. Each of the two native sets at width $2m$, for $z$ and $z^2$, has size at most $e^{(0.38+o(1))m}$. The logarithms of all nonzero pair norms are polynomial in $n$, even with this growing $B$. Removing their rational prime divisors over all comparisons therefore costs $`e^{(0.76+o(1))m}\mathop{\mathrm{poly}}(n)=o(X/\log X)`$. All remaining primes in the selected family preserve the two sumsets, the far injectivity and both odd orders. This proves sharpness in every sufficiently large dyad. [Degree and odd-order selection](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md#odd-order-and-simultaneous-reduction)

## The continuous dilate inequality gives a sharper lower error

For the same individual prime and lift, an estimate retaining every conjugate is
```math
          mG_p(y)\ \ge\ \sum_{P(\rho)=0}\log(1+|\rho|^m)
                             -\exp[-(1-o(1))m^{3/4}].
```
The error is uniform over the retained marks. In particular the lower error for $`mG_p(y)\ge mH_*`$ decays exponentially in $m^{3/4}$.

Indeed let $U_l$ be the continuous signed word body with digits in $[-1,1]$. The centered fundamental cell for the first $d$ power columns lies in $U_l/2$. The quotient-rounding argument gives an integer representation at cap $B/2$ for every order point in $`((B-\|P\|_1)/2)U_l`$. Cell translations sandwich the native cardinality between
```math
     \left(\frac{B-\|P\|_1-1}{2}\right)^d
             \frac{\mathop{\mathrm{vol}}(U_l)}{\mathop{\mathrm{covol}}(O)}
      \quad\text{and}\quad
     \left(\frac{B+1}{2}\right)^d
             \frac{\mathop{\mathrm{vol}}(U_l)}{\mathop{\mathrm{covol}}(O)},
              \qquad O=\mathbb Z[u].
```
Thus the log ratio of the integer counts differs from the log volume ratio by $`O(d(1+\|P\|_1)/B)`$. The previously proved bounds $d=O(m^{1/4})$, $H=O(\log m)$ and $`\|P\|_1\le 2^d e^H`$ give the stated error. Apply the continuous sum-of-dilates inequality to $U_{2m}=U_m+u^m U_m$. On each real or complex embedding block multiplication by $u^m$ is an orthogonal map times $|\rho|^m$. The volume factor is at least the product of $1+|\rho|^m$ over all conjugates with multiplicity. [Conlon and Lim, continuous sum-of-dilates inequality, Section 3](https://www.its.caltech.edu/~dconlon/algebraic.pdf)

There is also an elementary proof of the weaker volume factor $e^{mH}$. Project onto the expanding coordinates parallel to the other coordinates. The largest section of the centrally symmetric convex body $U_m$ is its central section, by Brunn–Minkowski. The product of this section's volume and the projected volume is at least the volume of $U_m$. Above every point in the projection of $u^m U_m$ the sum contains a translate of the whole central section. The projected volume is expanded by precisely $e^{mH}$. Integration gives the claim.

## What far injectivity determines about the lift

At the retained primes one may also require that $S+xS$ be direct if and only if $u$ is a nonsquare in $\mathbb Q(u)$. The cost of adding this test still fits the same $O(X^{0.81})$ exceptions. When $u$ is a nonsquare the two halves are independent at either square root over $\mathbb Q(u)$. For each listed $P$ add the capped width-$`2m`$ representative lists for the factors of $P(T^2)$, at most doubling their total degrees. Their norms and list lengths meet the same bounds as above. At the marked square root $x$ these lists give exact transfer, since $|S+xS|\le N^2$.

Conversely, if $w^2=u$ in the field, $w$ is integral. Let $`D=|\mathop{\mathrm{disc}}P|`$. Then $Dw$ belongs to $\mathbb Z[u]$, by the integral trace pairing and inversion of its Gram matrix in the power basis. The Vandermonde row bounds give $D\le d^d e^{2dH}$. The first $d$ power columns have inverse coordinate norm at most $\exp(Cd(\log(2d)+H))$, as in the volume estimate. All conjugates of $w$ have modulus at most $e^{H/2}$. Consequently one can write $Dw=V(u)$ with an integer polynomial of degree below $d$ and coefficient height at most $\exp(C'd(\log(2d)+H))$. Both this height and $D$ are less than $B$ and $p$ for large retained primes. Reduction gives $V(y)=\pm D x$, since $V(y)^2=D^2 y$. The nonzero $D$ and $V(y)$ both belong to $S-S$, contradicting directness.

## A lower expansion bound without assuming the conjecture

The digit cap can be chosen as $B=2\lceil\exp(m/F(m))/2\rceil$ for any prescribed function $F(m)\to\infty$ with $F(m)\le m^{1/4}$. All preceding arguments still apply: $\log B\ge m^{3/4}$, the inverse has $d\le0.20F(m)$, and in the realization $q$ is asymptotic to $(0.19-H)F(m)/d$ for the fixed seed. In particular the same fixed-power test is equivalent to the gap with this cap. Unconditionally, for an absolute $c>0$, every eligible retained mark satisfies
```math
 |S+y^m S|\ge |S|^{1+c(\log\log(e^e+F(m))/\log(e^e+F(m)))^3}.
```
Apply Dobrowolski to the recovered unit, using finiteness in bounded degree, and the one-sided volume bound. Thus the available expansion exponent can decay arbitrarily slowly by prescribing the cap. A positive exponent independent of $m$ on a schedule with $F(m)\to\infty$ remains open. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

For a fixed integer $F$ and the cap $2\lceil e^{m/F}/2\rceil$, all retained eligible sources have $d\le0.20F$ and $H\le0.20+o(1)$ by the measurement formulas. Hence the possible limits of $(m^{-1}\log|S|,G_p(y))$ lie in the finite list $(d/F+H,H)$ from nonsquare units of those bounded degrees and measures. For each entry with $0.18<d/F+H<0.20$, the corresponding pair is realized on a positive proportion of primes in every large dyad. For this converse use the fixed seed $u$ and its ordinary quadratic extension only. The fixed-source volume formula, odd-order reductions and comparison-norm sieve apply directly, without a further radical. The strict inequalities avoid any assertion about realization at a boundary of the size window.

## Repeating the original set arbitrarily slowly

For the critical expansion statement alone, **any prescribed integer cap** $B=B(m)\to\infty$ with $\log B=o(m)$ works. For example $B=\lceil\log\log(m+3)\rceil$ suffices. The same dyadic sieve gives an exact native model at widths $m,2m$, with the same exception bound. For the upper examples, $q\sim(0.19-H)m/(d\log B)\to\infty$ while the seed coordinate widths $m/q\to\infty$. Their fixed-source log-volume errors are $O_u(\log(2+m/q))$ per coordinate, so their total is $o(m)$ even for very slow caps. For odd $B$ sandwich the native counts between the two neighboring even caps. The degree rounding and the exponentially small one-sided error above concern the larger prescribed cap.

For the lower bound with an arbitrary cap use a periodic correction at the native source. For $1\le c<B$ and every $m$,
```math
       \frac1m\log\frac{|B A_{2m}(u)|}{|B A_m(u)|}
             \ge h_c(u)+\log\!\left(1-\frac{c}{B+1}\right).
```
Here are the steps. Put $v=u^m$ and take $k\to\infty$ along multiples for which all unit-circle conjugates of $v^k$ tend to one. The signed cyclic map on $O^k$ has outputs $s_i-vs_{i+1}$ and last output $s_k+vs_1$. Its cokernel is $O/(1+v^k)O$, by eliminating successive coordinates, and its kernel is zero. In that quotient the image of $c A_{mk}$ has at least $`|c A_{mk}|/\mathop{\mathrm{poly}}_{u,c,m}(k)`$ elements. Indeed two representatives in the same class differ by $(1+v^k)w$ for an order point $w$ whose conjugates are $O_{u,c,m}(k)$, by the geometric series estimate and the choice at neutral places. For each class split a representative into $k$ consecutive digit blocks. The quotient map sends the blocks $r_i$ to $\sum_{i=1}^k v^{i-1}r_i$ modulo $1+v^k$. Add this vector to the signed cyclic image of $((B-c)A_m)^k$. The resulting classes are disjoint and lie, up to fixed translations, in $(B A_{2m})^k$. Each coordinate's digit cap goes from $B$ to $B-c$ at cost at most the factor $(B+1)/(B-c+1)$ in cardinality. For one coordinate this follows by decomposing the remaining word values into cosets of the digit step: adjoining a growing integer interval gives a nonincreasing sequence of cardinality increments, by counting gaps on each line. Apply successively to the $m$ coordinates and take $`k`$th roots. [Periodic correction argument](periodic-corrections-bound-the-expansion-of-an-ordinary-block.md)

In fact the resulting lower error can be made relative to $H$ independently of the degree and width. At the selected marks the digit partition and the binary Gaussian bound give $(1-e^{-2H})/2\le0.20$, so $H<1/2$. For any such $H>0$ choose a power $t$ of two with $H'=\log M(u^t)\in[1/4,1/2]$. Under squaring the log measure stays fixed or doubles, and degree can drop only finitely many times. Put $e=[\mathbb Q(u):\mathbb Q(u^t)]$, so $e/t=H/H'$. In the preceding correction reserve only the first $e$ residue classes modulo $t$, taking $k$ through multiples of $t$. Their values are independent over $\mathbb Q(u^t)$, and exactly $emk/t$ positions pay the cap reduction cost. This proves
```math
      G_p(y)\ge\frac{H}{H'}\left[h_c(u^t)+\log(1-c/(B+1))\right].
```
Choose an even $c$ of order $\log B$ with a sufficiently large constant. The explicit digit bound at $H'$ gives $h_c(u^t)\ge H'-O(B^{-2})$, so $G_p(y)\ge(1-O(\log(B)/B))H$ uniformly. This proves the asserted generalization of the critical expansion test. [Finite-alphabet atom bound](the-critical-rate-for-two-dilates-and-a-fixed-digit-alphabet.md#explicit-truncation-and-mesh-errors)

## An explicit increment for the ordinary bits

Even when $B=1$, for every nontorsion unit $u$ and every $m\ge1$,
```math
       \log\frac{|A_{2m}(u)|}{|A_m(u)|}
                  \ge \frac m5\min(\log M(u),\log2).
```
At retained primes this applies to the original binary sets at every mark with $|A_m(y)|\le e^{0.20m}$, using the exact partition sieve with $B=1$. This estimate is a lower bound for the growth upon adjoining the next block, even if the first block already has many distinct values.

Write $H=\log M(u)$. For $H<\log2$ choose a dyadic power $t$ so $H'=\log M(u^t)\in[\log2,2\log2]$, with $e=[\mathbb Q(u):\mathbb Q(u^t)]$ and $e/t=H/H'$. Take $t=e=1$ for $H\ge\log2$. In the cyclic quotient proof above, take independent fair correction bits on the first $e$ residue classes modulo $t$ across the $mk$ sites, with $t\mid k$. Write $l=emk/t$ for the number of active correction sites. By independence of the $e$ lanes over $\mathbb Q(u^t)$ and the binary maximum-atom estimate, each native correction endpoint has probability at most $e^{-l I(H')}$, where
```math
         I(v)=b\mathop{\mathrm{arctanh}}(b)-v,\qquad b=\sqrt{1-e^{-2v}}.
```
Thus every quotient class has probability at most $`\mathop{\mathrm{poly}}_{u,t,m}(k)e^{-lI(H')}`$ on the same recurrence subsequence. If a realized mask has weight $w$, require the corresponding base digits to be zero at its occupied sites. The remaining allowed base inputs have at least $|A_m|^k2^{-w}$ possibilities, since each deleted site costs at most a factor two. In each quotient class take the representative of highest weight factor $2^{-w}$. The sum of these factors over classes is at least their expected value divided by the maximum class probability. The expected factor is $(3/4)^l$. The disjoint translated images now yield the lower growth rate $(e/t)(I(H')-\log(4/3))$ after taking limits.

On $[\log2,2\log2]$ one has $I(v)-\log(4/3)\ge v/5$. Indeed $I$ is concave and the first three terms $b^2/2+b^4/12+b^6/30$ of its positive series give the inequality at both endpoints. For $H\ge\log2$, monotonicity gives $I(H)-\log(4/3)\ge(\log2)/5$. This proves the claim. [Binary maximum-atom bound and concavity](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Finite checks of the periodic injection](verify_periodic_block_injection.py)
