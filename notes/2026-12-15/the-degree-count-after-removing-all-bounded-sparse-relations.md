# The degree count after removing all bounded sparse relations

Fix a rational $1<\lambda<2$, integers $r\ge2$, $B\ge1$, and write $s=\log\lambda$. In the determinant or ordinary subset-sum degree series, omit any irreducible polynomial dividing a nonzero integer polynomial with at most $r$ nonzero coefficients of magnitude at most $B$, of any degree. Apply the original weights and cap to the remaining polynomials. Write $a_N'$ for the resulting coefficients, $S'(Y)=\sum_{N\le Y}a_N'$ and $D'(t)$ for the lower natural density of the degrees with $a_N'\ge t$. **Either estimate below for the smaller series suffices for a positive measure gap.**

~~~math
       S'(Y)=O(Y^{5/4}),\qquad
       C'=\sup_{t=1,2,\ldots}\sqrt t\,D'(t)<\infty .
~~~

Both estimates are open for unrestricted input degrees. With $r=6,B=2$ the omission removes every factor of every plastic host $T^j(T^3-T-1)\pm(1-T^2-T^3)$, its signed power substitutions, and all their factors. This removes the family which fills the cap in every large even degree above the plastic constant. At $\lambda=59/50$ it also removes the known degree-ten contribution and every one of its substitutions. In fact, for the degree-ten polynomial $L$ of Lehmer's number,

~~~math
             (T-1)L=T^{11}-T^9-T^8+T^3+T^2-1 .
~~~

At $59/50$ the following entire family contributes zero to both filtered coefficient sequences in every degree. Take all irreducible substitutions $P(\pm T^k)$, where $P$ is any noncyclotomic irreducible factor of a Pisot shift of order at least three. Indeed the exhaustive measure calculation below $61/50$ shows that the only base $P$ in this family below $59/50$ is $L$. Every other base has a real exterior root $u\ge59/50$. If $u\le2$ the gaps of the sorted real binary sums are at most one and $K_m(u)\ge u^m$. For $u>2$ all $2^m$ sums differ. Thus these bases fail both strict tests, using $R_m(P)\ge M(P)^2$ for the Gram test. The independent residue classes of an irreducible substitution give the same lower exponential bound for its binary sums, and substitution preserves the measure. Signs do not affect cardinality. The only remaining base $L$ is removed by the six-term identity above. [Complete Pisot-shift enumeration and real binary bound](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

This filter is effective in each degree. For an input of degree $N$ and log measure $H>0$, any inclusion-minimal sparse vanishing sum has span at most $(r-1)N\log(rB)/H$ after a common shift. This follows by taking the norm across each consecutive gap. Thus divisibility can be tested with a bounded number of exact polynomial divisions, using any certified positive lower bound for $H$. The interval of exponents to search depends on $N$. [Sparse-multiple test and gap estimate](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md) · [Why the original coefficients saturate](which-thresholds-saturate-the-degree-count-for-ordinary-subset-sums.md)

## How many powers survive

Given a nontorsion unit, choose a unit $\alpha$ with no larger measure of least possible degree $d$, then of least log measure $h$ at that degree. All powers retain this degree. For every $j\ge1$, the two minimal polynomials of $\pm\alpha^j$ have compressed degree $d$ (their positive exponents have gcd one), are distinct, and their substitutions in $T^k$ are irreducible for $(k,j)=1$. Different $j$ give different measures. Whenever an irreducible substitution is taken, the sparse filter accepts the substitution exactly when it accepts the base. Indeed, for $z^k=u$ of relative degree $k$, the powers $1,z,\ldots,z^{k-1}$ are independent over $\mathbb Q(u)$. A sparse relation at $z$ splits into residue classes of exponents, and each occupied class gives a nonzero sparse polynomial vanishing at $u$. A sparse relation at $u$ lifts by substitution. Signs preserve the filter. [Proof for the minimal representative and its substitutions](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

Put $H_0=\log(B\sqrt r)$ and $A=r(2B)^r(8r)^{12r^5}$. There are at most $A$ normalized minimal sparse relations of this kind at $\alpha$. This is the nondegenerate unit equation bound applied to the ordered exponents after the least exponent has been set to zero. For the gcd $g$ of the positive exponents in any such relation, $gh=\log M(\alpha^g)\le H_0$ by Parseval. A power $\alpha^j$ fails the filter only when $j$ divides at least one of these gcds. Each positive integer $g$ has at most $2\sqrt g$ divisors, so the number of excluded positive $j$ is at most $2A\sqrt{H_0/h}$. [Normalized relations and explicit constants](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#moving-to-the-kept-list-without-changing-the-degree) · [Amoroso and Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056)

Take $J=\lfloor s/(2h)\rfloor$. For $J\ge1$ we have $1/h<4J/s$. Thus at most $4A\sqrt{H_0J/s}$ of the first $J$ powers fail. Write $G$ for the surviving indices. As soon as $J\ge256 A^2H_0/s$, the excluded indices number at most $J/4$. Since $\sum_{j\le J}\varphi(j)/j\ge J/2$ and each term is at most one, it follows that

~~~math
                \sum_{j\in G}\frac{\varphi(j)}j\ge J/4 .
~~~

The first lower estimate follows by averaging $1-\varphi(j)/j\le\sum_{\ell\mid j,\ \ell\ {\rm prime}}1/\ell$ and using $\sum_{\ell\ {\rm prime}}\ell^{-2}<1/2$. Every retained index satisfies $jh\le s/2$.

## Two bounds that would close the filtered count

For the density estimate, take $k$ uniformly modulo $\mathrm{lcm}(1,\ldots,J)$ and put $`Z(k)=\#\{j\in G:(j,k)=1\}`$. At all sufficiently large degrees $N=dk$, the substitutions for these indices pass the finite Gram or ordinary binary test, and the cap accommodates their combined weight. Hence $D'(2d^2m)\ge\Pr(Z\ge m)/d$ for $1\le m\le J$. Summing $\Pr(Z\ge m)\le C'/\sqrt{2m}$ gives $J/4\le\mathbb EZ\le C'\sqrt{2J}$, so $J\le32(C')^2$. In particular, a proved upper bound $C'\le C$ gives a lower bound in every degree. With

~~~math
       J_* = 1+\left\lceil\max(1,256A^2H_0/s,32 C^2)\right\rceil
       \qquad\text{one has}\qquad M(\alpha)>\lambda^{1/(2J_*)}
~~~

for every nontorsion unit, since $`h\le s/(2J_*)`$ would force $`J\ge J_*`$. The independent-prime probability formula for $D'(t)$ also holds for the filtered coefficients. Its proof uses closure under irreducible substitutions by integers with sufficiently large prime factors, which the residue-class argument above preserves. [Threshold densities and prime valuations](a-fixed-threshold-density-for-the-degree-coefficients.md)

For the cumulative estimate put $X=d^4J^2$ and $K=X/d$. For $K\le k<2K$ both tests pass for the indicated coprime substitutions once $J\ge8\lambda/(\lambda-1)$. Indeed their base has log measure at most $s/2$ and the common finite-width error is at most $3/J$. The cap is at least $2d^2J$ throughout this block. For each $j\in G$ there are at least $K\varphi(j)/j-j$ eligible values of $k$, by counting complete periods. Summing gives at least $KJ/4-J^2\ge KJ/8$ pairs since $K=d^3J^2$ and $d\ge2$. Each contributes $2d^2$ of weight. Therefore

~~~math
              S'(2X)\ge d^2KJ/4=X^{5/4}\sqrt J/4.
~~~

If $S'(Y)\le C Y^{5/4}$ for $Y\ge Y_0$, every such witness with $2X\ge Y_0$ must satisfy $J\le 16\cdot2^{5/2}C^2$. Choosing an integer $`J_*`$ larger than this quantity, $256A^2H_0/s$, $8\lambda/(\lambda-1)$, and $\sqrt{Y_0}$ again gives $`M>\lambda^{1/(2J_*)}`$. Thus the deletion of all the specified sparse multiples preserves the ability to detect arbitrarily small measures, even though it removes an infinite family that saturates the original coefficients. [Finite-width errors and cap at this scale](a-quarter-power-bound-for-the-abel-mean-would-cut-off-the-degree-tail.md#one-low-measure-unit-forces-a-large-mean-at-a-specified-radius)
