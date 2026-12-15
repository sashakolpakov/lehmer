# Volume and prefix packing for separated conjugates near the unit circle

Let $x$ be an algebraic unit of degree $d\ge4$. Select $`r\in\{1,2\}`$ noncontracting conjugates, closed under complex conjugation, with monic real polynomial $f_s$ and product of moduli $V$. Suppose their moduli are at most $2$. Select a further $k\ge2$ conjugates $g_i$ in distinct nonreal conjugate pairs, counting both members so that the real dimension is $k$. Assume

~~~math
 \min_i|f_s(g_i)|\ge a>0,\qquad
 0\le \log |g_i|\le h,\qquad
 \mathop{\mathrm{dist}}(\arg g_i,\arg g_j)\ge\Delta>0\quad(i\ne j),
~~~

where angular distance is circular and measured in radians. Write $M=\lceil20\pi/\Delta\rceil$. Suppose $M\le d$ and $Mh\le1/8$. Thus spacing comparable to $1/L$ and radial width $O(1/d)$ qualify whenever $L=o(d)$ or $L/d$ is sufficiently small relative to the spacing and radial constants.

Assume that a real polynomial $Q=1+\sum_{i=1}^P q_i z^i$ is divisible by all the normalized factors $1-gz$ for the selected roots, including the strong ones, and put $\delta=2-\sum_{i=1}^P|q_i|>0$. For a universal $c>0$, writing $D=d+P+2$ and $Y_n(x)$ for the number of binary sums on the first $n$ powers, we have

~~~math
 Y_n(x)\ \ge
 \ \left(\frac{6}{V^5}\right)^d V^n\, V^{-1}
 \left(\frac{c\delta}{D^r}\right)^r
 \left(\frac{c\,a\delta\,n}{D\sqrt{Mk}}\right)^k
 \qquad(n>18d).
~~~

In particular if $a,\delta$ have absolute positive lower bounds, $k\le C M$ by angular spacing and $P$ is at most a fixed power of $d$, the last two factors cost at most $\exp(O((k+1)\log d))$ relative to $(n/M)^k$. The constant in the estimate is uniform through coalescence of the strong roots. For algebraic conjugates the selected roots themselves are distinct.

## A real coefficient block controlling the weak coordinates

Set $w_i=1/g_i$, and let $U_{ij}=w_i^j$ for $0\le j\le2M-2$. The Hermitian Gram matrix $`UU^*`$ dominates its column-weighted version $G$, using the weights

~~~math
 a_j=M^{-1}\#\{(u,v):0\le u,v\lt M,\ u+v=j\}\in[0,1].
~~~

Its entries are $G_{il}=M^{-1}(\sum_{j=0}^{M-1}(w_i\bar w_l)^j)^2$. Every diagonal entry is at least $Me^{-4Mh}>M/2$. For $i\ne l$ put $\theta=\mathop{\mathrm{dist}}(\arg w_i,\arg w_l)$. Since $|w_i\bar w_l|\ge e^{-2h}>1/2$, the identity $|1-\rho e^{i\theta}|^2=(1-\rho)^2+4\rho\sin^2(\theta/2)$ and the geometric sum give $|G_{il}|\le2\pi^2/(M\theta^2)$. On each side of a fixed angle the $`j`$th point at circular distance at most $\pi$ is at distance at least $j\Delta$. The off-diagonal sum in each row is consequently at most $2\pi^4/(3M\Delta^2)<M/4$. Thus $`UU^*\succeq(M/4)I`$.

Use one complex embedding per weak pair and its real and imaginary parts as Euclidean coordinates. A vector $y\in\mathbb R^k$ lifts to a conjugation-symmetric vector on all $k$ rows with complex Euclidean norm $`\sqrt{2}\|y\|_2`$. To represent $y$ as the weak values of

~~~math
                 f_s(T)\sum_{j=0}^{2M-2}c_j T^{2M-2-j},
~~~

divide the lifted entries by $f_s(g_i)g_i^{2M-2}$ and solve using $U$. The singular-value bound gives a solution with norm at most $`2\sqrt2\|y\|_2/(a\sqrt M)`$. Averaging it with its coefficientwise complex conjugate preserves its image and makes the coefficients real. The coefficients of the displayed polynomial are bounded by $`\|f_s\|_1\max_j|c_j|`$, with $`\|f_s\|_1\le3^r\le9`$. Its strong projection is zero. Hence one block of $2M-1+r$ sites with real inputs bounded by $\delta$ contains a weak Euclidean ball of radius $`c\,a\delta\sqrt M`$ in this zero-strong-projection space. Shifting the block through any nonnegative number of sites preserves this radius since all $|g_i|\ge1$.

## Volume of the continuous suffix

Use $\ell=5d$ prefix sites and $N=n-\ell$ suffix sites, numbering powers from zero in the suffix. Reserve its last $r$ sites. The earlier suffix contains at least $cN/M$ disjoint full blocks as above. Indeed $M\le d$, $r\le2$, and $N>13d$. Their weak balls add, giving a weak ball of radius $c a\delta n/\sqrt M$. It contains a cube of side $2c a\delta n/\sqrt{Mk}$ in the real weak coordinates.

For the strong coordinates work modulo $f_s$ in the inverse basis $1,T^{-1},\ldots,T^{1-r}$. Let $A_s$ be multiplication by $T$. In this basis the final $r$ sites, with independently chosen inputs of magnitude at most $\delta$, project onto a parallelepiped of volume $(2\delta)^r V^{N-1}$. Indeed their directions are $A_s^{N-1}$ applied to the inverse basis in reverse order. For each point of that parallelepiped a choice of final coefficients gives a lift. The weak fiber above it contains a translate of the entire earlier cube. Fubini's theorem multiplies the strong volume by the weak cube volume. This avoids any Vandermonde determinant involving the separation of a growing list of roots.

## Rounding and excluding prefix differences

Apply the real one-bit feedback rule with filter $Q$ to each continuous suffix, taking the sites from high to low. Every rounding state has magnitude at most one. In each weak coordinate the final error is bounded by $2P$. Indeed the inverse-power form of the boundary error only involves terms $q_i g^{-(i-l)}$ with $0\le l<i\le P$, so its magnitude is at most $\sum_i i|q_i|\le2P$. The same identity in the strong inverse basis gives an error of maximum norm at most $2^{r+1}\binom{P+r}{r}$. [One-bit rule and inverse basis error](uniform-binary-rounding-and-volume-for-companion-blocks.md#a-polynomial-cost-at-every-filter-length-for-exterior-roots)

The $5d$ prefix sites supply at least $6^d$ distinct full-field endpoints, with the same count for signed and binary digits. After dividing by $x^\ell$, a signed prefix difference has weak coordinates of modulus at most $2\ell$ and strong maximum norm at most $2^{r+1}\binom{\ell+r}{r}$. The strong estimate sums $`\|A_s^{-j}1\|_\infty\le2^r\binom{j+r-1}{r-1}`$ for $1\le j\le\ell$. [Independent sublists of the first power bases](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight)

Let $K$ be the product box of these prefix bounds in the strong coordinates and in the real and imaginary weak coordinates. Choose a maximal set of projected signed suffix endpoints with all nonzero pairwise differences outside $K$, and use one word per selected point. Every projected endpoint lies in some selected translate of $K$. Adding the rounding errors, the continuous suffix is covered by as many product boxes, with strong side lengths at most $C D^r$ and weak side lengths at most $C D$. Dividing its volume by the box volume gives the number of selected suffixes. All can follow every selected prefix. Two different suffixes have a normalized difference outside $K$, and fixing a suffix preserves the distinct prefix values in the full number field. Multiplying by $6^d$ and using $N=n-5d$ proves the estimate.

## Keeping the radial growth of every weak pair

Put $b=2M-1+r$, $t=\lfloor(n-5d-r)/b\rfloor$ and $W=\prod_{i=1}^k|g_i|$, counting both members of each pair. Under the same hypotheses, at every $n>18d$ the stronger bound is

~~~math
 Y_n(x)\ge 6^d V^{n-5d-1}
 \left(\frac{c\delta}{D^r}\right)^r
 \left(\frac{c a\delta\sqrt M}{D\sqrt k}\right)^k
 \prod_{i=1}^k\left(\sum_{j=0}^{t-1}|g_i|^{bj}\right).
~~~

Indeed the Euclidean ball from one block contains a Cartesian product of $k/2$ complex disks of radius $c a\delta\sqrt{M/k}$. A shift through $bj$ sites rotates and scales the disk for each pair by its own conjugate power. The Minkowski sum of these products is the product of the summed disks. Their areas contribute a factor equal to the square of the geometric sum for each pair, exactly the displayed product over all $k$ roots. The strong projection and the packing box are the same as above.

At finite width the arithmetic–geometric mean inequality gives $`\sum_{j<t}|g_i|^{bj}\ge t\,|g_i|^{b(t-1)/2}`$. As $t\ge c n/M$, the lower bound in the opening theorem can therefore be multiplied by $W^{b(t-1)/2}$ after adjusting the universal constant $c$. It keeps the entire power $n^k$ alongside this half-power of the weak expansion.

Alternatively, retaining only the last term of every geometric sum gives $W^{b(t-1)}$. Since $b(t-1)\ge n-5d-r-2b$, this gives $Y_n(x)\ge c_x(VW)^n$ for all $n>18d$, with $c_x>0$ fixed once the selected list and filter are fixed. For any integer $n\ge1$, concatenation gives $Y_n(x)^v\ge Y_{vn}(x)$. Taking $`v`$th roots and sending $v$ to infinity yields

~~~math
                         Y_n(x)\ge (VW)^n
                         \qquad(n\ge1).
~~~
