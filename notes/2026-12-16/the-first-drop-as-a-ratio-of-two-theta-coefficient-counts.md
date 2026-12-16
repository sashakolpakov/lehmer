# The first Graeffe drop as a ratio of theta coefficient counts

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $b=\lfloor\log_2 n\rfloor$, $L=b^2$, and $Q=L(L+1)/2$. For $x\in\mathbb F_p^\times$ write $Y_k(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{k-1}$. Use only pairs with $\operatorname{ord}_p(x)\ge n$ and $Y_b(x)\le e^{b/4}$. For $t>0$ put
~~~math
 D(t)=\left\{\xi\in\mathbb F_p:
   \sum_{i=0}^{b-1}\|\xi x^i/p\|_{\mathbb R/\mathbb Z}^2\le t^2\right\},
 \qquad \rho=p^{-1/(10b)} .
~~~
In the distance to the nearest integer, take any integer representative of the residue. Define the finite Euler product and the count ratio by
~~~math
 E_L(T)=\prod_{j=1}^L(1-T^j),\qquad
 Z(u)=\frac{|D(\rho^2)|}{|D(\rho^2)\cap uD(\rho)|}.
~~~
Both counts include zero. Use either $u=E_L(x)$ or $u=E_L(x)/(b!)^{b^5}$ in $\mathbb F_p$. They are nonzero for all sufficiently large $p$.

**For either prescribed dilation,**
~~~math
 \liminf_{\substack{p\to\infty,\ \operatorname{ord}_p(x)\ge n\\
                         Y_b(x)\le e^{b/4}}}
        \frac{\ln Z(u)}{Q}
       =\inf_{\alpha}\ln M(\alpha),                                      \tag{1}
~~~
where the infimum ranges over nontorsion algebraic units. The ratio can also be read from two one-variable theta series in the same genus, by (7) below. The same equality holds after restricting $p$ to any set of primes of natural density one among the primes. The left side uses only the two counts in the given prime cycle. In particular the degree-ten benchmark $\tau=1.1762808\ldots$ wins at every dyadic width $64\cdot2^j$ exactly when the left side is at least $\ln\tau$. A positive lower bound on the left side suffices for a uniform positive gap. Both bounds remain open. [Benchmark comparison and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## The modular generating functions

Write $v_b=(1,x,\ldots,x^{b-1})$ modulo $p$. For $a\in(\mathbb Z/p)^b$ put
~~~math
 \theta_a(z)=\sum_{k\in\mathbb Z^b,\ k\equiv a\ (p)}
                       e^{2\pi iz\|k\|_2^2},\qquad
 T(z)=\sum_{\xi\in\mathbb F_p}\theta_{\xi v_b}(z),\qquad
 T_u(z,w)=\sum_{\xi\in\mathbb F_p}
        \theta_{\xi v_b}(z)\theta_{u^{-1}\xi v_b}(w).
~~~
These are linear combinations of components of the theta vector of the even lattice $p\mathbb Z^b$ with quadratic form $k\mapsto\|k\|_2^2$, and of its tensor square in two independent variables. Each component is a holomorphic modular form on a common congruence subgroup with the appropriate weight-$b/2$ multiplier. This follows from the lattice-coset theta transformation law. Since $\rho<1/2$, each admitted residue has exactly one lattice representative in the indicated ball. The numerator of $Z$ sums coefficients of $T$ through $p^2\rho^4$. Its denominator sums coefficients of $T_u$ in the rectangle with bounds $p^2\rho^4$ and $p^2\rho^2$. All coefficients in these two sums are nonnegative. The weight and level vary with the input. [Lattice coset modularity, Proposition 2.3](https://link.springer.com/article/10.1007/s00029-025-01110-0)

## What a short binary collision supplies

Write $g=n^{-1}\ln Y_n(x)$. Since $Y_b<2^b$, two words yield a nonzero signed polynomial of degree below $b$ vanishing at $x$. Removing initial zeros and changing its sign gives a monic polynomial with constant term of absolute value one. A monic irreducible factor $P$ vanishes at $x$ modulo $p$. It defines a unit $\alpha$ of degree $d<b$ and $H=\ln M(P)\le\tfrac12\ln b$, by multiplicativity of measure and the coefficient two-norm bound. A cyclotomic factor of order $j$ would require $n\le j\le2\varphi(j)^2=2d^2$, impossible for large $p$. Here $\varphi(j)^2\ge j/2$ follows prime power by prime power.

For any signed difference $F$ of length $k$ the resultant, if nonzero, has absolute value at most $k^d e^{kH}$. At $k=b$ this is below $p$, so precisely the same binary words coincide at $x$ and at $\alpha$. The native upper bound $e^{-k I(H)}$ on the mass of each binary sum gives $I(H)\le1/4$, where
~~~math
 v=\sqrt{1-e^{-2H}},\qquad
 I(H)=\tfrac12((1+v)\ln(1+v)+(1-v)\ln(1-v))\ge v^2/2 .
~~~
Consequently $H\le(\ln2)/2$. Now also $d\ln n+nH<\ln p$, so the equality of partitions holds at $k=n$. In the conjugate embeddings all sums have absolute value at most $n\max(1,|\alpha_i|)^{n-1}$. Cover the real intervals and complex disks by boxes of diameter strictly below one. Two distinct algebraic integers cannot occupy all the same boxes, since their nonzero difference has absolute norm at least one. Counting boxes, using one disk per complex pair, gives
~~~math
 I(H)\le g\le H+d\ln(6n)/n .                                             \tag{2}
~~~
In particular along any of these inputs with $g\to0$ one has $g/H\to1$. Here $I(H)/H\to1$ at zero and $H\gg (\ln(3b))^{-3}$ uniformly by the degree-height bound. [Binary fiber estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110)

## Recovering an integer from the counts

Use the integer companion matrix $C$ with superdiagonal ones and the recurrence in its last row, so $Cv_d=xv_d\bmod p$. Work in $\mathbb R^d$ with
~~~math
 \Gamma=\mathbb Z^d+\mathbb Z v_d/p,\qquad
 Wy=(e_1^\mathsf{T} C^i y)_{0\le i<b},\qquad K=\{y:\|Wy\|_2\le1\}.
~~~
Take integral representatives in $v_d$. The first $d$ rows of $W$ are the identity. The coefficient bound $\|P\|_1\le2^d e^H$ gives $\|C\|\le e^{O(b)}$ and $\|W\|\le e^{O(b^2)}$. Thus $K$ lies in the unit ball and contains a ball of radius $e^{-O(b^2)}$. For $t=\rho,\rho^2$, the frequencies in $D(t)$ correspond exactly to the points of $\Gamma\cap tK$. Indeed the centered $b$ phases satisfy the recurrence integrally modulo one. Each recurrence sum has absolute value at most $t\|P\|_1<1$ and hence vanishes. Conversely a point of the indicated body gives those centered phases via $W$.

The covering radius $\Delta$ of $\Gamma$ is at most $d^{5/2}e^H p^{-1/d}$. A nonzero vector in $\Gamma^*$ gives an integer polynomial of degree below $d$ vanishing at $x$ modulo $p$. Its nonzero resultant with $P$ has magnitude at least $p$ and at most $(\sqrt d\,\|c\|_2)^d e^{dH}$. Apply Euclidean transference $\lambda_d(\Gamma)\lambda_1(\Gamma^*)\le d$, then use the centered parallelepiped of $d$ independent short vectors. In particular $\Delta\le\rho^9$ uniformly for large $p$. [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

Let $A=E_L(C)$ and $B=|\det A|$. The determinant is nonzero since $\alpha$ is nontorsion. In the torus $\mathbb R^d/\mathbb Z^d$, the kernel $G$ of $A$ has size $B$ and is annihilated by $B$. The matrix preserves $\Gamma$, and on $\Gamma/\mathbb Z^d$ it acts as the residue $E_L(x)$. The product defining $A$ gives $\ln^+\|A\|=O(b^5)$, and its adjugate gives $\ln^+\|A^{-1}\|=O(b^6)$. Also
~~~math
 B=\prod_{j\le L}|\operatorname{Res}(P,T^j-1)|
       \le 2^{dL}e^{HQ},\qquad \ln B=O(b^4).                              \tag{3}
~~~
Take $m=1$ or $m=(b!)^{b^5}$ and use $u=E_L(x)/m$. Changing variables in the denominator of $Z$ counts pairs of conditions on one torus point $y\in\Gamma/\mathbb Z^d$: $Ay\in\rho^2K\bmod\mathbb Z^d$ and $my\in\rho K\bmod\mathbb Z^d$. The first inverse image is the disjoint union of translates of $A^{-1}\rho^2K$ centered at $t\in G$. If $mt=0$, the whole translate passes the second condition since $m\|W\|\|A^{-1}\|\rho^2<\rho$. If $mt\ne0$, its distance to $\mathbb Z^d$ is at least $1/B$. The translate misses $\rho K$ after multiplication by $m$, since $m\|A^{-1}\|\rho^2+\rho<1/B$. These inequalities follow from $\ln m=O(b^6\ln b)$ and $|\ln\rho|\gg2^b/b$.

Each translated ellipsoid lifts injectively to the torus and has inradius at least $\rho^2/(\|A\|\|W\|)$. For a convex body of inradius $s>\Delta$, the lattice count times the covolume lies between its volume times $(1-\Delta/s)^d$ and its volume times $(1+\Delta/s)^d$, by tiling with Voronoi cells. This estimate is uniform over translates. Applying it to the $|G[m]|$ admitted ellipsoids and to the numerator, and using (3), gives
~~~math
 Z(E_L(x)/m)=\frac{B}{|G[m]|}(1+O(\rho^4)),\qquad
 \operatorname{round}(Z(E_L(x)/m))=\frac{B}{|G[m]|}.                    \tag{4}
~~~
For $m=1$ this reads the entire integer $B$. For the factorial choice, $m$ kills the entire primary component of $G$ at each prime $\ell\le b$, since $v_\ell(m)\ge b^5>\log_2 B$. It is coprime to every larger prime. The rounded value in (4) is therefore exactly the factor of $B$ supported on primes greater than $b$.

## Which prime factors carry the logarithmic growth

Put $U_j=|\operatorname{Res}(P,\Phi_j)|$, so $B=\prod_{j\le L}U_j^{\lfloor L/j\rfloor}$. The uniform estimate for squarefree products gives, for every $I\subseteq[1,L]$,
~~~math
 \sum_{j\in I}\lfloor L/j\rfloor\big(\ln U_j-\varphi(j)H\big)
       \le O\big(L\sqrt d\,\ln^2(3b)\big).                              \tag{5}
~~~
Indeed for a prefix ending at $v$ the unweighted error is bounded above by $O(v\sqrt d\,\ln(3d(L+1)))$ since the total totient in the prefix is at most $v^2$. Layering the floor weights, or summing by parts, costs at most $L(1+\ln L)$ in place of $v$. Off a common set of at most $d/2+2$ orders, (5) holds also for the negative of the error. Each missing reference term costs at most $LH$, and $\sum_{j\le L}\lfloor L/j\rfloor\varphi(j)=Q$. Applying the lower bound off the exceptional set and the upper bound everywhere gives $\ln B=QH+O(dLH+L\sqrt d\ln^2(3b))$. [Squarefree product estimate, equation (4)](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

A prime $\ell\le b$ can divide $U_j$ only when some root of $P\bmod\ell$ has order $r$ and $j=r\ell^a$ for an integer $a\ge0$. Thus this prime hits at most $d(1+\ln L/\ln\ell)$ orders. The union for all $\ell\le b$ has size $O(db/\ln b)$, by splitting the prime sum at $\sqrt b$ and using $\pi(b)\ll b/\ln b$. Even removal of the whole $U_j$ at every such order costs at most $O(HLdb/\ln b+L\sqrt d\ln^2(3b))$ by (5). With $d<b$, $L=b^2$ and the degree-height bound, (4) now yields uniformly
~~~math
 \frac{\ln Z(E_L(x))}{Q}=H(1+O(1/b)),\qquad
 \frac{\ln Z(E_L(x)/(b!)^{b^5})}{Q}=H(1+O(1/\ln b)).                   \tag{6}
~~~
In particular either ratio of coefficient counts has normalized logarithm asymptotic to the ordinary binary exponent $g$ whenever $g\to0$ on the filtered inputs. [Prime divisors at the shorter degree-length window](the-large-prime-part-of-the-product-of-the-first-cyclic-resultants.md)

## Two ordinary theta series with the same Eisenstein part

There is a one-variable version on two positive definite lattices in the same genus. In particular the two generating functions have identical Eisenstein parts. Take the least integer $N\ge\rho^{-2}$ with $N+u^{-2}\ne0\bmod p$. For large $p$ this uses one of the first two integers and $0<N<p-1$. Set $J=p^2+1$ and $T_0=\lfloor p^2\rho^2\rfloor$. For $s=1,u$, use the lattice
~~~math
 \Lambda_s=\{(a,c)\in\mathbb Z^{2b}:\ (a,c)\equiv
            (\xi v_b,s^{-1}\xi v_b)\pmod p\text{ for some }\xi\},
 \qquad q_N(a,c)=N\|a\|_2^2+\|c\|_2^2 .
~~~
Write $h_s=(N+s^{-2})\sum_{i<b}x^{2i}$. This is nonzero since $\operatorname{ord}_p x>2b$ and both $N+1$ and $N+u^{-2}$ are nonzero modulo $p$. Choose $w_s\in\mathbb F_p^2$ of squared length $h_s$. Such a vector exists because the squares and $h_s$ minus the squares both have size $(p+1)/2$ in $\mathbb F_p$, so they intersect. Use two additional coordinates from the lattice $H_s=\{z\in\mathbb Z^2:z\bmod p\in\mathbb F_p w_s\}$ with form $J\|z\|_2^2$. Let $\Theta_s$ be the ordinary theta series of $\Lambda_s\oplus H_s$ with these forms. Define $S_s(T_0)$ to be the sum of its Fourier coefficients of indices zero through $T_0$. Then, with $u=E_L(x)/m$ as in (4),
~~~math
 \operatorname{round}\left(\frac{S_1(T_0)}{S_u(T_0)}\right)
     =\frac{B}{|G[m]|},\qquad \Theta_1-\Theta_u\text{ is a cusp form}.    \tag{7}
~~~
In particular (1) and (6) also hold with $Z(u)$ replaced by this ratio. The two series have weight $b+1$. One common level is $4p^2JN$ because the lattice contains $p\mathbb Z^{2b+2}$, so in the bilinear dual the coordinate of diagonal quadratic coefficient $h$ belongs to $(2ph)^{-1}\mathbb Z$, and each $h$ divides $JN$.

For the count, $J>T_0$ makes the second block contribute just its zero vector. Put $r=\rho/\sqrt N=\rho^2(1+O(\rho^2))$. The remaining inequality on centered target and anchor readings is $N\|a/p\|_2^2+\|c/p\|_2^2\le\rho^2$. For $s=u$, it requires the two separate cuts $r,\rho$, so the argument of (4) applies to the outer bound. On each admitted translate the anchor has length at most $m\|W\|\|A^{-1}\|r\le\rho^{3/2}$ for large $p$. Consequently the whole translate with target radius $r(1-\rho)$ passes the combined inequality. The resulting lower and upper volume estimates differ by a relative $O(b\rho)$. The same bounds hold for $s=1$ with identity matrix and $m=1$. The volume of $rK$ cancels in their ratio, giving $(B/|G[m]|)(1+O(b\rho))$. Equation (3) turns this into exact rounding.

For the genus claim the lattices agree locally away from $p$. At $p$ the common ambient quadratic form is unimodular because $p$ is odd and divides neither $N$ nor $J$. Each lattice is the inverse image of a plane modulo $p$, spanned by the congruence line defining $\Lambda_s$ and the line spanned by $w_s$ in the two added coordinates. On this plane the form is diagonal with coefficients $h_s,Jh_s$. Thus the two planes are nondegenerate and have the same determinant square class. Over the odd finite field they are isometric, and Witt extension gives an ambient isometry between them. It lifts to an ambient isometry over $\mathbb Z_p$. Explicitly, if $V^\mathsf{T}DV=D+p^k E$ at a given stage for ambient Gram matrix $D$, replace $V$ by $V(I-p^kD^{-1}E/2)$ to correct the congruence through $p^{k+1}$. The lifted map carries one inverse-image lattice onto the other. The real forms also agree. The classical same-genus theta theorem gives the cusp assertion in (7). [Siegel's theorem on theta series at all cusps](https://www.numdam.org/article/CM_1980__40_2_177_0.pdf#page=30)

Write $C(T_0)=\sum_{k=0}^{T_0}[q^k](\Theta_1-\Theta_u)$. Equations (6) and (7) and the degree-height bound already prove that for some absolute $c>0$ and every sufficiently large filtered input,
~~~math
 0<1-\frac{C(T_0)}{S_1(T_0)}=\frac{S_u(T_0)}{S_1(T_0)}
 \le \exp\!\left[-cQ\left(\frac{\ln\ln b}{\ln b}\right)^3\right].        \tag{8}
~~~
Here the bound on $H$ is uniform for $d<b$ by eventual monotonicity of the degree estimate and coefficient finiteness in bounded degrees. Thus the cusp-form sum captures a fraction tending to one. Benchmark optimality requires a lower bound of $\ln\tau$ on the limiting exponential rate of the remaining fraction.

## Taking the infimum and testing the benchmark

Equation (6) gives the lower side of (1). For the reverse inequality fix any unit $\alpha$ of log measure $H_0<1/4$. A positive density of primes split completely in its normal closure. In any large interval $[X,2X]$, a reducing root of order below $n$ forces $p$ to divide one of the nonzero integers $|N(\alpha^k-1)|$ for $k\le\lceil\log_2(2X)\rceil$. Their product has logarithm $O_\alpha((\ln X)^2)$ by (3)'s individual resultant bound. This costs only $O_\alpha(\ln X)$ primes in the interval. At the remaining split primes any reducing root is eligible. Its first $b$ powers have at most $(6b)^{\deg\alpha}e^{bH_0}$ binary sums by reduction and the native box count. Hence it passes the filter eventually. Every signed collision at $x$ of length $b$ is a native collision by the same nonzero resultant bound. Moreover, any marked irreducible factor $P$ from the construction must equal the fixed minimal polynomial: otherwise its resultant with that polynomial is a nonzero multiple of $p$ of magnitude at most $\|P\|_1^{\deg\alpha}e^{bH_0}=e^{O_\alpha(b)}$. Thus (6) converges to $H_0$ along these primes, even after removing a density-zero set. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6)

The infimum can be approached with $H_0<1/4$ because $\ln\tau<1/4$. This proves (1). To rule out a first drop it is enough, and necessary, to bound each of the two-count ratios on all sufficiently large filtered inputs by $Z(u)\ge\exp((\ln\tau-\epsilon)Q)$ for every fixed $\epsilon>0$ (either choice of $u$ suffices). The modular transformation law supplies the generating functions. The outstanding estimate concerns the distribution of their coefficients inside the specified rectangle as the rank and level grow.
