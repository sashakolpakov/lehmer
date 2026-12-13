# How the average weight of integer relations bounds the largest subset-sum fiber

Let $S_b(y)$ be the ordinary binary subset sums of $1,y,\ldots,y^{b-1}$ in $\mathbb F_p$. Write $E_b=-\ln\max_z\Pr(S=z)$ for their fair-bit min-entropy. Consider any family of signed returns of degrees at most $a$ and weights at most $s$, and let $G$ be its monic rational gcd after removing initial monomial factors. If $G(y)\ne0\bmod p$, then at $b=2a$ and every integer $k\ge1$,
$$
 \ln p\le k E_b+C b\left(\frac{\sqrt{s}}{2^k}\right)^{2/3},
 \qquad C=\tfrac32(\pi e/2)^{1/3}.                                    \tag{1}
$$
For two inputs one may use $b=\deg F_1+\deg F_2$. In the range $b\le C_0\ln p$, bounded $s$ gives $E_b\ge c_{s,C_0}\ln p$. For growing $s$,
$$
 E_b\ \ge\ (2\ln 2-o_{C_0}(1))\frac{\ln p}{\ln s}.                     \tag{2}
$$
The number of supplied relations and the order of $y$ are unrestricted. At original width $n=\lfloor\log_2p\rfloor$, (1) applies directly to families of degree at most $n/2$, by monotonicity of min-entropy. For inputs of degree at most $n$ one loses at most a factor of two, since $E_{2n}\le2E_n$. Each statement also bounds $\ln|S_n|$ from below.

## Rounding in the space of the relations

Let $L$ be any subgroup of $\mathbb Z^b$ whose quotient $K$ supplies a well-defined label of each ordinary endpoint: equality of two binary endpoints implies equality of their labels. Let $w_1,\ldots,w_r$ be integer vectors in $L$, independent over $\mathbb Q$. Set
$$
 V=\mathbb Z^b\cap\operatorname{span}_{\mathbb Q}(w_1,\ldots,w_r),
 \quad H=V/(V\cap L)\subset K,\quad
 \sigma^2=\frac1b\sum_{i=1}^r\|w_i\|_2^2.
$$
Here $H$ is finite. There is a bound for its entire order:
$$
 \ln|H|\le k E_b+C b(\sigma/2^k)^{2/3}.                                  \tag{3}
$$
Thus high-weight relations may also be used when their contribution to the total squared norm of the basis is affordable.

Each element of $H$ is represented by some $v=\sum_i t_i w_i\in V$. Independently round each real coefficient $t_i$ to an adjacent integer with the same mean. Subtract the resulting integral combination from $v$. The integer error vector still represents this element of $H$. Independence and centering bound its expected squared norm by $\sum_i\|w_i\|_2^2/4$. Choose for each element one representative of norm at most $R=\sqrt b\,\sigma/2$. The bound uses neither the union bound over coordinates nor the number of rows in an initial generating family.

For $Q=2^k$, uniform digits in $\{0,\ldots,Q-1\}$ are independent layers of fair bits, with the ordinary weights $1,2,\ldots,2^{k-1}$. In $K$ the probability of a most likely ordinary binary label is at least $e^{-E_b}$. Requiring that label in all $k$ layers shows that some $Q$-digit label occurs at least $Q^b e^{-k E_b}$ times in the integer cube. Translate that fiber by the chosen $|H|$ vectors. Their labels are distinct, so the resulting integer sets are disjoint. Unit cells centered at these integer points fit in a translate of $[0,Q]^b+B_2(R)$, where $B_2(R)$ is a Euclidean ball. Therefore
$$
 |H|Q^b e^{-kE_b}\le \operatorname{vol}([0,Q]^b+B_2(R)).
$$

Partition the outer neighborhood by the coordinates outside the original box and their signs. The volume ratio equals
$$
 \sum_{j=0}^b \binom bj\kappa_j(R/Q)^j
 \le \sum_{j\ge0}\frac{(\sqrt{2\pi e}\,bR/Q)^j}{(j!)^{3/2}}
 \le\exp\!\left(\tfrac32(\sqrt{2\pi e}\,bR/Q)^{2/3}\right),
$$
where $\kappa_j$ is unit-ball volume in dimension $j$. Integrating the Gaussian over a unit ball gives $\kappa_j\le(2\pi e/j)^{j/2}\le (2\pi e)^{j/2}/\sqrt{j!}$ for $j\ge1$. For the final bound use $\sum u_j^{3/2}\le(\sum u_j)^{3/2}$ on the exponential series. Substitution proves (3).

## A sharper bound using the coordinate rounding probabilities

For an absolute constant $C_1$ the same construction gives, simultaneously for all $k\ge1$,
$$
 \ln|H|\le k E_b+b\ln(1+C_1\sigma/2^k).                               \tag{4}
$$
This replaces a fractional power of the relative rounding scale by a linear error when $2^k\gg\sigma$. To prove it, retain the randomized representatives $Z_h$ for each $h\in H$. In coordinate $j$ put $D_j^2=\sum_i(w_i)_j^2$. Its rounding error $Z$ has mean zero, variance at most $D_j^2/4$ and one-sided tails at $uD_j$ bounded by $e^{-2u^2}$ by Hoeffding, for every $h$. Active coordinates have $D_j\ge1$.

Here is an integer weight for a single active coordinate, with $D=D_j$, $I=[0,Q-1]$ and $A=e^{5/8}$:
$$
 W_D(t)=\exp\left(-\frac{\operatorname{dist}(t,I)}{D}
   +A e^{-|t|/D}+A e^{-|t-(Q-1)|/D}\right).
$$
For every integer $x\in I$ we have $\mathbb E\ln W_D(x+Z)\ge0$. In fact integration of the two one-sided tails using $e^{-2u^2}\le e^{1/8-u}$ bounds $\mathbb E\operatorname{dist}(x+Z,I)/D$ by $e^{1/8}(e^{-x/D}+e^{-(Q-1-x)/D})$. Each exponential in the two positive terms has expectation at least its centered value times $\mathbb E e^{-|Z|/D}\ge e^{-1/2}$ by the triangle inequality, the variance bound and Jensen. The total mass of $W_D$ on the integers is at most $Q+C_1D$: on $I$, the excess over one is bounded by a constant times the two exponential profiles, and off $I$ there is an ordinary exponential tail on each side. Inactive coordinates use the indicator of $I$.

For each point $x$ of the chosen $Q$-digit fiber, Jensen now gives $\mathbb E\prod_j W_{D_j}(x_j+(Z_h)_j)\ge1$. This uses linearity of expectation for the logarithms and does not require coordinate independence. For every simultaneous choice of the representatives, all translated fiber points are distinct. Summing the weights over these points, then taking expectation, costs at most $\prod_j(Q+C_1D_j)$. Finally $\sum_jD_j\le b\sigma$ by Cauchy–Schwarz. The size of the starting fiber proves (4). In (2) one may consequently choose $2^k$ of order $\sqrt s\ln(2s)$ instead of $\sqrt s\ln(2s)^{3/2}$.

## Applying the bound over the prime field

Take $L$ to be the integer span of all signed returns fitting in width $b$, and take a rational basis from the fitting monomial shifts of the supplied relations. At width $2a$ these shifts span all multiples of their gcd $G$ in the window. Indeed division by a monic degree-$a$ input reduces the problem to the ideal generated by the inputs in its quotient order over $\mathbb Q$, where shifts by $0,\ldots,a-1$ suffice. All those shifts fit. For two inputs the same assertion at their summed degree follows from the dimension of the Sylvester matrix kernel. Thus $V$ contains $G$, whereas all of $L$ vanishes at the original multiplier. If $G(y)\ne0$, the image of $H$ under evaluation surjects onto $\mathbb F_p$. Also $r\le b$ and each chosen shift has squared norm at most $s$, so $\sigma\le\sqrt s$. This proves (1). Choose $2^k$ between $\sqrt s\,\ln(2s)^{3/2}$ and twice that quantity. The error in (1) is $O(b/\ln(2s))$, proving (2) as $s\to\infty$. For bounded $s$ take $2^k$ a sufficiently large constant depending on $C_0,s$. [Direct cardinality bound, shifts and simultaneous modular defects](how-sparse-signed-returns-control-the-index-of-the-rotation-lattice.md)

The same packing bounds the extra modular common factors in all characteristics at once. With $D_\ell$ the gcd modulo $\ell$ of all actual width-$b$ signed returns, and $e_\ell=\deg(D_\ell/\gcd(D_\ell,\bar G))$, the product $\prod_\ell\ell^{e_\ell}$ divides $|H|$ by simultaneous coefficient reduction. Formula (3) therefore applies with $\sum_\ell e_\ell\ln\ell$ on the left. It also applies to the image of the saturation of one rotation lattice in the full cyclic quotient: there a supply of $n$-site rotations of a weight-$s$ return again gives $\sigma\le\sqrt{s}$. These two uses preserve the min-entropy of the original word as the quantity on the right.

## Using a short input at the original width

Suppose one observed signed return $U$ at the original width $n$ has degree $r$ and weight $s_0$. Any additional signed returns of degree at most $n-r$ and weight at most $s$ can be used at width $n$ itself, provided $r<n$; the additional family may have any size. Divide by $U$ and use shifts by $0,\ldots,r-1$ of every additional input. They all fit. Thus the rational span is the space of fitting multiples of the common gcd, even when $2\max_i\deg F_i>n$. The $n-r$ fitting shifts of $U$ are independent, and at most $r$ further shifts are needed for a basis. In (3) and (4) one may therefore use
$$
 \sigma^2\le s_0+rs/n.
$$
More precisely, keep $U$ first and sort the additional inputs by increasing weight. If the successive common-gcd degrees are $g_1=r,g_2,\ldots$, the summed basis cost is at most $(n-r)s_0+\sum_{i\ge2}(g_{i-1}-g_i)s_i$. Each rank gain is precisely the corresponding drop in degree, by the same division argument for each prefix. Thus even some dense relations can be used if they are needed in few of the independent directions.

In particular let $r+1$ be the first collision width with $r\le n/2$. Use **all** returns through degree $n-r$, with no sparsity restriction. If their common rational gcd does not vanish at $y$ modulo $p$, then at $n=\lfloor\log_2p\rfloor$,
$$
 E_n\ge (2\ln2-o(1))\,\frac{\ln p}{\ln r}\qquad(r\to\infty).
$$
Indeed $s_0\le r+1$, $s\le n-r+1$ and $\sigma^2\le2r+2$. For bounded $r$ the same argument gives a fixed positive exponent under the stated gcd condition. More generally a bounded value of $s_0+rs/n$ suffices without requiring every return to have bounded weight. A common irreducible factor over $\mathbb Q$ whose reduction vanishes at $y$ remains the obstruction in this test. When this common marked factor $P$ exists for the entire family through degree $n-r$, evaluation at a root of $P$ reproduces exactly the binary equality partition at every width through $n-r+1$: each observed equality is divisible by $P$, and conversely a native equality reduces at $y$. The finite estimates give an explicit alternative. Write $v=E_n/n$ and take $k=\lceil\log_2(\max(2,C_1\sigma/v))\rceil$ in (4). Without a marked factor, $|H|\ge p$ implies, as $v\to0$,
$$
 r+1\ \gg\ v^2\exp\!\left(\frac{2\ln2\,\ln p}{E_n}\right).
$$
Here $b=n$, $\sigma^2\le2r+2$, and the logarithmic error in (4) is at most $E_n$ for this choice of $k$. The constants are absolute. This conclusion uses no restriction on multiplicative order. At original width the existence of a fixed positive lower bound on $E_n/n$ uniformly on a density-one set of primes remains open.

For an explicit original-width example, $p=20431$, $y=10611$, $n=14$ and the order is $3405$. The two signed polynomials
$$
 T^6+T^5-T^4-T^3+T^2-T-1,\qquad
 T^8-T^7+T^6+T^5+T^4-T^3-T^2-T+1
$$
both vanish at $y$ and are coprime over $\mathbb Q$. Their degrees sum to the original width. Enumeration gives first collision width seven, 11,947 occupied residues and largest fiber five among 16,384 words. Separately, the one-coordinate rounded-weight inequality used in (4) was tested on 72 centered rounding laws and all 2,160 tested offsets in digit intervals of lengths 2, 4, 8 and 16.
