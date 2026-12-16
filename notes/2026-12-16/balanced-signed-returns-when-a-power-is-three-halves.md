# Balanced signed returns when a power is three halves

Let $p>3$ be prime, $n=\lceil\log_2p\rceil$ and $s=\lfloor n/3\rfloor$. Choose uniformly an ordered pair of disjoint $s$-subsets $U,V$ of $\{0,\ldots,n-1\}$. If $x^a=3/2$ in $\mathbb F_p$ for a positive integer $a$, then for an absolute constant $C$,

$$
\max_{y\in\mathbb F_p}\Pr\left(\sum_{i\in U}x^i-\sum_{i\in V}x^i=y\right)
\le (n+1)e^{Ca}/p.
$$

The same estimate holds with target $-3/2$, $3$, $-3$, or any of their inverses. Along every sequence with $a=o(\ln p)$, the largest atom is $p^{-1+o(1)}$, sharp in its exponent since the probabilities sum to one. For fair binary subsets of the same positions, the largest atom is at most $e^{Ca}p^{-\ln 2/\ln 3}$. In particular the binary support has size at least $e^{-Ca}p^{\ln 2/\ln 3}$. Both claims hold at each prime regardless of the order of $x$.

The estimate at $y=0$ gives a class of multipliers with a pointwise upper bound on the [balanced return probability with a prescribed number of holes](balanced-signed-returns-with-a-prescribed-number-of-holes.md). The argument below extends the [coefficient-lattice calculation for a power equal to two](../../research/lehmer-mahler-measure/binary-subset-sums-at-roots-of-doubling-in-prime-cycles.md) to a fixed rational target and to a prescribed signed composition.

## A bound for words at a rational target

Take coprime integers $u,v$ with $v\ge1$, $b=|u|>v$, and a prime $p\nmid uv$. Suppose $vx^a=u\bmod p$ and $T^a-u/v$ is irreducible over $\mathbb Q$. Let $D$ be any subset of $b$ consecutive integers, with independent uniform letters $d_i\in D$. At every width $N\ge1$,

$$
\max_y\Pr\left(\sum_{i=0}^{N-1}d_ix^i=y\right)
\le e^{C_{u,v}a}|D|^{-\min(N,\log_b p)}.
\tag{1}
$$

The cost in (1) can be bounded uniformly over growing targets. If $D$ has diameter $w\ge1$, one can replace $C_{u,v}$ there by an absolute constant times

$$
\ln(2|D|)+\ln\!\left(1+\frac{bw}{b-v}\right).
$$

In particular for binary and ternary digits the cost per residue class is bounded absolutely whenever $v\le b/2$.

For each of the four targets $\pm3/2,\pm3$, irreducibility holds for every $a$ by Eisenstein at $3$. More generally, if $g$ is the gcd of the absolute nonzero prime valuations of $u/v$, then $\gcd(a,g)=1$ suffices. In fact taking the norm of $\beta^a=u/v$ for any root of degree $h$ gives $a\mid h g$, forcing $h=a$ in this case.

### Determinants of the congruence lattice

Put $\lambda=(b/v)^{1/a}>1$, $A=\operatorname{diag}(1,\lambda,\ldots,\lambda^{a-1})$, and

$$
L=A\left\{z\in\mathbb Z^a:\sum_{j=0}^{a-1}z_j x^j=0\bmod p\right\}.
$$

Its determinant is $p\lambda^{a(a-1)/2}$. In these real coordinates the operator $B$ for multiplication by $T$ modulo $T^a-u/v$ is a signed cyclic shift times $\lambda$. For every $1\le j<a$, $vB^jL\subset L$. Each coefficient wraps at most once in such a shift, so a single multiplication by $v$ clears all denominators, and evaluation at $x$ is multiplied by $vx^j$.

Let $\tau$ be the minimum of $\det(H)^{1/h}$ over positive-rank sublattices $H\subset L$ of rank $h$. This minimum exists by discreteness in each exterior power. Choose a minimizing $H$, and successively add $H,vBH,\ldots,vB^{a-1}H$. The resulting lattice has full rank. Indeed the corresponding span in unscaled rational coordinates is invariant under multiplication by $T$ by the relation $T^a=u/v$. Irreducibility makes every nonzero rational vector cyclic. The rank increments $r_j$ decrease weakly, since multiplication by $B$ surjects from each successive span quotient to the next. Thus $r_0=h$, $\sum_jr_j=a$ and $\sum_jjr_j\le a(a-1)/2$ by opposite ordering of the two sequences $j$ and $r_j$.

At step $j\ge1$, project $vB^jH$ orthogonally off the preceding span. The kernel is the image under the similarity $vB^j$ of a rank-$(h-r_j)$ sublattice of $H$, so its covolume is at least $(v\lambda^j\tau)^{h-r_j}$. The projected lattice therefore has covolume at most $(v\lambda^j\tau)^{r_j}$. The covolume of the running lattice increases by at most this factor since its intersection with the preceding span contains the preceding lattice. The full-rank sum is a sublattice of $L$, giving

$$
p\lambda^{a(a-1)/2}\le\tau^a v^{a-h}\lambda^{\sum_jjr_j},
\qquad \tau\ge p^{1/a}/v.
$$

Consequently every sublattice of the scaled lattice $L'=vp^{-1/a}L$ has covolume at least one.

### The number of words in a fiber

Discard the trivial case $|D|=1$ and translate the digit alphabet into $\{0,\ldots,w\}$, where $w=\max D-\min D\le b-1$, which only translates the endpoint. Let $k=\lfloor\min(N,\log_b p)/a\rfloor$ and retain the first $ak$ letters. The omitted letters are independent, hence their addition cannot increase the largest atom. When $k=0$, increasing $C_{u,v}$ to at least $\ln |D|$ gives (1) immediately. For $k\ge1$, multiply the endpoint by $v^{k-1}$ and group its coefficients by position modulo $a$. The $j$th group gives the integer

$$
z_j=\sum_{h=0}^{k-1}d_{j+ah}u^h v^{k-1-h},
\qquad |z_j|\le w\frac{b^k-v^k}{b-v}.
$$

The map from the retained word to the integer vector $z$ is injective. Two different digit strings in one group would give an integer polynomial vanishing at $u/v$ with nonzero constant coefficient of absolute value at most $b-1$ after stripping its initial zero coefficients. The rational root theorem requires its constant coefficient to be divisible by $u$, an impossibility.

All $Az$ in one fiber lie in a translate of $L$. Since $\|A\|\le b/v$ and $b^k\le p^{1/a}$, the scaled vectors $vp^{-1/a}Az$ have Euclidean norm at most $R\sqrt a$, where $R=bw/(b-v)\ge1$. A translate of $L'$ contains at most $e^{O(a\ln(1+R))}$ points in this ball. To see this, bound its count by $e^{\pi a}$ times its scale-$R$ Gaussian mass. Poisson summation bounds shifted Gaussian mass by centered mass, and centered mass is at most $(1-e^{-1/(2eR^2)})^{-a}$ because $L'$ has all sublattice covolumes at least one. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

Each of the $|D|^{ak}$ words has equal probability. Since $ak>\min(N,\log_b p)-a$, the fiber bound proves (1).

## The modular theta series giving the same count

The fiber majorant can be taken to be an ordinary modular theta component. Use the unscaled congruence lattice $J=A^{-1}L$ with integral quadratic form $Q(z)=\|z\|_2^2$. For each coset $h$ labeling an endpoint, set

$$
\Theta_h(\tau)=\sum_{z\in J+h}e^{2\pi i\tau Q(z)}.
$$

These are components of the vector-valued theta series of weight $a/2$ for the even lattice with bilinear form $2\langle z,z'\rangle$ on $J$. Its discriminant group $(\tfrac12 J^*)/J$ has order $2^ap^2$, with $J^*$ the Euclidean dual. The level of its discriminant form divides $4p^2$ because $p\mathbb Z^a\subset J$ forces $\tfrac12J^*\subset (2p)^{-1}\mathbb Z^a$. The theta transformation law holds in odd and even rank using the metaplectic group. [Müller and Scheithauer on the Weil representation and the vector-valued theta transformation](https://arxiv.org/abs/2208.01921)

There are precisely two possible levels, which can be read off in the prime field. Choose an integer lift $v_x$ of $(1,x,\ldots,x^{a-1})$. Then $J^*=\mathbb Z^a+\mathbb Z v_x/p$. An element of $\tfrac12 J^*$ has the form $(pz+kv_x)/(2p)$ with $z\in\mathbb Z^a$ and $k\in\mathbb Z$. Set $\sigma=\sum_{j<a}x^{2j}\bmod p$. If $\sigma\ne0$, the choice $z=0,k=1$ gives a squared norm of denominator divisible by $p^2$. If $\sigma=0$, every such numerator has squared norm divisible by $p$, and varying $z$ by the first standard basis vector at $k=1$ changes that squared norm by $2p$ times a unit modulo $p^2$. Hence some norm has denominator divisible by $p$. In both cases $e_1/2$ gives the denominator four. The exact level is therefore $4p^2$ when $\sigma\ne0$ and $4p$ when $\sigma=0$. The $p$-primary discriminant group is cyclic of order $p^2$ in the first case and is $(\mathbb Z/p)^2$ in the second. Indeed its order is $p^2$, and $J^*/J$ supplies its whole $p$-part. The class of $v_x/p$ has order $p^2$ precisely when $v_x\notin J$, equivalently $\sigma\ne0$. In the other case $pJ^*\subset J$.

In particular the exact level is $4p^2$ at all the displayed signed targets for $p>5$, since their squares differ from one modulo $p$, and $(x^2-1)\sigma=x^{2a}-1$. This growing level is already present for $a=1$.

In fact every rank-$r$ sublattice of $J$ has covolume at least $(p^{1/a}/b)^r$, since $A$ expands $r$-volume by at most $(b/v)^r$. Set $t=b^2p^{-2/a}/R^2$. The integer coefficient vectors in any fiber have $t\|z\|_2^2\le a$. Their number is therefore at most $e^{\pi a}\Theta_h(it/2)$. The modular inversion identity here is Poisson summation,

$$
\Theta_h(it/2)=\frac{t^{-a/2}}p\sum_{w'\in J^*}e^{-\pi\|w'\|^2/t}e^{2\pi i\langle w',h\rangle}
\le \Theta_0(it/2).
$$

This last term is the scale-$R$ Gaussian mass of $bp^{-1/a}J$, now weakly stable by the determinant bound. Thus the same $e^{O(a\ln(1+R))}$ bound follows using theta series of an integral quadratic form. The condition on the short power supplies the uniform determinant estimate in this modular argument.

## The balanced signed composition

Apply (1) at $N=n$ with $D=\{-1,0,1\}$ and $b=3$ to get an unconditioned peak of at most $e^{Ca}/p$. For independent uniform ternary letters the probability of the composition $(s,s,n-2s)$ is

$$
3^{-n}\frac{n!}{s!^2(n-2s)!}\gg\frac1{n+1}
$$

by Stirling's bounds, uniformly in the three congruence classes of $n$ modulo three. Conditioning gives precisely the signed sum for the disjoint pair $U,V$ and costs at most a factor $O(n+1)$. Taking $D=\{0,1\}$ instead gives the binary estimate directly. Reversing the positions multiplies each endpoint by $x^{1-n}$ and replaces $x$ by $x^{-1}$, which proves the inverse-target statements. The short-power hypothesis also locates the remaining obstruction. If $x$ is the reduction of a fixed algebraic unit $\alpha$ of degree $d$, then $vx^a=u$ forces $p\le |N(v\alpha^a-u)|\le (v+b)^d M(\alpha)^a$. The norm is nonzero because $u/v$ is a rational nonunit. Thus a fixed nontorsion unit cannot enter this class with $a=o(\ln p)$ on a sequence of growing primes. [The rational-target resultant bound](../../research/lehmer-mahler-measure/binary-sum-growth-when-a-power-hits-a-small-rational.md#counting-collisions-at-rational-targets)
