# How additive frequency shifts fill thin intervals in the power spectrum

Let $x$ be a nonzero element of the prime field $C_p$. With $n$ power generators, write $E(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^i/p)$ for the total energy of an additive character. For $0<w\le1$ and $w/2<a<n/2-w/2$, let $N(a,w)$ count the characters satisfying $|E(h)-a|\le w/2$, with multiplicity.

For a fixed algebraic unit $y$ of degree $d$, let $H=\ln M(y)>0$ and let $u$ count its conjugates on the unit circle, counting both members of a complex pair. At **every** prime admitting a reduction $y\mapsto x$ one has
```math
    N(a,w)\ \ge\ c_y p\, w^d n^{-u}e^{-nH}-1 .                         \tag{1}
```
The constant is positive and independent of the prime, width and center. In particular every band of width $w=e^{-o(n)}$ in the indicated range has at least $p e^{-nH-o_y(n)}-1$ characters. At a unit with no neutral conjugate the factor $n^{-u}$ is one. The proof uses addition in $C_p$ and requires no lower bound on the multiplicative order of the mark.

There is also an upper bound at each fixed proportion $0<\alpha<1/2$ for fixed sources with $H<\ln2$. At $n=\lfloor\log_2p\rfloor$ and every sufficiently large reducing prime, the whole tail $E(h)\le\alpha n$ has at most $p\exp[-c_\alpha n/\lceil(\ln2)/H\rceil]$ characters, with $c_\alpha>0$ independent of source and degree. In particular at the quarter band the exponential costs in the lower and upper bounds are both of order $nH$ for small $H$. The constants in (1) and its threshold in $n$ can depend on the unit. [Finite-group bounds in terms of ordinary binary supports](counting-one-unit-interval-in-the-power-cayley-spectrum.md)

## An additive boundary inequality

Set
```math
     B_w=\left\{b\in C_p:\sum_{i\lt n}\left|\sin(\pi b x^i/p)\right|\le w\right\}.
```
Every $b\in B_w$ satisfies $|E(h+b)-E(h)|\le w$ for every $h$, by the difference-of-squares identity for sines. Let $A$ be the strict lower set $E(h)<a-w/2$. It contains zero. Since each nonzero generator has mean energy $1/2$ over the characters, some character has $E(h)\ge n/2>a+w/2$. Thus $A+B_w$ is a proper subset of $C_p$ and is contained in $A$ together with the counted band. Cauchy–Davenport gives $|A+B_w|\ge |A|+|B_w|-1$, proving $N(a,w)\ge|B_w|-1$. More generally the same argument applies to any center for which the strict lower and upper sets are nonempty.

For a pure finite-group lower bound let $S$ be the ordinary binary subset-sum set and $kS$ the sum of $k$ copies. With $Q(h)=\prod_i\cos^2(\pi h x^i/p)$, the character average of $Q^k$ is the collision probability of the sum of $k$ independent fair words, at least $1/|kS|$. Outside $B_w$, Cauchy–Schwarz gives $E(h)>w^2/n$ and hence $Q(h)^k\le e^{-kw^2/n}$. For every positive integer $k$ this proves
```math
                N(a,w)\ge p\big(|kS|^{-1}-e^{-kw^2/n}\big)-1 .         \tag{2}
```
This argument applies with arbitrary nonzero generators in place of the power sequence.

## Small additive steps supplied by a fixed algebraic source

The $p$ additive characters at a reduction form a subgroup of the character torus of the free abelian order $\mathbb Z[y]$, by composition with reduction. The injection follows because reduction maps the ordinary integers onto $C_p$. On its universal real cover, linear coordinates can be chosen as one real coordinate per real conjugate and one complex coordinate per conjugate pair. Evaluation of a lifted character $v$ on $y^i$, in turns, is a real linear form $t_i(v)$ satisfying
```math
      |t_i(v)|\le C_y\sum_{z}|z|^i |v_z| .
```
Here $z$ ranges over real conjugates and one from each complex pair. This follows by diagonalizing multiplication by $y$ on the real order and using the dual basis. Put $s_z=\sum_{i<n}|z|^i$. Take a box of coordinate radii $c_y' w/s_z$, in both real and imaginary parts at a complex coordinate. Choose $c_y'>0$ small enough that the box projects injectively into the torus and its differences satisfy $\pi\sum_i|t_i(v)|\le w$. The product of the radii, with multiplicities, gives Haar volume at least $c_y w^d n^{-u}e^{-nH}$. Indeed $s_z$ stays bounded at contracting places, equals $n$ at neutral places and is at most a fixed multiple of $|z|^n$ at expanding places.

Averaging translates of this box over Haar measure gives a translate with at least $p$ times its volume in subgroup points. Subtract one of these points from all the others and from itself. The resulting distinct subgroup elements lie in $B_w$, since $|\sin(\pi t)|\le\pi|t|$. The additive boundary inequality proves (1).

## A source-uniform upper cost for a tail away from the mean

Put $r=\lceil(\ln2)/H\rceil$. There is an integer $e$ with $e=[\mathbb Q(y):\mathbb Q(y^{re})]$, and $z=y^{re}$ has $M(z)=e^{rH}\ge2$. Indeed iteration from $k=r$ of the rule $k\mapsto r[\mathbb Q(y):\mathbb Q(y^k)]$ produces an increasing divisibility chain bounded by $rd$. Partition the residues modulo $re$ into $r$ consecutive groups of $e$ residues each. On one group the $e$ native lanes split over $\mathbb Q(z)$ by independence of $1,y,\ldots,y^{e-1}$. [Power-field decomposition and Hölder across the groups](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For a parameter $\lambda>0$ let $a_\lambda=(1+e^{-\lambda})/2$, $b_\lambda=(1-e^{-\lambda})/4$ and $q_\lambda=b_\lambda/a_\lambda$. The chord bound for the exponential on $[0,1]$ gives
```math
    e^{-\lambda\sin^2(\pi t)}\le a_\lambda+2b_\lambda\cos(2\pi t).
```
On a group, expand the product of chord bounds. It has Fourier coefficients supported on signed words. At the reducing prime, for all sufficiently large $p$, a signed word of width $n$ vanishes exactly when it vanishes at $y$: a nonzero native value has norm at most $n^d e^{nH}<p$. Therefore the integral of the chord product at the prime equals its native integral on each group. On each lane of $m$ sites, this integral is bounded by
```math
      a_\lambda^m\sum_{v\in\Lambda}q_\lambda^{\|v\|_2^2}
        \le \left[a_\lambda\left(1+2\sum_{j\ge1}q_\lambda^{4j^2}\right)\right]^m
        =D_\lambda^m ,
```
where $\Lambda$ is the full integral lattice of relations on the powers of $z$. The triangular Gaussian bound applies because $M(z)^2\ge4$, and the rank of the relation lattice is at most $m$. The native group integral factors over its lanes. Hölder over the $r$ groups gives $\mathbb E_h\exp[-\lambda E(h)/r]\le D_\lambda^{n/r}$. [Triangular Gaussian sum, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

Since $\ln D_\lambda=-\lambda/2+O(\lambda^2)$ at zero, the upper bound at $\alpha<1/2$ follows by taking a small fixed $\lambda$ with $\alpha\lambda+\ln D_\lambda<0$. At the quarter band one can use $\lambda=1$. For example $e>27/10$ gives $a_1<0.686$, and $e<3$ gives $q_1<1/4$. Then $D_1<0.686(1+2/255)<0.692$, so the count at $|E-n/4|\le w/2$ is at most
```math
                 p\exp\big[-0.11 n/r+w/(2r)\big] .
```
The positive constant in this bound still multiplies $1/r$, which tends to zero with $H$.
