# Maximum multiplicity with a prescribed number of ones in each block

In the prime cyclic group take the powers $1,x,\ldots,x^{a-1}$, where $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and the order of $x$ is at least $\lceil\log_2 p\rceil$. Partition the prefix into $l$ consecutive blocks of any lengths $b_i\ge2$. Choose exactly $s_i$ sites uniformly in block $i$, independently across blocks, with $1\le s_i<b_i$. Write $U$ for minus the log of the largest residue probability and put

```math
 q=\min_i\frac{\min(s_i,b_i-s_i)}{b_i},\qquad J=\{j:j,j+1\text{ belong to the same block}\}.
```

Thus $|J|=a-l$. When $a\ge6$ and the full power list has a binary collision there is a nontorsion algebraic unit $\alpha$ at which all binary equalities on the prefix agree exactly with those at $x$. Put $H=\ln M(\alpha)$. For any $0<h\le H$ tending to zero with $q/h\ge1$, the bound

```math
             U\ \ge\ (a-l)h\big(1-O(e^{-c q/h})\big)                    \tag{1}
```

holds with absolute constants. The finite inequality (4) below applies at every $H>0$. The maximum multiplicity is consequently at most $e^{-U}\prod_i\binom{b_i}{s_i}$ with $U$ bounded as in (1). The same proof applies directly to the powers of any nontorsion algebraic unit at any width. There is no factor depending on its degree or the number of blocks in the relative error. [Exact lift on the short prime prefix](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Swapping within a matching

Take a uniform $s$-subset of $b$ sites. By complementation assume $s\le b/2$ and write $u=s/b$. For any $t$ prescribed disjoint pairs let $P_t$ be the probability that each pair receives equal bits. Then

```math
 P_t\le e^{-3ut/64}.
 \qquad
 P_t\le 3^{-t/2}\quad\text{if }b=2s.                                  \tag{2}
```

For $u\le1/4$ expose the first endpoint of each pair. If $Z$ of these carry ones, all their partners must also carry ones, an event of conditional probability at most $((s-Z)/(b-t))^Z\le(2u)^Z$. For $v=2u$ the expectation of $v^Z$ is the mean of all products of $t$ distinct terms from a list of $s$ copies of $v$ and $b-s$ copies of one. Maclaurin's inequality gives $\mathbb Ev^Z\le(1-u+uv)^t\le e^{-ut/2}$.

For $u\ge1/4$ expose the first $t'=\min(t,\lceil s/4\rceil)$ pairs one pair at a time. Before each exposure at least $s/2$ ones and $(b-s)/2$ zeros remain, regardless of the history. The chance of unequal bits in the next pair is at least $u(1-u)/2$. Since $t'\ge ut/2$ and $u(1-u)\ge3/16$, this proves the first estimate.

For $b=2s$, identify the two endpoints of each prescribed pair. The $b-t$ resulting indexed objects have positive weights one or two. Their subcollections of total weight $s$ form an antichain. Write $C_j=\binom j{\lfloor j/2\rfloor}$. Sperner's inequality gives $P_t\le C_{b-t}/C_b$. In the successive ratios $C_{j-1}/C_j$ the first, third and subsequent odd-numbered steps are $1/2$, and the alternating steps are at most $2/3$ since their $j$ is odd and at least three. This yields $3^{-t/2}$. For $b=4,s=2,t=2$ equality holds. [Sperner's theorem](https://mathworld.wolfram.com/SpernersTheorem.html)

## A multiplicity bound inside the prime group

Let $D_a$ be the largest size of a set of the original powers having distinct subset sums. Directly in $C_p$, for $x\ne0,1$,

```math
       U\ge \frac{(a-l)D_a}{2(2a-1)}\ln\frac{2}{1+\rho},
       \qquad \rho=e^{-3q/64}.
```

Use $\rho=1/\sqrt3$ for even middle layers. Translate a dissociated exponent set of size $D_a$ by all offsets from $1-a$ through $a-1$. Counting its hits in $J$ gives a translate with at least $|J|D_a/(2a-1)$ hits. Each translate remains dissociated by dilation. Separate the hits into the even and odd edge indices and retain the larger class, a matching $E$. The differences $(x-1)x^j$ on $E$ remain dissociated in the same prime group.

Condition on the bits outside the pairs of $E$ and on the occupancies of those pairs. Write $I_e$ for the indicator that pair $e$ receives exactly one bit and $L=\sum_e I_e$. The independent fair orientations of these $L$ pairs give $2^L$ distinct residues by dissociation. Every conditional atom is at most $2^{-L}$. Expanding $2^{-L}=2^{-|E|}\prod_{e\in E}(1+\mathbf1_{I_e=0})$ and using (2) and independence across blocks gives $\mathbb E2^{-L}\le[(1+\rho)/2]^{|E|}$. This works for every partition and all its target residues. In particular a uniform positive dissociated fraction implies uniform exponential decay of every atom on every such profile when $q$ is bounded below. Conversely positive exponential decay on even one profile forces exponentially many ordinary subset sums, hence a positive dissociated fraction by shattering. [Shattering inequality for the original sites](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

## A Fourier bound for all internal edges

Give the sites phases $z_j$ of modulus one and let $F$ be the mean of the phase product over all allowed subsets in this block. Condition on the number of chosen endpoints in each matched pair and the bits at unpaired sites. For a pair receiving one bit its two orientations are independent and equiprobable given this data. This gives $|F|\le\mathbb E\prod_e c_e^{I_e}$, where $I_e$ indicates unequal bits and $c_e=|z_i+z_j|/2$ for the pair $`e=\{i,j\}`$. Expand the product of $c_e+(1-c_e)\mathbf1_{I_e=0}$. With $\rho=e^{-3q/64}$, (2) bounds it by $\prod_e[c_e+(1-c_e)\rho]$. One can use $\rho=1/\sqrt3$ if every block is exactly half of an even length.

Use each of the two alternating matchings of adjacent edges in the block and take their geometric mean. If $z_{j+1}/z_j=e^{2\pi i t_j}$ then $`1-c_e=1-|\cos\pi t_j|\ge4\|t_j\|_{\mathbb R/\mathbb Z}^2`$, by the decreasing ratio $\sin v/v$ on $[0,\pi/4]$. Multiplying the resulting bounds across independent blocks yields

```math
 \left|\prod_i F_i\right|\le
 \exp\left[-\kappa\sum_{j\in J}\|t_j\|_{\mathbb R/\mathbb Z}^2\right],
 \qquad \kappa=2(1-\rho).                                                 \tag{3}
```

## The integral on the adjacent differences

Integrate (3) on the dual torus of the additive lattice $\mathbb Z[\alpha]$. At site $j$ the phase difference evaluates $(\alpha-1)\alpha^j$. The common factor $\alpha-1$ is injective on the lattice and its dual preserves Haar probability. Write $\Theta(t)=\sum_{n\in\mathbb Z}e^{-tn^2}$. For every integer $r\ge1$, Fourier inversion and the Gaussian bound on a mask of powers give

```math
 U\ge \frac{|J|}{r}\ln\frac{\Theta(t)}{\Theta(t e^{2rH})},
 \qquad t=\frac{\pi^2}{\kappa r}.                                       \tag{4}
```

To recall the steps, choose $b=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]$ by iterating $b\mapsto r[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]$ starting at $r$. Each iterate divides the next and all are at most $r\deg\alpha$. Group the masked sites by $\lfloor j/e\rfloor\bmod r$ and apply Hölder with exponent $r$. The $e$ progressions in each group are independent subspaces over $\mathbb Q(\alpha^b)$, and $\ln M(\alpha^b)=rH$. Majorize $`e^{-\kappa r\|u\|^2}`$ by its normalized periodized Gaussian with Fourier coefficients $e^{-t n^2}/\Theta(t)$. The reflected-polynomial estimate on each progression bounds its integrated numerator by $\Theta(t e^{2rH})$ to the power of its number of sites. Combining the groups gives (4). [Full progression and Gaussian calculation](choosing-one-power-in-every-block-of-equal-size.md#a-fourier-bound-on-all-the-block-boundaries-at-once)

The right side of (4) is increasing in $H$. Evaluate it at $h$ and take $r$ nearest to $1/(2h)$. By Poisson summation the loss per internal edge below $h$ is

```math
 \frac1r\ln\frac{\Theta(\kappa r e^{-2rh})}{\Theta(\kappa r)}.
```

Here $\kappa\gg q$, so $\kappa r e^{-2rh}\gg q/h$ for small $h$. The bound $\ln\Theta(Y)\le 2e^{-Y}/(1-e^{-3Y})$ yields (1). At the even middle layers any fixed $c<(1-1/\sqrt3)/\mathrm e$ works in the sharper error $O_c(e^{-c/h})$. In particular, at every eligible sufficiently large prime and for every profile with $q/(\ln\ln a/\ln a)^3\to\infty$, each residue has probability at most

```math
       \exp\left[-(9/4-o(1))(a-l)(\ln\ln a/\ln a)^3\right].
```

Use the degree bound from the next section at a colliding input. If the full list is dissociated the probability is $\prod_i\binom{b_i}{s_i}^{-1}\le2^{-qa}$, using $\binom bs\ge(b/s)^s$ after complementation.

## A doubly logarithmic block size in the prime test

Take equal even block lengths $k$, omit the final incomplete block and put $m=\lfloor a/k\rfloor$, $Q_k=\binom{k}{k/2}$. Ask that every residue have at most $(Q_k-1)^m$ representations. This asks for $U\ge m\ln(Q_k/(Q_k-1))$. Put

```math
        h_k=\frac{\ln(Q_k/(Q_k-1))}{k-1}
                \sim 2^{-k}\sqrt{\frac{\pi}{2k}}.
```

For sufficiently large $k$, failure forces $H<h_k(1+O_c(e^{-c/h_k}))$ for every fixed $c<(1-1/\sqrt3)/\mathrm e$. Indeed evaluate (4) at $h=h_k(1+e^{-c/h_k})$ and use the preceding estimate with a slightly larger constant in its exponent. A collision-free prefix always passes. The degree bound on a colliding source gives $H\ge(9/4-o(1))(\ln\ln a/\ln a)^3$. Consequently the test passes unconditionally at every eligible sufficiently large prime for the least even $k$ at least

```math
             3\log_2\ln a-\tfrac72\log_2\ln\ln a .
```

Without upward rounding, the ratio of the asymptotic expression for $h_k$ to the stated height lower bound tends to $(4/9)\sqrt{\pi\ln2/6}<1$. Rounding up can only reduce $h_k$. A single fixed $k$ passing uniformly would give $|\Sigma_a(x)|\ge(Q_k/(Q_k-1))^{\lfloor a/k\rfloor}$ and close the positive-rate question. Whether any fixed $k$ suffices remains open. [Height lower bound and lift uniformity](common-roots-of-equal-subset-sums-of-increasing-integers.md#a-range-where-the-common-root-assertion-holds)

The factor $k-1$ has a matching arithmetic upper bound. Given any nontorsion unit of logarithmic measure below $h_k$, choose a unit $\gamma$ of no larger measure primitive modulo roots of unity in the unit group of $\mathbb Q(\gamma)$. This follows by dividing the class of the original unit by its content in the free part of the unit group of its field. Take $\alpha^k=\gamma$. Its relative degree over $\mathbb Q(\gamma)$ is exactly $k$, by taking the relative norm and using primitivity. In every block with exactly $s$ sites chosen, the $k$ lane subtotals sum to $s\sum_{j<m}\gamma^j$. Thus the other $k-1$ lane subtotals determine the last, for every fixed $1\le s<k$. At most $|\Sigma_m(\gamma)|^{k-1}$ different endpoints occur. The fixed-source lattice bound gives $U\le (k-1)m\ln M(\gamma)+O_{\gamma,k}(\ln(2m))$. At the middle layer, this produces failures for sufficiently large $m$ at every reducing prime of eligible order. Split primes provide a positive proportion in every sufficiently large dyadic interval for fixed $k,\gamma$. [Primitive radical, lattice count and prime-order argument](choosing-one-power-in-every-block-of-equal-size.md#independent-powers-in-the-converse-construction)

## Two explicit fixed block sizes

For $1-1/\sqrt3\le v\le 2/3$ and $|z|\le\pi/2$ one has $1-v+v\cos z\le e^{-vz^2/2}$. Indeed the upper quartic Taylor polynomial for the cosine is bounded by the lower cubic Taylor polynomial of the exponential in $vz^2/2$ provided $v/8-v^2\pi^2/192\ge1/24$. The left side is increasing throughout this interval and exceeds $1/24$ at its lower endpoint. Thus a matching with $P_t\le(1-v)^t$ contributes a Gaussian coefficient $\pi^2v/2$ on each of its edges.

Choose two sites in every four positions. An outer matching on edges $01,23$ has $v=1-1/\sqrt3$ by (2). On the inner edge $12$ alone there are exactly two equal-bit configurations among six, so one can take $w=2/3$. Combine the outer and inner bounds with respective powers $w/(v+w)$ and $v/(v+w)$. Then (3) holds with $\kappa=\pi^2vw/[2(v+w)]$. At $r=10$ this gives $t=(6+\sqrt3)/10$. If $M(\alpha)\ge1.071$, then $t<0.774$ and $t M(\alpha)^{20}>3.04$. The three positive modes $j=1,2,3$ already give $\Theta(0.774)>2.014$, and $1+2e^{-3.04}/(1-e^{-9.12})<1.096$. The rational comparison $(2014/1096)^3>(6/5)^{10}$ now proves $U>m\ln(6/5)$. Thus a residue with more than $5^m$ representations forces $M(\alpha)<1.071$, while $1<M<(6/5)^{1/3}=1.0626585\ldots$ suffices to construct failures.

Choose three sites in every six consecutive positions. A single residue with more than $19^m$ representations forces

```math
 M(\alpha)< (20/19)^{1/5}e^{2\cdot10^{-12}} < 1.010311459321.
```

Conversely any unit with $1<M<(20/19)^{1/5}=1.0103114593179\ldots$ supplies failures by the preceding construction. Here $P_1=2/5$, $P_2=1/5$ and $P_3=0$. Thus $v=1-1/\sqrt5$ works on either alternating matching, giving $\kappa=\pi^2v/4>1.36$. Put $h=\ln(20/19)/5+2\cdot10^{-12}$ and $r=49$. Then $98h<1.006$ and $e^{1.006}<2.74$, so $Y=\kappa r e^{-2rh}>24.2$. The loss per internal edge is at most $2e^{-24.2}/[49(1-e^{-72.6})]<1.4\cdot10^{-12}$. Thus $H\ge h$ would give $U>m\ln(20/19)$, proving the claim. The finite numerical bounds use the alternating series through the cubic term for $\ln(1+1/19)$ and Taylor bounds for the exponential.
