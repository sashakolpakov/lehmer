# What a small interlaced binary sum determines about its root

Write $A_n(x)$ for the subset sums of the first $n$ powers of $x$, starting with $1$, and put $m=\lfloor(\log_2 p)/2\rfloor$. In $\mathbb F_p$ retain $y$ of odd order greater than $p^{1/3}$ with $0.18m\le\log|A_m(y)|\le0.20m$. Let $J$ be a power of two in $2\le J\le m^2$, choose any $w$ satisfying $w^J=y$, and put $S=A_m(y)$ and $T=A_{Jm}(w)$.

On a density-one set of primes, if $|T|<|S|^2$, the observed $w$ lifts to a unit $v$ in exactly the field of the lift $u=v^J$ of $y$. This applies in particular when $|T|\le p^{0.14}$. At that threshold the full width-$`Jm`$ binary partition transfers, and $J\log M(v)<0.197$ for all sufficiently large primes. All the assertions below hold simultaneously over the indicated marks, roots and spacings. No uniform positive lower bound for $\log M(v)$ is obtained.

## Comparing the complete word to a marked algebraic root

Take $X=2^j\le p<2X$. Use the ordinary-word transfer to choose a marked irreducible polynomial $P$ for $y$. Its native support agrees with $S$, its degree is $d\le\lceil0.20m/\log 2\rceil$, and its root has log Mahler measure below $0.204$. The catalog of these $P$ has at most $\exp(0.059m+o(m))$ members. For each $P,J$ take every monic irreducible integer factor $Q$ of $P(Z^J)$. A mark $w$ is a root of at least one such $Q$ modulo $p$. Fix a root $v$ of $Q$ and set $u=v^J$. Evaluation at $w$ maps $\mathbb Z[v]$ to $\mathbb F_p$ and takes $u$ to $y$. Both $v$ and $u$ are nontorsion units. [Ordinary transfer and measure bound](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#the-single-equation-lifts-simultaneously-for-growing-exponents) · [Bounded-measure catalog](how-filling-in-the-missing-powers-expands-ordinary-subset-sums-in-a-prime-cycle.md#counting-collisions-in-eight-residue-classes)

Let $e=[\mathbb Q(v):\mathbb Q(u)]$. The absolute height identity gives $J\log M(v)=e\log M(u)$. Also $e$ is a power of two. Over $\mathbb Q(u)$, adjoining the $`J`$th roots of unity gives an extension of power-of-two degree. Over that field the splitting field obtained by adjoining one $`J`$th root of $u$ has degree dividing $J$, since each automorphism acts on the root by a $`J`$th root of unity.

Take one representative per distinct native endpoint at width $Jm$, stopping at $2X$. Denote the list size by $L$. The absolute norm of a nonzero difference of two entries has logarithm at most

```math
       ed\log(Jm)+(Jm-1)\log M(v)
                  \le Jd\log(Jm)+0.204Jm.
```

Give each ordered pair of different entries weight $L^{-2}$. For fixed $P,Q,J$, the sum over dyadic primes of the weights of pairs whose norm is divisible by the prime is polynomial in $m$. Indeed the weights sum to at most one and the displayed bound controls the number of prime divisors of each norm. There are at most $J$ choices of $Q$ per $P,J$. Summing over the catalog and spacings excludes $O(X^{0.995})$ primes where any of these weights summed at one prime exceeds $X^{-0.951}$. This uses $0.951+0.059/(2\log 2)<0.995$.

At every remaining prime a collision upon reduction divides the associated norm. The uniform distribution on the list therefore has collision probability at most $1/L+X^{-0.951}$. By Cauchy–Schwarz,

```math
                |T|\ \ge\ \frac{L}{1+LX^{-0.951}},
       \qquad L=\min\{|A_{Jm}(v)|,2X\}.
```

If $|T|\le p^{0.95}$, this implies $L\le(1+o(1))|T|$, so the list exhausts the native endpoints. If $|T|\le p^{0.475}$, even one collision of distinct list entries would contribute $2/L^2>X^{-0.951}$ for all large $X$. The full partition then transfers exactly. This proof uses the factor marked by the observed $w$ throughout.

## The two-lane threshold and the degree bands

If $e\ge2$, the $|S|^2$ sums in $A_m(u)+vA_m(u)$ are distinct by independence of $1,v$ over $\mathbb Q(u)$. They are native endpoints of the complete word. Substituting $L\ge|S|^2$ in the preceding bound gives $|T|\ge |S|^2-|S|^4X^{-0.951}>|S|^2-1$ since $|S|\le e^{0.20m}$. Thus $|T|<|S|^2$ implies $e=1$. Equivalently, a collision between the two lanes expresses $w$ as a ratio of signed differences in $S$. Every intermediate power $v^a$ with $a\mid J$ generates the same field in this case.

At $|T|\le p^{0.14}$ the full native partition transfers. Let $G$ be the finite-width fair-binary bound defined by $\log|A_n(v)|\ge nG(\log M(v))$. Then

```math
      JG(\log M(v))\le 0.28\log 2+o(1).
```

For the numerical conclusion put $s=\log M(v)<0.204/J\le0.102$. In the Poisson expression for $G(s)$ the derivative of $s-G(s)$ is at most $4\sum_{n\ge1}A n^2e^{-An^2}$, where $A=\pi^2e^{-2s}>8$. This is bounded by $32\sum_{n\ge1}n^2e^{-8n}<0.011$, since $x e^{-x}$ decreases above one. Thus $G(s)\ge0.989s$ and $J\log M(v)<0.197$. [Finite-width Gaussian formula](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#a-uniform-upper-bound-for-the-mahler-measure-of-a-marked-lift)

If the mark also satisfies $|A_b(y)|\le e^{0.20b}$ at $b=\lfloor\sqrt m\rfloor$, the degree is $d=O(\sqrt m)$ and the catalog has size $\exp(O(\sqrt m))$. Use $X^{-1}\exp(m^{2/3})$ in the same weighted sieve. For $e=1,2,4$ the first $e$ lanes give at least $|S|^e$ distinct native endpoints. The native integral embedding box gives the upper bound $\log|T|\le (Jm-1)\log M(v)+O(ed\log(2Jm))$. One proves it by partitioning real and imaginary coordinates into cells of side $1/4$, since a nonzero integral difference in one cell would have norm smaller than one. If $e\ge8$, the first eight lanes alone give at least $|S|^8\ge e^{1.44m}$ distinct native endpoints. Consequently the following disjoint intervals distinguish the degrees for all large primes.

| Relative degree $e$ | Range of $`\log(\#T)/m`$, up to $o(1)$ at either endpoint |
| --- | --- |
| $1$ | $[0.18,0.204]$ |
| $2$ | $[0.36,0.408]$ |
| $4$ | $[0.72,0.816]$ |
| At least $8$ | $2\log 2+o(1)$ |

Without the short-prefix condition the same first-eight-lane argument gives $|T|>p^{0.95}$ when $e\ge8$. Failure of this lower bound therefore gives a root of logarithmic Mahler measure at most $0.816/J$ at the observed mark. This uses the power-of-two degree restriction even when the two-lane collision test does not fire.
