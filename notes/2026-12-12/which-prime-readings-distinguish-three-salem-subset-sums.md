# Which prime readings distinguish three Salem subset sums

Let $K=\mathbb Q(\beta)$ for a fixed Salem number $1<\beta<2$, let $d=[K:\mathbb Q]$, and write $H=\log\beta$. Form the set $A_n$ of distinct sums of subsets of $1,\beta,\ldots,\beta^{n-1}$. Draw three independent uniform elements $X_0,X_1,X_2$ from this set. At each of finitely many distinct residue-degree-one primes of $K$, record one of the three pair differences, reduced modulo that prime. The choice of pair can vary from prime to prime. Give a prime above $p$ weight $\log p$, and write $W$ for the total weight.

Every nonnegative Rényi entropy of this record, including log support, Shannon entropy and min-entropy, is within $O_\beta(\log(2n))$ of

```math
 C=\min\{2nH,\ W,\ nH+W-E\}.
```

The correction $E$ can be recovered from approximation of three prescribed directions by a single projective point. Moreover, one can choose the pair read at each successive prime so the entropy is within $O_\beta(\log(2n)+\max\log p)$ of $\min(2nH,W)$. Independent uniformly random choices of pair also give this value up to a quantified error below. For fair binary masks, multiplicities in $A_n$ enter through a separate, explicitly bounded term.

## Projective approximation at the prescribed primes

Use coordinates $u=X_1-X_0$, $v=X_2-X_0$. The three possible readings $u,v,u-v$ have respective kernel directions $(0:1),(1:0),(1:1)$. At a marked prime $\mathfrak p$ let $L_{\mathfrak p}$ be the prescribed kernel direction. For $l=(a:b)\in\mathbb P^1(K)$ let $D=a\mathcal O_K+b\mathcal O_K$ and use the field-normalized logarithmic height

```math
 h(l)=\sum_{\sigma:K\hookrightarrow\mathbb C}\log\max(|\sigma a|,|\sigma b|)-\log N(D).
```

Complex places occur twice. The expression is unchanged by scaling and is nonnegative by the product formula. Reduce $l$ after locally dividing by a generator of $D$. Let $S(l)$ be the sum of the weights of primes where the resulting direction equals $L_{\mathfrak p}$. Set $E=\max_l(S(l)-h(l))$. The maximum exists by finiteness of the points of bounded height in a fixed number field.

For distinct points $l,l'$ the total weight of primes where their reductions coincide is at most $h(l)+h(l')+d\log2$. Indeed their determinant generates an ideal contained in $DD'$ times the product of these primes. At each embedding the determinant is bounded by twice the product of the two local maximum norms. In particular,

```math
 [S(l)-h(l)]+[S(l')-h(l')]\le W+d\log2.
```

Thus at most one point can have score greater than $(W+d\log2)/2$. A loss of $s$ from the ideal value $\min(2nH,W)$ in the capacity formula occurs precisely when the best score exceeds $\max(nH,W-nH)$ by $s>0$. A loss exceeding $d\log(2)/2$ identifies a unique exceptional direction above the midpoint threshold.

## Counting all possible ambiguities

Put $B_\sigma=4n\max(1,|\sigma\beta|)^{n-1}$, $V=\prod_\sigma B_\sigma$. Denote by $B$ the set of pairs whose two coordinates have size at most $B_\sigma$ at each embedding. Let $\Lambda\subset\mathcal O_K^2$ be the kernel of the simultaneous readings. Chinese remaindering gives it index $e^W$. If $L=|\Lambda\cap B|$, then

```math
 L\asymp_K\max\{1,\ V^2 e^{-W},\ V e^{-W+E}\}.
```

For the contribution on $l=(a:b)$ the scalars $k$ with $(ka,kb)\in\Lambda$ form the fractional ideal $D^{-1}\prod_{l\bmod\mathfrak p\ne L_{\mathfrak p}}\mathfrak p$. The scalar box has volume divided by the covolume of this ideal equal, up to a field constant, to $R=Ve^{-W+S(l)-h(l)}$. Distinct scalar points differ by a nonzero ideal element whose absolute norm is at least the ideal norm. After dividing by the radii of the scalar box, their distance in the maximum norm is at least $R^{-1/d}$. Volume packing bounds the count by $(1+2R^{1/d})^d$. For a lower bound, some translate of half the scalar box contains at least its volume divided by the ideal covolume many lattice points, by averaging on a fundamental domain. Subtracting one of them puts the distinct differences into the centered box. The origin handles ratios below one. The same half-box argument in two coordinates gives $L\gg_K V^2 e^{-W}$.

If $\Lambda\cap B$ is contained in a line, its scalar count proves the remaining upper bound. Otherwise take two $K$-independent pairs from it. Multiply each by every member of a fixed integral basis of $K$. The resulting $2d$ vectors generate a full-rank sublattice of $\Lambda$ whose fundamental parallelotope lies in $c_K B$. For each coset of this sublattice in $\Lambda$, packing its translated cells into $(1+c_K)B$ bounds the number from that coset inside $B$. Summing over cosets gives $`L\ll_K \mathop{\mathrm{vol}}(B)/\mathop{\mathrm{covol}}(\Lambda)\ll_K V^2e^{-W}`$. This proves the count, including when $W$ is much larger than $2nH$.

## From lattice counts to ordinary subset sums

Write $N=|A_n|$. The real sums start at zero, end at $\sum_{j<n}\beta^j$ and have successive gaps at most one. Indeed at the next stage the set is the union of the old one and its translate by $\beta^n$, whose starting point is at most one past the previous maximum since $\beta\le2$. This gives $N\ge\beta^n$. In the embedding box distinct algebraic integers have nonzero difference of absolute norm at least one. The resulting packing bound gives $N\ll_K V$ and $|\mathcal O_K^2\cap 2B|\ll_K V^2$. In particular $\log N$ and $\log V$ both equal $nH+O_\beta(\log(2n))$.

In any given record, the possible pairs $(u,v)$ differ by points of $\Lambda\cap B$, so there are at most $L$ pairs. For each one, fixing $X_0$ fixes both other endpoints. The maximum record probability is at most $L/N^2$. Conversely, select a representative pair for each attained record. Adding every member of $\Lambda\cap B$ to each representative yields distinct points of $\mathcal O_K^2\cap 2B$, because the records distinguish the cosets. The support size is at most $O_K(V^2/L)$. These two bounds sandwich all the stated entropies and prove the formula.

For fair binary masks let $\mu_n$ be the endpoint law and $\rho_{3,n}=\sum_x\mu_n(x)^3$. The probability of any difference pair $(u,v)$ is at most $\rho_{3,n}$ by Hölder applied to $\mu_n(x)\mu_n(x+u)\mu_n(x+v)$. The record has the same support as before. Therefore, with $R_q$ any of its stated entropies,

```math
 C-[2nH+\log\rho_{3,n}]-O_\beta(\log(2n))
 \le R_q\le C+O_\beta(\log(2n)).
```

For small $H$, the term in brackets is at most $n(2H^2/3+O(H^3))$ by the three-word collision estimate. For fair masks the argument also applies to an arbitrary fixed nontorsion algebraic unit $\alpha$, with $K=\mathbb Q(\alpha)$ and $H=\log M(\alpha)$. Indeed $\log V=nH+O_\alpha(\log(2n))$ holds in any signature, the support upper bound uses only the volume packing, and Hölder supplies the probability upper bound without any real gap estimate. The field constants in the logarithmic errors still depend on the fixed source. [Three-word collision estimate](quadratic-excess-in-three-word-binary-collisions.md)

## Choosing one difference at each prime

Index the primes in any fixed order and write $w_i=\log p_i$, $L_0=\max_i w_i$ for a nonempty list of $k$ primes. After $j$ choices put $D_j(l)=S_j(l)-h(l)-W_j/2$, where $W_j$ is the weight seen so far, and $c_0=d\log(2)/2$. At most one $l$ has $D_j(l)>c_0$. If there is such a point, choose a direction different from its reduction at the next prime. This decreases its centered score by $w_{j+1}/2$, while every other score grows by at most this amount. Starting with $D_0(l)\le0$, induction gives

```math
 E-W/2\le c_0+L_0/2
```

at every prefix. Since $\max(nH,W-nH)\ge W/2$, the entropy formula gives the claimed rate for these choices.

There is also a field-independent rule. Draw each of the three directions independently with probability $1/3$. For $x\ge0$,

```math
 \Pr\{E-W/2>c_0+L_0+x\}\le k\exp[-2(\log2)x/L_0].
```

To see this, on the event in braces take the start $j$ of the terminal run of times with $\max_lD_i(l)>c_0+L_0/2$. The maximizing point at each such time already exceeded $c_0$ at the preceding time. Uniqueness therefore fixes the same point throughout the run. At the start it has score at most $c_0+L_0$. Conditional on all choices through any proposed start $j$, the maximizing point there is fixed. For that point the next increment is $w_i/2$ with probability at most $1/3$ and $-w_i/2$ otherwise. Its exponential moment at $t=2\log(2)/L_0$ is at most one, since $(e^{tw_i/2}+2e^{-tw_i/2})/3\le1$. Markov's inequality and a union over the $k$ possible starts prove the bound. For polynomially many primes of polynomial size, a loss $O_\beta((\log(2n))^2)$ therefore suffices with probability $1-n^{-A}$ for any fixed $A>0$, with the implicit constant also depending on $A$ and the polynomial bounds.

The result locates the capacity for a fixed Salem source. Its leading term contains $\log\beta$; establishing a uniform positive lower bound for this number is the outstanding Salem gap.
