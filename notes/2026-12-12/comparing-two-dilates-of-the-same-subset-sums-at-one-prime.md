# Comparing two dilates of the same subset sums at one prime

Let $n=\lfloor\log_2p\rfloor$, $m=\lfloor n/2\rfloor$. Take a mark $y\in\mathbb F_p^\times$ of odd order $L>p^{1/3}$ and put $x=y^{(L+1)/2}$. Then $x^2=y$, and $x,y$ generate the same subgroup. Let $S=A_m(y)$ be the ordinary subset sums of $1,y,\ldots,y^{m-1}$, including zero. Two sumsets use exactly the same $S$:
```math
                S+xS=A_{2m}(x),\qquad S+y^m S=A_{2m}(y).
```
The first identity groups the even and odd powers, the second splits a word in the middle.

**If Lehmer's conjecture fails, for every $a>0$ there are constants $c,\eta>0$ such that, in every sufficiently large dyadic interval $[2^n,2^{n+1})$, at least a proportion $\eta$ of its primes admit a mark as above with**
```math
         |S|\lt e^{am},\qquad
         |S+xS|=|S|^2,\qquad
         |S+y^m S|\le e^{-cm}|S|^2.                         \tag{1}
```
In particular the map $(u,v)\mapsto u+xv$ is injective, while the other sum map has average fiber size at least $e^{cm}$ on its image. This is a finite additive criterion. It suffices to prove that for some fixed $a>0$, on a density-one set of primes, the first two conditions imply $|S+y^m S|\ge e^{-o(m)}|S|^2$ uniformly over the eligible marks. Conversely Lehmer implies this assertion: the ordinary binary support grows at a fixed exponential rate on a density-one set at high-order marks. The finite-field theorem gives this at natural width, and splitting into two halves gives it also at $m$ (with a possible single leftover bit). [Published finite-field theorem, Theorem 4](https://arxiv.org/pdf/1810.13363)

There is also an unconditional range. For every $a>\log\lambda$, where $\lambda=1.1762808\ldots$ is Lehmer's degree-ten Salem number, (1) and the spectral separation below already occur on a positive proportion of primes in every sufficiently large dyad. Simply use this fixed seed, since $\log\lambda<(\log2)/2$. For example $a=0.163$ is covered by the rational upper bound $\lambda<1177/1000$. Thus a uniform comparison would have to work at an exponent below this range. [Degree-ten seed and root check](verify_one_step_subset_sum_spectrum.py)

There is a small illustration with $p=5171$, $m=6$, $x=27$ and $y=729$. Both marks have order $235$. The $64$ binary words for $S$ give $38$ distinct values. All $38^2=1444$ ordered pairs give distinct sums in $S+27S$, while $S+729^6S$ has $402$ values. At width $12$ the two angular counts from (2) are $80$ and $20$. [Exact finite check](verify_ordinary_angular_annuli.py)

## Choosing a seed and separating the two dilates

Assume failure of the gap. Choose a fixed nontorsion unit $\beta$ with $H=\log M(\beta)<\min(a,(\log2)/2)$. Extract square roots within $K=\mathbb Q(\beta)$ as long as possible. Each root still generates $K$, remains an algebraic unit, and has half the log measure. This terminates by bounded-degree height finiteness. Keep the resulting seed and write $Y_v=|A_v(\beta)|$. The elementary conjugate box gives $\log Y_v\le vH+O_\beta(\log(v+1))$.

There is a signed word relation, since $Y_v<2^v$ eventually. Remove its least power so the constant term is nonzero. For every sufficiently large $b$, shift this relation by $b-1$. Its first site alone is in the first half of a $2b$-site word. Its positive and negative parts give a collision between two distinct pairs in $A_b(\beta)^2$, since their first coordinates differ by $\pm\beta^{b-1}$. Thus $Y_{2b}<Y_b^2$ for all sufficiently large $b$. Take a fixed large $h$ with
```math
               Y_{4h}\lt Y_{2h}^2,\qquad
               (2h)^{-1}\log Y_{2h}<\min(a,(\log2)/2).
```

For each large $n$, take the largest prime $q\le n/(4h)$. The prime number theorem gives $n=4hq+r$ with $r=o(q)$ and $r\ge0$. Let $\alpha^{2q}=\beta$, choosing a $`q`$th root of a fixed square root of $\beta$. The extension degrees over $K$ of $\alpha$ and $\alpha^2$ are $2q$ and $q$ for all large $q$. Indeed the first square root has relative degree two. For either fixed seed $u=\beta$ or $u=\sqrt\beta$ in its field $F$, $T^q-u$ is irreducible for all large prime $q$. If a root had relative degree $0<j<q$, its norm would have $`q`$th power $u^j$, forcing $u$ to be a $`q`$th power in $F$ by Bezout. Bounded-degree height finiteness excludes this for all sufficiently large $q$.

For a full relative degree $Q$ and $z^Q=\beta$, the residue classes of the exponents modulo $Q$ give independent coordinates over $K$. Thus at width $bQ+t$, $0\le t<Q$, the ordinary support is exactly $Y_b^{Q-t}Y_{b+1}^t$. In particular, with $y'=\alpha^2$,
```math
     \log|A_m(y')|=q\log Y_{2h}+o(q),\qquad
     \log|A_{2m}(y')|=q\log Y_{4h}+o(q).
```
Moreover $[K(\alpha):K(y')]=2$, so $A_m(y')+\alpha A_m(y')$ has size exactly $|A_m(y')|^2$. The strict inequality for $Y_{4h}$ now gives all three assertions in (1) natively, with a fixed positive exponential margin. The primes in the next paragraph transfer them simultaneously.

## Odd order and simultaneous reduction

Over the fixed field $K(i)$, the rank-one torsion-free group generated by $\beta$ has odd order after reduction at a positive natural density of prime ideals. This follows from the density formula of Debry and Perucca, with $\ell=2$ and $i$ in the field. Degree-one prime ideals have relative density one. Each rational prime has at most $[K(i):\mathbb Q]$ ideals above it, so a positive lower proportion of rational primes in each large dyad admits a degree-one reduction of $\beta$ of odd order. [Debry and Perucca, Theorem 2](https://arxiv.org/pdf/1312.6620)

Write $X=2^n$. The primes where some such reduction has order at most $(2X)^{1/3}$ divide the product of the nonzero norms of $\beta^j-1$ for $j\le(2X)^{1/3}$. This product has log size $O_\beta(X^{2/3})$. Discard these primes, and those satisfying $p\equiv1\pmod q$, the latter contributing $O(X/(q\log X))$ by Brun–Titchmarsh. In the odd subgroup generated by the reduction of $\beta$, exponentiation by $2q$ is bijective. Take $x$ to be the unique $`2q`$th root there and $y=x^2$. Both have precisely the order of the reduced seed.

The monic binomials defining the full-degree extensions allow reduction of $\alpha$ to $x$ and $\alpha^2$ to $y$. For each of those two native radicals, choose one ordinary word per endpoint at width $n$. The counts for the two lists are respectively $Y_{2h}^{2q}e^{o(q)}$ and $Y_{4h}^q e^{o(q)}$. Both are less than $X^{1/2-\epsilon}$ for some fixed $\epsilon>0$. A nonzero endpoint difference, or a one-step edge difference $zu-v$, has absolute norm whose logarithm is $O_\beta(n\log n)$. Indeed the degrees are $O_\beta(n)$, the polynomials have width at most $n+1$ with bounded coefficients, and the log measure of either full-degree radical is $H$. Excluding all rational prime divisors of these nonzero norms costs $O_\beta(X^{1-2\epsilon}n\log n)=o(X/\log X)$ primes. This preserves all vertices and edges on both lists, and both subset-sum sets at every smaller width. It completes the proof of (1).

## A simultaneous change in angular eigenvalue counts

For each mark $z$, on the nonzero ordinary width-$`n`$ endpoints use the symmetric walk with steps $z,z^{-1}$ killed on exit. Let $B_n(z)$ count eigenvalues with angles in $(\pi/(2(m+1)),\pi/(m+1)]$, with multiplicity. Under failure of Lehmer one can choose the same $h$ and prime pairs above so that for some $c'>0$,
```math
       \frac{B_n(x)}{\sqrt{|A_n(x)|}}
              \ \ge\ e^{c'n}\,
       \frac{B_n(x^2)}{\sqrt{|A_n(x^2)|}} .                     \tag{2}
```
Both supports remain below $e^{an}$. Thus uniform subexponential change in this direction under the single operation of squaring on slow odd-order marks would also suffice for the gap.

For the fixed seed and width $2b$ let $C_j$ count starting values $u$ such that $u,\beta u,\ldots,\beta^ju$ all belong to $A_{2b}(\beta)$, **including zero**. Set
```math
              g(b)=\frac{\log C_b-\frac12\log Y_{2b}}{2b}.
```
This is positive for every sufficiently large $b$, since $C_b\ge Y_b>\sqrt{Y_{2b}}$. Also $g(b)\to0$. Here is a direct bound on the starts. Write a start as $v+\beta^b u$ with $u,v\in A_b(\beta)$. At each expanding conjugate $\rho$, the terminal condition $\beta^b(v+\beta^bu)\in A_{2b}(\beta)$ bounds $|u(\rho)|$ by a constant depending only on $\rho$, by subtracting $\rho^b v(\rho)$ and dividing by $\rho^{2b}$. At contracting places membership in $A_b$ gives a fixed bound, and at neutral places it gives a bound $b$. Integral norm separation in cells of side $1/2$ leaves at most polynomially many $u$. Thus $`C_b\le Y_b\mathop{\mathrm{poly}}_\beta(b)`$. Submultiplicativity gives convergence of $b^{-1}\log Y_b$, so $(2\log Y_b-\log Y_{2b})/b\to0$. This proves the limit. Accordingly one can choose $h$ arbitrarily large with $g(h)>g(2h)$, by considering $b,2b,4b,\ldots$. Use such an $h$ in the preceding construction. [Fixed-unit carry estimate](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md)

Here is the native count needed at the possibly incomplete last block. Let $z^Q=\beta$ have full relative degree, $n=2bQ+t$ with $0\le t=o(Q)$ and fixed $b$. Write $k=\lfloor n/2\rfloor$. Then
```math
       \log B_n(z)=Q\log C_b+o(Q).
```
For the upper bound each eigenvalue in the cumulative interval can be charged to a different start of $k$ vertices, by the path spectrum. Write a start in its $Q$ coordinates. All initial coordinates with indices $a\ge t+1$ must belong to the width-$`2b`$ support. At times $0,Q,\ldots,(b-1)Q$ each returns to index $a$ after multiplication by successive powers of $\beta$. At time $bQ-1\le k-1$ it reaches index $a-1\ge t$ with multiplier $\beta^b$. Thus it belongs to the $C_b$ possible starts. The other at most $t+1$ coordinates have at most $Y_{2b+1}$ choices each. This gives $C_b^{Q}e^{o(Q)}$ as an upper bound.

For the lower bound use the subgraph on the width-$`2bQ`$ vertices. At $k=bQ$ its number of paths with at least $k$ vertices is $(C_{b-1}-C_b)C_b^{Q-1}$. For $k=bQ+s$ with $1\le s=\lfloor t/2\rfloor=o(Q)$ it is $(C_b-C_{b+1})C_b^{Q-s}C_{b+1}^{s-1}$. These formulas follow by taking the difference in the numbers of starts of $k$ and $k+1$ vertices in the aligned coordinate product. Both prefactors are positive since the monomial path has at least $b+1$ vertices. Principal-submatrix interlacing now gives at least $C_b^{Q}e^{-o(Q)}$ eigenvalues in the cumulative interval at width $n$. At least a third lie in its outer angular half by the annular comparison. [Aligned radical path count](half-window-eigenvalues-under-a-radical-extension.md) · [Annular comparison](locating-an-annular-eigenvalue-excess-from-ordinary-subset-sum-growth.md#an-angular-annulus-on-the-ordinary-graph)

It follows that $n^{-1}\log(B_n(z)/\sqrt{|A_n(z)|})\to g(b)$. Use $(Q,b)=(2q,h)$ at $x$ and $(Q,b)=(q,2h)$ at $x^2$. The simultaneous reduction just proved preserves both graphs. The strict choice $g(h)>g(2h)$ yields (2) on a positive proportion of primes in each sufficiently large dyad. The remaining finite inequality is open even with the exact injectivity condition in (1).
