# The exact density of masks with exponentially bounded ordinary subset fibers

Fix a real $K\ge1$ and put $z=1/K$. For a finite list $(v_i)$ in an abelian group, a set of positions $J$, and an endpoint $y$, write
```math
 P_{J,y}(u)=\sum_{S\subseteq J:\;\sum_{i\in S}v_i=y}u^{|S|}.
```
The empty set contributes one to $P_{J,0}$. Say that $J$ satisfies the weighted bound if $P_{J,y}(z)\le1$ at every endpoint. This condition passes to subsets of $J$.

Use the list of powers $1,\alpha,\ldots,\alpha^{m-1}$ of a nontorsion algebraic unit. Let $B_m(\alpha,K)$ be the largest size of a mask satisfying the weighted bound, and put
```math
 b_K(\alpha)=\lim_{m\to\infty} B_m(\alpha,K)/m
            =\inf_{m\ge1} B_m(\alpha,K)/m.
```
The limit exists by subadditivity. Intersect a feasible mask with two consecutive intervals and rescale the second interval by the inverse of its first power.

For any integer schedule $t=t(n)\to\infty$ with $t=o(n)$, write $r_{n,t,K^t}$ for the largest mask on which every endpoint has at most $K^t$ representations of size exactly $t$. Then
```math
 \lim_{n\to\infty}\frac{r_{n,t,K^t}(\alpha)}n=b_K(\alpha),
 \qquad
 \rho(t,K^t)=\inf_{\alpha} b_K(\alpha).                                     \tag{1}
```
In the second equality $n=\lceil\log_2p\rceil$ and $\rho$ is the supremum of the thresholds $\delta$ for which the primes with $r_{n,t,K^t}(x)<\delta n$ at some multiplier $x\in\mathbb F_p^\times$ of order at least $n$ have relative density zero among primes. The infimum is over all nontorsion algebraic units. At $K=1$ a weighted fiber counts all subsets in it, so $B_m$ is exactly the ordinary binary dissociated rank. For every fixed $K>1$, (1) determines the constant that previously lay between the dissociated-rank and entropy bounds. The uniform positivity of this constant remains open. [Previous bounds and equivalence to the Mahler gap](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md)

## From one cardinality to all local weights

Here is a finite bound for arbitrary lists. Fix an integer $a\ge1$ and use disjoint tiles of $a$ consecutive positions. Call a tile bad if the restriction of $J$ to it violates the weighted bound. Among fiber polynomials on at most $a$ sites, all values at $z$ greater than one are at least $1+\varepsilon$, where $\varepsilon=\varepsilon(a,K)>0$ can be chosen independently of the group. Indeed the degree is at most $a$, the coefficients are integers bounded by $\binom aj$, and the constant coefficient is zero or one. If the finite set of violating polynomial values is empty there are no bad tiles. For integral $K$ one may take $\varepsilon=K^{-a}$ by clearing the denominator.

Suppose the sole hypothesis on $J$ is that each of its cardinality-$`t`$ fibers has size at most $K^t$. For all sufficiently large $t$ depending only on $a,K$, the number of bad tiles is less than
```math
           t+\left\lceil t(1+\varepsilon)/\varepsilon\right\rceil.             \tag{2}
```
To see this, reserve the last $t$ bad tiles. From each remaining bad tile choose an endpoint with fiber polynomial $P_i$ and sample a subset in that fiber, giving it probability $z^{|S|}/P_i(z)$. Make these choices independently across tiles. Its cardinality $X_i$ satisfies
```math
 \frac{\varepsilon}{1+\varepsilon}\le\mu_i=\mathbb EX_i\le a,
 \qquad \mathop{\mathrm{Var}}(X_i)\le a\mu_i .
```
The lower bound uses the fact that at most one witness is empty. If (2) fails, the sum of the available means reaches $t$. For $t$ large, take the first $k$ tiles whose total mean reaches $t-3\sqrt{at}-a$. Their total mean lies between $t-3\sqrt{at}-a$ and $t-3\sqrt{at}$, their total variance is at most $at$, and $k\ge t/(2a)$ whenever $3\sqrt{at}+a\le t/2$.

With probability at least $3/4$, the combined cardinality is within $2\sqrt{at}$ of its mean. Thus some integer $s$ between $t-5\sqrt{at}-a$ and $t$ has probability at least $3/(4(t+1))$. Every such combined choice has the same endpoint. Disjoint supports distinguish all choices; at size $s$ each has sampling probability $z^s/\prod_{i=1}^k P_i(z)$. The fiber at this layer therefore has size at least
```math
       \frac{3}{4(t+1)}(1+\varepsilon)^{t/(2a)}K^s .
```
This exceeds $K^t$ as soon as
```math
       \frac{t}{2a}\ln(1+\varepsilon)>
        (5\sqrt{at}+a)\ln K+\ln(2(t+1)).                                     \tag{3}
```
Each reserved bad tile contains at least one site of $J$. Append the same $t-s$ sites, chosen one per reserved tile, to each witness. The resulting distinct subsets have cardinality exactly $t$ and still share an endpoint. This contradicts the cardinality hypothesis and proves (2).

## Density and transfer to prime cycles

On a native power list, every good $a$-tile contains at most $B_a(\alpha,K)$ sites of $J$, by translation and invertible rescaling of the powers. Equations (2) and (3) therefore give
```math
 r_{n,t,K^t}(\alpha)\le
   \lfloor n/a\rfloor B_a(\alpha,K)
   +a\bigl(t+\lceil t(1+\varepsilon)/\varepsilon\rceil\bigr)+a .
```
The final $a$ covers the trailing partial tile. A weighted-good mask bounds the cardinality-$`t`$ count by $K^t$ even when $t$ exceeds the mask size. Hence $r_{n,t,K^t}(\alpha)\ge B_n(\alpha,K)$. Let $n$ grow at fixed $a$, then take the infimum over $a$. This proves the native equality.

The finite estimate also permits growing tile widths. For a fixed integer $K\ge2$ and any $0<c<1/2$, one may take
```math
 a=\left\lfloor c\min\{\log_K t,\log_K(n/t)\}\right\rfloor
```
once $a\ge1$. Indeed $K^a\le t^c$ and $K^a\le(n/t)^c$. The former gives (3) since $a=O(\ln t)$ and $\ln(1+K^{-a})\ge K^{-a}/2$. The latter gives $atK^a=o(n)$ since $a=O(\ln(n/t))$. These error bounds hold for every geometric list over a field, uniformly in the multiplier.

For the lower bound in prime cycles, use simultaneous sparse lifting at $t=o(n)$. Outside a relative-density-zero set of primes, for every eligible multiplier $x$, either the cardinality-$`t`$ partition is discrete or all cardinality-$`t`$ equalities coincide with those at a single nontorsion unit $\alpha$ which may depend on $p,x$. In the second case any native weighted-good mask transfers its cardinality-$`t`$ bound. In the first case the whole mask qualifies. Thus $r_{n,t,K^t}(x)/n\ge\inf_\alpha b_K(\alpha)$ everywhere on the remaining primes. The lifting only tests signed differences of weight at most $2t$. [Sparse lifting and the cyclotomic exclusion at this order cutoff](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md#all-sparse-equalities-lift-at-the-same-mark)

For the reverse inequality, fix $\alpha$ first. On a positive lower relative density of primes splitting completely in its splitting field there is a reduction $x$ of order exceeding $\sqrt p/(\ln p)^2$. Every equality at $\alpha$ reduces to an equality at $x$. Every feasible modular mask is therefore native feasible at the same cardinality, and $r_{n,t,K^t}(x)\le r_{n,t,K^t}(\alpha)$. Any threshold exceeding $b_K(\alpha)$ fails on this positive lower density. Taking the infimum over fixed units finishes (1). [Split primes with large order](the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)

## Exact preservation under full-degree radicals

If $[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=q$, then $b_K(\alpha)=b_K(\alpha^q)$. Write $\gamma=\alpha^q$, partition the positions by residue modulo $q$, and let $m_r$ be the number in class $r$. A subset endpoint has the unique expression $\sum_{r=0}^{q-1}\alpha^r y_r$ with $y_r\in\mathbb Q(\gamma)$, by linear independence. Its fiber polynomial factors into the product of the lane fiber polynomials at the $y_r$. If all lane bounds hold, their product is at most one. Conversely restriction to any lane inherits the weighted bound. The maxima therefore add exactly,
```math
                    B_n(\alpha,K)=\sum_{r=0}^{q-1} B_{m_r}(\gamma,K),
```
where $B_0=0$. Dividing by $n$ proves the assertion.

For example, suppose $\gamma$ has a positive real conjugate $\beta>1$ and $K\ge\beta/(\beta-1)$. At that conjugate every represented nonempty target $Y$ is positive. Weight a site in a witness by $\beta^i/Y$ and sum over deletions to obtain
```math
 P_{J,Y}(z)=z\sum_{i\in J:\,\beta^i\le Y}
            \frac{\beta^i}{Y}\,P_{J\setminus\{i\},Y-\beta^i}(z).
```
Here the polynomials count sums of powers of $\beta$, and $P_{J,0}=1$. The sum of the displayed weights is at most $\beta/(\beta-1)$ by the geometric series. Induction on the size of $J$ proves the weighted bound on the entire list. Every full-degree radical above $\gamma$ consequently has $b_K=1$ for this same $K$, independently of the radical degree. For the golden ratio one may take $K=3$, while the embedding box bounds $b_1$ by $\ln((1+\sqrt5)/2)/\ln 2<0.695$. [Size-biased deletion for ordinary subsets](positive-real-conjugates-bound-the-largest-ordinary-subset-fiber.md)

## The order of the source and multiplicity quantifiers

Let $Z_n(\alpha)$ be the largest number of positions on which no nonempty ordinary subset sums to zero. There is a finite $K_0(\alpha)$ such that, simultaneously at every width and every $K\ge K_0(\alpha)$,
```math
                         B_n(\alpha,K)=Z_n(\alpha)\ge\lceil n/2\rceil.          \tag{4}
```
Indeed a nonempty zero sum would put extra weight in the fiber already containing the empty word. Conversely, on a zero-sum-free mask, *every* ordinary representation of a nonzero target has no nonempty zero subsum. For a fixed unit the number of such representations with $s$ distinct sites is at most $C_\alpha^s$, uniformly in the target and width, by the primitive signed representation bound. Take $K_0=2\max(1,C_\alpha)$. The total mass of any nonzero fiber is then at most $\sum_{s\ge1}(C_\alpha/K)^s\le1$, and the zero fiber has mass exactly one. For the lower bound choose a real linear functional on the complex plane whose kernel misses all $n$ powers in a fixed complex embedding. At least $\lceil n/2\rceil$ have the same strict sign, so their nonempty sums cannot vanish. [Fixed-unit primitive representation bound and its dependence on degree and log Mahler measure](../2026-12-09/how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

Consequently,
```math
          \frac12\le\inf_\alpha\sup_{K\ge1}b_K(\alpha)\le\frac35.               \tag{5}
```
For the upper bound take a root of $1+X+X^3$. This irreducible cubic has a real root in $(-1,0)$, so its roots are nontorsion units. A feasible mask contains no translate of $`\{0,1,3\}`$. A run of occupied sites has length at most three. After a run of length at least two, the second site following its last one must be empty, as must the first. A singleton run is followed by at least one empty site. Append two empty sites at the right boundary to count each run with its following gap. Every such piece has occupied fraction at most $3/5$, which gives $Z_n\le 3(n+2)/5$. This proves (5).

The order of optimization in (1) asks for one finite $K$ for all units. If the Mahler gap fails, (1) and the one-cardinality criterion give $\sup_{K\ge1}\inf_\alpha b_K(\alpha)=0$, while (4) gives a half-density mask at a finite threshold for each individual unit. Thus even the unconditional simultaneous-in-width conclusion (4) leaves a precise exchange of quantifiers to resolve.
