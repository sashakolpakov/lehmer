# Multiplicative energy of the set of slow prime-field multipliers

Fix $h\ge2$. There are $\delta,\kappa>0$ and a set of rational primes of relative density one with the following property. At such a prime let $n=\lfloor\log_2p\rfloor$, let $S_n(x)$ consist of the binary subset sums of $1,x,\ldots,x^{n-1}$, and put

```math
          A_p=\{x\in\mathbb F_p^\times:\ {\rm ord}_p(x)>(\log p)^2,
                                      \ |S_n(x)|\le p^\delta\}.
```

The set $A_p$ has a partition into classes of size $O((\log p)^2)$. Two elements are in the same class exactly when they have equal nonzero powers with exponents of absolute value at most $(\log p)^2$, for all sufficiently large primes in this set. Any $r\le 2h$ representatives $x_1,\ldots,x_r$ of distinct classes satisfy

```math
                 \prod_{j=1}^r x_j^{a_j}\ne1
             \qquad (0<|a_j|\le p^\kappa).
```

In particular, for every subset $A\subseteq A_p$, the number of ordered solutions of $x_1\cdots x_h=x_{h+1}\cdots x_{2h}$ in $A^{2h}$ satisfies

```math
             E_h^\times(A)\ll_h |A|^h
                    \min(|A|,(\log p)^2)^{h-1}.                      \tag{1}
```

Taking one element per class gives a multiplicative $B_h$ set. In such a set two products of $h$ elements, counted with repetition, are equal only if their multisets of factors agree. All the bounds are simultaneous for the same prime. The logarithmic loss in (1) comes from possible common powers of elements of $A$.

## Lifting short relations simultaneously

Set $r_0=2h$. By the finiteness theorem for minimal multiplicative relations, there is $\eta>0$ such that any $r\le r_0$ nontorsion units of log Mahler measure at most $\eta$, on distinct rational lines modulo torsion, are independent. Indeed apply that theorem for $3\le k\le r_0$ with cap one. Choose $\eta\le1$ below the least positive normalized measure on the resulting finite lists. A dependent tuple on distinct lines would contain a minimal relation of one of those lengths. [Bounded measure in short multiplicative relations](bounded-mahler-measure-in-short-multiplicative-relations.md)

Work on a dyadic interval $Y<p\le2Y$. Use the input lifting estimate from the product theorem, taking $\delta$ small enough for this $\eta$. Outside a set of primes of relative density zero it gives a nontorsion unit $\alpha_x$ above each $x\in A_p$, with $H(\alpha_x)<\eta$. Choose one lift per input at a common place above $p$. All choices come from one set of at most $Y^{(\log_2 3)\delta+o(1)}$ units, of degrees $O(\log Y)$. The set consists of roots of signed polynomials with at most $\lfloor\delta\log_2(2Y)\rfloor+1$ positions. [Simultaneous input lifting and the common-power bound](subset-sums-of-products-of-two-unrelated-slow-multipliers.md)

For any $r\le r_0$ choices of these roots and integer exponents $0<|a_j|\le(2Y)^\kappa$, put $u=\prod\alpha_j^{a_j}$. If $u\ne1$, the nonzero integer $N_{\mathbb Q(\alpha_1,\ldots,\alpha_r)/\mathbb Q}(u-1)$ has logarithmic absolute value at most $Y^{\kappa+o(1)}$. Indeed the field degree is $O_h((\log Y)^r)$ and the absolute logarithmic Weil height satisfies $\mathrm h(u-1)\le\log2+\sum_j |a_j|\mathrm h(\alpha_j)$. Every candidate has $\mathrm h(\alpha_j)=O(\log\log Y)$ by its signed polynomial. In particular this norm has at most $Y^{\kappa+o(1)}$ prime divisors in the dyadic interval. Enumerating every choice of roots and exponents and then removing those primes costs at most

```math
              Y^{r_0(\log_2 3)\delta+(r_0+1)\kappa+o(1)} .
```

Choose the parameters so that the constant exponent is less than one. Every multiplicative equality tested above at every remaining prime is an exact equality of the chosen units. Summing over dyadic intervals gives relative density one.

Partition $A_p$ by the rational lines of the $\alpha_x$ modulo torsion. Distinct lines have independent representatives in every tested tuple by the choice of $\eta$. The lifting assertion proves the stated exclusion for all coefficients up to $p^\kappa$. In the same class as a specified $x$, each $y$ satisfies $x^i=y^j$ for some $0<|i|,|j|\le(\log p)^2$, by the common-power estimate for degree $O(\log p)$ lifts. Conversely such an equality lifts, since its exponents are at most $p^\kappa$, so the partition can be recovered inside the finite field.

## Counting the units on one rational line

Uniformly in the choice of a rational line of nontorsion units, the number of its elements $\beta$ of degree at most $k$ and logarithmic Mahler measure $H(\beta)\le B$ is $O_B(k^2)$. We count the algebraic numbers themselves, including their torsion factors.

Choose any unit on the line, normalize it by multiplying its torsion class of conjugates as in the finiteness proof, and write $K$ for the field of the normalized unit. That unit generates $K$ after every nonzero powering. The free group of units of $K$ modulo torsion has a primitive generator on its rational line. Choose a unit $\theta$ representing that generator. A nonzero power of the normalized unit is a nonzero power of $\theta$, so every nonzero power of $\theta$ also generates $K$. Write $d_0=[K:\mathbb Q]$.

Every unit $\beta$ on this line satisfies $\beta^a=\theta^b$ for some nonzero integers $a,b$, by clearing torsion. Hence $E=\mathbb Q(\beta)$ contains $K$. Put $t=[E:K]$. The norm $N_{E/K}(\beta)$ is a torsion multiple of $\theta^m$ for an integer $m$ by primitivity. Taking the $a$-th power shows $am=bt$. Thus $\beta^t=\zeta\theta^m$ for a root of unity $\zeta\in E$, and $H(\beta)=|m|H(\theta)$. Dobrowolski's lower bound implies $|m|\ll_B(\log(3d_0))^3$. [Dobrowolski's height bound](https://doi.org/10.4064/aa-34-4-391-401)

If $\zeta$ has order $w$, then $\varphi(w)\mid d_0t$ and $t\le L=k/d_0$. For each choice of $w,m,t$ there are at most $\varphi(w)t$ possible $\beta$. Put $v=\varphi(w)/\gcd(\varphi(w),d_0)$. The sum of $t$ over admissible $t$ is at most $L^2/v$, because they are multiples of $v$. Multiplication by $\varphi(w)$ bounds their contribution for fixed $w,m$ by $L^2 d_0$.

To bound $w$ independently of $t$, put $K'=K(\zeta)$, $F=\mathbb Q(\zeta)$ and $t'=[E:K']$. The unit $u=N_{E/K'}(\beta)$ is a torsion multiple of $\beta^{t'}$, since every conjugate of $\beta$ over $K'$ has the same $a$-th power. Thus $\mathrm h(u)=t'\mathrm h(\beta)=H(\beta)/[K':\mathbb Q]$. Set $D=[F(u):F]$. Since $D\le[K':F]\le d_0$ and $F$ is cyclotomic, Amoroso and Zannier's relative height bound gives

```math
    \frac{B}{[K':\mathbb Q]}\ge \mathrm h(u)
    \gg \frac{1}{D(\log(3D))^{13}}
    \ge \frac{\varphi(w)}{[K':\mathbb Q](\log(3d_0))^{13}} .
```

Consequently $\varphi(w)\ll_B (\log(3d_0))^{13}$. [Amoroso–Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

There are $O(U)$ integers $w$ with $\varphi(w)\le U$ for $U\ge1$. Indeed,

```math
   \sum_{j\le X}(j/\varphi(j))^2
   \le X\prod_{\ell\ {\rm prime}}
        \left(1+\frac{(1-1/\ell)^{-2}-1}{\ell}\right)\ll X .
```

Expand the nonnegative product over squarefree divisors to obtain the inequality. On $X\le j<2X$ with $X\ge U$, the number satisfying $\varphi(j)\le U$ is therefore $O(U^2/X)$. Sum over dyadic $X$ and include $j<U$. Combining the bounds for $m,w$ and the count $L^2d_0$ per choice gives at most $O_B(k^2(\log(3d_0))^{16}/d_0)=O_B(k^2)$ units. Applied with $k=O(\log p)$, this gives the claimed bound on each class, since distinct residues have distinct lifts at the chosen place.

The exponent two is attained on every fixed line containing a unit $v$ with $H(v)\le B$. If its degree is $d_v$, then all $t$ roots of $X^t-v$ have degree at most $d_vt$ and logarithmic Mahler measure at most $H(v)$. For different $t$ they have different positive heights. Summing $t$ for $1\le t\le k/d_v$ supplies $\gg_v k^2$ different units for sufficiently large $k$. This is a sharpness statement for the algebraic count.

## Counting the repeated classes

In any solution counted by $E_h^\times(A)$ the chosen lifts satisfy the same equality. Let $r$ be the number of distinct classes among its $2h$ entries. The rational lines represented there are independent, since $r\le2h$. After passing to the quotient by roots of unity, the contributions on each line sum separately to zero. Each used class therefore occurs in at least two positions, so $r\le h$.

Fix the partition of the $2h$ positions into those $r$ classes and take $A$ nonempty. Choose one entry per block in at most $|A|^r$ ways. Fill all but one of the remaining positions from their respective classes, with at most $L$ choices per position, where $L\le\min(|A|,C(\log p)^2)$. The product equation in the field determines the last entry. Since $L\le|A|$ and $r\le h$, the count is at most $|A|^r L^{2h-r-1}\le |A|^h L^{h-1}$. Summing over the bounded number of partitions proves (1). For one representative per class, exact cancellation on a line forces the same multiplicity on both sides, which gives the $B_h$ assertion.

By Cauchy–Schwarz, when $A$ is nonempty the set of products of $h$ elements has at least $c_h |A|^h/\min(|A|,(\log p)^2)^{h-1}$ elements. Thus a large family of slow multipliers has controlled multiplicative collisions. The single-input Lehmer criterion still requires a positive absolute growth exponent for the ordinary subset sums at each tested high-order input on a density-one set of primes. The multiplicative energy estimate permits slow inputs concentrated on one rational line.

## A graph criterion for the remaining conjecture

For any $\delta>0$, form the graph on $A_p$ in which two distinct vertices are adjacent when $x^i=y^j$ for some $0<|i|,|j|\le(\log p)^2$. The vertices and edges are determined inside $\mathbb F_p$. Lehmer's conjecture is equivalent to the existence of $\delta>0$ and an integer $R$ such that this graph has independence number at most $R$ on a set of primes of relative density one. For the sufficiently small $\delta$ of the structure theorem, on its good primes the graph is a disjoint union of complete graphs, and the independence number counts its components.

If Lehmer holds, use its positive unit log-measure gap for $\eta$ in the single-input lifting argument. For sufficiently small $\delta$ all the graphs are empty on a density-one set. Conversely, suppose Lehmer fails and fix $\delta>0$ and $R$. Choose a normalized nontorsion unit $u$ of arbitrarily small logarithmic measure $H$ with $H<\delta\log2/2$. Its degree can be taken greater than $2R+2$, since bounded-degree unit polynomials of bounded measure form a finite set, and normalization preserves $H$. Its conjugates give at least half their number in distinct rational lines. Indeed their log vectors are distinct, have equal nonzero Euclidean norm, and proportional vectors of that norm can only coincide or be opposites. Fix $R+1$ conjugates on different lines.

On primes splitting completely in the normal closure they reduce at the same place. For the fixed $u$, the embedding lattice bound gives $|S_n(x)|\le\exp(nH+O_u(\log n))\le p^\delta$ at each reduction for large $p$. On $Y<p\le2Y$ discard the primes where some chosen conjugate has order at most $(\log p)^2$, or two chosen conjugates satisfy a common-power equation at the displayed cutoff. All the corresponding native differences are nonzero. There are $O_R((\log Y)^4)$ norms to test, each of logarithmic absolute value $O_u((\log Y)^2+1)$, by the fixed field and the exponent cutoff. Thus the discarded primes have relative density zero. Complete splitting has positive prime density, so the resulting independent sets of size $R+1$ contradict the proposed bound on any density-one prime set. The constant $\delta$ and the bound $R$ must be fixed before the primes vary. [Native embedding and splitting-prime construction](a-dissociated-product-of-two-conjugate-slow-multipliers.md#the-finite-cyclic-test)

A clique on $s$ vertices has combinatorial Laplacian $sI-J$, where $J$ is the all-ones matrix, with eigenvalue zero once and eigenvalue $s$ of multiplicity $s-1$. Thus Lehmer's conjecture is equivalent to the existence of a sufficiently small fixed $\delta>0$ for which the nullity of these graph Laplacians is uniformly bounded on a set of primes of relative density one, since the nullity counts the clique components, including isolated vertices.

## A sharper energy bound from the denominators on each line

Let $k$ bound the degrees of the chosen lifts, with $k=O(\log p)$ and fixed measure cap $B$. On a line generated modulo torsion by $\theta$ as above, the rational coordinate of a lift $\beta$ is $u=m/t$. Let $n_{i,u}$ count the members of $A$ on line $i$ with coordinate $u$. For fixed $h$ and every $\epsilon>0$,
```math
 E_h^\times(A)\ll_{h,B,\epsilon} k^\epsilon
        \left(\sum_{i,u} n_{i,u}^{\,2-1/h}\right)^h
 \ll_{h,B,\epsilon}|A|^h k^{h-1+\epsilon}.
```
In particular the power of $\log p$ in the second estimate can be taken arbitrarily close to $h-1$.

For a fixed nonzero $u$, specifying $m$ fixes $t=m/u$. The preceding bounds give $O_B(\log^3(3d_0))$ choices for $m$, and $O_B(\log^{26}(3d_0))$ choices for $\zeta$. Indeed the number of possible orders and the number of roots at each order are both $O_B(\log^{13}(3d_0))$. For each $m,\zeta$ there are at most $t\le k/d_0$ roots of the defining binomial. It follows that $\max_{i,u} n_{i,u}\ll_B k$, since $\log^{29}(3d_0)/d_0$ is bounded. This proves the second inequality from the first.

To prove the first inequality, consider on one line any $s$ positions, $2\le s\le 2h$, with prescribed signs. In reduced form every coordinate has nonzero numerator of absolute value $O_B(\log^3(3k))$ and positive denominator at most $k$. Give each coordinate $u$ a weight $w(u)\ge0$. The sum of $\prod_j w(u_j)$ over all tuples with signed sum zero is at most
```math
 k^{o_{h,B}(1)}\left(\sum_u w(u)^2\right)^{s/2}.
```
The factor $k^{o_{h,B}(1)}$ here and below is bounded by $C_{h,B,\epsilon}k^\epsilon$ for every $\epsilon>0$.

For denominators $b_1,\ldots,b_s$ in any solution, the largest positive valuation at each prime occurs at least twice. Otherwise multiplying by the least common multiple gives a sum with exactly one term nonzero modulo that prime, by reduction of the fractions. For each prime $\ell$ and each level $j$ from one to its maximum valuation, record the subset $J$ of indices with $\ell^j\mid b_i$. Multiply $\ell$ into a variable $v_J$ for that level. This represents $b_i=\prod_{J\ni i}v_J$ with variables indexed by subsets of size at least two. The denominators determine this representation. For an upper bound, sum over all positive integers $v_J\le k$ and discard the signed-sum constraint. Set $`f(b)=\sum_{u:\,\mathrm{den}(u)=b} w(u)`$ for $b\le k$ and zero otherwise.

In the resulting sum of $\prod_i f(\prod_{J\ni i}v_J)$ every variable occurs in at least two factors. Sum over one variable at a time. Holding all other variables fixed, bound two incident factors by Cauchy–Schwarz and each remaining incident factor by its supremum, which is bounded by its $\ell^2$ norm. This replaces each incident factor by its $\ell^2$ norm in that variable. Iteration bounds the whole sum by the product of the full $\ell^2$ norms of the $s$ factors. The squared norm of the factor at $i$ is at most
```math
 \sum_{b\le k}\tau_j(b) f(b)^2,\qquad
 j=\#\{J:\ i\in J,\ |J|\ge2\},
```
where $\tau_j(b)$ counts ordered factorizations into $j$ positive integers. For fixed $j$ its maximum on $b\le k$ is $k^{o(1)}$. Indeed $\tau_j(\ell^e)=\binom{e+j-1}{j-1}\le j^e$, which is at most $\ell^{\epsilon e}$ for all sufficiently large primes. For each remaining prime the binomial grows polynomially in $e$ and is at most a constant times $\ell^{\epsilon e}$. Multiplicativity gives the bound. Cauchy–Schwarz over the possible numerators gives $\sum_b f(b)^2\ll_B \log^3(3k)\sum_u w(u)^2$. This proves the one-line estimate.

For a lifted product equation, partition its $2h$ positions by line. Independence forces a signed sum of coordinates equal to zero on each block, so every block has size at least two. Apply the one-line estimate separately on each block with weights $w(i,u)$. If $M_i=\sum_u w(i,u)^2$, a block of size $s$ contributes $k^{o_{h,B}(1)}M_i^{s/2}$. Since $s/2\ge1$, summing the choices of lines and the bounded number of partitions gives an upper bound $k^{o_{h,B}(1)}(\sum_i M_i)^h$ for the weighted sum of all such coordinate tuples.

For a fixed tuple of lines and coordinates, choose entries at all positions except one with the largest fiber size. The exact product equation determines the last entry. The number of choices is bounded by the product of the $2h$ fiber sizes divided by their maximum, hence by the product of their $(1-1/(2h))$ powers. Apply the preceding estimate with $w(i,u)=n_{i,u}^{1-1/(2h)}$ to obtain the asserted moment bound. At the algebraic level the power $h-1$ is sharp. The $t$ roots of $X^t-v$ for a fixed nontorsion unit $v$ form a coset of the group of $t$-th roots of unity, with exactly $t^{2h-1}$ solutions. They have degree at most $t[\mathbb Q(v):\mathbb Q]$ and measure at most $H(v)$.
