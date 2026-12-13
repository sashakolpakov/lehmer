# A sparse signed span for every power when the weighted rank is small

Take any finite list of elements of an abelian group. A mask is **dissociated** if all its subset sums are distinct. A mask **passes** if at every endpoint $y$ the nonempty subsets $S$ summing to $y$ have total weight $\sum_S2^{-|S|}\le1$. Write $a$ for the list length, $b$ for its largest dissociated mask size and $r$ for its largest passing mask size. For a list of consecutive powers modulo a prime this is the same $r=D_a(x,2)$ used in the [finite-field incidence count](counting-multipliers-with-a-failing-weighted-subset-prefix.md).

Suppose $r<a$ and put $k=r+1-b$. Fix **any** dissociated mask $B$ of size $b$. There is a mask $I\supseteq B$ of size at most $r$ such that every list element outside $I$ is a signed sum of distinct entries of $I$, using at most

```math
      \left\lfloor\min\{2k,\,\kappa k+7\}\right\rfloor-1
      \quad\text{entries},\qquad
      \kappa=2\max_{0\le q\le1}(h_2(q)-q^2)<1.63 .
```

Here $h_2$ is binary entropy in bits. There is also a choice of $I$ for which every such expression uses at most $\lfloor 2\log_2(3/2)k+7\rfloor$ entries of the prescribed $B$ and at most $r-b$ entries outside $B$. The second constant is less than $1.17$. These conclusions constrain the whole original list even when $a$ is much larger than $r$.

## A failed extension of a dissociated mask

Append $k$ positions $E$ to $B$. In any single fiber, the map sending a word $S$ to $S\cap E$ is injective, since the other positions are dissociated. Thus a failed fiber contains at most $2^k$ nonempty words. At least two of them have size at most $k$. Otherwise one word contributes at most $1/2$ and all the others together contribute at most $(2^k-1)2^{-k-1}<1/2$. The difference of two such words is a nonzero signed relation with support at most $2k$.

For a sharper estimate, give a signed relation cost one per occupied position in $B$ and cost $\theta$ per occupied position in $E$, with $0\le\theta\le1$. Define

```math
  c_\theta=2\max_{0\le q\le1}
          \big[h_2(q)-(1-\theta)q-\theta q^2\big].
```

A failed fiber gives a nonzero signed relation of cost at most $c_\theta k+7$. To prove this, if two of its words have size at most $k/2$, their difference already has cost at most $k$. Here $1<c_0\le c_\theta\le2$. Otherwise discard the sole such word if present. The remaining words have total dyadic weight $U>1/2$. Sample one word with probabilities $2^{-|S|}/U$, and let $q_i$ be the inclusion probabilities. Injectivity on $E$ and entropy subadditivity give

```math
       \sum_i q_i+\log_2 U=H(S)=H(S\cap E)\le\sum_{i\in E}h_2(q_i).
```

For two independent sampled words $S,T$, the expected cost of $1_S-1_T$ is $2\sum_{i\in B}q_i(1-q_i)+2\theta\sum_{i\in E}q_i(1-q_i)$. Bounding the first sum by $2\sum_{i\in B}q_i$ in this expression and using the entropy inequality bounds the expectation by $2+c_\theta k$. No individual word has probability above $2^{1-k/2}$, so the probability that $S=T$ is at most $2^{1-k/2}$. For $k\ge6$ the conditional expectation on distinct words is at most

```math
     \frac{2+c_\theta k}{1-2^{1-k/2}}\le c_\theta k+7 .
```

Indeed $k2^{1-k/2}\le3/2$, $c_\theta\le2$, and the denominator is at least $3/4$. For $k<6$ the earlier $2k$ bound suffices. This proves the cost estimate. For $\theta=0$ the maximum is $c_0=2\log_2(3/2)$, attained at $q=1/3$. For $\theta=1$, twice differentiating binary entropy gives $h_2(q)\le1-2(q-1/2)^2/\ln2$. Minimizing the resulting quadratic gives $c_1\le 2-1/(2+\ln2)<1.63$.

## Covering the ambient list

For fixed $\theta$, start at $B$ and add positions as long as there is no nonzero signed relation with cost at most $T=\min(2k,c_\theta k+7)$, charging all sites outside $B$ at cost $\theta$. If this process reaches $b+k=r+1$ positions, the preceding estimate forces the mask to pass, contradicting maximality of $r$. Thus a maximal such extension $I$ has size at most $r$. Adding any other site creates a relation of cost at most $T$ using the new site. Solving for its element gives a signed expression in $I$ of cost at most $T-\theta$. Taking $\theta=1$ and $\theta=0$ proves the two span conclusions.

For example, let $s$ be the smallest support of a nonzero signed relation on the entire list. The same extension argument gives $r\ge\min(a,b-1+(s-7)/\kappa)$ when $s$ is finite. For $1,x,\ldots,x^{a-1}$ at a prime with $`\mathop{\mathrm{ord}}_p(x)\ge a`$, all $a$ entries are distinct. Counting their sparse signed expressions gives, for $r<a$,

```math
    a\le 3^{r-b}\sum_{j=0}^{\min(b,\lfloor 2\log_2(3/2)k+7\rfloor)}
                    2^j\binom bj .
```

## How many shifts of the generating positions cover a power list

Suppose the list consists of the first $a$ powers of a nontorsion algebraic unit $\alpha$. Let $I$ be the generating mask from the total-support estimate, and let $s=\lfloor\min(2k,\kappa k+7)\rfloor-1$. There is a set of integer shifts $\Delta$ such that

```math
    \{0,\ldots,a-1\}\subseteq I+\Delta,\qquad
    |\Delta|\le \exp\!\big(C s^5\ln(2s)\big)
```

with an absolute constant $C$. The shifts can depend on $\alpha$, and the bound on their number is uniform in its degree. In particular, along any sequence with $a/r\to\infty$,

```math
     r+1-b\gg
      \left(\frac{\ln(a/r)}{\ln(2+\ln(a/r))}\right)^{1/5}.
```

For each $j\notin I$ choose a shortest signed expression for $\alpha^j$ on distinct positions of $I$, and order its positions $i_1<\cdots<i_h$. We have $1\le h\le s$. After division by $\alpha^j$ the ordered tuple $z_\ell=\epsilon_\ell\alpha^{i_\ell-j}$ solves $z_1+\cdots+z_h=1$. A nonempty zero subsum could be deleted to shorten the expression. Thus the solution is nondegenerate. The subgroup $\langle -1,\alpha\rangle^h$ of $(\overline{\mathbb Q}^{\times})^h$ has rank $h$. The number of nondegenerate solutions in it is at most $(8h)^{4h^4(2h+1)}$ for $h\ge2$. For $h=1$ the sole solution is $z_1=1$. [Amoroso and Viada, *Small points on subvarieties of a torus*, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Since $\alpha$ is nontorsion, each first coordinate $z_1=\pm\alpha^e$ determines a unique exponent $e$. Include $-e$ in $\Delta$ for each first coordinate of every solution at any $h\le s$, and include zero for $j\in I$. Now $j=i_1-e$. Summing the solution bounds gives the claimed cardinality. Consequently $`a\le |I|\,|\Delta|\le r\exp(C s^5\ln(2s))`$. Taking logarithms, using $s\le2k$, and inverting this increasing bound gives the rank separation.

## Transfer at every prime for the prescribed short prefix

Take $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $x\in\mathbb F_p^\times$ of order at least $n$. The shift cover and rank separation apply at **every prime** on this schedule. For $a\le1$ the entire mask is dissociated. For $a\ge2$, the case $r<a$ provides a nonzero signed relation on the prefix. Remove its initial power of $T$ and choose the leading sign positive. Some monic irreducible factor $P\in\mathbb Z[T]$ vanishes at $x$ modulo $p$. Its constant coefficient is $\pm1$, its degree is at most $a-1$ and its Mahler measure is at most $\sqrt a$ by Jensen's formula and Parseval. For every nonzero signed polynomial $V$ on the prefix, the root product gives

```math
       |\mathop{\mathrm{Res}}(P,V)|\le
         a^{\deg P}M(P)^{\deg V}\le a^{3(a-1)/2}<2^{2^a-1}\lt p .
```

The strict bound follows from $\log_2 a\le a-1$ and $3(a-1)^2/2<2^a-1$ for all integers $a\ge2$, checking $a=2,3,4,5$ and then doubling. Also $2^a\le n$ and $2^{n-1}<p$. Thus any $V$ vanishing at $x$ has zero resultant, and conversely every multiple of $P$ vanishes at $x$. If $P$ were cyclotomic of conductor $m$, then $\varphi(m)\le a-1$ and the order of $x$ would divide $m$. For $a\ge6$ we have $m\le2\varphi(m)^2\le2(a-1)^2<2^a\le n$. For $a=2,3,4,5$ the largest conductors permitted by the totient bound are respectively $2,6,6,12$, each below $2^a$. This excludes torsion. A root of $P$ therefore has exactly the same subset-sum partitions at every submask, the same two ranks, and the same sparse signed expressions. Its integer shifts give the asserted cover of the original positions. [Short-prefix lifting and the totient estimate](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

The separation forces the difference between the weighted and dissociated ranks to grow when $a/r$ grows. It leaves open whether the weighted rank is a fixed positive fraction of the width at every eligible multiplier.
