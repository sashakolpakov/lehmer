# Cancelling a common endpoint of two minimal signed returns

Let $\alpha$ be a nontorsion algebraic unit. For a finite set $I$ of integer exponents let $b(I)$ be the largest size of a subset on which all binary sums of the powers $\alpha^i$ are distinct. Call $S$ a **minimal support** if it carries a nonzero signed relation and no proper subset carries a signed relation with any choice of signs. Each such support contains at least three sites because distinct powers are neither equal nor opposite.

For an admissible prime input take $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $x\in\mathbb F_p^\times$ of order at least $n$. If the original list of $a$ powers contains a signed relation, it has a common nontorsion lift $\alpha$ preserving every signed relation on those positions in both directions. A dissociated subset of the lifted positions therefore gives the same subset of the original positions. Subsequent auxiliary relations in this note can be taken over $\alpha$ at arbitrary integer exponents. [Short-prefix transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Cancelling at one endpoint

Given a minimal support $S$ write $u=\min S$, $v=\max S$, and $m=v-u$. The supports $S$ and $S+m$ meet only at $v$. Take a signed relation on $S$ and its translate by $m$, reversing the sign of the translate if necessary so the terms at $v$ cancel. Their sum is a nonzero signed relation on

```math
       W=(S\setminus\{v\})\ \cup\ ((S+m)\setminus\{v\}).
```

Choose any minimal support $T\subseteq W$, allowing all signings when testing minimality. Call this one step from $S$ to $T$. Each side of $W$ is dissociated by minimality of $S$, so $T$ meets both sides. Also

```math
         T-T\ \subseteq\ (S-S)+(S-S).
```

Indeed, each difference in $T$ is a difference in $S$ plus $0$, $m$, or $-m$, all of which belong to $S-S$. Consequently every difference in every support reached after $j$ steps is a sum of at most $2^j$ differences in the original support.

## A positive fraction from bounded depth

Fix integers $L\ge3$ and $h\ge0$. For this $\alpha$ take the set of spans of all minimal supports of size at most $L$ at arbitrary integer exponents, and let $m_L$ be the larger of one and the number of distinct spans. It satisfies the degree-independent bound

```math
      m_L\le M_L=\sum_{s=3}^{L}
                  (8(s-1))^{4(s-1)^4(2s-1)} .
```

To check this, normalize a size-$`s`$ relation by translating its first exponent to zero and making that coefficient $+1$. The remaining signed powers with their signs reversed sum to one. No nonempty subsum vanishes, since its support would be a proper signable subset. The group $\langle-1,\alpha\rangle^{s-1}$ has rank $s-1$. The nondegenerate unit-equation bound gives the displayed summand, and the solution tuple with exponents in increasing order determines its span. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Suppose every minimal support in $I$ admits some sequence of at most $h$ steps ending in a support of size at most $L$. Then

```math
                   b(I)\ \ge\ \frac{|I|}{4\cdot 2^h m_L}.
                   \tag{1}
```

Choose $\theta\in\mathbb R/\mathbb Z$ such that $`\|d\theta\|>1/(4m_L)`$ for every span $d$ in the catalog, where $`\|\cdot\|`$ is distance to the nearest integer. Such a $\theta$ exists because each excluded set has measure $1/(2m_L)$ and there are at most $m_L$ of them. Take a half-open arc of length $\eta=1/(4\cdot2^h m_L)$ containing $\theta i$ for at least $\eta |I|$ sites $i\in I$, by averaging the arc position. For any minimal support inside those sites, every initial difference has circular norm after multiplication by $\theta$ at most $\eta$. Through $j\le h$ steps the corresponding norms are at most $2^j\eta\le1/(4m_L)$. A terminal support of size at most $L$ would have a cataloged span of strictly greater norm. Under the hypothesis the selected sites are therefore dissociated, proving (1).

There is a quantitative converse. On **any** $I$, there are pairwise disjoint minimal supports covering all but at most $4\cdot2^h m_L b(I)$ sites such that **every** support reached from any of them in zero through $h$ steps has more than $L$ sites. Indeed, as long as the remainder has more than $b(I)/\eta$ sites, a suitable arc selects more than $b(I)$ of them. They contain a minimal support, and every branch from it avoids the catalog for the stated depths. Remove that support and repeat. Each removed support has at most $b(I)+1$ sites, since deletion of one site leaves it dissociated.

In particular if $\rho=b(I)/|I|\to0$, take $h=\lfloor\frac12\log_2(1/\rho)\rfloor$ and any $L\to\infty$ so slowly that $M_L=o(\rho^{-1/2})$. These supports cover a fraction tending to one of the original positions and none of their branches reaches size $L$ or less in the first $h$ steps. The formula for $M_L$ permits $L$ of order $(\ln(1/\rho)/\ln\ln(1/\rho))^{1/5}$ with a sufficiently small absolute prefactor.

## Bounded intersections in the original list

Let $`I=\{0,\ldots,a-1\}`$. Suppose any two distinct minimal supports in $I$ intersect at most $k$ times, with $k\ge2$. Starting inside the first $\lceil a/2\rceil$ sites keeps the first translated support and every choice of $T$ inside $I$. The new support differs from both old supports because it meets both sides of $W$ and omits $v$. Thus it has at most $k$ sites in each old support, giving $|T|\le 2k$. Applying (1) to the first half with $h=1$ gives

```math
                  b(I)\ge\frac{\lceil a/2\rceil}{8m_{2k}} .
```

There is a stronger conclusion at $k=2$ when $\alpha^{-1}$ is conjugate to $\alpha$. A three-term signed relation with terms $z_i=\pm\alpha^{e_i}$ would give $\sum z_i=\sum z_i^{-1}=0$. The first two elementary symmetric functions vanish, so all three $z_i$ have the same cube, which contradicts nontorsion and distinct exponents. For four terms the first and third elementary symmetric functions vanish, so $\prod_i(X-z_i)$ is even and some two terms are opposite, again impossible. Thus the endpoint cancellation would yield an impossible relation on at most four sites, and the entire first $\lceil a/2\rceil$ sites are dissociated. For $k=1$ the same conclusion holds for any nontorsion $\alpha$ since each support has at least three sites.

## Where a strict majority overlap must occur

Every minimal support $S$ in the native orbit leads to two distinct minimal supports that share **strictly more than half** the smaller support. In fact, every chain starting at $S$ encounters such a pair within $M_{|S|}$ steps. Their exponents can extend outside the starting list.

As long as neither old support has this overlap with its successor $T$, summing the two intersections yields $|T|\le\min(|T|,|S|)$, so the cardinality cannot increase. Equality of cardinalities forces the span to increase strictly. Indeed, the minimum of $T$ is some $`i\in S\setminus\{v\}`$ on the left and its maximum is $m+j$ for $`j\in S\setminus\{u\}`$ on the right. If its span is at most $m$, then $j\le i$. Project each half back onto $S$. All projected positions from the left are at least $i$ and those from the right are at most $j$. Thus both original endpoints are missing, and at most one interior position occurs twice. This gives $|T|\le |S|-1$.

At a fixed cardinality the strictly increasing spans give distinct normalized shapes. The unit-equation count bounds the total number of these shapes through weight $|S|$ by $M_{|S|}$. The chain exists at every step and cannot continue indefinitely with nonincreasing cardinalities and strict span growth at each tie. This proves the assertion.

The bounded-depth condition and the bounded-intersection condition are sufficient for a uniform positive fraction. Establishing a condition that covers every admissible input remains open.
