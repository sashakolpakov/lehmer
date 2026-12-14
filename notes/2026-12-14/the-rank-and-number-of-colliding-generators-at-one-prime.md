# The rank and number of colliding generators at one prime

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2 n\rfloor$. For $r\mid p-1$ let $B_w(p,r)$ count the elements of exact order $r$ at which two binary words on the first $w$ powers give the same sum. **At every sufficiently large prime, simultaneously for all $r\ge n$ dividing $p-1$, one has $1+B_a(p,r)\le r^{O((\ln a)/a)}$ with an absolute implied constant.** More generally $1+B_w(p,r)=r^{o(1)}$ throughout $w=o((\ln\ln p)^2/\ln\ln\ln p)$. There are $\varphi(r)=r^{1-o(1)}$ generators of each such subgroup.

For fixed $A>0$ and $n\le r\le(\ln p)^A$, the count is at most $a^{O_A(1)}$. When the subgroup contains two there is a stronger rank bound: if $r\le(\ln p)^{3-\epsilon}$, all the marked unit lifts of its colliding generators together have multiplicative rank at most one modulo roots of unity.

## A finite lower bound on the order from independent lifts

Fix a prime of $\overline{\mathbb Q}$ over $p$ and one residue embedding into $\overline{\mathbb F}_p$. For each counted generator choose a nonzero signed word difference, remove initial zero coefficients and choose its leading sign to obtain a monic polynomial with constant term $\pm1$. One of its complex roots reduces at the fixed prime to that generator, by factoring the polynomial into monic linear factors and reducing. Choose any such root $\alpha$. Its degree is below $a$ and its logarithmic Mahler measure is at most $(\ln a)/2$ by Jensen and Parseval. For large $p$ it is nontorsion. A root of unity of order $m$ would give $r\le m\le2\varphi(m)^2<2a^2<n$. The simultaneous choice of place applies even when the construction uses different polynomials at different generators. [Signed returns at the given prime](the-binary-growth-exponent-at-prime-roots-of-two.md#counting-ordinary-subsets-at-the-same-primes)

First take generators of a cyclic subgroup of order $r$ containing two, with chosen nontorsion unit lifts having degrees $\le D$ and logarithmic Mahler measures $\le H_0$. Suppose $s\ge1$ of the lifts $\alpha_i$ are multiplicatively independent modulo roots of unity. Write $d_i=\deg\alpha_i$, $H_i=\ln M(\alpha_i)$, $K=\mathbb Q(\alpha_1,\ldots,\alpha_s)$, $d_K=[K:\mathbb Q]$ and $L=\ln p$. For $L>d_K\ln2$ one has

```math
 r\ \ge
 \ \frac{(L-d_K\ln2)^{s+1}\prod_i d_i}
      {(s+1)!\,d_K^{s+1}(\ln2)\prod_i H_i}.
 \tag{1}
```

The exponent lattice of relations among the reductions of $\alpha_1,\ldots,\alpha_s,2$ has index $r$ in $\mathbb Z^{s+1}$, since all residues belong to the given subgroup and the reduction of $\alpha_1$ generates it. For a nonzero relation $(v_1,\ldots,v_s,w)$ the algebraic integer

```math
        Z=2^{\max(w,0)}\prod_i\alpha_i^{v_i}-2^{\max(-w,0)}
```

is nonzero. A valuation over two forces $w=0$ in any equality, and multiplicative independence then forces every $v_i=0$. The chosen prime over $p$ divides $Z$, so $p\mid N_{K/\mathbb Q}(Z)$. Taking the product of the embedding bounds gives

```math
        L\le d_K\ln2+\sum_i |v_i|(d_K/d_i)H_i+|w|d_K\ln2 .
```

Here inversion preserves the measure of a unit. The open region where the weighted sum on the right is less than $L-d_K\ln2$ thus contains no nonzero relation. Its volume is $`2^{s+1}(L-d_K\ln2)^{s+1}/((s+1)!\,d_K\ln2\,\prod_i[(d_K/d_i)H_i])`$. Minkowski's convex body theorem bounds this volume by $2^{s+1}r$, proving (1).

Since $d_K\le\prod_i d_i\le D^s$, one has $d_K^{s+1}/\prod_i d_i\le D^{s^2}$. In particular $L>D^s\ln2$ and

```math
           r<
 \frac{(L-D^s\ln2)^{s+1}}
      {(s+1)!(\ln2)D^{s^2} H_0^s}
 \tag{2}
```

together force the entire collection of chosen lifts to have rank at most $s-1$.

For any subgroup of order $r$, use only the $s$ chosen generator reductions. Their exponent lattice still has index $r$. The norm of $\prod_i\alpha_i^{v_i}-1$ gives the same bound without the last coordinate. The volume computation, now in dimension $s$, yields

```math
       r\ge
       \frac{(L-d_K\ln2)^s\prod_i d_i}
            {s!\,d_K^s\prod_i H_i}
       \ \ge
       \ \frac{(L-D^s\ln2)^s}{s!\,D^{s(s-1)}H_0^s}
       \qquad (L>D^s\ln2).
       \tag{2a}
```

## Counting distinct reductions at bounded rank

Let $k$ bound the rank and $B$ denote the set of marked residues. Put

```math
 T_D(r)=\sum_{\substack{m\mid r\\\varphi(m)\le D^2}}\varphi(m),\qquad
 \delta(u)=\frac{c}{u(\ln(3u))^3}.
```

Here $c>0$ is any absolute constant in Voutier's lower bound $h(\gamma)\ge\delta(u)$ for the absolute logarithmic height of every nontorsion unit of degree $\le u$, $u\ge1$. For a fully specified alternative one may use $\delta(u)=(\ln2)/(4u^2)$ throughout the next inequality: Dimitrov's house bound gives $\ln M(\gamma)\ge(\ln2)/(4\deg\gamma)$. [Voutier’s degree bound](one-odd-cyclic-modulus-preserving-every-binary-equality.md#a-uniform-quotient-ring-within-a-short-interval-of-quadratic-width) · [Dimitrov, Theorem 1](https://arxiv.org/pdf/1912.12545)

For $U_j=D/2^j$ one has the finite estimate

```math
 |B|\ \le
 \ T_D(r)\sum_{j=0}^{\lfloor\log_2D\rfloor}
       \left(1+\frac{4H_0}{U_j\,\delta(U_j^2)}\right)^k .
 \tag{3}
```

In a common number field containing all the lifts, send each unit to the vector of its log absolute values at all complex embeddings, counting conjugate embeddings separately. On these vectors, half the mean of the absolute coordinates is the absolute logarithmic height. The vectors span a real space of dimension at most $k$. In the degree range $U_j/2<d_i\le U_j$ they lie in a ball of radius $2H_0/U_j$. Two different vectors differ by the log vector of a nontorsion unit of degree at most $U_j^2$, so they are at least $\delta(U_j^2)$ apart. Comparing the volumes of disjoint balls of half this radius with the containing ball gives the summand in (3).

If two vectors coincide, their quotient is a root of unity by Kronecker's theorem and has degree at most $D^2$. Fix one marked residue in this fiber. Every other residue in the fiber differs multiplicatively from it by an element of order $m\mid r$ with $\varphi(m)\le D^2$, because the reduced order divides the native order. This accounts for the factor $T_D(r)$. It is at most $2D^6$ by $m\le2\varphi(m)^2$, and equals one if every prime divisor of $r$ exceeds $D^2+1$.

For the natural binary width take $D=a$, $H_0=(\ln a)/2$. For fixed $s$ the last bound in (2a) is $L^{s-o(1)}$, uniformly as $p\to\infty$. If $r\le L^A$, choose $s=\lfloor A\rfloor+1>A$. Formula (2a) gives rank at most $s-1$ and (3) gives $a^{O_A(1)}$ marked residues. For a subgroup containing two, (2) instead has threshold $L^{s+1-o(1)}$. Taking $s=2$ gives the rank-one assertion for every fixed $\epsilon>0$ in the opening range.

## A bound uniform over all eligible orders

Write $U=\ln\ln p$, $\ell=\ln(2w)$ and take $2\le w\le U^2$. For every sufficiently large $p$, the lifting argument applies at this width: every eligible $r\ge n$ exceeds $2w^2$, so a cyclotomic factor cannot mark a generator. Take $D=w$ and $H_0=(\ln w)/2$. There is an absolute $c>0$ for which

```math
 \ln(1+B_w(p,r))\ \ll
 \ \begin{cases}
 (\ln r)\ell/U,&\ln r\le cU^2/\ell,
 \\ (\ln r)w\ell/U^2,&\ln r>cU^2/\ell.
 \end{cases}
 \tag{4}
```

To see the first bound, suppose $s$ independent lifts occur and $1\le s\le c_1 U/\ell$, for a sufficiently small absolute $c_1$. Then $D^s\le e^{c_1 U}$ and $L-D^s\ln2\ge L/2$. The logarithm of the denominator on the right in (2a) is bounded above by $C s^2\ell$ for an absolute $C$, since $\ln(s!)\le s^2$ and $\ln H_0\le\ell$. Thus $\ln r\ge sU/2$, uniformly in this range. Choose $s=1+\lfloor2\ln r/U\rfloor$. In the first range of (4), taking $c<c_1/4$ ensures $s\le c_1 U/\ell$ for large $p$ because $\ell=O(\ln U)$. This choice would contradict the order inequality; the actual rank $k$ is smaller than $s$. Formula (3) bounds $\ln(1+B_w(p,r))$ by $O((1+k)\ell)$: there are $O(1+\ln w)$ degree ranges, $T_w(r)\le2w^6$, and even the explicit choice $\delta(u)=(\ln2)/(4u^2)$ makes each base in the sum polynomial in $w$. Finally $\ln r\ge U-O(1)$ absorbs the additive one.

In the second range there are at most $3^w$ nonzero signed word polynomials to test. Each has fewer than $w$ roots modulo $p$, giving $\ln(1+B_w(p,r))\ll w$. The lower bound for $\ln r$ in this range gives the second line of (4).

At $w=a\asymp U$ both lines give $\ln(1+B_a(p,r))/\ln r\ll(\ln a)/a$. For any prescribed $w=o(U^2/\ln U)$, the two ratios in (4) tend to zero, and at width one there are no collisions. Finally $`\varphi(r)\ge r\,2^{-\omega(r)}=r^{1-o(1)}`$, since the number $\omega(r)$ of distinct prime factors satisfies $\omega(r)!\le r$. Hence the fraction of generators with any collision is at most $r^{-1+o(1)}$ throughout this width range, uniformly over the eligible orders at each prime. A uniform positive growth rate for each individual generator remains open. [Reduction to the generators of the doubling subgroup](the-worst-binary-growth-among-generators-of-the-doubling-orbit.md)
