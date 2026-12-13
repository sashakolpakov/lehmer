# How widely separated ones force a small nonzero signed tail

Let $p$ be an odd prime, $n=\lfloor\log_2p\rfloor$, $1\le k<n$, and $y\in\mathbb F_p^\times$. Define $R_k(p,y)$ to be the least nonzero circle distance of a signed sum supported on $k,\ldots,n-1$. Write $N_{L,k}$ for the number of binary words on $L$ sites in which any two ones have distance at least $k$. Let $\lambda_k>1$ solve $\lambda_k^k=\lambda_k^{k-1}+1$, and put $t_k=\ln\lambda_k$. Then for **every** $p,y,k$ in this range,

```math
R_k(p,y)\le \frac{p}{N_{n-k,k}}\le p\exp(-(n-k)t_k).
```

This permits $k$ to vary with $p$. With $N_{L,k}=1$ for $L\le0$, sorting by the first bit gives $N_{L,k}=N_{L-1,k}+N_{L-k,k}$ for $L\ge1$. Induction from the negative indices gives $N_{L,k}\ge\lambda_k^L$.

## A collision supplies the integer one

Compare the $N_{n-k,k}$ binary words on sites $0,\ldots,n-k-1$. If their ordinary values are distinct, scaling by $y^k$ produces that many residues on the retained sites. Two cyclic neighbors differ by a nonzero signed retained word of circle distance at most $p/N_{n-k,k}$.

If two different words agree, subtract in the orientation making the lowest nonzero coefficient positive, and divide by its power of $y$. The resulting relation begins with constant coefficient $1$, and its positive and negative sites each have pairwise distances at least $k$. If all other occupied sites are at least $k$, this represents one on the retained sites directly. Otherwise there is exactly one occupied site $j$ in $[1,k-1]$, and its sign is negative. Thus $1-y^j=P(y)$, where the positive sites of $P$ start at or beyond $k+j$ and the negative sites start at or beyond $k$. Both sign sets of $P$ have the same spacing restriction.

Put $q=\lceil k/j\rceil$ and $G(T)=1+T^j+\cdots+T^{(q-1)j}$. Then

```math
1=y^{qj}+G(y)P(y).
```

The shift range $(q-1)j$ is strictly less than $k$. Two distinct sites of the same sign in $P$ therefore supply disjoint sets of shifts; opposite signs may cancel. Since $k\le qj<k+j$, the isolated positive term cannot meet another positive term. Hence the right side is a signed polynomial on sites at least $k$. The degree of $P$ is at most $n-k-1$ and $j\le n-k-1$, giving all final sites below $n$. This proves $R_k=1$ in the collision case. The estimate follows since $N_{n-k,k}\le2^{n-k}<p$.

In the notation of the [fixed-erasure criterion](when-erasing-initial-powers-makes-a-small-signed-sum-detect-lehmer.md), the supremal fixed-$`k`$ power saving satisfies $e_k\ge t_k/\ln2$. Writing $u=kt_k$, the identity $e^{-u}=1-e^{-u/k}$ gives $u e^u=k\big(1+O(u/k)\big)$ as $k\to\infty$. Thus $kt_k=W(k)+O(\log k/k)=\log k-\log\log k+o(1)$, with $W$ the inverse of $u\mapsto u e^u$ for $u>0$.

## Exact final site for a Salem number

Let $\alpha$ be a nontorsion algebraic unit and let $H=\ln M(\alpha)>0$. Whenever $H<t_k$ there is a finite signed expansion of one at $\alpha$ supported entirely on sites at least $k$. Indeed all binary words of width $L$ at $\alpha$ have at most $O_\alpha((L+1)^{\deg\alpha}e^{LH})$ different values by the lattice count in the fixed-erasure criterion. The $k$-separated words outnumber them for large $L$. The same collision argument works in the number field with no upper limit on the finite length.

Suppose in addition that some conjugate has modulus $e^{-H}$. This includes every Salem number and every unit with only one contracting conjugate, counting multiplicity. At that conjugate any finite signed tail from site $k$ has absolute value strictly less than $e^{-kH}/(1-e^{-H})$. When $H\ge t_k$ this bound is at most one, so no nonzero integer can occur. Consequently the last starting index $b(\alpha)$ allowing a finite nonzero integer tail is exactly

```math
b(\alpha)=\left\lceil\frac{-\ln(1-e^{-H})}{H}\right\rceil-1.
```

The integer $1$ occurs at every starting index up to and including $b(\alpha)$; site zero always permits it. The strict endpoint follows from the use of finite words. At Lehmer's Salem number this formula gives $11$ and agrees with the explicit degree-ten certificate.
