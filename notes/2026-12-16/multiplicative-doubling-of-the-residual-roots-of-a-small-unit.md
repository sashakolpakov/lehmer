# Multiplicative doubling of the residual roots of a small unit

Fix a prime $\ell$, a real $K\ge1$ and $0<\eta\le1$. There is an explicit $c(\ell,K,\eta)>0$ with the following property. Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$. Suppose a set $R$ of distinct roots of $P\bmod\ell$ in $\overline{\mathbb F}_\ell$ satisfies

~~~math
 R^\ell=R,\qquad |R|\ge\eta d,\qquad
 |RR|\le K|R|,\qquad RR=\{uv:u,v\in R\}.
~~~

Then $\log M(P)\ge c(\ell,K,\eta)$ in every degree. Here $R^\ell=\{u^\ell:u\in R\}$. The polynomial can have repeated roots modulo $\ell$ and arbitrarily many conjugates with equal powers in characteristic zero. In particular, along any sequence with $M(P)\to1$, the multiplicative doubling of the full residual root set goes to infinity at each fixed prime where the distinct residual roots account for at least $\eta d$ of the degree. Any Frobenius-invariant subfamily of that size satisfies the same conclusion.

## Why bounded doubling gives a small subgroup

Write a finite abelian group additively. For a finite nonempty set $A$, write $sA$ for its $s$-fold sumset and $s\cdot A=\{sx:x\in A\}$ for its scalar dilation. Suppose $\ell\cdot A=A$ and $|A+A|\le K|A|$. Set $u=\lfloor K^5\rfloor$, choose an integer $t\ge1$ such that $\ell^t>1+2u(\ell-1)t$, and define

~~~math
 m=1+2u(\ell-1)t,\qquad C=K^2(m+1)^u.
~~~

Then $A$ lies in one coset of the subgroup $\langle A-A\rangle$, whose order is at most $C|A|$.

Indeed put $B=A-A$ and choose a maximal $X\subseteq 2B$ such that the translates $x+A$ for $x\in X$ are pairwise disjoint. Their union lies in $3A-2A$, which has size at most $K^5|A|$ by the Plünnecke–Ruzsa inequality. Hence $|X|\le u$. Maximality gives $2B\subseteq X+B$, so $jB\subseteq(j-1)X+B$ for every $j\ge1$, with $0X=\{0\}$. [Petridis, Theorem 1.2](https://arxiv.org/pdf/1101.3507#page=2)

Take $j=\ell^t$. An element of $(j-1)X$ is a sum of multiples $a_xx$ with $0\le a_x<\ell^t$. Write each $a_x$ in base $\ell$. Since $\ell\cdot B=B$, all the $\ell^ix$ belong to $2B$. At most $(\ell-1)t$ such terms suffice for any one $a_xx$, so $jB\subseteq mB$. Because $0\in B$ and $j>m$, the sumset has stabilized at $mB=(m+1)B$. The symmetry of $B$ gives $mB=\langle B\rangle$. The inclusion $mB\subseteq(m-1)X+B$ and $|B|\le K^2|A|$ give $|mB|\le(m+1)^u K^2|A|$. The bound is uniform in the ambient group and its order.

## A norm bound with repeated roots allowed

Apply the group result in the multiplicative group of a finite field containing $R$. Write $b=|R|$ and $k=|\langle R/R\rangle|$ so $k\le Cb$. For each $z\in R$ both $z$ and $z^\ell$ lie in the same coset of that subgroup, hence $z^h=1$ for $h=(\ell-1)k$.

For any $a\ge0$, factor $T^{h\ell^a}-1$ into $T^h-1$ and the $a$ polynomials $\Phi_{\ell^s}(T^h)$ for $1\le s\le a$. Every one of the $a+1$ factors $F$ vanishes on $R$ modulo $\ell$, since $\Phi_{\ell^s}(1)=\ell$. Write $\bar P,\bar F$ for the reductions. Multiplication by $F$ on $\mathbb Z[T]/P$ has kernel dimension $\deg\gcd(\bar P,\bar F)\ge b$ after reduction. Its determinant, the nonzero norm of $F(\alpha)$ for a root $\alpha$ of $P$, is therefore divisible by $\ell^b$, by integral Smith normal form. Multiplying these $a+1$ determinants and bounding each complex conjugate of $\alpha^{h\ell^a}-1$ gives

~~~math
 (a+1)b\log\ell\le d\log2+h\ell^a\log M(P).
~~~

Take $a=\lfloor\log2/(\eta\log\ell)\rfloor$. Since $h\le(\ell-1)Cb$, an explicit positive lower bound is

~~~math
 c(\ell,K,\eta)=
 \frac{(a+1)\log\ell-\eta^{-1}\log2}{(\ell-1)C\ell^a}>0.
~~~

A preassigned short order can also be tested by more efficient auxiliary polynomials. The group argument above derives a short order directly from the product set $RR$. [Auxiliary-polynomial estimates for partial residue periods](applying-auxiliary-polynomials-to-partial-residue-periods.md)

## When the number of distinct roots is sublinear

Keep $R^\ell=R$ and $|RR|\le Kb$. Let $m_z$ be the multiplicity of $z$ in $\bar P$. Suppose for some $L\ge1$ and some power $q=\ell^j$, $j\ge0$, that

~~~math
     q\le Ld/b,\qquad
     U=\sum_{z\in R}\min(q,m_z)\ge\eta d.
~~~

Then the uniform positive bound becomes

~~~math
 \log M(P)\ge
 \frac{(a+1)\eta\log\ell-\log2}{(\ell-1)CL\ell^a},
 \qquad a=\left\lfloor\frac{\log2}{\eta\log\ell}\right\rfloor.
~~~

Indeed $T^{hq}-1=(T^h-1)^q$ in characteristic $\ell$, so $\deg\gcd(\bar P,T^{hq}-1)\ge U$. Each $\Phi_{\ell^s}(T^{hq})$ reduces to $(T^{hq}-1)^{\varphi(\ell^s)}$ and detects at least the same multiplicities. Applying the preceding norm proof at stride $hq\le(\ell-1)CLd$ gives the estimate.

For example, it suffices that $R$ accounts for at least $\theta d$ roots with multiplicity and that $\sum_{z\in R}m_z^2\le Dd^2/b$ for fixed $0<\theta\le1$, $D\ge1$. Choose $q$ to be the smallest $\ell$-power at least $Dd/(\theta b)$. Then $q\le\ell Dd/(\theta b)$. The inequality $\min(q,x)\ge x-x^2/(4q)$ for $x\ge0$ gives $U\ge3\theta d/4$. This includes families with $b/d\to0$ in which all multiplicities are equal, or in which the maximum multiplicity is at most $Dd/b$ and the family carries a fixed fraction of the degree. If $b$ is small and the multiplicities concentrate enough to violate these conditions, the bound above requires a separate check of $U$.
