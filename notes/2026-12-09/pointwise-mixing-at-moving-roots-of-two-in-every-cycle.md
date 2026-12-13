# Pointwise mixing at moving roots of two in every finite cycle

Let $q\ge2$, $k\ge1$, and let $y$ be a residue modulo $q$. Suppose $y^k\equiv\pm2\pmod q$, or suppose $y$ is a unit and $y^{-k}\equiv\pm2\pmod q$. Let $\mu_N$ be the distribution of $\sum_{j=0}^{N-1}B_j y^j$ for independent fair bits $B_j$. At every modulus, simultaneously for all such roots and all $N\ge1$,
```math
 \max_{z\bmod q}|q\mu_N(z)-1|
    \le \left(1+4k(q/2^N)^{1/k}\right)^k-1.                              \tag{1}
```
In particular, for $0<\eta\le1$, the probability at **each** residue is within $\eta/q$ of $1/q$ once
```math
           N\ge \log_2 q+k\log_2(8k^2/\eta).                               \tag{2}
```
This gives pointwise cutoff at $\log_2 q$ uniformly over moving exponents with $k\ln(2k)=o(\ln q)$, along every sequence of admissible moduli and roots. Below $(1-\epsilon)\log_2q$ the support count $2^N$ gives total variation distance at least $1-q^{-\epsilon}$.

Earlier lattice estimates give full coverage with $\tfrac12 k\log_2\ln(2k)+O(k)$ additional sites and an original-width support bound $q\exp(-O(k))$. Estimate (1) controls the relative error of the probability at each individual residue. [Earlier binary support and covering estimates](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md)

## The digit box and its relation lattice

For the reciprocal cases, reversing the independent bits shows that multiplication by $y^{N-1}$ takes the endpoint law for $y^{-1}$ to the endpoint law for $y$. It suffices to treat $y^k\equiv b$ with $`b\in\{2,-2\}`$. For $0\le j<k$ put
```math
 m_j=\left\lfloor\frac{N+k-1-j}{k}\right\rfloor,\qquad L_j=2^{m_j}.
```
Group the sites by their index modulo $k$. The $`j`$th group contributes $A_j y^j$, with independent $A_j$ uniform on intervals of $L_j$ consecutive integers. For $b=2$ this follows from ordinary binary representation. For $b=-2$, replacing each bit at a negative positional weight by its complement translates the resulting binary interval. Its side length still equals $L_j$, including $L_j=1$ for every empty group. The product of the side lengths is $2^N$.

The map $v\mapsto\sum_{j<k}v_j y^j\pmod q$ from $\mathbb Z^k$ is onto, since the first coordinate has coefficient one. Write $\Lambda$ for its kernel, a lattice of index $q$. Identify the coefficient vectors with $\mathbb Z[T]/(T^k-b)$. Multiplication by $T$ preserves $\Lambda$. Put $s=\lfloor q^{1/k}\rfloor$. Among the $(s+1)^k>q$ vectors in $`\{0,\ldots,s\}^k`$ two belong to the same coset of $\Lambda$. Their difference is a nonzero $v\in\Lambda$ with $`\|v\|_\infty\le s`$.

The polynomial $T^k-b$ is irreducible by Eisenstein at two. Multiplication by $v$ in $\mathbb Q[T]/(T^k-b)$ is therefore invertible. In particular $v,Tv,\ldots,T^{k-1}v$ are linearly independent. Each vector has maximum coordinate at most $2s$ in absolute value, because the shift permutes the coordinates and multiplies wrapped coordinates by $b$. These vectors generate a full-rank sublattice $\Lambda'$ of $\Lambda$. Its centered half-open fundamental parallelepiped is contained in $[-R,R]^k$, where
```math
                            R=ks.                                           \tag{3}
```

## Counting each residue

Let $B$ be the product of real half-open intervals obtained by extending each integer digit interval a half unit past its extreme integer values. Write $M_z$ for the number of digit vectors in $B$ giving residue $z$. Every coset of $\Lambda'$ tiles $\mathbb R^k$ by translated copies of its fundamental parallelepiped centered at the coset points. The tiles centered inside $B$ are contained in the box obtained by extending $B$ by $R$ on each face. They cover, up to boundaries of volume zero, the box obtained by moving every face inward by $R$. When a contracted side vanishes its volume is zero. The coset of $\Lambda$ for $z$ is the union of $\det(\Lambda')/q$ cosets of $\Lambda'$. Summing these volume estimates over its cosets gives the integer inequalities
```math
             \prod_{j\lt k}(L_j-2R)_+\ \le\ qM_z\ \le\ \prod_{j\lt k}(L_j+2R),
             \qquad u_+=\max(0,u).                                         \tag{4}
```

Now $\mu_N(z)=M_z/2^N$ and $\min_j L_j\ge 2^{N/k-1}$. Set $u=2R/\min_j L_j$. Dividing (4) by $2^N$ traps $q\mu_N(z)$ between $(1-u)_+^k$ and $(1+u)^k$. The upper deviation dominates the lower by the binomial expansion for $u\le1$ and directly for $u>1$. Since $u\le4k(q/2^N)^{1/k}$, this proves (1). Under (2), $ku\le\eta/2$ and $e^{\eta/2}-1\le\eta$. At the original width $n=\lfloor\log_2q\rfloor$, (4) also gives the elementary bound
```math
                      |\mathop{\mathrm{supp}}\mu_n|\ge q/(1+8k)^k.
```
For the cutoff assertion one may take $\eta=1/\ln(2q)$ in (2). The hypothesis $k\ln(2k)=o(\ln q)$ implies $k\ln\ln(2q)=o(\ln q)$, by separating $k\le\sqrt{\ln q}$ and $k>\sqrt{\ln q}$.

## Several readings of the same word

The argument through (4) uses only the index of the relation lattice and its invariance under $T$. Consequently (1) and (2) hold on the additive group of every finite quotient of $\mathbb Z[T]/(T^k-b)$ by an ideal, with $q$ equal to the order of the quotient. For example, let $y_1,\ldots,y_h$ be distinct roots of the same $T^k-b$ modulo a prime $p$. Evaluation on these roots is onto $\mathbb F_p^h$, since the first $h$ monomials form an invertible Vandermonde matrix. At
```math
              N\ge h\log_2p+k\log_2(8k^2/\eta)
```
the probability of each prescribed vector of $h$ endpoints lies in $[(1-\eta)p^{-h},(1+\eta)p^{-h}]$. All coordinates use the same sequence of bits.

The earlier sup-norm covering-radius estimate also sharpens the dimension factor. In the coordinates weighted by $2^{j/k}$ it bounds the covering radius by $Cq^{1/k}\sqrt{\ln(2k)}$, and every weighted digit side has length at least $2^{N/k}$. A bounded fundamental region for the full relation lattice is obtained by assigning each point to a nearest lattice point, choosing displacement vectors in lexicographic order to resolve ties. Repeating the volume comparison for these regions gives
```math
      \max_z|q\mu_N(z)-1|
        \le \big(1+C'\sqrt{\ln(2k)}(q/2^N)^{1/k}\big)^k-1.
```
In particular, $\log_2 q+k\log_2(C''k\sqrt{\ln(2k)}/\eta)$ sites suffice with absolute constants. The index and irreducibility argument for that covering estimate applies to the finite quotients above. [Dual stability and the covering radius](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md#counting-and-covering-the-digit-box)

## Finite arithmetic check

For $2\le q\le119$ and $1\le k\le6$, there are 1,293 triples $(q,y,k)$ satisfying the stated direct or reciprocal condition, with $0\le y<q$. Exact integer counts at each width were obtained by adding the previous count at $z-y^{N-1}$ to the previous count at $z$. Inequality (4) held in all 319,240 residue readings at the four widths $n$, $n+k$, $n+4k$, and $1+\lfloor\log_2(q(16k^2)^k)\rfloor$. At the last width all relative errors were at most $1/2$, as in (2).
