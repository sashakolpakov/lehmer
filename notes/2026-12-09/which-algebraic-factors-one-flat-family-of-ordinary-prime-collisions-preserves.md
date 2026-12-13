# Which algebraic factors one family of ordinary prime collisions preserves

For a binary word $b$ of width $k$ put $B(z)=\sum_{i<k}b_i z^i$ and $K_k(r)=\sum_{i<k}r^{2i}$. Fix $A\ge2$. There is a partition of the binary cube, independent of the prime and multiplier, with at most $\exp(\epsilon_A k)$ cells, where

$$
\epsilon_A=64 A^{-2}\log(2e(1+2A^2)).
$$

Two words $b,b'$ in the same cell satisfy the following bound at **all complex points simultaneously**, with an absolute constant $C$ (one may take $200$):

$$
|B(z)-B'(z)|\le CA\sqrt{K_k(|z|)}.                                      \tag{1}
$$

In particular the root-mean-square scale on the entire unit circle is $O(A\sqrt{k})$. A difference of Hamming weight at least $\delta k$ has circle supremum at least $\sqrt{\delta k}$ by Parseval.

## Every fiber at the original prime

Given $x\in\mathbb F_p^\times$, write $Y=|S_k(x)|$. In a **single** ordinary endpoint fiber, at least $2^k/(Y e^{\epsilon_A k})$ words satisfy (1) on every pair. Greedy Hamming packing leaves at least $\exp(k(\log2-h_2(\delta)-\epsilon_A))/Y$ such words mutually at distance at least $\delta k$, for $0<\delta<1/2$. Here $h_2$ is binary entropy in nats. In a slow sequence with $k=\lfloor\log_2p\rfloor$ and $\log Y=o(k)$, $A$ may be fixed independently of the prime. The same conclusions apply to a shorter window using that window's $Y$.

For an arithmetic application take **all** the distinct nonconstant monic irreducible $Q\in\mathbb Z[T]$ with $Q(x)=0\pmod p$ that pass

$$
(CA)^{\deg Q}\prod_{Q(\lambda)=0}\sqrt{K_k(|\lambda|)}<p.                \tag{2}
$$

For $k\ge2$ this list is finite: (2) bounds the degrees and all the individual root radii, hence the integer coefficients, taking $C\ge1$. Put $G=\prod Q$. Within **every** ordinary $x$-fiber there are at most $e^{\epsilon_A k}$ joint characteristic-zero labels $B\bmod G$. Indeed equal endpoint and equal partition cell give a difference $W$ with $W(x)=0$. Its integer resultant with any listed $Q$ is divisible by $p$, but its absolute value by (1) is below $p$. Every listed irreducible divides $W$. The cell is independent of the choice and number of candidates.

For nonempty lists, the joint label determines the prime endpoint, since $G(x)=0\pmod p$. Thus support, Shannon entropy, and every Rényi entropy of the joint label exceed their respective ordinary values by at most $\epsilon_A k$, for any input law. This follows by splitting each atom into at most $e^{\epsilon_A k}$ parts, or by counting in the support case. Also,

$$
\log Y\ge \min(k,\deg G)\log2-\epsilon_Ak.                              \tag{3}
$$

Indeed all subsets of the first $\min(k,\deg G)$ monomials have different residues modulo $G$. The previous single-factor estimate controls the average fair collision loss for a given prime test, even at its critical value; (2) bounds the worst fiber for a simultaneous family subject to its margin. [Single-factor collision estimate](how-many-prime-collisions-can-escape-a-prescribed-algebraic-factor.md)

## A partition for every complex evaluation

Partition the exponent positions into $\{0\}$ and $[m,2m)\cap[0,k)$ for powers of two $m<k$. Use this partition and its reflection about $(k-1)/2$. For each block of $b$ sites, read its coefficient polynomial starting at exponent zero on the $32b$th roots of unity. For each real and imaginary coordinate $v$ record the signed integer $\operatorname{sgn}(v)\lfloor |v|/(A\sqrt b)\rfloor$. Reflected blocks may be read in reverse order, which only reflects Fourier phases and changes them by factors of modulus one.

Parseval gives total squared coordinate magnitude at most $32b^2$, since all coefficients are zero or one. The sum of absolute recorded integers is at most their squared sum, at most $32b/A^2$. Both full partitions together use $128k$ real coordinates and total recorded absolute sum at most $s=64k/A^2$. The number of possible recordings is at most $2^{\lfloor s\rfloor}\binom{128k+\lfloor s\rfloor}{\lfloor s\rfloor}\le e^{\epsilon_Ak}$, using monotonicity of $u\log(2e(1+128k/u))$.

In a fixed cell the grid values of each block difference polynomial are bounded in modulus by $2\sqrt 2 A\sqrt b$. They control its full circle supremum to an absolute factor. Indeed if $M$ is that supremum, the maximum principle on the reversed polynomial bounds its supremum on the circle of radius $1+1/b$ by $eM$. Cauchy's derivative estimate on circles of radius $1/b$ about points of the unit circle gives $|P'|\le ebM$. The nearest grid point is within arc length $\pi/(32b)$, so $M\le(1-\pi e/32)^{-1}\max_{\rm grid}|P|$.

For $r=|z|\le1$ the maximum principle now bounds the contribution of the block beginning at $m$ by $C_0 A r^m\sqrt m$. The sum of $1+\sum_{m=1,2,4,\ldots<k}r^m\sqrt m$ is $O(\sqrt{K_k(r)})$. For $r=1$ this is the geometric series in $\sqrt m$; for $r<1$ put $L=\min(k,(1-r)^{-1})$. The blocks up to $L$ cost $O(\sqrt L)$, and higher dyadic blocks cost another $O(\sqrt L)$ by $r^m\le e^{-m(1-r)}$. Finally $K_k(r)\asymp L$ by the geometric sum formula. For $r>1$ apply the same argument to the reversed word at $1/z$ and multiply by $r^{k-1}$. This proves (1). The estimates do not produce the growing sum of degrees in (3) that a uniform original exponential lower bound would require.

For explicit constants the grid factor gives $C_0<4$. The sum of $\sqrt m$ over dyadic $m\le L$ is at most $4\sqrt L$; the remaining terms are at most $\sqrt{2L}\sum_{j\ge0}2^{j/2}e^{-2^j}<2\sqrt L$, when present. Thus the sum including the constant is at most $7\sqrt L$. For $L\ge2$, the first $\lfloor L\rfloor$ terms of $K_k$ are each at least $(1-1/L)^{2L}\ge1/16$, giving $K_k\ge L/32$. For $L<2$ use $K_k\ge1$. Together these bounds permit $C=200$, also when $r=1$.

## A smaller Shannon cost under fair bits

For fair bits, center each coefficient by subtracting $1/2$ before making the same recordings. This does not affect (1), because only pair differences were used, or the counting bound, since Parseval only decreases. Each real grid measurement is now a centered sum of independent variables of individual range at most one. Its recorded signed integer $J$ satisfies $\Pr(|J|\ge j)\le2e^{-2A^2j^2}$ for integers $j\ge1$ by the exponential moment bound $\cosh t\le e^{t^2/2}$. In particular $\mathbb E J^2=\sum_{j\ge1}(2j-1)\Pr(|J|\ge j)\le C_1e^{-2A^2}$. Comparing its law with the probability on $\mathbb Z$ proportional to $e^{-A^2j^2}$ gives $H(J)\le A^2\mathbb E J^2+\log\sum_{j\in\mathbb Z}e^{-A^2 j^2}\le C_2e^{-A^2}$. There are $128k$ measurements and joint entropy is subadditive. For every nonempty collection in (2),

$$
0\le H(B\bmod G)-H(B(x))\le C_3 k e^{-A^2}.
$$

Likewise there is one ordinary fiber and one cell in it of size at least $\exp(k\log2-H(B(x))-C_3ke^{-A^2})$. This follows because the endpoint and the cell have combined entropy at most $H(B(x))+C_3ke^{-A^2}$ under uniform inputs. Thus a fraction $h$ of Shannon overhead only costs a factor $O(\sqrt{\log(2/h)})$ per conjugate in (2).
