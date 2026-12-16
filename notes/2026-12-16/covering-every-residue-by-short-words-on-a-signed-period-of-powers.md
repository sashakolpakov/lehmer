# Covering every residue by short words on a signed period of powers

Let $p$ be an odd prime, let $x\in\mathbb F_p^\times$ have order $r$, and put $d=\varphi(r)$. Let $t=r$ for odd $r$ and $t=r/2$ for even $r$. For every width $W\ge t$ and every residue $h\in\mathbb F_p$ there are integer digits $v_0,\ldots,v_{W-1}$ satisfying

~~~math
 \sum_{j=0}^{W-1}v_j x^j=h,\qquad
 \sum_{j=0}^{W-1}(2v_j-1)^2
       \le W-t+\frac{8e}{\pi}\,t\,p^{2/d}.                           \tag{1}
~~~

In particular, fix $a>0$, take the smallest even $W\ge(\ln p)/a$, and assume $d\ge W/2$. Throughout the indicated order range the right side is at most $(8e/\pi)e^{4a}W$. At $a=\ln\tau$, where $\tau=1.17628\ldots$ is Lehmer's degree-ten number, this proves the benchmark $14W$ first-index bound for every eligible odd order through $W$ and every eligible even order through $2W$. It applies at every prime and to every additive target, including $1/2$. Binary digits correspond to squared length exactly $W$. [Benchmark theta series and first-index criterion](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md)

## Why the signed period controls the dual lattice

Write $w=(1,x,\ldots,x^{t-1})^{\mathsf T}$ modulo $p$. The kernel $L=\{v\in\mathbb Z^t:w^{\mathsf T}v=0\bmod p\}$ has index $p$. Its ordinary Euclidean dual is $L^*=\mathbb Z^t+\mathbb Z\widetilde w/p$ for any integer lift $\widetilde w$. We show that every rank-$k$ sublattice of $L^*$ has covolume at least $p^{-k/d}$.

Put $\sigma=x^t\in\{1,-1\}$, interpreted as an integer sign, and let $C$ be multiplication by $T$ in the power basis of $\mathbb Z[T]/(T^t-\sigma)$. It is a signed cyclic permutation. Evaluation gives $C^{\mathsf T}w=xw$ modulo $p$, so $C^{\mathsf T}$ preserves $L^*$ in both directions. Any sublattice $M\subset L^*$ meets $\mathbb Z^t$ in index at most $p$. Every integral sublattice has covolume at least one by its integral exterior vector. Hence $\det M\ge1/p$ at every positive rank.

Let $b=(\ln p)/d$. For each rational subspace $U$ consider

~~~math
          f(U)=\ln\det(L^*\cap U)+b\dim U ,\qquad f(0)=0 .
~~~

A minimum exists by discreteness of exterior lattices in each rank. Log covolume is submodular on rational subspaces. To see this, project lattices off their common intersection, bound the volume of their combined basis by the product of the projected volumes, then saturate the sum. It follows that sums of minimizing subspaces still minimize. The minimizer of greatest dimension is unique, so the isometry $C^{\mathsf T}$ preserves it. [Lattice slopes under an automorphism](../../research/lehmer-mahler-measure/lattice-slopes-and-sparse-returns-of-binary-powers-at-every-prime.md#lattice-slopes-under-an-automorphism)

If the minimum is negative, this invariant $U$ has dimension $0<k<d$ by the bound $1/p$. Also $L^*\cap U$ has covolume less than one, so it contains a nonintegral $z$. The reduction of $pz\in U\cap\mathbb Z^t$ is a nonzero multiple of $w$. Let $D$ be the characteristic polynomial of $C^{\mathsf T}$ on $U$. It is a monic integral divisor of $T^t-\sigma$. Cayley–Hamilton applied to $pz$, then reduced modulo $p$, gives $D(x)=0$. All the factors of $T^t-\sigma$ divide $T^r-1$, and $p\nmid r$. The cyclotomic factors of $T^r-1$ are therefore pairwise coprime modulo $p$, and $x$ of exact order $r$ belongs only to $\Phi_r$. Thus $\Phi_r\mid D$ over $\mathbb Q$, contradicting $k<d$. This proves the dual sublattice bound.

Call a lattice weakly stable when every sublattice has covolume at least one in its span. The preceding bound makes $p^{1/d}L^*$ weakly stable. The Gaussian covering theorem of Letwin, Reis and Rothvoss applied to $p^{-1/d}L$ bounds the Euclidean covering radius of $L$ by $p^{1/d}\sqrt{2e/\pi}\,\mathbb E\|g\|_2\le p^{1/d}\sqrt{2et/\pi}$, where $g$ is a standard Gaussian in $\mathbb R^t$. Every target is an integral coset of $L$. Choose a member within this distance of $\mathbf1/2$ and append $W-t$ zeros. This proves (1). [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

## Shorter prefixes from divisors of the order

For any $s\mid r$ one can use the prefix $t=(r/s)\varphi(s)$ instead. Set $u=r/s$, $m=\varphi(s)$, let $\zeta_s$ have order $s$ in $\mathbb C$, and define the real positive definite matrices

~~~math
 G_{ij}=\frac{1}{m}\sum_{c\in(\mathbb Z/s\mathbb Z)^\times}
               \zeta_s^{c(i-j)}\quad(0\le i,j<m),\qquad
 B_s=(\det G)^{1/m}G^{-1},\qquad \rho_s=\frac{\operatorname{tr}B_s}{m}.
~~~

For $s=1$ take $G=B_s=(1)$. If $t\le W$, every residue has a representation of squared odd length at most

~~~math
                    W-t+\frac{8e}{\pi}\,\rho_s\,t\,p^{2/d}.          \tag{2}
~~~

In particular $\rho_1=\rho_2=1$ recovers (1). For every odd prime $\ell$ the constants for $s=\ell$ and $s=2\ell$ are both $2\ell^{-1/(\ell-1)}<2$. Thus, for example, when $6\mid r$ and $r\le3W$, every target satisfies (2) with $t=r/3$ and $\rho_6=2/\sqrt3$. Under the same totient assumption this gives a linear cap at every eligible mark in that larger range.

To prove (2), use multiplication by $T$ modulo $\Phi_s(T^u)$ for the new integral matrix $C$. The polynomial divides $T^r-1$ and vanishes at $x$. In the power basis, group sites by their residues modulo $u$. Multiplication cyclically permutes the $u$ blocks, applying the local companion $C_s$ of $\Phi_s$ at the wrap. The trace inner product $G$ on one primal block makes multiplication by $\zeta_s$ an isometry. Its inverse, normalized to determinant one, gives the inner product $B_s$ on a dual block. Thus $C^{\mathsf T}$ preserves the dual metric $B$ consisting of $u$ orthogonal copies of $B_s$.

The lattice $\mathbb Z^m$ in the $B_s$ metric is weakly stable. Indeed a negative minimum of log covolume would have a unique largest-dimensional minimizer as above. Its dimension would lie strictly between zero and $m$ since the full covolume is one. The isometry $C_s^{\mathsf T}$ has irreducible characteristic polynomial $\Phi_s$ and preserves no such rational subspace. Orthogonal sums preserve weak stability. For a sublattice of two summands, its kernel under projection to the second block has covolume at least one. Projection onto the second block contracts volume on the orthogonal complement of that kernel inside the sublattice span, and its lattice image also has covolume at least one. Multiply and iterate over the blocks.

In this metric every sublattice of $L^*$ again has covolume at least $1/p$ because $[L^*:\mathbb Z^t]=p$. The same invariant-minimizer argument now uses $D\mid\Phi_s(T^u)\mid T^r-1$. It proves that $p^{1/d}B^{1/2}L^*$ is weakly stable in ordinary Euclidean space. Apply the Gaussian covering theorem to its dual $p^{-1/d}B^{-1/2}L$ with the ellipsoid $B^{-1/2}$ applied to the Euclidean unit ball. The expected gauge is $\mathbb E\|B^{1/2}g\|_2\le\sqrt{\operatorname{tr}B}=\sqrt{t\rho_s}$. Transforming back and appending zeros gives (2).

For $s=\ell$ the trace matrix is $(\ell I-\mathbf1\mathbf1^{\mathsf T})/(\ell-1)$. The eigenvalues of $B_s$ are $\ell^{-1/(\ell-1)}$ with multiplicity $\ell-2$ and $\ell^{1-1/(\ell-1)}$ once. Their average gives the stated constant. Replacing a primitive $\ell$th root by its negative gives the order $2\ell$ matrix by conjugation with a diagonal sign matrix, preserving that average. The prefix condition $t\le W$ and the actual trace factor in (2) specify the scope of the extension. The benchmark bound at unrestricted eligible orders remains open.
