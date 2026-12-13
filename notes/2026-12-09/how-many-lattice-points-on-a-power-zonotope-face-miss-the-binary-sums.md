# How many lattice points on a power-zonotope face miss the binary sums

Let \(\alpha\) be an algebraic unit, \(O=\mathbb Z[\alpha]\), \(d=[\mathbb Q(\alpha):\mathbb Q]\), and work in \(O\otimes_{\mathbb Z}\mathbb R\). Write
\[
 S_n=\left\{\sum_{i=0}^{n-1}\epsilon_i\alpha^i:\epsilon_i\in\{0,1\}\right\},
 \qquad Z_n=\sum_{i=0}^{n-1}[0,\alpha^i].
\]
Fix \(s\ge2\). Suppose \(\alpha\) has \(s+1\) conjugates with pairwise ratios outside the roots of unity. There is a constant \(C_s\) depending only on \(s\) with the following property. For every \(n\) with \(n-1\ge (s-1)(C_s+1)t\), where \(t\) is the order of \(\alpha\) in \((O/2O)^\times\), there is an exposed \(s\)-dimensional face of \(Z_n\) with exactly \(2^s\) binary sums and at least
\[
 q^{\binom{s}{2}}-1 \quad\text{additional lattice points},\qquad
 \frac{n-1}{(s-1)(C_s+1)t}<q\le 2n.
 \tag{1}
\]
Here \(q\) is a power of two and \(t\le 2^d\). For fixed \(\alpha,s\) the proportion of lattice points attained on this face is \(O_{\alpha,s}(n^{-\binom{s}{2}})\). The count is for an exposed face. It gives no such upper bound on the occupied fraction in the interior of \(Z_n\).

## Which progressions can contain another power in their span?

Choose the \(s+1\) conjugates \(u_0,\ldots,u_s\) from the hypothesis. There are at most \(C_s\) pairs of integers \((k,j)\) with \(k>0\), \(j\ge0\), \(j\notin\{0,k,\ldots,(s-1)k\}\) for which
\[
 \det\big[1,\ u_i^k,\ \ldots,\ u_i^{(s-1)k},\ u_i^j\big]_{i=0}^s=0.
 \tag{2}
\]
For \(s=2\) the corresponding uniform bound for trinomials with three prescribed roots is due to Bilu and Luca. We give the argument for the progression of \(s\) exponents. [Trinomials with given roots](https://arxiv.org/abs/1908.01076)

Expand the determinant as a signed sum of \((s+1)!\) multiplicative characters of \((k,j)\in\mathbb Z^2\). At each zero choose a partition into minimal vanishing subsums. Divide each block by any designated term, moving that term to the other side. The tuple of character ratios ranges over a subgroup of rank at most two. The uniform nondegenerate unit equation theorem bounds the number of normalized ratio tuples in that block solely in terms of the block size. A two-term block fixes its single ratio. Taking the product over blocks and summing over partitions gives a bound depending only on \(s\) for the number of joint fibers. Each nonempty fiber is a coset in \(\mathbb Z^2\). [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/abs/math/0409604)

It remains to prove that a fiber through an admissible pair contains just that pair. If it had a nonzero direction \((a,b)\), the determinant at \((k+ma,j+mb)\) would vanish for every nonnegative integer \(m\). This determinant is an exponential sum in \(m\). After collecting terms with the same base, each coefficient would have to vanish, by the Vandermonde determinant.

Choose a real character \(\ell:\langle u_0,\ldots,u_s\rangle\to(\mathbb R,+)\) giving the \(u_i\) distinct weights. Such a character exists by passing to the free abelian quotient and avoiding the finitely many hyperplanes defined by the pairwise differences. If \(a\ne0\), the slopes of the columns are \(0,a,\ldots,(s-1)a,b\). Pairing the ordered slopes with the ordered weights maximizes the weight of a base. When all slopes are distinct, this gives a unique term, with nonzero coefficient. If \(b=ha\), \(0\le h<s\), exactly two assignments attain the maximum. Their bases agree, and their signed coefficient, up to a common nonzero factor, is
\[
 u_i^{hk}u_l^j-u_l^{hk}u_i^j.
\]
It is nonzero since \(j\ne hk\) and \(u_i/u_l\) is nontorsion. If \(a=0\), then \(b\ne0\). Expand in the last column instead. The bases \(u_i^b\) are distinct, and the coefficient at each is a nonzero scalar times the Vandermonde determinant in the other \(s\) numbers \(u_l^k\). This rules out every nonzero direction and proves (2).

For each \(k\) outside the at most \(C_s\) first coordinates of those pairs, \(1,\alpha^k,\ldots,\alpha^{(s-1)k}\) are independent by Vandermonde, and their real span in \(O\otimes\mathbb R\) contains no other nonnegative power. Indeed a real dependence among these lattice vectors gives a rational dependence by row reduction, hence a zero of (2) under the chosen embeddings.

## An exposed face and its integral points

Take \(v\ge0\) largest such that \((s-1)(C_s+1)t2^v\le n-1\). Among \(t2^v,2t2^v,\ldots,(C_s+1)t2^v\) choose a nonexceptional \(k\). Since squaring an element of \(1+2^mO\) places it in \(1+2^{m+1}O\) for \(m\ge1\), \(z=\alpha^k\) belongs to \(1+qO\) with \(q=2^{v+1}\). This gives both bounds on \(q\) in (1).

Choose a linear functional vanishing on \(1,z,\ldots,z^{s-1}\) and nonzero on every other generator among the first \(n\) powers. A finite union of proper hyperplanes in the annihilator cannot cover it. Maximizing the functional fixes all binary digits off these \(s\) sites and allows arbitrary digits on them. If \(A\) is the sum of the fixed positive sites, the face is \(A+\sum_{i=0}^{s-1}[0,z^i]\), and its binary sums are precisely its \(2^s\) vertices.

Put \(\gamma=(z-1)/q\in O\) and compare the two lattices
\[
 L=\sum_{i=0}^{s-1}\mathbb Z z^i,\qquad L'=\sum_{i=0}^{s-1}\mathbb Z\gamma^i.
\]
Expanding \(z^i=(1+q\gamma)^i\) gives \(L\subset L'\) by an integral triangular matrix with diagonal \(1,q,\ldots,q^{s-1}\). Its determinant is exactly \(q^{1+2+\cdots+(s-1)}\). The half-open parallelepiped in the basis \(1,z,\ldots,z^{s-1}\) contains one representative of each coset of \(L'/L\). Only its origin is a vertex, so all other representatives translate to missing lattice points. This proves (1).

## Which holes remain distinct in a prime cyclic group?

Let \(O\to\mathbb F_p\) send \(\alpha\) to \(x\) for an odd prime \(p\), and let \(H=\log M(\alpha)\). All the points constructed in the half-open face have the form \(A+\sum_{i<s} c_i\alpha^{ik}\), \(0\le c_i<1\), with \(D c_i\in\mathbb Z\) for \(D=q^{s-1}\). This follows by expanding \(\gamma^i\) in the \(z\)-basis. If
\[
                       (2nD)^d e^{(n-1)H}<p,                     \tag{3}
\]
the \(q^{\binom{s}{2}}-1\) missing points reduce to distinct residues outside the ordinary full \(n\)-site binary support \(S_n(x)\). To see this, subtract any two of the proposed points, or subtract an arbitrary binary endpoint, and multiply by \(D\). Whenever the original difference is nonzero, the result is a nonzero algebraic integer of the form \(F(\alpha)\), with \(\deg F<n\) and coefficients of absolute value at most \(2D\). Its absolute norm is at most the left side of (3), by applying the coefficient bound at every conjugate. If it reduced to zero, that nonzero integral norm would be divisible by \(p\).

In particular, for fixed \(\alpha,s\) with \(H<\ln 2\), (3) holds at \(n=\lceil\log_2p\rceil\) at every sufficiently large reducing prime. The holes lie in the reduction of a specified exposed face of the characteristic-zero model. The finite field itself requires no ordering or convexity structure.

Every hypothetical sequence of nontorsion algebraic units with \(H\to0\) eventually satisfies the conjugate hypothesis for each fixed \(s\). To check this, let \(a\) be a common multiple of the orders of all torsion ratios between conjugates and take \(F=\mathbb Q(\alpha^a)\). The degree of \(F\) is the number of conjugate classes modulo roots of unity. The relative norm \(\eta=N_{\mathbb Q(\alpha)/F}(\alpha)\) is a root of unity times \(\alpha^{[\mathbb Q(\alpha):F]}\), so is a nontorsion unit. Over each embedding of \(F\) all conjugates above it have the same modulus. Therefore \(H=[F:\mathbb Q(\eta)]\log M(\eta)\). For bounded \([F:\mathbb Q]\), Northcott finiteness and Kronecker's theorem bound this positive expression away from zero.

The triangular product thus counts actual missing residues for arbitrarily large fixed \(s\) along putative small-measure sources, taking the prime large after choosing the source. The desired lower bound counts occupied residues exponentially in \(n\). Formula (1) counts omitted residues on a face and does not give that lower bound.

For a small exact example take a root of \(T^4+T^3-T^2+T+1\). At width eleven the functional with power-basis coefficients \((0,-1,1,1)\) vanishes precisely on the sites \(0,5,10\), and is positive on \(2,3,4,9\). Here \(z=\alpha^5=1-2\alpha^2+2\alpha^3\), so \(s=3,q=2\). To reproduce the half-open face points, take \(A=\alpha^2+\alpha^3+\alpha^4+\alpha^9\) and add \((c_0+c_1z+c_2z^2)/4\), where \(0\le c_i<4\), \(c_1\) is even and \(c_0+c_1+c_2\equiv0\bmod4\). These are the eight representatives. At \(p=1823,x=79\) (order \(911\)), direct enumeration of the \(2^{11}\) ordinary words gives \(1263\) residues. The seven nonvertex representatives reduce to \(11,351,1097,1155,1437,1494,1777\), all outside that set. This checks the finite example at the natural width without invoking the sufficient norm inequality (3).

## An elementary count over all two-dimensional faces

For a reciprocal nontorsion unit with \(M(\alpha)<(3+\sqrt5)/2\), **every three distinct powers are linearly independent over \(\mathbb Q\)**. Indeed a dependence on two powers makes a power rational, hence a root of unity. A three-term relation can be divided by its lowest power and written \(a u+b v+c=0\), where \(u=\alpha^k,v=\alpha^j\), \(0<j<k\), and \(abc\ne0\) are rational coefficients. Inversion is a field automorphism, so \(a/u+b/v+c=0\) as well. Multiplication of the two expressions for \(bv,b/v\) gives \(ac(u+u^{-1})=b^2-a^2-c^2\). Thus \(F=\mathbb Q(u)\) is quadratic. The relative norm \(\eta=N_{\mathbb Q(\alpha)/F}(\alpha)\) is a root-of-unity multiple of a power of \(\alpha\), so it is a nontorsion quadratic unit. Its norm to \(\mathbb Q\) is \(+1\) because the conjugates of \(\alpha\) come in inverse pairs. Its integral trace has absolute value at least three. All relative conjugates have the same modulus over each embedding of \(F\), so \(M(\alpha)=M(\eta)\ge(3+\sqrt5)/2\), a contradiction.

In this reciprocal range each pair of sites generates a different two-dimensional direction space and an exposed parallelogram on those two generators. For a pair with gap \(tk\), the diagonal joining its two one-bit vertices contains at least \(2^{1+\nu_2(k)}-1\) missing interior lattice points by the dyadic divisibility above. Relative interiors of faces in different directions are disjoint. Hence the number of distinct missing points on such faces is at least
\[
 \sum_{1\le k<n/t}(n-tk)(2^{1+\nu_2(k)}-1)
 =\frac{n^2}{2t}\log_2(n/t)+O(n^2/t)
 \quad(n/t\longrightarrow\infty).
\]
To evaluate the sum group \(k=2^j u\) by odd \(u\). Each \(j\le\log_2(n/t)\) contributes \(n^2/(2t)+O(t4^j)\) before the subtraction of the ones, by \(\sum_{u<x,\ u\ {\rm odd}}(x-u)=x^2/4+O(1)\). The errors and the subtracted terms total \(O(n^2/t)\). All the dyadic denominators divide one power of two at most \(2n\). Thus all these points also remain distinct and missing at every reduction satisfying (3) with \(D=2^{1+\lfloor\log_2((n-1)/t)\rfloor}\), for \(n>t\). The corresponding count of occupied vertices uses a different argument. [Binary words with a unique or locally unique representation](how-many-ordinary-binary-words-are-isolated-at-a-slow-prime.md)
