# Binary subset sums from a Markov eigenvalue in the prime field

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $Y_m(x)$ the number of different sums of subsets of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Let $K$ be an $N$ by $N$ rational matrix with each absolute row sum at most one. Its entries must have denominators prime to $p$. Let $\mu=\dim_{\mathbb F_p}\ker(xI-K\bmod p)>0$ for $x\in\mathbb F_p^\times$. Write
~~~math
 R(T)=L\det(TI-K)\in\mathbb Z[T]
~~~
in primitive form with positive leading coefficient $L$. In particular $p\nmid L$. An ordinary Markov transition matrix is one example. The matrix, dimension and eigenvalue may all vary with $p$.

**Positive growth at the original width.** If $\operatorname{ord}_p(x)\ge n$, a sufficient condition for $Y_n(x)>e^{n/55}$ at every sufficiently large prime is
~~~math
   \frac{\ln L+\ln\operatorname{per}(I+|K|)}{12\mu}
           +\frac{3N}{160\mu\ln p}\ \le\ 1 .                            \tag{1}
~~~
Here $|K|$ is the entrywise absolute value, and $\operatorname{per}$ is the permanent. More generally, fixed upper bounds on $N/(\mu n)$ and $(\ln L+\ln\operatorname{per}(I+|K|))/\mu$ give a uniform positive lower bound on $\ln Y_n(x)/n$. Both estimates hold simultaneously for all the matrices satisfying their conditions.

If only $x^j$ is given as an eigenvalue, (1) still gives growth at $x$ itself after replacing $N$ by $jN$ and retaining the eigenspace dimension at $x^j$. Indeed, on $j$ copies of the state space use deterministic identity transitions from each layer to the next and the original transitions $K$ at the last step back to the first layer. The characteristic polynomial is $\det(T^j I-K)$, the primitive denominator is still $L$, and the nonzero $x$-eigenvectors are determined by their first layer. Disjoint directed cycles correspond exactly to disjoint directed cycles of $K$ with the same edge products, so the permanent bound is unchanged. The direct prefix estimate below likewise applies with degree $jD$ when the discarded factor evaluated at $x^j$ is nonzero. A root of a nonzero nontorsion eigenvalue stays nontorsion, and every root of a torsion eigenvalue is torsion.

There is a graph bound for the permanent. If at most $b$ vertex-disjoint directed cycles fit in the support of $K$, counting loops as cycles, then $\operatorname{per}(I+|K|)\le2^b$. In an irreducible Markov chain with at least one branching state, every directed cycle passes through a branching state. Consequently $b$ can be bounded by the number of branching states. For example, in an irreducible chain with deterministic transitions except for $k$ fair binary choices of successor (one at each of $k$ states), (1) holds whenever $k\ln4/(12\mu)+3N/(160\mu\ln p)\le1$. The paths between these states can have arbitrary lengths within the given size bound.

**An injective prefix.** Remove from $\det(TI-K)$ all characteristic-zero cyclotomic factors, with multiplicities, and all powers of $T$. Let $D$ be the degree of the remaining polynomial. Suppose the discarded part has no zero at $x$ modulo $p$. This last condition holds, for instance, at every $x\ne1$ for an irreducible aperiodic Markov matrix and nonzero $x$. For such an eigenvalue, all $2^m$ words in the first $m$ positions are different whenever
~~~math
                D\ln m+(m-1)\ln L <\mu\ln p .                           \tag{2}
~~~
In particular if $D=o(\mu n/\ln n)$ and $(\ln L)/\mu\le\ln2+o(1)$, then $Y_n(x)\ge p^{1-o(1)}$ at every prime in the family. The same degree assumption forces $(\ln L)/\mu\ge\ln2-o(1)$, since $2^n>p$. For general $D$ the proof below replaces $D\ln m$ by a sum sensitive to the actual complex spectrum. [Peripheral eigenvalues of Markov matrices, Proposition 11.2.1](https://www.math.northwestern.edu/documents/book-markov-chains.pdf#page=308)

## Why eigenspace dimension enters the norm

Suppose $P$ is a monic irreducible nontorsion unit polynomial with a root $\alpha$ and $P(x)=0\bmod p$. At least one conjugate of $\alpha$ has modulus greater than one, whereas every eigenvalue of $K$ has modulus at most one. Therefore $R(\alpha)\ne0$. Put $d=\deg P$ and $H=\ln M(P)$. Then
~~~math
   \mu\ln p\ \le\ \ln |N_{\mathbb Q(\alpha)/\mathbb Q}R(\alpha)|
        \ \le\ d\ln\|R\|_1+NH.                                         \tag{3}
~~~
For the first inequality use the ring $\mathbb Z_{(p)}$ of rationals whose denominators are prime to $p$. On the finite free $\mathbb Z_{(p)}$-module $\mathbb Z_{(p)}[\alpha]^N$, the cokernel of $\alpha I-K$ maps onto the cokernel of $xI-K$ over $\mathbb F_p$ by evaluating $\alpha$ at $x$. Hence its determinant as a rational linear map has $p$-adic valuation at least $\mu$. That determinant is the norm of $\det(\alpha I-K)$, and $L$ is a $p$-adic unit. The upper bound follows by multiplying $|R(z)|\le\|R\|_1\max(1,|z|)^N$ over the conjugates. This proof works at ramified primes and for nonsemisimple reductions.

To bound $\|R\|_1$, choose one successor independently at each vertex, with probabilities $|K_{ij}|$, and no successor with the remaining probability. Give a chosen edge its entry's sign. For the resulting signed matrix $U$ having at most one nonzero entry in each row, row independence and multilinearity give $\det(TI-K)=\mathbb E\det(TI-U)$. The latter determinant before averaging is a monomial times the product of $T^\ell-s$ over the directed cycles, with $\ell$ their lengths and $s=\pm1$ their sign products. Its coefficient norm is at most $2^{\#\text{cycles}}$. The expectation of that upper bound is exactly $\operatorname{per}(I+|K|)$, since expanding $2^{\#\text{cycles}}$ counts all subcollections of disjoint realized cycles. This proves both coefficient bounds. For $k$ fair binary rows the row denominators give $L\le2^k$.

If the order condition holds and $\ln Y_n(x)/n\le1/55$, the fixed-scale inverse estimate supplies a marked $P$ with $d\le(\ln p)/12$ and $H<3/160$. Substituting in (3) gives the strict contradiction in (1). Along any sequence with $g=(\ln Y_n(x))/n\to0$, the measured inverse gives $H=O(g)$ and $d/n=O(g/\ln(1/g))$. The right side of (3) divided by $\mu n$ then tends to zero under the two fixed bounds, whereas $\ln p/n\to\ln2$. [Fixed-scale inverse and height constant](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Degree and measure at small growth](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## A direct estimate for binary word differences

Write the monic rational characteristic polynomial as $G(T)B(T)$ where $G$ is the discarded monic integer factor described above. Then $LB(T)$ is primitive integral by monic division and Gauss's lemma. Take the quotient of the rational vector space by the invariant subspace $\ker G(K)$. Coprimality in characteristic zero gives characteristic polynomial $B$ on the quotient. The intersection of the invariant subspace with $\mathbb Z_{(p)}^N$ is saturated, so reduction at $p$ of this lattice and its quotient is exact. Its own characteristic polynomial is $G$. Since $G(x)\ne0\bmod p$, the $x$-eigenspace injects into the reduced quotient. Denote its induced operator by $K'$.

If different binary words coincide at $x$, trim their difference to a polynomial $W$ with at most $m$ terms, degree at most $m-1$, constant coefficient $\pm1$ and leading coefficient $\pm1$. Every root of $W$ is an algebraic unit. Every eigenvalue of $K'$ has all conjugates in the closed disk and is nonzero and nontorsion, hence cannot be an algebraic unit by Kronecker's theorem. Thus the integer $\operatorname{Res}(LB,W)=L^{\deg W}\det W(K')$ is nonzero. Because $W(K')$ kills a space of dimension at least $\mu$ over $\mathbb F_p$, this integer is divisible by $p^\mu$. Over $\mathbb C$ its log absolute value is at most
~~~math
   (m-1)\ln L +
     \sum_{\lambda}\ln\!\left(\sum_{i=0}^{m-1}|\lambda|^i\right)
       \le (m-1)\ln L+D\ln m ,
~~~
where the eigenvalues are counted with algebraic multiplicity. This proves (2). For the near-full conclusion take $m=\lfloor(1-\epsilon)n\rfloor$ for each fixed $\epsilon>0$ and then let $\epsilon$ decrease. Applying the collision bound with $m=n$ gives the necessary lower bound on $\ln L$.

## The affine walk on the full prime field

For comparison the canonical binary walk uses the $p$ states of $\mathbb F_p$ and sends $v$ to $xv$ or $xv+1$ with equal probability. For its transition operator on functions, the reduced space has basis $1,v,\ldots,v^{p-1}$. In this basis it is triangular, since it sends $v^j$ to $((xv)^j+(xv+1)^j)/2$ with diagonal entry $x^j$. If $r=\operatorname{ord}_p x>1$, the eigenvalue $x$ has algebraic multiplicity $(p-1)/r$. Thus $N/\mu\ge pr/(p-1)$. In particular at $r/n\to\infty$ condition (1) cannot be supplied by this full-state representation. Finding a suitable smaller representation, or proving exponential growth without it at the remaining marks, is open. [Relation between the original binary walk and the subset-sum formulation](https://arxiv.org/pdf/1810.13363#page=2)
