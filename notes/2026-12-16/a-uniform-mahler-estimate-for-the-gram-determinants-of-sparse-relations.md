# A uniform Mahler estimate for the Gram determinants of sparse relations

Let $R(T)\in\mathbb C[T]$ have $s\ge2$ nonzero coefficients. After removing any initial monomial put $b=\deg R$. For $k\ge1$, let $\Delta_k$ be the Hermitian Gram determinant of the coefficient columns of $R,TR,\ldots,T^{k-1}R$, and set $\Delta_0=1$. Write $\ln M(R)=\int_0^1\ln|R(e^{2\pi it})|\,dt$. There is an absolute constant $C$ such that
~~~math
 0\le \ln\sqrt{\Delta_k}-k\ln M(R)
 \le (s-1)b\big[C+\ln(1+k/b)\big].                                    \tag{1}
~~~
No root separation or coefficient height occurs in this bound. It applies to complex coefficients, including when $R$ has repeated roots on the unit circle. In particular,
~~~math
 0\le \frac12\ln(\Delta_k/\Delta_{k-1})-\ln M(R)
 \le \frac{(s-1)b}{k}\big[C+\ln(1+k/b)\big].                           \tag{2}
~~~
Thus the last ratio tends to $M(R)^2$ uniformly in relative error for varying sparse polynomials whenever $(s-1)(1+\ln(1+k/b))=o(k/b)$.

## The cyclic shift estimate

Put $N=k+b$. On the coordinate basis $e_0,\ldots,e_{N-1}$ let $S_\theta e_j=e_{j+1}$ for $j<N-1$ and $S_\theta e_{N-1}=e^{2\pi i\theta}e_0$. This is a unitary map. Its first $k$ columns after applying $R(S_\theta)$ are exactly the original shift columns since their last occupied index is at most $N-1$. Hence the leading $k$-by-$k$ principal block of $R(S_\theta)^*R(S_\theta)$ is their Gram matrix.

For $\epsilon>0$ let $D=R(S_\theta)^*R(S_\theta)+\epsilon^2I_N$. The Schur complement of its leading block is at least $\epsilon^2 I_b$. In fact its quadratic form on $v\in\mathbb C^b$ is the infimum over $u\in\mathbb C^k$ of the form of $D$ on $(u,v)$, which is at least $\epsilon^2\|v\|^2$. The leading block has determinant at least $\Delta_k$. Multiplication of these two determinants and diagonalization of $S_\theta$ now give
~~~math
 \Delta_k\epsilon^{2b}\le
 \prod_{j=0}^{N-1}\big(|R(e^{2\pi i(j+\theta)/N})|^2+\epsilon^2\big).
~~~
Take logarithms, divide by two and integrate $0\le\theta<1$. The resulting bound is
~~~math
 \ln\sqrt{\Delta_k}
 \le N\ln M(R)-b\ln\epsilon+
         \frac N2\int_0^1\ln(1+\epsilon^2/|R(e^{2\pi it})|^2)\,dt .
                                                                         \tag{3}
~~~

## Controlling the integral near the zeros

Write $U=\max_{|z|=1}|R(z)|>0$ and $\alpha=1/(s-1)$. The Turán–Nazarov inequality on an interval of length one gives, for $0<v\le1$,
~~~math
           |\{t\in[0,1]: |R(e^{2\pi it})|\le Uv\}|
                            \le A v^\alpha                              \tag{4}
~~~
with an absolute $A\ge1$. Indeed the exponential polynomial has $s$ imaginary frequencies, and its supremum on the full interval is at most $(A/|E|)^{s-1}$ times its supremum on a measurable subset $E$ of positive length. The right side of (4) also bounds the measure for $v>1$. [Nazarov's inequality, Theorem 2.1 in Bownik and Speegle](https://arxiv.org/pdf/1206.1657#page=3)

Set $\eta=\epsilon/U\le1$. Integrating the distribution function of the logarithm gives
~~~math
 \frac12\int_0^1\ln(1+\epsilon^2/|R|^2)\,dt
      \le A\eta^\alpha\int_0^\infty(e^{2u}-1)^{-\alpha/2}\,du
      \le C\eta^\alpha/\alpha .
~~~
On $0<u\le1$ the integrand is at most $(2u)^{-\alpha/2}$, which has uniformly bounded integral for $0<\alpha\le1$. For $u\ge1$ it is $O(e^{-\alpha u})$ with an absolute constant. The finitely many zeros do not change the integral.

Choose $\epsilon=U(b/N)^{s-1}$. Then $N\eta^\alpha=b$. Since $M(R)\le U$, (3) yields the upper bound in (1).

For $k\le b$ there is also a bound linear in $k$. Integrating (4) against $dv/v$ gives $\ln(U/M(R))\le A/\alpha$. Hadamard's inequality on the original shift columns gives $\sqrt{\Delta_k}\le\|R\|_2^k\le U^k$. Thus the error in (1) is at most $A(s-1)k$ in this range. Combining the two estimates, at every $k,b\ge1$ the total error is at most $C'(s-1)b\ln(1+k/b)$ for an absolute $C'$.

## The lower bound and the last ratio

The distance of the last shift column from the span of its predecessors is $\sqrt{\Delta_k/\Delta_{k-1}}$. It is the least coefficient two-norm of $RQ$ over monic complex polynomials $Q$ of degree $k-1$. Parseval and Jensen give $\|RQ\|_2\ge M(RQ)=M(R)M(Q)\ge M(R)$. Multiplying these inequalities proves the lower bound in (1). Multiplying a minimizing $Q$ by $T$ shows the successive distances are nonincreasing, so the last one is bounded above by their geometric mean $\Delta_k^{1/(2k)}$. Equation (1) gives (2). [Shift-distance formulation](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Examples showing the size of the error

For $R=T^b-1$ the shifts separate by their indices modulo $b$. A nonempty class with $j$ shifts gives a tridiagonal Gram block with diagonal 2 and off-diagonal entries $-1$. Its determinant is $j+1$ by expansion in the last row. If $k=ub+v$ with $0\le v<b$, then exactly
~~~math
     \Delta_k=(u+2)^v(u+1)^{b-v},\qquad M(R)=1.
~~~
In particular $k=ub$ gives $\ln\sqrt{\Delta_k}=(b/2)\ln(1+k/b)$. This forces a logarithmic term in the total estimate (1).

The dependence on sparsity in that logarithmic term is also necessary up to a constant. For fixed $m,h\ge1$ take $R=(T^m-1)^h$, of degree $b=mh$ with $s=h+1$. A residue class with $j$ shift columns has Gram determinant equal to that for $j$ shifts of $(T-1)^h$. To compute its order of growth, let $V$ have rows indexed by $0\le i<h$ and columns by $0\le l<j+h$, with entries $\binom li$. This map records divided derivatives at one and has determinant one on its first $h$ columns. Its integral kernel has as a lattice basis the $j$ shifts of the monic polynomial $(T-1)^h$, by monic division. Its squared covolume is $\det(VV^t)$: surjectivity onto $\mathbb Z^h$ lets one complete a kernel basis with lifts of a standard basis, whose projected volume is $1/\sqrt{\det(VV^t)}$. Cauchy–Binet expresses $\det(VV^t)$ as the sum over $h$-element column subsets of their squared Vandermonde determinants divided by $(\prod_{i<h}i!)^2$. Each term is $O_h(j^{h(h-1)})$. For a lower bound, choose each column in a different one of $h$ disjoint intervals of length comparable to $j$, separated by gaps comparable to $j$, with constants depending on $h$. There are $\gg_h j^h$ such choices and each squared minor is $\gg_h j^{h(h-1)}$. The determinant is thus of order $j^{h^2}$ as $j\to\infty$. Multiplying over the $m$ residue classes gives
~~~math
  \ln\sqrt{\Delta_k}=\frac{(s-1)b}{2}\ln(1+k/b)+O_{m,h}(1)
                  \qquad(k\to\infty).
~~~
This example concerns the total determinant. For a binomial the single last-ratio error in (2) can be read directly from the exact block formula.
