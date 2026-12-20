# One covariance matrix for all character rows

Given a sum $X$ in an abelian group, add independent random multiples of a list of targets. The conditional means of the new bits give one real positive semidefinite matrix. Its trace is bounded by the gain in entropy. It controls **every** character visible in the new distribution, including characters chosen after the list is fixed.

In particular the volume of a parallelepiped of $r$ short rows is at most a constant to the power $r$ times the entropy gain divided by $r$ to the power $r/2$. At algebraic units there is also a lower bound on the volume of independent rows. Using the two together gives an [exact rank bound on random samples](exact-rank-of-all-short-phase-rows-on-a-spaced-sample.md#one-rank-in-the-prime-cycle).

## The finite inequality

Take any discrete $X$ of finite entropy in an abelian group, fixed elements $y_1,\ldots,y_m$, and independent bits $B_j$ of mean $q=1/4$, independent also of $X$. Put

~~~math
 \begin{aligned}
       Y&=X+\sum_j B_j y_j,\qquad L=\mathsf H(Y)-\mathsf H(X),
    \\ Z_j&=\mathbb E[B_j-q\mid Y],\qquad S=\mathbb E[ZZ^{\mathsf T}],
            \qquad R=S+\mathop{\mathrm{diag}}(S).
 \end{aligned}
~~~

Here $`\mathop{\mathrm{diag}}(S)`$ is the diagonal matrix retaining the diagonal of $S$. Use nats and write $e(u)=\exp(2\pi\mathrm i u)$. For any additive character $\chi$ with values in $\mathbb R/\mathbb Z$ write $a_j=\langle\chi(y_j)\rangle$ for the representative in $[-1/2,1/2)$, $a=(a_j)$ as a column, and $\phi=\mathbb E e(\chi(Y))$.

**Theorem.** There is an absolute constant $C_0$ such that

~~~math
 \boxed{\displaystyle
     \mathop{\mathrm{tr}}R\le L,\qquad
     aa^{\mathsf T}\preceq C_0\big(|\phi|^{-2}-1\big)
                           (1+\|a\|_2^2)\,R\quad(\phi\ne0).}         \tag{1}
~~~

The order is the usual order of quadratic forms on real vectors. The denominator uses the modulus of the mean of the character. No bound on $m$ or the number of characters enters.

To prove the trace assertion use independence of the bits and Pinsker's inequality,

~~~math
       L=I(B;Y)\ge\sum_j I(B_j;Y)
                     \ge 2\sum_j\mathbb E Z_j^2=\mathop{\mathrm{tr}}R.
~~~

For the matrix assertion independence gives the exact identity

~~~math
       \mathbb E[Z_j e(\chi(Y))]=\phi f(a_j),\qquad
          f(t)=q(1-q)\frac{e(t)-1}{1-q+q e(t)} .
~~~

Indeed in the product for the mean replace the factor at $j$ by its expectation with the bit centered. Since $\mathbb E Z=0$, Cauchy–Schwarz with the centered character gives for every real vector $v$,

~~~math
          \left|\sum_j v_j f(a_j)\right|^2
                \le (|\phi|^{-2}-1)v^{\mathsf T}Sv .               \tag{2}
~~~

On $[-1/2,1/2]$ we have $|f(t)|\ge4q(1-q)|t|$ by the chord bound. Also $f(t)=2\pi\mathrm i q(1-q)t+O(t^2)$ by Taylor's formula since the denominator stays away from zero. Testing (2) on coordinate vectors first, we get

~~~math
 \begin{aligned}
         a_j^2&\ll (|\phi|^{-2}-1)S_{jj},
      \\ \left(\sum_j |v_j| a_j^2\right)^2
             &\le\|a\|_2^2\sum_j v_j^2 a_j^2
                 \ll\|a\|_2^2 (|\phi|^{-2}-1)
                            v^{\mathsf T}\mathop{\mathrm{diag}}(S)v .
 \end{aligned}
~~~

Together with (2) this controls the linear term and proves (1). In particular entrywise linearization has a cost charged to the same trace, even when some turns are near half a revolution.

## A normalized version

Suppose $X$ is a sum of independent bits with means $p_i\le1/4$ multiplying $v_i$. For each character set

~~~math
          E_\chi=\sum_i p_i\langle\chi(v_i)\rangle^2
                             +\sum_j a_j^2 .
~~~

The elementary bound
$|1-p+p e(t)|^2=1-4p(1-p)\sin^2(\pi t)\ge \exp(-16\pi^2 p\langle t\rangle^2)$
for $0\le p\le1/4$ follows by $\ln(1-u)\ge-4u$ for $0\le u\le3/4$. Therefore for each fixed $D$,

~~~math
       0\lt E_\chi\le D\quad\Longrightarrow\quad
             \frac{aa^{\mathsf T}}{E_\chi}\preceq C_D R .            \tag{3}
~~~

Indeed $|\phi|^{-2}-1\le\exp(16\pi^2 E_\chi)-1\ll_D E_\chi$. In particular the estimate still controls directions whose total energy tends to zero. When the energy is zero the row vanishes.

### Consequences for matrices

Write $A$ for any matrix of $r$ rows $a^{\mathsf T}$ with $E_\chi\le D$, or for the rows normalized as in (3). In both cases $A=U R^{1/2}$ where each row of $U$ has Euclidean norm at most a constant depending only on $D$. This follows by diagonalizing $R$ and applying the quadratic inequality to the inverse on its range. The rows annihilate the kernel. Hence with $s_j(A)$ the singular values in decreasing order,

~~~math
 \boxed{\displaystyle
         \sum_j s_j(A)\le C'_D\sqrt{rL},\qquad
      \sqrt{\det(AA^{\mathsf T})}
                    \le\left(\frac{(C'_D)^2 L}{r}\right)^{r/2}.}    \tag{4}
~~~

For the first inequality use the product of the two Frobenius norms, by singular value decomposition and Cauchy–Schwarz. The second follows by taking the product of the $r$ singular values, padding with zeros, and using the arithmetic-geometric mean inequality. In fact all rows of every such matrix are within Euclidean distance $\epsilon$ of the same subspace of dimension at most $(C'_D)^2 L/\epsilon^2$, by using the eigenvectors of $R$ with eigenvalues greater than $\epsilon^2/(C'_D)^2$.

### A test from a single family of added sums

For an application with no sampling, use the [sparse progression as the initial sum](one-sided-phase-tests-and-a-common-list-of-extra-sums.md#seeds-with-almost-full-entropy). On its small-measure sequence $M=nH$ and the initial entropy is at least $M-o(M)$. Append any list of at most $n$ bounded-coefficient sums as in that result, each with bit bias $1/4$. The log size of the support remains at most $M+o(M)$, so $L=o(M)$ for every list. The same argument permits $m$ targets if $d\ln(1+m)=o(M)$ by increasing the coefficient sum bound in the embedding count.

Consequently the left side of the first bound in (4) is $o(M)$ on any $O(M)$ rows of bounded energy, even after the normalization in (3). This is a spectral version of the test by [successive scalar entropy increments](one-sided-phase-tests-and-a-common-list-of-extra-sums.md#an-ordered-inequality-in-any-abelian-group). The ordered test can ignore contributions from later targets. Here we use all targets and obtain control simultaneously in every real direction.
