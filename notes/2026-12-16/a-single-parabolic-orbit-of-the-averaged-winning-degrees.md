# A single parabolic orbit of the averaged winning degrees

For a monic minimal polynomial $P$ of a nontorsion algebraic unit, form $P^{[n]}$ by raising its roots to their $n$th powers with multiplicities. Let $d_n$ be the least degree attaining the minimum of $2^{\deg P}\|P^{[n]}\|_1$. The norm is the sum of the absolute values of the coefficients. A first drop means that the degree-ten benchmark first loses at one of the widths $64,128,256,\ldots$. Define the integers

~~~math
 e_n=\begin{cases}0&n<4096,\\ d_n-10&n\ge4096,\end{cases}
 \qquad A_n=\sum_{j=1}^n e_j,\qquad
 B(z)=\sum_{m\ge1}\left(\sum_{n\mid m} A_n\right)q^m,\qquad q=e^{2\pi iz}.
~~~

This replaces the exponent $e_n$ in the logarithmic derivative of the normalized partition product by its running mean $A_n/n$. It retains the actual winning degrees. Möbius inversion recovers $A_n$ from the coefficients of $B$ and first differences recover $e_n$.

**Theorem.** If the benchmark persists, $B=0$. If a first drop occurs, the functions
~~~math
                 B_k(z)=(kz+1)^{-2} B\left(\frac{z}{kz+1}\right),
                         \qquad k=0,1,2,\ldots,
~~~
are linearly independent over $\mathbb C$. In particular a single nontrivial constant-coefficient linear relation among finitely many of these transforms would prove persistence. All transforms are powers of the same parabolic substitution.

Equivalently, use the modular coordinate $x=1/j(z)$, whose inverse at infinity has $q(x)=x+O(x^2)$, and form one integer Taylor series
~~~math
                 V(x(q))=\frac{E_4(z)}{E_6(z)}B(z).
~~~
**Existence of a homogeneous linear differential equation of any finite order over $\mathbb C(x)$ for $V$ is equivalent to benchmark persistence.** Equivalently its Taylor coefficients would satisfy an eventual linear recurrence with polynomial coefficients. No advance bound on the order is needed. The arithmetic step still missing is to establish any such identity for the unrestricted minimizing degrees.

## The limit at each return to the cusp

Write $a_n=A_n/n$ and $h=\inf_P\log M(P)$. The input on the degrees is as follows. Under persistence all $e_n=0$. After a first drop $e_n\ge46$ eventually. Always $d_n=o(n)$. If $h$ is attained, the $d_n$ have a finite Cesàro mean $\bar d$. If $h$ is unattained, $d_n\to\infty$. Thus after a drop $a_n\to a=\bar d-10\ge46$ in the attained case, and $a_n\to\infty$ in the unattained case, with $a_n=o(n)$ in both. [Degree means and first-drop alternatives](the-partition-product-of-the-least-winning-degrees.md) · [Modular coordinate and the original logarithmic derivative](a-modular-coordinate-for-the-winning-degree-partition-product.md)

Write $g|_2\gamma(z)=(cz+d)^{-2}g(\gamma z)$ for $\gamma$ with bottom row $(c,d)$, and $\gamma_k=\left(\begin{smallmatrix}1&0\\k&1\end{smallmatrix}\right)$ for integer $k$. Suppose first that $a_n\to a<\infty$. The classical Lambert sum with constant exponent one is $L_1=(1-E_2)/24$. From $B=\sum_{n\ge1}n a_n q^n/(1-q^n)$ we obtain $B-aL_1=o(v^{-2})$ uniformly in the real part at imaginary part $v\downarrow0$. Indeed each fixed head term is $O(v^{-1})$, and the tail is bounded by an arbitrarily small multiple of $\sum n/(e^{2\pi nv}-1)=O(v^{-2})$. For fixed $k\ne0$ and $z=iy$, $v=\operatorname{Im}(\gamma_k z)=y/|kz+1|^2$, so after applying the slash factor this error is $o(1)$ as $y\to\infty$. The weight-two transformation law for $E_2$ gives $(E_2|_2\gamma_k)(iy)\to1$. Its correction to $E_2(iy)$ is a constant multiple of $k/(kiy+1)$. Consequently
~~~math
          \lim_{y\to\infty}B_k(iy)=
          \begin{cases}0& k=0,\\ -a/24&k\ne0.\end{cases}
~~~
The $k=0$ entry uses the zero Fourier constant of $B$. [Transformation law for the weight-two Eisenstein series](https://www.jmilne.org/math/CourseNotes/MF.pdf)

For any $s\ge2$ the matrix $(B_{i-j}(iy))_{0\le i,j<s}$ tends to $(a/24)(I-\mathbf 1\mathbf 1^{\mathsf T})$. Its limiting singular values are $a/24$ with multiplicity $s-1$ and $(s-1)a/24$ with multiplicity one. In the attained first-drop case the least of them is at least $46/24$, independently of $s$. If a linear combination of $B_0,\ldots,B_{s-1}$ vanished, applying $|_2\gamma_{-j}$ and evaluating at $iy$ would put its coefficient vector in the kernel of this matrix or its transpose. Its limit is invertible. This proves independence and gives a dimension-independent margin at these cusps.

## A uniform distance from smaller rank after a drop

One finite cap makes the matrix estimate uniform over both possibilities for attainment. In the definition of $B$ replace $A_n$ by $\min(A_n,46n)$ and write $\widetilde B_k$ for the resulting transforms. All Fourier coefficients of the new Lambert series remain integers. If the benchmark persists the entire matrix is zero. After any drop, eventual $e_n\ge46$ gives $\liminf A_n/n\ge46$. Hence $\min(A_n/n,46)\to46$, even without using the mean-degree theorem. The preceding cusp calculation applies with $a=46$.

In particular, for every fixed $s\ge2$, in the operator norm induced by the Euclidean norm,

~~~math
 \lim_{y\to\infty}
 \inf_{\operatorname{rank}D<s}
 \left\|\big(\widetilde B_{i-j}(iy)\big)_{0\le i,j<s}-D\right\|
 =
 \begin{cases}
       0 &\text{under persistence},\\
       23/12 &\text{after any first drop}.
 \end{cases}
~~~

The distance to the singular matrices is the least singular value, by singular value decomposition. The limit matrix was computed above. This allows an approximate relation: a limiting lower distance strictly below $23/12$ along any unbounded sequence of heights, even at a single fixed size $s\ge2$, would prove persistence. No estimate of that strength for the actual input has been obtained.

## The case of unbounded mean degree

Let $S:z\mapsto-1/z$ and $T:z\mapsto z+1$. Since $a_n=o(n)$, the same head and tail estimate gives $|B(w)|=o((\operatorname{Im}w)^{-3})$ at small imaginary part. Here the comparison sum is $\sum n^2/(e^{2\pi n v}-1)=O(v^{-3})$. It follows that $g=B|_2S$ and each fixed integer translate $g(z+k)$ are $o(y)$ on bounded real strips as $y\to\infty$. Yet $|g(iy)|=B(i/y)/y^2\to\infty$ when $a_n\to\infty$. Keeping just $y\le n\le2y$ in the positive Lambert sum gives a lower bound by a fixed positive constant times the minimum of $a_n$ on that block.

Here a finite translation orbit *span* would force boundedness. To see this, let $G$ be a vector basis of such a span, with $G(z+1)=C G(z)$ for an invertible matrix $C$. Project to one generalized eigenspace, where $C=\exp(2\pi i(\lambda I+N))$ with $N$ nilpotent and $0\le\Re\lambda<1$. Multiplying $G$ there by $\exp(-2\pi iz(\lambda I+N))$ gives a one-periodic holomorphic vector. Its growth on a fundamental strip is at most polynomial in $y$ times $\exp(2\pi\Re\lambda\,y)$. In its Laurent expansion in $q$ every negative power vanishes by Cauchy's coefficient bound, since $\Re\lambda<1$. Undoing the multiplier now gives exponential decay if $\Re\lambda>0$. When $\Re\lambda=0$, the constant term contributes a polynomial in $z$ times $e^{2\pi i\lambda z}$, whose modulus factor is bounded above and below on bounded real strips. The $o(y)$ bound rules out a nonconstant polynomial, and the positive powers of $q$ give exponentially small errors. Thus every component is bounded at $iy$, contradicting the lower bound.

A finite linear relation among the nonnegative powers of an invertible translation implies a finite-dimensional span of its full integer orbit. Shift its first nonzero term to index zero and solve the relation both forwards and backwards. Since $\gamma_k=ST^{-k}S^{-1}$, a relation among the $B_k$ would yield just such a relation for translates of $g$. This proves independence also when $h$ is unattained.

Finally $E_4/E_6$ has weight $-2$, so weight-zero translates of $V$ equal the corresponding weight-two translates of $B$ multiplied by the common function $E_4/E_6$. A homogeneous linear equation of order $r$ in the invariant coordinate $x$ puts all these translates in a solution space of dimension at most $r$ at an ordinary point. Independence after a drop rules this out at every finite order. Persistence gives the zero solution. The differential equation and polynomial recurrence formulations agree by the usual coefficient comparison and summation, with differentiation to remove any finite initial polynomial. All Taylor coefficients are integers because $x=\Delta/E_4^3$ has integral reversion and $E_4/E_6$ has integral expansion at infinity.
