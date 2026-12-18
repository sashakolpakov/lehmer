# The poles of the score generating function along one geodesic

Let $`G_j=\min_P 2^{\deg P}\lVert P^{[j]}\rVert_1`$, where $`P`$ ranges over minimal polynomials of nontorsion algebraic units. The polynomial $`P^{[j]}`$ raises its roots to their $`j`$th powers with multiplicity, and the norm sums the absolute coefficients. Use either of the following sets of positive indices.

* For $`N=2`$, fix $`\lambda>1`$ and take $`S=\{m\text{ odd}:G_m\ge\lambda^m\}`$. All odd indices occur if every such unit has Mahler measure at least $`\lambda`$. A unit of smaller measure makes $`S`$ finite. [Threshold comparison](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md#proof)
* For $`N=31`$, take $`S=\{m:G_{64m^6}/1024\text{ is an odd integer}\}`$. All positive indices prime to 31 occur if the degree-ten Lehmer polynomial attains the least measure. A unit of smaller measure makes $`S`$ finite and is equivalent to a strict drop on the dyadic grid starting at 64. [Parity selector](a-hyperbolic-orbit-sign-test-for-the-score-product.md#the-period-of-the-logarithm) · [Dyadic equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

With $`q=e^{2\pi iz}`$, define

~~~math
 H(z)=(1-N)z+\frac{24}{2\pi i}\sum_{m\in S}\log(1-q^m),
 \qquad V(z)=e^{2\pi i H(z)} .
~~~

Each logarithm uses its Taylor series at $`q=0`$. Let

~~~math
 \gamma=\begin{pmatrix}1&2\\N&2N+1\end{pmatrix},\quad
 \alpha=-1+\sqrt{1+2/N},\quad\beta=-1-\sqrt{1+2/N},\quad
 t=(N+1+\sqrt{N(N+2)})^{-2}.
~~~

Start at the top of the geodesic from $`\beta`$ to $`\alpha`$, namely $`z_0=-1+i\sqrt{1+2/N}`$, and put $`z_k=\gamma^kz_0`$. The generating function of successive increments is

~~~math
 B(w)=\sum_{k\ge0}\big(H(z_{k+1})-H(z_k)\big)w^k .
~~~

**Theorem.** For the full selector, $`B(w)=3(1-N)/(1-w)`$. For a finite selector, $`B`$ extends meromorphically to the plane. Its poles are simple and occur precisely at $`t^{-j}`$ for integers $`j\ge1`$. Every pole recovers the same integer $`A`$ through

~~~math
 \frac{1}{\alpha-\beta}\Re\!\left(
 \frac{\mathop{\mathrm{Res}}_{w=t^{-j}} B(w)}{i^j(t^{-j}-1)}
 \right)=A,\qquad A=1-N+12\sum_{m\in S}m .
~~~

The limit

~~~math
 L_N=\lim_{k\to\infty}
 \frac{\log |V(z_{k+1})|-\log |V(z_k)|}
 {2\pi(1-t)(\alpha-\beta)t^k}
~~~

equals zero for the full selector and $`A`$ for a finite selector. Thus a proof of $`|L_2|<1`$ for any fixed $`\lambda>1`$ would establish a positive Mahler-measure gap. A proof of $`|L_{31}|<6`$ would establish optimality of the degree-ten benchmark. Both estimates remain open for the unrestricted scores.

## Proof

For the full selector the discriminant product gives $`V(z)=\Delta(z)/\Delta(Nz)`$. Translation $`Tz=z+1`$ adds $`1-N`$ to $`H`$. Discriminant inversion gives $`V(Wz)V(z)=N^{12}`$ for $`Wz=-1/(Nz)`$, so $`H(Wz)+H(z)`$ is constant. Hence $`U=WT^{-1}W^{-1}`$ also adds $`1-N`$. Since $`\gamma=UT^2`$, its increment is $`3(1-N)`$. The moduli on the orbit are equal. [Discriminant transformation and the level-31 winding argument](a-hyperbolic-orbit-sign-test-for-the-score-product.md#the-period-of-the-logarithm)

For a finite selector the irrationality of $`\alpha`$ makes each Euler factor nonzero there. Its logarithm extends from above to a neighborhood of $`\alpha`$. In the coordinate $`v=(z-\alpha)/(z-\beta)`$, the action is $`v\mapsto tv`$ and $`v(z_0)=i`$. Write

~~~math
 z(v)=\alpha+(\alpha-\beta)\frac{v}{1-v},
 \qquad H(z(v))=a_0+\sum_{j\ge1}a_jv^j .
~~~

For real $`x`$ close to $`\alpha`$, the argument of $`1-e^{2\pi i m x}`$ is $`\pi(\{mx\}-1/2)`$ modulo $`2\pi`$. Each floor is constant near $`\alpha`$, so $`\Re H(x)=Ax+\text{constant}`$. Comparing Taylor coefficients on the real $`v`$-axis yields $`\Re a_j=(\alpha-\beta)A`$ for all $`j\ge1`$. Since $`A\equiv1-N\pmod{12}`$, all these coefficients are nonzero for both levels.

Choose an integer $`K\ge0`$ with $`t^K`$ strictly inside the Taylor radius. Apart from its polynomial of terms with $`k<K`$, $`B`$ equals

~~~math
 w^K\sum_{j\ge1}
 \frac{a_j(t^j-1)(it^K)^j}{1-wt^j}.
~~~

This follows by summing geometric series for $`|w|<1`$. The sum converges locally uniformly away from the stated poles by absolute Taylor convergence. At $`w=t^{-j}`$ only the $`j`$th summand has a pole, with residue $`a_j i^j(t^{-j}-1)`$. Finally $`H(z_k)=a_0+ia_1t^k+O_S(t^{2k})`$. Taking imaginary parts and using $`\log|V|=-2\pi\Im H`$ gives the claimed real limit.
