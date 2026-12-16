# Partial residue periods that preserve the first-drop modular unit

Let $P_0=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ be the degree-ten benchmark, with Mahler measure $\lambda<11763/10000$. For the minimal polynomial $P$ of a nontorsion algebraic unit, write $d=\deg P$, let $P^{[m]}$ have the $m$th powers of its roots with multiplicity, and put $C_m(P)=2^d\|P^{[m]}\|_1$. The absolute values in the norm are ordinary real absolute values.

Consider the minimum over $P_0$ and **all** polynomials of degree $d\ge20$ satisfying either of the following conditions. The positive periods may vary with $P$. All gcd degrees include multiplicities.

* For some $k\le2d$, the gcd of $P\bmod2$ with $T^k-1$ has degree at least $7d/8$.
* For some $L\le4d$, the gcds of $P$ with $T^L-1$ modulo three and modulo five each have degree at least $d/2$.

This minimum is exactly $C_m(P_0)$ for every $m\ge1$. In particular its first-drop generating function is the level-31 modular unit below, with equality of every coefficient. These same competitors can also be removed from the unrestricted minimum at every width, since $P_0$ strictly beats each of them.

## Two bounds uniform in the degree

For $L\ge1$, put $A=|\operatorname{Res}(P,T^L-1)|$ and $B=|\operatorname{Res}(P,T^L+1)|$. These are positive integers. For each root $u$ of $P$ replace $u$ by $w=u$ if $|u|\le1$ and by $w=1/\bar u$ otherwise. The products $\prod|w^L\pm1|$ are the original products divided by $M(P)^L$. Applying Hölder to the two signs and using $|1-w^L|^2+|1+w^L|^2\le4$ gives
~~~math
                 M(P)^{2L/d}\ge (A^{2/d}+B^{2/d})/4.                 \tag{1}
~~~
For a prime $\ell$ the degree of $\gcd(P\bmod\ell,F\bmod\ell)$ is the nullity of multiplication by $F$ on $\mathbb F_\ell[T]/(P)$. By Smith normal form, $\ell$ to this degree divides the nonzero resultant. [Folded-root and nullity inequalities](../2026-12-14/two-cyclic-resultants-bound-the-real-salem-pair.md#separating-the-two-real-roots)

In the binary test take $L=2k$ and let $\eta=d^{-1}\deg\gcd(P\bmod2,T^k-1)$. Both factors $T^k\pm1$ and also $T^{2k}+1$ kill the indicated kernel modulo two. Hence $A\ge2^{2\eta d}$ and $B\ge2^{\eta d}$. By (1), if $k\le2d$ and $\eta\ge7/8$ then
~~~math
 M(P)^8\ge \frac{2^{7/4}(1+2^{7/4})}{4}>
               (11763/10000)^8.
~~~
For the strict inequality use $(3363/1000)^4<128$ and $(3363/1000)(1+3363/1000)/4>(11763/10000)^8$. The resulting lower bound on the measure is $1.17644939\ldots$. The optimization in the previously proved inequality (1) matters here because the margin above the benchmark is small.

In the test at three and five, $A\ge15^{d/2}$ by coprimality and $B\ge1$. Thus (1) gives $M(P)^{2L/d}\ge4$, so $M(P)\ge2^{1/4}>11763/10000$. More generally set $r_\ell^\pm=\deg\gcd(P\bmod\ell,T^L\pm1)$ and select any finite set of primes $E$. Formula (1) gives the simultaneous certificate
~~~math
 M(P)^{2L/d}\ge
 \frac{\prod_{\ell\in E}\ell^{2r_\ell^-/d}
       +\prod_{\ell\in E}\ell^{2r_\ell^+/d}}4 .
~~~
All contributions use the same integer period. No matching of individual roots across different characteristics is required.

## Why the minimum keeps the modular transformation law

Jensen and the coefficient bound on the root product give
~~~math
 2^d M(P)^m\le C_m(P)\le4^d M(P)^m.
~~~
For every competitor in the two tests, $2^d M(P)^m>2^{20}\lambda^m\ge C_m(P_0)$, proving the comparison simultaneously at all widths.

For any of these restricted minima $G_m$, set $c_r=(G_{64r^6}/1024)\bmod 2$ with values zero or one, and put $q=e^{2\pi i z}$. The parity of $\|P_0^{[64r^6]}\|_1$ is its value at one modulo two. The roots of $P_0\bmod2$ have order 31, so $c_r=1$ exactly when $31\nmid r$. The defining product for Dedekind's eta function gives
~~~math
 U(z)=q^{-5}\prod_{r\ge1}(1-q^r)^{4c_r}
      =\left(\frac{\eta(z)}{\eta(31z)}\right)^4,\qquad
 U(z)U(-1/(31z))=31^2 .
~~~
The first equality gives modularity in the generating variable itself. Its logarithmic derivative $-(q/4)d\log U/dq$ is the weight-two form $(31E_2(31z)-E_2(z))/24$. [Benchmark factorization modulo two](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial) · [Eta transformation](https://dlmf.nist.gov/23.18.E5)

For the unrestricted minimum the arithmetic alternatives are already known. In the absence of a smaller measure the same formula holds. A smaller measure makes the selected set finite. If $N$ is the first omitted index prime to 31 and $0<|q|\le r<1$, the analytic logarithm of the quotient by the benchmark $U_0$, normalized to zero at $q=0$, satisfies
~~~math
 \left|\log(U/U_0)\right|\le
          \frac{4r^N}{(1-r)(1-r^N)} .
~~~
This follows by summing $-4\log(1-q^j)$ over omitted indices. Therefore a late drop can preserve arbitrarily accurate agreement on any fixed compact subdisk. At the opposite cusp the difference survives. The normalized limit of $-y\log U(iy)$ as $y\downarrow0$ is $10\pi/31$ for the full eta quotient, by the transformation above and the pole $q^{-5}$. It is zero for every finite selector, since a finite product has logarithm $O(1+|\log y|)$ there. An independent positive lower limit for this quantity would establish the benchmark. The residue estimates above establish it for the stated family. The unrestricted lower bound remains open. [Arithmetic alternatives for the selector](a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

There is a corresponding test for the positive-gap conjecture alone. Fix any $1<t\le2$ and select the indices $r$ for which $3\nmid r$ and $G_r\ge t^r$, now using the unrestricted scores. Define $V_t(z)=q^{-1}\prod_{r\text{ selected}}(1-q^r)^{12}$. If every measure is at least $t$, every eligible index is selected. If some measure is below $t$, its fixed polynomial excludes every sufficiently large index by the upper score bound. Thus
~~~math
 \lim_{y\downarrow0}-y\log V_t(iy)=
 \begin{cases}
 2\pi/3 & \text{if every measure is at least }t,\\
 0 & \text{if some measure is below }t .
 \end{cases}
~~~
In the first case $V_t=(\eta(z)/\eta(3z))^{12}$ and the product of its values at $z$ and $-1/(3z)$ is $3^6$. This test requires a positive cusp limit at just one threshold $t>1$. [Ordinary threshold selectors](a-positive-hecke-norm-for-the-first-drop-and-ordinary-binary-growth.md#a-fixed-tolerance-for-a-first-drop)
