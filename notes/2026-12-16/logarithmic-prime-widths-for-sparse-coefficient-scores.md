# Prime coefficients of the score series at logarithmic widths

Let $P$ be a monic polynomial of degree $d\ge1$. The roots of $P^{[j]}$ are the $j$th powers of those of $P$, counted with multiplicity. Write $L(F)$ for the sum of the absolute values of the coefficients and $H(P)=\log M(P)$ for logarithmic Mahler measure. The normalized score is $s_j(P)=j^{-1}\log L(P^{[j]})$.

**Theorem.** Fix an integer $k\ge2$ and $\epsilon>0$. For every $P$ with at most $k$ nonzero complex coefficients, the exceptional primes satisfy
~~~math
  \prod_{\substack{r\ {\rm prime}\\s_r(P)>H(P)+\epsilon}} r
      \le (2d)^{C(k,\epsilon)},\qquad s_j(P)\ge H(P)\quad (j\ge1).       \tag{1}
~~~
For each $\eta>0$, at least a fraction $1-\eta$ of the primes in $[U,2U]$ satisfy $H(P)\le s_r(P)\le H(P)+\epsilon$ whenever $U\ge C(k,\epsilon,\eta)\log(2d)$. This holds within any fixed reduced residue class with a constant also depending on the modulus. The constants are independent of the magnitudes of the coefficients. In particular any $A(d)\to\infty$ gives
~~~math
       \min_{r\le A(d)\log(2d),\ r\ {\rm odd\ prime}} s_r(P)
               = H(P)+o_k(1)\qquad(d\to\infty) .                        \tag{2}
~~~
The convergence is uniform in $P$ for each choice of $A$.

## The Eisenstein coefficients

For $q=e^{2\pi i z}$ in the unit disk put
~~~math
 J_P(z)=\sum_{31\nmid j}s_j(P)\frac{j q^j}{1-q^j},
 \qquad E(z)=\frac{31E_2(31z)-E_2(z)}{24}.
~~~
The inequality $s_j(P)\le\log L(P)$ follows by multiplying the $j$ rotations of $P$. It gives absolute convergence on compact subsets. The nonconstant coefficients of the weight-two Eisenstein series $E$ are those of the same Lambert series with $s_j$ replaced by $1$. For every prime $r\ne31$,
~~~math
 \frac{[q^r]J_P-[q]J_P}{[q^r]E-[q]E}=s_r(P).
~~~
Thus (1) identifies the scalar $H(P)$ multiplying the Eisenstein prime coefficients after subtracting the first coefficient. For fixed support size, almost all prime probes in a single window $U/\log(2d)\to\infty$ recover that scalar to vanishing error. The same proof works when the summation runs over odd indices, with $E=(2E_2(2z)-E_2(z))/24$. The [threshold series for the first drop](the-critical-cusp-error-for-modular-approximation-of-the-first-drop.md) uses minima over competing sources. The theorem here controls a series formed directly from the coefficients of each source.

## Proof of the exceptional prime bound

Write $P(e(t))=B\sum_{i=1}^u b_i e(a_i t)$, where $e(t)=e^{2\pi i t}$, $u\le k$, the $0\le a_i\le d$ are distinct, $B$ is the largest coefficient modulus and $\max_i|b_i|=1$. The monomial case is exact at every width. For $f(t)=P(e(t))/B$, $\lambda=1/(2(k-1))$ and $0<v<1$, the uniform small-value estimate is
~~~math
        {\rm meas}\{t\in[0,1]: |f(t)|<v\}\ll_k v^\lambda .
~~~
This is the one-variable case of [Dimitrov and Habegger, Lemma A.3(i)](https://msp.org/ant/2024/18-11/ant-v18-n11-s.pdf#page=49). Integrating the distribution function from zero to $\delta$ against $dv/v$ gives
~~~math
  \int_0^1 \big(\log\max(\delta,|f(t)|)-\log |f(t)|\big)\,dt
       \ll_k\delta^\lambda\qquad(0<\delta<1).                         \tag{3}
~~~

On the $u$-torus convolve $F(\theta)=\log\max(\delta,|\sum_i b_i e(\theta_i)|)$ with the product of the order-$T$ Fejér kernels. The resulting trigonometric polynomial $Q$ has frequencies $|h_i|<T$ and satisfies
~~~math
        \|Q-F\|_\infty\ll_k\frac{\log(2T)}{\delta T}.                  \tag{4}
~~~
Indeed translating the $i$th argument by $v$ changes $F$ by at most $2\pi\|v\|/\delta$, with $\|v\|$ denoting distance to the nearest integer. Integrating against the kernel bounded by $\min(T,1/(4T\|v\|^2))$ proves (4).

If a prime $r$ divides none of the nonzero integers $h\cdot a$ with $|h_i|<T$, averaging $Q(a_1t,\dots,a_ut)$ over $t+j/r$, $0\le j<r$, gives exactly its circle integral, uniformly in $t$. Frequencies with $h\cdot a=0$ contribute the same constant to both averages. All other frequencies vanish in both. Applying (3) and (4) bounds the corresponding discrete average of $\log |P|$ from above by
~~~math
           H(P)+O_k\left(\delta^\lambda+
                          \frac{\log(2T)}{\delta T}\right).             \tag{5}
~~~
The logarithm at a zero is interpreted as $-\infty$. Fix $\delta$ small and then $T$ large so the error is at most $\epsilon/2$.

Up to a unit-modulus factor, the product $\prod_{j=0}^{r-1}P(e(j/r)X)$ equals $P^{[r]}(X^r)$. Thus (5) bounds $r^{-1}\log\|P^{[r]}\|_\infty$ on the unit circle. The product has at most $(r+1)^{k-1}$ monomials, since a term is specified by the multiplicities of the $u$ input monomials, which sum to $r$. Parseval and Cauchy–Schwarz give
~~~math
 \frac1r\log L(P^{[r]})
   \le \frac1r\log\|P^{[r]}\|_\infty+\frac{k-1}{2r}\log(r+1).
~~~
This last error is at most $\epsilon/2$ above a threshold $r_0(k,\epsilon)$. The lower bound follows from $M(P^{[r]})=M(P)^r\le L(P^{[r]})$. The product of the exceptional primes therefore divides the product of the primes below $r_0$ times the product of the absolute values of the nonzero integers $h\cdot a$. The latter is at most $(kTd)^{(2T+1)^k}$. This proves (1). A prime in $[U,2U]$ spends at least $\log U$ of the exceptional primes' total logarithm. Dividing by the prime-counting asymptotic in that interval gives the asserted exceptional fraction, also in any fixed reduced residue class.

## An explicit rate in a growing window

Let $U\le d$ and $V=U/\log(2d)\to\infty$. Take $T=\lfloor V^{1/(2k)}\rfloor$ and $\delta=T^{-1/2}$. The exceptional divisors of the low frequencies have total logarithm $O_k(T^k\log(2kTd))$. The proportion of primes they occupy in the window is $O_k(V^{-1/2})$. At every other prime in the window (3)–(5) give
~~~math
        0\le s_r(P)-H(P)\ll_k
        V^{-1/(8k(k-1))}+\frac{\log(2U)}{U}.                          \tag{6}
~~~
Moreover $0\le s_j(P)-H(P)\ll_k1$ even at exceptional indices, since $s_j(P)\le\log L(P)\le\log B+\log k$ and (3) at $\delta\uparrow1$ gives $H(P)\ge\log B-O_k(1)$. In particular (6), with an enlarged constant, also bounds the mean error over all primes in the window.

## Dense polynomials presented as products and quotients

Suppose an identity $P^b=\prod_i F_i^{t_i}$ is given with $b$ a positive integer, the $t_i$ signed integers and the $F_i$ monic with at most $k$ terms and degrees at most $D$. Fix a bound $A$ on $\sum_i |t_i|/b$. Use the same window as in (6), with $D$ in place of $d$, and set $V=U/\log(2D)$. Then
~~~math
 \underset{U\le r\le2U,\ r\ {\rm prime}}{\rm mean}
 \left|\frac1b\sum_i t_i s_r(F_i)-H(P)\right|
       \ll_k A\left(V^{-1/(8k(k-1))}+\frac{\log(2U)}{U}\right).       \tag{7}
~~~
This follows by linearity of logarithmic Mahler measure, the triangle inequality, and the mean form of (6) applied to each factor. The number of factors can vary. In particular a fixed positive proportion of primes at which the signed measurement exceeds a proposed threshold by a fixed positive margin certifies that $H(P)$ exceeds the threshold, once the right side of (7) divided by that proportion is smaller than the margin.

## Consequence for the threshold and the first drop

For the threshold selector $S_t=\{j:31\nmid j,\ G_j\ge t^j\}$, restrict $G_j=\min_P 2^{\deg P}L(P^{[j]})$ to the minimal polynomials of nontorsion units with at most $k$ terms, or, more generally, units whose minimal polynomial is a factor of a polynomial with at most $k$ terms and cyclotomic cofactor. Here the polynomial with at most $k$ terms is monic and integral. On any nonempty such class and for some $t_k>1$, the selector gives the **exact** level-31 Eisenstein series, including its usual constant. Indeed the known fewnomial gap supplies $M(P)\ge t_k$ throughout this class, by multiplicativity and $M(\Phi_m)=1$. Thus $G_j\ge t_k^j$ at every width. [Dobrowolski's fewnomial bound](https://www.impan.pl/shop/publication/transaction/download/product/83526)

For the sharper degree-ten target $\tau=M(P_0)=1.176280\ldots$, fix $\rho>\tau$ and $\eta>0$. At a single window $U\ge C(k,\rho,\eta)\log(2d)$, suppose at least an $\eta$-fraction of primes have $L(P^{[r]})\ge\rho^r$. Apply (1) with an exceptional fraction strictly below $\eta$ and any $\epsilon<\log(\rho/\tau)$. One of these primes gives $H(P)>\log\tau$. At $d\ge20$ this excludes $P$ from beating the benchmark at **every** integer width $j$, since
~~~math
     2^d L(P^{[j]})\ge 2^d M(P)^j >
     4^{10}\tau^j\ge 2^{10} L(P_0^{[j]}).
~~~
The last estimate follows by multiplying $1+|\alpha|^j$ over the ten benchmark roots. The same exclusion follows from a proportion of large signed measurements in (7) at adequate $V$. The unresolved step for the sharp first drop is to establish such a lower score on enough primes for every competitor. For the weaker positive-gap threshold, the known constants $t_k$ still depend on $k$.

## Why a sublogarithmic window cannot give uniform recovery

For $D={\rm lcm}(1,\ldots,L)$, consider the four-term monic unit polynomial
~~~math
                  P_D(X)=X^D(X+4)+X+1 .
~~~
For large $D$, on the unit circle $4X^D$ strictly dominates the three remaining terms, so $D$ roots are inside. The polynomial is irreducible over the rationals. In fact any monic integral nonconstant factor would have a root outside because its constant term has modulus one and no root lies on the unit circle. There is exactly one outside root. It tends to $-4$, as follows by applying Rouché's theorem to $X^D(X+4)+(X+1)$ on any fixed circle $|X+4|=h$ with $0<h<1$. Hence $H(P_D)\to\log4$.

For every $1\le j\le L$, $j\mid D$. Up to a sign, the powered polynomial is
~~~math
          (4X^{D/j}+1)^j-(-1)^jX(X^{D/j}+1)^j .
~~~
Indeed multiply the rotated factors before replacing $X^j$ by $X$. The two supports are disjoint when $D/j\ge2$. Consequently $L(P_D^{[j]})=5^j+2^j$, and $s_j(P_D)\ge\log5$ throughout this initial interval. Since $\log D\sim L$, no sublogarithmic initial window works uniformly even for irreducible four-term units with exponent gcd one. This example establishes sharpness for recovery of $H(P)$ in the sparse class.

The same obstruction occurs at measure **exactly** $\tau$ among reciprocal irreducible polynomials. Take $R_D(X)=P_0(X^D)$, with the same $D$. In $K=\mathbb Q(\tau)\subset\mathbb R$ the positive number $\tau$ has no $q$th root for any prime $q$. Such a root would generate $K$, would be an algebraic unit, and would have measure $\tau^{1/q}$, below the smallest degree-ten nontorsion measure. [Boyd, Table 1](https://doi.org/10.1090/S0025-5718-1980-0583514-9)

For $\gamma=\tau^{1/D}>0$, put $e=[K(\gamma):K]\le D$. The norm of $\gamma$ is $\gamma^e$ times a root of unity. Both the norm and $\gamma^e$ are real, so that root of unity is a sign. Hence $\gamma^e\in K$ and $\gamma^{\gcd(e,D)}\in K$. If $\gcd(e,D)<D$, this gives a positive $q$th root of $\tau$ in $K$ for a prime dividing $D/\gcd(e,D)$. Consequently $e=D$ and $R_D$ is irreducible. Substitution preserves its measure. For $j\mid D$ the roots give $R_D^{[j]}=P_0(X^{D/j})^j$, so
~~~math
 s_j(R_D)\ge \log\|P_0\|_\infty\ge \tfrac12\log 9 .
~~~
The second inequality is Parseval for the nine coefficients of modulus one. Thus throughout $1\le j\le L\sim\log\deg R_D$, the measured score is at least $\log3$ although $H(R_D)=\log\tau$. These examples have roots with torsion quotients; the four-term example above has exponent gcd one.
