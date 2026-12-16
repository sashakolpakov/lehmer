# The centered theta value of the original relation lattice and binary collisions

Let $c_1,\ldots,c_b$ be any list in a finite abelian group $A$. Write $C$ for the probability that two independent fair binary words have the same sum on this list. Form the single congruence lattice and its normalized, zero-characteristic theta value

~~~math
 L=\{v\in\mathbb Z^b:\ \textstyle\sum_j v_jc_j=0\},\qquad
 G(q)=\frac{\sum_{v\in L}q^{\|v\|^2}}{(\sum_{k\in\mathbb Z}q^{k^2})^b},
 \qquad 0<q<1.
~~~

At the single nome $q=1/3$ one has, independently of the list, dimension and group,

~~~math
                            C\le G(1/3)\le C^{3/5}.                     \tag{1}
~~~

Thus the negative logarithm of the centered value bounds the ordinary collision entropy on both sides, even when the entropy is sublinear. For $c_j=x^{sj}$ in a prime cycle this uses the original stride lattice and the zero shift. The earlier comparison for the paired, odd-coordinate lattice uses the second Jacobi theta function, whose product already contains the fair-bit cosine. The centered third theta function stays positive at that cosine's zero. Boolean hypercontractivity supplies the needed bound at these frequencies after averaging. [Paired half-characteristic comparison](../2026-12-15/comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#jacobis-product-at-a-positive-nome) · [Correlated binary collisions on the original list](../2026-12-13/a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md)

## All positive nomes

Define

~~~math
 \lambda_m=\frac{4q^{2m-1}}{(1+q^{2m-1})^2},\qquad
 \Lambda=\sum_{m\ge1}\lambda_m,\qquad
 \rho=\prod_{m\ge1}(1-\lambda_m)
     =\frac{\theta_4(0,q)}{\theta_3(0,q)} .
~~~

Then the general estimate is

~~~math
                C^{\max(1,\Lambda)}\le G(q)
                         \le C^{(1-\rho)/(1+\rho)} .                     \tag{2}
~~~

The product for $\rho$ is strictly positive since every $\lambda_m<1$ and their sum is finite. The mass in the definition of $G$ is the probability of a zero sum under independent centered integer digits of law $q^{k^2}/\theta_3(0,q)$. At a character $\chi$ with $\chi(c_j)=e^{i\phi_j}$ set $u_j=\sin^2(\phi_j/2)$. Jacobi's product gives the one-site characteristic function $H(u)=\prod_{m\ge1}(1-\lambda_m u)$; evaluating it at $u=1$ gives the stated theta quotient. The corresponding binary *difference* has characteristic function $1-u$. Thus, averaging uniformly over characters, $G=\mathbb E_\chi\prod_j H(u_j)$ and $C=\mathbb E_\chi F$, where $F=\prod_j(1-u_j)$. [Third Jacobi theta product, DLMF 20.5.9](https://dlmf.nist.gov/20.5.E9)

Concavity of the logarithm gives $\log(1-\lambda_m u)\ge\lambda_m\log(1-u)$, including the endpoint by taking limits. Therefore $\prod H(u_j)\ge F^\Lambda$. For $\Lambda\ge1$, Jensen gives a mean of at least $C^\Lambda$; for $\Lambda\le1$ use $F^\Lambda\ge F$. This proves the lower bound.

For the upper bound, every finite product $\prod_{m\le M}(1-\lambda_m u)$ is convex on $[0,1]$ because its second derivative is a sum of nonnegative products. So is the limit, and its endpoint secant yields $H(u)\le 1-(1-\rho)u$. Generate two cube words $B,B'$ by taking $B$ fair and retaining each bit with probability $\rho$, otherwise independently resampling it fairly. The single-site difference factor is exactly $1-(1-\rho)u$. All these factors are nonnegative, so $G$ is bounded by the probability that the two correlated words have equal endpoints.

For an endpoint $y$ let $f_y$ be the indicator of its fiber on the fair cube and $p_y$ its mass. Its contribution to this last probability equals $\|T_{\sqrt\rho}f_y\|_2^2$, where $T$ is the bit-noise operator. Bonami–Beckner hypercontractivity bounds this by $\|f_y\|_{1+\rho}^2=p_y^{2/(1+\rho)}$. With $\gamma=(1-\rho)/(1+\rho)$, summing and using concavity for the probability weights $p_y$ gives $\sum_y p_y p_y^\gamma\le (\sum_y p_y^2)^\gamma=C^\gamma$. This proves (2). For $q=1/3$, $\lambda_1=3/4$, $\rho\le1/4$, and $\sum_{m\ge2}\lambda_m\le4q^3/(1-q^2)=1/6$. Hence $\Lambda<1$ and $\gamma\ge3/5$, proving (1). [Boolean noise and small-set expansion, O'Donnell, Chapter 9](https://arxiv.org/abs/2105.10386)

Normalization matters when using this comparison to detect collisions. For $x=2$, stride one and $2^b\le p$, all ordinary binary endpoints are distinct and $C=2^{-b}$. Yet disjoint pairs of sites supply orthogonal relations $(2,-1)$. Consequently $\sum_{v\in L}q^{\|v\|^2}\ge(\sum_{k\in\mathbb Z}q^{5k^2})^{\lfloor b/2\rfloor}$, exponentially large at any fixed nome. Formula (1) compares the normalized value with the actual collision probability. In particular $G(1/3)\le e^{-cb}$ implies at least $e^{cb}$ distinct sums, while $G(1/3)\ge e^{-o(b)}$ forces binary collision entropy $o(b)$. Obtaining a uniform exponential upper bound for this centered theta value in the unrestricted arithmetic family remains open.

## A single algebraic value and its dual lattice sum

Put $q_0=e^{-\pi/3}$, so $1/3<q_0<9/25$. The same bounds $C\le G(q_0)\le C^{3/5}$ hold. Indeed $\lambda_1\ge3/4$ and

~~~math
 \Lambda\le\frac{4q_0}{(1+q_0)^2}+\frac{4q_0^3}{1-q_0^2}<1,
~~~

by substituting $9/25$ in the two increasing terms. With the modular convention $q=e^{2\pi iz}$ this is the fixed imaginary quadratic point $z=i/6$. The value is positive and algebraic for every input. If the finite group has exponent $e$, the function $z\mapsto G(e^{2\pi iz})$ is modular of weight zero on $\Gamma_0(4e^2)$ and has rational Fourier coefficients. To see this, adjoin one free coordinate to numerator and denominator when necessary to reach even rank. For either lattice with integral basis matrix $B$, the even Gram matrix is $2B^{\mathsf T}B$ and $eB^{-1}$ is integral. Multiplying the inverse Gram matrix by $4e^2$ gives an even integral matrix. The lattice theta transformation therefore gives both series the same weight, and their characters agree on this group since the Gram determinants differ by an index squared with prime factors dividing $e$. The denominator is positive at $i/6$. The rational model of the modular curve and complex multiplication give algebraicity. [Lattice theta transformation, Theorem 40.4.4](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40) · [Modular functions at imaginary quadratic points](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Writing $I=[\mathbb Z^b:L]$ and $L^*=\{y\in\mathbb R^b:y\cdot L\subseteq\mathbb Z\}$, Poisson summation gives the positive expression

~~~math
 G(q_0)=\frac1I\,
 \frac{\sum_{y\in L^*}e^{-3\pi\|y\|^2}}
      {(\sum_{j\in\mathbb Z}e^{-3\pi j^2})^b}.
~~~

For $A=\mathbb F_p$ and $c=(1,x,\ldots,x^{b-1})$, one has $I=p$ and $L^*=\mathbb Z^b+\mathbb Z c/p$ using integer representatives of the coordinates. Thus the dual expression averages exactly $p$ translates of a single product Gaussian. A dimension-independent estimate $G(q_0)\le e^{-\delta b}$ would give at least $e^{\delta b}$ ordinary subset sums by Cauchy–Schwarz. The modular transformation provides both sums explicitly; the exponential saving at the original width still needs an arithmetic bound.

## Concentration around the zero term at every large prime

The same algebraic value does have an unconditional asymptotic for almost every multiplier at each prime. Put $Z=\sum_{j\in\mathbb Z}q_0^{j^2}$, $n=\lceil\log_2 p\rceil$, and $\alpha=\log_2 Z<1$. For any $0<\eta<1-\alpha$, outside $O(n p^{\alpha+\eta})$ multipliers in $\mathbb F_p^\times$ one has

~~~math
              G_x(q_0)=Z^{-n}\big(1+O(p^{-\eta})\big).
~~~

In fact let $D_p=Z^{-1}\sum_{j\in\mathbb Z}q_0^{p^2j^2}$. Choose independent centered Gaussian digits $v_j$ at this nome. If all $n$ digits are multiples of $p$, their polynomial vanishes at every multiplier. This has probability $D_p^n$. Every other realization has at most $n-1$ roots modulo $p$. Averaging over digit vectors therefore gives the nonnegative excess bound

~~~math
         0\le G_x(q_0)-D_p^n,\qquad
         \sum_{x\in\mathbb F_p^\times}\big(G_x(q_0)-D_p^n\big)\le n-1.
~~~

Now $D_p^n=Z^{-n}(1+O(nq_0^{p^2}))$. Markov's inequality at excess $p^{-\eta}Z^{-n}$ proves the assertion, since $Z^n\le Zp^\alpha$. For $Z<2$ use $q_0<9/25$ and $\sum_{j\ge2}q_0^{j^2}\le q_0^4/(1-q_0^5)$. Thus all but a vanishing fraction of multipliers at every prime have at least $(1-o(1))Z^n$ binary subset sums by the fixed-point comparison. The exceptional multipliers are exactly where an upper bound uniform in $x$ requires further information.
