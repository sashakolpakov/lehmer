# The exact first-width series through stable degree 55

Let $K_n(\alpha)$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. For Lehmer's number $\tau$, at $n=16384$,

~~~math
            \log K_n(\tau)-n\log(59/50)>33/1000.
            \tag{1}
~~~

The strict reverse comparison at width 32768 was already known. Since $K_{2n}\le K_n^2$, **32768 is the first dyadic width with $K_n(\tau)<(59/50)^n$**. In particular this proves the exact generating function

~~~math
                 G_{59/50}(z)=20z^{1073741824}
                 \quad\text{on the stable-degree-through-55 class}.
~~~

Here stable degree is the least degree of a positive power. The series ranges over irreducible polynomials of nontorsion units that are primitive under substitution. A polynomial of degree $d$ entering at its first dyadic width $2^j$ contributes $dz^{4^j}$. Ordinary degrees in this class can be unbounded. The prior classification leaves just the two signed degree-ten factors of $\tau$ and $-\tau$. Their counts agree by complementing the bits in odd positions. The exponent above is $4^{15}$. [Classification and the upper bound at 32768](an-abel-degree-cutoff-from-the-first-small-binary-subset-count.md#a-computed-boundary-value-and-the-unrestricted-alternatives) · [Independent lower bound at 8192](the-degree-ten-binary-count-at-width-8192.md)

In ordinary polynomial degree the corresponding generating polynomial is $2x^{10}$, counting each distinct irreducible polynomial once. Both the list and its first dyadic width hold throughout the closed interval

~~~math
               1179/1000\le\lambda\le590001/500000 .
~~~

At the upper endpoint, $16384\log(590001/590000)<33/1000$, so (1) still gives $K_{16384}>\lambda^{16384}$. At the lower endpoint the explicit embedding-box bound for $K_{32768}$ is strictly below $(1179/1000)^{32768}$, as checked by the Gram verifier below. Every other substitution-primitive candidate of stable degree at most 55 has growth rate at least $\log(1.1878)$ by the same classification and theta comparison. [Embedding-box bound](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#an-upper-bound-from-lattice-volume-in-the-neutral-embeddings) · [Stable-degree classification and theta comparison](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

## Counting endpoints with variable bit probabilities

Use the four conjugates $\zeta_1,\ldots,\zeta_4$ of $\tau$ in the upper half of the unit circle. In their eight real coordinates let $v_i$ be the vector of real and imaginary parts of the four $\zeta_l^i$. Thus $`\|v_i\|^2=4`$. Let $b=99/500$ and let $Z=\sum_{i<n}[-bv_i,bv_i]$. If each bit is independent with probability $p_i$ of being one, the centered neutral projection of its endpoint has mean $y=\sum_i(p_i-1/2)v_i$. The attainable means for $|p_i-1/2|\le b$ fill $Z$.

For each such $y$ choose an extreme point of its fiber in the cube of allowed probabilities. At most eight coordinates can be strictly between their two bounds, since a dependence among more than eight free columns would permit a displacement in both directions. Calling the centered neutral projection $V$, we have

~~~math
           \mathbb E\|V-y\|^2
           =4\sum_{i\lt n}p_i(1-p_i)
           \le T:=n(1-4b^2)+32b^2 .
~~~

Suppose every allowed bias vector has native collision probability at most $e^{-E}$. For a given $y$ write $\mu_y(x)$ for the probability of native endpoint $x$, and $v(x)$ for its centered neutral projection. Jensen's inequality followed by Cauchy–Schwarz gives, for any $a>0$,

~~~math
 e^{-2aT}\le
 \left(\sum_x\mu_y(x)e^{-a\|v(x)-y\|^2}\right)^2
 \le e^{-E}\sum_x e^{-2a\|v(x)-y\|^2}.
~~~

Integrate over $Z$. The integral of each last Gaussian over the full eight-dimensional space is $(\pi/(2a))^4$. Taking $a=2/T$ gives

~~~math
            \log K_n\ge E+\log\mathop{\mathrm{vol}}(Z)
                             -4\log(\pi e T/4).
            \tag{2}
~~~

The volume retains the freedom to vary the mean. For eight independent uniformly sampled columns from the $n$ positions, write $D$ for their determinant. The zonotope volume formula, including the $8!$ orderings and the zero contributions from repeated columns, gives

~~~math
          \mathop{\mathrm{vol}}(Z)
          =\frac{(2bn)^8}{8!}\,\mathbb E|D|.
~~~

The finite Fourier calculation gives $\mathbb E|D|>4.33$. Using just $4.30$ in (2) already gives

~~~math
             \log\mathop{\mathrm{vol}}(Z)-4\log(\pi e T/4)>19.907 .
~~~

[Proof of the determinant moment bound and neutral volume](the-neutral-zonotope-of-the-degree-ten-salem-unit-at-width-16384.md)

## Uniform collision bound for these biases

The one-digit collision characteristic is $1-4p(1-p)\sin^2(\pi t)$. It is nonnegative and maximized over the permitted probabilities at the two extreme biases. Set $s^2=158/125$ and let $\widehat\gamma_s$ be the characteristic function of the discrete Gaussian with mass proportional to $e^{-h^2/(2s^2)}$ on the integers. The scalar comparison used here is

~~~math
 \left(1-(1-4b^2)\sin^2(\pi t)\right)^3\le\widehat\gamma_s(t)
 \qquad(t\in\mathbb R).
~~~

For the exact test set $x=\cos(2\pi t)$ and subtract the two Fourier series after their common value at zero. Divide by $1-x$ using the nonnegative polynomials $(1-T_k(x))/(1-x)\le k^2$, where $T_k$ is the Chebyshev polynomial. The verifier bounds the Gaussian coefficients and their tail by rationals and proves positivity of the resulting polynomial on $[-1,1]$ by subdivision in the Bernstein basis. At $x=1$ the original comparison is an equality. [Scalar comparison and verifier](verify_degree_ten_biased_scalar_comparison.py)

Integrate the product of the one-digit collision characteristics over the character torus of $\mathbb Z[\tau]$. Hölder's inequality with exponent three separates the positions into their classes modulo three. Their lengths $l$ are 5462, 5461 and 5461. In each progression Hölder cubes the individual characteristics. Apply the scalar comparison, then Fourier inversion for the Gaussian digits on the powers of $\tau^3$. Multiplication by a unit offset preserves the Haar character distribution. Restricting characters to the sublattice $\mathbb Z[\tau^3]$ gives Haar measure on its dual torus. The minimal polynomial of $\tau^3$ is

~~~math
                P=X^{10}-2X^9+2X^7-X^6-X^5-X^4+2X^3-2X+1.
~~~

Substitution $X\mapsto X^3$ gives a multiple of the degree-ten polynomial of $\tau$. The conjugate cubes are distinct since a pair with equal cubes could be mapped to two conjugates of modulus $\tau$, which has only one exterior conjugate.

Let $\Delta_j$ be the coefficient Gram determinant of the first $j$ shifts of $P$, and $\rho_j=\Delta_j/\Delta_{j-1}$, with $\Delta_0=1$. For a progression of length $l$, put $k=l-10$. Its integer relation lattice has as basis those $k$ shifts. Successively summing the Gaussian cofactor coordinates along that basis bounds the lattice mass by the product of one-dimensional Gaussian sums with parameters $s/\sqrt{\rho_j}$. Poisson summation as in the two-progression calculation gives a valid collision exponent $E$ equal to the sum, divided by three, of the three lower bounds

~~~math
  5\log(2\pi s^2)+\tfrac12\log\Delta_k
  -\sum_{j=1}^k\log\left(1+2\sum_{h\ge1}e^{-2\pi^2s^2 h^2/\rho_j}\right).
~~~

At each sampled starting index the verifier computes $\rho_j$ exactly as a ratio of ten-dimensional integer determinants. Since the ratios decrease, that starting ratio bounds every ratio up to the next sample. With $q=\exp(-2\pi^2s^2/\rho_j)$, the inner sum is at most $q+q^4+q^9/(1-q^7)$. The resulting lower bound gives $E-n\log(59/50)>-19.875$. Combining the bounds with interval arithmetic gives the strict surplus in (1). The computation covers every allowed assignment of biases and every binary endpoint. [Gram and final comparison verifier](verify_degree_ten_binary_width_16384.py)

The scalar and volume verifiers use Python’s standard library. The Gram comparison uses python-flint for exact integer determinants and Arb intervals for logarithms and exponentials. Run all three linked verifiers with Python 3.
