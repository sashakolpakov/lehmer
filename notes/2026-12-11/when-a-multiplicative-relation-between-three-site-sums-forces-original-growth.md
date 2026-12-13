# A multiplicative relation between three-site sums forces original binary growth

Let $n=\lfloor\log_2p\rfloor$ and let $K_n(x)$ be the reciprocal collision probability of fair binary sums on $1,x,\ldots,x^{n-1}$. For $f(T)=1+T+T^3$ put $f_i(T)=f(T^{2i-1})$. Fix $r\ge1$ and $A>0$. There exist $c_r>0$ and $C_{r,A}>0$ with the following property on a density-one set of primes. If $x$ has order greater than $n^2$ and $K_n(x)<p^{c_r}$, then for **every** $1\le v\le n^A$ the elements
```math
                          f_1(x^v),\ldots,f_r(x^v)
```
are nonzero, and products of these elements with each exponent in $[0,L]$ all have different values, where
```math
        L=\left\lfloor p^{1/(r+1)}
                   \exp\!\left(-C_{r,A}\frac{\ln p}{\ln\ln p}\right)\right\rfloor .
```
There are at least $p^{r/(r+1)-o(1)}$ distinct products. Whenever $3(2r-1)v<n$, **each individual factor is an ordinary sum of three of the original sites**, even if $v$ grows with the prime. Consequently, if a nonzero integer exponent vector with each entry of absolute value at most $L$ gives product one, then $|S_n(x)|\ge p^{c_r}$. The theorem supplies existence of the positive constant without its numerical value.

## A finite set independent of the stride and the relation

Consider a nontorsion algebraic unit $y$ of sufficiently small positive logarithmic Mahler measure, $v\ge1$, and $t=y^v$. We show that $y,f_1(t),\ldots,f_r(t)$ are multiplicatively independent, including on allowing a root of unity on the right. Small enough measure makes $y$ reciprocal by Smyth. The important point is that the upper bound on its measure can be chosen independently of $v$.

The following curve, parametrized by $T$, is irreducible over $\mathbb Q$ on removing its zeros and poles:
```math
          \big(T,f_1(T),\ldots,f_r(T), f_1(1/T),\ldots,f_r(1/T)\big).
```
Its coordinate functions are multiplicatively independent modulo constants. Indeed $f$ has a unique real root $-b$ with $0<b<1$, and its other two roots have modulus $b^{-1/2}$ since their product is $1/b$. Write $\lambda=1/b$. The outside zeros of $f_i(T)$ have radius $\lambda^{1/(2(2i-1))}$, and those of $f_i(1/T)$ have radius $\lambda^{1/(2i-1)}$. These $2r$ radii are distinct by parity and by the distinct odd indices. Each coordinate other than $T$ thus has a private zero at a nonzero finite argument where no other coordinate has a pole or zero. Checking orders there and finally at zero proves independence.

If $f_i(t)=0$, there are already only finitely many such $t$ for the fixed $r$. The same holds for an inverse-coordinate zero. Otherwise suppose
```math
                           y^k\prod_i f_i(t)^{e_i}=\zeta
```
with $\zeta$ a root of unity. At least one $e_i$ must be nonzero since $y$ is nontorsion. After killing $\zeta$ by a power and raising to $v$, this gives a relation on $t$ and the forward coordinates. The embedding $y\mapsto y^{-1}$ yields another relation on $t$ and the reverse coordinates, with the exponent of $t$ negated. They are linearly independent since their nonempty forward and reverse coefficient blocks are disjoint. Maurin's theorem for an irreducible torus curve now puts $t$ in a **finite set depending only on $r$**. [Bombieri, Habegger, Masser and Zannier, *A note on Maurin's theorem*, opening theorem](https://doi.org/10.4171/RLM/570)

There is a uniform positive lower bound on the Mahler measures in logarithmic form of every radical of a nontorsion unit from this finite set. Indeed, for any such $t$, let $E=\mathbb Q(t)$ and $w=N_{\mathbb Q(y)/E}(y)$. Then $w^v=t^{[\mathbb Q(y):E]}$, so $w$ is a nontorsion unit in the fixed field $E$. Northcott finiteness in bounded degree bounds $\ln M(w)$ away from zero. Summing the positive logarithms of the conjugate products defining the norm gives $\ln M(w)\le \ln M(y)$, since each distinct conjugate of $w$ occurs with positive multiplicity in the $E$-embedding list. Taking the minimum over the finite fields proves the desired contradiction. This argument also handles zeros without taking any negative exponent at a zero.

## The products at one prime

At a mark with $K_n(x)<p^{c_r}$, the density-one inverse supplies a monic irreducible unit label of degree $d<n$ whose native collision probability is at least $1/(2p^{c_r})$. The order hypothesis excludes cyclotomic labels since the order divides their cyclotomic index $q$ and $\phi(q)\gg q/\ln\ln(3q)$. The native atom bound $I(\ln M(y))\le c_r\ln2+o(1)$ allows us to make $\ln M(y)$ smaller than the absolute threshold just proved by choosing $c_r$ sufficiently small, also below $1/2$. On each dyad the list of bounded-measure labels has $\exp(O(n/\ln n))$ members. [Inverse at small collision probability](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold) · [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Discard primes dividing a norm of $f_i(y^v)$ over the tested labels, indices and strides. All norms are nonzero and the log absolute values are polynomial in $n$, so this costs only $\exp(O_{r,A}(n/\ln n))$ primes on the dyad. To test a product collision, take the differences $e_i$ of its exponent vectors, $|e_i|\le L$, not all zero, and use the difference of the two products with these positive and negative parts as exponents. Its value at $y$ is a nonzero algebraic integer. The polynomial in $y$ has degree $O_r(v L)$ and coefficient one-norm at most $2\cdot3^{rL}$. The logarithm of the absolute norm of its value is therefore $O_r((d+v)(1+L))$ since the Mahler measures of the labels are bounded. The number of prime divisors on the dyad is bounded by this logarithm divided by $\ln(2^n)$.

Use the maximum of the displayed $L$ over each dyad. There are $O_r((1+L)^r)$ possible difference vectors, not one test per pair of exponent vectors. Summing over the labels and $v\le n^A$ removes at most $\exp(O_{r,A}(n/\ln n))(1+L)^{r+1}$ primes. For sufficiently large $C_{r,A}$ this is $o(2^n/n)$, uniformly before selecting $x$ or $v$. This proves simultaneous injectivity of the product box. The group contains $p-1$ nonzero values, so this count alone still allows the original binary sumset to be small.
