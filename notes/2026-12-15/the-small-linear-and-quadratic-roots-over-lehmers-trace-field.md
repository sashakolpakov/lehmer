# The small linear and quadratic roots over Lehmer's trace field

**Exact minimum in an infinite field.** Let $\tau=1.176280818\ldots$ be Lehmer's Salem number and let $T$ be the field of all totally real algebraic numbers. If $m$ is the Mahler measure of an algebraic unit, $1<m\le2^{1/4}$, and $m^q\in T(\tau)$ for some positive integer $q$, then $m=\tau$. Conversely $\tau$ occurs. The source degree, the totally real field required to express $m^q$, and the exponent $q$ are all unrestricted. Consequently the generating function counting strict improvements below $\tau$ by degree in this class is the zero polynomial.

Indeed a unit measure above one is a Perron unit and generates the same field as every positive power. The relative discriminant bound in the linked proof reduces the algebraic integer $u=(m-m^{-1})^2$ to degree at most two over the trace quintic with the five intervals used here. The interval on the positive side has upper endpoint $(2^{1/4}-2^{-1/4})^2<1/8$. [Proof of the degree cutoff and interval constraints](a-quadratic-trace-cutoff-in-the-totally-real-extension-of-lehmers-field.md) · [Perron property and powers](when-a-recurrence-for-record-measures-gives-an-exact-last-degree.md#from-the-recurrence-to-a-finite-field)

Put $s=\tau+\tau^{-1}$ and $k=\mathbb Q(s)$. At the distinguished embedding $s>2$, take the interval $I_5=[0,1/8]$. At each of the other four embeddings take $I_i=[-4,0]$.

Suppose $u$ is an algebraic integer of degree at most two over $k$ and that, over each embedding of $k$, all relative conjugates of $u$ belong to the corresponding interval. Then

~~~math
                             u\in\{0,\ s-2,\ s^2-4\}.
~~~

In particular if $m\ge1$ and $u=(m-m^{-1})^2$ satisfies these hypotheses, then $m$ is $1$, $\sqrt\tau$, or $\tau$. The middle value has a conjugate $-\sqrt\tau$ and cannot be the Mahler measure of an algebraic unit. Indeed $\sqrt\tau\notin\mathbb Q(\tau)$ by the house census there, since its house would be $\sqrt\tau$; the quadratic extension then interchanges the two square roots. A unit Mahler measure greater than one strictly dominates its other conjugates in modulus. It is, up to a rational sign, the product of all roots outside the unit circle. Among subsets of that same cardinality only this subset can achieve the maximal modulus. [Small-house census in Lehmer’s degree-ten field](the-first-two-perron-numbers-in-the-field-of-lehmers-salem-number.md) · [Interval enumeration](verify_quadratic_intervals_over_lehmers_trace_field.py)

## Coefficient enumeration in the quintic field

The trace polynomial is $p(S)=S^5+S^4-5S^3-5S^2+4S+3$. It is irreducible of prime discriminant $36497$, so $\mathcal O_k=\mathbb Z[s]$. Write its real roots as $s_1<\cdots<s_5$. The certificate checks $-2<s_1<s_4<2<s_5$ and $s_5^2-4<1/8$. These inequalities also show that the three displayed elements satisfy the five constraints. The bound $s_5-2\le s_5^2-4$ follows because $s_5>2$.

For an embedding box $\prod I_i$ with centers $c_i$ and radii $h_i$, write $f\in\mathbb Z[S]$ of degree at most four for the power-basis representative of a field integer. Let $L_{ij}$ be the coefficient of $S^j$ in $p(S)/((S-s_i)p'(s_i))$. Lagrange interpolation gives

~~~math
 \left|[S^j]f-\sum_i L_{ij}c_i\right|\le\sum_i |L_{ij}|h_i.
~~~

Use these five bounds to enclose the integer coefficients. After choosing the four nonconstant coefficients, the distinguished interval gives a short interval for the integer constant term. The certificate enumerates this box with outward bounds and discards a vector only if a certified interval proves that it lies outside a required interval. For a linear root this leaves the three elements stated above.

For a quadratic $U^2-aU+b$ the trace $a$ belongs to $[-8,0]$ at the first four places and $[0,1/4]$ at the fifth. The norm $b$ belongs to $[0,16]$ and $[0,1/64]$, respectively. The same coefficient enumeration leaves nine traces and seven norms. At each interval $[l,h]$ it is necessary that

~~~math
                 a^2-4b\ge0,\qquad l^2-la+b\ge0,\qquad h^2-ha+b\ge0 .
~~~

Testing the 63 pairs leaves exactly six. Exact arithmetic modulo $p$ identifies them with the products $(U-v)(U-z)$ for all unordered pairs with repetition from the three linear roots. This proves the classification, including possible equalities at interval endpoints. [Reproducible certificate](verify_quadratic_intervals_over_lehmers_trace_field.py)
