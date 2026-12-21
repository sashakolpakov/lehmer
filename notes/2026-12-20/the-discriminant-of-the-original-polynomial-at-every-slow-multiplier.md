# The discriminant of the original polynomial at every slow multiplier

Let $\alpha$ be a nontorsion algebraic unit with monic minimal polynomial $P$ of degree $d$. Put

~~~math
    H=\ln M(P),\qquad D(P)=\ln d-\frac{\ln|\mathop{\mathrm{disc}}P|}{d}.
~~~

**Theorem.** Uniformly as $H\to0$,

~~~math
 \boxed{\displaystyle
     D(P)\ge (12^{-1/3}-o(1))H^{-1/3}\ln(1/H).}                         \tag{1}
~~~

This is the discriminant of $P$ itself, including when many prime exponents reduce the degree. At the original prime multiplier we obtain a bound summed over the irreducible factors of one relation polynomial, in (9) below.

[Matveev's discriminant bound](https://www.mathnet.ru/eng/mzm1729) assumes that every prime exponent preserves degree. The [earlier prime-cycle estimate](../2026-12-15/a-discriminant-test-at-every-slow-prime-multiplier.md) gives the constant in (1) for the polynomial of products over classes of conjugates with torsion quotient. Its version on the original polynomial used a bound on the class size. To handle the degree losses we use the [polynomials on the twisted powers](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#test-polynomials-of-full-irreducible-degree). Their discriminants can be computed exactly. The larger degrees of those polynomials are absorbed by the choice of multiplicities in a confluent determinant.

## The relative estimate and the index

Take any abelian subfield $E$ of $K=\mathbb Q(\alpha)$, including $\mathbb Q$ itself. Write

~~~math
       k=[E:\mathbb Q],\qquad R_E=|\mathop{\mathrm{disc}} E|^{1/k},
         \qquad I_E=[\mathcal O_E[\alpha]:\mathbb Z[\alpha]] .
~~~

For a monic squarefree polynomial $A\in\mathcal O_E[T]$ of degree $b\ge1$ put

~~~math
  D_E(A)=\ln b-\frac{\ln |N_{E/\mathbb Q}\mathop{\mathrm{disc}} A|}{kb},
        \qquad H_E(A)=\frac1k\sum_{\tau:E\hookrightarrow\mathbb C}
                                               \ln M(\tau A).
~~~

For the minimal polynomial $A$ of $\alpha$ over $E$, we have $b=d/k$, $H_E(A)=H/k$ and

~~~math
           D_E(A)=D(P)+\ln(R_E/k)+\frac{2}{d}\ln I_E .                 \tag{2}
~~~

Indeed a basis of $\mathcal O_E[\alpha]$ consists of products of an integral basis of $E$ with $1,\alpha,\ldots,\alpha^{b-1}$. Grouping the rows of the embedding matrix by their restrictions to $E$ gives absolute discriminant $`R_E^d|N_{E/\mathbb Q}\mathop{\mathrm{disc}} A|`$. The discriminant of $\mathbb Z[\alpha]$ is this times $I_E^2$, giving (2).

Set $X=k/H$. We will prove, as $X\to\infty$,

~~~math
    \ln R_E\le X^{1/3}\ln X
      \quad\Longrightarrow\quad
    D_E(A)\ge (12^{-1/3}-o(1))X^{1/3}\ln X .                           \tag{3}
~~~

For $E=\mathbb Q$ this gives (1). Another choice is $E=\mathbb Q(\mu_w)$ for $w=|\mu(K)|$, now $k=\varphi(w)$. Here $R_E\le k$ by Hadamard on the power basis of a primitive $`w`$th root of unity. For $H\le1$ the condition in (3) then holds eventually, giving

~~~math
       D(P)+\frac2d\ln I_E\ge
                      (12^{-1/3}-o(1))(k/H)^{1/3}\ln(k/H).             \tag{4}
~~~

The index is one if $\mathcal O_E\subseteq\mathbb Z[\alpha]$. More generally (4) forces an exponentially large index when $D(P)$ is small compared with this scale.

For the relative height problem see [Amoroso and Zannier](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/), the Frobenius comparison of [Amoroso and Delsinne, Proposition 3.3](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf#page=6), and [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2). We use the [relative determinant method](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate), retaining the polynomial discriminants. We make no priority claim.

## Discriminants under arbitrary powering

For any nontorsion unit $\theta$, let $A$ and $Q$ be the minimal polynomials over $E$ of $\theta$ and $\theta^v$ respectively, $v\ge1$. Write $b=\deg A$ and $e=b/\deg Q$. Then

~~~math
                              D_E(Q)\le D_E(A).                         \tag{5}
~~~

To see this, partition the roots of $A$ into fibers of $`v`$th powering, each of size $e$. At an embedding of $E$, the product of absolute differences over ordered distinct pairs within one fiber of radius $r$ is at most $e^e r^{e(e-1)}$ by Hadamard on the Vandermonde of the normalized points. The powers of the radii cancel over all fibers and embeddings because $\theta$ is a unit. The combined bound within fibers is therefore $e^{kb}$.

For a root $z$ in one fiber and a different root $y$ of $Q$ from $z^v$, take the product of $z-u$ over the fiber above $y$. Extending the product to all $v$ roots of $T^v-y$ gives $z^v-y$. The product of all the extra factors, over the choices of $z$ and $y$, is a nonzero algebraic integer in $E$ by Galois invariance. Its absolute norm is at least one. Hence over all embeddings the contribution of pairs in different fibers is at most $`|N_{E/\mathbb Q}\mathop{\mathrm{disc}} Q|^e`$. Multiplication and division of the logarithm by $kb$ prove (5).

When $A(T)=Q(T^v)$, the derivative product gives

~~~math
  |N_{E/\mathbb Q}\mathop{\mathrm{disc}} A|=
             v^{kb}|N_{E/\mathbb Q}\mathop{\mathrm{disc}} Q|^v
~~~

since the constant coefficient is a unit. Thus both $D_E$ and $H_E$ are unchanged on removing this substitution. Apply this to the polynomial in (3) until the positive exponents have gcd one. For the rest of the proof write $A$ for the resulting irreducible polynomial, $b$ for its degree and $\theta$ for the corresponding power of $\alpha$. We have $H_E(A)=1/X$. In particular (3) also bounds $\ln b$ below since $D_E(A)\le\ln b$.

## A polynomial for every unramified prime

Let $q$ be a rational prime unramified in $E$. Write $A_j$ for the minimal polynomial of $\theta^j$ over $E$ and $e=b/\deg A_q$. We construct a monic squarefree $B_q\in\mathcal O_E[T]$ and an integer $1\le h_q\le q$ such that

~~~math
 \begin{aligned}
     \deg B_q&=b h_q,\qquad H_E(B_q)=q h_q/X,\qquad D_E(B_q)\le D_E(A)+1,
                \\ \mathop{\mathrm{Res}}(A,B_q)&\in q^{b h_q}\mathcal O_E .
 \end{aligned} \tag{6}
~~~

All roots of $B_q$ have $q$ times the absolute logarithmic Weil height of $\theta$. This ensures disjointness between tests and from $A$.

First construct $C_q$, then put $B_q=\sigma_q^{-1} C_q$ on coefficients for the arithmetic Frobenius of $q$ in $E/\mathbb Q$. If $e=1$, take $C_q=A_q$, $h_q=1$. The roots are the $`q`$th powers of the roots of $A$ and (5) gives the discriminant bound.

Suppose $e>1$. Then $e<q$, since equality forces $A(T)=A_q(T^q)$. In particular $q$ is odd. The [prime-square lemma (3)](../2026-12-18/a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime) gives $E(\theta^{q^2})=E(\theta^q)$. Its Galois argument works over $E$. Here are the details.

The Galois group over $E(\theta^{q^2})$ acts on the $q^2$ roots $\theta\zeta_{q^2}^j$ by affine maps $j\mapsto u j+v$ modulo $q^2$. Its image contains no nontrivial translation, which would give all $q$ indices divisible by $q$ in the orbit of zero, contradicting $e<q$. The map from this image to the multipliers $u$ is therefore injective, so the image is abelian. If some $v$ is a unit and $u\equiv1\bmod q$, the $`q`$th iterate gives a nontrivial translation since $q$ is odd. Otherwise a map with $v$ a unit has a unique fixed point $z=v/(1-u)$, also a unit. All maps then fix $z$. The subgroup with $q\mid v$ has orbit of zero of size $e>1$, so contains a nonidentity map. For that map $v=(1-u)z$ implies $u=1+qc$ with $q\nmid c$. Its iterates again give every index divisible by $q$ in the orbit of zero. Hence all $v$ are divisible by $q$, proving the field equality.

The relative norm of $\theta$ down to $E(\theta^q)$ has $`q`$th power $(\theta^q)^e$. Bézout gives a $`q`$th root of $\theta^q$ in this smaller field. Its ratio to $\theta$ is a primitive $`q`$th root of unity, so $E(\theta)=E(\theta^q,\zeta_q)$ and $e\mid q-1$. Put

~~~math
             C_q(T)=A_{q^2}(T^q)/A_q(T),\qquad h_q=(q-1)/e.
~~~

This is a monic squarefree polynomial. Its roots are the products of the conjugates of $\theta^q$ over $E$ with all nonidentity $`q`$th roots of unity. Each $\theta^q\zeta_q^j$ with $q\nmid j$ generates $E(\theta)$ over $E$, since its $`q`$th power already generates $E(\theta^q)$. Thus $C_q$ has $h_q$ irreducible factors of degree $b$. For each such factor the conjugates at any embedding of $E$ are the corresponding $`q`$th powers of the conjugates of $\theta$ multiplied by $`q`$th roots of unity, counting each conjugate of $\theta$ once. This proves the measure and height claims, which are unchanged by the coefficient automorphism.

To compute the discriminant, put $c=b/e$ and use $`\Delta(F)=|N_{E/\mathbb Q}\mathop{\mathrm{disc}} F|`$. Differentiating $A_{q^2}(T^q)=A_q(T)C_q(T)$ at the roots of $A_q$ and multiplying gives

~~~math
 |N_{E/\mathbb Q}\mathop{\mathrm{Res}}(A_q,C_q)|
                           =q^{kc}\Delta(A_{q^2})/\Delta(A_q).
~~~

The map from these roots to the roots of $A_{q^2}$ is bijective, and the constant term of $A_q$ is a unit. By the discriminant of a product,

~~~math
      \Delta(C_q)=q^{kc(q-2)}\Delta(A_{q^2})^{q-2}\Delta(A_q).
~~~

Consequently (5) gives

~~~math
  D_E(B_q)=D_E(C_q)
      \le D_E(A)+\ln(q-1)-\frac{q-2}{q-1}\ln q
      \le D_E(A)+1 .                                                    \tag{7}
~~~

For either choice of $C_q$, each degree-$`b`$ factor just constructed reduces to $\sigma_q A$ at every prime of $E$ above $q$. Indeed the $`q`$th roots of unity reduce to one there and elementary symmetric functions commute with Frobenius. The automorphism $\sigma_q$ is the same at all such primes by abelianity. Their product is $q\mathcal O_E$ since $q$ is unramified. After applying $\sigma_q^{-1}$ each factor is congruent to $A$ modulo $q\mathcal O_E$. Evaluating at all roots of $A$ gives the resultant assertion of (6).

## A single weighted determinant

Use finitely many tests, giving the roots of $A$ multiplicity $l\ge1$ and those of $B_q$ multiplicity $m_q\ge0$, all integers. Write

~~~math
    W=l+\sum_q h_q m_q,\quad S=l^2+\sum_q h_q m_q^2,\quad
    U=l+\sum_q q h_q m_q.
~~~

At each embedding of $E$ take the confluent Vandermonde on the first $bW$ monomials. In the product of the squared absolute determinants the discriminants contribute $\Delta(A)^{l^2}\prod_q\Delta(B_q)^{m_q^2}$, and the resultants contribute at least $\prod_q q^{2kblh_qm_q}$. The normalized Taylor row of order $i$ at $z$ has norm at most $(bW)^{i+1/2}\max(1,|z|)^{bW}$. Over the embeddings Hadamard bounds the product above by $(bW)^{kbS}\exp(2kbWU/X)$. Using (6) and $\ln(bh_q)\ge\ln b$ gives

~~~math
          S(D_E(A)+1+\ln W)
             \ge 2l\sum_q h_qm_q\ln q-2WU/X .                          \tag{8}
~~~

Let $u=\ln X$, $t=(2/3)^{2/3}$, $z=tX^{2/3}u$. There are at most $2\ln R_E/\ln2$ ramified primes by the [discriminant valuation estimate](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#enough-unramified-primes). Under (3)'s hypothesis this is $o(z/\ln z)$.

Use every unramified prime up to $z$. In the [weighted prime calculation](../2026-12-15/a-discriminant-test-at-every-slow-prime-multiplier.md#choosing-the-weights-and-their-cutoff) take $v=z/\ln z$, $J=\lceil z^2\rceil$,

~~~math
     l=\lceil J\sqrt{2v/3}\rceil,\qquad
                m_q=\left\lfloor J(1-q/z)/h_q\right\rfloor .
~~~

Writing $w_q=h_qm_q$ gives $w_q=J(1-q/z)+O(z)$. Thus by the prime number theorem and partial summation,

~~~math
 W\sim Jv/2,\qquad U\sim Jvz/6,\qquad\sum w_q\ln q\sim Jz/2,\qquad
                S\le l^2+\sum w_q^2\sim J^2v .
~~~

Indeed the integrals on $[0,1]$ of $1-y,(1-y)^2,y(1-y)$ are $1/2,1/3,1/6$ respectively, and every normalized rounding error tends to zero. Since $\ln z\sim2u/3$, the right side of (8) divided by $J^2v X^{1/3}u$ tends to

~~~math
                  \frac23\sqrt t-\frac{t^2}4=12^{-1/3}>0.
~~~

Using the upper bound for $S$ and $\ln W=O(u)$ proves (3), hence (1).

## Ordinary sums at the given prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x$ of order at least $n$ in $\mathbb F_p^\times$. Write

~~~math
 g=\frac1n\ln\#\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                                      \epsilon_i\in\{0,1\}\right\}.
~~~

Along any sequence with $g\to0$, use the [simultaneous degree and measure estimate (6)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound) at threshold $150g$. The primitive gcd $G$ of the minimizing rows has log measure at most $g$ and contains a nontorsion irreducible factor vanishing at $x$ modulo $p$. For every nontorsion irreducible factor $P_i$ of $G$, write $H_i=\ln M(P_i)$, $D_i=D(P_i)$ and let $r_i$ be its multiplicity. These are unit polynomials by the measure bound and the nonzero constant coefficient. For each factor, including the one at $x$, (1) yields

~~~math
                 D_i\ge(12^{-1/3}-o(1))g^{-1/3}\ln(1/g).
~~~

Since $v\mapsto\ln v/v$ decreases for $v>\mathrm e$, (1) also gives $H_i\ge(9/4-o(1))(\ln D_i/D_i)^3$ by applying the function to the lower bound and using $(3\cdot12^{-1/3})^3=9/4$. The errors are uniform because all $H_i\le g$. Thus the original $n$ positions satisfy

~~~math
        \boxed{\displaystyle
          g\ge(9/4-o(1))\sum_i r_i
                            \left(\frac{\ln D_i}{D_i}\right)^3.}        \tag{9}
~~~

For a second bound put $k_i=\varphi(|\mu(\mathbb Q(\alpha_i))|)$ for any root $\alpha_i$ of $P_i$, and let $B_i$ be the relative defect on the left of (2) for the cyclotomic choice. Equation (3) gives (9) also with the summands replaced by $r_i k_i(\ln B_i/B_i)^3$. One may take the larger summand separately at each factor. In particular, for fixed $C>0$ the rate stays bounded away from zero if the original polynomial at $x$ always has $D_i\le C$. It also stays bounded away from zero if $D_i+(2/\deg P_i)\ln I_{E_i}\le C k_i^{1/3}\ln(2k_i)$ by (4). The estimates leave open the case of unbounded defects relative to these scales.
