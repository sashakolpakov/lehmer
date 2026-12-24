# One translation of a binary word

## A matching at a single target

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $n$. Put

~~~math
        g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
             \qquad \ell=\ln(1/g).
~~~

Take two copies of the set of all binary words of length $n$. Join a word $b$ on the left to a word $b'$ on the right if

~~~math
                (1+2x)\sum_{i=0}^{n-1}(b_i-b_i')x^i=1
                      \qquad\text{in }\mathbb F_p .
~~~

**Theorem.** For any fixed $\delta>0$, a matching of size at least $\delta 2^n$ forces $`g\ge c_\delta>0`$. In fact, for sufficiently small $g$, the largest matching has size at most

~~~math
                   2^n\exp\big(-c\exp(c\ell/g)\big).                 \tag{1}
~~~

The word differences may be dense. Only the single right side $1$ is used. By contrast with counting all pairs, a matching uses each word at most once on each side.

More generally use the [denominators and numerators in the interval theorem](many-dense-targets-at-one-binary-denominator.md#a-bound-for-every-interval-of-translations). Fix $A,K\ge1$ and a primitive irreducible integer polynomial $B$ of positive degree with $B(0)\ne0$ and no roots of modulus one. Fix $`0<\epsilon<\rho=\min_{B(z)=0}|\ln|z||`$. Use a positive integer $u$ and integer polynomial $V$ with

~~~math
 \begin{gathered}
      ug\le \rho-\epsilon,\qquad F(T)=B(T^u)\ \text{irreducible},
      \\ (F,V)=1,\qquad V\ne0,\qquad \deg V\le Ku,\qquad \|V\|_1\le K .
 \end{gathered}
~~~

For small $g$ both evaluations are nonzero. Let $\mu$ be the law of

~~~math
            \sum_{i\in D}\sum_{r=1}^{m_i} b_{ir}x^i,\qquad
            D\subseteq [0,An)\cap\mathbb Z,\quad
            0\le m_i\le m\le\exp(c_0\ell/g),
~~~

where the bits are independent and fair and $m\ge1$ is integral. For every integer $`|j|\le An`$, put $t=x^j V(x)/F(x)$. Then

~~~math
 \boxed{\displaystyle
    \sum_{s\in\mathbb F_p}\min\{\mu(s),\mu(s-t)\}
                    \le \exp\big(-c\exp(c\ell/g)\big).}              \tag{2}
~~~

Here $`c_0,c>0`$ and the threshold for $g$ can depend on $A,K,B,\epsilon$. The left side times the number of words is exactly the maximum matching size. For each value $s$, match the smaller of the two fibers into the larger. These pairs of fibers are disjoint as $s$ varies. Taking $B=1+2T$, $u=1$, $V=1$, $j=0$ and one bit per position gives (1), with $g$ bounded away from zero covering the remaining cases.

## Recovering information from a residue

Suppose $U$ is a finitely supported random vector in a Euclidean space of dimension $h$, supported in a lattice. Assume for every vector $z$ that

~~~math
              \mathbb E e^{\langle z,U-\mathbb E U\rangle}
                          \le e^{\sigma^2\|z\|^2/2},\qquad \sigma>0 .
~~~

Let $\Lambda$ be a full rank sublattice and let $Y$ be the class of $U$ modulo $\Lambda$. Using natural logarithms, one has

~~~math
             \mathsf H(U\mid Y)
             \le \ln\sum_{v\in\Lambda} e^{-\|v\|^2/(8\sigma^2)} .     \tag{3}
~~~

Indeed, in each class take trial probabilities proportional to $`e^{-a\|u-\mathbb E U\|^2}`$ with $a=1/(4\sigma^2)$. Conditional entropy is at most cross entropy with these probabilities. At the observed value $U$ the negative log trial probability is

~~~math
  \ln\sum_{v\in\Lambda}
      \exp\big(-a\|v\|^2-2a\langle v,U-\mathbb E U\rangle\big).
~~~

Take expectation, move it inside the logarithm by concavity and use the hypothesis. This gives (3). In particular, if every rank-$`r`$ sublattice has determinant at least $e^{r\tau}$ and $e^\tau/\sigma$ is sufficiently large, the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) applied to $e^{-\tau}\Lambda$ gives

~~~math
               \mathsf H(U\mid Y)
                 \le C h\exp(-c e^{2\tau}/\sigma^2).                 \tag{4}
~~~

## A common observation for many shifted bits

Use the [quotient construction (2)](many-dense-targets-at-one-binary-denominator.md#a-quotient-with-few-extra-collisions) with the same $A$. This gives $R$ of degree $h\le f\ll ng/\ell$, a width $w\ge(4A+5)n$, and a lattice $\Lambda$ of relations in the quotient by $R$, with the determinant condition of (4) for $\tau=(\ln p)/(4f)\gg\ell/g$. A class modulo $R$ is represented by projecting orthogonally off fitting multiples of $R$ in width $w$. Taking the class modulo $\Lambda$ amounts to evaluating at $x$.

If $`h<n/(10\ln n)`$, the supports in (2) are disjoint. Indeed, choose a marked factor $P\mid R$ of degree $d$. As in the [small degree argument](many-dense-targets-at-one-binary-denominator.md#the-size-of-the-resultant), a match gives a modular relation $T^a F W-T^b V$ for nonnegative $a,b$ with $b-a=j$ and $\min(a,b)=0$. Here $W$ has coefficients of absolute value at most $m$ and is supported on $D$. The polynomial has degree $`O_A(n)`$ for small $g$ and two-norm $`L_0\ll_{A,B,K}m\sqrt n`$. It is nonzero by coprimality. In the [common lift bound (2)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) we have

~~~math
  O_A(ng)+2d\ln L_0
        \le o(n)+n/10+2c_0 f\ell/g<\ln p
~~~

for sufficiently small $`c_0`$. Thus $P$ divides this relation, which is excluded by the same resultant comparison as there.

Suppose now $h\ge n/(10\ln n)$. Choose $a,b$ as above. Use independent fair bits to form a polynomial $X$ with $m$ bits added at **each** integer position in $[0,An+h)$. In particular $X(x)$ has as a convolution factor the law of $x^i$ times a variable with law $\mu$, for every integer $`0\le i<h/2`$. This assertion is made separately for each $i$.

Take a largest class $J$ in the [partition of the offsets](many-dense-targets-at-one-binary-denominator.md#short-blocks-of-additional-bits) in $[0,h/2)$. Thus $`|J|\gg_B h`$. Independently of $X$, take one independent fair bit $`Z_i`$ for each $i\in J$ and put

~~~math
          Z=\sum_{i\in J} T^i Z_i,\qquad
          W=T^a F X+T^b V Z,\qquad U=[W]_R .
~~~

All polynomials in the expression for $W$ fit in width $w$ since $h=o(n)$ and $u=o(n)$. The class $U$ determines the entire vector of bits of $Z$. Subtract any two inputs giving the same class. The proof of [equivalence (7)](many-dense-targets-at-one-binary-denominator.md#short-blocks-of-additional-bits) forces the difference of their $Z$ polynomials to vanish. Only integrality is used for the difference of their $X$ polynomials.

The norm of the linear map from the list of individual bits to $U$ is at most $`\sqrt m\|B\|_1+K`$ by Cauchy–Schwarz, the convolution inequality and orthogonal projection. The centered fair bit has moment generating function $\cosh(t/2)\le e^{t^2/8}$. Independence therefore gives the hypothesis of (3) with $`\sigma^2\ll_{B,K}m`$. Taking $`c_0`$ small enough in terms of the lower bound for $\tau$, (4) yields

~~~math
      \mathsf H(Z\mid W(x))\le\mathsf H(U\mid W(x))
                 \le Ch\exp\big(-c\exp(c\ell/g)\big).                \tag{5}
~~~

## From the whole vector to one matching

The chain rule and conditioning on all other bits of $Z$ give

~~~math
 \begin{aligned}
  \mathsf H(Z\mid W(x))
    &\ge \sum_{i\in J}
         \mathsf H(Z_i\mid W(x),(Z_k)_{k\in J\setminus\{i\}})
    \\ &=\sum_{i\in J}\mathsf H(Z_i\mid X(x)+x^i t Z_i)
    \\ &\ge |J|\,\mathsf H(E\mid L+tE),
 \end{aligned}
~~~

where $E$ is a fair bit independent of $L\sim\mu$. In the equality subtract the known contributions and divide by $x^aF(x)$. In the last line use the convolution factor for each $i$ separately. Multiplication by $x^i$ preserves information, and adding independent noise cannot decrease conditional entropy.

Finally $\mathsf H(E\mid L+tE)$ is at least $\ln 2$ times the overlap in (2). At a residue $s$ the posterior probabilities are proportional to $\mu(s)$ and $\mu(s-t)$. The binary entropy at probability $q$ is at least $2\ln 2\min(q,1-q)$ by concavity. Averaging gives the claim. Comparing with (5) and using $`|J|\gg_B h`$ proves (2).

The estimate is pointwise in the target. It does not show that a large matching has to occur. In particular a large fiber of the ordinary sum map, by itself, gives matches at zero, where this argument does not apply.
