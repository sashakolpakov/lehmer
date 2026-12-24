# The affine minimum at logarithmic precision

## The uniform estimate

Put $`A_v(z)=\sum_{i=0}^{v-1}\{0,z^i\}`$ and let $`\mathfrak m_n`$ be the minimum log cardinality at $v=n$ over nontorsion algebraic units. For a prime $p>2^{n-1}$ and $x$ of order at least $n$ in the prime field write

~~~math
 S=\ln |A_n(x)|,\qquad s=S/n,\qquad T=2S-\ln|A_{2n}(x)|,
 \qquad J=\ln n,\qquad L=\ln(1/s).
~~~

Suppose $n\to\infty$, $s\to0$ and for some fixed $`0<\epsilon<1`$,

~~~math
      S\le(2-\epsilon)\mathfrak m_n,\qquad
      \frac{T}{S}\left(1+\frac{J s^{1/3}}{L}\right)\longrightarrow0. \tag{1}
~~~

These are the [ordinary comparison hypotheses](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double). In particular [they hold](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#which-minima-satisfy-the-test) at retained dyadic indices $j$, $n=2^j$, for all inputs within a relative $O(1/j)$ of the minimum log cardinality when that minimum divided by $n$ tends to zero.

Take the unit $\alpha$ lifting $x$ given there. Write $P$ for its minimal polynomial, $d$ for the degree and $H=\ln M(P)$ for its log Mahler measure. Set

~~~math
          X=S-nH,\qquad
          R=d+\sqrt{d XsL}+Xs .
~~~

We have $H\sim s$, $`0<X\asymp T=o(S)`$, $d\ll Xs^{1/3}/L$, $X\ll dJ$ and $dJ=o(S)$. Hence $R\ll d+Xs^{2/3}\ll Xs^{1/3}/L$ and $R=o(dJ)$.

Let $`F_n(p,x)`$ be the smallest size of a nonempty set losing a fraction at most $1/n$ under each of $y\mapsto xy$ and $y\mapsto xy+1$. Then

~~~math
 \boxed{\displaystyle
  dJ-O(d\ln(\mathrm e n/d)+J)
       \ \le\ \ln F_n(p,x)-S
       \ \le\ dJ+O(R+J).}                                           \tag{2}
~~~

In particular the upper error is $o(dJ)$ at **every** decay rate in (1), and both bounds give $(1+o(1))dJ$ whenever $\ln d\sim J$. This improves the [earlier upper error](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#the-upper-estimate-at-the-original-primes), which could exceed the main term if $s$ decreased slowly.

The main estimate works simultaneously for all large widths, all alphabets and all additive images. Let $`K_P(v)`$ be the image of $[-1/2,1/2]^v$ under remaindering modulo $P$ in the power basis. For an additive homomorphism $\pi$ on $\mathbb Z[\alpha]$ denote by $`V_\pi(K)`$ the volume of the image of $K$ modulo $\ker\pi\subseteq\mathbb Z^d$. Measure this on a fundamental domain with ordinary Lebesgue measure, so each integer cell has volume one. Use $qB$ for addition of $q$ copies of $B$.

**Theorem.** For a sufficiently large constant $C$, uniformly over integers $v\ge C X/s$, $q\ge1$ and every $\pi$,

~~~math
 \boxed{\displaystyle
       \ln|\pi(q A_v(\alpha))|
               =\ln V_\pi(q K_P(v))+O(R).}                          \tag{3}
~~~

Only the original polynomial occurs in this formula. In particular at the original prime, for every $q$ with $`nH+d\ln(qn)<\ln p`$,

~~~math
             \ln\frac{|q A_n(x)|}{|A_n(x)|}=d\ln q+O(R).             \tag{4}
~~~

The error does not grow with $\ln q$. For alphabets above the norm cutoff (3) retains the actual quotient by reduction modulo $p$, including the eventual saturation at $p$.

## The cost at a shorter width

The proof uses the [stable multiple](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#choosing-a-stable-multiple) from (1). We recall precisely which estimates are needed. For a monic unit polynomial $B$ write $`E_B(t)`$ for the log row volume of its first $t$ coefficient shifts minus $t\ln M(B)$. The function is nonnegative, nondecreasing and concave from zero by Jensen on the monic residuals and translation of each trial in orthogonalization.

Factor $`P(z)=P_0(z^u)`$ with $u$ maximal and write $`d_0=d/u`$, $`X_0=X/u`$, $`R_0=R/u`$. The cited construction gives a cyclotomic product $`C_0`$ of degree $`a_0`$ and a multiple $`G_0=P_0 C_0`$ at a width $`m\asymp X_0/s`$. Put $`g=m-d_0-a_0\sim m`$ and $`Y=E_{C_0}(g)`$. We claim

~~~math
 \begin{aligned}
       a_0\ln(\mathrm e m/a_0)&\ll Y\ll R_0,
       \\ E_{G_0}(g)&\ge E_{P_0}(m-d_0)-O(R_0).
 \end{aligned} \tag{5}
~~~

When $`a_0=0`$ use zero for the first expression and the claims are immediate. Otherwise the first inequality follows from disjoint power bases as in the [mixed comparison (10)–(11)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#optimizing-the-two-widths-in-the-mixed-estimate). Use that comparison at its final choice $b=\lfloor gs\rfloor$, $w=g-b$ with the prime interval parameter

~~~math
 Q_0=\min\{c_0 L/s,\sqrt{X_0 L/(d_0 s)}\},\qquad
 Z_0=X_0 L/Q_0+d_0 Q_0s\ll R_0 .
~~~

Indeed $`a_0\ll X_0s^{1/3}/L`$ by the first application of that comparison. Its (11) gives
$`Y\ll Z_0+d_0+X_0(a_0+b)/w\ll R_0`$.
In (10) the error is

~~~math
       O\left(\sqrt{Z_0Y}+a_0Q_0s+d_0Y/w+d_0+a_0\right)=O(R_0)
~~~

since $`a_0 L\ll Y`$. Finally $`E_{P_0}(m-d_0)\ll X_0`$ by (9) there and the change from $w$ to $`m-d_0`$ is $`O(X_0(a_0+b)/w)`$ by concavity. This gives (5).

Now put $`C(z)=C_0(z^u)`$, $G=PC$, $`a=ua_0`$, $D=d+a$ and $`m_*=um`$. Denote the volume of a centered remainder body by $`Z_B(v)=\mathop{\mathrm{vol}}K_B(v)`$. We get

~~~math
       D\ll R,\qquad \ln Z_C(m_*)\ll R,\qquad
             \ln Z_G(m_*)\ge\ln Z_P(m_*)-O(R).                       \tag{6}
~~~

Here and below $`Z_1(v)=1`$. At width $um$ both the remainder bodies and the shift spaces split into $u$ independent copies in the residue classes modulo $u$. For $`C_0`$, the complementary minor identity and Cauchy–Binet give $`\ln Z_{C_0}(m)\le E_{C_0}(m-a_0)+\tfrac12\ln\binom m{a_0}\ll R_0`$ by (5) and concavity. For $`G_0`$ versus $`P_0`$, (5) compares the log row volumes of the remainder matrices with loss $`O(R_0+a_0H)=O(R_0)`$, again by complementary minors.

For clarity, the remaining comparison of the orthogonally projected cubes has no dependence on $\ln m$. If orthonormal rows $U$ of size $`d_0`$ are extended by $`a_0`$ further orthonormal rows $W$ to a matrix $M$, then

~~~math
          \sum_{|I|=d_0}|\det U_I|
               \le \binom{d_0+a_0}{a_0}\sum_{|J'|=d_0+a_0}|\det M_{J'}| .
~~~

Indeed multiply $M$ on the right by the columns $`e_i`$ for $i\in I$ followed by $W^{\mathsf T}$. The determinant is $`\det U_I`$. In its Cauchy–Binet expansion only $J'\supseteq I$ contribute, with the second determinant of magnitude at most one. Sum over $I$. The two sums are projected cube volumes by the zonotope formula. Apply this with the row space for $`P_0`$ inside that for $`G_0`$ and multiply by the respective row volumes. This proves (6).

## A single fiber controls every later image

Reduction $\mathbb Z[T]/(G)\to\mathbb Z[T]/(P)$ is a split surjection of additive groups. Use the lifts of the first $d$ monomials and the last $a$ basis vectors $P,TP,\ldots,T^{a-1}P$. This integral change of coordinates has determinant one. In these coordinates our map is projection onto the first $d$ coordinates. Its real kernel modulo its integer kernel is a torus of dimension $a$ and volume one.

First work at $`m_*`$. The number of points of $`K_G(m_*)`$ on any translate of the integer kernel is at most $\exp(O(R))$. Indeed reduction modulo $C$ is injective on differences in that kernel by coprimality over $\mathbb Q$. All the images lie on one translate of $\mathbb Z^a$ in $`K_C(m_*)`$. Attach a centered unit cube to each. These cubes lie in $`2K_C(m_*)`$ by the first $a$ identity columns, so (6) proves the bound. This includes $a=0$ with multiplicity one.

Thus the volume of $`K_G(m_*)`$ after quotienting only the integer kernel is at least $`e^{-O(R)}Z_G(m_*)`$. Its projection has volume $`Z_P(m_*)`$. Fubini and (6) give **one fiber** over a point $z$ of this projection whose image in the torus has volume at least $e^{-O(R)}$. Denote the original fiber by $U$.

Let $`v\ge m_*`$ and $q\ge1$. Then

~~~math
       q K_G(v)\supseteq \tfrac12 U+\tfrac12 q K_G(v).
~~~

The torus image of $\tfrac12 U$ has volume at least $2^{-a}$ times that of $U$, since doubling maps it onto the latter and multiplies local volume by $2^a$. In the split coordinates, imposing the further quotient $\pi$ gives the product of the torus and $\mathbb R^d/\ker\pi$. Indeed the subgroup being divided out is the entire inverse image of $\ker\pi$ in the integer lattice. Each base point of the projected right side has at least a translate of the half fiber above it. The base itself has volume at least $`2^{-d}V_\pi(qK_P(v))`$ by doubling, also when $\ker\pi$ has intermediate rank. If $\tilde\pi$ is the composition with reduction modulo $P$, we have proved

~~~math
    e^{-O(R)} V_\pi(qK_P(v))
        \le V_{\tilde\pi}(qK_G(v))\le V_\pi(qK_P(v)).                \tag{7}
~~~

The last inequality uses only that the torus has volume one. No growth in $q$ or $v$ occurs in this step.

## Returning to integer words

For $v\ge n/2$, use the [uniform rounding estimate (12)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#the-same-error-for-all-alphabets-and-additive-images) with the group image $\tilde\pi$. Its error is $O(D)$, sufficient by (6).

For completeness the same $O(D)$ holds as soon as $`v\ge C_1 m_*`$ with $`C_1`$ sufficiently large. The stable lattice estimates, in the notation of that proof, hold at $`m_*`$ with $\lambda=\sqrt{s}$. Use the [rounding argument on an interval](../2026-12-23/rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#an-interval-that-can-absorb-both-rounding-errors) of length $`\lceil C_2m_*\rceil`$ with $`C_1>2C_2`$ and $`C_2`$ a sufficiently large absolute constant. The available integral region contains a translate of $`2\tau qK_G(v)`$ with $\tau=1/100$, since the coefficient on the outer part tends to one. A fundamental cell lies in $`2\omega K_G(v)`$ with $`\omega=\pi_{\rm circ}\sqrt{2\lambda}`$, where $`\pi_{\rm circ}`$ is the circle constant. Eventually $2\omega\le\tau$. Consequently

~~~math
    V_{\tilde\pi}(\tau qK_G(v))\le |\pi(qA_v(\alpha))|
                     \le V_{\tilde\pi}(2q K_G(v)).
~~~

For the lower estimate round the smaller translated body by the cell. For the upper one attach cells at the integer readings, which are disjoint up to null sets for distinct classes. A factor $100$ in a dilation costs at most $100^D$ by the same multiplication argument as in (7). This proves (3) using $`m_*\asymp X/s`$. Taking the identity image gives (4) since every nonzero difference at the unit has absolute norm at most $e^{nH}(qn)^d$.

## Building the almost invariant set

The lower bound in (2) is the [short relation estimate (4)](../2026-12-23/the-extra-cost-of-almost-invariance-under-two-affine-maps.md#a-bound-using-only-short-relations) with $k=n-d$. Indeed all relations of cost at most $n^2$ lift by $nH+2dJ=o(n)$, and $`|A_{n-d}(x)|\ge2^{-d}|A_n(x)|`$.

For the upper bound take $l=n+\lceil R\rceil$ and $`Q=\lceil C_3 n\rceil`$ with a sufficiently large fixed $`C_3`$. Use (3) at width $l$, available since $X/s=o(n)$. For $q=1,Q,2Q$ the word partitions lift by $lH+d\ln(2Ql)=o(n)$. Thus

~~~math
    \ln |q A_l(x)|=\ln|A_l(x)|+d\ln q+O(R).
~~~

In particular $`\ln(|2Q A_l(x)|/|Q A_l(x)|)\ll R`$, with constant independent of $`C_3`$. Therefore

~~~math
       1+Q^{-1}\ln(|2Q A_l(x)|/|Q A_l(x)|)\le(l+1)/n .
~~~

Apply the [symmetric construction (1)](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#the-finite-construction) and $`|A_l(x)|\le2^{l-n}|A_n(x)|`$ to obtain (2).

The size of the degree $d$ at the winning inputs remains essential. Formula (2) alone gives no absolute lower bound for $s$.
