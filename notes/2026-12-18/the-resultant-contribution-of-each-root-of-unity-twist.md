# The resultant contribution of each root of unity twist

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, and let $R=N/d$. For independent fair bits set

~~~math
             Y_N=\sum_{j=0}^{N-1} B_j\alpha^j,\qquad
             A_N=-\ln\max_y\Pr(Y_N=y),\qquad
             S_N=\mathsf H(Y_N).
~~~

Entropy is in nats. Both statistics refer to the original $N$ sites.

**Theorem.** For all sufficiently large $R$, with absolute constants and no other restriction on $d$,

~~~math
       S_N\ge A_N\gg d\,R^{1/5}
                       \frac{(\ln R)^{3/5}}{(\ln\ln R)^{2/5}} .         \tag{1}
~~~

The [earlier finite determinant argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md) gave $d(R/\ln R)^{1/5}$ under a degree restriction. The [degree-uniform argument](a-degree-uniform-power-bound-on-the-largest-binary-atom.md) gave a power $1/11$ by using both $\alpha^q$ and $\alpha^{q^2}$ at prime strides. Three changes give (1).

* In the second construction each distinct twist of degree $d$ contributes a separate resultant divisible by $q^d$.
* The many physical offsets at a large stride let us extract the polynomial for that stride with smaller degree and smaller determinant cost.
* At stride one, logarithmically many integer dilations and a comparison of cosine integrals turn a large binary atom into a large return probability for independent discrete Gaussian digits.

We first establish the determinant estimates. The choice of strides and their common width follows afterwards. At the end we derive the curvature and prime-field bounds. The same comparison also gives [a common algebraic lift at two powers in one prime field](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md).

## The two determinant comparisons

For an integer polynomial $F\ne0$ let $T_F(w)$ be the covolume of the coefficient vectors of the first $w$ shifts $F,XF,\ldots,X^{w-1}F$. It is nondecreasing in $w$ by the new leading position of each shift. We use [the finite Toeplitz inequality (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial)

~~~math
         \ln T_{F^m}(w)\le m^2\big(\ln T_F(w)+\deg F/2\big).
~~~

In particular, given primitive integer polynomials $G_1,B_q$, form

~~~math
            A=G_1^m,\qquad B=\mathop{\mathrm{lcm}}_q B_q,\qquad
            J=\gcd(A,B)
~~~

with primitive representatives. Suppose $\deg A+\deg B<W$, and let monic $F,G$ divide $A/J,B/J$ respectively. The [index comparison (6)](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-common-determinant-comparison) gives

~~~math
      \ln|\mathrm{Res}(F,G)|
              \le m^2\big(\ln T_{G_1}(W)+\deg G_1/2\big)
                            +\sum_q\ln T_{B_q}(W).                     \tag{2}
~~~

The use of a least common multiple here will also control the multiplicity of the original polynomial shared with the other factors.

## Extracting a polynomial on an interval of widths

Here are the lattice facts needed for both new estimates. For a nontorsion unit $\theta$, write $\Lambda_w$ for the lattice of integer coefficient vectors of polynomials of degree below $w$ vanishing at $\theta$. Use widths $U\le w\le 2U$. Fix a scale $\tau>1$ independent of $w$ on this interval. Choose a primitive sublattice $M_w$ of $\Lambda_w$ minimizing

~~~math
                   \ln\det M_w-\mathop{\mathrm{rank}}(M_w)\ln\tau
~~~

with largest rank in a tie. Set $`k_w=w-\mathop{\mathrm{rank}}(M_w)`$ and let $\Gamma_w$ be the projection of $\Lambda_w$ off the real span of $M_w$. Determinants are covolumes in the real spans. We recall the [variational argument and the extraction by consecutive shifts](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#extracting-an-auxiliary-multiple-from-a-binary-fiber).

1. Both $\Gamma_w/\tau$ and $`\tau M_w^*`$ are weakly stable, meaning that every sublattice has determinant at least one. Indeed a rank-$`j`$ projected sublattice of $\Gamma_w$ has determinant greater than $\tau^j$ by comparison with its saturated preimage and the tie rule. Every rank-$`j`$ orthogonal quotient of $M_w$ has determinant at most $\tau^j$ by comparison with its kernel. Duality gives the second assertion.
2. If $k_w=o(U)$ throughout, then for some $w$ in the interval there is a primitive integer polynomial $D$ divisible by the minimal polynomial of $\theta$ with

~~~math
                 \deg D\le k_w,\qquad T_D(U)\le\det M_w.                \tag{3}
~~~

Indeed the two embeddings of coefficient vectors by $1$ and $X$ send the span of $M_w$ into that of $M_{w+1}$. Otherwise projection off the latter span contracts an orthogonal quotient of $M_w$ to a nonzero sublattice of $\Gamma_{w+1}$, contradicting the strict determinant inequality. The codimensions consequently decrease weakly, and two successive ones agree somewhere with $3U/2\le w<2U$. At equality the span and its shift together have dimension one more than the span. As in the linked argument this makes the span the consecutive shifts of one primitive polynomial. Saturation identifies the lattice with the integer span of these shifts. There are at least $U$ shifts, proving (3).

Write $`\Theta_L(s)=\sum_{v\in L}\exp(-\|v\|^2/(2s^2))`$. We use the [Gaussian bound of Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19), which in this normalization gives

~~~math
                  \Theta_L(s)\le (1-e^{-c/s^2})^{-\mathop{\mathrm{rank}}L}
                       \quad\text{for weakly stable }L                 \tag{4}
~~~

with $c>0$ absolute. A translated Gaussian sum is at most the centered sum by orthogonal projection and Poisson summation.

## An amplified test at a large stride

Let $Q$ tend to infinity and put $L=\ln Q$. We will use $Q=R^{2/5+o(1)}$. Let $b$ be an integer stride, $\theta=\alpha^b$, and $e=[\mathbb Q(\alpha):\mathbb Q(\theta)]$. Assume

~~~math
         b/e\ge Q,\quad e\le 4Q,\quad 2Ub\le N,\quad
                       A_N/e=o(U L).
~~~

Then there is a primitive polynomial $D$ divisible by the minimal polynomial of $\theta$ with

~~~math
          \deg D\ll\frac{A_N}{eL},\qquad
          \ln T_D(U)\ll\frac{A_N}{e}.                                  \tag{5}
~~~

We prove this uniformly. For $U\le w\le2U$ set $s=Q^{1/4}$, $r=\lceil2s^2\rceil$. The $2rew$ sites

~~~math
             le+c+bj,\qquad 0\le l<2r,\quad 0\le c\lt e,\quad 0\le j\lt w
~~~

are distinct and in the word since $2re\le b$. Take Fourier inversion on the character torus of the additive group $\mathbb Z[\alpha]$, using phases in $\mathbb R/\mathbb Z$. The largest atom is bounded above by the integral of the product of absolute cosine factors $|\cos(\pi\chi(\alpha^i))|$. Drop the unused factors. Hölder across $l$ bounds the integral by the geometric mean of integrals for individual groups with each cosine raised to power $2r$.

For fixed $l$ this last integral is the probability of a zero sum with independent digits distributed as differences of two independent $\mathrm{Bin}(r,1/2)$ variables. The factor $\alpha^{le}$ cancels. Independence of $1,\alpha,\ldots,\alpha^{e-1}$ over $\mathbb Q(\theta)$ makes this probability the $`e`$th power of the zero-sum probability on the $w$ sites at $\theta$ with those digits.

At a phase $z$ the digit characteristic function satisfies

~~~math
     |\cos(\pi z)|^{2r}\le e^{-r\pi^2\|z\|_{\mathbb R/\mathbb Z}^2}
           \le e^{-2\pi^2s^2\|z\|_{\mathbb R/\mathbb Z}^2}
           \le \widehat g_s(z),
~~~

where $g_s$ is the centered integer Gaussian with masses proportional to $e^{-a^2/(2s^2)}$. The first inequality follows by integrating the logarithmic derivative on the half interval. For the last use Poisson summation and pair opposite summands after choosing the closest representative of $z$ to zero. The factors are nonnegative. Fourier inversion at $\theta$ therefore gives

~~~math
                -\ln\Pr(X\in\Lambda_w)\le A_N/e,\qquad
                    X\ \text{has law }g_s^{\otimes w}.                  \tag{6}
~~~

Take $\tau=s^{5/4}$. Summing first on cosets of $M_w$ and then on the projection gives $\Theta_{\Lambda_w}(s)\le\Theta_{M_w}(s)\Theta_{\Gamma_w}(s)$. By (4),

~~~math
          -\ln\Pr(X\in M_w)\le A_N/e+O(w e^{-c s^{1/2}}).
~~~

We next increase the Gaussian width while keeping the same sublattice. Put $a=\lfloor\sqrt s\rfloor$, $s'=s\sqrt{1+a^2}$. For an independent copy $X'$ the probability that $X+aX'\in M_w$ is at least $\Pr(X\in M_w)^2$. In one coordinate its mass at $z$ is

~~~math
 \frac{e^{-z^2/(2s'^2)}}{\Theta_{\mathbb Z}(s)^2}
       \sum_{j\in\mathbb Z}
          \exp\left(-\frac{1+a^2}{2s^2}
                         \left(j-\frac{az}{1+a^2}\right)^2\right).
~~~

The inner sum is at most $\Theta_{\mathbb Z}(s/\sqrt{1+a^2})$. By one-dimensional Poisson summation the displayed mass is at most $(1+O(e^{-cs}))g_{s'}(z)$. Multiplying over coordinates gives

~~~math
         -\ln g_{s'}^{\otimes w}(M_w)
                         \le 2A_N/e+O(w e^{-c s^{1/2}}).
~~~

On the other hand Poisson summation on $M_w$ gives

~~~math
     \Theta_{M_w}(s')=
      \frac{(\sqrt{2\pi}s')^{w-k_w}}{\det M_w}
                         \Theta_{M_w^*}(1/(2\pi s')) .
~~~

The last factor has logarithm $O(w e^{-c s^{1/2}})$ by (4) since $s'/\tau\asymp s^{1/4}$. Using $\Theta_{\mathbb Z}(s')\ge\sqrt{2\pi}s'$ gives

~~~math
       k_w\ln(\sqrt{2\pi}s')+\ln\det M_w
                        \le 2A_N/e+O(w e^{-c s^{1/2}}).               \tag{7}
~~~

The error is $o(d/e)$ uniformly by $w\le dR$, $e\le4Q$ and $Q=R^{2/5+o(1)}$. Also $A_N\ge d\ln2$ by independence on the first $d$ sites. Since $\det M_w\ge1$ and $\ln s'\asymp L$, the hypothesis gives $k_w=o(U)$. This proves (5) by (3).

## From a binary atom to a wide Gaussian at stride one

We prove a comparison for any $w$ elements $z_i$ of a finitely generated free abelian group or of an odd prime cycle. Write $\Lambda_w$ for the integer kernel of the map sending the $`i`$th coordinate vector to $z_i$, and let $e^{-E_w}$ be the largest atom of the fair binary sum. For any sufficiently large integer $K$,

~~~math
               -\ln g_{K/\pi}^{\otimes w}(\Lambda_w)\ll E_w\ln K.        \tag{8a}
~~~

The constant is independent of the number of sites. In particular there is no error proportional to the width at this step.

### A short list of dilations

Write $D(t)=1-\cos(2\pi t)$ on $\mathbb R/\mathbb Z$. For $h=\lceil C\ln K\rceil$ with $C$ an absolute constant we can choose integers $a_j\in[1,K]$ so that

~~~math
 F(t)=\exp\left(-\tfrac12\sum_{j=1}^h D(a_j t)\right),\qquad
 V(t)=\exp(-K^2 D(t))
~~~

satisfy $F(t)\le V(t)$ for $`\|t\|\le1/K`$ and $F(t)\le K^{-5}$ elsewhere. Here $`\|t\|`$ is distance to the nearest integer.

Indeed, draw the $a_j$ independently and uniformly. With probability tending to one at least $h/8$ lie in $[K/4,K/2]$. For $`\|t\|\le1/K`$ each such term contributes at least $`8(K/4)^2\|t\|^2`$ to the sum of the $D(a_jt)$. This proves the first bound for large $K$ since $`D(t)\le2\pi^2\|t\|^2`$. On the interval $[1/K,1-1/K]$, the geometric sum gives

~~~math
          \left|\mathbb E e^{2\pi i a_jt}\right|
                   \le\frac{1}{K|\sin\pi t|}\le\tfrac12 .
~~~

At a mesh of spacing at most $1/(100K)$ with $O(K)$ points in this interval, the averages of the $D(a_jt)$ are all at least $1/4$ with probability tending to one. This follows by Hoeffding's inequality and the union bound for large enough $C$. Their Lipschitz constant is at most $2\pi K$, so they are at least $1/8$ throughout. Increasing $C$ if necessary proves the second bound.

### Replacing all sites without an error per site

Use normalized Haar measure on the character group with $t_i=\chi(z_i)$ in turns. Write $`Z(F)=\int\prod_i F(t_i)\,d\chi`$, and likewise for $V$. Then

~~~math
                       Z(V)\ge Z(F)^2 .                                 \tag{8b}
~~~

To see this, allow the Haar law to be tilted by a density proportional to the exponential of a finite sum of cosine characters with nonnegative coefficients. For one site let $u,v$ be the means of $F(t_i),V(t_i)$ under this law. Both the density and $V$ have nonnegative Fourier coefficients, by expansion of the exponentials. Thus $v$ is at least the circle mean of $V$, which is $\gg1/K$ by integrating on $`\|t\|\le1/K`$. The two bounds on $F$ give

~~~math
             u-v\le K^{-5}\Pr(\|t_i\|>1/K)
                     \le\frac{K^{-5}}{1-K^{-5}}(1-u).
~~~

Consequently $v\ge u^2$. For $u\ge1/2$ use the last bound directly, and for $u<1/2$ use $v\ge u-K^{-5}$ if $u\ge2K^{-5}$ and $v\gg1/K$ otherwise.

Under these tilts the mean of $F(t_i)$ increases weakly on adding any nonnegative cosine coupling. This follows by expanding $F$ into cosines and using [nonnegative cosine covariance](../2026-12-09/a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md), a form of [Ginibre's inequality](https://doi.org/10.1007/BF01646537). For completeness take two independent Haar arguments in the form $r+s,r-s$ for independent Haar $r,s$. The map is surjective both on a torus and on an odd prime cycle. The product of the two densities expands into a nonnegative linear combination of products $f(r)f(s)$ by the cosine addition formula and the exponential series. In the two-copy covariance formula the two cosine differences multiply to four times the product of the same pair of sines at $r$ and at $s$. Every integrated term is a nonnegative multiple of a square. The series converge absolutely. Differentiating a tilted mean in the new coupling gives the covariance, proving the monotonicity.

Now replace the factors $F(t_i)$ by $V(t_i)$ one at a time. With the other factors as tilt, the ratio of integrals at each replacement is $v/u\ge u$. By monotonicity this is at least the mean of $F(t_i)$ with only the later $F$ factors as tilt, since the earlier $V$ factors add nonnegative cosine couplings. Those last means multiply to $Z(F)$ by telescoping. This proves (8b).

Finally $\cos^2(\pi t)=1-D(t)/2\le e^{-D(t)/2}$. Hence $Z(F)$ is at least the integral of $\prod_{i,j}\cos^2(\pi a_j t_i)$. This integral is the probability that the sum of the $h$ independent binary word differences, each multiplied by its corresponding $a_j$, is zero. The event that all $h$ pairs collide separately has probability at least $e^{-2hE_w}$. Since $`V(t)\le e^{-8K^2\|t\|^2}\le\widehat g_{K/\pi}(t)`$ by the estimate preceding (6), Fourier inversion and (8b) give (8a).

### Applying the comparison at the original multiplier

For $2W\le N$ and $A_N=o(W)$, the auxiliary polynomial $G_1$ divisible by the minimal polynomial of $\alpha$ can be taken to satisfy

~~~math
                 \deg G_1\ll A_N,\qquad
                 \ln T_{G_1}(W)\ll A_N\ln\ln R.                        \tag{8}
~~~

In fact take $K=\lceil(\ln R)^4\rceil$ and $s=K/\pi$. At each width $W\le w\le2W$, the largest atom on the prefix is at least $e^{-A_N}$ by independence of the remaining sites. Use (8a) at $z_i=\alpha^i$. The derivation from (6) to (7) works for any upper bound on the negative log Gaussian return, so with $\tau=s^{5/4}$ it gives

~~~math
     k_w\ln(\sqrt{2\pi}s')+\ln\det M_w
                \ll A_N\ln K+w e^{-c\sqrt s}\ll A_N\ln\ln R .
~~~

Indeed $w\le dR$, $A_N\ge d\ln2$ and the error is $o(d)$. As $\ln s'\asymp\ln\ln R$, we get $k_w\ll A_N=o(W)$. Equation (3) proves (8).

## The twists counted individually

Write $P_j$ for the monic minimal polynomial of $\alpha^j$ and $P=P_1$. As in the [composition reduction and affine lemma (3)](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime), it suffices that $P$ has no expression $P_0(X^a)$ with $a>1$. Indeed take the largest such $a$, allowing one. The $a$ independent sums at $\alpha^a$ on separate residue classes add their entropies and multiply their largest atoms. After shortening to the shortest class the ratio of width to degree lies in $[R-1,R]$, and the degree is $d/a$. The lower bounds (1) for the resulting unit imply (1) for the original one.

For any odd prime $q$ let $K=\mathbb Q(\alpha)$, $K_q=\mathbb Q(\alpha^q)$ and $e_q=[K:K_q]$. The linked lemma gives $e_q<q$, and if $e_q>1$ then $K_q=\mathbb Q(\alpha^{q^2})$.

In the case $e_q>1$, we also have $K=K_q(\zeta_q)$ for a primitive root of unity $\zeta_q$ of order $q$. In fact $\mathrm N_{K/K_q}(\alpha)^q=(\alpha^q)^{e_q}$. Bézout gives $z\in K_q$ with $z^q=\alpha^q$, and $\alpha/z$ is a nonidentity root of unity of order $q$. For every $1\le a<q$ the unit $\alpha^q\zeta_q^a$ generates $K$. Indeed its power of exponent $q$ generates $K_q$, and division by $\alpha^q$ then recovers $\zeta_q^a$.

It follows that

~~~math
           P_{q^2}(X^q)=P_q(X)\prod_{j=1}^{h_q} F_{q,j}(X),
             \qquad h_q=(q-1)/e_q,\qquad \deg F_{q,j}=d .                \tag{9}
~~~

Here the displayed factors are distinct monic irreducibles. All roots are simple and nonzero, and any root can be moved by a Galois automorphism to a solution of $X^q=\alpha^{q^2}$. The solution $\alpha^q$ has degree $d/e_q$ and all other solutions have degree $d$. Counting degrees proves the formula.

For each $F_{q,j}$, raising its roots to the power $q$ gives $e_q$ copies of the roots of $P_{q^2}$. Frobenius on the elementary symmetric functions thus gives

~~~math
          F_{q,j}\equiv P_{q^2}^{e_q}\equiv P_q^{e_q}\equiv P\pmod q .
                                                                         \tag{10}
~~~

The middle step uses preservation of degree from $\alpha^q$ to $\alpha^{q^2}$. For $e_q=1$ put $h_q=1$ and $F_{q,1}=P_q$. In this case $P_q\equiv P\bmod q$ directly. In either case every $F_{q,j}$ contributes

~~~math
                         q^d\mid\mathrm{Res}(P,F_{q,j}) .               \tag{11}
~~~

Indeed $F_{q,j}(\alpha)\in q\mathbb Z[\alpha]$ and one can take the norm. At different primes the factors are coprime because their roots have distinct absolute logarithmic Weil heights $q h(\alpha)$ with $h(\alpha)>0$. They are also coprime to $P$. Applying (11) to each factor before multiplying the resultants retains the factor $h_q$ in the valuation.

## Selecting the width and applying the index inequality

Write $E=A_N$, $D_R=\ln\ln R$ and put

~~~math
 \begin{aligned}
        Q&=\tfrac1{64} R^{2/5}((\ln R)D_R)^{1/5},\qquad
        L=\ln Q,\qquad Y=\sqrt{Q L/D_R},
        \\ W&=\left\lceil d QY/L\right\rceil .
 \end{aligned}
~~~

Thus $Y\asymp R^{1/5}(\ln R)^{3/5}D_R^{-2/5}$, giving the target in (1). Suppose along a sequence with $R\to\infty$ that $E=o(dY)$. This suffices for a contradiction proof of a uniform positive constant.

For $Q\le q\le4Q$ we have

~~~math
                      2Wq+2q^2\le N                                    \tag{12}
~~~

eventually. Indeed $8QW/(dR)$ tends to $8\cdot64^{-5/2}\sqrt{5/2}<1/2$ and $Q^2=o(R)$. Select primes from this interval until

~~~math
                    Q/(2L)\le u=\sum_q h_q\le5Q .
~~~

There are enough primes by the prime number theorem or the [elementary prime estimates](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Each weight is at least one and the last weight is at most $4Q$.

At stride one $E=o(W)$, so (8) gives a primitive $G_1$ divisible by $P$ with

~~~math
                    \deg G_1\ll E,\qquad \ln T_{G_1}(W)\ll E D_R.       \tag{13}
~~~

At each selected prime we apply (5).

* If $e_q=1$, take $b=q$ and $U=W$. Let $B_q$ be the extracted polynomial divisible by $P_q$.
* If $e_q>1$, take $b=q^2$ and $U=\lceil W/q\rceil$. Then $e=e_q$ by the affine lemma. Let $G_{q^2}$ be the extracted polynomial divisible by $P_{q^2}$ and put $B_q(X)=G_{q^2}(X^q)$.

In both cases $b/e\ge Q$ and $2Ub\le N$ by (12). The size condition $A_N/e=o(U L)$ follows even in the second case since $W L/q\ge dY/4$. In that case the first $W$ shifts of $B_q$ split into $q$ orthogonal classes, each giving at most $U$ shifts of $G_{q^2}$. This gives $\ln T_{B_q}(W)\le q\ln T_{G_{q^2}}(U)$. With $q/e_q\le2h_q$ for $e_q>1$ we obtain throughout

~~~math
                 \deg B_q\ll h_q E/L,\qquad
                 \ln T_{B_q}(W)\ll h_q E.                              \tag{14}
~~~

Each $B_q$ is divisible by all its $F_{q,j}$. The multiplicity of $P$ in $B_q$ is at most $O(E/(dL))$ independently of $h_q$. For $e_q=1$ this follows by degree. For $e_q>1$ it is precisely the multiplicity of $P_q$ in $G_{q^2}$, since the substitution has nonzero derivative at $\alpha$. This multiplicity is at most $\deg G_{q^2}/(d/e_q)\ll E/(dL)$ by (5).

Use

~~~math
                      m=\left\lceil\sqrt{u/D_R}\right\rceil
~~~

and form $A,B,J$ as in (2). We have $m\ll u/L$ since $u\ge Q/(2L)$, so

~~~math
               \deg A+\deg B\ll mE+uE/L=o(W).
~~~

The multiplicity of $P$ in $B$ is $O(E/(dL))=o(m)$ since $m\ge Y/(\sqrt2 L)$. Therefore $F=P^{\lfloor m/2\rfloor}$ divides $A/J$. Discard those $F_{q,j}$ dividing $G_1$. They are distinct and each has degree $d$, so at most $O(E/d)=o(u)$ are discarded. The product $G$ of the remaining factors divides $B/J$. Equations (2), (11), (13) and (14) now give

~~~math
         m d u L\ll\ln|\mathrm{Res}(F,G)|
                     \ll (m^2 D_R+u)E\ll u E .
~~~

Consequently $E\gg dm L\gg dY$, the required contradiction. This proves (1).

## Curvature and a comparison at each prime

Suppose $A_n\le nb$ with $b\to0$. Write $v=\ln(1/b)$ and

~~~math
                 Z(b)=b^{-5/4}v^{3/4}(\ln v)^{-1/2}.
~~~

We have $R=n/d\ge(\ln2)/b$ eventually by independence. The largest-atom bound in (1) implies $R\gg Z(b)$. Indeed it suffices to consider $R\le b^{-2}$, when $\ln R\asymp v$, and rearrange $b\gg R^{-4/5}(\ln R)^{3/5}(\ln\ln R)^{-2/5}$. At $j=\lfloor c_0 d Z(b)\rfloor\le n$ for a sufficiently small fixed absolute $c_0$ the same bound gives

~~~math
           S_j-2jb\ge A_j-2jb\gg d\, b Z(b).                            \tag{15}
~~~

Here $\ln(j/d)\sim5v/4$. The lower bound for $A_j$ is at least an absolute constant times $c_0^{1/5} d b Z(b)$, while $2jb\le 2c_0 d b Z(b)$.

In the [first-bit experiment](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-finite-experiment) take a minimizing unit realizing the chosen partition, with $b_n=S_n/n$. Along any sequence with $b_n\to0$, the [curvature inequality (8)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#how-much-early-injectivity-costs) and (15) give

~~~math
       C_n\gg d\,b_n Z(b_n),\qquad d\ll n/Z(b_n).
~~~

At a prime $p$ put $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$. Let $g$ be the log number of distinct ordinary binary subset sums of the first $n$ powers at $x$, divided by $n$. For all sufficiently large primes with $g$ sufficiently small, the [measured inverse, (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) supplies a nontorsion unit reducing to $x$ with log measure $H\le g+O(e^{-c/g})$ and $S_n\le n(g+O(e^{-c/g}))$. Taking $b=2g$ in (15) yields

~~~math
         d\ll n/Z(g),\qquad g+C_1 e^{-c_1/g}
                      \ge H+c_2(d/n)g Z(g).                            \tag{16}
~~~

Indeed each subsequent Shannon increment is at least the limiting rate by data processing, and that rate is at least $H-CH e^{-c/H}$ by the [native fair collision estimate (3)](../2026-12-15/the-degree-gain-in-ordinary-subset-counts-at-small-mahler-measure.md#bounding-collisions-uniformly-in-the-biases). Use $H\le 2g$ and $Z(2g)\asymp Z(g)$ as in [the earlier transfer](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#the-degree-cost-at-every-slow-prime-multiplier).

These are lower bounds on entropy and curvature. They still allow the minimizing degree to be small compared with the width. In particular they do not give the upper bound on curvature required by the Tauberian test.
