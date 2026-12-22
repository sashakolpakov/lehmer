# The ordinary binary count at roots of a degree record

## A lower bound at the full prime width

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$. Assume $H=\ln M(P)$ is the least positive log Mahler measure of a unit of degree at most $d$, and let $H\to0$. For a monic polynomial $A$ write $`D_A(v)`$ for the log volume of its first $v$ coefficient shifts, $`H_A=\ln M(A)`$ and $`J_A(v)=D_A(v)-vH_A`$. Use the parameters of the [mask theorem](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#the-positive-rate),

~~~math
     Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad X=dZL,\quad
     M=dZ\sqrt L,\quad n=\lceil dZ^4L^2\rceil .
~~~

Take a prime $p$ with $`N=\lceil\log_2 p\rceil`$ and assume, for fixed positive $C,\eta$,

~~~math
                J_P(n)\le CX,\qquad \ln p\ge J_P(n)+\eta X .           \tag{1}
~~~

Take $`x,y\in\mathbb F_p^\times`$ with $P(x)=0$ and $y^a=x$ for a positive integer $a$. For two independent fair binary polynomials $f,g$ of length $N$ put

~~~math
          t=-\frac1N\ln\Pr(f(y)=g(y)),\qquad \rho=\frac{aX}{N}.
~~~

**Theorem.** Uniformly over these primes and roots, with constants allowed to depend on $C,\eta$ and the fixed comparison constants,

~~~math
 \boxed{\displaystyle
          a\asymp\frac{N}{dZ L^{2/3}}
          \quad\Longrightarrow\quad
                     t\gg L^{-1/6}\sqrt{\ln L}.}                       \tag{2}
~~~

Thus the first $N$ powers of every such $y$ have at least $\exp(c N L^{-1/6}\sqrt{\ln L})$ distinct ordinary subset sums, by Cauchy–Schwarz. The assertion applies whenever $x$ has an $`a`$th root in the given field.

At the larger exponent $a\asymp N/M$, we also give a sufficient condition for a **constant** lower bound. It uses the number of distinct images under powering of the roots of a collision polynomial, with the precise multiplicity convention below. Neither result gives a constant lower bound for arbitrary $x$.

## Two alternatives for a slow root

Suppose $t\to0$ and $a\le N/d$. Put $\ell=\ln(1/t)$. The order $s$ of $x$ satisfies $sH+d\ln 2\ge\ln p$, since the nonzero resultant of $P$ and $T^s-1$ is divisible by $p$ and is bounded above in modulus by $2^d e^{sH}$. Thus $s\ge N$ eventually by (1), and $y$ also has order at least $N$.

Take the monic unit polynomial $G$ at $y$ from [the individual prime estimate (2)](a-degree-constraint-on-every-slow-prime-cycle.md#the-polynomial-at-the-given-prime). Writing $D=\deg G$, it satisfies

~~~math
        G(y)=0\bmod p,\qquad D\ell\ll Nt,\qquad
                      H_G\ll t,\qquad D_G(N-D)\ll Nt .                 \tag{3}
~~~

For $1\le j\le a$ let $`F_j`$ have, at each nonzero complex $z$, the $`j`$th largest multiplicity in $G$ among the $a$ complex preimages of $z$ under powering by $a$, including zeros. Take these polynomials monic. They are integral by Galois invariance and integrality of the roots. Write $`d_j=\deg F_j`$ and $`H_j=H_{F_j}`$. We have

~~~math
   F_{j+1}\mid F_j,\quad G(T)\mid F_1(T^a),\qquad
       \sum_j d_j=D,\qquad \sum_j H_j=a H_G.
~~~

In particular $`F_1(x)=0`$ modulo $p$. Set

~~~math
          r=\#\{j:F_j(x)=0\bmod p\},\qquad
                          \delta=\frac{d_1}{rD}\le1 .
~~~

These vanishing layers are exactly $1,\ldots,r$. Taking polynomial divisibility over the integers, we will prove

~~~math
 \boxed{\begin{aligned}
    P\mid F_1 &\quad\Longrightarrow\quad
                       t\gg \rho\sqrt{\min(L,\ell)/L},
    \\ P\nmid F_1 &\quad\Longrightarrow\quad
                       \rho\delta\, t^2\gg\ell .
 \end{aligned}}                                                        \tag{4}
~~~

In the second alternative the number of vanishing layers and the concentration of preimages both matter. If $G$ is squarefree then $`d_1`$ is just the number of distinct complex $`a`$th powers of roots of $G$.

## The common factor and its degree

If $`P\mid F_1`$, some complex root $\beta$ of $G$ satisfies $\beta^a=\alpha$ with $P(\alpha)=0$. Put $K=\mathbb Q(\alpha)$, $e=[\mathbb Q(\beta):K]\le a$ and $`\gamma=\mathop{\mathrm{Norm}}_{\mathbb Q(\beta)/K}\beta`$. This is a nontorsion unit in $K$, since $\gamma^a=\alpha^e$. Summing positive parts of log moduli over embeddings of $K$ gives

~~~math
          [K:\mathbb Q(\gamma)]\ln M(\gamma)=\frac ea H .
~~~

Here $M(\gamma)$ denotes Mahler measure of its minimal polynomial. Minimality of $H$ forces $e=a$. Thus $Q(T)=P(T^a)$ is irreducible of degree $ad$ and divides $G$.

Its log measure is $H$. The $`n_Q=\lceil adZ^4L^2\rceil`$ shifts of $Q$ split orthogonally into $a$ classes, each corresponding to at most $n$ shifts of $P$. Since the excess $`J_P`$ is nondecreasing, $`J_Q(n_Q)\le a J_P(n)\le CaX`$. The [degree constraint (1) for every nontorsion factor](a-degree-constraint-on-every-slow-prime-cycle.md#the-bound-at-an-individual-prime) therefore gives

~~~math
                    Nt\gg ad Z\sqrt{L\min(L,\ell)} .
~~~

This proves the first alternative in (4).

## Charging all the vanishing layers together

Assume now $`P\nmid F_1`$. Let $w=N/X$, bounded below by (1). Use

~~~math
           k=\max(1,\lfloor c_0 w\rfloor),\qquad W=d_1+kd ,
~~~

with $`c_0>0`$ sufficiently small and fixed. Thus $k\asymp w$. For every $1\le j\le r$, the resultant of $P$ and $`F_j`$ is nonzero and divisible by $p$. Group the two blocks of the Sylvester determinant for $`P^k,F_j`$ to get

~~~math
                    k\ln p\le D_{P^k}(d_j)+D_{F_j}(kd).               \tag{5}
~~~

We claim $`D_{P^k}(d_j)\le k(\ln p-c_1N)`$ for some fixed $`c_1>0`$. If $k=1$, then $`w<2/c_0`$ and $`d_j\le D=o(X)`$, so this follows from $`D_P(d_j)\le J_P(n)+d_j H`$ and (1). For $k\ge2$ use the [power comparison (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width),

~~~math
     D_{P^k}(d_j)
          \le k^2\big(D_P(\lceil d_j/k\rceil)+d/2\big)
          \le k^2(C+o(1))X .
~~~

Indeed $D/k=o(X)$ for fixed $`c_0`$ by (3), and $d=o(X)$. Since $`k X\le c_0 N`$ in this case, the claim follows by choosing $`c_0`$ small enough.

Sum (5) over $j\le r$. Apply [interleaving (7)–(8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $W$. Here $`W>d_1`$ and $aW>D$. Even if $W\le D$, the proof there applies because each $`d_j<W`$ and the initial remainder columns of each class fit inside $aW$. Explicitly, in the filtration by the $a$ position classes the first $`d_j`$ columns in class $j-1$ are independent modulo the preceding classes by the last-class divisibility in (6) there. They form a basis together since $`\sum d_j=D`$. The same block triangular minor argument proves (7) there. Subtracting the log measure terms and using nonnegativity and monotonicity of each $`J_{F_j}`$ gives

~~~math
 \begin{aligned}
      c_1 r k N
          &\le\sum_{j\le r}D_{F_j}(kd)
          \\ &\le kd\,aH_G+\sum_{j=1}^a J_{F_j}(W-d_j)
          \\ &\le kd\,aH_G+J_G(aW-D)+\sum_{j=1}^a d_jH_j-DH_G
          \\ &\le kd\,aH_G+J_G(aW)+a d_1 H_G .
 \end{aligned} \tag{6}
~~~

For the middle term, monotonicity up to $N-D$ and [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) above $N-D$ give

~~~math
           J_G(aW)\ll Nt\left(1+\frac{\ln^+(aW/N)}{\ell}\right),
             \qquad \ln^+ v=\max(0,\ln v).
~~~

Indeed $`J_G(N-D)+D\ll Nt`$ and $\ln((N-D)/D)\gg\ell$ by (3). Using $ad\le N$, $a=\rho w$, $`d_1=r\delta D`$ and $w\asymp k$, we get

~~~math
              \frac{aW}{N}\ll rk\left(1+\frac{\rho\delta t}{\ell}\right).
~~~

Divide (6) by $rkN$. The first term costs $O(t)$, and the last costs $O(\rho\delta t^2/\ell)$. For the middle term use $\ln(rk)\le rk$ and $\ln(1+v)\le v$ for $v\ge0$. This gives

~~~math
       1\ll t+\frac{\rho\delta t^2}{rk\ell^2}
                        +\frac{\rho\delta t^2}{\ell}.
~~~

This proves the second alternative in (4).

## Choosing the exponent and a constant-rate case

At the scale of (2) we have $\rho\asymp L^{1/3}$. If $t=o(L^{-1/6}\sqrt{\ln L})$ along a subsequence, then $\ell\gg\ln L$. Both alternatives of (4) contradict this size of $t$, using $\delta\le1$ in the second. This proves (2).

At $a\asymp N/M$ we have $\rho\asymp\sqrt L$. Along any sequence with $t\to0$, the first alternative is impossible and the second requires

~~~math
                   \frac{d_1}{rD}\gg
                       \frac{\ln(1/t)}{\sqrt L\,t^2}.                  \tag{7}
~~~

Consequently a fixed bound $`d_1\sqrt L\le C' rD`$ ensures a positive rate depending only on the fixed constants. This includes at least $\sqrt L$ vanishing layers, or $`d_1\le D/\sqrt L`$ even for one vanishing layer. The argument leaves open the case of a single vanishing layer with mostly distinct powered images.
