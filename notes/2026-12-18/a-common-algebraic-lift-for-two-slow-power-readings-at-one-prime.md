# A common algebraic lift for two slow power readings at one prime

For a nonzero field element $z$ and independent fair bits write

~~~math
       A_n(z)=-\ln\max_a\Pr\left(\sum_{i=0}^{n-1}B_i z^i=a\right).
~~~

The equality in this definition is taken in the field containing $z$. For an algebraic unit $\gamma$ write $H(\gamma)$ for the natural logarithm of the Mahler measure of its minimal polynomial and $d(\gamma)$ for its degree over $\mathbb Q$. Set

~~~math
         L=\ln(1/s),\qquad D=\ln L,\qquad
         Z(s)=s^{-5/4}L^{3/4}D^{-1/2}.
~~~

**Theorem.** There are absolute constants $s_0,c>0$ with the following property. Let $p$ be a sufficiently large prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Suppose $0<s\le s_0$ and $q\ge1$ is any integer satisfying

~~~math
         A_n(x)\le ns,\qquad A_n(x^q)\le ns,\qquad
                      q s^2 D^2\le c .                                 \tag{1}
~~~

There exists a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$. For both $\gamma=\alpha$ and $\gamma=\alpha^q$ one has

~~~math
             A_n(\gamma)\ll ns,\qquad H(\gamma)\ll s,\qquad
                         d(\gamma)\ll n/Z(s).                           \tag{2}
~~~

All implied constants are absolute. The same reduction map on $\mathbb Z[\alpha]$ takes $\alpha$ to $x$ and $\alpha^q$ to $x^q$. There is no order hypothesis on $x^q$. The hypotheses on the two largest atoms follow, in particular, if each set of ordinary subset sums has size at most $e^{ns}$.

The main point is the range of $q$. At a common polynomial factor we can use both bounds in (2) for powers of one unit. To force such a factor, we use the multiplicity $\lceil\sqrt q\rceil$ on the polynomial at $x$ and compare its determinant at two different widths.

## One polynomial at a modular reading

Write $k=\lfloor n/3\rfloor$. For $z\in\mathbb F_p^\times$ with $A_n(z)\le ns$ we construct a monic integer polynomial $G_z$ of constant coefficient $\pm1$ satisfying

~~~math
        G_z(z)=0\pmod p,\qquad \deg G_z\ll ns,\qquad
                       \ln T_{G_z}(k)\ll nsD.                          \tag{3}
~~~

Here $T_F(k)$ is the covolume of the first $k$ shifts $F,XF,\ldots,X^{k-1}F$ in coefficient space. Every root $\gamma$ of $G_z$ satisfies $A_n(\gamma)\ll ns$.

At each width $k\le w\le2k$ use the lattice

~~~math
    \Lambda_w=\left\{a\in\mathbb Z^w:\sum_{i=0}^{w-1} a_i z^i=0
                       \pmod p\right\}.
~~~

Take $K=\lceil L^4\rceil$, $\sigma=K/\pi$, $\tau=\sigma^{5/4}$. Among sublattices primitive in $\Lambda_w$ choose $M_w$ minimizing $`\ln\det M_w-\mathop{\mathrm{rank}}(M_w)\ln\tau`$, taking largest rank in a tie. Put $`k_w=w-\mathop{\mathrm{rank}}(M_w)`$ and let $\Gamma_w$ be the orthogonal projection of $\Lambda_w$ off the span of $M_w$. The [lattice comparisons preceding (3)](the-resultant-contribution-of-each-root-of-unity-twist.md#extracting-a-polynomial-on-an-interval-of-widths) show that $\Gamma_w/\tau$ and $`\tau M_w^*`$ are weakly stable. These comparisons need primitivity only inside $\Lambda_w$.

Let $g_\sigma$ denote the probability on $\mathbb Z$ proportional to $e^{-a^2/(2\sigma^2)}$. Removing independent sites can only increase the largest atom. The [comparison of the binary atom with a Gaussian return, (8a)](the-resultant-contribution-of-each-root-of-unity-twist.md#from-a-binary-atom-to-a-wide-gaussian-at-stride-one) gives

~~~math
                 -\ln g_\sigma^{\otimes w}(\Lambda_w)\ll ns\ln K.
~~~

Use the [Gaussian argument from (6) to (7)](the-resultant-contribution-of-each-root-of-unity-twist.md#an-amplified-test-at-a-large-stride) with this input. Summing over the projected cosets, taking the sum of two independent copies with coefficients $1,\lfloor\sqrt\sigma\rfloor$, and using the dual Gaussian bound on $M_w$ gives, for $\sigma'=\sigma\sqrt{1+\lfloor\sqrt\sigma\rfloor^2}$,

~~~math
      k_w\ln(\sqrt{2\pi}\sigma')+\ln\det M_w
                \ll ns\ln K + w e^{-c_1\sqrt\sigma}\ll nsD.           \tag{4}
~~~

The last estimate holds since $e^{-c_1\sqrt\sigma}=o(s)$ as $s\to0$ and $\ln K\asymp D$. In particular $k_w\ll ns$.

Now $\Lambda_w$ has index $p$ in $\mathbb Z^w$ by the constant coefficient. The saturation of $M_w$ in $\mathbb Z^w$ intersects $\Lambda_w$ in $M_w$. Thus the saturation index divides $p$. The saturation itself has determinant at least one, and (4) gives $\ln\det M_w<\ln p$ for sufficiently small $s_0$, since $sD\to0$. Hence $M_w$ is saturated in $\mathbb Z^w$.

Both embeddings by $1$ and $X$ preserve the modular vanishing condition. As in the [consecutive shift argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts), the spans at consecutive widths are therefore nested under both embeddings. The nonzero spans grow in dimension by at least one, so $k_w$ decreases weakly. We may take $s_0$ so small that $k_w\le k/4$ throughout. Some adjacent pair has equal codimension with $\lceil3k/2\rceil\le w<2k$. At this width the span and its shift together have dimension exactly one more than the span. The linked argument and saturation show that $M_w$ is the lattice of the first $w-k_w\ge k$ shifts of a primitive integer polynomial $G$ of degree at most $k_w$. Thus $G(z)=0\bmod p$ and $T_G(k)\le\det M_w$.

## Keeping a large binary fiber

Let $B$ be a length-$`w`$ fair word and $X=B-\tfrac12\mathbf1$. Use $\Pi$ for the projection defining $\Gamma_w$. For a fixed residue of $B$ modulo $\Lambda_w$, the vector $\Pi X$ lies in a fixed coset of $\Gamma_w$. Choose a vector of least norm in that coset, breaking ties deterministically. Subtract this representative from $\Pi X$ to obtain $Y\in\Gamma_w$. If $Y=y$, then minimality implies $`\|y\|^2\le2\langle X,y\rangle`$. The independent centered half-signs satisfy

~~~math
     \mathbb E e^{t\langle X,y\rangle}\le e^{t^2\|y\|^2/8},
              \qquad \Pr(Y=y)\le e^{-\|y\|^2/2}
~~~

by taking $t=2$. Fix a residue modulo $\Lambda_w$ of mass at least $e^{-ns}$. Within it each value of $Y$ determines one residue modulo $M_w$ because $M_w$ is primitive in $\Lambda_w$. If $\delta$ is the largest mass modulo $M_w$, then

~~~math
     e^{-ns}\le\sum_{y\in\Gamma_w}\min(\delta,e^{-\|y\|^2/2})
                  \le\sqrt\delta\sum_{y\in\Gamma_w}e^{-\|y\|^2/4}
                  \le\sqrt\delta\exp(O(w e^{-c_2\tau^2})).
~~~

The last inequality uses the [weakly stable Gaussian bound (4)](the-resultant-contribution-of-each-root-of-unity-twist.md#extracting-a-polynomial-on-an-interval-of-widths) on $\Gamma_w/\tau$. Thus $\delta\ge e^{-O(ns)}$. For sufficiently small $s_0$ this exceeds $2^{-w}$. Two distinct words in a residue of mass $\delta$ give a nonzero polynomial with coefficients in $`\{0,1,-1\}`$ divisible by $G$. Hence its highest and lowest nonzero coefficients force those of $G$ to be units as well.

Remove any power of $X$ from $G$ and choose the monic sign to get $G_z$. The shift covolume is unchanged and the root $z$ survives since $z\ne0$. This proves (3). All words in the residue have the same sum at every root $\gamma$ of $G_z$, so $A_w(\gamma)\ll ns$. Splitting a length-$`n`$ word into a bounded number of independent blocks of length at most $w$ and choosing a largest atom on each gives $A_n(\gamma)\ll ns$.

For each such root the probability of collision of two independent words at width $n$ is at least $e^{-2A_n(\gamma)}$. By the [one-site ratio estimate (2)](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) this probability is at most

~~~math
            \left(\frac{1+\exp(-(e^{2H(\gamma)}-1)/2)}2\right)^n.
~~~

Taking logarithms yields $H(\gamma)\ll s$ since the negative log of the base is increasing with positive derivative at zero. For nontorsion roots the [degree estimate following (14)](the-resultant-contribution-of-each-root-of-unity-twist.md#curvature-and-a-comparison-at-each-prime) gives $d(\gamma)\ll n/Z(s)$ using $Z(Cs)\asymp Z(s)$ for fixed $C>0$.

## Raising a polynomial and changing the width

For any nonzero integer polynomial $F$ of degree $r$, positive integers $m,k$ and $1\le U\le mk$,

~~~math
               \ln T_{F^m}(U)\le m^2(\ln T_F(k)+r/2).                   \tag{5}
~~~

Indeed use the minimizer $\rho$ for width $k$ in the [finite Toeplitz argument (5)–(7)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#upper-and-lower-determinant-estimates). For the smoothed log symbol $f$, the pointwise upper bound $`f\le H_F-a+V*\rho`$ there holds independently of the Toeplitz size used to integrate it. The upper bound at size $mk$ and the lower bound at size $k$ therefore give

~~~math
 \begin{aligned}
       \ln D_{mk}(e^{2mf}) &\le 2m^2 k(H_F-a)+m^2\mathcal E(\rho),
       \\ \ln D_k(e^{2f}) &\ge 2k(H_F-a)+\mathcal E(\rho)-r .
 \end{aligned}
~~~

Here $D_j$ is the size-$`j`$ Toeplitz determinant, $V$ is the circle logarithmic kernel and $\mathcal E$ its energy as defined in the linked proof. Compare, remove the smoothing and use $D_j(|F|^2)=T_F(j)^2$. Monotonicity in the number of shifts proves (5).

## A marked common factor

Put $y=x^q$, $m=\lceil\sqrt q\rceil$ and

~~~math
        A=G_x^m,\qquad B=G_y(X^q),\qquad J=\gcd(A,B),\qquad
                       U=\deg A+\deg B+1
~~~

with monic gcd. Since $ns\ge\ln2$ by the first bit, (3) gives $U\ll qns$. In particular

~~~math
              U/(mk)\ll\sqrt q\,s\le\sqrt c/D,\qquad
                        U/(qk)\ll s .
~~~

Take $s_0,c$ sufficiently small that $U\le mk$ and $U\le qk$. Equation (5) applies to $A$. For $B$ the first $U$ shifts split into $q$ orthogonal classes by their exponents modulo $q$, each with at most $k$ shifts of $G_y$. Thus

~~~math
             \ln T_A(U)+\ln T_B(U)
                      \ll (m^2+q)nsD\ll qnsD.                          \tag{6}
~~~

Suppose $J(x)\ne0\bmod p$. Choose a monic irreducible factor $P$ of $G_x$ vanishing at $x$ modulo $p$. Since $P$ cannot divide $J$, the whole power $P^m$ divides $A/J$. Also $B/J$ vanishes at $x$ modulo $p$, so $p$ divides $\mathrm{Res}(P,B/J)$. By multiplicativity and the [lattice index comparison underlying (6)](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-common-determinant-comparison),

~~~math
       m\ln p\le\ln|\mathrm{Res}(P^m,B/J)|
                     \le\ln T_A(U)+\ln T_B(U)\ll qnsD.
~~~

Indeed the lattices of multiples of $A,B$ below degree $U$ have sum of finite index in the lattice of multiples of $J$. Dividing by $J$ and reducing modulo $(P^m,B/J)$ maps that quotient onto the group of order $|\mathrm{Res}(P^m,B/J)|$. The product of the two covolumes bounds the index above since the intersection and the lattice of multiples of $J$ have covolumes at least one. The resultant is nonzero because the two residual polynomials are coprime. Since $\ln p\asymp n$, this forces $`\sqrt q\,sD\gg1`$, impossible for sufficiently small $c$ in (1).

Consequently some monic irreducible factor of $J$ vanishes at $x$ modulo $p$. Choose a root $\alpha$ of it. Then $G_x(\alpha)=G_y(\alpha^q)=0$. Evaluation at $x$ defines the required reduction on $\mathbb Z[\alpha]$. If $\alpha$ had finite order $r$, then $`r\ge\mathop{\mathrm{ord}}_p(x)\ge n`$. By the [uniform finite bound on binary atoms of roots of unity](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md), the first $\lfloor\eta n\rfloor$ sites have negative log largest atom $\gg n$ for a sufficiently small fixed absolute $\eta>0$. Indeed choose $\eta$ so $r/\lfloor\eta n\rfloor\ge1/\eta$ exceeds the fixed threshold there for a rate at least $(\ln2)/2$ apart from a bounded error. Adding the remaining sites cannot decrease this quantity. This contradicts $A_n(\alpha)\ll ns$ for sufficiently small $s_0$. Both $\alpha$ and $\alpha^q$ are therefore nontorsion, completing (2).

The proof gives existence for each pair of readings. The common factor may depend on $q$.

## What happens at prime exponents

Let $h_n$ be the least log Mahler measure of a nontorsion unit of degree at most $n$. It is positive by Kronecker and finiteness at bounded degree and measure. Suppose (1) holds for a prime $q$. Then either
~~~math
       q h_n\ll s,\qquad\text{or}\qquad
       P_\alpha(T)=P_{\alpha^q}(T^q),\quad
                         d(\alpha^q)\ll n/(q Z(s)),                    \tag{7}
~~~
where $P_\theta$ is the monic minimal polynomial of $\theta$.

Indeed put $K=\mathbb Q(\alpha)$, $F=\mathbb Q(\alpha^q)$ and $e=[K:F]\le q$. If $e=q$, degree comparison gives the displayed identity. Otherwise take integers $a,b$ with $ae+bq=1$. Then
~~~math
        \beta=(N_{K/F}\alpha)^a(\alpha^q)^b\in F,\qquad
        \beta^q=(\alpha^q)^{ae+bq}=\alpha^q .
~~~
Hence $\beta$ generates $F$ and is a nontorsion unit. It has degree at most $n$ by (2) for small enough $s_0$, and $qH(\beta)=H(\alpha^q)\ll s$. This proves (7).

Whenever $Z(s)\ge C\ln n$ for a sufficiently large absolute $C$, the second alternatives with $q>C's/h_n$ all use the **same** polynomial. Indeed two distinct candidate polynomials $P,P'$ at $x$ have a nonzero resultant divisible by $p$. Their product is squarefree of degree $m\ll n/Z(s)$ and log measure $O(s)$. The Vandermonde determinant of its roots has absolute value at most $m^{m/2}\exp(O(ms))$ by Hadamard, bounding each row by $\sqrt m\max(1,|z|^{m-1})$. Its square in absolute value is the product of the absolute discriminants and the squared resultant. Thus $p\le m^{m/2}\exp(O(ms))$, impossible for $C$ large. Now each prime using the second alternative divides every positive exponent occurring in $P_\alpha$. In particular their product is at most its degree.

## A larger guaranteed rate at the original reading or its powers

Put $u=\ln n$, $v=\ln u$, $w=\ln v$ and define
~~~math
          J=\left\lfloor\frac{u^2}{v^2 w^{2/3}}\right\rfloor,\qquad
          s_*=\frac{v}{u w^{2/3}} .
~~~
At every sufficiently large prime and every $x$ of order at least $n$, for an absolute $`c_*>0`$, either $`A_n(x)>c_* n s_*`$ or
~~~math
       A_n(x^q)>c_* n s_*
           \quad\text{for all primes }J/2\le q\le J
           \text{ except a set of product at most }n.                  \tag{8}
~~~
This improves the [earlier full-width guarantee](../2026-12-17/a-common-lift-for-full-width-binary-words-at-many-powers.md). In particular each successful reading gives more than $`\exp(c_* n s_*)`$ distinct ordinary sums with its own $n$ input bits.

Take $`s=c_*s_*`$. Then $D\sim w$, $`Js^2 D^2\sim c_*^2`$, and $Z(s)/\ln n\to\infty$. By [Dobrowolski](https://arxiv.org/pdf/1211.3110#page=2) and bounded-degree finiteness, $h_n\gg(v/u)^3$. Thus $`J h_n\gg s_*`$. For $`c_*`$ sufficiently small each prime for which both rates are at most $s$ meets (1) but cannot use the first alternative of (7). The product bound proves (8). The number of exceptional primes is at most $\ln n/\ln(J/2)$, a vanishing fraction by the prime number theorem. This argument allows the original multiplier itself to be exceptional.
